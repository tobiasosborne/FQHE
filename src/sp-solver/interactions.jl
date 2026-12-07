# Effective 2D electron-electron interactions V_eff(r) on the Haldane sphere.
#
# Conventions (dictionary.tex v1):
#   - Energies in E_C = e^2 / (4 pi eps eps_0 l_B)
#   - Lengths in magnetic length l_B = sqrt(hbar / (e B))
#   - Sphere radius R = sqrt(Q) l_B where N_phi = 2Q is total flux (integer).
#   - Pair chord distance d_ij = 2 R sin(theta_ij / 2) = R |rhat_i - rhat_j|.
#   - Effective 2D pair interaction for subband density rho_z(z) = |xi(z)|^2:
#       V_eff(r) = int dz1 dz2 rho_z(z1) rho_z(z2) / sqrt(r^2 + (z1 - z2)^2)
#                = int_0^inf dq F(q) J_0(q r)
#     where F(q) = int dz1 dz2 rho_z(z1) rho_z(z2) exp(-q |z1 - z2|).
#   - Kato cusp strength: V_eff(r) = 1/r (singular) => has_cusp = true (slope kappa/(2M+1));
#     any nonzero finite thickness (lambda > 0, b < inf, w > 0) has finite V_eff(0) => has_cusp = false.

using QuadGK
using SpecialFunctions
using Interpolations

abstract type AbstractInteraction end

"""
    PureCoulomb()

Zero-thickness 2D Coulomb interaction V(d) = 1/d in units of E_C (d in l_B).
"""
struct PureCoulomb <: AbstractInteraction end

@inline pair_potential(::PureCoulomb, d::Float64) = 1.0 / d
@inline has_coulomb_cusp(::PureCoulomb) = true
@inline thickness_label(::PureCoulomb) = "pure_coulomb_w0"

"""
    ZhangDasSarma(lambda::Float64)

Zhang-Das Sarma (PRB 33, 2903 (1986)) soft Coulomb potential
V(d) = 1 / sqrt(d^2 + lambda^2), with lambda in units of l_B.
Also used by Melik-Alaverdian, Bonesteel & Ortiz (PRL 79, 5286 (1997), Eq. (1), symbol beta).
"""
struct ZhangDasSarma <: AbstractInteraction
    lambda::Float64
    function ZhangDasSarma(lambda::Real)
        lambda >= 0 || throw(ArgumentError("lambda must be >= 0"))
        new(Float64(lambda))
    end
end

@inline pair_potential(v::ZhangDasSarma, d::Float64) = 1.0 / sqrt(d * d + v.lambda * v.lambda)
@inline has_coulomb_cusp(v::ZhangDasSarma) = (v.lambda == 0.0)
@inline thickness_label(v::ZhangDasSarma) = "zds_lambda=$(v.lambda)"

"""
    FangHoward(b::Float64; rmax=60.0, ngrid=4096)

Fang-Howard variational envelope for a single heterojunction:
  xi(z) = sqrt(b^3 / 2) * z * exp(-b z / 2),  z >= 0,
where b is the inverse thickness in units of l_B^{-1} (average width <z> = 3/b,
rms thickness sqrt(<(z-<z>)^2>) = sqrt(3)/b).
Form factor (Ando-Fowler-Stern 1982):
  F(q) = (1 + 9 q/(8 b) + 3 (q/b)^2 / 8) / (1 + q/b)^3.
Real-space pair potential precomputed via exact 1D distance-difference distribution
P(s) for s = |z1 - z2| >= 0:
  P(s) = (b / 8) * (3 + 3 b s + (b s)^2) * exp(-b s)   [verify: int_0^inf P(s) ds = 1],
so V_eff(d) = int_0^inf P(s) / sqrt(d^2 + s^2) ds.
"""
struct FangHoward <: AbstractInteraction
    b::Float64
    rmax::Float64
    du::Float64
    # Spline in transformed coordinate u = d / (1 + d) in [0, 1] for exact coverage of all d >= 0
    itp::Any
    v0::Float64
end

function fang_howard_form_factor(b::Float64, q::Float64)
    x = q / b
    return (1.0 + 1.125 * x + 0.375 * x * x) / (1.0 + x)^3
end

function fang_howard_pair_exact(b::Float64, d::Float64)
    # Substitute t = b * s in [0, inf):
    # V_eff(d) = (b / 8) * int_0^inf (3 + 3 t + t^2) exp(-t) / sqrt((b d)^2 + t^2) dt
    # For d = 0: V_eff(0) = (b / 8) * int_0^inf (3/t + 3 + t) exp(-t) dt -- wait!
    # Check P(s) for z1, z2 ~ Gamma(k=3, rate=b):
    #   int_0^inf dz1 (b^3/2)^2 z1^2 (z1+s)^2 exp(-b(2 z1 + s)) * 2
    #   Let x = 2 b z1 => z1 = x/(2b), dz1 = dx/(2b):
    #   = (b^6 / 2) exp(-b s) * (1/(2b))^5 int_0^inf x^2 (x + 2 b s)^2 exp(-x) dx
    #   int x^4 e^-x = 24, int x^3 e^-x = 6, int x^2 e^-x = 2:
    #   = (b / 64) exp(-b s) * (24 + 24 b s + 8 (b s)^2)
    #   = (b / 8) exp(-b s) * (3 + 3 b s + (b s)^2).
    # Wait: P(0) = 3b/8 > 0, so V_eff(d) has a weak LOGARITHMIC singularity -(3b/8) ln(b d) as d -> 0!
    # Check: int_0^1 ds / sqrt(d^2 + s^2) = asinh(1/d) ~ -ln(d)!
    # Exact! Any smooth 3D density rho_z(z) gives V_eff(d) ~ -2 [int rho_z(z)^2 dz] ln(d) as d -> 0!
    bd = b * d
    if bd == 0.0
        return Inf
    end
    # Split off s = 0 logarithmic piece via substitution t = bd * sinh(y)
    # dt / sqrt(bd^2 + t^2) = dy, y in [0, inf)
    # Use upper cutoff where bd*sinh(y) > 45 => exp(-t) < 3e-20
    ymax = asinh(45.0 / bd)
    val, _ = quadgk(y -> begin
        t = bd * sinh(y)
        (3.0 + 3.0 * t + t * t) * exp(-t)
    end, 0.0, ymax; rtol=1e-12, atol=1e-14)
    return (b / 8.0) * val
end

function FangHoward(b::Real; ngrid::Int=2048)
    bf = Float64(b)
    bf > 0 || throw(ArgumentError("b must be > 0"))
    # Factor out the exact logarithmic core at small d:
    #   V_eff(d) = (3 b / 8) * asinh(1 / (b d)) + delta_V(d)  (wait: check large d: asinh(1/bd) ~ 1/bd => 3/(8d))
    # Even simpler: V_eff(d) * sqrt(1 + (b d)^2) - (3 b / 8) * log(1 + 1/(b d)) is smooth on [0, inf)!
    # Better: store g(u) = V_eff(d) - (3 b / 8) * exp(-b d) * asinh(1 / (b d)) where u = (b d) / (1 + b d) in [0, 1].
    # At u = 0 (d -> 0): g(0) is finite! At u = 1 (d -> inf): V_eff(d) ~ 1/d.
    us = range(0.0, 1.0, length=ngrid)
    gs = Vector{Float64}(undef, ngrid)
    c_log = 3.0 * bf / 8.0
    for (k, u) in enumerate(us)
        if k == 1
            # Exact limit as bd -> 0:
            # (b/8) [ int_0^inf (3+t)*exp(-t) dt + 3 * int_0^inf (exp(-t) - 1_{t<1})/t dt + 3 * ln(2) ]
            # int_0^inf (3+t)e^-t dt = 4; int_0^inf exp(-t) ln(t) dt = -gamma_E =>
            # lim_{bd->0} [int_0^inf e^-t / sqrt(bd^2+t^2) dt - asinh(1/bd)] = -gamma_E
            # Verify numerically at bd = 1e-8!
            bd = 1e-7
            v = fang_howard_pair_exact(bf, bd / bf)
            gs[k] = (v - c_log * exp(-bd) * asinh(1.0 / bd)) * (1.0 + bd)
        elseif k == ngrid
            # As bd -> inf: V_eff(d) * (1 + bd) -> b
            gs[k] = bf
        else
            bd = u / (1.0 - u)
            v = fang_howard_pair_exact(bf, bd / bf)
            gs[k] = (v - c_log * exp(-bd) * asinh(1.0 / bd)) * (1.0 + bd)
        end
    end
    itp = cubic_spline_interpolation(us, gs)
    return FangHoward(bf, Inf, step(us), itp, gs[1])
end

@inline function pair_potential(v::FangHoward, d::Float64)
    bd = v.b * max(d, 1e-12)
    u = bd / (1.0 + bd)
    g = v.itp(u)
    return g / (1.0 + bd) + (0.375 * v.b) * exp(-bd) * asinh(1.0 / bd)
end
# Note: logarithmic singularity has NO linear Kato cusp (in 2D with m>=0, d^2 f/dr^2 + (2m+1)/r df/dr ~ ln r => df/dr ~ r ln r -> 0)!
@inline has_coulomb_cusp(::FangHoward) = false
@inline thickness_label(v::FangHoward) = "fang_howard_b=$(v.b)"

"""
    InfiniteSquareWell(w::Float64; ngrid=2048)

Lowest subband of an infinite square quantum well of width w (in units of l_B):
  xi(z) = sqrt(2/w) sin(pi z / w),  z in [0, w].
Exact distance distribution P(s) for s = |z1 - z2| in [0, w] (let x = s/w in [0, 1]):
  P(s) = (2/w) * [ (1 - x) * (1 + 0.5 cos(2 pi x)) + (3 / (4 pi)) sin(2 pi x) ].
(Verify: int_0^1 P(w x) w dx = 1, P(0) = 3/w = 2 * int_0^w xi(z)^4 dz.)
"""
struct InfiniteSquareWell <: AbstractInteraction
    w::Float64
    itp::Any
end

@inline function isw_pair_dist(x::Float64)
    # x = s / w in [0, 1]; returns w * P(w x)
    return 2.0 * ((1.0 - x) * (1.0 + 0.5 * cos(2π * x)) + (0.75 / π) * sin(2π * x))
end

function isw_form_factor(w::Float64, q::Float64)
    qw = q * w
    if qw < 1e-6
        return 1.0 - qw * (1.0 / 3.0 - 5.0 / (4.0 * π^2))
    end
    t1 = 2.0 / qw
    t2 = 4.0 * π^2 / (qw^2 + 4.0 * π^2)
    # Exact analytic F(q) for infinite square well (Zhang-Das Sarma / Peterson et al. 2008):
    # F(q) = [ 3 (qw) + 8 pi^2 / (qw) - 32 pi^4 (1 - exp(-qw)) / (qw^2 (qw^2 + 4 pi^2)) ] / (qw^2 + 4 pi^2)
    return (3.0 * qw + 8.0 * π^2 / qw - 32.0 * π^4 * (1.0 - exp(-qw)) / (qw^2 * (qw^2 + 4.0 * π^2))) / (qw^2 + 4.0 * π^2)
end

function isw_pair_exact(w::Float64, d::Float64)
    dw = d / w
    dw == 0.0 && return Inf
    ymax = asinh(1.0 / dw)
    val, _ = quadgk(y -> isw_pair_dist(dw * sinh(y)), 0.0, ymax; rtol=1e-12, atol=1e-14)
    return val / w
end

function InfiniteSquareWell(w::Real; ngrid::Int=2048)
    wf = Float64(w)
    wf > 0 || throw(ArgumentError("w must be > 0"))
    us = range(0.0, 1.0, length=ngrid)
    gs = Vector{Float64}(undef, ngrid)
    c_log = 3.0 / wf
    for (k, u) in enumerate(us)
        if k == 1
            dw = 1e-7
            v = isw_pair_exact(wf, dw * wf)
            gs[k] = (v - c_log * exp(-dw) * asinh(1.0 / dw)) * (1.0 + dw)
        elseif k == ngrid
            gs[k] = 1.0 / wf
        else
            dw = u / (1.0 - u)
            v = isw_pair_exact(wf, dw * wf)
            gs[k] = (v - c_log * exp(-dw) * asinh(1.0 / dw)) * (1.0 + dw)
        end
    end
    itp = cubic_spline_interpolation(us, gs)
    return InfiniteSquareWell(wf, itp)
end

@inline function pair_potential(v::InfiniteSquareWell, d::Float64)
    dw = max(d, 1e-12) / v.w
    u = dw / (1.0 + dw)
    return v.itp(u) / (1.0 + dw) + (3.0 / v.w) * exp(-dw) * asinh(1.0 / dw)
end
@inline has_coulomb_cusp(::InfiniteSquareWell) = false
@inline thickness_label(v::InfiniteSquareWell) = "isw_w=$(v.w)"

"""
    sphere_mean_potential(V, R)

Uniform average pair potential on a sphere of radius R:
  Vbar(R) = (1 / (2 R^2)) int_0^{2R} V(d) d dd.
For PureCoulomb: Vbar(R) = 1/R exactly.
"""
sphere_mean_potential(::PureCoulomb, R::Float64) = 1.0 / R
function sphere_mean_potential(v::ZhangDasSarma, R::Float64)
    return (sqrt(4.0 * R * R + v.lambda * v.lambda) - v.lambda) / (2.0 * R * R)
end
function sphere_mean_potential(v::AbstractInteraction, R::Float64)
    val, _ = quadgk(d -> pair_potential(v, d) * d, 0.0, 2.0 * R; rtol=1e-11, atol=1e-13)
    return val / (2.0 * R * R)
end

"""
    sphere_background_energy(V, N, Q2; mode=:pure_2d)

Neutralizing background energy E_el-bg + E_bg-bg = -N^2 / 2 * Vbar on the sphere (Q2 = 2Q).
  - `mode = :pure_2d`: strict 2D uniform background -N^2 / (2 R) (standard in Fano-Ortolani-Colombo, Morf 2002).
  - `mode = :matched_subband`: background with the same subband profile rho_z(z), -N^2 * Vbar(R) / 2
    (cancels the exact k=0 multipole and subband Hartree capacitance shift; identical to :pure_2d for PureCoulomb).
"""
function sphere_background_energy(v::AbstractInteraction, N::Int, Q2::Int; mode::Symbol=:matched_subband)
    R = sqrt(Q2 / 2.0)
    if mode === :pure_2d
        return -0.5 * N * N / R
    elseif mode === :matched_subband
        return -0.5 * N * N * sphere_mean_potential(v, R)
    else
        throw(ArgumentError("unknown background mode: $mode"))
    end
end

"""
    multipole_coefficients(V, R, kmax)

Legendre expansion coefficients v_k for k = 0..kmax of chord potential
  V(2 R sin(theta/2)) = sum_{k=0}^inf v_k P_k(cos theta),
  v_k = (2k + 1)/2 * int_{-1}^{1} V(sqrt(2) R sqrt(1 - x)) P_k(x) dx.
For PureCoulomb, v_k = 1/R exactly for all k >= 0.
"""
function multipole_coefficients(::PureCoulomb, R::Float64, kmax::Int)
    return fill(1.0 / R, kmax + 1)
end

function multipole_coefficients(v::AbstractInteraction, R::Float64, kmax::Int)
    # Use Gauss-Legendre in t = sqrt((1 - x)/2) = d / (2R) in [0, 1] so x = 1 - 2 t^2, dx = -4 t dt
    # This removes the 1/sqrt(1-x) singularity and handles logarithmic small-d smoothly!
    # v_k = (2k + 1) * 2 * int_0^1 V(2 R t) P_k(1 - 2 t^2) t dt.
    vk = Vector{Float64}(undef, kmax + 1)
    # Adaptive quadrature for high precision up to moderate kmax
    for k in 0:kmax
        val, _ = quadgk(t -> begin
            x = 1.0 - 2.0 * t * t
            # Three-term recurrence for P_k(x)
            pk = _legendre_p(k, x)
            pair_potential(v, 2.0 * R * t) * pk * t
        end, 0.0, 1.0; rtol=1e-10, atol=1e-12, maxevals=200_000)
        vk[k + 1] = 2.0 * (2 * k + 1) * val
    end
    return vk
end

@inline function _legendre_p(k::Int, x::Float64)
    k == 0 && return 1.0
    k == 1 && return x
    p0 = 1.0
    p1 = x
    for n in 2:k
        pn = ((2 * n - 1) * x * p1 - (n - 1) * p0) / n
        p0, p1 = p1, pn
    end
    return p1
end

"""
    canonical_flux(p, D, N; S=nothing)

Exact sphere flux N_phi = 2Q = D*N/p - S (dictionary.tex v1).
Default shifts:
  - Laughlin 1/D (p=1): S = D
  - Polarized Jain p/(2p+1): S = p + 2
  - Reverse-flux Jain p/(2p-1): S = 2 - p
"""
function canonical_flux(p::Int, D::Int, N::Int; S::Union{Int,Nothing}=nothing)
    shift = if S !== nothing
        S
    elseif p == 1
        D
    elseif D == 2 * p + 1
        p + 2
    elseif D == 2 * p - 1
        2 - p
    else
        throw(ArgumentError("Provide explicit shift S for nu = $p/$D"))
    end
    (D * N) % p == 0 || throw(ArgumentError("p=$p must divide D*N=$(D*N)"))
    return div(D * N, p) - shift
end
