"""
Analytic hole and half-plane kernels and numerical slot electrostatics for regions flanked by
grounded (or finite-compressibility) 2D metallic compressible lakes at z = 0.

All bare formulas are written in dictionary units:
  lengths in l_B (or normalized to half-width a = 1 where documented),
  energies in E_C = e^2 / (4 pi eps eps_0 l_B),
  bare Coulomb potential G_0(r) = 1 / r (or 1 / sqrt(r^2 + lambda_z^2)).
"""
module SlotScreening

using LinearAlgebra
using SpecialFunctions
using QuadGK

export hole_g_ind, hole_self_energy_coeff, halfplane_g_ind
export slot_g_ind_point, slot_self_energy_coeff, slot_g_ind_matrix
export qp_image_gap_reduction_hole, qp_image_gap_reduction_slot
export haldane_pseudopotential_shift_hole, solve_strip_width_sc
export csg_half_width, critical_gradient_scan

# ---------------------------------------------------------------------------
# 1. Exact closed-form Green's functions (Kelvin inversion / Copson-Sommerfeld)
# ---------------------------------------------------------------------------

"""
    hole_g_ind(x, y, xp, yp, a)

Exact induced Coulomb Green's function G_ind(r, r') (in units where bare
G_0 = 1/|r - r'|) inside a circular incompressible hole r, r' < a cut into a
razor-thin grounded 2D conducting plane z = 0, r > a.

Derived by Kelvin inversion of the grounded conducting disk Green's function:
    G_ind(r, r') = -(2 / (pi |r - r'|)) * atan(a |r - r'| / sqrt((a^2 - r^2)(a^2 - r'^2)))
At r = r':
    G_ind(r, r)  = -(2 / pi) * a / (a^2 - r^2).
"""
function hole_g_ind(x::Real, y::Real, xp::Real, yp::Real, a::Real)
    r2 = x * x + y * y
    rp2 = xp * xp + yp * yp
    a2 = a * a
    (r2 < a2 && rp2 < a2) || error("Points must lie strictly inside hole r < a")
    denom = sqrt((a2 - r2) * (a2 - rp2))
    d = hypot(x - xp, y - yp)
    if d < 1e-12 * a
        return -(2 / pi) * a / denom
    else
        return -(2 / (pi * d)) * atan(a * d / denom)
    end
end

"""
    hole_self_energy_coeff()

Exact dimensionless coefficient c_hole = -a * G_ind^hole(0, 0) = 2 / pi.
"""
hole_self_energy_coeff() = 2.0 / pi

"""
    halfplane_g_ind(x, y, xp, yp)

Exact induced Green's function for points x, x' > 0 next to a single grounded
coplanar 2D conducting half-plane x < 0, z = 0 (limit a -> inf of hole_g_ind):
    G_ind(r, r') = -(2 / (pi |r - r'|)) * atan(|r - r'| / (2 sqrt(x x')))
At r = r':
    G_ind(r, r)  = -1 / (pi x).
"""
function halfplane_g_ind(x::Real, y::Real, xp::Real, yp::Real)
    (x > 0 && xp > 0) || error("Points must satisfy x, x' > 0")
    denom = 2.0 * sqrt(x * xp)
    d = hypot(x - xp, y - yp)
    if d < 1e-12 * min(x, xp)
        return -1.0 / (pi * sqrt(x * xp))
    else
        return -(2 / (pi * d)) * atan(d / denom)
    end
end

# ---------------------------------------------------------------------------
# 2. Exact Gauss-Legendre rule helper (Golub-Welsch)
# ---------------------------------------------------------------------------

function gauss_legendre(n::Int, a::Float64=-1.0, b::Float64=1.0)
    n >= 1 || error("n must be >= 1")
    if n == 1
        return [0.5 * (a + b)], [b - a]
    end
    k = collect(1:(n-1))
    beta = k ./ sqrt.(4.0 .* k .^ 2 .- 1.0)
    T = SymTridiagonal(zeros(n), beta)
    F = eigen(T)
    x = 0.5 .* ((b - a) .* F.values .+ (b + a))
    w = 0.5 * (b - a) .* (2.0 .* (F.vectors[1, :] .^ 2))
    return x, w
end

# ---------------------------------------------------------------------------
# 3. Infinite coplanar slot |x| < a between grounded half-planes |x| > a, z = 0
# ---------------------------------------------------------------------------

"""
    _slot_ky_kernel_solve(k, xs_src, xs_eval; nu=44, lz=0.0, inv_chi=0.0)

Lengths are in units of slot half-width. The two metal sheets lie at z=0.
The partially Fourier-transformed bare kernel is 2 K_0. After dividing the
metal equation by two, its kernel is K_0(k |x-x'|), and its local diagonal
coefficient is inv_chi. For sigma=-chi*phi and q_TF=2*pi*chi with G_0=1/r,
inv_chi=pi/(q_TF*a). lz is the common vertical offset of the source and observer
from the metal, applied only to the coupling between them and the metal.
A subband calculation would average both coordinates over the subband profile.

Reflection gives even and odd systems on x=cosh(u)>1. The unknown is
sinh(u)*sigma(cosh(u)), absorbing the metal edge singularity. Return the
induced kernel before inverse transformation by (2/pi) integral dk cos(k*dy).
"""
function _slot_ky_kernel_solve(
    k::Float64,
    xs_src::Vector{Float64},
    xs_eval::Vector{Float64};
    nu::Int=44,
    lz::Float64=0.0,
    inv_chi::Float64=0.0,
)
    # K_0(k * cosh(u)) decays like exp(-k * cosh(u)).
    # Choose umax so that k * (cosh(umax) - 1) >= 28 (e^-28 ~ 7e-13).
    target_x = 1.0 + max(28.0 / k, 4.0)
    umax = acosh(target_x)
    # Split [0, umax] into two panels to put extra resolution near the edge u = 0
    usplit = min(1.5, 0.35 * umax)
    n1 = max(12, div(nu, 2))
    n2 = nu - n1
    u1, w1 = gauss_legendre(n1, 0.0, usplit)
    u2, w2 = gauss_legendre(n2, usplit, umax)
    u = vcat(u1, u2)
    wu = vcat(w1, w2)
    N = length(u)

    x = cosh.(u)
    sx = sinh.(u) # Jacobian dx/du = sinh(u); unknown is f(u) = sinh(u) * sigma(cosh(u))

    # Build even (+) and odd (-) matrices on x > 1 using the exact well-posed
    # z = 0 metal self-interaction K_0(k |x_i - x_j|) with Kantorovich-Krylov
    # log-singularity subtraction. Vertical offset `lz` enters
    # in the source/evaluation kernel K_0(k * sqrt((x - x0)^2 + lz^2)) so the
    # integral equation stays well-conditioned for all k and lz >= 0.
    Ae = Matrix{Float64}(undef, N, N)
    Ao = Matrix{Float64}(undef, N, N)
    euler_gamma = 0.57721566490153286

    @inbounds for i in 1:N
        xi = x[i]
        sxi = sx[i]
        ui = u[i]
        for j in 1:N
            if i == j
                kopp = besselk(0, k * (xi + xi)) * wu[j]
                Ae[i, j] = kopp
                Ao[i, j] = -kopp
            else
                ksame = besselk(0, k * abs(xi - x[j])) * wu[j]
                kopp = besselk(0, k * (xi + x[j])) * wu[j]
                Ae[i, j] = ksame + kopp
                Ao[i, j] = ksame - kopp
            end
        end
        int_log = 0.0
        if ui > 0.0
            int_log += -(ui * log(ui) - ui)
        end
        du_r = umax - ui
        if du_r > 0.0
            int_log += -(du_r * log(du_r) - du_r)
        end
        r_diag = -log(0.5 * k * sxi) - euler_gamma
        sum_log_off = 0.0
        for j in 1:N
            if j != i
                sum_log_off += (-log(abs(ui - u[j]))) * wu[j]
            end
        end
        kdiag = r_diag * wu[i] + (int_log - sum_log_off)
        Ae[i, i] += kdiag
        Ao[i, i] += kdiag
        if inv_chi > 0.0
            # inv_chi * sigma(x_i) = (inv_chi / sinh(u_i)) * f(u_i)
            diag_tf = inv_chi / sxi
            Ae[i, i] += diag_tf
            Ao[i, i] += diag_tf
        end
    end

    ns = length(xs_src)
    ne = length(xs_eval)
    re = Matrix{Float64}(undef, N, ns)
    ro = Matrix{Float64}(undef, N, ns)
    @inbounds for s in 1:ns
        x0 = xs_src[s]
        for i in 1:N
            kp = besselk(0, k * hypot(x[i] - x0, lz))
            km = besselk(0, k * hypot(x[i] + x0, lz))
            re[i, s] = -0.5 * (kp + km)
            ro[i, s] = -0.5 * (kp - km)
        end
    end

    fe = Ae \ re
    fo = Ao \ ro

    Ke = Matrix{Float64}(undef, ne, N)
    Ko = Matrix{Float64}(undef, ne, N)
    @inbounds for e in 1:ne
        xe = xs_eval[e]
        for i in 1:N
            kp = besselk(0, k * hypot(x[i] - xe, lz))
            km = besselk(0, k * hypot(x[i] + xe, lz))
            Ke[e, i] = (kp + km) * wu[i]
            Ko[e, i] = (kp - km) * wu[i]
        end
    end

    # Total induced potential: int_{x>1} [K(xe - x)(fe + fo) + K(xe + x)(fe - fo)] dx
    # = int_{x>1} [(K+)(fe) + (K-)(fo)] dx
    return Ke * fe + Ko * fo
end

"""
    slot_g_ind_point(x0, x1, dy, a; nk=40, nu=44, lambda_z=0.0, inv_qtf=0.0)

Induced 3D Coulomb Green's function G_ind((x1, dy), (x0, 0)) inside an infinite
coplanar slot |x| < a, z = 0 between two grounded 2D metallic half-planes.
lambda_z is a vertical offset. The legacy keyword inv_qtf is the length whose
ratio to a gives the diagonal coefficient inv_chi in the divided K_0 equation.
ka_min and ka_max truncate the dimensionless wavevector integral. The default
upper limit is scaled by the distance to the nearest wall. G_0(r) = 1/r.
"""
function slot_g_ind_point(
    x0::Real,
    x1::Real,
    dy::Real,
    a::Real;
    nk::Int=44,
    nu::Int=44,
    lambda_z::Real=0.0,
    inv_qtf::Real=0.0,
    ka_min::Real=exp(-22.0),
    ka_max::Union{Nothing,Real}=nothing,
)
    (abs(x0) < a && abs(x1) < a) || error("x0, x1 must satisfy |x| < a")
    xs = [Float64(x0 / a)]
    xe = [Float64(x1 / a)]
    dy_a = Float64(dy / a)
    lz = Float64(lambda_z / a)
    inv_chi = Float64(inv_qtf / a)

    # Distance to nearest wall controls high-k exponential decay:
    # G_ind_hat(k) ~ exp(-k * (2 - |x0|/a - |x1|/a)) / k (actually ~ K_0(k d1) K_0(k d2) / K_0)
    dmin = min(1.0 - abs(xs[1]), 1.0 - abs(xe[1]))
    scale = 1.0 / max(dmin, 0.05)

    upper = isnothing(ka_max) ? 24.0 * scale : Float64(ka_max)
    0 < ka_min < upper || throw(ArgumentError("require 0 < ka_min < ka_max"))
    s, ws = gauss_legendre(nk, log(Float64(ka_min)), log(upper))
    val = 0.0
    for m in eachindex(s)
        k = exp(s[m])
        ghat = _slot_ky_kernel_solve(k, xs, xe; nu=nu, lz=lz, inv_chi=inv_chi)[1, 1]
        val += ws[m] * k * cos(k * dy_a) * ghat
    end
    return (2.0 / pi) * val / Float64(a)
end

"""
    slot_self_energy_coeff(; nk=52, nu=52, lz=0.0, inv_chi=0.0)

Dimensionless constant c_slot = -a * G_ind^slot(0, 0) for a point charge at the
center of a coplanar 2D slot |x| < a between grounded half-planes |x| > a.
For lz = 0, inv_chi = 0, satisfies 1/pi < c_slot < 2/pi (exact single half-plane
and circular hole bounds).
"""
function slot_self_energy_coeff(; nk::Int=52, nu::Int=52, lz::Real=0.0, inv_chi::Real=0.0,
                                ka_min::Real=exp(-22.0), ka_max::Real=24.0)
    return -slot_g_ind_point(0.0, 0.0, 0.0, 1.0; nk=nk, nu=nu, lambda_z=lz, inv_qtf=inv_chi,
                             ka_min=ka_min, ka_max=ka_max)
end

"""
    slot_g_ind_matrix(xs, dy_vals, a; nk=40, nu=40, lambda_z=0.0, inv_qtf=0.0)

Batch-evaluate G_ind^slot((x_i, dy_m), (x_j, 0)) for vectors xs (|x_i| < a)
and dy_vals, solving the k_y integral equation only once per k_y quadrature node.
Returns 3D array of shape (length(xs), length(xs), length(dy_vals)).
"""
function slot_g_ind_matrix(
    xs::AbstractVector{<:Real},
    dy_vals::AbstractVector{<:Real},
    a::Real;
    nk::Int=44,
    nu::Int=44,
    lambda_z::Real=0.0,
    inv_qtf::Real=0.0,
)
    xa = Float64.(xs) ./ Float64(a)
    all(abs.(xa) .< 1.0) || error("All xs must satisfy |x| < a")
    dya = Float64.(dy_vals) ./ Float64(a)
    lz = Float64(lambda_z / a)
    inv_chi = Float64(inv_qtf / a)

    dmin = minimum(1.0 .- abs.(xa))
    scale = 1.0 / max(dmin, 0.08)
    s, ws = gauss_legendre(nk, -22.0, log(24.0 * scale))

    nx = length(xa)
    nd = length(dya)
    out = zeros(Float64, nx, nx, nd)
    for m in eachindex(s)
        k = exp(s[m])
        G = _slot_ky_kernel_solve(k, xa, xa; nu=nu, lz=lz, inv_chi=inv_chi)
        wk = (2.0 / pi) * ws[m] * k / Float64(a)
        for id in 1:nd
            c = wk * cos(k * dya[id])
            @. out[:, :, id] += c * G
        end
    end
    return out
end

# ---------------------------------------------------------------------------
# 4. Finite-size quasiparticle image-charge gap reduction
# ---------------------------------------------------------------------------

"""
    qp_image_gap_reduction_hole(a, q_star, R_qp; nr=18, nphi=24)

Compute the electrostatic image-charge reduction delta_Delta_img > 0 (in E_C)
of creating one quasiparticle (-q_star e) and one quasihole (+q_star e)
separately at the center of a circular incompressible hole of radius a (in l_B),
relative to the homogeneous bulk:

    delta_Delta_img = -2 * (1/2) * q_star^2 * int int rho(r) G_ind(r, r') rho(r') d^2r d^2r'
                    = -q_star^2 * <G_ind>_{rho, rho}.

Here rho(r) is a normalized Gaussian of radius R_qp (rho ~ exp(-r^2 / R_qp^2)),
truncated at r_cut = r_frac * a (default 0.96 a) and renormalized inside that cutoff.
`spill_fraction` is the omitted Gaussian probability.

Returns named tuple `(dDelta, dDelta_point, spill_fraction)`.
"""
function qp_image_gap_reduction_hole(
    a::Real,
    q_star::Real,
    R_qp::Real;
    nr::Int=18,
    nphi::Int=24,
    r_frac::Real=0.96,
)
    dDelta_point = (q_star^2) * hole_self_energy_coeff() / a
    if R_qp <= 1e-6 * a
        return (dDelta=dDelta_point, dDelta_point=dDelta_point, spill_fraction=0.0)
    end
    rcut = r_frac * a
    spill = exp(-(rcut / R_qp)^2)
    # Radial Gauss-Legendre on [0, rcut]
    r, wr = gauss_legendre(nr, 0.0, Float64(rcut))
    # Unnormalized radial weight 2 pi r exp(-r^2/R_qp^2) / (pi R_qp^2)
    pr = (2.0 .* r ./ (R_qp^2)) .* exp.(-(r ./ R_qp) .^ 2) .* wr
    norm_in = sum(pr)
    pr ./= norm_in

    # By rotational symmetry fix phi = 0 for r, integrate phi' over [0, pi]
    phi, wphi = gauss_legendre(nphi, 0.0, Float64(pi))
    wphi ./= pi
    g_avg = 0.0
    @inbounds for i in 1:nr
        ri = r[i]
        for j in 1:nr
            rj = r[j]
            sphi = 0.0
            for m in 1:nphi
                sphi += wphi[m] * hole_g_ind(ri, 0.0, rj * cos(phi[m]), rj * sin(phi[m]), a)
            end
            g_avg += pr[i] * pr[j] * sphi
        end
    end
    return (dDelta=-(q_star^2) * g_avg, dDelta_point=dDelta_point, spill_fraction=spill)
end

"""
    qp_image_gap_reduction_slot(a, q_star, R_qp; nx=14, nk=36, nu=36, lambda_z=0.0, inv_qtf=0.0)

Numerically integrated electrostatic image reduction delta_Delta_img > 0 (in E_C) of a
Gaussian QP + QH pair (charge +-q_star e, Gaussian radius R_qp, in l_B)
centered in an infinite coplanar slot |x| < a between two 2D metallic lakes
|x| > a. Along y the Gaussian convolution is exact in Fourier space:
    int rho_y(y) rho_y(y') cos(k (y - y')) dy dy' = exp(-k^2 R_qp^2 / 2).
Along x the Gaussian is restricted to |x| < r_frac * a.
Returns `(dDelta, dDelta_point, spill_fraction)`.
"""
function qp_image_gap_reduction_slot(
    a::Real,
    q_star::Real,
    R_qp::Real;
    nx::Int=14,
    nk::Int=36,
    nu::Int=36,
    lambda_z::Real=0.0,
    inv_qtf::Real=0.0,
    r_frac::Real=0.95,
)
    c_pt = slot_self_energy_coeff(; nk=nk, nu=nu, lz=lambda_z / a, inv_chi=inv_qtf / a)
    dDelta_point = (q_star^2) * c_pt / a
    if R_qp <= 1e-6 * a
        return (dDelta=dDelta_point, dDelta_point=dDelta_point, spill_fraction=0.0)
    end
    xcut = r_frac * a
    spill = erfc(xcut / R_qp)
    xg, wx = gauss_legendre(nx, Float64(-xcut), Float64(xcut))
    px = exp.(-(xg ./ R_qp) .^ 2) .* wx
    px ./= sum(px)

    xa = xg ./ Float64(a)
    R_a = Float64(R_qp / a)
    lz = Float64(lambda_z / a)
    inv_chi = Float64(inv_qtf / a)

    dmin = minimum(1.0 .- abs.(xa))
    scale = 1.0 / max(min(dmin, R_a), 0.08)
    s, ws = gauss_legendre(nk, -22.0, log(20.0 * scale))

    g_avg = 0.0
    for m in eachindex(s)
        k = exp(s[m])
        fy = exp(-0.5 * (k * R_a)^2)
        if fy < 1e-15
            continue
        end
        G = _slot_ky_kernel_solve(k, xa, xa; nu=nu, lz=lz, inv_chi=inv_chi)
        g_avg += (2.0 / pi) * ws[m] * k * fy * dot(px, G * px) / Float64(a)
    end
    return (dDelta=-(q_star^2) * g_avg, dDelta_point=dDelta_point, spill_fraction=spill)
end

# ---------------------------------------------------------------------------
# 5. Short-range LLL Haldane pseudopotential shift inside a circular hole
# ---------------------------------------------------------------------------

"""
    haldane_pseudopotential_shift_hole(a, m_max=5; nr=60)

Compute the shift delta V_m^(0)(a) (in E_C) of the LLL Haldane pseudopotentials
for a pair of electrons whose center of mass sits at the center of a circular
incompressible hole of radius a (in l_B) surrounded by grounded 2D metal r > a.

For a pair with COM R = 0 and relative coordinate r = r_1 - r_2 (so r_1 = r/2,
r_2 = -r/2, both inside the hole whenever r < 2a), the LLL relative wavefunction
squared is:
    |phi_m(r)|^2 = (1 / (4 pi l_B^2 m!)) (r^2 / (4 l_B^2))^m exp(-r^2 / (4 l_B^2)).
(Check: int_0^inf 2 pi r |phi_m(r)|^2 dr = int_0^inf (u^m / m!) e^-u du = 1,
and <1/r>_m = (1 / (2 l_B)) * Gamma(m + 1/2) / m! = sqrt(pi)/2 * (2m-1)!!/(2^m m!),
giving V_0 = sqrt(pi)/2 = 0.886227, V_1 = sqrt(pi)/4 = 0.443113, V_3 = 15 sqrt(pi)/96 = 0.276946.)

Return bare V_m, the induced pair matrix element integrated to 2*r_frac*a,
and the pair probability inside this cutoff. The relative change of V_1-V_3
uses the bare pair difference as its denominator. A many-body gap requires a
separate interacting calculation.
"""
function haldane_pseudopotential_shift_hole(a::Real, m_max::Int=5; nr::Int=80, r_frac::Real=0.995)
    rmax = 2.0 * r_frac * Float64(a)
    r, wr = gauss_legendre(nr, 0.0, rmax)
    u = (r .^ 2) ./ 4.0
    v_bare = [0.5 * gamma(m + 0.5) / factorial(m) for m in 0:m_max]
    dv = zeros(Float64, m_max + 1)
    for i in eachindex(r)
        ri = r[i]
        # G_ind(r/2, -r/2) for electron-electron interaction (charge e^2)
        gind = hole_g_ind(0.5 * ri, 0.0, -0.5 * ri, 0.0, a)
        # Jacobian: 2 pi r dr * 1/(4 pi) = 0.5 r dr
        wbase = 0.5 * ri * wr[i] * exp(-u[i])
        for m in 0:m_max
            dv[m+1] += wbase * (u[i]^m / factorial(m)) * gind
        end
    end
    # Also compute fraction of m=1,3 weight inside r < 2a
    w_in = zeros(Float64, m_max + 1)
    for m in 0:m_max
        w_in[m+1] = sum(0.5 .* r .* wr .* exp.(-u) .* (u .^ m ./ factorial(m)))
    end
    return (v_bare=v_bare, dv=dv, weight_inside=w_in)
end

# ---------------------------------------------------------------------------
# 6. Embedded-strip width with image-charge screening and collapse
# ---------------------------------------------------------------------------

"""
    csg_half_width(delta_mu, g_nu)

Embedded straight-strip half-width a in l_B for an approximately linear
background filling gradient g_nu in inverse l_B and jump delta_mu in E_C.
In these units a^2 = 2 delta_mu/(pi g_nu) (Pikus–Efros and Efros 1999,
Eq. labelled shk for the full width 2a).
"""
csg_half_width(delta_mu::Real, g_nu::Real) =
    delta_mu <= 0 ? 0.0 : sqrt(2.0 * delta_mu / (pi * g_nu))

"""
    solve_strip_width_sc(Delta_h, q_star, g_nu; c_geom=hole_self_energy_coeff(), R_reg=0.0)

Solve the local embedded-strip and image-charge model for the largest positive strip
half-width a (in l_B):

    Delta_s(a) = Delta_h - c_geom * q_star^2 / sqrt(a^2 + R_reg^2)
    a          = sqrt( 2 * (Delta_s(a) / q_star) / (pi * g_nu) ).

Note: for R_reg = 0, this reduces to the exact depressed cubic
    a^3 - A * a + B = 0,
where A = 2 Delta_h / (pi q_star g_nu) and B = 2 c_geom q_star / (pi g_nu).
A positive root exists iff discriminant 4 A^3 - 27 B^2 >= 0, giving the
EXACT analytical saddle-node collapse threshold:
    a_c       = (3/2) * c_geom * q_star^2 / Delta_h,
    Delta_s_c = (1/3) * Delta_h,
    g_nu_c    = (8 / (27 pi)) * Delta_h^3 / (c_geom^2 * q_star^5).

At the double root the marginal strip counts as surviving. For R_reg>0
bracket the upper root above the minimum of x-A+B/sqrt(x+R_reg^2), x=a^2.
The reported a_c_exact and g_c_exact always refer to the point model.
If there is no positive root the returned width, gap and ratio are zero.
"""
function solve_strip_width_sc(
    Delta_h::Real,
    q_star::Real,
    g_nu::Real;
    c_geom::Real=hole_self_energy_coeff(),
    R_reg::Real=0.0,
)
    Delta_h >= 0 && q_star > 0 && g_nu > 0 && c_geom >= 0 && R_reg >= 0 ||
        throw(ArgumentError("invalid strip gap, charge, gradient, coefficient or radius"))
    A = 2 * Delta_h / (pi * q_star * g_nu)
    B = 2 * c_geom * q_star / (pi * g_nu)
    a_bare = sqrt(A)
    a_c_exact = c_geom == 0 ? 0.0 : 1.5 * c_geom * q_star^2 / Delta_h
    g_c_exact = c_geom == 0 ? Inf : 8 * Delta_h^3 / (27pi * c_geom^2 * q_star^5)

    if iszero(A) || (iszero(R_reg) && g_nu > g_c_exact)
        a = 0.0
    elseif iszero(B)
        a = a_bare
    elseif iszero(R_reg) && g_nu == g_c_exact
        a = a_c_exact
    else
        # For a point charge the upper cubic root lies above sqrt(A/3).
        # With regularization the residual is convex in x=a^2, so the upper
        # branch starts at its constrained minimum on x>=0.
        lo = iszero(R_reg) ? A / 3 : max(0.0, cbrt(B / 2)^2 - R_reg^2)
        hi = A
        residual(x) = x - A + B / sqrt(x + R_reg^2)
        if R_reg > 0 && residual(lo) >= 0
            a = iszero(residual(lo)) ? sqrt(lo) : 0.0
        else
            while true
                mid = lo + (hi - lo) / 2
                (mid == lo || mid == hi) && break
                if residual(mid) > 0
                    hi = mid
                else
                    lo = mid
                end
            end
            a = sqrt(hi)
        end
    end
    ratio = iszero(A) ? 0.0 : (a / a_bare)^2
    return (; survived=a > 0, a, a_bare, Delta_s=Delta_h * ratio, ratio, a_c_exact, g_c_exact)
end

end # module
