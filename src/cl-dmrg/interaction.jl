# interaction.jl — two-body matrix elements on the cylinder (node cl-dmrg)
#
# Conventions (dictionary.tex): lengths in ℓ_B, energies in E_C = e²/(4π ε ε0 ℓ_B).
# Cylinder of circumference L (periodic direction y), Landau gauge A = (0, B x, 0); orbital k has
# k_y = κ k, κ = 2π/L, and is centred at X_k = κ k.  Projected interaction in LL n:
#     Ṽ(q) = V(q) F_n(q)²,  V(q) = 2π F(q)/q  (Coulomb),  F_n(q) = L_n(q²/2) e^{-q²/4}.
#
# Derivation (nodes/cl-dmrg.md, "Hamiltonian"): with q = (q_x, κ t),
#     H_2b = ½ Σ_{k,k',t} V(t, k-k'-t) c†_{k-t} c†_{k'+t} c_{k'} c_k ,
#     V(t,s) = (1/L) ∫ dq_x/(2π) Ṽ(√(q_x²+κ²t²)) cos(q_x κ s).
# For Coulomb the t = 0 (direct) line is log-divergent at q_x → 0; with a uniform neutralising
# background and fixed N it is replaced exactly by ½ Σ_{k≠k'} W(k-k') δn_k δn_k',
#     W(s) = (1/L) ∫ dq_x/(2π) Ṽ(q_x,0) [cos(q_x κ s) − 1],   δn_k = n_k − ν,
# (dropping the background's own Fourier components at q_x = jL, j≠0, which are O(e^{-L²/4})).
# Energy convention: each electron also interacts with its own periodic images, so that
#     E_total = ⟨H_MPO⟩ + N ε_self,  ε_self = Σ_{t≥1} V(t,0) − ½ ∫ d²q/(2π)² Ṽ(q),
# which makes a filled LL have E/N = −½∫d²q/(2π)² Ṽ exactly at every L (−√(π/8) for n=0, F=1).

using QuadGK
using LinearAlgebra

# ---------------------------------------------------------------- form factors
"Laguerre polynomial L_n(x) for n = 0, 1, 2."
function laguerre(n::Int, x::Real)
    n == 0 && return one(x)
    n == 1 && return 1 - x
    n == 2 && return 1 - 2x + x^2 / 2
    error("laguerre: n=$n not implemented")
end

"""
    ff_square_well(q, w)

Thickness form factor F(q) (dictionary) of the lowest subband of an infinite square well of width
`w` (in ℓ_B), ρ(z) = (2/w) sin²(πz/w). Closed form derived with sympy (scratch/cl-dmrg), checked
against direct quadrature in test/cl-dmrg.
"""
function ff_square_well(q::Real, w::Real)
    x = q * w
    x == 0 && return 1.0
    # e(x) = x − 1 + e^{−x} = Σ_{k≥2} (−x)^k/k!, by series for small x (avoids cancellation)
    if x < 0.5
        e, term = 0.0, -x
        for k in 2:30
            term *= -x / k
            e += term
        end
    else
        e = x + expm1(-x)
    end
    num = 3x^5 + 20π^2 * x^3 + 32π^4 * e
    return num / (x^2 * (x^2 + 4π^2)^2)
end

"F(q) by direct double quadrature (nested 120-point Gauss–Legendre) for ρ on [0, w] (test helper)."
function ff_quadrature(q::Real, ρ::Function, w::Real)
    x, wt = _gauss_legendre(120)
    tot = 0.0
    for (ξ, ω) in zip(x, wt)
        z = w * (ξ + 1) / 2
        inner = 0.0
        for (η, μ) in zip(x, wt)
            zp = z * (η + 1) / 2
            inner += μ * z / 2 * ρ(zp) * exp(-q * (z - zp))
        end
        tot += ω * w / 2 * ρ(z) * inner
    end
    return 2tot
end

# ---------------------------------------------------------------- interaction spec
"""
    CylInteraction(L; n=0, thickness=0.0, kind=:coulomb, pseudo=Dict())

`kind = :coulomb`: Ṽ(q) = (2π/q) F(q) L_n(q²/2)² e^{-q²/2}, F = square-well form factor of width
`thickness` (ℓ_B; 0 = zero thickness).
`kind = :pseudo`: Ṽ(q) = 4π Σ_m u_m L_m(q²) e^{-q²/2}, so that the plane pseudopotentials
(dictionary, LLL) are V_m = u_m (short-range, no background).
"""
struct CylInteraction
    L::Float64
    κ::Float64
    n::Int
    thickness::Float64
    kind::Symbol
    pseudo::Dict{Int,Float64}
    rows::Dict{Int,Vector{Float64}}   # cache: t => [V(t,s) for s = 0:end]
    μ::Float64                        # screening of the t = 0 line (see Wmu); 0 = bare
end
CylInteraction(L; n=0, thickness=0.0, kind=:coulomb, pseudo=Dict{Int,Float64}(), μ=0.0) =
    CylInteraction(Float64(L), 2π / L, n, Float64(thickness), kind, Dict{Int,Float64}(pseudo),
                   Dict{Int,Vector{Float64}}(), Float64(μ))

formfactor(I::CylInteraction, q) = I.thickness == 0 ? 1.0 : ff_square_well(q, I.thickness)

"q·Ṽ(q): finite at q = 0 for Coulomb (=2π F(0) L_n(0)² = 2π)."
function qVtilde(I::CylInteraction, q::Real)
    if I.kind == :coulomb
        return 2π * formfactor(I, q) * laguerre(I.n, q^2 / 2)^2 * exp(-q^2 / 2)
    elseif I.kind == :pseudo
        s = 0.0
        for (m, u) in I.pseudo
            s += u * lagm(m, q^2)
        end
        return q * 4π * s * exp(-q^2 / 2)
    end
    error("unknown kind $(I.kind)")
end
function Vtilde(I::CylInteraction, q::Real)
    if I.kind == :pseudo
        s = 0.0
        for (m, u) in I.pseudo
            s += u * lagm(m, q^2)
        end
        return 4π * s * exp(-q^2 / 2)
    end
    return qVtilde(I, q) / q
end

"Laguerre L_m(x), any m (three-term recursion)."
function lagm(m::Int, x::Real)
    m == 0 && return one(x)
    a, b = one(x), 1 - x
    for k in 1:m-1
        a, b = b, ((2k + 1 - x) * b - k * a) / (k + 1)
    end
    return b
end

const QMAX = 14.0   # e^{-q²/2} < 1e-42 beyond; integrands are negligible

"V(t,s) by adaptive quadrature (reference implementation, used in tests)."
function Vts_adaptive(I::CylInteraction, t::Integer, s::Integer)
    I.kind == :coulomb && t == 0 && error("V(0,s) diverges for Coulomb; use Wreg")
    qy = I.κ * t
    f(qx) = Vtilde(I, hypot(qx, qy)) * cos(qx * I.κ * s)
    # split into periods of the cosine for robust oscillatory quadrature
    nper = max(1, ceil(Int, abs(I.κ * s) * QMAX / (2π)))
    pts = range(0.0, QMAX; length=nper + 1)
    val = quadgk(f, pts...; rtol=1e-13, atol=1e-17)[1]
    return 2 * val / (2π * I.L)
end

"W(s) by adaptive quadrature (reference implementation, used in tests)."
function Wreg_adaptive(I::CylInteraction, s::Integer)
    s == 0 && return 0.0
    f(qx) = qx == 0 ? 0.0 : qVtilde(I, qx) / qx * (cos(qx * I.κ * s) - 1)
    nper = max(1, ceil(Int, abs(I.κ * s) * QMAX / (2π)))
    pts = range(0.0, QMAX; length=nper + 1)
    val = quadgk(f, pts...; rtol=1e-13, atol=1e-17)[1]
    return 2 * val / (2π * I.L)
end

# ---- fast evaluation: one composite Gauss–Legendre grid in q_x per t, reused for all s.
# Panels: geometric grading towards q_x = 0 below c = min(max(κ|t|, 1e-3), 0.2) (resolves the
# near-singularity 1/√(q_x²+κ²t²)), then uniform panels of width 0.2 up to QMAX; 32 nodes per
# panel (resolves cos(q_x κ s) for κ s ≲ 150).
const _GLN = 32
function _gauss_legendre(n)
    # Golub–Welsch
    β = [k / sqrt(4k^2 - 1) for k in 1:n-1]
    J = SymTridiagonal(zeros(n), β)
    E = eigen(J)
    return E.values, 2 .* E.vectors[1, :] .^ 2
end
const _GL = _gauss_legendre(_GLN)

function _qgrid(c)
    edges = Float64[0.0]
    # geometric panels from c·2^-30 to c
    for k in 30:-1:0
        push!(edges, c * 2.0^(-k))
    end
    x = c
    while x < QMAX
        x = min(x + 0.2, QMAX)
        push!(edges, x)
    end
    xs = Float64[]; ws = Float64[]
    for i in 1:length(edges)-1
        a, b = edges[i], edges[i+1]
        for (ξ, ω) in zip(_GL...)
            push!(xs, (a + b) / 2 + (b - a) / 2 * ξ)
            push!(ws, (b - a) / 2 * ω)
        end
    end
    return xs, ws
end

"Row [V(t,s) for s = 0:smax] (cached; t ≠ 0 for Coulomb)."
function Vrow(I::CylInteraction, t::Integer, smax::Integer)
    t = abs(t)
    r = get(I.rows, t, nothing)
    if r !== nothing && length(r) > smax
        return r
    end
    I.kind == :coulomb && t == 0 && error("V(0,s) diverges for Coulomb; use Wreg")
    smax = max(smax, 64)
    qy = I.κ * t
    xs, ws = _qgrid(min(max(abs(qy), 1e-3), 0.2))
    fx = [Vtilde(I, hypot(x, qy)) for x in xs] .* ws
    row = [2 * sum(fx[i] * cos(xs[i] * I.κ * s) for i in eachindex(xs)) / (2π * I.L) for s in 0:smax]
    I.rows[t] = row
    return row
end

"V(t,s) for t ≠ 0, or any t for :pseudo (see header). Units E_C."
Vts(I::CylInteraction, t::Integer, s::Integer) = Vrow(I, t, abs(s))[abs(s)+1]

"W(s) = (1/L)∫dq_x/(2π) Ṽ(q_x,0)[cos(q_x κ s) − 1] (Coulomb t = 0 line with background)."
function Wreg(I::CylInteraction, s::Integer)
    s == 0 && return 0.0
    r = get(I.rows, -1, nothing)    # key -1 stores W
    if r === nothing || length(r) <= abs(s)
        smax = max(2 * abs(s), 64)
        xs, ws = _qgrid(0.05)
        fx = [qVtilde(I, x) / x for x in xs] .* ws
        r = [2 * sum(fx[i] * (cos(xs[i] * I.κ * s) - 1) for i in eachindex(xs)) / (2π * I.L) for s in 0:smax]
        I.rows[-1] = r
    end
    return r[abs(s)+1]
end

"""
    Wmu(I, s)

Regulated t = 0 (direct) line, H2 of nodes/cl-dmrg.md: on the q_y = 0 line only, 1/|q_x| in Ṽ is
replaced by 1/√(q_x² + μ²):  W_μ(s) = (1/L)∫dq_x/(2π) (q_xṼ(q_x,0)) cos(q_xκs)/√(q_x²+μ²).
Ṽ stays ≥ 0 on every line, so H stays positive semidefinite (a tapered W(d) does not — that
made the energy unbounded below, see Unresolved). W_μ decays like e^{−μκs}; μ → 0 recovers the
Coulomb energy (with δN = 0 the divergent constant drops), extrapolated in μ.
"""
function Wmu(I::CylInteraction, s::Integer)
    I.μ > 0 || error("Wmu needs μ > 0")
    r = get(I.rows, -2, nothing)
    if r === nothing || length(r) <= abs(s)
        smax = max(2 * abs(s), 64)
        xs, ws = _qgrid(min(I.μ, 0.05))
        fx = [qVtilde(I, x) / hypot(x, I.μ) for x in xs] .* ws
        r = [2 * sum(fx[i] * cos(xs[i] * I.κ * s) for i in eachindex(xs)) / (2π * I.L) for s in 0:smax]
        I.rows[-2] = r
    end
    return r[abs(s)+1]
end

"Direct (t = 0) δn δn coefficient used everywhere: W_μ if μ > 0, else the bare W."
Wdir(I::CylInteraction, s::Integer) = I.μ > 0 ? Wmu(I, s) : Wreg(I, s)

"∫ d²q/(2π)² Ṽ(q) = (1/2π) ∫_0^∞ q Ṽ(q) dq."
I2D(I::CylInteraction) = quadgk(q -> qVtilde(I, q), 0.0, QMAX; rtol=1e-14)[1] / (2π)

"Plane pseudopotential V_m (dictionary formula), for checks."
Vm_plane(I::CylInteraction, m::Int) =
    quadgk(q -> qVtilde(I, q) * lagm(m, q^2) * exp(-q^2 / 2), 0.0, QMAX; rtol=1e-14)[1] / (2π)

# ---------------------------------------------------------------- coefficients in MPO form
#
# Antisymmetrised: for i<j (created), l<m (annihilated), i+j = l+m, the coefficient of
# c†_i c†_j c_m c_l is A = V(i-l, m-i) − V(m-i, i-l).  Writing the outer pair at a < b and the
# inner pair at a' = a+g < b' = b-g with inner span d = b'-a' ≥ 1 and gap g ≥ 1:
#     A = C_g(d) = V(g, g+d) − V(g+d, g),
# for both "outer created" and "outer annihilated" terms (they are Hermitian conjugates).
# Jordan–Wigner (nodes/cl-dmrg.md): c†_a c†_b c_{b'} c_{a'} = + a†_a F…F a_{a'} a_{b'} F…F a†_b
# with g−1 string operators F in each gap; the Hermitian conjugate likewise with a ↔ a†.
# g = 0 is the diagonal: n_i n_j with V(0,d) − V(d,0); for Coulomb the direct part V(0,d) is the
# background-subtracted W(d) acting on δn δn, the exchange −V(d,0) on n n.

Cg(I::CylInteraction, g::Integer, d::Integer) = Vts(I, g, g + d) - Vts(I, g + d, g)

"""
    HamSpec

Translation-invariant Hamiltonian on the orbital chain:
  H = Σ_{a,g≥1,d≥1} C[g][d] (a†_a F^{g-1} a_{a+g} a_{a+g+d} F^{g-1} a†_{a+2g+d} + h.c.)
    + Σ_{i<j} Dn[j-i] n_i n_j + Σ_{i<j} Ddn[j-i] δn_i δn_j .
Sequences are truncated where |coefficient| < tol (recorded).
"""
struct HamSpec
    C::Vector{Vector{Float64}}   # C[g][d], g = 1..gmax
    Dn::Vector{Float64}          # Dn[d], d = 1..
    Ddn::Vector{Float64}         # Ddn[d], d = 1..
    ν::Float64
    tol::Float64
end

"""
    hamspec(I, ν; tol=1e-9, dmax_direct=…)

Build coefficient sequences. Off-diagonal and exchange sequences are cut where they fall below
`tol` (relative to the largest coefficient, checked over a window). The Coulomb direct sequence
W(d) grows like −(2/L) log d and is kept for d ≤ dmax_direct (tapering is done in the MPO fit).
"""
function hamspec(I::CylInteraction, ν; tol=1e-9, dmax_direct=0, dmax=4000, direct_cut=0)
    # gap sequences
    C = Vector{Vector{Float64}}()
    scale = abs(Vts(I, 1, 1)) + abs(I.kind == :coulomb ? Wreg(I, 1) : Vts(I, 0, 1))
    g = 1
    while true
        seq = Float64[]
        small = 0
        for d in 1:dmax
            c = Cg(I, g, d)
            push!(seq, c)
            small = abs(c) < tol * scale ? small + 1 : 0
            small >= 8 && break
        end
        # trim trailing small values
        while !isempty(seq) && abs(seq[end]) < tol * scale
            pop!(seq)
        end
        isempty(seq) && break
        push!(C, seq)
        g += 1
    end
    # exchange / short-range diagonal
    Dn = Float64[]
    small = 0
    for d in 1:dmax
        c = I.kind == :coulomb ? -Vts(I, d, 0) : Vts(I, 0, d) - Vts(I, d, 0)
        push!(Dn, c)
        small = abs(c) < tol * scale ? small + 1 : 0
        small >= 8 && break
    end
    while !isempty(Dn) && abs(Dn[end]) < tol * scale
        pop!(Dn)
    end
    # Coulomb direct term: W(d) for d ≤ direct_cut, smooth cos² roll-off to 0 at 2·direct_cut
    # (range regulator of the 1D log interaction between orbital charge lines; its effect is
    # measured by varying direct_cut). direct_cut = 0: use dmax_direct sharp cut (tests only).
    if I.kind == :coulomb && I.μ > 0
        Ddn = Float64[]
        for d in 1:200000
            c = Wmu(I, d); push!(Ddn, c)
            abs(c) < tol * scale && d > 10 && break
        end
    elseif I.kind == :coulomb && direct_cut > 0
        # tapered bare W: NOT positive definite, energy unbounded below (kept for the record only)
        Ddn = [Wreg(I, d) * _taper(d, direct_cut) for d in 1:2direct_cut]
    else
        Ddn = I.kind == :coulomb ? [Wreg(I, d) for d in 1:dmax_direct] : Float64[]
    end
    return HamSpec(C, Dn, Ddn, Float64(ν), tol)
end

# Constant per orbital from the k = k' term ½ W_μ(0)⟨δn²⟩ = ½ W_μ(0) ν(1−ν) (μ > 0 only).
diag_const(I::CylInteraction, ν) = (I.kind == :coulomb && I.μ > 0) ? 0.5 * Wmu(I, 0) * ν * (1 - ν) : 0.0

_taper(d, rc) = d <= rc ? 1.0 : (d >= 2rc ? 0.0 : cos(π / 2 * (d - rc) / rc)^2)

"""
    energy_constants(I, spec)

Returns (S_V, I2D, ε_self) with S_V = Σ_{d≥1} V(d,0). For Coulomb the energy per electron is
E/N = e_orb/ν + ε_self, where e_orb is ⟨H_MPO⟩ per orbital (H_MPO = HamSpec Hamiltonian, with
n n exchange and δn δn direct terms), ε_self = S_V − I2D/2.  For :pseudo, E/N = e_orb/ν.
"""
function energy_constants(I::CylInteraction)
    I.kind == :coulomb || return (0.0, 0.0, 0.0)
    SV = 0.0
    for d in 1:10000
        v = Vts(I, d, 0)
        SV += v
        abs(v) < 1e-16 && break
    end
    i2 = I2D(I)
    return (SV, i2, SV - i2 / 2)
end
