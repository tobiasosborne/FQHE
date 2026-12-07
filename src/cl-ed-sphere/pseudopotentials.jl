# Two-body pseudopotentials on the Haldane sphere.
#
# Conventions (dictionary): energies in E_C = e²/(4π ε ε0 ℓ_B), lengths in ℓ_B, sphere radius
# R = √Q (in ℓ_B), shell l = Q + n for Landau level n, 2l+1 orbitals m = −l..l.
#
# Two prescriptions:
#
#  (a) :chord (default). The interaction is a function of the chord distance r = 2R sin(θ/2),
#      expanded as V(θ) = Σ_k c_k P_k(cos θ). Pair energies (Wooten & Macek 2014, arXiv:1408.5379,
#      eq. (10); their V_k = √Q c_k):
#          V_L = (−1)^{2Q+L} (2l+1)² Σ_{k=0}^{2l} c_k {L l l; k l l} (l k l; −Q 0 Q)².
#      Coulomb: 1/r = (1/R) Σ_k P_k (generating function), so c_k = 1/√Q.
#      Finite thickness: V(r) = ∫∫ dz dz' ρ(z)ρ(z') / √(r² + (z−z')²) = ∫_0^∞ du g(u)/√(r²+u²),
#      g(u) = 2∫dz ρ(z)ρ(z+u) (distribution of |z−z'|; ∫g = 1). With a = (u+√(u²+4R²))/2,
#      b = a − u one has a·b = R², a² + b² − 2ab cos θ = 2R²(1−cos θ) + u² = r² + u², hence
#      the exact expansion 1/√(r²+u²) = Σ_k b^k/a^{k+1} P_k(cos θ) and
#          c_k = ∫_0^∞ du g(u) b(u)^k / a(u)^{k+1}.
#      This is the 3D Coulomb interaction of two charges each displaced by the layer profile,
#      evaluated at the chord distance on the sphere (choice documented in the node file).
#
#  (b) :planar. Planar pseudopotentials V_m^{(n)} (dictionary formula) for any V(q),
#      placed on the sphere by V_L := V_{m = 2l − L}. Exact only as Q → ∞.
#
# Background: a uniform neutralising charge on the sphere interacts only through c_0, giving the
# constant E_bg = −N² c_0 / 2 (electron–background −N² c_0, background–background +N² c_0/2).
# c_0 can be recovered from the full V_L (all L, even and odd) by the sum rule
#          Σ_{L=0}^{2l} (2L+1) V_L = (2l+1)² c_0,
# which follows from eq. (10) with the 6j sum Σ_x (2x+1)(−1)^{a+b+x}{a b x; a b f} = √((2a+1)(2b+1)) δ_{f0}.

using WignerSymbols, QuadGK, SpecialFunctions

# ---------------------------------------------------------------- layer profiles

"""
    LayerProfile

Subband density ρ_z(z) (dictionary), lengths in ℓ_B. Constructors: `ZeroThickness()`,
`FangHoward(b)` (ρ = (b³/2) z² e^{−bz}, b in 1/ℓ_B), `SquareWell(w)` (ρ = (2/w) sin²(πz/w), 0<z<w).
"""
abstract type LayerProfile end
struct ZeroThickness <: LayerProfile end
struct FangHoward <: LayerProfile
    b::Float64
end
struct SquareWell <: LayerProfile
    w::Float64
end

profile_name(::ZeroThickness) = "zero"
profile_name(::FangHoward) = "fang-howard"
profile_name(::SquareWell) = "square-well"
"Width parameter written to output: 0, 1/b (Fang–Howard, ℓ_B), w (square well, ℓ_B)."
profile_width(::ZeroThickness) = 0.0
profile_width(p::FangHoward) = 1 / p.b
profile_width(p::SquareWell) = p.w

rho_z(p::FangHoward, z) = z < 0 ? 0.0 : p.b^3 / 2 * z^2 * exp(-p.b * z)
rho_z(p::SquareWell, z) = (0 ≤ z ≤ p.w) ? 2 / p.w * sin(π * z / p.w)^2 : 0.0
zmax(p::FangHoward) = 60 / p.b
zmax(p::SquareWell) = p.w

"g(u) = 2∫ dz ρ(z) ρ(z+u), u ≥ 0 (normalised: ∫_0^∞ g = 1)."
function g_autocorr(p::LayerProfile, u)
    zm = zmax(p) - u
    zm ≤ 0 && return 0.0
    2 * quadgk(z -> rho_z(p, z) * rho_z(p, z + u), 0.0, zm; rtol = 1e-12)[1]
end

"""
    GTable(profile)

g(u) tabulated once on a 400-point Gauss–Legendre rule on [0, zmax] (nodes u_i, weights w_i):
∫_0^∞ du g(u) f(u) ≈ Σ_i w_i g(u_i) f(u_i) for smooth f. Normalisation Σ w g is checked = 1.
"""
struct GTable
    u::Vector{Float64}
    wg::Vector{Float64}       # w_i g(u_i)
end
const _G_CACHE = Dict{LayerProfile,GTable}()
function gtable(p::LayerProfile)
    get!(_G_CACHE, p) do
        xs, ws = gauss(400, 0.0, zmax(p))
        wg = [w * g_autocorr(p, u) for (u, w) in zip(xs, ws)]
        abs(sum(wg) - 1) < 1e-8 || error("g(u) normalisation off by $(sum(wg) - 1) for $p")
        GTable(xs, wg)
    end
end

"Thickness form factor F(q) = ∫_0^∞ du g(u) e^{−qu} (equals the dictionary double integral)."
formfactor(::ZeroThickness, q) = 1.0
formfactor(p::LayerProfile, q) = _ff(gtable(p), Float64(q))
function _ff(G::GTable, q::Float64)
    s = 0.0
    @inbounds for i in eachindex(G.u)
        s += G.wg[i] * exp(-q * G.u[i])
    end
    s
end

"Callable V(q) = 2π F(q)/q (E_C ℓ_B²) of a layer profile."
struct CoulombFF{P<:LayerProfile} <: Function
    p::P
end
(c::CoulombFF)(q) = 2π * formfactor(c.p, q) / q

# ---------------------------------------------------------------- Legendre coefficients c_k

"Legendre coefficients c_k (k = 0..kmax) of the chord-distance interaction, units E_C."
legendre_coeffs(::ZeroThickness, twoQ::Integer, kmax::Integer) = fill(1 / sqrt(twoQ / 2), kmax + 1)

function legendre_coeffs(p::LayerProfile, twoQ::Integer, kmax::Integer)
    R = sqrt(twoQ / 2)
    G = gtable(p)
    c = zeros(kmax + 1)
    for (u, wg) in zip(G.u, G.wg)
        a = (u + sqrt(u^2 + 4R^2)) / 2
        r = (a - u) / a
        t = wg / a
        for k in 0:kmax
            c[k+1] += t
            t *= r
        end
    end
    c
end

# ---------------------------------------------------------------- sphere pseudopotentials

const _PP_CACHE = Dict{Tuple{Int,Int,LayerProfile,Symbol,Any},Vector{Float64}}()

"""
    sphere_pseudopotentials(twoQ, n, c) -> V (Vector, V[L+1] = V_L, L = 0..2l)

Pair energies in shell l = Q + n from Legendre coefficients c (c[k+1] = c_k, k = 0..2l),
Wooten–Macek eq. (10). Units of c (E_C).
"""
function sphere_pseudopotentials(twoQ::Integer, n::Integer, c::AbstractVector)
    twol = twoQ + 2n
    l = twol // 2
    Q = twoQ // 2
    length(c) ≥ twol + 1 || throw(ArgumentError("need c_k up to k = 2l = $twol"))
    t3 = [Float64(wigner3j(BigFloat, l, k, l, -Q, 0, Q))^2 for k in 0:twol]
    V = zeros(twol + 1)
    for L in 0:twol
        s = 0.0
        for k in 0:twol
            t3[k+1] == 0 && continue
            s += c[k+1] * Float64(wigner6j(BigFloat, L, l, l, k, l, l)) * t3[k+1]
        end
        V[L+1] = (iseven(twoQ + L) ? 1 : -1) * (twol + 1)^2 * s
    end
    V
end

"""
    pseudopotentials(twoQ; n=0, profile=ZeroThickness(), prescription=:chord, Vq=nothing)

Sphere pair energies V_L (L = 0..2l, vector index L+1) in E_C for monopole 2Q and LL n.
`prescription = :chord` (default; Coulomb × layer profile at chord distance) or `:planar`
(planar V_m^{(n)} of `Vq` (q ↦ V(q) in E_C ℓ_B², default 2πF(q)/q), mapped by m = 2l − L).
"""
function pseudopotentials(twoQ::Integer; n::Integer = 0, profile::LayerProfile = ZeroThickness(),
                          prescription::Symbol = :chord, Vq = nothing)
    twol = twoQ + 2n
    key = (twoQ, n, profile, prescription, Vq)
    haskey(_PP_CACHE, key) && return copy(_PP_CACHE[key])
    V = if prescription == :chord
        Vq === nothing || throw(ArgumentError(":chord takes a layer profile, not V(q)"))
        sphere_pseudopotentials(twoQ, n, legendre_coeffs(profile, twoQ, twol))
    elseif prescription == :planar
        f = Vq === nothing ? CoulombFF(profile) : Vq
        Vm = Base.invokelatest(planar_pseudopotentials, f, n, twol)   # function barrier
        [Vm[twol-L+1] for L in 0:twol]
    else
        throw(ArgumentError("prescription must be :chord or :planar"))
    end
    _PP_CACHE[key] = V
    copy(V)
end

"c_0 from the full set of V_L by the sum rule Σ(2L+1)V_L = (2l+1)² c_0."
function monopole_c0(V::AbstractVector)
    twol = length(V) - 1
    sum((2L + 1) * V[L+1] for L in 0:twol) / (twol + 1)^2
end

"Background (uniform neutralising charge) energy −N² c_0/2, units E_C."
background_energy(N::Integer, V::AbstractVector) = -N^2 * monopole_c0(V) / 2

# ---------------------------------------------------------------- planar pseudopotentials

"LL form factor F_n(q) = L_n(q²/2) e^{−q²/4} (dictionary)."
ll_formfactor(n::Integer, q) = laguerre(n, q^2 / 2) * exp(-q^2 / 4)

"Laguerre polynomial L_m(x) by the three-term recurrence."
function laguerre(m::Integer, x)
    m == 0 && return one(x)
    a, b = one(x), 1 - x
    for k in 1:m-1
        a, b = b, ((2k + 1 - x) * b - k * a) / (k + 1)
    end
    b
end

"""
    planar_pseudopotentials(Vq, n, mmax) -> V (V[m+1] = V_m^{(n)}, m = 0..mmax)

Dictionary formula V_m^{(n)} = ∫ d²q/(2π)² V(q) F_n(q)² L_m(q²) e^{−q²/2}
= ∫_0^∞ dq q/(2π) V(q) F_n(q)² L_m(q²) e^{−q²/2}; `Vq` in E_C ℓ_B².
"""
function planar_pseudopotentials(Vq, n::Integer, mmax::Integer; rtol = 1e-10)
    [quadgk(q -> q / (2π) * Vq(q) * ll_formfactor(n, q)^2 * laguerre(m, q^2) * exp(-q^2 / 2),
            0.0, 4.0, 8.0, 16.0, Inf; rtol, atol = 1e-13)[1] for m in 0:mmax]
end
