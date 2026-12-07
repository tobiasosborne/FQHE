# Node cl-ed-torus: exact diagonalisation on the torus with full magnetic-translation symmetry.
#
# Units: lengths in ℓ_B, momenta in 1/ℓ_B, energies in E_C = e²/(4πεε₀ℓ_B) (dictionary.tex).
# Formulation (derived in nodes/cl-ed-torus.md, "Formulation"):
#   guiding centres R with [R_x, R_y] = i ℓ_B² (charge −e, B>0);
#   t(d) = exp(i d×R) translates R by d;  torus lattice a1, a2 with a1×a2 = 2π N_φ;
#   one-particle space = clock/shift representation: U = t(a2/N_φ), V = t(a1/N_φ),
#   U|j⟩ = e^{i(2πj+θ2)/N_φ}|j⟩, V|j⟩ = |j+1⟩, V|N_φ−1⟩ = e^{iθ1}|0⟩  (so t(a_i) = e^{iθ_i});
#   for q = m1 b1 + m2 b2 (reciprocal lattice, b_i·a_j = 2πδ_ij):
#   e^{iq·R} = U^{−m1} V^{m2} e^{iπ m1 m2/N_φ}.
#   H = (1/2A) Σ_{q≠0} W(q) :ρ̄(q)ρ̄(−q): + N ξ/2,   W(q) = V(q) F_n(q)²,
#   ρ̄(q) = Σ_i e^{iq·R_i}, ξ = Madelung (self-image) constant of the interaction.
module ClEdTorus

using LinearAlgebra, SparseArrays
using SpecialFunctions: erfc, erf
using QuadGK: quadgk
using KrylovKit: eigsolve
using Base.Threads: @threads, nthreads

export Torus, oblique_torus, rect_torus, hex_torus, area,
       laguerre, ll_formfactor, coulomb_W, pseudopotential_W, fang_howard_F, square_well_F,
       plane_pseudopotential, madelung_point, madelung_thick,
       Interaction, interaction, pair_tables, onebody_matrix, onebody_from_grid,
       TorusProblem, Sector, build_sector, sector_hamiltonian, sector_dim, sector_eigs,
       full_basis, full_hamiltonian, translation_gcd, spectrum_all_sectors, momentum_vector,
       translation_matrix_V, density_matrix

# ---------------------------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------------------------
"""Torus with lattice vectors a1, a2 (a1×a2 = 2πN_φ ℓ_B²), reciprocal b1, b2, twists θ1, θ2."""
struct Torus
    Nphi::Int
    a1::NTuple{2,Float64}
    a2::NTuple{2,Float64}
    b1::NTuple{2,Float64}
    b2::NTuple{2,Float64}
    θ1::Float64
    θ2::Float64
end

cross2(u, v) = u[1]*v[2] - u[2]*v[1]

function Torus(Nphi::Integer, a1, a2; θ=(0.0, 0.0))
    A = cross2(a1, a2)
    A > 0 || throw(ArgumentError("need a1×a2 > 0"))
    isapprox(A, 2π*Nphi; rtol=1e-10) || throw(ArgumentError("a1×a2 = $A ≠ 2πN_φ"))
    b1 = (2π*a2[2]/A, -2π*a2[1]/A)
    b2 = (-2π*a1[2]/A, 2π*a1[1]/A)
    Torus(Int(Nphi), Float64.(Tuple(a1)), Float64.(Tuple(a2)), b1, b2, Float64(θ[1]), Float64(θ[2]))
end

"""a1 = (L1,0), a2 = L2(cos φ, sin φ) with L1/L2 = aspect and L1 L2 sin φ = 2πN_φ."""
function oblique_torus(Nphi::Integer; aspect=1.0, angle=π/2, θ=(0.0, 0.0))
    s = sin(angle)
    L1 = sqrt(2π*Nphi*aspect/s)
    L2 = sqrt(2π*Nphi/(aspect*s))
    Torus(Nphi, (L1, 0.0), (L2*cos(angle), L2*s); θ)
end
"""Rectangular torus, L1 along x, L2 along y, aspect = L1/L2 (dictionary 'Torus')."""
rect_torus(Nphi::Integer; aspect=1.0, θ=(0.0, 0.0)) = oblique_torus(Nphi; aspect, angle=π/2, θ)
"""Hexagonal torus: |a1| = |a2|, angle π/3."""
hex_torus(Nphi::Integer; θ=(0.0, 0.0)) = oblique_torus(Nphi; aspect=1.0, angle=π/3, θ)
area(T::Torus) = cross2(T.a1, T.a2)
qvec(T::Torus, m1, m2) = (m1*T.b1[1] + m2*T.b2[1], m1*T.b1[2] + m2*T.b2[2])

# ---------------------------------------------------------------------------------------------
# Interactions (functions of |q| in 1/ℓ_B, returning W(q) in E_C ℓ_B²)
# ---------------------------------------------------------------------------------------------
"""Laguerre polynomial L_n(x) by the three-term recurrence."""
function laguerre(n::Integer, x)
    n == 0 && return one(x)
    p0, p1 = one(x), 1 - x
    for k in 1:n-1
        p0, p1 = p1, ((2k + 1 - x)*p1 - k*p0)/(k + 1)
    end
    p1
end
"""LL form factor F_n(q) = L_n(q²/2) e^{−q²/4} (dictionary)."""
ll_formfactor(n::Integer, q) = laguerre(n, q^2/2)*exp(-q^2/4)

"""Coulomb projected to LL n with thickness form factor F: W(q) = 2πF(q)/q · F_n(q)²."""
coulomb_W(n::Integer=0; F=q -> 1.0) = q -> 2π*F(q)/q*ll_formfactor(n, q)^2

"""Pseudopotential interaction W(q) = 4π Σ_m V_m L_m(q²) e^{−q²/2}: planar V_m are the given
numbers (dictionary 'Haldane pseudopotentials' with the orthogonality of L_m e^{−t/2})."""
function pseudopotential_W(Vm::AbstractDict)
    q -> 4π*sum(v*laguerre(m, q^2) for (m, v) in Vm)*exp(-q^2/2)
end

"""Fang–Howard thickness form factor F(q) for ρ_z = (b³/2)z²e^{−bz}; argument q in 1/ℓ_B,
b in 1/ℓ_B.  F = (8 + 9t + 3t²)/(8(1+t)³), t = q/b (checked against the definition in tests)."""
fang_howard_F(b) = q -> (t = q/b; (8 + 9t + 3t^2)/(8*(1 + t)^3))

"""Infinite square well of width w (ℓ_B), ρ_z = (2/w) sin²(πz/w):
F(q) = 2∫₀¹ p(s) e^{−qws} ds with autocorrelation p(s) = (1−s)(1+½cos2πs) + (3/4π) sin2πs
(derived in the node file; checked against the 2D definition in tests)."""
function square_well_F(w)
    p(s) = (1 - s)*(1 + cos(2π*s)/2) + 3/(4π)*sin(2π*s)
    q -> 2*first(quadgk(s -> p(s)*exp(-q*w*s), 0.0, 0.5, 1.0; rtol=1e-12))
end

"""Planar pseudopotential V_m^{(n)} = ∫₀^∞ dq q/(2π) V(q)F_n(q)² L_m(q²)e^{−q²/2} for an isotropic
V(q) = 2πF(q)/q (dictionary formula), by quadrature."""
function plane_pseudopotential(m::Integer, n::Integer=0; F=q -> 1.0)
    f(q) = F(q)*ll_formfactor(n, q)^2*laguerre(m, q^2)*exp(-q^2/2)
    first(quadgk(f, 0.0, 2.0, 4.0, 6.0, 8.0, 12.0, 20.0; rtol=1e-12, atol=1e-14))
end

"""Madelung constant ξ of the point Coulomb interaction 1/r on the lattice (a1,a2) with a
neutralising background (Ewald):  ξ = Σ_{L≠0} erfc(α|L|)/|L| − 2α/√π − 2√π/(αA)
                                     + (1/A) Σ_{q≠0} (2π/q) erfc(q/2α).
Units: E_C (lengths in ℓ_B).  Independent of α (tested)."""
function madelung_point(T::Torus; α=sqrt(π/area(T)), tol=1e-16)
    A = area(T)
    rcut = sqrt(-log(tol))/α + 1
    qcut = 2α*sqrt(-log(tol)) + 1
    s = 0.0
    n1 = ceil(Int, rcut*norm(T.b1)/(2π)) + 1
    n2 = ceil(Int, rcut*norm(T.b2)/(2π)) + 1
    for i in -n1:n1, j in -n2:n2
        (i == 0 && j == 0) && continue
        L = hypot(i*T.a1[1] + j*T.a2[1], i*T.a1[2] + j*T.a2[2])
        L < rcut && (s += erfc(α*L)/L)
    end
    m1 = ceil(Int, qcut*norm(T.a1)/(2π)) + 1
    m2 = ceil(Int, qcut*norm(T.a2)/(2π)) + 1
    r = 0.0
    for i in -m1:m1, j in -m2:m2
        (i == 0 && j == 0) && continue
        q = norm(qvec(T, i, j))
        q < qcut && (r += 2π/q*erfc(q/(2α)))
    end
    s - 2α/sqrt(π) - 2sqrt(π)/(α*A) + r/A
end

"""Madelung constant for a thick layer with profile ρ_z on [0, zmax] (ρ_z need not be normalised):
ξ_F = ξ_point + 2π⟨|z−z'|⟩/A + Σ_{L≠0} [V_F(|L|) − 1/|L|],
V_F(r) = ∫∫ρρ'/√(r²+(z−z')²).  Derivation in the node file (q→0 limit of (F(q)−1)2π/q is
−2π⟨|z−z'|⟩).  All z-integrals use the autocorrelation P(u) = ∫ρ(z)ρ(z+u)dz (smooth), so
⟨f(|z−z'|)⟩ = 2∫₀^zmax P(u) f(u) du by Gauss–Legendre.  Image sum to |L| < Rmax with the
−π⟨(z−z')²⟩/(A Rmax) tail."""
function madelung_thick(T::Torus, ρz, zmax; nz=160, Rmax=300.0)
    x, w = gauss_legendre(nz)
    P(u) = (hi = zmax - u; hi <= 0 ? 0.0 :
            sum(w[i]*ρz((x[i] + 1)*hi/2)*ρz((x[i] + 1)*hi/2 + u) for i in 1:nz)*hi/2)
    u = @. (x + 1)*zmax/2
    wu = @. 2*w*zmax/2*P(u)
    wu ./= sum(wu)                       # normalisation: 2∫P = (∫ρ)²
    d1 = sum(wu .* u); d2 = sum(wu .* u.^2)
    A = area(T)
    s = 0.0
    n1 = ceil(Int, Rmax*norm(T.b1)/(2π)) + 1
    n2 = ceil(Int, Rmax*norm(T.b2)/(2π)) + 1
    for i in -n1:n1, j in -n2:n2
        (i == 0 && j == 0) && continue
        L = hypot(i*T.a1[1] + j*T.a2[1], i*T.a1[2] + j*T.a2[2])
        L < Rmax || continue
        s += sum(wu[k]*(1/sqrt(L^2 + u[k]^2) - 1/L) for k in 1:nz)
    end
    madelung_point(T) + 2π*d1/A + s - π*d2/(A*Rmax)
end

function gauss_legendre(n)
    # Golub–Welsch
    β = [k/sqrt(4k^2 - 1) for k in 1:n-1]
    E = eigen(SymTridiagonal(zeros(n), β))
    E.values, 2 .* E.vectors[1, :].^2
end

# ---------------------------------------------------------------------------------------------
# Two-body tables
# ---------------------------------------------------------------------------------------------
"""Interaction on a torus.  G[t+1, s+1] = (1/2A) Σ_{m1,k} W(|m1 b1 + (t+kN_φ) b2|) e^{2πi m1 s/N_φ}
so that A[a,c,d,b] (coefficient of c†_a c†_c c_d c_b) = e^{iθ1(w1+w2)} G[t,s] with
t = (a−b) mod N_φ, s = (t−a+c) mod N_φ, w1 = ⌊(b+t)/N_φ⌋, w2 = ⌊(d−t)/N_φ⌋."""
struct Interaction
    T::Torus
    W::Function
    include_q0::Bool
    ecore::Float64          # constant per particle added to H: total adds N*ecore (Madelung ξ/2)
    G::Matrix{ComplexF64}
end

function interaction(T::Torus, W; include_q0::Bool=false, madelung::Real=0.0, qmax=12.5)
    Nφ = T.Nphi
    A = area(T)
    G = zeros(ComplexF64, Nφ, Nφ)
    M1 = ceil(Int, qmax*norm(T.a1)/(2π)) + 1
    M2 = ceil(Int, qmax*norm(T.a2)/(2π)) + 1
    ph = [cispi(2*s/Nφ) for s in 0:Nφ-1]
    for m1 in -M1:M1, m2 in -M2:M2
        (m1 == 0 && m2 == 0 && !include_q0) && continue
        q = norm(qvec(T, m1, m2))
        q <= qmax || continue
        w = (q == 0 ? W(1e-300) : W(q))/(2A)
        t = mod(m2, Nφ) + 1
        for s in 0:Nφ-1
            G[t, s+1] += w*ph[mod(m1*s, Nφ)+1]
        end
    end
    Interaction(T, W, include_q0, madelung/2, G)
end

"""Coefficient A[a,c,d,b] of c†_a c†_c c_d c_b (orbitals 0-based)."""
@inline function Acoef(I::Interaction, a, c, d, b)
    Nφ = I.T.Nphi
    t = mod(a - b, Nφ)
    s = mod(t - a + c, Nφ)
    w = fld(b + t, Nφ) + fld(d - t, Nφ)
    v = I.G[t+1, s+1]
    w == 0 ? v : v*cis(I.T.θ1*w)
end

"""Antisymmetrised pair tables: for each P = (j1+j2) mod N_φ, the list of pairs (j1<j2) and the
matrix V2[P][i,k] = ⟨pair_i|H|pair_k⟩ with |j1 j2⟩ = c†_{j1}c†_{j2}|0⟩, so that
H = Σ_P Σ_{ik} V2[P][i,k] c†_{i1}c†_{i2} c_{k2} c_{k1}."""
function pair_tables(I::Interaction)
    Nφ = I.T.Nphi
    pairs = [Tuple{Int,Int}[] for _ in 1:Nφ]
    for j1 in 0:Nφ-1, j2 in j1+1:Nφ-1
        push!(pairs[mod(j1 + j2, Nφ)+1], (j1, j2))
    end
    V2 = Vector{Matrix{ComplexF64}}(undef, Nφ)
    for P in 1:Nφ
        ps = pairs[P]
        M = zeros(ComplexF64, length(ps), length(ps))
        for (i, (j1, j2)) in enumerate(ps), (k, (j3, j4)) in enumerate(ps)
            M[i, k] = Acoef(I, j1, j2, j4, j3) - Acoef(I, j1, j2, j3, j4) -
                      Acoef(I, j2, j1, j4, j3) + Acoef(I, j2, j1, j3, j4)
        end
        V2[P] = M
    end
    pairs, V2
end

# ---------------------------------------------------------------------------------------------
# One-body terms (disorder)
# ---------------------------------------------------------------------------------------------
"""Matrix of e^{iq·R} on the one-particle space, q = m1 b1 + m2 b2 (0-based orbitals → 1-based)."""
function density_matrix(T::Torus, m1::Integer, m2::Integer)
    Nφ = T.Nphi
    M = zeros(ComplexF64, Nφ, Nφ)
    for b in 0:Nφ-1
        a = mod(b + m2, Nφ)
        w = fld(b + m2, Nφ)
        M[a+1, b+1] = cis(T.θ1*w - m1*(2π*a + T.θ2)/Nφ + π*m1*m2/Nφ)
    end
    M
end

"""One-particle matrix h[a,b] of a potential V_dis(r) = (1/A) Σ_q U(q) e^{iq·r} projected to LL n:
h = (1/A) Σ_q U(q) F_n(q) e^{iq·R}.  `U` is a Dict (m1,m2) => U(q) in E_C ℓ_B²; it must satisfy
U(−q) = conj(U(q)) for a Hermitian (real) potential."""
function onebody_matrix(T::Torus, n::Integer, U::AbstractDict)
    A = area(T)
    h = zeros(ComplexF64, T.Nphi, T.Nphi)
    for ((m1, m2), u) in U
        q = norm(qvec(T, m1, m2))
        h .+= (u*ll_formfactor(n, q)/A) .* density_matrix(T, m1, m2)
    end
    h
end

"""Potential given on the grid r_{ij} = (i/n1) a1 + (j/n2) a2, i,j = 0.., values in E_C.
Fourier coefficients U(q) = (A/(n1 n2)) Σ V e^{−iq·r}; keeps |m1| < n1/2, |m2| < n2/2."""
function onebody_from_grid(T::Torus, n::Integer, V::AbstractMatrix{<:Real})
    n1, n2 = size(V)
    A = area(T)
    U = Dict{Tuple{Int,Int},ComplexF64}()
    for m1 in -((n1-1)÷2):((n1-1)÷2), m2 in -((n2-1)÷2):((n2-1)÷2)
        s = zero(ComplexF64)
        for i in 0:n1-1, j in 0:n2-1
            s += V[i+1, j+1]*cispi(-2*(m1*i/n1 + m2*j/n2))
        end
        U[(m1, m2)] = s*A/(n1*n2)
    end
    onebody_matrix(T, n, U)
end

"""One-particle matrix of V = t(a1/N_φ) (the orbital shift j→j+1 with the θ1 phase at the wrap)."""
function translation_matrix_V(T::Torus)
    Nφ = T.Nphi
    M = zeros(ComplexF64, Nφ, Nφ)
    for j in 0:Nφ-1
        M[mod(j+1, Nφ)+1, j+1] = j == Nφ-1 ? cis(T.θ1) : 1
    end
    M
end

# ---------------------------------------------------------------------------------------------
# Fock states (UInt64 bit strings, bit j = orbital j)
# ---------------------------------------------------------------------------------------------
@inline nbelow(s::UInt64, j) = count_ones(s & ((UInt64(1) << j) - 1))
@inline isocc(s::UInt64, j) = (s >> j) & 1 == 1

translation_gcd(N, Nφ) = gcd(N, Nφ)

"""All N-particle states with Σj ≡ J (mod N_φ) (J = nothing: all states), sorted."""
function enumerate_states(Nφ::Int, N::Int, J)
    out = UInt64[]
    if J === nothing
        _enum_all!(out, Nφ, N, 0, UInt64(0))
    else
        N == 0 && return J == 0 ? [UInt64(0)] : out
        _enum_J!(out, Nφ, N, 0, UInt64(0), 0, J)
    end
    sort!(out)
end
function _enum_all!(out, Nφ, n, start, s)
    if n == 0
        push!(out, s); return
    end
    for j in start:Nφ-n
        _enum_all!(out, Nφ, n - 1, j + 1, s | (UInt64(1) << j))
    end
end
function _enum_J!(out, Nφ, n, start, s, sm, J)
    if n == 1
        j = mod(J - sm, Nφ)
        j >= start && push!(out, s | (UInt64(1) << j))
        return
    end
    for j in start:Nφ-n
        _enum_J!(out, Nφ, n - 1, j + 1, s | (UInt64(1) << j), sm + j, J)
    end
end

# ---------------------------------------------------------------------------------------------
# Momentum sectors (Haldane 1985).  g = gcd(N,N_φ), N_φ = g·qφ.
#   K2 = J mod g (J = Σ j mod N_φ is conserved; J and J+N are related by the exact centre-of-mass
#   translation V_tot, so each level has a further qφ-fold degeneracy).
#   K1: eigenvalue λ = e^{i(2πK1 + Nθ1)/g} of T = V_tot^{qφ} = t_tot(a1/g) within the J sector.
# ---------------------------------------------------------------------------------------------
struct TorusProblem
    T::Torus
    N::Int
    pairs::Vector{Vector{Tuple{Int,Int}}}
    V2::Vector{Matrix{ComplexF64}}
    ecore::Float64
    h1::Union{Nothing,Matrix{ComplexF64}}   # one-body matrix (breaks translations)
end
TorusProblem(I::Interaction, N::Integer; onebody=nothing) =
    TorusProblem(I.T, Int(N), pair_tables(I)..., I.ecore, onebody === nothing ? nothing : Matrix{ComplexF64}(onebody))

struct Sector
    J::Int
    K1::Int                  # -1: no K1 reduction
    g::Int
    shift::Int               # orbitals shifted by T
    λ::ComplexF64
    reps::Vector{UInt64}
    period::Vector{Int32}
end
sector_dim(S::Sector) = length(S.reps)

"""Apply T once: returns (new state, phase)."""
@inline function Tstep(s::UInt64, Nφ, N, sh, θ1, mask)
    top = s >> (Nφ - sh)
    w = count_ones(top)
    s2 = ((s << sh) & mask) | top
    ph = isodd(w*(N - w)) ? -1.0 : 1.0
    s2, (θ1 == 0 || w == 0) ? complex(ph) : ph*cis(θ1*w)
end

"""Canonical form: representative r (minimum over the orbit), m with T^m|s⟩ = ψ|r⟩, ψ, period L."""
@inline function canonical(s::UInt64, Nφ, N, sh, g, θ1, mask)
    r = s; m = 0; ψr = one(ComplexF64)
    x = s; ψ = one(ComplexF64)
    for k in 1:g-1
        x, p = Tstep(x, Nφ, N, sh, θ1, mask)
        ψ *= p
        x == s && break
        if x < r
            r = x; m = k; ψr = ψ
        end
    end
    r, m, ψr
end

function orbit_info(s::UInt64, Nφ, N, sh, g, θ1, mask)
    x = s; ψ = one(ComplexF64)
    for k in 1:g
        x, p = Tstep(x, Nφ, N, sh, θ1, mask)
        ψ *= p
        x == s && return k, ψ
        x < s && return 0, ψ      # not minimal
    end
    error("orbit did not close")
end

"""Build the (J, K1) sector; K1 = -1 means use only J (no K1 reduction)."""
function build_sector(T::Torus, N::Integer, J::Integer, K1::Integer=-1)
    Nφ = T.Nphi
    g = gcd(N, Nφ)
    sh = Nφ ÷ g
    mask = Nφ == 64 ? typemax(UInt64) : (UInt64(1) << Nφ) - 1
    states = enumerate_states(Nφ, N, mod(J, Nφ))
    K1 < 0 && return Sector(mod(J, Nφ), -1, g, sh, 1.0+0im, states, ones(Int32, length(states)))
    λ = cis((2π*K1 + N*T.θ1)/g)
    reps = UInt64[]; per = Int32[]
    for s in states
        L, χ = orbit_info(s, Nφ, N, sh, g, T.θ1, mask)
        L == 0 && continue
        abs(λ^(-L)*χ - 1) < 1e-9 || continue
        push!(reps, s); push!(per, L)
    end
    Sector(mod(J, Nφ), Int(K1), g, sh, λ, reps, per)
end

"""Accumulate H|r⟩ (in the Fock basis) into callback f(s′, amplitude)."""
@inline function apply_twobody(f, P::TorusProblem, s::UInt64)
    Nφ = P.T.Nphi
    occ = s
    while occ != 0
        j3 = trailing_zeros(occ); occ &= occ - 1
        rest = occ
        while rest != 0
            j4 = trailing_zeros(rest); rest &= rest - 1
            # c_{j4} c_{j3} |s⟩
            sg = isodd(nbelow(s, j3) + nbelow(s, j4) - 1) ? -1 : 1
            s1 = s & ~(UInt64(1) << j3) & ~(UInt64(1) << j4)
            Pi = mod(j3 + j4, Nφ) + 1
            ps = P.pairs[Pi]
            k = _pairindex(ps, j3, j4)
            V = P.V2[Pi]
            @inbounds for i in eachindex(ps)
                j1, j2 = ps[i]
                (isocc(s1, j1) || isocc(s1, j2)) && continue
                v = V[i, k]
                v == 0 && continue
                # c†_{j1} c†_{j2} |s1⟩
                sg2 = isodd(nbelow(s1, j2) + nbelow(s1, j1)) ? -sg : sg
                f(s1 | (UInt64(1) << j1) | (UInt64(1) << j2), sg2*v)
            end
        end
    end
end
@inline function _pairindex(ps, j3, j4)
    @inbounds for i in eachindex(ps)
        ps[i] == (j3, j4) && return i
    end
    error("pair not found")
end

@inline function apply_onebody(f, h::Matrix{ComplexF64}, s::UInt64, Nφ)
    occ = s
    while occ != 0
        b = trailing_zeros(occ); occ &= occ - 1
        s1 = s & ~(UInt64(1) << b)
        sb = isodd(nbelow(s, b)) ? -1 : 1
        @inbounds for a in 0:Nφ-1
            isocc(s1, a) && continue
            v = h[a+1, b+1]
            v == 0 && continue
            sa = isodd(nbelow(s1, a)) ? -sb : sb
            f(s1 | (UInt64(1) << a), sa*v)
        end
    end
end

"""Sparse Hamiltonian of a sector (column r = H|r̃⟩).  For K1 = -1 the basis is plain Fock
states (with J fixed); one-body terms are allowed only via full_hamiltonian."""
function sector_hamiltonian(P::TorusProblem, S::Sector)
    P.h1 === nothing || throw(ArgumentError("one-body term breaks translations: use full_hamiltonian"))
    Nφ, N = P.T.Nphi, P.N
    mask = Nφ == 64 ? typemax(UInt64) : (UInt64(1) << Nφ) - 1
    D = length(S.reps)
    cols = Vector{Vector{Int32}}(undef, D)
    vals = Vector{Vector{ComplexF64}}(undef, D)
    reduce = S.K1 >= 0
    θ1 = P.T.θ1
    @threads for c in 1:D
        r = S.reps[c]
        buf = Dict{Int32,ComplexF64}()
        Lc = S.period[c]
        apply_twobody(P, r) do s2, amp
            if reduce
                r2, m, ψ = canonical(s2, Nφ, N, S.shift, S.g, θ1, mask)
                idx = searchsortedfirst(S.reps, r2)
                (idx <= D && S.reps[idx] == r2) || return
                amp *= ψ*S.λ^(-m)*sqrt(Lc/S.period[idx])
            else
                idx = searchsortedfirst(S.reps, s2)
            end
            buf[Int32(idx)] = get(buf, Int32(idx), 0.0im) + amp
        end
        if P.ecore != 0
            buf[Int32(c)] = get(buf, Int32(c), 0.0im) + N*P.ecore
        end
        ks = sort!(collect(keys(buf)))
        cols[c] = ks
        vals[c] = [buf[k] for k in ks]
    end
    nnztot = sum(length, cols; init=0)
    Ti = nnztot < typemax(Int32) ? Int32 : Int64
    colptr = Vector{Ti}(undef, D + 1); colptr[1] = 1
    for c in 1:D
        colptr[c+1] = colptr[c] + length(cols[c])
    end
    rowval = Vector{Ti}(undef, nnztot)
    nz = Vector{ComplexF64}(undef, nnztot)
    for c in 1:D
        rng = colptr[c]:colptr[c+1]-1
        rowval[rng] .= cols[c]
        nz[rng] .= vals[c]
        cols[c] = Int32[]; vals[c] = ComplexF64[]
    end
    SparseMatrixCSC{ComplexF64,Ti}(D, D, colptr, rowval, nz)
end

"""Plain fixed-N basis (all states, or fixed J when there is no one-body term)."""
full_basis(Nφ::Integer, N::Integer; J=nothing) = enumerate_states(Int(Nφ), Int(N), J === nothing ? nothing : mod(J, Nφ))

"""Hamiltonian in the plain fixed-N Fock basis `basis` (sorted UInt64), including the one-body
term if present.  No translation symmetry is used."""
function full_hamiltonian(P::TorusProblem, basis::Vector{UInt64})
    Nφ, N = P.T.Nphi, P.N
    D = length(basis)
    cols = Vector{Vector{Int32}}(undef, D)
    vals = Vector{Vector{ComplexF64}}(undef, D)
    @threads for c in 1:D
        s = basis[c]
        buf = Dict{Int32,ComplexF64}()
        add = (s2, amp) -> begin
            idx = searchsortedfirst(basis, s2)
            (idx <= D && basis[idx] == s2) || error("state outside basis (J not conserved?)")
            buf[Int32(idx)] = get(buf, Int32(idx), 0.0im) + amp
        end
        apply_twobody(add, P, s)
        P.h1 === nothing || apply_onebody(add, P.h1, s, Nφ)
        P.ecore != 0 && (buf[Int32(c)] = get(buf, Int32(c), 0.0im) + N*P.ecore)
        ks = sort!(collect(keys(buf)))
        cols[c] = ks
        vals[c] = [buf[k] for k in ks]
    end
    colptr = Vector{Int}(undef, D + 1); colptr[1] = 1
    for c in 1:D
        colptr[c+1] = colptr[c] + length(cols[c])
    end
    rowval = reduce(vcat, cols; init=Int32[])
    nz = reduce(vcat, vals; init=ComplexF64[])
    SparseMatrixCSC(D, D, colptr, Vector{Int}(rowval), nz)
end

"""Lowest `nev` eigenvalues (and optionally vectors) of a Hermitian sparse matrix."""
function sector_eigs(H::AbstractMatrix; nev::Integer=6, vectors::Bool=false, tol=1e-11, krylovdim=nothing)
    D = size(H, 1)
    D == 0 && return vectors ? (Float64[], Matrix{ComplexF64}(undef, 0, 0)) : Float64[]
    if D <= 600
        E = eigen(Hermitian(Matrix(H)))
        k = min(nev, D)
        return vectors ? (E.values[1:k], E.vectors[:, 1:k]) : E.values[1:k]
    end
    kd = krylovdim === nothing ? max(30, 2nev + 10) : krylovdim
    x0 = randn(ComplexF64, D)
    vals, vecs, info = eigsolve(H, x0, nev, :SR; ishermitian=true, tol, krylovdim=kd, maxiter=300)
    info.converged >= nev || @warn "eigsolve: only $(info.converged) of $nev converged (D=$D)"
    v = real.(vals[1:min(nev, length(vals))])
    vectors ? (v, reduce(hcat, vecs[1:length(v)])) : v
end

"""Physical momentum (in 1/ℓ_B) for zone labels (K1, K2): k = K1 b1 + K2 b2, folded to the
shortest image modulo g b1, g b2 (the momenta of translations t(a_i/g))."""
function momentum_vector(T::Torus, g::Integer, K1::Integer, K2::Integer)
    best = (Inf, (0.0, 0.0))
    for n1 in -2:2, n2 in -2:2
        k = qvec(T, K1 + n1*g, K2 + n2*g)
        nk = norm(k)
        nk < best[1] - 1e-12 && (best = (nk, k))
    end
    best[2]
end

"""Spectrum of every (K1, K2) sector: returns a vector of NamedTuples
(K1, K2, dim, energies).  Each level carries an extra qφ = N_φ/g centre-of-mass degeneracy."""
function spectrum_all_sectors(P::TorusProblem; nev=4, sectors=nothing, verbose=false)
    g = gcd(P.N, P.T.Nphi)
    out = NamedTuple[]
    list = sectors === nothing ? [(K1, K2) for K2 in 0:g-1 for K1 in 0:g-1] : sectors
    for (K1, K2) in list
        t0 = time()
        S = build_sector(P.T, P.N, K2, K1)
        D = sector_dim(S)
        H = sector_hamiltonian(P, S)
        E = sector_eigs(H; nev)
        verbose && println("  K=($K1,$K2) dim=$D nnz=$(nnz(H)) E0=$(isempty(E) ? NaN : E[1]) t=$(round(time()-t0, digits=1))s"); flush(stdout)
        push!(out, (K1=K1, K2=K2, dim=D, energies=E))
    end
    out
end

end # module
