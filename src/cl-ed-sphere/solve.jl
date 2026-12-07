# Problem definition, Lanczos, and angular-momentum / spin resolution.

using KrylovKit, SparseArrays, LinearAlgebra

"""
    SphereProblem(N, twoQ, V; n=0, spinful=false, EZ=0.0, gsign=-1, V3=nothing)

N electrons on the sphere with monopole 2Q in Landau level n (shell 2l = 2Q + 2n) interacting
through pair energies V (V[L+1] = V_L, L = 0..2l, units E_C; from `pseudopotentials`).
Spinful: Zeeman term ½ g* μ_B B Σσ_i = ½ sign(g*) E_Z (N↑ − N↓) with E_Z = |g*|μ_B B in E_C
(dictionary; GaAs g* < 0 ⇒ gsign = −1 lowers spin ↑). V3: Dict 2L ⇒ V3_L three-body term (spin-polarised; key is twice the three-particle L).
The background energy −N² c_0/2 is included in every eigenvalue.
"""
struct SphereProblem
    N::Int
    twoQ::Int
    n::Int
    V::Vector{Float64}
    spinful::Bool
    EZ::Float64
    gsign::Int
    V3::Union{Nothing,Dict{Int,Float64}}
    ebg::Float64
end

function SphereProblem(N::Integer, twoQ::Integer, V::AbstractVector; n::Integer = 0, spinful::Bool = false,
                       EZ::Real = 0.0, gsign::Integer = -1, V3 = nothing)
    length(V) == twoQ + 2n + 1 || throw(ArgumentError("V must have 2l+1 = $(twoQ+2n+1) entries"))
    spinful || N ≤ twoQ + 2n + 1 || throw(ArgumentError("N exceeds the shell"))
    V3 !== nothing && spinful && throw(ArgumentError("three-body hook is spin-polarised only"))
    SphereProblem(N, twoQ, n, collect(Float64, V), spinful, EZ, gsign,
                  V3 === nothing ? nothing : Dict{Int,Float64}(V3), background_energy(N, V))
end

shell2l(p::SphereProblem) = p.twoQ + 2p.n
"Smallest |2L_z| for the problem (0 or 1)."
min_twoLz(p::SphereProblem) = isodd(p.N * shell2l(p)) ? 1 : 0

const _T2_CACHE = Dict{Any,TermTable{2}}()
const _T3_CACHE = Dict{Any,TermTable{3}}()

function sector(p::SphereProblem, twoLz::Integer; Nup = nothing)
    norb = shell2l(p) + 1
    if p.spinful
        Nup === nothing && throw(ArgumentError("spinful problem needs Nup"))
        SpinfulSector(norb, Nup, p.N - Nup, twoLz)
    else
        SpinlessSector(norb, p.N, twoLz)
    end
end

function hamiltonian(p::SphereProblem, twoLz::Integer; Nup = nothing)
    sec = sector(p, twoLz; Nup)
    t2 = get!(() -> pair_table(p.V; spinful = p.spinful), _T2_CACHE, (p.V, p.spinful))
    t3 = p.V3 === nothing ? nothing : get!(() -> triple_table(shell2l(p), p.V3), _T3_CACHE, (shell2l(p), p.V3))
    c = p.ebg
    if p.spinful
        c += p.gsign * p.EZ / 2 * (2Nup - p.N)
    end
    SphereHamiltonian(sec, t2; t3, constant = c)
end

"""
    lowest(H; nev=1, tol=1e-11, krylovdim=nothing) -> (values, vectors)

Lowest `nev` eigenpairs: dense for dim ≤ 600, sparse + Lanczos (KrylovKit) for dim ≤ `sparse_max`,
matrix-free Lanczos above.
"""
function lowest(H::SphereHamiltonian; nev::Integer = 1, tol = 1e-11, krylovdim = nothing,
                sparse_max::Integer = 400_000, maxiter = 300, verbosity = 0)
    n = length(H.sec)
    n == 0 && return (Float64[], Vector{Float64}[])
    if n ≤ 600
        F = eigen(Symmetric(Matrix(sparse_matrix(H))))
        k = min(nev, n)
        return (F.values[1:k], [F.vectors[:, i] for i in 1:k])
    end
    op = n ≤ sparse_max ? sparse_matrix(H) : H
    n > 1_000_000 && (tol = max(tol, 1e-9))   # residual 1e-9 ⇒ eigenvalue error ~1e-17 (quadratic); saves restarts
    kd = krylovdim === nothing ? max(30, 2nev + 10) : krylovdim
    x0 = randn(n)                      # random start: no symmetry sector is excluded
    vals, vecs, info = eigsolve(x -> op * x, x0, nev, :SR; ishermitian = true, tol, krylovdim = kd,
                                maxiter, verbosity)
    info.converged ≥ nev || @warn "Lanczos: only $(info.converged) of $nev converged (dim $n), residuals $(info.normres)"
    k = min(nev, length(vals))
    (vals[1:k], vecs[1:k])
end

# ---------------------------------------------------------------- L₊, S₊ and ⟨L²⟩, ⟨S²⟩

"L₊ψ for ψ in sector `sec` (result in `secp`, 2L_z + 2)."
function apply_Lplus(sec::AbstractSector, secp::AbstractSector, ψ::AbstractVector)
    twol_ = sec.norb - 1
    l = twol_ / 2
    out = zeros(length(secp))
    nspecies = sec isa SpinfulSector ? 2 : 1
    coef = [sqrt(l * (l + 1) - (i - l) * (i - l + 1)) for i in 0:twol_-1]
    for (k, s) in enumerate(sec.states)
        c = ψ[k]
        c == 0 && continue
        for sp in 0:nspecies-1, i in 0:twol_-1
            b = i + sp * sec.norb
            ((s >> b) & 1 == 1 && (s >> (b + 1)) & 1 == 0) || continue
            ns = (s & ~(UInt64(1) << b)) | (UInt64(1) << (b + 1))   # adjacent move: sign +1
            j = index(secp, ns)
            out[j] += coef[i+1] * c
        end
    end
    out
end

"⟨L²⟩ of ψ ∈ sector: ‖L₊ψ‖² + M(M+1)."
function Lsq_expect(sec::AbstractSector, ψ::AbstractVector)
    M = sec.twoLz / 2
    nrm = 0.0
    twomax = sec isa SpinlessSector ? sec.N * (sec.norb - sec.N) : sec.N * (sec.norb - 1)  # crude upper bound
    if sec.twoLz + 2 ≤ twomax
        secp = sec isa SpinlessSector ? SpinlessSector(sec.norb, sec.N, sec.twoLz + 2) :
               SpinfulSector(sec.norb, sec.Nup, sec.Ndn, sec.twoLz + 2)
        if length(secp) > 0
            nrm = sum(abs2, apply_Lplus(sec, secp, ψ))
        end
    end
    (nrm + M * (M + 1)) / sum(abs2, ψ)
end

"L from ⟨L²⟩ = L(L+1) (rounded to the nearest integer or half-integer; returns (L, deviation))."
function L_from_Lsq(x)
    Lc = (-1 + sqrt(1 + 4max(x, 0.0))) / 2
    Lr = round(2Lc) / 2
    (Lr, abs(Lc - Lr))
end

"S₊ψ: (N↑, N↓) → (N↑+1, N↓−1), S₊ = Σ_m c†_{m↑} c_{m↓}."
function apply_Splus(sec::SpinfulSector, secp::SpinfulSector, ψ::AbstractVector)
    out = zeros(length(secp))
    no = sec.norb
    for (k, s) in enumerate(sec.states)
        c = ψ[k]
        c == 0 && continue
        for i in 0:no-1
            bd = i + no
            ((s >> bd) & 1 == 1 && (s >> i) & 1 == 0) || continue
            n = count_ones(s & lowmask(bd))
            s1 = s & ~(UInt64(1) << bd)
            n += count_ones(s1 & lowmask(i))
            ns = s1 | (UInt64(1) << i)
            out[index(secp, ns)] += (iseven(n) ? 1 : -1) * c
        end
    end
    out
end

function Ssq_expect(sec::SpinfulSector, ψ::AbstractVector)
    Sz = (sec.Nup - sec.Ndn) / 2
    nrm = 0.0
    if sec.Ndn > 0 && sec.Nup < sec.norb
        secp = SpinfulSector(sec.norb, sec.Nup + 1, sec.Ndn - 1, sec.twoLz)
        length(secp) > 0 && (nrm = sum(abs2, apply_Splus(sec, secp, ψ)))
    end
    (nrm + Sz * (Sz + 1)) / sum(abs2, ψ)
end

# ---------------------------------------------------------------- spectra

"""
    sector_spectrum(p; twoLz=min_twoLz(p), nev=4, Nup=nothing, resolveL=true)

Lowest `nev` energies (E_C, background included) in one L_z sector, each with its total L from
⟨L²⟩ (and S from ⟨S²⟩ when spinful). In the sector 2L_z ∈ {0,1} every multiplet appears once,
so this is the lowest part of the full spectrum.
"""
function sector_spectrum(p::SphereProblem; twoLz::Integer = min_twoLz(p), nev::Integer = 4, Nup = nothing,
                         resolveL::Bool = true, tol = 1e-11, krylovdim = nothing, keepvecs::Bool = false)
    H = hamiltonian(p, twoLz; Nup)
    vals, vecs = lowest(H; nev, tol, krylovdim)
    Ls = Float64[]
    Ldev = Float64[]
    Ss = Float64[]
    if resolveL
        for v in vecs
            L, d = L_from_Lsq(Lsq_expect(H.sec, v))
            push!(Ls, L); push!(Ldev, d)
            if p.spinful
                S, _ = L_from_Lsq(Ssq_expect(H.sec, v))
                push!(Ss, S)
            end
        end
    end
    (energies = vals, L = Ls, Ldev = Ldev, S = Ss, dim = length(H.sec), vectors = keepvecs ? vecs : nothing)
end

"""
    counting_spectrum(p; nev=6, twoLzmax=...) -> Vector of (E, L)

L-resolution by the L_z-sector counting trick: a level found in sector M but not in M+1 has L = M.
Uses nev eigenvalues per sector; levels compared with tolerance `tol`.
"""
function counting_spectrum(p::SphereProblem; nev::Integer = 6, twoLzmax::Integer = p.N * (shell2l(p) - p.N + 1),
                           tol = 1e-8, Emax = Inf)
    tz0 = min_twoLz(p)
    levels = Dict{Int,Vector{Float64}}()
    for tz in tz0:2:twoLzmax
        sec = sector(p, tz)
        length(sec) == 0 && (levels[tz] = Float64[]; continue)
        H = hamiltonian(p, tz)
        levels[tz] = lowest(H; nev = min(nev, length(sec)))[1]
    end
    out = Tuple{Float64,Float64}[]
    for tz in tz0:2:twoLzmax
        nxt = get(levels, tz + 2, Float64[])
        used = falses(length(nxt))
        for E in levels[tz]
            E > Emax && continue
            k = findfirst(j -> !used[j] && abs(nxt[j] - E) < tol, eachindex(nxt))
            complete_next = length(nxt) < nev       # sector M+1 fully diagonalised
            if k === nothing
                # only conclusive if E lies inside the computed window of sector M+1
                (complete_next || E < nxt[end] - tol) && push!(out, (E, tz / 2))
            else
                used[k] = true
            end
        end
    end
    sort!(out)
end
