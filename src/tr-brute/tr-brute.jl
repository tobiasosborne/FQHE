# tr-brute: N spin-polarised electrons in the LLL on a rectangular torus, Coulomb (or any V(q))
# interaction, explicit one-body disorder, twisted boundary conditions, many-body Chern numbers.
#
# Formalism (guiding centres; ℓ_B = 1, energies in E_C = e²/(4πεε₀ℓ_B)):
#   torus L1 × L2, L1 L2 = 2π Nφ; reciprocal vectors q = (2π m/L1, 2π n/L2).
#   τ1 = exp(i 2π R_x / L1), τ2 = exp(i 2π R_y / L2), τ1 τ2 = ω τ2 τ1, ω = exp(2πi/Nφ).
#   exp(i q·R) = τ1^m τ2^n exp(-iπ m n / Nφ)                                    (BCH)
#   Twist (θa, θb) = eigenvalues of τ1^Nφ, τ2^Nφ (the magnetic translations around the two cycles).
#   "gauge 2" (used for H):  τ1 = e^{iθa/Nφ} Z, τ2 = e^{iθb/Nφ} X  with  Z|j> = ω^j |j>, X|j> = |j+1 mod Nφ>
#       ⇒ ρ_θ(q) = e^{i(mθa+nθb)/Nφ} ρ_0(q): the interaction is θ-independent, the disorder is translated.
#   "gauge 1" (used for Chern numbers): coefficients c1 = D̂(θb)† c2, D̂ = exp(iθb Ĵ/Nφ), Ĵ = Σ_occ j.
#       In gauge 1, H(θa, θb+2π) = H(θa, θb) (identity gluing) and H(θa+2π, θb) = Ŝ H Ŝ†, with
#       Ŝ = ⊗ τ2^{(1)}(θb)^{-1}:  |j> → |j-1| (j ≥ 1),  |0> → e^{-iθb} |Nφ-1>.
#   See nodes/tr-brute.md, "Chern numbers: conventions", for why this gluing is the physical one
#   (normalisation: filled LLL ⇒ C = +1).
module TrBrute

using LinearAlgebra, SparseArrays, Random
using KrylovKit
using Base.Threads

const PAR_REALISATIONS = Ref(false)   # set true when realisations run in parallel threads

export Torus, Basis, nbasis, coulomb, v1model, fang_howard, interaction_table, build_Hint,
       DisorderField, white_noise, gaussian_correlated, spectrum_field, onebody_matrix, onebody_dtheta,
       HopTable, build_hops, TwistedH, apply!, lowest_states, to_gauge1!, shift_gauge1,
       twist_grid, chern_fhs, group_cherns, kubo_chern, wilson_loop_phases

# --------------------------------------------------------------------------------------------
# Geometry
struct Torus
    Nphi::Int
    L1::Float64
    L2::Float64
end
"Rectangular torus with aspect ratio r = L1/L2 and L1 L2 = 2π Nφ (ℓ_B = 1)."
Torus(Nphi::Int; aspect::Real = 1.0) = Torus(Nphi, sqrt(2π * Nphi * aspect), sqrt(2π * Nphi / aspect))
qvec(t::Torus, m, n) = (2π * m / t.L1, 2π * n / t.L2)
area(t::Torus) = t.L1 * t.L2

# --------------------------------------------------------------------------------------------
# Fock basis: all N-subsets of Nφ orbitals as bitmasks, ascending (= colex order), rank by binomials
struct Basis
    Nphi::Int
    N::Int
    states::Vector{UInt64}
    binom::Matrix{Int}       # binom[n+1, k+1] = C(n, k)
end
function Basis(Nphi::Int, N::Int)
    @assert Nphi <= 63 && 0 <= N <= Nphi
    B = zeros(Int, Nphi + 1, N + 2)
    for n in 0:Nphi
        B[n+1, 1] = 1
        for k in 1:min(n, N + 1)
            B[n+1, k+1] = (k == n) ? 1 : B[n, k] + B[n, k+1]
        end
    end
    D = B[Nphi+1, N+1]
    states = Vector{UInt64}(undef, D)
    # enumerate combinations in colex order (Gosper's hack gives increasing integers)
    s = N == 0 ? UInt64(0) : (UInt64(1) << N) - 1
    for i in 1:D
        states[i] = s
        if N > 0 && i < D
            c = s & (~s + 1)
            r = s + c
            s = (((r ⊻ s) >> 2) ÷ c) | r
        end
    end
    Basis(Nphi, N, states, B)
end
nbasis(b::Basis) = length(b.states)
"1-based index of bitmask s (colex rank + 1)."
@inline function rank(b::Basis, s::UInt64)
    r = 1
    k = 1
    while s != 0
        p = trailing_zeros(s)
        @inbounds r += b.binom[p+1, k+1]
        k += 1
        s &= s - 1
    end
    r
end
"Fermion sign for applying c_j or c†_j to s: (-1)^(number of occupied orbitals below j)."
@inline fsign(s::UInt64, j::Int) = isodd(count_ones(s & ((UInt64(1) << j) - 1))) ? -1 : 1
@inline occupied(s::UInt64, j::Int) = (s >> j) & 1 == 1
Jsum(s::UInt64) = (J = 0; t = s; while t != 0; J += trailing_zeros(t); t &= t - 1; end; J)

# --------------------------------------------------------------------------------------------
# Interactions V(q) (units E_C ℓ_B²; LLL factor e^{-q²/2} is applied separately)
"Coulomb with form factor F(q) (default zero thickness): V(q) = 2π F(q)/q."
coulomb(F = q -> 1.0) = q -> 2π * F(q) / q
"Haldane V1-only model with V_1 = v1: V(q) = 4π v1 L_1(q²) (plane pseudopotential normalisation)."
v1model(v1 = 1.0) = q -> 4π * v1 * (1 - q^2)
"Fang–Howard form factor (Wan et al. 2005 eq. for F(q)), β = 1/(b ℓ_B)."
fang_howard(β) = q -> (x = q * β; (1 + 9x / 8 + 3x^2 / 8) / (1 + x)^3)

"""
    interaction_table(t, V; qmax2=60) -> W[t+1, s+1]

H_int = Σ_{j,k,t} W[t,s] c†_{j+t} c†_{k-t} c_k c_j with s = (j-k+t) mod Nφ, where
W[t,s] = (1/2A) Σ_{n≡t, m; q≠0} V(q) e^{-q²/2} ω^{m s}. (Derivation in nodes/tr-brute.md.)
q = 0 (neutralising background) is excluded unless include_q0 (finite-range model interactions).
"""
function interaction_table(t::Torus, V; qmax2 = 60.0, include_q0 = false)
    Nphi = t.Nphi
    W = zeros(ComplexF64, Nphi, Nphi)
    A = area(t)
    mmax = ceil(Int, sqrt(qmax2) * t.L1 / 2π) + 1
    nmax = ceil(Int, sqrt(qmax2) * t.L2 / 2π) + 1
    for n in -nmax:nmax, m in -mmax:mmax
        (m == 0 && n == 0 && !include_q0) && continue
        qx, qy = qvec(t, m, n)
        q2 = qx^2 + qy^2
        q2 > qmax2 && continue
        v = V(sqrt(q2)) * exp(-q2 / 2) / (2A)
        tt = mod(n, Nphi)
        for s in 0:Nphi-1
            W[tt+1, s+1] += v * cispi(2 * m * s / Nphi)
        end
    end
    @assert maximum(abs.(imag.(W))) < 1e-12 "interaction table not real (non-rectangular?)"
    real.(W)
end

"""
    build_Hint(b, W) -> SparseMatrixCSC{Float64,Int}

Real symmetric many-body matrix of H_int (θ-independent in gauge 2). Threaded over columns.
"""
function build_Hint(b::Basis, W::Matrix{Float64})
    Nphi, N, D = b.Nphi, b.N, nbasis(b)
    nchunk = max(1, min(4 * nthreads(), D))
    bounds = round.(Int, range(0, D, length = nchunk + 1))
    parts = Vector{Any}(undef, nchunk)
    @threads for c in 1:nchunk
        cols = (bounds[c]+1):bounds[c+1]
        colptr = Int[1]
        rowval = Int32[]
        nzval = Float64[]
        acc = Dict{Int,Float64}()
        occ = zeros(Int, N)
        for col in cols
            s = b.states[col]
            empty!(acc)
            k = 0; tt = s
            while tt != 0
                k += 1; occ[k] = trailing_zeros(tt); tt &= tt - 1
            end
            for ij in 1:N, ik in 1:N
                ij == ik && continue
                j = occ[ij]; kk = occ[ik]
                # c_k c_j |s>
                sg = fsign(s, j)
                s1 = s ⊻ (UInt64(1) << j)
                sg *= fsign(s1, kk)
                s2 = s1 ⊻ (UInt64(1) << kk)
                for t in 0:Nphi-1
                    a = mod(j + t, Nphi); bb = mod(kk - t, Nphi)
                    a == bb && continue
                    (occupied(s2, a) || occupied(s2, bb)) && continue
                    sg2 = sg * fsign(s2, bb)
                    s3 = s2 | (UInt64(1) << bb)
                    sg2 *= fsign(s3, a)
                    s4 = s3 | (UInt64(1) << a)
                    w = W[t+1, mod(j - kk + t, Nphi)+1]
                    w == 0 && continue
                    r = rank(b, s4)
                    acc[r] = get(acc, r, 0.0) + sg2 * w
                end
            end
            rows = sort!(collect(keys(acc)))
            for r in rows
                v = acc[r]
                abs(v) < 1e-15 && continue
                push!(rowval, r); push!(nzval, v)
            end
            push!(colptr, length(rowval) + 1)
        end
        parts[c] = (colptr, rowval, nzval)
    end
    CP = Int[1]; RV = Int[]; NV = Float64[]
    for c in 1:nchunk
        cp, rv, nv = parts[c]
        off = CP[end] - 1
        append!(CP, cp[2:end] .+ off)
        append!(RV, rv); append!(NV, nv)
    end
    SparseMatrixCSC(D, D, CP, RV, NV)
end

# --------------------------------------------------------------------------------------------
# Disorder: U(r) = Σ_q U_q e^{iq·r}, H_dis = Σ_i Σ_q e^{-q²/4} U_q e^{iq·R_i} (Sheng et al. 2003 eq. 2)
struct DisorderField
    ms::Vector{Int}
    ns::Vector{Int}
    U::Vector{ComplexF64}     # U_{q} with U_{-q} = conj(U_q); both stored
end

"""
    white_noise(t, W, rng; qmax2=50, xi=0) -> DisorderField

Gaussian random potential with ⟨U_q U_{q'}⟩ = (W²/A) e^{-q²ξ²/2} δ_{q,-q'} (Sheng et al. 2003;
Wan et al. 2005, correlated case). Real-space: ⟨U(r)U(r')⟩ = W² δ(r-r') for ξ = 0. W in units
E_C ℓ_B. q = 0 is omitted (a constant shift).
"""
function white_noise(t::Torus, W::Real, rng::AbstractRNG; qmax2 = 50.0, xi = 0.0)
    A = area(t)
    mmax = ceil(Int, sqrt(qmax2) * t.L1 / 2π) + 1
    nmax = ceil(Int, sqrt(qmax2) * t.L2 / 2π) + 1
    ms = Int[]; ns = Int[]; U = ComplexF64[]
    # canonical half: n > 0, or n == 0 and m > 0. Draw in a fixed order for reproducibility.
    for n in 0:nmax, m in -mmax:mmax
        (n == 0 && m <= 0) && continue
        qx, qy = qvec(t, m, n)
        q2 = qx^2 + qy^2
        a, bq = randn(rng), randn(rng)          # always drawn: the field does not depend on qmax2 cut
        q2 > qmax2 && continue
        σ = W * sqrt(exp(-q2 * xi^2 / 2) / A)
        u = σ * complex(a, bq) / sqrt(2)
        push!(ms, m); push!(ns, n); push!(U, u)
        push!(ms, -m); push!(ns, -n); push!(U, conj(u))
    end
    DisorderField(ms, ns, U)
end
gaussian_correlated(t, W, xi, rng; kw...) = white_noise(t, W, rng; xi = xi, kw...)

"""
    spectrum_field(t, qs, Ss, rng; qmax2=50) -> DisorderField

Gaussian random potential with ⟨U_q U_{q'}⟩ = S(|q|)/A δ_{q,-q'}, S(q) (units E_C² ℓ_B²) interpolated
log-linearly from a table (qs ascending, in 1/ℓ_B); S = 0 outside the table. Used with the
radial spectrum of a dis-donors map (src/tr-brute/donor_spectrum.py). Gaussian statistics for a
donor potential is an assumption (modelled), not the model of record.
"""
function spectrum_field(t::Torus, qs::Vector{Float64}, Ss::Vector{Float64}, rng::AbstractRNG; qmax2 = 50.0)
    A = area(t)
    Sint(q) = (q < qs[1] || q > qs[end]) ? 0.0 :
        (i = searchsortedlast(qs, q); i == length(qs) ? Ss[end] :
         exp(log(Ss[i]) + (log(Ss[i+1]) - log(Ss[i])) * (q - qs[i]) / (qs[i+1] - qs[i])))
    mmax = ceil(Int, sqrt(qmax2) * t.L1 / 2π) + 1
    nmax = ceil(Int, sqrt(qmax2) * t.L2 / 2π) + 1
    ms = Int[]; ns = Int[]; U = ComplexF64[]
    for n in 0:nmax, m in -mmax:mmax
        (n == 0 && m <= 0) && continue
        qx, qy = qvec(t, m, n); q2 = qx^2 + qy^2
        a, bq = randn(rng), randn(rng)
        q2 > qmax2 && continue
        u = sqrt(Sint(sqrt(q2)) / A) * complex(a, bq) / sqrt(2)
        push!(ms, m); push!(ns, n); push!(U, u)
        push!(ms, -m); push!(ns, -n); push!(U, conj(u))
    end
    DisorderField(ms, ns, U)
end
Base.:*(a::Real, d::DisorderField) = DisorderField(d.ms, d.ns, a .* d.U)

"""
    onebody_matrix(t, d, θa, θb) -> h::Matrix{ComplexF64} (Nφ×Nφ), gauge 2

h[j'+1, j+1] = <j'| Σ_q e^{-q²/4} U_q e^{i q·R} |j> at twist (θa, θb).
"""
function onebody_matrix(t::Torus, d::DisorderField, θa::Real, θb::Real; deriv::Int = 0)
    Nphi = t.Nphi
    h = zeros(ComplexF64, Nphi, Nphi)
    for (m, n, u) in zip(d.ms, d.ns, d.U)
        qx, qy = qvec(t, m, n)
        pref = u * exp(-(qx^2 + qy^2) / 4) * cis((m * θa + n * θb) / Nphi) * cispi(-m * n / Nphi)
        deriv == 1 && (pref *= im * m / Nphi)
        deriv == 2 && (pref *= im * n / Nphi)
        for j in 0:Nphi-1
            jp = mod(j + n, Nphi)
            h[jp+1, j+1] += pref * cispi(2 * m * jp / Nphi)
        end
    end
    h
end
onebody_dtheta(t, d, θa, θb, μ) = onebody_matrix(t, d, θa, θb; deriv = μ)

"""
Precomputed one-body hops: for each basis state s and each (occupied j, empty j'), the index of
c†_{j'} c_j |s> and ±(pair index) with pair index p = j·Nφ + j' + 1 into vec(h') (sign = fermion
sign). Used in gather form: (H_dis x)[s] = Σ h[j,j'] sgn x[tgt] (valid because H_dis is Hermitian).
"""
struct HopTable
    tgt::Matrix{Int32}       # (N*(Nφ-N), D)
    sp::Matrix{Int16}        # sign * pair index
end
function build_hops(b::Basis)
    Nphi, N, D = b.Nphi, b.N, nbasis(b)
    @assert Nphi^2 < typemax(Int16)
    K = N * (Nphi - N)
    tgt = Matrix{Int32}(undef, K, D)
    sp = Matrix{Int16}(undef, K, D)
    @threads for i in 1:D
        s = b.states[i]
        k = 0
        for j in 0:Nphi-1
            occupied(s, j) || continue
            sg = fsign(s, j)
            s1 = s ⊻ (UInt64(1) << j)
            for jp in 0:Nphi-1
                occupied(s, jp) && continue
                k += 1
                tgt[k, i] = rank(b, s1 | (UInt64(1) << jp))
                sp[k, i] = sg * fsign(s1, jp) * (j * Nphi + jp + 1)
            end
        end
    end
    HopTable(tgt, sp)
end

"Twisted Hamiltonian (gauge 2) as a linear operator: Hint (real sparse) + Σ h_{j'j} c†_{j'} c_j."
mutable struct TwistedH
    b::Basis
    Hint::SparseMatrixCSC{Float64,Int}
    hops::HopTable
    h::Matrix{ComplexF64}
    hflat::Vector{ComplexF64} # hflat[j*Nφ + j' + 1] = h[j+1, j'+1]
    diag::Vector{ComplexF64}  # Σ_occ h_jj per state
end
function TwistedH(b::Basis, Hint, hops::HopTable, h::Matrix{ComplexF64})
    H = TwistedH(b, Hint, hops, h, vec(permutedims(h)), zeros(ComplexF64, nbasis(b)))
    set_onebody!(H, h); H
end
function set_onebody!(H::TwistedH, h::Matrix{ComplexF64})
    H.h = h
    H.hflat = vec(permutedims(h))
    b = H.b
    @threads for i in 1:nbasis(b)
        s = b.states[i]; acc = zero(ComplexF64)
        while s != 0
            j = trailing_zeros(s); acc += h[j+1, j+1]; s &= s - 1
        end
        H.diag[i] = acc
    end
    H
end
@inline function _row(H::TwistedH, i::Int, x)
    A = H.Hint; rv = rowvals(A); nz = nonzeros(A)
    hf = H.hflat; tgt = H.hops.tgt; sp = H.hops.sp
    acc = H.diag[i] * x[i]
    @inbounds for p in nzrange(A, i)      # symmetric: column i = row i
        acc += nz[p] * x[rv[p]]
    end
    @inbounds for k in axes(tgt, 1)
        q = Int(sp[k, i])
        acc += (q > 0 ? hf[q] : -hf[-q]) * x[tgt[k, i]]
    end
    acc
end
function apply!(y::AbstractVector{ComplexF64}, H::TwistedH, x::AbstractVector{ComplexF64})
    D = nbasis(H.b)
    if D > 20000 && nthreads() > 1 && !PAR_REALISATIONS[]
        @threads for i in 1:D
            @inbounds y[i] = _row(H, i, x)
        end
    else
        for i in 1:D
            @inbounds y[i] = _row(H, i, x)
        end
    end
    y
end
(H::TwistedH)(x) = apply!(similar(x), H, x)

"Dense matrix of the twisted H (small bases only); built directly, no matvecs."
function dense(H::TwistedH)
    D = nbasis(H.b)
    M = Matrix{ComplexF64}(H.Hint)
    tgt = H.hops.tgt; sp = H.hops.sp; hf = H.hflat
    for i in 1:D
        M[i, i] += H.diag[i]
        for k in axes(tgt, 1)
            q = Int(sp[k, i])
            M[i, tgt[k, i]] += q > 0 ? hf[q] : -hf[-q]
        end
    end
    M
end

"""
    lowest_states(H, nev; x0=nothing, tol=1e-10, dense_max=4000) -> (E, V)

The nev lowest eigenpairs. Dense for D ≤ dense_max, else Lanczos (KrylovKit, :SR) with
krylovdim = max(3nev+20, 64), warm-started from x0 if given.
"""
function lowest_states(H::TwistedH, nev::Int; x0 = nothing, tol = 1e-10, dense_max = 600,
                       krylovdim = max(3nev + 20, 64), maxiter = 300)
    D = nbasis(H.b)
    if D <= dense_max
        F = eigen(Hermitian(dense(H)), 1:nev)
        return F.values, F.vectors
    end
    if x0 isa AbstractMatrix          # block Lanczos from a block of starting vectors
        blk = KrylovKit.Block([Vector{ComplexF64}(x0[:, k]) for k in 1:size(x0, 2)])
        vals, vecs, info = eigsolve(H, blk, nev, :SR; ishermitian = true, tol = tol,
                                    krylovdim = max(krylovdim, 4 * size(x0, 2) + 20), maxiter = maxiter)
    else
        v0 = x0 === nothing ? normalize!(randn(ComplexF64, D)) : x0
        vals, vecs, info = eigsolve(H, v0, nev, :SR; ishermitian = true, tol = tol,
                                    krylovdim = krylovdim, maxiter = maxiter)
    end
    info.converged < nev && @warn "Lanczos: only $(info.converged)/$nev converged" info.normres[1:min(end, nev)]
    V = reduce(hcat, vecs[1:nev])
    # Rayleigh–Ritz in the found space to clean near-degenerate clusters
    HV = reduce(hcat, [H(V[:, k]) for k in 1:nev])
    F = eigen(Hermitian(V' * HV))
    return F.values, V * F.vectors
end

# --------------------------------------------------------------------------------------------
# Chern numbers
"gauge 2 → gauge 1: multiply component of basis state s by e^{-iθb J(s)/Nφ}."
function to_gauge1!(V::AbstractMatrix{ComplexF64}, b::Basis, θb::Real)
    for i in 1:nbasis(b)
        ph = cis(-θb * Jsum(b.states[i]) / b.Nphi)
        @views V[i, :] .*= ph
    end
    V
end

"Ŝ(θb) Ψ in gauge 1: the state at θa + 2π from the state at θa."
function shift_gauge1(V::AbstractMatrix{ComplexF64}, b::Basis, θb::Real)
    Nphi, N = b.Nphi, b.N
    W = zeros(ComplexF64, size(V))
    for i in 1:nbasis(b)
        s = b.states[i]
        if occupied(s, 0)
            s2 = (s >> 1) | (UInt64(1) << (Nphi - 1))
            f = (isodd(N - 1) ? -1 : 1) * cis(-θb)
        else
            s2 = s >> 1
            f = 1.0 + 0im
        end
        r = rank(b, s2)
        @views W[r, :] .= f .* V[i, :]
    end
    W
end

"""
    twist_grid(t, b, Hint, hops, dis, M1, M2, nev; kw...) -> (E[nev,M1,M2], Ψ[M1,M2] gauge-1 matrices)

Lowest nev states on the grid θa = 2πk/M1, θb = 2πl/M2 (k = 0..M1-1, l = 0..M2-1), converted to
gauge 1. Warm starts along a snake path.
"""
function twist_grid(t::Torus, b::Basis, Hint, hops, dis::DisorderField, M1::Int, M2::Int, nev::Int;
                    tol = 1e-10, dense_max = 600, verbose = false)
    E = zeros(nev, M1, M2)
    Ψ = Matrix{Matrix{ComplexF64}}(undef, M1, M2)
    H = TwistedH(b, Hint, hops, onebody_matrix(t, dis, 0.0, 0.0))
    x0 = nothing
    for k in 0:M1-1
        ls = iseven(k) ? (0:M2-1) : reverse(0:M2-1)
        for l in ls
            θa, θb = 2π * k / M1, 2π * l / M2
            set_onebody!(H, onebody_matrix(t, dis, θa, θb))
            e, V = lowest_states(H, nev; x0 = x0, tol = tol, dense_max = dense_max)
            x0 = normalize!(vec(sum(V, dims = 2)) .+ 1e-3 .* normalize!(randn(ComplexF64, size(V, 1))))
            E[:, k+1, l+1] = e
            Ψ[k+1, l+1] = to_gauge1!(copy(V), b, θb)
            verbose && println("  θ=($k,$l) E[1:$(min(nev,4))]=", round.(e[1:min(nev, 4)], digits = 6))
        end
    end
    E, Ψ
end

linkdet(A, B) = (d = det(A' * B); d / abs(d))

"""
    chern_fhs(b, Ψ, cols; step=1) -> (C::Float64, minabsdet)

Total (non-abelian) Chern number of the subspace spanned by columns `cols` (Fukui–Hatsugai–Suzuki
2005 eqs. (8),(9),(16)), on the grid Ψ[k,l] in gauge 1. `step` subsamples the grid (convergence
check). Returns the raw sum/2π (an integer up to rounding) and the smallest |det| of a link overlap
(a small value flags a too-coarse mesh or a closing gap).
"""
function chern_fhs(b::Basis, Ψ::Matrix{Matrix{ComplexF64}}, cols; step::Int = 1)
    M1, M2 = size(Ψ)
    @assert M1 % step == 0 && M2 % step == 0
    ks = 0:step:M1-1; ls = 0:step:M2-1
    m1, m2 = length(ks), length(ls)
    # state at grid point (k,l), with k = m1 meaning θa = 2π (glued with Ŝ)
    function st(k, l)
        kk, ll = ks[mod(k, m1)+1], ls[mod(l, m2)+1]
        V = Ψ[kk+1, ll+1][:, cols]
        k == m1 ? shift_gauge1(V, b, 2π * ll / M2) : V
    end
    tot = 0.0; mind = Inf
    U1 = zeros(ComplexF64, m1, m2); U2 = zeros(ComplexF64, m1 + 1, m2)
    for k in 0:m1-1, l in 0:m2-1
        A = Ψ[ks[k+1]+1, ls[l+1]+1][:, cols]
        d1 = det(A' * st(k + 1, l)); mind = min(mind, abs(d1)); U1[k+1, l+1] = d1 / abs(d1)
        d2 = det(A' * st(k, l + 1)); mind = min(mind, abs(d2)); U2[k+1, l+1] = d2 / abs(d2)
    end
    # The column k = m1 is the column k = 0 (same lattice sites): its θb-links are those of k = 0.
    # Only the θa-links that cross the boundary use the gluing Ŝ(θb) (lattice gauge field on the
    # lattice torus, so the plaquette sum is exactly 2π × integer; FHS 2005).
    U2[m1+1, :] .= U2[1, :]
    for k in 0:m1-1, l in 0:m2-1
        F = U1[k+1, l+1] * U2[k+2, l+1] * conj(U1[k+1, mod(l + 1, m2)+1]) * conj(U2[k+1, l+1])
        tot += angle(F)
    end
    tot / 2π, mind
end

"""
    group_cherns(b, Ψ, E; g=3, ngroups) -> Vector of (C, minimum gap above the group over the grid,
    group bandwidth max over grid)

Chern numbers of energy-ordered groups of g states (Wan et al. 2005 Sec. III B definition).
"""
function group_cherns(b::Basis, Ψ, E; g::Int = 3, ngroups::Int = size(E, 1) ÷ g, step = 1)
    out = NamedTuple[]
    for G in 1:ngroups
        cols = (g*(G-1)+1):(g*G)
        C, mind = chern_fhs(b, Ψ, cols; step = step)
        gapabove = size(E, 1) >= g * G + 1 ? minimum(E[g*G+1, :, :] .- E[g*G, :, :]) : NaN
        gapbelow = G > 1 ? minimum(E[g*(G-1)+1, :, :] .- E[g*(G-1), :, :]) : NaN
        width = maximum(E[g*G, :, :] .- E[g*(G-1)+1, :, :])
        push!(out, (C = C, mindet = mind, gapabove = gapabove, gapbelow = gapbelow, width = width,
                    Emean = sum(E[cols, :, :]) / (length(cols) * size(E, 2) * size(E, 3))))
    end
    out
end

"""
    kubo_chern(t, b, Hint, hops, dis, q, M) -> C

Independent check (derivatives, no overlaps): C = qν − (1/2π)∫ i tr(P[∂_a P, ∂_b P]) d²θ in gauge 2,
P = projector on the q lowest states, ∂P from first-order perturbation theory with the analytic
∂H/∂θ (one-body). Full diagonalisation, so small bases only. Trapezoidal rule on an M×M grid
(the integrand is smooth and periodic in gauge 2).
"""
function kubo_chern(t::Torus, b::Basis, Hint, hops, dis::DisorderField, q::Int, M::Int)
    H = TwistedH(b, Hint, hops, onebody_matrix(t, dis, 0.0, 0.0))
    Ha = TwistedH(b, spzeros(Float64, nbasis(b), nbasis(b)), hops, onebody_matrix(t, dis, 0.0, 0.0))
    tot = 0.0
    for k in 0:M-1, l in 0:M-1
        θa, θb = 2π * k / M, 2π * l / M
        set_onebody!(H, onebody_matrix(t, dis, θa, θb))
        F = eigen(Hermitian(dense(H)))
        set_onebody!(Ha, onebody_dtheta(t, dis, θa, θb, 1)); dA = F.vectors' * dense(Ha) * F.vectors
        set_onebody!(Ha, onebody_dtheta(t, dis, θa, θb, 2)); dB = F.vectors' * dense(Ha) * F.vectors
        E = F.values; D = length(E)
        f = 0.0
        for a in 1:q, n in q+1:D
            f += -2 * imag(dA[a, n] * dB[n, a]) / (E[n] - E[a])^2
        end
        tot += f
    end
    integral = tot * (2π / M)^2
    q * b.N / b.Nphi - integral / 2π
end

"""
    wilson_loop_phases(b, Ψ, cols) -> φ[l, i]

Eigenphases of the Wilson loop along θa (product of polar-decomposed link matrices, glued with Ŝ)
at each θb_l: hybrid Wannier centres of the multiplet. Their total winding as θb goes once round is
the Chern number (charge pumped per flux quantum inserted along the other cycle).
"""
function wilson_loop_phases(b::Basis, Ψ, cols)
    M1, M2 = size(Ψ)
    φ = zeros(M2, length(cols))
    for l in 0:M2-1
        Wl = Matrix{ComplexF64}(I, length(cols), length(cols))
        for k in 0:M1-1
            A = Ψ[k+1, l+1][:, cols]
            B = k == M1 - 1 ? shift_gauge1(Ψ[1, l+1][:, cols], b, 2π * l / M2) : Ψ[k+2, l+1][:, cols]
            S = svd(A' * B)
            Wl = Wl * (S.U * S.Vt)
        end
        φ[l+1, :] = sort(angle.(eigvals(Wl)))
    end
    φ
end

end # module
