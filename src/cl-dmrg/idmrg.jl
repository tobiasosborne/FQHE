# idmrg.jl — infinite DMRG (McCulloch 2008, arXiv:0804.2509) for the cylinder orbital chain
#
# Unit cell of Lc orbitals (Lc a multiple of q for ν = p/q). Charge: each orbital carries the
# shifted U(1) charge Q = q n − p, so a neutral cell has Q = 0 and link charges stay bounded.
# Each iteration: the centre region holds two cells (2Lc sites) between a left environment EL
# and a right environment ER (MPO-contracted half-infinite blocks). The centre is optimised by a
# two-site sweep (middle → right end → left end → middle) with White's density-matrix
# perturbation ("noise"), then split at the middle bond by SVD, ψ = [A-cell] S [B-cell];
# the A-cell is absorbed into EL and the B-cell into ER (the chain grows by 2Lc orbitals), and
# the next centre is predicted by McCulloch's rule  ψ' = A'(S B) · R S_prev⁻¹ L · B'(A S).
# The energy per orbital is e = (E_n − E_{n−1})/(2Lc), E_n the Lanczos eigenvalue.

using ITensors, ITensorMPS
using KrylovKit: eigsolve
using LinearAlgebra
using Printf

mutable struct IDMRG
    Lc::Int
    p::Int
    q::Int
    sites::Vector{Index}        # 2Lc site indices
    W::Vector{ITensor}          # 2Lc MPO tensors, W[j](dag(wl[j]), wl[j+1], s', dag(s))
    wl::Vector{Index}           # 2Lc+1 MPO link copies
    EL::ITensor
    ER::ITensor
    M::Vector{ITensor}          # centre-region MPS tensors
    S::ITensor                  # centre singular values of the last iteration (u_n, v_n)
    Sprev::ITensor
    E::Vector{Float64}          # Lanczos energies per iteration
    truncerr::Vector{Float64}   # max discarded weight in each iteration's sweep
    chi::Vector{Int}
    Xmom::ITensor               # Σ_k k δn_k on the left half, in the left Schmidt basis
    Zmom::ITensor               # Σ_k δn_k on the left half, in the left Schmidt basis
    lastA::Vector{Vector{ITensor}}   # last few A-cells (for correlation functions)
    fsm::FSM
    perm::Vector{Int}
end

"Product-state centre for a root occupation pattern `root` (length Lc, repeated twice)."
function _product_centre(sites, root, p, q, lL, lR)
    N = length(sites)
    occ = vcat(root, root)
    M = ITensor[]
    # link charges: q(l_j) = q(l_{j-1}) − Q(s_j)   (flux zero for A(dag(l_{j-1}), s_j, l_j))
    qcur = 0
    prev = lL
    for j in 1:N
        Qs = q * occ[j] - p
        qcur -= Qs
        nxt = j == N ? lR : Index(QN("Q", qcur) => 1; tags="Link,c=$j")
        T = ITensor(dag(prev), sites[j], nxt)
        T[dag(prev)=>1, sites[j]=>occ[j]+1, nxt=>1] = 1.0
        push!(M, T)
        prev = nxt
    end
    @assert qcur == 0 "root pattern is not neutral"
    return M
end

function IDMRG(fsm::FSM, Lc::Int, p::Int, q::Int, root::Vector{Int})
    @assert Lc % q == 0 && sum(root) * q == p * Lc
    N = 2Lc
    sites = [orbital_site(p, q; tags="Site,Orb,c=$j") for j in 1:N]
    l0, perm = fsm_linkindex(fsm)
    ip = invperm(perm)
    wl = [sim(l0; tags="Link,mpo,w=$j") for j in 1:N+1]
    W = [fsm_itensor(fsm, wl[j], wl[j+1], sites[j], perm) for j in 1:N]
    lL = Index(QN("Q", 0) => 1; tags="Link,bL")
    lR = Index(QN("Q", 0) => 1; tags="Link,bR")
    # EL(lL, wl[1], dag(lL')), ER(dag(lR), dag(wl[N+1]), lR')
    EL = ITensor(lL, wl[1], dag(prime(lL)))
    EL[lL=>1, wl[1]=>ip[fsm.start], dag(prime(lL))=>1] = 1.0
    ER = ITensor(dag(lR), dag(wl[N+1]), prime(lR))
    ER[dag(lR)=>1, dag(wl[N+1])=>ip[fsm.done], prime(lR)=>1] = 1.0
    M = _product_centre(sites, root, p, q, lL, lR)
    S0 = ITensor(1.0, dag(lL), lR)       # trivial "previous" Schmidt values (index arrows as in ψ)
    X0 = ITensor(0.0, lL, dag(prime(lL)))
    return IDMRG(Lc, p, q, sites, W, wl, EL, ER, M, S0, S0, Float64[], Float64[], Int[],
                 X0, X0, Vector{ITensor}[], fsm, perm)
end

# environments
_lstep(E, A, W) = ((E * A) * W) * dag(prime(A))
_rstep(E, B, W) = ((E * B) * W) * dag(prime(B))

struct _Heff
    L::ITensor
    W1::ITensor
    W2::ITensor
    R::ITensor
end
(H::_Heff)(x::ITensor) = noprime((((H.L * x) * H.W1) * H.W2) * H.R)

"""
    iterate!(st; maxdim, cutoff, noise, krylovdim=4, maxiter=1, sweeps=1)

One iDMRG iteration (grows the chain by 2Lc). Returns the energy per orbital estimate.
"""
function iterate!(st::IDMRG; maxdim=100, cutoff=1e-10, noise=0.0, krylovdim=4, maxiter=1,
                  sweeps=1, eigtol=1e-12, keepA=0)
    N = 2st.Lc
    Lc = st.Lc
    M = st.M
    W = st.W
    # environments inside the centre region: LE[j+1] = sites 1..j absorbed; RE[j] = sites j..N
    LE = Vector{ITensor}(undef, N + 1)
    RE = Vector{ITensor}(undef, N + 1)
    LE[1] = st.EL
    RE[N+1] = st.ER
    # orthogonality centre is at site Lc (sites < Lc left-canonical, > Lc right-canonical)
    for j in 1:Lc-1
        LE[j+1] = _lstep(LE[j], M[j], W[j])
    end
    for j in N:-1:Lc+2
        RE[j] = _rstep(RE[j+1], M[j], W[j])
    end
    maxtrunc = 0.0
    energy = NaN
    function update!(j, dir; final=false)
        φ = M[j] * M[j+1]
        H = _Heff(LE[j], W[j], W[j+1], RE[j+2])
        vals, vecs, info = eigsolve(H, φ, 1, :SR; ishermitian=true, tol=eigtol,
                                    krylovdim=krylovdim, maxiter=maxiter, verbosity=0)
        energy = vals[1]
        φ = vecs[1]
        Linds = uniqueinds(M[j], M[j+1])
        if final
            U, Sv, V, spec = svd(φ, Linds; maxdim=maxdim, cutoff=cutoff,
                                lefttags="Link,u", righttags="Link,v")
            maxtrunc = max(maxtrunc, spec.truncerr)
            return U, Sv, V
        end
        drho = nothing
        if noise > 0
            if dir == :right
                nt = (LE[j] * W[j]) * φ
            else
                nt = φ * (W[j+1] * RE[j+2])
            end
            drho = noise * (nt * dag(noprime(nt)))
            dir == :right || (drho = nothing; nothing)
        end
        if dir == :right
            Lt, Rt, spec = factorize(φ, Linds; ortho="left", which_decomp="eigen",
                                     eigen_perturbation=drho, maxdim=maxdim, cutoff=cutoff,
                                     tags="Link,c=$j")
            M[j] = Lt; M[j+1] = Rt
            LE[j+1] = _lstep(LE[j], M[j], W[j])
        else
            Rinds = uniqueinds(M[j+1], M[j])
            if noise > 0
                nt = φ * (W[j+1] * RE[j+2])
                drho = noise * (nt * dag(noprime(nt)))
            end
            Lt, Rt, spec = factorize(φ, Rinds; ortho="left", which_decomp="eigen",
                                     eigen_perturbation=drho, maxdim=maxdim, cutoff=cutoff,
                                     tags="Link,c=$j")
            M[j+1] = Lt; M[j] = Rt
            RE[j+1] = _rstep(RE[j+2], M[j+1], W[j+1])
        end
        maxtrunc = max(maxtrunc, spec.truncerr)
        return nothing
    end
    for sw in 1:sweeps
        for j in Lc:N-1
            update!(j, :right)
        end
        for j in N-1:-1:1
            update!(j, :left)
        end
        for j in 1:Lc-1
            update!(j, :right)
        end
    end
    U, Sv, V = update!(Lc, :right; final=true)
    M[Lc] = U
    M[Lc+1] = V
    push!(st.E, energy)
    push!(st.truncerr, maxtrunc)
    push!(st.chi, dim(commonind(U, Sv)))
    # ---- grow: absorb cells into environments
    ELn = LE[Lc]
    ELn = _lstep(ELn, M[Lc], W[Lc])
    ERn = RE[Lc+2]
    ERn = _rstep(ERn, M[Lc+1], W[Lc+1])
    # momentum of left Schmidt states (positions relative to the new left boundary: site j at j−Lc)
    _update_xmom!(st, M[1:Lc])
    if keepA > 0
        push!(st.lastA, copy(M[1:Lc]))
        length(st.lastA) > keepA && popfirst!(st.lastA)
    end
    ELn = replaceind(ELn, st.wl[Lc+1], st.wl[1])
    ERn = replaceind(ERn, st.wl[Lc+1], st.wl[N+1])
    # ---- predict next centre (McCulloch)
    u = commonind(U, Sv); v = commonind(Sv, V)
    # right cell → left-canonical
    A2 = ITensor[]
    X = Sv * M[Lc+1]
    for j in Lc+1:N
        Linds = j == Lc + 1 ? (u, st.sites[j]) : (commonind(A2[end], X), st.sites[j])
        Q, R = qr(X, Linds; tags="Link,p=$j")
        push!(A2, Q)
        X = j < N ? R * M[j+1] : R
    end
    Rout = X
    # left cell → right-canonical
    B2 = Vector{ITensor}(undef, Lc)
    Y = M[Lc] * Sv
    for j in Lc:-1:1
        Rinds = j == Lc ? (st.sites[j], v) : (st.sites[j], commonind(B2[j+1], Y))
        Q, R = qr(Y, Rinds; tags="Link,p=$j")
        B2[j] = Q
        Y = j > 1 ? M[j-1] * R : R
    end
    Lout = Y
    Sinv = _pinv_diag(st.S)
    mid = Rout * dag(Sinv) * Lout
    newM = Vector{ITensor}(undef, N)
    for j in 1:Lc
        newM[j] = replaceind(A2[j], st.sites[Lc+j], st.sites[j])
        newM[Lc+j] = replaceind(B2[j], st.sites[j], st.sites[Lc+j])
    end
    newM[Lc] = newM[Lc] * mid
    newM[Lc] /= norm(newM[Lc])
    st.M = newM
    st.EL = ELn
    st.ER = ERn
    st.Sprev = st.S
    st.S = Sv
    n = length(st.E)
    return n >= 2 ? (st.E[n] - st.E[n-1]) / N : NaN
end

"Elementwise pseudo-inverse of a diagonal (Schmidt-value) ITensor."
function _pinv_diag(S::ITensor)
    smax = maximum(abs, ITensors.data(S))
    return map(x -> abs(x) > 1e-7 * smax ? 1 / x : 0.0, S)
end

function _update_xmom!(st::IDMRG, A::Vector{ITensor})
    # Positions relative to the new boundary: site j of the absorbed cell sits at j − Lc.
    #   X_new = T(X_old) − Lc·T(Z_old) + Σ_j (j−Lc) T_j(δn),   Z_new = T(Z_old) + Σ_j T_j(δn)
    # (T = transfer through the cell, T_j = transfer with δn inserted at site j).
    Lc = st.Lc
    ν = st.p / st.q
    transfer(Y) = begin
        for j in 1:Lc
            Y = (Y * A[j]) * dag(prime(A[j], "Link"))
        end
        Y
    end
    lin = first(filter(i -> hastags(i, "Link"), uniqueinds(A[1], A[2])))
    sidx(T) = first(filter(i -> hastags(i, "Site"), inds(T)))
    Xn = nothing; Zn = nothing
    if norm(st.Zmom) > 0 || norm(st.Xmom) > 0
        TX = transfer(st.Xmom); TZ = transfer(st.Zmom)
        Xn = TX - Lc * TZ
        Zn = TZ
    end
    for j in 1:Lc
        T = delta(dag(lin), prime(lin))
        for k in 1:Lc
            if k == j
                si = sidx(A[k])
                op = ITensor(OP_N .- ν .* OP_I, prime(si), dag(si))
                T = ((T * A[k]) * op) * dag(prime(A[k]))
            else
                T = (T * A[k]) * dag(prime(A[k], "Link"))
            end
        end
        Xn = Xn === nothing ? (j - Lc) * T : Xn + (j - Lc) * T
        Zn = Zn === nothing ? T : Zn + T
    end
    st.Xmom = Xn
    st.Zmom = Zn
end

"Schmidt values at the centre bond with their charge sector: [(Q, λ)]."
function schmidt_spectrum(st::IDMRG)
    S = st.S
    u = inds(S)[1]
    out = Tuple{Int,Float64}[]
    for b in nzblocks(S)
        blk = ITensors.blockview(ITensors.tensor(S), b)
        qnv = val(qn(u, b[1]), "Q")
        for k in 1:size(blk, 1)
            push!(out, (qnv, blk[k, k]))
        end
    end
    return out
end

"Entanglement entropy at the centre bond."
function entropy(st::IDMRG)
    λ = [x[2] for x in schmidt_spectrum(st)]
    p = λ .^ 2
    p ./= sum(p)
    return -sum(x -> x > 0 ? x * log(x) : 0.0, p)
end

"""
    es_with_momentum(st) -> Vector of (Q, K, ξ) with entanglement energy ξ = −2 log λ

Momentum K of each left Schmidt state = diagonal of X = Σ_{k≤0} k δn_k in the Schmidt basis
(exact U(1) and K conservation make X diagonal up to truncation; the off-diagonal weight is
returned as the second value). K is shifted so the lowest-ξ state of each charge sector has K=0.
"""
function es_with_momentum(st::IDMRG)
    S = st.S
    u = commonind(S, st.Xmom)
    v = uniqueind(S, st.Xmom)
    Sd = Array(S, u, v)
    Xd = Array(st.Xmom, u, prime(u))
    χ = dim(u)
    qs = Int[]
    for b in 1:nblocks(u)
        append!(qs, fill(val(qn(u, b), "Q"), blockdim(u, b)))
    end
    λ = [Sd[k, k] for k in 1:χ]
    K = [Xd[k, k] for k in 1:χ]
    offd = sqrt(max(sum(abs2, Xd) - sum(abs2, K), 0.0) / max(sum(abs2, Xd), 1e-300))
    out = [(qs[k], K[k], -2log(λ[k])) for k in 1:χ if λ[k] > 0]
    # shift K per sector so that the lowest-ξ state of each sector has K = 0
    res = Tuple{Int,Float64,Float64}[]
    for qv in unique(first.(out))
        sec = filter(x -> x[1] == qv, out)
        k0 = sec[argmin(last.(sec))][2]
        append!(res, [(x[1], x[2] - k0, x[3]) for x in sec])
    end
    return res, offd
end

"""
    density_correlations(st; rmax) -> (r, C(r)) connected ⟨δn_0 δn_{-r}⟩ on the left half,
using the stored A-cells (st.lastA, oldest first) and the centre Schmidt values.
Positions: site Lc of the newest cell is 0.
"""
function density_correlations(st::IDMRG)
    cells = st.lastA
    A = reduce(vcat, cells)               # sites ordered left → right
    Nt = length(A)
    s = st.sites
    ν = st.p / st.q
    sidx(T) = first(filter(i -> hastags(i, "Site"), inds(T)))
    Sv = st.S
    u = commonind(A[end], Sv)
    Svd = dense(Sv)
    ρR = (Svd * dag(prime(Svd, u)))       # (u, u') Λ² on the right boundary — contract over v
    # transfer from the left with identity (left-canonical), insert ops
    lin = first(filter(i -> hastags(i, "Link") && !hasind(A[2], i), inds(A[1])))
    function expect(ops::Dict{Int,Matrix{Float64}})
        T = delta(dag(lin), prime(lin))
        for k in 1:Nt
            si = sidx(A[k])
            if haskey(ops, k)
                op = ITensor(ops[k], prime(si), dag(si))
                T = ((T * A[k]) * op) * dag(prime(A[k]))
            else
                T = (T * A[k]) * dag(prime(A[k], "Link"))
            end
        end
        return scalar(T * ρR)
    end
    DN = OP_N .- ν .* OP_I
    one_pt = [expect(Dict(k => DN)) for k in 1:Nt]
    rs = Int[]; Cs = Float64[]
    for r in 1:Nt-1
        k0 = Nt; k1 = Nt - r
        c = expect(Dict(k0 => DN, k1 => DN)) - one_pt[k0] * one_pt[k1]
        push!(rs, r); push!(Cs, c)
    end
    return rs, Cs, one_pt
end
