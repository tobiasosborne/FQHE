# mpo.jl — finite-state-machine MPO for the cylinder Hamiltonian (node cl-dmrg)
#
# Operators on one orbital, basis (1 = empty, 2 = occupied); hard-core bosons a, a† with explicit
# Jordan–Wigner strings F = (−1)^n (sign derivation in nodes/cl-dmrg.md, "Jordan–Wigner").
# Channel layout of the translation-invariant bulk tensor W[in, out] (operators on the site):
#   start → start : I                      done → done : I
#   pattern P ∈ {1: (a†, a, a, a†), 2: (a, a†, a†, a)}   (2 = Hermitian conjugate of 1)
#   start → pre[P][1]         : op1
#   pre[P][j] → pre[P][j+1]   : F
#   pre[P][g] → span[P][g]    : B_g ⊗ op2
#   span[P][g] → span[P][g]   : A_g ⊗ I
#   span[P][g] → suf[P][g]    : C_g ⊗ op3
#   suf[P][j] → suf[P][j-1]   : F ;   suf[P][1] → done : op4
#   diagonal (n n and δn δn):  start → d : B ⊗ X ; d → d : A ⊗ I ; d → done : C ⊗ X
# A term with gap g and inner span d gets weight C_g A_g^{d-1} B_g = fitted C_g(d).

using ITensors

const OP_I  = [1.0 0.0; 0.0 1.0]
const OP_N  = [0.0 0.0; 0.0 1.0]
const OP_F  = [1.0 0.0; 0.0 -1.0]
const OP_AD = [0.0 0.0; 1.0 0.0]   # a†: |occ⟩⟨empty|, matrix[s', s]
const OP_A  = [0.0 1.0; 0.0 0.0]

"Exact state-space representation of a finite sequence (shift register)."
function exactfit(c::AbstractVector{<:Real})
    M = length(c)
    A = zeros(M, M)
    for k in 1:M-1
        A[k+1, k] = 1.0
    end
    B = zeros(M); M > 0 && (B[1] = 1.0)
    return ExpFit(A, B, Float64.(c), 0.0, 0.0)
end

struct FSM
    w::Int
    W::Array{Float64,4}        # W[in, out, s', s]
    qn::Vector{Int}            # channel charge (scaled units, see header of idmrg.jl)
    start::Int
    done::Int
    fits::Dict{Symbol,Any}     # the fits used, for reporting
end

"""
    build_fsm(spec; ν, mode=:fit, tol=1e-10, taper=…, qscale=1)

`mode=:exact` uses shift registers (exact for the given finite sequences); `mode=:fit` compresses
each sequence with `expfit` to absolute accuracy `tol`. `qscale` = charge unit of one electron
(q for the iMPS shifted charge q n − p; 1 for plain particle number).
"""
function build_fsm(spec::HamSpec; mode=:fit, tol=1e-10, qscale=1, Λmax=80, ddn_fit=nothing)
    ν = spec.ν
    G = length(spec.C)
    fitC = [mode == :exact ? exactfit(c) : expfit(c; tol=tol, Λmax=Λmax) for c in spec.C]
    fitDn = mode == :exact ? exactfit(spec.Dn) : expfit(spec.Dn; tol=tol, Λmax=Λmax)
    fitDdn = ddn_fit !== nothing ? ddn_fit :
             (mode == :exact ? exactfit(spec.Ddn) : expfit(spec.Ddn; tol=tol, Λmax=Λmax))
    # channel allocation
    ch = 0
    nextch(k=1) = (r = (ch+1):(ch+k); ch += k; r)
    start = first(nextch()); done = first(nextch())
    qn = Int[0, 0]
    pre = [collect(nextch(G)) for P in 1:2]
    span = [[collect(nextch(length(fitC[g].B))) for g in 1:G] for P in 1:2]
    suf = [collect(nextch(G)) for P in 1:2]
    dn = collect(nextch(length(fitDn.B)))
    ddn = collect(nextch(length(fitDdn.B)))
    w = ch
    qn = zeros(Int, w)
    for P in 1:2
        s = P == 1 ? 1 : -1      # charge of op1: a† (+1) for P=1
        qn[pre[P]] .= -s * qscale
        for g in 1:G
            qn[span[P][g]] .= 0
        end
        qn[suf[P]] .= s * qscale
    end
    W = zeros(w, w, 2, 2)
    add!(i, j, c, op) = (W[i, j, :, :] .+= c .* op)
    add!(start, start, 1.0, OP_I)
    add!(done, done, 1.0, OP_I)
    ops = ((OP_AD, OP_A, OP_A, OP_AD), (OP_A, OP_AD, OP_AD, OP_A))
    for P in 1:2
        o1, o2, o3, o4 = ops[P]
        G > 0 && add!(start, pre[P][1], 1.0, o1)
        for j in 1:G-1
            add!(pre[P][j], pre[P][j+1], 1.0, OP_F)
        end
        for g in 1:G
            f = fitC[g]
            sp = span[P][g]
            for a in eachindex(sp)
                add!(pre[P][g], sp[a], f.B[a], o2)
                for b in eachindex(sp)
                    f.A[b, a] != 0 && add!(sp[a], sp[b], f.A[b, a], OP_I)
                end
                add!(sp[a], suf[P][g], f.C[a], o3)
            end
        end
        for j in 2:G
            add!(suf[P][j], suf[P][j-1], 1.0, OP_F)
        end
        G > 0 && add!(suf[P][1], done, 1.0, o4)
    end
    OP_DN = OP_N .- ν .* OP_I
    for (chs, f, X) in ((dn, fitDn, OP_N), (ddn, fitDdn, OP_DN))
        for a in eachindex(chs)
            add!(start, chs[a], f.B[a], X)
            for b in eachindex(chs)
                f.A[b, a] != 0 && add!(chs[a], chs[b], f.A[b, a], OP_I)
            end
            add!(chs[a], done, f.C[a], X)
        end
    end
    return FSM(w, W, qn, start, done, Dict(:C => fitC, :Dn => fitDn, :Ddn => fitDdn))
end

# ---------------------------------------------------------------- ITensor conversion

"Orbital site index with shifted charge q·n − p (QN name \"Q\")."
orbital_site(p::Int, q::Int; tags="Site,Orb") =
    Index([QN("Q", -p) => 1, QN("Q", q - p) => 1]; tags=tags)

"QN link index for the FSM channels (channels sorted by charge); returns (index, perm)."
function fsm_linkindex(fsm::FSM; tags="Link,mpo")
    perm = sortperm(fsm.qn; alg=MergeSort)
    qs = fsm.qn[perm]
    blocks = Pair{QN,Int}[]
    for q in unique(qs)
        push!(blocks, QN("Q", q) => count(==(q), qs))
    end
    return Index(blocks; tags=tags), perm
end

"Bulk MPO tensor W(dag(wl), wr, s', dag(s)) with links wl, wr (copies of the FSM link index)."
function fsm_itensor(fsm::FSM, wl::Index, wr::Index, s::Index, perm)
    Wp = fsm.W[perm, perm, :, :]
    return ITensor(Wp, dag(wl), wr, prime(s), dag(s))
end

"Finite MPO (ITensorMPS.MPO) for sites `s` with open boundaries (start at left, done at right)."
function finite_mpo(fsm::FSM, s::Vector{<:Index})
    N = length(s)
    l0, perm = fsm_linkindex(fsm)
    links = [sim(l0; tags="Link,l=$j") for j in 0:N]
    ip = invperm(perm)
    Ws = ITensor[]
    for j in 1:N
        push!(Ws, fsm_itensor(fsm, links[j], links[j+1], s[j], perm))
    end
    Lv = ITensor(links[1]); Lv[links[1]=>ip[fsm.start]] = 1.0
    Rv = ITensor(dag(links[N+1])); Rv[dag(links[N+1])=>ip[fsm.done]] = 1.0
    Ws[1] = Lv * Ws[1]
    Ws[N] = Ws[N] * Rv
    return Ws
end

"Dense matrix of a finite MPO (basis index 1 + Σ_k n_k 2^{k-1})."
function dense_matrix(Ws::Vector{ITensor}, s::Vector{<:Index})
    T = Ws[1]
    for j in 2:length(Ws)
        T *= Ws[j]
    end
    N = length(s)
    A = Array(T, [prime(x) for x in s]..., s...)
    return reshape(A, 2^N, 2^N)
end
