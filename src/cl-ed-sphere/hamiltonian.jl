# Second-quantised interaction tables and the many-body Hamiltonian.
#
#   H = Σ_{b1<b2, b3<b4} A2(b1 b2; b3 b4) c†_{b1} c†_{b2} c_{b4} c_{b3}
#     + Σ_{b1<b2<b3, b4<b5<b6} A3(b1 b2 b3; b4 b5 b6) c†_{b1} c†_{b2} c†_{b3} c_{b6} c_{b5} c_{b4}
#     + constant
# (b = bit positions). A2(P; P') = ⟨P|V|P'⟩ in the normalised antisymmetric pair basis
# |P⟩ = c†_{b1} c†_{b2}|0⟩; likewise A3 for triples. All amplitudes are real, H is real symmetric.
#
# Pair matrix elements from pseudopotentials: with ⟨m1 m2|V|m3 m4⟩ = Σ_L V_L ⟨l m1 l m2|L M⟩⟨l m3 l m4|L M⟩,
#   same spin:     A2 = ⟨12|V|34⟩ − ⟨12|V|43⟩ = 2 Σ_{L: 2l−L odd} V_L CG12 CG34,
#   opposite spin: A2(k↑ l↓; i↑ j↓) = ⟨kl|V|ij⟩ (all L).
# (CG(l m2 l m1|LM) = (−1)^{2l−L} CG(l m1 l m2|LM).)  For N = 2 this gives energy V_L for each allowed L.

using WignerSymbols

struct TermTable{K}
    start::Vector{Int}          # by key; terms start[key]:start[key+1]-1
    targets::Vector{NTuple{K,UInt8}}
    amps::Vector{Float64}
end

function _table(nb::Int, K::Int, dict::Dict)
    nkeys = nb^K
    cnt = zeros(Int, nkeys)
    for (key, v) in dict
        cnt[key] = length(v)
    end
    start = Vector{Int}(undef, nkeys + 1)
    start[1] = 1
    for k in 1:nkeys
        start[k+1] = start[k] + cnt[k]
    end
    targets = Vector{NTuple{K,UInt8}}(undef, start[end] - 1)
    amps = Vector{Float64}(undef, start[end] - 1)
    for (key, v) in dict
        for (t, (tg, a)) in enumerate(v)
            targets[start[key]+t-1] = tg
            amps[start[key]+t-1] = a
        end
    end
    TermTable{K}(start, targets, amps)
end

@inline pairkey(nb, b3, b4) = b3 * nb + b4 + 1
@inline triplekey(nb, b4, b5, b6) = (b4 * nb + b5) * nb + b6 + 1

"CG table cg[i1+1, i2+1, L+1] = ⟨l m1 l m2 | L, m1+m2⟩ for a shell of 2l."
function cg_table(twol::Int)
    l = twol // 2
    cg = zeros(twol + 1, twol + 1, twol + 1)
    for i1 in 0:twol, i2 in 0:twol
        m1 = i1 - l
        m2 = i2 - l
        M = m1 + m2
        for L in 0:twol
            abs(M) ≤ L || continue
            cg[i1+1, i2+1, L+1] = clebschgordan(Float64, l, m1, l, m2, L, M)
        end
    end
    cg
end

"""
    pair_table(V; spinful=false, tol=1e-14)

Two-body table from pseudopotentials V (V[L+1] = V_L, L = 0..2l).
"""
function pair_table(V::AbstractVector; spinful::Bool = false, tol = 1e-14)
    twol = length(V) - 1
    norb = twol + 1
    cg = cg_table(twol)
    nb = spinful ? 2norb : norb
    d = Dict{Int,Vector{Tuple{NTuple{2,UInt8},Float64}}}()
    # same-spin block (one or two copies)
    for sp in (spinful ? (0, 1) : (0,))
        sh = sp * norb
        for i3 in 0:twol, i4 in i3+1:twol
            M = i3 + i4
            v = Tuple{NTuple{2,UInt8},Float64}[]
            for i1 in max(0, M - twol):twol
                i2 = M - i1
                i2 > i1 || continue
                i2 ≤ twol || continue
                a = 0.0
                for L in 0:twol
                    isodd(twol - L) || continue
                    a += 2 * V[L+1] * cg[i1+1, i2+1, L+1] * cg[i3+1, i4+1, L+1]
                end
                abs(a) > tol && push!(v, ((UInt8(i1 + sh), UInt8(i2 + sh)), a))
            end
            isempty(v) || (d[pairkey(nb, i3 + sh, i4 + sh)] = v)
        end
    end
    if spinful
        for i in 0:twol, j in 0:twol        # c_{j↓} c_{i↑}
            M = i + j
            v = Tuple{NTuple{2,UInt8},Float64}[]
            for k in max(0, M - twol):min(twol, M)
                l2 = M - k
                a = 0.0
                for L in 0:twol
                    a += V[L+1] * cg[k+1, l2+1, L+1] * cg[i+1, j+1, L+1]
                end
                abs(a) > tol && push!(v, ((UInt8(k), UInt8(l2 + norb)), a))
            end
            isempty(v) || (d[pairkey(nb, i, j + norb)] = v)
        end
    end
    _table(nb, 2, d)
end

"""
    triple_table(twol, V3)

Hook for three-body terms (spin-polarised). `V3` is a Dict{Int,Float64} 2L ⇒ V3_L (keyed by TWICE
the three-particle total angular momentum, which is half-integer when l is): the operator
Σ_L V3_L P_L, P_L the projector onto three-particle states of total angular momentum L in the
shell 2l (all multiplicities; P_L built by diagonalising L² in each three-particle M sector).
"""
function triple_table(twol::Int, V3::Dict{Int,Float64}; tol = 1e-13)
    norb = twol + 1
    nb = norb
    d = Dict{Int,Vector{Tuple{NTuple{3,UInt8},Float64}}}()
    l = twol / 2
    # triples grouped by index sum
    trip = Dict{Int,Vector{NTuple{3,Int}}}()
    for a in 0:twol, b in a+1:twol, c in b+1:twol
        push!(get!(trip, a + b + c, NTuple{3,Int}[]), (a, b, c))
    end
    for (S, T) in trip
        n = length(T)
        M = S - 3l
        # L² = L₋L₊ + Lz² + Lz in the 3-particle basis (spinless) — build L₊ into sector S+1
        Tp = get(trip, S + 1, NTuple{3,Int}[])
        idxp = Dict(t => k for (k, t) in enumerate(Tp))
        Lp = zeros(length(Tp), n)
        for (k, t) in enumerate(T)
            for (pos, i) in enumerate(t)
                i == twol && continue
                (i + 1) in t && continue
                m = i - l
                nt = collect(t)
                nt[pos] = i + 1
                # ordering is preserved (i+1 not occupied, i+1 < next element or equal impossible)
                ntup = (nt[1], nt[2], nt[3])
                Lp[idxp[ntup], k] += sqrt(l * (l + 1) - m * (m + 1))
            end
        end
        L2 = Lp' * Lp + (M^2 + M) * I
        F = eigen(Symmetric(L2))
        A = zeros(n, n)
        for (ev, vec) in zip(F.values, eachcol(F.vectors))
            Lval = (-1 + sqrt(1 + 4max(ev, 0.0))) / 2
            twoL = round(Int, 2Lval)
            abs(2Lval - twoL) < 1e-7 || error("L² eigenvalue $ev is not L(L+1) in triple table")
            v3 = get(V3, twoL, 0.0)
            v3 == 0 && continue
            A .+= v3 .* (vec * vec')
        end
        for (k2, t2) in enumerate(T)
            v = Tuple{NTuple{3,UInt8},Float64}[]
            for (k1, t1) in enumerate(T)
                abs(A[k1, k2]) > tol && push!(v, ((UInt8(t1[1]), UInt8(t1[2]), UInt8(t1[3])), A[k1, k2]))
            end
            isempty(v) || (d[triplekey(nb, t2...)] = v)
        end
    end
    _table(nb, 3, d)
end

# ---------------------------------------------------------------- Hamiltonian

"""
    SphereHamiltonian(sec, t2; t3=nothing, constant=0.0)

Many-body Hamiltonian on sector `sec`. `constant` is added to every diagonal element (background
energy, Zeeman energy of the sector). Applied matrix-free (`mul!`) or as a sparse matrix (`sparse_matrix`).
"""
struct SphereHamiltonian{S<:AbstractSector}
    sec::S
    t2::TermTable{2}
    t3::Union{Nothing,TermTable{3}}
    constant::Float64
end
SphereHamiltonian(sec, t2; t3 = nothing, constant = 0.0) = SphereHamiltonian(sec, t2, t3, Float64(constant))

Base.size(H::SphereHamiltonian) = (length(H.sec), length(H.sec))
Base.size(H::SphereHamiltonian, i) = length(H.sec)

@inline lowmask(b) = (UInt64(1) << b) - UInt64(1)

"Apply c†_{b1} c†_{b2} c_{b4} c_{b3} (b3, b4 occupied in s): returns (new state, sign) or (0, 0)."
@inline function hop2(s::UInt64, b1, b2, b3, b4)
    n = count_ones(s & lowmask(b3))
    s1 = s & ~(UInt64(1) << b3)
    n += count_ones(s1 & lowmask(b4))
    s2 = s1 & ~(UInt64(1) << b4)
    (s2 >> b2) & 1 == 1 && return (UInt64(0), 0)
    n += count_ones(s2 & lowmask(b2))
    s3 = s2 | (UInt64(1) << b2)
    (s3 >> b1) & 1 == 1 && return (UInt64(0), 0)
    n += count_ones(s3 & lowmask(b1))
    (s3 | (UInt64(1) << b1), iseven(n) ? 1 : -1)
end

"Apply c†_{b1} c†_{b2} c†_{b3} c_{b6} c_{b5} c_{b4}."
@inline function hop3(s::UInt64, b1, b2, b3, b4, b5, b6)
    n = 0
    for b in (b4, b5, b6)
        n += count_ones(s & lowmask(b))
        s &= ~(UInt64(1) << b)
    end
    for b in (b3, b2, b1)
        (s >> b) & 1 == 1 && return (UInt64(0), 0)
        n += count_ones(s & lowmask(b))
        s |= UInt64(1) << b
    end
    (s, iseven(n) ? 1 : -1)
end

"Row i of H applied to x: Σ_j H_ij x_j (H real symmetric, so this uses H|i⟩)."
@inline function _row(H::SphereHamiltonian, i::Int, x::AbstractVector, occ::Vector{Int})
    sec = H.sec
    s = @inbounds sec.states[i]
    nb = nbits(sec)
    no = 0
    t = s
    while t != 0
        no += 1
        @inbounds occ[no] = trailing_zeros(t)
        t &= t - 1
    end
    acc = H.constant * x[i]
    T = H.t2
    @inbounds for a in 1:no-1, b in a+1:no
        b3 = occ[a]
        b4 = occ[b]
        key = pairkey(nb, b3, b4)
        for q in T.start[key]:T.start[key+1]-1
            (b1, b2) = T.targets[q]
            if b1 == b3 && b2 == b4
                acc += T.amps[q] * x[i]
            else
                ns, sg = hop2(s, Int(b1), Int(b2), b3, b4)
                sg == 0 && continue
                acc += sg * T.amps[q] * x[index(sec, ns)]
            end
        end
    end
    if H.t3 !== nothing
        T3 = H.t3
        @inbounds for a in 1:no-2, b in a+1:no-1, c in b+1:no
            b4, b5, b6 = occ[a], occ[b], occ[c]
            key = triplekey(nb, b4, b5, b6)
            for q in T3.start[key]:T3.start[key+1]-1
                (b1, b2, b3) = T3.targets[q]
                ns, sg = hop3(s, Int(b1), Int(b2), Int(b3), b4, b5, b6)
                sg == 0 && continue
                acc += sg * T3.amps[q] * x[index(sec, ns)]
            end
        end
    end
    acc
end

function LinearAlgebra.mul!(y::AbstractVector, H::SphereHamiltonian, x::AbstractVector)
    n = length(H.sec)
    nt = Threads.nthreads()
    nchunk = min(n, 8 * nt)
    Threads.@threads :dynamic for c in 1:nchunk
        occ = zeros(Int, 64)
        lo = div((c - 1) * n, nchunk) + 1
        hi = div(c * n, nchunk)
        for i in lo:hi
            @inbounds y[i] = _row(H, i, x, occ)
        end
    end
    y
end
Base.:*(H::SphereHamiltonian, x::AbstractVector) = mul!(similar(x, Float64), H, x)
(H::SphereHamiltonian)(x) = H * x

"Explicit sparse matrix (small sectors only). Column i holds H|i⟩ (H is real symmetric)."
function sparse_matrix(H::SphereHamiltonian)
    n = length(H.sec)
    nchunk = max(1, min(n, 8 * Threads.nthreads()))
    chunks = [(div((c - 1) * n, nchunk) + 1):div(c * n, nchunk) for c in 1:nchunk]
    rows_c = Vector{Vector{Int}}(undef, nchunk)
    vals_c = Vector{Vector{Float64}}(undef, nchunk)
    cnt_c = Vector{Vector{Int}}(undef, nchunk)
    Threads.@threads :dynamic for c in 1:nchunk
        R = Int[]; Vv = Float64[]; C = Int[]
        bufj = Int[]; bufv = Float64[]
        sec = H.sec
        nb = nbits(sec)
        occ = zeros(Int, 64)
        for i in chunks[c]
            empty!(bufj); empty!(bufv)
            s = sec.states[i]
            no = 0; t = s
            while t != 0
                no += 1; occ[no] = trailing_zeros(t); t &= t - 1
            end
            push!(bufj, i); push!(bufv, H.constant)
            T = H.t2
            for a in 1:no-1, b in a+1:no
                b3, b4 = occ[a], occ[b]
                key = pairkey(nb, b3, b4)
                for q in T.start[key]:T.start[key+1]-1
                    (b1, b2) = T.targets[q]
                    ns, sg = hop2(s, Int(b1), Int(b2), b3, b4)
                    sg == 0 && continue
                    push!(bufj, index(sec, ns)); push!(bufv, sg * T.amps[q])
                end
            end
            if H.t3 !== nothing
                T3 = H.t3
                for a in 1:no-2, b in a+1:no-1, cc in b+1:no
                    b4, b5, b6 = occ[a], occ[b], occ[cc]
                    key = triplekey(nb, b4, b5, b6)
                    for q in T3.start[key]:T3.start[key+1]-1
                        (b1, b2, b3) = T3.targets[q]
                        ns, sg = hop3(s, Int(b1), Int(b2), Int(b3), b4, b5, b6)
                        sg == 0 && continue
                        push!(bufj, index(sec, ns)); push!(bufv, sg * T3.amps[q])
                    end
                end
            end
            perm = sortperm(bufj)
            k0 = length(R)
            last = 0
            for k in perm
                j = bufj[k]
                if j == last
                    Vv[end] += bufv[k]
                else
                    push!(R, j); push!(Vv, bufv[k]); last = j
                end
            end
            push!(C, length(R) - k0)
        end
        rows_c[c] = R; vals_c[c] = Vv; cnt_c[c] = C
    end
    colptr = Vector{Int}(undef, n + 1)
    colptr[1] = 1
    k = 1
    for c in 1:nchunk, m in cnt_c[c]
        colptr[k+1] = colptr[k] + m
        k += 1
    end
    SparseMatrixCSC(n, n, colptr, reduce(vcat, rows_c), reduce(vcat, vals_c))
end
