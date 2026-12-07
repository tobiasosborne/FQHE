# Fock bases as bit strings (UInt64). Orbital index i = 0..2l ↔ m = i − l. Bit i set ⇔ orbital i
# occupied. Spinful: bit i (spin ↑) and bit norb + i (spin ↓).
#
# A sector fixes N (and N↑, N↓ when spinful) and 2L_z. Since Σ m = Σ i − N l,
#   2L_z = 2 Σ i − N·2l,  i.e. Σ i = (2L_z + N·2l)/2.

abstract type AbstractSector end

# ---------------------------------------------------------------- spin-polarised: Lin tables

"""
    SpinlessSector(norb, N, twoLz)

All N-fermion states in `norb` orbitals with 2L_z = twoLz. Index lookup in O(1) by Lin's
two-table method: the state is split into high and low halves; index = offset[hi] + idxlo[lo].
"""
struct SpinlessSector <: AbstractSector
    norb::Int
    N::Int
    twoLz::Int
    isum::Int            # Σ i
    h::Int               # number of low bits
    states::Vector{UInt64}
    offset::Vector{Int}  # by hi value (0-based hi → index hi+1); -1 if invalid
    idxlo::Vector{Int32} # by lo value: rank among lo configs with same popcount and same Σ i
end

Base.length(s::AbstractSector) = length(s.states)
twol(s::AbstractSector) = s.norb - 1

"Number of subsets of {0..k−1} of each size n ≤ nmax and sum s: table C[k+1, n+1, s+1]."
function subset_counts(kmax::Int, nmax::Int, smax::Int)
    C = zeros(Int, kmax + 1, nmax + 1, smax + 1)
    C[1, 1, 1] = 1
    for k in 1:kmax
        C[k+1, :, :] .= C[k, :, :]
        x = k - 1
        for n in 1:nmax, s in x:smax
            C[k+1, n+1, s+1] += C[k, n, s-x+1]
        end
    end
    C
end

"Index sum Σ i for N particles in a shell of 2l with total 2L_z (errors if inconsistent)."
function index_sum(twol::Int, N::Int, twoLz::Int)
    t = twoLz + N * twol
    iseven(t) || throw(ArgumentError("2L_z = $twoLz has the wrong parity for N = $N, 2l = $twol"))
    t ÷ 2
end

function SpinlessSector(norb::Int, N::Int, twoLz::Int)
    norb ≤ 62 || throw(ArgumentError("norb ≤ 62"))
    isum = index_sum(norb - 1, N, twoLz)
    h = norb ÷ 2
    nh = norb - h
    # lo configurations grouped by (popcount, Σ i)
    smax_lo = h * (h - 1) ÷ 2
    idxlo = zeros(Int32, 1 << h)
    cnt = zeros(Int, h + 1, smax_lo + 1)
    for lo in 0:(1<<h)-1
        n = count_ones(lo)
        n > N && continue
        s = _bitsum(UInt64(lo), 0)
        idxlo[lo+1] = cnt[n+1, s+1]
        cnt[n+1, s+1] += 1
    end
    offset = fill(-1, 1 << nh)
    total = 0
    for hi in 0:(1<<nh)-1
        nhi = count_ones(hi)
        nhi > N && continue
        nl = N - nhi
        nl > h && continue
        sl = isum - _bitsum(UInt64(hi), h)
        (0 ≤ sl ≤ smax_lo) || continue
        c = cnt[nl+1, sl+1]
        c == 0 && continue
        offset[hi+1] = total
        total += c
    end
    lolists = [UInt64[] for _ in 1:(h+1), _ in 1:(smax_lo+1)]
    for lo in 0:(1<<h)-1          # ascending lo ⇒ list order equals idxlo order
        n = count_ones(lo)
        n > N && continue
        push!(lolists[n+1, _bitsum(UInt64(lo), 0)+1], UInt64(lo))
    end
    states = Vector{UInt64}(undef, total)
    for hi in 0:(1<<nh)-1
        off = offset[hi+1]
        off < 0 && continue
        nl = N - count_ones(hi)
        sl = isum - _bitsum(UInt64(hi), h)
        hb = UInt64(hi) << h
        for (k, lo) in enumerate(lolists[nl+1, sl+1])
            states[off+k] = hb | lo
        end
    end
    SpinlessSector(norb, N, twoLz, isum, h, states, offset, idxlo)
end

"Σ (i + shift) over set bits i of x."
@inline function _bitsum(x::UInt64, shift::Int)
    s = 0
    while x != 0
        s += trailing_zeros(x) + shift
        x &= x - 1
    end
    s
end

"1-based index of state `st` in the sector (assumes st belongs to it)."
@inline function index(sec::SpinlessSector, st::UInt64)
    hi = st >> sec.h
    lo = st & ((UInt64(1) << sec.h) - 1)
    @inbounds sec.offset[hi+1] + sec.idxlo[lo+1] + 1
end

# ---------------------------------------------------------------- spinful: sorted list

"""
    SpinfulSector(norb, Nup, Ndn, twoLz)

States with N↑ particles in bits 0..norb−1 and N↓ in bits norb..2norb−1, total 2L_z. Index by
binary search in the sorted state list (meant for small systems).
"""
struct SpinfulSector <: AbstractSector
    norb::Int
    Nup::Int
    Ndn::Int
    twoLz::Int
    states::Vector{UInt64}
end

function SpinfulSector(norb::Int, Nup::Int, Ndn::Int, twoLz::Int)
    2norb ≤ 64 || throw(ArgumentError("2 norb ≤ 64"))
    N = Nup + Ndn
    isum = index_sum(norb - 1, N, twoLz)
    ups = _combos(norb, Nup)
    dns = _combos(norb, Ndn)
    states = UInt64[]
    bydn = Dict{Int,Vector{UInt64}}()
    for d in dns
        push!(get!(bydn, _bitsum(d, 0), UInt64[]), d)
    end
    for u in ups
        su = _bitsum(u, 0)
        for d in get(bydn, isum - su, UInt64[])
            push!(states, u | (d << norb))
        end
    end
    sort!(states)
    SpinfulSector(norb, Nup, Ndn, twoLz, states)
end

function _combos(norb::Int, n::Int)
    out = UInt64[]
    function rec(start, left, acc)
        if left == 0
            push!(out, acc)
            return
        end
        for i in start:norb-left
            rec(i + 1, left - 1, acc | (UInt64(1) << i))
        end
    end
    rec(0, n, UInt64(0))
    out
end

@inline function index(sec::SpinfulSector, st::UInt64)
    i = searchsortedfirst(sec.states, st)
    @inbounds (i ≤ length(sec.states) && sec.states[i] == st) ? i : 0
end

Base.getproperty(s::SpinfulSector, f::Symbol) = f === :N ? getfield(s, :Nup) + getfield(s, :Ndn) : getfield(s, f)
nbits(s::SpinlessSector) = s.norb
nbits(s::SpinfulSector) = 2s.norb
