# ed.jl — independent dense/sparse exact Hamiltonian on a finite open orbital chain (node cl-dmrg)
#
# Built directly from the unsymmetrised second-quantised form (no antisymmetrisation, no
# Jordan–Wigner): orbitals k = 0..N−1, Fock state = bitmask (bit k = n_k), fermion sign of c_k is
# (−1)^{#occupied orbitals with index < k}.
#   H = ½ Σ_{k,k'} Σ_t V(t, k−k'−t) c†_{k−t} c†_{k'+t} c_{k'} c_k        (t ≠ 0 for Coulomb)
#     + ½ Σ_{k≠k'} W(k−k') δn_k δn_k'                                     (Coulomb only)

using SparseArrays

@inline function _apply_c(state::Int, k::Int)
    (state >> k) & 1 == 1 || return (0, 0)
    sgn = isodd(count_ones(state & ((1 << k) - 1))) ? -1 : 1
    return (state & ~(1 << k), sgn)
end
@inline function _apply_cdag(state::Int, k::Int)
    (state >> k) & 1 == 0 || return (0, 0)
    sgn = isodd(count_ones(state & ((1 << k) - 1))) ? -1 : 1
    return (state | (1 << k), sgn)
end

"""
    ed_hamiltonian(I, N; ν=0.0, states=0:2^N-1)

Sparse matrix on the given Fock states (bitmasks). Returns (H, states).
"""
function ed_hamiltonian(I::CylInteraction, N::Int; ν=0.0, states=collect(0:(1<<N)-1))
    idx = Dict(s => i for (i, s) in enumerate(states))
    rows = Int[]; cols = Int[]; vals = Float64[]
    tmin = I.kind == :coulomb ? 1 : 0
    for (ci, st) in enumerate(states)
        occ = [k for k in 0:N-1 if (st >> k) & 1 == 1]
        # two-body hopping part
        for k in occ, kp in occ
            k == kp && continue
            s1, g1 = _apply_c(st, k)
            s2, g2 = _apply_c(s1, kp)
            for t in -(N - 1):(N - 1)
                abs(t) < tmin && continue
                a = k - t; b = kp + t
                (0 <= a < N && 0 <= b < N) || continue
                s3, g3 = _apply_cdag(s2, b)
                g3 == 0 && continue
                s4, g4 = _apply_cdag(s3, a)
                g4 == 0 && continue
                v = 0.5 * Vts(I, t, k - kp - t)
                haskey(idx, s4) || continue
                push!(rows, idx[s4]); push!(cols, ci); push!(vals, v * g1 * g2 * g3 * g4)
            end
        end
        if I.kind == :coulomb
            d = 0.0
            for k in 0:N-1, kp in 0:N-1
                k == kp && continue
                d += 0.5 * Wdir(I, k - kp) * (((st >> k) & 1) - ν) * (((st >> kp) & 1) - ν)
            end
            push!(rows, ci); push!(cols, ci); push!(vals, d)
        end
    end
    n = length(states)
    return sparse(rows, cols, vals, n, n), states
end

"Fock states with Ne particles and total momentum Σ k n_k = K (K = nothing: all)."
function fock_states(N::Int, Ne::Int; K=nothing)
    out = Int[]
    for st in 0:(1<<N)-1
        count_ones(st) == Ne || continue
        if K !== nothing
            sum(k for k in 0:N-1 if (st >> k) & 1 == 1; init=0) == K || continue
        end
        push!(out, st)
    end
    return out
end

"""
    hamspec_finite(I, ν, N)

All coefficients needed on an open chain of N orbitals, without truncation (for exact tests).
"""
function hamspec_finite(I::CylInteraction, ν, N::Int)
    C = [[Cg(I, g, d) for d in 1:(N-1-2g)] for g in 1:((N-2)÷2)]
    C = [c for c in C if !isempty(c)]
    Dn = [I.kind == :coulomb ? -Vts(I, d, 0) : Vts(I, 0, d) - Vts(I, d, 0) for d in 1:N-1]
    Ddn = I.kind == :coulomb ? [Wdir(I, d) for d in 1:N-1] : Float64[]
    return HamSpec(C, Dn, Ddn, Float64(ν), 0.0)
end
