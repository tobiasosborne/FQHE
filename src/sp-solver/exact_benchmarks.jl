# Independent exact multi-Landau-level benchmarks on the Haldane sphere:
#   1. Exact two-body multi-LL energies (arbitrary n_max, arbitrary L, spin, kappa, V_eff)
#      plus exact infinite-LL 1/n_max convergence check.
#   2. Exact few-electron multi-LL sphere ED (N = 2..6, total LL excitation cutoff dN_LL <= dmax)
#      using Wigner 3j symbols (WignerSymbols.jl) for monopole-harmonic Gaunt integrals.
#   3. Exact 2nd-order Rayleigh-Schrodinger LL-mixing coefficient c_2 (where E(kappa) = E_0 - c_2 * kappa + ...).
#   4. Exact Haldane V_m pseudopotential Hamiltonian in the LLL (for Laughlin exact zero-mode test).
#
# Reference:
#   - Haldane, PRL 51, 605 (1983)
#   - Wu & Yang, Nucl. Phys. B 107, 365 (1976); Jain (1997) review.tex
#   - Sphere kinetic energy of LL n (l = Q + n) in units of E_C:
#       E_kin(n) = (1 / kappa) * [l(l+1) - Q^2] / (2 Q) = (1 / kappa) * [n + 1/2 + n(n+1)/(2Q)]
#     (Gattu 2025, arXiv:2512.00527, Eq. (3)).
#     In the reported interaction+LLM energy we subtract the LLL zero-point energy N / (2 kappa).

using LinearAlgebra
using SparseArrays
using KrylovKit
using WignerSymbols

"""
    monopole_gaunt(Q2, l1_2, m1_2, k, q, l3_2, m3_2)

Exact integral sqrt(4 pi / (2k+1)) * int dOmega Y*_{Q,l1,m1}(Omega) Y_{k,q}(Omega) Y_{Q,l3,m3}(Omega),
where doubled integer arguments are Q2 = 2Q, l1_2 = 2 l1, m1_2 = 2 m1, l3_2 = 2 l3, m3_2 = 2 m3,
and k, q are integers.

Formula (Wu & Yang 1976):
  (-1)^{Q + m1} * sqrt((2 l1 + 1)(2 l3 + 1)) * wigner3j(l1, k, l3, -m1, q, m3) * wigner3j(l1, k, l3, -Q, 0, Q).
Verified against direct 2D quadrature on S^2 in test/sp-solver/runtests.jl.
"""
function monopole_gaunt(Q2::Int, l1_2::Int, m1_2::Int, k::Int, q::Int, l3_2::Int, m3_2::Int)::Float64
    (-m1_2 + 2 * q + m3_2 == 0) || return 0.0
    (abs(l1_2 - l3_2) <= 2 * k <= l1_2 + l3_2) || return 0.0
    l1 = l1_2 // 2
    m1 = m1_2 // 2
    l3 = l3_2 // 2
    m3 = m3_2 // 2
    Q = Q2 // 2
    w1 = Float64(wigner3j(l1, k, l3, -m1, q, m3))
    w1 == 0.0 && return 0.0
    w2 = Float64(wigner3j(l1, k, l3, -Q, 0, Q))
    w2 == 0.0 && return 0.0
    # Q - m1 is always an integer; matches (-1)^{l1-m1} * (-1)^{l1-Q} = (-1)^{2 l1 - Q - m1} = (-1)^{Q - m1}
    # for both integer and half-integer Q (since 2 l1 = 2 Q mod 2).
    sgn = iseven(div(Q2 - m1_2, 2)) ? 1.0 : -1.0
    return sgn * sqrt(Float64((l1_2 + 1) * (l3_2 + 1))) * w1 * w2
end

"""
    sphere_pseudopotential_lll(V, Q2, m)

Exact Haldane pseudopotential V_m on the sphere in the LLL (l = Q = Q2/2),
relative angular momentum m = 2l - L (m = 0, 1, ..., 2Q).
"""
function sphere_pseudopotential_lll(v::AbstractInteraction, Q2::Int, m::Int)::Float64
    R = sqrt(Q2 / 2.0)
    vk = multipole_coefficients(v, R, Q2)
    return _pair_me_coupled(Q2, Q2, Q2, Q2, Q2, Q2 - m, vk)
end

function _pair_me_coupled(Q2::Int, l1_2::Int, l2_2::Int, l3_2::Int, l4_2::Int, L::Int, vk::Vector{Float64})::Float64
    # Coupled two-body matrix element <(l1 l2) L | V | (l3 l4) L> via Wigner 6j:
    # V = sum_k v_k P_k(r1.r2) = sum_k v_k (4pi/(2k+1)) sum_q (-1)^q Y_{kq}(1) Y_{k,-q}(2).
    # Note reduced matrix element <l1 || C^(k) || l3> = (-1)^{l1 + Q} sqrt((2l1+1)(2l3+1)) (l1 k l3; -Q 0 Q)
    # Wait: check sign from Wigner-Eckart:
    #   <l1 m1 | C^(k)_q | l3 m3> = (-1)^{l1 - m1} (l1 k l3; -m1 q m3) <l1 || C^(k) || l3>.
    # Comparing with monopole_gaunt: (-1)^{Q + m1} = (-1)^{l1 - m1} * (-1)^{Q - l1 + 2 m1}.
    # Since 2 l1 = 2 m1 (mod 2), (-1)^{Q - l1 + 2 m1} = (-1)^{l1 + Q}.
    # By Edmonds (7.1.6):
    #   <(l1 l2) L | C^(k)(1) . C^(k)(2) | (l3 l4) L>
    #     = (-1)^{l2 + l3 + L} {l1 l2 L; l4 l3 k} <l1 || C^(k) || l3> <l2 || C^(k) || l4>.
    # Check: l2 + l3 + L is integer since l1+l2-L in Z and l1-l3 in Z.
    Q = Q2 // 2
    l1 = l1_2 // 2; l2 = l2_2 // 2; l3 = l3_2 // 2; l4 = l4_2 // 2
    kmin = max(div(abs(l1_2 - l3_2), 2), div(abs(l2_2 - l4_2), 2))
    kmax = min(div(l1_2 + l3_2, 2), div(l2_2 + l4_2, 2), length(vk) - 1)
    kmin > kmax && return 0.0
    pref_sq = sqrt(Float64((l1_2 + 1) * (l2_2 + 1) * (l3_2 + 1) * (l4_2 + 1)))
    # Sign: (-1)^{l2 + l3 + L + l1 + Q + l2 + Q} = (-1)^{l1 + l3 + 2 l2 + 2 Q + L}
    # Since 2 l2 = 2 Q (mod 2), 2 l2 + 2 Q is even!
    # So total sign exponent = l1 + l3 + L = (l1_2 + l3_2)/2 + L (an integer!).
    sgn = iseven(div(l1_2 + l3_2, 2) + L) ? 1.0 : -1.0
    acc = 0.0
    for k in kmin:kmax
        v = vk[k + 1]
        v == 0.0 && continue
        w1 = Float64(wigner3j(l1, k, l3, -Q, 0, Q))
        w1 == 0.0 && continue
        w2 = Float64(wigner3j(l2, k, l4, -Q, 0, Q))
        w2 == 0.0 && continue
        s6 = Float64(wigner6j(l1, l2, L, l4, l3, k))
        acc += v * w1 * w2 * s6
    end
    return sgn * pref_sq * acc
end

"""
    exact_two_body_sphere(V, Q2, m_rel, kappa; nmax=20, spin_symmetric=false, bg_mode=:none)

Exact multi-LL ground-state energy of 2 electrons on the Haldane sphere at flux 2Q = Q2,
total angular momentum L = Q2 - m_rel, relative angular momentum m_rel in {0, 1, ..., Q2},
keeping all single-particle Landau levels n1, n2 in 0:nmax (exact exchange symmetry:
spatial antisymmetric if odd m_rel, i.e., spin-polarized `spin_symmetric=true` [triplet],
spatial symmetric if even m_rel, i.e., spin-singlet `spin_symmetric=false` — override via `spatial_parity`).

Returns energy minus the LLL zero-point energy 2/(2 kappa) = 1/kappa, in units of E_C.
Note: For N=2 in fixed L, the exact wavefunction phase is identical to the LLL phase m_rel * phi
(no radial nodes in the ground state), so Fixed-Phase DMC with the LLL phase is EXACT at ALL kappa!
"""
function exact_two_body_sphere(
    v::AbstractInteraction, Q2::Int, m_rel::Int, kappa::Float64;
    nmax::Int=20, spatial_parity::Int=(isodd(m_rel) ? -1 : 1),
    bg_mode::Symbol=:none, nev::Int=1
)
    L = Q2 - m_rel
    L >= 0 || throw(ArgumentError("L = Q2 - m_rel must be >= 0"))
    R = sqrt(Q2 / 2.0)
    kmax = Q2 + 2 * nmax
    vk = multipole_coefficients(v, R, kmax)

    # Basis of normalized symmetrized/antisymmetrized pair states |(n1, n2); L> with n1 <= n2
    # Exchange of |(l1 l2) L> gives (-1)^{l1 + l2 - L} |(l2 l1) L>.
    pairs = Tuple{Int,Int}[]
    for n1 in 0:nmax, n2 in n1:nmax
        l1_2 = Q2 + 2 * n1
        l2_2 = Q2 + 2 * n2
        (abs(l1_2 - l2_2) <= 2 * L <= l1_2 + l2_2) || continue
        if n1 == n2
            ex_sgn = iseven(div(l1_2 + l2_2, 2) - L) ? 1 : -1
            ex_sgn == spatial_parity || continue
        end
        push!(pairs, (n1, n2))
    end
    nb = length(pairs)
    H = zeros(Float64, nb, nb)
    for i in 1:nb
        n1, n2 = pairs[i]
        l1_2 = Q2 + 2 * n1; l2_2 = Q2 + 2 * n2
        if kappa > 0.0
            # Excess kinetic energy above LLL: [n + n(n+1)/(2Q)] / kappa
            ek1 = (n1 + n1 * (n1 + 1) / Float64(Q2)) / kappa
            ek2 = (n2 + n2 * (n2 + 1) / Float64(Q2)) / kappa
            H[i, i] += ek1 + ek2
        end
        for j in i:nb
            n3, n4 = pairs[j]
            l3_2 = Q2 + 2 * n3; l4_2 = Q2 + 2 * n4
            dir = _pair_me_coupled(Q2, l1_2, l2_2, l3_2, l4_2, L, vk)
            if n1 == n2 && n3 == n4
                val = dir
            elseif n1 == n2
                # |34>_s = (|34> + p * (-1)^{l3+l4-L} |43>) / sqrt(2)
                # <11|V|43> = (-1)^{l1+l1-L + l3+l4-L} <11|V|34> = p * (-1)^{l3+l4-L} <11|V|34>
                val = sqrt(2.0) * dir
            elseif n3 == n4
                val = sqrt(2.0) * dir
            else
                ex = _pair_me_coupled(Q2, l1_2, l2_2, l4_2, l3_2, L, vk)
                ex_sgn = iseven(div(l3_2 + l4_2, 2) - L) ? 1.0 : -1.0
                val = dir + spatial_parity * ex_sgn * ex
            end
            H[i, j] += val
            H[j, i] = H[i, j]
        end
    end
    # Handle kappa == 0 (LLL only)
    if kappa == 0.0
        idx = findfirst(p -> p == (0, 0), pairs)
        val0 = H[idx, idx]
        bg = bg_mode === :none ? 0.0 : sphere_background_energy(v, 2, Q2; mode=bg_mode)
        return (energies=[val0 + bg], basis_dim=1, L=L)
    end
    evals = eigvals(Symmetric(H))
    bg = bg_mode === :none ? 0.0 : sphere_background_energy(v, 2, Q2; mode=bg_mode)
    return (energies=evals[1:min(nev, nb)] .+ bg, basis_dim=nb, L=L)
end

struct SphereOrbital
    n::Int   # LL index >= 0
    l2::Int  # 2 l = Q2 + 2 n
    m2::Int  # 2 m in -l2:2:l2
end

"""
    exact_multi_ll_ed(V, N, Q2, kappa; dN_max=0, n_orb_max=dN_max, Mz2=0,
                      nev=1, bg_mode=:matched_subband, pseudopotentials_lll=nothing)

Exact diagonalization of N spin-polarized electrons on the Haldane sphere (flux 2Q = Q2)
in the multi-Landau-level Fock space truncated by total LL excitation number
  sum_{i=1}^N n_i <= dN_max,   each n_i <= n_orb_max,
at fixed total 2*L_z = Mz2. Uses UInt128 bitmasks (supports up to 128 orbitals!).

If `pseudopotentials_lll` (vector of V_m for m = 0..Q2) is supplied with `dN_max=0`, uses those
exact LLL pseudopotentials (e.g., Haldane V_1 = 1, all others 0 for Laughlin zero-mode check).

Also computes the exact 2nd-order Rayleigh-Schrodinger perturbation shift coefficient `c2`
when `compute_pt2=true` (so E(kappa) = E_LLL - c2 * kappa + O(kappa^2) within the truncation).
Returns energies with LLL zero-point energy N/(2 kappa) subtracted, plus `bg`.
"""
function exact_multi_ll_ed(
    v::AbstractInteraction, N::Int, Q2::Int, kappa::Float64;
    dN_max::Int=0, n_orb_max::Int=dN_max, Mz2::Int=0,
    nev::Int=1, bg_mode::Symbol=:matched_subband,
    pseudopotentials_lll::Union{Nothing,Vector{Float64}}=nothing,
    compute_pt2::Bool=false
)
    R = sqrt(Q2 / 2.0)
    orbs = SphereOrbital[]
    for n in 0:n_orb_max
        l2 = Q2 + 2 * n
        for m2 in -l2:2:l2
            push!(orbs, SphereOrbital(n, l2, m2))
        end
    end
    norb = length(orbs)
    norb <= 128 || throw(ArgumentError("norb=$norb exceeds UInt128 bitmask limit"))

    # Enumerate N-electron determinants with sum n_i <= dN_max and sum m2_i == Mz2
    dets = UInt128[]
    det_dn = Int[]
    # Precompute min/max remaining m2 bounds for pruning
    function dfs(idx::Int, count::Int, dn_used::Int, m2_sum::Int, mask::UInt128)
        rem = N - count
        if rem == 0
            if m2_sum == Mz2
                push!(dets, mask)
                push!(det_dn, dn_used)
            end
            return
        end
        if idx + rem - 1 > norb
            return
        end
        # Quick bound on dn_used (orbs are sorted in non-decreasing n)
        if dn_used + rem * orbs[idx].n > dN_max
            return
        end
        # Quick bound on m2 using max possible l2 given remaining dn budget
        max_l2_avail = Q2 + 2 * min(n_orb_max, dN_max - dn_used)
        if abs(Mz2 - m2_sum) > rem * max_l2_avail
            return
        end
        # Pick idx
        o = orbs[idx]
        if dn_used + o.n <= dN_max
            dfs(idx + 1, count + 1, dn_used + o.n, m2_sum + o.m2, mask | (UInt128(1) << (idx - 1)))
        end
        # Skip idx
        dfs(idx + 1, count, dn_used, m2_sum, mask)
    end
    dfs(1, 0, 0, 0, UInt128(0))
    dim = length(dets)
    dim > 0 || throw(ArgumentError("Empty Hilbert space for N=$N, Q2=$Q2, Mz2=$Mz2, dN_max=$dN_max"))
    det_map = Dict{UInt128,Int}()
    sizehint!(det_map, dim)
    for (i, d) in enumerate(dets)
        det_map[d] = i
    end

    # Precompute antisymmetrized two-body matrix elements <a b | V | c d>_A (a < b, c < d)
    # grouped by (c, d) with a + b m2 == c + d m2.
    pair_targets = Dict{Tuple{Int,Int}, Vector{Tuple{Int,Int,Float64}}}()
    if pseudopotentials_lll !== nothing
        dN_max == 0 || throw(ArgumentError("pseudopotentials_lll requires dN_max=0"))
        Q = Q2 // 2
        for c in 1:norb, d in (c + 1):norb
            m_tot = orbs[c].m2 + orbs[d].m2
            lst = Tuple{Int,Int,Float64}[]
            for a in 1:norb, b in (a + 1):norb
                orbs[a].m2 + orbs[b].m2 == m_tot || continue
                val = 0.0
                for m in 0:Q2
                    vm = pseudopotentials_lll[m + 1]
                    vm == 0.0 && continue
                    L = Q2 - m
                    abs(m_tot) <= 2 * L || continue
                    # Antisymmetric pair has odd m only!
                    isodd(m) || continue
                    M = m_tot // 2
                    cg1 = Float64(clebschgordan(Q, orbs[a].m2 // 2, Q, orbs[b].m2 // 2, L, M))
                    cg1 == 0.0 && continue
                    cg2 = Float64(clebschgordan(Q, orbs[c].m2 // 2, Q, orbs[d].m2 // 2, L, M))
                    # Note: for odd m, |a b>_A = (|a b> - |b a>)/sqrt(2), <L M | a b>_A = sqrt(2) * CG(a,b;L,M)
                    val += 2.0 * vm * cg1 * cg2
                end
                if abs(val) > 1e-14
                    push!(lst, (a, b, val))
                end
            end
            !isempty(lst) && (pair_targets[(c, d)] = lst)
        end
    else
        kmax = Q2 + 2 * n_orb_max
        vk = multipole_coefficients(v, R, kmax)
        # Precompute gaunt table for (a, c, k) where q = (m1 - m3)/2
        gaunt_cache = Dict{Tuple{Int,Int,Int}, Float64}()
        for a in 1:norb, c in 1:norb
            oa = orbs[a]; oc = orbs[c]
            q2 = oa.m2 - oc.m2
            q = div(q2, 2)
            klo = max(abs(q), div(abs(oa.l2 - oc.l2), 2))
            khi = min(div(oa.l2 + oc.l2, 2), kmax)
            for k in klo:khi
                g = monopole_gaunt(Q2, oa.l2, oa.m2, k, q, oc.l2, oc.m2)
                if abs(g) > 1e-15
                    gaunt_cache[(a, c, k)] = g
                end
            end
        end
        function raw_v(a::Int, b::Int, c::Int, d::Int)::Float64
            oa = orbs[a]; ob = orbs[b]; oc = orbs[c]; od = orbs[d]
            q = div(oa.m2 - oc.m2, 2)
            (ob.m2 - od.m2 == -2 * q) || return 0.0
            klo = max(abs(q), div(abs(oa.l2 - oc.l2), 2), div(abs(ob.l2 - od.l2), 2))
            khi = min(div(oa.l2 + oc.l2, 2), div(ob.l2 + od.l2, 2), kmax)
            sgn_q = iseven(q) ? 1.0 : -1.0
            acc = 0.0
            for k in klo:khi
                g1 = get(gaunt_cache, (a, c, k), 0.0)
                g1 == 0.0 && continue
                g2 = get(gaunt_cache, (b, d, k), 0.0)
                g2 == 0.0 && continue
                acc += vk[k + 1] * g1 * g2
            end
            return sgn_q * acc
        end
        # Build all (c, d) -> (a, b, <ab|V|cd> - <ab|V|dc>)
        for c in 1:norb, d in (c + 1):norb
            orbs[c].n + orbs[d].n <= dN_max || continue
            m_tot = orbs[c].m2 + orbs[d].m2
            lst = Tuple{Int,Int,Float64}[]
            for a in 1:norb, b in (a + 1):norb
                orbs[a].n + orbs[b].n <= dN_max || continue
                orbs[a].m2 + orbs[b].m2 == m_tot || continue
                val = raw_v(a, b, c, d) - raw_v(a, b, d, c)
                if abs(val) > 1e-14
                    push!(lst, (a, b, val))
                end
            end
            !isempty(lst) && (pair_targets[(c, d)] = lst)
        end
    end

    # Precompute single-particle excess kinetic energy in units of hbar omega_c (divide by kappa later)
    ekin_orb = [o.n + o.n * (o.n + 1) / Float64(Q2) for o in orbs]

    # Assemble sparse Hamiltonian H = K + V (symmetric)
    rows = Int[]; cols = Int[]; vals = Float64[]
    occ = Vector{Int}(undef, N)

    @inline function fermion_parity_between(mask::UInt128, i::Int, j::Int)
        # Count set bits strictly below index p (1-based)
        lo, hi = i < j ? (i, j) : (j, i)
        between = mask & (((UInt128(1) << (hi - 1)) - UInt128(1)) ⊻ ((UInt128(1) << lo) - UInt128(1)))
        return iseven(count_ones(between)) ? 1.0 : -1.0
    end

    @inline function remove_pair_sign(mask::UInt128, c::Int, d::Int)
        # c < d both in mask; apply c_c c_d |mask> (wait: <ab|c_a^dag c_b^dag c_d c_c|cd> = +1!)
        # Removing c first gives (-1)^{popcount below c}, then removing d gives (-1)^{popcount below d in remaining}
        # Note c < d so total sign is (-1)^{popcount strictly between c and d}
        return fermion_parity_between(mask, c, d)
    end

    diag_k = Vector{Float64}(undef, dim)
    for col in 1:dim
        dmask = dets[col]
        # Extract occupied orbitals in ascending order
        tmp = dmask
        ek = 0.0
        for p in 1:N
            tz = trailing_zeros(tmp)
            o_idx = tz + 1
            occ[p] = o_idx
            ek += ekin_orb[o_idx]
            tmp &= tmp - UInt128(1)
        end
        diag_k[col] = ek
        diag_v = 0.0
        for p in 1:N, q in (p + 1):N
            c = occ[p]; d = occ[q]
            lst = get(pair_targets, (c, d), nothing)
            lst === nothing && continue
            s_cd = remove_pair_sign(dmask, c, d)
            rem_mask = dmask ⊻ (UInt128(1) << (c - 1)) ⊻ (UInt128(1) << (d - 1))
            for (a, b, me) in lst
                if a == c && b == d
                    diag_v += me
                    continue
                end
                bit_ab = (UInt128(1) << (a - 1)) | (UInt128(1) << (b - 1))
                (rem_mask & bit_ab) == 0 || continue
                new_mask = rem_mask | bit_ab
                row = get(det_map, new_mask, 0)
                row == 0 && continue
                if row < col
                    s_ab = remove_pair_sign(new_mask, a, b)
                    push!(rows, row); push!(cols, col); push!(vals, s_cd * s_ab * me)
                    push!(rows, col); push!(cols, row); push!(vals, s_cd * s_ab * me)
                end
            end
        end
        push!(rows, col); push!(cols, col)
        push!(vals, diag_v + (kappa > 0.0 ? ek / kappa : 0.0))
    end

    H_v = sparse(rows, cols, vals, dim, dim)
    bg = (bg_mode === :none || pseudopotentials_lll !== nothing) ? 0.0 : sphere_background_energy(v, N, Q2; mode=bg_mode)

    if kappa == 0.0 && dN_max > 0
        # Project to LLL indices
        lll_idx = findall(==(0), det_dn)
        H_lll = H_v[lll_idx, lll_idx]
        if length(lll_idx) <= 400
            F = eigen(Symmetric(Matrix(H_lll)))
            ev = F.values[1:min(nev, length(lll_idx))]
            gs_lll = F.vectors[:, 1]
        else
            ev, vecs = eigsolve(H_lll, length(lll_idx), nev, :SR; ishermitian=true, tol=1e-12)
            gs_lll = vecs[1]
        end
        c2 = 0.0
        if compute_pt2
            # Exact Rayleigh-Schrodinger PT2: c2 = sum_{A not in LLL} |<A|V|psi0>|^2 / diag_k[A]
            psi_full = zeros(Float64, dim)
            psi_full[lll_idx] .= gs_lll
            v_psi = H_v * psi_full
            for i in 1:dim
                if det_dn[i] > 0
                    c2 += (v_psi[i]^2) / diag_k[i]
                end
            end
        end
        return (energies=ev .+ bg, dim=length(lll_idx), full_dim=dim, c2=c2, H=H_v, diag_k=diag_k, det_dn=det_dn, bg=bg)
    end

    # Also allow computing PT2 around kappa=0 when kappa > 0
    c2 = NaN
    if compute_pt2 && dN_max > 0
        lll_idx = findall(==(0), det_dn)
        H_lll = H_v[lll_idx, lll_idx]
        gs_lll = if length(lll_idx) <= 400
            eigen(Symmetric(Matrix(H_lll))).vectors[:, 1]
        else
            eigsolve(H_lll, length(lll_idx), 1, :SR; ishermitian=true, tol=1e-12)[2][1]
        end
        psi_full = zeros(Float64, dim)
        psi_full[lll_idx] .= gs_lll
        v_psi = H_v * psi_full
        c2_acc = 0.0
        for i in 1:dim
            if det_dn[i] > 0
                c2_acc += (v_psi[i]^2) / diag_k[i]
            end
        end
        c2 = c2_acc
    end

    if dim <= 400
        F = eigen(Symmetric(Matrix(H_v)))
        ev = F.values[1:min(nev, dim)]
        vecs = [F.vectors[:, k] for k in 1:min(nev, dim)]
    else
        ev, vecs = eigsolve(H_v, dim, nev, :SR; ishermitian=true, tol=1e-11, maxiter=500)
        ev = real.(ev[1:min(nev, length(ev))])
    end
    # Expectation value of kinetic energy (above LLL) and total L^2 diagnostic on ground state
    gs = vecs[1]
    ek_gs = kappa > 0.0 ? sum(abs2(gs[i]) * diag_k[i] for i in 1:dim) / kappa : 0.0
    lll_weight = sum(abs2(gs[i]) for i in 1:dim if det_dn[i] == 0)
    return (
        energies=ev .+ bg, dim=dim, norb=norb, bg=bg,
        ek_excess=ek_gs, lll_weight=lll_weight, c2=c2,
        ground_state=gs, dets=dets, orbs=orbs, det_dn=det_dn
    )
end
