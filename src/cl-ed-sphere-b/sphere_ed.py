"""Independent exact diagonalisation on the Haldane sphere (LLL, spin polarised).

Written from scratch for node cl-ed-sphere-b. Conventions (dictionary.tex):
flux Nphi = 2Q, sphere radius R = sqrt(Q) lB, LLL shell angular momentum l = Q,
orbitals m = -Q..Q (2Q+1 of them), energies in E_C, chord-distance Coulomb.

Pseudopotentials V_L (pair total L, relative m_rel = 2Q - L) are computed as
the expectation value of 1/(chord distance) in the two-particle multiplet
|L, M>. The M-summed squared modulus sum_M |Psi_LM(Omega1, Omega2)|^2 depends
only on x = Omega1.Omega2 (the projector onto the multiplet is rotationally
invariant), so particle 2 may be fixed at the north pole, where only the
orbital m2 = +Q is nonzero. Then, with x = cos(theta1),
    S_L(x) = sum_{m1} |CG(l m1, l Q | L, m1+Q)|^2 |Y_{m1}(theta1)|^2,
    |Y_m|^2 = (2Q+1)/(4 pi) * C(2Q, Q+m) ((1+x)/2)^{Q+m} ((1-x)/2)^{Q-m},
    V_L = (1/sqrt(Q)) * [int S_L(x)/sqrt(2-2x) dx] / [int S_L(x) dx].
S_L(x) is (1-x)^m_rel times a polynomial, so the numerator is evaluated
exactly by Gauss-Jacobi quadrature with weight (1-x)^{m_rel-1/2}; the
denominator is sum |CG|^2 / (2 pi) analytically.
"""
import itertools
import numpy as np
from fractions import Fraction
from scipy import sparse
from scipy.special import roots_jacobi, eval_jacobi
from scipy.sparse.linalg import eigsh
import numba


_vcache = {}
_paircache = {}


def pseudopotentials(twoQ, Ls=None):
    """Coulomb sphere pseudopotentials V_L (LLL), array indexed by L=0..2Q.

    Only odd relative m_rel = 2Q-L (fermionic) entries are filled; the rest
    are left zero and never used for spin-polarised fermions. Ls optionally
    restricts which L to compute.
    """
    if Ls is None and twoQ in _vcache:
        return _vcache[twoQ].copy()
    from sympy.physics.wigner import clebsch_gordan
    from sympy import Rational
    from scipy.special import comb
    Q = twoQ / 2.0
    l = Rational(twoQ, 2)
    V = np.zeros(twoQ + 1)
    if Ls is None:
        Ls = [L for L in range(twoQ + 1) if (twoQ - L) % 2 == 1]
    for L in Ls:
        mrel = twoQ - L
        terms = []  # (coef, a=Q+m1, b=Q-m1)
        I0 = 0.0
        for i in range(twoQ + 1):
            m1 = Rational(2 * i - twoQ, 2)
            M = m1 + l
            if abs(M) > L:
                continue
            cg = float(clebsch_gordan(l, l, L, m1, l, M))
            if cg == 0.0:
                continue
            coef = cg * cg * (2 * Q + 1) / (4 * np.pi) * comb(twoQ, i)
            terms.append((coef, i, twoQ - i))
            I0 += cg * cg / (2 * np.pi)
        n = twoQ + 6
        x, w = roots_jacobi(n, mrel - 0.5, 0.0)
        P = np.zeros_like(x)
        for coef, a, b in terms:
            P += coef * ((1 + x) / 2) ** a * ((1 - x) / 2) ** b / (1 - x) ** mrel
        I1 = np.sum(w * P) / np.sqrt(2.0)
        V[L] = I1 / I0 / np.sqrt(Q)
    if Ls is None:
        _vcache[twoQ] = V.copy()
    return V


def _cg_table(twoQ):
    """Clebsch-Gordan coefficients <l m1, l m2 | L M> for l=Q, via sympy exact values.

    Returns dict cg[(L, M2)] -> dict (i, j) -> value, with orbital indices
    i = m + Q in 0..2Q and M2 = 2M (integer). Only i<j pairs and fermionic L
    (relative m odd, i.e. (2Q-L) odd) are needed later but all L computed per M
    is wasteful; restrict to fermionic L here.
    """
    from sympy.physics.wigner import clebsch_gordan
    from sympy import Rational
    l = Rational(twoQ, 2)
    cg = {}
    Ls = [L for L in range(twoQ + 1) if (twoQ - L) % 2 == 1]
    for i in range(twoQ + 1):
        m1 = Rational(2 * i - twoQ, 2)
        for j in range(i + 1, twoQ + 1):
            m2 = Rational(2 * j - twoQ, 2)
            M = m1 + m2
            M2 = int(2 * M)
            for L in Ls:
                if L < abs(M):
                    continue
                # antisymmetrised pair |ij> - |ji> over sqrt2: coefficient is
                # sqrt2 * CG for odd relative m (CG(i,j) = -CG(j,i) there)
                val = float(clebsch_gordan(l, l, L, m1, m2, M))
                if val != 0.0:
                    cg.setdefault((L, M2), {})[(i, j)] = np.sqrt(2.0) * val
    return cg


def pair_elements(twoQ, V):
    """Antisymmetrised two-body matrix elements W[(a,b)][(c,d)] for a<b, c<d, a+b=c+d.

    W = sum_L V_L * A^L_{ab} * A^L_{cd}, A = sqrt2 * CG (antisymmetrised pair).
    Returns (pairs, pair_index, offsets, tgt_pair, values) flattened for numba,
    plus dict form for testing.
    """
    key = (twoQ, V.tobytes())
    if key in _paircache:
        return _paircache[key]
    cg = _cg_table(twoQ)
    W = {}
    for (L, M2), d in cg.items():
        items = list(d.items())
        for (ab, va) in items:
            row = W.setdefault(ab, {})
            for (cd, vc) in items:
                row[cd] = row.get(cd, 0.0) + V[L] * va * vc
    pairs = [(a, b) for a in range(twoQ + 1) for b in range(a + 1, twoQ + 1)]
    pidx = {p: k for k, p in enumerate(pairs)}
    offsets = [0]
    tgt = []
    vals = []
    for p in pairs:
        row = W.get(p, {})
        for cd, v in sorted(row.items()):
            if abs(v) > 1e-14:
                tgt.append(pidx[cd])
                vals.append(v)
        offsets.append(len(tgt))
    out = (np.array(pairs, dtype=np.int64), pidx,
           np.array(offsets, dtype=np.int64), np.array(tgt, dtype=np.int64),
           np.array(vals, dtype=np.float64), W)
    _paircache[key] = out
    return out


MAX_ORBITALS = 64  # uint64 determinant masks and 64-entry numba occ flags


def basis(N, twoQ, twoM=None):
    """Determinants (sorted orbital tuples) with total 2*Lz = twoM.

    Orbital i has 2m = 2i - twoQ. Default sector: twoM = 0 if reachable else 1.
    Returns (occ array (dim,N) int64, masks sorted ascending with occ reordered
    to match, twoM).

    Raises ValueError for an incompatible sector (wrong 2Lz parity or a
    2Lz outside the reachable range, i.e. an empty sector) instead of
    silently flooring to a neighbouring sector, and for more than
    MAX_ORBITALS orbitals (twoQ > 63), where the uint64 masks overflow.
    """
    norb = twoQ + 1
    if twoQ < 0 or N < 0:
        raise ValueError(f"need N>=0 and twoQ>=0, got N={N}, twoQ={twoQ}")
    if norb > MAX_ORBITALS:
        raise ValueError(
            f"twoQ={twoQ} gives {norb} orbitals, above the {MAX_ORBITALS}-orbital "
            "limit of the uint64 determinant masks (need twoQ <= 63)")
    if N > norb:
        raise ValueError(f"N={N} exceeds the {norb} orbitals at twoQ={twoQ}")
    if twoM is None:
        twoM = 0 if (N * twoQ) % 2 == 0 else 1
    if (twoM + N * twoQ) % 2 != 0:
        raise ValueError(
            f"incompatible sector: 2Lz={twoM} has the wrong parity for "
            f"N={N}, twoQ={twoQ} (2Lz + N*twoQ must be even; the reachable "
            f"sectors have 2Lz = {(N * twoQ) % 2} mod 2)")
    target_sum_i = (twoM + N * twoQ) // 2  # sum of orbital indices
    min_sum = N * (N - 1) // 2
    max_sum = N * (2 * norb - N - 1) // 2
    if not (min_sum <= target_sum_i <= max_sum):
        raise ValueError(
            f"incompatible sector: 2Lz={twoM} is unreachable for N={N}, "
            f"twoQ={twoQ} (orbital-index sum {target_sum_i} outside "
            f"[{min_sum}, {max_sum}]); the sector is empty")
    occs = []
    # recursive generation with sum pruning (avoids enumerating all C(norb,N))
    def rec(start, left, rem, cur):
        if left == 0:
            if rem == 0:
                occs.append(tuple(cur))
            return
        for s in range(start, norb - left + 1):
            # min sum taking s next: s + (s+1) + ... ; max: top `left` orbitals
            min_rest = s * left + left * (left - 1) // 2
            if min_rest > rem:
                break
            max_rest = left * norb - left * (left + 1) // 2
            if max_rest < rem:
                continue
            cur.append(s)
            rec(s + 1, left - 1, rem - s, cur)
            cur.pop()
    rec(0, N, target_sum_i, [])
    if not occs:
        raise ValueError(
            f"incompatible sector: no determinant has 2Lz={twoM} for "
            f"N={N}, twoQ={twoQ}; the sector is empty")
    occ = np.array(occs, dtype=np.int64).reshape(len(occs), N)
    masks = np.zeros(len(occs), dtype=np.uint64)
    for r, comb in enumerate(occs):
        mm = np.uint64(0)
        for o in comb:
            mm |= np.uint64(1) << np.uint64(o)
        masks[r] = mm
    order = np.argsort(masks)
    return occ[order], masks[order], twoM


@numba.njit(cache=True)
def _popcnt64(x):
    x = x - ((x >> np.uint64(1)) & np.uint64(0x5555555555555555))
    x = (x & np.uint64(0x3333333333333333)) + ((x >> np.uint64(2)) & np.uint64(0x3333333333333333))
    x = (x + (x >> np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)
    return (x * np.uint64(0x0101010101010101)) >> np.uint64(56)


@numba.njit(cache=True)
def _gen_transitions(occ, masks, pair_of, pairs, offsets, tgt_pair, vals,
                     out_row, out_mask, out_val, diag, store):
    """Generate off-diagonal transitions. pair_of[a,b] = pair index or -1.

    Returns number of transitions. With store=False only counts (and fills
    diag), so the caller can allocate exact-size arrays for a second pass.
    """
    dim = occ.shape[0]
    N = occ.shape[1]
    cnt = 0
    occflag = np.zeros(64, dtype=np.bool_)
    for r in range(dim):
        for a in range(64):
            occflag[a] = False
        for t in range(N):
            occflag[occ[r, t]] = True
        dsum = 0.0
        for ia in range(N):
            a = occ[r, ia]
            for ib in range(ia + 1, N):
                b = occ[r, ib]
                p = pair_of[a, b]
                for k in range(offsets[p], offsets[p + 1]):
                    tp = tgt_pair[k]
                    c = pairs[tp, 0]
                    d = pairs[tp, 1]
                    v = vals[k]
                    if c == a and d == b:
                        dsum += v
                        continue
                    # c,d must be either a/b or unoccupied
                    cok = (c == a) or (c == b) or (not occflag[c])
                    dok = (d == a) or (d == b) or (not occflag[d])
                    if not (cok and dok):
                        continue
                    # Fermionic sign of c+_c c+_d c_b c_a on this determinant,
                    # by explicit bitmask operator algebra: annihilate a, then
                    # b, then create d, then c; each step gives
                    # (-1)^{#occupied below the orbital}.
                    nmask = masks[r]
                    sign = 1.0
                    if _popcnt64(nmask & ((np.uint64(1) << np.uint64(a)) - np.uint64(1))) % 2 == 1:
                        sign = -sign
                    nmask &= ~(np.uint64(1) << np.uint64(a))
                    if _popcnt64(nmask & ((np.uint64(1) << np.uint64(b)) - np.uint64(1))) % 2 == 1:
                        sign = -sign
                    nmask &= ~(np.uint64(1) << np.uint64(b))
                    if _popcnt64(nmask & ((np.uint64(1) << np.uint64(d)) - np.uint64(1))) % 2 == 1:
                        sign = -sign
                    nmask |= np.uint64(1) << np.uint64(d)
                    if _popcnt64(nmask & ((np.uint64(1) << np.uint64(c)) - np.uint64(1))) % 2 == 1:
                        sign = -sign
                    nmask |= np.uint64(1) << np.uint64(c)
                    if store:
                        out_row[cnt] = r
                        out_mask[cnt] = nmask
                        out_val[cnt] = sign * v
                    cnt += 1
        diag[r] = dsum
    return cnt


def build_hamiltonian(N, twoQ, V=None, twoM=None):
    """Sparse Hamiltonian in the Lz sector. Returns (H csr, occ, masks, twoM, info)."""
    if V is None:
        V = pseudopotentials(twoQ)
    pairs, pidx, offsets, tgt_pair, vals, W = pair_elements(twoQ, V)
    occ, masks, twoM_used = basis(N, twoQ, twoM)
    dim = len(masks)
    norb = twoQ + 1
    pair_of = -np.ones((norb, norb), dtype=np.int64)
    for k, (a, b) in enumerate(pairs):
        pair_of[a, b] = k
    diag = np.zeros(dim)
    dummy_i = np.empty(1, dtype=np.int64)
    dummy_u = np.empty(1, dtype=np.uint64)
    dummy_f = np.empty(1, dtype=np.float64)
    cnt = _gen_transitions(occ, masks, pair_of, pairs, offsets, tgt_pair, vals,
                           dummy_i, dummy_u, dummy_f, diag, False)
    out_row = np.empty(cnt, dtype=np.int64)
    out_mask = np.empty(cnt, dtype=np.uint64)
    out_val = np.empty(cnt, dtype=np.float64)
    diag2 = np.zeros(dim)
    cnt2 = _gen_transitions(occ, masks, pair_of, pairs, offsets, tgt_pair, vals,
                            out_row, out_mask, out_val, diag2, True)
    assert cnt2 == cnt
    cols = np.searchsorted(masks, out_mask)
    assert np.all(masks[cols] == out_mask), "target determinant outside sector"
    H = sparse.coo_matrix((out_val, (out_row, cols)), shape=(dim, dim)).tocsr()
    H = H + sparse.diags(diag)
    H.sum_duplicates()
    info = dict(dim=dim, nnz=H.nnz, V=V, W=W)
    return H, occ, masks, twoM_used, info


@numba.njit(cache=True)
def _apply_Lpm(occ, masks, psi, twoQ, step, out_mask, out_val):
    """Apply L+ (step=+1, orbital i -> i+1) or L- (step=-1) to psi.

    Single-particle matrix element sqrt(l(l+1) - m(m+-1)), l=Q, 2m=2i-twoQ.
    Returns count of (mask, value) contributions (not yet summed over duplicates).
    Sign is +1: raising/lowering one orbital in a sorted determinant keeps the
    position of that orbital (target unoccupied), so no reordering sign.
    """
    dim = occ.shape[0]
    N = occ.shape[1]
    l = twoQ / 2.0
    cnt = 0
    occflag = np.zeros(64, dtype=np.bool_)
    for r in range(dim):
        if psi[r] == 0.0:
            continue
        for a in range(64):
            occflag[a] = False
        for t in range(N):
            occflag[occ[r, t]] = True
        for t in range(N):
            i = occ[r, t]
            j = i + step
            if j < 0 or j > twoQ or occflag[j]:
                continue
            m = i - l
            if step > 0:
                coef = np.sqrt(l * (l + 1.0) - m * (m + 1.0))
            else:
                coef = np.sqrt(l * (l + 1.0) - m * (m - 1.0))
            nmask = masks[r] & ~(np.uint64(1) << np.uint64(i))
            nmask |= np.uint64(1) << np.uint64(j)
            out_mask[cnt] = nmask
            out_val[cnt] = coef * psi[r]
            cnt += 1
    return cnt


def _norm2_Lpm(occ, masks, psi, twoQ, step):
    cap = occ.shape[0] * occ.shape[1]
    out_mask = np.empty(cap, dtype=np.uint64)
    out_val = np.empty(cap, dtype=np.float64)
    cnt = _apply_Lpm(occ, masks, psi, twoQ, step, out_mask, out_val)
    out_mask, out_val = out_mask[:cnt], out_val[:cnt]
    order = np.argsort(out_mask)
    sm, sv = out_mask[order], out_val[order]
    # segment sums
    if cnt == 0:
        return 0.0
    boundaries = np.flatnonzero(np.diff(sm)) + 1
    segs = np.split(sv, boundaries)
    return float(sum(float(np.sum(s)) ** 2 for s in segs))


def total_L(occ, masks, psi, twoQ, twoM):
    """L from <L^2> = M^2 + (||L+ psi||^2 + ||L- psi||^2)/2. Returns (L, <L^2>).

    NOTE: this is only an expectation value. An H-eigenvector inside a
    degenerate energy eigenspace can mix several L, in which case the value
    returned here is not a valid label. Use resolve_degenerate_L (as
    spectrum() does) for labelling; total_L is kept for direct checks of a
    state already known to be a joint H/L^2 eigenvector.
    """
    M = twoM / 2.0
    np2 = _norm2_Lpm(occ, masks, psi, twoQ, +1)
    nm2 = _norm2_Lpm(occ, masks, psi, twoQ, -1)
    L2 = M * M + 0.5 * (np2 + nm2)
    L = 0.5 * (np.sqrt(1.0 + 4.0 * L2) - 1.0)
    return L, L2


def _lifted(occ, masks, psi, twoQ, step):
    """L+ psi (step=+1) or L- psi (step=-1) as (sorted unique masks, values)."""
    cap = max(1, occ.shape[0] * occ.shape[1])
    out_mask = np.empty(cap, dtype=np.uint64)
    out_val = np.empty(cap, dtype=np.float64)
    cnt = _apply_Lpm(occ, masks, np.ascontiguousarray(psi, dtype=np.float64),
                     twoQ, step, out_mask, out_val)
    if cnt == 0:
        return np.empty(0, dtype=np.uint64), np.empty(0, dtype=np.float64)
    uniq, inverse = np.unique(out_mask[:cnt], return_inverse=True)
    vals = np.zeros(len(uniq))
    np.add.at(vals, inverse, out_val[:cnt])
    return uniq, vals


@numba.njit(cache=True)
def _occ_from_masks(masks, N, norb):
    occ = np.zeros((masks.shape[0], N), dtype=np.int64)
    for r in range(masks.shape[0]):
        t = 0
        for i in range(norb):
            if (masks[r] >> np.uint64(i)) & np.uint64(1):
                occ[r, t] = i
                t += 1
    return occ


def _L2_from_lifts(occ, masks, psi, twoQ, twoM, lifts):
    """L^2 psi from precomputed first lifts {(+1): L+psi, (-1): L-psi}."""
    M = twoM / 2.0
    out = (M * M) * np.array(psi, dtype=np.float64)
    N = occ.shape[1]
    for step in (+1, -1):
        m1, v1 = lifts[step]
        if len(m1) == 0:
            continue
        occ1 = _occ_from_masks(m1, N, twoQ + 1)
        m2, v2 = _lifted(occ1, m1, v1, twoQ, -step)
        idx = np.searchsorted(masks, m2)
        assert np.all(masks[idx] == m2), "L^2 returned a determinant outside the sector"
        np.add.at(out, idx, 0.5 * v2)
    return out


def apply_L2(occ, masks, psi, twoQ, twoM):
    """Explicit L^2 psi in the same Lz sector: M^2 psi + (L- L+ + L+ L-)psi/2."""
    lifts = {step: _lifted(occ, masks, psi, twoQ, step) for step in (+1, -1)}
    return _L2_from_lifts(occ, masks, psi, twoQ, twoM, lifts)


def _gram_lifted(lifts):
    """Gram matrix <lift_i|lift_j> for a list of (masks, values) lifts."""
    n = len(lifts)
    G = np.zeros((n, n))
    for i in range(n):
        mi, vi = lifts[i]
        G[i, i] = float(vi @ vi)
        for j in range(i + 1, n):
            mj, vj = lifts[j]
            _, ii, jj = np.intersect1d(mi, mj, assume_unique=True,
                                       return_indices=True)
            G[i, j] = G[j, i] = float(vi[ii] @ vj[jj]) if len(ii) else 0.0
    return G


def resolve_degenerate_L(occ, masks, evecs, energies, twoQ, twoM,
                         deg_tol=1e-7, residual_tol=1e-5):
    """Diagonalise L^2 inside each (near-)degenerate energy group.

    eigenvectors of H within one energy (to deg_tol) are rotated to joint
    H/L^2 eigenvectors. The projected L^2 matrix is
    P_ij = M^2 delta_ij + (<L+psi_i|L+psi_j> + <L-psi_i|L-psi_j>)/2.
    Every rotated vector is then checked against the explicit L^2 operator:
    ||L^2 psi - L(L+1) psi|| <= residual_tol, with L an allowed integer or
    half-integer (>= |M|, same fractionality as M). A group whose members
    fail this check -- e.g. because the eigensolver cutoff truncated the
    degenerate eigenspace -- raises RuntimeError rather than returning a
    mixed-L expectation value as a label.

    Returns (L array of exact allowed values, rotated evecs, residuals).
    Energies must be sorted ascending.
    """
    evecs = np.array(evecs, dtype=np.float64)
    energies = np.asarray(energies, dtype=np.float64)
    n = len(energies)
    Ls = np.empty(n)
    residuals = np.empty(n)
    M = twoM / 2.0
    i = 0
    while i < n:
        j = i + 1
        while j < n and energies[j] - energies[i] <= deg_tol:
            j += 1
        idx = list(range(i, j))
        lifts_up = [_lifted(occ, masks, evecs[:, s], twoQ, +1) for s in idx]
        lifts_dn = [_lifted(occ, masks, evecs[:, s], twoQ, -1) for s in idx]
        P = (M * M) * np.eye(len(idx)) + 0.5 * (
            _gram_lifted(lifts_up) + _gram_lifted(lifts_dn))
        P = 0.5 * (P + P.T)
        c2, U = np.linalg.eigh(P)
        rotated = evecs[:, idx] @ U
        for a, s in enumerate(idx):
            if c2[a] < -1e-8:
                raise RuntimeError(f"projected <L^2>={c2[a]} < 0 for state {s}")
            Lraw = 0.5 * (np.sqrt(1.0 + 4.0 * max(c2[a], 0.0)) - 1.0)
            twoL = round(2.0 * Lraw)
            if abs(2.0 * Lraw - twoL) > 1e-4 or twoL % 2 != twoM % 2 \
                    or twoL < abs(twoM):
                raise RuntimeError(
                    f"state {s} (E={energies[s]:.12g}) has no allowed L: "
                    f"projected L={Lraw:.8f} in sector 2Lz={twoM}; the "
                    "degenerate eigenspace is probably truncated by the "
                    "eigensolver cutoff -- request more eigenpairs")
            Lr = twoL / 2.0
            if len(idx) == 1:
                sign = float(U[0, 0])
                lifts = {+1: (lifts_up[0][0], sign * lifts_up[0][1]),
                         -1: (lifts_dn[0][0], sign * lifts_dn[0][1])}
                L2psi = _L2_from_lifts(occ, masks, rotated[:, a], twoQ, twoM, lifts)
            else:
                L2psi = apply_L2(occ, masks, rotated[:, a], twoQ, twoM)
            resid = float(np.linalg.norm(
                L2psi - Lr * (Lr + 1.0) * rotated[:, a]))
            if resid > residual_tol:
                raise RuntimeError(
                    f"state {s} (E={energies[s]:.12g}, L={Lr}) is not a joint "
                    f"H/L^2 eigenvector: ||L^2 psi - L(L+1) psi|| = {resid:.3e} "
                    f"> {residual_tol:.1e}; the degenerate eigenspace is "
                    "probably truncated by the eigensolver cutoff -- "
                    "request more eigenpairs")
            Ls[s] = Lr
            residuals[s] = resid
        evecs[:, idx] = rotated
        i = j
    return Ls, evecs, residuals


def _group_end(energies, start, deg_tol):
    """First index past the degenerate group (within deg_tol) of energies[start]."""
    j = start + 1
    while j < len(energies) and energies[j] - energies[start] <= deg_tol:
        j += 1
    return j


def spectrum(N, twoQ, k=20, V=None, twoM=None, tol=1e-10, deg_tol=1e-7):
    """Lowest eigenpairs with L labels in the minimal-|Lz| sector.

    Returns dict with energies (sorted), L values, eigenvectors, basis info
    and L_residuals (||L^2 psi - L(L+1) psi|| per state). L labels come from
    resolve_degenerate_L, so degenerate eigenspaces are labelled by joint
    H/L^2 eigenvectors, never by a mixed-L expectation value. If a
    degenerate group straddles the requested k, more than k eigenpairs are
    returned so the group is complete.

    For small sectors (dim <= 400) uses dense diagonalisation, which also
    serves requests for (nearly) the full spectrum. Above that, requesting
    k >= dim eigenpairs raises ValueError instead of sending an invalid
    k to sparse eigsh.
    """
    if k <= 0:
        raise ValueError(f"k must be positive, got {k}")
    H, occ, masks, twoM_used, info = build_hamiltonian(N, twoQ, V=V, twoM=twoM)
    dim = H.shape[0]
    kk = min(k, dim)
    if dim <= 400:
        all_evals, all_evecs = np.linalg.eigh(H.toarray())
        if kk < dim:
            kk = max(kk, _group_end(all_evals, kk - 1, deg_tol))
            kk = min(kk, dim)
        evals, evecs = all_evals[:kk], all_evecs[:, :kk]
    else:
        if k >= dim:
            raise ValueError(
                f"requesting the full spectrum (k={k}) of a sector with "
                f"dim={dim} > 400 is not supported by the sparse solver; "
                "request k < dim eigenpairs")
        fetch = min(dim - 1, kk + 4)
        while True:
            evals, evecs = eigsh(H, k=fetch, which="SA", tol=tol, maxiter=10000)
            order = np.argsort(evals)
            evals, evecs = evals[order], evecs[:, order]
            # A degenerate group touching the fetch boundary may continue
            # past it; fetch more so the returned eigenspace is complete.
            if fetch < dim - 1 and evals[-1] - evals[-2] <= deg_tol:
                fetch = min(dim - 1, fetch + max(4, fetch - kk + 4))
                continue
            break
        kk = max(kk, _group_end(evals, kk - 1, deg_tol))
        kk = min(kk, len(evals))
        evals, evecs = evals[:kk], evecs[:, :kk]
    Ls, evecs, residuals = resolve_degenerate_L(
        occ, masks, evecs, evals, twoQ, twoM_used, deg_tol=deg_tol)
    return dict(energies=evals, L=Ls, L_residuals=residuals, evecs=evecs,
                occ=occ, masks=masks, twoM=twoM_used, H=H, info=info, dim=dim)


def round_L(L):
    """Round L to the nearest integer or half-integer (L is half-integer when
    the shell l=Q is half-integer and N is odd, e.g. odd-N quasihole sectors)."""
    return round(2.0 * float(L)) / 2.0


def multiplets(energies, Ls, tolE=1e-6):
    """Group sorted (E, L) into distinct multiplets: list of (E_mean, L, count).

    Ls must already be joint-eigenvector labels (e.g. from spectrum() /
    resolve_degenerate_L); feeding raw <L^2> expectation values of
    degenerate H-eigenvectors would mislabel mixed-L states.
    """
    out = []
    used = np.zeros(len(energies), dtype=bool)
    for i in range(len(energies)):
        if used[i]:
            continue
        Li = round_L(Ls[i])
        grp = [i]
        used[i] = True
        for j in range(i + 1, len(energies)):
            if used[j]:
                continue
            if abs(energies[j] - energies[i]) < tolE and round_L(Ls[j]) == Li:
                grp.append(j)
                used[j] = True
        out.append((float(np.mean(energies[grp])), Li, len(grp)))
    out.sort(key=lambda t: t[0])
    return out


def background_shift(N, twoQ):
    """Total background+self energy -N^2/(2 sqrt(Q)) in E_C."""
    return -N * N / (2.0 * np.sqrt(twoQ / 2.0))


def twoQ_for(nu_num, nu_den, N):
    """Flux 2Q = nu^{-1} N - S with dictionary shifts. nu = nu_num/nu_den."""
    # identify sequence
    f = Fraction(nu_num, nu_den)
    if f.numerator == 1:  # Laughlin 1/m, S=m
        S = f.denominator
    elif f.denominator == 2 * f.numerator + 1:  # Jain p/(2p+1), S=p+2
        S = f.numerator + 2
    elif f.denominator == 2 * f.numerator - 1:  # reverse p/(2p-1), S=2-p
        S = 2 - f.numerator
    else:
        raise ValueError(f"shift not in dictionary table for nu={f}")
    twoQ = Fraction(f.denominator * N, f.numerator) - S
    assert twoQ.denominator == 1 and twoQ > 0, (f, N, twoQ)
    return int(twoQ), S
