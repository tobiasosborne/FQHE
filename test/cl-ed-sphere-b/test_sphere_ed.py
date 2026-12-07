"""Physics tests for cl-ed-sphere-b. Run:
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 .venv/bin/python -m pytest test/cl-ed-sphere-b -v
"""
import os
import sys

import numpy as np
import pytest
from scipy.special import gamma

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..",
                                "src", "cl-ed-sphere-b"))
import sphere_ed as se


def test_shift_table():
    assert se.twoQ_for(1, 3, 6) == (15, 3)
    assert se.twoQ_for(1, 5, 7) == (30, 5)
    assert se.twoQ_for(2, 5, 10) == (21, 4)
    assert se.twoQ_for(3, 7, 9) == (16, 5)
    assert se.twoQ_for(2, 3, 6) == (9, 0)


def fano_eq25(twoQ, L):
    """Fano-Ortolani-Colombo (1986) Eq. (25), LLL chord-Coulomb V_L in E_C.

    With K = 2Q = 2S (Fano's S is the dictionary's Q) and R = sqrt(Q):
    V_L = (2/R) C(2K-2L, K-L) C(2K+2L+2, K+L+1) / C(2K+2, K+1)^2.
    Same closed form as th-pseudopotentials Eq. (pp-foc). This is the
    genuinely independent finite-sphere target: it shares no code path
    with the Gauss-Jacobi integral in sphere_ed.pseudopotentials.
    """
    from math import comb, sqrt
    K = twoQ
    return (2.0 * comb(2 * (K - L), K - L) * comb(2 * (K + L + 1), K + L + 1)
            / (sqrt(K / 2.0) * comb(2 * (K + 1), K + 1) ** 2))


def test_pseudopotentials_match_fano_eq25():
    # Absolute tolerance (rtol=0 equivalent: plain abs comparison).
    # Includes the review counterexample Q=1 (twoQ=2, L=1): Eq. (25) and
    # the code give 0.7 E_C, not 20/21 from the formerly documented formula.
    assert abs(se.pseudopotentials(2)[1] - 0.7) < 1e-12
    for twoQ in (2, 5, 9, 12):
        V = se.pseudopotentials(twoQ)
        for L in range(twoQ + 1):
            if (twoQ - L) % 2 == 1:
                assert abs(V[L] - fano_eq25(twoQ, L)) < 1e-12, (twoQ, L)


def test_pseudopotential_planar_limit():
    # Sphere V_m -> planar Gamma(m+1/2)/(2 Gamma(m+1)) as Q -> infinity,
    # approached monotonically in 1/Q over a sequence of sphere sizes
    # (not only at 2Q=120). Absolute errors shrink with twoQ.
    seq = [30, 60, 120]
    errs = {m: [] for m in (1, 3, 5)}
    for twoQ in seq:
        V = se.pseudopotentials(twoQ, Ls=[twoQ - 1, twoQ - 3, twoQ - 5])
        for m in (1, 3, 5):
            planar = gamma(m + 0.5) / (2 * gamma(m + 1))
            errs[m].append(abs(V[twoQ - m] - planar))
    for m in (1, 3, 5):
        assert errs[m][0] > errs[m][1] > errs[m][2], (m, errs[m])
        assert errs[m][2] < 0.006, (m, errs[m])


def test_N2_spectrum_is_pseudopotentials():
    # Each two-electron energy is paired with its own L, and the pair is
    # checked against the independent Eq. (25) value for that L
    # (absolute tolerance, no relative component).
    for twoQ in (5, 9):
        r = se.spectrum(2, twoQ, k=100)
        seen = set()
        for E, L in zip(r["energies"], r["L"]):
            assert abs(L - round(L)) < 1e-12
            Li = int(round(L))
            assert abs(E - fano_eq25(twoQ, Li)) < 1e-9, (twoQ, E, Li)
            seen.add(Li)
        assert seen == {L for L in range(twoQ + 1) if (twoQ - L) % 2 == 1}


def test_hermitian_and_integer_L():
    H, occ, masks, twoM, info = se.build_hamiltonian(4, 9)
    A = H.toarray()
    assert np.max(np.abs(A - A.T)) < 1e-12
    evals, evecs = np.linalg.eigh(A)
    # Joint H/L^2 labels for the whole sector (raw <L^2> of an arbitrary
    # eigenvector in a degenerate eigenspace need not be an allowed L).
    Ls, _, residuals = se.resolve_degenerate_L(occ, masks, evecs, evals, 9, twoM)
    assert np.allclose(Ls, np.round(Ls), atol=0, rtol=0)
    assert np.max(residuals) < 1e-10, np.max(residuals)


def test_laughlin_V1_zero_mode():
    # Automated for N=4,5,6 (the N=6 case was previously only a spot run
    # reported in the node text; it is part of the suite now).
    for (N, twoQ) in [(4, 9), (5, 12), (6, 15)]:
        V = np.zeros(twoQ + 1)
        V[twoQ - 1] = 1.0  # only relative m=1
        r = se.spectrum(N, twoQ, k=10, V=V)
        assert abs(r["energies"][0]) < 1e-10
        assert abs(r["L"][0]) < 1e-8
        nzero = int(np.sum(r["energies"] < 1e-8))
        assert nzero == 1, (N, nzero, r["energies"][:5])
        # one flux less (quasiparticle sector) has no zero mode
        Vq = np.zeros(twoQ)
        Vq[twoQ - 2] = 1.0
        rq = se.spectrum(N, twoQ - 1, k=4, V=Vq)
        assert rq["energies"][0] > 1e-3


def _v1_only(twoQ):
    V = np.zeros(twoQ + 1)
    V[twoQ - 1] = 1.0
    return V


def test_V1_quasihole_zero_mode_multiplets():
    # Exact zero-mode counting for the V1-only (relative m=1) Hamiltonian
    # in quasihole sectors of the nu=1/3 parent 2Q0 = 3(N-1). One added
    # flux quantum makes one Laughlin quasihole, a single multiplet with
    # L = N/2 (one state in the minimal-|Lz| sector). Two added flux make
    # two identical (bosonic) quasiholes: the symmetric product of two
    # l_h = N/2 multiplets, L = 2l_h, 2l_h-2, ... down to 0 or 1.
    # These are exactly the degenerate cases where labelling H-eigenvectors
    # by the raw <L^2> expectation fails (round-1 review, major issue 1).
    cases = [  # (N, twoQ, sorted L of the zero modes in the sector)
        (4, 10, [2.0]),            # one hole
        (5, 13, [2.5]),            # one hole
        (4, 11, [0.0, 2.0, 4.0]),  # two holes, review reproducer
        (5, 14, [1.0, 3.0, 5.0]),  # two holes
    ]
    for (N, twoQ, expected_L) in cases:
        r = se.spectrum(N, twoQ, k=12, V=_v1_only(twoQ))
        zero = r["energies"] < 1e-8
        assert int(np.sum(zero)) == len(expected_L), (N, twoQ, r["energies"][:6])
        assert sorted(r["L"][zero].tolist()) == expected_L, (N, twoQ, r["L"][zero])
        assert np.max(np.abs(r["energies"][zero])) < 1e-10
        assert np.max(r["L_residuals"][zero]) < 1e-10
        # sector parity: no impossible (half-)integer for this Lz sector
        for L in r["L"]:
            assert round(2 * L) % 2 == r["twoM"] % 2 and 2 * L >= abs(r["twoM"])
        # the next state is separated by an O(V1) gap
        assert r["energies"][~zero][0] > 0.1, (N, twoQ)


def test_degenerate_group_at_cutoff_is_completed_or_rejected():
    # Asking for k=2 of the threefold zero-mode space at (4,11) must not
    # silently label a truncated eigenspace: spectrum() completes the
    # degenerate group, and resolve_degenerate_L on a deliberately
    # truncated pair raises instead of returning mixed-L labels.
    twoQ = 11
    r = se.spectrum(4, twoQ, k=2, V=_v1_only(twoQ))
    assert len(r["energies"]) == 3
    assert sorted(r["L"].tolist()) == [0.0, 2.0, 4.0]
    H, occ, masks, twoM, info = se.build_hamiltonian(4, twoQ, V=_v1_only(twoQ))
    evals, evecs = np.linalg.eigh(H.toarray())
    with pytest.raises(RuntimeError):
        se.resolve_degenerate_L(occ, masks, evecs[:, :2], evals[:2], twoQ, twoM)


def test_incompatible_twoM_rejected():
    # (5,13): reachable sectors have odd 2Lz; 2Lz=0 must raise, not be
    # silently floored to the 2Lz=-1 determinants (round-1 review).
    with pytest.raises(ValueError, match="incompatible sector"):
        se.basis(5, 13, twoM=0)
    with pytest.raises(ValueError, match="incompatible sector"):
        se.basis(5, 13, twoM=101)  # right parity, unreachable range
    with pytest.raises(ValueError, match="incompatible sector"):
        se.spectrum(5, 13, k=4, twoM=0)
    # a compatible explicit sector works and really has that 2Lz
    occ, masks, twoM = se.basis(5, 13, twoM=1)
    assert np.all(2 * occ.sum(axis=1) - 5 * 13 == 1)


def test_mask_limit_and_sparse_full_spectrum_rejected():
    # 65 orbitals overflow the uint64 masks (orbital 64 would map to 0).
    with pytest.raises(ValueError, match="64-orbital"):
        se.basis(1, 64, twoM=64)
    occ, masks, _ = se.basis(1, 63, twoM=63)  # largest allowed shell
    assert masks[0] == np.uint64(1) << np.uint64(63)
    # Full spectrum of a dim>400 sector must be rejected before eigsh.
    with pytest.raises(ValueError, match="full spectrum"):
        se.spectrum(6, 16, k=10000)


def test_particle_hole_symmetry():
    # H(N) and H(norb-N) spectra in |Lz| sectors agree up to one constant shift.
    twoQ, N = 9, 3
    norb = twoQ + 1
    r1 = se.spectrum(N, twoQ, k=1000)
    r2 = se.spectrum(norb - N, twoQ, k=1000)
    e1 = np.sort(r1["energies"])
    e2 = np.sort(r2["energies"])
    assert len(e1) == len(e2)
    shifts = e2 - e1
    assert np.max(shifts) - np.min(shifts) < 1e-9, shifts


def test_half_integer_L_in_odd_N_quasihole_sector():
    # N=5 at 2Q=13 (nu=1/3 quasihole flux): shell l=13/2, N odd, so total L
    # is half-integer. The raw <L^2> label and the multiplet labels must be
    # half-integers, not rounded to integers (regression test: an earlier
    # version rounded L to int and mislabelled these sectors).
    r = se.spectrum(5, 13, k=8)
    assert r["twoM"] == 1
    for L in r["L"]:
        assert abs(2 * L - round(2 * L)) < 1e-7 and round(2 * L) % 2 == 1, L
    assert r["L"][0] == pytest.approx(2.5, abs=1e-7)
    mult = se.multiplets(r["energies"], r["L"])
    assert mult[0][1] == 2.5
    assert all(float(m[1] * 2) == int(m[1] * 2) for m in mult)


def test_fano_ortolani_colombo_1986():
    # Fano, Ortolani, Colombo, PRB 34, 2670 (1986), Table I (nu=1/3) and
    # Table V (nu=1/5): exact ground-state energy per particle including
    # background, e^2/(eps lB) units. Read from
    # refs/fano-1986-configuration/paper.pdf. Printed to 6 decimals.
    tableI = {4: -0.475024, 5: -0.459510, 6: -0.450173}
    for N, eps_ref in tableI.items():
        twoQ, _ = se.twoQ_for(1, 3, N)
        r = se.spectrum(N, twoQ, k=6)
        eps = (r["energies"][0] + se.background_shift(N, twoQ)) / N
        assert eps == pytest.approx(eps_ref, abs=2e-6), (N, eps, eps_ref)
        assert abs(r["L"][0]) < 1e-7
    # Table V, nu=1/5, N=4 value -0.377578 (rows N=3..7)
    twoQ, _ = se.twoQ_for(1, 5, 4)
    r = se.spectrum(4, twoQ, k=6)
    eps = (r["energies"][0] + se.background_shift(4, twoQ)) / 4
    assert eps == pytest.approx(-0.377578, abs=2e-6), eps
