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


def test_pseudopotential_planar_limit():
    # Sphere V_m -> planar Gamma(m+1/2)/(2 Gamma(m+1)) as Q -> infinity.
    twoQ = 120
    V = se.pseudopotentials(twoQ, Ls=[twoQ - 1, twoQ - 3, twoQ - 5])
    for m in (1, 3, 5):
        planar = gamma(m + 0.5) / (2 * gamma(m + 1))
        assert V[twoQ - m] == pytest.approx(planar, rel=0.02), (m, V[twoQ - m], planar)


def test_N2_spectrum_is_pseudopotentials():
    for twoQ in (5, 9):
        r = se.spectrum(2, twoQ, k=100)
        V = se.pseudopotentials(twoQ)
        expected = sorted(V[L] for L in range(twoQ + 1) if (twoQ - L) % 2 == 1)
        got = sorted(set(np.round(r["energies"], 9)))
        assert np.allclose(got, expected, atol=1e-9)
        # every state has integer L, and the set of L is the fermionic one
        assert np.allclose(r["L"], np.round(r["L"]), atol=1e-8)
        assert sorted(set(np.round(r["L"]).astype(int))) == \
            [L for L in range(twoQ + 1) if (twoQ - L) % 2 == 1]


def test_hermitian_and_integer_L():
    H, occ, masks, twoM, info = se.build_hamiltonian(4, 9)
    A = H.toarray()
    assert np.max(np.abs(A - A.T)) < 1e-12
    evals, evecs = np.linalg.eigh(A)
    for s in range(A.shape[0]):
        L, L2 = se.total_L(occ, masks, evecs[:, s], 9, twoM)
        assert abs(L - round(L)) < 1e-7, (s, L)


def test_laughlin_V1_zero_mode():
    for (N, twoQ) in [(4, 9), (5, 12)]:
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
