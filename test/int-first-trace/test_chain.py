"""Physics tests of the int-first-trace transport stage (run by test/int-first-trace/runtests.jl, or pytest).

1. Homogeneous van der Pauw identity (B = 0) and Hall reading (B != 0) of the square model.
2. Classical Drude-Hall limit through the transport stage: uniform filling -> R_xy = B/(ne), R_xx = (ln2/pi) r_c.
3. Clean-plateau limit: uniform pinned filling 1/3 -> R_xy = 3 R_K, R_xx = (ln2/pi) eps r_c.
4. Percolating dissipationless phase: compressible islands in a pinned matrix -> rho*_xy -> 1/nu_k as eps -> 0.
5. Onsager: sigma*(-B) = sigma*(B)^T for the homogenised tile.
6. Whole chain (if runtests.jl has written them): screening maps with V = 0 from the Julia stage.
"""
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/int-first-trace"))
import transport_stage as ts  # noqa: E402

LN2PI = np.log(2) / np.pi


def test_drude_r_c():
    # 1/(n e mu) with n = 1e15 m^-2, mu = 1 m^2/Vs  ->  6241.5 Ohm
    assert ts.drude_r_c(1e11, 1e4) * ts.R_K == pytest.approx(1 / (1e15 * ts.E * 1.0), rel=1e-12)


def test_vdp_zero_field_identity():
    # point-contact van der Pauw: exp(-pi R1/rho) + exp(-pi R2/rho) = 1; arm 0.01 W corrections ~1e-6 (xv-tr-local-b)
    rho = 1.0
    contacts = ts.tr.corner_contacts(1.0, 0.01)
    mesh = ts.tr.contact_mesh(1.0, 1.0, 128, 128, contacts)
    sol = ts.tr.electrodes(mesh, ts.tr.constant(1.0, 0.0), contacts, ts.tr.current_pairs(4, [(0, 1), (1, 2)]))
    R1 = sol.resistance(3, 2, drive=0)   # R_AB,DC
    R2 = sol.resistance(0, 3, drive=1)   # R_BC,AD
    assert np.exp(-np.pi * R1 / rho) + np.exp(-np.pi * R2 / rho) == pytest.approx(1.0, abs=2e-4)
    assert R1 == pytest.approx(LN2PI * rho, rel=5e-4)


@pytest.mark.parametrize("nu", [0.6, 1.0 / 3.0, 1.7])
def test_vdp_hall_homogeneous(nu):
    # high Hall angle, rho_xx/rho_xy ~ 1e-4: R_xy = rho_xy, R_xx = (ln2/pi) rho_xx (finite-contact shifts ~1e-4)
    rxx, rxy = 1e-4, 1.0 / nu
    a_p, h_p, _, _ = ts.vdp_square(rxx, rxy)
    a_m, h_m, _, _ = ts.vdp_square(rxx, -rxy)
    assert 0.5 * (h_p - h_m) == pytest.approx(rxy, rel=3e-4)          # sign: dictionary R_xy > 0 at B > 0
    assert a_p == pytest.approx(LN2PI * rxx, rel=2e-3)
    assert a_m == pytest.approx(a_p, rel=1e-6)                         # Onsager for the R_AB,DC reading


def _uniform(nu, N=32):
    return np.full((N, N), nu)


@pytest.mark.parametrize("nu", [0.55, 0.8354, 1.9])
def test_drude_hall_limit(nu):
    law = ts.Law(r_c=6.84e-5)
    o = ts.point_at(_uniform(nu), [1 / 3, 2 / 3, 1.0, 2.0], law, 4000.0)
    assert o["rho_xy"] == pytest.approx(1 / nu, rel=1e-12)
    assert o["rho_xx"] == pytest.approx(law.r_c, rel=1e-9)
    assert o["R_xy"] == pytest.approx(1 / nu, rel=3e-4)
    assert o["R_xx"] == pytest.approx(LN2PI * law.r_c, rel=2e-3)


def test_clean_plateau_limit():
    law = ts.Law(r_c=6.84e-5, eps_floor=1e-2)
    o = ts.point_at(_uniform(1 / 3), [1 / 3, 2 / 3], law, 4000.0)
    assert o["rho_xy"] == pytest.approx(3.0, rel=1e-12)
    assert o["R_xy"] == pytest.approx(3.0, rel=3e-4)
    assert o["R_xx"] == pytest.approx(LN2PI * law.eps_floor * law.r_c, rel=2e-3)


def test_percolating_dissipationless_matrix():
    # pinned matrix at 2/3 with compressible islands (nu = 0.62, 0.71): constant-Hall-offset argument
    # (th-inhomogeneous-transport) gives rho*_xy -> 3/2 as the matrix loss -> 0.
    N = 64
    nu = np.full((N, N), 2 / 3)
    x = np.arange(N)
    X, Y = np.meshgrid(x, x, indexing="ij")
    nu[((X - 16) ** 2 + (Y - 16) ** 2) < 64] = 0.62
    nu[((X - 44) ** 2 + (Y - 40) ** 2) < 100] = 0.71
    devs = []
    for eps in (1e-2, 1e-3):
        law = ts.Law(r_c=1e-2, eps_floor=eps, ramp=1e-6)
        sig, _ = ts.tile_tensor(nu, 1.0, [2 / 3], law, mesh_n=N, interp="pixel")
        devs.append(abs(ts.isotropic_rho(sig)[1] - 1.5))
    assert devs[1] < 2e-3 and devs[1] < devs[0]
    # and the opposite topology (compressible matrix) is far from the plateau
    nu2 = np.full((N, N), 0.62); nu2[((X - 32) ** 2 + (Y - 32) ** 2) < 100] = 2 / 3
    sig2, _ = ts.tile_tensor(nu2, 1.0, [2 / 3], ts.Law(r_c=1e-2, eps_floor=1e-3, ramp=1e-6), mesh_n=N, interp="pixel")
    assert abs(ts.isotropic_rho(sig2)[1] - 1.5) > 0.05


def test_onsager_tile():
    rng = np.random.default_rng(3)
    N = 32
    nu = 0.6 + 0.08 * rng.random((N, N))
    law = ts.Law(r_c=1e-2)
    sp, _ = ts.tile_tensor(nu, 1.0, [2 / 3], law, sign=+1)
    sm, _ = ts.tile_tensor(nu, 1.0, [2 / 3], law, sign=-1)
    assert np.max(np.abs(sm - sp.T)) < 1e-10 * np.max(np.abs(sp))


CHAIN = ROOT / "scratch/int-first-trace/test"


@pytest.mark.skipif(not (CHAIN / "clean_plateau.npy").exists(), reason="run test/int-first-trace/runtests.jl first")
def test_whole_chain_clean_limits():
    meta = dict(l.strip().split("=") for l in open(CHAIN / "meta.txt"))
    law = ts.Law(r_c=6.84e-5)
    nu_p = np.load(CHAIN / "clean_plateau.npy").astype(float)
    o = ts.point_at(nu_p, [float(meta["nu_k"])], law, 4000.0)
    assert o["R_xy"] == pytest.approx(1 / float(meta["nu_k"]), rel=3e-4)
    nu_d = np.load(CHAIN / "clean_drude.npy").astype(float)
    o = ts.point_at(nu_d, [float(meta["nu_k"])], law, 4000.0)
    assert o["R_xy"] == pytest.approx(1 / float(meta["nu_bar_drude"]), rel=3e-4)   # B/(n e) in R_K
