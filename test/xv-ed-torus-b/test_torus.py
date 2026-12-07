import sys
from fractions import Fraction
from itertools import combinations
from math import comb, gcd, pi, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import eval_laguerre, zeta

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src" / "xv-ed-torus-b"))
from torus import Cell, Profile, TorusED, coulomb, filled_pair_energy, parent, self_image


def _reference_density(cell, s, t):
    m = cell.flux
    shift = np.eye(m, k=1, dtype=complex)
    shift[-1, 0] = np.exp(1j * cell.theta_x)
    clock = np.diag(np.exp(1j * (2*pi*np.arange(m) - cell.theta_y)/m))
    return np.exp(-1j*pi*s*t/m) * np.linalg.matrix_power(shift, t) @ np.linalg.matrix_power(clock, s)


def _direct_two_particle(cell, ll, profile, channels=None):
    """Weyl matrices in a labelled tensor-product space, then antisymmetrise."""
    m = cell.flux
    pairs = list(combinations(range(m), 2))
    wedge = np.zeros((m*m, len(pairs)))
    for i, (a, b) in enumerate(pairs):
        wedge[a*m+b, i] = 1/sqrt(2)
        wedge[b*m+a, i] = -1/sqrt(2)
    dx, dy = 2*pi/cell.lx, 2*pi/cell.ly
    operator = np.zeros((m*m, m*m), dtype=complex)
    for s in range(-int(17/dx), int(17/dx)+1):
        for t in range(-int(17/dy), int(17/dy)+1):
            q2 = (s*dx)**2 + (t*dy)**2
            if channels is None:
                if q2 == 0:
                    continue
                weight = 2*pi/sqrt(q2) * profile(sqrt(q2)) * eval_laguerre(ll, q2/2)**2
            else:
                weight = 4*pi*sum(eval_laguerre(ch, q2) for ch in channels)
            if q2 >= 17**2:
                continue
            d = _reference_density(cell, s, t)
            operator += weight * np.exp(-q2/2) * np.kron(d, d.conj().T) / cell.area
    return wedge.T @ operator @ wedge


@pytest.mark.parametrize("m,ll,profile", [(7, 0, Profile()), (8, 2, Profile("square", 1.7)),
                                          (9, 1, Profile("fang-howard", 0.6))])
def test_two_particle_tensor_product(m, ll, profile):
    cell = Cell(m, 1.31, 0.71, -0.43)
    expected = _direct_two_particle(cell, ll, profile)
    levels = TorusED(coulomb(cell, ll, profile), 2).spectrum(100, full_zone=True)
    np.testing.assert_allclose([row[0] for row in levels], np.linalg.eigvalsh(expected), atol=3e-13, rtol=0)
    # Compare one-body twist operators separately, since spectra cancel twist phases.
    for s, t in [(1, 2), (-3, -m-2), (m+1, 2*m+3)]:
        np.testing.assert_allclose(cell.density(s, t), _reference_density(cell, s, t), atol=2e-13)


@pytest.mark.parametrize("n,m,channels,zeros", [(3, 9, (1,), 3), (4, 12, (1,), 3),
                                                (3, 15, (1, 3), 5)])
def test_exact_laughlin_parent(n, m, channels, zeros):
    cell = Cell(m, 1.15, 0.31, -1.6)
    solver = TorusED(parent(cell, channels), n)
    spectrum = np.array([row[0] for row in solver.spectrum(4, full_zone=True)])
    assert np.max(np.abs(spectrum[:zeros])) < 2e-13
    assert spectrum[zeros] > 0.05
    reduced = solver.spectrum(2)
    assert len([row for row in reduced if abs(row[0]) < 2e-13]) == 1
    assert reduced[1][0] == pytest.approx(spectrum[zeros], abs=2e-13)


def test_parent_two_particle_and_contact_zero():
    cell = Cell(9, 0.84, 0.7, -0.4)
    exact = _direct_two_particle(cell, 0, Profile(), (1,))
    actual = TorusED(parent(cell), 2).spectrum(100, full_zone=True)
    np.testing.assert_allclose([row[0] for row in actual], np.linalg.eigvalsh(exact), atol=2e-13)
    assert max(abs(row[0]) for row in TorusED(parent(cell, (0,)), 2).spectrum(100, True)) < 2e-13


def _translation_trace_count(m, n, kx, ky):
    """Trace of the character projector using permutations of occupied indices."""
    g = gcd(m, n)
    count = 0j
    for occ in combinations(range(m), n):
        if sum(occ) % m != ky:
            continue
        for power in range(g):
            shifted = [(j + power*m//g) % m for j in occ]
            if tuple(sorted(shifted)) == occ:
                inversions = sum(a > b for a, b in combinations(shifted, 2))
                count += (-1)**inversions * np.exp(-2j*pi*kx*power/g) / g
    return count


@pytest.mark.parametrize("n,m", [(0, 7), (3, 9), (4, 8), (4, 10), (6, 6)])
def test_momentum_sector_count(n, m):
    solver = TorusED(coulomb(Cell(m)), n)
    total = 0
    for ky in range(m):
        section = solver.basis.slice(ky)
        for kx in range(gcd(m, n)):
            actual = len(section.active(kx))
            assert abs(actual - _translation_trace_count(m, n, kx, ky)) < 1e-12
            total += actual
    assert total == comb(m, n)


def test_com_and_particle_hole_symmetries():
    interaction = coulomb(Cell(12, 1.26, 1.5, 0.62), 1, Profile("square", 2))
    n, m = 4, 12
    solver = TorusED(interaction, n)
    spectra = {}
    for ky in range(m):
        section = solver.basis.slice(ky)
        for kx in range(gcd(n, m)):
            matrix = solver.block(section, kx).toarray()
            np.testing.assert_allclose(matrix, matrix.conj().T, atol=3e-15, rtol=0)
            spectra[kx, ky] = np.linalg.eigvalsh(matrix)
    for (kx, ky), values in spectra.items():
        np.testing.assert_allclose(values, spectra[kx, (ky+n) % m], atol=2e-13, rtol=0)
    expected = sorted(np.concatenate(list(spectra.values())))
    hole = TorusED(interaction, m-n).spectrum(200, full_zone=True)
    shift = (m-2*n) * filled_pair_energy(interaction) / m
    np.testing.assert_allclose([row[0] - shift for row in hole], expected, atol=2e-13, rtol=0)
    rotated = TorusED(coulomb(Cell(m, 1/1.26), 1, Profile("square", 2)), n)
    np.testing.assert_allclose([row[0] for row in rotated.spectrum(200, True)], expected,
                               atol=2e-13, rtol=0)


@pytest.mark.parametrize("profile,upper", [(Profile("square", 2), 1),
                                            (Profile("fang-howard", 0.55), np.inf)])
def test_thickness_form_factor(profile, upper):
    for q in (0, 1e-9, 0.004, 1.2, 20):
        if profile.kind == "square":
            def integrand(separation):
                overlap = quad(lambda z: 2 * (1-np.cos(2*pi*z)) *
                               (1-np.cos(2*pi*(z+separation))), 0, 1-separation)[0]
                return overlap * np.exp(-q*profile.scale*separation)
        else:
            def integrand(separation):
                overlap = quad(lambda z: z*z*(z+separation)**2 *
                               np.exp(-2*z-separation)/2, 0, np.inf, epsabs=1e-14)[0]
                return overlap * np.exp(-q*profile.scale*separation)
        expected = quad(integrand, 0, upper, epsabs=1e-12)[0]
        assert profile(q) == pytest.approx(expected, abs=1e-12)


def test_ewald_and_high_level_cutoff():
    cell = Cell(5)
    square_epstein = zeta(0.5) * quad(lambda u: 1/np.cosh(u*u), 0, 8)[0] * 4/sqrt(pi)
    assert self_image(cell) * cell.lx == pytest.approx(square_epstein, abs=3e-13)
    for profile in (Profile(), Profile("square", 2), Profile("fang-howard", 0.6)):
        rectangular = Cell(6, 1.4)
        assert self_image(rectangular, profile, 0.33) == pytest.approx(
            self_image(rectangular, profile, 0.64), abs=3e-13)
    for ll in (20, 40):
        automatic = coulomb(cell, ll)
        np.testing.assert_allclose(automatic.table, coulomb(cell, ll, qmax=34).table,
                                   atol=2e-13, rtol=0)
        assert np.max(np.abs(automatic.table - coulomb(cell, ll, qmax=13).table)) > 1e-5


def test_filled_shell_and_custom_interaction():
    m = 7
    cell = Cell(m, 1.65, 0.3, 0.8)
    profile = Profile("square", 1.3)
    built_in = coulomb(cell, 2, profile)
    custom = coulomb(cell, 2, lambda q: profile(q), qmax=25, image=built_in.image)
    np.testing.assert_allclose(custom.table, built_in.table, atol=3e-14, rtol=0)
    total = 0.0
    for s in range(-25, 26):
        for t in range(-25, 26):
            q = np.hypot(2*pi*s/cell.lx, 2*pi*t/cell.ly)
            if q == 0:
                continue
            trace_squared = m*m if (s % m == 0 and t % m == 0) else 0
            kernel = 2*pi/q * profile(q) * eval_laguerre(2, q*q/2)**2 * np.exp(-q*q/2)
            total += kernel * (trace_squared - m) / (2*cell.area)
    eig = TorusED(built_in, m).spectrum(1)[0][0]
    assert eig == pytest.approx(total, abs=2e-13)
    assert built_in.absolute_energy(eig, m) == pytest.approx(total + m*custom.image/2, abs=2e-13)


def test_fixed_flux_jump_and_model_fit():
    from extrapolate import fit, point_defect_coefficient
    from scan import triplet

    row = triplet(Fraction(1, 3), 4, 1.2, 0, Profile("square", 1.1), 0.7, -0.2)
    exact = row["pair_plus"] + row["pair_minus"] - 2*row["pair_parent"]
    assert row["delta_mu"] == pytest.approx(exact, abs=3e-15)
    assert row["delta_mu_over_D"] == pytest.approx(exact / 3, abs=3e-15)
    coefficient = point_defect_coefficient(Fraction(1, 3), 1.2)
    reflected = point_defect_coefficient(Fraction(1, 3), 1/1.2)
    assert coefficient < 0
    assert coefficient == pytest.approx(reflected, abs=3e-12)
    n = np.arange(4, 10)
    y = 0.09 + coefficient/np.sqrt(n) + 0.123/n
    params, rmse, stderr = fit(n, y, (0, 1), coefficient)
    np.testing.assert_allclose(params, [0.09, 0.123], atol=2e-15)
    assert max(rmse, stderr) < 1e-14


def test_fixed_n_flux_jump():
    from extrapolate import point_defect_shift
    from scan import flux_triplet

    f, n, aspect = Fraction(2, 5), 2, 1.2
    row = flux_triplet(f, n, aspect, 0, Profile())
    assert (row["flux_minus"], row["flux"], row["flux_plus"]) == (4, 5, 6)
    totals = []
    for flux in (4, 5, 6):
        interaction = coulomb(Cell(flux, aspect))
        pair = TorusED(interaction, n).spectrum(1, full_zone=True)[0][0]
        totals.append(pair + n*interaction.image/2)
    expected = (totals[0] + totals[2] - 2*totals[1])/2
    assert row["delta_flux_over_p"] == pytest.approx(expected, abs=2e-14)
    pair_difference = (row["pair_minus"] + row["pair_plus"] - 2*row["pair_parent"])/2
    assert abs(expected - pair_difference) > 1e-4
    # One Laughlin defect per side has only the independently evaluated self images.
    expected_shift = (self_image(Cell(8, aspect)) + self_image(Cell(10, aspect))) / 18
    assert point_defect_shift(Fraction(1, 3), aspect, 1, 8, 10) == pytest.approx(
        expected_shift, abs=2e-14)


def test_competing_cells_at_zero_torus_shift():
    from extrapolate import ROUND_ONE_CELLS, TripletPoint

    def flags(filling, n, flux, estimator="fixed_flux"):
        return TripletPoint(Fraction(filling), n, flux, estimator, 0).alias_flags()

    assert flags("2/5", 4, 10) == (Fraction(3, 10), Fraction(1, 2))
    assert flags("2/5", 6, 15) == (Fraction(1, 3), None)
    assert flags("2/5", 8, 20) == (None, None)
    assert flags("1/3", 3, 9) == (Fraction(2, 9), Fraction(4, 9))
    assert flags("1/3", 5, 15) == (None, Fraction(2, 5))
    assert flags("2/3", 10, 15) == (Fraction(3, 5), None)
    assert flags("2/5", 6, 15, "fixed_N") == (Fraction(3, 7), Fraction(3, 8))
    assert flags("2/5", 10, 25, "fixed_N") == (None, Fraction(5, 13))
    point = TripletPoint(Fraction(1, 3), 8, 24, "fixed_flux", 0)
    assert point.alias_flags() == (None, Fraction(3, 8))
    assert point.alias_flags(ROUND_ONE_CELLS) == (None, None)


def test_triplet_rejects_degenerate_reduced_ground_level(monkeypatch):
    import scan

    monkeypatch.setattr(scan, "low_levels", lambda *_: ((-1.0, -1.0), 0.0))
    with pytest.raises(RuntimeError, match="non-unique reduced ground level"):
        scan.triplet(Fraction(1, 3), 3, 1.0, 0, Profile())
