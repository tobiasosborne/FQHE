import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.linalg import eigh

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src" / "xv-kubo-b"))

from landauer import HallBar, chain, strip_links, surface_green
from transport import (KuboSpectrum, Torus, born_drude, box_disorder, harper_bands,
                       periodic_links, tknn_gap, twist_cherns, twist_conductivity)


def test_harper_cubic_band_edges_and_magnetic_bloch_decomposition():
    p, q = 1, 3
    for kx, ky in [(0., 0.), (np.pi, np.pi / 3), (0.51, 2.71)]:
        e = harper_bands(p, q, kx, ky)
        poly = e**3 - 6 * e + 2 * np.cos(kx) + 2 * np.cos(3 * ky)
        np.testing.assert_allclose(poly, 0, atol=4e-14)
    exact_edges = [-1 - np.sqrt(3), -2, 1 - np.sqrt(3), np.sqrt(3) - 1, 2, 1 + np.sqrt(3)]
    np.testing.assert_allclose(np.sort(np.r_[harper_bands(p, q, 0, 0),
                                             harper_bands(p, q, np.pi, np.pi / 3)]), exact_edges)
    nx, ny = 6, 9
    for p, q in [(1, 3), (-1, 3)]:
        torus = Torus(np.zeros((nx, ny)), p / q)
        tx, ty = .8, -.3
        direct = np.linalg.eigvalsh(torus.matrices((tx, ty), velocities=False))
        bloch = np.sort(np.concatenate([harper_bands(p, q, (2*np.pi*i + tx)/(nx//q),
                                                    (2*np.pi*j + ty)/ny)
                                       for i in range(nx//q) for j in range(ny)]))
        np.testing.assert_allclose(direct, bloch, atol=3e-14)


@pytest.mark.parametrize("p,q,labels", [(1, 3, [1, -1]), (2, 5, [-2, 1, -1, 2])])
def test_tknn_chern_and_plateau(p, q, labels):
    nx, ny = q, 6
    n = nx * ny
    torus = Torus(np.zeros((nx, ny)), p / q)
    ranks = np.arange(1, q) * (n // q)
    cherns = twist_cherns(torus, ranks, mesh=15)
    np.testing.assert_array_equal([tknn_gap(p, q, r) for r in range(1, q)], labels)
    np.testing.assert_allclose([c.chern for c in cherns], labels, atol=1e-12)
    assert min(c.indirect_gap for c in cherns) > 0.1
    assert max(c.max_phase for c in cherns) < np.pi / 2
    ef = [(c.conduction_bottom + c.valence_top) / 2 for c in cherns]
    result, = twist_conductivity(torus, ef, .001, mesh=23)
    np.testing.assert_allclose(result[:, 2], -np.asarray(labels), atol=1e-3)
    assert max(result[:, 0]) < 4e-4


def test_random_flux_plaquette_constraints_and_current_derivative():
    shape = 4, 5
    onsite, noise = box_disorder(shape, 1.2, .07, 631)
    ax, ay = periodic_links(shape, 1 / 20, noise)
    curl = ax + np.roll(ay, -1, axis=0) - np.roll(ax, -1, axis=1) - ay
    expected = 2*np.pi*(1 / 20 + noise)
    np.testing.assert_allclose(np.exp(1j*curl), np.exp(1j*expected), atol=2e-15)
    strip = strip_links(shape, 1 / 20, noise[:-1, :-1])
    np.testing.assert_allclose(strip[:, :-1] * strip[:, 1:].conj(), np.exp(1j*expected[:-1, :-1]), atol=2e-15)
    torus = Torus(onsite, 1 / 20, noise)
    twist = np.array([.31, .87])
    h, vx, vy = torus.matrices(twist)
    for axis, velocity in enumerate((vx, vy)):
        shift = np.zeros(2)
        shift[axis] = 1e-5 * shape[axis]
        plus = torus.matrices(twist + shift, velocities=False)
        minus = torus.matrices(twist - shift, velocities=False)
        np.testing.assert_allclose((plus - minus) / 2e-5, velocity, atol=4e-11)
    np.testing.assert_allclose(np.linalg.eigvalsh(h),
                               np.linalg.eigvalsh(torus.matrices(twist, gauge="seam", velocities=False)), atol=1e-14)
    with pytest.raises(ValueError):
        Torus(onsite, 1 / 21, noise)
    with pytest.raises(ValueError):
        Torus(onsite, 1 / 20, noise + .01)


def test_trace_and_optical_sum_rules():
    onsite, noise = box_disorder((4, 5), 1.1, .06, 3)
    torus = Torus(onsite, 1 / 20, noise)
    twist = np.array([.37, .88])
    h, vx, vy = torus.matrices(twist)
    e, u = eigh(h)
    assert abs(e.sum() - onsite.sum()) < 2e-13
    assert abs(e @ e - (np.square(onsite).sum() + 4 * onsite.size)) < 2e-13
    for v in (vx, vy):
        np.testing.assert_allclose(np.square(abs(u.conj().T @ v @ u)).sum(), 2*onsite.size, atol=1e-13)
    # Finite-system optical sum, including the zero-frequency stiffness.
    rank = 6
    vx_e = u.conj().T @ vx @ u
    paramagnetic_weight = 2 * (abs(vx_e[:rank, rank:])**2 / (e[rank:] - e[:rank, None])).sum()
    only_x_hops = (torus.matrices(twist + [np.pi * torus.shape[0], 0], velocities=False) - h) / 2
    diamagnetic_weight = np.trace(u[:, :rank].conj().T @ only_x_hops @ u[:, :rank]).real
    def ground_energy(dx):
        theta = twist + [dx * torus.shape[0], 0]
        return np.linalg.eigvalsh(torus.matrices(theta, velocities=False))[:rank].sum()
    delta = 2e-3
    e0 = ground_energy(0)
    e1 = ground_energy(delta) + ground_energy(-delta)
    e2 = ground_energy(2*delta) + ground_energy(-2*delta)
    stiffness = (16*e1 - e2 - 30*e0) / (12*delta**2)
    assert abs(stiffness + paramagnetic_weight - diamagnetic_weight) < 1e-7


def test_bastin_analytic_hall_vs_direct_spectral_integral_and_onsager():
    onsite, noise = box_disorder((3, 4), 1.1, .06, 109)
    torus = Torus(onsite, 1/3, noise)
    h, vx, vy = torus.matrices((.3, .7))
    e, u = eigh(h)
    cross = ((u.conj().T @ vx @ u) * (u.conj().T @ vy @ u).conj()).imag
    eta = .12
    def integrand(energy):
        diff = energy - e
        spectral = eta / (diff**2 + eta**2)
        derivative = (eta**2 - diff**2) / (diff**2 + eta**2)**2
        return -4 / len(e) * (spectral @ cross @ derivative)
    spectrum = KuboSpectrum.from_matrices(h, vx, vy)
    for ef in (-1.6, -.2, 1.3, 50.):
        row, = spectrum.conductivity(ef, eta)
        landmarks = np.r_[-np.inf, -8., e[e < ef], ef]
        explicit = sum(quad(integrand, low, high, epsabs=1e-12)[0]
                       for low, high in zip(landmarks[:-1], landmarks[1:]))
        assert abs((row[2] - row[3])/2 - explicit) < 3e-10
    energies = [-1.6, -.2, 1.3]
    forward, = twist_conductivity(torus, energies, eta, mesh=4)
    reverse, = twist_conductivity(Torus(onsite, -1/3, -noise), energies, eta, mesh=4)
    np.testing.assert_allclose(forward, reverse[:, [0, 1, 3, 2]], atol=2e-13)
    zero = twist_cherns(Torus(onsite, 0), [4], mesh=5)[0]
    assert abs(zero.chern) < 1e-12


def test_surface_green_ballistic_modes_and_hall_bar():
    hopping, z = 1.3, -.65 + 1e-6j
    g = surface_green(z, np.zeros((1, 1)), np.array([[-hopping]]))[0, 0]
    exact = (z - 1j*np.sqrt(4*hopping**2-z**2))/(2*hopping**2)
    np.testing.assert_allclose(g, exact, atol=1e-12)
    width, ef = 12, -1.4
    open_modes = np.sum(abs(ef - np.linalg.eigvalsh(chain(width, 1.))) < 2)
    ballistic = HallBar(np.zeros((20, width)), 0).resistance(ef)
    assert abs(ballistic["g2"] - open_modes) < 8e-6
    for sign in (-1, 1):
        bar = HallBar(np.zeros((24, width)), sign/3, probe_centers=(6, 17))
        for ef in (-1.4, 1.4):
            resistance = bar.resistance(ef)
            assert abs(resistance["g2"] - 1) < 1e-6
            assert abs(resistance["rxy"] + sign*np.sign(ef)) < 0.004
            assert abs(resistance["rxx"]) < 0.004
            assert resistance["error"] < 2e-6
    # At the band centre there are degenerate modes and layer eigenvalues.
    bar = HallBar(np.zeros((30, 15)), 1/3, probe_centers=(7, 22))
    z = 1e-8j
    for contact in bar.contacts:
        g = surface_green(z, contact.onsite, contact.forward)
        eye = np.eye(len(g))
        dyson = z*eye - contact.onsite - contact.forward @ g @ contact.forward.conj().T
        np.testing.assert_allclose(dyson @ g, eye, atol=1e-10)
    two = bar.resistance(0.)
    assert abs(two["g2"] - round(two["g2"])) < 1e-4
    assert two["error"] < 1e-4


def test_disordered_landauer_reciprocity():
    onsite, flux = box_disorder((14, 8), 1., .07, 9)
    noise = flux[:-1, :-1]
    bar = HallBar(onsite, 1/3, noise, probe_centers=(4, 9))
    reverse = HallBar(onsite, -1/3, -noise, probe_centers=(4, 9))
    for ef in (-1.4, .11, 1.4):
        forward_scattering = bar.scattering(ef)
        reverse_scattering = reverse.scattering(ef)
        np.testing.assert_allclose(forward_scattering.transmission, reverse_scattering.transmission.T, atol=1e-9)
        assert forward_scattering.unitarity_error < 2e-5


def test_born_lattice_quadrature_recovers_parabolic_edge():
    ef, width, flux = -3.999, .11, .0001
    got, lifetime, dos, omega_tau = born_drude(ef, width, flux)
    np.testing.assert_allclose(dos, 1/(4*np.pi), rtol=2e-4)
    np.testing.assert_allclose(lifetime, 24/width**2, rtol=2e-4)
    np.testing.assert_allclose(omega_tau, 4*np.pi*flux*lifetime, rtol=2e-4)
    np.testing.assert_allclose(got, (ef + 4)*lifetime / (1 + omega_tau**2), rtol=2e-4)


def test_jackson_comparator_eigenbasis_trace_and_hall_sign():
    from match_route_b import bastin_fft, coefficients, greenwood, operators

    onsite, _ = box_disorder((3, 4), .6, 0, 631)
    flux, order = 1/3, 1024
    h, vx, vy, center, scale = operators(onsite, flux, dtype=np.complex128)
    e, u = eigh(h.toarray())
    theta_level = np.round(np.arccos(e[4]) * 2048 / np.pi) * np.pi / 2048
    energies = np.array([-1.35, 1.35, center + scale*np.cos(theta_level)])
    n = onsite.size
    # A complete site basis gives the exact trace for testing the estimator.
    basis = np.eye(n, dtype=complex)*np.sqrt(n)
    green = np.mean([greenwood(h, (vx, vy), v, energies, center, scale, [order])
                     for v in basis], axis=0)[0]
    fast = np.mean([bastin_fft(h, vx, vy, v, energies, center, scale, order,
                              return_directional=True)
                    for v in basis], axis=0)
    spectral = coefficients(energies, center, scale, order) @ np.cos(np.arange(order)[:, None]*np.arccos(e))
    currents = [u.conj().T @ v.toarray() @ u for v in (vx, vy)]
    weight = np.mean([abs(v)**2 for v in currents], axis=0)
    from_spectrum = (2*np.pi**2/n) * np.sum((spectral @ weight)*spectral, axis=1)
    from_spectrum_x = (2*np.pi**2/n) * np.sum((spectral @ abs(currents[0])**2)*spectral, axis=1)
    np.testing.assert_allclose(green, from_spectrum, rtol=2e-11, atol=1e-16)
    np.testing.assert_allclose(fast[0], from_spectrum, rtol=2e-11, atol=3e-11)
    np.testing.assert_allclose(fast[2], from_spectrum_x, rtol=2e-11, atol=3e-11)
    ed = KuboSpectrum.from_matrices(*Torus(onsite, flux).matrices()).conductivity(energies[:2], 1e-4)
    np.testing.assert_allclose(fast[1,:2], (ed[:,2] - ed[:,3])/2, atol=0.003)
    np.testing.assert_allclose(fast[3,:2], ed[:,2], atol=0.003)
