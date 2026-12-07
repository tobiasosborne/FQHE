import sys
import warnings
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'src' / 'xv-tr-local-b'))

from benchmarks import (
    DRIVES, as_conductivity, bar, chessboard, circle, field_reversed, graded_chessboard_mesh,
    gradient_strip, homogenized, phase_field, screened_filling, square_readouts, unit_square,
)
from square_exact import square_voltages
from transport import constant, contact_mesh, corner_contacts, edge_contacts, electrodes, rectangle


def test_metal_hall_bar_matches_dictionary_in_interior():
    small = bar(24, .3, .8)
    assert_allclose(small, (.6, .8), rtol=0, atol=1.5e-5)
    assert_allclose(bar(24, .3, .8, length=16), (.6, .8), rtol=0, atol=1e-11)


def test_linear_gradient_two_edges_and_field_reversal():
    r, p, g = .01, .8, .1
    high = 2 * g / -np.expm1(-g / r)
    low = high * np.exp(-g / r)
    exact = (high, low, 1.)
    coarse = gradient_strip(16, r, p, g)
    fine = gradient_strip(64, r, p, g)
    assert_allclose(fine, (high, low, 1.), rtol=0, atol=2e-7)
    assert np.linalg.norm(np.array(fine) - exact) < np.linalg.norm(np.array(coarse) - exact) / 10
    assert_allclose(gradient_strip(64, r, -p, -g), (fine[1], fine[0], -fine[2]), atol=2e-12, rtol=0)


def test_current_layer_warning_uses_mesh_width_in_drift_direction():
    contacts = corner_contacts(1, .125)

    def field(x, y):
        return as_conductivity(.001, 1 + .1 * x)

    coarse = contact_mesh(1, 1, 8, 8, contacts)
    with pytest.warns(RuntimeWarning) as coarse_warnings:
        coarse_result = electrodes(coarse, field, contacts, DRIVES)
    assert coarse_result.warning_ratio == pytest.approx(12.5)
    assert any('12.5 exceeds 1' in str(warning.message) for warning in coarse_warnings)

    fine = contact_mesh(1, 1, 8, 128, contacts)
    with pytest.warns(RuntimeWarning, match='values exceed the Dirichlet range') as fine_warnings:
        fine_result = electrodes(fine, field, contacts, DRIVES)
    assert fine_result.warning_ratio == pytest.approx(.78125)
    assert len(fine_warnings) == 1


def test_stream_overshoot_warns_on_aligned_pixel_step():
    contacts = corner_contacts(1, .125)
    mesh = contact_mesh(1, 1, 8, 8, contacts)

    def field(x, y):
        return as_conductivity(.001, np.where(x < .5, 1., 1.1))

    with pytest.warns(RuntimeWarning, match='values exceed the Dirichlet range'):
        result = electrodes(mesh, field, contacts, DRIVES)

    assert result.warning_ratio == 0
    assert result.stream_overshoot is True

    with warnings.catch_warnings():
        warnings.simplefilter('error', RuntimeWarning)
        uniform_result = electrodes(mesh, constant(1., 0.), contacts, DRIVES)
    assert uniform_result.stream_overshoot is False


def test_zero_field_vdp_finite_contact_and_point_limit():
    point_contacts = corner_contacts(1, .001)
    exact = square_readouts(square_voltages(1, point_contacts, DRIVES, 1., 0.))
    assert_allclose(np.exp(-np.pi * np.array(exact[:2])).sum(), 1, rtol=0, atol=5e-12)
    assert_allclose(exact[2:], 0, rtol=0, atol=5e-12)
    contacts = corner_contacts(1, .04)
    finite = square_readouts(square_voltages(1, contacts, DRIVES, 1., 0.))
    coarse, _ = unit_square(constant(1., 0.), contacts, 32)
    fine, _ = unit_square(constant(1., 0.), contacts, 128)
    assert_allclose(fine, finite, rtol=0, atol=4e-5)
    assert np.linalg.norm(fine - finite) < np.linalg.norm(coarse - finite) / 5


def test_hall_point_limit_and_mesh_convergence_with_metal_contacts():
    tiny = edge_contacts(1, 1e-5)
    exact = square_readouts(square_voltages(1, tiny, DRIVES, .5, -1.))
    assert_allclose(exact[2:], [.8, -.8], rtol=0, atol=6e-6)
    contacts = corner_contacts(1, .04)
    finite = square_readouts(square_voltages(1, contacts, DRIVES, .5, -1.))
    coarse, _ = unit_square(constant(.5, -1.), contacts, 32)
    fine, _ = unit_square(constant(.5, -1.), contacts, 128)
    assert_allclose(fine, finite, rtol=0, atol=1.5e-4)
    assert np.linalg.norm(fine - finite) < np.linalg.norm(coarse - finite) / 2


def test_stabilized_plateau_resolves_small_longitudinal_voltage():
    contacts = corner_contacts(1, .04)
    exact = square_readouts(square_voltages(1, contacts, DRIVES, 1e-7, -1.))
    reading, stream = unit_square(constant(1e-7, -1.), contacts, 64, stabilize=True)
    assert_allclose(reading[:2], exact[:2], rtol=5e-4, atol=5e-13)
    assert_allclose(reading[2:], exact[2:], rtol=0, atol=3e-10)
    assert stream[:, :3].min() >= -1 - 1e-12
    assert stream[:, :3].max() <= 1e-12

    # A nonuniform dissipation map at constant quantized Hall resistivity.
    def field(x, y):
        r = 1e-7 * (1 + x + y)
        return r / (1 + r**2), -1 / (1 + r**2)

    nonuniform, stream = unit_square(field, contacts, 64, stabilize=True)
    assert_allclose(nonuniform[2:], [1., -1.], rtol=0, atol=3e-9)
    assert np.all((0 < nonuniform[:2]) & (nonuniform[:2] < 1e-7))
    assert stream[:, :3].min() >= -1 - 1e-12
    assert stream[:, :3].max() <= 1e-12


def test_dykhne_scalar_and_hall_checkerboards():
    coarse = rectangle(1, 1, 32, 32)
    fine = rectangle(1, 1, 128, 128)
    scalar = phase_field(((1., 0), (9., 0)), chessboard)
    assert_allclose(homogenized(graded_chessboard_mesh(128), scalar), (3., 0.), rtol=0, atol=.02)
    phases = ((.8, -1.), (1.2, -1 / 3))
    checkerboard = phase_field(phases, chessboard)
    exact = (np.sqrt(.8 * 1.2 * (1 + (1 / 3)**2)), -11 / 15)
    assert_allclose(homogenized(fine, checkerboard), exact, rtol=0, atol=2e-4)
    assert np.linalg.norm(np.array(homogenized(fine, checkerboard)) - exact) < (
        np.linalg.norm(np.array(homogenized(coarse, checkerboard)) - exact) / 5
    )


def test_finite_loss_semicircle_away_from_self_dual_fraction():
    phases = ((.8, -1.), (1.2, -1 / 3))
    field = phase_field(phases, lambda x, y: (abs(x - .5) < .25) & (abs(y - .5) < .25))
    center, radius = circle(phases)
    s, hall = homogenized(rectangle(1, 1, 64, 64), field)
    assert_allclose(s**2 + (hall - center)**2, radius**2, rtol=0, atol=4e-4)


def test_onsager_and_odd_hall_on_a_realization_without_square_symmetry():
    contacts = corner_contacts(1, .04)
    field = screened_filling()
    plus, _ = unit_square(field, contacts, 48, stabilize=True)
    minus, _ = unit_square(field_reversed(field), contacts, 48, stabilize=True)
    assert_allclose(plus[2:], minus[2:][::-1], rtol=0, atol=2e-11)
    assert abs(plus[2] + minus[2]) > 1e-3
