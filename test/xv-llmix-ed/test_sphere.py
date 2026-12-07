import sys
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.linalg import expm
from scipy.special import beta, eval_jacobi, roots_jacobi, roots_legendre, sph_harm_y

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src/xv-llmix-ed"))

from sphere import (Orbitals, antisymmetric_channels, coulomb_pairs, lift_pairs,
                    lift_small, ll_moment, lll_pairs, lowest, lowest_from_lll, raising, sector)
from perturbation import sphere_pair_coefficients, sphere_three_body
from bounds import bound_operator, pair_data
from planar_pair import exact_singlet_slope, radial_check


def lll(flux, n, momentum=0):
    orbitals = Orbitals(flux, 0)
    states, _ = sector(orbitals, n, momentum)
    pairs, matrix = lll_pairs(flux, {l: ll_moment(flux, l, 1)
                                     for l in antisymmetric_channels(flux)})
    return lift_pairs(states, pairs, matrix, len(orbitals.levels)).toarray()


def test_lll_and_particle_hole():
    orbitals = Orbitals(6, 0)
    pairs, values, _ = coulomb_pairs(orbitals)
    states, _ = sector(orbitals, 2, 0)
    pair = lift_pairs(states, pairs, values, len(orbitals.levels)).toarray()
    pair_reference = lll(6, 2)
    np.testing.assert_allclose(pair, pair_reference, rtol=0, atol=2e-13)
    filled = lll(6, 7)[0,0]
    analytic = 7**2*(2-beta(0.5, 7))/(4*orbitals.radius)
    np.testing.assert_allclose(filled, analytic, rtol=0, atol=2e-13)
    particle_hole_errors = []
    for m in (0, 4, 8, 12):
        particle = np.linalg.eigvalsh(lll(6, 3, m))
        hole = np.linalg.eigvalsh(lll(6, 4, -m))
        np.testing.assert_allclose(hole-particle, filled/7, rtol=0, atol=2e-13)
        particle_hole_errors.append(np.max(np.abs(hole-particle-filled/7)))
    print("LLL pair, fill, PH:", np.max(abs(pair-pair_reference)),
          filled-analytic, max(particle_hole_errors))


def test_two_particle_exact_and_rotations():
    flux = 1
    orbitals = Orbitals(flux, 6)
    pairs, values, _ = coulomb_pairs(orbitals)
    count = len(orbitals.levels)
    states, kinetic = sector(orbitals, 2, 0)
    higher, _ = sector(orbitals, 2, 2)
    matrix = lift_pairs(states, pairs, values, count)
    higher_matrix = lift_pairs(higher, pairs, values, count)
    angular_raise = raising(orbitals, states, higher)
    commutator = (angular_raise @ matrix - higher_matrix @ angular_raise).toarray()
    assert np.max(np.abs(commutator)) < 3e-10
    l_squared = (angular_raise.T @ angular_raise).toarray()
    angular, vectors = np.linalg.eigh(l_squared)
    scalar = vectors[:, abs(angular) < 1e-10]
    # In the L=0 sector both particles have the same LL. The radial functions
    # are orthonormal Jacobi polynomials with the measure p**flux dp.
    x, w = roots_jacobi(orbitals.top+1, 0, flux-0.5)
    lls = np.arange(orbitals.top+1)
    jacobi = np.array([eval_jacobi(n, 0, flux, x)*np.sqrt(2*n+flux+1) for n in lls])
    radial = ((jacobi*w) @ jacobi.T)/(2*orbitals.radius*2**(flux+0.5))
    kappa = np.sqrt((flux+0.5)*(flux+1.5)/(flux/2))
    projected = scalar.T @ (matrix.toarray() + np.diag(kinetic/kappa)) @ scalar
    reference = radial + np.diag(2*orbitals.kinetic(lls)/kappa)
    energy = np.linalg.eigvalsh(projected)
    reference_energy = np.linalg.eigvalsh(reference)
    np.testing.assert_allclose(energy, reference_energy, rtol=0, atol=4e-11)
    exact = (flux+1.5)/(flux*kappa)
    assert 0 < energy[0]-exact < 2e-4
    print("L+ residual, Jacobi spectrum, exact two-particle offset:",
          np.max(abs(commutator)), np.max(abs(energy-reference_energy)), energy[0]-exact)


def test_coulomb_matrix_element_between_landau_levels():
    orbitals = Orbitals(6, 2)
    q = orbitals.flux // 2
    pairs, values, _ = coulomb_pairs(orbitals)
    bra = ((1, -2), (2, 2))
    ket = ((0, -1), (1, 1))
    indices = {(n, m // 2): i for i, (n, m) in
               enumerate(zip(orbitals.levels, orbitals.momenta))}
    pair_rows = {tuple(pair): i for i, pair in enumerate(pairs[0])}
    row, col = (pair_rows[tuple(indices[orb] for orb in pair)] for pair in (bra, ket))

    # Integrate the monopole harmonics obtained from exp(-i theta J_y).
    # The azimuthal integral fixes h and contributes 2*pi in each density.
    # At phi=0 the spherical harmonic and its conjugate have the same value.
    x, weights = roots_legendre(24)
    theta = np.arccos(x)
    radial = {}
    for n, m in (*bra, *ket):
        ell = q+n
        projections = np.arange(-ell, ell)
        ladder = np.diag(np.sqrt((ell-projections)*(ell+projections+1)), k=-1)
        rotation = (ladder.T-ladder)/2
        radial[n, m] = np.sqrt((2*ell+1)/(4*np.pi)) * np.array([
            expm(angle*rotation)[m+ell, q+ell] for angle in theta])

    def product_element(c, d):
        a, b = bra
        h = a[1]-c[1]
        k_max = 2*q+min(a[0]+c[0], b[0]+d[0])
        result = 0.
        for k in range(abs(h), k_max+1):
            harmonic = sph_harm_y(k, h, theta, 0).real
            left = np.dot(weights, radial[a]*harmonic*radial[c])
            right = np.dot(weights, radial[b]*harmonic*radial[d])
            result += 4*np.pi/(2*k+1) * (2*np.pi)**2 * left*right
        return result/orbitals.radius

    reference = product_element(*ket) - product_element(*reversed(ket))
    assert abs(reference) > 1e-3
    np.testing.assert_allclose(values[0][row, col], reference, rtol=0, atol=2e-13)
    print("inter-LL matrix element and quadrature error:", reference,
          abs(values[0][row, col]-reference))


def test_lll_limit_and_one_particle():
    orbitals = Orbitals(3, 2)
    states, kinetic = sector(orbitals, 1, 1)
    assert len(states) == orbitals.top + 1
    assert np.array_equal(kinetic, orbitals.kinetic(np.arange(orbitals.top+1)))

    orbitals = Orbitals(6, 2)
    pairs, values, _ = coulomb_pairs(orbitals)
    states, kinetic = sector(orbitals, 3, 0)
    matrix = lift_pairs(states, pairs, values, len(orbitals.levels))
    unperturbed = np.linalg.eigvalsh(lll(6, 3))
    np.testing.assert_allclose(matrix[kinetic == 0][:,kinetic == 0].toarray(),
                               lll(6, 3), rtol=0, atol=2e-13)
    for kappa in (2e-3, 1e-3):
        ham = matrix + sparse.diags(kinetic/kappa)
        eig, _ = lowest(ham, len(unperturbed))
        assert np.max(np.abs(eig-unperturbed)) < 0.1*kappa
        block_eig, _ = lowest_from_lll(ham, kinetic, 2)
        np.testing.assert_allclose(block_eig, eig[:2], rtol=0, atol=2e-11)
        print(f"LLL limit at kappa={kappa}:", np.max(abs(eig-unperturbed)))


def test_normal_ordered_sphere_coefficients():
    orbitals = Orbitals(6, 2)
    pairs, values, _ = coulomb_pairs(orbitals)
    pair, singles, _ = sphere_pair_coefficients(6, 2)
    pair_groups, pair_values = lll_pairs(6, pair)
    triple_groups, triple_values = sphere_three_body(6, 2, singles)
    maximum_residual = 0.
    for n in (2, 3, 4):
        for m in (0, 4):
            states, kinetic = sector(orbitals, n, m)
            direct = lift_pairs(states, pairs, values, len(orbitals.levels))
            mixed = direct[kinetic > 0][:,kinetic == 0].toarray()
            wanted = -(mixed.T/kinetic[kinetic > 0]) @ mixed
            active = states[kinetic == 0]
            got = lift_small(active, pair_groups, pair_values)
            if n >= 3:
                got += lift_small(active, triple_groups, triple_values)
            np.testing.assert_allclose(got, wanted, rtol=0, atol=1e-12)
            maximum_residual = max(maximum_residual, np.max(abs(got-wanted)))
    print("normal-ordered kernel:", maximum_residual)


def test_finite_kappa_enclosure():
    flux, kappa = 6, 0.75
    small, large = Orbitals(flux, 2), Orbitals(flux, 3)
    pairs, coulomb, _ = coulomb_pairs(small)
    larger_pairs, larger_coulomb, _ = coulomb_pairs(large)
    for n in (2, 3):
        states, kinetic = sector(small, n, 0)
        larger_states, larger_kinetic = sector(large, n, 0)
        matrix = (lift_pairs(states, pairs, coulomb, len(small.levels))
                  + sparse.diags(kinetic/kappa))
        large_matrix = (lift_pairs(larger_states, larger_pairs, larger_coulomb, len(large.levels))
                        + sparse.diags(larger_kinetic/kappa))
        upper, _ = lowest(matrix, 2)
        intermediate, _ = lowest(large_matrix, 2)
        bound = bound_operator(pair_data(small, 9), pairs, small, n, kappa, upper[1])
        correction = lift_pairs(states, pairs, bound, len(small.levels))
        lower, _ = lowest(matrix-correction, 2)
        assert np.all(lower < intermediate)
        assert np.all(intermediate < upper)


def test_opposite_spin_pair():
    exact = exact_singlet_slope()
    for top in (16, 32):
        slope, tail, fitted, bare = radial_check(0, top)
        assert slope-tail < exact < slope
        assert abs(bare-np.sqrt(np.pi)/2) < 1e-13
        assert abs(fitted-slope) < 4e-8
