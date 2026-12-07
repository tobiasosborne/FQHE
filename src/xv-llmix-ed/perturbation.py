"""Connected sphere coefficients and a specified map of the planar coefficients."""

import csv
from itertools import combinations
from math import comb, factorial, sqrt

import numpy as np
from numba import njit
from scipy.linalg import null_space

from sphere import (Orbitals, antisymmetric_channels, cg, groups, lift_small, ll_moment,
                    lll_pairs, phase, raising, six_j, three_j)


@njit
def coupled_vertex(flux, a, b, angular):
    """Wooten–Macek Eq. (9), outgoing LLs a,b, incoming LLL."""
    return coupled_ordered(flux, a, b, 0, 0, angular, False)


@njit
def coupled_ordered(flux, a, b, c, d, angular, squared):
    ell_a, ell_b = flux+2*a, flux+2*b
    ell_c, ell_d = flux+2*c, flux+2*d
    result = 0.
    harmonic = 0.
    for k in range(min(flux+a+c, flux+b+d)+1):
        if k:
            harmonic += 1./k
        if k < max(abs(a-c),abs(b-d)):
            continue
        multipole = -(2*k+1)*harmonic/flux if squared else 1./sqrt(flux/2)
        result += (multipole * six_j(2*angular, ell_b, ell_a, 2*k, ell_c, ell_d)
                   * three_j(ell_a, 2*k, ell_c, -flux, 0, flux)
                   * three_j(ell_b, 2*k, ell_d, -flux, 0, flux))
    return phase(angular+b+d-flux) * sqrt((ell_a+1)*(ell_b+1)*(ell_c+1)*(ell_d+1)) * result


@njit
def coupled_antisym(flux, a, b, c, d, angular, squared):
    direct = coupled_ordered(flux, a, b, c, d, angular, squared)
    exchange = coupled_ordered(flux, a, b, d, c, angular, squared)
    return (direct-phase(flux+c+d-angular)*exchange)/sqrt((1+(a == b))*(1+(c == d)))


def sphere_pair_coefficients(flux, top, angular_channels=None):
    orbitals = Orbitals(flux, top)
    slopes, singles, tails = {}, {}, {}
    if angular_channels is None:
        angular_channels = antisymmetric_channels(flux)
    for angular in angular_channels:
        slope = single = 0.
        used_norm = ll_moment(flux, angular, 1)**2
        for b in range(1, top+1):
            for a in range(max(0, b-angular), b+1):
                amp = coupled_vertex(flux, a, b, angular)
                weight = (2 if a != b else 1)*amp**2
                correction = weight/(orbitals.kinetic(a) + orbitals.kinetic(b))
                slope -= correction
                if a == 0:
                    single -= correction
                used_norm += weight
        missing_norm = max(0., ll_moment(flux, angular, 2) - used_norm)
        first = orbitals.kinetic(top+1) + orbitals.kinetic(max(0, top+1-angular))
        slopes[angular], singles[angular] = slope, single
        tails[angular] = missing_norm/first
    return slopes, singles, tails


def single_excitation_vertices(flux, top, initial_pairs=None):
    orbitals = Orbitals(flux, min(top, flux-1))
    momenta = orbitals.momenta
    lll_size = flux+1
    if initial_pairs is None:
        initial_pairs = tuple(combinations(range(lll_size), 2))
    minimum_m = min(abs(momenta[a]+momenta[b]) for a,b in initial_pairs)
    vertices = {}
    for angular in antisymmetric_channels(flux):
        if 2*angular < minimum_m:
            continue
        vertices[angular] = [sqrt(2.)*coupled_vertex(flux, 0, n, angular)
                             for n in range(1, orbitals.top+1)]
    for a, b in initial_pairs:
        momentum = momenta[a]+momenta[b]
        angular = [l for l in vertices if 2*l >= abs(momentum)]
        initial = [sqrt(2.)*cg(flux, flux, 2*l, momenta[a], momenta[b]) for l in angular]
        terms = []
        for n in range(1, orbitals.top+1):
            ell = flux+2*n
            start = n*(flux+n)
            for c in range(lll_size):
                md = momentum-momenta[c]
                if abs(md) > ell:
                    continue
                d = start+(md+ell)//2
                value = sum(weight*vertices[l][n-1] * cg(flux, flux+2*n, 2*l,
                            momenta[c], momenta[d]) for l, weight in zip(angular, initial))
                terms.append((c, d, value, orbitals.kinetic(n)))
        yield (a,b), terms


def single_triple_kernel(states, coefficient):
    intermediate = {}
    for j, state in enumerate(states):
        for i, position in combinations(range(3), 2):
            a, b = state[i], state[position]
            spectator = state[3-i-position]
            for c,d,value,kinetic in coefficient[(a,b)]:
                if c != spectator and value != 0.:
                    dest = tuple(sorted((c,d,spectator)))
                    amplitudes = intermediate.setdefault(dest, np.zeros(len(states)))
                    sign = phase(i+position-1 + (spectator < c))
                    amplitudes[j] += sign * value/sqrt(kinetic)
    cross = np.asarray(list(intermediate.values())).reshape(-1, len(states))
    return -cross.T @ cross


def sphere_three_body(flux, top, singles):
    orbitals = Orbitals(flux, 0)
    triples = groups(orbitals.momenta, 3)
    coefficient = dict(single_excitation_vertices(flux, top))
    pairs, disconnected = lll_pairs(flux, singles)
    matrices = {}
    for m, states in triples.items():
        matrices[m] = single_triple_kernel(states, coefficient) - lift_small(states, pairs, disconnected)
    return triples, matrices


def plane_coefficients(filename):
    pairs, bounds, triples = {}, {}, {}
    with open(filename, newline="") as stream:
        for row in csv.DictReader(stream):
            m = int(row["m"])
            if row["kind"] == "pair":
                pairs[m] = float(row["value"])
                bounds[m] = float(row["tail_bound"])
            elif row["kind"] == "triple":
                record = triples.setdefault(m, {"values": {}, "basis": {}, "tail": 0.})
                record["values"][int(row["i"]), int(row["j"])] = float(row["value"])
                record["tail"] = float(row["tail_bound"])
            elif row["kind"] == "basis":
                triples[m]["basis"][int(row["i"]), int(row["j"])] = float(row["value"])
    return pairs, bounds, triples


def multiply_linear(polynomial, coefficients):
    result = {}
    for powers, value in polynomial.items():
        for i, coefficient in enumerate(coefficients):
            dest = tuple(p+int(j == i) for j,p in enumerate(powers))
            result[dest] = result.get(dest, 0.) + value*coefficient
    return result


def planar_components(m, relative_basis, states, flux):
    """Bargmann overlaps after converting exact sphere highest weights to polynomials."""
    degree = len(relative_basis)-1
    assert degree == m
    monomials = {}
    a = np.asarray([1., 1., -2.])/sqrt(6.)
    b = np.asarray([1.,-1., 0.])/sqrt(2.)
    for n_a, value in enumerate(relative_basis):
        n_b = m-n_a
        poly = {(0,0,0): value/sqrt(factorial(n_a)*factorial(n_b))}
        for axis in [a]*n_a + [b]*n_b:
            poly = multiply_linear(poly, axis)
        for key, coefficient in poly.items():
            monomials[key] = monomials.get(key, 0.) + coefficient
    # Ordered Slaters use increasing M_z; z=v/u has power Q-M_z.
    result = []
    for state in states:
        powers = tuple(flux-i for i in state)
        conversion = np.prod([sqrt(comb(flux,p))*factorial(p) for p in powers])
        result.append(sqrt(6.) * conversion * monomials.get(powers, 0.))
    return np.asarray(result)


def mapped_three_body(flux, coefficients):
    orbitals = Orbitals(flux, 0)
    triples = groups(orbitals.momenta, 3)
    matrices = {m: np.zeros((len(states), len(states))) for m, states in triples.items()}
    tail = 0.
    for m, states in triples.items():
        if m < 0:
            continue
        higher = triples.get(m+2, np.empty((0,3), dtype=int))
        step = raising(orbitals, states, higher)
        highest = null_space(step.toarray())
        if not highest.shape[1]:
            continue
        relative = (3*flux-m)//2
        record = coefficients[relative]
        dim = max(i for i,j in record["values"])+1
        matrix = np.asarray([[record["values"][i,j] for j in range(dim)] for i in range(dim)])
        columns = np.asarray([planar_components(relative,
                             [record["basis"][i,j] for j in range(relative+1)], states, flux)
                             for i in range(dim)])
        # Polar isometry removes the sphere-to-plane change of norm, preserving
        # orthogonality also when a relative sector has multiplicity.
        u, s, v = np.linalg.svd(columns @ highest, full_matrices=False)
        if len(s) != highest.shape[1] or min(s) < 1e-10:
            raise ValueError(f"rank-deficient sphere-to-plane map at m={relative}")
        isometry = u @ v
        tail = max(tail, dim*record["tail"])
        block = isometry.T @ matrix @ isometry
        weights = highest
        for target in range(m, -m-1, -2):
            matrices[target] += weights @ block @ weights.T
            if target > -m:
                weights = (raising(orbitals, triples[target-2], triples[target]).T @ weights
                           / (sqrt((m+target)*(m-target+2))/2))
    return triples, matrices, tail
