"""Finite-kappa spectral enclosures from the eliminated pair channels."""

import csv
from itertools import combinations_with_replacement
from math import comb, sqrt

import numpy as np
from scipy import sparse

from perturbation import coupled_antisym
from run import CASES, FLUX, OUT, gaas_parameter, write_rows
from sphere import Orbitals, cg, coulomb_pairs, lift_pairs, lowest_from_lll, sector


def channels(flux, top, angular):
    return [(a,b) for a,b in combinations_with_replacement(range(top+1), 2)
            if b-a <= angular <= flux+a+b and (a != b or (flux-angular) % 2)]


def pair_data(orbitals, extension):
    blocks = {}
    flux, top = orbitals.flux, orbitals.top
    for angular in range(flux+2*top+1):
        source = channels(flux, top, angular)
        if not source:
            continue
        output = channels(flux, extension, angular)
        vertex = np.asarray([[coupled_antisym(flux, *ab, *cd, angular, False) for cd in source]
                             for ab in output])
        squared = np.asarray([[coupled_antisym(flux, *ab, *cd, angular, True) for cd in source]
                              for ab in source])
        residual = squared - vertex.T @ vertex
        # Numerical loss of positivity is a useful check on the Racah sums.
        if np.linalg.eigvalsh(residual)[0] < -1e-8:
            raise RuntimeError(f"V^2 closure failed at pair L={angular}")
        residual = (residual+residual.T)/2 + 1e-8*np.eye(len(source))
        keep = np.asarray([b > top for a,b in output])
        kinetic = np.asarray([orbitals.kinetic(a)+orbitals.kinetic(b) for a,b in output])
        single = np.asarray([a <= top for a,b in output])
        rest_kinetic = orbitals.kinetic(extension+1) + orbitals.kinetic(max(0, extension+1-angular))
        blocks[angular] = source, vertex[keep], kinetic[keep], single[keep], residual, rest_kinetic
    return blocks


def bound_operator(blocks, pairs, orbitals, n, kappa, theta):
    momenta, levels = orbitals.momenta, orbitals.levels
    shift = comb(n,2)/(2*orbitals.radius) - theta
    matrices = {m: np.zeros((len(pair), len(pair))) for m,pair in pairs.items()}
    for angular, (sources, vertices, kinetic, single, residual, rest_kinetic) in blocks.items():
        factors = np.where(single, n-1, 1)/(kinetic/kappa+shift)
        pair_bound = (vertices.T * factors) @ vertices + (n-1)*residual/(rest_kinetic/kappa+shift)
        for m,pair in pairs.items():
            if abs(m) > 2*angular:
                continue
            source_index = {pair: j for j,pair in enumerate(sources)}
            transform = np.zeros((len(pair), len(sources)))
            for i,(a,b) in enumerate(pair):
                sa,sb = levels[a],levels[b]
                j = source_index.get((sa,sb))
                if j is not None:
                    transform[i,j] = sqrt(1+(sa == sb))*cg(orbitals.flux+2*sa, orbitals.flux+2*sb,
                                                           2*angular, momenta[a], momenta[b])
            matrices[m] += transform @ pair_bound @ transform.T
    return matrices


def main():
    top, extension = 4, 12
    orbitals = Orbitals(FLUX, top)
    count = len(orbitals.levels)
    with (OUT / f"direct-nmax-{top}.csv").open(newline="") as stream:
        direct_rows = list(csv.DictReader(stream))
    pairs, values, _ = coulomb_pairs(orbitals)
    blocks = pair_data(orbitals, extension)
    result = []
    for n, filling in CASES:
        states, kinetic = sector(orbitals, n, 0)
        coulomb = lift_pairs(states, pairs, values, count)
        selected = {0.25, 0.35, 0.45, 0.55, 0.65, 0.75, gaas_parameter(10), 1., 1.25,
                    1.5, 1.75, 2.}
        for row in direct_rows:
            kappa = float(row["kappa"])
            if n != int(row["particles"]) or kappa not in selected:
                continue
            background = n*n/(2*orbitals.radius)
            ground = n*float(row["ground_E_C_per_particle"])+background
            excitation = ground+float(row["neutral_gap_E_C"])
            if orbitals.kinetic(top+1)/kappa+comb(n,2)/(2*orbitals.radius) <= excitation:
                continue
            upper = np.asarray([ground, excitation])
            pair_bound = bound_operator(blocks, pairs, orbitals, n, kappa, excitation+1e-10)
            correction = lift_pairs(states, pairs, pair_bound, count)
            lower_matrix = coulomb+sparse.diags(kinetic/kappa)-correction
            lower, vectors = lowest_from_lll(lower_matrix, kinetic, 2)
            residual = np.max(np.linalg.norm(lower_matrix @ vectors - vectors*lower, axis=0))
            if residual > 2e-8 or min(upper-lower) < -1e-9:
                raise RuntimeError(f"unresolved lower spectrum at N={n}, kappa={kappa}")
            errors = upper-lower+1e-8
            result.append(dict(filling=filling, particles=n, flux=FLUX, max_ll=top,
                               max_ll_pair_bound=extension, kappa=kappa,
                               ground_trunc_upper_error_E_C_per_particle=errors[0]/n,
                               gap_trunc_error_minus_E_C=errors[1], gap_trunc_error_plus_E_C=errors[0],
                               lower_eigenpair_residual_E_C=residual))
            print(f"bound complete: N={n}, kappa={kappa:g}, errors={errors}", flush=True)
    write_rows(OUT / "finite-kappa-bounds.csv", result)


if __name__ == "__main__":
    main()
