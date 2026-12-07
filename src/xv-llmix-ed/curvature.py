"""Sparse curvature series for the active few-body coefficients."""

from itertools import combinations
from math import sqrt

import numpy as np
from scipy.linalg import null_space

from perturbation import (coupled_vertex, single_excitation_vertices, single_triple_kernel,
                          sphere_pair_coefficients)
from run import OUT, write_rows
from sphere import Orbitals, antisymmetric_channels, cg, groups, lift_small, raising


def highest_triples(flux, relative):
    states = [p for p in combinations(range(max(0, flux-relative), flux+1), 3)
              if 3*flux-sum(p) == relative]
    return np.asarray(states, dtype=int).reshape(-1, 3)


def highest_triple_coefficient(flux, relative):
    orbitals = Orbitals(flux, 0)
    states = highest_triples(flux, relative)
    if not len(states):
        return []
    next_states = highest_triples(flux, relative-1)
    highest = null_space(raising(orbitals, states, next_states).toarray())
    if not highest.shape[1]:
        return []
    initial = sorted({pair for state in states for pair in combinations(state, 2)})
    vertex = dict(single_excitation_vertices(flux, flux-1, initial))
    minimum = max(0, flux-relative)
    momenta = orbitals.momenta
    pair_groups = {m: pairs+minimum for m,pairs in groups(momenta[minimum:], 2).items()}
    angular_channels = [l for l in antisymmetric_channels(flux) if l >= flux-relative]
    single = {l: -sum(2*coupled_vertex(flux, 0, n, l)**2/orbitals.kinetic(n)
                      for n in range(1, l+1)) for l in angular_channels}
    pairs = {}
    for m, block in pair_groups.items():
        angular = [l for l in angular_channels if 2*l >= abs(m)]
        transform = sqrt(2.)*np.asarray([[cg(flux, flux, 2*l, momenta[a], momenta[b])
                                        for l in angular] for a,b in block])
        pairs[m] = (transform*np.asarray([single[l] for l in angular])) @ transform.T
    irreducible = single_triple_kernel(states, vertex) - lift_small(states, pair_groups, pairs)
    return np.linalg.eigvalsh(highest.T @ irreducible @ highest)


def main():
    rows = []
    for flux in (6, 12, 24, 48, 96):
        top = 72
        momenta = (1, 3, 5)
        pair, _, tail = sphere_pair_coefficients(flux, top, [flux-m for m in momenta])
        for m in momenta:
            rows.append(dict(flux=flux, body_rank=2, relative_m=m, eigenvalue_index=0,
                             max_ll=top, coefficient=pair[flux-m], ll_tail_bound=tail[flux-m]))
        for m in (3, 5, 6, 7, 8, 9):
            for i, value in enumerate(highest_triple_coefficient(flux, m)):
                rows.append(dict(flux=flux, body_rank=3, relative_m=m, eigenvalue_index=i,
                                 max_ll=flux-1, coefficient=value, ll_tail_bound=0.))
        print(f"curvature coefficients complete: 2Q={flux}", flush=True)
    write_rows(OUT / "curvature.csv", rows)


if __name__ == "__main__":
    main()
