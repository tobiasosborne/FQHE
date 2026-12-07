"""Reproduce the sphere comparison CSVs from the repository root."""

import argparse
import csv
from math import comb
from pathlib import Path
import subprocess
import tomllib

import numpy as np
from scipy import sparse

from perturbation import (mapped_three_body, plane_coefficients, sphere_pair_coefficients,
                          sphere_three_body)
from sphere import (Orbitals, antisymmetric_channels, coulomb_pairs, lift_pairs, lift_small,
                    ll_moment, lll_pairs, lowest, lowest_from_lll, raising, sector)


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "runs/xv-llmix-ed"
FLUX = 6
CASES = ((3,"1/3"), (4,"2/3"))
FITS = (0.0025, 0.005, 0.01, 0.02, 0.04)


def gaas_parameter(field):
    with (ROOT / "data/materials/gaas.toml").open("rb") as stream:
        constants = tomllib.load(stream)["constants"]
    charge = constants["elementary_charge"]["value"]
    hbar = constants["reduced_planck_constant"]["value"]
    eps = constants["gaAs_static_dielectric_low_temperature"]["value"]
    eps0 = constants["vacuum_permittivity"]["value"]
    mass = (constants["gaAs_band_edge_electron_mass"]["value"]
            * constants["electron_mass"]["value"])
    magnetic_length = np.sqrt(hbar/(charge*field))
    return charge**2/(4*np.pi*eps0*eps*magnetic_length)/(hbar*charge*field/mass)


def write_rows(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def first_order(states, orbitals, bare, pair, triple, tail=None):
    pair_groups, pair_values = lll_pairs(orbitals.flux, pair)
    two = lift_small(states, pair_groups, pair_values)
    three = lift_small(states, *triple)
    values, vectors = lowest(bare, len(states))
    if np.min(np.diff(values)) < 1e-10:
        raise ValueError("the bare LLL energy degeneracy needs resolved perturbation theory")
    pair_slopes = np.diag(vectors.T @ two @ vectors)
    triple_slopes = np.diag(vectors.T @ three @ vectors)
    uncertainty = np.zeros(len(states))
    if tail is not None:
        tail_groups, tail_values = lll_pairs(orbitals.flux, tail)
        uncertainty = np.diag(vectors.T @ lift_small(states, tail_groups, tail_values) @ vectors)
    higher, _ = sector(orbitals, states.shape[1], 2)
    norms = np.linalg.norm(raising(orbitals, states, higher) @ vectors, axis=0)**2
    angular = np.rint((np.sqrt(1+4*norms)-1)/2).astype(int)
    return values, pair_slopes, triple_slopes, uncertainty, angular


def sums(flux, top):
    pair, singles, tails = sphere_pair_coefficients(flux, top)
    return pair, sphere_three_body(flux, top, singles), tails


def slope_rows(high_cutoffs, plane_file):
    base = Orbitals(FLUX, 0)
    bare_pairs = lll_pairs(FLUX, {l: ll_moment(FLUX, l, 1)
                                 for l in antisymmetric_channels(FLUX)})
    planar_pair, planar_tail, records = plane_coefficients(plane_file)
    planar_triple_groups, planar_triple_vals, triple_tail = mapped_three_body(FLUX, records)
    mapped_pair = {l: planar_pair[FLUX-l] for l in antisymmetric_channels(FLUX)}
    mapped_tail = {l: planar_tail[FLUX-l] for l in antisymmetric_channels(FLUX)}
    models = [("plane_mapped", -1, mapped_pair, (planar_triple_groups, planar_triple_vals),
               mapped_tail)]
    for top in high_cutoffs:
        pair, triple, tails = sums(FLUX, top)
        models.append(("sphere", top, pair, triple, tails if top >= FLUX-1 else None))
    rows, branches = [], []
    for n, filling in CASES:
        states, _ = sector(base, n, 0)
        bare = lift_small(states, *bare_pairs)
        for geometry, top, pair, triple, tail in models:
            bare_ee, pair_slope, triple_slope, err, angular = first_order(states, base, bare, pair,
                                                                        triple, tail)
            correction = pair_slope+triple_slope
            three_err = comb(n,3)*triple_tail if geometry == "plane_mapped" else 0.
            rows.append(dict(filling=filling, particles=n, flux=FLUX, coefficients=geometry,
                             max_ll=top, ground_E_C_per_particle=(bare_ee[0]-n*n/(2*base.radius))/n,
                             neutral_gap_E_C=bare_ee[1]-bare_ee[0],
                             pair_ground_slope=pair_slope[0]/n, triple_ground_slope=triple_slope[0]/n,
                             ground_slope=correction[0]/n,
                             ground_slope_tail=(err[0]+three_err)/n if tail else "",
                             pair_gap_slope=pair_slope[1]-pair_slope[0],
                             triple_gap_slope=triple_slope[1]-triple_slope[0],
                             gap_slope=correction[1]-correction[0],
                             gap_slope_tail_minus=err[1]+2*three_err if tail else "",
                             gap_slope_tail_plus=err[0]+2*three_err if tail else ""))
            for rank, (energy, angular_momentum, slope, pair_err) in enumerate(
                    zip(bare_ee, angular, correction, err)):
                branches.append(dict(filling=filling, particles=n, flux=FLUX, coefficients=geometry,
                                     max_ll=top, rank_at_zero=rank, angular_momentum=angular_momentum,
                                     energy_E_C=energy-n*n/(2*base.radius), slope_E_C=slope,
                                     slope_tail_minus=pair_err+three_err if tail else "",
                                     slope_tail_plus=three_err if tail else ""))
    return rows, branches


def finite_kappa(top, kappas):
    base = Orbitals(FLUX, top)
    pair_groups, pair_values, pair_tail = coulomb_pairs(base)
    rows = []
    for n, filling in CASES:
        states, kinetic = sector(base, n, 0)
        higher, _ = sector(base, n, 2)
        angular_raise = raising(base, states, higher)
        direct = lift_pairs(states, pair_groups, pair_values, len(base.levels))
        total_tail = (n-1)*comb(n,2)*pair_tail
        background = n*n/(2*base.radius)
        for kappa in kappas:
            if kappa == 0:
                active = kinetic == 0
                values, vectors = lowest(direct[active][:,active], 2)
                angular = np.linalg.norm(angular_raise[:,active] @ vectors, axis=0)**2
                residual, errors = 0., np.zeros(2)
            else:
                ham = direct + sparse.diags(kinetic/kappa)
                values, vectors = lowest_from_lll(ham, kinetic, 2)
                angular = np.linalg.norm(angular_raise @ vectors, axis=0)**2
                residual = np.max(np.linalg.norm(ham @ vectors - vectors*values, axis=0))
                floor = base.kinetic(top+1)/kappa + comb(n,2)/(2*base.radius)
                errors = [total_tail/(floor-value) if value < floor else np.inf
                          for value in values]
            angular = (np.sqrt(1+4*angular)-1)/2
            if np.max(abs(angular-np.rint(angular))) > 5e-6 or residual > 2e-8:
                raise RuntimeError(f"unresolved eigenpair at N={n}, top={top}, kappa={kappa}")
            rows.append(dict(filling=filling, particles=n, flux=FLUX, max_ll=top, kappa=kappa,
                             dimension=len(states), ground_L=round(angular[0]), gap_L=round(angular[1]),
                             ground_E_C_per_particle=(values[0]-background)/n,
                             neutral_gap_E_C=values[1]-values[0], max_eigenpair_residual_E_C=residual,
                             ground_trunc_upper_error_E_C_per_particle=errors[0]/n,
                             gap_trunc_error_minus_E_C=errors[1], gap_trunc_error_plus_E_C=errors[0]))
        print(f"direct complete: top={top}, N={n}, dimension={len(states)}", flush=True)
    return rows


def slopes_from_ed(rows):
    result = []
    for n, filling in CASES:
        for top in sorted({int(row["max_ll"]) for row in rows}):
            records = {float(row["kappa"]): row for row in rows
                       if int(row["particles"]) == n and int(row["max_ll"]) == top}
            response = dict(filling=filling, particles=n, flux=FLUX, max_ll=top)
            for name, column in (("ground", "ground_E_C_per_particle"), ("gap", "neutral_gap_E_C")):
                base = float(records[0][column])
                derivative = {h: (float(records[h][column])-base)/h for h in FITS}
                fine = (8*derivative[FITS[0]]-6*derivative[FITS[1]]+derivative[FITS[2]])/3
                coarse = (8*derivative[FITS[1]]-6*derivative[FITS[2]]+derivative[FITS[3]])/3
                response[f"{name}_slope"] = fine
                response[f"{name}_slope_grid_delta"] = abs(fine-coarse)
            result.append(response)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct-tops", type=int, nargs="+", default=[1, 2, 3, 4])
    parser.add_argument("--slopes-only", action="store_true")
    parser.add_argument("--step", type=float, default=0.05)
    parser.add_argument("--maximum", type=float, default=1.25)
    parser.add_argument("--append-kappa", type=float, nargs="+")
    args = parser.parse_args()
    planar_file = OUT / "planar-coefficients.csv"
    slopes, branches = slope_rows((1, 2, 3, 4, 6, 12, 24, 48), planar_file)
    write_rows(OUT / "perturbative-slopes.csv", slopes)
    write_rows(OUT / "perturbative-branches.csv", branches)
    if args.slopes_only:
        return
    gaas = gaas_parameter(10)
    grid = set(np.round(np.arange(0, args.maximum+args.step/2, args.step), 10))
    kappas = sorted(grid | set(FITS) | {gaas, 0.75})
    for top in args.direct_tops:
        target = OUT / f"direct-nmax-{top}.csv"
        if args.append_kappa:
            with target.open(newline="") as stream:
                merged = {(int(r["particles"]), float(r["kappa"])): r
                          for r in csv.DictReader(stream)}
            for row in finite_kappa(top, sorted(set(args.append_kappa))):
                merged[row["particles"], row["kappa"]] = row
            write_rows(target, [merged[k] for k in sorted(merged)])
        else:
            write_rows(target, finite_kappa(top, kappas))
    direct_rows = []
    for path in sorted(OUT.glob("direct-nmax-*.csv")):
        with path.open(newline="") as stream:
            direct_rows.extend(csv.DictReader(stream))
    write_rows(OUT / "direct-slopes.csv", slopes_from_ed(direct_rows))
    (OUT / "provenance.toml").write_text(
        'code = "src/xv-llmix-ed/run.py"\n'
        'coefficient_export = "src/xv-llmix-ed/coefficients.jl"\n'
        'pair_check = "src/xv-llmix-ed/planar_pair.py"\n'
        'curvature_sequence = "src/xv-llmix-ed/curvature.py"\n'
        'finite_kappa_bounds = "src/xv-llmix-ed/bounds.py"\n'
        'comparison = "src/xv-llmix-ed/compare.py"\n'
        f'parent_commit = "{subprocess.check_output(["git","rev-parse","--short","HEAD"], cwd=ROOT, text=True).strip()}"\n'
        'energy_unit = "dictionary Coulomb energy E_C, neutralized by -N^2 E_C/(2 sqrt(Q))"\n'
        'energy_columns_per_particle = "ground energy and ground slope"\n'
        'gap = "first excited minus ground at L_z=0 (neutral)"\n'
        'kinetic = "n + n(n+1)/(2Q), in units of hbar omega_c, LLL offset removed"\n'
        f'gaas_kappa_at_10T = {gaas:.17g}\n')


if __name__ == "__main__":
    main()
