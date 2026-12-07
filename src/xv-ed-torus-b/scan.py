"""Run torus triplets, saving each completed row."""

import argparse
import csv
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import subprocess
import time

from torus import Cell, Profile, TorusED, coulomb, filled_pair_energy


SIZES = {Fraction(1, 3): (3, 4, 5, 6, 7), Fraction(2, 5): (4, 6, 8),
         Fraction(1, 5): (2, 3, 4, 5), Fraction(2, 3): (6, 8, 10, 12, 14)}
FIELDS = (
    "filling", "particles", "flux", "aspect_lx_over_ly", "theta_x_rad", "theta_y_rad", "ll",
    "profile", "profile_scale_lB", "lx_lB", "ly_lB", "qmax_inv_lB", "energy_units",
    "madelung", "pair_minus", "pair_parent", "pair_plus", "total_minus", "total_parent",
    "total_plus", "parent_per_particle", "neutral_gap", "com_multiplicity", "com_width",
    "mu_minus", "mu_plus", "delta_mu", "delta_mu_over_D", "max_residual", "seconds",
    "solver_path", "driver_path", "git_head",
)
FLUX_FIELDS = (
    "filling", "particles", "flux", "flux_minus", "flux_plus", "aspect_lx_over_ly",
    "theta_x_rad", "theta_y_rad", "ll", "profile", "profile_scale_lB", "energy_units",
    "pair_minus", "pair_parent", "pair_plus", "madelung_minus", "madelung_parent",
    "madelung_plus", "total_minus", "total_parent", "total_plus", "delta_flux",
    "delta_flux_over_p", "max_residual", "seconds", "solver_path", "driver_path", "git_head",
)


@lru_cache(maxsize=32)
def interaction(cell, ll, profile):
    return coulomb(cell, ll, profile)


@lru_cache(maxsize=128)
def _reduced_levels(cell, ll, profile, n, levels):
    spectrum = TorusED(interaction(cell, ll, profile), n).spectrum(levels)
    residual = max(row[3] for row in spectrum)
    if residual > 5e-8:
        raise RuntimeError(f"eigensolver residual {residual:.3g} at N={n}, M={cell.flux}")
    return tuple(row[0] for row in spectrum[:levels]), residual


def low_levels(cell, ll, profile, n, levels):
    # Within one flat LL, particle-hole conjugation gives an exact constant shift.
    solved = min(n, cell.flux - n)
    energies, residual = _reduced_levels(cell, ll, profile, solved, levels)
    if n == solved:
        return energies, residual
    pair_shift = (n-solved) * filled_pair_energy(interaction(cell, ll, profile)) / cell.flux
    return tuple(energy + pair_shift for energy in energies), residual


def parent_flux(fraction, n):
    m = Fraction(n, 1) / fraction
    if m.denominator != 1 or not 1 <= n < m:
        raise ValueError(f"N={n} does not give a closed parent for filling {fraction}")
    return m.numerator


def triplet(fraction, n, aspect, ll, profile, theta_x=0.0, theta_y=0.0):
    start = time.monotonic()
    m = parent_flux(fraction, n)
    cell = Cell(m, aspect, theta_x, theta_y)
    potential = interaction(cell, ll, profile)
    levels, err_center = low_levels(cell, ll, profile, n, 2)
    if len(levels) > 1 and levels[1] - levels[0] <= max(1e-10, 4*err_center):
        raise RuntimeError(f"non-unique reduced ground level at N={n}, M={m}")
    below, err_minus = low_levels(cell, ll, profile, n-1, 1)
    above, err_plus = low_levels(cell, ll, profile, n+1, 1)
    pair_minus, pair_parent, pair_plus = below[0], levels[0], above[0]
    total_minus = potential.absolute_energy(pair_minus, n-1)
    total_parent = potential.absolute_energy(pair_parent, n)
    total_plus = potential.absolute_energy(pair_plus, n+1)
    neutral = levels[1] - levels[0] if len(levels) > 1 else None
    mu_minus, mu_plus = total_parent-total_minus, total_plus-total_parent
    jump = mu_plus - mu_minus
    return {
        "filling": str(fraction), "particles": n, "flux": m, "aspect_lx_over_ly": aspect,
        "theta_x_rad": theta_x, "theta_y_rad": theta_y, "ll": ll,
        "profile": profile.kind, "profile_scale_lB": profile.scale, "lx_lB": cell.lx,
        "ly_lB": cell.ly, "qmax_inv_lB": potential.cutoff, "energy_units": "E_C",
        "madelung": potential.image, "pair_minus": pair_minus, "pair_parent": pair_parent,
        "pair_plus": pair_plus, "total_minus": total_minus, "total_parent": total_parent,
        "total_plus": total_plus, "parent_per_particle": total_parent/n,
        # These are exact COM quantum numbers by translation symmetry.
        "neutral_gap": neutral, "com_multiplicity": fraction.denominator, "com_width": 0.0,
        "mu_minus": mu_minus, "mu_plus": mu_plus, "delta_mu": jump,
        "delta_mu_over_D": jump/fraction.denominator,
        "max_residual": max(err_center, err_minus, err_plus), "seconds": time.monotonic()-start,
    }


def flux_triplet(fraction, n, aspect, ll, profile, theta_x=0.0, theta_y=0.0):
    """Fixed-N perpendicular-flux second difference at fixed B, in parent E_C."""
    start = time.monotonic()
    m = parent_flux(fraction, n)
    row = {
        "filling": str(fraction), "particles": n, "flux": m,
        "flux_minus": m-1, "flux_plus": m+1, "aspect_lx_over_ly": aspect,
        "theta_x_rad": theta_x, "theta_y_rad": theta_y, "ll": ll,
        "profile": profile.kind, "profile_scale_lB": profile.scale, "energy_units": "E_C",
    }
    residuals = []
    for label, flux in (("parent", m), ("minus", m-1), ("plus", m+1)):
        cell = Cell(flux, aspect, theta_x, theta_y)
        potential = interaction(cell, ll, profile)
        levels, residual = low_levels(cell, ll, profile, n, 1)
        row[f"pair_{label}"] = levels[0]
        row[f"madelung_{label}"] = potential.image
        row[f"total_{label}"] = potential.absolute_energy(levels[0], n)
        residuals.append(residual)
    jump = row["total_minus"] + row["total_plus"] - 2*row["total_parent"]
    row.update(delta_flux=jump, delta_flux_over_p=jump/fraction.numerator,
               max_residual=max(residuals), seconds=time.monotonic()-start)
    return row


def _profile(text):
    if text == "point":
        return Profile()
    kind, scale = text.split(":")
    return Profile(kind, float(scale))


def _key(row):
    return (row["filling"], int(row["particles"]), float(row["aspect_lx_over_ly"]), int(row["ll"]),
            row["profile"], float(row["profile_scale_lB"]), float(row["theta_x_rad"]),
            float(row["theta_y_rad"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--task", type=str, action="append", help="repeatable filling:N")
    parser.add_argument("--aspect", type=float, nargs="+", default=[0.8, 1, 1.4])
    parser.add_argument("--profile", type=_profile, nargs="+", default=[Profile()])
    parser.add_argument("--ll", type=int, default=0)
    parser.add_argument("--theta-x", type=float, default=0.0)
    parser.add_argument("--theta-y", type=float, default=0.0)
    parser.add_argument("--fixed-n", action="store_true", help="vary perpendicular flux by ±1")
    args = parser.parse_args()
    tasks = [(filling, n) for filling, sizes in SIZES.items() for n in sizes]
    if args.task:
        tasks = [(Fraction(filling), int(n)) for filling, n in
                 (item.split(":") for item in args.task)]
    root = Path(__file__).resolve().parents[2]
    git_head = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=root, text=True).strip()
    fields, measure = (FLUX_FIELDS, flux_triplet) if args.fixed_n else (FIELDS, triplet)
    completed = set()
    if args.output.exists():
        with args.output.open(newline="") as old:
            reader = csv.DictReader(old)
            if reader.fieldnames and tuple(reader.fieldnames) != fields:
                parser.error(f"{args.output} has a different scan schema")
            completed = {_key(row) for row in reader}
    with args.output.open("a", newline="") as handle:
        writer = csv.DictWriter(handle, fields)
        if handle.tell() == 0:
            writer.writeheader()
        for profile in args.profile:
            for aspect in args.aspect:
                for fraction, n in tasks:
                    key = (str(fraction), n, aspect, args.ll, profile.kind, profile.scale,
                           args.theta_x, args.theta_y)
                    if key in completed:
                        continue
                    print(f"start {key}", flush=True)
                    row = measure(fraction, n, aspect, args.ll, profile, args.theta_x, args.theta_y)
                    row.update(solver_path="src/xv-ed-torus-b/torus.py",
                               driver_path="src/xv-ed-torus-b/scan.py", git_head=git_head)
                    writer.writerow(row)
                    handle.flush()
                    completed.add(key)
                    if args.fixed_n:
                        print(f"done in {row['seconds']:.1f} s, flux jump/p={row['delta_flux_over_p']:.10f}",
                              flush=True)
                    else:
                        gap_text = "undefined" if row["neutral_gap"] is None else f"{row['neutral_gap']:.10f}"
                        print(f"done in {row['seconds']:.1f} s, E/N={row['parent_per_particle']:.10f}, "
                              f"neutral={gap_text}, jump/D={row['delta_mu_over_D']:.10f}", flush=True)


if __name__ == "__main__":
    main()
