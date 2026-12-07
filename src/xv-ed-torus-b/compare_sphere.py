"""Post-scan comparison with the published repository sphere-run CSVs."""

import argparse
import csv
from math import cos, pi, radians, sin, sqrt
from fractions import Fraction
from pathlib import Path
import subprocess

from extrapolate import TripletPoint, fit


ROOT = Path(__file__).resolve().parents[2]
SPHERE = Path("runs/cl-ed-sphere-b/benchmark.csv")
SPHERE_MAIN = Path("runs/cl-ed-sphere-b/comparison_main.csv")
SPHERE_PRODUCTION = Path("runs/cl-ed-sphere/raw/nu1_3_N3-10.csv")
DIRECT = Path("runs/xv-ed-torus-b/coulomb.csv")
LARGE = Path("runs/xv-ed-torus-b/large_cells.csv")
EXTRAPOLATIONS = Path("runs/xv-ed-torus-b/extrapolations.csv")
DMRG = Path("ground-truth/dmrg.csv")
THICKNESS_BENCHMARK = Path("ground-truth/thickness-llmixing.csv")
FIELDS = ("observable", "comparison", "filling", "particles", "reference_sizes", "ll",
          "torus_flux", "sphere_flux", "aspect_lx_over_ly", "torus_square_w_lB", "energy_units",
          "torus_value", "reference_value", "torus_minus_reference", "reference_path",
          "reference_locator", "torus_input", "torus_estimator", "torus_fit_admission",
          "torus_alias_minus", "torus_alias_plus", "code_path", "git_head")


def _rows(path):
    with (ROOT / path).open(newline="") as handle:
        return list(csv.DictReader(row for row in handle if not row.startswith("#")))


def _sphere_sources():
    yield SPHERE, _rows(SPHERE), "eps_incl_bg", "neutral_gap", "E0_int"
    yield SPHERE_MAIN, _rows(SPHERE_MAIN), "eps_main_unscaled", "gap_main", "E0_int_main"
    if not (ROOT / SPHERE_PRODUCTION).exists():
        return
    kinds = {"ground": "main", "qh_state": "quasihole", "qp_state": "quasiparticle"}
    raw = [row for row in _rows(SPHERE_PRODUCTION) if row.get("seconds") is not None]
    gaps = {row["N"]: row["energy"] for row in raw if row["gap_type"] == "neutral"}
    production = []
    for row in raw:
        kind = kinds.get(row["gap_type"])
        if kind is not None and (kind != "main" or row["N"] in gaps):
            n, m, energy = int(row["N"]), int(row["twoQ"]), float(row["energy"])
            production.append(dict(kind=kind, nu=row["nu"].replace("//", "/"), N=n, twoQ=m,
                                   E0_int=energy + n*n/(2*sqrt(m/2)),
                                   eps_incl_bg=energy/n, neutral_gap=gaps.get(row["N"])))
    yield SPHERE_PRODUCTION, production, "eps_incl_bg", "neutral_gap", "E0_int"


def comparison_rows():
    point_square = {}
    for path in (DIRECT, LARGE):
        for row in _rows(path):
            if row["profile"] == "point" and float(row["aspect_lx_over_ly"]) == 1:
                point_square[row["filling"], int(row["particles"])] = row, path
    charge_fits = {}
    for row in _rows(EXTRAPOLATIONS):
        if row["central"] == "True" and row["ll"] == "0" and row["profile"] in ("point", "square"):
            key = row["filling"], float(row["profile_scale_lB"])
            charge_fits.setdefault(key, []).append(row)
    for path, source, energy, gap, interaction in _sphere_sources():
        spheres = {(row["kind"], row["nu"], int(row["N"])): row for row in source}
        sphere_triplets = {}
        for (filling, n), (torus, torus_path) in point_square.items():
            sphere = spheres.get(("main", filling, n))
            if sphere is None:
                continue
            flux = int(sphere["twoQ"])
            parameters = dict(filling=filling, particles=n, ll=0, torus_flux=torus["flux"],
                              sphere_flux=flux, aspect_lx_over_ly=1, torus_square_w_lB=0,
                              reference_path=path, reference_locator="LLL parent at the same N",
                              torus_input=torus_path)
            for observable, tc, sc in [("energy_per_particle", "parent_per_particle", energy),
                                       ("neutral_gap", "neutral_gap", gap)]:
                yield _row(observable, "finite_geometries_at_fixed_B", torus[tc], sphere[sc], **parameters)
            if filling != "1/3":
                continue
            triplet = _sphere_gap(spheres, n, interaction)
            if triplet is None:
                continue
            raw = float(torus["delta_mu_over_D"])
            point = TripletPoint(Fraction(filling), n, int(torus["flux"]), "fixed_flux", raw)
            corrected = raw - point.point_shift(1.0)
            alias_minus, alias_plus = point.alias_flags()
            parameters.update(torus_estimator="fixed_flux", torus_alias_minus=alias_minus,
                              torus_alias_plus=alias_plus)
            parameters["reference_locator"] = "single qp+qh, density and defect-shell corrected"
            yield _row("charge_estimator", "torus_raw", raw, triplet, **parameters)
            yield _row("charge_estimator", "torus_classical_point_corrected", corrected, triplet, **parameters)
        for (kind, filling, n), sphere in spheres.items():
            if kind == "main" and filling == "1/3":
                triplet = _sphere_gap(spheres, n, interaction)
                if triplet is not None:
                    sphere_triplets[n] = triplet
        for sizes in (sorted(sphere_triplets), sorted(n for n in sphere_triplets if n >= 6)):
            if len(sizes) < 3:
                continue
            params, _, _ = fit(sizes, [sphere_triplets[n] for n in sizes], (0, 1))
            yield from _intercept_rows(
                charge_fits, params[0], filling="1/3", torus_square_w_lB=0, reference_path=path,
                reference_sizes=" ".join(map(str, sizes)),
                reference_locator="linear in 1/N after density and defect-shell correction")
    dmrg = {row["id"]: row for row in _rows(DMRG)}
    yield from _intercept_rows(charge_fits, dmrg["DM030"]["value"], filling="1/3",
                               torus_square_w_lB=0, reference_path=DMRG,
                               reference_locator="DM030, Feiguin et al. Fig. 2")
    n = max(n for filling, n in point_square if filling == "1/3")
    torus, torus_path = point_square["1/3", n]
    yield _row("energy_per_particle", "finite_torus_vs_thermodynamic_cylinder", torus["parent_per_particle"],
               dmrg["DM033"]["value"], filling="1/3", particles=n, ll=0, torus_flux=torus["flux"],
               aspect_lx_over_ly=1, torus_square_w_lB=0, reference_path=DMRG,
               reference_locator="DM033, Zaletel et al. Eq. (6) and Fig. 3", torus_input=torus_path)
    benchmarks = {row["id"]: row for row in _rows(THICKNESS_BENCHMARK)}
    for f, identifier in [("1/3", "TL267"), ("2/5", "TL268")]:
        energy, angle, a, b = [float(parameter.split("=", 1)[1])
                               for parameter in benchmarks[identifier]["value"].split(";")]
        for width in (0, 1, 2):
            rms = width*sqrt(1/12-1/(2*pi**2))
            gaussian = energy*(cos(radians(angle))**2/sqrt(1+a*rms*rms)
                               + sin(radians(angle))**2/(1+b*rms*rms))
            yield from _intercept_rows(
                charge_fits, gaussian, filling=f, torus_square_w_lB=width,
                reference_path=THICKNESS_BENCHMARK, reference_locator=(
                    f"{identifier}, Morf et al. Eq. (26), Table II, Gaussian interface profile"))


def _intercept_rows(fits, reference, filling, torus_square_w_lB, **parameters):
    comparison = "different_profiles_matched_rms" if torus_square_w_lB else "fit_intercept_vs_charge_reference"
    for row in fits.get((filling, torus_square_w_lB), []):
        yield _row("normalized_jump_intercept", comparison, row["normalized_jump_intercept"],
                   reference, filling=filling, ll=0, aspect_lx_over_ly=1,
                   torus_square_w_lB=torus_square_w_lB, torus_input=EXTRAPOLATIONS,
                   torus_estimator=row["estimator"], torus_fit_admission=row["admission"], **parameters)


def _sphere_gap(spheres, n, interaction):
    filling = "1/3"
    parent = spheres["main", filling, n]
    hole = spheres.get(("quasihole", filling, n))
    qp = spheres.get(("quasiparticle", filling, n))
    if hole is None or qp is None:
        return None
    flux = int(parent["twoQ"])
    proper = sum(sqrt(int(row["twoQ"])/flux)*float(row[interaction]) for row in (hole, qp))
    proper -= 2*float(parent[interaction])
    proper += 1/(9*sqrt(flux/2))
    return proper*sqrt(flux/(3*n))


def _row(observable, comparison, torus, reference, **parameters):
    torus, reference = float(torus), float(reference)
    return dict(observable=observable, comparison=comparison, energy_units="E_C", torus_value=torus,
                reference_value=reference, torus_minus_reference=torus-reference, **parameters)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    head = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, text=True).strip()
    rows = list(comparison_rows())
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS)
        writer.writeheader()
        for row in rows:
            writer.writerow(dict(row, code_path="src/xv-ed-torus-b/compare_sphere.py", git_head=head))


if __name__ == "__main__":
    main()
