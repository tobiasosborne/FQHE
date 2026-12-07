"""Calibrate the Csáthy-711 Born disorder model and verify its sheet entry."""

import argparse
from dataclasses import replace
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
SAMPLE = ROOT / "data/samples/csathy-711/sheet.toml"
OUTPUT = ROOT / "runs/cal-csathy-711/born.json"
sys.path.insert(0, str(ROOT / "src/gt-sheets"))
import disorder
import sheets

ENTRY = "H_background_calibrated"
MOBILITY = "electrons.mobility_cm2_per_Vs"
DONOR = "H_donor_sheet"
SPACER = "H_spacer"
CENTRAL = {DONOR: "central", SPACER: "central"}
SCALES = (0.5, 1.0, 1.25, 2.0)
MU_RTOL = 1e-5
dd = disorder.dd


def load_model(sheet, donor_choices):
    choices = dict(donor_choices)
    # The uncalibrated sheet needs a declared pair to specify the barrier/well ratio.
    for name in disorder.spec(sheet).bg_names or ():
        choices[name] = "central"
    return disorder.load_sheet(sheet, choices)


def fit_entry(sheet, model, *, donor_point=None):
    gaas, algaas = model.provenance["background"]["value"]
    ratio = (sheet.calibrated[ENTRY].params["barrier_over_well"]
             if ENTRY in sheet.calibrated else algaas / gaas)
    depth_nm = model.spec.barrier_depth_nm
    fit = replace(model.sheet, bg_slab=(0.0, model.sheet.width),
                  bg_barriers=(depth_nm * 1e-9, ratio))
    if donor_point is None:
        donor, setback = model.choices[DONOR], model.choices[SPACER]
    else:
        # Refit the Born model before interpreting a density at different donor choices.
        donor, setback = donor_point
        fit = replace(fit, n_d=donor * 1e4, d_s=setback * 1e-9)
    mat = disorder.materials()
    rates = dd.all_lifetimes(replace(fit, n_bg=0.0), mat)
    excluded = rates["total"]["excludes"]
    target = sheet.input_record(MOBILITY)
    entry = dd.calibrate_background(
        fit, target.value, mat, gate_passed=True, source=target.source,
        accept_excluded=excluded,
    )["modelled"][ENTRY]
    entry["statement"] = (
        "CALIBRATED (PROVISIONAL): Born inversion of the stated zero-field mobility, "
        "conditional on the fixed H_donor_sheet and H_spacer choices specified below."
    )
    entry["reasoning"] += (
        f" The total remote donor density H_donor_sheet = {donor:.6g} cm^-2 "
        f"and setback H_spacer = {setback:.12g} nm from the well edge are fixed. "
        f"Background includes the GaAs well and {depth_nm:g} nm of AlGaAs on each side "
        f"at {ratio:g} times the well density. H_roughness_omitted covers interface and alloy "
        "roughness. The advisor's 2026-12-07 provisional gate ruling "
        "uses the independent xv-mobility Born agreement with accepted dis-donors-2 "
        "on all 16 scan points to 2.3e-4 relative in mobility."
    )
    entry["error"] += (
        " H_Born_in_well: Born approximation for in-well background scatterers; "
        "xv-mobility (unreviewed) measures a bias in n_bg of ×1.16–1.27 "
        "toward higher density with beyond-Born scattering. Its exact mobility is "
        "1.22–1.26 times Born on the comparison points with in-well background."
    )
    return entry, excluded


def toml_value(value):
    if isinstance(value, dict):
        return "{ " + ", ".join(f"{key} = {toml_value(item)}" for key, item in value.items()) + " }"
    return json.dumps(value, ensure_ascii=False, allow_nan=False)


def render_entry(entry):
    header = f"[modelled.{ENTRY}]"
    lines = [header]
    lines.extend(f"{key} = {toml_value(value)}" for key, value in entry.items() if key != "check")
    lines.append(f"[modelled.{ENTRY}.check]")
    lines.extend(f"{key} = {toml_value(value)}" for key, value in entry["check"].items())
    return "\n".join(lines) + "\n"


def verify_roundtrip(sheet, model, entry):
    loaded = sheet.calibrated[ENTRY]
    if (loaded.unit != "cm^-3" or not math.isclose(loaded.value, entry["value"], rel_tol=1e-12)
            or loaded.params != entry["params"]):
        raise ValueError(f"{sheet.path}: the stored density, unit or geometry differs from the writer")
    if model.provenance["background"]["status"] != "calibrated":
        raise ValueError(f"{sheet.path}: missing calibrated background provenance")
    forward = disorder.rates(model, direct=True)
    target = sheet.input(MOBILITY)
    relative_error = abs(forward["mu_total"] / target - 1.0)
    if not math.isclose(forward["mu_total"], target, rel_tol=MU_RTOL):
        raise ValueError(f"{sheet.path}: Born mobility {forward['mu_total']:g} vs {target:g} cm^2/(V s) "
                         f"exceeds relative tolerance {MU_RTOL:g} ({relative_error:g})")
    return forward, relative_error


def sensitivity(model, forward):
    results = []
    for factor in SCALES:
        if factor == 1.0:
            rates = forward
        else:
            regions = [(name, density * factor, lo, hi) for name, density, lo, hi in model.bg_regions]
            rates = disorder.rates(replace(model, bg_regions=regions))
        results.append({"background_scale": factor, "mu_cm2_per_Vs": float(rates["mu_total"]),
                        "tau_q_ps": float(rates["tau_q_ps"])})
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--entry-only", action="store_true", help="Print the central fit as a TOML fragment")
    args = parser.parse_args()
    sheet = sheets.load(SAMPLE)
    model = load_model(sheet, CENTRAL)
    entry, excluded = fit_entry(sheet, model)
    if args.entry_only:
        print(render_entry(entry), end="")
        return

    forward, relative_error = verify_roundtrip(sheet, model, entry)
    commit = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, text=True).strip()
    dependencies = [Path(__file__), SAMPLE, Path(disorder.__file__), Path(sheets.__file__),
                    Path(dd.__file__), ROOT / "src/gt-sheets/registry.toml",
                    ROOT / "data/materials/gaas.toml"]
    run = {
        "commit": commit,
        "file_sha256": {str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest()
                        for path in dependencies},
        "status": "CALIBRATED (PROVISIONAL)",
        "stated_mu_cm2_per_Vs": sheet.input(MOBILITY),
        "n_cm2": sheet.input("electrons.n_per_cm2"),
        "well_width_nm": sheet.input("structure.well_width_nm"),
        "n_d_total_cm2": model.choices[DONOR],
        "setback_from_well_edge_nm": model.choices[SPACER],
        "barrier_depth_each_side_nm": model.spec.barrier_depth_nm,
        "n_bg_well_cm3": model.provenance["background"]["value"][0],
        "n_bg_barrier_cm3": model.provenance["background"]["value"][1],
        "included": ["remote", "background"],
        "excluded": excluded,
        "background_provenance": model.provenance["background"],
        "mobility_relative_error": relative_error,
        "mobility_relative_tolerance": MU_RTOL,
        "sensitivity": sensitivity(model, forward),
    }
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(json.dumps(run, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    print(OUTPUT.relative_to(ROOT))

    # Keep donor sensitivity in the node only. Print rows for refreshing its table.
    for donor, spacer in product(model.spec.donor_sheet[1], model.spec.distance[1]):
        scan_entry, _ = fit_entry(sheet, model, donor_point=(donor, spacer))
        well = scan_entry["value"]
        barrier = well * scan_entry["params"]["barrier_over_well"]
        print(f"| {donor:.3g} | {spacer:.3f} | {well:.9e} | {barrier:.9e} |")


if __name__ == "__main__":
    main()
