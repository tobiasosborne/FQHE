"""Fit the Chung T-B Born background and verify the proposed sheet entry."""

import argparse
from copy import deepcopy
from dataclasses import replace
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import sys
import tomllib

ROOT = Path(__file__).resolve().parents[2]
SAMPLE = ROOT / "data/samples/chung-2021-n1.0/sheet.toml"
RUN = ROOT / "runs/cal-chung-2021"
FRAGMENT = RUN / "calibrated_entry.toml"
sys.path.insert(0, str(ROOT / "src/gt-sheets"))
import disorder
import sheets

ENTRY = "H_background_calibrated"
MOBILITY = "electrons.mobility_cm2_per_Vs"
DONOR = "H_donor_sheet"
SETBACK = "H_donor_plane"
BG_SCANS = ("H_background_GaAs", "H_background_AlGaAs")
CENTRAL = {DONOR: "central", SETBACK: "central"}
BARRIER_OVER_WELL = 2.0
EXCLUDED = ["roughness (no explicit [roughness] table)"]
MU_RTOL = 1e-5
dd = disorder.dd


def fit_parameters(source):
    spec = disorder.spec(source)
    return {
        "n_d_total_cm2": source.hypothesis(DONOR).central,
        "setback_from_well_edge_nm": source.calculated(spec.distance[2]).value,
        "barrier_depth_each_side_nm": spec.barrier_depth_nm,
    }


def fit_entry(source, *, donor_cm2=None):
    parameters = fit_parameters(source)
    donor = parameters["n_d_total_cm2"] if donor_cm2 is None else donor_cm2
    setback = parameters["setback_from_well_edge_nm"]
    depth = parameters["barrier_depth_each_side_nm"]
    width = source.input_si("structure.well_width_nm")
    target = source.input_record(MOBILITY)
    fit = dd.Sheet(
        name=source.identity["name"], n=source.input_si("electrons.n_per_cm2"),
        d_s=setback * 1e-9, n_d=donor * 1e4, n_bg=0.0, bg_slab=(0.0, width),
        subband_type="square-well", width=width, measured_mu_cm2Vs=target.value,
        bg_barriers=(depth * 1e-9, BARRIER_OVER_WELL),
    )
    entry = dd.calibrate_background(
        fit, target.value, disorder.materials(), gate_passed=True,
        source=target.source, accept_excluded=EXCLUDED,
    )["modelled"][ENTRY]
    entry["params"]["barrier_depth_nm"] = depth
    entry["statement"] = (
        "CALIBRATED (PROVISIONAL) on the stated zero-field mobility with the "
        "fixed donor density and calculated setback specified below."
    )
    entry["reasoning"] += (
        f" The uncorrelated effective donor sheet has total H_donor_sheet = {donor:.6g} cm^-2 "
        f"at H_donor_plane = {setback:.12g} nm from the well edge. The GaAs well and "
        f"{depth:g} nm of AlGaAs on each side contribute to the background, with the "
        f"AlGaAs density {BARRIER_OVER_WELL:g} times the GaAs density. "
        "H_roughness_omitted covers interface and alloy roughness. The advisor's provisional "
        "gate ruling (2026-12-07) uses the independent Born agreement in xv-mobility "
        "with dis-donors-2 over the 16 matched Chung points (relative mobility error ≤ 2.3e-4)."
    )
    entry["error"] = (
        "Model-dependent density. The donor sensitivity is quantified over the declared "
        "scan in nodes/cal-chung-2021.md. The mobility deficit from the excluded mechanisms "
        "is absorbed into n_bg. H_Born_in_well: Born approximation for in-well background "
        "scatterers; xv-mobility (unreviewed) measures a bias in n_bg of ×1.16–1.27. "
        "The round-1 review finds model-dependent shifts, with illustrative T-A density "
        "factors ×1.26 (attractive TF) and ×1.39 (repulsive TF), and a smaller mobility "
        "correction with attractive static RPA (xv.md, mobility row)."
    )
    entry["check"]["status"] = "pending: exploratory comparison awaits wave-2 review"
    entry["check"]["result"] = "Trace-derived Dingle comparison in nodes/cal-chung-2021.md."
    return entry


def apply_fragment(raw, fragment):
    """Apply the proposed entry to a copy of the parsed source sheet."""
    proposed = deepcopy(raw)
    modelled = proposed["modelled"]
    for name in BG_SCANS:
        del modelled[name]
    for hypothesis in modelled.values():
        if hypothesis["check"]["against"] == f"input:{MOBILITY}":
            hypothesis["check"] = {
                "method": "Retired when the background was calibrated on the stated mobility.",
                "against": "none stated",
                "status": "not possible: mobility is the calibration target",
                "result": "Original check recorded in the source sheet.",
            }
    modelled[ENTRY] = deepcopy(fragment["modelled"][ENTRY])
    return proposed


def toml_value(value):
    if isinstance(value, dict):
        fields = ", ".join(f"{key} = {toml_value(item)}" for key, item in value.items())
        return "{ " + fields + " }"
    return json.dumps(value, ensure_ascii=False, allow_nan=False)


def render_entry(entry):
    header = f"[modelled.{ENTRY}]"
    lines = [header]
    lines.extend(f"{key} = {toml_value(value)}" for key, value in entry.items() if key != "check")
    lines.append(f"[modelled.{ENTRY}.check]")
    lines.extend(f"{key} = {toml_value(value)}" for key, value in entry["check"].items())
    return "\n".join(lines) + "\n"


def verify_roundtrip(sheet, model, entry, parameters):
    loaded = sheet.calibrated[ENTRY]
    if loaded.unit != "cm^-3":
        raise ValueError(f"{sheet.path}: expected unit cm^-3, got {loaded.unit}")
    if not math.isclose(loaded.value, entry["value"], rel_tol=1e-12) or loaded.params != entry["params"]:
        raise ValueError(f"{sheet.path}: stored background density or geometry differs from the writer")
    if model.provenance["background"]["status"] != "calibrated":
        raise ValueError(f"{sheet.path}: missing calibrated background provenance")
    if model.provenance["n_d"]["value"] != parameters["n_d_total_cm2"]:
        raise ValueError(f"{sheet.path}: donor density differs from the calibrated choice")
    if not math.isclose(
        model.provenance["d_s"]["value"], parameters["setback_from_well_edge_nm"], rel_tol=1e-12
    ):
        raise ValueError(f"{sheet.path}: setback differs from the calibrated choice")
    forward = disorder.rates(model, direct=True)
    target = sheet.input(MOBILITY)
    relative_error = abs(forward["mu_total"] / target - 1.0)
    if not math.isclose(forward["mu_total"], target, rel_tol=MU_RTOL):
        raise ValueError(f"{sheet.path}: Born mobility {forward['mu_total']:g} vs {target:g} cm^2/(V s) "
                         f"exceeds relative tolerance {MU_RTOL:g} ({relative_error:g})")
    return forward, relative_error


def sensitivity(model, forward):
    results = []
    for factor in (0.5, 1.0, 1.25, 2.0):
        scaled = [(name, density * factor, lo, hi) for name, density, lo, hi in model.bg_regions]
        rates = forward if factor == 1.0 else disorder.rates(replace(model, bg_regions=scaled))
        results.append({"background_scale": factor, "mu_cm2_per_Vs": rates["mu_total"],
                        "tau_q_ps": rates["tau_q_ps"]})
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--entry-only", action="store_true", help="Print the central TOML fragment")
    args = parser.parse_args()
    source = sheets.load(SAMPLE)
    entry = fit_entry(source)
    if args.entry_only:
        print(render_entry(entry), end="")
        return

    raw = tomllib.loads(SAMPLE.read_text())
    sheet = sheets.Sheet(SAMPLE, apply_fragment(raw, tomllib.loads(FRAGMENT.read_text())))
    model = disorder.load_sheet(sheet, CENTRAL)
    parameters = fit_parameters(source)
    forward, relative_error = verify_roundtrip(sheet, model, entry, parameters)
    well, barrier = model.provenance["background"]["value"]
    scan = []
    for donor in model.spec.donor_sheet[1]:
        value = well if donor == parameters["n_d_total_cm2"] else fit_entry(source, donor_cm2=donor)["value"]
        scan.append({"n_d_total_cm2": donor, "n_bg_well_cm3": value,
                     "n_bg_barrier_cm3": value * BARRIER_OVER_WELL})

    declared = disorder.load_sheet(source, CENTRAL | dict.fromkeys(BG_SCANS, "central"))
    declared_well, declared_barrier = declared.provenance["background"]["value"]
    dependencies = [
        Path(__file__), SAMPLE, FRAGMENT, Path(disorder.__file__), Path(sheets.__file__),
        Path(dd.__file__), ROOT / "src/gt-sheets/registry.toml", ROOT / "data/materials/gaas.toml",
    ]
    run = {
        "commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "file_sha256": {str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest()
                        for path in dependencies},
        "status": "CALIBRATED (PROVISIONAL)",
        "stated_mu_cm2_per_Vs": sheet.input(MOBILITY),
        "n_cm2": sheet.input("electrons.n_per_cm2"),
        "well_width_nm": sheet.input("structure.well_width_nm"),
        **parameters,
        "n_bg_well_cm3": well,
        "n_bg_barrier_cm3": barrier,
        "included": ["remote", "background"],
        "excluded": EXCLUDED,
        "background_provenance": model.provenance["background"],
        "mobility_forward_cm2_per_Vs": forward["mu_total"],
        "mobility_relative_error": relative_error,
        "mobility_relative_tolerance": MU_RTOL,
        "declared_pair_diagnostic": {
            "n_bg_well_cm3": declared_well, "n_bg_barrier_cm3": declared_barrier,
            "mu_born_cm2_per_Vs": disorder.rates(declared)["mu_total"],
        },
        "donor_scan": scan,
        "sensitivity": sensitivity(model, forward),
    }
    output = RUN / "born.json"
    output.write_text(json.dumps(run, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    print(output.relative_to(ROOT))


if __name__ == "__main__":
    main()
