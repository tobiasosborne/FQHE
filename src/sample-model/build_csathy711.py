"""Migration: frozen sample models for csathy-711 at the central modelled hypotheses (node sample-model).

Writes runs/sample-model/csathy-711/
    central-pending.json            the parent: every hypothesis fixed, background density pending calibration
    central-born-calibrated.json    calibrate(parent, fitted_to = mu(B = 0)) through dis-donors-2 (Born, PROVISIONAL)
    nbg-x0.5.json, nbg-x1.25.json, nbg-x2.json    scale_background(calibrated, f): separate models, separate hashes
    sidecar.toml                    hashes, forward mobilities and lifetimes, git HEAD
Run:  bin/light -- .venv/bin/python src/sample-model/build_csathy711.py
"""
import subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sample_model as sm  # noqa: E402

ROOT = sm.ROOT
SHEET = ROOT / "data/samples/csathy-711/sheet.toml"
OUT = ROOT / "runs/sample-model/csathy-711"
SCALES = (0.5, 1.25, 2.0)
GATE = ("advisor ruling 2026-12-07 (wave brief for cal-csathy-711; NORTHSTAR.md 'Background impurities'): provisional stage-1 Born "
        "calibration permitted on the accepted dis-donors-2 with the xv-mobility Born cross-check (16 scan points, 2.3e-4 relative); "
        "the Born approximation itself is provisional")

H_BORN = {"statement": ("Zero-field lifetimes are computed in the first Born approximation with T = 0 RPA screening (full static Lindhard "
                        "function, envelope form factor, no local-field correction), as implemented by dis-donors-2 (all_lifetimes)."),
          "basis": ["nodes/dis-donors.md, Statement and 'What was built' (Hwang-Das Sarma 2008 Eq. (1) at T = 0)",
                    "nodes/xv-mobility.md (draft): exact partial waves give mu x1.22-1.26 above Born where in-well background is present"],
          "error": ("Born is not controlled for the in-well background scatterers: xv-mobility (draft, under review) finds the exact "
                    "mobility 1.22-1.26 x the Born value where in-well background is present, i.e. a Born-calibrated n_bg biased low by "
                    "about x1.16-1.27. tau_q agrees between the two. Finite-temperature screening at 7.6 mK is neglected."),
          "independent_of_stated_mobility": True}


H_RATIO = {"statement": ("The uniform background ionised-impurity density in the AlGaAs barrier slabs is 2 x that in the GaAs well slab; "
                         "only the GaAs-well density is then calibrated."),
           "basis": ["C22 Fig. 2 caption (refs/chung-2022-understanding-limits-2206.13902/paper.txt): background impurity concentrations "
                     "1.25e13 and 2.5e13 /cm^3 for the GaAs QW and AlGaAs barriers",
                     "C22 Sec. V.1 'Residual background impurity scattering': Al regarded as a getter, so the AlGaAs barrier could have a "
                     "higher impurity concentration than the GaAs QW"],
           "error": ("The factor 2 is C22's assumption for its sample series, fitted to mu(n) of that family with a thin-layer formula; "
                     "it is not stated for this sample. The calibrated well density depends on it (fixed total transport rate)."),
           "independent_of_stated_mobility": False}


def central_request(depth_nm=200.0, geometry_inline=None):
    """The complete set of central hypotheses for csathy-711 (values written out; the test checks they are the sheet's `central`)."""
    geom = {"hypothesis": "H_background_regions", "value": "well_slab_plus_barrier_slabs_both_sides", "barrier_depth_each_side_nm": depth_nm}
    if geometry_inline is not None: geom = {**geom, **geometry_inline}
    return {
        "materials": {"m_star": "gaAs_band_edge_electron_mass", "epsilon_r": "gaAs_static_dielectric_low_temperature"},
        "envelope": {"hypothesis": "H_envelope", "value": "infinite_square_well"},
        "donor_sheet_density_per_cm2": {"hypothesis": "H_donor_sheet", "value": 1.01e11},
        "donor_setback_nm": {"hypothesis": "H_spacer", "value": 256.595},
        "donor_statistics": {"hypothesis": "H_donor_statistics", "value": "uncorrelated"},
        "donor_reduction": {"hypothesis": "H_donor_mirror", "value": "single_effective_sheet"},
        "background_geometry": geom,
        "background": {"mode": "calibrate", "AlGaAs_over_GaAs": {"hypothesis": "H_bg_barrier_over_well", "value": 2.0, "inline": H_RATIO}},
        "roughness": {"hypothesis": "H_roughness_omitted", "value": "omitted"},
        "mechanisms": ["remote", "background"],
        "approximation": {"hypothesis": "H_born_rpa", "value": "born_rpa_T0_no_local_field", "inline": H_BORN},
    }


def main():
    parent = sm.build(SHEET, central_request(), name="central")
    cal = sm.calibrate(parent, fitted_to="mu_B0_m2_per_Vs", gate_attestation=GATE, name="central-born-calibrated")
    models = {"central-pending": parent, "central-born-calibrated": cal}
    for f in SCALES:
        models[f"nbg-x{f:g}"] = sm.scale_background(cal, f, name=f"central-born-calibrated-nbg-x{f:g}")
    OUT.mkdir(parents=True, exist_ok=True)
    head = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, text=True).strip()
    lines = ["# runs/sample-model/csathy-711: frozen sample models (node sample-model). Each .json is self-describing and hash-checked;",
             "# this sidecar is an index only. Forward = dis-donors-2 Born/RPA T = 0 through sample_model.forward().",
             f'git_head = "{head}"', 'code = "src/sample-model/build_csathy711.py"', f'forward_code_sha256 = "{sm._forward_code()["sha256"]}"', ""]
    for label, fm in models.items():
        sm.write(fm, OUT / f"{label}.json", overwrite=True)
        back = sm.load(OUT / f"{label}.json")
        assert back.sha256 == fm.sha256
        lines += [f"[models.{label.replace('.', 'p')}]", f'file = "{label}.json"', f'sha256 = "{fm.sha256}"', f'background_state = "{fm.background_state}"',
                  f'parent_sha256 = "{fm.body["lineage"]["parent_sha256"] or ""}"']
        if fm.background_state != "pending_calibration":
            out = sm.forward(back)
            lines += [f"n_bg_GaAs_per_m3 = {fm.q('n_bg_GaAs_per_m3')!r}", f"n_bg_AlGaAs_per_m3 = {fm.q('n_bg_AlGaAs_per_m3')!r}",
                      f"mu_m2_per_Vs = {out['mu_m2_per_Vs']!r}", f"tau_q_ps = {out['tau_q_s'] * 1e12!r}"]
            print(f"{label:28s} {fm.sha256[:12]}  n_bg_GaAs = {fm.q('n_bg_GaAs_per_m3'):.9e} m^-3  mu = {out['mu_m2_per_Vs'] * 1e4 / 1e6:.6f}e6 cm^2/Vs  "
                  f"tau_q = {out['tau_q_s'] * 1e12:.4f} ps")
        else:
            print(f"{label:28s} {fm.sha256[:12]}  (pending calibration)")
        lines.append("")
    (OUT / "sidecar.toml").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
