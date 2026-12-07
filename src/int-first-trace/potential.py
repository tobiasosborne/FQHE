"""int-first-trace: bare disorder potential of csathy-711 on the 4 um tile, at n_bg x {0.5,1,1.25,2}.

Uses dis-donors-2 (accepted) `realise` and `all_lifetimes` read-only, with EXACTLY the modelled choices of
the provisional calibration (src/cal-csathy-711/calibrate.py `fit_entry`): central H_donor_sheet and
H_spacer of the sheet, background in the 49 nm well at n_bg and in 200 nm of AlGaAs on each side at
2 n_bg, uncorrelated donors, roughness omitted. n_bg (well) is read from runs/cal-csathy-711/born.json
(CALIBRATED, PROVISIONAL, Born inversion of mu(B=0)); the barrier/well ratio from the same file.
The same seed is used for every factor: the remote-donor positions and the background white noise are
identical, the background amplitude scales with sqrt(factor).

Usage: .venv/bin/python src/int-first-trace/potential.py [outdir] [seed]
"""
import hashlib, json, subprocess, sys
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/gt-sheets"))
import disorder  # noqa: E402  (gt-sheets reader + dis-donors import, read-only)
import sheets    # noqa: E402

dd = disorder.dd
SAMPLE = ROOT / "data/samples/csathy-711/sheet.toml"
CAL = ROOT / "runs/cal-csathy-711/born.json"
FACTORS = (0.5, 1.0, 1.25, 2.0)
L, N = 4e-6, 256


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def model_sheet(factor, cal=None):
    """dis_donors.Sheet with the calibration's choices and n_bg = factor * calibrated well density."""
    cal = cal or json.loads(CAL.read_text())
    sh = sheets.load(SAMPLE)
    choices = {"H_donor_sheet": "central", "H_spacer": "central"}
    for name in disorder.spec(sh).bg_names or ():
        choices[name] = "central"           # needed by the loader only; replaced below
    model = disorder.load_sheet(sh, choices)
    assert abs(model.choices["H_donor_sheet"] - cal["n_d_total_cm2"]) <= 1e-9 * cal["n_d_total_cm2"]
    assert abs(model.choices["H_spacer"] - cal["setback_from_well_edge_nm"]) < 1e-9
    ratio = cal["n_bg_barrier_cm3"] / cal["n_bg_well_cm3"]
    s = replace(model.sheet, n_bg=factor * cal["n_bg_well_cm3"] * 1e6, bg_slab=(0.0, model.sheet.width),
                bg_barriers=(cal["barrier_depth_each_side_nm"] * 1e-9, ratio))
    return s, model


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "runs/int-first-trace/potential"
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    out.mkdir(parents=True, exist_ok=True)
    cal = json.loads(CAL.read_text())
    mat = disorder.materials()
    commit = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, text=True).strip()
    rows = []
    for f in FACTORS:
        s, model = model_sheet(f, cal)
        lt = dd.all_lifetimes(s, mat)
        r = dd.realise(s, mat, L=L, N=N, seed=seed, include=("remote", "background"))
        rr = dd.realise(s, mat, L=L, N=N, seed=seed, include=("remote",))
        tag = f"{f:.2f}"
        np.save(out / f"U_bg{tag}_meV.npy", r["U_meV"])
        if f == 1.0:
            np.save(out / "U_remote_only_meV.npy", rr["U_meV"])
        rows.append(dict(factor=f, n_bg_well_cm3=f * cal["n_bg_well_cm3"],
                         mu_cm2Vs=lt["total"]["mu_cm2Vs"], tau_t_ps=lt["total"]["tau_t"] * 1e12,
                         tau_q_ps=lt["total"]["tau_q"] * 1e12,
                         tau_q_remote_ps=lt["remote"]["tau_q"] * 1e12, tau_q_bg_ps=lt["background"]["tau_q"] * 1e12,
                         mu_remote=lt["remote"]["mu_cm2Vs"], mu_bg=lt["background"]["mu_cm2Vs"],
                         U_std_meV=float(r["U_meV"].std()), U_remote_std_meV=float(rr["U_meV"].std()),
                         donors=int(len(r["donors_m"]))))
        print(rows[-1])
    with open(out / "lifetimes.csv", "w") as fh:
        keys = list(rows[0])
        fh.write("# dis-donors-2 Born lifetimes (T=0 RPA screening, modelled) at n_bg = factor x calibrated; roughness omitted\n")
        fh.write(",".join(keys) + "\n")
        for row in rows:
            fh.write(",".join(f"{row[k]:.8g}" if isinstance(row[k], float) else str(row[k]) for k in keys) + "\n")
    side = {
        "node": "int-first-trace", "what": "bare electron potential energy (meV), q=0 removed, periodic 4 um tile, 256^2; x along rows (axis 0)",
        "commit": commit, "seed": seed, "box_nm": L * 1e9, "grid": N,
        "calibration_file": str(CAL.relative_to(ROOT)), "calibration_sha256": sha(CAL),
        "calibration_status": cal["status"] + " - node cal-csathy-711 not yet draft when read; Born inversion of mu(B=0)",
        "n_bg_well_cm3_calibrated": cal["n_bg_well_cm3"], "n_bg_barrier_cm3_calibrated": cal["n_bg_barrier_cm3"],
        "n_d_total_cm2": cal["n_d_total_cm2"], "setback_from_well_edge_nm": cal["setback_from_well_edge_nm"],
        "factors": list(FACTORS), "mechanisms": ["remote", "background"], "roughness": "omitted (H_roughness_omitted)",
        "background_realisation": "Gaussian synthesis from the S_bg spectrum (dis-donors realise), not explicit point charges",
        "code": "src/int-first-trace/potential.py", "code_sha256": sha(__file__),
        "dis_donors_sha256": sha(dd.__file__), "sheet_sha256": sha(SAMPLE),
    }
    with open(out / "sidecar.json", "w") as fh:
        json.dump(side, fh, indent=1)


if __name__ == "__main__":
    main()
