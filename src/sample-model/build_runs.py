"""Frozen sample models of the three named targets (node sample-model).  Replaces build_csathy711.py.

Writes runs/sample-model/<sample>/*.json and a sidecar.toml index per sample:
  csathy-711 (T-A)       central-pending.json            every hypothesis fixed, background density pending calibration
                         central-born-calibrated.json    calibrate(parent, fitted_to = mu(B = 0)) through dis-donors-2 (Born, PROVISIONAL)
                         nbg-x0.5/x1.25/x2.json          scale_background(calibrated, f): separate models, separate hashes
  chung-2021-n1.0 (T-B)  central-declared-bg.json        central hypotheses with the sheet's central declared background pair (mobility is a CHECK)
                         central-pending.json            the same with the background pending calibration (no gate ruling for T-B: not calibrated)
  nakamura-2020 (T-C)    central-declared-bg.json        single-well simplification, modelled n and T, central declared background pair
Run:  bin/light -- .venv/bin/python src/sample-model/build_runs.py
"""
import subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sample_model as sm  # noqa: E402
import sample_requests as rq  # noqa: E402

ROOT = sm.ROOT
OUT = ROOT / "runs/sample-model"
SCALES = (0.5, 1.25, 2.0)
GATE = ("advisor ruling 2026-12-07 (wave brief for cal-csathy-711; NORTHSTAR.md 'Background impurities'): provisional stage-1 Born "
        "calibration permitted on the accepted dis-donors-2 with the xv-mobility Born cross-check (16 scan points, 2.3e-4 relative); "
        "the Born approximation itself is provisional")


def models():
    out = {}
    par = sm.build(rq.SHEETS["csathy-711"], rq.csathy711(), name="central")
    cal = sm.calibrate(par, fitted_to="mu_B0_m2_per_Vs", gate_attestation=GATE, name="central-born-calibrated")
    out["csathy-711"] = {"central-pending": par, "central-born-calibrated": cal}
    for f in SCALES:
        out["csathy-711"][f"nbg-x{f:g}"] = sm.scale_background(cal, f, name=f"central-born-calibrated-nbg-x{f:g}")
    out["chung-2021-n1.0"] = {"central-declared-bg": sm.build(rq.SHEETS["chung-2021-n1.0"], rq.chung2021("declared_pair"), name="central-declared-bg"),
                              "central-pending": sm.build(rq.SHEETS["chung-2021-n1.0"], rq.chung2021("calibrate"), name="central")}
    out["nakamura-2020"] = {"central-declared-bg": sm.build(rq.SHEETS["nakamura-2020"], rq.nakamura2020(), name="central-declared-bg")}
    return out


def main():
    head = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, text=True).strip()
    for sample, ms in models().items():
        d = OUT / sample
        d.mkdir(parents=True, exist_ok=True)
        lines = [f"# runs/sample-model/{sample}: frozen sample models (node sample-model). Each .json is self-describing and hash-checked;",
                 "# this sidecar is an index only. Forward = dis-donors-2 Born/RPA T = 0 through sample_model.forward().",
                 f'git_head = "{head}"', 'code = "src/sample-model/build_runs.py"', f'forward_code_sha256 = "{sm._forward_code()["sha256"]}"', ""]
        for label, fm in ms.items():
            sm.write(fm, d / f"{label}.json", overwrite=True)
            back = sm.load(d / f"{label}.json")
            assert back.sha256 == fm.sha256 and back.raw == fm.raw
            lines += [f"[models.{label.replace('.', 'p')}]", f'file = "{label}.json"', f'sha256 = "{fm.sha256}"', f'background_state = "{fm.background_state}"',
                      f'parent_sha256 = "{fm.body["lineage"]["parent_sha256"] or ""}"']
            if fm.background_state != "pending_calibration":
                o = sm.forward(back)
                lines += [f"n_bg_GaAs_per_m3 = {fm.q('n_bg_GaAs_per_m3')!r}", f"n_bg_AlGaAs_per_m3 = {fm.q('n_bg_AlGaAs_per_m3')!r}",
                          f"mu_m2_per_Vs = {o['mu_m2_per_Vs']!r}", f"tau_q_ps = {o['tau_q_s'] * 1e12!r}"]
                stated = fm.body["quantities"].get("mu_B0_m2_per_Vs")
                print(f"{sample:16s} {label:24s} {fm.sha256[:12]}  n_bg_GaAs = {fm.q('n_bg_GaAs_per_m3'):.9e} m^-3  mu = {o['mu_m2_per_Vs'] * 1e4 / 1e6:.6f}e6 cm^2/Vs"
                      f"{'' if stated is None else f' (stated {stated['value'] * 1e4 / 1e6:g}e6)'}  tau_q = {o['tau_q_s'] * 1e12:.4f} ps")
            else:
                print(f"{sample:16s} {label:24s} {fm.sha256[:12]}  (pending calibration)")
            lines.append("")
        (d / "sidecar.toml").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
