"""int-first-trace: transport over a screening scan -> R_xy(B), R_xx(B) in the van der Pauw model.

Usage: .venv/bin/python src/int-first-trace/run_transport.py <case> <bg_factor> [--procs P] [--every K]
          [--mesh N] [--interp bilinear|pixel] [--eps 1e-2] [--rmult 1] [--tag name]
Reads runs/int-first-trace/screening/<case>/stats.csv and scratch/int-first-trace/maps/<case>/nu_B*.npy,
the zero-field Born mobility at <bg_factor> from runs/int-first-trace/potential/lifetimes.csv (LC2),
writes runs/int-first-trace/trace/<case>[_<tag>].csv with sidecar.
"""
import argparse, hashlib, json, os, subprocess, sys, time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).parent))
import transport_stage as ts  # noqa: E402

COLS = ["B_T", "nu_bar", "R_xy_RK", "R_xx_RK", "R_xy_ohm", "R_xx_ohm", "rho_xy_RK", "rho_xx_RK", "rho_xy_m_RK",
        "rho_xx_m_RK", "sigma_xx_G0", "sigma_xy_G0", "aniso", "rho_sym_off_RK", "onsager_dev", "R_AB_DC_m_RK",
        "warning_ratio_tile", "warning_ratio_vdp", "stream_overshoot_vdp", "Rxx_unresolved", "pinned_frac",
        "pinned_fracs", "dist_bound"]


def read_stats(case):
    rows = []
    for line in open(ROOT / "runs/int-first-trace/screening" / case / "stats.csv"):
        if line.startswith("#") or line.startswith("B_T"):
            continue
        f = line.strip().split(",")
        jumps = [float(x.split(":")[0]) for x in f[12].split(";") if x]
        pins = dict(kv.split("=") for kv in f[11].split(";"))
        rows.append(dict(B=float(f[0]), nu_bar=float(f[1]), dist=float(f[4]), jumps=jumps,
                         pins={k: float(v) for k, v in pins.items()}))
    return rows


def mobility(factor):
    lines = [l for l in open(ROOT / "runs/int-first-trace/potential/lifetimes.csv") if not l.startswith("#")]
    keys = lines[0].strip().split(",")
    for l in lines[1:]:
        d = dict(zip(keys, l.strip().split(",")))
        if abs(float(d["factor"]) - float(factor)) < 1e-9:
            return float(d["mu_cm2Vs"])
    raise KeyError(factor)


def work(args):
    case, row, law, mesh, interp = args
    nu = np.load(ROOT / "scratch/int-first-trace/maps" / case / f"nu_B{row['B']:.4f}.npy").astype(float)
    o = ts.point_at(nu, row["jumps"], law, 4000.0, mesh_n=mesh, interp=interp)
    pinned = {k: v for k, v in row["pins"].items() if k.startswith("pin_") and v > 0}
    unresolved = (o["tile_ratio"] > 1) or (o["vdp_ratio"] > 1) or o["vdp_overshoot"]
    return [row["B"], row["nu_bar"], o["R_xy"], o["R_xx"], o["R_xy"] * ts.R_K, o["R_xx"] * ts.R_K, o["rho_xy"],
            o["rho_xx"], o["rho_xy_m"], o["rho_xx_m"], o["sigma_xx"], o["sigma_xy"], o["aniso"], o["rho_sym_off"],
            o["onsager_dev"], o["R_AB_DC_m"], o["tile_ratio"], o["vdp_ratio"], int(o["vdp_overshoot"]), int(unresolved),
            sum(pinned.values()), ";".join(f"{k[4:]}:{v:.5f}" for k, v in sorted(pinned.items())), row["dist"]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case"); ap.add_argument("bg_factor")
    ap.add_argument("--procs", type=int, default=2); ap.add_argument("--every", type=int, default=1)
    ap.add_argument("--mesh", type=int, default=256); ap.add_argument("--interp", default="bilinear")
    ap.add_argument("--eps", type=float, default=1e-2); ap.add_argument("--rmult", type=float, default=1.0)
    ap.add_argument("--tag", default=""); ap.add_argument("--Bmin", type=float, default=0); ap.add_argument("--Bmax", type=float, default=99)
    a = ap.parse_args()
    n_cm2 = 1.01e11   # sheet inputs.electrons.n_per_cm2 (checked against the screening sidecar below)
    mu0 = mobility(a.bg_factor)
    law = ts.Law(r_c=ts.drude_r_c(n_cm2, mu0) * a.rmult, eps_floor=a.eps)
    rows = [r for r in read_stats(a.case)[::a.every] if a.Bmin <= r["B"] <= a.Bmax]
    t0 = time.time()
    with Pool(a.procs) as p:
        res = p.map(work, [(a.case, r, law, a.mesh, a.interp) for r in rows], chunksize=1)
    out = ROOT / "runs/int-first-trace/trace"; out.mkdir(parents=True, exist_ok=True)
    name = a.case + (f"_{a.tag}" if a.tag else "")
    commit = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, text=True).strip()
    with open(out / f"{name}.csv", "w") as fh:
        fh.write(f"# int-first-trace Route A trace, case={a.case}, n_bg factor={a.bg_factor}, mu0={mu0:.6g} cm^2/Vs, "
                 f"r_c={law.r_c:.6e} R_K (x{a.rmult}), eps_floor={a.eps}, mesh={a.mesh}, interp={a.interp}, commit={commit}\n")
        fh.write("# R_xx = R_AB,DC(+B); R_xy = [R_AC,DB(B) - R_AC,DB(-B)]/2 (dictionary sign); R_K units unless _ohm.\n")
        fh.write("# Rxx_unresolved = 1 where the tile or vdP current-layer ratio > 1 or the vdP stream overshoots (xv-tr-local-b note 4).\n")
        fh.write(",".join(COLS) + "\n")
        for r in res:
            fh.write(",".join(f"{v:.10g}" if isinstance(v, float) else str(v) for v in r) + "\n")
    side = dict(node="int-first-trace", case=a.case, bg_factor=a.bg_factor, mu0_cm2Vs=mu0, law=law.__dict__,
                rmult=a.rmult, mesh=a.mesh, interp=a.interp, every=a.every, commit=commit, seconds=time.time() - t0,
                code=["src/int-first-trace/run_transport.py", "src/int-first-trace/transport_stage.py",
                      "src/xv-tr-local-b/transport.py (read-only)"],
                code_sha256={p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in
                             ["src/int-first-trace/run_transport.py", "src/int-first-trace/transport_stage.py",
                              "src/xv-tr-local-b/transport.py"]},
                screening_sidecar=f"runs/int-first-trace/screening/{a.case}/sidecar.toml")
    (out / f"{name}.json").write_text(json.dumps(side, indent=1))
    print(f"wrote {out / name}.csv ({len(res)} points) in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
