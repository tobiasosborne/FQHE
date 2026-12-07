"""Summary numbers of a trace (validation: reads the measured trace for comparison only).
Usage: .venv/bin/python src/int-first-trace/summarise.py <case>"""
from pathlib import Path
import sys
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
NHE = 1.01e11 * 1e4 * 6.62607015e-34 / 1.602176634e-19

def load(case):
    lines = [l for l in open(ROOT / f"runs/int-first-trace/trace/{case}.csv") if not l.startswith("#")]
    keys = lines[0].strip().split(",")
    rows = [l.strip().split(",") for l in lines[1:]]
    d = {}
    for j, k in enumerate(keys):
        try: d[k] = np.array([float(r[j]) for r in rows])
        except ValueError: d[k] = np.array([r[j] for r in rows])
    return d

def meas(name, col):
    a = np.array([[float(x) for x in l.strip().split(",")] for l in open(ROOT / "data/samples/csathy-711" / name) if l[:1].isdigit()])
    return a[:, 0], a[:, col]

case = sys.argv[1] if len(sys.argv) > 1 else "bg1.00_steps"
d = load(case); B = d["B_T"]
free = d["pinned_frac"] < 1e-6
dev = d["R_xy_RK"] / (B / NHE) - 1
print(f"{case}: {len(B)} fields")
print(f" classical limit (no pinned cell, {free.sum()} fields): R_xy/(B/ne) - 1 in [{dev[free].min():.2e}, {dev[free].max():.2e}], median {np.median(dev[free]):.2e}")
print(f" Onsager max {d['onsager_dev'].max():.2e}; tile anisotropy |max| {np.abs(d['aniso']).max():.3f}, median {np.median(np.abs(d['aniso'])):.3f}")
print(f" tile current-layer ratio min {d['warning_ratio_tile'].min():.3g} max {d['warning_ratio_tile'].max():.3g}; unresolved {int(d['Rxx_unresolved'].sum())}")
print(f" vdP ratio max {d['warning_ratio_vdp'].max():.3g}, overshoot {int(d['stream_overshoot_vdp'].sum())}; screening dist max {d['dist_bound'].max():.2e}")
Rxx = d["R_xx_ohm"]
print(f" R_xx (Ohm): free-field median {np.median(Rxx[free]):.1f}, range [{Rxx[free].min():.1f}, {Rxx[free].max():.1f}]; overall max {Rxx.max():.1f}")
print(f" rho_xx/r_c free median {np.median(d['rho_xx_RK'][free])/6.840139e-05:.0f}")
bm, rm = meas("rxx.csv", 1)
mi = np.interp(B, bm, rm)
print(f" measured R_xx at the same fields: median {np.median(mi):.1f} Ohm; log10 ratio comp/meas median {np.median(np.log10(np.maximum(Rxx,1e-3)/np.maximum(mi,0.3))):.2f}")
bx, rx = meas("rxy.csv", 2)
mxy = np.interp(B, bx, rx)
print(f" R_xy |comp - meas| (R_K): median {np.median(np.abs(d['R_xy_RK']-mxy)):.4f}, max {np.abs(d['R_xy_RK']-mxy).max():.3f} at {B[np.abs(d['R_xy_RK']-mxy).argmax()]:.2f} T")
for nu in (1, 2/3, 3/5, 4/7, 4/3, 5/3, 2):
    i = np.argmin(np.abs(d["R_xy_RK"] - 1/nu))
    near = np.abs(d["R_xy_RK"] * nu - 1) < 2e-3
    print(f" nu={nu:.4f}: best |R_xy nu -1| = {np.abs(d['R_xy_RK']*nu-1).min():.2e}; min R_xx in plateau window {Rxx[near].min() if near.any() else float('nan'):.3g} Ohm")
