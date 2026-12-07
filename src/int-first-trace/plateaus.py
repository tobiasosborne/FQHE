"""Plateau windows: contiguous B ranges where |R_xy/(R_K/nu_k) - 1| < tol, for measured and computed traces.
Usage: .venv/bin/python src/int-first-trace/plateaus.py [trace_case ...]   (validation only; reads the measured trace)"""
from pathlib import Path
import sys
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
FR = [(2, "2"), (5/3, "5/3"), (8/5, "8/5"), (11/7, "11/7"), (10/7, "10/7"), (7/5, "7/5"), (4/3, "4/3"), (1, "1"),
      (2/3, "2/3"), (3/5, "3/5"), (4/7, "4/7"), (5/9, "5/9"), (7/11, "7/11"), (4/5, "4/5")]

def windows(B, rxy, tol):
    out = {}
    for nu, lab in FR:
        ok = np.abs(rxy * nu - 1) < tol
        if not ok.any():
            continue
        # longest contiguous run
        best, cur, start = (0, 0, 0), 0, 0
        for i, o in enumerate(ok):
            if o:
                if cur == 0: start = i
                cur += 1
                if cur > best[0]: best = (cur, start, i)
            else:
                cur = 0
        out[lab] = (B[best[1]], B[best[2]])
    return out

def measured():
    rows = [l.strip().split(",") for l in open(ROOT / "data/samples/csathy-711/rxy.csv") if l[:1].isdigit()]
    a = np.array([[float(x) for x in r] for r in rows]); return a[:, 0], a[:, 2]

def computed(case):
    lines = [l for l in open(ROOT / f"runs/int-first-trace/trace/{case}.csv") if not l.startswith("#")]
    k = lines[0].strip().split(","); d = np.array([[float(x) for x in l.split(",")[:4]] for l in lines[1:]])
    return d[:, 0], d[:, 2]

if __name__ == "__main__":
    for tol in (2e-3, 1e-2):
        print(f"tol = {tol}")
        srcs = [("measured", *measured())] + [(c, *computed(c)) for c in sys.argv[1:]]
        for name, B, r in srcs:
            w = windows(B, r, tol)
            print(f"  {name:22s} " + "  ".join(f"{k}:[{a:.2f},{b:.2f}]({b-a:.2f})" for k, (a, b) in w.items()))
