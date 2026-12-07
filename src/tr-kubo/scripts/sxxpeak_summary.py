"""σxx at the LL0 centre from runs/tr-kubo/sxxpeak_*.csv, evaluated at a FIXED energy E_c (not the max
over a noisy curve, which is biased upward): E_c = argmax of the lowest-order (smoothest) curve,
refined by a parabola through its 5 highest points; σxx(E_c) by linear interpolation for each M, with
the interpolated standard error.  usage: .venv/bin/python sxxpeak_summary.py [Ec]"""
import glob, re, sys, json, numpy as np, pandas as pd
out = []
for f in sorted(glob.glob("runs/tr-kubo/sxxpeak_*_L*.csv"), key=lambda f: (f.split("_")[1], int(re.findall(r"_L(\d+)", f)[0]))):
    d = pd.read_csv(f, comment="#"); E = d.E_t.values
    Ms = [int(c[5:]) for c in d.columns if c.startswith("sxx_M")]
    y = d[f"sxx_M{Ms[0]}"].values; i = int(np.argmax(y)); sl = slice(max(i - 2, 0), i + 3)
    c = np.polyfit(E[sl], y[sl], 2); Ec = float(sys.argv[1]) if len(sys.argv) > 1 else -c[1] / (2 * c[0])
    row = dict(file=f, Ec=round(Ec, 4))
    for M in Ms:
        row[f"M{M}"] = round(float(np.interp(Ec, E, d[f"sxx_M{M}"].values)), 3)
        row[f"sem{M}"] = round(float(np.interp(Ec, E, d[f"sem_M{M}"].values)), 3)
    out.append(row); print(row)
json.dump(out, open("runs/tr-kubo/sxxpeak_summary.json", "w"), indent=1)
