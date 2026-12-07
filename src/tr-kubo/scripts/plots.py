"""Figures for nodes/tr-kubo.md from runs/tr-kubo/*.csv.  usage: .venv/bin/python src/tr-kubo/scripts/plots.py"""
import glob, re, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = "runs/tr-kubo"
def rd(f): return pd.read_csv(f, comment="#")

for f in sorted(glob.glob(f"{R}/iqhe_*_L*_M*.csv")):
    d = rd(f); hw = 4 * np.pi / 16
    fig, ax = plt.subplots(2, 1, figsize=(7, 6), sharex=True)
    x = (d.E_t + 4) / hw
    for j, ls in zip(range(3), ["-", "--", ":"]):
        ax[0].plot(x, d[f"sxy_T{j}"], ls, color="C0", label=f"σxy T{j}")
        ax[0].plot(x, d[f"sxx_T{j}"], ls, color="C3", label=f"σxx T{j}")
    for n in range(1, 5): ax[0].axhline(-n, color="0.8", lw=0.5)
    ax[0].set_ylabel("σ (e²/h)"); ax[0].legend(fontsize=7, ncol=3)
    ax[1].plot(x, d.dos); ax[1].set_ylabel("DOS (1/t/site)"); ax[1].set_xlabel("(E+4t)/ħω_c")
    ax[0].set_title(os.path.basename(f), fontsize=8)
    fig.tight_layout(); fig.savefig(f.replace(".csv", ".png"), dpi=110); plt.close(fig)

fs = sorted(glob.glob(f"{R}/fss_M*.csv"), key=lambda f: int(re.findall(r"M(\d+)", f)[0]))
if fs:
    fig, ax = plt.subplots(figsize=(6, 4))
    for f in fs:
        d = rd(f); M = int(re.findall(r"M(\d+)", f)[0])
        ax.errorbar(d.E_t, d.Lambda, d.dLambda, marker="o", ms=3, label=f"M={M}")
    ax.set_xlabel("E (t)"); ax.set_ylabel("Λ = λ_M/M"); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(f"{R}/fss_Lambda.png", dpi=110); plt.close(fig)

ps = sorted(glob.glob(f"{R}/sxxpeak_*_L*.csv"))
if ps:
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for f in ps:
        d = rd(f); kind = "short" if "short" in f else "long"; L = int(re.findall(r"_L(\d+)", f)[0])
        Ms = [int(c[5:]) for c in d.columns if c.startswith("sxx_M")]
        pk = [d[f"sxx_M{M}"].max() for M in Ms]
        ax[0 if kind == "short" else 1].plot(Ms, pk, "o-", label=f"L={L}")
    for a, k in zip(ax, ["short-range", "long-range"]):
        a.set_xscale("log"); a.axhspan(0.55, 0.61, color="0.9"); a.set_title(k); a.set_xlabel("KPM order M"); a.set_ylabel("max_E σxx (e²/h)"); a.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(f"{R}/sxxpeak.png", dpi=110); plt.close(fig)

f = f"{R}/routeb_demo_synthetic.csv"
if os.path.exists(f):
    d = rd(f)
    fig, ax = plt.subplots(figsize=(6, 4)); ax2 = ax.twinx()
    ax.plot(d.B_T, d.rhoxy, "C0o-", label="ρxy"); ax2.plot(d.B_T, d.rhoxx, "C3s-", label="ρxx")
    ax.set_xlabel("B (T)"); ax.set_ylabel("ρxy (h/e²)", color="C0"); ax2.set_ylabel("ρxx (h/e²)", color="C3")
    ax.set_title("Route B demo — SYNTHETIC density map", fontsize=9)
    fig.tight_layout(); fig.savefig(f"{R}/routeb_demo_synthetic.png", dpi=110); plt.close(fig)
print("done")
