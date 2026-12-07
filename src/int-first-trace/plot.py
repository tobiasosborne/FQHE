"""int-first-trace figure: Route A R_xy, R_xx over the measured csathy-711 trace, with provenance table.

Usage: .venv/bin/python src/int-first-trace/plot.py
Reads runs/int-first-trace/trace/*.csv (whatever exists) and the measured trace (validation/plot only, Rule 2).
Writes runs/int-first-trace/figure/first_trace.{pdf,png}, maps.{pdf,png}, provenance.csv.
"""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
TR = ROOT / "runs/int-first-trace/trace"
OUT = ROOT / "runs/int-first-trace/figure"
R_K = 6.62607015e-34 / 1.602176634e-19**2
N_CM2 = 1.01e11
NHE = N_CM2 * 1e4 * 6.62607015e-34 / 1.602176634e-19          # n h/e in T

INK, MEAS, CENT, BAND = "#1b1b1b", "#1b1b1b", "#c2410c", "#fdba74"


def load_meas(name):
    rows = [l.strip().split(",") for l in open(ROOT / "data/samples/csathy-711" / name) if l[:1].isdigit()]
    return np.array([[float(x) for x in r] for r in rows])


def load_trace(name):
    p = TR / f"{name}.csv"
    if not p.exists():
        return None
    lines = [l for l in open(p) if not l.startswith("#")]
    keys = lines[0].strip().split(",")
    data = {k: [] for k in keys}
    for l in lines[1:]:
        for k, v in zip(keys, l.strip().split(",")):
            try:
                data[k].append(float(v))
            except ValueError:
                data[k].append(v)
    return {k: np.array(v) for k, v in data.items()}


def band(central, others, key):
    lo, hi = central[key].copy(), central[key].copy()
    for o in others:
        y = np.interp(central["B_T"], o["B_T"], o[key])
        lo, hi = np.minimum(lo, y), np.maximum(hi, y)
    return lo, hi


def fraction_ticks(ax):
    fr = [(2, "2"), (5 / 3, "5/3"), (8 / 5, "8/5"), (7 / 5, "7/5"), (4 / 3, "4/3"), (1, "1"), (2 / 3, "2/3"),
          (3 / 5, "3/5"), (4 / 7, "4/7"), (1 / 2, "1/2")]
    top = ax.secondary_xaxis("top")
    top.set_xticks([NHE / f for f, _ in fr if 2 <= NHE / f <= 8.4])
    top.set_xticklabels([l for f, l in fr if 2 <= NHE / f <= 8.4], fontsize=7.5)
    top.set_xlabel(r"$\bar\nu = nh/(eB)$ (stated $n$)", fontsize=8)


ABSENT = [(7 / 11, "7/11"), (4 / 5, "4/5"), (5 / 9, "5/9"), (6 / 11, "6/11")]

PROV = [
    ("m*, ε, g*", "gt-materials (accepted)", "literature"),
    ("n, w = 49 nm, T = 7.6 mK", "sheet (stated)", "stated"),
    ("envelope", "inf. square well, no Hartree", "modelled"),
    ("donors N_d = n, d = 256.6 nm", "sheet scans, central", "modelled"),
    ("n_bg (well 7.23e12 cm⁻³)", "cal. on μ(B=0), provisional (Born)", "CALIBRATED"),
    ("roughness", "omitted", "modelled"),
    ("V_dis tile 4 µm, 256²", "dis-donors-2 (accepted), 1 seed", "computed"),
    ("μ(ν) jumps D·Δ_c", "cl-gaps steps tables", "DRAFT"),
    ("ν(r), T = 0", "dis-screening", "DRAFT"),
    ("σ(r): ρxy=R_K/ν, ρxx=1/(neμ₀)", "this node LC1–LC3", "modelled"),
    ("homogenise + vdP square", "xv-tr-local-b (accepted)", "computed*"),
    ("corner contacts, arm .01 W", "H_vdp_corner_contacts", "modelled"),
]


def text_column(ax, cen, sens):
    y = 1.0
    def line(t, dy=0.022, **kw):
        nonlocal y
        ax.text(0.0, y, t, transform=ax.transAxes, va="top", fontsize=kw.pop("fs", 7.4), **kw); y -= dy
    line("Fractions with a clean-energy jump (cl-gaps, draft)", fs=8.2, weight="bold")
    line("2, 5/3, 8/5, 11/7, 10/7, 7/5, 4/3, 1, 2/3, 3/5, 4/7", dy=0.03)
    line("Seen in the measured trace but ABSENT from the model", fs=8.2, weight="bold")
    line("7/11 (6.59 T)  — no clean numerics, no jump", color="#6d28d9", weight="bold", fs=8.2)
    line("4/5 (5.22 T), 5/9 (7.52 T), 6/11 (7.66 T)", color="#6d28d9")
    line("(also 5/7, 2/7, 1/5 not computed; >ν=1 only H-spin copies)", dy=0.035)
    line("n_bg variants: " + (", ".join(k.replace("_steps", "").replace("bg", "×") for k in sens) if sens else "not yet computed") +
         ("" if sens else "  (central ×1 only)"), dy=0.035)
    line("Provenance", fs=8.2, weight="bold")
    for ing, src, st in PROV:
        col = {"CALIBRATED": "#b45309", "DRAFT": "#b91c1c", "modelled": "#525252"}.get(st, "#15803d")
        ax.text(0.0, y, ing, transform=ax.transAxes, va="top", fontsize=6.9)
        ax.text(0.80, y, st, transform=ax.transAxes, va="top", ha="left", fontsize=6.6, color=col, weight="bold")
        ax.text(0.03, y - 0.017, src, transform=ax.transAxes, va="top", fontsize=6.2, color="#525252", style="italic")
        y -= 0.04
    y -= 0.01
    unres = int(cen["Rxx_unresolved"].sum())
    line(f"* R_xx flagged UNRESOLVED at {unres}/{len(cen['B_T'])} fields:", fs=7.2, color="#b91c1c")
    line("  tile current layers r/|∇ρxy| ≪ mesh (ratio ≫ 1).", fs=7.2, color="#b91c1c")
    line("Nothing here is accepted. Not tuned to the trace.", fs=7.2, dy=0.03)
    line("Checks: SdH τ_q not possible (trace starts at 2 T);", fs=7.0)
    line("μ(B=0) calibrated, hence not a check.", fs=7.0)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    mxx, mxy = load_meas("rxx.csv"), load_meas("rxy.csv")
    cen = load_trace("bg1.00_steps")
    sens = {k: load_trace(k) for k in ["bg0.50_steps", "bg1.25_steps", "bg2.00_steps", "bg1.00_steps_plus", "bg1.00_steps_minus"]}
    sens = {k: v for k, v in sens.items() if v is not None}
    if cen is None:
        sys.exit("no central trace yet")
    plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
    fig = plt.figure(figsize=(12.6, 8.8))
    gs = fig.add_gridspec(3, 2, width_ratios=[2.0, 1.15], height_ratios=[3, 3, 1.4], hspace=0.08, wspace=0.04)
    a = fig.add_subplot(gs[0, 0]); b = fig.add_subplot(gs[1, 0], sharex=a); c = fig.add_subplot(gs[2, 0], sharex=a)
    tx = fig.add_subplot(gs[:, 1]); tx.axis("off")
    plt.setp(a.get_xticklabels(), visible=False); plt.setp(b.get_xticklabels(), visible=False)
    for ax in (a, b):   # fractions seen in the measurement but absent from the model
        for nu_abs, lab in ABSENT:
            Bx = NHE / nu_abs
            ax.axvspan(Bx - 0.03, Bx + 0.03, color="#7c3aed" if lab == "7/11" else "#c4b5fd", alpha=0.35 if lab == "7/11" else 0.25, lw=0)
    a.annotate("7/11 seen, ABSENT\nfrom the model", xy=(NHE / (7 / 11), 1 / (7 / 11)), xytext=(6.75, 1.25),
               fontsize=7.5, color="#6d28d9", arrowprops=dict(arrowstyle="-", color="#6d28d9", lw=0.6))
    # (a) Hall
    for f, l in [(2, "2"), (5 / 3, "5/3"), (8 / 5, "8/5"), (7 / 5, "7/5"), (4 / 3, "4/3"), (1, "1"), (2 / 3, "2/3"), (3 / 5, "3/5"), (4 / 7, "4/7")]:
        a.axhline(1 / f, color="#d4d4d4", lw=0.5, zorder=0)
        a.text(8.06, 1 / f, l, va="center", fontsize=6.5, color="#737373")
    Bc = np.linspace(2, 8, 50)
    a.plot(Bc, Bc / NHE, ls=(0, (4, 3)), color="#a3a3a3", lw=0.8, label=r"classical $B/(ne)$")
    if sens:
        lo, hi = band(cen, sens.values(), "R_xy_RK")
        a.fill_between(cen["B_T"], lo, hi, color=BAND, lw=0, alpha=0.8, label=r"spread: $n_{bg}\times\{0.5,1.25,2\}$, cl-gaps $\pm$")
    a.plot(mxy[:, 0], mxy[:, 2], color=MEAS, lw=0.8, label="measured (Hussain et al. 2025, 7.6 mK)")
    a.plot(cen["B_T"], cen["R_xy_RK"], color=CENT, lw=1.4, label=r"Route A, $n_{bg}$ calibrated (provisional, Born)")
    a.set_ylabel(r"$R_{xy}$ ($h/e^2$)")
    a.set_ylim(0.45, 2.0)
    a.legend(loc="upper left", fontsize=7, frameon=False)
    fraction_ticks(a)
    a.text(0.995, 0.02, "(a)", transform=a.transAxes, ha="right", fontsize=9)
    # (b) R_xx, log
    mR = np.where(mxx[:, 1] > 0.3, mxx[:, 1], np.nan)
    b.plot(mxx[:, 0], mR, color=MEAS, lw=0.7, label=r"measured $R_{xx}$ (values $\leq 0.3\,\Omega$ not shown)")
    if sens:
        lo, hi = band(cen, sens.values(), "R_xx_ohm")
        b.fill_between(cen["B_T"], np.maximum(lo, 1e-3), hi, color=BAND, lw=0, alpha=0.8)
    unres = cen["Rxx_unresolved"] > 0
    b.plot(cen["B_T"], cen["R_xx_ohm"], color=CENT, lw=1.2,
           ls="-" if not unres.any() else (0, (1, 1.2)),
           label=r"Route A $R_{AB,DC}$" + (" — UNRESOLVED (current-layer ratio > 1)" if unres.all() else ""))
    for k, v in [("pixel", "pixel tiles"), ("mesh512", "mesh 512"), ("eps1e-3", r"floor $\epsilon=10^{-3}$"), ("rc1000", r"$r_c\times 1000$")]:
        t = load_trace(f"bg1.00_steps_{k}")
        if t is not None:
            b.plot(t["B_T"], t["R_xx_ohm"], "o", ms=2.3, mfc="none", mew=0.6, label=f"check: {v}")
    b.set_yscale("log")
    b.set_ylim(0.3, 2e4)
    b.set_ylabel(r"$R_{xx}$ ($\Omega$)")
    b.legend(loc="upper left", fontsize=6.8, frameon=False, ncol=2)
    b.text(0.995, 0.02, "(b)", transform=b.transAxes, ha="right", fontsize=9)
    # (c) pinned area per filling
    fills = {}
    for i, s in enumerate(cen["pinned_fracs"]):
        for kv in str(s).split(";"):
            if ":" in kv:
                k, v = kv.split(":")
                fills.setdefault(k, np.zeros(len(cen["B_T"])))[i] = float(v)
    cmap = plt.get_cmap("tab10")
    for j, (k, v) in enumerate(sorted(fills.items(), key=lambda kv: -float(kv[0]))):
        if v.max() > 0.01:
            c.plot(cen["B_T"], v, lw=1.0, color=cmap(j % 10), label=r"$\nu=$" + k)
    c.axhline(0.5, color="#a3a3a3", lw=0.6, ls=":")
    c.set_ylim(0, 1.3)
    c.set_ylabel("pinned area\nfraction")
    c.set_xlabel(r"$B$ (T)")
    c.legend(fontsize=6.3, frameon=False, ncol=5, loc="upper center", bbox_to_anchor=(0.5, 1.02))
    c.text(0.995, 0.75, "(c)", transform=c.transAxes, ha="right", fontsize=9)
    c.set_xlim(2, 8.25)
    text_column(tx, cen, sens)
    fig.suptitle("csathy-711 (T-A): Route A first trace vs measurement — DRAFT diagnostic, not a prediction", fontsize=10, y=0.995)
    fig.savefig(OUT / "first_trace.pdf", bbox_inches="tight")
    fig.savefig(OUT / "first_trace.png", dpi=170, bbox_inches="tight")
    print("wrote", OUT / "first_trace.png")


def maps(case="bg1.00_steps", fields=(2.5, 3.0, 4.2, 5.0, 6.2, 7.9)):
    """nu(r) on the 4 um tile at selected fields; pinned cells drawn flat in their plateau colour."""
    mdir = ROOT / "scratch/int-first-trace/maps" / case
    avail = sorted(float(p.stem[4:]) for p in mdir.glob("nu_B*.npy"))
    if not avail:
        return
    chosen = [min(avail, key=lambda b: abs(b - f)) for f in fields]
    fig, axs = plt.subplots(2, 3, figsize=(7.2, 5.0))
    for ax, B in zip(axs.ravel(), chosen):
        nu = np.load(mdir / f"nu_B{B:.4f}.npy").astype(float)
        pin = np.load(mdir / f"pin_B{B:.4f}.npy") > 0.5
        nb = NHE / B
        im = ax.imshow(nu.T, origin="lower", extent=(0, 4, 0, 4), cmap="RdBu_r", vmin=nb - 0.12, vmax=nb + 0.12)
        ax.contour(np.linspace(0, 4, nu.shape[0]), np.linspace(0, 4, nu.shape[1]), pin.T.astype(float), levels=[0.5],
                   colors="k", linewidths=0.5)
        ax.set_title(rf"$B={B:.2f}$ T, $\bar\nu={nb:.3f}$, pinned {pin.mean():.0%}", fontsize=7.5)
        ax.set_xticks([0, 2, 4]); ax.set_yticks([0, 2, 4])
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03); cb.ax.tick_params(labelsize=6)
    for ax in axs[1]:
        ax.set_xlabel(r"$x$ (µm)")
    for ax in axs[:, 0]:
        ax.set_ylabel(r"$y$ (µm)")
    fig.suptitle(r"local filling $\nu(\mathbf{r})$ (colour, $\bar\nu\pm0.12$); black contour: pinned (incompressible) cells", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(OUT / "maps.pdf", bbox_inches="tight")
    fig.savefig(OUT / "maps.png", dpi=170, bbox_inches="tight")


if __name__ == "__main__":
    main()
    maps()
