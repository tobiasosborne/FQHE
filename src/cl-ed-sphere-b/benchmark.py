"""Produce runs/cl-ed-sphere-b/benchmark.csv (node cl-ed-sphere-b).

Usage: .venv/bin/python src/cl-ed-sphere-b/benchmark.py [--only SUBSTR]
Energies in E_C; eps_incl_bg = (E_int - N^2/(2 sqrt(Q)))/N.
"""
import hashlib
import os
import subprocess
import sys
import time
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sphere_ed as se

OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      "..", "..", "runs", "cl-ed-sphere-b")

CASES = []  # (kind, nu_num, nu_den, N, twoQ or None, k)
for N in range(4, 11):
    CASES.append(("main", 1, 3, N, None, 22))
for N in range(4, 11):
    tq, _ = se.twoQ_for(1, 3, N)
    CASES.append(("quasihole", 1, 3, N, tq + 1, 10))
    CASES.append(("quasiparticle", 1, 3, N, tq - 1, 10))
for N in (6, 8, 10):
    CASES.append(("main", 2, 5, N, None, 22))
for N in (6, 8, 10):
    CASES.append(("main", 2, 3, N, None, 22))
for N in range(4, 8):
    CASES.append(("main", 1, 5, N, None, 22))
for N in (6, 9):
    CASES.append(("main", 3, 7, N, None, 22))


def source_hash():
    """sha256 (first 16 hex) of the two producing source files.

    The git commit alone cannot identify uncommitted source (the previous
    headers cited a commit predating these files); this content hash can.
    """
    here = os.path.dirname(os.path.abspath(__file__))
    h = hashlib.sha256()
    for name in ("sphere_ed.py", "benchmark.py"):
        with open(os.path.join(here, name), "rb") as f:
            h.update(f.read())
    return h.hexdigest()[:16]


def fmt_L(x):
    """0.0 -> '0', 2.5 -> '2.5'."""
    return str(int(x)) if float(x) == int(x) else f"{float(x):.1f}"


def main():
    only = None
    if "--only" in sys.argv:
        only = sys.argv[sys.argv.index("--only") + 1]
    os.makedirs(OUTDIR, exist_ok=True)
    try:
        commit = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"], text=True).strip()
    except Exception:
        commit = "unknown"
    rows = []
    vrows = []
    seen_twoQ = set()
    for (kind, nn, nd, N, tq_override, k) in CASES:
        nu = f"{nn}/{nd}"
        tq_main, S = se.twoQ_for(nn, nd, N)
        twoQ = tq_main if tq_override is None else tq_override
        tag = f"{kind} nu={nu} N={N} 2Q={twoQ}"
        if only and only not in tag:
            continue
        t0 = time.time()
        r = se.spectrum(N, twoQ, k=k)
        mult = se.multiplets(r["energies"], r["L"])
        E0 = float(r["energies"][0])
        L0 = se.round_L(r["L"][0])
        eps = (E0 + se.background_shift(N, twoQ)) / N
        gap = (mult[1][0] - mult[0][0]) if len(mult) > 1 else float("nan")
        # n_def = p(Nphi + S) - D N for nu = p/D (dictionary): 0 parent,
        # +1 one quasihole, -1 one quasiparticle (nu=1/3 charged rows).
        frac = Fraction(nn, nd)
        n_def = frac.numerator * (twoQ + S) - frac.denominator * N
        # neutral_gap is the dictionary neutral gap only for the parent
        # (main, L0=0) rows; on charged rows the same energy difference is
        # merely an in-sector excitation of a charged system and is
        # reported only in in_sector_gap, never as neutral_gap.
        neutral_gap = f"{gap:.10f}" if kind == "main" else ""
        mE = [mult[i][0] if i < len(mult) else "" for i in range(5)]
        mL = [mult[i][1] if i < len(mult) else "" for i in range(5)]
        mDeg = [mult[i][2] if i < len(mult) else "" for i in range(5)]
        rows.append([kind, nu, N, twoQ, S, n_def, twoQ + 1, r["dim"], r["twoM"],
                     f"{E0:.10f}", fmt_L(L0), f"{eps:.10f}", neutral_gap,
                     f"{gap:.10f}"]
                    + [f"{x:.10f}" if x != "" else "" for x in mE]
                    + [fmt_L(x) if x != "" else "" for x in mL] + mDeg)
        print(f"{tag}: dim={r['dim']} E0={E0:.8f} L0={fmt_L(L0)} eps={eps:.8f} "
              f"gap={gap:.8f} maxLresid={np.max(r['L_residuals']):.2e} "
              f"({time.time()-t0:.1f}s)", flush=True)
        if twoQ not in seen_twoQ:
            seen_twoQ.add(twoQ)
            V = se.pseudopotentials(twoQ)
            for L in range(twoQ + 1):
                if (twoQ - L) % 2 == 1:
                    vrows.append([twoQ, L, twoQ - L, f"{V[L]:.12f}"])
    suffix = "" if not only else f"-{only}"
    path = os.path.join(OUTDIR, f"benchmark{suffix}.csv")
    with open(path, "w") as f:
        f.write("# cl-ed-sphere-b benchmark: sphere ED, LLL, spin-polarised, chord Coulomb\n")
        f.write(f"# code: src/cl-ed-sphere-b/benchmark.py + sphere_ed.py; commit {commit}; source sha256[:16] {source_hash()}\n")
        f.write("# units: energies in E_C = e^2/(4 pi eps eps0 lB) of each row's own sector (lB from that row's 2Q); R = sqrt(Q) lB; 2Q = nu^-1 N - S (dictionary shifts)\n")
        f.write("# E0_int and E_mult_i: raw two-body LLL interaction energies only (total, not per particle; no cyclotron/kinetic term, no background)\n")
        f.write("# eps_incl_bg = (E0_int - N^2/(2 sqrt(Q)))/N  [uniform +Ne background: electron-bg -N^2/R plus bg self-energy +N^2/(2R), R=sqrt(Q), in this sector's unit; Fano et al. convention, text after Eq. (22)]\n")
        f.write("# E_mult_i/L_mult_i/deg_mult_i: i-th distinct multiplet (i=1 is the ground multiplet); deg = count in this Lz sector\n")
        f.write("# neutral_gap: dictionary neutral gap E_mult_2 - E_mult_1 at fixed N, 2Q, filled only on main (parent, L0=0, n_def=0) rows; in_sector_gap: the same difference on every row, on charged rows only an in-sector excitation of a charged system\n")
        f.write("# n_def = p(2Q + S) - D N for nu=p/D (dictionary): 0 parent, +1 quasihole row, -1 quasiparticle row\n")
        f.write("# sector: fixed minimal-|Lz| with 2*Lz = sector_2Lz (0, or 1 when Lz=0 does not exist), containing one state per copy of each L multiplet; L from L^2 diagonalised within degenerate energy eigenspaces (joint H/L^2 eigenvectors, residual-checked)\n")
        f.write("# kind: main = shift flux; quasihole = 2Q_main+1; quasiparticle = 2Q_main-1 (nu=1/3 only). Charged-sector ground multiplets here have L0 = N/2, the multiplet Fano et al. select with their Eq. (48) starting vectors in |Lz| = N/2 blocks (Tables II/III); Fano proper energies and the parent-unit conversion are in comparison_groundtruth.csv, not in this file\n")
        cols = (["kind", "nu", "N", "twoQ", "shift_S", "n_def", "norb", "dim_sector",
                 "sector_2Lz", "E0_int", "L0", "eps_incl_bg", "neutral_gap",
                 "in_sector_gap"]
                + [f"E_mult_{i}" for i in range(1, 6)]
                + [f"L_mult_{i}" for i in range(1, 6)]
                + [f"deg_mult_{i}" for i in range(1, 6)])
        f.write(",".join(cols) + "\n")
        for row in rows:
            f.write(",".join(str(x) for x in row) + "\n")
    vpath = os.path.join(OUTDIR, f"pseudopotentials{suffix}.csv")
    with open(vpath, "w") as f:
        f.write(f"# sphere Coulomb pseudopotentials V_L (E_C), LLL; commit {commit}; source sha256[:16] {source_hash()}\n")
        f.write("# method: north-pole-fixed M-summed pair density, Gauss-Jacobi integral (src/cl-ed-sphere-b/sphere_ed.py)\n")
        f.write("twoQ,L,m_rel,V_L\n")
        for row in vrows:
            f.write(",".join(str(x) for x in row) + "\n")
    print("wrote", path, "and", vpath, flush=True)


if __name__ == "__main__":
    main()
