"""Produce runs/cl-ed-sphere-b/benchmark.csv (node cl-ed-sphere-b).

Usage: .venv/bin/python src/cl-ed-sphere-b/benchmark.py [--only SUBSTR]
Energies in E_C; eps_incl_bg = (E_int - N^2/(2 sqrt(Q)))/N.
"""
import os
import subprocess
import sys
import time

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
        mE = [mult[i][0] if i < len(mult) else "" for i in range(5)]
        mL = [mult[i][1] if i < len(mult) else "" for i in range(5)]
        mDeg = [mult[i][2] if i < len(mult) else "" for i in range(5)]
        rows.append([kind, nu, N, twoQ, S, twoQ + 1, r["dim"], r["twoM"],
                     f"{E0:.10f}", fmt_L(L0), f"{eps:.10f}", f"{gap:.10f}"]
                    + [f"{x:.10f}" if x != "" else "" for x in mE]
                    + [fmt_L(x) if x != "" else "" for x in mL] + mDeg)
        print(f"{tag}: dim={r['dim']} E0={E0:.8f} L0={fmt_L(L0)} eps={eps:.8f} "
              f"gap={gap:.8f} ({time.time()-t0:.1f}s)", flush=True)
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
        f.write(f"# code: src/cl-ed-sphere-b/benchmark.py + sphere_ed.py; commit {commit}\n")
        f.write("# units: energies in E_C = e^2/(4 pi eps eps0 lB); R = sqrt(Q) lB; 2Q = nu^-1 N - S (dictionary shifts)\n")
        f.write("# E0_int: raw two-body interaction energy of the ground state (total, not per particle)\n")
        f.write("# eps_incl_bg = (E0_int - N^2/(2 sqrt(Q)))/N  [background: electron-bg -N^2/R plus bg self-energy +N^2/(2R), R=sqrt(Q)]\n")
        f.write("# E_mult_i/L_mult_i/deg_mult_i: i-th distinct multiplet (i=1 is the ground multiplet); deg = count in this Lz sector\n")
        f.write("# neutral_gap = E_mult_2 - E_mult_1 at fixed N, 2Q (dictionary neutral gap when ground state is L=0)\n")
        f.write("# sector: fixed Lz with 2*Lz = sector_2Lz (0, or 1 when Lz=0 does not exist); L from explicit L^2 operator\n")
        f.write("# kind: main = shift flux; quasihole = 2Q_main+1; quasiparticle = 2Q_main-1 (nu=1/3 only)\n")
        cols = (["kind", "nu", "N", "twoQ", "shift_S", "norb", "dim_sector",
                 "sector_2Lz", "E0_int", "L0", "eps_incl_bg", "neutral_gap"]
                + [f"E_mult_{i}" for i in range(1, 6)]
                + [f"L_mult_{i}" for i in range(1, 6)]
                + [f"deg_mult_{i}" for i in range(1, 6)])
        f.write(",".join(cols) + "\n")
        for row in rows:
            f.write(",".join(str(x) for x in row) + "\n")
    vpath = os.path.join(OUTDIR, f"pseudopotentials{suffix}.csv")
    with open(vpath, "w") as f:
        f.write(f"# sphere Coulomb pseudopotentials V_L (E_C), LLL; commit {commit}\n")
        f.write("# method: north-pole-fixed M-summed pair density, Gauss-Jacobi integral (src/cl-ed-sphere-b/sphere_ed.py)\n")
        f.write("twoQ,L,m_rel,V_L\n")
        for row in vrows:
            f.write(",".join(str(x) for x in row) + "\n")
    print("wrote", path, "and", vpath, flush=True)


if __name__ == "__main__":
    main()
