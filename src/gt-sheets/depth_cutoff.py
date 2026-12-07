"""Depth cutoff of the AlGaAs background slabs (hypothesis H_background_regions, barrier_depth_nm): convergence of the dis-donors TRANSPORT rate
(mobility) and QUANTUM rate (tau_q) with the barrier depth on each side, at the central hypotheses of the three sheets with a stated mobility.

C22 Sec. V.1 (p. 5) says contributions from layers with z >~ 200 nm 'have minimal impact on the scattering rate' (transport); this script
tests it for the model used here and, separately, for the quantum lifetime.   Run: bin/light -- .venv/bin/python -I src/gt-sheets/depth_cutoff.py [out.csv]
"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/gt-sheets"))
import hashlib
import sheets, disorder
SHA = hashlib.sha256((ROOT / "src/dis-donors/dis_donors.py").read_bytes()).hexdigest()

DEPTHS = (100.0, 200.0, 400.0, 800.0, 1600.0, 3200.0)


def study(sample, d_nm, nd_cm2, gaas, algaas):
    sh = sheets.load(ROOT / f"data/samples/{sample}/sheet.toml")
    n = sh.input("electrons.n_per_cm2"); w = sh.input("structure.well_width_nm")
    out = []
    for L in DEPTHS:
        r = disorder.rates(disorder.model_from_numbers(n, w, d_nm, nd_cm2, gaas, algaas, depth_nm=L))
        out.append((L, r["mu_total"], r["tau_q_ps"]))
    return out


CASES = [  # central hypotheses of each sheet: (sample, d_s nm, N_d cm^-2, GaAs, AlGaAs) with the HIGH pair (C22 Fig. 2 caption values)
    ("csathy-711", 256.595, 1.01e11, 1.25e13, 2.5e13),
    ("chung-2021-n1.0", 259.395, 1.0e11, 1.25e13, 2.5e13),
    ("pan-2003-n1.0", 220.0, 1.0e11, 1.25e13, 2.5e13),
]

if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "scratch/gt-sheets/depth_cutoff.csv")
    lines = [f"# dis_donors.py sha256 {SHA}", "sample,barrier_depth_nm,mu_cm2Vs,tau_q_ps,mu_rel_to_3200,tauq_rel_to_3200"]
    for case in CASES:
        res = study(*case); mu_ref, tq_ref = res[-1][1], res[-1][2]
        for L, mu, tq in res:
            lines.append(f"{case[0]},{L:g},{mu:.6g},{tq:.6g},{mu/mu_ref - 1:+.3e},{tq/tq_ref - 1:+.3e}")
            print(lines[-1])
    Path(out).write_text("\n".join(lines) + "\n")
    print("wrote", out)
