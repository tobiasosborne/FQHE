"""Normalisation cross-check: dis_donors with a thin (w -> 0) square well must reproduce the C22 Eq. (1)-(4) thin-layer formula
(same materials, same T=0 screening 1 + q_TF/q for q < 2 k_F). Run: bin/light -- .venv/bin/python -I src/gt-sheets/thin_limit_check.py"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/gt-sheets"))
import mobility_check as mc
n = 1.0e15; d = 259.395e-9; nd = 1.0e15
for w in (0.5e-9, 2.0e-9, 10e-9, 50e-9):
    a = mc.dis_donors_mobility(n, w, d, nd, 1.25e13, 2.5e13)
    b = mc.c22_mobility(n, w, d, nd, 1.25e13, 2.5e13)
    print(f"w={w*1e9:5.1f} nm  dis-donors: remote {a['mu_remote']/1e6:8.2f}  bg {a['mu_bg']/1e6:7.2f} e6 | C22 formula: remote {b['mu_remote']/1e6:8.2f}  bg {b['mu_bg']/1e6:7.2f} e6 | ratio remote {a['mu_remote']/b['mu_remote']:.3f}  bg {a['mu_bg']/b['mu_bg']:.3f}")
