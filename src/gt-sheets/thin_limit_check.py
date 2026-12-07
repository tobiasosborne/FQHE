"""Normalisation cross-check: dis_donors with a thin (w -> 0) square well must reproduce the C22 Eq. (1)-(4) thin-layer formula
(same materials, same T=0 screening 1 + q_TF/q for q < 2 k_F).  Two differences are reported separately for each width:
  (i) finite well thickness: dis-donors(w) / C22(zero-thickness layer), BOTH with the same 200 nm AlGaAs slabs on each side (the C22 formula is
      evaluated with the finite slab depth, `c22_mobility(..., depth_nm=200)`, so numerator and denominator have the same barrier depth);
 (ii) the barrier depth: for each code, 3200 nm slabs / 200 nm slabs (an effectively infinite barrier, C22's assumption, versus H_background_regions).
The remote term does not depend on the slab depth.
Run: bin/light -- .venv/bin/python -I src/gt-sheets/thin_limit_check.py"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/gt-sheets"))
import hashlib
import mobility_check as mc
DEPTH, DEEP = 200.0, 3200.0
print("dis_donors.py sha256", hashlib.sha256((ROOT / "src/dis-donors/dis_donors.py").read_bytes()).hexdigest())
n = 1.0e15; d = 259.395e-9; nd = 1.0e15
for w in (0.5e-9, 2.0e-9, 10e-9, 50e-9):
    a = mc.dis_donors_mobility(n, w, d, nd, 1.25e13, 2.5e13, depth_nm=DEPTH)
    a_deep = mc.dis_donors_mobility(n, w, d, nd, 1.25e13, 2.5e13, depth_nm=DEEP)
    b = mc.c22_mobility(n, w, d, nd, 1.25e13, 2.5e13, depth_nm=DEPTH)              # same barrier depth as `a`
    b_deep = mc.c22_mobility(n, w, d, nd, 1.25e13, 2.5e13, depth_nm=DEEP)
    b_inf = mc.c22_mobility(n, w, d, nd, 1.25e13, 2.5e13)                          # infinite barrier (C22)
    print(f"w={w*1e9:5.1f} nm  dis-donors({DEPTH:g} nm): remote {a['mu_remote']/1e6:8.2f} bg {a['mu_bg']/1e6:7.2f} e6 | C22({DEPTH:g} nm): remote {b['mu_remote']/1e6:8.2f} bg {b['mu_bg']/1e6:7.2f} e6 | C22(inf): bg {b_inf['mu_bg']/1e6:7.2f}"
          f" | (i) thickness, both {DEPTH:g} nm: remote {a['mu_remote']/b['mu_remote']:.3f} bg {a['mu_bg']/b['mu_bg']:.4f}"
          f" | (ii) depth {DEPTH:g}->{DEEP:g}: dis-donors bg {a_deep['mu_bg']/a['mu_bg']:.4f}, C22 bg {b_deep['mu_bg']/b['mu_bg']:.4f}, C22 {DEPTH:g}->inf bg {b_inf['mu_bg']/b['mu_bg']:.4f}")
