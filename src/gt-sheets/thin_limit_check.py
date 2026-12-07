"""Normalisation cross-check: dis_donors with a thin (w -> 0) square well must reproduce the C22 Eq. (1)-(4) thin-layer formula
(same materials, same T=0 screening 1 + q_TF/q for q < 2 k_F).  Two differences are reported separately for each width:
  (i) finite well thickness (dis-donors w versus C22's zero-thickness layer), at the SAME 200 nm barrier depth of H_background_regions,
 (ii) the barrier depth: 200 nm slabs versus an (effectively) infinite barrier, C22's assumption.
Run: bin/light -- .venv/bin/python -I src/gt-sheets/thin_limit_check.py"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/gt-sheets"))
import hashlib
import mobility_check as mc
print("dis_donors.py sha256", hashlib.sha256((ROOT / "src/dis-donors/dis_donors.py").read_bytes()).hexdigest())
n = 1.0e15; d = 259.395e-9; nd = 1.0e15
for w in (0.5e-9, 2.0e-9, 10e-9, 50e-9):
    a = mc.dis_donors_mobility(n, w, d, nd, 1.25e13, 2.5e13)                      # 200 nm barrier slabs
    a_inf = mc.dis_donors_mobility(n, w, d, nd, 1.25e13, 2.5e13, depth_nm=3200.0) # barrier depth 3200 nm (converged for transport)
    b = mc.c22_mobility(n, w, d, nd, 1.25e13, 2.5e13)
    print(f"w={w*1e9:5.1f} nm  dis-donors(200 nm): remote {a['mu_remote']/1e6:8.2f} bg {a['mu_bg']/1e6:7.2f} e6 | dis-donors(3200 nm) bg {a_inf['mu_bg']/1e6:7.2f} | C22: remote {b['mu_remote']/1e6:8.2f} bg {b['mu_bg']/1e6:7.2f} e6"
          f" | (i) thickness, 200 nm: remote {a['mu_remote']/b['mu_remote']:.3f} bg {a['mu_bg']/b['mu_bg']:.3f} | (ii) depth 200->3200: bg {a_inf['mu_bg']/a['mu_bg']:.4f}, total {a_inf['mu_total']/a['mu_total']:.4f}")
