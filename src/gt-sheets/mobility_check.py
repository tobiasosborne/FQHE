"""Zero-field mobility check of the modelled hypotheses of the sheets (node gt-sheets).

Run:  bin/light -- .venv/bin/python -I src/gt-sheets/mobility_check.py [out.csv]

Reads inputs through src/gt-sheets/sheets.py, hypotheses (scan values) from the sheets, and computes the Born zero-field
transport time with
  (A) src/dis-donors/dis_donors.py (imported, never edited): finite-thickness square-well envelope, T=0 RPA screening;
  (B) an independent implementation of C22 Eqs. (1)-(4) (zero-thickness electron layer at the well centre, T=0 Thomas-Fermi-limit
      dielectric function 1 + q_TF/q), written here from the equations of refs/chung-2022-understanding-limits-2206.13902.
Materials: data/materials/gaas.toml via dis_donors.load_materials.  The STATED mobility is only compared with the outcome; it never selects a value.
Roughness is omitted (H_roughness_omitted), so a predicted mobility below the stated one fails the check outright.
"""
import copy, hashlib, itertools, subprocess, sys
from pathlib import Path
import numpy as np
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/gt-sheets")); sys.path.insert(0, str(ROOT / "src/dis-donors"))
import sheets
import dis_donors as dd

mat = dd.load_materials(str(ROOT / "data/materials/gaas.toml"))
E, HBAR, EPS0 = dd.E, dd.HBAR, dd.EPS0
SAMPLES = ["csathy-711", "chung-2021-n1.0", "pan-2003-n1.0"]
BG_LOW = (1.0e13, 2.0e13)     # (GaAs, AlGaAs) cm^-3: lower scan values
BG_HIGH = (1.25e13, 2.5e13)   # C22 Fig. 2 caption


def dis_donors_mobility(n, w, d_s, n_d, bg_gaas, bg_algaas):
    """(mu_t, mu_q-related) from dis_donors for: remote sheet (total N_d, one-sided equivalent), background in well and in both barriers."""
    s = dd.Sheet(name="x", n=n, d_s=d_s, n_d=n_d, n_bg=None, bg_slab=None, temperature_K=0.0, subband_type="square-well", width=w)
    rem = dd.lifetimes(lambda q: dd.S_remote(q, s, mat), s, mat)
    parts = {"remote": rem}
    sw = copy.copy(s); sw.n_bg = bg_gaas * 1e6; sw.bg_slab = (0.0, w)
    parts["bg_well"] = dd.lifetimes(lambda q: dd.S_bg(q, sw, mat), sw, mat)
    rt = rem["rate_t"] + parts["bg_well"]["rate_t"]; rq = rem["rate_q"] + parts["bg_well"]["rate_q"]
    for name, slab in (("bg_barrier_front", (-200e-9, 0.0)), ("bg_barrier_back", (w, w + 200e-9))):
        sb = copy.copy(s); sb.n_bg = bg_algaas * 1e6; sb.bg_slab = slab
        parts[name] = dd.lifetimes(lambda q: dd.S_bg(q, sb, mat), sb, mat)
        rt += parts[name]["rate_t"]; rq += parts[name]["rate_q"]
    mu = lambda r: E / (mat["m_star"] * r) * 1e4
    return dict(mu_total=mu(rt), mu_remote=mu(rem["rate_t"]),
                mu_bg=mu(parts["bg_well"]["rate_t"] + parts["bg_barrier_front"]["rate_t"] + parts["bg_barrier_back"]["rate_t"]),
                tau_q_ps=1e12 / rq)


def c22_mobility(n, w, s_spacer, n_ri, bg_gaas, bg_algaas):
    """C22 Eqs. (1)-(4): 1/tau = n_imp F(kF) int_0^{2kF} W(q) q^2 dq / ((q+qTF)^2 sqrt(1-(q/2kF)^2)),
    F(kF) = m*/(2 pi hbar^3 kF^3) (e^2/(2 eps0 b))^2, W = e^{-2q|z|} integrated over the impurity positions:
    remote sheet at distance s + w/2 from the well centre (Eq. (4)); GaAs: int_{-w/2}^{w/2} e^{-2q|z|} dz = (1-e^{-qw})/q (Eq. (2));
    AlGaAs: 2 int_{w/2}^inf e^{-2qz} dz = e^{-qw}/q (Eq. (3)).  b = eps_r of data/materials/gaas.toml (C22 uses ~13)."""
    kF = np.sqrt(2 * np.pi * n); eps = mat["epsilon_r"]; m = mat["m_star"]
    qtf = m * E**2 / (2 * np.pi * EPS0 * eps * HBAR**2)
    Fk = m / (2 * np.pi * HBAR**3 * kF**3) * (E**2 / (2 * EPS0 * eps))**2
    def integral(W):
        # q = 2 kF sin(t): dq / sqrt(1-(q/2kF)^2) = 2 kF dt
        f = lambda t: W(2 * kF * np.sin(t)) * (2 * kF * np.sin(t))**2 / (2 * kF * np.sin(t) + qtf)**2 * 2 * kF
        return quad(f, 0, np.pi / 2, limit=400)[0]
    r_ri = n_ri * Fk * integral(lambda q: np.exp(-2 * q * (s_spacer + w / 2)))
    r_g = bg_gaas * 1e6 * Fk * integral(lambda q: (1 - np.exp(-q * w)) / q)
    r_a = bg_algaas * 1e6 * Fk * integral(lambda q: np.exp(-q * w) / q)
    mu = lambda r: E / (m * r) * 1e4
    return dict(mu_total=mu(r_ri + r_g + r_a), mu_remote=mu(r_ri), mu_bg=mu(r_g + r_a))


def scan_of(sh, name):
    h = sh.hypothesis(name)
    return list(h.scan) if h.scan is not None else [h.value]


def main(out):
    mat_hash = hashlib.sha256((ROOT / "src/dis-donors/dis_donors.py").read_bytes()).hexdigest()
    try: commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, cwd=ROOT).stdout.strip()
    except Exception: commit = "?"
    rows = []
    for name in SAMPLES:
        sh = sheets.load(ROOT / f"data/samples/{name}/sheet.toml")
        n = sh.input_si("electrons.n_per_cm2"); w = sh.input_si("structure.well_width_nm"); mu_st = sh.input("electrons.mobility_cm2_per_Vs")
        if name == "chung-2021-n1.0":   # donor distance is calculated from the stated layers (H_donor_plane); both sides identical
            d_list = [sh.calculated("donor_layer_centre_from_well_edge_nm").value]
        elif name == "csathy-711":
            d_list = scan_of(sh, "H_spacer")
        else:
            d_list = scan_of(sh, "H_spacer_plane")
        nd_list = scan_of(sh, "H_donor_sheet")
        for d_nm, nd, (tag, bg) in itertools.product(d_list, nd_list, (("low", BG_LOW), ("high", BG_HIGH))):
            res = dis_donors_mobility(n, w, d_nm * 1e-9, nd * 1e4, bg[0], bg[1])
            # C22 uses the spacer from the well edge (s) with the sheet at s + w/2 from the centre; d_nm is the well-edge distance
            ind = c22_mobility(n, w, d_nm * 1e-9, nd * 1e4, bg[0], bg[1])
            rows.append(dict(sample=name, n_cm2=n / 1e4, w_nm=w * 1e9, d_s_nm=d_nm, N_d_cm2=nd, bg=tag,
                             nBI_GaAs=bg[0], nBI_AlGaAs=bg[1], mu_stated=mu_st,
                             mu_dd=res["mu_total"], mu_dd_remote=res["mu_remote"], mu_dd_bg=res["mu_bg"], tauq_dd_ps=res["tau_q_ps"],
                             mu_c22=ind["mu_total"], mu_c22_remote=ind["mu_remote"], mu_c22_bg=ind["mu_bg"]))
    hdr = list(rows[0].keys())
    with open(out, "w") as f:
        f.write(f"# gt-sheets mobility check; dis_donors.py sha256 {mat_hash}; repo commit {commit}; materials data/materials/gaas.toml; roughness omitted; T=0 Born\n")
        f.write(",".join(hdr) + "\n")
        for r in rows: f.write(",".join(f"{r[k]:.6g}" if isinstance(r[k], float) else str(r[k]) for k in hdr) + "\n")
    # scales for the envelope hypothesis
    m = mat["m_star"]
    for name in SAMPLES + ["nakamura-2020"]:
        sh = sheets.load(ROOT / f"data/samples/{name}/sheet.toml")
        w = sh.input_si("structure.well_width_nm")
        n = sh.get_si("electrons.n_per_cm2") or sh.hypothesis("H_density").value * 1e4
        E1 = (np.pi * HBAR / w)**2 / (2 * m) / dd.MEV_J; EF = np.pi * HBAR**2 * n / m / dd.MEV_J
        print(f"{name}: w={w*1e9:.1f} nm n={n/1e4:.4g} cm^-2  E1={E1:.2f} meV  E_F={EF:.2f} meV  nh/e={n*2*np.pi*HBAR/E:.4f} T  3nh/e={3*n*2*np.pi*HBAR/E:.4f} T")
    print("wrote", out, "dis_donors sha256", mat_hash)
    return rows


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "scratch/gt-sheets/mobility_check.csv"))
