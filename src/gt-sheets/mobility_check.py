"""Zero-field mobility check of the modelled hypotheses of the sheets (node gt-sheets).

Run:  bin/light -- .venv/bin/python -I src/gt-sheets/mobility_check.py [out.csv]

Reads inputs through src/gt-sheets/sheets.py and EVERYTHING the model needs (donor-sheet scan, distance scan or calculated distance,
background pairs, barrier depth, donor statistics) from the sheet's hypotheses through src/gt-sheets/disorder.py -- the same specification
the consumer (disorder.load_sheet) uses; nothing is hard-coded here.  Computes the Born zero-field transport time with
  (A) src/dis-donors/dis_donors.py (imported, never edited): finite-thickness square-well envelope, T=0 RPA screening, barrier slabs of the depth of
      H_background_regions;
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
import disorder
import dis_donors as dd

mat = dd.load_materials(str(ROOT / "data/materials/gaas.toml"))
E, HBAR, EPS0 = dd.E, dd.HBAR, dd.EPS0
SAMPLES = ["csathy-711", "chung-2021-n1.0", "pan-2003-n1.0"]


def dis_donors_mobility(n, w, d_s, n_d, bg_gaas, bg_algaas, depth_nm=200.0):
    """Explicit-number wrapper around the common model of disorder.py; used by thin_limit_check.py.
    Units: n, n_d in m^-2; w, d_s in m; background densities bg_gaas, bg_algaas in cm^-3 (as before); depth_nm the barrier depth on each side."""
    m = disorder.model_from_numbers(n / 1e4, w * 1e9, d_s * 1e9, n_d / 1e4, bg_gaas, bg_algaas, depth_nm)
    r = disorder.rates(m)
    return dict(mu_total=r["mu_total"], mu_remote=r["mu_remote"], mu_bg=r["mu_bg"], tau_q_ps=r["tau_q_ps"])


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


def main(out):
    mat_hash = hashlib.sha256((ROOT / "src/dis-donors/dis_donors.py").read_bytes()).hexdigest()
    try: commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, cwd=ROOT).stdout.strip()
    except Exception: commit = "?"
    rows = []
    for name in SAMPLES:
        path = ROOT / f"data/samples/{name}/sheet.toml"
        sh = sheets.load(path); sp = disorder.spec(sh)            # the SAME specification the consumer (disorder.load_sheet) uses
        mu_st = sh.input("electrons.mobility_cm2_per_Vs")
        d_list = sp.distance[1] if sp.distance[1] is not None else [sh.calculated(sp.distance[2]).value]
        nd_list = sp.donor_sheet[1]
        for d_nm, nd, (ip, (g, a_)) in itertools.product(d_list, nd_list, list(enumerate(sp.bg_pairs))):
            ch = {sp.donor_sheet[0]: nd, sp.bg_names[0]: g, sp.bg_names[1]: a_}
            if sp.distance[1] is not None: ch[sp.distance[0]] = d_nm
            model = disorder.load_sheet(path, ch)                  # validated against the declared scans, regions from the hypotheses
            res = disorder.rates(model)
            n = model.sheet.n; w = model.sheet.width
            # C22 uses the spacer from the well edge (s) with the sheet at s + w/2 from the centre; d_nm is the well-edge distance; infinite barrier
            ind = c22_mobility(n, w, d_nm * 1e-9, nd * 1e4, g, a_)
            rows.append(dict(sample=name, n_cm2=n / 1e4, w_nm=w * 1e9, d_s_nm=d_nm, N_d_cm2=nd, bg_pair=ip, bg=("low", "high")[ip] if len(sp.bg_pairs) == 2 else str(ip),
                             nBI_GaAs=g, nBI_AlGaAs=a_, barrier_depth_nm=sp.barrier_depth_nm, mu_stated=mu_st,
                             mu_dd=res["mu_total"], mu_dd_remote=res["mu_remote"], mu_dd_bg=res["mu_bg"], remote_fraction=res["remote_fraction_t"],
                             tauq_dd_ps=res["tau_q_ps"],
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
