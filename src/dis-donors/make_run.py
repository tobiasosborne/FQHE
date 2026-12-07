"""Usage: .venv/bin/python src/dis-donors/make_run.py [materials.toml] [sheet.toml] [outdir] [seed]"""
import sys, subprocess
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
from dis_donors import *

def main():
    mat_p = sys.argv[1] if len(sys.argv) > 1 else "data/materials/gaas.toml"
    sheet_p = sys.argv[2] if len(sys.argv) > 2 else "test/dis-donors/sheet_test.toml"
    mat, s = load_materials(mat_p), load_sheet(sheet_p)
    out = Path(sys.argv[3] if len(sys.argv) > 3 else f"runs/dis-donors/{s.name}"); out.mkdir(parents=True, exist_ok=True)
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    L, N = 4e-6, 256
    r = realise(s, mat, L=L, N=N, seed=seed)
    np.save(out/"potential_bare_meV.npy", r["U_meV"])
    np.savetxt(out/"donor_positions_nm.csv", r["donors_m"]*1e9, delimiter=",", header="x_nm,y_nm", comments="")
    lt = all_lifetimes(s, mat); sc = scales(s, mat, B=5.0)
    with open(out/"lifetimes.csv", "w") as f:
        f.write("mechanism,tau_t_ps,tau_q_ps,mu_cm2_per_Vs,dingle_tau_t_over_tau_q\n")
        for k in ["remote", "background", "roughness", "total"]:
            v = lt[k]; f.write(f"{k},{v['tau_t']*1e12:.6g},{v['tau_q']*1e12:.6g},{v['mu_cm2Vs']:.6g},{v['tau_t']/v['tau_q']:.6g}\n")
    # n_bg that would be needed IF a measured mu were supplied (labelled fitted, never fed back)
    fitted = ""
    if s.measured_mu_cm2Vs:
        target_rate = E/(mat["m_star"]*s.measured_mu_cm2Vs/1e4)
        other = lt["remote"]["rate_t"]+lt["roughness"]["rate_t"]
        per = lt["background"]["rate_t"]/s.n_bg if s.n_bg else 0.0
        if per > 0 and target_rate > other:
            fitted = f"fitted_n_bg_cm3 = {(target_rate-other)/per/1e6:.6g}  # MODELLED/FITTED, not a prediction\n"
    var_ana_meV2 = analytic_variance_J2(s, mat, L, N)/MEV_J**2
    # mobility scans (modelled parameters varied; measured mu never an input):
    # n_bg rows use exact linearity of the background rate in n_bg; d_s rows recompute remote only.
    mu_of = lambda rt: E/(mat["m_star"]*rt)*1e4 if rt > 0 else float("inf")
    with open(out/"scans.csv", "w") as f:
        f.write("scan,value,mu_total_cm2_per_Vs,tau_t_ps,tau_q_ps\n")
        fixed_t = lt["remote"]["rate_t"]+lt["roughness"]["rate_t"]
        fixed_q = lt["remote"]["rate_q"]+lt["roughness"]["rate_q"]
        per_t = lt["background"]["rate_t"]/s.n_bg if s.n_bg else 0.0
        per_q = lt["background"]["rate_q"]/s.n_bg if s.n_bg else 0.0
        for nb_cm3 in [0.0, 1e13, 3e13, 1e14, 3e14, 1e15]:
            rt, rq = fixed_t+per_t*nb_cm3*1e6, fixed_q+per_q*nb_cm3*1e6
            f.write(f"n_bg_cm3,{nb_cm3:.6g},{mu_of(rt):.6g},{1/rt*1e12:.6g},{1/rq*1e12:.6g}\n")
        for d_nm in [40.0, 80.0, 160.0, 320.0]:
            import copy; sx = copy.copy(s); sx.d_s = d_nm*1e-9
            rem = lifetimes(lambda q: S_remote(q, sx, mat), sx, mat)
            rt = rem["rate_t"]+lt["background"]["rate_t"]+lt["roughness"]["rate_t"]
            rq = rem["rate_q"]+lt["background"]["rate_q"]+lt["roughness"]["rate_q"]
            f.write(f"spacer_nm,{d_nm:.6g},{mu_of(rt):.6g},{1/rt*1e12:.6g},{1/rq*1e12:.6g}\n")
    with open(out/"sidecar.toml", "w") as f:
        f.write(f'''# dis-donors bare potential realisation. Electron potential energy, q=0 removed.
sample = "{s.name}"  # TEST SHEET unless sheet path is data/samples/
materials = "{mat_p}"
sheet = "{sheet_p}"
code = "src/dis-donors/dis_donors.py + make_run.py"
commit = "{commit}"
seed = {seed}
box_nm = {L*1e9}
grid = {N}
dx_nm = {r["dx"]*1e9:.6g}
units = "potential_bare_meV.npy in meV; donor_positions_nm.csv in nm; periodic box"
B_reference_T = {sc["B_T"]}
lB_nm_at_Bref = {sc["lB_nm"]:.6g}
EC_meV_at_Bref = {sc["EC_meV"]:.6g}
box_over_lB_at_Bref = {L/(sc["lB_nm"]*1e-9):.6g}
potential_std_meV = {float(np.std(r["U_meV"])):.6g}
potential_std_analytic_meV = {float(np.sqrt(var_ana_meV2)):.6g}  # (1/L^2) sum_q S(q), same discrete modes
donor_placement = "explicit Poisson positions binned to grid for the FFT (shift <= dx/2); unbinned positions in donor_positions_nm.csv; background+roughness are Gaussian-spectrum realisations (modelled)"
potential_std_over_EC = {float(np.std(r["U_meV"]))/sc["EC_meV"]:.6g}
n_cm2 = {s.n/1e4:.6g}
spacer_nm = {s.d_s*1e9}
n_d_cm2 = {s.n_d/1e4:.6g}
n_bg_cm3 = {s.n_bg/1e6:.6g}
subband = "{s.subband_type}"
donor_correlation_model = "{s.corr_model}"  # uncorrelated Poisson = base case
screening_for_lifetimes = "T=0 RPA, no local-field correction (modelled); potential file is BARE/unscreened"
{fitted}''')
    print(f"wrote {out}: std={np.std(r['U_meV']):.4f} meV, donors={len(r['donors_m'])}")
    for k, v in lt.items(): print(k, f"tau_t={v['tau_t']*1e12:.4g}ps tau_q={v['tau_q']*1e12:.4g}ps mu={v['mu_cm2Vs']:.4g} dingle={v['tau_t']/v['tau_q']:.4g}")

if __name__ == "__main__": main()
