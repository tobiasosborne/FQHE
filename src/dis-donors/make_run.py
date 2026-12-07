"""Usage: .venv/bin/python src/dis-donors/make_run.py [materials.toml] [sheet.toml] [outdir] [seed]

Writes runs/dis-donors/<sample>/: bare potential realisation, donor positions,
per-mechanism lifetimes, scans, sidecar. Inputs the sheet does not state are
never substituted silently: if n_d / n_bg are unstated, the run is an explicit
labelled MODELLED parameter scan (scan mode, below) and the potential is one
labelled reference scan point. Measured mu / tau_q are only compared against.
"""
import copy, hashlib, sys, subprocess
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
from dis_donors import *
from dis_donors import _req

L, N = 4e-6, 256

def _sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()[:16]
def _mu(mat, rt): return E/(mat["m_star"]*rt)*1e4 if rt > 0 else float("inf")

def _write_lifetimes(out, lt, s, prov_override=None):
    prov = {"remote": "sheet n_d", "background": "sheet n_bg",
            "roughness": s.roughness_provenance, "total": "sum of the mechanisms above"}
    if prov_override: prov.update(prov_override)
    with open(out/"lifetimes.csv", "w") as f:
        f.write("mechanism,tau_t_ps,tau_q_ps,mu_cm2_per_Vs,dingle_tau_t_over_tau_q,provenance\n")
        for k, v in lt.items():
            extra = "" if k != "total" else (
                "; COMPLETE" if v.get("complete") else "; INCOMPLETE total excludes " + " + ".join(v.get("excludes", [])))
            if k == "total" and v.get("label"): extra += f"; {v['label']}"
            f.write(f"{k},{v['tau_t']*1e12:.6g},{v['tau_q']*1e12:.6g},{v['mu_cm2Vs']:.6g},"
                    f"{v['tau_t']/v['tau_q'] if np.isfinite(v['tau_q']) else float('inf'):.6g},{prov.get(k,'')}{extra}\n")

def _sidecar(out, *, s, mat_p, sheet_p, seed, r, lt, include, extra_lines):
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"],
                            capture_output=True, text=True).stdout.strip()
    sc = scales(s, load_materials(mat_p), B=5.0)
    var_lines = ""
    for m in include:
        v = analytic_variance_J2(s, load_materials(mat_p), L, N, include=(m,))/MEV_J**2
        var_lines += f"potential_variance_meV2_{m} = {v:.6g}  # on-grid (q<=pi/dx), same discrete modes\n"
    var_tot = analytic_variance_J2(s, load_materials(mat_p), L, N, include=include)/MEV_J**2
    rough = ("absent — no explicit [roughness] table in sheet; roughness scattering NOT "
             "modelled and totals are incomplete" if not s.has_roughness else
             f"Delta_nm={s.delta*1e9:.6g}, Lambda_nm={s.lam*1e9:.6g}, "
             f"coupling_meV_per_nm={s.coupling_meV_nm:.6g}; provenance: {s.roughness_provenance}")
    comp = ""
    if s.measured_mu_cm2Vs is not None and "total" in lt:
        comp += (f"measured_mu_cm2Vs = {s.measured_mu_cm2Vs:.6g}  # sheet value, COMPARISON ONLY, never an input\n"
                 f"computed_mu_over_measured = {lt['total']['mu_cm2Vs']/s.measured_mu_cm2Vs:.6g}"
                 f"  # at the lifetimes.csv point; see scans for the modelled-parameter range\n")
    if s.measured_tau_q_ps is not None and "total" in lt:
        comp += (f"measured_tau_q_ps = {s.measured_tau_q_ps:.6g}  # COMPARISON ONLY\n"
                 f"computed_tau_q_over_measured = {lt['total']['tau_q']*1e12/s.measured_tau_q_ps:.6g}\n")
    nd_txt = '"not stated in sheet"' if s.n_d is None else f"{s.n_d/1e4:.6g}"
    nbg_txt = '"not stated in sheet"' if s.n_bg is None else f"{s.n_bg/1e6:.6g}"
    slab_txt = '"not stated"' if s.bg_slab is None else f"[{s.bg_slab[0]*1e9:.3f}, {s.bg_slab[1]*1e9:.3f}]"
    ww_txt = '"not stated"' if s.width is None else f"{s.width*1e9:.6g}"
    excl = lt["total"].get("excludes", []) if "total" in lt else []
    excl_txt = "[" + ", ".join(f'"{e}"' for e in excl) + "]"
    with open(out/"sidecar.toml", "w") as f:
        f.write(f'''# dis-donors bare potential realisation. Electron potential energy, q=0 removed.
sample = "{s.name}"  # TEST SHEET unless sheet path is data/samples/
materials = "{mat_p}"
sheet = "{sheet_p}"
code = "src/dis-donors/dis_donors.py + make_run.py"
commit = "{commit}"  # HEAD at generation time; the working tree may differ from it
code_sha256_dis_donors_py = "{_sha(Path(__file__).parent/'dis_donors.py')}"
code_sha256_make_run_py = "{_sha(Path(__file__).parent/'make_run.py')}"
# the sha256 pair above identifies the exact code that generated these artifacts
seed = {seed}
box_nm = {L*1e9}
grid = {N}
dx_nm = {r["dx"]*1e9:.6g}
q_cutoff_per_nm = {np.pi/r["dx"]*1e-9:.6g}  # pi/dx; spectral weight above this is absent from the map
units = "potential_bare_meV.npy in meV; donor_positions_nm.csv in nm; periodic box"
B_reference_T = {sc["B_T"]}
lB_nm_at_Bref = {sc["lB_nm"]:.6g}
EC_meV_at_Bref = {sc["EC_meV"]:.6g}
box_over_lB_at_Bref = {L/(sc["lB_nm"]*1e-9):.6g}
potential_std_meV = {float(np.std(r["U_meV"])):.6g}
potential_std_analytic_meV = {float(np.sqrt(var_tot)):.6g}  # (1/L^2) sum_q S(q), same discrete modes
{var_lines}donor_placement = "explicit Poisson positions in [0,L)x[0,L) (origin = box corner), binned to cell [i dx,(i+1)dx) and treated at cell centres for the FFT (displacement <= dx/2 per axis vs centre); unbinned positions in donor_positions_nm.csv; background+roughness are Gaussian-spectrum realisations (modelled)"
potential_std_over_EC = {float(np.std(r["U_meV"]))/sc["EC_meV"]:.6g}
n_cm2 = {s.n/1e4:.6g}
spacer_nm = {s.d_s*1e9:.6g}
n_d_cm2 = {nd_txt}
n_bg_cm3 = {nbg_txt}
bg_slab_nm = {slab_txt}
subband = "{s.subband_type}"
well_width_nm = {ww_txt}
roughness = "{rough}"
mechanisms_in_potential = [{", ".join(f'"{m}"' for m in include)}]
total_complete = {str(lt["total"].get("complete", False)).lower() if "total" in lt else "false"}
total_excludes = {excl_txt}
donor_correlation_model = "{s.corr_model}"  # uncorrelated Poisson = base case; correlated runs are refused here
screening_for_lifetimes = "T=0 RPA, no local-field correction (modelled); potential file is BARE/unscreened"
{comp}{extra_lines}''')

def standard_run(mat, s, mat_p, sheet_p, out, seed):
    include = tuple(m for m, ok in [("remote", s.n_d is not None),
                    ("background", s.n_bg is not None), ("roughness", s.has_roughness)] if ok)
    r = realise(s, mat, L=L, N=N, seed=seed, include=include)
    np.save(out/"potential_bare_meV.npy", r["U_meV"])
    np.savetxt(out/"donor_positions_nm.csv", r["donors_m"]*1e9, delimiter=",", header="x_nm,y_nm", comments="")
    lt = all_lifetimes(s, mat); _write_lifetimes(out, lt, s)
    # fitted-n_bg diagnostic (labelled, never fed back); per-density rate from the
    # slab spectrum directly, so it is also correct when the sheet n_bg is 0.
    fitted = ""
    if s.measured_mu_cm2Vs and s.bg_slab is not None:
        per_t, _ = bg_rate_per_density(s, mat)
        other = lt["total"]["rate_t"] - (lt["background"]["rate_t"] if "background" in lt else 0.0)
        target = E/(mat["m_star"]*s.measured_mu_cm2Vs/1e4)
        if per_t > 0 and target > other:
            fitted = f"fitted_n_bg_cm3 = {(target-other)/per_t/1e6:.6g}  # MODELLED/FITTED to measured mu, not a prediction, never fed back\n"
        elif per_t > 0:
            fitted = "# fitted n_bg: none (non-background rates already exceed the measured-mu rate)\n"
    with open(out/"scans.csv", "w") as f:
        f.write("scan,value,mu_total_cm2_per_Vs,tau_t_ps,tau_q_ps\n")
        if s.bg_slab is not None:  # exact linearity in n_bg, from the slab spectrum
            per_t, per_q = bg_rate_per_density(s, mat)
            fx_t = lt["total"]["rate_t"] - (lt["background"]["rate_t"] if "background" in lt else 0.0)
            fx_q = lt["total"]["rate_q"] - (lt["background"]["rate_q"] if "background" in lt else 0.0)
            for nb in [0.0, 1e13, 3e13, 1e14, 3e14, 1e15]:
                rt, rq = fx_t+per_t*nb*1e6, fx_q+per_q*nb*1e6
                f.write(f"n_bg_cm3,{nb:.6g},{_mu(mat,rt):.6g},{1/rt*1e12:.6g},{1/rq*1e12:.6g}\n")
        for d_nm in [40.0, 80.0, 160.0, 320.0]:
            sx = copy.copy(s); sx.d_s = d_nm*1e-9
            rem = lifetimes(lambda q: S_remote(q, sx, mat), sx, mat)
            rt = rem["rate_t"] + sum(lt[k]["rate_t"] for k in lt if k not in ("remote", "total"))
            rq = rem["rate_q"] + sum(lt[k]["rate_q"] for k in lt if k not in ("remote", "total"))
            f.write(f"spacer_nm,{d_nm:.6g},{_mu(mat,rt):.6g},{1/rt*1e12:.6g},{1/rq*1e12:.6g}\n")
    _sidecar(out, s=s, mat_p=mat_p, sheet_p=sheet_p, seed=seed, r=r, lt=lt,
             include=include, extra_lines=fitted)
    return lt, r

def scan_run(mat, s, mat_p, sheet_p, out, seed):
    """Sheet leaves n_d (and n_bg) unstated: nothing is substituted. Explicit
    MODELLED scan of (n_d, n_bg); lifetimes.csv and the potential are at the
    labelled reference point n_d=n (charge-neutrality lower scale: the ionised
    donors supply the n electrons; modelled assumption, not a sheet value),
    n_bg=0. Symmetric two-sided doping of a symmetric well: n_d is the TOTAL of
    both sides (the two sides have the same |u_1(q)|, so their superposition is
    one Poisson sheet of the total density)."""
    _req(s.n, "electron density n"); _req(s.d_s, "donor-plane distance d_s")
    rem_t, rem_q = remote_rate_per_density(s, mat)
    # MODELLED background geometry (densities themselves are the scan): well slab at
    # n_bg plus barrier slabs 200 nm deep on each side at 2*n_bg; rates per unit
    # well density from the slab spectra (exact linearity, regions add).
    w = s.width or 0.0; bg_t = bg_q = 0.0
    for slab, fac in [((0.0, w), 1.0), ((-200e-9, 0.0), 2.0), ((w, w+200e-9), 2.0)]:
        sx = copy.copy(s); sx.bg_slab = slab
        pt, pq = bg_rate_per_density(sx, mat); bg_t += fac*pt; bg_q += fac*pq
    s.bg_slab = (-200e-9, w+200e-9)  # recorded extent of the modelled regions
    s_ref = copy.copy(s); s_ref.n_d = s.n; s_ref.n_bg = 0.0
    lt = all_lifetimes(s_ref, mat)
    _write_lifetimes(out, lt, s_ref, prov_override={
        "remote": "MODELLED reference scan point n_d=n (not stated in sheet)",
        "background": "MODELLED reference scan point n_bg=0 (not stated in sheet)"})
    with open(out/"scan_grid.csv", "w") as f:
        f.write("# MODELLED parameter scan: n_d and n_bg are NOT stated in the sheet.\n")
        f.write("# Roughness is absent (not modelled); every mu below is an upper bound w.r.t. roughness alone.\n")
        f.write("n_d_over_n,n_d_cm2,n_bg_cm3,mu_cm2_per_Vs,tau_t_ps,tau_q_ps,mu_over_measured_mu\n")
        for fac in [1.0, 1.5, 2.0, 2.5]:
            for nb in [0.0, 1e13, 3e13, 1e14]:
                rt = rem_t*fac*s.n + bg_t*nb*1e6; rq = rem_q*fac*s.n + bg_q*nb*1e6
                mu = _mu(mat, rt)
                ratio = mu/s.measured_mu_cm2Vs if s.measured_mu_cm2Vs else float("nan")
                f.write(f"{fac:g},{fac*s.n/1e4:.6g},{nb:.6g},{mu:.6g},{1/rt*1e12:.6g},{1/rq*1e12:.6g},{ratio:.6g}\n")
    with open(out/"scans.csv", "w") as f:
        f.write("scan,value,mu_total_cm2_per_Vs,tau_t_ps,tau_q_ps\n")
        for nb in [0.0, 1e13, 3e13, 1e14, 3e14, 1e15]:
            rt, rq = rem_t*s.n + bg_t*nb*1e6, rem_q*s.n + bg_q*nb*1e6
            f.write(f"n_bg_cm3,{nb:.6g},{_mu(mat,rt):.6g},{1/rt*1e12:.6g},{1/rq*1e12:.6g}\n")
        for d_nm in [130.0, 259.395, 320.0, 520.0]:
            sx = copy.copy(s); sx.d_s = d_nm*1e-9
            drem_t, drem_q = remote_rate_per_density(sx, mat)
            rt, rq = drem_t*s.n, drem_q*s.n
            f.write(f"spacer_nm,{d_nm:.6g},{_mu(mat,rt):.6g},{1/rt*1e12:.6g},{1/rq*1e12:.6g}\n")
    r = realise(s_ref, mat, L=L, N=N, seed=seed, include=("remote", "background"))
    np.save(out/"potential_bare_meV.npy", r["U_meV"])
    np.savetxt(out/"donor_positions_nm.csv", r["donors_m"]*1e9, delimiter=",", header="x_nm,y_nm", comments="")
    extra = ("run_mode = \"MODELLED parameter scan (scan_grid.csv): n_d and n_bg are not stated in the sheet\"\n"
             "potential_reference_point = \"n_d = n total over both doping wells, n_bg = 0 (MODELLED assumption, "
             "charge-neutrality scale; the sheet does not determine the potential)\"\n"
             "bg_slab_provenance = \"MODELLED scan geometry: well slab at n_bg, barrier slabs 200 nm each side at 2*n_bg; densities scanned on a decade grid (this node's scan, not sheet/[modelled] values)\"\n"
             "donor_geometry = \"doping wells on both sides at doping_layer_centre_from_well_edge_nm; modelled as one "
             "Poisson sheet of the total density (exact for the symmetric square-well envelope)\"\n")
    _sidecar(out, s=s_ref, mat_p=mat_p, sheet_p=sheet_p, seed=seed, r=r, lt=lt,
             include=("remote", "background"), extra_lines=extra)
    return lt, r

def main():
    mat_p = sys.argv[1] if len(sys.argv) > 1 else "data/materials/gaas.toml"
    sheet_p = sys.argv[2] if len(sys.argv) > 2 else "test/dis-donors/sheet_test.toml"
    mat, s = load_materials(mat_p), load_sheet(sheet_p)
    out = Path(sys.argv[3] if len(sys.argv) > 3 else f"runs/dis-donors/{s.name}"); out.mkdir(parents=True, exist_ok=True)
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    if is_correlated(s):
        raise SystemExit("make_run writes a potential + lifetimes together; correlated donors "
                         "have no configuration law here and are refused (rate-sensitivity only)")
    lt, r = (standard_run if s.n_d is not None else scan_run)(mat, s, mat_p, sheet_p, out, seed)
    print(f"wrote {out}: std={np.std(r['U_meV']):.4f} meV, donors={len(r['donors_m'])}")
    for k, v in lt.items():
        print(k, f"tau_t={v['tau_t']*1e12:.4g}ps tau_q={v['tau_q']*1e12:.4g}ps "
                 f"mu={v['mu_cm2Vs']:.4g} dingle={v['tau_t']/v['tau_q']:.4g}")

if __name__ == "__main__": main()
