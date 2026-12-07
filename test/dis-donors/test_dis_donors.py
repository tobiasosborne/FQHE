import copy, sys, tomllib
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).parents[2]/"src/dis-donors"))
from dis_donors import *

ROOT = Path(__file__).parents[2]
MAT = load_materials(ROOT/"data/materials/gaas.toml")
S = load_sheet(ROOT/"test/dis-donors/sheet_test.toml")

# Independent reference values: fundamental constants typed here and material
# values parsed directly from data/materials/gaas.toml, so a mis-scaled e, eps,
# m* or hbar inside dis_donors.py (or a wrong loader field) fails these tests.
_E, _HBAR, _EPS0, _ME = 1.602176634e-19, 1.054571817e-34, 8.8541878128e-12, 9.1093837015e-31
with open(ROOT/"data/materials/gaas.toml", "rb") as _f: _C = tomllib.load(_f)["constants"]
_EPS_FILE = float(_C["gaAs_static_dielectric_low_temperature"]["value"])
_MSTAR_FILE = float(_C["gaAs_band_edge_electron_mass"]["value"])*_ME
with open(ROOT/"test/dis-donors/sheet_test.toml", "rb") as _f: _TS = tomllib.load(_f)

def test_units_and_scales():
    assert MAT["m_star"] == pytest.approx(_MSTAR_FILE, rel=1e-15)
    assert MAT["epsilon_r"] == _EPS_FILE
    sc = scales(S, MAT, B=5.0)
    lB = np.sqrt(_HBAR/(_E*5.0)); EC_meV = _E**2/(4*np.pi*_EPS_FILE*_EPS0*lB)/(_E*1e-3)
    assert sc["lB_nm"] == pytest.approx(lB*1e9, rel=1e-12)
    assert sc["EC_meV"] == pytest.approx(EC_meV, rel=1e-9)
    assert abs(S.n-1e15) < 1e6 and abs(S.d_s-80e-9) < 1e-15

def test_material_normalisation_closed_forms():
    # u1_remote against the closed form with constants from THIS file + the toml files
    b = float(_TS["subband"]["b_per_nm"])*1e9; d = float(_TS["spacer_nm"])*1e-9
    q = np.array([1e6, 1e7, 8e7, 3e8])
    ana = -(_E**2/(2*_EPS_FILE*_EPS0*q))*np.exp(-q*d)*(b/(b+q))**3
    assert np.allclose(u1_remote(q, S, MAT), ana, rtol=1e-12, atol=0)
    # q_TF from the file values; dielectric at q<<2kF (Lindhard=1) with FH F retyped here
    aB = 4*np.pi*_EPS_FILE*_EPS0*_HBAR**2/(_MSTAR_FILE*_E**2); qtf = 2/aB
    assert q_tf(MAT)[0] == pytest.approx(qtf, rel=1e-12)
    qq = np.array([1e6, 1e7]); x = qq/b
    F = (1+9*x/8+3*x**2/8)/(1+x)**3
    assert np.allclose(dielectric(qq, S, MAT), 1+qtf/qq*F, rtol=1e-12, atol=0)
    # Coulomb energy scale at one spacer distance, in meV, from file values only
    assert _E**2/(4*np.pi*_EPS_FILE*_EPS0*d)/(_E*1e-3) == pytest.approx(1.459, rel=2e-3)

def test_form_factors():
    b = sheet_b(MAT, S); q = np.logspace(6, 9, 8)
    assert np.allclose(donor_form_factor_numeric(q, S, MAT), donor_form_factor_fh_analytic(q, b), rtol=2e-3, atol=0)
    assert np.allclose(donor_form_factor(q, S, MAT), donor_form_factor_fh_analytic(q, b), rtol=1e-12, atol=0)
    assert np.allclose(ee_form_factor_numeric(q[:-1], S, MAT), ee_form_factor_fh_analytic(q[:-1], b), rtol=3e-3, atol=0)
    assert np.allclose(ee_form_factor_numeric(q, S, MAT), ee_form_factor_fh_analytic(q, b), rtol=1e-2, atol=0)
    assert abs(ee_form_factor(np.array([0.0]), S, MAT)[0]-1.0) < 2e-3

def test_single_donor_vs_coulomb():
    S2 = load_sheet(ROOT/"test/dis-donors/sheet_test.toml"); S2.b = 5e10
    r = np.array([0.0, 40e-9, 80e-9, 300e-9])
    ana = -(_E**2/(4*np.pi*_EPS_FILE*_EPS0))/np.sqrt(r**2+S2.d_s**2)
    assert np.allclose(single_donor_realspace(r, S2, MAT), ana, rtol=3e-3, atol=0)
    from scipy.special import j0
    from scipy.integrate import quad
    for rr in [0.0, 100e-9]:
        val, _ = quad(lambda q: q/(2*np.pi)*float(u1_remote(np.array([q]), S, MAT)[0])*j0(q*rr), 0, 3e9, limit=300)
        assert abs(val/float(single_donor_realspace(np.array([rr]), S, MAT)[0])-1) < 0.03

def _mode_periodograms(seeds, include, L=2e-6, N=128):
    dx = L/N; q1 = 2*np.pi*np.fft.fftfreq(N, d=dx)
    Q = np.sqrt(q1[:, None]**2+q1[None, :]**2)
    P = []
    for k in seeds:
        r = realise(S, MAT, L=L, N=N, seed=k, include=include)
        assert abs(float(np.mean(r["U_J"]))) < 1e-9*float(np.std(r["U_J"]))  # q=0 removed
        P.append(L**2*np.abs(np.fft.fft2(r["U_J"])/N**2)**2)
    return Q, np.array(P)

def test_power_spectrum_exact_modes():
    # ensemble periodogram vs analytic spectrum averaged over the EXACT modes in
    # each bin; tolerance from the ensemble SEM (a 0.7x rescaling must fail)
    Q, P = _mode_periodograms(range(24), ("remote",))
    edges = np.geomspace(3.5e6, 6e7, 9); checked = 0
    ana_modes = np.zeros_like(Q); pos = Q > 0; ana_modes[pos] = S_remote(Q[pos], S, MAT)
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (Q >= lo) & (Q < hi)
        if m.sum() < 8: continue
        per_seed = P[:, m].mean(axis=1); mean = per_seed.mean()
        sem = per_seed.std(ddof=1)/np.sqrt(len(per_seed)); ana = ana_modes[m].mean()
        assert abs(mean-ana) <= 4*sem + 0.02*ana, (lo, mean/ana, sem/ana)
        checked += 1
    assert checked >= 6

def test_gaussian_variance_per_mechanism():
    # per mechanism, so a factor-1/2 in either Gaussian power fails on its own
    for mech in ("background", "roughness"):
        vars_ = [float(np.var(realise(S, MAT, L=2e-6, N=128, seed=k, include=(mech,))["U_J"]))
                 for k in range(24)]
        ana = analytic_variance_J2(S, MAT, 2e-6, 128, include=(mech,))
        mean = np.mean(vars_); sem = np.std(vars_, ddof=1)/np.sqrt(len(vars_))
        assert abs(mean-ana) <= 4*sem + 0.03*ana, (mech, mean/ana, sem/ana)

def test_constant_spectrum_born_exact():
    S0 = 3.7e-76
    lt = lifetimes(lambda q: S0*dielectric(q, S, MAT)**2, S, MAT)  # screened S == S0
    expected = _MSTAR_FILE/(2*np.pi*_HBAR**3)*S0*2*np.pi  # both weights average to 2pi
    assert lt["rate_q"] == pytest.approx(expected, rel=1e-9)
    assert lt["rate_t"] == pytest.approx(expected, rel=1e-9)

def test_born_rates_independent_quadrature():
    # Hwang-Das Sarma Eq.(1) at T=0, retyped from the formula with file constants
    from scipy.integrate import quad
    n = float(_TS["n_cm2"])*1e4; nd = float(_TS["donor_sheet_cm2"])*1e4
    d = float(_TS["spacer_nm"])*1e-9; b = float(_TS["subband"]["b_per_nm"])*1e9
    kF = np.sqrt(2*np.pi*n); K = _E**2/(2*_EPS_FILE*_EPS0)
    aB = 4*np.pi*_EPS_FILE*_EPS0*_HBAR**2/(_MSTAR_FILE*_E**2); qtf = 2/aB
    def integrand(th, w):
        q = max(2*kF*np.sin(th/2), 1.0); x = q/b
        F = (1+9*x/8+3*x**2/8)/(1+x)**3; Fd = (b/(b+q))**3
        xx = q/(2*kF); lind = 1.0 if xx <= 1 else 1-np.sqrt(1-xx**-2)
        eps = 1+qtf/q*F*lind
        return nd*(K*np.exp(-q*d)*Fd/q)**2/eps**2*w(th)
    pre = _MSTAR_FILE/(np.pi*_HBAR**3)  # [0,pi] folded: m*/(2pi hbar^3) * 2
    rq = pre*quad(integrand, 0, np.pi, args=(lambda th: 1.0,), limit=400)[0]
    rt = pre*quad(integrand, 0, np.pi, args=(lambda th: 1-np.cos(th),), limit=400)[0]
    lt = all_lifetimes(S, MAT)["remote"]
    assert lt["tau_q"] == pytest.approx(1/rq, rel=2e-3)
    assert lt["tau_t"] == pytest.approx(1/rt, rel=2e-3)

def test_angular_quadrature_wide_spacer():
    Sx = copy.copy(S); Sx.d_s = 640e-9
    lt = lifetimes(lambda q: S_remote(q, Sx, MAT), Sx, MAT)
    kF = np.sqrt(2*np.pi*Sx.n); th = np.linspace(0, 2*np.pi, 40001)
    q = np.maximum(2*kF*np.abs(np.sin(th/2)), 1.0)
    Ss = S_remote(q, Sx, MAT)/dielectric(q, Sx, MAT)**2
    rq = MAT["m_star"]/(2*np.pi*HBAR**3)*np.trapezoid(Ss, th)
    assert lt["tau_q"] == pytest.approx(1/rq, rel=2e-3)

def test_correlated_donors_refused():
    Sc = copy.copy(S); Sc.corr_model = "suppressed-longwave"; Sc.corr_a = 0.9; Sc.corr_xi = 20e-9
    with pytest.raises(ValueError, match="configuration law"):
        realise(Sc, MAT, L=1e-6, N=64, seed=0)
    with pytest.raises(ValueError, match="configuration law"):
        all_lifetimes(Sc, MAT)
    with pytest.raises(ValueError, match="configuration law"):
        analytic_variance_J2(Sc, MAT, 1e-6, 64)
    lt = all_lifetimes(Sc, MAT, rate_sensitivity=True)  # labelled rate-only use
    assert "RATE SENSITIVITY" in lt["total"]["label"]
    assert lt["remote"]["tau_q"] > all_lifetimes(S, MAT)["remote"]["tau_q"]

def test_roughness_no_silent_defaults(tmp_path):
    Sn = copy.copy(S); Sn.delta = Sn.lam = Sn.coupling_meV_nm = None
    with pytest.raises(ValueError, match="no defaults"): S_rough(np.array([1e7]), Sn)
    with pytest.raises(ValueError, match="roughness"):
        realise(Sn, MAT, L=1e-6, N=64, seed=0)
    lt = all_lifetimes(Sn, MAT)
    assert "roughness" not in lt and lt["total"]["complete"] is False
    assert any("roughness" in e for e in lt["total"]["excludes"])
    base = ('name="x"\nn_cm2=1e11\nspacer_nm=80\ndonor_sheet_cm2=1e11\nn_bg_cm3=0\n'
            'bg_slab_nm=[-200,200]\n[subband]\ntype="fang-howard"\nb_per_nm=0.2\n')
    p = tmp_path/"s.toml"; p.write_text(base)
    assert load_sheet(p).has_roughness is False  # missing table: not modelled, no values invented
    p.write_text(base + '[roughness]\ndelta_nm=0.3\n')
    with pytest.raises(ValueError, match="incomplete"): load_sheet(p)

def test_bg_scan_from_zero_density():
    Sz = copy.copy(S); Sz.n_bg = 0.0
    pt, pq = bg_rate_per_density(Sz, MAT)
    lb = all_lifetimes(S, MAT)["background"]  # S has n_bg = 1e20 m^-3
    assert pt > 0 and pq > 0
    assert pt == pytest.approx(lb["rate_t"]/S.n_bg, rel=1e-12)
    assert pq == pytest.approx(lb["rate_q"]/S.n_bg, rel=1e-12)
    q = np.array([1e6, 1e7, 1e8])
    assert np.allclose(S_bg(q, Sz, MAT, n_bg=S.n_bg), S_bg(q, S, MAT), rtol=1e-14, atol=0)

def test_sample_sheets_load_and_fail_clearly():
    sheets = {p.parent.name: load_sheet(p) for p in
              (ROOT/"data/samples").glob("*/sheet.toml")}
    assert {"chung-2021-n1.0", "csathy-711", "pan-2003-n1.0", "nakamura-2020"} <= sheets.keys()
    c = sheets["chung-2021-n1.0"]
    assert c.n == pytest.approx(1e15) and c.width == pytest.approx(50e-9)
    assert c.d_s == pytest.approx(259.395e-9)  # calculated donor centre from well edge
    assert c.n_d is None and c.n_bg is None and not c.has_roughness
    assert c.measured_mu_cm2Vs == 36e6 and c.measured_tau_q_ps is None
    with pytest.raises(ValueError, match="no scattering mechanism"): all_lifetimes(c, MAT)
    assert remote_rate_per_density(c, MAT)[0] > 0  # scan entry point works unstated n_d
    nk = sheets["nakamura-2020"]; assert nk.n is None
    with pytest.raises(ValueError, match="not stated"): dielectric(np.array([1e7]), nk, MAT)
    assert sheets["pan-2003-n1.0"].d_s is None  # 220 nm plane unstated: not interpreted

def test_remote_mobility_asymptotic():
    mus, ds = [], [80e-9, 160e-9, 320e-9]
    for d in ds:
        Sx = copy.copy(S); Sx.d_s = d; mus.append(all_lifetimes(Sx, MAT)["remote"]["mu_cm2Vs"])
    slope = np.polyfit(np.log(ds), np.log(mus), 1)[0]
    assert 2.4 < slope < 3.6, slope
    asym = mu_remote_asymptotic(S, MAT); exact = all_lifetimes(S, MAT)["remote"]["mu_cm2Vs"]
    assert 0.2 < asym/exact < 5.0, (asym, exact)

def test_realisation_variance_and_run_size():
    r = realise(S, MAT, L=4e-6, N=256, seed=3)
    ratio = float(np.var(r["U_J"]))/analytic_variance_J2(S, MAT, 4e-6, 256)
    assert 0.6 < ratio < 1.6, ratio

def test_thscreening_asymptotic():
    exact = all_lifetimes(S, MAT)["remote"]["mu_cm2Vs"]
    assert 0.2 < mu_remote_asymptotic_thscreening(S, MAT)/exact < 5.0

def test_dingle_and_matthiessen():
    lt = all_lifetimes(S, MAT)
    assert lt["remote"]["tau_t"]/lt["remote"]["tau_q"] > 3
    assert lt["total"]["tau_t"] < min(lt[k]["tau_t"] for k in ["remote", "background", "roughness"])
    assert lt["total"]["complete"] is True
