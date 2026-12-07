import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parents[2]/"src/dis-donors"))
from dis_donors import *

ROOT = Path(__file__).parents[2]
MAT = load_materials(ROOT/"data/materials/gaas.toml")
S = load_sheet(ROOT/"test/dis-donors/sheet_test.toml")

def test_units_and_scales():
    assert 0.06 < MAT["m_star_over_me"] < 0.075 and 12.0 < MAT["epsilon_r"] < 13.5  # gt-materials owns value
    sc = scales(S, MAT, B=5.0)
    assert abs(sc["lB_nm"]-11.47) < 0.05  # sqrt(hbar/eB)
    assert 8 < sc["EC_meV"] < 12
    assert abs(S.n-1e15) < 1e6 and abs(S.d_s-80e-9) < 1e-15

def test_form_factors():
    b = sheet_b(MAT, S); q = np.logspace(6, 9, 8)
    # independent numeric z-integrals vs the analytic FH forms used in production
    assert np.allclose(donor_form_factor_numeric(q, S, MAT), donor_form_factor_fh_analytic(q, b), rtol=2e-3)
    assert np.allclose(donor_form_factor(q, S, MAT), donor_form_factor_fh_analytic(q, b), rtol=1e-12)
    # ee numeric is z-grid limited at q=1e9 (q*dz~0.3): 3e-3 up to 3.7e8, 1e-2 overall
    assert np.allclose(ee_form_factor_numeric(q[:-1], S, MAT), ee_form_factor_fh_analytic(q[:-1], b), rtol=3e-3)
    assert np.allclose(ee_form_factor_numeric(q, S, MAT), ee_form_factor_fh_analytic(q, b), rtol=1e-2)
    assert abs(ee_form_factor(np.array([0.0]), S, MAT)[0]-1.0) < 2e-3  # dictionary F(0)=1

def test_single_donor_vs_coulomb():
    # zero-thickness limit (huge b): U(r) -> -e^2/(4pi eps eps0 sqrt(r^2+d^2))
    S2 = load_sheet(ROOT/"test/dis-donors/sheet_test.toml"); S2.b = 5e10
    r = np.array([0.0, 40e-9, 80e-9, 300e-9])
    ana = -(E**2/(4*np.pi*MAT["epsilon_r"]*EPS0))/np.sqrt(r**2+S2.d_s**2)
    assert np.allclose(single_donor_realspace(r, S2, MAT), ana, rtol=3e-3)
    # FT pair: Hankel transform of u1(q) reproduces real-space (FH case)
    from scipy.special import j0
    from scipy.integrate import quad
    for rr in [0.0, 100e-9]:
        val, _ = quad(lambda q: q/(2*np.pi)*float(u1_remote(np.array([q]), S, MAT)[0])*j0(q*rr), 0, 3e9, limit=300)
        assert abs(val/float(single_donor_realspace(np.array([rr]), S, MAT)[0])-1) < 0.03

def test_power_spectrum_vs_analytic():
    # remote-only realisation; radial spectrum vs n_d|u1|^2 (factor <~2 per bin, mean ratio ~1)
    rs = [realise(S, MAT, L=2e-6, N=128, seed=k, include=("remote",)) for k in range(6)]
    qs = None; Ss = []
    for r in rs:
        qc, Sc = radial_power_spectrum(r["U_J"], 2e-6); qs = qc; Ss.append(Sc)
    Sm = np.nanmean(Ss, axis=0); ok = np.isfinite(qs) & (qs > 3e6) & (qs < 4e7)
    ana = S_remote(qs[ok], S, MAT); ratio = Sm[ok]/ana
    assert np.all((ratio > 0.35) & (ratio < 3.0)), ratio
    assert abs(np.log10(np.median(ratio))) < 0.25, ratio

def test_remote_mobility_asymptotic():
    # large kF d: mu ~ (kF d)^3 ; compare Born integral slope and closed-form approx
    mus, ds = [], [80e-9, 160e-9, 320e-9]
    for d in ds:
        Sx = load_sheet(ROOT/"test/dis-donors/sheet_test.toml"); Sx.d_s = d
        mus.append(all_lifetimes(Sx, MAT)["remote"]["mu_cm2Vs"])
    slope = np.polyfit(np.log(ds), np.log(mus), 1)[0]
    assert 2.4 < slope < 3.6, slope
    asym = mu_remote_asymptotic(S, MAT); exact = all_lifetimes(S, MAT)["remote"]["mu_cm2Vs"]
    assert 0.2 < asym/exact < 5.0, (asym, exact)  # asymptotic formula: order-unity agreement only

def test_realisation_variance_and_run_size():
    # OOM regression: the actual run size (N=256, L=4 um, ~16000 donors) must complete
    # in O(N^2) memory, and its variance must match (1/L^2) sum_q S(q) for all mechanisms
    # (catches FFT normalisation and the Hermitian/Gaussian factor-of-2).
    r = realise(S, MAT, L=4e-6, N=256, seed=3)
    var_ana = analytic_variance_J2(S, MAT, 4e-6, 256)
    ratio = float(np.var(r["U_J"]))/var_ana
    assert 0.6 < ratio < 1.6, ratio  # one realisation: dominated by few low-q modes

def test_thscreening_asymptotic():
    # th-screening Eq. sc:mob closed form vs full Born integral at the test sheet
    exact = all_lifetimes(S, MAT)["remote"]["mu_cm2Vs"]
    asym = mu_remote_asymptotic_thscreening(S, MAT)
    assert 0.2 < asym/exact < 5.0, (asym, exact)

def test_dingle_and_matthiessen():
    lt = all_lifetimes(S, MAT)
    assert lt["remote"]["tau_t"]/lt["remote"]["tau_q"] > 3  # small-angle remote scattering
    assert lt["total"]["tau_t"] < min(lt[k]["tau_t"] for k in ["remote", "background", "roughness"])
