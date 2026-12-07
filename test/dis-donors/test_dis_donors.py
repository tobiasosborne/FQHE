import copy, csv, hashlib, sys, tomllib
from dataclasses import replace
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).parents[2]/"src/dis-donors"))
from dis_donors import *
import make_run

ROOT = Path(__file__).parents[2]
MAT_PATH = ROOT/"data/materials/gaas.toml"
SHEET_PATH = ROOT/"test/dis-donors/sheet_test.toml"
MAT = load_materials(MAT_PATH)
S = load_sheet(SHEET_PATH)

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
    with pytest.raises(ValueError, match="configuration law"):
        lifetimes(lambda q: S_remote(q, Sc, MAT), Sc, MAT)
    # A caller's uncorrelated integration sheet cannot bypass the spectrum guard.
    with pytest.raises(ValueError, match="configuration law"):
        lifetimes(lambda q: S_remote(q, Sc, MAT), S, MAT)
    with pytest.raises(ValueError, match="configuration law"):
        remote_rate_per_density(Sc, MAT)
    lt = all_lifetimes(Sc, MAT, rate_sensitivity=True)  # labelled rate-only use
    assert "RATE SENSITIVITY" in lt["total"]["label"]
    assert lt["remote"]["label"] == lt["total"]["label"]
    assert lt["remote"]["tau_q"]*1e12 == pytest.approx(23.9584, rel=1e-5)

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
    complete_values = base + '[roughness]\ndelta_nm=0.3\nlambda_nm=5\ncoupling_meV_per_nm=5\n'
    for provenance in ("", 'provenance = "  "\n', "provenance = 1\n"):
        p.write_text(complete_values + provenance)
        with pytest.raises(ValueError, match="provenance"):
            load_sheet(p)
    with pytest.raises(ValueError, match="provenance"):
        all_lifetimes(replace(S, roughness_provenance=None), MAT)

def _csv_rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))

def test_scan_roughness_matches_lifetimes_and_potential(tmp_path, monkeypatch):
    monkeypatch.setattr(make_run, "N", 64)
    original = ROOT/"data/samples/chung-2021-n1.0/sheet.toml"
    path = tmp_path/"with-roughness.toml"
    rough = _TS["roughness"]
    provenance = 'Synthetic test assumption, with "quoted" provenance'
    path.write_text(original.read_text() + "\n[roughness]\n"
                    f'delta_nm = {rough["delta_nm"]}\nlambda_nm = {rough["lambda_nm"]}\n'
                    f'coupling_meV_per_nm = {rough["coupling_meV_per_nm"]}\n'
                    f"provenance = '{provenance}'\n")
    s = load_sheet(path)
    make_run.scan_run(MAT, s, MAT_PATH, path, tmp_path, seed=1)
    lifetimes_rows = {row["mechanism"]: row for row in _csv_rows(tmp_path/"lifetimes.csv")}
    grid = _csv_rows(tmp_path/"scan_grid.csv")
    ref = next(row for row in grid if float(row["n_d_over_n"]) == 1 and float(row["n_bg_cm3"]) == 0)
    scans = _csv_rows(tmp_path/"scans.csv")
    slices = [row for row in scans if (row["scan"], row["value"]) in
              {("n_bg_cm3", "0"), ("spacer_nm", "259.395")}]
    assert len(slices) == 2
    for key in ("tau_t_ps", "tau_q_ps", "mu_cm2_per_Vs"):
        assert ref[key] == lifetimes_rows["total"][key]
    for row in slices:
        assert row["mu_total_cm2_per_Vs"] == ref["mu_cm2_per_Vs"]
        assert row["tau_q_ps"] == ref["tau_q_ps"]
    assert float(ref["mu_cm2_per_Vs"]) == pytest.approx(310260, rel=1e-5)
    assert lifetimes_rows["roughness"]["provenance"] == provenance

    sidecar = tomllib.loads((tmp_path/"sidecar.toml").read_text())
    assert sidecar["total_complete"]
    assert "roughness" in sidecar["mechanisms_in_potential"]
    assert provenance in sidecar["roughness"]
    assert sidecar["potential_variance_meV2_roughness"] > 0
    s_ref = replace(s, n_d=s.n, n_bg=0)
    potential = np.load(tmp_path/"potential_bare_meV.npy")
    clean = realise(s_ref, MAT, L=make_run.L, N=make_run.N, seed=1,
                    include=("remote", "background"))["U_meV"]
    assert np.std(potential - clean) > 0.1

def test_writer_uses_measurements_only_for_comparison(tmp_path, monkeypatch):
    monkeypatch.setattr(make_run, "N", 64)
    base, measured = tmp_path/"base", tmp_path/"measured"
    base.mkdir()
    measured.mkdir()
    make_run.standard_run(MAT, S, MAT_PATH, SHEET_PATH, base, seed=1)
    path = tmp_path/"with-measurements.toml"
    path.write_text("measured_mobility_cm2Vs = 200000\nmeasured_tau_q_ps = 1\n" + SHEET_PATH.read_text())
    s = load_sheet(path)
    lt, _ = make_run.standard_run(MAT, s, MAT_PATH, path, measured, seed=1)
    for name in ("potential_bare_meV.npy", "donor_positions_nm.csv", "lifetimes.csv", "scans.csv"):
        assert (base/name).read_bytes() == (measured/name).read_bytes()
    without_measurements = tomllib.loads((base/"sidecar.toml").read_text())
    with_measurements = tomllib.loads((measured/"sidecar.toml").read_text())
    assert with_measurements.pop("measured_mu_cm2Vs") == 200000
    assert with_measurements.pop("measured_tau_q_ps") == 1
    assert with_measurements.pop("computed_mu_over_measured") == pytest.approx(lt["total"]["mu_cm2Vs"]/200000, rel=1e-5)
    assert with_measurements.pop("computed_tau_q_over_measured") == pytest.approx(lt["total"]["tau_q"]*1e12, rel=1e-5)
    assert with_measurements.pop("sheet") == str(path)
    without_measurements.pop("sheet")
    assert with_measurements.pop("sheet_sha256") == hashlib.sha256(path.read_bytes()).hexdigest()
    assert without_measurements.pop("sheet_sha256") == hashlib.sha256(SHEET_PATH.read_bytes()).hexdigest()
    assert with_measurements == without_measurements

def test_scan_writer_uses_measurements_only_for_comparison(tmp_path, monkeypatch):
    monkeypatch.setattr(make_run, "N", 64)
    path = ROOT/"data/samples/chung-2021-n1.0/sheet.toml"
    s = load_sheet(path)
    base, changed = tmp_path/"base", tmp_path/"changed"
    base.mkdir()
    changed.mkdir()
    make_run.scan_run(MAT, s, MAT_PATH, path, base, seed=1)
    changed_s = replace(s, measured_mu_cm2Vs=s.measured_mu_cm2Vs/2, measured_tau_q_ps=1)
    make_run.scan_run(MAT, changed_s, MAT_PATH, path, changed, seed=1)

    for name in ("potential_bare_meV.npy", "donor_positions_nm.csv", "lifetimes.csv", "scans.csv"):
        assert (base/name).read_bytes() == (changed/name).read_bytes()
    for base_row, changed_row in zip(_csv_rows(base/"scan_grid.csv"),
                                     _csv_rows(changed/"scan_grid.csv"), strict=True):
        base_ratio = float(base_row.pop("mu_over_measured_mu"))
        changed_ratio = float(changed_row.pop("mu_over_measured_mu"))
        assert changed_ratio == pytest.approx(2*base_ratio, rel=1e-5)
        assert changed_row == base_row
    base_sidecar = tomllib.loads((base/"sidecar.toml").read_text())
    changed_sidecar = tomllib.loads((changed/"sidecar.toml").read_text())
    assert changed_sidecar.pop("measured_mu_cm2Vs") == base_sidecar.pop("measured_mu_cm2Vs")/2
    assert changed_sidecar.pop("computed_mu_over_measured") == pytest.approx(
        2*base_sidecar.pop("computed_mu_over_measured"), rel=1e-5)
    assert changed_sidecar.pop("measured_tau_q_ps") == 1
    assert changed_sidecar.pop("computed_tau_q_over_measured") > 0
    assert changed_sidecar == base_sidecar

def test_scan_refuses_stated_background_density(tmp_path):
    path = ROOT/"data/samples/chung-2021-n1.0/sheet.toml"
    s = load_sheet(path)
    for density in (0.0, 1e20):
        with pytest.raises(ValueError, match="requires an unstated n_bg"):
            make_run.scan_run(MAT, replace(s, n_bg=density), MAT_PATH, path, tmp_path, seed=1)
    assert not list(tmp_path.iterdir())

def test_gated_background_calibration_on_synthetic_sheet(monkeypatch):
    source = "TEST synthetic test-sheet zero-field mobility"
    with pytest.raises(TypeError, match="gate_passed"):
        calibrate_background(S, 200000, MAT, source=source)
    with pytest.raises(ValueError, match="calibration gate"):
        calibrate_background(S, 200000, MAT, gate_passed=False, source=source)
    with pytest.raises(ValueError, match="already exceed"):
        calibrate_background(S, 1e7, MAT, gate_passed=True, source=source)

    result = calibrate_background(S, 200000, MAT, gate_passed=True, source=source)
    assert set(result) == {"modelled"}
    entry = result["modelled"]["H_background_calibrated"]
    assert entry["kind"] == "calibrated"
    assert entry["calibrated_on"] == {
        "quantity": "electrons.mobility_cm2_per_Vs", "label": "mu(B=0)", "source": source,
    }
    assert entry["independent_of_stated_mobility"] is False
    assert "includes remote, background, roughness and excludes none" in entry["reasoning"]

    monkeypatch.syspath_prepend(str(ROOT/"src/gt-sheets"))
    import sheets
    inputs = {section: {key: "not stated" for key, spec in keys.items() if spec["core"]}
              for section, keys in sheets.REGISTRY["inputs"].items()}
    inputs["electrons"]["mobility_cm2_per_Vs"] = {"value": 200000, "source": source}
    schema_sheet = sheets.Sheet("synthetic-test-sheet", {
        "schema": {"version": 1}, "identity": {"name": S.name},
        "sources": {"TEST": {"cite": "Synthetic test sheet", "local": str(SHEET_PATH)}},
        "inputs": inputs, **result,
    })
    density_cm3 = schema_sheet.calibrated["H_background_calibrated"].value
    assert density_cm3 == pytest.approx(5.75204e14, rel=1e-5)
    forward = all_lifetimes(replace(S, n_bg=density_cm3*1e6), MAT)["total"]
    assert forward["mu_cm2Vs"] == pytest.approx(200000, rel=1e-12)
    assert S.n_bg == 1e20

def test_background_calibration_with_barriers_and_excluded_roughness():
    width = 50e-9
    s = replace(S, subband_type="square-well", width=width,
                bg_slab=(0.0, width), bg_barriers=(200e-9, 2.0), n_bg=None,
                delta=None, lam=None, coupling_meV_nm=None, roughness_provenance=None)
    target_mu = 200000
    source = "TEST synthetic square-well mobility"
    omitted = "roughness (no explicit [roughness] table)"
    with pytest.raises(ValueError, match="accept_excluded=.*roughness"):
        calibrate_background(s, target_mu, MAT, gate_passed=True, source=source)
    with pytest.raises(ValueError, match="accept_excluded=.*roughness"):
        calibrate_background(s, target_mu, MAT, gate_passed=True, source=source,
                             accept_excluded=["background (n_bg not stated)"])

    result = calibrate_background(s, target_mu, MAT, gate_passed=True, source=source,
                                  accept_excluded=[omitted])
    entry = result["modelled"]["H_background_calibrated"]
    assert f"includes remote, background and excludes {omitted}" in entry["reasoning"]
    assert "mobility deficit from the excluded mechanisms is absorbed into n_bg" in entry["error"]
    assert entry["supplies"] == ["background_density_GaAs_per_cm3", "background_density_AlGaAs_per_cm3"]
    assert entry["params"] == {"barrier_over_well": 2.0, "barrier_depth_nm": pytest.approx(200)}
    forward = all_lifetimes(replace(s, n_bg=entry["value"]*1e6), MAT)["total"]
    assert entry["value"] > 0
    assert forward["mu_cm2Vs"] == pytest.approx(target_mu, rel=1e-12)
    assert s.n_bg is None

def test_layered_background_uses_same_spectrum_as_separate_slabs():
    w, depth, ratio = 50e-9, 200e-9, 2.0
    s = replace(S, subband_type="square-well", width=w,
                bg_slab=(0.0, w), bg_barriers=(depth, ratio))
    q = np.geomspace(1e6, 1e9, 12)
    expected = sum(S_bg(q, replace(s, bg_slab=(z0, z1), bg_barriers=None), MAT, n_bg=s.n_bg*factor)
                   for z0, z1, factor in ((0.0, w, 1.0), (-depth, 0.0, ratio), (w, w+depth, ratio)))
    np.testing.assert_allclose(S_bg(q, s, MAT), expected, rtol=1e-14, atol=0)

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
