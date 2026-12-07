"""Tests for node sample-model (frozen sample models), revised after round 1.  Reads tracked files only: the three target sheets,
data/materials/gaas.toml, src/, runs/sample-model/*/*.json, runs/cal-csathy-711/born.json and test/sample-model/fixtures/.  Modified
sheets for the unit probes are written to pytest's tmp_path from the tracked ones.  Run:
    bin/light -- env PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -m pytest -q -p no:cacheprovider test/sample-model
"""
import copy
import hashlib
import inspect
import json
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/sample-model"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import sample_model as sm          # noqa: E402
import sample_requests as rq       # noqa: E402
import build_runs as br            # noqa: E402
import make_fixtures as mf         # noqa: E402

MU = "mu_B0_m2_per_Vs"
GATE = "test gate attestation (synthetic; advisor ruling 2026-12-07 for the real run)"
RTOL_MU = 1e-12          # stated round-trip tolerance on mu(B = 0)
RUNS = ROOT / "runs/sample-model"
CSATHY, CHUNG, NAK = rq.SHEETS["csathy-711"], rq.SHEETS["chung-2021-n1.0"], rq.SHEETS["nakamura-2020"]
FIX = Path(__file__).resolve().parent / "fixtures"

H_ROUGH = {"statement": "SYNTHETIC test roughness (not a sample hypothesis): Delta = 0.3 nm, Lambda = 10 nm, dE/dh = 0.1 meV/nm.",
           "basis": ["test/sample-model/test_sample_model.py (synthetic values for the binding test only)"],
           "error": "synthetic", "independent_of_stated_mobility": True}
ROUGH = {"hypothesis": "H_rough_synthetic", "value": "included", "inline": H_ROUGH, "rms_height": {"value": 0.3, "unit": "nm"},
         "correlation_length": {"value": 10.0, "unit": "nm"}, "coupling": {"value": 0.1, "unit": "meV/nm"}}
H_DEPTH400 = {"statement": "Background regions as H_background_regions but with AlGaAs slabs 400 nm deep on each side.",
              "basis": ["C22 Sec. V.1, Eqs. (2)-(3) (two background regions); depth chosen to reproduce the gt-sheets-2 round-2 400 nm probe"],
              "error": "transport converged in depth to 0.06% at 200 nm (nodes/gt-sheets.md, Depth cutoff)", "independent_of_stated_mobility": True}


# ------------------------------------------------------------------------------------------------ fixtures
@pytest.fixture(scope="module")
def shipped():
    return {f"{p.parent.name}/{p.stem}": sm.load(p) for p in sorted(RUNS.glob("*/*.json"))}


@pytest.fixture(scope="module")
def pending(shipped):
    return shipped["csathy-711/central-pending"]


@pytest.fixture(scope="module")
def calibrated(shipped):
    return shipped["csathy-711/central-born-calibrated"]


@pytest.fixture(scope="module")
def chung(shipped):
    return shipped["chung-2021-n1.0/central-declared-bg"]


@pytest.fixture(scope="module")
def rough_calibrated():
    req = rq.csathy711(); req["roughness"] = copy.deepcopy(ROUGH); req["mechanisms"] = ["remote", "background", "roughness"]
    return sm.calibrate(sm.build(CSATHY, req, name="rough"), fitted_to=MU, gate_attestation=GATE)


def _hashed(body: dict) -> bytes:
    return mf._hashed(body)


def _refused(raw, match, exc=(sm.FrozenModelError, sm.StaleForwardModel)):
    with pytest.raises(exc, match=match):
        sm._from_bytes(raw, where="test")


def _sheet_copy(tmp_path, src, edit):
    """A modified copy of a tracked sheet (for the unit probes of round 1, major 3)."""
    text = edit(src.read_text(encoding="utf-8"))
    assert text != src.read_text(encoding="utf-8")
    p = tmp_path / src.parent.name / "sheet.toml"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")
    return p


# ------------------------------------------------------------------------------------------------ requests and shipped models
def test_requests_are_the_sheets_central():
    import sheets
    sh = sheets.load(CSATHY); r = rq.csathy711()
    assert r["donor_sheet_density"]["value"] == sh.hypothesis("H_donor_sheet").central
    assert r["donor_setback"]["value"] == sh.hypothesis("H_spacer").central
    assert r["background_geometry"]["barrier_depth_each_side"]["value"] == sh.hypothesis("H_background_regions").params["barrier_depth_nm"]
    for path, req in ((CHUNG, rq.chung2021()), (NAK, rq.nakamura2020())):
        sh = sheets.load(path)
        assert req["donor_sheet_density"]["value"] == (sh.hypothesis("H_donor_sheet").central or sh.hypothesis("H_donor_sheet").value)
        assert req["donor_setback"]["value"] == sh.calculated(sh.hypothesis("H_donor_plane").uses_calculated).value
        assert req["background"]["GaAs"]["value"] == sh.hypothesis("H_background_GaAs").central
        assert req["background"]["AlGaAs"]["value"] == sh.hypothesis("H_background_AlGaAs").central
    sh = sheets.load(NAK); r = rq.nakamura2020()
    assert r["electron_density"]["value"] == sh.hypothesis("H_density").value
    assert r["temperature"]["value"] == sh.hypothesis("H_temperature").central


def test_shipped_models_load_chain_and_forward(shipped, calibrated, pending):
    assert set(shipped) == {"csathy-711/central-pending", "csathy-711/central-born-calibrated", "csathy-711/nbg-x0.5", "csathy-711/nbg-x1.25",
                            "csathy-711/nbg-x2", "chung-2021-n1.0/central-declared-bg", "chung-2021-n1.0/central-pending",
                            "nakamura-2020/central-declared-bg"}
    assert len({f.sha256 for f in shipped.values()}) == len(shipped)
    for label, fm in shipped.items():                       # the sidecar index agrees with the files
        side = __import__("tomllib").loads((RUNS / label.split("/")[0] / "sidecar.toml").read_text())
        assert side["models"][label.split("/")[1].replace(".", "p")]["sha256"] == fm.sha256
    assert calibrated.body["lineage"]["parent_sha256"] == pending.sha256
    assert calibrated.body["lineage"]["parent_body"].encode() == pending.body_bytes          # the verified parent, embedded exactly
    out = sm.forward(calibrated)
    assert abs(out["mu_m2_per_Vs"] / calibrated.q(MU) - 1) < RTOL_MU
    born = ROOT / "runs/cal-csathy-711/born.json"
    sens = {r["background_scale"]: r for r in json.loads(born.read_text())["sensitivity"]} if born.exists() else {}
    for f in (0.5, 1.25, 2.0):
        v = shipped[f"csathy-711/nbg-x{f:g}"]
        lin = v.body["lineage"]
        assert (lin["operation"], lin["parent_sha256"], lin["params"]) == ("scale_background", calibrated.sha256, {"factor": f, "parent_background_state": "calibrated"})
        assert v.q("n_bg_GaAs_per_m3") == calibrated.q("n_bg_GaAs_per_m3") * f
        assert v.mechanisms == calibrated.mechanisms and v.body["bound_to_forward_code"] == calibrated.body["bound_to_forward_code"]
    for f in (0.5, 2.0):                        # cross-check with cal-csathy-711's sensitivity (adapter path, linearity shortcut)
        mu = sm.forward(shipped[f"csathy-711/nbg-x{f:g}"])["mu_m2_per_Vs"] * 1e4
        if f in sens: assert mu == pytest.approx(sens[f]["mu_cm2_per_Vs"], rel=1e-9)


def test_calibration_is_deterministic_and_reproduces_cal_csathy_711(pending, calibrated):
    """Re-running calibrate() on the tracked parent with the run's gate gives the shipped file byte for byte, and cal-csathy-711's n_bg."""
    again = sm.calibrate(pending, fitted_to=MU, gate_attestation=br.GATE, name="central-born-calibrated")
    assert again.raw == calibrated.raw
    import tomllib
    ref = tomllib.loads(CSATHY.read_text()).get("modelled", {}).get("H_background_calibrated", {}).get("value")
    born = ROOT / "runs/cal-csathy-711/born.json"
    if ref is None and born.exists(): ref = json.loads(born.read_text())["n_bg_well_cm3"]
    if ref is None: pytest.skip("cal-csathy-711 calibration no longer present in tracked files (migrated)")
    assert calibrated.q("n_bg_GaAs_per_m3") / 1e6 == pytest.approx(ref, rel=1e-12)
    assert calibrated.q("n_bg_GaAs_per_m3") == sm._si("volume_density", ref, "cm^-3", "ref")       # identical bits


def test_roundtrip_file(calibrated, tmp_path):
    back = sm.load(sm.write(calibrated, tmp_path / "c.json"))
    assert back.raw == calibrated.raw
    out = sm.forward(back)
    assert back.q(MU) == pytest.approx(35.0e6 * 1e-4, rel=1e-15)
    assert abs(out["mu_m2_per_Vs"] / back.q(MU) - 1) < RTOL_MU
    assert out["sample_model_sha256"] == back.sha256
    cal = back.body["calibration"]
    assert cal["relative_residual"] == cal["mu_reproduced_m2_per_Vs"] / cal["target_value_m2_per_Vs"] - 1
    assert set(cal["inversion"]) == {"reasoning", "error"} and "value_per_cm3" not in json.dumps(cal)       # no duplicate density


def test_400nm_one_writer_no_second_reader(tmp_path):
    req = rq.csathy711(400.0, {"hypothesis": "H_bg_regions_400nm", "inline": H_DEPTH400})
    cal = sm.calibrate(sm.build(CSATHY, req, name="d400"), fitted_to=MU, gate_attestation=GATE)
    back = sm.load(sm.write(cal, tmp_path / "d400.json"))
    assert back.q("barrier_depth_each_side_m") == 4e-07
    assert abs(sm.forward(back)["mu_m2_per_Vs"] / back.q(MU) - 1) < RTOL_MU


def test_variants_have_different_hashes(pending, calibrated, chung):
    again = sm.build(CSATHY, rq.csathy711(), name="central")
    assert again.raw == pending.raw                                          # deterministic
    hs = {pending.sha256, calibrated.sha256}
    for f in (0.5, 1.25, 2.0, 2):
        v = sm.scale_background(calibrated, f, name=f"v{f!r}")
        assert v.sha256 not in hs; hs.add(v.sha256)
        assert v.body["calibration"] is None and v.background_state == "modelled"
    assert sm.scale_background(calibrated, 2).body["lineage"]["params"]["factor"] == 2.0        # an int factor is recorded as a float
    v = sm.scale_background(chung, 0.5)                                      # a variant of a modelled (declared) background
    assert v.body["bound_to_forward_code"] is None and v.q("n_bg_GaAs_per_m3") == chung.q("n_bg_GaAs_per_m3") * 0.5
    req = rq.csathy711(); req["donor_sheet_density"]["value"] = 3.0e11
    assert sm.build(CSATHY, req, name="central").sha256 not in hs
    assert sm.build(CSATHY, rq.csathy711(), name="renamed").sha256 != pending.sha256


# ------------------------------------------------------------------------------------------------ round 1, major 1: binding to the verified parent
def test_reviewers_donor_edit_is_refused(calibrated):
    """The round-1 probe: Csathy donor density and setback set to the declared alternatives 3.0e11 cm^-2 and 217.395 nm, calibrated
    density, parent and residual kept, correctly re-hashed.  Both are now refused (the Julia suite checks the same fixture)."""
    b = calibrated.body
    b["quantities"]["n_d_total_per_m2"]["value"] = 3.0e15
    b["quantities"]["d_s_well_edge_to_donor_sheet_m"]["value"] = 2.17395e-07
    _refused(_hashed(b), "not its verified parent")
    # the same edit made coherently in the embedded parent too (a re-built parent, old fit copied): only physics can see it, and does
    _refused((FIX / "coherent_forgery.json").read_bytes(), "not reproduced")
    # every derived model re-derives from its parent: a scale variant with n_bg off by 1e-7 is refused
    _refused((FIX / "variant_wrong_factor.json").read_bytes(), "not its verified parent")


def test_fixtures_are_current():
    """The tracked fixtures (read by both suites) are exactly what make_fixtures.py makes from the shipped models."""
    want = mf.fixtures()
    assert json.loads((FIX / "expected.json").read_text()) == mf.EXPECTED
    assert sorted(p.stem for p in FIX.glob("*.json") if p.stem != "expected") == sorted(want)
    for name, raw in want.items():
        assert (FIX / f"{name}.json").read_bytes() == raw, name


@pytest.mark.parametrize("name", sorted(mf.EXPECTED))
def test_fixture_refused(name):
    _refused((FIX / f"{name}.json").read_bytes(), re.escape(mf.EXPECTED[name]))


# ------------------------------------------------------------------------------------------------ the loader refuses
def test_refuses_non_frozen_files(tmp_path, pending):
    with pytest.raises(sm.FrozenModelError, match="not a frozen"):
        sm.load(CSATHY)
    plain = tmp_path / "plain.json"; plain.write_text(json.dumps(pending.body))
    with pytest.raises(sm.FrozenModelError, match="not a frozen"):
        sm.load(plain)
    _refused(pending.raw + b" ", "not a frozen")
    with pytest.raises(TypeError): sm.forward(pending.body)
    with pytest.raises(sm.FrozenModelError, match="pending calibration"): sm.forward(pending)


def test_refuses_tampered_files(calibrated, tmp_path):
    raw = calibrated.raw
    i = raw.index(b'"n_bg_GaAs_per_m3"'); j = raw.index(b'"value": ', i) + len(b'"value": ')
    tampered = raw[:j] + (b"8" if raw[j:j + 1] != b"8" else b"6") + raw[j + 1:]
    p = tmp_path / "t.json"; p.write_bytes(tampered)
    with pytest.raises(sm.FrozenModelError, match="hash mismatch"): sm.load(p)


def test_unit_keys_validated(calibrated, chung):
    b = chung.body; b["quantities"]["n_bg_GaAs_per_m3"]["unit"] = "cm^-3"
    _refused(_hashed(b), "does not match its key")
    b = chung.body; b["quantities"]["well_width_m"]["value"] = "49 nm"
    _refused(_hashed(b), "not a finite number")
    b = chung.body; b["quantities"]["well_width_m"]["unit"] = "nm"
    _refused(_hashed(b), "does not match its key")
    b = chung.body; b["quantities"]["n_bg_AlGaAs_per_m3"]["value"] *= 1.0000001
    _refused(_hashed(b), "must equal")
    b = chung.body; del b["quantities"]["d_s_well_edge_to_donor_sheet_m"]
    _refused(_hashed(b), "required quantity")
    nan = chung.raw.decode().replace('"value": 5e-08', '"value": NaN', 1).encode()
    _refused(sm._file_bytes(nan[len(sm._header(chung.sha256)):-len(sm._TRAILER)]), "non-finite")
    for k in sm.REGISTRY["quantities"]:
        assert sm._unit_of_key(k) is not None and k in sm.REGISTRY["domain"], k
    assert sm._unit_of_key("roughness_coupling_J_per_m") == "J m^-1"
    s, mat = sm._dd_inputs(calibrated.body)
    assert s.n_bg == calibrated.q("n_bg_GaAs_per_m3") and s.width == calibrated.q("well_width_m") and s.n_d == calibrated.q("n_d_total_per_m2")
    assert mat["g_star"] == calibrated.q("g_star_dimensionless")


def test_loader_and_stage_take_no_choices():
    assert list(inspect.signature(sm.load).parameters) == ["path"]
    assert list(inspect.signature(sm.forward).parameters) == ["fm"]
    assert list(inspect.signature(sm.dis_donors_inputs).parameters) == ["fm"]


def test_state_is_immutable(calibrated):
    b = calibrated.body; b["quantities"]["n_d_total_per_m2"]["value"] = 3.0e15
    assert calibrated.q("n_d_total_per_m2") == 1.01e15
    with pytest.raises(Exception): calibrated.raw = b""          # frozen dataclass
    m = calibrated.materials(); m["g_star"] = 1.0
    assert calibrated.materials()["g_star"] == -0.44


def test_check_stamp(calibrated, pending):
    sm.check_stamp(calibrated, sm.forward(calibrated))
    with pytest.raises(sm.FrozenModelError, match="re-run"): sm.check_stamp(pending, sm.forward(calibrated))
    with pytest.raises(sm.FrozenModelError, match="re-run"): sm.check_stamp(calibrated, {})


# ------------------------------------------------------------------------------------------------ domain of validity
def _boundary_bodies(pending, chung, rough):
    """(body, key, setter) for every registered key, on a body where the key is free to move (no physics check: not calibrated)."""
    out = []
    for key in sm.REGISTRY["domain"]:
        if key in sm.REGISTRY["background_keys"] or key == "bg_AlGaAs_over_GaAs_dimensionless": base = chung
        elif key in sm.REGISTRY["roughness_keys"]: base = rough
        elif key == MU: base = chung
        else: base = pending
        out.append((base, key))
    return out


@pytest.fixture(scope="module")
def rough_declared():
    req = rq.chung2021(); req["roughness"] = copy.deepcopy(ROUGH); req["mechanisms"] = ["remote", "background", "roughness"]
    return sm.build(CHUNG, req, name="rough-declared")


def _set(body, key, v):
    q = body["quantities"]
    if key in ("n_bg_GaAs_per_m3", "n_bg_AlGaAs_per_m3"):
        q["bg_AlGaAs_over_GaAs_dimensionless"]["value"] = 1.0
        q["n_bg_GaAs_per_m3"]["value"] = v; q["n_bg_AlGaAs_per_m3"]["value"] = v * 1.0
    elif key == "bg_AlGaAs_over_GaAs_dimensionless":
        q[key]["value"] = v; q["n_bg_AlGaAs_per_m3"]["value"] = q["n_bg_GaAs_per_m3"]["value"] * v
    else:
        q[key]["value"] = v
    return body


def test_domain_boundaries_both_ways(pending, chung, rough_declared):
    """Every registered quantity: accepted at both ends of its declared domain, refused just outside (both sides)."""
    for base, key in _boundary_bodies(pending, chung, rough_declared):
        lo, hi = sm.REGISTRY["domain"][key]
        for v in (lo, hi):
            sm._from_bytes(_hashed(_set(base.body, key, v)), f"{key}={v}")
        below = lo - max(abs(lo) * 1e-9, 1e-300) if lo != 0 else -1e-300
        for v in (below, hi + abs(hi) * 1e-9):
            _refused(_hashed(_set(base.body, key, v)), "outside the domain")


def test_builder_refuses_outside_domain():
    req = rq.csathy711(1.0e5, {"hypothesis": "H_bg_regions_deep", "inline": H_DEPTH400})       # 100 um slabs: outside [10 nm, 10 um]
    with pytest.raises(sm.RequestError, match="outside the domain"): sm.build(CSATHY, req, name="deep")
    req = rq.chung2021(); req["roughness"] = copy.deepcopy(ROUGH); req["mechanisms"] = ["remote", "background", "roughness"]
    req["roughness"]["rms_height"] = {"value": 30.0, "unit": "nm"}                              # 30 nm rms roughness: outside
    with pytest.raises(sm.RequestError, match="outside the domain"): sm.build(CHUNG, req, name="r")


# ------------------------------------------------------------------------------------------------ round 1, major 3: units checked before freezing
def test_background_pair_in_m3_is_converted_from_its_declared_unit(tmp_path):
    def to_m3(t):
        a, b = 'unit = "cm^-3"\nscan = [1.0e13, 1.25e13]', 'unit = "cm^-3"\nscan = [2.0e13, 2.5e13]'
        assert t.count(a) == 1 and t.count(b) == 1
        return t.replace(a, 'unit = "m^-3"\nscan = [1.0e19, 1.25e19]').replace(b, 'unit = "m^-3"\nscan = [2.0e19, 2.5e19]')
    p = _sheet_copy(tmp_path, CHUNG, to_m3)
    import sheets
    assert sheets.load(p).hypothesis("H_background_GaAs").unit == "m^-3"
    req = rq.chung2021()
    req["background"]["GaAs"].update(value=1.25e19, unit="m^-3"); req["background"]["AlGaAs"].update(value=2.5e19, unit="m^-3")
    fm = sm.build(p, req, name="m3")
    assert fm.q("n_bg_GaAs_per_m3") == 1.25e19 and fm.q("n_bg_AlGaAs_per_m3") == 2.5e19       # not 1.25e25
    with pytest.raises(sm.RequestError, match="not the unit"):                                  # the request's unit must be the declared one
        sm.build(p, rq.chung2021(), name="cm3")
    with pytest.raises(sm.RequestError, match="not the unit"):                                  # and on the tracked sheet the other way round
        sm.build(CHUNG, req, name="m3")


def test_calculated_setback_unit_and_reference_plane(tmp_path):
    def unit_m(t):
        return t.replace('[calculated.donor_layer_centre_from_well_edge_nm]\nvalue = 259.395\nunit = "nm"',
                         '[calculated.donor_layer_centre_from_well_edge_nm]\nvalue = 259.395\nunit = "m"')
    p = _sheet_copy(tmp_path, CHUNG, unit_m)
    with pytest.raises(sm.RequestError, match="not the unit"): sm.build(p, rq.chung2021(), name="x")
    req = rq.chung2021(); req["donor_setback"]["unit"] = "m"
    with pytest.raises(sm.RequestError, match="outside the domain"): sm.build(p, req, name="x")        # 259.395 m, converted as declared
    # the calculated value measured from the well CENTRE is refused for a well-edge distance
    p2 = _sheet_copy(tmp_path / "c", CHUNG, lambda t: t.replace('uses_calculated = "donor_layer_centre_from_well_edge_nm"',
                                                                   'uses_calculated = "well_centre_to_donor_layer_centre_nm"'))
    req = rq.chung2021(); req["donor_setback"]["value"] = 284.395
    with pytest.raises(sm.RequestError, match="not from the well edge"): sm.build(p2, req, name="x")
    req = rq.chung2021(); req["donor_setback"]["reference_plane"] = "well_centre"
    with pytest.raises(sm.RequestError, match="reference_plane"): sm.build(CHUNG, req, name="x")
    req = rq.chung2021(); req["donor_setback"]["unit"] = "m"
    with pytest.raises(sm.RequestError, match="not the unit"): sm.build(CHUNG, req, name="x")


def test_materials_must_carry_the_slot_unit():
    for slot, wrong in (("m_star", "gaAs_gamma_band_gap"), ("m_star", "gaAs_static_dielectric_low_temperature"),
                        ("epsilon_r", "gaAs_band_edge_electron_mass"), ("g_star", "gaAs_static_dielectric_low_temperature"),
                        ("g_star", "gaAs_2d_effective_g_factor")):
        req = rq.csathy711(); req["materials"][slot] = wrong
        with pytest.raises(sm.RequestError, match="this slot takes only|no numeric value"): sm.build(CSATHY, req, name="x")
    req = rq.csathy711(); req["roughness"] = copy.deepcopy(ROUGH); req["mechanisms"] = ["remote", "background", "roughness"]
    req["roughness"]["rms_height"]["unit"] = "Angstrom"
    with pytest.raises(sm.RequestError, match="is not a length unit"): sm.build(CSATHY, req, name="x")
    req = rq.csathy711(); req["donor_sheet_density"]["unit"] = "m^-2"
    with pytest.raises(sm.RequestError, match="not the unit"): sm.build(CSATHY, req, name="x")


# ------------------------------------------------------------------------------------------------ round 1, major 4: the inputs the targets need
def test_nakamura_T_C(shipped):
    fm = shipped["nakamura-2020/central-declared-bg"]
    q = fm.body["quantities"]
    assert (q["n_e_per_m2"]["value"], q["n_e_per_m2"]["status"], q["n_e_per_m2"]["hypothesis"]) == (7.0e14, "modelled", "H_density")
    assert (q["temperature_K"]["value"], q["temperature_K"]["status"], q["temperature_K"]["hypothesis"]) == (0.022, "modelled", "H_temperature")
    assert fm.body["model"]["well_structure"] == {"value": "single_well_other_wells_empty", "hypothesis": "H_screening_wells_empty"}
    assert MU not in q and fm.background_state == "modelled"
    assert q["d_s_well_edge_to_donor_sheet_m"]["value"] == 8.7e-08 and q["well_width_m"]["value"] == 3e-08
    with pytest.raises(sm.CalibrationRefused): sm.calibrate(sm.build(NAK, {**rq.nakamura2020(), "background": {"mode": "calibrate",
        "AlGaAs_over_GaAs": {"hypothesis": "H_background_AlGaAs", "value": 2.0}}}, name="p"), fitted_to=MU, gate_attestation=GATE)
    r = rq.nakamura2020(); r["well_structure"] = {"value": "single_well", "stated": "structure.description"}
    with pytest.raises(sm.RequestError, match="does not state a single well"): sm.build(NAK, r, name="x")
    r = rq.nakamura2020(); r["electron_density"] = "stated"
    with pytest.raises(sm.RequestError, match="does not state"): sm.build(NAK, r, name="x")
    r = rq.nakamura2020(); r["temperature"]["value"] = 15.0
    with pytest.raises(sm.RequestError, match="not a declared value"): sm.build(NAK, r, name="x")
    r = rq.csathy711(); r["electron_density"] = {"hypothesis": "H_density", "value": 0.7e11, "unit": "cm^-2"}
    with pytest.raises(sm.RequestError, match="may not shadow"): sm.build(CSATHY, r, name="x")
    r = rq.csathy711(); r["well_structure"] = {"value": "single_well_other_wells_empty", "hypothesis": "H_envelope"}
    with pytest.raises(sm.RequestError, match="other wells are empty"): sm.build(CSATHY, r, name="x")


def test_chung_T_B(shipped):
    fm = shipped["chung-2021-n1.0/central-declared-bg"]
    assert fm.q("n_bg_GaAs_per_m3") == 1.25e19 and fm.q("bg_AlGaAs_over_GaAs_dimensionless") == 2.0
    assert fm.q("d_s_well_edge_to_donor_sheet_m") == 2.59395e-07 and fm.q("temperature_K") == 0.03
    assert fm.body["quantities"][MU]["status"] == "stated"           # a CHECK for this model (not calibrated)
    assert shipped["chung-2021-n1.0/central-pending"].background_state == "pending_calibration"


def test_every_model_carries_the_stage_inputs(shipped):
    """What the named consumers take from the frozen model (migration note): n_e, w, T, m*, eps, g*, and for dis-donors the disorder."""
    for label, fm in shipped.items():
        for k in ("n_e_per_m2", "well_width_m", "temperature_K", "m_star_over_m_e_dimensionless", "epsilon_r_dimensionless", "g_star_dimensionless"):
            fm.q(k)
        m = fm.materials()
        assert (m["m_star_over_m_e"], m["epsilon_r"], m["g_star"]) == (0.067, 12.35, -0.44), label


# ------------------------------------------------------------------------------------------------ calibration contract
@pytest.mark.parametrize("what", ["tau_q", "mu", "electrons.mobility_cm2_per_Vs", "mu_B0_m2_per_Vs ", "MU_B0_M2_PER_VS", "n_e_per_m2",
                                  "input:electrons.mobility_cm2_per_Vs", "trace.derived_checks", None, 3500.0, ["mu_B0_m2_per_Vs"]])
def test_calibration_refuses_anything_but_mu(pending, what):
    with pytest.raises(sm.CalibrationRefused, match="refused|only"):
        sm.calibrate(pending, fitted_to=what, gate_attestation=GATE)


def test_calibration_contract(pending, calibrated, chung):
    with pytest.raises(sm.CalibrationRefused, match="pending"): sm.calibrate(calibrated, fitted_to=MU, gate_attestation=GATE)
    with pytest.raises(sm.CalibrationRefused, match="gate"): sm.calibrate(pending, fitted_to=MU, gate_attestation="  ")
    with pytest.raises(sm.CalibrationRefused, match="pending"): sm.calibrate(sm.scale_background(calibrated, 2.0), fitted_to=MU, gate_attestation=GATE)
    with pytest.raises(sm.CalibrationRefused, match="pending"): sm.calibrate(chung, fitted_to=MU, gate_attestation=GATE)


def test_roughness_fit_cannot_be_combined_with_a_model_without_roughness(rough_calibrated, calibrated):
    rc = rough_calibrated
    assert rc.mechanisms == ("remote", "background", "roughness") and calibrated.mechanisms == ("remote", "background")
    out = sm.forward(rc)
    assert set(out["per_mechanism"]) == {"remote", "background", "roughness"}
    assert abs(out["mu_m2_per_Vs"] / rc.q(MU) - 1) < RTOL_MU
    assert rc.q("n_bg_GaAs_per_m3") < calibrated.q("n_bg_GaAs_per_m3")
    _refused(rc.raw.replace(b'"value": "included"', b'"value": "omitted"', 1), "hash mismatch")
    b = rc.body                                                    # roughness removed and re-hashed: calibration block disagrees
    b["model"]["mechanisms"] = ["remote", "background"]; b["model"]["mechanisms_excluded"] = ["roughness"]
    b["model"]["roughness"] = {"value": "omitted", "hypothesis": "H_rough_synthetic"}
    for k in sm.REGISTRY["roughness_keys"]: del b["quantities"][k]
    _refused(_hashed(b), "calibration mechanisms differ")
    b["calibration"]["mechanisms_included"] = ["remote", "background"]; b["calibration"]["mechanisms_excluded"] = ["roughness"]
    b["calibration"]["excluded_absorbed_into_n_bg"] = True
    _refused(_hashed(b), "not its verified parent")               # ... and with the block rewritten, the embedded parent still has roughness


def test_stale_forward_code_refused(calibrated):
    _refused((FIX / "stale_forward_code.json").read_bytes(), "forward code", exc=sm.StaleForwardModel)
    raw = (FIX / "stale_forward_code.json").read_bytes()           # even a FrozenModel made around the reader is refused by the stage calls
    fake = sm.FrozenModel(sm._HEADER.match(raw).group(1).decode(), raw)
    with pytest.raises(sm.StaleForwardModel): sm.forward(fake)
    with pytest.raises(sm.StaleForwardModel): sm.dis_donors_inputs(fake)


def test_dis_donors_inputs_for_stages(calibrated, pending):
    s, mat = sm.dis_donors_inputs(calibrated)
    assert s.n_bg == calibrated.q("n_bg_GaAs_per_m3") and s.bg_barriers == (calibrated.q("barrier_depth_each_side_m"), 2.0)
    assert mat["m_star"] == calibrated.q("m_star_over_m_e_dimensionless") * sm.dd.ME and mat["epsilon_r"] == calibrated.q("epsilon_r_dimensionless")
    with pytest.raises(sm.FrozenModelError, match="pending"): sm.dis_donors_inputs(pending)


# ------------------------------------------------------------------------------------------------ the builder refuses
def _bad(mutate, match, sheet=CSATHY, base=rq.csathy711):
    req = base(); mutate(req)
    with pytest.raises(sm.RequestError, match=match):
        sm.build(sheet, req, name="bad")


def test_builder_refuses_incomplete_or_undeclared():
    _bad(lambda r: r.pop("roughness"), "missing")
    _bad(lambda r: r.pop("well_structure"), "missing")
    _bad(lambda r: r.pop("temperature"), "missing")
    _bad(lambda r: r.update(extra=1), "unknown")
    _bad(lambda r: r["donor_sheet_density"].update(value=1.0e11), "not a declared value")
    _bad(lambda r: r["donor_sheet_density"].update(value="central"), "not a finite number")
    _bad(lambda r: r["donor_setback"].update(value=256.5950001), "not a declared value")
    _bad(lambda r: r["donor_sheet_density"].update(hypothesis="H_spacer"), "does not fill")
    _bad(lambda r: r["background"]["AlGaAs_over_GaAs"].update(hypothesis="H_background_calibrated", inline=None), "calibrated sheet entry|does not supply")
    _bad(lambda r: r["background"]["AlGaAs_over_GaAs"].update(hypothesis="H_envelope"), "shadow")
    _bad(lambda r: r["background"].update(mode="value"), "mode")
    _bad(lambda r: r.update(mechanisms=["remote", "background", "roughness"]), "disagree")
    _bad(lambda r: r["background_geometry"]["barrier_depth_each_side"].update(value=400.0), "declares barrier depth")
    _bad(lambda r: r["background_geometry"]["barrier_depth_each_side"].update(unit="um", value=0.2), "declares barrier depth")
    _bad(lambda r: r["approximation"].pop("inline"), "not a hypothesis of the sheet")
    _bad(lambda r: r["approximation"].update(value="exact_partial_waves"), "not in")
    _bad(lambda r: r["approximation"]["inline"].update(basis=[]), "nonempty basis")
    _bad(lambda r: r["materials"].update(m_star="no_such_constant"), "not in")
    _bad(lambda r: r["materials"].pop("g_star"), "exactly")
    _bad(lambda r: r["envelope"].update(width_nm=49.0), "fields must be")
    _bad(lambda r: r["background"]["AlGaAs_over_GaAs"].update(value=-1.0), "outside the domain")    # same rule as the reader (ratio)
    _bad(lambda r: r["background"]["AlGaAs_over_GaAs"].update(value=200.0), "outside the domain", sheet=CHUNG, base=lambda: {**rq.chung2021("calibrate"),
         "background": {"mode": "calibrate", "AlGaAs_over_GaAs": {"hypothesis": "H_bg_ratio_x", "value": 200.0, "inline": rq.H_RATIO}}})
    with pytest.raises(sm.RequestError, match="name"):
        sm.build(CSATHY, rq.csathy711(), name="")
    # a ratio of 0 (no barrier background) is inside the domain: builder and readers agree (round 1 minor)
    r = rq.chung2021("calibrate"); r["background"] = {"mode": "calibrate", "AlGaAs_over_GaAs": {"hypothesis": "H_bg_ratio_0", "value": 0.0, "inline": rq.H_RATIO}}
    assert sm.build(CHUNG, r, name="r0").q("bg_AlGaAs_over_GaAs_dimensionless") == 0.0


def test_calibrated_sheet_entries_are_not_read(pending):
    import sheets
    prov = pending.body["provenance"]
    assert prov["sheet_calibrated_entries_not_read"] == sorted(sheets.load(CSATHY).calibrated)
    assert "H_background_calibrated" not in pending.body["hypotheses"]


def test_builder_does_not_need_the_calibrated_accessor():
    """Round 1 minor: the builder keeps working if the sheet reader drops calibrated entries (schema cleanup)."""
    class NoCal:
        pass
    assert sm._calibrated_entries(NoCal()) == []
