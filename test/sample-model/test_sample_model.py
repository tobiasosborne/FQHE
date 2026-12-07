"""Tests for node sample-model (frozen sample models).  Reads tracked files only: the csathy-711 sheet, data/materials/gaas.toml,
src/, and the shipped runs/sample-model/csathy-711/*.json.  Run:
    bin/light -- .venv/bin/python -m pytest -q -p no:cacheprovider test/sample-model
"""
import hashlib
import inspect
import json
import math
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/sample-model"))
import sample_model as sm          # noqa: E402
import build_csathy711 as bc       # noqa: E402

MU = "mu_B0_m2_per_Vs"
GATE = "test gate attestation (synthetic; advisor ruling 2026-12-07 for the real run)"
RTOL_MU = 1e-12          # stated round-trip tolerance on mu(B = 0)
SHIPPED = ROOT / "runs/sample-model/csathy-711"

H_ROUGH = {"statement": "SYNTHETIC test roughness (not a sample hypothesis): Delta = 0.3 nm, Lambda = 10 nm, dE/dh = 0.1 meV/nm.",
           "basis": ["test/sample-model/test_sample_model.py (synthetic values for the binding test only)"],
           "error": "synthetic", "independent_of_stated_mobility": True}
H_DEPTH400 = {"statement": "Background regions as H_background_regions but with AlGaAs slabs 400 nm deep on each side.",
              "basis": ["C22 Sec. V.1, Eqs. (2)-(3) (two background regions); depth chosen to reproduce the gt-sheets-2 round-2 400 nm probe"],
              "error": "transport converged in depth to 0.06% at 200 nm (nodes/gt-sheets.md, Depth cutoff)", "independent_of_stated_mobility": True}


# ------------------------------------------------------------------------------------------------ fixtures (shared: calibration ~6 s)
@pytest.fixture(scope="module")
def pending():
    return sm.build(bc.SHEET, bc.central_request(), name="central")


@pytest.fixture(scope="module")
def calibrated(pending):
    return sm.calibrate(pending, fitted_to=MU, gate_attestation=GATE)


@pytest.fixture(scope="module")
def rough_calibrated():
    req = bc.central_request()
    req["roughness"] = {"hypothesis": "H_rough_synthetic", "value": "included", "inline": H_ROUGH,
                        "rms_height_nm": 0.3, "correlation_length_nm": 10.0, "coupling_meV_per_nm": 0.1}
    req["mechanisms"] = ["remote", "background", "roughness"]
    return sm.calibrate(sm.build(bc.SHEET, req, name="rough"), fitted_to=MU, gate_attestation=GATE)


def _bytes_with_hash(body: dict) -> bytes:
    """A correctly hashed file for an arbitrary body, bypassing the writer's validation (simulates a hand-made or edited file)."""
    b = json.dumps(body, sort_keys=True, indent=1, ensure_ascii=False).encode()
    return sm._header(hashlib.sha256(b).hexdigest()) + b + sm._TRAILER


def _refused(raw, match, exc=sm.FrozenModelError):
    with pytest.raises(exc, match=match):
        sm._from_bytes(raw, where="test")


# ------------------------------------------------------------------------------------------------ round trip and agreement
def test_central_request_is_the_sheets_central():
    import sheets
    sh = sheets.load(bc.SHEET)
    req = bc.central_request()
    assert req["donor_sheet_density_per_cm2"]["value"] == sh.hypothesis("H_donor_sheet").central
    assert req["donor_setback_nm"]["value"] == sh.hypothesis("H_spacer").central
    assert req["background_geometry"]["barrier_depth_each_side_nm"] == sh.hypothesis("H_background_regions").params["barrier_depth_nm"]


def test_roundtrip_file_reproduces_fitted_mobility(calibrated, tmp_path):
    p = sm.write(calibrated, tmp_path / "c.json")
    back = sm.load(p)
    assert back.sha256 == calibrated.sha256 and back.raw == calibrated.raw
    out = sm.forward(back)
    target = back.q(MU)
    assert target == pytest.approx(35.0e6 * 1e-4, rel=1e-15)
    assert abs(out["mu_m2_per_Vs"] / target - 1) < RTOL_MU
    assert out["sample_model_sha256"] == back.sha256                     # the stage output carries the model hash
    assert back.body["calibration"]["relative_residual"] == pytest.approx(out["mu_m2_per_Vs"] / target - 1, abs=1e-15)
    assert back.body["calibration"]["parent_sha256"] == back.body["lineage"]["parent_sha256"]
    assert back.body["quantities"]["n_bg_GaAs_per_m3"]["status"] == "calibrated"


def test_reproduces_cal_csathy_711(calibrated):
    """cal-csathy-711 (provisional stage 1) fitted the same model through the old sheet/adapter path."""
    import tomllib
    sheet = tomllib.loads(bc.SHEET.read_text())
    ref = sheet.get("modelled", {}).get("H_background_calibrated", {}).get("value")
    born = ROOT / "runs/cal-csathy-711/born.json"
    if ref is None and born.exists(): ref = json.loads(born.read_text())["n_bg_well_cm3"]
    if ref is None: pytest.skip("cal-csathy-711 calibration no longer present in tracked files (migrated)")
    assert calibrated.q("n_bg_GaAs_per_m3") / 1e6 == pytest.approx(ref, rel=1e-12)


def test_shipped_models_load_chain_and_forward():
    files = {p.stem: sm.load(p) for p in sorted(SHIPPED.glob("*.json"))}
    assert set(files) == {"central-pending", "central-born-calibrated", "nbg-x0.5", "nbg-x1.25", "nbg-x2"}
    par, cal = files["central-pending"], files["central-born-calibrated"]
    assert par.background_state == "pending_calibration" and cal.background_state == "calibrated"
    assert cal.body["lineage"]["parent_sha256"] == par.sha256
    assert len({f.sha256 for f in files.values()}) == 5
    out = sm.forward(cal)
    assert abs(out["mu_m2_per_Vs"] / cal.q(MU) - 1) < RTOL_MU
    born = ROOT / "runs/cal-csathy-711/born.json"
    sens = {r["background_scale"]: r for r in json.loads(born.read_text())["sensitivity"]} if born.exists() else {}
    for f in (0.5, 1.25, 2.0):
        v = files[f"nbg-x{f:g}"]
        assert v.body["lineage"] == {"operation": "scale_background", "parent_sha256": cal.sha256, "params": {"factor": f, "parent_background_state": "calibrated"}}
        assert v.q("n_bg_GaAs_per_m3") == cal.q("n_bg_GaAs_per_m3") * f
        assert v.mechanisms == cal.mechanisms and v.body["bound_to_forward_code"] == cal.body["bound_to_forward_code"]
    for f in (0.5, 2.0):                        # cross-check with cal-csathy-711's sensitivity (adapter path, linearity shortcut)
        mu = sm.forward(files[f"nbg-x{f:g}"])["mu_m2_per_Vs"] * 1e4
        if f in sens: assert mu == pytest.approx(sens[f]["mu_cm2_per_Vs"], rel=1e-9)


def test_400nm_one_writer_no_second_reader(tmp_path):
    """gt-sheets-2 round 2: a matching 400 nm fit loaded as +0.0895% through the adapter (two 200 nm segments vs one slab).  Here the
    calibration and every stage evaluate the same frozen file through the same forward function: the difference is zero to rounding."""
    req = bc.central_request(400.0, {"hypothesis": "H_bg_regions_400nm", "inline": H_DEPTH400})
    cal = sm.calibrate(sm.build(bc.SHEET, req, name="d400"), fitted_to=MU, gate_attestation=GATE)
    back = sm.load(sm.write(cal, tmp_path / "d400.json"))
    assert back.q("barrier_depth_each_side_m") == pytest.approx(400e-9, rel=1e-15)
    assert abs(sm.forward(back)["mu_m2_per_Vs"] / back.q(MU) - 1) < RTOL_MU


# ------------------------------------------------------------------------------------------------ hashes and variants
def test_variants_have_different_hashes(pending, calibrated):
    again = sm.build(bc.SHEET, bc.central_request(), name="central")
    assert again.sha256 == pending.sha256 and again.raw == pending.raw          # deterministic
    hs = {pending.sha256, calibrated.sha256}
    for f in (0.5, 1.25, 2.0):
        v = sm.scale_background(calibrated, f)
        assert v.sha256 not in hs; hs.add(v.sha256)
        assert v.body["calibration"] is None and v.background_state == "modelled"
    req = bc.central_request(); req["donor_sheet_density_per_cm2"]["value"] = 3.0e11
    other = sm.build(bc.SHEET, req, name="central")
    assert other.sha256 not in hs
    assert sm.build(bc.SHEET, bc.central_request(), name="renamed").sha256 != pending.sha256


# ------------------------------------------------------------------------------------------------ the loader refuses
def test_refuses_non_frozen_files(tmp_path, pending):
    with pytest.raises(sm.FrozenModelError, match="not a frozen"):
        sm.load(bc.SHEET)                                                     # a sheet is not a frozen model
    plain = tmp_path / "plain.json"; plain.write_text(json.dumps(pending.body))
    with pytest.raises(sm.FrozenModelError, match="not a frozen"):
        sm.load(plain)                                                        # the body without the frozen header
    _refused(pending.raw + b" ", "not a frozen")                              # trailing byte
    _refused(pending.raw.replace(b'"version":1', b'"version":2', 1), "not a frozen")
    with pytest.raises(TypeError): sm.forward(pending.body)                   # stages take FrozenModel only
    with pytest.raises(sm.FrozenModelError, match="pending calibration"): sm.forward(pending)


def test_refuses_tampered_files(calibrated, tmp_path):
    raw = calibrated.raw
    i = raw.index(b'"n_bg_GaAs_per_m3"'); j = raw.index(b'"value": ', i) + len(b'"value": ')
    digit = raw[j:j + 1]
    tampered = raw[:j] + (b"8" if digit != b"8" else b"6") + raw[j + 1:]
    p = tmp_path / "t.json"; p.write_bytes(tampered)
    with pytest.raises(sm.FrozenModelError, match="hash mismatch"): sm.load(p)
    # mechanisms edited in place: hash mismatch
    _refused(raw.replace(b'"background",\n   "remote"', b'"remote"', 1) if b'"background",\n   "remote"' in raw else raw.replace(b'"remote"', b'"remoteX"', 1), "hash mismatch")
    # a correctly re-hashed but non-canonical body
    b = calibrated.body
    nc = json.dumps(b, indent=2).encode()
    _refused(sm._header(hashlib.sha256(nc).hexdigest()) + nc + sm._TRAILER, "canonical")
    # a correctly re-hashed body whose calibrated n_bg was moved to a different model (donor sheet x3): calibration block disagrees? no —
    # the binding is that the hash changes, so a stage stamping the hash sees a different model
    b["quantities"]["n_d_total_per_m2"]["value"] = 3.0e15
    assert sm._from_bytes(_bytes_with_hash(b), "t").sha256 != calibrated.sha256


def test_unit_keys_validated(calibrated):
    b = calibrated.body
    e = b["quantities"].pop("n_bg_GaAs_per_m3"); e["value"] /= 1e6
    b2 = json.loads(json.dumps(b)); b2["quantities"]["n_bg_GaAs_per_cm3"] = dict(e, unit="cm^-3")
    _refused(_bytes_with_hash(b2), "not registered")                         # a cm^-3 key does not exist
    b3 = calibrated.body; b3["quantities"]["n_bg_GaAs_per_m3"]["unit"] = "cm^-3"
    _refused(_bytes_with_hash(b3), "does not match its key")
    b4 = calibrated.body; b4["quantities"]["well_width_m"]["value"] = "49 nm"
    _refused(_bytes_with_hash(b4), "not a finite number")
    b5 = calibrated.body; b5["quantities"]["well_width_m"]["unit"] = "nm"
    _refused(_bytes_with_hash(b5), "does not match its key")
    b6 = calibrated.body; b6["quantities"]["n_bg_AlGaAs_per_m3"]["value"] *= 1.0000001
    _refused(_bytes_with_hash(b6), "must equal")
    b7 = calibrated.body; del b7["quantities"]["d_s_well_edge_to_donor_sheet_m"]
    _refused(_bytes_with_hash(b7), "required quantity")
    nan = calibrated.raw.decode().replace('"value": 4.9e-08', '"value": NaN', 1).encode()
    body = nan[len(sm._header(calibrated.sha256)):-len(sm._TRAILER)]
    _refused(sm._header(hashlib.sha256(body).hexdigest()) + body + sm._TRAILER, "non-finite")
    # every registered key carries the suffix of its SI unit; the longest suffix wins
    for k in sm.REGISTRY["quantities"]: assert sm._unit_of_key(k) is not None, k
    assert sm._unit_of_key("roughness_coupling_J_per_m") == "J m^-1"
    assert sm._unit_of_key("mu_B0_m2_per_Vs") == "m^2 V^-1 s^-1"
    # the forward model receives exactly the SI values under the keys (no unit assumption anywhere else)
    s, mat = sm._dd_inputs(calibrated.body)
    assert s.n_bg == calibrated.q("n_bg_GaAs_per_m3") and s.width == calibrated.q("well_width_m") and s.n_d == calibrated.q("n_d_total_per_m2")


def test_loader_and_stage_take_no_choices():
    assert list(inspect.signature(sm.load).parameters) == ["path"]
    assert list(inspect.signature(sm.forward).parameters) == ["fm"]
    assert list(inspect.signature(sm.dis_donors_inputs).parameters) == ["fm"]


def test_body_is_a_copy(calibrated):
    b = calibrated.body; b["quantities"]["n_bg_GaAs_per_m3"]["value"] = 1.0
    assert calibrated.q("n_bg_GaAs_per_m3") != 1.0


# ------------------------------------------------------------------------------------------------ calibration contract
@pytest.mark.parametrize("what", ["tau_q", "mu", "electrons.mobility_cm2_per_Vs", "mu_B0_m2_per_Vs ", "MU_B0_M2_PER_VS", "n_e_per_m2",
                                  "input:electrons.mobility_cm2_per_Vs", "trace.derived_checks", None, 3500.0, ["mu_B0_m2_per_Vs"]])
def test_calibration_refuses_anything_but_mu(pending, what):
    with pytest.raises(sm.CalibrationRefused, match="refused|only"):
        sm.calibrate(pending, fitted_to=what, gate_attestation=GATE)


def test_calibration_contract(pending, calibrated):
    with pytest.raises(sm.CalibrationRefused, match="pending"): sm.calibrate(calibrated, fitted_to=MU, gate_attestation=GATE)
    with pytest.raises(sm.CalibrationRefused, match="gate"): sm.calibrate(pending, fitted_to=MU, gate_attestation="  ")
    with pytest.raises(sm.CalibrationRefused, match="pending"):          # a variant (modelled background) cannot be re-calibrated
        sm.calibrate(sm.scale_background(calibrated, 2.0), fitted_to=MU, gate_attestation=GATE)


def test_roughness_fit_cannot_be_combined_with_a_model_without_roughness(rough_calibrated, calibrated):
    """gt-sheets-2 round 2: a fit with roughness loaded through the omitted-roughness adapter gave 48.64e6 instead of 33e6."""
    rc = rough_calibrated
    assert rc.mechanisms == ("remote", "background", "roughness") and calibrated.mechanisms == ("remote", "background")
    out = sm.forward(rc)
    assert set(out["per_mechanism"]) == {"remote", "background", "roughness"}
    assert abs(out["mu_m2_per_Vs"] / rc.q(MU) - 1) < RTOL_MU
    assert rc.q("n_bg_GaAs_per_m3") < calibrated.q("n_bg_GaAs_per_m3")           # roughness takes part of the rate
    # (1) the stage has no switch for mechanisms (test_loader_and_stage_take_no_choices); (2) editing the file breaks the hash;
    raw = rc.raw.replace(b'"value": "included"', b'"value": "omitted"', 1)
    _refused(raw, "hash mismatch")
    # (3) a re-hashed body with roughness removed is refused: the calibration block records the mechanisms of the fit
    b = rc.body
    b["model"]["mechanisms"] = ["remote", "background"]; b["model"]["mechanisms_excluded"] = ["roughness"]
    b["model"]["roughness"] = {"value": "omitted", "hypothesis": "H_rough_synthetic"}
    for k in sm.REGISTRY["roughness_keys"]: del b["quantities"][k]
    _refused(_bytes_with_hash(b), "calibration mechanisms differ")
    # (4) ... and with the calibration block rewritten too, it is a different model with a different hash (and the residual no longer holds)
    b["calibration"]["mechanisms_included"] = ["remote", "background"]; b["calibration"]["mechanisms_excluded"] = ["roughness"]
    edited = sm._from_bytes(_bytes_with_hash(b), "t")
    assert edited.sha256 != rc.sha256
    assert sm.forward(edited)["mu_m2_per_Vs"] / rc.q(MU) - 1 > 1e-3            # visible in its own forward run: not the fitted mobility
    # (5) the only API route to a no-roughness model is a new build, which has no background density until it is calibrated itself
    p = sm.build(bc.SHEET, bc.central_request(), name="central")
    assert p.background_state == "pending_calibration"


def test_stale_forward_code_refused(calibrated):
    b = calibrated.body
    fc = {"path": b["bound_to_forward_code"]["path"], "sha256": "0" * 64}
    b["bound_to_forward_code"] = fc; b["calibration"]["forward_code"] = fc
    with pytest.raises(sm.StaleForwardModel): sm.forward(sm._from_bytes(_bytes_with_hash(b), "t"))
    v = sm.scale_background(sm._from_bytes(_bytes_with_hash(b), "t"), 2.0)       # variants stay bound
    with pytest.raises(sm.StaleForwardModel): sm.forward(v)
    with pytest.raises(sm.StaleForwardModel): sm.dis_donors_inputs(v)


def test_dis_donors_inputs_for_stages(calibrated, pending):
    s, mat = sm.dis_donors_inputs(calibrated)
    assert s.n_bg == calibrated.q("n_bg_GaAs_per_m3") and s.bg_barriers == (calibrated.q("barrier_depth_each_side_m"), 2.0)
    assert mat["m_star"] == calibrated.q("m_star_over_m_e_dimensionless") * sm.dd.ME and mat["epsilon_r"] == calibrated.q("epsilon_r_dimensionless")
    with pytest.raises(sm.FrozenModelError, match="pending"): sm.dis_donors_inputs(pending)


# ------------------------------------------------------------------------------------------------ the builder refuses
def _bad(mutate, match):
    req = bc.central_request(); mutate(req)
    with pytest.raises(sm.RequestError, match=match):
        sm.build(bc.SHEET, req, name="bad")


def test_builder_refuses_incomplete_or_undeclared():
    _bad(lambda r: r.pop("roughness"), "missing")
    _bad(lambda r: r.pop("approximation"), "missing")
    _bad(lambda r: r.update(extra=1), "unknown")
    _bad(lambda r: r["donor_sheet_density_per_cm2"].update(value=1.0e11), "not a declared value")
    _bad(lambda r: r["donor_sheet_density_per_cm2"].update(value="central"), "not a finite number")
    _bad(lambda r: r["donor_setback_nm"].update(value=256.5950001), "not a declared value")
    _bad(lambda r: r["donor_sheet_density_per_cm2"].update(hypothesis="H_spacer"), "does not fill")
    _bad(lambda r: r["background"]["AlGaAs_over_GaAs"].update(hypothesis="H_background_calibrated", inline=None), "calibrated sheet entry|does not supply")
    _bad(lambda r: r["background"]["AlGaAs_over_GaAs"].update(hypothesis="H_envelope"), "shadow")
    _bad(lambda r: r["background"].update(mode="value", ), "mode")
    _bad(lambda r: r.update(mechanisms=["remote", "background", "roughness"]), "disagree")
    _bad(lambda r: r["background_geometry"].update(barrier_depth_each_side_nm=400.0), "declares barrier depth")
    _bad(lambda r: r["background_geometry"].update(barrier_depth_each_side_nm=-200.0), "> 0")
    _bad(lambda r: r["approximation"].pop("inline"), "not a hypothesis of the sheet")
    _bad(lambda r: r["approximation"].update(value="exact_partial_waves"), "not in")
    _bad(lambda r: r["approximation"]["inline"].update(basis=[]), "nonempty basis")
    _bad(lambda r: r["materials"].update(m_star="no_such_constant"), "not in")
    _bad(lambda r: r["envelope"].update(width_nm=49.0), "fields must be")
    with pytest.raises(sm.RequestError, match="name"):
        sm.build(bc.SHEET, bc.central_request(), name="")


def test_calibrated_sheet_entries_are_not_read(pending):
    """The csathy-711 sheet currently carries cal-csathy-711's calibrated entry (old path); the builder records it as not read."""
    import sheets
    prov = pending.body["provenance"]
    assert prov["sheet_calibrated_entries_not_read"] == sorted(sheets.load(bc.SHEET).calibrated)
    assert "H_background_calibrated" not in pending.body["hypotheses"]
