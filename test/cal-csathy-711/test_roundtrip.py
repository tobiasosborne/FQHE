"""Check the real provisional calibration using repository inputs only."""

import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/cal-csathy-711"))
import calibrate as cal


def test_csathy_born_calibration_roundtrip():
    source = cal.sheets.load(cal.SAMPLE)
    entry, excluded = cal.fit_entry(source, cal.load_model(source, cal.CENTRAL))

    sheet = cal.sheets.load(cal.SAMPLE)
    calibrated = sheet.calibrated[cal.ENTRY]
    assert calibrated.calibrated_on == entry["calibrated_on"]
    assert calibrated.fills == tuple(entry["fills"])
    assert calibrated.supplies == tuple(entry["supplies"])
    assert calibrated.reasoning == entry["reasoning"]
    assert calibrated.error == entry["error"]
    assert calibrated.statement.startswith("CALIBRATED (PROVISIONAL)")
    assert all(hyp.check["against"] != f"input:{cal.MOBILITY}"
               for hyp in sheet.hypotheses.values())
    assert any(field == f"modelled.{cal.ENTRY}" and kind == "calibrated"
               for field, kind, _, _ in sheet.provenance())

    model = cal.disorder.load_sheet(sheet, cal.CENTRAL)
    assert not model.sheet.has_roughness
    assert excluded == ["roughness (no explicit [roughness] table)"]
    forward, relative_error = cal.verify_roundtrip(sheet, model, entry)
    assert math.isclose(forward["mu_total"], sheet.input(cal.MOBILITY), rel_tol=cal.MU_RTOL)
    assert relative_error <= cal.MU_RTOL


def _expect_roundtrip_refusal(sheet, choices, entry):
    import pytest
    model = cal.disorder.load_sheet(sheet, choices)
    with pytest.raises(ValueError):
        cal.verify_roundtrip(sheet, model, entry)


def test_roundtrip_refuses_other_donor_or_setback_choices():
    """Review minor (cal-csathy-711 r1): the adapter still loads the calibrated entry under other declared choices;
    the round trip must catch the resulting mobility mismatch (4.8-24% off)."""
    sheet = cal.sheets.load(cal.SAMPLE)
    entry, _ = cal.fit_entry(sheet, cal.load_model(sheet, cal.CENTRAL))
    _expect_roundtrip_refusal(sheet, {cal.DONOR: 3.0e11, cal.SPACER: "central"}, entry)
    _expect_roundtrip_refusal(sheet, {cal.DONOR: "central", cal.SPACER: 217.395}, entry)


def test_roundtrip_refuses_wrong_density_unit():
    import copy, tomllib
    raw = tomllib.load(open(cal.SAMPLE, "rb"))
    source = cal.sheets.load(cal.SAMPLE)
    entry, _ = cal.fit_entry(source, cal.load_model(source, cal.CENTRAL))
    bad = copy.deepcopy(raw); bad["modelled"][cal.ENTRY]["unit"] = "m^-3"
    try:
        sheet = cal.sheets.Sheet("unit-mutant", bad)
    except Exception:
        return                                   # the reader already refuses it: fine
    import pytest
    with pytest.raises(ValueError, match="unit"):
        model = cal.disorder.load_sheet(sheet, cal.CENTRAL)
        cal.verify_roundtrip(sheet, model, entry)
