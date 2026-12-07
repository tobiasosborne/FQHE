"""Exercise the proposed Chung calibration with the repository sheet and fragment."""

from copy import deepcopy
from pathlib import Path
import sys
import tomllib
from unittest.mock import patch

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/cal-chung-2021"))
import calibrate_chung as cal


@pytest.fixture(scope="module")
def proposal():
    source = cal.sheets.load(cal.SAMPLE)
    fragment = tomllib.loads(cal.FRAGMENT.read_text())
    raw = tomllib.loads(cal.SAMPLE.read_text())
    return source, cal.apply_fragment(raw, fragment), cal.fit_entry(source)


def load_in_memory(raw):
    # sheets.load has a file-only interface. Provide the parsed merger at its
    # TOML boundary and run the actual load and schema validation with it.
    with patch.object(cal.sheets.tomllib, "load", return_value=raw):
        return cal.sheets.load(cal.SAMPLE)


def test_chung_born_calibration_roundtrip(proposal):
    source, raw, entry = proposal
    sheet = load_in_memory(raw)
    calibrated = sheet.calibrated[cal.ENTRY]
    assert sheet.inputs == source.inputs
    assert all(name in source.hypotheses and name not in sheet.hypotheses for name in cal.BG_SCANS)
    assert all(hyp.check["against"] != f"input:{cal.MOBILITY}" for hyp in sheet.hypotheses.values())
    for name in (cal.DONOR, cal.SETBACK, "H_roughness_omitted"):
        assert sheet.hypothesis(name).check["against"] == "none stated"
    assert calibrated.calibrated_on == entry["calibrated_on"]
    assert calibrated.fills == tuple(entry["fills"])
    assert calibrated.supplies == tuple(entry["supplies"])
    assert calibrated.reasoning == entry["reasoning"]
    assert calibrated.error == entry["error"]
    assert calibrated.statement.startswith("CALIBRATED (PROVISIONAL)")
    assert calibrated.check == entry["check"]
    assert any(field == f"modelled.{cal.ENTRY}" and kind == "calibrated"
               for field, kind, _, _ in sheet.provenance())

    model = cal.disorder.load_sheet(sheet, cal.CENTRAL)
    assert not model.sheet.has_roughness
    forward, relative_error = cal.verify_roundtrip(sheet, model, entry, cal.fit_parameters(source))
    assert forward["mu_total"] == pytest.approx(sheet.input(cal.MOBILITY), rel=cal.MU_RTOL)
    assert relative_error <= cal.MU_RTOL


def test_roundtrip_refuses_other_donor_density(proposal):
    source, raw, entry = proposal
    sheet = load_in_memory(raw)
    model = cal.disorder.load_sheet(sheet, cal.CENTRAL | {cal.DONOR: 3.0e11})
    with pytest.raises(ValueError, match="donor density differs"):
        cal.verify_roundtrip(sheet, model, entry, cal.fit_parameters(source))


def test_roundtrip_refuses_other_setback(proposal):
    source, raw, _ = proposal
    alternative = source.calculated("barrier_thickness_sum_nm").value
    with pytest.raises(cal.disorder.ChoiceError, match=cal.SETBACK):
        cal.disorder.load_sheet(load_in_memory(raw), cal.CENTRAL | {cal.SETBACK: alternative})


def test_roundtrip_refuses_wrong_density_unit(proposal):
    source, raw, entry = proposal
    bad = deepcopy(raw)
    bad["modelled"][cal.ENTRY]["unit"] = "m^-3"
    with pytest.raises(ValueError, match="unit"):
        sheet = load_in_memory(bad)
        model = cal.disorder.load_sheet(sheet, cal.CENTRAL)
        cal.verify_roundtrip(sheet, model, entry, cal.fit_parameters(source))
