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
