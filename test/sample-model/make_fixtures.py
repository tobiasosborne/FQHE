"""Refusal fixtures shared by the Python and Julia readers (node sample-model, round 1 fixes).

Each fixture is a correctly hashed file (unless the point is the hash) that violates exactly one rule.  Both test suites assert that
their reader refuses every fixture with the same key phrase (`EXPECTED`), so the two readers are checked against the same files.
The fixtures are made from the tracked shipped models; the Python suite regenerates them and checks that the tracked copies are current.
    bin/light -- .venv/bin/python test/sample-model/make_fixtures.py      # (re)write test/sample-model/fixtures/
"""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/sample-model"))
import sample_model as sm          # noqa: E402
import sample_requests as rq       # noqa: E402

OUT = Path(__file__).resolve().parent / "fixtures"
RUNS = ROOT / "runs/sample-model"

# fixture -> key phrase both readers must put in the refusal
EXPECTED = {
    "donor_edit_rehash": "not its verified parent",          # round 1 major 1: active donor inputs changed, parent and fit kept
    "coherent_forgery": "not reproduced",                     # parent re-built at N_d = 3e11, old fit copied: only the physics check sees it
    "fitted_to_n_e": "is not allowed",                        # round 1 major 2: calibration claims a fit to n_e
    "negative_background": "outside the domain",              # round 1 major 2: negative GaAs background density
    "noncanonical": "canonical",                              # round 1 minor: re-hashed non-canonical body
    "n_e_below_domain": "outside the domain",                 # domain boundary
    "m_star_band_gap": "outside the domain",                  # 1.519 (a band gap in eV) as m*/m_e
    "g_star_positive": "outside the domain",                  # sign convention of the dictionary
    "variant_wrong_factor": "not its verified parent",        # scale variant whose n_bg is not parent x factor
    "embedded_parent_altered": "does not hash",               # embedded parent edited
    "no_parent_body": "exact body",                           # calibrated model without its parent
    "stale_forward_code": "forward code",                     # fitted with another dis_donors.py
    "old_version": "not a frozen",                            # version-1 header
    "unregistered_key": "not registered",                     # n_bg in a cm^-3 key
    "well_structure_stated_with_hypothesis": "rests on",      # 'single_well' must rest on the stated description
    "calibrated_claims_build": "differs from lineage",        # calibrated model with no lineage
}


def _hashed(body: dict) -> bytes:
    """A correctly hashed CANONICAL file for an arbitrary body, bypassing the reader (simulates a hand-made file)."""
    return sm._file_bytes(sm._canonical(body))


def fixtures() -> dict:
    cal = sm.load(RUNS / "csathy-711/central-born-calibrated.json")
    pend = sm.load(RUNS / "csathy-711/central-pending.json")
    chung = sm.load(RUNS / "chung-2021-n1.0/central-declared-bg.json")
    nak = sm.load(RUNS / "nakamura-2020/central-declared-bg.json")
    f = {}

    b = cal.body
    b["quantities"]["n_d_total_per_m2"]["value"] = 3.0e15
    b["quantities"]["d_s_well_edge_to_donor_sheet_m"]["value"] = 2.17395e-07
    f["donor_edit_rehash"] = _hashed(b)

    req = rq.csathy711(); req["donor_sheet_density"]["value"] = 3.0e11
    forged_parent = sm.build(rq.SHEETS["csathy-711"], req, name="central")
    f["coherent_forgery"] = _hashed(sm._calibrated_body(forged_parent, sm._fit_of(cal.body)))

    b = cal.body; b["calibration"]["fitted_to"] = "n_e_per_m2"; b["lineage"]["params"]["fitted_to"] = "n_e_per_m2"
    f["fitted_to_n_e"] = _hashed(b)

    b = chung.body
    b["quantities"]["n_bg_GaAs_per_m3"]["value"] = -1.25e19
    b["quantities"]["n_bg_AlGaAs_per_m3"]["value"] = -1.25e19 * b["quantities"]["bg_AlGaAs_over_GaAs_dimensionless"]["value"]
    f["negative_background"] = _hashed(b)

    nc = json.dumps(cal.body, sort_keys=True, indent=2, ensure_ascii=False).encode()
    f["noncanonical"] = sm._header(hashlib.sha256(nc).hexdigest()) + nc + sm._TRAILER

    b = pend.body; b["quantities"]["n_e_per_m2"]["value"] = 9.99e13
    f["n_e_below_domain"] = _hashed(b)
    b = pend.body; b["quantities"]["m_star_over_m_e_dimensionless"]["value"] = 1.519
    f["m_star_band_gap"] = _hashed(b)
    b = pend.body; b["quantities"]["g_star_dimensionless"]["value"] = 0.44
    f["g_star_positive"] = _hashed(b)

    var = sm.scale_background(chung, 2.0)
    b = var.body
    g = b["quantities"]["n_bg_GaAs_per_m3"]["value"] * 1.0000001
    b["quantities"]["n_bg_GaAs_per_m3"]["value"] = g
    b["quantities"]["n_bg_AlGaAs_per_m3"]["value"] = g * b["quantities"]["bg_AlGaAs_over_GaAs_dimensionless"]["value"]
    f["variant_wrong_factor"] = _hashed(b)

    b = var.body; b["lineage"]["parent_body"] = b["lineage"]["parent_body"].replace('"value": 1.25e+19', '"value": 1.5e+19', 1)
    assert b["lineage"]["parent_body"] != var.body["lineage"]["parent_body"]
    f["embedded_parent_altered"] = _hashed(b)

    b = cal.body; b["lineage"]["parent_body"] = None
    f["no_parent_body"] = _hashed(b)

    b = cal.body
    fc = {"path": b["bound_to_forward_code"]["path"], "sha256": "0" * 64}
    b["bound_to_forward_code"] = fc; b["calibration"]["forward_code"] = fc
    f["stale_forward_code"] = _hashed(b)

    f["old_version"] = pend.raw.replace(b'"version":2,', b'"version":1,', 1)

    b = pend.body; b["quantities"]["n_e_per_cm2"] = b["quantities"].pop("n_e_per_m2")
    f["unregistered_key"] = _hashed(b)

    b = nak.body; b["model"]["well_structure"]["value"] = "single_well"
    f["well_structure_stated_with_hypothesis"] = _hashed(b)

    b = cal.body; b["lineage"] = {"operation": "build", "parent_sha256": None, "params": {}, "parent_body": None}
    f["calibrated_claims_build"] = _hashed(b)
    assert set(f) == set(EXPECTED)
    return f


def main():
    OUT.mkdir(exist_ok=True)
    for name, raw in fixtures().items():
        (OUT / f"{name}.json").write_bytes(raw)
    (OUT / "expected.json").write_text(json.dumps(EXPECTED, indent=1, sort_keys=True) + "\n")
    print(f"wrote {len(EXPECTED)} fixtures to {OUT}")


if __name__ == "__main__":
    main()
