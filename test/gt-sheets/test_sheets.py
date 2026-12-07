"""Tests of node gt-sheets: schema, reader, the four sheets.

Run:  bin/light -- .venv/bin/python -I test/gt-sheets/test_sheets.py        (or pytest)
"""
import copy, csv, math, subprocess, sys, tomllib, shutil
import itertools
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/gt-sheets"))
import sheets
from sheets import NotStated, SheetError

SAMPLES = ["csathy-711", "chung-2021-n1.0", "pan-2003-n1.0", "nakamura-2020"]
PATH = lambda s: ROOT / f"data/samples/{s}/sheet.toml"
RAW = lambda s: tomllib.load(open(PATH(s), "rb"))
LOAD = {s: sheets.load(PATH(s)) for s in SAMPLES}
# The pre-calibration Csathy sheet (commit 9853163, before cb224d5 calibrated it): a tracked fixture for the tests of the WRITER/READER/ADAPTER MACHINERY, which
# need a sheet with scan background hypotheses and a mobility check.  The live sheet is tested separately (calibration-state tests).
CS_PRE = ROOT / "test/gt-sheets/fixtures/csathy-711-precalibration.toml"
RAW_PRE = lambda: tomllib.load(open(CS_PRE, "rb"))


def must_fail(raw, exc=SheetError, what=""):
    try: sheets.Sheet("synthetic", raw)
    except exc: return
    raise AssertionError(f"synthetic sheet was accepted but must be refused: {what}")


# ------------------------------------------------------------------ the four sheets parse
def test_all_four_sheets_parse():
    for s, sh in LOAD.items():
        assert sh.identity["name"] == s
        assert sh.inputs, s
        assert sh.hypotheses, s


# ------------------------------------------------------------------ inputs contain no calculated / trace / modelled fields
def test_inputs_are_registered_keys_only():
    reg = sheets.REGISTRY["inputs"]
    for s in SAMPLES:
        raw = RAW(s)
        for sec, keys in raw["inputs"].items():
            assert sec in reg, (s, sec)
            for k in keys:
                assert k in reg[sec], (s, sec, k)
        # core keys are all listed (value or "not stated")
        for sec, keys in reg.items():
            for k, spec in keys.items():
                if spec["core"]: assert k in raw["inputs"].get(sec, {}), (s, sec, k)


def test_no_calculated_or_trace_names_in_inputs():
    banned = ("sum", "centre_from", "center_from", "B_range", "range", "Rxy_sign", "sign", "low_field", "matched", "thermal_cycles", "validation", "derived", "plateau")
    for s in SAMPLES:
        raw = RAW(s)
        for sec, keys in raw["inputs"].items():
            for k in keys:
                assert not any(b in k for b in banned), (s, k)
    for sec, keys in sheets.REGISTRY["inputs"].items():
        for k in keys: assert not any(b in k for b in banned), k


def test_calculated_values_are_not_inputs():
    """A calculated number never appears as an input value or as a layer thickness (sums are not stated thicknesses)."""
    for s, sh in LOAD.items():
        stated = [r.value for r in sh.inputs.values() if isinstance(r.value, (int, float))]
        stated += [l["thickness_nm"] for l in (sh.layers if "structure.layers" not in sh.not_stated else []) if "thickness_nm" in l]
        for n, c in sh.calculated_values.items():
            if n == "screening_well_setback_centre_to_centre_nm":
                continue   # the same-named STATED value (48 nm) is a different number (48.5 calculated)
            assert all(abs(c.value - v) > 1e-9 for v in stated), (s, n)


def test_layers_hold_single_layer_thicknesses():
    ch = LOAD["chung-2021-n1.0"].layers
    th = sorted(l["thickness_nm"] for l in ch if "thickness_nm" in l)
    assert 256.0 not in th and 259.395 not in th and 284.395 not in th
    assert [l["thickness_nm"] for l in ch if l["name"] in ("s1_top", "s2_top")] == [136.0, 120.0]
    nk = LOAD["nakamura-2020"].layers
    nm = [l["name"] for l in nk]
    assert [l["thickness_nm"] for l in nk if l["name"] == "AlGaAs_65_cap_side"] == [65.0]
    assert sum(1 for l in nk if l.get("thickness_nm") == 65.0) == 1                      # 65 nm only on the cap side
    assert sum(1 for l in nk if l.get("thickness_nm") == 45.0) == 2                      # 45 nm on both sides (Si plane to AlAs)
    assert not any(l.get("thickness_nm") == 87.0 for l in nk)                            # the 87 nm setback is not a layer
    # order: cap, 65, delta, 45, AlAs ... delta, substrate; the delta planes carry no thickness
    assert nm[:4] == ["cap", "AlGaAs_65_cap_side", "delta_top", "AlGaAs_45_top"]
    assert nm[-2:] == ["delta_bottom", "substrate"]
    assert all("thickness_nm" not in l for l in nk if l["role"] == "delta_doping")
    assert not any(l["name"].endswith("65_bottom") for l in nk)                          # no lower 65 nm layer is invented


def test_calculated_values_recomputed_independently():
    c = LOAD["chung-2021-n1.0"]
    assert math.isclose(c.calculated("barrier_thickness_sum_nm").value, 136 + 120)
    assert math.isclose(c.calculated("donor_layer_centre_from_well_edge_nm").value, 136 + 120 + 1.98 + 2.83 / 2, rel_tol=1e-12)
    assert math.isclose(c.calculated("well_centre_to_donor_layer_centre_nm").value, 136 + 120 + 1.98 + 2.83 / 2 + 25.0, rel_tol=1e-12)
    n = LOAD["nakamura-2020"]
    assert n.calculated("delta_plane_to_primary_well_edge_nm").value == 45 + 2 + 13 + 2 + 25
    assert n.calculated("delta_plane_to_primary_well_centre_nm").value == 45 + 2 + 13 + 2 + 25 + 15
    assert n.calculated("screening_well_setback_centre_to_centre_nm").value == 15 + 25 + 2 + 6.5
    assert n.calculated("delta_plane_bottom_to_primary_well_edge_nm").value == 45 + 2 + 13 + 2 + 25 == n.calculated("delta_plane_to_primary_well_edge_nm").value   # equal setbacks
    assert n.input("structure.screening_well_setback_centre_to_centre_nm") == 48.0       # stated; calculated 48.5 differs and is not merged
    assert not LOAD["csathy-711"].calculated_values and not LOAD["pan-2003-n1.0"].calculated_values


# ------------------------------------------------------------------ every modelled value: hypothesis name + check
def test_every_modelled_value_has_name_and_check():
    for s, sh in LOAD.items():
        raw = RAW(s)["modelled"]
        assert set(raw) == set(sh.hypotheses)
        for name, h in raw.items():
            assert name.startswith("H_"), (s, name)
            ck = h["check"]
            for k in ("method", "against", "status", "result"):
                if k == "result" and h.get("kind") == "calibrated" and ck["status"] == "pending": continue    # a provisional calibrated entry's check has not been run
                assert isinstance(ck[k], str) and ck[k], (s, name, k)
            assert "PENDING-RUN" not in ck["result"], (s, name)
            assert ck["status"].split()[0].rstrip(":") in ("pending", "pass", "fail", "not"), (s, name)
            assert h["basis"] and all(b.split()[0].split(":")[0].rstrip(",") in RAW(s)["sources"] for b in h["basis"]), (s, name)
            assert h["reasoning"] and h["error"] and h["statement"]
            assert isinstance(h["independent_of_stated_mobility"], bool)
            assert ("value" in h) != ("scan" in h)


def test_hypotheses_fill_only_unstated_inputs():
    for s, sh in LOAD.items():
        for h in sh.hypotheses.values():
            for p in h.fills: assert p in sh.not_stated, (s, h.name, p)
            for p in h.interprets: assert p in sh.inputs, (s, h.name, p)
        # every input the dis-donors model needs and the sheet does not state is covered by a hypothesis or declared uncovered
        for need in ("structure.donor_sheet_density_per_cm2", "structure.background_impurity_density_per_cm3"):
            assert need in sh.not_stated and sh.hypotheses_for(need), (s, need)


def test_mobility_checks_only_where_mobility_is_stated():
    for s, sh in LOAD.items():
        stated = "electrons.mobility_cm2_per_Vs" in sh.inputs
        for h in sh.hypotheses.values():
            if h.check["against"].startswith("input:"):
                assert stated, (s, h.name)
                assert h.check["against"] == "input:electrons.mobility_cm2_per_Vs"
            if not stated and h.name in ("H_donor_sheet", "H_background_GaAs"):
                assert h.check["status"].startswith("not possible"), (s, h.name)
    # csathy-711 is calibrated on mu(B=0) (cb224d5): the live sheet has no scan background entry and nothing is checked against mu
    cs = LOAD["csathy-711"]
    assert "H_background_GaAs" not in cs.hypotheses and "H_background_AlGaAs" not in cs.hypotheses
    assert cs.hypothesis("H_background_calibrated").independent_of_stated_mobility is False
    # checks run against a mobility informed by the same family are labelled non-independent (pre-calibration sheet = fixture)
    assert sheets.Sheet("pre-calibration", RAW_PRE()).hypothesis("H_background_GaAs").independent_of_stated_mobility is False
    assert LOAD["chung-2021-n1.0"].hypothesis("H_background_GaAs").independent_of_stated_mobility is False
    assert LOAD["pan-2003-n1.0"].hypothesis("H_background_GaAs").independent_of_stated_mobility is True


# ------------------------------------------------------------------ a modelled value is never returned as an input
def test_modelled_never_returned_as_input():
    for s, sh in LOAD.items():
        for need in ("structure.donor_sheet_density_per_cm2", "structure.background_impurity_density_per_cm3"):
            try: sh.input(need)
            except NotStated: pass
            else: raise AssertionError((s, need))
            assert sh.get_si(need) is None and sh.get_si(need, default=-1) == -1
        for h in sh.hypotheses:
            try: sh.input(f"modelled.{h}")
            except SheetError: pass
            else: raise AssertionError("modelled name accepted as an input path")
            assert sh.hypothesis(h).is_modelled and sh.hypothesis(h).kind == "modelled"
        assert all(r.kind == "input" for r in sh.inputs.values())
    nk = LOAD["nakamura-2020"]
    try: nk.input("electrons.n_per_cm2")
    except NotStated: pass
    else: raise AssertionError("modelled density returned as an input")
    assert nk.hypothesis("H_density").value == 0.7e11
    prov = {r[0]: r[1] for r in nk.provenance()}
    assert prov["electrons.n_per_cm2"] == "not stated" and prov["modelled.H_density"] == "modelled"


def test_stated_values_and_si():
    c = LOAD["csathy-711"]
    assert c.input("electrons.n_per_cm2") == 1.01e11 and math.isclose(c.input_si("electrons.n_per_cm2"), 1.01e15)
    assert c.input("structure.well_width_nm") == 49.0 and math.isclose(c.input_si("structure.well_width_nm"), 49e-9)
    assert math.isclose(c.input_si("measurement.temperature_mK"), 7.6e-3)
    assert math.isclose(LOAD["chung-2021-n1.0"].input_si("electrons.mobility_cm2_per_Vs"), 36e6 * 1e-4)
    # Chung's 4 x 4 mm and 640 C are TYPICAL values of the paper (Methods), not stated for this device: not inputs
    assert LOAD["chung-2021-n1.0"].get_si("measurement.piece_size_mm") is None and LOAD["chung-2021-n1.0"].get_si("structure.growth_substrate_temperature_C") is None
    assert LOAD["pan-2003-n1.0"].input_si("measurement.piece_size_mm") == [5e-3, 5e-3]
    assert "electrons.n_per_cm2" in LOAD["pan-2003-n1.0"].inputs
    assert "measurement.temperature_mK" in LOAD["nakamura-2020"].not_stated      # bulk-sweep temperature not stated
    assert "structure.bulk_parallel_conduction_statement" in LOAD["nakamura-2020"].inputs


def test_provenance_of_every_input():
    """Provenance assertions on TRACKED metadata only.  Whether the local literature files exist is NOT tested here (refs/ is untracked, and the tracked
    refs/README.md creates the directory in every export): that is `src/gt-sheets/check_local_refs.py`, an opt-in script."""
    import re
    index_folders = set(re.findall(r"refs/([A-Za-z0-9._-]+)", (ROOT / "refs/README.md").read_text()))   # whole folder names, not substrings
    for s, sh in LOAD.items():
        raw = RAW(s)
        codes = set(raw["sources"])
        for code, src in raw["sources"].items():
            assert isinstance(src.get("cite"), str) and src["cite"].strip() and isinstance(src.get("local"), str) and src["local"].strip(), (s, code)
            loc = src["local"].split(" (")[0].strip()
            if loc.startswith("refs/"):
                assert loc.split("/")[1] in index_folders, (s, code, loc, "the literature folder is not in the tracked index refs/README.md")
            else:
                assert (ROOT / loc).is_file(), (s, code, loc)               # a tracked data path (e.g. data/materials/gaas.toml) must exist in every export
        for rec in sh.inputs.values():
            assert rec.source and rec.source.split()[0].split(":")[0].rstrip(",") in codes, (s, rec.path)
            assert "H_" not in rec.source, (s, rec.path)
        if "structure.layers" not in sh.not_stated:
            for l in sh.layers: assert l["source"].split()[0] in codes, (s, l["name"])
        # every provenance row is accounted for in one of the five kinds
        kinds = {r[1] for r in sh.provenance()}
        assert kinds <= {"input", "not stated", "calculated", "modelled", "calibrated", "trace"}


# ------------------------------------------------------------------ trace metadata matches the CSV files
def test_trace_metadata_matches_csv():
    for s, sh in LOAD.items():
        n_checked = 0
        for name, t in sh.trace.items():
            if "n_points" not in t: continue
            rows = [l.strip().split(",") for l in open(ROOT / f"data/samples/{s}/{t['file']}") if not l.startswith("#")]
            hdr, body = rows[0], rows[1:]
            B = [float(r[hdr.index("B_T")]) for r in body]
            assert len(B) == t["n_points"], (s, name, len(B))
            assert math.isclose(min(B), t["B_min_T"], rel_tol=0, abs_tol=1e-9), (s, name, min(B))
            assert math.isclose(max(B), t["B_max_T"], rel_tol=0, abs_tol=1e-9), (s, name, max(B))
            n_checked += 1
        assert n_checked >= 1, s
        # every CSV in the sample folder is described by a trace section
        listed = {t["file"] for t in sh.trace.values() if "n_points" in t}
        on_disk = {p.name for p in (ROOT / f"data/samples/{s}").glob("*.csv")}
        assert listed == on_disk, (s, listed ^ on_disk)
    assert LOAD["nakamura-2020"].trace["rxx_T"]["temperatures_mK"] == [334, 475, 543, 655, 705, 757]


# ------------------------------------------------------------------ the schema refuses violations
def test_schema_refuses_violations():
    base = RAW("chung-2021-n1.0")
    def mut(f):
        r = copy.deepcopy(base); f(r); return r
    must_fail(mut(lambda r: r["inputs"]["structure"].update(barrier_thickness_sum_nm={"value": 256.0, "source": "C21-SI Fig. S3"})), what="calculated value in inputs")
    must_fail(mut(lambda r: r["inputs"]["measurement"].update(B_range_T={"value": [0, 12.6], "source": "C21 Fig. 3"})), what="trace metadata in inputs")
    must_fail(mut(lambda r: r["inputs"]["structure"].update(donor_sheet_density_per_cm2={"value": 1e11, "source": "C22 Fig. 2"})) if False else mut(lambda r: r["inputs"]["structure"].update(donor_sheet_density_per_cm2={"value": 1e11, "source": "H_donor_sheet"})), what="modelled source in inputs")
    must_fail(mut(lambda r: r["inputs"]["structure"].update(donor_sheet_density_per_cm2={"value": 1e11, "source": "NOSUCH Table 1"})), what="unknown source code")
    must_fail(mut(lambda r: r["inputs"]["electrons"].update(quantum_lifetime_ps="n/a")), what="free-form unknown instead of 'not stated'")
    must_fail(mut(lambda r: r["inputs"]["electrons"].update(quantum_lifetime_ps="Not stated")), what="wrong spelling of the unknown token")
    must_fail(mut(lambda r: r["inputs"]["electrons"].pop("quantum_lifetime_ps")), what="core key absent")
    must_fail(mut(lambda r: r["inputs"]["electrons"].update(n_per_cm2={"value": "1e11", "source": "C21 Fig. 3"})), what="number as text")
    must_fail(mut(lambda r: r["inputs"]["electrons"].update(n_per_cm2={"value": 1e11})), what="no source")
    # a hypothesis may not shadow a stated input
    must_fail(mut(lambda r: r["modelled"]["H_donor_sheet"].update(fills=["electrons.n_per_cm2"])), what="hypothesis fills a stated input")
    must_fail(mut(lambda r: r["modelled"]["H_donor_sheet"].pop("check")), what="hypothesis without a check")
    must_fail(mut(lambda r: r["modelled"]["H_donor_sheet"].update(basis=[])), what="hypothesis without basis")
    must_fail(mut(lambda r: r["modelled"]["H_donor_sheet"].update(basis=["Smith 2020 eq. 3"])), what="basis without a source code")
    must_fail(mut(lambda r: r["modelled"].update(donor={"fills": [], "statement": "x"})), what="hypothesis not named H_*")
    must_fail(mut(lambda r: (r["modelled"]["H_donor_sheet"].update(value=1e11))), what="value and scan together")
    must_fail(mut(lambda r: r["modelled"]["H_donor_sheet"]["check"].update(status="maybe")), what="bad check status")
    # calculated values are re-evaluated
    must_fail(mut(lambda r: r["calculated"]["barrier_thickness_sum_nm"].update(value=257.0)), what="stored calculated value differs from its expression")
    must_fail(mut(lambda r: r["calculated"]["barrier_thickness_sum_nm"].update(uses=["layer:s1_top"])), what="expression uses an unlisted layer")
    # layers
    def two_wells(r): r["inputs"]["structure"]["layers"][0]["role"] = "well"
    must_fail(mut(two_wells), what="two primary wells")
    def width(r): r["inputs"]["structure"]["well_width_nm"]["value"] = 51.0
    must_fail(mut(width), what="well width differs from the layer")
    def nothick(r): del r["inputs"]["structure"]["layers"][0]["thickness_nm"]
    must_fail(mut(nothick), what="layer without a thickness")
    def dup(r): r["inputs"]["structure"]["layers"][1]["name"] = "cap"
    must_fail(mut(dup), what="duplicate layer name")
    must_fail(mut(lambda r: r.update(extra_table={"x": 1})), what="unknown top-level table")
    must_fail(mut(lambda r: r["schema"].update(version=2)), what="wrong version")
    # the unmodified base passes
    sheets.Sheet("synthetic", base)


# ------------------------------------------------------------------ Python / Julia readers agree
def test_julia_reader_agrees_with_python():
    julia = shutil.which("julia")
    if julia is None:
        print("julia not found: cross-check skipped"); return
    code = ('include("src/gt-sheets/Sheets.jl"); using .Sheets; for s in ARGS println("== ", s); println(Sheets.dump(Sheets.load("data/samples/$s/sheet.toml"))); end')
    out = subprocess.run([julia, "--project=.", "-e", code, *SAMPLES], capture_output=True, text=True, cwd=ROOT, timeout=300)
    assert out.returncode == 0, out.stderr[-2000:]
    got, cur = {}, None
    for line in out.stdout.splitlines():
        if line.startswith("== "): cur = line[3:]; got[cur] = []
        elif cur: got[cur].append(line)
    for s in SAMPLES:
        assert "\n".join(got[s]) == LOAD[s].dump(), (s, [(a, b) for a, b in zip(got[s], LOAD[s].dump().splitlines()) if a != b][:3])


# ------------------------------------------------------------------ round-1 fixes: inputs stay inside the source
def test_pan_subband_occupancy_is_context_not_input():
    p = LOAD["pan-2003-n1.0"]
    assert "subband" not in p.input("structure.description").lower() and "occupied" not in p.input("structure.description").lower()
    assert "only one electrical subband" in p.context["subbands_published_calculation"]
    assert p.input_record("measurement.excitation_frequency_Hz").source.startswith("P03 p. 1, right column")
    assert "p. 1, right column" in p.input_record("measurement.temperature_mK").source


def test_nakamura_si_planes_have_no_invented_host_layer():
    n = LOAD["nakamura-2020"]; L = n.layers; names = [l["name"] for l in L]
    for nm in ("delta_top", "delta_bottom"):
        l = L[names.index(nm)]
        assert l["role"] == "delta_doping" and l["material"].startswith("Si plane") and "GaAs:Si" not in l["material"] and "thickness_nm" not in l, l
    # each plane adjoins AlGaAs (or the substrate) and no GaAs doping layer exists in the stack except the three wells
    assert L[names.index("delta_top") - 1]["material"] == "AlGaAs" and L[names.index("delta_top") + 1]["material"] == "AlGaAs"
    assert L[names.index("delta_bottom") - 1]["material"] == "AlGaAs" and L[names.index("delta_bottom") + 1]["role"] == "substrate"
    assert sorted(l["name"] for l in L if l["material"] == "GaAs") == ["cap", "primary_well", "screen_bottom", "screen_top", "substrate"]
    h = n.hypothesis("H_screening_wells_empty")
    assert "MODEL CHOICE" in h.statement and "parallel" in h.reasoning and "screen the primary well without any parallel path between the contacts" in h.reasoning
    assert "CANNOT establish" in h.error and "opposite sign" not in h.error
    assert "WITHOUT forming a parallel conduction path" in n.context["bulk_transport_caveat"]


def test_chung_typical_values_are_context_only_and_superlattice_has_no_aggregate_thickness():
    c = LOAD["chung-2021-n1.0"]
    assert {"measurement.piece_size_mm", "structure.growth_substrate_temperature_C"} <= set(c.not_stated)
    assert "typical size of 4 mm x 4 mm" in c.context["typical_sample_size"] and "typically T ~ 640 C" in c.context["typical_growth_temperature"]
    assert c.input("measurement.piece_shape") == "square" and "collectively" in c.input_record("measurement.piece_shape").note
    for h in c.hypotheses.values():
        assert "measurement.piece_size_mm" not in h.fills and "structure.growth_substrate_temperature_C" not in h.fills
    sl = [l for l in c.layers if l["role"] == "superlattice"][0]
    assert "thickness_nm" not in sl and sl["printed_total_nm"] == 1100.0 and "WHOLE superlattice" in sl["note"]
    assert 1100.0 not in [l.get("thickness_nm") for l in c.layers]


def test_modelled_entries_describe_only_what_they_supply():
    cs = LOAD["csathy-711"]
    sp = cs.hypothesis("H_spacer")
    assert sp.fills == () and sp.supplies == ("donor_distance_from_well_edge_nm",) and "structure.layers" in cs.not_stated
    assert "structure.layers" not in {p for h in cs.hypotheses.values() for p in h.fills}      # no hypothesis supplies a stack
    assert "does not supply a layer stack" in sp.statement
    v = cs.hypothesis("H_vdp_corner_contacts")
    assert "measurement.piece_size_mm" not in v.fills and "measurement.piece_size_mm" in cs.not_stated
    assert cs.hypotheses_for("measurement.piece_size_mm") == []
    for s, sh in LOAD.items():                  # every filled path is covered by the entry's own text and registered
        for h in sh.hypotheses.values():
            assert all(q in sheets.REGISTRY["model_quantities"] for q in h.supplies), (s, h.name)


def test_fills_validated_against_not_stated_paths():
    """Review r1 issue 2: a hypothesis may fill only a path that the sheet marks 'not stated' (layers included)."""
    base = RAW("chung-2021-n1.0")
    def mut(f):
        r = copy.deepcopy(base); f(r); return r
    must_fail(mut(lambda r: r["modelled"]["H_donor_sheet"].update(fills=["structure.layers"])), what="fills a STATED layer stack")
    must_fail(mut(lambda r: r["modelled"]["H_donor_sheet"].update(fills=["structure.well_width_nm"])), what="fills a stated scalar")
    must_fail(mut(lambda r: r["modelled"]["H_donor_sheet"].update(fills=["structure.delta_doping_distance_nm"])), what="fills an optional key the sheet does not list")
    must_fail(mut(lambda r: r["modelled"]["H_donor_sheet"].update(fills=["structure.nonsense"])), what="fills an unregistered key")
    must_fail(mut(lambda r: r["modelled"]["H_donor_sheet"].update(interprets=["structure.nonsense"])), what="interprets an unstated path")
    # the same hypothesis on a sheet where the path IS 'not stated' is accepted (Csathy: layers not stated)
    cs = copy.deepcopy(RAW_PRE()); cs["modelled"]["H_donor_sheet"]["fills"] = ["structure.layers"]; sheets.Sheet("synthetic", cs)
    # a path stated in the layers but marked not stated in the scalar section cannot occur: layers stated -> refused (above)
    # supplies / uses_calculated / params are validated
    must_fail(mut(lambda r: r["modelled"]["H_donor_sheet"].update(supplies=["something_else"])), what="supplies an unregistered model quantity")
    must_fail(mut(lambda r: r["modelled"]["H_donor_mirror"].update(supplies=["donor_distance_from_well_edge_nm"])), what="two entries supply the same model quantity")
    must_fail(mut(lambda r: r["modelled"]["H_donor_plane"].update(uses_calculated="nonexistent")), what="uses_calculated names no calculated value")
    must_fail(mut(lambda r: r["modelled"]["H_donor_plane"].update(params="x")), what="params not a table")
    must_fail(mut(lambda r: r["modelled"]["H_donor_plane"].update(bogus=1)), what="unknown hypothesis field")


# ------------------------------------------------------------------ the `calibrated` kind of modelled entry (advisor's ruling on background impurities); supported, NOT populated
def _calibrated_raw(**over):
    r = copy.deepcopy(RAW("chung-2021-n1.0"))
    for h in ("H_background_GaAs", "H_background_AlGaAs"): del r["modelled"][h]
    ent = dict(kind="calibrated", fills=["structure.background_impurity_density_per_cm3"],
               supplies=["background_density_GaAs_per_cm3", "background_density_AlGaAs_per_cm3"], unit="cm^-3", value=7.0e12,
               params={"barrier_over_well": 2.0, "barrier_depth_nm": 200.0},
               calibrated_on={"quantity": "electrons.mobility_cm2_per_Vs", "label": "mu(B=0)", "source": "C21-SI Table S1, row n = 1.00 (mu = 36.0 x 10^6 cm^2/Vs)"},
               statement="SYNTHETIC test entry: background density calibrated on the stated zero-field mobility.", reasoning="synthetic",
               basis=["C22 Sec. V.1, text after Eq. (1) (p. 4)"], error="synthetic", independent_of_stated_mobility=False,
               check={"method": "none: this quantity is the calibration", "against": "none stated", "status": "not possible: calibrated on mu(B=0)", "result": "n/a"})
    ent.update(over); r["modelled"]["H_background_calibrated"] = ent
    for n, h in r["modelled"].items():          # once the mobility is calibrated on, nothing else may be checked against it
        if n != "H_background_calibrated" and h["check"]["against"] == "input:electrons.mobility_cm2_per_Vs":
            h["check"].update(against="none stated", status="not possible: the stated mobility is the calibration of the background density", result="n/a")
    return r


def test_only_csathy_is_calibrated_and_provisionally():
    """After cb224d5 (stage-1, PROVISIONAL): exactly csathy-711 carries a calibrated entry, labelled PROVISIONAL and calibrated on mu(B=0); no entry of any
    sheet is checked against the stated mobility (a calibrated quantity is no check); the other three sheets carry none."""
    for s, sh in LOAD.items():
        assert set(sh.calibrated) == ({"H_background_calibrated"} if s == "csathy-711" else set()), s
        assert [n for n, h in RAW(s)["modelled"].items() if h.get("kind") == "calibrated"] == list(sh.calibrated), s
        for n, h in RAW(s)["modelled"].items():
            if h["check"]["against"] == "input:electrons.mobility_cm2_per_Vs":
                assert s != "csathy-711", (s, n, "nothing may be checked against mu once it is the calibration")
    h = LOAD["csathy-711"].calibrated["H_background_calibrated"]
    assert "PROVISIONAL" in h.statement and h.calibrated_on["label"] == "mu(B=0)" and h.calibrated_on["quantity"] == "electrons.mobility_cm2_per_Vs"
    assert h.independent_of_stated_mobility is False


def test_calibrated_entry_supported_by_reader():
    sh = sheets.Sheet("synthetic", _calibrated_raw())
    h = sh.calibrated["H_background_calibrated"]
    assert h.entry_kind == "calibrated" and h.value == 7.0e12 and h.calibrated_on["label"] == "mu(B=0)" and h.is_modelled
    row = [r for r in sh.provenance() if r[0] == "modelled.H_background_calibrated"][0]
    assert row[1] == "calibrated" and row[3].startswith("calibrated on mu(B=0)"), row
    assert sh.supplier_of("background_density_GaAs_per_cm3").name == "H_background_calibrated"
    assert sh.input("electrons.mobility_cm2_per_Vs") == 36.0e6          # the measured mobility is still an input; it is just no longer a check
    # refusals
    must_fail(_calibrated_raw(calibrated_on={"quantity": "electrons.mobility_cm2_per_Vs", "label": "mu(B=0)"}), what="calibrated_on without a source")
    must_fail(_calibrated_raw(calibrated_on={"quantity": "electrons.quantum_lifetime_ps", "label": "tau_q", "source": "C21 Methods"}), what="calibrated on an input that is not stated")
    must_fail(_calibrated_raw(calibrated_on={"quantity": "electrons.mobility_cm2_per_Vs", "label": "mu", "source": "NOSUCH Table"}), what="calibrated_on source code unknown")
    r = _calibrated_raw(); del r["modelled"]["H_background_calibrated"]["calibrated_on"]; must_fail(r, what="calibrated entry without calibrated_on")
    r = _calibrated_raw(); del r["modelled"]["H_background_calibrated"]["value"]; r["modelled"]["H_background_calibrated"]["scan"] = [1e12, 2e12]; must_fail(r, what="calibrated entry with a scan")
    must_fail(_calibrated_raw(independent_of_stated_mobility=True), what="calibrated on the mobility but flagged independent of it")
    r = _calibrated_raw(); r["modelled"]["H_background_calibrated"]["check"]["against"] = "input:electrons.mobility_cm2_per_Vs"; must_fail(r, what="calibrated entry checked against its own calibration quantity")
    r = _calibrated_raw(); r["modelled"]["H_donor_sheet"]["check"]["against"] = "input:electrons.mobility_cm2_per_Vs"; must_fail(r, what="another entry checked against the calibrated quantity")
    r = _calibrated_raw(kind="hypothesis"); must_fail(r, what="calibrated_on on a plain hypothesis")
    must_fail(_calibrated_raw(kind="fitted"), what="unknown kind")
    must_fail(_calibrated_raw(supplies=[], fills=[]), what="calibrated entry that supplies nothing")
    # restoring the scan hypotheses next to the calibrated entry duplicates the supplier of the same quantity: refused
    r = _calibrated_raw(); r["modelled"]["H_background_GaAs"] = copy.deepcopy(RAW("chung-2021-n1.0")["modelled"]["H_background_GaAs"]); must_fail(r, what="two suppliers of one model quantity")


# ------------------------------------------------------------------ the common disorder specification and the load_sheet adapter (src/gt-sheets/disorder.py)
sys.path.insert(0, str(ROOT / "src/dis-donors"))
import disorder                      # noqa: E402
import dis_donors as dd              # noqa: E402

CS_OK = {"H_donor_sheet": 1.01e11, "H_spacer": 256.595, "H_background_GaAs": 1.25e13, "H_background_AlGaAs": 2.5e13}


def must_choice_error(path, choices, what):
    try: disorder.load_sheet(path, choices)
    except disorder.ChoiceError: return
    raise AssertionError(f"choice was accepted but must be refused: {what}")


def test_adapter_rejects_out_of_scan_and_unknown_choices():
    P = CS_PRE
    disorder.load_sheet(P, CS_OK)                                               # a fully declared choice is accepted
    must_choice_error(P, {**CS_OK, "H_spacer": 1.0}, "1 nm spacer is outside the declared scan")
    must_choice_error(P, {**CS_OK, "H_donor_sheet": 500.0}, "500 cm^-2 donors is outside the declared scan")
    must_choice_error(P, {**CS_OK, "H_background_GaAs": 1.0e13, "H_background_AlGaAs": 2.5e13}, "GaAs and AlGaAs values from different pairs")
    must_choice_error(P, {**CS_OK, "H_background_GaAs": 5.0e13}, "GaAs density outside the declared scan")
    must_choice_error(P, {k: v for k, v in CS_OK.items() if k != "H_spacer"}, "missing distance choice (nothing is defaulted)")
    must_choice_error(P, {k: v for k, v in CS_OK.items() if k != "H_background_AlGaAs"}, "background needs the pair")
    must_choice_error(P, {**CS_OK, "H_nonsense": 1.0}, "hypothesis the sheet does not define")
    must_choice_error(P, {**CS_OK, "H_envelope": 1.0}, "a hypothesis that is not choosable")
    must_choice_error(P, {**CS_OK, "H_spacer": "typical"}, "word other than 'central'")
    m = disorder.load_sheet(P, {"H_donor_sheet": "central", "H_spacer": "central", "H_background_GaAs": "central", "H_background_AlGaAs": "central"})
    assert math.isclose(m.sheet.d_s, 256.595e-9) and "central" in m.provenance["d_s"]["note"]
    # Chung: the distance is calculated from the stated layers; a choice may only repeat it
    C = PATH("chung-2021-n1.0")
    ok = {"H_donor_sheet": 1.0e11, "H_background_GaAs": 1.0e13, "H_background_AlGaAs": 2.0e13}
    disorder.load_sheet(C, ok); disorder.load_sheet(C, {**ok, "H_donor_plane": 259.395})
    must_choice_error(C, {**ok, "H_donor_plane": 217.395}, "a distance different from the calculated one over a stated layer stack")


def test_adapter_carries_provenance_and_actual_background_regions():
    w = 49e-9
    m = disorder.load_sheet(CS_PRE, CS_OK)
    assert [(r[0].split(" [")[0], r[1], r[2], r[3]) for r in m.bg_regions] == [
        ("GaAs well", 1.25e19, 0.0, w), ("AlGaAs barrier front", 2.5e19, -200e-9, 0.0), ("AlGaAs barrier back", 2.5e19, w, w + 200e-9)]
    assert m.provenance["n"]["status"] == "stated" and m.provenance["temperature"]["status"] == "stated"
    assert m.provenance["d_s"]["status"] == "hypothesis" and m.provenance["d_s"]["source"] == "H_spacer"
    assert m.provenance["n_d"]["source"] == "H_donor_sheet" and m.provenance["background"]["value"] == (1.25e13, 2.5e13)
    assert {"H_background_regions", "H_donor_statistics", "H_donor_mirror", "H_roughness_omitted", "H_envelope"} <= set(m.assumptions)
    assert m.sheet.n_bg is None and m.sheet.bg_slab is None and m.sheet.corr_model == "uncorrelated" and m.sheet.measured_mu_cm2Vs == 35.0e6
    assert math.isclose(m.sheet.n, 1.01e15) and math.isclose(m.sheet.n_d, 1.01e15) and math.isclose(m.sheet.temperature_K, 7.6e-3)
    # the model follows the sheet's hypotheses: a different depth, pairing or pair changes the consumer's regions
    r = copy.deepcopy(RAW_PRE()); r["modelled"]["H_background_regions"]["params"]["barrier_depth_nm"] = 400.0
    m4 = disorder.load_sheet(sheets.Sheet("synthetic", r), CS_OK)
    assert max(x[3] for x in m4.bg_regions) == w + 400e-9 and len(m4.bg_regions) == 5
    r = copy.deepcopy(RAW_PRE()); r["modelled"]["H_background_GaAs"]["scan"] = [3.0e13, 4.0e13]
    m5 = disorder.load_sheet(sheets.Sheet("synthetic", r), {**CS_OK, "H_background_GaAs": 4.0e13})
    assert m5.bg_regions[0][1] == 4.0e19 and m5.bg_regions[1][1] == 2.5e19
    for key, bad in (("pairing", "cross"),):
        r = copy.deepcopy(RAW_PRE()); r["modelled"]["H_background_regions"]["params"][key] = bad
        try: disorder.load_sheet(sheets.Sheet("synthetic", r), CS_OK)
        except disorder.UnsupportedSample: pass
        else: raise AssertionError("unsupported pairing accepted")
    r = copy.deepcopy(RAW_PRE()); r["modelled"]["H_background_AlGaAs"]["scan"] = [2.0e13]
    try: disorder.spec(sheets.Sheet("synthetic", r))
    except disorder.UnsupportedSample: pass
    else: raise AssertionError("unequal paired scans accepted")


def test_adapter_rejects_unsupported_samples():
    for path in (ROOT / "data/samples/willett-1987/sheet.toml",):
        sheets.load(path)                       # still passes the validator
        try: disorder.load_sheet(path, {})
        except disorder.UnsupportedSample: pass
        else: raise AssertionError("willett-1987 has no disorder hypotheses: must be refused")
    r = copy.deepcopy(RAW_PRE()); r["modelled"]["H_donor_statistics"]["params"]["model"] = "suppressed-longwave"
    try: disorder.load_sheet(sheets.Sheet("synthetic", r), CS_OK)
    except disorder.UnsupportedSample: pass
    else: raise AssertionError("correlated donors accepted")
    r = copy.deepcopy(RAW_PRE()); r["modelled"]["H_roughness_omitted"]["value"] = "included"
    try: disorder.spec(sheets.Sheet("synthetic", r))
    except disorder.UnsupportedSample: pass
    else: raise AssertionError("roughness hypothesis other than 'omitted' accepted")
    r = copy.deepcopy(RAW_PRE()); del r["modelled"]["H_donor_mirror"]
    try: disorder.spec(sheets.Sheet("synthetic", r))
    except disorder.UnsupportedSample: pass
    else: raise AssertionError("missing mirror reduction accepted")


def test_adapter_maps_nakamura_density_temperature_and_distance():
    N = PATH("nakamura-2020")
    ok = {"H_density": 0.7e11, "H_temperature": 22.0, "H_donor_sheet": 0.7e11, "H_background_GaAs": 1.0e13, "H_background_AlGaAs": 2.0e13}
    m = disorder.load_sheet(N, ok)
    assert math.isclose(m.sheet.n, 0.7e15) and math.isclose(m.sheet.n_d, 0.7e15) and math.isclose(m.sheet.temperature_K, 0.022)
    assert math.isclose(m.sheet.d_s, 87e-9) and math.isclose(m.sheet.width, 30e-9)
    assert m.provenance["n"]["status"] == m.provenance["temperature"]["status"] == "hypothesis"
    assert m.provenance["d_s"]["status"] == "calculated" and "delta_plane_to_primary_well_edge_nm" in m.provenance["d_s"]["source"]
    assert "H_screening_wells_empty" in m.assumptions                      # the open single-well simplification travels with the model
    assert math.isclose(m.bg_regions[0][3], 30e-9) and m.bg_regions[0][1] == 1.0e19
    for bad in ({**ok, "H_temperature": 300.0}, {**ok, "H_density": 1.0e11}, {k: v for k, v in ok.items() if k != "H_density"}, {k: v for k, v in ok.items() if k != "H_temperature"}):
        must_choice_error(N, bad, str(bad))
    must_choice_error(N, {**ok, "H_donor_plane": 102.0}, "102 nm (well centre) is not the calculated well-edge distance")
    r = rates_fast(m)
    assert 0 < r["mu_total"] < float("inf") and r["remote_fraction_t"] > 0


def rates_fast(m): return disorder.rates(m)


def test_full_remote_plus_background_path_matches_dis_donors_direct():
    """The adapter's total (remote + well + both barriers) equals the same terms evaluated directly with dis_donors (imported, read-only)."""
    import copy as _c
    mat = dd.load_materials(str(ROOT / "data/materials/gaas.toml"))
    m = disorder.load_sheet(CS_PRE, CS_OK)
    s = m.sheet; rt = rq = 0.0
    lt = dd.lifetimes(lambda q: dd.S_remote(q, s, mat), s, mat); rt += lt["rate_t"]; rq += lt["rate_q"]
    for (lab, nbg, z0, z1) in m.bg_regions:
        sb = _c.copy(s); sb.n_bg = nbg; sb.bg_slab = (z0, z1)
        lt = dd.lifetimes(lambda q: dd.S_bg(q, sb, mat), sb, mat); rt += lt["rate_t"]; rq += lt["rate_q"]
    mu_direct = dd.E / (mat["m_star"] * rt) * 1e4
    for r in (disorder.rates(m), disorder.rates(m, direct=True)):
        assert math.isclose(r["mu_total"], mu_direct, rel_tol=1e-9) and math.isclose(r["tau_q_ps"], 1e12 / rq, rel_tol=1e-9)
    # a single-region S_bg refuses the multi-region model: dd.Sheet carries one slab only, so n_bg/bg_slab stay None
    try: dd.S_bg([1e8], s, mat)
    except ValueError: pass
    else: raise AssertionError("S_bg accepted a sheet without a stated slab")
    # the central Csathy case reproduces the value of the round-1 rerun (21.0e6 cm^2/Vs, high pair, N_d = n)
    assert 20.9e6 < disorder.rates(m)["mu_total"] < 21.1e6


def test_mirror_reduction_is_exact_only_for_equal_setbacks():
    """Two planes of N_d/2 at setbacks d_s on both sides equal one sheet N_d at d_s (symmetric envelope); unequal setbacks do not."""
    import copy as _c
    mat = dd.load_materials(str(ROOT / "data/materials/gaas.toml"))
    m = disorder.load_sheet(CS_PRE, CS_OK); s = m.sheet; w = s.width; delta = 1e-9
    one = dd.lifetimes(lambda q: dd.S_remote(q, s, mat), s, mat)["rate_t"]
    def plane(z, n_plane):                      # a thin slab of thickness delta carrying n_plane per m^2
        sb = _c.copy(s); sb.bg_slab = (z - delta / 2, z + delta / 2)
        return dd.lifetimes(lambda q: dd.S_bg(q, sb, mat, n_bg=n_plane / delta), sb, mat)["rate_t"]
    sym = plane(-s.d_s, s.n_d / 2) + plane(w + s.d_s, s.n_d / 2)
    assert math.isclose(sym, one, rel_tol=2e-3), (sym, one)
    asym = plane(-s.d_s * 0.8, s.n_d / 2) + plane(w + s.d_s * 1.2, s.n_d / 2)
    assert abs(asym / one - 1) > 0.03, (asym, one)


def test_calibrated_entry_supported_by_adapter():
    sh = sheets.Sheet("synthetic", _calibrated_raw())
    ch = {"H_donor_sheet": 1.0e11}
    m = disorder.load_sheet(sh, ch)
    assert m.provenance["background"]["status"] == "calibrated" and "calibrated on mu(B=0)" in m.provenance["background"]["source"]
    assert m.bg_regions[0][1] == 7.0e12 * 1e6 and m.bg_regions[1][1] == 2 * 7.0e12 * 1e6
    assert "H_background_calibrated" in m.assumptions and m.sheet.measured_mu_cm2Vs == 36.0e6        # carried for comparison only
    must_choice_error(sh, {**ch, "H_background_GaAs": 1.0e13}, "a scan choice for a quantity supplied by a calibrated entry")
    r = _calibrated_raw(); del r["modelled"]["H_background_calibrated"]["params"]
    try: disorder.spec(sheets.Sheet("synthetic", r))
    except disorder.UnsupportedSample: pass
    else: raise AssertionError("calibrated entry without barrier_over_well accepted")


def test_mobility_scan_uses_the_sheets_hypotheses():
    """mobility_check.py has no background pair of its own: it is driven by disorder.spec, so a changed sheet hypothesis changes the scan.
    The scan INPUTS are validated in memory (mobility_check.scan_cases); no stored output file is read."""
    import mobility_check as mc
    src = (ROOT / "src/gt-sheets/mobility_check.py").read_text()
    assert "BG_LOW" not in src and "BG_HIGH" not in src and "1.25e13" not in src and "200e-9" not in src
    live = disorder.spec(LOAD["csathy-711"])                                   # calibrated: no background scan on the live sheet
    assert live.bg_pairs is None and live.bg_calibrated == "H_background_calibrated" and live.barrier_depth_nm == 200.0 and mc.scan_cases("csathy-711") == []
    sp = disorder.spec(sheets.load(CS_PRE))                                    # the pre-calibration sheet (fixture) has the scan pairs
    assert sp.bg_pairs == ((1.0e13, 2.0e13), (1.25e13, 2.5e13)) and sp.barrier_depth_nm == 200.0 and sp.distance[1] == [217.395, 256.595, 259.395]
    assert disorder.spec(LOAD["chung-2021-n1.0"]).distance == ("H_donor_plane", None, "donor_layer_centre_from_well_edge_nm")
    counts = {s: mc.scan_cases(s, CS_PRE if s == "csathy-711" else None) for s in mc.SAMPLES}      # csathy-711 on the fixture
    assert {s: len(c) for s, c in counts.items()} == {"csathy-711": 12, "chung-2021-n1.0": 4, "pan-2003-n1.0": 8} and sum(map(len, counts.values())) == 24
    for s, cases in counts.items():
        spec_s = cases[0]["spec"]
        assert spec_s.barrier_depth_nm == 200.0
        assert {(c["g"], c["a"]) for c in cases} == set(spec_s.bg_pairs)                       # PAIRS, not the 4 cross combinations
        assert {c["nd"] for c in cases} == set(spec_s.donor_sheet[1])
        for c in cases:
            m = disorder.load_sheet(c["sheet"], c["choices"])                                 # every generated case is a valid, declared choice
            assert math.isclose(m.sheet.d_s, c["d_nm"] * 1e-9) and m.bg_regions[0][1] == c["g"] * 1e6 and m.bg_regions[1][1] == c["a"] * 1e6
    # a changed hypothesis changes the generated scan
    r = copy.deepcopy(RAW("pan-2003-n1.0")); r["modelled"]["H_donor_sheet"]["scan"] = [1.0e11, 2.0e11, 3.0e11]
    assert len(list(itertools.product(sheets.Sheet("synthetic", r).hypothesis("H_donor_sheet").scan, [0, 1]))) == 6


def test_mobility_scan_main_runs_into_a_temporary_output():
    """One sample (Chung, 4 rows) through main() into a temporary file: nothing stored from an earlier run is read."""
    import mobility_check as mc, tempfile
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "scan.csv"
        rows = mc.main(str(out), samples=["chung-2021-n1.0"])
        lines = [l for l in out.read_text().splitlines() if not l.startswith("#")]
    assert len(rows) == 4 and len(lines) == 5 and {r["barrier_depth_nm"] for r in rows} == {200.0}
    assert all(0 < r["mu_dd"] < r["mu_c22"] for r in rows) and all(math.isclose(r["mu_stated"], 36.0e6) for r in rows)


def test_mobility_scan_records_the_skip_of_a_calibrated_sample(capsys=None):
    """csathy-711 is calibrated: main() skips it VISIBLY (printed and written into the CSV header), it is not silently dropped; the other sample still runs."""
    import mobility_check as mc, tempfile, io, contextlib
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "scan.csv"; buf = io.StringIO()
        with contextlib.redirect_stdout(buf): rows = mc.main(str(out), samples=["csathy-711", "chung-2021-n1.0"])
        head = [l for l in out.read_text().splitlines() if l.startswith("#")]
    assert {r["sample"] for r in rows} == {"chung-2021-n1.0"}
    assert any("csathy-711: SKIPPED" in l for l in head) and "csathy-711: SKIPPED" in buf.getvalue()


def test_no_test_reads_the_ignored_scratch_directory():
    """The suite may read tracked files only: no file of this suite opens anything under the (git-ignored) scratch directory."""
    needle = "scratch" + "/"                                                                  # SCRATCH-GUARD
    for f in (Path(__file__), ROOT / "test/gt-sheets/runtests.jl"):
        body = "\n".join(l for l in f.read_text().splitlines() if "SCRATCH-GUARD" not in l)
        assert needle not in body and '"scratch"' not in body, f                          # SCRATCH-GUARD
    assert "scratch" not in (ROOT / "src/gt-sheets/sheets.py").read_text()               # SCRATCH-GUARD


# ------------------------------------------------------------------ review round 2, finding 3: the closed set of check targets
EXPECTED_FIXED = {"none stated", "trace.derived_checks"}
MOB = "input:electrons.mobility_cm2_per_Vs"
NEAR_MISSES = [
    MOB + " ", " " + MOB, MOB + "\t", MOB + "\n", "\u00a0" + MOB, MOB + "\u00a0", MOB + "\u200b",                 # whitespace, NBSP, zero-width space
    MOB.upper(), MOB.lower().replace("input", "Input"), MOB.replace("Vs", "vs"), "INPUT:electrons.mobility_cm2_per_Vs",    # case
    MOB + " (the stated mobility)", MOB + "(see check.method)", MOB + " [T-A]",                                          # parenthetical / bracket suffixes
    "input:electrons.mobility_cm2_per_V", "input:electrons.mobility_cm2_per_Vs_", "input:electrons.mobility", "input:electrons.", "input:", "input",   # prefixes / truncations
    "input: electrons.mobility_cm2_per_Vs", "input:electrons .mobility_cm2_per_Vs", "input:electrons.mobility_cm2_per_Vs.value",
    "input\uff1aelectrons.mobility_cm2_per_Vs", "\uff49nput:electrons.mobility_cm2_per_Vs",                              # fullwidth colon / fullwidth letter
    "input:electrons.mobility_cm2_per_V\u0455",  "input:\u0435lectrons.mobility_cm2_per_Vs", "\u0456nput:electrons.mobility_cm2_per_Vs",   # Cyrillic look-alikes (s, e, i)
    "input:electrons.mobility_cm\u00b2_per_Vs", "input:electrons.mobility_cm2_per_V\u1d65",                               # superscript / modifier look-alikes
    "input:electrons.mobility_cm2_per_Vs;none stated", "none stated; " + MOB, "none stated or " + MOB,
    "none stated ", " none stated", "None stated", "none  stated", "none stated (no stated contact configuration)", "none", "none stated.",
    "trace.derived_checks ", "Trace.derived_checks", "trace.derived_checks (no stated density or mobility)", "trace.derived", "trace.", "trace.derived_checks.x",
    "", " ", None, 3, ["none stated"], True,
]


def test_closed_check_target_set_is_defined_once_and_used_by_every_sheet():
    allowed = sheets.ALLOWED_TARGETS
    assert EXPECTED_FIXED <= allowed
    reg = sheets.REGISTRY["inputs"]
    assert allowed == EXPECTED_FIXED | {f"input:{sec}.{k}" for sec, keys in reg.items() for k in keys}
    assert MOB in allowed and "input:structure.layers" in allowed
    for n in NEAR_MISSES: assert not (isinstance(n, str) and n in allowed), repr(n)
    for s in SAMPLES + ["willett-1987"]:
        raw = tomllib.load(open(ROOT / f"data/samples/{s}/sheet.toml", "rb"))
        for name, h in raw.get("modelled", {}).items(): assert h["check"]["against"] in allowed, (s, name, h["check"]["against"])
    # the same set is written down once, in the registry
    assert set(sheets.REGISTRY["check_targets"]["fixed"]) == EXPECTED_FIXED and sheets.REGISTRY["check_targets"]["input_prefix"] == "input:"


def test_near_miss_check_targets_are_refused_by_the_reader():
    base = RAW("chung-2021-n1.0")
    for bad in NEAR_MISSES:
        r = copy.deepcopy(base); r["modelled"]["H_donor_sheet"]["check"]["against"] = bad
        must_fail(r, what=f"check.against {bad!r} (not in the closed set)")
        # the reviewer's attack: a calibrated entry, and ANOTHER entry checked against the same quantity under a different spelling
        r = _calibrated_raw(); r["modelled"]["H_donor_sheet"]["check"]["against"] = bad
        must_fail(r, what=f"another entry checked against the calibrated quantity as {bad!r}")
        r = _calibrated_raw(); r["modelled"]["H_background_calibrated"]["check"]["against"] = bad
        must_fail(r, what=f"calibrated entry checked against its own calibration as {bad!r}")
    # the canonical spellings remain accepted (the calibrated guard is then the one that fires for the canonical mobility target)
    for good in sorted(sheets.ALLOWED_TARGETS):
        r = copy.deepcopy(base); r["modelled"]["H_donor_sheet"]["check"]["against"] = good
        sheets.Sheet("synthetic", r)
    r = _calibrated_raw(); r["modelled"]["H_donor_sheet"]["check"]["against"] = "none stated"; sheets.Sheet("synthetic", r)
    r = _calibrated_raw(); r["modelled"]["H_donor_sheet"]["check"]["against"] = "input:electrons.quantum_lifetime_ps"; sheets.Sheet("synthetic", r)
    # the error names the intended member of a non-canonical spelling
    r = copy.deepcopy(base); r["modelled"]["H_donor_sheet"]["check"]["against"] = MOB + " "
    try: sheets.Sheet("synthetic", r)
    except SheetError as e: assert "non-canonical spelling" in str(e) and repr(MOB) in str(e), str(e)


# ------------------------------------------------------------------ review round 2, finding 2: out-of-contract adapter choices raise
def test_adapter_central_goes_through_the_scan_membership_check():
    r = copy.deepcopy(RAW_PRE()); r["modelled"]["H_spacer"]["central"] = 1.0                    # the reviewer's 1 nm case
    sh = sheets.Sheet("synthetic", r)
    must_choice_error(sh, {**CS_OK, "H_spacer": "central"}, "central = 1 nm is not in the declared scan 217.395 / 256.595 / 259.395 nm")
    r = copy.deepcopy(RAW_PRE()); r["modelled"]["H_donor_sheet"]["central"] = 5.0e11             # a central outside its scan, another quantity
    must_choice_error(sheets.Sheet("synthetic", r), {**CS_OK, "H_donor_sheet": "central"}, "central donor sheet outside the scan")
    r = copy.deepcopy(RAW_PRE()); r["modelled"]["H_background_GaAs"]["central"] = 9.0e13
    must_choice_error(sheets.Sheet("synthetic", r), {**CS_OK, "H_background_GaAs": "central"}, "central GaAs density outside the scan")
    r = copy.deepcopy(RAW_PRE()); del r["modelled"]["H_spacer"]["central"]
    must_choice_error(sheets.Sheet("synthetic", r), {**CS_OK, "H_spacer": "central"}, "no central and a three-valued scan")
    # an in-scan central is still accepted and resolved to its number
    m = disorder.load_sheet(CS_PRE, {**CS_OK, "H_spacer": "central"})
    assert math.isclose(m.sheet.d_s, 256.595e-9) and m.choices["H_spacer"] == 256.595 and m.requested["H_spacer"] == "central"
    # non-numeric / non-finite / boolean choices
    for bad in (float("nan"), float("inf"), True, None, [256.595]):
        must_choice_error(CS_PRE, {**CS_OK, "H_spacer": bad}, f"choice {bad!r}")


def test_adapter_rejects_unphysical_slab_depth_and_other_declared_numbers():
    for depth in (-200.0, 0.0, float("nan"), float("inf")):
        r = copy.deepcopy(RAW_PRE()); r["modelled"]["H_background_regions"]["params"]["barrier_depth_nm"] = depth
        sh = sheets.Sheet("synthetic", r)
        for call in (lambda: disorder.spec(sh), lambda: disorder.load_sheet(sh, CS_OK)):
            try: call()
            except disorder.UnsupportedSample as e: assert "barrier_depth_nm" in str(e), str(e)
            else: raise AssertionError(f"slab depth {depth!r} accepted: both barriers would be dropped or unbounded")
    r = copy.deepcopy(RAW_PRE()); r["modelled"]["H_background_regions"]["params"]["barrier_depth_nm"] = "200"
    try: disorder.spec(sheets.Sheet("synthetic", r))
    except disorder.UnsupportedSample: pass
    else: raise AssertionError("text depth accepted")
    for bad in (-1.0, 0.0):                                                                  # the lower-level builders refuse as well
        for call in (lambda: disorder.background_regions(49e-9, bad * 1e-9, 1e19, 2e19), lambda: disorder.model_from_numbers(1.01e11, 49.0, 256.0, 1.01e11, 1e13, 2e13, depth_nm=bad)):
            try: call()
            except ValueError: pass
            else: raise AssertionError(f"depth {bad} accepted by a builder")
    for path, val in (("H_spacer", -5.0), ("H_donor_sheet", 0.0)):
        r = copy.deepcopy(RAW_PRE()); r["modelled"][path]["scan"] = [val, 256.595]
        try: disorder.spec(sheets.Sheet("synthetic", r))
        except disorder.UnsupportedSample: pass
        else: raise AssertionError(f"declared {path} scan value {val} accepted")


def test_adapter_rejects_caller_values_for_a_calibrated_entry():
    sh = sheets.Sheet("synthetic", _calibrated_raw()); ch = {"H_donor_sheet": 1.0e11}
    base = disorder.load_sheet(sh, ch)
    for bad in (1.0, 7.0e12, "central", float("nan"), None):                                  # the reviewer's 1.0, the entry's own value, 'central', junk
        must_choice_error(sh, {**ch, "H_background_calibrated": bad}, f"caller value {bad!r} for the fixed calibrated entry")
    assert "H_background_calibrated" not in base.choices and base.bg_regions[0][1] == 7.0e18 and base.provenance["background"]["status"] == "calibrated"
    # the model never records a caller value that it did not use
    m = disorder.load_sheet(CS_PRE, CS_OK)
    assert m.choices == {"H_donor_sheet": 1.01e11, "H_spacer": 256.595, "H_background_GaAs": 1.25e13, "H_background_AlGaAs": 2.5e13} and m.requested == CS_OK
    # a stated value cannot be 'chosen': Csathy's density / temperature are inputs, the hypotheses H_density / H_temperature do not exist for it
    must_choice_error(CS_PRE, {**CS_OK, "H_density": 1.0e11}, "choice for a quantity the sheet states")


# ------------------------------------------------------------------ review round 2, finding 1: Nakamura's typical excitation current is context
def test_nakamura_typical_excitation_current_is_context_not_a_stated_input():
    n = LOAD["nakamura-2020"]
    assert "measurement.excitation_current_nA" in n.not_stated and "measurement.excitation_current_nA" not in n.inputs
    assert n.get_si("measurement.excitation_current_nA") is None and n.get_si("measurement.excitation_current_nA", default=-1) == -1
    try: n.input("measurement.excitation_current_nA")
    except NotStated: pass
    else: raise AssertionError("the typical current was returned as a stated input")
    assert "50 pA" in n.context["typical_excitation_current"] and "NOT stated" in n.context["typical_excitation_current"]
    assert not n.hypotheses_for("measurement.excitation_current_nA")                       # nothing fills it either
    assert not any(r[0] == "measurement.excitation_current_nA" and r[1] == "input" for r in n.provenance())
    assert [r[1] for r in n.provenance() if r[0] == "measurement.excitation_current_nA"] == ["not stated"]
    assert n.input("measurement.excitation_frequency_Hz") == 13.0                           # the frequency IS stated


def test_nakamura_geometry_fills_no_piece_size_and_donor_plane_error_statement():
    n = LOAD["nakamura-2020"]
    assert "measurement.piece_size_mm" not in n.hypothesis("H_geometry").fills and "measurement.piece_size_mm" in n.not_stated
    err = n.hypothesis("H_donor_plane").error
    assert "85 nm" in err and "87 nm" in err and "102 nm" in err and "2 nm below" in err


def test_mirror_reduction_depends_only_on_the_sum_of_densities_at_equal_setbacks():
    """Equal densities are sufficient but not necessary: independent planes at equal setbacks (symmetric envelope) with ANY split of N_d equal one sheet N_d."""
    import copy as _c
    mat = dd.load_materials(str(ROOT / "data/materials/gaas.toml"))
    m = disorder.load_sheet(CS_PRE, CS_OK); s = m.sheet; w = s.width; delta = 1e-9
    one = dd.lifetimes(lambda q: dd.S_remote(q, s, mat), s, mat)["rate_t"]
    def plane(z, n_plane):
        sb = _c.copy(s); sb.bg_slab = (z - delta / 2, z + delta / 2)
        return dd.lifetimes(lambda q: dd.S_bg(q, sb, mat, n_bg=n_plane / delta), sb, mat)["rate_t"]
    for f in (0.5, 0.3, 0.9):
        split = plane(-s.d_s, f * s.n_d) + plane(w + s.d_s, (1 - f) * s.n_d)
        assert math.isclose(split, one, rel_tol=2e-3), (f, split, one)
    for name in SAMPLES:
        h = LOAD[name].hypothesis("H_donor_mirror")
        assert "sufficient but not necessary" in h.statement and "N_d/2" in h.statement and "any split" in h.statement, name
    nk = LOAD["nakamura-2020"].hypothesis("H_background_regions")
    assert "MODEL ASSUMPTION" in nk.error and "162 nm" in nk.error and "162 nm" in nk.statement


def test_depth_cutoff_is_sheet_driven():
    import depth_cutoff as dc
    src = (ROOT / "src/gt-sheets/depth_cutoff.py").read_text()
    for lit in ("256.595", "259.395", "1.25e13", "2.5e13", "220.0", "1.01e11"): assert lit not in src, lit
    assert dc.SAMPLES == SAMPLES and dc.REFERENCE_NM == 3200.0 and 200.0 in dc.DEPTHS
    for s in SAMPLES:
        m = dc.central_model(s); sh = LOAD[s]
        sp = disorder.spec(sh)
        assert m.sheet.d_s > 0
        if sp.bg_calibrated:                                                       # csathy-711 after cb224d5: the calibrated entry, not a scan pair
            hc = sh.hypothesis(sp.bg_calibrated)
            assert m.bg_regions[0][1] == hc.value * 1e6 and math.isclose(m.bg_regions[1][1], hc.params["barrier_over_well"] * hc.value * 1e6)
        else:
            assert m.bg_regions[0][1] == sh.hypothesis("H_background_GaAs").central * 1e6
            assert m.bg_regions[1][1] == sh.hypothesis("H_background_AlGaAs").central * 1e6
        if sp.distance[1] is not None: assert math.isclose(m.sheet.d_s * 1e9, sh.hypothesis(sp.distance[0]).central)
        # the sheet methods point at the script and the 3200 nm reference
        h = sh.hypothesis("H_background_regions")
        assert "src/gt-sheets/depth_cutoff.py" in h.check["method"] and "3200 nm" in h.check["method"] and "3200 nm" in h.check["result"], s
    # a changed sheet changes the case: a different central spacer
    r = copy.deepcopy(RAW_PRE()); r["modelled"]["H_spacer"]["central"] = 217.395
    cm = disorder.load_sheet(sheets.Sheet("synthetic", r), dc.central_choices(disorder.spec(sheets.Sheet("synthetic", r))))
    assert math.isclose(cm.sheet.d_s, 217.395e-9)
    # the depths in the sheets' statements are the ones the script reports (full table: scratch output of the script, regenerated by the node)
    res = dc.study("pan-2003-n1.0", depths=(200.0, 3200.0))[1]
    assert abs(res[0][1] / res[1][1] - 1 - 5.4e-4) < 1e-4 and "0.054%" in LOAD["pan-2003-n1.0"].hypothesis("H_background_regions").check["result"]


def test_c22_formula_depth_option_and_thin_limit_labels():
    import mobility_check as mc
    a = mc.c22_mobility(1e15, 50e-9, 259.395e-9, 1e15, 1.25e13, 2.5e13)
    b = mc.c22_mobility(1e15, 50e-9, 259.395e-9, 1e15, 1.25e13, 2.5e13, depth_nm=1e6)         # effectively infinite barrier = default
    c = mc.c22_mobility(1e15, 50e-9, 259.395e-9, 1e15, 1.25e13, 2.5e13, depth_nm=200.0)
    assert math.isclose(a["mu_bg"], b["mu_bg"], rel_tol=1e-6) and c["mu_bg"] > a["mu_bg"] and math.isclose(c["mu_remote"], a["mu_remote"])
    src = (ROOT / "src/gt-sheets/thin_limit_check.py").read_text()
    assert "depth_nm=DEPTH" in src and "both" in src and "(i) thickness, both" in src                # numerator and denominator at the same depth


def E_over_m(mat):
    return 1.602176634e-19 / mat["m_star"]



# ------------------------------------------------------------------ review round 1 (gt-sheets-2): writer -> reader -> adapter; calibrated entry vs effective model
import dataclasses, json, tempfile


def _toml_value(v):
    if isinstance(v, dict): return "{ " + ", ".join(f"{k} = {_toml_value(x)}" for k, x in v.items()) + " }"
    if isinstance(v, list): return "[" + ", ".join(map(_toml_value, v)) + "]"
    return json.dumps(v, ensure_ascii=False)


MOB_TARGET = 33.0e6                                     # SYNTHETIC target on a synthetic copy of the Csathy sheet; the real sheet is never calibrated
CS_BASE = {"H_donor_sheet": "central", "H_spacer": "central"}


def _synthetic_csathy_raw(scans=False):
    """A copy of the Csathy sheet with a stated mobility of 33e6 (synthetic) and no check against it; the scan background hypotheses are removed unless `scans`."""
    r = copy.deepcopy(RAW_PRE())
    r["inputs"]["electrons"]["mobility_cm2_per_Vs"]["value"] = MOB_TARGET
    for n, h in r["modelled"].items():
        if h["check"]["against"] == "input:electrons.mobility_cm2_per_Vs":
            h["check"].update(against="none stated", status="not possible: synthetic fixture", result="n/a")
    if not scans:
        for n in ("H_background_GaAs", "H_background_AlGaAs"): del r["modelled"][n]
    return r


def _writer_entry(depth_nm):
    """The entry dis_donors.calibrate_background (the real writer, called read-only) emits for the synthetic target; depth_nm None = the well-only model."""
    dd = disorder.dd; mat = disorder.materials()
    ref = disorder.load_sheet(sheets.Sheet("synthetic", _synthetic_csathy_raw(scans=True)), {**CS_BASE, "H_background_GaAs": "central", "H_background_AlGaAs": "central"})
    fit = dataclasses.replace(ref.sheet, measured_mu_cm2Vs=MOB_TARGET, bg_slab=(0.0, ref.sheet.width), n_bg=None,
                              bg_barriers=(depth_nm * 1e-9, 2.0) if depth_nm else None)
    excl = dd.all_lifetimes(dataclasses.replace(fit, n_bg=0.0), mat)["total"]["excludes"]
    out = dd.calibrate_background(fit, MOB_TARGET, mat, gate_passed=True, source="H25 Methods, first paragraph (synthetic fixture)", accept_excluded=excl)
    return copy.deepcopy(out["modelled"]["H_background_calibrated"])


def _roundtrip(entry, scans=False):
    """Writer entry -> TOML file (the repository's Csathy sheet with the synthetic substitutions + the entry) -> reader (sheets.load); returns (path, Sheet)."""
    import re
    src = CS_PRE.read_text().replace("mobility_cm2_per_Vs = { value = 35.0e6", f"mobility_cm2_per_Vs = {{ value = {MOB_TARGET:g}")
    assert f"{MOB_TARGET:g}" in src
    src = src.replace('against = "input:electrons.mobility_cm2_per_Vs"', 'against = "none stated"')
    if not scans:
        src = re.sub(r"(?ms)^\[modelled\.H_background_(GaAs|AlGaAs)\]\n.*?(?=^\[modelled\.H_[A-Za-z0-9_]+\]\n)", "", src)
        src = re.sub(r"(?ms)^\[modelled\.H_background_(GaAs|AlGaAs)\.check\]\n.*?(?=^\[)", "", src)
    body = "\n".join(f"{k} = {_toml_value(v)}" for k, v in entry.items() if k != "check")
    path = Path(tempfile.mkdtemp(prefix="gt-sheets-")) / "sheet.toml"
    path.write_text(src + f"\n[modelled.H_background_calibrated]\n{body}\n[modelled.H_background_calibrated.check]\n" +
                    "\n".join(f"{k} = {_toml_value(v)}" for k, v in entry["check"].items()) + "\n")
    return path, sheets.load(path)


def _expect_unsupported(path_or_sheet, what, contains=()):
    try: disorder.load_sheet(path_or_sheet, CS_BASE)
    except disorder.UnsupportedSample as e:
        for c in contains: assert c in str(e), (what, c, str(e))
        return str(e)
    raise AssertionError(f"UnsupportedSample expected: {what}")


def test_writer_reader_adapter_roundtrip_matching_depth():
    entry = _writer_entry(200.0)
    assert math.isclose(entry["params"]["barrier_depth_nm"], 200.0, rel_tol=1e-12) and entry["supplies"] == ["background_density_GaAs_per_cm3", "background_density_AlGaAs_per_cm3"]
    path, sh = _roundtrip(entry)
    for src in (path, sh):                                                  # file route and loaded-sheet route
        m = disorder.load_sheet(src, CS_BASE)
        assert m.provenance["background"]["status"] == "calibrated" and "H_background_calibrated" in m.assumptions
        mu = disorder.rates(m)["mu_total"]
        assert math.isclose(mu, MOB_TARGET, rel_tol=1e-5), (mu, MOB_TARGET)             # the adapter reproduces the target the writer fitted
        assert m.spec.barrier_depth_nm == 200.0 and m.bg_regions[0][1] == entry["value"] * 1e6 and math.isclose(m.bg_regions[1][1], 2 * entry["value"] * 1e6)


def test_adapter_refuses_a_calibration_for_a_different_barrier_depth():
    entry = _writer_entry(20.0)                                             # the reviewer's case: calibrated for 20 nm slabs, the sheet declares 200 nm
    assert math.isclose(entry["params"]["barrier_depth_nm"], 20.0, rel_tol=1e-12)         # the writer emits depth * 1e9: float noise is expected
    path, sh = _roundtrip(entry)
    assert math.isclose(sh.calibrated["H_background_calibrated"].params["barrier_depth_nm"], 20.0, rel_tol=1e-12)     # the reader loads it as calibrated
    for src in (path, sh): _expect_unsupported(src, "20 nm calibration on a 200 nm sheet", ("20.0", "200.0", "H_background_regions"))
    # the same calibration is accepted once the sheet declares the geometry it was calibrated for, and then reproduces the target
    path20, sh20 = _roundtrip(entry)
    r = tomllib.loads(path20.read_text()); r["modelled"]["H_background_regions"]["params"]["barrier_depth_nm"] = 20.0
    m = disorder.load_sheet(sheets.Sheet("synthetic", r), CS_BASE)
    assert m.spec.barrier_depth_nm == 20.0 and math.isclose(disorder.rates(m)["mu_total"], MOB_TARGET, rel_tol=1e-5), disorder.rates(m)["mu_total"]


def test_adapter_refuses_nonphysical_or_incomplete_calibration_declarations():
    entry = _writer_entry(200.0)
    base = tomllib.loads(_roundtrip(entry)[0].read_text())
    for depth in (-20.0, 0.0, float("inf"), float("nan"), "200", True):
        raw = copy.deepcopy(base); raw["modelled"]["H_background_calibrated"]["params"]["barrier_depth_nm"] = depth
        _expect_unsupported(sheets.Sheet("synthetic", raw), f"calibration depth {depth!r}", ("barrier_depth_nm",))
    for key, val in (("barrier_over_well", -2.0), ("barrier_over_well", 0.0), ("barrier_over_well", True), ("barrier_over_well", "2")):
        raw = copy.deepcopy(base); raw["modelled"]["H_background_calibrated"]["params"][key] = val
        _expect_unsupported(sheets.Sheet("synthetic", raw), f"{key} = {val!r}", (key,))
    for key in ("barrier_depth_nm", "barrier_over_well"):
        raw = copy.deepcopy(base); del raw["modelled"]["H_background_calibrated"]["params"][key]
        _expect_unsupported(sheets.Sheet("synthetic", raw), f"missing params.{key}", (key,))
    raw = copy.deepcopy(base); raw["modelled"]["H_background_calibrated"]["params"]["profile"] = "exponential"
    _expect_unsupported(sheets.Sheet("synthetic", raw), "unmapped geometry parameter", ("profile",))
    raw = copy.deepcopy(base); h = raw["modelled"]["H_background_calibrated"]; h["supplies"] = ["background_density_GaAs_per_cm3"]
    _expect_unsupported(sheets.Sheet("synthetic", raw), "calibrated entry supplying only the well density", ("supplies",))


def test_adapter_refuses_a_well_only_fills_only_calibration_with_or_without_scan_suppliers():
    entry = _writer_entry(None)                                             # the writer's well-only form: fills only, no supplies, no params
    assert "supplies" not in entry and "params" not in entry
    for scans in (False, True):
        path, sh = _roundtrip(entry, scans=scans)
        assert "H_background_calibrated" in sh.calibrated
        for src in (path, sh):
            _expect_unsupported(src, f"fills-only calibrated entry (scan suppliers kept: {scans})", ("H_background_calibrated",))
    # a calibrated entry that supplies both quantities next to the scan suppliers is refused already by the reader (one supplier per model quantity)
    try: _roundtrip(_writer_entry(200.0), scans=True)
    except SheetError: pass
    else: raise AssertionError("a supplying calibrated entry next to the scan suppliers was accepted by the reader")


def test_adapter_refuses_a_calibrated_entry_that_is_not_about_the_background():
    r = _calibrated_raw()
    # a second calibrated entry the adapter would silently drop
    r["modelled"]["H_second"] = copy.deepcopy(r["modelled"]["H_background_calibrated"])
    r["modelled"]["H_second"].update(fills=[], supplies=["donor_distance_from_well_edge_nm"], unit="nm", value=250.0, params={})
    try: sh = sheets.Sheet("synthetic", r)
    except SheetError: return                                               # the reader may already refuse a second supplier of the distance
    try: disorder.spec(sh)
    except disorder.UnsupportedSample: return
    raise AssertionError("a second calibrated entry was silently dropped")


# ------------------------------------------------------------------ review round 1 (gt-sheets-2), minor items: exact scan membership; no vanishing slabs
def test_scan_membership_is_exact_for_numbers_and_central():
    P = CS_PRE
    for near in (256.5950001, 256.595 * (1 + 1e-12), 256.595 * (1 - 1e-12)):
        must_choice_error(P, {**CS_OK, "H_spacer": near}, f"{near!r} is not the declared scan value 256.595")
        r = copy.deepcopy(RAW_PRE()); r["modelled"]["H_spacer"]["central"] = near
        must_choice_error(sheets.Sheet("synthetic", r), {**CS_OK, "H_spacer": "central"}, f"central {near!r} is not a scan value")
    m = disorder.load_sheet(P, CS_OK)
    assert m.choices["H_spacer"] == 256.595 == m.requested["H_spacer"]                                # the resolved value IS the number the caller gave
    must_choice_error(P, {**CS_OK, "H_background_GaAs": 1.25e13 * (1 + 1e-12)}, "background value off the scan by 1e-12 relative")


def test_every_positive_barrier_depth_keeps_its_slabs():
    for depth_m in (1e-16, 1e-15, 1e-9, 199e-9, 200e-9, 201e-9, 600e-9, 3200e-9):
        regs = disorder.background_regions(49e-9, depth_m, 1e19, 2e19)
        assert len(regs) == 1 + 2 * max(1, math.ceil(depth_m / disorder.SEGMENT_M * (1 - 1e-12)))
        front = [r for r in regs if r[2] < 0]; back = [r for r in regs if r[2] >= 49e-9]
        assert math.isclose(-min(r[2] for r in front), depth_m, rel_tol=1e-12) and math.isclose(max(r[3] for r in back) - 49e-9, depth_m, rel_tol=1e-6, abs_tol=0.0)   # w + depth is rounded at ulp(w) ~ 7e-24 m
        assert all(r[3] > r[2] for r in regs), regs
    r = copy.deepcopy(RAW_PRE()); r["modelled"]["H_background_regions"]["params"]["barrier_depth_nm"] = 1e-7      # 1e-16 m
    m = disorder.load_sheet(sheets.Sheet("synthetic", r), CS_OK)
    assert len(m.bg_regions) == 3                                                                       # the well and BOTH barriers: nothing silently dropped


if __name__ == "__main__":
    fails = 0
    for name, f in sorted(globals().items()):
        if name.startswith("test_") and callable(f):
            try: f(); print("PASS", name)
            except Exception as e:
                fails += 1; print("FAIL", name, type(e).__name__, e)
    sys.exit(1 if fails else 0)
