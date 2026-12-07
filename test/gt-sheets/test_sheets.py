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
    # checks run against a mobility informed by the same family are labelled non-independent
    assert LOAD["csathy-711"].hypothesis("H_background_GaAs").independent_of_stated_mobility is False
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
    for s, sh in LOAD.items():
        raw = RAW(s)
        codes = set(raw["sources"])
        for code, src in raw["sources"].items():
            loc = ROOT / src["local"].split(" (")[0]
            if str(src["local"]).startswith("refs/") and not (ROOT / "refs").exists(): continue
            assert loc.exists(), (s, code, src["local"])
        for rec in sh.inputs.values():
            assert rec.source and rec.source.split()[0].split(":")[0].rstrip(",") in codes, (s, rec.path)
            assert "H_" not in rec.source, (s, rec.path)
        if "structure.layers" not in sh.not_stated:
            for l in sh.layers: assert l["source"].split()[0] in codes, (s, l["name"])
        # every provenance row is accounted for in one of the five kinds
        kinds = {r[1] for r in sh.provenance()}
        assert kinds <= {"input", "not stated", "calculated", "modelled", "trace"}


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
    cs = copy.deepcopy(RAW("csathy-711")); cs["modelled"]["H_donor_sheet"]["fills"] = ["structure.layers"]; sheets.Sheet("synthetic", cs)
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
               params={"barrier_over_well": 2.0},
               calibrated_on={"quantity": "electrons.mobility_cm2_per_Vs", "label": "mu(B=0)", "source": "C21-SI Table S1, row n = 1.00 (mu = 36.0 x 10^6 cm^2/Vs)"},
               statement="SYNTHETIC test entry: background density calibrated on the stated zero-field mobility.", reasoning="synthetic",
               basis=["C22 Sec. V.1, text after Eq. (1) (p. 4)"], error="synthetic", independent_of_stated_mobility=False,
               check={"method": "none: this quantity is the calibration", "against": "none stated", "status": "not possible: calibrated on mu(B=0)", "result": "n/a"})
    ent.update(over); r["modelled"]["H_background_calibrated"] = ent
    for n, h in r["modelled"].items():          # once the mobility is calibrated on, nothing else may be checked against it
        if n != "H_background_calibrated" and h["check"]["against"] == "input:electrons.mobility_cm2_per_Vs":
            h["check"].update(against="none stated", status="not possible: the stated mobility is the calibration of the background density", result="n/a")
    return r


def test_no_sheet_is_calibrated_yet():
    for s, sh in LOAD.items(): assert sh.calibrated == {}, (s, "no value may be calibrated before dis-donors is accepted and xv-mobility agrees")
    for s in SAMPLES: assert not any(h.get("kind") == "calibrated" for h in RAW(s)["modelled"].values())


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
    P = PATH("csathy-711")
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
    m = disorder.load_sheet(PATH("csathy-711"), CS_OK)
    assert [(r[0].split(" [")[0], r[1], r[2], r[3]) for r in m.bg_regions] == [
        ("GaAs well", 1.25e19, 0.0, w), ("AlGaAs barrier front", 2.5e19, -200e-9, 0.0), ("AlGaAs barrier back", 2.5e19, w, w + 200e-9)]
    assert m.provenance["n"]["status"] == "stated" and m.provenance["temperature"]["status"] == "stated"
    assert m.provenance["d_s"]["status"] == "hypothesis" and m.provenance["d_s"]["source"] == "H_spacer"
    assert m.provenance["n_d"]["source"] == "H_donor_sheet" and m.provenance["background"]["value"] == (1.25e13, 2.5e13)
    assert {"H_background_regions", "H_donor_statistics", "H_donor_mirror", "H_roughness_omitted", "H_envelope"} <= set(m.assumptions)
    assert m.sheet.n_bg is None and m.sheet.bg_slab is None and m.sheet.corr_model == "uncorrelated" and m.sheet.measured_mu_cm2Vs == 35.0e6
    assert math.isclose(m.sheet.n, 1.01e15) and math.isclose(m.sheet.n_d, 1.01e15) and math.isclose(m.sheet.temperature_K, 7.6e-3)
    # the model follows the sheet's hypotheses: a different depth, pairing or pair changes the consumer's regions
    r = copy.deepcopy(RAW("csathy-711")); r["modelled"]["H_background_regions"]["params"]["barrier_depth_nm"] = 400.0
    m4 = disorder.load_sheet(sheets.Sheet("synthetic", r), CS_OK)
    assert max(x[3] for x in m4.bg_regions) == w + 400e-9 and len(m4.bg_regions) == 5
    r = copy.deepcopy(RAW("csathy-711")); r["modelled"]["H_background_GaAs"]["scan"] = [3.0e13, 4.0e13]
    m5 = disorder.load_sheet(sheets.Sheet("synthetic", r), {**CS_OK, "H_background_GaAs": 4.0e13})
    assert m5.bg_regions[0][1] == 4.0e19 and m5.bg_regions[1][1] == 2.5e19
    for key, bad in (("pairing", "cross"),):
        r = copy.deepcopy(RAW("csathy-711")); r["modelled"]["H_background_regions"]["params"][key] = bad
        try: disorder.load_sheet(sheets.Sheet("synthetic", r), CS_OK)
        except disorder.UnsupportedSample: pass
        else: raise AssertionError("unsupported pairing accepted")
    r = copy.deepcopy(RAW("csathy-711")); r["modelled"]["H_background_AlGaAs"]["scan"] = [2.0e13]
    try: disorder.spec(sheets.Sheet("synthetic", r))
    except disorder.UnsupportedSample: pass
    else: raise AssertionError("unequal paired scans accepted")


def test_adapter_rejects_unsupported_samples():
    for path in (ROOT / "data/samples/willett-1987/sheet.toml",):
        sheets.load(path)                       # still passes the validator
        try: disorder.load_sheet(path, {})
        except disorder.UnsupportedSample: pass
        else: raise AssertionError("willett-1987 has no disorder hypotheses: must be refused")
    r = copy.deepcopy(RAW("csathy-711")); r["modelled"]["H_donor_statistics"]["params"]["model"] = "suppressed-longwave"
    try: disorder.load_sheet(sheets.Sheet("synthetic", r), CS_OK)
    except disorder.UnsupportedSample: pass
    else: raise AssertionError("correlated donors accepted")
    r = copy.deepcopy(RAW("csathy-711")); r["modelled"]["H_roughness_omitted"]["value"] = "included"
    try: disorder.spec(sheets.Sheet("synthetic", r))
    except disorder.UnsupportedSample: pass
    else: raise AssertionError("roughness hypothesis other than 'omitted' accepted")
    r = copy.deepcopy(RAW("csathy-711")); del r["modelled"]["H_donor_mirror"]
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
    m = disorder.load_sheet(PATH("csathy-711"), CS_OK)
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
    m = disorder.load_sheet(PATH("csathy-711"), CS_OK); s = m.sheet; w = s.width; delta = 1e-9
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
    """mobility_check.py has no background pair of its own: it is driven by disorder.spec, so a changed sheet hypothesis changes the scan."""
    src = (ROOT / "src/gt-sheets/mobility_check.py").read_text()
    assert "BG_LOW" not in src and "BG_HIGH" not in src and "1.25e13" not in src and "200e-9" not in src
    sp = disorder.spec(LOAD["csathy-711"])
    assert sp.bg_pairs == ((1.0e13, 2.0e13), (1.25e13, 2.5e13)) and sp.barrier_depth_nm == 200.0 and sp.distance[1] == [217.395, 256.595, 259.395]
    assert disorder.spec(LOAD["chung-2021-n1.0"]).distance == ("H_donor_plane", None, "donor_layer_centre_from_well_edge_nm")
    csv_rows = [l for l in open(ROOT / "scratch/gt-sheets/mobility_check.csv") if not l.startswith("#")]
    hdr = csv_rows[0].strip().split(","); rows = [dict(zip(hdr, l.strip().split(","))) for l in csv_rows[1:]]
    assert len(rows) == 12 + 4 + 8 and {r["barrier_depth_nm"] for r in rows} == {"200"}
    assert {(float(r["nBI_GaAs"]), float(r["nBI_AlGaAs"])) for r in rows} == set(sp.bg_pairs)



def E_over_m(mat):
    return 1.602176634e-19 / mat["m_star"]


if __name__ == "__main__":
    fails = 0
    for name, f in sorted(globals().items()):
        if name.startswith("test_") and callable(f):
            try: f(); print("PASS", name)
            except Exception as e:
                fails += 1; print("FAIL", name, type(e).__name__, e)
    sys.exit(1 if fails else 0)
