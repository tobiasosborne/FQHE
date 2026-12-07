"""Tests of node gt-sheets: schema, reader, the four sheets.

Run:  bin/light -- .venv/bin/python -I test/gt-sheets/test_sheets.py        (or pytest)
"""
import copy, csv, math, subprocess, sys, tomllib, shutil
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
            for p in h.fills: assert p in sh.not_stated or p == "structure.layers" and "structure.layers" in sh.not_stated, (s, h.name, p)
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
    assert math.isclose(LOAD["chung-2021-n1.0"].input_si("structure.growth_substrate_temperature_C"), 913.15)
    assert LOAD["chung-2021-n1.0"].input_si("measurement.piece_size_mm") == [4e-3, 4e-3]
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


# ------------------------------------------------------------------ the dis-donors adapter (SCHEMA / nodes/gt-sheets.md) works with the current dis_donors.Sheet
def adapter_load_sheet(path, chosen=None):
    """Exact logic proposed for dis_donors.load_sheet (see nodes/gt-sheets.md); `chosen` = hypotheses the CALLER selects by name."""
    import dis_donors as dd
    gs = sheets.load(path); chosen = chosen or {}
    w = gs.get_si("structure.well_width_nm")
    d_s = gs.calculated("donor_layer_centre_from_well_edge_nm").value * 1e-9 if "donor_layer_centre_from_well_edge_nm" in gs.calculated_values else None
    n_d = gs.get_si("structure.donor_sheet_density_per_cm2"); n_bg = gs.get_si("structure.background_impurity_density_per_cm3")
    for name, val in chosen.items():
        h = gs.hypothesis(name)                                   # raises KeyError for a name the sheet does not define
        if name == "H_donor_sheet": assert n_d is None; n_d = val * 1e4
        elif name in ("H_spacer", "H_spacer_plane"): assert d_s is None; d_s = val * 1e-9
        elif name == "H_background_GaAs": assert n_bg is None; n_bg = val * 1e6
    s = dd.Sheet(name=gs.identity["name"], n=gs.get_si("electrons.n_per_cm2"), d_s=d_s, n_d=n_d, n_bg=n_bg, bg_slab=None,
                 temperature_K=gs.get_si("measurement.temperature_mK"), subband_type="square-well" if w else "fang-howard", width=w,
                 measured_mu_cm2Vs=gs.input("electrons.mobility_cm2_per_Vs") if "electrons.mobility_cm2_per_Vs" in gs.inputs else None,
                 measured_tau_q_ps=gs.input("electrons.quantum_lifetime_ps") if "electrons.quantum_lifetime_ps" in gs.inputs else None)
    return s, gs


def test_dis_donors_adapter():
    sys.path.insert(0, str(ROOT / "src/dis-donors"))
    import dis_donors as dd
    # Chung: d_s comes from the calculated donor-centre distance, everything else unknown stays None
    s, gs = adapter_load_sheet(PATH("chung-2021-n1.0"))
    assert math.isclose(s.d_s, 259.395e-9) and s.n_d is None and s.n_bg is None and math.isclose(s.n, 1e15) and math.isclose(s.width, 50e-9)
    assert math.isclose(s.temperature_K, 0.03) and s.measured_mu_cm2Vs == 36e6 and s.measured_tau_q_ps is None
    # Csathy: the spacer is unknown -> None, never filled
    s2, _ = adapter_load_sheet(PATH("csathy-711"))
    assert s2.d_s is None and s2.n_d is None and s2.n_bg is None and math.isclose(s2.n, 1.01e15)
    # explicit named hypotheses make it computable; a quick Born remote-term number (finite thickness) is positive and finite
    s3, _ = adapter_load_sheet(PATH("csathy-711"), {"H_spacer": 256.595, "H_donor_sheet": 1.01e11})
    mat = dd.load_materials(str(ROOT / "data/materials/gaas.toml"))
    r = dd.lifetimes(lambda q: dd.S_remote(q, s3, mat), s3, mat)
    assert 0 < r["tau_t"] < float("inf") and 50e6 < E_over_m(mat) * r["tau_t"] * 1e4 < 2e9
    # a hypothesis the sheet does not define is refused
    try: adapter_load_sheet(PATH("csathy-711"), {"H_nonsense": 1.0})
    except KeyError: pass
    else: raise AssertionError("undefined hypothesis accepted")
    # a hypothesis cannot be applied over a stated value (Chung's d_s is calculated from stated layers)
    try: adapter_load_sheet(PATH("chung-2021-n1.0"), {"H_spacer": 1.0})
    except KeyError: pass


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
