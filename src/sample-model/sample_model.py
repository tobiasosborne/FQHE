"""sample-model: FROZEN sample models — bind by construction instead of guarding (advisor, 2026-12-07).

    import sys; sys.path.insert(0, "src/sample-model"); import sample_model as sm
    fm  = sm.build("data/samples/csathy-711/sheet.toml", request, name="central")   # explicit COMPLETE hypotheses; raises on anything missing
    cal = sm.calibrate(fm, fitted_to="mu_B0_m2_per_Vs", gate_attestation="...")      # frozen -> frozen; refuses any other quantity
    sm.write(cal, "runs/sample-model/csathy-711/central-born-calibrated.json")
    fm2 = sm.load(path)                    # THE loader for stages: verifies format, hash, unit keys; no other argument
    out = sm.forward(fm2)                  # dis-donors-2 Born/RPA forward model of exactly the file's mechanisms; stamps the hash
    var = sm.scale_background(cal, 2.0)    # n_bg x 2 as a separate frozen model with its own hash

File format (language-neutral; any JSON reader parses it):
    line 1:  {"format":"fqhe-sample-model","version":1,"sha256":"<64 hex>","model":
    then:    the body, canonical JSON (sorted keys, indent 1, UTF-8, no NaN/inf), followed by "\n}\n".
The sha256 is over the exact UTF-8 bytes of the body.  A reader in any language verifies it without re-serialising.

Rules: there is ONE writer (`_freeze`, used by build / calibrate / scale_background) and ONE reader (`load` -> `_from_bytes`); a model
built in memory passes through the same bytes and the same validation as a file.  Every quantity is SI with its unit in the key name
(closed registry `registry.json`); nothing is defaulted; a calibrated density exists only inside the model it was fitted in.
`src/dis-donors/dis_donors.py` is imported read-only and is the forward model.
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
import re
import sys
import tomllib
from dataclasses import dataclass, replace
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for p in (HERE, ROOT / "src/gt-sheets", ROOT / "src/dis-donors"):
    if str(p) not in sys.path: sys.path.insert(0, str(p))
import sheets                       # noqa: E402  (gt-sheets reader: validates the sheet)
import dis_donors as dd             # noqa: E402  (forward model, read-only)

REGISTRY = json.loads((HERE / "registry.json").read_text(encoding="utf-8"))
FORMAT, VERSION = REGISTRY["format"], REGISTRY["version"]
DD_PATH = ROOT / "src/dis-donors/dis_donors.py"
_HEADER = re.compile(rb'\A\{"format":"fqhe-sample-model","version":1,"sha256":"([0-9a-f]{64})","model":')
_TRAILER = b"\n}\n"


class FrozenModelError(ValueError):
    """Not a frozen sample-model file, a tampered one (hash mismatch), or one that violates the format."""


class RequestError(ValueError):
    """A build request is incomplete, names an unknown slot or hypothesis, or a value the sheet does not declare."""


class CalibrationRefused(ValueError):
    """A calibration request that the contract does not allow (other quantity, non-pending parent, ...)."""


class StaleForwardModel(RuntimeError):
    """The model's background density was fitted with a different version of the forward-model code."""


def sha256_file(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _rel(path) -> str:
    p = Path(path).resolve()
    try: return str(p.relative_to(ROOT))
    except ValueError: return str(p)


# ============================================================================ the frozen object, the writer and the reader
@dataclass(frozen=True)
class FrozenModel:
    sha256: str
    raw: bytes            # the exact file bytes

    @property
    def body(self) -> dict:
        """A fresh (deep) copy of the parsed body; mutating it changes nothing."""
        return json.loads(self.raw[len(_header(self.sha256)):-len(_TRAILER)].decode("utf-8"))

    def q(self, key) -> float:
        """SI value of a registered quantity (raises KeyError if the model does not carry it)."""
        if key not in REGISTRY["quantities"]: raise KeyError(f"{key!r} is not a registered quantity key")
        return self.body["quantities"][key]["value"]

    @property
    def sample(self): return self.body["sample"]

    @property
    def name(self): return self.body["name"]

    @property
    def background_state(self): return self.body["model"]["background_state"]

    @property
    def mechanisms(self): return tuple(self.body["model"]["mechanisms"])

    def stamp(self) -> dict:
        """What every stage output carries."""
        return {"sample_model_sha256": self.sha256, "sample": self.sample, "sample_model_name": self.name,
                "background_state": self.background_state}


def _header(h: str) -> bytes:
    return b'{"format":"fqhe-sample-model","version":1,"sha256":"' + h.encode() + b'","model":'


def _canonical(body: dict) -> bytes:
    return json.dumps(body, sort_keys=True, indent=1, ensure_ascii=False, allow_nan=False).encode("utf-8")


def _freeze(body: dict) -> FrozenModel:
    """THE writer: canonical bytes + hash, then straight through the reader's own validation."""
    b = _canonical(body)
    h = hashlib.sha256(b).hexdigest()
    return _from_bytes(_header(h) + b + _TRAILER, where="<in memory>")


def _no_const(tok):
    raise FrozenModelError(f"non-finite number {tok} in a frozen model")


def _from_bytes(raw: bytes, where: str) -> FrozenModel:
    """THE reader: format line, hash over the body bytes, canonical form, then the full validation."""
    m = _HEADER.match(raw)
    if m is None or not raw.endswith(_TRAILER):
        raise FrozenModelError(f"{where}: not a frozen sample-model file (expected first bytes "
                               f'{{"format":"fqhe-sample-model","version":1,"sha256":"...","model": and the trailer "\\n}}\\n")')
    stored = m.group(1).decode()
    body_bytes = raw[m.end():-len(_TRAILER)]
    actual = hashlib.sha256(body_bytes).hexdigest()
    if actual != stored:
        raise FrozenModelError(f"{where}: content hash mismatch (stored {stored}, body {actual}): the file was modified after it was frozen")
    try:
        body = json.loads(body_bytes.decode("utf-8"), parse_constant=_no_const)
    except (UnicodeDecodeError, json.JSONDecodeError) as e:
        raise FrozenModelError(f"{where}: body is not JSON ({e})") from None
    if _canonical(body) != body_bytes:
        raise FrozenModelError(f"{where}: body is not in canonical form (written by something other than sample_model._freeze)")
    _validate(body, where)
    return FrozenModel(stored, raw)


def load(path) -> FrozenModel:
    """The ONLY way a stage reads a sample.  No options: a variant is a different file."""
    p = Path(path)
    return _from_bytes(p.read_bytes(), where=str(p))


def write(fm: FrozenModel, path, overwrite=False) -> Path:
    """Write the frozen bytes.  An existing file with different content is refused unless overwrite=True."""
    if not isinstance(fm, FrozenModel): raise TypeError("write() takes a FrozenModel")
    p = Path(path)
    if p.exists() and p.read_bytes() != fm.raw and not overwrite:
        raise FileExistsError(f"{p} exists with different content (a different model); refusing to overwrite")
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(fm.raw)
    return p


# ============================================================================ validation (shared by every path)
_TOP = {"format", "version", "sample", "name", "provenance", "hypotheses", "quantities", "model", "calibration", "lineage",
        "bound_to_forward_code"}
_QFIELDS = {"value", "unit", "status", "source"}
_QOPT = {"hypothesis", "note"}
_HFIELDS = {"origin", "statement", "basis", "error", "independent_of_stated_mobility"}
_MODEL = {"envelope", "donor_statistics", "donor_reduction", "background_geometry", "approximation", "roughness",
          "mechanisms", "mechanisms_excluded", "background_state"}
_CALFIELDS = {"fitted_to", "target_value_m2_per_Vs", "target_source", "mechanisms_included", "mechanisms_excluded",
              "excluded_absorbed_into_n_bg", "approximation", "approximation_status", "forward_code", "gate_attestation",
              "parent_sha256", "mu_reproduced_m2_per_Vs", "relative_residual", "dis_donors_entry"}


def _fail(where, msg):
    raise FrozenModelError(f"{where}: {msg}")


def _str(v):
    return isinstance(v, str) and v.strip() != ""


def _num(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def _unit_of_key(key):
    for suf in sorted(REGISTRY["unit_suffixes"], key=len, reverse=True):      # longest suffix first (J_per_m before m)
        if key.endswith("_" + suf): return REGISTRY["unit_suffixes"][suf]
    return None


def _validate(b: dict, where: str):
    if not isinstance(b, dict): _fail(where, "body is not an object")
    if set(b) != _TOP: _fail(where, f"top-level keys must be exactly {sorted(_TOP)} (missing {sorted(_TOP - set(b))}, extra {sorted(set(b) - _TOP)})")
    if b["format"] != FORMAT or b["version"] != VERSION: _fail(where, f"format/version must be {FORMAT}/{VERSION}")
    for k in ("sample", "name"):
        if not _str(b[k]): _fail(where, f"{k} must be a nonblank string")
    hyps = b["hypotheses"]
    if not isinstance(hyps, dict) or not hyps: _fail(where, "hypotheses must be a nonempty object")
    for hid, h in hyps.items():
        if not hid.startswith("H_"): _fail(where, f"hypothesis id {hid!r} must start with H_")
        if not isinstance(h, dict) or set(h) != _HFIELDS: _fail(where, f"hypothesis {hid} must have exactly {sorted(_HFIELDS)}")
        if h["origin"] not in ("sheet", "request", "derived"): _fail(where, f"hypothesis {hid}: origin {h['origin']!r}")
        if not (_str(h["statement"]) and _str(h["error"]) and isinstance(h["basis"], list) and h["basis"] and all(_str(x) for x in h["basis"])):
            _fail(where, f"hypothesis {hid}: statement, error and a nonempty basis are required")
        if not isinstance(h["independent_of_stated_mobility"], bool): _fail(where, f"hypothesis {hid}: independent_of_stated_mobility must be a boolean")
    used_h = set()
    # -------- quantities: closed key registry, unit in the key name, SI
    qs = b["quantities"]
    if not isinstance(qs, dict): _fail(where, "quantities must be an object")
    for key, e in qs.items():
        if key not in REGISTRY["quantities"]:
            _fail(where, f"quantity key {key!r} is not registered (registry.json); keys carry their SI unit, e.g. n_bg_GaAs_per_m3")
        unit = _unit_of_key(key)
        if not isinstance(e, dict) or not (_QFIELDS <= set(e) <= _QFIELDS | _QOPT):
            _fail(where, f"quantity {key}: fields must be {sorted(_QFIELDS)} plus optional {sorted(_QOPT)}")
        if e["unit"] != unit: _fail(where, f"quantity {key}: unit {e['unit']!r} does not match its key (expected {unit!r})")
        if not _num(e["value"]): _fail(where, f"quantity {key}: value {e['value']!r} is not a finite number")
        if e["status"] not in REGISTRY["statuses"]: _fail(where, f"quantity {key}: status {e['status']!r} not in {REGISTRY['statuses']}")
        if not _str(e["source"]): _fail(where, f"quantity {key}: source is required")
        if e["status"] in ("modelled", "calibrated"):
            if e.get("hypothesis") not in hyps and e["status"] == "modelled":
                _fail(where, f"quantity {key}: a modelled value must name a hypothesis of this file")
        if "hypothesis" in e:
            if e["hypothesis"] not in hyps: _fail(where, f"quantity {key}: hypothesis {e['hypothesis']!r} is not in this file")
            used_h.add(e["hypothesis"])
        positive = key not in REGISTRY["background_keys"]
        if e["value"] < 0 or (positive and e["value"] == 0): _fail(where, f"quantity {key}: unphysical value {e['value']!r}")
    for key in REGISTRY["always_required"]:
        if key not in qs: _fail(where, f"required quantity {key} missing")
    # -------- model choices
    mo = b["model"]
    if not isinstance(mo, dict) or set(mo) != _MODEL: _fail(where, f"model must have exactly {sorted(_MODEL)}")
    for slot, allowed in REGISTRY["choices"].items():
        c = mo[slot]
        if not isinstance(c, dict) or set(c) != {"value", "hypothesis"}: _fail(where, f"model.{slot} must be {{value, hypothesis}}")
        if c["value"] not in allowed: _fail(where, f"model.{slot} = {c['value']!r} not in {allowed}")
        if c["hypothesis"] not in hyps: _fail(where, f"model.{slot}: hypothesis {c['hypothesis']!r} not in this file")
        used_h.add(c["hypothesis"])
    mech, excl = mo["mechanisms"], mo["mechanisms_excluded"]
    allm = REGISTRY["mechanisms"]
    if not (isinstance(mech, list) and isinstance(excl, list)): _fail(where, "mechanisms lists must be arrays")
    if mech != [m for m in allm if m in mech] or excl != [m for m in allm if m in excl] or set(mech) | set(excl) != set(allm) or set(mech) & set(excl):
        _fail(where, f"mechanisms {mech} / excluded {excl} must partition {allm} (in registry order)")
    if "remote" not in mech or "background" not in mech: _fail(where, "remote and background are always modelled")
    rough_in = mo["roughness"]["value"] == "included"
    if rough_in != ("roughness" in mech): _fail(where, "model.roughness and the mechanism list disagree")
    for key in REGISTRY["roughness_keys"]:
        if (key in qs) != rough_in: _fail(where, f"quantity {key} must be present exactly when roughness is included")
    # -------- background state
    st = mo["background_state"]
    if st not in REGISTRY["background_states"]: _fail(where, f"background_state {st!r}")
    has_bg = [k in qs for k in REGISTRY["background_keys"]]
    if st == "pending_calibration":
        if any(has_bg): _fail(where, "a model pending calibration carries no background density")
        if b["calibration"] is not None: _fail(where, "a model pending calibration has no calibration block")
    else:
        if not all(has_bg): _fail(where, f"background_state {st} needs both {REGISTRY['background_keys']}")
        g, a = qs["n_bg_GaAs_per_m3"], qs["n_bg_AlGaAs_per_m3"]
        if g["status"] != a["status"]: _fail(where, "the two background densities must have the same status")
        want = "calibrated" if st == "calibrated" else "modelled"
        if g["status"] != want: _fail(where, f"background_state {st} needs background status {want}, found {g['status']}")
        if a["value"] != g["value"] * qs["bg_AlGaAs_over_GaAs_dimensionless"]["value"]:
            _fail(where, "n_bg_AlGaAs_per_m3 must equal n_bg_GaAs_per_m3 x bg_AlGaAs_over_GaAs_dimensionless (as written)")
    for k, e in qs.items():
        if e["status"] == "calibrated" and k not in REGISTRY["background_keys"]: _fail(where, f"only the background density can be calibrated ({k})")
    # -------- calibration block
    cal = b["calibration"]
    if st == "calibrated":
        if not isinstance(cal, dict) or set(cal) != _CALFIELDS: _fail(where, f"a calibrated model needs a calibration block with exactly {sorted(_CALFIELDS)}")
        if cal["fitted_to"] not in REGISTRY["calibration_fitted_to"]: _fail(where, f"calibration.fitted_to {cal['fitted_to']!r} is not allowed")
        if "mu_B0_m2_per_Vs" not in qs or qs["mu_B0_m2_per_Vs"]["status"] != "stated": _fail(where, "a calibrated model must carry the stated mobility it was fitted to")
        if cal["target_value_m2_per_Vs"] != qs["mu_B0_m2_per_Vs"]["value"]: _fail(where, "calibration target differs from the stated mobility")
        if cal["mechanisms_included"] != mech or cal["mechanisms_excluded"] != excl: _fail(where, "calibration mechanisms differ from the model's mechanisms")
        if cal["approximation"] != mo["approximation"]["value"]: _fail(where, "calibration approximation differs from the model's")
        if cal["parent_sha256"] != b["lineage"].get("parent_sha256"): _fail(where, "calibration.parent_sha256 differs from lineage")
        if b["bound_to_forward_code"] != cal["forward_code"]: _fail(where, "bound_to_forward_code must equal calibration.forward_code")
    elif st == "modelled" and cal is not None:
        _fail(where, "only a calibrated model has a calibration block")
    # -------- lineage / binding
    lin = b["lineage"]
    if not isinstance(lin, dict) or set(lin) != {"operation", "parent_sha256", "params"}: _fail(where, "lineage must be {operation, parent_sha256, params}")
    if not isinstance(lin["params"], dict): _fail(where, "lineage.params must be an object")
    if lin["operation"] not in REGISTRY["operations"]: _fail(where, f"lineage.operation {lin['operation']!r}")
    if (lin["operation"] == "build") != (lin["parent_sha256"] is None): _fail(where, "only a built model has no parent")
    if lin["operation"] == "calibrate" and st != "calibrated": _fail(where, "a calibrate lineage must give a calibrated model")
    if lin["operation"] == "scale_background" and st != "modelled": _fail(where, "a scaled-background model is modelled")
    bf = b["bound_to_forward_code"]
    if bf is not None and (not isinstance(bf, dict) or set(bf) != {"path", "sha256"}): _fail(where, "bound_to_forward_code must be null or {path, sha256}")
    if st == "pending_calibration" and bf is not None: _fail(where, "a pending model is not bound to forward code")
    if lin["operation"] == "scale_background" and lin["params"].get("parent_background_state") == "calibrated" and bf is None:
        _fail(where, "a variant of a calibrated model stays bound to the calibration's forward code")
    unused = {h for h in set(hyps) - used_h if hyps[h]["origin"] != "derived"}      # a derived (lineage) hypothesis may outlive its use
    if unused: _fail(where, f"hypotheses {sorted(unused)} are recorded but used by no quantity or model choice")


# ============================================================================ the builder
_SLOTS = {"materials", "envelope", "donor_sheet_density_per_cm2", "donor_setback_nm", "donor_statistics", "donor_reduction",
          "background_geometry", "background", "roughness", "mechanisms", "approximation"}
# slot -> (model quantity / input path the named SHEET hypothesis must supply, how its declared content is checked)
_SHEET_SUPPLY = {"donor_sheet_density_per_cm2": ("fills", "structure.donor_sheet_density_per_cm2"),
                 "donor_setback_nm": ("supplies", "donor_distance_from_well_edge_nm"),
                 "donor_statistics": ("supplies", "donor_statistics"),
                 "donor_reduction": ("supplies", "donor_reduction"),
                 "background_geometry": ("supplies", "background_regions")}
_INLINE = {"statement", "basis", "error", "independent_of_stated_mobility"}


def _sheet_hyp_record(h):
    return {"origin": "sheet", "statement": h.statement, "basis": list(h.basis), "error": h.error,
            "independent_of_stated_mobility": bool(h.independent_of_stated_mobility)}


def _hyp(sh, slot, spec, hyps, allow_inline=True):
    """Resolve the hypothesis a slot names: a hypothesis of the sheet, or an inline one given in full (never both)."""
    if not isinstance(spec, dict) or not _str(spec.get("hypothesis")): raise RequestError(f"{slot}: needs a 'hypothesis' id")
    hid = spec["hypothesis"]
    if not hid.startswith("H_"): raise RequestError(f"{slot}: hypothesis id {hid!r} must start with H_")
    inline = spec.get("inline")
    if inline is not None:
        if not allow_inline: raise RequestError(f"{slot}: must name a hypothesis declared by the sheet (no inline hypothesis)")
        if hid in sh.hypotheses: raise RequestError(f"{slot}: inline hypothesis {hid} would shadow the sheet's own {hid}")
        if not isinstance(inline, dict) or set(inline) != _INLINE: raise RequestError(f"{slot}: inline hypothesis needs exactly {sorted(_INLINE)}")
        rec = {"origin": "request", **inline}
        rec["basis"] = list(rec["basis"]) if isinstance(rec["basis"], (list, tuple)) else rec["basis"]
        if not (_str(rec["statement"]) and _str(rec["error"]) and isinstance(rec["basis"], list) and rec["basis"] and all(_str(x) for x in rec["basis"])
                and isinstance(rec["independent_of_stated_mobility"], bool)):
            raise RequestError(f"{slot}: inline hypothesis {hid} needs nonblank statement, error, a nonempty basis and a boolean independence flag")
        if hid in hyps and hyps[hid] != rec: raise RequestError(f"{slot}: inline hypothesis {hid} given twice with different content")
        hyps[hid] = rec
        return None
    if hid not in sh.hypotheses: raise RequestError(f"{slot}: {hid} is not a hypothesis of the sheet {sh.path}")
    h = sh.hypothesis(hid)
    if h.entry_kind != "hypothesis": raise RequestError(f"{slot}: {hid} is a {h.entry_kind} sheet entry; calibrated numbers live only in frozen models")
    if slot in _SHEET_SUPPLY:
        how, what = _SHEET_SUPPLY[slot]
        have = h.fills if how == "fills" else h.supplies
        if what not in have: raise RequestError(f"{slot}: sheet hypothesis {hid} does not {how[:-1] if how.endswith('s') else how} {what!r}")
    hyps[hid] = _sheet_hyp_record(h)
    return h


def _member(slot, hid, value, h):
    """value must EXACTLY equal a declared scan value (or the single value) of sheet hypothesis h."""
    if not _num(value): raise RequestError(f"{slot}: value {value!r} is not a finite number")
    scan = list(h.scan) if h.scan is not None else [h.value]
    if not any(isinstance(s, (int, float)) and float(s) == float(value) for s in scan):
        raise RequestError(f"{slot}: {value!r} is not a declared value of {hid} (declared {scan}); exact equality is required")
    return float(value)


# unit conversions to SI: the ONLY place a non-SI number becomes an SI one.  Division by an exact power of ten gives the correctly
# rounded SI value (200 nm -> 2e-07, not 2.0000000000000002e-07 as from multiplying by the inexact 1e-9).
TO_SI = {"per_cm2": lambda v: v * 1e4, "per_cm3": lambda v: v * 1e6, "nm": lambda v: v / 1e9, "mK": lambda v: v / 1e3,
         "cm2_per_Vs": lambda v: v / 1e4, "meV_per_nm": lambda v: v * dd.MEV_J * 1e9}


def _q(value, unit_key, status, source, hypothesis=None, note=None):
    e = {"value": float(value), "unit": _unit_of_key(unit_key), "status": status, "source": source}
    if hypothesis is not None: e["hypothesis"] = hypothesis
    if note is not None: e["note"] = note
    return e


def _material(mat_raw, name, mat_path):
    c = mat_raw.get("constants", {}).get(name)
    if c is None: raise RequestError(f"materials: constant {name!r} not in {mat_path}")
    if not _num(c.get("value")): raise RequestError(f"materials: constant {name!r} has no numeric value")
    return float(c["value"]), f"{_rel(mat_path)} [constants.{name}] ({c.get('source', '?')}; {c.get('location', '?')})"


def build(sheet_path, request: dict, *, name: str, materials_path=ROOT / "data/materials/gaas.toml") -> FrozenModel:
    """Sheet + an explicit, COMPLETE set of hypotheses -> a frozen model.  Every slot of the request is required; nothing is defaulted.

    request slots (all required, no others):
      materials                    {"m_star": <gaas.toml constant>, "epsilon_r": <gaas.toml constant>}
      envelope                     {"hypothesis": id, "value": "infinite_square_well"}
      donor_sheet_density_per_cm2  {"hypothesis": id, "value": <declared scan value>}
      donor_setback_nm             {"hypothesis": id, "value": <declared scan value, or the sheet's calculated distance>}
      donor_statistics             {"hypothesis": id, "value": "uncorrelated"}
      donor_reduction              {"hypothesis": id, "value": "single_effective_sheet"}
      background_geometry          {"hypothesis": id, "value": "well_slab_plus_barrier_slabs_both_sides", "barrier_depth_each_side_nm": x}
      background                   {"mode": "calibrate", "ratio_hypothesis": id, "AlGaAs_over_GaAs": r}
                                or {"mode": "declared_pair", "GaAs": {"hypothesis": id, "value_per_cm3": x}, "AlGaAs": {"hypothesis": id, "value_per_cm3": y}}
      roughness                    {"hypothesis": id, "value": "omitted"} or {"hypothesis": id, "value": "included", "rms_height_nm": .., "correlation_length_nm": .., "coupling_meV_per_nm": ..}
      mechanisms                   ["remote", "background"] or ["remote", "background", "roughness"]  (must agree with `roughness`)
      approximation                {"hypothesis": id, "value": "born_rpa_T0_no_local_field"}
    A slot's hypothesis is either declared by the sheet (its declared content must match the value) or given inline in full under
    "inline": {statement, basis, error, independent_of_stated_mobility} with an id the sheet does not use.  Background densities can
    come only from the sheet's declared pairs, or be left to `calibrate`.
    """
    if not isinstance(request, dict): raise RequestError("request must be a dict")
    missing, extra = _SLOTS - set(request), set(request) - _SLOTS
    if missing or extra: raise RequestError(f"request slots: missing {sorted(missing)}, unknown {sorted(extra)}; every slot is required")
    if not _str(name): raise RequestError("name is required")
    sh = sheets.load(sheet_path)
    not_read = sorted(sh.calibrated)       # retired path: calibrated sheet entries are never read (a slot naming one raises in _hyp)
    mat_raw = tomllib.loads(Path(materials_path).read_text(encoding="utf-8"))
    hyps: dict = {}; qs: dict = {}; model: dict = {}
    sample = sh.identity["name"]

    # ---- stated inputs (never hypotheses)
    def stated(path, key, unit):
        rec = sh.input_record(path)          # raises NotStated
        if not _num(rec.value): raise RequestError(f"{path} is not a number")
        qs[key] = _q(TO_SI[unit](rec.value), key, "stated", f"{_rel(sh.path)} inputs.{path}: {rec.source}")
    for path, key, unit in (("electrons.n_per_cm2", "n_e_per_m2", "per_cm2"), ("structure.well_width_nm", "well_width_m", "nm"),
                            ("measurement.temperature_mK", "temperature_K", "mK")):
        try: stated(path, key, unit)
        except sheets.NotStated: raise RequestError(f"{sample}: {path} is not stated; this builder has no slot for a hypothesis on it") from None
    qs["temperature_K"]["note"] = "carried for later stages; the dis-donors Born/RPA forward model screens at T = 0"
    if "electrons.mobility_cm2_per_Vs" in sh.inputs:
        stated("electrons.mobility_cm2_per_Vs", "mu_B0_m2_per_Vs", "cm2_per_Vs")
        qs["mu_B0_m2_per_Vs"]["note"] = "comparison value; if the model is calibrated it is the fitted-to quantity and no longer a check"

    # ---- materials
    m = request["materials"]
    if not isinstance(m, dict) or set(m) != {"m_star", "epsilon_r"}: raise RequestError("materials: exactly {m_star, epsilon_r} constant names")
    v, src = _material(mat_raw, m["m_star"], materials_path); qs["m_star_over_m_e_dimensionless"] = _q(v, "m_star_over_m_e_dimensionless", "stated", src)
    v, src = _material(mat_raw, m["epsilon_r"], materials_path); qs["epsilon_r_dimensionless"] = _q(v, "epsilon_r_dimensionless", "stated", src)

    # ---- choice slots checked against the sheet's declared content
    def choice(slot, check):
        spec = request[slot]
        if not isinstance(spec, dict): raise RequestError(f"{slot}: must be an object")
        allowed = REGISTRY["choices"][slot]
        if spec.get("value") not in allowed: raise RequestError(f"{slot}: value {spec.get('value')!r} not in {allowed}")
        h = _hyp(sh, slot, spec, hyps)
        if h is not None and not check(h, spec["value"]):
            raise RequestError(f"{slot}: sheet hypothesis {spec['hypothesis']} does not declare {spec['value']!r}")
        model[slot] = {"value": spec["value"], "hypothesis": spec["hypothesis"]}
        return spec, h

    def exact_keys(slot, keys):
        if set(request[slot]) - {"hypothesis", "value", "inline"} != set(keys):
            raise RequestError(f"{slot}: fields must be hypothesis, value, [inline] and exactly {sorted(keys)}")

    exact_keys("envelope", []); exact_keys("donor_statistics", []); exact_keys("donor_reduction", []); exact_keys("approximation", [])
    choice("envelope", lambda h, v: isinstance(h.value, str) and h.value.startswith("infinite square well"))
    choice("donor_statistics", lambda h, v: h.params.get("model") == v)
    choice("donor_reduction", lambda h, v: h.params.get("reduction") == v)
    choice("approximation", lambda h, v: False)          # the sheets declare no forward approximation: give it inline
    exact_keys("background_geometry", ["barrier_depth_each_side_nm"])
    spec, h = choice("background_geometry", lambda h, v: h.params.get("pairing") == "by_index")
    depth = spec["barrier_depth_each_side_nm"]
    if not _num(depth) or depth <= 0: raise RequestError(f"background_geometry: barrier depth {depth!r} must be finite and > 0")
    if h is not None and float(h.params.get("barrier_depth_nm", float("nan"))) != float(depth):
        raise RequestError(f"background_geometry: {spec['hypothesis']} declares barrier depth {h.params.get('barrier_depth_nm')!r} nm, not {depth!r}")
    qs["barrier_depth_each_side_m"] = _q(TO_SI["nm"](depth), "barrier_depth_each_side_m", "modelled", f"{spec['hypothesis']} (barrier slab depth {depth!r} nm on each side)", spec["hypothesis"])

    # ---- donor sheet and setback (numbers: exact members of the declared scan)
    for slot, key, unit in (("donor_sheet_density_per_cm2", "n_d_total_per_m2", "per_cm2"), ("donor_setback_nm", "d_s_well_edge_to_donor_sheet_m", "nm")):
        spec = request[slot]
        if not isinstance(spec, dict) or set(spec) - {"inline"} != {"hypothesis", "value"}: raise RequestError(f"{slot}: exactly {{hypothesis, value}}")
        h = _hyp(sh, slot, spec, hyps, allow_inline=False)
        if h.uses_calculated:
            c = sh.calculated(h.uses_calculated)
            if not _num(spec["value"]) or not math.isclose(float(spec["value"]), c.value, rel_tol=1e-12, abs_tol=0.0):
                raise RequestError(f"{slot}: {spec['hypothesis']} takes the calculated {h.uses_calculated} = {c.value!r}; {spec['value']!r} differs")
            val, src = c.value, f"{spec['hypothesis']}: calculated.{h.uses_calculated} = {c.value!r} ({c.reference_plane})"
        else:
            val = _member(slot, spec["hypothesis"], spec["value"], h)
            src = f"{spec['hypothesis']}: declared value {val!r} (declared {list(h.scan) if h.scan is not None else [h.value]})"
        qs[key] = _q(TO_SI[unit](val), key, "modelled", src, spec["hypothesis"])

    # ---- background
    bg = request["background"]
    if not isinstance(bg, dict) or bg.get("mode") not in ("calibrate", "declared_pair"): raise RequestError("background: mode must be 'calibrate' or 'declared_pair'")
    gname = aname = None
    if bg["mode"] == "calibrate":
        if set(bg) != {"mode", "AlGaAs_over_GaAs"}: raise RequestError("background (calibrate): exactly {mode, AlGaAs_over_GaAs}")
        rs_ = bg["AlGaAs_over_GaAs"]
        if not isinstance(rs_, dict) or set(rs_) - {"inline"} != {"hypothesis", "value"}: raise RequestError("background.AlGaAs_over_GaAs: exactly {hypothesis, value, [inline]}")
        r = rs_["value"]
        if not _num(r) or r < 0: raise RequestError(f"background: ratio {r!r} must be finite and >= 0")
        hr = _hyp(sh, "background", rs_, hyps)
        if hr is not None:          # a sheet hypothesis: it must supply the AlGaAs density and the ratio must hold for every declared pair
            if "background_density_AlGaAs_per_cm3" not in hr.supplies: raise RequestError(f"background: {rs_['hypothesis']} does not supply the AlGaAs density")
            g = sh.supplier_of("background_density_GaAs_per_cm3")
            if g is None or g.entry_kind != "hypothesis": raise RequestError("background: the sheet declares no GaAs background hypothesis to pair the ratio with")
            sg = list(g.scan) if g.scan is not None else [g.value]; sa = list(hr.scan) if hr.scan is not None else [hr.value]
            if len(sg) != len(sa) or any(float(a) != float(x) * float(r) for x, a in zip(sg, sa)):
                raise RequestError(f"background: ratio {r!r} is not the ratio of every declared pair ({list(zip(sg, sa))})")
            src = f"{rs_['hypothesis']}: AlGaAs/GaAs of every declared pair {list(zip(sg, sa))}"
        else:
            src = f"{rs_['hypothesis']} (hypothesis given in the build request): AlGaAs/GaAs = {r!r}"
        qs["bg_AlGaAs_over_GaAs_dimensionless"] = _q(r, "bg_AlGaAs_over_GaAs_dimensionless", "modelled", src, rs_["hypothesis"])
        state = "pending_calibration"
    else:
        if set(bg) != {"mode", "GaAs", "AlGaAs"}: raise RequestError("background (declared_pair): exactly {mode, GaAs, AlGaAs}")
        vals = {}
        for reg, quantity in (("GaAs", "background_density_GaAs_per_cm3"), ("AlGaAs", "background_density_AlGaAs_per_cm3")):
            s = bg[reg]
            if not isinstance(s, dict) or set(s) != {"hypothesis", "value_per_cm3"}: raise RequestError(f"background.{reg}: exactly {{hypothesis, value_per_cm3}}")
            hh = _hyp(sh, "background", {"hypothesis": s["hypothesis"]}, hyps, allow_inline=False)
            if quantity not in hh.supplies: raise RequestError(f"background.{reg}: {s['hypothesis']} does not supply {quantity}")
            vals[reg] = (_member(f"background.{reg}", s["hypothesis"], s["value_per_cm3"], hh), hh, s["hypothesis"])
        (vg, hg, gname), (va, ha, aname) = vals["GaAs"], vals["AlGaAs"]
        sg = list(hg.scan) if hg.scan is not None else [hg.value]; sa = list(ha.scan) if ha.scan is not None else [ha.value]
        ig = [i for i, x in enumerate(sg) if float(x) == vg]; ia = [i for i, x in enumerate(sa) if float(x) == va]
        if len(sg) != len(sa) or not set(ig) & set(ia): raise RequestError(f"background: ({vg}, {va}) is not a declared pair (paired by index: {list(zip(sg, sa))})")
        if vg <= 0: raise RequestError("background: a declared pair with zero GaAs density cannot fix the AlGaAs/GaAs ratio")
        r = va / vg
        qs["bg_AlGaAs_over_GaAs_dimensionless"] = _q(r, "bg_AlGaAs_over_GaAs_dimensionless", "modelled", f"{gname}, {aname}: ratio of the chosen declared pair", aname)
        g_si = TO_SI["per_cm3"](vg)
        qs["n_bg_GaAs_per_m3"] = _q(g_si, "n_bg_GaAs_per_m3", "modelled", f"{gname}: declared value {vg!r} cm^-3", gname)
        qs["n_bg_AlGaAs_per_m3"] = _q(g_si * r, "n_bg_AlGaAs_per_m3", "modelled", f"{aname}: declared value {va!r} cm^-3 (= GaAs x ratio as written)", aname)
        state = "modelled"

    # ---- roughness and mechanisms
    rs = request["roughness"]
    if not isinstance(rs, dict): raise RequestError("roughness: must be an object")
    if rs.get("value") == "included":
        rk = {"rms_height_nm": ("roughness_rms_height_m", "nm"), "correlation_length_nm": ("roughness_correlation_length_m", "nm"),
              "coupling_meV_per_nm": ("roughness_coupling_J_per_m", "meV_per_nm")}
        exact_keys("roughness", list(rk))
        spec, h = choice("roughness", lambda h, v: False)      # no sheet declares roughness parameters: inline only
        for k, (key, f) in rk.items():
            if not _num(spec[k]) or spec[k] <= 0: raise RequestError(f"roughness.{k} = {spec[k]!r} must be finite and > 0")
            qs[key] = _q(TO_SI[f](spec[k]), key, "modelled", f"{spec['hypothesis']}: {k} = {spec[k]!r}", spec["hypothesis"])
    else:
        exact_keys("roughness", [])
        choice("roughness", lambda h, v: h.value == "omitted")
    mech = request["mechanisms"]
    want = ["remote", "background"] + (["roughness"] if model["roughness"]["value"] == "included" else [])
    if mech != want: raise RequestError(f"mechanisms {mech!r} disagree with the roughness slot (expected exactly {want})")
    model["mechanisms"] = list(mech)
    model["mechanisms_excluded"] = [x for x in REGISTRY["mechanisms"] if x not in mech]
    model["background_state"] = state

    body = {"format": FORMAT, "version": VERSION, "sample": sample, "name": name,
            "provenance": {"sheet": {"path": _rel(sh.path), "sha256": sha256_file(sh.path)},
                           "materials": {"path": _rel(materials_path), "sha256": sha256_file(materials_path)},
                           "builder": "src/sample-model/sample_model.py build()",
                           "sheet_calibrated_entries_not_read": not_read,
                           "units": "SI; the unit of every quantity is the suffix of its key (src/sample-model/registry.json)"},
            "hypotheses": hyps, "quantities": qs, "model": model, "calibration": None,
            "lineage": {"operation": "build", "parent_sha256": None, "params": {}}, "bound_to_forward_code": None}
    return _freeze(body)


# ============================================================================ the forward model (dis-donors-2, read-only)
def _forward_code():
    return {"path": _rel(DD_PATH), "sha256": sha256_file(DD_PATH)}


def _dd_inputs(body):
    """dis-donors Sheet + materials dict from a body, and nothing else (the file is the only description of the sample)."""
    q = {k: e["value"] for k, e in body["quantities"].items()}
    mat = dict(m_star=q["m_star_over_m_e_dimensionless"] * dd.ME, m_star_over_me=q["m_star_over_m_e_dimensionless"],
               epsilon_r=q["epsilon_r_dimensionless"], g_star=None, source="sample-model frozen file")
    w = q["well_width_m"]
    rough = {}
    if "roughness" in body["model"]["mechanisms"]:
        rough = dict(delta=q["roughness_rms_height_m"], lam=q["roughness_correlation_length_m"],
                     coupling_meV_nm=q["roughness_coupling_J_per_m"] * 1e-9 / dd.MEV_J,
                     roughness_provenance=body["model"]["roughness"]["hypothesis"])
    mu = q.get("mu_B0_m2_per_Vs")
    s = dd.Sheet(name=body["sample"], n=q["n_e_per_m2"], d_s=q["d_s_well_edge_to_donor_sheet_m"], n_d=q["n_d_total_per_m2"],
                 n_bg=q.get("n_bg_GaAs_per_m3"), bg_slab=(0.0, w), temperature_K=q["temperature_K"],
                 subband_type="square-well", width=w, corr_model="uncorrelated",
                 measured_mu_cm2Vs=None if mu is None else mu * 1e4,
                 bg_barriers=(q["barrier_depth_each_side_m"], q["bg_AlGaAs_over_GaAs_dimensionless"]), **rough)
    return s, mat


def _dd_mechanisms(res):
    return [m for m in REGISTRY["mechanisms"] if m in res]


def _usable(fm, what):
    if not isinstance(fm, FrozenModel): raise TypeError(f"{what}() takes a FrozenModel (from load/build/calibrate/scale_background)")
    body = fm.body
    if body["model"]["background_state"] == "pending_calibration":
        raise FrozenModelError(f"{fm.name} ({fm.sha256[:12]}): background density pending calibration; calibrate() it first")
    bound = body["bound_to_forward_code"]
    if bound is not None and bound != _forward_code():
        raise StaleForwardModel(f"{fm.name}: background fitted with {bound}, current forward code {_forward_code()}; re-calibrate")
    return body


def dis_donors_inputs(fm: FrozenModel):
    """(dis_donors.Sheet, materials dict) for a stage that needs other dis-donors functions (e.g. dd.realise for a potential).
    Same refusals as forward(); the Sheet is built from the file alone.  The stage stamps fm.stamp() into its outputs."""
    body = _usable(fm, "dis_donors_inputs")
    return _dd_inputs(body)


def forward(fm: FrozenModel) -> dict:
    """Born/RPA (T = 0) zero-field lifetimes of exactly the mechanisms the file lists; refuses a model pending calibration and a
    model whose background was fitted with a different dis-donors code.  The output carries the model's hash."""
    body = _usable(fm, "forward")
    s, mat = _dd_inputs(body)
    res = dd.all_lifetimes(s, mat)
    got = _dd_mechanisms(res)
    if got != body["model"]["mechanisms"]:       # cannot happen by construction; kept as an assertion of it
        raise AssertionError(f"forward computed {got}, model lists {body['model']['mechanisms']}")
    tot = res["total"]
    out = {"mu_m2_per_Vs": float(tot["mu_cm2Vs"] / 1e4), "tau_t_s": float(tot["tau_t"]), "tau_q_s": float(tot["tau_q"]),
           "per_mechanism": {m: {"mu_m2_per_Vs": float(res[m]["mu_cm2Vs"] / 1e4), "tau_t_s": float(res[m]["tau_t"]), "tau_q_s": float(res[m]["tau_q"])} for m in got},
           "approximation": body["model"]["approximation"]["value"], "forward_code": _forward_code(), **fm.stamp()}
    return out


# ============================================================================ calibration: frozen -> frozen
def calibrate(parent: FrozenModel, *, fitted_to: str, gate_attestation: str, name: str | None = None) -> FrozenModel:
    """Fit the background density of a model PENDING calibration to its stated zero-field mobility through dis-donors-2's
    `calibrate_background`; return the calibrated frozen model (new hash, parent hash recorded).  Only `fitted_to = "mu_B0_m2_per_Vs"`
    is accepted.  `gate_attestation` names the ruling that opens the calibration gate (dis-donors requires it)."""
    if not isinstance(parent, FrozenModel): raise CalibrationRefused("calibrate() takes a FrozenModel")
    if not isinstance(fitted_to, str) or fitted_to not in REGISTRY["calibration_fitted_to"]:
        raise CalibrationRefused(f"calibration against {fitted_to!r} is refused: only {REGISTRY['calibration_fitted_to']} (mu(B = 0)) is allowed")
    if not _str(gate_attestation): raise CalibrationRefused("gate_attestation (the ruling that opens the calibration gate) is required")
    body = parent.body
    if body["model"]["background_state"] != "pending_calibration":
        raise CalibrationRefused(f"{parent.name}: background_state is {body['model']['background_state']!r}; only a model pending calibration can be calibrated")
    if "mu_B0_m2_per_Vs" not in body["quantities"]: raise CalibrationRefused(f"{parent.name}: the sheet states no zero-field mobility")
    approx = body["model"]["approximation"]["value"]
    if approx != "born_rpa_T0_no_local_field": raise CalibrationRefused(f"approximation {approx!r} has no calibration path")
    s, mat = _dd_inputs(body)
    mu_e = body["quantities"]["mu_B0_m2_per_Vs"]
    mu_cm2 = mu_e["value"] * 1e4
    fixed = dd.all_lifetimes(replace(s, n_bg=0.0), mat)
    excludes = fixed["total"]["excludes"]
    excl_names = [x.split(" ")[0] for x in excludes]
    if excl_names != body["model"]["mechanisms_excluded"] or _dd_mechanisms(fixed) != body["model"]["mechanisms"]:
        raise CalibrationRefused(f"dis-donors model mechanisms {_dd_mechanisms(fixed)} / excluded {excludes} differ from the file's")
    entry = dd.calibrate_background(s, mu_cm2, mat, gate_passed=True, source=mu_e["source"], accept_excluded=excludes)["modelled"]["H_background_calibrated"]
    depth, ratio = s.bg_barriers
    if entry.get("params") != {"barrier_over_well": ratio, "barrier_depth_nm": depth * 1e9} or entry["unit"] != "cm^-3":
        raise AssertionError(f"dis-donors calibration entry does not describe this model: {entry.get('params')}, {entry['unit']}")
    g = TO_SI["per_cm3"](float(entry["value"]))
    hid = "H_background_calibrated"
    if hid in body["hypotheses"]: raise CalibrationRefused(f"{hid} already present")
    body["hypotheses"][hid] = {
        "origin": "derived",
        "statement": (f"The background density (GaAs well; AlGaAs slabs at {ratio!r} x it) is the value for which the dis-donors-2 "
                      f"Born/RPA (T = 0) zero-field mobility of THIS model (mechanisms {body['model']['mechanisms']}) equals the stated "
                      f"mu(B = 0). It is a property of this model (parent {parent.sha256}), not of the sample."),
        "basis": [mu_e["source"], "src/dis-donors/dis_donors.py calibrate_background (dis-donors-2, accepted)", "NORTHSTAR.md, Background impurities (advisor, 2026-12-07)"],
        "error": entry["error"] + " Born approximation for the background scatterers: provisional (xv-mobility, under review).",
        "independent_of_stated_mobility": False}
    src = f"calibrated on mu(B = 0) = {mu_e['value']!r} m^2/(V s) ({mu_e['source']}); parent {parent.sha256}"
    body["quantities"]["n_bg_GaAs_per_m3"] = _q(g, "n_bg_GaAs_per_m3", "calibrated", src, hid)
    body["quantities"]["n_bg_AlGaAs_per_m3"] = _q(g * ratio, "n_bg_AlGaAs_per_m3", "calibrated", src + " x bg_AlGaAs_over_GaAs", hid)
    body["quantities"]["mu_B0_m2_per_Vs"]["note"] = "FITTED-TO quantity of this calibrated model: no longer a check for it"
    body["model"]["background_state"] = "calibrated"
    body["name"] = name or (body["name"] + "-born-calibrated")
    fc = _forward_code()
    body["lineage"] = {"operation": "calibrate", "parent_sha256": parent.sha256, "params": {"fitted_to": fitted_to}}
    body["bound_to_forward_code"] = fc
    # forward evaluation of the calibrated body through the SAME path stages use
    s2, mat2 = _dd_inputs(body)
    mu_fwd = float(dd.all_lifetimes(s2, mat2)["total"]["mu_cm2Vs"] / 1e4)
    body["calibration"] = {
        "fitted_to": fitted_to, "target_value_m2_per_Vs": mu_e["value"], "target_source": mu_e["source"],
        "mechanisms_included": list(body["model"]["mechanisms"]), "mechanisms_excluded": list(body["model"]["mechanisms_excluded"]),
        "excluded_absorbed_into_n_bg": bool(excludes), "approximation": approx,
        "approximation_status": "provisional (Born; xv-mobility finds exact partial waves give mu x1.22-1.26 above Born with in-well background, under review)",
        "forward_code": fc, "gate_attestation": gate_attestation, "parent_sha256": parent.sha256,
        "mu_reproduced_m2_per_Vs": mu_fwd, "relative_residual": mu_fwd / mu_e["value"] - 1.0,
        "dis_donors_entry": {"value_per_cm3": entry["value"], "reasoning": entry["reasoning"]}}
    return _freeze(body)


# ============================================================================ variants
def scale_background(fm: FrozenModel, factor: float, *, name: str | None = None) -> FrozenModel:
    """n_bg (both regions) x factor as a separate frozen model (status modelled; parent hash and factor recorded).  The sensitivity
    test of NORTHSTAR.md: the background density halved and doubled."""
    if not isinstance(fm, FrozenModel): raise TypeError("scale_background() takes a FrozenModel")
    if not _num(factor) or factor <= 0 or factor == 1.0: raise ValueError(f"factor {factor!r} must be finite, > 0 and != 1")
    body = fm.body
    st = body["model"]["background_state"]
    if st == "pending_calibration": raise FrozenModelError("no background density to scale (pending calibration)")
    hid = f"H_nbg_scale_{factor!r}".replace(".", "p")
    if hid in body["hypotheses"]: raise ValueError(f"{hid} already present")
    body["hypotheses"][hid] = {
        "origin": "derived",
        "statement": f"The background density in every region is {factor!r} x the {st} value of parent model {fm.sha256} ({fm.name}).",
        "basis": ["NORTHSTAR.md, Background impurities (advisor, 2026-12-07): sensitivity test with the background density halved and doubled",
                  f"parent model {fm.sha256}"],
        "error": "A sensitivity variant, not a fit: its mobility is not the stated one.",
        "independent_of_stated_mobility": False if st == "calibrated" else all(h["independent_of_stated_mobility"] for h in body["hypotheses"].values())}
    r = body["quantities"]["bg_AlGaAs_over_GaAs_dimensionless"]["value"]
    g = body["quantities"]["n_bg_GaAs_per_m3"]["value"] * factor
    for key, val in (("n_bg_GaAs_per_m3", g), ("n_bg_AlGaAs_per_m3", g * r)):
        old = body["quantities"][key]
        body["quantities"][key] = _q(val, key, "modelled", f"{factor!r} x parent {fm.sha256[:12]} value {old['value']!r} ({old['status']}: {old['source']})", hid)
    if "mu_B0_m2_per_Vs" in body["quantities"]:
        body["quantities"]["mu_B0_m2_per_Vs"]["note"] = ("stated value; the parent model was calibrated on it" if st == "calibrated"
                                                         else body["quantities"]["mu_B0_m2_per_Vs"]["note"])
    body["model"]["background_state"] = "modelled"
    body["calibration"] = None
    body["name"] = name or f"{body['name']}-nbg-x{factor!r}"
    body["lineage"] = {"operation": "scale_background", "parent_sha256": fm.sha256, "params": {"factor": float(factor), "parent_background_state": st}}
    return _freeze(body)
