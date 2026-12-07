"""sample-model: FROZEN sample models — bind by construction instead of guarding (advisor, 2026-12-07; revised after round 1).

    import sys; sys.path.insert(0, "src/sample-model"); import sample_model as sm
    fm  = sm.build("data/samples/csathy-711/sheet.toml", request, name="central")   # explicit COMPLETE hypotheses; raises on anything missing
    cal = sm.calibrate(fm, fitted_to="mu_B0_m2_per_Vs", gate_attestation="...")      # frozen -> frozen; refuses any other quantity
    sm.write(cal, "runs/sample-model/csathy-711/central-born-calibrated.json")
    fm2 = sm.load(path)                    # THE loader for stages: format, hash, canonical form, registry, domain, parent binding, physics
    out = sm.forward(fm2)                  # dis-donors-2 Born/RPA forward model of exactly the file's mechanisms; stamps the hash
    var = sm.scale_background(cal, 2.0)    # n_bg x 2 as a separate frozen model with its own hash

File format (language-neutral; any JSON reader parses it):
    line 1:  {"format":"fqhe-sample-model","version":2,"sha256":"<64 hex>","model":
    then:    the body, canonical JSON (sorted keys, indent 1, UTF-8, no NaN/inf, Python float repr), followed by "\n}\n".
The sha256 is over the exact UTF-8 bytes of the body.  Both readers verify it on the bytes and both require the canonical form.

Binding (round 1, major 1).  A derived model (calibrate, scale_background) carries the EXACT body bytes of its parent in
`lineage.parent_body`.  The reader verifies the parent's hash, loads the parent with the full reader (recursively), re-derives
the child from (verified parent, recorded fit) with the same function the writer used, and refuses the file unless the bytes are
identical.  For a calibrated model the reader also re-evaluates the forward model on the file's own inputs and refuses unless it
reproduces the stated mobility (registry `calibration_relative_residual_max`) and the recorded value.

Rules: ONE writer (`_freeze`) and ONE reader (`load` -> `_from_bytes`); a model built in memory passes through the same bytes and
the same validation as a file.  Every quantity is SI with its unit in the key name (closed registry `registry.json`), inside the
registry's domain of validity; nothing is defaulted; a calibrated density exists only inside the model it was fitted in.
`src/dis-donors/dis_donors.py` is imported read-only and is the forward model.
"""
from __future__ import annotations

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
DD_PATH = ROOT / REGISTRY["forward_code_path"]
RESIDUAL_MAX = REGISTRY["calibration_relative_residual_max"]
_HEADER = re.compile(rb'\A\{"format":"fqhe-sample-model","version":' + str(VERSION).encode() + rb',"sha256":"([0-9a-f]{64})","model":')
_TRAILER = b"\n}\n"


class FrozenModelError(ValueError):
    """Not a frozen sample-model file, a tampered one (hash mismatch), or one that violates the format, the domain or the binding."""


class RequestError(ValueError):
    """A build request is incomplete, names an unknown slot or hypothesis, a value the sheet does not declare, or an unsupported unit."""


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
    raw: bytes            # the exact file bytes (immutable)

    @property
    def body_bytes(self) -> bytes:
        return self.raw[len(_header(self.sha256)):-len(_TRAILER)]

    @property
    def body(self) -> dict:
        """A fresh (deep) copy of the parsed body; mutating it changes nothing."""
        return json.loads(self.body_bytes.decode("utf-8"))

    def q(self, key) -> float:
        """SI value of a registered quantity (raises KeyError if the model does not carry it)."""
        if key not in REGISTRY["quantities"]: raise KeyError(f"{key!r} is not a registered quantity key")
        return self.body["quantities"][key]["value"]

    def materials(self) -> dict:
        """Material constants of this model (SI / dimensionless), in the shape stages used to read from gaas.toml."""
        b = self.body["quantities"]
        return {"m_star_over_m_e": b["m_star_over_m_e_dimensionless"]["value"], "epsilon_r": b["epsilon_r_dimensionless"]["value"],
                "g_star": b["g_star_dimensionless"]["value"], "source": f"sample-model {self.sha256}"}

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


def check_stamp(fm: FrozenModel, upstream: dict, what="upstream output"):
    """A stage that reads another stage's output calls this: the output must carry the hash of the model the stage loaded."""
    got = upstream.get("sample_model_sha256") if isinstance(upstream, dict) else None
    if got != fm.sha256:
        raise FrozenModelError(f"{what} was made with sample model {got!r}, not with the loaded {fm.sha256} ({fm.name}); re-run it")


def _header(h: str) -> bytes:
    return b'{"format":"fqhe-sample-model","version":' + str(VERSION).encode() + b',"sha256":"' + h.encode() + b'","model":'


def _canonical(body: dict) -> bytes:
    return json.dumps(body, sort_keys=True, indent=1, ensure_ascii=False, allow_nan=False).encode("utf-8")


def _file_bytes(body_bytes: bytes) -> bytes:
    return _header(hashlib.sha256(body_bytes).hexdigest()) + body_bytes + _TRAILER


def _freeze(body: dict) -> FrozenModel:
    """THE writer: canonical bytes + hash, then straight through the reader's own validation."""
    return _from_bytes(_file_bytes(_canonical(body)), where="<in memory>")


def _no_const(tok):
    raise FrozenModelError(f"non-finite number {tok} in a frozen model")


_VERIFIED_PHYSICS: dict = {}       # (model sha256, forward-code sha256) -> forward mu; filled only after a successful check


def _from_bytes(raw: bytes, where: str) -> FrozenModel:
    """THE reader: format line, hash over the body bytes, canonical form, registry and domain, parent binding, physics."""
    m = _HEADER.match(raw)
    if m is None or not raw.endswith(_TRAILER):
        raise FrozenModelError(f"{where}: not a frozen sample-model file (expected first bytes "
                               f'{{"format":"fqhe-sample-model","version":{VERSION},"sha256":"...","model": and the trailer "\\n}}\\n")')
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
    _verify_lineage(body, where)
    _verify_physics(body, stored, where)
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


# ============================================================================ validation (shared by every path; mirrored in SampleModel.jl)
_TOP = {"format", "version", "sample", "name", "provenance", "hypotheses", "quantities", "model", "calibration", "lineage",
        "bound_to_forward_code"}
_QFIELDS = {"value", "unit", "status", "source"}
_QOPT = {"hypothesis", "note"}
_HFIELDS = {"origin", "statement", "basis", "error", "independent_of_stated_mobility"}
_MODEL = {"well_structure", "envelope", "donor_statistics", "donor_reduction", "background_geometry", "approximation", "roughness",
          "mechanisms", "mechanisms_excluded", "background_state"}
_CALFIELDS = {"fitted_to", "target_value_m2_per_Vs", "target_source", "mechanisms_included", "mechanisms_excluded",
              "excluded_absorbed_into_n_bg", "approximation", "approximation_status", "forward_code", "gate_attestation",
              "parent_sha256", "mu_reproduced_m2_per_Vs", "relative_residual", "inversion"}
_LINFIELDS = {"operation", "parent_sha256", "params", "parent_body"}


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


def in_domain(key, value) -> bool:
    lo, hi = REGISTRY["domain"][key]
    return _num(value) and lo <= value <= hi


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
    # -------- quantities: closed key registry, unit in the key name, SI, inside the declared domain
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
        if not in_domain(key, e["value"]):
            _fail(where, f"quantity {key} = {e['value']!r} is outside the domain of validity {REGISTRY['domain'][key]} (registry.json)")
        if e["status"] not in REGISTRY["statuses"]: _fail(where, f"quantity {key}: status {e['status']!r} not in {REGISTRY['statuses']}")
        if not _str(e["source"]): _fail(where, f"quantity {key}: source is required")
        if "note" in e and not _str(e["note"]): _fail(where, f"quantity {key}: note must be a nonblank string")
        if e["status"] in ("modelled", "calibrated") and e.get("hypothesis") not in hyps:
            _fail(where, f"quantity {key}: a {e['status']} value must name a hypothesis of this file")
        if "hypothesis" in e:
            if e["hypothesis"] not in hyps: _fail(where, f"quantity {key}: hypothesis {e['hypothesis']!r} is not in this file")
            used_h.add(e["hypothesis"])
    for key in REGISTRY["always_required"]:
        if key not in qs: _fail(where, f"required quantity {key} missing")
    # -------- model choices
    mo = b["model"]
    if not isinstance(mo, dict) or set(mo) != _MODEL: _fail(where, f"model must have exactly {sorted(_MODEL)}")
    for slot, allowed in REGISTRY["choices"].items():
        c = mo[slot]
        if not isinstance(c, dict) or set(c) != {"value", "hypothesis"}: _fail(where, f"model.{slot} must be {{value, hypothesis}}")
        if c["value"] not in allowed: _fail(where, f"model.{slot} = {c['value']!r} not in {allowed}")
        stated = REGISTRY["stated_choices"].get(slot, {}).get(c["value"])
        if stated is not None:
            if c["hypothesis"] != stated: _fail(where, f"model.{slot} = {c['value']!r} rests on {stated!r}, not on {c['hypothesis']!r}")
        else:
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
        if cal["fitted_to"] not in REGISTRY["calibration_fitted_to"]: _fail(where, f"calibration.fitted_to {cal['fitted_to']!r} is not allowed (only {REGISTRY['calibration_fitted_to']})")
        if "mu_B0_m2_per_Vs" not in qs or qs["mu_B0_m2_per_Vs"]["status"] != "stated": _fail(where, "a calibrated model must carry the stated mobility it was fitted to")
        if cal["target_value_m2_per_Vs"] != qs["mu_B0_m2_per_Vs"]["value"]: _fail(where, "calibration target differs from the stated mobility")
        if cal["mechanisms_included"] != mech or cal["mechanisms_excluded"] != excl: _fail(where, "calibration mechanisms differ from the model's mechanisms")
        if cal["approximation"] != mo["approximation"]["value"]: _fail(where, "calibration approximation differs from the model's")
        if cal["parent_sha256"] != b["lineage"].get("parent_sha256"): _fail(where, "calibration.parent_sha256 differs from lineage")
        if b["bound_to_forward_code"] != cal["forward_code"]: _fail(where, "bound_to_forward_code must equal calibration.forward_code")
        if not (_num(cal["mu_reproduced_m2_per_Vs"]) and _num(cal["relative_residual"])): _fail(where, "calibration: reproduced mobility and residual must be numbers")
        if cal["relative_residual"] != cal["mu_reproduced_m2_per_Vs"] / cal["target_value_m2_per_Vs"] - 1.0 or abs(cal["relative_residual"]) > RESIDUAL_MAX:
            _fail(where, f"calibration residual {cal['relative_residual']!r} is inconsistent or exceeds {RESIDUAL_MAX}")
        inv = cal["inversion"]
        if not (isinstance(inv, dict) and set(inv) == {"reasoning", "error"} and _str(inv["reasoning"]) and _str(inv["error"])):
            _fail(where, "calibration.inversion must be {reasoning, error} (provenance of the inversion)")
        if not _str(cal["gate_attestation"]): _fail(where, "calibration.gate_attestation is required")
    elif cal is not None:
        _fail(where, "only a calibrated model has a calibration block")
    # -------- lineage / binding (structure; the parent itself is verified in _verify_lineage)
    lin = b["lineage"]
    if not isinstance(lin, dict) or set(lin) != _LINFIELDS: _fail(where, f"lineage must be exactly {sorted(_LINFIELDS)}")
    if not isinstance(lin["params"], dict): _fail(where, "lineage.params must be an object")
    op = lin["operation"]
    if op not in REGISTRY["operations"]: _fail(where, f"lineage.operation {op!r}")
    if op == "build":
        if lin["parent_sha256"] is not None or lin["parent_body"] is not None or lin["params"] != {}: _fail(where, "a built model has no parent")
    else:
        if not (isinstance(lin["parent_sha256"], str) and re.fullmatch(r"[0-9a-f]{64}", lin["parent_sha256"]) and isinstance(lin["parent_body"], str)):
            _fail(where, f"a {op} model must carry its parent's sha256 and the parent's exact body (lineage.parent_body)")
    if op == "calibrate":
        if st != "calibrated": _fail(where, "a calibrate lineage must give a calibrated model")
        if lin["params"] != {"fitted_to": cal["fitted_to"]}: _fail(where, "calibrate lineage params must be {fitted_to}")
    if st == "calibrated" and op != "calibrate": _fail(where, "a calibrated model must come from calibrate (with its verified parent)")
    if op == "scale_background":
        if st != "modelled": _fail(where, "a scaled-background model is modelled")
        p = lin["params"]
        if set(p) != {"factor", "parent_background_state"} or not _num(p["factor"]) or not (p["factor"] > 0 and p["factor"] != 1.0) \
                or p["parent_background_state"] not in ("calibrated", "modelled"):
            _fail(where, "scale_background params must be {factor > 0, != 1; parent_background_state in calibrated/modelled}")
    bf = b["bound_to_forward_code"]
    if bf is not None and (not isinstance(bf, dict) or set(bf) != {"path", "sha256"}): _fail(where, "bound_to_forward_code must be null or {path, sha256}")
    if st == "pending_calibration" and bf is not None: _fail(where, "a pending model is not bound to forward code")
    if op == "build" and bf is not None: _fail(where, "a built model is not bound to forward code")
    if op == "scale_background" and lin["params"]["parent_background_state"] == "calibrated" and bf is None:
        _fail(where, "a variant of a calibrated model stays bound to the calibration's forward code")
    # every hypothesis a BUILT model records is used; a derived model carries its verified parent's hypotheses unchanged (_verify_lineage)
    unused = {h for h in set(hyps) - used_h if hyps[h]["origin"] != "derived"} if op == "build" else set()
    if unused: _fail(where, f"hypotheses {sorted(unused)} are recorded but used by no quantity or model choice")


def _first_difference(a, b, path=""):
    if type(a) is not type(b): return path or "<root>"
    if isinstance(a, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b: return f"{path}.{k}"
            d = _first_difference(a[k], b[k], f"{path}.{k}")
            if d: return d
        return None
    if isinstance(a, list):
        if len(a) != len(b): return path
        for i, (x, y) in enumerate(zip(a, b)):
            d = _first_difference(x, y, f"{path}[{i}]")
            if d: return d
        return None
    return None if a == b else (path or "<root>")


def _verify_lineage(body: dict, where: str):
    """A derived model must be EXACTLY its verified parent plus the recorded fit / factor (round 1, major 1)."""
    lin = body["lineage"]
    if lin["operation"] == "build": return
    pb = lin["parent_body"].encode("utf-8")
    if hashlib.sha256(pb).hexdigest() != lin["parent_sha256"]:
        _fail(where, "lineage.parent_body does not hash to lineage.parent_sha256 (embedded parent altered)")
    parent = _from_bytes(_header(lin["parent_sha256"]) + pb + _TRAILER, where=f"{where} (embedded parent)")
    try:
        if lin["operation"] == "calibrate":
            if parent.background_state != "pending_calibration": _fail(where, "the parent of a calibrated model must be pending calibration")
            expected = _calibrated_body(parent, _fit_of(body))
        else:
            if parent.background_state != lin["params"]["parent_background_state"]: _fail(where, "parent_background_state differs from the parent's")
            expected = _scaled_body(parent, lin["params"]["factor"], body["name"])
    except (KeyError, TypeError, ValueError) as e:
        if isinstance(e, FrozenModelError): raise
        _fail(where, f"cannot re-derive the model from its parent ({type(e).__name__}: {e})")
    if _canonical(expected) != _canonical(body):
        _fail(where, f"the model is not its verified parent plus the recorded {lin['operation']} (first difference at {_first_difference(expected, body)})")


def _verify_physics(body: dict, sha: str, where: str):
    """A calibrated model's own inputs must reproduce the stated mobility through the forward model (cheap re-fit check)."""
    if body["model"]["background_state"] != "calibrated": return
    bound = body["bound_to_forward_code"]
    cur = _forward_code()
    if bound != cur:
        raise StaleForwardModel(f"{where}: background fitted with forward code {bound}, current forward code {cur}; re-calibrate")
    key = (sha, cur["sha256"])
    if key in _VERIFIED_PHYSICS: return
    s, mat = _dd_inputs(body)
    mu = float(dd.all_lifetimes(s, mat)["total"]["mu_cm2Vs"] / 1e4)
    cal = body["calibration"]
    target = body["quantities"]["mu_B0_m2_per_Vs"]["value"]
    if not (abs(mu / target - 1.0) <= RESIDUAL_MAX and abs(mu / cal["mu_reproduced_m2_per_Vs"] - 1.0) <= 1e-12):
        _fail(where, f"the calibration is not reproduced by this model's own inputs: forward mu = {mu!r} m^2/(V s), "
                     f"stated (fitted-to) {target!r}, recorded {cal['mu_reproduced_m2_per_Vs']!r}")
    _VERIFIED_PHYSICS[key] = mu


# ============================================================================ the builder
_SLOTS = {"materials", "electron_density", "temperature", "well_structure", "envelope", "donor_sheet_density", "donor_setback",
          "donor_statistics", "donor_reduction", "background_geometry", "background", "roughness", "mechanisms", "approximation"}
# slot -> (model quantity / input path the named SHEET hypothesis must supply, how its declared content is checked)
_SHEET_SUPPLY = {"donor_sheet_density": ("fills", "structure.donor_sheet_density_per_cm2"),
                 "donor_setback": ("supplies", "donor_distance_from_well_edge_nm"),
                 "donor_statistics": ("supplies", "donor_statistics"),
                 "donor_reduction": ("supplies", "donor_reduction"),
                 "background_geometry": ("supplies", "background_regions"),
                 "electron_density": ("fills", "electrons.n_per_cm2"),
                 "temperature": ("fills", "measurement.temperature_mK")}
_INLINE = {"statement", "basis", "error", "independent_of_stated_mobility"}

# unit conversions to SI: the ONLY place a non-SI number becomes an SI one.  Each number arrives with its DECLARED unit (the sheet's
# registry unit for an input, the hypothesis's `unit`, the calculated value's `unit`, a materials constant's `unit`), and is converted
# explicitly from it; an undeclared or unsupported unit is refused.  Division by an exact power of ten gives the correctly rounded SI
# value (200 nm -> 2e-07, not 2.0000000000000002e-07 as from multiplying by the inexact 1e-9).
UNITS = {
    "length": {"nm": lambda v: v / 1e9, "um": lambda v: v / 1e6, "m": lambda v: v * 1.0},
    "area_density": {"cm^-2": lambda v: v * 1e4, "m^-2": lambda v: v * 1.0},
    "volume_density": {"cm^-3": lambda v: v * 1e6, "m^-3": lambda v: v * 1.0},
    "temperature": {"mK": lambda v: v / 1e3, "K": lambda v: v * 1.0},
    "mobility": {"cm^2/Vs": lambda v: v / 1e4, "m^2/(V s)": lambda v: v * 1.0},
    "energy_per_length": {"meV/nm": lambda v: v * dd.MEV_J * 1e9, "J/m": lambda v: v * 1.0},
}
# materials slot -> (registry key, the ONLY unit a gaas.toml constant may carry for it)
_MATERIALS = {"m_star": ("m_star_over_m_e_dimensionless", "m_e"), "epsilon_r": ("epsilon_r_dimensionless", "relative_permittivity"),
              "g_star": ("g_star_dimensionless", "dimensionless")}
_WELL_EDGE = re.compile(r"\bwell edge\b|\bedge of the (primary )?well\b")
_WELL_CENTRE = re.compile(r"well[ -]cent(re|er)\b|\bcent(re|er) of the (primary )?well\b")


def _si(dimension, value, unit, where):
    if not _num(value): raise RequestError(f"{where}: value {value!r} is not a finite number")
    conv = UNITS[dimension]
    if unit not in conv: raise RequestError(f"{where}: unit {unit!r} is not a {dimension} unit this builder converts ({sorted(conv)}); refusing")
    return float(conv[unit](float(value)))


def _sheet_hyp_record(h):
    return {"origin": "sheet", "statement": h.statement, "basis": list(h.basis), "error": h.error,
            "independent_of_stated_mobility": bool(h.independent_of_stated_mobility)}


def _calibrated_entries(sh):
    """Names of the sheet's calibrated entries (the retired path).  Compatible with a reader that no longer has them."""
    return sorted(getattr(sh, "calibrated", None) or {})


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
    if getattr(h, "entry_kind", "hypothesis") != "hypothesis":
        raise RequestError(f"{slot}: {hid} is a {h.entry_kind} sheet entry; calibrated numbers live only in frozen models")
    if slot in _SHEET_SUPPLY:
        how, what = _SHEET_SUPPLY[slot]
        have = h.fills if how == "fills" else h.supplies
        if what not in have: raise RequestError(f"{slot}: sheet hypothesis {hid} does not {how[:-1]} {what!r}")
    hyps[hid] = _sheet_hyp_record(h)
    return h


def _declared(h):
    return list(h.scan) if h.scan is not None else [h.value]


def _member(slot, hid, value, h):
    """value must EXACTLY equal a declared scan value (or the single value) of sheet hypothesis h."""
    if not _num(value): raise RequestError(f"{slot}: value {value!r} is not a finite number")
    scan = _declared(h)
    if not any(_num(s) and float(s) == float(value) for s in scan):
        raise RequestError(f"{slot}: {value!r} is not a declared value of {hid} (declared {scan}); exact equality is required")
    return float(value)


def _q(value, unit_key, status, source, hypothesis=None, note=None):
    e = {"value": float(value), "unit": _unit_of_key(unit_key), "status": status, "source": source}
    if hypothesis is not None: e["hypothesis"] = hypothesis
    if note is not None: e["note"] = note
    return e


def _material(mat_raw, slot, name, mat_path):
    if not isinstance(name, str): raise RequestError(f"materials.{slot}: a constant name is required")
    c = mat_raw.get("constants", {}).get(name)
    if c is None: raise RequestError(f"materials.{slot}: constant {name!r} not in {mat_path}")
    key, unit = _MATERIALS[slot]
    if c.get("unit") != unit:
        raise RequestError(f"materials.{slot}: constant {name!r} has unit {c.get('unit')!r}; this slot takes only a constant in {unit!r}")
    if not _num(c.get("value")): raise RequestError(f"materials.{slot}: constant {name!r} has no numeric value")
    return key, float(c["value"]), f"{_rel(mat_path)} [constants.{name}] ({c.get('source', '?')}; {c.get('location', '?')})"


def build(sheet_path, request: dict, *, name: str, materials_path=ROOT / "data/materials/gaas.toml") -> FrozenModel:
    """Sheet + an explicit, COMPLETE set of hypotheses -> a frozen model.  Every slot of the request is required; nothing is defaulted.
    Every number carries its unit; the unit must be the one the sheet (or materials file) declares, and is converted explicitly.

    request slots (all 14 required, no others):
      materials            {"m_star": <gaas.toml constant in m_e>, "epsilon_r": <.. in relative_permittivity>, "g_star": <.. dimensionless>}
      electron_density     "stated"  or  {"hypothesis": id filling electrons.n_per_cm2, "value": <declared>, "unit": <the hypothesis's unit>}
      temperature          "stated"  or  {"hypothesis": id filling measurement.temperature_mK, "value": <declared>, "unit": <..>}
      well_structure       {"value": "single_well", "stated": "structure.description"}   (the sheet's description says a single well)
                        or {"value": "single_well_other_wells_empty", "hypothesis": <sheet id>}  (the single-well simplification)
      envelope             {"hypothesis": id, "value": "infinite_square_well"}
      donor_sheet_density  {"hypothesis": id, "value": <declared scan value>, "unit": <the hypothesis's unit>}
      donor_setback        {"hypothesis": id, "value": <declared scan value or the sheet's calculated value>, "unit": <declared unit>,
                            "reference_plane": "well_edge"}
      donor_statistics     {"hypothesis": id, "value": "uncorrelated"}
      donor_reduction      {"hypothesis": id, "value": "single_effective_sheet"}
      background_geometry  {"hypothesis": id, "value": "well_slab_plus_barrier_slabs_both_sides",
                            "barrier_depth_each_side": {"value": x, "unit": "nm"}}
      background           {"mode": "calibrate", "AlGaAs_over_GaAs": {"hypothesis": id, "value": r, ["inline": {...}]}}
                        or {"mode": "declared_pair", "GaAs": {"hypothesis": id, "value": x, "unit": u}, "AlGaAs": {"hypothesis": id, "value": y, "unit": u}}
      roughness            {"hypothesis": id, "value": "omitted"} or {"hypothesis": id, "value": "included", "inline": {...},
                            "rms_height": {"value", "unit"}, "correlation_length": {"value", "unit"}, "coupling": {"value", "unit"}}
      mechanisms           ["remote", "background"] or ["remote", "background", "roughness"]  (must agree with `roughness`)
      approximation        {"hypothesis": id, "value": "born_rpa_T0_no_local_field", "inline": {...}}
    A slot's hypothesis is either declared by the sheet (its declared content must match the value) or given inline in full under
    "inline": {statement, basis, error, independent_of_stated_mobility} with an id the sheet does not use.  Background densities can
    come only from the sheet's declared pairs, or be left to `calibrate`.  The result must lie inside the registry's domain.
    """
    if not isinstance(request, dict): raise RequestError("request must be a dict")
    missing, extra = _SLOTS - set(request), set(request) - _SLOTS
    if missing or extra: raise RequestError(f"request slots: missing {sorted(missing)}, unknown {sorted(extra)}; every slot is required")
    if not _str(name): raise RequestError("name is required")
    sh = sheets.load(sheet_path)
    not_read = _calibrated_entries(sh)     # retired path: calibrated sheet entries are never read (a slot naming one raises in _hyp)
    mat_raw = tomllib.loads(Path(materials_path).read_text(encoding="utf-8"))
    hyps: dict = {}; qs: dict = {}; model: dict = {}
    sample = sh.identity["name"]

    # ---- stated inputs, converted explicitly from the unit the sheet registry declares for them
    def stated(path, key, dimension):
        rec = sh.input_record(path)          # raises NotStated
        val = _si(dimension, rec.value, rec.unit, f"inputs.{path}")
        qs[key] = _q(val, key, "stated", f"{_rel(sh.path)} inputs.{path} = {rec.value!r} {rec.unit}: {rec.source}")

    def stated_or_hypothesis(slot, path, key, dimension):
        spec = request[slot]
        if spec == "stated":
            try: stated(path, key, dimension)
            except sheets.NotStated: raise RequestError(f"{slot}: {sample} does not state {path}; name the sheet hypothesis that fills it") from None
            return
        if not isinstance(spec, dict) or set(spec) != {"hypothesis", "value", "unit"}: raise RequestError(f"{slot}: 'stated' or exactly {{hypothesis, value, unit}}")
        if path in sh.inputs: raise RequestError(f"{slot}: {path} is stated by the sheet; a hypothesis may not shadow it (use 'stated')")
        h = _hyp(sh, slot, spec, hyps, allow_inline=False)
        if spec["unit"] != h.unit: raise RequestError(f"{slot}: unit {spec['unit']!r} is not the unit {h.unit!r} declared by {spec['hypothesis']}")
        v = _member(slot, spec["hypothesis"], spec["value"], h)
        qs[key] = _q(_si(dimension, v, h.unit, slot), key, "modelled", f"{spec['hypothesis']}: declared value {v!r} {h.unit} (declared {_declared(h)})", spec["hypothesis"])

    stated_or_hypothesis("electron_density", "electrons.n_per_cm2", "n_e_per_m2", "area_density")
    stated_or_hypothesis("temperature", "measurement.temperature_mK", "temperature_K", "temperature")
    qs["temperature_K"]["note"] = "carried for later stages; the dis-donors Born/RPA forward model screens at T = 0"
    try: stated("structure.well_width_nm", "well_width_m", "length")
    except sheets.NotStated: raise RequestError(f"{sample}: structure.well_width_nm is not stated; this builder has no slot for a hypothesis on it") from None
    if "electrons.mobility_cm2_per_Vs" in sh.inputs:
        stated("electrons.mobility_cm2_per_Vs", "mu_B0_m2_per_Vs", "mobility")
        qs["mu_B0_m2_per_Vs"]["note"] = "comparison value; if the model is calibrated it is the fitted-to quantity and no longer a check"

    # ---- materials: each slot takes only a constant in its declared unit
    m = request["materials"]
    if not isinstance(m, dict) or set(m) != set(_MATERIALS): raise RequestError(f"materials: exactly {sorted(_MATERIALS)} constant names")
    for slot in sorted(_MATERIALS):
        key, v, src = _material(mat_raw, slot, m[slot], materials_path)
        qs[key] = _q(v, key, "stated", src)

    # ---- well structure: a single well stated by the sheet, or the named single-well simplification
    ws = request["well_structure"]
    if not isinstance(ws, dict) or ws.get("value") not in REGISTRY["choices"]["well_structure"]:
        raise RequestError(f"well_structure: value must be one of {REGISTRY['choices']['well_structure']}")
    if ws["value"] == "single_well":
        if set(ws) != {"value", "stated"} or ws["stated"] != "structure.description": raise RequestError("well_structure (single_well): exactly {value, stated: 'structure.description'}")
        desc = sh.inputs.get("structure.description")
        if desc is None or not re.match(r"single\b", str(desc.value).strip(), re.I):
            raise RequestError(f"well_structure: the sheet's structure.description does not state a single well ({None if desc is None else desc.value!r}); "
                               "name the single-well simplification hypothesis instead")
        model["well_structure"] = {"value": "single_well", "hypothesis": REGISTRY["stated_choices"]["well_structure"]["single_well"]}
    else:
        if set(ws) != {"value", "hypothesis"}: raise RequestError("well_structure (single_well_other_wells_empty): exactly {value, hypothesis}")
        h = _hyp(sh, "well_structure", ws, hyps, allow_inline=False)
        if not (isinstance(h.value, str) and "empty" in h.value.lower() and h.interprets):
            raise RequestError(f"well_structure: {ws['hypothesis']} does not declare that the other wells are empty")
        model["well_structure"] = {"value": ws["value"], "hypothesis": ws["hypothesis"]}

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
        if not isinstance(request[slot], dict) or set(request[slot]) - {"hypothesis", "value", "inline"} != set(keys):
            raise RequestError(f"{slot}: fields must be hypothesis, value, [inline] and exactly {sorted(keys)}")

    exact_keys("envelope", []); exact_keys("donor_statistics", []); exact_keys("donor_reduction", []); exact_keys("approximation", [])
    choice("envelope", lambda h, v: isinstance(h.value, str) and h.value.startswith("infinite square well"))
    choice("donor_statistics", lambda h, v: h.params.get("model") == v)
    choice("donor_reduction", lambda h, v: h.params.get("reduction") == v)
    choice("approximation", lambda h, v: False)          # the sheets declare no forward approximation: give it inline
    exact_keys("background_geometry", ["barrier_depth_each_side"])
    spec, h = choice("background_geometry", lambda h, v: h.params.get("pairing") == "by_index")
    dep = spec["barrier_depth_each_side"]
    if not isinstance(dep, dict) or set(dep) != {"value", "unit"}: raise RequestError("background_geometry.barrier_depth_each_side: exactly {value, unit}")
    if h is not None:          # the sheet's parameter is barrier_depth_nm: its unit is nm by name (data/samples/SCHEMA.md)
        if dep["unit"] != "nm" or not _num(dep["value"]) or float(h.params.get("barrier_depth_nm", float("nan"))) != float(dep["value"]):
            raise RequestError(f"background_geometry: {spec['hypothesis']} declares barrier depth {h.params.get('barrier_depth_nm')!r} nm, not {dep['value']!r} {dep['unit']}")
    depth_si = _si("length", dep["value"], dep["unit"], "background_geometry.barrier_depth_each_side")
    qs["barrier_depth_each_side_m"] = _q(depth_si, "barrier_depth_each_side_m", "modelled",
                                         f"{spec['hypothesis']} (barrier slab depth {dep['value']!r} {dep['unit']} on each side)", spec["hypothesis"])

    # ---- donor sheet density (exact member of the declared scan, in the hypothesis's declared unit)
    spec = request["donor_sheet_density"]
    if not isinstance(spec, dict) or set(spec) != {"hypothesis", "value", "unit"}: raise RequestError("donor_sheet_density: exactly {hypothesis, value, unit}")
    h = _hyp(sh, "donor_sheet_density", spec, hyps, allow_inline=False)
    if spec["unit"] != h.unit: raise RequestError(f"donor_sheet_density: unit {spec['unit']!r} is not the unit {h.unit!r} declared by {spec['hypothesis']}")
    v = _member("donor_sheet_density", spec["hypothesis"], spec["value"], h)
    qs["n_d_total_per_m2"] = _q(_si("area_density", v, h.unit, "donor_sheet_density"), "n_d_total_per_m2", "modelled",
                                f"{spec['hypothesis']}: declared value {v!r} {h.unit} (declared {_declared(h)})", spec["hypothesis"])

    # ---- donor setback: from the well edge; a declared scan value, or the sheet's calculated value with its reference plane
    spec = request["donor_setback"]
    if not isinstance(spec, dict) or set(spec) != {"hypothesis", "value", "unit", "reference_plane"}:
        raise RequestError("donor_setback: exactly {hypothesis, value, unit, reference_plane}")
    if spec["reference_plane"] != "well_edge": raise RequestError(f"donor_setback: reference_plane {spec['reference_plane']!r}; only 'well_edge' (the registry key) is supported")
    h = _hyp(sh, "donor_setback", spec, hyps, allow_inline=False)
    if h.uses_calculated:
        c = sh.calculated(h.uses_calculated)
        if not _WELL_EDGE.search(c.reference_plane) or _WELL_CENTRE.search(c.reference_plane):
            raise RequestError(f"donor_setback: calculated.{h.uses_calculated} is measured {c.reference_plane!r}, not from the well edge")
        if spec["unit"] != c.unit: raise RequestError(f"donor_setback: unit {spec['unit']!r} is not the unit {c.unit!r} of calculated.{h.uses_calculated}")
        if not _num(spec["value"]) or not math.isclose(float(spec["value"]), c.value, rel_tol=1e-12, abs_tol=0.0):
            raise RequestError(f"donor_setback: {spec['hypothesis']} takes the calculated {h.uses_calculated} = {c.value!r}; {spec['value']!r} differs")
        val, unit = c.value, c.unit
        src = f"{spec['hypothesis']}: calculated.{h.uses_calculated} = {c.value!r} {c.unit} ({c.reference_plane})"
    else:
        if spec["unit"] != h.unit: raise RequestError(f"donor_setback: unit {spec['unit']!r} is not the unit {h.unit!r} declared by {spec['hypothesis']}")
        val, unit = _member("donor_setback", spec["hypothesis"], spec["value"], h), h.unit
        src = f"{spec['hypothesis']}: declared value {val!r} {unit} from the well edge (declared {_declared(h)})"
    qs["d_s_well_edge_to_donor_sheet_m"] = _q(_si("length", val, unit, "donor_setback"), "d_s_well_edge_to_donor_sheet_m", "modelled", src, spec["hypothesis"])

    # ---- background
    bg = request["background"]
    if not isinstance(bg, dict) or bg.get("mode") not in ("calibrate", "declared_pair"): raise RequestError("background: mode must be 'calibrate' or 'declared_pair'")
    if bg["mode"] == "calibrate":
        if set(bg) != {"mode", "AlGaAs_over_GaAs"}: raise RequestError("background (calibrate): exactly {mode, AlGaAs_over_GaAs}")
        rs_ = bg["AlGaAs_over_GaAs"]
        if not isinstance(rs_, dict) or set(rs_) - {"inline"} != {"hypothesis", "value"}: raise RequestError("background.AlGaAs_over_GaAs: exactly {hypothesis, value, [inline]}")
        r = rs_["value"]
        if not _num(r): raise RequestError(f"background: ratio {r!r} must be a finite number")
        hr = _hyp(sh, "background", rs_, hyps)
        if hr is not None:          # a sheet hypothesis: it must supply the AlGaAs density and the ratio must hold for every declared pair
            if "background_density_AlGaAs_per_cm3" not in hr.supplies: raise RequestError(f"background: {rs_['hypothesis']} does not supply the AlGaAs density")
            g = sh.supplier_of("background_density_GaAs_per_cm3")
            if g is None or getattr(g, "entry_kind", "hypothesis") != "hypothesis": raise RequestError("background: the sheet declares no GaAs background hypothesis to pair the ratio with")
            if g.unit != hr.unit: raise RequestError(f"background: the declared pair has units {g.unit!r} and {hr.unit!r}; the ratio needs one unit")
            sg, sa = _declared(g), _declared(hr)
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
            if not isinstance(s, dict) or set(s) != {"hypothesis", "value", "unit"}: raise RequestError(f"background.{reg}: exactly {{hypothesis, value, unit}}")
            hh = _hyp(sh, "background", {"hypothesis": s["hypothesis"]}, hyps, allow_inline=False)
            if quantity not in hh.supplies: raise RequestError(f"background.{reg}: {s['hypothesis']} does not supply {quantity}")
            if s["unit"] != hh.unit: raise RequestError(f"background.{reg}: unit {s['unit']!r} is not the unit {hh.unit!r} declared by {s['hypothesis']}")
            v = _member(f"background.{reg}", s["hypothesis"], s["value"], hh)
            vals[reg] = (v, _si("volume_density", v, hh.unit, f"background.{reg}"), hh, s["hypothesis"])
        (vg, g_si, hg, gname), (va, a_si, ha, aname) = vals["GaAs"], vals["AlGaAs"]
        sg, sa = _declared(hg), _declared(ha)
        ig = [i for i, x in enumerate(sg) if float(x) == vg]; ia = [i for i, x in enumerate(sa) if float(x) == va]
        if len(sg) != len(sa) or not set(ig) & set(ia): raise RequestError(f"background: ({vg}, {va}) is not a declared pair (paired by index: {list(zip(sg, sa))})")
        if g_si <= 0: raise RequestError("background: a declared pair with zero GaAs density cannot fix the AlGaAs/GaAs ratio")
        r = a_si / g_si
        qs["bg_AlGaAs_over_GaAs_dimensionless"] = _q(r, "bg_AlGaAs_over_GaAs_dimensionless", "modelled", f"{gname}, {aname}: ratio of the chosen declared pair", aname)
        qs["n_bg_GaAs_per_m3"] = _q(g_si, "n_bg_GaAs_per_m3", "modelled", f"{gname}: declared value {vg!r} {hg.unit}", gname)
        qs["n_bg_AlGaAs_per_m3"] = _q(g_si * r, "n_bg_AlGaAs_per_m3", "modelled", f"{aname}: declared value {va!r} {ha.unit} (= GaAs x ratio as written)", aname)
        state = "modelled"

    # ---- roughness and mechanisms
    rs = request["roughness"]
    if not isinstance(rs, dict): raise RequestError("roughness: must be an object")
    if rs.get("value") == "included":
        rk = {"rms_height": ("roughness_rms_height_m", "length"), "correlation_length": ("roughness_correlation_length_m", "length"),
              "coupling": ("roughness_coupling_J_per_m", "energy_per_length")}
        exact_keys("roughness", list(rk))
        spec, h = choice("roughness", lambda h, v: False)      # no sheet declares roughness parameters: inline only
        for k, (key, dim) in rk.items():
            p = spec[k]
            if not isinstance(p, dict) or set(p) != {"value", "unit"}: raise RequestError(f"roughness.{k}: exactly {{value, unit}}")
            qs[key] = _q(_si(dim, p["value"], p["unit"], f"roughness.{k}"), key, "modelled", f"{spec['hypothesis']}: {k} = {p['value']!r} {p['unit']}", spec["hypothesis"])
    else:
        exact_keys("roughness", [])
        choice("roughness", lambda h, v: h.value == "omitted")
    mech = request["mechanisms"]
    want = ["remote", "background"] + (["roughness"] if model["roughness"]["value"] == "included" else [])
    if mech != want: raise RequestError(f"mechanisms {mech!r} disagree with the roughness slot (expected exactly {want})")
    model["mechanisms"] = list(mech)
    model["mechanisms_excluded"] = [x for x in REGISTRY["mechanisms"] if x not in mech]
    model["background_state"] = state

    # ---- domain of validity (the same registry rule the readers apply; refused here as a request error)
    for key, e in qs.items():
        if not in_domain(key, e["value"]):
            raise RequestError(f"{key} = {e['value']!r} is outside the domain of validity {REGISTRY['domain'][key]} (from {e['source']})")

    body = {"format": FORMAT, "version": VERSION, "sample": sample, "name": name,
            "provenance": {"sheet": {"path": _rel(sh.path), "sha256": sha256_file(sh.path)},
                           "materials": {"path": _rel(materials_path), "sha256": sha256_file(materials_path)},
                           "builder": "src/sample-model/sample_model.py build()",
                           "sheet_calibrated_entries_not_read": not_read,
                           "units": "SI; the unit of every quantity is the suffix of its key (src/sample-model/registry.json)"},
            "hypotheses": hyps, "quantities": qs, "model": model, "calibration": None,
            "lineage": {"operation": "build", "parent_sha256": None, "params": {}, "parent_body": None}, "bound_to_forward_code": None}
    try:
        return _freeze(body)
    except FrozenModelError as e:
        raise RequestError(f"the built model is invalid: {e}") from None


# ============================================================================ the forward model (dis-donors-2, read-only)
def _forward_code():
    return {"path": _rel(DD_PATH), "sha256": sha256_file(DD_PATH)}


def _dd_inputs(body):
    """dis-donors Sheet + materials dict from a body, and nothing else (the file is the only description of the sample)."""
    q = {k: e["value"] for k, e in body["quantities"].items()}
    mat = dict(m_star=q["m_star_over_m_e_dimensionless"] * dd.ME, m_star_over_me=q["m_star_over_m_e_dimensionless"],
               epsilon_r=q["epsilon_r_dimensionless"], g_star=q["g_star_dimensionless"], source="sample-model frozen file")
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


# ============================================================================ calibration: frozen -> frozen (= verified parent + fit)
_APPROX_STATUS = "provisional (Born; xv-mobility finds exact partial waves give mu x1.22-1.26 above Born with in-well background, under review)"


def _fit_of(body: dict) -> dict:
    """The fit a calibrated body records (everything that is not a copy of its parent)."""
    cal = body["calibration"]
    return {"n_bg_GaAs_per_m3": body["quantities"]["n_bg_GaAs_per_m3"]["value"], "name": body["name"],
            "gate_attestation": cal["gate_attestation"], "forward_code": cal["forward_code"],
            "mu_reproduced_m2_per_Vs": cal["mu_reproduced_m2_per_Vs"], "inversion": cal["inversion"]}


def _calibrated_body(parent: FrozenModel, fit: dict) -> dict:
    """THE calibrated body: the verified parent plus the fit.  Used by calibrate() to write and by the reader to re-derive."""
    body = parent.body
    q = body["quantities"]
    mu_e = q["mu_B0_m2_per_Vs"]
    ratio = q["bg_AlGaAs_over_GaAs_dimensionless"]["value"]
    g = fit["n_bg_GaAs_per_m3"]
    hid = "H_background_calibrated"
    if hid in body["hypotheses"]: raise CalibrationRefused(f"{hid} already present")
    body["hypotheses"][hid] = {
        "origin": "derived",
        "statement": (f"The background density (GaAs well; AlGaAs slabs at {ratio!r} x it) is the value for which the dis-donors-2 "
                      f"Born/RPA (T = 0) zero-field mobility of THIS model (mechanisms {body['model']['mechanisms']}) equals the stated "
                      f"mu(B = 0). It is a property of this model (parent {parent.sha256}), not of the sample."),
        "basis": [mu_e["source"], "src/dis-donors/dis_donors.py calibrate_background (dis-donors-2, accepted)", "NORTHSTAR.md, Background impurities (advisor, 2026-12-07)"],
        "error": fit["inversion"]["error"] + " Born approximation for the background scatterers: provisional (xv-mobility, under review).",
        "independent_of_stated_mobility": False}
    src = f"calibrated on mu(B = 0) = {mu_e['value']!r} m^2/(V s) ({mu_e['source']}); parent {parent.sha256}"
    q["n_bg_GaAs_per_m3"] = _q(g, "n_bg_GaAs_per_m3", "calibrated", src, hid)
    q["n_bg_AlGaAs_per_m3"] = _q(g * ratio, "n_bg_AlGaAs_per_m3", "calibrated", src + " x bg_AlGaAs_over_GaAs", hid)
    mu_e["note"] = "FITTED-TO quantity of this calibrated model: no longer a check for it"
    body["model"]["background_state"] = "calibrated"
    body["name"] = fit["name"]
    body["lineage"] = {"operation": "calibrate", "parent_sha256": parent.sha256, "params": {"fitted_to": "mu_B0_m2_per_Vs"},
                       "parent_body": parent.body_bytes.decode("utf-8")}
    body["bound_to_forward_code"] = fit["forward_code"]
    mu_fwd = fit["mu_reproduced_m2_per_Vs"]
    body["calibration"] = {
        "fitted_to": "mu_B0_m2_per_Vs", "target_value_m2_per_Vs": mu_e["value"], "target_source": mu_e["source"],
        "mechanisms_included": list(body["model"]["mechanisms"]), "mechanisms_excluded": list(body["model"]["mechanisms_excluded"]),
        "excluded_absorbed_into_n_bg": bool(body["model"]["mechanisms_excluded"]), "approximation": body["model"]["approximation"]["value"],
        "approximation_status": _APPROX_STATUS, "forward_code": fit["forward_code"], "gate_attestation": fit["gate_attestation"],
        "parent_sha256": parent.sha256, "mu_reproduced_m2_per_Vs": mu_fwd, "relative_residual": mu_fwd / mu_e["value"] - 1.0,
        "inversion": fit["inversion"]}
    return body


def calibrate(parent: FrozenModel, *, fitted_to: str, gate_attestation: str, name: str | None = None) -> FrozenModel:
    """Fit the background density of a model PENDING calibration to its stated zero-field mobility through dis-donors-2's
    `calibrate_background`; return the calibrated frozen model = parent + fit (new hash; the parent's exact body embedded).
    Only `fitted_to = "mu_B0_m2_per_Vs"` is accepted.  `gate_attestation` names the ruling that opens the calibration gate."""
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
    fixed = dd.all_lifetimes(replace(s, n_bg=0.0), mat)
    excludes = fixed["total"]["excludes"]
    excl_names = [x.split(" ")[0] for x in excludes]
    if excl_names != body["model"]["mechanisms_excluded"] or _dd_mechanisms(fixed) != body["model"]["mechanisms"]:
        raise CalibrationRefused(f"dis-donors model mechanisms {_dd_mechanisms(fixed)} / excluded {excludes} differ from the file's")
    entry = dd.calibrate_background(s, mu_e["value"] * 1e4, mat, gate_passed=True, source=mu_e["source"], accept_excluded=excludes)["modelled"]["H_background_calibrated"]
    depth, ratio = s.bg_barriers
    if entry.get("params") != {"barrier_over_well": ratio, "barrier_depth_nm": depth * 1e9} or entry["unit"] != "cm^-3":
        raise AssertionError(f"dis-donors calibration entry does not describe this model: {entry.get('params')}, {entry['unit']}")
    fit = {"n_bg_GaAs_per_m3": _si("volume_density", float(entry["value"]), entry["unit"], "dis-donors calibration entry"),
           "name": name or (body["name"] + "-born-calibrated"), "gate_attestation": gate_attestation, "forward_code": _forward_code(),
           "mu_reproduced_m2_per_Vs": None, "inversion": {"reasoning": entry["reasoning"], "error": entry["error"]}}
    # forward evaluation of the calibrated inputs through the SAME path stages use (the calibration block is not an input of it)
    s2, mat2 = _dd_inputs(_calibrated_body(parent, {**fit, "mu_reproduced_m2_per_Vs": 1.0}))
    fit["mu_reproduced_m2_per_Vs"] = float(dd.all_lifetimes(s2, mat2)["total"]["mu_cm2Vs"] / 1e4)
    return _freeze(_calibrated_body(parent, fit))


# ============================================================================ variants
def _scaled_body(parent: FrozenModel, factor: float, name: str) -> dict:
    """THE scaled-background body: the verified parent with n_bg x factor.  Used by scale_background() and by the reader."""
    if not _num(factor) or factor <= 0 or factor == 1.0: raise ValueError(f"factor {factor!r} must be finite, > 0 and != 1")
    if not _str(name): raise ValueError("name is required")
    factor = float(factor)
    body = parent.body
    st = body["model"]["background_state"]
    if st == "pending_calibration": raise FrozenModelError("no background density to scale (pending calibration)")
    hid = f"H_nbg_scale_{factor!r}".replace(".", "p")
    if hid in body["hypotheses"]: raise ValueError(f"{hid} already present")
    body["hypotheses"][hid] = {
        "origin": "derived",
        "statement": f"The background density in every region is {factor!r} x the {st} value of parent model {parent.sha256} ({parent.name}).",
        "basis": ["NORTHSTAR.md, Background impurities (advisor, 2026-12-07): sensitivity test with the background density halved and doubled",
                  f"parent model {parent.sha256}"],
        "error": "A sensitivity variant, not a fit: its mobility is not the stated one.",
        "independent_of_stated_mobility": False if st == "calibrated" else all(h["independent_of_stated_mobility"] for h in body["hypotheses"].values())}
    r = body["quantities"]["bg_AlGaAs_over_GaAs_dimensionless"]["value"]
    g = body["quantities"]["n_bg_GaAs_per_m3"]["value"] * float(factor)
    for key, val in (("n_bg_GaAs_per_m3", g), ("n_bg_AlGaAs_per_m3", g * r)):
        old = body["quantities"][key]
        body["quantities"][key] = _q(val, key, "modelled", f"{factor!r} x parent {parent.sha256[:12]} value {old['value']!r} ({old['status']}: {old['source']})", hid)
    if st == "calibrated" and "mu_B0_m2_per_Vs" in body["quantities"]:
        body["quantities"]["mu_B0_m2_per_Vs"]["note"] = "stated value; the parent model was calibrated on it"
    body["model"]["background_state"] = "modelled"
    body["calibration"] = None
    body["name"] = name
    body["lineage"] = {"operation": "scale_background", "parent_sha256": parent.sha256,
                       "params": {"factor": float(factor), "parent_background_state": st}, "parent_body": parent.body_bytes.decode("utf-8")}
    return body


def scale_background(fm: FrozenModel, factor: float, *, name: str | None = None) -> FrozenModel:
    """n_bg (both regions) x factor as a separate frozen model (status modelled; the parent's exact body embedded).  The sensitivity
    test of NORTHSTAR.md: the background density halved and doubled."""
    if not isinstance(fm, FrozenModel): raise TypeError("scale_background() takes a FrozenModel")
    return _freeze(_scaled_body(fm, factor, name or f"{fm.name}-nbg-x{factor!r}"))
