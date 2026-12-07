"""gt-sheets reference reader for data/samples/<sample>/sheet.toml (schema: data/samples/SCHEMA.md).

The reader returns INPUTS (what the sample's own source states, with the source of each value),
CALCULATED values (arithmetic on inputs), TRACE metadata, MODELLED hypotheses (assumptions, each
named H_*, with reasoning, basis and a check) and CONTEXT (other samples / other papers; never used)
as separate objects.  A modelled value can never come out of `input()`: unknown inputs raise NotStated,
and the only way to a modelled value is `hypothesis(name)`, which returns an object labelled as modelled.

    import sys; sys.path.insert(0, "src/gt-sheets"); import sheets
    sh = sheets.load("data/samples/csathy-711/sheet.toml")
    sh.input("electrons.n_per_cm2")            # 1.01e11  (raises NotStated if the source does not state it)
    sh.input_si("electrons.n_per_cm2")         # 1.01e15 m^-2
    sh.get_si("structure.donor_sheet_density_per_cm2")   # None: not stated (never a modelled value)
    sh.hypothesis("H_donor_sheet")             # Hypothesis(... is_modelled=True)
"""
from __future__ import annotations
import ast, re, sys, tomllib, unicodedata
from dataclasses import dataclass, field
from pathlib import Path

HERE = Path(__file__).resolve().parent
with open(HERE / "registry.toml", "rb") as _f:
    REGISTRY = tomllib.load(_f)
NOT_STATED = REGISTRY["schema"]["not_stated"]
TOP_KEYS = {"schema", "sources", "identity", "inputs", "calculated", "trace", "modelled", "context"}
CHECK_STATUS = ("pending", "pass", "fail", "not possible")


def _norm_target(s: str) -> str:
    """Normalisation used ONLY to name the intended member in an error message (never to accept a spelling)."""
    return re.sub(r"\s+", " ", unicodedata.normalize("NFKC", s)).strip().casefold()


def allowed_check_targets() -> frozenset:
    """The closed set of allowed `check.against` values, defined once in registry.toml [check_targets]."""
    ct = REGISTRY["check_targets"]
    return frozenset(ct["fixed"]) | frozenset(f"{ct['input_prefix']}{sec}.{k}" for sec, keys in REGISTRY["inputs"].items() for k in keys)


ALLOWED_TARGETS = allowed_check_targets()
_NORM_TARGETS = {_norm_target(a): a for a in ALLOWED_TARGETS}


class SheetError(ValueError):
    """The sheet violates the schema."""


class NotStated(KeyError):
    """The input is not stated by the sample's own source (it is NOT replaced by anything)."""
    def __str__(self):
        return f"input {self.args[0]!r} is not stated by the sample's source; use hypothesis(...) explicitly if a modelled value is wanted"


@dataclass(frozen=True)
class InputValue:
    path: str
    value: object
    source: str
    approx: bool = False
    note: str = ""
    unit: str | None = None
    kind: str = "input"


@dataclass(frozen=True)
class Calculated:
    name: str
    value: float
    unit: str
    expr: str
    uses: tuple
    reference_plane: str
    kind: str = "calculated"


@dataclass(frozen=True)
class Hypothesis:
    name: str
    fills: tuple
    interprets: tuple
    statement: str
    unit: str | None
    value: object          # number / list / text or None when `scan` is given
    scan: tuple | None
    central: object
    reasoning: str
    basis: tuple
    error: str
    check: dict
    independent_of_stated_mobility: bool
    is_modelled: bool = True
    kind: str = "modelled"
    entry_kind: str = "hypothesis"          # "hypothesis" | "calibrated"
    supplies: tuple = ()                    # registry [model_quantities] this entry supplies (no input key exists for them)
    uses_calculated: str | None = None      # name of the [calculated] value the entry takes as its value
    params: dict = field(default_factory=dict)
    calibrated_on: dict | None = None       # {quantity, label, source} for entry_kind == "calibrated"


def _isnum(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _code(source: str, sources: dict, where: str):
    m = re.match(r"^([A-Za-z0-9\-]+)[ :,;(]", source + " ")
    if not m or m.group(1) not in sources:
        raise SheetError(f"{where}: source {source!r} must start with a source code defined in [sources] ({sorted(sources)})")
    if re.search(r"\bH_[A-Za-z0-9_]+", source) or "[modelled" in source:
        raise SheetError(f"{where}: an input source must not refer to a modelled hypothesis")


def _eval_expr(expr: str, T, I):
    """Safe evaluator for calculated-value expressions: numbers, + - * /, parentheses, T("layer"), I("section.key")."""
    def ev(n):
        if isinstance(n, ast.Expression): return ev(n.body)
        if isinstance(n, ast.Constant) and _isnum(n.value): return float(n.value)
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.USub): return -ev(n.operand)
        if isinstance(n, ast.BinOp) and isinstance(n.op, (ast.Add, ast.Sub, ast.Mult, ast.Div)):
            a, b = ev(n.left), ev(n.right)
            return a + b if isinstance(n.op, ast.Add) else a - b if isinstance(n.op, ast.Sub) else a * b if isinstance(n.op, ast.Mult) else a / b
        if (isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in ("T", "I")
                and len(n.args) == 1 and isinstance(n.args[0], ast.Constant) and isinstance(n.args[0].value, str) and not n.keywords):
            return T(n.args[0].value) if n.func.id == "T" else I(n.args[0].value)
        raise SheetError(f"unsupported syntax in calculated expression {expr!r}")
    return ev(ast.parse(expr, mode="eval"))


class Sheet:
    def __init__(self, path, raw):
        self.path = str(path)
        self._raw = raw
        self.identity = dict(raw.get("identity", {}))
        self.sources = {k: dict(v) for k, v in raw.get("sources", {}).items()}
        self.context = dict(raw.get("context", {}))
        self.trace = {k: dict(v) for k, v in raw.get("trace", {}).items()}
        self._inputs: dict[str, InputValue] = {}
        self._not_stated: list[str] = []
        self._layers = None          # list of dict, or None when not stated
        self._layers_source_note = None
        self._calc: dict[str, Calculated] = {}
        self._hyp: dict[str, Hypothesis] = {}
        self._validate()

    # ------------------------------------------------------------------ validation
    def _validate(self):
        raw = self._raw
        extra = set(raw) - TOP_KEYS
        if extra: raise SheetError(f"{self.path}: unknown top-level tables {sorted(extra)}")
        if raw.get("schema", {}).get("version") != REGISTRY["schema"]["version"]:
            raise SheetError(f"{self.path}: [schema] version must be {REGISTRY['schema']['version']}")
        if not self.sources: raise SheetError(f"{self.path}: [sources] is empty")
        for code, s in self.sources.items():
            if not s.get("cite") or not s.get("local"): raise SheetError(f"{self.path}: source {code} needs `cite` and `local`")
        if not self.identity.get("name"): raise SheetError(f"{self.path}: [identity] name missing")
        self._load_inputs(raw.get("inputs", {}))
        self._load_calculated(raw.get("calculated", {}))
        self._load_modelled(raw.get("modelled", {}))
        for tname, t in self.trace.items():
            if "file" not in t: raise SheetError(f"{self.path}: [trace.{tname}] needs `file`")

    def _load_inputs(self, inputs):
        reg = REGISTRY["inputs"]
        for sec in inputs:
            if sec not in reg: raise SheetError(f"{self.path}: [inputs.{sec}] is not a registered input section {sorted(reg)}")
        for sec, keys in reg.items():
            have = inputs.get(sec, {})
            for k in have:
                if k not in keys: raise SheetError(f"{self.path}: inputs.{sec}.{k} is not a registered input key (calculated, trace-derived or modelled values do not belong in [inputs])")
            for k, spec in keys.items():
                path = f"{sec}.{k}"
                if k not in have:
                    if spec["core"]: raise SheetError(f"{self.path}: core input {path} missing (write the string {NOT_STATED!r} if the source does not state it)")
                    continue
                v = have[k]
                if v == NOT_STATED:
                    self._not_stated.append(path)
                    if spec["kind"] == "layers": self._layers = None
                    continue
                if spec["kind"] == "layers":
                    self._load_layers(v, path); continue
                if not isinstance(v, dict) or set(v) - {"value", "source", "approx", "note"} or "value" not in v or "source" not in v:
                    raise SheetError(f"{self.path}: inputs.{path} must be {NOT_STATED!r} or a record {{value, source[, approx, note]}}")
                _code(v["source"], self.sources, f"{self.path}: inputs.{path}")
                val = v["value"]
                if spec["kind"] == "number" and not _isnum(val): raise SheetError(f"{self.path}: inputs.{path}.value must be a number")
                if spec["kind"] == "numbers" and not (isinstance(val, list) and val and all(_isnum(x) for x in val)): raise SheetError(f"{self.path}: inputs.{path}.value must be a list of numbers")
                if spec["kind"] == "text" and (not isinstance(val, str) or val == NOT_STATED or not val): raise SheetError(f"{self.path}: inputs.{path}.value must be non-empty text")
                if re.search(r"\bH_[A-Za-z0-9_]+", str(v.get("note", ""))) : raise SheetError(f"{self.path}: inputs.{path}: note refers to a hypothesis")
                self._inputs[path] = InputValue(path, val, v["source"], bool(v.get("approx", False)), v.get("note", ""), spec.get("unit"))
        # well width consistent with the layer list
        if "structure.layers" not in self._not_stated and self._layers is not None and "structure.well_width_nm" in self._inputs:
            wells = [l for l in self._layers if l["role"] == "well"]
            w = self._inputs["structure.well_width_nm"].value
            if len(wells) != 1 or abs(wells[0]["thickness_nm"] - w) > 1e-12:
                raise SheetError(f"{self.path}: structure.well_width_nm {w} must equal the thickness of the single layer with role 'well' (primary well); got {[l['thickness_nm'] for l in wells]}")

    def _load_layers(self, layers, path):
        spec = REGISTRY["layers"]
        if not isinstance(layers, list) or not layers: raise SheetError(f"{self.path}: inputs.{path} must be {NOT_STATED!r} or an array of layer tables")
        names = set(); out = []
        for i, l in enumerate(layers):
            where = f"{self.path}: layers[{i}]"
            for k in spec["required"]:
                if k not in l: raise SheetError(f"{where}: missing {k}")
            if set(l) - set(spec["required"]) - set(spec["optional"]): raise SheetError(f"{where}: unknown fields {sorted(set(l) - set(spec['required']) - set(spec['optional']))}")
            if l["role"] not in spec["roles"]: raise SheetError(f"{where}: role {l['role']!r} not in {spec['roles']}")
            if l["name"] in names: raise SheetError(f"{where}: duplicate layer name {l['name']}")
            names.add(l["name"])
            _code(l["source"], self.sources, where)
            if l["role"] not in ("delta_doping", "substrate"):
                t = l.get("thickness_nm")
                if not (_isnum(t) and t > 0) and l.get("period") is None: raise SheetError(f"{where}: thickness_nm must be a stated positive number")
            if "al_fraction" in l and not (_isnum(l["al_fraction"]) and 0 <= l["al_fraction"] <= 1): raise SheetError(f"{where}: al_fraction out of [0,1]")
            out.append(dict(l))
        self._layers = out

    def _layer_nm(self, name):
        if self._layers is None: raise NotStated("structure.layers")
        for l in self._layers:
            if l["name"] == name: return float(l["thickness_nm"])
        raise SheetError(f"{self.path}: no layer named {name!r}")

    def _load_calculated(self, calc):
        for name, c in calc.items():
            where = f"{self.path}: calculated.{name}"
            for k in ("value", "unit", "expr", "uses", "reference_plane"):
                if k not in c: raise SheetError(f"{where}: missing {k}")
            if not _isnum(c["value"]): raise SheetError(f"{where}: value must be a number")
            used = []
            for u in c["uses"]:
                if u.startswith("layer:"): self._layer_nm(u[6:])
                else:
                    if u not in self._inputs: raise SheetError(f"{where}: uses {u!r}, which is not a stated input")
                used.append(u)
            def T(n):
                if f"layer:{n}" not in used: raise SheetError(f"{where}: expr uses layer {n!r} that is not listed in `uses`")
                return self._layer_nm(n)
            def I(p):
                if p not in used: raise SheetError(f"{where}: expr uses input {p!r} that is not listed in `uses`")
                return float(self._inputs[p].value)
            v = _eval_expr(c["expr"], T, I)
            if abs(v - c["value"]) > 1e-9 * max(1.0, abs(v)): raise SheetError(f"{where}: stored value {c['value']} != expr {c['expr']} = {v}")
            self._calc[name] = Calculated(name, float(c["value"]), c["unit"], c["expr"], tuple(used), c["reference_plane"])

    def _is_stated(self, p):
        return p in self._inputs or (p == "structure.layers" and self._layers is not None)

    def _load_modelled(self, mod):
        supplied_by: dict[str, str] = {}
        for name, h in mod.items():
            where = f"{self.path}: modelled.{name}"
            if not re.fullmatch(r"H_[A-Za-z0-9_]+", name): raise SheetError(f"{where}: hypothesis names are H_<name>")
            for k in ("fills", "statement", "reasoning", "basis", "error", "check", "independent_of_stated_mobility"):
                if k not in h: raise SheetError(f"{where}: missing {k}")
            extra = set(h) - {"fills", "interprets", "supplies", "uses_calculated", "params", "kind", "calibrated_on", "statement", "reasoning", "basis",
                              "error", "check", "independent_of_stated_mobility", "value", "scan", "central", "unit"}
            if extra: raise SheetError(f"{where}: unknown fields {sorted(extra)}")
            if ("value" in h) == ("scan" in h): raise SheetError(f"{where}: give exactly one of `value` or `scan`")
            entry_kind = h.get("kind", "hypothesis")
            if entry_kind not in ("hypothesis", "calibrated"): raise SheetError(f"{where}: kind must be 'hypothesis' or 'calibrated'")
            for p in h.get("interprets", []):
                if not self._is_stated(p): raise SheetError(f"{where}: interprets {p!r}, which is not a stated input (use `fills` for unknown inputs)")
            for b in h["basis"] if isinstance(h["basis"], list) else []:
                m = re.match(r"^([A-Za-z0-9\-]+)[ :,;(]", b + " ")
                if not m or m.group(1) not in self.sources: raise SheetError(f"{where}: basis entry {b!r} must start with a source code from [sources]")
            for p in h["fills"]:
                sec, _, key = p.partition(".")
                if key not in REGISTRY["inputs"].get(sec, {}): raise SheetError(f"{where}: fills {p!r} is not a registered input key")
                if self._is_stated(p): raise SheetError(f"{where}: fills {p!r}, but that input is STATED by the source; a modelled value may not shadow a stated input")
                if p not in self._not_stated: raise SheetError(f"{where}: fills {p!r}, which the sheet does not mark {NOT_STATED!r} (only inputs marked {NOT_STATED!r} can be filled)")
            for q in h.get("supplies", []):
                if q not in REGISTRY["model_quantities"]: raise SheetError(f"{where}: supplies {q!r}, which is not in the registry [model_quantities] {sorted(REGISTRY['model_quantities'])}")
                if q in supplied_by: raise SheetError(f"{where}: supplies {q!r}, already supplied by {supplied_by[q]}")
                supplied_by[q] = name
            uc = h.get("uses_calculated")
            if uc is not None and uc not in self._calc: raise SheetError(f"{where}: uses_calculated {uc!r} is not a [calculated] value of this sheet")
            if "params" in h and not isinstance(h["params"], dict): raise SheetError(f"{where}: params must be a table")
            if not h["basis"] or not isinstance(h["basis"], list): raise SheetError(f"{where}: `basis` must be a non-empty list of literature locations / reasons")
            ck = h["check"]
            for k in ("method", "against", "status", "result"):
                if k not in ck: raise SheetError(f"{where}: check.{k} missing")
            tgt = ck["against"]
            if not isinstance(tgt, str) or tgt not in ALLOWED_TARGETS:
                near = _NORM_TARGETS.get(_norm_target(tgt)) if isinstance(tgt, str) else None
                raise SheetError(f"{where}: check.against {tgt!r} is not one of the allowed check targets (registry [check_targets]: {sorted(ct for ct in ALLOWED_TARGETS if not ct.startswith('input:'))} or 'input:<section>.<key>' of a registered input)"
                                 + (f"; it looks like a non-canonical spelling of {near!r}" if near else "") + "; put explanations in check.method / check.result")
            if not any(ck["status"].startswith(s) for s in CHECK_STATUS): raise SheetError(f"{where}: check.status must start with one of {CHECK_STATUS}")
            if h.get("scan") is not None and not (isinstance(h["scan"], list) and h["scan"]): raise SheetError(f"{where}: scan must be a non-empty list")
            if not isinstance(h["independent_of_stated_mobility"], bool): raise SheetError(f"{where}: independent_of_stated_mobility must be true/false")
            cal = None
            if entry_kind == "calibrated":
                cal = h.get("calibrated_on")
                if not isinstance(cal, dict) or set(cal) != {"quantity", "label", "source"}: raise SheetError(f"{where}: a calibrated entry needs calibrated_on = {{quantity, label, source}}")
                if not self._is_stated(cal["quantity"]) or cal["quantity"] == "structure.layers": raise SheetError(f"{where}: calibrated_on.quantity {cal['quantity']!r} must be a STATED input (the measured quantity it was fitted to)")
                _code(cal["source"], self.sources, f"{where}: calibrated_on.source")
                if "value" not in h or not _isnum(h["value"]): raise SheetError(f"{where}: a calibrated entry carries exactly one number in `value` (no scan)")
                if not (h.get("supplies") or h["fills"]): raise SheetError(f"{where}: a calibrated entry must say what it supplies (`supplies` or `fills`)")
                if cal["quantity"] == "electrons.mobility_cm2_per_Vs" and h["independent_of_stated_mobility"]:
                    raise SheetError(f"{where}: an entry calibrated on the stated mobility must have independent_of_stated_mobility = false")
                if ck["against"] == f"input:{cal['quantity']}": raise SheetError(f"{where}: a calibrated entry cannot be checked against the quantity it was calibrated on")
            elif "calibrated_on" in h: raise SheetError(f"{where}: calibrated_on only belongs to kind = 'calibrated'")
            self._hyp[name] = Hypothesis(name, tuple(h["fills"]), tuple(h.get("interprets", [])), h["statement"], h.get("unit"), h.get("value"),
                                         tuple(h["scan"]) if "scan" in h else None, h.get("central"), h["reasoning"],
                                         tuple(h["basis"]), h["error"], dict(ck), h["independent_of_stated_mobility"],
                                         entry_kind=entry_kind, supplies=tuple(h.get("supplies", [])), uses_calculated=uc,
                                         params=dict(h.get("params", {})), calibrated_on=dict(cal) if cal else None)
        # a calibrated quantity is no longer a check: no other entry may be checked against it
        for name, h in self._hyp.items():
            if h.entry_kind == "calibrated":
                q = h.calibrated_on["quantity"]
                for n2, h2 in self._hyp.items():
                    if n2 != name and h2.check["against"] == f"input:{q}":
                        raise SheetError(f"{self.path}: modelled.{n2} is checked against input:{q}, which modelled.{name} is calibrated on (it is no longer a check)")

    # ------------------------------------------------------------------ inputs
    @property
    def inputs(self):
        """Mapping path -> InputValue of every STATED input (unknowns are absent; see `not_stated`)."""
        return dict(self._inputs)

    @property
    def not_stated(self):
        return list(self._not_stated)

    def input_record(self, path) -> InputValue:
        if path in self._inputs: return self._inputs[path]
        sec, _, key = path.partition(".")
        if key in REGISTRY["inputs"].get(sec, {}): raise NotStated(path)
        raise SheetError(f"{path!r} is not an input key (modelled values are reached only through hypothesis())")

    def input(self, path):
        return self.input_record(path).value

    def input_si(self, path):
        rec = self.input_record(path)
        spec = REGISTRY["inputs"][path.partition(".")[0]][path.partition(".")[2]]
        f, off = spec["si_factor"], spec.get("si_offset", 0.0)
        return [f * x + off for x in rec.value] if isinstance(rec.value, list) else f * rec.value + off

    def get_si(self, path, default=None):
        try: return self.input_si(path)
        except NotStated: return default

    @property
    def layers(self):
        if self._layers is None: raise NotStated("structure.layers")
        return [dict(l) for l in self._layers]

    # ------------------------------------------------------------------ calculated / modelled
    def calculated(self, name) -> Calculated:
        return self._calc[name]

    @property
    def calculated_values(self):
        return dict(self._calc)

    def hypothesis(self, name) -> Hypothesis:
        return self._hyp[name]

    @property
    def hypotheses(self):
        return dict(self._hyp)

    def hypotheses_for(self, path):
        """Entries that fill the (not stated) input `path`."""
        return [h for h in self._hyp.values() if path in h.fills]

    def supplier_of(self, quantity):
        """The entry that supplies the model quantity (registry [model_quantities]), or None."""
        for h in self._hyp.values():
            if quantity in h.supplies: return h
        return None

    @property
    def calibrated(self):
        """Entries of kind 'calibrated' (inputs fitted to a measured quantity of the sample; that quantity is then no longer a check)."""
        return {n: h for n, h in self._hyp.items() if h.entry_kind == "calibrated"}

    # ------------------------------------------------------------------ provenance
    def provenance(self):
        """Rows (field, kind, value, source-or-hypothesis): kind in input | not stated | calculated | modelled | calibrated | trace."""
        rows = []
        for p, r in self._inputs.items(): rows.append((p, "input", r.value, r.source))
        if self._layers is not None:
            for l in self._layers:
                rows.append((f"structure.layers[{l['name']}]", "input", l.get("thickness_nm", "no single thickness"), l["source"]))
        for p in self._not_stated: rows.append((p, "not stated", None, "the sample's source does not state it"))
        for n, c in self._calc.items(): rows.append((f"calculated.{n}", "calculated", c.value, c.expr))
        for n, h in self._hyp.items():
            if h.entry_kind == "calibrated":
                rows.append((f"modelled.{n}", "calibrated", h.value, f"calibrated on {h.calibrated_on['label']} ({h.calibrated_on['quantity']}; {h.calibrated_on['source']})"))
            else:
                rows.append((f"modelled.{n}", "modelled", h.value if h.scan is None else list(h.scan), f"hypothesis {n}; fills {list(h.fills)}; supplies {list(h.supplies)}"))
        for n, t in self.trace.items(): rows.append((f"trace.{n}", "trace", t.get("file"), "trace metadata"))
        return rows

    def dump(self):
        """Canonical text dump used for the Python/Julia cross-check (numbers as %.12g)."""
        fmt = lambda v: f"{float(v):.12g}" if _isnum(v) else ("true" if v is True else "false" if v is False else str(v))
        out = []
        for p in sorted(self._inputs):
            v = self._inputs[p].value
            out.append(f"input {p} = " + (",".join(fmt(x) for x in v) if isinstance(v, list) else fmt(v)))
        for p in sorted(self._not_stated): out.append(f"not_stated {p}")
        if self._layers is not None:
            for l in self._layers: out.append(f"layer {l['name']} {l['role']} {l['material']} {fmt(l.get('thickness_nm', 'no single thickness'))}")
        for n in sorted(self._calc): out.append(f"calculated {n} = {fmt(self._calc[n].value)}")
        for n in sorted(self._hyp):
            h = self._hyp[n]
            tail = ("scan=" + ",".join(fmt(x) for x in h.scan) if h.scan else "value=" + (",".join(fmt(x) for x in h.value) if isinstance(h.value, list) else fmt(h.value)))
            par = ";".join(f"{k}:{fmt(h.params[k])}" for k in sorted(h.params))
            cal = "" if h.calibrated_on is None else f" calibrated_on={h.calibrated_on['quantity']}"
            out.append(f"hypothesis {n} kind={h.entry_kind} fills={','.join(h.fills)} interprets={','.join(h.interprets)} supplies={','.join(h.supplies)} "
                       f"uses_calculated={h.uses_calculated or ''} params={par}{cal} " + tail)
        return "\n".join(out)


def load(path) -> Sheet:
    with open(path, "rb") as f:
        raw = tomllib.load(f)
    return Sheet(path, raw)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "dump":
        print(load(sys.argv[2]).dump())
    else:
        print("usage: python src/gt-sheets/sheets.py dump data/samples/<s>/sheet.toml")
