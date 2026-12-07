"""
    SampleModel — Julia reader of FROZEN sample-model files (node sample-model; revised after round 1).

    include("src/sample-model/SampleModel.jl"); using .SampleModel
    m = load_sample_model("runs/sample-model/csathy-711/central-born-calibrated.json")
    m.sha256                          # stamp this into every output
    quantity(m, "n_bg_GaAs_per_m3")   # SI value; the unit is the suffix of the key
    materials(m)                      # (m_star, epsilon_r, g_star, source): drop-in for DisScreening.load_materials
    check_stamp(m, upstream_dict)     # refuse an upstream output made with another model

The validated state is immutable: a `FrozenModel` holds only the hash, the exact file text (an immutable `String`) and the path.
`m.body` and `body(m)` return a fresh parse each time (after re-checking the hash), so no stage can change a value under the hash.

Applies the same rules as the Python reader (`src/sample-model/sample_model.py`, the only writer): format line; sha256 over the exact
body bytes; the canonical byte form (re-serialised here with Python's json conventions and float repr); the closed key registry
`registry.json` with its domain of validity; every cross-field rule of `_validate`; the parent binding (the embedded parent body hashes
to the recorded parent hash, is itself a valid model, and the child differs from it only by the recorded fit or scale factor); the
forward-code binding.  The physics check of a calibrated model (the file's own inputs reproduce the stated mobility through the
dis-donors-2 forward model) needs the Python forward model: it is delegated to `src/sample-model/verify.py` (once per hash and process);
if that verifier cannot run, the file is refused.
"""
module SampleModel

using SHA, JSON3

export load_sample_model, quantity, materials, check_stamp, body, FrozenModelError

struct FrozenModelError <: Exception
    msg::String
end
Base.showerror(io::IO, e::FrozenModelError) = print(io, "FrozenModelError: ", e.msg)

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const REGISTRY = JSON3.read(read(joinpath(@__DIR__, "registry.json"), String))
const VERSION_ = Int(REGISTRY.version)
const HEADER = Regex("\\A\\{\"format\":\"fqhe-sample-model\",\"version\":$(VERSION_),\"sha256\":\"([0-9a-f]{64})\",\"model\":")
const TRAILER = "\n}\n"
const RESIDUAL_MAX = Float64(REGISTRY.calibration_relative_residual_max)
const PYTHON = joinpath(ROOT, ".venv", "bin", "python")
const VERIFIER = joinpath(@__DIR__, "verify.py")
const VERIFIED = Dict{Tuple{String,String},Bool}()       # (model sha, forward-code sha) => true after a successful delegated check

struct FrozenModel
    sha256::String
    raw::String           # exact file text; Julia Strings are immutable
    path::String
end

_fail(where, msg) = throw(FrozenModelError("$where: $msg"))
_header(h) = "{\"format\":\"fqhe-sample-model\",\"version\":$(VERSION_),\"sha256\":\"$h\",\"model\":"

# ------------------------------------------------------------------ immutable access
function _body_text(m::FrozenModel)
    t = m.raw[ncodeunits(_header(m.sha256))+1:end-ncodeunits(TRAILER)]
    bytes2hex(sha256(t)) == m.sha256 || _fail(m.path, "content hash mismatch in memory")
    return t
end
"A fresh parse of the body (a defensive copy): mutating it changes nothing in the model."
body(m::FrozenModel) = parse_json(_body_text(m))
Base.getproperty(m::FrozenModel, s::Symbol) = s === :body ? body(m) : getfield(m, s)
Base.propertynames(::FrozenModel) = (:sha256, :raw, :path, :body)

"SI value of a registered quantity."
function quantity(m::FrozenModel, key::AbstractString)
    haskey(REGISTRY.quantities, Symbol(key)) || throw(KeyError(key))
    q = body(m)["quantities"]
    haskey(q, key) || throw(KeyError(key))
    return Float64(q[key]["value"])
end

"Material constants of the model, in the shape of DisScreening.load_materials (m_star in units of m_e)."
materials(m::FrozenModel) = (m_star=quantity(m, "m_star_over_m_e_dimensionless"), epsilon_r=quantity(m, "epsilon_r_dimensionless"),
                             g_star=quantity(m, "g_star_dimensionless"), source="sample-model $(m.sha256)")

"Refuse an upstream output (a Dict / JSON object with `sample_model_sha256`) that was made with another model."
function check_stamp(m::FrozenModel, upstream; what="upstream output")
    got = try
        String(upstream["sample_model_sha256"])
    catch
        nothing
    end
    got == m.sha256 || throw(FrozenModelError("$what was made with sample model $(repr(got)), not with the loaded $(m.sha256); re-run it"))
    return nothing
end

# ------------------------------------------------------------------ canonical form (Python json.dumps(sort_keys, indent=1, ensure_ascii=False))
todict(x::JSON3.Object) = Dict{String,Any}(String(k) => todict(v) for (k, v) in pairs(x))
todict(x::JSON3.Array) = Any[todict(v) for v in x]
todict(x) = x

"Python's repr of a float (shortest round trip; fixed notation iff -4 < decimal exponent <= 16)."
function pyfloat(x::Float64)
    isfinite(x) || throw(FrozenModelError("non-finite number"))
    x == 0 && return signbit(x) ? "-0.0" : "0.0"
    s = string(abs(x))                                     # shortest round-trip digits (Ryu)
    mant, ex = occursin('e', s) ? (split(s, 'e')[1], parse(Int, split(s, 'e')[2])) : (s, 0)
    ip, fp = occursin('.', mant) ? (split(mant, '.')[1], split(mant, '.')[2]) : (mant, "")
    digs = ip * fp
    decpt = length(ip) + ex                                # x = 0.digs * 10^decpt
    nlead = length(digs) - length(lstrip(digs, '0'))
    digs = rstrip(digs[nlead+1:end], '0'); decpt -= nlead
    n = length(digs)
    out = if -4 < decpt <= 16
        decpt <= 0 ? "0." * "0"^(-decpt) * digs : decpt >= n ? digs * "0"^(decpt - n) * ".0" : digs[1:decpt] * "." * digs[decpt+1:end]
    else
        e = decpt - 1
        (n == 1 ? digs : digs[1:1] * "." * digs[2:end]) * "e" * (e < 0 ? "-" : "+") * lpad(string(abs(e)), 2, '0')
    end
    return signbit(x) ? "-" * out : out
end

function pystring(io::IO, s::AbstractString)
    print(io, '"')
    for c in s
        if c == '"'; print(io, "\\\"")
        elseif c == '\\'; print(io, "\\\\")
        elseif c == '\n'; print(io, "\\n")
        elseif c == '\r'; print(io, "\\r")
        elseif c == '\t'; print(io, "\\t")
        elseif c == '\b'; print(io, "\\b")
        elseif c == '\f'; print(io, "\\f")
        elseif UInt32(c) < 0x20; print(io, "\\u", lpad(string(UInt32(c), base=16), 4, '0'))
        else print(io, c)
        end
    end
    print(io, '"')
end

function pyjson(io::IO, x, lvl::Int)
    if x isa AbstractDict
        isempty(x) && return print(io, "{}")
        print(io, "{\n")
        ks = sort!(collect(String.(keys(x))))
        for (i, k) in enumerate(ks)
            print(io, " "^(lvl + 1)); pystring(io, k); print(io, ": "); pyjson(io, x[k], lvl + 1)
            print(io, i < length(ks) ? ",\n" : "\n")
        end
        print(io, " "^lvl, "}")
    elseif x isa AbstractVector
        isempty(x) && return print(io, "[]")
        print(io, "[\n")
        for (i, v) in enumerate(x)
            print(io, " "^(lvl + 1)); pyjson(io, v, lvl + 1)
            print(io, i < length(x) ? ",\n" : "\n")
        end
        print(io, " "^lvl, "]")
    elseif x isa AbstractString; pystring(io, x)
    elseif x isa Bool; print(io, x ? "true" : "false")
    elseif x === nothing; print(io, "null")
    elseif x isa Integer; print(io, string(x))
    elseif x isa AbstractFloat; print(io, pyfloat(Float64(x)))
    else throw(FrozenModelError("unsupported JSON value $(typeof(x))"))
    end
end
canonical(x) = (io = IOBuffer(); pyjson(io, x, 0); String(take!(io)))

# ------------------------------------------------------------------ strict JSON parser (keeps 2.0 a Float64 and 2 an Int, refuses duplicate keys)
struct _P; s::String; i::Base.RefValue{Int}; end
_peek(p::_P) = p.i[] <= ncodeunits(p.s) ? codeunit(p.s, p.i[]) : 0x00
function _ws(p::_P)
    while _peek(p) in (0x20, 0x0a, 0x0d, 0x09); p.i[] += 1; end
end
_perr(p::_P, msg) = throw(FrozenModelError("JSON parse error at byte $(p.i[]): $msg"))
function _expect(p::_P, lit::String)
    n = ncodeunits(lit)
    (p.i[] + n - 1 <= ncodeunits(p.s) && p.s[p.i[]:p.i[]+n-1] == lit) || _perr(p, "expected $lit")
    p.i[] += n
end
function _value(p::_P)
    _ws(p); c = _peek(p)
    if c == UInt8('{')
        p.i[] += 1; d = Dict{String,Any}(); _ws(p)
        _peek(p) == UInt8('}') && (p.i[] += 1; return d)
        while true
            _ws(p); _peek(p) == UInt8('"') || _perr(p, "expected a key")
            k = _string(p); _ws(p); _expect(p, ":")
            haskey(d, k) && _perr(p, "duplicate key $k")
            d[k] = _value(p); _ws(p)
            c2 = _peek(p); p.i[] += 1
            c2 == UInt8('}') && return d
            c2 == UInt8(',') || _perr(p, "expected , or }")
        end
    elseif c == UInt8('[')
        p.i[] += 1; a = Any[]; _ws(p)
        _peek(p) == UInt8(']') && (p.i[] += 1; return a)
        while true
            push!(a, _value(p)); _ws(p)
            c2 = _peek(p); p.i[] += 1
            c2 == UInt8(']') && return a
            c2 == UInt8(',') || _perr(p, "expected , or ]")
        end
    elseif c == UInt8('"'); return _string(p)
    elseif c == UInt8('t'); _expect(p, "true"); return true
    elseif c == UInt8('f'); _expect(p, "false"); return false
    elseif c == UInt8('n'); _expect(p, "null"); return nothing
    else
        m = match(r"\G-?(0|[1-9][0-9]*)(\.[0-9]+)?([eE][-+]?[0-9]+)?", p.s, p.i[])
        (m === nothing || isempty(m.match)) && _perr(p, "unexpected character")
        p.i[] += ncodeunits(m.match)
        return (m.captures[2] === nothing && m.captures[3] === nothing) ? parse(Int, m.match) : parse(Float64, m.match)
    end
end
function _string(p::_P)
    p.i[] += 1; io = IOBuffer()
    while true
        p.i[] > ncodeunits(p.s) && _perr(p, "unterminated string")
        c = _peek(p)
        if c == UInt8('"'); p.i[] += 1; return String(take!(io))
        elseif c == UInt8('\\')
            e = codeunit(p.s, p.i[] + 1); p.i[] += 2
            if e == UInt8('u')
                u = parse(UInt32, p.s[p.i[]:p.i[]+3], base=16); p.i[] += 4
                if 0xd800 <= u <= 0xdbff
                    _expect(p, "\\u"); l = parse(UInt32, p.s[p.i[]:p.i[]+3], base=16); p.i[] += 4
                    u = 0x10000 + ((u - 0xd800) << 10) + (l - 0xdc00)
                end
                print(io, Char(u))
            else
                r = Dict(UInt8('"') => '"', UInt8('\\') => '\\', UInt8('/') => '/', UInt8('b') => '\b', UInt8('f') => '\f',
                         UInt8('n') => '\n', UInt8('r') => '\r', UInt8('t') => '\t')
                haskey(r, e) || _perr(p, "bad escape")
                print(io, r[e])
            end
        elseif c < 0x20; _perr(p, "control character in string")
        else write(io, c); p.i[] += 1
        end
    end
end
function parse_json(s::String)
    p = _P(s, Ref(1)); v = _value(p); _ws(p)
    p.i[] == ncodeunits(s) + 1 || _perr(p, "trailing data")
    return v
end

# ------------------------------------------------------------------ the reader
function load_sample_model(path::AbstractString)
    s = read(path, String)
    return _from_text(s, String(path))
end

function _from_text(s::String, where::String)
    m = match(HEADER, s)
    (m === nothing || !endswith(s, TRAILER)) && _fail(where, "not a frozen sample-model file")
    stored = String(m.captures[1])
    bt = s[ncodeunits(m.match)+1:end-ncodeunits(TRAILER)]
    actual = bytes2hex(sha256(bt))
    actual == stored || _fail(where, "content hash mismatch (stored $stored, body $actual)")
    b = try
        parse_json(bt)
    catch e
        _fail(where, "body is not JSON ($(sprint(showerror, e)))")
    end
    canonical(b) == bt || _fail(where, "body is not in canonical form (written by something other than sample_model._freeze)")
    validate(b, where)
    _verify_lineage(b, where)
    _verify_physics(b, stored, where, s)
    return FrozenModel(stored, s, where)
end

"Unit of a quantity key from its suffix (longest suffix first), or nothing."
function unit_of_key(key::AbstractString)
    sufs = sort([String(k) for k in keys(REGISTRY.unit_suffixes)]; by=length, rev=true)
    for s in sufs
        endswith(key, "_" * s) && return String(REGISTRY.unit_suffixes[Symbol(s)])
    end
    return nothing
end

_isnum(v) = v isa Real && !(v isa Bool) && isfinite(v)
_isstr(v) = v isa AbstractString && !isempty(strip(v))
in_domain(key, v) = (d = REGISTRY.domain[Symbol(key)]; _isnum(v) && Float64(d[1]) <= v <= Float64(d[2]))
_keyset(d) = Set(keys(d))
const TOP = Set(["format", "version", "sample", "name", "provenance", "hypotheses", "quantities", "model", "calibration", "lineage", "bound_to_forward_code"])
const QFIELDS = Set(["value", "unit", "status", "source"]); const QOPT = Set(["hypothesis", "note"])
const HFIELDS = Set(["origin", "statement", "basis", "error", "independent_of_stated_mobility"])
const MODEL = Set(["well_structure", "envelope", "donor_statistics", "donor_reduction", "background_geometry", "approximation", "roughness",
                   "mechanisms", "mechanisms_excluded", "background_state"])
const CALFIELDS = Set(["fitted_to", "target_value_m2_per_Vs", "target_source", "mechanisms_included", "mechanisms_excluded",
                       "excluded_absorbed_into_n_bg", "approximation", "approximation_status", "forward_code", "gate_attestation",
                       "parent_sha256", "mu_reproduced_m2_per_Vs", "relative_residual", "inversion"])
const LINFIELDS = Set(["operation", "parent_sha256", "params", "parent_body"])
_strs(x) = String[String(v) for v in x]

function validate(b, where)
    b isa Dict || _fail(where, "body is not an object")
    _keyset(b) == TOP || _fail(where, "top-level keys must be exactly $(sort(collect(TOP)))")
    (b["format"] == String(REGISTRY.format) && b["version"] === VERSION_) || _fail(where, "format/version")
    (_isstr(b["sample"]) && _isstr(b["name"])) || _fail(where, "sample and name must be nonblank strings")
    hyps = b["hypotheses"]
    (hyps isa Dict && !isempty(hyps)) || _fail(where, "hypotheses must be a nonempty object")
    for (hid, h) in hyps
        startswith(hid, "H_") || _fail(where, "hypothesis id $hid must start with H_")
        (h isa Dict && _keyset(h) == HFIELDS) || _fail(where, "hypothesis $hid fields")
        h["origin"] in ("sheet", "request", "derived") || _fail(where, "hypothesis $hid: origin")
        (_isstr(h["statement"]) && _isstr(h["error"]) && h["basis"] isa Vector && !isempty(h["basis"]) && all(_isstr, h["basis"])) ||
            _fail(where, "hypothesis $hid: statement, error and a nonempty basis are required")
        h["independent_of_stated_mobility"] isa Bool || _fail(where, "hypothesis $hid: independent_of_stated_mobility must be a boolean")
    end
    used = Set{String}()
    qs = b["quantities"]; qs isa Dict || _fail(where, "quantities must be an object")
    for (k, e) in qs
        haskey(REGISTRY.quantities, Symbol(k)) || _fail(where, "quantity key $k is not registered")
        (e isa Dict && issubset(QFIELDS, _keyset(e)) && issubset(_keyset(e), union(QFIELDS, QOPT))) || _fail(where, "quantity $k: fields")
        u = unit_of_key(k)
        e["unit"] == u || _fail(where, "quantity $k: unit $(e["unit"]) does not match its key (expected $u)")
        _isnum(e["value"]) || _fail(where, "quantity $k: value is not a finite number")
        in_domain(k, e["value"]) || _fail(where, "quantity $k = $(e["value"]) is outside the domain of validity $(collect(REGISTRY.domain[Symbol(k)]))")
        e["status"] in _strs(REGISTRY.statuses) || _fail(where, "quantity $k: status")
        _isstr(e["source"]) || _fail(where, "quantity $k: source")
        (!haskey(e, "note") || _isstr(e["note"])) || _fail(where, "quantity $k: note must be a nonblank string")
        (e["status"] in ("modelled", "calibrated") && !(get(e, "hypothesis", nothing) in keys(hyps))) &&
            _fail(where, "quantity $k: a $(e["status"]) value must name a hypothesis of this file")
        if haskey(e, "hypothesis")
            e["hypothesis"] in keys(hyps) || _fail(where, "quantity $k: hypothesis not in this file")
            push!(used, e["hypothesis"])
        end
    end
    for k in _strs(REGISTRY.always_required)
        haskey(qs, k) || _fail(where, "required quantity $k missing")
    end
    mo = b["model"]; (mo isa Dict && _keyset(mo) == MODEL) || _fail(where, "model must have exactly $(sort(collect(MODEL)))")
    for (slot, allowed) in pairs(REGISTRY.choices)
        c = mo[String(slot)]
        (c isa Dict && _keyset(c) == Set(["value", "hypothesis"])) || _fail(where, "model.$slot must be {value, hypothesis}")
        c["value"] in _strs(allowed) || _fail(where, "model.$slot = $(c["value"]) not in $(_strs(allowed))")
        sc = get(REGISTRY.stated_choices, slot, nothing)
        stated = sc === nothing ? nothing : get(sc, Symbol(c["value"]), nothing)
        if stated !== nothing
            c["hypothesis"] == String(stated) || _fail(where, "model.$slot = $(c["value"]) rests on $stated, not on $(c["hypothesis"])")
        else
            c["hypothesis"] in keys(hyps) || _fail(where, "model.$slot: hypothesis $(c["hypothesis"]) not in this file")
            push!(used, c["hypothesis"])
        end
    end
    mech, excl = mo["mechanisms"], mo["mechanisms_excluded"]
    allm = _strs(REGISTRY.mechanisms)
    (mech isa Vector && excl isa Vector) || _fail(where, "mechanisms lists must be arrays")
    (mech == [x for x in allm if x in mech] && excl == [x for x in allm if x in excl] && Set(vcat(mech, excl)) == Set(allm) &&
     isempty(intersect(Set(mech), Set(excl)))) || _fail(where, "mechanisms $mech / excluded $excl must partition $allm (in registry order)")
    ("remote" in mech && "background" in mech) || _fail(where, "remote and background are always modelled")
    rough = mo["roughness"]["value"] == "included"
    rough == ("roughness" in mech) || _fail(where, "model.roughness and the mechanism list disagree")
    for k in _strs(REGISTRY.roughness_keys)
        haskey(qs, k) == rough || _fail(where, "quantity $k must be present exactly when roughness is included")
    end
    st = mo["background_state"]
    st in _strs(REGISTRY.background_states) || _fail(where, "background_state $st")
    bgk = _strs(REGISTRY.background_keys)
    if st == "pending_calibration"
        any(haskey(qs, k) for k in bgk) && _fail(where, "a model pending calibration carries no background density")
        b["calibration"] === nothing || _fail(where, "a model pending calibration has no calibration block")
    else
        all(haskey(qs, k) for k in bgk) || _fail(where, "background_state $st needs both background densities")
        g, a = qs["n_bg_GaAs_per_m3"], qs["n_bg_AlGaAs_per_m3"]
        g["status"] == a["status"] || _fail(where, "the two background densities must have the same status")
        g["status"] == (st == "calibrated" ? "calibrated" : "modelled") || _fail(where, "background status must match background_state $st")
        a["value"] == g["value"] * qs["bg_AlGaAs_over_GaAs_dimensionless"]["value"] ||
            _fail(where, "n_bg_AlGaAs_per_m3 must equal n_bg_GaAs_per_m3 x bg_AlGaAs_over_GaAs_dimensionless (as written)")
    end
    for (k, e) in qs
        (e["status"] == "calibrated" && !(k in bgk)) && _fail(where, "only the background density can be calibrated ($k)")
    end
    cal = b["calibration"]; lin = b["lineage"]
    (lin isa Dict && _keyset(lin) == LINFIELDS) || _fail(where, "lineage must be exactly $(sort(collect(LINFIELDS)))")
    if st == "calibrated"
        (cal isa Dict && _keyset(cal) == CALFIELDS) || _fail(where, "a calibrated model needs a calibration block with exactly $(sort(collect(CALFIELDS)))")
        cal["fitted_to"] in _strs(REGISTRY.calibration_fitted_to) || _fail(where, "calibration.fitted_to $(repr(cal["fitted_to"])) is not allowed")
        (haskey(qs, "mu_B0_m2_per_Vs") && qs["mu_B0_m2_per_Vs"]["status"] == "stated") || _fail(where, "a calibrated model must carry the stated mobility it was fitted to")
        cal["target_value_m2_per_Vs"] == qs["mu_B0_m2_per_Vs"]["value"] || _fail(where, "calibration target differs from the stated mobility")
        (cal["mechanisms_included"] == mech && cal["mechanisms_excluded"] == excl) || _fail(where, "calibration mechanisms differ from the model's mechanisms")
        cal["approximation"] == mo["approximation"]["value"] || _fail(where, "calibration approximation differs from the model's")
        cal["parent_sha256"] == lin["parent_sha256"] || _fail(where, "calibration.parent_sha256 differs from lineage")
        b["bound_to_forward_code"] == cal["forward_code"] || _fail(where, "bound_to_forward_code must equal calibration.forward_code")
        (_isnum(cal["mu_reproduced_m2_per_Vs"]) && _isnum(cal["relative_residual"])) || _fail(where, "calibration: reproduced mobility and residual must be numbers")
        (cal["relative_residual"] == cal["mu_reproduced_m2_per_Vs"] / cal["target_value_m2_per_Vs"] - 1.0 && abs(cal["relative_residual"]) <= RESIDUAL_MAX) ||
            _fail(where, "calibration residual $(cal["relative_residual"]) is inconsistent or exceeds $RESIDUAL_MAX")
        inv = cal["inversion"]
        (inv isa Dict && _keyset(inv) == Set(["reasoning", "error"]) && _isstr(inv["reasoning"]) && _isstr(inv["error"])) ||
            _fail(where, "calibration.inversion must be {reasoning, error} (provenance of the inversion)")
        _isstr(cal["gate_attestation"]) || _fail(where, "calibration.gate_attestation is required")
    elseif cal !== nothing
        _fail(where, "only a calibrated model has a calibration block")
    end
    lin["params"] isa Dict || _fail(where, "lineage.params must be an object")
    op = lin["operation"]
    op in _strs(REGISTRY.operations) || _fail(where, "lineage.operation $op")
    if op == "build"
        (lin["parent_sha256"] === nothing && lin["parent_body"] === nothing && isempty(lin["params"])) || _fail(where, "a built model has no parent")
    else
        (lin["parent_sha256"] isa String && occursin(r"\A[0-9a-f]{64}\z", lin["parent_sha256"]) && lin["parent_body"] isa String) ||
            _fail(where, "a $op model must carry its parent's sha256 and the parent's exact body (lineage.parent_body)")
    end
    if op == "calibrate"
        st == "calibrated" || _fail(where, "a calibrate lineage must give a calibrated model")
        lin["params"] == Dict{String,Any}("fitted_to" => cal["fitted_to"]) || _fail(where, "calibrate lineage params must be {fitted_to}")
    end
    (st == "calibrated" && op != "calibrate") && _fail(where, "a calibrated model must come from calibrate (with its verified parent)")
    if op == "scale_background"
        st == "modelled" || _fail(where, "a scaled-background model is modelled")
        p = lin["params"]
        (_keyset(p) == Set(["factor", "parent_background_state"]) && _isnum(p["factor"]) && p["factor"] > 0 && p["factor"] != 1.0 &&
         p["parent_background_state"] in ("calibrated", "modelled")) || _fail(where, "scale_background params")
    end
    bf = b["bound_to_forward_code"]
    (bf === nothing || (bf isa Dict && _keyset(bf) == Set(["path", "sha256"]))) || _fail(where, "bound_to_forward_code must be null or {path, sha256}")
    (st == "pending_calibration" && bf !== nothing) && _fail(where, "a pending model is not bound to forward code")
    (op == "build" && bf !== nothing) && _fail(where, "a built model is not bound to forward code")
    (op == "scale_background" && lin["params"]["parent_background_state"] == "calibrated" && bf === nothing) &&
        _fail(where, "a variant of a calibrated model stays bound to the calibration's forward code")
    # every hypothesis a BUILT model records is used; a derived model carries its verified parent's hypotheses unchanged (_verify_lineage)
    unused = op == "build" ? [h for h in keys(hyps) if !(h in used) && hyps[h]["origin"] != "derived"] : String[]
    isempty(unused) || _fail(where, "hypotheses $(sort(unused)) are recorded but used by no quantity or model choice")
    return nothing
end

# ------------------------------------------------------------------ parent binding (structural equivalent of the Python re-derivation)
_without(d::Dict, ks...) = (c = deepcopy(d); for k in ks; delete!(c, k); end; c)

function _verify_lineage(b, where)
    lin = b["lineage"]; op = lin["operation"]
    op == "build" && return nothing
    pb = lin["parent_body"]
    bytes2hex(sha256(pb)) == lin["parent_sha256"] || _fail(where, "lineage.parent_body does not hash to lineage.parent_sha256 (embedded parent altered)")
    parent = _from_text(_header(lin["parent_sha256"]) * pb * TRAILER, where * " (embedded parent)")
    P = body(parent); C = b
    pst = P["model"]["background_state"]
    bgk = _strs(REGISTRY.background_keys)
    dif(what) = _fail(where, "the model is not its verified parent plus the recorded $op (differs at $what)")
    for k in ("format", "version", "sample", "provenance")
        C[k] == P[k] || dif(k)
    end
    _without(C["model"], "background_state") == _without(P["model"], "background_state") || dif("model")
    # quantities: every parent quantity unchanged (the stated mobility's note may change); only the background densities differ
    qa, qb = C["quantities"], P["quantities"]
    Set(keys(_without(qa, bgk...))) == Set(keys(_without(qb, bgk...))) || dif("quantities (keys)")
    for (k, e) in qb
        k in bgk && continue
        (k == "mu_B0_m2_per_Vs" ? _without(qa[k], "note") == _without(e, "note") : qa[k] == e) || dif("quantities.$k")
    end
    newh = setdiff(Set(keys(C["hypotheses"])), Set(keys(P["hypotheses"])))
    all(C["hypotheses"][h] == P["hypotheses"][h] for h in keys(P["hypotheses"])) || dif("hypotheses")
    length(newh) == 1 || dif("hypotheses (exactly one derived hypothesis is added)")
    hid = first(newh)
    C["hypotheses"][hid]["origin"] == "derived" || dif("hypotheses.$hid")
    all(qa[k]["hypothesis"] == hid for k in bgk) || dif("background hypothesis")
    if op == "calibrate"
        pst == "pending_calibration" || _fail(where, "the parent of a calibrated model must be pending calibration")
        hid == "H_background_calibrated" || dif("hypotheses.$hid")
        cal = C["calibration"]
        (cal["target_value_m2_per_Vs"] == qb["mu_B0_m2_per_Vs"]["value"] && cal["mechanisms_included"] == P["model"]["mechanisms"] &&
         cal["approximation"] == P["model"]["approximation"]["value"] && cal["excluded_absorbed_into_n_bg"] == !isempty(P["model"]["mechanisms_excluded"])) || dif("calibration")
    else
        pst == lin["params"]["parent_background_state"] || _fail(where, "parent_background_state differs from the parent's")
        f = Float64(lin["params"]["factor"])
        qa["n_bg_GaAs_per_m3"]["value"] == qb["n_bg_GaAs_per_m3"]["value"] * f || dif("quantities.n_bg_GaAs_per_m3 (not parent x factor)")
        all(qa[k]["status"] == "modelled" for k in bgk) || dif("background status")
        C["bound_to_forward_code"] == P["bound_to_forward_code"] || dif("bound_to_forward_code")
        hid == replace("H_nbg_scale_" * pyfloat(f), "." => "p") || dif("hypotheses.$hid")
    end
    return nothing
end

# ------------------------------------------------------------------ forward-code binding and the delegated physics check
function _verify_physics(b, sha, where, text)
    b["model"]["background_state"] == "calibrated" || return nothing
    bound = b["bound_to_forward_code"]
    cur = bytes2hex(sha256(read(joinpath(ROOT, String(REGISTRY.forward_code_path)))))
    (bound["path"] == String(REGISTRY.forward_code_path) && bound["sha256"] == cur) ||
        _fail(where, "stale: background fitted with forward code $(bound["sha256"]), current forward code $cur; re-calibrate")
    haskey(VERIFIED, (sha, cur)) && return nothing
    isfile(PYTHON) || _fail(where, "cannot run the physics check of a calibrated model (no $PYTHON); refusing")
    tmp = tempname() * ".json"
    write(tmp, text)
    out = try
        read(ignorestatus(`$PYTHON $VERIFIER $tmp`), String)
    finally
        rm(tmp; force=true)
    end
    res = try
        JSON3.read(last(split(strip(out), '\n')))
    catch
        _fail(where, "physics check could not run (verifier output: $(repr(out)))")
    end
    (res[:ok] === true && res[:sha256] == sha) || _fail(where, "physics check (Python reference reader) refused it: $(get(res, :error, "?"))")
    VERIFIED[(sha, cur)] = true
    return nothing
end

end # module
