"""
    SampleModel — minimal Julia reader of FROZEN sample-model files (node sample-model).

    include("src/sample-model/SampleModel.jl"); using .SampleModel
    m = load_sample_model("runs/sample-model/csathy-711/central-born-calibrated.json")
    m.sha256                       # stamp this into every output
    quantity(m, "n_bg_GaAs_per_m3") # SI value; the unit is the suffix of the key

Verifies the format line, the sha256 over the exact body bytes (no re-serialisation), and the closed key registry
`src/sample-model/registry.json` (unit suffix, unit field, finite number, status, required keys, background state, mechanisms).
It does NOT build, calibrate or evaluate models: the writer is `src/sample-model/sample_model.py` (one writer).
"""
module SampleModel

using SHA, JSON3

export load_sample_model, quantity, FrozenModelError

struct FrozenModelError <: Exception
    msg::String
end
Base.showerror(io::IO, e::FrozenModelError) = print(io, "FrozenModelError: ", e.msg)

const REGISTRY = JSON3.read(read(joinpath(@__DIR__, "registry.json"), String))
const HEADER = r"\A\{\"format\":\"fqhe-sample-model\",\"version\":1,\"sha256\":\"([0-9a-f]{64})\",\"model\":"
const TRAILER = "\n}\n"

struct FrozenModel
    sha256::String
    body::Dict{String,Any}
    path::String
end

_fail(where, msg) = throw(FrozenModelError("$where: $msg"))

"Unit of a quantity key from its suffix (longest suffix first), or nothing."
function unit_of_key(key::AbstractString)
    sufs = sort([String(k) for k in keys(REGISTRY.unit_suffixes)]; by=length, rev=true)
    for s in sufs
        endswith(key, "_" * s) && return String(REGISTRY.unit_suffixes[Symbol(s)])
    end
    return nothing
end

_isnum(v) = v isa Real && !(v isa Bool) && isfinite(v)

todict(x::JSON3.Object) = Dict{String,Any}(String(k) => todict(v) for (k, v) in pairs(x))
todict(x::JSON3.Array) = Any[todict(v) for v in x]
todict(x) = x

function load_sample_model(path::AbstractString)
    raw = read(path)
    s = String(copy(raw))
    m = match(HEADER, s)
    (m === nothing || !endswith(s, TRAILER)) && _fail(path, "not a frozen sample-model file")
    stored = String(m.captures[1])
    start = ncodeunits(m.match) + 1
    body_bytes = raw[start:end-ncodeunits(TRAILER)]
    actual = bytes2hex(sha256(body_bytes))
    actual == stored || _fail(path, "content hash mismatch (stored $stored, body $actual)")
    body = try
        todict(JSON3.read(String(copy(body_bytes))))
    catch e
        _fail(path, "body is not JSON ($e)")
    end
    validate(body, path)
    return FrozenModel(stored, body, String(path))
end

function validate(b::Dict, where)
    (get(b, "format", nothing) == String(REGISTRY.format) && get(b, "version", nothing) == REGISTRY.version) || _fail(where, "format/version")
    qs = get(b, "quantities", nothing); qs isa Dict || _fail(where, "quantities missing")
    regq = Set(String(k) for k in keys(REGISTRY.quantities))
    for (k, e) in qs
        k in regq || _fail(where, "quantity key $k is not registered")
        e isa Dict || _fail(where, "quantity $k is not an object")
        u = unit_of_key(k)
        get(e, "unit", nothing) == u || _fail(where, "quantity $k: unit $(get(e, "unit", nothing)) does not match its key (expected $u)")
        _isnum(get(e, "value", nothing)) || _fail(where, "quantity $k: value is not a finite number")
        get(e, "status", nothing) in String.(REGISTRY.statuses) || _fail(where, "quantity $k: status")
        (get(e, "source", "") isa String && !isempty(strip(e["source"]))) || _fail(where, "quantity $k: source")
    end
    for k in REGISTRY.always_required
        haskey(qs, String(k)) || _fail(where, "required quantity $k missing")
    end
    mo = get(b, "model", nothing); mo isa Dict || _fail(where, "model missing")
    st = get(mo, "background_state", nothing)
    st in String.(REGISTRY.background_states) || _fail(where, "background_state $st")
    hasbg = [haskey(qs, String(k)) for k in REGISTRY.background_keys]
    if st == "pending_calibration"
        any(hasbg) && _fail(where, "a model pending calibration carries no background density")
    else
        all(hasbg) || _fail(where, "background_state $st needs both background densities")
        want = st == "calibrated" ? "calibrated" : "modelled"
        all(qs[String(k)]["status"] == want for k in REGISTRY.background_keys) || _fail(where, "background status must be $want")
        st == "calibrated" && !(get(b, "calibration", nothing) isa Dict) && _fail(where, "a calibrated model needs a calibration block")
    end
    mech = get(mo, "mechanisms", nothing)
    allm = String.(REGISTRY.mechanisms)
    (mech isa Vector && all(x -> x in allm, mech) && "remote" in mech && "background" in mech) || _fail(where, "mechanisms $mech")
    for k in REGISTRY.roughness_keys
        haskey(qs, String(k)) == ("roughness" in mech) || _fail(where, "roughness quantities and mechanisms disagree")
    end
    return nothing
end

"SI value of a registered quantity."
function quantity(m::FrozenModel, key::AbstractString)
    haskey(m.body["quantities"], key) || throw(KeyError(key))
    return Float64(m.body["quantities"][key]["value"])
end

end # module
