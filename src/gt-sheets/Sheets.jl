"""
Sheets — Julia reader for data/samples/<sample>/sheet.toml (schema: data/samples/SCHEMA.md), mirror of src/gt-sheets/sheets.py.

    include("src/gt-sheets/Sheets.jl"); using .Sheets
    sh = Sheets.load("data/samples/csathy-711/sheet.toml")
    Sheets.input(sh, "electrons.n_per_cm2")        # stated value, or throws NotStated
    Sheets.input_si(sh, "electrons.n_per_cm2")     # SI
    Sheets.get_si(sh, "structure.donor_sheet_density_per_cm2")   # nothing: not stated (never a modelled value)
    Sheets.hypothesis(sh, "H_donor_sheet")         # Hypothesis (is_modelled = true)

Inputs, calculated values, modelled hypotheses, trace metadata and context are separate fields; a modelled value is never returned by `input`.
"""
module Sheets

using TOML, Printf, Unicode

export SheetError, NotStated, Sheet, Hypothesis, Calculated, load, input, input_si, get_si, hypothesis, calculated, dump, supplier_of, calibrated

const HERE = @__DIR__
const REGISTRY = TOML.parsefile(joinpath(HERE, "registry.toml"))
const NOT_STATED = REGISTRY["schema"]["not_stated"]
const TOP_KEYS = Set(["schema", "sources", "identity", "inputs", "calculated", "trace", "modelled", "context"])
const CHECK_STATUS = ("pending", "pass", "fail", "not possible")

# The CLOSED set of allowed `check.against` values, defined once in registry.toml [check_targets] (same set as sheets.py).  Exact membership only;
# the normalisation below is used to NAME the intended member in an error message, never to accept a spelling.
norm_target(s) = strip(replace(Unicode.normalize(String(s); compat = true, casefold = true), r"\s+" => " "))
const ALLOWED_TARGETS = Set{String}(vcat(String.(REGISTRY["check_targets"]["fixed"]),
    [REGISTRY["check_targets"]["input_prefix"] * sec * "." * k for (sec, keys_) in REGISTRY["inputs"] for k in keys(keys_)]))
const NORM_TARGETS = Dict{String,String}(norm_target(a) => a for a in ALLOWED_TARGETS)

struct SheetError <: Exception; msg::String; end
Base.showerror(io::IO, e::SheetError) = print(io, "SheetError: ", e.msg)
struct NotStated <: Exception; path::String; end
Base.showerror(io::IO, e::NotStated) = print(io, "NotStated: input ", repr(e.path), " is not stated by the sample's source; use hypothesis(...) explicitly if a modelled value is wanted")

struct InputValue
    path::String; value::Any; source::String; approx::Bool; note::String
end
struct Calculated
    name::String; value::Float64; unit::String; expr::String; uses::Vector{String}; reference_plane::String
end
struct Hypothesis
    name::String; fills::Vector{String}; interprets::Vector{String}; statement::String; unit::Union{Nothing,String}
    value::Any; scan::Union{Nothing,Vector{Any}}; central::Any; reasoning::String; basis::Vector{String}; error::String
    check::Dict{String,Any}; independent_of_stated_mobility::Bool
    is_modelled::Bool
    entry_kind::String; supplies::Vector{String}; uses_calculated::Union{Nothing,String}; params::Dict{String,Any}
    calibrated_on::Union{Nothing,Dict{String,Any}}
end
struct Sheet
    path::String
    identity::Dict{String,Any}; sources::Dict{String,Any}; context::Dict{String,Any}; trace::Dict{String,Any}
    inputs::Dict{String,InputValue}; not_stated::Vector{String}; layers::Union{Nothing,Vector{Dict{String,Any}}}
    calculated::Dict{String,Calculated}; hypotheses::Dict{String,Hypothesis}
end

isnum(v) = v isa Real && !(v isa Bool)
fail(path, msg) = throw(SheetError("$path: $msg"))

function check_source(source, sources, where_)
    m = match(r"^([A-Za-z0-9\-]+)[ :,;(]", source * " ")
    (m === nothing || !haskey(sources, m.captures[1])) && fail(where_, "source $(repr(source)) must start with a source code defined in [sources]")
    (occursin(r"\bH_[A-Za-z0-9_]+", source) || occursin("[modelled", source)) && fail(where_, "an input source must not refer to a modelled hypothesis")
end

# --- expression evaluator for [calculated]: numbers, + - * /, parentheses, T("layer"), I("section.key")
function evalexpr(ex, T, I)
    ex isa Number && return Float64(ex)
    if ex isa Expr
        if ex.head == :call
            f = ex.args[1]
            if f == :+ && length(ex.args) >= 3          # Julia parses a + b + c as one n-ary call
                return sum(evalexpr(a, T, I) for a in ex.args[2:end])
            elseif f == :* && length(ex.args) >= 3
                return prod(evalexpr(a, T, I) for a in ex.args[2:end])
            elseif f in (:-, :/) && length(ex.args) == 3
                a, b = evalexpr(ex.args[2], T, I), evalexpr(ex.args[3], T, I)
                return f == :- ? a - b : a / b
            elseif f == :- && length(ex.args) == 2
                return -evalexpr(ex.args[2], T, I)
            elseif f in (:T, :I) && length(ex.args) == 2 && ex.args[2] isa String
                return f == :T ? T(ex.args[2]) : I(ex.args[2])
            end
        end
    end
    throw(SheetError("unsupported syntax in calculated expression: $ex"))
end

function load(path::AbstractString)
    raw = TOML.parsefile(path)
    extra = setdiff(keys(raw), TOP_KEYS)
    isempty(extra) || fail(path, "unknown top-level tables $(sort(collect(extra)))")
    get(get(raw, "schema", Dict()), "version", nothing) == REGISTRY["schema"]["version"] || fail(path, "[schema] version must be $(REGISTRY["schema"]["version"])")
    sources = Dict{String,Any}(get(raw, "sources", Dict()))
    isempty(sources) && fail(path, "[sources] is empty")
    for (c, s) in sources
        (haskey(s, "cite") && haskey(s, "local")) || fail(path, "source $c needs `cite` and `local`")
    end
    identity = Dict{String,Any}(get(raw, "identity", Dict()))
    haskey(identity, "name") || fail(path, "[identity] name missing")

    # inputs
    reg = REGISTRY["inputs"]; rawin = get(raw, "inputs", Dict())
    for sec in keys(rawin); haskey(reg, sec) || fail(path, "[inputs.$sec] is not a registered input section"); end
    inputs = Dict{String,InputValue}(); notstated = String[]; layers = nothing
    for (sec, keys_) in reg
        have = get(rawin, sec, Dict())
        for k in keys(have); haskey(keys_, k) || fail(path, "inputs.$sec.$k is not a registered input key (calculated, trace-derived or modelled values do not belong in [inputs])"); end
        for (k, spec) in keys_
            p = "$sec.$k"
            if !haskey(have, k)
                spec["core"] && fail(path, "core input $p missing (write the string \"$NOT_STATED\" if the source does not state it)")
                continue
            end
            v = have[k]
            if v == NOT_STATED; push!(notstated, p); continue; end
            if spec["kind"] == "layers"
                (v isa Vector && !isempty(v)) || fail(path, "inputs.$p must be \"$NOT_STATED\" or an array of layer tables")
                layers = load_layers(v, sources, path); continue
            end
            (v isa Dict && issubset(keys(v), ("value", "source", "approx", "note")) && haskey(v, "value") && haskey(v, "source")) || fail(path, "inputs.$p must be \"$NOT_STATED\" or a record {value, source[, approx, note]}")
            check_source(v["source"], sources, "$path: inputs.$p")
            val = v["value"]
            spec["kind"] == "number" && !isnum(val) && fail(path, "inputs.$p.value must be a number")
            spec["kind"] == "numbers" && !(val isa Vector && !isempty(val) && all(isnum, val)) && fail(path, "inputs.$p.value must be a list of numbers")
            spec["kind"] == "text" && (!(val isa String) || val == NOT_STATED || isempty(val)) && fail(path, "inputs.$p.value must be non-empty text")
            occursin(r"\bH_[A-Za-z0-9_]+", string(get(v, "note", ""))) && fail(path, "inputs.$p: note refers to a hypothesis")
            inputs[p] = InputValue(p, val, v["source"], get(v, "approx", false), get(v, "note", ""))
        end
    end
    if layers !== nothing && haskey(inputs, "structure.well_width_nm")
        wells = [l for l in layers if l["role"] == "well"]
        w = inputs["structure.well_width_nm"].value
        (length(wells) == 1 && abs(wells[1]["thickness_nm"] - w) <= 1e-12) || fail(path, "structure.well_width_nm must equal the thickness of the single layer with role 'well'")
    end

    # calculated
    layer_nm(name) = begin
        layers === nothing && throw(NotStated("structure.layers"))
        for l in layers; l["name"] == name && return Float64(l["thickness_nm"]); end
        throw(SheetError("$path: no layer named $(repr(name))"))
    end
    calc = Dict{String,Calculated}()
    for (name, c) in get(raw, "calculated", Dict())
        w_ = "$path: calculated.$name"
        for k in ("value", "unit", "expr", "uses", "reference_plane"); haskey(c, k) || fail(w_, "missing $k"); end
        isnum(c["value"]) || fail(w_, "value must be a number")
        used = String.(c["uses"])
        for u in used
            if startswith(u, "layer:"); layer_nm(u[7:end])
            else haskey(inputs, u) || fail(w_, "uses $(repr(u)), which is not a stated input"); end
        end
        T(n) = ("layer:" * n in used) ? layer_nm(n) : fail(w_, "expr uses layer $(repr(n)) that is not listed in `uses`")
        I(p) = (p in used) ? Float64(inputs[p].value) : fail(w_, "expr uses input $(repr(p)) that is not listed in `uses`")
        v = evalexpr(Meta.parse(c["expr"]), T, I)
        abs(v - c["value"]) <= 1e-9 * max(1.0, abs(v)) || fail(w_, "stored value $(c["value"]) != expr $(c["expr"]) = $v")
        calc[name] = Calculated(name, Float64(c["value"]), c["unit"], c["expr"], used, c["reference_plane"])
    end

    # modelled
    is_stated(p) = haskey(inputs, p) || (p == "structure.layers" && layers !== nothing)
    hyps = Dict{String,Hypothesis}(); supplied_by = Dict{String,String}()
    allowed = Set(["fills", "interprets", "supplies", "uses_calculated", "params", "kind", "calibrated_on", "statement", "reasoning", "basis",
                   "error", "check", "independent_of_stated_mobility", "value", "scan", "central", "unit"])
    for (name, h) in get(raw, "modelled", Dict())
        w_ = "$path: modelled.$name"
        occursin(r"^H_[A-Za-z0-9_]+$", name) || fail(w_, "hypothesis names are H_<name>")
        for k in ("fills", "statement", "reasoning", "basis", "error", "check", "independent_of_stated_mobility"); haskey(h, k) || fail(w_, "missing $k"); end
        extra = setdiff(keys(h), allowed)
        isempty(extra) || fail(w_, "unknown fields $(sort(collect(extra)))")
        (haskey(h, "value") != haskey(h, "scan")) || fail(w_, "give exactly one of `value` or `scan`")
        entry_kind = get(h, "kind", "hypothesis")
        entry_kind in ("hypothesis", "calibrated") || fail(w_, "kind must be 'hypothesis' or 'calibrated'")
        for p in get(h, "interprets", String[]); is_stated(p) || fail(w_, "interprets $(repr(p)), which is not a stated input"); end
        (h["basis"] isa Vector && !isempty(h["basis"])) || fail(w_, "`basis` must be a non-empty list")
        for b in h["basis"]
            m = match(r"^([A-Za-z0-9\-]+)[ :,;(]", b * " ")
            (m === nothing || !haskey(sources, m.captures[1])) && fail(w_, "basis entry $(repr(b)) must start with a source code from [sources]")
        end
        for p in h["fills"]
            sec, _, key = partition3(p)
            haskey(get(reg, sec, Dict()), key) || fail(w_, "fills $(repr(p)) is not a registered input key")
            is_stated(p) && fail(w_, "fills $(repr(p)), but that input is STATED by the source; a modelled value may not shadow a stated input")
            (p in notstated) || fail(w_, "fills $(repr(p)), which the sheet does not mark \"$NOT_STATED\" (only inputs marked \"$NOT_STATED\" can be filled)")
        end
        for q in get(h, "supplies", String[])
            haskey(REGISTRY["model_quantities"], q) || fail(w_, "supplies $(repr(q)), which is not in the registry [model_quantities]")
            haskey(supplied_by, q) && fail(w_, "supplies $(repr(q)), already supplied by $(supplied_by[q])")
            supplied_by[q] = name
        end
        uc = get(h, "uses_calculated", nothing)
        (uc === nothing || haskey(calc, uc)) || fail(w_, "uses_calculated $(repr(uc)) is not a [calculated] value of this sheet")
        (!haskey(h, "params") || h["params"] isa Dict) || fail(w_, "params must be a table")
        ck = h["check"]
        for k in ("method", "against", "status", "result"); haskey(ck, k) || fail(w_, "check.$k missing"); end
        (ck["against"] isa AbstractString && String(ck["against"]) in ALLOWED_TARGETS) || begin
            near = ck["against"] isa AbstractString ? get(NORM_TARGETS, norm_target(ck["against"]), nothing) : nothing
            fail(w_, "check.against $(repr(ck["against"])) is not one of the allowed check targets (registry [check_targets])" * (near === nothing ? "" : "; it looks like a non-canonical spelling of $(repr(near))") * "; put explanations in check.method / check.result")
        end
        any(s -> startswith(ck["status"], s), CHECK_STATUS) || fail(w_, "check.status must start with one of $CHECK_STATUS")
        (!haskey(h, "scan") || (h["scan"] isa Vector && !isempty(h["scan"]))) || fail(w_, "scan must be a non-empty list")
        h["independent_of_stated_mobility"] isa Bool || fail(w_, "independent_of_stated_mobility must be true/false")
        cal = nothing
        if entry_kind == "calibrated"
            cal = get(h, "calibrated_on", nothing)
            (cal isa Dict && Set(keys(cal)) == Set(["quantity", "label", "source"])) || fail(w_, "a calibrated entry needs calibrated_on = {quantity, label, source}")
            (is_stated(cal["quantity"]) && cal["quantity"] != "structure.layers") || fail(w_, "calibrated_on.quantity $(repr(cal["quantity"])) must be a STATED input")
            check_source(cal["source"], sources, "$w_: calibrated_on.source")
            (haskey(h, "value") && isnum(h["value"])) || fail(w_, "a calibrated entry carries exactly one number in `value` (no scan)")
            (!isempty(get(h, "supplies", String[])) || !isempty(h["fills"])) || fail(w_, "a calibrated entry must say what it supplies")
            (cal["quantity"] == "electrons.mobility_cm2_per_Vs" && h["independent_of_stated_mobility"]) && fail(w_, "an entry calibrated on the stated mobility must have independent_of_stated_mobility = false")
            ck["against"] == "input:" * cal["quantity"] && fail(w_, "a calibrated entry cannot be checked against the quantity it was calibrated on")
        elseif haskey(h, "calibrated_on")
            fail(w_, "calibrated_on only belongs to kind = 'calibrated'")
        end
        hyps[name] = Hypothesis(name, String.(h["fills"]), String.(get(h, "interprets", String[])), h["statement"], get(h, "unit", nothing),
                                get(h, "value", nothing), haskey(h, "scan") ? Vector{Any}(h["scan"]) : nothing, get(h, "central", nothing),
                                h["reasoning"], String.(h["basis"]), h["error"], Dict{String,Any}(ck), h["independent_of_stated_mobility"], true,
                                entry_kind, String.(get(h, "supplies", String[])), uc, Dict{String,Any}(get(h, "params", Dict{String,Any}())),
                                cal === nothing ? nothing : Dict{String,Any}(cal))
    end
    for (name, h) in hyps
        h.entry_kind == "calibrated" || continue
        q = h.calibrated_on["quantity"]
        for (n2, h2) in hyps
            n2 != name && h2.check["against"] == "input:" * q && fail(path, "modelled.$n2 is checked against input:$q, which modelled.$name is calibrated on (it is no longer a check)")
        end
    end
    trace = Dict{String,Any}(get(raw, "trace", Dict()))
    for (n, t) in trace; haskey(t, "file") || fail(path, "[trace.$n] needs `file`"); end
    return Sheet(String(path), identity, sources, Dict{String,Any}(get(raw, "context", Dict())), trace, inputs, sort(notstated), layers, calc, hyps)
end

function partition3(p)
    i = findfirst('.', p)
    i === nothing ? (p, "", "") : (p[1:i-1], ".", p[i+1:end])
end

function load_layers(v, sources, path)
    spec = REGISTRY["layers"]; names = Set{String}(); out = Dict{String,Any}[]
    for (i, l) in enumerate(v)
        w_ = "$path: layers[$(i-1)]"
        for k in spec["required"]; haskey(l, k) || fail(w_, "missing $k"); end
        extra = setdiff(keys(l), Set(vcat(spec["required"], spec["optional"])))
        isempty(extra) || fail(w_, "unknown fields $(sort(collect(extra)))")
        l["role"] in spec["roles"] || fail(w_, "role $(repr(l["role"])) not allowed")
        l["name"] in names && fail(w_, "duplicate layer name $(l["name"])")
        push!(names, l["name"])
        check_source(l["source"], sources, w_)
        if !(l["role"] in ("delta_doping", "substrate"))
            t = get(l, "thickness_nm", nothing)
            (isnum(t) && t > 0) || haskey(l, "period") || fail(w_, "thickness_nm must be a stated positive number")
        end
        if haskey(l, "al_fraction"); (isnum(l["al_fraction"]) && 0 <= l["al_fraction"] <= 1) || fail(w_, "al_fraction out of [0,1]"); end
        push!(out, Dict{String,Any}(l))
    end
    return out
end

# --- accessors
function input_record(sh::Sheet, path)
    haskey(sh.inputs, path) && return sh.inputs[path]
    sec, _, key = partition3(path)
    haskey(get(REGISTRY["inputs"], sec, Dict()), key) && throw(NotStated(path))
    throw(SheetError("$(repr(path)) is not an input key (modelled values are reached only through hypothesis())"))
end
input(sh::Sheet, path) = input_record(sh, path).value
function input_si(sh::Sheet, path)
    rec = input_record(sh, path)
    sec, _, key = partition3(path); spec = REGISTRY["inputs"][sec][key]
    f = Float64(spec["si_factor"]); off = Float64(get(spec, "si_offset", 0.0))
    return rec.value isa Vector ? [f * x + off for x in rec.value] : f * rec.value + off
end
get_si(sh::Sheet, path; default = nothing) = try input_si(sh, path) catch e; e isa NotStated ? default : rethrow() end
hypothesis(sh::Sheet, name) = sh.hypotheses[name]
calculated(sh::Sheet, name) = sh.calculated[name]
hypotheses_for(sh::Sheet, path) = [h for h in values(sh.hypotheses) if path in h.fills]
supplier_of(sh::Sheet, quantity) = (for h in values(sh.hypotheses); quantity in h.supplies && return h; end; nothing)
calibrated(sh::Sheet) = Dict(n => h for (n, h) in sh.hypotheses if h.entry_kind == "calibrated")

fmt(v) = isnum(v) ? @sprintf("%.12g", Float64(v)) : string(v)
function dump(sh::Sheet)
    out = String[]
    for p in sort(collect(keys(sh.inputs)))
        v = sh.inputs[p].value
        push!(out, "input $p = " * (v isa Vector ? join(fmt.(v), ",") : fmt(v)))
    end
    for p in sort(sh.not_stated); push!(out, "not_stated $p"); end
    if sh.layers !== nothing
        for l in sh.layers; push!(out, "layer $(l["name"]) $(l["role"]) $(l["material"]) $(fmt(get(l, "thickness_nm", "no single thickness")))"); end
    end
    for n in sort(collect(keys(sh.calculated))); push!(out, "calculated $n = $(fmt(sh.calculated[n].value))"); end
    for n in sort(collect(keys(sh.hypotheses)))
        h = sh.hypotheses[n]
        tail = h.scan !== nothing ? "scan=" * join(fmt.(h.scan), ",") : "value=" * (h.value isa Vector ? join(fmt.(h.value), ",") : fmt(h.value))
        par = join(["$k:$(fmt(h.params[k]))" for k in sort(collect(keys(h.params)))], ";")
        cal = h.calibrated_on === nothing ? "" : " calibrated_on=" * h.calibrated_on["quantity"]
        push!(out, "hypothesis $n kind=$(h.entry_kind) fills=$(join(h.fills, ",")) interprets=$(join(h.interprets, ",")) supplies=$(join(h.supplies, ",")) uses_calculated=$(h.uses_calculated === nothing ? "" : h.uses_calculated) params=$par$cal " * tail)
    end
    return join(out, "\n")
end

end # module
