# Energy function of the clean electron liquid at fixed B, as a function of filling ν.
#
# Representation: μ(ν) = ∂F/∂ν is piecewise linear between breakpoints ν[1] < … < ν[K+1],
# with left/right limits μL[k] ≤ μR[k] at each breakpoint. A jump Δ_μ = μR−μL > 0 is a cusp of F,
# i.e. an incompressible filling; Δ_μ is the electron CHEMICAL-POTENTIAL JUMP (addition minus
# removal energy per electron at fixed B), NOT the dictionary charge gap Δ_c (elementary pair
# energy). Under th-gaps' unbinding/charge-counting hypotheses Δ_μ = D·Δ_c at ν = p/D
# (th-gaps step ⟨2⟩4; dictionary "Charge gap"). Box ends: μL[1] = −Inf, μR[end] = +Inf
# (ν is confined to [ν[1], ν[K+1]]: the normal cone of the box).
#
# Units: μ in the solver's energy unit (E_C unless stated); ν dimensionless.
# F(ν) = ∫ μ dν is the energy per flux quantum (energy per area = F/(2π ℓ_B²)).

struct EnergyFunction
    ν::Vector{Float64}
    μL::Vector{Float64}
    μR::Vector{Float64}
    label::String          # provenance; synthetic inputs must say SYNTHETIC
    # INNER constructor: every construction path (the table constructor below, `add_jump`, a direct
    # four-argument call) enforces the invariants the solver and the certificate rely on, exactly (no
    # tolerance): ≥ 2 strictly increasing finite fillings, equal lengths, box ends μL[1] = −Inf and
    # μR[end] = +Inf, every other limit finite, and NON-NEGATIVE jumps μR[k] − μL[k] ≥ 0 (a negative jump
    # makes the functional non-convex). The arrays are copied (no aliasing of the caller's vectors).
    function EnergyFunction(ν::Vector{Float64}, μL::Vector{Float64}, μR::Vector{Float64}, label::String)
        n = length(ν)
        (length(μL) == n && length(μR) == n) || error("ν, μL, μR differ in length")
        n >= 2 || error("a table needs at least two distinct fillings")
        all(isfinite, ν) || error("non-finite ν in table")
        all(diff(ν) .> 0) || error("ν breakpoints must be strictly increasing")
        (μL[1] == -Inf && μR[n] == Inf) ||
            error("box ends must be μL[1] = −Inf and μR[end] = +Inf (got $(μL[1]), $(μR[n]))")
        for k in 1:n
            (k == 1 || isfinite(μL[k])) && (k == n || isfinite(μR[k])) ||
                error("non-finite μ limit at ν = $(ν[k]) (only the box-end limits may be infinite)")
            # EXACT test: a jump of −2⁻⁵⁵ changes the exact minimiser and is not absorbed by any tolerance
            μR[k] >= μL[k] ||
                error("negative jump of μ at ν = $(ν[k]): μR − μL = $(μR[k] - μL[k]) < 0; non-convex energy function refused")
        end
        new(copy(ν), copy(μL), copy(μR), label)
    end
end

nseg(ef::EnergyFunction) = length(ef.ν) - 1
slope(ef::EnergyFunction, k::Int) = (ef.μL[k+1] - ef.μR[k]) / (ef.ν[k+1] - ef.ν[k])

"""
    EnergyFunction(νs, μs; label)

Build from a table of (ν, μ) rows sorted by ν. A ν that appears twice in a row marks a jump: the
first μ is the left limit, the second the right limit. Requires strictly increasing distinct ν and
non-negative jumps (a negative jump makes the functional non-convex; refused).
"""
function EnergyFunction(νs::AbstractVector, μs::AbstractVector; label::AbstractString="unlabelled")
    length(νs) == length(μs) || error("ν and μ tables differ in length")
    ν = Float64[]; μL = Float64[]; μR = Float64[]
    i = 1
    while i <= length(νs)
        v = Float64(νs[i])
        if i < length(νs) && νs[i+1] == νs[i]
            (i + 2 <= length(νs) && νs[i+2] == νs[i]) && error("ν = $v appears more than twice")
            push!(ν, v); push!(μL, μs[i]); push!(μR, μs[i+1]); i += 2
        else
            push!(ν, v); push!(μL, μs[i]); push!(μR, μs[i]); i += 1
        end
    end
    length(ν) >= 2 || error("a table needs at least two distinct fillings")
    all(isfinite, ν) || error("non-finite ν in table")
    all(diff(ν) .> 0) || error("ν breakpoints must be strictly increasing")
    all(isfinite, μL) && all(isfinite, μR) || error("non-finite μ in table")
    (νs[1] == νs[2] || νs[end] == νs[end-1]) &&
        error("a jump at a box end (first/last ν repeated) is meaningless: refused")
    for k in eachindex(ν)
        # EXACT test (review round 2, issue 4): a jump of -2^-55 changes the exact minimiser and is
        # not absorbed by any tolerance. Rounded input that gives μR < μL by one ulp must be fixed
        # by the producer.
        μR[k] >= μL[k] ||
            error("negative jump of μ at ν = $(ν[k]): μR − μL = $(μR[k] - μL[k]) < 0; non-convex energy function refused")
    end
    μL[1] = -Inf; μR[end] = Inf
    EnergyFunction(ν, μL, μR, String(label))
end

"Maximal negative slope dμ/dν (≥ 0); 0 for a convex F."
weak_convexity(ef::EnergyFunction) = max(0.0, maximum(-slope(ef, k) for k in 1:nseg(ef)))

"""
    jumps(ef; mingap=0) -> vector of (ν, μL, μR, jump)

Interior jumps of μ (incompressible fillings), excluding the box ends; `jump` = Δ_μ = μR − μL, the
chemical-potential jump (not Δ_c; see the header). Only jumps > mingap are returned.
"""
function jumps(ef::EnergyFunction; mingap=0.0)
    out = NamedTuple{(:ν, :μL, :μR, :jump),NTuple{4,Float64}}[]
    for k in 2:length(ef.ν)-1
        g = ef.μR[k] - ef.μL[k]
        g > mingap && push!(out, (ν=ef.ν[k], μL=ef.μL[k], μR=ef.μR[k], jump=g))
    end
    out
end

"The jump Δ_μ of `ef` at filling νf (0.0 if νf is not a breakpoint with a jump)."
function jump_at(ef::EnergyFunction, νf::Float64; atol=1e-12)
    for k in 2:length(ef.ν)-1
        abs(ef.ν[k] - νf) <= atol && return (ν=ef.ν[k], μL=ef.μL[k], μR=ef.μR[k], jump=ef.μR[k] - ef.μL[k])
    end
    (ν=νf, μL=NaN, μR=NaN, jump=0.0)
end

"Subdifferential [lo, hi] of F at ν (exact breakpoint ⇒ the jump interval)."
function subdiff(ef::EnergyFunction, v::Float64)
    ν = ef.ν
    (isnan(v) || v < ν[1] || v > ν[end]) && return (NaN, NaN)
    k = searchsortedlast(ν, v)
    if ν[k] == v
        return (ef.μL[k], ef.μR[k])
    end
    m = ef.μR[k] + slope(ef, k) * (v - ν[k])
    return (m, m)
end

"μ at ν (midpoint of the subdifferential; finite at the box ends by one-sided limit)."
function mu(ef::EnergyFunction, v::Float64)
    lo, hi = subdiff(ef, v)
    isinf(lo) && return hi
    isinf(hi) && return lo
    (lo + hi) / 2
end

"Primitive F(ν) = ∫_{ν[1]}^{ν} μ dν' (piecewise quadratic)."
function Fprim(ef::EnergyFunction, v::Float64)
    ν = ef.ν; acc = 0.0
    for k in 1:nseg(ef)
        a = ν[k]; b = min(ν[k+1], v)
        b <= a && break
        s = slope(ef, k)
        acc += ef.μR[k] * (b - a) + 0.5 * s * (b - a)^2
    end
    acc
end

"Return a new energy function with μ shifted by +Δ for ν > νf (a synthetic μ jump Δ_μ = Δ at νf)."
function add_jump(ef::EnergyFunction, νf::Float64, Δ::Float64; label=ef.label)
    Δ >= 0 || error("jump must be ≥ 0")
    ef.ν[1] < νf < ef.ν[end] || error("jump outside table")
    rows_ν = Float64[]; rows_μ = Float64[]
    inserted = false
    for k in eachindex(ef.ν)
        v = ef.ν[k]
        if !inserted && νf < v
            # insert the jump inside segment k-1
            m = ef.μR[k-1] + slope(ef, k - 1) * (νf - ef.ν[k-1])
            push!(rows_ν, νf, νf); push!(rows_μ, m, m + Δ); inserted = true
        end
        sh = (v > νf) ? Δ : 0.0
        if v == νf
            push!(rows_ν, v, v); push!(rows_μ, ef.μL[k], ef.μR[k] + Δ); inserted = true
        else
            lo = isinf(ef.μL[k]) ? ef.μR[k] : ef.μL[k]
            hi = isinf(ef.μR[k]) ? ef.μL[k] : ef.μR[k]
            if lo == hi
                push!(rows_ν, v); push!(rows_μ, lo + sh)
            else
                push!(rows_ν, v, v); push!(rows_μ, lo + sh, hi + sh)
            end
        end
    end
    EnergyFunction(rows_ν, rows_μ; label=label)
end

# ---------------------------------------------------------------------------------------------
# T = 0 density map n0(w): the filling at local electrochemical potential w, i.e. the inverse of
# μ(ν) (a monotone staircase-with-ramps). Stored as a sum of ramps and steps in w:
#   n0(w) = ν[1] + Σ_j r_j (w - w_j)_+ + Σ_j h_j θ(w - w_j).
# Requires a convex F (μ nondecreasing): H5 needs a monotone T=0 μ(ν) to define n0. A descending
# branch is refused here even when the Hartree term stabilises the full grid objective (H4); in that
# case supply a finite-temperature free-energy table f(ν,T) directly (format v1, kT_EC > 0).
function n0_pieces(ef::EnergyFunction)
    weak_convexity(ef) == 0 || error("thermal smoothing needs a nondecreasing μ(ν)")
    rw = Float64[]; rc = Float64[]; sw = Float64[]; sh = Float64[]
    for k in 1:nseg(ef)
        dν = ef.ν[k+1] - ef.ν[k]
        a = ef.μR[k]; b = ef.μL[k+1]
        if b > a
            push!(rw, a, b); push!(rc, dν / (b - a), -dν / (b - a))
        else
            push!(sw, a); push!(sh, dν)
        end
    end
    (rw=rw, rc=rc, sw=sw, sh=sh)
end

softplus(x) = x > 30 ? x + log1p(exp(-x)) : log1p(exp(x))
logistic(x) = x >= 0 ? 1 / (1 + exp(-x)) : exp(x) / (1 + exp(x))

"n0(w) at T = 0 (right-continuous at steps)."
function n0(ef::EnergyFunction, w::Float64)
    p = n0_pieces(ef); n = ef.ν[1]
    for j in eachindex(p.rw); n += p.rc[j] * max(w - p.rw[j], 0.0); end
    for j in eachindex(p.sw); n += w >= p.sw[j] ? p.sh[j] : 0.0; end
    n
end

"""
    nT(ef, w, kT)

Thermally smoothed density map n_T(w) = ∫ n0(w+s) k_T(s) ds with the Fermi kernel
k_T(s) = (4kT)⁻¹ sech²(s/2kT) — exact for independent particles with the T=0 density of states
dn0/dw ("rigid effective DOS", hypothesis H5 in nodes/dis-screening.md); a MODEL for the
interacting liquid. Midgap thermal occupation then scales as exp(−Δ_μ/(2kT)) (Δ_μ the μ jump);
identifying that with a transport activation energy needs further physics. Closed form:
ramps → kT·softplus, steps → logistic.
"""
function nT(p, ν1::Float64, w::Float64, kT::Float64)
    n = ν1
    @inbounds for j in eachindex(p.rw)
        x = (w - p.rw[j]) / kT
        n += p.rc[j] * kT * softplus(x)
    end
    @inbounds for j in eachindex(p.sw)
        n += p.sh[j] * logistic((w - p.sw[j]) / kT)
    end
    n
end
nT(ef::EnergyFunction, w::Float64, kT::Float64) = nT(n0_pieces(ef), ef.ν[1], w, kT)

"""
    thermal_smooth(ef, kT; pts_per_kT=48, margin=40)

The T>0 energy function under H5: tabulate μ_T(ν) = n_T⁻¹(ν) on a fine w-grid and return it as a
(jump-free) EnergyFunction. Interpolation error is O((kT/pts_per_kT)² μ'') in μ.
"""
function thermal_smooth(ef::EnergyFunction, kT::Float64; pts_per_kT=48, margin=40.0, maxpts=2_000_000)
    (isfinite(kT) && DOMAIN.kT[1] <= kT <= DOMAIN.kT[2]) ||
        refuse("kT/E_C = $kT outside $(DOMAIN.kT) (thermal_smooth)")
    check_table_domain(ef)
    p = n0_pieces(ef)
    corners = sort(vcat(p.rw, p.sw))
    wlo = corners[1] - margin * kT; whi = corners[end] + margin * kT
    # adaptive grid: fine (kT/pts) within margin·kT of any corner, coarser elsewhere
    ws = Float64[]
    h = kT / pts_per_kT
    w = wlo
    while w < whi
        push!(ws, w)
        d = minimum(abs(w - c) for c in corners)
        w += d < margin * kT ? h : max(h, 0.05 * (d - margin * kT) + h)
        length(ws) > maxpts && error("thermal_smooth: too many points; raise kT or lower pts_per_kT")
    end
    push!(ws, whi)
    νs = Float64[]; μs = Float64[]
    for w in ws
        n = nT(p, ef.ν[1], w, kT)
        if isempty(νs) || n > νs[end] + 1e-13 * max(1.0, abs(n))
            push!(νs, n); push!(μs, w)
        end
    end
    EnergyFunction(νs, μs; label=ef.label * " | thermally smoothed (H5) kT=$(kT)")
end

# ---------------------------------------------------------------------------------------------
# Construction helpers

"""
    ef_from_dos_boxes(levels, widths, degeneracies; νmin=0, νmax=sum(degeneracies), label)

T=0 μ(ν) for independent levels with box-shaped (flat-top) density of states: level j holds
filling deg_j spread uniformly over energies [E_j − W_j/2, E_j + W_j/2]. Overlapping boxes add.
Gaps between boxes become jumps of μ. Returns an EnergyFunction on [0, Σ deg].
"""
function ef_from_dos_boxes(E::AbstractVector, W::AbstractVector, deg::AbstractVector; label)
    all(W .> 0) || error("box widths must be > 0")
    corners = sort(unique(vcat(E .- W ./ 2, E .+ W ./ 2)))
    n(w) = sum(deg[j] * clamp((w - (E[j] - W[j] / 2)) / W[j], 0, 1) for j in eachindex(E))
    νs = Float64[]; μs = Float64[]
    for c in corners
        v = n(c)
        if !isempty(νs) && abs(v - νs[end]) < 1e-12
            # plateau: keep left end of the plateau as left limit, this corner as right limit
            if length(νs) >= 2 && νs[end-1] == νs[end]
                μs[end] = c
            else
                push!(νs, νs[end]); push!(μs, c)
            end
        else
            push!(νs, v); push!(μs, c)
        end
    end
    νs[1] = 0.0
    EnergyFunction(νs, μs; label=label)
end

# ---------------------------------------------------------------------------------------------
# File format "dis-screening energy-function v1" (proposed interface for node cl-gaps; see
# nodes/dis-screening.md, "Energy-function file format"). Header lines `# key = value` (TOML values),
# then the CSV header `nu,mu` or `nu,mu,mu_err`, then rows sorted by nu; a repeated nu marks a jump
# (left limit first, right limit second).

const EF_FORMAT = "dis-screening energy-function v1"
const EF_REQUIRED = ("format", "quantity", "mu_unit", "kT_EC", "label", "source")

"""
    load_energy_function(path; strict=true) -> (ef, meta::Dict)

Read a μ(ν) table in format v1. With strict=true (default) the FULL schema is validated and any
violation is an error: the keys $(join(EF_REQUIRED, ", ")) are required; `format` must equal
"$(EF_FORMAT)", `quantity` "mu", `mu_unit` "E_C"; `kT_EC` a finite number ≥ 0 (a real, not a string
or Bool); `label` and `source` non-empty strings; `B_T`, if present, a finite number > 0; the CSV
header line must be present, exactly `nu,mu` or `nu,mu,mu_err`, before the first data row; all
metadata lines (`# key = value`) come BEFORE the CSV header, each key at most once, each value valid
TOML (no fallback to a raw string; a bare word such as `# quantity = mu` is an error); every
data row has exactly as many fields as the header, every field parses as a finite Float64 (and
`mu_err` ≥ 0); at least 2 rows. With strict=false only the table itself is parsed (data rows may
carry 2 or 3 fields but must be finite numbers). The optional column mu_err (1σ, same unit) is
returned in meta["mu_err"] (one entry per row); the solver ignores it. The table is then built by
`EnergyFunction` (strictly increasing ν except repeated jump ν, jumps ≥ 0 exactly).
"""
function load_energy_function(path::AbstractString; strict::Bool=true)
    νs = Float64[]; μs = Float64[]; errs = Float64[]
    meta = Dict{String,Any}()
    header = nothing
    nrows = 0
    for (ln, line) in enumerate(eachline(path))
        s = strip(line)
        isempty(s) && continue
        if startswith(s, "#")
            body = strip(s[2:end])
            m = match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+)$", body)
            if m !== nothing
                key = String(m[1]); val = String(strip(m[2]))
                if strict
                    # strict v1: metadata only BEFORE the CSV header, each key once, every value valid TOML
                    (header === nothing && nrows == 0) ||
                        error("$path:$ln: metadata line `$key = ...` after the CSV header or data rows")
                    haskey(meta, key) && error("$path:$ln: duplicate header key `$key`")
                    meta[key] = try
                        TOML.parse("v = " * val)["v"]
                    catch
                        error("$path:$ln: value of header key `$key` is not valid TOML: `$val`")
                    end
                else
                    meta[key] = try
                        TOML.parse("v = " * val)["v"]
                    catch
                        strip(val, '"')
                    end
                end
            end
            continue
        end
        if header === nothing && occursin(r"^[A-Za-z]", s)
            header = String.(strip.(split(s, ',')))
            header in (["nu", "mu"], ["nu", "mu", "mu_err"]) ||
                error("$path:$ln: CSV header must be exactly `nu,mu` or `nu,mu,mu_err`, got `$s`")
            continue
        end
        f = String.(strip.(split(s, ',')))
        if strict
            header === nothing && error("$path:$ln: data row before the CSV header line (`nu,mu[,mu_err]`)")
            length(f) == length(header) ||
                error("$path:$ln: row has $(length(f)) fields, header has $(length(header))")
        else
            length(f) in (2, 3) || error("$path:$ln: row must have 2 or 3 fields")
        end
        vals = map(x -> something(tryparse(Float64, x), NaN), f)
        all(isfinite, vals) || error("$path:$ln: non-numeric or non-finite field in `$s`")
        push!(νs, vals[1]); push!(μs, vals[2])
        if length(vals) == 3
            vals[3] >= 0 || error("$path:$ln: mu_err must be ≥ 0")
            push!(errs, vals[3])
        end
        nrows += 1
    end
    length(errs) in (0, nrows) || error("$path: mu_err present in only some rows")
    nrows >= 2 || error("$path: fewer than 2 data rows")
    if strict
        for k in EF_REQUIRED
            haskey(meta, k) || error("$path: required header key `$k` missing")
        end
        meta["format"] == EF_FORMAT || error("$path: format must be \"$(EF_FORMAT)\"")
        meta["quantity"] == "mu" || error("$path: quantity must be \"mu\"")
        meta["mu_unit"] == "E_C" || error("$path: mu_unit must be \"E_C\"")
        kT = meta["kT_EC"]
        (kT isa Real && !(kT isa Bool) && isfinite(kT) && kT >= 0) ||
            error("$path: kT_EC must be a finite number ≥ 0, got $(repr(kT))")
        for k in ("label", "source")
            (meta[k] isa AbstractString && !isempty(strip(meta[k]))) ||
                error("$path: header key `$k` must be a non-empty string")
        end
        if haskey(meta, "B_T")
            B = meta["B_T"]
            (B isa Real && !(B isa Bool) && isfinite(B) && B > 0) ||
                error("$path: B_T must be a finite number > 0, got $(repr(B))")
        end
        header === nothing && error("$path: CSV header line `nu,mu[,mu_err]` missing")
    end
    isempty(errs) || (meta["mu_err"] = errs)
    label = "file:" * path * " | " * string(get(meta, "label", "unlabelled"))
    EnergyFunction(νs, μs; label=label), meta
end

"""
    write_energy_function(path, ef; kT_EC=0.0, source, extra=Dict())

Write `ef` in format v1 (μ in E_C). `extra` adds further header keys (TOML-serialisable values).
"""
function write_energy_function(path::AbstractString, ef::EnergyFunction; kT_EC=0.0,
                               source="dis-screening (test/demo)", extra=Dict{String,Any}())
    hdr = Dict{String,Any}("format" => EF_FORMAT, "quantity" => "mu", "mu_unit" => "E_C",
                           "kT_EC" => Float64(kT_EC), "label" => ef.label, "source" => source)
    merge!(hdr, extra)
    open(path, "w") do io
        for k in sort(collect(keys(hdr)))
            buf = IOBuffer(); TOML.print(buf, Dict("v" => hdr[k]))
            println(io, "# ", k, " = ", strip(String(take!(buf)))[5:end])
        end
        println(io, "nu,mu")
        for k in eachindex(ef.ν)
            lo = isinf(ef.μL[k]) ? ef.μR[k] : ef.μL[k]
            hi = isinf(ef.μR[k]) ? ef.μL[k] : ef.μR[k]
            println(io, repr(ef.ν[k]), ",", repr(lo))
            hi != lo && println(io, repr(ef.ν[k]), ",", repr(hi))
        end
    end
end
