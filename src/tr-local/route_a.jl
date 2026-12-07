"""
    route_a.jl

Route A interface connecting local filling maps `nu(r)` (from node `dis-screening`:
`runs/dis-screening/<case>/nu.csv` + `sidecar.toml`, or in-memory matrices) with a pluggable
local constitutive law `sigma(nu, T)` to produce Hall-bar (`Rxx`, `Rxy`) or periodic-box
(`sigma_eff`, `rho_eff`) transport outputs.

PROVENANCE NOTE:
On an incompressible plateau at filling `nu_p`, the quantised Hall conductivity is
`sigma_xy = -sign(B) * nu_p * (e^2/h)` (dictionary sign convention) and `sigma_xx` is
thermally activated `~ exp(-Delta_act / (2 k_B T))`. The prefactor and the inter-plateau
local constitutive law are NOT derived from the microscopic model of record; all built-in
constitutive laws below are explicitly marked `status = "modelled"`.
"""

"""
    FillingMap

2D local filling-factor grid `nu[i, j]` on `[0, Lx] × [0, Ly]` (row `i` ↔ `x`, col `j` ↔ `y`),
matching the layout of `src/dis-screening/io.jl`.
"""
struct FillingMap
    nu::Matrix{Float64}
    Lx::Float64
    Ly::Float64
    length_unit::String
    meta::Dict{String,Any}
end

function _read_csv_matrix(path::AbstractString)::Matrix{Float64}
    lines = filter(l -> !isempty(strip(l)) && !startswith(lstrip(l), '#'), readlines(path))
    isempty(lines) && error("Empty CSV file: $path")
    first_vals = parse.(Float64, split(strip(lines[1]), ','))
    Nx = length(lines)
    Ny = length(first_vals)
    A = Matrix{Float64}(undef, Nx, Ny)
    A[1, :] .= first_vals
    for i in 2:Nx
        parts = split(strip(lines[i]), ',')
        length(parts) == Ny || error("Inconsistent column count at row $i in $path")
        @inbounds for j in 1:Ny
            A[i, j] = parse(Float64, parts[j])
        end
    end
    return A
end

"Minimal little-endian float64 NumPy `.npy` reader (fallback if a case uses `nu.npy`)."
function _read_npy_matrix(path::AbstractString)::Matrix{Float64}
    open(path) do io
        magic = read(io, 6)
        magic == UInt8[0x93, UInt8('N'), UInt8('U'), UInt8('M'), UInt8('P'), UInt8('Y')] ||
            error("$path is not a .npy file")
        major = read(io, UInt8); _ = read(io, UInt8)
        hlen = major == 1 ? Int(ltoh(read(io, UInt16))) : Int(ltoh(read(io, UInt32)))
        hdr = String(read(io, hlen))
        occursin("'<f8'", hdr) || error("Only little-endian float64 .npy supported; header: $hdr")
        fortran = occursin("'fortran_order': True", hdr)
        shp = Tuple(parse.(Int, filter(!isempty, strip.(split(match(r"'shape':\s*\(([^)]*)\)", hdr)[1], ',')))))
        length(shp) == 2 || error("Expected 2D array in $path, got shape $shp")
        if fortran
            A = Array{Float64}(undef, shp...); read!(io, A); return ltoh.(A)
        else
            A = Array{Float64}(undef, reverse(shp)...); read!(io, A)
            return permutedims(ltoh.(A), (2, 1))
        end
    end
end

"""
    load_filling_map(dir::AbstractString) -> FillingMap

Read a `dis-screening` output directory (`runs/dis-screening/<case>/`) containing
`sidecar.toml` and `nu.csv` (or `nu.npy`). Compatible with `src/dis-screening/io.jl`.

Geometry precedence (the stored *physical* geometry wins): `dis-screening` writes
`box = [Lx, Ly]` in magnetic lengths `l_B` together with `box_nm` and `lB_nm`
(see its `box_units` note), whereas `write_filling_map` writes `box` in the stated
`length_unit`. Therefore: an explicit `length_unit` sidecar takes `box` in that unit;
otherwise `box_nm` (nm) takes precedence over a raw `box`, and a raw `box` with
`lB_nm` present is converted from `l_B` to nm. The original sidecar is preserved
verbatim in `meta` (plus `meta["_source_dir"]`).
"""
function load_filling_map(dir::AbstractString)::FillingMap
    sc_path = joinpath(dir, "sidecar.toml")
    isfile(sc_path) || error("Missing sidecar.toml in $dir")
    sc = TOML.parsefile(sc_path)

    csv_path = joinpath(dir, "nu.csv")
    npy_path = joinpath(dir, "nu.npy")
    nu = if isfile(csv_path)
        _read_csv_matrix(csv_path)
    elseif isfile(npy_path)
        _read_npy_matrix(npy_path)
    else
        error("Neither nu.csv nor nu.npy found in $dir")
    end

    if haskey(sc, "grid")
        g = sc["grid"]
        if g isa AbstractVector && length(g) == 2
            size(nu) == (Int(g[1]), Int(g[2])) ||
                error("Grid size mismatch in $dir: file has $(size(nu)), sidecar has $g")
        elseif g isa Integer
            size(nu) == (Int(g), Int(g)) ||
                error("Grid size mismatch in $dir: file has $(size(nu)), sidecar has $g")
        end
    end

    as_pair(v) = v isa AbstractVector ? (Float64(v[1]), Float64(v[2])) : (Float64(v), Float64(v))
    Lx, Ly, lunit = if haskey(sc, "length_unit") && haskey(sc, "box")
        # tr-local format: box is already in length_unit
        bx, by = as_pair(sc["box"])
        (bx, by, String(sc["length_unit"]))
    elseif haskey(sc, "box_nm")
        # dis-screening format: box is in l_B, box_nm is the physical size
        bx, by = as_pair(sc["box_nm"])
        (bx, by, "nm")
    elseif haskey(sc, "box") && haskey(sc, "lB_nm")
        bx, by = as_pair(sc["box"])
        lB = Float64(sc["lB_nm"])
        (bx * lB, by * lB, "nm")
    elseif haskey(sc, "box")
        bx, by = as_pair(sc["box"])
        (bx, by, "unknown")
    else
        (Float64(size(nu, 1)), Float64(size(nu, 2)), "unknown")
    end

    meta = copy(sc)
    meta["_source_dir"] = String(dir)
    return FillingMap(nu, Lx, Ly, lunit, meta)
end

function _git_short_head()
    try
        return strip(read(`git -C $(@__DIR__) rev-parse --short HEAD`, String))
    catch
        return "unknown"
    end
end

"""
    write_filling_map(dir::AbstractString, fm::FillingMap; extra_meta=Dict())

Write `nu.csv` and `sidecar.toml` in the exact format of `src/dis-screening/io.jl`.
The *stored* geometry of `fm` (`grid`, `box`, `length_unit`, layout, mean filling,
code path, commit) always takes precedence in the written sidecar; conflicting
original sidecar entries carried in `fm.meta` are preserved separately under
`original_<key>` instead of silently overriding the geometry (which previously
made tiled maps fail to reload).
"""
function write_filling_map(dir::AbstractString, fm::FillingMap;
                           extra_meta::AbstractDict = Dict{String,Any}())
    mkpath(dir)
    open(joinpath(dir, "nu.csv"), "w") do io
        for i in axes(fm.nu, 1)
            println(io, join((string(round(fm.nu[i, j]; sigdigits=10)) for j in axes(fm.nu, 2)), ","))
        end
    end
    sc = Dict{String,Any}()
    for (k, v) in fm.meta
        startswith(String(k), "_") && continue   # loader bookkeeping (_source_dir etc.)
        sc[String(k)] = v
    end
    # extra_meta is merged BEFORE the authoritative geometry below, so it can never
    # override grid/box/length_unit/box_nm/box_units; a conflicting extra value is kept
    # under `rejected_extra_<key>` for the record.
    for (k, v) in extra_meta
        sc[String(k)] = _toml_safe(v)
    end
    stored = Dict{String,Any}(
        "grid" => [size(fm.nu, 1), size(fm.nu, 2)],
        "box" => [fm.Lx, fm.Ly],
        "length_unit" => fm.length_unit,
        "layout" => "row i <-> x=(i-1)*Lx/Nx, column j <-> y=(j-1)*Ly/Ny",
        "mean_nu" => sum(fm.nu) / length(fm.nu),
        "code" => "src/tr-local/route_a.jl",
        "commit" => _git_short_head(),
    )
    for (k, v) in stored
        if haskey(sc, k) && sc[k] != v
            from_extra = any(String(kk) == k for kk in keys(extra_meta))
            if from_extra
                sc["rejected_extra_" * k] = sc[k]
                if haskey(fm.meta, k) && fm.meta[k] != v
                    sc["original_" * k] = fm.meta[k]
                end
            else
                sc["original_" * k] = sc[k]
            end
        end
        sc[k] = v
    end
    # A stale dis-screening `box_nm`/`box_units` (referring to the original box in
    # l_B) must not describe the new stored box; preserve and recompute/remove.
    if haskey(sc, "box_nm")
        orig_box_nm = sc["box_nm"]
        new_box_nm = fm.length_unit == "nm" ? (fm.Lx == fm.Ly ? fm.Lx : [fm.Lx, fm.Ly]) : nothing
        if new_box_nm === nothing
            sc["original_box_nm"] = orig_box_nm
            delete!(sc, "box_nm")
        elseif orig_box_nm != new_box_nm
            sc["original_box_nm"] = orig_box_nm
            sc["box_nm"] = new_box_nm
        end
    end
    if haskey(sc, "box_units")
        bu = "box in $(fm.length_unit)"
        if sc["box_units"] != bu
            sc["original_box_units"] = get(fm.meta, "box_units", sc["box_units"])
            haskey(extra_meta, "box_units") && (sc["rejected_extra_box_units"] = sc["box_units"])
        end
        sc["box_units"] = bu
    end
    if haskey(fm.meta, "_source_dir")
        sc["source_dir"] = fm.meta["_source_dir"]
    end
    txt = sprint(io -> TOML.print(io, _toml_safe(sc); sorted=true))
    write(joinpath(dir, "sidecar.toml"), txt)
    return dir
end

"""
    tile_to_hallbar(fm::FillingMap; repeat_x=1, repeat_y=1) -> FillingMap

Periodically tile a `FillingMap` (e.g. a square `dis-screening` box) along `x` and `y` to
form an elongated Hall bar with sufficient contact-to-probe separation.
"""
function tile_to_hallbar(fm::FillingMap; repeat_x::Integer = 1, repeat_y::Integer = 1)::FillingMap
    repeat_x >= 1 && repeat_y >= 1 || throw(ArgumentError("repeat_x, repeat_y must be >= 1"))
    nu_t = repeat(fm.nu, Int(repeat_x), Int(repeat_y))
    meta = copy(fm.meta)
    # Preserve the RAW source geometry separately (dis-screening stores `box` in l_B,
    # with `box_nm`/`lB_nm`/`box_units`); only the first tiling records it, so chained
    # tilings keep the true source.
    if !haskey(meta, "source_raw_box")
        if haskey(fm.meta, "box")
            meta["source_raw_box"] = fm.meta["box"]
            meta["source_raw_box_units"] = String(get(fm.meta, "box_units",
                get(fm.meta, "length_unit", "unspecified")))
        end
        haskey(fm.meta, "box_nm") && (meta["source_box_nm"] = fm.meta["box_nm"])
        haskey(fm.meta, "grid") && (meta["source_raw_grid"] = fm.meta["grid"])
    end
    meta["tiled"] = haskey(fm.meta, "tiled") ?
        [Int(fm.meta["tiled"][1]) * Int(repeat_x), Int(fm.meta["tiled"][2]) * Int(repeat_y)] :
        [Int(repeat_x), Int(repeat_y)]
    meta["original_grid"] = [size(fm.nu, 1), size(fm.nu, 2)]
    meta["original_box"] = [fm.Lx, fm.Ly]
    meta["original_box_length_unit"] = fm.length_unit
    meta["grid"] = [size(nu_t, 1), size(nu_t, 2)]
    meta["box"] = [fm.Lx * repeat_x, fm.Ly * repeat_y]
    return FillingMap(nu_t, fm.Lx * repeat_x, fm.Ly * repeat_y, fm.length_unit, meta)
end

# ---- Pluggable local constitutive laws (explicitly labelled "modelled") --------------------

"""
    PlateauSpec(nu, delta_act_K; halfwidth=0.015, sxx_prefactor=0.5)

Parameters for a single incompressible quantum Hall plateau at filling `nu > 0` with
activation gap `delta_act_K` (in Kelvin; dictionary convention
`sigma_xx(nu_p, T) = sxx_prefactor * exp(-delta_act_K / (2 * T))` in units of `e^2/h`,
`sigma_xy(nu_p, T) = -sign(B) * nu_p` in units of `e^2/h`).
"""
struct PlateauSpec
    nu::Float64
    delta_act_K::Float64
    halfwidth::Float64
    sxx_prefactor::Float64
    function PlateauSpec(nu::Real, delta_act_K::Real;
                         halfwidth::Real = 0.015, sxx_prefactor::Real = 0.5)
        nu >= 0 || throw(ArgumentError("Plateau filling nu must be >= 0"))
        delta_act_K >= 0 || throw(ArgumentError("delta_act_K must be >= 0"))
        halfwidth >= 0 || throw(ArgumentError("halfwidth must be >= 0"))
        sxx_prefactor >= 0 || throw(ArgumentError("sxx_prefactor must be >= 0"))
        new(Float64(nu), Float64(delta_act_K), Float64(halfwidth), Float64(sxx_prefactor))
    end
end

"""
    ModelledConstitutiveLaw

Callable wrapper `(nu, T) -> (sxx, sxy)` (in units of `e^2/h`, dictionary sign convention)
carrying explicit provenance metadata (`status == "modelled"`).
"""
struct ModelledConstitutiveLaw{F}
    f::F
    status::String
    name::String
    description::String
    B_sign::Int
    parameters::Dict{String,Any}   # TOML-serialisable law parameters, for provenance
end

"TOML-serialisable parameter summary of a law (built-in or custom callable)."
function _law_provenance(law)
    if law isa ModelledConstitutiveLaw
        return Dict{String,Any}(
            "status" => law.status, "name" => law.name,
            "description" => law.description, "B_sign" => law.B_sign,
            "parameters" => law.parameters,
            "units" => "sxx, sxy in e^2/h (dictionary signs)")
    else
        return Dict{String,Any}(
            "status" => "custom_callable", "name" => string(typeof(law)),
            "description" => "User-supplied callable (nu, T) -> (sxx, sxy); parameters not introspectable.",
            "units" => "sxx, sxy in e^2/h (dictionary signs)")
    end
end

function _fillingmap_provenance(fm::FillingMap)
    keep = ("status", "source", "commit", "code", "grid", "box", "box_nm", "box_units",
            "lB_nm", "B_T", "T_K", "nu_bar", "mean_nu_achieved", "seed", "tiled",
            "energy_function", "donor_source", "layout", "source_raw_box",
            "source_raw_box_units", "source_box_nm", "source_raw_grid", "original_box",
            "original_box_length_unit", "original_grid")
    d = Dict{String,Any}(
        "grid" => [size(fm.nu, 1), size(fm.nu, 2)],
        "box" => [fm.Lx, fm.Ly],
        "length_unit" => fm.length_unit,
        "mean_nu" => sum(fm.nu) / length(fm.nu),
        "source_dir" => String(get(fm.meta, "_source_dir", "in-memory")),
    )
    for k in keep
        haskey(fm.meta, k) && (d["sidecar_" * k] = fm.meta[k])
    end
    return d
end

(law::ModelledConstitutiveLaw)(nu::Real, T::Real) = law.f(Float64(nu), Float64(T))

@inline function _activated_sxx(delta_K::Float64, T_K::Float64, pref::Float64, floor_val::Float64)
    if T_K <= 0.0
        return delta_K > 0.0 ? floor_val : max(pref, floor_val)
    end
    arg = -delta_K / (2.0 * T_K)
    val = arg < -709.0 ? 0.0 : pref * exp(arg)
    return max(val, floor_val)
end

"""
    make_plateau_constitutive_law(plateaus::AbstractVector{PlateauSpec};
                                  mode = :smooth_lockin,
                                  sxx_compressible = 0.15,
                                  transition_width = 0.015,
                                  B_sign = +1,
                                  sxx_floor = 1e-10) -> ModelledConstitutiveLaw

Construct a **MODELLED** local constitutive law `sigma(nu, T)` (returning `(sxx, sxy)` in
units of `e^2/h`, `dictionary.tex` sign convention `sxy = -B_sign * nu_eff`):
  - `mode = :smooth_lockin`: inside `|nu - nu_p| <= halfwidth_p` (smoothed over
    `transition_width`), `sigma_xy` locks to `-B_sign * nu_p` and `sigma_xx` drops to the
    activated value `pref_p * exp(-Delta_p / (2 T))`; in compressible regions between plateaus,
    `sigma_xy = -B_sign * nu` and `sigma_xx = sxx_compressible`.
  - `mode = :two_phase_step`: Dykhne–Ruzin (1994, Sec. II) piecewise-constant switch at the
    midpoint between adjacent plateau fillings, assigning each cell the quantised `sigma_xy`
    and thermally activated `sigma_xx` of its nearest plateau.

Any custom callable `fn(nu::Real, T::Real) -> (sxx, sxy)` can be passed directly to
`build_conductivity_field`, `route_a_hallbar`, or `route_a_periodic` instead of this law.
"""
function make_plateau_constitutive_law(
    plateaus::AbstractVector{PlateauSpec};
    mode::Symbol = :smooth_lockin,
    sxx_compressible::Real = 0.15,
    transition_width::Real = 0.015,
    B_sign::Integer = +1,
    sxx_floor::Real = 1.0e-10,
)
    B_sign in (-1, +1) || throw(ArgumentError("B_sign must be +1 or -1"))
    isempty(plateaus) && throw(ArgumentError("plateaus must be non-empty"))
    ps = sort(collect(plateaus); by = p -> p.nu)
    s_comp = Float64(sxx_compressible)
    tw = Float64(transition_width)
    sfl = Float64(sxx_floor)
    sgn = Float64(B_sign)

    if mode === :smooth_lockin
        fn = function (nu::Float64, T::Float64)
            # Smooth indicator w_p in [0, 1] for plateau p (nearest plateau dominates)
            w_best = 0.0
            p_best = ps[1]
            @inbounds for p in ps
                d = abs(nu - p.nu)
                w = if d <= p.halfwidth
                    1.0
                elseif tw <= 0.0
                    0.0
                else
                    z = (d - p.halfwidth) / tw
                    z > 27.0 ? 0.0 : exp(-z * z)
                end
                if w > w_best
                    w_best = w
                    p_best = p
                end
            end
            sxx_p = _activated_sxx(p_best.delta_act_K, T, p_best.sxx_prefactor, sfl)
            # Log-linear interpolation avoids masking activated minima by small tail weights
            log_sxx = w_best * log(max(sxx_p, 1e-300)) + (1.0 - w_best) * log(max(s_comp, 1e-300))
            sxx = max(exp(log_sxx), sfl)
            nu_eff = w_best * p_best.nu + (1.0 - w_best) * max(nu, 0.0)
            sxy = -sgn * nu_eff
            return (sxx, sxy)
        end
        desc = "MODELLED smooth plateau lock-in: activated sxx and quantised sxy = -sign(B)*nu_p " *
               "inside |nu - nu_p| <= halfwidth; compressible sxx=$s_comp, sxy=-sign(B)*nu between plateaus."
        params = Dict{String,Any}(
            "mode" => "smooth_lockin", "sxx_compressible_e2h" => s_comp,
            "transition_width" => tw, "sxx_floor_e2h" => sfl,
            "plateau_nu" => [p.nu for p in ps],
            "plateau_delta_act_K" => [p.delta_act_K for p in ps],
            "plateau_halfwidth" => [p.halfwidth for p in ps],
            "plateau_sxx_prefactor_e2h" => [p.sxx_prefactor for p in ps])
        return ModelledConstitutiveLaw(fn, "modelled", "plateau_smooth_lockin", desc, Int(B_sign), params)
    elseif mode === :two_phase_step
        fn = function (nu::Float64, T::Float64)
            p_best = ps[1]
            d_best = abs(nu - ps[1].nu)
            @inbounds for k in 2:length(ps)
                d = abs(nu - ps[k].nu)
                if d < d_best
                    d_best = d; p_best = ps[k]
                end
            end
            sxx = _activated_sxx(p_best.delta_act_K, T, p_best.sxx_prefactor, sfl)
            sxy = -sgn * p_best.nu
            return (sxx, sxy)
        end
        desc = "MODELLED Dykhne–Ruzin nearest-plateau piecewise-constant law: activated sxx and " *
               "quantised sxy = -sign(B)*nu_p with abrupt switching at plateau midpoints."
        params = Dict{String,Any}(
            "mode" => "two_phase_step", "sxx_floor_e2h" => sfl,
            "plateau_nu" => [p.nu for p in ps],
            "plateau_delta_act_K" => [p.delta_act_K for p in ps],
            "plateau_halfwidth" => [p.halfwidth for p in ps],
            "plateau_sxx_prefactor_e2h" => [p.sxx_prefactor for p in ps])
        return ModelledConstitutiveLaw(fn, "modelled", "plateau_two_phase_step", desc, Int(B_sign), params)
    else
        throw(ArgumentError("mode must be :smooth_lockin or :two_phase_step, got :$mode"))
    end
end

"""
    make_drude_constitutive_law(omega_c_tau; B_sign=+1, sxx_floor=0.0) -> ModelledConstitutiveLaw

Classical Drude local conductivity at fixed dimensionless Hall parameter `beta = mu * |B| = omega_c * tau`:
`rho_xy = sign(B) / nu` (in `R_K`), `rho_xx = 1 / (nu * beta)` (in `R_K`), inverted to `(sxx, sxy)`
in units of `e^2/h`. Useful for unquantised high-T checks and Simon–Halperin tests.
"""
function make_drude_constitutive_law(omega_c_tau::Real; B_sign::Integer = +1, sxx_floor::Real = 0.0)
    B_sign in (-1, +1) || throw(ArgumentError("B_sign must be +1 or -1"))
    beta = Float64(omega_c_tau)
    beta > 0 || throw(ArgumentError("omega_c_tau must be positive"))
    sgn = Float64(B_sign)
    sfl = Float64(sxx_floor)
    fac = beta / (1.0 + beta * beta)
    fn = function (nu::Float64, _T::Float64)
        np = max(nu, 0.0)
        sxx = max(np * fac, sfl)
        sxy = -sgn * np * beta * fac
        return (sxx, sxy)
    end
    desc = "MODELLED classical Drude law at fixed beta = mu*|B| = $beta (dictionary signs)."
    params = Dict{String,Any}("mode" => "drude_const_beta", "omega_c_tau" => beta,
                              "sxx_floor_e2h" => sfl)
    return ModelledConstitutiveLaw(fn, "modelled", "drude_const_beta", desc, Int(B_sign), params)
end

"""
    build_conductivity_field(nu::AbstractMatrix{<:Real}, law, T::Real;
                             Lx=size(nu,1), Ly=size(nu,2), units=:e2_h) -> ConductivityField

Evaluate a pluggable local constitutive law `law(nu_ij, T) -> (sxx, sxy)` (given in units of
`e^2/h`, dictionary sign convention) on every cell of `nu`. If `units === :siemens`, scales
by `e^2/h`.
"""
function build_conductivity_field(
    nu::AbstractMatrix{<:Real}, law, T::Real;
    Lx::Real = Float64(size(nu, 1)),
    Ly::Real = Float64(size(nu, 2)),
    units::Symbol = :e2_h,
)::ConductivityField
    units in (:e2_h, :siemens) || throw(ArgumentError("units must be :e2_h or :siemens"))
    Nx, Ny = size(nu)
    sxx = Matrix{Float64}(undef, Nx, Ny)
    sxy = Matrix{Float64}(undef, Nx, Ny)
    scale = units === :siemens ? G_K : 1.0
    Tf = Float64(T)
    @inbounds for j in 1:Ny, i in 1:Nx
        sx, sy = law(Float64(nu[i, j]), Tf)
        sxx[i, j] = Float64(sx) * scale
        sxy[i, j] = Float64(sy) * scale
    end
    return isotropic_field(sxx, sxy; Lx=Lx, Ly=Ly, units=units)
end

build_conductivity_field(fm::FillingMap, law, T::Real; units::Symbol = :e2_h) =
    build_conductivity_field(fm.nu, law, T; Lx=fm.Lx, Ly=fm.Ly, units=units)

"""
    _toml_safe(v; sample=nothing) -> TOML-serialisable value

Defined provenance representation of every supported option value:
`nothing` -> the string `"nothing"`; `Symbol` -> `String`; numbers, `Bool`, `String`
unchanged (`NaN`/`Inf` are valid TOML); vectors and dicts recursively;
`FloatingProbe` -> table `{type, x_start, x_end, edge}`; `Contact` -> table
`{type, name, segments=[{edge, s_start, s_end}]}`; any callable (e.g. a custom
`psi_profile`) -> table `{type="callable", julia_type, repr}` plus, when `sample`
`= (ys, W)` is given, the values `f(y, W)` at exactly the nodes the solver uses
(`sampled_y`, `sampled_values`) — the complete information that enters the solve;
anything else -> `{type="unserialisable", julia_type, repr}`. Never throws.
"""
function _toml_safe(v; sample = nothing)
    if v === nothing
        return "nothing"
    elseif v isa Symbol
        return String(v)
    elseif v isa Union{Bool,Integer,AbstractFloat,AbstractString}
        return v isa AbstractString ? String(v) : v
    elseif v isa FloatingProbe
        return Dict{String,Any}("type" => "FloatingProbe", "x_start" => v.x_start,
                                "x_end" => v.x_end, "edge" => String(v.edge))
    elseif v isa Contact
        return Dict{String,Any}("type" => "Contact", "name" => v.name,
            "segments" => [Dict{String,Any}("edge" => String(e), "s_start" => a, "s_end" => b)
                           for (e, a, b) in v.segments])
    elseif v isa AbstractDict
        return Dict{String,Any}(string(k) => _toml_safe(x) for (k, x) in v)
    elseif v isa Union{AbstractVector,Tuple}
        return Any[_toml_safe(x) for x in v]
    elseif v isa Function || !isempty(methods(v))
        d = Dict{String,Any}("type" => "callable", "julia_type" => string(typeof(v)),
                             "repr" => repr(v))
        if sample !== nothing
            ys, W = sample
            try
                d["sampled_y"] = collect(Float64, ys)
                d["sampled_values"] = [Float64(v(y, W)) for y in ys]
                d["sampled_note"] = "f(y, W) at the contact nodes y = (j-1)*hy used by the solver"
            catch err
                d["sampling_error"] = sprint(showerror, err)
            end
        end
        return d
    else
        return Dict{String,Any}("type" => "unserialisable", "julia_type" => string(typeof(v)),
                                "repr" => repr(v))
    end
end

function _route_a_provenance(fm::FillingMap, law, T::Real, sxx_reg_e2h::Float64,
                             out_units::Symbol, solver_kwargs)
    kw = Dict{String,Any}()
    Ny = size(fm.nu, 2)
    ys = [(j - 1) * fm.Ly / Ny for j in 1:Ny+1]
    for (k, v) in pairs(solver_kwargs)
        kw[String(k)] = k === :psi_profile ? _toml_safe(v; sample=(ys, fm.Ly)) : _toml_safe(v)
    end
    return Dict{String,Any}(
        "node" => "tr-local",
        "code" => "src/tr-local/route_a.jl",
        "commit" => _git_short_head(),
        "T_K" => Float64(T),
        "output_units" => String(out_units),
        "sxx_reg" => sxx_reg_e2h,
        "sxx_reg_units" => "e^2/h (converted to cf units internally; output-unit invariant)",
        "solver_kwargs" => kw,
        "law" => _law_provenance(law),
        "filling_map" => _fillingmap_provenance(fm),
        "sign_convention" => "dictionary.tex: rho_xy=+B/(ne), sigma_xy=-ne/B; V_xy=V(upper)-V(lower)",
    )
end

"""
    route_a_hallbar(input, law, T; units=:R_K, repeat_x=1, repeat_y=1, sxx_reg=0.0, kwargs...)
        -> HallBarResult

Route A Hall-bar entry point. `input` may be:
  - a `FillingMap`,
  - a path `AbstractString` to a `runs/dis-screening/<case>/` directory, or
  - a raw `AbstractMatrix{<:Real}` `nu[i, j]` (pass `Lx`, `Ly` if non-unit cells).

`units` selects ONLY the returned resistance units: `:R_K` (multiples of `h/e^2`,
default) or `:ohm` (SI). `sxx_reg` is defined **in `e^2/h`** (the units of the law
output) regardless of `units`, and is converted internally, so changing output
units never changes the regularised physics. Remaining `kwargs` go to
`solve_hallbar`. The returned result carries full provenance (law + parameters,
filling-map source and sidecar summary, `T`, units, solver kwargs, code path and
`git rev-parse --short HEAD`) in `result.provenance`; see `write_route_a_sidecar`.
"""
function route_a_hallbar(
    fm::FillingMap, law, T::Real;
    units::Symbol = :R_K,
    repeat_x::Integer = 1,
    repeat_y::Integer = 1,
    sxx_reg::Real = 0.0,
    kwargs...,
)::HallBarResult
    units in (:R_K, :ohm) || throw(ArgumentError("units must be :R_K or :ohm, got :$units"))
    haskey(kwargs, :sxx_reg) && throw(ArgumentError(
        "pass sxx_reg once, as the route_a_hallbar keyword (in e^2/h)"))
    fm_use = (repeat_x == 1 && repeat_y == 1) ? fm : tile_to_hallbar(fm; repeat_x=repeat_x, repeat_y=repeat_y)
    cond_unit = units === :ohm ? :siemens : :e2_h
    cf = build_conductivity_field(fm_use, law, T; units=cond_unit)
    reg_cf = cond_unit === :siemens ? Float64(sxx_reg) * G_K : Float64(sxx_reg)
    res = solve_hallbar(cf; sxx_reg=reg_cf, kwargs...)
    prov = _route_a_provenance(fm_use, law, T, Float64(sxx_reg), units, kwargs)
    prov["repeat"] = [Int(repeat_x), Int(repeat_y)]
    return _with_provenance(res, prov)
end

route_a_hallbar(dir::AbstractString, law, T::Real; kwargs...) =
    route_a_hallbar(load_filling_map(dir), law, T; kwargs...)

function route_a_hallbar(
    nu::AbstractMatrix{<:Real}, law, T::Real;
    Lx::Real = Float64(size(nu, 1)),
    Ly::Real = Float64(size(nu, 2)),
    kwargs...,
)::HallBarResult
    fm = FillingMap(Matrix{Float64}(nu), Float64(Lx), Float64(Ly), "grid", Dict{String,Any}())
    return route_a_hallbar(fm, law, T; kwargs...)
end

"""
    route_a_periodic(input, law, T; units=:e2_h, sxx_reg=0.0, kwargs...) -> PeriodicResult

Route A periodic-box effective-medium entry point. `units` (`:e2_h` or `:siemens`)
selects only the output conductivity units; `sxx_reg` is defined in `e^2/h` and
converted internally (output-unit invariant), as in `route_a_hallbar`. The result
carries provenance in `result.provenance`.
"""
function route_a_periodic(
    fm::FillingMap, law, T::Real;
    units::Symbol = :e2_h,
    sxx_reg::Real = 0.0,
    kwargs...,
)::PeriodicResult
    units in (:e2_h, :siemens) || throw(ArgumentError("units must be :e2_h or :siemens, got :$units"))
    cf = build_conductivity_field(fm, law, T; units=units)
    reg_cf = units === :siemens ? Float64(sxx_reg) * G_K : Float64(sxx_reg)
    res = solve_periodic(cf; sxx_reg=reg_cf, kwargs...)
    prov = _route_a_provenance(fm, law, T, Float64(sxx_reg), units, kwargs)
    return _with_provenance(res, prov)
end

"Serialise to a string first (never leaves a partial file), then write."
function _write_toml_atomic(path::String, d::AbstractDict)
    txt = sprint(io -> TOML.print(io, _toml_safe(d); sorted=true))
    isempty(dirname(path)) || mkpath(dirname(path))
    write(path, txt)
    return path
end

"""
    write_route_a_sidecar(path, result) -> path

Write a TOML sidecar for a Route A result (`HallBarResult` or `PeriodicResult`)
carrying the headline numbers with units plus the full provenance attached by
`route_a_hallbar`/`route_a_periodic` (parameters, units, input run path, law and
its parameters, code path, `git rev-parse --short HEAD`). This is the prescribed
sidecar for results handed on in `runs/`.
"""
function write_route_a_sidecar(path::AbstractString, res::HallBarResult)
    d = Dict{String,Any}(
        "result" => Dict{String,Any}(
            "Rxx_bot" => res.Rxx_bot, "Rxx_top" => res.Rxx_top, "Rxx_sym" => res.Rxx_sym,
            "Rxy" => res.Rxy, "Rxy_x1" => res.Rxy_x1, "Rxy_x2" => res.Rxy_x2, "R2t" => res.R2t,
            "units" => String(res.units), "I_total" => res.I_total,
            "formulation" => String(res.formulation), "scheme" => String(res.scheme),
            "contact_bc" => String(res.contact_bc),
            "x1" => res.x1, "x2" => res.x2, "x_hall" => res.x_hall,
            "max_peclet_interior" => res.max_peclet,
            "max_peclet_boundary" => res.max_peclet_boundary,
            "current_discrepancy" => res.current_discrepancy),
        "provenance" => res.provenance)
    _write_toml_atomic(String(path), d)
    return String(path)
end

function write_route_a_sidecar(path::AbstractString, res::PeriodicResult)
    d = Dict{String,Any}(
        "result" => Dict{String,Any}(
            "sigma_xx" => res.sigma_xx, "sigma_xy" => res.sigma_xy,
            "rho_xx" => res.rho_xx, "rho_xy" => res.rho_xy,
            "sigma_eff" => vec(res.sigma_eff), "rho_eff" => vec(res.rho_eff),
            "tensor_layout" => "column-major vec of [t11 t12; t21 t22]",
            "units" => String(res.units), "anisotropy" => res.anisotropy,
            "formulation" => String(res.formulation), "scheme" => String(res.scheme),
            "max_peclet" => res.max_peclet),
        "provenance" => res.provenance)
    _write_toml_atomic(String(path), d)
    return String(path)
end

route_a_periodic(dir::AbstractString, law, T::Real; kwargs...) =
    route_a_periodic(load_filling_map(dir), law, T; kwargs...)

function route_a_periodic(
    nu::AbstractMatrix{<:Real}, law, T::Real;
    Lx::Real = Float64(size(nu, 1)),
    Ly::Real = Float64(size(nu, 2)),
    kwargs...,
)::PeriodicResult
    fm = FillingMap(Matrix{Float64}(nu), Float64(Lx), Float64(Ly), "grid", Dict{String,Any}())
    return route_a_periodic(fm, law, T; kwargs...)
end

"""
    synthetic_gaussian_field(Nx, Ny; Lx=Float64(Nx), Ly=Float64(Ny),
                             corr_len=0.2*min(Lx,Ly), seed=42) -> Matrix{Float64}

Generate a zero-mean, unit-variance periodic 2D smooth Gaussian random field with Gaussian
covariance `g(r) = exp(-r^2 / (2 * corr_len^2))` using `FFTW`.
Explicitly for SYNTHETIC demos and statistical tests (not a physical `dis-donors` field).
"""
function synthetic_gaussian_field(
    Nx::Integer, Ny::Integer;
    Lx::Real = Float64(Nx), Ly::Real = Float64(Ny),
    corr_len::Real = 0.2 * min(Lx, Ly),
    seed::Integer = 42,
)::Matrix{Float64}
    rng = MersenneTwister(Int(seed))
    white = randn(rng, Int(Nx), Int(Ny))
    Fk = rfft(white)
    qx = 2π .* (0:(Nx ÷ 2)) ./ Float64(Lx)
    qy = 2π .* fftfreq(Int(Ny), Float64(Ny)) ./ Float64(Ly)
    lc2 = Float64(corr_len)^2
    @inbounds for (j, ky) in enumerate(qy), (i, kx) in enumerate(qx)
        q2 = kx * kx + ky * ky
        Fk[i, j] *= q2 == 0.0 ? 0.0 : exp(-0.25 * q2 * lc2)
    end
    field = irfft(Fk, Int(Nx))
    mu = sum(field) / length(field)
    field .-= mu
    sig = sqrt(sum(abs2, field) / length(field))
    sig > 0 && (field ./= sig)
    return field
end

"""
    synthetic_filling_map(Nx, Ny; Lx=4.0, Ly=1.0, nu_mean=1/3, dnu_rms=0.05,
                          corr_len=0.2, grad_x=0.0, pin_plateaus=Tuple{Float64,Float64}[],
                          seed=42, length_unit="um") -> FillingMap

Generate a **SYNTHETIC** local filling map `nu(x, y)` for pipeline demos and benchmarks.
If `pin_plateaus` contains `(nu_p, half_window)` pairs, values within `|nu - nu_p| <= half_window`
are flattened onto `nu_p` (a crude synthetic caricature of nonlinear screening into
incompressible strips/puddles; real maps come from node `dis-screening`).
"""
function synthetic_filling_map(
    Nx::Integer, Ny::Integer;
    Lx::Real = 4.0, Ly::Real = 1.0,
    nu_mean::Real = 1.0 / 3.0,
    dnu_rms::Real = 0.05,
    corr_len::Real = 0.2,
    grad_x::Real = 0.0,
    pin_plateaus = Tuple{Float64,Float64}[],
    seed::Integer = 42,
    length_unit::AbstractString = "um",
)::FillingMap
    Lxf, Lyf = Float64(Lx), Float64(Ly)
    g = synthetic_gaussian_field(Nx, Ny; Lx=Lxf, Ly=Lyf, corr_len=corr_len, seed=seed)
    hx = Lxf / Nx
    nu = Matrix{Float64}(undef, Int(Nx), Int(Ny))
    @inbounds for j in 1:Ny, i in 1:Nx
        x = (i - 0.5) * hx
        val = Float64(nu_mean) + Float64(dnu_rms) * g[i, j] + Float64(grad_x) * (x - 0.5 * Lxf)
        for (np, hw) in pin_plateaus
            if abs(val - np) <= hw
                val = np
                break
            end
        end
        nu[i, j] = max(val, 1.0e-4)
    end
    meta = Dict{String,Any}(
        "status" => "SYNTHETIC",
        "source" => "TrLocal.synthetic_filling_map (NOT from dis-screening)",
        "nu_mean_target" => Float64(nu_mean),
        "dnu_rms" => Float64(dnu_rms),
        "corr_len" => Float64(corr_len),
        "grad_x" => Float64(grad_x),
        "seed" => Int(seed),
    )
    return FillingMap(nu, Lxf, Lyf, String(length_unit), meta)
end

"""
    route_a_vdp(input, law, T; units=:R_K, a=0.0, placement=:corner, scheme=:sg,
                sxx_reg=0.0) -> NamedTuple

Route A van der Pauw entry point: builds `sigma(r)` from the filling map and the
(modelled) law, solves the four-contact sample at `+B` and `-B` (`vdp_square`), and
returns `RA, RB, Rs, RH_field_reversed, RH_reciprocal, reciprocity_residual` (in `units`,
`:R_K` or `:ohm`) together with `provenance` (same content as `route_a_hallbar`, with
the contact set serialised). `sxx_reg` is in `e^2/h`, output-unit invariant.
`input` may be a `FillingMap`, a `dis-screening` directory, or a matrix.
"""
function route_a_vdp(fm::FillingMap, law, T::Real;
                     units::Symbol = :R_K, a::Real = 0.0, placement::Symbol = :corner,
                     scheme::Symbol = :sg, sxx_reg::Real = 0.0)
    units in (:R_K, :ohm) || throw(ArgumentError("units must be :R_K or :ohm, got :$units"))
    cond_unit = units === :ohm ? :siemens : :e2_h
    cf = build_conductivity_field(fm, law, T; units=cond_unit)
    reg_cf = cond_unit === :siemens ? Float64(sxx_reg) * G_K : Float64(sxx_reg)
    v = vdp_square(cf; a=a, placement=placement, scheme=scheme, sxx_reg=reg_cf)
    prov = _route_a_provenance(fm, law, T, Float64(sxx_reg), units,
        (; a=Float64(a), placement=placement, scheme=scheme,
           contacts=vdp_contacts(cf.Lx, cf.Ly; a=a, placement=placement)))
    prov["measurement"] = "van der Pauw: R(a,b,c,d) = (V_c - V_d)/I_{a->b}; RA = R(1,2,4,3), " *
        "RB = R(2,3,1,4) (averaged over +-B and reciprocal), RH from R(1,3,4,2), R(2,4,1,3)"
    return (; RA=v.RA, RB=v.RB, Rs=v.Rs, RH_field_reversed=v.RH_field_reversed,
            RH_reciprocal=v.RH_reciprocal, reciprocity_residual=v.reciprocity_residual,
            current_residual=max(v.plus.current_residual, v.minus.current_residual),
            units=units, provenance=prov)
end

route_a_vdp(dir::AbstractString, law, T::Real; kwargs...) =
    route_a_vdp(load_filling_map(dir), law, T; kwargs...)

function route_a_vdp(nu::AbstractMatrix{<:Real}, law, T::Real;
                     Lx::Real = Float64(size(nu, 1)), Ly::Real = Float64(size(nu, 2)), kwargs...)
    fm = FillingMap(Matrix{Float64}(nu), Float64(Lx), Float64(Ly), "grid", Dict{String,Any}())
    return route_a_vdp(fm, law, T; kwargs...)
end

"Write the TOML sidecar of a `route_a_vdp` result (headline numbers + provenance)."
function write_route_a_sidecar(path::AbstractString, res::NamedTuple)
    haskey(res, :provenance) || throw(ArgumentError("result carries no provenance"))
    d = Dict{String,Any}(
        "result" => Dict{String,Any}(string(k) => getfield(res, k)
                                     for k in keys(res) if k !== :provenance),
        "provenance" => res.provenance)
    _write_toml_atomic(String(path), d)
    return String(path)
end
