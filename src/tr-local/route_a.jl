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

    Lx, Ly = if haskey(sc, "box")
        b = sc["box"]
        (Float64(b[1]), Float64(b[2]))
    elseif haskey(sc, "box_nm")
        b = Float64(sc["box_nm"])
        (b, b)
    else
        (Float64(size(nu, 1)), Float64(size(nu, 2)))
    end

    lunit = String(get(sc, "length_unit", haskey(sc, "box_nm") ? "nm" : "unknown"))
    return FillingMap(nu, Lx, Ly, lunit, sc)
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
"""
function write_filling_map(dir::AbstractString, fm::FillingMap;
                           extra_meta::AbstractDict = Dict{String,Any}())
    mkpath(dir)
    open(joinpath(dir, "nu.csv"), "w") do io
        for i in axes(fm.nu, 1)
            println(io, join((string(round(fm.nu[i, j]; sigdigits=10)) for j in axes(fm.nu, 2)), ","))
        end
    end
    sc = Dict{String,Any}(
        "grid" => [size(fm.nu, 1), size(fm.nu, 2)],
        "box" => [fm.Lx, fm.Ly],
        "length_unit" => fm.length_unit,
        "layout" => "row i <-> x=(i-1)*Lx/Nx, column j <-> y=(j-1)*Ly/Ny",
        "mean_nu" => sum(fm.nu) / length(fm.nu),
        "code" => "src/tr-local/route_a.jl",
        "commit" => _git_short_head(),
    )
    merge!(sc, fm.meta)
    for (k, v) in extra_meta
        sc[String(k)] = v
    end
    open(joinpath(dir, "sidecar.toml"), "w") do io
        TOML.print(io, sc; sorted=true)
    end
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
    meta["tiled"] = [Int(repeat_x), Int(repeat_y)]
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
        return ModelledConstitutiveLaw(fn, "modelled", "plateau_smooth_lockin", desc, Int(B_sign))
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
        return ModelledConstitutiveLaw(fn, "modelled", "plateau_two_phase_step", desc, Int(B_sign))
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
    return ModelledConstitutiveLaw(fn, "modelled", "drude_const_beta", desc, Int(B_sign))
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
    route_a_hallbar(input, law, T; units=:R_K, repeat_x=1, repeat_y=1, kwargs...) -> HallBarResult

Route A Hall-bar entry point. `input` may be:
  - a `FillingMap`,
  - a path `AbstractString` to a `runs/dis-screening/<case>/` directory, or
  - a raw `AbstractMatrix{<:Real}` `nu[i, j]` (pass `Lx`, `Ly` if non-unit cells).

`units` selects the returned resistance units: `:R_K` (multiples of `h/e^2`, default) or `:ohm` (SI).
"""
function route_a_hallbar(
    fm::FillingMap, law, T::Real;
    units::Symbol = :R_K,
    repeat_x::Integer = 1,
    repeat_y::Integer = 1,
    kwargs...,
)::HallBarResult
    units in (:R_K, :ohm) || throw(ArgumentError("units must be :R_K or :ohm, got :$units"))
    fm_use = (repeat_x == 1 && repeat_y == 1) ? fm : tile_to_hallbar(fm; repeat_x=repeat_x, repeat_y=repeat_y)
    cond_unit = units === :ohm ? :siemens : :e2_h
    cf = build_conductivity_field(fm_use, law, T; units=cond_unit)
    return solve_hallbar(cf; kwargs...)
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
    route_a_periodic(input, law, T; units=:e2_h, kwargs...) -> PeriodicResult

Route A periodic-box effective-medium entry point.
"""
function route_a_periodic(
    fm::FillingMap, law, T::Real;
    units::Symbol = :e2_h,
    kwargs...,
)::PeriodicResult
    cf = build_conductivity_field(fm, law, T; units=units)
    return solve_periodic(cf; kwargs...)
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
