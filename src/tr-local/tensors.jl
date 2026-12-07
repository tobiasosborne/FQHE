"""
    tensors.jl

Exact SI constants (CODATA 2018 exact definitions) and local 2x2 conductivity/resistivity
tensor container following `dictionary.tex` (Section "Transport"):
  - Local Ohm's law: E = rho * j, j = sigma * E, sigma = rho^{-1}.
  - Isotropic form: sigma = [sxx sxy; -sxy sxx], rho = [rxx rxy; -rxy rxx].
  - Sign convention for electrons (charge -e, B = B z_hat, B > 0):
        rho_xy = +B / (n e) > 0,   sigma_xy = -n e / B < 0.
    On a quantised plateau at filling nu > 0 (B > 0):
        rho_xy = +R_K / nu,        sigma_xy = -nu / R_K = -nu * (e^2 / h).
"""

# Exact 2019 SI / CODATA 2018 defining constants (no uncertainty)
const E_CHARGE    = 1.602176634e-19            # C (elementary charge e > 0)
const H_PLANCK    = 6.62607015e-34             # J s
const K_BOLTZMANN = 1.380649e-23               # J / K
const R_K         = H_PLANCK / (E_CHARGE^2)    # Ohm (von Klitzing constant h/e^2 ≈ 25812.8074593045)
const G_K         = 1.0 / R_K                  # S   (conductance quantum e^2/h)

"""
    ConductivityField

Piecewise-constant 2x2 sheet conductivity tensor on a Cartesian grid of `Nx × Ny` cells
covering `[0, Lx] × [0, Ly]`. Axis 1 (`i = 1:Nx`) runs along `x` (current direction in a
Hall bar), axis 2 (`j = 1:Ny`) runs along `y` (transverse direction).

Component convention:
    [jx; jy] = [sxx  sxy; syx  syy] * [Ex; Ey].

For an isotropic Hall medium: `sxx == syy >= 0`, `syx == -sxy`, with `sxy < 0` for
electrons at `B > 0`.

`units` is `:e2_h` (dimensionless multiples of `e^2/h`, dual resistances in `R_K = h/e^2`)
or `:siemens` (SI S per square, dual resistances in Ohm).
"""
struct ConductivityField
    sxx::Matrix{Float64}
    syy::Matrix{Float64}
    sxy::Matrix{Float64}
    syx::Matrix{Float64}
    Lx::Float64
    Ly::Float64
    units::Symbol
    function ConductivityField(
        sxx::AbstractMatrix{<:Real},
        syy::AbstractMatrix{<:Real},
        sxy::AbstractMatrix{<:Real},
        syx::AbstractMatrix{<:Real};
        Lx::Real = Float64(size(sxx, 1)),
        Ly::Real = Float64(size(sxx, 2)),
        units::Symbol = :e2_h,
    )
        sz = size(sxx)
        (sz[1] >= 1 && sz[2] >= 1) || throw(ArgumentError("Grid must be non-empty, got $sz"))
        size(syy) == sz && size(sxy) == sz && size(syx) == sz ||
            throw(ArgumentError("All tensor component matrices must have identical size $sz"))
        Lx > 0 && Ly > 0 || throw(ArgumentError("Box dimensions Lx, Ly must be positive"))
        units in (:e2_h, :siemens) || throw(ArgumentError("units must be :e2_h or :siemens, got $units"))
        new(Matrix{Float64}(sxx), Matrix{Float64}(syy), Matrix{Float64}(sxy), Matrix{Float64}(syx),
            Float64(Lx), Float64(Ly), units)
    end
end

Base.size(cf::ConductivityField) = size(cf.sxx)
cell_spacings(cf::ConductivityField) = (cf.Lx / size(cf.sxx, 1), cf.Ly / size(cf.sxx, 2))
resistance_unit(cf::ConductivityField) = cf.units === :e2_h ? :R_K : :ohm

"""
    isotropic_field(sxx, sxy; Lx=size(sxx,1), Ly=size(sxx,2), units=:e2_h) -> ConductivityField

Construct an isotropic 2D Hall conductivity field (`syy = sxx`, `syx = -sxy`).
Dictionary sign convention for electrons at `B > 0`: `sxy < 0`.
"""
function isotropic_field(
    sxx::AbstractMatrix{<:Real},
    sxy::AbstractMatrix{<:Real};
    Lx::Real = Float64(size(sxx, 1)),
    Ly::Real = Float64(size(sxx, 2)),
    units::Symbol = :e2_h,
)
    sxx_f = Matrix{Float64}(sxx)
    sxy_f = Matrix{Float64}(sxy)
    return ConductivityField(sxx_f, copy(sxx_f), sxy_f, -sxy_f; Lx=Lx, Ly=Ly, units=units)
end

"""
    homogeneous_field(Nx, Ny, sxx, sxy; Lx=Float64(Nx), Ly=Float64(Ny), units=:e2_h) -> ConductivityField

Construct a uniform isotropic conductivity field on an `Nx × Ny` grid.
"""
function homogeneous_field(
    Nx::Integer, Ny::Integer, sxx::Real, sxy::Real;
    Lx::Real = Float64(Nx), Ly::Real = Float64(Ny), units::Symbol = :e2_h,
)
    return isotropic_field(fill(Float64(sxx), Nx, Ny), fill(Float64(sxy), Nx, Ny);
                           Lx=Lx, Ly=Ly, units=units)
end

"""
    from_resistivity(rxx, rxy; Lx=size(rxx,1), Ly=size(rxx,2), units=:e2_h) -> ConductivityField

Construct an isotropic `ConductivityField` from local resistivity components `(rxx, rxy)`
with `rho = [rxx rxy; -rxy rxx]` (`rxy > 0` for electrons at `B > 0` in dictionary signs).
Uses `sigma = rho^{-1}`: `sxx = rxx / (rxx^2 + rxy^2)`, `sxy = -rxy / (rxx^2 + rxy^2)`.
"""
function from_resistivity(
    rxx::AbstractMatrix{<:Real},
    rxy::AbstractMatrix{<:Real};
    Lx::Real = Float64(size(rxx, 1)),
    Ly::Real = Float64(size(rxx, 2)),
    units::Symbol = :e2_h,
)
    size(rxx) == size(rxy) || throw(ArgumentError("rxx and rxy must have the same size"))
    Nx, Ny = size(rxx)
    sxx = Matrix{Float64}(undef, Nx, Ny)
    sxy = Matrix{Float64}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx
        rx = Float64(rxx[i, j]); ry = Float64(rxy[i, j])
        det_r = rx * rx + ry * ry
        det_r > 0.0 || throw(ArgumentError("Zero resistivity determinant at cell ($i, $j)"))
        inv_d = 1.0 / det_r
        sxx[i, j] = rx * inv_d
        sxy[i, j] = -ry * inv_d
    end
    return isotropic_field(sxx, sxy; Lx=Lx, Ly=Ly, units=units)
end

"""
    from_resistivity(rxx, ryy, rxy, ryx; Lx, Ly, units=:e2_h) -> ConductivityField

Construct a general 2×2 `ConductivityField` by cell-wise inversion `sigma = rho^{-1}`.
"""
function from_resistivity(
    rxx::AbstractMatrix{<:Real},
    ryy::AbstractMatrix{<:Real},
    rxy::AbstractMatrix{<:Real},
    ryx::AbstractMatrix{<:Real};
    Lx::Real = Float64(size(rxx, 1)),
    Ly::Real = Float64(size(rxx, 2)),
    units::Symbol = :e2_h,
)
    sxx, syy, sxy, syx = invert_tensor_field(rxx, ryy, rxy, ryx)
    return ConductivityField(sxx, syy, sxy, syx; Lx=Lx, Ly=Ly, units=units)
end

"""
    invert_tensor_field(txx, tyy, txy, tyx) -> (ixx, iyy, ixy, iyx)

Cell-wise exact 2×2 matrix inverse of `[txx txy; tyx tyy]`. Throws `ArgumentError` if any
cell has determinant `<= 0` (singular or non-passive).
"""
function invert_tensor_field(
    txx::AbstractMatrix{<:Real},
    tyy::AbstractMatrix{<:Real},
    txy::AbstractMatrix{<:Real},
    tyx::AbstractMatrix{<:Real},
)
    Nx, Ny = size(txx)
    ixx = Matrix{Float64}(undef, Nx, Ny)
    iyy = Matrix{Float64}(undef, Nx, Ny)
    ixy = Matrix{Float64}(undef, Nx, Ny)
    iyx = Matrix{Float64}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx
        a = Float64(txx[i, j]); d = Float64(tyy[i, j])
        b = Float64(txy[i, j]); c = Float64(tyx[i, j])
        det_t = a * d - b * c
        det_t > 0.0 || throw(ArgumentError("Non-positive 2×2 tensor determinant $det_t at cell ($i, $j)"))
        inv_d = 1.0 / det_t
        ixx[i, j] =  d * inv_d
        iyy[i, j] =  a * inv_d
        ixy[i, j] = -b * inv_d
        iyx[i, j] = -c * inv_d
    end
    return ixx, iyy, ixy, iyx
end

"""
    dual_resistivity_field(cf::ConductivityField; sxx_reg=0.0) -> (rtxx, rtyy, rtxy, rtyx)

Compute the rotated resistivity tensor `rho_tilde = eps^T * rho * eps` appearing in the
dual stream-function equation `-div(rho_tilde * grad psi) = 0`, where `j = eps * grad psi
= (dpsi/dy, -dpsi/dx)`, `q = eps * E = (Ey, -Ex) = -rho_tilde * grad psi`, and
`eps = [0 1; -1 0]`.

For general `rho = [rxx rxy; ryx ryy]`, `rho_tilde = [ryy -ryx; -rxy rxx]`.
For isotropic Hall media (`rxx = ryy`, `ryx = -rxy`), `rho_tilde == rho`.
"""
function dual_resistivity_field(cf::ConductivityField; sxx_reg::Real = 0.0)
    sxx = sxx_reg > 0 ? cf.sxx .+ Float64(sxx_reg) : cf.sxx
    syy = sxx_reg > 0 ? cf.syy .+ Float64(sxx_reg) : cf.syy
    rxx, ryy, rxy, ryx = invert_tensor_field(sxx, syy, cf.sxy, cf.syx)
    return ryy, rxx, -ryx, -rxy
end

"""
    validate_passive(cf::ConductivityField; tol=1e-15)

Verify that the symmetric part `0.5 * (sigma + sigma^T)` is positive semidefinite in every
cell (dissipation `E^T sigma E >= 0`). `tol` is *relative* to the largest tensor entry of
the field, so the check is independent of the conductivity units (`e^2/h` or S).
"""
function validate_passive(cf::ConductivityField; tol::Float64 = 1e-15)
    Nx, Ny = size(cf)
    scale = max(maximum(abs, cf.sxx), maximum(abs, cf.syy), maximum(abs, cf.sxy), maximum(abs, cf.syx))
    scale > 0.0 || return true
    t1 = tol * scale; t2 = tol * scale^2
    @inbounds for j in 1:Ny, i in 1:Nx
        a = cf.sxx[i, j]; d = cf.syy[i, j]
        s = 0.5 * (cf.sxy[i, j] + cf.syx[i, j])
        (a >= -t1 && d >= -t1 && a * d - s * s >= -t2) ||
            throw(ArgumentError("Non-passive conductivity symmetric part at cell ($i, $j): " *
                                "sxx=$a, syy=$d, sym_offdiag=$s"))
    end
    return true
end

"""
    has_positive_determinant(cf::ConductivityField; sxx_reg=0.0) -> Bool

Return `true` iff `det(sigma + sxx_reg * I) > 0` in every cell (so `rho = sigma^{-1}` exists
and the dual stream-function formulation is applicable without vacuum holes).
"""
function has_positive_determinant(cf::ConductivityField; sxx_reg::Real = 0.0)
    reg = Float64(sxx_reg)
    Nx, Ny = size(cf)
    @inbounds for j in 1:Ny, i in 1:Nx
        if (cf.sxx[i, j] + reg) * (cf.syy[i, j] + reg) - cf.sxy[i, j] * cf.syx[i, j] <= 0.0
            return false
        end
    end
    return true
end

"""
    reverse_field(cf::ConductivityField) -> ConductivityField

Return the Onsager-reversed conductivity field `sigma(-B) = sigma(B)^T` (for isotropic
Hall tensors this flips `sxy -> -sxy` while keeping `sxx` unchanged).
"""
function reverse_field(cf::ConductivityField)
    return ConductivityField(copy(cf.sxx), copy(cf.syy), copy(cf.syx), copy(cf.sxy);
                             Lx=cf.Lx, Ly=cf.Ly, units=cf.units)
end

"""
    convert_units(cf::ConductivityField, target::Symbol) -> ConductivityField

Convert `cf` between `:e2_h` and `:siemens`.
"""
function convert_units(cf::ConductivityField, target::Symbol)
    target in (:e2_h, :siemens) || throw(ArgumentError("target units must be :e2_h or :siemens"))
    cf.units === target && return cf
    fac = target === :siemens ? G_K : R_K
    return ConductivityField(cf.sxx .* fac, cf.syy .* fac, cf.sxy .* fac, cf.syx .* fac;
                             Lx=cf.Lx, Ly=cf.Ly, units=target)
end
