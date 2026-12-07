# xv-mobility: physical constants and derived scales.
# Internal units: length nm, energy meV, time ps. Potential energies are ELECTRON potential energies
# (attractive donor => negative). Fourier amplitudes u(q) in meV nm^2, spectra P(q) in meV^2 nm^2
# (dictionary 2D Fourier convention, th-screening Eq. sc:spec).
using TOML

const REPO = normpath(joinpath(@__DIR__, "..", ".."))

struct Material
    mstar::Float64      # m*/m_e
    eps::Float64        # relative static permittivity
    hbar::Float64       # meV ps
    h2m::Float64        # hbar^2/(2 m*)  in meV nm^2
    K::Float64          # e^2/(2 eps eps0)  in meV nm   (th-screening K = 2π b)
    qe::Float64         # elementary charge in C (SI, for mobility conversion)
    me::Float64         # kg
end

"""Read m*, ε and the CODATA constants from data/materials/gaas.toml (default entries)."""
function load_material(path = joinpath(REPO, "data", "materials", "gaas.toml"); eps = nothing, mstar = nothing)
    t = TOML.parsefile(path)["constants"]
    m = mstar === nothing ? t["gaAs_band_edge_electron_mass"]["value"] : mstar
    ε = eps === nothing ? t["gaAs_static_dielectric_low_temperature"]["value"] : eps
    e = t["elementary_charge"]["value"]
    ħSI = t["reduced_planck_constant"]["value"]
    ε0 = t["vacuum_permittivity"]["value"]
    me = t["electron_mass"]["value"]
    meV = 1e-3 * e
    ħ = ħSI / meV / 1e-12                       # meV ps
    h2m = ħSI^2 / (2 * m * me) / meV / 1e-18    # meV nm^2
    K = e^2 / (2 * ε * ε0) / meV / 1e-9         # meV nm
    Material(m, ε, ħ, h2m, K, e, me)
end

"Fermi wavevector (nm^-1) for areal density n (cm^-2), spin degeneracy 2: k_F = sqrt(2π n)."
kF_of_n(n_cm2) = sqrt(2π * n_cm2 * 1e-14)
EF(mat::Material, kF) = mat.h2m * kF^2                       # meV
vF(mat::Material, kF) = 2 * mat.h2m * kF / mat.hbar          # nm/ps
"Thomas–Fermi wavevector q_TF = K D_F = g/a_B*, g = 2 (th-screening Eq. sc:rpa); D_F = g m*/(2πħ²) = 1/(2π h2m) per meV nm²."
DF(mat::Material) = 2 / (4π * mat.h2m)                       # meV^-1 nm^-2  (g m*/(2πħ²) with g=2)
qTF(mat::Material) = mat.K * DF(mat)                         # nm^-1
"mobility in cm^2/(V s) from τ_t in ps: μ = e τ_t / m*."
mobility_cm2Vs(mat::Material, τt_ps) = mat.qe * τt_ps * 1e-12 / (mat.mstar * mat.me) * 1e4
