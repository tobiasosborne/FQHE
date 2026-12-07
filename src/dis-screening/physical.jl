# Physical units at field B (SI constants: CODATA exact/2018 values) and SYNTHETIC energy functions.

const E_CHARGE = 1.602176634e-19
const HBAR = 1.054571817e-34
const EPS0 = 8.8541878128e-12
const M_E = 9.1093837015e-31
const MU_B = 9.2740100783e-24
const K_B = 1.380649e-23
const MEV = 1.602176634e-22

"Read m*/m_e, ε, g* (default entries) from data/materials/gaas.toml."
function load_materials(path::AbstractString)
    d = TOML.parsefile(path)["constants"]
    (m_star=Float64(d["gaAs_band_edge_electron_mass"]["value"]),
     epsilon_r=Float64(d["gaAs_static_dielectric_low_temperature"]["value"]),
     g_star=Float64(d["gaAs_bulk_electron_g_factor"]["value"]), source=path)
end

"Magnetic length (nm), E_C (meV), ħω_c (meV), E_Z (meV) at field B (T)."
function scales(mat, B::Float64)
    ℓ = sqrt(HBAR / (E_CHARGE * B))
    EC = E_CHARGE^2 / (4π * mat.epsilon_r * EPS0 * ℓ)
    ħωc = HBAR * E_CHARGE * B / (mat.m_star * M_E)
    EZ = abs(mat.g_star) * MU_B * B
    (ℓ_nm=ℓ * 1e9, EC_meV=EC / MEV, hwc_meV=ħωc / MEV, EZ_meV=EZ / MEV)
end

"Filling ν = 2πℓ²n for density n (cm⁻²) at B (T)."
filling(n_cm2, B) = n_cm2 * 1e4 * 2π * HBAR / (E_CHARGE * B)

"""
    ef_synthetic_ll(mat, B; nlevels, box_width_meV, frac_jumps)

SYNTHETIC TEST ENERGY FUNCTION (not a model of record, not from cl-gaps): independent spin-split
Landau levels E = ħω_c(n+½) ± E_Z/2 (bare band mass and bare |g*| from data/materials) with a
box-shaped density of states of chosen width (a free synthetic parameter), plus chemical-potential
jumps Δ_μ of chosen sizes (in units of E_C) at chosen fractions. Energies returned in units of E_C
at B. The Δ_μ values are arbitrary placeholders chosen for testing; they are not literature values
and not charge gaps Δ_c (under th-gaps' hypotheses Δ_μ = D·Δ_c at ν = p/D).
"""
function ef_synthetic_ll(mat, B::Float64; nlevels=4, box_width_meV=0.2,
                         frac_jumps=Pair{Float64,Float64}[])
    s = scales(mat, B)
    E = Float64[]; deg = Float64[]
    for n in 0:nlevels-1, σ in (-1, 1)
        push!(E, (s.hwc_meV * (n + 0.5) + σ * s.EZ_meV / 2) / s.EC_meV); push!(deg, 1.0)
    end
    W = fill(box_width_meV / s.EC_meV, length(E))
    ef = ef_from_dos_boxes(E, W, deg;
        label="SYNTHETIC: free spin-split LLs, box DOS width $(box_width_meV) meV, B=$(B) T")
    for (νf, Δ) in frac_jumps
        ef = add_jump(ef, νf, Δ; label=ef.label * ", synthetic mu jump Delta_mu=$(Δ) E_C at nu=$(νf)")
    end
    ef
end

"Field B (T) at which density n (cm⁻²) has filling ν."
n_cm2_to_B(n_cm2, ν) = n_cm2 * 1e4 * 2π * HBAR / (E_CHARGE * ν)
