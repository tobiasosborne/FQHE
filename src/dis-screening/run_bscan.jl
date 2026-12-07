# B-scan driver: one donor configuration, fixed electron density, a list of fields B.
# Usage:
#   julia --project=. src/dis-screening/run_bscan.jl <case> [donors_dir|generate] [nu_min nu_max dnu] [T_K] [N]
# With `generate`, a Poisson donor sheet is generated here (DEMO parameters below, not a real sample).
# The energy function is SYNTHETIC (ef_synthetic_ll): this run demonstrates the pipeline only; the
# project's energy function will come from node cl-gaps.
include(joinpath(@__DIR__, "dis-screening.jl"))
using .DisScreening, Random, Printf, TOML
const DS = DisScreening

case = length(ARGS) >= 1 ? ARGS[1] : "demo"
src = length(ARGS) >= 2 ? ARGS[2] : "generate"
νmin, νmax, dν = length(ARGS) >= 5 ? parse.(Float64, ARGS[3:5]) : (0.25, 2.25, 0.025)
T_K = length(ARGS) >= 6 ? parse(Float64, ARGS[6]) : 0.3
Ngen = length(ARGS) >= 7 ? parse(Int, ARGS[7]) : 256

root = normpath(joinpath(@__DIR__, "..", ".."))
mat = DS.load_materials(joinpath(root, "data/materials/gaas.toml"))
out = joinpath(root, "runs/dis-screening", case); mkpath(out)

# ---- donor configuration (physical units: nm, meV) ------------------------------------------
if src == "generate"
    demo = (n_cm2=1.0e11, spacer_nm=80.0, n_d_cm2=1.0e11, box_nm=4000.0, N=Ngen, seed=1, fh_b_per_nm=0.20)
    rng = MersenneTwister(demo.seed)
    # generate in nm units with E_C-free prefactor: V(q) = −(e²/(2εε0 q)) e^{−qd}(b/(b+q))³ Σ e^{−iqR}
    gnm = DS.Grid(demo.N, demo.N, demo.box_nm, demo.box_nm)
    R = DS.random_donors(rng, gnm, demo.n_d_cm2 * 1e-14)           # per nm²
    pref_meVnm = DS.E_CHARGE^2 / (4π * mat.epsilon_r * DS.EPS0) / DS.MEV * 1e9   # e²/(4πεε0) in meV·nm
    b = demo.fh_b_per_nm
    U_meV = DS.donor_potential(gnm, R, demo.spacer_nm; formfactor=q -> (b / (b + q))^3) .* pref_meVnm
    box_nm = demo.box_nm; n_cm2 = demo.n_cm2; fh_b = b
    donor_meta = Dict("donor_source" => "generated in run_bscan.jl (DEMO: Poisson sheet, not a real sample)",
        "n_d_cm2" => demo.n_d_cm2, "spacer_nm" => demo.spacer_nm, "seed" => demo.seed,
        "donor_count" => size(R, 2), "donor_form_factor" => "Fang-Howard (b/(b+q))^3, b=$(b)/nm")
else
    U_meV, box_nm, sc = DS.load_dis_donors(src)
    n_cm2 = Float64(sc["n_cm2"]); fh_b = 0.20
    donor_meta = Dict("donor_source" => src, "donor_sidecar_commit" => get(sc, "commit", "?"),
                      "sample" => get(sc, "sample", "?"))
end
N = size(U_meV, 1)
@printf("donor potential: N=%d box=%.0f nm std=%.3f meV\n", N, box_nm, sum(abs2, U_meV) / N^2 |> sqrt)

kT_meV = DS.K_B * T_K / DS.MEV
fracs = [1/3, 2/5, 3/5, 2/3]
Δsyn = 0.02          # SYNTHETIC jump size in E_C at every fraction above (placeholder, not literature)
mapsat = [1/3, 0.5, 2/3, 1.0, 1.5, 2.0]
# incompressible = w = λ−u inside the T=0 gap by at least margin_kT·kT from both edges (convention;
# margin 0 is the T=0 pinning set, margin 3 excludes cells whose thermally activated carrier density
# under H5 is within e^-3 of the gap-edge value)
margins_kT = [0.0, 3.0]

statsf = open(joinpath(out, "stats.csv"), "w")
println(statsf, "# dis-screening B-scan; SYNTHETIC energy function; columns: B_T,nu_bar,lB_nm,EC_meV,kT_over_EC,",
        "nu_std,el_residual_EC,iterations,converged,margin_kT,nu_f,gap_EC,area_incompressible,nclusters,largest_cluster,",
        "wraps_x,wraps_y,complement_wraps_x,complement_wraps_y")
println(statsf, "B_T,nu_bar,lB_nm,EC_meV,kT_over_EC,nu_std,el_residual_EC,iterations,converged,margin_kT,nu_f,gap_EC,",
        "area_incompressible,nclusters,largest_cluster,wraps_x,wraps_y,complement_wraps_x,complement_wraps_y")
t0 = time()
νprev = nothing
for ν̄ in νmin:dν:νmax
    B = DS.n_cm2_to_B(n_cm2, ν̄)
    s = DS.scales(mat, B)
    g = DS.Grid(N, N, box_nm / s.ℓ_nm, box_nm / s.ℓ_nm)
    V = U_meV ./ s.EC_meV
    ef0 = DS.ef_synthetic_ll(mat, B; nlevels=4, box_width_meV=0.1,
                             frac_jumps=[f => Δsyn for f in fracs if f < 2])
    kT = kT_meV / s.EC_meV
    ef = kT > 0 ? thermal_smooth(ef0, kT) : ef0
    bl = fh_b * s.ℓ_nm
    r = solve_screening(g, V, ef, ν̄; formfactor=fang_howard(bl), tol=1e-7 * 1.0, maxiter=60_000)
    νstd = sqrt(sum(abs2, r.ν .- ν̄) / N^2)
    for mk in margins_kT, J in incompressible_stats(ef0, r; mingap=1e-9, margin=mk * kT)
        @printf(statsf, "%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.3e,%d,%s,%g,%.6g,%.6g,%.6g,%d,%.6g,%s,%s,%s,%s\n",
                B, ν̄, s.ℓ_nm, s.EC_meV, kT, νstd, r.residual, r.iterations, r.converged, mk, J.νf, J.gap,
                J.area, J.nclusters, J.largest, J.wraps_x, J.wraps_y, J.complement_wraps_x, J.complement_wraps_y)
    end
    flush(statsf)
    @printf("ν̄=%.3f B=%.3f T  res=%.2e it=%d  ν std=%.3f  t=%.0fs\n", ν̄, B, r.residual, r.iterations, νstd, time() - t0)
    if any(abs(ν̄ - m) < dν / 2 for m in mapsat)
        DS.write_case(joinpath(out, @sprintf("nu%.3f", ν̄)), g, r, merge(Dict{String,Any}(
            "B_T" => B, "T_K" => T_K, "nu_bar" => ν̄, "n_cm2" => n_cm2, "box_nm" => box_nm,
            "box_units" => "box in l_B at this B; lB_nm gives the conversion", "lB_nm" => s.ℓ_nm,
            "EC_meV" => s.EC_meV, "energy_unit" => "E_C at this B",
            "energy_function" => ef0.label * " | T-smoothing H5 kT/E_C=$(kT)",
            "materials" => "data/materials/gaas.toml",
            "ee_form_factor" => "Fang-Howard b=$(fh_b)/nm (synthetic choice for demo)"), donor_meta))
    end
end
close(statsf)
open(joinpath(out, "sidecar.toml"), "w") do io
    TOML.print(io, merge(Dict{String,Any}("what" => "B-scan stats.csv + maps nu*/ (SYNTHETIC energy function)",
        "T_K" => T_K, "n_cm2" => n_cm2, "box_nm" => box_nm, "grid" => N, "synthetic_jump_EC" => Δsyn,
        "synthetic_fractions" => fracs, "synthetic_box_dos_width_meV" => 0.1,
        "incompressible_criterion" => "w = lambda - u inside T=0 gap interval of the jump, shrunk by margin_kT*kT at each edge (stats.csv column margin_kT)",
        "commit" => DS.gitcommit(), "code" => "src/dis-screening/run_bscan.jl"), donor_meta); sorted=true)
end
println("done in $(round(time()-t0)) s")
