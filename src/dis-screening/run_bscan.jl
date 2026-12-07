# B-scan driver: one donor configuration, fixed electron density, a list of fields B.
# Summary of solver statistics and area table: src/dis-screening/summarize_bscan.jl.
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
prov = DS.provenance()          # HEAD + source hashes, recorded ONCE at start (HEAD moves in this checkout)
tol_ν = 1e-6                    # certified bound on ‖ν − ν*‖₂ (≥ sup-norm error), filling units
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
Δsyn = 0.02          # SYNTHETIC μ jump Δ_μ in E_C at every fraction above (placeholder, not literature; not Δ_c)
report_fillings = [1/3, 2/5, 3/5, 2/3, 1.0, 2.0, 3.0]   # one row each, explicit present=false if no jump
mapsat = [1/3, 0.5, 2/3, 1.0, 1.5, 2.0]
# Declared finite-T conventions (T > 0: no cell is exactly pinned; area statistics only, no connectivity):
#  chemical, margin_kT ∈ {0, 3}: w = λ − u inside the T=0 jump interval shrunk by margin·kT
#    (margin 0 is NOT an incompressibility measure at T>0; margin 3: H5 compressibility ≤ e^-3 of edge)
#  filling, tol 1e-3: |ν − ν_f| ≤ 1e-3 (th-screening ⟨2⟩5 "declared filling tolerance")
criteria = [(:chemical, 0.0), (:chemical, 3.0), (:filling, 1e-3)]

statsf = open(joinpath(out, "stats.csv"), "w")
cols = "B_T,nu_bar,lB_nm,EC_meV,kT_over_EC,nu_std,dist_bound_nu,kkt_bound_EC,kkt_update_diag_EC," *
       "el_residual_strict_EC,el_residual_local_EC,iterations,converged,criterion,param,nu_f,mu_jump_EC," *
       "present,area,area_exact"
println(statsf, "# dis-screening B-scan; SYNTHETIC energy function (demo only). One row per (nu_bar, criterion, nu_f).")
println(statsf, "# criterion=chemical: param = margin in units of kT; criterion=filling: param = |nu - nu_f| tolerance.")
println(statsf, "# present=false: the T=0 energy function has no jump at nu_f at this B (mu_jump_EC=0, statistics NaN).")
println(statsf, "# mu_jump_EC = Delta_mu (chemical-potential jump), NOT the charge gap Delta_c. No connectivity/wrapping columns (th-spanning).")
println(statsf, "# dist_bound_nu: MODELLED bound on l2 norm over cells of nu - nu_exact (>= sup error): exact contraction argument + first-order fp model, inside the declared domain.")
println(statsf, "# kkt_bound_EC: MODELLED upper bound on the sup-norm coupled KKT violation evaluated DIRECTLY at the returned filling and multiplier (distance of lambda-psi-V to the subdifferential, plus scalar-rounding, table-evaluation and FFT allowances). kkt_update_diag_EC: exact-arithmetic update identity, no rounding, certifies nothing.")
println(statsf, "# area: fraction of cells in the mask (criterion/param); with criterion=filling and param 1e-3 a declared tolerance. area_exact: cells whose output equals nu_f exactly (see incompressible_stats).")
println(statsf, cols)
t0 = time()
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
    r = solve_screening(g, V, ef, ν̄; formfactor=fang_howard(bl), tol=tol_ν, maxiter=60_000)
    νstd = sqrt(sum(abs2, r.ν .- ν̄) / N^2)
    for (crit, par) in criteria
        kw = crit === :chemical ? (criterion=:chemical, margin=par * kT) : (criterion=:filling, tol=par)
        for J in incompressible_stats(ef0, r; fillings=report_fillings, mingap=1e-9, kw...)
            @printf(statsf, "%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.3e,%.3e,%.3e,%.3e,%.3e,%d,%s,%s,%g,%.6g,%.6g,%s,%.6g,%.6g\n",
                    B, ν̄, s.ℓ_nm, s.EC_meV, kT, νstd, r.dist_bound, r.residual, r.residual_update, r.residual_strict,
                    r.residual_local, r.iterations, r.converged, crit, par, J.νf, J.jump, J.present, J.area, J.area_exact)
        end
    end
    flush(statsf)
    @printf("ν̄=%.3f B=%.3f T  dist≤%.2e kktbound=%.2e it=%d conv=%s ν std=%.3f  t=%.0fs\n", ν̄, B, r.dist_bound,
            r.residual, r.iterations, r.converged, νstd, time() - t0)
    if any(abs(ν̄ - m) < dν / 2 for m in mapsat)
        DS.write_case(joinpath(out, @sprintf("nu%.3f", ν̄)), g, r, merge(Dict{String,Any}(
            "B_T" => B, "T_K" => T_K, "nu_bar" => ν̄, "n_cm2" => n_cm2, "box_nm" => box_nm,
            "box_units" => "box in l_B at this B; lB_nm gives the conversion", "lB_nm" => s.ℓ_nm,
            "EC_meV" => s.EC_meV, "energy_unit" => "E_C at this B",
            "energy_function" => ef0.label * " | T-smoothing H5 kT/E_C=$(kT)",
            "materials" => "data/materials/gaas.toml",
            "ee_form_factor" => "Fang-Howard b=$(fh_b)/nm (synthetic choice for demo)",
            "commit" => prov["git_head_at_start"]), donor_meta, prov))
    end
end
close(statsf)
open(joinpath(out, "sidecar.toml"), "w") do io
    TOML.print(io, merge(Dict{String,Any}("what" => "B-scan stats.csv + maps nu*/ (SYNTHETIC energy function)",
        "T_K" => T_K, "n_cm2" => n_cm2, "box_nm" => box_nm, "grid" => N, "synthetic_mu_jump_EC" => Δsyn,
        "synthetic_fractions" => fracs, "synthetic_box_dos_width_meV" => 0.1, "tol_nu" => tol_ν,
        "report_fillings" => report_fillings,
        "criteria" => "chemical margin_kT 0 and 3 (w inside T=0 jump interval shrunk by margin*kT); filling tol 1e-3; area only, transport uses nu maps",
        "domain" => "declared domain of validity: nodes/dis-screening.md, src/dis-screening/domain.jl",
        "commit" => prov["git_head_at_start"], "code" => "src/dis-screening/run_bscan.jl",
        "donor_count_note" => "Poisson count drawn with the rounded-normal approximation for mean > 500 (io.jl rand_poisson)"),
        donor_meta, prov); sorted=true)
end
println("done in $(round(time()-t0)) s")
