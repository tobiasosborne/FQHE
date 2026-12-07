# Reproducible benchmark, mesh-convergence, and SYNTHETIC Route A demo runner for node tr-local.
# Usage (light work, <= 2 threads):
#   JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 julia --project=. src/tr-local/run_benchmarks.jl
#
# Writes plain-text CSV files + TOML sidecars to:
#   runs/tr-local/benchmarks/
#   runs/tr-local/demo_synthetic_bscan/

using LinearAlgebra
using Random
using Statistics
using Printf
using Dates
using TOML

include(joinpath(@__DIR__, "tr-local.jl"))
using .TrLocal

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const BENCH_DIR = joinpath(ROOT, "runs", "tr-local", "benchmarks")
const DEMO_DIR  = joinpath(ROOT, "runs", "tr-local", "demo_synthetic_bscan")
mkpath(BENCH_DIR)
mkpath(DEMO_DIR)

function git_short()
    try
        return strip(read(`git -C $ROOT rev-parse --short HEAD`, String))
    catch
        return "unknown"
    end
end

const COMMIT = git_short()
const STAMP  = Dates.format(now(UTC), "yyyy-mm-ddTHH:MM:SSZ")

function write_csv(path, header, rows)
    open(path, "w") do io
        println(io, "# node=tr-local code=src/tr-local/run_benchmarks.jl commit=$COMMIT utc=$STAMP")
        println(io, header)
        for r in rows
            println(io, r)
        end
    end
end

println("[tr-local] Running benchmarks (commit=$COMMIT, threads=$(Threads.nthreads()))...")
t0 = time()

# ---------------------------------------------------------------------------
# 1. Homogeneous Hall bar up to beta = 1e8 and Inf (sigma_xx == 0)
# ---------------------------------------------------------------------------
rows = String[]
Lx, Ly, Nx, Ny = 10.0, 1.0, 100, 10
x1, x2 = 4.0, 6.0; L = x2 - x1
for beta in (0.0, 1.0, 10.0, 100.0, 1e4, 1e8, Inf)
    if isfinite(beta)
        rxx = 1.0 / hypot(1.0, beta); rxy = beta / hypot(1.0, beta)
        cf = from_resistivity(fill(rxx, Nx, Ny), fill(rxy, Nx, Ny); Lx=Lx, Ly=Ly)
        ex_rxx = rxx * L / Ly; ex_rxy = rxy
        du = solve_hallbar(cf; x1=x1, x2=x2, formulation=:dual, scheme=:sg, contact_bc=:uniform_current)
        de = solve_hallbar(cf; x1=x1, x2=x2, formulation=:dual, scheme=:sg, contact_bc=:equipotential)
        pe = solve_hallbar(cf; x1=x1, x2=x2, formulation=:primal, scheme=:sg, contact_bc=:equipotential)
        # Finite-contact continuum reference (Rendell-Girvin, closed-form summation of
        # Eqs. (3.1)-(3.2), corner-avoiding contour integration) for the equipotential
        # solve; the bulk formulas above are its interior limit.
        fc = rendell_girvin_equipotential_exact(Lx, Ly, rxx, rxy, x1, x2, 0.5 * (x1 + x2))
        fc_rxy, fc_dev, fc_err = (fc.Rxy, fc.Rxy - ex_rxy, abs(de.Rxy - fc.Rxy))
        push!(rows, @sprintf("%.6e,%.12e,%.12e,%.3e,%.3e,%.3e,%.3e,%.3e,%.3e,%.3e,%.12e,%.3e,%.3e,%.12e,%.3e",
            beta, ex_rxx, ex_rxy,
            abs(du.Rxx_bot - ex_rxx) / ex_rxx, abs(du.Rxy - ex_rxy),
            abs(de.Rxx_bot - ex_rxx) / ex_rxx, abs(de.Rxy - ex_rxy),
            de.kvl_residual,
            abs(pe.Rxx_bot - ex_rxx) / ex_rxx, abs(pe.Rxy - ex_rxy),
            fc_rxy, fc_dev, fc_err, fc.R2t, abs(de.R2t - fc.R2t)))
    else
        # Strictly dissipationless nu = 1/3 plateau
        cf = homogeneous_field(Nx, Ny, 0.0, -1.0 / 3.0; Lx=Lx, Ly=Ly)
        de = solve_hallbar(cf; x1=x1, x2=x2, formulation=:dual, scheme=:sg, contact_bc=:equipotential)
        push!(rows, @sprintf("Inf,0.000000000000e+00,3.000000000000e+00,NaN,NaN,%.3e,%.3e,%.3e,NaN,NaN,NaN,NaN,NaN,NaN,NaN",
            abs(de.Rxx_bot), abs(de.Rxy - 3.0), de.kvl_residual))
    end
end
write_csv(joinpath(BENCH_DIR, "homogeneous_hallbar.csv"),
    "beta,exact_Rxx_RK,exact_Rxy_RK,dual_uni_relerr_Rxx,dual_uni_abserr_Rxy,dual_eq_relerr_Rxx,dual_eq_abserr_Rxy,dual_eq_kvl,primal_eq_relerr_Rxx,primal_eq_abserr_Rxy,finitecontact_Rxy_RK,finitecontact_minus_bulk_Rxy,dual_eq_abserr_Rxy_vs_finitecontact,finitecontact_R2t_RK,dual_eq_abserr_R2t_vs_finitecontact",
    rows)
println("  1/8 homogeneous_hallbar.csv done ($(round(time()-t0; digits=1))s)")

# ---------------------------------------------------------------------------
# 2. Unstabilised Q1 FEM vs SG-FVM on 2-phase chessboard (nu=1, nu=1/3)
# ---------------------------------------------------------------------------
rows = String[]
h1, h2 = -1.0, -1.0 / 3.0
for s in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-8)
    ex = dykhne_ruzin_fixed_point(s, h1, s, h2)
    for m in (8, 16)
        mask = [isodd(fld(i - 1, m) + fld(j - 1, m)) for i in 1:2m, j in 1:2m]
        cf = isotropic_field(fill(s, 2m, 2m), ifelse.(mask, h2, h1))
        sp = solve_periodic(cf; formulation=:primal, scheme=:sg)
        sd = solve_periodic(cf; formulation=:dual,   scheme=:sg)
        sq = solve_periodic(cf; formulation=:primal, scheme=:q1)
        pt_p = hypot(sp.sigma_xx - ex.sxx, sp.sigma_xy - ex.sxy) / hypot(ex.sxx, ex.sxy)
        pt_d = hypot(sd.sigma_xx - ex.sxx, sd.sigma_xy - ex.sxy) / hypot(ex.sxx, ex.sxy)
        push!(rows, @sprintf("%.1e,%d,%.8f,%.8f,%.8f,%.8f,%.3e,%.8f,%.8f,%.3e,%.6e,%.8f,%.3e,%.3e",
            s, m, ex.sxx, ex.sxy,
            sp.sigma_xx, sp.sigma_xy, semicircle_rel_error(sp.sigma_xx, sp.sigma_xy, s, h1, s, h2),
            sd.sigma_xx, sd.sigma_xy, semicircle_rel_error(sd.sigma_xx, sd.sigma_xy, s, h1, s, h2),
            sq.sigma_xx, sq.sigma_xy, pt_p, pt_d))
    end
end
write_csv(joinpath(BENCH_DIR, "q1_vs_sg_chessboard.csv"),
    "sxx_loc,m_per_square,exact_sxx,exact_sxy,sg_primal_sxx,sg_primal_sxy,sg_primal_sc_err,sg_dual_sxx,sg_dual_sxy,sg_dual_sc_err,q1_primal_sxx,q1_primal_sxy,sg_primal_tensor_relerr,sg_dual_tensor_relerr",
    rows)
println("  2/8 q1_vs_sg_chessboard.csv done ($(round(time()-t0; digits=1))s)")

# ---------------------------------------------------------------------------
# 3. Dykhne (1971a) zero-field duality (chessboard + random ensemble + smooth)
# ---------------------------------------------------------------------------
rows = String[]
for (s1, s2) in ((1.0, 4.0), (1.0, 25.0), (1.0, 100.0))
    ex = dykhne_zero_field(s1, s2)
    for m in (4, 8, 16, 32)
        mask = [isodd(fld(i - 1, m) + fld(j - 1, m)) for i in 1:2m, j in 1:2m]
        cf = isotropic_field(ifelse.(mask, s2, s1), zeros(2m, 2m))
        chk = solve_periodic_dual_check(cf)
        gm = sqrt(chk.primal.sigma_xx * chk.dual.sigma_xx)
        push!(rows, @sprintf("chessboard,%.1f,%.1f,%d,0.50,%.8f,%.8f,%.8f,%.8f,%.3e",
            s1, s2, 2m, ex, chk.primal.sigma_xx, chk.dual.sigma_xx, gm, abs(gm - ex) / ex))
    end
end
# Random 50/50 ensemble (8 seeds, N=64, corr_len=0.06)
p_vals = Float64[]; d_vals = Float64[]; comp_prod = Float64[]
s1_r, s2_r = 1.0, 9.0
for seed in 1:8
    g = synthetic_gaussian_field(64, 64; Lx=1.0, Ly=1.0, corr_len=0.06, seed=100 + seed)
    t50 = quantile(vec(g), 0.5)
    sa = ifelse.(g .<= t50, s1_r, s2_r)
    sb = ifelse.(g .<= t50, s2_r, s1_r)
    push!(p_vals, solve_periodic(isotropic_field(sa, zeros(64, 64)); formulation=:primal).sigma_xx)
    push!(d_vals, solve_periodic(isotropic_field(sb, zeros(64, 64)); formulation=:dual).sigma_xx)
    t30 = quantile(vec(g), 0.3)
    sc3 = ifelse.(g .<= t30, s1_r, s2_r)
    sc7 = ifelse.(g .<= t30, s2_r, s1_r)
    r3 = solve_periodic(isotropic_field(sc3, zeros(64, 64)); formulation=:primal).sigma_xx
    r7 = solve_periodic(isotropic_field(sc7, zeros(64, 64)); formulation=:dual).sigma_xx
    push!(comp_prod, sqrt(r3 * r7))
end
gm_r = sqrt.(p_vals .* d_vals)
push!(rows, @sprintf("random_8seeds_mean,%.1f,%.1f,64,0.50,%.8f,%.8f,%.8f,%.8f,%.3e",
    s1_r, s2_r, 3.0, mean(p_vals), mean(d_vals), mean(gm_r), abs(mean(gm_r) - 3.0) / 3.0))
push!(rows, @sprintf("random_8seeds_sem,%.1f,%.1f,64,0.50,0.0,%.8f,%.8f,%.8f,%.3e",
    s1_r, s2_r, std(p_vals)/sqrt(8), std(d_vals)/sqrt(8), std(gm_r)/sqrt(8), std(gm_r)/(3.0*sqrt(8))))
push!(rows, @sprintf("random_comp_0.3_0.7,%.1f,%.1f,64,0.30,%.8f,%.8f,NaN,%.8f,%.3e",
    s1_r, s2_r, 3.0, mean(comp_prod), std(comp_prod)/sqrt(8), abs(mean(comp_prod) - 3.0) / 3.0))
# Smooth log-symmetric (Dykhne 1971a Eq. 13)
h_sm = [0.9 * (sin(2π * i / 64) + cos(2π * j / 64)) for i in 1:64, j in 1:64]
chk_sm = solve_periodic_dual_check(isotropic_field(2.5 .* exp.(h_sm), zeros(64, 64)))
gm_sm = sqrt(chk_sm.primal.sigma_xx * chk_sm.dual.sigma_xx)
push!(rows, @sprintf("smooth_logsym,2.5,2.5,64,0.50,2.50000000,%.8f,%.8f,%.8f,%.3e",
    chk_sm.primal.sigma_xx, chk_sm.dual.sigma_xx, gm_sm, abs(gm_sm - 2.5) / 2.5))
write_csv(joinpath(BENCH_DIR, "dykhne_1971_zero_field.csv"),
    "case,s1,s2,N,frac,exact_seff,primal_sxx,dual_sxx,geom_mean,rel_err_gm",
    rows)
println("  3/8 dykhne_1971_zero_field.csv done ($(round(time()-t0; digits=1))s)")

# ---------------------------------------------------------------------------
# 4. Dykhne (1971b) magnetotransport + asymmetric DR + smooth self-dual log-normal
# ---------------------------------------------------------------------------
# full-tensor relative error ||sigma_eff - sigma_exact||_F / ||sigma_exact||_F (isotropic exact)
tensor_relerr(r, ex) = (exm = [ex.sxx ex.sxy; -ex.sxy ex.sxx]; norm(r.sigma_eff - exm) / norm(exm))
rows = String[]
m = 32
mask32 = [isodd(fld(i - 1, m) + fld(j - 1, m)) for i in 1:2m, j in 1:2m]
for beta in (0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0)
    sig1, sig2 = 1.0, 4.0
    ex = dykhne_magneto_const_beta(sig1, sig2, beta)
    s1, h1b = sig1 / (1 + beta^2), -sig1 * beta / (1 + beta^2)
    s2, h2b = sig2 / (1 + beta^2), -sig2 * beta / (1 + beta^2)
    chk = solve_periodic_dual_check(isotropic_field(ifelse.(mask32, s2, s1), ifelse.(mask32, h2b, h1b)))
    sc_p = beta > 0 ? semicircle_rel_error(chk.primal.sigma_xx, chk.primal.sigma_xy, s1, h1b, s2, h2b) : 0.0
    sc_d = beta > 0 ? semicircle_rel_error(chk.dual.sigma_xx,   chk.dual.sigma_xy,   s1, h1b, s2, h2b) : 0.0
    push!(rows, @sprintf("const_beta,%.1f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.3e,%.3e,%.4e,%.4e",
        beta, ex.sxx, ex.sxy,
        chk.primal.sigma_xx, chk.primal.sigma_xy,
        chk.dual.sigma_xx, chk.dual.sigma_xy, sc_p, sc_d,
        tensor_relerr(chk.primal, ex), tensor_relerr(chk.dual, ex)))
end
for (b1, b2) in ((1.0, 3.0), (1.0, 5.0), (2.0, 10.0))
    sig0 = 1.0
    ex = dykhne_magneto_const_sigma(sig0, b1, b2)
    s1, h1b = sig0 / (1 + b1^2), -sig0 * b1 / (1 + b1^2)
    s2, h2b = sig0 / (1 + b2^2), -sig0 * b2 / (1 + b2^2)
    chk = solve_periodic_dual_check(isotropic_field(ifelse.(mask32, s2, s1), ifelse.(mask32, h2b, h1b)))
    sc_p = semicircle_rel_error(chk.primal.sigma_xx, chk.primal.sigma_xy, s1, h1b, s2, h2b)
    sc_d = semicircle_rel_error(chk.dual.sigma_xx,   chk.dual.sigma_xy,   s1, h1b, s2, h2b)
    push!(rows, @sprintf("const_sigma_b%.0f_%.0f,%.1f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.3e,%.3e,%.4e,%.4e",
        b1, b2, 0.5*(b1+b2), ex.sxx, ex.sxy,
        chk.primal.sigma_xx, chk.primal.sigma_xy,
        chk.dual.sigma_xx, chk.dual.sigma_xy, sc_p, sc_d,
        tensor_relerr(chk.primal, ex), tensor_relerr(chk.dual, ex)))
end
for s in (0.1, 0.02, 0.005)
    s1, h1b, s2, h2b = 4s, -1.0, s, -1.0 / 3.0
    ex = dykhne_ruzin_fixed_point(s1, h1b, s2, h2b)
    chk = solve_periodic_dual_check(isotropic_field(ifelse.(mask32, s2, s1), ifelse.(mask32, h2b, h1b)))
    sc_p = semicircle_rel_error(chk.primal.sigma_xx, chk.primal.sigma_xy, s1, h1b, s2, h2b)
    sc_d = semicircle_rel_error(chk.dual.sigma_xx,   chk.dual.sigma_xy,   s1, h1b, s2, h2b)
    push!(rows, @sprintf("asym_DR_4to1_s%.3f,%.3f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.3e,%.3e,%.4e,%.4e",
        s, s, ex.sxx, ex.sxy,
        chk.primal.sigma_xx, chk.primal.sigma_xy,
        chk.dual.sigma_xx, chk.dual.sigma_xy, sc_p, sc_d,
        tensor_relerr(chk.primal, ex), tensor_relerr(chk.dual, ex)))
end
# Self-dual smooth log-normal (r0=5, rt=0.05 => |rho_eff| = sqrt(25.0025))
r0_sd, rt_sd = 5.0, 0.05
hsd = [0.6 * (sin(2π * i / 64) + cos(2π * j / 64)) for i in 1:64, j in 1:64]
chk_sd = solve_periodic_dual_check(from_resistivity(rt_sd .* exp.(hsd), r0_sd .* exp.(hsd)))
targ_sd = hypot(r0_sd, rt_sd)
ep_sd = abs(hypot(chk_sd.primal.rho_xx, chk_sd.primal.rho_xy) - targ_sd) / targ_sd
ed_sd = abs(hypot(chk_sd.dual.rho_xx,   chk_sd.dual.rho_xy)   - targ_sd) / targ_sd
# exact_sxy is inapplicable on this row: only |rho_eff| is exact, the individual
# components are numerical results. Write NaN (missing), not a computed-looking 0.
push!(rows, @sprintf("smooth_selfdual_beta100,100.0,%.6f,NaN,%.6f,%.6f,%.6f,%.6f,%.3e,%.3e,NaN,NaN",
    targ_sd, chk_sd.primal.rho_xx, chk_sd.primal.rho_xy,
    chk_sd.dual.rho_xx, chk_sd.dual.rho_xy, ep_sd, ed_sd))
write_csv(joinpath(BENCH_DIR, "dykhne_1971_magneto.csv"),
    "case,param,exact_sxx_or_rmod,exact_sxy,primal_sxx_or_rxx,primal_sxy_or_rxy,dual_sxx_or_rxx,dual_sxy_or_rxy,primal_sc_or_relerr,dual_sc_or_relerr,primal_tensor_relerr,dual_tensor_relerr",
    rows)
println("  4/8 dykhne_1971_magneto.csv done ($(round(time()-t0; digits=1))s)")

# ---------------------------------------------------------------------------
# 5. Dykhne-Ruzin semicircle sweep across filling fraction
# ---------------------------------------------------------------------------
rows = String[]
N_sc = 64
phi_c4 = [round(cospi(2 * (i - 0.5) / N_sc) + cospi(2 * (j - 0.5) / N_sc); digits=12)
          for i in 1:N_sc, j in 1:N_sc]
for (label, hA, hB, s_loc) in (("1_to_1o3_s0.02", -1.0, -1/3, 0.02),
                                ("1_to_1o3_s0.005", -1.0, -1/3, 0.005),
                                ("2o5_to_1o3_s0.005", -2/5, -1/3, 0.005),
                                ("1_to_0_s0.01", -1.0, 0.0, 0.01))
    for thr in (-1.4, -0.9, -0.5, -0.25, -0.1, -0.03, 0.0, 0.03, 0.1, 0.25, 0.5, 0.9, 1.4)
        mask = phi_c4 .>= thr
        frac = mean(mask)
        cf = isotropic_field(fill(s_loc, N_sc, N_sc), ifelse.(mask, hA, hB))
        rp = solve_periodic(cf; formulation=:primal, scheme=:sg)
        rd = solve_periodic(cf; formulation=:dual,   scheme=:sg)
        push!(rows, @sprintf("%s,%.4f,%.6f,%.6f,%.6f,%.6f,%.3e,%.6f,%.6f,%.3e",
            label, frac, rp.sigma_xx, rp.sigma_xy, rp.rho_xx, rp.rho_xy,
            semicircle_rel_error(rp.sigma_xx, rp.sigma_xy, s_loc, hA, s_loc, hB),
            rd.sigma_xx, rd.sigma_xy,
            semicircle_rel_error(rd.sigma_xx, rd.sigma_xy, s_loc, hA, s_loc, hB)))
    end
end
# Random 2-phase Gaussian-thresholded mixture (5 realizations at N=64, s=0.02)
# Note: individual finite boxes near percolation are strongly anisotropic, so we report
# Ruzin-Feng (1995) Eq. (6) determinant semicircle error (det_sc) alongside isotropic error.
for q in (0.15, 0.30, 0.42, 0.50, 0.58, 0.70, 0.85)
    sxxs = Float64[]; sxys = Float64[]; det_errs = Float64[]; anisos = Float64[]
    rxxs = Float64[]; rxys = Float64[]
    for seed in 1:5
        g = synthetic_gaussian_field(64, 64; Lx=1.0, Ly=1.0, corr_len=0.08, seed=200 + seed)
        m_r = g .>= quantile(vec(g), 1 - q)
        cf = isotropic_field(fill(0.02, 64, 64), ifelse.(m_r, -1.0, -1/3))
        rp = solve_periodic(cf; formulation=:primal, scheme=:sg)
        push!(sxxs, rp.sigma_xx); push!(sxys, rp.sigma_xy)
        push!(rxxs, rp.rho_xx);   push!(rxys, rp.rho_xy)
        push!(anisos, rp.anisotropy)
        push!(det_errs, semicircle_det_rel_error(rp.sigma_eff, 0.02, -1.0, 0.02, -1/3))
    end
    push!(rows, @sprintf("random5_1_to_1o3_s0.02,%.4f,%.6f,%.6f,%.6f,%.6f,%.3e,%.4f,NaN,%.3e",
        q, mean(sxxs), mean(sxys), mean(rxxs), mean(rxys),
        semicircle_rel_error(mean(sxxs), mean(sxys), 0.02, -1.0, 0.02, -1/3),
        mean(anisos), mean(det_errs)))
end
write_csv(joinpath(BENCH_DIR, "semicircle_sweep.csv"),
    "series,frac_phase1,primal_sxx,primal_sxy,primal_rxx,primal_rxy,primal_sc_relerr,dual_sxx_or_mean_aniso,dual_sxy,dual_sc_or_mean_det_sc_relerr",
    rows)
println("  5/8 semicircle_sweep.csv done ($(round(time()-t0; digits=1))s)")

# ---------------------------------------------------------------------------
# 6. Exact 1D density gradient on Hall bar (th-inhomogeneous-transport Eq. IT.6)
# ---------------------------------------------------------------------------
rows = String[]
Nx_g, Ny_g = 120, 20; Lx_g, Ly_g = 12.0, 1.0; hx_g = Lx_g / Nx_g; g_slope = 0.05
rxy_g = [2.0 + g_slope * (i - 0.5) * hx_g for i in 1:Nx_g, j in 1:Ny_g]
for r_loc in (0.5, 0.1, 0.05, 0.025, 0.01, 0.005, 0.002, g_slope / 30, g_slope / 35, g_slope / 50,
              5e-4, 1e-4, 1e-6)
    cf = from_resistivity(fill(r_loc, Nx_g, Ny_g), rxy_g; Lx=Lx_g, Ly=Ly_g)
    rd = solve_hallbar(cf; x1=5.0, x2=7.0, formulation=:dual,   scheme=:sg)
    rp = solve_hallbar(cf; x1=5.0, x2=7.0, formulation=:primal, scheme=:sg)
    ex = linear_gradient_hallbar_exact(g_slope, r_loc, Ly_g, 2.0)
    # Scientific format so the exponentially small low edge (exact_Rxx_top,
    # = high*exp(-gW/r)) is visible instead of printing as 0.00000000.
    push!(rows, @sprintf("%.6e,%.6e,%.8e,%.8e,%.8e,%.8e,%.3e,%.8e,%.8e,%.3e,%.3e",
        r_loc, g_slope * Ly_g / r_loc, ex.Rxx_bot, ex.Rxx_top,
        rd.Rxx_bot, rd.Rxx_top, abs(rd.Rxx_bot - ex.Rxx_bot) / ex.Rxx_bot,
        rp.Rxx_bot, rp.Rxx_top, abs(rp.Rxx_bot - ex.Rxx_bot) / ex.Rxx_bot,
        abs(rd.Rxx_top - ex.Rxx_top)))
end
write_csv(joinpath(BENCH_DIR, "linear_gradient_hallbar.csv"),
    "rho_xx_loc,gW_over_r,exact_Rxx_bot,exact_Rxx_top,dual_Rxx_bot,dual_Rxx_top,dual_relerr_bot,primal_Rxx_bot,primal_Rxx_top,primal_relerr_bot,dual_abserr_top_RK",
    rows)
println("  6/8 linear_gradient_hallbar.csv done ($(round(time()-t0; digits=1))s)")

# ---------------------------------------------------------------------------
# 7. Simon-Halperin (1994) scaling: periodic saddle (omega=1/2), 1-scale & 2-scale random
# ---------------------------------------------------------------------------
rows = String[]
N_sh = 96
xs_sh = [(i - 0.5) / N_sh * 2.0 for i in 1:N_sh]
saddle = [cos(π * (x + y)) - cos(π * (x - y)) for x in xs_sh, y in xs_sh]
for rt in (1.0, 0.3, 0.1, 0.03, 0.01, 0.005, 0.003)
    cf = from_resistivity(fill(rt, N_sh, N_sh), 10.0 .+ saddle)
    rd = solve_periodic(cf; formulation=:dual, scheme=:sg)
    rp = solve_periodic(cf; formulation=:primal, scheme=:sg)
    # Single deterministic field: sem is inapplicable (NaN). dual_rxy / primal_rxx
    # are the computed values; rho0_imposed is the imposed offset, kept separate.
    push!(rows, @sprintf("periodic_saddle,%d,%.5f,%.8f,NaN,%.8f,%.2f,%.8f,10.0",
        N_sh, rt, rd.rho_xx, rp.rho_xx, rd.max_peclet, rd.rho_xy))
end
# Single-scale smooth Gaussian random field (4 seeds, N=96, corr_len=0.05)
rts_rnd = (0.3, 0.15, 0.08, 0.04, 0.02, 0.01)
f1s = [synthetic_gaussian_field(96, 96; Lx=1.0, Ly=1.0, corr_len=0.05, seed=300 + k) for k in 1:4]
f2s = begin
    out = Matrix{Float64}[]
    for k in 1:4
        a = synthetic_gaussian_field(96, 96; Lx=1.0, Ly=1.0, corr_len=0.035, seed=400 + k)
        b = synthetic_gaussian_field(96, 96; Lx=1.0, Ly=1.0, corr_len=0.18,  seed=500 + k)
        c = a .+ b
        c ./= sqrt(mean(abs2, c))
        push!(out, c)
    end
    out
end
r1_sg = Float64[]; r2_sg = Float64[]; r1_c = Float64[]; r2_c = Float64[]
for rt in rts_rnd
    res1_sg = [solve_periodic(from_resistivity(fill(rt, 96, 96), 10.0 .+ f); formulation=:dual, scheme=:sg) for f in f1s]
    res2_sg = [solve_periodic(from_resistivity(fill(rt, 96, 96), 10.0 .+ f); formulation=:dual, scheme=:sg) for f in f2s]
    res1_c  = [solve_periodic(from_resistivity(fill(rt, 96, 96), 10.0 .+ f); formulation=:dual, scheme=:central) for f in f1s]
    res2_c  = [solve_periodic(from_resistivity(fill(rt, 96, 96), 10.0 .+ f); formulation=:dual, scheme=:central) for f in f2s]
    v1s = [r.rho_xx for r in res1_sg]; v2s = [r.rho_xx for r in res2_sg]
    v1c = [r.rho_xx for r in res1_c];  v2c = [r.rho_xx for r in res2_c]
    push!(r1_sg, mean(v1s)); push!(r2_sg, mean(v2s))
    push!(r1_c,  mean(v1c)); push!(r2_c,  mean(v2c))
    # Computed columns hold ONLY computed values: dual_rxy_mean is the four-seed
    # mean of the computed rho_xy (not the imposed offset 10.0, which lives in
    # its own rho0_imposed column). primal_rxx is not computed for random rows (NaN).
    push!(rows, @sprintf("random_1scale_4seeds_sg,96,%.5f,%.8f,%.8f,NaN,%.2f,%.8f,10.0", rt, mean(v1s), std(v1s)/2, mean(r.max_peclet for r in res1_sg), mean(r.rho_xy for r in res1_sg)))
    push!(rows, @sprintf("random_1scale_4seeds_central,96,%.5f,%.8f,%.8f,NaN,%.2f,%.8f,10.0", rt, mean(v1c), std(v1c)/2, mean(r.max_peclet for r in res1_c), mean(r.rho_xy for r in res1_c)))
    push!(rows, @sprintf("random_2scale_4seeds_sg,96,%.5f,%.8f,%.8f,NaN,%.2f,%.8f,10.0", rt, mean(v2s), std(v2s)/2, mean(r.max_peclet for r in res2_sg), mean(r.rho_xy for r in res2_sg)))
    push!(rows, @sprintf("random_2scale_4seeds_central,96,%.5f,%.8f,%.8f,NaN,%.2f,%.8f,10.0", rt, mean(v2c), std(v2c)/2, mean(r.max_peclet for r in res2_c), mean(r.rho_xy for r in res2_c)))
end
# Power-law fits: SG and central are ALWAYS compared on the same window.
# Headline window is rt/lam in [0.04, 0.30] (resolved regime); the full-range
# SG fit is reported separately in the sidecar and never compared across windows.
lx_r = log.(collect(rts_rnd))
idx_res = 1:4 # rt = 0.30, 0.15, 0.08, 0.04
omega_1scale_sg_resolved      = cov(lx_r[idx_res], log.(r1_sg[idx_res])) / var(lx_r[idx_res])
omega_2scale_sg_resolved      = cov(lx_r[idx_res], log.(r2_sg[idx_res])) / var(lx_r[idx_res])
omega_1scale_central          = cov(lx_r[idx_res], log.(r1_c[idx_res])) / var(lx_r[idx_res])
omega_2scale_central          = cov(lx_r[idx_res], log.(r2_c[idx_res])) / var(lx_r[idx_res])
omega_1scale_sg_full          = cov(lx_r, log.(r1_sg)) / var(lx_r)
omega_2scale_sg_full          = cov(lx_r, log.(r2_sg)) / var(lx_r)
write_csv(joinpath(BENCH_DIR, "simon_halperin_scaling.csv"),
    "model,N,rt_over_lam,dual_rxx_mean,dual_rxx_sem,primal_rxx,max_pe_mean,dual_rxy_mean,rho0_imposed",
    rows)
@printf("  7/8 simon_halperin_scaling.csv done (same window [0.04,0.30]: omega_1s sg=%.3f central=%.3f; omega_2s sg=%.3f central=%.3f; %.1fs)\n",
        omega_1scale_sg_resolved, omega_1scale_central, omega_2scale_sg_resolved, omega_2scale_central, time() - t0)

# ---------------------------------------------------------------------------
# 8. Mesh convergence study (smooth periodic beta=20 & smooth Hall bar)
# ---------------------------------------------------------------------------
function smooth_per_cf(N)
    xs = [(i - 0.5) / N for i in 1:N]
    sxx = [0.05 * (1.0 + 0.35 * sin(2π * x) * cos(2π * y)) for x in xs, y in xs]
    sxy = [-(1.0 + 0.25 * cos(2π * x) + 0.20 * sin(2π * y)) for x in xs, y in xs]
    return isotropic_field(sxx, sxy; Lx=1.0, Ly=1.0)
end
ref_p = solve_periodic(smooth_per_cf(128); formulation=:dual, scheme=:central)
rows = String[]
for N in (16, 24, 32, 48, 64, 96)
    cf = smooth_per_cf(N)
    sgp = solve_periodic(cf; formulation=:primal, scheme=:sg)
    sgd = solve_periodic(cf; formulation=:dual,   scheme=:sg)
    cp  = solve_periodic(cf; formulation=:primal, scheme=:central)
    q1p = solve_periodic(cf; formulation=:primal, scheme=:q1)
    push!(rows, @sprintf("periodic_beta20,%d,%.10f,%.3e,%.3e,%.3e,%.3e,%.3e",
        N, ref_p.sigma_xx,
        abs(sgp.sigma_xx - ref_p.sigma_xx),
        abs(sgd.sigma_xx - ref_p.sigma_xx),
        abs(cp.sigma_xx  - ref_p.sigma_xx),
        abs(q1p.sigma_xx - ref_p.sigma_xx),
        abs(sgp.sigma_xy - ref_p.sigma_xy)))
end
function smooth_bar_cf(Ny)
    Nx = 4 * Ny; Lx_b, Ly_b = 4.0, 1.0
    xs = [(i - 0.5) * Lx_b / Nx for i in 1:Nx]
    ys = [(j - 0.5) * Ly_b / Ny for j in 1:Ny]
    rxx = [0.15 * (1.0 + 0.3 * sin(2π * x / Lx_b)) for x in xs, y in ys]
    rxy = [1.5 + 0.2 * cos(2π * x / Lx_b) * cos(π * y / Ly_b) for x in xs, y in ys]
    return from_resistivity(rxx, rxy; Lx=Lx_b, Ly=Ly_b)
end
ref_b = solve_hallbar(smooth_bar_cf(48); x1=1.5, x2=2.5, formulation=:dual, scheme=:sg)
for Ny in (8, 12, 16, 24, 32)
    chk = solve_hallbar_dual_check(smooth_bar_cf(Ny); x1=1.5, x2=2.5)
    push!(rows, @sprintf("hallbar_beta10,%d,%.10f,%.3e,%.3e,%.3e,NaN,%.3e",
        Ny, ref_b.Rxx_sym,
        abs(chk.primal.Rxx_sym - ref_b.Rxx_sym),
        abs(chk.dual.Rxx_sym   - ref_b.Rxx_sym),
        chk.diff_Rxx_sym,
        abs(chk.dual.Rxy - ref_b.Rxy)))
end
write_csv(joinpath(BENCH_DIR, "mesh_convergence.csv"),
    "geometry,N,ref_val,err_sg_primal,err_sg_dual,err_central_or_dualdiff,err_q1_primal,err_Hall",
    rows)
println("  8/8 mesh_convergence.csv done ($(round(time()-t0; digits=1))s)")

# ---------------------------------------------------------------------------
# 8b. Finite-contact Hall bar: solvers vs Rendell-Girvin continuum (closed form)
# ---------------------------------------------------------------------------
rows = String[]
for beta in (0.5, 1.0, 3.0, 10.0), M in (10, 20, 40)
    rxx = 1.0 / hypot(1.0, beta); rxy = beta * rxx
    fcb = rendell_girvin_equipotential_exact(10.0, 1.0, rxx, rxy, 4.0, 6.0, 5.0)
    cfb = from_resistivity(fill(rxx, 10M, M), fill(rxy, 10M, M); Lx=10.0, Ly=1.0)
    db = solve_hallbar(cfb; x1=4.0, x2=6.0, formulation=:dual, contact_bc=:equipotential)
    pb = solve_hallbar(cfb; x1=4.0, x2=6.0, formulation=:primal, contact_bc=:equipotential)
    push!(rows, @sprintf("%.1f,%d,%.15e,%.15e,%.15e,%.3e,%.3e,%.3e,%.3e,%.3e,%.3e",
        beta, M, fcb.Rxx_bot, fcb.Rxy, fcb.R2t,
        db.Rxx_bot - fcb.Rxx_bot, db.Rxy - fcb.Rxy, db.R2t - fcb.R2t,
        pb.Rxx_bot - fcb.Rxx_bot, pb.Rxy - fcb.Rxy, pb.R2t - fcb.R2t))
end
write_csv(joinpath(BENCH_DIR, "rendell_girvin_finite_contact.csv"),
    "beta,Ny,rg_Rxx_x4_6_RK,rg_Rxy_mid_RK,rg_R2t_RK,dual_err_Rxx,dual_err_Rxy,dual_err_R2t,primal_err_Rxx,primal_err_Rxy,primal_err_R2t",
    rows)
println("  8b rendell_girvin_finite_contact.csv done ($(round(time()-t0; digits=1))s)")

# ---------------------------------------------------------------------------
# 8c. van der Pauw square: homogeneous four-terminal reference, contact-size dependence
# ---------------------------------------------------------------------------
rows = String[]
for placement in (:corner, :edge_mid), a in (0.0, 1/64, 1/32, 1/16, 1/8, 1/4),
    beta in (0.0, 1.0, 10.0), N in (32, 64, 128)
    rxx = 1.0 / hypot(1.0, beta); rxy = beta * rxx
    v = vdp_square(from_resistivity(fill(rxx, N, N), fill(rxy, N, N); Lx=1.0, Ly=1.0);
                   a=a, placement=placement)
    push!(rows, @sprintf("%s,%.6f,%.1f,%d,%d,%.12e,%.12e,%.12e,%.4e,%.12e,%.4e,%.3e,%.3e,%.3e",
        placement, a, beta, N, v.plus.nodes_per_contact[1], v.RA, v.RB, v.Rs, v.Rs / rxx - 1,
        v.RH_field_reversed, beta > 0 ? v.RH_field_reversed / rxy - 1 : v.RH_field_reversed,
        abs(v.RH_reciprocal - v.RH_field_reversed), v.reciprocity_residual,
        max(v.plus.current_residual, v.minus.current_residual)))
end
write_csv(joinpath(BENCH_DIR, "vdp_square.csv"),
    "placement,contact_size_over_L,beta,N,nodes_per_contact,RA_RK,RB_RK,Rs_RK,Rs_over_rhoxx_minus_1,RH_fr_RK,RH_over_rhoxy_minus_1_or_abs_at_B0,abs_RHrec_minus_RHfr,reciprocity_residual,current_residual",
    rows)
println("  8c vdp_square.csv done ($(round(time()-t0; digits=1))s)")

open(joinpath(BENCH_DIR, "sidecar.toml"), "w") do io
    TOML.print(io, Dict(
        "node" => "tr-local (restated tr-local-2)",
        "code" => "src/tr-local/run_benchmarks.jl",
        "commit" => COMMIT,
        "commit_note" => "HEAD at run time; tr-local-2 changes were uncommitted in the working tree",
        "utc" => STAMP,
        "vdp_note" => "vdp_square.csv: homogeneous square [0,1]^2, rho_xx=1/hypot(1,beta), rho_xy=beta*rho_xx; contacts numbered counter-clockwise from bottom-left; RA,RB averaged over +-B and reciprocal; exact for point contacts: RA=RB=rho_xx ln2/pi, Rs=rho_xx, RH=rho_xy",
        "rendell_girvin_note" => "rendell_girvin_finite_contact.csv: Lx/W=10, probes x=4,6, Hall at x=5; reference = closed-form summation of Rendell-Girvin Eqs.(3.1)-(3.2) with corner-avoiding contour integration",
        "units_conductivity" => "e^2/h (dimensionless)",
        "units_resistivity" => "R_K = h/e^2 (dimensionless)",
        "sign_convention" => "dictionary.tex: rho_xy = +B/(n e) > 0, sigma_xy = -n e / B < 0 for B > 0",
        "simon_halperin_fit_window_headline" => "rt_over_lam in [0.04, 0.30], same window for sg and central",
        "simon_halperin_omega_1scale_sg_fit_0p04_0p30" => round(omega_1scale_sg_resolved; digits=4),
        "simon_halperin_omega_2scale_sg_fit_0p04_0p30" => round(omega_2scale_sg_resolved; digits=4),
        "simon_halperin_omega_1scale_central_fit_0p04_0p30" => round(omega_1scale_central; digits=4),
        "simon_halperin_omega_2scale_central_fit_0p04_0p30" => round(omega_2scale_central; digits=4),
        "simon_halperin_omega_1scale_sg_fit_full_0p01_0p30" => round(omega_1scale_sg_full; digits=4),
        "simon_halperin_omega_2scale_sg_fit_full_0p01_0p30" => round(omega_2scale_sg_full; digits=4),
        "simon_halperin_saddle_note" => "periodic saddle sqrt(rt) law is an asymptotic scaling check (Simon-Halperin pp.5-8), small-loss interval rt in [0.003, 0.1] at N=96; mesh-sensitive below that",
        "input_runs" => "none (all benchmark fields generated in-driver; synthetic demo generated below)",
        "parameters" => "see section headers in src/tr-local/run_benchmarks.jl; grids/probes per CSV row",
        "periodic_ref_N" => 128,
        "periodic_ref_sxx" => ref_p.sigma_xx,
        "periodic_ref_sxy" => ref_p.sigma_xy,
        "hallbar_ref_Ny" => 48,
        "hallbar_ref_Rxx_sym" => ref_b.Rxx_sym,
        "hallbar_ref_Rxy" => ref_b.Rxy,
    ); sorted=true)
end

# ---------------------------------------------------------------------------
# 9. SYNTHETIC Route A Hall-bar B-scan demo (explicitly labelled SYNTHETIC & MODELLED)
# ---------------------------------------------------------------------------
println("[tr-local] Running SYNTHETIC Route A Hall-bar demo...")
# Fixed nominal areal density n0 = 1.0e15 m^-2 (1.0e11 cm^-2), synthetic relative fluctuation 6%
const n0_m2 = 1.0e15
Nx_d, Ny_d = 96, 24
Lx_d, Ly_d = 4.0, 1.0 # channel 4 mm x 1 mm (or dimensionless aspect 4:1), probes at x=1.5, 2.5 (L/W = 1)
base_g = synthetic_gaussian_field(Nx_d, Ny_d; Lx=Lx_d, Ly=Ly_d, corr_len=0.22, seed=2026)

# ILLUSTRATIVE SYNTHETIC placeholder gaps (Kelvin) — NOT computed from cl-gaps, NOT taken as predictions!
demo_plateaus = [
    PlateauSpec(1/3,  6.0; halfwidth=0.018, sxx_prefactor=0.35),
    PlateauSpec(2/5,  2.5; halfwidth=0.012, sxx_prefactor=0.35),
    PlateauSpec(3/5,  2.0; halfwidth=0.012, sxx_prefactor=0.35),
    PlateauSpec(2/3,  5.0; halfwidth=0.018, sxx_prefactor=0.35),
    PlateauSpec(1.0, 14.0; halfwidth=0.035, sxx_prefactor=0.35),
]
demo_pin = [(p.nu, p.halfwidth) for p in demo_plateaus]
law_demo = make_plateau_constitutive_law(demo_plateaus; mode=:smooth_lockin,
                                         sxx_compressible=0.12, transition_width=0.014,
                                         B_sign=+1, sxx_floor=1e-9)

# Save one example SYNTHETIC filling map at nu_mean = 1/3 in exact dis-screening layout
function make_demo_nu(nu_mean; rel_rms=0.06)
    nu = similar(base_g)
    @inbounds for k in eachindex(base_g)
        v = nu_mean * (1.0 + rel_rms * base_g[k])
        for (np, hw) in demo_pin
            if abs(v - np) <= hw
                v = np; break
            end
        end
        nu[k] = max(v, 0.05)
    end
    return FillingMap(nu, Lx_d, Ly_d, "mm", Dict{String,Any}(
        "status" => "SYNTHETIC",
        "note" => "Illustrative synthetic filling map for Route A demo (NOT from dis-screening)",
        "nu_mean_target" => nu_mean, "rel_density_rms" => rel_rms, "corr_len_mm" => 0.22, "seed" => 2026,
    ))
end

sample_dir = joinpath(DEMO_DIR, "sample_nu_one_third")
write_filling_map(sample_dir, make_demo_nu(1.0 / 3.0))
# Verify round-trip read from disk
r_disk = route_a_hallbar(sample_dir, law_demo, 0.12; x1=1.5, x2=2.5, units=:ohm)
write_route_a_sidecar(joinpath(DEMO_DIR, "sample_result_sidecar.toml"), r_disk)
@printf("  Disk round-trip sample (nu=1/3, T=0.12 K): Rxy=%.2f Ohm (%.6f R_K), Rxx_sym=%.4e Ohm\n",
        r_disk.Rxy, r_disk.Rxy / R_K, r_disk.Rxx_sym)

B_grid = collect(range(3.2, 14.5; length=58))
rows_demo = String[]
for T_K in (0.10, 0.30)
    for B_T in B_grid
        nu_bar = n0_m2 * H_PLANCK / (E_CHARGE * B_T)
        fm = make_demo_nu(nu_bar)
        rd = route_a_hallbar(fm, law_demo, T_K; x1=1.5, x2=2.5, units=:ohm, formulation=:dual)
        rp = route_a_hallbar(fm, law_demo, T_K; x1=1.5, x2=2.5, units=:ohm, formulation=:primal)
        push!(rows_demo, @sprintf("%.3f,%.4f,%.6f,%.6e,%.6e,%.6e,%.6f,%.6e,%.6f",
            T_K, B_T, nu_bar,
            rd.Rxx_bot, rd.Rxx_top, rd.Rxx_sym, rd.Rxy,
            abs(rd.Rxx_sym - rp.Rxx_sym), abs(rd.Rxy - rp.Rxy)))
    end
end
write_csv(joinpath(DEMO_DIR, "trace.csv"),
    "T_K,B_T,nu_mean,Rxx_bot_ohm,Rxx_top_ohm,Rxx_sym_ohm,Rxy_ohm,dual_primal_diff_Rxx_ohm,dual_primal_diff_Rxy_ohm",
    rows_demo)

open(joinpath(DEMO_DIR, "sidecar.toml"), "w") do io
    TOML.print(io, Dict(
        "status" => "SYNTHETIC_DEMO",
        "warning" => "Both the filling maps nu(r) and the local constitutive law sigma(nu, T) are SYNTHETIC/MODELLED placeholders demonstrating the Route A interface. Do NOT compare directly with experiment.",
        "filling_map_provenance" => "synthetic (Gaussian correlated field with hard plateau pinning, rel_rms=0.06, corr_len=0.22 mm, seed=2026)",
        "constitutive_law_provenance" => law_demo.status,
        "constitutive_law_name" => law_demo.name,
        "constitutive_law_description" => law_demo.description,
        "constitutive_law_parameters" => law_demo.parameters,
        "input_run_sample" => "runs/tr-local/demo_synthetic_bscan/sample_nu_one_third",
        "disk_roundtrip_Rxy_ohm_T0p12K" => r_disk.Rxy,
        "disk_roundtrip_Rxx_sym_ohm_T0p12K" => r_disk.Rxx_sym,
        "nominal_density_m2" => n0_m2,
        "grid" => [Nx_d, Ny_d],
        "hallbar_box_mm" => [Lx_d, Ly_d],
        "probe_x_mm" => [1.5, 2.5],
        "probe_L_over_W" => 1.0,
        "temperatures_K" => [0.10, 0.30],
        "units_R" => "ohm (SI); R_K = 25812.8074593045 ohm",
        "code" => "src/tr-local/run_benchmarks.jl",
        "commit" => COMMIT,
        "utc" => STAMP,
    ); sorted=true)
end

@printf("[tr-local] All benchmarks + synthetic demo completed in %.1fs.\n", time() - t0)
