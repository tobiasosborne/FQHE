function exp4_screening_2d(; grid::Int=128, box_lB::Float64=160.0, outdir=OUTDIR)
    println("\n=== Experiment 4: 2D non-local screening & saddle statistics ===")
    t0 = time()
    Nx = Ny = grid
    Lx = Ly = box_lB
    mkpath(outdir)
    single_cap, multi_cap = 350, 300
    tol = 1e-6
    nu_bar = 1.0 / 3.0
    n_d = nu_bar / (2.0 * pi) # n_d = n (single-layer compensation)
    c13 = [CuspState(1.0 / 3.0, 0.065, 1.0 / 3.0)] # representative thick-well 1/3 gap
    c_slot_num = slot_self_energy_coeff(; nk = 48, nu = 48)

    configs = [
        ("bare_TF_ds6",      6.0, 0.0,  0.0, 1.5, 0.0, false),
        ("bare_TF_ds8",      8.0, 0.0,  0.0, 1.5, 0.0, false),
        ("bare_TF_ds10",    10.0, 0.0,  0.0, 1.5, 0.0, false),
        ("negcomp_ds8",      8.0, 0.0, -0.45, 1.5, 0.0, false),
        ("qp_blur_ds8",      8.0, 0.0, -0.45, 1.5, sqrt(3.0), false),
        ("sc_img_ds6",       6.0, 0.0, -0.45, 1.5, sqrt(3.0), true),
        ("sc_img_ds8",       8.0, 0.0, -0.45, 1.5, sqrt(3.0), true),
        ("sc_img_ds10",     10.0, 0.0, -0.45, 1.5, sqrt(3.0), true),
        ("corr_donor_ds8",   8.0, 4.0, -0.45, 1.5, sqrt(3.0), true),
    ]

    rows = Any[]
    for (name, ds, lcorr, cxc, lxc, rqp, use_sc) in configs
        ts = time()
        V_dis = generate_donor_potential(Nx, Ny, Lx, Ly, n_d, ds; seed = 2026, corr_length = lcorr)
        p = ScreeningParams(T = 0.002, lambda_z = 0.8, c_xc = cxc, l_xc = lxc, R_qp = rqp)
        v_rms_bare = std(V_dis)
        if use_sc
            out = solve_screening_sc_gaps(
                V_dis, Lx, Ly, nu_bar, c13, p;
                c_geom = c_slot_num, R_reg_fac = 0.0, tol_nu = 0.005, maxiter_inner = single_cap, tol_inner = tol,
            )
            res = out.res
            mean_ratio = out.mean_ratios[1]
            a_med = out.a_med[1]
            mask = abs.(res.z .- (1.0 / 3.0)) .<= 0.005
            f_inc = mean(mask)
        else
            res = solve_screening_2d(V_dis, Lx, Ly, nu_bar, c13, p; maxiter = single_cap, tol = tol)
            mean_ratio = 1.0
            dist, mask = estimate_strip_halfwidths(res.z, Lx, Ly, 1.0 / 3.0, 0.005)
            f_inc = mean(mask)
            a_med = any(mask) ? median(dist[mask]) * 2.0 : 0.0
        end
        # Count stationary points in the final filling window, even if the solve hit its cap.
        sads = extract_saddles(res.V_tot, Lx, Ly; mask = mask, min_curv = 1e-6)
        etun_med = isempty(sads) ? NaN : median([s.E_tun_el for s in sads])
        ds_eff = 0.065 * mean_ratio
        a_eff_from_etun = (isempty(sads) || ds_eff <= 0 || etun_med <= 0) ? NaN : sqrt(ds_eff / (2.0 * etun_med))
        dt = time() - ts
        push!(rows, (
            name, ds, lcorr, cxc, rqp, Int(use_sc),
            v_rms_bare, std(res.V_tot), std(res.nu),
            f_inc, mean_ratio, a_med, length(sads),
            etun_med, ds_eff > 0 ? etun_med / ds_eff : NaN, a_eff_from_etun,
            Int(res.converged), res.iters, dt, single_cap, tol, res.primal_res, res.dual_res,
        ))
        @printf("  %-15s f_inc=%.3f Ds/Dh=%.3f N_sad=%3d Etun/Ds=%.3f Vrms=%.3f->%.3f (%.2fs)\n",
                name, f_inc, mean_ratio, length(sads),
                ds_eff > 0 ? etun_med / ds_eff : NaN, v_rms_bare, std(res.V_tot), dt)
    end
    write_csv_with_header(
        joinpath(outdir, "screening_2d_summary.csv"),
        [
            "last-iterate diagnostics. converged requires both residuals below tolerance; no mesh or transport inference",
            "grid: $(grid)x$(grid), box L=$box_lB l_B, nu_bar=1/3, n_d=nu_bar/(2pi), Delta_h=0.065 E_C, T=0.002 E_C, lambda_z=0.8 l_B",
            "units: lengths in l_B, energies in E_C, wall_time in s; donor seed=2026",
            "a_eff_from_etun = sqrt(Delta_s / (2 E_tun_med)) is the effective saddle width in units of l_q = sqrt(3) l_B",
        ],
        [
            "config", "d_s_lB", "l_corr_lB", "c_xc", "R_qp_lB", "sc_image",
            "V_bare_rms", "V_scr_rms", "nu_rms",
            "frac_incomp", "mean_Ds_over_Dh", "a_med_lB", "n_saddles",
            "E_tun_med", "E_tun_over_Ds", "a_over_lq_from_etun",
            "converged", "iters", "wall_s", "iteration_cap", "tolerance", "primal_res", "dual_res",
        ],
        rows,
    )

    # 4b. Multi-fraction simultaneous screening sweep across LLL (nu_bar in [0.28, 0.72])
    cusps_lll = [
        CuspState(1/3, 0.065, 1/3),
        CuspState(2/5, 0.035, 1/5),
        CuspState(3/7, 0.023, 1/7),
        CuspState(4/7, 0.023, 1/7),
        CuspState(3/5, 0.035, 1/5),
        CuspState(2/3, 0.065, 1/3),
    ]
    rows_mf = Any[]
    p_mf = ScreeningParams(T = 0.0015, lambda_z = 0.8, c_xc = -0.40, l_xc = 1.5, R_qp = 1.5)
    for nu_b in (1/3, 0.365, 2/5, 3/7, 0.50, 4/7, 3/5, 2/3)
        n_d_b = nu_b / (2.0 * pi)
        V_dis = generate_donor_potential(Nx, Ny, Lx, Ly, n_d_b, 9.0; seed = 77)
        out = solve_screening_sc_gaps(
            V_dis, Lx, Ly, nu_b, cusps_lll, p_mf;
            c_geom = c_slot_num, R_reg_fac = 0.0, tol_nu = 0.004, maxiter_inner = multi_cap, tol_inner = tol,
        )
        push!(rows_mf, (
            nu_b, std(out.res.nu),
            out.frac_incomp[1], out.frac_incomp[2], out.frac_incomp[3],
            out.frac_incomp[4], out.frac_incomp[5], out.frac_incomp[6],
            out.mean_ratios[1], out.mean_ratios[2], out.mean_ratios[3],
            Int(out.res.converged), out.res.iters, multi_cap, tol, out.res.primal_res, out.res.dual_res,
        ))
    end
    write_csv_with_header(
        joinpath(outdir, "screening_multifraction_lll.csv"),
        [
            "last-iterate diagnostics. converged requires both residuals below tolerance; no mesh or transport inference",
            "grid: $(grid)x$(grid), L=$box_lB l_B, d_s=9 l_B, T=0.0015 E_C, six illustrative cusps, fixed gaps from the gapless gradient, seed=77",
            "f_* = area fraction with |z - nu_*| <= 0.004; r_* = mean Delta_s / Delta_h inside that incompressible domain",
        ],
        [
            "nu_bar", "nu_rms",
            "f_1_3", "f_2_5", "f_3_7", "f_4_7", "f_3_5", "f_2_3",
            "r_1_3", "r_2_5", "r_3_7",
            "converged", "iters", "iteration_cap", "tolerance", "primal_res", "dual_res",
        ],
        rows_mf,
    )
    @printf("  Experiment 4 done in %.2f s\n", time() - t0)
end
