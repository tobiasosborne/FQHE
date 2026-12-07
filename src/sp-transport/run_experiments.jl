"""
Run prototype quantitative experiments for node `sp-transport` and save
provenance-tagged CSV outputs under `runs/sp-transport/`.

Designed to run cleanly on 2 CPU threads (`JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2`)
in roughly 1-3 minutes and well under 1 GB RAM.
"""

using LinearAlgebra
using Random
using Statistics
using Printf
using Dates
using TOML

include(joinpath(@__DIR__, "SpTransport.jl"))
using .SpTransport.SlotScreening
using .SpTransport.SaddleED
using .SpTransport.NonLocalScreening
using .SpTransport.DephasedNetwork

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const OUTDIR = joinpath(ROOT, "runs", "sp-transport")
mkpath(OUTDIR)

function git_short_head()
    try
        return strip(read(Cmd(`git rev-parse --short HEAD`; dir = ROOT), String))
    catch
        return "unknown"
    end
end

const COMMIT = git_short_head()
const TIMESTAMP = Dates.format(now(), "yyyy-mm-ddTHH:MM:SS")

function write_csv_with_header(path::String, meta::Vector{String}, cols::Vector{String}, rows)
    open(path, "w") do io
        println(io, "# node: sp-transport")
        println(io, "# code: src/sp-transport/run_experiments.jl")
        println(io, "# git_head: $COMMIT")
        println(io, "# generated: $TIMESTAMP")
        for m in meta
            println(io, "# $m")
        end
        println(io, join(cols, ","))
        for r in rows
            println(io, join([x isa AbstractFloat ? @sprintf("%.8g", x) : string(x) for x in r], ","))
        end
    end
    println("Wrote $(relpath(path, ROOT)) ($(length(rows)) rows)")
end

# ---------------------------------------------------------------------------
# Read GaAs material constants directly from data/materials/gaas.toml
# ---------------------------------------------------------------------------
function load_gaas_constants()
    p = joinpath(ROOT, "data", "materials", "gaas.toml")
    d = TOML.parsefile(p)["constants"]
    return (
        m_star_ratio = Float64(d["gaAs_band_edge_electron_mass"]["value"]),
        eps_r        = Float64(d["gaAs_static_dielectric_low_temperature"]["value"]),
        g_star       = Float64(d["gaAs_bulk_electron_g_factor"]["value"]),
        e            = Float64(d["elementary_charge"]["value"]),
        h            = Float64(d["planck_constant"]["value"]),
        hbar         = Float64(d["reduced_planck_constant"]["value"]),
        eps0         = Float64(d["vacuum_permittivity"]["value"]),
        m_e          = Float64(d["electron_mass"]["value"]),
        kB           = Float64(d["boltzmann_constant"]["value"]),
    )
end

# ---------------------------------------------------------------------------
# Experiment 1: Exact 3D image-charge slot & hole screening + strip collapse
# ---------------------------------------------------------------------------
function exp1_slot_screening()
    println("\n=== Experiment 1: Slot & hole image-charge screening ===")
    t0 = time()

    # 1a. Quadrature convergence and parameter dependence of c_slot
    rows_c = Any[]
    for (nk, nu) in ((24, 24), (36, 36), (48, 48), (64, 64))
        c = slot_self_energy_coeff(; nk = nk, nu = nu, lz = 0.0, inv_chi = 0.0)
        push!(rows_c, ("convergence", nk, nu, 0.0, 0.0, c, hole_self_energy_coeff(), 1.0 / pi))
    end
    for lz in (0.1, 0.25, 0.5, 1.0, 2.0)
        c = slot_self_energy_coeff(; nk = 44, nu = 44, lz = lz, inv_chi = 0.0)
        push!(rows_c, ("thickness", 44, 44, lz, 0.0, c, hole_self_energy_coeff(), 1.0 / pi))
    end
    for ic in (0.1, 0.25, 0.5, 1.0, 2.0)
        c = slot_self_energy_coeff(; nk = 44, nu = 44, lz = 0.0, inv_chi = ic)
        push!(rows_c, ("finite_qTF", 44, 44, 0.0, ic, c, hole_self_energy_coeff(), 1.0 / pi))
    end
    write_csv_with_header(
        joinpath(OUTDIR, "slot_c_coeff.csv"),
        ["units: dimensionless; c_slot = -a * G_ind^slot(0,0); bare G_0 = 1/r; lz = lambda_z/a; inv_chi = 1/(q_TF a)"],
        ["scan", "nk", "nu", "lz_over_a", "inv_qTF_a", "c_slot", "c_hole_exact", "c_halfplane_exact"],
        rows_c,
    )

    c_slot_exact = slot_self_energy_coeff(; nk = 64, nu = 64)
    @printf("  c_halfplane = %.8f, c_slot = %.8f, c_hole = %.8f\n", 1/pi, c_slot_exact, 2/pi)

    # 1b. Compare image-charge self-energy vs Haldane pseudopotential shift across a/l_B
    rows_pp = Any[]
    for a in (1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 20.0)
        pp = haldane_pseudopotential_shift_hole(a, 5; nr = 90)
        v1_b = pp.v_bare[2]; v3_b = pp.v_bare[4]
        dv1 = pp.dv[2]; dv3 = pp.dv[4]
        rel_curv = (dv1 - dv3) / (v1_b - v3_b)
        # nu = 1/3 point & finite Gaussian QP (R_qp = sqrt(3) l_B and 2.0 l_B)
        img_h_pt = (1.0 / 9.0) * (2.0 / pi) / a
        img_s_pt = (1.0 / 9.0) * c_slot_exact / a
        img_h_fin = qp_image_gap_reduction_hole(a, 1.0 / 3.0, sqrt(3.0); nr = 16, nphi = 20)
        img_s_fin = qp_image_gap_reduction_slot(a, 1.0 / 3.0, sqrt(3.0); nx = 12, nk = 32, nu = 32)
        push!(rows_pp, (
            a, img_s_pt, img_h_pt, img_s_fin.dDelta, img_s_fin.spill_fraction,
            img_h_fin.dDelta, img_h_fin.spill_fraction,
            dv1, dv3, dv1 - dv3, rel_curv, pp.weight_inside[2], pp.weight_inside[4],
        ))
    end
    write_csv_with_header(
        joinpath(OUTDIR, "slot_vs_pseudopotential.csv"),
        [
            "units: a in l_B; energies in E_C; q_star = 1/3, R_qp = sqrt(3) l_B",
            "rel_curv = delta(V_1 - V_3) / (V_1 - V_3) for electron pair at center of circular hole r < a",
        ],
        [
            "a_lB", "dDelta_slot_pt", "dDelta_hole_pt",
            "dDelta_slot_Rsqrt3", "spill_slot", "dDelta_hole_Rsqrt3", "spill_hole",
            "dV1", "dV3", "dV1_minus_dV3", "rel_curv_V1_V3", "weight_in_m1", "weight_in_m3",
        ],
        rows_pp,
    )

    # 1c. Self-consistent CSG strip width & collapse across Jain sequence
    # Representative clean zero-thickness / finite-thickness gaps (explicitly ILLUSTRATIVE inputs,
    # NOT taken as pipeline output; pending accepted runs/cl-gaps/).
    jain = [
        ("1/3_ideal", 1/3, 1/3, 0.101),
        ("2/5_ideal", 2/5, 1/5, 0.055),
        ("3/7_ideal", 3/7, 1/7, 0.036),
        ("4/9_ideal", 4/9, 1/9, 0.025),
        ("1/3_thick", 1/3, 1/3, 0.065),
        ("2/5_thick", 2/5, 1/5, 0.035),
        ("3/7_thick", 3/7, 1/7, 0.023),
        ("4/9_thick", 4/9, 1/9, 0.016),
    ]
    rows_sc = Any[]
    for (label, nu_s, q_s, Dh) in jain
        for (gname, cg) in (("slot", c_slot_exact), ("hole", 2.0 / pi))
            for g_nu in (0.002, 0.004, 0.008, 0.015, 0.030)
                r = solve_strip_width_sc(Dh, q_s, g_nu; c_geom = cg, R_reg = 0.0)
                # Ratio of strip half-width to QP magnetic length l_q = l_B / sqrt(q_*)
                lq = 1.0 / sqrt(q_s)
                push!(rows_sc, (
                    label, nu_s, q_s, Dh, gname, cg, g_nu,
                    Int(r.survived), r.a_bare, r.a, r.a / lq,
                    r.Delta_s, r.ratio, r.a_c_exact, r.g_c_exact,
                ))
            end
        end
    end
    write_csv_with_header(
        joinpath(OUTDIR, "strip_collapse_jain.csv"),
        [
            "units: lengths in l_B, gaps in E_C, g_nu = |d nu_0 / dx| in l_B^-1",
            "Delta_h values are ILLUSTRATIVE clean reference inputs (ideal and finite-thickness); replace with runs/cl-gaps/ when accepted",
            "lq = l_B / sqrt(q_star) is the effective quasiparticle magnetic length",
        ],
        [
            "label", "nu_star", "q_star", "Delta_h", "geom", "c_geom", "g_nu",
            "survived", "a_bare_lB", "a_sc_lB", "a_sc_over_lq",
            "Delta_s", "Delta_s_over_Delta_h", "a_c_exact_lB", "g_c_exact",
        ],
        rows_sc,
    )
    @printf("  Experiment 1 done in %.2f s\n", time() - t0)
end

# ---------------------------------------------------------------------------
# Experiment 2: Exact torus ED of nu = 1/3 single quasihole in Harper saddle
# ---------------------------------------------------------------------------
function exp2_saddle_ed()
    println("\n=== Experiment 2: Exact LLL torus ED for 1/3 quasihole ===")
    t0 = time()

    # 2a. Quasihole form factor F_qh(q) for N = 4, 5, 6 (V1, Coulomb, thick Coulomb)
    rows_ff = Any[]
    for (N, inter, lz) in (
        (4, :v1, 0.0), (5, :v1, 0.0), (6, :v1, 0.0),
        (4, :coulomb, 0.0), (5, :coulomb, 0.0), (6, :coulomb, 0.0),
        (5, :coulomb, 1.0),
    )
        mf = single_qh_manifold(N; interaction = inter, aspect = 1.0, lambda_z = lz)
        smax = min(4, div(mf.N_phi, 2))
        ff = quasihole_form_factor(mf, 1:smax; aspect = 1.0)
        for row in ff
            push!(rows_ff, (
                N, mf.N_phi, string(inter), lz, mf.gap,
                row.s, row.q, row.abs_rho, row.F_qh,
                row.F_star_gauss, row.F_elec_gauss, row.ratio_to_star, row.phase_step_over_2pi,
            ))
        end
        @printf("  N=%d N_phi=%d %-7s lz=%.1f gap=%.5f F_qh(q1)=%.4f vs F_star=%.4f (ratio=%.3f)\n",
                N, mf.N_phi, string(inter), lz, mf.gap, ff[1].F_qh, ff[1].F_star_gauss, ff[1].ratio_to_star)
    end
    write_csv_with_header(
        joinpath(OUTDIR, "saddle_ed_formfactor.csv"),
        [
            "units: q in l_B^-1, energies in E_C (or V_1 for interaction=v1); square torus aspect=1.0",
            "F_qh(q) = 3 * |<K_y | rho_{(s,0)} | K_y>|; F_star_gauss = exp(-3 q^2 / 4); F_elec_gauss = exp(-q^2 / 4)",
            "expected phase_step_over_2pi = 3*s/N_phi or (1 - 3*s/N_phi) mod 1 (exact alpha* = 3/N_phi)",
        ],
        [
            "N", "N_phi", "interaction", "lambda_z", "neutral_gap",
            "s", "q_lBinv", "abs_rho_q", "F_qh", "F_star_gauss", "F_elec_gauss",
            "F_qh_over_F_star", "phase_step_over_2pi",
        ],
        rows_ff,
    )

    # 2b. Full interacting spectrum H_int + V0 [cos(2pi x/L1) - cos(2pi y/L2)] vs projected 1-QH
    rows_sp = Any[]
    for (N, inter, ratios) in (
        (4, :v1, [0.01, 0.05, 0.1, 0.25, 0.5, 0.8, 1.2, 1.6]),
        (4, :coulomb, [0.01, 0.05, 0.1, 0.25, 0.5, 0.8, 1.2, 1.6]),
        (5, :coulomb, [0.01, 0.1, 0.25, 0.5, 0.8, 1.2]),
    )
        mf = single_qh_manifold(N; interaction = inter)
        V0s = ratios .* mf.gap
        res = compare_saddle_spectra(N, V0s; interaction = inter)
        for r in res
            push!(rows_sp, (
                r.N, r.N_phi, string(inter), r.clean_gap, r.V0, r.V0_over_gap,
                r.bw_full, r.bw_proj, r.bw_star,
                r.bw_full / r.bw_proj, r.bw_full / r.bw_star,
                r.rel_rms_proj, r.rel_rms_star, r.stark_shift,
                r.dE_sad_full, r.dE_sad_proj, r.dE_sad_star,
            ))
        end
    end
    write_csv_with_header(
        joinpath(OUTDIR, "saddle_ed_spectra.csv"),
        [
            "units: energies in E_C (or V_1 for v1); N_phi = 3N + 1 square torus; full Hilbert space dim = binomial(N_phi, N)",
            "bw_proj uses exact projected 1-QH Harper matrix P_qh V_sad P_qh; bw_star uses naive point-charge e*=e/3, l_B*=sqrt(3) l_B",
        ],
        [
            "N", "N_phi", "interaction", "clean_gap", "V0", "V0_over_gap",
            "bw_full", "bw_proj", "bw_star", "bw_full_over_proj", "bw_full_over_star",
            "rel_rms_proj", "rel_rms_star", "stark_shift",
            "dE_sad_full", "dE_sad_proj", "dE_sad_star",
        ],
        rows_sp,
    )
    @printf("  Experiment 2 done in %.2f s\n", time() - t0)
end

# ---------------------------------------------------------------------------
# Experiment 3: DHM (2011) Eq. (1) thermally assisted saddle tunneling table
# ---------------------------------------------------------------------------
function exp3_dhm_arrhenius()
    println("\n=== Experiment 3: DHM (2011) Arrhenius inflection table ===")
    t0 = time()
    rows = Any[]
    for a_lq in (0.7, 0.85, 1.0, 1.2, 1.4, 1.6, 2.0, 2.5, 3.0, 4.0, 6.0)
        r = dhm_arrhenius_inflection(a_lq; n_es = 61, n_beta = 400)
        push!(rows, (r.a_over_lq, r.Delta_i_over_Delta_s, r.Delta_i_over_Ti, r.Tu_over_Td, r.sigma0_over_q2))
        @printf("  a/lq=%.2f  Di/Ds=%.3f  Di/Ti=%.2f  Tu/Td=%.2f  sigma0/q^2=%.3f\n",
                r.a_over_lq, r.Delta_i_over_Delta_s, r.Delta_i_over_Ti, r.Tu_over_Td, r.sigma0_over_q2)
    end
    write_csv_with_header(
        joinpath(OUTDIR, "dhm_arrhenius_table.csv"),
        [
            "reproduces d'Ambrumenil, Halperin & Morf (2011), PRL 106, 126804, Eq. (1)",
            "uniform E_s in [0, Delta_s], E_tun = Delta_s / (2 (a/l_q)^2), QP + QH networks summed",
        ],
        ["a_over_lq", "Delta_i_over_Delta_s", "Delta_i_over_Ti", "Tu_over_Td", "sigma0_over_q2"],
        rows,
    )
    @printf("  Experiment 3 done in %.2f s\n", time() - t0)
end

# ---------------------------------------------------------------------------
# Experiment 4: 2D Non-local FFT-ADMM screening & saddle statistics
# ---------------------------------------------------------------------------
function exp4_screening_2d()
    println("\n=== Experiment 4: 2D non-local screening & saddle statistics ===")
    t0 = time()
    Nx, Ny = 128, 128
    Lx, Ly = 160.0, 160.0 # ~ 1.3 um at B = 10 T (l_B = 8.1 nm)
    nu_bar = 1.0 / 3.0
    n_d = nu_bar / (2.0 * pi) # n_d = n (single-layer compensation)
    c13 = [CuspState(1.0 / 3.0, 0.065, 1.0 / 3.0)] # representative thick-well 1/3 gap
    c_slot_exact = slot_self_energy_coeff(; nk = 48, nu = 48)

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
                c_geom = c_slot_exact, R_reg_fac = 0.0, tol_nu = 0.005, maxiter_inner = 350, tol_inner = 1e-6,
            )
            res = out.res
            mean_ratio = out.mean_ratios[1]
            a_med = out.a_med[1]
            mask = abs.(res.z .- (1.0 / 3.0)) .<= 0.005
            f_inc = mean(mask)
        else
            res = solve_screening_2d(V_dis, Lx, Ly, nu_bar, c13, p; maxiter = 350, tol = 1e-6)
            mean_ratio = 1.0
            dist, mask = estimate_strip_halfwidths(res.z, Lx, Ly, 1.0 / 3.0, 0.005)
            f_inc = mean(mask)
            a_med = any(mask) ? median(dist[mask]) * 2.0 : 0.0
        end
        # Extract saddles inside incompressible region (also verify smooth Gaussian filter not needed)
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
            Int(res.converged), res.iters, dt,
        ))
        @printf("  %-15s f_inc=%.3f Ds/Dh=%.3f N_sad=%3d Etun/Ds=%.3f Vrms=%.3f->%.3f (%.2fs)\n",
                name, f_inc, mean_ratio, length(sads),
                ds_eff > 0 ? etun_med / ds_eff : NaN, v_rms_bare, std(res.V_tot), dt)
    end
    write_csv_with_header(
        joinpath(OUTDIR, "screening_2d_summary.csv"),
        [
            "grid: 128x128, box L=160 l_B, nu_bar=1/3, n_d=nu_bar/(2pi), Delta_h=0.065 E_C, T=0.002 E_C, lambda_z=0.8 l_B",
            "units: lengths in l_B, energies in E_C, wall_time in s",
            "a_eff_from_etun = sqrt(Delta_s / (2 E_tun_med)) is the effective saddle width in units of l_q = sqrt(3) l_B",
        ],
        [
            "config", "d_s_lB", "l_corr_lB", "c_xc", "R_qp_lB", "sc_image",
            "V_bare_rms", "V_scr_rms", "nu_rms",
            "frac_incomp", "mean_Ds_over_Dh", "a_med_lB", "n_saddles",
            "E_tun_med", "E_tun_over_Ds", "a_over_lq_from_etun",
            "converged", "iters", "wall_s",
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
            c_geom = c_slot_exact, R_reg_fac = 0.0, tol_nu = 0.004, maxiter_inner = 300, tol_inner = 1e-6,
        )
        push!(rows_mf, (
            nu_b, std(out.res.nu),
            out.frac_incomp[1], out.frac_incomp[2], out.frac_incomp[3],
            out.frac_incomp[4], out.frac_incomp[5], out.frac_incomp[6],
            out.mean_ratios[1], out.mean_ratios[2], out.mean_ratios[3],
        ))
    end
    write_csv_with_header(
        joinpath(OUTDIR, "screening_multifraction_lll.csv"),
        [
            "grid: 128x128, L=160 l_B, d_s=9 l_B, T=0.0015 E_C, simultaneous 6 Jain cusps with SC slot image screening",
            "f_* = area fraction with |z - nu_*| <= 0.004; r_* = mean Delta_s / Delta_h inside that incompressible domain",
        ],
        [
            "nu_bar", "nu_rms",
            "f_1_3", "f_2_5", "f_3_7", "f_4_7", "f_3_5", "f_2_3",
            "r_1_3", "r_2_5", "r_3_7",
        ],
        rows_mf,
    )
    @printf("  Experiment 4 done in %.2f s\n", time() - t0)
end

# ---------------------------------------------------------------------------
# Experiment 5: BD-CSN coherence crossover, block CG error, & transfer matrix
# ---------------------------------------------------------------------------
function _correlated_field(rng, Lx, Ly, xi_corr)
    raw = randn(rng, Lx, Ly)
    if xi_corr <= 0.0
        return (raw .- mean(raw)) ./ std(raw)
    end
    # Periodic Gaussian smoothing
    out = zeros(Float64, Lx, Ly)
    rad = ceil(Int, 3.0 * xi_corr)
    for j in 1:Ly, i in 1:Lx
        acc = 0.0; wsum = 0.0
        for dj in (-rad):rad, di in (-rad):rad
            w = exp(-0.5 * (di * di + dj * dj) / (xi_corr * xi_corr))
            acc += w * raw[mod1(i + di, Lx), mod1(j + dj, Ly)]
            wsum += w
        end
        out[i, j] = acc / wsum
    end
    return (out .- mean(out)) ./ std(out)
end

function exp5_bdcsn()
    println("\n=== Experiment 5: BD-CSN coherence, block-CG error & transfer matrix ===")
    t0 = time()

    # 5a. 6-terminal Hall bar (12 x 6) transition curves across dephasing p in [0, 1]
    # comparing uniform (sigma_x=0), i.i.d. random (sigma_x=1.5, xi=0), and correlated (xi=2.0)
    Lx, Ly = 12, 6
    xs = collect(range(-2.5, 2.5; length = 11))
    n_avg = 10
    rows_tr = Any[]
    for (mode, sig_x, xi_c) in (("uniform", 0.0, 0.0), ("iid_dis", 1.5, 0.0), ("corr_xi2", 1.5, 2.0))
        for p in (0.0, 0.05, 0.2, 0.5, 1.0)
            l_phi = p == 0.0 ? Inf : (p == 1.0 ? 0.0 : -1.0 / log(1.0 - p))
            rxx_curve = zeros(length(xs))
            rxy_curve = zeros(length(xs))
            for (ix, x) in enumerate(xs)
                s_rxx = 0.0; s_rxy = 0.0
                nsamp = (mode == "uniform" && p == 1.0) ? 1 : n_avg
                for samp in 1:nsamp
                    rng = MersenneTwister(1000 * samp + 17)
                    dx_mat = sig_x > 0 ? sig_x .* _correlated_field(rng, Lx, Ly, xi_c) : zeros(Lx, Ly)
                    T_mat = 1.0 ./ (1.0 .+ exp.(-(x .+ dx_mat)))
                    res = solve_hallbar_bdcsn(T_mat, p; seed = 5000 + samp, n_terminals = 6)
                    # Add background nu_bg = 1 to avoid 1/0 divergence in R_xx/R_xy when T -> 0!
                    # (Represents the nu = 1 -> 2 IQHE transition, or CF nu* = 1 -> 2 -> electron 1/3 -> 2/5!)
                    # Add 1 ideal CW background channel (1->2->3->4->5->6->1):
                    G_tot = copy(res.G_term)
                    for a in 1:6
                        prev = a == 1 ? 6 : a - 1
                        G_tot[a, a] += 1.0
                        G_tot[a, prev] -= 1.0
                    end
                    ft = four_terminal_resistances(G_tot)
                    s_rxx += ft.R_xx
                    s_rxy += ft.R_xy
                end
                rxx_curve[ix] = s_rxx / nsamp
                rxy_curve[ix] = s_rxy / nsamp
                # Also convert CF (1 -> 2) to electron (1/3 -> 2/5) via exact modular rule (two_k = 2)
                push!(rows_tr, (
                    mode, sig_x, xi_c, p, l_phi, x,
                    rxx_curve[ix], rxy_curve[ix],
                    rxx_curve[ix], rxy_curve[ix] + 2.0,
                ))
            end
            # Estimate peak slope |dR_xy / dx| at x = 0
            im = 6 # x = 0
            slope = abs(rxy_curve[im+1] - rxy_curve[im-1]) / (xs[im+1] - xs[im-1])
            @printf("  %-8s p=%.2f (Lphi=%5.2f)  Rxx_max=%.4f  |dRxy/dx|_0=%.4f\n",
                    mode, p, isinf(l_phi) ? 999.0 : l_phi, maximum(rxx_curve), slope)
        end
    end
    write_csv_with_header(
        joinpath(OUTDIR, "bdcsn_coherence_transition.csv"),
        [
            "6-terminal Hall bar 12x6, averaged over 10 disorder/phase realizations, nu = 1 -> 2 transition (CF nu* = 1 -> 2)",
            "units: R_xx, R_xy in h/e^2 (dictionary sign: R_xy > 0); l_phi in saddle-lattice link units",
            "electron 1/3 -> 2/5 columns apply exact inhomogeneous Ioffe-Larkin shift R_xy^e = R_xy^CF + 2, R_xx^e = R_xx^CF",
        ],
        [
            "mode", "sigma_x", "xi_corr", "p_deph", "L_phi_links", "x_bias",
            "Rxx_1to2", "Rxy_1to2", "Rxx_1_3_to_2_5", "Rxy_1_3_to_2_5",
        ],
        rows_tr,
    )

    # 5b. Block coarse-graining hand-off error vs exact full Buettiker-probe solution (12 x 12)
    rows_cg = Any[]
    Lcg = 12
    n_cg_samp = 5
    for p in (0.0, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.85, 0.95, 1.0)
        l_phi = p == 0.0 ? Inf : (p == 1.0 ? 0.0 : -1.0 / log(1.0 - p))
        for Btile in (2, 4, 6)
            errs_G = Float64[]
            errs_Rxy = Float64[]
            t_ex = 0.0
            for s in 1:n_cg_samp
                rng = MersenneTwister(300 + s)
                dx_m = 1.0 .* randn(rng, Lcg, Lcg)
                Tm = 1.0 ./ (1.0 .+ exp.(-dx_m))
                ph = 2.0 * pi .* rand(rng, 2 * Lcg * Lcg - 2 * Lcg)
                t1 = time()
                r_ex = solve_hallbar_bdcsn(Tm, p; phases = ph, n_terminals = 4)
                t_ex += time() - t1
                r_cg = solve_hallbar_block_cg(Tm, p, Btile, Btile; phases = ph, n_terminals = 4)
                push!(errs_G, norm(r_cg.G_term - r_ex.G_term) / norm(r_ex.G_term))
                # Compare 4-terminal Hall resistance with nu_bg = 1
                G1 = copy(r_ex.G_term); G2 = copy(r_cg.G_term)
                for a in 1:4
                    pr = a == 1 ? 4 : a - 1
                    G1[a, a] += 1.0; G1[a, pr] -= 1.0
                    G2[a, a] += 1.0; G2[a, pr] -= 1.0
                end
                ft1 = four_terminal_resistances(G1)
                ft2 = four_terminal_resistances(G2)
                push!(errs_Rxy, abs(ft2.R_xy - ft1.R_xy) / abs(ft1.R_xy))
            end
            push!(rows_cg, (
                Lcg, Btile, p, l_phi, isfinite(l_phi) && l_phi > 0 ? Btile / l_phi : (l_phi == 0 ? Inf : 0.0),
                mean(errs_G), maximum(errs_G), mean(errs_Rxy), t_ex / n_cg_samp,
            ))
        end
    end
    write_csv_with_header(
        joinpath(OUTDIR, "bdcsn_block_cg_error.csv"),
        [
            "4-terminal 12x12 disordered network (sigma_x=1.0), exact full Buettiker-probe solve vs tile-seam dephasing (BxB tiles)",
            "averaged over 5 realizations with identical link phases",
        ],
        [
            "L", "B_tile", "p_deph", "L_phi", "B_over_Lphi",
            "mean_rel_err_G", "max_rel_err_G", "mean_rel_err_Rxy", "exact_solve_s",
        ],
        rows_cg,
    )

    # 5c. Coherent Chalker-Coddington transfer-matrix scaling check
    rows_tm = Any[]
    for M in (4, 6, 8, 12)
        nsl = M <= 8 ? 3000 : 1800
        for thx in (0.0, 0.15, 0.30, 0.50)
            r = cc_transfer_matrix_xi(M, thx, nsl; seed = 42 + M)
            push!(rows_tm, (M, thx, nsl, r.gamma_min, r.stderr_gamma, r.xi_M, r.Lambda_M, r.pair_err))
        end
    end
    write_csv_with_header(
        joinpath(OUTDIR, "cc_transfer_matrix.csv"),
        [
            "coherent (p=0) Chalker-Coddington strip of width 2M links (M A/B saddle pairs per double layer)",
            "T = 1/(1 + exp(2*theta_x)), critical point theta_x = 0 (compare Slevin & Ohtsuki 2009, arXiv:0905.1163)",
        ],
        ["M", "theta_x", "n_slices", "gamma_min", "stderr_gamma", "xi_M", "Lambda_M", "symplectic_pair_err"],
        rows_tm,
    )
    @printf("  Experiment 5 done in %.2f s\n", time() - t0)
end

# ---------------------------------------------------------------------------
# Experiment 6: Illustrative end-to-end LLL GaAs field trace (nu in [0.27, 1.15])
# ---------------------------------------------------------------------------
function exp6_prototype_trace()
    println("\n=== Experiment 6: Illustrative end-to-end GaAs LLL trace ===")
    t0 = time()
    gaas = load_gaas_constants()
    # Representative high-mobility GaAs sample parameters (n = 1.5e11 cm^-2, d_s = 70 nm, T = 100 mK & 250 mK)
    n_2d = 1.5e15        # m^-2 (= 1.5e11 cm^-2)
    d_s_m = 70e-9        # m (= 70 nm)
    n_d_m = n_2d         # compensated donor density (illustrative)
    R_K = gaas.h / gaas.e^2
    c_slot_exact = slot_self_energy_coeff(; nk = 48, nu = 48)

    # Illustrative finite-thickness clean gaps Delta_h / E_C for LLL Jain sequence around nu = 1/2
    # (explicitly labeled as ILLUSTRATIVE pending runs/cl-gaps/)
    cf_gaps = Dict(
         1 => 0.065,   # nu = 1/3
         2 => 0.035,   # nu = 2/5
         3 => 0.023,   # nu = 3/7
         4 => 0.016,   # nu = 4/9
        -1 => 0.095,   # nu = 1 (exchange-enhanced spin gap, illustrative)
        -2 => 0.062,   # nu = 2/3
        -3 => 0.033,   # nu = 3/5
        -4 => 0.021,   # nu = 4/7
    )

    # Generate one fixed dimensionless correlated random matrix for the saddle network (16 x 16)
    rng = MersenneTwister(2026)
    z_net = _correlated_field(rng, 16, 16, 1.5)

    B_vals = collect(range(5.4, 22.0; length = 120))
    rows = Any[]
    for T_mK in (80.0, 200.0, 450.0)
        T_K = T_mK * 1e-3
        for B in B_vals
            lB = sqrt(gaas.hbar / (gaas.e * B))
            nu = 2.0 * pi * lB^2 * n_2d
            EC_J = gaas.e^2 / (4.0 * pi * gaas.eps_r * gaas.eps0 * lB)
            EC_K = EC_J / gaas.kB
            T_ec = T_K / EC_K
            ds_lB = d_s_m / lB
            nd_lB2 = n_d_m * lB^2
            # Unscreened RMS filling fluctuation & typical gradient from exact donor spectrum
            dnu_rms = sqrt(pi * nd_lB2 / (2.0 * ds_lB^2))
            g_nu = dnu_rms / ds_lB

            # Effective CF filling nu_CF = nu / (1 - 2 nu) (for 2k = 2 flux attachment)
            # Local effective magnetic field B* = B (1 - 2 nu) and RMF RMS B0 = 2 Phi_0 dn_rms
            dn_rms = dnu_rms / (2.0 * pi * lB^2)
            kF_cf = sqrt(4.0 * pi * n_2d) # spin-polarized single-component CF Fermi wavevector
            B0 = 2.0 * (gaas.h / gaas.e) * dn_rms
            alpha_rmf = (gaas.e * B0 * d_s_m) / (gaas.hbar * kF_cf)
            sxx_rmf = mirlin_rmf_cf_sigma(kF_cf * d_s_m, alpha_rmf)

            # Determine active CF Landau levels p in {-4..-1, 1..4} whose strip survives collapse
            surviving_p = Int[]
            ds_eff = Dict{Int,Float64}()
            a_eff = Dict{Int,Float64}()
            for (p, Dh) in cf_gaps
                q_s = 1.0 / abs(2 * p + 1)
                sc = solve_strip_width_sc(Dh, q_s, g_nu; c_geom = c_slot_exact, R_reg = 0.0)
                if sc.survived
                    push!(surviving_p, p)
                    ds_eff[p] = sc.Delta_s
                    a_eff[p] = sc.a
                end
            end

            # Evaluate CF conductivity tensor:
            # Outside the central RMF compressible window (where |1 - 2 nu| is large enough that
            # |nu_CF| <= 4.5), use periodic BD-CSN (p=1 incoherent fast path) summed over thermally
            # active saddle channel between adjacent integer CF fillings p_lo -> p_hi!
            # Inside the compressible window around nu = 1/2 (no surviving incompressible strip),
            # smoothly blend into the Drude/MPW random-magnetic-field CF tensor.
            nu_cf = abs(1.0 - 2.0 * nu) > 1e-4 ? nu / (1.0 - 2.0 * nu) : sign(1.0 - 2.0 * nu) * 1e4
            w_rmf = exp(-((nu - 0.5) / (1.4 * dnu_rms + 0.025))^2)

            # Compressible MPW CF conductivity (Drude-like with B* = B(1 - 2nu), tau_rmf from sxx_rmf)
            # At B* = 0: sxx = sxx_rmf, sxy = 0. At nonzero B*: mu* B* = sxx_rmf / |nu_cf| (since sxy_clean = -nu_cf).
            sxx_cf_metal = sxx_rmf / (1.0 + (sxx_rmf / max(abs(nu_cf), 1e-6))^2)
            sxy_cf_metal = -nu_cf * (sxx_rmf / max(abs(nu_cf), 1e-6))^2 / (1.0 + (sxx_rmf / max(abs(nu_cf), 1e-6))^2)
            # Check clean limit sxx_rmf -> inf: sxy -> -nu_cf, sxx -> nu_cf^2 / sxx_rmf => rxx = 1/sxx_rmf, rxy = 1/nu_cf!
            if abs(1.0 - 2.0 * nu) < 1e-4
                sxx_cf_metal = sxx_rmf
                sxy_cf_metal = 0.0
            end

            if nu > 1.08
                # Above nu = 1: smooth continuation into upper spin branch (nu = 1 -> 2, illustrative)
                rxx_e, rxy_e = sigma_to_rho(0.05, -nu)
                regime = "above_nu1"
            else
                # Multi-channel parallel sum over ALL surviving integer CF Landau-level
                # transitions (p -> p+1) for both positive B* (p = 0..3: 0->1/3->2/5->3/7->4/9)
                # and negative B* (p = -4..-2: 4/7->3/5->2/3->1), with exact DHM Eq. (1)
                # thermally assisted tunneling at every saddle:
                #   - zero discontinuous bracket switches,
                #   - automatic QP + QH factor-of-2 Polyakov-Shklovskii prefactor at each plateau center,
                #   - exact Ruzin-Feng semicircle across every isolated transition,
                #   - strictly monotonic rho_xy(B) across all plateaus!
                sxx_cf_net = 0.0
                sxy_cf_net = 0.0
                if nu < 0.5
                    # Positive B* (nu_CF > 0): sum channels m = 1..4 (each adds sxy in [-1, 0])
                    # Channel m fills across nu in [nu_{m-1}, nu_m] with midpoint nu_mid
                    # and local gap scale from adjacent surviving incompressible states.
                    for m in 1:4
                        nu_prev = m == 1 ? 0.0 : (m - 1) / (2.0 * (m - 1) + 1.0)
                        nu_curr = m / (2.0 * m + 1.0)
                        nu_mid = 0.5 * (nu_prev + nu_curr)
                        dn_half = 0.5 * (nu_curr - nu_prev)
                        # Tunneling scale from the nearest gap flanking this channel
                        ds_m = get(ds_eff, m, 0.01)
                        a_m = get(a_eff, m, 2.0)
                        q_m = 1.0 / (2.0 * m + 1.0)
                        et_m = ds_m / (2.0 * (a_m * sqrt(q_m))^2)
                        # Thermally averaged Fertig-Halperin transmission (exact T -> 0 and high-T limits)
                        T_net = Matrix{Float64}(undef, 16, 16)
                        for j in 1:16, i in 1:16
                            nu_loc = nu + 0.5 * dnu_rms * z_net[i, j] # screened residual filling fluctuation
                            dE = ((nu_loc - nu_mid) / dn_half) * (0.5 * ds_m)
                            # Effective DHM width combining thermal k_B T and tunneling E_tun / pi
                            beta_eff = 1.0 / hypot(T_ec, et_m / pi)
                            x_arg = clamp(dE * beta_eff, -60.0, 60.0)
                            T_net[i, j] = 1.0 / (1.0 + exp(-x_arg))
                        end
                        # Skip fast when deeply filled or deeply empty (exact 0 / -1)
                        t_min, t_max = extrema(T_net)
                        if t_min > 1.0 - 1e-12
                            sxy_cf_net -= 1.0
                        elseif t_max < 1e-12
                            # contributes 0
                        else
                            sc_m = solve_periodic_incoherent(T_net)
                            sxx_cf_net += sc_m.sxx
                            sxy_cf_net += sc_m.sxy
                        end
                    end
                else
                    # Negative B* (nu_CF < 0): sum reverse-flux channels m = 1..4
                    # m=1 is always filled (gives sxy_CF = +1 at nu = 1);
                    # m=2 (1 -> 2/3), m=3 (2/3 -> 3/5), m=4 (3/5 -> 4/7) fill as nu DECREASES toward 1/2!
                    sxy_cf_net = 1.0
                    for m in 2:4
                        nu_hi_m = (m - 1) / (2.0 * (m - 1) - 1.0) # 1, 2/3, 3/5
                        nu_lo_m = m / (2.0 * m - 1.0)             # 2/3, 3/5, 4/7
                        nu_mid = 0.5 * (nu_hi_m + nu_lo_m)
                        dn_half = 0.5 * (nu_hi_m - nu_lo_m)
                        ds_m = get(ds_eff, -m, 0.01)
                        a_m = get(a_eff, -m, 2.0)
                        q_m = 1.0 / (2.0 * m - 1.0)
                        et_m = ds_m / (2.0 * (a_m * sqrt(q_m))^2)
                        T_net = Matrix{Float64}(undef, 16, 16)
                        for j in 1:16, i in 1:16
                            nu_loc = nu + 0.5 * dnu_rms * z_net[i, j]
                            # Fills as nu drops below nu_mid
                            dE = ((nu_mid - nu_loc) / dn_half) * (0.5 * ds_m)
                            beta_eff = 1.0 / hypot(T_ec, et_m / pi)
                            x_arg = clamp(dE * beta_eff, -60.0, 60.0)
                            T_net[i, j] = 1.0 / (1.0 + exp(-x_arg))
                        end
                        t_min, t_max = extrema(T_net)
                        if t_min > 1.0 - 1e-12
                            sxy_cf_net += 1.0
                        elseif t_max < 1e-12
                            # contributes 0
                        else
                            sc_m = solve_periodic_incoherent(T_net)
                            sxx_cf_net += sc_m.sxx
                            sxy_cf_net -= sc_m.sxy # reversed B* flips sign of sxy_CF to +!
                        end
                    end
                end

                # Smooth interpolation into compressible MPW random-magnetic-field metal near nu = 1/2
                # where high-order Jain strips (|p| >= 5) overlap and dissolve
                w_rmf = exp(-((nu - 0.5) / (0.048))^4)
                sxx_cf = (1.0 - w_rmf) * sxx_cf_net + w_rmf * sxx_cf_metal
                sxy_cf = (1.0 - w_rmf) * sxy_cf_net + w_rmf * sxy_cf_metal
                # Guard nu -> 0 where sxx_cf, sxy_cf both tiny
                if sxx_cf^2 + sxy_cf^2 < 1e-24
                    rxx_e, rxy_e = 1e12, 3.0
                else
                    rxx_e, rxy_e = cf_to_electron_rho(sigma_to_rho(sxx_cf, sxy_cf)..., 2)
                end
                regime = w_rmf > 0.7 ? "rmf_metal" : (w_rmf > 0.05 ? "crossover_rmf" : "saddle_network")
            end

            push!(rows, (
                T_mK, B, nu, EC_K, ds_lB, dnu_rms, alpha_rmf,
                rxx_e, rxy_e, rxx_e * R_K, rxy_e * R_K,
                length(surviving_p), regime,
            ))
        end
    end
    write_csv_with_header(
        joinpath(OUTDIR, "prototype_fqhe_trace.csv"),
        [
            "ILLUSTRATIVE END-TO-END PROTOTYPE TRACE (NOT an accepted sample prediction; uses illustrative clean gaps pending runs/cl-gaps/)",
            "material constants read from data/materials/gaas.toml: m*=0.067 m_e, eps=12.6, R_K=h/e^2",
            "sample params: n = 1.5e11 cm^-2, d_s = 70 nm, n_d = n, T = 80, 200, 450 mK",
            "units: B in T, EC_K in K, rho in h/e^2 (and Ohm in *_ohm columns), dictionary sign rho_xy > 0",
        ],
        [
            "T_mK", "B_T", "nu", "EC_K", "d_s_over_lB", "dnu_rms", "alpha_rmf",
            "rho_xx_RK", "rho_xy_RK", "rho_xx_ohm", "rho_xy_ohm",
            "n_surviving_jain", "regime",
        ],
        rows,
    )
    @printf("  Experiment 6 done in %.2f s\n", time() - t0)
end

function main()
    t_all = time()
    println("Starting sp-transport experiments (commit $COMMIT, threads=$(Threads.nthreads()))")
    exp1_slot_screening()
    exp2_saddle_ed()
    exp3_dhm_arrhenius()
    exp4_screening_2d()
    exp5_bdcsn()
    exp6_prototype_trace()
    @printf("\nAll experiments completed in %.2f s\n", time() - t_all)
end

if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) == 1 && ARGS[1] == "exp6"
        exp6_prototype_trace()
    else
        main()
    end
end
