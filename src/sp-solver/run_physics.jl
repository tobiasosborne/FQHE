# Benchmark Suite Part B: Thermodynamic-limit ground-state energies (up to N=50),
# spin polarization transition at nu=2/5, charge gaps Delta_c (spin-polarized and spin-reversed),
# neutral magnetoroton gaps Delta_n, finite thickness (ZDS, Fang-Howard, infinite square well),
# and excited-state phase-relaxation ablation.
#
# Intended to be run via `bin/heavy` (e.g. 6 threads, 6 GB) for tight error bars,
# or with 2 threads for quick reproduction.

using Printf
using Statistics
using LinearAlgebra
using Random
using Dates
using TOML

include(joinpath(@__DIR__, "sp-solver.jl"))
using .SPSolver

const OUTDIR = joinpath(@__DIR__, "..", "..", "runs", "sp-solver")
mkpath(OUTDIR)

function git_hash()
    try
        return strip(read(`git rev-parse --short HEAD`, String))
    catch
        return "unknown"
    end
end

const COMMIT = git_hash()
const STAMP = Dates.format(now(), "yyyy-mm-ddTHH:MM:SS")

# Read GaAs material constants directly from data/materials/gaas.toml ("check, never feed")
const GAAS = TOML.parsefile(joinpath(@__DIR__, "..", "..", "data", "materials", "gaas.toml"))
const M_STAR = Float64(GAAS["constants"]["gaAs_band_edge_electron_mass"]["value"])
const EPS_R  = Float64(GAAS["constants"]["gaAs_static_dielectric_low_temperature"]["value"])
const G_STAR = Float64(GAAS["constants"]["gaAs_bulk_electron_g_factor"]["value"])

# SI CODATA constants for converting dimensionless alpha_Z = E_Z / E_C to magnetic field B [T]:
#   E_Z = |g*| mu_B B,  E_C = e^2 / (4 pi eps_0 eps_r l_B) = e^2 sqrt(e B / hbar) / (4 pi eps_0 eps_r)
#   => alpha_Z = C_Z * sqrt(B[T]),  kappa = E_C / (hbar omega_c) = C_K / sqrt(B[T]).
const E_CHG = 1.602176634e-19
const HBAR  = 1.054571817e-34
const EPS0  = 8.8541878128e-12
const M_E   = 9.1093837015e-31
const MU_B  = E_CHG * HBAR / (2.0 * M_E)
const EC_AT_1T = (E_CHG^2 / (4π * EPS0 * EPS_R)) * sqrt(E_CHG / HBAR)
const EZ_AT_1T = abs(G_STAR) * MU_B
const HWC_AT_1T = HBAR * E_CHG / (M_STAR * M_E)
const C_ZEEMAN = EZ_AT_1T / EC_AT_1T      # alpha_Z = C_ZEEMAN * sqrt(B[T])
const C_KAPPA  = EC_AT_1T / HWC_AT_1T     # kappa   = C_KAPPA  / sqrt(B[T])

function write_header(io, desc)
    println(io, "# $desc")
    println(io, "# code: src/sp-solver/run_physics.jl | commit: $COMMIT | date: $STAMP | threads: $(Threads.nthreads())")
    println(io, "# gaas.toml: m*=$(M_STAR) m_e, eps_r=$(EPS_R), g*=$(G_STAR) => kappa=$(round(C_KAPPA,digits=4))/sqrt(B[T]), alpha_Z=$(round(C_ZEEMAN,digits=6))*sqrt(B[T])")
    println(io, "# units: energies in E_C = e^2/(4 pi eps eps_0 l_B); lengths in l_B; LLL zero-point energy N/(2 kappa) subtracted.")
    println(io, "# bg: matched_subband = -N^2 Vbar(R)/2 (identical to -N^2/(2R) for PureCoulomb), R = sqrt(Q) l_B.")
end

# Fast all-electron MALA (Langevin-Metropolis, exact detailed balance for |Psi_G|^2, no branching)
# Orders of magnitude faster than single-electron Metropolis at N >= 20!
function run_mala_vmc(
    base::AbstractBaseState, dress::DressingParams, V::AbstractInteraction, kappa::Float64;
    s2::Float64=0.06, nwalkers::Int=64, nsteps::Int=1200, nburn::Int=250,
    bg_mode::Symbol=:matched_subband, seed::Int=42, collect_configs::Bool=false, collect_stride::Int=20
)
    N = num_electrons(base); R = sphere_radius(base)
    bg = bg_mode === :none ? 0.0 : sphere_background_energy(V, N, flux_quanta(base); mode=bg_mode)
    sig = sqrt(s2); inv_2s2 = 0.5 / s2
    mrng = MersenneTwister(seed)
    nt = Threads.maxthreadid()
    rngs = [MersenneTwister(rand(mrng, UInt)) for _ in 1:nt]
    wss = [EvalWorkspace(N) for _ in 1:nt]
    w_xi = Vector{Vector{Spinor}}(undef, nwalkers)
    w_r = Vector{Vector{Vec3}}(undef, nwalkers)
    w_dr = Vector{Vector{Vec3}}(undef, nwalkers)
    w_la = Vector{Float64}(undef, nwalkers)
    w_el = Vector{Float64}(undef, nwalkers)
    for w in 1:nwalkers
        xi, rh = init_walker(mrng, N)
        res = eval_state_local!(wss[1], base, dress, V, kappa, xi, rh; bg=bg)
        w_xi[w] = xi; w_r[w] = rh; w_dr[w] = copy(wss[1].drift)
        w_la[w] = res.logabs; w_el[w] = res.e_loc
    end
    pxi_t = [Vector{Spinor}(undef, N) for _ in 1:nt]
    pr_t = [Vector{Vec3}(undef, N) for _ in 1:nt]
    es = Vector{Float64}(undef, nsteps)
    acc_w = Vector{Float64}(undef, nwalkers)
    acc_sum = 0.0
    s_xi = collect_configs ? Vector{Vector{Spinor}}() : nothing
    s_r = collect_configs ? Vector{Vector{Vec3}}() : nothing
    for step in 1:(nburn + nsteps)
        do_rn = (step % 40 == 0)
        Threads.@threads :static for w in 1:nwalkers
            tid = Threads.threadid(); rng = rngs[tid]; ws = wss[tid]
            pxi = pxi_t[tid]; pr = pr_t[tid]
            xi = w_xi[w]; rh = w_r[w]; dr = w_dr[w]
            ok = true; lgf = 0.0
            @inbounds for i in 1:N
                ri = rh[i]; e1, e2 = tangent_frame(ri)
                vb = SPSolver.cap_drift(dr[i], s2)
                g1 = sig * randn(rng); g2 = sig * randn(rng)
                ti = s2 * vb + g1 * e1 + g2 * e2
                dl = norm(ti); ang = dl / R
                if ang >= 0.92π; ok = false; break; end
                if dl > 1e-15
                    dh = ti / dl
                    rn = cos(ang) * ri + sin(ang) * dh
                    xn = parallel_transport_dir(xi[i], dh, ang)
                    pr[i] = do_rn ? (rn / norm(rn)) : rn
                    pxi[i] = do_rn ? SPSolver.normalize_spinor(xn) : xn
                else
                    pr[i] = ri; pxi[i] = xi[i]
                end
                lgf -= (g1 * g1 + g2 * g2) * inv_2s2
            end
            acc = 0.0
            if ok
                res = eval_state_local!(ws, base, dress, V, kappa, pxi, pr; bg=bg)
                if isfinite(res.logabs) && isfinite(res.e_loc)
                    lgb = 0.0
                    @inbounds for i in 1:N
                        tb, _ = SPSolver.log_map_sphere(pr[i], rh[i], R)
                        vbp = SPSolver.cap_drift(ws.drift[i], s2)
                        df = tb - s2 * vbp
                        lgb -= dot(df, df) * inv_2s2
                    end
                    la_r = 2.0 * (res.logabs - w_la[w]) + (lgb - lgf)
                    if la_r >= 0.0 || log(rand(rng)) < la_r
                        copyto!(xi, pxi); copyto!(rh, pr); copyto!(dr, ws.drift)
                        w_la[w] = res.logabs; w_el[w] = res.e_loc
                        acc = 1.0
                    end
                end
            end
            acc_w[w] = acc
        end
        if step > nburn
            k = step - nburn
            es[k] = mean(w_el)
            acc_sum += mean(acc_w)
            if collect_configs && (k % collect_stride == 0)
                for w in 1:nwalkers
                    push!(s_xi, copy(w_xi[w])); push!(s_r, copy(w_r[w]))
                end
            end
        end
    end
    st = reblock_stats(es; nblocks=32)
    return (energy=st.mean, se=st.se, energy_per_particle=st.mean / N, se_per_particle=st.se / N,
            acc=acc_sum / nsteps, tau_int=st.tau_int, eloc_std=st.std * sqrt(nwalkers),
            configs_xi=s_xi, configs_r=s_r)
end

# Fast threaded MALA SR optimizer for J2 (works seamlessly even at N = 50!)
function optimize_j2_mala!(
    dress::DressingParams, base::AbstractBaseState, V::AbstractInteraction, kappa::Float64;
    niter::Int=10, nwalkers::Int=48, nsteps::Int=80, s2::Float64=0.06,
    lr::Float64=0.45, diag_shift::Float64=2e-2, max_step::Float64=0.15, seed::Int=101
)
    kappa == 0.0 && return
    N = num_electrons(base); R = sphere_radius(base); spins = spin_vector(base)
    nj2 = length(dress.c_j2_same)
    npar = dress.has_opp_spin ? 2 * nj2 : nj2
    bg = sphere_background_energy(V, N, flux_quanta(base); mode=:matched_subband)
    ws = EvalWorkspace(N)
    best_e = Inf; best_s = copy(dress.c_j2_same); best_o = copy(dress.c_j2_opp)
    for it in 1:niter
        mr = run_mala_vmc(base, dress, V, kappa; s2=s2, nwalkers=nwalkers, nsteps=nsteps,
                          nburn=(it == 1 ? 120 : 40), seed=seed + 17 * it,
                          collect_configs=true, collect_stride=2)
        ns = length(mr.configs_xi)
        O = Matrix{Float64}(undef, npar, ns)
        E = Vector{Float64}(undef, ns)
        for k in 1:ns
            E[k] = eval_state_local!(ws, base, dress, V, kappa, mr.configs_xi[k], mr.configs_r[k]; bg=bg).e_loc
            bs, bo = SPSolver.eval_j2_basis_sums(dress, spins, mr.configs_r[k], R)
            O[1:nj2, k] .= bs
            dress.has_opp_spin && (O[(nj2 + 1):(2 * nj2), k] .= bo)
        end
        em = mean(E)
        if em < best_e
            best_e = em; best_s .= dress.c_j2_same; best_o .= dress.c_j2_opp
        end
        dO = O .- mean(O; dims=2)
        dE = E .- em
        S = (dO * dO') / ns
        g = 2.0 * (dO * dE) / ns
        for a in 1:npar
            S[a, a] += diag_shift * max(S[a, a], 1e-4) + 1e-5
        end
        sv = -lr * (S \ g)
        eff_max = min(max_step, 0.08 * max(kappa, 0.05))
        mx = maximum(abs, sv)
        mx > eff_max && (sv .*= eff_max / mx)
        dress.c_j2_same .+= sv[1:nj2]
        dress.has_opp_spin && (dress.c_j2_opp .+= sv[(nj2 + 1):(2 * nj2)])
    end
    dress.c_j2_same .= best_s
    dress.c_j2_opp .= best_o
end

# Weighted linear regression y = a + b * x with Birge-inflated error bar if chi2/dof > 1
function wls_linear(x::Vector{Float64}, y::Vector{Float64}, se::Vector{Float64})
    n = length(x)
    w = 1.0 ./ (max.(se, 1e-12) .^ 2)
    S = sum(w); Sx = sum(w .* x); Sy = sum(w .* y)
    Sxx = sum(w .* x .* x); Sxy = sum(w .* x .* y)
    detm = S * Sxx - Sx^2
    a = (Sxx * Sy - Sx * Sxy) / detm
    b = (S * Sxy - Sx * Sy) / detm
    var_a = Sxx / detm
    var_b = S / detm
    dof = max(n - 2, 1)
    chi2 = sum(w .* (y .- (a .+ b .* x)) .^ 2)
    red_chi2 = chi2 / dof
    birge = n > 2 ? max(1.0, sqrt(red_chi2)) : 1.0
    return (a=a, se_a=sqrt(var_a) * birge, se_a_raw=sqrt(var_a),
            b=b, se_b=sqrt(var_b) * birge, chi2_dof=red_chi2, dof=n - 2)
end

# Unified fast AP-FPDMC wrapper using MALA for init/J2/phase + intrinsic S^2 FP-DMC
function fast_solve(
    st::AbstractBaseState, V::AbstractInteraction, kap::Float64;
    nwalkers::Int=160, nsteps::Int=1400, nburn::Int=350, dt_diff::Float64=0.04,
    opt_phase::Bool=true, seed::Int=42, opt_j2::Bool=true
)
    N = num_electrons(st)
    dress = default_dressing(st, V, kap)
    if kap == 0.0
        s2_m = N >= 30 ? 0.04 : 0.07
        r = run_mala_vmc(st, dress, V, 0.0; s2=s2_m, nwalkers=nwalkers, nsteps=nsteps, nburn=nburn, seed=seed)
        return (E=r.energy, se=r.se, e_pn=r.energy_per_particle, se_pn=r.se_per_particle,
                dE_phase_cv=0.0, acc=r.acc, clip=0.0, ess=1.0, eloc_std=r.eloc_std, dress=dress)
    end
    s2_opt = N >= 30 ? 0.04 : 0.06
    if opt_j2
        optimize_j2_mala!(dress, st, V, kap; niter=8, nwalkers=36, nsteps=60, s2=s2_opt, seed=seed + 11)
    end
    dE_cv = 0.0
    if opt_phase && N >= 3 && N <= 30
        mr = run_mala_vmc(st, dress, V, kap; s2=s2_opt, nwalkers=48, nsteps=160, nburn=80,
                          seed=seed + 23, collect_configs=true, collect_stride=4)
        ph = solve_hodge_phase!(dress, st, kap, mr.configs_xi, mr.configs_r; reg=2e-3, use_ibp=true)
        dE_cv = ph.dE_cv
    end
    # Note: vmc_equil=0? No, keep tiny vmc_equil=12 (single-e) for N<=16, or 4 for N>16 + generous nburn=350 all-e DMC!
    veq = N <= 16 ? 12 : 4
    r = run_fpdmc(st, dress, V, kap; dt_diff=dt_diff, nwalkers=nwalkers, nsteps=nsteps,
                  nburn=nburn, vmc_equil=veq, seed=seed + 37, mode=:all_electron)
    return (E=r.energy, se=r.se, e_pn=r.energy_per_particle, se_pn=r.se_per_particle,
            dE_phase_cv=dE_cv, acc=r.acc, clip=r.clip_frac, ess=r.mean_ess_frac,
            eloc_std=r.eloc_std, dress=dress)
end

# ---------------------------------------------------------------------------
# 1. Thermodynamic ground-state energies: nu = 1/3, 2/5 (FP & SS), 3/7, 4/9
# ---------------------------------------------------------------------------
println("\n=== [Part B 1/3] Thermodynamic ground-state energies (up to N=50) ===")
thermo_rows = NamedTuple[]

open(joinpath(OUTDIR, "thermo_energies.csv"), "w") do io
    write_header(io, "AP-FPDMC ground-state energies across Jain fillings, kappa, spin, and finite thickness")
    println(io, "nu,spin_sector,shift_S,interaction,kappa,N,twoQ,rescale_fac,E_per_N_raw,se_raw,E_per_N_rescaled,se_rescaled,dE_phase_cv_per_N,acc,clip_frac,ess_frac,wall_s")

    V0 = PureCoulomb()
    Vz = ZhangDasSarma(1.5)
    Vfh = FangHoward(1.0)
    Visw = InfiniteSquareWell(3.0)

    # nu = 1/3 (S = 3), up to N = 50!
    specs_13 = [
        (V0,   [0.0, 0.6, 1.0, 1.5, 2.0, 4.0], [6, 10, 16, 24, 36, 50]),
        (Vz,   [0.0, 1.0, 1.5],                [6, 10, 16, 24, 36]),
        (Vfh,  [0.0, 1.0, 1.5],                [6, 10, 16, 24, 36]),
        (Visw, [0.0, 1.0, 1.5],                [6, 10, 16, 24, 36]),
    ]
    for (V, kappas, Ns) in specs_13, kap in kappas, N in Ns
        st = LaughlinState(N, 3)
        Q2 = flux_quanta(st); sc = density_rescale_factor(1 / 3, N, Q2)
        nw = N >= 36 ? 80 : 96
        ns = N >= 50 ? 450 : (N >= 36 ? 500 : 600)
        dt = N >= 36 ? 0.03 : 0.04
        t = @elapsed res = fast_solve(st, V, kap; nwalkers=nw, nsteps=ns, nburn=220, dt_diff=dt,
                                      opt_phase=(N <= 24), seed=1000 + 13 * N + round(Int, 100 * kap))
        @printf("  1/3  FP %-16s kap=%3.1f N=%2d | E/N=%.5f+-%.5f  resc=%.5f  dPhi/N=%.1e  (%.1fs)\n",
                thickness_label(V), kap, N, res.e_pn, res.se_pn, sc * res.e_pn, res.dE_phase_cv / N, t)
        flush(stdout)
        @printf(io, "1/3,FP,3,%s,%.3f,%d,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.3e,%.4f,%.3e,%.4f,%.2f\n",
                thickness_label(V), kap, N, Q2, sc, res.e_pn, res.se_pn, sc * res.e_pn, sc * res.se_pn,
                res.dE_phase_cv / N, res.acc, res.clip, res.ess, t)
        flush(io)
        push!(thermo_rows, (nu="1/3", sp="FP", int=thickness_label(V), kap=kap, N=N,
                            e_resc=sc * res.e_pn, se_resc=sc * res.se_pn, e_raw=res.e_pn, se_raw=res.se_pn))
    end

    # nu = 2/5: BOTH fully polarized (2,0) [S=4] and spin-singlet (1,1) = Halperin(3,3,2) [S=3]!
    specs_25 = [
        (V0,   [0.0, 0.6, 1.0, 1.5, 2.0], [6, 10, 14, 20, 26]),
        (Visw, [0.0, 1.0, 1.5],           [6, 10, 14, 20, 26]),
    ]
    for (V, kappas, Ns) in specs_25, kap in kappas, N in Ns
        for (sp, S, st) in [("FP", 4, jain_ground_state(2, 0, N)),
                            ("SS", 3, HalperinState(N ÷ 2, N ÷ 2, 3, 3, 2))]
            Q2 = flux_quanta(st); sc = density_rescale_factor(2 / 5, N, Q2)
            nw = N >= 26 ? 64 : 96
            ns = N >= 26 ? 400 : 550
            dt = N >= 20 ? 0.03 : 0.04
            t = @elapsed res = fast_solve(st, V, kap; nwalkers=nw, nsteps=ns, nburn=200, dt_diff=dt,
                                          opt_phase=(N <= 14), seed=2000 + (sp == "SS" ? 500 : 0) + 17 * N + round(Int, 100 * kap))
            @printf("  2/5  %s %-16s kap=%3.1f N=%2d | E/N=%.5f+-%.5f  resc=%.5f  (%.1fs)\n",
                    sp, thickness_label(V), kap, N, res.e_pn, res.se_pn, sc * res.e_pn, t)
            flush(stdout)
            @printf(io, "2/5,%s,%d,%s,%.3f,%d,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.3e,%.4f,%.3e,%.4f,%.2f\n",
                    sp, S, thickness_label(V), kap, N, Q2, sc, res.e_pn, res.se_pn, sc * res.e_pn, sc * res.se_pn,
                    res.dE_phase_cv / N, res.acc, res.clip, res.ess, t)
            flush(io)
            push!(thermo_rows, (nu="2/5", sp=sp, int=thickness_label(V), kap=kap, N=N,
                                e_resc=sc * res.e_pn, se_resc=sc * res.se_pn, e_raw=res.e_pn, se_raw=res.se_pn))
        end
    end

    # nu = 3/7 polarized (3,0) [S=5], up to N = 24 (far beyond ED!)
    for (V, kappas) in [(V0, [0.0, 1.0, 1.5]), (Visw, [0.0, 1.0, 1.5])], kap in kappas, N in [9, 12, 18, 24]
        st = jain_ground_state(3, 0, N)
        Q2 = flux_quanta(st); sc = density_rescale_factor(3 / 7, N, Q2)
        nw = N >= 24 ? 64 : 80
        ns = N >= 24 ? 360 : 480
        t = @elapsed res = fast_solve(st, V, kap; nwalkers=nw, nsteps=ns, nburn=200, dt_diff=0.03,
                                      opt_phase=false, seed=3000 + 19 * N + round(Int, 100 * kap))
        @printf("  3/7  FP %-16s kap=%3.1f N=%2d | E/N=%.5f+-%.5f  resc=%.5f  (%.1fs)\n",
                thickness_label(V), kap, N, res.e_pn, res.se_pn, sc * res.e_pn, t)
        flush(stdout)
        @printf(io, "3/7,FP,5,%s,%.3f,%d,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.3e,%.4f,%.3e,%.4f,%.2f\n",
                thickness_label(V), kap, N, Q2, sc, res.e_pn, res.se_pn, sc * res.e_pn, sc * res.se_pn,
                res.dE_phase_cv / N, res.acc, res.clip, res.ess, t)
        flush(io)
        push!(thermo_rows, (nu="3/7", sp="FP", int=thickness_label(V), kap=kap, N=N,
                            e_resc=sc * res.e_pn, se_resc=sc * res.se_pn, e_raw=res.e_pn, se_raw=res.se_pn))
    end

    # nu = 4/9 polarized (4,0) [S=6], N = 16, 20 demonstration
    for kap in [0.0, 1.0], N in [16, 20]
        st = jain_ground_state(4, 0, N)
        Q2 = flux_quanta(st); sc = density_rescale_factor(4 / 9, N, Q2)
        t = @elapsed res = fast_solve(st, V0, kap; nwalkers=64, nsteps=600, nburn=250, dt_diff=0.03,
                                      opt_phase=false, seed=4000 + 23 * N + round(Int, 100 * kap))
        @printf("  4/9  FP %-16s kap=%3.1f N=%2d | E/N=%.5f+-%.5f  resc=%.5f  (%.1fs)\n",
                thickness_label(V0), kap, N, res.e_pn, res.se_pn, sc * res.e_pn, t)
        @printf(io, "4/9,FP,6,%s,%.3f,%d,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.3e,%.4f,%.3e,%.4f,%.2f\n",
                thickness_label(V0), kap, N, Q2, sc, res.e_pn, res.se_pn, sc * res.e_pn, sc * res.se_pn,
                res.dE_phase_cv / N, res.acc, res.clip, res.ess, t)
        push!(thermo_rows, (nu="4/9", sp="FP", int=thickness_label(V0), kap=kap, N=N,
                            e_resc=sc * res.e_pn, se_resc=sc * res.se_pn, e_raw=res.e_pn, se_raw=res.se_pn))
    end
end

# Write thermodynamic extrapolation summary + nu = 2/5 spin-transition critical Zeeman energy!
groups = unique((r.nu, r.sp, r.int, r.kap) for r in thermo_rows)
extrap_map = Dict{Tuple{String,String,String,Float64}, Tuple{Float64,Float64}}()
open(joinpath(OUTDIR, "thermo_energies_summary.csv"), "w") do io
    write_header(io, "Thermodynamic limit (N -> inf) linear 1/N WLS extrapolations of density-rescaled E_0/N (Birge-inflated SE)")
    println(io, "nu,spin_sector,interaction,kappa,N_list,E_inf_per_N,se_inf,slope_1_over_N,chi2_dof")
    for g in groups
        sub = sort([r for r in thermo_rows if (r.nu, r.sp, r.int, r.kap) == g]; by=r -> r.N)
        length(sub) >= 2 || continue
        xs = [1.0 / r.N for r in sub]
        ys = [r.e_resc for r in sub]
        ses = [r.se_resc for r in sub]
        fit = wls_linear(xs, ys, ses)
        extrap_map[g] = (fit.a, fit.se_a)
        nstr = join([string(r.N) for r in sub], ";")
        @printf(io, "%s,%s,%s,%.3f,%s,%.6f,%.6f,%.5f,%.3f\n",
                g[1], g[2], g[3], g[4], nstr, fit.a, fit.se_a, fit.b, fit.chi2_dof)
    end
end

# Critical Zeeman energy at nu = 2/5: alpha_Z^crit = 2 * (E_FP/N - E_SS/N) [Zhang, Wojs & Jain 2016, Eq. (3)]
open(joinpath(OUTDIR, "spin_transition_25.csv"), "w") do io
    write_header(io, "nu=2/5 spin-singlet (SS, S=3) to fully-polarized (FP, S=4) critical Zeeman energy alpha_Z^crit = 2*(E_FP - E_SS)/N (Zhang-Wojs-Jain 2016 Eq. 3)")
    println(io, "interaction,kappa,E_FP_inf,se_FP,E_SS_inf,se_SS,alpha_Z_crit,se_alpha_Z,B_crit_T_bulk_g")
    for (int_l, kap) in sort(unique((r.int, r.kap) for r in thermo_rows if r.nu == "2/5"))
        ef, sf = extrap_map[("2/5", "FP", int_l, kap)]
        es, ss = extrap_map[("2/5", "SS", int_l, kap)]
        az = 2.0 * (ef - es)
        saz = 2.0 * sqrt(sf^2 + ss^2)
        bc = az > 0 ? (az / C_ZEEMAN)^2 : 0.0
        @printf("  [2/5 spin] %-16s kap=%3.1f | alpha_Z^crit = %.5f +- %.5f  (B_c ~ %.2f T for g*=%.2f)\n",
                int_l, kap, az, saz, bc, G_STAR)
        @printf(io, "%s,%.3f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.3f\n",
                int_l, kap, ef, sf, es, ss, az, saz, bc)
    end
end

# ---------------------------------------------------------------------------
# 2. Charge gaps (SP & SR) and neutral magnetoroton gaps at nu = 1/3 and 2/5
# ---------------------------------------------------------------------------
println("\n=== [Part B 2/3] Charge gaps (Delta_c) & neutral magnetoroton gaps (Delta_n) ===")
gap_rows = NamedTuple[]

open(joinpath(OUTDIR, "gaps_13_25.csv"), "w") do io
    write_header(io, "Charge gaps Delta_c (antipodal CF exciton L=Lmax with -e*^2 V(2R) subtracted, plus isolated defect triplet check) and neutral magnetoroton gaps Delta_n")
    println(io, "nu,gap_type,estimator,interaction,kappa,N,twoQ,L_exc,E_gs,se_gs,E_exc_or_sum,se_exc,gap_raw,v_pair_corr,gap_corr,se_corr,gap_rescaled,se_rescaled,dE_phase_gs,dE_phase_exc")

    V0 = PureCoulomb(); Vz = ZhangDasSarma(1.5); Visw = InfiniteSquareWell(3.0)

    # (a) nu = 1/3 spin-polarized charge gap via antipodal exciton L = N (Melik-Alaverdian 1997 Eq. 3, Gattu 2025 Fig. 6)
    gap_specs_13 = [
        (V0,   [0.0, 0.6, 1.0, 1.5, 2.0, 4.0], [6, 8, 12, 16, 20]),
        (Vz,   [0.0, 1.0, 1.5, 2.0],           [6, 10, 16, 20]),
        (Visw, [0.0, 1.0, 1.5],                [6, 10, 16, 20]),
    ]
    for (V, kappas, Ns) in gap_specs_13, kap in kappas, N in Ns
        st_g = LaughlinState(N, 3)
        st_e = jain_exciton_state(1, N, N)
        Q2 = flux_quanta(st_g); sc = density_rescale_factor(1 / 3, N, Q2)
        nw = 160; ns = N >= 16 ? 1100 : 1300
        rg = fast_solve(st_g, V, kap; nwalkers=nw, nsteps=ns, nburn=240, dt_diff=0.035,
                        opt_phase=(N <= 16), seed=5000 + 31 * N + round(Int, 100 * kap))
        re = fast_solve(st_e, V, kap; nwalkers=nw, nsteps=ns, nburn=240, dt_diff=0.035,
                        opt_phase=(N <= 16), seed=6000 + 31 * N + round(Int, 100 * kap))
        gp = sphere_exciton_charge_gap(rg.E, rg.se, re.E, re.se, Q2, 3; V=V, rescale=1.0)
        @printf("  1/3 Dc_SP %-15s kap=%3.1f N=%2d | gap=%.5f+-%.5f  resc=%.5f  (dPhi_g=%.1e, dPhi_e=%.1e)\n",
                thickness_label(V), kap, N, gp.gap, gp.se, sc * gp.gap, rg.dE_phase_cv, re.dE_phase_cv)
        flush(stdout)
        @printf(io, "1/3,charge_SP,exciton_Lmax,%s,%.3f,%d,%d,%d,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.3e,%.3e\n",
                thickness_label(V), kap, N, Q2, N, rg.E, rg.se, re.E, re.se,
                gp.raw_diff, gp.v_pair, gp.gap, gp.se, sc * gp.gap, sc * gp.se,
                rg.dE_phase_cv, re.dE_phase_cv)
        flush(io)
        push!(gap_rows, (nu="1/3", gtype="charge_SP", est="exciton_Lmax", int=thickness_label(V),
                         kap=kap, N=N, g=gp.gap, se=gp.se, gr=sc * gp.gap, ser=sc * gp.se))
    end

    # (b) nu = 1/3 spin-polarized charge gap cross-check via isolated defect sectors (N, F0 +/- 1)
    for kap in [0.0, 1.0, 1.5], N in [6, 8, 12, 16]
        st_g = LaughlinState(N, 3)
        st_h = LaughlinState(N, 3; defect=:qh)
        st_p = jain_defect_state(1, N, :qp)
        Q2 = flux_quanta(st_g); R0 = sqrt(0.5 * Q2)
        nw = 144; ns = 1100
        rg = fast_solve(st_g, V0, kap; nwalkers=nw, nsteps=ns, nburn=240, dt_diff=0.035, opt_phase=true, seed=7100 + N + round(Int, 10 * kap))
        rh = fast_solve(st_h, V0, kap; nwalkers=nw, nsteps=ns, nburn=240, dt_diff=0.035, opt_phase=true, seed=7200 + N + round(Int, 10 * kap))
        rp = fast_solve(st_p, V0, kap; nwalkers=nw, nsteps=ns, nburn=240, dt_diff=0.035, opt_phase=true, seed=7300 + N + round(Int, 10 * kap))
        # Exact density-rescaled triplet + self-energy correction +(e*)^2/(2 R_h) + (e*)^2/(2 R_p)
        # Note (Fano 1986 / Morf 2002 Eq. 6): subtract background image -(1/3)^2 / (2 R) per defect.
        fg = density_rescale_factor(1 / 3, N, Q2)
        fh = density_rescale_factor(1 / 3, N, Q2 + 1)
        fp = density_rescale_factor(1 / 3, N, Q2 - 1)
        raw = rh.E + rp.E - 2.0 * rg.E
        se_raw = sqrt(rh.se^2 + rp.se^2 + 4.0 * rg.se^2)
        v_img = -(1.0 / 9.0) * (0.5 / sqrt(0.5 * (Q2 + 1)) + 0.5 / sqrt(0.5 * (Q2 - 1)))
        # Fano proper gap uses fixed density: raw - v_img (and scaled: fh*Eh + fp*Ep - 2*fg*Eg)
        gc = raw - v_img
        g_sc = fh * rh.E + fp * rp.E - 2.0 * fg * rg.E - v_img * fg
        se_sc = sqrt((fh * rh.se)^2 + (fp * rp.se)^2 + (2.0 * fg * rg.se)^2)
        @printf("  1/3 Dc_SP(iso) pure_w0      kap=%3.1f N=%2d | raw=%.5f  +img=%.5f  resc+img=%.5f +- %.5f\n",
                kap, N, raw, gc, g_sc, se_sc)
        @printf(io, "1/3,charge_SP,isolated_defects,%s,%.3f,%d,%d,-1,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.3e,%.3e\n",
                thickness_label(V0), kap, N, Q2, rg.E, rg.se, rh.E + rp.E, sqrt(rh.se^2 + rp.se^2),
                raw, v_img, gc, se_raw, g_sc, se_sc, rg.dE_phase_cv, rh.dE_phase_cv + rp.dE_phase_cv)
        push!(gap_rows, (nu="1/3", gtype="charge_SP", est="isolated_defects", int=thickness_label(V0),
                         kap=kap, N=N, g=gc, se=se_raw, gr=g_sc, ser=se_sc))
    end

    # (c) nu = 1/3 spin-reversed charge gap (excluding Zeeman E_Z! Melik-Alaverdian 1997 Eq. 4)
    for (V, kappas) in [(V0, [0.0, 1.0, 1.5, 2.0]), (Vz, [0.0, 1.0, 1.5, 2.0])], kap in kappas, N in [6, 10, 16, 20]
        st_g = LaughlinState(N, 3)
        st_sr = LaughlinState(N, 3; defect=:sr_exciton)
        Q2 = flux_quanta(st_g); sc = density_rescale_factor(1 / 3, N, Q2)
        nw = 144; ns = 1000
        rg = fast_solve(st_g, V, kap; nwalkers=nw, nsteps=ns, nburn=240, dt_diff=0.035, opt_phase=(N <= 16), seed=8100 + N + round(Int, 100 * kap))
        rs = fast_solve(st_sr, V, kap; nwalkers=nw, nsteps=ns, nburn=240, dt_diff=0.035, opt_phase=(N <= 16), seed=8200 + N + round(Int, 100 * kap))
        gp = sphere_exciton_charge_gap(rg.E, rg.se, rs.E, rs.se, Q2, 3; V=V, rescale=1.0)
        @printf("  1/3 Dc_SR %-15s kap=%3.1f N=%2d | gap=%.5f+-%.5f  resc=%.5f\n",
                thickness_label(V), kap, N, gp.gap, gp.se, sc * gp.gap)
        @printf(io, "1/3,charge_SR,exciton_sr,%s,%.3f,%d,%d,%d,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.3e,%.3e\n",
                thickness_label(V), kap, N, Q2, N - 1, rg.E, rg.se, rs.E, rs.se,
                gp.raw_diff, gp.v_pair, gp.gap, gp.se, sc * gp.gap, sc * gp.se,
                rg.dE_phase_cv, rs.dE_phase_cv)
        push!(gap_rows, (nu="1/3", gtype="charge_SR", est="exciton_sr", int=thickness_label(V),
                         kap=kap, N=N, g=gp.gap, se=gp.se, gr=sc * gp.gap, ser=sc * gp.se))
    end

    # (d) nu = 1/3 neutral magnetoroton gap Delta_n (Fano Table IV: N=6->L=4, N=8->L=5, N=10->L=5, N=12->L=6)
    for (V, kappas) in [(V0, [0.0, 1.0, 1.5]), (Visw, [0.0, 1.0, 1.5])], kap in kappas, (N, Lr) in [(6, 4), (8, 5), (10, 5), (12, 6)]
        st_g = LaughlinState(N, 3)
        st_r = jain_exciton_state(1, N, Lr)
        Q2 = flux_quanta(st_g); sc = density_rescale_factor(1 / 3, N, Q2)
        nw = 128; ns = 800
        rg = fast_solve(st_g, V, kap; nwalkers=nw, nsteps=ns, nburn=220, dt_diff=0.035, opt_phase=true, seed=8500 + N + round(Int, 100 * kap))
        rr = fast_solve(st_r, V, kap; nwalkers=nw, nsteps=ns, nburn=220, dt_diff=0.035, opt_phase=false, seed=8600 + N + round(Int, 100 * kap))
        dn = rr.E - rg.E; sed = sqrt(rr.se^2 + rg.se^2)
        @printf("  1/3 Dn_rot %-14s kap=%3.1f N=%2d L=%d | Dn=%.5f+-%.5f  resc=%.5f\n",
                thickness_label(V), kap, N, Lr, dn, sed, sc * dn)
        @printf(io, "1/3,neutral_roton,exciton_Lrot,%s,%.3f,%d,%d,%d,%.7f,%.7f,%.7f,%.7f,%.7f,0.0,%.7f,%.7f,%.7f,%.7f,%.3e,0.0\n",
                thickness_label(V), kap, N, Q2, Lr, rg.E, rg.se, rr.E, rr.se,
                dn, dn, sed, sc * dn, sc * sed, rg.dE_phase_cv)
        push!(gap_rows, (nu="1/3", gtype="neutral_roton", est="exciton_Lrot", int=thickness_label(V),
                         kap=kap, N=N, g=dn, se=sed, gr=sc * dn, ser=sc * sed))
    end

    # (e) nu = 2/5 spin-polarized charge gap via antipodal CF exciton L = Lmax = N/2 + 1 (D = 5, e* = e/5)
    for (V, kappas) in [(V0, [0.0, 1.0, 1.5]), (Visw, [0.0, 1.0, 1.5])], kap in kappas, N in [6, 10, 14, 18]
        Lmax = N ÷ 2 + 1
        st_g = jain_ground_state(2, 0, N)
        st_e = jain_exciton_state(2, N, Lmax)
        Q2 = flux_quanta(st_g); sc = density_rescale_factor(2 / 5, N, Q2)
        nw = 128; ns = 900
        rg = fast_solve(st_g, V, kap; nwalkers=nw, nsteps=ns, nburn=220, dt_diff=0.035, opt_phase=(N <= 10), seed=9100 + N + round(Int, 100 * kap))
        re = fast_solve(st_e, V, kap; nwalkers=nw, nsteps=ns, nburn=220, dt_diff=0.035, opt_phase=(N <= 10), seed=9200 + N + round(Int, 100 * kap))
        gp = sphere_exciton_charge_gap(rg.E, rg.se, re.E, re.se, Q2, 5; V=V, rescale=1.0)
        @printf("  2/5 Dc_SP %-15s kap=%3.1f N=%2d L=%d | gap=%.5f+-%.5f  resc=%.5f\n",
                thickness_label(V), kap, N, Lmax, gp.gap, gp.se, sc * gp.gap)
        @printf(io, "2/5,charge_SP,exciton_Lmax,%s,%.3f,%d,%d,%d,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.3e,%.3e\n",
                thickness_label(V), kap, N, Q2, Lmax, rg.E, rg.se, re.E, re.se,
                gp.raw_diff, gp.v_pair, gp.gap, gp.se, sc * gp.gap, sc * gp.se,
                rg.dE_phase_cv, re.dE_phase_cv)
        push!(gap_rows, (nu="2/5", gtype="charge_SP", est="exciton_Lmax", int=thickness_label(V),
                         kap=kap, N=N, g=gp.gap, se=gp.se, gr=sc * gp.gap, ser=sc * gp.se))
    end
end

# Thermodynamic gap extrapolations + nu=1/3 SP vs SR crossover field B_c!
ggroups = unique((r.nu, r.gtype, r.est, r.int, r.kap) for r in gap_rows)
gmap = Dict{Tuple{String,String,String,String,Float64}, Tuple{Float64,Float64}}()
open(joinpath(OUTDIR, "gaps_summary.csv"), "w") do io
    write_header(io, "Thermodynamic limit (N -> inf) linear 1/N WLS extrapolations of charge and neutral gaps (unrescaled and density-rescaled)")
    println(io, "nu,gap_type,estimator,interaction,kappa,N_list,gap_inf,se_inf,chi2_dof,gap_resc_inf,se_resc_inf,chi2_resc_dof")
    for g in ggroups
        sub = sort([r for r in gap_rows if (r.nu, r.gtype, r.est, r.int, r.kap) == g]; by=r -> r.N)
        length(sub) >= 2 || continue
        xs = [1.0 / r.N for r in sub]
        f1 = wls_linear(xs, [r.g for r in sub], [r.se for r in sub])
        f2 = wls_linear(xs, [r.gr for r in sub], [r.ser for r in sub])
        gmap[g] = (f1.a, f1.se_a)
        nstr = join([string(r.N) for r in sub], ";")
        @printf(io, "%s,%s,%s,%s,%.3f,%s,%.5f,%.5f,%.3f,%.5f,%.5f,%.3f\n",
                g[1], g[2], g[3], g[4], g[5], nstr, f1.a, f1.se_a, f1.chi2_dof, f2.a, f2.se_a, f2.chi2_dof)
    end
end

# ---------------------------------------------------------------------------
# 3. Excited-state phase relaxation ablation (nu=1/3, N=6, kappa=1,2,4,8)
# ---------------------------------------------------------------------------
println("\n=== [Part B 3/3] Excited-state phase relaxation ablation (nu=1/3, N=6, L=6 exciton vs L=0 GS) ===")
open(joinpath(OUTDIR, "excited_phase_ablation.csv"), "w") do io
    write_header(io, "Static LLL phase vs Hodge chiral phase vs Backflow+Hodge on nu=1/3 N=6 ground state (L=0) and antipodal exciton (L=6)")
    println(io, "kappa,E_gs_static,se_gs_st,E_gs_AP,se_gs_AP,dPhi_gs_cv,E_ex_static,se_ex_st,E_ex_AP,se_ex_AP,dPhi_ex_cv,gap_static,se_gap_st,gap_AP,se_gap_AP,gattu2025_eq35_inf")
    V0 = PureCoulomb()
    N = 6; Q2 = 15
    st_g = LaughlinState(N, 3)
    st_e = jain_exciton_state(1, N, N)
    for kap in [1.0, 2.0, 4.0, 8.0]
        dg = default_dressing(st_g, V0, kap); de = default_dressing(st_e, V0, kap)
        optimize_j2_mala!(dg, st_g, V0, kap; niter=10, nwalkers=48, nsteps=80, seed=9500 + round(Int, 10 * kap))
        optimize_j2_mala!(de, st_e, V0, kap; niter=10, nwalkers=48, nsteps=80, seed=9600 + round(Int, 10 * kap))
        mg = run_mala_vmc(st_g, dg, V0, kap; nwalkers=64, nsteps=300, nburn=100, seed=9701, collect_configs=true, collect_stride=3)
        me = run_mala_vmc(st_e, de, V0, kap; nwalkers=64, nsteps=300, nburn=100, seed=9702, collect_configs=true, collect_stride=3)
        rg_st = run_fpdmc(st_g, dg, V0, kap; dt_diff=0.03, nwalkers=160, nsteps=1200, nburn=260, vmc_equil=12, seed=9801)
        re_st = run_fpdmc(st_e, de, V0, kap; dt_diff=0.03, nwalkers=160, nsteps=1200, nburn=260, vmc_equil=12, seed=9802)
        dg_ap = copy(dg); de_ap = copy(de)
        pg = solve_hodge_phase!(dg_ap, st_g, kap, mg.configs_xi, mg.configs_r; reg=1e-3, use_ibp=true)
        pe = solve_hodge_phase!(de_ap, st_e, kap, me.configs_xi, me.configs_r; reg=1e-3, use_ibp=true)
        rg_ap = has_chiral_phase(dg_ap) ? run_fpdmc(st_g, dg_ap, V0, kap; dt_diff=0.03, nwalkers=160, nsteps=1200, nburn=260, vmc_equil=12, seed=9801) : rg_st
        re_ap = has_chiral_phase(de_ap) ? run_fpdmc(st_e, de_ap, V0, kap; dt_diff=0.03, nwalkers=160, nsteps=1200, nburn=260, vmc_equil=12, seed=9802) : re_st
        g_st = sphere_exciton_charge_gap(rg_st.energy, rg_st.se, re_st.energy, re_st.se, Q2, 3; V=V0)
        g_ap = sphere_exciton_charge_gap(rg_ap.energy, rg_ap.se, re_ap.energy, re_ap.se, Q2, 3; V=V0)
        gattu = 0.0364 + 0.0665 * exp(-0.144 * kap)
        @printf("  kap=%3.1f | dPhi_gs=%.5f  dPhi_ex=%.5f | gap_st=%.5f+-%.5f  gap_AP=%.5f+-%.5f  (Gattu inf=%.5f)\n",
                kap, pg.dE_cv, pe.dE_cv, g_st.gap, g_st.se, g_ap.gap, g_ap.se, gattu)
        @printf(io, "%.2f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                kap, rg_st.energy, rg_st.se, rg_ap.energy, rg_ap.se, pg.dE_cv,
                re_st.energy, re_st.se, re_ap.energy, re_ap.se, pe.dE_cv,
                g_st.gap, g_st.se, g_ap.gap, g_ap.se, gattu)
    end
end

println("\nDone! Part B outputs written to $OUTDIR.")
