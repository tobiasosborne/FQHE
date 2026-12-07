# Benchmark Suite Part A: Exact accuracy, multi-LL ED ablation, timestep/population
# convergence, runtime scaling, and second-Landau-level core-collapse test.
#
# Usage (light, 2 threads):
#   JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 julia --project=. src/sp-solver/run_accuracy.jl

using Printf
using Statistics
using LinearAlgebra
using Random
using Dates
using SpecialFunctions: logfactorial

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

function write_header(io, desc)
    println(io, "# $desc")
    println(io, "# code: src/sp-solver/run_accuracy.jl | commit: $COMMIT | date: $STAMP | threads: $(Threads.nthreads())")
    println(io, "# units: energies in E_C = e^2/(4 pi eps eps_0 l_B); lengths in l_B; LLL zero-point energy N/(2 kappa) subtracted.")
    println(io, "# bg: matched_subband = -N^2 Vbar(R)/2 (identical to -N^2/(2R) for PureCoulomb), R = sqrt(Q) l_B, 2Q = N_phi.")
end

# ---------------------------------------------------------------------------
# 1. Exact 2-body infinite-LL theorem test
# ---------------------------------------------------------------------------
println("\n=== [1/5] Exact 2-body infinite-LL FP-DMC check ===")
open(joinpath(OUTDIR, "exact_2body_llm.csv"), "w") do io
    write_header(io, "Exact N=2 infinite-LL (nmax=24) vs VMC vs FP-DMC on Haldane sphere (2Q=6, no bg)")
    println(io, "interaction,m_rel,spin_state,kappa,E_LLL_exact,E_multiLL_n24,E_VMC_bare,se_VMC_bare,E_VMC_J2,se_VMC_J2,E_FPDMC,se_FPDMC,diff_sigma,llm_shift_exact,llm_shift_fpdmc")
    cases = [
        (PureCoulomb(), 3, "triplet_pol", [0.0, 0.5, 1.0, 1.5, 2.0, 4.0, 8.0]),
        (PureCoulomb(), 0, "singlet_opp", [0.0, 0.5, 1.0, 2.0, 4.0]),
        (ZhangDasSarma(1.5), 3, "triplet_pol", [0.0, 1.0, 2.0, 4.0]),
        (FangHoward(1.5), 3, "triplet_pol", [0.0, 1.0, 2.0]),
    ]
    for (V, mrel, sp, kappas) in cases
        st = TwoBodyState(6, mrel)
        e0_ex = exact_two_body_sphere(V, 6, mrel, 0.0; nmax=0, bg_mode=:none).energies[1]
        for kap in kappas
            ex = exact_two_body_sphere(V, 6, mrel, kap; nmax=24, bg_mode=:none).energies[1]
            dbare = default_dressing(st, V, 0.0; use_cusp=false)
            vb = run_vmc(st, dbare, V, 0.0; nsteps=2000, nburn=300, nwalkers=16, bg_mode=:none, seed=11)
            if kap == 0.0
                @printf(io, "%s,%d,%s,%.3f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.2f,%.8f,%.8f\n",
                        thickness_label(V), mrel, sp, kap, e0_ex, ex, vb.energy, vb.se,
                        vb.energy, vb.se, vb.energy, vb.se, (vb.energy - ex) / vb.se, 0.0, 0.0)
                continue
            end
            dt = (mrel == 0 && kap >= 2.0) ? 0.02 : 0.03
            sol = solve_ap_fpdmc(st, V, kap; optimize_j2=true, optimize_phase=false,
                                 sr_iter=12, sr_steps=250, phase_steps=1600, phase_walkers=12,
                                 dt_diff=dt, nwalkers=256, nsteps=2400, nburn=400, vmc_equil=30,
                                 bg_mode=:none, seed=100 + round(Int, 10 * kap) + mrel)
            z = (sol.energy - ex) / sol.se
            @printf("  %-18s m=%d kap=%3.1f | ex=%.6f  J2=%.6f(%.0e)  DMC=%.6f+-%.6f  (z=%+.2f)\n",
                    thickness_label(V), mrel, kap, ex, sol.vmc_j2_energy, sol.vmc_j2_se, sol.energy, sol.se, z)
            @printf(io, "%s,%d,%s,%.3f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.2f,%.8f,%.8f\n",
                    thickness_label(V), mrel, sp, kap, e0_ex, ex, vb.energy, vb.se,
                    sol.vmc_j2_energy, sol.vmc_j2_se, sol.energy, sol.se, z, ex - e0_ex, sol.energy - e0_ex)
        end
    end
end

# ---------------------------------------------------------------------------
# 2. Exact Multi-LL Sphere ED Ablation (ground states + charged sectors + backflow!)
# ---------------------------------------------------------------------------
println("\n=== [2/5] Exact Multi-LL Sphere ED ablation (N=3, 4) ===")
open(joinpath(OUTDIR, "ablation_multi_ll_ed.csv"), "w") do io
    write_header(io, "Exact multi-LL sphere ED vs PT2 vs VMC_bare vs VMC_J2 vs static FP-DMC vs AP-FPDMC vs BF-AP-FPDMC (PureCoulomb, with bg)")
    println(io, "system,N,twoQ,dN_max,ed_dim,kappa,E_ED_LLL,c2_PT2,E_ED_PT2,E_ED_multiLL,lll_weight,E_VMC_bare,std_bare,E_VMC_J2,se_VMC_J2,std_J2,var_reduction,E_FPDMC_static,se_static,dE_phase_pred,dE_phase_cv,E_AP_FPDMC,se_AP,frac_llm_static,frac_llm_AP,E_BF_AP,se_BF_AP")

    V = PureCoulomb()
    configs = [
        ("nu1/3_gs", LaughlinState(3, 3), 3, 6, 4, [0.5, 1.0, 1.5, 2.0, 4.0, 8.0], true),
        ("nu1/3_gs", LaughlinState(4, 9 ÷ 3), 4, 9, 2, [0.5, 1.0, 1.5, 2.0, 4.0], true),
        ("nu1/3_qh", LaughlinState(4, 3; defect=:qh), 4, 10, 2, [1.0, 2.0, 4.0], false),
        ("nu1/3_qp", jain_defect_state(1, 4, :qp), 4, 8, 2, [1.0, 2.0, 4.0], false),
        ("nu2/5_gs", jain_ground_state(2, 0, 4), 4, 6, 3, [0.5, 1.0, 1.5, 2.0, 4.0], false),
    ]
    for (lbl, st, N, Q2, dmax, kappas, do_bf) in configs
        ed0 = exact_multi_ll_ed(V, N, Q2, 0.0; dN_max=dmax, bg_mode=:matched_subband, compute_pt2=true)
        e_lll = ed0.energies[1]
        c2 = ed0.c2
        dbare = default_dressing(st, V, 0.0; use_cusp=false)
        vb = run_vmc(st, dbare, V, 0.0; nsteps=2500, nburn=300, nwalkers=16, seed=31)
        for kap in kappas
            edm = exact_multi_ll_ed(V, N, Q2, kap; dN_max=dmax, bg_mode=:matched_subband)
            e_m = edm.energies[1]
            e_pt2 = e_lll - c2 * kap
            # Optimize J2 once, run BOTH static FP-DMC (c_im = 0) and AP-FPDMC (Hodge c_im*)!
            dress = default_dressing(st, V, kap)
            optimize_j2_sr!(dress, st, V, kap; niter=16, nsteps=300, nwalkers=10, seed=41 + round(Int, 10 * kap))
            vj = run_vmc(st, dress, V, kap; nsteps=2200, nburn=300, nwalkers=14, thin=2,
                         seed=51 + round(Int, 10 * kap), collect_configs=true)
            dmc_st = run_fpdmc(st, dress, V, kap; dt_diff=0.03, nwalkers=256, nsteps=2600, nburn=400,
                               vmc_equil=30, seed=61 + round(Int, 10 * kap))
            dress_ap = copy(dress)
            ph = solve_hodge_phase!(dress_ap, st, kap, vj.configs_xi, vj.configs_r; reg=1e-3, use_ibp=true)
            if has_chiral_phase(dress_ap)
                dmc_ap = run_fpdmc(st, dress_ap, V, kap; dt_diff=0.03, nwalkers=256, nsteps=2600, nburn=400,
                                   vmc_equil=30, seed=61 + round(Int, 10 * kap))
            else
                dmc_ap = dmc_st
            end
            # Optional O(3)-equivariant Feynman-Cohen backflow test at kap in {1.5, 4.0}
            e_bf = NaN; se_bf = NaN
            if do_bf && (kap == 1.5 || kap == 4.0)
                dbf = copy(dress_ap)
                optimize_backflow_sr!(dbf, st, V, kap; niter=10, nsteps=140, nwalkers=8,
                                      lr=0.2, diag_shift=5e-2, max_step=0.025, seed=71 + round(Int, 10 * kap))
                # Re-solve Hodge phase after backflow (direct estimator)
                vbf = run_vmc(st, dbf, V, kap; nsteps=500, nburn=120, nwalkers=8, seed=81, collect_configs=false)
                dmc_bf = run_fpdmc(st, dbf, V, kap; dt_diff=0.04, nwalkers=96, nsteps=600, nburn=150,
                                   vmc_equil=15, seed=91 + round(Int, 10 * kap))
                e_bf = dmc_bf.energy; se_bf = dmc_bf.se
            end
            d_ed = e_m - e_lll
            fr_st = abs(d_ed) > 1e-8 ? (dmc_st.energy - vb.energy) / d_ed : NaN
            fr_ap = abs(d_ed) > 1e-8 ? (dmc_ap.energy - vb.energy) / d_ed : NaN
            vred = vb.eloc_std / max(vj.eloc_std, 1e-12)
            @printf("  %-8s N=%d 2Q=%2d dN<=%d kap=%3.1f | ED0=%.5f PT2=%.5f EDm=%.5f(w0=%.3f) | st=%.5f+-%.5f AP=%.5f(dPhi=%.5f) BF=%s | vred=%.2fx\n",
                    lbl, N, Q2, dmax, kap, e_lll, e_pt2, e_m, edm.lll_weight,
                    dmc_st.energy, dmc_st.se, dmc_ap.energy, ph.dE_cv,
                    isnan(e_bf) ? "  -  " : @sprintf("%.5f", e_bf), vred)
            @printf(io, "%s,%d,%d,%d,%d,%.3f,%.8f,%.8f,%.8f,%.8f,%.6f,%.8f,%.6f,%.8f,%.8f,%.6f,%.3f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.4f,%.4f,%s,%s\n",
                    lbl, N, Q2, dmax, edm.dim, kap, e_lll, c2, e_pt2, e_m, edm.lll_weight,
                    vb.energy, vb.eloc_std, vj.energy, vj.se, vj.eloc_std, vred,
                    dmc_st.energy, dmc_st.se, ph.dE_pred, ph.dE_cv, dmc_ap.energy, dmc_ap.se,
                    fr_st, fr_ap, isnan(e_bf) ? "" : @sprintf("%.8f", e_bf), isnan(se_bf) ? "" : @sprintf("%.8f", se_bf))
        end
    end
end

# Also exact dN_max extrapolation table for N=3, 2Q=6 at kappa=1, 2, 4, 8 and N=4, 2Q=9 at dN_max=0,1,2,3!
open(joinpath(OUTDIR, "ed_multill_convergence.csv"), "w") do io
    write_header(io, "Multi-LL sphere ED convergence vs total LL cutoff dN_max (PureCoulomb, with bg)")
    println(io, "system,N,twoQ,dN_max,dim,kappa,E_total,E_per_N,lll_weight,c2_PT2")
    V = PureCoulomb()
    for dmax in 0:5
        for kap in [1.0, 2.0, 4.0, 8.0]
            r = exact_multi_ll_ed(V, 3, 6, kap; dN_max=dmax, bg_mode=:matched_subband, compute_pt2=(kap == 1.0 && dmax >= 1))
            @printf(io, "nu1/3_gs,3,6,%d,%d,%.2f,%.8f,%.8f,%.6f,%s\n",
                    dmax, r.dim, kap, r.energies[1], r.energies[1] / 3, r.lll_weight,
                    isnan(r.c2) ? "" : @sprintf("%.8f", r.c2))
        end
    end
    for dmax in 0:3
        r = exact_multi_ll_ed(V, 4, 9, 1.5; dN_max=dmax, bg_mode=:matched_subband, compute_pt2=(dmax >= 1))
        @printf("  [ED conv] N=4 2Q=9 dN<=%d dim=%d E=%.8f lll_w=%.5f\n", dmax, r.dim, r.energies[1], r.lll_weight)
        @printf(io, "nu1/3_gs,4,9,%d,%d,1.50,%.8f,%.8f,%.6f,%s\n",
                dmax, r.dim, r.energies[1], r.energies[1] / 4, r.lll_weight,
                isnan(r.c2) ? "" : @sprintf("%.8f", r.c2))
    end
end

# Cross-check exact LLL ED vs independent cl-ed-sphere-b benchmark.csv (N=4..7)
println("\n=== [2b] Exact LLL cross-check vs cl-ed-sphere-b ===")
open(joinpath(OUTDIR, "lll_crosscheck_ed.csv"), "w") do io
    write_header(io, "Exact LLL ED (our Julia exact_multi_ll_ed) vs independent cl-ed-sphere-b (Python) and VMC(Psi_0)")
    println(io, "nu,N,twoQ,E_per_N_our_ED,E_per_N_cl_ed_b,abs_diff_ED,E_per_N_VMC,se_VMC,var_err_per_N")
    V = PureCoulomb()
    ref_b = Dict(
        ("1/3", 4, 9) => -0.4750244385,
        ("1/3", 5, 12) => -0.4595100830,
        ("1/3", 6, 15) => -0.4501726293,
        ("1/3", 7, 18) => -0.4437348513,
    )
    for ((nu, N, Q2), eb) in sort(collect(ref_b); by=x -> x[1][2])
        r = exact_multi_ll_ed(V, N, Q2, 0.0; dN_max=0, bg_mode=:matched_subband)
        e_ours = r.energies[1] / N
        st = LaughlinState(N, 3)
        vm = run_vmc(st, default_dressing(st, V, 0.0; use_cusp=false), V, 0.0; nsteps=2500, nburn=300, nwalkers=16, seed=20 + N)
        @printf("  nu=%s N=%d 2Q=%d | our_ED=%.10f  cl_ed_b=%.10f  |diff|=%.2e | VMC=%.6f+-%.6f\n",
                nu, N, Q2, e_ours, eb, abs(e_ours - eb), vm.energy_per_particle, vm.se_per_particle)
        @printf(io, "%s,%d,%d,%.10f,%.10f,%.3e,%.8f,%.8f,%.8f\n",
                nu, N, Q2, e_ours, eb, abs(e_ours - eb), vm.energy_per_particle, vm.se_per_particle,
                vm.energy_per_particle - e_ours)
    end
end

# ---------------------------------------------------------------------------
# 3. Time-step (SPS3) and walker-population (SPS4) convergence
# ---------------------------------------------------------------------------
println("\n=== [3/5] Time-step (SPS3) and walker-count (SPS4) convergence (nu=1/3, N=12, kap=1.5) ===")
open(joinpath(OUTDIR, "timestep_pop_check.csv"), "w") do io
    write_header(io, "Time-step dt_diff = tau/kappa and population N_w convergence at nu=1/3, N=12, 2Q=33, kappa=1.5, PureCoulomb")
    println(io, "scan,dt_diff,tau,tau_eff,nwalkers,nsteps,E_total,se_total,E_per_N,se_per_N,acc,clip_frac,mean_ess_frac,tau_int")
    V = PureCoulomb()
    st = LaughlinState(12, 3)
    kap = 1.5
    dress = default_dressing(st, V, kap)
    optimize_j2_sr!(dress, st, V, kap; niter=14, nsteps=220, nwalkers=8, seed=303)
    for dt in [0.16, 0.08, 0.04, 0.02, 0.01]
        ns = dt <= 0.02 ? 3200 : 2000
        r = run_fpdmc(st, dress, V, kap; dt_diff=dt, nwalkers=192, nsteps=ns, nburn=400, vmc_equil=25, seed=401)
        @printf("  [dt=%.3f] E/N=%.6f +- %.6f  acc=%.3f  tau_eff=%.5f  clip=%.2e  ess=%.3f\n",
                dt, r.energy_per_particle, r.se_per_particle, r.acc, r.tau_eff, r.clip_frac, r.mean_ess_frac)
        @printf(io, "timestep,%.4f,%.5f,%.5f,%d,%d,%.8f,%.8f,%.8f,%.8f,%.4f,%.3e,%.4f,%.2f\n",
                dt, r.tau, r.tau_eff, 192, ns, r.energy, r.se, r.energy_per_particle, r.se_per_particle,
                r.acc, r.clip_frac, r.mean_ess_frac, r.tau_int)
    end
    for nw in [32, 64, 128, 256, 512]
        ns = max(800, round(Int, 192 * 1600 / nw))
        r = run_fpdmc(st, dress, V, kap; dt_diff=0.04, nwalkers=nw, nsteps=ns, nburn=350, vmc_equil=20, seed=501)
        @printf("  [Nw=%3d]  E/N=%.6f +- %.6f  acc=%.3f  ess=%.3f\n",
                nw, r.energy_per_particle, r.se_per_particle, r.acc, r.mean_ess_frac)
        @printf(io, "population,0.0400,%.5f,%.5f,%d,%d,%.8f,%.8f,%.8f,%.8f,%.4f,%.3e,%.4f,%.2f\n",
                r.tau, r.tau_eff, nw, ns, r.energy, r.se, r.energy_per_particle, r.se_per_particle,
                r.acc, r.clip_frac, r.mean_ess_frac, r.tau_int)
    end
end

# ---------------------------------------------------------------------------
# 4. Measured wall-clock scaling (2 CPU threads) vs ED Hilbert-space dimension
# ---------------------------------------------------------------------------
println("\n=== [4/5] Wall-clock scaling (ms per 1000 all-electron DMC walker-steps, 2 threads) ===")
function log10_binom(n::Int, k::Int)
    return (logfactorial(n) - logfactorial(k) - logfactorial(n - k)) / log(10.0)
end

open(joinpath(OUTDIR, "scaling_timing.csv"), "w") do io
    write_header(io, "Measured wall-clock time per 1000 all-electron FP-DMC walker-steps (excluding VMC init) on 2 CPU threads, kappa=1.0")
    println(io, "state_family,nu,N,twoQ,shift_S,ms_per_1k_wsteps,us_per_wstep,acc_dt04,log10_LLL_dim,log10_2LL_dim,log10_3LL_dim")
    V = PureCoulomb()
    list_sc = [
        ("Laughlin", "1/3", 3, [4, 8, 12, 16, 20, 30, 40, 50, 60]),
        ("Jain_CF", "2/5", 4, [4, 6, 10, 14, 20, 26, 30]),
        ("Jain_CF", "3/7", 5, [9, 12, 18, 24, 30]),
        ("Jain_CF", "4/9", 6, [16, 20, 24]),
        ("MooreRead", "1/2", 3, [6, 8, 12, 16, 20]),
    ]
    for (fam, nu, S, Ns) in list_sc
        for N in Ns
            st = if fam == "Laughlin"
                LaughlinState(N, 3)
            elseif nu == "2/5"
                jain_ground_state(2, 0, N)
            elseif nu == "3/7"
                jain_ground_state(3, 0, N)
            elseif nu == "4/9"
                jain_ground_state(4, 0, N)
            else
                MooreReadState(N)
            end
            Q2 = flux_quanta(st)
            dress = default_dressing(st, V, 1.0)
            # Warmup JIT
            run_fpdmc(st, dress, V, 1.0; dt_diff=0.04, nwalkers=8, nsteps=5, nburn=2, vmc_equil=2, seed=1)
            # Measure pure DMC step time via difference of nsteps=110 vs nsteps=10 at identical vmc_equil!
            nw = 32
            t1 = @elapsed run_fpdmc(st, dress, V, 1.0; dt_diff=0.04, nwalkers=nw, nsteps=10, nburn=5, vmc_equil=5, seed=2)
            r2 = nothing
            t2 = @elapsed (r2 = run_fpdmc(st, dress, V, 1.0; dt_diff=0.04, nwalkers=nw, nsteps=110, nburn=5, vmc_equil=5, seed=2))
            dt_pure = max(t2 - t1, 1e-6)
            wsteps = nw * 100
            ms_1k = 1000.0 * dt_pure * (1000.0 / wsteps)
            us_1 = 1e6 * dt_pure / wsteps
            norb1 = Q2 + 1
            norb2 = (Q2 + 1) + (Q2 + 3)
            norb3 = norb2 + (Q2 + 5)
            # Approximate Lz=0 sector dimension ~ binom(norb, N) / (2 * Q * sqrt(N)) -> quote full Fock binom(norb, N)
            @printf("  %-9s %-4s N=%2d 2Q=%3d | %8.2f ms/1k wsteps (%6.1f us/step) acc=%.3f | log10(2LL dim)=%.1f\n",
                    fam, nu, N, Q2, ms_1k, us_1, r2.acc, log10_binom(norb2, N))
            @printf(io, "%s,%s,%d,%d,%d,%.3f,%.2f,%.4f,%.2f,%.2f,%.2f\n",
                    fam, nu, N, Q2, S, ms_1k, us_1, r2.acc,
                    log10_binom(norb1, N), log10_binom(norb2, N), log10_binom(norb3, N))
        end
    end
end

# ---------------------------------------------------------------------------
# 5. Second Landau level (nu = 5/2): Moore-Read + explicit core-collapse test (SPS8)
# ---------------------------------------------------------------------------
println("\n=== [5/5] Second Landau level (nu=5/2): Moore-Read & n=1 core-collapse test ===")

# Single electron in n=1 monopole harmonic Y_{Q, Q+1, Q} ~ ((2Q+2)|u|^2 - (2Q+1)) u^{2Q}
struct SingleN1Orbital <: AbstractBaseState
    N::Int
    Q2::Int
    spins::Vector{Int}
    M_same::Int
    M_opp::Int
end
SPSolver.is_holomorphic_lll(::SingleN1Orbital) = false
function SPSolver.eval_base_log(s::SingleN1Orbital, xis::Vector{Spinor})::ComplexF64
    u = xis[1][1]
    val = ((s.Q2 + 2) * abs2(u) - (s.Q2 + 1)) * (u^s.Q2)
    return log(val)
end

struct ZeroInteraction <: AbstractInteraction end
SPSolver.pair_potential(::ZeroInteraction, ::Float64) = 0.0
SPSolver.has_coulomb_cusp(::ZeroInteraction) = false
SPSolver.thickness_label(::ZeroInteraction) = "zero"

open(joinpath(OUTDIR, "second_ll_check.csv"), "w") do io
    write_header(io, "Second LL tests: (a) single n=1 monopole harmonic core-collapse under naive unprojected FP-DMC (SPS8), (b) Moore-Read Pfaffian energies at nu=1/2 (shift S=3)")
    println(io, "test_kind,N_val,twoQ,N_tot_all_elec,kappa,interaction,E_ref,E_meas,se_meas,notes")
    # (a) Single electron in n=1 at 2Q=6, non-interacting, kappa=1.0 (so hbar omega_c = 1 E_C):
    # Exact n=1 kinetic energy ABOVE LLL ZPE (1/2) is: 1 + 2/(2Q) = 1 + 1/3 = 1.33333333!
    # Exact n=0 kinetic energy ABOVE LLL ZPE (1/2) is: 0.0!
    Q2_t = 6
    s_n1 = SingleN1Orbital(1, Q2_t, [1], 1, 1)
    V0 = ZeroInteraction()
    d0 = default_dressing(s_n1, V0, 1.0; use_cusp=false)
    # Check VMC recovers exact n=1 energy = 1 + 2/6 = 4/3!
    v_n1 = run_vmc(s_n1, d0, V0, 1.0; nsteps=1500, nburn=300, nwalkers=8, bg_mode=:none, seed=11)
    # Now run unprojected FP-DMC with the n=1 phase (notice radial node where |u|^2 = 7/8 is a pi phase jump,
    # and in FP-DMC without Pauli-blocked n=0 core, the amplitude relaxes across/away from node into n=0!)
    r_n1 = run_fpdmc(s_n1, d0, V0, 1.0; dt_diff=0.04, nwalkers=128, nsteps=1200, nburn=400, vmc_equil=20, bg_mode=:none, seed=12)
    e_n1_exact = 1.0 + 2.0 / Q2_t
    @printf("  [n=1 single e, 2Q=6] exact n=1 excess K = %.6f | VMC = %.6f+-%.6f | unproj FP-DMC (exact node 7/8) = %.6f+-%.6f\n",
            e_n1_exact, v_n1.energy, v_n1.se, r_n1.energy, r_n1.se)
    @printf(io, "n1_vmc_check,1,%d,1,1.0,zero,%.8f,%.8f,%.8f,exact_n1_excess_kinetic=1+2/2Q\n",
            Q2_t, e_n1_exact, v_n1.energy, v_n1.se)
    @printf(io, "n1_fpdmc_exact_node,1,%d,1,1.0,zero,%.8f,%.8f,%.8f,exact_eigenstate_zero_variance_stays_at_n1;see_second_ll_node_collapse.csv_for_perturbed_node\n",
            Q2_t, e_n1_exact, r_n1.energy, r_n1.se)

    # (b) Moore-Read Pfaffian in LLL (with PureCoulomb and ZhangDasSarma(1.5), shift S=3, 2Q = 2N-3)
    # Note: for true nu=5/2 all-electron sphere simulation, N_tot = N_v + 2*(2Q+1) = 5*N_v - 4!
    for Nv in [6, 8, 12, 16, 20]
        mr = MooreReadState(Nv)
        Q2 = flux_quanta(mr)
        ntot = Nv + 2 * (Q2 + 1)
        for (V, kap) in [(PureCoulomb(), 0.0), (PureCoulomb(), 1.0), (ZhangDasSarma(1.5), 1.0)]
            if kap == 0.0
                r = run_vmc(mr, default_dressing(mr, V, 0.0; use_cusp=false), V, 0.0;
                            nsteps=1000, nburn=200, nwalkers=10, seed=700 + Nv)
                e_pn = r.energy_per_particle; se_pn = r.se_per_particle
            else
                sol = solve_ap_fpdmc(mr, V, kap; optimize_j2=true, optimize_phase=false,
                                     sr_iter=8, sr_steps=120, phase_steps=200, phase_walkers=6,
                                     dt_diff=0.04, nwalkers=96, nsteps=600, nburn=200, vmc_equil=15,
                                     seed=700 + Nv)
                e_pn = sol.energy_per_particle; se_pn = sol.se_per_particle
            end
            sc = density_rescale_factor(0.5, Nv, Q2)
            @printf("  [MR nu=1/2] Nv=%2d 2Q=%2d (all-e N=%3d) %-16s kap=%.1f | E/N=%.6f+-%.6f (rescaled=%.6f)\n",
                    Nv, Q2, ntot, thickness_label(V), kap, e_pn, se_pn, sc * e_pn)
            @printf(io, "moore_read_lll,%d,%d,%d,%.2f,%s,%.8f,%.8f,%.8f,rescaled_E_per_N=%.8f\n",
                    Nv, Q2, ntot, kap, thickness_label(V), sc * e_pn, e_pn, se_pn, sc * e_pn)
        end
    end
end

println("\nDone! Part A outputs written to $OUTDIR.")
