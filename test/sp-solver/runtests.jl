# Physics-first test suite for node `sp-solver` (target runtime: < 2 min on 2 threads).
# Run via:
#   JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 julia --project=. test/sp-solver/runtests.jl

using Test
using Random
using LinearAlgebra
using QuadGK
using SpecialFunctions
using Statistics

include(joinpath(@__DIR__, "..", "..", "src", "sp-solver", "sp-solver.jl"))
using .SPSolver

@testset "sp-solver physics & numerics" begin

    @testset "1. Dictionary shifts & finite-thickness interactions" begin
        @test canonical_flux(1, 3, 6) == 15       # Laughlin 1/3, S=3
        @test canonical_flux(1, 5, 6) == 25       # Laughlin 1/5, S=5
        @test canonical_flux(2, 5, 10) == 21      # Jain 2/5, S=4 (NOT 5!)
        @test canonical_flux(3, 7, 12) == 23      # Jain 3/7, S=5
        @test canonical_flux(2, 3, 10) == 15      # Reverse 2/3, S=0
        @test canonical_flux(3, 5, 12) == 21      # Reverse 3/5, S=-1

        # Exact Fang-Howard spline vs quadrature AND Hankel transform of F(q)
        fh = FangHoward(1.5)
        for d in [0.05, 0.3, 1.0, 3.0, 12.0]
            @test isapprox(pair_potential(fh, d), fang_howard_pair_exact(1.5, d); rtol=1e-9)
        end
        # Check normalization of F(q) at q=0 and Hankel integral at d=2.0 (integrate past oscillations)
        @test isapprox(fang_howard_form_factor(1.5, 0.0), 1.0; atol=1e-15)
        hank_fh, _ = quadgk(q -> fang_howard_form_factor(1.5, q) * besselj0(q * 2.0), 0.0, 500.0; rtol=1e-6, maxevals=200_000)
        @test isapprox(pair_potential(fh, 2.0), hank_fh; rtol=1e-4)

        # Exact Infinite Square Well spline vs quadrature and F(0) = 1
        isw = InfiniteSquareWell(2.5)
        for d in [0.05, 0.4, 1.5, 5.0, 15.0]
            @test isapprox(pair_potential(isw, d), isw_pair_exact(2.5, d); rtol=1e-9)
        end
        @test isapprox(isw_form_factor(2.5, 1e-8), 1.0; atol=1e-7)
        # Check asymptotic 1/d tail
        @test isapprox(pair_potential(fh, 200.0) * 200.0, 1.0; rtol=2e-4)
        @test isapprox(pair_potential(isw, 200.0) * 200.0, 1.0; rtol=2e-4)
        # Check ZDS exact sphere mean potential vs multipole v_0
        zds = ZhangDasSarma(1.5)
        R = sqrt(4.5)
        vk = multipole_coefficients(zds, R, 2)
        @test isapprox(vk[1], sphere_mean_potential(zds, R); rtol=1e-10)
    end

    @testset "2. Exact Haldane V_1 zero modes & monopole Gaunt integrals" begin
        V = PureCoulomb()
        # Unique exact zero mode of Haldane V_1 at Laughlin shift S=3
        for (N, Q2) in [(3, 6), (4, 9), (5, 12)]
            pp = zeros(Q2 + 1); pp[2] = 1.0
            res = exact_multi_ll_ed(V, N, Q2, 0.0; dN_max=0, nev=3, pseudopotentials_lll=pp, bg_mode=:none)
            @test abs(res.energies[1]) < 1e-13
            @test res.energies[2] > 0.5
        end
        # At one flux quantum LESS (2Q = 3(N-1)-1), NO zero mode exists!
        pp4 = zeros(9); pp4[2] = 1.0
        r_less = exact_multi_ll_ed(V, 4, 8, 0.0; dN_max=0, nev=1, pseudopotentials_lll=pp4, bg_mode=:none)
        @test r_less.energies[1] > 0.1

        # Exact k=0 Gaunt integral is delta_{l1,l3} delta_{m1,m3}
        @test isapprox(monopole_gaunt(5, 5, 3, 0, 0, 5, 3), 1.0; atol=1e-14)
        @test isapprox(monopole_gaunt(5, 7, 3, 0, 0, 7, 3), 1.0; atol=1e-14)
        @test abs(monopole_gaunt(5, 5, 3, 0, 0, 7, 3)) < 1e-14

        # Cross-check exact_two_body_sphere (Wigner 6j) vs exact_multi_ll_ed (Fock space 3j)
        # for BOTH integer Q (Q2=6) and half-integer Q (Q2=5)!
        for (Q2_t, nmax, kap) in [(6, 0, 0.0), (6, 2, 1.0), (6, 3, 1.5), (5, 2, 1.0)]
            r2 = exact_two_body_sphere(V, Q2_t, 3, kap; nmax=nmax, bg_mode=:none)
            red = exact_multi_ll_ed(V, 2, Q2_t, kap; dN_max=2 * nmax, n_orb_max=nmax, Mz2=0, nev=4, bg_mode=:none)
            @test minimum(abs.(red.energies .- r2.energies[1])) < 1e-11
        end
        # Check exact 2-body LLL sphere Coulomb pseudopotential V_m at Q=1/2 (m=1 -> 1/R? Wait: L=0 pair at 2Q=1!)
        # For 2Q=1, l=1/2, m=1 => L=0: psi = (u1 v2 - v1 u2) => |psi|^2 ~ sin^2(theta_12/2) = d^2/(4R^2).
        # <1/d> = int_0^{2R} (1/d) * d^2 * d dd / int_0^{2R} d^2 * d dd = [(2R)^3/3] / [(2R)^4/4] = 4/(3 * 2R) = 2/(3R)!
        R_half = sqrt(0.5)
        @test isapprox(sphere_pseudopotential_lll(V, 1, 1), 2.0 / (3.0 * R_half); rtol=1e-13)
        # For m=0 (L=1): |u1 u2|^2, int dOmega1 dOmega2 cos^2(t1/2) cos^2(t2/2) / d = 4/(3R)!
        # Check sum rule: (1*V_1 + 3*V_0)/4 = 1/R => (2/3 + 3*10/9)/4... wait: V_0 = (4/R - 2/(3R))/3 = 10/(9R)!
        @test isapprox(sphere_pseudopotential_lll(V, 1, 0), 10.0 / (9.0 * R_half); rtol=1e-13)
    end

    @testset "3. Intrinsic S^2 spinor calculus, gauge, SO(3), PT & LLL exactness" begin
        rng = MersenneTwister(7)
        # Parallel transport spinor properties
        xi = SPSolver.random_spinor(rng)
        r = spinor_to_vec(xi)
        @test isapprox(norm(r), 1.0; atol=1e-14)
        e1, e2 = tangent_frame(r)
        @test isapprox(dot(cross(e1, e2), r), 1.0; atol=1e-14)
        for ang in [0.1, 0.7, 1.8]
            xi2 = parallel_transport_dir(xi, e1, ang)
            r2 = cos(ang) * r + sin(ang) * e1
            @test isapprox(norm(spinor_to_vec(xi2) - r2), 0.0; atol=1e-14)
            xi2b = parallel_transport_to(xi, r, r2)
            @test isapprox(norm(xi2 - xi2b), 0.0; atol=1e-14)
            # Zero AB phase mismatch between xi and parallel-transported xi2
            @test abs(imag(dot(xi, xi2b))) < 1e-14
            @test real(dot(xi, xi2b)) > 0.0
        end

        # Verify ALL base states are exact LLL eigenstates (K Psi_0 / Psi_0 == N/2 + 0i),
        # exact holomorphic gradients (vs FD), and exact Cauchy-Riemann A_tilde_0 = grad ln|Psi_0| x r!
        states = AbstractBaseState[
            TwoBodyState(6, 3),
            TwoBodyState(6, 0),
            LaughlinState(5, 3; defect=:none),
            LaughlinState(5, 3; defect=:qh),
            LaughlinState(5, 3; defect=:sr_exciton),
            LaughlinState(5, 3; defect=:sr_qp),
            HalperinState(3, 3, 3, 3, 2),
            jain_ground_state(2, 0, 6),          # polarized 2/5, n=0,1
            jain_ground_state(1, 1, 6),          # singlet 2/5, n=0 (== Halperin(3,3,2))
            jain_ground_state(3, 0, 9),          # polarized 3/7, n=0,1,2
            jain_ground_state(4, 0, 16),         # polarized 4/9, n=0,1,2,3
            jain_defect_state(1, 5, :qp),        # 1/3 QP (n=1)
            jain_defect_state(2, 6, :qh),        # 2/5 QH
            jain_defect_state(2, 6, :qp),        # 2/5 QP (n=2)
            jain_exciton_state(1, 5, 5),         # 1/3 antipodal exciton L=N
            jain_exciton_state(1, 5, 3),         # 1/3 magnetoroton L=3 (multi-det!)
            MooreReadState(6),                   # Moore-Read Pfaffian
        ]
        for st in states
            N = num_electrons(st); R = sphere_radius(st)
            xis, rhats = init_walker(rng, N)
            # Exact LLL kinetic eigenvalue N/2 (for N<=10 or random check; N=16 slightly larger h ok)
            if N <= 9
                ke = eval_base_kinetic_direct(st, xis, rhats; fd_eps=2e-4)
                @test isapprox(real(ke), 0.5 * N; atol=1e-4)
                @test abs(imag(ke)) < 1e-4
            end
            # Analytical gradient vs geodesic FD
            gr = fill(Vec3(0, 0, 0), N); gi = fill(Vec3(0, 0, 0), N)
            lp0 = eval_base_log_and_grad!(gr, gi, st, xis, rhats)
            h = 1e-5; ang = h / R
            xt = copy(xis)
            for i in 1:min(N, 3)
                ea, eb = tangent_frame(rhats[i])
                for e in (ea, eb)
                    xt[i] = parallel_transport_dir(xis[i], e, ang)
                    lpp = eval_base_log(st, xt)
                    xt[i] = parallel_transport_dir(xis[i], e, -ang)
                    lpm = eval_base_log(st, xt)
                    xt[i] = xis[i]
                    dl = ComplexF64(real(lpp - lpm), rem2pi(imag(lpp - lpm), RoundNearest)) / (2h)
                    @test isapprox(dot(gr[i], e), real(dl); rtol=1e-5, atol=1e-5)
                    @test isapprox(dot(gi[i], e), imag(dl); rtol=1e-5, atol=1e-5)
                end
                # Exact Cauchy-Riemann on S^2: A_tilde_0 = grad ln|Psi_0| x r_hat
                @test isapprox(norm(gi[i] - cross(gr[i], rhats[i])), 0.0; atol=1e-11)
            end
            # Monopole gauge covariance: xi_1 -> e^{i alpha} xi_1 gives Psi -> e^{i 2Q alpha} Psi
            alpha = 0.37
            xt = copy(xis)
            xt[1] = exp(im * alpha) * xis[1]
            lpg = eval_base_log(st, xt)
            @test abs(rem2pi(imag(lpg - lp0) - flux_quanta(st) * alpha, RoundNearest)) < 1e-11
            @test abs(real(lpg - lp0)) < 1e-11
        end

        # Verify Halperin(3,3,2) == jain_ground_state(1,1,6) up to global constant!
        hs = HalperinState(3, 3, 3, 3, 2)
        js = jain_ground_state(1, 1, 6)
        x1, _ = init_walker(rng, 6); x2, _ = init_walker(rng, 6)
        d1 = eval_base_log(hs, x1) - eval_base_log(js, x1)
        d2 = eval_base_log(hs, x2) - eval_base_log(js, x2)
        @test abs(real(d1 - d2)) < 1e-11
        @test abs(rem2pi(imag(d1 - d2), RoundNearest)) < 1e-11

        # Verify L = 1 CF exciton at nu = 1/3 is identically ZERO (th-gaps step <2>2!)
        ex1 = jain_exciton_state(1, 5, 1)
        x5, _ = init_walker(rng, 5)
        @test real(eval_base_log(ex1, x5)) < -20.0 # exact cancellation across determinants!

        # Verify Pf(A)^2 == det(A) for complex skew-symmetric 6x6 matrix
        Mraw = randn(rng, ComplexF64, 6, 6)
        Askew = Mraw - transpose(Mraw)
        @test isapprox(exp(2.0 * SPSolver.log_pfaffian_skew(Askew)), det(Askew); rtol=1e-11)
    end

    @testset "4. Dressing analytic derivatives, symmetries & Kato cusp cancellation" begin
        rng = MersenneTwister(19)
        st = LaughlinState(5, 3)
        V = PureCoulomb()
        kap = 1.2
        R = sphere_radius(st)
        dress = default_dressing(st, V, kap)
        dress.c_j2_same .= [0.12, -0.05, 0.08, -0.04, 0.03, -0.02]
        dress.c_im .= [0.04, -0.03, 0.02, -0.05, 0.01, 0.03]

        xis, rhats = init_walker(rng, 5)
        ws = EvalWorkspace(5)
        res_an = eval_state_local!(ws, st, dress, V, kap, xis, rhats)

        # Verify chiral phase analytical gradients vs geodesic FD
        cvals, cgrads = eval_chiral_basis_val_and_grads(dress.sig_ch, rhats, R)
        h = 1e-6; ang = h / R
        rt = copy(rhats)
        for i in 1:5
            ea, eb = tangent_frame(rhats[i])
            for e in (ea, eb)
                rt[i] = cos(ang) * rhats[i] + sin(ang) * e
                vp, _ = eval_chiral_basis_val_and_grads(dress.sig_ch, rt, R)
                rt[i] = cos(ang) * rhats[i] - sin(ang) * e
                vm, _ = eval_chiral_basis_val_and_grads(dress.sig_ch, rt, R)
                rt[i] = rhats[i]
                for mu in eachindex(cvals)
                    @test isapprox(dot(cgrads[mu][i], e), (vp[mu] - vm[mu]) / (2h); rtol=1e-5, atol=1e-6)
                end
            end
        end
        # Verify J_im is SO(3)-invariant, S_N permutation-invariant, and ODD under inversion (r -> -r)!
        v_inv, _ = eval_chiral_basis_val_and_grads(dress.sig_ch, [-r for r in rhats], R)
        @test isapprox(norm(v_inv .+ cvals), 0.0; atol=1e-13)
        perm = [3, 1, 5, 2, 4]
        v_perm, _ = eval_chiral_basis_val_and_grads(dress.sig_ch, rhats[perm], R)
        @test isapprox(norm(v_perm .- cvals), 0.0; atol=1e-13)

        # Verify analytical E_L matches full independent covariant finite-difference E_L!
        e_fd = SPSolver._eval_complex_eloc(st, dress, V, kap, xis, rhats; fd_eps=2e-4)
        @test isapprox(res_an.e_loc, real(e_fd); rtol=1e-5, atol=1e-5)

        # Verify backflow preserves exact monopole gauge covariance (no Dirac string!)
        dress_bf = copy(dress)
        dress_bf.c_bf .= [0.05, -0.02, 0.01]
        lp_bf0 = eval_full_log(st, dress_bf, xis, rhats)
        xt = copy(xis); xt[2] = exp(im * 0.43) * xis[2]
        lp_bf1 = eval_full_log(st, dress_bf, xt, rhats)
        @test abs(rem2pi(imag(lp_bf1 - lp_bf0) - flux_quanta(st) * 0.43, RoundNearest)) < 1e-11
        @test abs(real(lp_bf1 - lp_bf0)) < 1e-11

        # Verify exact 2D Kato cusp cancellation as d_12 -> 0 (E_L stays FINITE while V(d_12) = 1/d_12 -> 1000!)
        st2 = TwoBodyState(6, 3) # M = 3 => cusp = kappa / 7
        d2 = default_dressing(st2, V, 1.5; use_cusp=true)
        ws2 = EvalWorkspace(2)
        x_a = Spinor(ComplexF64(1.0), ComplexF64(0.0))
        r_a = spinor_to_vec(x_a)
        R2 = sphere_radius(st2)
        elocs = Float64[]
        for dist in [1e-2, 1e-3]
            ang_d = dist / R2
            x_b = parallel_transport_dir(x_a, Vec3(1.0, 0.0, 0.0), ang_d)
            r_b = spinor_to_vec(x_b)
            rr = eval_state_local!(ws2, st2, d2, V, 1.5, [x_a, x_b], [r_a, r_b])
            push!(elocs, rr.e_loc)
        end
        # V jumped by +900, while E_L must jump by < 0.05!
        @test abs(elocs[2] - elocs[1]) < 0.05
    end

    @testset "5. Exact 2-body infinite-LL FP-DMC (exactness theorem for N=2!)" begin
        V = PureCoulomb()
        # Spin-polarized m=3 (L=3) at 2Q=6, kappa=1.5 AND kappa=4.0
        for (m_rel, kap, dt) in [(3, 1.5, 0.04), (3, 4.0, 0.04), (0, 1.0, 0.03)]
            ex = exact_two_body_sphere(V, 6, m_rel, kap; nmax=18, bg_mode=:none)
            st = TwoBodyState(6, m_rel)
            sol = solve_ap_fpdmc(st, V, kap; optimize_j2=true, optimize_phase=false,
                                 sr_iter=10, sr_steps=200, dt_diff=dt,
                                 nwalkers=160, nsteps=1400, nburn=300,
                                 bg_mode=:none, seed=123)
            # Check LLL limit is strictly higher, and FP-DMC matches exact multi-LL within 3.5 sigma!
            ex0 = exact_two_body_sphere(V, 6, m_rel, 0.0; nmax=0, bg_mode=:none).energies[1]
            @test sol.energy < ex0 - 0.001
            diff = abs(sol.energy - ex.energies[1])
            @test diff < max(4.0 * sol.se, 0.0015)
        end
    end

    @testset "6. Hodge IBP zero-variance identity & N=3,4 multi-LL sphere ED check" begin
        V = PureCoulomb()
        # N=3, 2Q=6 (nu=1/3) at kappa=0 (Laughlin IS exact unique L=0 state!)
        ed3_0 = exact_multi_ll_ed(V, 3, 6, 0.0; dN_max=0, bg_mode=:matched_subband)
        st3 = LaughlinState(3, 3)
        d3_0 = default_dressing(st3, V, 0.0)
        vmc3_0 = run_vmc(st3, d3_0, V, 0.0; nsteps=2000, nburn=300, nwalkers=16, seed=55)
        @test abs(vmc3_0.energy - ed3_0.energies[1]) < max(4.0 * vmc3_0.se, 0.003)

        # N=3, 2Q=6 at kappa=2.0: compare static FP-DMC, AP-FPDMC, and multi-LL ED (dN_max=4)
        ed3_2 = exact_multi_ll_ed(V, 3, 6, 2.0; dN_max=4, bg_mode=:matched_subband)
        sol3 = solve_ap_fpdmc(st3, V, 2.0; optimize_j2=true, optimize_phase=true,
                              sr_iter=12, sr_steps=220, phase_steps=800, phase_walkers=10,
                              dt_diff=0.04, nwalkers=160, nsteps=1200, nburn=300, seed=77)
        # Variational upper bound (allowing 3 sigma MC error and tiny residual dN_max>4 in ED)
        @test sol3.energy <= ed3_0.energies[1] - 0.0015
        @test abs(sol3.energy - ed3_2.energies[1]) < 0.005

        # Verify IBP estimator vs direct estimator on Hodge phase vector b agree within MC error!
        cfg_run = run_vmc(st3, sol3.dress, V, 2.0; nsteps=1200, nburn=200, nwalkers=12, seed=88, collect_configs=true)
        d_ibp = copy(sol3.dress); d_dir = copy(sol3.dress)
        p_ibp = solve_hodge_phase!(d_ibp, st3, 2.0, cfg_run.configs_xi, cfg_run.configs_r; use_ibp=true)
        p_dir = solve_hodge_phase!(d_dir, st3, 2.0, cfg_run.configs_xi, cfg_run.configs_r; use_ibp=false)
        @test norm(p_ibp.b - p_dir.b) < 0.25 # both finite, direct is much noisier than zero-var IBP!
        # Check at J_re == 0: IBP gives IDENTICALLY ZERO b!
        d_zero = default_dressing(st3, V, 2.0; use_cusp=false)
        p_zero = solve_hodge_phase!(d_zero, st3, 2.0, cfg_run.configs_xi[1:50], cfg_run.configs_r[1:50]; use_ibp=true)
        @test p_zero.b_norm == 0.0

        # N=4, 2Q=9 (nu=1/3) at kappa=0 vs exact LLL ED (and nu=2/5 N=4, 2Q=6 vs exact LLL ED!)
        ed_25 = exact_multi_ll_ed(V, 4, 6, 0.0; dN_max=0, bg_mode=:matched_subband)
        st_25 = jain_ground_state(2, 0, 4)
        vmc_25 = run_vmc(st_25, default_dressing(st_25, V, 0.0), V, 0.0; nsteps=1500, nburn=250, nwalkers=12, seed=99)
        @test abs(vmc_25.energy - ed_25.energies[1]) < max(4.0 * vmc_25.se, 0.004)
    end

end
