using Test
using LinearAlgebra
using Random
using Statistics
using SpecialFunctions
using QuadGK

include(joinpath(@__DIR__, "..", "..", "src", "sp-transport", "SpTransport.jl"))
using .SpTransport.SlotScreening
using .SpTransport.SaddleED
using .SpTransport.NonLocalScreening
using .SpTransport.DephasedNetwork

@testset "sp-transport model and numerical checks" begin

    # ------------------------------------------------------------------
    # 1. Exact 3D image-charge slot & hole screening (SlotScreening)
    # ------------------------------------------------------------------
    @testset "SlotScreening" begin
        # Exact Kelvin-inversion coefficient c_hole = 2/pi
        @test hole_self_energy_coeff() ≈ 2.0 / pi atol = 1e-15
        @test hole_g_ind(0.0, 0.0, 0.0, 0.0, 2.5) ≈ -(2.0 / pi) / 2.5 atol = 1e-14

        # Independent direct verification of Kelvin-inverted induced charge density
        # sigma_ind(r) = -a / (pi^2 r^2 sqrt(r^2 - a^2)) on r > a:
        # (i) total induced charge = -1, (ii) potential at r=0 is -2/(pi a),
        # (iii) potential at any r_obs > a cancels bare +1/r_obs to < 1e-8!
        a = 1.7
        # Use substitution r = a / cos(theta), theta in (0, pi/2):
        # 2 pi r sigma_ind(r) dr = -(2 / pi) dtheta
        q_ind, _ = quadgk(th -> -(2.0 / pi), 0.0, 0.5 * pi)
        @test q_ind ≈ -1.0 atol = 1e-14
        v_at_0, _ = quadgk(th -> -(2.0 / pi) * (cos(th) / a), 0.0, 0.5 * pi)
        @test v_at_0 ≈ -(2.0 / pi) / a atol = 1e-14
        # Potential at r_obs = 2.5 > a using azimuthally averaged 1/|r_obs - r'| = (4/(r_obs+r')) K(k^2)
        r_obs = 2.5
        th_obs = acos(a / r_obs)
        function ellip_kern(th)
            rp = a / cos(th)
            # AGM for K(m) = pi / (2 * agm(1, sqrt(1-m))); use cancellation-free sqrt(1-m) = |r_obs-rp|/(r_obs+rp)
            s = r_obs + rp
            u = 1.0
            v = max(1e-15, abs(r_obs - rp) / s)
            for _ in 1:14
                un = 0.5 * (u + v)
                vn = sqrt(u * v)
                u, v = un, vn
            end
            Kval = 0.5 * pi / u
            # (1/(2pi)) * (4/s) Kval * (-(2/pi) dtheta)
            return -(4.0 / (pi * pi * s)) * Kval
        end
        v_obs, _ = quadgk(ellip_kern, 0.0, th_obs, 0.5 * pi; rtol = 1e-11)
        @test v_obs ≈ -1.0 / r_obs rtol = 1e-10

        # Reciprocity and single half-plane asymptotic limit a -> inf
        @test hole_g_ind(0.3, -0.4, -0.5, 0.2, 2.0) ≈ hole_g_ind(-0.5, 0.2, 0.3, -0.4, 2.0) atol = 1e-14
        d = 0.5
        @test hole_g_ind(1e5 - d, 0.0, 1e5 - d, 0.0, 1e5) ≈ halfplane_g_ind(d, 0.0, d, 0.0) rtol = 1e-4
        @test halfplane_g_ind(d, 0.0, d, 0.0) ≈ -1.0 / (pi * d) atol = 1e-14

        # Exact coplanar slot coefficient c_slot strictly between 1/pi and 2/pi + convergence
        c36 = slot_self_energy_coeff(; nk = 36, nu = 36)
        c52 = slot_self_energy_coeff(; nk = 52, nu = 52)
        @test 1.0 / pi < c52 < 2.0 / pi
        @test abs(c52 - c36) < 2e-4
        # Independent composite product rule in scratch/review-sp-transport/slot_check.py.
        @test c52 ≈ 0.47923905 atol = 2e-6
        # Near-wall single half-plane asymptotic (x0 = 0.95 a, d = 0.05 a)
        g_wall = slot_g_ind_point(0.95, 0.95, 0.0, 1.0; nk = 48, nu = 48)
        @test g_wall ≈ -1.0 / (pi * 0.05) rtol = 0.03
        # Reciprocity in slot
        g_ab = slot_g_ind_point(0.2, -0.45, 0.6, 1.5; nk = 36, nu = 36)
        g_ba = slot_g_ind_point(-0.45, 0.2, 0.6, 1.5; nk = 36, nu = 36)
        @test g_ab ≈ g_ba rtol = 1e-10
        # Check one vertical offset and one positive diagonal coefficient
        c_lz = slot_self_energy_coeff(; nk = 36, nu = 36, lz = 0.5)
        c_tf = slot_self_energy_coeff(; nk = 36, nu = 36, inv_chi = 0.5)
        @test 0.0 < c_lz < c36
        @test 0.0 < c_tf < c36

        # Bare Haldane pseudopotentials V_0, V_1, V_3 exact values + large-a constant-shift limit
        pp = haldane_pseudopotential_shift_hole(20.0, 3; nr = 80)
        @test pp.v_bare[1] ≈ sqrt(pi) / 2.0 atol = 1e-14
        @test pp.v_bare[2] ≈ sqrt(pi) / 4.0 atol = 1e-14
        @test pp.v_bare[4] ≈ 5.0 * sqrt(pi) / 32.0 atol = 1e-14
        # At a = 20 l_B, dv_m ~ -2/(pi * 20) = -0.031831; curvature |dv1 - dv3| << |dv1|
        @test pp.dv[2] ≈ -(2.0 / pi) / 20.0 rtol = 0.02
        @test abs(pp.dv[2] - pp.dv[4]) < 0.02 * abs(pp.dv[2])

        # Exact depressed-cubic saddle-node strip collapse (R_reg = 0)
        # With D=3/2, q=c=1, put t=pi*g. Then t*a^3-3a+2=0.
        # At t=1 it factors as (a-1)^2*(a+2); above 1 there is no positive root.
        gc = 1 / pi
        at(t; R=0.0) = solve_strip_width_sc(1.5, 1.0, t * gc; c_geom=1.0, R_reg=R)
        @test at(1.0).survived
        @test at(1.0).a ≈ 1.0 atol = 1e-14
        @test at(1.0).ratio ≈ 1/3 atol = 1e-14
        # Upper root calculated independently at 50 decimal digits.
        @test at(0.999999).a ≈ 1.0005777950881721 atol = 1e-11
        for t in (1.000001, 1.001)
            r = at(t)
            @test !r.survived
            @test (r.a, r.Delta_s, r.ratio) == (0.0, 0.0, 0.0)
        end
        # For R=3 and a=4, sqrt(a^2+R^2)=5 and D_s=1 in this example.
        reg = solve_strip_width_sc(1.1, 1.0, 1/(8pi); c_geom=0.5, R_reg=3.0)
        @test reg.a ≈ 4.0 atol = 1e-13
        @test reg.Delta_s ≈ 1.0 atol = 1e-13
        @test at(1.000001; R=1.0).survived
        @test !at(2.0; R=0.1).survived
    end

    # ------------------------------------------------------------------
    # 2. Exact LLL torus diagonalization of 1/3 quasihole (SaddleED)
    # ------------------------------------------------------------------
    @testset "SaddleED" begin
        # Exact 3-fold degenerate zero mode of Haldane V_1 at nu = 1/3 (N = 3, N_phi = 9)
        terms9 = torus_v1_table(9; V1 = 1.0)
        st9, id9 = build_basis_full(3, 9)
        H9 = build_interaction_matrix(st9, id9, terms9)
        @test norm(H9 - H9') < 1e-13
        ev9 = sort(eigvals(Symmetric(Matrix(H9))))
        @test maximum(abs.(ev9[1:3])) < 1e-11
        @test ev9[4] > 0.1

        # Exact 13-fold degenerate zero mode for 1 Laughlin quasihole (N = 4, N_phi = 13)
        mf_v1 = single_qh_manifold(4; interaction = :v1)
        @test maximum(abs.(mf_v1.E0)) < 1e-11
        @test mf_v1.gap > 0.1

        # Exact effective magnetic flux ratio alpha* = 3 / N_phi (l_B* = sqrt(3) l_B)
        # checked via phase step of <K_y | rho_{(1,0)} | K_y> for BOTH V_1 and full Coulomb!
        ff_v1 = quasihole_form_factor(mf_v1, [1])
        ps_v1 = ff_v1[1].phase_step_over_2pi
        @test min(abs(ps_v1 - 3.0 / 13.0), abs(ps_v1 - 10.0 / 13.0)) < 1e-10
        # Exact total particle number <rho_{0,0}> = N
        R00 = build_rhoq_matrix(mf_v1.bases[1], mf_v1.bases[1], mf_v1.idxs[1], 13, 0, 0)
        @test real(dot(mf_v1.vecs[1], R00 * mf_v1.vecs[1])) ≈ 4.0 atol = 1e-12
        # Exact 90-deg square-torus isotropy: |<ky|rho_{(1,0)}|ky>| == |<ky+1|rho_{(0,1)}|ky>|
        R01 = build_rhoq_matrix(mf_v1.bases[2], mf_v1.bases[1], mf_v1.idxs[2], 13, 0, 1)
        @test abs(dot(mf_v1.vecs[2], R01 * mf_v1.vecs[1])) ≈ ff_v1[1].abs_rho atol = 1e-11
        # Finite-torus projected electron-density amplitude at the first mode.
        @test ff_v1[1].F_qh > 1.25
        @test ff_v1[1].F_qh > ff_v1[1].F_star_gauss

        mf_c = single_qh_manifold(4; interaction = :coulomb)
        @test maximum(mf_c.E0) - minimum(mf_c.E0) < 1e-11 # exact translation degeneracy
        ff_c = quasihole_form_factor(mf_c, [1])
        ps_c = ff_c[1].phase_step_over_2pi
        @test min(abs(ps_c - 3.0 / 13.0), abs(ps_c - 10.0 / 13.0)) < 1e-10

        # First-order perturbative agreement between full interacting H and projected 1-QH Harper
        cmp = compare_saddle_spectra(4, [1e-4]; interaction = :coulomb)
        @test 0.999 < cmp[1].min_projector_weight <= cmp[1].mean_projector_weight <= 1 + 1e-12
        @test cmp[1].rel_rms_proj < 1e-3
        @test abs(cmp[1].bw_full / cmp[1].bw_proj - 1.0) < 1e-3

        # Exact classical limit of DHM (2011) Eq. (1): T_FH -> step => q^2 (e^{-Es/T} - e^{-Ds/T})
        g_cl = dhm_saddle_conductance(0.1, 0.4, 1.0, 1e-6; q_star = 1.0 / 3.0)
        @test g_cl ≈ (1.0 / 9.0) * (exp(-4.0) - exp(-10.0)) rtol = 1e-5
        # Large a/l_q -> Polyakov-Shklovskii universal limit Delta_i/Delta_s -> 1,
        # and finite upper-cutoff prefactor sigma0 / q^2 ~ 2 * exp(-pi^2 / (3 beta_i)) -> 2
        dhm_cl = dhm_arrhenius_inflection(5.0; n_es = 60, n_beta = 300)
        @test dhm_cl.Delta_i_over_Delta_s > 0.96
        @test 1.65 < dhm_cl.sigma0_over_q2 < 1.80
        dhm_ultra = dhm_arrhenius_inflection(15.0; n_es = 80, n_beta = 400)
        @test dhm_ultra.Delta_i_over_Delta_s > 0.995
        @test 1.88 < dhm_ultra.sigma0_over_q2 < 2.02
    end

    # ------------------------------------------------------------------
    # 3. Non-local nonlinear electrostatic screening (NonLocalScreening)
    # ------------------------------------------------------------------
    @testset "NonLocalScreening" begin
        cusps = [CuspState(1.0 / 3.0, 0.08, 1.0 / 3.0)]
        deltas = [0.08]
        T = 0.004
        # Exact derivative consistency f_cusp -> mu_cusp -> dmu_cusp
        h = 1e-8
        for nu in (0.15, 0.32, 1.0 / 3.0, 0.35, 0.6)
            fd_mu = (cusp_energy(nu + 1e-6, cusps, deltas, T) - cusp_energy(nu - 1e-6, cusps, deltas, T)) / (2e-6)
            @test fd_mu ≈ cusp_mu(nu, cusps, deltas, T) rtol = 1e-5 atol = 1e-10
            fd_dmu = (cusp_mu(nu + h, cusps, deltas, T) - cusp_mu(nu - h, cusps, deltas, T)) / (2 * h)
            @test fd_dmu ≈ cusp_dmu(nu, cusps, deltas, T) rtol = 1e-5 atol = 1e-6
        end
        # Exact activated inverse compressibility at nu_*
        q = 1.0 / 3.0
        @test cusp_dmu(1.0 / 3.0, cusps, deltas, T) ≈ (T / (2 * q^3)) * (exp(0.08 / (2 * T)) - 1.0) rtol = 1e-12
        # Exact asymptotic jump Delta_mu = Delta_s / q_* = 0.24
        @test cusp_mu(10.0, cusps, deltas, T) - cusp_mu(-10.0, cusps, deltas, T) ≈ 0.24 atol = 1e-4
        # Overflow safety at Delta_s / (2 T) = 500
        @test isfinite(cusp_mu(0.34, cusps, deltas, 0.08 / 1000.0))
        @test cusp_mu(0.5, cusps, deltas, 0.08 / 1000.0) ≈ 0.12 atol = 1e-3
        # Exact proximal optimality
        for w in (0.2, 0.33, 0.333333, 0.35, 0.5)
            z = cusp_prox(w, 1.5, cusps, deltas, T)
            @test abs(cusp_mu(z, cusps, deltas, T) + 1.5 * (z - w)) < 1e-11
        end

        # UV instability detection for naive local Thomas-Fermi with negative compressibility
        p_bad = ScreeningParams(T = 0.005, c_xc = -0.5, l_xc = 0.0)
        kmin_bad, _ = min_kernel_eigenvalue(64, 64, 64.0, 64.0, p_bad)
        @test kmin_bad < 0.0
        @test_throws ErrorException solve_screening_2d(zeros(16, 16), 16.0, 16.0, 1.0 / 3.0, cusps, p_bad)
        # Non-local regularization stabilizes all q while keeping exact q -> 0 negative compressibility
        p_ok = ScreeningParams(T = 0.005, c_xc = -0.5, l_xc = 1.5)
        kmin_ok, _ = min_kernel_eigenvalue(64, 64, 64.0, 64.0, p_ok)
        @test kmin_ok > 0.0
        K_ok, _, Q_ok = build_kernel_2d(64, 64, 640.0, 640.0, p_ok)
        @test (K_ok[2, 1] - 1.0 / Q_ok[2, 1]) ≈ -0.5 atol = 1e-3

        # Exact linear response (zero cusps)
        Nx, Ny = 32, 32; Lx, Ly = 64.0, 64.0
        V_lin = [0.05 * cos(2 * pi * (i - 1) / Nx) + 0.03 * sin(4 * pi * (j - 1) / Ny) for i in 1:Nx, j in 1:Ny]
        r_lin = solve_screening_2d(V_lin, Lx, Ly, 0.4, CuspState[], p_ok)
        @test maximum(abs.(r_lin.V_tot .- r_lin.mu)) < 1e-13

        # Embedded straight-strip limit, Pikus–Efros (1993) and Efros (1999).
        # Choose nu_0(x) = nu_* + A sin(2 pi x / L) so g_nu = 2 pi A / L at x = 0, L/2.
        N1 = 1024; L1 = 400.0; nu_star = 1.0 / 3.0; A_nu = 0.20
        q1 = 2.0 * pi / L1
        # In pure 2D Coulomb (K(q) = 1/q), V_dis(x) = -(A_nu / q1) sin(q1 x) produces exact nu_0(x)!
        xs = [(i - 1) * (L1 / N1) for i in 1:N1]
        V1 = [-(A_nu / q1) * sin(q1 * x) for x in xs]
        dmu = 0.12 # Delta_h = 0.04, q_star = 1/3 -> Delta_mu = 0.12 E_C
        g_nu = q1 * A_nu
        a_exact = csg_half_width(dmu, g_nu) # sqrt(2 * 0.12 / (pi * g_nu)) ~ 4.93 l_B << L1/2 = 200 l_B!
        p_csg = ScreeningParams(T = 0.0)
        r1 = solve_screening_1d(V1, L1, nu_star, [CuspState(nu_star, 0.04, 1.0 / 3.0)], p_csg; maxiter = 1000, tol = 1e-7)
        # Two identical strips in [0, L1): measure average half-width
        incomp_len = count(abs.(r1.z .- nu_star) .< 1e-4) * (L1 / N1)
        a_meas = incomp_len / 4.0 # 2 strips * full width 2a = 4a
        @test r1.converged && max(r1.primal_res, r1.dual_res) < 1e-7
        @test abs(a_meas - a_exact) / a_exact < 0.011

        # Exact saddle-point extractor on V(x,y) = V0 (cos(2 pi x/L) - cos(2 pi y/L))
        Ns = 64; Ls = 32.0; V0 = 0.15
        V_har = [V0 * (cos(2 * pi * (i - 1) / Ns) - cos(2 * pi * (j - 1) / Ns)) for i in 1:Ns, j in 1:Ns]
        sads = extract_saddles(V_har, Ls, Ls)
        @test length(sads) == 2
        U_exact = 0.5 * V0 * (2.0 * pi / Ls)^2
        for s in sads
            @test abs(s.V_s) < 1e-10
            @test s.Ux ≈ U_exact rtol = 0.01
            @test s.Uy ≈ U_exact rtol = 0.01
            @test s.E_tun_el ≈ U_exact rtol = 0.01
        end
    end

    # ------------------------------------------------------------------
    # 4. Buettiker-Dephased Chiral Saddle Network (DephasedNetwork)
    # ------------------------------------------------------------------
    @testset "DephasedNetwork" begin
        # Exact uniform periodic incoherent (p = 1) conductivity & semicircle identity
        for T in (0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0)
            s = solve_periodic_incoherent(fill(T, 8, 8))
            sxx_ex, sxy_ex = exact_uniform_sigma(T)
            @test s.sxx ≈ sxx_ex atol = 1e-10
            @test s.syy ≈ sxx_ex atol = 1e-10
            @test s.sxy ≈ sxy_ex atol = 1e-10
            @test s.syx ≈ -sxy_ex atol = 1e-10
            # Exact Ruzin-Feng semicircle (ruzin-1995 Eq. 1)
            @test s.sxx^2 + (s.sxy + 0.5)^2 ≈ 0.25 atol = 1e-10
        end

        # Exact modular CF-to-electron composition (2k = 2)
        # (i) Exact Pythagorean midpoint (1/2, -3/2) -> (1/34, -13/34)
        sxx_m, sxy_m = cf_to_electron_sigma(0.5, -1.5, 2)
        @test sxx_m ≈ 1.0 / 34.0 atol = 1e-15
        @test sxy_m ≈ -13.0 / 34.0 atol = 1e-15
        # (ii) Entire IQHE semicircle (0,-1)->(0,-2) maps onto FQHE semicircle (0,-1/3)->(0,-2/5)
        for phi in range(0.05, pi - 0.05; length = 15)
            sxx_cf = 0.5 * sin(phi)
            sxy_cf = -1.5 + 0.5 * cos(phi)
            sxx_e, sxy_e = cf_to_electron_sigma(sxx_cf, sxy_cf, 2)
            @test sxx_e^2 + (sxy_e + 11.0 / 30.0)^2 ≈ (1.0 / 30.0)^2 atol = 1e-14
        end
        # (iii) Linear coefficient of the modular map at integer CF filling
        eps = 1e-6
        for (p, q_star) in ((1, 1 / 3), (2, 1 / 5), (3, 1 / 7), (4, 1 / 9), (-1, 1.0), (-2, 1 / 3), (-3, 1 / 5))
            sxx_e, sxy_e = cf_to_electron_sigma(eps, -Float64(p), 2)
            nu_ex = p / (2 * p + 1)
            @test sxy_e ≈ -nu_ex atol = 1e-10
            @test sxx_e / eps ≈ q_star^2 rtol = 1e-6
        end

        # Finite-disorder sanity check on one periodic network (p = 1)
        rng = MersenneTwister(123)
        x_dis = 1.5 .* randn(rng, 20, 20)
        x_dis .-= mean(x_dis)
        T_dis = 1.0 ./ (1.0 .+ exp.(-x_dis))
        sd = solve_periodic_incoherent(T_dis)
        # Radial deviation of this realization from the semicircle
        @test abs(sqrt(sd.sxx^2 + (sd.sxy + 0.5)^2) - 0.5) < 0.03

        # Multi-terminal open Hall-bar BD-CSN exact properties for p in {0, 0.35, 1.0}
        T_rand = 0.15 .+ 0.7 .* rand(MersenneTwister(7), 6, 6)
        ph = 2.0 * pi .* rand(MersenneTwister(9), 2 * 6 * 6 - 12)
        for p in (0.0, 0.35, 1.0)
            r_fwd = solve_hallbar_bdcsn(T_rand, p; phases = ph, n_terminals = 4, check_unitarity = true)
            r_rev = solve_hallbar_bdcsn(T_rand, p; phases = ph, n_terminals = 4, reverse_B = true)
            @test r_fwd.unitarity_err < 1e-12
            # Kirchhoff current conservation & gauge invariance
            @test maximum(abs.(sum(r_fwd.G_term; dims = 1))) < 1e-11
            @test maximum(abs.(sum(r_fwd.G_term; dims = 2))) < 1e-11
            # Exact Onsager-Casimir reciprocity G(-B) = G(+B)^T
            @test maximum(abs.(r_rev.G_term - transpose(r_fwd.G_term))) < 1e-11
        end

        # Continuity p -> 0+ and p -> 1-, plus phase independence at p = 1
        g0 = solve_hallbar_bdcsn(T_rand, 0.0; phases = ph).G_term
        g_tiny = solve_hallbar_bdcsn(T_rand, 1e-9; phases = ph).G_term
        @test maximum(abs.(g0 - g_tiny)) < 1e-6
        g1a = solve_hallbar_bdcsn(T_rand, 1.0; phases = ph).G_term
        g1b = solve_hallbar_bdcsn(T_rand, 1.0; phases = ph .+ 1.2345).G_term
        g_near1 = solve_hallbar_bdcsn(T_rand, 1.0 - 1e-9; phases = ph).G_term
        @test maximum(abs.(g1a - g1b)) < 1e-12
        @test maximum(abs.(g1a - g_near1)) < 1e-6

        # Exact quantized 6-terminal Hall plateau at T = 1 for all p in [0, 1]
        for p in (0.0, 0.4, 1.0)
            res6 = solve_hallbar_bdcsn(ones(12, 6), p; seed = 5, n_terminals = 6)
            @test maximum(abs.(sum(res6.G_term; dims = 1))) < 1e-11
            @test maximum(abs.(sum(res6.G_term; dims = 2))) < 1e-11
            ft = four_terminal_resistances(res6.G_term)
            @test ft.R_xy ≈ +1.0 atol = 1e-10
            @test abs(ft.R_xx) < 1e-10
            @test ft.R_2t ≈ +1.0 atol = 1e-10
        end

        # Exact insulator at T = 0 (all off-diagonal transmissions vanish)
        res0 = solve_hallbar_bdcsn(zeros(6, 6), 0.3; seed = 2, n_terminals = 4)
        @test maximum(abs.(res0.G_term)) < 1e-11

        # Transfer matrix exact unimodularity |det T| = 1 (sum of all Lyapunov exponents = 0)
        # and finite-time symplectic pairing gamma_M + gamma_{M+1} -> 0
        tm = cc_transfer_matrix_xi(6, 0.0, 400; seed = 11)
        @test tm.det_err < 1e-9
        @test tm.pair_err < 0.02
        @test 0.8 < tm.Lambda_M < 1.8
    end

end
