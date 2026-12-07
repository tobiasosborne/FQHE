using Test
using LinearAlgebra
using Random
using Statistics
using TOML

include(joinpath(@__DIR__, "..", "..", "src", "tr-local", "tr-local.jl"))
using .TrLocal

@testset "tr-local" begin

    @testset "1. Dictionary sign conventions & tensor algebra" begin
        # Exact CODATA 2018 / 2019 SI von Klitzing constant
        @test isapprox(R_K, 25812.8074593045; rtol=1e-12)
        @test isapprox(R_K * G_K, 1.0; rtol=1e-15)

        # Bernoulli function identities and overflow safety
        for x in (-1e4, -750.0, -50.0, -1.0, -1e-6, 0.0, 1e-6, 1.0, 50.0, 750.0, 1e4)
            @test bernoulli(x) >= 0.0
            @test isfinite(bernoulli(x))
            if abs(x) < 1e3
                @test isapprox(bernoulli(-x) - bernoulli(x), x; atol=1e-13, rtol=1e-13)
            end
        end
        @test sg_coeff(0.0, -2.5) == 2.5
        @test sg_coeff(0.0, +2.5) == 0.0
        @test isapprox(sg_coeff(1e-15, -1.0), 1.0; rtol=1e-14)
        @test sg_coeff(1e-15, +1.0) == 0.0

        # Isotropic inversion: rho_xy = +h/(nu e^2) > 0 <=> sigma_xy = -nu e^2/h < 0 (B > 0)
        rxx0 = fill(0.03, 3, 2); rxy0 = fill(3.0, 3, 2) # near nu = 1/3 in R_K
        cf = from_resistivity(rxx0, rxy0; units=:e2_h)
        @test cf.sxy[1, 1] < 0.0
        @test isapprox(cf.sxx[1, 1], 0.03 / (0.03^2 + 3.0^2); rtol=1e-15)
        @test isapprox(cf.sxy[1, 1], -3.0 / (0.03^2 + 3.0^2); rtol=1e-15)
        @test cf.syx == -cf.sxy
        rxx_b, ryy_b, rxy_b, ryx_b = invert_tensor_field(cf.sxx, cf.syy, cf.sxy, cf.syx)
        @test isapprox(rxx_b, rxx0; rtol=1e-14)
        @test isapprox(rxy_b, rxy0; rtol=1e-14)
        @test isapprox(ryx_b, -rxy0; rtol=1e-14)

        # Unit conversion
        cf_si = convert_units(cf, :siemens)
        @test cf_si.units === :siemens
        @test isapprox(cf_si.sxy[1, 1], cf.sxy[1, 1] / R_K; rtol=1e-15)
        @test isapprox(convert_units(cf_si, :e2_h).sxy[1, 1], cf.sxy[1, 1]; rtol=1e-15)

        # Non-passive tensor rejected
        bad = homogeneous_field(2, 2, -0.1, -1.0)
        @test_throws ArgumentError validate_passive(bad)
    end

    @testset "2. Homogeneous Hall bar — exact R_xx = rho_xx L/W, R_xy = rho_xy" begin
        # (a) Geometry & aspect-ratio independence with uniform current injection up to beta = 1e8
        for (Lx, Ly, Nx, Ny, x1, x2) in ((1.0, 1.0, 10, 10, 0.2, 0.8),
                                          (5.0, 1.3, 25, 13, 1.0, 3.6),
                                          (2.4, 3.0, 12, 18, 0.6, 1.8))
            L = x2 - x1
            for beta in (0.0, 1.0, -5.0, 100.0, 1e4, 1e8)
                rxx = 1.0 / hypot(1.0, beta)
                rxy = beta / hypot(1.0, beta)
                cf = from_resistivity(fill(rxx, Nx, Ny), fill(rxy, Nx, Ny); Lx=Lx, Ly=Ly)
                rd = solve_hallbar(cf; x1=x1, x2=x2, formulation=:dual, scheme=:sg,
                                   contact_bc=:uniform_current)
                @test isapprox(rd.Rxx_bot, rxx * L / Ly; rtol=1e-11, atol=1e-13)
                @test isapprox(rd.Rxx_top, rxx * L / Ly; rtol=1e-11, atol=1e-13)
                @test isapprox(rd.Rxy,     rxy;          rtol=1e-12, atol=1e-13)
                @test rd.kvl_residual < 1e-12
                if abs(beta) <= 1e4
                    rp = solve_hallbar(cf; x1=x1, x2=x2, formulation=:primal, scheme=:central,
                                       contact_bc=:uniform_current)
                    # Primal central FVM has condition number O(beta^2); at beta=1e4 roundoff is ~1e-8
                    @test isapprox(rp.Rxx_bot, rxx * L / Ly; rtol=1e-7, atol=1e-12)
                    @test isapprox(rp.Rxy,     rxy;          rtol=1e-10, atol=1e-12)
                end
            end
        end

        # (b) Equipotential current contacts (contact effect decays as exp(-pi*d/W))
        # Probe margin d = 4.0*W => exp(-4*pi) ≈ 3.5e-6
        Lx, Ly = 10.0, 1.0
        for beta in (0.0, 1.0, 10.0, 100.0, 1e4, 1e8)
            rxx = 1.0 / hypot(1.0, beta)
            rxy = beta / hypot(1.0, beta)
            cf = from_resistivity(fill(rxx, 100, 10), fill(rxy, 100, 10); Lx=Lx, Ly=Ly)
            rd = solve_hallbar(cf; x1=4.0, x2=6.0, formulation=:dual, scheme=:sg,
                               contact_bc=:equipotential, compute_current=true)
            ex_rxx = rxx * 2.0 / Ly
            @test isapprox(rd.Rxx_bot, ex_rxx; rtol=2e-6, atol=1e-14)
            @test isapprox(rd.Rxx_top, ex_rxx; rtol=2e-6, atol=1e-14)
            @test isapprox(rd.Rxy,     rxy;    rtol=2e-6, atol=1e-14)
            @test rd.kvl_residual < 1e-13
            @test rd.I_conservation_rel < 1e-13
            # Verify midpoint integrated current equals I_total
            @test isapprox(sum(rd.jx[50, :]) * (Ly / 10), rd.I_total; rtol=1e-13)
        end

        # (c) Strictly dissipationless quantised plateau (sigma_xx == 0, beta = Inf)
        for nu in (1.0, 1.0 / 3.0, 2.0 / 5.0)
            for sgn in (+1, -1)
                cf = homogeneous_field(24, 8, 0.0, -sgn * nu; Lx=6.0, Ly=1.0)
                rd = solve_hallbar(cf; x1=1.5, x2=4.5, formulation=:dual, scheme=:sg,
                                   contact_bc=:equipotential)
                @test abs(rd.Rxx_bot) < 1e-14
                @test abs(rd.Rxx_top) < 1e-14
                @test isapprox(rd.Rxy, sgn / nu; rtol=1e-14)
                @test isapprox(rd.R2t, 1.0 / nu; rtol=1e-14)
                @test rd.n_harmonic_filled > 0
                # Rendell-Girvin corner hot spots: for B > 0 drop occurs at (0,0) and (Lx,W)
                if sgn == +1
                    @test isapprox(rd.phi_bot[1] - rd.phi_bot[2], 1.0 / nu; rtol=1e-13)
                    @test abs(rd.phi_top[1] - rd.phi_top[2]) < 1e-14
                    @test isapprox(rd.phi_top[end-1] - rd.phi_top[end], 1.0 / nu; rtol=1e-13)
                else
                    @test abs(rd.phi_bot[1] - rd.phi_bot[2]) < 1e-14
                    @test isapprox(rd.phi_top[1] - rd.phi_top[2], 1.0 / nu; rtol=1e-13)
                end
            end
        end

        # (d) Strictly incompressible strip & puddle (sxx == 0) inside a dissipative Hall bar
        Nx, Ny = 40, 12
        sxx = fill(0.08, Nx, Ny); sxy = fill(-0.5, Nx, Ny)
        sxx[15:26, :] .= 0.0; sxy[15:26, :] .= -1.0 / 3.0 # spanning incompressible nu=1/3 strip
        cf_strip = isotropic_field(sxx, sxy; Lx=8.0, Ly=1.0)
        rs = solve_hallbar(cf_strip; x1=3.2, x2=4.8, formulation=:dual, scheme=:sg)
        @test abs(rs.Rxx_bot) < 1e-13
        @test abs(rs.Rxx_top) < 1e-13
        @test isapprox(rs.Rxy, 3.0; rtol=1e-13)

        # Isolated strictly incompressible puddle (sxx == 0) in interior
        sxx2 = fill(0.05, Nx, Ny); sxy2 = fill(-0.6, Nx, Ny)
        sxx2[16:24, 4:9] .= 0.0; sxy2[16:24, 4:9] .= -1.0 / 3.0
        cf_pud = isotropic_field(sxx2, sxy2; Lx=8.0, Ly=1.0)
        rp_pud = solve_hallbar(cf_pud; x1=2.0, x2=6.0, formulation=:primal, scheme=:sg)
        rd_pud = solve_hallbar(cf_pud; x1=2.0, x2=6.0, formulation=:dual, scheme=:sg)
        @test rp_pud.n_harmonic_filled > 0 && rd_pud.n_harmonic_filled > 0
        # Coarse 40x12 bar with sharp sxx=0 rectangle: primal/dual agree within ~3.5%
        @test isapprox(rp_pud.Rxy, rd_pud.Rxy; rtol=0.04)
        @test rp_pud.I_conservation_rel < 1e-13

        # Vacuum hole (sxx == sxy == 0) solved with :auto -> :primal
        sxx_h = fill(0.1, 30, 12); sxy_h = fill(-1.0, 30, 12)
        sxx_h[13:17, 5:8] .= 0.0; sxy_h[13:17, 5:8] .= 0.0
        cf_hole = isotropic_field(sxx_h, sxy_h; Lx=6.0, Ly=1.0)
        rh = solve_hallbar(cf_hole; x1=1.5, x2=4.5, formulation=:auto, compute_current=true)
        @test rh.formulation === :primal
        @test rh.I_conservation_rel < 1e-13
        @test maximum(abs, rh.jx[13:17, 5:8]) == 0.0

        # (e) Onsager reciprocity & reflection symmetry on an inhomogeneous Hall bar
        rng = MersenneTwister(7)
        noise = 0.25 .* randn(rng, 24, 10)
        cf_inh = isotropic_field(0.1 .* exp.(noise), -(0.6 .+ 0.2 .* noise); Lx=4.8, Ly=1.0)
        r_pos = solve_hallbar(cf_inh; x1=1.2, x2=3.6, formulation=:dual)
        r_neg = solve_hallbar(reverse_field(cf_inh); x1=1.2, x2=3.6, formulation=:dual)
        @test isapprox(r_pos.R2t, r_neg.R2t; rtol=1e-12)

        # y-symmetric bar: B -> -B swaps top and bottom Rxx and flips Rxy
        noise_sym = 0.5 .* (noise .+ reverse(noise; dims=2))
        cf_sym = isotropic_field(0.1 .* exp.(noise_sym), -(0.6 .+ 0.2 .* noise_sym); Lx=4.8, Ly=1.0)
        sp_p = solve_hallbar(cf_sym; x1=1.2, x2=3.6, formulation=:dual)
        sp_m = solve_hallbar(reverse_field(cf_sym); x1=1.2, x2=3.6, formulation=:dual)
        @test isapprox(sp_p.Rxx_bot, sp_m.Rxx_top; rtol=1e-12)
        @test isapprox(sp_p.Rxx_top, sp_m.Rxx_bot; rtol=1e-12)
        @test isapprox(sp_p.Rxy,    -sp_m.Rxy;     rtol=1e-12)

        # (f) Finite-width floating equipotential voltage probes (:primal)
        cf_fl = homogeneous_field(60, 12, 0.2, -1.0; Lx=6.0, Ly=1.0)
        rxx_ex = 0.2 / (0.2^2 + 1.0^2) * 2.0 / 1.0
        rxy_ex = 1.0 / (0.2^2 + 1.0^2)
        # Single-node (point) floating probes match exact homogeneous resistances to machine precision
        pt_probes = [FloatingProbe(2.0, 2.0, :bottom), FloatingProbe(4.0, 4.0, :bottom),
                     FloatingProbe(3.0, 3.0, :top),    FloatingProbe(3.0, 3.0, :bottom)]
        rpt = solve_hallbar(cf_fl; x1=2.0, x2=4.0, formulation=:primal, scheme=:central,
                            contact_bc=:uniform_current, floating_probes=pt_probes)
        @test isapprox((rpt.floating_voltages[1] - rpt.floating_voltages[2]) / rpt.I_total, rxx_ex; rtol=1e-11)
        @test isapprox((rpt.floating_voltages[3] - rpt.floating_voltages[4]) / rpt.I_total, rxy_ex; rtol=1e-11)
        # Finite-width (0.2 W) equipotential probe induces physical ~3.7% Hall shorting
        probes = [FloatingProbe(1.9, 2.1, :bottom), FloatingProbe(3.9, 4.1, :bottom),
                  FloatingProbe(2.9, 3.1, :top),    FloatingProbe(2.9, 3.1, :bottom)]
        rfl = solve_hallbar(cf_fl; x1=2.0, x2=4.0, formulation=:primal, scheme=:central,
                            contact_bc=:uniform_current, floating_probes=probes)
        @test length(rfl.floating_voltages) == 4
        rxx_fl = (rfl.floating_voltages[1] - rfl.floating_voltages[2]) / rfl.I_total
        rxy_fl = (rfl.floating_voltages[3] - rfl.floating_voltages[4]) / rfl.I_total
        @test isapprox(rxx_fl, rxx_ex; rtol=0.05)
        @test isapprox(rxy_fl, rxy_ex; rtol=0.05) && rxy_fl < rxy_ex
    end

    @testset "3. Exact 1D stratified (layered) medium" begin
        # Layers parallel to y (varying along x), fraction c = 0.4 phase 1, 0.6 phase 2
        Nx, Ny = 20, 6
        s1, h1 = 0.4, -1.2
        s2, h2 = 0.1, -0.3
        c = 0.4
        n1 = round(Int, c * Nx)
        sxx = [i <= n1 ? s1 : s2 for i in 1:Nx, j in 1:Ny]
        sxy = [i <= n1 ? h1 : h2 for i in 1:Nx, j in 1:Ny]
        cf = isotropic_field(sxx, sxy)
        # Exact 1D homogenisation (continuous jx, Ey):
        # Ex = (jx - sxy Ey)/sxx => <Ex> = <1/sxx> jx - <sxy/sxx> Ey
        # jy = -sxy Ex + sxx Ey  => <jy> = -<sxy/sxx> jx + <sxx + sxy^2/sxx> Ey
        a_inv = c / s1 + (1 - c) / s2
        a_hs  = c * (h1 / s1) + (1 - c) * (h2 / s2)
        a_det = c * (s1 + h1^2 / s1) + (1 - c) * (s2 + h2^2 / s2)
        sxx_ex = 1.0 / a_inv
        sxy_ex = a_hs / a_inv
        syx_ex = -a_hs / a_inv
        syy_ex = a_det - a_hs^2 / a_inv
        Se = [sxx_ex sxy_ex; syx_ex syy_ex]

        # Note: across sharp x-interface with jx constant, check convergence of both primal & dual;
        # at B = 0, primal gives exact arithmetic along y (syy) and converges in x (dual exact across x!).
        rp_b0 = solve_periodic(isotropic_field(sxx, zeros(Nx, Ny)); formulation=:primal)
        rd_b0 = solve_periodic(isotropic_field(sxx, zeros(Nx, Ny)); formulation=:dual)
        @test isapprox(rp_b0.sigma_eff[2, 2], c * s1 + (1 - c) * s2; rtol=1e-13)
        @test isapprox(rd_b0.sigma_eff[1, 1], 1.0 / a_inv;           rtol=1e-13)
        @test isapprox(rd_b0.sigma_eff[2, 2], c * s1 + (1 - c) * s2; rtol=1e-13)

        # At B != 0 with refined layers (Nx = 100), both primal and dual match exact Se
        Nx2 = 100; n1_2 = 40
        cf2 = isotropic_field([i <= n1_2 ? s1 : s2 for i in 1:Nx2, j in 1:4],
                              [i <= n1_2 ? h1 : h2 for i in 1:Nx2, j in 1:4])
        # Central FVM reproduces exact 1D stratified magnetotransport tensor Se (dual is exact to ~1e-14!)
        rc_p = solve_periodic(cf2; formulation=:primal, scheme=:central)
        rc_d = solve_periodic(cf2; formulation=:dual,   scheme=:central)
        @test isapprox(rc_p.sigma_eff, Se; rtol=0.05)
        @test isapprox(rc_d.sigma_eff, Se; rtol=1e-12)
    end

    @testset "4. Dykhne (1971a) zero-field exact duality" begin
        # (a) Chessboard: exact Eq. (9) sigma_eff = sqrt(s1 * s2)
        for (s1, s2) in ((1.0, 4.0), (1.0, 25.0), (0.1, 10.0))
            ex = dykhne_zero_field(s1, s2)
            m = 16
            sxx = [isodd(fld(i - 1, m) + fld(j - 1, m)) ? s2 : s1 for i in 1:2m, j in 1:2m]
            cf = isotropic_field(sxx, zeros(2m, 2m))
            chk = solve_periodic_dual_check(cf)
            # Complementary variational bounds: dual <= exact <= primal
            @test chk.dual.sigma_xx <= ex * (1 + 1e-12)
            @test chk.primal.sigma_xx >= ex * (1 - 1e-12)
            # Exact discrete geometric duality of primal & dual 5-pt lattices!
            @test isapprox(sqrt(chk.primal.sigma_xx * chk.dual.sigma_xx), ex; rtol=1e-12)
            @test chk.primal.anisotropy < 1e-13
            @test abs(chk.primal.sigma_xy) < 1e-14
        end

        # (b) Random isotropic 50/50 two-phase medium & complementary c vs 1-c (Dykhne 1971a Sec. 6)
        g = synthetic_gaussian_field(64, 64; Lx=1.0, Ly=1.0, corr_len=0.06, seed=101)
        s1, s2 = 1.0, 9.0
        ex = dykhne_zero_field(s1, s2)
        for q in (0.5, 0.3)
            thr = quantile(vec(g), q)
            s_a = ifelse.(g .<= thr, s1, s2)
            s_b = ifelse.(g .<= thr, s2, s1) # exact phase-exchanged complement (1 - q)
            ra_p = solve_periodic(isotropic_field(s_a, zeros(64, 64)); formulation=:primal)
            rb_d = solve_periodic(isotropic_field(s_b, zeros(64, 64)); formulation=:dual)
            # Keller-Dykhne complementary relation is a TENSOR relation between the
            # two individual (generally anisotropic) boxes; the scalar product
            # sigma_p(A) * sigma_d(B) = s1 * s2 tested here is exact only under
            # macroscopic isotropy (as in the C4 chessboard above). For this finite
            # random box it is therefore an approximate (1%) statement.
            @test isapprox(ra_p.sigma_xx * rb_d.sigma_xx, s1 * s2; rtol=1e-2)
            if q == 0.5
                @test isapprox(0.5 * (ra_p.sigma_xx + rb_d.sigma_xx), ex; rtol=0.04)
            end
        end

        # (c) Smooth log-symmetric field: Dykhne (1971a) Eq. (13) sigma_eff = exp(<ln sigma>)
        N = 48
        h = [0.9 * (sin(2π * i / N) + cos(2π * j / N)) for i in 1:N, j in 1:N]
        cf_ln = isotropic_field(2.5 .* exp.(h), zeros(N, N))
        chk_ln = solve_periodic_dual_check(cf_ln)
        @test isapprox(chk_ln.primal.sigma_xx, 2.5; rtol=5e-4)
        @test isapprox(chk_ln.dual.sigma_xx,   2.5; rtol=5e-4)
        @test isapprox(sqrt(chk_ln.primal.sigma_xx * chk_ln.dual.sigma_xx), 2.5; rtol=1e-12)

        # (d) 2D polycrystal (anisotropic rotated tensor, Dykhne 1971a Sec. 7): sigma_eff = sqrt(det sigma)
        lam1, lam2 = 1.0, 9.0
        ex_poly = sqrt(lam1 * lam2)
        m = 12
        sxx_p = Matrix{Float64}(undef, 2m, 2m); syy_p = Matrix{Float64}(undef, 2m, 2m)
        sxy_p = Matrix{Float64}(undef, 2m, 2m)
        for j in 1:2m, i in 1:2m
            th = isodd(fld(i - 1, m) + fld(j - 1, m)) ? π / 3 : π / 3 + π / 2
            c0, s0 = cos(th), sin(th)
            sxx_p[i, j] = lam1 * c0^2 + lam2 * s0^2
            syy_p[i, j] = lam1 * s0^2 + lam2 * c0^2
            sxy_p[i, j] = (lam1 - lam2) * c0 * s0
        end
        cf_poly = ConductivityField(sxx_p, syy_p, sxy_p, copy(sxy_p))
        rp_poly = solve_periodic(cf_poly; formulation=:primal)
        rd_poly = solve_periodic(cf_poly; formulation=:dual)
        @test isapprox(0.5 * (rp_poly.sigma_xx + rd_poly.sigma_xx), ex_poly; rtol=0.02)
    end

    @testset "5. Dykhne (1971b) exact two-phase magnetotransport & Möbius duality" begin
        # (a) Algebraic equivalence of Dykhne (1971b) Eqs. (22)-(23), (29)-(30) and DR Eq. (IT.2)
        for (sig1, sig2, beta) in ((1.0, 4.0, 0.5), (1.0, 9.0, 5.0), (0.3, 2.7, 50.0))
            d1 = dykhne_magneto_const_beta(sig1, sig2, beta)
            s1, h1 = sig1 / (1 + beta^2), -sig1 * beta / (1 + beta^2)
            s2, h2 = sig2 / (1 + beta^2), -sig2 * beta / (1 + beta^2)
            d2 = dykhne_ruzin_fixed_point(s1, h1, s2, h2)
            @test isapprox(d1.sxx, d2.sxx; rtol=1e-14)
            @test isapprox(d1.sxy, d2.sxy; rtol=1e-14)
            # Dykhne (1971b) Eq. (21): sig_e / beta_e = <sig> / beta
            @test isapprox(d1.sig_e / d1.beta_e, 0.5 * (sig1 + sig2) / beta; rtol=1e-14)
        end
        for (sig, b1, b2) in ((2.0, 1.0, 5.0), (0.5, 2.0, 20.0), (1.0, -3.0, 3.0))
            d1 = dykhne_magneto_const_sigma(sig, b1, b2)
            s1, h1 = sig / (1 + b1^2), -sig * b1 / (1 + b1^2)
            s2, h2 = sig / (1 + b2^2), -sig * b2 / (1 + b2^2)
            d2 = dykhne_ruzin_fixed_point(s1, h1, s2, h2)
            @test isapprox(d1.sxx, d2.sxx; rtol=1e-13)
            @test isapprox(d1.sxy, d2.sxy; rtol=1e-13)
        end

        # (b) Chessboard: const beta (Dykhne 1971b Eqs. 22-23) with primal/dual bracketing
        m = 16
        for beta in (1.0, 5.0)
            sig1, sig2 = 1.0, 4.0
            ex = dykhne_magneto_const_beta(sig1, sig2, beta)
            s1, h1 = sig1 / (1 + beta^2), -sig1 * beta / (1 + beta^2)
            s2, h2 = sig2 / (1 + beta^2), -sig2 * beta / (1 + beta^2)
            mask = [isodd(fld(i - 1, m) + fld(j - 1, m)) for i in 1:2m, j in 1:2m]
            cf = isotropic_field(ifelse.(mask, s2, s1), ifelse.(mask, h2, h1))
            chk = solve_periodic_dual_check(cf)
            @test chk.dual.sigma_xx < ex.sxx < chk.primal.sigma_xx
            @test isapprox(0.5 * (chk.primal.sigma_xx + chk.dual.sigma_xx), ex.sxx; rtol=0.02)
            @test isapprox(0.5 * (chk.primal.sigma_xy + chk.dual.sigma_xy), ex.sxy; rtol=0.03)
            # Both lie accurately on the exact finite-loss semicircle
            @test semicircle_rel_error(chk.primal.sigma_xx, chk.primal.sigma_xy, s1, h1, s2, h2) < 5e-3
            @test semicircle_rel_error(chk.dual.sigma_xx,   chk.dual.sigma_xy,   s1, h1, s2, h2) < 5e-3
        end

        # (c) Exact Möbius map check (Eq. IT.3): 2-phase Hall problem vs mapped zero-field scalar problem
        N = 48
        # Smooth C4-symmetric circle inclusion (no sharp 4-corner singularity!) at area fraction ~0.35
        mask_c = [hypot((i - 0.5) / N - 0.5, (j - 0.5) / N - 0.5) < 0.33 for i in 1:N, j in 1:N]
        s1, h1 = 0.15, -1.0
        s2, h2 = 0.08, -1.0 / 3.0
        mb = mobius_two_phase_scalar(s1, h1, s2, h2)
        @test mb.k1 > 0 && mb.k2 > 0
        cf_hall = isotropic_field(ifelse.(mask_c, s1, s2), ifelse.(mask_c, h1, h2))
        cf_scal = isotropic_field(ifelse.(mask_c, mb.k1, mb.k2), zeros(N, N))
        r_hall = solve_periodic_dual_check(cf_hall)
        r_scal = solve_periodic_dual_check(cf_scal)
        ref_mid = mb.invert(sqrt(r_scal.primal.sigma_xx * r_scal.dual.sigma_xx))
        @test isapprox(0.5 * (r_hall.primal.sigma_xx + r_hall.dual.sigma_xx), ref_mid.sxx; rtol=0.03)
        @test isapprox(0.5 * (r_hall.primal.sigma_xy + r_hall.dual.sigma_xy), ref_mid.sxy; rtol=0.015)

        # (d) Exact smooth self-dual log-normal magnetotransport (Simon-Halperin 1994 p. 8 / Dykhne 1971b Eq. 13)
        # rho_xy = r0 * exp(h), rho_xx = rt * exp(h) with h(x+L/2, y+L/2) = -h(x,y)
        # => rxx_eff^2 + rxy_eff^2 = r0^2 + rt^2 EXACTLY!
        N2 = 48; r0 = 5.0; rt = 0.05 # Hall angle beta = 100
        h2f = [0.6 * (sin(2π * i / N2) + cos(2π * j / N2)) for i in 1:N2, j in 1:N2]
        cf_sd = from_resistivity(rt .* exp.(h2f), r0 .* exp.(h2f))
        chk_sd = solve_periodic_dual_check(cf_sd)
        target_r = hypot(r0, rt)
        @test isapprox(hypot(chk_sd.primal.rho_xx, chk_sd.primal.rho_xy), target_r; rtol=5e-6)
        @test isapprox(hypot(chk_sd.dual.rho_xx,   chk_sd.dual.rho_xy),   target_r; rtol=5e-6)
    end

    @testset "6. Dykhne–Ruzin (1994) semicircle law & extreme Hall angle stability" begin
        # (a) Equal-loss chessboard nu=1 (-1) and nu=1/3 (-1/3) down to s = 1e-8
        h1, h2 = -1.0, -1.0 / 3.0
        for s in (1e-1, 1e-2, 1e-4, 1e-8)
            ex = dykhne_ruzin_fixed_point(s, h1, s, h2)
            m = 8
            mask = [isodd(fld(i - 1, m) + fld(j - 1, m)) for i in 1:2m, j in 1:2m]
            cf = isotropic_field(fill(s, 2m, 2m), ifelse.(mask, h2, h1))
            rp = solve_periodic(cf; formulation=:primal, scheme=:sg)
            rd = solve_periodic(cf; formulation=:dual,   scheme=:sg)
            @test isapprox(rp.sigma_xx, ex.sxx; rtol=0.015)
            @test isapprox(rp.sigma_xy, ex.sxy; rtol=1e-12)
            # Full-tensor (point) error against the exact Dykhne fixed point, not
            # only the radial semicircle distance: primal SG is accurate, while
            # dual SG stays on the semicircle radially but its point error is
            # large as s -> 0 (mesh-dependent corner-mixing limit in psi; see
            # testset 10). The radial error alone must never be quoted as tensor
            # accuracy.
            pt_p = hypot(rp.sigma_xx - ex.sxx, rp.sigma_xy - ex.sxy) / hypot(ex.sxx, ex.sxy)
            pt_d = hypot(rd.sigma_xx - ex.sxx, rd.sigma_xy - ex.sxy) / hypot(ex.sxx, ex.sxy)
            @test pt_p < 0.015
            @test semicircle_rel_error(rp.sigma_xx, rp.sigma_xy, s, h1, s, h2) < 0.015
            @test semicircle_rel_error(rd.sigma_xx, rd.sigma_xy, s, h1, s, h2) < 0.015
            if s <= 1e-4
                # Documented limiting behaviour (not exactness): dual SG tends to
                # the resistivity-apex point (rho = (1, 2)) with ~40% tensor error.
                @test isapprox(rd.rho_xx, 1.0; rtol=1e-3)
                @test isapprox(rd.rho_xy, 2.0; rtol=1e-3)
                @test pt_d > 0.3
            end
        end

        # Verify unstabilised Q1 FEM indeed blows up at s = 1e-5 (justifying SG-FVM!)
        m = 8
        mask8 = [isodd(fld(i - 1, m) + fld(j - 1, m)) for i in 1:2m, j in 1:2m]
        cf_stiff = isotropic_field(fill(1e-5, 2m, 2m), ifelse.(mask8, h2, h1))
        rq1 = solve_periodic(cf_stiff; formulation=:primal, scheme=:q1)
        @test rq1.sigma_xx > 100.0 # spurious O(Delta_sxy^2 / s) blow-up

        # (b) Arbitrary area-fraction sweep across C4-symmetric rounded-square/periodic threshold field
        # Phi(x,y) = cos(2pi x) + cos(2pi y) has exact C4 isotropy and percolation transition at thr = 0!
        N = 48
        phi_c4 = [round(cospi(2 * (i - 0.5) / N) + cospi(2 * (j - 0.5) / N); digits=12)
                  for i in 1:N, j in 1:N]
        s_loc = 0.02
        for (hA, hB) in ((-1.0, -1.0 / 3.0), (-2.0 / 5.0, -1.0 / 3.0))
            sc_rho = resistivity_semicircle(s_loc / (s_loc^2 + hA^2), -hA / (s_loc^2 + hA^2),
                                            s_loc / (s_loc^2 + hB^2), -hB / (s_loc^2 + hB^2))
            for thr in (-1.0, -0.35, -0.1, 0.0, 0.1, 0.35, 1.0)
                mask_t = phi_c4 .>= thr
                @test mask_t == rotl90(mask_t)
                cf = isotropic_field(fill(s_loc, N, N), ifelse.(mask_t, hA, hB))
                rp = solve_periodic(cf; formulation=:primal, scheme=:sg)
                rd = solve_periodic(cf; formulation=:dual,   scheme=:sg)
                @test rp.anisotropy < 1e-12
                @test semicircle_rel_error(rp.sigma_xx, rp.sigma_xy, s_loc, hA, s_loc, hB) < 0.02
                @test semicircle_rel_error(rd.sigma_xx, rd.sigma_xy, s_loc, hA, s_loc, hB) < 0.02
                # Equivalent semicircle in resistivity plane (Eq. IT.5)
                @test abs(hypot(rp.rho_xy - sc_rho.center, rp.rho_xx) - sc_rho.radius) / sc_rho.radius < 0.02
            end
        end

        # (c) nu = 1 to insulator (nu = 0) Hall-insulator relation: rho_xy* ≈ 1 R_K (Eq. IT.4 with H2=0)
        s_ins = 0.01
        cf_hi = isotropic_field(fill(s_ins, N, N), ifelse.(phi_c4 .>= 0.0, -1.0, 0.0))
        r_hi = solve_periodic(cf_hi; formulation=:primal, scheme=:sg)
        @test semicircle_rel_error(r_hi.sigma_xx, r_hi.sigma_xy, s_ins, -1.0, s_ins, 0.0) < 0.01
        @test isapprox(r_hi.rho_xy, 1.0; rtol=0.02)

        # (d) Strongly anisotropic finite random 2-phase realizations obey determinant semicircle (Ruzin-Feng Eq. 6)
        for seed in (201, 202, 203)
            gr = synthetic_gaussian_field(48, 48; Lx=1.0, Ly=1.0, corr_len=0.09, seed=seed)
            mr = gr .>= quantile(vec(gr), 0.5)
            rr = solve_periodic(isotropic_field(fill(0.02, 48, 48), ifelse.(mr, -1.0, -1.0 / 3.0));
                                formulation=:primal, scheme=:sg)
            @test semicircle_det_rel_error(rr.sigma_eff, 0.02, -1.0, 0.02, -1.0 / 3.0) < 2e-3
        end
    end

    @testset "7. Simon–Halperin (1994) & Pan (2005) resistivity law" begin
        # (a) Exact 1D smooth linear density gradient on a Hall bar (th-inhomogeneous-transport Eq. IT.6)
        Nx, Ny = 120, 20
        Lx, Ly = 12.0, 1.0; hx = Lx / Nx
        for g in (+0.05, -0.05)
            rxy_mat = [2.0 + g * (i - 0.5) * hx for i in 1:Nx, j in 1:Ny]
            for r in (0.5, 0.05, 0.01, 0.002, 1e-5)
                cf = from_resistivity(fill(r, Nx, Ny), rxy_mat; Lx=Lx, Ly=Ly)
                rd = solve_hallbar(cf; x1=5.0, x2=7.0, formulation=:dual, scheme=:sg,
                                   contact_bc=:equipotential)
                ex = linear_gradient_hallbar_exact(g, r, Ly, 2.0)
                @test isapprox(rd.Rxx_bot, ex.Rxx_bot; rtol=1e-4, atol=1e-6)
                @test isapprox(rd.Rxx_top, ex.Rxx_top; rtol=1e-4, atol=1e-6)
                @test isapprox(rd.Rxx_sym, ex.Rxx_sym; rtol=1e-4, atol=1e-6)
                @test isapprox(rd.Rxx_bot - rd.Rxx_top, rd.Rxy_x2 - rd.Rxy_x1; atol=1e-13)
                # Contact disturbance at d = 5*W is O(exp(-5*pi)) ~ 1.5e-7
                @test isapprox(rd.Rxx_bot - rd.Rxx_top, ex.delta_Rxy; rtol=1e-6, atol=1e-12)
                @test isapprox(rd.Rxy, 2.0 + g * 6.0; rtol=1e-4)
            end
        end
        # Exact custom_stream injection matches Eq. (IT.6) to machine precision even on a short bar!
        cf_short = from_resistivity(fill(0.01, 20, 12), [2.0 + 0.05 * (i - 0.5) * 0.1 for i in 1:20, j in 1:12];
                                    Lx=2.0, Ly=1.0)
        z_s = 0.05 * 1.0 / 0.01
        r_cs = solve_hallbar(cf_short; x1=0.5, x2=1.5, formulation=:dual, scheme=:sg,
                             contact_bc=:custom_stream,
                             psi_profile=(y, W) -> expm1(-z_s * y / W) / expm1(-z_s))
        ex_cs = linear_gradient_hallbar_exact(0.05, 0.01, 1.0, 1.0)
        @test isapprox(r_cs.Rxx_bot, ex_cs.Rxx_bot; rtol=1e-12)
        @test isapprox(r_cs.Rxx_top, ex_cs.Rxx_top; rtol=1e-12)

        # Verify derivative rule R_xx^high ≈ |Delta n / n0| * B * |d rho_xy / dB| for smooth tanh step
        f_step(nu) = 2.0 - tanh((nu - 0.6) / 0.12) # smooth transition from rho_xy=3 (nu=1/3) to 1 (nu=1)
        df_dnu(nu) = -sech((nu - 0.6) / 0.12)^2 / 0.12
        eps_grad = 0.004 # 0.4% density drop across the probe span L = 2
        for nu0 in (0.45, 0.55, 0.60, 0.70)
            n_ratio(x) = 1.0 - eps_grad * (x - 6.0) / 2.0
            rxy_s = [f_step(nu0 * n_ratio((i - 0.5) * hx)) for i in 1:Nx, j in 1:Ny]
            cf_s = from_resistivity(fill(1e-5, Nx, Ny), rxy_s; Lx=Lx, Ly=Ly)
            rd_s = solve_hallbar(cf_s; x1=5.0, x2=7.0, formulation=:dual, scheme=:sg)
            # B d f(nu0)/dB = -nu0 f'(nu0) > 0
            B_drxy_dB = -nu0 * df_dnu(nu0)
            @test isapprox(rd_s.Rxx_bot, eps_grad * B_drxy_dB; rtol=0.02)
            @test rd_s.Rxx_top < 1e-4 * rd_s.Rxx_bot
        end

        # (b) Simon-Halperin (1994, p. 5) periodic saddle-point lattice: rxx_eff ~ sqrt(lam * rtilde)
        N = 48
        xs = [(i - 0.5) / N * 2.0 for i in 1:N]
        saddle = [cos(π * (x + y)) - cos(π * (x - y)) for x in xs, y in xs]
        rts = [0.1, 0.04, 0.015]
        rxx_vals = Float64[]
        for rt in rts
            cf_sh = from_resistivity(fill(rt, N, N), 10.0 .+ saddle)
            rd_sh = solve_periodic(cf_sh; formulation=:dual, scheme=:sg)
            push!(rxx_vals, rd_sh.rho_xx)
            @test isapprox(rd_sh.rho_xy, 10.0; rtol=1e-12)
        end
        # Fit slope d(log rxx_eff) / d(log rt) -> expected omega = 0.5
        lx = log.(rts); ly = log.(rxx_vals)
        slope = cov(lx, ly) / var(lx)
        @test isapprox(slope, 0.5; atol=0.06)

        # Invariance under shifting constant background rho_0 (Simon-Halperin Eq. 3)
        cf_sh_a = from_resistivity(fill(0.04, N, N), 5.0  .+ saddle)
        cf_sh_b = from_resistivity(fill(0.04, N, N), 50.0 .+ saddle)
        ra = solve_periodic(cf_sh_a; formulation=:dual, scheme=:sg)
        rb = solve_periodic(cf_sh_b; formulation=:dual, scheme=:sg)
        @test isapprox(ra.rho_xx, rb.rho_xx; rtol=1e-11)

        # (c) Simon-Halperin Eq. (4) dimensional scaling on smooth 2D Gaussian random density:
        # At fixed rt/lam, rxx_eff / lam is strictly constant => rxx_eff ∝ B * d rho_xy / dB!
        gf = synthetic_gaussian_field(48, 48; Lx=1.0, Ly=1.0, corr_len=0.14, seed=19)
        ratios = Float64[]
        for lam in (0.1, 0.5, 2.0)
            cf_g = from_resistivity(fill(0.05 * lam, 48, 48), 10.0 .+ lam .* gf)
            rg = solve_periodic(cf_g; formulation=:dual, scheme=:sg)
            push!(ratios, rg.rho_xx / lam)
        end
        @test isapprox(ratios[1], ratios[2]; rtol=1e-11)
        @test isapprox(ratios[2], ratios[3]; rtol=1e-11)
    end

    @testset "8. Second-order O(h^2) mesh convergence on smooth high-Hall field" begin
        # Smooth periodic field at beta ≈ 20 (resolved so SG-FVM is O(h^2))
        function smooth_periodic_cf(N)
            xs = [(i - 0.5) / N for i in 1:N]
            sxx = [0.05 * (1.0 + 0.35 * sin(2π * x) * cos(2π * y)) for x in xs, y in xs]
            sxy = [-(1.0 + 0.25 * cos(2π * x) + 0.20 * sin(2π * y)) for x in xs, y in xs]
            return isotropic_field(sxx, sxy; Lx=1.0, Ly=1.0)
        end
        ref = solve_periodic(smooth_periodic_cf(96); formulation=:dual, scheme=:central)
        e16 = abs(solve_periodic(smooth_periodic_cf(16); formulation=:primal, scheme=:sg).sigma_xx - ref.sigma_xx)
        e32 = abs(solve_periodic(smooth_periodic_cf(32); formulation=:primal, scheme=:sg).sigma_xx - ref.sigma_xx)
        e64 = abs(solve_periodic(smooth_periodic_cf(64); formulation=:primal, scheme=:sg).sigma_xx - ref.sigma_xx)
        @test e32 < e16 && e64 < e32
        rate_p = log2(e16 / e32)
        @test rate_p > 1.8 # clean O(h^2) convergence

        d16 = abs(solve_periodic(smooth_periodic_cf(16); formulation=:dual, scheme=:sg).sigma_xx - ref.sigma_xx)
        d32 = abs(solve_periodic(smooth_periodic_cf(32); formulation=:dual, scheme=:sg).sigma_xx - ref.sigma_xx)
        @test log2(d16 / d32) > 1.8

        # Cross-check independent Q1 FEM reference also converges O(h^2) on resolved smooth field
        q16 = abs(solve_periodic(smooth_periodic_cf(16); formulation=:primal, scheme=:q1).sigma_xx - ref.sigma_xx)
        q32 = abs(solve_periodic(smooth_periodic_cf(32); formulation=:primal, scheme=:q1).sigma_xx - ref.sigma_xx)
        @test q32 < q16 && log2(q16 / q32) > 1.8

        # Hall bar dual-vs-primal discrepancy shrinks with refinement
        function smooth_bar_cf(Ny)
            Nx = 4 * Ny
            Lx, Ly = 4.0, 1.0
            xs = [(i - 0.5) * Lx / Nx for i in 1:Nx]
            ys = [(j - 0.5) * Ly / Ny for j in 1:Ny]
            rxx = [0.15 * (1.0 + 0.3 * sin(2π * x / Lx)) for x in xs, y in ys]
            rxy = [1.5 + 0.2 * cos(2π * x / Lx) * cos(π * y / Ly) for x in xs, y in ys]
            return from_resistivity(rxx, rxy; Lx=Lx, Ly=Ly)
        end
        c1 = solve_hallbar_dual_check(smooth_bar_cf(8);  x1=1.5, x2=2.5)
        c2 = solve_hallbar_dual_check(smooth_bar_cf(16); x1=1.5, x2=2.5)
        c3 = solve_hallbar_dual_check(smooth_bar_cf(32); x1=1.5, x2=2.5)
        @test c2.diff_Rxx_sym < c1.diff_Rxx_sym
        @test c3.diff_Rxx_sym < c2.diff_Rxx_sym
        @test c3.diff_Rxy < 5e-3
    end

    @testset "9. Route A interface, dis-screening I/O, and synthetic plateau demo" begin
        fm = synthetic_filling_map(48, 16; Lx=6.0, Ly=1.0, nu_mean=1/3, dnu_rms=0.012,
                                   corr_len=0.35, pin_plateaus=[(1/3, 0.025)], seed=12)
        @test fm.meta["status"] == "SYNTHETIC"

        # CSV + sidecar.toml round-trip (dis-screening format)
        mktempdir() do tmp
            write_filling_map(tmp, fm)
            @test isfile(joinpath(tmp, "nu.csv"))
            @test isfile(joinpath(tmp, "sidecar.toml"))
            fm2 = load_filling_map(tmp)
            @test isapprox(fm2.nu, fm.nu; rtol=1e-9)
            @test fm2.Lx == fm.Lx && fm2.Ly == fm.Ly
        end

        # Pluggable modelled plateau constitutive law
        plateaus = [PlateauSpec(1/3, 6.0; halfwidth=0.015),
                    PlateauSpec(2/5, 2.5; halfwidth=0.010),
                    PlateauSpec(1.0, 15.0; halfwidth=0.03)]
        law = make_plateau_constitutive_law(plateaus; mode=:smooth_lockin, sxx_floor=1e-10)
        @test law.status == "modelled"
        sx_p, sy_p = law(1/3, 0.2)
        @test isapprox(sy_p, -1/3; rtol=1e-12) # dictionary sign: sigma_xy < 0 for B > 0
        @test isapprox(sx_p, 0.5 * exp(-6.0 / (2 * 0.2)); rtol=1e-12)

        # Hall bar solve on synthetic nu ≈ 1/3 plateau
        r_rk  = route_a_hallbar(fm, law, 0.2; x1=2.0, x2=4.0, units=:R_K)
        r_ohm = route_a_hallbar(fm, law, 0.2; x1=2.0, x2=4.0, units=:ohm)
        @test r_rk.units === :R_K && r_ohm.units === :ohm
        @test isapprox(r_ohm.Rxy, r_rk.Rxy * R_K; rtol=1e-12)
        # On plateau Rxx/Rxy ~ 1e-6 (beta ~ 1e6), so float64 scaling roundoff is ~1e-10
        @test isapprox(r_ohm.Rxx_sym, r_rk.Rxx_sym * R_K; rtol=1e-9)
        @test isapprox(r_rk.Rxy, 3.0; rtol=1e-3)
        @test r_rk.Rxx_sym < 1e-4

        # Custom closure constitutive law & Drude law & tiling
        drude = make_drude_constitutive_law(25.0)
        @test drude.status == "modelled"
        fm_sq = FillingMap(fill(0.5, 10, 10), 1.0, 1.0, "um", Dict{String,Any}())
        rt_bar = route_a_hallbar(fm_sq, drude, 1.0; repeat_x=6, x1=2.0, x2=4.0,
                                 contact_bc=:uniform_current)
        @test isapprox(rt_bar.Rxy, 2.0; rtol=1e-12)
        @test isapprox(rt_bar.Rxx_sym, (2.0 / 25.0) * 2.0 / 1.0; rtol=1e-12)

        # Two-phase step mode
        law_2p = make_plateau_constitutive_law(plateaus; mode=:two_phase_step)
        @test law_2p.status == "modelled"
        @test law_2p(0.35, 0.2)[2] == -1/3
        @test law_2p(0.39, 0.2)[2] == -2/5

        # Periodic Route A helper
        rp_a = route_a_periodic(fm_sq, (nu, T) -> (0.05, -nu), 0.1)
        @test isapprox(rp_a.sigma_xx, 0.05; rtol=1e-14)
        @test isapprox(rp_a.sigma_xy, -0.5; rtol=1e-14)
    end

    @testset "10. Round-1 review regressions" begin
        # (a) Dual current-driven endpoint readout: restricted domain, both field
        # signs, uniform + custom stream profiles exact in the interior.
        for sgn in (+1.0, -1.0)
            r_loc, P_loc = 0.02, sgn * 2.0
            cf_h = from_resistivity(fill(r_loc, 60, 10), fill(P_loc, 60, 10); Lx=6.0, Ly=1.0)
            for bc in (:uniform_current, :custom_stream)
                kw = bc === :custom_stream ? (; psi_profile=(y, W) -> y / W) : (;)
                ri = solve_hallbar(cf_h; x1=2.0, x2=4.0, x_hall=3.0, formulation=:dual,
                                   contact_bc=bc, kw...)
                @test isapprox(ri.Rxx_bot, r_loc * 2.0; rtol=1e-12)
                @test isapprox(ri.Rxx_top, r_loc * 2.0; rtol=1e-12)
                @test isapprox(ri.Rxy, P_loc; rtol=1e-12)
                @test isnan(ri.R2t) && isnan(ri.phi_bot[1]) && isnan(ri.phi_top[end])
                # Endpoint probes (the reviewer's x1=0, x2=6, x_hall=6 case) throw
                @test_throws ArgumentError solve_hallbar(cf_h; x1=0.0, x2=6.0, x_hall=6.0,
                                                         formulation=:dual, contact_bc=bc, kw...)
                @test_throws ArgumentError solve_hallbar(cf_h; x1=2.0, x2=4.0, x_hall=0.0,
                                                         formulation=:dual, contact_bc=bc, kw...)
            end
            # Equipotential endpoints remain supported: Rxy on the contact is 0
            # and the full-length Rxx equals the two-terminal resistance.
            re = solve_hallbar(cf_h; x1=0.0, x2=6.0, x_hall=6.0, formulation=:dual,
                               contact_bc=:equipotential)
            @test abs(re.Rxy) < 1e-13
            @test isapprox(re.Rxx_bot, re.R2t; rtol=1e-12)
            @test isapprox(re.Rxx_top, re.R2t; rtol=1e-12)
            # max_peclet is interior-only; the boundary statistic is separate and
            # large here even though the interior one vanishes identically.
            @test re.max_peclet == 0.0
            @test re.max_peclet_boundary > 100.0
        end

        # Finite-contact continuum (Rendell-Girvin) vs bulk at beta=1, Lx/W=10:
        # midpoint Rxy differs from bulk rho_xy by ~-1.4e-7; the 100x10 dual
        # discretisation error against the finite-contact value is ~1.5e-8.
        r1 = 1 / sqrt(2)
        fc = rendell_girvin_equipotential_exact(10.0, 1.0, r1, r1, 4.0, 6.0, 5.0)
        @test isapprox(fc.Rxy, 0.707106645507323; atol=1e-14)   # reviewer's independent Eqs. (3.3)-(3.9)
        @test fc.Rxy < r1 && abs(fc.Rxy - r1) > 1e-7
        cf_fc = from_resistivity(fill(r1, 100, 10), fill(r1, 100, 10); Lx=10.0, Ly=1.0)
        rd_fc = solve_hallbar(cf_fc; x1=4.0, x2=6.0, formulation=:dual, contact_bc=:equipotential)
        @test abs(rd_fc.Rxy - fc.Rxy) < 5e-8
        @test abs(rd_fc.Rxx_bot - fc.Rxx_bot) < 1e-9

        # (b) Impossible drives fail loudly (primal vacuum / spanning barrier).
        vac = homogeneous_field(8, 4, 0.0, 0.0; Lx=2.0, Ly=1.0)
        # (now decided structurally: the injection has no path to the drain)
        @test_throws ErrorException solve_hallbar(vac; contact_bc=:uniform_current, formulation=:primal)
        @test_throws ErrorException solve_hallbar(vac; contact_bc=:equipotential, formulation=:primal)
        sxx_v = fill(0.1, 20, 6); sxy_v = fill(-1.0, 20, 6)
        sxx_v[10:11, :] .= 0.0; sxy_v[10:11, :] .= 0.0
        cf_v = isotropic_field(sxx_v, sxy_v; Lx=4.0, Ly=1.0)
        @test_throws ErrorException solve_hallbar(cf_v; contact_bc=:uniform_current, formulation=:primal)
        @test_throws ErrorException solve_hallbar(cf_v; contact_bc=:equipotential, formulation=:primal)

        # Conservative pair flux vs cell-centred reconstruction (reviewer's
        # 48x16 chessboard Hall bar): flux cuts are exact, jx cuts are not,
        # and the discrepancy is reported, not hidden.
        m8 = 8
        mask_cb = [isodd(fld(i - 1, m8) + fld(j - 1, m8)) for i in 1:6m8, j in 1:2m8]
        cf_cb = isotropic_field(fill(1e-4, 6m8, 2m8), ifelse.(mask_cb, -1.0, -1/3); Lx=3.0, Ly=1.0)
        rc_cb = solve_hallbar(cf_cb; formulation=:primal, compute_current=true)
        flux_cuts = vec(sum(rc_cb.flux_x; dims=2))
        @test all(isapprox.(flux_cuts, rc_cb.I_total; rtol=1e-10))
        jx_cuts = vec(sum(rc_cb.jx; dims=2)) .* (1.0 / (2m8))
        @test rc_cb.current_discrepancy > 0.1
        @test isapprox(rc_cb.current_discrepancy,
                       maximum(abs.(jx_cuts .- rc_cb.I_total)) / rc_cb.I_total; rtol=1e-12)
        @test rc_cb.I_conservation_rel < 1e-12

        # (c) Chessboard full-tensor accuracy under refinement at FIXED positive
        # loss (s=0.5, resolved corner layer): both formulations converge to the
        # exact Dykhne tensor; dual point error decreases with refinement.
        ex05 = dykhne_ruzin_fixed_point(0.5, -1.0, 0.5, -1/3)
        pterr = function (mm, form)
            mk = [isodd(fld(i - 1, mm) + fld(j - 1, mm)) for i in 1:2mm, j in 1:2mm]
            rr = solve_periodic(isotropic_field(fill(0.5, 2mm, 2mm), ifelse.(mk, -1/3, -1.0));
                                formulation=form, scheme=:sg)
            hypot(rr.sigma_xx - ex05.sxx, rr.sigma_xy - ex05.sxy) / hypot(ex05.sxx, ex05.sxy)
        end
        @test pterr(32, :dual) < pterr(16, :dual) < 0.02
        @test pterr(32, :dual) < 0.005
        @test pterr(16, :primal) < 0.005

        # Layered sharp-interface SG error is O(h), not O(h^2) (qualifies the
        # smooth-data second-order claim): exact sigma_yy = 0.2504.
        s1L, s2L, H1L, H2L = 0.4, 0.1, -0.1, -0.08
        ex_yy = (s1L + s2L + H1L^2 / s1L + H2L^2 / s2L) / 2 -
                ((H1L / s1L + H2L / s2L) / 2)^2 / ((1 / s1L + 1 / s2L) / 2)
        errsL = Float64[]
        for NL in (16, 32, 64)
            sL = [i <= NL ÷ 2 ? s1L : s2L for i in 1:NL, j in 1:NL]
            HL = [i <= NL ÷ 2 ? H1L : H2L for i in 1:NL, j in 1:NL]
            push!(errsL, abs(solve_periodic(isotropic_field(sL, HL; Lx=1.0, Ly=1.0)).sigma_eff[2, 2] - ex_yy))
        end
        @test errsL[3] < errsL[2] < errsL[1]
        @test 1.5 < errsL[1] / errsL[2] < 2.5   # first-order at the sharp interface

        # Gradient helper low edge at |z|=50 (no catastrophic cancellation).
        exg = linear_gradient_hallbar_exact(0.05, 0.001, 1.0, 2.0)
        @test isapprox(exg.Rxx_top, exg.Rxx_bot * exp(-50.0); rtol=1e-14)
        @test exg.Rxx_top > 0.0
        exgn = linear_gradient_hallbar_exact(-0.05, 0.001, 1.0, 2.0)
        @test isapprox(exgn.Rxx_bot, exgn.Rxx_top * exp(-50.0); rtol=1e-14)
        @test isapprox(exgn.Rxx_top, exg.Rxx_bot; rtol=1e-14)

        # (d) Route A: screening geometry precedence, tiled reload, unit-invariant
        # regulariser, provenance.
        dis_dir = joinpath(@__DIR__, "..", "..", "runs", "dis-screening", "demo-synthetic", "nu0.325")
        if isdir(dis_dir)
            fm_dis = load_filling_map(dis_dir)
            @test fm_dis.length_unit == "nm"
            @test isapprox(fm_dis.Lx, 4000.0; rtol=1e-12)   # box_nm, not box-in-lB (556.17)
            @test isapprox(fm_dis.Ly, 4000.0; rtol=1e-12)
            mktempdir() do tmp
                write_filling_map(tmp, tile_to_hallbar(fm_dis; repeat_x=2))
                fm_t = load_filling_map(tmp)   # must not fail on stale [256,256] sidecar
                @test size(fm_t.nu) == (512, 256)
                @test isapprox(fm_t.Lx, 8000.0; rtol=1e-12)
                @test haskey(fm_t.meta, "original_box") || haskey(fm_t.meta, "source_dir")
            end
        end
        # Synthetic dis-screening-style sidecar (box in l_B + box_nm + lB_nm)
        mktempdir() do tmp
            nu_s = fill(0.5, 8, 8)
            open(joinpath(tmp, "nu.csv"), "w") do io
                for i in 1:8
                    println(io, join(fill("0.5", 8), ","))
                end
            end
            open(joinpath(tmp, "sidecar.toml"), "w") do io
                TOML.print(io, Dict("grid" => [8, 8], "box" => [100.0, 100.0],
                                    "box_nm" => 720.0, "lB_nm" => 7.2,
                                    "box_units" => "box in l_B at this B; lB_nm gives the conversion",
                                    "commit" => "deadbeef"); sorted=true)
            end
            fm_s = load_filling_map(tmp)
            @test fm_s.Lx == 720.0 && fm_s.length_unit == "nm"
        end
        # sxx_reg defined in e^2/h at the Route A interface: identical physics in
        # :R_K and :ohm (reviewer's uniform nu=1 plateau reproducer).
        plateau1 = (nu, T) -> (0.0, -1.0)
        s_rk = route_a_hallbar(ones(40, 8), plateau1, 0.2; units=:R_K, Lx=4.0, Ly=1.0,
                               x1=1.5, x2=2.5, contact_bc=:uniform_current, sxx_reg=1e-6)
        s_oh = route_a_hallbar(ones(40, 8), plateau1, 0.2; units=:ohm, Lx=4.0, Ly=1.0,
                               x1=1.5, x2=2.5, contact_bc=:uniform_current, sxx_reg=1e-6)
        @test isapprox(s_rk.Rxx_sym, 1e-6; rtol=1e-6)
        @test isapprox(s_oh.Rxx_sym, s_rk.Rxx_sym * R_K; rtol=1e-9)
        @test isapprox(s_oh.Rxy, s_rk.Rxy * R_K; rtol=1e-12)
        # Provenance carried in both Route A result types + sidecar writer.
        law_p = make_plateau_constitutive_law([PlateauSpec(1/3, 6.0), PlateauSpec(1.0, 14.0)])
        fm_p = synthetic_filling_map(24, 8; Lx=4.0, Ly=1.0, nu_mean=1/3, seed=3)
        rh_p = route_a_hallbar(fm_p, law_p, 0.3; x1=1.0, x2=3.0, sxx_reg=1e-9)
        @test rh_p.provenance["law"]["status"] == "modelled"
        @test rh_p.provenance["law"]["parameters"]["plateau_nu"] == [1/3, 1.0]
        @test rh_p.provenance["sxx_reg"] == 1e-9
        @test rh_p.provenance["T_K"] == 0.3
        @test !isempty(rh_p.provenance["commit"])
        @test rh_p.provenance["filling_map"]["grid"] == [24, 8]
        rp_p = route_a_periodic(fm_p, law_p, 0.3)
        @test rp_p.provenance["law"]["name"] == law_p.name
        mktempdir() do tmp
            pth = write_route_a_sidecar(joinpath(tmp, "sidecar.toml"), rh_p)
            sc_p = TOML.parsefile(pth)
            @test sc_p["provenance"]["law"]["status"] == "modelled"
            @test sc_p["result"]["units"] == "R_K"
            @test isapprox(sc_p["result"]["Rxy"], rh_p.Rxy; rtol=1e-15)
        end
    end

    @testset "11. Round-2 review regressions (tr-local-2)" begin
        # (a) Scale-free guards: decisions are made in grid units x/hx, so a bar of
        # length 6, 6e-11 or 6e11 on the same 60x10 grid behaves identically.
        ref_int = nothing
        for Lsc in (6.0, 6e-11, 6e11)
            cfs = from_resistivity(fill(0.02, 60, 10), fill(2.0, 60, 10); Lx=Lsc, Ly=Lsc / 6)
            @test_throws ArgumentError solve_hallbar(cfs; x1=0.0, x2=Lsc, x_hall=Lsc,
                                                     formulation=:dual, contact_bc=:uniform_current)
            @test_throws ArgumentError solve_hallbar(cfs; x1=0.0, x2=Lsc / 2, formulation=:dual,
                                                     contact_bc=:custom_stream, psi_profile=(y, W) -> y / W)
            # last supported cell centre is accepted at every scale
            hxs = Lsc / 60
            rr = solve_hallbar(cfs; x1=0.5hxs, x2=Lsc - 0.5hxs, x_hall=Lsc / 2,
                               formulation=:dual, contact_bc=:uniform_current)
            @test isapprox(rr.Rxx_bot, 0.02 * 59 * hxs / (Lsc / 6); rtol=1e-12)
            ri = solve_hallbar(cfs; x1=Lsc / 3, x2=2Lsc / 3, x_hall=Lsc / 2,
                               formulation=:dual, contact_bc=:uniform_current)
            if ref_int === nothing
                ref_int = (ri.Rxx_bot, ri.Rxx_top, ri.Rxy)
            else
                @test all(isapprox.((ri.Rxx_bot, ri.Rxx_top, ri.Rxy), ref_int; rtol=1e-13))
            end
            # floating-probe node selection is scale-free too
            rf = solve_hallbar(cfs; x1=Lsc / 3, x2=2Lsc / 3, formulation=:primal,
                               floating_probes=[FloatingProbe(0.4Lsc, 0.45Lsc, :top)])
            @test length(rf.floating_voltages) == 1 && isfinite(rf.floating_voltages[1])
        end
        # passivity check is relative (units-independent): same field in S passes,
        # a genuinely negative sxx fails at any scale
        cf_si = convert_units(homogeneous_field(4, 4, 1e-3, -1.0), :siemens)
        @test validate_passive(cf_si)
        bad_si = isotropic_field(fill(-1e-9, 4, 4), fill(-1e-5, 4, 4); units=:siemens)
        @test_throws ArgumentError validate_passive(bad_si)

        # (a') Rendell-Girvin closed form: exact contact identities + independent
        # corner-traversing path (path independence) + continuity at the contact.
        r1 = 1 / sqrt(2)
        e0 = rendell_girvin_equipotential_exact(10.0, 1.0, r1, r1, 0.0, 10.0, 0.0)
        fc = rendell_girvin_equipotential_exact(10.0, 1.0, r1, r1, 4.0, 6.0, 5.0)
        @test e0.Rxy == 0.0                                   # Rxy(0) on the contact
        @test isapprox(e0.Rxx_bot, e0.R2t; rtol=1e-14)        # full-edge Rxx = R2t
        @test isapprox(e0.Rxx_top, e0.R2t; rtol=1e-14)
        ep = rendell_girvin_edge_path(10.0, 1.0, r1, r1; top=false)   # corner-traversing integrals
        @test isapprox(ep.R2t_edge_bot, e0.R2t; rtol=1e-10)
        @test abs(ep.Rxy_contact) < 1e-12
        enear = rendell_girvin_equipotential_exact(10.0, 1.0, r1, r1, 1e-6, 10.0 - 1e-6, 1e-6)
        @test 0.0 < enear.Rxy < 2e-3                          # -> 0 continuously (~x^{1/2})
        @test abs(enear.Rxx_bot - e0.R2t) < 2e-3
        # point symmetry: Rxx_top over [x1,x2] == Rxx_bot over the mirrored interval
        e1 = rendell_girvin_equipotential_exact(10.0, 1.0, r1, r1, 1.0, 3.0, 2.0)
        e2 = rendell_girvin_equipotential_exact(10.0, 1.0, r1, r1, 7.0, 9.0, 8.0)
        @test isapprox(e1.Rxx_top, e2.Rxx_bot; rtol=1e-12)
        @test isapprox(e1.Rxy, e2.Rxy; rtol=1e-12)
        # dual equipotential solve against the finite-contact continuum: interior
        # Rxy/Rxx converge fast; R2t converges slowly (corner hot spots).
        errs2t = Float64[]; errsxy = Float64[]
        for M in (10, 20)
            cfr = from_resistivity(fill(r1, 10M, M), fill(r1, 10M, M); Lx=10.0, Ly=1.0)
            dr = solve_hallbar(cfr; x1=4.0, x2=6.0, formulation=:dual, contact_bc=:equipotential)
            push!(errs2t, abs(dr.R2t - e0.R2t)); push!(errsxy, abs(dr.Rxy - fc.Rxy))
        end
        @test errsxy[2] < errsxy[1] / 4 && errsxy[1] < 2e-8
        @test errs2t[2] < errs2t[1] < 6e-3

        # (b) Open circuit vs small conductance: the reviewer's series bar.
        rowfield = s -> isotropic_field([i <= 4 ? s : 1.0 for i in 1:8, j in 1:4], zeros(8, 4);
                                        Lx=1.0, Ly=1.0)
        for s_ in (1e-14, 1e-300)
            G_ex = 1 / (0.5 / s_ + 0.5)
            rp_s = solve_hallbar(rowfield(s_); formulation=:primal, contact_bc=:equipotential)
            @test isapprox(rp_s.I_total, G_ex; rtol=1e-12)
            ru_s = solve_hallbar(rowfield(s_); formulation=:primal, contact_bc=:uniform_current)
            @test isapprox(ru_s.R2t, 1 / G_ex; rtol=1e-12)
        end
        @test isapprox(solve_hallbar(rowfield(1e-14); formulation=:dual).R2t, 0.5 / 1e-14 + 0.5; rtol=1e-12)
        @test isapprox(solve_hallbar(rowfield(1e-14); formulation=:primal).I_total, 1.99999999999998e-14; rtol=1e-13)
        @test_throws ErrorException solve_hallbar(rowfield(0.0); formulation=:primal)
        @test_throws ErrorException solve_hallbar(rowfield(0.0); formulation=:primal, contact_bc=:uniform_current)
        # a conducting island inside a vacuum ring carries no current and no longer
        # makes the system singular; the through-current is unchanged.
        sx_i = fill(1.0, 24, 12); sy_i = fill(-0.5, 24, 12)
        ring = [(i in 9:16 && j in 3:10) && !(i in 11:14 && j in 5:8) for i in 1:24, j in 1:12]
        hole = [(i in 9:16 && j in 3:10) for i in 1:24, j in 1:12]
        cf_isl = isotropic_field(ifelse.(ring, 0.0, sx_i), ifelse.(ring, 0.0, sy_i); Lx=2.0, Ly=1.0)
        cf_hol = isotropic_field(ifelse.(hole, 0.0, sx_i), ifelse.(hole, 0.0, sy_i); Lx=2.0, Ly=1.0)
        r_isl = solve_hallbar(cf_isl; formulation=:primal, x1=0.25, x2=1.75, x_hall=0.25)
        r_hol = solve_hallbar(cf_hol; formulation=:primal, x1=0.25, x2=1.75, x_hall=0.25)
        @test isapprox(r_isl.I_total, r_hol.I_total; rtol=1e-12)
        @test isapprox(r_isl.Rxx_bot, r_hol.Rxx_bot; rtol=1e-10)

        # (c) No general primal recommendation: asymmetric 4:1 Dykhne-Ruzin
        # chessboard at s=0.005 (64x64): radial errors are small but the full
        # tensor errors are 33.75% (primal) and 15.59% (dual).
        let s_ = 0.005, m = 32
            mk = [isodd(fld(i - 1, m) + fld(j - 1, m)) for i in 1:2m, j in 1:2m]
            s1, h1, s2, h2 = 4s_, -1.0, s_, -1 / 3
            cfa = isotropic_field(ifelse.(mk, s2, s1), ifelse.(mk, h2, h1))
            ex = dykhne_ruzin_fixed_point(s1, h1, s2, h2)
            exm = [ex.sxx ex.sxy; -ex.sxy ex.sxx]
            tp = norm(solve_periodic(cfa; formulation=:primal).sigma_eff - exm) / norm(exm)
            td = norm(solve_periodic(cfa; formulation=:dual).sigma_eff - exm) / norm(exm)
            @test isapprox(tp, 0.3375; atol=5e-4)
            @test isapprox(td, 0.1559; atol=5e-4)
            @test tp > td > 0.1          # neither formulation is accurate here
        end

        # (d) Route A sidecars serialise every supported option; geometry wins.
        plateau1 = (nu, T) -> (0.0, -1.0)
        mktempdir() do tmp
            for (label, opts) in (("cs", (; contact_bc=:custom_stream, psi_profile=(y, W) -> y / W)),
                                  ("fp", (; floating_probes=[FloatingProbe(1.0, 1.3, :top)])),
                                  ("nothing", (; psi_profile=nothing)))
                res = route_a_hallbar(ones(40, 8), plateau1, 0.2; Lx=4.0, Ly=1.0, sxx_reg=1e-3, opts...)
                d = TOML.parsefile(write_route_a_sidecar(joinpath(tmp, label * ".toml"), res))
                kw = d["provenance"]["solver_kwargs"]
                if label == "cs"
                    @test kw["psi_profile"]["type"] == "callable"
                    @test kw["psi_profile"]["sampled_values"] ≈ (0:8) ./ 8
                    @test kw["contact_bc"] == "custom_stream"
                elseif label == "fp"
                    @test kw["floating_probes"][1] == Dict("type" => "FloatingProbe", "x_start" => 1.0,
                                                           "x_end" => 1.3, "edge" => "top")
                else
                    @test kw["psi_profile"] == "nothing"
                end
            end
            v = route_a_vdp(ones(16, 16), plateau1, 0.2; Lx=1.0, Ly=1.0, a=0.1, sxx_reg=1e-3)
            d = TOML.parsefile(write_route_a_sidecar(joinpath(tmp, "vdp.toml"), v))
            @test d["provenance"]["solver_kwargs"]["contacts"][1]["type"] == "Contact"
            @test isapprox(d["result"]["RH_field_reversed"], 1.0; rtol=1e-3)
            # authoritative geometry beats extra_meta; raw screening box preserved
            fm0 = FillingMap(fill(0.5, 8, 4), 80.0, 40.0, "nm",
                             Dict{String,Any}("box" => [11.0, 11.0], "box_nm" => 80.0, "lB_nm" => 7.2,
                                              "box_units" => "box in l_B", "grid" => [8, 8]))
            ft = tile_to_hallbar(fm0; repeat_x=2)
            write_filling_map(joinpath(tmp, "t"), ft; extra_meta=Dict("grid" => [8, 8], "box" => [1.0, 1.0]))
            fb = load_filling_map(joinpath(tmp, "t"))
            @test size(fb.nu) == (16, 4) && fb.Lx == 160.0 && fb.Ly == 40.0
            @test fb.meta["rejected_extra_grid"] == [8, 8]
            @test fb.meta["source_raw_box"] == [11.0, 11.0]
            @test fb.meta["source_raw_box_units"] == "box in l_B"
            ft2 = tile_to_hallbar(fb; repeat_y=3)
            @test ft2.meta["source_raw_box"] == [11.0, 11.0] && ft2.meta["tiled"] == [2, 3]
        end
    end

    @testset "12. van der Pauw square & multi-terminal contacts" begin
        # vdP relation solver: exact inverse
        @test isapprox(vdp_sheet_resistance(log(2) / π, log(2) / π), 1.0; rtol=1e-14)
        let Rs = 2.0, RA = 0.3
            RB = -Rs / π * log(1 - exp(-π * RA / Rs))
            @test isapprox(vdp_sheet_resistance(RA, RB), Rs; rtol=1e-13)
        end
        # Homogeneous square, point corner contacts (single nodes). Exact (continuum):
        # RA = RB = rho_xx ln2/pi for any rho_xy; Rs = rho_xx; RH = +rho_xy.
        errs = Dict{Float64,Vector{Float64}}(); herr = Dict{Float64,Vector{Float64}}()
        for beta in (0.0, 1.0, 10.0)
            r = 1 / hypot(1, beta); P = beta * r
            errs[beta] = Float64[]; herr[beta] = Float64[]
            for N in (32, 64)
                v = vdp_square(from_resistivity(fill(r, N, N), fill(P, N, N); Lx=1.0, Ly=1.0))
                push!(errs[beta], abs(v.Rs / r - 1))
                @test isapprox(v.RA_raw, r * log(2) / π; rtol=4e-3)
                @test isapprox(v.RA, v.RB; rtol=1e-12)
                @test isapprox(v.RH_field_reversed, v.RH_reciprocal; rtol=1e-12, atol=1e-14)
                @test v.reciprocity_residual < 1e-12
                @test v.plus.current_residual < 1e-10
                if beta == 0.0
                    @test abs(v.RH_field_reversed) < 1e-13
                else
                    push!(herr[beta], abs(v.RH_field_reversed / P - 1))
                end
            end
            @test errs[beta][2] < 5e-4
            @test 3.5 < errs[beta][1] / errs[beta][2] < 4.5        # O(h^2)
            beta > 0 && @test herr[beta][2] < herr[beta][1] / 3 && herr[beta][2] < 2e-3
        end
        # adjacent configuration independent of rho_xy at fixed rho_xx (point contacts)
        let N = 64, rxx = 0.4
            ra0 = vdp_square(from_resistivity(fill(rxx, N, N), zeros(N, N))).RA_raw
            ra5 = vdp_square(from_resistivity(fill(rxx, N, N), fill(5.0, N, N))).RA_raw
            @test isapprox(ra0, ra5; rtol=2e-4)
        end
        # vdP holds for arbitrary boundary point positions (edge midpoints, B=0)
        let N = 64
            v = vdp_square(from_resistivity(ones(N, N), zeros(N, N)); placement=:edge_mid)
            @test abs(v.Rs - 1) < 5e-4
        end
        # Dissipationless plateau (sigma_xx = 0): RA = RB = 0 and RH = 1/nu exactly,
        # for point and finite contacts.
        for nu in (1 / 3, 1.0), a in (0.0, 0.1)
            v = vdp_square(isotropic_field(zeros(24, 24), fill(-nu, 24, 24); Lx=1.0, Ly=1.0); a=a)
            @test v.RA == 0.0 && v.RB == 0.0 && v.Rs == 0.0
            @test isapprox(v.RH_field_reversed, 1 / nu; rtol=1e-12)
            @test isapprox(v.R13_42_plus, 1 / nu; rtol=1e-12)
        end
        # Reciprocity R(a,b,c,d)(B) = R(c,d,a,b)(-B) on a random inhomogeneous map,
        # while the single-field reciprocal configurations genuinely differ.
        let rng = MersenneTwister(3), N = 40
            cfr = isotropic_field(0.05 .+ rand(rng, N, N), -(0.5 .+ 2rand(rng, N, N)); Lx=1.0, Ly=1.0)
            v = vdp_square(cfr; a=0.05)
            @test v.reciprocity_residual < 1e-12
            @test isapprox(v.RH_field_reversed, v.RH_reciprocal; rtol=1e-12)
            @test abs(four_terminal(v.plus, 1, 3, 4, 2) - four_terminal(v.plus, 4, 2, 1, 3)) > 0.5
        end
        # Scale invariance of contact selection and results
        let a1 = vdp_square(from_resistivity(fill(0.3, 32, 32), fill(0.7, 32, 32); Lx=1e-11, Ly=1e-11); a=1e-12),
            a2 = vdp_square(from_resistivity(fill(0.3, 32, 32), fill(0.7, 32, 32); Lx=1.0, Ly=1.0); a=0.1)
            @test a1.plus.nodes_per_contact == a2.plus.nodes_per_contact
            @test isapprox(a1.RA, a2.RA; rtol=1e-13) && isapprox(a1.RH_field_reversed, a2.RH_field_reversed; rtol=1e-13)
        end
        # Contact-size effect dominates discretisation for large contacts (N=64)
        let N = 64
            cfh = from_resistivity(ones(N, N), zeros(N, N); Lx=1.0, Ly=1.0)
            e_pt = abs(vdp_square(cfh; a=0.0).Rs - 1)
            e_big = abs(vdp_square(cfh; a=0.25).Rs - 1)
            @test e_big > 10e_pt && 0.01 < e_big < 0.03
        end
        # Hall bar built from independent contacts == solve_hallbar(:primal)
        let cfh = from_resistivity(fill(0.3, 60, 10), fill(0.9, 60, 10); Lx=6.0, Ly=1.0)
            cts = [edge_contact("S", :left, 0, 1), edge_contact("D", :right, 0, 1),
                   edge_contact("b1", :bottom, 2, 2), edge_contact("b2", :bottom, 4, 4),
                   edge_contact("t1", :top, 2, 2)]
            m = solve_multiterminal(cfh, cts)
            h = solve_hallbar(cfh; x1=2.0, x2=4.0, x_hall=2.0, formulation=:primal)
            @test isapprox(four_terminal(m, 1, 2, 3, 4), h.Rxx_bot; rtol=1e-12)
            @test isapprox(four_terminal(m, 1, 2, 5, 3), h.Rxy; rtol=1e-12)
        end
        # Misuse fails loudly
        cfu = from_resistivity(ones(8, 8), zeros(8, 8))
        @test_throws ArgumentError solve_multiterminal(cfu, [corner_contact("a", :bl, 2.0, 8, 8),
                                                             edge_contact("b", :bottom, 1.0, 3.0)])
        sxv = ones(8, 8); sxv[4:5, :] .= 0.0
        cfv = isotropic_field(sxv, zeros(8, 8))
        @test_throws ErrorException solve_multiterminal(cfv, vdp_contacts(8.0, 8.0))
    end

end
