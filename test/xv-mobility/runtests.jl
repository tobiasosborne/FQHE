# xv-mobility tests.  Run: bin/light -- julia --project=. test/xv-mobility/runtests.jl
include(joinpath(@__DIR__, "..", "..", "src", "xv-mobility", "xv-mobility.jl"))
using .XvMobility, Test, Random, QuadGK, SpecialFunctions, FFTW
const X = XvMobility
FFTW.set_num_threads(2)

mat = X.load_material()

@testset "xv-mobility" begin

@testset "scales" begin
    # a_B* = 4π ε ε0 ħ²/(m* e²) = 0.0529177 nm * ε / (m*/m_e); q_TF = 2/a_B*
    aB = 0.0529177210903 * mat.eps / mat.mstar
    @test X.qTF(mat) ≈ 2 / aB rtol = 1e-6
    kF = X.kF_of_n(1e11)
    @test kF ≈ sqrt(2π * 1e15) * 1e-9 rtol = 1e-12
    # E_F = ħ² k_F²/(2 m*) = π ħ² n / m*;  ħ²/(2 m_e) = 38.0998 meV nm²
    @test X.EF(mat, kF) ≈ 38.09982 / mat.mstar * kF^2 rtol = 1e-5
    # Drude identity used for route (a): σ = e² D_F (v_F² τ/2) = n e² τ / m*   (any τ)
    # m* = ħ²/(2 h2m) in meV ps² nm⁻², n = k_F²/(2π) in nm⁻²
    n = kF^2 / 2π
    @test X.DF(mat) * X.vF(mat, kF)^2 / 2 ≈ n / (mat.hbar^2 / (2 * mat.h2m)) rtol = 1e-12
    @test n ≈ 1e11 * 1e-14 rtol = 1e-12
    # mobility conversion: τ_t = 1 ps  ->  μ = e τ/m* = 2.6247e4 cm²/Vs for m* = 0.067 m_e
    @test X.mobility_cm2Vs(mat, 1.0) ≈ 1.602176634e-19 * 1e-12 / (0.067 * 9.1093837015e-31) * 1e4 rtol = 1e-12
end

@testset "form factors" begin
    env = X.SinWell(50.0)
    for q in (1e-4, 0.003, 0.01, 0.05, 0.3, 3.0)
        @test X.Fform(env, q) ≈ X.Fform_quad(env, q) rtol = 1e-10
        for z in (0.0, 7.0, -18.0, 25.0, 60.0)
            @test X.Dform(env, q, z) ≈ X.Dform_quad(env, q, z) rtol = 1e-9 atol = 1e-300
        end
    end
    @test X.Fform(env, 0.0) ≈ 1 atol = 1e-12
    @test X.Dform(env, 0.0, 3.0) ≈ 1 atol = 1e-12
    # continuity of F across the switch between quadrature and closed form (x = qw = 0.05)
    @test X.Fform(env, 0.05 / 50 * (1 - 1e-9)) ≈ X.Fform(env, 0.05 / 50 * (1 + 1e-9)) rtol = 1e-9
end

@testset "Born normalisation (th-screening remark, accepted node)" begin
    # one ideal Poisson sheet, k_F d = 20, q_TF d = 100; rates / [m* n_d/(2πħ³ D_F²)]
    d = 100.0; qtf = 100 / d; K = qtf / X.DF(mat)
    m2 = X.Model(X.Material(mat.mstar, mat.eps, mat.hbar, mat.h2m, K, mat.qe, mat.me),
                 X.ZeroThickness(), 20 / d, qtf, [(d, 1.0)], Tuple{Float64,Float64,Float64}[], 1.0)
    rq, rt = X.born_rates_sheet(m2, d, 1.0)
    fac = (1 / (2 * mat.h2m * mat.hbar)) / (2π) / X.DF(mat)^2
    @test rq / fac ≈ 0.04951495 rtol = 2e-7
    @test rt / fac ≈ 0.00003036771 rtol = 2e-6
    @test rq / rt ≈ 1630.51 rtol = 1e-5
    # constant spectrum P0: 1/τ_t = 1/τ_q = m* P0/ħ³  (th-screening sc:mob, last check)
    P0 = 0.37
    a, b = X.born_rates(q -> P0, mat, 0.08)
    @test a ≈ P0 / (2 * mat.h2m * mat.hbar) rtol = 1e-10
    @test b ≈ a rtol = 1e-10
end

@testset "real-space potential" begin
    mbare = X.Model(mat, X.ZeroThickness(), 0.08; screen = 0.0)
    for r in (0.5, 30.0, 400.0)
        @test X.U_real(mbare, r, 40.0) ≈ -(mat.K / 2π) / sqrt(r^2 + 40.0^2) rtol = 1e-12
    end
    # perfect-screening sum rule: ∫ d²r U(r) = u(q→0) = -K D(0)/(q_TF F(0)) = -1/D_F
    for (env, z) in ((X.ZeroThickness(), 20.0), (X.SinWell(50.0), 8.0))
        m = X.Model(mat, env, 0.08)
        tab = X.URadial(m, z; rmin = 1e-3, rmax = 6000.0, npts = 900)
        I = 2π * quadgk(r -> r * tab(r), 0, 1, 10, 100, 1000, 6000; rtol = 1e-8)[1]
        # tail beyond 6000 nm: U ≈ C/r³; C from the last point
        C = tab(5000.0) * 5000.0^3
        I += 2π * C / 6000.0
        @test I ≈ -1 / X.DF(mat) rtol = 2e-3
    end
    # table vs direct evaluation
    m = X.Model(mat, X.SinWell(50.0), 0.08)
    tab = X.URadial(m, 5.0; rmin = 1e-3, rmax = 2000.0, npts = 1500)
    for r in (0.0137, 0.71, 3.3, 17.9, 133.0)
        @test tab(r) ≈ X.U_real(m, r, 5.0) rtol = 1e-5
    end
end

@testset "partial waves: circular step potential (exact)" begin
    # U = U0 for r < a.  tan δ_m = [k J_m'(ka) - β J_m(ka)] / [k Y_m'(ka) - β Y_m(ka)],
    # β = inner log-derivative (J_m(κr) for κ² = k² - V0 > 0, I_m(κ' r) for V0 > k²).
    k = 0.08; a = 20.0
    dJ(m, x) = (besselj(m - 1, x) - besselj(m + 1, x)) / 2
    dY(m, x) = (bessely(m - 1, x) - bessely(m + 1, x)) / 2
    dI(m, x) = (besseli(m - 1, x) + besseli(m + 1, x)) / 2
    for V0 in (-0.02, 0.003, 0.03)   # attractive (deep: bound states), weak repulsive, strong repulsive
        V(r) = r < a ? V0 : 0.0
        for mm in 0:5
            κ2 = k^2 - V0
            β = κ2 > 0 ? sqrt(κ2) * dJ(mm, sqrt(κ2) * a) / besselj(mm, sqrt(κ2) * a) :
                         sqrt(-κ2) * dI(mm, sqrt(-κ2) * a) / besseli(mm, sqrt(-κ2) * a)
            tδ = (k * dJ(mm, k * a) - β * besselj(mm, k * a)) / (k * dY(mm, k * a) - β * bessely(mm, k * a))
            δnum = X.phase_shift(V, k, mm, 3a; breaks = [a], rtol = 1e-12)
            # compare modulo π
            @test abs(sin(δnum - atan(tδ))) < 1e-7
        end
    end
end

@testset "partial waves: Born limit and Parseval" begin
    m = X.Model(mat, X.ZeroThickness(), X.kF_of_n(1e11))
    z = 30.0
    sb, sbr, _ = X.scatterer_xs(m, z; born = true)
    rq, rt = X.born_rates_sheet(m, z, 1.0)
    v = X.vF(mat, m.kF)
    @test sb ≈ rq / v rtol = 3e-3     # truncation of the U(r) tail at rmax costs ~1e-3 in σ_tot
    @test sbr ≈ rt / v rtol = 1e-5
    # weak-coupling limit: exact/Born → 1 linearly in λ
    r = Float64[]
    for λ in (0.02, 0.04)
        se, ser, _ = X.scatterer_xs(m, z; λ = λ)
        sB, sBr, _ = X.scatterer_xs(m, z; λ = λ, born = true)
        push!(r, ser / (λ^2 * sbr))
    end
    @test abs(r[1] - 1) < 0.02
    @test abs((r[2] - 1) / (r[1] - 1) - 2) < 0.1     # deviation linear in λ (second Born)
end

@testset "route (a): clean limit, unitarity, weak-coupling limit" begin
    m = X.Model(mat, X.ZeroThickness(), X.kF_of_n(1e11); sheets = [(150.0, 1e-4)])
    g = X.Grid(256, 3000.0)
    k0 = X.k0_index(g, m.kF, 0.7)
    # clean
    ts, a, p, nrm = X.propagate(g, mat, zeros(256, 256), k0, [5.0, 10.0], 0.1)
    @test all(abs.(abs.(a) .- 1) .< 1e-12) && all(abs.(p .- 1) .< 1e-12)
    # weak disorder: exact vs exact second order on the same configuration
    c = X.make_config(MersenneTwister(3), g, m)
    Uq, Ur = X.potential(g, m, c; λ = 0.05)
    ts, a, p, nrm = X.propagate(g, mat, Ur, k0, collect(2.0:2.0:16.0), 0.05)
    Ss, Sm = X.second_order(g, mat, Uq, k0, ts)
    @test all(abs.(nrm .- 1) .< 1e-10)
    @test maximum(abs.(-log.(abs2.(a)) ./ Ss .- 1)) < 0.01
    @test maximum(abs.(-log.(p) ./ Sm .- 1)) < 0.02
end

end
