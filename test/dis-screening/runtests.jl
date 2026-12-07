# Tests for node dis-screening. Run: JULIA_NUM_THREADS=2 julia --project=. test/dis-screening/runtests.jl
# All energy functions here are SYNTHETIC test inputs (exact or simple pieces), never literature gaps.
include("../../src/dis-screening/dis-screening.jl")
using .DisScreening, Test, Random, QuadGK, FFTW

const T0 = time()

@testset "dis-screening" begin

@testset "energy function: table, jumps, primitive" begin
    ef = EnergyFunction([0.0, 0.5, 0.5, 1.0], [0.0, 0.1, 0.3, 0.6]; label="SYNTHETIC")
    @test jumps(ef)[1].ν == 0.5 && jumps(ef)[1].gap ≈ 0.2
    @test subdiff(ef, 0.5) == (0.1, 0.3)
    @test subdiff(ef, 0.25)[1] ≈ 0.05
    @test Fprim(ef, 1.0) ≈ 0.5 * 0.05 + 0.5 * 0.45      # ∫ μ dν, exact
    @test_throws ErrorException EnergyFunction([0.0, 0.5, 0.5, 1.0], [0.0, 0.3, 0.1, 0.6])
    ef2 = add_jump(ef, 0.75, 0.05)
    @test subdiff(ef2, 0.75)[2] - subdiff(ef2, 0.75)[1] ≈ 0.05
    @test subdiff(ef2, 0.9)[1] ≈ 0.3 + 0.3 * 0.8 + 0.05
    # box-DOS ladder: two levels of width 0.2 at 0 and 1 → gap from 0.1 to 0.9 at ν = 1
    efb = ef_from_dos_boxes([0.0, 1.0], [0.2, 0.2], [1.0, 1.0]; label="SYNTHETIC")
    J = jumps(efb)
    @test length(J) == 1 && J[1].ν ≈ 1.0 && J[1].μL ≈ 0.1 && J[1].μR ≈ 0.9
    @test subdiff(efb, 0.5)[1] ≈ 0.0
end

@testset "thermal smoothing (H5) vs direct quadrature and analytic Fermi function" begin
    efb = ef_from_dos_boxes([0.0, 1.0, 1.05], [0.2, 0.3, 0.3], [1.0, 1.0, 1.0]; label="SYNTHETIC")
    kT = 0.03
    kern(s) = 1 / (4kT) * sech(s / (2kT))^2
    for w in (-0.2, 0.05, 0.4, 0.95, 1.3)
        direct, _ = quadgk(s -> n0(efb, w + s) * kern(s), -40kT, -0.5, 0.0, 0.5, 40kT; rtol=1e-11)
        @test nT(efb, w, kT) ≈ direct rtol = 1e-8
    end
    # pure step: perfectly compressible on both sides of a gap Δ at ν* → two logistic steps
    Δ = 0.1
    efs = EnergyFunction([0.0, 0.5, 0.5, 1.0], [0.0, 0.0, Δ, Δ]; label="SYNTHETIC")
    for w in (-0.05, 0.0, 0.03, 0.05, 0.12)
        @test nT(efs, w, kT) ≈ 0.5 / (1 + exp(-w / kT)) + 0.5 / (1 + exp(-(w - Δ) / kT)) rtol = 1e-12
    end
    # tabulated inverse reproduces n_T
    efT = thermal_smooth(efb, kT)
    for v in (0.2, 0.99, 1.0, 1.01, 2.5)
        w = DisScreening.mu(efT, v)
        @test nT(efb, w, kT) ≈ v atol = 1e-5
    end
    @test isempty(jumps(efT; mingap=1e-12))
end

@testset "linear screening: single Fourier mode vs exact Thomas–Fermi" begin
    for (ff, name) in ((q -> 1.0, "F=1"), (fang_howard(0.7), "Fang-Howard b=0.7/ℓ"))
        L = 80.0; N = 48
        g = Grid(N, N, L, L)
        xs, ys = (0:N-1) .* (L / N), (0:N-1) .* (L / N)
        qx, qy = 2π * 3 / L, 2π * 2 / L
        A = 0.4
        V = [A * cos(qx * x + qy * y) for x in xs, y in ys]
        sinv = 0.25                          # dμ/dν, synthetic constant compressibility
        ef = EnergyFunction([-60.0, 60.0], [-60 * sinv, 60 * sinv]; label="SYNTHETIC linear")
        ν̄ = 0.37
        r = solve_screening(g, V, ef, ν̄; formfactor=ff, tol=1e-12)
        q = hypot(qx, qy)
        δ = -A / (ff(q) / q + sinv)          # exact δν amplitude: −V(q)/(W(q)+χ⁻¹)
        exact = [ν̄ + δ * cos(qx * x + qy * y) for x in xs, y in ys]
        @test r.converged
        @test maximum(abs.(r.ν .- exact)) < 1e-9
        @test sum(r.ν) / N^2 ≈ ν̄ atol = 1e-13
        println("  linear mode [$name]: |δν| exact $(round(abs(δ),sigdigits=8)), max err ",
                maximum(abs.(r.ν .- exact)), ", iters ", r.iterations)
    end
end

@testset "perfect screening (μ flat, no cusps): screened potential is constant" begin
    rng = MersenneTwister(7)
    L = 60.0; N = 64; g = Grid(N, N, L, L)
    R = DisScreening.random_donors(rng, g, 0.02)
    V = donor_potential(g, R, 6.0) .* 0.02      # weak enough that ν stays inside (0, 2)
    ef = EnergyFunction([0.0, 2.0], [0.3, 0.3]; label="SYNTHETIC flat μ")
    r = solve_screening(g, V, ef, 1.0; tol=1e-10)
    @test r.converged
    @test 0 < minimum(r.ν) && maximum(r.ν) < 2
    @test maximum(r.u) - minimum(r.u) < 2e-10              # ψ + V = const
    @test maximum(abs.(r.ν .- linear_response(g, V, 0.0, 1.0))) < 1e-8
end

@testset "CSG incompressible strip (Chklovskii–Shklovskii–Glazman 1992, Eq. 20 with Eq. 19')" begin
    # 1D: perfect-screening profile ν_lin = ν* − δ cos(kx); gradient g = δk at x0 = L/4.
    # Exact strip (homogeneous dielectric, W(q)=1/|q|): pinned on |x−x0| < b, b² = 2Δ/(πg);
    # outside ν = ν* + g·sgn(x−x0)·sqrt((x−x0)² − b²). Full width a = 2b, a² = 8Δ/(π g).
    L = 1000.0; N = 8000; g1 = Grid(N, 1, L, 1.0)
    xs = (0:N-1) .* (L / N); h = L / N
    k = 2π / L; δ = 0.3; gr = δ * k
    νs = 0.5
    # perfect screening: δν(q) = −V(q)/W(q) = −V(q)·k  ⇒ V = (δ/k) cos(kx) gives ν_lin = ν* − δ cos(kx)
    V = reshape([δ / k * cos(k * x) for x in xs], N, 1)
    widths = Float64[]
    for Δ in (0.02, 0.05)
        ef = EnergyFunction([-2.0, νs, νs, 3.0], [0.0, 0.0, Δ, Δ]; label="SYNTHETIC step")
        r = solve_screening(g1, V, ef, νs; tol=1e-10)
        @test r.converged
        pinned = abs.(r.ν[:, 1] .- νs) .< 1e-12
        x0 = L / 4
        near = abs.(xs .- x0) .< L / 8
        a_num = count(pinned .& near) * h
        b = sqrt(2Δ / (π * gr))
        @test abs(a_num - 2b) < 2.5h + 0.01 * 2b
        # profile outside the strip, 1.5b < |x − x0| < 3b (farther out the cosine background's
        # curvature, relative size (k x)²/6, is no longer negligible against the tolerance)
        sel = (1.5b .< abs.(xs .- x0) .< 3b)
        ex = [νs + gr * sign(x - x0) * sqrt((x - x0)^2 - b^2) for x in xs[sel]]
        err = maximum(abs.(r.ν[sel, 1] .- ex)) / (gr * b)
        @test err < 0.02
        push!(widths, a_num)
        println("  CSG Δ=$Δ: strip width numeric $(a_num) ℓ, CSG 2b = $(round(2b, digits=4)) ℓ ",
                "(grid h=$h), profile err/(g b) = $(round(err, sigdigits=3)), iters $(r.iterations)")
    end
    @test widths[2] / widths[1] ≈ sqrt(0.05 / 0.02) rtol = 0.05
end

@testset "2D donors, cusped ladder: EL certificate, neutrality, optimality, T → 0" begin
    rng = MersenneTwister(11)
    L = 64.0; N = 64; g = Grid(N, N, L, L)
    R = DisScreening.random_donors(rng, g, 0.03)
    V = donor_potential(g, R, 5.0) .* 3.0
    ef0 = ef_from_dos_boxes([0.0, 0.5], [0.1, 0.1], [1.0, 1.0]; label="SYNTHETIC two levels")
    ef0 = add_jump(ef0, 1 / 3, 0.05)
    ν̄ = 0.4
    r0 = solve_screening(g, V, ef0, ν̄; tol=1e-10)
    @test r0.converged && r0.residual < 1e-10
    @test sum(r0.ν) / N^2 ≈ ν̄ atol = 1e-12
    @test 0 <= minimum(r0.ν) && maximum(r0.ν) <= 2
    # pinned cells have w = λ − u inside their gap, compressible cells have w = μ(ν)
    for J in jumps(ef0)
        m = pinned_mask(r0, J.ν)
        @test incompressible_mask(ef0, r0, J.ν) == m
    end
    fr = [count(pinned_mask(r0, J.ν)) / N^2 for J in jumps(ef0)]
    @test fr[1] > 0 && fr[2] == 0     # at ν̄=0.4 the 1/3 cusp pins a finite area, ν=1 is not reached
    r9 = solve_screening(g, V, ef0, 0.9; tol=1e-10)
    fr9 = [count(pinned_mask(r9, J.ν)) / N^2 for J in jumps(ef0)]
    @test r9.converged && fr9[2] > 0  # at ν̄=0.9 the ν=1 gap pins a finite area
    # optimality: random mean-preserving perturbations (staying in the box) never lower G
    W = DisScreening.kernel(g)
    G(ν) = (ψ = irfft(rfft(ν) .* W, N); energy(ef0, ν, ψ, V))
    E0 = G(r0.ν)
    @test E0 ≈ r0.energy rtol = 1e-12
    worse = true
    for trial in 1:20
        p = randn(rng, N, N); p .-= sum(p) / N^2
        ν1 = clamp.(r0.ν .+ 1e-3 .* p, 0.0, 2.0); ν1 .+= ν̄ - sum(ν1) / N^2
        worse &= G(ν1) >= E0 - 1e-14
    end
    @test worse
    # temperature: T>0 solutions approach T=0 as kT → 0 (sup-norm), smoothly
    errs = Float64[]
    for kT in (0.02, 0.005, 0.00125)
        rT = solve_screening(g, V, thermal_smooth(ef0, kT), ν̄; tol=1e-9)
        @test rT.converged
        push!(errs, maximum(abs.(rT.ν .- r0.ν)))
    end
    @test errs[1] > errs[2] > errs[3]
    println("  donors 64²: T=0 iters $(r0.iterations), residual $(r0.residual); incompressible ",
            "fractions $(round.(fr, digits=4)); ‖ν_T−ν_0‖∞ at kT=0.02,0.005,0.00125: $(round.(errs, sigdigits=3))")
    # percolation machinery: a horizontal band wraps in x only
    mk = falses(10, 10); mk[:, 4:5] .= true
    s = mask_stats(mk)
    @test s.wraps_x && !s.wraps_y && s.nclusters == 1 && s.area ≈ 0.2
    mk2 = falses(10, 10); mk2[3:5, 3:5] .= true; mk2[8, 8] = true
    s2 = mask_stats(mk2)
    @test !s2.wraps_x && !s2.wraps_y && s2.nclusters == 2
end

@testset "non-convexity guard" begin
    g = Grid(16, 16, 16.0, 16.0)
    efn = EnergyFunction([0.0, 1.0, 2.0], [0.0, -5.0, 1.0]; label="SYNTHETIC negative compressibility")
    @test_throws ErrorException solve_screening(g, zeros(16, 16), efn, 1.0)
    efw = EnergyFunction([0.0, 1.0, 2.0], [0.0, -0.05, 1.0]; label="SYNTHETIC weak negative compressibility")
    rng = MersenneTwister(3)
    V = 0.05 .* randn(rng, 16, 16)
    r = solve_screening(g, V, efw, 0.8; tol=1e-11)
    @test r.converged
end

end
println("dis-screening tests: $(round(time() - T0, digits=1)) s")
