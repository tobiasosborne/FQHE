# Tests for node dis-screening. Run: JULIA_NUM_THREADS=2 julia --project=. test/dis-screening/runtests.jl
# All energy functions here are SYNTHETIC test inputs (exact or simple pieces), never literature gaps.
include("../../src/dis-screening/dis-screening.jl")
using .DisScreening, Test, Random, QuadGK, FFTW

const T0 = time()

@testset "dis-screening" begin

@testset "energy function: table, jumps, primitive" begin
    ef = EnergyFunction([0.0, 0.5, 0.5, 1.0], [0.0, 0.1, 0.3, 0.6]; label="SYNTHETIC")
    @test jumps(ef)[1].ν == 0.5 && jumps(ef)[1].jump ≈ 0.2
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
        r = solve_screening(g, V, ef, ν̄; formfactor=ff, tol=1e-9)   # certified floor ≈ 2.4e-10 here (W_max/W_min ≈ 350)
        q = hypot(qx, qy)
        δ = -A / (ff(q) / q + sinv)          # exact δν amplitude: −V(q)/(W(q)+χ⁻¹)
        exact = [ν̄ + δ * cos(qx * x + qy * y) for x in xs, y in ys]
        @test r.converged
        @test maximum(abs.(r.ν .- exact)) < 1e-9
        @test sqrt(sum(abs2, r.ν .- exact)) <= r.dist_bound      # certificate is an upper bound
        @test sum(r.ν) / N^2 ≈ ν̄ atol = 1e-13
        # certificate validity far from convergence (few iterations): bound ≥ true ℓ2 error
        for mi in (3, 20, 60)
            rr = solve_screening(g, V, ef, ν̄; formfactor=ff, tol=1e-12, maxiter=mi, check_every=1)
            err2 = sqrt(sum(abs2, rr.ν .- exact))
            @test err2 <= rr.dist_bound
            println("    maxiter=$mi: true ℓ2 error $(round(err2, sigdigits=3)) ≤ bound $(round(rr.dist_bound, sigdigits=3))")
        end
        println("  linear mode [$name]: |δν| exact $(round(abs(δ),sigdigits=8)), bound $(round(r.dist_bound, sigdigits=3)), max err ",
                maximum(abs.(r.ν .- exact)), ", iters ", r.iterations)
    end
end

@testset "perfect screening (μ flat, no cusps): screened potential is constant" begin
    rng = MersenneTwister(7)
    L = 60.0; N = 64; g = Grid(N, N, L, L)
    R = DisScreening.random_donors(rng, g, 0.02)
    V = donor_potential(g, R, 6.0) .* 0.02      # weak enough that ν stays inside (0, 2)
    ef = EnergyFunction([0.0, 2.0], [0.3, 0.3]; label="SYNTHETIC flat μ")
    r = solve_screening(g, V, ef, 1.0; tol=1e-9)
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
        r = solve_screening(g1, V, ef, νs; tol=1e-7)
        @test r.converged
        pinned = abs.(r.ν[:, 1] .- νs) .<= r.dist_bound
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
    r0 = solve_screening(g, V, ef0, ν̄; tol=1e-8)
    @test r0.converged && r0.dist_bound < 1e-8 && r0.residual < 1e-8
    @test sum(r0.ν) / N^2 ≈ ν̄ atol = 1e-12
    @test 0 <= minimum(r0.ν) && maximum(r0.ν) <= 2
    # exactly pinned cells have w = λ − u inside their jump interval up to the coupled KKT residual;
    # the chemical mask may contain extra cells only where w is within that residual of an endpoint
    for J in jumps(ef0)
        mp = pinned_mask(r0, J.ν)
        mc = incompressible_mask(ef0, r0, J.ν; criterion=:chemical)
        w = r0.λ .- r0.u
        @test all((w[mp] .>= J.μL - 2r0.residual) .& (w[mp] .<= J.μR + 2r0.residual))
        extra = mc .& .!mp
        @test all(min.(abs.(w[extra] .- J.μL), abs.(w[extra] .- J.μR)) .<= 2r0.residual)
        @test incompressible_mask(ef0, r0, J.ν) == (abs.(r0.ν .- J.ν) .<= r0.dist_bound)
    end
    fr = [count(pinned_mask(r0, J.ν)) / N^2 for J in jumps(ef0)]
    @test fr[1] > 0 && fr[2] == 0     # at ν̄=0.4 the 1/3 cusp pins a finite area, ν=1 is not reached
    r9 = solve_screening(g, V, ef0, 0.9; tol=1e-8)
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
    # certificate validity: a loose solve's bound covers its distance to a tight solve
    rl = solve_screening(g, V, ef0, ν̄; tol=1e-3)
    dlt = sqrt(sum(abs2, rl.ν .- r0.ν))
    @test rl.converged && dlt <= rl.dist_bound + r0.dist_bound
    println("  loose solve: ‖ν_loose − ν_tight‖₂ = $(round(dlt, sigdigits=3)) ≤ $(round(rl.dist_bound + r0.dist_bound, sigdigits=3))")
    # temperature: T>0 solutions approach T=0 as kT → 0 (sup-norm), smoothly
    errs = Float64[]
    for kT in (0.02, 0.005, 0.00125)
        efT = thermal_smooth(ef0, kT)
        rT = solve_screening(g, V, efT, ν̄; tol=1e-6)
        @test rT.converged
        if kT == 0.005
            # T > 0 certificate validity (near-jump slopes ~ e^{Δ/2kT}): loose vs tight
            rTl = solve_screening(g, V, efT, ν̄; tol=1e-2)
            @test sqrt(sum(abs2, rTl.ν .- rT.ν)) <= rTl.dist_bound + rT.dist_bound
            println("  T>0 kT=$kT: tight bound $(round(rT.dist_bound, sigdigits=3)), strict fixed-field ",
                    "residual $(round(rT.residual_strict, sigdigits=3)) E_C, coupled KKT $(round(rT.residual, sigdigits=3)) E_C, ",
                    "loose-vs-tight ℓ2 $(round(sqrt(sum(abs2, rTl.ν .- rT.ν)), sigdigits=3)) ≤ $(round(rTl.dist_bound + rT.dist_bound, sigdigits=3))")
        end
        push!(errs, maximum(abs.(rT.ν .- r0.ν)))
    end
    @test errs[1] > errs[2] > errs[3]
    println("  donors 64²: T=0 iters $(r0.iterations), dist bound $(r0.dist_bound), KKT $(r0.residual); pinned ",
            "fractions $(round.(fr, digits=4)); ‖ν_T−ν_0‖∞ at kT=0.02,0.005,0.00125: $(round.(errs, sigdigits=3))")
    # percolation machinery: a horizontal band wraps in x only
    mk = falses(10, 10); mk[:, 4:5] .= true
    s = mask_stats(mk)
    @test s.wraps_x && !s.wraps_y && s.nclusters == 1 && s.area ≈ 0.2
    mk2 = falses(10, 10); mk2[3:5, 3:5] .= true; mk2[8, 8] = true
    s2 = mask_stats(mk2)
    @test !s2.wraps_x && !s2.wraps_y && s2.nclusters == 2
end

@testset "non-convexity guard (H4 on every nonzero mode)" begin
    g = Grid(16, 16, 16.0, 16.0)
    Wmin, Wmax = kernel_bounds(DisScreening.kernel(g))
    @test Wmin ≈ 1 / (2π * sqrt(2) * 8 / 16) rtol = 1e-12     # corner mode q = π√2 (h = 1)
    efn = EnergyFunction([0.0, 1.0, 2.0], [0.0, -5.0, 1.0]; label="SYNTHETIC negative compressibility")
    @test 5.0 > Wmin                                          # |dμ/dν| = 5 vs W_min ≈ 0.2251
    @test_throws ErrorException solve_screening(g, zeros(16, 16), efn, 1.0)
    # c = W_min exactly: convex but not strongly convex; refused (acceptance needs c < W_min)
    efc = EnergyFunction([0.0, 1.0, 2.0], [0.0, -Wmin, 1.0]; label="SYNTHETIC c = W_min")
    @test_throws ErrorException solve_screening(g, zeros(16, 16), efc, 1.0)
    # review round 1, issue 3: a nonpositive retained multiplier must be refused
    g4 = Grid(4, 1, 2π, 1.0)
    flat = EnergyFunction([0.0, 2.0], [0.0, 0.0]; label="SYNTHETIC flat")
    ffneg(q) = q < 1.5 ? 1.0 : -1.0                           # W(1) = 1, W(2) = −1/2
    @test_throws ErrorException solve_screening(g4, zeros(4, 1), flat, 1.0; formfactor=ffneg)
    @test_throws ErrorException solve_screening(g4, zeros(4, 1), flat, 1.0; formfactor=q -> q < 1.5 ? 1.0 : NaN)
    @test_throws ErrorException solve_screening(g4, zeros(4, 1), flat, 1.0; formfactor=q -> q < 1.5 ? 1.0 : 0.0)
    # …and the alternating perturbation that would have lowered G there:
    trial = reshape([1.5, 0.5, 1.5, 0.5], :, 1)
    @test energy(flat, trial, -0.5 .* (trial .- 1), zeros(4, 1)) ≈ -0.0625
    efw = EnergyFunction([0.0, 1.0, 2.0], [0.0, -0.05, 1.0]; label="SYNTHETIC weak negative compressibility")
    rng = MersenneTwister(3)
    V = 0.05 .* randn(rng, 16, 16)
    r = solve_screening(g, V, efw, 0.8; tol=1e-10)
    @test r.converged
end

@testset "certificate: review round-1 counterexamples (issue 1)" begin
    # three-cell torus, W(q=1) = 1 (K = projector onto mean zero); μ slope 100 below ν = 1, flat above
    δ = 1e-12
    v = reshape([0.5, 0.5, 1.5], :, 1); ν̄ = sum(v) / 3
    ef = EnergyFunction([0.0, 1.0, 2.0], [0.0, 100.0, 100.0]; label="SYNTHETIC")
    g = Grid(3, 1, 2π, 1.0)
    u = reshape([-50 + 75δ, -50 + 75δ, -100.0], :, 1)
    V = u .- (v .- ν̄)
    # exact minimiser: η₃ = 150δ/103, η₁ = η₂ = −η₃/2 (coupled KKT with neutrality)
    η3 = 150δ / 103
    exact = v .+ reshape([-η3 / 2, -η3 / 2, η3], :, 1)
    @test el_residual(ef, v, u; δν=δ)[1] == 0.0                # old relaxed rule: false pass
    @test el_residual(ef, v, u)[1] ≈ 37.5δ rtol = 1e-3        # strict fixed-field residual
    cv = certify_point(g, V, ef, ν̄, v)
    @test cv.dist_in >= sqrt(sum(abs2, v .- exact))           # bound covers the true distance
    @test cv.dist_in > maximum(abs.(v .- exact)) > 1e-12      # so tol = 1e-12 is NOT certified at v
    r = solve_screening(g, V, ef, ν̄; tol=1e-12, ν0=v)
    @test r.converged
    @test sqrt(sum(abs2, r.ν .- exact)) <= r.dist_bound
    println("  3-cell: old relaxed residual 0; new bound at v $(round(cv.dist_in, sigdigits=3)) ≥ true ",
            "$(round(sqrt(sum(abs2, v .- exact)), sigdigits=3)); solved: error ",
            "$(round(sqrt(sum(abs2, r.ν .- exact)), sigdigits=3)) ≤ $(round(r.dist_bound, sigdigits=3))")
    # descending branch, uniform exact solution: certified, and the local diagnostic no longer
    # reverses the interval endpoints
    g2 = Grid(2, 1, 2π, 1.0)
    wn = EnergyFunction([0.0, 1.0, 2.0], [0.0, -0.5, 0.5]; label="SYNTHETIC descending")
    r2 = solve_screening(g2, zeros(2, 1), wn, 0.5; tol=1e-13, ν0=fill(0.5, 2, 1))
    @test r2.converged && r2.residual_strict == 0 && r2.residual_local == 0 && all(r2.ν .== 0.5)
end

@testset "FFT rounding model vs BigFloat direct DFT" begin
    rng = MersenneTwister(5)
    for (Nx, Ny) in ((6, 10), (8, 8), (9, 1))
        g = Grid(Nx, Ny, 7.0, 5.0)
        W = DisScreening.kernel(g; formfactor=fang_howard(0.9))
        x = 2 .* rand(rng, Nx, Ny)
        C = DisScreening.Convolver(g, W)
        ψ = DisScreening.apply!(zeros(Nx, Ny), C, x)
        # exact K x in BigFloat: K = F⁻¹ diag(W(q)) F over the full grid
        setprecision(256) do
            qxs = [2big(π) * (k <= Nx ÷ 2 ? k : k - Nx) / big(7) for k in 0:Nx-1]
            qys = [2big(π) * (k <= Ny ÷ 2 ? k : k - Ny) / big(5) for k in 0:Ny-1]
            ff = fang_howard(big(0.9))
            Wf(a, b) = (q = sqrt(qxs[a]^2 + qys[b]^2); q == 0 ? big(0) : ff(q) / q)
            xh = [sum(big(x[i, j]) * cis(-2big(π) * ((a - 1) * (i - 1) / big(Nx) + (b - 1) * (j - 1) / big(Ny)))
                      for i in 1:Nx, j in 1:Ny) for a in 1:Nx, b in 1:Ny]
            ex = [real(sum(Wf(a, b) * xh[a, b] * cis(2big(π) * ((a - 1) * (i - 1) / big(Nx) + (b - 1) * (j - 1) / big(Ny)))
                           for a in 1:Nx, b in 1:Ny)) / (Nx * Ny) for i in 1:Nx, j in 1:Ny]
            err = Float64(sqrt(sum(abs2, big.(ψ) .- ex)))
            model = DisScreening.fft_err_model(Nx * Ny, maximum(W), sqrt(sum(abs2, x)))
            @test err <= model
            println("  FFT $(Nx)×$(Ny): actual ‖δψ‖₂ = $(round(err, sigdigits=3)), model $(round(model, sigdigits=3))")
        end
    end
end

@testset "T = 0 mask: filling criterion (review round 1, issue 2)" begin
    # exact two-cell solution with fillings (0.25, 0.75) for a cusp at 0.5 and w at the endpoints
    g = Grid(2, 1, 2π, 1.0)
    flat_cusp = EnergyFunction([0.0, 0.5, 0.5, 1.0], [0.0, 0.0, 0.125, 0.125]; label="SYNTHETIC")
    r = solve_screening(g, reshape([0.25, -0.375], :, 1), flat_cusp, 0.5; tol=1e-12)
    @test r.converged && maximum(abs.(vec(r.ν) .- [0.25, 0.75])) < 1e-12
    mf = incompressible_mask(flat_cusp, r, 0.5)                  # :filling (T = 0 default)
    @test !any(mf) && !mask_stats(mf).wraps_x
    mc = incompressible_mask(flat_cusp, r, 0.5; criterion=:chemical)
    @test all(mc)     # chemical-potential criterion marks unpinned endpoint cells: not a T=0 measure
    st = incompressible_stats(flat_cusp, r)
    @test st[1].area == 0 && !st[1].wraps_x && st[1].area_exact == 0
    # explicit absent rows for fillings without a jump
    st2 = incompressible_stats(flat_cusp, r; fillings=[0.5, 0.25])
    @test st2[2].present == false && isnan(st2[2].area) && st2[2].jump == 0
end

@testset "energy-function file format v1" begin
    dir = mktempdir()
    ef = add_jump(ef_from_dos_boxes([0.0, 1.0], [0.2, 0.2], [1.0, 1.0]; label="SYNTHETIC two boxes"), 1 / 3, 0.05)
    path = joinpath(dir, "ef.csv")
    write_energy_function(path, ef; kT_EC=0.0, source="test", extra=Dict{String,Any}("B_T" => 5.0))
    ef2, meta = load_energy_function(path)
    @test ef2.ν == ef.ν && ef2.μL[2:end] == ef.μL[2:end] && ef2.μR[1:end-1] == ef.μR[1:end-1]
    @test meta["format"] == "dis-screening energy-function v1" && meta["kT_EC"] == 0.0 && meta["B_T"] == 5.0
    bad = joinpath(dir, "bad.csv")
    open(bad, "w") do io; println(io, "# mu_unit = \"meV\"\nnu,mu\n0,0\n1,1"); end
    @test_throws ErrorException load_energy_function(bad)
    efb, _ = load_energy_function(bad; strict=false)
    @test efb.ν == [0.0, 1.0]
end

end
println("dis-screening tests: $(round(time() - T0, digits=1)) s")
