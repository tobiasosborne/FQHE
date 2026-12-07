# Tests for node dis-screening. Run: JULIA_NUM_THREADS=2 julia --project=. test/dis-screening/runtests.jl
# All energy functions here are SYNTHETIC test inputs (exact or simple pieces), never literature gaps.
include("../../src/dis-screening/dis-screening.jl")
using .DisScreening, Test, Random, QuadGK, FFTW

const T0 = time()
const DS = DisScreening

# error message of a refusal (nothing if f() does not throw)
refusal(f) = try f(); nothing catch e; e isa ErrorException ? e.msg : rethrow() end
isdomain(f) = (m = refusal(f); m !== nothing && startswith(m, "outside the declared domain"))

# 256-bit reference: K x = F⁻¹ diag(W) F x over the full grid, separable direct DFT (Lx, Ly box lengths)
function bigK(x::AbstractMatrix, Lx, Ly, ffb)
    Nx, Ny = size(x)
    setprecision(256) do
        Tx = [cis(-2big(π) * (a - 1) * (i - 1) / big(Nx)) for a in 1:Nx, i in 1:Nx]
        Ty = [cis(-2big(π) * (b - 1) * (j - 1) / big(Ny)) for j in 1:Ny, b in 1:Ny]
        xh = Tx * Complex{BigFloat}.(big.(x)) * Ty
        qxs = [2big(π) * (k <= Nx ÷ 2 ? k : k - Nx) / big(Lx) for k in 0:Nx-1]
        qys = [2big(π) * (k <= Ny ÷ 2 ? k : k - Ny) / big(Ly) for k in 0:Ny-1]
        M = [(q = sqrt(qxs[a]^2 + qys[b]^2); q == 0 ? big(0) : ffb(q) / q) * xh[a, b] for a in 1:Nx, b in 1:Ny]
        y = permutedims(conj.(Tx)) * M * conj.(permutedims(Ty))
        real.(y) ./ (Nx * Ny)
    end
end
# 256-bit subdifferential of the table at a Float64 filling (exact breakpoint ⇒ jump interval)
function bigsub(ef, v::Float64)
    k = searchsortedlast(ef.ν, v)
    ef.ν[k] == v && return (big(ef.μL[k]), big(ef.μR[k]))
    m = big(ef.μR[k]) + (big(ef.μL[k+1]) - big(ef.μR[k])) / (big(ef.ν[k+1]) - big(ef.ν[k])) * (big(v) - big(ef.ν[k]))
    (m, m)
end
# least sup-norm KKT violation over constant λ of the returned filling, all in 256 bits:
# ½ max(0, max_i(u_i+lo_i) − min_i(u_i+hi_i)),  u = K ν + V
function true_kkt(ef, ν::AbstractMatrix, V, Lx, Ly, ffb)
    u = setprecision(256) do; bigK(ν, Lx, Ly, ffb) .+ big.(V); end
    setprecision(256) do
        lo = [bigsub(ef, ν[i])[1] + u[i] for i in eachindex(ν)]
        hi = [bigsub(ef, ν[i])[2] + u[i] for i in eachindex(ν)]
        Float64(max(big(0), (maximum(lo) - minimum(hi)) / 2))
    end
end

# 256-bit KKT violation AT A GIVEN MULTIPLIER λ: max_i dist(λ − u_i, [lo_i, hi_i]), u = Kν + V (exact Hartree)
function kkt_at_λ(ef, ν::AbstractMatrix, V, λ::Float64, Lx, Ly, ffb)
    setprecision(256) do
        u = bigK(ν, Lx, Ly, ffb) .+ big.(V)
        m = big(0)
        for i in eachindex(ν)
            lo, hi = bigsub(ef, ν[i]); w = big(λ) - u[i]
            m = max(m, lo - w, w - hi)
        end
        Float64(m)
    end
end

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
    @test r0.converged && r0.dist_bound < 1e-8 && r0.residual < 1e-8 && r0.residual_update <= r0.residual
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

@testset "FFT rounding model vs BigFloat direct DFT (empirical model, small-grid checks)" begin
    rng = MersenneTwister(5)
    for (Nx, Ny, Lx, Ly) in ((6, 10, 7.0, 5.0), (8, 8, 7.0, 5.0), (9, 1, 7.0, 5.0), (32, 24, 30.0, 20.0), (96, 64, 60.0, 40.0))
        g = Grid(Nx, Ny, Lx, Ly)
        W = DisScreening.kernel(g; formfactor=fang_howard(0.9))
        x = 2 .* rand(rng, Nx, Ny)
        C = DisScreening.Convolver(g, W)
        ψ = DisScreening.apply!(zeros(Nx, Ny), C, x)
        ex = bigK(x, Lx, Ly, fang_howard(big(0.9)))
        err = Float64(sqrt(sum(abs2, big.(ψ) .- ex)))
        model = DisScreening.fft_err_model(Nx * Ny, maximum(W), sqrt(sum(abs2, x)))
        @test err <= model
        println("  FFT $(Nx)×$(Ny): actual ‖δψ‖₂ = $(round(err, sigdigits=3)), model $(round(model, sigdigits=3)) (ratio $(round(model / err, sigdigits=3)))")
    end
end

@testset "scaled norms (no underflow of squares)" begin
    @test DisScreening.l2([1e-200, 1e-200]) ≈ sqrt(2) * 1e-200 rtol = 1e-15
    @test DisScreening.l2([3e200, 4e200]) ≈ 5e200 rtol = 1e-15
    @test DisScreening.l2(zeros(5)) == 0 && DisScreening.l2(Float64[]) == 0
    v = randn(MersenneTwister(1), 1000) .* 1e-170
    @test DisScreening.l2(v) ≈ sqrt(sum(abs2, big.(v))) rtol = 1e-14
    # the round-2 reproducer: 4-cell torus, W(1)=1, W(2)=1/4, flat μ, solution uniform at ν̄ = m = 2⁻⁶⁰⁰.
    # It is outside the declared domain (table range, ν̄ margin): refused, not mis-certified.
    mode = reshape([1.0, -1.0, 1.0, -1.0], :, 1)
    g4 = Grid(4, 1, 2π, 1.0)
    micro = 2.0^-600
    micro_ff(q) = q * (q < 1.5 ? 1.0 : 0.25)
    @test isdomain(() -> solve_screening(g4, zeros(4, 1), EnergyFunction([0.0, 4micro], [0.0, 0.0]), micro;
                                         formfactor=micro_ff, ν0=micro .+ (micro / 2) * mode, maxiter=1, check_every=1, tol=2.0^-620))
    # inside the domain with tiny V (squares of the step underflow): bound ≥ true error, never a false pass.
    # ν̄ = 0 in the middle of [−1, 1]; exact solution of the linear problem (μ flat): ν = −V/W.
    ef = EnergyFunction([-1.0, 1.0], [0.0, 0.0]; label="SYNTHETIC flat")
    for amp in (1e-170, 1e-150, 1e-100)
        V = amp .* mode
        r = solve_screening(g4, V, ef, 0.0; formfactor=micro_ff, tol=1e-15, maxiter=3, check_every=1, ν0=zeros(4, 1))
        exact = -amp .* mode ./ [1.0, 0.25, 1.0, 0.25] .* 0 .- amp .* mode   # mode (1,−1,1,−1) is the q=2 eigenvector, W=1/4·… see below
        # eigenvalue of the alternating mode: q = 2 → W = micro_ff(2)/2 = 0.25·2/2 = 0.25
        exact = -amp .* mode ./ 0.25
        err = sqrt(sum(abs2, BigFloat.(r.ν) .- BigFloat.(exact)))
        @test Float64(err) <= r.dist_bound
        @test !isnan(r.dist_bound) && r.dist_bound > 0
    end
end

@testset "KKT bound includes rounding (round-2 issue 2): steep branch" begin
    # ramp of slope 1e10 (width 2e-11 around 1/2); three cells W(1)=1 (K = projector on mean zero)
    w = 1e-11
    ef = EnergyFunction([0.0, 0.5 - w, 0.5 + w, 1.0], [-0.1, -0.1, 0.1, 0.1]; label="SYNTHETIC steep ramp")
    @test DisScreening.slope(ef, 2) ≈ 1e10 rtol = 1e-6
    g3 = Grid(3, 1, 2π, 1.0)
    V = reshape([-0.04, 0.01, 0.03], :, 1)
    r = solve_screening(g3, V, ef, 0.5; ν0=fill(0.5, 3, 1), tol=1e-12)
    ν = vec(r.ν)
    @test r.converged && all(0 .< abs.(ν .- 0.5) .< w)           # all cells inside the ramp
    # independent 256-bit evaluation of the KKT violation at the returned filling
    ff1(q) = one(q)
    t = true_kkt(ef, r.ν, V, 2π, 1.0, ff1)
    println("  steep ramp (slope 1e10): reported bound $(r.residual), true least KKT violation $t, update identity $(r.residual_update), strict diagnostic $(r.residual_strict)")
    @test t <= r.residual                                      # the bound covers the 256-bit value
    @test t > 1e-8                                             # rounding of ν IS visible here (slope·ulp)
    @test r.residual_update < t                                # the update identity alone would NOT cover it (diagnostic only)
    # nonlinear small torus, T = 0 (cusp) and T > 0 (H5): bound vs 256-bit value
    rng = MersenneTwister(21)
    Lx, Ly = 7.0, 5.0
    gs = Grid(6, 10, Lx, Ly)
    Vs = 0.35 .* randn(rng, 6, 10)
    ef0 = add_jump(ef_from_dos_boxes([0.0, 0.5], [0.1, 0.1], [1.0, 1.0]; label="SYNTHETIC two levels"), 1 / 3, 0.05)
    for (efc, nm) in ((ef0, "T=0"), (thermal_smooth(ef0, 0.01), "kT=0.01"))
        rs = solve_screening(gs, Vs, efc, 0.4; formfactor=fang_howard(0.9), tol=1e-10)
        ts = true_kkt(efc, rs.ν, Vs, Lx, Ly, fang_howard(big(0.9)))
        @test rs.converged && ts <= rs.residual
        println("  6×10 $nm: KKT bound $(rs.residual) ≥ 256-bit value $ts (update $(rs.residual_update)); pinned cells $(count(pinned_mask(rs, 1/3)))")
    end
end

@testset "T = 0 mask: area only, no connectivity (review round 1 issue 2; dis-screening-2 ruling)" begin
    # exact two-cell solution with fillings (0.25, 0.75) for a cusp at 0.5 and w at the endpoints
    g = Grid(2, 1, 2π, 1.0)
    flat_cusp = EnergyFunction([0.0, 0.5, 0.5, 1.0], [0.0, 0.0, 0.125, 0.125]; label="SYNTHETIC")
    r = solve_screening(g, reshape([0.25, -0.375], :, 1), flat_cusp, 0.5; tol=1e-12)
    @test r.converged && maximum(abs.(vec(r.ν) .- [0.25, 0.75])) < 1e-12
    mf = incompressible_mask(flat_cusp, r, 0.5)                  # :filling (T = 0 default)
    @test !any(mf)
    mc = incompressible_mask(flat_cusp, r, 0.5; criterion=:chemical)
    @test all(mc)     # chemical-potential criterion marks unpinned endpoint cells: not a T=0 measure
    st = incompressible_stats(flat_cusp, r)
    @test st[1].area == 0 && st[1].area_exact == 0
    @test keys(st[1]) == (:νf, :jump, :present, :area, :area_exact)        # no cluster / wrapping fields
    # connectivity does not live here any more (th-spanning)
    @test !isdefined(DisScreening, :clusters) && !isdefined(DisScreening, :mask_stats)
    # explicit absent rows for fillings without a jump
    st2 = incompressible_stats(flat_cusp, r; fillings=[0.5, 0.25])
    @test st2[2].present == false && isnan(st2[2].area) && st2[2].jump == 0
    # round-2 issue 3 example: uniform exact solution at ν̄ = 0.5 + 1e-10 on a 4×4 grid, W_min = 1e-4:
    # the tolerance mask (|ν − ν_f| ≤ D) is a superset of possibly pinned cells; area_exact = 0.
    r2 = solve_screening(Grid(4, 4, 2π, 2π), zeros(4, 4), flat_cusp, 0.5000000001;
                         formfactor=q -> q * (q < 2.5 ? 1.0 : 1e-4))
    s2 = incompressible_stats(flat_cusp, r2)[1]
    @test r2.converged && all(==(0.5000000001), r2.ν) && s2.area_exact == 0 && s2.area == 1
    println("  near-cusp uniform solution: D = $(r2.dist_bound) ≥ |ν − ν_f| = 1e-10 so the declared area is $(s2.area) (a superset conditional on D), exactly pinned $(s2.area_exact)")
end

@testset "table constructor: exactly non-negative jumps (round-2 issue 4)" begin
    for J in (-2.0^-55, -1e-300, -1e-12)
        @test_throws ErrorException EnergyFunction([0.0, 0.5, 0.5, 1.0], [0.0, 0.0, J, J]; label="neg")
    end
    ef0 = EnergyFunction([0.0, 0.5, 0.5, 1.0], [0.0, 0.0, 0.0, 0.0]; label="zero jump ok")
    @test isempty(jumps(ef0; mingap=0.0))
    # the round-2 reproducer table would have been solved with converged=true at the wrong uniform minimiser
    @test_throws ErrorException EnergyFunction([0.0, 0.5, 0.5, 1.0], [0.0, 0.0, -2.0^-55, -2.0^-55])
    # a jump of 1e-8 (the smallest allowed) is solved correctly: two cells, exact minimiser d = a − Δ/2
    Δ = 1e-8
    cusp = EnergyFunction([0.0, 0.5, 0.5, 1.0], [0.0, 0.0, Δ, Δ]; label="SYNTHETIC tiny jump")
    g2 = Grid(2, 1, 2π, 1.0)
    d_exact = 2.0^-40
    a = Δ / 2 + d_exact
    r = solve_screening(g2, reshape([-a, a], :, 1), cusp, 0.5; ν0=fill(0.5, 2, 1), tol=1e-12)
    ex = [0.5 + d_exact, 0.5 - d_exact]
    @test r.converged && sqrt(sum(abs2, vec(r.ν) .- ex)) <= r.dist_bound && maximum(abs.(vec(r.ν) .- ex)) < 1e-12
    # a jump below the stated minimum and one above the maximum are refused by the domain check
    for J in (5e-9, 2.0^-55, 101.0)
        efj = EnergyFunction([0.0, 0.5, 0.5, 1.0], [0.0, 0.0, J, J]; label="out of domain")
        @test isdomain(() -> solve_screening(g2, zeros(2, 1), efj, 0.5))
    end
    @test_throws ErrorException EnergyFunction([0.0, 0.0, 1.0], [0.0, 1.0, 2.0])         # jump at the box end
    @test_throws ErrorException EnergyFunction([0.0, 1.0, 1.0], [0.0, 1.0, 2.0])
    @test_throws ErrorException EnergyFunction([0.0, NaN], [0.0, 1.0])
    @test_throws ErrorException EnergyFunction([0.0, 1.0], [0.0, Inf])
    @test_throws ErrorException EnergyFunction([0.0, 1.0, 0.5], [0.0, 1.0, 2.0])
end

@testset "energy-function file format v1: strict schema" begin
    dir = mktempdir()
    ef = add_jump(ef_from_dos_boxes([0.0, 1.0], [0.2, 0.2], [1.0, 1.0]; label="SYNTHETIC two boxes"), 1 / 3, 0.05)
    path = joinpath(dir, "ef.csv")
    write_energy_function(path, ef; kT_EC=0.0, source="test", extra=Dict{String,Any}("B_T" => 5.0))
    ef2, meta = load_energy_function(path)
    @test ef2.ν == ef.ν && ef2.μL[2:end] == ef.μL[2:end] && ef2.μR[1:end-1] == ef.μR[1:end-1]
    @test meta["format"] == "dis-screening energy-function v1" && meta["kT_EC"] == 0.0 && meta["B_T"] == 5.0
    good = read(path, String)
    hdr = "# format = \"dis-screening energy-function v1\"\n# quantity = \"mu\"\n# mu_unit = \"E_C\"\n# kT_EC = 0.0\n# label = \"x\"\n# source = \"s\"\n"
    mk(name, text) = (f = joinpath(dir, name); write(f, text); f)
    # each of these must be refused in strict mode (round-2 issue 4: header, kT, rectangular mu_err, …)
    bad = Dict(
        "wrong unit" => replace(good, "mu_unit = \"E_C\"" => "mu_unit = \"meV\""),
        "wrong format" => replace(good, "dis-screening energy-function v1" => "v2"),
        "no header line" => replace(good, "nu,mu\n" => ""),
        "kT string" => replace(good, "kT_EC = 0.0" => "kT_EC = \"cold\""),
        "kT negative" => replace(good, "kT_EC = 0.0" => "kT_EC = -0.01"),
        "kT NaN" => replace(good, "kT_EC = 0.0" => "kT_EC = nan"),
        "kT bool" => replace(good, "kT_EC = 0.0" => "kT_EC = true"),
        "kT missing" => join(filter(l -> !startswith(l, "# kT_EC"), split(good, '\n')), '\n'),
        "label empty" => replace(good, r"# label = \".*\"" => "# label = \"\""),
        "B_T negative" => replace(good, "B_T = 5.0" => "B_T = -5.0"),
        "B_T string" => replace(good, "B_T = 5.0" => "B_T = \"five\""),
        "bad header" => replace(good, "nu,mu\n" => "mu,nu\n"),
        "partial mu_err" => replace(good, "nu,mu\n" => "nu,mu,mu_err\n"),
        "ragged rows" => replace(good, "nu,mu\n" => "nu,mu,mu_err\n") * "",
        "NaN value" => good * "2.0,NaN\n",
        "Inf value" => good * "2.0,Inf\n",
        "text value" => good * "2.0,abc\n",
        "extra column" => good * "3.0,1.0,0.1\n",
        "single row" => hdr * "nu,mu\n0.0,0.0\n",
        "negative mu_err" => hdr * "nu,mu,mu_err\n0.0,0.0,-0.1\n1.0,1.0,0.1\n",
        "negative jump" => hdr * "nu,mu\n0.0,0.0\n0.5,0.1\n0.5,0.0\n1.0,1.0\n",
        "unsorted" => hdr * "nu,mu\n0.0,0.0\n1.0,1.0\n0.5,0.5\n",
    )
    for (name, text) in bad
        @test_throws ErrorException load_energy_function(mk("bad.csv", text))
    end
    # mu_err given for only the first row
    @test_throws ErrorException load_energy_function(mk("e1.csv", hdr * "nu,mu,mu_err\n0.0,0.0,0.1\n1.0,1.0\n"))
    # a valid minimal file, with and without mu_err
    efm, mm = load_energy_function(mk("ok.csv", hdr * "nu,mu,mu_err\n0.0,0.0,0.1\n1.0,1.0,0.2\n"))
    @test efm.ν == [0.0, 1.0] && mm["mu_err"] == [0.1, 0.2]
    @test load_energy_function(mk("ok2.csv", hdr * "nu,mu\n0.0,0.0\n1.0,1.0\n"))[1].ν == [0.0, 1.0]
    # non-strict mode still parses plain tables, but non-finite numbers are never accepted
    open(mk("ns.csv", ""), "w") do io; println(io, "# mu_unit = \"meV\"\nnu,mu\n0,0\n1,1"); end
    @test load_energy_function(joinpath(dir, "ns.csv"); strict=false)[1].ν == [0.0, 1.0]
    @test_throws ErrorException load_energy_function(mk("ns2.csv", "nu,mu\n0,0\n1,NaN\n"); strict=false)
    # all 78 draft cl-gaps tables load strictly and sit inside the table domain
    gdir = joinpath(@__DIR__, "..", "..", "runs", "cl-gaps", "T-A")
    files = sort(filter(p -> startswith(basename(p), "mu_B") && endswith(p, ".csv"), readdir(gdir; join=true)))
    n_ok = 0
    for f in files
        e, m = load_energy_function(f; strict=true)
        check_table_domain(e)
        @test m["kT_EC"] == 0 && m["B_T"] > 0 && e.ν[1] == 0.0 && e.ν[end] == 2.5
        n_ok += 1
    end
    @test n_ok >= 78
end

@testset "declared domain: refusals at the boundary" begin
    g = Grid(16, 16, 32.0, 32.0)
    flat = EnergyFunction([0.0, 2.0], [0.0, 0.0]; label="SYNTHETIC flat")
    V0 = zeros(16, 16)
    ok() = solve_screening(g, V0, flat, 1.0; tol=1e-6)
    @test ok().converged                                                      # baseline is inside
    # grid: cells, box length, cell size
    @test isdomain(() -> solve_screening(Grid(1, 1, 8.0, 8.0), zeros(1, 1), flat, 1.0))
    @test isdomain(() -> solve_screening(Grid(4, 4, 0.5, 8.0), zeros(4, 4), flat, 1.0))
    @test isdomain(() -> solve_screening(Grid(1000, 1, 1.0, 1.0), zeros(1000, 1), flat, 1.0))     # h = 1e-3
    @test isdomain(() -> solve_screening(Grid(4, 4, 1e5, 1e5), zeros(4, 4), flat, 1.0))           # h = 2.5e4
    @test isdomain(() -> check_problem_domain(Grid(2^13, 2^12, 1e5, 1e5), zeros(2, 1), flat, 1.0, 0.1, 10.0, 0.0))
    # potential
    @test isdomain(() -> solve_screening(g, fill(2e3, 16, 16), flat, 1.0))
    @test isdomain(() -> solve_screening(g, fill(NaN, 16, 16), flat, 1.0))
    # table: range, |ν|, |μ|, jumps, slopes (both ends)
    @test isdomain(() -> solve_screening(g, V0, EnergyFunction([0.0, 0.05], [0.0, 0.0]), 0.025))
    @test isdomain(() -> solve_screening(g, V0, EnergyFunction([-200.0, 200.0], [0.0, 0.0]), 0.0))
    @test isdomain(() -> solve_screening(g, V0, EnergyFunction([0.0, 2.0], [0.0, 2e3]), 1.0))
    @test isdomain(() -> check_table_domain(EnergyFunction([0.0, 0.5, 0.5, 1.0], [0.0, 0.0, 1e-9, 1e-9])))
    @test isdomain(() -> check_table_domain(EnergyFunction([0.0, 1.0, 2.0], [0.0, -200.0, -200.0])))   # slope −200
    @test isdomain(() -> check_table_domain(EnergyFunction([0.0, 1e-15, 0.5, 1.0], [0.0, 1.0, 1.0, 1.0])))  # slope 1e15
    check_table_domain(EnergyFunction([0.0, 1.0, 2.0], [0.0, -99.0, -99.0]))                           # slope −99 inside
    check_table_domain(EnergyFunction([0.0, 1e-13, 0.5, 1.0], [0.0, 1.0, 1.0, 1.0]))                   # slope 1e13 inside
    # filling and tolerance
    @test isdomain(() -> solve_screening(g, V0, flat, 1e-7))
    @test isdomain(() -> solve_screening(g, V0, flat, 2.0 - 1e-7))
    @test isdomain(() -> solve_screening(g, V0, flat, 1.0; tol=1e-16))
    @test isdomain(() -> solve_screening(g, V0, flat, 1.0; tol=2.0))
    @test isdomain(() -> solve_screening(g, V0, flat, 1.0; ν0=zeros(3, 3)))
    @test isdomain(() -> solve_screening(g, V0, flat, 5.0))                                  # outside the table
    # kernel multipliers and the contraction gap
    g4 = Grid(4, 1, 2π, 1.0)
    f0 = EnergyFunction([0.0, 2.0], [0.0, 0.0])
    @test isdomain(() -> solve_screening(g4, zeros(4, 1), f0, 1.0; formfactor=q -> 1e-9))            # W_max < 1e-5
    @test isdomain(() -> solve_screening(g4, zeros(4, 1), f0, 1.0; formfactor=q -> 1e6))             # W_max > 1e4
    @test isdomain(() -> solve_screening(g4, zeros(4, 1), f0, 1.0; formfactor=q -> q * (q < 1.5 ? 9e3 : 1.1e-5)))   # κ gap
    r = solve_screening(g4, zeros(4, 1), f0, 1.0; formfactor=q -> q * (q < 1.5 ? 1.0 : 1e-3))      # ratio 1e3, inside
    @test r.converged
    # temperature of the H5 smoothing
    efb = ef_from_dos_boxes([0.0, 1.0], [0.2, 0.2], [1.0, 1.0]; label="SYNTHETIC")
    @test isdomain(() -> thermal_smooth(efb, 1e-7))
    @test isdomain(() -> thermal_smooth(efb, 0.6))
    @test isdomain(() -> thermal_smooth(efb, NaN))
    # the nonzero-mode and c < W_min refusals (H4) are unchanged
    @test_throws ErrorException solve_screening(g4, zeros(4, 1), f0, 1.0; formfactor=q -> q < 1.5 ? 1.0 : -1.0)
end

@testset "real draft tables (cl-gaps T-A, csathy-711): inside the domain, 4 µm tile" begin
    root = joinpath(@__DIR__, "..", "..")
    mat = DS.load_materials(joinpath(root, "data", "materials", "gaas.toml"))
    sc = DS.scales(mat, 5.0)
    width = 49.0 / sc.ℓ_nm
    # square-well e–e form factor (sp-solver distance density), by quadrature
    ffw(q) = first(quadgk(x -> exp(-q * width * x) * 2 * ((1 - x) * (1 + 0.5cos(2π * x)) + 0.75 / π * sin(2π * x)), 0.0, 1.0; rtol=1e-10))
    steps, ms = load_energy_function(joinpath(root, "runs", "cl-gaps", "T-A", "mu_B5.00T_steps.csv"))
    central, _ = load_energy_function(joinpath(root, "runs", "cl-gaps", "T-A", "mu_B5.00T_central.csv"))
    for (n, tab, nm) in ((64, steps, "steps"), (8, central, "central"))
        grid = Grid(n, n, 4000 / sc.ℓ_nm, 4000 / sc.ℓ_nm)
        V = [0.42cospi(2i / n) + 0.23cospi(4j / n) for i in 0:n-1, j in 0:n-1]
        r = solve_screening(grid, V, tab, ms["nu_bar"]; formfactor=ffw, tol=1e-7, maxiter=10000)
        @test r.converged && r.residual < 1e-6
        println("  B=5 T $nm $(n)²: converged in $(r.iterations) its, D = $(r.dist_bound), KKT bound $(r.residual) E_C")
    end
    # central table on 64² violates H4 (negative compressibility vs W_min) and is refused as such
    grid = Grid(64, 64, 4000 / sc.ℓ_nm, 4000 / sc.ℓ_nm)
    @test occursin("H4 fails", something(refusal(() -> solve_screening(grid, zeros(64, 64), central, ms["nu_bar"]; formfactor=ffw)), ""))
    # the csathy-711 temperature (7.6 mK): kT/E_C ≈ 6e-5 at 5 T, H5 smoothing of the steps table, 64²
    kT = DS.K_B * 0.0076 / DS.MEV / sc.EC_meV
    @test DOMAIN.kT[1] <= kT <= DOMAIN.kT[2]
    efT = thermal_smooth(steps, kT)
    check_table_domain(efT)
    V = [0.42cospi(2i / 64) + 0.23cospi(4j / 64) for i in 0:63, j in 0:63]
    rT = solve_screening(grid, V, efT, ms["nu_bar"]; formfactor=ffw, tol=1e-6, maxiter=20000)
    @test rT.converged && rT.residual < 1e-6
    println("  7.6 mK (kT/E_C = $(round(kT, sigdigits=3))): max slope $(round(maximum(DS.slope(efT, k) for k in 1:DS.nseg(efT)), sigdigits=3)), ",
            "converged in $(rT.iterations) its, D = $(rT.dist_bound), KKT bound $(rT.residual) E_C")
end


@testset "round-1 review of dis-screening-2, major 1: KKT bound is never 0 or NaN below the true violation" begin
    g2 = Grid(2, 1, 2π, 1.0)
    ff1(W) = q -> q * big(W)
    # (a) flat subdifferential: the proximal intercept t·μ and τ/t round; the reviewer's zero-bound case
    # (W = 0.3, μ = 0.7: exact uniform filling, λ = 0.7000000000000001, true violation 1.1e-16) and a sweep
    nfail = 0; ncase = 0; nrounded = 0
    for W in (0.03, 0.07, 0.3, 0.7, 1.3, 3.0, 7.0, 13.0, 31.0), μ in (0.07, 0.3, 0.7, 0.9, 1.1, 1.3, 3.0, 11.0, 93.0, 997.0)
        ef = EnergyFunction([-1.0, 1.0], [μ, μ]; label="SYNTHETIC flat")
        r = solve_screening(g2, zeros(2, 1), ef, 0.0; formfactor=q -> q * W, ν0=zeros(2, 1), maxiter=1)
        viol = kkt_at_λ(ef, r.ν, zeros(2, 1), r.λ, 2π, 1.0, ff1(W))
        ncase += 1; viol > 0 && (nrounded += 1)
        @test isfinite(r.residual) && r.residual >= viol
        r.residual >= viol || (nfail += 1)
    end
    println("  flat μ sweep: $ncase cases, $nrounded with a nonzero true violation at the returned λ (rounding of t·μ, τ/t), $nfail bound failures")
    @test nrounded > 0 && nfail == 0
    ef = EnergyFunction([-1.0, 1.0], [0.7, 0.7]; label="SYNTHETIC flat")
    r = solve_screening(g2, zeros(2, 1), ef, 0.0; formfactor=q -> 0.3q, ν0=zeros(2, 1), maxiter=1)
    @test r.λ == 0.7000000000000001 && r.residual >= 1.1102230246251565e-16 && r.converged
    # (b) the reviewer's second case: the linear prox used to compute ν₁ = 1.5983113365376924, just OUTSIDE the box
    lo = 0.45488342472771853; hi = 1.5983113365376922
    efb = EnergyFunction([lo, hi], [-21.92750791752157, 23.73887048217369]; label="SYNTHETIC box")
    W = 1.7084908587057073
    V = reshape([-26.46957079001404, 21.150343744597517], :, 1)
    mean0 = 1.0265973806327053
    rb = solve_screening(g2, V, efb, mean0; formfactor=q -> q * W, ν0=fill(mean0, 2, 1), maxiter=1)
    @test all(lo .<= vec(rb.ν) .<= hi) && isfinite(rb.residual) && isfinite(rb.dist_bound)
    @test !(rb.converged && !isfinite(rb.residual))
    @test kkt_at_λ(efb, rb.ν, V, rb.λ, 2π, 1.0, ff1(W)) <= rb.residual
    # every computed prox output stays inside its segment (clamp), also just inside each threshold
    rng = MersenneTwister(118); nout = 0; ninside = 0
    for j in 1:20000
        l = randn(rng); h = l + 0.1 + 3rand(rng)
        ml, mr = sort(randn(rng, 2) .* 11)
        efr = EnergyFunction([l, h], [ml, mr])
        tt = exp(8rand(rng) - 4)
        P = DS.ProxTable(efr, tt, 0.0)
        o1 = DS.prox1(P, nextfloat(P.B[1]))[1]; o2 = DS.prox1(P, prevfloat(P.B[2]))[1]
        ninside += (l <= o1 <= h && l <= o2 <= h)
        nout += 1
    end
    @test ninside == nout == 20000
    # (c) random fuzz: tables with flat, ramped, steep and cusped branches; bound ≥ 256-bit violation at the returned λ
    rng = MersenneTwister(2024); gs = Grid(3, 2, 5.0, 4.0); nbad = 0; ncase = 0; worst = 0.0
    for trial in 1:60
        nk = rand(rng, 3:5)
        νs = sort(rand(rng, nk)) .* 2 .+ 0.0; νs = νs .+ 0.05 .* (0:nk-1)             # strictly increasing
        μ = 0.0; rowsν = Float64[]; rowsμ = Float64[]
        for k in 1:nk
            if k > 1
                slope = rand(rng) < 0.3 ? 0.0 : (rand(rng) < 0.2 ? 10.0^rand(rng, 3:7) : 4rand(rng))
                μ += slope * (νs[k] - νs[k-1])
            end
            if k > 1 && k < nk && rand(rng) < 0.5
                J = 0.01 + rand(rng); push!(rowsν, νs[k], νs[k]); push!(rowsμ, μ, μ + J); μ += J
            else
                push!(rowsν, νs[k]); push!(rowsμ, μ)
            end
        end
        rowsμ .+= 20(rand(rng) - 0.5)
        efr = EnergyFunction(rowsν, rowsμ; label="SYNTHETIC fuzz")
        Wf = 0.1 + 5rand(rng)
        Vf = 0.8 .* randn(rng, 3, 2)
        ν̄ = νs[1] + (νs[end] - νs[1]) * (0.1 + 0.8rand(rng))
        rr = try
            solve_screening(gs, Vf, efr, ν̄; formfactor=q -> q * Wf, tol=1e-9, maxiter=300)
        catch err
            err isa ErrorException && startswith(err.msg, "outside the declared domain") ? nothing : rethrow()
        end
        rr === nothing && continue
        v = kkt_at_λ(efr, rr.ν, Vf, rr.λ, 5.0, 4.0, ff1(Wf))
        ncase += 1; worst = max(worst, v / max(rr.residual, 1e-300))
        isfinite(rr.residual) && v <= rr.residual || (nbad += 1)
        @test !(rr.converged && !isfinite(rr.residual))
    end
    println("  fuzz: $ncase solves, bound failures $nbad, largest violation/bound ratio $(round(worst, sigdigits=3))")
    @test ncase >= 40 && nbad == 0
    # the NaN guard: a bound is never NaN and `converged` needs finite bounds
    @test DS.kkt_violation(efb, NaN, 0.0, 0.0, 0.0, 0.0) == Inf
end

@testset "round-1 review of dis-screening-2, major 2: gradual underflow and overflow" begin
    g2 = Grid(2, 1, 2π, 1.0)
    flat = EnergyFunction([-1.0, 1.0], [0.0, 0.0]; label="SYNTHETIC flat")
    vv(a) = reshape([-a, a], 2, 1)
    # the reviewer's reproducers: V = (−a, a) with a subnormal-producing amplitude, W = 8192 (and W = 1)
    for (W, a) in ((1.0, nextfloat(0.0)), (8192.0, nextfloat(0.0)), (8192.0, nextfloat(0.0) * 2048),
                   (8192.0, nextfloat(floatmin(Float64))), (8192.0, floatmin(Float64)), (8192.0, 1e-300), (3.0, 1e-310))
        V = vv(a)
        r = solve_screening(g2, V, flat, 0.0; formfactor=q -> q * W, ν0=zeros(2, 1), maxiter=1)
        exact = -big.(V) ./ big(W)
        err = Float64(sqrt(sum(abs2, big.(vec(r.ν)) .- vec(exact))))
        viol = kkt_at_λ(flat, r.ν, V, r.λ, 2π, 1.0, q -> q * big(W))
        @test err <= r.dist_bound && r.dist_bound > 0
        @test viol <= r.residual && r.residual > 0
    end
    # a tiny but normal V and a subnormal solution amplitude, many cells (scaled norms and floors together)
    g4 = Grid(4, 4, 2π, 2π)
    V4 = [(-1.0)^(i + j) * 1e-310 for i in 1:4, j in 1:4]
    r4 = solve_screening(g4, V4, flat, 0.0; formfactor=q -> 3q, ν0=zeros(4, 4), maxiter=1)
    @test r4.dist_bound > 0 && isfinite(r4.residual) && r4.residual > 0
    # candidate fillings of ±floatmax (overflow of FFT / prox arithmetic) are refused, not mis-certified
    for x in (fill(floatmax(Float64), 2, 1), vv(floatmax(Float64)), fill(-floatmax(Float64), 2, 1), vv(2e3))
        @test isdomain(() -> certify_point(g2, zeros(2, 1), flat, 0.0, x))
        @test isdomain(() -> solve_screening(g2, zeros(2, 1), flat, 0.0; ν0=x, maxiter=1))
    end
    @test isdomain(() -> certify_point(g2, zeros(2, 1), flat, 0.0, fill(NaN, 2, 1)))
    @test isdomain(() -> certify_point(g2, zeros(2, 1), flat, 0.0, zeros(3, 1)))
    # a legitimate candidate at the edge of the accepted magnitude still certifies with finite bounds
    c = certify_point(g2, zeros(2, 1), flat, 0.0, vv(DOMAIN.x_abs))
    @test isfinite(c.dist_out) && isfinite(c.kkt_bound)
    # and a tiny candidate: bound ≥ true distance to the exact solution (ν = −V/W)
    a = nextfloat(0.0) * 4096; V = vv(a); W = 8192.0
    cp = certify_point(g2, V, flat, 0.0, vv(a / 3 / W); formfactor=q -> q * W)
    ex = -big.(V) ./ big(W)
    @test Float64(sqrt(sum(abs2, big.(vec(vv(a / 3 / W))) .- vec(ex)))) <= cp.dist_in
end

@testset "round-1 review of dis-screening-2, major 3: H4 coverage of the cl-gaps tables (4 µm tile, 64²–256²)" begin
    root = joinpath(@__DIR__, "..", "..")
    mat = DS.load_materials(joinpath(root, "data", "materials", "gaas.toml"))
    gdir = joinpath(root, "runs", "cl-gaps", "T-A")
    nsteps_ok = 0; nfull_refused = 0; nsteps = 0; nfull = 0
    Wmins = Dict{Tuple{Float64,Int},Float64}()
    for f in sort(filter(p -> startswith(basename(p), "mu_B") && endswith(p, ".csv"), readdir(gdir; join=true)))
        e, m = load_energy_function(f)
        B = m["B_T"]; sc = DS.scales(mat, B); width = 49.0 / sc.ℓ_nm
        c = weak_convexity(e)
        steps = occursin("steps", basename(f))
        for n in (64, 128, 256)
            Wmin = get!(Wmins, (B, n)) do
                L = 4000 / sc.ℓ_nm; q = maximum(DS.qgrid(Grid(n, n, L, L)))
                # form factor of the 49 nm square well, by quadrature; W(q) = F(q)/q decreases in q, so W_min sits at q_max
                first(quadgk(x -> exp(-q * width * x) * 2 * ((1 - x) * (1 + 0.5cos(2π * x)) + 0.75 / π * sin(2π * x)), 0.0, 1.0; rtol=1e-10)) / q
            end
            if steps
                nsteps += 1; c < Wmin && (nsteps_ok += 1)
            else
                nfull += 1; c >= Wmin && (nfull_refused += 1)
            end
        end
    end
    println("  H4 on the 4 µm tile at 64², 128², 256²: steps tables accepted $nsteps_ok / $nsteps, full (central/plus/minus) tables refused $nfull_refused / $nfull")
    @test nsteps == 3 * 39 && nsteps_ok == nsteps
    @test nfull == 3 * 39 && nfull_refused == nfull
    # the full central table IS accepted on a grid coarse enough for H4 (cl-gaps: h ≳ 35–40 ℓ_B) and refused below it
    sc = DS.scales(mat, 8.0); width = 49.0 / sc.ℓ_nm
    ffw(q) = first(quadgk(x -> exp(-q * width * x) * 2 * ((1 - x) * (1 + 0.5cos(2π * x)) + 0.75 / π * sin(2π * x)), 0.0, 1.0; rtol=1e-10))
    ec, mc = load_energy_function(joinpath(gdir, "mu_B8.00T_central.csv"))
    hmin = 35.21                                               # cl-gaps: H4 grid spacing for this table at 8 T (≈ 35 ℓ_B)
    for (fac, ok) in ((1.08, true), (0.92, false))
        n = 8; h = fac * hmin
        r = refusal(() -> solve_screening(Grid(n, n, n * h, n * h), zeros(n, n), ec, mc["nu_bar"]; formfactor=ffw, tol=1e-6, maxiter=2000))
        @test (r === nothing) == ok
        ok || @test occursin("H4 fails", something(r, ""))
    end
end

@testset "round-1 review of dis-screening-2, major 4: strict loader and inner constructor" begin
    dir = mktempdir()
    ef = add_jump(ef_from_dos_boxes([0.0, 1.0], [0.2, 0.2], [1.0, 1.0]; label="SYNTHETIC two boxes"), 1 / 3, 0.05)
    path = joinpath(dir, "ef.csv")
    write_energy_function(path, ef; kT_EC=0.0, source="test", extra=Dict{String,Any}("B_T" => 5.0))
    good = read(path, String)
    mk(name, text) = (f = joinpath(dir, name); write(f, text); f)
    @test load_energy_function(mk("good.csv", good))[2]["B_T"] == 5.0
    steps5 = joinpath(@__DIR__, "..", "..", "runs", "cl-gaps", "T-A", "mu_B5.00T_steps.csv")
    real = read(steps5, String)
    bad = Dict(
        "bare word (the reviewer's mutation)" => replace(real, "# quantity = \"mu\"" => "# quantity = mu"),
        "unquoted source" => replace(real, "# source = \"" => "# source = "),
        "malformed TOML array" => replace(good, "# B_T = 5.0" => "# B_T = [1, 2"),
        "metadata after the last row" => replace(real, "# kT_EC = 0.0" => "# kT_EC = \"cold\"") * "\n# kT_EC = 0.0\n",
        "metadata after the header line" => replace(good, "nu,mu\n" => "nu,mu\n# B_T = 7.0\n"),
        "metadata between rows" => replace(good, "\n0.0," => "\n# B_T = 7.0\n0.0,"; count=1),
        "duplicate key before the header" => replace(good, "# B_T = 5.0\n" => "# B_T = 5.0\n# B_T = 5.0\n"),
        "duplicate key, different value" => replace(good, "# B_T = 5.0\n" => "# B_T = 5.0\n# kT_EC = 0.0\n"),
    )
    for (name, text) in bad
        @test occursin("# ", text)
        @test_throws ErrorException load_energy_function(mk("bad.csv", text))
    end
    # the reviewer's accepted mutation is the one that must now fail with a TOML message
    msg = refusal(() -> load_energy_function(mk("b1.csv", replace(real, "# quantity = \"mu\"" => "# quantity = mu"))))
    @test msg !== nothing && occursin("not valid TOML", msg)
    msg = refusal(() -> load_energy_function(mk("b2.csv", replace(good, "# B_T = 5.0\n" => "# B_T = 5.0\n# B_T = 5.0\n"))))
    @test msg !== nothing && occursin("duplicate", msg)
    # plain comments (no key = value) may appear anywhere; non-strict mode stays lenient
    @test load_energy_function(mk("c1.csv", replace(good, "nu,mu\n" => "# a plain comment\nnu,mu\n")))[1].ν == ef.ν
    nsl = mk("nsl.csv", "# quantity = mu\n# quantity = mu\nnu,mu\n0,0\n1,1\n")
    @test load_energy_function(nsl; strict=false)[2]["quantity"] == "mu"
    # the INNER constructor enforces the invariants for every construction path (no tolerance)
    @test_throws ErrorException EnergyFunction([0.0, 0.5, 1.0], [-Inf, 0.0, 0.0], [0.0, -2.0^-55, Inf], "raw constructor")
    @test_throws ErrorException EnergyFunction([0.0, 0.5, 1.0], [-Inf, 1.0, 0.0], [0.0, 0.0, Inf], "raw constructor")
    @test_throws ErrorException EnergyFunction([0.0, 0.5, 1.0], [0.0, 0.0, 0.0], [0.0, 0.0, Inf], "box end μL[1] finite")
    @test_throws ErrorException EnergyFunction([0.0, 0.5, 1.0], [-Inf, 0.0, 0.0], [0.0, 0.0, 5.0], "box end μR[end] finite")
    @test_throws ErrorException EnergyFunction([0.0, 0.5, 1.0], [-Inf, NaN, 0.0], [0.0, 0.0, Inf], "NaN")
    @test_throws ErrorException EnergyFunction([0.0, 0.5, 1.0], [-Inf, 0.0, 0.0], [0.0, Inf, Inf], "infinite interior limit")
    @test_throws ErrorException EnergyFunction([0.0, 1.0, 0.5], [-Inf, 0.0, 0.0], [0.0, 0.0, Inf], "unsorted")
    @test_throws ErrorException EnergyFunction([0.0, 0.5], [-Inf, 0.0], [0.0, Inf, 1.0], "lengths")
    okc = EnergyFunction([0.0, 0.5, 1.0], [-Inf, 0.0, 0.0], [0.0, 2.0^-55, Inf], "raw constructor, valid")
    @test okc.μR[2] - okc.μL[2] == 2.0^-55
    # the raw object cannot alias the caller's vectors
    νv = [0.0, 1.0]; mL = [-Inf, 1.0]; mR = [0.0, Inf]
    e2 = EnergyFunction(νv, mL, mR, "alias"); mR[1] = 5.0
    @test e2.μR[1] == 0.0
    # add_jump and the table constructor still build valid objects through the inner constructor
    @test jumps(add_jump(okc, 0.75, 0.1))[end].jump ≈ 0.1
end


@testset "warm starts and the mean projection (th-spanning observation on d9849c0)" begin
    # d9849c0: `prox_mean!` threw "no convergence" when the bracket reached adjacent floats with the mean
    # error (1.7e-13 on 65536 cells, sequential-sum rounding) above its 1e-13 tolerance. Now the best τ is
    # returned whenever the root is bracketed; it errors only if the root was never bracketed.
    rng = MersenneTwister(5)
    ef = add_jump(ef_from_dos_boxes([0.0, 0.5], [0.1, 0.1], [1.0, 1.0]; label="SYNTHETIC two levels"), 1 / 3, 0.05)
    P = DS.ProxTable(ef, 0.01, 0.0)
    N = 65536
    y = 0.32 .+ 0.02 .* randn(rng, N)
    for ν̄ in (0.30, 0.325, 0.34), comp in (false, true)
        out = similar(y)
        τ = DS.prox_mean!(out, P, y, ν̄, 0.0; tol=1e-300, compensated=comp)       # unattainably tight tolerance
        @test abs(DS.nsum(out) / N - ν̄) < 1e-12 && all(isfinite, out) && isfinite(τ)
    end
    out = similar(y)
    @test_throws ErrorException DS.prox_mean!(out, P, y, 5.0, 0.0)               # target outside the table range
    # warm starts from a nearby solution (th-spanning: ν0 = previous solution + dν) converge to the cold solution
    L = 64.0; n = 64; g = Grid(n, n, L, L)
    V = donor_potential(g, DS.random_donors(MersenneTwister(1), g, 0.03), 5.0) .* 3.0
    r0 = solve_screening(g, V, ef, 0.32; tol=1e-8)
    @test r0.converged
    nwarm = 0
    for dν in (1e-4, 1e-3, 5e-3, -5e-3, 1e-2, -2e-2)
        rw = solve_screening(g, V, ef, 0.32 + dν; tol=1e-8, ν0=r0.ν .+ dν)
        rc = solve_screening(g, V, ef, 0.32 + dν; tol=1e-8)
        @test rw.converged && rc.converged
        @test sqrt(sum(abs2, rw.ν .- rc.ν)) <= rw.dist_bound + rc.dist_bound
        nwarm += rw.converged
    end
    @test nwarm == 6
end

end
println("dis-screening tests: $(round(time() - T0, digits=1)) s")
