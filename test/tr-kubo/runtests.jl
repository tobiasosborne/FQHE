# tests for node tr-kubo:  JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 julia --project=. test/tr-kubo/runtests.jl
include(joinpath(@__DIR__, "..", "..", "src", "tr-kubo", "tr-kubo.jl"))
using .TrKubo, Test, LinearAlgebra, Random, SparseArrays
const K = TrKubo
BLAS.set_num_threads(2)

@testset verbose = true "tr-kubo" begin

@testset "gauge: plaquette fluxes reproduce the flux map (exact)" begin
    rng = MersenneTwister(11)
    Lx, Ly = 12, 10
    δ = 0.3 .* randn(rng, Lx, Ly); δ .-= sum(δ) / length(δ)
    φ = 7 / (Lx * Ly) .+ δ                       # total flux 7 (integer)
    lat = K.torus(Lx, Ly; φ = φ, qsign = -1)
    @test maximum(abs.(K.wrap.(K.plaquette_circulation(lat) .- (-2π .* φ)))) < 1e-10
    lat2 = K.openx(Lx, Ly; φ = φ[1:Lx-1, :], qsign = -1, py = true)
    @test maximum(abs.(K.wrap.(K.plaquette_circulation(lat2) .- (-2π .* φ[1:Lx-1, :])))) < 1e-10
    @test_throws ErrorException K.torus(Lx, Ly; φ = 0.5 / (Lx * Ly))   # flux not quantised
    H, vx, vy = K.hamiltonian(lat)
    @test norm(H - H') < 1e-12 && norm(vx - vx') < 1e-12 && norm(vy - vy') < 1e-12
end

@testset "clean Hofstadter: twist Chern = Středa = −t_r (TKNN Diophantine), charge −e" begin
    # FHS needs a twist grid fine enough for the Berry curvature; L = 2q and nθ = 8 resolve all gaps here
    BLAS.set_num_threads(1)          # small dense matrices: avoid BLAS thread contention
    for (p, q) in ((1, 5), (2, 7), (3, 8))
        Lx = 2q; Ly = 2q
        φ = p / q
        E = eigvals(Hermitian(Matrix(K.hamiltonian(K.torus(Lx, Ly; φ = φ))[1])))
        nb = Lx * Ly ÷ q
        rs = [r for r in 1:q-1 if !(iseven(q) && r == q ÷ 2)]   # central gap closed for even q
        Cs, gmins = K.chern_twist_all((a, b) -> K.torus(Lx, Ly; φ = φ, twist = (a, b)), rs .* nb; nθ = 8)
        for (k, r) in enumerate(rs)
            @test gmins[k] > 1e-3
            @test round(Int, Cs[k]) == -K.tknn(r, p, q)
            @test abs(Cs[k] - round(Cs[k])) < 1e-8
            if p == 1      # Středa on the same torus (Nφ → Nφ+1 at fixed μ inside the gap)
                μ = (E[r*nb] + E[r*nb+1]) / 2
                st = K.streda_ed(Nφ -> K.torus(Lx, Ly; φ = Nφ / Lx^2), round(Int, φ * Lx^2), μ, -1)
                @test st == -K.tknn(r, p, q)
            end
        end
    end
    BLAS.set_num_threads(2)
end

@testset "ED Kubo sign and value vs Středa and twist Chern (weak disorder)" begin
    rng = MersenneTwister(2)
    L = 15; φ = 1 / 5
    V = K.white_box(rng, L, L, 0.6)
    mk(Nφ) = K.torus(L, L; φ = Nφ / L^2, V = V)
    r = K.ed(mk(45))
    nb = 45
    μ = (r.E[nb] + r.E[nb+1]) / 2                     # gap above the lowest band
    @test r.E[nb+1] - r.E[nb] > 0.3
    σ = K.sigma_xy_ed(r, μ)
    @test K.streda_ed(mk, 45, μ, -1) == -1
    C, _ = K.chern_twist((a, b) -> K.torus(L, L; φ = φ, V = V, twist = (a, b)), nb; nθ = 6)
    @test round(Int, C) == -1
    @test abs(σ - (-1)) < 0.02                       # fixed-twist Kubo on a finite torus
end

@testset "KPM Kubo–Bastin (exact trace) vs ED Kubo; Bastin σxx vs Greenwood" begin
    rng = MersenneTwister(1)
    L = 12; φ = 1 / 6
    lat = K.torus(L, L; φ = φ, V = K.white_box(rng, L, L, 0.5))
    r = K.ed(lat)
    H, vx, vy = K.hamiltonian(lat)
    μ, a, b, N = K.kpm_bastin_moments(H, vx, vy, 256; exact = true)
    x, I = K.bastin_integrand(μ, a, N)
    for μc in (-2.5, -1.0)
        @test abs(real(K.bastin_sigma(x, I, a, b, [μc])[1]) - K.sigma_xy_ed(r, μc)) < 0.06
    end
    μ2, _, _, _ = K.kpm_bastin_moments(H, vx, vy, 256; exact = true, block = 64)   # blocked = unblocked
    @test maximum(abs.(μ2 .- μ)) < 1e-10
    μxx, _, _, _ = K.kpm_bastin_moments(H, vx, vx, 256; exact = true)
    x2, I2 = K.bastin_integrand(μxx, a, N)
    Es = [-3.3, -2.9, -1.5]
    sB = real.(K.bastin_sigma(x2, I2, a, b, Es))
    sG = K.kpm_sigma_xx_greenwood(H, vx, Es, 256; exact = true)
    # σxx(E) is not a resolved function at this size; Bastin and Greenwood use different kernel
    # placements, so agreement is checked on the energy-integrated σxx (kernel-independent):
    Eg = range(-3.9, -0.5, length = 60)
    iB = sum(real.(K.bastin_sigma(x2, I2, a, b, Eg))) * step(Eg)
    iG = sum(K.kpm_sigma_xx_greenwood(H, vx, Eg, 256; exact = true)) * step(Eg)
    @test abs(iB - iG) / abs(iG) < 0.05
    # finite-T Bastin equals the Fermi-derivative convolution of the T = 0 result
    Tt = 0.05
    σT = real(K.bastin_sigma(x, I, a, b, [-1.8]; T = Tt)[1])
    Eq = range(-3.5, -0.1, length = 1200)
    σ0 = real.(K.bastin_sigma(x, I, a, b, Eq))
    w = @. 1 / (4Tt * cosh((Eq + 1.8) / (2Tt))^2)
    @test abs(σT - sum(σ0 .* w) * step(Eq)) < 1e-2
end

@testset "lattice → continuum Landau levels (error ∝ φ)" begin
    errs = Float64[]
    for q in (16, 32)
        L = q
        E = eigvals(Hermitian(Matrix(K.hamiltonian(K.torus(L, L; φ = 1 / q))[1])))
        nb = L * L ÷ q
        ħω = 4π / q
        e0 = sum(E[1:nb]) / nb; e1 = sum(E[nb+1:2nb]) / nb
        # LL degeneracy: exactly Nφ states per Landau band
        @test E[nb+1] - E[nb] > 0.5ħω
        push!(errs, max(abs(e0 - K.continuum_LL(0, 1 / q)), abs(e1 - K.continuum_LL(1, 1 / q))) / ħω)
    end
    @test errs[2] < 0.6 * errs[1]          # relative LL error falls ~linearly with φ
    @test errs[2] < 0.08
end

@testset "KPM DOS: Landau band holds φ states per site" begin
    q = 20; L = 100
    H = K.hamiltonian(K.torus(L, L; φ = 1 / q))[1]
    μd, a, b = K.kpm_dos_moments(H, 1024; R = 6, rng = MersenneTwister(5))
    Egap = K.continuum_LL(0, 1 / q) + 2π / q               # midway LL0–LL1
    @test abs(K.kpm_idos(μd, a, b, [Egap])[1] - 1 / q) < 2e-3
end

@testset "Gaussian-correlated disorder: variance and correlation exp(-r²/2ξ²)" begin
    rng = MersenneTwister(7)
    L = 256; ξ = 4.0
    acc = zeros(3); n = 0
    for _ in 1:4
        V = K.gaussian_correlated(rng, L, L, 1.0, ξ)
        @test abs(sum(abs2, V) / L^2 - 1) < 1e-10
        for (k, d) in enumerate((2, 4, 8))
            acc[k] += sum(V .* circshift(V, (d, 0))) / L^2
        end
        n += 1
    end
    for (k, d) in enumerate((2, 4, 8))
        @test abs(acc[k] / n - exp(-d^2 / (2ξ^2))) < 0.05
    end
end

@testset "transfer matrix: clean exact Lyapunov exponent; 1D Born limit" begin
    # clean, B = 0, E outside all channels: 2cosh γ_k = |E - ε_k|, ε_k = -2cos k
    M = 8; E = 5.0
    λ, γ, _ = K.transfer_lambda(E, M, 4000; φ = 0.0, W = 0.0)
    γex = minimum(acosh(abs(E + 2cos(2π * k / M)) / 2) for k in 0:M-1)
    @test abs(γ - γex) < 1e-3
    # 1D Anderson chain, weak box disorder: γ = W²/(96(1-E²/4)) (2nd-order perturbation, see node)
    W = 0.4; E = 1.0
    rng = MersenneTwister(3)
    # M = 1 cylinder: y-hops to itself; build via Vcol with the 1D equation instead
    λ1, γ1, δγ1 = K.transfer_lambda(E - 2.0, 1, 400_000; φ = 0.0, W = W, rng = rng)  # M=1: y-self-loop adds -2
    @test abs(γ1 - W^2 / (96 * (1 - E^2 / 4))) < 0.08 * W^2 / (96 * (1 - E^2 / 4))
end

@testset "conversions (dictionary signs)" begin
    ρxx, ρxy, ρyy, ρyx = K.rho_from_sigma(0.3, -2.0)
    @test ρxx ≈ 0.3 / (0.3^2 + 4) && ρxy ≈ 2.0 / (0.3^2 + 4) && ρyx ≈ -ρxy
    σxx, σxy = K.sigma_from_rho(ρxx, ρxy)
    @test σxx ≈ 0.3 && σxy ≈ -2.0
end

@testset "Route B, clean: ρ_xy = 1/ν (h/e²), ρ_xx → 0 at ν = p/(2p+1)" begin
    n̄ = 1.0e15                      # m⁻² (test value)
    for p in (1, 2)
        ν = p / (2p + 1)
        B = n̄ * K.Φ0_SI / ν
        lB = sqrt(K.ħ_SI / (K.e_SI * B))
        Lbox = 40 * 0.9 * lB
        δn = zeros(8, 8)
        # choose a so that the mean CF flux per plaquette is ~1/20
        a = sqrt(K.Φ0_SI / (B / (2p + 1)) / 20)
        # stochastic-trace error of σxy here is ≈ 0.2/√R (measured, scratch/tr-kubo/t4.jl)
        res = K.routeb_point(δn, 40a, n̄, B; s = 1, m_cf = 1.0, T_K = 0.05, a_target = a, M = 512,
                             R = 16, rng = MersenneTwister(p))
        @test abs(res.σcf[1, 2] - (-p)) < 0.05 * p
        @test abs(res.ρe[1, 2] - 1 / ν) < 0.05 / ν
        @test abs(res.ρe[1, 1]) < 0.02
    end
end

end
