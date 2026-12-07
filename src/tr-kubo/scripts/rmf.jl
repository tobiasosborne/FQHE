# Random magnetic field with zero mean (no scalar potential): σ_xx at E_F vs RMF strength α,
# compared with the Born/Drude conductivity; transfer-matrix Λ = λ_M/M vs M.
# usage: julia rmf.jl kubo L M S   |   julia rmf.jl tm M1,M2,.. nsteps
include(joinpath(@__DIR__, "..", "tr-kubo.jl"))
using .TrKubo, LinearAlgebra, Random, QuadGK
const K = TrKubo
mode = get(ARGS, 1, "kubo")
kF = 0.8; ξ = 10.0                     # Fermi wave number (1/a), RMF correlation length (a)
EF = -2 - 2cos(kF)                     # lattice dispersion along an axis, ≈ -4 + kF² (anisotropy O(kF²/12) ≈ 5%)
αs = [0.5, 1.0, 2.0, 4.0, 8.0]
φ0(α) = α * kF / (2π * ξ)              # rms flux per plaquette: α = ξ/R0, R0 = ħkF/(eB0), eB0/ħ = 2πφ0/a²

"""Born-approximation (exact angular integral) and small-angle (Evers et al. 1999) Drude σ_xx in e²/h
for the continuum model with m = 1/(2t), Gaussian RMF correlator B0² exp(-r²/2ξ²)."""
function drude(α)
    m = 0.5; b0 = 2π * φ0(α)                       # e B0/ħ in 1/a²
    ν0 = m / (2π)
    S(q) = b0^2 * 2π * ξ^2 * exp(-q^2 * ξ^2 / 2)   # (e/ħ)² ∫d²r ⟨δBδB⟩ e^{-iqr}
    integrand(θ) = (q = 2kF * sin(θ / 2); (1 - cos(θ)) * (kF * cos(θ / 2) / m)^2 * S(q) / q^2)
    rate = 2π * ν0 * quadgk(θ -> integrand(θ) / (2π), 1e-12, π)[1] * 2
    rate_sa = (b0 / m)^2 / (2kF) * ξ * sqrt(π / 2)    # (eB0/m)² v_F⁻¹ ∫_0^∞ f(r) dr, v_F = 2kF
    kF^2 / rate, kF^2 / rate_sa                       # σ = k_F² τ (n = k_F²/4π, spinless)
end

if mode == "scalar"
    # calibration of the Kubo engine at B = 0 against the Born/Drude result for white scalar noise:
    # 1/τ = 2πν0⟨V²⟩ = W²/24 (ν0 = 1/4π per site, ⟨V²⟩ = W²/12), σ = k_F² τ (e²/h)
    L = parse(Int, get(ARGS, 2, "128")); M = parse(Int, get(ARGS, 3, "2048")); S = parse(Int, get(ARGS, 4, "2"))
    Ws = [1.0, 1.5, 2.0]
    Es = EF .+ collect(-0.02:0.01:0.02)
    res = zeros(length(Ws), 2)
    for (i, W) in enumerate(Ws)
        acc = Float64[]
        for sidx in 1:S
            rng = MersenneTwister(300 + 11i + sidx)
            H, vx, vy = K.hamiltonian(K.torus(L, L; φ = 0.0, V = K.white_box(rng, L, L, W)))
            g = (K.kpm_sigma_xx_greenwood(H, vx, Es, M; R = 2, rng = rng) .+ K.kpm_sigma_xx_greenwood(H, vy, Es, M; R = 2, rng = rng)) ./ 2
            push!(acc, sum(g) / length(g))
        end
        res[i, :] .= (sum(acc) / S, S > 1 ? sqrt(sum(abs2, acc .- sum(acc) / S) / (S * (S - 1))) : NaN)
        println("W=$W  σ_Kubo=$(round(res[i,1], digits=3)) ± $(round(res[i,2], digits=3))  σ_Born=$(round(kF^2 * 24 / W^2, digits=3))"); flush(stdout)
    end
    hdr = Dict("model" => "white box scalar disorder, B = 0, $(L)x$(L) torus", "fermi_level" => "E_F = -2-2cos(k_F), k_F = $kF",
               "kpm" => "Greenwood M = $M, R = 2 per direction, S = $S", "units" => "sigma in e^2/h",
               "born" => "sigma_Born = k_F^2 * 24 / W^2 (continuum m = 1/(2t), no weak-localisation correction)")
    K.write_csv(joinpath(@__DIR__, "..", "..", "..", "runs", "tr-kubo", "born_scalar_L$(L).csv"), hdr,
                Pair{String,Vector}["W" => Ws, "sxx_kubo" => res[:, 1], "sem" => res[:, 2], "sxx_born" => kF^2 .* 24 ./ Ws .^ 2])
elseif mode == "kubo"
    L = parse(Int, get(ARGS, 2, "128")); M = parse(Int, get(ARGS, 3, "2048")); S = parse(Int, get(ARGS, 4, "1"))
    Es = EF .+ collect(-0.02:0.01:0.02)
    out = zeros(length(αs), 3)
    for (i, α) in enumerate(αs)
        acc = Float64[]
        for sidx in 1:S
            rng = MersenneTwister(9000 + 13i + sidx)
            φ = K.gaussian_correlated(rng, L, L, φ0(α), ξ)       # zero mean, total flux 0
            H, vx, vy = K.hamiltonian(K.torus(L, L; φ = φ))
            sc = K.kpm_scale(H)
            g = (K.kpm_sigma_xx_greenwood(H, vx, Es, M; R = 1, rng = rng, scale = sc) .+
                 K.kpm_sigma_xx_greenwood(H, vy, Es, M; R = 1, rng = rng, scale = sc)) ./ 2
            push!(acc, sum(g) / length(g))                       # average over the 0.04 t window
        end
        sB, sSA = drude(α)
        out[i, :] .= (sum(acc) / S, S > 1 ? sqrt(sum(abs2, acc .- sum(acc) / S) / (S * (S - 1))) : NaN, sB)
        println("α=$α  σ_Kubo=$(round(out[i,1], digits=3)) ± $(round(out[i,2], digits=3))  σ_Born=$(round(sB, digits=3))  σ_smallangle=$(round(sSA, digits=3))"); flush(stdout)
    end
    hdr = Dict("model" => "zero-mean Gaussian-correlated random flux, xi = $ξ a, no scalar potential, $(L)x$(L) torus, t = 1",
               "fermi_level" => "E_F = -2-2cos(k_F) = $(round(EF, digits = 5)) t, k_F = $kF / a", "kpm" => "Greenwood, M = $M, R = 1 per direction, S = $S samples, sigma averaged over E_F +- 0.02 t and over xx, yy",
               "alpha" => "alpha = xi/R0 = 2 pi phi0 xi / k_F (Evers et al. 1999 notation)",
               "units" => "sigma in e^2/h", "drude_born" => "Born transport rate with exact angular integral, continuum m = 1/(2t); see nodes/tr-kubo.md")
    K.write_csv(joinpath(@__DIR__, "..", "..", "..", "runs", "tr-kubo", "rmf_kubo_L$(L)_M$(M).csv"), hdr,
                Pair{String,Vector}["alpha" => αs, "phi0" => φ0.(αs), "sxx_kubo" => out[:, 1], "sem" => out[:, 2],
                                    "sxx_born" => out[:, 3], "sxx_smallangle" => [drude(α)[2] for α in αs]])
else
    BLAS.set_num_threads(1)
    Ms = [parse(Int, m) for m in split(get(ARGS, 2, "16,32"), ",")]; nsteps = parse(Int, get(ARGS, 3, "100000"))
    Λ = zeros(length(αs), length(Ms)); δΛ = similar(Λ)
    for (j, M) in enumerate(Ms)
        Threads.@threads for i in eachindex(αs)
            rng = MersenneTwister(400 + 7i + 1000M)
            # correlated flux field on the M × nsteps cylinder (periodic in both for generation)
            φm = permutedims(K.gaussian_correlated(rng, M, nsteps, φ0(αs[i]), ξ))   # nsteps × M
            l, γ, δγ = K.transfer_lambda(EF, M, nsteps; φ = 0.0, W = 0.0, rng = rng, φmap = φm)
            Λ[i, j] = l / M; δΛ[i, j] = l * δγ / γ / M
        end
        println("M=$M Λ(α) = ", round.(Λ[:, j], digits = 3)); flush(stdout)
    end
    hdr = Dict("model" => "zero-mean Gaussian random flux xi = $ξ a on cylinders, E_F = $(round(EF, digits = 5)) t", "length" => "$nsteps",
               "units" => "Lambda = lambda_M/M, lambda in a")
    cols = Pair{String,Vector}["alpha" => αs]
    for (j, M) in enumerate(Ms)
        push!(cols, "Lambda_M$M" => Λ[:, j]); push!(cols, "dLambda_M$M" => δΛ[:, j])
    end
    K.write_csv(joinpath(@__DIR__, "..", "..", "..", "runs", "tr-kubo", "rmf_tm.csv"), hdr, cols)
end
