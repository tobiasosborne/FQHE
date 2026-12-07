# Integer quantum Hall check: σ_xx(E_F,T), σ_xy(E_F,T), DOS for short-range (white) and long-range
# (Gaussian-correlated) disorder, KPM Kubo–Bastin.  usage: julia --project=. iqhe.jl L M R S [tag]
include(joinpath(@__DIR__, "..", "tr-kubo.jl"))
using .TrKubo, LinearAlgebra, Random
const K = TrKubo
L = parse(Int, get(ARGS, 1, "64")); M = parse(Int, get(ARGS, 2, "512"))
R = parse(Int, get(ARGS, 3, "2")); S = parse(Int, get(ARGS, 4, "1")); tag = get(ARGS, 5, "")
q = 16; φ = 1 / q
ħω = 4π * φ
lB = 1 / sqrt(2π * φ)
cases = [("short", "white box, W = 1.2 t", (rng) -> K.white_box(rng, L, L, 1.2)),
         ("long", "Gaussian-correlated, σV = 0.17 t, ξ = 2 l_B", (rng) -> K.gaussian_correlated(rng, L, L, 0.17, 2lB))]
Es = collect(range(-4.0, -4.0 + 4.5ħω, length = 451))
Ts = [0.0, 0.02ħω, 0.05ħω]
for (name, desc, gen) in cases
    t0 = time()
    sxx = zeros(length(Es), length(Ts)); sxy = zeros(length(Es), length(Ts)); dos = zeros(length(Es))
    for sidx in 1:S
        rng = MersenneTwister(1000 + sidx)
        lat = K.torus(L, L; φ = φ, V = gen(rng))
        H, vx, vy = K.hamiltonian(lat)
        sc = K.kpm_scale(H)
        μd, a, b = K.kpm_dos_moments(H, M; R = R, rng = rng, scale = sc)
        dos .+= K.kpm_dos(μd, a, b, Es) ./ S
        # σ_xy: Kubo–Bastin (Fermi sea + surface; T via the Fermi function)
        μm, _, _, N = K.kpm_bastin_moments(H, vx, vy, M; R = R, rng = rng, scale = sc, block = min(M, 256))
        x, I = K.bastin_integrand(μm, a, N)
        for (j, T) in enumerate(Ts)
            sxy[:, j] .+= real.(K.bastin_sigma(x, I, a, b, Es; T = T)) ./ S
        end
        # σ_xx: Kubo–Greenwood at T = 0 (Fermi surface only), T > 0 by the exact non-interacting
        # convolution σ(μ,T) = ∫dE (-∂f/∂E) σ(E,0) on the energy grid
        g0 = K.kpm_sigma_xx_greenwood(H, vx, Es, M; R = R, rng = rng, scale = sc)
        dE = Es[2] - Es[1]
        for (j, T) in enumerate(Ts)
            if T == 0
                sxx[:, j] .+= g0 ./ S
            else
                for (i, μc) in enumerate(Es)
                    w = @. 1 / (4T * cosh((Es - μc) / (2T))^2)
                    sxx[i, j] += sum(w .* g0) * dE / S
                end
            end
        end
        println(name, " realisation ", sidx, " done, ", round(time() - t0, digits = 1), " s"); flush(stdout)
    end
    hdr = Dict("lattice" => "$(L)x$(L) torus, square, t = 1, a = 1, charge -e (qsign = -1)",
               "flux_per_plaquette" => "1/$q (l_B = $(round(lB, digits = 4)) a, hbar*omega_c(continuum) = $(round(ħω, digits = 5)) t)",
               "disorder" => desc, "kpm" => "M = $M Jackson, R = $R random-phase vectors per realisation, S = $S realisations",
               "units" => "E in t; sigma in e^2/h (dictionary sign: plateau sigma_xy = -nu); dos per site per t",
               "temperatures_t" => string(Ts), "method" => "sigma_xy: Kubo-Bastin KPM (Garcia et al. 2015 Eq. (1)-(5)), T via Fermi function; sigma_xx: Kubo-Greenwood KPM at T=0, T>0 by convolution with -df/dE (grid edges truncate the convolution within ~10T of E_min/E_max)")
    cols = Pair{String,Vector}["E_t" => Es, "dos" => dos]
    for (j, T) in enumerate(Ts)
        push!(cols, "sxx_T$(j-1)" => sxx[:, j]); push!(cols, "sxy_T$(j-1)" => sxy[:, j])
    end
    K.write_csv(joinpath(@__DIR__, "..", "..", "..", "runs", "tr-kubo", "iqhe$(tag)_$(name)_L$(L)_M$(M).csv"), hdr, cols)
end
