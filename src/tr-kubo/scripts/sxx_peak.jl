# σ_xx at the centre of the lowest Landau band vs system size L and KPM resolution (order M),
# short- vs long-range disorder (same models as iqhe.jl).  usage: julia sxx_peak.jl <short|long> L:S,L:S,...
include(joinpath(@__DIR__, "..", "tr-kubo.jl"))
using .TrKubo, LinearAlgebra, Random
const K = TrKubo
kind = get(ARGS, 1, "short")
specs = [(parse(Int, split(s, ":")[1]), parse(Int, split(s, ":")[2])) for s in split(get(ARGS, 2, "32:2"), ",")]
Ms = [parse(Int, m) for m in split(get(ARGS, 3, "512,1024,2048,4096"), ",")]
seedoff = parse(Int, get(ARGS, 4, "0")); tag = get(ARGS, 5, "")
q = 16; φ = 1 / q; lB = 1 / sqrt(2π * φ); ħω = 4π * φ
Es = collect(range(-3.95, -3.45, length = 41))
for (L, S) in specs
    t0 = time()
    res = zeros(length(Es), length(Ms), S)
    for sidx in 1:S
        rng = MersenneTwister(5000 + 97L + sidx + seedoff)
        V = kind == "short" ? K.white_box(rng, L, L, 1.2) : K.gaussian_correlated(rng, L, L, 0.17, 2lB)
        H, vx, vy = K.hamiltonian(K.torus(L, L; φ = φ, V = V))
        sc = K.kpm_scale(H)
        # average the x and y conductivities (isotropic on average)
        res[:, :, sidx] .= (K.kpm_sigma_xx_greenwood_multiM(H, vx, Es, Ms; R = 1, rng = rng, scale = sc) .+
                            K.kpm_sigma_xx_greenwood_multiM(H, vy, Es, Ms; R = 1, rng = rng, scale = sc)) ./ 2
        println("$kind L=$L sample $sidx: ", round(time() - t0, digits = 1), " s; peak by M: ",
                round.(vec(maximum(res[:, :, sidx], dims = 1)), digits = 3)); flush(stdout)
    end
    mean = dropdims(sum(res, dims = 3), dims = 3) ./ S
    sem = S > 1 ? sqrt.(dropdims(sum((res .- mean) .^ 2, dims = 3), dims = 3) ./ (S * (S - 1))) : fill(NaN, size(mean))
    hdr = Dict("lattice" => "$(L)x$(L) torus, t = 1, a = 1, charge -e", "flux_per_plaquette" => "1/$q (l_B = $(round(lB, digits = 4)) a)",
               "disorder" => kind == "short" ? "white box W = 1.2 t" : "Gaussian-correlated sigma_V = 0.17 t, xi = 2 l_B",
               "kpm" => "Kubo-Greenwood, Jackson kernel, orders M = $Ms (resolution ~ pi*a_scale/M, a_scale = $(round(K.kpm_scale(K.hamiltonian(K.torus(8, 8; φ = 4/64))[1])[1], digits = 3)) t for the clean lattice), R = 1 vector per sample and direction, S = $S samples",
               "units" => "E in t; sigma_xx = (sigma_xx + sigma_yy)/2 in e^2/h; sem = standard error over samples")
    cols = Pair{String,Vector}["E_t" => Es]
    for (j, M) in enumerate(Ms)
        push!(cols, "sxx_M$M" => mean[:, j]); push!(cols, "sem_M$M" => sem[:, j])
    end
    K.write_csv(joinpath(@__DIR__, "..", "..", "..", "runs", "tr-kubo", "sxxpeak$(tag)_$(kind)_L$(L).csv"), hdr, cols)
end
