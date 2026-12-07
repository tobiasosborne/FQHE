# Transfer-matrix localisation length λ_M(E) near the centre of the lowest Landau band, cylinders of
# circumference M; finite-size scaling input.  usage: julia -t N fss.jl M1,M2,... [eps] [tag]
include(joinpath(@__DIR__, "..", "tr-kubo.jl"))
using .TrKubo, LinearAlgebra, Random
const K = TrKubo
BLAS.set_num_threads(1)
Mlist = [parse(Int, m) for m in split(get(ARGS, 1, "16,32"), ",")]
ε = parse(Float64, get(ARGS, 2, "0.01")); tag = get(ARGS, 3, "")
q = 16; φ = 1 / q; W = 1.2
Es = collect(range(-3.74, -3.56, length = 10))     # centred on the LL0 peak of Λ (trial run, E ≈ -3.65)
for M in Mlist
    nsteps = ceil(Int, 2M / ε^2 / 8) * 8
    λ = zeros(length(Es)); δλ = zeros(length(Es))
    t0 = time()
    Threads.@threads for i in eachindex(Es)
        rng = MersenneTwister(7000 + 31M + i)
        l, γ, δγ = K.transfer_lambda(Es[i], M, nsteps; φ = φ, W = W, disorder = :box, rng = rng, northo = 8)
        λ[i] = l; δλ[i] = l * δγ / γ
    end
    println("M=$M nsteps=$nsteps time ", round(time() - t0, digits = 1), " s; Λ = ", round.(λ ./ M, digits = 3)); flush(stdout)
    hdr = Dict("geometry" => "cylinder, circumference M = $M (periodic y), transfer along x, length $nsteps",
               "flux_per_plaquette" => "1/$q, charge -e", "disorder" => "white box W = $W t (same as iqhe.jl short)",
               "method" => "MacKinnon-Kramer transfer matrix, QR every 8 slices; lambda = 1/gamma_min",
               "units" => "E in t; lambda in a; Lambda = lambda/M; dlambda from 20 block averages (standard error)")
    K.write_csv(joinpath(@__DIR__, "..", "..", "..", "runs", "tr-kubo", "fss$(tag)_M$(M).csv"), hdr,
                Pair{String,Vector}["E_t" => Es, "lambda" => λ, "dlambda" => δλ, "Lambda" => λ ./ M, "dLambda" => δλ ./ M])
end
