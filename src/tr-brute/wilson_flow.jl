# Charge-pump picture: Wilson-loop eigenphases (hybrid Wannier centres along θa) of the lowest
# multiplet as θb advances by one flux quantum. Writes runs/tr-brute/wilson_flow_<tag>.csv.
# Usage: julia --project=. src/tr-brute/wilson_flow.jl N Nphi W seed g M1 M2
include(joinpath(@__DIR__, "tr-brute.jl"))
using .TrBrute, LinearAlgebra, Random, Printf
LinearAlgebra.BLAS.set_num_threads(1)
function main(a)
    N, Nphi = parse(Int, a[1]), parse(Int, a[2]); W = parse(Float64, a[3]); seed = parse(Int, a[4])
    g, M1, M2 = parse.(Int, a[5:7])
    t = Torus(Nphi); b = Basis(Nphi, N)
    Hint = build_Hint(b, interaction_table(t, coulomb())); hops = build_hops(b)
    dis = W * white_noise(t, 1.0, MersenneTwister(seed))
    E, Ψ = twist_grid(t, b, Hint, hops, dis, M1, M2, g + 1)
    C, md = chern_fhs(b, Ψ, 1:g)
    φ = wilson_loop_phases(b, Ψ, 1:g)
    commit = try strip(read(`git rev-parse --short HEAD`, String)) catch; "unknown" end
    f = joinpath(@__DIR__, "../../runs/tr-brute/wilson_flow_N$(N)_Nphi$(Nphi)_W$(W)_seed$(seed).csv")
    open(f, "w") do io
        println(io, "# Wilson-loop eigenphases (radians, sorted in (-pi,pi]) of the lowest $g states along theta_a ($M1 links, glued with S), vs theta_b. Coulomb, white noise W=$W (E_C l_B), seed $seed. FHS C = $(round(C, digits=8)), mindet = $(round(md, digits=4)). Sum of phases winds by 2*pi*C over the theta_b cycle. code src/tr-brute/wilson_flow.jl commit $commit")
        println(io, "theta_b," * join(["phi$i" for i in 1:g], ",") * ",sum_unwrapped")
        tot = vec(sum(φ, dims = 2)); acc = tot[1]; prev = tot[1]
        for l in 1:M2
            if l > 1
                acc += mod(tot[l] - prev + π, 2π) - π; prev = tot[l]
            end
            println(io, @sprintf("%.6f,", 2π * (l - 1) / M2) * join([@sprintf("%.6f", x) for x in φ[l, :]], ",") * @sprintf(",%.6f", acc))
        end
        acc += mod(tot[1] - prev + π, 2π) - π
        println(io, @sprintf("%.6f,", 2π) * join([@sprintf("%.6f", x) for x in φ[1, :]], ",") * @sprintf(",%.6f", acc))
    end
    println("C = $C; written $f")
end
main(ARGS)
