# Check that the wrap indicators at both ends of every bisection bracket are unchanged when the
# solve is tightened from tol = 1e-7 to 1e-10 E_C (cold start), for given tag/seed/h.
# Usage: julia --project=. src/th-spanning/tolcheck.jl <tag> <L> <gap> <hinv> <seeds a:b>
include(joinpath(@__DIR__, "scan.jl"))
using Printf
tag = ARGS[1]; Lℓ = parse(Float64, ARGS[2]); Δ = parse(Float64, ARGS[3]); hinv = parse(Float64, ARGS[4])
sr = split(ARGS[5], ":"); seeds = parse(Int, sr[1]):parse(Int, sr[end])
mat, p, ef0 = setup(Lℓ, Δ)
out = joinpath(ROOT, "runs/th-spanning", tag)
N = round(Int, Lℓ * hinv); g = DS.Grid(N, N, Lℓ, Lℓ)
nbad = 0; ntot = 0
for seed in seeds
    R = DS.random_donors(MersenneTwister(seed), DS.Grid(8, 8, Lℓ, Lℓ), p.nd)
    V = DS.donor_potential(g, R, p.d; formfactor=q -> (p.b / (p.b + q))^3)
    for f in split.(readlines(joinpath(out, @sprintf("edges_s%d_h%g.csv", seed, hinv)))[2:end], ',')
        adj = parse(Int, f[4]); key = adj == 4 ? :s4 : :s8
        lo, hi = parse(Float64, f[6]), parse(Float64, f[7])
        a = solve1(g, V, ef0, ef0, p, lo, nothing, 0.0, 0.0, 3.0, 1e-10)
        b = solve1(g, V, ef0, ef0, p, hi, nothing, 0.0, 0.0, 3.0, 1e-10)
        ok = getfield(a, key).wraps_any != getfield(b, key).wraps_any
        global ntot += 1; ok || (global nbad += 1)
        @printf("seed %d adj %d %s [%.8f, %.8f]: tol 1e-10 wraps %s → %s (res %.1e, %.1e) %s\n", seed, adj, f[5], lo, hi,
                getfield(a, key).wraps_any, getfield(b, key).wraps_any, a.r.residual, b.r.residual, ok ? "OK" : "CHANGED")
    end
end
println("brackets checked: $ntot, changed: $nbad")
