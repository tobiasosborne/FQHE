# Analysis of runs/cl-ed-torus/spectrum_*.csv → summary.csv and dispersion_<tag>.csv.
# usage: julia --project=. src/cl-ed-torus/analyse.jl
#
# Definitions (dictionary 'Gaps'; torus):
#  * levels: every computed (K1,K2,level) eigenvalue; sectors K and −K have equal spectra (tested),
#    so a sector with K ≠ −K (mod g) is counted twice.  Every level carries the exact centre-of-mass
#    degeneracy cm_deg = N_φ/g on top (not counted below).
#  * expected topological ground-state manifold (in zone states, i.e. divided by cm_deg):
#    d = 1 for Laughlin/Jain fractions (total degeneracy = denominator = cm_deg),
#    d = 3 for ν=1/2 in LL1 (Moore–Read Pfaffian: total 6 = 3 × cm_deg 2), stated as an assumption.
#  * E0/N: lowest level per particle (includes N ξ/2).
#  * splitting: E_d − E_1 (0 for d = 1);  neutral gap Δ_n = E_{d+1} − E_d over all levels.
#  * dispersion: for each K, lowest level in sector K minus E_1, vs |k − k_gs| (folded).
using Printf, LinearAlgebra
include(joinpath(@__DIR__, "cl-ed-torus.jl"))
using .ClEdTorus
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const RUNS = joinpath(ROOT, "runs", "cl-ed-torus")

function readspec(f)
    hdr = String[]; rows = Vector{Vector{String}}()
    cols = String[]
    for l in eachline(f)
        startswith(l, "#") && (push!(hdr, l); continue)
        isempty(cols) && (cols = split(l, ","); continue)
        push!(rows, split(l, ","))
    end
    c = Dict(n => i for (i, n) in enumerate(cols))
    hdr, rows, c
end

function analyse(fs::Vector{String})
    rows = Vector{Vector{String}}(); c = Dict{String,Int}()
    for f in fs
        _, r, c = readspec(f); append!(rows, r)
    end
    f = replace(fs[1], r"_part\d+" => "")
    isempty(rows) && return nothing
    r1 = rows[1]
    nu = r1[c["nu"]]; N = parse(Int, r1[c["N"]]); Nφ = parse(Int, r1[c["Nphi"]])
    aspect = parse(Float64, r1[c["aspect"]]); angle = parse(Float64, r1[c["angle_deg"]])
    LL = parse(Int, r1[c["LL"]]); thick = r1[c["thickness"]]; width = parse(Float64, r1[c["width_lB"]])
    cmdeg = parse(Int, r1[c["cm_deg"]])
    g = gcd(N, Nφ)
    T = angle == 60.0 ? hex_torus(Nφ) : rect_torus(Nφ; aspect)
    # computed sectors, then images under the symmetries of the clean spectrum: K → −K always
    # (tested), and for the square torus the D4 maps K → (K2,K1), (−K1,K2) (verified on all complete
    # square runs).  A computed sector is never overwritten by an image.
    comp = Dict{Tuple{Int,Int},Vector{Float64}}()
    for r in rows
        K = (parse(Int, r[c["K1"]]), parse(Int, r[c["K2"]]))
        push!(get!(comp, K, Float64[]), parse(Float64, r[c["energy"]]))
    end
    square = angle == 90.0 && aspect == 1.0
    full = copy(comp)
    for (K, v) in comp
        imgs = [(mod(-K[1], g), mod(-K[2], g))]
        if square
            frontier = [K]; seen = Set([K])
            while !isempty(frontier)
                k = pop!(frontier)
                for k2 in ((k[2], k[1]), (mod(-k[1], g), k[2]), (mod(-k[1], g), mod(-k[2], g)))
                    k2 in seen || (push!(seen, k2); push!(frontier, k2))
                end
            end
            imgs = collect(seen)
        end
        for k in imgs
            haskey(comp, k) || (full[k] = v)
        end
    end
    levels = [(E, K[1], K[2]) for (K, v) in full for E in v]
    lowest = Dict(K => minimum(v) for (K, v) in full)
    sort!(levels)
    d = (nu == "1/2" && LL == 1) ? 3 : 1
    E1 = levels[1][1]; Ed = levels[d][1]; Ed1 = levels[d+1][1]
    gs = levels[1]
    gapK = (levels[d+1][2], levels[d+1][3])
    krel(K) = norm(momentum_vector(T, g, K[1] - gs[2], K[2] - gs[3]))
    tag = replace(basename(f), "spectrum_" => "", ".csv" => "")
    complete = length(lowest) == g^2
    if complete
        open(joinpath(RUNS, "dispersion_$tag.csv"), "w") do io
            println(io, "# lowest level per (K1,K2) minus E_gs; |k| relative to the ground-state momentum, folded (1/l_B); E_C; from $(basename(f))")
            println(io, "K1,K2,k_rel,dE")
            for (K, E) in sort(collect(lowest); by=x -> (krel(x[1]), x[2]))
                @printf(io, "%d,%d,%.6f,%.10f\n", K[1], K[2], krel(K), E - E1)
            end
        end
    end
    manifoldK = join(["($(l[2]),$(l[3]))" for l in levels[1:d]], " ")
    (; tag, nu, N, Nφ, LL, thick, width, aspect, angle, g, cmdeg, d, E0N=E1/N, manifoldK,
       splitting=Ed - E1, gap=Ed1 - Ed, gapK, gapk=krel(gapK), complete,
       nsect=length(lowest))
end

function main()
    files = sort(filter(f -> startswith(f, "spectrum_") && endswith(f, ".csv"), readdir(RUNS)))
    groups = Dict{String,Vector{String}}()
    for f in files
        push!(get!(groups, replace(f, r"_part\d+" => ""), String[]), joinpath(RUNS, f))
    end
    res = filter(!isnothing, [analyse(groups[k]) for k in sort(collect(keys(groups)))])
    commit = try readchomp(`git -C $ROOT rev-parse --short HEAD`) catch; "unknown" end
    open(joinpath(RUNS, "summary.csv"), "w") do io
        println(io, "# cl-ed-torus summary; commit $commit; src/cl-ed-torus/analyse.jl. Energies in E_C (incl. N*xi/2), momenta in 1/l_B.")
        println(io, "# d = zone states in the assumed topological ground manifold (1; 3 for LL1 nu=1/2); gap = E_{d+1}-E_d (neutral gap, torus);")
        println(io, "# splitting = E_d - E_1; gap_k = |k| of the state above the manifold relative to the ground state; complete = all g^2 sectors computed")
        println(io, "nu,N,Nphi,LL,thickness,width_lB,geometry,aspect,g,cm_deg,E0_per_N,d,manifold_K,splitting,gap,gap_K1,gap_K2,gap_k,complete,source")
        for r in res
            @printf(io, "%s,%d,%d,%d,%s,%.5f,%s,%.4f,%d,%d,%.10f,%d,%s,%.3e,%.10f,%d,%d,%.5f,%s,spectrum_%s.csv\n",
                r.nu, r.N, r.Nφ, r.LL, r.thick, r.width, r.angle == 60.0 ? "hex" : "rect", r.aspect, r.g, r.cmdeg,
                r.E0N, r.d, r.manifoldK, r.splitting, r.gap, r.gapK..., r.gapk, r.complete, r.tag)
        end
    end
    for r in res
        @printf("%-45s E0/N=%.6f split=%.2e gap=%.5f at K=%s |k|=%.3f %s\n", r.tag, r.E0N, r.splitting, r.gap, r.gapK, r.gapk, r.complete ? "" : "(partial)")
    end
end
main()
