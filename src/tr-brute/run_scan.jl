# Production driver for tr-brute. Usage (key=value arguments):
#   julia --project=. src/tr-brute/run_scan.jl N=5 Nphi=15 Ws=0.05,0.1 seeds=1:50 M=8 groups=5 \
#         xi=0 beta=0 g=3 out=runs/tr-brute/scan_N5.csv [dense_max=600] [tol=1e-10] [aspect=1]
# For each seed, the disorder is a fixed unit-strength Gaussian field (seed) scaled by W, so a
# realisation can be followed as W varies. Per (seed, W) one CSV row:
#   multiplet (states 1..g) Chern number on the M×M grid and on the (M/2)×(M/2) sub-grid,
#   group Chern numbers (groups of g states, energy-ordered), gaps, widths, θ=0 spectrum.
include(joinpath(@__DIR__, "tr-brute.jl"))
using .TrBrute, LinearAlgebra, Random, Printf, Dates
LinearAlgebra.BLAS.set_num_threads(1)

function parseargs(args)
    d = Dict{String,String}()
    for a in args
        k, v = split(a, "="; limit = 2); d[k] = v
    end
    d
end
parserange(s) = occursin(":", s) ? (p = parse.(Int, split(s, ":")); p[1]:p[end]) : parse.(Int, split(s, ","))

function main(args)
    o = parseargs(args)
    N = parse(Int, o["N"]); Nphi = parse(Int, o["Nphi"])
    Ws = parse.(Float64, split(o["Ws"], ","))
    seeds = parserange(o["seeds"])
    M = parse(Int, get(o, "M", "8")); g = parse(Int, get(o, "g", "3"))
    G = parse(Int, get(o, "groups", "5"))
    xi = parse(Float64, get(o, "xi", "0")); beta = parse(Float64, get(o, "beta", "0"))
    aspect = parse(Float64, get(o, "aspect", "1"))
    dense_max = parse(Int, get(o, "dense_max", "600")); tol = parse(Float64, get(o, "tol", "1e-10"))
    out = o["out"]
    par = get(o, "par", "1") == "1"
    # spec=<csv with q_lB,S_EC2lB2>: Gaussian disorder with that spectrum, scaled by W (W=1: as given)
    spec = nothing
    if haskey(o, "spec")
        lines = filter(l -> !startswith(l, "#") && !startswith(l, "q_lB"), readlines(o["spec"]))
        qs = [parse(Float64, split(l, ",")[1]) for l in lines]; Ss = [parse(Float64, split(l, ",")[2]) for l in lines]
        spec = (qs, Ss)
    end
    nev = g * G + 1
    commit = try strip(read(`git rev-parse --short HEAD`, String)) catch; "unknown" end
    t = Torus(Nphi; aspect = aspect); b = Basis(Nphi, N)
    V = beta == 0 ? coulomb() : coulomb(fang_howard(beta))
    tb = @elapsed (Hint = build_Hint(b, interaction_table(t, V)); hops = build_hops(b))
    println("# N=$N Nphi=$Nphi D=$(nbasis(b)) nnz=$(length(Hint.nzval)) build=$(round(tb, digits=1))s threads=$(Threads.nthreads())")
    flush(stdout)
    newfile = !isfile(out)
    io = open(out, "a")
    if newfile
        haskey(o, "spec") && println(io, "# DISORDER: Gaussian field with spectrum S(q) from $(o["spec"]) times W^2 (W=1: as given; modelled Gaussian statistics)")
        println(io, "# tr-brute scan: LLL torus ED + white/Gaussian-correlated disorder (Sheng 2003 normalisation <U_q U_-q> = W^2/A e^{-q^2 xi^2/2}), Coulomb with Fang-Howard beta (0 = zero thickness)")
        println(io, "# units: energies E_C = e^2/(4 pi eps eps0 l_B), W in E_C l_B, xi in l_B. Chern numbers normalised so the filled LLL has C=+1; sigma_xy = -(C/g) e^2/h in dictionary sign convention for the multiplet.")
        println(io, "# Cg = Chern number of the lowest g states on MxM twist grid; Cg_half on the (M/2)x(M/2) sub-grid; mindet = smallest |det| link overlap; Es_min = min over grid of E[g+1]-E[g]; Eb_max = max over grid of E[g]-E[1]")
        println(io, "# group k: C_k, gap above group k (min over grid), mean energy of group k (grid average) relative to group 1 mean")
        println(io, "# code: src/tr-brute/run_scan.jl, commit $commit, started $(now())")
        hdr = "N,Nphi,aspect,W,xi,beta,seed,M,g,Cg,Cg_half,mindet,Es_min,Es_theta0,Eb_max,E1_theta0"
        for k in 1:G
            hdr *= ",C_grp$k,C_grp$(k)_half,gap_grp$k,Erel_grp$k"
        end
        hdr *= ",time_s"
        println(io, hdr)
    end
    TrBrute.PAR_REALISATIONS[] = par
    tasks = [(seed, W) for seed in seeds for W in Ws]
    lk = ReentrantLock()
    function one(seed, W)
        t0 = time()
        unit = spec === nothing ? white_noise(t, 1.0, MersenneTwister(seed); xi = xi) :
               spectrum_field(t, spec[1], spec[2], MersenneTwister(seed))
        dis = W * unit
        E, Ψ = twist_grid(t, b, Hint, hops, dis, M, M, nev; tol = tol, dense_max = dense_max)
        Cg, md = chern_fhs(b, Ψ, 1:g)
        Ch, _ = chern_fhs(b, Ψ, 1:g; step = 2)
        Es = minimum(E[g+1, :, :] .- E[g, :, :]); Eb = maximum(E[g, :, :] .- E[1, :, :])
        grp = group_cherns(b, Ψ, E; g = g, ngroups = G)
        grph = group_cherns(b, Ψ, E; g = g, ngroups = G, step = 2)
        row = @sprintf("%d,%d,%.4f,%.5f,%.4f,%.4f,%d,%d,%d,%.6f,%.6f,%.4e,%.6e,%.6e,%.6e,%.8f",
                       N, Nphi, aspect, W, xi, beta, seed, M, g, Cg, Ch, md, Es, E[g+1, 1, 1] - E[g, 1, 1], Eb, E[1, 1, 1])
        E1m = grp[1].Emean
        for k in 1:G
            row *= @sprintf(",%.6f,%.6f,%.6e,%.6e", grp[k].C, grph[k].C, grp[k].gapabove, grp[k].Emean - E1m)
        end
        row *= @sprintf(",%.1f", time() - t0)
        lock(lk) do
            println(io, row); flush(io)
            println("seed=$seed W=$W Cg=$(round(Cg, digits=3)) half=$(round(Ch, digits=3)) Es=$(round(Es, sigdigits=3)) groups=", [round(Int, x.C) for x in grp], " t=$(round(time()-t0, digits=1))s")
            flush(stdout)
        end
    end
    if par && Threads.nthreads() > 1
        # realisations in parallel (each with serial matvecs); dynamic scheduling via a channel
        ch = Channel{Tuple{Int,Float64}}(length(tasks)); foreach(x -> put!(ch, x), tasks); close(ch)
        @sync for w in 1:Threads.nthreads()
            Threads.@spawn for (seed, W) in ch
                one(seed, W)
            end
        end
    else
        for (seed, W) in tasks
            one(seed, W)
        end
    end
    close(io)
end
main(ARGS)
