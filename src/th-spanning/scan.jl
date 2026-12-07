# Scan driver for th-spanning (DIAGNOSTIC ONLY). For each donor realisation (seed) and each grid
# spacing h on the SAME physical cell: solve dis-screening at T (default 0) for a list of mean
# fillings ν̄ (warm-started chain), record the pinned set's area fraction Q⋆ and its wrapping under
# 4- and 8-adjacency, then bisect every change of the wrapping indicator in ν̄.
#
# Usage:
#   julia --project=. src/th-spanning/scan.jl <tag> <L_over_l> <gap_EC> <hinv list, e.g. 0.5,1,2,4>
#         <seeds, e.g. 1:8> [T_K=0] [margin_kT=3] [nbisect=6] [tol=1e-7]
# Writes runs/th-spanning/<tag>/scan_s<seed>_h<hinv>.csv, edges_s<seed>_h<hinv>.csv, sidecar.toml.
#
# Physical model (all SYNTHETIC or DEMO; not a sample of record):
#   electron density at which ν = 1/3 fixes B (n = 1e11 cm⁻² → B = 12.41 T); ν̄ is then varied at
#   fixed B (gate-like scan), so ℓ_B, E_C and the energy function are the same at every ν̄ and h.
#   Donors: Poisson sheet n_d = 1e11 cm⁻² at setback 80 nm (the dis-screening demo values),
#   potential by dis-screening's exact Fourier sum with Fang–Howard (b/(b+q))³, b = 0.2/nm; the
#   same Fang–Howard form factor in the e–e kernel. Energy function: dis-screening's
#   ef_synthetic_ll (free spin-split LLs, 0.1 meV box DOS) + one SYNTHETIC jump of size gap_EC·E_C at ν = 1/3.
# dis-screening code: by default the snapshot of its committed draft d9849c0 made by
# src/th-spanning/pin_dis_screening.sh (the working tree is being revised); override with
# DIS_SCREENING_SRC=<dir>.
const DS_SRC = get(ENV, "DIS_SCREENING_SRC",
                   normpath(joinpath(@__DIR__, "..", "..", "scratch", "th-spanning", "dis-screening@d9849c0")))
include(joinpath(DS_SRC, "dis-screening.jl"))
include(joinpath(@__DIR__, "th-spanning.jl"))
using .DisScreening, .ThSpanning, Random, Printf, TOML, Dates
const DS = DisScreening

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const NU_F = 1 / 3

function setup(Lℓ, Δ)
    mat = DS.load_materials(joinpath(ROOT, "data/materials/gaas.toml"))
    n_cm2 = 1e11
    B = DS.n_cm2_to_B(n_cm2, NU_F); s = DS.scales(mat, B)
    p = (n_cm2=n_cm2, B=B, ℓ_nm=s.ℓ_nm, EC_meV=s.EC_meV, d=80 / s.ℓ_nm, b=0.2 * s.ℓ_nm,
         nd=1e11 * 1e-14 * s.ℓ_nm^2, L=Lℓ, Δ=Δ)
    ef0 = DS.ef_synthetic_ll(mat, B; nlevels=2, box_width_meV=0.1, frac_jumps=[NU_F => Δ])
    mat, p, ef0
end

struct Sol
    ν̄::Float64; r::Any; Q::Float64; s4::Any; s8::Any; coldstart::Bool
end

function masks(ef0, r, T, kT, margin_kT)
    T == 0 ? DS.pinned_mask(r, NU_F) : DS.incompressible_mask(ef0, r, NU_F; margin=margin_kT * kT)
end

function solve1(g, V, ef, ef0, p, ν̄, ν0, T, kT, margin_kT, tol)
    cold = ν0 === nothing
    r = try
        DS.solve_screening(g, V, ef, ν̄; formfactor=DS.fang_howard(p.b), tol=tol, maxiter=200_000, ν0=ν0)
    catch e
        cold = true
        DS.solve_screening(g, V, ef, ν̄; formfactor=DS.fang_howard(p.b), tol=tol, maxiter=200_000)
    end
    m = masks(ef0, r, T, kT, margin_kT)
    Sol(ν̄, r, count(m) / length(m), wrap_stats(m; adj=4), wrap_stats(m; adj=8), cold)
end

nearest(sols, ν̄) = sols[argmin([abs(s.ν̄ - ν̄) for s in sols])]

function run(tag, Lℓ, Δ, hinvs, seeds; T_K=0.0, margin_kT=3.0, nbisect=6, tol=1e-7,
             νs=collect(0.290:0.004:0.378), νfixed=[0.30, 0.32, 1/3], δbr=0.002)
    mat, p, ef0 = setup(Lℓ, Δ)
    kT = DS.K_B * T_K / DS.MEV / p.EC_meV
    ef = T_K > 0 ? DS.thermal_smooth(ef0, kT) : ef0
    out = joinpath(ROOT, "runs/th-spanning", tag); mkpath(out)
    open(joinpath(out, "sidecar_" * Dates.format(Dates.now(), "yyyymmddTHHMMSS") * ".toml"), "w") do io
        TOML.print(io, Dict{String,Any}("tag" => tag, "L_over_lB" => Lℓ, "L_nm" => Lℓ * p.ℓ_nm,
            "gap_EC_SYNTHETIC" => Δ, "gap_meV" => Δ * p.EC_meV, "B_T" => p.B, "lB_nm" => p.ℓ_nm,
            "EC_meV" => p.EC_meV, "T_K" => T_K, "kT_over_EC" => kT, "margin_kT" => margin_kT,
            "nu_f" => NU_F, "nu_bar_scan" => νs, "nu_bar_fixed" => νfixed, "refine_bracket" => δbr, "nbisect" => nbisect, "tol_EC" => tol,
            "hinv_list" => hinvs, "seeds" => collect(seeds),
            "donors" => "Poisson sheet n_d=1e11 cm^-2 at 80 nm (dis-screening demo values, not a sample), Fang-Howard (b/(b+q))^3, b=0.2/nm; exact Fourier sum DS.donor_potential",
            "energy_function" => ef0.label,
            "pinned_set" => T_K == 0 ? "T=0: cells with |nu-1/3|<=1e-12 (exact pinning by the prox)" :
                "T>0 CONVENTION: w=lambda-u inside the T=0 gap shrunk by margin_kT*kT at each edge (dis-screening incompressible_mask)",
            "code" => "src/th-spanning/scan.jl", "dis_screening_src" => DS_SRC, "commit" => DS.gitcommit(),
            "status" => "DIAGNOSTIC, SYNTHETIC energy function, demo donor parameters"); sorted=true)
    end
    DS.FFTW.set_num_threads(1)   # parallelism is over seeds (one per Julia thread)
    Threads.@threads :dynamic for seed in collect(seeds)
        R = DS.random_donors(MersenneTwister(seed), DS.Grid(8, 8, Lℓ, Lℓ), p.nd)
        prev_edges = nothing   # edges found on the next-coarser grid of this seed
        for hinv in hinvs
            N = round(Int, Lℓ * hinv); g = DS.Grid(N, N, Lℓ, Lℓ)
            tag2 = @sprintf("s%d_h%g", seed, hinv)
            fe = joinpath(out, "edges_$tag2.csv")
            if isfile(fe) && isfile(joinpath(out, "scan_$tag2.csv"))
                # resume: this level was computed by an earlier run with the same tag; reuse its edges
                prev_edges = [(adj=parse(Int, f[4]), dir=String(f[5]), lo=parse(Float64, f[6]),
                               hi=parse(Float64, f[7]), Qlo=parse(Float64, f[9]), Qhi=parse(Float64, f[10]),
                               nu_edge=parse(Float64, f[8])) for f in split.(readlines(fe)[2:end], ',')]
                @printf("seed %d h=ℓ/%g: reused from earlier run\n", seed, hinv)
                continue
            end
            V = DS.donor_potential(g, R, p.d; formfactor=q -> (p.b / (p.b + q))^3)
            t0 = time()
            sols = Sol[]
            edges = []
            function solveat(ν̄)
                k = findfirst(x -> x.ν̄ == ν̄, sols); k === nothing || return sols[k]
                sm = solve1(g, V, ef, ef0, p, ν̄, isempty(sols) ? nothing : nearest(sols, ν̄).r.ν,
                            T_K, kT, margin_kT, tol); push!(sols, sm); sm
            end
            ind(s, key) = getfield(s, key).wraps_any
            function bisect!(a, b, adj, key, dir)
                for _ in 1:nbisect
                    sm = solveat((a.ν̄ + b.ν̄) / 2)
                    ind(sm, key) == ind(a, key) ? (a = sm) : (b = sm)
                end
                push!(edges, (adj=adj, dir=dir, lo=a.ν̄, hi=b.ν̄, Qlo=a.Q, Qhi=b.Q, nu_edge=(a.ν̄ + b.ν̄) / 2))
            end
            fixed = Sol[solveat(x) for x in νfixed]          # Q⋆ at fixed ν̄, every h
            refined = false
            if prev_edges !== nothing && !isempty(prev_edges)
                # refine mode: bracket each edge of the coarser grid by ±δ; fall back to a scan if
                # the bracket does not show the expected change
                ok = true
                for e in prev_edges
                    key = e.adj == 4 ? :s4 : :s8
                    a = solveat(e.nu_edge - δbr); b = solveat(e.nu_edge + δbr)
                    want = e.dir == "rising" ? (false, true) : (true, false)
                    if (ind(a, key), ind(b, key)) == want
                        bisect!(a, b, e.adj, key, e.dir)
                    else
                        ok = false; break
                    end
                end
                refined = ok
                ok || empty!(edges)
            end
            if !refined
                scan = Sol[]
                for ν̄ in νs; push!(scan, solveat(ν̄)); end
                for (adj, key) in ((4, :s4), (8, :s8)), k in 1:length(scan)-1
                    a, b = scan[k], scan[k+1]
                    ind(a, key) == ind(b, key) && continue
                    bisect!(a, b, adj, key, ind(a, key) ? "falling" : "rising")
                end
            end
            prev_edges = copy(edges)
            # consistency of the edge list with the fixed-ν̄ solves (catches windows that a refine
            # step could miss): wraps(ν̄) must equal the parity of edges below ν̄
            ncons = 0
            for (adj, key) in ((4, :s4), (8, :s8)), f in fixed
                nb = count(e -> e.adj == adj && e.nu_edge < f.ν̄, edges)
                ind(f, key) == isodd(nb) || (ncons += 1)
            end
            ncons > 0 && @printf("WARNING seed %d h=ℓ/%g: %d fixed-ν̄ wrap indicators inconsistent with the edge list\n", seed, hinv, ncons)
            scan = refined ? Sol[] : [s for s in sols if any(x -> x == s.ν̄, νs)]
            open(joinpath(out, "scan_$tag2.csv"), "w") do io
                println(io, "seed,hinv,N,nu_bar,Q,ncl4,largest4,wx4,wy4,ncl8,largest8,wx8,wy8,residual,iterations,coldstart,from_bisection")
                for (i, s) in enumerate(sort(sols; by=x -> x.ν̄))
                    fb = !(any(x -> x === s, scan) || any(x -> x === s, fixed))
                    @printf(io, "%d,%g,%d,%.8f,%.8f,%d,%.6f,%d,%d,%d,%.6f,%d,%d,%.3e,%d,%d,%d\n", seed, hinv, N,
                        s.ν̄, s.Q, s.s4.nclusters, s.s4.largest, s.s4.wraps_x, s.s4.wraps_y,
                        s.s8.nclusters, s.s8.largest, s.s8.wraps_x, s.s8.wraps_y,
                        s.r.residual, s.r.iterations, s.coldstart, fb)
                end
            end
            open(joinpath(out, "edges_$tag2.csv"), "w") do io
                println(io, "seed,hinv,N,adj,dir,nu_lo,nu_hi,nu_edge,Q_lo,Q_hi")
                for e in edges
                    @printf(io, "%d,%g,%d,%d,%s,%.8f,%.8f,%.8f,%.8f,%.8f\n", seed, hinv, N, e.adj, e.dir,
                            e.lo, e.hi, e.nu_edge, e.Qlo, e.Qhi)
                end
            end
            nconv = count(s -> s.r.converged, sols)
            @printf("seed %d h=ℓ/%g N=%d (%s): %d solves (%d converged) in %.0f s; edges: %s\n", seed, hinv, N, refined ? "refined" : "scanned",
                    length(sols), nconv, time() - t0,
                    join([@sprintf("%d%s%.4f", e.adj, e.dir == "rising" ? "↑" : "↓", e.nu_edge) for e in edges], " "))
            flush(stdout)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    tag = ARGS[1]; Lℓ = parse(Float64, ARGS[2]); Δ = parse(Float64, ARGS[3])
    hinvs = parse.(Float64, split(ARGS[4], ","))
    sr = split(ARGS[5], ":"); seeds = parse(Int, sr[1]):parse(Int, sr[end])
    T_K = length(ARGS) >= 6 ? parse(Float64, ARGS[6]) : 0.0
    mk = length(ARGS) >= 7 ? parse(Float64, ARGS[7]) : 3.0
    nb = length(ARGS) >= 8 ? parse(Int, ARGS[8]) : 6
    tol = length(ARGS) >= 9 ? parse(Float64, ARGS[9]) : 1e-7
    run(tag, Lℓ, Δ, hinvs, seeds; T_K=T_K, margin_kT=mk, nbisect=nb, tol=tol)
end
