# Post-processing of runs/cl-ed-sphere/raw/*.csv:
#   julia --project=. src/cl-ed-sphere/analysis.jl
# Writes
#   runs/cl-ed-sphere/spectra.csv        all raw rows (deduplicated), brief's columns
#   runs/cl-ed-sphere/charge_gaps.csv    per-N quasihole/quasiparticle energies and charge gaps (Morf et al. 2002 eqs. (5)–(8))
#   runs/cl-ed-sphere/extrapolations.csv 1/N fits (thermodynamic convention)
#   runs/cl-ed-sphere/cost.csv           Lz-sector dimension and wall time per diagonalisation
include(joinpath(@__DIR__, "cl-ed-sphere.jl"))
using .ClEdSphere, CSV, DataFrames, Printf, Dates

const RUNS = joinpath(@__DIR__, "..", "..", "runs", "cl-ed-sphere")

function load()
    files = filter(f -> endswith(f, ".csv"), readdir(joinpath(RUNS, "raw"); join = true))
    dfs = [CSV.read(f, DataFrame; comment = "#", types = Dict(:nu => String, :S => String, :E_per_particle => Union{Missing,Float64}))
           for f in files]
    df = vcat(filter(d -> nrow(d) > 0, dfs)...; cols = :union)
    # deduplicate (the same state may be computed by a light and a heavy run): keep the first
    unique(df, [:nu, :N, :twoQ, :LL, :thickness_model, :width, :gap_type, :level])
end

parse_rat(s) = (a = split(string(s), "//"); parse(Int, a[1]) // parse(Int, a[2]))

"Least-squares fit in 1/N of degree `deg`; returns (intercept, coefficients)."
fit1N(N, y, deg) = (a = polyfit(1 ./ N, y, deg); (a[1], a))

function main()
    df = load()
    commit = try readchomp(`git -C $(@__DIR__) rev-parse --short HEAD`) catch; "unknown" end
    hdr = "# cl-ed-sphere analysis, commit $commit (working tree may be ahead), $(now()); units E_C (dictionary); see nodes/cl-ed-sphere.md"
    sort!(df, [:nu, :LL, :thickness_model, :N, :gap_type, :level])
    open(joinpath(RUNS, "spectra.csv"), "w") do io
        println(io, hdr)
        println(io, "# energy: E_C of the sphere's l_B (background included; for neutral rows the gap E1-E0); energy_rescaled = energy*sqrt(nu*2Q/N); E_per_particle = rescaled ground-state energy per particle")
        CSV.write(io, df; append = true, writeheader = true)
    end
    cost = df[in.(df.gap_type, Ref(["ground", "qh_state", "qp_state"])), [:nu, :N, :twoQ, :LL, :thickness_model, :gap_type, :dim, :seconds]]
    open(joinpath(RUNS, "cost.csv"), "w") do io
        println(io, hdr); println(io, "# seconds: wall time of the diagonalisation (machine shared with other jobs; light runs 2 threads, heavy 10)")
        CSV.write(io, cost; append = true, writeheader = true)
    end

    gaprows = DataFrame()
    exrows = DataFrame()
    for g in groupby(df, [:nu, :LL, :thickness_model, :width])
        nu = parse_rat(g.nu[1])
        st = state_for(nu)
        ν = Float64(nu)
        gs = sort(g[g.gap_type .== "ground", :], :N)
        Ngs = collect(gs.N); eps = collect(Float64, gs.E_per_particle)
        key = (nu = string(nu), LL = g.LL[1], thickness_model = g.thickness_model[1], width = g.width[1])
        # ground-state energy per particle: linear and quadratic in 1/N using sizes N ≥ 6
        sel = Ngs .≥ 6
        if count(sel) ≥ 3
            e1, _ = fit1N(Ngs[sel], eps[sel], 1)
            e2, _ = fit1N(Ngs[sel], eps[sel], 2)
            push!(exrows, (; key..., quantity = "E_per_particle", value = e1, alt_quadratic = e2,
                           sizes = join(Ngs[sel], " "), note = "linear fit in 1/N (alt: quadratic)"); promote = true)
        end
        neu = sort(g[g.gap_type .== "neutral", :], :N)
        # charge gaps
        E0f = length(Ngs) ≥ 2 ? interp_eps(Ngs, eps; order = 1) : nothing
        qrows = []
        for r in eachrow(g[in.(g.gap_type, Ref(["qh_state", "qp_state"])), :])
            N = r.N
            i = findfirst(==(N), Ngs)
            E0r, how = if i !== nothing
                gs.energy_rescaled[i], "same N"
            elseif E0f !== nothing && minimum(Ngs) < N < maximum(Ngs)
                E0f(N), "interpolated in 1/N"
            elseif E0f !== nothing
                E0f(N), "extrapolated in 1/N"
            else
                continue
            end
            Aq = Aq_correction(st, N)
            e = r.energy_rescaled - E0r
            push!(qrows, (; key..., N, kind = r.gap_type == "qh_state" ? "qh" : "qp", twoQ = r.twoQ, L = r.L,
                          e_raw = e, Aq, e_corr = e - Aq, E0_source = how))
        end
        isempty(qrows) && continue
        q = DataFrame(qrows)
        append!(gaprows, q; promote = true)
        for kind in ("qh", "qp")
            s = sort(q[(q.kind .== kind) .& (q.N .≥ 4), :], :N)
            nrow(s) ≥ 3 || continue
            v1, _ = fit1N(s.N, s.e_corr, 1)
            v2, _ = fit1N(s.N, s.e_corr, 2)
            push!(exrows, (; key..., quantity = "e_corr_" * kind, value = v1, alt_quadratic = v2,
                           sizes = join(s.N, " "), note = "Morf eq.(7), linear fit in 1/N, N>=4 (alt: quadratic)"); promote = true)
        end
        # gap per N where both exist, and the sum of the extrapolated qh, qp
        both = innerjoin(q[q.kind .== "qh", [:N, :e_corr]], q[q.kind .== "qp", [:N, :e_corr]], on = :N, makeunique = true)
        if nrow(both) ≥ 3
            s = sort(both[both.N .≥ 4, :], :N)
            if nrow(s) ≥ 3
                v1, _ = fit1N(s.N, s.e_corr .+ s.e_corr_1, 1)
                v2, _ = fit1N(s.N, s.e_corr .+ s.e_corr_1, 2)
                push!(exrows, (; key..., quantity = "charge_gap", value = v1, alt_quadratic = v2,
                               sizes = join(s.N, " "), note = "sum qh+qp at equal N, linear fit in 1/N (alt: quadratic)"); promote = true)
            end
        end
    end
    open(joinpath(RUNS, "charge_gaps.csv"), "w") do io
        println(io, hdr)
        println(io, "# Morf, d'Ambrumenil, Das Sarma PRB 66 075408 (2002) eqs. (5)-(8): e = E'(2S0 +- 1/p) - E'(2S0), E' = E*sqrt(nu*2S/N) (units e^2/(eps l0) of the infinite system); Aq = -q^2 sqrt(nu/2N), q = nu/p; e_corr = e - Aq. qh = flux +1/p, qp = flux -1/p")
        println(io, "# E0_source: ground-state energy at 2S0 from the same N, or (non-integer 2S0) linear interpolation of eps(N) in 1/N between the nearest computed sizes (hypothesis H-interp)")
        CSV.write(io, gaprows; append = true, writeheader = true)
    end
    open(joinpath(RUNS, "extrapolations.csv"), "w") do io
        println(io, hdr)
        println(io, "# thermodynamic-convention extrapolations; these are fits, not error-barred results: the spread linear vs quadratic is a lower bound on the extrapolation error")
        CSV.write(io, exrows; append = true, writeheader = true)
    end
    println(exrows)
end

main()
