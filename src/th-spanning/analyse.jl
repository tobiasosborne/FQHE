# Aggregate runs/th-spanning/<tag>/ scan_*.csv and edges_*.csv into summary tables.
# Usage: julia --project=. src/th-spanning/analyse.jl <tag> [<tag2> ...]
# Writes runs/th-spanning/<tag>/summary_*.csv and prints the tables.
using CSV, DataFrames, Statistics, Printf

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
se(x) = length(x) > 1 ? std(x) / sqrt(length(x)) : NaN

function load(tag, pre)
    dir = joinpath(ROOT, "runs/th-spanning", tag)
    fs = filter(f -> startswith(f, pre) && endswith(f, ".csv"), readdir(dir))
    isempty(fs) && return DataFrame()
    vcat([CSV.read(joinpath(dir, f), DataFrame) for f in fs]...; cols=:union)
end

function analyse(tag)
    dir = joinpath(ROOT, "runs/th-spanning", tag)
    sc = load(tag, "scan_"); ed = load(tag, "edges_")
    println("\n==== $tag: $(length(unique(sc.seed))) seeds, h⁻¹ ∈ $(sort(unique(sc.hinv))) ====")
    # ---- outermost wrapping window per (seed, h, adj): first rising edge and last falling edge
    rows = DataFrame(seed=Int[], hinv=Float64[], adj=Int[], nedges=Int[], nu_on=Float64[], Q_on=Float64[],
                     nu_off=Float64[], Q_off=Float64[])
    for g in groupby(ed, [:seed, :hinv, :adj])
        r = g[g.dir .== "rising", :]; f = g[g.dir .== "falling", :]
        nu_on = isempty(r) ? NaN : minimum(r.nu_edge); nu_off = isempty(f) ? NaN : maximum(f.nu_edge)
        Q_on = isempty(r) ? NaN : (r.Q_lo[argmin(r.nu_edge)] + r.Q_hi[argmin(r.nu_edge)]) / 2
        Q_off = isempty(f) ? NaN : (f.Q_lo[argmax(f.nu_edge)] + f.Q_hi[argmax(f.nu_edge)]) / 2
        push!(rows, (g.seed[1], g.hinv[1], g.adj[1], nrow(g), nu_on, Q_on, nu_off, Q_off))
    end
    # seeds with no wrapping at any ν̄ on the scan: no edges at all
    allkeys = unique(sc[:, [:seed, :hinv]])
    for k in eachrow(allkeys), adj in (4, 8)
        any((rows.seed .== k.seed) .& (rows.hinv .== k.hinv) .& (rows.adj .== adj)) && continue
        s = sc[(sc.seed .== k.seed) .& (sc.hinv .== k.hinv), :]
        w = adj == 4 ? any((s.wx4 .+ s.wy4) .> 0) : any((s.wx8 .+ s.wy8) .> 0)
        push!(rows, (k.seed, k.hinv, adj, 0, w ? -Inf : NaN, NaN, w ? Inf : NaN, NaN))
    end
    sort!(rows, [:adj, :seed, :hinv])
    CSV.write(joinpath(dir, "summary_edges.csv"), rows)
    hs = sort(unique(rows.hinv)); hmax = maximum(hs)
    println("Outermost wrapping window edges (any-direction wrap), mean ± s.e. over seeds with a window;")
    println("Δ = edge(h) − edge(finest h) for the same seed (finest h⁻¹ = $hmax)")
    @printf("%4s %6s %5s %10s %10s %10s %10s %10s %10s %10s %10s %6s\n", "adj", "h⁻¹", "nwin", "ν_on", "±", "Q_on", "±",
            "ν_off", "±", "Q_off", "±", "#mult")
    tab = DataFrame()
    for adj in (4, 8), h in hs
        g = rows[(rows.adj .== adj) .& (rows.hinv .== h) .& isfinite.(rows.nu_on) .& isfinite.(rows.nu_off), :]
        @printf("%4d %6g %5d %10.5f %10.5f %10.4f %10.4f %10.5f %10.5f %10.4f %10.4f %6d\n", adj, h, nrow(g),
                mean(g.nu_on), se(g.nu_on), mean(g.Q_on), se(g.Q_on), mean(g.nu_off), se(g.nu_off),
                mean(g.Q_off), se(g.Q_off), count(g.nedges .> 2))
        append!(tab, DataFrame(adj=adj, hinv=h, nwin=nrow(g), nu_on=mean(g.nu_on), nu_on_se=se(g.nu_on),
            Q_on=mean(g.Q_on), Q_on_se=se(g.Q_on), nu_off=mean(g.nu_off), nu_off_se=se(g.nu_off),
            Q_off=mean(g.Q_off), Q_off_se=se(g.Q_off), n_multiple_windows=count(g.nedges .> 2)))
    end
    CSV.write(joinpath(dir, "summary_window.csv"), tab)
    # paired differences vs finest h
    println("Paired (same seed) shifts relative to h⁻¹ = $hmax: mean, max|·| of Δν_on, Δν_off, ΔQ_on, ΔQ_off")
    pd = DataFrame()
    for adj in (4, 8), h in hs
        h == hmax && continue
        a = rows[(rows.adj .== adj) .& (rows.hinv .== h), :]; b = rows[(rows.adj .== adj) .& (rows.hinv .== hmax), :]
        j = innerjoin(a, b, on=:seed, makeunique=true)
        j = j[isfinite.(j.nu_on) .& isfinite.(j.nu_on_1) .& isfinite.(j.nu_off) .& isfinite.(j.nu_off_1), :]
        nrow(j) == 0 && continue
        don = j.nu_on .- j.nu_on_1; doff = j.nu_off .- j.nu_off_1; qon = j.Q_on .- j.Q_on_1; qoff = j.Q_off .- j.Q_off_1
        @printf("  adj %d h⁻¹ %-4g n=%2d  Δν_on %+.5f (max %.5f)  Δν_off %+.5f (max %.5f)  ΔQ_on %+.4f (max %.4f)  ΔQ_off %+.4f (max %.4f)\n",
                adj, h, nrow(j), mean(don), maximum(abs.(don)), mean(doff), maximum(abs.(doff)),
                mean(qon), maximum(abs.(qon)), mean(qoff), maximum(abs.(qoff)))
        append!(pd, DataFrame(adj=adj, hinv=h, n=nrow(j), dnu_on_mean=mean(don), dnu_on_maxabs=maximum(abs.(don)),
            dnu_off_mean=mean(doff), dnu_off_maxabs=maximum(abs.(doff)), dQ_on_mean=mean(qon), dQ_on_maxabs=maximum(abs.(qon)),
            dQ_off_mean=mean(qoff), dQ_off_maxabs=maximum(abs.(qoff))))
    end
    CSV.write(joinpath(dir, "summary_paired.csv"), pd)
    # 4 vs 8 bracket per seed and h
    println("4- vs 8-adjacency bracket: mean and max over seeds of ν_on(4) − ν_on(8), ν_off(8) − ν_off(4)")
    for h in hs
        a = rows[(rows.adj .== 4) .& (rows.hinv .== h), :]; b = rows[(rows.adj .== 8) .& (rows.hinv .== h), :]
        j = innerjoin(a, b, on=:seed, makeunique=true)
        j = j[isfinite.(j.nu_on) .& isfinite.(j.nu_on_1) .& isfinite.(j.nu_off) .& isfinite.(j.nu_off_1), :]
        nrow(j) == 0 && continue
        x = j.nu_on .- j.nu_on_1; y = j.nu_off_1 .- j.nu_off
        @printf("  h⁻¹ %-4g n=%2d  on: mean %.5f max %.5f | off: mean %.5f max %.5f | seeds with any difference %d\n",
                h, nrow(j), mean(x), maximum(x), mean(y), maximum(y), count((abs.(x) .> 0) .| (abs.(y) .> 0)))
    end
    # crossing probability and Q on the scan grid
    s0 = sc[sc.from_bisection .== 0, :]
    P = combine(groupby(s0, [:hinv, :nu_bar]), :Q => mean => :Q, :Q => se => :Q_se,
        [:wx4, :wy4] => ((x, y) -> mean((x .+ y) .> 0)) => :P4_any,
        [:wx8, :wy8] => ((x, y) -> mean((x .+ y) .> 0)) => :P8_any,
        :wx4 => mean => :P4_x, :wy4 => mean => :P4_y, :seed => length => :nseeds)
    sort!(P, [:hinv, :nu_bar])
    CSV.write(joinpath(dir, "summary_crossing.csv"), P)
    println("Crossing probability P_any (4 / 8) and Q⋆ on the scan grid:")
    for h in hs
        g = P[P.hinv .== h, :]
        println("  h⁻¹=$h: ", join([@sprintf("%.3f:%.2f/%.2f Q%.3f", r.nu_bar, r.P4_any, r.P8_any, r.Q) for r in eachrow(g) if r.nu_bar > 0.305 && r.nu_bar < 0.36], "  "))
    end
    # ensemble crossing probability from the per-seed windows (fine ν̄ grid), and the ν̄ where it
    # crosses 1/2 on each side (= median onset / offset over seeds)
    println("Ensemble wrapping window: median ν_on, ν_off (P_wrap = 1/2 crossings); P_wrap at ν̄ = 1/3")
    cw = DataFrame()
    grid = collect(0.29:0.0005:0.38)
    for adj in (4, 8), h in hs
        g = rows[(rows.adj .== adj) .& (rows.hinv .== h), :]
        nseed = nrow(g)
        Pw = [count((g.nu_on .< x) .& (g.nu_off .> x)) / nseed for x in grid]
        fin = g[isfinite.(g.nu_on) .& isfinite.(g.nu_off), :]
        @printf("  adj %d h⁻¹ %-4g seeds %2d (with window %2d): median ν_on %.5f, median ν_off %.5f, P_wrap(1/3) %.3f\n",
                adj, h, nseed, nrow(fin), median(fin.nu_on), median(fin.nu_off),
                count((g.nu_on .< 1/3) .& (g.nu_off .> 1/3)) / nseed)
        append!(cw, DataFrame(adj=adj, hinv=h, nu_bar=grid, P_wrap=Pw, nseeds=nseed))
    end
    CSV.write(joinpath(dir, "summary_crossing_from_windows.csv"), cw)
    # Q⋆ at the fixed fillings (computed at every h), paired with the finest h
    println("Q⋆ at fixed ν̄ (mean ± s.e. over seeds) and paired shift vs finest h:")
    fx = DataFrame()
    for ν in (0.30, 0.32, 1/3), h in hs
        a = sc[(abs.(sc.nu_bar .- ν) .< 1e-7) .& (sc.hinv .== h), :]
        b = sc[(abs.(sc.nu_bar .- ν) .< 1e-7) .& (sc.hinv .== hmax), :]
        nrow(a) == 0 && continue
        j = innerjoin(a[:, [:seed, :Q]], b[:, [:seed, :Q]], on=:seed, makeunique=true)
        dq = j.Q .- j.Q_1
        @printf("  ν̄=%.4f h⁻¹=%-4g n=%2d Q=%.5f ± %.5f   ΔQ(paired) mean %+.5f max|·| %.5f\n", ν, h, nrow(a),
                mean(a.Q), se(a.Q), mean(dq), maximum(abs.(dq)))
        append!(fx, DataFrame(nu_bar=ν, hinv=h, n=nrow(a), Q=mean(a.Q), Q_se=se(a.Q), dQ_mean=mean(dq), dQ_maxabs=maximum(abs.(dq))))
    end
    CSV.write(joinpath(dir, "summary_Qfixed.csv"), fx)
    # solver health
    @printf("solver: %d solves, max residual %.2e E_C, cold restarts %d\n", nrow(sc), maximum(sc.residual), sum(sc.coldstart))
end

for t in ARGS; analyse(t); end
