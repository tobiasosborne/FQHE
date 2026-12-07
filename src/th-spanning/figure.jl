# Figure for th-spanning (SYNTHETIC energy function; diagnostic). Reads runs/th-spanning/<tag>/summary_*.csv
# Usage: julia --project=. src/th-spanning/figure.jl  → runs/th-spanning/th-spanning.png
using CSV, DataFrames, CairoMakie, Statistics
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
rd(tag, f) = (p = joinpath(ROOT, "runs/th-spanning", tag, f); isfile(p) ? CSV.read(p, DataFrame) : DataFrame())
fig = Figure(size=(1100, 820), fontsize=14)
# (a) Q⋆ at fixed ν̄ vs h, L = 64
ax = Axis(fig[1, 1], xlabel="grid spacing h / ℓ_B", ylabel="Q⋆ (pinned area fraction)", xscale=log2,
          title="(a) Q⋆ at fixed ν̄ (L = 64 ℓ_B; mean ± s.e.)")
q = rd("L64", "summary_Qfixed.csv"); q = q[q.n .== maximum(q.n), :]   # levels with all 16 seeds
for (ν, c) in zip((0.30, 0.32, 1/3), (:steelblue, :darkorange, :seagreen))
    g = sort(q[abs.(q.nu_bar .- ν) .< 1e-6, :], :hinv)
    nrow(g) == 0 && continue
    scatterlines!(ax, 1 ./ g.hinv, g.Q, color=c, label="ν̄ = $(round(ν, digits=4))")
    errorbars!(ax, 1 ./ g.hinv, g.Q, g.Q_se, color=c)
end
axislegend(ax, position=:rb)
# (b) paired shifts vs finest h: |ΔQ| at ν̄ = 0.32 and |Δν_on|, |Δν_off|
ax = Axis(fig[1, 2], xlabel="grid spacing h / ℓ_B", ylabel="mean |shift| vs finest h (same realisation)",
          xscale=log2, yscale=log10, title="(b) paired shifts vs finest h (L = 64, 4-adj)")
pd = rd("L64", "summary_paired.csv"); p4 = sort(pd[pd.adj .== 4, :], :hinv)
q2 = rd("L64", "summary_Qfixed.csv"); g = sort(q2[abs.(q2.nu_bar .- 0.32) .< 1e-6, :], :hinv); g = g[g.dQ_maxabs .> 0, :]
scatterlines!(ax, 1 ./ g.hinv, abs.(g.dQ_mean), label="|ΔQ⋆| at ν̄ = 0.32")
scatterlines!(ax, 1 ./ p4.hinv, max.(abs.(p4.dnu_on_maxabs), 1e-7), label="max |Δν_on|")
scatterlines!(ax, 1 ./ p4.hinv, max.(abs.(p4.dnu_off_maxabs), 1e-7), label="max |Δν_off|")
hlines!(ax, [3.9e-6], linestyle=:dash, color=:gray); text!(ax, 0.3, 4.5e-6, text="bisection resolution", fontsize=11, color=:gray)
axislegend(ax, position=:rb)
# (c) crossing probability from windows, finest h available for each L
ax = Axis(fig[2, 1], xlabel="mean filling ν̄", ylabel="P_wrap (fraction of realisations)",
          title="(c) wrapping probability of the 1/3-pinned set (4-adj, finest h)")
for (tag, c) in (("L32", :steelblue), ("L64", :darkorange), ("L128", :seagreen))
    cw = rd(tag, "summary_crossing_from_windows.csv"); nrow(cw) == 0 && continue
    full = cw[cw.nseeds .== maximum(cw.nseeds), :]; hm = maximum(full.hinv)   # finest h with all seeds
    g = cw[(cw.adj .== 4) .& (cw.hinv .== hm), :]
    lines!(ax, g.nu_bar, g.P_wrap, color=c, label="$(tag[2:end]) ℓ_B, h = ℓ_B/$(hm), $(g.nseeds[1]) seeds")
end
vlines!(ax, [1/3], color=:gray, linestyle=:dot); axislegend(ax, position=:lt, labelsize=11)
# (d) Q⋆ at the wrapping onset vs h for each L
ax = Axis(fig[2, 2], xlabel="grid spacing h / ℓ_B", ylabel="Q⋆ at onset / offset of wrapping", xscale=log2,
          title="(d) Q⋆ at the wrapping edges (4-adj; mean ± s.e.)")
for (tag, c) in (("L32", :steelblue), ("L64", :darkorange), ("L128", :seagreen))
    w = rd(tag, "summary_window.csv"); nrow(w) == 0 && continue
    g = sort(w[(w.adj .== 4) .& (w.nwin .== maximum(w.nwin)), :], :hinv)   # levels with all seeds
    scatterlines!(ax, 1 ./ g.hinv, g.Q_on, color=c, label="onset, L = $(tag[2:end])")
    errorbars!(ax, 1 ./ g.hinv, g.Q_on, g.Q_on_se, color=c)
    scatterlines!(ax, 1 ./ g.hinv, g.Q_off, color=c, marker=:utriangle, linestyle=:dash, label="offset")
end
axislegend(ax, position=:lb, nbanks=2, labelsize=10)
Label(fig[0, :], "th-spanning (diagnostic; SYNTHETIC μ(ν) with a 0.05 E_C jump at 1/3; demo donors 1e11 cm⁻² at 80 nm)", fontsize=13)
save(joinpath(ROOT, "runs/th-spanning/th-spanning.png"), fig)
println("wrote runs/th-spanning/th-spanning.png")
