# Summarise a B-scan stats.csv: solver statistics, every wrapping row (direction, criterion,
# parameter), and an area table. Writes <case>/summary.md. Usage:
#   julia --project=. src/dis-screening/summarize_bscan.jl <case>
using CSV, DataFrames, Printf

case = length(ARGS) >= 1 ? ARGS[1] : "demo-synthetic"
dir = normpath(joinpath(@__DIR__, "..", "..", "runs", "dis-screening", case))
df = CSV.read(joinpath(dir, "stats.csv"), DataFrame; comment="#")
io = IOBuffer()
solves = unique(df[:, [:nu_bar, :B_T, :iterations, :converged, :dist_bound_nu, :kkt_residual_EC,
                       :el_residual_strict_EC, :el_residual_local_EC]])
println(io, "# Summary of runs/dis-screening/$case/stats.csv (SYNTHETIC energy function; demo only)\n")
@printf(io, "- solves: %d; converged: %d; iterations %d–%d\n", nrow(solves), count(solves.converged),
        minimum(solves.iterations), maximum(solves.iterations))
@printf(io, "- certified distance bound (ℓ2 over cells, filling): max %.2e; coupled KKT residual: max %.2e E_C\n",
        maximum(solves.dist_bound_nu), maximum(solves.kkt_residual_EC))
@printf(io, "- fixed-field diagnostics: strict max %.2e E_C, local (δν=1e-12) max %.2e E_C\n\n",
        maximum(solves.el_residual_strict_EC), maximum(solves.el_residual_local_EC))
println(io, "## Wrapping rows (4-neighbour periodic adjacency; diagnostic only, see th-spanning)\n")
println(io, "| criterion | param | ν_f | ν̄ with x-wrapping | ν̄ with y-wrapping |")
println(io, "|---|---|---|---|---|")
for gk in groupby(df, [:criterion, :param, :nu_f]; sort=true)
    wx = gk.nu_bar[gk.wraps_x .== true]; wy = gk.nu_bar[gk.wraps_y .== true]
    (isempty(wx) && isempty(wy)) && continue
    f(v) = isempty(v) ? "none" : join((@sprintf("%.3f", x) for x in v), ", ")
    @printf(io, "| %s | %g | %.4g | %s | %s |\n", gk.criterion[1], gk.param[1], gk.nu_f[1], f(wx), f(wy))
end
println(io, "\nCombinations (criterion, param, ν_f) not listed have no wrapping row.\n")
println(io, "## Absent jumps (present = false)\n")
for gk in groupby(df[df.present .== false, :], [:nu_f]; sort=true)
    vs = sort(unique(gk.nu_bar))
    @printf(io, "- ν_f = %.4g: no jump in the T=0 table at %d of %d ν̄ values (%.3f … %.3f)\n", gk.nu_f[1],
            length(vs), nrow(solves), minimum(vs), maximum(vs))
end
println(io, "\n## Area fraction at selected ν̄ (chemical criterion, margin 3kT)\n")
sel = [0.3, 0.325, 0.4, 0.6, 0.675, 1.0, 1.9, 2.0, 2.1]
fs = sort(unique(df.nu_f))
println(io, "| ν̄ | B (T) | " * join((@sprintf("%.4g", f) for f in fs), " | ") * " |")
println(io, "|---|---|" * repeat("---|", length(fs)))
for v in sel
    rows = df[(abs.(df.nu_bar .- v) .< 1e-9) .& (df.criterion .== "chemical") .& (df.param .== 3.0), :]
    nrow(rows) == 0 && continue
    cells = [begin
                 rr = rows[abs.(rows.nu_f .- f) .< 1e-6, :]
                 nrow(rr) == 0 ? "–" : (rr.present[1] ? @sprintf("%.3f", rr.area[1]) : "absent")
             end for f in fs]
    @printf(io, "| %.3f | %.2f | %s |\n", v, rows.B_T[1], join(cells, " | "))
end
s = String(take!(io))
write(joinpath(dir, "summary.md"), s)
print(s)
