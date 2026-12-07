# Summarise a B-scan stats.csv: solver statistics (modelled distance bound, modelled KKT bound, diagnostics),
# absent jumps and an area table. No connectivity/wrapping (th-spanning). Writes <case>/summary.md. Usage:
#   julia --project=. src/dis-screening/summarize_bscan.jl <case>
using CSV, DataFrames, Printf

case = length(ARGS) >= 1 ? ARGS[1] : "demo-synthetic"
dir = normpath(joinpath(@__DIR__, "..", "..", "runs", "dis-screening", case))
df = CSV.read(joinpath(dir, "stats.csv"), DataFrame; comment="#")
io = IOBuffer()
solves = unique(df[:, [:nu_bar, :B_T, :iterations, :converged, :dist_bound_nu, :kkt_bound_EC,
                       :kkt_update_diag_EC, :el_residual_strict_EC, :el_residual_local_EC]])
println(io, "# Summary of runs/dis-screening/$case/stats.csv (SYNTHETIC energy function; demo only)\n")
@printf(io, "- solves: %d; converged: %d; iterations %d–%d\n", nrow(solves), count(solves.converged),
        minimum(solves.iterations), maximum(solves.iterations))
@printf(io, "- distance bound (ℓ2 over cells, filling; MODELLED: exact contraction argument + first-order floating-point model, valid inside the declared domain): max %.2e\n",
        maximum(solves.dist_bound_nu))
@printf(io, "- KKT bound (sup, E_C; MODELLED upper bound, evaluated directly at the returned filling and multiplier, with scalar-rounding, table-evaluation and FFT allowances): max %.2e\n",
        maximum(solves.kkt_bound_EC))
@printf(io, "- diagnostics that certify nothing: exact-arithmetic update identity max %.2e E_C; fixed-field strict max %.2e E_C, local (δν=1e-12) max %.2e E_C\n\n",
        maximum(solves.kkt_update_diag_EC), maximum(solves.el_residual_strict_EC), maximum(solves.el_residual_local_EC))
println(io, "## Absent jumps (present = false)\n")
for gk in groupby(df[df.present .== false, :], [:nu_f]; sort=true)
    vs = sort(unique(gk.nu_bar))
    @printf(io, "- ν_f = %.4g: no jump in the T=0 table at %d of %d ν̄ values (%.3f … %.3f)\n", gk.nu_f[1],
            length(vs), nrow(solves), minimum(vs), maximum(vs))
end
println(io, "\n## Area fraction at selected ν̄ (chemical criterion, margin 3kT; area of the declared mask, not a connectivity statistic)\n")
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
