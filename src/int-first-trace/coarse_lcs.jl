# int-first-trace: size of hypothesis LC-S at single fields. The full cl-gaps `central` table (negative
# compressibility) vs `steps` on the SAME H4-admissible coarse grid: the 4 µm tile's bare potential
# block-averaged to Nc×Nc cells. Light (seconds). Usage: julia --project=. src/int-first-trace/coarse_lcs.jl [Nc]
include(joinpath(@__DIR__, "int-first-trace.jl"))
using .IntFirstTrace, Printf
const IFT = IntFirstTrace; const DS = IFT.DS
Nc = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 8
U = DS.read_npy(joinpath(IFT.ROOT, "runs/int-first-trace/potential/U_bg1.00_meV.npy"))
b = size(U, 1) ÷ Nc
Uc = [sum(U[(i-1)*b+1:i*b, (j-1)*b+1:j*b]) / b^2 for i in 1:Nc, j in 1:Nc]
mat = DS.load_materials(joinpath(IFT.ROOT, "data/materials/gaas.toml"))
println("# Nc=$Nc cell=$(4000/Nc) nm; potential block-averaged (rms $(round(sqrt(sum(abs2,Uc)/Nc^2),digits=3)) meV vs $(round(sqrt(sum(abs2,U)/length(U)),digits=3)) fine)")
println("B_T,variant,nu_bar,H4_ok,pinned_by_filling,nu_std")
for B in (2.50, 3.14, 4.18, 6.28, 6.98, 7.34), v in ("steps", "central")
    try
        r, g, s, ef, info, ν̄ = IFT.screen(Uc, 4000.0, B, 1.01e11, mat, 49.0; variant=v, tol=1e-9)
        st = IFT.solve_stats(r, ef, 1e-8)
        pins = join([@sprintf("%s=%.3f", k[5:end], x) for (k, x) in sort(collect(st)) if startswith(k, "pin_") && x > 0], ";")
        @printf("%.2f,%s,%.4f,true,%s,%.4f\n", B, v, ν̄, isempty(pins) ? "none" : pins, sqrt(sum(abs2, r.ν .- ν̄) / length(r.ν)))
    catch e
        @printf("%.2f,%s,,false,%s,\n", B, v, replace(sprint(showerror, e)[1:min(end, 90)], "," => ";"))
    end
end
