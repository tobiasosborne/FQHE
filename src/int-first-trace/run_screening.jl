# int-first-trace screening scan.
# Usage: julia --project=. -t <threads> src/int-first-trace/run_screening.jl <case> <bg_factor> <variant> <Bmin> <Bmax> <dB> [tol]
#   case      : name under runs/int-first-trace/screening/<case>/ (stats) and scratch/int-first-trace/maps/<case>/ (maps)
#   bg_factor : 0.50 | 1.00 | 1.25 | 2.00 (selects runs/int-first-trace/potential/U_bg<f>_meV.npy)
#   variant   : cl-gaps table variant (steps | steps_plus | steps_minus)
# Each thread takes a contiguous chunk of fields and warm-starts from its previous solution.
include(joinpath(@__DIR__, "int-first-trace.jl"))
using .IntFirstTrace
const IFT = IntFirstTrace
const DS = IFT.DS
using Printf, TOML, JSON3, FFTW, Base.Threads
FFTW.set_num_threads(1)

case, fac, variant = ARGS[1], ARGS[2], ARGS[3]
Bmin, Bmax, dB = parse.(Float64, ARGS[4:6])
tol = length(ARGS) >= 7 ? parse(Float64, ARGS[7]) : 1e-6
root = IFT.ROOT
potdir = joinpath(root, "runs/int-first-trace/potential")
U = DS.read_npy(joinpath(potdir, "U_bg$(fac)_meV.npy"))
pside = JSON3.read(read(joinpath(potdir, "sidecar.json"), String))
box_nm = Float64(pside.box_nm)
sheet = TOML.parsefile(joinpath(root, "data/samples/csathy-711/sheet.toml"))
n_cm2 = Float64(sheet["inputs"]["electrons"]["n_per_cm2"]["value"])
w_nm = Float64(sheet["inputs"]["structure"]["well_width_nm"]["value"])
mat = DS.load_materials(joinpath(root, "data/materials/gaas.toml"))
prov = DS.provenance()

Bs = collect(range(Bmin, Bmax; step=dB))
Bs[end] > 8.0 && (Bs = Bs[Bs .<= 8.0 + 1e-9])
mapdir = joinpath(root, "scratch/int-first-trace/maps", case); mkpath(mapdir)
outdir = joinpath(root, "runs/int-first-trace/screening", case); mkpath(outdir)
nt = nthreads()
chunks = [Bs[i:nt:end] for i in 1:nt]          # interleaved would defeat warm starts; use contiguous:
nper = cld(length(Bs), nt)
chunks = [Bs[(k-1)*nper+1:min(k*nper, length(Bs))] for k in 1:nt if (k-1)*nper < length(Bs)]
rows = Vector{String}(undef, length(Bs))
idx = Dict(B => i for (i, B) in enumerate(Bs))
lk = ReentrantLock()
t0 = time()
@threads for c in chunks
    ν0 = nothing; prevν̄ = 0.0
    for B in c
        start = ν0 === nothing ? nothing : ν0 .+ (DS.filling(n_cm2, B) - prevν̄)
        r, g, s, ef, info, ν̄ = IFT.screen(U, box_nm, B, n_cm2, mat, w_nm; variant=variant, tol=tol, ν0=start)
        ν0 = r.ν; prevν̄ = ν̄
        st = IFT.solve_stats(r, ef, 2e-6)
        pins = join([@sprintf("%s=%.6f", k, v) for (k, v) in sort(collect(st))], ";")
        νstd = sqrt(sum(abs2, r.ν .- ν̄) / length(r.ν))
        IFT.write_npy(joinpath(mapdir, @sprintf("nu_B%.4f.npy", B)), Float32.(r.ν))
        # exact pinning flags need full precision: store the distance to the nearest jump filling at 2e-6
        jl = [J.ν for J in DS.jumps(ef; mingap=1e-9)]
        pinned = [any(abs(x - j) <= 2e-6 for j in jl) for x in r.ν]
        IFT.write_npy(joinpath(mapdir, @sprintf("pin_B%.4f.npy", B)), Float32.(pinned))
        jtxt = join([@sprintf("%.6f:%.6f", J.ν, J.jump) for J in DS.jumps(ef; mingap=1e-9)], ";")
        line = @sprintf("%.4f,%.8f,%.6f,%.6f,%.6e,%.6e,%d,%s,%.6f,%.6f,%.6f,%s,%s", B, ν̄, s.ℓ_nm, s.EC_meV,
                        r.dist_bound, r.residual, r.iterations, r.converged, νstd, minimum(r.ν), maximum(r.ν), pins, jtxt)
        lock(lk) do
            rows[idx[B]] = line
            @printf("B=%.4f ν̄=%.4f it=%d dist=%.2e conv=%s t=%.0fs [thread %d]\n", B, ν̄, r.iterations, r.dist_bound, r.converged, time() - t0, threadid())
            flush(stdout)
        end
    end
end
open(joinpath(outdir, "stats.csv"), "w") do io
    println(io, "# int-first-trace screening scan, case=$case, bg_factor=$fac, variant=$variant, T=0 (cusps solved directly), tol=$tol (certified l2 bound, filling units)")
    println(io, "# pins: fraction of cells with |nu - nu_k| <= 2e-6 for each jump filling nu_k of the table at B; box_lo/box_hi: cells at the table box ends")
    println(io, "# jumps: nu_k:Delta_mu (E_C at B) of the (interpolated) table")
    println(io, "B_T,nu_bar,lB_nm,EC_meV,dist_bound,kkt_residual_EC,iterations,converged,nu_std,nu_min,nu_max,pins,jumps")
    foreach(l -> println(io, l), rows)
end
open(joinpath(outdir, "sidecar.toml"), "w") do io
    TOML.print(io, merge(Dict{String,Any}(
        "node" => "int-first-trace", "case" => case, "bg_factor" => fac, "variant" => variant,
        "B_T" => Bs, "tol_nu" => tol, "T_K_model" => 0.0,
        "T_note" => "T = 0 tables solved with cusps; sample T = 7.6 mK, kT/E_C <= 1e-4 << every jump (hypothesis LC-T)",
        "potential" => "runs/int-first-trace/potential/U_bg$(fac)_meV.npy", "potential_seed" => pside.seed,
        "energy_function" => "runs/cl-gaps/T-A/mu_B<B>T_$(variant).csv, linear in B between tabulated fields (LC0)",
        "ee_form_factor" => "infinite square well, w = $(w_nm) nm (sheet inputs.structure.well_width_nm; H_envelope)",
        "n_cm2" => n_cm2, "box_nm" => box_nm, "grid" => size(U, 1),
        "maps" => "scratch/int-first-trace/maps/$case/nu_B<B>.npy (Float32, x along axis 0) and pin_B<B>.npy (1 = |nu-nu_k|<=2e-6)",
        "code" => "src/int-first-trace/run_screening.jl + int-first-trace.jl; dis-screening via include",
        "commit" => prov["git_head_at_start"]), prov); sorted=true)
end
println("done in $(round(time() - t0)) s")
