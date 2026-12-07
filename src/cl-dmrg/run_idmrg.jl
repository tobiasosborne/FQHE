# run_idmrg.jl — production driver for node cl-dmrg (checkpointed, resumable)
#
# julia --project=. src/cl-dmrg/run_idmrg.jl p=1 q=3 L=12 n=0 w=0 root=100 chis=100,200,400 \
#        its=12 mu=0.05 tol=1e-8 label=nu13_L12 walltime=3300
# Appends one row per χ stage to runs/cl-dmrg/energies.csv; writes the entanglement spectrum and
# density correlations of the last stage to runs/cl-dmrg/es_<label>.csv, corr_<label>.csv.
# Checkpoint: scratch/cl-dmrg/ckpt/<label>.jls (state + finished stages); rerun the same command
# to resume.

include(joinpath(@__DIR__, "cl-dmrg.jl"))
using .ClDMRG, ITensors, LinearAlgebra, Printf, Serialization, Dates
const CD = ClDMRG
ITensors.disable_warn_order()

args = Dict(split(a, "=")[1] => split(a, "=")[2] for a in ARGS)
p = parse(Int, args["p"]); q = parse(Int, args["q"])
L = parse(Float64, args["L"]); n = parse(Int, get(args, "n", "0"))
w = parse(Float64, get(args, "w", "0"))
root = [parse(Int, c) for c in args["root"]]
Lc = length(root)
chis = parse.(Int, split(args["chis"], ","))
μ = parse(Float64, get(args, "mu", "0.05"))
tol = parse(Float64, get(args, "tol", "1e-8"))
label = args["label"]
walltime = parse(Float64, get(args, "walltime", "3300"))
noise0 = parse(Float64, get(args, "noise", "1e-7"))
ν = p / q
t0 = time()
root_dir = normpath(joinpath(@__DIR__, "..", ".."))
commit = try readchomp(`git -C $root_dir rev-parse --short HEAD`) catch; "unknown" end
ckdir = joinpath(root_dir, "scratch", "cl-dmrg", "ckpt"); mkpath(ckdir)
ckfile = joinpath(ckdir, label * ".jls")
outdir = joinpath(root_dir, "runs", "cl-dmrg"); mkpath(outdir)
csv = joinpath(outdir, "energies.csv")

I = CD.CylInteraction(L; n=n, thickness=w, μ=μ)
SV, i2, eself = CD.energy_constants(I)
cdiag = CD.diag_const(I, ν)

if isfile(ckfile)
    ck = deserialize(ckfile)
    st = ck[:st]; done = ck[:done]; fsm = st.fsm
    println("resumed from $ckfile, stages done: $done, iterations so far: $(length(st.E))")
else
    spec = CD.hamspec(I, ν; tol=tol)
    fsm = CD.build_fsm(spec; mode=:fit, tol=tol, qscale=q, Λmax=120)
    st = CD.IDMRG(fsm, Lc, p, q, root)
    done = Int[]
    fitinfo = join(["g$(g):Λ=$(length(f.B)),err=$(@sprintf("%.1e", f.maxerr))" for (g, f) in enumerate(fsm.fits[:C])], " ")
    println("MPO w=$(fsm.w); gap fits: $fitinfo; exch Λ=$(length(fsm.fits[:Dn].B)) err=$(fsm.fits[:Dn].maxerr); direct W_mu: length $(length(spec.Ddn)) Λ=$(length(fsm.fits[:Ddn].B)) err=$(fsm.fits[:Ddn].maxerr) rho=$(fsm.fits[:Ddn].rho)")
end
flush(stdout)

function save()
    serialize(ckfile * ".tmp", Dict(:st => st, :done => done))
    mv(ckfile * ".tmp", ckfile; force=true)
end

if !isfile(csv)
    open(csv, "w") do io
        println(io, "# cl-dmrg iDMRG energies. Units: E_C = e^2/(4 pi eps eps0 l_B); lengths l_B. " *
                    "e_orb = <H_MPO>/orbital (Aitken-extrapolated over iterations; e_spread = |e_orb - last single-iteration estimate|); E_per_N = (e_orb + c_diag)/nu + eps_self (Coulomb, self-image convention, direct line screened with mu, nodes/cl-dmrg.md); " *
                    "E_per_flux = nu*E_per_N. " *
                    "truncerr = max discarded weight in the last iteration's sweep. thickness = square-well width w.")
        println(io, "label,nu,L,LL,thickness,mu,tol,mpo_w,maxdim,chi,truncerr,iters,e_orb,e_spread,E_per_N,E_per_flux,S_center,wall_s,commit")
    end
end

# Energy estimator: single-iteration e_n = (E_n − E_{n−1})/(2Lc). With the screened direct line
# the approach to the fixed point is geometric, ratio ≈ e^{−2Lc μ κ}; Aitken's Δ² on the last three
# e_n gives e_inf; |e_inf − e_n| is reported as the convergence error.
function aitken(e)
    length(e) < 3 && return e[end]
    d1 = e[end] - e[end-1]; d2 = e[end-1] - e[end-2]
    abs(d1 - d2) < 1e-300 && return e[end]
    r = d1 / d2
    (0 < r < 0.98) || return e[end]
    return e[end] + d1 * r / (1 - r)
end
minits = parse(Int, get(args, "minits", "8"))
maxits = parse(Int, get(args, "maxits", "60"))
etol = parse(Float64, get(args, "etol", "2e-8"))
for (k, χ) in enumerate(chis)
    k in done && continue
    es_stage = Float64[]
    nnoise = 6
    for it in 1:maxits
        noise = it <= nnoise ? noise0 : 0.0
        ti = @elapsed e = CD.iterate!(st; maxdim=χ, cutoff=1e-12, noise=noise, krylovdim=5, maxiter=2,
                                       keepA=(k == length(chis) ? 6 : 0))
        it > nnoise && push!(es_stage, e)
        ea = length(es_stage) >= 3 ? aitken(es_stage) : NaN
        @printf("stage %d chi<=%d it %d: chi=%d e=% .10f aitken=% .10f trunc=%.2e S=%.5f t=%.1fs\n", k, χ, it,
                st.chi[end], e, ea, st.truncerr[end], CD.entropy(st), ti)
        flush(stdout)
        if time() - t0 > walltime
            save(); println("walltime reached; checkpoint saved"); exit(0)
        end
        if length(es_stage) >= minits && abs(ea - es_stage[end]) < etol && abs(es_stage[end] - es_stage[end-1]) < 10etol
            break
        end
    end
    e_n = es_stage[end]
    e_orb = aitken(es_stage)
    spread = abs(e_orb - e_n)
    EN = I.kind == :coulomb ? (e_orb + cdiag) / ν + eself : e_orb / ν
    open(csv, "a") do io
        @printf(io, "%s,%d/%d,%.4f,%d,%.4f,%.4f,%.1e,%d,%d,%d,%.3e,%d,%.12f,%.2e,%.10f,%.10f,%.6f,%.0f,%s\n",
                label, p, q, L, n, w, μ, tol, fsm.w, χ, st.chi[end], maximum(st.truncerr[end-2:end]),
                length(st.E), e_orb, spread, EN, ν * EN, CD.entropy(st), time() - t0, commit)
    end
    push!(done, k)
    save()
    println("stage $k done: E/N = $EN (conv. err $(spread/ν))"); flush(stdout)
end

# analysis of the final state
es, offd = CD.es_with_momentum(st)
open(joinpath(outdir, "es_$(label).csv"), "w") do io
    println(io, "# entanglement spectrum at the centre bond, $label, chi=$(st.chi[end]); Q = shifted charge (q n - p summed, sign convention of idmrg.jl); " *
                "K = momentum of left Schmidt state relative to the lowest state of its charge sector (orbital units); xi = -2 ln lambda. offdiag(X)=$(offd). commit $commit")
    println(io, "Q,K,xi")
    for x in sort(es, by=x -> (x[1], x[3]))
        @printf(io, "%d,%.4f,%.6f\n", x...)
    end
end
if !isempty(st.lastA)
    rs, Cs, one = CD.density_correlations(st)
    open(joinpath(outdir, "corr_$(label).csv"), "w") do io
        println(io, "# connected <dn_0 dn_-r> on the left half (orbital distance r; x = r*2pi/L in l_B), $label, chi=$(st.chi[end]), commit $commit")
        println(io, "r,x,C")
        for (r, c) in zip(rs, Cs)
            @printf(io, "%d,%.5f,%.6e\n", r, r * 2π / L, c)
        end
    end
end
println("finished $label in $(round(time()-t0)) s")
