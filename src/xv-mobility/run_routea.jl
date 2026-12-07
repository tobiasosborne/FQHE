# xv-mobility route (a) runs: real-time Kubo in explicit configurations.
# usage: julia --project=. src/xv-mobility/run_routea.jl <jobset> [<outtag>]
#   jobset = remote     : two remote donor sheets (chung-2021-n1.0 geometry), n_d/side scan, ±U, 3 k0
#            impurity   : boosted in-well/barrier impurity sheets at fixed z, vs route (b)
#            converge   : dt, dx and L convergence of both
# appends rows to runs/xv-mobility/routea_<jobset>.csv and time series to runs/xv-mobility/series/
include(joinpath(@__DIR__, "xv-mobility.jl"))
using .XvMobility, TOML, Printf, Random, FFTW
const X = XvMobility
FFTW.set_num_threads(Threads.nthreads())

jobset = ARGS[1]
outdir = joinpath(X.REPO, "runs", "xv-mobility"); mkpath(joinpath(outdir, "series"))
commit = try readchomp(`git -C $(X.REPO) rev-parse --short HEAD`) catch; "unknown" end
mat = X.load_material()
sheet = TOML.parsefile(joinpath(X.REPO, "data", "samples", "chung-2021-n1.0", "sheet.toml"))
n_cm2 = sheet["inputs"]["electrons"]["n_per_cm2"]["value"]; w = Float64(sheet["inputs"]["structure"]["well_width_nm"]["value"])
zd_stated = w / 2 + sheet["calculated"]["donor_layer_centre_from_well_edge_nm"]["value"]
kF = X.kF_of_n(n_cm2); env = X.SinWell(w)

"fit window: t ≥ tlo and y ≤ ymax (first crossing), at least 4 points"
function window_slope(ts, y, tlo, ymax)
    sel = findall(ts .>= tlo)
    last = findfirst(i -> y[i] > ymax, sel)
    hi = last === nothing ? ts[end] : ts[sel[max(last - 1, min(4, length(sel)))]]
    X.slope(ts, y, tlo, hi), hi
end

csv = joinpath(outdir, "routea_$(jobset).csv")
newfile = !isfile(csv)
io = open(csv, "a")
if newfile
    println(io, "# xv-mobility route (a): exact split-operator real-time Kubo vs exact second order (time-dependent Born) on the same configuration; chung-2021-n1.0 n and w; sin^2 well; TF screening. commit $commit")
    println(io, "# rates in ps^-1. q: from -ln|a(t)|^2, t: from -ln<k.k0>/|k0|^2. born_ens = continuum first Born (sc:rates) at |k0| for the realised densities. window [t_lo, t_hi] ps.")
    println(io, "jobset,label,N,L_nm,dt_ps,seed,z_nm,dens_cm2,lambda,phi0,k0_nm,rate_q_exact,rate_q_2nd,rate_q_born_ens,tq_lo,tq_hi,rate_t_exact,rate_t_2nd,rate_t_born_ens,tt_lo,tt_hi,norm_dev,secs")
end

function runone(label, g, m, c, λ, φ0, dt, ts, tlo_q, tlo_t, z, dens, seed)
    Uq, Ur = X.potential(g, m, c; λ = λ)
    k0 = X.k0_index(g, m.kF, φ0); k0n = hypot(g.kx[k0[1]], g.kx[k0[2]])
    t = @elapsed (tt, a, p, nrm) = X.propagate(g, mat, Ur, k0, ts, dt)
    Ss, Sm = X.second_order(g, mat, Uq, k0, tt)
    yq = -log.(abs2.(a)); yt = -log.(p)
    rq, hq = window_slope(tt, yq, tlo_q, 3.0)
    rq2 = X.slope(tt, Ss, tlo_q, hq)
    rt = X.slope(tt, yt, tlo_t, tt[end]); rt2 = X.slope(tt, Sm, tlo_t, tt[end])
    # continuum Born at |k0| with the realised densities, λ² scaling
    A = g.L^2
    mr = X.Model(mat, m.env, k0n; sheets = [(z_, length(idx) / A) for (z_, idx) in c.groups])
    b = X.born_rates_model(mr)
    @printf(io, "%s,%s,%d,%.1f,%.4f,%d,%.3f,%.4e,%.3f,%.4f,%.6f,%.6e,%.6e,%.6e,%.2f,%.2f,%.6e,%.6e,%.6e,%.2f,%.2f,%.2e,%.1f\n",
            jobset, label, g.N, g.L, dt, seed, z, dens, λ, φ0, k0n, rq, rq2, λ^2 * b.q, tlo_q, hq, rt, rt2, λ^2 * b.t, tlo_t, tt[end],
            maximum(abs.(nrm .- 1)), t)
    flush(io)
    open(joinpath(outdir, "series", "$(jobset)_$(label)_N$(g.N)_L$(Int(g.L))_dt$(dt)_s$(seed)_lam$(λ)_phi$(φ0).csv"), "w") do f
        println(f, "t_ps,mlog_abs2_a,S2_surv,mlog_p,S2_mom,norm")
        for i in eachindex(tt)
            @printf(f, "%.4f,%.8e,%.8e,%.8e,%.8e,%.12f\n", tt[i], yq[i], Ss[i], yt[i], Sm[i], nrm[i])
        end
    end
    @printf("%s λ=%.2f φ=%.2f: q exact %.4e 2nd %.4e (×%.4f) ens %.4e | t exact %.4e 2nd %.4e (×%.4f) ens %.4e  [%.0f s]\n",
            label, λ, φ0, rq, rq2, rq / rq2, λ^2 * b.q, rt, rt2, rt / rt2, λ^2 * b.t, t)
    flush(stdout)
end

if jobset == "remote"
    # args: zd frac ; two symmetric donor sheets at ±z_d, n_d per side = frac * n; ±U, 2 directions
    zd = ARGS[2] == "stated" ? zd_stated : parse(Float64, ARGS[2]); frac = parse(Float64, ARGS[3])
    g = X.Grid(1024, 16000.0); dt = 0.1
    nd = frac * n_cm2
    m = X.Model(mat, env, kF; sheets = [(zd, nd * 1e-14), (-zd, nd * 1e-14)])
    seed = 11
    c = X.make_config(MersenneTwister(seed), g, m)
    τq = 1 / X.born_rates_model(m).q
    tmax = min(60.0, max(30.0, 4τq)); ts = collect(range(tmax / 60, tmax, length = 60))
    tlo = max(2 * zd / X.vF(mat, kF), 2.0)
    for λ in (1.0, -1.0), φ0 in (0.3, 1.2)
        runone(@sprintf("remote_zd%.0f_f%.2f", zd, frac), g, m, c, λ, φ0, dt, ts, tlo, tlo, zd, nd, seed)
    end
elseif jobset == "impurity"
    # args: z ni_cm2 N L dt ; boosted single-depth impurity sheet; compare with route (b) σ(z)
    z = parse(Float64, ARGS[2]); ni = parse(Float64, ARGS[3])
    N = parse(Int, ARGS[4]); L = parse(Float64, ARGS[5]); dt = parse(Float64, ARGS[6])
    g = X.Grid(N, L)
    m = X.Model(mat, env, kF; sheets = [(z, ni * 1e-14)])
    seed = 21
    c = X.make_config(MersenneTwister(seed), g, m)
    tmax = length(ARGS) > 6 ? parse(Float64, ARGS[7]) : 20.0
    ts = collect(0.5:0.5:tmax)
    runone(@sprintf("imp_z%.1f", z), g, m, c, 1.0, 0.3, dt, ts, 3.0, 3.0, z, ni, seed)
elseif jobset == "converge"
    # args: N L dt ; remote base case (n_d = n/2 per side at the stated z_d)
    N = parse(Int, ARGS[2]); L = parse(Float64, ARGS[3]); dt = parse(Float64, ARGS[4])
    m = X.Model(mat, env, kF; sheets = [(zd_stated, 0.5e-3), (-zd_stated, 0.5e-3)])
    g = X.Grid(N, L); c = X.make_config(MersenneTwister(11), g, m)
    ts = collect(range(0.5, 30.0, length = 60))
    runone("conv_remote", g, m, c, 1.0, 0.3, dt, ts, 4.0, 4.0, zd_stated, 0.5e11, 11)
end
close(io)
println("done")
