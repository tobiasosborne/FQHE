# xv-mobility route (a), round 2: controlled runs for the well-centre discrepancy.
# usage: julia --project=. src/xv-mobility/run_routea2.jl <tag> z ni_cm2 N L_nm dt_ps tmax_ps seed phi1[,phi2,...]
# One configuration (seed) per call, several k0 directions.  For every run it records the exact slopes
# of -ln|a|² and -ln p, the same-configuration second order (time-dependent Born), and the
# same-configuration single-site exact-T prediction (route (b) |f_exact/f_Born|²(θ) on the realised S(q)),
# in four fit windows.  Appends to runs/xv-mobility/routea2_<tag>.csv; time series to
# runs/xv-mobility/series2/<tag>_z.._n.._N.._L.._dt.._T.._s.._phi...csv (density and duration in the key).
include(joinpath(@__DIR__, "xv-mobility.jl"))
using .XvMobility, Printf, Random, FFTW
const X = XvMobility
FFTW.set_num_threads(Threads.nthreads())
tag = ARGS[1]; z = parse(Float64, ARGS[2]); ni = parse(Float64, ARGS[3]); N = parse(Int, ARGS[4])
L = parse(Float64, ARGS[5]); dt = parse(Float64, ARGS[6]); tmax = parse(Float64, ARGS[7]); seed = parse(Int, ARGS[8])
phis = parse.(Float64, split(ARGS[9], ","))
Zval = length(ARGS) > 9 ? parse(Float64, ARGS[10]) : 1.0
outdir = joinpath(X.REPO, "runs", "xv-mobility"); mkpath(joinpath(outdir, "series2"))
commit = try readchomp(`git -C $(X.REPO) rev-parse --short HEAD`) catch; "unknown" end
mat = X.load_material(); n_cm2 = 1.0e11; w = 50.0          # chung-2021-n1.0 n and w (as round 1)
kF = X.kF_of_n(n_cm2); env = X.SinWell(w)
g = X.Grid(N, L)
m = X.Model(mat, env, kF; sheets = [(z, ni * 1e-14)], Z = Zval)
c = X.make_config(MersenneTwister(seed), g, m)
Uq, Ur = X.potential(g, m, c)
# single-site exact/Born angular ratio (continuum potential, route (b))
r1 = X.scatterer_full(X.Model(mat, env, kF; Z = Zval), z)
Rθ = X.amp_ratio(r1.δ, r1.δB); θg = range(-π, π, length = 4001); Rg = Rθ.(θg)
Rint(θ) = (x = (θ + π) / (2π) * 4000; i = clamp(floor(Int, x), 0, 3999); s = x - i; (1 - s) * Rg[i+1] + s * Rg[i+2])
ts = collect(0.25:0.25:tmax)
wins = [(3.0, 5.0), (5.0, 10.0), (10.0, 15.0), (3.0, 15.0)]
tmax > 15 && append!(wins, [(3.0, tmax), (15.0, tmax)])
csv = joinpath(outdir, "routea2_$(tag).csv")
newfile = !isfile(csv)
io = open(csv, "a")
if newfile
    println(io, "# xv-mobility route (a) round 2: one row per (configuration, k0 direction, window). n = 1e11 cm^-2, w = 50 nm, sin^2 well, all-q TF. Rates in ps^-1; '_x' exact split-operator, '_2' same-config second order, '_T' same-config single-site exact-T prediction. q from -ln|a|^2, t from -ln p.  route (b) continuum ratios at this z: tot $(r1.sig_tot / r1.sig_tot_B), tr $(r1.sig_tr / r1.sig_tr_B). commit $commit")
    println(io, "tag,z_nm,ni_cm2,Z,N,L_nm,dx_nm,dt_ps,tmax_ps,seed,n_imp,phi0,t1,t2,q_x,q_2,q_T,t_x,t_2,t_T,max_norm_dev,secs")
end
for φ0 in phis
    k0 = X.k0_index(g, kF, φ0)
    secs = @elapsed (tt, a, p, nrm) = X.propagate(g, mat, Ur, k0, ts, dt)
    S2s, S2m = X.second_order(g, mat, Uq, k0, tt)
    STs, STm = X.second_order(g, mat, Uq, k0, tt; ratio = Rint)
    yq = -log.(abs2.(a)); yt = -log.(p)
    for (t1, t2) in wins
        t2 <= tt[end] + 1e-9 || continue
        sl(y) = X.slope(tt, y, t1, t2)
        @printf(io, "%s,%.3f,%.4e,%+.0f,%d,%.1f,%.4f,%.6f,%.2f,%d,%d,%.4f,%.1f,%.1f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.2e,%.1f\n",
                tag, z, ni, Zval, N, L, g.dx, dt, tmax, seed, X.nscatterers(c), φ0, t1, t2,
                sl(yq), sl(S2s), sl(STs), sl(yt), sl(S2m), sl(STm), maximum(abs.(nrm .- 1)), secs)
    end
    flush(io)
    key = @sprintf("%s_z%.1f_n%.2e_N%d_L%d_dt%g_T%g_s%d_phi%.3f_Z%+.0f", tag, z, ni, N, round(Int, L), dt, tmax, seed, φ0, Zval)
    open(joinpath(outdir, "series2", key * ".csv"), "w") do f
        println(f, "t_ps,mlog_abs2_a,S2_surv,ST_surv,mlog_p,S2_mom,ST_mom,p,norm")
        for i in eachindex(tt)
            @printf(f, "%.4f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.10e,%.12f\n", tt[i], yq[i], S2s[i], STs[i], yt[i], S2m[i], STm[i], p[i], nrm[i])
        end
    end
    i3 = findfirst(>=(3.0), tt); iE = length(tt)
    @printf("%s seed %d φ=%.2f n_imp=%d: t slope[3,%g] x/2 %.4f T/2 %.4f | q x/2 %.4f T/2 %.4f  (%.0f s)\n", tag, seed, φ0, X.nscatterers(c), tt[end],
            X.slope(tt, yt, 3.0, tt[end]) / X.slope(tt, S2m, 3.0, tt[end]), X.slope(tt, STm, 3.0, tt[end]) / X.slope(tt, S2m, 3.0, tt[end]),
            X.slope(tt, yq, 3.0, tt[end]) / X.slope(tt, S2s, 3.0, tt[end]), X.slope(tt, STs, 3.0, tt[end]) / X.slope(tt, S2s, 3.0, tt[end]), secs)
    flush(stdout)
end
close(io)
