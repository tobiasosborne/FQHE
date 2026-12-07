# xv-mobility vs dis-donors-2 on the parameter points of runs/dis-donors/chung-2021-n1.0/scan_grid.csv
# (their geometry: donors at w/2 + 259.395 nm both sides, total n_d; well slab at n_bg, barrier slabs 200 nm
# each side at 2 n_bg — NOTE: 200 nm barriers here, whereas run_routeb.jl cuts the barrier at the donor plane).
# Round 2: all four variants (kernel x background sign); remote donors always Z = +1 (attractive table of
# the same kernel).  Reads runs/xv-mobility/chung-2021-n1.0/<variant>/zcache.
# Output: runs/xv-mobility/compare_disdonors_chung_r2.csv (round-1 file compare_disdonors_chung.csv kept).
include(joinpath(@__DIR__, "xv-mobility.jl"))
using .XvMobility, Printf, TOML; const X = XvMobility
mat = X.load_material(); n_cm2 = 1.0e11; w = 50.0; a = w / 2; zd = a + 259.395
kF = X.kF_of_n(n_cm2); m = X.Model(mat, X.SinWell(w), kF)
function table(v)
    cache = joinpath(X.REPO, "runs", "xv-mobility", "chung-2021-n1.0", v, "zcache")
    rows = [parse.(Float64, split(readchomp(joinpath(cache, f)), ",")) for f in readdir(cache)]
    sort!(rows, by = r -> r[1]); ([r[1] for r in rows], [r[8] for r in rows], [r[9] for r in rows])
end
interp(zt, y, z) = (z = abs(z); z <= zt[1] ? y[1] : z >= zt[end] ? y[end] :
    (i = searchsortedlast(zt, z); s = (z - zt[i]) / (zt[i+1] - zt[i]); (1 - s) * y[i] + s * y[i+1]))
out = joinpath(X.REPO, "runs", "xv-mobility", "compare_disdonors_chung_r2.csv")
lines = filter(l -> !startswith(l, "#"), readlines(joinpath(X.REPO, "runs", "dis-donors", "chung-2021-n1.0", "scan_grid.csv")))
open(out, "w") do io
    println(io, "# xv-mobility (Born = own sc:rates implementation; exact = route (b) partial waves, variant = kernel_sign of the BACKGROUND; remote donors attractive) vs dis-donors-2 scan_grid.csv, same parameter points and geometry (200 nm barrier slabs)")
    println(io, "variant,n_d_cm2,n_bg_cm3,tau_q_dd_ps,tau_t_dd_ps,mu_dd,tau_q_xvBorn_ps,tau_t_xvBorn_ps,mu_xvBorn,tau_q_xvExact_ps,tau_t_xvExact_ps,mu_xvExact,xvBorn_over_dd_mu,xvBorn_over_dd_tq,xvExact_over_dd_mu,xvExact_over_dd_tq")
    for v in ("tf_att", "tf_rep", "rpa_att", "rpa_rep")
        zt, Rq, Rt = table(v)
        ztD, RqD, RtD = table(replace(v, "_rep" => "_att"))
        f(z) = (b = X.born_rates_sheet(m, z, 1.0); [b[1], b[2], b[1] * interp(zt, Rq, z), b[2] * interp(zt, Rt, z)])
        well = 2 .* X.slab_integral(f, m, 0.0, a)            # per unit N (nm^-3)
        barr = 2 .* X.slab_integral(f, m, a, a + 200.0)
        br = X.born_rates_sheet(m, zd, 1.0); rem = [br[1], br[2], br[1] * interp(ztD, RqD, zd), br[2] * interp(ztD, RtD, zd)]
        for l in lines[2:end]
            u = split(l, ","); nd = parse(Float64, u[2]); nbg = parse(Float64, u[3])
            μdd = parse(Float64, u[4]); τtdd = parse(Float64, u[5]); τqdd = parse(Float64, u[6])
            r = nd * 1e-14 .* rem .+ nbg * 1e-21 .* (well .+ 2 .* barr)
            τ = 1 ./ r
            μB = X.mobility_cm2Vs(mat, τ[2]); μE = X.mobility_cm2Vs(mat, τ[4])
            @printf(io, "%s,%.4e,%.4e,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6f,%.6f,%.6f,%.6f\n", v, nd, nbg, τqdd, τtdd, μdd,
                    τ[1], τ[2], μB, τ[3], τ[4], μE, μB / μdd, τ[1] / τqdd, μE / μdd, τ[3] / τqdd)
        end
    end
end
print(read(out, String))
