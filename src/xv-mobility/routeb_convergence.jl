# Route (b) convergence at the strongest scatterer (well centre), all four variants:
# angular-momentum cut-off (tol_rel of the adaptive m stop), radial table (npts), range R.
# Output: runs/xv-mobility/routeb_convergence.csv
include(joinpath(@__DIR__, "xv-mobility.jl"))
using .XvMobility, Printf; const X = XvMobility
mat = X.load_material(); kF = X.kF_of_n(1.0e11); env = X.SinWell(50.0)
out = joinpath(X.REPO, "runs", "xv-mobility", "routeb_convergence.csv")
commit = try readchomp(`git -C $(X.REPO) rev-parse --short HEAD`) catch; "unknown" end
open(out, "w") do io
    println(io, "# route (b) convergence at z = 0 (chung-2021-n1.0 n, w = 50 nm); base = (tol_rel 1e-6, npts 1500, R 2000 nm). sigma in nm; ratio_*_q = exact / first-Born q-integral (sc:rates); ratio_*_pw = exact / Born phase shifts (same table). commit $commit")
    println(io, "variant,tol_rel,npts,R_nm,M,sig_tot,sig_tr,ratio_tot_pw,ratio_tr_pw,ratio_tot_q,ratio_tr_q,delta0,friedel")
    for (v, kern, Z) in (("tf_att", :tf, 1), ("tf_rep", :tf, -1), ("rpa_att", :rpa, 1), ("rpa_rep", :rpa, -1))
        m = X.Model(mat, env, kF; Z = Z, kernel = kern)
        bq, bt = X.born_rates_sheet(m, 0.0, 1.0); vF = X.vF(mat, kF)
        for (tol, np, R) in ((1e-6, 1500, 2000.0), (1e-8, 1500, 2000.0), (1e-6, 3000, 2000.0), (1e-6, 1500, 4000.0), (1e-6, 3000, 4000.0))
            r = X.scatterer_full(m, 0.0; tol_rel = tol, npts = np, rmax = R)
            @printf(io, "%s,%.0e,%d,%.0f,%d,%.7f,%.7f,%.6f,%.6f,%.6f,%.6f,%.7f,%.6f\n", v, tol, np, R, length(r.δ) - 1, r.sig_tot, r.sig_tr,
                    r.sig_tot / r.sig_tot_B, r.sig_tr / r.sig_tr_B, r.sig_tot / (bq / vF), r.sig_tr / (bt / vF), r.delta0, r.friedel)
            flush(io)
        end
    end
end
print(read(out, String))
