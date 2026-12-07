# Friedel-sum check of the linear-response potential (round 2): ΔN for the four variants at several depths,
# and the Friedel-constrained rescaling λ* (ΔN = Z) as a sensitivity of σ_tr exact/Born.
# Output: runs/xv-mobility/friedel_check.csv
include(joinpath(@__DIR__, "xv-mobility.jl"))
using .XvMobility, Printf; const X = XvMobility
mat = X.load_material(); kF = X.kF_of_n(1.0e11); env = X.SinWell(50.0)
out = joinpath(X.REPO, "runs", "xv-mobility", "friedel_check.csv")
commit = try readchomp(`git -C $(X.REPO) rev-parse --short HEAD`) catch; "unknown" end
open(out, "w") do io
    println(io, "# Friedel sum DeltaN = (2/pi) sum_m delta_m (spin 2) for the linearly screened ion (n = 1e11, w = 50 nm); linear response gives Z. lambda* rescales U so that DeltaN = Z (sensitivity only). ratio_tr = sigma_tr exact / Born (Born at lambda* is lambda*^2 times Born). commit $commit")
    println(io, "variant,z_nm,Z,friedel,friedel_minus_Z,U1nm_meV,ratio_tr,ratio_tot,lambda_star,ratio_tr_at_lambda_star_vs_unscaled_Born,ratio_tot_at_lambda_star_vs_unscaled_Born")
    for (v, kern, Z) in (("tf_att", :tf, 1), ("tf_rep", :tf, -1), ("rpa_att", :rpa, 1), ("rpa_rep", :rpa, -1)), z in (0.0, 12.25, 24.5)
        m = X.Model(mat, env, kF; Z = Z, kernel = kern)
        r = X.scatterer_full(m, z)
        λs, rs = X.friedel_scaled(m, z)
        @printf(io, "%s,%.2f,%+d,%.5f,%+.5f,%.3f,%.5f,%.5f,%.5f,%.5f,%.5f\n", v, z, Z, r.friedel, r.friedel - Z, r.U1nm, r.sig_tr / r.sig_tr_B, r.sig_tot / r.sig_tot_B,
                λs, rs.sig_tr / r.sig_tr_B, rs.sig_tot / r.sig_tot_B)
        flush(io)
    end
end
print(read(out, String))
