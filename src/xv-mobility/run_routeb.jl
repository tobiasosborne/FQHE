# xv-mobility route (b) run: exact vs Born single-scatterer cross sections σ(z) for the target
# samples' (n, w), then lifetimes for the modelled donor/background scan.
# usage: julia --project=. src/xv-mobility/run_routeb.jl <sample> [ztable-only]
# writes runs/xv-mobility/<sample>/{sigma_z.csv, scan.csv, sidecar.toml}
include(joinpath(@__DIR__, "xv-mobility.jl"))
using .XvMobility, TOML, Printf
const X = XvMobility

sample = ARGS[1]
sheet = TOML.parsefile(joinpath(X.REPO, "data", "samples", sample, "sheet.toml"))
# schema v1 (data/samples/SCHEMA.md): inputs.* are stated values; modelled.* are named hypotheses
n_cm2 = sheet["inputs"]["electrons"]["n_per_cm2"]["value"]
w = Float64(sheet["inputs"]["structure"]["well_width_nm"]["value"])
mod = get(sheet, "modelled", Dict())
calc = get(sheet, "calculated", Dict())
if haskey(calc, "donor_layer_centre_from_well_edge_nm")
    ds_list = [calc["donor_layer_centre_from_well_edge_nm"]["value"]]
    zd_src = "calculated.donor_layer_centre_from_well_edge_nm (from stated nominal layers)"
else
    ds_list = Float64.(mod["H_spacer"]["scan"])
    zd_src = "MODELLED modelled.H_spacer scan (central $(mod["H_spacer"]["central"]))"
end
ds_central = haskey(calc, "donor_layer_centre_from_well_edge_nm") ? ds_list[1] : Float64(mod["H_spacer"]["central"])
zd0 = w / 2 + ds_central
zd_sheet = w / 2 .+ ds_list
Nd_tot_scan = Float64.(mod["H_donor_sheet"]["scan"])         # total, both sides
NbgW = Float64.(mod["H_background_GaAs"]["scan"]); NbgB = Float64.(mod["H_background_AlGaAs"]["scan"])
mat = X.load_material()
kF = X.kF_of_n(n_cm2)
env = X.SinWell(w)
m = X.Model(mat, env, kF)
vF = X.vF(mat, kF)
outdir = joinpath(X.REPO, "runs", "xv-mobility", sample); mkpath(outdir)
commit = try readchomp(`git -C $(X.REPO) rev-parse --short HEAD`) catch; "unknown" end

# z table (z ≥ 0 suffices: ρ_z symmetric)
a = w / 2
zs = sort(unique(round.(vcat(range(0, a, length = 11), a .+ [1.0, 3, 6, 10, 20, 35, 60, 100, 150, 200],
                             [100.0, 150, 200, 300, 400], zd_sheet), digits = 3)))
# per-z cache (one small CSV per z) so the table can be built in sub-10-minute light chunks
cachedir = joinpath(outdir, "zcache"); mkpath(cachedir)
cfile(z) = joinpath(cachedir, @sprintf("z%09.3f.csv", z))
mode = length(ARGS) > 1 ? ARGS[2] : "all"
if mode == "ztable" || mode == "all"
    sel = length(ARGS) > 2 ? intersect(eval(Meta.parse(ARGS[3])), eachindex(zs)) : eachindex(zs)
    todo = [z for z in zs[sel] if !isfile(cfile(z))]
    Threads.@threads for z in todo
        t = @elapsed begin
            se, ser, δ = X.scatterer_xs(m, z)
            sb, sbr, _ = X.scatterer_xs(m, z; born = true)
            bq, bt = X.born_rates_sheet(m, z, 1.0)
        end
        open(cfile(z), "w") do f
            @printf(f, "%.4f,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.8f,%.8f,%d,%.8f\n", z, se, ser, sb, sbr, bq / vF, bt / vF,
                    se / sb, ser / sbr, length(δ) - 1, δ[1])
        end
        @printf("z=%8.3f  σ_ex/σ_B=%.5f  σtr_ex/σtr_B=%.5f  δ0=%.4f M=%d  (%.1f s)\n", z, se / sb, ser / sbr, δ[1], length(δ) - 1, t)
        flush(stdout)
    end
    mode == "ztable" && exit()
end
missing_z = [z for z in zs if !isfile(cfile(z))]
isempty(missing_z) || error("z table incomplete: $missing_z")
rows = map(zs) do z
    v = split(readchomp(cfile(z)), ",")
    (z = parse(Float64, v[1]), sig_ex = parse(Float64, v[2]), sigtr_ex = parse(Float64, v[3]), sig_bpw = parse(Float64, v[4]),
     sigtr_bpw = parse(Float64, v[5]), sig_bq = parse(Float64, v[6]), sigtr_bq = parse(Float64, v[7]), M = parse(Int, v[10]),
     delta0 = parse(Float64, v[11]))
end

open(joinpath(outdir, "sigma_z.csv"), "w") do io
    println(io, "# xv-mobility route (b) single-scatterer cross sections, sample=$sample n=$n_cm2 cm^-2 w=$w nm (sin^2 well, modelled H_envelope), k_F=$kF nm^-1, TF screening q_TF=$(X.qTF(mat)) nm^-1, commit $commit")
    println(io, "# z_nm from well centre; sigma in nm (2D cross sections at k_F); _ex = exact partial waves (variable phase); _bpw = first Born from Born phase shifts (same r-truncation); _bq = first Born from th-screening sc:rates q-integral; ratio = ex/bpw")
    println(io, "z_nm,sigma_tot_exact_nm,sigma_tr_exact_nm,sigma_tot_born_pw_nm,sigma_tr_born_pw_nm,sigma_tot_born_q_nm,sigma_tr_born_q_nm,ratio_tot,ratio_tr,M,delta0")
    for z in zs
        println(io, readchomp(cfile(z)))
    end
end
# ---- lifetimes for the modelled scan --------------------------------------------------------
# exact σ(z) = σ_Born_q(z) * [σ_ex/σ_B,pw](z), ratio interpolated linearly in z (piecewise on the table)
zt = [r.z for r in rows]; Rq = [r.sig_ex / r.sig_bpw for r in rows]; Rt = [r.sigtr_ex / r.sigtr_bpw for r in rows]
function interp(zt, y, z)
    z = abs(z)
    z <= zt[1] && return y[1]
    z >= zt[end] && return y[end]
    i = searchsortedlast(zt, z)
    s = (z - zt[i]) / (zt[i+1] - zt[i]); (1 - s) * y[i] + s * y[i+1]
end
function rates(zd, nd_side, Nw, Nb; zmax = zd)
    # returns (Born 1/τq, Born 1/τt, exact 1/τq, exact 1/τt) per mechanism
    out = Dict{String,NTuple{4,Float64}}()
    if nd_side > 0
        bq, bt = X.born_rates_sheet(m, zd, nd_side)
        out["remote"] = (2bq, 2bt, 2bq * interp(zt, Rq, zd), 2bt * interp(zt, Rt, zd))
    else
        out["remote"] = (0.0, 0.0, 0.0, 0.0)
    end
    f(z) = begin
        bq, bt = X.born_rates_sheet(m, z, 1.0)
        [bq, bt, bq * interp(zt, Rq, z), bt * interp(zt, Rt, z)]
    end
    well = Nw > 0 ? 2Nw .* X.slab_integral(f, m, 0.0, a) : zeros(4)
    barr = Nb > 0 ? 2Nb .* X.slab_integral(f, m, a, zmax) : zeros(4)
    out["bg_well"] = Tuple(well); out["bg_barrier"] = Tuple(barr)
    out
end

open(joinpath(outdir, "scan.csv"), "w") do io
    println(io, "# xv-mobility route (b) lifetimes, sample=$sample n=$n_cm2 cm^-2, commit $commit. ALL donor/background densities and z_d other than the stated one are MODELLED scan values.")
    println(io, "# two symmetric donor sheets at ±z_d (nm from well centre), n_d per sheet (cm^-2); background uniform Z=1: N_well in the GaAs well, N_barrier in AlGaAs from the well edge to the donor plane (cm^-3).")
    println(io, "# tau in ps, mobility in cm^2/Vs; 'born' = first Born (th-screening sc:rates, TF), 'exact' = exact partial waves summed incoherently (Boltzmann)")
    println(io, "z_d_nm,nd_side_cm2,N_well_cm3,N_barrier_cm3,mechanism,tau_q_born_ps,tau_t_born_ps,tau_q_exact_ps,tau_t_exact_ps,mu_born_cm2Vs,mu_exact_cm2Vs,ratio_tau_q_exact_over_born,ratio_mu_exact_over_born")
    # per-side donor density: the sheet's modelled total scan / 2, plus a wider grid; z_d: sheet values plus a wider grid
    nd_list = sort(unique(vcat(Nd_tot_scan ./ 2, [0.25, 1.0] .* n_cm2)))
    bg_list = vcat([(0.0, 0.0)], [(NbgW[i], NbgB[i]) for i in eachindex(NbgW)], [(2.5e13, 5.0e13)])
    for zd in sort(unique(round.(vcat([100.0, 150.0, 200.0, 300.0, 400.0], zd_sheet), digits = 3))), nd in nd_list, (Nw, Nb) in bg_list
        # background only once per zd (it does not depend on nd); the remote part only depends on (zd, nd)
        r = rates(zd, nd * 1e-14, Nw * 1e-21, Nb * 1e-21)
        tot = [0.0, 0.0, 0.0, 0.0]
        for mech in ("remote", "bg_well", "bg_barrier", "total")
            v = mech == "total" ? Tuple(tot) : r[mech]
            mech == "total" || (tot .+= collect(v))
            all(v .== 0) && continue
            τ = 1 ./ collect(v)
            @printf(io, "%.3f,%.4e,%.4e,%.4e,%s,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6f,%.6f\n", zd, nd, Nw, Nb, mech, τ[1], τ[2], τ[3], τ[4],
                    X.mobility_cm2Vs(mat, τ[2]), X.mobility_cm2Vs(mat, τ[4]), τ[3] / τ[1], τ[4] / τ[2])
        end
    end
end
open(joinpath(outdir, "sidecar.toml"), "w") do io
    TOML.print(io, Dict("sample" => sample, "n_cm2" => n_cm2, "well_width_nm" => w, "envelope" => "sin^2 infinite square well (modelled XM1)",
        "z_d_nm_from_centre_central" => zd0, "z_d_nm_from_centre_sheet_values" => zd_sheet, "Nd_total_scan_cm2" => Nd_tot_scan, "Nbg_GaAs_scan_cm3" => NbgW, "Nbg_AlGaAs_scan_cm3" => NbgB, "background_slab" => "uniform, well: |z|<w/2 (GaAs); barrier: w/2<|z|<z_d (AlGaAs), modelled cut-off at the donor plane", "z_d_source" => zd_src, "screening" => "linear Thomas-Fermi, q_TF = 2/a_B* = $(X.qTF(mat)) nm^-1, with F(q) (th-screening sc:rates-input)",
        "materials" => "data/materials/gaas.toml (m*=$(mat.mstar), eps=$(mat.eps))", "kF_nm" => kF, "vF_nm_per_ps" => vF,
        "code" => "src/xv-mobility/run_routeb.jl", "commit" => commit, "units" => "nm, ps, cm^2/Vs, densities cm^-2 / cm^-3"))
end
println("done")
