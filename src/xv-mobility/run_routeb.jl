# xv-mobility route (b) run: exact vs Born single-scatterer cross sections σ(z) for the target
# samples' (n, w), then lifetimes for the modelled donor/background scan.
# usage: julia --project=. src/xv-mobility/run_routeb.jl <sample> <variant> [all|ztable [i:j]]
#   variant ∈ tf_att, tf_rep, rpa_att, rpa_rep : screening kernel (XM2a all-q TF / XM2b static RPA)
#   and signed valence of every scatterer (XM5: Z = +1 attractive, Z = -1 repulsive)
# writes runs/xv-mobility/<sample>/<variant>/{sigma_z.csv, scan.csv, calibration.csv, sidecar.toml, zcache/}
# Inputs are PINNED to the sheet at commit 7f25e2e (runs/xv-mobility/inputs/<sample>.sheet.7f25e2e.toml):
# the shared csathy-711 sheet acquired a provisional calibration later (cb224d5).
include(joinpath(@__DIR__, "xv-mobility.jl"))
using .XvMobility, TOML, Printf
const X = XvMobility

sample = ARGS[1]
variant = ARGS[2]
VARIANTS = Dict("tf_att" => (:tf, 1.0), "tf_rep" => (:tf, -1.0), "rpa_att" => (:rpa, 1.0), "rpa_rep" => (:rpa, -1.0))
kernel, Zval = VARIANTS[variant]
sheetfile = joinpath(X.REPO, "runs", "xv-mobility", "inputs", "$sample.sheet.7f25e2e.toml")
sheet = TOML.parsefile(sheetfile)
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
m = X.Model(mat, env, kF; Z = Zval, kernel = kernel)
vF = X.vF(mat, kF)
outdir = joinpath(X.REPO, "runs", "xv-mobility", sample, variant); mkpath(outdir)
commit = try readchomp(`git -C $(X.REPO) rev-parse --short HEAD`) catch; "unknown" end

# z table (z ≥ 0 suffices: ρ_z symmetric)
a = w / 2
zs = sort(unique(round.(vcat(range(0, a, length = 11), a .+ [1.0, 3, 6, 10, 20, 35, 60, 100, 150, 200],
                             [100.0, 150, 200, 300, 400], zd_sheet), digits = 3)))
# per-z cache (one small CSV per z) so the table can be built in sub-10-minute light chunks
cachedir = joinpath(outdir, "zcache"); mkpath(cachedir)
cfile(z) = joinpath(cachedir, @sprintf("z%09.3f.csv", z))
mode = length(ARGS) > 2 ? ARGS[3] : "all"
if mode == "ztable" || mode == "all"
    sel = length(ARGS) > 3 ? intersect(eval(Meta.parse(ARGS[4])), eachindex(zs)) : eachindex(zs)
    todo = [z for z in zs[sel] if !isfile(cfile(z))]
    Threads.@threads for z in todo
        t = @elapsed begin
            r = X.scatterer_full(m, z)
            se, ser, sb, sbr, δ = r.sig_tot, r.sig_tr, r.sig_tot_B, r.sig_tr_B, r.δ
            bq, bt = X.born_rates_sheet(m, z, 1.0)
        end
        open(cfile(z), "w") do f
            @printf(f, "%.4f,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.8f,%.8f,%d,%.8f,%.6f,%.4f\n", z, se, ser, sb, sbr, bq / vF, bt / vF,
                    se / sb, ser / sbr, length(δ) - 1, δ[1], r.friedel, r.U1nm)
        end
        @printf("z=%8.3f  σ_ex/σ_B=%.5f  σtr_ex/σtr_B=%.5f  δ0=%.4f ΔN=%.4f M=%d  (%.1f s)\n", z, se / sb, ser / sbr, δ[1], r.friedel, length(δ) - 1, t)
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
     delta0 = parse(Float64, v[11]), friedel = parse(Float64, v[12]), U1nm = parse(Float64, v[13]))
end

open(joinpath(outdir, "sigma_z.csv"), "w") do io
    println(io, "# xv-mobility route (b) single-scatterer cross sections, sample=$sample (inputs pinned to 7f25e2e) n=$n_cm2 cm^-2 w=$w nm (sin^2 well, modelled H_envelope), k_F=$kF nm^-1, variant=$variant: kernel=$kernel (q_TF=$(X.qTF(mat)) nm^-1), signed valence Z=$Zval, commit $commit")
    println(io, "# z_nm from well centre; sigma in nm (2D cross sections at k_F); _ex = exact partial waves (variable phase); _bpw = first Born from Born phase shifts (same r-truncation); _bq = first Born from th-screening sc:rates q-integral; ratio = ex/bpw; friedel = (2/pi) sum_m delta_m (spin-degenerate displaced charge, linear response gives Z); U1nm = U(r = 1 nm) in meV")
    println(io, "z_nm,sigma_tot_exact_nm,sigma_tr_exact_nm,sigma_tot_born_pw_nm,sigma_tr_born_pw_nm,sigma_tot_born_q_nm,sigma_tr_born_q_nm,ratio_tot,ratio_tr,M,delta0,friedel,U1nm_meV")
    for z in zs
        println(io, readchomp(cfile(z)))
    end
end
# ---- lifetimes for the modelled scan --------------------------------------------------------
# exact σ(z) = σ_Born_q(z) * [σ_ex/σ_B,pw](z), ratio interpolated linearly in z (piecewise on the table)
zt = [r.z for r in rows]; Rq = [r.sig_ex / r.sig_bpw for r in rows]; Rt = [r.sigtr_ex / r.sigtr_bpw for r in rows]
# Remote donors are ionised donors (Z = +1) in every variant; only the background sign is varied (XM5).
# Their ratios come from the attractive variant of the same kernel (its z table must exist).
if Zval < 0
    attdir = joinpath(X.REPO, "runs", "xv-mobility", sample, "$(kernel)_att", "zcache")
    attrows = [parse.(Float64, split(readchomp(joinpath(attdir, @sprintf("z%09.3f.csv", z))), ",")) for z in zt]
    RqD = [r[2] / r[4] for r in attrows]; RtD = [r[3] / r[5] for r in attrows]
else
    RqD = Rq; RtD = Rt
end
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
        out["remote"] = (2bq, 2bt, 2bq * interp(zt, RqD, zd), 2bt * interp(zt, RtD, zd))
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
    println(io, "# variant=$variant (kernel $kernel, Z=$Zval for EVERY scatterer, remote donors included). tau in ps, mobility in cm^2/Vs; 'born' = first Born (th-screening sc:rates; kernel- and sign-independent on shell), 'exact' = exact partial waves summed incoherently (Boltzmann, XM6)")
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
# ---- calibration implication: n_bg(well) that reproduces the stated mobility under Born / exact -------------
# central geometry and donor term, barrier = 2 x well (the sheet's pairing), slabs to the donor plane; rates are
# linear in N_bg, so N_w = (1/τ_target − 1/τ_remote) / (c_well + 2 c_barrier).  Diagnostic only (not an input).
μstated = sheet["inputs"]["electrons"]["mobility_cm2_per_Vs"]["value"]
τtarget = μstated / X.mobility_cm2Vs(mat, 1.0)             # ps
Ndc = Float64(mod["H_donor_sheet"]["central"])
r1 = rates(zd0, Ndc / 2 * 1e-14, 1.0, 2.0)                  # per unit N_w (nm^-3), central N_d
open(joinpath(outdir, "calibration.csv"), "w") do io
    println(io, "# variant=$variant, sample=$sample: well background density (cm^-3) whose model mobility equals the stated $(μstated) cm^2/Vs; barrier = 2 x well; z_d = $zd0 nm from centre; N_d total = $(Ndc) cm^-2; slabs to the donor plane. Remote donors use the same variant. commit $commit")
    println(io, "route,N_well_cm3,N_barrier_cm3,remote_share_of_target_rate")
    for (lab, i) in (("born", 2), ("exact", 4))
        cw = r1["bg_well"][i] + r1["bg_barrier"][i]                 # per unit N_w, barrier at 2 N_w included
        Nw = (1 / τtarget - r1["remote"][i]) / cw                     # nm^-3
        @printf(io, "%s,%.6e,%.6e,%.6f\n", lab, Nw * 1e21, 2Nw * 1e21, r1["remote"][i] * τtarget)
    end
end
print(read(joinpath(outdir, "calibration.csv"), String))
open(joinpath(outdir, "sidecar.toml"), "w") do io
    TOML.print(io, Dict("sample" => sample, "n_cm2" => n_cm2, "well_width_nm" => w, "envelope" => "sin^2 infinite square well (modelled XM1)",
        "z_d_nm_from_centre_central" => zd0, "z_d_nm_from_centre_sheet_values" => zd_sheet, "Nd_total_scan_cm2" => Nd_tot_scan, "Nbg_GaAs_scan_cm3" => NbgW, "Nbg_AlGaAs_scan_cm3" => NbgB, "background_slab" => "uniform, well: |z|<w/2 (GaAs); barrier: w/2<|z|<z_d (AlGaAs), modelled cut-off at the donor plane", "z_d_source" => zd_src, "screening" => "linear, q_TF = 2/a_B* = $(X.qTF(mat)) nm^-1, with F(q) (th-screening sc:rates-input); kernel $kernel",
        "materials" => "data/materials/gaas.toml (m*=$(mat.mstar), eps=$(mat.eps))", "variant" => variant, "kernel" => String(kernel), "Z" => Zval, "inputs" => "runs/xv-mobility/inputs/$sample.sheet.7f25e2e.toml (pinned copy of data/samples/$sample/sheet.toml at 7f25e2e)", "kF_nm" => kF, "vF_nm_per_ps" => vF,
        "code" => "src/xv-mobility/run_routeb.jl", "commit" => commit, "units" => "nm, ps, cm^2/Vs, densities cm^-2 / cm^-3"))
end
println("done")
