# Thermodynamic extrapolation of the production CSVs in runs/cl-cf-mc/.
# Usage: julia --project=. src/cl-cf-mc/analyze.jl
# Writes runs/cl-cf-mc/thermodynamic.csv and runs/cl-cf-mc/defect_gaps.csv.
#
# Fit forms (weighted least squares in x = 1/N, N = parent electron number):
#  * ground-state energy per particle, density-rescaled ε'(N) = (E/N) sqrt(2Qν/N)
#    (JK review Sec. III.C, following Morf):  ε' = a + b x + c x² on all N ≥ 8;
#    systematic error = |a_quadratic − a_linear| (linear fit on the same points).
#  * charge gap, antipodal exciton estimator Δ(N) = E(L_max) − E_gs + e*²/(2R)
#    (JK review Sec. III.D; th-gaps Eq. thgaps-antipodal without/with the density factor c = sqrt(2Qν/N)):
#    Δ = a + b x on all N ≥ 10; systematic = |a_linear − a_quadratic| if ≥ 5 sizes.
#  * charge gap, separate-defect estimator (th-gaps Eq. thgaps-ed):
#    δ(N0) = b(N0−1) + b(N0+1) − 2 b(N0) − A_z(N0−1) − A_z(N0+1),  b = c(N,F)·E_total,
#    c(N,F) = sqrt(Fν/N), A_z(N) = −z² sqrt(ν/(2N)), z = e*/e;  δ = a + b x, as above.
#  * neutral gap: min_L≥2 of the exciton dispersion at each N, linear in 1/N (rough; see node file).
# Quoted total error = sqrt(stat² + sys²); stat is inflated by sqrt(χ²/dof) when that exceeds 1.

include(joinpath(@__DIR__, "cl-cf-mc.jl"))
using .ClCfMc
const CM = ClCfMc
using Printf, Statistics

const RUNS = joinpath(@__DIR__, "..", "..", "runs", "cl-cf-mc")
const COMMIT = try strip(read(`git -C $(RUNS) rev-parse --short HEAD`, String)) catch; "unknown" end

function load_rows()
    rows = Dict{String,String}[]
    for f in readdir(RUNS; join=true)
        endswith(f, ".csv") || continue
        basename(f) in ("thermodynamic.csv", "validation.csv", "defect_gaps.csv") && continue
        hdr = nothing
        for line in eachline(f)
            startswith(line, "#") && continue
            hdr === nothing && (hdr = split(line, ","); continue)
            v = split(line, ",")
            length(v) == length(hdr) || continue
            push!(rows, Dict(String(h) => String(x) for (h, x) in zip(hdr, v)))
        end
    end
    rows
end

"Inverse-variance combination of duplicate entries. Returns Dict key => (value, err)."
function combine(pairs)
    d = Dict{Any,Vector{Tuple{Float64,Float64}}}()
    for (k, v, e) in pairs
        push!(get!(d, k, Tuple{Float64,Float64}[]), (v, e))
    end
    Dict(k => (sum(x[1] / x[2]^2 for x in vs) / sum(1 / x[2]^2 for x in vs), 1 / sqrt(sum(1 / x[2]^2 for x in vs))) for (k, vs) in d)
end

function fit_and_write(out, key, obs, Ns, y, σ, deg)
    length(Ns) < 3 && return
    Nf = Float64.(Ns)
    if deg == 2
        ex = CM.extrapolate(Nf, y, σ)
        val, st, sy = ex.value, ex.stat, ex.sys
        chi = ex.quad === nothing ? ex.lin.chi2dof : ex.quad.chi2dof
        fit = ex.quad === nothing ? "linear_in_1/N" : "quadratic_in_1/N"
    else
        lin = CM.polyfit_w(1 ./ Nf, y, σ, 1)
        sy = length(Ns) >= 5 ? abs(CM.polyfit_w(1 ./ Nf, y, σ, 2).intercept - lin.intercept) : NaN
        val, st, chi, fit = lin.intercept, lin.error, lin.chi2dof, "linear_in_1/N"
    end
    tot = isnan(sy) ? st : hypot(st, sy)
    @printf(out, "%s,%s,%s,%s,%s,%s,%.6f,%.6f,%.6f,%.6f,%s,%s,%.2f\n", key..., obs, val, st, sy, tot, fit,
            join(Ns, ";"), chi)
end

function main()
    rows = load_rows()
    groups = Dict{Any,Vector{Dict{String,String}}}()
    for r in rows
        push!(get!(groups, (r["nu"], r["n"], r["p"], r["sign"], r["interaction"]), Dict{String,String}[]), r)
    end
    out = open(joinpath(RUNS, "thermodynamic.csv"), "w")
    println(out, "# cl-cf-mc thermodynamic extrapolations (analysis commit $(COMMIT)); fit forms in src/cl-cf-mc/analyze.jl header.")
    println(out, "# Energies in E_C. Ns = parent sizes used. sys_err = spread between fit forms (NaN if not estimable).")
    println(out, "nu,n,p,sign,interaction,observable,value,stat_err,sys_err,total_err,fit,Ns,chi2dof")
    dout = open(joinpath(RUNS, "defect_gaps.csv"), "w")
    println(dout, "# th-gaps Eq. (thgaps-ed) separate-defect charge-gap estimator per parent size N0, from CF MC total energies.")
    println(dout, "nu,n,p,sign,interaction,N0,delta_c,err")
    sortkey(x) = (parse(Int, x[1][3]), -parse(Int, x[1][4]), parse(Int, x[1][2]), x[1][5])
    for (key, rs) in sort(collect(groups); by=sortkey)
        get(r, k) = [(parse(Int, x["N"]), parse(Float64, x["value"]), parse(Float64, x["stat_err"])) for x in r if x["observable"] == k]
        num, den = parse.(Int, split(key[1], "/")); ν = num / den
        n, p, sgn = parse(Int, key[2]), parse(Int, key[3]), parse(Int, key[4])
        for (obs, deg, Nmin) in (("e_per_particle_gs_rescaled", 2, 8), ("charge_gap_corrected", 1, 10),
                                 ("charge_gap_corrected_rescaled", 1, 10))
            c = combine([(N, v, e) for (N, v, e) in get(rs, obs) if N >= Nmin])
            Ns = sort(collect(keys(c)))
            fit_and_write(out, key, obs, Ns, [c[N][1] for N in Ns], [c[N][2] for N in Ns], deg)
        end
        # separate-defect estimator
        Egs = combine([(N, v, e) for (N, v, e) in get(rs, "E_total_gs")])
        tw = Dict(parse(Int, x["N"]) => parse(Int, x["twoQ"]) for x in rs if x["observable"] == "E_total_gs")
        rem = Dict(parse(Int, x["L"]) => (parse(Int, x["N"]), parse(Int, x["twoQ"]), parse(Float64, x["value"]), parse(Float64, x["stat_err"])) for x in rs if x["observable"] == "E_total_cf_removed")
        add = Dict(parse(Int, x["L"]) => (parse(Int, x["N"]), parse(Int, x["twoQ"]), parse(Float64, x["value"]), parse(Float64, x["stat_err"])) for x in rs if x["observable"] == "E_total_cf_added")
        z = 1 / abs(2p * n + sgn)
        cfac(N, F) = sqrt(F * ν / N)
        Az(N) = -z^2 * sqrt(ν / (2N))
        dN = Int[]; dv = Float64[]; de = Float64[]
        for N0 in sort(collect(keys(Egs)))
            (haskey(rem, N0) && haskey(add, N0)) || continue
            (Nh, Fh, Eh, eh) = rem[N0]; (Np, Fp, Ep, ep) = add[N0]
            E0, e0 = Egs[N0]; F0 = tw[N0]
            δ = cfac(Nh, Fh) * Eh + cfac(Np, Fp) * Ep - 2cfac(N0, F0) * E0 - Az(Nh) - Az(Np)
            err = sqrt((cfac(Nh, Fh) * eh)^2 + (cfac(Np, Fp) * ep)^2 + (2cfac(N0, F0) * e0)^2)
            @printf(dout, "%s,%s,%s,%s,%s,%d,%.6f,%.6f\n", key..., N0, δ, err)
            N0 >= 10 && (push!(dN, N0); push!(dv, δ); push!(de, err))
        end
        fit_and_write(out, key, "charge_gap_defect_estimator", dN, dv, de, 1)
        # neutral gap: minimum of the exciton dispersion (L ≥ 2) at each N
        ex = [(parse(Int, x["N"]), parse(Int, x["L"]), parse(Float64, x["value"]), parse(Float64, x["stat_err"])) for x in rs if x["observable"] == "exciton_energy"]
        if !isempty(ex)
            mN = Int[]; mv = Float64[]; me = Float64[]
            for N in sort(unique(first.(ex)))
                sel = [e for e in ex if e[1] == N]
                i = argmin([e[3] for e in sel])
                push!(mN, N); push!(mv, sel[i][3]); push!(me, sel[i][4])
            end
            fit_and_write(out, key, "neutral_gap_min_exciton", mN, mv, me, 1)
        end
    end
    close(out); close(dout)
    println(read(joinpath(RUNS, "thermodynamic.csv"), String))
end

main()
