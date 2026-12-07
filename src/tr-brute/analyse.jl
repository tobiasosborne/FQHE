# Analysis of runs/tr-brute/*.csv → summary tables (stdout + runs/tr-brute/summary_*.csv).
# Usage: julia --project=. src/tr-brute/analyse.jl
using CSV, DataFrames, Statistics, Printf

const RUN = joinpath(@__DIR__, "../../runs/tr-brute")
load(f) = CSV.read(f, DataFrame; comment = "#")
isint(x) = abs(x - round(x)) < 1e-6
se(x) = length(x) > 1 ? std(x) / sqrt(length(x)) : NaN

"Per (N, Nphi, W): statistics of the lowest-multiplet Chern number and gaps."
function wsummary(df)
    out = DataFrame()
    for g in groupby(df, [:N, :Nphi, :W, :xi, :beta])
        n = nrow(g)
        conv = isint.(g.Cg) .& (abs.(g.Cg .- g.Cg_half) .< 1e-6)
        C = round.(Int, g.Cg)
        P1 = count(C .== 1) / n
        P1c = count(conv) > 0 ? count((C .== 1) .& conv) / count(conv) : NaN
        push!(out, (N = g.N[1], Nphi = g.Nphi[1], W = g.W[1], xi = g.xi[1], beta = g.beta[1], n = n,
                    frac_meshconv = count(conv) / n, P_C1 = P1, P_C1_conv = P1c, C_mean = mean(C),
                    C_se = se(Float64.(C)),
                    Es_min_mean = mean(g.Es_min), Es_min_se = se(g.Es_min),
                    frac_Es_lt_1e3 = count(g.Es_min .< 1e-3) / n,
                    Es_t0_mean = mean(g.Es_theta0), Es_t0_se = se(g.Es_theta0),
                    Eb_median = median(g.Eb_max), mindet_min = minimum(g.mindet)))
    end
    sort!(out, [:N, :Nphi, :W])
end

"Per group k: P(C) distribution, P_ext = 1 - P(1), mean energy relative to group 1."
function gsummary(df)
    G = count(n -> startswith(String(n), "C_grp") && !endswith(String(n), "half"), names(df))
    out = DataFrame()
    for k in 1:G
        C = round.(Int, df[!, "C_grp$k"])
        conv = abs.(df[!, "C_grp$k"] .- df[!, "C_grp$(k)_half"]) .< 1e-6
        n = length(C)
        push!(out, (N = df.N[1], W = df.W[1], group = k, n = n, frac_meshconv = count(conv) / n,
                    P0 = count(C .== 0) / n, P1 = count(C .== 1) / n, P2 = count(C .== 2) / n,
                    Pother = count((C .< 0) .| (C .> 2)) / n, Pext = 1 - count(C .== 1) / n,
                    Erel_mean = mean(df[!, "Erel_grp$k"]), Erel_se = se(df[!, "Erel_grp$k"]),
                    gap_above_median = median(df[!, "gap_grp$k"])))
    end
    out
end

"""White-noise W (E_C ℓ_B units are B-independent: E_C ℓ_B = e²/(4πεε₀)) → Born-approximation
zero-field mobility μ = e ħ³/(m*² W_SI²) (Sheng 2003, text before Fig. 4; short-range scatterers only)."""
function born_mobility_table()
    mat = Dict{String,Float64}()
    sec = ""
    for l in readlines(joinpath(@__DIR__, "../../data/materials/gaas.toml"))
        m = match(r"^\[constants\.(.*)\]", l); m !== nothing && (sec = m[1])
        m2 = match(r"^value\s*=\s*([0-9.eE+-]+)\s*$", l); m2 !== nothing && sec != "" && (mat[sec] = parse(Float64, m2[1]))
    end
    e, hbar, eps0, me = mat["elementary_charge"], mat["reduced_planck_constant"], mat["vacuum_permittivity"], mat["electron_mass"]
    eps, mstar = mat["gaAs_static_dielectric_low_temperature"], mat["gaAs_band_edge_electron_mass"] * mat["electron_mass"]
    unit = e^2 / (4π * eps * eps0)          # J m
    println("== white-noise W ↔ Born zero-field mobility (modelled: short-range white noise only) ==")
    for W in (0.01, 0.02, 0.03, 0.06, 0.12, 0.18, 0.22, 0.3)
        μ = e * hbar^3 / (mstar^2 * (W * unit)^2)
        @printf("W = %.3f E_C l_B  ->  mu_Born = %.3e cm^2/Vs\n", W, μ * 1e4)
    end
end

function main()
born_mobility_table()
    files = filter(f -> endswith(f, ".csv") && !startswith(f, "summary") && !startswith(f, "donor_spectrum") &&
                        !startswith(f, "wilson") && !startswith(f, "meshcheck"), readdir(RUN))
    ws = DataFrame(); gs = DataFrame(); ds = DataFrame()
    for f in files
        df = load(joinpath(RUN, f))
        nrow(df) == 0 && continue
        if startswith(f, "groups")
            gs = vcat(gs, gsummary(df))
        elseif startswith(f, "donor")
            s = wsummary(df); s.file .= f; ds = vcat(ds, s; cols = :union)
        else
            ws = vcat(ws, df[:, [:N, :Nphi, :W, :xi, :beta, :seed, :Cg, :Cg_half, :mindet, :Es_min, :Es_theta0, :Eb_max]]; cols = :union)
        end
    end
    nrow(ws) > 0 && (ws = wsummary(ws))
    if nrow(ds) > 0
        CSV.write(joinpath(RUN, "summary_donor.csv"), ds)
        println("== donor-spectrum disorder (W = scale factor on the bare test-sheet spectrum) ==")
        show(stdout, ds; allrows = true, allcols = true); println()
    end
    if nrow(ws) > 0
        CSV.write(joinpath(RUN, "summary_multiplet.csv"), ws)
        println("== lowest multiplet (states 1-3): Chern number and gaps ==")
        show(stdout, ws; allrows = true, allcols = true); println()
    end
    if nrow(gs) > 0
        CSV.write(joinpath(RUN, "summary_groups.csv"), gs)
        println("== energy-ordered groups of 3: Chern-number statistics ==")
        show(stdout, gs; allrows = true, allcols = true); println()
        # Sheng 2003 / Wan 2005 Sec. III C: mobility edge = group above the largest jump of P_ext
        println("== mobility-edge estimate (largest jump of P_ext between consecutive groups) ==")
        for g in groupby(gs, [:N, :W])
            j = argmax(diff(g.Pext)) + 1
            @printf("N=%d W=%.3f: edge at group %d, E_m = %.4f ± %.4f E_C (jump %.2f → %.2f)\n",
                    g.N[1], g.W[1], j, g.Erel_mean[j], g.Erel_se[j], g.Pext[j-1], g.Pext[j])
        end
    end
end
main()
born_mobility_table()
