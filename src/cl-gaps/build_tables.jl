# cl-gaps: energy-function tables μ(ν) (dis-screening format v1) for target T-A (csathy-711).
# usage: julia --project=. src/cl-gaps/build_tables.jl  → runs/cl-gaps/T-A/*.csv, sidecar.toml, fractions.csv
using Printf, Dates, SHA, TOML
include(joinpath(@__DIR__, "analyse.jl"))                      # ClGaps, thermo(), FRAC, ROOT
include(joinpath(ROOT, "src", "cl-ed-sphere", "cl-ed-sphere.jl")); using .ClEdSphere: SquareWell, ZeroThickness, formfactor
include(joinpath(ROOT, "src", "dis-screening", "dis-screening.jl")); using .DisScreening
include(joinpath(ROOT, "src", "gt-sheets", "Sheets.jl")); using .Sheets

const WIDTHS = [0.0, 2.5, 4.0, 5.5]
# common size set at every width (the w > 0 runs of run_ed.jl): parents N0 ≤ NMAX, odd-N (p = 2) N ≤ NMAX_ALT
const NMAX = Dict("1/3" => 9, "2/5" => 10, "3/7" => 12, "2/3" => 16, "3/5" => 12, "4/7" => 12)
const NMAX_ALT = Dict("2/5" => 9, "2/3" => 15)
const FIELDS = [2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0]
const LOW = ["1/3", "2/5", "3/7"]
const PARTNER = Dict("1/3" => "2/3", "2/5" => "3/5", "3/7" => "4/7")
nuof(fr) = (a = parse.(Int, split(fr, "/")); a[1] / a[2])

"Central Δ_c and ε per width for a ν<1/2 fraction, with every alternative estimate kept."
function gaps_by_width(fr; widths = WIDTHS)
    p, S, D = FRAC[fr]
    out = []
    for w in widths
        rows = rows_for(fr, w)
        isempty(rows) && continue
        t = thermo(fr, w; nmax = NMAX[fr])
        sq = sequences(rows; p, S, D)
        alt = filter(a -> 5 ≤ a.N0 ≤ get(NMAX_ALT, fr, 0), sq.alt)
        xalt = extrapolate([a.N0 for a in alt], [a.δ for a in alt])
        xalt1 = extrapolate([a.N0 for a in alt if isfinite(a.δ1)], [a.δ1 for a in alt if isfinite(a.δ1)])
        # central: p = 2 uses the odd-N estimator (more sizes); others the centred triplet
        usealt = p == 2 && xalt.npts ≥ 3
        Δ = usealt ? xalt : t.gap
        Δ1 = usealt ? xalt1 : t.gap1
        other = usealt ? t.gap.value : (xalt.npts ≥ 2 ? xalt.value : NaN)
        # PH partner, direct reverse-flux sequences (same w)
        q = PARTNER[fr]
        tq = isempty(rows_for(q, w)) ? nothing : thermo(q, w; nmax = NMAX[q])
        pq, Sq, Dq = FRAC[q]
        if tq !== nothing && pq == 2
            sqq = sequences(rows_for(q, w); p = pq, S = Sq, D = Dq)
            aq = filter(a -> 5 ≤ a.N0 ≤ get(NMAX_ALT, q, 0), sqq.alt)
            xa = extrapolate([a.N0 for a in aq], [a.δ for a in aq])
            xa.npts ≥ 3 && (tq = merge(tq, (gap = xa,)))
        end
        push!(out, (w = w, Δ = Δ, Δ1 = Δ1, other_estimator = other, eps = t.eps, eps1 = t.eps1,
                    ph = tq, nsizes = Δ.npts))
    end
    out
end

"Quadratic (3 nearest grid points) and linear interpolation in w; σ_interp = |quad − lin|."
function winterp(ws, ys, w)
    ok = findall(isfinite, ys); ws = ws[ok]; ys = ys[ok]
    length(ws) ≥ 2 || return (NaN, NaN)
    k = searchsortedlast(ws, w); k = clamp(k, 1, length(ws) - 1)
    lin = ys[k] + (ys[k+1] - ys[k]) * (w - ws[k]) / (ws[k+1] - ws[k])
    length(ws) ≥ 3 || return (lin, abs(lin))
    idx = sortperm(abs.(ws .- w))[1:3]
    xs = ws[idx]; zs = ys[idx]
    quad = sum(zs[i] * prod((w - xs[j]) / (xs[i] - xs[j]) for j in 1:3 if j != i) for i in 1:3)
    (quad, abs(quad - lin))
end

function main()
    commit = strip(read(`git -C $ROOT rev-parse --short HEAD`, String))
    outdir = joinpath(ROOT, "runs", "cl-gaps", "T-A"); mkpath(outdir)
    sh = Sheets.load(joinpath(ROOT, "data", "samples", "csathy-711", "sheet.toml"))
    n_cm2 = Sheets.input(sh, "electrons.n_per_cm2")
    w_nm = Sheets.input(sh, "structure.well_width_nm")
    matpath = joinpath(ROOT, "data", "materials", "gaas.toml")
    mat = DisScreening.load_materials(matpath)

    G = Dict(fr => gaps_by_width(fr) for fr in LOW)
    # ---------------- per-width table of thermodynamic values (all estimators) ----------------
    open(joinpath(ROOT, "runs", "cl-gaps", "gaps_by_width.csv"), "w") do io
        println(io, "# cl-gaps (src/cl-gaps/build_tables.jl, commit $commit). Units E_C(l_inf); w = infinite-square-well width / l_inf; kappa = 0 values")
        println(io, "# Delta_c central: centred th-gaps triplets (p=1,3) or odd-N estimator (p=2); sigma = extrapolation-model spread")
        println(io, "# other_estimator: the other sphere estimator of the same Delta_c; Delta_c_PH_direct: the particle-hole conjugate's own ED sequence (exactly equal in the thermodynamic limit at kappa=0)")
        println(io, "# dDelta_c_dkappa: first-order LL mixing (pair m<=9 + triples M=3,5,6,7,8; M>=9 omitted), zero-width coefficients")
        println(io, "nu,nu_num,w,Delta_c,sigma_ext,nsizes,Nmax,other_estimator,Delta_c_PH_direct,sigma_PH_direct,eps,sigma_eps,eps_PH_from_identity,eps_PH_direct,sigma_eps_PH_direct,dDelta_c_dkappa,sigma_dDelta_c_dkappa,deps_dkappa")
        for fr in LOW, g in G[fr]
            ν = nuof(fr)
            F = g.w == 0 ? (q -> 1.0) : (q -> formfactor(SquareWell(g.w), q))
            ε1 = eps1_exchange(F)
            @printf(io, "%s,%.15g,%g,%.6f,%.6f,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                    fr, ν, g.w, g.Δ.value, g.Δ.sigma, g.Δ.npts, g.Δ.Nmax, g.other_estimator,
                    g.ph === nothing ? NaN : g.ph.gap.value, g.ph === nothing ? NaN : g.ph.gap.sigma,
                    g.eps.value, g.eps.sigma, ph_eps(ν, g.eps.value, ε1),
                    g.ph === nothing ? NaN : g.ph.eps.value, g.ph === nothing ? NaN : g.ph.eps.sigma,
                    g.Δ1.value, g.Δ1.sigma, g.eps1.value)
        end
    end

    # ---------------- tables per field ----------------
    fracrows = String[]
    tables = Dict{String,Any}[]
    for B in FIELDS
        s = DisScreening.scales(mat, B)
        wl = w_nm / s.ℓ_nm
        κ = s.EC_meV / s.hwc_meV
        EZ = s.EZ_meV / s.EC_meV
        hwc = s.hwc_meV / s.EC_meV
        νbar = DisScreening.filling(n_cm2, B)
        F = q -> formfactor(SquareWell(wl), q)
        X00 = Xnn(0, 0, F); X01 = Xnn(0, 1, F); X11 = Xnn(1, 1, F)
        ε1 = -X00 / 2
        ins = MuInput[]
        for fr in LOW
            gs = G[fr]; ws = [g.w for g in gs]
            ν = nuof(fr); p, S, D = FRAC[fr]
            Δ, σi = winterp(ws, [g.Δ.value for g in gs], wl)
            σext, _ = winterp(ws, [g.Δ.sigma for g in gs], wl)
            ε, σie = winterp(ws, [g.eps.value for g in gs], wl)
            σeps, _ = winterp(ws, [g.eps.sigma for g in gs], wl)
            s1, _ = winterp(ws, [g.Δ1.value for g in gs], wl)
            σs1, _ = winterp(ws, [g.Δ1.sigma for g in gs], wl)
            oth, _ = winterp(ws, [g.other_estimator for g in gs], wl)
            phd, _ = winterp(ws, [g.ph === nothing ? NaN : g.ph.gap.value for g in gs], wl)
            spread_est = isfinite(oth) ? abs(oth - Δ) : 0.0
            # PH-direct sequences exist at w = 0 only: carry their relative discrepancy to all widths
            g0 = gs[findfirst(g -> g.w == 0, gs)]
            rel_ph = g0.ph === nothing ? 0.0 : abs(g0.ph.gap.value - g0.Δ.value) / g0.Δ.value
            spread_ph = isfinite(phd) ? abs(phd - Δ) : rel_ph * Δ
            # LL-mixing band: κ·|r|·Δ with r = (dΔ_c/dκ)/Δ_c of 1/3 at this width — the only fraction whose
            # first-order coefficient is converged in N (2/5, 3/7 change sign with N; see node). Not a correction.
            g13 = G["1/3"]
            r13, _ = winterp([g.w for g in g13], [g.Δ1.value / g.Δ.value for g in g13], wl)
            σLL = κ * abs(r13) * Δ
            σΔ = sqrt(σext^2 + σi^2 + spread_est^2 + spread_ph^2 + σLL^2)
            σe = ν * sqrt(σeps^2 + σie^2)
            e = ν * ε
            push!(ins, MuInput(ν, e, σe, D * Δ, D * σΔ, fr))
            push!(ins, MuInput(1 - ν, ph_energy(ν, e, ε1), σe, D * Δ, D * σΔ, PARTNER[fr] * " (PH of $fr)"))
            push!(fracrows, @sprintf("%g,%.4f,%.4f,%s,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%d,%.6f,%.6f",
                B, wl, κ, fr, Δ, σΔ, σext, σi, spread_est, spread_ph, κ * s1, r13, σLL, D * Δ, D * σΔ, D, ε, σe / ν))
        end
        σΔ1 = X00 / 2            # MODELLED band: single spin flip is an upper bound (skyrmions, LL mixing not computed)
        σΔ2 = X00 - X01          # MODELLED band: HF exchange enhancement of the ν = 2 gap, fully uncertain at κ > 1
        for (tag, sgn) in (("central", 0), ("plus", +1), ("minus", -1))
            insS = [MuInput(f.ν, f.e, f.σe, max(f.Δμ + sgn * f.σΔμ, 0.0), f.σΔμ, f.label) for f in ins]
            Δ1 = X00 + EZ + sgn * σΔ1
            Δ2 = hwc - EZ + X00 - X01 + sgn * σΔ2
            rows = build_mu_table(insS; ε1, EZ, hwc, X01, X11, σΔ1, σΔ2, νmax = 2.5, Δ1, Δ2)
            νs, μs, σs = mu_rows_to_ef(rows)
            name = @sprintf("mu_B%.2fT_%s.csv", B, tag)
            path = joinpath(outdir, name)
            label = "cl-gaps T-A csathy-711 B=$(B) T, $(tag) table: polarised LLL Jain 1/3,2/5,3/7 and PH 2/3,3/5,4/7 (sphere ED, N->inf, square well w=$(round(wl, digits=4)) l_B, kappa=0 central); nu in (1,2): minority-spin LLL copy (H-spin); nu=1 jump X00+E_Z (single spin flip, upper bound); nu=2 jump HF; nu>2 HF n=1 liquid (MODEL)"
            open(path, "w") do io
                hdr = Dict{String,Any}("format" => "dis-screening energy-function v1", "quantity" => "mu", "mu_unit" => "E_C",
                    "kT_EC" => 0.0, "label" => label, "source" => "cl-gaps $commit", "B_T" => B,
                    "form_factor" => "infinite square well, width $(w_nm) nm = $(round(wl, digits=4)) l_B (sheet csathy-711 inputs.structure.well_width_nm; envelope H_envelope)",
                    "spin" => "polarised within each LLL spin level (H-spin); nu<1 fully polarised",
                    "jump_convention" => "Delta_mu = D*Delta_c (th-gaps G1-G2) at nu=p/D; nu=1: X00+E_Z single-spin-flip; nu=2: hbar*omega_c - E_Z + X00 - X01 (HF)",
                    "variant" => tag, "kappa" => κ, "EZ_EC" => EZ, "hwc_EC" => hwc, "nu_bar" => νbar,
                    "box" => "[0, 2.5]; check that no cell is pinned at a box end")
                for k in sort(collect(keys(hdr)))
                    buf = IOBuffer(); TOML.print(buf, Dict("v" => hdr[k]))
                    println(io, "# ", k, " = ", strip(String(take!(buf)))[5:end])
                end
                println(io, "nu,mu,mu_err")
                for i in eachindex(νs)
                    @printf(io, "%.15g,%.12f,%.6f\n", νs[i], μs[i], σs[i])
                end
            end
            ef, meta = DisScreening.load_energy_function(path; strict = true)   # round trip (strict)
            push!(tables, Dict{String,Any}("file" => name, "B_T" => B, "variant" => tag, "w_over_lB" => wl, "kappa" => κ,
                "EZ_EC" => EZ, "hwc_EC" => hwc, "nu_bar" => νbar, "n_rows" => length(νs),
                "max_negative_slope" => DisScreening.weak_convexity(ef),
                "jumps" => [Dict("nu" => j.ν, "Delta_mu" => j.jump) for j in DisScreening.jumps(ef)]))
        end
        # STEPS variants (CSG-type, H4-safe): same jumps as the central/±σ tables, flat μ in between
        for (tag, sgn) in (("steps", 0), ("steps_plus", +1), ("steps_minus", -1))
            js = Tuple{Float64,Float64}[(f.ν, max(f.Δμ + sgn * f.σΔμ, 0.0)) for f in ins]
            push!(js, (1.0, X00 + EZ + sgn * σΔ1), (2.0, hwc - EZ + X00 - X01 + sgn * σΔ2))
            for f in ins   # minority-spin copies 1 + ν (H-spin)
                push!(js, (1 + f.ν, max(f.Δμ + sgn * f.σΔμ, 0.0)))
            end
            νs, μs, σs = mu_rows_to_ef(build_steps_table(js; νmax = 2.5))
            name = @sprintf("mu_B%.2fT_%s.csv", B, tag)
            path = joinpath(outdir, name)
            open(path, "w") do io
                hdr = Dict{String,Any}("format" => "dis-screening energy-function v1", "quantity" => "mu", "mu_unit" => "E_C",
                    "kT_EC" => 0.0, "source" => "cl-gaps $commit", "B_T" => B, "variant" => tag,
                    "label" => "cl-gaps T-A csathy-711 B=$(B) T, $(tag) (MODEL, CSG-type): same jumps as the $(sgn == 0 ? "central" : sgn > 0 ? "plus" : "minus") table, mu flat between them; clean energies between fractions NOT reproduced (negative compressibility dropped)",
                    "form_factor" => "infinite square well, width $(w_nm) nm = $(round(wl, digits = 4)) l_B",
                    "spin" => "polarised within each LLL spin level (H-spin)",
                    "jump_convention" => "Delta_mu = D*Delta_c (th-gaps G1-G2) at nu=p/D and 1+p/D; nu=1: X00+E_Z single-spin-flip; nu=2: HF",
                    "kappa" => κ, "EZ_EC" => EZ, "hwc_EC" => hwc, "nu_bar" => νbar, "box" => "[0, 2.5]")
                for k in sort(collect(keys(hdr)))
                    buf = IOBuffer(); TOML.print(buf, Dict("v" => hdr[k]))
                    println(io, "# ", k, " = ", strip(String(take!(buf)))[5:end])
                end
                println(io, "nu,mu")
                for i in eachindex(νs)
                    @printf(io, "%.15g,%.12f\n", νs[i], μs[i])
                end
            end
            ef, _ = DisScreening.load_energy_function(path; strict = true)
            push!(tables, Dict{String,Any}("file" => name, "B_T" => B, "variant" => tag, "w_over_lB" => wl, "kappa" => κ,
                "n_rows" => length(νs), "max_negative_slope" => DisScreening.weak_convexity(ef),
                "jumps" => [Dict("nu" => j.ν, "Delta_mu" => j.jump) for j in DisScreening.jumps(ef)]))
        end
    end
    open(joinpath(outdir, "fractions.csv"), "w") do io
        println(io, "# cl-gaps per-field fraction inputs (commit $commit). Delta_c in E_C(l_B at B); sigma_total = quadrature of extrapolation, w-interpolation, estimator spread, PH-direct spread, LL-mixing band")
        println(io, "B_T,w_over_lB,kappa,nu,Delta_c,sigma_total,sigma_ext,sigma_winterp,spread_estimator,spread_PH_direct,LLmix_first_order_shift_own_unconverged_for_p_gt_1,LLmix_rel_slope_1_3,sigma_LLmix,Delta_mu,sigma_Delta_mu,D,eps,sigma_eps")
        foreach(r -> println(io, r), fracrows)
    end
    # sidecar
    inputs = String[]
    for f in sort(vcat(readdir(joinpath(ROOT, "runs", "cl-gaps", "ed"); join = true),
                       [joinpath(ROOT, "runs", "cl-ed-sphere", "raw", v) for v in values(RAWFILE)],
                       [joinpath(ROOT, "runs", "xv-llmix-ed", "planar-coefficients.csv"), matpath,
                        joinpath(ROOT, "data", "samples", "csathy-711", "sheet.toml")]))
        isfile(f) || continue
        push!(inputs, relpath(f, ROOT) * " sha256=" * bytes2hex(open(sha256, f)))
    end
    side = Dict{String,Any}("node" => "cl-gaps", "commit" => commit, "date" => string(now()),
        "code" => ["src/cl-gaps/build_tables.jl", "src/cl-gaps/analyse.jl", "src/cl-gaps/cl-gaps.jl", "src/cl-gaps/run_ed.jl"],
        "sample" => "csathy-711", "n_per_cm2" => n_cm2, "well_width_nm" => w_nm,
        "materials" => Dict("m_star" => mat.m_star, "epsilon_r" => mat.epsilon_r, "g_star" => mat.g_star),
        "inputs" => inputs,
        "note" => "cl-ed-sphere raw files and code are UNTRACKED in git at this commit (worker running); identified by sha256 here",
        "tables" => tables)
    open(io -> TOML.print(io, side), joinpath(outdir, "sidecar.toml"), "w")
    outdir
end

if abspath(PROGRAM_FILE) == @__FILE__
    println(main())
end
