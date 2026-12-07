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
        # aliased-parent sensitivity (3/7: drop the N0 = 6 parent, which is the 2/3 sector; see analyse.jl)
        drop = haskey(ALIAS_NMIN, fr) ? thermo(fr, w; nmax = NMAX[fr], nmin = ALIAS_NMIN[fr]).gap : nothing
        push!(out, (w = w, Δ = Δ, Δ1 = Δ1, other_estimator = other, eps = t.eps, eps1 = t.eps1,
                    ph = tq, nsizes = Δ.npts, drop = drop))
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

gitstr(args...) = strip(read(Cmd(`git -C $ROOT $(collect(args))`), String))
sha(f) = bytes2hex(open(sha256, f))

"Provenance (round-1 review, major 4): repo HEAD, own code hashes, cl-ed-sphere revision holding its code and raw CSVs."
function provenance()
    head = gitstr("rev-parse", "--short", "HEAD")
    code = ["src/cl-gaps/" * f for f in ("cl-gaps.jl", "analyse.jl", "build_tables.jl", "run_ed.jl")]
    codesha = Dict(f => sha(joinpath(ROOT, f)) for f in code)
    paths = ["src/cl-ed-sphere", "runs/cl-ed-sphere/raw"]
    rev = gitstr("log", "-1", "--format=%h", "--", paths...)
    dirty = gitstr("status", "--porcelain", "--", paths...)
    raw = [joinpath("runs", "cl-ed-sphere", "raw", v) for v in sort(collect(values(RAWFILE)))]
    tracked = all(f -> success(Cmd(`git -C $ROOT ls-files --error-unmatch $f`; ignorestatus = false)), raw)
    clean = isempty(dirty) && tracked
    cl_note = clean ? "cl-ed-sphere code (src/cl-ed-sphere/) and the raw CSVs used are tracked and unmodified at commit $rev (WIP snapshot of a draft node)" :
                      "WARNING: cl-ed-sphere code or raw CSVs differ from the last commit touching them ($rev): $(dirty)"
    gen = "src/cl-gaps/build_tables.jl sha256=" * codesha["src/cl-gaps/build_tables.jl"][1:16]
    (head = head, code = code, codesha = codesha, clrev = rev, clclean = clean, clnote = cl_note, gen = gen)
end

const NOT_COMPUTED = "4/9, 5/9, 6/11, 5/11, 7/11, 4/5, 5/7, 2/7, 1/5 and every other fraction not listed in jump_convention: NO jump here because NOT COMPUTED (no clean numerics in cl-gaps), NOT because the plateau is absent"
const MU_ERR_MEANING = "SYSTEMATIC SENSITIVITY, not a 1-sigma error (the v1 loader docstring says 1 sigma; that does not apply here): at a jump row half the jump sensitivity S_total (quadrature of model spreads, see fractions.csv); at an inserted midpoint only the endpoint energy spreads sigma(De)/h. Informational; the solver ignores it"
const CONDITIONAL = "3/7 and its conjugate/copies 4/7, 10/7, 11/7: CONDITIONAL estimates. Every 3/7 parent sector used is aliased ((6,9) = 2/3 sector with 2Q* = -1, (9,16) = 3/5, (12,23) = 4/7); branch assignment not separable from the aliases; jumps D*Delta_c at these nu carry the aliased-parent spread in S_total (nodes/cl-gaps.md, fractions.csv)"

function main()
    P = provenance()
    commit = P.head
    outdir = joinpath(ROOT, "runs", "cl-gaps", "T-A"); mkpath(outdir)
    sh = Sheets.load(joinpath(ROOT, "data", "samples", "csathy-711", "sheet.toml"))
    n_cm2 = Sheets.input(sh, "electrons.n_per_cm2")
    w_nm = Sheets.input(sh, "structure.well_width_nm")
    matpath = joinpath(ROOT, "data", "materials", "gaas.toml")
    mat = DisScreening.load_materials(matpath)

    G = Dict(fr => gaps_by_width(fr) for fr in LOW)
    # ---------------- per-width table of thermodynamic values (all estimators) ----------------
    open(joinpath(ROOT, "runs", "cl-gaps", "gaps_by_width.csv"), "w") do io
        println(io, "# cl-gaps revision 2 ($(P.gen); repo HEAD $commit + uncommitted cl-gaps working copy). Units E_C(l_inf); w = infinite-square-well width / l_inf; kappa = 0 values; sigma = model spread, not 1 sigma")
        println(io, "# Delta_c central: centred th-gaps triplets (p=1,3) or odd-N estimator (p=2); sigma = extrapolation-model spread")
        println(io, "# other_estimator: the other sphere estimator of the same Delta_c; Delta_c_PH_direct: the particle-hole conjugate's own ED sequence (exactly equal in the thermodynamic limit at kappa=0)")
        println(io, "# dDelta_c_dkappa: first-order LL mixing (pair m<=9 + triples M=3,5,6,7,8; M>=9 omitted), zero-width coefficients")
        println(io, "# Delta_c_dropN0_6: 3/7 without the aliased N0=6 parent (2/3 sector, 2Q* = -1); two sizes, sigma = whole extrapolation distance")
        println(io, "nu,nu_num,w,Delta_c,sigma_ext,nsizes,Nmax,other_estimator,Delta_c_PH_direct,sigma_PH_direct,eps,sigma_eps,eps_PH_from_identity,eps_PH_direct,sigma_eps_PH_direct,dDelta_c_dkappa,sigma_dDelta_c_dkappa,deps_dkappa,Delta_c_dropN0_6,sigma_dropN0_6")
        for fr in LOW, g in G[fr]
            ν = nuof(fr)
            F = g.w == 0 ? (q -> 1.0) : (q -> formfactor(SquareWell(g.w), q))
            ε1 = eps1_exchange(F)
            @printf(io, "%s,%.15g,%g,%.6f,%.6f,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                    fr, ν, g.w, g.Δ.value, g.Δ.sigma, g.Δ.npts, g.Δ.Nmax, g.other_estimator,
                    g.ph === nothing ? NaN : g.ph.gap.value, g.ph === nothing ? NaN : g.ph.gap.sigma,
                    g.eps.value, g.eps.sigma, ph_eps(ν, g.eps.value, ε1),
                    g.ph === nothing ? NaN : g.ph.eps.value, g.ph === nothing ? NaN : g.ph.eps.sigma,
                    g.Δ1.value, g.Δ1.sigma, g.eps1.value,
                    g.drop === nothing ? NaN : g.drop.value, g.drop === nothing ? NaN : g.drop.sigma)
        end
    end

    # ---------------- tables per field ----------------
    fracrows = String[]; comprows = String[]; stepserr = String[]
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
            # LL-mixing SENSITIVITY (prescription H-LL, node "LL mixing"): S_LL = κ·(|r| + σ_r)·Δ_c with
            # r = (dΔ_c/dκ)/Δ_c of 1/3 at this width and σ_r its N-extrapolation spread relative to Δ_c(1/3).
            # 1/3 is the only fraction whose first-order coefficient is converged in N (2/5, 3/7 change
            # sign with N). Not a correction, not a 1σ error.
            g13 = G["1/3"]; w13 = [g.w for g in g13]
            r13, _ = winterp(w13, [g.Δ1.value / g.Δ.value for g in g13], wl)
            σr13, _ = winterp(w13, [g.Δ1.sigma / g.Δ.value for g in g13], wl)
            σLL = κ * (abs(r13) + σr13) * Δ
            # aliased-parent sensitivity (3/7 only): |Δ(drop N0 = 6) − Δ|
            dropv, _ = winterp(ws, [g.drop === nothing ? NaN : g.drop.value for g in gs], wl)
            spread_alias = isfinite(dropv) ? abs(dropv - Δ) : 0.0
            σΔ = sqrt(σext^2 + σi^2 + spread_est^2 + spread_ph^2 + σLL^2 + spread_alias^2)
            σe = ν * sqrt(σeps^2 + σie^2)
            e = ν * ε
            push!(ins, MuInput(ν, e, σe, D * Δ, D * σΔ, fr))
            push!(ins, MuInput(1 - ν, ph_energy(ν, e, ε1), σe, D * Δ, D * σΔ, PARTNER[fr] * " (PH of $fr)"))
            push!(fracrows, @sprintf("%g,%.4f,%.4f,%s,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%d,%.6f,%.6f,%.6f,%.6f,%.6f",
                B, wl, κ, fr, Δ, σΔ, σext, σi, spread_est, spread_ph, κ * s1, r13, σLL, D * Δ, D * σΔ, D, ε, σe / ν,
                σr13, spread_alias, isfinite(dropv) ? dropv : NaN))
        end
        # LLL knots for the input-based slope bound (major 1): 0, fractions, 1 (PH-closed)
        insort = sort(ins; by = f -> f.ν)
        kv = vcat(0.0, [f.ν for f in insort], 1.0)
        ek = vcat(0.0, [f.e for f in insort], ε1)
        Fsq = F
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
                    "kT_EC" => 0.0, "label" => label, "source" => "cl-gaps revision 2 ($(P.gen); repo HEAD $(P.head) + uncommitted cl-gaps working copy)", "B_T" => B,
                    "cl_ed_sphere_revision" => P.clrev, "mu_err_meaning" => MU_ERR_MEANING, "fractions_not_computed" => NOT_COMPUTED, "conditional_fractions" => CONDITIONAL,
                    "variant_meaning" => tag == "central" ? "kappa=0 central; NEGATIVE slopes between fractions (H4-refused on fine grids; at kT>0 H5 needs a monotone T=0 mu, so refused for any grid)" :
                        "central with every fractional jump moved by $(tag == "plus" ? "+" : "-")S_total (systematic sensitivity, not 1 sigma; floored at 0) and integer jumps by their modelled bands",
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
            Jk = vcat(0.0, [max(f.Δμ + sgn * f.σΔμ, 0.0) for f in insort], 0.0)
            Cin, kin = slope_bound(kv, ek, Jk)
            Ctab = DisScreening.weak_convexity(ef)
            hin = h4_threshold(Cin, Fsq); htab = h4_threshold(Ctab, Fsq)
            push!(comprows, @sprintf("%g,%s,%.4f,%.6f,%.6f,%.6f,%.6f,%.4f,%.4f,%.4f,%.4f", B, tag, wl, Cin, kv[kin], Ctab,
                                     Ctab - Cin, hin, htab, hin * s.ℓ_nm, htab * s.ℓ_nm))
            push!(tables, Dict{String,Any}("file" => name, "B_T" => B, "variant" => tag, "w_over_lB" => wl, "kappa" => κ,
                "EZ_EC" => EZ, "hwc_EC" => hwc, "nu_bar" => νbar, "n_rows" => length(νs),
                "max_negative_slope" => Ctab, "min_negative_slope_bound_from_inputs" => Cin,
                "H4_min_grid_spacing_lB_this_table" => htab, "H4_min_grid_spacing_lB_any_table_with_these_inputs" => hin,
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
                    "kT_EC" => 0.0, "source" => "cl-gaps revision 2 ($(P.gen); repo HEAD $(P.head) + uncommitted cl-gaps working copy)", "B_T" => B, "variant" => tag,
                    "cl_ed_sphere_revision" => P.clrev, "fractions_not_computed" => NOT_COMPUTED, "conditional_fractions" => CONDITIONAL,
                    "hypothesis" => "H-steps: compressible regions screen perfectly (mu flat between the jumps; CSG/Efros picture); the jumps are the computed D*Delta_c. Error: energies between fractions not reproduced (e.g. integrated e(1/3) = 0 vs the clean e(1/3) < 0), negative compressibility dropped; strip widths depend on this model. See compressibility.csv",
                    "variant_meaning" => sgn == 0 ? "steps on the central jumps" : "steps on the central jumps moved by $(sgn > 0 ? "+" : "-")S_total (systematic sensitivity, not 1 sigma; floored at 0)",
                    "label" => "cl-gaps T-A csathy-711 B=$(B) T, $(tag) (MODEL H-steps, CSG-type): same jumps as the $(sgn == 0 ? "central" : sgn > 0 ? "plus" : "minus") table, mu flat between them; clean energies between fractions NOT reproduced (negative compressibility dropped)",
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
            # energy error of H-steps at the LLL fractions (common convention μ(0⁺) = 0, e(0) = 0)
            de = [DisScreening.Fprim(ef, f.ν) - f.e for f in insort]
            kmax = argmax(abs.(de))
            # modulo the linear term c·ν (a constant shift of μ; irrelevant at fixed electron number), c from ν = 1
            cl = DisScreening.Fprim(ef, 1.0) - ε1
            dl = [d - cl * f.ν for (d, f) in zip(de, insort)]
            klin = argmax(abs.(dl))
            push!(stepserr, @sprintf("%g,%s,%.6f,%.6f,%s,%.6f,%.6f,%s,%.6f", B, tag, DisScreening.Fprim(ef, 1 / 3) - insort[1].e, insort[1].e,
                                     insort[kmax].label, de[kmax], cl, insort[klin].label, dl[klin]))
            push!(tables, Dict{String,Any}("file" => name, "B_T" => B, "variant" => tag, "w_over_lB" => wl, "kappa" => κ,
                "n_rows" => length(νs), "max_negative_slope" => DisScreening.weak_convexity(ef),
                "max_energy_error_at_fractions_EC_per_flux" => de[kmax],
                "jumps" => [Dict("nu" => j.ν, "Delta_mu" => j.jump) for j in DisScreening.jumps(ef)]))
        end
    end
    open(joinpath(outdir, "fractions.csv"), "w") do io
        println(io, "# cl-gaps per-field fraction inputs, revision 2 ($(P.gen); repo HEAD $(P.head) + uncommitted cl-gaps working copy; cl-ed-sphere code and raw at $(P.clrev)). Delta_c in E_C(l_B at B)")
        println(io, "# sigma_* columns are SYSTEMATIC SENSITIVITIES (model spreads), NOT 1-sigma errors. sigma_total = quadrature of extrapolation spread, w-interpolation, estimator spread, PH-direct spread, LL-mixing sensitivity and (3/7 only) aliased-parent spread")
        println(io, "# sigma_LLmix = kappa*(|LLmix_rel_slope_1_3| + LLmix_rel_slope_spread_1_3)*Delta_c (prescription H-LL, nodes/cl-gaps.md); spread_alias_dropN0_6 = |Delta_c(3/7 without N0=6) - Delta_c|")
        println(io, "# 3/7 (and its conjugate/copies 4/7, 10/7, 11/7) is a CONDITIONAL estimate: every 3/7 parent sector used is aliased (nodes/cl-gaps.md)")
        println(io, "B_T,w_over_lB,kappa,nu,Delta_c,sigma_total,sigma_ext,sigma_winterp,spread_estimator,spread_PH_direct,LLmix_first_order_shift_own_unconverged_for_p_gt_1,LLmix_rel_slope_1_3,sigma_LLmix,Delta_mu,sigma_Delta_mu,D,eps,sigma_eps,LLmix_rel_slope_spread_1_3,spread_alias_dropN0_6,Delta_c_dropN0_6")
        foreach(r -> println(io, r), fracrows)
    end
    open(joinpath(outdir, "compressibility.csv"), "w") do io
        println(io, "# cl-gaps negative compressibility vs dis-screening H4, revision 2 ($(P.gen); repo HEAD $(P.head) + working copy). Units: slopes E_C per unit nu; h in l_B(B) and nm")
        println(io, "# C_inputs: input-based lower bound max_k 2(J_k + m_L - m_R)/(h_L + h_R) on -dmu/dnu for ANY table with these energies e(nu_k) and jumps J_k (src/cl-gaps/cl-gaps.jl slope_bound); nu_at = knot attaining it")
        println(io, "# C_table: max(-dmu/dnu) of the delivered table (depends on H-split and the midpoint construction); h_min_*: smallest even-square-grid spacing with F(q_max)/q_max > C, q_max = pi*sqrt(2)/h, square-well F (H4)")
        println(io, "# at kT > 0 dis-screening H5 additionally needs a monotone T=0 mu: every table with C > 0 is refused there on ANY grid")
        println(io, "B_T,variant,w_over_lB,C_inputs,nu_at,C_table,C_table_minus_C_inputs,h_min_lB_inputs,h_min_lB_table,h_min_nm_inputs,h_min_nm_table")
        foreach(r -> println(io, r), comprows)
    end
    open(joinpath(outdir, "steps_energy_error.csv"), "w") do io
        println(io, "# cl-gaps H-steps energy error (revision 2). e = integral of mu from 0 (mu(0+) = 0), E_C per flux quantum")
        println(io, "# *_modulo_linear: after removing c*nu with c = e_steps(1) - e(1) (a constant shift of mu, irrelevant at fixed electron number)")
        println(io, "B_T,variant,e_steps_minus_e_at_1_3,e_clean_1_3,worst_fraction,worst_error,c_linear,worst_fraction_modulo_linear,worst_error_modulo_linear")
        foreach(r -> println(io, r), stepserr)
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
    side = Dict{String,Any}("node" => "cl-gaps", "revision" => 2, "repo_head" => P.head, "date" => string(now()),
        "code" => P.code, "code_sha256" => P.codesha,
        "generator" => P.gen * " (uncommitted at build time; the orchestrator's commit after this build holds this exact file: compare sha256)",
        "cl_ed_sphere_revision" => P.clrev, "cl_ed_sphere_tracked_and_clean" => P.clclean, "cl_ed_sphere_note" => P.clnote,
        "uncertainty_meaning" => "every sigma/band/mu_err in these outputs is a SYSTEMATIC SENSITIVITY (model spread), not a 1-sigma error",
        "fractions_not_computed" => NOT_COMPUTED,
        "sample" => "csathy-711", "n_per_cm2" => n_cm2, "well_width_nm" => w_nm,
        "materials" => Dict("m_star" => mat.m_star, "epsilon_r" => mat.epsilon_r, "g_star" => mat.g_star),
        "inputs" => inputs,
        "note" => "revision 2 after round-1 review; see nodes/cl-gaps.md 'Changes after round 1'",
        "tables" => tables)
    open(io -> TOML.print(io, side), joinpath(outdir, "sidecar.toml"), "w")
    outdir
end

if abspath(PROGRAM_FILE) == @__FILE__
    println(main())
end
