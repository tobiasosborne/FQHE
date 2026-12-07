# cl-gaps tests: exact identities first, then format round trip, then ground-truth (verified rows only).
# run: bin/light -- julia --project=. test/cl-gaps/runtests.jl
using Test, LinearAlgebra, CSV, DataFrames, TOML, SHA, Printf
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "src", "cl-gaps", "analyse.jl"))      # ClGaps, thermo, rows_for, FRAC
include(joinpath(ROOT, "src", "cl-gaps", "run_ed.jl"))       # ClEdSphere, llmix_sphere, load_llmix, triplets
include(joinpath(ROOT, "src", "dis-screening", "dis-screening.jl")); using .DisScreening
row_file(B, t) = @sprintf("mu_B%.2fT_%s.csv", B, t)

@testset "cl-gaps" begin

@testset "1 exact finite-size particle-hole identity (sphere, LLL, two-body)" begin
    # E_int(N) − E_int(N_orb − N) = E_full·(2N − N_orb)/N_orb at the same flux; E_int = E − E_bg, E_bg = −N²/(2√Q)
    r13 = Dict((r.N, r.F) => r for r in read_cled_raw(joinpath(RAW, RAWFILE["1/3"]); p = 1, S = 3, D = 3))
    r23 = Dict((r.N, r.F) => r for r in read_cled_raw(joinpath(RAW, RAWFILE["2/3"]); p = 2, S = 0, D = 3))
    nchk = 0
    for ((N, F), r) in r23
        Nh = F + 1 - N
        haskey(r13, (Nh, F)) || continue
        Q = F / 2
        V = pseudopotentials(F)
        Efull = sector_spectrum(SphereProblem(F + 1, F, V); nev = 1).energies[1] + (F + 1)^2 / (2sqrt(Q))
        Eint(E, n) = E + n^2 / (2sqrt(Q))
        lhs = Eint(r.E, N) - Eint(r13[(Nh, F)].E, Nh)
        @test lhs ≈ Efull * (N - Nh) / (F + 1) atol = 1e-9
        nchk += 1
    end
    @test nchk ≥ 6
end

@testset "2 exchange integrals (zero width, analytic)" begin
    one_ = q -> 1.0
    @test Xnn(0, 0, one_) ≈ sqrt(π / 2) rtol = 1e-10
    @test Xnn(0, 1, one_) ≈ sqrt(π / 2) / 2 rtol = 1e-10
    @test Xnn(1, 1, one_) ≈ 3sqrt(π / 2) / 4 rtol = 1e-10
    @test eps1_exchange(one_) ≈ -sqrt(π / 8) rtol = 1e-10
    # thickness lowers exchange monotonically
    xs = [Xnn(0, 0, q -> formfactor(SquareWell(w), q)) for w in (1.0, 3.0, 5.0)]
    @test issorted(xs; rev = true) && xs[1] < sqrt(π / 2)
end

@testset "3 extrapolation model set" begin
    N = [4, 5, 6, 7, 8, 9]
    y = 0.1 .+ 0.3 ./ N .- 0.2 ./ N .^ 2
    x = extrapolate(N, y)
    @test x.value ≈ 0.1 atol = 1e-12
    @test x.sigma > 0                       # linear alternatives disagree with curved data
    yl = 0.1 .+ 0.3 ./ N
    @test extrapolate(N, yl).sigma < 1e-12  # all models agree on exactly linear data
    @test extrapolate([6, 9], [0.08, 0.07]).sigma ≈ abs(extrapolate([6, 9], [0.08, 0.07]).value - 0.07)
end

@testset "4 μ-table construction: Δ_μ = D·Δ_c, integrals, PH antisymmetry" begin
    ε1 = -sqrt(π / 8)
    # synthetic PH-closed input (not physics; tests bookkeeping only)
    base = [(1 / 3, -0.41, 3, 0.10), (2 / 5, -0.433, 5, 0.05), (3 / 7, -0.442, 7, 0.035)]
    ins = MuInput[]
    for (ν, ε, D, Δc) in base
        e = ν * ε
        push!(ins, MuInput(ν, e, 1e-4, D * Δc, 0.0, "a"))
        push!(ins, MuInput(1 - ν, ph_energy(ν, e, ε1), 1e-4, D * Δc, 0.0, "b"))
    end
    EZ, hwc = 0.01, 1.2
    X00 = sqrt(π / 2); X01 = X00 / 2; X11 = 3X00 / 4
    rows = build_mu_table(ins; ε1, EZ, hwc, X01, X11, σΔ1 = 0.0, σΔ2 = 0.0)
    νs, μs, _ = mu_rows_to_ef(rows)
    ef = DisScreening.EnergyFunction(νs, μs; label = "test")
    for (ν, ε, D, Δc) in base, νf in (ν, 1 - ν)
        j = DisScreening.jump_at(ef, νf; atol = 1e-12)
        @test j.jump ≈ D * Δc atol = 1e-12
    end
    # ∫μ dν between consecutive fractions equals e(b) − e(a) exactly
    fr = sort(ins; by = f -> f.ν)
    Fp(ν) = DisScreening.Fprim(ef, ν)
    @test Fp(1 / 3) - Fp(0.0) ≈ fr[1].e atol = 1e-12
    for k in 1:length(fr)-1
        (fr[k].ν < 0.5 < fr[k+1].ν) && continue
        @test Fp(fr[k+1].ν) - Fp(fr[k].ν) ≈ fr[k+1].e - fr[k].e atol = 1e-12
    end
    @test Fp(1.0) - Fp(fr[end].ν) ≈ ε1 - fr[end].e atol = 1e-12
    @test DisScreening.mu(ef, 0.5) ≈ ε1 atol = 1e-12
    # μ(1−ν) = 2ε1 − μ(ν) at every LLL breakpoint (left/right limits swap)
    for k in eachindex(ef.ν)
        ν = ef.ν[k]; 0 < ν < 1 || continue
        k2 = findfirst(x -> abs(x - (1 - ν)) < 1e-12, ef.ν)
        @test ef.μL[k] ≈ 2ε1 - ef.μR[k2] atol = 1e-12
    end
    @test DisScreening.jump_at(ef, 1.0).jump ≈ X00 + EZ atol = 1e-12
    @test DisScreening.jump_at(ef, 2.0).jump ≈ hwc - EZ + X00 - X01 atol = 1e-12
    # minority-spin copy: μ(1+ν) − μ(1+ν') = μ(ν) − μ(ν') for ν, ν' in (0,1)
    @test DisScreening.mu(ef, 1.37) - DisScreening.mu(ef, 1.2) ≈ DisScreening.mu(ef, 0.37) - DisScreening.mu(ef, 0.2) atol = 1e-12
end

@testset "5 thermodynamic PH consistency at zero width (cl-ed-sphere raw)" begin
    t13 = thermo("1/3", 0.0); t23 = thermo("2/3", 0.0)
    ε1 = -sqrt(π / 8)
    @test abs(ph_eps(1 / 3, t13.eps.value, ε1) - t23.eps.value) ≤ t13.eps.sigma + t23.eps.sigma
    @test abs(t13.gap.value - t23.gap.value) ≤ 2 * hypot(t13.gap.sigma, t23.gap.sigma)
    # at every computed width: ε(1−ν) from the PH identity vs the conjugate's own ED sequence
    f = joinpath(ROOT, "runs", "cl-gaps", "gaps_by_width.csv")
    if isfile(f)
        g = CSV.read(f, DataFrame; comment = "#")
        for r in eachrow(g)
            isfinite(r.eps_PH_direct) || continue
            @test abs(r.eps_PH_from_identity - r.eps_PH_direct) ≤ 2 * (r.sigma_eps * r.nu_num / (1 - r.nu_num) + r.sigma_eps_PH_direct)
        end
    end
end

@testset "6 driver reproduces cl-ed-sphere raw (w = 0) and LL-mixing first-order check" begin
    f = joinpath(ROOT, "runs", "cl-gaps", "ed", "ed_nu1_3_w0.0.csv")
    if isfile(f)
        mine = Dict((r.N, r.F) => r for r in read_ed(f))
        raw = read_cled_raw(joinpath(RAW, RAWFILE["1/3"]); p = 1, S = 3, D = 3)
        n = 0
        for r in raw
            haskey(mine, (r.N, r.F)) || continue
            @test mine[(r.N, r.F)].E ≈ r.E atol = 1e-9
            n += 1
        end
        @test n ≥ 12
        # the tracked cl-ed-sphere code (revision in the sidecar) reproduces stored finite-width rows (spot check)
        for (fr, w, role, N, F) in (("1/3", 4.0, :C, 7, 18), ("2/5", 5.5, :P, 9, 18), ("3/7", 2.5, :H, 8, 14))
            st = Dict(r.role => r for r in read_ed(joinpath(ROOT, "runs", "cl-gaps", "ed", "ed_nu$(replace(fr, "/" => "_"))_w$(w).csv")) if (r.N, r.F) == (N, F))
            r = st[role]
            prof = SquareWell(w * sqrt(F * Float64(r.nu) / N))
            E = sector_spectrum(SphereProblem(N, F, pseudopotentials(F; n = 0, profile = prof)); nev = 1).energies[1]
            @test E ≈ r.E atol = 1e-9
        end
    else
        @info "runs/cl-gaps/ed not present; skipping driver reproduction"
    end
    # N = 3 Laughlin at 2Q = 6 is exactly the M = 9 three-body state: the non-degenerate triples
    # M ≤ 8 vanish, so d1 = pair part = 3 × (xv-llmix-ed plane-mapped pair ground slope per particle)
    D, W, deg = load_llmix()
    @test deg == [9]
    V = pseudopotentials(6)
    sp = sector_spectrum(SphereProblem(3, 6, V); nev = 1, keepvecs = true)
    ψ = sp.vectors[1]
    dV, V3 = llmix_sphere(6, D, W)
    p1 = SphereProblem(3, 6, dV; V3 = V3)
    H1 = hamiltonian(p1, 0); y = similar(ψ); mul!(y, H1, ψ)
    d1 = dot(ψ, y) - p1.ebg
    ps = CSV.read(joinpath(ROOT, "runs", "xv-llmix-ed", "perturbative-slopes.csv"), DataFrame)
    row = ps[(ps.filling .== "1/3") .& (ps.coefficients .== "plane_mapped"), :][1, :]
    @test d1 ≈ 3 * row.pair_ground_slope atol = 1e-9
end

@testset "7 energy-function tables: strict round trip, jumps = D·Δ_c, ±σ ordering" begin
    dir = joinpath(ROOT, "runs", "cl-gaps", "T-A")
    if isdir(dir)
        fr = CSV.read(joinpath(dir, "fractions.csv"), DataFrame; comment = "#")
        files = filter(f -> endswith(f, ".csv") && startswith(f, "mu_"), readdir(dir))
        @test length(files) ≥ 3
        for f in files
            ef, meta = DisScreening.load_energy_function(joinpath(dir, f); strict = true)
            @test meta["format"] == "dis-screening energy-function v1"
            @test haskey(meta, "jump_convention") && haskey(meta, "B_T")
            # revision 2 provenance and labelling (round-1 majors 2 and 4; advisor: missing = not computed)
            @test haskey(meta, "cl_ed_sphere_revision") && occursin("revision 2", meta["source"])
            @test occursin("NOT COMPUTED", meta["fractions_not_computed"])
            if !startswith(meta["variant"], "steps")
                @test occursin("not a 1-sigma", meta["mu_err_meaning"])
            else
                @test startswith(meta["hypothesis"], "H-steps")
            end
            B = meta["B_T"]
            if startswith(meta["variant"], "steps")
                @test DisScreening.weak_convexity(ef) == 0          # convex: H4-safe on any grid
            end
            if meta["variant"] in ("central", "steps")
                for r in eachrow(fr[fr.B_T .== B, :])
                    ν = (a = parse.(Int, split(r.nu, "/")); a[1] / a[2])
                    for νf in (ν, 1 - ν)
                        @test DisScreening.jump_at(ef, νf; atol = 1e-12).jump ≈ r.Delta_mu atol = 1e-6   # fractions.csv prints 6 decimals
                    end
                end
            end
        end
        for B in unique(fr.B_T)
            ld(t) = DisScreening.load_energy_function(joinpath(dir, "mu_B" * string(round(B, digits = 2)) * (round(B, digits = 2) == round(B, digits = 1) ? "0" : "") * "T_$(t).csv"))[1]
            js = [DisScreening.jump_at(ld(t), 1 / 3; atol = 1e-12).jump for t in ("minus", "central", "plus")]
            @test js[1] ≤ js[2] ≤ js[3]
        end
    else
        @info "no tables yet"
    end
end

@testset "9 input-based slope bound (exact construction) and delivered tables" begin
    # μ with slope exactly −C on both neighbours of a jump J attains the bound: C ≥ 2(J + m_L − m_R)/(h_L + h_R)
    C = 3.7; J = 0.4; x = [0.0, 0.3, 0.5]; μ0 = -0.2
    μL = μ0 - C * 0.3                       # left interval: μ = μ0 − Cν, left limit at 0.3
    μR = μL + J                             # right interval: μ = μR − C(ν − 0.3)
    e = [0.0, μ0 * 0.3 - C * 0.3^2 / 2, 0.0]
    e[3] = e[2] + μR * 0.2 - C * 0.2^2 / 2
    @test slope_bound(x, e, [0.0, J, 0.0])[1] ≈ C atol = 1e-12
    # any table: bound ≤ its own max negative slope; recomputed from fractions.csv and the delivered tables
    dir = joinpath(ROOT, "runs", "cl-gaps", "T-A")
    fr = CSV.read(joinpath(dir, "fractions.csv"), DataFrame; comment = "#")
    cp_ = CSV.read(joinpath(dir, "compressibility.csv"), DataFrame; comment = "#")
    for B in unique(fr.B_T)
        rs = fr[fr.B_T .== B, :]
        F = q -> formfactor(SquareWell(rs.w_over_lB[1]), q)
        ε1 = eps1_exchange(F)
        νs = [(a = parse.(Int, split(n, "/")); a[1] / a[2]) for n in rs.nu]
        es = νs .* rs.eps
        kv = vcat(0.0, νs, reverse(1 .- νs), 1.0)
        ek = vcat(0.0, es, reverse([ph_energy(ν, e, ε1) for (ν, e) in zip(νs, es)]), ε1)
        Jk = vcat(0.0, rs.Delta_mu, reverse(rs.Delta_mu), 0.0)
        Cin = slope_bound(kv, ek, Jk)[1]
        row = cp_[(cp_.B_T .== B) .& (cp_.variant .== "central"), :][1, :]
        @test Cin ≈ row.C_inputs rtol = 1e-4          # fractions.csv prints 6 decimals
        ef, _ = DisScreening.load_energy_function(joinpath(dir, row_file(B, "central")); strict = true)
        @test DisScreening.weak_convexity(ef) ≈ row.C_table atol = 1e-5
        @test Cin ≤ row.C_table
        @test h4_wmin_formula(row.h_min_lB_table, F) ≈ row.C_table rtol = 1e-4
    end
end

@testset "10 H4 threshold against the dis-screening solver's own guard (6 T, central)" begin
    dir = joinpath(ROOT, "runs", "cl-gaps", "T-A")
    cp_ = CSV.read(joinpath(dir, "compressibility.csv"), DataFrame; comment = "#")
    row = cp_[(cp_.B_T .== 6.0) .& (cp_.variant .== "central"), :][1, :]
    ef, _ = DisScreening.load_energy_function(joinpath(dir, row_file(6.0, "central")); strict = true)
    F = q -> formfactor(SquareWell(row.w_over_lB), q)
    ok(h) = try
        DisScreening.setup(DisScreening.Grid(16, 16, 16h, 16h), zeros(16, 16), ef; formfactor = F); true
    catch e
        occursin("H4", sprint(showerror, e)) || rethrow(); false
    end
    @test ok(1.01 * row.h_min_lB_table)
    @test !ok(0.99 * row.h_min_lB_table)
    efs, _ = DisScreening.load_energy_function(joinpath(dir, row_file(6.0, "steps")); strict = true)
    @test DisScreening.weak_convexity(efs) == 0
end

@testset "11 LL-mixing sensitivity follows the stated prescription H-LL" begin
    fr = CSV.read(joinpath(ROOT, "runs", "cl-gaps", "T-A", "fractions.csv"), DataFrame; comment = "#")
    for r in eachrow(fr)
        @test r.sigma_LLmix ≈ r.kappa * (abs(r.LLmix_rel_slope_1_3) + r.LLmix_rel_slope_spread_1_3) * r.Delta_c atol = 2e-6
        parts = [r.sigma_ext, r.sigma_winterp, r.spread_estimator, r.spread_PH_direct, r.sigma_LLmix, r.spread_alias_dropN0_6]
        @test r.sigma_total ≈ sqrt(sum(abs2, parts)) atol = 3e-6
        @test (r.nu == "3/7") == (r.spread_alias_dropN0_6 > 0)
    end
end

@testset "12 aliased 3/7 sectors (exact identities) and CF quantum numbers" begin
    # (6,9) is the 2/3 parent; (9,16) the 3/5 parent; (12,23) the 4/7 parent: identical sector energies at w = 0
    r37 = Dict((r.N, r.F) => r for r in rows_for("3/7", 0.0) if r.role == :C)
    r23 = Dict((r.N, r.F) => r for r in rows_for("2/3", 0.0) if r.role == :C)
    r35 = Dict((r.N, r.F) => r for r in rows_for("3/5", 0.0) if r.role == :C)
    r47 = Dict((r.N, r.F) => r for r in rows_for("4/7", 0.0) if r.role == :C)
    @test r37[(6, 9)].E ≈ r23[(6, 9)].E atol = 1e-9
    @test r37[(9, 16)].E ≈ r35[(9, 16)].E atol = 1e-9
    @test r37[(12, 23)].E ≈ r47[(12, 23)].E atol = 1e-9
    @test ALIAS_NMIN["3/7"] == 9 && twoQstar(6, 9) == -1 && twoQstar(9, 16) == 0
    # CF prediction for the forward 3-Λ-level state: qh at L = l_2 = Q*+2, qp at L = l_3 = Q*+3 (own 2Q*), every width
    for w in (0.0, 2.5, 4.0, 5.5), r in rows_for("3/7", w)
        r.role == :C && (@test r.L == 0; continue)
        Qs = twoQstar(r.N, r.F) / 2
        @test r.L ≈ (r.role == :H ? Qs + 2 : Qs + 3)
    end
    # drop-N0=6 sensitivity recorded at every width
    ta = CSV.read(joinpath(ROOT, "runs", "cl-gaps", "thermo_alt.csv"), DataFrame; comment = "#")
    d = ta[ta.estimator .== "dropN0_6", :]
    @test nrow(d) == 4
    @test d[d.w .== 0, :Delta_c][1] ≈ thermo("3/7", 0.0; nmin = 9).gap.value atol = 1e-6
end

@testset "13 provenance: sidecar code hashes and cl-ed-sphere revision" begin
    side = TOML.parsefile(joinpath(ROOT, "runs", "cl-gaps", "T-A", "sidecar.toml"))
    for (f, h) in side["code_sha256"]
        @test bytes2hex(open(sha256, joinpath(ROOT, f))) == h
    end
    @test side["cl_ed_sphere_tracked_and_clean"] == true
    for item in side["inputs"]
        f, h = split(item, " sha256=")
        @test bytes2hex(open(sha256, joinpath(ROOT, f))) == h
    end
end

@testset "8 ground truth (verified rows only; never fed back)" begin
    gt = CSV.read(joinpath(ROOT, "ground-truth", "gaps-thermodynamic.csv"), DataFrame)
    for (id, fr) in (("GT003", "1/3"), ("GT007", "2/5"), ("GT009", "3/7"))
        r = gt[gt.id .== id, :][1, :]
        @test !occursin("UNVERIFIED", string(r.notes)) && !occursin("UNVERIFIED", string(r.source))
        # our zero-width central estimate (the estimator build_tables uses) within 2σ of the literature value
        p, S, D = FRAC[fr]
        sq = sequences(rows_for(fr, 0.0); p, S, D)
        x = if p == 2
            a = filter(a -> a.N0 ≥ 5, sq.alt); extrapolate([t.N0 for t in a], [t.δ for t in a])
        else
            thermo(fr, 0.0).gap
        end
        @info "ground truth $id ν=$fr: ours $(round(x.value, digits = 5)) ± $(round(x.sigma, digits = 5)), literature $(r.value)"
        @test abs(x.value - r.value) ≤ 2x.sigma
    end
end

end
