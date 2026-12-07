# cl-gaps tests: exact identities first, then format round trip, then ground-truth (verified rows only).
# run: bin/light -- julia --project=. test/cl-gaps/runtests.jl
using Test, LinearAlgebra, CSV, DataFrames
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "src", "cl-gaps", "analyse.jl"))      # ClGaps, thermo, rows_for, FRAC
include(joinpath(ROOT, "src", "cl-gaps", "run_ed.jl"))       # ClEdSphere, llmix_sphere, load_llmix, triplets
include(joinpath(ROOT, "src", "dis-screening", "dis-screening.jl")); using .DisScreening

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
