# int-first-trace tests: bin/light -- julia --project=. test/int-first-trace/runtests.jl
# Julia part (screening stage) then the Python transport tests (pytest), which also consume the
# whole-chain clean-limit maps written here.
include(joinpath(@__DIR__, "..", "..", "src", "int-first-trace", "int-first-trace.jl"))
using .IntFirstTrace
const IFT = IntFirstTrace
const DS = IFT.DS
using Test, QuadGK, Printf

const ROOT = IFT.ROOT

@testset "int-first-trace" begin
    @testset "square-well form factor vs quadrature" begin
        ρ(z) = 2sin(π * z)^2
        for x in (0.05, 0.3, 1.0, 4.27, 12.0, 40.0)
            F = quadgk(z -> 2 * quadgk(zp -> ρ(z) * ρ(zp) * exp(-x * (z - zp)), 0, z; rtol=1e-12)[1], 0, 1; rtol=1e-11)[1]
            @test IFT.sqwell_ff(x) ≈ F rtol = 1e-9
        end
        @test IFT.sqwell_ff(0.0) == 1.0
        # small-x branch: F = 1 − x⟨|z−z'|⟩/w, ⟨|z−z'|⟩/w by quadrature
        m1 = quadgk(z -> 2 * quadgk(zp -> ρ(z) * ρ(zp) * (z - zp), 0, z; rtol=1e-12)[1], 0, 1; rtol=1e-11)[1]
        @test m1 ≈ 1 / 3 - 5 / (4π^2) rtol = 1e-9
        @test IFT.sqwell_ff(5e-5) ≈ 1 - 5e-5 * m1 rtol = 1e-9
    end

    @testset "cl-gaps tables and B interpolation (LC0)" begin
        for v in ("steps", "steps_plus", "steps_minus")
            ef, info = IFT.table_at(5.0, v)
            @test info["weights"] == [1.0]
            e0, _ = IFT.table_at(4.5, v); e1, _ = IFT.table_at(5.0, v)
            em, _ = IFT.table_at(4.75, v)
            @test em.ν == e0.ν
            J0 = DS.jumps(e0); J1 = DS.jumps(e1); Jm = DS.jumps(em)
            @test length(Jm) == length(J0)
            for k in eachindex(Jm)
                @test Jm[k].jump ≈ (J0[k].jump + J1[k].jump) / 2 rtol = 1e-12
            end
            @test DS.weak_convexity(em) == 0.0          # steps tables are convex (admissible on any grid)
        end
        @test_throws ErrorException IFT.table_at(1.9, "steps")
        @test_throws ErrorException IFT.table_at(8.2, "steps")
    end

    @testset "whole-chain clean limits: V = 0" begin
        mat = DS.load_materials(joinpath(ROOT, "data/materials/gaas.toml"))
        n = 1.01e11
        N = 32
        U = zeros(N, N)
        # field at which ν̄ = 2/3 exactly: ν = n h/(eB)
        Bp = n * 1e4 * 2π * DS.HBAR / DS.E_CHARGE / (2 / 3)
        r, g, s, ef, info, ν̄ = IFT.screen(U, 4000.0, Bp, n, mat, 49.0; variant="steps", tol=1e-9)
        @test ν̄ ≈ 2 / 3 rtol = 1e-12
        @test maximum(abs.(r.ν .- 2 / 3)) < 1e-9
        @test DS.jump_at(ef, 2 / 3; atol=1e-9).jump > 0.1
        # unpinned uniform filling: no disorder ⇒ ν ≡ ν̄ (translation invariance)
        Bd = 5.0
        rd, _, _, _, _, ν̄d = IFT.screen(U, 4000.0, Bd, n, mat, 49.0; variant="steps", tol=1e-9)
        @test maximum(abs.(rd.ν .- ν̄d)) < 1e-9
        d = joinpath(ROOT, "scratch/int-first-trace/test"); mkpath(d)
        IFT.write_npy(joinpath(d, "clean_plateau.npy"), r.ν)
        IFT.write_npy(joinpath(d, "clean_drude.npy"), rd.ν)
        open(joinpath(d, "meta.txt"), "w") do io
            println(io, "nu_k=", 2 / 3); println(io, "nu_bar_drude=", ν̄d)
        end
        # weak disorder at ν̄ = 2/3: the pinned set still percolates (> 90 % of cells pinned)
        Ud = DS.read_npy(joinpath(ROOT, "runs/int-first-trace/potential/U_bg1.00_meV.npy"))[1:8:end, 1:8:end] .* 0.05
        rw, _, _, efw, _, _ = IFT.screen(Ud, 4000.0, Bp, n, mat, 49.0; variant="steps", tol=1e-8)
        @test count(x -> abs(x - 2 / 3) < 2e-8, rw.ν) / length(rw.ν) > 0.9
    end

    @testset "npy writer round trip" begin
        A = reshape(collect(1.0:12.0), 3, 4)
        p = joinpath(ROOT, "scratch/int-first-trace/test/rt.npy"); mkpath(dirname(p))
        IFT.write_npy(p, A)
        @test DS.read_npy(p) == A
    end
end

@testset "python transport tests" begin
    py = joinpath(ROOT, ".venv/bin/python")
    ok = success(pipeline(`$py -m pytest -q $(joinpath(@__DIR__, "test_chain.py"))`; stdout=stdout, stderr=stderr))
    @test ok
end
