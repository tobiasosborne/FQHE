# Julia-side tests of node gt-sheets (the Python suite test_sheets.py also cross-checks Sheets.jl against sheets.py on all four sheets).
# Run: bin/light -- julia --project=. test/gt-sheets/runtests.jl
using Test, TOML
include(joinpath(@__DIR__, "..", "..", "src", "gt-sheets", "Sheets.jl"))
using .Sheets

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const SAMPLES = ["csathy-711", "chung-2021-n1.0", "pan-2003-n1.0", "nakamura-2020"]
path(s) = joinpath(ROOT, "data", "samples", s, "sheet.toml")
const SH = Dict(s => Sheets.load(path(s)) for s in SAMPLES)

function refuses(f)
    raw = TOML.parsefile(path("chung-2021-n1.0")); f(raw)
    tmp = tempname() * ".toml"
    open(tmp, "w") do io; TOML.print(io, raw); end
    try Sheets.load(tmp); return false catch e; e isa SheetError || rethrow(); return true finally rm(tmp; force = true) end
end

@testset "gt-sheets Julia reader" begin
    @testset "four sheets parse; stated values and SI" begin
        for s in SAMPLES; @test SH[s].identity["name"] == s; @test !isempty(SH[s].inputs); @test !isempty(SH[s].hypotheses); end
        @test Sheets.input(SH["csathy-711"], "electrons.n_per_cm2") == 1.01e11
        @test Sheets.input_si(SH["csathy-711"], "electrons.n_per_cm2") ≈ 1.01e15
        @test Sheets.input_si(SH["csathy-711"], "measurement.temperature_mK") ≈ 7.6e-3
        @test Sheets.input_si(SH["chung-2021-n1.0"], "structure.growth_substrate_temperature_C") ≈ 913.15
        @test Sheets.input_si(SH["chung-2021-n1.0"], "measurement.piece_size_mm") ≈ [4e-3, 4e-3]
    end
    @testset "unknown inputs are never filled; modelled never returned as input" begin
        for s in SAMPLES
            for need in ("structure.donor_sheet_density_per_cm2", "structure.background_impurity_density_per_cm3")
                @test_throws NotStated Sheets.input(SH[s], need)
                @test Sheets.get_si(SH[s], need) === nothing
            end
            for h in keys(SH[s].hypotheses)
                @test_throws SheetError Sheets.input(SH[s], "modelled.$h")
                @test Sheets.hypothesis(SH[s], h).is_modelled
            end
        end
        @test_throws NotStated Sheets.input(SH["nakamura-2020"], "electrons.n_per_cm2")
        @test Sheets.hypothesis(SH["nakamura-2020"], "H_density").value == 0.7e11
    end
    @testset "calculated values re-evaluated" begin
        c = SH["chung-2021-n1.0"]; n = SH["nakamura-2020"]
        @test Sheets.calculated(c, "barrier_thickness_sum_nm").value ≈ 256.0
        @test Sheets.calculated(c, "donor_layer_centre_from_well_edge_nm").value ≈ 259.395
        @test Sheets.calculated(n, "delta_plane_to_primary_well_edge_nm").value == 87.0
        @test Sheets.calculated(n, "screening_well_setback_centre_to_centre_nm").value == 48.5
        @test Sheets.input(n, "structure.screening_well_setback_centre_to_centre_nm") == 48.0
    end
    @testset "hypotheses: names, checks, fills only unstated inputs" begin
        for s in SAMPLES, (name, h) in SH[s].hypotheses
            @test startswith(name, "H_")
            @test all(k -> haskey(h.check, k) && !isempty(h.check[k]), ("method", "against", "status", "result"))
            @test !isempty(h.basis) && !isempty(h.error) && !isempty(h.reasoning)
            @test all(p -> p in SH[s].not_stated || p == "structure.layers", h.fills)
        end
    end
    @testset "schema refuses violations" begin
        @test !refuses(raw -> nothing)
        @test refuses(raw -> raw["inputs"]["structure"]["barrier_thickness_sum_nm"] = Dict("value" => 256.0, "source" => "C21-SI Fig. S3"))
        @test refuses(raw -> raw["inputs"]["structure"]["donor_sheet_density_per_cm2"] = Dict("value" => 1e11, "source" => "H_donor_sheet"))
        @test refuses(raw -> raw["inputs"]["electrons"]["quantum_lifetime_ps"] = "n/a")
        @test refuses(raw -> delete!(raw["inputs"]["electrons"], "quantum_lifetime_ps"))
        @test refuses(raw -> raw["modelled"]["H_donor_sheet"]["fills"] = ["electrons.n_per_cm2"])
        @test refuses(raw -> delete!(raw["modelled"]["H_donor_sheet"], "check"))
        @test refuses(raw -> raw["calculated"]["barrier_thickness_sum_nm"]["value"] = 257.0)
        @test refuses(raw -> raw["schema"]["version"] = 2)
    end
end
