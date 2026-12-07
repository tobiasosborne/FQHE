# Julia reader of frozen sample models (node sample-model, revised after round 1).  Reads tracked files only:
# runs/sample-model/*/*.json and sidecar.toml, test/sample-model/fixtures/*.json (the refusal fixtures shared with the Python suite).
# The physics check of a calibrated model runs the Python reference reader (src/sample-model/verify.py) once per hash.
#   bin/light -- julia --project=. test/sample-model/runtests.jl
using Test, SHA, TOML, JSON3
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "src/sample-model/SampleModel.jl"))
using .SampleModel

const RUNS = joinpath(ROOT, "runs/sample-model")
const CAL = joinpath(RUNS, "csathy-711", "central-born-calibrated.json")
const FIX = joinpath(@__DIR__, "fixtures")

function refused(f, pat)
    err = try
        f(); nothing
    catch e
        e
    end
    ok = err isa FrozenModelError && occursin(pat, err.msg)
    ok || @info "refusal" pat err
    return ok
end
function rehashed(raw::String, edit)
    m = match(SampleModel.HEADER, raw)
    nb = edit(raw[ncodeunits(m.match)+1:end-3])
    return SampleModel._header(bytes2hex(sha256(nb))) * nb * "\n}\n"
end
load_text(s) = SampleModel._from_text(s, "test")

@testset "sample-model Julia reader" begin
    @testset "shipped files: same hashes and values as the Python writer" begin
        for sample in ("csathy-711", "chung-2021-n1.0", "nakamura-2020")
            side = TOML.parsefile(joinpath(RUNS, sample, "sidecar.toml"))
            for (label, rec) in side["models"]
                m = load_sample_model(joinpath(RUNS, sample, rec["file"]))
                @test m.sha256 == rec["sha256"]
                @test m.body["model"]["background_state"] == rec["background_state"]
                if haskey(rec, "n_bg_GaAs_per_m3")
                    @test quantity(m, "n_bg_GaAs_per_m3") == rec["n_bg_GaAs_per_m3"]
                    @test quantity(m, "n_bg_AlGaAs_per_m3") == rec["n_bg_AlGaAs_per_m3"]
                end
                @test SampleModel.canonical(m.body) * "" == m.raw[ncodeunits(SampleModel._header(m.sha256))+1:end-3]   # canonical form re-made in Julia
            end
        end
        m = load_sample_model(CAL)
        @test quantity(m, "well_width_m") == 4.9e-8
        @test quantity(m, "n_e_per_m2") == 1.01e15
        @test quantity(m, "mu_B0_m2_per_Vs") == 3500.0
        @test m.body["calibration"]["fitted_to"] == "mu_B0_m2_per_Vs"
        @test m.body["model"]["mechanisms"] == ["remote", "background"]
        @test materials(m) == (m_star=0.067, epsilon_r=12.35, g_star=-0.44, source="sample-model $(m.sha256)")
        p = load_sample_model(joinpath(RUNS, "csathy-711", "central-pending.json"))
        @test m.body["lineage"]["parent_body"] == p.raw[ncodeunits(SampleModel._header(p.sha256))+1:end-3]
        n = load_sample_model(joinpath(RUNS, "nakamura-2020", "central-declared-bg.json"))
        @test quantity(n, "n_e_per_m2") == 7.0e14 && n.body["quantities"]["n_e_per_m2"]["hypothesis"] == "H_density"
        @test quantity(n, "temperature_K") == 0.022 && n.body["model"]["well_structure"]["hypothesis"] == "H_screening_wells_empty"
        @test SampleModel.unit_of_key("roughness_coupling_J_per_m") == "J m^-1"
    end

    @testset "round 1 major 2: immutable state (the reviewer's probe)" begin
        m = load_sample_model(CAL)
        b = m.body
        b["quantities"]["n_d_total_per_m2"]["value"] = 3.0e15             # mutates a defensive copy only
        @test quantity(m, "n_d_total_per_m2") == 1.01e15
        @test m.body["quantities"]["n_d_total_per_m2"]["value"] == 1.01e15
        @test_throws ErrorException (m.raw = "x")                          # immutable struct
        @test !ismutable(m) && m.raw isa String
    end

    @testset "shared refusal fixtures (same files and key phrases as the Python suite)" begin
        expected = JSON3.read(read(joinpath(FIX, "expected.json"), String))
        @test length(expected) == 16
        for (name, phrase) in pairs(expected)
            @test refused(() -> load_sample_model(joinpath(FIX, "$(name).json")), String(phrase))
        end
    end

    @testset "further refusals" begin
        raw = read(CAL, String)
        @test refused(() -> load_sample_model(joinpath(ROOT, "data/samples/csathy-711/sheet.toml")), "not a frozen")
        @test refused(() -> load_text(raw * " "), "not a frozen")
        i = findfirst("\"n_bg_GaAs_per_m3\"", raw); j = findnext("\"value\": ", raw, last(i)); k = last(j) + 1
        @test refused(() -> load_text(raw[1:k-1] * (raw[k] == '8' ? "6" : "8") * raw[k+1:end]), "hash mismatch")
        @test refused(() -> load_text(rehashed(raw, b -> replace(b, "\"unit\": \"m^-3\"" => "\"unit\": \"cm^-3\""; count=1))), "does not match its key")
        @test refused(() -> load_text(rehashed(raw, b -> replace(b, "\"value\": 4.9e-08" => "\"value\": \"49 nm\""; count=1))), "not a finite number")
        @test refused(() -> load_text(rehashed(raw, b -> replace(b, "\"background_state\": \"calibrated\"" => "\"background_state\": \"pending_calibration\""; count=1))), "pending")
        @test refused(() -> load_text(rehashed(raw, b -> replace(b, "\n" => "\n "))), "canonical")
        @test refused(() -> load_text(rehashed(raw, b -> replace(b, "\"value\": 4.9e-08" => "\"value\": 4.9e-8"; count=1))), "canonical")
        @test refused(() -> load_text(rehashed(raw, b -> replace(b, "{\n \"bound_to_forward_code\"" => "{\n \"bound_to_forward_code\": null,\n \"bound_to_forward_code\""; count=1))), "duplicate key")
        # an untouched re-hash is the same file
        @test load_text(rehashed(raw, identity)).sha256 == load_sample_model(CAL).sha256
        # check_stamp
        m = load_sample_model(CAL)
        @test check_stamp(m, Dict("sample_model_sha256" => m.sha256)) === nothing
        @test refused(() -> check_stamp(m, Dict("sample_model_sha256" => "0"^64)), "re-run")
        @test refused(() -> check_stamp(m, Dict{String,Any}()), "re-run")
    end

    @testset "Python float repr and canonical JSON" begin
        for (x, s) in ((1e-5, "1e-05"), (1e-4, "0.0001"), (1e16, "1e+16"), (1e15, "1000000000000000.0"), (2e-7, "2e-07"),
                       (7229666142830.962, "7229666142830.962"), (-0.44, "-0.44"), (3500.0, "3500.0"), (1.2345678901234568e17, "1.2345678901234568e+17"))
            @test SampleModel.pyfloat(x) == s
        end
        @test SampleModel.canonical(Dict{String,Any}("b" => Any[1, 2.0, nothing, true], "a" => Dict{String,Any}(), "c" => "x\"\n\u01")) ==
              "{\n \"a\": {},\n \"b\": [\n  1,\n  2.0,\n  null,\n  true\n ],\n \"c\": \"x\\\"\\n\\u0001\"\n}"
    end
end
