# Julia reader of frozen sample models (node sample-model).  Reads tracked files only (runs/sample-model/csathy-711/*.json, sidecar.toml).
#   bin/light -- julia --project=. test/sample-model/runtests.jl
using Test, SHA, TOML
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "src/sample-model/SampleModel.jl"))
using .SampleModel

const DIR = joinpath(ROOT, "runs/sample-model/csathy-711")
const CAL = joinpath(DIR, "central-born-calibrated.json")

function rehashed(raw::String, edit)
    m = match(r"\A(\{\"format\":\"fqhe-sample-model\",\"version\":1,\"sha256\":\")([0-9a-f]{64})(\",\"model\":)", raw)
    body = raw[ncodeunits(m.match)+1:end-3]
    nb = edit(body)
    return m.captures[1] * bytes2hex(sha256(nb)) * m.captures[3] * nb * "\n}\n"
end

@testset "sample-model Julia reader" begin
    side = TOML.parsefile(joinpath(DIR, "sidecar.toml"))
    @testset "shipped files: same hash as the Python writer" begin
        for (label, rec) in side["models"]
            m = load_sample_model(joinpath(DIR, rec["file"]))
            @test m.sha256 == rec["sha256"]
            @test m.body["model"]["background_state"] == rec["background_state"]
            if haskey(rec, "n_bg_GaAs_per_m3")
                @test quantity(m, "n_bg_GaAs_per_m3") == rec["n_bg_GaAs_per_m3"]
                @test quantity(m, "n_bg_AlGaAs_per_m3") == rec["n_bg_AlGaAs_per_m3"]
            end
        end
        m = load_sample_model(CAL)
        @test quantity(m, "well_width_m") ≈ 49e-9 rtol = 1e-15
        @test quantity(m, "n_e_per_m2") ≈ 1.01e15 rtol = 1e-15
        @test quantity(m, "mu_B0_m2_per_Vs") ≈ 3500.0 rtol = 1e-15
        @test m.body["calibration"]["fitted_to"] == "mu_B0_m2_per_Vs"
        @test m.body["model"]["mechanisms"] == ["remote", "background"]
        @test SampleModel.unit_of_key("roughness_coupling_J_per_m") == "J m^-1"
    end
    raw = read(CAL, String)
    tmp = mktempdir()
    function refused(s, pat)
        p = joinpath(tmp, "x.json"); write(p, s)
        err = try
            load_sample_model(p); nothing
        catch e
            e
        end
        return err isa FrozenModelError && occursin(pat, err.msg)
    end
    @testset "refusals" begin
        @test refused(read(joinpath(ROOT, "data/samples/csathy-711/sheet.toml"), String), "not a frozen")
        @test refused(raw * " ", "not a frozen")
        i = findfirst("\"n_bg_GaAs_per_m3\"", raw)
        j = findnext("\"value\": ", raw, last(i))
        k = last(j) + 1
        @test refused(raw[1:k-1] * (raw[k] == '8' ? "6" : "8") * raw[k+1:end], "hash mismatch")
        @test refused(rehashed(raw, b -> replace(b, "\"n_bg_GaAs_per_m3\"" => "\"n_bg_GaAs_per_cm3\"")), "not registered")
        @test refused(rehashed(raw, b -> replace(b, "\"unit\": \"m^-3\"" => "\"unit\": \"cm^-3\""; count=1)), "does not match its key")
        @test refused(rehashed(raw, b -> replace(b, "\"value\": 4.9e-08" => "\"value\": \"49 nm\""; count=1)), "not a finite number")
        @test refused(rehashed(raw, b -> replace(b, "\"background_state\": \"calibrated\"" => "\"background_state\": \"pending_calibration\"")), "pending")
        # an untouched re-hash is accepted (the check is on content, not on who wrote it)
        p = joinpath(tmp, "ok.json"); write(p, rehashed(raw, identity)); @test load_sample_model(p).sha256 == side["models"]["central-born-calibrated"]["sha256"]
    end
end
