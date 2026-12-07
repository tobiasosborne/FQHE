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

# a synthetic Chung sheet whose two background hypotheses are replaced by one calibrated entry
function cal!(raw; over...)
    for h in ("H_background_GaAs", "H_background_AlGaAs"); delete!(raw["modelled"], h); end
    ent = Dict{String,Any}("kind" => "calibrated", "fills" => ["structure.background_impurity_density_per_cm3"],
        "supplies" => ["background_density_GaAs_per_cm3", "background_density_AlGaAs_per_cm3"], "unit" => "cm^-3", "value" => 7.0e12,
        "params" => Dict{String,Any}("barrier_over_well" => 2.0),
        "calibrated_on" => Dict{String,Any}("quantity" => "electrons.mobility_cm2_per_Vs", "label" => "mu(B=0)", "source" => "C21-SI Table S1, row n = 1.00 (mu = 36.0 x 10^6 cm^2/Vs)"),
        "statement" => "SYNTHETIC", "reasoning" => "synthetic", "basis" => ["C22 Sec. V.1, text after Eq. (1) (p. 4)"], "error" => "synthetic",
        "independent_of_stated_mobility" => false,
        "check" => Dict{String,Any}("method" => "none", "against" => "none stated", "status" => "not possible: calibrated on mu(B=0)", "result" => "n/a"))
    for (k, v) in over; ent[String(k)] = v; end
    raw["modelled"]["H_background_calibrated"] = ent
    for (n, h) in raw["modelled"]
        n != "H_background_calibrated" && h["check"]["against"] == "input:electrons.mobility_cm2_per_Vs" &&
            (h["check"]["against"] = "none stated"; h["check"]["status"] = "not possible: the stated mobility is the calibration")
    end
end

@testset "gt-sheets Julia reader" begin
    @testset "four sheets parse; stated values and SI" begin
        for s in SAMPLES; @test SH[s].identity["name"] == s; @test !isempty(SH[s].inputs); @test !isempty(SH[s].hypotheses); end
        @test Sheets.input(SH["csathy-711"], "electrons.n_per_cm2") == 1.01e11
        @test Sheets.input_si(SH["csathy-711"], "electrons.n_per_cm2") ≈ 1.01e15
        @test Sheets.input_si(SH["csathy-711"], "measurement.temperature_mK") ≈ 7.6e-3
        # Chung's 4 x 4 mm and 640 C are TYPICAL values (Methods), not stated for the device: not inputs
        @test Sheets.get_si(SH["chung-2021-n1.0"], "structure.growth_substrate_temperature_C") === nothing
        @test Sheets.get_si(SH["chung-2021-n1.0"], "measurement.piece_size_mm") === nothing
        @test occursin("typical size of 4 mm x 4 mm", SH["chung-2021-n1.0"].context["typical_sample_size"])
        @test Sheets.input_si(SH["pan-2003-n1.0"], "measurement.piece_size_mm") ≈ [5e-3, 5e-3]
        # Nakamura's 50 pA is a TYPICAL current of the paper's measurements (Methods), not stated for the Fig. 3a sweep: context, not an input (review r2 issue 1)
        nk = SH["nakamura-2020"]
        @test "measurement.excitation_current_nA" in nk.not_stated && !haskey(nk.inputs, "measurement.excitation_current_nA")
        @test Sheets.get_si(nk, "measurement.excitation_current_nA") === nothing
        @test_throws NotStated Sheets.input(nk, "measurement.excitation_current_nA")
        @test occursin("50 pA", nk.context["typical_excitation_current"]) && occursin("NOT stated", nk.context["typical_excitation_current"])
        @test Sheets.input(nk, "measurement.excitation_frequency_Hz") == 13.0
        @test !("measurement.piece_size_mm" in nk.hypotheses["H_geometry"].fills)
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
        @test Sheets.calculated(n, "delta_plane_bottom_to_primary_well_edge_nm").value == 87.0
        @test Sheets.input(n, "structure.screening_well_setback_centre_to_centre_nm") == 48.0
    end
    @testset "hypotheses: names, checks, fills only unstated inputs" begin
        for s in SAMPLES, (name, h) in SH[s].hypotheses
            @test startswith(name, "H_")
            # a provisional calibrated entry's check has not been run: its `result` is empty while its status is "pending"
            @test all(k -> haskey(h.check, k) && (!isempty(h.check[k]) || (k == "result" && h.entry_kind == "calibrated" && h.check["status"] == "pending")), ("method", "against", "status", "result"))
            @test !isempty(h.basis) && !isempty(h.error) && !isempty(h.reasoning)
            @test all(p -> p in SH[s].not_stated, h.fills)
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
    @testset "fills only paths marked not stated (review r1 issue 2)" begin
        @test refuses(raw -> raw["modelled"]["H_donor_sheet"]["fills"] = ["structure.layers"])          # stated layer stack
        @test refuses(raw -> raw["modelled"]["H_donor_sheet"]["fills"] = ["structure.well_width_nm"])    # stated scalar
        @test refuses(raw -> raw["modelled"]["H_donor_sheet"]["fills"] = ["structure.delta_doping_distance_nm"])   # optional key the sheet does not list
        @test refuses(raw -> raw["modelled"]["H_donor_sheet"]["fills"] = ["structure.nonsense"])
        @test refuses(raw -> raw["modelled"]["H_donor_sheet"]["supplies"] = ["something_else"])
        @test refuses(raw -> raw["modelled"]["H_donor_mirror"]["supplies"] = ["donor_distance_from_well_edge_nm"])   # second supplier
        @test refuses(raw -> raw["modelled"]["H_donor_plane"]["uses_calculated"] = "nonexistent")
        @test refuses(raw -> raw["modelled"]["H_donor_plane"]["bogus"] = 1)
        cs = Sheets.load(path("csathy-711"))
        @test isempty(cs.hypotheses["H_spacer"].fills) && cs.hypotheses["H_spacer"].supplies == ["donor_distance_from_well_edge_nm"]
        @test !any(h -> "structure.layers" in h.fills || "measurement.piece_size_mm" in h.fills, values(cs.hypotheses))
        # the same fills on a sheet where layers are 'not stated' is accepted
        @test begin
            raw = TOML.parsefile(path("csathy-711")); raw["modelled"]["H_donor_sheet"]["fills"] = ["structure.layers"]
            tmp = tempname() * ".toml"; open(tmp, "w") do io; TOML.print(io, raw); end
            ok = try Sheets.load(tmp); true catch; false finally rm(tmp; force = true) end
            ok
        end
    end
    @testset "calibrated kind: supported; only csathy-711 populated (provisional)" begin
        # after cb224d5 exactly csathy-711 carries a calibrated entry: PROVISIONAL, calibrated on mu(B=0); nothing is checked against mu (any sheet)
        for s in SAMPLES; @test (collect(keys(Sheets.calibrated(SH[s]))) == (s == "csathy-711" ? ["H_background_calibrated"] : String[])); end
        hcs = Sheets.calibrated(SH["csathy-711"])["H_background_calibrated"]
        @test occursin("PROVISIONAL", hcs.statement) && hcs.calibrated_on["label"] == "mu(B=0)"
        @test all(h.check["against"] != "input:electrons.mobility_cm2_per_Vs" for h in values(SH["csathy-711"].hypotheses))
        @test !refuses(raw -> cal!(raw))
        tmp = tempname() * ".toml"
        raw = TOML.parsefile(path("chung-2021-n1.0")); cal!(raw); open(tmp, "w") do io; TOML.print(io, raw); end
        sh = Sheets.load(tmp); rm(tmp; force = true)
        h = Sheets.calibrated(sh)["H_background_calibrated"]
        @test h.entry_kind == "calibrated" && h.value == 7.0e12 && h.calibrated_on["label"] == "mu(B=0)"
        @test Sheets.supplier_of(sh, "background_density_GaAs_per_cm3").name == "H_background_calibrated"
        @test occursin("calibrated_on=electrons.mobility_cm2_per_Vs", Sheets.dump(sh))
        @test refuses(raw -> cal!(raw; calibrated_on = Dict{String,Any}("quantity" => "electrons.mobility_cm2_per_Vs", "label" => "mu")))
        @test refuses(raw -> cal!(raw; calibrated_on = Dict{String,Any}("quantity" => "electrons.quantum_lifetime_ps", "label" => "tau_q", "source" => "C21 Methods")))
        @test refuses(raw -> (cal!(raw); delete!(raw["modelled"]["H_background_calibrated"], "calibrated_on")))
        @test refuses(raw -> (cal!(raw); delete!(raw["modelled"]["H_background_calibrated"], "value"); raw["modelled"]["H_background_calibrated"]["scan"] = [1e12, 2e12]))
        @test refuses(raw -> cal!(raw; independent_of_stated_mobility = true))
        @test refuses(raw -> (cal!(raw); raw["modelled"]["H_background_calibrated"]["check"]["against"] = "input:electrons.mobility_cm2_per_Vs"))
        @test refuses(raw -> (cal!(raw); raw["modelled"]["H_donor_sheet"]["check"]["against"] = "input:electrons.mobility_cm2_per_Vs"))
        @test refuses(raw -> cal!(raw; kind = "hypothesis"))
        @test refuses(raw -> cal!(raw; kind = "fitted"))
        @test refuses(raw -> (cal!(raw); raw["modelled"]["H_background_GaAs"] = deepcopy(TOML.parsefile(path("chung-2021-n1.0"))["modelled"]["H_background_GaAs"])))
    end
    @testset "check.against: a closed set of allowed targets (review r2 issue 3)" begin
        MOB = "input:electrons.mobility_cm2_per_Vs"
        # the set is written once in registry.toml and rebuilt identically here
        @test Sheets.ALLOWED_TARGETS == Set(vcat(["none stated", "trace.derived_checks"],
            ["input:" * sec * "." * k for (sec, ks) in Sheets.REGISTRY["inputs"] for k in keys(ks)]))
        @test MOB in Sheets.ALLOWED_TARGETS && "input:structure.layers" in Sheets.ALLOWED_TARGETS
        for s in SAMPLES, (n, h) in SH[s].hypotheses; @test h.check["against"] in Sheets.ALLOWED_TARGETS; end
        near = [MOB * " ", " " * MOB, MOB * "\t", MOB * "\n", "\u00a0" * MOB, MOB * "\u00a0", MOB * "\u200b",
                uppercase(MOB), "Input:electrons.mobility_cm2_per_Vs", replace(MOB, "Vs" => "vs"),
                MOB * " (the stated mobility)", MOB * "(see check.method)", MOB * " [T-A]",
                "input:electrons.mobility_cm2_per_V", "input:electrons.mobility_cm2_per_Vs_", "input:electrons.mobility", "input:electrons.", "input:", "input",
                "input: electrons.mobility_cm2_per_Vs", "input:electrons.mobility_cm2_per_Vs.value",
                "input\uff1aelectrons.mobility_cm2_per_Vs", "\uff49nput:electrons.mobility_cm2_per_Vs",
                "input:electrons.mobility_cm2_per_V\u0455", "input:\u0435lectrons.mobility_cm2_per_Vs", "\u0456nput:electrons.mobility_cm2_per_Vs",
                "input:electrons.mobility_cm\u00b2_per_Vs", "none stated; " * MOB, MOB * ";none stated",
                "none stated ", " none stated", "None stated", "none  stated", "none stated (no stated contact configuration)", "none", "none stated.",
                "trace.derived_checks ", "Trace.derived_checks", "trace.derived_checks (no stated density or mobility)", "trace.derived", "trace.", "", " "]
        for bad in near
            @test !(bad in Sheets.ALLOWED_TARGETS)
            @test refuses(raw -> raw["modelled"]["H_donor_sheet"]["check"]["against"] = bad)
            # the reviewer's attack: another entry (and the calibrated entry itself) checked against the calibrated quantity under a different spelling
            @test refuses(raw -> (cal!(raw); raw["modelled"]["H_donor_sheet"]["check"]["against"] = bad))
            @test refuses(raw -> (cal!(raw); raw["modelled"]["H_background_calibrated"]["check"]["against"] = bad))
        end
        @test refuses(raw -> raw["modelled"]["H_donor_sheet"]["check"]["against"] = 3)
        @test refuses(raw -> raw["modelled"]["H_donor_sheet"]["check"]["against"] = ["none stated"])
        for good in sort(collect(Sheets.ALLOWED_TARGETS))
            @test !refuses(raw -> raw["modelled"]["H_donor_sheet"]["check"]["against"] = good)
        end
        @test !refuses(raw -> (cal!(raw); raw["modelled"]["H_donor_sheet"]["check"]["against"] = "input:electrons.quantum_lifetime_ps"))
        # the error names the intended member
        raw = TOML.parsefile(path("chung-2021-n1.0")); raw["modelled"]["H_donor_sheet"]["check"]["against"] = MOB * " "
        tmp = tempname() * ".toml"; open(tmp, "w") do io; TOML.print(io, raw); end
        msg = try Sheets.load(tmp); "" catch e; sprint(showerror, e) finally rm(tmp; force = true) end
        @test occursin("non-canonical spelling", msg) && occursin(repr(MOB), msg)
    end
    @testset "the suite reads only tracked files" begin
        needle = "scratch" * "/"                                                              # SCRATCH-GUARD
        for f in (@__FILE__, joinpath(@__DIR__, "test_sheets.py"))
            body = join([l for l in eachline(f) if !occursin("SCRATCH-GUARD", l)], "\n")
            @test !occursin(needle, body)
        end
    end
end
