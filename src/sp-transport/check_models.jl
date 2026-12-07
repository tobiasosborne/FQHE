# Focused light reruns for the round-1 review. Run each mode under bin/light.
using Statistics, Printf, Random
include("SpTransport.jl")
using .SpTransport.SlotScreening, .SpTransport.SaddleED, .SpTransport.NonLocalScreening
include("experiment_io.jl")
include("screening_sweeps.jl")

function check_slot()
    # Hold the order fixed while varying each cutoff independently, then refine the grid.
    rows = []
    for (n, lo, hi) in ((80,-14,24), (80,-18,24), (80,-22,24), (80,-26,24),
                        (80,-22,6), (80,-22,12), (80,-22,36),
                        (52,-22,24), (64,-22,24), (96,-22,24))
        c = slot_self_energy_coeff(; nk=n, nu=n, ka_min=exp(Float64(lo)), ka_max=hi)
        push!(rows, (n, n, lo, hi, @sprintf("%.11f", c)))
    end
    write_csv_with_header(joinpath(OUTDIR, "slot_cutoffs.csv"),
        ["ideal point source at the center of the grounded slot; all quantities dimensionless"],
        ["nk", "nu", "log_ka_min", "ka_max", "c_slot"], rows)
end

function check_projection()
    Random.seed!(2026)
    N = 5
    gap = single_qh_manifold(N; interaction=:coulomb).gap
    ratios = [0.01, 0.1, 0.25, 0.5, 0.8, 1.2]
    levels = compare_saddle_spectra(N, ratios .* gap; interaction=:coulomb)
    rows = [(r.V0_over_gap, r.rel_rms_proj, r.dE_sad_full/r.dE_sad_proj,
             r.mean_projector_weight, r.min_projector_weight) for r in levels]
    write_csv_with_header(joinpath(OUTDIR, "one_hole_projection.csv"),
        ["N=5, flux=16, square Coulomb LLL torus; zero vertical width; seed=2026",
         "dimensionless. Gap is above the clean one-hole manifold. Weights are for the lowest 16 full levels"],
        ["V0_over_one_hole_gap", "centered_rms_over_proj_bw", "midspacing_full_over_proj",
         "mean_projector_weight", "min_projector_weight"], rows)
end

if ARGS == ["slot"]
    check_slot()
elseif ARGS == ["projection"]
    check_projection()
elseif ARGS == ["screening"]
    exp4_screening_2d(; grid=32, box_lB=40.0, outdir=joinpath(OUTDIR, "diagnostics_32"))
else
    error("choose slot, projection or screening")
end
