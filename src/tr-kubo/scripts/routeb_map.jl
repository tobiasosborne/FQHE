# Route B on a local-filling map written by dis-screening (runs/dis-screening/<run>/nu<ν>/nu.csv + sidecar.toml).
# usage: julia routeb_map.jl <dir> [a_target_nm] [M] [R] [m_cf]
# The map's own provenance (synthetic/real) is copied into the output header.
include(joinpath(@__DIR__, "..", "tr-kubo.jl"))
using .TrKubo, LinearAlgebra, Random, TOML
const K = TrKubo
dir = ARGS[1]; a_nm = parse(Float64, get(ARGS, 2, "8")); M = parse(Int, get(ARGS, 3, "512"))
R = parse(Int, get(ARGS, 4, "1")); m_cf = parse(Float64, get(ARGS, 5, "1.0"))
sc = TOML.parsefile(joinpath(dir, "sidecar.toml"))
B = sc["B_T"]; Lbox = sc["box_nm"] * 1e-9; T_K = sc["T_K"]
ν = K.read_map(joinpath(dir, "nu.csv"))                 # layout: row i ↔ x, column j ↔ y (sidecar "layout")
n = ν .* (K.e_SI * B / K.h_SI)                           # n(r) = ν(r) eB/h  (dictionary: ν = n h/(eB))
n̄ = sum(n) / length(n); δn = n .- n̄
t0 = time()
r = K.routeb_point(δn, Lbox, n̄, B; s = 1, m_cf = m_cf, T_K = T_K, a_target = a_nm * 1e-9, M = M, R = R,
                   rng = MersenneTwister(1), block = 128)
println("ν̄=$(round(n̄ * K.h_SI / (K.e_SI * B), digits=4)) B=$B T B*=$(round(r.Bstar, digits=3)) T L=$(r.info.L) δφ_rms=$(round(r.info.δφ_rms, sigdigits=3)) σcf=$(round.(r.σcf, digits=3)) ρe=$(round.(r.ρe, digits=4)) ($(round(time()-t0, digits=1)) s)")
hdr = Dict("input" => "$dir (provenance: $(get(sc, "donor_source", "?")); energy function: $(first(get(sc, "energy_function", "?"), 60))...)",
           "mapping" => "HLR, s = 1, CF charge -e, no residual scalar potential (HB2); m_CF = $m_cf m_e (modelled, HB1); T = $T_K K from the input sidecar",
           "lattice" => "$(r.info.L)x$(r.info.L), a = $(r.info.a) m, t = $(round(r.info.t_meV, digits = 4)) meV, mean CF flux/plaquette $(round(r.info.φmean, sigdigits = 4)), dB_round = $(round(r.info.ΔB_round, sigdigits = 3)) T",
           "kpm" => "M = $M, R = $R", "units" => "sigma in e^2/h, rho in h/e^2")
nm = basename(normpath(dir))
K.write_csv(joinpath(@__DIR__, "..", "..", "..", "runs", "tr-kubo", "routeb_map_$(basename(dirname(normpath(dir))))_$(nm).csv"), hdr,
            Pair{String,Vector}["nu_bar" => [n̄ * K.h_SI / (K.e_SI * B)], "B_T" => [B], "Bstar_T" => [r.Bstar], "dphi_rms" => [r.info.δφ_rms],
                                "sxx_cf" => [r.σcf[1, 1]], "syy_cf" => [r.σcf[2, 2]], "sxy_cf" => [r.σcf[1, 2]],
                                "rhoxx" => [r.ρe[1, 1]], "rhoyy" => [r.ρe[2, 2]], "rhoxy" => [r.ρe[1, 2]]])
