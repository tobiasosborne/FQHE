# Route-B demo on a SYNTHETIC density-fluctuation map (labelled synthetic; not a sample prediction).
# usage: julia routeb_demo.jl [nB] [M] [R]
include(joinpath(@__DIR__, "..", "tr-kubo.jl"))
using .TrKubo, LinearAlgebra, Random
const K = TrKubo
nB = parse(Int, get(ARGS, 1, "21")); M = parse(Int, get(ARGS, 2, "1024")); R = parse(Int, get(ARGS, 3, "2"))
# --- synthetic inputs (NOT from data/ or runs/dis-*) ---
n̄ = 1.0e15            # m^-2
Lbox = 1.0e-6         # m, periodic box
ξn = 60e-9            # m, correlation length of δn
rel = 0.05            # rms δn / n̄
m_cf = 1.0            # CF mass in units of m_e  — MODELLED demo value (HB1), not derived
T_K = 0.3             # K
a_target = 6e-9       # m, lattice constant
ng = 200
rng = MersenneTwister(2026)
δn = K.gaussian_correlated(rng, ng, ng, rel * n̄, ξn / (Lbox / ng))   # m^-2 on a 200×200 grid of the box
νs = collect(range(0.28, 0.48, length = nB))
rows = []
for ν in νs
    B = n̄ * K.Φ0_SI / ν
    t0 = time()
    r = K.routeb_point(δn, Lbox, n̄, B; s = 1, m_cf = m_cf, T_K = T_K, a_target = a_target, M = M, R = R,
                       rng = MersenneTwister(round(Int, 1e4ν)))
    push!(rows, r)
    println("ν=$(round(ν, digits=4)) B=$(round(B, digits=3)) T  B*=$(round(r.Bstar, digits=3)) T  σcf=[$(round(r.σcf[1,1],digits=3)) $(round(r.σcf[1,2],digits=3))]  ρxx=$(round(r.ρe[1,1],digits=4)) ρxy=$(round(r.ρe[1,2],digits=4)) h/e²  ($(round(time()-t0,digits=1)) s)"); flush(stdout)
end
info = rows[1].info
hdr = Dict("status" => "SYNTHETIC demo: Gaussian-correlated density map, n = $n̄ m^-2, rms dn/n = $rel, corr. length $(ξn) m, box $(Lbox) m; m_CF = $m_cf m_e (modelled), T = $T_K K",
           "mapping" => "HLR: B* = B - 2 Phi0 n(r), CF charge -e, rho = rho_CF + rho_CS with (rho_CS)_xy = 2 h/e^2; no residual scalar potential (HB2)",
           "lattice" => "$(info.L)x$(info.L) torus, a = $(info.a) m, t = $(round(info.t_meV, digits = 4)) meV",
           "kpm" => "M = $M, R = $R; sigma_xy Bastin, sigma_xx/yy Greenwood convolved with -df/dE",
           "units" => "B, Bstar in T; sigma_cf in e^2/h; rho in h/e^2 (dictionary signs: rho_xy > 0 for B > 0)")
K.write_csv(joinpath(@__DIR__, "..", "..", "..", "runs", "tr-kubo", "routeb_demo_synthetic.csv"), hdr,
            Pair{String,Vector}["nu" => νs, "B_T" => [r.B for r in rows], "Bstar_T" => [r.Bstar for r in rows],
                                "dB_round_T" => [r.info.ΔB_round for r in rows], "dphi_rms" => [r.info.δφ_rms for r in rows],
                                "sxx_cf" => [r.σcf[1, 1] for r in rows], "syy_cf" => [r.σcf[2, 2] for r in rows],
                                "sxy_cf" => [r.σcf[1, 2] for r in rows], "rhoxx" => [r.ρe[1, 1] for r in rows],
                                "rhoyy" => [r.ρe[2, 2] for r in rows], "rhoxy" => [r.ρe[1, 2] for r in rows]])
