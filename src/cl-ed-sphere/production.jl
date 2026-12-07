# Production driver for cl-ed-sphere.
#   julia --project=. src/cl-ed-sphere/production.jl <case> <Nmin> <Nmax> [maxdim] [what]
# <case>: one of keys(CASES); what ∈ {all, gs, quasi} (default all).
# Writes runs/cl-ed-sphere/raw/<case>_N<Nmin>-<Nmax>[_what].csv (one row per computed quantity).
include(joinpath(@__DIR__, "cl-ed-sphere.jl"))
using .ClEdSphere, Printf, Dates

const CASES = Dict(
    "nu1_3"      => (1 // 3, 0, ZeroThickness()),
    "nu1_3_fh"   => (1 // 3, 0, FangHoward(1.0)),
    "nu1_3_ll1"  => (1 // 3, 1, ZeroThickness()),
    "nu2_5"      => (2 // 5, 0, ZeroThickness()),
    "nu2_5_fh"   => (2 // 5, 0, FangHoward(1.0)),
    "nu3_7"      => (3 // 7, 0, ZeroThickness()),
    "nu3_7_fh"   => (3 // 7, 0, FangHoward(1.0)),
    "nu2_3"      => (2 // 3, 0, ZeroThickness()),
    "nu2_3_fh"   => (2 // 3, 0, FangHoward(1.0)),
    "nu1_5"      => (1 // 5, 0, ZeroThickness()),
    "nu1_5_fh"   => (1 // 5, 0, FangHoward(1.0)),
    "nu2_7"      => (2 // 7, 0, ZeroThickness()),
    "nu2_7_fh"   => (2 // 7, 0, FangHoward(1.0)),
)

const COLS = "nu,N,twoQ,twol,S,LL,thickness_model,width,sector,L,energy,energy_rescaled,E_per_particle,gap_type,level,dim,seconds"

function lz0_dim(N, twol)
    tz = isodd(N * twol) ? 1 : 0
    length(SpinlessSector(twol + 1, N, tz))
end

function main(args)
    case = args[1]
    Nmin = parse(Int, args[2]); Nmax = parse(Int, args[3])
    maxdim = length(args) ≥ 4 ? parse(Int, args[4]) : 20_000_000
    what = length(args) ≥ 5 ? args[5] : "all"
    nu, n, prof = CASES[case]
    st = state_for(nu)
    commit = try readchomp(`git -C $(@__DIR__) rev-parse --short HEAD`) catch; "unknown" end
    dir = joinpath(@__DIR__, "..", "..", "runs", "cl-ed-sphere", "raw")
    mkpath(dir)
    fn = joinpath(dir, "$(case)_N$(Nmin)-$(Nmax)$(what == "all" ? "" : "_" * what).csv")
    io = open(fn, "w")
    println(io, "# cl-ed-sphere production, case $case, commit $commit (working tree may be ahead), $(now())")
    println(io, "# code: src/cl-ed-sphere/production.jl; threads $(Threads.nthreads())")
    println(io, "# nu=$(nu) family=$(st.family) shift S=$(st.S) p=$(st.p) s=$(st.s); LL n=$n; profile $(prof) width=$(profile_width(prof)) l_B; prescription chord")
    println(io, "# units: energies in E_C = e^2/(4 pi eps eps0 l_B) of the sphere's own l_B (R = sqrt(Q) l_B), background -N^2 c0/2 included")
    println(io, "# energy_rescaled = energy * sqrt(nu*2Q/N) (Morf et al. 2002 Sec. III: units of the infinite-system l_0 at equal density)")
    println(io, "# E_per_particle = energy_rescaled/N for gap_type=ground; gap_type: ground | level (k-th lowest multiplet at the ground-state flux) | neutral (E1-E0) | qh_state / qp_state (lowest state at 2S0 +/- 1/p)")
    println(io, "# sector: Lz the Lanczos ran in (contains every multiplet once); L from <L^2>")
    println(io, COLS)
    flush(io)
    row(; N, twoQ, L, energy, er, epp, gt, level, dim, sec) =
        (println(io, join([string(nu), N, twoQ, twoQ + 2n, string(st.S), n, profile_name(prof), profile_width(prof),
                           "2Lz=$(isodd(N*(twoQ+2n)) ? 1 : 0)", L, @sprintf("%.12f", energy), @sprintf("%.12f", er),
                           epp === nothing ? "" : @sprintf("%.12f", epp), gt, level, dim, @sprintf("%.1f", sec)], ",")); flush(io))
    for N in Nmin:Nmax
        if what in ("all", "gs") && admissible(st, N)
            tq = flux(st, N; n)
            if tq ≥ 1 && lz0_dim(N, tq + 2n) ≤ maxdim
                d = lz0_dim(N, tq + 2n)
                nev = d < 50_000 ? 8 : d < 2_000_000 ? 4 : 2
                t = @elapsed g = ground_state(st, N; n, profile = prof, nev)
                f = density_rescale(N, tq, Float64(nu))
                row(; N, twoQ = tq, L = g.L0, energy = g.E0, er = g.E0 * f, epp = g.eps, gt = "ground", level = 0, dim = g.dim, sec = t)
                for k in 2:length(g.energies)
                    row(; N, twoQ = tq, L = g.L[k], energy = g.energies[k], er = g.energies[k] * f, epp = nothing,
                        gt = "level", level = k - 1, dim = g.dim, sec = 0.0)
                end
                row(; N, twoQ = tq, L = g.neutral_L, energy = g.neutral_gap, er = g.neutral_gap * f, epp = nothing,
                    gt = "neutral", level = 1, dim = g.dim, sec = 0.0)
                println("N=$N 2Q=$tq dim=$d  E0=$(g.E0) L0=$(g.L0) eps=$(g.eps) gap_n=$(g.neutral_gap) (L=$(g.neutral_L))  $(round(t, digits=1)) s"); flush(stdout)
            end
        end
        if what in ("all", "quasi")
            for (sgn, gt) in ((+1, "qh_state"), (-1, "qp_state"))
                x = N / st.nu - st.S - 2n + sgn * qp_flux_step(st)
                (denominator(x) == 1 && x ≥ 1 && N ≤ x + 2n + 1) || continue
                d = lz0_dim(N, Int(x) + 2n)
                d ≤ maxdim || continue
                t = @elapsed q = quasi_state(st, N, sgn; n, profile = prof, nev = d < 50_000 ? 3 : 1)
                row(; N, twoQ = q.twoQ, L = q.L, energy = q.E, er = q.Er, epp = nothing, gt, level = 0, dim = q.dim, sec = t)
                println("N=$N $gt 2Q=$(q.twoQ) dim=$d E=$(q.E) L=$(q.L) $(round(t, digits=1)) s"); flush(stdout)
            end
        end
    end
    close(io)
    println("wrote $fn")
end

main(ARGS)
