# Production driver: one (ν, N) system per call, results appended to a CSV in runs/cl-cf-mc/.
# Usage (from repo root):
#   julia --project=. src/cl-cf-mc/production.jl <out.csv> <mode> <n> <p> <sgn> <N1,N2,...> <maxsweeps_per_chain[:seconds_per_chain]> [interactions]
#   (for mode removed/added the L column holds the parent N0)
#   mode = removed | added (single CF defect, parent N0 given) | laughlin (n=1 fast path) | gs (ground state only) | gap (gs + stretched qp-qh state) | exc (ground state + all CF excitons, guide-function sampling)
#   interactions = comma list among: coulomb, sw:<w>, fh:<b>   (default coulomb)

include(joinpath(@__DIR__, "cl-cf-mc.jl"))
using .ClCfMc
const CM = ClCfMc
using LinearAlgebra, Printf, Dates
BLAS.set_num_threads(1)

const COMMIT = try strip(read(`git -C $(dirname(@__DIR__)) rev-parse --short HEAD`, String)) catch; "unknown" end

function parse_interactions(s)
    out = PairInteraction[]
    for t in split(s, ",")
        if t == "coulomb"
            push!(out, coulomb_interaction())
        elseif startswith(t, "sw:")
            push!(out, CM.square_well_interaction(parse(Float64, t[4:end]); rmax=60.0))
        elseif startswith(t, "fh:")
            push!(out, CM.fang_howard_interaction(parse(Float64, t[4:end]); rmax=60.0))
        else
            error("unknown interaction $t")
        end
    end
    out
end

const HEADER = "nu,n,p,sign,N,twoQ,interaction,observable,L,value,stat_err,units,sweeps,chains,acceptance,commit"

function writerow(io, nu, n, p, sgn, N, twoQ, iname, obs, L, val, err, units, sweeps, nch, acc)
    @printf(io, "%s,%d,%d,%d,%d,%d,%s,%s,%d,%.8f,%.8f,%s,%d,%d,%.3f,%s\n",
            string(numerator(nu), "/", denominator(nu)), n, p, sgn, N, twoQ, iname, obs, L, val, err,
            units, sweeps, nch, acc, COMMIT)
    flush(io)
end

function run_system(io, mode, n, p, sgn, N, sweeps, Is; nchains=Threads.nthreads(), neq=nothing, budget=nothing)
    t0 = time()
    nu = jain_nu(n, p, sgn)
    if mode == "laughlin"
        (n == 1 && sgn == 1) || error("laughlin mode needs n=1, sgn=1")
        spec = cf_ground(N, n, p, sgn); states = ExcState[]
    elseif mode == "gs"
        spec = cf_ground(N, n, p, sgn); states = ExcState[]
    elseif mode in ("removed", "added")
        # single CF defect at fixed effective flux 2q (th-gaps step <2>1): one CF removed from the top ΛL
        # (N0-1, F0-2p) or one CF added to ΛL n (N0+1, F0+2p); N here is the parent N0.
        g = cf_ground(N, n, p, sgn)
        top = (n - 1, g.twoq + 2(n - 1)); new = (n, g.twoq + 2n)
        rows = mode == "removed" ? filter(!=(top), g.rows) : vcat(g.rows, [new])
        spec = CFSpec(length(rows), p, sgn, g.twoq, rows); states = ExcState[]
    elseif mode == "gap"
        # ground state + stretched qp–qh state only (charge gap; cheaper than the full dispersion)
        spec = cf_ground_with_exciton_rows(N, n, p, sgn); states = exciton_states(spec; Ls=Int[])
    else
        spec = cf_ground_with_exciton_rows(N, n, p, sgn); states = exciton_states(spec)
    end
    neq === nothing && (neq = budget === nothing ? clamp(sweeps ÷ 10, 300, 2000) : 300)
    res = mode == "laughlin" ?
        CM.run_laughlin_chains(N, 2p + 1, Is; nchains=nchains, nsweeps=sweeps, neq=10neq, binsize=max(1, sweeps ÷ 64)) :
        run_chains(spec, states, Is; nchains=nchains, nsweeps=sweeps, neq=neq, binsize=max(1, sweeps ÷ 64),
                   time_budget=budget)
    R = sqrt(spec.twoQ / 2)
    resc = sqrt(spec.twoQ * nu / N)          # sqrt(2Qν/N), JK review Sec. III.C (Morf)
    tot = res.nsweeps_total
    if mode in ("removed", "added")
        for (a, I) in enumerate(Is)
            e = CM.estimate(res, CM.energy_fn(a, 1))
            writerow(io, nu, n, p, sgn, spec.N, spec.twoQ, I.name, "E_total_cf_" * mode, N, e.value, e.error, "E_C", res.nsweeps_total, nchains, res.acceptance)
        end
        @info "done" nu N mode time = time() - t0
        return res
    end
    for (a, I) in enumerate(Is)
        e = CM.estimate(res, CM.energy_fn(a, 1))
        writerow(io, nu, n, p, sgn, N, spec.twoQ, I.name, "E_total_gs", 0, e.value, e.error, "E_C", tot, nchains, res.acceptance)
        writerow(io, nu, n, p, sgn, N, spec.twoQ, I.name, "e_per_particle_gs", 0, e.value / N, e.error / N, "E_C", tot, nchains, res.acceptance)
        writerow(io, nu, n, p, sgn, N, spec.twoQ, I.name, "e_per_particle_gs_rescaled", 0, e.value / N * resc, e.error / N * resc, "E_C", tot, nchains, res.acceptance)
        mode in ("gs", "laughlin") && continue
        estar = 1 / abs(2p * n + sgn)
        for (k, st) in enumerate(states)
            g = CM.estimate(res, CM.gapfn(a, k + 1))
            if startswith(st.label, "exciton")
                writerow(io, nu, n, p, sgn, N, spec.twoQ, I.name, "exciton_energy", st.L, g.value, g.error, "E_C", tot, nchains, res.acceptance)
            else
                writerow(io, nu, n, p, sgn, N, spec.twoQ, I.name, "stretched_exciton_energy", st.L, g.value, g.error, "E_C", tot, nchains, res.acceptance)
                # charge gap: largest-L exciton (qp, qh at opposite poles) + e*²/(2R) (JK review Sec. III.D)
                corr = estar^2 / (2R)
                writerow(io, nu, n, p, sgn, N, spec.twoQ, I.name, "charge_gap_corrected", st.L, g.value + corr, g.error, "E_C", tot, nchains, res.acceptance)
                # th-gaps Eq. (thgaps-antipodal): same, times the density factor c(N,F0) = sqrt(F0 ν/N)
                writerow(io, nu, n, p, sgn, N, spec.twoQ, I.name, "charge_gap_corrected_rescaled", st.L, (g.value + corr) * resc, g.error * resc, "E_C", tot, nchains, res.acceptance)
            end
        end
    end
    @info "done" nu N mode time = time() - t0 acceptance = res.acceptance
    res
end

if abspath(PROGRAM_FILE) == @__FILE__
    out, mode = ARGS[1], ARGS[2]
    n, p, sgn = parse.(Int, ARGS[3:5])
    Ns = parse.(Int, split(ARGS[6], ","))
    # ARGS[7]: max sweeps per chain, optionally "<sweeps>:<seconds>" = also a time budget per chain
    sw = split(ARGS[7], ":")
    sweeps = parse(Int, sw[1]); budget = length(sw) > 1 ? parse(Float64, sw[2]) : nothing
    Is = parse_interactions(length(ARGS) >= 8 ? ARGS[8] : "coulomb")
    newfile = !isfile(out)
    open(out, "a") do io
        if newfile
            println(io, "# cl-cf-mc production output. commit $(COMMIT), written $(now()).")
            println(io, "# Energies in E_C = e^2/(4π ε ε0 ℓ_B), sphere, chord distance, background included (-N^2/2 <V>_sphere).")
            println(io, "# e_per_particle_gs_rescaled = (E/N) sqrt(2Qν/N). exciton_energy = E_L - E_gs (L_z=0 CG combination).")
            println(io, "# charge_gap_corrected = E(stretched, L=Lmax) - E_gs + e*^2/(2R), e* = 1/|2pn±1|. Errors: jackknife over blocks (max of 8/16 blocks per chain).")
            println(io, "# sweeps = total over chains (each chain equilibrated separately, discarded sweeps not counted).")
            println(io, HEADER)
        end
        for N in Ns
            run_system(io, mode, n, p, sgn, N, sweeps, Is; budget=budget)
        end
    end
end
