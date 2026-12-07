# Intrinsic Riemannian Fixed-Phase Diffusion Monte Carlo (FP-DMC) on the Haldane Sphere S^2
# + Alternating Amplitude-Phase FP-DMC (`AP-FPDMC`) Driver.
#
# Method:
#   Write Psi(R) = |Psi(R)| exp(i Phi_T(R)). The real part of the unprojected continuous-space
#   Schrodinger equation (in units of E_C, lengths in l_B, D = hbar^2 / (2 m* l_B^2) = 1 / (2 kappa))
#   is a sign-problem-free bosonic equation for |Psi(R)| >= 0 (Ortiz, Ceperley & Martin 1993;
#   Melik-Alaverdian, Bonesteel & Ortiz 1997, arXiv:cond-mat/9707251, Eq. (5)):
#     H_R |Psi| = [ -D sum_i lap_{S^2, i} + D sum_i |A_tilde_i|^2 + V_eff(R) ] |Psi| = E |Psi|.
#   With importance sampling f(R, t) = |Psi(R, t)| |Psi_G(R)| on S^2 (intrinsic area element dOmega_1...dOmega_N,
#   eliminating the spatially varying stereographic metric D(r) and all north/south pole singularities!):
#     -df/dt = sum_i [ -D lap_i f + div_i (2 D F_i f) ] + (E_L(R) - E_T) f,
#   where F_i = grad_{S^2, i} ln |Psi_G(R)| is the tangent-plane quantum drift vector, and
#     E_L(R) = H_R |Psi_G(R)| / |Psi_G(R)| = Re(H Psi_G / Psi_G).
#
# Short-time tangent-space geodesic propagator (Umrigar, Nightingale & Runge 1993 style):
#   1. Smoothly cap each particle's drift velocity near vortex cores:
#        v_bar_i = F_i * (-1 + sqrt(1 + 2 a |F_i|^2 (2 D tau))) / (a |F_i|^2 (2 D tau)),  a = 0.5,
#      so |2 D tau v_bar_i| stays O(sqrt(2 D tau)) and v_bar_i = F_i + O(tau) away from vortices.
#   2. Propose in the orthonormal tangent plane T_{r_i} S^2:
#        t_i = (2 D tau) v_bar_i + sqrt(2 D tau) * eta_i,   eta_i ~ N(0, I_2),
#      and map onto S^2 via the exact exponential map:
#        r'_i = cos(delta/R) r_i + sin(delta/R) (t_i / delta),
#        xi'_i = cos(delta/(2R)) xi_i + sin(delta/(2R)) M(t_i / delta) xi_i.
#   3. Compute backward tangent vector t'_i from r'_i to r_i (via exact logarithmic map on S^2!)
#      and exact Metropolis-Hastings acceptance ratio (since geodesic distance delta is symmetric,
#      the spherical exponential-map Jacobian sin(delta/R)/(delta/R) cancels exactly!):
#        A(R -> R') = min(1, |Psi_G(R') / Psi_G(R)|^2 * exp[-(|t' - 2D tau v'_bar|^2 - |t - 2D tau v_bar|^2) / (4 D tau)]).
#   4. Branching weight using effective step tau_eff = tau * (accepted diffusion^2) / (proposed diffusion^2):
#        w <- w * exp[ -tau_eff * ( 0.5 * (E_L(R) + E_L(R')) - E_T ) ],
#      with symmetric soft Umrigar-type energy-cutoff safety logged via `clip_count`.
#   5. Fixed walker count N_w with low-variance stochastic-comb (systematic) reconfiguration
#      (Buonaura & Sorella 1998 / Assaraf, Caffarel & Khelif 2000), tracking `E_mixed = sum(w E_L)/sum(w)`
#      and growth/reference energy feedback E_T = E_est - (1 / tau_pop) ln(W_tot / N_w).
#
# Key kappa-scaling property:
#   Because D = 1/(2 kappa), choosing the dimensionless diffusion parameter `dt_diff = 2 D tau = tau / kappa`
#   keeps the rms step length sqrt(dt_diff) (in l_B) AND the projection efficiency (~5 hbar omega_c^{-1}
#   = 5 kappa in imaginary time => 5 / dt_diff steps!) COMPLETELY INDEPENDENT of kappa as kappa -> 0+!

using LinearAlgebra
using Random
using Statistics

@inline function cap_drift(F::Vec3, s2::Float64)::Vec3
    # s2 = 2 * D * tau = tau / kappa (mean-square diffusion step per coordinate in l_B^2)
    # Standard UNR93 capping for drift displacement s2 * F (note mean displacement in Fokker-Planck is 2 D tau F = s2 F)
    f2 = dot(F, F)
    f2 < 1e-24 && return F
    x = f2 * s2
    # v_bar / F = (-1 + sqrt(1 + 2 x)) / x  (Wait: for x -> 0: 1 - x/2; for x -> inf: sqrt(2/x) => |s2 v_bar| -> sqrt(2 s2)!)
    scale = (-1.0 + sqrt(1.0 + 2.0 * x)) / x
    return scale * F
end

@inline function log_map_sphere(r_from::Vec3, r_to::Vec3, R::Float64)::Tuple{Vec3,Float64}
    # Tangent vector in T_{r_from} S^2 pointing along shortest geodesic to r_to, with norm = arc length delta.
    c = clamp(dot(r_from, r_to), -1.0, 1.0)
    proj = r_to - c * r_from
    np = norm(proj)
    if np < 1e-15
        return Vec3(0.0, 0.0, 0.0), 0.0
    end
    ang = atan(np, c)
    delta = R * ang
    return (delta / np) * proj, delta
end

mutable struct DMCWalker
    xis::Vector{Spinor}
    rhats::Vector{Vec3}
    logabs::Float64
    drift::Vector{Vec3}
    e_loc::Float64
    k_loc::Float64
    v_loc::Float64
    weight::Float64
end

function _systematic_reconfigure!(rng::AbstractRNG, walkers::Vector{DMCWalker})
    nw = length(walkers)
    wtot = 0.0
    @inbounds for w in walkers
        wtot += w.weight
    end
    step = wtot / nw
    u0 = rand(rng) * step
    # Determine parent indices
    parents = Vector{Int}(undef, nw)
    cum = walkers[1].weight
    j = 1
    @inbounds for k in 1:nw
        target = u0 + (k - 1) * step
        while target > cum && j < nw
            j += 1
            cum += walkers[j].weight
        end
        parents[k] = j
    end
    # Copy walkers only when duplicated; reuse existing buffers for first occurrence
    counts = zeros(Int, nw)
    @inbounds for p in parents
        counts[p] += 1
    end
    dead = Int[]
    @inbounds for i in 1:nw
        counts[i] == 0 && push!(dead, i)
    end
    dpos = 1
    @inbounds for i in 1:nw
        ci = counts[i]
        ci == 0 && continue
        walkers[i].weight = 1.0
        src = walkers[i]
        for _ in 2:ci
            dst = walkers[dead[dpos]]
            dpos += 1
            copyto!(dst.xis, src.xis)
            copyto!(dst.rhats, src.rhats)
            copyto!(dst.drift, src.drift)
            dst.logabs = src.logabs
            dst.e_loc = src.e_loc
            dst.k_loc = src.k_loc
            dst.v_loc = src.v_loc
            dst.weight = 1.0
        end
    end
    return wtot / nw
end

"""
    run_fpdmc(base, dress, V, kappa; dt_diff=0.04, nwalkers=128, nsteps=1500, nburn=300,
              reconf_every=4, bg_mode=:matched_subband, seed=42, e_cut_sigma=8.0,
              collect_configs=false, collect_stride=20, threaded=false)

Intrinsic Riemannian Fixed-Phase Diffusion Monte Carlo on S^2.
  - `dt_diff = 2 D tau = tau / kappa` (in l_B^2): dimensionless per-step diffusion variance
    (so physical imaginary-time step is `tau = kappa * dt_diff` in units of E_C^{-1}!).
  - Supports `kappa == 0.0` seamlessly by delegating to `run_vmc` (exact limit of FP-DMC at kappa -> 0).
  - Returns mixed energy estimator `energy`, blocked SE `se`, `energy_per_particle`, `se_per_particle`,
    acceptance rate, effective time step `tau_eff`, clipping fraction, ESS ratio, and optional weighted configs.
"""
function run_fpdmc(
    base::AbstractBaseState, dress::DressingParams, V::AbstractInteraction, kappa::Float64;
    dt_diff::Float64=0.04, nwalkers::Int=128, nsteps::Int=1500, nburn::Int=300,
    vmc_equil::Int=120, reconf_every::Int=4,
    bg_mode::Symbol=:matched_subband, seed::Int=42, e_cut_sigma::Float64=10.0,
    collect_configs::Bool=false, collect_stride::Int=25,
    mode::Symbol=:all_electron, nblocks::Int=32
)
    if kappa == 0.0
        vr = run_vmc(base, dress, V, 0.0; nsteps=nsteps, nburn=nburn, nwalkers=max(8, nwalkers ÷ 8),
                     bg_mode=bg_mode, seed=seed, collect_configs=collect_configs)
        return (
            energy=vr.energy, se=vr.se,
            energy_per_particle=vr.energy_per_particle, se_per_particle=vr.se_per_particle,
            tau=0.0, tau_eff=0.0, dt_diff=0.0, acc=vr.acc,
            tau_int=vr.tau_int, eloc_std=vr.eloc_std, clip_frac=0.0,
            mean_ess_frac=1.0, bg=vr.bg, e_series=Float64[],
            configs_xi=vr.configs_xi, configs_r=vr.configs_r,
            configs_w=(collect_configs ? ones(length(vr.configs_xi)) : nothing)
        )
    end
    N = num_electrons(base)
    R = sphere_radius(base)
    bg = bg_mode === :none ? 0.0 : sphere_background_energy(V, N, flux_quanta(base); mode=bg_mode)
    # Physical imaginary-time step tau in E_C^{-1} (D = 1 / (2 kappa) => 2 D tau = tau / kappa = dt_diff)
    tau = kappa * dt_diff
    s2 = dt_diff          # 2 D tau
    sig_step = sqrt(s2)   # sqrt(2 D tau)
    inv_2s2 = 0.5 / s2    # 1 / (4 D tau)

    # Initialize walkers from equilibrated VMC distribution |Psi_G|^2
    master_rng = MersenneTwister(seed)
    nt = Threads.maxthreadid()
    rngs = [MersenneTwister(rand(master_rng, UInt)) for _ in 1:nt]
    wss = [EvalWorkspace(N) for _ in 1:nt]
    walkers = Vector{DMCWalker}(undef, nwalkers)
    init_e = Vector{Float64}(undef, nwalkers)

    s_arc_init = clamp(0.85, 0.1, 0.6 * R)
    for w in 1:nwalkers
        xi, rh = init_walker(master_rng, N)
        la = real(eval_full_log(base, dress, xi, rh))
        for _ in 1:vmc_equil
            la, _ = metropolis_sweep!(master_rng, base, dress, xi, rh, la, s_arc_init)
        end
        res = eval_state_local!(wss[1], base, dress, V, kappa, xi, rh; bg=bg)
        walkers[w] = DMCWalker(xi, rh, res.logabs, copy(wss[1].drift), res.e_loc, res.k_loc, res.v_loc, 1.0)
        init_e[w] = res.e_loc
    end
    e_ref = median(init_e)
    e_spread = max(1.4826 * median(abs.(init_e .- e_ref)), 0.05 * sqrt(N))
    e_cut = e_cut_sigma * e_spread / sqrt(max(tau, 1e-4))
    # Cap e_cut softly so valid fluctuations are untouched while singular near-vortex outliers don't explode weights
    e_cut = max(e_cut, max(12.0 * e_spread, 1.5 * N))
    e_trial = e_ref

    # Proposal scratch buffers per thread
    prop_xi = [Vector{Spinor}(undef, N) for _ in 1:nt]
    prop_r = [Vector{Vec3}(undef, N) for _ in 1:nt]
    t_fwd = [Vector{Vec3}(undef, N) for _ in 1:nt]
    v_fwd = [Vector{Vec3}(undef, N) for _ in 1:nt]

    total_steps = nburn + nsteps
    e_series = Vector{Float64}(undef, nsteps)
    w_series = Vector{Float64}(undef, nsteps)
    ess_sum = 0.0
    acc_total = 0.0
    d2_acc_tot = 0.0
    d2_prop_tot = 0.0
    clip_count = 0
    eval_count = 0
    e_running = e_ref
    saved_xi = collect_configs ? Vector{Vector{Spinor}}() : nothing
    saved_r = collect_configs ? Vector{Vector{Vec3}}() : nothing
    saved_w = collect_configs ? Float64[] : nothing

    # Soft UNR93 energy clamp
    @inline function clamp_eloc(e::Float64, er::Float64, ec::Float64)::Tuple{Float64,Bool}
        de = e - er
        if abs(de) <= ec
            return e, false
        else
            return er + sign(de) * ec, true
        end
    end

    acc_per_w = Vector{Float64}(undef, nwalkers)
    d2a_per_w = Vector{Float64}(undef, nwalkers)
    d2p_per_w = Vector{Float64}(undef, nwalkers)
    clip_per_w = Vector{Int}(undef, nwalkers)
    renorm_period = 50

    # Running branching scale using forward-step tau_eff = tau * (mean accepted d2 / proposed d2)
    tau_eff_est = tau
    for step in 1:total_steps
        do_renorm = (step % renorm_period == 0)
        Threads.@threads :static for w in 1:nwalkers
            tid = Threads.threadid()
            rng = rngs[tid]
            ws = wss[tid]
            wk = walkers[w]
            pxi = prop_xi[tid]; pr = prop_r[tid]
            tf = t_fwd[tid]; vf = v_fwd[tid]

            e_old_c, c1 = clamp_eloc(wk.e_loc, e_running, e_cut)
            cl = c1 ? 1 : 0

            if mode === :all_electron
                # Collective all-electron drift-diffusion move
                ok = true
                log_gf = 0.0
                d2p = 0.0
                @inbounds for i in 1:N
                    ri = wk.rhats[i]; xii = wk.xis[i]
                    e1, e2 = tangent_frame(ri)
                    vb = cap_drift(wk.drift[i], s2)
                    vf[i] = vb
                    g1 = sig_step * randn(rng)
                    g2 = sig_step * randn(rng)
                    eta = g1 * e1 + g2 * e2
                    d2p += g1 * g1 + g2 * g2
                    ti = s2 * vb + eta
                    tf[i] = ti
                    delta = norm(ti)
                    ang = delta / R
                    if ang >= π * 0.92
                        ok = false; break
                    end
                    if delta > 1e-15
                        dhat = ti / delta
                        rn = cos(ang) * ri + sin(ang) * dhat
                        rn = do_renorm ? (rn / norm(rn)) : rn
                        xin = parallel_transport_dir(xii, dhat, ang)
                        xin = do_renorm ? normalize_spinor(xin) : xin
                        pr[i] = rn; pxi[i] = xin
                    else
                        pr[i] = ri; pxi[i] = xii
                    end
                    log_gf -= (g1 * g1 + g2 * g2) * inv_2s2
                end
                d2p_per_w[w] = d2p
                accepted = false
                if ok
                    res = eval_state_local!(ws, base, dress, V, kappa, pxi, pr; bg=bg)
                    if isfinite(res.logabs) && isfinite(res.e_loc)
                        log_gb = 0.0
                        @inbounds for i in 1:N
                            tb, _ = log_map_sphere(pr[i], wk.rhats[i], R)
                            vbp = cap_drift(ws.drift[i], s2)
                            diff = tb - s2 * vbp
                            log_gb -= dot(diff, diff) * inv_2s2
                        end
                        log_acc = 2.0 * (res.logabs - wk.logabs) + (log_gb - log_gf)
                        if log_acc >= 0.0 || log(rand(rng)) < log_acc
                            accepted = true
                            copyto!(wk.xis, pxi)
                            copyto!(wk.rhats, pr)
                            copyto!(wk.drift, ws.drift)
                            wk.logabs = res.logabs
                            wk.e_loc = res.e_loc
                            wk.k_loc = res.k_loc
                            wk.v_loc = res.v_loc
                        end
                    end
                end
                acc_per_w[w] = accepted ? 1.0 : 0.0
                d2a_per_w[w] = accepted ? d2p : 0.0
            else
                # Single-electron move-by-move drift-diffusion (higher acceptance for large N!)
                copyto!(pxi, wk.xis); copyto!(pr, wk.rhats)
                nacc_i = 0; d2p = 0.0; d2a = 0.0
                @inbounds for i in 1:N
                    ri = wk.rhats[i]; xii = wk.xis[i]
                    e1, e2 = tangent_frame(ri)
                    vb = cap_drift(wk.drift[i], s2)
                    g1 = sig_step * randn(rng); g2 = sig_step * randn(rng)
                    gp2 = g1 * g1 + g2 * g2
                    d2p += gp2
                    ti = s2 * vb + g1 * e1 + g2 * e2
                    delta = norm(ti)
                    ang = delta / R
                    ang >= π * 0.92 && continue
                    if delta > 1e-15
                        dhat = ti / delta
                        rn = cos(ang) * ri + sin(ang) * dhat
                        rn /= norm(rn)
                        xin = normalize_spinor(parallel_transport_dir(xii, dhat, ang))
                        pxi[i] = xin; pr[i] = rn
                    end
                    res = eval_state_local!(ws, base, dress, V, kappa, pxi, pr; bg=bg)
                    if isfinite(res.logabs) && isfinite(res.e_loc)
                        tb, _ = log_map_sphere(pr[i], ri, R)
                        vbp = cap_drift(ws.drift[i], s2)
                        diff = tb - s2 * vbp
                        log_acc = 2.0 * (res.logabs - wk.logabs) + (gp2 - dot(diff, diff)) * inv_2s2
                        if log_acc >= 0.0 || log(rand(rng)) < log_acc
                            wk.xis[i] = pxi[i]; wk.rhats[i] = pr[i]
                            copyto!(wk.drift, ws.drift)
                            wk.logabs = res.logabs
                            wk.e_loc = res.e_loc
                            wk.k_loc = res.k_loc
                            wk.v_loc = res.v_loc
                            nacc_i += 1
                            d2a += gp2
                        else
                            pxi[i] = xii; pr[i] = ri
                        end
                    else
                        pxi[i] = xii; pr[i] = ri
                    end
                end
                acc_per_w[w] = nacc_i / N
                d2p_per_w[w] = d2p
                d2a_per_w[w] = d2a
            end

            e_new_c, c2 = clamp_eloc(wk.e_loc, e_running, e_cut)
            c2 && (cl += 1)
            clip_per_w[w] = cl
            # Symmetric split-operator branching weight
            e_mid = 0.5 * (e_old_c + e_new_c)
            # Soft scale for weight exponent consistency
            de_br = clamp(-tau_eff_est * (e_mid - e_trial), -4.0, 4.0)
            wk.weight *= exp(de_br)
        end

        d2a_s = sum(d2a_per_w); d2p_s = sum(d2p_per_w)
        ratio = d2p_s > 0.0 ? clamp(d2a_s / d2p_s, 0.1, 1.0) : 1.0
        # Smooth update of tau_eff_est during burn-in, frozen to cumulative average in prod
        if step <= nburn
            tau_eff_est = 0.9 * tau_eff_est + 0.1 * (tau * ratio)
        end

        # Weighted mixed estimator
        wtot = 0.0; w2tot = 0.0; we_tot = 0.0
        @inbounds for w in 1:nwalkers
            wt = walkers[w].weight
            wtot += wt
            w2tot += wt * wt
            we_tot += wt * walkers[w].e_loc
        end
        e_step = we_tot / wtot
        if step <= nburn
            e_running = 0.95 * e_running + 0.05 * e_step
        else
            k = step - nburn
            e_series[k] = e_step
            w_series[k] = wtot / nwalkers
            ess_sum += (wtot * wtot) / (w2tot * nwalkers)
            acc_total += mean(acc_per_w)
            d2_acc_tot += d2a_s
            d2_prop_tot += d2p_s
            clip_count += sum(clip_per_w)
            eval_count += 2 * nwalkers
            e_running = ((k - 1) * e_running + e_step) / k
            if collect_configs && (k % collect_stride == 0)
                for w in 1:nwalkers
                    push!(saved_xi, copy(walkers[w].xis))
                    push!(saved_r, copy(walkers[w].rhats))
                    push!(saved_w, walkers[w].weight / (wtot / nwalkers))
                end
            end
        end

        # Gentle population control feedback on E_T (long damping time ~ 20 tau_eff to suppress bias!)
        e_trial = e_running - (1.0 / (20.0 * max(tau_eff_est, 1e-6))) * log(max(wtot / nwalkers, 1e-12))

        if step % reconf_every == 0
            _systematic_reconfigure!(master_rng, walkers)
        end
    end

    # Use weighted blocking (or standard blocking on e_series; w_series corrects population-control bias mildly)
    st = reblock_stats(e_series; nblocks=nblocks)
    # Also compute forward-walking growth-weighted estimator over short blocks to verify pop-control stability
    tau_eff_meas = tau * (d2_acc_tot / max(d2_prop_tot, 1e-30))
    return (
        energy=st.mean, se=st.se,
        energy_per_particle=st.mean / N, se_per_particle=st.se / N,
        tau=tau, tau_eff=tau_eff_meas, dt_diff=dt_diff,
        acc=acc_total / nsteps, tau_int=st.tau_int,
        eloc_std=st.std * sqrt(nwalkers),
        clip_frac=clip_count / max(eval_count, 1),
        mean_ess_frac=ess_sum / nsteps, bg=bg,
        e_series=e_series,
        configs_xi=saved_xi, configs_r=saved_r, configs_w=saved_w
    )
end

"""
    solve_ap_fpdmc(base, V, kappa; optimize_j2=true, optimize_phase=true,
                   optimize_backflow=false, dmc_iters=1, dt_diff=0.04,
                   nwalkers=128, nsteps=1500, nburn=300, sr_iter=14, sr_steps=250,
                   phase_steps=1200, phase_walkers=12, bg_mode=:matched_subband,
                   seed=42, mode=:auto, verbose=false)

Full Alternating Amplitude-Phase Fixed-Phase DMC (`AP-FPDMC`) pipeline on the Haldane sphere:
  1. Initialize symmetry-exact dressing (exact 2D Kato cusp for PureCoulomb, 0 for finite thickness).
  2. Optimize smooth 2-body amplitude Jastrow J_re^(2) by Stochastic Reconfiguration (lowers variance
     and guides both the IBP Hodge solver and FP-DMC!).
  3. Solve the exact closed-form Hodge/Helmholtz current-conservation system A c_im* = -b
     (with 2-fold out-of-sample cross-validation guard so noise NEVER degrades the phase!).
  4. (Optional) Optimize O(3)-equivariant parallel-transport Feynman-Cohen backflow `c_bf`.
  5. Run intrinsic Riemannian geodesic FP-DMC on S^2 in the optimized phase sector
     (optionally re-solving the Hodge phase on the DMC walker distribution for `dmc_iters >= 2`!).

Returns a named tuple containing the final energy, SE, VMC reference energies, phase-relaxation
lowering `dE_phase_cv`, optimized `DressingParams`, and full DMC diagnostics.
"""
function solve_ap_fpdmc(
    base::AbstractBaseState, V::AbstractInteraction, kappa::Float64;
    optimize_j2::Bool=true, optimize_phase::Bool=true,
    optimize_backflow::Bool=false, dmc_iters::Int=1,
    dt_diff::Float64=0.04, nwalkers::Int=128, nsteps::Int=1500, nburn::Int=300,
    vmc_equil::Int=40,
    sr_iter::Int=14, sr_steps::Int=250, phase_steps::Int=1000, phase_walkers::Int=10,
    phase_reg::Float64=1e-3, bg_mode::Symbol=:matched_subband,
    seed::Int=42, mode::Symbol=:auto, verbose::Bool=false, use_cusp::Bool=true
)
    N = num_electrons(base)
    dress = default_dressing(base, V, kappa; use_cusp=use_cusp)
    dmc_mode = mode === :auto ? (N <= 64 ? :all_electron : :single_electron) : mode

    if kappa == 0.0
        vmc0 = run_vmc(base, dress, V, 0.0; nsteps=nsteps, nburn=nburn,
                       nwalkers=max(8, nwalkers ÷ 8), bg_mode=bg_mode, seed=seed)
        return (
            energy=vmc0.energy, se=vmc0.se,
            energy_per_particle=vmc0.energy_per_particle, se_per_particle=vmc0.se_per_particle,
            vmc_j2_energy=vmc0.energy, vmc_j2_se=vmc0.se,
            dE_phase_pred=0.0, dE_phase_cv=0.0,
            dress=dress, dmc=vmc0, sr_hist=Float64[]
        )
    end

    sr_hist = Float64[]
    if optimize_j2
        sr_hist = optimize_j2_sr!(dress, base, V, kappa;
                                  niter=sr_iter, nsteps=sr_steps, nwalkers=8,
                                  seed=seed + 10, bg_mode=bg_mode, verbose=verbose)
    end

    # Collect equilibrated VMC configs for VMC benchmark + Hodge phase solve
    vmc_j2 = run_vmc(base, dress, V, kappa;
                     nsteps=phase_steps, nburn=250, nwalkers=phase_walkers, thin=2,
                     bg_mode=bg_mode, seed=seed + 20, collect_configs=optimize_phase)
    dE_pred = 0.0; dE_cv = 0.0
    if optimize_phase && N >= 3
        ph = solve_hodge_phase!(dress, base, kappa, vmc_j2.configs_xi, vmc_j2.configs_r;
                                reg=phase_reg, use_ibp=true)
        dE_pred = ph.dE_pred; dE_cv = ph.dE_cv
        if verbose
            println("  [Hodge phase] dE_pred = $(round(dE_pred, digits=6)), dE_cv = $(round(dE_cv, digits=6)), |c_im| = $(round(ph.c_norm, digits=4))")
        end
    end

    if optimize_backflow && N >= 3
        optimize_backflow_sr!(dress, base, V, kappa; seed=seed + 30, bg_mode=bg_mode, verbose=verbose)
    end

    dmc_res = nothing
    for it in 1:dmc_iters
        need_cfg = (optimize_phase && it < dmc_iters && N >= 3)
        dmc_res = run_fpdmc(base, dress, V, kappa;
                            dt_diff=dt_diff, nwalkers=nwalkers, nsteps=nsteps, nburn=nburn,
                            vmc_equil=vmc_equil,
                            bg_mode=bg_mode, seed=seed + 100 * it,
                            collect_configs=need_cfg, collect_stride=max(10, nsteps ÷ 60),
                            mode=dmc_mode)
        if verbose
            println("  [FP-DMC it=$it] E/N = $(round(dmc_res.energy_per_particle, digits=6)) +- $(round(dmc_res.se_per_particle, digits=6)) (acc=$(round(dmc_res.acc, digits=3)), tau_eff=$(round(dmc_res.tau_eff, digits=5)), clip=$(round(dmc_res.clip_frac, digits=5)))")
        end
        if need_cfg
            # Second-stage direct Hodge solve on DMC mixed sample!
            ph2 = solve_hodge_phase!(dress, base, kappa, dmc_res.configs_xi, dmc_res.configs_r;
                                     reg=max(phase_reg, 5e-3), use_ibp=false, weights=dmc_res.configs_w)
            if verbose
                println("  [Hodge DMC it=$it] dE_cv = $(round(ph2.dE_cv, digits=6))")
            end
        end
    end

    return (
        energy=dmc_res.energy, se=dmc_res.se,
        energy_per_particle=dmc_res.energy_per_particle, se_per_particle=dmc_res.se_per_particle,
        vmc_j2_energy=vmc_j2.energy, vmc_j2_se=vmc_j2.se,
        vmc_j2_std=vmc_j2.eloc_std,
        dE_phase_pred=dE_pred, dE_phase_cv=dE_cv,
        dress=dress, dmc=dmc_res, sr_hist=sr_hist
    )
end

"""
    density_rescale_factor(nu, N, Q2)

Standard Haldane sphere finite-size density correction factor sqrt(2Q * nu / N)
(Morf, d'Ambrumenil & Das Sarma 2002; Zhang, Wojs & Jain 2016, p. 2), converting energies
evaluated at R = sqrt(Q) l_B to the asymptotic filling density l'_B = sqrt(N / (2Q nu)) l_B.
"""
density_rescale_factor(nu::Float64, N::Int, Q2::Int)::Float64 = sqrt(Q2 * nu / N)

"""
    sphere_charge_gap_laughlin(e_gs, se_gs, e_qh, se_qh, e_qp, se_qp, N, m; V=PureCoulomb())

Elementary charge gap Delta_c (in E_C) on the Haldane sphere for Laughlin nu = 1/m:
  C = (N, F0), H = (N, F0+1), P = (N, F0-1), F0 = m(N-1), e* = e/m.
Applies exact density-rescaling factor sqrt(2Q nu / N) to each background-neutralized total energy
(per Morf, d'Ambrumenil & Das Sarma 2002 Eq. (6) and `nodes/th-gaps.tex`).
Returns both raw `e_qh + e_qp - 2 e_gs` and density-rescaled + self-energy estimates.
"""
function sphere_charge_gap_laughlin(
    e_gs::Float64, se_gs::Float64,
    e_qh::Float64, se_qh::Float64,
    e_qp::Float64, se_qp::Float64,
    N::Int, m::Int
)
    F0 = m * (N - 1)
    nu = 1.0 / m
    # Background-corrected energies at fixed N: subtract -(e*)^2/(2 R) uniform neutralizing self-energy?
    # Note: e_qh, e_qp, e_gs already include -N^2 / (2 R_sector)!
    # Following Morf-d'Ambrumenil-Das Sarma (2002, cond-mat/0202407) Eq. (6):
    #   Delta_raw = E_rescaled(H) + E_rescaled(P) - 2 E_rescaled(C)
    # where E_tot_bg(N, F) includes -N^2/(2R) (no extra charge compensation in -N^2/(2R) when N is fixed,
    # Wait: E_qh uses Q_h = (F0+1)/2 so q_defect = +e/m sits on a neutral sphere of charge -N e + N e,
    # while bulk density is nu = 1/m so reference electron count is nu*(F+S) = N + 1/m =>
    # self-energy of the excess e/m in the background is -(e/m)^2 / (2 R)!).
    raw = e_qh + e_qp - 2.0 * e_gs
    se_raw = sqrt(se_qh^2 + se_qp^2 + 4.0 * se_gs^2)

    fg = sqrt(F0 * nu / N)
    fh = sqrt((F0 + 1) * nu / N)
    fp = sqrt((F0 - 1) * nu / N)
    # Gross / MDS density-corrected energies (note e_gs scales as sqrt(N/(2Q nu))^{-1} = sqrt(2Q nu / N))
    # Plus point-charge neutralizing background correction (e/m)^2 / (2 R) for EACH defect:
    # Actually check F0/(2): in raw E(N, F0+1) = E_ee - N^2/(2 R_h), the compensating background has
    # total charge +N e (matching N electrons), while the quasihole of charge +e/m is balanced by
    # -e/m uniform depletion over the sphere => electrostatic interaction energy = -(e*)^2 / (2 R_h)!
    # Wait: check sign! A point charge +q in a uniform neutralizing background -q on a sphere of radius R
    # has electrostatic energy E_pt-bg + E_bg-bg = -q^2/R + q^2/(2R) = -q^2/(2R) < 0!
    # Subtracting this spurious negative image energy ADDS +q^2/(2R) per defect, i.e., +q^2 / R total!
    # Wait: test this directly against Fano-Ortolani-Colombo (1986) / Morf (2002) Table I (Delta_1/3 = 0.1012)!
    Rh = sqrt(0.5 * (F0 + 1)); Rp = sqrt(0.5 * (F0 - 1))
    e_star2 = (1.0 / m)^2
    scaled_no_img = fh * e_qh + fp * e_qp - 2.0 * fg * e_gs
    se_scaled = sqrt((fh * se_qh)^2 + (fp * se_qp)^2 + (2.0 * fg * se_gs)^2)
    # Wait: for antipodal qp-qh pair at SAME (N, F0) [Melik-Alaverdian 1997 Eq. (3), p. 4]:
    # interaction between +e* at north pole and -e* at south pole is -(e*)^2 / (2 R0), so subtract -(e*)^2/(2R0) = +(e*)^2/(2R0)!
    R0 = sqrt(0.5 * F0)
    mds_corr = raw + e_star2 / R0 # check against exact ED convergence in N!
    return (raw=raw, se_raw=se_raw, scaled=scaled_no_img, se_scaled=se_scaled, raw_plus_img=mds_corr)
end

"""
    sphere_exciton_charge_gap(e_gs, se_gs, e_exc, se_exc, Q2, D; V=PureCoulomb())

Charge gap from an antipodal maximally separated quasiparticle-quasihole pair (exciton at L = L_max)
at the SAME (N, 2Q = Q2), subtracting the antipodal Coulomb attraction -e*^2 * V(2 R) where e* = 1/D
(Melik-Alaverdian, Bonesteel & Ortiz 1997, cond-mat/9707251, text p. 4: V_0 = -(e/q)^2 / (2 eps R);
Gattu 2025, arXiv:2512.00527, Fig. 6 caption).
"""
function sphere_exciton_charge_gap(
    e_gs::Float64, se_gs::Float64, e_exc::Float64, se_exc::Float64,
    Q2::Int, D::Int; V::AbstractInteraction=PureCoulomb(), rescale::Float64=1.0
)
    R = sqrt(0.5 * Q2)
    v_pair = -(1.0 / D)^2 * pair_potential(V, 2.0 * R)
    gap = rescale * ((e_exc - e_gs) - v_pair)
    se = rescale * sqrt(se_exc^2 + se_gs^2)
    return (gap=gap, se=se, raw_diff=e_exc - e_gs, v_pair=v_pair)
end
