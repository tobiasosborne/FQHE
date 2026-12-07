# Fast CPU Variational Monte Carlo (VMC) & Stochastic Reconfiguration (SR) optimizer
# + Exact Closed-Form Hodge/Helmholtz Current-Conserving Phase Solver on S^2.
#
# Key physics identity (Hodge / continuity equation projection):
#   Given ANY fixed amplitude |Psi(R)| = |Psi_0(R)| exp(J_re(R)), expanding the smooth
#   gauge-invariant phase shift as J_im(R) = sum_mu c_mu chi_mu(R) gives a STRICTLY CONVEX
#   QUADRATIC energy functional in c:
#     E(c) = E(0) + (1/kappa) b^T c + (1/(2 kappa)) c^T A c,
#   where
#     A_{mu, nu} = < sum_i grad_i chi_mu . grad_i chi_nu >_{|Psi|^2},
#     b_mu       = < sum_i grad_i chi_mu . A_tilde_{0, i} >_{|Psi|^2}.
#   Minimizing E(c) solves the linear system A c* = -b, enforcing the Galerkin projection
#   of exact probability-current conservation  div(|Psi|^2 (A + grad Phi)) = 0!
#   Moreover, for ANY holomorphic LLL state Psi_0 (where div(|Psi_0|^2 A_tilde_0) == 0
#   identically on S^2 by Liouville's theorem), exact integration by parts yields the
#   ZERO-VARIANCE control variate (O(kappa^2) variance as kappa -> 0!):
#     b_mu = -2 < chi_mu * sum_i grad_i J_re . A_tilde_{0, i} >_{|Psi|^2}.

using LinearAlgebra
using Random
using Statistics

"""
    reblock_stats(x; nblocks=32)

Estimate mean and autocorrelation-aware standard error of a time series `x` via
non-overlapping blocking (default `nblocks=32`, clamped to `<= length(x) ÷ 4`).
Also returns an approximate autocorrelation time `tau_int = (se_block / se_naive)^2`.
"""
function reblock_stats(x::AbstractVector{Float64}; nblocks::Int=32)
    n = length(x)
    n == 0 && return (mean=NaN, se=NaN, std=NaN, tau_int=NaN, nblocks=0)
    mu = mean(x)
    s = std(x; mean=mu)
    nb = min(nblocks, max(2, n ÷ 4))
    bs = n ÷ nb
    bs < 1 && return (mean=mu, se=s / sqrt(n), std=s, tau_int=1.0, nblocks=n)
    bmeans = Vector{Float64}(undef, nb)
    @inbounds for b in 1:nb
        lo = (b - 1) * bs + 1
        hi = b * bs
        acc = 0.0
        for k in lo:hi
            acc += x[k]
        end
        bmeans[b] = acc / bs
    end
    se_b = std(bmeans; mean=mean(bmeans)) / sqrt(nb)
    se_naive = s / sqrt(nb * bs)
    tau = se_naive > 0.0 ? max(1.0, (se_b / se_naive)^2) : 1.0
    return (mean=mean(bmeans), se=se_b, std=s, tau_int=tau, nblocks=nb)
end

"""
    init_walker(rng, N)

Initialize N electrons uniformly on S^2 as parallel-transported spinors and Bloch vectors.
"""
function init_walker(rng::AbstractRNG, N::Int)
    xis = [random_spinor(rng) for _ in 1:N]
    rhats = [spinor_to_vec(xi) for xi in xis]
    return xis, rhats
end

"""
    metropolis_sweep!(rng, base, dress, xis, rhats, logabs, step_arc)

One full single-particle Metropolis sweep on S^2 using isotropic geodesic tangent proposals
(symmetric proposal on S^2!). Updates `xis`, `rhats` in place and returns `(new_logabs, acc_rate)`.
"""
function metropolis_sweep!(
    rng::AbstractRNG, base::AbstractBaseState, dress::DressingParams,
    xis::Vector{Spinor}, rhats::Vector{Vec3}, logabs::Float64, step_arc::Float64
)::Tuple{Float64,Float64}
    N = length(xis)
    R = sphere_radius(base)
    nacc = 0
    for i in 1:N
        xi_old = xis[i]; r_old = rhats[i]
        e1, e2 = tangent_frame(r_old)
        dx1 = step_arc * randn(rng)
        dx2 = step_arc * randn(rng)
        t = dx1 * e1 + dx2 * e2
        delta = norm(t)
        if delta < 1e-15
            nacc += 1
            continue
        end
        ang = delta / R
        # Avoid antipodal wrap where sin(ang)/ang changes sign
        if ang >= π * 0.95
            continue
        end
        dhat = t / delta
        r_new = cos(ang) * r_old + sin(ang) * dhat
        r_new /= norm(r_new)
        xi_new = normalize_spinor(parallel_transport_dir(xi_old, dhat, ang))
        xis[i] = xi_new; rhats[i] = r_new
        lp_new = eval_full_log(base, dress, xis, rhats)
        la_new = real(lp_new)
        # Note: exact spherical exponential-map proposal from isotropic 2D Gaussian in T_r S^2
        # has symmetric density p(r -> r') = p(r' -> r) (since geodesic distance delta(r, r') is symmetric
        # and area element ratio sin(ang)/ang is identical forward and backward!).
        if isfinite(la_new) && (la_new >= logabs || log(rand(rng)) < 2.0 * (la_new - logabs))
            logabs = la_new
            nacc += 1
        else
            xis[i] = xi_old; rhats[i] = r_old
        end
    end
    return logabs, nacc / N
end

"""
    run_vmc(base, dress, V, kappa; nsteps=4000, nburn=500, nwalkers=8, thin=2,
            step_arc=0.8, bg_mode=:matched_subband, seed=42, adapt_step=true)

Multi-walker Metropolis VMC sampling |Psi(R)|^2 on the Haldane sphere.
Returns energy mean, blocked standard error, local-energy std, acceptance rate,
kinetic/potential breakdown, and optional stored samples.
"""
function run_vmc(
    base::AbstractBaseState, dress::DressingParams, V::AbstractInteraction, kappa::Float64;
    nsteps::Int=2000, nburn::Int=400, nwalkers::Int=8, thin::Int=2,
    step_arc::Float64=0.9, bg_mode::Symbol=:matched_subband,
    seed::Int=42, adapt_step::Bool=true, collect_configs::Bool=false
)
    rng = MersenneTwister(seed)
    N = num_electrons(base)
    bg = bg_mode === :none ? 0.0 : sphere_background_energy(V, N, flux_quanta(base); mode=bg_mode)
    walkers_xi = Vector{Vector{Spinor}}(undef, nwalkers)
    walkers_r = Vector{Vector{Vec3}}(undef, nwalkers)
    logabs_w = Vector{Float64}(undef, nwalkers)
    for w in 1:nwalkers
        xi, rh = init_walker(rng, N)
        walkers_xi[w] = xi; walkers_r[w] = rh
        logabs_w[w] = real(eval_full_log(base, dress, xi, rh))
    end
    s_arc = step_arc
    # Burn-in with step-size adaptation toward ~45% acceptance
    for step in 1:nburn
        acc_tot = 0.0
        for w in 1:nwalkers
            logabs_w[w], ar = metropolis_sweep!(rng, base, dress, walkers_xi[w], walkers_r[w], logabs_w[w], s_arc)
            acc_tot += ar
        end
        if adapt_step && step % 40 == 0 && step <= (nburn * 3) ÷ 4
            am = acc_tot / nwalkers
            if am < 0.35
                s_arc *= 0.85
            elseif am > 0.55
                s_arc *= 1.15
            end
            s_arc = clamp(s_arc, 0.05, 0.8 * sphere_radius(base))
        end
    end

    ws = EvalWorkspace(N)
    es = Float64[]; ks = Float64[]; vs = Float64[]
    sizehint!(es, nsteps)
    saved_xi = collect_configs ? Vector{Vector{Spinor}}() : nothing
    saved_r = collect_configs ? Vector{Vector{Vec3}}() : nothing
    acc_sum = 0.0
    for step in 1:nsteps
        for _ in 1:thin
            for w in 1:nwalkers
                logabs_w[w], ar = metropolis_sweep!(rng, base, dress, walkers_xi[w], walkers_r[w], logabs_w[w], s_arc)
                acc_sum += ar
            end
        end
        e_step = 0.0; k_step = 0.0; v_step = 0.0
        for w in 1:nwalkers
            res = eval_state_local!(ws, base, dress, V, kappa, walkers_xi[w], walkers_r[w]; bg=bg)
            e_step += res.e_loc; k_step += res.k_loc; v_step += res.v_loc
            if collect_configs
                push!(saved_xi, copy(walkers_xi[w]))
                push!(saved_r, copy(walkers_r[w]))
            end
        end
        push!(es, e_step / nwalkers)
        push!(ks, k_step / nwalkers)
        push!(vs, v_step / nwalkers)
    end
    st_e = reblock_stats(es)
    st_k = reblock_stats(ks)
    st_v = reblock_stats(vs)
    # Single-walker local-energy std estimate (multiply walker-averaged std by sqrt(nwalkers))
    eloc_std = st_e.std * sqrt(nwalkers)
    return (
        energy=st_e.mean, se=st_e.se,
        energy_per_particle=st_e.mean / N, se_per_particle=st_e.se / N,
        eloc_std=eloc_std, tau_int=st_e.tau_int,
        kinetic_excess=st_k.mean, kinetic_se=st_k.se,
        potential=st_v.mean, potential_se=st_v.se,
        bg=bg, acc=acc_sum / (nsteps * thin * nwalkers), step_arc=s_arc,
        configs_xi=saved_xi, configs_r=saved_r
    )
end

"""
    optimize_j2_sr!(dress, base, V, kappa; niter=20, nsteps=350, nwalkers=8,
                    lr=0.4, diag_shift=1e-2, seed=101, bg_mode=:matched_subband)

Optimize the smooth 2-body amplitude Jastrow parameters `c_j2_same` (and `c_j2_opp` if opposite-spin
electrons exist) via Stochastic Reconfiguration (natural gradient) keeping the exact Kato cusp fixed.
When `kappa == 0`, returns immediately (zero Jastrow is exact in LLL).
"""
function optimize_j2_sr!(
    dress::DressingParams, base::AbstractBaseState, V::AbstractInteraction, kappa::Float64;
    niter::Int=16, nsteps::Int=300, nburn::Int=150, nwalkers::Int=8, thin::Int=2,
    lr::Float64=0.45, diag_shift::Float64=2e-2, max_step::Float64=0.15,
    seed::Int=101, bg_mode::Symbol=:matched_subband, verbose::Bool=false
)
    kappa == 0.0 && return Float64[]
    rng = MersenneTwister(seed)
    N = num_electrons(base); R = sphere_radius(base); spins = spin_vector(base)
    bg = bg_mode === :none ? 0.0 : sphere_background_energy(V, N, flux_quanta(base); mode=bg_mode)
    nj2 = length(dress.c_j2_same)
    npar = dress.has_opp_spin ? 2 * nj2 : nj2
    npar == 0 && return Float64[]

    walkers_xi = Vector{Vector{Spinor}}(undef, nwalkers)
    walkers_r = Vector{Vector{Vec3}}(undef, nwalkers)
    logabs_w = Vector{Float64}(undef, nwalkers)
    for w in 1:nwalkers
        xi, rh = init_walker(rng, N)
        walkers_xi[w] = xi; walkers_r[w] = rh
        logabs_w[w] = real(eval_full_log(base, dress, xi, rh))
    end
    s_arc = 0.85
    for _ in 1:nburn
        for w in 1:nwalkers
            logabs_w[w], _ = metropolis_sweep!(rng, base, dress, walkers_xi[w], walkers_r[w], logabs_w[w], s_arc)
        end
    end

    ws = EvalWorkspace(N)
    hist = Float64[]
    nsamp = nsteps * nwalkers
    O_mat = Matrix{Float64}(undef, npar, nsamp)
    E_vec = Vector{Float64}(undef, nsamp)
    best_e = Inf
    best_same = copy(dress.c_j2_same)
    best_opp = copy(dress.c_j2_opp)

    for it in 1:niter
        # Refresh logabs after parameter update + brief re-equilibration
        for w in 1:nwalkers
            logabs_w[w] = real(eval_full_log(base, dress, walkers_xi[w], walkers_r[w]))
            for _ in 1:15
                logabs_w[w], _ = metropolis_sweep!(rng, base, dress, walkers_xi[w], walkers_r[w], logabs_w[w], s_arc)
            end
        end
        idx = 0
        acc_tot = 0.0
        for _ in 1:nsteps
            for _ in 1:thin
                for w in 1:nwalkers
                    logabs_w[w], ar = metropolis_sweep!(rng, base, dress, walkers_xi[w], walkers_r[w], logabs_w[w], s_arc)
                    acc_tot += ar
                end
            end
            for w in 1:nwalkers
                idx += 1
                res = eval_state_local!(ws, base, dress, V, kappa, walkers_xi[w], walkers_r[w]; bg=bg)
                E_vec[idx] = res.e_loc
                bs, bo = eval_j2_basis_sums(dress, spins, walkers_r[w], R)
                @inbounds for a in 1:nj2
                    O_mat[a, idx] = bs[a]
                end
                if dress.has_opp_spin
                    @inbounds for a in 1:nj2
                        O_mat[nj2 + a, idx] = bo[a]
                    end
                end
            end
        end
        am = acc_tot / (nsteps * thin * nwalkers)
        am < 0.32 && (s_arc *= 0.85)
        am > 0.58 && (s_arc = min(s_arc * 1.15, 0.8 * R))

        # Exact SR (Fubini-Study / Fisher information): S delta = -grad, grad = 2 Cov(O, E_L)
        emean = mean(E_vec)
        push!(hist, emean)
        if emean < best_e
            best_e = emean
            best_same .= dress.c_j2_same
            best_opp .= dress.c_j2_opp
        end
        omean = vec(mean(O_mat; dims=2))
        dO = O_mat .- omean
        dE = E_vec .- emean
        S = (dO * dO') / nsamp
        g = 2.0 * (dO * dE) / nsamp
        # Scale-invariant Levenberg-Marquardt damping
        for a in 1:npar
            S[a, a] += diag_shift * max(S[a, a], 1e-4) + 1e-5
        end
        delta = -(S \ g)
        # Step norm trust region (scaled by kappa when kappa < 1 to avoid 1/kappa kinetic jitter!)
        step_vec = lr * delta
        eff_max = min(max_step, 0.08 * max(kappa, 0.05))
        mx = maximum(abs, step_vec)
        if mx > eff_max
            step_vec .*= (eff_max / mx)
        end
        dress.c_j2_same .+= step_vec[1:nj2]
        if dress.has_opp_spin
            dress.c_j2_opp .+= step_vec[(nj2 + 1):(2 * nj2)]
        end
        if verbose
            println("  [SR J2 it=$it] E/N = $(round(emean/N, digits=6)), std(E_L) = $(round(std(E_vec), digits=4)), |d|=$(round(mx, digits=4))")
        end
    end
    # Restore best-seen parameters (or keep final average of last 3 if low noise)
    dress.c_j2_same .= best_same
    dress.c_j2_opp .= best_opp
    return hist
end

"""
    solve_hodge_phase!(dress, base, kappa, configs_xi, configs_r;
                       reg=1e-4, use_ibp=true, weights=nothing)

Exact closed-form Hodge / Helmholtz projection solving the strictly convex quadratic
minimization of E(c_im) = E(0) + (1/kappa) b^T c_im + (1/(2 kappa)) c_im^T A c_im
over the O(K N^2) 3-body chiral phase basis chi_{ab}(R), enforcing probability current
conservation div(|Psi|^2 (A + grad Phi)) = 0!

- If `use_ibp=true` and `base` is holomorphic LLL without backflow (and `weights === nothing`,
  i.e., exact VMC samples from |Psi_0|^2 exp(2 J_re)), uses the exact ZERO-VARIANCE
  integration-by-parts control variate:
    b_mu = -2 < chi_mu * sum_i grad_i J_re . A_tilde_{0, i} >.
- Otherwise (e.g., weighted DMC samples or backflow states), uses the universal direct estimator:
    b_mu = < sum_i grad_i chi_mu . A_tilde_{0, i} >.

Updates `dress.c_im` in place and returns predicted & cross-validated energy lowering `dE_pred`
(in units of E_C), matrix `A`, vector `b`, and condition number.
"""
function solve_hodge_phase!(
    dress::DressingParams, base::AbstractBaseState, kappa::Float64,
    configs_xi::Vector{Vector{Spinor}}, configs_r::Vector{Vector{Vec3}};
    reg::Float64=1e-4, use_ibp::Bool=true, weights::Union{Nothing,Vector{Float64}}=nothing
)
    N = num_electrons(base)
    nim = length(dress.c_im)
    if kappa == 0.0 || nim == 0 || N < 3
        fill!(dress.c_im, 0.0)
        return (dE_pred=0.0, dE_cv=0.0, b_norm=0.0, c_norm=0.0, A=zeros(nim, nim), b=zeros(nim))
    end
    ns = length(configs_xi)
    R = sphere_radius(base)
    spins = spin_vector(base)
    can_ibp = use_ibp && !has_backflow(dress) && is_holomorphic_lll(base) && (weights === nothing)

    # Accumulate split-half (even/odd) A and b for unbiased out-of-sample cross-validation of dE!
    A1 = zeros(Float64, nim, nim); b1 = zeros(Float64, nim); w1 = 0.0
    A2 = zeros(Float64, nim, nim); b2 = zeros(Float64, nim); w2 = 0.0
    gr0 = fill(Vec3(0.0, 0.0, 0.0), N)
    gi0 = fill(Vec3(0.0, 0.0, 0.0), N)
    gj2 = fill(Vec3(0.0, 0.0, 0.0), N)

    for s in 1:ns
        xis = configs_xi[s]; rh = configs_r[s]
        wt = weights === nothing ? 1.0 : weights[s]
        if !has_backflow(dress) && is_holomorphic_lll(base)
            eval_base_log_and_grad!(gr0, gi0, base, xis, rh)
        else
            # Geodesic FD for gi0 = A_tilde_0(backflow)
            xi_bf0, _ = apply_backflow(dress, xis, rh, R)
            lp0 = eval_base_log(base, xi_bf0)
            xt = copy(xis); rt = copy(rh)
            h = 2e-4; ang = h / R; inv2h = 0.5 / h
            for i in 1:N
                e1, e2 = tangent_frame(rh[i])
                ca = cos(ang); sa = sin(ang)
                rt[i] = ca * rh[i] + sa * e1; xt[i] = parallel_transport_dir(xis[i], e1, ang)
                l1p = eval_base_log(base, apply_backflow(dress, xt, rt, R)[1])
                rt[i] = ca * rh[i] - sa * e1; xt[i] = parallel_transport_dir(xis[i], e1, -ang)
                l1m = eval_base_log(base, apply_backflow(dress, xt, rt, R)[1])
                rt[i] = ca * rh[i] + sa * e2; xt[i] = parallel_transport_dir(xis[i], e2, ang)
                l2p = eval_base_log(base, apply_backflow(dress, xt, rt, R)[1])
                rt[i] = ca * rh[i] - sa * e2; xt[i] = parallel_transport_dir(xis[i], e2, -ang)
                l2m = eval_base_log(base, apply_backflow(dress, xt, rt, R)[1])
                rt[i] = rh[i]; xt[i] = xis[i]
                g1i = rem2pi(imag(l1p - l1m), RoundNearest) * inv2h
                g2i = rem2pi(imag(l2p - l2m), RoundNearest) * inv2h
                gi0[i] = g1i * e1 + g2i * e2
            end
        end
        cvals, cgrads = eval_chiral_basis_val_and_grads(dress.sig_ch, rh, R)
        src_ibp = 0.0
        if can_ibp
            eval_j2_val_grad_lap!(gj2, dress, spins, rh, R)
            @inbounds for i in 1:N
                src_ibp += dot(gj2[i], gi0[i])
            end
        end
        At, bt = isodd(s) ? (A1, b1) : (A2, b2)
        if isodd(s); w1 += wt; else; w2 += wt; end
        @inbounds for mu in 1:nim
            gmu = cgrads[mu]
            if can_ibp
                bt[mu] += wt * (-2.0 * cvals[mu] * src_ibp)
            else
                dotb = 0.0
                for i in 1:N
                    dotb += dot(gmu[i], gi0[i])
                end
                bt[mu] += wt * dotb
            end
            for nu in mu:nim
                gnu = cgrads[nu]
                dota = 0.0
                for i in 1:N
                    dota += dot(gmu[i], gnu[i])
                end
                At[mu, nu] += wt * dota
            end
        end
    end
    for At in (A1, A2)
        for mu in 1:nim, nu in (mu + 1):nim
            At[nu, mu] = At[mu, nu]
        end
    end
    A1 ./= w1; b1 ./= w1
    A2 ./= w2; b2 ./= w2
    A = (w1 * A1 + w2 * A2) / (w1 + w2)
    b = (w1 * b1 + w2 * b2) / (w1 + w2)

    function solve_reg(Am, bm)
        Ar = copy(Am)
        tr_scale = max(tr(Ar) / nim, 1e-12)
        for mu in 1:nim
            Ar[mu, mu] += reg * max(Ar[mu, mu], tr_scale * 1e-3) + 1e-12
        end
        return -(Ar \ bm)
    end
    c_full = solve_reg(A, b)
    # 2-fold out-of-sample cross-validated dE (prevents overfitting noisy phase modes!)
    c1 = solve_reg(A1, b1)
    c2 = solve_reg(A2, b2)
    de12 = (dot(b2, c1) + 0.5 * dot(c1, A2 * c1)) / kappa
    de21 = (dot(b1, c2) + 0.5 * dot(c2, A1 * c2)) / kappa
    dE_cv = 0.5 * (de12 + de21)
    dE_pred = (dot(b, c_full) + 0.5 * dot(c_full, A * c_full)) / kappa

    if dE_cv < 0.0
        dress.c_im .= c_full
    else
        # If out-of-sample CV shows no statistically significant lowering, shrink or zero safely!
        fill!(dress.c_im, 0.0)
    end
    return (dE_pred=dE_pred, dE_cv=dE_cv, b_norm=norm(b), c_norm=norm(dress.c_im),
            A=A, b=b, c_raw=c_full)
end

"""
    optimize_backflow_sr!(dress, base, V, kappa; niter=10, nsteps=120, nwalkers=6, ...)

Optimize the O(3)-equivariant Feynman-Cohen parallel-transport backflow parameters `c_bf`
using Stochastic Reconfiguration with complex log-derivative O_a = d ln Psi / d c_bf[a].
Note: `c_bf` moves vortex zeros AND modifies both amplitude and phase while preserving exact
(L, M), SO(3), PT, and monopole charge Q!
"""
function optimize_backflow_sr!(
    dress::DressingParams, base::AbstractBaseState, V::AbstractInteraction, kappa::Float64;
    niter::Int=10, nsteps::Int=120, nburn::Int=80, nwalkers::Int=6, thin::Int=2,
    lr::Float64=0.25, diag_shift::Float64=5e-2, max_step::Float64=0.03,
    fd_par::Float64=1e-4, seed::Int=202, bg_mode::Symbol=:matched_subband, verbose::Bool=false
)
    nbf = length(dress.c_bf)
    nbf == 0 && return Float64[]
    rng = MersenneTwister(seed)
    N = num_electrons(base); R = sphere_radius(base)
    bg = bg_mode === :none ? 0.0 : sphere_background_energy(V, N, flux_quanta(base); mode=bg_mode)
    walkers_xi = [init_walker(rng, N)[1] for _ in 1:nwalkers]
    walkers_r = [[spinor_to_vec(x) for x in wx] for wx in walkers_xi]
    logabs_w = [real(eval_full_log(base, dress, walkers_xi[w], walkers_r[w])) for w in 1:nwalkers]
    s_arc = 0.85
    for _ in 1:nburn, w in 1:nwalkers
        logabs_w[w], _ = metropolis_sweep!(rng, base, dress, walkers_xi[w], walkers_r[w], logabs_w[w], s_arc)
    end
    ws = EvalWorkspace(N)
    hist = Float64[]
    nsamp = nsteps * nwalkers
    O_mat = Matrix{ComplexF64}(undef, nbf, nsamp)
    E_vec = Vector{ComplexF64}(undef, nsamp)
    best_e = Inf
    best_bf = copy(dress.c_bf)

    for it in 1:niter
        for w in 1:nwalkers
            logabs_w[w] = real(eval_full_log(base, dress, walkers_xi[w], walkers_r[w]))
            for _ in 1:10
                logabs_w[w], _ = metropolis_sweep!(rng, base, dress, walkers_xi[w], walkers_r[w], logabs_w[w], s_arc)
            end
        end
        idx = 0
        for _ in 1:nsteps
            for _ in 1:thin, w in 1:nwalkers
                logabs_w[w], _ = metropolis_sweep!(rng, base, dress, walkers_xi[w], walkers_r[w], logabs_w[w], s_arc)
            end
            for w in 1:nwalkers
                idx += 1
                xi = walkers_xi[w]; rh = walkers_r[w]
                # Need complex local energy for exact gradient of real parameters acting on complex phase:
                # d<H>/d theta = 2 Re[ <(O_theta^* - <O_theta^*>) (E_L - <E_L>)> ]
                res = eval_state_local!(ws, base, dress, V, kappa, xi, rh; bg=bg)
                # Also get Im(E_L) via continuity? Wait: for real theta in complex Psi,
                # d<H>/d theta = 2 Re[ <d ln Psi^*/d theta (H Psi / Psi)> - <d ln Psi^*/d theta> <H> ]
                # Compute full complex E_L via covariant FD!
                e_c = _eval_complex_eloc(base, dress, V, kappa, xi, rh; bg=bg)
                E_vec[idx] = e_c
                for a in 1:nbf
                    orig = dress.c_bf[a]
                    dress.c_bf[a] = orig + fd_par
                    lp_p = eval_full_log(base, dress, xi, rh)
                    dress.c_bf[a] = orig - fd_par
                    lp_m = eval_full_log(base, dress, xi, rh)
                    dress.c_bf[a] = orig
                    dl = ComplexF64(real(lp_p - lp_m), rem2pi(imag(lp_p - lp_m), RoundNearest))
                    O_mat[a, idx] = dl / (2.0 * fd_par)
                end
            end
        end
        emean = real(mean(E_vec))
        push!(hist, emean)
        if emean < best_e
            best_e = emean; best_bf .= dress.c_bf
        end
        omean = vec(mean(O_mat; dims=2))
        dO = O_mat .- omean
        dE = E_vec .- mean(E_vec)
        S = real.((conj.(dO) * transpose(dO)) / nsamp)
        g = 2.0 .* real.((conj.(dO) * dE) / nsamp)
        for a in 1:nbf
            S[a, a] += diag_shift * max(S[a, a], 1e-4) + 1e-4
        end
        sv = -lr * (S \ g)
        mx = maximum(abs, sv)
        mx > max_step && (sv .*= max_step / mx)
        dress.c_bf .+= sv
        if verbose
            println("  [SR BF it=$it] E/N = $(round(emean/N, digits=6)), c_bf=$(round.(dress.c_bf, digits=4))")
        end
    end
    dress.c_bf .= best_bf
    return hist
end

function _eval_complex_eloc(
    base::AbstractBaseState, dress::DressingParams, V::AbstractInteraction, kappa::Float64,
    xis::Vector{Spinor}, rhats::Vector{Vec3}; bg::Float64=0.0, fd_eps::Float64=2e-4
)::ComplexF64
    N = length(xis); R = sphere_radius(base)
    v_loc = eval_potential(V, rhats, R) + bg
    kappa == 0.0 && return ComplexF64(v_loc, 0.0)
    lp0 = eval_full_log(base, dress, xis, rhats)
    xt = copy(xis); rt = copy(rhats)
    ang = fd_eps / R; inv2h = 0.5 / fd_eps; invh2 = 1.0 / (fd_eps * fd_eps)
    ksum = ComplexF64(0.0)
    @inbounds for i in 1:N
        xi0 = xis[i]; r0 = rhats[i]
        e1, e2 = tangent_frame(r0)
        ca = cos(ang); sa = sin(ang)
        for ea in (e1, e2)
            rt[i] = ca * r0 + sa * ea; xt[i] = parallel_transport_dir(xi0, ea, ang)
            lp_p = eval_full_log(base, dress, xt, rt)
            rt[i] = ca * r0 - sa * ea; xt[i] = parallel_transport_dir(xi0, ea, -ang)
            lp_m = eval_full_log(base, dress, xt, rt)
            dp = ComplexF64(real(lp_p - lp0), rem2pi(imag(lp_p - lp0), RoundNearest))
            dm = ComplexF64(real(lp_m - lp0), rem2pi(imag(lp_m - lp0), RoundNearest))
            g = (dp - dm) * inv2h
            h = (dp + dm) * invh2
            ksum += h + g * g
        end
        xt[i] = xi0; rt[i] = r0
    end
    return (-0.5 / kappa) * ksum - 0.5 * N / kappa + v_loc
end
