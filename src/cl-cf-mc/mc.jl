# Metropolis Monte Carlo for CF states on the sphere, with a multi-state guide function.
#
# Sampled density: G(x) = Σ_k w_k |Ψ_k(x)|², where Ψ_0 is the reference determinant (ground state)
# and Ψ_k (k ≥ 1) are states obtained by replacing rows of the reference matrix (CF excitons):
#   Ψ_k / Ψ_0 = Σ_t c_t · det(A with row h_t replaced by extra row e_t)/det(A) = Σ_t c_t (B[e_t,:] · A⁻¹[:,h_t])
# (matrix-determinant lemma). Expectation values: <O>_k = Σ_x (|Ψ_k|²/G) O / Σ_x (|Ψ_k|²/G).
# With only k=0 this is plain Metropolis sampling of |Ψ_0|².

using Random
using WignerSymbols: clebschgordan

struct ExcState
    label::String
    L::Int                              # total angular momentum (-1 if not an L eigenstate by construction)
    terms::Vector{Tuple{Float64,Int,Int}}   # (coefficient, extra-row index e, reference-row index h)
end

"""CF-exciton states with L_z = 0 for a spec built by `cf_ground_with_exciton_rows`: a CF removed from
ΛL n-1 (orbital m) and placed in ΛL n (same m), combined with Clebsch–Gordan coefficients into total L
(JK review, refs/jain-1997-lll-cond-mat-9704031, Sec. III.E 'Neutral excitons', χ_L^{exciton}).
`holephase=true` multiplies by (-1)^{l_h+m}, the standard phase of a hole state (h†_{m̃} = (-1)^{l_h-m̃} c_{-m̃});
which phase is correct for the orbital conventions here is decided by the exact L test in the test suite.
Also returns the stretched single-determinant state (L = L_z = l_h + l_e: qh at the south pole, qp at the north)."""
function exciton_states(spec::CFSpec; holephase::Bool=true, Ls=nothing)
    ks = unique(first.(spec.extra)); length(ks) == 1 || error("extra rows must be one ΛL")
    ke = ks[1]; kh = ke - 1
    twolh = spec.twoq + 2kh; twole = spec.twoq + 2ke
    lh = twolh // 2; le = twole // 2
    hidx = Dict(o => i for (i, o) in enumerate(spec.rows))
    eidx = Dict(o => i for (i, o) in enumerate(spec.extra))
    Lmax = Int(lh + le)
    # L = 1 is excluded by default: its LLL projection vanishes identically (checked in the test suite)
    Ls === nothing && (Ls = 2:Lmax)
    states = ExcState[]
    for L in Ls
        terms = Tuple{Float64,Int,Int}[]
        for tm in -twolh:2:twolh
            m = tm // 2
            c = Float64(clebschgordan(le, m, lh, -m, L, 0))
            c == 0 && continue
            holephase && isodd(Int(lh + m)) && (c = -c)
            push!(terms, (c, eidx[(ke, tm)], hidx[(kh, tm)]))
        end
        push!(states, ExcState("exciton L=$L", L, terms))
    end
    # stretched state: hole at m = -l_h (south pole of the top ΛL ... L_z = +l_h), CF at m = +l_e
    # For reverse flux (sgn = -1) the Möller–Simon orbital labelled m has L_z = -m (derivative counting),
    # so the stretched state uses the mirrored labels.
    s = spec.sgn
    push!(states, ExcState("stretched L=$Lmax", Lmax, [(1.0, eidx[(ke, s * twole)], hidx[(kh, -s * twolh)])]))
    states
end

# ----------------------------------------------------------------------------------------------
# Interactions

"""A pair interaction V(r) on the chord distance r (in ℓ_B, energies in E_C) with its background term.
`V` is called on r > 0; `bgmean(R)` = (1/(4πR²)) ∫ dA V(chord) = (1/(2R²)) ∫_0^{2R} V(r) r dr."""
struct PairInteraction{F,G}
    name::String
    V::F
    bgmean::G
end

coulomb_interaction() = PairInteraction("coulomb", r -> 1 / r, R -> 1 / R)

"""Total interaction energy (in E_C) of N electrons + uniform neutralising background on the sphere of
radius R (ℓ_B): Σ_{i<j} V(r_ij) - (N²/2) ⟨V⟩_sphere. For Coulomb the background term is -N²/(2R)
(electron–background -N²/R plus background–background +N²/(2R)), as in the JK review Sec. III.B and
Davenport–Simon Sec. III.A."""
function total_energy(I::PairInteraction, u, v, R)
    N = length(u); s = 0.0
    @inbounds for i in 1:N, j in i+1:N
        s += I.V(2R * abs(u[i] * v[j] - u[j] * v[i]))
    end
    s - N^2 / 2 * I.bgmean(R)
end

function pair_sums(Is, u, v, R)
    N = length(u); out = zeros(length(Is))
    @inbounds for i in 1:N, j in i+1:N
        r = 2R * abs(u[i] * v[j] - u[j] * v[i])
        for (a, I) in enumerate(Is)
            out[a] += I.V(r)
        end
    end
    for (a, I) in enumerate(Is)
        out[a] -= N^2 / 2 * I.bgmean(R)
    end
    out
end

# ----------------------------------------------------------------------------------------------
# Walker

mutable struct Walker
    spec::CFSpec
    W::CFWork{Float64}        # workspace for proposals
    x::Matrix{Float64}        # 3 × N unit vectors
    u::Vector{ComplexF64}
    v::Vector{ComplexF64}
    states::Vector{ExcState}
    w::Vector{Float64}        # guide weights, length 1 + nstates (w[1] for Ψ_0)
    hcols::Vector{Int}        # distinct reference rows h used by the states
    logG::Float64             # log guide at the current configuration
    ratios::Vector{ComplexF64}  # Ψ_k/Ψ_0 at the current configuration (k = 1..nstates)
    step::Float64
    nacc::Int
    nprop::Int
end

function randpoint(rng)
    z = 2rand(rng) - 1; φ = 2π * rand(rng); s = sqrt(1 - z^2)
    (s * cos(φ), s * sin(φ), z)
end

"""Evaluate log guide and ratios at (u,v) using workspace W. Returns (logG, logabsΨ0, ratios)."""
function evaluate(W::CFWork, states, w, hcols, u, v)
    fill_matrices!(W, u, v)
    F = lu!(W.A; check=false)
    issuccess(F) || return (-Inf, -Inf, ComplexF64[])
    ld = logabsdet(F)[1]
    l0 = ld + logjastrow(u, v, W.spec.p)
    isempty(states) && return (2l0, l0, ComplexF64[])
    N = W.spec.N
    E = zeros(ComplexF64, N, length(hcols))
    for (c, h) in enumerate(hcols)
        E[h, c] = 1
    end
    Ainv_cols = F \ E               # A⁻¹[:, h] for the needed h
    col = Dict(h => c for (c, h) in enumerate(hcols))
    ratios = zeros(ComplexF64, length(states))
    for (k, st) in enumerate(states)
        acc = zero(ComplexF64)
        for (c, e, h) in st.terms
            acc += c * dot(conj(view(W.B, e, :)), view(Ainv_cols, :, col[h]))
        end
        ratios[k] = acc
    end
    g = w[1]
    for k in eachindex(ratios)
        g += w[k+1] * abs2(ratios[k])
    end
    (2l0 + log(g), l0, ratios)
end

function Walker(spec::CFSpec, states::Vector{ExcState}, rng; step=0.5)
    N = spec.N
    W = CFWork(Float64, spec)
    hcols = sort(unique(h for st in states for (_, _, h) in st.terms))
    w = ones(1 + length(states))
    x = zeros(3, N); u = zeros(ComplexF64, N); v = zeros(ComplexF64, N)
    for attempt in 1:1000
        for j in 1:N
            x[:, j] .= randpoint(rng)
            u[j], v[j] = spinor_from_xyz(x[:, j]...)
        end
        lg, _, r = evaluate(W, states, w, hcols, u, v)
        if isfinite(lg)
            return Walker(spec, W, x, u, v, states, w, hcols, lg, r, step, 0, 0)
        end
    end
    error("could not find a configuration with nonzero amplitude")
end

"Propose moving particle j by an isotropic Gaussian kick of size `step` (chord units of the unit sphere)."
function move!(wk::Walker, j, rng)
    xo = wk.x[1, j], wk.x[2, j], wk.x[3, j]
    y1 = xo[1] + wk.step * randn(rng); y2 = xo[2] + wk.step * randn(rng); y3 = xo[3] + wk.step * randn(rng)
    nrm = sqrt(y1^2 + y2^2 + y3^2)
    y1 /= nrm; y2 /= nrm; y3 /= nrm
    uo, vo = wk.u[j], wk.v[j]
    un, vn = spinor_from_xyz(y1, y2, y3)
    wk.u[j] = un; wk.v[j] = vn
    lg, _, r = evaluate(wk.W, wk.states, wk.w, wk.hcols, wk.u, wk.v)
    wk.nprop += 1
    if isfinite(lg) && log(rand(rng)) < lg - wk.logG
        wk.x[1, j] = y1; wk.x[2, j] = y2; wk.x[3, j] = y3
        wk.logG = lg; wk.ratios = r; wk.nacc += 1
        return true
    else
        wk.u[j] = uo; wk.v[j] = vo
        return false
    end
end

function sweep!(wk::Walker, rng)
    for j in 1:wk.spec.N
        move!(wk, j, rng)
    end
end

"Recompute the guide at the current configuration (after changing weights)."
function refresh!(wk::Walker)
    lg, _, r = evaluate(wk.W, wk.states, wk.w, wk.hcols, wk.u, wk.v)
    wk.logG = lg; wk.ratios = r
    wk
end

"""Per-configuration weights |Ψ_k|²/G for k = 0..nstates (k=0 the reference state)."""
function state_weights(wk::Walker)
    g = wk.w[1] + sum(wk.w[k+1] * abs2(wk.ratios[k]) for k in eachindex(wk.ratios); init=0.0)
    out = Vector{Float64}(undef, 1 + length(wk.ratios))
    out[1] = 1 / g
    for k in eachindex(wk.ratios)
        out[k+1] = abs2(wk.ratios[k]) / g
    end
    out
end

# ----------------------------------------------------------------------------------------------
# Running a chain

"""Run one Markov chain. Returns a NamedTuple with bins: `wsum[k, b]` = Σ_{sweeps in bin} weight_k,
`wV[a, k, b]` = Σ weight_k · E_a (E_a the total energy with interaction a, in E_C), and acceptance.
Equilibration: `neq` sweeps (step size tuned to ~50% acceptance; guide weights set from
<|Ψ_k/Ψ_0|²> measured under |Ψ_0|² in the first half)."""
function run_chain(spec::CFSpec, states::Vector{ExcState}, Is::Vector{<:PairInteraction};
                   nsweeps::Int, neq::Int, binsize::Int=10, seed::Integer=1, step=0.3,
                   w=nothing, progress=nothing, time_budget=nothing, nbins=64)
    rng = Xoshiro(seed)
    wk = Walker(spec, states, rng; step=step)
    R = sqrt(spec.twoQ / 2)
    ns = length(states)
    if w === nothing
        wk.w .= 0.0; wk.w[1] = 1.0
    else
        wk.w .= w
    end
    refresh!(wk)
    # equilibration with step adaptation
    acc_r = zeros(ns)
    nmeas = 0
    for s in 1:neq
        a0, p0 = wk.nacc, wk.nprop
        sweep!(wk, rng)
        f = (wk.nacc - a0) / (wk.nprop - p0)
        wk.step *= f > 0.5 ? 1.05 : 0.95
        wk.step = clamp(wk.step, 1e-3, 2.0)
        if w === nothing && ns > 0 && s > neq ÷ 4 && s <= neq ÷ 2
            acc_r .+= abs2.(wk.ratios); nmeas += 1
        end
        if w === nothing && ns > 0 && s == neq ÷ 2
            # weights: each state contributes about equally to the guide
            wk.w[2:end] .= nmeas ./ max.(acc_r, 1e-300)
            refresh!(wk)
        end
    end
    if time_budget !== nothing
        # production length from the measured sweep time (same number of bins in every chain)
        t0 = time(); for _ in 1:5; sweep!(wk, rng); end; tsw = (time() - t0) / 5
        nsweeps = clamp(round(Int, time_budget / tsw), nbins, nsweeps)
        binsize = max(1, nsweeps ÷ nbins)
        nsweeps = binsize * nbins
    end
    wk.nacc = 0; wk.nprop = 0
    nb = nsweeps ÷ binsize
    wsum = zeros(1 + ns, nb)
    wV = zeros(length(Is), 1 + ns, nb)
    for b in 1:nb
        for _ in 1:binsize
            sweep!(wk, rng)
            ws = state_weights(wk)
            E = pair_sums(Is, wk.u, wk.v, R)
            @views wsum[:, b] .+= ws
            for a in eachindex(Is), k in 1:1+ns
                wV[a, k, b] += ws[k] * E[a]
            end
        end
        progress === nothing || progress(b, nb)
    end
    (wsum=wsum, wV=wV, acceptance=wk.nacc / wk.nprop, step=wk.step, w=copy(wk.w), binsize=binsize,
     nsweeps=nsweeps)
end

"""Run `nchains` independent chains on threads and concatenate their bins."""
function run_chains(spec, states, Is; nchains=Threads.nthreads(), seed=1, kw...)
    tasks = [Threads.@spawn run_chain(spec, states, Is; seed=seed * 1000 + c, kw...) for c in 1:nchains]
    rs = fetch.(tasks)
    (wsum=reduce(hcat, [r.wsum for r in rs]), wV=cat([r.wV for r in rs]...; dims=3),
     acceptance=sum(r.acceptance for r in rs) / length(rs), chains=rs, nchains=nchains,
     binsize=rs[1].binsize, nsweeps_total=sum(r.nsweeps for r in rs))
end

# ----------------------------------------------------------------------------------------------
# Fast path for the Laughlin state Ψ = Π_{i<j} (u_i v_j - u_j v_i)^m (identical to the CF state with
# n = 1, checked exactly in the test suite); a single-particle move costs O(N).

function run_laughlin_chain(N, m, Is; nsweeps, neq, binsize=10, seed=1, step=0.3)
    rng = Xoshiro(seed)
    twoQ = m * (N - 1); R = sqrt(twoQ / 2)
    x = zeros(3, N); u = zeros(ComplexF64, N); v = zeros(ComplexF64, N)
    for j in 1:N
        x[:, j] .= randpoint(rng); u[j], v[j] = spinor_from_xyz(x[:, j]...)
    end
    nacc = 0; nprop = 0
    function sw!()
        a = 0
        for j in 1:N
            y = (x[1, j] + step * randn(rng), x[2, j] + step * randn(rng), x[3, j] + step * randn(rng))
            nr = sqrt(sum(abs2, y)); y = y ./ nr
            un, vn = spinor_from_xyz(y...)
            d = 0.0
            @inbounds for l in 1:N
                l == j && continue
                d += log(abs(un * v[l] - u[l] * vn)) - log(abs(u[j] * v[l] - u[l] * v[j]))
            end
            if log(rand(rng)) < 2m * d
                x[:, j] .= y; u[j] = un; v[j] = vn; a += 1
            end
        end
        a
    end
    for s in 1:neq
        f = sw!() / N
        step = clamp(step * (f > 0.5 ? 1.05 : 0.95), 1e-3, 2.0)
    end
    nb = nsweeps ÷ binsize
    wsum = zeros(1, nb); wV = zeros(length(Is), 1, nb)
    for b in 1:nb, _ in 1:binsize
        nacc += sw!(); nprop += N
        E = pair_sums(Is, u, v, R)
        wsum[1, b] += 1
        wV[:, 1, b] .+= E
    end
    (wsum=wsum, wV=wV, acceptance=nacc / nprop, step=step, binsize=binsize, nsweeps=nsweeps)
end

function run_laughlin_chains(N, m, Is; nchains=Threads.nthreads(), seed=1, kw...)
    tasks = [Threads.@spawn run_laughlin_chain(N, m, Is; seed=seed * 1000 + c, kw...) for c in 1:nchains]
    rs = fetch.(tasks)
    (wsum=reduce(hcat, [r.wsum for r in rs]), wV=cat([r.wV for r in rs]...; dims=3),
     acceptance=sum(r.acceptance for r in rs) / length(rs), chains=rs, nchains=nchains, binsize=rs[1].binsize,
     nsweeps_total=sum(r.nsweeps for r in rs))
end
