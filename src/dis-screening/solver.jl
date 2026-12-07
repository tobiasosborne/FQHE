# Nonlinear Thomas–Fermi screening on a periodic grid.
#
# Dimensionless units: lengths in ℓ_B, energies in E_C (dictionary), unless the caller uses another
# consistent pair (the kernel below then needs the matching prefactor `pref`).
#
# Discretised functional (energy per area times 2πℓ²; mean over cells i = 1..N):
#   G[ν] = (1/N) Σ_i [ F(ν_i) + ½ ν_i ψ_i + V_i ν_i ],   ψ = W ⋆ ν,  W(q) = p·F_ff(q)/q, W(0)=0,
# subject to (1/N) Σ ν_i = ν̄ (neutrality: the q=0 Coulomb term is cancelled by the background).
# p = 1 in (ℓ_B, E_C) units, since V(q) = 2π F(q)/(qℓ) E_C ℓ² and n = ν/(2πℓ²).
# KKT: ∃λ with λ − ψ_i − V_i ∈ ∂F̃(ν_i) ∀i, where ∂F̃(ν) := ∂(F + cν²/2 + I_box)(ν) − cν (convex
# subdifferential of the shifted local term, shifted back; c = weak-convexity constant, H4).
#
# Convergence certificate (nodes/dis-screening.md, "Convergence certificate"): under H4 the
# mean-constrained proximal-gradient map T is a contraction with factor κ = 1 − t(W_min − c) on the
# hyperplane mean(ν) = ν̄, so ‖ν − ν*‖₂ ≤ (‖ν − T(ν)‖₂ + floating-point terms)/(1 − κ).

using FFTW, LinearAlgebra

struct Grid
    Nx::Int; Ny::Int
    Lx::Float64; Ly::Float64
end
cellsize(g::Grid) = (g.Lx / g.Nx, g.Ly / g.Ny)
coords(g::Grid) = ((0:g.Nx-1) .* (g.Lx / g.Nx), (0:g.Ny-1) .* (g.Ly / g.Ny))

"Wavevector magnitudes on the rfft layout (size (Nx÷2+1, Ny))."
function qgrid(g::Grid)
    qx = 2π .* (0:g.Nx÷2) ./ g.Lx
    qy = 2π .* fftfreq(g.Ny, g.Ny) ./ g.Ly
    [sqrt(a^2 + b^2) for a in qx, b in qy]
end

"Coulomb kernel W(q) = pref·F(q)/q on the rfft layout, W(0) = 0."
function kernel(g::Grid; formfactor=q -> 1.0, pref=1.0)
    Q = qgrid(g)
    W = similar(Q)
    for i in eachindex(Q)
        W[i] = Q[i] == 0 ? 0.0 : pref * formfactor(Q[i]) / Q[i]
    end
    W
end

"""
    kernel_bounds(W) -> (Wmin, Wmax)

Extreme multipliers over EVERY nonzero mode of the grid (all rfft entries except q = 0; together
with Hermitian symmetry these are all eigenvalues of the circulant Hartree operator on mean-zero
vectors). Errors if any nonzero-mode multiplier is non-finite or ≤ 0: the H4 bound (and the
contraction certificate) needs W(q) > 0 for every retained q ≠ 0.
"""
function kernel_bounds(W::AbstractMatrix)
    Wmin = Inf; Wmax = -Inf
    for I in CartesianIndices(W)
        I == CartesianIndex(1, 1) && continue
        w = W[I]
        isfinite(w) || error("Hartree multiplier W(q) not finite at rfft index $(Tuple(I))")
        w > 0 || error("Hartree multiplier W(q) = $w ≤ 0 at rfft index $(Tuple(I)): " *
                       "the functional need not be convex (H4 requires W(q) > 0 for every q ≠ 0)")
        Wmin = min(Wmin, w); Wmax = max(Wmax, w)
    end
    isfinite(Wmin) || error("grid has no nonzero mode")
    Wmin, Wmax
end

"Fang–Howard thickness form factor F(q) for envelope parameter b (dictionary F(q); x = q/b)."
fang_howard(b) = q -> (x = q / b; (1 + 9x / 8 + 3x^2 / 8) / (1 + x)^3)

struct Convolver
    W::Matrix{Float64}
    pf::Any; pb::Any
    buf::Matrix{ComplexF64}
end
function Convolver(g::Grid, W)
    x = zeros(g.Nx, g.Ny)
    pf = plan_rfft(x); buf = pf * x
    pb = plan_irfft(buf, g.Nx)
    Convolver(W, pf, pb, buf)
end
function apply!(out, C::Convolver, ν)
    mul!(C.buf, C.pf, ν)
    C.buf .*= C.W
    mul!(out, C.pb, C.buf)
    out
end

# ---- compensated summation (Neumaier) -------------------------------------------------------
"Neumaier-compensated sum: error ≤ 2u|Σx| + O(N u²) Σ|x| (u = eps/2)."
function nsum(v)
    s = 0.0; comp = 0.0
    @inbounds for x in v
        t = s + x
        comp += abs(s) >= abs(x) ? (s - t) + x : (x - t) + s
        s = t
    end
    s + comp
end

# ---- proximal map of Φ(ν) = F(ν) + (c/2)ν² with step t (plus box), elementwise ------------------
struct ProxTable
    ν::Vector{Float64}
    B::Vector{Float64}      # sorted thresholds [GR1, GL2, GR2, …, GL_{K+1}]
    a::Vector{Float64}      # segment k: ν = (y − a_k)·inv_k
    inv::Vector{Float64}
    aabs::Vector{Float64}   # magnitude of the terms entering a_k (rounding model)
end
function ProxTable(ef::EnergyFunction, t::Float64, c::Float64)
    K = nseg(ef); ν = ef.ν
    G(k, m) = ν[k] * (1 + t * c) + t * m
    B = Float64[]
    for k in 1:K
        push!(B, G(k, ef.μR[k]), G(k + 1, ef.μL[k+1]))
    end
    issorted(B) || error("prox thresholds not monotone: t·c too large or table broken")
    a = [t * ef.μR[k] - t * slope(ef, k) * ν[k] for k in 1:K]
    aabs = [t * abs(ef.μR[k]) + t * abs(slope(ef, k) * ν[k]) for k in 1:K]
    inv = [1 / (1 + t * c + t * slope(ef, k)) for k in 1:K]
    ProxTable(copy(ν), B, a, inv, aabs)
end
@inline function prox1(P::ProxTable, y::Float64)
    j = searchsortedlast(P.B, y)
    if iseven(j)
        return P.ν[j÷2+1], 0.0
    else
        k = (j + 1) ÷ 2
        return (y - P.a[k]) * P.inv[k], P.inv[k]
    end
end
"First-order rounding bound for prox1(P, s) (s itself already rounded; pinned cells are exact)."
@inline function prox1_err(P::ProxTable, s::Float64, out::Float64)
    j = searchsortedlast(P.B, s)
    iseven(j) && return 0.0
    k = (j + 1) ÷ 2
    ε = eps(Float64)
    # s − a (1 rounding), a_k (≤ 3 roundings of its terms), ·inv (1), inv itself (≤ 4 relative)
    2ε * ((abs(s) + abs(s - P.a[k]) + 3P.aabs[k]) * P.inv[k] + 5abs(out))
end

"""
    prox_mean!(out, P, y, ν̄, τ0; tol, compensated) -> τ

Mean-constrained prox: out_i = prox(y_i + τ) with τ such that mean(out) = ν̄ (Lagrange multiplier
of neutrality). m(τ) = mean prox(y + τ) is continuous, nondecreasing and piecewise linear, so
bracketed Newton terminates. With `compensated=true` the mean is summed with Neumaier's algorithm
and the iteration stops at |mean − ν̄| ≤ tol or when the bracket has shrunk to adjacent floats.
"""
function prox_mean!(out, P::ProxTable, y, ν̄, τ0; tol=1e-13, compensated=false)
    N = length(y)
    function h(τ)
        d = 0.0
        @inbounds for i in eachindex(y)
            v, dv = prox1(P, y[i] + τ)
            out[i] = v; d += dv
        end
        s = compensated ? nsum(out) : sum(out)
        s / N - ν̄, d / N
    end
    lo = -Inf; hi = Inf; τ = τ0; step = 1.0
    best = (Inf, τ0)
    for it in 1:400
        r, d = h(τ)
        abs(r) < best[1] && (best = (abs(r), τ))
        abs(r) <= tol * max(1.0, abs(ν̄)) && return τ
        r > 0 ? (hi = τ) : (lo = τ)
        if isfinite(lo) && isfinite(hi) && nextfloat(lo) >= hi
            τ = best[2]; h(τ); return τ          # bracket exhausted: float resolution reached
        end
        τn = d > 0 ? τ - r / d : NaN
        if !(lo < τn < hi)
            if isfinite(lo) && isfinite(hi)
                τn = (lo + hi) / 2
            else
                step = max(step, 2abs(r) / max(d, 1e-12), 1e-8) * 2
                τn = r > 0 ? τ - step : τ + step
            end
        end
        τ = τn
    end
    compensated && (τ = best[2]; h(τ); return τ)
    error("prox_mean!: no convergence (ν̄ outside the table range?)")
end

# ---- Euler–Lagrange residuals (diagnostics) ---------------------------------------------------
"Extremes of ∂F̃ over [v−δ, v+δ] ∩ box: (min of lower limits, max of upper limits)."
function subdiff_range(ef::EnergyFunction, v::Float64, δ::Float64)
    δ == 0 && return subdiff(ef, v)
    a = max(ef.ν[1], v - δ); b = min(ef.ν[end], v + δ)
    lo = Inf; hi = -Inf
    for p in (a, v, b)
        l, h = subdiff(ef, p); lo = min(lo, l); hi = max(hi, h)
    end
    k1 = searchsortedfirst(ef.ν, a); k2 = searchsortedlast(ef.ν, b)
    for k in k1:k2
        lo = min(lo, ef.μL[k], ef.μR[k]); hi = max(hi, ef.μL[k], ef.μR[k])
    end
    lo, hi
end

"""
    el_residual(ef, ν, u; δν=0) -> (res, λ)

DIAGNOSTIC of the local tables at FIXED field u = ψ + V (not a convergence certificate).
res = ½·max(0, max_i(u_i+lo_i) − min_i(u_i+hi_i)) with [lo_i, hi_i] = ∂F̃(ν_i): the smallest
sup-norm violation, over constant λ, of λ − u_i ∈ ∂F̃(ν_i). For a FEASIBLE ν (mean ν̄, inside the
box) with u = Wν + V, res = 0 (δν = 0, "strict") ⇔ ν is the minimiser (KKT, H4). With δν > 0
("local", relaxed) [lo_i, hi_i] is widened to the extremes of ∂F̃ over [ν_i − δν, ν_i + δν]; this
lets every cell move independently with the Hartree field frozen and the mean unconstrained, so
res_local = 0 does NOT imply that a nearby feasible ν satisfies the coupled KKT system (review
round 1, issue 1). Use `certify` for convergence.
"""
function el_residual(ef::EnergyFunction, ν, u; δν=0.0)
    mx = -Inf; mn = Inf
    @inbounds for i in eachindex(ν)
        lo, hi = subdiff_range(ef, ν[i], δν)
        mx = max(mx, u[i] + lo); mn = min(mn, u[i] + hi)
    end
    max(0.0, (mx - mn) / 2), (mx + mn) / 2
end

# ---- certificate ----------------------------------------------------------------------------
"""
Certificate of a candidate filling x for the mass-constrained problem (all norms over cells, no 1/N).

- `kappa`: contraction factor of T on the hyperplane, max_q≠0 |1 − t(W(q) − c)|.
- `fixed_point`: ‖x − x⁺‖₂ with x⁺ = T̃(x) the computed proximal-gradient image.
- `mean_err_in`, `mean_err_out`: mean(x) − ν̄ and mean(x⁺) − ν̄ (Neumaier sums).
- `eps_T`: modelled bound on ‖T̃(x) − T(x)‖₂ (floating point; see node file).
- `dist_in`: bound on ‖x − x*‖₂; `dist_out`: bound on ‖x⁺ − x*‖₂ (both ≥ sup-norm distance).
- `kkt_inf`, `kkt_2`: sup and ℓ2 norm of e, where λ − u_i(x⁺) + e_i ∈ ∂F̃(x⁺_i), λ = τ/t (energy units).
"""
struct Certificate
    kappa::Float64
    fixed_point::Float64
    mean_err_in::Float64
    mean_err_out::Float64
    eps_y::Float64
    eps_prox::Float64
    eps_T::Float64
    dist_in::Float64
    dist_out::Float64
    kkt_inf::Float64
    kkt_2::Float64
    λ::Float64
end

"""
    fft_err_model(N, Wmax, nx) -> bound on ‖fl(Kx) − Kx‖₂

First-order model for rfft → ·W → irfft: each transform has relative ℓ2 error ≤ log₂N·η,
η ≈ μ + γ₄(√2 + μ) ≈ 3.3·eps (Higham, Accuracy and Stability, 2nd ed., Thm 24.2, radix-2
Cooley–Tukey); a factor 2 safety is applied (FFTW uses other algorithms for N ≠ 2^k).
Checked against a BigFloat direct DFT in the tests. Not a rigorous interval bound.
"""
fft_err_model(N, Wmax, nx) = eps(Float64) * (14 * log2(max(N, 2)) + 4) * Wmax * nx

struct Workspace
    C::Convolver
    P::ProxTable
    V::Matrix{Float64}
    t::Float64
    c::Float64
    Wmin::Float64
    Wmax::Float64
    kappa::Float64
    ψ::Matrix{Float64}
    y::Matrix{Float64}
    xp::Matrix{Float64}
    ψp::Matrix{Float64}
end

"""
    certify!(ws, x0, ν̄, τ0; kkt=true, pre=true) -> (Certificate, τ)

With pre=true first sets x = T̃(x0) (one extra step), else x = x0. Computes x⁺ = T̃(x) into ws.xp (and ψ⁺ = W⋆x⁺ into ws.ψp when kkt=true), and the a-posteriori
bounds. Argument (exact arithmetic, H4 with c < W_min):
  T(x) = prox_{t(h + I_H)}(x − t((K − cI)x + V)) is κ-contractive on H = {mean = ν̄}; T(x) = T(x̂)
  for x̂ = x − (mean(x) − ν̄) (K kills constants, the prox absorbs constant shifts through τ);
  hence ‖x̂ − x*‖ ≤ ‖x̂ − T x̂‖/(1 − κ) ≤ (√N|e_in| + ‖x − T̃x‖ + ε_T)/(1 − κ).
"""
function certify!(ws::Workspace, x0::AbstractMatrix, ν̄::Float64, τ0::Float64; kkt=true, pre=true)
    N = length(x0); t = ws.t; c = ws.c; P = ws.P
    if pre
        # one preliminary step x = T̃(x0) with the compensated mean solve: removes the iterate's own
        # mean error (the bound below is then applied to x, whose mean is ν̄ to ~1e-16)
        apply!(ws.ψ, ws.C, x0)
        @. ws.y = x0 - t * (ws.ψ + ws.V - c * x0)
        τ0 = prox_mean!(ws.ψp, P, ws.y, ν̄, τ0; tol=2eps(Float64), compensated=true)
        x = copy(ws.ψp)
    else
        x = x0
    end
    apply!(ws.ψ, ws.C, x)
    @. ws.y = x - t * (ws.ψ + ws.V - c * x)
    τ = prox_mean!(ws.xp, P, ws.y, ν̄, τ0; tol=2eps(Float64), compensated=true)
    e_in = nsum(x) / N - ν̄
    e_out = nsum(ws.xp) / N - ν̄
    r2 = 0.0; ρsum = 0.0; ρ2 = 0.0
    nx2 = 0.0; nψ2 = 0.0; nV2 = 0.0; ny2 = 0.0
    @inbounds for i in eachindex(x)
        d = x[i] - ws.xp[i]; r2 += d * d
        s = ws.y[i] + τ
        # rounding of s = y + τ (prox is 1-Lipschitz) + rounding inside prox1
        ρ = prox1_err(P, s, ws.xp[i]) + eps(Float64) * abs(s)
        ρsum += ρ; ρ2 += ρ * ρ
        nx2 += x[i]^2; nψ2 += ws.ψ[i]^2; nV2 += ws.V[i]^2; ny2 += ws.y[i]^2
    end
    r = sqrt(r2)
    ε = eps(Float64)
    nx = sqrt(nx2)
    # y error: t·(FFT error) + rounding of the elementwise update
    eps_y = t * fft_err_model(N, ws.Wmax, nx) + 2ε * (nx + 2t * sqrt(nψ2) + 2t * sqrt(nV2) + 2t * c * nx + sqrt(ny2))
    # prox error at the computed y: per-cell rounding (ℓ2) + error of τ via the monotone ℓ1 argument
    # (all components of p(y+τ̃) − p(y+τ*) share a sign, so ‖·‖₂ ≤ ‖·‖₁ = N|m(τ̃) − ν̄|)
    mean_sum_err = 4ε * (abs(ν̄) + abs(e_out)) + N * ε^2 * (nsum(abs.(ws.xp)) / N)
    δm = abs(e_out) + mean_sum_err + ρsum / N          # ≥ |m(τ̃) − ν̄| (exact mean at the computed τ̃)
    eps_prox = sqrt(ρ2) + min(N * δm, sqrt(N) * tau_bound(P, ws.y, τ, δm))
    eps_T = eps_y + eps_prox
    κ = ws.kappa
    dist_in = sqrt(N) * abs(e_in) + (sqrt(N) * abs(e_in) + r + eps_T) / (1 - κ)
    dist_out = eps_T + κ * (dist_in - sqrt(N) * abs(e_in))
    kinf = NaN; k2 = NaN
    if kkt
        apply!(ws.ψp, ws.C, ws.xp)
        kinf = 0.0; k2s = 0.0
        @inbounds for i in eachindex(x)
            e = (x[i] - ws.xp[i]) / t + (ws.ψp[i] - ws.ψ[i]) - c * (ws.xp[i] - x[i])
            kinf = max(kinf, abs(e)); k2s += e * e
        end
        k2 = sqrt(k2s)
    end
    Certificate(κ, r, e_in, e_out, eps_y, eps_prox, eps_T, dist_in, dist_out, kinf, k2, τ / t), τ
end

"""
    tau_bound(P, y, τ̃, δm) -> Δ (or Inf)

Bound on |τ* − τ̃| where m(τ*) = ν̄ and |m(τ̃) − ν̄| ≤ δm, m(τ) = mean prox(y + τ). m is continuous
and nondecreasing with slope ≥ m'_lo(Δ) := (1/N)Σ inv_i over cells whose linear segment contains
[s_i − Δ, s_i + Δ]; if δm ≤ m'_lo(Δ)·Δ the root lies within Δ of τ̃. Tries a few Δ.
Each cell moves by ≤ |τ* − τ̃| (prox is 1-Lipschitz), so the ℓ2 change is ≤ √N·Δ.
"""
function tau_bound(P::ProxTable, y, τ̃, δm)
    δm == 0 && return 0.0
    N = length(y)
    d0 = 0.0
    @inbounds for i in eachindex(y); d0 += last(prox1(P, y[i] + τ̃)); end
    d0 /= N
    d0 > 0 || return Inf
    Δ = 2δm / d0
    for _ in 1:6
        m = 0.0
        @inbounds for i in eachindex(y)
            s = y[i] + τ̃
            j = searchsortedlast(P.B, s)
            iseven(j) && continue
            (P.B[j] <= s - Δ && s + Δ < P.B[j+1]) && (m += P.inv[(j+1)÷2])
        end
        m /= N
        m * Δ >= δm && return Δ
        Δ *= 4
    end
    Inf
end

struct ScreeningResult
    ν::Matrix{Float64}       # local filling (the certified point x⁺ = T̃(x_last))
    ψ::Matrix{Float64}       # Hartree potential energy W⋆ν
    u::Matrix{Float64}       # ψ + V (screened potential energy)
    λ::Float64               # electrochemical potential (= τ/t, the neutrality multiplier)
    residual::Float64        # coupled KKT residual sup_i|e_i| at ν (energy units) = cert.kkt_inf
    dist_bound::Float64      # certified (modelled fp) bound on ‖ν − ν*‖₂ ≥ ‖ν − ν*‖∞ (filling)
    cert::Certificate
    residual_strict::Float64 # strict fixed-field EL residual at ν (diagnostic)
    residual_local::Float64  # relaxed fixed-field residual (δν = res_δν; diagnostic only)
    res_δν::Float64
    tol::Float64             # requested bound on dist_bound
    iterations::Int
    converged::Bool          # dist_bound < tol
    energy::Float64          # G[ν] (energy per area × 2πℓ²)
    history::Vector{Tuple{Int,Float64}}   # (iteration, dist_bound)
end

function energy(ef::EnergyFunction, ν, ψ, V)
    s = 0.0
    @inbounds for i in eachindex(ν)
        s += Fprim(ef, ν[i]) + 0.5 * ν[i] * ψ[i] + V[i] * ν[i]
    end
    s / length(ν)
end

"""
    setup(grid, V, ef; formfactor, pref) -> Workspace

Checks H4 on this grid: every nonzero-mode multiplier finite and > 0, and c < W_min, where
c = max(0, −min dμ/dν). c < W_min is the SUFFICIENT condition for strong convexity on the
constraint set used here and the solver's acceptance criterion (c = W_min still gives a convex,
not strongly convex, functional, and is refused because the certificate needs κ < 1).
"""
function setup(g::Grid, V::AbstractMatrix, ef::EnergyFunction; formfactor=q -> 1.0, pref=1.0)
    size(V) == (g.Nx, g.Ny) || error("V has wrong size")
    W = kernel(g; formfactor=formfactor, pref=pref)
    Wmin, Wmax = kernel_bounds(W)
    c = weak_convexity(ef)
    c < Wmin || error("H4 fails on this grid: max(−dμ/dν) = $c ≥ min W(q) = $Wmin. " *
                      "Coarsen the grid or pass a convexified energy function (modelling choice).")
    t = 1 / (Wmax - c)
    κ = max(abs(1 - t * (Wmax - c)), abs(1 - t * (Wmin - c)))
    κ < 1 || error("contraction factor κ = $κ ≥ 1")
    P = ProxTable(ef, t, c)
    C = Convolver(g, W)
    z() = zeros(g.Nx, g.Ny)
    Workspace(C, P, Matrix{Float64}(V), t, c, Wmin, Wmax, κ, z(), z(), z(), z())
end

"""
    solve_screening(grid, V, ef, ν̄; formfactor, pref, tol, maxiter, ν0, verbose, check_every, δν)

Minimise G[ν] subject to mean ν = ν̄ by FISTA (accelerated proximal gradient) with adaptive
restart. Smooth part: ½ν·W⋆ν + V·ν − (c/2)|ν|² (c = weak-convexity shift); nonsmooth part:
Σ F(ν_i) + (c/2)ν_i² + box + mean constraint, whose prox is exact (piecewise-linear μ).

Stopping / convergence: every `check_every` iterations `certify!` is evaluated at the current
iterate; the run stops when the certified distance bound ‖ν_out − ν*‖₂ (≥ sup-norm error, filling
units) is < `tol`. The returned filling is ν_out = T̃(x_last). `residual` is the coupled KKT
residual at ν_out (Hartree field updated, neutrality kept); `residual_strict` and
`residual_local` are fixed-field diagnostics. Refuses unless H4 holds on the grid (see `setup`).
"""
function solve_screening(g::Grid, V::AbstractMatrix, ef::EnergyFunction, ν̄::Float64;
                         formfactor=q -> 1.0, pref=1.0, tol=1e-8, maxiter=200_000,
                         ν0=nothing, verbose=false, check_every=10, δν=1e-12)
    ef.ν[1] < ν̄ < ef.ν[end] || error("ν̄ outside the energy-function range")
    ws = setup(g, V, ef; formfactor=formfactor, pref=pref)
    t = ws.t; c = ws.c; P = ws.P; C = ws.C; W = C.W
    x = zeros(g.Nx, g.Ny); ψ = similar(x); y = similar(x); z = similar(x); xold = similar(x)
    if ν0 === nothing
        # initial guess: linear screening with the mean compressibility, then projected
        s̄ = max(0.0, (ef.μL[end] - ef.μR[1]) / (ef.ν[end] - ef.ν[1]))
        Vq = C.pf * V
        Vq .= .-Vq ./ (W .+ s̄ .+ 1e-300)
        Vq[1, 1] = 0
        x .= ν̄ .+ C.pb * Vq
    else
        x .= ν0
    end
    τ = prox_mean!(x, P, copy(x), ν̄, 0.0)
    z .= x; θ = 1.0
    hist = Tuple{Int,Float64}[]
    it = 0; τc = τ
    cert = nothing
    done = false
    for outer it in 1:maxiter
        apply!(ψ, C, z)
        @. y = z - t * (ψ + V - c * z)
        xold .= x
        τ = prox_mean!(x, P, y, ν̄, τ)
        # gradient-based adaptive restart (O'Donoghue & Candès 2015)
        dot_ = 0.0
        @inbounds for i in eachindex(x); dot_ += (z[i] - x[i]) * (x[i] - xold[i]); end
        if dot_ > 0
            θ = 1.0; z .= x
        else
            θn = (1 + sqrt(1 + 4θ^2)) / 2
            β = (θ - 1) / θn
            @. z = x + β * (x - xold)
            θ = θn
        end
        if it % check_every == 0
            cert, τc = certify!(ws, x, ν̄, τ; kkt=false)
            push!(hist, (it, cert.dist_out))
            verbose && it % (check_every * 100) == 0 && println("  it=$it dist≤$(cert.dist_out) fp=$(cert.fixed_point)")
            cert.dist_out < tol && (done = true; break)
        end
    end
    cert, τc = certify!(ws, x, ν̄, τ; kkt=true)
    νo = copy(ws.xp); ψo = copy(ws.ψp)
    u = ψo .+ V
    ress, _ = el_residual(ef, νo, u)
    resl, _ = el_residual(ef, νo, u; δν=δν)
    ScreeningResult(νo, ψo, u, cert.λ, cert.kkt_inf, cert.dist_out, cert, ress, resl, δν, tol,
                    it, cert.dist_out < tol, energy(ef, νo, ψo, V), hist)
end

"""
    certify_point(grid, V, ef, ν̄, x; formfactor, pref) -> Certificate

Certificate of an arbitrary candidate filling x (e.g. from another solver or a saved map).
"""
function certify_point(g::Grid, V::AbstractMatrix, ef::EnergyFunction, ν̄::Float64, x::AbstractMatrix;
                       formfactor=q -> 1.0, pref=1.0)
    ws = setup(g, V, ef; formfactor=formfactor, pref=pref)
    first(certify!(ws, Matrix{Float64}(x), ν̄, 0.0; kkt=true, pre=false))
end

"""
    linear_response(grid, V, χ⁻¹, ν̄; formfactor, pref)

Exact linear Thomas–Fermi response for μ(ν) = μ0 + χ⁻¹ν (no cusps, no box):
δν(q) = −V(q)/(W(q) + χ⁻¹).
"""
function linear_response(g::Grid, V, sinv, ν̄; formfactor=q -> 1.0, pref=1.0)
    W = kernel(g; formfactor=formfactor, pref=pref)
    Vq = rfft(V)
    Vq .= .-Vq ./ (W .+ sinv)
    Vq[1, 1] = 0
    ν̄ .+ irfft(Vq, g.Nx)
end
