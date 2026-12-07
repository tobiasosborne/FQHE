# Nonlinear Thomas–Fermi screening on a periodic grid.
#
# Dimensionless units: lengths in ℓ_B, energies in E_C (dictionary), unless the caller uses another
# consistent pair (the kernel below then needs the matching prefactor: see `coulomb_prefactor`).
#
# Discretised functional (energy per area times 2πℓ²; mean over cells i = 1..N):
#   G[ν] = (1/N) Σ_i [ F(ν_i) + ½ ν_i ψ_i + V_i ν_i ],   ψ = W ⋆ ν,  W(q) = p·F_ff(q)/q, W(0)=0,
# subject to (1/N) Σ ν_i = ν̄ (neutrality: the q=0 Coulomb term is cancelled by the background).
# p = 1 in (ℓ_B, E_C) units, since V(q) = 2π F(q)/(qℓ) E_C ℓ² and n = ν/(2πℓ²).
# Euler–Lagrange: λ − ψ_i − V_i ∈ ∂F(ν_i) for all i (λ = electrochemical potential).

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

# ---- proximal map of Φ(ν) = F(ν) + (c/2)ν² with step t (plus box), elementwise ------------------
struct ProxTable
    ν::Vector{Float64}
    B::Vector{Float64}      # sorted thresholds [GR1, GL2, GR2, …, GL_{K+1}]
    a::Vector{Float64}      # segment k: ν = (y − a_k)·inv_k
    inv::Vector{Float64}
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
    inv = [1 / (1 + t * c + t * slope(ef, k)) for k in 1:K]
    ProxTable(copy(ν), B, a, inv)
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

"Mean-constrained prox: out_i = prox(y_i + τ) with τ such that mean(out) = ν̄. Returns τ."
function prox_mean!(out, P::ProxTable, y, ν̄, τ0; tol=1e-13)
    N = length(y)
    function h(τ)
        s = 0.0; d = 0.0
        @inbounds for i in eachindex(y)
            v, dv = prox1(P, y[i] + τ)
            out[i] = v; s += v; d += dv
        end
        s / N - ν̄, d / N
    end
    lo = -Inf; hi = Inf; τ = τ0; step = 1.0
    for it in 1:300
        r, d = h(τ)
        abs(r) <= tol * max(1.0, abs(ν̄)) && return τ
        r > 0 ? (hi = τ) : (lo = τ)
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
    error("prox_mean!: no convergence (ν̄ outside the table range?)")
end

# ---- Euler–Lagrange residual ------------------------------------------------------------------
"""
    el_residual(ef, ν, u; δν=0) -> (res, λ)

u = ψ + V. KKT holds iff ∃λ with λ − u_i ∈ ∂F(ν_i) ∀i, i.e. max_i(u_i+lo_i) ≤ min_i(u_i+hi_i).
res = ½·max(0, max_i(u_i+lo_i) − min_i(u_i+hi_i)) is the sup-norm distance (energy units) of the
best constant λ from satisfying every cell's condition; res = 0 ⇔ ν is the exact minimiser.
With δν > 0 each cell may move by δν: lo_i = lo(ν_i − δν), hi_i = hi(ν_i + δν). This "ν-tolerant"
residual removes the floating-point floor slope·eps that appears where dμ/dν is huge (inside a
thermally smoothed gap, dμ/dν ~ e^{Δ/2kT}); it certifies that a ν within δν of the computed one in
every cell satisfies the EL condition to within res.
"""
function el_residual(ef::EnergyFunction, ν, u; δν=0.0)
    mx = -Inf; mn = Inf
    a, b = ef.ν[1], ef.ν[end]
    @inbounds for i in eachindex(ν)
        if δν == 0
            lo, hi = subdiff(ef, ν[i])
        else
            lo = subdiff(ef, clamp(ν[i] - δν, a, b))[1]
            hi = subdiff(ef, clamp(ν[i] + δν, a, b))[2]
        end
        mx = max(mx, u[i] + lo); mn = min(mn, u[i] + hi)
    end
    max(0.0, (mx - mn) / 2), (mx + mn) / 2
end

struct ScreeningResult
    ν::Matrix{Float64}       # local filling
    ψ::Matrix{Float64}       # Hartree potential energy W⋆ν
    u::Matrix{Float64}       # ψ + V (screened potential energy)
    λ::Float64               # electrochemical potential (best constant)
    residual::Float64        # ν-tolerant EL residual (energy units; δν = res_δν), the stop criterion
    residual_strict::Float64 # strict EL residual (δν = 0)
    res_δν::Float64
    iterations::Int
    converged::Bool
    energy::Float64          # G[ν] (energy per area × 2πℓ²)
    history::Vector{Tuple{Int,Float64}}
end

function energy(ef::EnergyFunction, ν, ψ, V)
    s = 0.0
    @inbounds for i in eachindex(ν)
        s += Fprim(ef, ν[i]) + 0.5 * ν[i] * ψ[i] + V[i] * ν[i]
    end
    s / length(ν)
end

"""
    solve_screening(grid, V, ef, ν̄; formfactor, pref, tol, maxiter, ν0, verbose)

Minimise G[ν] subject to mean ν = ν̄ by FISTA (accelerated proximal gradient) with adaptive
restart. Smooth part: ½ν·W⋆ν + V·ν − (c/2)|ν|² (c = weak-convexity shift); nonsmooth part:
Σ F(ν_i) + (c/2)ν_i² + box + mean constraint, whose prox is exact (piecewise-linear μ).
Convergence certificate: ν-tolerant `el_residual` (δν, default 1e-12) < tol (energy units);
the strict residual is reported too. Requires c < min_q W(q) (total
functional convex on this grid); otherwise refuses.
"""
function solve_screening(g::Grid, V::AbstractMatrix, ef::EnergyFunction, ν̄::Float64;
                         formfactor=q -> 1.0, pref=1.0, tol=1e-9, maxiter=200_000,
                         ν0=nothing, verbose=false, check_every=10, δν=1e-12)
    size(V) == (g.Nx, g.Ny) || error("V has wrong size")
    ef.ν[1] < ν̄ < ef.ν[end] || error("ν̄ outside the energy-function range")
    W = kernel(g; formfactor=formfactor, pref=pref)
    Wpos = W[W.>0]
    Lip = maximum(Wpos); Wmin = minimum(Wpos)
    c = weak_convexity(ef)
    c < Wmin || error("functional not convex on this grid: max(−dμ/dν) = $c ≥ min W(q) = $Wmin. " *
                      "Coarsen the grid or pass a convexified energy function (modelling choice).")
    t = 1 / (Lip - c)
    P = ProxTable(ef, t, c)
    C = Convolver(g, W)
    N = g.Nx * g.Ny
    # initial guess: linear screening with the mean compressibility, then projected
    x = zeros(g.Nx, g.Ny); ψ = similar(x); y = similar(x); z = similar(x); xold = similar(x)
    if ν0 === nothing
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
    res = Inf; λ = NaN; it = 0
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
            apply!(ψ, C, x)
            res, λ = el_residual(ef, x, ψ .+ V; δν=δν)
            push!(hist, (it, res))
            verbose && it % (check_every * 100) == 0 && println("  it=$it res=$res")
            res < tol && break
        end
    end
    apply!(ψ, C, x)
    u = ψ .+ V
    res, λ = el_residual(ef, x, u; δν=δν)
    ress, _ = el_residual(ef, x, u)
    ScreeningResult(copy(x), copy(ψ), u, λ, res, ress, δν, it, res < tol, energy(ef, x, ψ, V), hist)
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
