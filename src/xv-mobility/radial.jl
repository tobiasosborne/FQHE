# xv-mobility: independent radial solver, Friedel sum and angular amplitudes (round-1 revision).
using SpecialFunctions

"""
    phase_shift_numerov(V, k, mm, rmax; x0 = log(1e-4), h = 2e-4) -> δ (mod π)

Independent of the variable-phase solver: with x = ln r, R(r) = φ(x) obeys
φ'' = g(x) φ,  g = m² + r² (V(r) − k²)   (exact transformation, no first-derivative term),
which is integrated by Numerov on a uniform x grid from a regular start φ = r^|m| (both starting points
use the small-r solution, so the start mesh does not inject a singular component: g → m² as r → 0
because r² V → 0 for the logarithmic in-well potential).  V = 0 for r ≥ rmax (the same truncated
Hamiltonian as `phase_shifts`), so δ follows exactly from two points beyond rmax:
tan δ = (R₁J₂ − R₂J₁)/(R₁Y₂ − R₂Y₁).
"""
function phase_shift_numerov(V, k, mm::Int, rmax; x0 = log(1e-4), h = 2e-4)
    x1 = log(rmax) + 0.02
    n = ceil(Int, (x1 - x0) / h)
    g(x) = (r = exp(x); mm^2 + r^2 * (V(r) - k^2))
    φm = exp(mm * x0); φ = exp(mm * (x0 + h))
    gm = g(x0); gc = g(x0 + h)
    x = x0 + h
    xs = Float64[]; φs = Float64[]
    for i in 2:n
        gp = g(x + h)
        φp = (2 * (1 + 5h^2 * gc / 12) * φ - (1 - h^2 * gm / 12) * φm) / (1 - h^2 * gp / 12)
        φm, φ = φ, φp; gm, gc = gc, gp; x += h
        if abs(φ) > 1e200; φ /= 1e200; φm /= 1e200; end
    end
    # two points beyond rmax: x - h and x
    r1, r2 = exp(x - h), exp(x)
    R1, R2 = φm, φ
    J1, J2, Y1, Y2 = besselj(mm, k * r1), besselj(mm, k * r2), bessely(mm, k * r1), bessely(mm, k * r2)
    atan(R1 * J2 - R2 * J1, R1 * Y2 - R2 * Y1)
end

"""
    friedel(δs, δBs, Z) -> ΔN

Spin-degenerate Friedel sum ΔN = (2/π) Σ_{m∈ℤ} δ_m(E_F) of the exact phase shifts (VPM phases are the
absolute ones, continuous from δ = 0 in r, so bound states are counted through Levinson's theorem).
The first-Born sum is exact in closed form: (2/π)Σ δ_m^B = −∫₀^∞ r V dr = −D_F u(q→0) = Z (perfect
linear screening, th-screening sc:rpa at q = 0; Σ_m J_m² = 1).  Hence ΔN = Z + (2/π) Σ_m (δ_m − δ_m^B),
whose m-sum converges fast.  ΔN − Z measures how far the linear-response potential is from being
self-consistent with the charge its own exact phase shifts displace.
"""
function friedel(δs, δBs, Z)
    M = min(length(δs), length(δBs)) - 1
    d(m) = δs[m+1] - δBs[m+1]
    Z + (2 / π) * (d(0) + 2 * sum(d(m) for m in 1:M; init = 0.0))
end

"""
    amp_ratio(δs, δBs) -> θ -> |f_exact(θ)|² / |f_Born(θ)|²

f(θ) ∝ Σ_{m∈ℤ} (e^{2iδ_m} − 1) e^{imθ}; Born: Σ 2iδ_m^B e^{imθ}.  Ratio of differential cross sections.
"""
function amp_ratio(δs, δBs)
    M = length(δs) - 1; MB = length(δBs) - 1
    function (θ)
        fe = (cis(2δs[1]) - 1) + 2 * sum((cis(2δs[m+1]) - 1) * cos(m * θ) for m in 1:M; init = 0.0im)
        fb = 2im * δBs[1] + 2 * sum(2im * δBs[m+1] * cos(m * θ) for m in 1:MB; init = 0.0im)
        abs2(fe) / abs2(fb)
    end
end

"Born phase shifts δ_0..δ_M of the same tabulated potential (for Friedel and amplitude ratios)."
born_phases(V, k, M, R) = [phase_shift_born(V, k, mm, R) for mm in 0:M]

"""
    scatterer_full(m::Model, zi; k = m.kF) -> NamedTuple

One table of U(r), then: exact VPM phases δ, Born phases δB (same m range, same truncation),
σ_tot, σ_tr exact and first-Born (phase-shift Parseval form), δ₀, Friedel sum ΔN, the table itself and
U at r = 1 nm (local size of the potential, compare E_F).
"""
function scatterer_full(m::Model, zi; k = m.kF, rmax = nothing, tol_rel = 1e-6, npts = 1500, λ = 1.0, tab = nothing)
    zabs = abs(zi)
    rng = max(zabs, 1 / m.qtf, m.env isa SinWell ? m.env.w : 0.0)
    R = rmax === nothing ? max((zabs > 60 ? 20 : 40) * rng, 60 / k) : rmax
    tab = tab === nothing ? URadial(m, zi; rmin = 1e-3, rmax = R, npts = npts) : tab
    V(r) = λ * tab(r) / m.mat.h2m
    δs = phase_shifts(V, k, R; rcore = 3rng, tol_rel = tol_rel)
    δB = born_phases(V, k, length(δs) - 1, R)
    se, str = cross_sections(δs, k)
    sb, sbr = cross_sections(δB, k; linear = true)
    (sig_tot = se, sig_tr = str, sig_tot_B = sb, sig_tr_B = sbr, δ = δs, δB = δB, delta0 = δs[1],
     friedel = friedel(δs, δB, λ * m.Z), U1nm = λ * tab(1.0), tab = tab, R = R, V = V)
end

"""
    friedel_scaled(m, zi) -> (λ*, result at λ*)

Friedel-constrained sensitivity (error estimate for the linear-screening hypothesis, not a model):
the potential is rescaled U → λU until its exact phase shifts displace exactly the charge Z that the
ion must be screened by, ΔN(λ*) = Z (secant iteration; the classic Friedel-sum-rule constraint).
"""
function friedel_scaled(m::Model, zi; tol = 1e-5, maxit = 12)
    r0 = scatterer_full(m, zi); tab = r0.tab
    f(λ) = (r = scatterer_full(m, zi; λ = λ, tab = tab, rmax = r0.R); (r.friedel - m.Z, r))
    λa, (fa, _) = 1.0, f(1.0)
    λb = 1.0 - fa / m.Z * 0.8; fb, rb = f(λb)
    for it in 1:maxit
        abs(fb) < tol && return λb, rb
        λc = λb - fb * (λb - λa) / (fb - fa)
        λa, fa = λb, fb
        λb = λc; fb, rb = f(λb)
    end
    λb, rb
end
