"""
    exact.jl

Closed-form analytic transport identities from the literature and `th-inhomogeneous-transport.tex`
(used STRICTLY for verification and benchmarking, never fed into the pipeline).
All formulas are written in `dictionary.tex` sign conventions (`sxy = -nu e^2/h < 0`,
`rxy = +h/(nu e^2) > 0` for electrons at `B > 0`).
"""

"""
    dykhne_zero_field(s1, s2) -> Float64

Exact effective conductivity `sqrt(s1 * s2)` of a 2D macroscopically isotropic, statistically
phase-exchange-symmetric two-phase medium at `B = 0` (Dykhne 1971a, Sov. Phys. JETP 32, 63, Eq. (9)).
"""
dykhne_zero_field(s1::Real, s2::Real) = sqrt(Float64(s1) * Float64(s2))

"""
    dykhne_magneto_const_beta(sig1, sig2, beta) -> (; sig_e, beta_e, sxx, sxy, rxx, rxy)

Exact effective magnetotransport of a 2D isotropic, phase-exchange-symmetric two-phase medium
with constant Hall parameter `beta = rxy / rxx = -sxy / sxx` and local zero-field conductivities
`sig1, sig2` (local `rho = (1/sig) * [1 beta; -beta 1]`).
Source: Dykhne (1971b), Sov. Phys. JETP 32, 348, Eqs. (22)–(23).
"""
function dykhne_magneto_const_beta(sig1::Real, sig2::Real, beta::Real)
    s1, s2, b = Float64(sig1), Float64(sig2), Float64(beta)
    avg_s = 0.5 * (s1 + s2)
    avg_inv = 0.5 * (1.0 / s1 + 1.0 / s2)
    fac = sqrt(avg_s * avg_inv + b * b * (avg_s * avg_inv - 1.0))
    sig_e = avg_s / fac
    beta_e = b / fac
    denom = 1.0 + beta_e * beta_e
    sxx = sig_e / denom
    sxy = -sig_e * beta_e / denom
    rxx = 1.0 / sig_e
    rxy = beta_e / sig_e
    return (; sig_e, beta_e, sxx, sxy, rxx, rxy)
end

"""
    dykhne_magneto_const_sigma(sig, beta1, beta2) -> (; sig_e, beta_e, sxx, sxy, rxx, rxy)

Exact effective magnetotransport of a 2D isotropic, phase-exchange-symmetric two-phase medium
with constant `sig = 1/rxx` and fluctuating Hall parameter `beta1, beta2` (`beta_i = rxy_i * sig`).
Source: Dykhne (1971b), Sov. Phys. JETP 32, 348, Eqs. (29)–(30).
"""
function dykhne_magneto_const_sigma(sig::Real, beta1::Real, beta2::Real)
    s0, b1, b2 = Float64(sig), Float64(beta1), Float64(beta2)
    bbar = 0.5 * (b1 + b2)
    # Note: Eq. (29) requires bbar != 0; for bbar == 0, reduces directly to dykhne_ruzin_fixed_point
    if bbar == 0.0
        sxx1, sxy1 = s0 / (1 + b1^2), -s0 * b1 / (1 + b1^2)
        sxx2, sxy2 = s0 / (1 + b2^2), -s0 * b2 / (1 + b2^2)
        fp = dykhne_ruzin_fixed_point(sxx1, sxy1, sxx2, sxy2)
        d = fp.sxx^2 + fp.sxy^2
        rxx, rxy = fp.sxx / d, -fp.sxy / d
        return (; sig_e=1/rxx, beta_e=rxy/rxx, sxx=fp.sxx, sxy=fp.sxy, rxx, rxy)
    end
    st1 = s0 / (2.0 * bbar) * (1.0 + b1 * b1)
    st2 = s0 / (2.0 * bbar) * (1.0 + b2 * b2)
    bt = (bbar * bbar - 1.0 - (0.5 * (b1 - b2))^2) / (2.0 * bbar)
    t = dykhne_magneto_const_beta(st1, st2, bt)
    # Dykhne (1971b) Eq. (30)
    sig_e = (s0^2 + (s0 * t.beta_e + t.sig_e)^2) / (2.0 * bbar * t.sig_e)
    beta_e = t.beta_e + t.sig_e / s0
    denom = 1.0 + beta_e^2
    return (; sig_e, beta_e,
            sxx = sig_e / denom, sxy = -sig_e * beta_e / denom,
            rxx = 1.0 / sig_e,   rxy = beta_e / sig_e)
end

"""
    dykhne_ruzin_fixed_point(sxx1, sxy1, sxx2, sxy2) -> (; sxx, sxy, rxx, rxy)

Exact effective tensor of a 2D isotropic, phase-exchange-symmetric two-phase medium with
arbitrary passive isotropic tensors `(sxx1, sxy1)` and `(sxx2, sxy2)`.
Sources: Dykhne & Ruzin (1994), PRB 50, 2369, Eqs. (22)–(23); `th-inhomogeneous-transport.tex`, Eq. (IT.2).
"""
function dykhne_ruzin_fixed_point(sxx1::Real, sxy1::Real, sxx2::Real, sxy2::Real)
    s1, h1, s2, h2 = Float64(sxx1), Float64(sxy1), Float64(sxx2), Float64(sxy2)
    h_star = (s2 * h1 + s1 * h2) / (s1 + s2)
    s_star = sqrt(s1 * s2 * (1.0 + ((h1 - h2) / (s1 + s2))^2))
    d = s_star^2 + h_star^2
    return (; sxx = s_star, sxy = h_star, rxx = s_star / d, rxy = -h_star / d)
end

"""
    dykhne_ruzin_semicircle(sxx1, sxy1, sxx2, sxy2) -> (; center, radius)

Exact finite-loss conductivity semicircle `(sxy* - center)^2 + (sxx*)^2 = radius^2` satisfied
by ANY macroscopically isotropic two-phase mixture with `sxy1 != sxy2` at arbitrary area fraction.
Sources: Dykhne & Ruzin (1994), PRB 50, 2369, Eqs. (15)–(16); `th-inhomogeneous-transport.tex`, Sec. 3.
"""
function dykhne_ruzin_semicircle(sxx1::Real, sxy1::Real, sxx2::Real, sxy2::Real)
    s1, h1, s2, h2 = Float64(sxx1), Float64(sxy1), Float64(sxx2), Float64(sxy2)
    h1 == h2 && throw(ArgumentError("Semicircle requires distinct local Hall conductivities"))
    d1 = s1^2 + h1^2
    d2 = s2^2 + h2^2
    center = (d2 - d1) / (2.0 * (h2 - h1))
    radius = hypot(h1 - center, s1)
    return (; center, radius)
end

"""
    semicircle_rel_error(sxx, sxy, sxx1, sxy1, sxx2, sxy2) -> Float64

Relative radial distance `|sqrt((sxy - center)^2 + sxx^2) - radius| / radius` from the
exact finite-loss Dykhne–Ruzin semicircle.
"""
function semicircle_rel_error(sxx::Real, sxy::Real, sxx1::Real, sxy1::Real, sxx2::Real, sxy2::Real)
    sc = dykhne_ruzin_semicircle(sxx1, sxy1, sxx2, sxy2)
    return abs(hypot(Float64(sxy) - sc.center, Float64(sxx)) - sc.radius) / sc.radius
end

"""
    semicircle_det_rel_error(S::AbstractMatrix{<:Real}, sxx1, sxy1, sxx2, sxy2) -> Float64

Generalised (anisotropy-tolerant) determinant semicircle deviation:
`det(S - center * eps) = radius^2`, with `eps = [0 1; -1 0]`, returning
`|sqrt(max(det, 0)) - radius| / radius`. Reduces to `semicircle_rel_error` when `S` is
isotropic, and remains exact for anisotropic finite two-phase realizations with ideal
interfaces (Ruzin & Feng 1995, Eq. (6), extended to the finite-loss circle of
Dykhne & Ruzin 1994, Eqs. (15)–(16)).
"""
function semicircle_det_rel_error(
    S::AbstractMatrix{<:Real}, sxx1::Real, sxy1::Real, sxx2::Real, sxy2::Real,
)
    sc = dykhne_ruzin_semicircle(sxx1, sxy1, sxx2, sxy2)
    m11 = Float64(S[1, 1])
    m12 = Float64(S[1, 2]) - sc.center
    m21 = Float64(S[2, 1]) + sc.center
    m22 = Float64(S[2, 2])
    d = m11 * m22 - m12 * m21
    return d >= 0.0 ? abs(sqrt(d) - sc.radius) / sc.radius : (sqrt(-d) + sc.radius) / sc.radius
end

"""
    resistivity_semicircle(rxx1, rxy1, rxx2, rxy2) -> (; center, radius)

Exact finite-loss resistivity semicircle `(rxy* - center)^2 + (rxx*)^2 = radius^2` for any
isotropic two-phase mixture with `rxy1 != rxy2` (`th-inhomogeneous-transport.tex`, Eq. (IT.5)
in the `rxx -> 0` limit; exact at finite `rxx` via inversion `rho = sigma^{-1}`).
"""
function resistivity_semicircle(rxx1::Real, rxy1::Real, rxx2::Real, rxy2::Real)
    return dykhne_ruzin_semicircle(rxx1, rxy1, rxx2, rxy2)
end

"""
    mobius_two_phase_scalar(sxx1, sxy1, sxx2, sxy2; G=1.0) -> (; k1, k2, u, v, G, invert)

Real Möbius transformation `T(z) = G * (z - u) / (v - z)` (with `z = sxy + im*sxx`,
`u = center - radius`, `v = center + radius`) mapping two isotropic Hall phases `(s1, h1)`,
`(s2, h2)` (`h1 != h2`) to two positive **zero-field scalar** conductivities `k1, k2 > 0`.
Source: `th-inhomogeneous-transport.tex`, Sec. 3, step ⟨1⟩1 (Eq. IT.3).
Returns a closure `invert(k_eff) -> (sxx_eff, sxy_eff)` inverting `T`.
"""
function mobius_two_phase_scalar(sxx1::Real, sxy1::Real, sxx2::Real, sxy2::Real; G::Real = 1.0)
    sc = dykhne_ruzin_semicircle(sxx1, sxy1, sxx2, sxy2)
    u = sc.center - sc.radius
    v = sc.center + sc.radius
    Gf = Float64(G)
    z1 = complex(Float64(sxy1), Float64(sxx1))
    z2 = complex(Float64(sxy2), Float64(sxx2))
    w1 = Gf * (z1 - u) / (v - z1)
    w2 = Gf * (z2 - u) / (v - z2)
    k1, k2 = imag(w1), imag(w2)
    function invert(k_eff::Real)
        w = complex(0.0, Float64(k_eff))
        z = (w * v + Gf * u) / (Gf + w)
        return (sxx = imag(z), sxy = real(z))
    end
    return (; k1, k2, u, v, G = Gf, invert)
end

"""
    linear_gradient_hallbar_exact(g, r, W, L) -> (; Rxx_bot, Rxx_top, Rxx_sym, delta_Rxy)

Exact four-terminal longitudinal resistances for a fully developed Hall-bar strip of width `W`
and probe separation `L` with uniform `rho_xx = r > 0` and linear Hall resistivity
`rho_xy(x) = P0 + g * x` (signed `g` in `rho_unit / length_unit`).
Source: `th-inhomogeneous-transport.tex`, Eq. (IT.6) (step ⟨1⟩2).

In dictionary signs (`j_x > 0` along `+x`, `rxy > 0` for `B > 0`):
  - `Rxx_bot = g * L / (1 - exp(-g * W / r))` (handles `g == 0` and `|g*W/r| >> 1` safely)
  - `Rxx_top = Rxx_bot - g * L`
  - `Rxx_sym = 0.5 * (Rxx_bot + Rxx_top)`
"""
function linear_gradient_hallbar_exact(g::Real, r::Real, W::Real, L::Real)
    gf, rf, Wf, Lf = Float64(g), Float64(r), Float64(W), Float64(L)
    rf > 0 || throw(ArgumentError("r must be positive"))
    z = gf * Wf / rf
    # The low edge is high*exp(-|z|): computing it as a difference
    # (`Rxx_bot - g*L`) cancels catastrophically for |z| >> 1 (it returns exactly
    # 0.0 already at z = 50, where the true value is ~1e-23 * scale). Form the
    # high edge stably first, then multiply by exp(-|z|).
    if abs(z) < 1.0e-7
        r_base = rf * Lf / Wf
        Rxx_bot = r_base * (1.0 + 0.5 * z + z * z / 12.0)
        Rxx_top = r_base * (1.0 - 0.5 * z + z * z / 12.0)
    elseif z >= 0.0
        Rxx_bot = (gf * Lf) / (-expm1(-z))   # -expm1(-z) -> 1 for large z, no overflow
        Rxx_top = Rxx_bot * exp(-z)          # underflows to 0 only for z >~ 745 (true underflow)
    else
        Rxx_top = (gf * Lf) / expm1(z)       # expm1(z) -> -1 for large |z|; gf < 0 so this is > 0
        Rxx_bot = Rxx_top * exp(z)
    end
    return (; Rxx_bot, Rxx_top, Rxx_sym = 0.5 * (Rxx_bot + Rxx_top), delta_Rxy = gf * Lf)
end

# --- Rendell–Girvin finite-contact homogeneous Hall bar (verification only) ----------------
# Conformal-series electric field of a homogeneous Hall bar with equipotential end
# contacts, Rendell & Girvin, "Hall voltage dependence on inversion layer geometry in
# the quantum Hall effect regime" (NIST), Eqs. (2.5), (3.1)–(3.9), rotated so that
# +x is longitudinal. Unlike the bulk formulas `Rxx = rho_xx L/W`, `Rxy = rho_xy`
# (exact for uniform current injection, and the interior limit far from contacts),
# this gives the finite-contact continuum values at the stated probe positions.

function _rg_electric_field(xc::Float64, y::Float64, Lx::Float64, W::Float64, delta::Float64)
    a = Lx / 2
    z = im * delta
    for n in 1:2:199
        k = n * π / W
        normalized_sinh =
            (exp(k * (xc - a) + im * k * y) - exp(k * (-xc - a) - im * k * y)) / (1 + exp(-2 * k * a))
        z -= (4 * delta / (n * π)) * normalized_sinh
    end
    f = exp(z)
    return (real(f), -imag(f))
end

function _simpson(f, a::Float64, b::Float64; n::Int = 2000)
    h = (b - a) / n
    s = f(a) + f(b)
    for i in 1:n-1
        s += (isodd(i) ? 4.0 : 2.0) * f(a + i * h)
    end
    return s * h / 3
end

"""
    rendell_girvin_equipotential_exact(Lx, W, rxx, rxy, x1, x2, x_hall)
        -> (; Rxx_bot, Rxy, R2t)

Finite-contact continuum four-terminal resistances of a *homogeneous* Hall bar
`[0, Lx] × [0, W]` with local resistivity `(rxx, rxy)` (dictionary signs) and
equipotential current contacts at `x = 0, Lx`, from the Rendell–Girvin conformal
series (Eqs. (2.5), (3.1)–(3.9); 100 odd modes, Simpson quadrature). `Rxx_bot` is
the bottom-edge longitudinal resistance between `x1, x2`; by the `x -> Lx - x`,
`y -> W - y` symmetry of the homogeneous bar the top-edge value over the mirrored
interval is the same. Accuracy is ~1e-9 at moderate Hall angle (`|rxy/rxx| <= ~10`);
at very large Hall angle the corner singularities degrade the quadrature, so treat
large-`beta` values as indicative only. Used strictly for verification.
"""
function rendell_girvin_equipotential_exact(
    Lx::Real, W::Real, rxx::Real, rxy::Real, x1::Real, x2::Real, x_hall::Real,
)
    Lxf, Wf, r, P = Float64(Lx), Float64(W), Float64(rxx), Float64(rxy)
    delta = atan(P, r)
    D = r^2 + P^2
    E(x, y) = _rg_electric_field(x - Lxf / 2, y, Lxf, Wf, delta)
    I = _simpson(0.0, Wf) do y
        ex, ey = E(Lxf / 2, y)
        (r * ex - P * ey) / D
    end
    Rxy = -_simpson(y -> last(E(Float64(x_hall), y)), 0.0, Wf) / I
    Rxx_bot = _simpson(x -> first(E(x, 0.0)), Float64(x1), Float64(x2)) / I
    R2t = _simpson(x -> first(E(x, Wf / 2)), 0.0, Lxf) / I
    return (; Rxx_bot, Rxy, R2t)
end
