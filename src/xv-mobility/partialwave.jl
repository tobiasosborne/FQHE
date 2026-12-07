# xv-mobility route (b): exact 2D partial-wave scattering by one TF-screened scatterer.
#
# Radial equation (charge -e, scalar potential U(r), energy E = h2m k²):
#   R'' + R'/r + [k² - m²/r² - V(r)] R = 0,     V = U / h2m  [nm^-2]
# Variable-phase (Calogero) equation, R ∝ cos δ_m J_m(kr) - sin δ_m Y_m(kr) outside the range:
#   dδ_m/dr = -(π/2) r V(r) [cos δ_m J_m(kr) - sin δ_m Y_m(kr)]²,  δ_m(0) = 0.
# Cross sections (2D, lengths in nm):
#   σ_tot = (4/k) Σ_{m∈Z} sin² δ_m,     σ_tr = (2/k) Σ_{m∈Z} sin²(δ_{m+1} - δ_m),   δ_{-m} = δ_m.
# Born limit: δ_m → -(π/2) ∫ r V J_m(kr)² dr.
using SpecialFunctions

# ---------------- real-space potential of one screened scatterer -----------------
"""
    U_real(m::Model, r, zi) -> meV

U(r) = (1/2π) ∫_0^∞ q J0(qr) u(q) dq, split as U_bare + ΔU:
 U_bare(r) = -(K/2π) ∫ dz ρ_z(z) / sqrt(r² + (z - z_i)²)   (unscreened, closed kernel)
 ΔU(r)     = (1/2π) ∫_0^∞ J0(qr) K D(q,z_i) q_TF F(q) / (q + q_TF F(q)) dq   (screening charge)
"""
function U_real(m::Model, r, zi; rtol = 1e-9)
    K = m.mat.K
    # bare part
    if m.env isa ZeroThickness
        Ub = -(K / 2π) / sqrt(r^2 + zi^2)
    else
        a = m.env.w / 2
        f(z) = rho(m.env, z) / sqrt(r^2 + (z - zi)^2)
        pts = (-a < zi < a) ? (-a, zi, a) : (-a, a)
        Ub = -(K / 2π) * quadgk(f, pts...; rtol = rtol)[1]
    end
    Ub *= m.Z
    m.screen == 0 && return Ub
    # screening part: integrate panel-wise over half-periods of J0 until converged
    g(q) = m.Z * besselj0(q * r) * K * Dform(m.env, q, zi) * m.qtf * Fform(m.env, q) * pol(m, q) / screened_den(m, q)
    qkink = m.kernel === :rpa ? 2m.kF : Inf          # Lindhard kink: make it a panel edge
    # characteristic decay scale of the integrand in q
    qscale = max(abs(zi) > (m.env isa SinWell ? m.env.w / 2 : 0.0) ? 1 / abs(zi) : 0.0, 1 / max(r, 1.0), 0.05)
    dq0 = min(qscale, r > 0 ? π / r : Inf)
    s = 0.0; q0 = 0.0
    small = 0
    for it in 1:200000
        dq = min(max(dq0, 0.5 * q0), r > 0 ? 4π / r : Inf)
        q0 < qkink < q0 + dq && (dq = qkink - q0)
        piece = quadgk(g, q0, q0 + dq; rtol = rtol, atol = 1e-14)[1]
        s += piece; q0 += dq
        if abs(piece) < 1e-11 * max(abs(s), 1e-6) && q0 > 20qscale
            small += 1
            small >= 4 && break
        else
            small = 0
        end
    end
    Ub + s / (2π)
end

"""Tabulated U(r) on a log grid, linearly interpolated in log r (cubic would be overkill: the grid
is dense, and the test compares the table against direct evaluation)."""
struct URadial
    lr::Vector{Float64}
    U::Vector{Float64}
    rmin::Float64
    rmax::Float64
end
function URadial(m::Model, zi; rmin = 1e-3, rmax = 4000.0, npts = 1200)
    lr = collect(range(log(rmin), log(rmax), length = npts))
    U = [U_real(m, exp(l), zi) for l in lr]
    URadial(lr, U, rmin, rmax)
end
function (t::URadial)(r)
    r >= t.rmax && return 0.0
    r <= t.rmin && return t.U[1]
    l = log(r); h = t.lr[2] - t.lr[1]
    i = clamp(floor(Int, (l - t.lr[1]) / h) + 1, 1, length(t.lr) - 1)
    s = (l - t.lr[i]) / h
    # cubic Lagrange on 4 points where available
    if 2 <= i <= length(t.lr) - 2
        y0, y1, y2, y3 = t.U[i-1], t.U[i], t.U[i+1], t.U[i+2]
        return y1 + s * ((y2 - y0) / 2 + s * ((2y0 - 5y1 + 4y2 - y3) / 2 + s * ((y3 - y0) / 2 + 3(y1 - y2) / 2)))
    end
    (1 - s) * t.U[i] + s * t.U[i+1]
end

# ---------------- variable-phase ODE (adaptive Dormand–Prince 5(4)) -----------------
function _dp45(f, y0, a, b; rtol = 1e-10, atol = 1e-13, h0 = (b - a) / 1000, hmax = Inf)
    c2, c3, c4, c5 = 1/5, 3/10, 4/5, 8/9
    a21 = 1/5
    a31, a32 = 3/40, 9/40
    a41, a42, a43 = 44/45, -56/15, 32/9
    a51, a52, a53, a54 = 19372/6561, -25360/2187, 64448/6561, -212/729
    a61, a62, a63, a64, a65 = 9017/3168, -355/33, 46732/5247, 49/176, -5103/18656
    b1, b3, b4, b5, b6 = 35/384, 500/1113, 125/192, -2187/6784, 11/84
    e1, e3, e4, e5, e6, e7 = 71/57600, -71/16695, 71/1920, -17253/339200, 22/525, -1/40
    x = a; y = y0; h = min(h0, hmax)
    k1 = f(x, y)
    nsteps = 0
    while x < b
        h = min(h, b - x)
        k2 = f(x + c2*h, y + h*a21*k1)
        k3 = f(x + c3*h, y + h*(a31*k1 + a32*k2))
        k4 = f(x + c4*h, y + h*(a41*k1 + a42*k2 + a43*k3))
        k5 = f(x + c5*h, y + h*(a51*k1 + a52*k2 + a53*k3 + a54*k4))
        k6 = f(x + h, y + h*(a61*k1 + a62*k2 + a63*k3 + a64*k4 + a65*k5))
        yn = y + h*(b1*k1 + b3*k3 + b4*k4 + b5*k5 + b6*k6)
        k7 = f(x + h, yn)
        err = abs(h*(e1*k1 + e3*k3 + e4*k4 + e5*k5 + e6*k6 + e7*k7))
        tol = atol + rtol * max(abs(y), abs(yn))
        if err <= tol
            x += h; y = yn; k1 = k7; nsteps += 1
        end
        fac = err == 0 ? 5.0 : clamp(0.9 * (tol / err)^(1/5), 0.2, 5.0)
        h = min(h * fac, hmax)
        h < 1e-14 * max(abs(x), 1.0) && error("step size underflow at r = $x")
    end
    y, nsteps
end

"""
    phase_shift(V, k, mm, rmax; breaks)

δ_m for the reduced potential V(r) (nm^-2), integrating the variable-phase equation from a start
radius where J_m(kr)² < 1e-30 (the accumulated phase before it is below that relative size).
`breaks`: radii where V is discontinuous (the integration restarts there).
"""
function phase_shift(V, k, mm::Int, rmax; breaks = Float64[], rtol = 1e-10, atol = 1e-14)
    # start radius
    # J_m(x) ≈ (x/2)^m / m!  =>  J_m(k r0) = 1e-15 at k r0 = 2 (1e-15 m!)^(1/m)
    r0 = mm == 0 ? 1e-6 : max(1e-6, 2 * exp((log(1e-15) + loggamma(mm + 1.0)) / mm) / k)
    r0 = min(r0, rmax / 2)
    f(r, δ) = begin
        x = k * r
        s = cos(δ) * besselj(mm, x) - sin(δ) * bessely(mm, x)
        -(π / 2) * r * V(r) * s^2
    end
    pts = sort(unique(vcat(r0, filter(b -> r0 < b < rmax, breaks), rmax)))
    δ = 0.0
    for i in 1:length(pts)-1
        δ, _ = _dp45(f, δ, pts[i], pts[i+1]; rtol = rtol, atol = atol,
                     h0 = min(pts[i+1] - pts[i], π / (8k)) / 4, hmax = π / (4k))
    end
    δ
end

"Born phase shift δ_m^B = -(π/2) ∫ r V J_m(kr)² dr (test / diagnostics)."
function phase_shift_born(V, k, mm::Int, rmax; breaks = Float64[])
    pts = sort(unique(vcat(0.0, filter(b -> 0 < b < rmax, breaks), rmax)))
    -(π / 2) * quadgk(r -> r * V(r) * besselj(mm, k * r)^2, pts...; rtol = 1e-10)[1]
end

"""Phase shifts δ_0..δ_M with M chosen adaptively: stop after `nquiet` consecutive m beyond k*rcore
with |δ_m| < tol_rel * max|δ|.  Returns the vector δ[1:M+1] (δ[1] = δ_0)."""
function phase_shifts(V, k, rmax; rcore, breaks = Float64[], tol_rel = 1e-6, nquiet = 6, mmax = 5000,
                      rtol = 1e-10)
    δs = Float64[]
    quiet = 0
    for mm in 0:mmax
        δ = phase_shift(V, k, mm, rmax; breaks = breaks, rtol = rtol)
        push!(δs, δ)
        big = maximum(abs, δs)
        if mm > k * rcore && abs(δ) < tol_rel * big
            quiet += 1
            quiet >= nquiet && break
        else
            quiet = 0
        end
    end
    δs
end

"""Cross sections (nm) from δ_0..δ_M: (σ_tot, σ_tr).  `linear = true` replaces sin x by x
(the first-Born cross section from Born phase shifts, Parseval-equivalent to sc:rates)."""
function cross_sections(δs, k; linear = false)
    M = length(δs) - 1
    sn(x) = linear ? x : sin(x)
    d(m) = δs[abs(m)+1]
    st = sn(d(0))^2 + 2 * sum(sn(d(m))^2 for m in 1:M; init = 0.0)
    # transport: Σ_{m∈Z} sin²(δ_{m+1}-δ_m), δ beyond M treated as 0
    dd(m) = abs(m) <= M ? d(m) : 0.0
    str = sum(sn(dd(m + 1) - dd(m))^2 for m in -M-1:M; init = 0.0)
    (4 / k) * st, (2 / k) * str
end

"""
    scatterer_xs(m::Model, zi; k = m.kF, born = false) -> (σ_tot, σ_tr, δs)

Exact (variable-phase) or Born phase-shift cross sections of one screened Z=1 scatterer at depth zi.
"""
function scatterer_xs(m::Model, zi; k = m.kF, born = false, λ = 1.0, rmax = nothing, tol_rel = 1e-6)
    zabs = abs(zi)
    rng = max(zabs, 1 / m.qtf, m.env isa SinWell ? m.env.w : 0.0)
    R = rmax === nothing ? max((zabs > 60 ? 20 : 40) * rng, 60 / k) : rmax
    tab = URadial(m, zi; rmin = 1e-3, rmax = R, npts = 1500)
    V(r) = λ * tab(r) / m.mat.h2m
    if born
        δs = Float64[]; quiet = 0
        for mm in 0:5000
            δ = phase_shift_born(V, k, mm, R)
            push!(δs, δ)
            if mm > k * 3rng && abs(δ) < tol_rel * maximum(abs, δs)
                quiet += 1; quiet >= 6 && break
            else
                quiet = 0
            end
        end
    else
        δs = phase_shifts(V, k, R; rcore = 3rng, tol_rel = tol_rel)
    end
    σt, σtr = cross_sections(δs, k; linear = born)
    σt, σtr, δs
end
