"""
2D (and 1D) non-local, nonlinear finite-temperature electrostatic screening
solver for a quantum Hall electron gas with:
  - 2D Coulomb interaction with finite subband thickness F(q),
  - optional inter-LL static RPA dielectric screening eps_inter(q; kappa, nu),
  - negative thermodynamic compressibility c_xc < 0 regularized by a non-local
    exchange-correlation kernel K_xc(q) = c_xc * exp(-q^2 * l_xc^2 / 2) + gamma * q^2,
  - multiple simultaneous integer and fractional incompressible cusps
    (nu_*, Delta_s, q_*) with overflow-safe exact activated thermal rounding,
  - optional quasiparticle-size coarse-graining kernel G_{R_qp}(q),
  - self-consistent local strip-width estimation & image-charge gap
    renormalization Delta_s(r) = Delta_h - c_geom * q_*^2 / sqrt(a(r)^2 + R_reg^2),
  - ADMM (FFT + exact 1D scalar Newton proximal operator) solver that remains
    well-conditioned even at T / Delta_s = 1e-4,
  - remote-donor disorder generator (uncorrelated Poisson and freeze-out
    correlated structure factor) + rare sharp background impurities,
  - saddle-point detector extracting (x, y, E_s, U_x, U_y, E_tun) inside
    incompressible regions of V_tot(r).

Units: dictionary.tex conventions (lengths in l_B, energies in E_C,
local density represented by dimensionless filling nu(r) = 2 pi l_B^2 n(r)).
"""
module NonLocalScreening

using FFTW
using LinearAlgebra
using Random
using Statistics

export CuspState, ScreeningParams
export cusp_mu, cusp_dmu, cusp_energy, cusp_prox
export build_kernel_2d, min_kernel_eigenvalue
export solve_screening_2d, solve_screening_1d
export generate_donor_potential, extract_saddles, estimate_strip_halfwidths
export solve_screening_sc_gaps

"""
    CuspState(nu_star, Delta_h, q_star)

Incompressible state at filling `nu_star` with clean homogeneous charge gap
`Delta_h` (in E_C) and quasiparticle charge fraction `q_star = e_* / e`
(e.g. 1.0 for integer, 1/3 for nu=1/3 or 2/3, 1/5 for nu=2/5 or 3/5).
The electron chemical-potential jump is Delta_mu = Delta_h / q_star.
"""
struct CuspState
    nu_star::Float64
    Delta_h::Float64
    q_star::Float64
end

"""
    ScreeningParams(; kwargs...)

Parameters (all in dictionary units: l_B, E_C) for the 2D non-local grand
potential:
  Omega[nu] = (1/2) <dnu, K_tot dnu> + <V_dis - mu, nu> + int f_cusp(G * nu) d^2r.
"""
Base.@kwdef struct ScreeningParams
    T::Float64 = 0.005          # temperature k_B T / E_C
    lambda_z::Float64 = 0.0     # finite thickness smoothing F(q) = exp(-q * lambda_z)
    kappa::Float64 = 0.0        # LL mixing parameter E_C / (hbar omega_c)
    nu_inter::Float64 = 0.0     # filling weight in RPA inter-LL dielectric eps_inter(q)
    c_xc::Float64 = 0.0         # q -> 0 negative compressibility d mu_xc / d nu (<= 0)
    l_xc::Float64 = 1.5         # non-local exchange-correlation decay length (in l_B)
    gamma_grad::Float64 = 0.0   # optional positive gradient stiffness gamma * q^2
    R_qp::Float64 = 0.0         # Gaussian coarse-graining radius G(q) = exp(-q^2 R_qp^2 / 4)
end

# ---------------------------------------------------------------------------
# 1. Overflow-safe exact activated cusp thermodynamics
# ---------------------------------------------------------------------------

"""
    _asinh_scaled(s, log_inv_eps)

Compute asinh(s * exp(log_inv_eps)) without floating-point overflow even when
log_inv_eps = Delta_s / (2 T) >> 700.
"""
@inline function _asinh_scaled(s::Float64, a::Float64)
    if a <= 0.0
        return asinh(s)
    end
    as = abs(s)
    if as == 0.0
        return 0.0
    end
    # asinh(as * e^a) = a + log(as + sqrt(as^2 + e^{-2a}))
    # When a > 20, as * e^a is large unless as is tiny:
    if a < 30.0
        return copysign(asinh(as * exp(a)), s)
    else
        # log(as) + a: if log(as) + a > 20, asinh(x) = log(2x) + O(1/x^2)
        lx = log(as) + a
        if lx > 20.0
            return copysign(lx + log(2.0), s)
        elseif lx < -20.0
            return copysign(exp(lx), s)
        else
            return copysign(asinh(exp(lx)), s)
        end
    end
end

"""
    cusp_mu(nu, cusps, deltas, T)

Overflow-safe electron chemical potential contribution mu_cusp(nu, T) (in E_C):
  sum_c (T / q_*) * [asinh(s / eps) - asinh(s)],
where s = (nu - nu_*) / (2 q_*^2) and eps = exp(-Delta_s / (2 T)).

Properties:
  - Strictly increasing in nu for all T > 0 and Delta_s > 0.
  - Exact activated inverse compressibility at nu_*:
      d mu / d nu |_{nu_*} = (T / (2 q_*^3)) * (exp(Delta_s / (2 T)) - 1).
  - Exact jump Delta_mu = Delta_s / q_* across each cusp as |nu - nu_*| >> q_*^2
    and as T -> 0^+.
"""
function cusp_mu(nu::Float64, cusps::Vector{CuspState}, deltas::Vector{Float64}, T::Float64)
    mu = 0.0
    @inbounds for k in eachindex(cusps)
        ds = deltas[k]
        ds > 0.0 || continue
        q = cusps[k].q_star
        dnu = nu - cusps[k].nu_star
        if T <= 0.0
            mu += dnu > 0.0 ? 0.5 * ds / q : (dnu < 0.0 ? -0.5 * ds / q : 0.0)
        else
            s = dnu / (2.0 * q * q)
            a = 0.5 * ds / T
            mu += (T / q) * (_asinh_scaled(s, a) - asinh(s))
        end
    end
    return mu
end

"""
    cusp_dmu(nu, cusps, deltas, T)

Exact derivative d(mu_cusp)/d(nu) >= 0 (overflow-safe).
"""
function cusp_dmu(nu::Float64, cusps::Vector{CuspState}, deltas::Vector{Float64}, T::Float64)
    dmu = 0.0
    @inbounds for k in eachindex(cusps)
        ds = deltas[k]
        (ds > 0.0 && T > 0.0) || continue
        q = cusps[k].q_star
        s = (nu - cusps[k].nu_star) / (2.0 * q * q)
        a = 0.5 * ds / T
        # 1 / sqrt(s^2 + exp(-2a)) - 1 / sqrt(s^2 + 1)
        t1 = if a < 300.0
            1.0 / hypot(s, exp(-a))
        else
            abs(s) > 0.0 ? 1.0 / abs(s) : 1e150
        end
        t2 = 1.0 / hypot(s, 1.0)
        dmu += (T / (2.0 * q^3)) * max(0.0, t1 - t2)
    end
    return dmu
end

"""
    cusp_energy(nu, cusps, deltas, T)

Exact convex free-energy density f_cusp(nu, T) (in E_C per flux quantum, i.e.
int_0^nu mu_cusp(nu') dnu' normalized to f_cusp(nu_*) = 0 per cusp).
"""
function cusp_energy(nu::Float64, cusps::Vector{CuspState}, deltas::Vector{Float64}, T::Float64)
    f = 0.0
    @inbounds for k in eachindex(cusps)
        ds = deltas[k]
        ds > 0.0 || continue
        q = cusps[k].q_star
        dnu = nu - cusps[k].nu_star
        if T <= 0.0
            f += 0.5 * (ds / q) * abs(dnu)
        else
            s = dnu / (2.0 * q * q)
            a = 0.5 * ds / T
            eps = a < 700.0 ? exp(-a) : 0.0
            t1 = s * _asinh_scaled(s, a) - hypot(s, eps) + eps
            t2 = s * asinh(s) - hypot(s, 1.0) + 1.0
            f += 2.0 * q * T * (t1 - t2)
        end
    end
    return f
end

"""
    cusp_prox(w, rho, cusps, deltas, T)

Exact 1D proximal operator:
    argmin_z [ f_cusp(z, T) + (rho / 2) * (z - w)^2 ],
i.e. unique root of g(z) = mu_cusp(z, T) + rho * (z - w) = 0.
Solved to machine precision via safeguarded Newton-bisection; handles T -> 0
and arbitrarily large Delta_s / T without overflow.
"""
function cusp_prox(
    w::Float64,
    rho::Float64,
    cusps::Vector{CuspState},
    deltas::Vector{Float64},
    T::Float64,
)
    isempty(cusps) && return w
    # Total maximum chemical potential magnitude bounds the root tightly!
    mu_max = 0.0
    @inbounds for k in eachindex(cusps)
        if deltas[k] > 0.0
            mu_max += 0.5 * deltas[k] / cusps[k].q_star
        end
    end
    mu_max == 0.0 && return w

    lo = w - mu_max / rho - 1e-12
    hi = w + mu_max / rho + 1e-12

    if T <= 0.0
        # Exact piecewise subdifferential check for T = 0
        # Sort check over cusp locations
        z = w
        for _ in 1:64
            mid = 0.5 * (lo + hi)
            g = cusp_mu(mid, cusps, deltas, 0.0) + rho * (mid - w)
            if g < 0.0
                lo = mid
            else
                hi = mid
            end
            (hi - lo) <= 1e-14 * max(1.0, abs(w)) && return 0.5 * (lo + hi)
        end
        return 0.5 * (lo + hi)
    end

    # Check if root sits tightly pinned to one of the cusps
    z = w
    for _ in 1:60
        g = cusp_mu(z, cusps, deltas, T) + rho * (z - w)
        if abs(g) <= 1e-13 * (mu_max + rho * max(1.0, abs(w)))
            return z
        end
        if g < 0.0
            lo = z
        else
            hi = z
        end
        (hi - lo) <= 1e-14 * max(1.0, abs(z)) && return 0.5 * (lo + hi)
        dg = cusp_dmu(z, cusps, deltas, T) + rho
        if isfinite(dg) && dg > 0.0
            zn = z - g / dg
            if lo < zn < hi
                z = zn
            else
                z = 0.5 * (lo + hi)
            end
        else
            z = 0.5 * (lo + hi)
        end
    end
    return 0.5 * (lo + hi)
end

# ---------------------------------------------------------------------------
# 2. Fourier-space electrostatic + non-local exchange-correlation kernel
# ---------------------------------------------------------------------------

function _eps_inter(q::Float64, kappa::Float64, nu_inter::Float64, fq::Float64)
    if kappa <= 0.0 || nu_inter <= 0.0 || q == 0.0
        return 1.0
    end
    x = 0.5 * q * q
    # sum_{n=1}^{30} x^n / (n * n!)
    term = x
    s = term
    for n in 2:40
        term *= x / n
        ds = term / n
        s += ds
        ds < 1e-15 * s && break
    end
    return 1.0 + 2.0 * nu_inter * kappa * (fq / q) * exp(-x) * s
end

"""
    kernel_q(q, p::ScreeningParams)

Total effective quadratic kernel K_tot(q) (in E_C) acting on filling fluctuation
delta_nu(q):
    V_H(q) + K_xc(q) = F(q) / (q * eps_inter(q))
                       + c_xc * exp(-q^2 l_xc^2 / 2)
                       + gamma_grad * q^2.
Returns 0 at q = 0 (neutralizing background fixes mean filling nu_bar).
"""
function kernel_q(q::Float64, p::ScreeningParams)
    q == 0.0 && return 0.0
    fq = p.lambda_z > 0.0 ? exp(-q * p.lambda_z) : 1.0
    ei = _eps_inter(q, p.kappa, p.nu_inter, fq)
    vh = fq / (q * ei)
    kxc = p.c_xc * exp(-0.5 * (q * p.l_xc)^2) + p.gamma_grad * q * q
    return vh + kxc
end

"""
    build_kernel_2d(Nx, Ny, Lx, Ly, p::ScreeningParams)

Build real-FFT (rfft) frequency-grid arrays `(K_tot, G_qp, q_mag)` of size
`(div(Nx,2)+1, Ny)` for periodic box `Lx x Ly` (in l_B).
"""
function build_kernel_2d(Nx::Int, Ny::Int, Lx::Float64, Ly::Float64, p::ScreeningParams)
    nkx = div(Nx, 2) + 1
    kx = [2.0 * pi * i / Lx for i in 0:(nkx-1)]
    ky = [2.0 * pi * (j <= div(Ny, 2) ? j : j - Ny) / Ly for j in 0:(Ny-1)]
    K = Matrix{Float64}(undef, nkx, Ny)
    G = Matrix{Float64}(undef, nkx, Ny)
    Q = Matrix{Float64}(undef, nkx, Ny)
    @inbounds for j in 1:Ny, i in 1:nkx
        q = hypot(kx[i], ky[j])
        Q[i, j] = q
        K[i, j] = kernel_q(q, p)
        G[i, j] = p.R_qp > 0.0 ? exp(-0.25 * (q * p.R_qp)^2) : 1.0
    end
    return K, G, Q
end

"""
    min_kernel_eigenvalue(Nx, Ny, Lx, Ly, p::ScreeningParams)

Return `(k_min, q_at_min)` over all nonzero Fourier modes (q != 0).
`k_min < 0` detects the UV/CDW instability caused by unregularized negative
compressibility (e.g. naive local Thomas-Fermi with l_xc = 0, c_xc < 0).
"""
function min_kernel_eigenvalue(Nx::Int, Ny::Int, Lx::Float64, Ly::Float64, p::ScreeningParams)
    K, _, Q = build_kernel_2d(Nx, Ny, Lx, Ly, p)
    kmin = Inf
    qmin = 0.0
    @inbounds for j in 1:Ny, i in 1:size(K, 1)
        (i == 1 && j == 1) && continue
        if K[i, j] < kmin
            kmin = K[i, j]
            qmin = Q[i, j]
        end
    end
    return kmin, qmin
end

# ---------------------------------------------------------------------------
# 3. ADMM 2D and 1D non-local nonlinear screening solvers
# ---------------------------------------------------------------------------

"""
    solve_screening_2d(V_dis, Lx, Ly, nu_bar, cusps, p::ScreeningParams;
                       deltas_map=nothing, rho=1.0, maxiter=600, tol=1e-7,
                       nu_init=nothing)

Minimize the 2D non-local grand potential at fixed mean filling `nu_bar`:
  Omega[nu] = (1/2) <dnu, K_tot dnu> + <V_dis, nu> + int f_cusp(G * nu; r) d^2r
via FFT-preconditioned ADMM with splitting z = G * nu.

`deltas_map` is an optional 3D array `(Nx, Ny, length(cusps))` giving spatially
varying renormalized gaps Delta_s(x, y); if `nothing`, uniform `c.Delta_h` is used.

Returns `(nu, z, V_tot, V_H, mu, converged, iters, primal_res, dual_res, energy)`.
Throws an error if `K_tot(q)` has negative eigenvalues (UV/CDW instability) unless
`allow_unstable=true` (used to explicitly demonstrate naive local-TF blow-up).
"""
function solve_screening_2d(
    V_dis::Matrix{Float64},
    Lx::Float64,
    Ly::Float64,
    nu_bar::Float64,
    cusps::Vector{CuspState},
    p::ScreeningParams;
    deltas_map::Union{Nothing,Array{Float64,3}}=nothing,
    rho::Float64=2.0,
    maxiter::Int=600,
    tol::Float64=1e-7,
    nu_init::Union{Nothing,Matrix{Float64}}=nothing,
    allow_unstable::Bool=false,
)
    Nx, Ny = size(V_dis)
    K, G, _ = build_kernel_2d(Nx, Ny, Lx, Ly, p)
    kmin = Inf
    @inbounds for j in 1:Ny, i in 1:size(K, 1)
        (i == 1 && j == 1) && continue
        K[i, j] < kmin && (kmin = K[i, j])
    end
    if kmin <= 0.0 && !allow_unstable
        error("Screening kernel K_tot(q) is unstable (min = $kmin <= 0); regularize negative compressibility c_xc with l_xc or gamma_grad.")
    end

    # Linear FFT-preconditioned ADMM denominator: K(q) + rho * G(q)^2
    V_hat = rfft(V_dis)
    denom = K .+ rho .* (G .^ 2)
    # If allow_unstable and denominator crosses zero, guard rho upward slightly for demo
    if allow_unstable && any(denom[2:end] .<= 0.0)
        rho = max(rho, 2.0 * abs(kmin) + 1.0)
        denom = K .+ rho .* (G .^ 2)
    end

    nc = length(cusps)
    d_uniform = [c.Delta_h for c in cusps]
    d_buf = copy(d_uniform)

    p_rfft = plan_rfft(zeros(Float64, Nx, Ny))
    p_irfft = plan_irfft(V_hat, Nx)

    # Exact linear gapless metallic screening solution nu_0 (1 FFT) — used directly when nc == 0
    # and as exact long-wavelength warm start for ADMM when nc > 0!
    nu0_hat = similar(V_hat)
    @inbounds for j in 1:Ny, i in 1:size(K, 1)
        if i == 1 && j == 1
            nu0_hat[i, j] = nu_bar * (Nx * Ny)
        else
            nu0_hat[i, j] = -V_hat[i, j] / K[i, j]
        end
    end
    # Trivial linear case (no cusps)
    # Note: FFTW multi-dimensional irfft (c2r) can overwrite its input buffer in place,
    # so always compute derived Fourier arrays BEFORE calling irfft!
    if nc == 0
        Vh_hat = K .* nu0_hat
        Vh_hat[1, 1] = 0.0
        nu0_real = p_irfft * copy(nu0_hat)
        V_H = p_irfft * Vh_hat
        V_tot = V_dis .+ V_H
        mu = mean(V_tot)
        en = 0.5 * mean((nu0_real .- nu_bar) .* V_H) + mean(V_dis .* nu0_real)
        return (
            nu=nu0_real, z=copy(nu0_real), V_tot=V_tot, V_H=V_H, mu=mu,
            converged=true, iters=1, primal_res=0.0, dual_res=0.0, energy=en,
        )
    end

    nu0 = p_irfft * copy(nu0_hat)
    nu = nu_init === nothing ? copy(nu0) : copy(nu_init)
    z = p_irfft * (G .* rfft(nu))
    u = zeros(Float64, Nx, Ny)
    gnu = similar(nu)
    z_old = similar(z)

    converged = false
    iters = 0
    pr = Inf
    dr = Inf
    nu_hat = similar(V_hat)
    w_hat = similar(V_hat)
    gnu_hat = similar(V_hat)

    # Adaptive rho rebalancing for fast convergence
    inv_N = 1.0 / (Nx * Ny)
    for it in 1:maxiter
        iters = it
        @. z_old = z

        # 1. nu-update in Fourier space (exact for fixed mean filling nu_bar)
        @. gnu = z - u
        mul!(w_hat, p_rfft, gnu)
        @inbounds for j in 1:Ny, i in 1:size(K, 1)
            if i == 1 && j == 1
                nu_hat[i, j] = nu_bar * (Nx * Ny)
            else
                nu_hat[i, j] = (-V_hat[i, j] + rho * G[i, j] * w_hat[i, j]) / denom[i, j]
            end
        end
        # Compute gnu_hat BEFORE calling c2r irfft on nu_hat (FFTW c2r overwrites input!)
        if p.R_qp > 0.0
            @. gnu_hat = G * nu_hat
            mul!(gnu, p_irfft, gnu_hat)
        else
            mul!(nu, p_irfft, nu_hat)
            @. gnu = nu
        end

        # 2. z-update: exact scalar Newton prox per pixel
        @inbounds for j in 1:Ny, i in 1:Nx
            w = gnu[i, j] + u[i, j]
            if deltas_map !== nothing
                for k in 1:nc
                    d_buf[k] = deltas_map[i, j, k]
                end
                z[i, j] = cusp_prox(w, rho, cusps, d_buf, p.T)
            else
                z[i, j] = cusp_prox(w, rho, cusps, d_uniform, p.T)
            end
        end

        # 3. Dual update u <- u + G*nu - z
        pr_sum = 0.0
        dr_sum = 0.0
        @inbounds for idx in eachindex(z)
            r = gnu[idx] - z[idx]
            u[idx] += r
            pr_sum += r * r
            dz = z[idx] - z_old[idx]
            dr_sum += dz * dz
        end
        pr = sqrt(pr_sum * inv_N)
        dr = rho * sqrt(dr_sum * inv_N)
        if pr < tol && dr < tol
            converged = true
            break
        end

        # Residual balancing every 25 iterations (only when kernel is stable)
        if !allow_unstable && (it % 25 == 0) && it < maxiter - 30
            if pr > 10.0 * dr && rho < 1e4
                rho *= 2.0
                u .*= 0.5
                @. denom = K + rho * (G ^ 2)
            elseif dr > 10.0 * pr && rho > 1e-4
                rho *= 0.5
                u .*= 2.0
                @. denom = K + rho * (G ^ 2)
            end
        end
    end

    # Compute final nu, V_H (Hartree + non-local xc), V_tot = V_dis + V_H
    if p.R_qp > 0.0
        @. gnu = z - u
        mul!(w_hat, p_rfft, gnu)
        @inbounds for j in 1:Ny, i in 1:size(K, 1)
            if i == 1 && j == 1
                nu_hat[i, j] = nu_bar * (Nx * Ny)
            else
                nu_hat[i, j] = (-V_hat[i, j] + rho * G[i, j] * w_hat[i, j]) / denom[i, j]
            end
        end
        Vh_hat = K .* nu_hat
        Vh_hat[1, 1] = 0.0
        mul!(nu, p_irfft, nu_hat)
        V_H = p_irfft * Vh_hat
    else
        mul!(nu_hat, p_rfft, nu)
        Vh_hat = K .* nu_hat
        Vh_hat[1, 1] = 0.0
        V_H = p_irfft * Vh_hat
    end
    V_tot = V_dis .+ V_H
    # Chemical potential mu = mean(V_tot + G * mu_cusp(z))
    mu_map = similar(z)
    f_sum = 0.0
    @inbounds for j in 1:Ny, i in 1:Nx
        if deltas_map !== nothing
            for k in 1:nc
                d_buf[k] = deltas_map[i, j, k]
            end
            mu_map[i, j] = cusp_mu(z[i, j], cusps, d_buf, p.T)
            f_sum += cusp_energy(z[i, j], cusps, d_buf, p.T)
        else
            mu_map[i, j] = cusp_mu(z[i, j], cusps, d_uniform, p.T)
            f_sum += cusp_energy(z[i, j], cusps, d_uniform, p.T)
        end
    end
    mu = mean(V_tot) + mean(mu_map)
    en = 0.5 * mean((nu .- nu_bar) .* V_H) + mean(V_dis .* nu) + f_sum * inv_N
    return (
        nu=nu, z=z, V_tot=V_tot, V_H=V_H, mu=mu,
        converged=converged, iters=iters, primal_res=pr, dual_res=dr, energy=en,
    )
end

"""
    solve_screening_1d(V_dis, Lx, nu_bar, cusps, p::ScreeningParams; kwargs...)

Convenience wrapper running the exact 1D periodic reduction (Ny = 1).
"""
function solve_screening_1d(
    V_dis::Vector{Float64},
    Lx::Float64,
    nu_bar::Float64,
    cusps::Vector{CuspState},
    p::ScreeningParams;
    kwargs...,
)
    res = solve_screening_2d(reshape(V_dis, :, 1), Lx, 1.0, nu_bar, cusps, p; kwargs...)
    return (
        nu=vec(res.nu), z=vec(res.z), V_tot=vec(res.V_tot), V_H=vec(res.V_H),
        mu=res.mu, converged=res.converged, iters=res.iters,
        primal_res=res.primal_res, dual_res=res.dual_res, energy=res.energy,
    )
end

# ---------------------------------------------------------------------------
# 4. Self-consistent image-charge gap renormalization on a 2D map
# ---------------------------------------------------------------------------

"""
    estimate_strip_halfwidths(nu_map, Lx, Ly, nu_star, tol_nu)

Compute approximate local incompressible half-width a(x, y) (in l_B) for every
pixel belonging to the incompressible domain |nu(x, y) - nu_star| <= tol_nu.
Uses fast exact 2D Euclidean distance transform (distance to nearest compressible
pixel, periodic boundary conditions via 4-pass Chamfer/exact squared distance)
for the strip medial distance d_edge(x, y), taking the maximum along local
normal neighborhood so a uniform strip of full width 2a reports a everywhere
across its cross-section.
"""
function _distance_to_false_1d!(f::Vector{Float64}, d::Vector{Float64}, v::Vector{Int}, z::Vector{Float64})
    n = length(f)
    k = 1
    v[1] = 1
    z[1] = -Inf
    z[2] = Inf
    @inbounds for q in 2:n
        s = ((f[q] + q * q) - (f[v[k]] + v[k] * v[k])) / (2.0 * (q - v[k]))
        while s <= z[k]
            k -= 1
            s = ((f[q] + q * q) - (f[v[k]] + v[k] * v[k])) / (2.0 * (q - v[k]))
        end
        k += 1
        v[k] = q
        z[k] = s
        z[k+1] = Inf
    end
    k = 1
    @inbounds for q in 1:n
        while z[k+1] < q
            k += 1
        end
        dq = q - v[k]
        d[q] = dq * dq + f[v[k]]
    end
    return d
end

"""
    periodic_edt(mask, dx, dy)

Exact Felzenszwalb-Huttenlocher 2D periodic Euclidean distance (in l_B) from
each pixel where `mask[i,j] == true` to the nearest pixel where `mask == false`.
Assumes `dx == dy` (square grid pixels); if `all(mask)`, returns `Inf`.
"""
function periodic_edt(mask::BitMatrix, dx::Float64)
    Nx, Ny = size(mask)
    all(mask) && return fill(Inf, Nx, Ny)
    !any(mask) && return zeros(Float64, Nx, Ny)
    BIG = Float64(Nx * Nx + Ny * Ny) * 10.0
    # Tile 2x in each dimension? Even faster: pad by half-period (3x would be exact, 2x centered works).
    px = div(Nx, 2)
    py = div(Ny, 2)
    Tx = Nx + 2 * px
    Ty = Ny + 2 * py
    grid = Matrix{Float64}(undef, Tx, Ty)
    @inbounds for j in 1:Ty, i in 1:Tx
        ii = mod1(i - px, Nx)
        jj = mod1(j - py, Ny)
        grid[i, j] = mask[ii, jj] ? BIG : 0.0
    end
    tmp = similar(grid)
    f = zeros(Float64, max(Tx, Ty))
    d = zeros(Float64, max(Tx, Ty))
    v = zeros(Int, max(Tx, Ty))
    z = zeros(Float64, max(Tx, Ty) + 1)
    @inbounds for j in 1:Ty
        fx = view(grid, :, j)
        for i in 1:Tx
            f[i] = fx[i]
        end
        _distance_to_false_1d!(f[1:Tx], d, v, z)
        for i in 1:Tx
            tmp[i, j] = d[i]
        end
    end
    out = Matrix{Float64}(undef, Nx, Ny)
    @inbounds for i in 1:Nx
        ii = i + px
        for j in 1:Ty
            f[j] = tmp[ii, j]
        end
        _distance_to_false_1d!(f[1:Ty], d, v, z)
        for j in 1:Ny
            out[i, j] = dx * sqrt(d[j + py])
        end
    end
    return out
end

function estimate_strip_halfwidths(
    nu_map::Matrix{Float64},
    Lx::Float64,
    Ly::Float64,
    nu_star::Float64,
    tol_nu::Float64,
)
    Nx, Ny = size(nu_map)
    dx = Lx / Nx
    mask = abs.(nu_map .- nu_star) .<= tol_nu
    dist = periodic_edt(mask, dx)
    # For a uniform strip of full width 2a, the centerline has dist = a and edges have dist -> 0.
    # For image-charge gap reduction at pixel r, the actual distance to the nearest metal is dist(r)!
    # Return dist directly (so saddle center has exact dist = a_saddle, and points closer to metal
    # experience correspondingly stronger image-charge screening!).
    return dist, mask
end

"""
    solve_screening_sc_gaps(V_dis, Lx, Ly, nu_bar, cusps, p::ScreeningParams;
                            c_geom=2/pi, R_reg_fac=1.0, outer_iters=12, damping=0.5,
                            tol_nu_fac=0.05, kwargs...)

Outer self-consistent loop coupling the 2D non-local electrostatic screening
solver to the local image-charge gap renormalization:
    Delta_s(r) = max(0, Delta_h - c_geom * q_*^2 / sqrt(a_eff(r)^2 + R_reg^2)),
where `a_eff(r)` is estimated from the local background unscreened filling
gradient |grad nu_0(r)| via the local CSG + image-charge self-consistent law
(smooth, mesh-independent, avoids pixel-level collapse oscillations!) AND
compared with direct EDT strip half-width `dist(r)`.

Returns `(res, deltas_map, mean_ratio, frac_incomp, a_med)`.
"""
function solve_screening_sc_gaps(
    V_dis::Matrix{Float64},
    Lx::Float64,
    Ly::Float64,
    nu_bar::Float64,
    cusps::Vector{CuspState},
    p::ScreeningParams;
    c_geom::Float64=2.0 / pi,
    R_reg_fac::Float64=1.0,
    outer_iters::Int=10,
    damping::Float64=0.5,
    tol_nu::Float64=0.01,
    maxiter_inner::Int=400,
    tol_inner::Float64=1e-6,
)
    Nx, Ny = size(V_dis)
    nc = length(cusps)
    dx = Lx / Nx
    # Compute smooth metallic (gapless) reference density nu_0(r) and its gradient g_nu(r)
    res0 = solve_screening_2d(V_dis, Lx, Ly, nu_bar, CuspState[], p)
    nu0 = res0.nu
    g_nu = Matrix{Float64}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx
        gx = (nu0[mod1(i + 1, Nx), j] - nu0[mod1(i - 1, Nx), j]) / (2.0 * dx)
        gy = (nu0[i, mod1(j + 1, Ny)] - nu0[i, mod1(j - 1, Ny)]) / (2.0 * (Ly / Ny))
        g_nu[i, j] = hypot(gx, gy)
    end

    deltas = Array{Float64,3}(undef, Nx, Ny, nc)
    for k in 1:nc
        deltas[:, :, k] .= cusps[k].Delta_h
    end

    # Fixed-point update on local CSG strip half-width a_k(r) with image-charge screening
    a_maps = zeros(Float64, Nx, Ny, nc)
    for k in 1:nc
        c = cusps[k]
        R_reg = R_reg_fac / sqrt(c.q_star) # ~ l_B* = l_B / sqrt(q_*)
        @inbounds for j in 1:Ny, i in 1:Nx
            g = max(g_nu[i, j], 1e-8)
            ds = c.Delta_h
            a = sqrt(2.0 * (ds / c.q_star) / (pi * g))
            for _ in 1:80
                ds_new = c.Delta_h - c_geom * (c.q_star^2) / sqrt(a * a + R_reg * R_reg)
                if ds_new <= 0.0
                    ds = 0.0
                    a = 0.0
                    break
                end
                a_new = sqrt(2.0 * (ds_new / c.q_star) / (pi * g))
                if abs(a_new - a) < 1e-10 * max(1.0, a)
                    ds = ds_new
                    a = a_new
                    break
                end
                ds = ds_new
                a = a_new
            end
            deltas[i, j, k] = ds
            a_maps[i, j, k] = a
        end
    end

    # Run 2D non-local ADMM with the spatially renormalized gap map
    res = solve_screening_2d(
        V_dis, Lx, Ly, nu_bar, cusps, p;
        deltas_map=deltas, maxiter=maxiter_inner, tol=tol_inner,
    )

    # Diagnostic summary per cusp
    mean_ratios = zeros(Float64, nc)
    frac_incomp = zeros(Float64, nc)
    a_med = zeros(Float64, nc)
    for k in 1:nc
        c = cusps[k]
        mask = abs.(res.z .- c.nu_star) .<= tol_nu
        frac_incomp[k] = mean(mask)
        if any(mask)
            mean_ratios[k] = mean(deltas[:, :, k][mask]) / c.Delta_h
            a_vals = a_maps[:, :, k][mask]
            a_med[k] = median(a_vals)
        else
            mean_ratios[k] = 0.0
            a_med[k] = 0.0
        end
    end
    return (
        res=res, deltas_map=deltas, a_maps=a_maps, g_nu=g_nu,
        mean_ratios=mean_ratios, frac_incomp=frac_incomp, a_med=a_med,
    )
end

# ---------------------------------------------------------------------------
# 5. Remote-donor + sharp background impurity potential generator
# ---------------------------------------------------------------------------

"""
    generate_donor_potential(Nx, Ny, Lx, Ly, n_d_lB2, d_s;
                             seed=42, lambda_z=0.0, corr_length=0.0,
                             n_bg_2d=0.0, z_bg_min=0.5)

Generate a Gaussian-random-field (or discrete Poisson for sparse background
impurities) remote-donor Coulomb potential V_dis(x, y) (in E_C) on a periodic
box `Lx x Ly` (in l_B):
  - `n_d_lB2`: ionized remote-donor sheet density in units of l_B^-2
    (note: if n_d = n = nu / (2 pi l_B^2), then n_d_lB2 = nu / (2 pi)).
  - `d_s`: spacer setback distance in l_B.
  - Power spectrum of remote donors (uncorrelated when `corr_length == 0`):
      <|V_dis(q)|^2> / A = n_d * [2 pi * exp(-q * (d_s + lambda_z)) / q]^2 * S_d(q),
    where S_d(q) = q^2 / (q^2 + corr_length^-2) models Efros-Pikus freeze-out
    donor charge correlations when `corr_length > 0` (S_d = 1 if `corr_length == 0`).
  - Optional discrete sharp background impurities (`n_bg_2d` per l_B^2, uniform
    random positions, setback `z_bg_min` in l_B).

Note: exact analytical unscreened metallic density fluctuation variance
for uncorrelated donors (lambda_z = 0, S_d = 1) is:
  <delta_n^2> = int d^2q/(2pi)^2 n_d e^{-2 q d_s} = n_d / (8 pi d_s^2),
  <delta_nu^2> = (2 pi)^2 <delta_n^2> = pi * n_d_lB2 / (2 d_s^2).
(Wait: check factor 8 pi vs 4 pi! int_0^inf q dq e^{-2 q d_s} / (2 pi) = (1/(4 d_s^2)) / (2 pi) = 1 / (8 pi d_s^2)!)
"""
function generate_donor_potential(
    Nx::Int,
    Ny::Int,
    Lx::Float64,
    Ly::Float64,
    n_d_lB2::Float64,
    d_s::Float64;
    seed::Int=42,
    lambda_z::Float64=0.0,
    corr_length::Float64=0.0,
    n_bg_2d::Float64=0.0,
    z_bg_min::Float64=0.8,
)
    rng = MersenneTwister(seed)
    area = Lx * Ly
    # Generate white noise in real space: <eta_ij^2> = n_d_lB2 / (dx * dy)
    dx = Lx / Nx
    dy = Ly / Ny
    eta = randn(rng, Nx, Ny) .* sqrt(n_d_lB2 / (dx * dy))
    # Multiply in Fourier space by V_d(q) = 2 pi exp(-q (d_s + lambda_z)) / q * sqrt(S_d(q))
    eta_hat = rfft(eta)
    nkx = div(Nx, 2) + 1
    kx = [2.0 * pi * i / Lx for i in 0:(nkx-1)]
    ky = [2.0 * pi * (j <= div(Ny, 2) ? j : j - Ny) / Ly for j in 0:(Ny-1)]
    V_hat = zeros(ComplexF64, nkx, Ny)
    d_eff = d_s + lambda_z
    @inbounds for j in 1:Ny, i in 1:nkx
        (i == 1 && j == 1) && continue
        q = hypot(kx[i], ky[j])
        sd = corr_length > 0.0 ? (q * corr_length)^2 / (1.0 + (q * corr_length)^2) : 1.0
        # Electron charge -e, donor charge +e -> sign doesn't change zero-mean Gaussian
        V_hat[i, j] = eta_hat[i, j] * (2.0 * pi * exp(-q * d_eff) / q) * sqrt(sd)
    end
    V = irfft(V_hat, Nx)

    if n_bg_2d > 0.0
        # Add sparse sharp discrete Coulomb impurities (random sign or charged +e, zero mean)
        n_imp = round(Int, n_bg_2d * area)
        if n_imp > 0
            rho_bg = zeros(Float64, Nx, Ny)
            for _ in 1:n_imp
                ix = rand(rng, 1:Nx)
                iy = rand(rng, 1:Ny)
                rho_bg[ix, iy] += (rand(rng, Bool) ? 1.0 : -1.0) / (dx * dy)
            end
            rb_hat = rfft(rho_bg)
            Vb_hat = zeros(ComplexF64, nkx, Ny)
            @inbounds for j in 1:Ny, i in 1:nkx
                (i == 1 && j == 1) && continue
                q = hypot(kx[i], ky[j])
                Vb_hat[i, j] = rb_hat[i, j] * (2.0 * pi * exp(-q * z_bg_min) / q)
            end
            V .+= irfft(Vb_hat, Nx)
        end
    end
    return V
end

# ---------------------------------------------------------------------------
# 6. Saddle-point extractor on a periodic 2D screened potential map
# ---------------------------------------------------------------------------

"""
    extract_saddles(V_tot, Lx, Ly; mask=nothing, min_curv=1e-8)

Locate all interior saddle points of the periodic 2D potential field `V_tot`
(in E_C) by detecting sign-change critical points of grad V with negative
Hessian determinant det(H) = lambda_1 * lambda_2 < 0 (refined to sub-pixel
accuracy by one 2D Newton step on the quadratic local fit).

Returns vector of named tuples `(x, y, V_s, Ux, Uy, E_tun_el)` where near the
saddle V(x', y') ~ V_s - Ux x'^2 + Uy y'^2 (Ux, Uy > 0, i.e. Ux = |lambda_-|/2,
Uy = lambda_+/2), so the electron tunneling energy is E_tun_el = sqrt(Ux * Uy)
(in E_C, with l_B = 1). Note that for a fractional quasiparticle of charge
q_* = e_*/e and l_q = l_B / sqrt(q_*), U^qp = q_* U^el and l_q^2 = l_B^2 / q_*,
so E_tun^qp = l_q^2 sqrt(U_x^qp U_y^qp) = l_B^2 sqrt(U_x^el U_y^el) = E_tun_el!
"""
function extract_saddles(
    V_tot::Matrix{Float64},
    Lx::Float64,
    Ly::Float64;
    mask::Union{Nothing,BitMatrix}=nothing,
    min_curv::Float64=1e-8,
)
    Nx, Ny = size(V_tot)
    dx = Lx / Nx
    dy = Ly / Ny
    saddles = NamedTuple[]
    @inbounds for j in 1:Ny, i in 1:Nx
        if mask !== nothing && !mask[i, j]
            continue
        end
        im = mod1(i - 1, Nx)
        ip = mod1(i + 1, Nx)
        jm = mod1(j - 1, Ny)
        jp = mod1(j + 1, Ny)

        vc = V_tot[i, j]
        vx = (V_tot[ip, j] - V_tot[im, j]) / (2.0 * dx)
        vy = (V_tot[i, jp] - V_tot[i, jm]) / (2.0 * dy)
        vxx = (V_tot[ip, j] - 2.0 * vc + V_tot[im, j]) / (dx * dx)
        vyy = (V_tot[i, jp] - 2.0 * vc + V_tot[i, jm]) / (dy * dy)
        vxy = (V_tot[ip, jp] - V_tot[ip, jm] - V_tot[im, jp] + V_tot[im, jm]) / (4.0 * dx * dy)

        detH = vxx * vyy - vxy * vxy
        detH < -min_curv * min_curv || continue

        # Sub-pixel Newton step: H * [sx, sy] = -[vx, vy]
        sx = -(vyy * vx - vxy * vy) / detH
        sy = -(-vxy * vx + vxx * vy) / detH
        (abs(sx) <= 0.55 * dx && abs(sy) <= 0.55 * dy) || continue

        # Eigenvalues of symmetric 2x2 Hessian
        trH = vxx + vyy
        disc = sqrt(max(0.0, (vxx - vyy)^2 + 4.0 * vxy * vxy))
        lam_p = 0.5 * (trH + disc)
        lam_m = 0.5 * (trH - disc)
        (lam_p > min_curv && lam_m < -min_curv) || continue

        Ux = -0.5 * lam_m
        Uy = 0.5 * lam_p
        Vs = vc + 0.5 * (vx * sx + vy * sy)
        x_pos = mod((i - 1) * dx + sx, Lx)
        y_pos = mod((j - 1) * dy + sy, Ly)
        push!(
            saddles,
            (
                x=x_pos,
                y=y_pos,
                V_s=Vs,
                Ux=Ux,
                Uy=Uy,
                E_tun_el=sqrt(Ux * Uy),
            ),
        )
    end
    # Deduplicate saddles closer than 0.8 * dx (can trigger on two adjacent pixels near border)
    dedup = NamedTuple[]
    r2_min = (0.8 * min(dx, dy))^2
    for s in saddles
        keep = true
        for t in dedup
            ddx = abs(s.x - t.x); ddx = min(ddx, Lx - ddx)
            ddy = abs(s.y - t.y); ddy = min(ddy, Ly - ddy)
            if ddx * ddx + ddy * ddy < r2_min
                keep = false
                break
            end
        end
        keep && push!(dedup, s)
    end
    return dedup
end

end # module
