# xv-mobility route (a): real-time Kubo transport in an explicit disorder configuration.
#
# Periodic box L×L, N×N grid (dx = L/N).  The realised potential is U(r) = (1/A) Σ_q U_q e^{iq·r},
# U_q = Σ_groups u(q; z_g) Σ_{j∈g} e^{-iq·r_j}  (scatterer positions snapped to the grid, depths
# snapped to bins of width hz: the configuration IS the snapped one), U_{q=0} = 0.
# A Fermi-surface plane wave |k0⟩ is propagated exactly (Strang split-operator, exact kinetic
# energy h2m k²); recorded:
#   a(t)    = ⟨k0|ψ(t)⟩                      -> τ_q from -ln|a|² = t/τ_q (+ transient)
#   p(t)    = ⟨ψ(t)|k·k̂0|ψ(t)⟩ / |k0|         -> τ_t from -ln p = t/τ_t (+ transient); this is the
#             velocity autocorrelation C(t) = ⟨v_x(t)v_x(0)⟩ of the Kubo–Greenwood formula for an
#             initial state with v = v0 k̂0, so σ = e² D_F ∫C dt.
# Exact second order on the SAME configuration (time-dependent Born):
#   P_k(t) = |U_{k-k0}/A|² 4 sin²(Δω t/2) / (ħ Δω)²,  Δω = h2m(k² - k0²)/ħ
#   -ln|a|² ≈ Σ_k P_k,      1 - p ≈ -Σ_k P_k (k - k0)·k̂0/|k0|.

struct Grid
    N::Int
    L::Float64
    dx::Float64
    kx::Vector{Float64}
end
Grid(N, L) = Grid(N, L, L / N, (2π / L) .* fftfreq(N, N))

kabs(g::Grid) = [sqrt(g.kx[i]^2 + g.kx[j]^2) for i in 1:g.N, j in 1:g.N]

"""Configuration: per depth group z_g a vector of grid indices (i,j) of the scatterers."""
struct Config
    groups::Vector{Tuple{Float64,Vector{Tuple{Int,Int}}}}
end

nscatterers(c::Config) = sum(length(g[2]) for g in c.groups; init = 0)

"""
    make_config(rng, g::Grid, m::Model; hz = 2.0, scale_slabs = 1.0, scale_sheets = 1.0)

Poisson numbers, uniform positions; sheets at their z_d, slab impurities at uniform random depth,
snapped to bins of width hz (bin centres).  `scale_*` multiply the densities (used for the
boosted-density route-(a) checks; rates are reported per unit density).
"""
function make_config(rng, g::Grid, m::Model; hz = 2.0, scale_slabs = 1.0, scale_sheets = 1.0)
    A = g.L^2
    groups = Tuple{Float64,Vector{Tuple{Int,Int}}}[]
    rpos() = (rand(rng, 1:g.N), rand(rng, 1:g.N))
    for (zd, nd) in m.sheets
        n = _poisson(rng, scale_sheets * nd * A)
        push!(groups, (zd, [rpos() for _ in 1:n]))
    end
    for (z1, z2, N) in m.slabs
        n = _poisson(rng, scale_slabs * N * (z2 - z1) * A)
        nb = max(1, round(Int, (z2 - z1) / hz)); h = (z2 - z1) / nb
        bins = [Tuple{Int,Int}[] for _ in 1:nb]
        for _ in 1:n
            b = clamp(floor(Int, rand(rng) * nb) + 1, 1, nb)
            push!(bins[b], rpos())
        end
        for b in 1:nb
            isempty(bins[b]) || push!(groups, (z1 + (b - 0.5) * h, bins[b]))
        end
    end
    Config(groups)
end

function _poisson(rng, λ)
    λ > 50 && return max(0, round(Int, λ + sqrt(λ) * randn(rng)))
    L = exp(-λ); k = 0; p = 1.0
    while true
        p *= rand(rng); p < L && return k; k += 1
    end
end

"""U_q on the grid (meV nm²), q=0 removed; and the real-space grid potential (meV)."""
function potential(g::Grid, m::Model, c::Config; λ = 1.0)
    N = g.N
    K = kabs(g)
    Uq = zeros(ComplexF64, N, N)
    cnt = zeros(ComplexF64, N, N)
    for (z, idx) in c.groups
        fill!(cnt, 0)
        for (i, j) in idx
            cnt[i, j] += 1
        end
        fft!(cnt)
        @inbounds for jj in 1:N, ii in 1:N
            q = K[ii, jj]
            q == 0 && continue
            Uq[ii, jj] += λ * u_screened(m, q, z) * cnt[ii, jj]
        end
    end
    Uq[1, 1] = 0
    Ur = real.(ifft(Uq)) ./ g.dx^2
    Uq, Ur
end

"""
    propagate(g, mat, Ur, k0idx, tsample, dt) -> (t, a, p)

Strang split-operator; `k0idx` = (i0, j0) grid index of the initial plane wave.
"""
function propagate(g::Grid, mat::Material, Ur::Matrix{Float64}, k0idx, tsample, dt)
    N = g.N; ħ = mat.hbar
    i0, j0 = k0idx
    k0 = (g.kx[i0], g.kx[j0]); k0n = hypot(k0...)
    ψ = zeros(ComplexF64, N, N)
    P = plan_fft!(ψ; flags = FFTW.MEASURE); IP = plan_ifft!(ψ; flags = FFTW.MEASURE)   # planning overwrites ψ
    ψ .= [cis(k0[1] * (i - 1) * g.dx + k0[2] * (j - 1) * g.dx) / N for i in 1:N, j in 1:N]
    eV = cis.(-Ur .* (dt / (2ħ)))
    eT = [cis(-mat.h2m * (g.kx[i]^2 + g.kx[j]^2) * dt / ħ) for i in 1:N, j in 1:N]
    proj = [(g.kx[i] * k0[1] + g.kx[j] * k0[2]) / k0n^2 for i in 1:N, j in 1:N]
    φ = similar(ψ)
    nsteps = round.(Int, tsample ./ dt)
    ts = Float64[]; as = ComplexF64[]; ps = Float64[]; norms = Float64[]
    step = 0
    for ns in nsteps
        while step < ns
            ψ .*= eV; P * ψ; ψ .*= eT; IP * ψ; ψ .*= eV
            step += 1
        end
        φ .= ψ; fft!(φ)
        push!(ts, step * dt)
        push!(as, φ[i0, j0] / N)
        w = 0.0; s = 0.0
        @inbounds for x in eachindex(φ)
            a2 = abs2(φ[x]); w += a2; s += a2 * proj[x]
        end
        push!(ps, s / w); push!(norms, w / N^2)
    end
    ts, as, ps, norms
end

"""Exact second-order (time-dependent Born) predictions on the same grid configuration:
returns (S_surv(t), S_mom(t)) with -ln|a|² ≈ S_surv, 1 - p ≈ S_mom.
With `ratio = θ -> |f_exact(θ)|²/|f_Born(θ)|²` (all scatterers at one depth) each |U_q|² is replaced by
the single-site exact |T|² on the same structure factor: the same-configuration prediction of route (b)
(single scattering by the exact one-ion T matrix, first order in density)."""
function second_order(g::Grid, mat::Material, Uq, k0idx, ts; ratio = nothing)
    N = g.N; ħ = mat.hbar; A = g.L^2
    i0, j0 = k0idx
    k0 = (g.kx[i0], g.kx[j0]); k0n2 = k0[1]^2 + k0[2]^2
    Ss = zeros(length(ts)); Sm = zeros(length(ts))
    @inbounds for j in 1:N, i in 1:N
        (i == i0 && j == j0) && continue
        qi = mod(i - i0, N) + 1; qj = mod(j - j0, N) + 1
        M2 = abs2(Uq[qi, qj]) / A^2
        M2 == 0 && continue
        kx, ky = g.kx[i], g.kx[j]
        if ratio !== nothing     # on-shell exact/Born |f(θ)|² ratio of one scatterer type (single depth)
            M2 *= ratio(atan(k0[1] * ky - k0[2] * kx, k0[1] * kx + k0[2] * ky))
        end
        Δω = mat.h2m * (kx^2 + ky^2 - k0n2) / ħ
        proj = ((kx - k0[1]) * k0[1] + (ky - k0[2]) * k0[2]) / k0n2
        for (n, t) in enumerate(ts)
            f = abs(Δω * t) < 1e-6 ? t^2 : 4 * sin(Δω * t / 2)^2 / Δω^2
            P = M2 * f / ħ^2
            Ss[n] += P; Sm[n] -= P * proj
        end
    end
    Ss, Sm
end

"Least-squares slope of y(t) on the window t1 ≤ t ≤ t2."
function slope(ts, ys, t1, t2)
    sel = (ts .>= t1) .& (ts .<= t2)
    x = ts[sel]; y = ys[sel]
    xm = sum(x) / length(x); ym = sum(y) / length(y)
    sum((x .- xm) .* (y .- ym)) / sum((x .- xm) .^ 2)
end

"Grid index of the plane wave closest to k (cos φ, sin φ)."
function k0_index(g::Grid, k, φ)
    n = round.(Int, (k * cos(φ), k * sin(φ)) ./ (2π / g.L))
    (mod(n[1], g.N) + 1, mod(n[2], g.N) + 1)
end
