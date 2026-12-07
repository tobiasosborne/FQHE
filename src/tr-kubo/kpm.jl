# tr-kubo: kernel polynomial method (Weiße et al., RMP 78, 275 (2006)) for DOS, Kubo–Greenwood σ_xx
# and Kubo–Bastin σ_αβ (García, Covaci, Rappoport, PRL 114, 116602 (2015), Eqs. (1)–(5)).
#
# Rescaling: H̃ = (H - b)/a, ε̃ = (ε - b)/a, spectrum strictly inside (-1, 1).
# Kubo–Bastin (derived in nodes/tr-kubo.md, agrees with García Eq. (4) with 4/ΔE² = 1/a²):
#   σ_αβ(μ,T)/(e²/h) = (8/(Ω a²)) ∫_{-1}^{1} dε̃ f(ε̃) /(1-ε̃²)² Σ_{mn} Γ_mn(ε̃) μ_mn,
#   μ_mn = g̃_m g̃_n Tr[v_α T_m(H̃) v_β T_n(H̃)],  g̃_m = g_m/(1+δ_m0),
#   Γ_mn = T_m(ε̃) e^{inθ}(ε̃ - i n s) + e^{-imθ}(ε̃ + i m s) T_n(ε̃),  ε̃ = cos θ, s = sin θ.

jackson(M) = [((M - m + 1) * cos(π * m / (M + 1)) + sin(π * m / (M + 1)) * cot(π / (M + 1))) / (M + 1) for m in 0:M-1]

"""Gershgorin bounds of a sparse Hermitian H → (a, b) with margin."""
function kpm_scale(H; margin = 0.02)
    N = size(H, 1)
    lo = Inf; hi = -Inf
    rs = zeros(N); dg = zeros(N)
    rows = rowvals(H); vals = nonzeros(H)
    for j in 1:N, k in nzrange(H, j)
        i = rows[k]
        if i == j
            dg[i] += real(vals[k])
        else
            rs[i] += abs(vals[k])
        end
    end
    lo = minimum(dg .- rs); hi = maximum(dg .+ rs)
    a = (hi - lo) / 2 / (1 - margin); b = (hi + lo) / 2
    a, b
end

random_phase_vector(rng, N) = cis.(2π .* rand(rng, N))

"""
Chebyshev recursion: calls `visit(m, v)` with v = T_m(H̃) r for m = 0..M-1 (v reused; do not store
without copying). H̃ = (H - b I)/a.
"""
function chebyshev_foreach(visit, H, a, b, r, M)
    v0 = copy(r); v1 = (H * v0 .- b .* v0) ./ a
    visit(0, v0)
    M > 1 && visit(1, v1)
    tmp = similar(r)
    for m in 2:M-1
        mul!(tmp, H, v1)
        @. tmp = 2 * (tmp - b * v1) / a - v0
        v0, v1, tmp = v1, tmp, v0
        visit(m, v1)
    end
end

"""
    kpm_dos(H, M; R, rng) -> (moments μ_m/N per site, a, b)

μ_m = Tr[T_m(H̃)]/N by stochastic trace over R random-phase vectors.
"""
function kpm_dos_moments(H, M; R = 10, rng = Random.default_rng(), scale = kpm_scale(H))
    a, b = scale
    N = size(H, 1)
    μ = zeros(M)
    for _ in 1:R
        r = random_phase_vector(rng, N)
        chebyshev_foreach(H, a, b, r, M) do m, v
            μ[m+1] += real(dot(r, v))
        end
    end
    μ ./ (R * N), a, b
end

"""DOS per site per unit energy at energies E from moments (Jackson kernel)."""
function kpm_dos(μ, a, b, E)
    M = length(μ); g = jackson(M)
    map(E) do e
        x = (e - b) / a
        abs(x) >= 1 && return 0.0
        θ = acos(x)
        s = μ[1] * g[1] + 2 * sum(μ[m+1] * g[m+1] * cos(m * θ) for m in 1:M-1)
        s / (π * sqrt(1 - x^2)) / a
    end
end

"""Integrated DOS per site N(E) = ∫_{-∞}^{E} ρ (Jackson kernel, exact integral of the series)."""
function kpm_idos(μ, a, b, E)
    M = length(μ); g = jackson(M)
    map(E) do e
        x = clamp((e - b) / a, -1, 1)
        θ = acos(x)
        # ∫_{-1}^{x} T_m(y)/(π√(1-y²)) dy = (π - θ)/π for m=0, -sin(mθ)/(mπ) for m≥1
        s = μ[1] * g[1] * (π - θ) / π
        for m in 1:M-1
            s += 2 * μ[m+1] * g[m+1] * (-sin(m * θ) / (m * π))
        end
        s
    end
end

"""
    kpm_sigma_xx_greenwood(H, vx, Es, M; R, rng) -> σ_xx(E) at T = 0 in e²/h (Ω = N sites)

σ_xx(E) = (2π²/Ω) Tr[v_x δ(E-H) v_x δ(E-H)], δ expanded with the Jackson kernel.
Per random vector r: |u_E⟩ = δ(E-H)|r⟩, |w_E⟩ = δ(E-H) v_x|r⟩, contribution ⟨w_E| v_x |u_E⟩.
Memory 2·N·length(Es) complex numbers.
"""
function kpm_sigma_xx_greenwood(H, vx, Es, M; R = 10, rng = Random.default_rng(), scale = kpm_scale(H),
                                exact = false)
    a, b = scale
    N = size(H, 1); g = jackson(M); nE = length(Es)
    θs = acos.(clamp.((Es .- b) ./ a, -1 + 1e-12, 1 - 1e-12))
    # δ(E-H) = Σ_m c_m(E) T_m(H̃), c_m = (2-δ_m0) g_m cos(mθ)/(π a sinθ)
    coef = [(m == 0 ? 1 : 2) * g[m+1] * cos(m * θs[k]) / (π * a * sin(θs[k])) for m in 0:M-1, k in 1:nE]
    acc = zeros(nE)
    U = zeros(ComplexF64, N, nE); W = zeros(ComplexF64, N, nE)
    C = ComplexF64.(coef)
    nb = 32
    buf = zeros(ComplexF64, N, nb)
    # accumulate Σ_m T_m(H̃) r c_m(E) in BLAS-3 blocks of nb Chebyshev vectors
    function accumulate!(Out, start)
        fill!(Out, 0)
        filled = 0; m0 = 0
        chebyshev_foreach(H, a, b, start, M) do m, v
            filled == 0 && (m0 = m)
            filled += 1
            buf[:, filled] .= v
            if filled == nb || m == M - 1
                mul!(Out, view(buf, :, 1:filled), view(C, m0+1:m0+filled, :), 1, 1)
                filled = 0
            end
        end
    end
    nvec = exact ? N : R
    for kv in 1:nvec
        if exact
            r = zeros(ComplexF64, N); r[kv] = 1
        else
            r = random_phase_vector(rng, N)
        end
        accumulate!(U, r)
        accumulate!(W, vx * r)
        VU = vx * U
        for k in 1:nE
            acc[k] += real(dot(view(W, :, k), view(VU, :, k)))
        end
    end
    2π^2 .* acc ./ ((exact ? 1 : R) * N)
end

"""
    kpm_bastin_moments(H, vα, vβ, M; R, rng) -> (μ_mn matrix (kernel included), a, b, N)

μ_mn = g̃_m g̃_n Tr[v_α T_m v_β T_n]; stochastic trace.
If `exact=true`, the trace runs over all N basis vectors (tests only). `block` < M trades memory
(N·(M+block) complex numbers) for recomputing the left Chebyshev chain M/block times.
"""
function kpm_bastin_moments(H, vα, vβ, M; R = 10, rng = Random.default_rng(), scale = kpm_scale(H),
                            exact = false, block = M)
    a, b = scale
    N = size(H, 1)
    g = jackson(M); gt = [g[m+1] / (m == 0 ? 2 : 1) for m in 0:M-1]
    Lm = zeros(ComplexF64, N, block); Rn = zeros(ComplexF64, N, M)
    μ = zeros(ComplexF64, M, M)
    nvec = exact ? N : R
    for k in 1:nvec
        if exact
            r = zeros(ComplexF64, N); r[k] = 1
        else
            r = random_phase_vector(rng, N)
        end
        chebyshev_foreach(H, a, b, r, M) do m, v           # R_n = v_β T_n r  (all n stored)
            Rn[:, m+1] .= vβ * v
        end
        # L_m = T_m v_α r (v_α Hermitian), generated in blocks of `block` columns:
        # ⟨r|v_α T_m v_β T_n|r⟩ = L_m† R_n
        vr = vα * r
        for m0 in 0:block:M-1
            m1 = min(m0 + block, M) - 1
            chebyshev_foreach(H, a, b, vr, m1 + 1) do m, v
                m >= m0 && (Lm[:, m-m0+1] .= v)
            end
            nb = m1 - m0 + 1
            mul!(view(μ, m0+1:m1+1, :), view(Lm, :, 1:nb)', Rn, 1, 1)
        end
    end
    exact || (μ ./= nvec)          # stochastic: Tr ≈ mean ⟨r|·|r⟩; exact: sum over basis
    μ .= gt .* μ .* gt'
    μ, a, b, N
end

"""
Bastin integrand on a grid: returns ε̃-grid and I(ε̃) = (8/(Ω a²)) Σ_mn Γ_mn μ_mn /(1-ε̃²)²,
so that σ(μ_chem, T) = ∫ dε̃ f I. The grid covers |ε̃| ≤ cos(edge) = 0.98, the Gershgorin
range for the default margin (outside it there are no states and the exact integrand vanishes).
"""
function bastin_integrand(μ, a, N; npts = 4 * size(μ, 1), edge = acos(0.98))
    M = size(μ, 1)
    θ = range(π - edge, edge, length = npts)       # ε̃ = cos θ ascending
    x = cos.(θ); s = sin.(θ)
    T = [cos(m * θk) for θk in θ, m in 0:M-1]                       # T_m(ε̃)
    B = [cis(n * θk) * (cos(θk) - im * n * sin(θk)) for θk in θ, n in 0:M-1]
    C = [cis(-m * θk) * (cos(θk) + im * m * sin(θk)) for θk in θ, m in 0:M-1]
    # Σ_mn T_m μ_mn B_n + Σ_mn C_m μ_mn T_n
    S = vec(sum((T * μ) .* B, dims = 2)) .+ vec(sum((C * μ) .* T, dims = 2))
    I = 8 .* S ./ (N * a^2) ./ (1 .- x .^ 2) .^ 2
    collect(x), I
end

"""
    bastin_sigma(x, I, a, b, μs; T=0) -> σ(μ) in e²/h for chemical potentials μs (energy units).
Trapezoid in ε̃ over the grid. Returns complex (imag part diagnostic).
"""
function bastin_sigma(x, I, a, b, μs; T = 0.0)
    map(μs) do μc
        f = fermi.(a .* x .+ b, μc, T)
        y = f .* I
        sum((y[2:end] .+ y[1:end-1]) ./ 2 .* diff(x))
    end
end

"""
    kpm_sigma_xx_greenwood_multiM(H, vx, Es, Ms; R, rng) -> Matrix (length(Es) × length(Ms))

Same as `kpm_sigma_xx_greenwood` for several expansion orders at once (Jackson kernel of each order
applied to the same Chebyshev vectors), so the dependence on the KPM energy resolution
(≈ π a / M) is obtained from a single recursion of length maximum(Ms).
"""
function kpm_sigma_xx_greenwood_multiM(H, vx, Es, Ms; R = 1, rng = Random.default_rng(), scale = kpm_scale(H))
    a, b = scale
    N = size(H, 1); nE = length(Es); nM = length(Ms); Mmax = maximum(Ms)
    θs = acos.(clamp.((Es .- b) ./ a, -1 + 1e-12, 1 - 1e-12))
    C = zeros(ComplexF64, Mmax, nE * nM)
    for (j, M) in enumerate(Ms)
        g = jackson(M)
        for k in 1:nE, m in 0:M-1
            C[m+1, (j-1)*nE+k] = (m == 0 ? 1 : 2) * g[m+1] * cos(m * θs[k]) / (π * a * sin(θs[k]))
        end
    end
    U = zeros(ComplexF64, N, nE * nM); W = similar(U)
    nb = 32; buf = zeros(ComplexF64, N, nb)
    function accumulate!(Out, start)
        fill!(Out, 0); filled = 0; m0 = 0
        chebyshev_foreach(H, a, b, start, Mmax) do m, v
            filled == 0 && (m0 = m)
            filled += 1; buf[:, filled] .= v
            if filled == nb || m == Mmax - 1
                mul!(Out, view(buf, :, 1:filled), view(C, m0+1:m0+filled, :), 1, 1); filled = 0
            end
        end
    end
    acc = zeros(nE * nM)
    for _ in 1:R
        r = random_phase_vector(rng, N)
        accumulate!(U, r); accumulate!(W, vx * r)
        VU = vx * U
        for k in 1:nE*nM
            acc[k] += real(dot(view(W, :, k), view(VU, :, k)))
        end
    end
    reshape(2π^2 .* acc ./ (R * N), nE, nM)
end
