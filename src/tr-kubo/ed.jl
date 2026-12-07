# tr-kubo: exact diagonalisation, Kubo formulas from eigenstates, Středa, twist-space Chern numbers.

fermi(E, μ, T) = T == 0 ? (E < μ ? 1.0 : (E == μ ? 0.5 : 0.0)) : 1 / (exp((E - μ) / T) + 1)

struct EDResult
    E::Vector{Float64}
    X::Matrix{ComplexF64}   # ⟨n|v_x|m⟩
    Y::Matrix{ComplexF64}   # ⟨n|v_y|m⟩
    Ω::Float64
end

function ed(L::Lattice)
    H, vx, vy = hamiltonian(L)
    F = eigen(Hermitian(Matrix(H)))
    U = F.vectors
    EDResult(F.values, U' * (vx * U), U' * (vy * U), nsites(L))
end

"""
    sigma_xy_ed(r, μ; T=0) -> σ_xy in e²/h

σ_xy = +(4π/Ω) Σ_{n≠m} f(E_n) Im(⟨n|v_x|m⟩⟨m|v_y|n⟩)/(E_n-E_m)²  (ħ = 1; spinless).
Derived in nodes/tr-kubo.md (static first-order response to H' = -qE y, j_x = q v_x/Ω,
σ_xy = j_x/E_y); sign confirmed independently by the Středa formula (test).
Pairs closer than `degtol` are skipped (degenerate pairs cancel in the full sum).
"""
function sigma_xy_ed(r::EDResult, μ; T = 0.0, degtol = 1e-10)
    E = r.E; N = length(E)
    f = fermi.(E, μ, T)
    s = 0.0
    for n in 1:N
        f[n] == 0 && continue
        for m in 1:N
            dE = E[n] - E[m]
            abs(dE) < degtol && continue
            s += f[n] * imag(r.X[n, m] * r.Y[m, n]) / dE^2
        end
    end
    4π * s / r.Ω
end

"""
    sigma_xx_ed(r, E; η) -> σ_xx(E) at T = 0 in e²/h, Kubo–Greenwood with Lorentzian δ of half-width η:
σ_xx = (2π²/Ω) Σ_{nm} |⟨n|v_x|m⟩|² δ_η(E-E_n) δ_η(E-E_m).
"""
function sigma_xx_ed(r::EDResult, E; η)
    d = @. η / π / ((E - r.E)^2 + η^2)
    2π^2 / r.Ω * real(d' * (abs2.(r.X) * d))
end

"""Number of eigenvalues below μ (T = 0)."""
count_below(E, μ) = count(<(μ), E)

"""
    streda_ed(make_lattice, Nφ, μ) -> σ_xy in e²/h

Středa: σ_xy = ∂ρ_charge/∂B|_μ = qsign e ∂n/∂B. On the torus φ = Nφ/Ω, so
σ_xy/(e²/h) = qsign [N_<(Nφ+1) - N_<(Nφ)] for μ in a spectral gap of both systems.
`make_lattice(Nφ)` builds the lattice (same disorder) at total flux Nφ; qsign is read from the
sign convention of the caller (passed explicitly).
"""
function streda_ed(make_lattice, Nφ, μ, qsign)
    E0 = eigvals(Hermitian(Matrix(hamiltonian(make_lattice(Nφ))[1])))
    E1 = eigvals(Hermitian(Matrix(hamiltonian(make_lattice(Nφ + 1))[1])))
    qsign * (count_below(E1, μ) - count_below(E0, μ))
end

"""
    chern_twist(make_lattice, nocc; nθ=8) -> Int-like Float64

Chern number of the Slater determinant of the lowest `nocc` states over the twist torus
(θ1, θ2) ∈ [0,2π)², Fukui–Hatsugai–Suzuki lattice field strength (gauge invariant, integer for any
grid if the gap above `nocc` stays open). `make_lattice(θ1, θ2)` builds the lattice with twists.
Sign: C = (1/2π) Σ arg[U1(k) U2(k+1̂) / (U1(k+2̂) U2(k))] with U_μ(k) = det Ψ(k)†Ψ(k+μ̂).
"""
function chern_twist(make_lattice, nocc; nθ = 8)
    C, g = chern_twist_all(make_lattice, [nocc]; nθ = nθ)
    C[1], g[1]
end

"""
    chern_twist_all(make_lattice, noccs; nθ=8) -> (Cs, gapmins)

As `chern_twist` for several fillings at once (one diagonalisation per twist point).
"""
function chern_twist_all(make_lattice, noccs; nθ = 8)
    nmax = maximum(noccs) + 1
    V = Matrix{Matrix{ComplexF64}}(undef, nθ, nθ)
    gapmin = fill(Inf, length(noccs))
    for j in 1:nθ, i in 1:nθ
        H = Matrix(hamiltonian(make_lattice(2π * (i - 1) / nθ, 2π * (j - 1) / nθ))[1])
        F = eigen(Hermitian(H))
        V[i, j] = F.vectors[:, 1:nmax]
        for (k, n) in enumerate(noccs)
            gapmin[k] = min(gapmin[k], F.values[n+1] - F.values[n])
        end
    end
    link(a, b) = (d = det(a' * b); d / abs(d))
    Cs = map(noccs) do nocc
        Ψ(i, j) = view(V[i, j], :, 1:nocc)
        C = 0.0
        for j in 1:nθ, i in 1:nθ
            ip = mod1(i + 1, nθ); jp = mod1(j + 1, nθ)
            U1 = link(Ψ(i, j), Ψ(ip, j)); U2 = link(Ψ(ip, j), Ψ(ip, jp))
            U3 = link(Ψ(i, jp), Ψ(ip, jp)); U4 = link(Ψ(i, j), Ψ(i, jp))
            C += angle(U1 * U2 / (U3 * U4))
        end
        C / 2π
    end
    Cs, gapmin
end

"""
    tknn(r, p, q) -> t_r

TKNN Diophantine solution for the r-th gap of the clean Hofstadter model at flux p/q:
r = q s_r + p t_r with |t_r| ≤ q/2 (Thouless et al. 1982, Eq. (5.?) — see nodes/tr-kubo.md).
"""
function tknn(r, p, q)
    for tr in -div(q, 2):div(q, 2)
        (r - p * tr) % q == 0 && return tr
    end
    error("no solution")
end
