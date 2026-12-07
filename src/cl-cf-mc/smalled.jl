# Small, self-contained LLL exact diagonalisation on the sphere (Coulomb, chord distance), used only
# to check the CF wavefunctions (overlaps, exact expectation values). Independent of cl-ed-sphere.
#
# Interaction: 1/r_chord = (1/R) / sqrt(2 - 2cosγ) = (1/R) Σ_l P_l(cosγ) (Legendre generating function
# at t = 1), and P_l(cosγ12) = 4π/(2l+1) Σ_μ Y*_{lμ}(1) Y_{lμ}(2) (addition theorem).
# LLL orbitals at flux 2Q: φ_m = N_m u^{Q+m} v^{Q-m}, N_m² = (2Q+1)/(4π) C(2Q, Q-m)  (normalised; see
# JK review Eq. (mh) with n = 0). Units: lengths ℓ_B, R = sqrt(Q), energies E_C.

using LinearAlgebra
using SparseArrays
using KrylovKit

"Gauss–Legendre nodes/weights on [-1,1] (Golub–Welsch)."
function gausslegendre(n)
    β = [k / sqrt(4k^2 - 1) for k in 1:n-1]
    E = eigen(SymTridiagonal(zeros(n), β))
    E.values, 2 .* E.vectors[1, :] .^ 2
end

"Normalised associated Legendre f_{l,μ}(x), μ ≥ 0, with ∫_{-1}^{1} f² dx = 1 (no Condon–Shortley sign)."
function assoc_legendre_norm(l, μ, x)
    # start: P̄_μ^μ ∝ (1-x²)^{μ/2}
    pmm = 1.0
    fac = sqrt(1 - x^2)
    for k in 1:μ
        pmm *= fac * sqrt((2k + 1) / (2k))
    end
    pmm *= sqrt(1 / 2)          # normalisation for l = μ: ∫ f² dx = 1
    l == μ && return pmm
    pmm1 = x * sqrt(2μ + 3) * pmm
    l == μ + 1 && return pmm1
    pll = 0.0
    for ll in μ+2:l
        a = sqrt((4ll^2 - 1) / (ll^2 - μ^2))
        b = sqrt(((ll - 1)^2 - μ^2) / (4(ll - 1)^2 - 1))
        pll = a * (x * pmm1 - b * pmm)
        pmm, pmm1 = pmm1, pll
    end
    pll
end

"""Two-body Coulomb matrix elements V[m1,m2,m3,m4] = <m1 m2|1/r|m3 m4> (orbital indices 1..2Q+1, i ↔ m = i-1-Q)."""
function coulomb_tensor(twoQ)
    Q = twoQ / 2; R = sqrt(Q); norb = twoQ + 1
    xs, ws = gausslegendre(2twoQ + 4)
    lognm(i) = 0.5 * (log((twoQ + 1) / (4π)) + logbinom(twoQ, twoQ - (i - 1)))  # C(2Q, Q-m), Q-m = 2Q-(i-1)
    # one-body integrals M[l][μ+..](i1, i3) = ∫ φ*_{i1} Y*_{lμ} φ_{i3} dΩ, μ = m3 - m1 (real)
    M = Dict{Tuple{Int,Int},Matrix{Float64}}()
    for l in 0:twoQ, μ in -l:l
        A = zeros(norb, norb)
        for i1 in 1:norb, i3 in 1:norb
            (i3 - i1) == μ || continue
            # c^a s^b with a = 2Q + m1 + m3, b = 2Q - m1 - m3; m = i-1-Q → m1+m3 = i1+i3-2-2Q
            a = i1 + i3 - 2; b = 2twoQ - a
            s = 0.0
            for (x, w) in zip(xs, ws)
                c2 = (1 + x) / 2; s2 = (1 - x) / 2
                s += w * c2^(a / 2) * s2^(b / 2) * assoc_legendre_norm(l, abs(μ), x)
            end
            A[i1, i3] = 2π / sqrt(2π) * exp(lognm(i1) + lognm(i3)) * s
        end
        M[(l, μ)] = A
    end
    V = zeros(norb, norb, norb, norb)
    for l in 0:twoQ, μ in -l:l
        A = M[(l, μ)]; B = M[(l, -μ)]     # <m2|Y_{lμ}|m4> = ∫φ*_{m2} f e^{iμφ} φ_{m4}: needs m4 - m2 = -μ
        pref = 4π / (2l + 1) / R
        for i1 in 1:norb, i3 in 1:norb
            A[i1, i3] == 0 && continue
            for i2 in 1:norb
                i4 = i1 + i2 - i3
                1 <= i4 <= norb || continue
                V[i1, i2, i3, i4] += pref * A[i1, i3] * B[i2, i4]
            end
        end
    end
    V
end

"Fock basis (bitmasks over 2Q+1 orbitals) with N particles and total 2L_z = twoLz."
function fock_basis(N, twoQ, twoLz=iseven(N * twoQ) ? 0 : 1)
    norb = twoQ + 1
    states = Int[]
    for comb in combinations_bits(norb, N)
        tlz = sum(2(i - 1) - twoQ for i in 1:norb if (comb >> (i - 1)) & 1 == 1)
        tlz == twoLz && push!(states, comb)
    end
    states
end

function combinations_bits(n, k)
    out = Int[]
    function rec(start, left, acc)
        left == 0 && (push!(out, acc); return)
        for i in start:n-left+1
            rec(i + 1, left - 1, acc | (1 << (i - 1)))
        end
    end
    rec(1, k, 0)
    out
end

"Sign of applying annihilation/creation at orbital i (1-based) to bitmask s: (-1)^{# occupied below i}."
@inline fsign(s, i) = isodd(count_ones(s & ((1 << (i - 1)) - 1))) ? -1 : 1

"""Sparse Hamiltonian H = ½ Σ V[m1,m2,m3,m4] c†_{m1} c†_{m2} c_{m4} c_{m3} on the given basis."""
function hamiltonian(basis, twoQ, V)
    norb = twoQ + 1
    idx = Dict(s => k for (k, s) in enumerate(basis))
    I = Int[]; J = Int[]; X = Float64[]
    for (col, s) in enumerate(basis)
        occ = [i for i in 1:norb if (s >> (i - 1)) & 1 == 1]
        for i3 in occ, i4 in occ
            i3 == i4 && continue
            s1 = s & ~(1 << (i3 - 1)); sg1 = fsign(s, i3)
            s2 = s1 & ~(1 << (i4 - 1)); sg2 = fsign(s1, i4)
            # c_{m4} c_{m3}: apply c_{m3} first then c_{m4}
            for i2 in 1:norb
                (s2 >> (i2 - 1)) & 1 == 1 && continue
                i1 = i3 + i4 - i2
                (1 <= i1 <= norb && i1 != i2) || continue
                (s2 >> (i1 - 1)) & 1 == 1 && continue
                v = V[i1, i2, i3, i4]
                v == 0 && continue
                s3 = s2 | (1 << (i2 - 1)); sg3 = fsign(s2, i2)
                s4 = s3 | (1 << (i1 - 1)); sg4 = fsign(s3, i1)
                row = idx[s4]
                push!(I, row); push!(J, col); push!(X, 0.5 * v * sg1 * sg2 * sg3 * sg4)
            end
        end
    end
    sparse(I, J, X, length(basis), length(basis))
end

"""Lowest eigenpairs of the Coulomb Hamiltonian at (N, 2Q) in the L_z sector; energies are TOTAL
energies including the background -N²/(2R)."""
function ed_lowest(N, twoQ; howmany=1, twoLz=nothing)
    basis = twoLz === nothing ? fock_basis(N, twoQ) : fock_basis(N, twoQ, twoLz)
    V = coulomb_tensor(twoQ)
    H = hamiltonian(basis, twoQ, V)
    R = sqrt(twoQ / 2)
    if length(basis) <= 400
        E = eigen(Symmetric(Matrix(H)))
        vals = E.values[1:howmany]; vecs = [E.vectors[:, k] for k in 1:howmany]
    else
        vals, vecs, _ = eigsolve(H, length(basis) > 0 ? rand(length(basis)) .- 0.5 : nothing, howmany, :SR; ishermitian=true, tol=1e-12)
        vals = vals[1:howmany]; vecs = vecs[1:howmany]
    end
    (energies=vals .- N^2 / (2R), vectors=vecs, basis=basis, H=H, R=R)
end

"Value of the normalised Slater determinant for occupation bitmask s at spinors (u,v)."
function slater_value(s, twoQ, u, v)
    N = length(u)
    occ = [i for i in 1:twoQ+1 if (s >> (i - 1)) & 1 == 1]
    M = Matrix{ComplexF64}(undef, N, N)
    for (a, i) in enumerate(occ)
        lnm = 0.5 * (log((twoQ + 1) / (4π)) + logbinom(twoQ, twoQ - (i - 1)))
        cm = exp(lnm)
        for j in 1:N
            M[a, j] = cm * u[j]^(i - 1) * v[j]^(twoQ - (i - 1))   # u^{Q+m} v^{Q-m}, Q+m = i-1
        end
    end
    det(M)
end

"""Fock-space coefficients of a CF wavefunction (spec) in `basis`, by least squares on random
configurations. Returns (c normalised, relative residual)."""
function cf_fock_coefficients(spec::CFSpec, basis; nsamples=3length(basis) + 50, rng=Xoshiro(7))
    W = CFWork(Float64, spec)
    N = spec.N
    Φ = zeros(ComplexF64, nsamples, length(basis)); ψ = zeros(ComplexF64, nsamples)
    for r in 1:nsamples
        z = 2 .* rand(rng, N) .- 1; φ = 2π .* rand(rng, N)
        sp = spinor.(acos.(z), φ); u = first.(sp); v = last.(sp)
        val = psi_value(W, u, v)
        ψ[r] = val
        for (k, s) in enumerate(basis)
            Φ[r, k] = slater_value(s, spec.twoQ, u, v)
        end
        # row weighting: normalise each equation by the size of the basis row (balances the fit)
        sc = norm(view(Φ, r, :)) + 1e-300
        Φ[r, :] ./= sc; ψ[r] /= sc
    end
    # the CF value carries an arbitrary constant: rescale ψ to O(1)
    ψ ./= norm(ψ) / sqrt(nsamples)
    c = Φ \ ψ
    res = norm(Φ * c - ψ) / norm(ψ)
    c ./ norm(c), res
end
