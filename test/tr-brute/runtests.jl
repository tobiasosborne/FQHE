# Tests for node tr-brute. Run: JULIA_NUM_THREADS=2 julia --project=. test/tr-brute/runtests.jl
# Physics tests first (exact results), then internal consistency of the Chern machinery.
include(joinpath(@__DIR__, "../../src/tr-brute/tr-brute.jl"))
using .TrBrute, LinearAlgebra, Random, SparseArrays, Test
LinearAlgebra.BLAS.set_num_threads(1)
# independent implementation for cross-checks (node cl-ed-torus), if present
const CEFILE = joinpath(@__DIR__, "../../src/cl-ed-torus/cl-ed-torus.jl")
const HAVE_CE = isfile(CEFILE)
HAVE_CE && include(CEFILE)

const TB = TrBrute

"Dense gauge-1 Hamiltonian H1(θa, θb) = D̂† H2 D̂."
function H1dense(t, b, Hint, hops, dis, θa, θb)
    M = TB.dense(TwistedH(b, Hint, hops, onebody_matrix(t, dis, θa, θb)))
    Dg = Diagonal([cis(θb * TB.Jsum(s) / t.Nphi) for s in b.states])
    Dg' * M * Dg
end
setup(Nphi, N, V; kw...) = (t = Torus(Nphi; kw...); b = Basis(Nphi, N);
    (t, b, build_Hint(b, interaction_table(t, V)), build_hops(b)))

@testset "tr-brute" begin

@testset "basis: colex ranking and dimension" begin
    for (Nphi, N) in ((9, 3), (12, 4), (10, 1), (6, 6))
        b = Basis(Nphi, N)
        @test nbasis(b) == binomial(Nphi, N)
        @test all(TB.rank(b, b.states[i]) == i for i in 1:nbasis(b))
        @test all(count_ones(s) == N for s in b.states)
    end
end

@testset "Hermiticity, twist gluing relations (gauge 1)" begin
    t, b, Hint, hops = setup(9, 3, coulomb())
    @test norm(Hint - Hint') < 1e-14
    dis = white_noise(t, 0.2, MersenneTwister(3))
    θa, θb = 0.37, 1.91
    H = H1dense(t, b, Hint, hops, dis, θa, θb)
    @test norm(H - H') < 1e-12
    S = TB.shift_gauge1(Matrix{ComplexF64}(I, nbasis(b), nbasis(b)), b, θb)
    @test norm(H1dense(t, b, Hint, hops, dis, θa + 2π, θb) - S * H * S') < 1e-11
    @test norm(H1dense(t, b, Hint, hops, dis, θa, θb + 2π) - H) < 1e-11
    @test norm(S' * S - I) < 1e-12
end

@testset "exact: Laughlin zero modes of the V1 model (N = 3, 4; Nφ = 3N)" begin
    for N in (3, 4)
        t = Torus(3N); b = Basis(3N, N)
        Hint = build_Hint(b, interaction_table(t, v1model(1.0); include_q0 = true))
        e = eigvals(Symmetric(Matrix(Hint)))
        @test all(abs.(e[1:3]) .< 1e-10)          # exactly three zero modes (torus degeneracy q = 3)
        @test e[4] > 0.05
    end
    # Nφ = 3N+1, 3N+2 (quasiholes): zero-mode count of V1 on the torus = number of periodic
    # (1,3)-admissible patterns (no two particles within cyclic distance < 3); generalized-Pauli
    # counting, = (Nφ/N) C(Nφ−2N−1, N−1).
    for (Nphi, N) in ((10, 3), (11, 3), (13, 4))
        t = Torus(Nphi); b = Basis(Nphi, N)
        Hint = build_Hint(b, interaction_table(t, v1model(1.0); include_q0 = true))
        e = eigvals(Symmetric(Matrix(Hint)))
        adm = count(b.states) do s
            occ = [j for j in 0:Nphi-1 if (s >> j) & 1 == 1]
            all(mod(occ[mod1(i + 1, N)] - occ[i], Nphi) >= 3 for i in 1:N)
        end
        @test adm == Nphi * binomial(Nphi - 2N - 1, N - 1) ÷ N
        @test count(abs.(e) .< 1e-9) == adm
    end
end

@testset "exact: filled LLL energy = lattice exchange sum; Coulomb 1/3 clean degeneracy" begin
    for Nphi in (5, 7)
        t = Torus(Nphi); b = Basis(Nphi, Nphi)
        W = interaction_table(t, coulomb())
        E = build_Hint(b, W)[1, 1]
        # direct: E = (1/2A) Σ_{q≠0} Ṽ(q) (|tr ρ(q)|² − N), tr ρ(q) = Nφ (−1)^{mn/Nφ...} only if q ∈ NφΛ*
        A = t.L1 * t.L2; s = 0.0
        for m in -40:40, n in -40:40
            (m == 0 && n == 0) && continue
            q = hypot(2π * m / t.L1, 2π * n / t.L2); q^2 > 60 && continue
            tr = (mod(m, Nphi) == 0 && mod(n, Nphi) == 0) ? abs2(Nphi) : 0.0
            s += 2π / q * exp(-q^2 / 2) * (tr - Nphi)
        end
        @test E ≈ s / (2A) rtol = 1e-10
    end
    # clean Coulomb at 1/3: spectrum θ-independent and ground state exactly 3-fold degenerate
    t, b, Hint, hops = setup(12, 4, coulomb())
    z = white_noise(t, 0.0, MersenneTwister(1))
    e0 = eigvals(Hermitian(H1dense(t, b, Hint, hops, z, 0.0, 0.0)))
    e1 = eigvals(Hermitian(H1dense(t, b, Hint, hops, z, 1.3, 2.2)))
    @test norm(e0 - e1) < 1e-10
    @test e0[3] - e0[1] < 1e-10 && e0[4] - e0[3] > 0.01
end

@testset "disorder normalisation ⟨U_q U_-q⟩ = W²/A (Sheng 2003)" begin
    t = Torus(12); W = 0.3
    acc = 0.0; R = 400
    for r in 1:R
        d = white_noise(t, W, MersenneTwister(r))
        acc += sum(abs2, d.U) / length(d.U)
    end
    @test acc / R ≈ W^2 / (t.L1 * t.L2) rtol = 0.03
    d = white_noise(t, W, MersenneTwister(1))
    h = onebody_matrix(t, d, 0.4, 0.9)
    @test norm(h - h') < 1e-13
end

@testset "ν = 1 (filled LLL) and single-particle Chern numbers: C = 1" begin
    for Nphi in (4, 6, 9)
        t, b, Hint, hops = setup(Nphi, Nphi, coulomb())
        for W in (0.0, 0.1)
            dis = white_noise(t, W, MersenneTwister(Nphi))
            E, Ψ = twist_grid(t, b, Hint, hops, dis, 4, 4, 1)
            @test chern_fhs(b, Ψ, 1:1)[1] ≈ 1 atol = 1e-8
        end
    end
    # one electron in a disordered LLL: every state has an integer C, they sum to 1 (TKNN / Niu–Thouless–Wu)
    t, b, Hint, hops = setup(6, 1, coulomb())
    dis = white_noise(t, 0.2, MersenneTwister(11))
    E, Ψ = twist_grid(t, b, Hint, hops, dis, 16, 16, 6)
    Cs = [chern_fhs(b, Ψ, k:k)[1] for k in 1:6]
    @test all(abs.(Cs .- round.(Cs)) .< 1e-8)
    @test sum(Cs) ≈ 1 atol = 1e-8
    # independent check: Kubo (derivative) formula for the lowest k states, k = 1..6
    for k in (1, 3, 6)
        Ck = round(Int, chern_fhs(b, Ψ, 1:k)[1])
        if minimum(E[k+min(1, 6 - k), :, :] .- E[k, :, :]) > 0.02 || k == 6
            @test kubo_chern(t, b, Hint, hops, dis, k, 32) ≈ Ck atol = 0.02
        end
    end
end

@testset "1/3: multiplet Chern number C = 1 (V1 model and Coulomb, clean and weak disorder)" begin
    for (V, lab) in ((v1model(1.0), "V1"), (coulomb(), "Coulomb"))
        t, b, Hint, hops = setup(9, 3, V)
        for W in (0.0, 0.05)
            dis = white_noise(t, W, MersenneTwister(5))
            E, Ψ = twist_grid(t, b, Hint, hops, dis, 4, 4, 4)
            C, md = chern_fhs(b, Ψ, 1:3)
            @test C ≈ 1 atol = 1e-8
            @test minimum(E[4, :, :] .- E[3, :, :]) > 0.02
        end
    end
    # Kubo cross-check of the interacting disordered multiplet (N = 3, Nφ = 9)
    t, b, Hint, hops = setup(9, 3, coulomb())
    dis = white_noise(t, 0.08, MersenneTwister(2))
    @test kubo_chern(t, b, Hint, hops, dis, 3, 12) ≈ 1 atol = 0.02
end

@testset "twist-grid refinement and discretisation independence (gap open)" begin
    t, b, Hint, hops = setup(12, 4, coulomb())
    dis = white_noise(t, 0.06, MersenneTwister(7))
    E, Ψ = twist_grid(t, b, Hint, hops, dis, 12, 12, 7)
    C12, _ = chern_fhs(b, Ψ, 1:3)
    @test C12 ≈ 1 atol = 1e-8
    for st in (2, 3, 4)            # 6×6, 4×4, 3×3 sub-grids of the same data
        @test chern_fhs(b, Ψ, 1:3; step = st)[1] ≈ C12 atol = 1e-8
    end
    # a 2×2 grid is too coarse (records the failure mode: the result is an integer but not C)
    @show chern_fhs(b, Ψ, 1:3; step = 6)
    # second group (states 4–6), when isolated on the grid: integer and grid-independent
    g = group_cherns(b, Ψ, E; ngroups = 2)
    @test abs(g[2].C - round(g[2].C)) < 1e-8
    if g[2].gapabove > 0.01 && g[2].gapbelow > 0.01
        @test chern_fhs(b, Ψ, 4:6; step = 3)[1] ≈ g[2].C atol = 1e-8
    end
    # Wilson-loop (charge-pump) winding equals C: Σ eigenphases advances by 2π·C over the θb cycle
    φ = wilson_loop_phases(b, Ψ, 1:3)
    tot = vec(sum(φ, dims = 2))
    wind = sum(mod(tot[mod1(l + 1, 12)] - tot[l] + π, 2π) - π for l in 1:12) / 2π
    @test wind ≈ -1 atol = 1e-6     # Wilson orientation: winding of Σφ = −C_FHS (derivation in nodes/tr-brute.md)
end


@testset "cross-check vs cl-ed-torus (independent implementation), full spectra at θ = 0" begin
    if HAVE_CE
        CE = ClEdTorus
        for (N, Nphi, W) in ((3, 9, 0.0), (4, 12, 0.1), (3, 10, 0.15))
            t = Torus(Nphi); b = Basis(Nphi, N)
            Hint = build_Hint(b, interaction_table(t, coulomb())); hops = build_hops(b)
            d = W * white_noise(t, 1.0, MersenneTwister(3))
            e1 = eigvals(Hermitian(TB.dense(TwistedH(b, Hint, hops, onebody_matrix(t, d, 0.0, 0.0)))))
            T = CE.rect_torus(Nphi)
            I2 = CE.interaction(T, CE.coulomb_W(0))
            A = CE.area(T)
            # cl-ed-torus has [R_x,R_y] = +i; here e^{iq·R} = Z^m X^n e^{-iπmn/Nφ}: same matrices with m → −m
            U = Dict{Tuple{Int,Int},ComplexF64}((-m, n) => A * u for (m, n, u) in zip(d.ms, d.ns, d.U))
            h1 = W > 0 ? CE.onebody_matrix(T, 0, U) : nothing
            P = CE.TorusProblem(I2, N; onebody = h1)
            Hc = Matrix(CE.full_hamiltonian(P, CE.full_basis(Nphi, N)))
            @test maximum(abs.(e1 .- eigvals(Hermitian(Hc)))) < 1e-11
        end
    else
        @info "cl-ed-torus not present; cross-check skipped"
    end
end

end
