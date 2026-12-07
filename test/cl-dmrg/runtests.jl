# Tests for node cl-dmrg:  JULIA_NUM_THREADS=2 julia --project=. test/cl-dmrg/runtests.jl
# Physics checks, in order: exact analytic results, independent implementations, literature.
using Test, LinearAlgebra, ITensors, ITensorMPS
isdefined(@__MODULE__, :ClDMRG) || include(joinpath(@__DIR__, "..", "..", "src", "cl-dmrg", "cl-dmrg.jl"))
const CD = ClDMRG
ITensors.disable_warn_order()

@testset "cl-dmrg" begin

@testset "form factors and plane limits" begin
    # thickness form factor: closed form vs direct double quadrature (square well, w = 3 ℓ_B)
    ρ(z) = 2 / 3 * sin(π * z / 3)^2
    for q in (1e-6, 1e-3, 0.1, 1.0, 5.0)
        @test abs(CD.ff_square_well(q, 3.0) - CD.ff_quadrature(q, ρ, 3.0)) < 1e-13
    end
    @test CD.ff_square_well(0.0, 3.0) == 1.0
    # LLL Coulomb plane pseudopotential V_1 = √π/4 and ∫d²q/(2π)² Ṽ = √(π/2) (exact)
    I = CD.CylInteraction(10.0)
    @test CD.Vm_plane(I, 1) ≈ sqrt(π) / 4 atol = 1e-13
    @test CD.I2D(I) ≈ sqrt(π / 2) atol = 1e-13
    # pseudopotential interaction reproduces its own V_m (normalisation of Ṽ for :pseudo)
    Ip = CD.CylInteraction(10.0; kind=:pseudo, pseudo=Dict(1 => 1.0, 3 => 0.3))
    @test CD.Vm_plane(Ip, 1) ≈ 1.0 atol = 1e-12
    @test CD.Vm_plane(Ip, 3) ≈ 0.3 atol = 1e-12
    @test abs(CD.Vm_plane(Ip, 5)) < 1e-12
end

@testset "fast matrix elements vs adaptive quadrature" begin
    for (L, n, w) in ((12.0, 0, 0.0), (8.0, 1, 3.0))
        I = CD.CylInteraction(L; n=n, thickness=w)
        err = 0.0
        for t in (1, 5), s in (0, 3, 60)
            err = max(err, abs(CD.Vts(I, t, s) - CD.Vts_adaptive(I, t, s)))
        end
        for s in (1, 50)
            err = max(err, abs(CD.Wreg(I, s) - CD.Wreg_adaptive(I, s)))
        end
        @test err < 1e-13
    end
end

@testset "filled Landau level: E/N = -½∫Ṽ exactly at any L" begin
    # Analytic: for ν = 1 the only contribution is exchange; with the self-image convention
    # E/N = −½ ∫ d²q/(2π)² Ṽ(q) independent of L (−√(π/8) for n = 0, zero thickness).
    for (L, n, w) in ((7.0, 0, 0.0), (11.0, 0, 0.0), (9.0, 1, 0.0), (9.0, 0, 2.0))
        I = CD.CylInteraction(L; n=n, thickness=w)
        spec = CD.hamspec(I, 1.0; tol=1e-13)
        SV, i2, es = CD.energy_constants(I)
        @test sum(spec.Dn) + es ≈ -i2 / 2 atol = 1e-11
    end
end

@testset "MPO equals ED Hamiltonian (exact FSM)" begin
    for (kind, L, n, w, N, μ) in ((:coulomb, 6.0, 0, 0.0, 8, 0.0), (:coulomb, 5.0, 1, 2.0, 8, 0.0),
                                  (:coulomb, 6.0, 0, 0.0, 8, 0.1), (:pseudo, 6.0, 0, 0.0, 8, 0.0))
        I = kind == :pseudo ? CD.CylInteraction(L; kind=:pseudo, pseudo=Dict(1 => 1.0)) :
            CD.CylInteraction(L; n=n, thickness=w, μ=μ)
        spec = CD.hamspec_finite(I, 1 / 3, N)
        fsm = CD.build_fsm(spec; mode=:exact)
        s = [CD.orbital_site(0, 1) for j in 1:N]
        Hm = CD.dense_matrix(CD.finite_mpo(fsm, s), s)
        He, _ = CD.ed_hamiltonian(I, N; ν=1 / 3)
        @test norm(Hm - Matrix(He), Inf) < 1e-13 * max(1, norm(Hm, Inf))
    end
end

@testset "V1-only Laughlin 1/3 is an exact zero mode (finite DMRG, open cylinder)" begin
    # Pure V_1 (plane pseudopotential u_1 = 1) is positive semidefinite; the Laughlin state with
    # N_orb = 3(N_e − 1) + 1 is its unique zero mode. Finite DMRG with the FSM MPO must reach 0.
    L = 7.0; Ne = 4; N = 3(Ne - 1) + 1
    I = CD.CylInteraction(L; kind=:pseudo, pseudo=Dict(1 => 1.0))
    spec = CD.hamspec_finite(I, 1 / 3, N)
    fsm = CD.build_fsm(spec; mode=:exact)
    s = [CD.orbital_site(0, 1) for j in 1:N]
    H = MPO(CD.finite_mpo(fsm, s))
    root = [mod(j - 1, 3) == 0 ? 2 : 1 for j in 1:N]     # 1001001001
    ψ0 = MPS(s, root)
    E, ψ = dmrg(H, ψ0; nsweeps=12, maxdim=[10, 20, 40, 80], cutoff=1e-14, noise=[1e-4, 1e-6, 0.0],
                outputlevel=0)
    @test abs(E) < 1e-8      # DMRG convergence level (observed 2e-10)
    # same N_e with one orbital fewer is frustrated: E > 0 (gap of the model Hamiltonian)
    N2 = N - 1
    spec2 = CD.hamspec_finite(I, 1 / 3, N2)
    s2 = [CD.orbital_site(0, 1) for j in 1:N2]
    H2 = MPO(CD.finite_mpo(CD.build_fsm(spec2; mode=:exact), s2))
    He, _ = CD.ed_hamiltonian(I, N2; states=CD.fock_states(N2, Ne))
    E2, _ = dmrg(H2, MPS(s2, [j in (1, 4, 7, 9) ? 2 : 1 for j in 1:N2]); nsweeps=12,
                 maxdim=[10, 20, 40, 80], cutoff=1e-14, noise=[1e-4, 1e-6, 0.0], outputlevel=0)
    @test E2 ≈ eigmin(Matrix(He)) atol = 1e-8   # observed 1.5e-9
    @test E2 > 1e-3
end

@testset "iDMRG: V1 Laughlin zero energy and filled LL exact energy (infinite cylinder)" begin
    I = CD.CylInteraction(7.0; kind=:pseudo, pseudo=Dict(1 => 1.0))
    spec = CD.hamspec(I, 1 / 3; tol=1e-11)
    fsm = CD.build_fsm(spec; mode=:fit, tol=1e-11, qscale=3)
    st = CD.IDMRG(fsm, 3, 1, 3, [1, 0, 0])
    e = NaN
    for it in 1:14
        e = CD.iterate!(st; maxdim=min(40, 10it), cutoff=1e-13, noise=it < 8 ? 1e-5 : 0.0)
    end
    @test abs(e) < 1e-9
    # Laughlin entanglement counting: lowest charge sector 1,1,2,3 at ΔK = 0,1,2,3
    # (checked in the production analysis; here only the energy)
    # ν = 1, Coulomb: product state, E/N = −√(π/8) exactly (self-image convention)
    Ic = CD.CylInteraction(9.0; μ=0.1)
    specc = CD.hamspec(Ic, 1.0; tol=1e-12)
    fsmc = CD.build_fsm(specc; mode=:exact, qscale=1)   # exact: tests the energy bookkeeping
    stc = CD.IDMRG(fsmc, 1, 1, 1, [1])
    ec = NaN
    for it in 1:14     # the chain must outgrow the exchange range (~13 orbitals at 1e-12)
        ec = CD.iterate!(stc; maxdim=4, cutoff=1e-14)
    end
    SV, i2, es = CD.energy_constants(Ic)
    @test CD.diag_const(Ic, 1.0) == 0.0
    @test ec + es ≈ -sqrt(π / 8) atol = 1e-11
end

end
