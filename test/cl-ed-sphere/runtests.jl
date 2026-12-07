# Tests for cl-ed-sphere. Run: JULIA_NUM_THREADS=2 julia --project=. test/cl-ed-sphere/runtests.jl
using Test, LinearAlgebra, SparseArrays, SpecialFunctions, CSV, DataFrames, QuadGK
include(joinpath(@__DIR__, "..", "..", "src", "cl-ed-sphere", "cl-ed-sphere.jl"))
using .ClEdSphere

const T0 = time()
tick(name) = (println("[", round(time() - T0, digits = 1), " s] ", name); flush(stdout))
const GT = joinpath(@__DIR__, "..", "..", "ground-truth")
# A ground-truth row is used only if it is verified: the string "UNVERIFIED" appears nowhere in it
# (ground-truth/README.md; advisor ruling). Unverified or missing rows are reported, never asserted on.
function gtrow(file, id)
    df = CSV.read(joinpath(GT, file), DataFrame; comment = "#")
    r = df[df.id .== id, :]
    nrow(r) == 1 || return nothing
    any(occursin("UNVERIFIED", string(x)) for x in r[1, :]) && (@info "ground truth $file $id is UNVERIFIED: not used"; return nothing)
    r[1, :]
end
gtval(file, id) = (r = gtrow(file, id); r === nothing ? nothing : parse(Float64, string(r.value)))
"@test x ≈ ground truth (file, id) if that row is verified; otherwise report and skip."
macro gtcheck(x, file, id, atol)
    quote
        local g = gtval($(esc(file)), $(esc(id)))
        if g === nothing
            @info "skipped ground-truth comparison" $(esc(file)) $(esc(id))
        else
            @test isapprox($(esc(x)), g; atol = $(esc(atol)))
        end
    end
end

# independent reference implementation of node th-pseudopotentials (another author), if present
const THP_FILE = joinpath(@__DIR__, "..", "..", "src", "th-pseudopotentials", "th-pseudopotentials.jl")
module THP end
isfile(THP_FILE) && Base.include(THP, THP_FILE)
const TP = isdefined(THP, :Pseudopotentials) ? THP.Pseudopotentials : nothing

coulomb_planar(m) = gamma(m + 0.5) / (2 * gamma(m + 1.0))    # ∫_0^∞ dq L_m(q²) e^{−q²/2}, evaluated in closed form

@testset "cl-ed-sphere" begin

tick("shift: one rule, every fraction used")
@testset "shift: one rule, every fraction used" begin
    # dictionary values (s = 1 and Laughlin)
    @test state_for(1//3).S == 3
    @test state_for(1//5).S == 5
    @test state_for(2//5).S == 4          # NOT 5 (the first attempt's bug)
    @test state_for(3//7).S == 5
    @test state_for(4//9).S == 6
    @test state_for(2//3).S == 0          # reverse flux p = 2: S = 2 − p
    @test state_for(3//5).S == -1         # reverse flux p = 3
    @test state_for(2//7).S == 2          # reverse flux, s = 2: S = 2s − p
    @test state_for(2//9).S == 6          # CF, s = 2: S = p + 2s
    # PH conjugates agree with the reverse-flux states where both apply
    @test ph_conjugate(state_for(1//3)).S == state_for(2//3).S
    @test ph_conjugate(state_for(2//5)).S == state_for(3//5).S
    @test state_for(4//5).S == 0 && state_for(4//5).family == :ph
    # explicit fluxes
    for (nu, N, tq) in [(1//3, 6, 15), (1//3, 12, 33), (2//5, 8, 16), (2//5, 10, 21), (3//7, 9, 16),
                        (2//3, 8, 12), (1//5, 6, 25), (2//7, 8, 26), (2//9, 8, 30)]
        @test flux(state_for(nu), N) == tq
    end
    @test flux(state_for(2//5), 8) != 5 * 8 ÷ 2 - 5
    @test flux(state_for(1//3), 6; n = 1) == 13               # LL1: 2l = 15, 2Q = 13
    @test_throws ArgumentError flux(state_for(2//5), 7)         # 2Q non-integer
    # PH conjugation maps (N, 2Q) of 1/3 to (2Q+1−N, 2Q) of 2/3
    for Nh in 3:8
        tq = flux(state_for(1//3), Nh)
        @test flux(state_for(2//3), tq + 1 - Nh) == tq
    end
    # CF construction checked directly: p filled Λ levels in 2Q* = 2Q − 2s(N−1) need N = p(2Q* + p)
    for (p_, s_) in ((1, 1), (2, 1), (3, 1), (4, 1), (1, 2), (2, 2)), N in p_ .* (3:6)
        tq = flux(cf_state(p_, s_), N)
        @test N == p_ * ((tq - 2s_ * (N - 1)) + p_)
    end
    for (p_, s_) in ((2, 1), (3, 1), (2, 2)), N in p_ .* (3:6)      # reverse flux: 2Q* < 0, N = p(|2Q*| − p)... i.e. |2Q*| = N/p − p
        tq = flux(reverse_state(p_, s_), N)
        @test -(tq - 2s_ * (N - 1)) == N ÷ p_ - p_
    end
end

tick("pseudopotentials")
@testset "pseudopotentials" begin
    # Coulomb sphere pseudopotentials vs ground truth (Fano-convention table, m = 2S − L)
    for (tq, ids) in [(9, ("PP081", "PP082", "PP083", "PP084")), (30, ("PP093", "PP094", "PP095", "PP096"))]
        V = pseudopotentials(tq)
        for (m, id) in enumerate(ids)
            @gtcheck V[tq-(m-1)+1] "pseudopotentials.csv" id 2e-8
        end
    end
    # sum rule Σ(2L+1)V_L = (2l+1)² c0, c0 = 1/√Q (Coulomb), n = 0 and 1
    for tq in (7, 12), n in (0, 1)
        V = pseudopotentials(tq; n)
        @test isapprox(monopole_c0(V), 1 / sqrt(tq / 2); rtol = 1e-12)
    end
    # planar Coulomb: numerical dictionary integral = closed form Γ(m+½)/(2 m!)
    Vm = planar_pseudopotentials(q -> 2π / q, 0, 8)
    @test all(isapprox.(Vm, coulomb_planar.(0:8); rtol = 1e-9))
    # sphere → plane as Q grows (n = 0 and n = 1); error falls roughly like 1/Q
    Vm1 = planar_pseudopotentials(q -> 2π / q, 1, 5)
    for (n, ref) in ((0, coulomb_planar.(0:5)), (1, Vm1))
        errs = Float64[]
        for tq in (20, 40, 80)
            V = pseudopotentials(tq; n)
            tl = tq + 2n
            push!(errs, maximum(abs(V[tl-m+1] - ref[m+1]) for m in 1:2:5))
        end
        @test errs[3] < errs[2] < errs[1]
        @test errs[3] < 0.02          # Fano convention R = √Q ℓ: corrections O(1/Q)
        @test errs[1] / errs[3] > 2.5
    end
    # thickness: chord coefficients c_k vs direct Legendre projection of V(chord)
    fh = FangHoward(1.2)
    tq = 12
    c = legendre_coeffs(fh, tq, 6)
    R = sqrt(tq / 2)

    G = ClEdSphere.gtable(fh)                       # g(u) on a Gauss rule; V(r) = ∫ du g(u)/√(r²+u²)
    Vr(r) = sum(G.wg ./ sqrt.(r^2 .+ G.u .^ 2))
    for k in (0, 1, 4)
        Pk(x) = k == 0 ? 1.0 : k == 1 ? x : (35x^4 - 30x^2 + 3) / 8
        ck = (2k + 1) / 2 * quadgk(x -> Pk(x) * Vr(R * sqrt(2 * (1 - x))), -1, 1; rtol = 1e-7)[1]
        @test isapprox(c[k+1], ck; rtol = 2e-5)
    end
    # thickness: F(0) = 1, F decreasing; zero-width limit recovers Coulomb
    @test isapprox(formfactor(fh, 0.0), 1.0; atol = 1e-8)
    @test formfactor(fh, 1.0) < 1
    Vthin = pseudopotentials(9; profile = FangHoward(500.0))
    @test maximum(abs.(Vthin .- pseudopotentials(9))) < 2e-2
    @test all(pseudopotentials(9; profile = FangHoward(1.0))[end-3:end] .< pseudopotentials(9)[end-3:end])
    # planar thickness pseudopotentials (our F(q) numerically from ρ_z) vs ground truth (closed-form F)
    Vfh = planar_pseudopotentials(q -> 2π * formfactor(FangHoward(1.0), q) / q, 0, 3; rtol = 1e-9)
    @gtcheck Vfh[2] "pseudopotentials.csv" "PP049" 1e-7
    @gtcheck Vfh[4] "pseudopotentials.csv" "PP051" 1e-7
    # sphere (chord) thickness → planar thickness at large Q
    sw = SquareWell(2.0)
    Vp = planar_pseudopotentials(q -> 2π * formfactor(sw, q) / q, 0, 1; rtol = 1e-7)
    V80 = pseudopotentials(80; profile = sw)
    @test isapprox(V80[80-1+1], Vp[2]; rtol = 0.03)          # L = 2l − 1 ↔ m = 1
    @gtcheck Vp[2] "pseudopotentials.csv" "PP064" 1e-6         # square well d = 2 ℓ_B, m = 1
end

tick("cross-check: th-pseudopotentials reference implementation")
@testset "cross-check: th-pseudopotentials reference implementation" begin
    if TP === nothing
        @info "src/th-pseudopotentials not present: cross-check skipped"
    else
        # Fano–Ortolani–Colombo closed form (their implementation) vs our 6j/3j sum
        for K in (9, 21, 30), L in 0:K
            @test isapprox(pseudopotentials(K)[L+1], TP.sphere_lll(K, L); rtol = 1e-11)
        end
        # chord coefficient for two layers at separation d vs our b^k/a^{k+1}
        R = sqrt(21 / 2)
        for d in (0.3, 1.7), k in (0, 3, 20)
            a = (d + sqrt(d^2 + 4R^2)) / 2
            @test isapprox((a - d)^k / a^(k + 1), TP.chord_coefficient(k, R, d); rtol = 1e-12)
        end
        # their sphere_channels with our thickness c_k (independent 6j code), LL0 and LL1
        fh = FangHoward(1.3)
        for n in (0, 1)
            c = legendre_coeffs(fh, 15, 15 + 2n)
            @test maximum(abs.(pseudopotentials(15; n, profile = fh) .- TP.sphere_channels(15, n; u = k -> c[k+1]))) < 1e-11
        end
        # form factors: our F(q) from ρ_z (numerical) vs their closed forms
        sw = SquareWell(2.5)
        for q in (0.1, 0.7, 2.0, 5.0)
            @test isapprox(formfactor(fh, q), TP.fang_howard(q / 1.3); rtol = 1e-7)
            @test isapprox(formfactor(sw, q), TP.square_well(q * 2.5); rtol = 1e-7)
        end
        # planar LL1 Coulomb closed form vs our quadrature
        Vm1 = planar_pseudopotentials(q -> 2π / q, 1, 5)
        @test all(isapprox(Vm1[m+1], TP.plane_coulomb(m, 1); rtol = 1e-8) for m in 0:5)
    end
end

tick("N = 2: spectrum is V_L exactly")
@testset "N = 2: spectrum is V_L exactly" begin
    for (tq, n, prof) in ((9, 0, ZeroThickness()), (8, 1, ZeroThickness()), (7, 0, SquareWell(1.5)))
        V = pseudopotentials(tq; n, profile = prof)
        tl = tq + 2n
        p = SphereProblem(2, tq, V; n)
        sp = sector_spectrum(p; nev = 50)
        allowed = [L for L in 0:tl if isodd(tl - L)]
        @test length(sp.energies) == length(allowed)
        for (E, L) in zip(sp.energies, sp.L)
            @test isapprox(E - p.ebg, V[Int(L)+1]; atol = 1e-11)
        end
    end
    # spinful N = 2, S_z = 0: every L appears; odd 2l−L ⇒ S = 1, even ⇒ S = 0
    V = pseudopotentials(5)
    p = SphereProblem(2, 5, V; spinful = true)
    sp = sector_spectrum(p; nev = 6, Nup = 1)
    @test length(sp.energies) == 6
    for (E, L, S) in zip(sp.energies, sp.L, sp.S)
        @test isapprox(E - p.ebg, V[Int(L)+1]; atol = 1e-11)
        @test S == (isodd(5 - Int(L)) ? 1 : 0)
    end
end

tick("Hermiticity, L² commutation, matrix-free = sparse")
@testset "Hermiticity, L² commutation, matrix-free = sparse" begin
    V = pseudopotentials(12)
    p = SphereProblem(5, 12, V)
    H0 = hamiltonian(p, 0)
    H2 = hamiltonian(p, 2)
    S0 = sparse_matrix(H0)
    @test maximum(abs.(S0 - S0')) < 1e-13
    x = randn(length(H0.sec))
    @test maximum(abs.(H0 * x - S0 * x)) < 1e-12
    # [H, L₊] = 0:  L₊ H x = H L₊ x
    @test maximum(abs.(apply_Lplus(H0.sec, H2.sec, H0 * x) - H2 * apply_Lplus(H0.sec, H2.sec, x))) < 1e-11
    # basis lookup is a bijection
    @test all(index(H0.sec, s) == i for (i, s) in enumerate(H0.sec.states))
    # sector dimension by brute-force count of 5-subsets of 13 orbitals with Σ m = 0
    @test length(H0.sec) == count(x -> count_ones(x) == 5 && sum(i - 6 for i in 0:12 if (x >> i) & 1 == 1) == 0, 0:(2^13-1))
    # three-body term Hermitian too
    p3 = SphereProblem(5, 7, zeros(8); V3 = Dict(3 * 7 - 6 => 1.0, 9 => 0.3))     # keys 2L
    S3 = sparse_matrix(hamiltonian(p3, 1))
    @test maximum(abs.(S3 - S3')) < 1e-13
end

tick("exact zero modes: Laughlin and Moore–Read")
@testset "exact zero modes: Laughlin and Moore–Read" begin
    # V_1 only at 2Q = 3(N−1): unique zero-energy L = 0 state, positive gap
    for N in 4:7
        tq = flux(state_for(1//3), N)
        V = zeros(tq + 1); V[tq-1+1] = 1.0
        p = SphereProblem(N, tq, V)
        sp = sector_spectrum(p; nev = 3)
        @test abs(sp.energies[1] - p.ebg) < 1e-10
        @test sp.L[1] == 0
        @test sp.energies[2] - p.ebg > 1e-3
    end
    # V_1, V_3 at 2Q = 5(N−1): Laughlin 1/5 zero mode
    for N in 4:5
        tq = flux(state_for(1//5), N)
        V = zeros(tq + 1); V[tq-1+1] = 1.0; V[tq-3+1] = 0.5
        p = SphereProblem(N, tq, V)
        sp = sector_spectrum(p; nev = 2)
        @test abs(sp.energies[1] - p.ebg) < 1e-10 && sp.L[1] == 0 && sp.energies[2] - p.ebg > 1e-3
    end
    # zero modes at 2S = 3(N−1)+2: two Laughlin quasiholes, each a boson with l = N/2, so the
    # symmetric pair states have L = N, N−2, …, 0: for N = 4 that is 3 multiplets, 3 states in L_z = 0
    V = zeros(12); V[11-1+1] = 1.0
    p = SphereProblem(4, 11, V)
    S = sparse_matrix(hamiltonian(p, 0))
    ev = eigvals(Symmetric(Matrix(S))) .- p.ebg
    @test count(abs.(ev) .< 1e-10) == 3
    # three-body hook: projector on L = 3l − 3 (the closest-packed fermion triple) ⇒ Moore–Read zero mode at 2Q = 2N − 3
    for N in (6, 8)
        tq = 2N - 3
        p = SphereProblem(N, tq, zeros(tq + 1); V3 = Dict(3tq - 6 => 1.0))           # key 2L = 6l − 6
        sp = sector_spectrum(p; nev = 2)
        @test abs(sp.energies[1] - p.ebg) < 1e-10 && sp.L[1] == 0 && sp.energies[2] - p.ebg > 1e-4
    end
end

tick("Coulomb ground states are L = 0 at the shift-table flux")
@testset "Coulomb ground states are L = 0 at the shift-table flux" begin
    for (nu, N) in [(1//3, 6), (2//5, 8), (3//7, 9), (2//3, 8), (1//5, 5), (2//7, 6), (3//5, 9)]
        g = ground_state(state_for(nu), N; nev = 2)
        @test g.L0 == 0
        @test g.neutral_gap > 0.005
    end
    # LL1 at 1/3 (2l = 15, N = 6) and with finite thickness
    @test ground_state(state_for(1//3), 6; n = 1, nev = 1).L0 == 0
    @test ground_state(state_for(1//3), 6; profile = FangHoward(1.0), nev = 1).L0 == 0
end

tick("L resolution: ⟨L²⟩ agrees with L_z counting trick")
@testset "L resolution: ⟨L²⟩ agrees with L_z counting trick" begin
    V = pseudopotentials(15)
    p = SphereProblem(6, 15, V)
    sp = sector_spectrum(p; nev = 8)
    @test maximum(sp.Ldev) < 1e-6
    cs = counting_spectrum(p; nev = 12, Emax = sp.energies[6] + 1e-9, twoLzmax = 2 * Int(maximum(sp.L[1:6])) + 2)
    for (E, L) in zip(sp.energies[1:6], sp.L[1:6])
        k = findfirst(t -> abs(t[1] - E) < 1e-8, cs)
        @test k !== nothing && cs[k][2] == L
    end
end

tick("particle–hole symmetry (LLL and LL1)")
@testset "particle–hole symmetry (LLL and LL1)" begin
    for (tq, n, N) in ((9, 0, 4), (11, 0, 5), (7, 1, 4))
        V = pseudopotentials(tq; n)
        no = tq + 2n + 1
        a = sector_spectrum(SphereProblem(N, tq, V; n); nev = 6)
        b = sector_spectrum(SphereProblem(no - N, tq, V; n); nev = 6)
        @test maximum(abs.((a.energies .- a.energies[1]) .- (b.energies .- b.energies[1]))) < 1e-9
        @test a.L == b.L
    end
end

tick("spinful sectors")
@testset "spinful sectors" begin
    V = pseudopotentials(9)
    # fully polarised sector reproduces the spinless spectrum
    a = sector_spectrum(SphereProblem(4, 9, V); nev = 3)
    b = sector_spectrum(SphereProblem(4, 9, V; spinful = true); nev = 3, Nup = 4)
    @test maximum(abs.(a.energies - b.energies)) < 1e-10
    # S_z = 0 contains the polarised multiplet (S = 2) at the same energy; ⟨S²⟩ integer
    c = sector_spectrum(SphereProblem(4, 9, V; spinful = true); nev = 6, Nup = 2)
    k = findfirst(E -> abs(E - a.energies[1]) < 1e-9, c.energies)
    @test k !== nothing && c.S[k] == 2
    # ν = 1 (2Q = N − 1): polarised filled level is the ground state, S = N/2
    V3 = pseudopotentials(3)
    d = sector_spectrum(SphereProblem(4, 3, V3; spinful = true); nev = 2, Nup = 2)
    @test d.S[1] == 2 && d.L[1] == 0
    # Zeeman: shifts by ½ g E_Z (N↑ − N↓), g = −1
    e = sector_spectrum(SphereProblem(4, 9, V; spinful = true, EZ = 0.1); nev = 1, Nup = 4)
    @test isapprox(e.energies[1], b.energies[1] - 0.1 / 2 * 4; atol = 1e-10)
end

tick("ν = 1 exact: filled-LL energy and single hole (Morf et al. 2002 eq. (9), Fig. 1)")
@testset "ν = 1 exact: filled-LL energy and single hole (Morf et al. 2002 eq. (9), Fig. 1)" begin
    # filled LLL energy per particle (rescaled) → −½√(π/2) (exact.csv EX007)
    ex = -sqrt(π / 2) / 2      # derived: E_x/N = −(n/2)∫d²r (1/r) e^{−r²/2}, n = 1/2π (node file); exact.csv EX007 checked below
    @gtcheck ex "exact.csv" "EX007" 1e-9
    Ns = 20:4:40
    eps = [energy_per_particle(sector_spectrum(SphereProblem(N, N - 1, pseudopotentials(N - 1)); nev = 1).energies[1], N, N - 1, 1.0) for N in Ns]
    a = polyfit(1 ./ Ns, eps, 2)
    @test isapprox(a[1], ex; atol = 2e-4)
    # single hole: ẽ₁⁺(N) = e₁⁺(N) − A₁, linear in 1/N, → ¼√(π/2) (Morf Fig. 1 caption)
    st = FQHState(1 // 1, 1 // 1, :cf, 1, 0)
    eh = Float64[]
    for N in Ns
        E0 = sector_spectrum(SphereProblem(N, N - 1, pseudopotentials(N - 1)); nev = 1).energies[1]
        E1 = sector_spectrum(SphereProblem(N, N, pseudopotentials(N)); nev = 1).energies[1]
        e = E1 * density_rescale(N, N, 1.0) - E0 * density_rescale(N, N - 1, 1.0)
        push!(eh, e + sqrt(1 / (2N)))
    end
    a = polyfit(1 ./ Ns, eh, 2)
    @test isapprox(a[1], sqrt(π / 2) / 4; atol = 1e-3)
end

tick("published Coulomb ED (Fano–Ortolani–Colombo 1986, ground-truth/ed-energies.csv)")
@testset "published Coulomb ED (Fano–Ortolani–Colombo 1986, ground-truth/ed-energies.csv)" begin
    st = state_for(1//3)
    for (N, idE, idX) in [(4, "ED004", "ED044"), (5, "ED007", "ED046"), (6, "ED010", "ED048"), (7, "ED013", "ED050"), (8, "ED016", "ED052")]
        g = ground_state(st, N; nev = 2)
        @gtcheck g.E0 / N "ed-energies.csv" idE 2e-6          # Table I
        @gtcheck g.neutral_gap "ed-energies.csv" idX 2e-5     # Table IV
    end
    for (N, idE) in [(4, "ED059"), (5, "ED061"), (6, "ED063")]
        g = ground_state(state_for(1//5), N; nev = 1)
        @gtcheck g.E0 / N "ed-energies.csv" idE 2e-6
    end
    # quasihole/quasiparticle "proper energies", Tables II, III (Fano convention)
    for (N, idh, idp) in [(4, "ED026", "ED034"), (5, "ED027", "ED035"), (6, "ED028", "ED036"), (7, "ED029", "ED037")]
        qh, qp = fano_quasi_energies(N, 3)
        @gtcheck qh "ed-energies.csv" idh 2e-6
        @gtcheck qp "ed-energies.csv" idp 2e-6
    end
end

tick("charge gaps, Morf et al. (2002) recipe")
@testset "charge gaps, Morf et al. (2002) recipe" begin
    # Morf p.4: linear extrapolation in 1/N of N = 4,5,6 gives ε̃⁻ ≈ 0.0757 (qp), ε̃⁺ ≈ 0.0267 (qh), Δ ≈ 0.1024
    st = state_for(1//3)
    cg = [charge_gap(st, N) for N in 4:6]
    x = 1 ./ (4:6)
    qp = polyfit(x, [c.qp for c in cg], 1)[1]
    qh = polyfit(x, [c.qh for c in cg], 1)[1]
    @test isapprox(qp, 0.0757; atol = 6e-4)
    @test isapprox(qh, 0.0267; atol = 3e-4)
    @gtcheck qp + qh "gaps-thermodynamic.csv" "GT004" 8e-4
    @test cg[3].L_qh == 3.0 && cg[3].L_qp == 3.0          # single qh / qp: L = N/2
end

end
tick("done")
