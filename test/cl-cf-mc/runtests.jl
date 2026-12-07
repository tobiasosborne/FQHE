# Tests for node cl-cf-mc.  Run: JULIA_NUM_THREADS=2 julia --project=. test/cl-cf-mc/runtests.jl
using Test, LinearAlgebra, Random, Statistics
BLAS.set_num_threads(1)
include(joinpath(@__DIR__, "..", "..", "src", "cl-cf-mc", "cl-cf-mc.jl"))
using .ClCfMc
const CM = ClCfMc
const ROOT = joinpath(@__DIR__, "..", "..")

rng = Xoshiro(20261207)
function randspinors(N)
    z = 2 .* rand(rng, N) .- 1; φ = 2π .* rand(rng, N)
    s = spinor.(acos.(z), φ); (first.(s), last.(s))
end
jastrow_m(u, v, m) = prod((u[i] * v[j] - u[j] * v[i])^m for i in 1:length(u) for j in i+1:length(u))

"Ground-truth row value by id (CSV with quoted fields), or nothing."
function gt_value(file, id)
    path = joinpath(ROOT, "ground-truth", file)
    isfile(path) || return nothing
    for line in eachline(path)
        startswith(line, id * ",") || continue
        # a row is a valid test target only if the marker UNVERIFIED appears nowhere in it (ground-truth/README.md)
        occursin("UNVERIFIED", line) && error("ground-truth row $id is UNVERIFIED and must not decide a test")
        # fields: id,quantity(quoted),value,...
        m = match(r"^[^,]+,(\"[^\"]*\"|[^,]*),([^,]+),", line)
        m === nothing && return nothing
        return parse(Float64, replace(m.captures[2], r"\(\d+\)$" => ""))
    end
    nothing
end

@testset "cl-cf-mc" begin

@testset "flux and shift (dictionary)" begin
    for p in 1:2, sgn in (1, -1), n in 1:5
        (sgn == -1 && n == 1 && p == 1) && continue  # ν = 1, trivially fine but shift formula gives 1
        N = n * (n + 6)
        sp = cf_ground(N, n, p, sgn)
        ν = jain_nu(n, p, sgn)
        @test sp.twoQ == N / ν - jain_shift(n, p, sgn)
    end
    # explicit dictionary values: 1/3: S=3; 2/5: S=4; 2/3: S=0; 3/5: S=-1
    @test cf_ground(6, 1, 1, 1).twoQ == 15
    @test cf_ground(8, 2, 1, 1).twoQ == 16
    @test cf_ground(8, 2, 1, -1).twoQ == 12
    @test cf_ground(9, 3, 1, -1).twoQ == 16
end

@testset "exact identities of the projected wavefunctions" begin
    # n = 1, forward: CF state = Laughlin Π(u_i v_j - u_j v_i)^{2p+1}
    for (N, p) in ((5, 1), (6, 2))
        W = CFWork(cf_ground(N, 1, p, 1))
        r = [(uv = randspinors(N); psi_value(W, uv...) / jastrow_m(uv..., 2p + 1)) for _ in 1:4]
        @test maximum(abs.(r ./ r[1] .- 1)) < 1e-12
    end
    # n = 1, reverse, p = 1: ν = 1, the filled LL Π(u_i v_j - u_j v_i)
    W = CFWork(cf_ground(5, 1, 1, -1))
    r = [(uv = randspinors(5); psi_value(W, uv...) / jastrow_m(uv..., 1)) for _ in 1:4]
    @test maximum(abs.(r ./ r[1] .- 1)) < 1e-12
end

# L = 0: Ψ is invariant under the SL(2,C) maps v → v + αu and u → u + βv (the polynomial extension of
# rotations; invariance under both ⇔ L+Ψ = L-Ψ = 0). Holds exactly for every projected ground state.
function lzero_defect(W, N)
    u, v = randspinors(N)
    ψ0 = psi_value(W, u, v); a = 0.3 + 0.2im
    max(abs(psi_value(W, u, v .+ a .* u) / ψ0 - 1), abs(psi_value(W, u .+ a .* v, v) / ψ0 - 1))
end

@testset "ground states are exact L = 0 (JK and Möller–Simon projection)" begin
    for (N, n, p, sgn) in ((8, 2, 1, 1), (12, 3, 1, 1), (8, 2, 2, 1), (16, 4, 1, 1),
                           (8, 2, 1, -1), (9, 3, 1, -1), (16, 4, 1, -1), (10, 2, 2, -1))
        @test lzero_defect(CFWork(cf_ground(N, n, p, sgn)), N) < 1e-10
    end
    # negative control: flip the sign of one projection term → no longer L = 0
    # (any recombination of the projection terms within an occupied ΛL stays in the span of the occupied
    # rows, so the control replaces an occupied ΛL-1 row by the ΛL-2 row with the same m: a CF exciton
    # with L_z = 0 but L ≠ 0.)
    sp = cf_ground_with_exciton_rows(8, 2, 1, 1); W = CFWork(sp)
    i = findfirst(==((1, 0)), sp.rows); j = length(sp.rows) + findfirst(==((2, 0)), sp.extra)
    W.recipes[i] = W.recipes[j]
    @test lzero_defect(W, 8) > 1e-3
end

# Exciton states Σ_m CG (-1)^{l_h+m} |hole m, CF m>: Ψ_L(u, v+αu) is a polynomial in α of degree L.
function states_values(W, states, u, v)
    CM.fill_matrices!(W, u, v); J = CM.jastrow_complex(u, v, W.spec.p)
    map(states) do st
        s = zero(ComplexF64)
        for (c, e, h) in st.terms
            A = copy(W.A); A[h, :] .= W.B[e, :]; s += c * det(A)
        end
        s * J
    end
end
function degree_excess(F, i, K, r, deg)
    c = [abs(sum(F[k+1][i] * cis(-2π * k * d / K) for k in 0:K-1) / K / r^d) for d in 0:K-1]
    maximum(c[deg+2:end]) / maximum(c)
end
function excess_degree(spec, states; K=32, r=0.7)
    W = CFWork(spec); u, v = randspinors(spec.N)
    F1 = [states_values(W, states, u, v .+ (r * cis(2π * k / K)) .* u) for k in 0:K-1]
    F2 = [states_values(W, states, u .+ (r * cis(2π * k / K)) .* v, v) for k in 0:K-1]
    map(enumerate(states)) do (i, st)
        if startswith(st.label, "stretched")
            # |L, M=L>: annihilated by the raising operator → degree 0 under one of the two maps
            min(degree_excess(F1, i, K, r, 0), degree_excess(F2, i, K, r, 0))
        else
            # M = 0: degree L under both maps
            max(degree_excess(F1, i, K, r, st.L), degree_excess(F2, i, K, r, st.L))
        end
    end
end

@testset "CF excitons have definite L" begin
    for (N, n, sgn) in ((6, 2, 1), (6, 2, -1), (6, 1, 1))
        sp = cf_ground_with_exciton_rows(N, n, 1, sgn)
        @test maximum(excess_degree(sp, exciton_states(sp))) < 1e-7
    end
    # the L = 1 exciton is annihilated by the LLL projection (identically zero)
    for (N, n, sgn) in ((6, 2, 1), (6, 2, -1), (8, 2, 1), (9, 3, 1))
        sp = cf_ground_with_exciton_rows(N, n, 1, sgn)
        st = exciton_states(sp; Ls=1:2); u, v = randspinors(N)
        vals = states_values(CFWork(sp), st, u, v)
        @test abs(vals[1]) < 1e-11 * abs(vals[end])
    end
    # without the hole phase the combinations are not L eigenstates (control)
    sp = cf_ground_with_exciton_rows(6, 2, 1, 1)
    @test maximum(excess_degree(sp, exciton_states(sp; holephase=false))) > 1e-2
end

@testset "small ED (independent) and exact CF expectation values" begin
    # ED ground-state energy per particle at ν=1/3 vs Fano et al. 1986 Table I (ground-truth ED001/4/7)
    for (N, id) in ((3, "ED001"), (4, "ED004"), (5, "ED007"))
        ref = gt_value("ed-energies.csv", id)
        r = ed_lowest(N, 3(N - 1))
        ref === nothing ? (@test_broken false) : (@test abs(r.energies[1] / N - ref) < 2e-6)
    end
    # exact <Laughlin|H|Laughlin>/N and overlap at N=5 (ground-truth ED008, ED009)
    sp = cf_ground(5, 1, 1, 1); b = fock_basis(5, sp.twoQ); r = ed_lowest(5, sp.twoQ)
    c, res = cf_fock_coefficients(sp, b)
    @test res < 1e-8
    E = real(dot(c, r.H * c)) - 25 / (2r.R)
    @test abs(E / 5 - something(gt_value("ed-energies.csv", "ED008"), NaN)) < 2e-6
    @test abs(abs(dot(c, r.vectors[1])) - something(gt_value("ed-energies.csv", "ED009"), NaN)) < 2e-5
    # 2/5 at N=6 (2Q=11): overlap with Coulomb ground state, exact CF energy.
    # JK review (refs/jain-1997-lll-cond-mat-9704031) Table I, via ground-truth CF001/CF002.
    sp = cf_ground(6, 2, 1, 1); b = fock_basis(6, sp.twoQ); r = ed_lowest(6, sp.twoQ)
    c, res = cf_fock_coefficients(sp, b)
    @test res < 1e-8
    Ecf = (real(dot(c, r.H * c)) - 36 / (2r.R)) / 6
    # ground-truth CF002 (exact, 5 decimals) and CF001 (CF MC −0.50034(4))
    @test abs(r.energies[1] / 6 - something(gt_value("cf-mc.csv", "CF002"), NaN)) < 6e-6
    @test abs(Ecf - something(gt_value("cf-mc.csv", "CF001"), NaN)) < 3 * 4e-5
    @test abs(dot(c, r.vectors[1])) > 0.999
    # 2/3 (reverse flux) at N=6 (2Q=9): overlap with the Coulomb ground state
    sp = cf_ground(6, 2, 1, -1); b = fock_basis(6, sp.twoQ); r = ed_lowest(6, sp.twoQ)
    c, res = cf_fock_coefficients(sp, b)
    @test res < 1e-8
    @test abs(dot(c, r.vectors[1])) > 0.99
    global E25_exact = Ecf
end

@testset "sampler: detailed balance and exact two-particle moments" begin
    # N = 2, n = 1, p = 1: Laughlin m = 3 at 2Q = 3. x = |u1 v2 - u2 v1|² has density (m+1) x^m on [0,1].
    sp = cf_ground(2, 1, 1, 1); m = 3
    res = run_chains(sp, ExcState[], [coulomb_interaction()]; nchains=2, nsweeps=40000, neq=500, binsize=40)
    R = sqrt(sp.twoQ / 2)
    Eexact = (1 / (2R)) * ((m + 1) / (m + 0.5)) - 4 / (2R)
    e = CM.estimate(res, CM.energy_fn(1, 1))
    @test abs(e.value - Eexact) < 4 * e.error
    @test e.error < 0.01
    # histogram of x from a separate chain vs the exact cdf (Kolmogorov–Smirnov, thinned samples)
    wk = CM.Walker(sp, ExcState[], rng; step=0.5)
    xs = Float64[]
    for s in 1:30000
        CM.sweep!(wk, rng)
        s % 5 == 0 && push!(xs, abs2(wk.u[1] * wk.v[2] - wk.u[2] * wk.v[1]))
    end
    sort!(xs); n = length(xs)
    D = maximum(abs.((1:n) ./ n .- xs .^ (m + 1)))
    @test D < 1.8 / sqrt(n)      # KS 99.9% level ≈ 1.95/sqrt(n); thinned samples nearly independent
    @test abs(mean(xs) - (m + 1) / (m + 2)) < 0.01
end

@testset "MC energies vs exact expectation values" begin
    # Laughlin N=5 fast path vs exact <H> (ground-truth ED008)
    res = CM.run_laughlin_chains(5, 3, [coulomb_interaction()]; nchains=2, nsweeps=60000, neq=500, binsize=60)
    e = CM.estimate(res, CM.energy_fn(1, 1))
    ref = something(gt_value("ed-energies.csv", "ED008"), NaN)
    @test abs(e.value / 5 - ref) < 4 * e.error / 5
    # consistency of error bars: spread of the two chain means vs jackknife error
    # general CF sampler, 2/5 N=6, vs the exact CF expectation from the Fock decomposition
    sp = cf_ground(6, 2, 1, 1)
    res = run_chains(sp, ExcState[], [coulomb_interaction()]; nchains=2, nsweeps=20000, neq=500, binsize=20)
    e = CM.estimate(res, CM.energy_fn(1, 1))
    @test abs(e.value / 6 - E25_exact) < 4 * e.error / 6
    @test e.error / 6 < 1e-3
end

@testset "guide-function sampling of excitons" begin
    # stretched single determinant and the L_max CG combination are the same state up to rotation:
    # equal energies. Uncorrected antipodal gap at 2/5 N=6 vs JK Table I (ground-truth CF005).
    sp = cf_ground_with_exciton_rows(6, 2, 1, 1); st = exciton_states(sp)
    res = run_chains(sp, st, [coulomb_interaction()]; nchains=2, nsweeps=12000, neq=1500, binsize=20)
    Lmax = st[end].L
    gc = CM.estimate(res, CM.gapfn(1, Lmax + 1))          # CG combination L = Lmax
    gs = CM.estimate(res, CM.gapfn(1, length(st) + 1))     # stretched
    @test abs(gc.value - gs.value) < 4 * hypot(gc.error, gs.error)
    @test abs(gs.value - something(gt_value("cf-mc.csv", "CF005"), NaN)) < 4 * hypot(gs.error, 0.00061)  # CF005 = 0.07615(61)
end

@testset "thickness interaction" begin
    I = CM.square_well_interaction(2.0; rmax=30.0, nr=300)
    @test I.V(20.0) * 20.0 ≈ 1 atol = 2e-3       # Coulomb tail
    @test I.V(0.5) < 1 / 0.5                       # softened at short distance
    I0 = CM.square_well_interaction(1e-3; rmax=30.0, nr=300)
    @test I0.V(1.0) ≈ 1.0 rtol = 1e-3              # zero-width limit
    @test I0.bgmean(5.0) ≈ 1 / 5.0 rtol = 2e-3     # background term → 1/R
    # Dictionary link: V(q) = 2π F(q)/q  ⇔  V(r) = ∫_0^∞ F(q) J0(qr) dq. Check the real-space
    # Fang–Howard potential against this Hankel integral with F(q) = (1 + 9t/8 + 3t²/8)/(1+t)³, t = q/b
    # (closed form of the dictionary's F(q) for the FH density; cf. th-model step 6).
    b = 1.0; Ifh = CM.fang_howard_interaction(b; rmax=30.0, nr=400)
    Ffh(q) = (t = q / b; (1 + 9t / 8 + 3t^2 / 8) / (1 + t)^3)
    for r in (0.7, 2.0)
        Vq = sum(first(CM.quadgk(q -> Ffh(q) * CM.besselj0(q * r), a, a + 1.0; rtol=1e-10)) for a in 0.0:1.0:399.0)
        @test Ifh.V(r) ≈ Vq rtol = 2e-3
    end
end

end
