# Tests for node th-spanning (connectivity with declared adjacency on the periodic grid).
# Exact results first (hand-constructible sets, exhaustive matching-pair duality), then the known
# site-percolation threshold (value from the task brief, 0.5927 for 4-adjacency), then a
# cross-check against dis-screening's independent 4-connected implementation, then the T=0
# pinned-set wrapper on a small dis-screening solve.
using Test, Random, Statistics, Printf
include(joinpath(@__DIR__, "..", "..", "src", "th-spanning", "th-spanning.jl"))
# dis-screening at its committed draft d9849c0 (snapshot made by src/th-spanning/pin_dis_screening.sh)
const DS_SRC = get(ENV, "DIS_SCREENING_SRC", joinpath(@__DIR__, "..", "..", "scratch", "th-spanning", "dis-screening@d9849c0"))
isfile(joinpath(DS_SRC, "dis-screening.jl")) ||
    run(`$(joinpath(@__DIR__, "..", "..", "src", "th-spanning", "pin_dis_screening.sh"))`)
include(joinpath(DS_SRC, "dis-screening.jl"))
using .ThSpanning
const DS = DisScreening

ws(m, a) = wrap_stats(m; adj=a)

@testset "th-spanning" begin

@testset "exact sets on the torus" begin
    N = 12
    full = trues(N, N); empty = falses(N, N)
    for a in (4, 8)
        s = ws(full, a); @test s.wraps_x && s.wraps_y && s.nclusters == 1 && s.area == 1
        s = ws(empty, a); @test !s.wraps_any && s.nclusters == 0
    end
    # single straight strip (constant y, all x): wraps in x only
    strip = falses(N, N); strip[:, 5] .= true
    for a in (4, 8)
        s = ws(strip, a); @test s.wraps_x && !s.wraps_y && s.nclusters == 1
        s = ws(permutedims(strip), a); @test !s.wraps_x && s.wraps_y
    end
    # checkerboard (even N): 4-adjacency isolated sites; 8-adjacency one cluster wrapping both ways
    cb = [iseven(i + j) for i in 1:N, j in 1:N]
    s4 = ws(cb, 4); s8 = ws(cb, 8)
    @test s4.nclusters == N^2 ÷ 2 && !s4.wraps_any
    @test s8.nclusters == 1 && s8.wraps_x && s8.wraps_y
    # diagonal line i = j: 8-adjacency winds (1,1); 4-adjacency N isolated sites
    dg = [i == j for i in 1:N, j in 1:N]
    @test ws(dg, 8).wraps_both && ws(dg, 8).nclusters == 1
    @test !ws(dg, 4).wraps_any && ws(dg, 4).nclusters == N
    # 4-connected staircase with winding (1,1): wraps both under 4 and 8
    st = falses(N, N); for k in 1:N; st[k, k] = true; st[mod1(k + 1, N), k] = true; end
    @test ws(st, 4).wraps_both && ws(st, 8).wraps_both
    # winding (1,2) path on 12×12: 4-connected line x = ⌊j/2⌋ steps -> wraps both
    p12 = falses(N, N)
    for j in 1:2N; i = mod1(cld(j, 2), N); p12[i, mod1(j, N)] = true; p12[mod1(i + 1, N), mod1(j, N)] = true; end
    @test ws(p12, 4).wraps_both
    # blob straddling all four boundaries (a 4×4 square centred on the corner): one cluster, no wrap
    blob = falses(N, N); for i in (N-1, N, 1, 2), j in (N-1, N, 1, 2); blob[i, j] = true; end
    for a in (4, 8); s = ws(blob, a); @test s.nclusters == 1 && !s.wraps_any; end
    # annulus around the centre: contractible loop, no wrap
    ann = falses(N, N); ann[4:9, 4] .= true; ann[4:9, 9] .= true; ann[4, 4:9] .= true; ann[9, 4:9] .= true
    for a in (4, 8); s = ws(ann, a); @test s.nclusters == 1 && !s.wraps_any; end
    # annulus that crosses the boundary (shifted by N/2): still no wrap
    ann2 = circshift(ann, (6, 6))
    for a in (4, 8); @test !ws(ann2, a).wraps_any; end
    # two strips in x touching diagonally only at one point: still both wrap in x, separate 4-clusters
    two = falses(N, N); two[:, 3] .= true; two[:, 6] .= true
    @test ws(two, 4).nclusters == 2 && ws(two, 4).wraps_x && !ws(two, 4).wraps_y
    @test_throws ErrorException clusters(trues(2, 5))
end

@testset "symmetries: translation and transposition invariance" begin
    rng = MersenneTwister(7)
    for trial in 1:200, a in (4, 8)
        m = rand(rng, 16, 16) .< (a == 4 ? 0.59 : 0.41)
        s = ws(m, a)
        sh = ws(circshift(m, (rand(rng, 0:15), rand(rng, 0:15))), a)
        tr = ws(permutedims(m), a)
        @test (s.wraps_x, s.wraps_y, s.nclusters) == (sh.wraps_x, sh.wraps_y, sh.nclusters)
        @test (s.wraps_x, s.wraps_y, s.nclusters) == (tr.wraps_y, tr.wraps_x, tr.nclusters)
    end
end

@testset "exhaustive matching-pair duality on open rectangles" begin
    # For every mask A on an open n×m rectangle: A 4-crosses in x  XOR  complement 8-crosses in y.
    bad = 0; tot = 0
    for (n, m) in ((4, 4), (3, 5), (5, 3))
        for code in 0:(2^(n*m) - 1)
            A = reshape([(code >> k) & 1 == 1 for k in 0:n*m-1], n, m)
            c4 = crosses_open(A; adj=4, dir=:x); c8 = crosses_open(.!A; adj=8, dir=:y)
            bad += (c4 == c8); tot += 1
        end
    end
    @test bad == 0
    @info "duality checked on $tot masks, violations $bad"
end

@testset "monotonicity in the occupied set" begin
    # wrapping is monotone under adding sites (used by the threshold bisection below)
    rng = MersenneTwister(3)
    for trial in 1:100, a in (4, 8)
        u = rand(rng, 20, 20); p = rand(rng)
        s1 = ws(u .< p, a); s2 = ws(u .< p + 0.05, a)
        @test (!s1.wraps_x || s2.wraps_x) && (!s1.wraps_y || s2.wraps_y)
    end
end

@testset "site percolation threshold (square lattice, 4-adj 0.5927; 8-adj = 1 − that)" begin
    # Per sample: uniforms u; first p at which {u < p} wraps (in x), by bisection (monotone).
    function first_wrap(u, a, which)
        lo, hi = 0.0, 1.0
        for _ in 1:16
            mid = (lo + hi) / 2; s = ws(u .< mid, a)
            (which == :x ? s.wraps_x : s.wraps_any) ? (hi = mid) : (lo = mid)
        end
        (lo + hi) / 2
    end
    rng = MersenneTwister(2026)
    for L in (32, 128)
        M = L == 32 ? 400 : 120
        for a in (4, 8)
            px = Float64[]; pa = Float64[]
            for k in 1:M
                u = rand(rng, L, L); push!(px, first_wrap(u, a, :x)); push!(pa, first_wrap(u, a, :any))
            end
            ref = a == 4 ? 0.5927 : 1 - 0.5927
            se = 1.2533 * std(px) / sqrt(M)
            @info @sprintf("L=%d adj=%d: median first x-wrap %.4f ± %.4f, median first any-wrap %.4f (ref %.4f)", L, a, median(px), se, median(pa), ref)
            L == 128 && @test abs(median(px) - ref) < 0.01
        end
    end
end

@testset "cross-check with dis-screening's 4-connected clusters" begin
    rng = MersenneTwister(11)
    for trial in 1:300
        N1, N2 = rand(rng, 3:20), rand(rng, 3:20)
        m = rand(rng, N1, N2) .< rand(rng)
        l1, s1, w1 = clusters(m; adj=4)
        l2, s2, w2 = DS.clusters(m)
        @test l1 == l2 && s1 == s2 && w1 == w2
    end
end

@testset "T=0 pinned set from a small dis-screening solve" begin
    g = DS.Grid(32, 32, 32.0, 32.0)
    R = DS.random_donors(MersenneTwister(1), g, 0.05)
    V = DS.donor_potential(g, R, 5.0)
    ef = DS.add_jump(DS.ef_from_dos_boxes([0.0], [0.2], [1.0]; label="SYNTHETIC test"), 1/3, 0.05)
    r = DS.solve_screening(g, V, ef, 1/3; tol=1e-10)
    @test r.converged
    m = DS.pinned_mask(r, 1/3)
    @test m == DS.incompressible_mask(ef, r, 1/3)    # exact pinning ⇔ w inside the gap at T=0
    @test 0 < count(m) < length(m)
    s4 = ws(m, 4); s8 = ws(m, 8)
    @test s4.area == s8.area && s8.nclusters <= s4.nclusters
    @test (!s4.wraps_x || s8.wraps_x) && (!s4.wraps_y || s8.wraps_y)   # 4-wrap ⇒ 8-wrap
end

end
