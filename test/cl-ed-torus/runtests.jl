# Tests for node cl-ed-torus.  JULIA_NUM_THREADS=2 julia --project=. test/cl-ed-torus/runtests.jl
using Test, LinearAlgebra, SparseArrays, QuadGK
include(joinpath(@__DIR__, "..", "..", "src", "cl-ed-torus", "cl-ed-torus.jl"))
using .ClEdTorus

const ROOT = joinpath(@__DIR__, "..", "..")
# value column of a ground-truth CSV row by id (quoted fields handled; avoids CSV.jl load time)
function gtvalue(file, id)
    for line in eachline(joinpath(ROOT, "ground-truth", file))
        startswith(line, id * ",") || continue
        fields = String[]; buf = IOBuffer(); inq = false
        for c in line
            if c == '"'; inq = !inq
            elseif c == ',' && !inq; push!(fields, String(take!(buf)))
            else write(buf, c) end
        end
        return parse(Float64, fields[3])
    end
    error("$id not found in $file")
end

fullspec(P) = eigvals(Hermitian(Matrix(full_hamiltonian(P, full_basis(P.T.Nphi, P.N)))))
function blockspec(P)
    q = P.T.Nphi ÷ gcd(P.N, P.T.Nphi)
    sp = spectrum_all_sectors(P; nev=10^6)
    sort(reduce(vcat, [repeat(s.energies, q) for s in sp]))
end
coul(T, N; n=0, F=q -> 1.0, mad=true) =
    TorusProblem(interaction(T, coulomb_W(n; F); madelung=mad ? madelung_point(T) : 0.0), N)

const TSTART = time()

function t00()   # one-particle algebra
    for T in (rect_torus(7; aspect=0.6, θ=(0.4, 1.3)), hex_torus(6; θ=(2.0, 0.3)))
        Nφ = T.Nphi
        for (m1, m2, n1, n2) in ((1, 2, -3, 1), (2, -5, 4, 3), (0, 7, 1, 0))
            A = density_matrix(T, m1, m2); B = density_matrix(T, n1, n2)
            C = density_matrix(T, m1 + n1, m2 + n2)
            # e^{iqR} e^{iq'R} = e^{i(q+q')R} e^{-i q×q'/2},  q×q' = (m1 n2 − m2 n1) 2π/N_φ
            @test A*B ≈ C*cispi(-(m1*n2 - m2*n1)/Nφ) atol = 1e-12
            @test A'*A ≈ I atol = 1e-12
        end
        # boundary conditions: t(a1) = V^{N_φ} = e^{iθ1}, t(a2) = U^{N_φ} = e^{iθ2}, U = e^{-i b1·R}
        V = translation_matrix_V(T); U = density_matrix(T, -1, 0)
        @test V^Nφ ≈ cis(T.θ1)*I atol = 1e-12
        @test U^Nφ ≈ cis(T.θ2)*I atol = 1e-12
        @test U*V ≈ V*U*cispi(2/Nφ) atol = 1e-12
    end
end

function t01()   # thickness form factors vs definition
    # F(q) = ∫∫ρ(z)ρ(z')e^{-q|z-z'|}, (dictionary)
    # = 2∫₀^∞ du e^{-qu} P(u), P(u) = ∫ρ(z)ρ(z+u)dz (smooth integrands; independent of the
    # closed/semi-closed forms in the module)
    # (inner integral by 120-point Gauss–Legendre: nested quadgk triggers a compiler blow-up in Julia 1.13)
    xg, wg = ClEdTorus.gauss_legendre(120)
    function P(ρ, a, b, u)
        hi = b - u; hi <= a && return 0.0
        s = 0.0
        for i in eachindex(xg)
            z = a + (xg[i] + 1)*(hi - a)/2
            s += wg[i]*ρ(z)*ρ(z + u)
        end
        s*(hi - a)/2
    end
    F2(ρ, a, b, q) = 2*first(quadgk(u -> exp(-q*u)*P(ρ, a, b, u), 0.0, (b - a)/8, (b - a)/4, (b - a)/2, b - a; rtol=1e-10, atol=1e-13, maxevals=20000))
    bb = 1.3; ρfh(z) = bb^3/2*z^2*exp(-bb*z)
    w = 2.5; ρsw(z) = 2/w*sin(π*z/w)^2
    for q in (0.0, 0.3, 1.0, 3.0)
        @test fang_howard_F(bb)(q) ≈ F2(ρfh, 0.0, 60/bb, q) rtol = 1e-8
        @test square_well_F(w)(q) ≈ F2(ρsw, 0.0, w, q) rtol = 1e-8
    end
end

function t02()   # Madelung constant
    for T in (rect_torus(20), rect_torus(15; aspect=0.5), hex_torus(12))
        ξ = madelung_point(T)
        @test madelung_point(T; α=0.25) ≈ ξ atol = 1e-12
        @test madelung_point(T; α=1.5) ≈ ξ atol = 1e-12
    end
    # square lattice: ξ√A = −3.9002649200 (Bonsall–Maradudin square-lattice Madelung energy,
    # value also asserted by th-pseudopotentials' own tests); scale invariance ξ ∝ A^{-1/2}
    @test madelung_point(rect_torus(20))*sqrt(2π*20) ≈ -3.9002649200 atol = 1e-9
    @test madelung_point(rect_torus(5))*sqrt(2π*5) ≈ madelung_point(rect_torus(31))*sqrt(2π*31) atol = 1e-11
    # thick layer: tends to the point value as width → 0 and is larger for a wider layer
    T = rect_torus(12)
    sw(w) = z -> sin(π*z/w)^2
    # leading thin-layer correction 2π⟨|z−z'|⟩/A with ⟨|z−z'|⟩ = (1/3 − 5/(4π²)) w for the sin² well
    # (from the autocorrelation p(s) of the node file); remainder O(w²/L³)
    for w in (1e-3, 1e-2)
        @test (madelung_thick(T, sw(w), w) - madelung_point(T))*area(T)/(2π) ≈ (1/3 - 5/(4π^2))*w rtol = 1e-3
    end
    @test madelung_thick(T, sw(3.0), 3.0) > madelung_thick(T, sw(1.0), 1.0) > madelung_point(T)
    # cross-check: th-pseudopotentials reference implementation (independent code), if present
    f = joinpath(ROOT, "src", "th-pseudopotentials", "th-pseudopotentials.jl")
    if isfile(f)
        m = Module(); Base.include(m, f)
        @test Base.invokelatest(m.Pseudopotentials.madelung, sqrt(2π*20/0.7)*0.7, sqrt(2π*20/0.7)) ≈ madelung_point(rect_torus(20; aspect=0.7)) atol = 1e-10
    end
end

function t03()   # Laughlin exact zero modes
    # V_1 only at ν=1/3: exactly q=3 zero-energy states (Haldane 1985: q-fold c.m. degeneracy)
    for (N, Vm, q) in ((4, Dict(1 => 1.0), 3), (5, Dict(1 => 1.0), 3), (4, Dict(1 => 1.0, 3 => 1.0), 5))
        for T in (rect_torus(q*N; aspect=0.8, θ=(0.3, 0.9)), hex_torus(q*N))
            P = TorusProblem(interaction(T, pseudopotential_W(Vm); include_q0=true), N)
            g = gcd(N, q*N)
            nzero = 0; emin_nonzero = Inf
            for s in spectrum_all_sectors(P; nev=4)
                nzero += count(e -> abs(e) < 1e-10, s.energies)*q   # each level q-fold c.m. degenerate
                emin_nonzero = min(emin_nonzero, minimum(filter(e -> abs(e) >= 1e-10, s.energies); init=Inf))
            end
            @test nzero == q
            @test emin_nonzero > 0.05
        end
    end
    # Yoshioka–Halperin–Lee 1983 (refs/yoshioka-1983-ground-state, p.1220): N=4, m=12 Coulomb
    # ground state threefold degenerate at J = 2, 6, 10 (their labels j=1..m; J ≡ 2 mod 4 also
    # in our 0-based labels since the shift is N ≡ 0 mod 4) → our K2 = 2.
    P = coul(rect_torus(12), 4)
    sp = spectrum_all_sectors(P; nev=2)
    E0 = minimum(s.energies[1] for s in sp)
    gs = [s for s in sp if abs(s.energies[1] - E0) < 1e-10]
    @test length(gs) == 1 && gs[1].K2 == 2
end

function t04()   # translation blocks reproduce full spectrum
    for (N, T) in ((4, rect_torus(12; aspect=0.7, θ=(0.5, 1.7))), (4, hex_torus(10)), (3, rect_torus(9)),
                   (4, oblique_torus(8; aspect=1.3, angle=1.1, θ=(2.2, 0.1))))
        P = coul(T, N)
        Ef = fullspec(P); Eb = blockspec(P)
        @test length(Ef) == length(Eb)
        @test maximum(abs.(Ef .- Eb)) < 1e-11
        # LL1 as well
        P1 = coul(T, N; n=1)
        @test maximum(abs.(fullspec(P1) .- blockspec(P1))) < 1e-11
    end
    # Haldane 1985 (refs/haldane-1985-many-particle-translations, p.2097): N=6, ν=1/3, square
    # torus, largest k-sector dimension 176.
    T = rect_torus(18)
    @test maximum(sector_dim(build_sector(T, 6, K2, K1)) for K1 in 0:5, K2 in 0:5) == 176
end

function t05()   # geometry invariances (exact)
    N = 4; Nφ = 12
    # aspect r vs 1/r (90° rotation of the lattice)
    @test maximum(abs.(fullspec(coul(rect_torus(Nφ; aspect=0.6), N)) .- fullspec(coul(rect_torus(Nφ; aspect=1/0.6), N)))) < 1e-11
    # modular transformation a2 → a2 + a1 (same lattice, different basis)
    T1 = oblique_torus(Nφ; aspect=1.0, angle=π/3)
    T2 = Torus(Nφ, T1.a1, T1.a1 .+ T1.a2)
    @test maximum(abs.(fullspec(coul(T1, N)) .- fullspec(coul(T2, N)))) < 1e-11
    # rigid rotation of the lattice
    c, s = cos(0.37), sin(0.37); R(v) = (c*v[1] - s*v[2], s*v[1] + c*v[2])
    T3 = Torus(Nφ, R(T1.a1), R(T1.a2))
    @test maximum(abs.(fullspec(coul(T1, N)) .- fullspec(coul(T3, N)))) < 1e-11
    # two-fold rotation: sectors K and −K have equal spectra (used by run_spectrum.jl)
    for T in (oblique_torus(10; aspect=1.2, angle=1.2), rect_torus(12; aspect=0.8))
        P = coul(T, 4); g = gcd(4, T.Nphi)
        sp = Dict((s.K1, s.K2) => s.energies for s in spectrum_all_sectors(P; nev=3))
        @test maximum(maximum(abs.(sp[(K1, K2)] .- sp[(mod(-K1, g), mod(-K2, g))])) for K1 in 0:g-1, K2 in 0:g-1) < 1e-10
    end
    # clean spectrum independent of the twists (Haldane 1985, p.2096)
    @test maximum(abs.(fullspec(coul(rect_torus(Nφ; θ=(1.1, 2.3)), N)) .- fullspec(coul(rect_torus(Nφ), N)))) < 1e-11
end

function t06()   # two particles vs planar pseudopotentials
    # short-range pseudopotential interaction: torus levels = V_m up to image terms that decay
    # like a Gaussian in L (measured: m=5 deviation 1.9e-3, 1.9e-5, 1.2e-7 at N_φ = 24, 32, 40)
    devs = Vector{Float64}[]
    for Nφ in (24, 40)
        T = rect_torus(Nφ)
        P = TorusProblem(interaction(T, pseudopotential_W(Dict(1 => 1.0, 3 => 0.5, 5 => 0.25)); include_q0=true), 2)
        E = sort(fullspec(P), rev=true)
        push!(devs, [maximum(abs.(E[(k-1)*2Nφ+1:k*2Nφ] .- v)) for (k, v) in enumerate((1.0, 0.5, 0.25))])
        @test maximum(abs.(E[6Nφ+1:end])) < 1e-12          # all other relative states: exactly zero
    end
    @test all(devs[2] .< 1e-6) && all(devs[2] .< devs[1] ./ 100)
    # Coulomb, LL n=0,1: level m − ξ − V_m = c⟨r²⟩_m + O(L^-5), c = ¼Σ_{L≠0}|L|^-3,
    # ⟨r²⟩ = 2(2m+1) + 2(2n+1) (relative guiding centre + two cyclotron radii)
    for n in (0, 1), Nφ in (24, 40)
        T = rect_torus(Nφ); ξ = madelung_point(T)
        E = sort(fullspec(coul(T, 2; n, mad=false)), rev=true) .- ξ
        c = 0.25*sum(1/hypot(i*T.a1[1] + j*T.a2[1], i*T.a1[2] + j*T.a2[2])^3 for i in -80:80, j in -80:80 if (i, j) != (0, 0))
        for (k, m) in enumerate((1, 3))
            b = E[(k-1)*2Nφ+1:k*2Nφ]
            @test maximum(b) - minimum(b) < 1e-4
            corr = sum(b)/length(b) - plane_pseudopotential(m, n)
            @test corr ≈ c*(2(2m+1) + 2(2n+1)) rtol = (Nφ == 40 ? 0.06 : 0.12)
        end
    end
    @test plane_pseudopotential(1, 0) ≈ sqrt(π)/4 atol = 1e-13          # Γ(3/2)/(2·1!)
end

function t07()   # filled Landau level (ground-truth EX007, EX008)
    ex(id) = gtvalue("exact.csv", id)
    for (n, id) in ((0, "EX007"), (1, "EX008"))
        errs = Float64[]; Es = Float64[]
        for Nφ in (8, 16, 32)
            T = rect_torus(Nφ)
            P = coul(T, Nφ; n)
            S = build_sector(T, Nφ, Nφ*(Nφ-1)÷2)   # J-only sector, dimension 1
            push!(Es, real(Matrix(sector_hamiltonian(P, S))[1, 1])/Nφ)
            push!(errs, abs(Es[end] - ex(id)))
        end
        # finite-size error ∝ N_φ^{-3/2} (image terms ∝ L^{-3}); Richardson-extrapolate 16, 32
        @test errs[3] < errs[2] < errs[1]
        r = 2^1.5
        @test abs((r*Es[3] - Es[2])/(r - 1) - ex(id)) < 2e-4
    end
end

function t08()   # particle-hole symmetry 1/3 ↔ 2/3 (exact in one LL)
    Nφ = 12; T = rect_torus(Nφ)
    I = interaction(T, coulomb_W(0))
    # H_e(N_e) = H_h(N_h) + (N_h − N_e)·S with S = (1/2A)Σ_{q≠0}W(q) (derivation in node file)
    Sd = 0.0
    for m1 in -60:60, m2 in -60:60
        (m1, m2) == (0, 0) && continue
        q = norm(m1 .* T.b1 .+ m2 .* T.b2); q < 12.5 && (Sd += 2π/q*exp(-q^2/2)/(2*2π*Nφ))
    end
    E4 = fullspec(TorusProblem(I, 4)); E8 = fullspec(TorusProblem(I, 8))
    @test maximum(abs.(E8 .- (E4 .- 4Sd))) < 1e-9
end

function t09()   # one-body (disorder) API
    T = rect_torus(8; θ=(0.7, 0.2))
    # constant potential V0: h = V0·1
    @test onebody_from_grid(T, 0, fill(0.3, 6, 6)) ≈ 0.3I atol = 1e-12
    # a single cosine V = 2v cos(q·r): h = (1/A)·v·A·F_0(q)(e^{iqR} + e^{-iqR})... via Dict
    v = 0.2; A = area(T)
    h1 = onebody_matrix(T, 1, Dict((1, 2) => v*A, (-1, -2) => v*A))
    q = norm(T.b1 .+ 2 .* T.b2)
    @test h1 ≈ v*ll_formfactor(1, q)*(density_matrix(T, 1, 2) + density_matrix(T, -1, -2)) atol = 1e-12
    @test h1 ≈ h1' atol = 1e-12
    # grid route equals Dict route for a grid potential containing that cosine
    n1, n2 = 9, 9
    Vg = [2v*cos(2π*(i/n1 + 2j/n2)) for i in 0:n1-1, j in 0:n2-1]
    @test onebody_from_grid(T, 1, Vg) ≈ h1 atol = 1e-12
    # disordered many-body H: Hermitian, 2π-periodic in θ1, and H(θ2+2π) = V† H(θ2) V
    hr = randn(ComplexF64, 8, 8);
    Vd = Dict{Tuple{Int,Int},ComplexF64}()
    for m1 in -2:2, m2 in -2:2
        (m1, m2) == (0, 0) && continue
        haskey(Vd, (-m1, -m2)) && continue
        u = 0.3*randn(ComplexF64); Vd[(m1, m2)] = u; Vd[(-m1, -m2)] = conj(u)
    end
    mk(θ) = (Tθ = rect_torus(8; θ); TorusProblem(interaction(Tθ, coulomb_W(0)), 3; onebody=onebody_matrix(Tθ, 0, Vd)))
    B = full_basis(8, 3)
    H0 = Matrix(full_hamiltonian(mk((0.4, 0.9)), B))
    @test H0 ≈ H0' atol = 1e-12
    @test H0 ≈ Matrix(full_hamiltonian(mk((0.4 + 2π, 0.9)), B)) atol = 1e-11
    Tθ = rect_torus(8; θ=(0.4, 0.9)); Vm = translation_matrix_V(Tθ)
    @test onebody_matrix(rect_torus(8; θ=(0.4, 0.9 + 2π)), 0, Vd) ≈ Vm'*onebody_matrix(Tθ, 0, Vd)*Vm atol = 1e-12
    @test eigvals(Hermitian(Matrix(full_hamiltonian(mk((0.4, 0.9 + 2π)), B)))) ≈ eigvals(Hermitian(H0)) atol = 1e-10
    # disorder breaks translations: spectrum differs from the clean one; with zero potential it doesn't
    clean = fullspec(TorusProblem(interaction(Tθ, coulomb_W(0)), 3))
    @test maximum(abs.(eigvals(Hermitian(H0)) .- clean)) > 1e-3
end

function t10()   # Coulomb 1/3: Haldane N=6 overlap and energy trend
    # Overlap of the Coulomb ground state with the V_1 zero mode (= periodic Laughlin state,
    # Haldane 1985 p.2096-7: 'projection on the LJ state was 98.81%' for N=6 square torus).
    T = rect_torus(18)
    PC = coul(T, 6); PV = TorusProblem(interaction(T, pseudopotential_W(Dict(1 => 1.0)); include_q0=true), 6)
    sp = spectrum_all_sectors(PC; nev=1)
    k = argmin([s.energies[1] for s in sp]); K1, K2 = sp[k].K1, sp[k].K2
    S = build_sector(T, 6, K2, K1)
    _, vC = sector_eigs(sector_hamiltonian(PC, S); nev=1, vectors=true)
    eV, vV = sector_eigs(sector_hamiltonian(PV, S); nev=1, vectors=true)
    @test abs(eV[1]) < 1e-10
    ov2 = abs2(dot(vC[:, 1], vV[:, 1]))
    @info "N=6 1/3 overlap |<C|L>|² = $ov2 (|<C|L>| = $(sqrt(ov2))), Haldane: 98.81%"
    # Measured 0.98910 (|⟨C|L⟩|² ; |⟨C|L⟩| = 0.99454).  Haldane quotes 98.81 %: agreement only to
    # 1.0e-3 — unresolved (his torus Coulomb prescription is not stated; see node file).  The test
    # pins our value (regression) and the 2e-3 agreement.
    @test ov2 ≈ 0.98910 atol = 1e-5
    @test abs(ov2 - 0.9881) < 2e-3
    # energy per particle at N=4..6 lies between the sphere ED values of finite N and the
    # thermodynamic value −0.4117 (ground-truth ED024) within 0.03
    Einf = gtvalue("ed-energies.csv", "ED024")
    @test abs(sp[k].energies[1]/6 - Einf) < 0.03
end


# Cross-check with the independent torus code of node xv-ed-torus-b (Python, separate derivation),
# if its table exists: Madelung constant (point and square well, background with the electrons'
# profile), ground-state energy per particle and neutral gap, small cells only.
function t11()
    f = joinpath(ROOT, "runs", "xv-ed-torus-b", "coulomb.csv")
    isfile(f) || (@info "xv-ed-torus-b table absent; cross-check skipped"; return)
    lines = readlines(f); hdr = split(lines[1], ","); col = Dict(h => i for (i, h) in enumerate(hdr))
    ncheck = 0
    for l in lines[2:end]
        r = split(l, ","); get(k) = r[col[k]]
        N = parse(Int, get("particles")); Nφ = parse(Int, get("flux"))
        (Nφ <= 15 && parse(Float64, get("theta_x_rad")) == 0 && parse(Float64, get("theta_y_rad")) == 0) || continue
        prof = get("profile"); prof in ("point", "square") || continue
        n = parse(Int, get("ll")); w = parse(Float64, get("profile_scale_lB"))
        T = rect_torus(Nφ; aspect=parse(Float64, get("aspect_lx_over_ly")))
        ξ = prof == "point" ? madelung_point(T) : madelung_thick(T, z -> sin(π*z/w)^2, w)
        @test ξ ≈ parse(Float64, get("madelung")) atol = 2e-6
        F = prof == "point" ? (q -> 1.0) : square_well_F(w)
        P = TorusProblem(interaction(T, coulomb_W(n; F); madelung=ξ), N)
        lv = sort(reduce(vcat, [s.energies for s in spectrum_all_sectors(P; nev=3)]))
        @test lv[1]/N ≈ parse(Float64, get("parent_per_particle")) atol = 2e-6
        @test lv[2] - lv[1] ≈ parse(Float64, get("neutral_gap")) atol = 2e-6
        ncheck += 1
    end
    @info "xv-ed-torus-b rows compared: $ncheck"
    @test ncheck > 0
end

const TESTS = [
    (t00, "one-particle algebra"),
    (t01, "thickness form factors vs definition"),
    (t02, "Madelung constant"),
    (t03, "Laughlin exact zero modes"),
    (t04, "translation blocks reproduce full spectrum"),
    (t05, "geometry invariances (exact)"),
    (t06, "two particles vs planar pseudopotentials"),
    (t07, "filled Landau level (ground-truth EX007, EX008)"),
    (t08, "particle-hole symmetry 1/3 ↔ 2/3 (exact in one LL)"),
    (t09, "one-body (disorder) API"),
    (t10, "Coulomb 1/3: Haldane N=6 overlap and energy trend"),
    (t11, "cross-check with xv-ed-torus-b"),
]
@testset "cl-ed-torus" begin
    only = haskey(ENV, "CLEDTORUS_TESTS") ? parse.(Int, split(ENV["CLEDTORUS_TESTS"], ",")) : collect(0:length(TESTS)-1)
    for (i, (f, name)) in enumerate(TESTS)
        (i - 1) in only || continue
        @testset "$name" begin
            f()
        end
        @info "$name done" elapsed = round(time() - TSTART, digits=1)
    end
end
