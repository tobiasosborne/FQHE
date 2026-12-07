using Test, LinearAlgebra, QuadGK, Combinatorics
include(joinpath(@__DIR__, "../../src/th-pseudopotentials/th-pseudopotentials.jl"))
using .Pseudopotentials
include("cylinder_crosscheck.jl")
BLAS.set_num_threads(1)

# Lift actual two-body matrix elements into the full fermion Fock sector, using
# signs from c_d c_c |s>. This tests the exchange factors and all momentum sectors.
function spectrum(D, N, w)
    pairs = [(a,b) for a in 0:D-1 for b in a+1:D-1]
    states = [sum(1<<j for j in s) for s in combinations(0:D-1,N)]
    index = Dict(s=>i for (i,s) in enumerate(states))
    pairmat = [w(a,b,c,d)-w(a,b,d,c) for (a,b) in pairs, (c,d) in pairs]
    H = zeros(eltype(pairmat),length(states),length(states))
    parity(s,j) = isodd(count_ones(s & ((1<<j)-1))) ? -1 : 1
    for (col,s) in enumerate(states), (i,(c,d)) in enumerate(pairs)
        occupied = (1<<c) | (1<<d)
        s & occupied == occupied || continue
        rem = xor(s,occupied)
        for (k,(a,b)) in enumerate(pairs)
            created = (1<<a) | (1<<b)
            iszero(rem & created) || continue
            sign = parity(rem,c)*parity(rem,d)*parity(rem,a)*parity(rem,b)
            H[index[rem | created],col] += sign*pairmat[k,i]
        end
    end
    @test H ≈ H' atol=1e-12
    eigvals(Hermitian(H))
end

@testset "Plane and transverse projection" begin
    for m in (0,1,2,3,7,12,31), n in 0:1
        @test plane_pp(m,n) ≈ plane_coulomb(m,n) atol=2e-13
    end
    @test plane_pp(0) ≈ sqrt(π)/2
    @test plane_pp(1,1) ≈ 15sqrt(π)/64
    @test plane_pp(1,2) ≈ quadgk(q->(1-q*q)*
        (1-q*q+q^4/8)^2*exp(-q*q),0,10)[1] atol=1e-12
    density(z) = 2sinpi(z)^2
    for x in (0.0,1e-9,0.001,1.0,20.0)
        sw = 2quadgk(z->density(z)*quadgk(t->density(t)*exp(-x*(z-t)),0,z)[1],0,1)[1]
        @test square_well(x) ≈ sw atol=3e-13
        fh = quadgk(t->exp(-(1+x)*t)*(3+3t+t^2)/8,0,Inf)[1]
        @test fang_howard(x) ≈ fh atol=3e-13
    end
    @test 0 < plane_pp(1,1,q->square_well(2q)) < plane_pp(1,1)
    @test 0 < plane_pp(1,0,q->fang_howard(q/1.5)) < plane_pp(1)
end

@testset "Sphere curvature, pair spectrum, backgrounds and parent" begin
    for K in (1,6,13), L in 0:K
        @test sphere_channels(K)[L+1] ≈ sphere_lll(K,L) atol=3e-14
    end
    for m in (0,1,3,5)
        errors = [abs(sphere_lll(K,K-m)-plane_coulomb(m)) for K in (20,100,1000,4000)]
        @test issorted(errors;rev=true) && last(errors)<4e-4
    end
    # Compute only modest finite shells for the LL1 curvature check.
    v1s = [sphere_channels(K,1)[K+2] for K in (10,30,60)]
    @test issorted(abs.(v1s .- plane_coulomb(1,1)); rev=true)
    @test abs(2last(v1s)-v1s[2]-plane_coulomb(1,1))<0.002
    K, n = 5, 1
    J, R = K+2n, sqrt(K/2)
    u(k) = chord_coefficient(k,R,0.6)
    for k in 0:J
        @test sphere_fourier_coefficient(k,R,q->exp(-0.6q),55.0) ≈ u(k) atol=1e-12
    end
    V = sphere_channels(K,n;u)
    @test sum((2L+1)*V[L+1] for L in 0:J)/(J+1)^2 ≈ u(0)
    @test u(0) ≈ (sqrt(4R^2+0.6^2)-0.6)/(2R^2)
    levels = spectrum(J+1,2,(a,b,c,d)->sphere_element(V,a,b,c,d))
    expected = sort(vcat([fill(V[L+1],2L+1) for L in 0:J if isodd(J-L)]...))
    @test levels ≈ expected atol=1e-12
    @test sphere_background(4,4,0.5)==(eb=-8.,bb=4.)
    @test sphere_energy_at_flux(0.,4,8,6) ≈ sphere_energy_at_flux(0.,4,6,6)
    N = 4
    K = 3(N-1)
    parent = Float64.(collect(0:K) .== K-1)
    levels = spectrum(K+1,N,(a,b,c,d)->sphere_element(parent,a,b,c,d))
    @test abs(levels[1])<2e-12 && levels[2]>0.1
    Vchord = sphere_channels(K)
    coulomb = spectrum(K+1,N,(a,b,c,d)->sphere_element(Vchord,a,b,c,d))
    per_electron = sphere_energy_at_flux(first(coulomb),N,K,K)/N
    # Fano, Ortolani & Colombo (1986), Table I, exact column, rounded to six places.
    @test per_electron ≈ -0.475024 atol=0.5e-6
    @info "Sphere checks" per_electron V1_LLL_K1000=sphere_lll(1000,999) V1_LL1_K60=last(v1s) parent_first_two=levels[1:2]
end

@testset "Torus and twists" begin
    M, Ly = 9, 7.0
    parent(q) = pp_kernel(1,q)
    for twists in ((0.,0.),(.71,-.43))
        w(a,b,c,d) = torus_element(a,b,c,d,M,Ly,parent; qmax=13,twists,keepzero=true)
        levels = spectrum(M,3,w)
        @test maximum(abs,levels[1:3]) < 2e-12 && levels[4]>0.1
        @info "Torus Laughlin parent" twists first_four=levels[1:4]
        # Both generators, including the wrap of φ_{j+M}, throughout one cell.
        g(j) = j==M-1 ? cis(-twists[1]) : 1.0
        for a in 0:M-1, c in 0:M-1, d in (1,M-1)
            b = mod(c+d-a,M)
            shift(j) = mod(j+1,M)
            @test w(shift(a),shift(b),shift(c),shift(d)) ≈
                g(a)*g(b)*conj(g(c)*g(d))*w(a,b,c,d) atol=2e-13
            @test cis(2π*(a+b-c-d)/M)*w(a,b,c,d) ≈ w(a,b,c,d) atol=2e-13
        end
    end
    # Oblique cell with an independent pair of nonzero boundary twists.
    oblique(a,b,c,d) = torus_element(a,b,c,d,M,Ly,parent; qmax=13,shear=Ly/2,
                                     twists=(.37,.11),keepzero=true)
    sheared = spectrum(M,3,oblique)
    @test maximum(abs,sheared[1:3]) < 2e-12 && sheared[4]>0.1
    @test madelung(4.,6.;shear=2.,α=.2) ≈ madelung(4.,6.;shear=2.,α=.7) atol=2e-13
    @test torus_element(1,2,3,4,M,Ly,parent;qmax=13,keepzero=true) == 0
    @test torus_element(1,3,1,3,M,Ly,parent;qmax=13,keepzero=true) -
          torus_element(1,3,1,3,M,Ly,parent;qmax=13) ≈ 2/M
    @test_throws UndefKeywordError torus_element(1,3,1,3,M,Ly,parent)
    @test_throws DomainError torus_element(1,3,1,3,M,Ly,parent;qmax=-1)
    @test abs(oblique(1,3,1,3) - torus_element(1,3,1,3,M,Ly,parent;
        qmax=18,shear=Ly/2,twists=(.37,.11),keepzero=true)) < 1e-14
    for (n, reference) in ((20,0.0155694696371977), (40,0.00103621380177183))
        side = sqrt(2π*5)
        cutoff = torus_coulomb_cutoff(5,side,n; atol=1e-13)
        level(radius) = torus_element(0,1,0,1,5,side,q->projected_coulomb(q,n); qmax=radius)
        value = level(cutoff)
        @test abs(value-reference) < 1e-13
        @test abs(value-level(32.0)) < 1e-13
        @test abs(value-level(13.0)) > 5e-5
        @info "Higher-LL torus element" n cutoff value
    end
    j, s, t = 0, 2, 1
    k,p = torus_density(j,s,t,M; twists=(0.7,0.3))
    @test k == M-1 && p ≈ cis(0.7-(s/M)*(π+0.3))
    k2,p2 = torus_density(k,-s,-t,M; twists=(0.7,0.3))
    @test k2 == j && p*p2 ≈ 1
    # Z_square(s) = 4 ζ(s) β(s); the two Hurwitz progressions compute β(s).
    epstein(s) = 4*zeta(s)*(zeta(s,0.25)-zeta(s,0.75))/4^s
    @test madelung(1.,1.) ≈ epstein(0.5) atol=2e-14
    @test madelung(4.,6.;α=.2) ≈ madelung(4.,6.;α=.7) atol=2e-13
    @test abs(regulated_madelung(2.,2.,one,60)-madelung(2.,2.))<5e-4
    # Image sum for 1/sqrt(r²+d²) on a square, expanded in (d/L)².
    # The omitted q=0 mode of V_d - V_0 contributes +2πd/A.
    side, d = 2., 0.6
    image_diff = sum((-1)^k*binomial(2k,k)/4.0^k * (d/side)^(2k)*epstein(k+0.5)
                     for k in 1:15)/side
    softened = epstein(0.5)/side + image_diff + 2π*d/side^2
    m64, m128 = [regulated_madelung(side,side,q->exp(-d*q),Λ) for Λ in (64.,128.)]
    @test abs(softened - (-1.203649295680)) < 1e-12
    @test abs((4m128-m64)/3 - softened) < 1e-8
    # A matched transverse profile consisting of two equally weighted delta layers.
    bilayer(q) = (1 + exp(-d*q))/2
    b64, b128 = [regulated_madelung(side,side,bilayer,Λ) for Λ in (64.,128.)]
    @test abs((4b128-b64)/3 - (epstein(0.5)/side+softened)/2) < 1e-8
    # Filled LL: the finite reciprocal Fock sum + image energy tends to the
    # independently integrated planar exchange, -1/2 ∫dq F(q) F_n(q)^2.
    for n in 0:1
        Mfull = 12
        side = sqrt(2π*Mfull)
        cutoff = torus_coulomb_cutoff(Mfull,side,n)
        W(a,b,c,d) = torus_element(a,b,c,d,Mfull,side,q->projected_coulomb(q,n); qmax=cutoff)
        e = sum(W(a,b,a,b)-W(a,b,b,a) for a in 0:Mfull-1 for b in 0:a-1; init=0im)/Mfull
        planar = -quadgk(q->(n==0 ? 1 : (1-q*q/2)^2)*exp(-q*q/2),0,Inf)[1]/2
        @test abs(real(e)+madelung(sqrt(2π*Mfull),sqrt(2π*Mfull))/2-planar)<.02
    end
end

@testset "Cylinder direct line and absolute energy against cl-dmrg" begin
    comparison = cylinder_direct_crosscheck(7.0)
    @test comparison.hopping < 1e-13
    for difference in comparison.direct
        @test abs(difference) < 1e-12
    end
    for Ly in (4.,7.)
        e = filled_cylinder_crosscheck(Ly)
        @test abs(e.dmrg + sqrt(π/8)) < 1e-14
        @test abs(e.periodic - e.coarser) < 5e-13
        @test abs(e.periodic - e.converted) < 5e-13
        @info "Filled cylinder energies" Ly e
    end
end

@testset "Cylinder projection and continuum normalization" begin
    for m in 0:4, a in -2:2, c in 0:2
        @test cylinder_element(a,1-a,c,1-c,8.,q->pp_kernel(m,q)) ≈
              cylinder_pp_element(a,1-a,c,1-c,8.,m) atol=3e-13
    end
    # In the COM=0 antisymmetric pair sector the unit V1 projector has rank one.
    # Trace the Fourier elements over positive relative momenta (both exchange terms).
    function pairenergy(Ly)
        sum(cylinder_element(j,-j,j,-j,Ly,q->pp_kernel(1,q)) -
            cylinder_element(j,-j,-j,j,Ly,q->pp_kernel(1,q)) for j in 1:ceil(Int,1.2Ly))
    end
    lambdas = pairenergy.((5.,8.,12.,16.))
    @test issorted(abs.(collect(lambdas) .- 1); rev=true) && abs(last(lambdas)-1)<3e-12
    @info "Cylinder unit V1 pair eigenvalue" Ly=(5,8,12,16) lambdas
    # Neutral reference difference of two Coulomb direct elements at n=1.
    K(q) = projected_coulomb(q,1)
    @test_throws ArgumentError cylinder_element(1,0,1,0,7.,K)
    reg(q) = 2π*exp(-q)/q
    delta = cylinder_element(0,0,0,0,7.,K;subtract=reg) - cylinder_element(1,0,1,0,7.,K;subtract=reg)
    independent = quadgk(q->K(q)*2sin(π*q/7)^2,0,1,10,Inf)[1]/(7π)
    @test delta ≈ independent atol=1e-12
    # Finite strip background with bare Gaussian V=exp(-q²/2) (Fourier convention).
    eb,bb = cylinder_strip_background(0,7.,2.,0.,3,0,q->exp(-q*q/2))
    realbb = 9/(2*7.)*quadgk(x->(2-x)/2*exp(-x*x/2)/sqrt(2π),0,2)[1]
    realeb = -3/7*quadgk(x->exp(-x*x/3)/sqrt(3π),-1,1)[1]/2
    @test bb ≈ realbb atol=5e-11
    @test eb ≈ realeb atol=5e-11
    @test cylinder_image_energy(5.,.4) ≈ sum(exp(-2j)/(5j) for j in 1:25)
end
