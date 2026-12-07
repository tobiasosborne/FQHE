module LLMixing

using LinearAlgebra
using SpecialFunctions: loggamma, besselj
using QuadGK: quadgk

export pair_coefficients, three_body, coulomb, square_well, radial, radial_tail_bound,
       screening, three_tail_bound, reference_shift, sea_tail_bound

"""Zero thickness. Form factor callables take q in inverse magnetic lengths."""
coulomb(q) = 1.0

struct SquareWell
    width::Float64
end

"""Frozen lowest subband of an infinite square well, physical width w in magnetic lengths."""
function square_well(w)
    w >= 0 || throw(ArgumentError("negative well width"))
    w == 0 && return coulomb
    return SquareWell(w)
end

function (well::SquareWell)(q)
    # Autocorrelation of 1-cos(2πz), integrated against exp(-q w |z-z'|).
    x = well.width*q
    b = 4π^2
    if x < 1e-3
        # First two moments of |z-z'| and (z-z')².
        return 1 - (1/3-5/b)*x + (1/12-2/b)*x^2
    end
    return (3x+2b/x)/(x^2+b) + 2b^2*expm1(-x)/(x*(x^2+b))^2
end

function lag(k, d, x)
    k == 0 && return 1.0
    prev, val = 1.0, 1+d-x
    for j in 2:k
        prev, val = val, ((2j-1+d-x)*val-(j-1+d)*prev)/j
    end
    return val
end

# Radial integral of L_s^J L_h^J x^(J-1/2) exp(-x) in the real-space representation.
function moment_sum(s, J, h; absolute=false)
    term = exp(loggamma(J+0.5) + loggamma(s+J+1)-loggamma(s+1)-loggamma(J+1))
    total = term
    for i in 1:s
        term *= -(s-i+1)*(J+i-0.5)*(0.5-i)/(i*(J+i)*(h+0.5-i))
        total += absolute ? abs(term) : term
    end
    return total
end

"""Dimensionless relative vertex ⟨a+d,m+d|U|a,m⟩. Tested for raising transitions
from a=0:2, m=0:9 and their adjoints; separate Float64 factors can overflow outside this range."""
function radial(a::Int, m::Int, d::Int, F=coulomb)
    min(a,m,a+d,m+d) < 0 && return 0.0
    d < 0 && return radial(a+d,m+d,-d,F)
    if F === coulomb
        s, J = min(a,m), abs(m-a)
        h = s+d
        lognorm = (loggamma(s+1)-loggamma(s+J+1)-loggamma(h+1)-loggamma(h+J+1))/2
        return exp(lognorm+loggamma(h+0.5))/(2sqrt(π))*moment_sum(s,J,h)
    end
    # Fourier displacement matrix elements. Center the quadrature on the shell
    # q² ≈ d so adaptive quadrature cannot skip a high-Landau-level peak.
    scale = (loggamma(a+1)+loggamma(m+1)-loggamma(a+d+1)-loggamma(m+d+1))/2
    integrand(q) = begin
        x=q*q
        power = d == 0 ? 0.0 : d*log(x)
        F(q)*exp(scale+power-x)*lag(a,d,x)*lag(m,d,x)
    end
    center = sqrt(d+1.0)
    width = 8.0+sqrt(a+m+1.0)
    breaks = unique([0.,max(0.,center-width),center,center+width,Inf])
    return first(quadgk(integrand,breaks...; atol=2e-13,rtol=2e-10))
end

"""Bound ∑_{d>K} |U(a,m,d)|²/d for Coulomb or a physical frozen density.
The numerical implementation is tested for a=0:2, m=0:9."""
function radial_tail_bound(a,m,K,F=coulomb)
    K > 0 || throw(ArgumentError("K must be positive"))
    s,J = min(a,m),abs(a-m)
    C = exp((loggamma(s+1)-loggamma(s+J+1))/2) *
        moment_sum(s,J,s+K;absolute=true)/(2sqrt(π))
    bare = C^2*K^(-Float64(J+1))/(J+1)
    F isa SquareWell || return bare
    # A bounded density autocorrelation gives a second majorant from -log(x).
    h=s+K
    term=choosef(s+J,s)*exp(lf(J))
    terms=term
    for i in 1:s
        term *= (s-i+1)/(h-i)
        terms += term
    end
    Clog=3/(2F.width)*exp((lf(s)-lf(s+J))/2)*terms
    return min(bare,Clog^2*K^(-Float64(J+2))/(J+2))
end

function gauss_grid(count, limit)
    v = [j/sqrt(4j^2-1) for j in 1:count-1]
    ev = eigen(SymTridiagonal(zeros(count), v))
    return (ev.values .+ 1)*(limit/2), limit .* ev.vectors[1,:].^2
end

function lag_all!(out, x)
    out[1]=1.
    length(out)==1 && return
    out[2]=1-x
    for m in 2:length(out)-1
        out[m+1]=((2m-1-x)*out[m]-(m-1)*out[m-1])/m
    end
end

"""Direct filled-LL bubble for core n=0, external orbital n, up to intermediate t=T.
The audited relative momenta are 0:M with 0 ≤ M ≤ 9."""
function screening(n, M; flavors=1, F=coulomb, T=48, nq=96)
    q,w=gauss_grid(nq, sqrt(2T)+10.)
    v=zeros(M+1)
    polys=similar(v)
    for (p,wt) in zip(q,w)
        x=p^2/2
        term=exp(-x)
        chi=0.
        for t in 1:T
            term *= x/t
            chi += term/t
        end
        factor=-2flavors*wt*F(p)^2/p*lag(n,0,x)^2*exp(-2x)*chi
        lag_all!(polys,2x)
        v .+= factor .* polys
    end
    return v
end

# Bubble exchange and vertex terms in SM (C20),(C23), angle-averaged on the plane.
function sea_exchange(M,F,T,nq,ntheta)
    q,w=gauss_grid(nq, sqrt(2T)+10.)
    w .*= F.(q)
    b=zeros(M+1); c=zeros(M+1); polys=similar(b)
    angles=2π .* (0:ntheta-1) ./ ntheta
    cs=cos.(angles)
    harmonics=[cos(t*theta) for theta in angles, t in 1:T]
    coeff=zeros(T); angular=zeros(ntheta)
    for (p,wp) in zip(q,w)
        x=p^2/2
        lag_all!(polys,2x)
        external=exp(-x)*wp.*polys
        for (r,wr) in zip(q,w)
            y=r^2/2
            prod=p*r
            term=exp(-x-y)
            vertex=0.
            for t in 1:T
                term *= prod/(2t)
                coeff[t]=term*(t-x)*(t-y)/t
                vertex -= term*(t-y)*(1-x)*besselj(t,prod)/t
            end
            c .+= (4wr*vertex) .* external
            mul!(angular,harmonics,coeff)
            for h in eachindex(cs)
                z=max(0.,p^2+r^2-2prod*cs[h])
                lag_all!(polys,z)
                factor=2wp*wr/ntheta*angular[h]*exp(-z/2)
                b .+= factor .* polys
            end
        end
    end
    return b,c
end

# For the Coulomb ladder, stream the gamma ratio in (LM.8) across shells.
# Only a=0 or 2 is needed, hence at most two nonconstant polynomial terms.
function low_polynomial(s,J,h)
    s==0 && return 1.
    first=s*(J+0.5)/(2*(J+1)*(h-0.5))
    s==1 && return 1+first
    return 1+first*(1+1.5*(J+1.5)/(2*(J+2)*(h-1.5)))
end

function ladder_term(n,d,u,v)
    n==0 && return -u^2/d
    blocked=exp2(-d-1)*(sqrt((d+2.)*(d+1)/2)*u-v)^2
    return -(u^2+v^2-blocked)/(2d)
end

function particle_ladder(n,m,K,F)
    if F !== coulomb
        return sum(ladder_term(n,d,radial(0,m,d,F),n==0 ? 0. : radial(2,m,d,F)) for d in 1:K)
    end
    s,J=min(2,m),abs(2-m)
    u=radial(0,m,0)
    base=radial(2,m,0)/low_polynomial(s,J,s)
    val=0.
    for d in 1:K
        u *= (d-0.5)/sqrt(Float64(d)*(m+d))
        v=0.
        if n==1
            h=s+d
            base *= (h-0.5)/sqrt(Float64(h)*(h+J))
            v=base*low_polynomial(s,J,h)
        end
        val += ladder_term(n,d,u,v)
    end
    return val
end

"""
Planar pair coefficients for m=0:M, 0 ≤ M ≤ 9, in units κ E_C, resolved as in SM Table IV.
K cuts total pair cyclotron excess, T cuts the particle-hole LL. For n=1 all
core flavors are filled. For n=0 flavors counts inert filled *other* spins at n=0.
"""
function pair_coefficients(n::Int, M::Int; F=coulomb, K=(F===coulomb ? 65536 : 192),
                           T=44, nq=80, ntheta=96, flavors=(n==1 ? 2 : 0))
    0 <= M <= 9 || throw(ArgumentError("pair coefficients support relative momenta 0 through 9"))
    n in (0,1) && K>=1 && T>=1 && nq>=2 && ntheta>=2 && flavors>=(n==1 ? 1 : 0) ||
        throw(ArgumentError("invalid level, momentum or cutoff"))
    p=zeros(M+1); h=zero(p); bound=zero(p)
    for m in 0:M
        p[m+1]=particle_ladder(n,m,K,F)
        bound[m+1]=radial_tail_bound(0,m,K,F)
        if n==1
            h[m+1]=-radial(2,m,-2,F)^2/4
            bound[m+1]=(bound[m+1]+radial_tail_bound(2,m,K,F))/2
        end
    end
    a=flavors==0 ? zero(p) : screening(n,M; flavors,F,T,nq)
    b,c = n==0 ? (zero(p),zero(p)) : sea_exchange(M,F,T,nq,ntheta)
    return (; particle=p, bubble=a, exchange=b, vertex=c, holes=h,
              total=p+a+b+c+h, particle_tail_bound=bound, sea_tail_bound=sea_tail_bound(n,T,flavors))
end

"""Absolute virtual-t tail bound for the sum of the core diagrams, all m and physical F."""
function sea_tail_bound(n,T,flavors)
    direct=flavors*(n==0 ? 1/T^2 : 2.)*exp2(-T)
    return direct + (n==1 ? 20π*(T+3)*exp2(-T) : 0.)
end

"""
Second-order shift of a reference determinant in a finite complete orbital list.
levels labels the orbital LLs (spin is part of the orbital index); v(a,b,i,j)
is the antisymmetrized dimensionless interaction ⟨ab||ij⟩. This returns the
constant for the core, or constant + chemical potential after adding one
active orbital. Use a neutral background consistently when forming energies.
"""
function reference_shift(levels,occupied,v)
    occ=collect(occupied)
    allunique(occ) || throw(ArgumentError("duplicate occupied orbital"))
    unocc=setdiff(eachindex(levels),occ)
    shift=0.
    for i in occ, a in unocc
        cost=levels[a]-levels[i]
        cost>0 || continue
        amplitude=sum(v(a,j,i,j) for j in occ)
        shift -= abs2(amplitude)/cost
    end
    for (ii,i) in pairs(occ), j in @view(occ[ii+1:end])
        for (aa,a) in pairs(unocc), b in @view(unocc[aa+1:end])
            cost=levels[a]+levels[b]-levels[i]-levels[j]
            cost>0 || continue
            shift -= abs2(v(a,b,i,j))/cost
        end
    end
    return shift
end

include("threebody.jl")
end
