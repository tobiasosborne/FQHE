module Pseudopotentials

using QuadGK: quadgk
using SpecialFunctions: besselj, erfc, loggamma
using WignerSymbols: clebschgordan, wigner3j, wigner6j

export fang_howard, square_well, plane_pp, plane_coulomb, projected_coulomb,
       pp_kernel, sphere_lll, sphere_channels, chord_coefficient, sphere_fourier_coefficient, sphere_element,
       sphere_background, sphere_energy_at_flux, torus_density, torus_element, torus_coulomb_cutoff,
       madelung, regulated_madelung, cylinder_element, cylinder_pp_element, cylinder_strip_background,
       cylinder_image_energy, cylinder_energy_shift

# All lengths in magnetic lengths. Arguments here are q/b and q*w respectively.
function fang_howard(t)
    t >= 0 || throw(DomainError(t))
    u = inv(1 + t)
    u * (3 + u * (3 + 2u)) / 8
end

function square_well(x)
    x >= 0 || throw(DomainError(x))
    # Integral of the transverse autocorrelation. J(x) = ∫₀¹(1-t)exp(-xt)dt.
    h = expm1(-x)
    j = x < 0.001 ? evalpoly(x, (1/2, -1/6, 1/24, -1/120, 1/720)) : (1 + h/x)/x
    z = x - 2π*im
    2j + real((1 + h/z)/z) + 3/(2π)*imag(-h/z)
end

# exp(-x/2) L_k(x), rescaling the recurrence before applying the Gaussian.
function laguerre_function(k::Integer, x)
    k >= 0 || throw(DomainError(k))
    p, prev, logscale = 1.0, 0.0, 0.0
    for j in 1:k
        p, prev = ((2j-1-x)*p - (j-1)*prev)/j, p
        if abs(p) > 1e100
            p *= 1e-100
            prev *= 1e-100
            logscale += 100log(10.0)
        end
    end
    p * exp(logscale - x/2)
end

function plane_pp(m::Integer, n::Integer=0, F=one; atol=2e-13)
    # Seed panels across the oscillatory part so an adaptive rule cannot miss it.
    edge = ceil(Int, 2sqrt(m+1) + 2sqrt(2n+2) + 3)
    integrand(q) = F(q) * laguerre_function(n, q*q/2)^2 * laguerre_function(m, q*q)
    bulk = first(quadgk(integrand, 0:edge; atol=atol/2, rtol=atol))
    bulk + first(quadgk(integrand, edge, Inf; atol=atol/2, rtol=atol))
end

function plane_coulomb(m::Integer, n::Integer=0)
    m >= 0 && n in (0,1) || throw(ArgumentError("closed forms require m ≥ 0 and n = 0 or 1"))
    v = exp(loggamma(m+0.5) - loggamma(m+1))/2
    n == 0 && return v
    # Ratios of the q² and q⁴ moments to the zeroth moment.
    v * (1 + 1/(2*(2m-1)) + 9/(16*(2m-1)*(2m-3)))
end

"""Projected kernel at q, for a physical thickness F. Set μ>0 for 3D Yukawa screening."""
function projected_coulomb(q, n::Integer=0, F=one; μ=0.0)
    μ >= 0 || throw(DomainError(μ))
    s = hypot(q, μ)
    2π * F(s)/s * laguerre_function(n, q*q/2)^2
end

"""Periodized guiding-centre parent with unit planar V_m, including its finite q=0 mode."""
pp_kernel(m::Integer, q) = 4π * laguerre_function(m, q*q)

"""Fano–Ortolani–Colombo, with integer flux K=2Q and total angular momentum L."""
function sphere_lll(K::Integer, L::Integer)
    K > 0 && 0 <= L <= K || throw(DomainError((K,L)))
    # Exact central binomials avoid cancellation of individually large log factorials.
    central(j) = binomial(big(2j), j)
    Float64((2central(K-L)*central(K+L+1)) // central(K+1)^2) / sqrt(K/2)
end

"""Coefficient of P_k for two layers of separation d on a sphere with dimensionless R."""
chord_coefficient(k, R, d) = exp(-(2k+1)*asinh(abs(d)/(2R)))/R

"""Legendre coefficient of the chord continuation for arbitrary F up to qmax.
F∞/R is the exact constant-F contribution; increase qmax until the tail converges."""
function sphere_fourier_coefficient(k::Integer, R, F, qmax; F∞=0.0, atol=1e-12)
    k >= 0 && R > 0 && qmax > 0 || throw(DomainError((k,R,qmax)))
    f(q) = (F(q)-F∞) * besselj(2k+1,2R*q)/(R*q)
    panels = ceil(Int,2R*qmax/π)
    F∞/R + (2k+1)*first(quadgk(f,range(0,qmax;length=panels+1); atol, rtol=atol))
end

"""Return V[L+1] in shell l=K/2+n. u(k) is the Legendre coefficient (in E_C)."""
function sphere_channels(K::Integer, n::Integer=0; u=k->1/sqrt(K/2))
    K > 0 && n >= 0 || throw(DomainError((K,n)))
    Q, l = K//2, K//2+n
    J = K+2n
    weights = [(J+1)^2 * u(k) * wigner3j(Float64,l,k,l,-Q,0,Q)^2 for k in 0:J]
    [(-1)^(K+L) * sum(weights[k+1]*wigner6j(Float64,L,l,l,k,l,l) for k in 0:J)
     for L in 0:J]
end

"""Ordered product element <a,b|v|c,d>, all four indices 0:2l in increasing J_z."""
function sphere_element(V, a, b, c, d)
    a+b == c+d || return 0.0
    J = length(V)-1
    l = J//2
    M = a+b-J
    cg(i,j,L) = clebschgordan(Float64, l,i-l,l,j-l,L,M)
    sum(V[L+1]*cg(a,b,L)*cg(c,d,L) for L in abs(M):J)
end

"""Electron–background and background–background for positive charge Z (units e)."""
sphere_background(N, Z, ueb, ubb=ueb) = (eb=-N*Z*ueb, bb=Z^2*ubb/2)

"""Fixed area, sector K=2Q to reference flux Kref. Eee, ueb and ubb are in local E_C."""
function sphere_energy_at_flux(Eee, N, K, Kref; Z=N, ueb=1/sqrt(K/2), ubb=ueb)
    eb, bb = sphere_background(N,Z,ueb,ubb)
    sqrt(K/Kref)*(Eee+eb+bb)
end

"""Guiding-centre exp(i q.R)|j> at reciprocal indices (s,t), returning orbital and phase."""
function torus_density(j, s, t, M; twists=(0.0,0.0))
    θx, θy = twists
    dest = j-t
    # qx*(X_j - qy/2), using Lx*Ly=2πM.
    phase = (s/M)*(2π*(j-t/2)-θy) - fld(dest,M)*θx
    mod(dest,M), cis(phase)
end

"""Radial cutoff bounding each torus Coulomb element's omitted sum by atol (E_C).
For any LL n ≥ 0, any shear, and thickness |F(q)| ≤ 1. This bound excludes roundoff.
Uses the Laguerre generating-function and reciprocal-disk estimate in the theory node."""
function torus_coulomb_cutoff(M::Integer, Ly, n::Integer; atol=1e-13)
    M > 0 && n >= 0 && isfinite(Ly) && Ly > 0 && isfinite(atol) && atol > 0 ||
        throw(ArgumentError("require M > 0, n ≥ 0 and positive finite Ly, atol"))
    area = 2π*M
    radius = π/max(area/Ly, Ly)  # disjoint disks about reciprocal lattice points
    log_prefactor = (n+1)*log(4) + log(24π/area) - 2log(radius)
    2radius + max(1.0, radius, sqrt(6max(0.0, log_prefactor-log(atol))))
end

"""Unsymmetrized <a,b|v|c,d> for labels 0:M-1. K(q) includes both LL form factors.
Periods are (Lx,shear) and (0,Ly). Supply a positive radial cutoff qmax. For Coulomb
with |F| ≤ 1 use torus_coulomb_cutoff(M,Ly,n; atol); for other kernels check the tail
separately. Set keepzero=true for a finite parent kernel."""
function torus_element(a,b,c,d, M,Ly,K; qmax, twists=(0.0,0.0), keepzero=false, shear=0.0)
    isfinite(qmax) && qmax > 0 || throw(DomainError(qmax))
    mod(a+b-c-d,M) == 0 || return 0.0im
    Lx = 2π*M/Ly
    tmax = floor(Int,qmax*Ly/(2π))
    val = 0.0im
    for t in (mod(c-a+tmax,M)-tmax):M:tmax
        qy = 2π*t/Ly
        width = sqrt(max(0,qmax^2-qy^2))*Lx/(2π)
        offset = shear*qy/(2π)
        for s in ceil(Int,offset-width):floor(Int,offset+width)
            (keepzero || s != 0 || t != 0) || continue
            _, p = torus_density(c,s,t,M; twists)
            _, h = torus_density(d,-s,-t,M; twists)
            val += K(hypot((2π*s-shear*qy)/Lx,qy))*p*h
        end
    end
    val/(2π*M)
end

# Points on lattice vectors (dx,shear),(0,dy), excluding the origin and outside the supplied disk.
function lattice_sum(f, dx, dy, radius, shear=0.0)
    val = 0.0
    for i in -floor(Int,radius/dx):floor(Int,radius/dx)
        ymax = sqrt(max(0,radius^2-(i*dx)^2))
        offset = i*shear
        for j in ceil(Int,(-ymax-offset)/dy):floor(Int,(ymax-offset)/dy)
            (i == 0 && j == 0) && continue
            val += f(hypot(i*dx,j*dy+offset))
        end
    end
    val
end

"""Unit-charge 2D Ewald potential for periods (Lx,shear),(0,Ly). Add N*madelung/2 to q≠0 pair energy."""
function madelung(Lx,Ly; α=sqrt(π/(Lx*Ly)), cutoff=8.0, shear=0.0)
    A = Lx*Ly
    direct = lattice_sum(r->erfc(α*r)/r, Lx,Ly,cutoff/α,shear)
    reciprocal = lattice_sum(q->2π*erfc(q/(2α))/(A*q), 2π/Ly,2π/Lx,2α*cutoff,-2π*shear/A)
    direct + reciprocal - 2α/sqrt(π) - 2sqrt(π)/(α*A)
end

"""General F with Gaussian UV regulator exp(-(q/Λ)^2); increase Λ to obtain M_F."""
function regulated_madelung(Lx,Ly,F,Λ; cutoff=8.0, shear=0.0)
    A = Lx*Ly
    s = lattice_sum(q->2π*F(q)*exp(-(q/Λ)^2)/(A*q), 2π/Ly,2π/Lx,cutoff*Λ,-2π*shear/A)
    i = first(quadgk(q->F(q)*exp(-(q/Λ)^2),0,Λ,Inf))
    s-i
end

"""Unsymmetrized infinite-cylinder element; K includes projection. For bare Coulomb
use a common IR regulator, or set subtract(q) on the direct line to specify its finite part."""
function cylinder_element(a,b,c,d, Ly,K; subtract=zero, atol=1e-12)
    a+b == c+d || return 0.0
    h = 2π/Ly
    transfer, separation = (c-a)*h, (a-d)*h
    if iszero(transfer) && subtract === zero && !isfinite(K(0.0))
        throw(ArgumentError("Coulomb direct elements need a common regulator or finite-part subtraction"))
    end
    function integrand(x)
        if iszero(transfer) && subtract === K
            return -2*K(x)*sin(x*separation/2)^2
        end
        val = K(hypot(x,transfer))*cos(x*separation)
        iszero(transfer) ? val-subtract(x) : val
    end
    panels = max(10,ceil(Int,10abs(separation)/π))
    bulk = first(quadgk(integrand,range(0,10;length=panels+1); atol=atol/2, rtol=atol))
    tail = first(quadgk(integrand,10,Inf; atol=atol/2, rtol=atol))
    (bulk+tail)/(π*Ly)
end

# H_m(x) exp(-x²/2)/sqrt(2^m m!), oscillator functions without π^(-1/4).
function hermite_function(m::Integer,x)
    m >= 0 || throw(DomainError(m))
    p, prev, logscale = 1.0, 0.0, 0.0
    for j in 1:m
        p, prev = sqrt(2/j)*x*p - sqrt((j-1)/j)*prev, p
        if abs(p) > 1e100
            p *= 1e-100
            prev *= 1e-100
            logscale += 100log(10.0)
        end
    end
    p*exp(logscale-x*x/2)
end

"""Direct Hermite form for one cylinder pseudopotential. Sum with weights plane_pp(m,n,F)."""
function cylinder_pp_element(a,b,c,d, Ly,m)
    a+b == c+d || return 0.0
    scale = sqrt(2)*π/Ly
    sqrt(8π)/Ly * hermite_function(m,scale*(a-b)) * hermite_function(m,scale*(c-d))
end

"""Uniform finite strip centered at x0 with width W, charge +Z. V(q) is the *bare*
IR-regulated common layer interaction. Return one-body eb at j and total bb."""
function cylinder_strip_background(j, Ly, W, x0, Z, n, V)
    X = 2π*j/Ly
    profile(q) = sinc(q*W/(2π))
    eb(q) = V(q)*profile(q)*laguerre_function(n,q*q/2)*cos(q*(X-x0))
    bb(q) = V(q)*profile(q)^2
    (-Z/(π*Ly)*first(quadgk(eb,0,1,Inf; atol=1e-9)),
      Z^2/(2π*Ly)*first(quadgk(bb,0,1,Inf; atol=1e-9)))
end

"""Energy per particle of its nonzero y images for point-layer Yukawa e^(-μr)/r."""
cylinder_image_energy(Ly, μ) = -log(-expm1(-μ*Ly))/Ly

"""Shift per electron to add to cl-dmrg's bulk Coulomb energy, for matched uniform background.
K(q) is the projected kernel. image_difference(r) is bare v(r) minus the 2D inverse
transform of K at r. Supply converged positive-image and Hartree-harmonic counts."""
function cylinder_energy_shift(Ly, ν, K, image_difference; images::Integer, harmonics::Integer)
    Ly > 0 && ν > 0 && images >= 1 && harmonics >= 1 ||
        throw(ArgumentError("require positive Ly, filling and sum cutoffs"))
    sum(h -> image_difference(h*Ly), 1:images) +
        ν/(2π)*sum(j -> K(j*Ly), 1:harmonics)
end

end
