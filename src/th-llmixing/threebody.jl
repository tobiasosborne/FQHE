# The relative guiding coordinates are a=(1+2-2*3)/√6, b=(1-2)/√2.
# Each vector is indexed by the number of a quanta, plus one.
lf(k)=loggamma(k+1.)
choosef(n,k) = k<0 || k>n ? 0. : exp(lf(n)-lf(k)-lf(n-k))

# <cm=N-r,rel=r | first=N-second,second>.
function rel_overlap(N,second,r)
    0<=r<=N || return 0.
    pref=exp((lf(N-r)+lf(r)-lf(N-second)-lf(second)-N*log(2))/2)
    return pref*sum((-1)^j*choosef(second,j)*choosef(N-second,r-j)
                    for j in max(0,r-N+second):min(r,second))
end

function shared_vertex(n,j,d,F)
    j+d<0 && return 0.
    s=0.
    for a in 0:2n
        a+d<0 && continue
        s += rel_overlap(2n,n,a)*rel_overlap(2n+d,n,a+d)*radial(a,j,d,F)
    end
    return s
end

function three_tail_bound(n,m,K)
    0 <= m <= 9 || throw(ArgumentError("three-body bound supports relative momenta 0 through 9"))
    K >= 8 && n in (0,1) || throw(ArgumentError("bound needs K ≥ 8, n=0 or 1"))
    # Unitarity of changes of Jacobi coordinates bounds each ordered cross term.
    d=K+1
    return 6maximum(sum(rel_overlap(2n+d,n,a+d)^2*radial_tail_bound(a,j,K)
                        for a in 0:2:2n) for j in 0:m)
end

function spin_basis(m,twice_spin)
    basis=Vector{Vector{Float64}}()
    labels=Tuple{Int,Int,Int}[]
    sigmas=twice_spin==3 ? (0,) : (1,2)
    for sigma in sigmas, k in 0:m÷2
        leftover=m-sigma-2k
        leftover<0 && continue
        l,r=divrem(leftover,3)
        (r != 0 || (sigma==0 && l==0)) && continue
        v=zeros(m+1)
        for p in 0:k, q in 0:3l
            # Imaginary (S=3/2) or real (S=1/2) part of (a+i b)^(3l).
            trig=sigma==0 ? (0,1,0,-1)[mod(q,4)+1] : (1,0,-1,0)[mod(q,4)+1]
            j=q+2p+(sigma!=0)
            v[m-j+1] += binomial(k,p)*binomial(3l,q)*trig*exp((lf(j)+lf(m-j))/2)
        end
        for other in basis
            v .-= dot(v,other).*other
        end
        push!(basis,normalize(v))
        push!(labels,(sigma,k,l))
    end
    return labels, basis
end

function axes(i,j,k)
    a=zeros(3); b=zeros(3)
    a[i]=a[j]=1/sqrt(6); a[k]=-2/sqrt(6)
    b[i]=1/sqrt(2); b[j]=-1/sqrt(2)
    return hcat(a,b)
end

# Truncated rows/columns of the exact rotation on normalized degree-D monomials.
function rotation(D, old, new, last)
    U=old'*new
    R=zeros(last+1,last+1)
    for k in 0:last, l in 0:last
        fac=exp((lf(k)+lf(D-k)-lf(l)-lf(D-l))/2)
        for i in max(0,k+l-D):min(k,l)
            R[k+1,l+1] += fac*choosef(l,i)*choosef(D-l,k-i) *
                U[1,1]^i*U[2,1]^(l-i)*U[1,2]^(k-i)*U[2,2]^(D-k-l+i)
        end
    end
    return R
end

"""
Connected three-electron pseudopotential matrix in units κ E_C for total
relative guiding momentum 0 ≤ m ≤ 9 and twice_spin=1 or 3. labels=(σ,k,l), with σ=0
for S=3/2, in the phase and Gram–Schmidt convention of SM Eqs. (13),(18),(A25).
K counts cyclotron quanta above the active level; n=1 includes the t=0 hole.
"""
function three_body(n::Int,m::Int,twice_spin::Int=3; F=coulomb,K=32)
    0 <= m <= 9 || throw(ArgumentError("three-body coefficients support relative momenta 0 through 9"))
    n in (0,1) && twice_spin in (1,3) && K>=1 ||
        throw(ArgumentError("invalid level, momentum, spin or cutoff"))
    labels,basis=spin_basis(m,twice_spin)
    isempty(basis) && throw(ArgumentError("forbidden spin and relative momentum"))
    original=axes(1,2,3)
    pairs=[(axes(i,mod1(i+1,3),mod1(i+2,3)),axes(i,mod1(i+2,3),mod1(i+1,3)))
           for i in 1:3]
    vectors=reduce(hcat,basis)
    initial=[(rotation(m,left,original,m)*vectors,rotation(m,right,original,m)*vectors)
             for (left,right) in pairs]
    out=zeros(length(basis),length(basis))
    for d in -n:K
        (d==0 || m+d<0) && continue
        last=min(m,m+d)
        v=[shared_vertex(n,m-k,d,F) for k in 0:last]
        # All pair orders have the same swap (23) in their own Jacobi frame.
        swap=rotation(m+d,pairs[1]...,last)
        for (u,w) in initial
            left=v.*u[1:last+1,:]; right=v.*w[1:last+1,:]
            cross=left'*swap*right
            out .-= (cross+cross') ./ d
        end
    end
    return (; labels, matrix=out)
end
