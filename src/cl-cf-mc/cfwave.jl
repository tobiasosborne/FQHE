# Composite-fermion wavefunctions on the Haldane sphere, LLL-projected.
#
# Conventions (dictionary.tex, "Sphere" and "Shift"):
#   spinors u = cos(θ/2) e^{iφ/2}, v = sin(θ/2) e^{-iφ/2};
#   electron flux 2Q = N_φ, radius R = sqrt(Q) ℓ_B;
#   CF effective flux 2q = 2Q - 2p(N-1), signed; sgn = sign of the effective field;
#   ΛL index k = 0,1,...; orbitals in ΛL k: l = |q|+k, 2m ∈ {-2l, ..., 2l} (m stored as 2m).
#
# Forward flux (q ≥ 0): Jain–Kamilla projection,
#   refs/jain-1997-lll-cond-mat-9704031, source review.tex Eqs. (mh) and the "Final Result":
#   Y^CF_{q,k,m}(j) ∝ N_{qkm} (-1)^{q+k-m} Σ_s (-1)^s C(k,s) C(2q+k, q+k-m-s)
#                     u_j^{q+m+s} v_j^{q-m+k-s} ∂_u^s ∂_v^{k-s} J_j^p
#   (the review writes u^{q+m}v^{q-m} · u^s v^{k-s}; same thing).
# Reverse flux (q < 0): Möller–Simon projection as quoted in
#   refs/davenport-2012-negative-field-1203.0004 (source, Sec. II "Trial wavefunctions", Eq. after CFprojected):
#   Ŷ_{k,m}(j) ∝ Σ_s (-1)^s C(k,s) C(2|q|+k, |q|+m+s) u_j^s v_j^{k-s} ∂_u^{|q|+m+s} ∂_v^{|q|-m+k-s} J_j^p.
# Here J_j = Π_{l≠j} (u_j v_l - u_l v_j), and Ψ = det[row(orbital), col(particle)] · Π_j J_j^p ·(const).
#
# Derivatives: J_j^{-p} ∂_u^a ∂_v^b J_j^p = a! b! T_j(a,b), with T_j(a,b) the Taylor coefficients of
#   Π_{l≠j} (1 + ε X_l + η Y_l)^p,  X_l = v_l/d_jl, Y_l = -u_l/d_jl,  d_jl = u_j v_l - u_l v_j,
# since J_j(u+ε, v+η) = Π_l (d_jl + ε v_l - η u_l). Computed by repeated multiplication (no division).

using LinearAlgebra
using SpecialFunctions: loggamma, besselj0

logfact(n) = loggamma(n + 1.0)
logbinom(n, k) = (k < 0 || k > n) ? -Inf : logfact(n) - logfact(k) - logfact(n - k)

"""A CF configuration: N electrons, vorticity 2p, effective flux sgn*twoq (twoq = |2q| ≥ 0),
`rows` = occupied CF orbitals (k, 2m) for the reference determinant, `extra` = additional orbitals
(e.g. the next ΛL) whose rows are also evaluated (for excitations)."""
struct CFSpec
    N::Int
    p::Int
    sgn::Int
    twoq::Int
    twoQ::Int
    rows::Vector{Tuple{Int,Int}}
    extra::Vector{Tuple{Int,Int}}
end

function CFSpec(N, p, sgn, twoq, rows, extra=Tuple{Int,Int}[])
    sgn in (1, -1) || throw(ArgumentError("sgn must be ±1"))
    twoq >= 0 || throw(ArgumentError("twoq is |2q|"))
    length(rows) == N || throw(ArgumentError("need N occupied orbitals"))
    for (k, tm) in vcat(rows, extra)
        l2 = twoq + 2k
        (abs(tm) <= l2 && iseven(tm - l2)) || throw(ArgumentError("bad orbital ($k,$tm) for 2|q|=$twoq"))
    end
    allunique(rows) || throw(ArgumentError("orbital occupied twice"))
    twoQ = sgn * twoq + 2p * (N - 1)
    twoQ >= 0 || throw(ArgumentError("negative electron flux"))
    CFSpec(N, p, sgn, twoq, twoQ, collect(rows), collect(extra))
end

"Orbitals of ΛL k for effective |2q| = twoq, as (k, 2m), m ascending."
shell(twoq, k) = [(k, tm) for tm in -(twoq + 2k):2:(twoq + 2k)]

"""Filling ν = n/(2pn+sgn) and the effective flux for the ground state with n filled ΛLs."""
function jain_twoq(N, n)
    N % n == 0 || throw(ArgumentError("N=$N not a multiple of n=$n"))
    twoq = N ÷ n - n
    twoq >= 0 || throw(ArgumentError("N=$N too small for n=$n"))
    twoq
end
jain_nu(n, p, sgn) = n // (2p * n + sgn)
"Dictionary shift: 2Q = N/ν - S with S = n + 2p (forward) or 2p - n (reverse)."
jain_shift(n, p, sgn) = sgn == 1 ? n + 2p : 2p - n

"Ground state: n filled ΛLs."
function cf_ground(N, n, p, sgn)
    twoq = jain_twoq(N, n)
    rows = reduce(vcat, [shell(twoq, k) for k in 0:n-1])
    CFSpec(N, p, sgn, twoq, rows, Tuple{Int,Int}[])
end

"Ground state plus the rows of ΛL n (for CF-exciton / charge-gap states built by row replacement)."
function cf_ground_with_exciton_rows(N, n, p, sgn)
    g = cf_ground(N, n, p, sgn)
    CFSpec(N, p, sgn, g.twoq, g.rows, shell(g.twoq, n))
end

# ----------------------------------------------------------------------------------------------
# Spinors

spinor(θ, φ) = (cos(θ / 2) * cis(φ / 2), sin(θ / 2) * cis(-φ / 2))

"Unit vector → spinor (u,v) with the convention above."
function spinor_from_xyz(x, y, z)
    θ = acos(clamp(z, -1.0, 1.0)); φ = atan(y, x)
    spinor(θ, φ)
end

# ----------------------------------------------------------------------------------------------
# Row coefficients (independent of positions; precomputed)

"""Per orbital: list of (s, coefficient, upow, vpow, a, b) so that the matrix element is
coef * u^upow * v^vpow * T(a,b) summed over the list."""
struct RowRecipe{T}
    terms::Vector{Tuple{T,Int,Int,Int,Int}}   # (coef, upow, vpow, a, b)
end

"""Log of the orbital-normalisation prefactor N_{|q|,k,m} (JK review Eq. after (mh)):
N² = (2l+1)/(4π) (l-m)!(l+m)!/(k!(2|q|+k)!), l = |q|+k."""
function lognorm(twoq, k, tm)
    l2 = twoq + 2k
    0.5 * (log((l2 + 1) / (4π)) + logfact((l2 - tm) ÷ 2) + logfact((l2 + tm) ÷ 2) - logfact(k) - logfact(twoq + k))
end

function row_recipe(::Type{T}, spec::CFSpec, k, tm) where {T}
    twoq = spec.twoq
    terms = Tuple{T,Int,Int,Int,Int}[]
    ln = lognorm(twoq, k, tm)
    if spec.sgn == 1
        # forward: coef_s = N (-1)^{q+k-m} (-1)^s C(k,s) C(2q+k, q+k-m-s) * s!(k-s)!   [T → derivative]
        # (-1)^{q+k-m} with q-m integer: (twoq-tm)/2 + k
        ph0 = isodd((twoq - tm) ÷ 2 + k) ? -1 : 1
        for s in 0:k
            lb = logbinom(twoq + k, (twoq - tm) ÷ 2 + k - s)
            isfinite(lb) || continue
            # C(k,s) s! (k-s)! = k!
            c = ph0 * (isodd(s) ? -1 : 1) * exp(BigFloat(ln + lb + logfact(k)))
            upow = (twoq + tm) ÷ 2 + s
            vpow = (twoq - tm) ÷ 2 + k - s
            push!(terms, (T(c), upow, vpow, s, k - s))
        end
    else
        # reverse: coef_s = (-1)^s C(k,s) C(2|q|+k, |q|+m+s) a! b!, a=|q|+m+s, b=|q|-m+k-s, a+b=2|q|+k;
        # C(2|q|+k, a) a! b! = (2|q|+k)!  (row constant, kept for normalisation between orbitals of a ΛL).
        # Overall normalisation: N_{|q|,k,m} (same magnitude as the conjugate orbital); phase (-1)^k (DS).
        ph0 = isodd(k) ? -1 : 1
        for s in 0:k
            a = (twoq + tm) ÷ 2 + s
            b = (twoq - tm) ÷ 2 + k - s
            (a < 0 || b < 0) && continue
            lb = logbinom(twoq + k, a)
            isfinite(lb) || continue
            c = ph0 * (isodd(s) ? -1 : 1) * exp(BigFloat(ln + logbinom(k, s) + logfact(twoq + k)))
            push!(terms, (T(c), s, k - s, a, b))
        end
    end
    RowRecipe{T}(terms)
end

"Maximum total derivative order needed (forward: k; reverse: 2|q|+k)."
function max_order(spec::CFSpec)
    ks = [k for (k, _) in vcat(spec.rows, spec.extra)]
    kmax = maximum(ks)
    spec.sgn == 1 ? kmax : spec.twoq + kmax
end

# Scale the derivative orders: for the reverse case the projection constant (2Q'+1)!/(2Q'+D+1)! and
# the a!b! factors give very large row constants; we divide every row by a common per-ΛL constant
# chosen so that typical elements are O(1). This only multiplies Ψ by a constant.
function row_scale(spec::CFSpec, k)
    D = spec.sgn == 1 ? k : spec.twoq + k
    M = spec.p * (spec.N - 1)
    # T(a,b) with a+b = D is a sum of ~C(M,D) products of D factors of size ~1/|d| ~ O(1-3)
    -(logbinom(M, D) + logfact(D))
end

# ----------------------------------------------------------------------------------------------
# Wavefunction evaluation

"""Workspace for evaluating a CFSpec at configurations of element type Complex{T}."""
struct CFWork{T<:AbstractFloat}
    spec::CFSpec
    recipes::Vector{RowRecipe{Complex{T}}}  # rows then extra
    D::Int
    Tco::Array{Complex{T},3}     # (D+1, D+1, N): Taylor coefficients T_j(a,b)
    A::Matrix{Complex{T}}        # N × N reference matrix (rows × particles)
    B::Matrix{Complex{T}}        # nextra × N
    upow::Matrix{Complex{T}}     # (maxpow+1) × N powers of u
    vpow::Matrix{Complex{T}}
end

function CFWork(::Type{T}, spec::CFSpec) where {T}
    orbs = vcat(spec.rows, spec.extra)
    recipes = map(orbs) do (k, tm)
        r = row_recipe(Complex{T}, spec, k, tm)
        sc = exp(BigFloat(row_scale(spec, k)))
        RowRecipe{Complex{T}}([(Complex{T}(c * sc), up, vp, a, b) for (c, up, vp, a, b) in r.terms])
    end
    D = max_order(spec)
    maxpow = maximum(max(t[2], t[3]) for r in recipes for t in r.terms; init=0)
    N = spec.N
    CFWork{T}(spec, recipes, D, zeros(Complex{T}, D + 1, D + 1, N), zeros(Complex{T}, N, N),
              zeros(Complex{T}, length(spec.extra), N), zeros(Complex{T}, maxpow + 1, N),
              zeros(Complex{T}, maxpow + 1, N))
end
CFWork(spec::CFSpec) = CFWork(Float64, spec)

"Fill W.Tco[:,:,j] with Taylor coefficients of Π_{l≠j}(1+εX_l+ηY_l)^p up to total degree D."
function taylor!(W::CFWork{T}, u::AbstractVector, v::AbstractVector, j::Int) where {T}
    D = W.D; P = view(W.Tco, :, :, j)
    fill!(P, zero(Complex{T}))
    P[1, 1] = one(Complex{T})
    N = length(u); p = W.spec.p
    uj = u[j]; vj = v[j]
    deg = 0
    @inbounds for l in 1:N
        l == j && continue
        d = uj * v[l] - u[l] * vj
        X = v[l] / d; Y = -u[l] / d
        for _ in 1:p
            deg = min(deg + 1, D)
            # multiply in place by (1 + εX + ηY): new(a,b) = old(a,b) + X old(a-1,b) + Y old(a,b-1)
            for tot in deg:-1:1, a in 0:tot
                b = tot - a
                acc = P[a+1, b+1]
                a > 0 && (acc += X * P[a, b+1])
                b > 0 && (acc += Y * P[a+1, b])
                P[a+1, b+1] = acc
            end
        end
    end
    P
end

"Matrix element of orbital recipe r for particle j (Jastrow factor J_j^p removed)."
@inline function element(W::CFWork, r::RowRecipe, j)
    acc = zero(eltype(W.A))
    @inbounds for (c, up, vp, a, b) in r.terms
        acc += c * W.upow[up+1, j] * W.vpow[vp+1, j] * W.Tco[a+1, b+1, j]
    end
    acc
end

"""Evaluate all matrices at configuration (u, v). Fills W.A (rows × particles) and W.B (extra rows).
Returns log|Π_j J_j^p| = 2p Σ_{i<j} log|d_ij| ... computed separately by `logjastrow`."""
function fill_matrices!(W::CFWork{T}, u::AbstractVector, v::AbstractVector) where {T}
    N = W.spec.N
    @inbounds for j in 1:N
        taylor!(W, u, v, j)
        W.upow[1, j] = 1; W.vpow[1, j] = 1
        for e in 2:size(W.upow, 1)
            W.upow[e, j] = W.upow[e-1, j] * u[j]
            W.vpow[e, j] = W.vpow[e-1, j] * v[j]
        end
    end
    nr = length(W.spec.rows)
    @inbounds for j in 1:N
        for i in 1:nr
            W.A[i, j] = element(W, W.recipes[i], j)
        end
        for i in 1:length(W.spec.extra)
            W.B[i, j] = element(W, W.recipes[nr+i], j)
        end
    end
    W
end

"2p Σ_{i<j} log|u_i v_j - u_j v_i| (log modulus of Π_j J_j^p)."
function logjastrow(u, v, p)
    s = 0.0
    N = length(u)
    @inbounds for i in 1:N, j in i+1:N
        s += log(abs(u[i] * v[j] - u[j] * v[i]))
    end
    2p * s
end

"Holomorphic (complex) Jastrow factor Π_j J_j^p, for exact tests at small N."
function jastrow_complex(u, v, p)
    N = length(u)
    s = one(eltype(u))
    for j in 1:N, l in 1:N
        l == j && continue
        s *= (u[j] * v[l] - u[l] * v[j])^p
    end
    s
end

"""Complex value of the reference-determinant wavefunction (up to a constant), for small-N tests.
Works for arbitrary complex (u,v), not only spinors on the sphere (the wavefunction is a polynomial)."""
function psi_value(W::CFWork, u, v)
    fill_matrices!(W, u, v)
    det(W.A) * jastrow_complex(u, v, W.spec.p)
end

"""Log |Ψ| of the reference determinant (stable)."""
function logabs_psi(W::CFWork, u, v)
    fill_matrices!(W, u, v)
    F = lu(W.A; check=false)
    ld = issuccess(F) ? logabsdet(F)[1] : -Inf
    ld + logjastrow(u, v, W.spec.p)
end
