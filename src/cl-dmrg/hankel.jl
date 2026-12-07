# hankel.jl — sum-of-exponentials (state-space) compression of a coefficient sequence
#
# Given c_1..c_M, find (A, B, C) with c_k ≈ C A^{k-1} B (A Λ×Λ) by the eigensystem realisation
# algorithm (Kung 1978; the single-channel case of the block-Hankel method used by Zaletel et al.
# 2015, refs/zaletel-2015-infinite-cylinder-1410.3861, Sec. II.A.2 and Eq. (2)).
# Hankel matrix H_ij = c_{i+j-1}; SVD H = U Σ Vᵀ truncated to Λ; O = U√Σ, Γ = √Σ Vᵀ;
# C = O[1,:], B = Γ[:,1], A = O[1:end-1,:]⁺ O[2:end,:].

using LinearAlgebra

struct ExpFit
    A::Matrix{Float64}
    B::Vector{Float64}
    C::Vector{Float64}
    maxerr::Float64      # max_k |c_k − C A^{k-1} B| over the fitted window (and a tail window)
    rho::Float64         # spectral radius of A
end

realise(f::ExpFit, k::Integer) = dot(f.C, (f.A^(k - 1)) * f.B)
realise(f::ExpFit, K::Integer, ::Val{:all}) = begin
    v = copy(f.B); out = zeros(K)
    for k in 1:K
        out[k] = dot(f.C, v); v = f.A * v
    end
    out
end

"""
    expfit(c; tol=1e-10, Λmax=60, tail=length(c))

Fit the sequence `c` (c[k], k = 1..M; values beyond M are taken as zero) by the smallest Λ whose
realisation error max_k |c_k − ĉ_k| over k = 1..M+tail is ≤ tol. Returns an ExpFit; if no Λ ≤ Λmax
reaches tol, returns the best one found (check `maxerr`).
"""
function expfit(c::AbstractVector{<:Real}; tol=1e-10, Λmax=60, tail=length(c))
    M = length(c)
    M == 0 && return ExpFit(zeros(0, 0), Float64[], Float64[], 0.0, 0.0)
    cext = vcat(Float64.(c), zeros(max(tail, 8)))
    Mt = length(cext)
    r = (Mt + 1) ÷ 2
    Hk = [cext[i+j-1] for i in 1:r, j in 1:(Mt+1-r)]
    F = svd(Hk)
    best = nothing
    for Λ in 1:min(Λmax, length(F.S))
        F.S[Λ] < 1e-15 * F.S[1] && break
        sq = sqrt.(F.S[1:Λ])
        O = F.U[:, 1:Λ] .* sq'
        Γ = sq .* F.Vt[1:Λ, :]
        A = pinv(O[1:end-1, :]) * O[2:end, :]
        B = Γ[:, 1]
        C = O[1, :]
        ρ = maximum(abs.(eigvals(A)))
        fit = ExpFit(A, B, C, 0.0, ρ)
        ĉ = realise(fit, Mt, Val(:all))
        err = maximum(abs.(ĉ .- cext))
        fit = ExpFit(A, B, C, err, ρ)
        if best === nothing || err < best.maxerr
            best = fit
        end
        (err <= tol && ρ < 1) && return fit
    end
    return best
end
