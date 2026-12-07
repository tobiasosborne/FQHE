# Statistical analysis of MC bins and thermodynamic extrapolation.

using Statistics

"""Ratio estimates with jackknife errors over blocks.
`res` from run_chains; `f(wsum_total::Vector, wV_total::Array{2})` → scalar, where
wsum_total[k] = Σ weights of state k and wV_total[a,k] = Σ weight_k · E_a over the sample.
Blocks: consecutive bins of each chain are merged into `nblk_per_chain` blocks (contiguous in time)."""
function jackknife(res, f; nblk_per_chain=16)
    nb_tot = size(res.wsum, 2)
    nch = res.nchains
    nbc = nb_tot ÷ nch
    bs = max(1, nbc ÷ nblk_per_chain)
    nblk = nbc ÷ bs
    blocks_w = Vector{Vector{Float64}}(); blocks_V = Vector{Matrix{Float64}}()
    for c in 0:nch-1, b in 0:nblk-1
        cols = c * nbc + b * bs + 1 : c * nbc + (b + 1) * bs
        push!(blocks_w, vec(sum(res.wsum[:, cols]; dims=2)))
        push!(blocks_V, dropdims(sum(res.wV[:, :, cols]; dims=3); dims=3))
    end
    Wt = sum(blocks_w); Vt = sum(blocks_V)
    θ = f(Wt, Vt)
    M = length(blocks_w)
    θs = [f(Wt .- blocks_w[i], Vt .- blocks_V[i]) for i in 1:M]
    θbar = mean(θs)
    err = sqrt((M - 1) / M * sum((θs .- θbar) .^ 2))
    (value=M * θ - (M - 1) * θbar, naive=θ, error=err, nblocks=M, binsper=bs)
end

"""Blocking curve: jackknife error vs number of blocks per chain (16, 8, 4 ... ) — a plateau
indicates blocks longer than the autocorrelation time. Returns vector of (blocks_per_chain, error)."""
blocking_curve(res, f) = [(k, jackknife(res, f; nblk_per_chain=k).error) for k in (64, 32, 16, 8, 4) if size(res.wsum, 2) ÷ res.nchains >= k]

"Energy (total, E_C) of state k (1 = reference) with interaction a."
energy_fn(a, k) = (W, V) -> V[a, k] / W[k]
"Energy difference E_k - E_1 with interaction a."
gapfn(a, k) = (W, V) -> V[a, k] / W[k] - V[a, 1] / W[1]

"""Robust error: maximum of the jackknife errors over 16, 8 blocks per chain (conservative)."""
function estimate(res, f)
    j16 = jackknife(res, f; nblk_per_chain=16)
    j8 = jackknife(res, f; nblk_per_chain=8)
    (value=j16.value, error=max(j16.error, j8.error), err16=j16.error, err8=j8.error)
end

"""Weighted least-squares polynomial fit y = Σ_{i=0}^{deg} c_i x^i with errors σ.
Returns (intercept, its error, χ²/dof, coefficients). The intercept error is scaled by
sqrt(χ²/dof) when that exceeds 1."""
function polyfit_w(x, y, σ, deg)
    X = hcat([x .^ i for i in 0:deg]...)
    Wt = Diagonal(1 ./ σ .^ 2)
    C = inv(Symmetric(X' * Wt * X))
    c = C * (X' * Wt * y)
    r = (y .- X * c) ./ σ
    dof = length(x) - deg - 1
    chi2 = dof > 0 ? sum(r .^ 2) / dof : NaN
    s = (dof > 0 && chi2 > 1) ? sqrt(chi2) : 1.0
    (intercept=c[1], error=sqrt(C[1, 1]) * s, chi2dof=chi2, coef=c)
end

"""Thermodynamic extrapolation in x = 1/N: linear and quadratic fits; the quoted value is the
quadratic fit (if ≥ 4 points, else linear), its error combined in quadrature with |quad − lin|
as a systematic (extrapolation) error."""
function extrapolate(Ns, y, σ; minN=0)
    sel = Ns .>= minN
    x = 1 ./ Ns[sel]; yy = y[sel]; ss = σ[sel]
    lin = polyfit_w(x, yy, ss, 1)
    if count(sel) >= 4
        quad = polyfit_w(x, yy, ss, 2)
        sys = abs(quad.intercept - lin.intercept)
        return (value=quad.intercept, stat=quad.error, sys=sys, error=hypot(quad.error, sys),
                lin=lin, quad=quad, npts=count(sel))
    else
        return (value=lin.intercept, stat=lin.error, sys=NaN, error=lin.error, lin=lin, quad=nothing,
                npts=count(sel))
    end
end
