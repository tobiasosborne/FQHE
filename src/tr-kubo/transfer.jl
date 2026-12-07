# tr-kubo: transfer-matrix localisation length on a cylinder (MacKinnon–Kramer method).
#
# Cylinder: transfer along x (columns x = 1, 2, ...), transverse y = 1..M periodic. Gauge: θx = 0,
# θy[x,y] = 2π qsign Σ_{x'<x} φ[x',y] (phases_openx). Column equation (t = 1):
#   ψ_{x+1} = (H_x - E) ψ_x - ψ_{x-1},  (H_x)_{y+1,y} = -e^{iθy[x,y]}, diag V[x,y].
# The smallest positive Lyapunov exponent γ_min of the product of transfer matrices gives the
# quasi-1D localisation length λ_M = 1/γ_min (units of a).

"""
    transfer_lambda(E, M, nsteps; φ, W=0, disorder=:box, ξ=0, qsign=-1, rng, northo=8, φfluct=nothing)

Localisation length λ_M(E) on a cylinder of circumference M and length `nsteps`, with uniform flux φ
per plaquette plus optional random flux and onsite disorder generated column by column:
- `disorder=:box`: V uniform in [-W/2, W/2]; `:gauss` with σ = W (white).
- `φfluct(rng, M)`: returns a length-M vector of plaquette flux deviations for one column.
- `φmap`: an nsteps × M matrix of plaquette flux deviations (e.g. a correlated random field).
Returns (λ, γ, δγ) with δγ the standard error of γ from block averages.
"""
function transfer_lambda(E, M, nsteps; φ, W = 0.0, disorder = :box, qsign = -1,
                         rng = Random.default_rng(), northo = 8, φfluct = nothing, nblocks = 20,
                         Vcol = nothing, φmap = nothing)
    Q = Matrix{ComplexF64}(undef, 2M, M)
    Q .= Matrix(qr(randn(rng, ComplexF64, 2M, M)).Q)[:, 1:M]
    ψ = Q[1:M, :]; ψm = Q[M+1:2M, :]
    θ = zeros(M)                 # current column's y-bond phases
    logsum = zeros(M)
    blocklen = max(northo, northo * (nsteps ÷ (nblocks * northo)))
    lastblock = 0
    blockγ = Float64[]
    blockstart = zeros(M)
    newψ = similar(ψ)
    V = zeros(M)
    c1 = zeros(ComplexF64, M); c2 = zeros(ComplexF64, M); d = zeros(M)
    for x in 1:nsteps
        if Vcol === nothing
            if disorder == :box
                V .= W .* (rand(rng, M) .- 0.5)
            else
                V .= W .* randn(rng, M)
            end
        else
            Vcol(V, rng, x)
        end
        # newψ = (H_x - E) ψ - ψm, H_x with y-bond phases θ (bond y → y+1 has phase θ[y])
        @inbounds for y in 1:M
            c1[y] = cis(θ[y == 1 ? M : y - 1]); c2[y] = cis(-θ[y]); d[y] = V[y] - E
        end
        @inbounds for j in 1:M
            for y in 1:M
                yp = y == M ? 1 : y + 1
                ym = y == 1 ? M : y - 1
                # (Hψ)_y = -e^{iθ[ym]} ψ_{ym} - e^{-iθ[y]} ψ_{yp} + V_y ψ_y
                newψ[y, j] = -c1[y] * ψ[ym, j] - c2[y] * ψ[yp, j] + d[y] * ψ[y, j] - ψm[y, j]
            end
        end
        ψm, ψ, newψ = ψ, newψ, ψm
        # advance the gauge: θ_{x+1}[y] = θ_x[y] + 2π qsign φ[x,y]
        if φmap !== nothing                       # φmap[x, y]: plaquette flux deviations (nsteps × M)
            @views θ .+= 2π * qsign .* (φ .+ φmap[x, :])
        elseif φfluct === nothing
            θ .+= 2π * qsign * φ
        else
            θ .+= 2π * qsign .* (φ .+ φfluct(rng, M))
        end
        if x % northo == 0 || x == nsteps
            F = qr(vcat(ψ, ψm))
            Rd = abs.(diag(F.R))
            Qm = Matrix(F.Q)
            ψ .= Qm[1:M, :]; ψm .= Qm[M+1:2M, :]
            logsum .+= log.(Rd)
            if x - lastblock >= blocklen
                push!(blockγ, (logsum[M] - blockstart[M]) / (x - lastblock))
                blockstart .= logsum; lastblock = x
            end
        end
    end
    γ = logsum[M] / nsteps      # QR keeps the ordering: last column = smallest exponent
    δγ = length(blockγ) > 2 ? std_err(blockγ) : NaN
    1 / γ, γ, δγ
end

# The M exponents of the propagated subspace are the M largest (positive) ones; the smallest of
# them is γ_min.
std_err(v) = sqrt(sum(abs2, v .- sum(v) / length(v)) / (length(v) - 1) / length(v))
