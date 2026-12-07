# Energy function of the clean electron liquid at fixed B, as a function of filling ν.
#
# Representation: μ(ν) = ∂F/∂ν is piecewise linear between breakpoints ν[1] < … < ν[K+1],
# with left/right limits μL[k] ≤ μR[k] at each breakpoint (a jump μR−μL > 0 is a cusp of F,
# i.e. an incompressible filling with charge gap μR−μL). Box ends: μL[1] = −Inf, μR[end] = +Inf
# (ν is confined to [ν[1], ν[K+1]]: the normal cone of the box).
#
# Units: μ in the solver's energy unit (E_C unless stated); ν dimensionless.
# F(ν) = ∫ μ dν is the energy per flux quantum (energy per area = F/(2π ℓ_B²)).

struct EnergyFunction
    ν::Vector{Float64}
    μL::Vector{Float64}
    μR::Vector{Float64}
    label::String          # provenance; synthetic inputs must say SYNTHETIC
end

nseg(ef::EnergyFunction) = length(ef.ν) - 1
slope(ef::EnergyFunction, k::Int) = (ef.μL[k+1] - ef.μR[k]) / (ef.ν[k+1] - ef.ν[k])

"""
    EnergyFunction(νs, μs; label)

Build from a table of (ν, μ) rows sorted by ν. A ν that appears twice in a row marks a jump: the
first μ is the left limit, the second the right limit. Requires strictly increasing distinct ν and
non-negative jumps (a negative jump makes the functional non-convex; refused).
"""
function EnergyFunction(νs::AbstractVector, μs::AbstractVector; label::AbstractString="unlabelled")
    length(νs) == length(μs) || error("ν and μ tables differ in length")
    ν = Float64[]; μL = Float64[]; μR = Float64[]
    i = 1
    while i <= length(νs)
        v = Float64(νs[i])
        if i < length(νs) && νs[i+1] == νs[i]
            (i + 2 <= length(νs) && νs[i+2] == νs[i]) && error("ν = $v appears more than twice")
            push!(ν, v); push!(μL, μs[i]); push!(μR, μs[i+1]); i += 2
        else
            push!(ν, v); push!(μL, μs[i]); push!(μR, μs[i]); i += 1
        end
    end
    all(diff(ν) .> 0) || error("ν breakpoints must be strictly increasing")
    for k in eachindex(ν)
        μR[k] - μL[k] >= -1e-14 * max(1, abs(μL[k])) ||
            error("negative jump of μ at ν = $(ν[k]): non-convex energy function refused")
    end
    μL[1] = -Inf; μR[end] = Inf
    EnergyFunction(ν, μL, μR, String(label))
end

"Maximal negative slope dμ/dν (≥ 0); 0 for a convex F."
weak_convexity(ef::EnergyFunction) = max(0.0, maximum(-slope(ef, k) for k in 1:nseg(ef)))

"Jumps (incompressible fillings) as a vector of (ν, μL, μR, gap), excluding the box ends."
function jumps(ef::EnergyFunction; mingap=0.0)
    out = NamedTuple{(:ν, :μL, :μR, :gap),NTuple{4,Float64}}[]
    for k in 2:length(ef.ν)-1
        g = ef.μR[k] - ef.μL[k]
        g > mingap && push!(out, (ν=ef.ν[k], μL=ef.μL[k], μR=ef.μR[k], gap=g))
    end
    out
end

"Subdifferential [lo, hi] of F at ν (exact breakpoint ⇒ the jump interval)."
function subdiff(ef::EnergyFunction, v::Float64)
    ν = ef.ν
    (v < ν[1] || v > ν[end]) && return (NaN, NaN)
    k = searchsortedlast(ν, v)
    if ν[k] == v
        return (ef.μL[k], ef.μR[k])
    end
    m = ef.μR[k] + slope(ef, k) * (v - ν[k])
    return (m, m)
end

"μ at ν (midpoint of the subdifferential; finite at the box ends by one-sided limit)."
function mu(ef::EnergyFunction, v::Float64)
    lo, hi = subdiff(ef, v)
    isinf(lo) && return hi
    isinf(hi) && return lo
    (lo + hi) / 2
end

"Primitive F(ν) = ∫_{ν[1]}^{ν} μ dν' (piecewise quadratic)."
function Fprim(ef::EnergyFunction, v::Float64)
    ν = ef.ν; acc = 0.0
    for k in 1:nseg(ef)
        a = ν[k]; b = min(ν[k+1], v)
        b <= a && break
        s = slope(ef, k)
        acc += ef.μR[k] * (b - a) + 0.5 * s * (b - a)^2
    end
    acc
end

"Return a new energy function with μ shifted by +Δ for ν > νf (a synthetic jump of size Δ at νf)."
function add_jump(ef::EnergyFunction, νf::Float64, Δ::Float64; label=ef.label)
    Δ >= 0 || error("jump must be ≥ 0")
    ef.ν[1] < νf < ef.ν[end] || error("jump outside table")
    rows_ν = Float64[]; rows_μ = Float64[]
    inserted = false
    for k in eachindex(ef.ν)
        v = ef.ν[k]
        if !inserted && νf < v
            # insert the jump inside segment k-1
            m = ef.μR[k-1] + slope(ef, k - 1) * (νf - ef.ν[k-1])
            push!(rows_ν, νf, νf); push!(rows_μ, m, m + Δ); inserted = true
        end
        sh = (v > νf) ? Δ : 0.0
        if v == νf
            push!(rows_ν, v, v); push!(rows_μ, ef.μL[k], ef.μR[k] + Δ); inserted = true
        else
            lo = isinf(ef.μL[k]) ? ef.μR[k] : ef.μL[k]
            hi = isinf(ef.μR[k]) ? ef.μL[k] : ef.μR[k]
            if lo == hi
                push!(rows_ν, v); push!(rows_μ, lo + sh)
            else
                push!(rows_ν, v, v); push!(rows_μ, lo + sh, hi + sh)
            end
        end
    end
    EnergyFunction(rows_ν, rows_μ; label=label)
end

# ---------------------------------------------------------------------------------------------
# T = 0 density map n0(w): the filling at local electrochemical potential w, i.e. the inverse of
# μ(ν) (a monotone staircase-with-ramps). Stored as a sum of ramps and steps in w:
#   n0(w) = ν[1] + Σ_j r_j (w - w_j)_+ + Σ_j h_j θ(w - w_j).
# Requires a convex F (μ nondecreasing).
function n0_pieces(ef::EnergyFunction)
    weak_convexity(ef) == 0 || error("thermal smoothing needs a nondecreasing μ(ν)")
    rw = Float64[]; rc = Float64[]; sw = Float64[]; sh = Float64[]
    for k in 1:nseg(ef)
        dν = ef.ν[k+1] - ef.ν[k]
        a = ef.μR[k]; b = ef.μL[k+1]
        if b > a
            push!(rw, a, b); push!(rc, dν / (b - a), -dν / (b - a))
        else
            push!(sw, a); push!(sh, dν)
        end
    end
    (rw=rw, rc=rc, sw=sw, sh=sh)
end

softplus(x) = x > 30 ? x + log1p(exp(-x)) : log1p(exp(x))
logistic(x) = x >= 0 ? 1 / (1 + exp(-x)) : exp(x) / (1 + exp(x))

"n0(w) at T = 0 (right-continuous at steps)."
function n0(ef::EnergyFunction, w::Float64)
    p = n0_pieces(ef); n = ef.ν[1]
    for j in eachindex(p.rw); n += p.rc[j] * max(w - p.rw[j], 0.0); end
    for j in eachindex(p.sw); n += w >= p.sw[j] ? p.sh[j] : 0.0; end
    n
end

"""
    nT(ef, w, kT)

Thermally smoothed density map n_T(w) = ∫ n0(w+s) k_T(s) ds with the Fermi kernel
k_T(s) = (4kT)⁻¹ sech²(s/2kT) — exact for independent particles with the T=0 density of states
dn0/dw ("rigid effective DOS", hypothesis H5 in nodes/dis-screening.md). Closed form:
ramps → kT·softplus, steps → logistic.
"""
function nT(p, ν1::Float64, w::Float64, kT::Float64)
    n = ν1
    @inbounds for j in eachindex(p.rw)
        x = (w - p.rw[j]) / kT
        n += p.rc[j] * kT * softplus(x)
    end
    @inbounds for j in eachindex(p.sw)
        n += p.sh[j] * logistic((w - p.sw[j]) / kT)
    end
    n
end
nT(ef::EnergyFunction, w::Float64, kT::Float64) = nT(n0_pieces(ef), ef.ν[1], w, kT)

"""
    thermal_smooth(ef, kT; pts_per_kT=48, margin=40)

The T>0 energy function under H5: tabulate μ_T(ν) = n_T⁻¹(ν) on a fine w-grid and return it as a
(jump-free) EnergyFunction. Interpolation error is O((kT/pts_per_kT)² μ'') in μ.
"""
function thermal_smooth(ef::EnergyFunction, kT::Float64; pts_per_kT=48, margin=40.0, maxpts=2_000_000)
    kT > 0 || error("kT must be > 0")
    p = n0_pieces(ef)
    corners = sort(vcat(p.rw, p.sw))
    wlo = corners[1] - margin * kT; whi = corners[end] + margin * kT
    # adaptive grid: fine (kT/pts) within margin·kT of any corner, coarser elsewhere
    ws = Float64[]
    h = kT / pts_per_kT
    w = wlo
    while w < whi
        push!(ws, w)
        d = minimum(abs(w - c) for c in corners)
        w += d < margin * kT ? h : max(h, 0.05 * (d - margin * kT) + h)
        length(ws) > maxpts && error("thermal_smooth: too many points; raise kT or lower pts_per_kT")
    end
    push!(ws, whi)
    νs = Float64[]; μs = Float64[]
    for w in ws
        n = nT(p, ef.ν[1], w, kT)
        if isempty(νs) || n > νs[end] + 1e-13 * max(1.0, abs(n))
            push!(νs, n); push!(μs, w)
        end
    end
    EnergyFunction(νs, μs; label=ef.label * " | thermally smoothed (H5) kT=$(kT)")
end

# ---------------------------------------------------------------------------------------------
# Construction helpers

"""
    ef_from_dos_boxes(levels, widths, degeneracies; νmin=0, νmax=sum(degeneracies), label)

T=0 μ(ν) for independent levels with box-shaped (flat-top) density of states: level j holds
filling deg_j spread uniformly over energies [E_j − W_j/2, E_j + W_j/2]. Overlapping boxes add.
Gaps between boxes become jumps of μ. Returns an EnergyFunction on [0, Σ deg].
"""
function ef_from_dos_boxes(E::AbstractVector, W::AbstractVector, deg::AbstractVector; label)
    all(W .> 0) || error("box widths must be > 0")
    corners = sort(unique(vcat(E .- W ./ 2, E .+ W ./ 2)))
    n(w) = sum(deg[j] * clamp((w - (E[j] - W[j] / 2)) / W[j], 0, 1) for j in eachindex(E))
    νs = Float64[]; μs = Float64[]
    for c in corners
        v = n(c)
        if !isempty(νs) && abs(v - νs[end]) < 1e-12
            # plateau: keep left end of the plateau as left limit, this corner as right limit
            if length(νs) >= 2 && νs[end-1] == νs[end]
                μs[end] = c
            else
                push!(νs, νs[end]); push!(μs, c)
            end
        else
            push!(νs, v); push!(μs, c)
        end
    end
    νs[1] = 0.0
    EnergyFunction(νs, μs; label=label)
end

"""
    load_energy_function(path)

Read a μ(ν) table: CSV with header line `nu,mu` and optional `#` comment lines; a repeated ν marks a
jump (left limit first). Comment line `# mu_unit = "..."` and `# label = "..."` are recorded.
This is the interface for node cl-gaps (format to be reconciled when it delivers).
"""
function load_energy_function(path::AbstractString)
    νs = Float64[]; μs = Float64[]; unit = "unspecified"; label = "file:" * path
    for line in eachline(path)
        s = strip(line)
        isempty(s) && continue
        if startswith(s, "#")
            m = match(r"#\s*mu_unit\s*=\s*\"?([^\"]*)\"?", s); m !== nothing && (unit = m[1])
            m = match(r"#\s*label\s*=\s*\"?([^\"]*)\"?", s); m !== nothing && (label *= " | " * m[1])
            continue
        end
        startswith(lowercase(s), "nu") && continue
        a, b = split(s, ',')[1:2]
        push!(νs, parse(Float64, a)); push!(μs, parse(Float64, b))
    end
    EnergyFunction(νs, μs; label=label * " | mu_unit=" * unit), unit
end

function write_energy_function(path::AbstractString, ef::EnergyFunction; mu_unit="E_C")
    open(path, "w") do io
        println(io, "# mu_unit = \"$mu_unit\"")
        println(io, "# label = \"$(ef.label)\"")
        println(io, "nu,mu")
        for k in eachindex(ef.ν)
            lo = isinf(ef.μL[k]) ? ef.μR[k] : ef.μL[k]
            hi = isinf(ef.μR[k]) ? ef.μL[k] : ef.μR[k]
            println(io, ef.ν[k], ",", lo)
            hi != lo && println(io, ef.ν[k], ",", hi)
        end
    end
end
