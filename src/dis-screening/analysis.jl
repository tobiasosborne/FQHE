# Incompressible-region AREA outputs on the periodic grid.
#
# Plain area statistics only. Connectivity / wrapping / clusters of the incompressible set are NOT
# computed here (advisor ruling, dis-screening-2): they belong to node th-spanning (diagnostic).
# Transport (tr-local) uses the filling map ν(r), never these masks.

"""
    incompressible_mask(ef0, r, νf; criterion=:filling, tol=nothing, margin=0.0)

Two declared criteria:

- `:filling` (the T = 0 criterion; th-screening ⟨2⟩3 "use the solved density to measure pinned
  area"): cells with |ν_i − νf| ≤ tol. Default tol = r.dist_bound (the certified bound on the
  distance to the exact minimiser; cells closer than this to νf cannot be resolved). Use
  `pinned_mask(r, νf; tol=0)` for exactly pinned prox output.
- `:chemical` (the declared FINITE-temperature convention): cells whose w_i = λ − u_i lies in the
  T=0 jump interval [μL + margin, μR − margin] of `ef0` at νf. At T = 0 this is NOT the pinned set:
  at an endpoint of the interval an adjacent flat compressible branch shares the slope, so unpinned
  cells can be marked (review round 1, issue 2). Under H5 the local compressibility inside the
  shrunk interval is ≤ (jump scale)·exp(−margin/kT); margin = 0 is not a measure of
  incompressibility at T > 0.
"""
function incompressible_mask(ef0::EnergyFunction, r::ScreeningResult, νf::Float64;
                             criterion::Symbol=:filling, tol=nothing, margin=0.0)
    if criterion === :filling
        τ = tol === nothing ? r.dist_bound : Float64(tol)
        return abs.(r.ν .- νf) .<= τ
    elseif criterion === :chemical
        margin >= 0 || error("margin must be ≥ 0")
        k = findfirst(==(νf), ef0.ν)
        k === nothing && error("νf = $νf is not a breakpoint of the T=0 energy function")
        lo = ef0.μL[k] + margin; hi = ef0.μR[k] - margin
        w = r.λ .- r.u
        return (lo .<= w) .& (w .<= hi)
    end
    error("criterion must be :filling or :chemical")
end

"Cells pinned at νf to within tol (|ν−νf| ≤ tol; tol = 0 is exact prox pinning)."
pinned_mask(r::ScreeningResult, νf; tol=0.0) = abs.(r.ν .- νf) .<= tol

"""
    incompressible_stats(ef0, r; fillings=nothing, mingap=0.0, criterion=:filling, tol=nothing, margin=0.0)

One row per filling νf: either every jump of the T=0 energy function `ef0` with Δ_μ > mingap
(fillings = nothing), or the given list `fillings` (then a filling with no jump in `ef0` gives a row
with jump = 0 and NaN area: an explicit "absent" row, never an omitted one). Row fields:
`νf, jump, present, area, area_exact`.

- `area`: area fraction of the mask of `incompressible_mask` (criterion declared by the caller). For the
  default `:filling` criterion with tol = r.dist_bound this is the fraction of cells within the
  certified distance of νf: a SUPERSET (conditional on dist_bound) of the cells of the exact
  minimiser that are pinned at νf, not an estimate of the pinned area.
- `area_exact`: fraction of cells whose computed output equals νf exactly. It is the prox output, so a
  cell rounded onto the cusp counts although the exact minimiser may lie within dist_bound of νf (an
  input at ν̄ = nextfloat(νf) rounds the whole output onto the cusp); treat it as a lower-style count
  of exactly pinned cells only up to that rounding.
No cluster, wrapping or connectivity statistic is produced (th-spanning).
"""
function incompressible_stats(ef0::EnergyFunction, r::ScreeningResult; fillings=nothing, mingap=0.0,
                              criterion::Symbol=:filling, tol=nothing, margin=0.0)
    out = []
    Js = fillings === nothing ? jumps(ef0; mingap=mingap) : [jump_at(ef0, Float64(f)) for f in fillings]
    for J in Js
        if !(J.jump > mingap)
            push!(out, (νf=J.ν, jump=J.jump, present=false, area=NaN, area_exact=NaN))
            continue
        end
        m = incompressible_mask(ef0, r, J.ν; criterion=criterion, tol=tol, margin=margin)
        push!(out, (νf=J.ν, jump=J.jump, present=true, area=count(m) / length(m),
                    area_exact=count(pinned_mask(r, J.ν)) / length(r.ν)))
    end
    out
end
