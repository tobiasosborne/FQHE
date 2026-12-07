# Incompressible-region statistics and connectivity on the periodic grid.
#
# DIAGNOSTIC ONLY (advisor ruling after th-screening round 2): connectivity / wrapping of the
# incompressible set is the subject of node th-spanning; nothing in the pipeline may depend on it.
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
    clusters(mask) -> (labels, sizes, wraps)

4-connected clusters of `true` cells on the periodic Nx×Ny grid. wraps[c] = (wx, wy): whether
cluster c winds around the torus in x / y (detected by reaching a site twice with different
unwrapped coordinates). A wrapping cluster is the torus analogue of a spanning (percolating) one.
"""
function clusters(mask::AbstractMatrix{Bool})
    Nx, Ny = size(mask)
    lab = zeros(Int, Nx, Ny); ux = zeros(Int, Nx, Ny); uy = zeros(Int, Nx, Ny)
    sizes = Int[]; wraps = Tuple{Bool,Bool}[]
    stack = Tuple{Int,Int}[]
    nb = ((1, 0), (-1, 0), (0, 1), (0, -1))
    for j0 in 1:Ny, i0 in 1:Nx
        (mask[i0, j0] && lab[i0, j0] == 0) || continue
        c = length(sizes) + 1
        push!(sizes, 0); push!(wraps, (false, false))
        lab[i0, j0] = c; ux[i0, j0] = i0; uy[i0, j0] = j0
        push!(stack, (i0, j0))
        wx = false; wy = false
        while !isempty(stack)
            i, j = pop!(stack); sizes[c] += 1
            for (di, dj) in nb
                (Nx == 1 && di != 0) && continue
                (Ny == 1 && dj != 0) && continue
                ii = mod1(i + di, Nx); jj = mod1(j + dj, Ny)
                mask[ii, jj] || continue
                X = ux[i, j] + di; Y = uy[i, j] + dj
                if lab[ii, jj] == 0
                    lab[ii, jj] = c; ux[ii, jj] = X; uy[ii, jj] = Y
                    push!(stack, (ii, jj))
                else
                    ux[ii, jj] != X && (wx = true)
                    uy[ii, jj] != Y && (wy = true)
                end
            end
        end
        wraps[c] = (wx, wy)
    end
    lab, sizes, wraps
end

"Summary of a mask: area fraction, cluster count, largest-cluster fraction, wrapping in x / y."
function mask_stats(mask::AbstractMatrix{Bool})
    N = length(mask)
    _, sizes, wraps = clusters(mask)
    (area=count(mask) / N, nclusters=length(sizes),
     largest=isempty(sizes) ? 0.0 : maximum(sizes) / N,
     wraps_x=any(first.(wraps)), wraps_y=any(last.(wraps)))
end

"""
    incompressible_stats(ef0, r; fillings=nothing, mingap=0.0, criterion=:filling, tol=nothing, margin=0.0)

One row per filling νf: either every jump of the T=0 energy function `ef0` with Δ_μ > mingap
(fillings = nothing), or the given list `fillings` (then a filling with no jump in `ef0` gives a row
with jump = 0 and NaN statistics: an explicit "absent" row, never an omitted one). Statistics:
area fraction, clusters, largest cluster, wrapping in x / y of the set and of its complement
(4-neighbour periodic adjacency; DIAGNOSTIC, see th-spanning). `area_exact` is the exactly pinned
fraction (|ν − νf| = 0) for comparison with the tolerance mask.
"""
function incompressible_stats(ef0::EnergyFunction, r::ScreeningResult; fillings=nothing, mingap=0.0,
                              criterion::Symbol=:filling, tol=nothing, margin=0.0)
    out = []
    Js = fillings === nothing ? jumps(ef0; mingap=mingap) : [jump_at(ef0, Float64(f)) for f in fillings]
    for J in Js
        if !(J.jump > mingap)
            push!(out, (νf=J.ν, jump=J.jump, present=false, area=NaN, area_exact=NaN, nclusters=-1,
                        largest=NaN, wraps_x=false, wraps_y=false, complement_wraps_x=false,
                        complement_wraps_y=false))
            continue
        end
        m = incompressible_mask(ef0, r, J.ν; criterion=criterion, tol=tol, margin=margin)
        s = mask_stats(m); sc = mask_stats(.!m)
        push!(out, (νf=J.ν, jump=J.jump, present=true, area=s.area,
                    area_exact=count(pinned_mask(r, J.ν)) / length(r.ν), nclusters=s.nclusters,
                    largest=s.largest, wraps_x=s.wraps_x, wraps_y=s.wraps_y,
                    complement_wraps_x=sc.wraps_x, complement_wraps_y=sc.wraps_y))
    end
    out
end
