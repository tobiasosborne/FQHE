# Incompressible-region statistics and percolation on the periodic grid.

"""
    incompressible_mask(ef0, res, νf; margin=0.0)

Cells whose local electrochemical potential w_i = λ − u_i lies inside the T=0 gap interval
[μL, μR] of the jump at νf of the (T=0) energy function `ef0`, shrunk by `margin` on each side.
At T = 0 this is exactly the set of cells pinned at νf (solver output). At T > 0 it is the set where
the T=0 map would pin; under H5 the local compressibility there is ≤ (gap-scale)·exp(−margin/kT).
"""
function incompressible_mask(ef0::EnergyFunction, r::ScreeningResult, νf::Float64; margin=0.0)
    k = findfirst(==(νf), ef0.ν)
    k === nothing && error("νf = $νf is not a breakpoint of the T=0 energy function")
    lo = ef0.μL[k] + margin; hi = ef0.μR[k] - margin
    w = r.λ .- r.u
    (lo .<= w) .& (w .<= hi)
end

"Cells exactly pinned at νf (|ν−νf| ≤ tol)."
pinned_mask(r::ScreeningResult, νf; tol=1e-12) = abs.(r.ν .- νf) .<= tol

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
    incompressible_stats(ef0, r; mingap, margin)

For every jump (incompressible filling) of the T=0 energy function: area fraction of the
incompressible region, percolation (wrapping) of it and of its complement.
"""
function incompressible_stats(ef0::EnergyFunction, r::ScreeningResult; mingap=0.0, margin=0.0)
    out = []
    for J in jumps(ef0; mingap=mingap)
        m = incompressible_mask(ef0, r, J.ν; margin=margin)
        s = mask_stats(m); sc = mask_stats(.!m)
        push!(out, (νf=J.ν, gap=J.gap, area=s.area, nclusters=s.nclusters, largest=s.largest,
                    wraps_x=s.wraps_x, wraps_y=s.wraps_y,
                    complement_wraps_x=sc.wraps_x, complement_wraps_y=sc.wraps_y))
    end
    out
end
