"""
    ThSpanning

Node th-spanning (DIAGNOSTIC ONLY; nothing in the pipeline depends on it): connectivity of the
pinned (incompressible) set of a dis-screening solution on the periodic grid, with DECLARED
adjacency (4- or 8-neighbour), and wrapping (winding) detection on the torus.
See nodes/th-spanning.md.
"""
module ThSpanning

export clusters, wrap_stats, crosses_open, nbrs

"Neighbour offsets for adjacency 4 (von Neumann) or 8 (Moore)."
function nbrs(adj::Int)
    adj == 4 && return ((1, 0), (-1, 0), (0, 1), (0, -1))
    adj == 8 && return ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1))
    error("adjacency must be 4 or 8")
end

"""
    clusters(mask; adj=4) -> (labels, sizes, wraps)

Clusters of `true` cells on the periodic Nx×Ny grid (a discrete torus) under adjacency `adj`.
Each cluster is grown from a seed while carrying unwrapped integer coordinates (X, Y) along the
spanning tree; a non-tree edge to an already-labelled site whose stored unwrapped coordinates
differ from the ones reached along the edge closes a loop with non-zero winding. Its winding
vector is (ΔX/Nx, ΔY/Ny) ∈ ℤ²; wraps[c] = (wx, wy) records whether some loop of cluster c has a
non-zero x / y winding component. (A cluster wraps in x iff it contains a closed lattice path
with non-zero x-winding; detection by tree + non-tree edges is complete because every cycle
of the cluster graph is a sum of fundamental cycles, and winding is additive.)
Grids with N = 1 or 2 along an axis are refused (neighbour offsets ±1 coincide or self-loop).
"""
function clusters(mask::AbstractMatrix{Bool}; adj::Int=4)
    Nx, Ny = size(mask)
    (Nx >= 3 && Ny >= 3) || error("grid must be at least 3×3")
    nb = nbrs(adj)
    lab = zeros(Int, Nx, Ny); ux = zeros(Int, Nx, Ny); uy = zeros(Int, Nx, Ny)
    sizes = Int[]; wraps = Tuple{Bool,Bool}[]
    stack = Tuple{Int,Int}[]
    for j0 in 1:Ny, i0 in 1:Nx
        (mask[i0, j0] && lab[i0, j0] == 0) || continue
        c = length(sizes) + 1
        lab[i0, j0] = c; ux[i0, j0] = i0; uy[i0, j0] = j0
        push!(stack, (i0, j0))
        wx = false; wy = false; sz = 0
        while !isempty(stack)
            i, j = pop!(stack); sz += 1
            for (di, dj) in nb
                ii = mod1(i + di, Nx); jj = mod1(j + dj, Ny)
                @inbounds mask[ii, jj] || continue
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
        push!(sizes, sz); push!(wraps, (wx, wy))
    end
    lab, sizes, wraps
end

"""
    wrap_stats(mask; adj=4)

Area fraction, number of clusters, largest-cluster fraction, and wrapping indicators of the set:
wraps_x / wraps_y (some cluster winds in x / y), wraps_any (x or y), wraps_both (one cluster or
several clusters together provide winding in x and in y).
"""
function wrap_stats(mask::AbstractMatrix{Bool}; adj::Int=4)
    N = length(mask)
    _, sizes, wraps = clusters(mask; adj=adj)
    wx = any(first.(wraps)); wy = any(last.(wraps))
    (area=count(mask) / N, nclusters=length(sizes),
     largest=isempty(sizes) ? 0.0 : maximum(sizes) / N,
     wraps_x=wx, wraps_y=wy, wraps_any=wx | wy, wraps_both=wx & wy)
end

"""
    crosses_open(mask; adj=4, dir=:x)

Open (non-periodic) rectangle crossing: does a path of `true` cells under adjacency `adj` connect
the first row/column to the last one in direction `dir` (:x connects i = 1 to i = Nx)?
Used for the exact matching-lattice duality test (4-crossing of A in x ⇔ no 8-crossing of the
complement in y).
"""
function crosses_open(mask::AbstractMatrix{Bool}; adj::Int=4, dir::Symbol=:x)
    Nx, Ny = size(mask)
    nb = nbrs(adj)
    seen = falses(Nx, Ny); stack = Tuple{Int,Int}[]
    if dir == :x
        for j in 1:Ny; mask[1, j] && (seen[1, j] = true; push!(stack, (1, j))); end
    else
        for i in 1:Nx; mask[i, 1] && (seen[i, 1] = true; push!(stack, (i, 1))); end
    end
    while !isempty(stack)
        i, j = pop!(stack)
        (dir == :x ? i == Nx : j == Ny) && return true
        for (di, dj) in nb
            ii = i + di; jj = j + dj
            (1 <= ii <= Nx && 1 <= jj <= Ny) || continue
            (mask[ii, jj] && !seen[ii, jj]) || continue
            seen[ii, jj] = true; push!(stack, (ii, jj))
        end
    end
    false
end

end
