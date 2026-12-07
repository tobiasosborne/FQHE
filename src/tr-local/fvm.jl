"""
    fvm.jl

Conservative vertex-centred finite-volume (dual control-volume) discretisation of the
planar stationary magnetotransport equation

    -div(T(r) * grad u) = 0

for piecewise-constant 2×2 local tensors `T = [txx txy; tyx tyy]` on an `Nx × Ny` Cartesian
cell grid. Decompose `T` cell-wise into:
  - diagonal symmetric part: `txx, tyy >= 0`
  - antisymmetric (Hall) part: `tA = 0.5 * (txy - tyx)`
  - off-diagonal symmetric part: `tS = 0.5 * (txy + tyx)` (zero for isotropic Hall media)

Integrating the antisymmetric flux `j^A = -tA * grad^perp u` over the dual control volume
around every grid node `u` gives exact pairwise cancellation of cell-centre potentials around
each closed dual loop, leaving strictly conservative edge-chiral conductances

    c_{u->v} = tA_L - tA_R,

where `L` and `R` are the cells to the left and right of directed edge `u -> v` (and `0` for
vacuum outside insulating boundaries). Consequently:
  1. On constant-`tA` plateaus, `c_{u->v} == 0` identically (no roundoff pollution).
  2. At every node `u`, `sum_{v} c_{u->v} == 0` identically (shift invariance `u -> u + const`).
  3. Combining symmetric edge conductance `g_e` with chiral conductance `c_e` via
     Scharfetter–Gummel (exponential fitting, `scheme = :sg`):

         I_{u->v} = g_e * B(-c_e / g_e) * u_u  -  g_e * B(+c_e / g_e) * u_v,
         B(x) = x / (exp(x) - 1),

     yields:
       - exact local conservation `I_{v->u} = -I_{u->v}`,
       - an M-matrix sign pattern (non-positive off-diagonals, zero row sum) for isotropic
         media (`tS == 0`), guaranteeing a discrete maximum principle and zero checkerboard
         oscillations at arbitrarily large Hall angle (`|tA| / txx -> Inf`, even `txx == 0`)
         on every *connected dissipative* sub-block; in degenerate limits (whole regions
         with `txx == tyy == 0`, vacuum, isolated chiral loops) rows can be identically
         zero and the unconstrained matrix is singular — those cases are handled (or
         rejected) by `harmonic_fill_zero_rows` and the solvers, not by this claim,
       - second-order accuracy `O(h^2)` for *smooth, resolved* coefficients in the regime
         `|c_e| / g_e << 1` since `B(x) = 1 - x/2 + x^2/12 + O(x^4)`; at sharp material
         interfaces the effective-tensor error is generally only `O(h)` (interface layer),
       - exact nodal reproduction of 1D exponential boundary layers (`-r u'' - g u' = 0`),
       - smooth reduction to the chiral edge-state network (`I_{u->v} = max(c_e,0) u_u + min(c_e,0) u_v`)
         as `g_e -> 0^+`.

`scheme = :central` (`I_{u->v} = g_e (u_u - u_v) + 0.5 c_e (u_u + u_v)`) is also provided
for low-Péclet checks and for direct comparison showing high-Péclet sawtooth instability.
"""

"""
    bernoulli(x::Float64) -> Float64

Overflow- and cancellation-safe Bernoulli function `B(x) = x / (exp(x) - 1)` for real `x`.
Satisfies `B(-x) - B(x) = x` and `B(x) >= 0` for all `x`.
"""
@inline function bernoulli(x::Float64)::Float64
    ax = abs(x)
    if ax < 1.0e-4
        x2 = x * x
        return 1.0 - 0.5 * x + x2 * (1.0 / 12.0 - x2 * (1.0 / 720.0))
    elseif x > 709.0
        return 0.0
    elseif x < -709.0
        return -x
    else
        return x / expm1(x)
    end
end

"""
    sg_coeff(g::Float64, c::Float64) -> Float64

Safely evaluate `g * B(c / g)` for `g >= 0`, taking the exact limit `max(-c, 0)` as `g -> 0^+`.
"""
@inline function sg_coeff(g::Float64, c::Float64)::Float64
    if g <= 0.0
        return c < 0.0 ? -c : 0.0
    end
    p = c / g
    if p > 709.0
        return 0.0
    elseif p < -709.0
        return -c
    else
        return g * bernoulli(p)
    end
end

"""
    edge_weights(g::Float64, c::Float64, scheme::Symbol) -> (auv, avu)

Return coefficients `(auv, avu)` in the directed edge flux `I_{u->v} = auv * u_u - avu * u_v`
satisfying `auv - avu == c` identically.
"""
@inline function edge_weights(g::Float64, c::Float64, scheme::Symbol)
    if scheme === :sg
        return sg_coeff(g, -c), sg_coeff(g, c)
    elseif scheme === :central
        hc = 0.5 * c
        return g + hc, g - hc
    else
        throw(ArgumentError("scheme must be :sg or :central, got :$scheme"))
    end
end

@inline function edge_peclet(g::Float64, c::Float64)::Float64
    c == 0.0 && return 0.0
    g <= 0.0 && return Inf
    return abs(c) / g
end

"""
    assemble_bounded_fvm(txx, tyy, txy, tyx, hx, hy; scheme=:sg)
        -> (A, max_pe_interior, max_pe_boundary)

Assemble the un-constrained `(Nx+1)*(Ny+1)` nodal flux matrix `A` on `[0, Lx] × [0, Ly]`
with vacuum (`T = 0`) outside all four domain boundaries (natural zero-flux BC `q·n = 0`).
`(A * u)[k]` is the net flux **leaving** node `k` into the domain (equivalently injected
externally into node `k`).

`max_pe_interior` is the maximum mesh Péclet number `|c_e|/g_e` over *interior* links
only (links with material on both sides); `max_pe_boundary` is the corresponding maximum
over exterior/boundary links (material on one side, vacuum on the other), where the SG
fitting is typically in its strong-upwind regime even for homogeneous bars. The two are
reported separately so the interior statistic is never mistaken for a global one.
"""
function assemble_bounded_fvm(
    txx::Matrix{Float64},
    tyy::Matrix{Float64},
    txy::Matrix{Float64},
    tyx::Matrix{Float64},
    hx::Float64,
    hy::Float64;
    scheme::Symbol = :sg,
)
    Nx, Ny = size(txx)
    nx, ny = Nx + 1, Ny + 1
    N = nx * ny
    @inline idx(i, j) = i + (j - 1) * nx

    has_sym_off = false
    @inbounds for k in eachindex(txy)
        if txy[k] != -tyx[k]
            has_sym_off = true
            break
        end
    end

    nnz_est = has_sym_off ? 9 * N : 5 * N
    I_idx = Int[]; J_idx = Int[]; V_val = Float64[]
    sizehint!(I_idx, nnz_est); sizehint!(J_idx, nnz_est); sizehint!(V_val, nnz_est)
    diag_val = zeros(Float64, N)
    max_pe = 0.0
    max_pe_bnd = 0.0

    rx = hy / hx
    ry = hx / hy

    # Horizontal edges (i, j) -> (i+1, j): L = cell (i, j), R = cell (i, j-1)
    @inbounds for j in 1:ny, i in 1:Nx
        txL = j <= Ny ? txx[i, j] : 0.0
        txR = j >= 2  ? txx[i, j-1] : 0.0
        hL  = j <= Ny ? 0.5 * (txy[i, j] - tyx[i, j]) : 0.0
        hR  = j >= 2  ? 0.5 * (txy[i, j-1] - tyx[i, j-1]) : 0.0
        g = rx * 0.5 * (txL + txR)
        c = hL - hR
        pe = edge_peclet(g, c)
        if j >= 2 && j <= Ny
            pe > max_pe && (max_pe = pe)
        else
            pe > max_pe_bnd && (max_pe_bnd = pe)
        end
        auv, avu = edge_weights(g, c, scheme)
        u = idx(i, j); v = idx(i + 1, j)
        diag_val[u] += auv
        diag_val[v] += avu
        if avu != 0.0
            push!(I_idx, u); push!(J_idx, v); push!(V_val, -avu)
        end
        if auv != 0.0
            push!(I_idx, v); push!(J_idx, u); push!(V_val, -auv)
        end
    end

    # Vertical edges (i, j) -> (i, j+1): L = cell (i-1, j), R = cell (i, j)
    @inbounds for j in 1:Ny, i in 1:nx
        tyL = i >= 2  ? tyy[i-1, j] : 0.0
        tyR = i <= Nx ? tyy[i, j] : 0.0
        hL  = i >= 2  ? 0.5 * (txy[i-1, j] - tyx[i-1, j]) : 0.0
        hR  = i <= Nx ? 0.5 * (txy[i, j] - tyx[i, j]) : 0.0
        g = ry * 0.5 * (tyL + tyR)
        c = hL - hR
        pe = edge_peclet(g, c)
        if i >= 2 && i <= Nx
            pe > max_pe && (max_pe = pe)
        else
            pe > max_pe_bnd && (max_pe_bnd = pe)
        end
        auv, avu = edge_weights(g, c, scheme)
        u = idx(i, j); v = idx(i, j + 1)
        diag_val[u] += auv
        diag_val[v] += avu
        if avu != 0.0
            push!(I_idx, u); push!(J_idx, v); push!(V_val, -avu)
        end
        if auv != 0.0
            push!(I_idx, v); push!(J_idx, u); push!(V_val, -auv)
        end
    end

    # Optional off-diagonal symmetric anisotropy tS = 0.5*(txy + tyx) via exact Q1 diagonal terms
    if has_sym_off
        @inbounds for j in 1:Ny, i in 1:Nx
            ts = 0.5 * (txy[i, j] + tyx[i, j])
            ts == 0.0 && continue
            hts = 0.5 * ts
            n1 = idx(i, j); n2 = idx(i + 1, j); n3 = idx(i + 1, j + 1); n4 = idx(i, j + 1)
            # +hts on (n1-n3), -hts on (n2-n4)
            diag_val[n1] += hts; diag_val[n3] += hts
            push!(I_idx, n1); push!(J_idx, n3); push!(V_val, -hts)
            push!(I_idx, n3); push!(J_idx, n1); push!(V_val, -hts)
            diag_val[n2] -= hts; diag_val[n4] -= hts
            push!(I_idx, n2); push!(J_idx, n4); push!(V_val,  hts)
            push!(I_idx, n4); push!(J_idx, n2); push!(V_val,  hts)
        end
    end

    @inbounds for u in 1:N
        push!(I_idx, u); push!(J_idx, u); push!(V_val, diag_val[u])
    end

    A = sparse(I_idx, J_idx, V_val, N, N)
    return A, max_pe, max_pe_bnd
end

"""
    edge_fluxes_bounded(txx, tyy, txy, tyx, hx, hy, U; scheme=:sg) -> (Fx, Fy)

Conservative axial pair fluxes of the bounded FVM for nodal field `U[i, j]`
(`(Nx+1) × (Ny+1)`): `Fx[i, j]` is the flux `I_{(i,j)->(i+1,j)}` along the horizontal
edge in column `i` at node row `j` (`Nx × (Ny+1)`), and `Fy[i, j]` is
`I_{(i,j)->(i,j+1)}` (`(Nx+1) × Ny`), exactly as assembled in `assemble_bounded_fvm`
(SG correction included). These pair fluxes are the quantities that are conserved by
construction: e.g. in the primal formulation `sum_j Fx[c, j]` is the total current
crossing the transverse cut in column `c`, identical for every `c` in a valid solve.
Returns `(nothing, nothing)` when off-diagonal symmetric anisotropy (`tS != 0`) is
present, because the conservative flux then also has diagonal (Q1) edge contributions
that do not fit the axial `Fx/Fy` layout.
"""
function edge_fluxes_bounded(
    txx::Matrix{Float64}, tyy::Matrix{Float64},
    txy::Matrix{Float64}, tyx::Matrix{Float64},
    hx::Float64, hy::Float64, U::Matrix{Float64};
    scheme::Symbol = :sg,
)
    Nx, Ny = size(txx)
    nx, ny = Nx + 1, Ny + 1
    @inbounds for k in eachindex(txy)
        txy[k] != -tyx[k] && return (nothing, nothing)
    end
    rx = hy / hx
    ry = hx / hy
    Fx = Matrix{Float64}(undef, Nx, ny)
    Fy = Matrix{Float64}(undef, nx, Ny)
    @inbounds for j in 1:ny, i in 1:Nx
        txL = j <= Ny ? txx[i, j] : 0.0
        txR = j >= 2  ? txx[i, j-1] : 0.0
        hL  = j <= Ny ? 0.5 * (txy[i, j] - tyx[i, j]) : 0.0
        hR  = j >= 2  ? 0.5 * (txy[i, j-1] - tyx[i, j-1]) : 0.0
        g = rx * 0.5 * (txL + txR)
        c = hL - hR
        auv, avu = edge_weights(g, c, scheme)
        Fx[i, j] = auv * U[i, j] - avu * U[i + 1, j]
    end
    @inbounds for j in 1:Ny, i in 1:nx
        tyL = i >= 2  ? tyy[i-1, j] : 0.0
        tyR = i <= Nx ? tyy[i, j] : 0.0
        hL  = i >= 2  ? 0.5 * (txy[i-1, j] - tyx[i-1, j]) : 0.0
        hR  = i <= Nx ? 0.5 * (txy[i, j] - tyx[i, j]) : 0.0
        g = ry * 0.5 * (tyL + tyR)
        c = hL - hR
        auv, avu = edge_weights(g, c, scheme)
        Fy[i, j] = auv * U[i, j] - avu * U[i, j + 1]
    end
    return Fx, Fy
end

"""
    harmonic_fill_zero_rows(A_full, free_idx, rhs_free, is_dir, dir_val, nx, ny; periodic=false)
        -> (A_ff, rhs_ff, n_filled)

In strictly dissipationless (`txx == tyy == 0`) regions of constant Hall component `tA`,
interior nodes have zero rows AND zero columns in `A_full` because the local potential/stream
function inside an incompressible constant-`tA` interior is physically undetermined by
`div(j) = 0`. Replacing ONLY those strictly zero rows (and leaving every active row untouched,
so zero artificial flux enters active nodes) by a discrete 5-point Laplace equation yields a
smooth harmonic interpolation inside the plateau without changing any boundary/interface
value or any current.
"""
function harmonic_fill_zero_rows(
    A_full::SparseMatrixCSC{Float64,Int},
    free_idx::Vector{Int},
    rhs_free::Vector{Float64},
    is_dir::BitVector,
    dir_val::Vector{Float64},
    nx::Int,
    ny::Int;
    periodic::Bool = false,
)
    nf = length(free_idx)
    free_pos = zeros(Int, nx * ny)
    @inbounds for (k, u) in enumerate(free_idx)
        free_pos[u] = k
    end

    # Compute row infinity-norm of A_full for free nodes
    row_nnz_norm = zeros(Float64, nf)
    rows = rowvals(A_full)
    vals = nonzeros(A_full)
    @inbounds for col in 1:size(A_full, 2)
        for ptr in nzrange(A_full, col)
            r = rows[ptr]
            k = free_pos[r]
            if k != 0
                av = abs(vals[ptr])
                av > row_nnz_norm[k] && (row_nnz_norm[k] = av)
            end
        end
    end

    zero_rows = findall(==(0.0), row_nnz_norm)
    A_ff = A_full[free_idx, free_idx]
    isempty(zero_rows) && return A_ff, rhs_free, 0

    # A strictly zero row can carry no physical flux. A nonzero source on such a row
    # (e.g. uniform current injection into an all-vacuum bar) is an impossible drive:
    # reject it here, before the harmonic fill could mask it with a finite answer.
    for k in zero_rows
        if rhs_free[k] != 0.0
            u = free_idx[k]
            i = mod1(u, nx); j = fld(u - 1, nx) + 1
            throw(ArgumentError(
                "Incompatible source term $(rhs_free[k]) on node (i=$i, j=$j) whose row of the " *
                "transport operator is identically zero (vacuum / isolated node with no physical " *
                "flux): the imposed drive cannot be carried. Remove the injection there or add a " *
                "positive `sxx_reg` / conducting path."))
        end
    end

    rhs_out = copy(rhs_free)
    I_add = Int[]; J_add = Int[]; V_add = Float64[]
    sizehint!(I_add, 5 * length(zero_rows))
    sizehint!(J_add, 5 * length(zero_rows))
    sizehint!(V_add, 5 * length(zero_rows))

    @inline idx(i, j) = i + (j - 1) * nx
    for k in zero_rows
        u = free_idx[k]
        i = mod1(u, nx)
        j = fld(u - 1, nx) + 1
        deg = 0.0
        for (di, dj) in ((-1, 0), (1, 0), (0, -1), (0, 1))
            ni = i + di; nj = j + dj
            if periodic
                ni = mod1(ni, nx); nj = mod1(nj, ny)
            else
                (1 <= ni <= nx && 1 <= nj <= ny) || continue
            end
            v = idx(ni, nj)
            deg += 1.0
            if is_dir[v]
                rhs_out[k] += dir_val[v]
            else
                kv = free_pos[v]
                push!(I_add, k); push!(J_add, kv); push!(V_add, -1.0)
            end
        end
        push!(I_add, k); push!(J_add, k); push!(V_add, deg)
    end
    A_ff = A_ff + sparse(I_add, J_add, V_add, nf, nf)
    return A_ff, rhs_out, length(zero_rows)
end

"""
    factor_or_explain(A::SparseMatrixCSC{Float64,Int}, context::String)

LU-factor `A` via SuiteSparse UMFPACK, attaching a clear physics diagnostic if the system
is singular (e.g. a floating disconnected chiral loop when `sxx == 0` globally).
"""
function factor_or_explain(A::SparseMatrixCSC{Float64,Int}, context::String)
    try
        return lu(A)
    catch err
        if err isa SingularException
            error("Singular linear system in $context (likely a floating disconnected region " *
                  "or isolated chiral loop with strictly zero diagonal conductivity/resistivity; " *
                  "pass a small positive `sxx_reg`, e.g. `sxx_reg=1e-12`, per hypothesis IT3).")
        end
        rethrow(err)
    end
end

"""
    solve_periodic_fvm(txx, tyy, txy, tyx, hx, hy; scheme=:sg) -> (Teff, max_pe)

Compute the exact 2×2 effective tensor `Teff` relating periodic-box averages `<q> = Teff <F>`
for `q = T (F0 - grad u_per)`, `div q = 0`, using vertex-centred FVM (`scheme = :sg` or
`:central`).
"""
function solve_periodic_fvm(
    txx::Matrix{Float64},
    tyy::Matrix{Float64},
    txy::Matrix{Float64},
    tyx::Matrix{Float64},
    hx::Float64,
    hy::Float64;
    scheme::Symbol = :sg,
)
    Nx, Ny = size(txx)
    N = Nx * Ny
    @inline idx(i, j) = mod1(i, Nx) + (mod1(j, Ny) - 1) * Nx

    has_sym_off = false
    @inbounds for k in eachindex(txy)
        if txy[k] != -tyx[k]
            has_sym_off = true
            break
        end
    end

    nnz_est = has_sym_off ? 9 * N : 5 * N
    I_idx = Int[]; J_idx = Int[]; V_val = Float64[]
    sizehint!(I_idx, nnz_est); sizehint!(J_idx, nnz_est); sizehint!(V_val, nnz_est)
    diag_val = zeros(Float64, N)
    bx = zeros(Float64, N)
    by = zeros(Float64, N)
    max_pe = 0.0

    rx = hy / hx
    ry = hx / hy

    # Horizontal edges (i, j) -> (i+1, j), dr = (hx, 0): L = (i, j), R = (i, j-1)
    @inbounds for j in 1:Ny, i in 1:Nx
        jm = mod1(j - 1, Ny)
        g = rx * 0.5 * (txx[i, j] + txx[i, jm])
        hL = 0.5 * (txy[i, j] - tyx[i, j])
        hR = 0.5 * (txy[i, jm] - tyx[i, jm])
        c = hL - hR
        pe = edge_peclet(g, c)
        pe > max_pe && (max_pe = pe)
        auv, avu = edge_weights(g, c, scheme)
        u = idx(i, j); v = idx(i + 1, j)
        diag_val[u] += auv
        diag_val[v] += avu
        if avu != 0.0
            push!(I_idx, u); push!(J_idx, v); push!(V_val, -avu)
        end
        if auv != 0.0
            push!(I_idx, v); push!(J_idx, u); push!(V_val, -auv)
        end
        bx[u] -= avu * hx
        bx[v] += auv * hx
    end

    # Vertical edges (i, j) -> (i, j+1), dr = (0, hy): L = (i-1, j), R = (i, j)
    @inbounds for j in 1:Ny, i in 1:Nx
        im = mod1(i - 1, Nx)
        g = ry * 0.5 * (tyy[im, j] + tyy[i, j])
        hL = 0.5 * (txy[im, j] - tyx[im, j])
        hR = 0.5 * (txy[i, j] - tyx[i, j])
        c = hL - hR
        pe = edge_peclet(g, c)
        pe > max_pe && (max_pe = pe)
        auv, avu = edge_weights(g, c, scheme)
        u = idx(i, j); v = idx(i, j + 1)
        diag_val[u] += auv
        diag_val[v] += avu
        if avu != 0.0
            push!(I_idx, u); push!(J_idx, v); push!(V_val, -avu)
        end
        if auv != 0.0
            push!(I_idx, v); push!(J_idx, u); push!(V_val, -auv)
        end
        by[u] -= avu * hy
        by[v] += auv * hy
    end

    if has_sym_off
        @inbounds for j in 1:Ny, i in 1:Nx
            ts = 0.5 * (txy[i, j] + tyx[i, j])
            ts == 0.0 && continue
            hts = 0.5 * ts
            n1 = idx(i, j); n2 = idx(i + 1, j); n3 = idx(i + 1, j + 1); n4 = idx(i, j + 1)
            diag_val[n1] += hts; diag_val[n3] += hts
            push!(I_idx, n1); push!(J_idx, n3); push!(V_val, -hts)
            push!(I_idx, n3); push!(J_idx, n1); push!(V_val, -hts)
            diag_val[n2] -= hts; diag_val[n4] -= hts
            push!(I_idx, n2); push!(J_idx, n4); push!(V_val,  hts)
            push!(I_idx, n4); push!(J_idx, n2); push!(V_val,  hts)
            # RHS from int (grad N_a)^T [0 ts; ts 0] F0 dA
            # int dN/dx = (hy/2)*[-1, 1, 1, -1], int dN/dy = (hx/2)*[-1, -1, 1, 1]
            fx = 0.5 * hx * ts # multiplies F0x (via dN/dy * ts * F0x)
            fy = 0.5 * hy * ts # multiplies F0y (via dN/dx * ts * F0y)
            bx[n1] -= fx; bx[n2] -= fx; bx[n3] += fx; bx[n4] += fx
            by[n1] -= fy; by[n2] += fy; by[n3] += fy; by[n4] -= fy
        end
    end

    @inbounds for u in 1:N
        push!(I_idx, u); push!(J_idx, u); push!(V_val, diag_val[u])
    end

    A_full = sparse(I_idx, J_idx, V_val, N, N)

    # Pin first active node (so we do not pin an isolated zero-row plateau interior node)
    pin = findfirst(k -> diag_val[k] != 0.0, 1:N)
    if pin === nothing
        # Entire box has strictly zero diagonal and constant tA: u_per = 0 identically!
        tA0 = 0.5 * (txy[1, 1] - tyx[1, 1])
        return [0.0 tA0; -tA0 0.0], max_pe
    end

    is_dir = falses(N); is_dir[pin] = true
    dir_val = zeros(Float64, N)
    free_idx = [k for k in 1:N if k != pin]
    A_ff, bx_ff, _ = harmonic_fill_zero_rows(A_full, free_idx, bx[free_idx], is_dir, dir_val, Nx, Ny; periodic=true)
    _,    by_ff, _ = harmonic_fill_zero_rows(A_full, free_idx, by[free_idx], is_dir, dir_val, Nx, Ny; periodic=true)

    F = factor_or_explain(A_ff, "solve_periodic_fvm")
    ux = zeros(Float64, N); uy = zeros(Float64, N)
    ux[free_idx] = F \ bx_ff
    uy[free_idx] = F \ by_ff

    Teff = zeros(Float64, 2, 2)
    area = Nx * Ny * hx * hy
    for (col, (F0x, F0y, uvec)) in enumerate(((1.0, 0.0, ux), (0.0, 1.0, uy)))
        Qx = 0.0
        Qy = 0.0
        @inbounds for j in 1:Ny, i in 1:Nx
            u = idx(i, j)
            tA = 0.5 * (txy[i, j] - tyx[i, j])

            # Horizontal cut flux x = x_{i+1/2}
            v1 = idx(i + 1, j); jm = mod1(j - 1, Ny)
            g1 = rx * 0.5 * (txx[i, j] + txx[i, jm])
            c1 = tA - 0.5 * (txy[i, jm] - tyx[i, jm])
            a1_uv, a1_vu = edge_weights(g1, c1, scheme)
            Qx += (a1_uv * uvec[u] - a1_vu * uvec[v1] + a1_vu * F0x * hx) * hx + tA * hx * hy * F0y

            # Vertical cut flux y = y_{j+1/2}
            v2 = idx(i, j + 1); im = mod1(i - 1, Nx)
            g2 = ry * 0.5 * (tyy[im, j] + tyy[i, j])
            c2 = 0.5 * (txy[im, j] - tyx[im, j]) - tA
            a2_uv, a2_vu = edge_weights(g2, c2, scheme)
            Qy += (a2_uv * uvec[u] - a2_vu * uvec[v2] + a2_vu * F0y * hy) * hy - tA * hx * hy * F0x

            if has_sym_off
                ts = 0.5 * (txy[i, j] + tyx[i, j])
                if ts != 0.0
                    n1 = u; n2 = v1; n3 = idx(i + 1, j + 1); n4 = v2
                    dudx_int = 0.5 * hy * (-uvec[n1] + uvec[n2] + uvec[n3] - uvec[n4])
                    dudy_int = 0.5 * hx * (-uvec[n1] - uvec[n2] + uvec[n3] + uvec[n4])
                    Qx += ts * (F0y * hx * hy - dudy_int)
                    Qy += ts * (F0x * hx * hy - dudx_int)
                end
            end
        end
        Teff[1, col] = Qx / area
        Teff[2, col] = Qy / area
    end
    return Teff, max_pe
end

"""
    solve_periodic_q1(txx, tyy, txy, tyx, hx, hy) -> Teff

Standard bilinear Q1 finite-element periodic-box homogenisation (unstabilised Galerkin).
Included strictly as an independent second-order reference at moderate Péclet number and
for demonstrating high-Péclet sawtooth blow-up along sharp Hall interfaces when compared
against `scheme = :sg`.
"""
function solve_periodic_q1(
    txx::Matrix{Float64},
    tyy::Matrix{Float64},
    txy::Matrix{Float64},
    tyx::Matrix{Float64},
    hx::Float64,
    hy::Float64,
)
    Nx, Ny = size(txx)
    N = Nx * Ny
    @inline idx(i, j) = mod1(i, Nx) + (mod1(j, Ny) - 1) * Nx
    rx = hy / hx; ry = hx / hy
    Kx = (rx / 6.0) .* ( 2.0, -2.0, -1.0,  1.0,
                        -2.0,  2.0,  1.0, -1.0,
                        -1.0,  1.0,  2.0, -2.0,
                         1.0, -1.0, -2.0,  2.0)
    Ky = (ry / 6.0) .* ( 2.0,  1.0, -1.0, -2.0,
                         1.0,  2.0, -2.0, -1.0,
                        -1.0, -2.0,  2.0,  1.0,
                        -2.0, -1.0,  1.0,  2.0)
    # Column-major storage for K_a = 0.5 * [0 1 0 -1; -1 0 1 0; 0 -1 0 1; 1 0 -1 0]
    Ka = 0.5 .* ( 0.0, -1.0,  0.0,  1.0,
                  1.0,  0.0, -1.0,  0.0,
                  0.0,  1.0,  0.0, -1.0,
                 -1.0,  0.0,  1.0,  0.0)
    Ks = 0.5 .* ( 1.0,  0.0, -1.0,  0.0,
                  0.0, -1.0,  0.0,  1.0,
                 -1.0,  0.0,  1.0,  0.0,
                  0.0,  1.0,  0.0, -1.0)
    gx = (0.5 * hy) .* (-1.0,  1.0,  1.0, -1.0)
    gy = (0.5 * hx) .* (-1.0, -1.0,  1.0,  1.0)

    I_idx = Vector{Int}(undef, 16 * N)
    J_idx = Vector{Int}(undef, 16 * N)
    V_val = Vector{Float64}(undef, 16 * N)
    bx = zeros(Float64, N); by = zeros(Float64, N)
    p = 0
    @inbounds for j in 1:Ny, i in 1:Nx
        ns = (idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1))
        ax = txx[i, j]; ay = tyy[i, j]
        ab = txy[i, j]; ba = tyx[i, j]
        tA = 0.5 * (ab - ba); tS = 0.5 * (ab + ba)
        for a in 1:4
            na = ns[a]
            bx[na] += gx[a] * ax + gy[a] * ba
            by[na] += gx[a] * ab + gy[a] * ay
            for b in 1:4
                p += 1
                k = a + (b - 1) * 4
                I_idx[p] = na
                J_idx[p] = ns[b]
                V_val[p] = ax * Kx[k] + ay * Ky[k] + tA * Ka[k] + tS * Ks[k]
            end
        end
    end
    A = sparse(I_idx, J_idx, V_val, N, N)
    free_idx = collect(2:N)
    F = factor_or_explain(A[free_idx, free_idx], "solve_periodic_q1")
    ux = zeros(Float64, N); uy = zeros(Float64, N)
    ux[free_idx] = F \ bx[free_idx]
    uy[free_idx] = F \ by[free_idx]

    area = Nx * Ny * hx * hy
    cell_a = hx * hy
    Teff = zeros(Float64, 2, 2)
    for (col, (F0x, F0y, uvec)) in enumerate(((1.0, 0.0, ux), (0.0, 1.0, uy)))
        Qx = 0.0; Qy = 0.0
        @inbounds for j in 1:Ny, i in 1:Nx
            ns = (idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1))
            dudx = gx[1]*uvec[ns[1]] + gx[2]*uvec[ns[2]] + gx[3]*uvec[ns[3]] + gx[4]*uvec[ns[4]]
            dudy = gy[1]*uvec[ns[1]] + gy[2]*uvec[ns[2]] + gy[3]*uvec[ns[3]] + gy[4]*uvec[ns[4]]
            Ex_i = F0x * cell_a - dudx
            Ey_i = F0y * cell_a - dudy
            Qx += txx[i, j] * Ex_i + txy[i, j] * Ey_i
            Qy += tyx[i, j] * Ex_i + tyy[i, j] * Ey_i
        end
        Teff[1, col] = Qx / area
        Teff[2, col] = Qy / area
    end
    return Teff
end

"""
    coupling_components(A, groups) -> comp::Vector{Int}

Connected components of the *structural* coupling graph of the nodal transport matrix
`A` (an edge `u–v` whenever `A[u,v] != 0` or `A[v,u] != 0`, `u != v`), after merging
every node set in `groups` (ideal equipotential electrodes: a metal contact or a
floating probe connects all its nodes). Returns a component label per node.

This decides *connectivity* exactly and independently of the conductance magnitudes:
a series bar with a `1e-14 e^2/h` layer is connected (small but nonzero conductance),
whereas a spanning vacuum strip disconnects the two contacts (open circuit). Nothing
here compares a computed current with a threshold.
"""
function coupling_components(A::SparseMatrixCSC{Float64,Int}, groups::AbstractVector)
    N = size(A, 1)
    parent = collect(1:N)
    @inline function root(x)
        while parent[x] != x
            parent[x] = parent[parent[x]]
            x = parent[x]
        end
        return x
    end
    @inline function unite(a, b)
        ra = root(a); rb = root(b)
        ra != rb && (parent[ra] = rb)
        return nothing
    end
    rows = rowvals(A); vals = nonzeros(A)
    @inbounds for col in 1:N
        for p in nzrange(A, col)
            r = rows[p]
            (r != col && vals[p] != 0.0) && unite(r, col)
        end
    end
    for g in groups
        for k in 2:length(g)
            unite(g[1], g[k])
        end
    end
    return [root(u) for u in 1:N]
end

"Nodes whose row and column of `A` are identically zero (decoupled vacuum / constant-Hall interior)."
function zero_coupling_nodes(A::SparseMatrixCSC{Float64,Int})
    N = size(A, 1)
    active = falses(N)
    rows = rowvals(A); vals = nonzeros(A)
    @inbounds for col in 1:N
        for p in nzrange(A, col)
            if vals[p] != 0.0
                active[rows[p]] = true
                active[col] = true
            end
        end
    end
    return .!active
end
