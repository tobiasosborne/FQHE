"""
    multiterminal.jl

Multi-terminal primal solver on a rectangle `[0, Lx] × [0, Ly]` with an arbitrary set of
independently selectable boundary contacts (edge segments, corner L-shaped contacts, or
single boundary nodes), used for the van der Pauw square and for checks of the Hall bar.

Every contact is an ideal metal electrode: equipotential, with a prescribed net current
(zero for a voltage contact). All other boundary is insulating (`j·n = 0`). The bulk is
the same conservative vertex-centred SG finite-volume operator as `solve_hallbar(:primal)`
(`assemble_bounded_fvm`). One LU factorisation gives the full contact response:
`V[c, k]` is the potential of contact `c` when unit current enters contact `k` and leaves
the reference contact `n` (the last one, held at `0`). By superposition any four-terminal
resistance follows:

    R(a, b, c, d) = (V_c - V_d) / I   with current I entering contact a and leaving b.

Sign/unit conventions are those of `dictionary.tex` and of `solve_hallbar`; resistances
come out in `R_K` for `cf.units === :e2_h` and in Ohm for `:siemens`.

All position decisions are made in dimensionless grid units (`x/hx`, `y/hy`), so the
contact node sets do not depend on the physical length scale.
"""

const _EDGES = (:bottom, :right, :top, :left)

"""
    Contact(name, segments)

An ideal equipotential electrode on the boundary, made of one or more segments
`(edge, s_start, s_end)` with `edge ∈ (:bottom, :right, :top, :left)` and `s` the
coordinate along that edge (`x` for `:bottom`/`:top`, `y` for `:left`/`:right`).
A zero-length segment `s_start == s_end` on a grid node is a single-node (point) contact.
Use `edge_contact` and `corner_contact` to build them.
"""
struct Contact
    name::String
    segments::Vector{Tuple{Symbol,Float64,Float64}}
    function Contact(name::AbstractString, segments::AbstractVector)
        segs = Tuple{Symbol,Float64,Float64}[]
        for sg in segments
            e, a, b = sg
            e in _EDGES || throw(ArgumentError("contact edge must be one of $_EDGES, got :$e"))
            b >= a || throw(ArgumentError("contact segment needs s_end >= s_start"))
            push!(segs, (e, Float64(a), Float64(b)))
        end
        isempty(segs) && throw(ArgumentError("contact $name has no segments"))
        new(String(name), segs)
    end
end

"`edge_contact(name, edge, s0, s1)`: a straight contact on one edge, `s ∈ [s0, s1]`."
edge_contact(name::AbstractString, edge::Symbol, s0::Real, s1::Real) =
    Contact(name, [(edge, s0, s1)])

"""
    corner_contact(name, corner, a, Lx, Ly)

L-shaped contact covering length `a` along both edges meeting at `corner`
(`:bl` = (0,0), `:br` = (Lx,0), `:tr` = (Lx,Ly), `:tl` = (0,Ly)). `a = 0` gives the
single corner node (a point contact).
"""
function corner_contact(name::AbstractString, corner::Symbol, a::Real, Lx::Real, Ly::Real)
    a >= 0 || throw(ArgumentError("corner contact size must be >= 0"))
    if corner === :bl
        return Contact(name, [(:bottom, 0.0, a), (:left, 0.0, a)])
    elseif corner === :br
        return Contact(name, [(:bottom, Lx - a, Lx), (:right, 0.0, a)])
    elseif corner === :tr
        return Contact(name, [(:top, Lx - a, Lx), (:right, Ly - a, Ly)])
    elseif corner === :tl
        return Contact(name, [(:top, 0.0, a), (:left, Ly - a, Ly)])
    else
        throw(ArgumentError("corner must be :bl, :br, :tr or :tl, got :$corner"))
    end
end

"Node indices (1-based linear, `i + (j-1)*nx`) covered by contact `c` on the grid of `cf`."
function contact_nodes(cf::ConductivityField, c::Contact)
    Nx, Ny = size(cf)
    hx, hy = cell_spacings(cf)
    nx, ny = Nx + 1, Ny + 1
    idx(i, j) = i + (j - 1) * nx
    nodes = Int[]
    for (e, a, b) in c.segments
        h, nmax = (e === :bottom || e === :top) ? (hx, Nx) : (hy, Ny)
        k0 = ceil(Int, a / h - GRID_TOL); k1 = floor(Int, b / h + GRID_TOL)
        k0 = max(k0, 0); k1 = min(k1, nmax)
        for k in k0:k1
            u = e === :bottom ? idx(k + 1, 1) :
                e === :top    ? idx(k + 1, ny) :
                e === :left   ? idx(1, k + 1) : idx(nx, k + 1)
            push!(nodes, u)
        end
    end
    nodes = unique(nodes)
    isempty(nodes) && throw(ArgumentError("contact '$(c.name)' covers no grid nodes"))
    return nodes
end

"""
    MultiTerminalResult

`V[c, k]`: potential of contact `c` for unit current into contact `k` and out of the
reference contact `n = length(contacts)` (`V[:, n] == 0`, `V[n, :] == 0`), in the
resistance unit `units`. Diagnostics: `current_residual` (max over solves and contacts of
the deviation of the conservative net contact current from the imposed one, relative to
the unit drive), `max_peclet` (interior links), `max_peclet_boundary`, number of
harmonic-filled zero rows and of pinned floating islands, node count per contact.
"""
struct MultiTerminalResult
    contacts::Vector{Contact}
    nodes_per_contact::Vector{Int}
    V::Matrix{Float64}
    units::Symbol
    scheme::Symbol
    current_residual::Float64
    max_peclet::Float64
    max_peclet_boundary::Float64
    n_harmonic_filled::Int
    n_islands_pinned::Int
    Lx::Float64
    Ly::Float64
    grid::Tuple{Int,Int}
end

"""
    solve_multiterminal(cf, contacts; scheme=:sg, sxx_reg=0.0) -> MultiTerminalResult

Solve the full contact response of the sample `cf` with the given ideal contacts
(see the file header). Requirements, checked structurally (not by current thresholds):
contacts are pairwise disjoint, each covers at least one node with a nonzero coupling,
and all contacts lie in one connected component of the coupling graph (otherwise some
four-terminal resistances would be infinite: open circuit, `ErrorException`).
"""
function solve_multiterminal(
    cf::ConductivityField, contacts::AbstractVector{Contact};
    scheme::Symbol = :sg, sxx_reg::Real = 0.0,
)::MultiTerminalResult
    validate_passive(cf)
    reg = Float64(sxx_reg)
    reg >= 0 || throw(ArgumentError("sxx_reg must be non-negative"))
    n = length(contacts)
    n >= 2 || throw(ArgumentError("need at least two contacts"))
    Nx, Ny = size(cf)
    hx, hy = cell_spacings(cf)
    nx, ny = Nx + 1, Ny + 1
    N = nx * ny

    sxx = reg > 0 ? cf.sxx .+ reg : cf.sxx
    syy = reg > 0 ? cf.syy .+ reg : cf.syy
    A0, max_pe, max_pe_bnd = assemble_bounded_fvm(sxx, syy, cf.sxy, cf.syx, hx, hy; scheme=scheme)

    cnodes = [contact_nodes(cf, c) for c in contacts]
    owner = zeros(Int, N)
    for (k, nd) in enumerate(cnodes), u in nd
        owner[u] != 0 && throw(ArgumentError(
            "contacts '$(contacts[owner[u]].name)' and '$(contacts[k].name)' overlap"))
        owner[u] = k
    end
    zero_node = zero_coupling_nodes(A0)
    for (k, nd) in enumerate(cnodes)
        all(u -> zero_node[u], nd) && throw(ArgumentError(
            "contact '$(contacts[k].name)' touches no conducting material (vacuum)"))
    end

    comp = coupling_components(A0, cnodes)
    c_ref = comp[cnodes[n][1]]
    for k in 1:n-1
        comp[cnodes[k][1]] == c_ref || throw(ErrorException(
            "Open circuit: contact '$(contacts[k].name)' has no conducting path to contact " *
            "'$(contacts[n].name)' (vacuum / spanning insulating barrier); four-terminal " *
            "resistances involving it are infinite."))
    end

    # DOFs: contacts 1..n-1, then every other non-pinned node. Reference contact -> 0.
    dof = zeros(Int, N)
    for k in 1:n-1, u in cnodes[k]
        dof[u] = k
    end
    pinned = falses(N)
    for u in cnodes[n]
        pinned[u] = true
    end
    # floating conducting islands (no contact) carry no current: pin one node each
    n_isl = 0
    let seen = Set{Int}([c_ref])
        for u in 1:N
            (owner[u] != 0 || zero_node[u]) && continue
            c = comp[u]
            c in seen && continue
            push!(seen, c); pinned[u] = true; n_isl += 1
        end
    end
    ndof = n - 1
    for u in 1:N
        if owner[u] == 0 && !pinned[u]
            ndof += 1
            dof[u] = ndof
        end
    end

    # Harmonic fill of decoupled zero rows (vacuum interiors, constant-Hall sigma_xx = 0
    # interiors): replace those identically-zero rows by 5-point Laplace rows.
    idx(i, j) = i + (j - 1) * nx
    Ih = Int[]; Jh = Int[]; Vh = Float64[]
    n_fill = 0
    for u in 1:N
        (zero_node[u] && owner[u] == 0 && !pinned[u]) || continue
        n_fill += 1
        i = mod1(u, nx); j = fld(u - 1, nx) + 1
        deg = 0.0
        for (di, dj) in ((-1, 0), (1, 0), (0, -1), (0, 1))
            ii = i + di; jj = j + dj
            (1 <= ii <= nx && 1 <= jj <= ny) || continue
            push!(Ih, u); push!(Jh, idx(ii, jj)); push!(Vh, -1.0)
            deg += 1.0
        end
        push!(Ih, u); push!(Jh, u); push!(Vh, deg)
    end
    Ah = A0 + sparse(Ih, Jh, Vh, N, N)

    PI = Int[]; PJ = Int[]
    for u in 1:N
        dof[u] != 0 && (push!(PI, u); push!(PJ, dof[u]))
    end
    P = sparse(PI, PJ, ones(length(PI)), N, ndof)
    A_red = P' * Ah * P
    F = factor_or_explain(A_red, "solve_multiterminal")

    V = zeros(Float64, n, n)
    resid = 0.0
    for k in 1:n-1
        rhs = zeros(Float64, ndof); rhs[k] = 1.0
        x = F \ rhs
        u = P * x
        for c in 1:n-1
            V[c, k] = x[c]
        end
        # conservative net current into each contact (A0 u = flux leaving node into domain)
        r = A0 * u
        for c in 1:n
            target = c == k ? 1.0 : (c == n ? -1.0 : 0.0)
            resid = max(resid, abs(sum(r[cnodes[c]]) - target))
        end
    end
    return MultiTerminalResult(collect(contacts), length.(cnodes), V, resistance_unit(cf), scheme,
                               resid, max_pe, max_pe_bnd, n_fill, n_isl, cf.Lx, cf.Ly, (Nx, Ny))
end

"""
    four_terminal(res, a, b, c, d) -> R

`R(a, b, c, d) = (V_c - V_d) / I` with current `I` entering contact `a` and leaving
contact `b` (indices into `res.contacts`), in `res.units`.
"""
function four_terminal(res::MultiTerminalResult, a::Int, b::Int, c::Int, d::Int)
    V = res.V
    return (V[c, a] - V[c, b]) - (V[d, a] - V[d, b])
end

"""
    vdp_contacts(Lx, Ly; a=0.0, placement=:corner) -> Vector{Contact}

Four van der Pauw contacts numbered counter-clockwise from the bottom-left:
`placement = :corner` puts L-shaped corner contacts of size `a` (1 = (0,0), 2 = (Lx,0),
3 = (Lx,Ly), 4 = (0,Ly)); `placement = :edge_mid` puts straight contacts of width `a`
centred on the edge midpoints (1 bottom, 2 right, 3 top, 4 left).
"""
function vdp_contacts(Lx::Real, Ly::Real; a::Real = 0.0, placement::Symbol = :corner)
    if placement === :corner
        return [corner_contact("1", :bl, a, Lx, Ly), corner_contact("2", :br, a, Lx, Ly),
                corner_contact("3", :tr, a, Lx, Ly), corner_contact("4", :tl, a, Lx, Ly)]
    elseif placement === :edge_mid
        return [edge_contact("1", :bottom, Lx / 2 - a / 2, Lx / 2 + a / 2),
                edge_contact("2", :right, Ly / 2 - a / 2, Ly / 2 + a / 2),
                edge_contact("3", :top, Lx / 2 - a / 2, Lx / 2 + a / 2),
                edge_contact("4", :left, Ly / 2 - a / 2, Ly / 2 + a / 2)]
    else
        throw(ArgumentError("placement must be :corner or :edge_mid"))
    end
end

"""
    vdp_sheet_resistance(RA, RB) -> Rs

Solve the van der Pauw relation `exp(-π RA/Rs) + exp(-π RB/Rs) = 1` for `Rs`
(van der Pauw 1958; exact for a homogeneous, isotropic, simply connected sample with
point contacts on its boundary). Requires `RA, RB > 0`. Bisection in `log Rs`.
"""
function vdp_sheet_resistance(RA::Real, RB::Real)
    (RA > 0 && RB > 0) || throw(ArgumentError("van der Pauw needs RA, RB > 0 (got $RA, $RB)"))
    f(Rs) = exp(-π * RA / Rs) + exp(-π * RB / Rs) - 1.0
    hi = π * (RA + RB) / (2 * log(2.0))       # f(hi) >= 0 (equality iff RA == RB)
    lo = hi
    while f(lo) > 0.0
        lo /= 2
    end
    f(hi) >= 0.0 || (hi *= 1 + 1e-15)
    for _ in 1:200
        mid = sqrt(lo * hi)
        f(mid) > 0.0 ? (hi = mid) : (lo = mid)
        hi / lo - 1 < 4e-16 && break
    end
    return sqrt(lo * hi)
end

"""
    vdp_analysis(rp, rm) -> NamedTuple

Van der Pauw analysis from the contact responses at `+B` (`rp`) and `-B` (`rm`) of a
four-contact sample (contacts 1–4 counter-clockwise, as from `vdp_contacts`).
Configurations, with `R(a,b,c,d)` from `four_terminal`:

  - `RA = R(1,2,4,3)`, `RB = R(2,3,1,4)` (adjacent configurations), each averaged over
    `±B` and over the reciprocal configuration (`R(4,3,1,2)`, `R(1,4,2,3)`); `Rs` from
    `vdp_sheet_resistance(RA, RB)`.
  - Hall (diagonal configurations `R(1,3,4,2)`, `R(2,4,1,3)`):
      `RH_field_reversed = [R13,42(B) - R13,42(-B) + R24,13(B) - R24,13(-B)] / 4`,
      `RH_reciprocal     = [R13,42(B) - R42,13(B) + R24,13(B) - R13,24(B)] / 4`
    (single field). For a homogeneous sample with point contacts both equal `+rho_xy`
    (dictionary sign: contact 4 lies to the left of the 1 -> 3 current, i.e. "upper").
  - `reciprocity_residual`: max |R(a,b,c,d)(B) - R(c,d,a,b)(-B)| over all 4-terminal
    configurations of distinct contacts (exactly 0 in the continuum; the discrete SG
    operator satisfies `A(-B) = A(B)^T`, so it is 0 to roundoff here too).
"""
function vdp_analysis(rp::MultiTerminalResult, rm::MultiTerminalResult)
    length(rp.contacts) == 4 == length(rm.contacts) || throw(ArgumentError("need 4 contacts"))
    R(r, a, b, c, d) = four_terminal(r, a, b, c, d)
    RA_raw = R(rp, 1, 2, 4, 3); RB_raw = R(rp, 2, 3, 1, 4)
    RA = (R(rp, 1, 2, 4, 3) + R(rm, 1, 2, 4, 3) + R(rp, 4, 3, 1, 2) + R(rm, 4, 3, 1, 2)) / 4
    RB = (R(rp, 2, 3, 1, 4) + R(rm, 2, 3, 1, 4) + R(rp, 1, 4, 2, 3) + R(rm, 1, 4, 2, 3)) / 4
    # Rs = 0 when both adjacent resistances vanish (dissipationless plateau); NaN when the
    # van der Pauw relation has no solution (a non-positive RA or RB: not a vdP sample).
    Rs = (RA > 0 && RB > 0) ? vdp_sheet_resistance(RA, RB) :
         (abs(RA) == 0.0 && abs(RB) == 0.0 ? 0.0 : NaN)
    RH_fr = (R(rp, 1, 3, 4, 2) - R(rm, 1, 3, 4, 2) + R(rp, 2, 4, 1, 3) - R(rm, 2, 4, 1, 3)) / 4
    RH_rec = (R(rp, 1, 3, 4, 2) - R(rp, 4, 2, 1, 3) + R(rp, 2, 4, 1, 3) - R(rp, 1, 3, 2, 4)) / 4
    recip = 0.0
    for a in 1:4, b in 1:4, c in 1:4, d in 1:4
        length(unique((a, b, c, d))) == 4 || continue
        recip = max(recip, abs(R(rp, a, b, c, d) - R(rm, c, d, a, b)))
    end
    return (; RA, RB, RA_raw, RB_raw, Rs, RH_field_reversed = RH_fr, RH_reciprocal = RH_rec,
            R13_42_plus = R(rp, 1, 3, 4, 2), R13_42_minus = R(rm, 1, 3, 4, 2),
            reciprocity_residual = recip)
end

"""
    vdp_square(cf; a=0.0, placement=:corner, scheme=:sg, sxx_reg=0.0) -> NamedTuple

Convenience wrapper: solve the van der Pauw configuration of `cf` (a square or any
rectangle) at `+B` (`cf`) and `-B` (`reverse_field(cf)`) and return `vdp_analysis`
together with both `MultiTerminalResult`s.
"""
function vdp_square(cf::ConductivityField; a::Real = 0.0, placement::Symbol = :corner,
                    scheme::Symbol = :sg, sxx_reg::Real = 0.0)
    cts = vdp_contacts(cf.Lx, cf.Ly; a=a, placement=placement)
    rp = solve_multiterminal(cf, cts; scheme=scheme, sxx_reg=sxx_reg)
    rm = solve_multiterminal(reverse_field(cf), cts; scheme=scheme, sxx_reg=sxx_reg)
    return (; vdp_analysis(rp, rm)..., plus = rp, minus = rm)
end
