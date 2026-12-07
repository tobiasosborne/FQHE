"""
    solvers.jl

High-level Hall-bar and periodic-box solvers implementing both the dual resistivity /
stream-function formulation (`:dual`) and primal conductivity / potential formulation
(`:primal`).
"""

"""
    FloatingProbe(x_start, x_end, edge)

Specification of an ideal finite-width floating equipotential voltage probe on `:bottom`
(`y = 0`) or `:top` (`y = Ly`) covering `x in [x_start, x_end]`, enforced by zero net
current (`sum_{u in C_k} I_u = 0`) and constant potential `phi_u = V_k` (`:primal` only).
"""
struct FloatingProbe
    x_start::Float64
    x_end::Float64
    edge::Symbol
    function FloatingProbe(x_start::Real, x_end::Real, edge::Symbol)
        x_end >= x_start || throw(ArgumentError("FloatingProbe requires x_end >= x_start"))
        edge in (:bottom, :top) || throw(ArgumentError("edge must be :bottom or :top, got :$edge"))
        new(Float64(x_start), Float64(x_end), edge)
    end
end

"""
    HallBarResult

Outputs of a four-terminal Hall-bar solve on `[0, Lx] × [0, Ly]` (dictionary sign convention:
`Rxy = (phi(x, Ly) - phi(x, 0)) / I > 0` for electrons at `B > 0`, `Rxx = (phi(x1, y) - phi(x2, y)) / I`
for `x2 > x1` and `I > 0` flowing along `+x`).
"""
struct HallBarResult
    Rxx_bot::Float64
    Rxx_top::Float64
    Rxx_sym::Float64
    Rxy::Float64
    Rxy_x1::Float64
    Rxy_x2::Float64
    R2t::Float64
    I_total::Float64
    I_conservation_rel::Float64
    kvl_residual::Float64
    formulation::Symbol
    scheme::Symbol
    contact_bc::Symbol
    x1::Float64
    x2::Float64
    x_hall::Float64
    x_edge::Vector{Float64}
    phi_bot::Vector{Float64}
    phi_top::Vector{Float64}
    field::Matrix{Float64}                   # nodal phi (:primal) or nodal psi (:dual)
    # Optional cell-centred *constitutive reconstruction* of the current density
    # (`j = sigma * E` from centred differences of `phi`, resp. `j = J grad psi`).
    # This is NOT the conservative SG pair flux solved for (see `flux_x`/`flux_y`);
    # in the primal formulation its transverse-cut integrals can differ appreciably
    # from `I_total` at high Péclet number — that discrepancy is quantified in
    # `current_discrepancy`.
    jx::Union{Nothing,Matrix{Float64}}
    jy::Union{Nothing,Matrix{Float64}}
    # Conservative axial pair fluxes actually solved for (SG correction included;
    # see `edge_fluxes_bounded`). Primal: electric current per edge (A in SI scaling);
    # dual: rotated electric-field flux `q` per edge (V in SI scaling). `nothing`
    # when off-diagonal symmetric anisotropy is present.
    flux_x::Union{Nothing,Matrix{Float64}}
    flux_y::Union{Nothing,Matrix{Float64}}
    # If `jx` was computed: max over transverse cuts of
    # `|sum_j jx[i,j]*hy - I_total| / |I_total|`; `NaN` otherwise.
    current_discrepancy::Float64
    floating_voltages::Union{Nothing,Vector{Float64}}
    max_peclet::Float64                      # interior links only (see assemble_bounded_fvm)
    max_peclet_boundary::Float64             # exterior/boundary links
    n_harmonic_filled::Int
    units::Symbol                            # :R_K or :ohm
    provenance::Dict{String,Any}             # filled by Route A wrappers; empty for direct solves
end

"""
    PeriodicResult

Outputs of a periodic-box effective-medium calculation `<j> = sigma_eff * <E>`,
`<E> = rho_eff * <j>`.
"""
struct PeriodicResult
    sigma_eff::Matrix{Float64}
    rho_eff::Matrix{Float64}
    sigma_xx::Float64
    sigma_xy::Float64
    rho_xx::Float64
    rho_xy::Float64
    anisotropy::Float64
    max_peclet::Float64                      # all (periodic) links; no boundary links exist
    formulation::Symbol
    scheme::Symbol
    units::Symbol                            # :e2_h or :siemens
    provenance::Dict{String,Any}             # filled by Route A wrappers; empty for direct solves
end

"Relative transverse-cut discrepancy of a cell-centred `jx` reconstruction."
function _cut_discrepancy(jx::Matrix{Float64}, hy::Float64, I_tot::Float64)::Float64
    scale = max(abs(I_tot), 1e-30)
    dmax = 0.0
    @inbounds for i in axes(jx, 1)
        s = 0.0
        for j in axes(jx, 2)
            s += jx[i, j]
        end
        d = abs(s * hy - I_tot) / scale
        d > dmax && (dmax = d)
    end
    return dmax
end

"Return a copy of `res` with Route A provenance attached (see `route_a.jl`)."
function _with_provenance(res::HallBarResult, prov::Dict{String,Any})
    return HallBarResult(
        res.Rxx_bot, res.Rxx_top, res.Rxx_sym, res.Rxy, res.Rxy_x1, res.Rxy_x2, res.R2t,
        res.I_total, res.I_conservation_rel, res.kvl_residual,
        res.formulation, res.scheme, res.contact_bc, res.x1, res.x2, res.x_hall,
        res.x_edge, res.phi_bot, res.phi_top, res.field, res.jx, res.jy,
        res.flux_x, res.flux_y, res.current_discrepancy, res.floating_voltages,
        res.max_peclet, res.max_peclet_boundary, res.n_harmonic_filled, res.units, prov)
end

function _with_provenance(res::PeriodicResult, prov::Dict{String,Any})
    return PeriodicResult(
        res.sigma_eff, res.rho_eff, res.sigma_xx, res.sigma_xy, res.rho_xx, res.rho_xy,
        res.anisotropy, res.max_peclet, res.formulation, res.scheme, res.units, prov)
end

"""
Relative position tolerance, in units of the local grid spacing. All position
comparisons are made in dimensionless grid coordinates `x / hx`, so no guard
depends on the physical length scale (a bar of length 6 and one of length 6e-11
on the same grid give identical decisions).
"""
const GRID_TOL = 1.0e-9

"Piecewise-linear interpolation on strictly increasing grid `xs` (scale-free bounds check)."
function _interp1(xs::AbstractVector{Float64}, ys::AbstractVector{Float64}, x::Float64)::Float64
    n = length(xs)
    hmin = minimum(xs[k + 1] - xs[k] for k in 1:n-1)
    tol = GRID_TOL * hmin
    (x >= xs[1] - tol && x <= xs[end] + tol) ||
        throw(ArgumentError("Probe position x=$x outside [$(xs[1]), $(xs[end])]"))
    x <= xs[1] && return ys[1]
    x >= xs[end] && return ys[end]
    k = clamp(searchsortedlast(xs, x), 1, n - 1)
    t = (x - xs[k]) / (xs[k + 1] - xs[k])
    return (1.0 - t) * ys[k] + t * ys[k + 1]
end

"""
    solve_hallbar(cf::ConductivityField;
                  x1 = cf.Lx/3, x2 = 2*cf.Lx/3, x_hall = 0.5*(x1 + x2),
                  formulation = :auto, scheme = :sg,
                  contact_bc = :equipotential,
                  psi_profile = nothing,
                  floating_probes = nothing,
                  sxx_reg = 0.0,
                  compute_current = false,
                  V_bias = 1.0, I_bias = 1.0) -> HallBarResult

Solve stationary four-terminal linear-response transport `div j = 0`, `j = sigma E`,
`E = -grad phi` on a rectangular Hall bar `[0, Lx] × [0, Ly]` (width `W = Ly`, current
contacts at `x = 0` and `x = Lx`, free insulating edges `j_y = 0` at `y = 0, Ly`).

Formulations:
  - `:dual` — stream-function / resistivity FVM (`-div(rho_tilde grad psi) = 0`).
    Recommended default whenever `det(sigma) > 0` everywhere and no finite-width floating
    probes are attached: enforces `j_y = 0` via exact Dirichlet BCs `psi(x,0)=0, psi(x,W)=I`,
    has ZERO free-edge SG shunt artifact on homogeneous bars, matches the exact 1D density-
    gradient exponential profile Eq. (IT.6) nodally to machine precision at arbitrary `|g|W/r`,
    and works down to strictly `sigma_xx = 0` (`rho_xx = 0, rho_xy = -1/sigma_xy`).
  - `:primal` — potential / conductivity FVM (`-div(sigma grad phi) = 0`).
    Supports strictly insulating vacuum holes (`sigma == 0`) and finite-width floating
    equipotential voltage probes (`floating_probes`).
  - `:auto` — selects `:dual` if `floating_probes === nothing` and `det(sigma + sxx_reg I) > 0`,
    otherwise `:primal`.

Contact boundary conditions (`contact_bc`):
  - `:equipotential` (default): `phi(0, y) = V_bias`, `phi(Lx, y) = 0` (`E_y = 0` on contacts).
  - `:uniform_current`: uniform injected normal current density `j_x = I_bias / W` on
    `x = 0, Lx` (gives geometry-independent `Rxx = rho_xx L/W`, `Rxy = rho_xy` even on short bars).
  - `:custom_stream` (`:dual` only): requires `psi_profile(y, W) -> [0, 1]` specifying exact
    Dirichlet stream function `psi = I_bias * psi_profile(y, W)` on `x = 0, Lx`.

`sxx_reg` is added to `sigma_xx` and `sigma_yy` **in the units of `cf`**
(`cf.units === :e2_h` or `:siemens`); the Route A wrappers define and convert their
own `sxx_reg` (stated in `e^2/h`) — see `route_a_hallbar`.

Dual voltage-readout domain: in `:dual`, the reconstructed edge potentials live at the
cell-centre abscissae `x = (c - 1/2) hx`. For `:equipotential` contacts the contact
potential is constant along each contact, so the corner fluxes split unambiguously and
probes at `x = 0, Lx` (and `R2t`) are supported. For the current-driven contacts
(`:uniform_current`, `:custom_stream`) a corner reaction mixes the longitudinal edge
segment with the transverse contact segment and cannot be split from the dual
reactions alone; probes are therefore restricted to `hx/2 <= x <= Lx - hx/2`
(an `ArgumentError` is thrown outside), the endpoint entries of `phi_bot`/`phi_top`
are `NaN`, and `R2t` is `NaN`. Use `:primal` if contact-line potentials are needed.

Impossible drives fail loudly: current injection into nodes/regions that cannot carry
it (vacuum) throws, and a voltage-biased bar with zero through-conductance (open
circuit, `I_total == 0`) throws instead of returning infinite/garbage resistances.
"""
function solve_hallbar(
    cf::ConductivityField;
    x1::Real = cf.Lx / 3.0,
    x2::Real = 2.0 * cf.Lx / 3.0,
    x_hall::Real = 0.5 * (x1 + x2),
    formulation::Symbol = :auto,
    scheme::Symbol = :sg,
    contact_bc::Symbol = :equipotential,
    psi_profile = nothing,
    floating_probes::Union{Nothing,AbstractVector{FloatingProbe}} = nothing,
    sxx_reg::Real = 0.0,
    compute_current::Bool = false,
    V_bias::Real = 1.0,
    I_bias::Real = 1.0,
)::HallBarResult
    validate_passive(cf)
    sxx_reg >= 0 || throw(ArgumentError("sxx_reg must be non-negative"))
    x1f, x2f, xhf = Float64(x1), Float64(x2), Float64(x_hall)
    (0.0 <= x1f < x2f <= cf.Lx) || throw(ArgumentError("Require 0 <= x1 < x2 <= Lx"))
    (0.0 <= xhf <= cf.Lx) || throw(ArgumentError("Require 0 <= x_hall <= Lx"))

    form = if formulation === :auto
        (floating_probes === nothing && has_positive_determinant(cf; sxx_reg=sxx_reg)) ? :dual : :primal
    else
        formulation
    end

    if form === :dual
        floating_probes === nothing ||
            throw(ArgumentError("floating_probes is supported with formulation = :primal"))
        return _solve_hallbar_dual(cf, x1f, x2f, xhf;
                                   scheme=scheme, contact_bc=contact_bc,
                                   psi_profile=psi_profile, sxx_reg=Float64(sxx_reg),
                                   compute_current=compute_current, I_bias=Float64(I_bias))
    elseif form === :primal
        contact_bc === :custom_stream &&
            throw(ArgumentError("contact_bc = :custom_stream requires formulation = :dual"))
        return _solve_hallbar_primal(cf, x1f, x2f, xhf;
                                     scheme=scheme, contact_bc=contact_bc,
                                     floating_probes=floating_probes, sxx_reg=Float64(sxx_reg),
                                     compute_current=compute_current,
                                     V_bias=Float64(V_bias), I_bias=Float64(I_bias))
    else
        throw(ArgumentError("formulation must be :auto, :dual, or :primal, got :$formulation"))
    end
end

function _solve_hallbar_dual(
    cf::ConductivityField, x1::Float64, x2::Float64, x_hall::Float64;
    scheme::Symbol, contact_bc::Symbol, psi_profile,
    sxx_reg::Float64, compute_current::Bool, I_bias::Float64,
)::HallBarResult
    Nx, Ny = size(cf)
    hx, hy = cell_spacings(cf)
    nx, ny = Nx + 1, Ny + 1
    N = nx * ny
    @inline idx(i, j) = i + (j - 1) * nx

    if contact_bc in (:uniform_current, :custom_stream)
        lo = 0.5 * hx
        hi = cf.Lx - 0.5 * hx
        for (nm, xv) in (("x1", x1), ("x2", x2), ("x_hall", x_hall))
            # Decide in dimensionless grid units xi = x/hx (scale-free): the
            # supported interval is xi in [1/2, Nx - 1/2].
            xi = xv / hx
            (0.5 - GRID_TOL <= xi <= Nx - 0.5 + GRID_TOL) || throw(ArgumentError(
                "Dual current-driven readout ($contact_bc) does not support probe $nm=$xv outside " *
                "the cell-centre range [$lo, $hi]: corner reactions mix longitudinal and contact " *
                "segments and cannot be split from dual reactions alone. Move the probe inside " *
                "or use formulation=:primal for contact-line potentials."))
        end
    end

    rtxx, rtyy, rtxy, rtyx = dual_resistivity_field(cf; sxx_reg=sxx_reg)
    A0, max_pe, max_pe_bnd = assemble_bounded_fvm(rtxx, rtyy, rtxy, rtyx, hx, hy; scheme=scheme)

    is_dir = falses(N)
    dir_val = zeros(Float64, N)
    for i in 1:nx
        uB = idx(i, 1); uT = idx(i, ny)
        is_dir[uB] = true; dir_val[uB] = 0.0
        is_dir[uT] = true; dir_val[uT] = I_bias
    end

    if contact_bc === :equipotential
        # Natural zero-flux BC q_x = E_y = 0 on x = 0 and x = Lx automatically satisfied
    elseif contact_bc === :uniform_current
        for j in 2:ny-1
            f = (j - 1) / Ny
            uL = idx(1, j); uR = idx(nx, j)
            is_dir[uL] = true; dir_val[uL] = I_bias * f
            is_dir[uR] = true; dir_val[uR] = I_bias * f
        end
    elseif contact_bc === :custom_stream
        psi_profile === nothing && throw(ArgumentError("psi_profile required for :custom_stream"))
        for j in 2:ny-1
            y = (j - 1) * hy
            f = Float64(psi_profile(y, cf.Ly))
            uL = idx(1, j); uR = idx(nx, j)
            is_dir[uL] = true; dir_val[uL] = I_bias * f
            is_dir[uR] = true; dir_val[uR] = I_bias * f
        end
    else
        throw(ArgumentError("contact_bc must be :equipotential, :uniform_current, or :custom_stream"))
    end

    free_idx = findall(!, is_dir)
    rhs_free = -(A0[free_idx, is_dir] * dir_val[is_dir])
    A_ff, rhs_ff, n_filled = harmonic_fill_zero_rows(A0, free_idx, rhs_free, is_dir, dir_val, nx, ny)
    F = factor_or_explain(A_ff, "solve_hallbar(:dual)")
    psi = copy(dir_val)
    psi[free_idx] = F \ rhs_ff
    Psi = reshape(psi, nx, ny)

    # Exact conservative nodal dual reactions Q = A0 * psi.
    # For bottom edge y=0 (outward normal -y_hat): Q[i,1] = -int E_x dx = -(phi_left - phi_right).
    # For top    edge y=W (outward normal +y_hat): Q[i,ny] = +int E_x dx = +(phi_left - phi_right).
    Q = reshape(A0 * psi, nx, ny)

    # Check exact dual flux balance (sum of all reactions = 0)
    # Reconstruct exact edge potentials at x = 0, (0.5:1:Nx-0.5)*hx, Lx with phi(Lx, 0) = 0.
    rx = hy / hx
    has_sym_off = any(k -> rtxy[k] != -rtyx[k], eachindex(rtxy))

    # Vxy(c) = phi(x_c, W) - phi(x_c, 0) = -sum_j q_{x, (c,j)->(c+1,j)} at column-centre x_c = (c-0.5)*hx
    vxy_col = Vector{Float64}(undef, Nx)
    @inbounds for c in 1:Nx
        tot = 0.0
        for j in 1:ny
            txL = j <= Ny ? rtxx[c, j] : 0.0
            txR = j >= 2  ? rtxx[c, j-1] : 0.0
            hL  = j <= Ny ? 0.5 * (rtxy[c, j] - rtyx[c, j]) : 0.0
            hR  = j >= 2  ? 0.5 * (rtxy[c, j-1] - rtyx[c, j-1]) : 0.0
            g = rx * 0.5 * (txL + txR)
            ch = hL - hR
            auv, avu = edge_weights(g, ch, scheme)
            tot += auv * Psi[c, j] - avu * Psi[c + 1, j]
        end
        if has_sym_off
            for j in 1:Ny
                ts = 0.5 * (rtxy[c, j] + rtyx[c, j])
                ts == 0.0 && continue
                # Flux across vertical cut x = x_{c-0.5} from Q1 diagonal edges (c,j)-(c+1,j+1) and (c+1,j)-(c,j+1)
                tot += 0.5 * ts * ((Psi[c, j] - Psi[c + 1, j + 1]) - (Psi[c, j + 1] - Psi[c + 1, j]))
            end
        end
        vxy_col[c] = -tot
    end

    # Edge coordinate vector: [0, 0.5*hx, 1.5*hx, ..., (Nx-0.5)*hx, Lx] (length Nx+2)
    x_edge = Vector{Float64}(undef, Nx + 2)
    phi_bot = Vector{Float64}(undef, Nx + 2)
    phi_top = Vector{Float64}(undef, Nx + 2)
    x_edge[1] = 0.0
    x_edge[end] = cf.Lx
    @inbounds for c in 1:Nx
        x_edge[c + 1] = (c - 0.5) * hx
    end

    # Integrate backwards from right end x = Lx (phi_bot[end] = 0)
    # Note: for :equipotential, Q[nx, 1] + Q[nx, ny] = vxy_col[Nx] (since contact at x=Lx has Vxy=0).
    # For :uniform_current/:custom_stream, Vxy(Lx) is nonzero and given by sum_j (-Q_right)!
    phi_bot[end] = 0.0
    vxy_right = contact_bc === :equipotential ? 0.0 : (vxy_col[Nx] - (Q[nx, 1] + Q[nx, ny]))
    # Wait: check sign from discrete divergence theorem on column nx:
    # sum_{j=1}^{ny} Q[nx, j] = -sum_j I_{(Nx,j)->(nx,j)} = +vxy_col[Nx].
    # Thus Q[nx,1] + Q[nx,ny] + sum_{j=2}^{ny-1} Q[nx,j] = +vxy_col[Nx].
    # On x=Lx (outward +x), Q[nx,j] = -int q_x dy = -int E_y dy = +(phi_top_j - phi_bot_j)!
    # So phi(Lx, W) - phi(Lx, 0) = sum_{j=2}^{ny-1} Q[nx,j] (plus half-edge contributions already inside Q[nx,1], Q[nx,ny]).
    # Therefore integrating phi_top from phi_bot[end] + vxy_right keeps phi_top[c+1] - phi_bot[c+1] == vxy_col[c] exact!
    phi_top[end] = vxy_right
    phi_bot[Nx + 1] = phi_bot[end] - Q[nx, 1]
    phi_top[Nx + 1] = phi_top[end] + Q[nx, ny]
    @inbounds for c in (Nx - 1):-1:1
        phi_bot[c + 1] = phi_bot[c + 2] - Q[c + 1, 1]
        phi_top[c + 1] = phi_top[c + 2] + Q[c + 1, ny]
    end
    phi_bot[1] = phi_bot[2] - Q[1, 1]
    phi_top[1] = phi_top[2] + Q[1, ny]

    # Exact Kirchhoff loop check across all interior columns
    max_kvl = 0.0
    @inbounds for c in 1:Nx
        err = abs((phi_top[c + 1] - phi_bot[c + 1]) - vxy_col[c])
        err > max_kvl && (max_kvl = err)
    end
    kvl_res = max_kvl / max(abs(I_bias), 1e-30)

    pb1 = _interp1(x_edge, phi_bot, x1); pb2 = _interp1(x_edge, phi_bot, x2)
    pt1 = _interp1(x_edge, phi_top, x1); pt2 = _interp1(x_edge, phi_top, x2)
    Rxx_bot = (pb1 - pb2) / I_bias
    Rxx_top = (pt1 - pt2) / I_bias
    Rxx_sym = 0.5 * (Rxx_bot + Rxx_top)
    Rxy_x1  = (pt1 - pb1) / I_bias
    Rxy_x2  = (pt2 - pb2) / I_bias
    Rxy     = (_interp1(x_edge, phi_top, x_hall) - _interp1(x_edge, phi_bot, x_hall)) / I_bias
    R2t     = 0.5 * (phi_bot[1] + phi_top[1] - phi_bot[end] - phi_top[end]) / I_bias

    if contact_bc !== :equipotential
        # Endpoint (corner) potentials mix longitudinal and contact segments and are
        # not supported for current-driven dual readout (see solve_hallbar docs).
        # Interior cell-centre values above are unaffected (they are anchored at the
        # last cell centre through vxy_col, not through the corners).
        phi_bot[1] = NaN; phi_top[1] = NaN
        phi_bot[end] = NaN; phi_top[end] = NaN
        R2t = NaN
    end

    # Current is conserved identically in stream-function formulation
    I_cons = abs(sum(Q)) / max(sum(abs, Q), 1e-30)

    flux_x, flux_y = edge_fluxes_bounded(rtxx, rtyy, rtxy, rtyx, hx, hy, Psi; scheme=scheme)

    jx = nothing; jy = nothing
    curr_disc = NaN
    if compute_current
        jx = Matrix{Float64}(undef, Nx, Ny)
        jy = Matrix{Float64}(undef, Nx, Ny)
        @inbounds for j in 1:Ny, i in 1:Nx
            # jx = dpsi/dy, jy = -dpsi/dx averaged over the cell
            jx[i, j] = 0.5 * ((Psi[i, j + 1] - Psi[i, j]) + (Psi[i + 1, j + 1] - Psi[i + 1, j])) / hy
            jy[i, j] = -0.5 * ((Psi[i + 1, j] - Psi[i, j]) + (Psi[i + 1, j + 1] - Psi[i, j + 1])) / hx
        end
        curr_disc = _cut_discrepancy(jx, hy, I_bias)
    end

    return HallBarResult(
        Rxx_bot, Rxx_top, Rxx_sym, Rxy, Rxy_x1, Rxy_x2, R2t,
        I_bias, I_cons, kvl_res,
        :dual, scheme, contact_bc, x1, x2, x_hall,
        x_edge, phi_bot, phi_top, Psi, jx, jy, flux_x, flux_y, curr_disc, nothing,
        max_pe, max_pe_bnd, n_filled, resistance_unit(cf), Dict{String,Any}(),
    )
end

function _solve_hallbar_primal(
    cf::ConductivityField, x1::Float64, x2::Float64, x_hall::Float64;
    scheme::Symbol, contact_bc::Symbol,
    floating_probes::Union{Nothing,AbstractVector{FloatingProbe}},
    sxx_reg::Float64, compute_current::Bool, V_bias::Float64, I_bias::Float64,
)::HallBarResult
    Nx, Ny = size(cf)
    hx, hy = cell_spacings(cf)
    nx, ny = Nx + 1, Ny + 1
    N = nx * ny
    @inline idx(i, j) = i + (j - 1) * nx

    sxx = sxx_reg > 0 ? cf.sxx .+ sxx_reg : cf.sxx
    syy = sxx_reg > 0 ? cf.syy .+ sxx_reg : cf.syy
    A0, max_pe, max_pe_bnd = assemble_bounded_fvm(sxx, syy, cf.sxy, cf.syx, hx, hy; scheme=scheme)

    is_dir = falses(N)
    dir_val = zeros(Float64, N)
    rhs_all = zeros(Float64, N)

    if contact_bc === :equipotential
        for j in 1:ny
            uL = idx(1, j); uR = idx(nx, j)
            is_dir[uL] = true; dir_val[uL] = V_bias
            is_dir[uR] = true; dir_val[uR] = 0.0
        end
    elseif contact_bc === :uniform_current
        for j in 1:ny
            w = (j == 1 || j == ny) ? 0.5 * hy : hy
            rhs_all[idx(1, j)]  += I_bias * w / cf.Ly
            rhs_all[idx(nx, j)] -= I_bias * w / cf.Ly
        end
        pin = idx(nx, 1)
        is_dir[pin] = true; dir_val[pin] = 0.0
    else
        throw(ArgumentError("contact_bc must be :equipotential or :uniform_current for :primal"))
    end

    n_filled = 0
    probe_voltages = nothing

    # ---- Structural connectivity (decided on the coupling graph, never on a current
    # threshold, so a valid bar with tiny conductance is returned, not thrown) ----
    groups = Vector{Vector{Int}}()
    left_nodes = [idx(1, j) for j in 1:ny]; right_nodes = [idx(nx, j) for j in 1:ny]
    if contact_bc === :equipotential
        push!(groups, left_nodes); push!(groups, right_nodes)
    end
    if floating_probes !== nothing
        for pr in floating_probes
            j_edge = pr.edge === :bottom ? 1 : ny
            xi0 = pr.x_start / hx; xi1 = pr.x_end / hx
            push!(groups, [idx(i, j_edge) for i in 1:nx
                           if (i - 1) >= xi0 - GRID_TOL && (i - 1) <= xi1 + GRID_TOL])
        end
    end
    comp = coupling_components(A0, groups)
    zero_node = zero_coupling_nodes(A0)
    if contact_bc === :equipotential
        if comp[left_nodes[1]] != comp[right_nodes[1]]
            throw(ErrorException(
                "Open circuit in solve_hallbar(:primal, :equipotential): the coupling graph has " *
                "no path between the two current contacts (vacuum or a spanning insulating " *
                "barrier), so the through-conductance is exactly zero and four-terminal " *
                "resistances are undefined. Add a conducting path or a positive `sxx_reg` if a " *
                "regularised limit is intended."))
        end
    else
        # Solvability: every connected component must have zero net injected current,
        # except the one holding the pin.
        net = Dict{Int,Float64}(); absn = Dict{Int,Float64}()
        for u in 1:N
            rhs_all[u] == 0.0 && continue
            net[comp[u]] = get(net, comp[u], 0.0) + rhs_all[u]
            absn[comp[u]] = get(absn, comp[u], 0.0) + abs(rhs_all[u])
        end
        pinned = Set(comp[u] for u in 1:N if is_dir[u])
        for (c, v) in net
            c in pinned && continue
            if abs(v) > 1e-12 * absn[c]
                throw(ErrorException(
                    "Impossible current drive in solve_hallbar(:primal, :uniform_current): a " *
                    "connected component receives net current $v with no path to the drain " *
                    "(vacuum / spanning insulating barrier). Add a conducting path or a positive " *
                    "`sxx_reg` if a regularised limit is intended."))
            end
        end
    end
    # Floating conducting islands (no Dirichlet node, no net source) carry no current;
    # their potential offset is undetermined. Pin one node per island to 0 so the
    # system is nonsingular (currents unaffected). Zero-coupling nodes are left to
    # the harmonic fill.
    let pinned = Set(comp[u] for u in 1:N if is_dir[u]), seen = Set{Int}()
        for u in 1:N
            (is_dir[u] || zero_node[u]) && continue
            c = comp[u]
            (c in pinned || c in seen) && continue
            push!(seen, c)
            is_dir[u] = true; dir_val[u] = 0.0
        end
    end

    if floating_probes === nothing || isempty(floating_probes)
        free_idx = findall(!, is_dir)
        rhs_free = rhs_all[free_idx] - A0[free_idx, is_dir] * dir_val[is_dir]
        A_ff, rhs_ff, n_filled = harmonic_fill_zero_rows(A0, free_idx, rhs_free, is_dir, dir_val, nx, ny)
        F = factor_or_explain(A_ff, "solve_hallbar(:primal)")
        phi = copy(dir_val)
        phi[free_idx] = F \ rhs_ff
    else
        # Condense each floating equipotential probe C_k onto a single scalar DOF V_k (zero net current)
        dof_map = zeros(Int, N)
        probe_nodes = Vector{Vector{Int}}(undef, length(floating_probes))
        for (p, pr) in enumerate(floating_probes)
            j_edge = pr.edge === :bottom ? 1 : ny
            nodes = Int[]
            xi0 = pr.x_start / hx; xi1 = pr.x_end / hx    # grid units (scale-free)
            for i in 1:nx
                xi = Float64(i - 1)
                if xi >= xi0 - GRID_TOL && xi <= xi1 + GRID_TOL
                    u = idx(i, j_edge)
                    is_dir[u] && throw(ArgumentError("FloatingProbe $p overlaps Dirichlet contact node"))
                    dof_map[u] != 0 && throw(ArgumentError("FloatingProbe $p overlaps another floating probe"))
                    dof_map[u] = p
                    push!(nodes, u)
                end
            end
            isempty(nodes) && throw(ArgumentError("FloatingProbe $p covers no grid nodes"))
            probe_nodes[p] = nodes
        end
        ndof = length(floating_probes)
        for u in 1:N
            if !is_dir[u] && dof_map[u] == 0
                ndof += 1
                dof_map[u] = ndof
            end
        end
        # Build prolongation matrix P (N_free_like × ndof): phi_u = x[dof_map[u]]
        P_I = Int[]; P_J = Int[]; P_V = Float64[]
        sizehint!(P_I, N); sizehint!(P_J, N); sizehint!(P_V, N)
        for u in 1:N
            if !is_dir[u]
                push!(P_I, u); push!(P_J, dof_map[u]); push!(P_V, 1.0)
            end
        end
        P = sparse(P_I, P_J, P_V, N, ndof)
        A_red = P' * A0 * P
        rhs_red = P' * (rhs_all - A0[:, is_dir] * dir_val[is_dir])
        F = factor_or_explain(A_red, "solve_hallbar(:primal, floating_probes)")
        x_sol = F \ rhs_red
        phi = copy(dir_val)
        for u in 1:N
            !is_dir[u] && (phi[u] = x_sol[dof_map[u]])
        end
        probe_voltages = x_sol[1:length(floating_probes)]
    end

    Phi = reshape(phi, nx, ny)
    res = A0 * phi
    if contact_bc === :equipotential
        I_left = sum(res[idx(1, j)] for j in 1:ny)
        I_right = -sum(res[idx(nx, j)] for j in 1:ny)
        I_tot = 0.5 * (I_left + I_right)
        I_cons = abs(I_left - I_right) / max(abs(I_tot), floatmin(Float64))
        # Connectivity was established structurally above; a connected bar can still
        # return exactly zero current only in pathological cancellations, where no
        # resistance can be formed — fail loudly then (no magnitude threshold).
        abs(I_tot) > 0.0 || throw(ErrorException(
            "solve_hallbar(:primal, :equipotential): contacts are connected but the computed " *
            "current is exactly zero; four-terminal resistances are undefined."))
    else
        I_tot = I_bias
        I_cons = abs(res[idx(nx, 1)] + I_bias * 0.5 * hy / cf.Ly) / max(abs(I_tot), 1e-30)
    end

    flux_x, flux_y = edge_fluxes_bounded(sxx, syy, cf.sxy, cf.syx, hx, hy, Phi; scheme=scheme)
    # (Floating probes are excluded: a cut through a probe electrode legitimately
    # differs from I_bias by the net current into the partial electrode.)
    if contact_bc === :uniform_current && flux_x !== nothing && I_bias != 0.0 &&
       (floating_probes === nothing || isempty(floating_probes))
        # Diagnostic (not a decision): the imposed current must cross every transverse
        # cut of the conservative flux; report the worst relative deviation.
        for c in 1:Nx
            cut = sum(view(flux_x, c, :))
            I_cons = max(I_cons, abs(cut - I_bias) / abs(I_bias))
        end
    end

    x_edge = [(i - 1) * hx for i in 1:nx]
    phi_bot = vec(Phi[:, 1])
    phi_top = vec(Phi[:, ny])

    pb1 = _interp1(x_edge, phi_bot, x1); pb2 = _interp1(x_edge, phi_bot, x2)
    pt1 = _interp1(x_edge, phi_top, x1); pt2 = _interp1(x_edge, phi_top, x2)
    Rxx_bot = (pb1 - pb2) / I_tot
    Rxx_top = (pt1 - pt2) / I_tot
    Rxx_sym = 0.5 * (Rxx_bot + Rxx_top)
    Rxy_x1  = (pt1 - pb1) / I_tot
    Rxy_x2  = (pt2 - pb2) / I_tot
    Rxy     = (_interp1(x_edge, phi_top, x_hall) - _interp1(x_edge, phi_bot, x_hall)) / I_tot
    R2t     = 0.5 * (phi_bot[1] + phi_top[1] - phi_bot[end] - phi_top[end]) / I_tot
    kvl_res = abs((Rxx_bot - Rxx_top) - (Rxy_x2 - Rxy_x1))

    jx = nothing; jy = nothing
    curr_disc = NaN
    if compute_current
        jx = Matrix{Float64}(undef, Nx, Ny)
        jy = Matrix{Float64}(undef, Nx, Ny)
        @inbounds for j in 1:Ny, i in 1:Nx
            Ex = -0.5 * ((Phi[i + 1, j] - Phi[i, j]) + (Phi[i + 1, j + 1] - Phi[i, j + 1])) / hx
            Ey = -0.5 * ((Phi[i, j + 1] - Phi[i, j]) + (Phi[i + 1, j + 1] - Phi[i + 1, j])) / hy
            jx[i, j] = sxx[i, j] * Ex + cf.sxy[i, j] * Ey
            jy[i, j] = cf.syx[i, j] * Ex + syy[i, j] * Ey
        end
        curr_disc = _cut_discrepancy(jx, hy, I_tot)
    end

    return HallBarResult(
        Rxx_bot, Rxx_top, Rxx_sym, Rxy, Rxy_x1, Rxy_x2, R2t,
        I_tot, I_cons, kvl_res,
        :primal, scheme, contact_bc, x1, x2, x_hall,
        x_edge, phi_bot, phi_top, Phi, jx, jy, flux_x, flux_y, curr_disc, probe_voltages,
        max_pe, max_pe_bnd, n_filled, resistance_unit(cf), Dict{String,Any}(),
    )
end

"""
    solve_hallbar_dual_check(cf::ConductivityField; kwargs...)
        -> (; dual, primal, diff_Rxx_bot, diff_Rxx_top, diff_Rxx_sym, diff_Rxy)

Solve the same Hall bar in BOTH `:dual` (stream function) and `:primal` (potential)
formulations and report their discrepancy as an a posteriori discretisation diagnostic.
"""
function solve_hallbar_dual_check(cf::ConductivityField; kwargs...)
    rd = solve_hallbar(cf; formulation=:dual, kwargs...)
    rp = solve_hallbar(cf; formulation=:primal, kwargs...)
    return (
        dual = rd,
        primal = rp,
        diff_Rxx_bot = abs(rd.Rxx_bot - rp.Rxx_bot),
        diff_Rxx_top = abs(rd.Rxx_top - rp.Rxx_top),
        diff_Rxx_sym = abs(rd.Rxx_sym - rp.Rxx_sym),
        diff_Rxy     = abs(rd.Rxy     - rp.Rxy),
    )
end

function _make_periodic_result(seff::Matrix{Float64}, max_pe::Float64,
                               formulation::Symbol, scheme::Symbol, units::Symbol)
    det_s = seff[1, 1] * seff[2, 2] - seff[1, 2] * seff[2, 1]
    reff = det_s > 0.0 ? [seff[2, 2] -seff[1, 2]; -seff[2, 1] seff[1, 1]] ./ det_s : fill(NaN, 2, 2)
    sxx = 0.5 * (seff[1, 1] + seff[2, 2])
    sxy = 0.5 * (seff[1, 2] - seff[2, 1])
    rxx = 0.5 * (reff[1, 1] + reff[2, 2])
    rxy = 0.5 * (reff[1, 2] - reff[2, 1])
    scale = max(hypot(sxx, sxy), 1e-30)
    aniso = hypot(seff[1, 1] - seff[2, 2], seff[1, 2] + seff[2, 1]) / scale
    return PeriodicResult(seff, reff, sxx, sxy, rxx, rxy, aniso, max_pe, formulation, scheme, units,
                          Dict{String,Any}())
end

"""
    solve_periodic(cf::ConductivityField;
                   formulation = :primal, scheme = :sg, sxx_reg = 0.0) -> PeriodicResult

Compute the effective 2×2 conductivity and resistivity tensors of a periodic cell `[0, Lx] × [0, Ly]`.
  - `formulation = :primal` (default): solves `-div(sigma (E0 - grad phi_per)) = 0`.
  - `formulation = :dual`: solves `-div(rho_tilde (F0 - grad psi_per)) = 0` and inverts `rho_eff`.
  - `scheme = :sg` (default, Scharfetter–Gummel FVM), `:central` (central 5-pt FVM),
    or `:q1` (unstabilised bilinear Q1 FEM).
"""
function solve_periodic(
    cf::ConductivityField;
    formulation::Symbol = :primal,
    scheme::Symbol = :sg,
    sxx_reg::Real = 0.0,
)::PeriodicResult
    validate_passive(cf)
    reg = Float64(sxx_reg)
    reg >= 0 || throw(ArgumentError("sxx_reg must be non-negative"))
    hx, hy = cell_spacings(cf)

    if formulation === :primal
        sxx = reg > 0 ? cf.sxx .+ reg : cf.sxx
        syy = reg > 0 ? cf.syy .+ reg : cf.syy
        if scheme === :q1
            seff = solve_periodic_q1(sxx, syy, cf.sxy, cf.syx, hx, hy)
            return _make_periodic_result(seff, NaN, :primal, :q1, cf.units)
        else
            seff, max_pe = solve_periodic_fvm(sxx, syy, cf.sxy, cf.syx, hx, hy; scheme=scheme)
            return _make_periodic_result(seff, max_pe, :primal, scheme, cf.units)
        end
    elseif formulation === :dual
        rtxx, rtyy, rtxy, rtyx = dual_resistivity_field(cf; sxx_reg=reg)
        if scheme === :q1
            rteff = solve_periodic_q1(rtxx, rtyy, rtxy, rtyx, hx, hy)
            max_pe = NaN
        else
            rteff, max_pe = solve_periodic_fvm(rtxx, rtyy, rtxy, rtyx, hx, hy; scheme=scheme)
        end
        # Un-rotate: rho_tilde = eps^T * rho * eps => rho = eps * rho_tilde * eps^T
        # With eps = [0 1; -1 0]: eps * [a b; c d] * eps^T = [d -c; -b a]
        reff = [rteff[2, 2] -rteff[2, 1]; -rteff[1, 2] rteff[1, 1]]
        det_r = reff[1, 1] * reff[2, 2] - reff[1, 2] * reff[2, 1]
        seff = [reff[2, 2] -reff[1, 2]; -reff[2, 1] reff[1, 1]] ./ det_r
        return _make_periodic_result(seff, max_pe, :dual, scheme, cf.units)
    else
        throw(ArgumentError("formulation must be :primal or :dual, got :$formulation"))
    end
end

"""
    solve_periodic_dual_check(cf::ConductivityField; scheme=:sg, sxx_reg=0.0)
        -> (; primal, dual, diff_sxx, diff_sxy, diff_rxx, diff_rxy)

Solve the periodic-box effective tensor with both `:primal` and `:dual` formulations.
At `B = 0`, `dual.sigma_xx <= sigma_eff <= primal.sigma_xx` (complementary variational bounds).
"""
function solve_periodic_dual_check(cf::ConductivityField; scheme::Symbol = :sg, sxx_reg::Real = 0.0)
    rp = solve_periodic(cf; formulation=:primal, scheme=scheme, sxx_reg=sxx_reg)
    rd = solve_periodic(cf; formulation=:dual,   scheme=scheme, sxx_reg=sxx_reg)
    return (
        primal = rp,
        dual = rd,
        diff_sxx = abs(rp.sigma_xx - rd.sigma_xx),
        diff_sxy = abs(rp.sigma_xy - rd.sigma_xy),
        diff_rxx = abs(rp.rho_xx   - rd.rho_xx),
        diff_rxy = abs(rp.rho_xy   - rd.rho_xy),
    )
end
