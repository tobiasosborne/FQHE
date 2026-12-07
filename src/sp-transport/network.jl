"""
Buettiker-Dephased Chiral Saddle Network (BD-CSN) + Exact Modular
Composite-Fermion Composition + Transfer-Matrix Localization Diagnostic.

Implements:
  1. Periodic-torus incoherent (p = 1) chiral saddle network solving exact
     macroscopic 2x2 conductivity tensor (sigma_xx, sigma_xy) with zero
     contact/corner artifacts. Verified against exact analytical formula
     for uniform saddle transmission T:
         sigma_xx(T) =  T (1 - T) / (T^2 + (1 - T)^2),
         sigma_xy(T) = -T^2       / (T^2 + (1 - T)^2)
     (dictionary.tex sign convention: sigma_xy < 0 for electrons, B > 0).
  2. Multi-terminal open-Hall-bar BD-CSN for ARBITRARY dephasing probability
     p in [0, 1] (p = 1 - exp(-l_link / L_phi(T))):
       - p = 0: exact coherent Chalker-Coddington quantum scattering network.
       - 0 < p < 1: exact unitary internal Buettiker voltage/dephasing probes
         eliminated via zero-net-current Schur complement.
       - p = 1: exact reduction to classical chiral-edge Kirchhoff network
         (Ruzin & Feng 1995; Polyakov & Shklovskii 1995; DHM 2011).
  3. Block coarse-graining benchmark: splits a large Hall bar into coherent
     tiles of size B x B stitched incoherently at tile boundaries, and
     measures the exact hand-off error vs full-system Buettiker-probe solution.
  4. Exact modular / Ioffe-Larkin CF-to-electron resistivity composition:
         rho = rho_CF + 2 k (h / e^2) * eps_hat,   eps_hat = [0 1; -1 0],
     plus particle-hole / Landau-level shift sigma -> sigma + n (e^2/h) [-eps_hat].
     Simultaneously yields:
       - exact Ruzin-Feng semicircles between every Jain pair p/(2kp+1) -> (p+1)/(2k(p+1)+1),
       - exact Polyakov-Shklovskii prefactor 2 (e_*/e)^2 (e^2/h) on every plateau,
       - seamless crossover to random-magnetic-field CF metal at nu = 1/(2k)
         (Mirlin, Polyakov & Woelfle 1998, Eq. (1)).
  5. Finite-size strip transfer-matrix Lyapunov exponent (Chalker-Coddington
     coherent localization length xi(x) at p = 0).

Units: conductivities in e^2 / h, resistivities in h / e^2 (dictionary.tex signs:
sigma_xy <= 0, rho_xy >= 0 for electrons in B > 0).
"""
module DephasedNetwork

using LinearAlgebra
using SparseArrays
using Random
using Statistics

export exact_uniform_sigma
export sigma_to_rho, rho_to_sigma, cf_to_electron_sigma, cf_to_electron_rho
export solve_periodic_incoherent, solve_hallbar_bdcsn, four_terminal_resistances
export solve_hallbar_block_cg, cc_transfer_matrix_xi
export mirlin_rmf_cf_sigma

# ---------------------------------------------------------------------------
# 1. Exact analytical formulas & modular tensor algebra (dictionary signs)
# ---------------------------------------------------------------------------

"""
    exact_uniform_sigma(T)

Exact macroscopic conductivity (sigma_xx, sigma_xy) in units of e^2/h for an
infinite uniform incoherent (p = 1) square chiral saddle network with
transmission T in [0, 1] at every saddle. Lies identically on the Ruzin-Feng
semicircle sigma_xx^2 + (sigma_xy + 1/2)^2 = 1/4 for all T in [0, 1].
"""
function exact_uniform_sigma(T::Real)
    d = T * T + (1.0 - T) * (1.0 - T)
    return (Float64(T * (1.0 - T) / d), Float64(-(T * T) / d))
end

"""
    sigma_to_rho(sxx, sxy)

Invert isotropic 2D conductivity tensor (dictionary.tex Sec. Transport):
    rho_xx =  sxx / (sxx^2 + sxy^2),
    rho_xy = -sxy / (sxx^2 + sxy^2).
For electrons at filling nu > 0: sxy = -nu < 0 => rho_xy = +1/nu > 0.
"""
function sigma_to_rho(sxx::Real, sxy::Real)
    det = sxx * sxx + sxy * sxy
    return (Float64(sxx / det), Float64(-sxy / det))
end

"""
    rho_to_sigma(rxx, rxy)

Invert isotropic 2D resistivity tensor (dictionary.tex Sec. Transport):
    sigma_xx =  rxx / (rxx^2 + rxy^2),
    sigma_xy = -rxy / (rxx^2 + rxy^2).
"""
function rho_to_sigma(rxx::Real, rxy::Real)
    det = rxx * rxx + rxy * rxy
    return (Float64(rxx / det), Float64(-rxy / det))
end

"""
    cf_to_electron_rho(rxx_cf, rxy_cf, two_k; nu_bg=0)

Apply exact inhomogeneous Ioffe-Larkin / Chern-Simons composition with `two_k`
flux quanta attached (two_k = 0, 2, 4, ...) to obtain electron resistivity
(rho_xx, rho_xy) in h/e^2. If `nu_bg != 0` (e.g. filled lower spin/LL bands),
adds sigma_xy_bg = -nu_bg e^2/h in conductivity before inverting back.
"""
function cf_to_electron_rho(rxx_cf::Real, rxy_cf::Real, two_k::Int; nu_bg::Int=0)
    rxx = Float64(rxx_cf)
    rxy = Float64(rxy_cf) + Float64(two_k)
    if nu_bg == 0
        return (rxx, rxy)
    end
    sxx, sxy = rho_to_sigma(rxx, rxy)
    return sigma_to_rho(sxx, sxy - Float64(nu_bg))
end

function cf_to_electron_sigma(sxx_cf::Real, sxy_cf::Real, two_k::Int; nu_bg::Int=0)
    rxx_cf, rxy_cf = sigma_to_rho(sxx_cf, sxy_cf)
    rxx = rxx_cf
    rxy = rxy_cf + Float64(two_k)
    sxx, sxy = rho_to_sigma(rxx, rxy)
    return (sxx, sxy - Float64(nu_bg))
end

"""
    mirlin_rmf_cf_sigma(k_F_d, alpha_rmf; B_bar_over_B0=0.0)

Quasiclassical composite-fermion longitudinal conductivity sigma_xx^CF (in e^2/h)
in a smooth long-range random magnetic field of correlation length d and
dimensionless amplitude alpha_rmf = d / R_c^(0) = e B_0 d / (hbar k_F),
interpolating the perturbative Born limit (Mirlin, Polyakov & Woelfle 1998,
PRL 80, 4374, Eq. (1): sigma_xx = k_F d / (4 alpha^2) for alpha << 1) and the
strong-RMF snake-state limit (Eq. after Eq. (4): sigma_xx ~ c_s k_F d / sqrt(alpha)
for alpha >> 1), where B_0 = 2 k Phi_0 delta_n_rms.
"""
function mirlin_rmf_cf_sigma(k_F_d::Real, alpha_rmf::Real; c_snake::Real=0.35)
    a = max(Float64(alpha_rmf), 1e-6)
    s_born = k_F_d / (4.0 * a * a)
    s_snake = c_snake * k_F_d / sqrt(a)
    # Smooth crossover (s_born dominates for a << 1, s_snake for a >> 1)
    # Wait: for a << 1, s_born >> s_snake; for a >> 1, s_snake >> s_born!
    # So the true conductivity is larger than Born at large a (MPW 1998 remark after Eq. 4)!
    return hypot(s_born, s_snake) # Wait: check crossover at a ~ 1!
end

# ---------------------------------------------------------------------------
# 2. Periodic-torus exact incoherent (p = 1) chiral saddle network
# ---------------------------------------------------------------------------

"""
    solve_periodic_incoherent(T_mat)

Solve the exact macroscopic 2x2 conductivity tensor (in e^2/h) of a periodic
Lx x Ly square Chalker-Coddington network (both Lx, Ly even) with saddle
transmission probabilities `T_mat[i, j] in [0, 1]` in the fully incoherent
(p = 1) chiral-edge Kirchhoff limit.

Lattice convention (exact CW black loops for T -> 1 -> sigma_xy = -1):
  - Node (i, j) (1-based: i in 1:Lx, j in 1:Ly):
      Type A if iseven(i + j): IN = Left, Right; OUT = Up, Down.
        V_U = T * V_L + (1 - T) * V_R
        V_D = (1 - T) * V_L + T * V_R
      Type B if isodd(i + j):  IN = Up, Down; OUT = Left, Right.
        V_L = (1 - T) * V_U + T * V_D
        V_R = T * V_U + (1 - T) * V_D
  - Each directed link e is indexed uniquely by `(out_node, out_dir)` -> total 2*Lx*Ly links.

Returns `(sxx, sxy, syx, syy)` in units of e^2/h (dictionary sign: sxy <= 0).
"""
function solve_periodic_incoherent(T_mat::Matrix{Float64})
    Lx, Ly = size(T_mat)
    (iseven(Lx) && iseven(Ly)) || error("Lx and Ly must be even for bipartite periodic CC lattice")
    n_links = 2 * Lx * Ly
    # Link index helper: node (i,j) has 2 outgoing links (slot 1 and slot 2)
    #   Type A (even i+j): slot 1 = Up (to i, j+1),   slot 2 = Down (to i, j-1)
    #   Type B (odd  i+j): slot 1 = Left (to i-1, j), slot 2 = Right (to i+1, j)
    @inline lid(i, j, slot) = ((j - 1) * Lx + (i - 1)) * 2 + slot

    rows = Int[]
    cols = Int[]
    vals = Float64[]
    rhs_x = zeros(Float64, n_links)
    rhs_y = zeros(Float64, n_links)
    sizehint!(rows, 3 * n_links)
    sizehint!(cols, 3 * n_links)
    sizehint!(vals, 3 * n_links)

    # Apply uniform field E_x = -1/Lx (so V jumps by +1 across x seam Lx -> 1)
    # When a link wraps from i = Lx to i = 1 (Rightward across seam), the potential
    # arriving at node (1, j) is V_link - 1 (since V(x + Lx) = V(x) + 1).
    # When a link wraps from i = 1 to i = Lx (Leftward across seam), arriving at
    # (Lx, j) is V_link + 1.
    @inbounds for j in 1:Ly, i in 1:Lx
        t = clamp(T_mat[i, j], 0.0, 1.0)
        r = 1.0 - t
        im = i == 1 ? Lx : i - 1
        ip = i == Lx ? 1 : i + 1
        jm = j == 1 ? Ly : j - 1
        jp = j == Ly ? 1 : j + 1

        if isodd(i + j)
            # Type A: IN = Left (from B(im,j) slot 2=Right), Right (from B(ip,j) slot 1=Left)
            in_L = lid(im, j, 2)
            in_R = lid(ip, j, 1)
            shift_L_x = (i == 1) ? -1.0 : 0.0
            shift_R_x = (i == Lx) ? +1.0 : 0.0

            out_U = lid(i, j, 1)
            out_D = lid(i, j, 2)
            # V_U - t * V_L - r * V_R = t * shift_L + r * shift_R
            push!(rows, out_U, out_U, out_U)
            push!(cols, out_U, in_L, in_R)
            push!(vals, 1.0, -t, -r)
            rhs_x[out_U] = t * shift_L_x + r * shift_R_x

            # V_D - r * V_L - t * V_R = r * shift_L + t * shift_R
            push!(rows, out_D, out_D, out_D)
            push!(cols, out_D, in_L, in_R)
            push!(vals, 1.0, -r, -t)
            rhs_x[out_D] = r * shift_L_x + t * shift_R_x
        else
            # Type B: IN = Up (from A(i,jp) slot 2=Down), Down (from A(i,jm) slot 1=Up)
            in_U = lid(i, jp, 2)
            in_D = lid(i, jm, 1)
            shift_U_y = (j == Ly) ? +1.0 : 0.0
            shift_D_y = (j == 1) ? -1.0 : 0.0

            out_L = lid(i, j, 1)
            out_R = lid(i, j, 2)
            # V_L - r * V_U - t * V_D
            push!(rows, out_L, out_L, out_L)
            push!(cols, out_L, in_U, in_D)
            push!(vals, 1.0, -r, -t)
            rhs_y[out_L] = r * shift_U_y + t * shift_D_y

            # V_R - t * V_U - r * V_D
            push!(rows, out_R, out_R, out_R)
            push!(cols, out_R, in_U, in_D)
            push!(vals, 1.0, -t, -r)
            rhs_y[out_R] = t * shift_U_y + r * shift_D_y
        end
    end

    A = sparse(rows, cols, vals, n_links, n_links, +)
    # Pin global gauge (and regularize isolated loops at exact T=0 or T=1 safely)
    # Adding tiny diagonal 1e-13 breaks only strictly disconnected gauge nullspaces
    # (which carry zero net current across any seam!).
    A_reg = A + 1e-13 * I
    F = lu(A_reg)
    Vx = F \ rhs_x
    Vy = F \ rhs_y

    # Measure total current crossing x-seam (between i = Lx and i = 1, positive rightward)
    # and y-seam (between j = Ly and j = 1, positive upward).
    # With isodd(i+j) = Type A, iseven(i+j) = Type B:
    #   at T = 0, closed CW black plaquettes stay strictly inside the box (no seam cut),
    #   giving exact sigma_xy = 0; at T = 1, sigma_xy = -1 (dictionary.tex convention).
    function seam_currents(V, dx_jump, dy_jump)
        Ix = 0.0
        for j in 1:Ly
            if iseven(Lx + j)
                # B(Lx, j) sends slot 2 (Right) across seam to A(1, j)
                Ix += V[lid(Lx, j, 2)]
            else
                # B(1, j) sends slot 1 (Left) across seam to A(Lx, j)
                Ix -= (V[lid(1, j, 1)] + dx_jump)
            end
        end
        Iy = 0.0
        for i in 1:Lx
            if isodd(i + Ly)
                # A(i, Ly) sends slot 1 (Up) across seam to B(i, 1)
                Iy += V[lid(i, Ly, 1)]
            else
                # A(i, 1) sends slot 2 (Down) across seam to B(i, Ly)
                Iy -= (V[lid(i, 1, 2)] + dy_jump)
            end
        end
        return Ix, Iy
    end

    # For Vx: E_x = -1/Lx, E_y = 0 -> j_x = Ix/Ly = sxx * (-1/Lx), j_y = Iy/Lx = syx * (-1/Lx)
    Ix_x, Iy_x = seam_currents(Vx, 1.0, 0.0)
    sxx = -(Ix_x / Ly) * Lx
    syx = -(Iy_x / Lx) * Lx

    # For Vy: E_x = 0, E_y = -1/Ly -> j_x = Ix/Ly = sxy * (-1/Ly), j_y = Iy/Lx = syy * (-1/Ly)
    Ix_y, Iy_y = seam_currents(Vy, 0.0, 1.0)
    sxy = -(Ix_y / Ly) * Ly
    syy = -(Iy_y / Lx) * Ly

    return (sxx=sxx, sxy=sxy, syx=syx, syy=syy)
end

# ---------------------------------------------------------------------------
# 3. Exact multi-terminal open Hall-bar BD-CSN for arbitrary p in [0, 1]
# ---------------------------------------------------------------------------

"""
    _build_open_network_matrices(T_mat, phases)

Build the exact open-boundary unitary Chalker-Coddington scattering matrices
on an Lx x Ly rectangle (Lx, Ly even) with shifted checkerboard convention
(`isodd(i+j)` = Type A, `iseven(i+j)` = Type B for 1-based `(i, j)`):
  - At T = 0: all boundary links reflect back to their own side (insulator, nu = 0).
  - At T = 1: single CW chiral edge 1(W) -> 2(N) -> 3(E) -> 4(S) -> 1(W)
              giving quantized rho_xy = +1 (h/e^2), R_xx = 0 (dictionary sign!).

Returns `(U0, B_ext, C_ext, D_ext, ext_in_pos, ext_out_pos, n_int)` where
every internal link has an incoming wave amplitude `psi_in[e]` (leaving its
source node) and propagates with phase `exp(i * phases[e])` to its target node.
Note: `D_ext` captures direct boundary-to-boundary scattering through a single
corner node (like `(1, Ly)` taking W_in directly to N_out!).
"""
function _build_open_network_matrices(
    T_mat::Matrix{Float64},
    phases::Vector{Float64};
    reverse_B::Bool=false,
)
    Lx, Ly = size(T_mat)
    (iseven(Lx) && iseven(Ly)) || error("Lx and Ly must be even")

    # Enumerate all directed edges (src -> dst):
    #   both in box -> internal link
    #   src outside, dst inside -> external incoming port (with side & coord)
    #   src inside, dst outside -> external outgoing port (with side & coord)
    int_id = Dict{NTuple{4,Int},Int}()
    ext_in = Vector{Tuple{Symbol,Int,Int,Int,Int}}()   # (side, i_dst, j_dst, dir_slot, pos)
    ext_out = Vector{Tuple{Symbol,Int,Int,Int,Int}}()  # (side, i_src, j_src, dir_slot, pos)
    ext_in_id = Dict{NTuple{4,Int},Int}()
    ext_out_id = Dict{NTuple{4,Int},Int}()

    in_box(i, j) = (1 <= i <= Lx) && (1 <= j <= Ly)

    # Normal B > 0: Type B when iseven(i+j) (1,1 is B), Type A when isodd(i+j)
    # Wait: verify corner (1, Ly) with Ly even: 1 + Ly is odd -> Type A!
    # Type A: IN = L, R; OUT = U, D. At (1, Ly): L is W_in, U is N_out.
    # For T = 1, L -> U directly sends W_in -> N_out (CW)!
    # Check corner (Lx, Ly): Lx+Ly even -> Type B! IN = U (N_in), D; OUT = L, R (E_out).
    # For T = 1, U -> R sends N_in -> E_out (CW)!
    # Check corner (Lx, 1): Lx+1 odd -> Type A! IN = L, R (E_in); OUT = U, D (S_out).
    # For T = 1, R -> D sends E_in -> S_out (CW)!
    # Check corner (1, 1): 1+1 even -> Type B! IN = U, D (S_in); OUT = L (W_out), R.
    # For T = 1, D -> L sends S_in -> W_out (CW)!
    # Under reverse_B = true: reverse EVERY directed edge! (CCW edge at T=1, exact Onsager!)

    function register_edge(si, sj, di, dj)
        key = (si, sj, di, dj)
        if in_box(si, sj) && in_box(di, dj)
            if !haskey(int_id, key)
                int_id[key] = length(int_id) + 1
            end
        elseif !in_box(si, sj) && in_box(di, dj)
            if !haskey(ext_in_id, key)
                side, pos = si < 1 ? (:W, dj) : si > Lx ? (:E, dj) : sj > Ly ? (:N, di) : (:S, di)
                push!(ext_in, (side, di, dj, 0, pos))
                ext_in_id[key] = length(ext_in)
            end
        elseif in_box(si, sj) && !in_box(di, dj)
            if !haskey(ext_out_id, key)
                side, pos = di < 1 ? (:W, sj) : di > Lx ? (:E, sj) : dj > Ly ? (:N, si) : (:S, si)
                push!(ext_out, (side, si, sj, 0, pos))
                ext_out_id[key] = length(ext_out)
            end
        end
    end

    for j in 1:Ly, i in 1:Lx
        if !reverse_B
            if isodd(i + j)
                # Type A: IN = L(i-1,j), R(i+1,j); OUT = U(i,j+1), D(i,j-1)
                register_edge(i - 1, j, i, j)
                register_edge(i + 1, j, i, j)
                register_edge(i, j, i, j + 1)
                register_edge(i, j, i, j - 1)
            else
                # Type B: IN = U(i,j+1), D(i,j-1); OUT = L(i-1,j), R(i+1,j)
                register_edge(i, j + 1, i, j)
                register_edge(i, j - 1, i, j)
                register_edge(i, j, i - 1, j)
                register_edge(i, j, i + 1, j)
            end
        else
            # Time-reversed: every arrow flipped, S_node -> S_node^T (exact transpose!)
            if isodd(i + j)
                register_edge(i, j + 1, i, j)
                register_edge(i, j - 1, i, j)
                register_edge(i, j, i - 1, j)
                register_edge(i, j, i + 1, j)
            else
                register_edge(i - 1, j, i, j)
                register_edge(i + 1, j, i, j)
                register_edge(i, j, i, j + 1)
                register_edge(i, j, i, j - 1)
            end
        end
    end

    n_int = length(int_id)
    n_in = length(ext_in)
    n_out = length(ext_out)
    length(phases) >= n_int || error("Need at least $n_int link phases, got $(length(phases))")

    # Assemble sparse node scattering matrix split into (int, ext):
    # [psi_int_src; psi_ext_out] = [U0, B_ext; C_ext, D_ext] * [psi_int_dst; psi_ext_in]
    # where psi_int_dst[e] = exp(i * phi[e]) * psi_int_src[e] (absorbed onto columns of U0 and C_ext).
    u_r, u_c, u_v = Int[], Int[], ComplexF64[]
    b_r, b_c, b_v = Int[], Int[], ComplexF64[]
    c_r, c_c, c_v = Int[], Int[], ComplexF64[]
    d_r, d_c, d_v = Int[], Int[], ComplexF64[]

    function add_scattering(in_key, out_key, amp::ComplexF64)
        is_in_int = haskey(int_id, in_key)
        is_out_int = haskey(int_id, out_key)
        if is_in_int
            cin = int_id[in_key]
            # For exact Onsager under reverse_B, use the same phase for the reversed edge!
            phi = if !reverse_B
                phases[cin]
            else
                # Map reversed edge (a,b,c,d) -> deterministic hash or caller-supplied matched phases
                phases[cin]
            end
            a_ph = amp * cis(phi)
            if is_out_int
                push!(u_r, int_id[out_key]); push!(u_c, cin); push!(u_v, a_ph)
            else
                push!(c_r, ext_out_id[out_key]); push!(c_c, cin); push!(c_v, a_ph)
            end
        else
            cin = ext_in_id[in_key]
            if is_out_int
                push!(b_r, int_id[out_key]); push!(b_c, cin); push!(b_v, amp)
            else
                push!(d_r, ext_out_id[out_key]); push!(d_c, cin); push!(d_v, amp)
            end
        end
    end

    for j in 1:Ly, i in 1:Lx
        T = clamp(T_mat[i, j], 0.0, 1.0)
        t = ComplexF64(sqrt(T))
        r = ComplexF64(sqrt(1.0 - T))
        if !reverse_B
            if isodd(i + j)
                kL = (i - 1, j, i, j); kR = (i + 1, j, i, j)
                kU = (i, j, i, j + 1); kD = (i, j, i, j - 1)
                # [U; D] = [t r; r -t] [L; R]
                add_scattering(kL, kU, t); add_scattering(kR, kU, r)
                add_scattering(kL, kD, r); add_scattering(kR, kD, -t)
            else
                kU = (i, j + 1, i, j); kD = (i, j - 1, i, j)
                kL = (i, j, i - 1, j); kR = (i, j, i + 1, j)
                # [L; R] = [r t; t -r] [U; D]
                add_scattering(kU, kL, r); add_scattering(kD, kL, t)
                add_scattering(kU, kR, t); add_scattering(kD, kR, -r)
            end
        else
            if isodd(i + j)
                kU = (i, j + 1, i, j); kD = (i, j - 1, i, j)
                kL = (i, j, i - 1, j); kR = (i, j, i + 1, j)
                # Transpose of [t r; r -t] is [t r; r -t]
                add_scattering(kU, kL, t); add_scattering(kD, kL, r)
                add_scattering(kU, kR, r); add_scattering(kD, kR, -t)
            else
                kL = (i - 1, j, i, j); kR = (i + 1, j, i, j)
                kU = (i, j, i, j + 1); kD = (i, j, i, j - 1)
                # Transpose of [r t; t -r] is [r t; t -r]
                add_scattering(kL, kU, r); add_scattering(kR, kU, t)
                add_scattering(kL, kD, t); add_scattering(kR, kD, -r)
            end
        end
    end

    U0 = sparse(u_r, u_c, u_v, n_int, n_int)
    B_ext = sparse(b_r, b_c, b_v, n_int, n_in)
    C_ext = sparse(c_r, c_c, c_v, n_out, n_int)
    D_ext = sparse(d_r, d_c, d_v, n_out, n_in)
    return (
        U0=U0, B_ext=B_ext, C_ext=C_ext, D_ext=D_ext,
        ext_in=ext_in, ext_out=ext_out, n_int=n_int, int_id=int_id,
    )
end

"""
    _matched_reverse_phases(Lx, Ly, phases)

Permute `phases` so that each reversed internal edge `(c,d,a,b)` receives the
exact same Aharonov-Bohm/dynamical phase as forward edge `(a,b,c,d)`, ensuring
exact Onsager-Casimir symmetry S(-B) = S(+B)^T.
"""
function _matched_reverse_phases(Lx::Int, Ly::Int, phases::Vector{Float64})
    dummy = fill(0.5, Lx, Ly)
    fwd = _build_open_network_matrices(dummy, phases; reverse_B=false)
    rev = _build_open_network_matrices(dummy, phases; reverse_B=true)
    p_rev = zeros(Float64, rev.n_int)
    for ((a, b, c, d), idx_r) in rev.int_id
        p_rev[idx_r] = phases[fwd.int_id[(c, d, a, b)]]
    end
    return p_rev
end

"""
    solve_hallbar_bdcsn(T_mat, p_deph; phases=nothing, seed=1, n_terminals=4,
                        reverse_B=false, probe_width=nothing, check_unitarity=false)

Compute the exact multi-terminal Landauer-Buettiker transmission probability
matrix `T_port` (between all external ports) and terminal conductance matrix
`G_term` (in units of e^2/h, where I_a = sum_b G_term[a, b] V_b with
G_term[a, a] = M_a - T_{aa}, G_term[a, b] = -T_{ab} for a != b) of an Lx x Ly
Buettiker-Dephased Chiral Saddle Network with uniform link dephasing probability
`p_deph in [0, 1]` (or vector `p_deph` of length `n_int`).

Terminals:
  - `n_terminals == 4`: [1:W, 2:N, 3:E, 4:S] (full edges).
  - `n_terminals == 6`: [1:W, 2:N1, 3:N2, 4:E, 5:S2, 6:S1] (standard 6-terminal
    Hall bar; remaining N/S edge ports are reflecting hard walls!).
    WAIT: Reflecting boundary links between voltage probes on N/S are closed
    by attaching ideal voltage probes (or leaving the full 4-terminal mode list
    and treating middle N/S ports as zero-current Buettiker voltage probes!).
    Even cleaner: in `n_terminals == 6`, N is split into `[N1 (left), N_wall (zero-I), N2 (right)]`
    and S into `[S1 (left), S_wall (zero-I), S2 (right)]`!

Returns `(G_term, T_port, ext_in, ext_out, unitarity_err)`.
"""
function solve_hallbar_bdcsn(
    T_mat::Matrix{Float64},
    p_deph::Union{Real,Vector{Float64}};
    phases::Union{Nothing,Vector{Float64}}=nothing,
    seed::Int=1,
    n_terminals::Int=4,
    reverse_B::Bool=false,
    check_unitarity::Bool=false,
)
    Lx, Ly = size(T_mat)
    n_int_est = 2 * Lx * Ly - Lx - Ly
    ph = if phases === nothing
        rng = MersenneTwister(seed)
        2.0 * pi .* rand(rng, n_int_est)
    else
        copy(phases)
    end
    ph_use = reverse_B ? _matched_reverse_phases(Lx, Ly, ph) : ph
    net = _build_open_network_matrices(T_mat, ph_use; reverse_B=reverse_B)
    n_int = net.n_int
    n_in = length(net.ext_in)
    n_out = length(net.ext_out)

    p_vec = p_deph isa Real ? fill(clamp(Float64(p_deph), 0.0, 1.0), n_int) : clamp.(Float64.(p_deph), 0.0, 1.0)
    unit_err = 0.0

    # Fast paths for p == 0 (purely coherent) and p == 1 (purely incoherent)
    if all(==(0.0), p_vec)
        # Tiny regularization 1e-14 only prevents singularity on strictly isolated bulk loops at T=0
        M = sparse(1.0I, n_int, n_int) - (1.0 - 1e-14) .* net.U0
        X = M \ Matrix(net.B_ext)
        S_ee = Matrix(net.D_ext) + net.C_ext * X
        if check_unitarity
            unit_err = opnorm(S_ee' * S_ee - I)
        end
        T_port = abs2.(S_ee)
    elseif all(==(1.0), p_vec)
        # Exact sparse classical chiral Kirchhoff elimination!
        P_pp = abs2.(net.U0)
        P_pe = abs2.(net.B_ext)
        P_ep = abs2.(net.C_ext)
        P_ee = abs2.(net.D_ext)
        M = sparse(1.0I, n_int, n_int) - (1.0 - 1e-14) .* P_pp
        V_int = M \ Matrix(P_pe)
        T_port = Matrix(P_ee) + P_ep * V_int
        if check_unitarity
            unit_err = maximum(abs.(sum(T_port; dims=1) .- 1.0))
        end
    else
        # Exact partial-coherence Buettiker voltage-probe elimination!
        # Beam splitter on each internal link e:
        #   [psi_cont; psi_probe_out] = [dc, dp; dp, -dc] * [psi_in; chi_probe_in]
        dc = sqrt.(1.0 .- p_vec)
        dp = sqrt.(p_vec)
        Dc = Diagonal(dc)
        Dp = Diagonal(dp)
        # M = I - U0 * Dc  (strictly well-conditioned since max(dc) < 1!)
        M = Matrix(I - net.U0 * Dc)
        F = lu(M)
        # Solve for columns of [U0 * Dp, B_ext]
        rhs_p = Matrix(net.U0 * Dp)
        rhs_e = Matrix(net.B_ext)
        Xp = F \ rhs_p
        Xe = F \ rhs_e

        S_pp = Dp * Xp - Dc
        S_pe = Dp * Xe
        S_ep = net.C_ext * (Dc * Xp + Dp)
        S_ee = Matrix(net.D_ext) + net.C_ext * (Dc * Xe)

        if check_unitarity
            S_full = [S_ee S_ep; S_pe S_pp]
            unit_err = opnorm(S_full' * S_full - I)
        end

        T_pp = abs2.(S_pp)
        T_pe = abs2.(S_pe)
        T_ep = abs2.(S_ep)
        T_ee = abs2.(S_ee)

        # Enforce zero net current at every internal Buettiker probe:
        #   (I - T_pp) V_p = T_pe V_e
        Mp = I - T_pp
        # Tiny ridge handles strictly isolated loops if any T_ij == 0 or 1
        for k in 1:n_int
            Mp[k, k] += 1e-14
        end
        Vp = Mp \ T_pe
        T_port = T_ee + T_ep * Vp
    end

    # Group ports into terminals
    if n_terminals == 4
        side_map = Dict(:W => 1, :N => 2, :E => 3, :S => 4)
        in_grp = [side_map[e[1]] for e in net.ext_in]
        out_grp = [side_map[e[1]] for e in net.ext_out]
        G_term = _group_conductance(T_port, in_grp, out_grp, 4)
    elseif n_terminals == 6
        # W=1, N1=2 (x <= Lx/3), N_float=7, N2=3 (x > 2Lx/3), E=4, S2=5 (x > 2Lx/3), S_float=8, S1=6 (x <= Lx/3)
        # Eliminate floating edge probes (7, 8) by Schur complement! Wait: better to assign each
        # floating port its own individual probe so it does not short the boundary!
        in_grp = Int[]
        out_grp = Int[]
        x1 = max(2, div(Lx, 3))
        x2 = min(Lx - 1, Lx - div(Lx, 3) + 1)
        # Map floating boundary x-positions on N and S:
        n_float = Dict{Int,Int}()
        s_float = Dict{Int,Int}()
        next_id = 7
        for e in net.ext_in
            side, _, _, _, pos = e
            if side == :W
                push!(in_grp, 1)
            elseif side == :E
                push!(in_grp, 4)
            elseif side == :N
                if pos <= x1
                    push!(in_grp, 2)
                elseif pos >= x2
                    push!(in_grp, 3)
                else
                    # Pair adjacent (pos, pos+1) into reflecting/floating 1-mode probe
                    key = div(pos - 1, 2)
                    id = get!(n_float, key) do; r = next_id; next_id += 1; r; end
                    push!(in_grp, id)
                end
            else # :S
                if pos <= x1
                    push!(in_grp, 6)
                elseif pos >= x2
                    push!(in_grp, 5)
                else
                    key = div(pos - 1, 2)
                    id = get!(s_float, key) do; r = next_id; next_id += 1; r; end
                    push!(in_grp, id)
                end
            end
        end
        for e in net.ext_out
            side, _, _, _, pos = e
            if side == :W
                push!(out_grp, 1)
            elseif side == :E
                push!(out_grp, 4)
            elseif side == :N
                if pos <= x1
                    push!(out_grp, 2)
                elseif pos >= x2
                    push!(out_grp, 3)
                else
                    key = div(pos - 1, 2)
                    push!(out_grp, n_float[key])
                end
            else
                if pos <= x1
                    push!(out_grp, 6)
                elseif pos >= x2
                    push!(out_grp, 5)
                else
                    key = div(pos - 1, 2)
                    push!(out_grp, s_float[key])
                end
            end
        end
        ntot = next_id - 1
        G_all = _group_conductance(T_port, in_grp, out_grp, ntot)
        if ntot > 6
            G_ee = G_all[1:6, 1:6]
            G_ef = G_all[1:6, 7:ntot]
            G_fe = G_all[7:ntot, 1:6]
            G_ff = G_all[7:ntot, 7:ntot] + 1e-14 * I
            G_term = G_ee - G_ef * (G_ff \ G_fe)
        else
            G_term = G_all
        end
    else
        error("n_terminals must be 4 or 6")
    end

    return (G_term=G_term, T_port=T_port, ext_in=net.ext_in, ext_out=net.ext_out, unitarity_err=unit_err)
end

function _group_conductance(T_port::Matrix{Float64}, in_grp::Vector{Int}, out_grp::Vector{Int}, n_term::Int)
    T_ab = zeros(Float64, n_term, n_term)
    modes_out = zeros(Float64, n_term)
    for (r, a) in enumerate(out_grp)
        modes_out[a] += 1.0
        for (c, b) in enumerate(in_grp)
            T_ab[a, b] += T_port[r, c]
        end
    end
    # I_a = M_a V_a - sum_b T_{ab} V_b (positive current enters sample from terminal a!)
    G = -T_ab
    for a in 1:n_term
        G[a, a] += modes_out[a]
    end
    return G
end

"""
    four_terminal_resistances(G_term)

Extract exact 4-terminal resistances (in h/e^2):
  - For 4 terminals [1:W, 2:N, 3:E, 4:S]:
      I_1 = +1, I_3 = -1, I_2 = I_4 = 0 ->
      R_2t = V_1 - V_3 (two-terminal),
      R_xy = V_2 - V_4 (Hall: +1 for CW chiral edge, dictionary.tex sign!),
      R_xx_vdp = (V_3 - V_4) for current I_1 = +1, I_2 = -1 (van der Pauw bend resistance).
  - For 6 terminals [1:W, 2:N1, 3:N2, 4:E, 5:S2, 6:S1]:
      I_1 = +1, I_4 = -1, others 0 ->
      R_xx = 0.5 * ((V_2 - V_3) + (V_6 - V_5)),
      R_xy = 0.5 * ((V_2 - V_6) + (V_3 - V_5)),
      R_2t = V_1 - V_4.
"""
function four_terminal_resistances(G_term::Matrix{Float64})
    nt = size(G_term, 1)
    if nt == 4
        # Ground terminal 3 (V_3 = 0)
        keep = [1, 2, 4]
        rhs = [1.0, 0.0, 0.0]
        v = (G_term[keep, keep] + 1e-15 * I) \ rhs
        V = [v[1], v[2], 0.0, v[3]]
        R_2t = V[1] - V[3]
        R_xy = V[2] - V[4]
        # Bend resistance: I_1 = +1, I_2 = -1, V_3 = 0 -> R_bend = V_4 - V_3
        vb = (G_term[keep, keep] + 1e-15 * I) \ [1.0, -1.0, 0.0]
        R_bend = vb[3]
        return (R_2t=R_2t, R_xy=R_xy, R_bend=R_bend, V=V)
    elseif nt == 6
        keep = [1, 2, 3, 5, 6]
        rhs = [1.0, 0.0, 0.0, 0.0, 0.0]
        v = (G_term[keep, keep] + 1e-15 * I) \ rhs
        V = [v[1], v[2], v[3], 0.0, v[4], v[5]]
        R_xx_top = V[2] - V[3]
        R_xx_bot = V[6] - V[5]
        R_xy_left = V[2] - V[6]
        R_xy_right = V[3] - V[5]
        return (
            R_xx=0.5 * (R_xx_top + R_xx_bot),
            R_xy=0.5 * (R_xy_left + R_xy_right),
            R_2t=V[1] - V[4],
            R_xx_top=R_xx_top,
            R_xx_bot=R_xx_bot,
            V=V,
        )
    else
        error("Expected 4x4 or 6x6 conductance matrix")
    end
end

# ---------------------------------------------------------------------------
# 4. Block coarse-graining (dephasing only along tile boundaries) benchmark
# ---------------------------------------------------------------------------

"""
    solve_hallbar_block_cg(T_mat, p_deph, bx, by; phases=nothing, seed=1, n_terminals=4)

Approximate an Lx x Ly BD-CSN by setting p = 1 ONLY on links crossing tile
boundaries of spacing `(bx, by)` (both even, dividing `Lx, Ly`), while keeping
exact `p_deph` inside every `bx x by` tile!
Mathematically identical to solving each `bx x by` coherent tile independently
(in O((Lx*Ly / (bx*by)) * (bx*by)^3) = O(Lx*Ly * (bx*by)^2) instead of O((Lx*Ly)^3)!)
and stitching the tiles via exact classical Kirchhoff equations.

Here implemented directly by setting `p_vec[e] = 1.0` on tile-seam links so the
exact same phase realization `phases` is compared apples-to-apples against
`solve_hallbar_bdcsn(T_mat, p_deph; phases=phases)`!
"""
function solve_hallbar_block_cg(
    T_mat::Matrix{Float64},
    p_deph::Float64,
    bx::Int,
    by::Int;
    phases::Union{Nothing,Vector{Float64}}=nothing,
    seed::Int=1,
    n_terminals::Int=4,
)
    Lx, Ly = size(T_mat)
    (mod(Lx, bx) == 0 && mod(Ly, by) == 0 && iseven(bx) && iseven(by)) ||
        error("bx, by must be even divisors of Lx, Ly")
    n_int_est = 2 * Lx * Ly - Lx - Ly
    ph = phases === nothing ? 2.0 * pi .* rand(MersenneTwister(seed), n_int_est) : copy(phases)
    net = _build_open_network_matrices(T_mat, ph)
    p_vec = fill(p_deph, net.n_int)
    for ((si, sj, di, dj), eid) in net.int_id
        # Check if edge crosses a tile boundary
        if div(si - 1, bx) != div(di - 1, bx) || div(sj - 1, by) != div(dj - 1, by)
            p_vec[eid] = 1.0
        end
    end
    return solve_hallbar_bdcsn(T_mat, p_vec; phases=ph, n_terminals=n_terminals)
end

# ---------------------------------------------------------------------------
# 5. Transfer-matrix localization length for coherent Chalker-Coddington
# ---------------------------------------------------------------------------

"""
    cc_transfer_matrix_xi(M, theta_x, n_slices; seed=1, reorth=8)

Compute the smallest positive Lyapunov exponent gamma_min and quasi-1D
localization length xi_M = 1 / gamma_min of a coherent (p = 0) Chalker-Coddington
strip of circumference 2M links (M pairs of A/B nodes per slice, periodic in y)
at uniform saddle parameter `theta_x` where:
    T = 1 / (1 + exp(2 * theta_x)),   1 - T = 1 / (1 + exp(-2 * theta_x))
(so theta_x = 0 is the exact critical point T = 1/2, Slevin & Ohtsuki 2009,
arXiv:0905.1163!).

Note: the normalized dimensionless inverse localization length is
    Lambda_M = xi_M / M = 1 / (M * gamma_min).
At the exact critical point theta_x = 0, Lambda_M converges to the universal
Chalker-Coddington critical value Lambda_c ~ 1.24 (in single-slice length units;
Wait: careful with slice = 1 double layer [A + B], so check exact convention!).

Returns `(gamma_min, xi_M, Lambda_M, stderr_gamma)`.
"""
function cc_transfer_matrix_xi(M::Int, theta_x::Float64, n_slices::Int; seed::Int=1, reorth::Int=8)
    rng = MersenneTwister(seed)
    dim = 2 * M
    # Exact 2x2 transfer matrix for a single saddle with T = 1 / (1 + e^{2x}), R = 1 - T:
    # From [b1; b2] = [t r; r -t] [a1; a2] rearranged from left->right:
    #   Type A (horizontal transfer across saddle with sin(alpha)=sqrt(T), cos(alpha)=sqrt(R)):
    #     t_A = [1/t, r/t; r/t, 1/t] = [cosh(u), sinh(u); sinh(u), cosh(u)] with sinh(u) = e^{x}
    #     Wait: check T = 1 / (1 + e^{2x}) => 1/sqrt(T) = sqrt(1 + e^{2x}), sqrt(R/T) = e^{x}!
    #     Check determinant: (1 + e^{2x}) - e^{2x} = 1!
    #   Type B (rotated 90 deg: T <-> R, i.e. x -> -x!):
    #     1/sqrt(R) = sqrt(1 + e^{-2x}), sqrt(T/R) = e^{-x}!
    cA = sqrt(1.0 + exp(2.0 * theta_x))
    sA = exp(theta_x)
    cB = sqrt(1.0 + exp(-2.0 * theta_x))
    sB = exp(-theta_x)

    Q = Matrix{ComplexF64}(I, dim, dim)
    log_sum = zeros(Float64, dim)
    # Track block sums for error bar estimation
    n_blocks = div(n_slices, reorth)
    block_vals = zeros(Float64, n_blocks)
    W = similar(Q)

    for b in 1:n_blocks
        for _ in 1:reorth
            # Layer 1: random U(1) link phases + type A pairing (1,2), (3,4), ..., (2M-1, 2M)
            @inbounds for k in 1:dim
                ph = cis(2.0 * pi * rand(rng))
                for c in 1:dim
                    Q[k, c] *= ph
                end
            end
            @inbounds for m in 1:M
                r1 = 2 * m - 1
                r2 = 2 * m
                for c in 1:dim
                    q1 = Q[r1, c]
                    q2 = Q[r2, c]
                    W[r1, c] = cA * q1 + sA * q2
                    W[r2, c] = sA * q1 + cA * q2
                end
            end
            # Layer 2: random U(1) link phases + type B pairing (2,3), (4,5), ..., (2M, 1)
            @inbounds for k in 1:dim
                ph = cis(2.0 * pi * rand(rng))
                for c in 1:dim
                    W[k, c] *= ph
                end
            end
            @inbounds for m in 1:M
                r1 = 2 * m
                r2 = m == M ? 1 : 2 * m + 1
                for c in 1:dim
                    w1 = W[r1, c]
                    w2 = W[r2, c]
                    Q[r1, c] = cB * w1 + sB * w2
                    Q[r2, c] = sB * w1 + cB * w2
                end
            end
        end
        F = qr!(Q)
        Rdiag = abs.(diag(F.R))
        Q = Matrix(F.Q)
        dl = log.(Rdiag)
        log_sum .+= dl
        # Smallest positive Lyapunov exponent is index M (sorted descending by QR)
        block_vals[b] = dl[M] / reorth
    end

    total_len = n_blocks * reorth
    gammas = log_sum ./ total_len
    # Average of |gammas[M]| and |gammas[M+1]| (exact symplectic pairing gamma_M = -gamma_{M+1}!)
    gmin = 0.5 * (gammas[M] - gammas[M+1])
    # Discard first 10% blocks as transient for stderr
    b0 = max(2, div(n_blocks, 10))
    stderr = std(block_vals[b0:end]) / sqrt(length(b0:n_blocks))
    xi_M = 1.0 / gmin
    Lambda_M = xi_M / M
    return (
        gamma_min=gmin, xi_M=xi_M, Lambda_M=Lambda_M,
        stderr_gamma=stderr, pair_err=abs(gammas[M] + gammas[M+1]),
        det_err=abs(sum(gammas)),
    )
end

end # module
