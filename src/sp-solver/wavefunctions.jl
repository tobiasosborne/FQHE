# Intrinsic S^2 spinor wavefunctions, gauge-covariant calculus, and O(K N^2)
# symmetry-exact (SO(3), PT, monopole-gauge invariant) dressing layers on the Haldane sphere.
#
# Conventions (dictionary.tex v1):
#   - B = +B r_hat, electron charge -e, pi = p + e A, A = -(hbar Q / (e R)) cot(theta) phi_hat.
#   - LLL spinor: u = cos(theta/2) exp(+i phi/2), v = sin(theta/2) exp(-i phi/2), |u|^2 + |v|^2 = 1.
#   - Bloch unit vector:
#       x =  2 Re(conj(u) v)
#       y = -2 Im(conj(u) v) = 2 Im(u conj(v))
#       z = |u|^2 - |v|^2.
#   - Hermitian Pauli matrix M(n) = [nz  nx + i ny; nx - i ny  -nz] satisfies
#       M(r_hat) xi = xi,  M(n)^2 = I,  xi^dag M(n) xi = n . r_hat.
#   - Exact parallel transport along geodesic r(s) = cos(s/R) r + sin(s/R) d_hat (d_hat . r = 0):
#       xi(s) = cos(s/(2R)) xi + sin(s/(2R)) M(d_hat) xi,
#     satisfying xi(s)^dag xi'(s) = 0 identically (zero Dirac string / pole singularities!).
#   - Exact holomorphic LLL covariant gradient (for psi_0 homogeneous of degree 2Q in xi_i):
#       alpha_i = d ln psi_0 / d u_i,  beta_i = d ln psi_0 / d v_i  (u_i alpha_i + v_i beta_i = 2Q)
#       z_i = (alpha_i v_i + beta_i u_i, i(alpha_i v_i - beta_i u_i), alpha_i u_i - beta_i v_i) / (2 R)
#       g^C_i = z_i - (Q / R) r_hat_i   (tangent to S^2!)
#       grad_{S^2, i} ln|psi_0| = Re(g^C_i),   A_tilde_{0, i} = Im(g^C_i) = grad ln|psi_0| x r_hat_i.
#   - Exact local kinetic energy (in E_C, with hbar^2/(2 m* l_B^2) = 1/(2 kappa), LLL ZPE N/(2 kappa)
#     returned separately or subtracted):
#       For psi = exp(J_re + i J_im) * psi_0 (with psi_0 holomorphic LLL):
#         K_L - N/(2 kappa) = -(1/(2 kappa)) sum_i [ lap J_re + |grad J_re|^2
#                             + 2 grad J_re . grad ln|psi_0|
#                             - |grad J_im|^2 - 2 grad J_im . A_tilde_{0, i} ].
#       For backflow-dressed psi_0({xi_tilde_i}) with parallel-transported xi_tilde_i:
#         xi_tilde_i = (xi_i + M(R_hat_i) xi_i) / sqrt(2 (1 + r_hat_i . R_hat_i)),
#         exact local kinetic energy computed via 2nd-order covariant geodesic derivatives
#         in an orthonormal tangent frame (e1_i, e2_i, r_hat_i).
#
# References:
#   - Haldane, PRL 51, 605 (1983)
#   - Melik-Alaverdian, Bonesteel & Ortiz, PRL 79, 5286 (1997), arXiv:cond-mat/9707251, Eqs. (2)-(4)
#   - Jain & Kamilla (1997), arXiv:cond-mat/9704031, review.tex (final JK projection equations)
#   - Gattu (2025), arXiv:2512.00527, Eqs. (18)-(19) (Aharonov-Bohm backflow decomposition)

using LinearAlgebra
using StaticArrays
using Random
using WignerSymbols
using SpecialFunctions: logfactorial

const Vec3 = SVector{3,Float64}
const Spinor = SVector{2,ComplexF64}

@inline function spinor_to_vec(xi::Spinor)::Vec3
    u, v = xi[1], xi[2]
    uv = conj(u) * v
    return Vec3(2.0 * real(uv), -2.0 * imag(uv), abs2(u) - abs2(v))
end

@inline function apply_pauli_M(n::Vec3, xi::Spinor)::Spinor
    u, v = xi[1], xi[2]
    np = ComplexF64(n[1], n[2])
    nm = ComplexF64(n[1], -n[2])
    return Spinor(n[3] * u + np * v, nm * u - n[3] * v)
end

@inline function parallel_transport_dir(xi::Spinor, dhat::Vec3, angle::Float64)::Spinor
    # angle = delta / R
    c = cos(0.5 * angle)
    s = sin(0.5 * angle)
    mxi = apply_pauli_M(dhat, xi)
    return Spinor(c * xi[1] + s * mxi[1], c * xi[2] + s * mxi[2])
end

@inline function parallel_transport_to(xi::Spinor, rhat::Vec3, Rhat::Vec3)::Spinor
    # Exact geodesic parallel transport of spinor xi (at rhat) to Rhat (zero AB phase mismatch!).
    dotr = clamp(dot(rhat, Rhat), -1.0 + 1e-14, 1.0)
    invn = 1.0 / sqrt(2.0 * (1.0 + dotr))
    mxi = apply_pauli_M(Rhat, xi)
    return Spinor((xi[1] + mxi[1]) * invn, (xi[2] + mxi[2]) * invn)
end

@inline function random_spinor(rng::AbstractRNG)::Spinor
    # Uniform on S^2 via cos(theta) in [-1, 1], phi in [0, 2pi)
    ct = 2.0 * rand(rng) - 1.0
    st_half = sqrt(max(0.0, 0.5 * (1.0 - ct)))
    ct_half = sqrt(max(0.0, 0.5 * (1.0 + ct)))
    phi = 2π * rand(rng)
    c, s = cos(0.5 * phi), sin(0.5 * phi)
    return Spinor(ComplexF64(ct_half * c, ct_half * s), ComplexF64(st_half * c, -st_half * s))
end

@inline function tangent_frame(r::Vec3)::Tuple{Vec3,Vec3}
    # Right-handed orthonormal frame (e1, e2, r) with e1 x e2 = r
    ref = abs(r[3]) < 0.9 ? Vec3(0.0, 0.0, 1.0) : Vec3(1.0, 0.0, 0.0)
    e1 = cross(ref, r)
    e1 /= norm(e1)
    e2 = cross(r, e1)
    return e1, e2
end

@inline function normalize_spinor(xi::Spinor)::Spinor
    invn = 1.0 / sqrt(abs2(xi[1]) + abs2(xi[2]))
    return Spinor(xi[1] * invn, xi[2] * invn)
end

@inline function holo_grad_from_uv(
    alpha::ComplexF64, beta::ComplexF64, xi::Spinor, rhat::Vec3, Q2::Int, R::Float64
)::Tuple{Vec3,Vec3}
    u, v = xi[1], xi[2]
    inv2R = 0.5 / R
    av = alpha * v
    bu = beta * u
    zx = (av + bu) * inv2R
    zy = ComplexF64(-imag(av - bu), real(av - bu)) * inv2R  # i * (av - bu) / (2R)
    zz = (alpha * u - beta * v) * inv2R
    qoverR = (0.5 * Q2) / R
    gr = Vec3(real(zx) - qoverR * rhat[1], real(zy) - qoverR * rhat[2], real(zz) - qoverR * rhat[3])
    gi = Vec3(imag(zx), imag(zy), imag(zz))
    return gr, gi
end

# ---------------------------------------------------------------------------
# Base guiding wavefunctions Psi_0 (all exact homogeneous degree 2Q in xi_i)
# ---------------------------------------------------------------------------

abstract type AbstractBaseState end

num_electrons(s::AbstractBaseState)::Int = s.N
flux_quanta(s::AbstractBaseState)::Int = s.Q2
sphere_radius(s::AbstractBaseState)::Float64 = sqrt(0.5 * s.Q2)
spin_vector(s::AbstractBaseState)::Vector{Int} = s.spins # +1 (up) or -1 (down)
cusp_powers(s::AbstractBaseState)::Tuple{Int,Int} = (s.M_same, s.M_opp)
is_holomorphic_lll(::AbstractBaseState)::Bool = true

"""
    LaughlinState(N, m; defect=:none)

Laughlin nu = 1/m state (m odd) on the Haldane sphere:
  - `defect = :none`: ground state, 2Q = m (N - 1), shift S = m, L = 0.
  - `defect = :qh`:   one quasihole (+e/m) at north pole, prod_i v_i, 2Q = m (N - 1) + 1, L = N/2.
  - `defect = :sr_qe`: spin-reversed quasiparticle/exciton state (Melik-Alaverdian 1997 Eq. (4)):
      1 spin-down electron (i = 1) attached with (m - 1) vortices to spin-up electrons,
      prod_{l>1} (z_l - z_1)^{m-1} prod_{1<i<j} z_{ij}^m, plus v_1 (Wait: check degree!).
      At 2Q = m(N-1): spin-up j>1 has degree m(N-2) + (m-1) = m(N-1) - 1, needs * v_j (qh at north pole!)
      Wait: in Melik-Alaverdian 1997 Eq. (4):
        psi_SR = prod_{l != 1} (z_l - z_1)^{-1} prod_{i<j} (z_i - z_j)^m
      In homogeneous spinors: degree of i=1 is (m-1)(N-1) = 2Q - (N-1), so multiply by u_1^{N-1}
      (putting spin-down QE at north pole theta=0 where |u_1|=1!), and degree of j>1 is m(N-2)+(m-1) = 2Q - 1,
      so multiply by v_j (putting QH at south/north pole: |v_j|=0 at north pole => QH at north, |v_j|=1 at south)!
      Wait: let's check |u_1|^{N-1} peaks at theta=0 (north pole) while |v_j| vanishes at theta=0!
      To put QE at north pole (theta=0) and QH at south pole (theta=pi): use u_1^{N-1} * prod_{j>1} u_j!
      Wait: check stereographic formula in Melik-Alaverdian 1997 Eq. (4):
      z = v/u (or u/v): prod_{k} (1+|z_k|^2)^{-S} prod_{l>1} (z_l - z_1)^{m-1} prod_{1<i<j} (z_i - z_j)^m
      = u_1^{N-1} (prod_{j>1} u_j) * prod_{l>1} (u_1 v_l - v_1 u_l)^{m-1} prod_{1<i<j} (u_i v_j - v_i u_j)^m!
      Check: u_1^{N-1} peaks at theta_1 = 0 (north pole = QE!) and prod_{j>1} u_j vanishes at theta_j = pi (south pole = QH!).
      Wait: check total degree of i=1: (N-1) + (m-1)(N-1) = m(N-1) = 2Q! EXACT!
      Check total degree of j>1: 1 + (m-1) + m(N-2) = m(N-1) = 2Q! EXACT!
      Check total L_z: m_1 = +(N-1)/2, m_{j>1} = +1/2 => M_z = +(N-1) => antipodal pair L = N - 1! EXACT!
  - `defect = :sr_qe_only`: single isolated spin-reversed quasiparticle (no QH!) at 2Q = m(N-1) - 1!
      Spin-up j>1 has degree (m-1) + m(N-2) = m(N-1) - 1 = 2Q!
      Spin-down i=1 has degree (m-1)(N-1) = 2Q - (N-2), multiplied by u_1^{N-2} => degree 2Q!
      This has exact charge -e/m (h = -1) at 2Q = m(N-1) - 1, L = (N-2)/2!
"""
struct LaughlinState <: AbstractBaseState
    N::Int
    m::Int
    Q2::Int
    defect::Symbol
    spins::Vector{Int}
    M_same::Int
    M_opp::Int
end

function LaughlinState(N::Int, m::Int; defect::Symbol=:none)
    isodd(m) && m >= 1 || throw(ArgumentError("m must be odd >= 1"))
    if defect === :none
        Q2 = m * (N - 1)
        spins = fill(1, N)
        return LaughlinState(N, m, Q2, defect, spins, m, m)
    elseif defect === :qh
        Q2 = m * (N - 1) + 1
        spins = fill(1, N)
        return LaughlinState(N, m, Q2, defect, spins, m, m)
    elseif defect === :sr_exciton
        Q2 = m * (N - 1)
        spins = fill(1, N); spins[1] = -1
        return LaughlinState(N, m, Q2, defect, spins, m, m - 1)
    elseif defect === :sr_qp
        N >= 2 || throw(ArgumentError("sr_qp requires N >= 2"))
        Q2 = m * (N - 1) - 1
        spins = fill(1, N); spins[1] = -1
        return LaughlinState(N, m, Q2, defect, spins, m, m - 1)
    else
        throw(ArgumentError("Unknown Laughlin defect: $defect (use :none, :qh, :sr_exciton, :sr_qp)"))
    end
end

"""
    TwoBodyState(Q2, m_rel; spatial_parity)

Exact 2-electron LLL state on the sphere at flux 2Q = Q2 with total L = Q2 - m_rel, M_z = L:
  psi_0(1, 2) = (u_1 v_2 - v_1 u_2)^{m_rel} * (u_1 u_2)^{Q2 - m_rel}.
Homogeneous of degree Q2 in each spinor; exact eigenstate of L^2 = L(L+1) and L_z = L.
"""
struct TwoBodyState <: AbstractBaseState
    N::Int
    Q2::Int
    m_rel::Int
    spins::Vector{Int}
    M_same::Int
    M_opp::Int
end
function TwoBodyState(Q2::Int, m_rel::Int)
    0 <= m_rel <= Q2 || throw(ArgumentError("require 0 <= m_rel <= Q2"))
    spins = isodd(m_rel) ? [1, 1] : [1, -1]
    return TwoBodyState(2, Q2, m_rel, spins, m_rel, m_rel)
end

"""
    HalperinState(N_up, N_dn, m1, m2, n)

Two-component Halperin (m1, m2, n) wavefunction on the Haldane sphere:
  prod_{i<j in up} z_ij^{m1} * prod_{i<j in dn} z_ij^{m2} * prod_{i in up, j in dn} z_ij^{n}.
Requires equal flux for both species: m1*(N_up - 1) + n*N_dn == m2*(N_dn - 1) + n*N_up == 2Q.
Examples:
  - (3, 3, 2): spin-singlet Jain nu = 2/5 (N_up = N_dn = N/2, 2Q = 5N/2 - 3, shift S = 3)!
  - (3, 3, 1): Halperin state at nu = 1/2 (N_up = N_dn = N/2, 2Q = 2N - 3, shift S = 3)!
"""
struct HalperinState <: AbstractBaseState
    N::Int
    N_up::Int
    N_dn::Int
    m1::Int
    m2::Int
    n::Int
    Q2::Int
    spins::Vector{Int}
    M_same::Int
    M_opp::Int
end
function HalperinState(N_up::Int, N_dn::Int, m1::Int, m2::Int, n::Int)
    q_up = m1 * (N_up - 1) + n * N_dn
    q_dn = m2 * (N_dn - 1) + n * N_up
    q_up == q_dn || throw(ArgumentError("Inconsistent flux: q_up=$q_up != q_dn=$q_dn"))
    spins = vcat(fill(1, N_up), fill(-1, N_dn))
    return HalperinState(N_up + N_dn, N_up, N_dn, m1, m2, n, q_up, spins, min(m1, m2), n)
end

"""
    JainCFOrbital(n, m2)

Single CF Lambda-level orbital at effective monopole q = q2/2:
  n >= 0 (Lambda-level index), m2 = 2 m in -(q2 + 2n) : 2 : (q2 + 2n).
"""
struct JainCFOrbital
    n::Int
    m2::Int
    norm_factor::Float64
end

function _cf_orb_norm(q2::Int, n::Int, m2::Int, Q2::Int)::Float64
    # Exact N_{q,n,m} * (-1)^{q+n-m} * (2Q+1)! / (2Q+n+1)! up to overall n-independent constant
    # From Jain (1997) Eq. (mh):
    #   N_{qnm} = sqrt( (2q+2n+1)/(4pi) * (q+n-m)! (q+n+m)! / (n! (2q+n)!) )
    # Note: work in log-gamma to avoid Int64 overflow at large N!
    a = div(q2 + 2 * n - m2, 2)
    b = div(q2 + 2 * n + m2, 2)
    logn = 0.5 * (log(q2 + 2 * n + 1) - log(4π) + logfactorial(a) + logfactorial(b)
                  - logfactorial(n) - logfactorial(q2 + n))
    # Multiply by (2Q+1)!/(2Q+n+1)! = 1 / prod_{k=1}^n (2Q + 1 + k)
    for k in 1:n
        logn -= log(Q2 + 1 + k)
    end
    sgn = iseven(a) ? 1.0 : -1.0
    return sgn * exp(logn)
end

"""
    JainCFState

Jain-Kamilla LLL-projected composite fermion state on the Haldane sphere (Jain & Kamilla 1997,
arXiv:cond-mat/9704031), supporting:
  - Single Slater determinant of spin-up and (optionally) spin-down CF orbitals, OR
  - Linear combination of Slater determinants (for exact angular-momentum L CF excitons,
    e.g., magnetoroton minimum L_rot and maximally separated pair L_max!).

Flux relation: 2Q = 2q + 2 * p_vort * (N - 1), with p_vort = 1 for nu = p/(2p+1) (2 vortices).
Supported Lambda levels: n in {0, 1, 2, 3}.
"""
struct JainCFState <: AbstractBaseState
    N::Int
    N_up::Int
    N_dn::Int
    Q2::Int
    q2::Int
    p_vort::Int
    nmax::Int
    # Each term is (weight, up_orbs, dn_orbs)
    coeffs::Vector{Float64}
    up_orbs::Vector{Vector{JainCFOrbital}}
    dn_orbs::Vector{Vector{JainCFOrbital}}
    spins::Vector{Int}
    M_same::Int
    M_opp::Int
    label::String
end

function _filled_shells(q2::Int, n_shells::Int, Q2::Int)
    orbs = JainCFOrbital[]
    for n in 0:(n_shells - 1)
        l2 = q2 + 2 * n
        for m2 in -l2:2:l2
            push!(orbs, JainCFOrbital(n, m2, _cf_orb_norm(q2, n, m2, Q2)))
        end
    end
    return orbs
end

"""
    jain_ground_state(p_up, p_dn, N; p_vort=1)

Build exact L = 0 spin-resolved Jain CF ground state (p_up, p_dn) filled Lambda levels
with 2*p_vort vortices attached.
  - Polarized 1/3: (1, 0), N any, 2Q = 3N - 3 (S = 3)
  - Polarized 2/5: (2, 0), N even >= 4, 2Q = 5N/2 - 4 (S = 4)
  - Singlet   2/5: (1, 1), N even >= 2, 2Q = 5N/2 - 3 (S = 3) [identical to Halperin(3,3,2)]
  - Polarized 3/7: (3, 0), N divisible by 3 >= 9, 2Q = 7N/3 - 5 (S = 5)
  - Part.pol  3/7: (2, 1), (N - 1) wait: N_up = 2(q2+2), N_dn = q2+1 => N = 3 q2 + 5, q2 >= 0!
  - Polarized 4/9: (4, 0), N divisible by 4 >= 16, 2Q = 9N/4 - 6 (S = 6)
"""
function jain_ground_state(p_up::Int, p_dn::Int, N::Int; p_vort::Int=1)
    p = p_up + p_dn
    p >= 1 || throw(ArgumentError("need p_up + p_dn >= 1"))
    max(p_up, p_dn) <= 4 || throw(ArgumentError("supported up to 4 filled Lambda levels (n <= 3)"))
    # Number of orbitals in n_s filled shells at q2 = 2q >= 0 is n_s * (q2 + n_s).
    # Total N = p_up*(q2 + p_up) + p_dn*(q2 + p_dn) = p*q2 + p_up^2 + p_dn^2.
    num = N - (p_up^2 + p_dn^2)
    (num >= 0 && num % p == 0) || throw(ArgumentError(
        "Invalid N=$N for (p_up=$p_up, p_dn=$p_dn): require N - $(p_up^2 + p_dn^2) >= 0 divisible by $p"))
    q2 = div(num, p)
    N_up = p_up * (q2 + p_up)
    N_dn = p_dn * (q2 + p_dn)
    Q2 = q2 + 2 * p_vort * (N - 1)
    u_orbs = _filled_shells(q2, p_up, Q2)
    d_orbs = _filled_shells(q2, p_dn, Q2)
    nmax = max(p_up - 1, p_dn - 1, 0)
    spins = vcat(fill(1, N_up), fill(-1, N_dn))
    # Short-distance cusp power M:
    # For p_up == 1 (only n=0), same-spin vanishes as z^{2 p_vort + 1}; for p_up >= 2, as z^{1} (for p_vort=1)!
    M_same = (max(p_up, p_dn) == 1) ? (2 * p_vort + 1) : max(1, 2 * p_vort - 1)
    M_opp = (p_dn == 0) ? M_same : ((p_up == 1 && p_dn == 1) ? 2 * p_vort : max(0, 2 * p_vort - 1))
    lbl = "jain_($(p_up),$(p_dn))_N=$(N)_2Q=$(Q2)_2q=$(q2)"
    return JainCFState(N, N_up, N_dn, Q2, q2, p_vort, nmax, [1.0], [u_orbs], [d_orbs], spins, M_same, M_opp, lbl)
end

"""
    jain_defect_state(p, N_parent, kind; p_vort=1)

Single isolated CF quasihole (`:qh`, charge +e/(2p+1)) or quasiparticle (`:qp`, charge -e/(2p+1))
for polarized Jain nu = p/(2p+1), following the exact centred triplet in `nodes/th-gaps.tex` Eq. (2):
  - Parent C = (N0, F0), F0 = (2p+1)N0/p - (p+2), q2_0 = N0/p - p.
  - For p == 1 (Laughlin 1/3):
      :qh -> (N0, F0 + 1), q2 = q2_0 + 1, one hole in n=0 (m = -q).
      :qp -> (N0, F0 - 1), q2 = q2_0 - 1, full n=0 (N0-1 orbs) + 1 CF in n=1 (m = +q+1).
  - For p >= 2 (e.g. 2/5, 3/7):
      :qh -> H = (N0 - 1, F0 - 2), SAME q2 = q2_0! Remove top m = -(q+p-1) from shell n = p - 1.
      :qp -> P = (N0 + 1, F0 + 2), SAME q2 = q2_0! Add one CF at m = +(q+p) in shell n = p.
  Note: also supports `:qh_fixedN` / `:qp_fixedN` for p=1 (identical).
"""
function jain_defect_state(p::Int, N0::Int, kind::Symbol; p_vort::Int=1)
    num = N0 - p^2
    (num >= 0 && num % p == 0) || throw(ArgumentError("N0=$N0 invalid for polarized p=$p"))
    q2_0 = div(num, p)
    F0 = q2_0 + 2 * p_vort * (N0 - 1)
    if p == 1
        N = N0
        if kind === :qh
            Q2 = F0 + 1; q2 = q2_0 + 1
            orbs = [JainCFOrbital(0, m2, _cf_orb_norm(q2, 0, m2, Q2)) for m2 in (-q2 + 2):2:q2]
            return JainCFState(N, N, 0, Q2, q2, p_vort, 0, [1.0], [orbs], [JainCFOrbital[]],
                               fill(1, N), 2 * p_vort + 1, 2 * p_vort + 1, "jain_1_qh_N=$(N)_2Q=$(Q2)")
        elseif kind === :qp
            q2_0 >= 1 || throw(ArgumentError("N0 too small for p=1 qp"))
            Q2 = F0 - 1; q2 = q2_0 - 1
            orbs = _filled_shells(q2, 1, Q2)
            push!(orbs, JainCFOrbital(1, q2 + 2, _cf_orb_norm(q2, 1, q2 + 2, Q2)))
            return JainCFState(N, N, 0, Q2, q2, p_vort, 1, [1.0], [orbs], [JainCFOrbital[]],
                               fill(1, N), max(1, 2 * p_vort - 1), max(1, 2 * p_vort - 1), "jain_1_qp_N=$(N)_2Q=$(Q2)")
        else
            throw(ArgumentError("kind must be :qh or :qp"))
        end
    else
        q2 = q2_0
        if kind === :qh
            N = N0 - 1
            Q2 = F0 - 2 * p_vort
            orbs = _filled_shells(q2, p, Q2)
            # Remove m2 = -(q2 + 2*(p-1)) from top shell n = p - 1 (localized QH at south pole)
            ltop2 = q2 + 2 * (p - 1)
            idx_rm = findfirst(o -> o.n == p - 1 && o.m2 == -ltop2, orbs)
            deleteat!(orbs, idx_rm)
            return JainCFState(N, N, 0, Q2, q2, p_vort, p - 1, [1.0], [orbs], [JainCFOrbital[]],
                               fill(1, N), max(1, 2 * p_vort - 1), max(1, 2 * p_vort - 1),
                               "jain_$(p)_qh_N=$(N)_2Q=$(Q2)")
        elseif kind === :qp
            p <= 3 || throw(ArgumentError("qp for p=$p requires n=$p > 3"))
            N = N0 + 1
            Q2 = F0 + 2 * p_vort
            orbs = _filled_shells(q2, p, Q2)
            # Add one CF in shell n = p at m2 = +(q2 + 2*p) (localized QP at north pole)
            lnew2 = q2 + 2 * p
            push!(orbs, JainCFOrbital(p, lnew2, _cf_orb_norm(q2, p, lnew2, Q2)))
            return JainCFState(N, N, 0, Q2, q2, p_vort, p, [1.0], [orbs], [JainCFOrbital[]],
                               fill(1, N), max(1, 2 * p_vort - 1), max(1, 2 * p_vort - 1),
                               "jain_$(p)_qp_N=$(N)_2Q=$(Q2)")
        else
            throw(ArgumentError("kind must be :qh or :qp"))
        end
    end
end

"""
    jain_exciton_state(p, N, L; p_vort=1, M=L)

Exact total-angular-momentum (L, M) spin-polarized CF exciton state at parent (N, F0):
one CF promoted from the highest occupied Lambda level n_h = p - 1 (l_h = q + p - 1)
to the lowest empty Lambda level n_p = p (l_p = q + p).
Allowed L: 1 <= L <= l_h + l_p = 2q + 2p - 1 (for p=1: L_max = N; L = 1 is annihilated for p=1!).
  - At L = L_max, M = L_max: SINGLE Slater determinant! (Maximally separated antipodal qp-qh pair!
    Matches Melik-Alaverdian 1997 Eq. (3) and Gattu 2025 Fig. 6!)
  - At L < L_max (e.g., magnetoroton minimum L_rot): exact Clebsch-Gordan superposition of
    single-particle-hole determinants, with exact fermion sign (-1)^{idx_h - 1} * (-1)^{l_h - m_h}.
"""
function jain_exciton_state(p::Int, N::Int, L::Int; p_vort::Int=1, M::Int=L)
    p <= 3 || throw(ArgumentError("exciton for p=$p requires n=$p > 3"))
    num = N - p^2
    (num >= 0 && num % p == 0) || throw(ArgumentError("Invalid N=$N for p=$p"))
    q2 = div(num, p)
    Q2 = q2 + 2 * p_vort * (N - 1)
    lh2 = q2 + 2 * (p - 1)
    lp2 = q2 + 2 * p
    Lmax = div(lh2 + lp2, 2)
    (1 <= L <= Lmax && abs(M) <= L) || throw(ArgumentError("Invalid (L=$L, M=$M), Lmax=$Lmax"))
    base_orbs = _filled_shells(q2, p, Q2)
    lh = lh2 // 2
    lp = lp2 // 2
    coeffs = Float64[]
    up_list = Vector{JainCFOrbital}[]
    dn_list = Vector{JainCFOrbital}[]
    # Hole creation of m_h transforms as (-1)^{l_h - m_h} |l_h, -m_h>
    # Plus fermion sign when replacing base_orbs[idx] by the excited orbital in-place:
    # c^dag_{p, mp} c_{h, mh} |base> = replacing column idx_h in det directly gives sign +1!
    for mh2 in -lh2:2:lh2
        mp2 = 2 * M + mh2
        abs(mp2) <= lp2 || continue
        cg = Float64(clebschgordan(lp, mp2 // 2, lh, (-mh2) // 2, L, M))
        abs(cg) < 1e-15 && continue
        hole_sgn = iseven(div(lh2 - mh2, 2)) ? 1.0 : -1.0
        w = hole_sgn * cg
        orbs = copy(base_orbs)
        idx = findfirst(o -> o.n == p - 1 && o.m2 == mh2, orbs)
        orbs[idx] = JainCFOrbital(p, mp2, _cf_orb_norm(q2, p, mp2, Q2))
        push!(coeffs, w)
        push!(up_list, orbs)
        push!(dn_list, JainCFOrbital[])
    end
    lbl = "jain_$(p)_exciton_N=$(N)_2Q=$(Q2)_L=$(L)_M=$(M)"
    return JainCFState(N, N, 0, Q2, q2, p_vort, p, coeffs, up_list, dn_list,
                       fill(1, N), max(1, 2 * p_vort - 1), max(1, 2 * p_vort - 1), lbl)
end

"""
    MooreReadState(N; p_vort=1)

Moore-Read Pfaffian wavefunction at nu = 1/(2 p_vort) (default nu = 1/2, 2nd LL nu = 5/2),
shift S = 2 p_vort + 1 = 3, flux 2Q = 2 N - 3 (even N >= 4):
  Psi_MR = Pf( 1 / (u_i v_j - v_i u_j) ) * prod_{i<j} (u_i v_j - v_i u_j)^{2 p_vort}.
Homogeneous degree in each xi_i: -1 + 2 p_vort (N - 1) = 2 N - 3 (for p_vort = 1). Exact L = 0!
"""
struct MooreReadState <: AbstractBaseState
    N::Int
    Q2::Int
    p_vort::Int
    spins::Vector{Int}
    M_same::Int
    M_opp::Int
end
function MooreReadState(N::Int; p_vort::Int=1)
    iseven(N) && N >= 2 || throw(ArgumentError("Moore-Read requires even N >= 2"))
    Q2 = 2 * p_vort * (N - 1) - 1
    return MooreReadState(N, Q2, p_vort, fill(1, N), max(1, 2 * p_vort - 1), max(1, 2 * p_vort - 1))
end

# Exact log-Pfaffian of a complex skew-symmetric matrix A (even N) via Parlett-Reid with pivoting.
function log_pfaffian_skew(A_in::Matrix{ComplexF64})::ComplexF64
    n = size(A_in, 1)
    n == 0 && return ComplexF64(0.0)
    A = copy(A_in)
    logpf = ComplexF64(0.0)
    sgn = 1.0
    for k in 1:2:(n - 1)
        # Find largest pivot |A[k, j]| for j = k+1..n
        kp = k + 1
        maxv = abs(A[k, kp])
        for j in (k + 2):n
            av = abs(A[k, j])
            if av > maxv
                maxv = av
                kp = j
            end
        end
        maxv == 0.0 && return ComplexF64(-Inf, 0.0)
        if kp != k + 1
            # Swap rows k+1 <-> kp and cols k+1 <-> kp (flips Pfaffian sign)
            for j in 1:n
                A[k + 1, j], A[kp, j] = A[kp, j], A[k + 1, j]
            end
            for i in 1:n
                A[i, k + 1], A[i, kp] = A[i, kp], A[i, k + 1]
            end
            sgn = -sgn
        end
        piv = A[k, k + 1]
        logpf += log(piv)
        if k + 2 <= n
            invp = 1.0 / piv
            # Schur complement update on (k+2):n
            for j in (k + 2):n
                aj_k = A[k, j] * invp
                aj_k1 = A[k + 1, j] * invp
                for i in (k + 2):(j - 1)
                    # For skew-symmetric [B, -C^T; C, D], Schur complement is D + C B^{-1} C^T:
                    # Pf([0 p a b; -p 0 c d; -a -c 0 e; -b -d -e 0]) = p (e - (a d - c b)/p).
                    A[i, j] -= A[k, i] * aj_k1 - A[k + 1, i] * aj_k
                    A[j, i] = -A[i, j]
                end
            end
        end
    end
    return sgn < 0 ? logpf + ComplexF64(0.0, π) : logpf
end

# ---------------------------------------------------------------------------
# Evaluation of log(Psi_0) and exact holomorphic (grad ln|Psi_0|, A_tilde_0)
# ---------------------------------------------------------------------------

function eval_base_log(s::LaughlinState, xis::Vector{Spinor})::ComplexF64
    N = s.N; m = s.m
    lp = ComplexF64(0.0)
    @inbounds for i in 1:(N - 1)
        ui, vi = xis[i][1], xis[i][2]
        for j in (i + 1):N
            zij = ui * xis[j][2] - vi * xis[j][1]
            pow = ((s.defect === :sr_exciton || s.defect === :sr_qp) && i == 1) ? (m - 1) : m
            lp += pow * log(zij)
        end
    end
    if s.defect === :qh
        @inbounds for i in 1:N
            lp += log(xis[i][2])
        end
    elseif s.defect === :sr_exciton
        lp += (N - 1) * log(xis[1][1])
        @inbounds for i in 2:N
            lp += log(xis[i][1])
        end
    elseif s.defect === :sr_qp
        if N > 2
            lp += (N - 2) * log(xis[1][1])
        end
    end
    return lp
end

function eval_base_log_and_grad!(
    gr::Vector{Vec3}, gi::Vector{Vec3},
    s::LaughlinState, xis::Vector{Spinor}, rhats::Vector{Vec3}
)::ComplexF64
    N = s.N; m = s.m; R = sphere_radius(s)
    lp = ComplexF64(0.0)
    alphas = zeros(ComplexF64, N)
    betas = zeros(ComplexF64, N)
    is_sr = (s.defect === :sr_exciton || s.defect === :sr_qp)
    @inbounds for i in 1:(N - 1)
        ui, vi = xis[i][1], xis[i][2]
        for j in (i + 1):N
            uj, vj = xis[j][1], xis[j][2]
            zij = ui * vj - vi * uj
            pow = (is_sr && i == 1) ? Float64(m - 1) : Float64(m)
            lp += pow * log(zij)
            invz = pow / zij
            alphas[i] += invz * vj
            betas[i] -= invz * uj
            alphas[j] -= invz * vi
            betas[j] += invz * ui
        end
    end
    if s.defect === :qh
        @inbounds for i in 1:N
            vi = xis[i][2]
            lp += log(vi)
            betas[i] += 1.0 / vi
        end
    elseif s.defect === :sr_exciton
        u1 = xis[1][1]
        lp += (N - 1) * log(u1)
        alphas[1] += (N - 1) / u1
        @inbounds for i in 2:N
            ui = xis[i][1]
            lp += log(ui)
            alphas[i] += 1.0 / ui
        end
    elseif s.defect === :sr_qp
        if N > 2
            u1 = xis[1][1]
            lp += (N - 2) * log(u1)
            alphas[1] += (N - 2) / u1
        end
    end
    @inbounds for i in 1:N
        gr[i], gi[i] = holo_grad_from_uv(alphas[i], betas[i], xis[i], rhats[i], s.Q2, R)
    end
    return lp
end

function eval_base_log(s::TwoBodyState, xis::Vector{Spinor})::ComplexF64
    u1, v1 = xis[1][1], xis[1][2]
    u2, v2 = xis[2][1], xis[2][2]
    z12 = u1 * v2 - v1 * u2
    L = s.Q2 - s.m_rel
    lp = ComplexF64(0.0)
    s.m_rel > 0 && (lp += s.m_rel * log(z12))
    L > 0 && (lp += L * (log(u1) + log(u2)))
    return lp
end

function eval_base_log_and_grad!(
    gr::Vector{Vec3}, gi::Vector{Vec3},
    s::TwoBodyState, xis::Vector{Spinor}, rhats::Vector{Vec3}
)::ComplexF64
    u1, v1 = xis[1][1], xis[1][2]
    u2, v2 = xis[2][1], xis[2][2]
    z12 = u1 * v2 - v1 * u2
    L = s.Q2 - s.m_rel
    R = sphere_radius(s)
    lp = ComplexF64(0.0)
    a1 = ComplexF64(0.0); b1 = ComplexF64(0.0)
    a2 = ComplexF64(0.0); b2 = ComplexF64(0.0)
    if s.m_rel > 0
        lp += s.m_rel * log(z12)
        iz = s.m_rel / z12
        a1 += iz * v2; b1 -= iz * u2
        a2 -= iz * v1; b2 += iz * u1
    end
    if L > 0
        lp += L * (log(u1) + log(u2))
        a1 += L / u1; a2 += L / u2
    end
    gr[1], gi[1] = holo_grad_from_uv(a1, b1, xis[1], rhats[1], s.Q2, R)
    gr[2], gi[2] = holo_grad_from_uv(a2, b2, xis[2], rhats[2], s.Q2, R)
    return lp
end

function eval_base_log(s::HalperinState, xis::Vector{Spinor})::ComplexF64
    N = s.N; Nu = s.N_up
    lp = ComplexF64(0.0)
    @inbounds for i in 1:(N - 1)
        ui, vi = xis[i][1], xis[i][2]
        for j in (i + 1):N
            zij = ui * xis[j][2] - vi * xis[j][1]
            pow = (i <= Nu && j <= Nu) ? s.m1 : ((i > Nu && j > Nu) ? s.m2 : s.n)
            lp += pow * log(zij)
        end
    end
    return lp
end

function eval_base_log_and_grad!(
    gr::Vector{Vec3}, gi::Vector{Vec3},
    s::HalperinState, xis::Vector{Spinor}, rhats::Vector{Vec3}
)::ComplexF64
    N = s.N; Nu = s.N_up; R = sphere_radius(s)
    lp = ComplexF64(0.0)
    alphas = zeros(ComplexF64, N); betas = zeros(ComplexF64, N)
    @inbounds for i in 1:(N - 1)
        ui, vi = xis[i][1], xis[i][2]
        for j in (i + 1):N
            uj, vj = xis[j][1], xis[j][2]
            zij = ui * vj - vi * uj
            pow = Float64((i <= Nu && j <= Nu) ? s.m1 : ((i > Nu && j > Nu) ? s.m2 : s.n))
            lp += pow * log(zij)
            invz = pow / zij
            alphas[i] += invz * vj; betas[i] -= invz * uj
            alphas[j] -= invz * vi; betas[j] += invz * ui
        end
    end
    @inbounds for i in 1:N
        gr[i], gi[i] = holo_grad_from_uv(alphas[i], betas[i], xis[i], rhats[i], s.Q2, R)
    end
    return lp
end

# Moore-Read Pfaffian exact log and gradient (using d ln Pf(A) = 0.5 tr(A^{-1} dA)!)
function eval_base_log(s::MooreReadState, xis::Vector{Spinor})::ComplexF64
    N = s.N; pv2 = 2 * s.p_vort
    A = zeros(ComplexF64, N, N)
    lp = ComplexF64(0.0)
    @inbounds for i in 1:(N - 1)
        ui, vi = xis[i][1], xis[i][2]
        for j in (i + 1):N
            zij = ui * xis[j][2] - vi * xis[j][1]
            lp += pv2 * log(zij)
            invz = 1.0 / zij
            A[i, j] = invz
            A[j, i] = -invz
        end
    end
    return lp + log_pfaffian_skew(A)
end

function eval_base_log_and_grad!(
    gr::Vector{Vec3}, gi::Vector{Vec3},
    s::MooreReadState, xis::Vector{Spinor}, rhats::Vector{Vec3}
)::ComplexF64
    N = s.N; pv2 = Float64(2 * s.p_vort); R = sphere_radius(s)
    A = zeros(ComplexF64, N, N)
    lp = ComplexF64(0.0)
    alphas = zeros(ComplexF64, N); betas = zeros(ComplexF64, N)
    @inbounds for i in 1:(N - 1)
        ui, vi = xis[i][1], xis[i][2]
        for j in (i + 1):N
            uj, vj = xis[j][1], xis[j][2]
            zij = ui * vj - vi * uj
            lp += pv2 * log(zij)
            invz = 1.0 / zij
            A[i, j] = invz; A[j, i] = -invz
            piz = pv2 * invz
            alphas[i] += piz * vj; betas[i] -= piz * uj
            alphas[j] -= piz * vi; betas[j] += piz * ui
        end
    end
    lp += log_pfaffian_skew(A)
    Ainv = inv(A)
    # d ln Pf(A) = 0.5 * sum_{i,j} Ainv[j, i] dA[i, j] = sum_{i<j} Ainv[j, i] d(1/z_ij)
    # since Ainv is skew-symmetric (Ainv[i,j] = -Ainv[j,i]) and dA[j,i] = -dA[i,j].
    # d(1/z_ij) = -1/z_ij^2 * (vj du_i - uj dv_i - vi du_j + ui dv_j)
    @inbounds for i in 1:(N - 1)
        ui, vi = xis[i][1], xis[i][2]
        for j in (i + 1):N
            uj, vj = xis[j][1], xis[j][2]
            w = -Ainv[j, i] * (A[i, j] * A[i, j])
            alphas[i] += w * vj; betas[i] -= w * uj
            alphas[j] -= w * vi; betas[j] += w * ui
        end
    end
    @inbounds for i in 1:N
        gr[i], gi[i] = holo_grad_from_uv(alphas[i], betas[i], xis[i], rhats[i], s.Q2, R)
    end
    return lp
end

# ---------------------------------------------------------------------------
# Jain-Kamilla LLL-projected CF state evaluation + exact O(N^3) analytical grad
# ---------------------------------------------------------------------------
# Index map for power sums f_j(r, s) with 1 <= r + s <= 3:
#   order 1: (1,0)->1, (0,1)->2
#   order 2: (2,0)->3, (1,1)->4, (0,2)->5
#   order 3: (3,0)->6, (2,1)->7, (1,2)->8, (0,3)->9
# Order 4 (for derivative of n=3 w.r.t. u_j, v_j): (4,0)->10, (3,1)->11, (2,2)->12, (1,3)->13, (0,4)->14

@inline function _cpow(z::ComplexF64, k::Int)::ComplexF64
    k == 0 && return ComplexF64(1.0, 0.0)
    k == 1 && return z
    k == 2 && return z * z
    return z^k
end

function _compute_jk_fsums(xis::Vector{Spinor}, max_ord::Int)
    N = length(xis)
    nf = max_ord == 0 ? 0 : (max_ord == 1 ? 2 : (max_ord == 2 ? 5 : (max_ord == 3 ? 9 : 14)))
    fs = zeros(ComplexF64, nf, N)
    max_ord == 0 && return fs
    @inbounds for j in 1:N
        uj, vj = xis[j][1], xis[j][2]
        for k in 1:N
            k == j && continue
            uk, vk = xis[k][1], xis[k][2]
            invz = 1.0 / (uj * vk - vj * uk)
            g1 = vk * invz
            g2 = -uk * invz
            fs[1, j] += g1
            fs[2, j] += g2
            if max_ord >= 2
                g11 = g1 * g1; g12 = g1 * g2; g22 = g2 * g2
                fs[3, j] += g11; fs[4, j] += g12; fs[5, j] += g22
                if max_ord >= 3
                    g111 = g11 * g1; g112 = g11 * g2; g122 = g12 * g2; g222 = g22 * g2
                    fs[6, j] += g111; fs[7, j] += g112; fs[8, j] += g122; fs[9, j] += g222
                    if max_ord >= 4
                        fs[10, j] += g111 * g1; fs[11, j] += g111 * g2
                        fs[12, j] += g112 * g2; fs[13, j] += g122 * g2
                        fs[14, j] += g222 * g2
                    end
                end
            end
        end
    end
    return fs
end

@inline function _jk_P(a::Int, b::Int, p::Float64, fs::Matrix{ComplexF64}, j::Int)::ComplexF64
    n = a + b
    n == 0 && return ComplexF64(1.0, 0.0)
    f10 = fs[1, j]; f01 = fs[2, j]
    if n == 1
        return a == 1 ? p * f10 : p * f01
    elseif n == 2
        if a == 2
            return p * (p * f10 * f10 - fs[3, j])
        elseif a == 1
            return p * (p * f10 * f01 - fs[4, j])
        else
            return p * (p * f01 * f01 - fs[5, j])
        end
    elseif n == 3
        p2 = p * p; p3 = p2 * p
        f20 = fs[3, j]; f11 = fs[4, j]; f02 = fs[5, j]
        if a == 3
            return p3 * f10^3 - 3.0 * p2 * f10 * f20 + 2.0 * p * fs[6, j]
        elseif a == 2
            return p3 * f10 * f10 * f01 - p2 * (2.0 * f10 * f11 + f01 * f20) + 2.0 * p * fs[7, j]
        elseif a == 1
            return p3 * f10 * f01 * f01 - p2 * (2.0 * f01 * f11 + f10 * f02) + 2.0 * p * fs[8, j]
        else
            return p3 * f01^3 - 3.0 * p2 * f01 * f02 + 2.0 * p * fs[9, j]
        end
    else
        error("JK order n=$n > 3 not implemented")
    end
end

# Accumulate w * dP(a,b)/df_j(idx) into gam[idx, j]
@inline function _accum_dP_df!(gam::Matrix{ComplexF64}, j::Int, a::Int, b::Int, p::Float64,
                               fs::Matrix{ComplexF64}, w::ComplexF64)
    n = a + b
    n == 0 && return
    if n == 1
        if a == 1
            gam[1, j] += w * p
        else
            gam[2, j] += w * p
        end
    elseif n == 2
        f10 = fs[1, j]; f01 = fs[2, j]; p2 = p * p
        if a == 2
            gam[1, j] += w * 2.0 * p2 * f10
            gam[3, j] -= w * p
        elseif a == 1
            gam[1, j] += w * p2 * f01
            gam[2, j] += w * p2 * f10
            gam[4, j] -= w * p
        else
            gam[2, j] += w * 2.0 * p2 * f01
            gam[5, j] -= w * p
        end
    elseif n == 3
        f10 = fs[1, j]; f01 = fs[2, j]
        f20 = fs[3, j]; f11 = fs[4, j]; f02 = fs[5, j]
        p2 = p * p; p3 = p2 * p
        if a == 3
            gam[1, j] += w * (3.0 * p3 * f10 * f10 - 3.0 * p2 * f20)
            gam[3, j] -= w * 3.0 * p2 * f10
            gam[6, j] += w * 2.0 * p
        elseif a == 2
            gam[1, j] += w * (2.0 * p3 * f10 * f01 - 2.0 * p2 * f11)
            gam[2, j] += w * (p3 * f10 * f10 - p2 * f20)
            gam[3, j] -= w * p2 * f01
            gam[4, j] -= w * 2.0 * p2 * f10
            gam[7, j] += w * 2.0 * p
        elseif a == 1
            gam[1, j] += w * (p3 * f01 * f01 - p2 * f02)
            gam[2, j] += w * (2.0 * p3 * f10 * f01 - 2.0 * p2 * f11)
            gam[4, j] -= w * 2.0 * p2 * f01
            gam[5, j] -= w * p2 * f10
            gam[8, j] += w * 2.0 * p
        else
            gam[2, j] += w * (3.0 * p3 * f01 * f01 - 3.0 * p2 * f02)
            gam[5, j] -= w * 3.0 * p2 * f01
            gam[9, j] += w * 2.0 * p
        end
    end
end

@inline function _jk_orbital_val(q2::Int, o::JainCFOrbital, uj::ComplexF64, vj::ComplexF64,
                                 p::Float64, fs::Matrix{ComplexF64}, j::Int)::ComplexF64
    n = o.n; m2 = o.m2
    acc = ComplexF64(0.0, 0.0)
    for s in 0:n
        k_top = q2 + n
        k_bot = div(q2 + 2 * n - m2, 2) - s
        (0 <= k_bot <= k_top) || continue
        eu = div(q2 + m2, 2) + s
        ev = k_bot
        cb = (iseven(s) ? 1.0 : -1.0) * Float64(binomial(n, s)) * Float64(binomial(k_top, k_bot))
        acc += cb * _cpow(uj, eu) * _cpow(vj, ev) * _jk_P(s, n - s, p, fs, j)
    end
    return o.norm_factor * acc
end

function _build_cf_mat(q2::Int, orbs::Vector{JainCFOrbital}, row_indices::UnitRange{Int},
                       xis::Vector{Spinor}, p::Float64, fs::Matrix{ComplexF64})::Matrix{ComplexF64}
    nr = length(row_indices)
    M = Matrix{ComplexF64}(undef, nr, nr)
    @inbounds for (col, o) in enumerate(orbs)
        for (r, j) in enumerate(row_indices)
            M[r, col] = _jk_orbital_val(q2, o, xis[j][1], xis[j][2], p, fs, j)
        end
    end
    return M
end

function _logdet_c(M::Matrix{ComplexF64})::ComplexF64
    size(M, 1) == 0 && return ComplexF64(0.0, 0.0)
    F = lu(M; check=false)
    issuccess(F) || return ComplexF64(-Inf, 0.0)
    la, sgn = logabsdet(F)
    return ComplexF64(la, angle(sgn))
end

function eval_base_log(s::JainCFState, xis::Vector{Spinor})::ComplexF64
    N = s.N; pv2 = 2 * s.p_vort; p = Float64(s.p_vort)
    lj = ComplexF64(0.0)
    @inbounds for i in 1:(N - 1)
        ui, vi = xis[i][1], xis[i][2]
        for j in (i + 1):N
            lj += pv2 * log(ui * xis[j][2] - vi * xis[j][1])
        end
    end
    fs = _compute_jk_fsums(xis, s.nmax)
    nterm = length(s.coeffs)
    if nterm == 1
        Mu = _build_cf_mat(s.q2, s.up_orbs[1], 1:s.N_up, xis, p, fs)
        ld = _logdet_c(Mu)
        if s.N_dn > 0
            Md = _build_cf_mat(s.q2, s.dn_orbs[1], (s.N_up + 1):N, xis, p, fs)
            ld += _logdet_c(Md)
        end
        return lj + log(ComplexF64(s.coeffs[1])) + ld
    else
        lds = Vector{ComplexF64}(undef, nterm)
        maxre = -Inf
        for t in 1:nterm
            Mu = _build_cf_mat(s.q2, s.up_orbs[t], 1:s.N_up, xis, p, fs)
            ld = _logdet_c(Mu)
            if s.N_dn > 0
                Md = _build_cf_mat(s.q2, s.dn_orbs[t], (s.N_up + 1):N, xis, p, fs)
                ld += _logdet_c(Md)
            end
            lds[t] = ld
            if real(ld) > maxre
                maxre = real(ld)
            end
        end
        isfinite(maxre) || return ComplexF64(-Inf, 0.0)
        tot = ComplexF64(0.0)
        for t in 1:nterm
            tot += s.coeffs[t] * exp(lds[t] - maxre)
        end
        return lj + maxre + log(tot)
    end
end

function _accum_cf_block_grad!(
    alphas::Vector{ComplexF64}, betas::Vector{ComplexF64}, gam::Matrix{ComplexF64},
    weight::ComplexF64, q2::Int, orbs::Vector{JainCFOrbital}, row_indices::UnitRange{Int},
    xis::Vector{Spinor}, p::Float64, fs::Matrix{ComplexF64}, Minv::Matrix{ComplexF64}
)
    @inbounds for (col, o) in enumerate(orbs)
        n = o.n; m2 = o.m2; nf = o.norm_factor
        for (r, j) in enumerate(row_indices)
            wj = weight * Minv[col, r] * nf
            uj, vj = xis[j][1], xis[j][2]
            for s in 0:n
                k_top = q2 + n
                k_bot = div(q2 + 2 * n - m2, 2) - s
                (0 <= k_bot <= k_top) || continue
                eu = div(q2 + m2, 2) + s
                ev = k_bot
                cb = (iseven(s) ? 1.0 : -1.0) * Float64(binomial(n, s)) * Float64(binomial(k_top, k_bot))
                Pval = _jk_P(s, n - s, p, fs, j)
                upow = _cpow(uj, eu)
                vpow = _cpow(vj, ev)
                # Explicit u_j, v_j derivatives
                if eu > 0
                    alphas[j] += wj * cb * eu * _cpow(uj, eu - 1) * vpow * Pval
                end
                if ev > 0
                    betas[j] += wj * cb * ev * upow * _cpow(vj, ev - 1) * Pval
                end
                # Implicit dependence through f_j(r, s)
                if n > 0
                    _accum_dP_df!(gam, j, s, n - s, p, fs, wj * cb * upow * vpow)
                end
            end
        end
    end
end

function eval_base_log_and_grad!(
    gr::Vector{Vec3}, gi::Vector{Vec3},
    s::JainCFState, xis::Vector{Spinor}, rhats::Vector{Vec3}
)::ComplexF64
    N = s.N; pv2 = Float64(2 * s.p_vort); p = Float64(s.p_vort); R = sphere_radius(s)
    lj = ComplexF64(0.0)
    alphas = zeros(ComplexF64, N)
    betas = zeros(ComplexF64, N)
    @inbounds for i in 1:(N - 1)
        ui, vi = xis[i][1], xis[i][2]
        for j in (i + 1):N
            uj, vj = xis[j][1], xis[j][2]
            zij = ui * vj - vi * uj
            lj += pv2 * log(zij)
            invz = pv2 / zij
            alphas[i] += invz * vj; betas[i] -= invz * uj
            alphas[j] -= invz * vi; betas[j] += invz * ui
        end
    end
    fs = _compute_jk_fsums(xis, s.nmax)
    nf = size(fs, 1)
    gam = zeros(ComplexF64, nf, N)
    nterm = length(s.coeffs)
    if nterm == 1
        Mu = _build_cf_mat(s.q2, s.up_orbs[1], 1:s.N_up, xis, p, fs)
        Fu = lu(Mu)
        la, sgn = logabsdet(Fu)
        ld = ComplexF64(la, angle(sgn))
        _accum_cf_block_grad!(alphas, betas, gam, ComplexF64(1.0), s.q2, s.up_orbs[1], 1:s.N_up, xis, p, fs, inv(Fu))
        if s.N_dn > 0
            Md = _build_cf_mat(s.q2, s.dn_orbs[1], (s.N_up + 1):N, xis, p, fs)
            Fd = lu(Md)
            lad, sgnd = logabsdet(Fd)
            ld += ComplexF64(lad, angle(sgnd))
            _accum_cf_block_grad!(alphas, betas, gam, ComplexF64(1.0), s.q2, s.dn_orbs[1], (s.N_up + 1):N, xis, p, fs, inv(Fd))
        end
        lp = lj + log(ComplexF64(s.coeffs[1])) + ld
    else
        Fus = Vector{Any}(undef, nterm)
        Fds = Vector{Any}(undef, nterm)
        lds = Vector{ComplexF64}(undef, nterm)
        maxre = -Inf
        for t in 1:nterm
            Mu = _build_cf_mat(s.q2, s.up_orbs[t], 1:s.N_up, xis, p, fs)
            Fu = lu(Mu; check=false)
            Fus[t] = Fu
            if !issuccess(Fu)
                lds[t] = ComplexF64(-Inf, 0.0)
                continue
            end
            la, sgn = logabsdet(Fu)
            ld = ComplexF64(la, angle(sgn))
            if s.N_dn > 0
                Md = _build_cf_mat(s.q2, s.dn_orbs[t], (s.N_up + 1):N, xis, p, fs)
                Fd = lu(Md; check=false)
                Fds[t] = Fd
                if !issuccess(Fd)
                    lds[t] = ComplexF64(-Inf, 0.0)
                    continue
                end
                lad, sgnd = logabsdet(Fd)
                ld += ComplexF64(lad, angle(sgnd))
            end
            lds[t] = ld
            if real(ld) > maxre
                maxre = real(ld)
            end
        end
        tot = ComplexF64(0.0)
        ws = Vector{ComplexF64}(undef, nterm)
        for t in 1:nterm
            ws[t] = isfinite(real(lds[t])) ? s.coeffs[t] * exp(lds[t] - maxre) : ComplexF64(0.0)
            tot += ws[t]
        end
        invtot = 1.0 / tot
        for t in 1:nterm
            wt = ws[t] * invtot
            abs(wt) < 1e-18 && continue
            _accum_cf_block_grad!(alphas, betas, gam, wt, s.q2, s.up_orbs[t], 1:s.N_up, xis, p, fs, inv(Fus[t]))
            if s.N_dn > 0
                _accum_cf_block_grad!(alphas, betas, gam, wt, s.q2, s.dn_orbs[t], (s.N_up + 1):N, xis, p, fs, inv(Fds[t]))
            end
        end
        lp = lj + maxre + log(tot)
    end

    # Push gam[idx, j] back to alphas, betas in ONE O(N^2) pass!
    # Recall term (j, k) of f_j(r, s) is T = g1^r g2^s where g1 = v_k / z_jk, g2 = -u_k / z_jk, z_jk = u_j v_k - v_j u_k.
    # Derivatives w.r.t. (u_j, v_j):
    #   dT/du_j = -(r+s) T g1,   dT/dv_j = -(r+s) T g2.
    # Derivatives w.r.t. (u_k, v_k):
    #   dg1/du_k = v_k v_j / z_jk^2 = g1 * (v_j/z_jk),   dg1/dv_k = (z_jk - v_k u_j)/z_jk^2 = -v_j u_k / z_jk^2 = g2 * (v_j/z_jk)
    #   dg2/du_k = (-z_jk - u_k v_j)/z_jk^2 = -u_j v_k / z_jk^2 = -g1 * (u_j/z_jk)
    #   dg2/dv_k = u_k u_j / z_jk^2 = -g2 * (u_j/z_jk)
    # Wait: simplify!
    #   dT/du_k = r g1^{r-1} g2^s * g1 (v_j/z_jk) + s g1^r g2^{s-1} * (-g1 u_j/z_jk)
    #           = (r v_j T - s u_j g1^{r+1} g2^{s-1}) / z_jk
    #   dT/dv_k = (r v_j g1^{r-1} g2^{s+1} - s u_j T) / z_jk
    # Check identity u_k dT/du_k + v_k dT/dv_k = 0 (since T is degree 0 in (u_k, v_k)!):
    #   r v_j g1^{r-1} g2^s (u_k g1 + v_k g2) = r v_j ... (u_k v_k - v_k u_k)/z_jk = 0! EXACT!
    if s.nmax >= 1
        @inbounds for j in 1:N
            uj, vj = xis[j][1], xis[j][2]
            g10 = gam[1, j]; g01 = gam[2, j]
            g20 = s.nmax >= 2 ? gam[3, j] : zero(ComplexF64)
            g11 = s.nmax >= 2 ? gam[4, j] : zero(ComplexF64)
            g02 = s.nmax >= 2 ? gam[5, j] : zero(ComplexF64)
            g30 = s.nmax >= 3 ? gam[6, j] : zero(ComplexF64)
            g21 = s.nmax >= 3 ? gam[7, j] : zero(ComplexF64)
            g12 = s.nmax >= 3 ? gam[8, j] : zero(ComplexF64)
            g03 = s.nmax >= 3 ? gam[9, j] : zero(ComplexF64)
            for k in 1:N
                k == j && continue
                uk, vk = xis[k][1], xis[k][2]
                invz = 1.0 / (uj * vk - vj * uk)
                h1 = vk * invz; h2 = -uk * invz
                vj_z = vj * invz; uj_z = uj * invz
                # order 1: (1,0) and (0,1)
                alphas[j] -= (g10 * h1 + g01 * h2) * h1
                betas[j]  -= (g10 * h1 + g01 * h2) * h2
                alphas[k] += (g10 * vj_z - g01 * uj_z) * h1
                betas[k]  += (g10 * vj_z - g01 * uj_z) * h2
                if s.nmax >= 2
                    h11 = h1 * h1; h12 = h1 * h2; h22 = h2 * h2
                    t2 = 2.0 * (g20 * h11 + g11 * h12 + g02 * h22)
                    alphas[j] -= t2 * h1
                    betas[j]  -= t2 * h2
                    # dT/du_k, dT/dv_k for (2,0), (1,1), (0,2):
                    #   (2,0): du_k = 2 vj_z h11, dv_k = 2 vj_z h12
                    #   (1,1): du_k = vj_z h12 - uj_z h11, dv_k = vj_z h22 - uj_z h12
                    #   (0,2): du_k = -2 uj_z h12, dv_k = -2 uj_z h22
                    alphas[k] += g20 * (2.0 * vj_z * h11) + g11 * (vj_z * h12 - uj_z * h11) + g02 * (-2.0 * uj_z * h12)
                    betas[k]  += g20 * (2.0 * vj_z * h12) + g11 * (vj_z * h22 - uj_z * h12) + g02 * (-2.0 * uj_z * h22)
                    if s.nmax >= 3
                        h30 = h11 * h1; h21 = h11 * h2; h12p = h12 * h2; h03 = h22 * h2
                        t3 = 3.0 * (g30 * h30 + g21 * h21 + g12 * h12p + g03 * h03)
                        alphas[j] -= t3 * h1
                        betas[j]  -= t3 * h2
                        alphas[k] += g30 * (3.0 * vj_z * h30) +
                                     g21 * (2.0 * vj_z * h21 - uj_z * h30) +
                                     g12 * (vj_z * h12p - 2.0 * uj_z * h21) +
                                     g03 * (-3.0 * uj_z * h12p)
                        betas[k]  += g30 * (3.0 * vj_z * h21) +
                                     g21 * (2.0 * vj_z * h12p - uj_z * h21) +
                                     g12 * (vj_z * h03 - 2.0 * uj_z * h12p) +
                                     g03 * (-3.0 * uj_z * h03)
                    end
                end
            end
        end
    end

    @inbounds for i in 1:N
        gr[i], gi[i] = holo_grad_from_uv(alphas[i], betas[i], xis[i], rhats[i], s.Q2, R)
    end
    return lp
end

# ---------------------------------------------------------------------------
# Symmetry-exact O(K N^2) dressing: J_re^(2) (with Kato cusp), J_im^(3), Backflow
# ---------------------------------------------------------------------------

"""
    DressingParams

Parameters of the symmetry-preserving O(K N^2) wavefunction dressing on S^2:
  - `cusp_same`, `cusp_opp`: exact 2D Kato cusp amplitudes kappa / (2 M + 1) (0 for finite thickness)
  - `r_cusp`: cusp screening scale (in l_B) for u_cusp(d) = c * d / (1 + d / r_cusp)
  - `sig_j2`: Gaussian/rational length scales for smooth 2-body Jastrow basis
      phi_a(d) = (1 + (d / sig_a)^2)^(-1/2)   [zero slope at d=0, exact 1/d plasmon tail!]
    followed by Gaussian short-range modes exp(-0.5 * (d / sig_g)^2)
  - `c_j2_same`, `c_j2_opp`: linear coefficients of phi_a(d)
  - `sig_ch`: radial Gaussian scales for the O(K N^2) 3-body chiral phase:
      chi_{ab} = sum_k r_hat_k . (v_k^(a) x v_k^(b)),   v_k^(a) = sum_{j!=k} exp(-0.5*(d_kj/sig_a)^2) r_hat_j
  - `c_im`: coefficients for all pairs 1 <= a < b <= length(sig_ch)
  - `sig_bf`: radial Gaussian scales for O(3)-equivariant Feynman-Cohen backflow:
      R_i = r_hat_i + sum_a c_bf[a] sum_{j!=i} exp(-0.5*(d_ij/sig_bf[a])^2) (r_hat_i - r_hat_j)
  - `c_bf`: backflow coefficients (when all zero, fast analytical LLL kinetic formula is used!)
"""
mutable struct DressingParams
    cusp_same::Float64
    cusp_opp::Float64
    r_cusp::Float64
    sig_j2_rat::Vector{Float64}
    sig_j2_gau::Vector{Float64}
    c_j2_same::Vector{Float64}
    c_j2_opp::Vector{Float64}
    sig_ch::Vector{Float64}
    c_im::Vector{Float64}
    sig_bf::Vector{Float64}
    c_bf::Vector{Float64}
    has_opp_spin::Bool
end

function default_dressing(
    base::AbstractBaseState, V::AbstractInteraction, kappa::Float64;
    r_cusp::Float64=2.0,
    sig_j2_rat::Vector{Float64}=[1.5, 3.5],
    sig_j2_gau::Vector{Float64}=[0.7, 1.2, 2.2, 4.0],
    sig_ch::Vector{Float64}=[0.7, 1.3, 2.2, 3.6],
    sig_bf::Vector{Float64}=[1.0, 2.0, 3.5],
    use_cusp::Bool=true
)
    Ms, Mo = cusp_powers(base)
    has_opp = any(==(-1), spin_vector(base)) && any(==(1), spin_vector(base))
    cs = (use_cusp && has_coulomb_cusp(V) && kappa > 0.0) ? (kappa / (2 * Ms + 1)) : 0.0
    co = (use_cusp && has_coulomb_cusp(V) && kappa > 0.0 && has_opp) ? (kappa / (2 * Mo + 1)) : 0.0
    nj2 = length(sig_j2_rat) + length(sig_j2_gau)
    nch = length(sig_ch)
    nim = div(nch * (nch - 1), 2)
    return DressingParams(
        cs, co, r_cusp,
        copy(sig_j2_rat), copy(sig_j2_gau),
        zeros(nj2), zeros(nj2),
        copy(sig_ch), zeros(nim),
        copy(sig_bf), zeros(length(sig_bf)),
        has_opp
    )
end

Base.copy(d::DressingParams) = DressingParams(
    d.cusp_same, d.cusp_opp, d.r_cusp,
    copy(d.sig_j2_rat), copy(d.sig_j2_gau),
    copy(d.c_j2_same), copy(d.c_j2_opp),
    copy(d.sig_ch), copy(d.c_im),
    copy(d.sig_bf), copy(d.c_bf),
    d.has_opp_spin
)

@inline has_backflow(d::DressingParams) = any(!=(0.0), d.c_bf)
@inline has_chiral_phase(d::DressingParams) = any(!=(0.0), d.c_im)

@inline function _j2_basis_val(d::DressingParams, a::Int, r::Float64)::Float64
    nr = length(d.sig_j2_rat)
    if a <= nr
        x = r / d.sig_j2_rat[a]
        return 1.0 / sqrt(1.0 + x * x)
    else
        x = r / d.sig_j2_gau[a - nr]
        return exp(-0.5 * x * x)
    end
end

@inline function _j2_val_d1_d2(d::DressingParams, r::Float64, same_spin::Bool)::Tuple{Float64,Float64,Float64}
    c = same_spin ? d.cusp_same : d.cusp_opp
    coeffs = same_spin ? d.c_j2_same : d.c_j2_opp
    u = 0.0; u1 = 0.0; u2 = 0.0
    if c != 0.0
        invrc = 1.0 / d.r_cusp
        den = 1.0 + r * invrc
        invd = 1.0 / den
        invd2 = invd * invd
        u += c * r * invd
        u1 += c * invd2
        u2 += -2.0 * c * invrc * invd2 * invd
    end
    nr = length(d.sig_j2_rat)
    @inbounds for a in 1:nr
        ca = coeffs[a]
        ca == 0.0 && continue
        invs = 1.0 / d.sig_j2_rat[a]
        invs2 = invs * invs
        x2 = r * r * invs2
        q = 1.0 / (1.0 + x2)
        sq = sqrt(q)
        u += ca * sq
        u1 += ca * (-r * invs2 * sq * q)
        u2 += ca * invs2 * (2.0 * x2 - 1.0) * sq * q * q
    end
    ng = length(d.sig_j2_gau)
    @inbounds for b in 1:ng
        cb = coeffs[nr + b]
        cb == 0.0 && continue
        invs = 1.0 / d.sig_j2_gau[b]
        invs2 = invs * invs
        x2 = r * r * invs2
        e = exp(-0.5 * x2)
        u += cb * e
        u1 += cb * (-r * invs2 * e)
        u2 += cb * invs2 * (x2 - 1.0) * e
    end
    return u, u1, u2
end

function eval_j2_val_grad_lap!(
    grad_j2::Vector{Vec3}, d::DressingParams, spins::Vector{Int}, rhats::Vector{Vec3}, R::Float64
)::Tuple{Float64,Float64}
    N = length(rhats)
    fill!(grad_j2, Vec3(0.0, 0.0, 0.0))
    jval = 0.0
    lap_sum = 0.0
    inv4R2 = 0.25 / (R * R)
    @inbounds for i in 1:(N - 1)
        ri = rhats[i]; si = spins[i]
        for j in (i + 1):N
            rj = rhats[j]
            dotij = clamp(dot(ri, rj), -1.0, 1.0)
            dij = R * sqrt(max(1e-28, 2.0 * (1.0 - dotij)))
            u, u1, u2 = _j2_val_d1_d2(d, dij, si == spins[j])
            jval += u
            if u1 != 0.0 || u2 != 0.0
                d2 = dij * dij
                # Each pair contributes to BOTH lap_i and lap_j!
                lap_pair = (1.0 - d2 * inv4R2) * u2 + (1.0 / dij - 3.0 * d2 * inv4R2 / dij) * u1
                lap_sum += 2.0 * lap_pair
                fac = u1 * (R / dij)
                grad_j2[i] += fac * (dotij * ri - rj)
                grad_j2[j] += fac * (dotij * rj - ri)
            end
        end
    end
    return jval, lap_sum
end

function eval_j2_basis_sums(d::DressingParams, spins::Vector{Int}, rhats::Vector{Vec3}, R::Float64)
    nj2 = length(d.c_j2_same)
    bs = zeros(Float64, nj2)
    bo = zeros(Float64, nj2)
    N = length(rhats)
    @inbounds for i in 1:(N - 1)
        ri = rhats[i]; si = spins[i]
        for j in (i + 1):N
            dotij = clamp(dot(ri, rhats[j]), -1.0, 1.0)
            dij = R * sqrt(max(1e-28, 2.0 * (1.0 - dotij)))
            same = (si == spins[j])
            tgt = same ? bs : bo
            for a in 1:nj2
                tgt[a] += _j2_basis_val(d, a, dij)
            end
        end
    end
    return bs, bo
end

# Exact O(K N^2) 3-body chiral phase basis values and S^2 gradients!
# chi_{ab} = sum_k r_hat_k . (v_k^(a) x v_k^(b)), v_k^(a) = sum_{j!=k} exp(-0.5*(d_kj/sig_a)^2) r_hat_j
function eval_chiral_basis_val_and_grads(sig_ch::Vector{Float64}, rhats::Vector{Vec3}, R::Float64)
    N = length(rhats)
    K = length(sig_ch)
    nim = div(K * (K - 1), 2)
    vals = zeros(Float64, nim)
    grads = [fill(Vec3(0.0, 0.0, 0.0), N) for _ in 1:nim]
    (K < 2 || N < 3) && return vals, grads

    invs2 = [1.0 / (s * s) for s in sig_ch]
    V = fill(Vec3(0.0, 0.0, 0.0), K, N)
    # Build v_k^(a)
    @inbounds for i in 1:(N - 1)
        ri = rhats[i]
        for j in (i + 1):N
            rj = rhats[j]
            d2 = R * R * max(0.0, 2.0 * (1.0 - clamp(dot(ri, rj), -1.0, 1.0)))
            for a in 1:K
                fa = exp(-0.5 * d2 * invs2[a])
                V[a, i] += fa * rj
                V[a, j] += fa * ri
            end
        end
    end

    mu = 0
    @inbounds for a in 1:(K - 1), b in (a + 1):K
        mu += 1
        g = grads[mu]
        wa = Vector{Vec3}(undef, N)
        wb = Vector{Vec3}(undef, N)
        val_mu = 0.0
        for k in 1:N
            rk = rhats[k]; va = V[a, k]; vb = V[b, k]
            cr = cross(va, vb)
            val_mu += dot(rk, cr)
            g[k] = cr
            wa[k] = cross(vb, rk)
            wb[k] = cross(rk, va)
        end
        vals[mu] = val_mu
        # Notice for f_a(d) = exp(-0.5 * d^2 / s_a^2), -R^2 * f'_a(d) / d = +R^2 * f_a(d) / s_a^2!
        # No division by d at all!! Completely smooth at d = 0!!
        R2sa = R * R * invs2[a]
        R2sb = R * R * invs2[b]
        for i in 1:(N - 1)
            ri = rhats[i]; wai = wa[i]; wbi = wb[i]
            for j in (i + 1):N
                rj = rhats[j]; waj = wa[j]; wbj = wb[j]
                d2 = R * R * max(0.0, 2.0 * (1.0 - clamp(dot(ri, rj), -1.0, 1.0)))
                fa = exp(-0.5 * d2 * invs2[a])
                fb = exp(-0.5 * d2 * invs2[b])
                # Contribution to unconstrained d/dr_i from vertex k=i and vertex k=j
                cij = R2sa * fa * dot(rj, wai) + R2sb * fb * dot(rj, wbi)
                cji = R2sa * fa * dot(ri, waj) + R2sb * fb * dot(ri, wbj)
                g[i] += fa * waj + fb * wbj + (cij + cji) * rj
                g[j] += fa * wai + fb * wbi + (cij + cji) * ri
            end
        end
        # Project to tangent space and divide by R
        invR = 1.0 / R
        for i in 1:N
            ri = rhats[i]; gi_raw = g[i]
            g[i] = (gi_raw - dot(gi_raw, ri) * ri) * invR
        end
    end
    return vals, grads
end

function eval_chiral_val_and_grad!(
    grad_im::Vector{Vec3}, d::DressingParams, rhats::Vector{Vec3}, R::Float64
)::Float64
    N = length(rhats)
    fill!(grad_im, Vec3(0.0, 0.0, 0.0))
    (!has_chiral_phase(d) || N < 3) && return 0.0
    K = length(d.sig_ch)
    invs2 = [1.0 / (s * s) for s in d.sig_ch]
    V = fill(Vec3(0.0, 0.0, 0.0), K, N)
    @inbounds for i in 1:(N - 1)
        ri = rhats[i]
        for j in (i + 1):N
            rj = rhats[j]
            d2 = R * R * max(0.0, 2.0 * (1.0 - clamp(dot(ri, rj), -1.0, 1.0)))
            for a in 1:K
                fa = exp(-0.5 * d2 * invs2[a])
                V[a, i] += fa * rj
                V[a, j] += fa * ri
            end
        end
    end
    # Accumulate W[a, k] = sum_{b > a} c_{ab} (v_k^b x r_k) + sum_{b < a} c_{ba} (r_k x v_k^b)
    W = fill(Vec3(0.0, 0.0, 0.0), K, N)
    val = 0.0
    mu = 0
    @inbounds for a in 1:(K - 1), b in (a + 1):K
        mu += 1
        c = d.c_im[mu]
        c == 0.0 && continue
        for k in 1:N
            rk = rhats[k]; va = V[a, k]; vb = V[b, k]
            cr = cross(va, vb)
            val += c * dot(rk, cr)
            grad_im[k] += c * cr
            W[a, k] += c * cross(vb, rk)
            W[b, k] += c * cross(rk, va)
        end
    end
    @inbounds for i in 1:(N - 1)
        ri = rhats[i]
        for j in (i + 1):N
            rj = rhats[j]
            d2 = R * R * max(0.0, 2.0 * (1.0 - clamp(dot(ri, rj), -1.0, 1.0)))
            sij = 0.0
            add_i = Vec3(0.0, 0.0, 0.0)
            add_j = Vec3(0.0, 0.0, 0.0)
            for a in 1:K
                fa = exp(-0.5 * d2 * invs2[a])
                wai = W[a, i]; waj = W[a, j]
                add_i += fa * waj
                add_j += fa * wai
                sij += (R * R * invs2[a]) * fa * (dot(rj, wai) + dot(ri, waj))
            end
            grad_im[i] += add_i + sij * rj
            grad_im[j] += add_j + sij * ri
        end
    end
    invR = 1.0 / R
    @inbounds for i in 1:N
        ri = rhats[i]; g = grad_im[i]
        grad_im[i] = (g - dot(g, ri) * ri) * invR
    end
    return val
end

# O(3)-equivariant Feynman-Cohen backflow spinors via exact geodesic parallel transport
function apply_backflow(
    d::DressingParams, xis::Vector{Spinor}, rhats::Vector{Vec3}, R::Float64
)::Tuple{Vector{Spinor},Vector{Vec3}}
    N = length(xis)
    if !has_backflow(d)
        return xis, rhats
    end
    K = length(d.sig_bf)
    invs2 = [1.0 / (s * s) for s in d.sig_bf]
    disp = fill(Vec3(0.0, 0.0, 0.0), N)
    @inbounds for i in 1:(N - 1)
        ri = rhats[i]
        for j in (i + 1):N
            rj = rhats[j]
            d2 = R * R * max(0.0, 2.0 * (1.0 - clamp(dot(ri, rj), -1.0, 1.0)))
            w = 0.0
            for a in 1:K
                ca = d.c_bf[a]
                ca == 0.0 && continue
                w += ca * exp(-0.5 * d2 * invs2[a])
            end
            dv = w * (ri - rj)
            disp[i] += dv
            disp[j] -= dv
        end
    end
    xi_bf = Vector{Spinor}(undef, N)
    r_bf = Vector{Vec3}(undef, N)
    @inbounds for i in 1:N
        ri = rhats[i]
        # Soft clamp displacement magnitude to prevent antipodal flip
        dt = disp[i] - dot(disp[i], ri) * ri
        nd = norm(dt)
        if nd > 0.8
            dt = dt * (0.8 * tanh(nd / 0.8) / nd)
        end
        Rraw = ri + dt
        Rh = Rraw / norm(Rraw)
        r_bf[i] = Rh
        xi_bf[i] = parallel_transport_to(xis[i], ri, Rh)
    end
    return xi_bf, r_bf
end

# ---------------------------------------------------------------------------
# Full wavefunction evaluation: log|Psi|, drift F_i = grad ln|Psi|, and
# exact local energy E_L = Re(H Psi / Psi) - N/(2 kappa)  (in E_C!)
# ---------------------------------------------------------------------------

function eval_potential(V::AbstractInteraction, rhats::Vector{Vec3}, R::Float64)::Float64
    N = length(rhats)
    pot = 0.0
    @inbounds for i in 1:(N - 1)
        ri = rhats[i]
        for j in (i + 1):N
            dotij = clamp(dot(ri, rhats[j]), -1.0, 1.0)
            dij = R * sqrt(max(1e-28, 2.0 * (1.0 - dotij)))
            pot += pair_potential(V, dij)
        end
    end
    return pot
end

function eval_full_log(base::AbstractBaseState, dress::DressingParams, xis::Vector{Spinor}, rhats::Vector{Vec3})::ComplexF64
    R = sphere_radius(base)
    xi_bf, _ = apply_backflow(dress, xis, rhats, R)
    lp = eval_base_log(base, xi_bf)
    # 2-body Jastrow
    N = length(rhats); spins = spin_vector(base)
    jr = 0.0
    @inbounds for i in 1:(N - 1)
        ri = rhats[i]; si = spins[i]
        for j in (i + 1):N
            dotij = clamp(dot(ri, rhats[j]), -1.0, 1.0)
            dij = R * sqrt(max(1e-28, 2.0 * (1.0 - dotij)))
            u, _, _ = _j2_val_d1_d2(dress, dij, si == spins[j])
            jr += u
        end
    end
    # 3-body chiral phase
    ji = 0.0
    if has_chiral_phase(dress) && N >= 3
        K = length(dress.sig_ch)
        invs2 = [1.0 / (s * s) for s in dress.sig_ch]
        V = fill(Vec3(0.0, 0.0, 0.0), K, N)
        @inbounds for i in 1:(N - 1)
            ri = rhats[i]
            for j in (i + 1):N
                rj = rhats[j]
                d2 = R * R * max(0.0, 2.0 * (1.0 - clamp(dot(ri, rj), -1.0, 1.0)))
                for a in 1:K
                    fa = exp(-0.5 * d2 * invs2[a])
                    V[a, i] += fa * rj
                    V[a, j] += fa * ri
                end
            end
        end
        mu = 0
        @inbounds for a in 1:(K - 1), b in (a + 1):K
            mu += 1
            c = dress.c_im[mu]
            c == 0.0 && continue
            for k in 1:N
                ji += c * dot(rhats[k], cross(V[a, k], V[b, k]))
            end
        end
    end
    return lp + ComplexF64(jr, ji)
end

struct EvalWorkspace
    gr0::Vector{Vec3}
    gi0::Vector{Vec3}
    gj2::Vector{Vec3}
    gim::Vector{Vec3}
    drift::Vector{Vec3}
end
EvalWorkspace(N::Int) = EvalWorkspace(
    fill(Vec3(0.0, 0.0, 0.0), N),
    fill(Vec3(0.0, 0.0, 0.0), N),
    fill(Vec3(0.0, 0.0, 0.0), N),
    fill(Vec3(0.0, 0.0, 0.0), N),
    fill(Vec3(0.0, 0.0, 0.0), N),
)

"""
    eval_state_local!(ws, base, dress, V, kappa, xis, rhats; bg=0.0, fd_eps=2e-4)

Evaluate at configuration `(xis, rhats)`:
  - `logabs`: ln |Psi(R)|
  - `drift` (stored in `ws.drift`): grad_{S^2, i} ln |Psi(R)|
  - `e_loc`: fixed-phase local energy Re(H Psi / Psi) - N/(2 kappa) + bg  [in units of E_C]
  - `k_loc`: excess kinetic local energy Re(K Psi / Psi) - N/(2 kappa)    [in units of E_C]
  - `v_loc`: electron-electron potential V(R) + bg                        [in units of E_C]

When `dress.c_bf == 0` and `base` is holomorphic LLL, uses 100% EXACT analytical derivatives.
When `dress.c_bf != 0`, uses exact geodesic parallel-transport central differences on `base(bf)`
combined with exact analytical `J_re^(2)` and `J_im^(3)`!
"""
function eval_state_local!(
    ws::EvalWorkspace, base::AbstractBaseState, dress::DressingParams,
    V::AbstractInteraction, kappa::Float64,
    xis::Vector{Spinor}, rhats::Vector{Vec3};
    bg::Float64=0.0, fd_eps::Float64=2e-4
)
    N = length(xis)
    R = sphere_radius(base)
    spins = spin_vector(base)
    v_loc = eval_potential(V, rhats, R) + bg
    j2_val, lap_j2 = eval_j2_val_grad_lap!(ws.gj2, dress, spins, rhats, R)
    eval_chiral_val_and_grad!(ws.gim, dress, rhats, R)

    if !has_backflow(dress) && is_holomorphic_lll(base)
        lp0 = eval_base_log_and_grad!(ws.gr0, ws.gi0, base, xis, rhats)
        logabs = real(lp0) + j2_val
        k_sum = lap_j2
        @inbounds for i in 1:N
            g0r = ws.gr0[i]; g0i = ws.gi0[i]
            gj = ws.gj2[i]; gi = ws.gim[i]
            ws.drift[i] = g0r + gj
            k_sum += dot(gj, gj) + 2.0 * dot(gj, g0r) - dot(gi, gi) - 2.0 * dot(gi, g0i)
        end
        k_loc = kappa > 0.0 ? (-0.5 / kappa) * k_sum : 0.0
        return (logabs=logabs, e_loc=k_loc + v_loc, k_loc=k_loc, v_loc=v_loc)
    else
        # Exact geodesic parallel-transport finite difference on ln Psi_0(backflow(R))!
        xi_bf0, _ = apply_backflow(dress, xis, rhats, R)
        lp0 = eval_base_log(base, xi_bf0)
        logabs = real(lp0) + j2_val
        xis_tmp = copy(xis)
        r_tmp = copy(rhats)
        ang = fd_eps / R
        inv2h = 0.5 / fd_eps
        invh2 = 1.0 / (fd_eps * fd_eps)
        k_raw = 0.0
        @inbounds for i in 1:N
            xi_orig = xis[i]; r_orig = rhats[i]
            e1, e2 = tangent_frame(r_orig)
            ca = cos(ang); sa = sin(ang)
            # Direction 1 (+/-)
            r_tmp[i] = ca * r_orig + sa * e1
            xis_tmp[i] = parallel_transport_dir(xi_orig, e1, ang)
            lp_1p = eval_base_log(base, apply_backflow(dress, xis_tmp, r_tmp, R)[1])
            r_tmp[i] = ca * r_orig - sa * e1
            xis_tmp[i] = parallel_transport_dir(xi_orig, e1, -ang)
            lp_1m = eval_base_log(base, apply_backflow(dress, xis_tmp, r_tmp, R)[1])
            # Direction 2 (+/-)
            r_tmp[i] = ca * r_orig + sa * e2
            xis_tmp[i] = parallel_transport_dir(xi_orig, e2, ang)
            lp_2p = eval_base_log(base, apply_backflow(dress, xis_tmp, r_tmp, R)[1])
            r_tmp[i] = ca * r_orig - sa * e2
            xis_tmp[i] = parallel_transport_dir(xi_orig, e2, -ang)
            lp_2m = eval_base_log(base, apply_backflow(dress, xis_tmp, r_tmp, R)[1])
            # Restore
            xis_tmp[i] = xi_orig; r_tmp[i] = r_orig
            # Unwrap imaginary parts near lp0 to avoid 2pi branch jump!
            d1p = ComplexF64(real(lp_1p - lp0), rem2pi(imag(lp_1p - lp0), RoundNearest))
            d1m = ComplexF64(real(lp_1m - lp0), rem2pi(imag(lp_1m - lp0), RoundNearest))
            d2p = ComplexF64(real(lp_2p - lp0), rem2pi(imag(lp_2p - lp0), RoundNearest))
            d2m = ComplexF64(real(lp_2m - lp0), rem2pi(imag(lp_2m - lp0), RoundNearest))
            g1 = (d1p - d1m) * inv2h
            g2 = (d2p - d2m) * inv2h
            lap0_re = (real(d1p + d1m) + real(d2p + d2m)) * invh2
            g0r = real(g1) * e1 + real(g2) * e2
            g0i = imag(g1) * e1 + imag(g2) * e2
            ws.gr0[i] = g0r
            ws.gi0[i] = g0i
            fr = g0r + ws.gj2[i]
            fi = g0i + ws.gim[i]
            ws.drift[i] = fr
            k_raw += lap0_re + dot(fr, fr) - dot(fi, fi)
        end
        k_raw += lap_j2
        k_loc = kappa > 0.0 ? (-0.5 / kappa) * k_raw - 0.5 * N / kappa : 0.0
        return (logabs=logabs, e_loc=k_loc + v_loc, k_loc=k_loc, v_loc=v_loc)
    end
end

"""
    eval_base_kinetic_direct(base, xis, rhats; fd_eps=1e-4)

Independent covariant finite-difference check of (-1/2) sum_i D_i^2 Psi_0 / Psi_0
in units of hbar omega_c (must equal N/2 + 0i for ANY exact LLL wavefunction!).
"""
function eval_base_kinetic_direct(base::AbstractBaseState, xis::Vector{Spinor}, rhats::Vector{Vec3}; fd_eps::Float64=1e-4)::ComplexF64
    N = length(xis); R = sphere_radius(base)
    lp0 = eval_base_log(base, xis)
    xt = copy(xis)
    ang = fd_eps / R
    inv2h = 0.5 / fd_eps
    invh2 = 1.0 / (fd_eps * fd_eps)
    tot = ComplexF64(0.0)
    for i in 1:N
        xi0 = xis[i]; r0 = rhats[i]
        e1, e2 = tangent_frame(r0)
        for ea in (e1, e2)
            xt[i] = parallel_transport_dir(xi0, ea, ang)
            lp_p = eval_base_log(base, xt)
            xt[i] = parallel_transport_dir(xi0, ea, -ang)
            lp_m = eval_base_log(base, xt)
            dp = ComplexF64(real(lp_p - lp0), rem2pi(imag(lp_p - lp0), RoundNearest))
            dm = ComplexF64(real(lp_m - lp0), rem2pi(imag(lp_m - lp0), RoundNearest))
            g = (dp - dm) * inv2h
            h = (dp + dm) * invh2
            tot += h + g * g
        end
        xt[i] = xi0
    end
    return -0.5 * tot
end
