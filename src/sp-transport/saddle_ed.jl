"""
Exact LLL torus diagonalization test of a single Laughlin nu = 1/3 quasihole
(N_phi = 3 N + 1) traversing a smooth periodic Harper saddle potential:

    V_sad(x, y) = V_0 * [cos(2 pi x / L_1) - cos(2 pi y / L_2)].

Tests three foundational hypotheses of saddle-point FQH transport models
(Polyakov & Shklovskii 1995; d'Ambrumenil, Halperin & Morf 2011):
  1. Effective magnetic translation algebra / flux alpha* = 3 / N_phi
     (effective magnetic length l_B* = sqrt(3) l_B).
  2. Exact quasihole density form factor F_qh(q) vs naive point-particle
     LLL Gaussian form factor F_0*(q) = exp(-q^2 (3 l_B^2) / 4).
  3. Full interacting many-body spectrum (H_int + V_sad) vs projected 1-QH
     Harper effective Hamiltonian as V_0 increases toward the neutral gap Delta_n.

Also provides exact non-interacting Fertig-Halperin (1987) saddle transmission
and d'Ambrumenil-Halperin-Morf (2011) Eq. (1) thermally-assisted tunneling
Arrhenius inflection analysis.

Units: dictionary.tex conventions (lengths in l_B, energies in E_C).
Gauge: Landau gauge A = (0, B x, 0), orbitals j = 0, ..., N_phi - 1.
"""
module SaddleED

using LinearAlgebra
using SparseArrays
using KrylovKit
using Combinatorics
using QuadGK

export torus_lengths, build_basis_full, build_basis_ky
export torus_v1_table, torus_coulomb_table
export build_interaction_matrix, build_harper_matrix, build_rhoq_matrix
export single_qh_manifold, quasihole_form_factor, compare_saddle_spectra
export fertig_halperin_T, dhm_saddle_conductance, dhm_arrhenius_inflection

"""
    torus_lengths(N_phi; aspect=1.0)

Return (L_1, L_2) in units of l_B satisfying L_1 * L_2 = 2 pi N_phi and L_1 / L_2 = aspect.
"""
function torus_lengths(N_phi::Int; aspect::Float64=1.0)
    area = 2.0 * pi * N_phi
    L1 = sqrt(area * aspect)
    L2 = sqrt(area / aspect)
    return L1, L2
end

"""
    build_basis_full(N, N_phi)

Return sorted vector of UInt64 bitmasks with popcount N in 0:(N_phi-1), plus
lookup Dict{UInt64,Int}.
"""
function build_basis_full(N::Int, N_phi::Int)
    N_phi <= 62 || error("N_phi must be <= 62 for UInt64 bitmask")
    states = UInt64[]
    sizehint!(states, binomial(N_phi, N))
    for comb in combinations(0:(N_phi-1), N)
        mask = UInt64(0)
        for j in comb
            mask |= (UInt64(1) << j)
        end
        push!(states, mask)
    end
    sort!(states)
    idx = Dict{UInt64,Int}()
    sizehint!(idx, length(states))
    for (k, s) in enumerate(states)
        idx[s] = k
    end
    return states, idx
end

"""
    build_basis_ky(N, N_phi, ky)

Return sorted bitmask basis for fixed total momentum sum(j) mod N_phi == ky.
"""
function build_basis_ky(N::Int, N_phi::Int, ky::Int)
    ky_mod = mod(ky, N_phi)
    states = UInt64[]
    for comb in combinations(0:(N_phi-1), N)
        if mod(sum(comb), N_phi) == ky_mod
            mask = UInt64(0)
            for j in comb
                mask |= (UInt64(1) << j)
            end
            push!(states, mask)
        end
    end
    sort!(states)
    idx = Dict{UInt64,Int}()
    sizehint!(idx, length(states))
    for (k, s) in enumerate(states)
        idx[s] = k
    end
    return states, idx
end

"""
    _torus_interaction_table(N_phi, Vq_fn; aspect=1.0, qcut=7.5, include_q0=false)

Compute 2-body antisymmetrized (actually raw normal-ordered) interaction
coefficients for H_int = (1/2) sum_{j1,j2,j3,j4} V_{j1,j2,j3,j4} c^dag_{j1} c^dag_{j2} c_{j3} c_{j4},
stored as antisymmetrized A(j1, j2, j3, j4) for j1 < j2 and j3 < j4 so that
    H_int = sum_{j1<j2, j3<j4} A[j1,j2,j3,j4] c^dag_{j1} c^dag_{j2} c_{j3} c_{j4}.
Wait: check sign of c^dag_{j1} c^dag_{j2} c_{j3} c_{j4}!
  With c_{j3} c_{j4} = -c_{j4} c_{j3}:
  (1/2) sum_{all} V(j1,j2,j3,j4) c^dag_{j1} c^dag_{j2} c_{j3} c_{j4}
  = sum_{j1<j2, j3<j4} [V(j1,j2,j3,j4) - V(j1,j2,j4,j3) - V(j2,j1,j3,j4) + V(j2,j1,j4,j3)]/2 c^dag_{j1} c^dag_{j2} c_{j3} c_{j4}
  Since V(j2,j1,j4,j3) = V(j1,j2,j3,j4), the coefficient is simply
      A(j1,j2,j3,j4) = V(j1,j2,j3,j4) - V(j1,j2,j4,j3).
  Wait: for density-density: V(j1,j2,j3,j4) = (1/area) sum_q V(q) <j1|e^{iqr}|j4> <j2|e^{-iqr}|j3>
  = (1/area) sum_{s,t} V(q) e^{-q^2/2} delta'_{j1, j4+t} delta'_{j2, j3-t} exp(i 2 pi s (j1 - j3) / N_phi).
  Check diagonal (j3 = j1, j4 = j2, j1 < j2):
    c^dag_{j1} c^dag_{j2} c_{j1} c_{j2} |j1, j2> = -|j1, j2>!
  So with ordering c^dag_{j1} c^dag_{j2} c_{j4} c_{j3} (which gives +|j1, j2> when j3=j1, j4=j2!):
    H_int = sum_{j1<j2, j3<j4} M(j1,j2,j3,j4) c^dag_{j1} c^dag_{j2} c_{j4} c_{j3}
  where M(j1,j2,j3,j4) = V(j1,j2,j4,j3) - V(j1,j2,j3,j4)!
  Double-check diagonal: M(j1,j2,j1,j2) = V(j1,j2,j2,j1) [Hartree: t=0, exp(i qx (x_j1 - x_j2))]
                                        - V(j1,j2,j1,j2) [Fock: t=j1-j2, phase 1]!
  YES! Positive Hartree minus positive Fock!

Returns list of tuples (j1, j2, j3, j4, val::Float64) for j1<j2, j3<j4, |val| > 1e-14.
Note: on a rectangular torus, V(s, t) = V(-s, t) makes all V(j1,j2,j3,j4) purely REAL!
"""
function _torus_interaction_table(
    N_phi::Int,
    Vq_fn;
    aspect::Float64=1.0,
    qcut::Float64=8.0,
    include_q0::Bool=false,
)
    L1, L2 = torus_lengths(N_phi; aspect=aspect)
    area = L1 * L2
    dq1 = 2.0 * pi / L1
    dq2 = 2.0 * pi / L2
    smax = ceil(Int, qcut / dq1)
    tmax = ceil(Int, qcut / dq2)

    # Precompute f(dt, dk) = (1/area) sum_{s, t == dt (mod N_phi)} V(q) e^{-q^2/2} cos(2 pi s dk / N_phi)
    f = zeros(Float64, N_phi, N_phi)
    for t in (-tmax):tmax
        qy = t * dq2
        dt = mod(t, N_phi) + 1
        for s in (-smax):smax
            if !include_q0 && s == 0 && t == 0
                continue
            end
            qx = s * dq1
            q2 = qx * qx + qy * qy
            q2 <= qcut * qcut || continue
            wt = Vq_fn(q2) * exp(-0.5 * q2) / area
            for dk in 0:(N_phi-1)
                f[dt, dk+1] += wt * cos(2.0 * pi * s * dk / N_phi)
            end
        end
    end

    # V(j1, j2, j3, j4) requires j1 - j4 == t (mod N_phi) and j1 + j2 == j3 + j4 (mod N_phi)
    # and dk = mod(j1 - j3, N_phi).
    # M(j1, j2, j3, j4) = V(j1, j2, j4, j3) - V(j1, j2, j3, j4)
    # (for operator c^dag_{j1} c^dag_{j2} c_{j4} c_{j3}, j1 < j2, j3 < j4).
    terms = NTuple{5,Any}[]
    out = Vector{Tuple{Int,Int,Int,Int,Float64}}()
    for j3 in 0:(N_phi-2), j4 in (j3+1):(N_phi-1)
        ksum = mod(j3 + j4, N_phi)
        for j1 in 0:(N_phi-2)
            j2 = mod(ksum - j1, N_phi)
            j2 > j1 || continue
            # V(j1, j2, j4, j3): t = j1 - j3, dk = j1 - j4
            vh = f[mod(j1 - j3, N_phi)+1, mod(j1 - j4, N_phi)+1]
            # V(j1, j2, j3, j4): t = j1 - j4, dk = j1 - j3
            vf = f[mod(j1 - j4, N_phi)+1, mod(j1 - j3, N_phi)+1]
            val = vh - vf
            if abs(val) > 1e-14
                push!(out, (j1, j2, j3, j4, val))
            end
        end
    end
    return out
end

"""
    torus_v1_table(N_phi; V1=1.0, aspect=1.0, qcut=9.0)

Exact Haldane V_1 pseudopotential table on a rectangular torus, including q = 0
so that Laughlin nu = 1/3 (N_phi = 3N) and all quasihole states (N_phi > 3N)
are exact zero-energy eigenstates (E = 0 to machine precision).
"""
function torus_v1_table(N_phi::Int; V1::Float64=1.0, aspect::Float64=1.0, qcut::Float64=9.0)
    # V(q) = 4 pi l_B^2 V_1 L_1(q^2 l_B^2) = 4 pi V_1 (1 - q^2)
    return _torus_interaction_table(
        N_phi,
        q2 -> 4.0 * pi * V1 * (1.0 - q2);
        aspect=aspect,
        qcut=qcut,
        include_q0=true,
    )
end

"""
    torus_coulomb_table(N_phi; aspect=1.0, qcut=9.0, lambda_z=0.0)

LLL Coulomb interaction table on a rectangular torus (q != 0, neutralizing
background removes q = 0), in units of E_C. Optional Zhang-Das Sarma finite
thickness form factor F(q) = exp(-q * lambda_z) (or 1 when lambda_z == 0).
"""
function torus_coulomb_table(
    N_phi::Int;
    aspect::Float64=1.0,
    qcut::Float64=9.0,
    lambda_z::Float64=0.0,
)
    return _torus_interaction_table(
        N_phi,
        q2 -> begin
            q = sqrt(q2)
            fq = lambda_z > 0.0 ? exp(-q * lambda_z) : 1.0
            2.0 * pi * fq / q
        end;
        aspect=aspect,
        qcut=qcut,
        include_q0=false,
    )
end

@inline function _fermion_parity_below(mask::UInt64, j::Int)
    return isodd(count_ones(mask & ((UInt64(1) << j) - UInt64(1)))) ? -1.0 : 1.0
end

"""
    build_interaction_matrix(states, idx, terms)

Assemble sparse real symmetric Hamiltonian matrix for two-body interaction
sum M(j1,j2,j3,j4) c^dag_{j1} c^dag_{j2} c_{j4} c_{j3} (j1 < j2, j3 < j4).
"""
function build_interaction_matrix(
    states::Vector{UInt64},
    idx::Dict{UInt64,Int},
    terms::Vector{Tuple{Int,Int,Int,Int,Float64}},
)
    dim = length(states)
    rows = Int[]
    cols = Int[]
    vals = Float64[]
    sizehint!(rows, dim * 20)
    sizehint!(cols, dim * 20)
    sizehint!(vals, dim * 20)

    # Group terms by (j3, j4) for fast lookup
    by_pair = Dict{Tuple{Int,Int},Vector{Tuple{Int,Int,Float64}}}()
    for (j1, j2, j3, j4, v) in terms
        vec = get!(by_pair, (j3, j4)) do
            Tuple{Int,Int,Float64}[]
        end
        push!(vec, (j1, j2, v))
    end
    pairs_list = collect(by_pair)

    @inbounds for col in 1:dim
        st = states[col]
        diag_acc = 0.0
        for ((j3, j4), outs) in pairs_list
            b3 = UInt64(1) << j3
            b4 = UInt64(1) << j4
            if (st & b3) != 0 && (st & b4) != 0
                # Apply c_{j4} c_{j3} |st> (first c_{j3}, then c_{j4})
                sgn3 = _fermion_parity_below(st, j3)
                st1 = st ⊻ b3
                sgn4 = _fermion_parity_below(st1, j4)
                st2 = st1 ⊻ b4
                sgn_ann = sgn3 * sgn4
                for (j1, j2, v) in outs
                    b1 = UInt64(1) << j1
                    b2 = UInt64(1) << j2
                    if (st2 & b1) == 0 && (st2 & b2) == 0
                        if j1 == j3 && j2 == j4
                            # c^dag_{j1} c^dag_{j2} c_{j2} c_{j1} |st> = +|st>
                            diag_acc += v
                        else
                            # Apply c^dag_{j1} c^dag_{j2} |st2> (first c^dag_{j2}, then c^dag_{j1})
                            sgn2 = _fermion_parity_below(st2, j2)
                            st3 = st2 | b2
                            sgn1 = _fermion_parity_below(st3, j1)
                            st4 = st3 | b1
                            row = idx[st4]
                            push!(rows, row)
                            push!(cols, col)
                            push!(vals, sgn_ann * sgn1 * sgn2 * v)
                        end
                    end
                end
            end
        end
        if abs(diag_acc) > 0.0
            push!(rows, col)
            push!(cols, col)
            push!(vals, diag_acc)
        end
    end
    return sparse(rows, cols, vals, dim, dim, +)
end

"""
    build_harper_matrix(states, idx, N_phi; aspect=1.0, Vx=1.0, Vy=1.0)

Build sparse real symmetric LLL-projected one-body Harper saddle potential:
    V_sad(r) = Vx * cos(2 pi x / L_1) - Vy * cos(2 pi y / L_2).
"""
function build_harper_matrix(
    states::Vector{UInt64},
    idx::Dict{UInt64,Int},
    N_phi::Int;
    aspect::Float64=1.0,
    Vx::Float64=1.0,
    Vy::Float64=1.0,
)
    L1, L2 = torus_lengths(N_phi; aspect=aspect)
    fx = exp(-(pi / L1)^2) # exp(-q_x^2 l_B^2 / 4) with q_x = 2 pi / L_1
    fy = exp(-(pi / L2)^2) # exp(-q_y^2 l_B^2 / 4) with q_y = 2 pi / L_2

    dim = length(states)
    rows = Int[]
    cols = Int[]
    vals = Float64[]
    sizehint!(rows, dim * 10)
    sizehint!(cols, dim * 10)
    sizehint!(vals, dim * 10)

    diag_orb = [Vx * fx * cos(2.0 * pi * j / N_phi) for j in 0:(N_phi-1)]
    hop = -0.5 * Vy * fy

    @inbounds for col in 1:dim
        st = states[col]
        d = 0.0
        for j in 0:(N_phi-1)
            bj = UInt64(1) << j
            if (st & bj) != 0
                d += diag_orb[j+1]
                if abs(hop) > 0.0
                    for step in (-1, 1)
                        jp = mod(j + step, N_phi)
                        bjp = UInt64(1) << jp
                        if (st & bjp) == 0
                            s1 = _fermion_parity_below(st, j)
                            st1 = st ⊻ bj
                            s2 = _fermion_parity_below(st1, jp)
                            st2 = st1 | bjp
                            row = get(idx, st2, 0)
                            if row > 0
                                push!(rows, row)
                                push!(cols, col)
                                push!(vals, hop * s1 * s2)
                            end
                        end
                    end
                end
            end
        end
        if abs(d) > 0.0
            push!(rows, col)
            push!(cols, col)
            push!(vals, d)
        end
    end
    return sparse(rows, cols, vals, dim, dim, +)
end

"""
    build_rhoq_matrix(states_l, states_r, idx_l, N_phi, s, t; aspect=1.0)

Build matrix of LLL-projected density operator rho_q = sum_i e^{i q . r_i}
between right basis `states_r` and left basis `states_l` (typically ky_l = mod(ky_r + t, N_phi)),
for q = (2 pi s / L_1, 2 pi t / L_2).
Uses exact wrap-safe phase <j1|e^{iqr}|j2> = delta'_{j1, j2+t} exp(-q^2/4) exp(i 2 pi s (j2 + t/2) / N_phi).
"""
function build_rhoq_matrix(
    states_l::Vector{UInt64},
    states_r::Vector{UInt64},
    idx_l::Dict{UInt64,Int},
    N_phi::Int,
    s::Int,
    t::Int;
    aspect::Float64=1.0,
)
    L1, L2 = torus_lengths(N_phi; aspect=aspect)
    qx = 2.0 * pi * s / L1
    qy = 2.0 * pi * t / L2
    fq = exp(-0.25 * (qx * qx + qy * qy))

    rows = Int[]
    cols = Int[]
    vals = ComplexF64[]
    @inbounds for (col, st) in enumerate(states_r)
        for j2 in 0:(N_phi-1)
            b2 = UInt64(1) << j2
            if (st & b2) != 0
                j1 = mod(j2 + t, N_phi)
                b1 = UInt64(1) << j1
                phase = fq * cis(2.0 * pi * s * (j2 + 0.5 * t) / N_phi)
                if j1 == j2
                    row = get(idx_l, st, 0)
                    if row > 0
                        push!(rows, row)
                        push!(cols, col)
                        push!(vals, phase)
                    end
                elseif (st & b1) == 0
                    s1 = _fermion_parity_below(st, j2)
                    st1 = st ⊻ b2
                    s2 = _fermion_parity_below(st1, j1)
                    st2 = st1 | b1
                    row = get(idx_l, st2, 0)
                    if row > 0
                        push!(rows, row)
                        push!(cols, col)
                        push!(vals, phase * s1 * s2)
                    end
                end
            end
        end
    end
    return sparse(rows, cols, vals, length(states_l), length(states_r), +)
end

"""
    single_qh_manifold(N; interaction=:v1, aspect=1.0, lambda_z=0.0)

Compute the exact lowest eigenstate (1 quasihole state) and first excited state
in every K_y = 0, ..., N_phi - 1 sector for N electrons at N_phi = 3N + 1 on a
rectangular torus.

Returns `(N_phi, bases, idxs, vecs, E0, E1, gap)` where `gap = minimum(E1) - maximum(E0)`
is the neutral excitation gap above the N_phi-fold degenerate 1-QH band.
"""
function single_qh_manifold(
    N::Int;
    interaction::Symbol=:v1,
    aspect::Float64=1.0,
    lambda_z::Float64=0.0,
)
    N_phi = 3 * N + 1
    terms = if interaction == :v1
        torus_v1_table(N_phi; V1=1.0, aspect=aspect)
    elseif interaction == :coulomb
        torus_coulomb_table(N_phi; aspect=aspect, lambda_z=lambda_z)
    else
        error("Unknown interaction: $interaction")
    end

    bases = Vector{Vector{UInt64}}(undef, N_phi)
    idxs = Vector{Dict{UInt64,Int}}(undef, N_phi)
    vecs = Vector{Vector{Float64}}(undef, N_phi)
    E0 = zeros(Float64, N_phi)
    E1 = zeros(Float64, N_phi)

    for ky in 0:(N_phi-1)
        st, id = build_basis_ky(N, N_phi, ky)
        H = build_interaction_matrix(st, id, terms)
        if length(st) <= 120
            F = eigen(Symmetric(Matrix(H)))
            E0[ky+1] = F.values[1]
            E1[ky+1] = F.values[2]
            vecs[ky+1] = F.vectors[:, 1]
        else
            vals, vs, info = eigsolve(H, 2, :SR; issymmetric=true, tol=1e-12, krylovdim=25)
            E0[ky+1] = real(vals[1])
            E1[ky+1] = real(vals[2])
            vecs[ky+1] = real.(vs[1])
        end
        bases[ky+1] = st
        idxs[ky+1] = id
    end

    # Fix smooth gauge across K_y using magnetic translation T_1 (shift j -> j + 1 mod N_phi):
    # Wait: shifting every orbital by +1 shifts K_y by +N mod (3N+1). Since gcd(N, 3N+1) = 1,
    # iterating T_1 generates ALL sectors with identical eigenvalues!
    # Fix sign of vecs[ky+1] so that <ky+1 | e^{i q_y y} | ky> is real and negative (quasihole
    # has electron density DEFICIT -1/3, so rho_q = -(1/3) F_qh(q)).
    for ky in 0:(N_phi-2)
        R = build_rhoq_matrix(bases[ky+2], bases[ky+1], idxs[ky+2], N_phi, 0, 1; aspect=aspect)
        ov = real(dot(vecs[ky+2], R * vecs[ky+1]))
        if ov > 0
            vecs[ky+2] .*= -1.0
        end
    end

    gap = minimum(E1) - maximum(E0)
    return (N_phi=N_phi, bases=bases, idxs=idxs, vecs=vecs, E0=E0, E1=E1, gap=gap)
end

"""
    quasihole_form_factor(mf, s_list; aspect=1.0)

From a 1-QH manifold `mf` (from `single_qh_manifold`), extract the exact
projected density matrix elements rho_qh(q_x) = <K_y | rho_{(s,0)} | K_y>
at q_x = 2 pi s / L_1 for s in s_list, and compare:
  - |rho_qh(q)| (should approach 1/3 as q -> 0!)
  - normalized form factor |F_qh(q)| = 3 |rho_qh(q)|
  - naive point-particle LLL Gaussian F_0*(q) = exp(-3 q^2 / 4) (l_B* = sqrt(3) l_B)
  - electron bare LLL Gaussian F_0(q) = exp(-q^2 / 4)
  - effective orbital step delta_j checking phase cos(2 pi s * 3 K_y / N_phi) (alpha* = 3/N_phi!).
"""
function quasihole_form_factor(mf, s_list; aspect::Float64=1.0)
    N_phi = mf.N_phi
    L1, _ = torus_lengths(N_phi; aspect=aspect)
    rows = NamedTuple[]
    for s in s_list
        qx = 2.0 * pi * s / L1
        # Evaluate <ky=0 | rho_{(s,0)} | ky=0> and <ky=1 | rho_{(s,0)} | ky=1>
        R0 = build_rhoq_matrix(mf.bases[1], mf.bases[1], mf.idxs[1], N_phi, s, 0; aspect=aspect)
        R1 = build_rhoq_matrix(mf.bases[2], mf.bases[2], mf.idxs[2], N_phi, s, 0; aspect=aspect)
        m0 = dot(mf.vecs[1], R0 * mf.vecs[1])
        m1 = dot(mf.vecs[2], R1 * mf.vecs[2])
        amp = abs(m0)
        phase_step = angle(m1 / m0) # expected +- 2 pi s * 3 / N_phi (mod 2 pi)!
        f_naive = exp(-0.75 * qx * qx)
        f_elec = exp(-0.25 * qx * qx)
        push!(
            rows,
            (
                s=s,
                q=qx,
                abs_rho=amp,
                F_qh=3.0 * amp,
                F_star_gauss=f_naive,
                F_elec_gauss=f_elec,
                ratio_to_star=3.0 * amp / f_naive,
                phase_step_over_2pi=mod(phase_step / (2.0 * pi), 1.0),
            ),
        )
    end
    return rows
end

"""
    compare_saddle_spectra(N, V0_list; interaction=:coulomb, aspect=1.0, lambda_z=0.0)

Compare the exact full-Hilbert-space interacting eigenvalues of
    H = H_int + V_0 [cos(2 pi x / L_1) - cos(2 pi y / L_2)]
at N_phi = 3N + 1 against:
  1. Projected exact 1-QH Harper Hamiltonian H_proj = P_qh V_sad P_qh (using exact F_qh(q_1)).
  2. Naive point-charge (e* = e/3, l_B* = sqrt(3) l_B) Harper Hamiltonian (using F_0*(q_1)).

Returns vector of named tuples with bandwidths, RMS spectral errors, and the
exact saddle-point level spacing at mid-band (which controls saddle tunneling).
"""
function compare_saddle_spectra(
    N::Int,
    V0_list;
    interaction::Symbol=:coulomb,
    aspect::Float64=1.0,
    lambda_z::Float64=0.0,
)
    mf = single_qh_manifold(N; interaction=interaction, aspect=aspect, lambda_z=lambda_z)
    N_phi = mf.N_phi
    L1, L2 = torus_lengths(N_phi; aspect=aspect)
    q1 = 2.0 * pi / L1
    q2 = 2.0 * pi / L2
    e0_ref = mean_val(mf.E0)

    # Exact projected 1-QH Harper matrix (for V0 = 1)
    Hproj_unit = zeros(Float64, N_phi, N_phi)
    for ky in 0:(N_phi-1)
        Rx = build_rhoq_matrix(mf.bases[ky+1], mf.bases[ky+1], mf.idxs[ky+1], N_phi, 1, 0; aspect=aspect)
        Hproj_unit[ky+1, ky+1] = real(dot(mf.vecs[ky+1], Rx * mf.vecs[ky+1]))
        kyp = mod(ky + 1, N_phi)
        Ry = build_rhoq_matrix(mf.bases[kyp+1], mf.bases[ky+1], mf.idxs[kyp+1], N_phi, 0, 1; aspect=aspect)
        hop = -0.5 * real(dot(mf.vecs[kyp+1], Ry * mf.vecs[ky+1]))
        Hproj_unit[kyp+1, ky+1] = hop
        Hproj_unit[ky+1, kyp+1] = hop
    end
    evals_proj_unit = sort(eigvals(Symmetric(Hproj_unit)))

    # Naive point-charge e* = e/3, l_B* = sqrt(3) l_B Harper matrix on alpha* = 3 / N_phi
    fx_star = (1.0 / 3.0) * exp(-0.75 * q1 * q1)
    fy_star = (1.0 / 3.0) * exp(-0.75 * q2 * q2)
    # Match exact offset of ky=0
    Rx0 = build_rhoq_matrix(mf.bases[1], mf.bases[1], mf.idxs[1], N_phi, 1, 0; aspect=aspect)
    phi0 = angle(dot(mf.vecs[1], Rx0 * mf.vecs[1]))
    Hstar_unit = zeros(Float64, N_phi, N_phi)
    for ky in 0:(N_phi-1)
        Hstar_unit[ky+1, ky+1] = fx_star * cos(phi0 + 2.0 * pi * 3.0 * ky / N_phi)
        kyp = mod(ky + 1, N_phi)
        Hstar_unit[kyp+1, ky+1] = 0.5 * fy_star
        Hstar_unit[ky+1, kyp+1] = 0.5 * fy_star
    end
    evals_star_unit = sort(eigvals(Symmetric(Hstar_unit)))

    # Full interacting basis (all K_y coupled by cos(2 pi y / L_2))
    states, idx = build_basis_full(N, N_phi)
    terms = interaction == :v1 ?
        torus_v1_table(N_phi; V1=1.0, aspect=aspect) :
        torus_coulomb_table(N_phi; aspect=aspect, lambda_z=lambda_z)
    Hint = build_interaction_matrix(states, idx, terms)
    Hhar = build_harper_matrix(states, idx, N_phi; aspect=aspect, Vx=1.0, Vy=1.0)

    mid = div(N_phi + 1, 2)
    out = NamedTuple[]
    for V0 in V0_list
        H = Hint + V0 * Hhar
        evals_full = if length(states) <= 900
            sort(eigvals(Symmetric(Matrix(H))))[1:N_phi] .- e0_ref
        else
            vs, _, _ = eigsolve(H, N_phi, :SR; issymmetric=true, tol=1e-9, krylovdim=max(2 * N_phi + 12, 45))
            sort(real.(vs))[1:N_phi] .- e0_ref
        end
        ep = V0 .* evals_proj_unit
        es = V0 .* evals_star_unit
        bw_full = evals_full[end] - evals_full[1]
        bw_proj = ep[end] - ep[1]
        bw_star = es[end] - es[1]
        # Shift by mean energy to separate second-order Stark shift from dispersion error
        rms_proj = sqrt(sum((evals_full .- mean_val(evals_full) .- (ep .- mean_val(ep))) .^ 2) / N_phi)
        rms_star = sqrt(sum((evals_full .- mean_val(evals_full) .- (es .- mean_val(es))) .^ 2) / N_phi)
        stark = mean_val(evals_full)
        # Saddle mid-band spacing (average of two gaps straddling mid)
        dE_full = 0.5 * (evals_full[mid+1] - evals_full[mid-1])
        dE_proj = 0.5 * (ep[mid+1] - ep[mid-1])
        dE_star = 0.5 * (es[mid+1] - es[mid-1])
        push!(
            out,
            (
                N=N,
                N_phi=N_phi,
                V0=Float64(V0),
                V0_over_gap=Float64(V0) / mf.gap,
                clean_gap=mf.gap,
                bw_full=bw_full,
                bw_proj=bw_proj,
                bw_star=bw_star,
                rel_rms_proj=bw_proj > 0 ? rms_proj / bw_proj : 0.0,
                rel_rms_star=bw_proj > 0 ? rms_star / bw_proj : 0.0,
                stark_shift=stark,
                dE_sad_full=dE_full,
                dE_sad_proj=dE_proj,
                dE_sad_star=dE_star,
            ),
        )
    end
    return out
end

mean_val(v) = sum(v) / length(v)

# ---------------------------------------------------------------------------
# 2. Exact Fertig-Halperin (1987) saddle transmission & DHM (2011) Eq. (1)
# ---------------------------------------------------------------------------

"""
    fertig_halperin_T(dE, E_tun)

Exact LLL saddle-point transmission probability (Fertig & Halperin 1987, quoted
in d'Ambrumenil, Halperin & Morf 2011, PRL 106, 126804, unnumbered eq. after Eq. (1)):
    T(E - E_s) = 1 / (1 + exp(-pi (E - E_s) / E_tun)),
where E_tun = l_q^2 * sqrt(U_x * U_y).
"""
function fertig_halperin_T(dE::Real, E_tun::Real)
    if E_tun <= 0.0
        return dE > 0.0 ? 1.0 : (dE < 0.0 ? 0.0 : 0.5)
    end
    x = pi * dE / E_tun
    if x >= 0.0
        return 1.0 / (1.0 + exp(-x))
    else
        ex = exp(x)
        return ex / (1.0 + ex)
    end
end

"""
    dhm_saddle_conductance(T_temp, E_s, Delta_s, E_tun; q_star=1.0)

Single-saddle dissipative conductance in units of e^2/h from d'Ambrumenil,
Halperin & Morf (2011), Eq. (1):
    sigma = q_star^2 * (1 / T) * int_0^{Delta_s} T_FH(E - E_s; E_tun) * exp(-E / T) dE.
"""
function dhm_saddle_conductance(
    T_temp::Real,
    E_s::Real,
    Delta_s::Real,
    E_tun::Real;
    q_star::Real=1.0,
)
    invT = 1.0 / Float64(T_temp)
    # Split integration at E_s for sharp steps
    pts = (0.0 < E_s < Delta_s) ? [0.0, Float64(E_s), Float64(Delta_s)] : [0.0, Float64(Delta_s)]
    val, _ = quadgk(E -> fertig_halperin_T(E - E_s, E_tun) * exp(-E * invT), pts...; rtol=1e-11, atol=1e-300)
    return (q_star^2) * invT * val
end

"""
    dhm_arrhenius_inflection(a_over_lq; n_es=61, n_beta=300)

Reproduce the Dykhne log-averaged saddle conductance curve of d'Ambrumenil,
Halperin & Morf (2011) (Delta_s = 1 units, sqrt(U_x U_y) = Delta_s / (2 a^2) so
E_tun = Delta_s / (2 (a / l_q)^2), E_s uniformly distributed on [0, Delta_s],
sum of QP + QH networks giving prefactor 2 q_star^2 e^2/h in classical limit).

Returns `(Delta_i_over_Delta_s, Delta_i_over_Ti, Tu_over_Td, sigma0_over_q2)`.
"""
function dhm_arrhenius_inflection(a_over_lq::Real; n_es::Int=60, n_beta::Int=400)
    E_tun = 0.5 / (Float64(a_over_lq)^2)
    # Midpoint quadrature on (0, 1) avoids the singular endpoint E_s = Delta_s
    # where classical saddle conductance vanishes identically.
    es_grid = [(ie - 0.5) / n_es for ie in 1:n_es]
    # beta = Delta_s / T
    beta_grid = exp.(range(log(0.5), log(250.0); length=n_beta))
    log_sig = zeros(Float64, n_beta)
    for (ib, beta) in enumerate(beta_grid)
        T = 1.0 / beta
        acc = 0.0
        for es in es_grid
            g = dhm_saddle_conductance(T, es, 1.0, E_tun; q_star=1.0)
            acc += log(max(g, 1e-300))
        end
        # Factor of 2 for both QP and QH networks
        log_sig[ib] = log(2.0) + acc / n_es
    end
    # Slope -d(log sigma)/d(beta) = Delta_app / 2
    slopes = zeros(Float64, n_beta)
    for i in 2:(n_beta-1)
        slopes[i] = -(log_sig[i+1] - log_sig[i-1]) / (beta_grid[i+1] - beta_grid[i-1])
    end
    imax = argmax(slopes)
    max_slope = slopes[imax]
    beta_i = beta_grid[imax]
    Delta_i = 2.0 * max_slope
    # Extrapolated prefactor at beta = 0: log sigma_0 = log_sig[imax] + max_slope * beta_i
    sigma0 = exp(log_sig[imax] + max_slope * beta_i)
    # 95% slope window [beta_u, beta_d] -> Tu / Td = beta_d / beta_u
    thresh = 0.95 * max_slope
    iu = imax
    while iu > 2 && slopes[iu] >= thresh
        iu -= 1
    end
    id = imax
    while id < n_beta - 1 && slopes[id] >= thresh
        id += 1
    end
    Tu_over_Td = beta_grid[id] / beta_grid[iu]
    return (
        a_over_lq=Float64(a_over_lq),
        Delta_i_over_Delta_s=Delta_i,
        Delta_i_over_Ti=Delta_i * beta_i,
        Tu_over_Td=Tu_over_Td,
        sigma0_over_q2=sigma0,
    )
end

end # module
