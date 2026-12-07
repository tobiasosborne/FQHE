# Ground-state energies, neutral gaps and charge gaps (thermodynamic-convention rescaling).
#
# Recipe: Morf, d'Ambrumenil & Das Sarma, PRB 66, 075408 (2002) [refs/morf-2002-...], Sec. II–III:
#   * eq. (3)–(4): ground state at 2S0 = N/ν − S; one quasihole (+) / quasiparticle (−) at
#     2S0 ± 1/p for ν = p/(2p+1)  (here: ±1/p for every CF / reverse-flux state, see shift.jl);
#   * eq. (5): e±(N) = E_{2S0±1/p}(N) − E_{2S0}(N), total energies (background included);
#   * Sec. III: every energy converted to units e²/(εℓ0) of the infinite system at the same density,
#     ℓ0 = √(ν/2πn_S), while the sphere has ℓ0'² = (1/2πn_S)(N/2S): factor ℓ0'/ℓ0... i.e.
#         E[e²/εℓ0] = E[e²/εℓ0'] · √(ν·2S/N);
#   * eq. (6)–(8): A_q = −q² √(ν/(2N)) with q = ν/p (units e), ẽ± = e± − A_q, gap ẽ^g = ẽ+ + ẽ−.
# The node th-gaps will fix the project's definitions; this is the literature recipe, to be reconciled.

"Factor converting an energy at (N, 2S) from E_C(sphere ℓ) to E_C(ℓ0 of the infinite system at filling ν): √(ν 2S/N)."
density_rescale(N::Integer, twoS::Real, nu::Real) = sqrt(nu * twoS / N)

"Energy per particle in the thermodynamic convention, E/N · √(ν 2Q/N) (E with background, E_C)."
energy_per_particle(E::Real, N::Integer, twoQ::Integer, nu::Real) = E / N * density_rescale(N, twoQ, nu)

"""
    ground_state(st, N; n=0, profile=ZeroThickness(), prescription=:chord, nev=3, twoQ=nothing)

Lowest states at the flux of state `st` (or at `twoQ` if given). Returns a NamedTuple with the
sector spectrum (energies, L), E0, L0, the neutral gap (lowest state above the ground state; its L)
and the thermodynamic-convention energy per particle.
"""
function ground_state(st::FQHState, N::Integer; n::Integer = 0, profile::LayerProfile = ZeroThickness(),
                      prescription::Symbol = :chord, nev::Integer = 3, twoQ = nothing, tol = 1e-11,
                      krylovdim = nothing)
    tq = twoQ === nothing ? flux(st, N; n) : twoQ
    V = pseudopotentials(tq; n, profile, prescription)
    p = SphereProblem(N, tq, V; n)
    sp = sector_spectrum(p; nev, tol, krylovdim)
    E0 = sp.energies[1]
    gapn = length(sp.energies) ≥ 2 ? sp.energies[2] - E0 : NaN
    Lgap = length(sp.L) ≥ 2 ? sp.L[2] : NaN
    (twoQ = tq, energies = sp.energies, L = sp.L, Ldev = sp.Ldev, dim = sp.dim, E0 = E0, L0 = sp.L[1],
     neutral_gap = gapn, neutral_L = Lgap, eps = energy_per_particle(E0, N, tq, st.nu))
end

"""
    charge_gap(st, N; n=0, profile, prescription, E0fun=nothing)

Morf et al. (2002) eqs. (5)–(8). For Laughlin states (p = 1) all three fluxes are integer at the
same N. For p > 1, N must make 2S0 ± 1/p integers; then 2S0 is not, and the ground-state energy
E'_{2S0}(N) (rescaled units) must be supplied by `E0fun(N)` (e.g. interpolation of ε(N)·N from
sizes where 2S0 is an integer; see `interp_eps`).
Returns qh (ẽ+), qp (ẽ−), raw e±, A_q, the gap ẽ+ + ẽ−, and the quantum numbers of the qp/qh states.
"""
function charge_gap(st::FQHState, N::Integer; n::Integer = 0, profile::LayerProfile = ZeroThickness(),
                    prescription::Symbol = :chord, E0fun = nothing, tol = 1e-11, krylovdim = nothing)
    ν = Float64(st.nu)
    x0 = N / st.nu - st.S - 2n                 # 2S0 (monopole), may be fractional
    step = qp_flux_step(st)
    tqh = x0 + step
    tqp = x0 - step
    (denominator(tqh) == 1 && denominator(tqp) == 1) || throw(ArgumentError("2S0 ± 1/p not integer at N = $N"))
    function gs(tq)
        V = pseudopotentials(tq; n, profile, prescription)
        p = SphereProblem(N, tq, V; n)
        sp = sector_spectrum(p; nev = 1, tol, krylovdim)
        (E = sp.energies[1], L = sp.L[1], dim = sp.dim)
    end
    qh = gs(Int(tqh))
    qp = gs(Int(tqp))
    E0r = if denominator(x0) == 1
        g0 = gs(Int(x0))
        g0.E * density_rescale(N, Int(x0), ν)
    else
        E0fun === nothing && throw(ArgumentError("2S0 = $x0 not integer: supply E0fun"))
        E0fun(N)
    end
    ep = qh.E * density_rescale(N, Int(tqh), ν) - E0r
    em = qp.E * density_rescale(N, Int(tqp), ν) - E0r
    q = Float64(qp_charge(st))
    Aq = -q^2 * sqrt(ν / (2N))
    (N = N, twoQ_qh = Int(tqh), twoQ_qp = Int(tqp), L_qh = qh.L, L_qp = qp.L, e_plus = ep, e_minus = em,
     Aq = Aq, qh = ep - Aq, qp = em - Aq, gap = ep + em - 2Aq, E0_rescaled = E0r,
     E_qh = qh.E, E_qp = qp.E, dim_qh = qh.dim, dim_qp = qp.dim)
end

"""
    quasi_state(st, N, sgn; n=0, profile, prescription, nev=1)

Lowest state at 2S = 2S0 + sgn/p (sgn = +1: one quasihole; −1: one quasiparticle), Morf et al.
eq. (4). Returns nothing if that flux is not an integer at this N. Fields: twoQ, E (E_C, background
included), Er (rescaled, E·√(ν 2S/N)), L, dim, energies/L of the lowest `nev` levels.
"""
function quasi_state(st::FQHState, N::Integer, sgn::Integer; n::Integer = 0, profile::LayerProfile = ZeroThickness(),
                     prescription::Symbol = :chord, nev::Integer = 1, tol = 1e-10, krylovdim = nothing)
    x = N / st.nu - st.S - 2n + sgn * qp_flux_step(st)
    denominator(x) == 1 || return nothing
    tq = Int(x)
    tq ≥ 1 && N ≤ tq + 2n + 1 || return nothing
    V = pseudopotentials(tq; n, profile, prescription)
    p = SphereProblem(N, tq, V; n)
    sp = sector_spectrum(p; nev, tol, krylovdim)
    (twoQ = tq, E = sp.energies[1], Er = sp.energies[1] * density_rescale(N, tq, Float64(st.nu)), L = sp.L[1],
     dim = sp.dim, energies = sp.energies, Ls = sp.L)
end

"A_q = −q²√(ν/(2N)) (Morf et al. 2002 eq. (6)), q = ν/p; units e²/(εℓ0)."
Aq_correction(st::FQHState, N::Integer) = -Float64(qp_charge(st))^2 * sqrt(Float64(st.nu) / (2N))

"""
    fano_quasi_energies(N, m; nev=1) -> (qh, qp)

Laughlin 1/m quasihole/quasiparticle "proper energies" in the convention of Fano, Ortolani &
Colombo, PRB 34, 2670 (1986), Tables II–III, as decoded in ground-truth/ed-energies.csv (rows
ED025, ED033): sphere radius R held fixed, total energies in e²/R with background shifts −N²/2
(ground state, 2S0 = m(N−1)) and −(N² − 1/m²)/2 (states at 2S0 ± 1), the difference expressed in
e²/ℓ0 with ℓ0 = R/√S0. Used only to test against those tables; production uses `charge_gap`.
"""
function fano_quasi_energies(N::Integer, m::Integer)
    tq0 = m * (N - 1)
    function EF(tq, bgcharge2)
        V = pseudopotentials(tq)
        p = SphereProblem(N, tq, V)
        E = sector_spectrum(p; nev = 1).energies[1] - p.ebg     # E_ee in e²/ℓ_S, ℓ_S = R/√S
        E * sqrt(tq / 2) - bgcharge2 / 2                          # e²/R
    end
    E0 = EF(tq0, N^2)
    Eqh = EF(tq0 + 1, N^2 - 1 / m^2)
    Eqp = EF(tq0 - 1, N^2 - 1 / m^2)
    s = sqrt(tq0 / 2)
    ((Eqh - E0) / s, (Eqp - E0) / s)
end

"""
    interp_eps(Ns, eps; order=1) -> N ↦ N·ε(N)

Ground-state energy in rescaled units at a size N where 2S0 is not integer, by polynomial
interpolation of ε(N) in 1/N through the `order+1` computed sizes nearest to N (hypothesis H-interp
in the node file).
"""
function interp_eps(Ns::AbstractVector, eps::AbstractVector; order::Integer = 1)
    function f(N)
        idx = sortperm(abs.(Ns .- N))[1:order+1]
        xs = 1 ./ Ns[idx]
        ys = eps[idx]
        x = 1 / N
        # Lagrange
        s = 0.0
        for i in eachindex(xs)
            w = 1.0
            for j in eachindex(xs)
                j == i && continue
                w *= (x - xs[j]) / (xs[i] - xs[j])
            end
            s += w * ys[i]
        end
        N * s
    end
    f
end

"Least-squares polynomial fit y ≈ Σ a_k x^k (k = 0..deg); returns coefficients (a_0 first)."
function polyfit(x::AbstractVector, y::AbstractVector, deg::Integer)
    A = [xi^k for xi in x, k in 0:deg]
    A \ y
end
