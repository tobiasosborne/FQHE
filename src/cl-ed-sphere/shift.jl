# Flux–particle relation on the Haldane sphere:  2l = N/ν − S  (dictionary "Shift"),
# with 2l = 2Q + 2n for a state in Landau level n (2l = 2Q in the LLL).
#
# This file is the ONLY place in cl-ed-sphere where shifts are decided.
#
# Families (derivation in nodes/cl-ed-sphere.md, section "Shift"):
#   composite-fermion sequence  ν = p/(2s p + 1):  S = p + 2s     (s = 1: Jain p/(2p+1), S = p+2;
#                                                                  p = 1: Laughlin 1/(2s+1), S = 2s+1)
#   reverse-flux sequence       ν = p/(2s p − 1):  S = 2s − p     (s = 1: p/(2p−1), S = 2 − p)
#   particle–hole conjugate of (ν, S) in one LL:   ν' = 1 − ν,  S' = (1 − νS)/(1 − ν)
# The three s = 1 / Laughlin cases are exactly the values in the dictionary; the general-s
# formulas and the PH formula are derived in the node file (not taken from a source).

"""
    FQHState(nu, S, family, p, s)

A candidate incompressible state on the sphere: filling `nu` (Rational), shift `S` (Rational, an
integer for every family used here), the family it was derived from (`:cf`, `:reverse`,
`:ph`), and the composite-fermion labels `p` (Λ levels) and `s` (2s attached flux quanta;
for `:ph` they are those of the conjugated state).
"""
struct FQHState
    nu::Rational{Int}
    S::Rational{Int}
    family::Symbol
    p::Int
    s::Int
end

cf_state(p::Integer, s::Integer) = (p ≥ 1 && s ≥ 1) ? FQHState(p // (2s * p + 1), (p + 2s) // 1, :cf, p, s) :
                                   throw(ArgumentError("cf_state needs p ≥ 1, s ≥ 1"))
reverse_state(p::Integer, s::Integer) = (p ≥ 1 && s ≥ 1 && 2s * p - 1 ≥ 1) ?
                                        FQHState(p // (2s * p - 1), (2s - p) // 1, :reverse, p, s) :
                                        throw(ArgumentError("reverse_state needs p ≥ 1, s ≥ 1"))
laughlin_state(m::Integer) = (isodd(m) && m ≥ 3) ? cf_state(1, (m - 1) ÷ 2) :
                             throw(ArgumentError("Laughlin 1/m needs odd m ≥ 3"))

"Shift of the particle–hole conjugate (within one LL) of a state with filling ν and shift S."
ph_shift(nu::Rational, S::Rational) = (1 - nu * S) / (1 - nu)

function ph_conjugate(st::FQHState)
    st.nu < 1 || throw(ArgumentError("PH conjugate needs ν < 1"))
    FQHState(1 - st.nu, ph_shift(st.nu, st.S), :ph, st.p, st.s)
end

"""
    state_for(nu::Rational; family=:auto)

The state used for filling `nu`. `:auto` tries, in order, the CF sequence p/(2sp+1) (includes
Laughlin), then the reverse-flux sequence p/(2sp−1) (p ≥ 2), then the PH conjugate of a CF state.
Other `family` values: `:cf`, `:reverse`, `:ph`. Errors if `nu` is in none of them.
"""
function state_for(nu::Rational; family::Symbol = :auto)
    p, d = numerator(nu), denominator(nu)
    if family in (:auto, :cf)
        # d = 2 s p + 1  →  s = (d − 1)/(2p)
        if (d - 1) % (2p) == 0 && (d - 1) ÷ (2p) ≥ 1
            return cf_state(p, (d - 1) ÷ (2p))
        end
        family == :cf && throw(ArgumentError("ν = $nu is not p/(2sp+1)"))
    end
    if family in (:auto, :reverse)
        if (d + 1) % (2p) == 0 && (d + 1) ÷ (2p) ≥ 1 && (family == :reverse || p ≥ 2)
            return reverse_state(p, (d + 1) ÷ (2p))
        end
        family == :reverse && throw(ArgumentError("ν = $nu is not p/(2sp−1)"))
    end
    if family in (:auto, :ph)
        if nu < 1
            nc = 1 - nu
            pc, dc = numerator(nc), denominator(nc)
            if (dc - 1) % (2pc) == 0 && (dc - 1) ÷ (2pc) ≥ 1
                return ph_conjugate(cf_state(pc, (dc - 1) ÷ (2pc)))
            end
        end
    end
    throw(ArgumentError("no shift rule for ν = $nu (family = $family)"))
end
state_for(nu::Real; kw...) = state_for(rationalize(Int, nu); kw...)

"""
    shell_flux(st, N) -> 2l

Twice the shell angular momentum, 2l = N/ν − S, for N particles in the state `st`.
Errors if it is not a non-negative integer, or if N exceeds the shell (N > 2l+1).
"""
function shell_flux(st::FQHState, N::Integer)
    x = N / st.nu - st.S
    denominator(x) == 1 || throw(ArgumentError("N = $N gives non-integer 2l = $x at ν = $(st.nu)"))
    twol = Int(x)
    twol ≥ 0 || throw(ArgumentError("N = $N gives 2l = $twol < 0"))
    N ≤ twol + 1 || throw(ArgumentError("N = $N exceeds the shell (2l+1 = $(twol+1))"))
    twol
end

"Monopole strength 2Q for N particles of state `st` in Landau level `n` (2Q = 2l − 2n)."
function flux(st::FQHState, N::Integer; n::Integer = 0)
    twoQ = shell_flux(st, N) - 2n
    twoQ ≥ 0 || throw(ArgumentError("2Q = $twoQ < 0"))
    twoQ
end

"Is (N) admissible for `st` (integer 2l, N ≤ 2l+1)?"
function admissible(st::FQHState, N::Integer)
    x = N / st.nu - st.S
    denominator(x) == 1 && x ≥ 0 && N ≤ x + 1
end

"Fractional charge of the elementary excitation, q = ν/p (units of e), for :cf and :reverse; for :ph the conjugate's."
qp_charge(st::FQHState) = st.family == :ph ? (1 - st.nu) / st.p : st.nu / st.p

"Flux change (in flux quanta) that creates one elementary quasihole (+) / quasiparticle (−): 1/p."
qp_flux_step(st::FQHState) = 1 // st.p
