# cl-ed-sphere: exact diagonalisation on the Haldane sphere.
#
# Usage from another node:
#     include(joinpath(@__DIR__, "..", "cl-ed-sphere", "cl-ed-sphere.jl")); using .ClEdSphere
#
# Main API (all energies in E_C = e²/(4πεε0 ℓ_B) of the sphere's own ℓ_B unless stated):
#   state_for(2//5) -> FQHState (shift); flux(st, N; n) -> 2Q;  shell_flux(st, N) -> 2l
#   pseudopotentials(twoQ; n, profile, prescription, Vq) -> V_L (L = 0..2l)
#   SphereProblem(N, twoQ, V; n, spinful, EZ, V3)
#   sector_spectrum(prob; twoLz, nev, Nup) -> energies (background included), L, (S)
#   counting_spectrum(prob; nev)            -> [(E, L)] via the L_z counting trick
#   hamiltonian(prob, twoLz) -> SphereHamiltonian (mul!, sparse_matrix)
#   ground_state(st, N; ...)  charge_gap(st, N; ...)  energy_per_particle(E, N, twoQ, ν)
module ClEdSphere

using LinearAlgebra, SparseArrays

include("shift.jl")
include("pseudopotentials.jl")
include("basis.jl")
include("hamiltonian.jl")
include("solve.jl")
include("gaps.jl")

export FQHState, cf_state, reverse_state, laughlin_state, ph_conjugate, ph_shift, state_for,
       shell_flux, flux, admissible, qp_charge, qp_flux_step,
       LayerProfile, ZeroThickness, FangHoward, SquareWell, profile_name, profile_width, formfactor,
       g_autocorr, legendre_coeffs, sphere_pseudopotentials, pseudopotentials, planar_pseudopotentials,
       monopole_c0, background_energy, ll_formfactor, laguerre,
       SpinlessSector, SpinfulSector, index, pair_table, triple_table, SphereHamiltonian, sparse_matrix,
       SphereProblem, hamiltonian, sector, lowest, sector_spectrum, counting_spectrum, min_twoLz,
       Lsq_expect, Ssq_expect, L_from_Lsq, apply_Lplus,
       density_rescale, energy_per_particle, ground_state, charge_gap, quasi_state, Aq_correction, fano_quasi_energies, interp_eps, polyfit

end
