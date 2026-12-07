"""
    TrLocal

Node `tr-local` — back end of Route A: stationary linear-response classical current flow
`div j = 0, j = sigma(r) E, E = -grad phi` through a 2D inhomogeneous local conductivity
field `sigma(r)` on a Hall bar or periodic box.

Conventions strictly follow `dictionary.tex` (Section *Transport*):
  - `E = rho * j`, `j = sigma * E`, `sigma = rho^{-1}`.
  - Electrons (`q = -e`, `B = B z_hat`, `B > 0`): `rho_xy = +B/(n e) > 0`, `sigma_xy = -n e/B < 0`.
  - On a quantised plateau `nu > 0` (`B > 0`): `rho_xy = +R_K / nu`, `sigma_xy = -nu * (e^2 / h)`.
  - Four-terminal Hall-bar voltages (`I > 0` along `+x`, `x2 > x1`):
      `V_xx = phi(x1, y_edge) - phi(x2, y_edge)`, `R_xx = V_xx / I`,
      `V_xy = phi(x, W) - phi(x, 0)`,             `R_xy = V_xy / I`.

Discretisation: vertex-centred conservative finite volumes with Scharfetter–Gummel
exponential fitting (`scheme = :sg`) in both the dual resistivity / stream-function
formulation (`:dual`, default for Hall bars) and the primal conductivity / potential
formulation (`:primal`, default for periodic boxes and vacuum holes / floating probes).
"""
module TrLocal

using LinearAlgebra
using SparseArrays
using Random
using FFTW
using TOML
using QuadGK

include("tensors.jl")
include("fvm.jl")
include("solvers.jl")
include("multiterminal.jl")
include("exact.jl")
include("route_a.jl")

export E_CHARGE, H_PLANCK, K_BOLTZMANN, R_K, G_K,
       ConductivityField, cell_spacings, resistance_unit,
       isotropic_field, homogeneous_field, from_resistivity,
       invert_tensor_field, dual_resistivity_field,
       validate_passive, has_positive_determinant, reverse_field, convert_units,
       bernoulli, sg_coeff,
       FloatingProbe, HallBarResult, PeriodicResult,
       solve_hallbar, solve_hallbar_dual_check,
       solve_periodic, solve_periodic_dual_check,
       Contact, edge_contact, corner_contact, contact_nodes, MultiTerminalResult,
       solve_multiterminal, four_terminal, vdp_contacts, vdp_sheet_resistance, vdp_analysis, vdp_square,
       dykhne_zero_field, dykhne_magneto_const_beta, dykhne_magneto_const_sigma,
       dykhne_ruzin_fixed_point, dykhne_ruzin_semicircle, semicircle_rel_error,
       semicircle_det_rel_error,
       resistivity_semicircle, mobius_two_phase_scalar, linear_gradient_hallbar_exact,
       rendell_girvin_equipotential_exact, rendell_girvin_field, rendell_girvin_edge_path,
       FillingMap, load_filling_map, write_filling_map, tile_to_hallbar,
       PlateauSpec, ModelledConstitutiveLaw,
       make_plateau_constitutive_law, make_drude_constitutive_law,
       build_conductivity_field, route_a_hallbar, route_a_periodic, route_a_vdp, write_route_a_sidecar,
       synthetic_gaussian_field, synthetic_filling_map

end # module TrLocal
