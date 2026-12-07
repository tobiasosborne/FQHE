"""
    DisScreening

Node dis-screening: nonlinear (Thomas–Fermi/LDA) screening of an in-plane disorder potential by a
2D electron liquid with a tabulated, cusped energy function μ(ν); local filling maps, incompressible
area fractions and percolation. See nodes/dis-screening.md.
"""
module DisScreening

using TOML
include("energyfunction.jl")
include("solver.jl")
include("analysis.jl")
include("io.jl")
include("physical.jl")

export EnergyFunction, Grid, ScreeningResult, solve_screening, linear_response, el_residual,
       thermal_smooth, add_jump, ef_from_dos_boxes, load_energy_function, write_energy_function,
       jumps, subdiff, mu, Fprim, nT, n0, kernel, fang_howard, incompressible_mask, pinned_mask,
       clusters, mask_stats, incompressible_stats, donor_potential, random_donors, read_npy,
       load_dis_donors, write_case, weak_convexity, energy, certify_point, jump_at,
       kernel_bounds, Certificate

end
