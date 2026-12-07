module SPSolver

include("interactions.jl")
include("exact_benchmarks.jl")
include("wavefunctions.jl")
include("optimizer.jl")
include("fpdmc.jl")

export AbstractInteraction, PureCoulomb, ZhangDasSarma, FangHoward, InfiniteSquareWell,
       pair_potential, has_coulomb_cusp, thickness_label,
       fang_howard_form_factor, fang_howard_pair_exact, isw_form_factor, isw_pair_exact,
       sphere_mean_potential, sphere_background_energy, multipole_coefficients, canonical_flux,
       monopole_gaunt, sphere_pseudopotential_lll, exact_two_body_sphere, exact_multi_ll_ed,
       Vec3, Spinor, spinor_to_vec, parallel_transport_dir, parallel_transport_to, tangent_frame,
       AbstractBaseState, LaughlinState, TwoBodyState, HalperinState, JainCFState, MooreReadState,
       jain_ground_state, jain_defect_state, jain_exciton_state,
       num_electrons, flux_quanta, sphere_radius, spin_vector, cusp_powers,
       DressingParams, default_dressing, has_backflow, has_chiral_phase,
       eval_base_log, eval_base_log_and_grad!, eval_base_kinetic_direct,
       eval_j2_val_grad_lap!, eval_chiral_basis_val_and_grads, eval_chiral_val_and_grad!,
       apply_backflow, eval_full_log, EvalWorkspace, eval_state_local!,
       reblock_stats, init_walker, metropolis_sweep!, run_vmc,
       optimize_j2_sr!, solve_hodge_phase!, optimize_backflow_sr!,
       run_fpdmc, solve_ap_fpdmc, density_rescale_factor,
       sphere_charge_gap_laughlin, sphere_exciton_charge_gap

end # module SPSolver
