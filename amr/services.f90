!##############################################################
! Call-back services launched by mdl_wait.
!
! Every service has the interface ramses_function (see call_back.f90):
! the input and output messages are integer arrays. Each s_* routine
! below converts these messages to and from the arguments of the
! corresponding r_* routine, and calls it.
!
! To add a service, write the s_* routine here and register it with
! add_service in worker_init (task_manager.f90).
!##############################################################
module services_module
  use ramses_commons, only: pst_t
  use clean_stop_module, only: r_clean_stop
  use init_amr_module, only: r_set_add, r_init_amr
  use params_module, only: r_broadcast_params, r_broadcast_global
  use amr_commons, only: run_t
  use update_time_module, only: r_hash_stats, r_broadcast_aexp, in_broadcast_aexp_t
  use init_time_module, only: r_init_time
  use init_hydro_module, only: r_init_hydro
  use init_part_module, only: r_init_part, r_deallocate_gas
  use input_part_grafic_module, only: r_input_part_grafic, r_input_trac_grafic, &
       r_input_dust_grafic
  use input_part_zoom_module, only: r_input_part_zoom, out_part_zoom_t
  use input_part_ascii_module, only: r_input_part_ascii, r_input_star_ascii, &
       r_input_sink_ascii, r_input_core_ascii
  use input_part_restart_module, only: r_input_part_restart, &
       out_input_star_restart_t=>out_input_star_t
  use input_part_ramses_module, only: r_input_part_ramses, &
       out_input_star_ramses_t=>out_input_star_t
  use input_part_gadget_module, only: r_input_part_gadget, out_input_gadget_t
  use input_part_module, only: r_npart_max, r_mass_min_part, r_broadcast_mp_min, &
       r_check_part_emission
  use flag_utils, only: r_init_flag, r_user_flag, r_ensure_subgrid, r_ensure_ref_rules
  use init_refine_basegrid_module, only: r_collect_noct, r_noct_tot, r_noct_min, r_noct_max, &
       r_noct_stats, out_noct_stats_t, r_noct_used_max, r_init_refine_basegrid
  use init_refine_restart_module, only: r_init_refine_restart
  use init_refine_ramses_module, only: r_init_refine_ramses
  use load_balance_module, only: r_collect_bound_key, r_broadcast_bound_key, r_load_balance, &
       r_balance_part
  use nbors_utils, only: r_grid_halo
  use refine_utils, only: r_refine_fine, out_refine_fine_t, r_clean_dirty
  use smooth_module, only: r_smooth_fine
  use input_hydro_condinit_module, only: r_input_hydro_condinit
  use input_hydro_grafic_module, only: r_input_hydro_grafic, r_input_refmap_grafic
  use input_hydro_gadget_module, only: r_input_hydro_gadget
  use upload_module, only: r_upload_fine
  use move_fine_module, only: r_kick_drift_part
  use output_amr_module, only: r_output_amr
  use output_hydro_module, only: r_output_hydro
  use output_clump_module, only: r_output_clump
  use core_clump_output_module, only: r_output_core_clump
  use movie_module, only: r_output_frame
  use output_poisson_module, only: r_output_poisson, in_output_poisson_t
  use output_part_module, only: r_output_part
  use courant_fine_module, only: r_courant_fine, out_courant_fine_t
  use godunov_fine_module, only: r_godunov_fine, r_set_unew, r_set_uold, r_nimhd_fine
  use cooling_fine_module, only: r_cooling_fine
  use init_xion_module, only: r_init_xion
  use star_formation_module, only: r_star_formation, out_star_formation_t
  use core_to_star_formation_module, only: r_core_to_star_formation, in_core_to_star_t, &
       out_core_to_star_t
  use sink_formation_module, only: r_sink_formation, out_sink_formation_t, r_sink_clump
  use core_formation_module, only: r_core_formation, out_core_formation_t, r_core_clump
  use tree_formation_module, only: r_tree_formation, r_tree_clump
  use feedback_module, only: r_thermal_feedback, in_feedback_t, out_feedback_t, &
       r_mechanical_feedback
  use sink_evolution_module, only: r_sink_evolution, in_sink_evolution_t, out_accretion_t
  use sink_mechanical_module, only: r_sink_mechanical, in_sink_mechanical_t
  use core_evolution_module, only: r_core_evolution, in_core_acc_t, out_core_acc_t
  use core_retirement_module, only: r_core_retirement, in_core_retire_t, out_core_retire_t
  use sink_merger_module, only: r_sink_merger
  use core_merger_module, only: r_core_merger
  use newdt_fine_module, only: r_newdt_part, out_newdt_part_t, r_max_B_and_Q, out_max_bq_t, &
       r_broadcast_dt, in_broadcast_dt_t
  use synchro_hydro_fine_module, only: r_synchro_hydro_fine, r_gravity_hydro_fine
  use source_hydro_fine_module, only: r_source_hydro_fine
  use clump_finder_module, only: r_clump_finder
  use lightcone_module, only: r_output_lightcone
  use clump_merger_module, only: r_deallocate_clump
  use rho_fine_module, only: r_split_part, r_sort_part
  use init_rt_module, only: r_init_rt
  use rt_upload_module, only: r_rt_upload_fine
  use rt_input_condinit_module, only: r_rt_input_condinit, r_rt_input_source_regions
  use output_rt_module, only: r_output_rt
  use rt_godunov_fine_module, only: r_rt_godunov_fine, r_set_emissivity, r_set_rtunew, &
       r_set_rtuold
  use rt_star_feedback, only: r_star_rt_feedback
  use update_rt_c_module, only: r_rt_neq_updates
  use init_cr_module, only: r_init_cr
  use cr_upload_module, only: r_cr_upload_fine
  use cr_input_condinit_module, only: r_cr_input_condinit
  use output_cr_module, only: r_output_cr
  use cr_godunov_fine_module, only: r_cr_godunov_fine, r_set_crunew, r_set_cruold, &
       r_conserve_cr_flux
  use cr_source_terms_module, only: r_cr_source_terms
  use update_cr_c_module, only: r_cr_updates, r_broadcast_cr_c, in_broadcast_cr_c_t
  use turb_init_module, only: r_init_turb
  use turb_update_module, only: r_update_turb
  use turb_driving, only: r_drive_turb
  use turb_hydro_module, only: r_turb_hydro
#ifdef GRAV
  use rho_fine_module, only: r_multipole_leaf_cells, r_multipole_split_cells, r_reset_rho, &
       r_cic_multipole, r_cic_part, r_collect_multipole, r_broadcast_multipole
  use amr_commons, only: multipole_t
  use force_fine_module, only: r_compute_rhomax, r_force_analytic, r_gradient_phi, &
       r_compute_epot
  use interpol_phi_module, only: r_save_phi_old
  use multigrid_fine_coarse, only: level_count_t, double_level_t, r_restrict_mask, &
       r_cmp_residual_mg, r_gauss_seidel_mg, gs_step_t, r_reset_correction, &
       r_restrict_residual, r_interpolate_and_correct, r_set_scan_flag, scan_level_t, &
       r_cmp_residual_norm2
  use phi_fine_cg_module, only: r_make_initial_phi, r_recurrence_on_p, recurrence_t, &
       r_recurrence_x_and_r, r_cmp_Ap_cg, r_cmp_residual_cg, r_cmp_r2_cg, r_cmp_pAp_cg
  use multigrid_fine_commons, only: r_init_mg, r_build_mg, r_cleanup_mg, r_noct_used_mg_max, &
       r_make_mask, r_make_bc_rhs, r_cmp_rhs_norm2
#endif
#if defined(_CUDA)
  use gpu_manager, only: r_set_grid_device, r_transfer_grid_host
#elif defined(_METAL)
  use metal_runner, only: r_set_grid_device, r_transfer_grid_host
#endif
  implicit none

contains

!##############################################################
recursive subroutine s_clean_stop(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_clean_stop(pst)
end subroutine s_clean_stop
!##############################################################
recursive subroutine s_set_add(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_set_add(pst,arg,input_size)
end subroutine s_set_add
!##############################################################
recursive subroutine s_broadcast_params(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(run_t),allocatable::arg
  allocate(arg)
  arg=transfer(input,arg)
  call r_broadcast_params(pst,arg,input_size)
end subroutine s_broadcast_params
!##############################################################
recursive subroutine s_hash_stats(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_hash_stats(pst)
end subroutine s_hash_stats
!##############################################################
recursive subroutine s_broadcast_global(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_broadcast_global(pst,input,input_size,output,output_size)
end subroutine s_broadcast_global
!##############################################################
recursive subroutine s_init_amr(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_init_amr(pst)
end subroutine s_init_amr
!##############################################################
recursive subroutine s_init_time(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_init_time(pst)
end subroutine s_init_time
!##############################################################
recursive subroutine s_init_hydro(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_init_hydro(pst)
end subroutine s_init_hydro
!##############################################################
recursive subroutine s_init_part(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_init_part(pst)
end subroutine s_init_part
!##############################################################
recursive subroutine s_input_part_grafic(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_input_part_grafic(pst,input,input_size)
end subroutine s_input_part_grafic
!##############################################################
recursive subroutine s_input_trac_grafic(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_input_trac_grafic(pst,input,input_size)
end subroutine s_input_trac_grafic
!##############################################################
recursive subroutine s_input_dust_grafic(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_input_dust_grafic(pst,input,input_size)
end subroutine s_input_dust_grafic
!##############################################################
recursive subroutine s_input_part_zoom(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  type(out_part_zoom_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_input_part_zoom(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_input_part_zoom
!##############################################################
recursive subroutine s_input_part_ascii(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_input_part_ascii(pst,input,input_size)
end subroutine s_input_part_ascii
!##############################################################
recursive subroutine s_input_star_ascii(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_input_star_ascii(pst,input,input_size)
end subroutine s_input_star_ascii
!##############################################################
recursive subroutine s_input_sink_ascii(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_input_sink_ascii(pst,input,input_size)
end subroutine s_input_sink_ascii
!##############################################################
recursive subroutine s_input_core_ascii(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_input_core_ascii(pst,input,input_size)
end subroutine s_input_core_ascii
!##############################################################
recursive subroutine s_input_part_restart(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(out_input_star_restart_t)::res
  res=transfer(output,res)
  call r_input_part_restart(pst,input,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_input_part_restart
!##############################################################
recursive subroutine s_input_part_ramses(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(out_input_star_ramses_t)::res
  res=transfer(output,res)
  call r_input_part_ramses(pst,input,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_input_part_ramses
!##############################################################
recursive subroutine s_input_part_gadget(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  type(out_input_gadget_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_input_part_gadget(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_input_part_gadget
!##############################################################
recursive subroutine s_deallocate_gas(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_deallocate_gas(pst)
end subroutine s_deallocate_gas
!##############################################################
recursive subroutine s_npart_max(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  integer::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_npart_max(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_npart_max
!##############################################################
recursive subroutine s_init_flag(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  integer::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_init_flag(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_init_flag
!##############################################################
recursive subroutine s_user_flag(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  integer::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_user_flag(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_user_flag
!##############################################################
recursive subroutine s_ensure_subgrid(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_ensure_subgrid(pst,arg,input_size)
end subroutine s_ensure_subgrid
!##############################################################
recursive subroutine s_ensure_ref_rules(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_ensure_ref_rules(pst,arg,input_size)
end subroutine s_ensure_ref_rules
!##############################################################
recursive subroutine s_collect_noct(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_collect_noct(pst,input,input_size,output,output_size)
end subroutine s_collect_noct
!##############################################################
recursive subroutine s_noct_tot(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  integer(kind=8)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_noct_tot(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_noct_tot
!##############################################################
recursive subroutine s_noct_min(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  integer::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_noct_min(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_noct_min
!##############################################################
recursive subroutine s_noct_max(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  integer::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_noct_max(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_noct_max
!##############################################################
recursive subroutine s_noct_stats(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  type(out_noct_stats_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_noct_stats(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_noct_stats
!##############################################################
recursive subroutine s_noct_used_max(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  integer::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_noct_used_max(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_noct_used_max
!##############################################################
recursive subroutine s_init_refine_basegrid(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_init_refine_basegrid(pst,arg,input_size)
end subroutine s_init_refine_basegrid
!##############################################################
recursive subroutine s_init_refine_restart(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_init_refine_restart(pst,input,input_size,output,output_size)
end subroutine s_init_refine_restart
!##############################################################
recursive subroutine s_init_refine_ramses(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_init_refine_ramses(pst,input,input_size,output,output_size)
end subroutine s_init_refine_ramses
!##############################################################
recursive subroutine s_collect_bound_key(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_collect_bound_key(pst,input,input_size,output,output_size)
end subroutine s_collect_bound_key
!##############################################################
recursive subroutine s_broadcast_bound_key(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_broadcast_bound_key(pst,input,input_size,output,output_size)
end subroutine s_broadcast_bound_key
!##############################################################
recursive subroutine s_load_balance(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  integer::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_load_balance(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_load_balance
!##############################################################
recursive subroutine s_balance_part(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  integer::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_balance_part(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_balance_part
!##############################################################
recursive subroutine s_grid_halo(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_grid_halo(pst,input,input_size)
end subroutine s_grid_halo
!##############################################################
recursive subroutine s_refine_fine(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  type(out_refine_fine_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_refine_fine(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_refine_fine
!##############################################################
recursive subroutine s_clean_dirty(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_clean_dirty(pst,arg,input_size)
end subroutine s_clean_dirty
!##############################################################
recursive subroutine s_smooth_fine(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  integer::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_smooth_fine(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_smooth_fine
!##############################################################
recursive subroutine s_input_hydro_condinit(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_input_hydro_condinit(pst,arg,input_size)
end subroutine s_input_hydro_condinit
!##############################################################
recursive subroutine s_input_hydro_grafic(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_input_hydro_grafic(pst,arg,input_size)
end subroutine s_input_hydro_grafic
!##############################################################
recursive subroutine s_input_refmap_grafic(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_input_refmap_grafic(pst,arg,input_size)
end subroutine s_input_refmap_grafic
!##############################################################
recursive subroutine s_input_hydro_gadget(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_input_hydro_gadget(pst,arg,input_size)
end subroutine s_input_hydro_gadget
!##############################################################
recursive subroutine s_upload_fine(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_upload_fine(pst,arg,input_size)
end subroutine s_upload_fine
!##############################################################
recursive subroutine s_kick_drift_part(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_kick_drift_part(pst,input,input_size,output,output_size)
end subroutine s_kick_drift_part
!##############################################################
recursive subroutine s_mass_min_part(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  real(kind=8)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_mass_min_part(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_mass_min_part
!##############################################################
recursive subroutine s_broadcast_mp_min(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  real(kind=8)::arg
  arg=transfer(input,arg)
  call r_broadcast_mp_min(pst,arg,input_size)
end subroutine s_broadcast_mp_min
!##############################################################
recursive subroutine s_output_amr(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_output_amr(pst,input,input_size,output,output_size)
end subroutine s_output_amr
!##############################################################
recursive subroutine s_output_hydro(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_output_hydro(pst,input,input_size,output,output_size)
end subroutine s_output_hydro
!##############################################################
recursive subroutine s_output_clump(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_output_clump(pst,input,input_size,output,output_size)
end subroutine s_output_clump
!##############################################################
recursive subroutine s_output_core_clump(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_output_core_clump(pst,input,input_size,output,output_size)
end subroutine s_output_core_clump
!##############################################################
recursive subroutine s_output_frame(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_output_frame(pst,input,input_size,output,output_size)
end subroutine s_output_frame
!##############################################################
recursive subroutine s_output_poisson(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(in_output_poisson_t)::arg
  arg=transfer(input,arg)
  call r_output_poisson(pst,arg,input_size)
end subroutine s_output_poisson
!##############################################################
recursive subroutine s_output_part(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_output_part(pst,input,input_size,output,output_size)
end subroutine s_output_part
!##############################################################
recursive subroutine s_broadcast_aexp(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(in_broadcast_aexp_t)::arg
  arg=transfer(input,arg)
  call r_broadcast_aexp(pst,arg,input_size)
end subroutine s_broadcast_aexp
!##############################################################
recursive subroutine s_courant_fine(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  type(out_courant_fine_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_courant_fine(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_courant_fine
!##############################################################
recursive subroutine s_godunov_fine(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_godunov_fine(pst,arg,input_size)
end subroutine s_godunov_fine
!##############################################################
recursive subroutine s_set_unew(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_set_unew(pst,arg,input_size)
end subroutine s_set_unew
!##############################################################
recursive subroutine s_set_uold(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_set_uold(pst,arg,input_size)
end subroutine s_set_uold
!##############################################################
recursive subroutine s_nimhd_fine(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_nimhd_fine(pst,input,input_size)
end subroutine s_nimhd_fine
!##############################################################
recursive subroutine s_cooling_fine(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_cooling_fine(pst,arg,input_size)
end subroutine s_cooling_fine
!##############################################################
recursive subroutine s_init_xion(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_init_xion(pst,arg,input_size)
end subroutine s_init_xion
!##############################################################
recursive subroutine s_star_formation(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  type(out_star_formation_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_star_formation(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_star_formation
!##############################################################
recursive subroutine s_core_to_star_formation(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(in_core_to_star_t)::arg
  type(out_core_to_star_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_core_to_star_formation(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_core_to_star_formation
!##############################################################
recursive subroutine s_sink_formation(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  type(out_sink_formation_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_sink_formation(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_sink_formation
!##############################################################
recursive subroutine s_sink_clump(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_sink_clump(pst,arg,input_size)
end subroutine s_sink_clump
!##############################################################
recursive subroutine s_core_formation(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  type(out_core_formation_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_core_formation(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_core_formation
!##############################################################
recursive subroutine s_core_clump(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_core_clump(pst,arg,input_size)
end subroutine s_core_clump
!##############################################################
recursive subroutine s_tree_formation(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_tree_formation(pst)
end subroutine s_tree_formation
!##############################################################
recursive subroutine s_tree_clump(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_tree_clump(pst)
end subroutine s_tree_clump
!##############################################################
recursive subroutine s_thermal_feedback(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(in_feedback_t)::arg
  type(out_feedback_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_thermal_feedback(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_thermal_feedback
!##############################################################
recursive subroutine s_mechanical_feedback(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(in_feedback_t)::arg
  type(out_feedback_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_mechanical_feedback(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_mechanical_feedback
!##############################################################
recursive subroutine s_sink_evolution(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(in_sink_evolution_t)::arg
  type(out_accretion_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_sink_evolution(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_sink_evolution
!##############################################################
recursive subroutine s_sink_mechanical(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(in_sink_mechanical_t)::arg
  type(out_accretion_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_sink_mechanical(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_sink_mechanical
!##############################################################
recursive subroutine s_core_evolution(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(in_core_acc_t)::arg
  type(out_core_acc_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_core_evolution(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_core_evolution
!##############################################################
recursive subroutine s_core_retirement(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(in_core_retire_t)::arg
  type(out_core_retire_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_core_retirement(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_core_retirement
!##############################################################
recursive subroutine s_sink_merger(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_sink_merger(pst,arg,input_size)
end subroutine s_sink_merger
!##############################################################
recursive subroutine s_core_merger(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_core_merger(pst,arg,input_size)
end subroutine s_core_merger
!##############################################################
recursive subroutine s_newdt_part(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  type(out_newdt_part_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_newdt_part(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_newdt_part
!##############################################################
recursive subroutine s_max_B_and_Q(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  type(out_max_bq_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_max_B_and_Q(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_max_B_and_Q
!##############################################################
recursive subroutine s_broadcast_dt(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(in_broadcast_dt_t)::arg
  arg=transfer(input,arg)
  call r_broadcast_dt(pst,arg,input_size)
end subroutine s_broadcast_dt
!##############################################################
recursive subroutine s_synchro_hydro_fine(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_synchro_hydro_fine(pst,input,input_size,output,output_size)
end subroutine s_synchro_hydro_fine
!##############################################################
recursive subroutine s_gravity_hydro_fine(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_gravity_hydro_fine(pst,arg,input_size)
end subroutine s_gravity_hydro_fine
!##############################################################
recursive subroutine s_source_hydro_fine(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_source_hydro_fine(pst,arg,input_size)
end subroutine s_source_hydro_fine
!##############################################################
recursive subroutine s_clump_finder(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_clump_finder(pst)
end subroutine s_clump_finder
!##############################################################
recursive subroutine s_output_lightcone(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_output_lightcone(pst,input,input_size,output,output_size)
end subroutine s_output_lightcone
!##############################################################
recursive subroutine s_deallocate_clump(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_deallocate_clump(pst)
end subroutine s_deallocate_clump
!##############################################################
recursive subroutine s_split_part(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_split_part(pst,arg,input_size)
end subroutine s_split_part
!##############################################################
recursive subroutine s_sort_part(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_sort_part(pst,arg,input_size)
end subroutine s_sort_part
#ifdef GRAV
!##############################################################
recursive subroutine s_multipole_leaf_cells(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_multipole_leaf_cells(pst,arg,input_size)
end subroutine s_multipole_leaf_cells
!##############################################################
recursive subroutine s_multipole_split_cells(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_multipole_split_cells(pst,arg,input_size)
end subroutine s_multipole_split_cells
!##############################################################
recursive subroutine s_reset_rho(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_reset_rho(pst,arg,input_size)
end subroutine s_reset_rho
!##############################################################
recursive subroutine s_cic_multipole(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_cic_multipole(pst,arg,input_size)
end subroutine s_cic_multipole
!##############################################################
recursive subroutine s_cic_part(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_cic_part(pst,input,input_size)
end subroutine s_cic_part
!##############################################################
recursive subroutine s_collect_multipole(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  type(multipole_t)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_collect_multipole(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_collect_multipole
!##############################################################
recursive subroutine s_compute_rhomax(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  real(kind=8)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_compute_rhomax(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_compute_rhomax
!##############################################################
recursive subroutine s_broadcast_multipole(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(multipole_t)::arg
  arg=transfer(input,arg)
  call r_broadcast_multipole(pst,arg,input_size)
end subroutine s_broadcast_multipole
!##############################################################
recursive subroutine s_save_phi_old(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_save_phi_old(pst,arg,input_size)
end subroutine s_save_phi_old
!##############################################################
recursive subroutine s_force_analytic(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_force_analytic(pst,arg,input_size)
end subroutine s_force_analytic
!##############################################################
recursive subroutine s_gradient_phi(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(level_count_t)::arg
  arg=transfer(input,arg)
  call r_gradient_phi(pst,arg,input_size)
end subroutine s_gradient_phi
!##############################################################
recursive subroutine s_compute_epot(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  real(kind=8)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_compute_epot(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_compute_epot
!##############################################################
recursive subroutine s_make_initial_phi(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(level_count_t)::arg
  arg=transfer(input,arg)
  call r_make_initial_phi(pst,arg,input_size)
end subroutine s_make_initial_phi
!##############################################################
recursive subroutine s_recurrence_on_p(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(recurrence_t)::arg
  arg=transfer(input,arg)
  call r_recurrence_on_p(pst,arg,input_size)
end subroutine s_recurrence_on_p
!##############################################################
recursive subroutine s_recurrence_x_and_r(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(recurrence_t)::arg
  arg=transfer(input,arg)
  call r_recurrence_x_and_r(pst,arg,input_size)
end subroutine s_recurrence_x_and_r
!##############################################################
recursive subroutine s_cmp_Ap_cg(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_cmp_Ap_cg(pst,arg,input_size)
end subroutine s_cmp_Ap_cg
!##############################################################
recursive subroutine s_cmp_residual_cg(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(level_count_t)::arg
  real(kind=8)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_cmp_residual_cg(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_cmp_residual_cg
!##############################################################
recursive subroutine s_cmp_r2_cg(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  real(kind=8)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_cmp_r2_cg(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_cmp_r2_cg
!##############################################################
recursive subroutine s_cmp_pAp_cg(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  real(kind=8)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_cmp_pAp_cg(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_cmp_pAp_cg
!##############################################################
recursive subroutine s_init_mg(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_init_mg(pst,arg,input_size)
end subroutine s_init_mg
!##############################################################
recursive subroutine s_build_mg(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(double_level_t)::arg
  arg=transfer(input,arg)
  call r_build_mg(pst,arg,input_size)
end subroutine s_build_mg
!##############################################################
recursive subroutine s_cleanup_mg(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_cleanup_mg(pst)
end subroutine s_cleanup_mg
!##############################################################
recursive subroutine s_noct_used_mg_max(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  integer::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_noct_used_mg_max(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_noct_used_mg_max
!##############################################################
recursive subroutine s_make_mask(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_make_mask(pst,arg,input_size)
end subroutine s_make_mask
!##############################################################
recursive subroutine s_make_bc_rhs(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(level_count_t)::arg
  arg=transfer(input,arg)
  call r_make_bc_rhs(pst,arg,input_size)
end subroutine s_make_bc_rhs
!##############################################################
recursive subroutine s_restrict_mask(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(double_level_t)::arg
  integer::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_restrict_mask(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_restrict_mask
!##############################################################
recursive subroutine s_cmp_residual_mg(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(double_level_t)::arg
  arg=transfer(input,arg)
  call r_cmp_residual_mg(pst,arg,input_size)
end subroutine s_cmp_residual_mg
!##############################################################
recursive subroutine s_gauss_seidel_mg(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(gs_step_t)::arg
  arg=transfer(input,arg)
  call r_gauss_seidel_mg(pst,arg,input_size)
end subroutine s_gauss_seidel_mg
!##############################################################
recursive subroutine s_reset_correction(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_reset_correction(pst,arg,input_size)
end subroutine s_reset_correction
!##############################################################
recursive subroutine s_restrict_residual(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(double_level_t)::arg
  arg=transfer(input,arg)
  call r_restrict_residual(pst,arg,input_size)
end subroutine s_restrict_residual
!##############################################################
recursive subroutine s_interpolate_and_correct(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(double_level_t)::arg
  arg=transfer(input,arg)
  call r_interpolate_and_correct(pst,arg,input_size)
end subroutine s_interpolate_and_correct
!##############################################################
recursive subroutine s_set_scan_flag(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(scan_level_t)::arg
  arg=transfer(input,arg)
  call r_set_scan_flag(pst,arg,input_size)
end subroutine s_set_scan_flag
!##############################################################
recursive subroutine s_cmp_residual_norm2(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  real(kind=8)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_cmp_residual_norm2(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_cmp_residual_norm2
!##############################################################
recursive subroutine s_cmp_rhs_norm2(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  real(kind=8)::res
  arg=transfer(input,arg)
  res=transfer(output,res)
  call r_cmp_rhs_norm2(pst,arg,input_size,res,output_size)
  output=transfer(res,output,output_size)
end subroutine s_cmp_rhs_norm2
#endif
!##############################################################
recursive subroutine s_init_rt(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_init_rt(pst)
end subroutine s_init_rt
!##############################################################
recursive subroutine s_rt_upload_fine(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_rt_upload_fine(pst,arg,input_size)
end subroutine s_rt_upload_fine
!##############################################################
recursive subroutine s_rt_input_condinit(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_rt_input_condinit(pst,arg,input_size)
end subroutine s_rt_input_condinit
!##############################################################
recursive subroutine s_rt_input_source_regions(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_rt_input_source_regions(pst,arg,input_size)
end subroutine s_rt_input_source_regions
!##############################################################
recursive subroutine s_output_rt(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_output_rt(pst,input,input_size,output,output_size)
end subroutine s_output_rt
!##############################################################
recursive subroutine s_rt_godunov_fine(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_rt_godunov_fine(pst,arg,input_size)
end subroutine s_rt_godunov_fine
!##############################################################
recursive subroutine s_set_emissivity(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_set_emissivity(pst,arg,input_size)
end subroutine s_set_emissivity
!##############################################################
recursive subroutine s_star_rt_feedback(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_star_rt_feedback(pst,arg,input_size)
end subroutine s_star_rt_feedback
!##############################################################
recursive subroutine s_set_rtunew(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_set_rtunew(pst,arg,input_size)
end subroutine s_set_rtunew
!##############################################################
recursive subroutine s_set_rtuold(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_set_rtuold(pst,arg,input_size)
end subroutine s_set_rtuold
!##############################################################
recursive subroutine s_rt_neq_updates(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_rt_neq_updates(pst,arg,input_size)
end subroutine s_rt_neq_updates
!##############################################################
recursive subroutine s_check_part_emission(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_check_part_emission(pst)
end subroutine s_check_part_emission
!##############################################################
recursive subroutine s_init_cr(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_init_cr(pst)
end subroutine s_init_cr
!##############################################################
recursive subroutine s_cr_upload_fine(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_cr_upload_fine(pst,arg,input_size)
end subroutine s_cr_upload_fine
!##############################################################
recursive subroutine s_cr_input_condinit(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_cr_input_condinit(pst,arg,input_size)
end subroutine s_cr_input_condinit
!##############################################################
recursive subroutine s_output_cr(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_output_cr(pst,input,input_size,output,output_size)
end subroutine s_output_cr
!##############################################################
recursive subroutine s_cr_godunov_fine(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_cr_godunov_fine(pst,arg,input_size)
end subroutine s_cr_godunov_fine
!##############################################################
recursive subroutine s_cr_source_terms(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_cr_source_terms(pst,arg,input_size)
end subroutine s_cr_source_terms
!##############################################################
recursive subroutine s_set_crunew(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_set_crunew(pst,arg,input_size)
end subroutine s_set_crunew
!##############################################################
recursive subroutine s_set_cruold(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_set_cruold(pst,arg,input_size)
end subroutine s_set_cruold
!##############################################################
recursive subroutine s_conserve_cr_flux(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_conserve_cr_flux(pst,arg,input_size)
end subroutine s_conserve_cr_flux
!##############################################################
recursive subroutine s_cr_updates(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_cr_updates(pst,arg,input_size)
end subroutine s_cr_updates
!##############################################################
recursive subroutine s_broadcast_cr_c(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  type(in_broadcast_cr_c_t)::arg
  arg=transfer(input,arg)
  call r_broadcast_cr_c(pst,arg,input_size)
end subroutine s_broadcast_cr_c
#if defined(_CUDA) || defined(_METAL)
!##############################################################
recursive subroutine s_set_grid_device(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_set_grid_device(pst)
end subroutine s_set_grid_device
!##############################################################
recursive subroutine s_transfer_grid_host(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_transfer_grid_host(pst)
end subroutine s_transfer_grid_host
#endif
!##############################################################
recursive subroutine s_init_turb(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_init_turb(pst)
end subroutine s_init_turb
!##############################################################
recursive subroutine s_update_turb(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_update_turb(pst)
end subroutine s_update_turb
!##############################################################
recursive subroutine s_drive_turb(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  integer::arg
  arg=transfer(input,arg)
  call r_drive_turb(pst,arg,input_size)
end subroutine s_drive_turb
!##############################################################
recursive subroutine s_turb_hydro(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_turb_hydro(pst,input,input_size,output,output_size)
end subroutine s_turb_hydro

end module services_module
