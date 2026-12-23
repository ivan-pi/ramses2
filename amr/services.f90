!##############################################################
! Wrappers for call-back services with their own argument types.
!
! mdl_wait knows the interfaces listed in call_back.f90. A service with
! any other interface has an s_* wrapper here. The wrapper has the
! interface sig_msg_msg, where the input and output messages are integer
! arrays. It converts these messages to and from the arguments of the
! r_* routine, and calls it.
!##############################################################
module services_module
  use ramses_commons, only: pst_t
  use params_module, only: r_broadcast_params
  use amr_commons, only: run_t
  use update_time_module, only: r_broadcast_aexp, in_broadcast_aexp_t
  use input_part_zoom_module, only: r_input_part_zoom, out_part_zoom_t
  use input_part_restart_module, only: r_input_part_restart, &
       out_input_star_restart_t=>out_input_star_t
  use input_part_ramses_module, only: r_input_part_ramses, &
       out_input_star_ramses_t=>out_input_star_t
  use input_part_gadget_module, only: r_input_part_gadget, out_input_gadget_t
  use input_part_module, only: r_broadcast_mp_min
  use init_refine_basegrid_module, only: r_noct_tot, r_noct_stats, out_noct_stats_t
  use nbors_utils, only: r_grid_halo
  use refine_utils, only: r_refine_fine, out_refine_fine_t
  use output_poisson_module, only: r_output_poisson, in_output_poisson_t
  use courant_fine_module, only: r_courant_fine, out_courant_fine_t
  use star_formation_module, only: r_star_formation, out_star_formation_t
  use core_to_star_formation_module, only: r_core_to_star_formation, in_core_to_star_t, &
       out_core_to_star_t
  use sink_formation_module, only: r_sink_formation, out_sink_formation_t
  use core_formation_module, only: r_core_formation, out_core_formation_t
  use feedback_module, only: r_thermal_feedback, in_feedback_t, out_feedback_t, &
       r_mechanical_feedback
  use sink_evolution_module, only: r_sink_evolution, in_sink_evolution_t, out_accretion_t
  use sink_mechanical_module, only: r_sink_mechanical, in_sink_mechanical_t
  use core_evolution_module, only: r_core_evolution, in_core_acc_t, out_core_acc_t
  use core_retirement_module, only: r_core_retirement, in_core_retire_t, out_core_retire_t
  use newdt_fine_module, only: r_newdt_part, out_newdt_part_t, r_max_B_and_Q, out_max_bq_t, &
       r_broadcast_dt, in_broadcast_dt_t
  use lightcone_module, only: r_output_lightcone
  use update_cr_c_module, only: r_broadcast_cr_c, in_broadcast_cr_c_t
#ifdef GRAV
  use rho_fine_module, only: r_collect_multipole, r_broadcast_multipole
  use amr_commons, only: multipole_t
  use force_fine_module, only: r_gradient_phi
  use multigrid_fine_coarse, only: level_count_t, double_level_t, r_restrict_mask, &
       r_cmp_residual_mg, r_gauss_seidel_mg, gs_step_t, r_restrict_residual, &
       r_interpolate_and_correct, r_set_scan_flag, scan_level_t
  use phi_fine_cg_module, only: r_make_initial_phi, r_recurrence_on_p, recurrence_t, &
       r_recurrence_x_and_r, r_cmp_residual_cg
  use multigrid_fine_commons, only: r_build_mg, r_make_bc_rhs
#endif
  implicit none
  private
  public :: s_broadcast_params, s_input_part_zoom, s_input_part_restart, &
       s_input_part_ramses, s_input_part_gadget, s_noct_tot, s_noct_stats, s_grid_halo, &
       s_refine_fine, s_broadcast_mp_min, s_output_poisson, s_broadcast_aexp, &
       s_courant_fine, s_star_formation, s_core_to_star_formation, s_sink_formation, &
       s_core_formation, s_thermal_feedback, s_mechanical_feedback, s_sink_evolution, &
       s_sink_mechanical, s_core_evolution, s_core_retirement, s_newdt_part, &
       s_max_B_and_Q, s_broadcast_dt, s_output_lightcone, s_broadcast_cr_c
#ifdef GRAV
  public :: s_collect_multipole, s_broadcast_multipole, s_gradient_phi, &
       s_make_initial_phi, s_recurrence_on_p, s_recurrence_x_and_r, s_cmp_residual_cg, &
       s_build_mg, s_make_bc_rhs, s_restrict_mask, s_cmp_residual_mg, s_gauss_seidel_mg, &
       s_restrict_residual, s_interpolate_and_correct, s_set_scan_flag
#endif

contains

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
recursive subroutine s_output_lightcone(pst,input,input_size,output,output_size)
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input
  integer,dimension(1:output_size)::output
  call r_output_lightcone(pst,input,input_size,output,output_size)
end subroutine s_output_lightcone
#ifdef GRAV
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
#endif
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

end module services_module
