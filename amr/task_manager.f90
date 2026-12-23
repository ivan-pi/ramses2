!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine mdl_init
  use call_back
  use clean_stop_module, only: r_clean_stop
  use amr_parameters, only: flen
  use mdl_module
  use ramses_commons, only: pst_t, ramses_t
#ifdef DO_RTZ
  use rtz_module, only: initialize_elements
#endif
#ifndef WITHOUTMPI
  use mpi
#endif
  implicit none
#ifndef WITHOUTMPI
  integer::info
#endif
  type(mdl_t),pointer::mdl
  type(pst_t),allocatable::pst

  allocate(mdl)
  call mdl_initialize(mdl)

  pst = worker_init(mdl)

#ifndef WITHOUTMPI
  ! Allocate input and output buffer sizes
  allocate(mdl%mpi_input_buffer(1:32+mdl%MDL_INPUT_MAXSIZE))

  ! Initialize software cache
  call init_cache(mdl)
#endif

#ifdef DO_RTZ
  call initialize_elements()
#endif

  ! For slave workers, go into waiting loop
  if(mdl_self(mdl)>1)then
     call mdl_wait(pst)
  else
     call master(pst)
  endif

#ifndef WITHOUTMPI
  call MPI_FINALIZE(info)
#endif

contains
!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine master(pst)
  use init_amr_module, only: r_set_add
  implicit none
  type(pst_t)::pst
  call r_set_add(pst,mdl_threads(pst%s%mdl),1)
  call adaptive_loop(pst)
  call r_clean_stop(pst)
end subroutine master
!##############################################################
!##############################################################
!##############################################################
!##############################################################
function worker_init(mdl) result(pst)
  use ramses_commons, only: pst_t, ramses_t
  use call_back, only: add_service
  use services_module
  use mdl_parameters
  use init_refine_basegrid_module, only: out_noct_stats_t
  use core_evolution_module, only: in_core_acc_t, out_core_acc_t
  use core_retirement_module, only: in_core_retire_t, out_core_retire_t
  use amr_parameters, only: nhilbert

  implicit none

  integer::dummy
  integer(kind=8)::dummy8
  type(out_noct_stats_t)::dummy_noct_stats
  type(in_core_acc_t)::dummy_core_acc_in
  type(out_core_acc_t)::dummy_core_acc_out
  type(in_core_retire_t)::dummy_core_retire_in
  type(out_core_retire_t)::dummy_core_retire_out
  integer::ncpu
  type(mdl_t),target::mdl
  type(pst_t),allocatable::pst

  allocate(pst)
  allocate(pst%s)
  pst%s%mdl => mdl
  ncpu = mdl_threads(pst%s%mdl)

  ! Store cpu info as a global variable
  pst%s%g%myid=mdl_self(pst%s%mdl)
  pst%s%g%ncpu=mdl_threads(pst%s%mdl)

  ! Input and output sizes are in units of integer (single precision)
  call add_service(pst,MDL_CLEAN_STOP,             s_clean_stop,0,0,"clean_stop")
  call add_service(pst,MDL_SET_ADD,                s_set_add,storage_size(dummy)/32,0, "set_add")
  call add_service(pst,MDL_BCAST_PARAMS,           s_broadcast_params,storage_size(pst%s%r)/32,0,"broadcast_params")
  call add_service(pst,MDL_HASH_STATS,             s_hash_stats,0,0,"hash_stats")
  call add_service(pst,MDL_BCAST_GLOBAL,           s_broadcast_global,storage_size(pst%s%g)/32,0,"broadcast_global")
  call add_service(pst,MDL_INIT_AMR,               s_init_amr,0,0,"init_amr")
  call add_service(pst,MDL_INIT_TIME,              s_init_time,0,0,"init_time")
  call add_service(pst,MDL_INIT_HYDRO,             s_init_hydro,0,0,"init_hydro")
  call add_service(pst,MDL_INIT_PART,              s_init_part,0,0,"init_part")
  call add_service(pst,MDL_INPUT_PART_GRAFIC,      s_input_part_grafic,storage_size(pst%s%p%npart_tot)/32,0,"input_part_grafic")
  call add_service(pst,MDL_INPUT_TRAC_GRAFIC,      s_input_trac_grafic,storage_size(pst%s%p%npart_tot)/32,0,"input_trac_grafic")
  call add_service(pst,MDL_INPUT_DUST_GRAFIC,      s_input_dust_grafic,storage_size(pst%s%p%npart_tot)/32,0,"input_dust_grafic")
  call add_service(pst,MDL_INPUT_PART_ZOOM,        s_input_part_zoom,1,3,"input_part_zoom")
  call add_service(pst,MDL_INPUT_PART_ASCII,       s_input_part_ascii,storage_size(pst%s%p%npart_tot)/32,0,"input_part_ascii")
  call add_service(pst,MDL_INPUT_STAR_ASCII,       s_input_star_ascii,storage_size(pst%s%p%npart_tot)/32,0,"input_star_ascii")
  call add_service(pst,MDL_INPUT_SINK_ASCII,       s_input_sink_ascii,storage_size(pst%s%p%npart_tot)/32,0,"input_sink_ascii")
  call add_service(pst,MDL_INPUT_CORE_ASCII,       s_input_core_ascii,storage_size(pst%s%p%npart_tot)/32,0,"input_core_ascii")
  call add_service(pst,MDL_INPUT_PART_RESTART,     s_input_part_restart,(MDL_MAX_CPU+1),0,"input_part_restart")
  call add_service(pst,MDL_INPUT_PART_RAMSES,      s_input_part_ramses,(MDL_MAX_CPU+1),0,"input_part_ramses")
  call add_service(pst,MDL_INPUT_PART_GADGET,      s_input_part_gadget,MDL_MAX_CPU,6,"input_part_gadget")
  call add_service(pst,MDL_DEALLOCATE_GAS,         s_deallocate_gas,MDL_MAX_CPU,0,"input_part_gadget")
  call add_service(pst,MDL_NPART_MAX,              s_npart_max,0,1,"npart_max")
  call add_service(pst,MDL_INIT_FLAG,              s_init_flag,1,1,"init_flag")
  call add_service(pst,MDL_USER_FLAG,              s_user_flag,1,1,"user_flag")
  call add_service(pst,MDL_ENSURE_SUBGRID,         s_ensure_subgrid,1,0,"ensure_subgrid")
  call add_service(pst,MDL_ENSURE_REF_RULES,       s_ensure_ref_rules,1,0,"ensure_ref_rules")
  call add_service(pst,MDL_COLLECT_NOCT,           s_collect_noct,1,ncpu*storage_size(dummy)/32,"collect_noct")
  call add_service(pst,MDL_NOCT_TOT,               s_noct_tot,1,2,"noct_tot")
  call add_service(pst,MDL_NOCT_MIN,               s_noct_min,1,1,"noct_min")
  call add_service(pst,MDL_NOCT_MAX,               s_noct_max,1,1,"noct_max")
  call add_service(pst,MDL_NOCT_STATS,             s_noct_stats,1,storage_size(dummy_noct_stats)/32,"noct_stats")
  call add_service(pst,MDL_NOCT_USED_MAX,          s_noct_used_max,1,1,"noct_used_max")
  call add_service(pst,MDL_INIT_REFINE_BASEGRID,   s_init_refine_basegrid,1,0,"init_refine_basegrid")
  call add_service(pst,MDL_INIT_REFINE_RESTART,    s_init_refine_restart,0,2*nhilbert*(pst%s%g%ncpu+1),"init_refine_restart")
  call add_service(pst,MDL_INIT_REFINE_RAMSES,     s_init_refine_ramses,0,2*nhilbert*(pst%s%g%ncpu+1),"init_refine_ramses")
  call add_service(pst,MDL_COLLECT_BOUND_KEY,      s_collect_bound_key,(MDL_MAX_CPU+1),nhilbert*(ncpu+1)*storage_size(dummy8)/32,"collect_bound_key")
  call add_service(pst,MDL_BROADCAST_BOUND_KEY,    s_broadcast_bound_key,nhilbert*(ncpu+1)*storage_size(dummy8)/32 + 1,0,"broadcast_bound_key")
  call add_service(pst,MDL_LOAD_BALANCE,           s_load_balance,1,0,"load_balance")
  call add_service(pst,MDL_BALANCE_PART,           s_balance_part,0,0,"balance_part")
  call add_service(pst,MDL_GRID_HALO,              s_grid_halo,2,0,"grid_halo")
  call add_service(pst,MDL_REFINE_FINE,            s_refine_fine,1,2,"refine_fine")
  call add_service(pst,MDL_CLEAN_DIRTY,            s_clean_dirty,1,0,"clean_dirty")
  call add_service(pst,MDL_SMOOTH_FINE,            s_smooth_fine,1,1,"smooth_fine")
  call add_service(pst,MDL_INPUT_HYDRO_CONDINIT,   s_input_hydro_condinit,1,0,"input_hydro_condinit")
  call add_service(pst,MDL_INPUT_HYDRO_GRAFIC,     s_input_hydro_grafic,0,0,"input_hydro_grafic")
  call add_service(pst,MDL_INPUT_REFMAP_GRAFIC,    s_input_refmap_grafic,0,0,"input_refmap_grafic")
  call add_service(pst,MDL_INPUT_HYDRO_GADGET,     s_input_hydro_gadget,0,0,"input_hydro_gadget")
  call add_service(pst,MDL_UPLOAD_FINE,            s_upload_fine,1,0,"upload_fine")
  call add_service(pst,MDL_KICK_DRIFT_PART,        s_kick_drift_part,0,0,"kick_drift_part")
  call add_service(pst,MDL_MASS_MIN_PART,          s_mass_min_part,0,2,"mass_min_part")
  call add_service(pst,MDL_BROADCAST_MP_MIN,       s_broadcast_mp_min,0,0,"broadcast_mp_min")
  call add_service(pst,MDL_OUTPUT_AMR,             s_output_amr,flen,0,"output_amr")
  call add_service(pst,MDL_OUTPUT_HYDRO,           s_output_hydro,flen,0,"output_hydro")
  call add_service(pst,MDL_OUTPUT_CLUMP,           s_output_clump,flen,0,"output_clump")
  call add_service(pst,MDL_OUTPUT_CORE_CLUMP, &
       s_output_core_clump,flen,0,"output_core_clump")
  call add_service(pst,MDL_OUTPUT_FRAME,           s_output_frame,2,2*pst%s%r%nw_frame*pst%s%r%nh_frame,"output_frame")
  call add_service(pst,MDL_OUTPUT_POISSON,         s_output_poisson,flen/4,0,"output_poisson")
  call add_service(pst,MDL_OUTPUT_PART,            s_output_part,flen/4,0,"output_part")
  call add_service(pst,MDL_BROADCAST_AEXP,         s_broadcast_aexp,4,0,"broadcast_aexp")
  call add_service(pst,MDL_COURANT_FINE,           s_courant_fine,1,8,"courant_fine")
  call add_service(pst,MDL_GODUNOV_FINE,           s_godunov_fine,1,0,"godunov_fine")
  call add_service(pst,MDL_SET_UNEW,               s_set_unew,1,0,"set_unew")
  call add_service(pst,MDL_SET_UOLD,               s_set_uold,1,0,"set_uold")
  call add_service(pst,MDL_NIMHD_FINE,             s_nimhd_fine,2,0,"nimhd_fine")
  call add_service(pst,MDL_COOLING_FINE,           s_cooling_fine,1,0,"cooling_fine")
  call add_service(pst,MDL_INIT_XION,              s_init_xion,1,0,"init_xion")
  call add_service(pst,MDL_STAR_FORMATION,         s_star_formation,1,2,"star_formation")
  call add_service(pst,MDL_CORE_TO_STAR_FORMATION, &
       s_core_to_star_formation,1,2,"core_to_star_formation")
  call add_service(pst,MDL_SINK_FORMATION,         s_sink_formation,1,2,"sink_formation")
  call add_service(pst,MDL_SINK_CLUMP,             s_sink_clump,1,2,"sink_clump")
  call add_service(pst,MDL_CORE_FORMATION, s_core_formation,1,2,"core_formation")
  call add_service(pst,MDL_CORE_CLUMP,     s_core_clump,1,2,"core_clump")
  call add_service(pst,MDL_TREE_FORMATION,         s_tree_formation,1,2,"tree_formation")
  call add_service(pst,MDL_TREE_CLUMP,             s_tree_clump,1,2,"tree_clump")
  call add_service(pst,MDL_THERMAL_FEEDBACK,       s_thermal_feedback,4,2,"thermal_feedback")
  call add_service(pst,MDL_MECHANICAL_FEEDBACK,    s_mechanical_feedback,4,2,"mechanical_feedback")
  call add_service(pst,MDL_SINK_EVOLUTION,         s_sink_evolution,4,2,"sink_evolution")
  call add_service(pst,MDL_SINK_MECHANICAL,        s_sink_mechanical,6,2,"sink_mechanical")
  call add_service(pst,MDL_CORE_EVOLUTION, s_core_evolution, &
       storage_size(dummy_core_acc_in)/32,storage_size(dummy_core_acc_out)/32,"core_evolution")
  call add_service(pst,MDL_CORE_RETIREMENT, &
       s_core_retirement, &
       storage_size(dummy_core_retire_in)/32, &
       storage_size(dummy_core_retire_out)/32,"core_retirement")
  call add_service(pst,MDL_SINK_MERGER,            s_sink_merger,1,0,"sink_merger")
  call add_service(pst,MDL_CORE_MERGER,    s_core_merger,1,0,"core_merger")
  call add_service(pst,MDL_NEWDT_PART,             s_newdt_part,0,0,"newdt_part")
  call add_service(pst,MDL_MAX_B_AND_Q,            s_max_B_and_Q,1,4,"max_B_and_Q")
  call add_service(pst,MDL_BROADCAST_DT,           s_broadcast_dt,24,0,"broadcast_dt")
  call add_service(pst,MDL_SYNCHRO_HYDRO_FINE,     s_synchro_hydro_fine,3,0,"synchro_hydro_fine")
  call add_service(pst,MDL_GRAVITY_HYDRO_FINE,     s_gravity_hydro_fine,1,0,"gravity_hydro_fine")
  call add_service(pst,MDL_SOURCE_HYDRO_FINE,      s_source_hydro_fine,1,0,"source_hydro_fine")
  call add_service(pst,MDL_CLUMP_FINDER,           s_clump_finder,1,0,"clump_finder")
  call add_service(pst,MDL_OUTPUT_LIGHTCONE,       s_output_lightcone,1,0,"output_lightcone")
  call add_service(pst,MDL_CLUMP_DEALLOC,          s_deallocate_clump,1,0,"deallocate_clump")
  call add_service(pst,MDL_SPLIT_PART,             s_split_part,0,0,"split_part")
  call add_service(pst,MDL_SORT_PART,              s_sort_part,0,0,"sort_part")
#ifdef GRAV
  call add_service(pst,MDL_MULTIPOLE_LEAF_CELLS,   s_multipole_leaf_cells,1,0,"multipole_leaf_cells")
  call add_service(pst,MDL_MULTIPOLE_SPLIT_CELLS,  s_multipole_split_cells,1,0,"multipole_split_cells")
  call add_service(pst,MDL_RESET_RHO,              s_reset_rho,1,0,"reset_rho")
  call add_service(pst,MDL_CIC_MULTIPOLE,          s_cic_multipole,1,0,"cic_multipole")
  call add_service(pst,MDL_CIC_PART,               s_cic_part,0,0,"cic_part")
  call add_service(pst,MDL_COLLECT_MULTIPOLE,      s_collect_multipole,1,storage_size(pst%s%g%multipole)/32,"collect_multipole")
  call add_service(pst,MDL_COMPUTE_RHOMAX,         s_compute_rhomax,1,2,"compute_rhomax")
  call add_service(pst,MDL_BROADCAST_MULTIPOLE,    s_broadcast_multipole,storage_size(pst%s%g%multipole)/32,0,"broadcast_multipole")
  call add_service(pst,MDL_SAVE_PHI_OLD,           s_save_phi_old,1,0,"save_phi_old")
  call add_service(pst,MDL_FORCE_ANALYTIC,         s_force_analytic,1,0,"force_analytic")
  call add_service(pst,MDL_GRADIENT_PHI,           s_gradient_phi,2,0,"gradient_phi")
  call add_service(pst,MDL_COMPUTE_EPOT,           s_compute_epot,1,2,"compute_epot")
  call add_service(pst,MDL_MAKE_INITIAL_PHI,       s_make_initial_phi,2,0,"make_initial_phi")
  call add_service(pst,MDL_RECURRENCE_ON_P,        s_recurrence_on_p,0,0,"recurrence_on_p")
  call add_service(pst,MDL_RECURRENCE_X_AND_R,     s_recurrence_x_and_r,0,0,"recurrence_x_and_r")
  call add_service(pst,MDL_CMP_AP_CG,              s_cmp_Ap_cg,1,0,"cmp_Ap_cg")
  call add_service(pst,MDL_CMP_RESIDUAL_CG,        s_cmp_residual_cg,0,2,"cmp_residual_cg")
  call add_service(pst,MDL_CMP_R2_CG,              s_cmp_r2_cg,0,2,"cmp_r2_cg")
  call add_service(pst,MDL_CMP_PAP_CG,             s_cmp_pAp_cg,0,2,"cmp_pAp_cg")
  call add_service(pst,MDL_INIT_MG,                s_init_mg,1,0,"init_mg")
  call add_service(pst,MDL_BUILD_MG,               s_build_mg,1,0,"build_mg")
  call add_service(pst,MDL_CLEANUP_MG,             s_cleanup_mg,1,0,"cleanup_mg")
  call add_service(pst,MDL_NOCT_USED_MG_MAX,       s_noct_used_mg_max,1,1,"noct_used_mg_max")
  call add_service(pst,MDL_MAKE_MASK,              s_make_mask,4,0,"make_mask")
  call add_service(pst,MDL_MAKE_BC_RHS,            s_make_bc_rhs,2,0,"make_bc_rhs")
  call add_service(pst,MDL_RESTRICT_MASK,          s_restrict_mask,1,1,"restrict_mask")
  call add_service(pst,MDL_CMP_RESIDUAL_MG,        s_cmp_residual_mg,2,0,"cmp_residual_mg")
  call add_service(pst,MDL_GAUSS_SEIDEL_MG,        s_gauss_seidel_mg,4,0,"gauss_seidel_mg")
  call add_service(pst,MDL_RESET_CORRECTION,       s_reset_correction,1,0,"reset_correction")
  call add_service(pst,MDL_RESTRICT_RESIDUAL,      s_restrict_residual,1,0,"restrict_residual")
  call add_service(pst,MDL_INTERPOLATE_AND_CORRECT,s_interpolate_and_correct,1,0,"interpolate_and_correct")
  call add_service(pst,MDL_SET_SCAN_FLAG,          s_set_scan_flag,3,0,"set_scan_flag")
  call add_service(pst,MDL_CMP_RESIDUAL_NORM2,     s_cmp_residual_norm2,1,2,"cmp_residual_norm2")
  call add_service(pst,MDL_CMP_RHS_NORM2,          s_cmp_rhs_norm2,1,2,"cmp_rhs_norm2")
#endif
  call add_service(pst,MDL_INIT_RT,                s_init_rt,0,0,"init_rt")
  call add_service(pst,MDL_RT_UPLOAD_FINE,         s_rt_upload_fine,1,0,"rt_upload_fine")
  call add_service(pst,MDL_RT_INPUT_CONDINIT,      s_rt_input_condinit,1,0,"rt_input_condinit")
  call add_service(pst,MDL_RT_INPUT_SOURCE_REGIONS,s_rt_input_source_regions,1,0,"rt_input_source_regions")
  call add_service(pst,MDL_OUTPUT_RT,              s_output_rt,flen,0,"output_rt")
  call add_service(pst,MDL_RT_GODUNOV_FINE,        s_rt_godunov_fine,1,0,"rt_godunov_fine")
  call add_service(pst,MDL_SET_EMISSIVITY,         s_set_emissivity,1,0,"set_emissivity")
  call add_service(pst,MDL_STAR_RT_FEEDBACK,       s_star_rt_feedback,1,0,"star_rt_feedback")
  call add_service(pst,MDL_SET_RTUNEW,             s_set_rtunew,1,0,"set_rtunew")
  call add_service(pst,MDL_SET_RTUOLD,             s_set_rtuold,1,0,"set_rtuold")
  call add_service(pst,MDL_RT_NEQ_UPDATES,         s_rt_neq_updates,1,0,"rt_neq_updates")
  call add_service(pst,MDL_CHECK_PART_EMISSION,    s_check_part_emission,0,0,"check_part_emission")
  call add_service(pst,MDL_INIT_CR,                s_init_cr,0,0,"init_cr")
  call add_service(pst,MDL_CR_UPLOAD_FINE,         s_cr_upload_fine,1,0,"cr_upload_fine")
  call add_service(pst,MDL_CR_INPUT_CONDINIT,      s_cr_input_condinit,1,0,"cr_input_condinit")
  call add_service(pst,MDL_OUTPUT_CR,              s_output_cr,flen,0,"output_cr")
  call add_service(pst,MDL_CR_GODUNOV_FINE,        s_cr_godunov_fine,1,0,"cr_godunov_fine")
  call add_service(pst,MDL_CR_SOURCE_TERMS,        s_cr_source_terms,1,0,"cr_source_terms")
  call add_service(pst,MDL_SET_CRUNEW,             s_set_crunew,1,0,"set_crunew")
  call add_service(pst,MDL_SET_CRUOLD,             s_set_cruold,1,0,"set_cruold")
  call add_service(pst,MDL_CONSERVE_CR_FLUX,       s_conserve_cr_flux,1,0,"conserve_cr_flux")
  call add_service(pst,MDL_CR_UPDATES,             s_cr_updates,1,0,"cr_updates")
  call add_service(pst,MDL_BROADCAST_CR_C,         s_broadcast_cr_c,24,0,"broadcast_cr_c")
#if defined(_CUDA) || defined(_METAL)
  call add_service(pst,MDL_SET_GRID_DEVICE,        s_set_grid_device,0,0,"set_grid_device")
  call add_service(pst,MDL_TRANSFER_GRID_HOST,     s_transfer_grid_host,0,0,"transfer_grid_host")
#endif
  call add_service(pst,MDL_INIT_TURB,              s_init_turb,1,0,"init_turb")
  call add_service(pst,MDL_UPDATE_TURB,            s_update_turb,1,0,"update_turb")
  call add_service(pst,MDL_DRIVE_TURB,             s_drive_turb,1,0,"drive_turb")
  call add_service(pst,MDL_TURB_HYDRO,             s_turb_hydro,1,0,"turb_hydro")
end function worker_init
!##############################################################
!##############################################################
!##############################################################
!##############################################################
end subroutine mdl_init
!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine mdl_wait(pst)
  use ramses_commons, only: pst_t
  use call_back, only: ramses_function
  use mdl_module
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_F_PROCPOINTER
#ifndef WITHOUTMPI
  use mpi
#endif
  implicit none
#ifndef WITHOUTMPI
  integer::info
#endif
  type(pst_t)::pst

  procedure(ramses_function),pointer::mdl_function

#ifndef WITHOUTMPI

  logical::stop_order_received,order_received
  integer::order_id,order_tag=101,output_tag=203,output_id
  integer,dimension(MPI_STATUS_SIZE)::order_status,output_status
  integer::input_size
  integer::output_size,source_cpu,function_id
  integer,dimension(:),allocatable::input_array,output_array
  integer,dimension(1)::dummy
  integer,dimension(1:32)::header

  associate(s=>pst%s,mdl=>pst%s%mdl)

  ! Post the first RECV for a launch order
  call MPI_IRECV(mdl%mpi_input_buffer,mdl%MDL_INPUT_MAXSIZE+32,MPI_INTEGER,MPI_ANY_SOURCE,order_tag,MPI_COMM_WORLD,order_id,info)

  stop_order_received=.false.
  do while(.NOT. stop_order_received)

     call MPI_Test(order_id,order_received,order_status,info)

     if(order_received)then

        ! Execute call-back functions
        header=mdl%mpi_input_buffer(1:32)
        function_id=header(1)
        if(function_id==0)stop_order_received=.true.
        ! Get source cpu
        source_cpu=order_status(MPI_SOURCE)

        ! Allocate input and output arrays
        input_size=header(2)
        output_size=header(3)

        allocate(input_array(1:input_size))
        input_array(1:input_size)=mdl%mpi_input_buffer(33:32+input_size)

        allocate(output_array(1:output_size))
        output_array=0

        ! Launch the corresponding call-back function
        CALL C_F_PROCPOINTER (mdl%callback(function_id), mdl_function)
        call mdl_function(pst,input_array,input_size,output_array,output_size)

        ! Deallocate input array
        deallocate(input_array)

        ! Always send the output back to the source cpu (even if not allocated = handshake)
        if(output_size>0)then
           call MPI_ISEND(output_array,output_size,MPI_INTEGER,source_cpu,output_tag,MPI_COMM_WORLD,output_id,info)
        else
           dummy(1)=1
           call MPI_ISEND(dummy,1,MPI_INTEGER,source_cpu,output_tag,MPI_COMM_WORLD,output_id,info)
        endif
        call MPI_WAIT(output_id,output_status,info)

        ! Deallocate output array
        deallocate(output_array)

        ! Post a new RECV for the next launch order
        if(.NOT. stop_order_received)then
           call MPI_IRECV(mdl%mpi_input_buffer,mdl%MDL_INPUT_MAXSIZE+32,MPI_INTEGER,MPI_ANY_SOURCE,order_tag,MPI_COMM_WORLD,order_id,info)
        endif

     endif
  end do

  end associate

#endif

end subroutine mdl_wait
!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine init_cache(mdl)
  use mdl_module
  use cache_commons
#ifndef WITHOUTMPI
  use mpi
#endif
  implicit none
  type(mdl_t)::mdl

  integer::ncpu
#ifndef WITHOUTMPI
  type(msg_large_realdp)::dummy_large_realdp
  integer::info,ibuf
#endif

  ncpu=mdl_threads(mdl)

#ifndef WITHOUTMPI

  ! Separate communicator for the barrier closing each cache
  call MPI_COMM_DUP(MPI_COMM_WORLD,mdl%close_comm,info)

  ! Allocate all communication and cache-related variables
  allocate(mdl%reply_id(1:ncpu))

  ! Compute largest possible message size
  mdl%size_request_array=1+ndim
  mdl%size_msg_array=storage_size(dummy_large_realdp)/32 ! Largest message size
  mdl%size_flush_array=1+(1+ndim+mdl%size_msg_array)*nflushmax
  mdl%size_fetch_array=2+(1+ndim+mdl%size_msg_array)*ntilemax

  ! Allocate large enough message communication buffers
  allocate(mdl%recv_request_array(1:mdl%size_request_array))
  allocate(mdl%send_request_array(1:mdl%size_request_array))
  allocate(mdl%recv_fetch_array(1:mdl%size_fetch_array))
  allocate(mdl%recv_flush_array(1:mdl%size_flush_array))

  allocate(mdl%cpu2buf_fetch(1:ncpu))
  allocate(mdl%cpu2buf_flush(1:ncpu))
  allocate(mdl%send_fetch(1:ncpu))
  allocate(mdl%send_flush(1:ncpu))

  mdl%nbuffer_fetch=MIN(ncpu,nbuffermax)
  mdl%nbuffer_flush=MIN(ncpu,nbuffermax)
  do ibuf=1,mdl%nbuffer_fetch
     allocate(mdl%send_fetch(ibuf)%array(mdl%size_fetch_array))
  end do
  do ibuf=1,mdl%nbuffer_flush
     allocate(mdl%send_flush(ibuf)%array(mdl%size_flush_array))
  end do

  mdl%ibuffer_fetch=0
  mdl%ibuffer_flush=0
  mdl%cpu2buf_fetch=0
  mdl%cpu2buf_flush=0

#endif

end subroutine init_cache
!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine kill_cache(mdl)
  use mdl_module
  use cache_commons
  implicit none
  type(mdl_t)::mdl

#ifndef WITHOUTMPI

  integer::ibuf

  do ibuf=1,mdl%nbuffer_fetch
     deallocate(mdl%send_fetch(ibuf)%array)
  end do
  do ibuf=1,mdl%nbuffer_flush
     deallocate(mdl%send_flush(ibuf)%array)
  end do

  deallocate(mdl%cpu2buf_fetch)
  deallocate(mdl%cpu2buf_flush)
  deallocate(mdl%send_fetch)
  deallocate(mdl%send_flush)

  deallocate(mdl%recv_request_array)
  deallocate(mdl%send_request_array)
  deallocate(mdl%recv_fetch_array)
  deallocate(mdl%recv_flush_array)

  deallocate(mdl%reply_id)

#endif

end subroutine kill_cache
!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine init_cache_clump(mdl)
  use mdl_module
  use cache_commons
  implicit none
  type(mdl_t)::mdl

  integer::ncpu
#ifndef WITHOUTMPI
  integer::ibuf
  type(msg_unbind_clump)::dummy_large_clump
#endif

  ncpu=mdl_threads(mdl)

#ifndef WITHOUTMPI

  ! Allocate all communication and cache-related variables
  allocate(mdl%reply_id_clump(1:ncpu))

  ! Compute largest possible message size
  mdl%size_request_array_clump=2
  mdl%size_msg_array_clump=storage_size(dummy_large_clump)/32 ! Largest message size
  mdl%size_flush_array_clump=1+(2+mdl%size_msg_array_clump)*nflushmax
  mdl%size_fetch_array_clump=2+(2+mdl%size_msg_array_clump)*ntilemax

  ! Allocate large enough message communication buffers
  allocate(mdl%recv_request_array_clump(1:mdl%size_request_array_clump))
  allocate(mdl%send_request_array_clump(1:mdl%size_request_array_clump))
  allocate(mdl%recv_fetch_array_clump(1:mdl%size_fetch_array_clump))
  allocate(mdl%recv_flush_array_clump(1:mdl%size_flush_array_clump))

  allocate(mdl%cpu2buf_fetch_clump(1:ncpu))
  allocate(mdl%cpu2buf_flush_clump(1:ncpu))
  allocate(mdl%send_fetch_clump(1:ncpu))
  allocate(mdl%send_flush_clump(1:ncpu))

  mdl%nbuffer_fetch_clump=MIN(ncpu,nbuffermax)
  mdl%nbuffer_flush_clump=MIN(ncpu,nbuffermax)
  do ibuf=1,mdl%nbuffer_fetch_clump
     allocate(mdl%send_fetch_clump(ibuf)%array(mdl%size_fetch_array_clump))
  end do
  do ibuf=1,mdl%nbuffer_flush_clump
     allocate(mdl%send_flush_clump(ibuf)%array(mdl%size_flush_array_clump))
  end do

  mdl%ibuffer_fetch_clump=0
  mdl%ibuffer_flush_clump=0
  mdl%cpu2buf_fetch_clump=0
  mdl%cpu2buf_flush_clump=0

#endif

end subroutine init_cache_clump
!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine kill_cache_clump(mdl)
  use mdl_module
  use cache_commons
  implicit none
  type(mdl_t)::mdl

#ifndef WITHOUTMPI

  integer::ibuf

  do ibuf=1,mdl%nbuffer_fetch_clump
     deallocate(mdl%send_fetch_clump(ibuf)%array)
  end do
  do ibuf=1,mdl%nbuffer_flush_clump
     deallocate(mdl%send_flush_clump(ibuf)%array)
  end do

  deallocate(mdl%cpu2buf_fetch_clump)
  deallocate(mdl%cpu2buf_flush_clump)
  deallocate(mdl%send_fetch_clump)
  deallocate(mdl%send_flush_clump)

  deallocate(mdl%recv_request_array_clump)
  deallocate(mdl%send_request_array_clump)
  deallocate(mdl%recv_fetch_array_clump)
  deallocate(mdl%recv_flush_array_clump)

  deallocate(mdl%reply_id_clump)

#endif

end subroutine kill_cache_clump
!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine check_mail(mdl,comm_id)
  use mdl_module
  use amr_parameters, only: ndim, nhilbert, twotondim
  use amr_commons, only: mesh_t
  use clfind_commons, only: clump_t
  use cache, only: cache_oct, get_tile
  use cache_commons
  use hilbert
  use hash
#ifndef WITHOUTMPI
  use mpi
#endif
  implicit none
  type(mdl_t)::mdl
  integer::comm_id
  !
  ! This routine checks for incoming messages.
  ! It can be a cache request, and the routine
  ! assembles a fetch message and sends it back.
  ! It can be a flush message, and the routine
  ! unpacks it and combine it in the local memory.
  !
#ifndef WITHOUTMPI
  integer::i,info,iskip
  integer::grid_cpu,peak_cpu,ilevel,itile,ntile_reply,nflush,ibuf
  integer::buffer_size_fetch_array,buffer_size_msg_array
  integer::buffer_size_fetch_array_clump,buffer_size_msg_array_clump
  logical::comm_completed,request_received,flush_received=.false.
  integer,dimension(MPI_STATUS_SIZE)::reply_status,request_status,flush_status,comm_status
  integer,dimension(MPI_STATUS_SIZE)::reply_status_clump,request_status_clump,flush_status_clump
  integer(kind=8), dimension(1:nhilbert)::hk
  integer(kind=8), dimension(1:ndim)::ix
  integer(kind=8), dimension(0:ndim)::hash_key,hash_child
  integer(kind=8)::global_peak_id
  integer::local_peak_id
  integer::child
  type(cache_oct),dimension(1:ntilemax)::tile
  type(msg_large_realdp)::dummy_large_realdp
  type(msg_unbind_clump)::dummy_large_clump
  logical::child_exist

  associate(m=>mdl%m,c=>mdl%c)

  comm_completed=.false.
  do while (.not. comm_completed)

     ! USE A NESTED DO WHILE LOOP FOR THE FOLLOWING TESTS

     if(mdl%cache_opened)then
        !===========================
        ! Check for incoming request
        !===========================
        request_received=.true.
        do while(request_received)
           call MPI_TEST(mdl%request_id,request_received,request_status,info)
           if(request_received)then

              ! Assemble a reply and send it back
              ilevel=mdl%recv_request_array(1)
              hash_key(0)=ilevel
              hash_key(1:ndim)=mdl%recv_request_array(2:ndim+1)
              child=hash_getp(m%grid_dict,hash_key)
              grid_cpu=request_status(MPI_SOURCE)+1

              ! Identify the corresponding communication buffer
              ibuf=mdl%cpu2buf_fetch(grid_cpu)

              ! If none is available, get the next free one
              if(ibuf==0)then
                 mdl%ibuffer_fetch=mdl%ibuffer_fetch+1
                 ! If there is no communication buffer left, allocate a new one
                 if(mdl%ibuffer_fetch>mdl%nbuffer_fetch)then
                    mdl%nbuffer_fetch=mdl%nbuffer_fetch+1
                    buffer_size_msg_array=storage_size(dummy_large_realdp)/32 ! Largest message size
                    buffer_size_fetch_array=2+(1+ndim+buffer_size_msg_array)*ntilemax
                    allocate(mdl%send_fetch(mdl%nbuffer_fetch)%array(1:buffer_size_fetch_array))
                 endif
                 mdl%cpu2buf_fetch(grid_cpu)=mdl%ibuffer_fetch
                 ibuf=mdl%ibuffer_fetch
              endif

              child_exist=.true.
              child_exist=child_exist.and.(child>0)
              child_exist=child_exist.and.(child<=m%ngridmax)

              ! If grid does not exist, send a null reply
              if(.not.child_exist)then

                 ! Store type corresponding to a null reply
                 iskip=1
                 mdl%send_fetch(ibuf)%array(iskip)=-1

                 ! Otherwise, assemble a proper reply with a complete tile
              else
                 iskip=1
                 ! Record the location of where we want the keys to be stored, then ask for a tile
                 call get_tile(m,child,tile,ntile_reply)

                 ! Store type of reply and number of entries
                 mdl%send_fetch(ibuf)%array(iskip)=1
                 iskip=iskip+1
                 mdl%send_fetch(ibuf)%array(iskip)=ntile_reply
                 iskip=iskip+1

                 ! Store data, depending on reply type
                 do i=1,ntile_reply
                    mdl%send_fetch(ibuf)%array(iskip:iskip+ndim)=int(tile(i)%key(0:ndim),kind=4)
                    iskip=iskip+1+ndim ! Skip over the key already present
                    call pack_fetch%proc(m,tile(i)%igrid,mdl%size_msg_array,mdl%send_fetch(ibuf)%array(iskip:iskip+mdl%size_msg_array-1))
                    iskip=iskip+mdl%size_msg_array
                 end do
              endif

              ! Wait for the old SEND to free memory in corresponding MPI buffer
              call MPI_WAIT(mdl%reply_id(grid_cpu),reply_status,info)

              ! Send back the reply
              iskip=1
              call MPI_ISEND(mdl%send_fetch(ibuf)%array(iskip),mdl%size_fetch_array,MPI_INTEGER,grid_cpu-1,msg_tag,MPI_COMM_WORLD,mdl%reply_id(grid_cpu),info)

              !=================================
              ! Post a new RECV for request
              !=================================
              call MPI_IRECV(mdl%recv_request_array,mdl%size_request_array,MPI_INTEGER,MPI_ANY_SOURCE,request_tag,MPI_COMM_WORLD,mdl%request_id,info)

           endif
        end do

        !=========================
        ! Check for incoming flush
        !=========================
        flush_received=.true.
        do while(flush_received)
           call MPI_TEST(mdl%flush_id,flush_received,flush_status,info)
           if(flush_received)then

              ! Combine received data to local memory only if grid exists
              if(mdl%combiner_rule.eq.COMBINER_EXIST)then
                 iskip=1
                 nflush=mdl%recv_flush_array(iskip)
                 iskip=iskip+1

                 do i=1,nflush
                    ilevel=mdl%recv_flush_array(iskip)
                    hash_child(0)=ilevel
                    hash_child(1:ndim)=mdl%recv_flush_array(iskip+1:iskip+ndim)
                    iskip=iskip+ndim+1
                    ! Get grid from hash table
                    child=hash_getp(m%grid_dict,hash_child)
                    if(child>0)then
                       call unpack_flush%proc(m,child,mdl%size_msg_array,mdl%recv_flush_array(iskip:iskip+mdl%size_msg_array-1),hash_child)
                    endif

                    iskip=iskip+mdl%size_msg_array

                 end do

              endif

              ! Combine received data to local memory only if grid does not exist
              if(mdl%combiner_rule.eq.COMBINER_CREATE)then
                 iskip=1
                 nflush=mdl%recv_flush_array(iskip)
                 iskip=iskip+1

                 do i=1,nflush
                    ilevel=mdl%recv_flush_array(iskip)
                    hash_child(0)=ilevel
                    hash_child(1:ndim)=mdl%recv_flush_array(iskip+1:iskip+ndim)
                    iskip=iskip+ndim+1

                    ! Create new grid if grid does not exist
                    if(hash_getp(m%grid_dict,hash_child)<=0)then

                       ! Compute Hilbert keys of new octs
                       ix(1:ndim)=hash_child(1:ndim)
                       hk(1:nhilbert)=hilbert_key(ix,ilevel-1)

                       ! Set grid index to a virtual grid in local main memory
                       child=m%ifree

                       ! Go to next main memory free line
                       m%ifree=m%ifree+1
                       if(m%ifree.GT.m%ngridmax)then
                          write(*,*)'No more free memory'
                          if(m%multigrid)then
                             write(*,*)'in multigrid'
                             write(*,*)'Increase ngridmax_mg'
                          else
                             write(*,*)'Increase ngridmax'
                          endif
                          call mdl_abort(mdl)
                       endif
                       m%grid(child)%hkey(1:nhilbert)=hk(1:nhilbert)
                       m%flag1(1:twotondim,child)=0
                       m%flag2(1:twotondim,child)=0

                       ! Insert new grid in hash table
                       call hash_setp(m%grid_dict,hash_child,child)

                       ! Unpack message content
                       call unpack_flush%proc(m,child,mdl%size_msg_array,mdl%recv_flush_array(iskip:iskip+mdl%size_msg_array-1),hash_child)

                    endif

                    iskip=iskip+mdl%size_msg_array

                 end do

              endif

              !=================================
              ! Post a new RECV for flush
              !=================================
              call MPI_IRECV(mdl%recv_flush_array,mdl%size_flush_array,MPI_INTEGER,MPI_ANY_SOURCE,flush_tag,MPI_COMM_WORLD,mdl%flush_id,info)

           endif
        end do
     endif

     if(mdl%cache_opened_clump)then
        !=================================
        ! Check for incoming clump request
        !=================================
        request_received=.true.
        do while(request_received)
           call MPI_TEST(mdl%request_id_clump,request_received,request_status_clump,info)
           if(request_received)then

              ! Assemble a reply and send it back
              global_peak_id=transfer(mdl%recv_request_array_clump(1:2),global_peak_id)
              local_peak_id=int(global_peak_id-c%npeak_cum(mdl_self(mdl)-1),kind=4)
              peak_cpu=request_status_clump(MPI_SOURCE)+1

              ! Identify the corresponding communication buffer
              ibuf=mdl%cpu2buf_fetch_clump(peak_cpu)

              ! If none is available, get the next free one or allocate a new one
              if(ibuf==0)then
                 mdl%ibuffer_fetch_clump=mdl%ibuffer_fetch_clump+1
                 if(mdl%ibuffer_fetch_clump>mdl%nbuffer_fetch_clump)then
                    mdl%nbuffer_fetch_clump=mdl%nbuffer_fetch_clump+1
                    buffer_size_msg_array_clump=storage_size(dummy_large_clump)/32 ! Largest message size
                    buffer_size_fetch_array_clump=2+(2+buffer_size_msg_array_clump)*ntilemax
                    allocate(mdl%send_fetch_clump(mdl%nbuffer_fetch_clump)%array(1:buffer_size_fetch_array_clump))
                 endif
                 mdl%cpu2buf_fetch_clump(peak_cpu)=mdl%ibuffer_fetch_clump
                 ibuf=mdl%ibuffer_fetch_clump
              endif

              ! Assemble a proper reply with a complete tile
              iskip=1
              itile=(local_peak_id-1)/ntilemax
              ntile_reply=MIN(c%npeak-itile*ntilemax,ntilemax)

              ! Store type of reply and number of entries
              mdl%send_fetch_clump(ibuf)%array(iskip)=1
              iskip=iskip+1
              mdl%send_fetch_clump(ibuf)%array(iskip)=ntile_reply
              iskip=iskip+1

              ! Store data, depending on reply type
              do i=1,ntile_reply
                 local_peak_id=itile*ntilemax+i
                 global_peak_id=c%npeak_cum(mdl_self(mdl)-1)+local_peak_id
                 mdl%send_fetch_clump(ibuf)%array(iskip:iskip+1)=transfer(global_peak_id,local_peak_id,2)
                 iskip=iskip+2
                 call pack_fetch_clump%proc(c,local_peak_id,mdl%size_msg_array_clump,mdl%send_fetch_clump(ibuf)%array(iskip:iskip+mdl%size_msg_array_clump-1))
                 iskip=iskip+mdl%size_msg_array_clump
              end do

              ! Wait for the old SEND to free memory in corresponding MPI buffer
              call MPI_WAIT(mdl%reply_id_clump(peak_cpu),reply_status_clump,info)

              ! Send back the reply
              iskip=1
              call MPI_ISEND(mdl%send_fetch_clump(ibuf)%array(iskip),mdl%size_fetch_array_clump,MPI_INTEGER,peak_cpu-1,msg_tag_clump,MPI_COMM_WORLD,mdl%reply_id_clump(peak_cpu),info)

              !=================================
              ! Post a new RECV for request
              !=================================
              call MPI_IRECV(mdl%recv_request_array_clump,mdl%size_request_array_clump,MPI_INTEGER,MPI_ANY_SOURCE,request_tag_clump,MPI_COMM_WORLD,mdl%request_id_clump,info)

           endif
        end do

        !===============================
        ! Check for incoming clump flush
        !===============================
        flush_received=.true.
        do while(flush_received)
           call MPI_TEST(mdl%flush_id_clump,flush_received,flush_status_clump,info)
           if(flush_received)then

              ! Combine received data to local memory
              iskip=1
              nflush=mdl%recv_flush_array_clump(iskip)
              iskip=iskip+1
              do i=1,nflush
                 global_peak_id=transfer(mdl%recv_flush_array_clump(iskip:iskip+1),global_peak_id)
                 iskip=iskip+2
                 local_peak_id=int(global_peak_id-c%npeak_cum(mdl_self(mdl)-1),kind=4)
                 call unpack_flush_clump%proc(c,local_peak_id,mdl%size_msg_array_clump,mdl%recv_flush_array_clump(iskip:iskip+mdl%size_msg_array_clump-1))
                 iskip=iskip+mdl%size_msg_array_clump
              end do

              !=================================
              ! Post a new RECV for flush
              !=================================
              call MPI_IRECV(mdl%recv_flush_array_clump,mdl%size_flush_array_clump,MPI_INTEGER,MPI_ANY_SOURCE,flush_tag_clump,MPI_COMM_WORLD,mdl%flush_id_clump,info)

           endif
        end do
     endif

     !=================================
     ! Check for input comm. completion
     !=================================
     if(comm_id==MPI_REQUEST_NULL)then
        comm_completed=.true.
     else
        call MPI_TEST(comm_id,comm_completed,comm_status,info)
     endif
  end do

  end associate

#endif
end subroutine check_mail
!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine destage(mdl,igrid)
  use amr_parameters, only: ndim
  use mdl_module
  use cache_commons
  use hash
#ifndef WITHOUTMPI
  use mpi
#endif
  implicit none
  type(mdl_t)::mdl
  integer::igrid
  !
  ! This routine frees the cache memory.
  ! It assembles flush messages, and when the message
  ! buffer is full, it sends it to the target CPU.
  !
  integer(kind=8),dimension(0:ndim)::hash_key

#ifndef WITHOUTMPI
  integer::info,icache,iflush,grid_cpu,ibuf
  integer::send_flush_id,iskip,nflush
  integer::buffer_size_flush_array,buffer_size_msg_array
  type(msg_large_realdp)::dummy_large_realdp
#endif

  associate(m=>mdl%m)

  hash_key(0)=m%grid(igrid)%lev
  hash_key(1:ndim)=m%grid(igrid)%ckey(1:ndim)

  if(hash_getp(m%grid_dict,hash_key)<=0)then
     write(*,*)'PE ',mdl_self(mdl),' trying to free non existing grid'
     stop
  endif

  call hash_free(m%grid_dict,hash_key)

#ifndef WITHOUTMPI

  ! Check if the destage requires a flush
  icache=igrid-m%ngridmax

  if(m%dirty(icache))then
     grid_cpu=m%parent_cpu(icache)
     m%dirty(icache)=.false.

     ! Identify the corresponding communication buffer
     ibuf=mdl%cpu2buf_flush(grid_cpu)

     ! If none is available, get the next free one
     if(ibuf==0)then
        mdl%ibuffer_flush=mdl%ibuffer_flush+1
        ! If there is no communication buffer left, allocate a new one
        if(mdl%ibuffer_flush>mdl%nbuffer_flush)then
           mdl%nbuffer_flush=mdl%nbuffer_flush+1
           buffer_size_msg_array=storage_size(dummy_large_realdp)/32 ! Largest message size
           buffer_size_flush_array=1+(1+ndim+buffer_size_msg_array)*nflushmax
           allocate(mdl%send_flush(mdl%nbuffer_flush)%array(1:buffer_size_flush_array))
           mdl%send_flush(mdl%nbuffer_flush)%array(1)=0
        endif
        mdl%cpu2buf_flush(grid_cpu)=mdl%ibuffer_flush
        ibuf=mdl%ibuffer_flush
     endif

     ! Filling the flush buffer
     iskip=1
     nflush=mdl%send_flush(ibuf)%array(iskip)

     ! If buffer full, send it to remote CPU.
     if(nflush==nflushmax)then
        ! Post send
        call MPI_ISSEND(mdl%send_flush(ibuf)%array(iskip),mdl%size_flush_array,MPI_INTEGER,grid_cpu-1,flush_tag,MPI_COMM_WORLD,send_flush_id,info)
        ! While waiting for completion, check on incoming messages and perform actions
        call check_mail(mdl,send_flush_id)
        ! Reset counter
        mdl%send_flush(ibuf)%array(iskip)=0
     endif

     ! Increment counter
     mdl%send_flush(ibuf)%array(iskip)=mdl%send_flush(ibuf)%array(iskip)+1

     ! Skip to the last available position
     iflush=mdl%send_flush(ibuf)%array(iskip)
     iskip=iskip+(1+ndim+mdl%size_msg_array)*(iflush-1)+1

     ! Pack message header
     mdl%send_flush(ibuf)%array(iskip)=m%grid(igrid)%lev
     mdl%send_flush(ibuf)%array(iskip+1:iskip+ndim)=m%grid(igrid)%ckey(1:ndim)
     iskip=iskip+ndim+1

     ! Pack message content
     call pack_flush%proc(m,igrid,mdl%size_msg_array,mdl%send_flush(ibuf)%array(iskip:iskip+mdl%size_msg_array-1))

  endif
#endif

  end associate

end subroutine destage
!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine destage_clump(mdl,local_peak_id)
  use amr_parameters, only: ndim
  use mdl_module
  use cache_commons
  use hash
#ifndef WITHOUTMPI
  use mpi
#endif
  implicit none
  type(mdl_t)::mdl
  integer::local_peak_id
  !
  ! This routine frees the clump cache memory.
  ! It assembles flush messages, and when the message
  ! buffer is full, it sends it to the target CPU.
  !
  integer::icache
  integer(kind=8)::global_peak_id

#ifndef WITHOUTMPI
  integer::info,iflush,peak_cpu,ibuf
  integer::send_flush_id_clump,iskip,nflush
  integer::buffer_size_flush_array_clump,buffer_size_msg_array_clump
  type(msg_unbind_clump)::dummy_large_clump
#endif

  associate(c=>mdl%c)

  ! Free hash table at global peak position
  icache = local_peak_id-c%npeak
  global_peak_id = c%gid(icache)

  if(hash_getp_simple(c%peak_dict,global_peak_id)==0)then
     write(*,*)'PE ',mdl_self(mdl),' trying to free non existing peak'
     stop
  endif

  call hash_free_simple(c%peak_dict,global_peak_id)

#ifndef WITHOUTMPI

  ! Check if the destage requires a flush
  if(c%dirty(icache))then
     peak_cpu=c%parent_cpu(icache)
     c%dirty(icache)=.false.

     ! Identify the corresponding communication buffer
     ibuf=mdl%cpu2buf_flush_clump(peak_cpu)

     ! If none is available, get the next free one
     if(ibuf==0)then
        mdl%ibuffer_flush_clump=mdl%ibuffer_flush_clump+1
        ! If there is no communication buffer left, allocate a new one
        if(mdl%ibuffer_flush_clump>mdl%nbuffer_flush_clump)then
           mdl%nbuffer_flush_clump=mdl%nbuffer_flush_clump+1
           buffer_size_msg_array_clump=storage_size(dummy_large_clump)/32 ! Largest message size
           buffer_size_flush_array_clump=1+(2+buffer_size_msg_array_clump)*nflushmax
           allocate(mdl%send_flush_clump(mdl%nbuffer_flush_clump)%array(1:buffer_size_flush_array_clump))
           mdl%send_flush_clump(mdl%nbuffer_flush_clump)%array(1)=0
        endif
        mdl%cpu2buf_flush_clump(peak_cpu)=mdl%ibuffer_flush_clump
        ibuf=mdl%ibuffer_flush_clump
     endif

     ! Filling the flush buffer
     iskip=1
     nflush=mdl%send_flush_clump(ibuf)%array(iskip)

     ! If buffer full, send it to remote CPU.
     if(nflush==nflushmax)then
        ! Post send
        call MPI_ISSEND(mdl%send_flush_clump(ibuf)%array(iskip),mdl%size_flush_array_clump,MPI_INTEGER,peak_cpu-1,flush_tag_clump,MPI_COMM_WORLD,send_flush_id_clump,info)
        ! While waiting for completion, check on incoming messages and perform actions
        call check_mail(mdl,send_flush_id_clump)
        ! Reset counter
        mdl%send_flush_clump(ibuf)%array(iskip)=0
     endif

     ! Increment counter
     mdl%send_flush_clump(ibuf)%array(iskip)=mdl%send_flush_clump(ibuf)%array(iskip)+1

     ! Skip to the last available position
     iflush=mdl%send_flush_clump(ibuf)%array(iskip)
     iskip=iskip+(2+mdl%size_msg_array_clump)*(iflush-1)+1

     ! Pack message header
     mdl%send_flush_clump(ibuf)%array(iskip:iskip+1)=transfer(global_peak_id,local_peak_id,2)
     iskip=iskip+2

     ! Pack message content
     call pack_flush_clump%proc(c,local_peak_id,mdl%size_msg_array_clump,mdl%send_flush_clump(ibuf)%array(iskip:iskip+mdl%size_msg_array_clump-1))

  endif
#endif

  end associate

end subroutine destage_clump
!##############################################################
!##############################################################
!##############################################################
!##############################################################
