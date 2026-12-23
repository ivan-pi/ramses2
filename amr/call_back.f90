module call_back

  abstract interface
     ! Interface shared by all the services launched by mdl_wait.
     ! The input and output messages are arrays of input_size and
     ! output_size integers.
     recursive subroutine ramses_function(pst,input,input_size,output,output_size)
       use ramses_commons, only: pst_t
       type(pst_t)::pst
       integer,VALUE::input_size
       integer::output_size
       integer,dimension(1:input_size)::input
       integer,dimension(1:output_size)::output
     end subroutine ramses_function
  end interface

  type call_back_f
     procedure(ramses_function),pointer,nopass::proc
  end type call_back_f

  abstract interface
     subroutine halo_function(m,ilevel)
       use amr_commons, only: mesh_t
       type(mesh_t)::m
       integer::ilevel
     end subroutine halo_function
  end interface

  interface

     subroutine cache_function(m,igrid,msg_size,msg_array)
       use amr_commons, only: mesh_t
       type(mesh_t)::m
       integer::igrid
       integer::msg_size
       integer,dimension(1:msg_size),optional::msg_array
     end subroutine cache_function
     subroutine cache_function_init(m,igrid,hash_key)
       use amr_commons, only: mesh_t
       use amr_parameters, only: ndim
       type(mesh_t)::m
       integer::igrid
       integer(kind=8),dimension(0:ndim)::hash_key
     end subroutine cache_function_init
     subroutine cache_function_unpack(m,igrid,msg_size,msg_array,hash_key)
       use amr_commons, only: mesh_t
       use amr_parameters, only: ndim
       type(mesh_t)::m
       integer::igrid
       integer::msg_size
       integer,dimension(1:msg_size),optional::msg_array
       integer(kind=8),dimension(0:ndim)::hash_key
     end subroutine cache_function_unpack

     subroutine cache_function_bound(r,g,m,igrid,igrid_ref,ibound)
       use amr_commons, only: run_t, global_t, mesh_t
       type(run_t)::r
       type(global_t)::g
       type(mesh_t)::m
       integer::igrid, igrid_ref
       integer::ibound
     end subroutine cache_function_bound

     subroutine cache_function_clump(c,local_peak_id,msg_size,msg_array)
       use clfind_commons, only: clump_t
       type(clump_t)::c
       integer::local_peak_id
       integer::msg_size
       integer,dimension(1:msg_size),optional::msg_array
     end subroutine cache_function_clump
     subroutine cache_function_init_clump(c,local_peak_id)
       use clfind_commons, only: clump_t
       type(clump_t)::c
       integer::local_peak_id
     end subroutine cache_function_init_clump
     subroutine cache_function_unpack_clump(c,local_peak_id,msg_size,msg_array)
       use clfind_commons, only: clump_t
       type(clump_t)::c
       integer::local_peak_id
       integer::msg_size
       integer,dimension(1:msg_size),optional::msg_array
     end subroutine cache_function_unpack_clump

  end interface

  type cache_f
     procedure(cache_function),pointer,nopass::proc
  end type cache_f
  type cache_init_f
     procedure(cache_function_init),pointer,nopass::proc
  end type cache_init_f
  type cache_unpack_f
     procedure(cache_function_unpack),pointer,nopass::proc
  end type cache_unpack_f
  type cache_bound_f
     procedure(cache_function_bound),pointer,nopass::proc
  end type cache_bound_f
  type cache_f_clump
     procedure(cache_function_clump),pointer,nopass::proc
  end type cache_f_clump
  type cache_init_f_clump
     procedure(cache_function_init_clump),pointer,nopass::proc
  end type cache_init_f_clump
  type cache_unpack_f_clump
     procedure(cache_function_unpack_clump),pointer,nopass::proc
  end type cache_unpack_f_clump

contains
  !##############################################################
  !##############################################################
  !##############################################################
  !##############################################################
  subroutine add_service(pst,sid,service,input_size,output_size,name)
    use, intrinsic :: iso_c_binding, only: c_funloc
    use ramses_commons, only: pst_t
    use mdl_module, only: mdl_add_service
    ! Register a service. The compiler checks here that the service has
    ! the interface that mdl_wait uses to call it.
    type(pst_t),target::pst
    integer::sid
    procedure(ramses_function)::service
    integer::input_size,output_size ! NOTE: size in units of integer
    character(len=*)::name
    call mdl_add_service(pst%s%mdl,sid,pst,c_funloc(service),input_size,output_size,name)
  end subroutine add_service

end module call_back
