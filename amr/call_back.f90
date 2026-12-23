module call_back
  use mdl_module, only: service_t

  ! Interfaces of the services launched by mdl_wait. Each one has a
  ! service type below, which mdl_wait selects with SELECT TYPE.
  ! Services with other argument types need a wrapper (services.f90).
  ! input_size and output_size are in units of integer.
  abstract interface
     recursive subroutine sig_none(pst)
       use ramses_commons, only: pst_t
       type(pst_t)::pst
     end subroutine sig_none
     recursive subroutine sig_int(pst,input,input_size)
       use ramses_commons, only: pst_t
       type(pst_t)::pst
       integer,VALUE::input_size
       integer::input
     end subroutine sig_int
     recursive subroutine sig_msg(pst,input,input_size)
       use ramses_commons, only: pst_t
       type(pst_t)::pst
       integer,VALUE::input_size
       integer,dimension(1:input_size)::input
     end subroutine sig_msg
     recursive subroutine sig_int_int(pst,input,input_size,output,output_size)
       use ramses_commons, only: pst_t
       type(pst_t)::pst
       integer,VALUE::input_size
       integer::output_size
       integer::input
       integer::output
     end subroutine sig_int_int
     recursive subroutine sig_int_real(pst,input,input_size,output,output_size)
       use ramses_commons, only: pst_t
       type(pst_t)::pst
       integer,VALUE::input_size
       integer::output_size
       integer::input
       real(kind=8)::output
     end subroutine sig_int_real
     recursive subroutine sig_msg_msg(pst,input,input_size,output,output_size)
       use ramses_commons, only: pst_t
       type(pst_t)::pst
       integer,VALUE::input_size
       integer::output_size
       integer,dimension(1:input_size)::input
       integer,dimension(1:output_size)::output
     end subroutine sig_msg_msg
  end interface

  ! No message
  type, extends(service_t) :: service_none_t
     procedure(sig_none),pointer,nopass::f=>null()
  end type service_none_t
  ! Input: one integer
  type, extends(service_t) :: service_int_t
     procedure(sig_int),pointer,nopass::f=>null()
  end type service_int_t
  ! Input: integer array
  type, extends(service_t) :: service_msg_t
     procedure(sig_msg),pointer,nopass::f=>null()
  end type service_msg_t
  ! Input and output: one integer each
  type, extends(service_t) :: service_int_int_t
     procedure(sig_int_int),pointer,nopass::f=>null()
  end type service_int_int_t
  ! Input: one integer, output: one real
  type, extends(service_t) :: service_int_real_t
     procedure(sig_int_real),pointer,nopass::f=>null()
  end type service_int_real_t
  ! Input and output: integer arrays
  type, extends(service_t) :: service_msg_msg_t
     procedure(sig_msg_msg),pointer,nopass::f=>null()
  end type service_msg_msg_t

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

end module call_back
