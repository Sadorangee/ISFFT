!!---------------------------------------------------------------------------------------------------------
module CFD_solver_precision
   use, intrinsic :: iso_fortran_env, only: real32, real64
   use mpi
   implicit none
   private :: real32, real64

   ! Set ISFFT_REAL_KIND in ISFFT_Precision.f90 to match the external solver precision.
   integer, parameter :: CFD_solver_real_kind = real64
   integer, parameter :: CFD_solver_real_mpi_type = merge(MPI_REAL, MPI_DOUBLE_PRECISION, CFD_solver_real_kind == real32)
   integer, parameter :: CFD_solver_integer_mpi_type = MPI_INTEGER
end module CFD_solver_precision

!!------parameters used in the CFD toy solver---------------------------------------
module CFD_solver_constants
!!---------------------------------------------------------------------------------
   Use CFD_solver_precision
   implicit none
!!-------------------------------------------------------------------------
   real(kind=CFD_solver_real_kind),parameter:: TOL_matrix=1e-6_CFD_solver_real_kind;
!--------MPI-------------------
   integer,save:: my_id,npx,npy,npz,npx0,npy0,npz0, ID_XP1,ID_XM1,ID_YP1,ID_YM1,ID_ZP1,ID_ZM1, &
       CFD_solver_barrier_level,np_size
   integer,save::  i_offset(0:2048),j_offset(0:2048),k_offset(0:2048),i_nn(0:2048),j_nn(0:2048),k_nn(0:2048)

!--------------------------------
end module CFD_solver_constants

 !--------------------------------------------------------------------------------------------------------
 !--------------------------------------------------------------------------------------------------------
module  CFD_solver_parameters
   use CFD_solver_constants
   implicit none

! logic------------------------------------------------------------------------------------------
! integer parameters for geometry
   integer,save:: Decomposition, Scheme_type
   integer,save:: nx_global, ny_global, nz_global, nx, ny, nz, LAP
   integer,save:: Dimension, Boundary(3)

!!--------Repeated solver calls
   integer,save:: Istep
   integer,save:: Repeat_count
   real(kind=CFD_solver_real_kind),save:: rparameters(100,10)
   integer,save:: nparameters(100,10)

!-----------------------------------------------------------
! Coordinate parameters
   real(kind=CFD_solver_real_kind),save:: SLx,SLy,SLz,hx,hy,hz

end module  CFD_solver_parameters
!!----------------------------------------------------------


