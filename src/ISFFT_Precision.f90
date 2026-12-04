!------------------------------------------------------------------------------
! ISFFT_Precision
! Fortran integer and real kinds with matching MPI element types.
!------------------------------------------------------------------------------
module ISFFT_Precision
   use, intrinsic :: iso_fortran_env, only: real32, real64
   use mpi, only: MPI_REAL, MPI_DOUBLE_PRECISION, MPI_COMPLEX, MPI_DOUBLE_COMPLEX, MPI_INTEGER
   implicit none

   private
   public :: ISFFT_REAL_KIND, ISFFT_INT64_KIND, ISFFT_REFINEMENT_KIND, ISFFT_HAS_REFINEMENT
   public :: ISFFT_REAL_MPI_TYPE, ISFFT_COMPLEX_MPI_TYPE, ISFFT_INTEGER_MPI_TYPE

   ! Default: double precision (real64). Set to real32 for single precision.
   integer, parameter :: ISFFT_REAL_KIND = real64
   !! Recompute suspect eigenvalues with at least twice the working decimal precision.
   integer, parameter :: requested_refinement_kind = selected_real_kind( &
      2 * precision(0.0_ISFFT_REAL_KIND), 2 * range(0.0_ISFFT_REAL_KIND))
   logical, parameter :: ISFFT_HAS_REFINEMENT = requested_refinement_kind > 0
   integer, parameter :: ISFFT_REFINEMENT_KIND = merge(requested_refinement_kind, ISFFT_REAL_KIND, ISFFT_HAS_REFINEMENT)
   !! Wide counts and displacements use the matching MPI_INTEGER8 communication type.
   integer, parameter :: ISFFT_INT64_KIND = selected_int_kind(18)

   integer, parameter :: ISFFT_REAL_MPI_TYPE = merge(MPI_REAL, MPI_DOUBLE_PRECISION, ISFFT_REAL_KIND == real32)
   integer, parameter :: ISFFT_COMPLEX_MPI_TYPE = merge(MPI_COMPLEX, MPI_DOUBLE_COMPLEX, ISFFT_REAL_KIND == real32)
   integer, parameter :: ISFFT_INTEGER_MPI_TYPE = MPI_INTEGER

end module ISFFT_Precision
