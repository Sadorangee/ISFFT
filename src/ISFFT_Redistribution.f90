!------------------------------------------------------------------------------
! ISFFT_Redistribution
! Public redistribution and decomposition-activation entry points.
!------------------------------------------------------------------------------
module ISFFT_Redistribution
   use ISFFT_Precision, only: rk => ISFFT_REAL_KIND
   use ISFFT_Problem_State, only: internal_layout, original_layout, my_id
   use ISFFT_MPI_Part, only: ISFFT_part_change, Layout_Box
   use ISFFT_Communication, only: Redistribute_Field, Require_Redistribution_Initialization
   implicit none
   private
   public :: ISFFT_Activate_Internal_Layout, ISFFT_Activate_Original_Layout, ISFFT_Redistribution_Forward, &
      ISFFT_Redistribution_Inverse
   public :: ISFFT_Get_Redistribution_Layout

contains

   !------------------------------------------------------------------------------
   !! Public movement and layout-activation entry points
   !! Forward accepts the initialized caller layout; inverse accepts the internal layout.
   !! Every rank in ISFFT_Comm must call the same entry points in the same order.
   !! Supply contiguous source and destination arrays with no overlapping storage.
   !! Fixed-shape arrays and allocated allocatable arrays are both accepted.
   !! Source values are preserved; destination values are overwritten without reallocating it.
   !! Each array may store owned values only or include the configured halo width on every side.
   !! Only owned values are transferred; destination ghosts are zero-filled.
   !! Exchange halos before stencil operations. Each result updates the active local metadata.
   !------------------------------------------------------------------------------
   subroutine ISFFT_Redistribution_Forward(source, destination)
      real(kind=rk), intent(in), contiguous, target :: source(:, :, :)
      real(kind=rk), intent(out), contiguous, target :: destination(:, :, :)

      call Redistribute_Field(source, destination, .true.)
   end subroutine ! ISFFT_Redistribution_Forward

   subroutine ISFFT_Redistribution_Inverse(source, destination)
      real(kind=rk), intent(in), contiguous, target :: source(:, :, :)
      real(kind=rk), intent(out), contiguous, target :: destination(:, :, :)

      call Redistribute_Field(source, destination, .false.)
   end subroutine ! ISFFT_Redistribution_Inverse

   !! Owned sizes exclude halos; optional starts are one-based physical-axis indices.
   !! Query both initialized layouts without changing the active layout.
   subroutine ISFFT_Get_Redistribution_Layout(caller_size, internal_size, caller_start, internal_start)
      integer, intent(out) :: caller_size(3), internal_size(3)
      integer, intent(out), optional :: caller_start(3), internal_start(3)
      integer :: offset(3)

      call Require_Redistribution_Initialization()
      call Layout_Box(original_layout, my_id, caller_size, offset)
      if (present(caller_start)) caller_start = offset + 1
      call Layout_Box(internal_layout, my_id, internal_size, offset)
      if (present(internal_start)) internal_start = offset + 1
   end subroutine ISFFT_Get_Redistribution_Layout

   !! Metadata-only activation. Caller storage must already match the target layout.
   subroutine ISFFT_Activate_Internal_Layout()

      call Require_Redistribution_Initialization()
      call ISFFT_part_change(internal_layout%process_grid(1), internal_layout%process_grid(2), &
         internal_layout%process_grid(3))
   end subroutine ! ISFFT_Activate_Internal_Layout

   !! Metadata-only activation. Caller storage must already match the original layout.
   subroutine ISFFT_Activate_Original_Layout()

      call Require_Redistribution_Initialization()
      call ISFFT_part_change(original_layout%process_grid(1), original_layout%process_grid(2), &
         original_layout%process_grid(3))
   end subroutine ! ISFFT_Activate_Original_Layout

end module ISFFT_Redistribution
