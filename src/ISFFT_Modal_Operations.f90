!------------------------------------------------------------------------------
! ISFFT_Modal_Operations
! Pointwise modal operations using prepared coefficients.
!------------------------------------------------------------------------------
module ISFFT_Modal_Operations
   use ISFFT_Precision, only: rk => ISFFT_REAL_KIND, refinement_kind => ISFFT_REFINEMENT_KIND, ISFFT_HAS_REFINEMENT
   use ISFFT_Discrete_Operators, only: ISFFT_Is_Finite
   use ISFFT_Workspace, only: Modal_Diagnostic, Poisson_Operator, Solvability_Diagnostics, Spectral_Field
   implicit none
   private
   public :: Apply_Poisson_Operator, Prepare_Modal_Inverse, Modal_Needs_Refinement
   public :: action_name, retained, zero_margin, report_margin

   integer, parameter :: constant_zero = 1, numerical_zero = 2, retained = 3, input_roundoff_zero = 4
   character(len=20), parameter :: action_name(4) = &
      [character(len=20) :: 'constant_zero', 'numerical_zero', 'kept', 'input_roundoff_zero']
   real(kind=rk), parameter :: zero_margin = 8.0_rk, report_margin = 64.0_rk

contains

   subroutine Apply_Poisson_Operator(op, field)
      type(Poisson_Operator), intent(in) :: op
      type(Spectral_Field), intent(inout) :: field

      if (allocated(field%z)) then
         field%z = field%z * op%multiplier
      else
         field%r = field%r * op%multiplier
      end if
   end subroutine ! Apply_Poisson_Operator

   pure logical function Modal_Needs_Refinement(eigenvalue, scale, constant_mode) result(refine)
      real(kind=rk), intent(in) :: eigenvalue, scale
      logical, intent(in) :: constant_mode

      refine = ISFFT_HAS_REFINEMENT .and. .not. constant_mode .and. &
         abs(eigenvalue) <= (report_margin * epsilon(1.0_rk)) * scale
   end function Modal_Needs_Refinement

   ! Classify the Poisson eigenvalue and store a diagnostic entry for a zero or near-zero mode.
   subroutine Prepare_Modal_Inverse(eigenvalue, scale, constant_mode, mode, index, directional, inverse, diagnostics, valid, &
      refined_eigenvalue, refined_scale, input_bound)
      real(kind=rk), intent(in) :: eigenvalue, scale, directional(3)
      logical, intent(in) :: constant_mode
      integer, intent(in) :: mode(3), index(3)
      real(kind=rk), intent(out) :: inverse
      type(Solvability_Diagnostics), intent(inout) :: diagnostics
      logical, intent(out) :: valid
      real(kind=refinement_kind), optional, intent(in) :: refined_eigenvalue, refined_scale, input_bound
      type(Modal_Diagnostic), allocatable :: grown(:)
      real(kind=rk) :: zero_limit, report_limit
      real(kind=refinement_kind) :: refined_limit, refined_inverse
      integer :: action

      ! The reporting band is wider than the band used to truncate the inverse.
      zero_limit = (zero_margin * epsilon(1.0_rk)) * scale
      report_limit = (report_margin * epsilon(1.0_rk)) * scale
      inverse = 0.0_rk
      valid = ISFFT_Is_Finite(eigenvalue) .and. ISFFT_Is_Finite(scale)
      if (.not. valid) return

      refined_limit = 0.0_refinement_kind
      if (constant_mode) then
         action = constant_zero
      else if (present(refined_eigenvalue)) then
         refined_limit = (real(zero_margin, refinement_kind) * epsilon(1.0_refinement_kind)) * refined_scale
         valid = abs(refined_eigenvalue) <= huge(refined_eigenvalue) .and. refined_limit <= huge(refined_limit)
         valid = valid .and. input_bound <= huge(input_bound)
         if (.not. valid) return
         if (abs(refined_eigenvalue) <= refined_limit) then
            action = numerical_zero
         else if (abs(refined_eigenvalue) <= refined_limit + input_bound) then
            action = input_roundoff_zero
         else
            valid = abs(refined_eigenvalue) >= 1.0_refinement_kind / real(huge(1.0_rk), refinement_kind)
            if (.not. valid) return
            refined_inverse = 1.0_refinement_kind / refined_eigenvalue
            inverse = real(refined_inverse, rk)
            valid = ISFFT_Is_Finite(inverse) .and. inverse /= 0.0_rk
            if (.not. valid) return
            action = retained
         end if
      else if (abs(eigenvalue) <= zero_limit) then
         action = numerical_zero
      else
         valid = abs(eigenvalue) >= 1.0_rk / huge(1.0_rk)
         if (.not. valid) return
         inverse = 1.0_rk / eigenvalue
         valid = ISFFT_Is_Finite(inverse) .and. inverse /= 0.0_rk
         if (.not. valid .or. abs(eigenvalue) > report_limit) return
         action = retained
      end if

      if (.not. allocated(diagnostics%modes)) allocate (diagnostics%modes(8))
      if (diagnostics%count == size(diagnostics%modes)) then
         allocate (grown(2 * diagnostics%count))
         grown(:diagnostics%count) = diagnostics%modes
         call move_alloc(grown, diagnostics%modes)
      end if
      diagnostics%count = diagnostics%count + 1
      associate (entry => diagnostics%modes(diagnostics%count))
         entry%mode = mode
         entry%index = index
         entry%action = action
         entry%directional = directional
         entry%eigenvalue = eigenvalue
         entry%zero_limit = zero_limit
         entry%report_limit = report_limit
      end associate
      if (present(refined_eigenvalue)) then
         diagnostics%modes(diagnostics%count)%refined = .true.
         diagnostics%modes(diagnostics%count)%refined_eigenvalue = refined_eigenvalue
         diagnostics%modes(diagnostics%count)%refined_limit = refined_limit
         diagnostics%modes(diagnostics%count)%input_bound = input_bound
      end if
   end subroutine Prepare_Modal_Inverse

end module ISFFT_Modal_Operations
