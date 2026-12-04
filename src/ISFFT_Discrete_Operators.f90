!------------------------------------------------------------------------------
! ISFFT_Discrete_Operators
! Discrete-operator coefficients and modal factors.
!------------------------------------------------------------------------------
module ISFFT_Discrete_Operators
   use ISFFT_Precision, only: rk => ISFFT_REAL_KIND, refinement_kind => ISFFT_REFINEMENT_KIND, ISFFT_HAS_REFINEMENT
   implicit none
   private
   public :: ISFFT_BC_PERIODIC, ISFFT_BC_DIRICHLET, ISFFT_BC_NEUMANN
   public :: ISFFT_Scheme_Coefficients, ISFFT_Get_Scheme_Coefficients
   public :: ISFFT_Valid_Coefficients, ISFFT_Is_Finite, ISFFT_Evaluate_Axis_Eigenvalue, ISFFT_Refine_Eigenvalue

   integer, parameter :: ISFFT_BC_PERIODIC = 0
   integer, parameter :: ISFFT_BC_DIRICHLET = 1
   integer, parameter :: ISFFT_BC_NEUMANN = 2

   real(kind=rk), parameter :: ISFFT_PI = 3.1415926535897932384626433832795_rk

   type :: ISFFT_Scheme_Coefficients
      real(kind=rk), allocatable :: alpha(:), b(:)
   end type ISFFT_Scheme_Coefficients

contains

   ! -----------------------------------------------------------------------------
   ! Test whether a value is finite.
   elemental logical function ISFFT_Is_Finite(value) result(finite)
      real(kind=rk), intent(in) :: value

      finite = abs(value) <= huge(value)
   end function ISFFT_Is_Finite

   ! -----------------------------------------------------------------------------
   ! The alpha and b arrays hold the implicit and explicit stencil weights.
   ! Explicit schemes use S=0. Scheme 0 uses the spectral eigenvalue directly.
   subroutine ISFFT_Get_Scheme_Coefficients(discretization_scheme, coeff)
      integer, intent(in) :: discretization_scheme
      type(ISFFT_Scheme_Coefficients), intent(out) :: coeff

      select case (discretization_scheme)
      case (0) ! Spectral
         allocate (coeff%alpha(0), coeff%b(0))
      case (1) ! E2
         allocate (coeff%alpha(0), coeff%b(1))
         coeff%b(1) = 1.0_rk
      case (2) ! E4
         allocate (coeff%alpha(0), coeff%b(2))
         coeff%b(:) = (/4.0_rk / 3.0_rk, -1.0_rk / 3.0_rk/)
      case (3) ! C4
         allocate (coeff%alpha(1), coeff%b(1))
         coeff%alpha(1) = 1.0_rk / 10.0_rk
         coeff%b(1) = 6.0_rk / 5.0_rk
      case (4) ! E6
         allocate (coeff%alpha(0), coeff%b(3))
         coeff%b(:) = (/3.0_rk / 2.0_rk, -3.0_rk / 5.0_rk, 1.0_rk / 10.0_rk/)
      case (5) ! C6
         allocate (coeff%alpha(1), coeff%b(2))
         coeff%alpha(1) = 2.0_rk / 11.0_rk
         coeff%b(:) = (/12.0_rk / 11.0_rk, 3.0_rk / 11.0_rk/)
      case (6) ! Spectral-like compact
         allocate (coeff%alpha(2), coeff%b(3))
         coeff%alpha(:) = (/0.502092570454933_rk, 0.055691658873965_rk/)
         coeff%b(:) = (/0.215649631004306_rk, 1.723321721695239_rk, 0.176597105958252_rk/)
      case default
         error stop 'ISFFT: invalid discretization_scheme'
      end select
   end subroutine ISFFT_Get_Scheme_Coefficients

   ! -----------------------------------------------------------------------------
   logical function ISFFT_Valid_Coefficients(scheme, coeff) result(valid)
      integer, intent(in) :: scheme
      type(ISFFT_Scheme_Coefficients), intent(in) :: coeff

      valid = .true.
      if (scheme == 0) return
      valid = .false.
      if (.not. allocated(coeff%alpha) .or. .not. allocated(coeff%b)) return
      valid = size(coeff%b) > 0 .and. all(ISFFT_Is_Finite(coeff%alpha)) .and. all(ISFFT_Is_Finite(coeff%b))
   end function ISFFT_Valid_Coefficients

   ! -----------------------------------------------------------------------------
   ! Accumulate absolute term scales, including phase rounding near trigonometric roots.
   pure subroutine Difference_Symbol(theta, coeff, numerator, denominator, numerator_scale, denominator_scale)
      real(kind=rk), intent(in) :: theta
      type(ISFFT_Scheme_Coefficients), intent(in) :: coeff
      real(kind=rk), intent(out) :: numerator, denominator, numerator_scale, denominator_scale
      real(kind=rk) :: phase, phase_scale, sine, cosine, weight, term
      integer :: l, r

      numerator = 0.0_rk
      numerator_scale = 0.0_rk
      do r = 1, size(coeff%b)
         phase = 0.5_rk * real(r, rk) * theta
         phase_scale = 2.0_rk * abs(phase)
         sine = sin(phase)
         weight = (4.0_rk * coeff%b(r)) / real(r, rk)**2
         term = weight * sine**2
         numerator = numerator + term
         numerator_scale = numerator_scale + abs(term) + abs(weight) * phase_scale * &
            (2.0_rk * abs(sine) + epsilon(1.0_rk) * phase_scale)
      end do

      denominator = 1.0_rk
      denominator_scale = 1.0_rk
      do l = 1, size(coeff%alpha)
         phase = real(l, rk) * theta
         cosine = cos(phase)
         weight = 2.0_rk * coeff%alpha(l)
         denominator = denominator + weight * cosine
         denominator_scale = denominator_scale + abs(weight) * (abs(cosine) + 2.0_rk*abs(phase*sin(phase)))
      end do
      numerator_scale = numerator_scale * real(max(1, size(coeff%b)), rk)
      denominator_scale = denominator_scale * real(max(1, size(coeff%alpha)), rk)
   end subroutine Difference_Symbol

   ! -----------------------------------------------------------------------------
   ! Return the eigenvalue of -L and an estimate scale in the same units.
   pure subroutine ISFFT_Evaluate_Axis_Eigenvalue(boundary_type, mode, n_grid, length, scheme, coeff, &
      lambda, scale, reason)
      integer, intent(in) :: boundary_type, mode, n_grid, scheme
      real(kind=rk), intent(in) :: length
      type(ISFFT_Scheme_Coefficients), intent(in) :: coeff
      real(kind=rk), intent(out) :: lambda, scale
      character(len=*), intent(out) :: reason
      integer :: intervals
      real(kind=rk) :: phase, theta, h, numerator, denominator, numerator_scale, denominator_scale

      lambda = 0.0_rk
      scale = 0.0_rk
      reason = ''
      if (n_grid <= 1) return

      intervals = n_grid - 1
      phase = ISFFT_PI * real(mode, rk)
      if (boundary_type == ISFFT_BC_PERIODIC) then
         intervals = n_grid
         phase = 2.0_rk * phase
      end if
      if (scheme == 0) then
         lambda = (phase / length)**2
         scale = abs(lambda)
      else
         theta = phase / real(intervals, rk)
         h = length / real(intervals, rk)
         call Difference_Symbol(theta, coeff, numerator, denominator, numerator_scale, denominator_scale)
         if (.not. ISFFT_Is_Finite(denominator) .or. &
            abs(denominator) <= 16.0_rk * epsilon(1.0_rk) * denominator_scale) then
            reason = 'invalid or near-zero compact denominator'
            return
         end if
         lambda = numerator / (h**2 * denominator)
         scale = (numerator_scale / abs(denominator)) / h**2 + abs(lambda) * (denominator_scale / abs(denominator))
      end if
      if (.not. ISFFT_Is_Finite(lambda) .or. .not. ISFFT_Is_Finite(scale)) &
         reason = 'eigenvalue or error scale outside representable range'
   end subroutine ISFFT_Evaluate_Axis_Eigenvalue

   ! Half an ulp models rounding of a nonzero input to the working kind.
   ! A zero stencil coefficient denotes an omitted term.
   pure function Input_Rounding_Radius(value) result(radius)
      real(kind=rk), intent(in) :: value
      real(kind=refinement_kind) :: radius

      if (value == 0.0_rk) then
         radius = 0.0_refinement_kind
      else if (abs(value) < tiny(value)) then
         radius = real(tiny(value), refinement_kind)
         if (ISFFT_HAS_REFINEMENT) radius = radius * (0.5_refinement_kind * real(epsilon(value), refinement_kind))
      else
         radius = 0.5_refinement_kind * real(spacing(value), refinement_kind)
      end if
   end function Input_Rounding_Radius

   ! Re-evaluate the combined symbol and propagate the rounding of its inputs.
   pure subroutine ISFFT_Refine_Eigenvalue(modes, grid, lengths, boundaries, scheme, coeff, eigenvalue, scale, input_bound)
      integer, intent(in) :: modes(:), grid(:), boundaries(:), scheme
      real(kind=rk), intent(in) :: lengths(:)
      type(ISFFT_Scheme_Coefficients), intent(in) :: coeff
      real(kind=refinement_kind), intent(out) :: eigenvalue, scale, input_bound
      real(kind=refinement_kind), parameter :: pi = acos(-1.0_refinement_kind)
      real(kind=refinement_kind), parameter :: eps = epsilon(1.0_refinement_kind)
      real(kind=refinement_kind) :: phase, theta, spacing, length, numerator, denominator, &
         numerator_scale, denominator_scale, weight, term, sine, cosine, phase_scale, directional, &
         length_radius, numerator_radius, denominator_radius, coefficient_bound, basis
      integer :: axis, intervals, mode, r

      eigenvalue = 0.0_refinement_kind
      scale = 0.0_refinement_kind
      input_bound = 0.0_refinement_kind
      do axis = 1, size(modes)
         mode = modes(axis)
         if (mode == 0 .or. grid(axis) <= 1) cycle
         intervals = grid(axis) - 1
         phase = pi * real(mode, refinement_kind)
         if (boundaries(axis) == ISFFT_BC_PERIODIC) then
            intervals = grid(axis)
            if (mode >= intervals - intervals / 2) mode = mode - intervals
            phase = 2.0_refinement_kind * pi * real(mode, refinement_kind)
         end if
         length = real(lengths(axis), refinement_kind)
         length_radius = Input_Rounding_Radius(lengths(axis)) / length
         coefficient_bound = 0.0_refinement_kind
         if (scheme == 0) then
            directional = -(phase / length)**2
            scale = scale + 2.0_refinement_kind * abs(directional)
         else
            theta = phase / real(intervals, refinement_kind)
            spacing = length / real(intervals, refinement_kind)
            numerator = 0.0_refinement_kind
            numerator_scale = 0.0_refinement_kind
            numerator_radius = 0.0_refinement_kind
            do r = 1, size(coeff%b)
               phase = 0.5_refinement_kind * real(r, refinement_kind) * theta
               phase_scale = 2.0_refinement_kind * abs(phase)
               sine = sin(phase)
               weight = 4.0_refinement_kind * real(coeff%b(r), refinement_kind) / real(r, refinement_kind)**2
               term = weight * sine**2
               basis = 4.0_refinement_kind * (sine / real(r, refinement_kind))**2
               numerator_radius = numerator_radius + basis * Input_Rounding_Radius(coeff%b(r))
               numerator = numerator + term
               numerator_scale = numerator_scale + abs(term) + abs(weight) * phase_scale * &
                  (2.0_refinement_kind * abs(sine) + eps * phase_scale)
            end do
            denominator = 1.0_refinement_kind
            denominator_scale = 1.0_refinement_kind
            denominator_radius = 0.0_refinement_kind
            do r = 1, size(coeff%alpha)
               phase = real(r, refinement_kind) * theta
               cosine = cos(phase)
               weight = 2.0_refinement_kind * real(coeff%alpha(r), refinement_kind)
               denominator = denominator + weight * cosine
               denominator_radius = denominator_radius + 2.0_refinement_kind * abs(cosine) * Input_Rounding_Radius(coeff%alpha(r))
               denominator_scale = denominator_scale + abs(weight) * (abs(cosine) + 2.0_refinement_kind*abs(phase*sin(phase)))
            end do
            ! The working-precision check validates the compact denominator before refinement.
            directional = -numerator / (spacing**2 * denominator)
            coefficient_bound = (numerator_radius / spacing**2 + abs(directional) * denominator_radius) / &
               (abs(denominator) - denominator_radius)
            scale = scale + (numerator_scale * max(1, size(coeff%b)) / abs(denominator)) / spacing**2 + &
               abs(directional) * (1.0_refinement_kind + denominator_scale * max(1, size(coeff%alpha)) / abs(denominator))
         end if
         ! Combine coefficient perturbations and the worst relative change in 1/L**2.
         input_bound = input_bound + (coefficient_bound + abs(directional) * length_radius * &
            (2.0_refinement_kind - length_radius)) / (1.0_refinement_kind - length_radius)**2
         eigenvalue = eigenvalue + directional
      end do
   end subroutine ISFFT_Refine_Eigenvalue

end module ISFFT_Discrete_Operators
