!------------------------------------------------------------------------------
! ISFFT_Solvability_Check
! Optional diagnostics for the source before applying the Poisson inverse.
!------------------------------------------------------------------------------
module ISFFT_Solvability_Check
   use, intrinsic :: iso_fortran_env, only: error_unit
   use mpi
   use ISFFT_Communicator, only: ISFFT_Comm
   use ISFFT_Precision, only: rk => ISFFT_REAL_KIND, refinement_kind => ISFFT_REFINEMENT_KIND, ISFFT_HAS_REFINEMENT, &
      ISFFT_REAL_MPI_TYPE
   use ISFFT_Discrete_Operators, only: ISFFT_BC_DIRICHLET, ISFFT_BC_NEUMANN
   use ISFFT_Plans, only: Transform_Plan
   use ISFFT_MPI_Part, only: Layout_Box
   use ISFFT_Workspace, only: Modal_Diagnostic, Solvability_Diagnostics, Spectral_Field
   use ISFFT_Modal_Operations, only: action_name, retained, zero_margin, report_margin
   implicit none
   private
   public :: Write_Solvability_Check

   character(len=*), parameter :: log_name = 'check_solvability.log', detail_log_name = 'check_solvability_detail.log'
   real(kind=rk), parameter :: rhs_display_limit = 64.0_rk * epsilon(1.0_rk)
   character(len=5), parameter :: mode_columns(3) = [character(len=5) :: 'x', 'x y', 'x y z']
   character(len=*), parameter :: separator = '--------------------------------------------------------------------'
   integer, parameter :: row_length = 384

contains

   ! Read the source spectrum before the modal inverse overwrites it.
   subroutine Write_Solvability_Check(diagnostics, field, plan, boundaries)
      type(Solvability_Diagnostics), intent(inout) :: diagnostics
      type(Spectral_Field), intent(in) :: field
      type(Transform_Plan), intent(in) :: plan
      integer, intent(in) :: boundaries(3)
      character(len=26), parameter :: lambda_columns(3) = [character(len=26) :: &
         'lambda_x', 'lambda_x lambda_y', 'lambda_x lambda_y lambda_z']
      character(len=80) :: spectrum_format, source_format, decision_format, compact_source_format
      character(len=row_length), allocatable :: rows(:)
      type(Modal_Diagnostic) :: entry
      integer, allocatable :: counts(:), offsets(:)
      real(kind=rk), allocatable :: rhs_fraction(:)
      integer :: rank, ranks, ierr, unit, io_status, summary_unit, summary_status, m, dimensions, tally(4)
      real(kind=rk) :: discarded_fraction, lambda
      complex(kind=rk) :: rhs

      dimensions = plan%dimensions
      call MPI_Comm_rank(ISFFT_Comm, rank, ierr)
      call MPI_Comm_size(ISFFT_Comm, ranks, ierr)
      call Open_Check_Log(log_name, rank, diagnostics%summary_written, summary_unit, summary_status)
      call Open_Check_Log(detail_log_name, rank, diagnostics%header_written, unit, io_status)
      if (summary_status /= 0 .and. io_status /= 0) return

      write (spectrum_format, '(A,I1,A,I1,A)') '(', dimensions, '(I0,1X),', dimensions + 3, &
         '(ES24.16E3,1X),L1,1X,3(ES41.33E3,1X),A)'
      write (source_format, '(A,I1,A)') '(', dimensions, '(I0,1X),A,1X,2(ES24.16E3,1X))'
      allocate (counts(ranks), offsets(ranks), rows(max(1, diagnostics%count)))
      counts = 0
      offsets = 0
      call MPI_Gather(row_length * diagnostics%count, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, 0, ISFFT_Comm, ierr)
      if (rank == 0) then
         do m = 2, ranks
            offsets(m) = offsets(m-1) + counts(m-1)
         end do
      end if

      if (summary_status == 0) then
         allocate (rhs_fraction(diagnostics%count))
         call Measure_Discarded_Rhs(diagnostics, field, plan, boundaries, rank, rhs_fraction, discarded_fraction, tally)
         if (rank == 0) then
            if (.not. diagnostics%summary_written) then
               write (summary_unit, '(A,I0,/,A,/,A,ES12.4E3,/,A)', iostat=summary_status) &
                  'ISFFT solvability check, dimensions: ', dimensions, &
                  'Mode indices are 0-based, in physical-axis order. Full tables: '//detail_log_name, &
                  'RHS rows shown when their relative L2 contribution exceeds ', rhs_display_limit, &
                  'Spatial L2 uses half weights at Neumann endpoints and excludes Dirichlet endpoints.'
            end if
            if (summary_status == 0) write (summary_unit, '(A,/,A,I0,/,A,ES14.6E3,/,4(A,I0,/),A)', &
               iostat=summary_status) separator, 'Solve ', diagnostics%solve_count, &
               'Discarded RHS relative L2: ', discarded_fraction, &
               'Zero modes: ', tally(1), 'Zero modes with RHS above display threshold: ', tally(2), &
               'Near-zero modes kept: ', tally(3), 'RHS rows below or at display threshold: ', tally(4), &
               'Ratio = L2 norm of the discarded RHS / L2 norm of the original RHS (0 for zero RHS).'
         end if
         if (.not. diagnostics%summary_written) then
            if (rank == 0 .and. summary_status == 0) write (summary_unit, '(A,/,A)', iostat=summary_status) &
               'Prepared modes (once per plan)', 'Mode '//trim(mode_columns(dimensions))//' | action | lambda_used'
            write (decision_format, '(A,I1,A)') '(', dimensions, '(I0,1X),A,1X,ES17.9E3)'
            do m = 1, diagnostics%count
               entry = diagnostics%modes(m)
               lambda = 0.0_rk
               if (entry%action == retained) then
                  lambda = entry%eigenvalue
                  if (entry%refined) lambda = real(entry%refined_eigenvalue, rk)
               end if
               write (rows(m), decision_format) entry%mode(1:dimensions), trim(action_name(entry%action)), lambda
            end do
            call Write_Gathered_Rows(summary_unit, rank, rows, diagnostics%count, counts, offsets, summary_status, &
               '(no zero or near-zero modes)')
         end if
         if (rank == 0 .and. summary_status == 0) write (summary_unit, '(A,/,A)', iostat=summary_status) &
            'RHS coefficients above the display threshold (internal transform normalization)', &
            'Mode '//trim(mode_columns(dimensions))//' | action | Re(f_hat) Im(f_hat) | relative L2 contribution'
         write (compact_source_format, '(A,I1,A)') '(', dimensions, '(I0,1X),A,1X,3(ES17.9E3,1X))'
         do m = 1, diagnostics%count
            rows(m) = ''
            if (rhs_fraction(m) <= rhs_display_limit) cycle
            entry = diagnostics%modes(m)
            rhs = Source_Coefficient(field, entry%index)
            write (rows(m), compact_source_format) entry%mode(1:dimensions), trim(action_name(entry%action)), &
               real(rhs, rk), aimag(rhs), rhs_fraction(m)
         end do
         call Write_Gathered_Rows(summary_unit, rank, rows, diagnostics%count, counts, offsets, summary_status, &
            '(no RHS coefficients above the display threshold)')
         call Close_Check_Log(log_name, rank, summary_unit, summary_status, diagnostics%summary_written)
      end if
      if (io_status /= 0) return

      if (.not. diagnostics%header_written) then
         if (rank == 0) then
            write (unit, '(A)', iostat=io_status) separator, 'ISFFT solvability check: prepared modal spectrum', separator
            if (io_status == 0) write (unit, '(A,I0,A,ES24.16E3)', iostat=io_status) &
               'Working precision: ', precision(1.0_rk), ' decimal digits, epsilon = ', epsilon(1.0_rk)
            if (io_status == 0) write (unit, '(A,I0,A,L1)', iostat=io_status) &
               'Refinement precision (decimal digits): ', precision(1.0_refinement_kind), &
               ', higher precision available: ', ISFFT_HAS_REFINEMENT
            if (io_status == 0) write (unit, '(A,F4.0,A,F4.0)', iostat=io_status) &
               'Truncation margin: ', zero_margin, ', report margin: ', report_margin
            if (io_status == 0) write (unit, '(A,I0)', iostat=io_status) 'Dimensions: ', dimensions
            if (io_status == 0) write (unit, '(A)', iostat=io_status) &
               'Global mode indices use 0-based storage, in physical-axis order.', &
               'Mode '//trim(mode_columns(dimensions))//' | '//trim(lambda_columns(dimensions))// &
               ' lambda_total zero_limit report_limit | refined lambda_refined limit_refined input_bound | action'
         end if
         do m = 1, diagnostics%count
            entry = diagnostics%modes(m)
            write (rows(m), spectrum_format) entry%mode(1:dimensions), entry%directional(1:dimensions), &
               entry%eigenvalue, entry%zero_limit, entry%report_limit, &
               entry%refined, entry%refined_eigenvalue, entry%refined_limit, entry%input_bound, trim(action_name(entry%action))
         end do
         call Write_Gathered_Rows(unit, rank, rows, diagnostics%count, counts, offsets, io_status)
      end if

      if (rank == 0 .and. io_status == 0) then
         write (unit, '(A,/,A,I0,/,A,/,A)', iostat=io_status) separator, 'Solve ', diagnostics%solve_count, &
            separator, 'Mode '//trim(mode_columns(dimensions))// &
            ' | action | Re(f_hat) Im(f_hat) in the internal transform normalization'
      end if
      do m = 1, diagnostics%count
         entry = diagnostics%modes(m)
         rhs = Source_Coefficient(field, entry%index)
         write (rows(m), source_format) entry%mode(1:dimensions), trim(action_name(entry%action)), &
            real(rhs, rk), aimag(rhs)
      end do
      call Write_Gathered_Rows(unit, rank, rows, diagnostics%count, counts, offsets, io_status)
      call Close_Check_Log(detail_log_name, rank, unit, io_status, diagnostics%header_written)
   end subroutine Write_Solvability_Check

   subroutine Open_Check_Log(name, rank, written, unit, io_status)
      character(len=*), intent(in) :: name
      integer, intent(in) :: rank
      logical, intent(in) :: written
      integer, intent(out) :: unit, io_status
      integer :: ierr
      logical :: opened

      unit = 0
      io_status = 0
      if (rank == 0) then
         do unit = 10, 999
            opened = .true.
            inquire (unit=unit, opened=opened, iostat=io_status)
            if (io_status == 0 .and. .not. opened) exit
         end do
         if (unit > 999) then
            io_status = 1
         else if (written) then
            open (unit=unit, file=name, status='old', position='append', action='write', iostat=io_status)
         else
            open (unit=unit, file=name, status='replace', action='write', iostat=io_status)
         end if
         if (io_status /= 0) write (error_unit, '(A)') 'ISFFT: unable to open '//name
      end if
      call MPI_Bcast(io_status, 1, MPI_INTEGER, 0, ISFFT_Comm, ierr)
   end subroutine Open_Check_Log

   subroutine Close_Check_Log(name, rank, unit, io_status, written)
      character(len=*), intent(in) :: name
      integer, intent(in) :: rank, unit
      integer, intent(inout) :: io_status
      logical, intent(inout) :: written
      integer :: close_status, ierr

      if (rank == 0) then
         close (unit, iostat=close_status)
         if (io_status == 0) io_status = close_status
         if (io_status /= 0) write (error_unit, '(A)') 'ISFFT: unable to write '//name
      end if
      call MPI_Bcast(io_status, 1, MPI_INTEGER, 0, ISFFT_Comm, ierr)
      if (io_status == 0) written = .true.
   end subroutine Close_Check_Log

   pure function Source_Coefficient(field, index) result(rhs)
      type(Spectral_Field), intent(in) :: field
      integer, intent(in) :: index(3)
      complex(kind=rk) :: rhs

      if (allocated(field%z)) then
         rhs = field%z(index(1), index(2), index(3))
      else
         rhs = cmplx(field%r(index(1), index(2), index(3)), 0.0_rk, rk)
      end if
   end function Source_Coefficient

   subroutine Measure_Discarded_Rhs(diagnostics, field, plan, boundaries, rank, rhs_fraction, discarded_fraction, tally)
      type(Solvability_Diagnostics), intent(in) :: diagnostics
      type(Spectral_Field), intent(in) :: field
      type(Transform_Plan), intent(in) :: plan
      integer, intent(in) :: boundaries(3), rank
      real(kind=rk), intent(out) :: rhs_fraction(:), discarded_fraction
      integer, intent(out) :: tally(4)
      integer :: n(3), off(3), sh(3), a, axis, mode, last, i, j, k, m, ierr, local_tally(4)
      real(kind=rk), allocatable :: weights(:, :)
      real(kind=rk) :: local_scale, scale, local_energy(2), energy(2)
      complex(kind=rk) :: rhs
      type(Modal_Diagnostic) :: entry
      logical :: endpoint, dropped

      call Layout_Box(plan%spectral, rank, n, off)
      sh = n(plan%spectral%axis_order)
      allocate (weights(maxval(sh), 3))
      weights = 1.0_rk
      ! Parseval weights, up to constants common to numerator and denominator.
      ! The packed R2C coefficients already include a factor of two on paired modes.
      do a = 1, 3
         axis = plan%spectral%axis_order(a)
         if (axis > plan%dimensions) cycle
         last = plan%physical%global_shape(axis) - 1
         do i = 1, sh(a)
            mode = off(axis) + i - 1
            endpoint = mode == 0 .or. mode == last
            if (boundaries(axis) == ISFFT_BC_NEUMANN .and. endpoint) weights(i, a) = 0.5_rk
            if (boundaries(axis) == ISFFT_BC_DIRICHLET .and. endpoint) weights(i, a) = 0.0_rk
            if (axis == plan%half_axis .and. mode > 0 .and. 2 * mode /= last + 1) weights(i, a) = 0.5_rk
         end do
      end do

      ! Scale before squaring so the norm works even for very small or large sources.
      local_scale = 0.0_rk
      do k = 1, sh(3)
         do j = 1, sh(2)
            do i = 1, sh(1)
               rhs = Source_Coefficient(field, [i, j, k])
               local_scale = max(local_scale, abs(real(rhs, rk)), abs(aimag(rhs)))
            end do
         end do
      end do
      call MPI_Allreduce(local_scale, scale, 1, ISFFT_REAL_MPI_TYPE, MPI_MAX, ISFFT_Comm, ierr)
      local_energy = 0.0_rk
      rhs_fraction = 0.0_rk
      if (scale > 0.0_rk) then
         do k = 1, sh(3)
            do j = 1, sh(2)
               do i = 1, sh(1)
                  rhs = Source_Coefficient(field, [i, j, k])
                  local_energy(1) = local_energy(1) + weights(i, 1) * weights(j, 2) * weights(k, 3) * &
                     ((real(rhs, rk) / scale)**2 + (aimag(rhs) / scale)**2)
               end do
            end do
         end do
         do m = 1, diagnostics%count
            entry = diagnostics%modes(m)
            i = entry%index(1)
            j = entry%index(2)
            k = entry%index(3)
            rhs = Source_Coefficient(field, entry%index)
            rhs_fraction(m) = weights(i, 1) * weights(j, 2) * weights(k, 3) * &
               ((real(rhs, rk) / scale)**2 + (aimag(rhs) / scale)**2)
            if (entry%action /= retained) local_energy(2) = local_energy(2) + rhs_fraction(m)
         end do
      end if
      call MPI_Allreduce(local_energy, energy, 2, ISFFT_REAL_MPI_TYPE, MPI_SUM, ISFFT_Comm, ierr)
      discarded_fraction = 0.0_rk
      if (energy(1) > 0.0_rk) then
         rhs_fraction = sqrt(rhs_fraction / energy(1))
         discarded_fraction = sqrt(min(1.0_rk, energy(2) / energy(1)))
      end if

      local_tally = 0
      do m = 1, diagnostics%count
         dropped = diagnostics%modes(m)%action /= retained
         if (dropped) local_tally(1) = local_tally(1) + 1
         if (dropped .and. rhs_fraction(m) > rhs_display_limit) local_tally(2) = local_tally(2) + 1
         if (.not. dropped) local_tally(3) = local_tally(3) + 1
         if (rhs_fraction(m) <= rhs_display_limit) local_tally(4) = local_tally(4) + 1
      end do
      call MPI_Allreduce(local_tally, tally, size(tally), MPI_INTEGER, MPI_SUM, ISFFT_Comm, ierr)
   end subroutine Measure_Discarded_Rhs

   subroutine Write_Gathered_Rows(unit, rank, rows, row_count, counts, offsets, io_status, empty_message)
      integer, intent(in) :: unit, rank, row_count, counts(:), offsets(:)
      integer, intent(inout) :: io_status
      character(len=row_length), intent(in) :: rows(:)
      character(len=*), optional, intent(in) :: empty_message
      character(len=row_length), allocatable :: gathered(:)
      integer :: total, i, ierr

      total = sum(counts) / row_length
      allocate (gathered(max(1, total)))
      call MPI_Gatherv(rows, row_length * row_count, MPI_CHARACTER, gathered, counts, offsets, &
         MPI_CHARACTER, 0, ISFFT_Comm, ierr)
      if (rank /= 0 .or. io_status /= 0) return
      if (all(gathered(:total) == '')) then
         if (present(empty_message)) then
            write (unit, '(A)', iostat=io_status) empty_message
         else
            write (unit, '(A)', iostat=io_status) '(no modes within the reporting tolerance)'
         end if
         return
      end if
      do i = 1, total
         if (gathered(i) == '') cycle
         write (unit, '(A)', iostat=io_status) trim(gathered(i))
         if (io_status /= 0) exit
      end do
   end subroutine Write_Gathered_Rows

end module ISFFT_Solvability_Check
