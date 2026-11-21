!----------------------------------------------------------------------
! core_messages
!----------------------------------------------------------------------
! core's messages, in one place. Each route writes the lines it is given
! to its destinations:
!   core_report        to the terminal and to the run log: an error the
!                      run stops on, or a warning the run goes on with;
!   core_terminal      to the terminal only;
!   core_log           to the run log only (the per-model notes).
! The terminal and the run log are run_messages' terminal_unit and
! run_log_unit. Before io assigns them they are standard error, as for
! every domain's messages. The routes' run-log lines go through
! run_messages' log_line, which writes a line when the run log is open
! and keeps it for the log until then (M112); the *_values routes and
! log_mixed_zone_bounds below write the run log's unit directly
! (list-directed and formatted lines whose trailing blanks they keep).
! A message's text: an error begins "ERROR: ", a warning "WARNING: ",
! then where it comes from ("starting model: ", "rezone: ", ...), in
! sentence case; an error the run stops on ends "; run stopped".
!
! The caller formats the message into an array of lines with an
! internal write (one record per element), after setting every element
! to unwritten_line. The lines the write did not reach are not printed,
! so the output has the records the format makes, as a write to a unit
! would. Each line is written without its trailing blanks.
!
! A domain's computational kernels print nothing: they return a status,
! and the driver that called them reports through these routes
! (GUIDELINES "Code style" 7; tools/check_boundaries.py's no-I/O check).
module core_messages
      use, intrinsic :: iso_fortran_env, only: dp => real64
      use run_messages, only: run_log_unit, terminal_unit, log_line
      implicit none
      private
      public :: core_report, core_terminal, core_log
! envelope/, structure/ and step/
      public :: log_mixed_zone_bounds, rewind_core_log
! model/, run/ and diagnostics/
      public :: core_terminal_values, core_log_values
! envelope/ and model/
      public :: log_new_interior_points

! The length of one message line. A line may hold a path of up to 256
! characters and its context.
      integer, parameter, public :: message_length = 400
      character(len=*), parameter, public :: unwritten_line = achar(0)

contains

subroutine core_report(lines)
      character(len=*), intent(in) :: lines(:)
      call write_core_lines(terminal_unit, lines)
      call log_core_lines(lines)
end subroutine core_report

subroutine core_terminal(lines)
      character(len=*), intent(in) :: lines(:)
      call write_core_lines(terminal_unit, lines)
end subroutine core_terminal

subroutine core_log(lines)
      character(len=*), intent(in) :: lines(:)
      call log_core_lines(lines)
end subroutine core_log

! ---------------------------------------------------------------
! The messages of envelope/, structure/ and step/ that have a
! procedure of their own.

! The mixed regions of the composition step, (first, last) shell of each
! of the first num_zones rows of bounds, with the solver diagnostics
! (composition_step). Each pair ends in a blank, the last one too: the
! line keeps its trailing blank.
subroutine log_mixed_zone_bounds(bounds, num_zones)
      integer, intent(in) :: bounds(:,:), num_zones
      integer :: zone, edge
      write(run_log_unit,110) ((bounds(zone,edge), edge=1,2), zone=1,num_zones)
  110 format(' ZONES MIXED IN ORDER--',12('(',i5,',',i5,') ') )
end subroutine log_mixed_zone_bounds

! Rewind the run log, so that it holds the current model's lines only
! (control%rewind_short_file; step_driver).
subroutine rewind_core_log()
      rewind(run_log_unit)
end subroutine rewind_core_log

! ---------------------------------------------------------------
! The messages of model/, run/ and diagnostics/ that have a
! procedure of their own.

! A line as list-directed output writes it, write(unit,*) text,
! int_value, values: the text (when given), then the integer (when
! given), then the values. List-directed output leaves blanks after a
! value it writes in F form, which the routes' trimmed lines would drop;
! these keep the line as it was. To the terminal or the run log.
subroutine core_terminal_values(values, text, int_value)
      real(dp), intent(in) :: values(:)
      character(len=*), intent(in), optional :: text
      integer, intent(in), optional :: int_value
      call write_core_values(terminal_unit, values, text, int_value)
end subroutine core_terminal_values

subroutine core_log_values(values, text, int_value)
      real(dp), intent(in) :: values(:)
      character(len=*), intent(in), optional :: text
      integer, intent(in), optional :: int_value
      call write_core_values(run_log_unit, values, text, int_value)
end subroutine core_log_values

subroutine write_core_values(unit, values, text, int_value)
      integer, intent(in) :: unit
      real(dp), intent(in) :: values(:)
      character(len=*), intent(in), optional :: text
      integer, intent(in), optional :: int_value
      if (present(text) .and. present(int_value)) then
         write(unit,*) text, int_value, values
      else if (present(text)) then
         write(unit,*) text, values
      else if (present(int_value)) then
         write(unit,*) int_value, values
      else
         write(unit,*) values
      end if
end subroutine write_core_values

! ---------------------------------------------------------------
! The messages of envelope/ and model/ that have a procedure of their
! own.

! The interior shells a moved fitting point made, first_zone onward
! (zone number, log rho, L/Lsun, log P, log r, log(m/M), log T and the
! convective flag of each), to the run log under a heading; the callers
! (envelope_rebuild, starting_model) write it with the solver
! diagnostics.
subroutine log_new_interior_points(first_zone, log_rho, luminosity_lsun, &
     log_p, log_r, log_m_fraction, log_t, convective)
      integer, intent(in) :: first_zone
      real(dp), intent(in) :: log_rho(:), luminosity_lsun(:), log_p(:), &
           log_r(:), log_m_fraction(:), log_t(:)
      logical, intent(in) :: convective(:)
      character(len=message_length) :: heading(2)
      character(len=message_length), allocatable :: rows(:)
      integer :: k
      heading = unwritten_line
      write(heading,10)
   10 format(1x,'note: the new interior points of the moved fitting point:'/ &
           ' zone, log rho, L/Lsun, log P, log r, log(m/M), log T, convective')
      call log_core_lines(heading)
      allocate(rows(max(size(log_rho), 1)))
      rows = unwritten_line
      write(rows,11) (first_zone+k-1, log_rho(k), luminosity_lsun(k), log_p(k), &
           log_r(k), log_m_fraction(k), log_t(k), convective(k), k = 1, size(log_rho))
   11 format(i5,1p6e16.8,l2)
      call log_core_lines(rows)
end subroutine log_new_interior_points

! ---------------------------------------------------------------
! The lines a caller wrote, without their trailing blanks, to unit, or
! (log_core_lines) to the run log through log_line.
subroutine write_core_lines(unit, lines)
      integer, intent(in) :: unit
      character(len=*), intent(in) :: lines(:)
      integer :: k
      do k = 1, size(lines)
         if (lines(k)(1:1) == unwritten_line) cycle
         write(unit,'(a)') trim(lines(k))
      end do
end subroutine write_core_lines

subroutine log_core_lines(lines)
      character(len=*), intent(in) :: lines(:)
      integer :: k
      do k = 1, size(lines)
         if (lines(k)(1:1) == unwritten_line) cycle
         call log_line(trim(lines(k)))
      end do
end subroutine log_core_lines

end module core_messages
