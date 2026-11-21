!----------------------------------------------------------------------
! stop_conditions
!----------------------------------------------------------------------
! The run's stops, in one place:
!  * the step_status protocol constants (evolve_step's contract with
!    run_yrec's model loop);
!  * the end age (reached_end_age: within 1 year of the card's target);
!  * the central-abundance stops (D, X, Y): one table, which both the
!    per-model check (abundance_stop_triggered) and the start-of-card
!    disarm pass (init_stop_conditions) walk;
!  * the structure limits (log L, Teff, log g, nu_max, an upper and a
!    lower limit each, per card);
!  * the star calibration's target radius (check_star_calibration);
!  * the configuration and NaN checks (check_rotation_initialised,
!    converged_model_is_nan).
! run_yrec calls init_stop_conditions once per card, right after the
! starting model is read; evolve_step calls check_stop_conditions once
! per converged model, after the model is written. A new stop is a
! further check inside check_stop_conditions, with its control's
! registry row, not a new public entry (core/README.md, "Add a stop
! condition").
!
! The abundance stops' thresholds are three controls
! (central_deuterium_stop, central_hydrogen_stop, central_helium_stop),
! which stop_value and set_stop_value select by row. A stop is
! configured when its threshold is positive; disarming negates it.
module stop_conditions
      use, intrinsic :: iso_fortran_env, only: dp => real64
      use calibration, only: check_star_calibration, store_calibration_model, &
           star_calib_cards_per_cycle
      use run_cards, only: card_rescale
      use star_info_lib, only: i_h1, i_h2, i_he4, star_info
      use core_messages, only: core_report, message_length, unwritten_line
      use math_lib
      implicit none
      private
      public :: step_continue, step_kind_card_done, step_leave_run_loop
      public :: reached_end_age
      public :: check_stop_conditions, init_stop_conditions
      public :: converged_model_is_nan
      public :: check_rotation_initialised

! evolve_step -> run_yrec model-loop protocol
      integer, parameter :: step_continue = 0        ! advance accepted
      integer, parameter :: step_kind_card_done = 1  ! age/abundance stop
      integer, parameter :: step_leave_run_loop = 2  ! target radius crossed

! The end age counts as reached within this many years of the card's
! target; years per Gyr.
      real(dp), parameter :: end_age_tolerance_yr = 1.0_dp, years_per_gyr = 1.0e9_dp

! the abundance-stop table: central xa slot and message letter per row
      integer, parameter :: nstops = 3
      integer, parameter :: stop_species(nstops) = [i_h2, i_h1, i_he4]
      character(len=1), parameter :: stop_letter(nstops) = ['D','X','Y']
      character(len=22), parameter :: stop_control(nstops) = &
           ['central_deuterium_stop', 'central_hydrogen_stop ', &
            'central_helium_stop   ']

contains

! ---------------------------------------------------------------
! Configuration check shared by run_yrec (after the starting model is
! read) and evolve_step (after a diverged-model reload): a rotating
! run whose model carries no rotation rate is an error (ierr = 1).
!   star reads: omega, physics%rotation_active
!   star writes: none
subroutine check_rotation_initialised(s, ierr)
      type(star_info), intent(inout) :: s
      integer, intent(inout) :: ierr
      character(len=message_length) :: lines(1)
      if ((s%omega(1) == 0) .and. (s%physics%rotation_active)) then
          lines = unwritten_line
          lines(1) = ' ERROR: rotation_active is on but the model''s central omega is 0:' &
               //' set set_initial_omega and initial_omega, or turn rotation_active off;' &
               //' run stopped'
          call core_report(lines)
          ierr = 1
      end if
end subroutine check_rotation_initialised

! ---------------------------------------------------------------
! The NaN guard. Nothing in the solver tests
! for NaN, and a NaN structure passes every convergence test (all
! comparisons are false), so a run that went non-finite (the
! zahb->tahb dt = 0 case before the heburn fix) kept "converging",
! wrote NaN models to the end of its budget and exited 0. Called by
! evolve_step on the converged structure, before it is written;
! a hit is a real error (positive ierr -> exit 1), not a stop.
!   star reads: age_gyr, dt, log_L_lsun, log_Teff, logP, logR, logRho,
!     logT, luminosity_lsun, model_number, nz
!   star writes: termination_reason
logical function converged_model_is_nan(s)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
      type(star_info), intent(inout) :: s
      integer :: nz, k
      character(len=24) :: what
      character(len=message_length) :: lines(1)

      converged_model_is_nan = .true.
      nz = s%nz
      what = ' '
      if (ieee_is_nan(s%log_L_lsun)) then
         what = 'log_L'
      else if (ieee_is_nan(s%log_Teff)) then
         what = 'log_Teff'
      else if (ieee_is_nan(s%age_gyr) .or. ieee_is_nan(s%dt)) then
         what = 'age/timestep'
      else
         do k = 1, nz
            if (ieee_is_nan(s%logT(k)) .or. ieee_is_nan(s%logRho(k)) &
                 .or. ieee_is_nan(s%logP(k)) .or. ieee_is_nan(s%logR(k)) &
                 .or. ieee_is_nan(s%luminosity_lsun(k))) then
               write(what,'(a,i0)') 'structure at zone ', k
               exit
            end if
         end do
         if (what == ' ') converged_model_is_nan = .false.
      end if
      if (converged_model_is_nan) then
         lines = unwritten_line
         write(lines,10) trim(what), s%model_number + 1
         call core_report(lines)
         s%termination_reason = 'NaN in '//trim(what)
      end if
   10 format(1x,'ERROR: step: NaN in ',a,' after model ',i0,' converged; run stopped')
end function converged_model_is_nan

! ---------------------------------------------------------------
! Per-model stop check, called by evolve_step after the converged
! model has been written. In order: the end-age stop, the configured
! central-abundance stops and the structure limits (each ends the kind
! card; the limits are not checked on a rescale card), then -- when a
! star calibration is running -- on an even card, its first model
! stored (store_calibration_model) and, from its second model on, the
! target-radius check (check_star_calibration), whose hit leaves the
! model loop so run_yrec goes on to the next card, a rescale.
!   star reads: card_kind, card_max_age_yr, control%calibrate_star_flag,
!     current_card, just_passed_target_radius_flag, star_found_flag,
!     termination_reason
!   star writes: none
subroutine check_stop_conditions(s, model_iteration, step_status)
      type(star_info), intent(inout) :: s
      integer, intent(in) :: model_iteration
      integer, intent(out) :: step_status

      step_status = step_continue

      if (reached_end_age(s)) then
         write(s%termination_reason,'(a,es10.3,a)') &
              'target age reached (', &
              s%card_max_age_yr(s%current_card), ' yr)'
         step_status = step_kind_card_done
         return
      end if

      if (abundance_stop_triggered(s)) then
         step_status = step_kind_card_done
         return
      end if

! Structure limits: log_L / Teff / log g / nu_max
! against the current kind card's *_upper_limit(nk) /
! *_lower_limit(nk) values -- per-card arrays like the other
! stopping criteria (a limit at its +-1d99 sentinel is off). Not
! checked on pure-rescale relax cards, where the structure is
! mid-relaxation.
      if (s%card_kind(s%current_card) /= card_rescale) then
         if (structure_limit_stop_triggered(s)) then
            step_status = step_kind_card_done
            return
         end if
      end if

! The star calibration, on its evolving (even) cards: the card's first
! model is kept as the one the second is compared with
! (store_calibration_model); from the second on, has the track crossed
! the target radius R*? If so, the run goes on to the next pair of cards
! (check_star_calibration).
      if (s%control%calibrate_star_flag .and. .not. s%star_found_flag) then
         if (mod(s%current_card,star_calib_cards_per_cycle) == 0) then
            if (model_iteration == 1) then
               call store_calibration_model(s)
            else
               call check_star_calibration(s)
               if (s%just_passed_target_radius_flag) then
                  step_status = step_leave_run_loop
               end if
            end if
         end if
      end if
end subroutine check_stop_conditions

! ---------------------------------------------------------------
! Structure-limit stops: each configured limit is checked
! against the freshly computed observables (compute_observables runs
! before this, so log_g_surface and the scaling-relation nu_max_uhz are
! current). Prints one STOP line per hit to the terminal and the
! run log.
!   star reads: control%log_g_lower_limit, control%log_g_upper_limit,
!     control%log_L_lower_limit, control%log_L_upper_limit,
!     control%nu_max_lower_limit, control%nu_max_upper_limit,
!     control%Teff_lower_limit, control%Teff_upper_limit, current_card,
!     log_g_surface, log_L_lsun, log_Teff, nu_max_uhz
!   star writes: termination_reason
logical function structure_limit_stop_triggered(s)
      type(star_info), intent(inout) :: s
      integer :: nk
      integer, parameter :: nlim = 4
! a limit at its +-1d99 sentinel is off: the test below is against
! this slightly smaller magnitude
      real(dp), parameter :: limit_active_below = 0.9d99
      character(len=7), parameter :: qname(nlim) = &
           ['log_L  ', 'Teff   ', 'log_g  ', 'nu_max ']
      real(dp) :: qval(nlim), qup(nlim), qlo(nlim)
      integer :: k
      character(len=message_length) :: lines(1)

      nk = s%current_card
      qval = [s%log_L_lsun, exp10(s%log_Teff), s%log_g_surface, &
              s%nu_max_uhz]
      qup = [s%control%log_L_upper_limit(nk), s%control%Teff_upper_limit(nk), &
             s%control%log_g_upper_limit(nk), s%control%nu_max_upper_limit(nk)]
      qlo = [s%control%log_L_lower_limit(nk), s%control%Teff_lower_limit(nk), &
             s%control%log_g_lower_limit(nk), s%control%nu_max_lower_limit(nk)]

      structure_limit_stop_triggered = .false.
      do k = 1, nlim
         if (qup(k) < limit_active_below .and. qval(k) > qup(k)) then
            lines = unwritten_line
            write(lines,10) trim(qname(k)), qval(k), 'above', &
                 trim(qname(k))//'_upper_limit', qup(k)
            call core_report(lines)
            s%termination_reason = &
                 trim(qname(k))//' above '//trim(qname(k))//'_upper_limit'
            structure_limit_stop_triggered = .true.
         else if (qlo(k) > -limit_active_below .and. qval(k) < qlo(k)) then
            lines = unwritten_line
            write(lines,10) trim(qname(k)), qval(k), 'below', &
                 trim(qname(k))//'_lower_limit', qlo(k)
            call core_report(lines)
            s%termination_reason = &
                 trim(qname(k))//' below '//trim(qname(k))//'_lower_limit'
            structure_limit_stop_triggered = .true.
         end if
      end do
   10 format(1x,'STOP: ',a,' =',es12.4,1x,a,1x,a,' =',es12.4)
end function structure_limit_stop_triggered

! ---------------------------------------------------------------
! The current age is at (within 1 year of) the current card's target
! end age. Also used directly by evolve_step BEFORE the model is
! written, to keep the final model's saved timestep from being
! zeroed (that use runs earlier than check_stop_conditions can).
!   star reads: age_gyr, card_max_age_yr, card_stops_active,
!     current_card
!   star writes: none
logical function reached_end_age(s)
      type(star_info), intent(inout) :: s
      integer :: nk
      nk = s%current_card
      reached_end_age = s%card_stops_active(nk) .and. &
           s%card_max_age_yr(nk) > 0.0d0 .and. &
           (s%card_max_age_yr(nk)-s%age_gyr*years_per_gyr) <= end_age_tolerance_yr
end function reached_end_age

! ---------------------------------------------------------------
! Post-step trigger check: has any configured central-abundance stop
! been crossed? Reports "STOP: central <el> = ... below <control> = ..."
! per hit, to the terminal and the run log (the structure limits' form).
!   star reads: card_stops_active, current_card, xa
!   star writes: termination_reason
logical function abundance_stop_triggered(s)
      type(star_info), intent(inout) :: s
      integer :: k, nk
      character(len=message_length) :: lines(1)
      nk = s%current_card
      abundance_stop_triggered = .false.
      do k = 1, nstops
         if (s%card_stops_active(nk) .and. stop_value(s, k,nk) > 0.0d0 .and. &
             s%xa(stop_species(k),1) < stop_value(s, k,nk)) then
            lines = unwritten_line
            write(lines,10) stop_letter(k), s%xa(stop_species(k),1), &
                 trim(stop_control(k)), stop_value(s, k,nk)
            call core_report(lines)
            s%termination_reason = &
                 'central '//stop_letter(k)//' below stop value'
            abundance_stop_triggered = .true.
         end if
      end do
   10 format(1x,'STOP: central ',a,' =',es12.4,' below ',a,' =',es12.4)
end function abundance_stop_triggered

! ---------------------------------------------------------------
! Start-of-card setup (run_yrec, after the starting model is read):
! any stop whose target the starting model already satisfies is
! disarmed (threshold negated) so the run doesn't stop at model 1,
! with a note to the terminal and the run log that names the stop and
! its threshold.
!   star reads: card_stops_active, current_card, xa
!   star writes: termination_reason
subroutine init_stop_conditions(s)
      type(star_info), intent(inout) :: s
      integer :: k, nk
      character(len=message_length) :: lines(1)
      nk = s%current_card
! default end-of-card reason; overridden by whichever stop fires
! (read by run_log's end-of-run summary)
      s%termination_reason = 'model budget exhausted'
      if (.not. s%card_stops_active(nk)) return
      do k = 1, nstops
         if (stop_value(s, k,nk) > 0.0d0 .and. &
             s%xa(stop_species(k),1) < stop_value(s, k,nk)) then
            lines = unwritten_line
            write(lines,10) stop_letter(k), s%xa(stop_species(k),1), &
                 trim(stop_control(k)), stop_value(s, k,nk)
            call core_report(lines)
            call set_stop_value(s, k, nk, -stop_value(s, k,nk))
         end if
      end do
   10 format(1x,'note: starting model: central ',a,' =',es12.4, &
           ' is already below ',a,' =',es12.4,'; that stop is off for this card')
end subroutine init_stop_conditions

! ---------------------------------------------------------------
!   star reads: card_central_deuterium_stop, card_central_helium_stop,
!     card_central_hydrogen_stop
!   star writes: none
real(dp) function stop_value(s, k, nk)
      type(star_info), intent(inout) :: s
      integer, intent(in) :: k, nk
      select case (k)
      case (1);      stop_value = s%card_central_deuterium_stop(nk)
      case (2);      stop_value = s%card_central_hydrogen_stop(nk)
      case default;  stop_value = s%card_central_helium_stop(nk)
      end select
end function stop_value

!   star reads: none
!   star writes: card_central_deuterium_stop, card_central_helium_stop,
!     card_central_hydrogen_stop
subroutine set_stop_value(s, k, nk, val)
      type(star_info), intent(inout) :: s
      integer, intent(in) :: k, nk
      real(dp), intent(in) :: val
      select case (k)
      case (1);      s%card_central_deuterium_stop(nk) = val
      case (2);      s%card_central_hydrogen_stop(nk) = val
      case default;  s%card_central_helium_stop(nk) = val
      end select
end subroutine set_stop_value

! ---------------------------------------------------------------
! Sources
!   The stops were duplicated between run_yrec and evolve_step until the
!   2026 readability work gathered them here: the end-age test existed as
!   four copies in evolve_step, and the abundance table removed the F77's
!   copy-paste bug, in which the disarm branch for hydrogen negated the
!   deuterium threshold and printed the deuterium values. The single-entry
!   protocol, the structure limits and the configuration error returned
!   through ierr (instead of a stop) are from 2026; the NaN guard is the
!   bug sweep's (Batch 3): a run that went non-finite (the zahb->tahb
!   dt = 0 case before the heburn fix) used to converge on NaN to the end
!   of its budget and exit 0.
end module stop_conditions
