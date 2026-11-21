!----------------------------------------------------------------------
! calibration
!----------------------------------------------------------------------
! The calibration loops: the run-list setup before a calibration
! (setup_solar_calibration, setup_star_calibration), the check after
! each run that declares convergence or sets up the next trial
! (check_solar_calibration, check_star_calibration), and the star
! calibration's verdict at the end of a card
! (end_star_calibration_card).
module calibration
      use, intrinsic :: iso_fortran_env, only: dp => real64
      use star_info_lib, only: star_info
      use control_slots, only: i_target_x, i_target_z, n_rescale_targets
      use run_cards, only: card_evolve
      implicit none
      private
      public :: check_solar_calibration, check_star_calibration, setup_solar_calibration, setup_star_calibration, &
           end_star_calibration_card, store_calibration_model
! the fixed partial derivatives, which the Monte-Carlo summary prints
      public :: dlogl_dx_fixed, dlogr_dx_fixed, dlogl_dalpha_fixed, dlogr_dalpha_fixed

! The star calibration's cards per pass: an odd card rescales, the even
! card after it evolves.
      integer, parameter, public :: star_calib_cards_per_cycle = 2

! The solar calibration's fixed empirical partial derivatives of log L
! and log R with respect to the hydrogen fraction X and the mixing length
! alpha (LLP 6/28/09), dimensionless. The comments give the fitted values
! and their RMS errors; the fit recorded for d log L/d alpha, +0.139, is
! ten times the value used.
      real(dp), parameter :: &
           dlogl_dx_fixed = -3.78d0, &          ! fit: -3.783, RMS error .070
           dlogr_dx_fixed = -0.89d0, &          ! fit: -0.890, RMS error .048
           dlogl_dalpha_fixed = 0.0139d0, &     ! fit as recorded: +0.139, RMS error .0022
           dlogr_dalpha_fixed = -0.050d0        ! fit: -0.0504, RMS error .0059

! The settling card of each solar-calibration triple stops at this age
! (times the Monte-Carlo age factor) [yr]; the star calibration's final
! run converts its age at R* from Gyr [yr/Gyr].
      real(dp), parameter :: settling_age_yr = 1.0e8_dp, years_per_gyr = 1.0e9_dp

contains

! ---------------------------------------------------------------
!----------------------------------------------------------------------
! check_solar_calibration (formerly chkcal)
!----------------------------------------------------------------------
! Tests whether the model at the end of a calibration triple is a
! converged solar model: |log(L/Lsun)| < luminosity_tolerance and
! |log(R/Rsun)| < radius_tolerance, and, when calibrate_solar_zx is
! set with a positive target_solar_zx, also
! |log(Z/X) - log(Z/X)_target| < zx_tolerance. If so, it sets
! solar_calibration_converged and returns. If not, it takes one Newton
! step in (X, alpha) with the fixed empirical partial derivatives of
! log L and log R (the *_fixed parameters above, which the Monte-Carlo
! summary prints), rescales Z by the Z/X mismatch when calibrate_solar_zx is
! set, and writes the new envelope (X, Z, alpha) into the next triple's
! cards.
!
! Called after every completed triple (mod(current_card,3) == 0; the protocol
! comment in run_yrec's run loop is the reference): card 3k+1
! rescales, 3k+2 settles to 1e8 yr, 3k+3 evolves to the solar age.
! The current guess is read from run_index-2 (this triple's rescale
! card), and the corrected one is written into run_index+1 .. +3.
!
! Inputs: log_r_rsun = log(R/Rsun) of the model (zero for the Sun),
! with log(L/Lsun) the star's log_L_lsun, and current_zx, the surface
! Z/X; run_index is the star's current_card.
!   star reads: control%calibrate_solar_zx,
!     control%luminosity_tolerance, control%radius_tolerance,
!     control%target_solar_zx, control%zx_tolerance, current_card,
!     log_L_lsun
!   star writes: card_initial_x, card_initial_z,
!     card_mixing_length_alpha, card_rescale_targets, delta_alpha,
!     delta_x, log_l_lsun_prev_check, log_r_rsun_prev_check,
!     solar_calibration_converged
subroutine check_solar_calibration(s, log_r_rsun, current_zx)

      use math_lib
      implicit none
      type(star_info), intent(inout) :: s

      real(dp), intent(in) :: log_r_rsun
      real(dp), intent(in) :: current_zx

! --- locals ---
      integer :: run_index
      real(dp) :: log_l_lsun, log_zx_mismatch, delta_z

      log_l_lsun = s%log_L_lsun
      run_index = s%current_card

! Converged when L and R match the Sun (and Z/X its target, when that
! is calibrated too).
      if(abs(log_l_lsun) < s%control%luminosity_tolerance .and. &
           abs(log_r_rsun) < s%control%radius_tolerance)then
! The Z/X test.
         if(s%control%calibrate_solar_zx .and.s%control%target_solar_zx > 0.0d0)then
            log_zx_mismatch = log10(current_zx)-log10(s%control%target_solar_zx)
            if(abs(log_zx_mismatch) < s%control%zx_tolerance)then
               s%solar_calibration_converged = .true.
               return
            end if
         else
! A calibrated solar model: flag it and return.
            s%solar_calibration_converged = .true.
            return
         end if
      end if

! The Newton step, with the fixed partial derivatives. (The original code
! also had a run_index-based estimate of them, which an unconditional
! jump always bypassed; it has been removed.)
!
! The Newton step: the corrections that zero log L and log R solve
!   dlum_dx dX + dlum_dalpha dalpha = -log L
!   drad_dx dX + drad_dalpha dalpha = -log R,
! which gives
!   dalpha = (log L drad_dx/dlum_dx - log R)
!            / (drad_dalpha - dlum_dalpha drad_dx/dlum_dx),
!   dX     = -(log L + dlum_dalpha dalpha)/dlum_dx.
      s%delta_alpha = ((log_l_lsun*dlogr_dx_fixed/dlogl_dx_fixed-log_r_rsun)/ &
           (dlogr_dalpha_fixed-dlogl_dalpha_fixed*dlogr_dx_fixed/dlogl_dx_fixed))
      s%delta_x = -(log_l_lsun + dlogl_dalpha_fixed*s%delta_alpha)/dlogl_dx_fixed
      s%card_mixing_length_alpha(run_index+1) = &
           s%card_mixing_length_alpha(run_index-2)+s%delta_alpha
      s%card_mixing_length_alpha(run_index+2) = s%card_mixing_length_alpha(run_index+1)
      s%card_mixing_length_alpha(run_index+3) = s%card_mixing_length_alpha(run_index+1)
! Z/X calibration: Z_new = Z_old (Z/X)_target / (Z/X)_current.
      if(s%control%calibrate_solar_zx)then
         s%card_rescale_targets(i_target_z,run_index+1) = &
              s%card_rescale_targets(i_target_z,run_index-2)*s%control%target_solar_zx/current_zx
         delta_z = s%card_rescale_targets(i_target_z,run_index+1) - &
              s%card_rescale_targets(i_target_z,run_index-2)
         s%card_initial_z(run_index+1) = s%card_rescale_targets(i_target_z,run_index+1)
         s%card_initial_z(run_index+2) = s%card_rescale_targets(i_target_z,run_index+1)
         s%card_initial_z(run_index+3) = s%card_rescale_targets(i_target_z,run_index+1)
      end if
      s%card_rescale_targets(i_target_x,run_index+1) = s%card_rescale_targets(i_target_x,run_index-2)+s%delta_x
      s%card_initial_x(run_index+1) = s%card_rescale_targets(i_target_x,run_index+1)
      s%card_initial_x(run_index+2) = s%card_rescale_targets(i_target_x,run_index+1)
      s%card_initial_x(run_index+3) = s%card_rescale_targets(i_target_x,run_index+1)
! The Newton step's five lines, to the terminal and the run log.
      call report_values([log_l_lsun, s%log_l_lsun_prev_check, &
           log_l_lsun-s%log_l_lsun_prev_check], "New BL, Old BL, Delta BL: ")
      call report_values([log_r_rsun, s%log_r_rsun_prev_check, &
           log_r_rsun-s%log_r_rsun_prev_check], "New RL, Old RL, Delta RL: ")
      call report_values([s%card_rescale_targets(i_target_x,run_index+1), &
           s%card_rescale_targets(i_target_x,run_index-2), s%delta_x], "New X, Old X, DX: ")
      call report_values([s%card_mixing_length_alpha(run_index+1), &
           s%card_mixing_length_alpha(run_index-2), s%delta_alpha], "New A, Old A, DA: ")
      if(s%control%calibrate_solar_zx)then
         call report_values([s%card_rescale_targets(i_target_z,run_index+1), &
              s%card_rescale_targets(i_target_z,run_index-2), delta_z], "New Z, Old Z, DZ: ")
      end if
      s%log_l_lsun_prev_check = log_l_lsun
      s%log_r_rsun_prev_check = log_r_rsun
end subroutine check_solar_calibration

! The solar calibration's Newton-step lines: text and values, list-
! directed, to the terminal and the run log.
subroutine report_values(values, text)
      use core_messages, only: core_log_values, core_terminal_values
      real(dp), intent(in) :: values(:)
      character(len=*), intent(in) :: text
      call core_terminal_values(values, text=text)
      call core_log_values(values, text=text)
end subroutine report_values

! ---------------------------------------------------------------
!----------------------------------------------------------------------
! check_star_calibration (formerly chkscal)
!----------------------------------------------------------------------
! The star-calibration check, called for every model after the first
! of an even card (the odd cards rescale, the even cards evolve; see
! check_stop_conditions, which stores the card's first model with
! store_calibration_model). It tests whether the track has just crossed
! the target radius R* (in either direction) since the previous model
! of this pass. If not, it stores the model's L, age and R
! (store_calibration_model) and returns. If so, it interpolates log L and the
! age to R*, linearly in R, and then either
!  - finds |L(R*) - L*| <= target_star_luminosity_tolerance (in Lsun,
!    a linear tolerance), sets star_found_flag, and arms one more run,
!    stopped at the interpolated age, in the next pair of cards; or
!  - sets X for the next pair: on the first pass (card 2), X - 0.01
!    (Y + 0.01 at fixed Z); after that, a secant step in X against
!    log L(R*).
! A crossing on a card with no pair of cards after it (the last card,
! num_cards = max_runs) sets up nothing: the calibration ends there, and
! termination_reason gives its verdict (R* and L* reached with no card
! left for the final run, or not converged).
! The model is the star's: log_L_lsun, log_Teff, age_gyr (Gyr), on the
! card current_card (run_index below).
!   star reads: age_gyr, age_gyr_prev_model,
!     calibration_target_radius_rsun, control%target_luminosity_lsun,
!     control%target_star_luminosity_tolerance, current_card,
!     log_L_lsun, log_l_lsun_prev_model, num_cards, r_rsun_prev_model
!   star writes: age_gyr_at_target_radius, card_initial_x,
!     card_max_age_yr, card_rescale_targets, card_stops_active,
!     just_passed_target_radius_flag, log_l_lsun_at_target_radius,
!     log_l_lsun_at_target_radius_prev_run, star_found_flag,
!     termination_reason
subroutine check_star_calibration(s)

      use core_messages, only: core_log, core_log_values, core_terminal, core_terminal_values, &
           message_length, unwritten_line
      use math_lib
      implicit none
      type(star_info), intent(inout) :: s

! locals
      real(dp) :: log_l_lsun, current_age
      integer :: run_index
      real(dp) :: r_rsun_current
      logical :: crossed
      real(dp) :: dlogl_dr, dage_dr
      real(dp) :: new_x, prev_x, dx_dlogl
      logical :: luminosity_matches
      character(len=message_length) :: lines(1)
! The step in X that seeds the second calibration run (the "Y=Y+0.01"
! of the messages below).
      real(dp), parameter :: x_calibration_step = 0.01d0

! The quantities involved:
!   star%star_found_flag                  true once a track passes
!                                         through both R* and L*
!   star%just_passed_target_radius_flag   true if this model has just
!                                         crossed R*
!   control%target_luminosity_lsun           L*/Lsun, reached by adjusting X
!   control%target_star_luminosity_tolerance the tolerance on L/Lsun at R*
!   calibration_target_radius_rsun        R*/Rsun (linear)
!   r_rsun_current                        R/Rsun of this model (linear)
!   star%r_rsun_prev_model                 R/Rsun of the previous model
!                                         (linear)
!   current_age, star%age_gyr_prev_model      age of this and of the
!                                         previous model (Gyr)
!   star%age_gyr_at_target_radius             age at R* (Gyr)
!   log_l_lsun, star%log_l_lsun_prev_model     log(L/Lsun) of this and of the
!                                         previous model
!   star%log_l_lsun_at_target_radius           log(L/Lsun) at R*
!   star%log_l_lsun_at_target_radius_prev_run  the same, from the previous run
!   prev_x                                X of the previous run,
!                                         card_rescale_targets(i_target_x, run_index-1)
!
! Has the track crossed R*? R/Rsun = sqrt(L/(4 pi sigma))/(Teff^2 Rsun).
! If it has not, store this model's L, age and R and return.
      log_l_lsun = s%log_L_lsun
      current_age = s%age_gyr
      run_index = s%current_card
      s%just_passed_target_radius_flag=.false.
      r_rsun_current = model_radius_rsun(s)
      if (r_rsun_current > s%r_rsun_prev_model) then
         crossed = r_rsun_current > s%calibration_target_radius_rsun .and. &
              s%r_rsun_prev_model <= s%calibration_target_radius_rsun
      else
         crossed = r_rsun_current < s%calibration_target_radius_rsun .and. &
              s%r_rsun_prev_model >= s%calibration_target_radius_rsun
      end if
      if (.not. crossed) then
         call store_calibration_model(s)
         return
      end if

      lines = unwritten_line
      lines(1) = ' star calibration: crossed R*'
      call core_terminal(lines)
      lines(1)(1:1) = '#'
      call core_log(lines)
      s%just_passed_target_radius_flag = .true.

! The previous model lies on one side of R* and this one on the other:
! interpolate log L and the age to R*, linearly in R/Rsun,
!   log L(R*) = log L + (d log L/dR) (R* - R),
!   age(R*)   = age + (d age/dR) (R* - R).
      dlogl_dr = (log_l_lsun-s%log_l_lsun_prev_model)/ &
           (r_rsun_current-s%r_rsun_prev_model)
      s%log_l_lsun_at_target_radius = log_l_lsun + &
           dlogl_dr*(s%calibration_target_radius_rsun-r_rsun_current)
      dage_dr = (current_age-s%age_gyr_prev_model)/ &
           (r_rsun_current-s%r_rsun_prev_model)
      s%age_gyr_at_target_radius = current_age + &
           dage_dr*(s%calibration_target_radius_rsun-r_rsun_current)
      call core_terminal_values([s%card_rescale_targets(i_target_x,run_index-1), &
           s%log_l_lsun_at_target_radius], text=' star calibration: X, log L/Lsun at R* =')
      call core_log_values([s%card_rescale_targets(i_target_x,run_index-1), &
           s%log_l_lsun_at_target_radius], text='#star calibration: X, log L/Lsun at R* =')
      luminosity_matches = &
           abs(exp10(s%log_l_lsun_at_target_radius)-s%control%target_luminosity_lsun) &
           <= s%control%target_star_luminosity_tolerance
! No pair of cards follows this one (the run arrays end at num_cards):
! the calibration ends with this crossing, and its verdict.
      if (run_index + star_calib_cards_per_cycle > s%num_cards) then
         if (luminosity_matches) then
            s%termination_reason = &
                 'star calibration: R* and L* reached on the last card, no card left for the final run'
         else
            write(s%termination_reason,'(a,i0,a)') &
                 'star calibration NOT converged in ', s%num_cards, ' cards'
         end if
         return
      end if
      if (luminosity_matches) then
! The track passes through the target L and R. Do one more run with the
! same X, stopped at the interpolated age at R* (converted from Gyr to
! yr).
         s%star_found_flag=.true.
         s%card_stops_active(run_index+1) = .true.
         s%card_max_age_yr(run_index+1) = s%age_gyr_at_target_radius*years_per_gyr
         s%card_stops_active(run_index+2) = .true.
         s%card_max_age_yr(run_index+2) = s%age_gyr_at_target_radius*years_per_gyr
         s%card_rescale_targets(i_target_x,run_index+1) = s%card_rescale_targets(i_target_x,run_index-1)
         s%card_initial_x(run_index+1) = s%card_rescale_targets(i_target_x,run_index+1)
         s%card_initial_x(run_index+2) = s%card_initial_x(run_index+1)
         call core_terminal_values([s%age_gyr_at_target_radius], &
              text=' star calibration: R* and L* reached; final run to the age (Gyr)')
         call core_log_values([s%age_gyr_at_target_radius], &
              text='#star calibration: R* and L* reached; final run to the age (Gyr)')
      else if (run_index == star_calib_cards_per_cycle) then
! First pass (the first evolving card): save log L at R*, lower X by
! x_calibration_step (Y up by the same at fixed Z), and start the next
! run.
         s%log_l_lsun_at_target_radius_prev_run = s%log_l_lsun_at_target_radius
         prev_x = s%card_rescale_targets(i_target_x,run_index-1)
         new_x = prev_x - x_calibration_step
         s%card_rescale_targets(i_target_x,run_index+1) = new_x
         s%card_initial_x(run_index+1) = new_x
         s%card_initial_x(run_index+2) = new_x
         lines = unwritten_line
         write(lines,'(a,f5.3,a,1pe23.15)') ' star calibration, first pass: X lowered by ', &
              x_calibration_step, ' (Y raised), next X = ', new_x
         call core_terminal(lines)
         lines(1)(1:1) = '#'
         call core_log(lines)
      else
! Later passes (cards 4, 6, 8, ...): a secant step from this run's and
! the previous run's X and log L at R*,
!   dX/dlog L = (X_n - X_n-1)/(log L(R*)_n - log L(R*)_n-1),
!   X_new = X_n + (dX/dlog L) (log L* - log L(R*)_n),
! with X_n = card_rescale_targets(i_target_x, run_index-1) and
! X_n-1 = card_rescale_targets(i_target_x, run_index-3).
! Save log L(R*) and start the next run.
         new_x = s%card_rescale_targets(i_target_x, run_index-1)
         prev_x = s%card_rescale_targets(i_target_x, run_index-3)
         dx_dlogl = (new_x-prev_x)/ &
              (s%log_l_lsun_at_target_radius-s%log_l_lsun_at_target_radius_prev_run)
         new_x = dx_dlogl*(log10(s%control%target_luminosity_lsun)- &
              s%log_l_lsun_at_target_radius)+new_x
         lines = unwritten_line
         write(lines,'(a,i0,a,1pe23.15)') ' star calibration: secant step, card ', run_index, &
              ', next X = ', new_x
         call core_terminal(lines)
         lines(1)(1:1) = '#'
         call core_log(lines)
         s%log_l_lsun_at_target_radius_prev_run = s%log_l_lsun_at_target_radius
         s%card_rescale_targets(i_target_x,run_index+1) = new_x
         s%card_initial_x(run_index+1) = new_x
         s%card_initial_x(run_index+2) = new_x
      end if
end subroutine check_star_calibration

! ---------------------------------------------------------------
! The model's L, age and R kept as the star calibration's previous
! model, the one the next model's radius is compared with. Called for a
! model that did not cross R* (check_star_calibration) and for the first
! model of each even card (check_stop_conditions), so that every pass
! compares models of its own track from its first model on; until
! 2026-11 a pass's second model was compared with R = 0, or with the
! previous pass's last model, and a track that starts above R* "crossed"
! it there (docs/bug_sweep.md M328).
!   star reads: age_gyr, log_L_lsun
!   star writes: age_gyr_prev_model, log_l_lsun_prev_model,
!     r_rsun_prev_model
subroutine store_calibration_model(s)
      type(star_info), intent(inout) :: s
      s%log_l_lsun_prev_model = s%log_L_lsun
      s%age_gyr_prev_model = s%age_gyr
      s%r_rsun_prev_model = model_radius_rsun(s)
end subroutine store_calibration_model

! ---------------------------------------------------------------
! R/Rsun of the star's model, from L = 4 pi R^2 sigma Teff^4:
! R/Rsun = sqrt(L/(4 pi sigma))/(Teff^2 Rsun).
!   star reads: log_L_lsun, log_Teff, solar_luminosity_cgs,
!     solar_radius_cgs
!   star writes: none
real(dp) function model_radius_rsun(s) result(r_rsun)
      use physical_constants, only: c4pi, csig
      use math_lib
      type(star_info), intent(inout) :: s
      real(dp) :: teff
      teff = exp10(s%log_Teff)
      r_rsun = sqrt((exp10(s%log_L_lsun))*s%solar_luminosity_cgs/ &
           (c4pi*csig))/(teff*teff*s%solar_radius_cgs)
end function model_radius_rsun

! ---------------------------------------------------------------
!----------------------------------------------------------------------
! setup_solar_calibration (legacy setcal.f)
!----------------------------------------------------------------------
! Sets up the run list for an automatic solar calibration from the
! three seed cards (card 1 rescales, card 2 settles, card 3 evolves to
! the solar age):
!  - num_cards becomes max_runs-2 = 48 cards, i.e. 16 triples;
!  - every card takes card 1's X, Z, alpha and envelope-mass request;
!  - cards 4, 7, ..., 46 repeat card 1's rescaling (a fresh model read
!    with card 1's rescale parameters);
!  - cards 5, 8, ..., 47 continue the model in memory (card_kind 1,
!    evolve) with card 2's model count, stop age and timestep;
!  - cards 6, 9, ..., 48 do the same with card 3's.
! Card 2 is hardwired to stop at 1e8 yr and card 3 at target_solar_age,
! both times age_scale_factor (the Monte-Carlo age factor, 1 otherwise),
! and their timestep overrides are scaled by the same factor.
! check_solar_calibration writes each new (X, Z, alpha) guess into the
! next triple.
!   star reads: control%target_solar_age
!   star writes: card_fixed_timestep_active, card_fixed_timestep_yr,
!     card_from_starting_model, card_initial_x, card_initial_z,
!     card_kind, card_log_fit_point_mass_fraction, card_max_age_yr,
!     card_mixing_length_alpha, card_moves_fit_point, card_num_models,
!     card_rescale_targets, card_stops_active, card_z_ramp_core_z,
!     card_z_ramp_inner_mass_fraction, card_z_ramp_outer_mass_fraction,
!     num_cards, solar_calibration_converged
subroutine setup_solar_calibration(s, age_scale_factor)

      use control_slots, only: max_runs
      implicit none
      type(star_info), intent(inout) :: s

      real(dp), intent(in) :: age_scale_factor
! --- locals ---
      integer :: i, j
! 48 cards: 16 three-card calibration cycles (the run arrays have
! max_runs = 50 slots, state/control_slots.f90).
      integer, parameter :: num_calibration_runs = max_runs-2

! Card 1's composition, mixing length and envelope-mass request go to
! every card.
      s%num_cards = num_calibration_runs
      do i = 2,num_calibration_runs
         s%card_initial_x(i) = s%card_initial_x(1)
         s%card_initial_z(i) = s%card_initial_z(1)
         s%card_mixing_length_alpha(i) = s%card_mixing_length_alpha(1)
         s%card_moves_fit_point(i) = s%card_moves_fit_point(1)
         s%card_log_fit_point_mass_fraction(i) = s%card_log_fit_point_mass_fraction(1)
      end do
! The rescale cards repeat card 1.
      do i = 4,num_calibration_runs-2,3
         s%card_kind(i) = s%card_kind(1)
         s%card_from_starting_model(i) = .true.
         s%card_num_models(i) = s%card_num_models(1)
         s%card_z_ramp_core_z(i) = s%card_z_ramp_core_z(1)
         s%card_z_ramp_inner_mass_fraction(i) = s%card_z_ramp_inner_mass_fraction(1)
         s%card_z_ramp_outer_mass_fraction(i) = s%card_z_ramp_outer_mass_fraction(1)
         do j = 1,n_rescale_targets
            s%card_rescale_targets(j,i) = s%card_rescale_targets(j,1)
         end do
      end do
! Card 2 stops at 1e8 yr and card 3 at target_solar_age (legacy
! CALSOLAGE; MHP 06/13), both scaled by age_scale_factor, as are their
! timesteps.
      s%card_max_age_yr(2) = settling_age_yr*age_scale_factor
      s%card_fixed_timestep_yr(2) = s%card_fixed_timestep_yr(2)*age_scale_factor
      s%card_max_age_yr(3) = s%control%target_solar_age*age_scale_factor
      s%card_fixed_timestep_yr(3) = s%card_fixed_timestep_yr(3)*age_scale_factor
! The settling cards repeat card 2.
      do i = 5,num_calibration_runs-1,3
         s%card_kind(i) = card_evolve
         s%card_from_starting_model(i) = .false.
         s%card_num_models(i) = s%card_num_models(2)
         s%card_max_age_yr(i) = s%card_max_age_yr(2)
         s%card_stops_active(i) = s%card_stops_active(2)
         s%card_fixed_timestep_yr(i) = s%card_fixed_timestep_yr(2)
         s%card_fixed_timestep_active(i) = s%card_fixed_timestep_active(2)
      end do
! The cards that evolve to the solar age repeat card 3.
      do i = 6,num_calibration_runs,3
         s%card_kind(i) = card_evolve
         s%card_from_starting_model(i) = .false.
         s%card_num_models(i) = s%card_num_models(3)
         s%card_max_age_yr(i) = s%card_max_age_yr(3)
         s%card_stops_active(i) = s%card_stops_active(3)
         s%card_fixed_timestep_yr(i) = s%card_fixed_timestep_yr(3)
         s%card_fixed_timestep_active(i) = s%card_fixed_timestep_active(3)
      end do
      s%solar_calibration_converged = .false.
      return
end subroutine setup_solar_calibration

! ---------------------------------------------------------------
!----------------------------------------------------------------------
! setup_star_calibration (legacy setscal.f)
!----------------------------------------------------------------------
! Sets up the run list to evolve a model to a target point in the HR
! diagram: the target luminosity L* (target_luminosity_lsun) and either
! the target Teff or the target radius R* (specify_teff_flag); the
! other follows from L = 4 pi R^2 sigma Teff^4. num_cards becomes
! max_runs = 50 cards (25 pairs). Every card takes card 1's X, Z, alpha
! and envelope-mass request; the odd cards 3, 5, ..., 49 repeat card
! 1's rescaling, and the even cards 4, 6, ..., 50 continue the model
! with card 2's model count, stop age and timestep, as in
! setup_solar_calibration.
!   star reads: control%specify_teff_flag,
!     control%target_luminosity_lsun, solar_luminosity_cgs,
!     solar_radius_cgs
!   star writes: calibration_target_radius_rsun,
!     calibration_target_teff, card_fixed_timestep_active,
!     card_fixed_timestep_yr, card_from_starting_model, card_initial_x,
!     card_initial_z, card_kind, card_log_fit_point_mass_fraction,
!     card_max_age_yr, card_mixing_length_alpha, card_moves_fit_point,
!     card_num_models, card_rescale_targets, card_stops_active,
!     card_z_ramp_core_z, card_z_ramp_inner_mass_fraction,
!     card_z_ramp_outer_mass_fraction, just_passed_target_radius_flag,
!     num_cards, r_rsun_prev_model, star_found_flag
subroutine setup_star_calibration(s)

      use control_slots, only: max_runs
      use core_messages, only: core_log_values, core_terminal_values
      use physical_constants, only: c4pi, csig
      use math_lib
      implicit none
      type(star_info), intent(inout) :: s
! --- locals ---
      integer :: i, j

      s%star_found_flag = .false.
      s%just_passed_target_radius_flag = .false.
! R*/Rsun = sqrt(L* Lsun/(4 pi sigma))/(Teff*^2 Rsun), or
! Teff* = [L* Lsun/(4 pi sigma R*^2 Rsun^2)]^(1/4).
      if (s%control%specify_teff_flag) then
         s%calibration_target_radius_rsun = sqrt(s%control%target_luminosity_lsun* &
              s%solar_luminosity_cgs/(c4pi*csig))/(s%calibration_target_teff*s%calibration_target_teff* &
              s%solar_radius_cgs)
      else
         s%calibration_target_teff = pow((s%control%target_luminosity_lsun*s%solar_luminosity_cgs)/ &
              (c4pi*csig*s%calibration_target_radius_rsun*s%calibration_target_radius_rsun* &
              s%solar_radius_cgs*s%solar_radius_cgs), 0.25d0)
      end if
! No previous model yet.
      s%r_rsun_prev_model = 0
! Use all max_runs = 50 cards, copying the seed cards' parameters to
! the 48 calibration cards that follow.
      s%num_cards = max_runs
      do i = 2,max_runs
         s%card_initial_x(i) = s%card_initial_x(1)
         s%card_initial_z(i) = s%card_initial_z(1)
         s%card_mixing_length_alpha(i) = s%card_mixing_length_alpha(1)
         s%card_moves_fit_point(i) = s%card_moves_fit_point(1)
         s%card_log_fit_point_mass_fraction(i) = s%card_log_fit_point_mass_fraction(1)
      end do
! The rescale cards repeat card 1.
      do i = 3,max_runs-1,2
         s%card_kind(i) = s%card_kind(1)
         s%card_from_starting_model(i) = .true.
         s%card_num_models(i) = s%card_num_models(1)
         s%card_z_ramp_core_z(i) = s%card_z_ramp_core_z(1)
         s%card_z_ramp_inner_mass_fraction(i) = s%card_z_ramp_inner_mass_fraction(1)
         s%card_z_ramp_outer_mass_fraction(i) = s%card_z_ramp_outer_mass_fraction(1)
         do j = 1,n_rescale_targets
            s%card_rescale_targets(j,i) = s%card_rescale_targets(j,1)
         end do
      end do
! The evolving cards repeat card 2.
      do i = 4,max_runs,2
         s%card_kind(i) = card_evolve
         s%card_from_starting_model(i) = .false.
         s%card_num_models(i) = s%card_num_models(2)
         s%card_max_age_yr(i) = s%card_max_age_yr(2)
         s%card_stops_active(i) = s%card_stops_active(2)
         s%card_fixed_timestep_yr(i) = s%card_fixed_timestep_yr(2)
         s%card_fixed_timestep_active(i) = s%card_fixed_timestep_active(2)
      end do
      call core_terminal_values([s%calibration_target_radius_rsun, s%control%target_luminosity_lsun], &
           text=' Evolve to R*, L* = ')
      call core_log_values([s%calibration_target_radius_rsun, s%control%target_luminosity_lsun], &
           text='#Evolve to R*, L* = ')
      return
end subroutine setup_star_calibration

! ---------------------------------------------------------------
! The star calibration's verdict after a card that ran to its end (a
! card whose model crossed R* is left before it ends; on the last card
! check_star_calibration gives the verdict there): the final run that
! check_star_calibration armed has finished on an even card, so the run
! list ends (runs_complete); or the last card has ended without the
! calibration finding the star.
!   star reads: current_card, num_cards, star_found_flag
!   star writes: termination_reason
subroutine end_star_calibration_card(s, runs_complete)
      type(star_info), intent(inout) :: s
      logical, intent(out) :: runs_complete

      runs_complete = .false.
      if (s%star_found_flag .and. mod(s%current_card, star_calib_cards_per_cycle) == 0) then
         s%termination_reason = 'star calibration converged'
         runs_complete = .true.
      else if (s%current_card >= s%num_cards) then
         write(s%termination_reason,'(a,i0,a)') &
              'star calibration NOT converged in ', s%num_cards, ' cards'
      end if
end subroutine end_star_calibration_card

end module calibration
