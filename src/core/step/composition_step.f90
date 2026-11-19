!----------------------------------------------------------------------
! composition_step
!----------------------------------------------------------------------
! One operator-split composition step over the timestep, at fixed
! structure. It changes star%xa (and the mixed-region bounds); the
! structure is solved afterwards with the new composition.
!
! evolve_step runs it in two kinds of pass (the two named options
! below):
!   - predictor_pass, once per timestep from advance_composition_and_age:
!     on the start-of-step structure, before the structure solve (the
!     composition that iteration levels 1-2 solve with);
!   - corrector_pass, at iteration levels >= 3 from solve_level: star%xa
!     is reset to star%xa_start and the step is redone with the
!     updated structure.
!
! The order of operations (with the options that switch each one):
!   1. the mixed regions: convection zones with overshoot
!      (find_convection_zones), with the physics%envelope_logp_step deep-mixing option
!      (deep_mixing)
!   2. the burning rates of every shell (compute_burn_rates; with
!      store_start_rates, the deuterium rates are also kept as the
!      start-of-step rates)
!   3. the implicit network burn (burn_network)
!   4. semiconvection (semiconvection, when physics%use_semiconvection is set)
!   5. homogenize the mixed regions (homogenize, or always with
!      semiconvection on)
!   6. gravitational settling (when enabled), sub-stepped
!   7. clip the abundances to [0, 1] and close the mass fractions
!   8. after deep mixing, recompute the zone bounds with the ordinary
!      flags (deep_mixing)
!   9. deuterium burning (extended composition)
! Li/Be are burned later, after the structure converges (burn_li_be).
module composition_step
      use, intrinsic :: iso_fortran_env, only: dp => real64
      use star_info_lib, only: star_info
      implicit none
      private
      public :: advance_composition

! What a pass does beyond the operations every pass runs.
      type, public :: composition_step_options
! Keep this pass's deuterium burning rates as the start-of-step rates.
         logical :: store_start_rates = .false.
! Homogenize the mixed regions (always done when semiconvection is on).
         logical :: homogenize = .false.
! Run semiconvection, when physics%use_semiconvection is set.
         logical :: semiconvection = .false.
! Apply the deep-mixing option, when physics%envelope_logp_step < 1.
         logical :: deep_mixing = .false.
      end type composition_step_options

      type(composition_step_options), parameter, public :: &
           predictor_pass = composition_step_options(store_start_rates=.true., &
                homogenize=.true., semiconvection=.false., deep_mixing=.false.), &
           corrector_pass = composition_step_options(store_start_rates=.false., &
                homogenize=.false., semiconvection=.true., deep_mixing=.true.)

contains

!----------------------------------------------------------------------
! advance_composition
!----------------------------------------------------------------------
! The composition step over timestep (s), as the pass opts selects (the
! operations in the module header). It changes star%xa and the
! mixed-region bounds, and returns the edges of the convective core and
! of the surface convection zone (core_cz_edge, envelope_cz_edge) and the
! mixed-region bounds without overshoot. ierr /= 0 on a failure in the
! zone search, the network burn, semiconvection or settling.
!   star reads: dm, log_mass, log_Teff, log_total_mass, logP, logR,
!     logT, luminosity_lsun, m, nz, physics%envelope_logp_step,
!     physics%use_extended_composition, physics%use_semiconvection,
!     settling_active
!   star writes: convective_flag, envelope_overshoot_bottom_index,
!     envelope_overshoot_top_index, logRho, mixed_zone_bounds, xa
subroutine advance_composition(s, timestep, opts, core_cz_edge, &
     envelope_cz_edge, mixed_zone_bounds_no_overshoot, ierr)
      use star_info_lib, only: json, max_radiative_zones, n_species_basic, &
           n_species_extended
      use run_messages, only: solver_diagnostics
      use core_messages, only: log_mixed_zone_bounds
      use physical_constants, only: ln10
      use net_lib, only: num_rate_rows
      use burn_step, only: compute_burn_rates, burn_network, &
           burn_deuterium
      use convection_lib, only: find_convection_zones, extend_by_semiconvection
      use composition_kernels, only: deep_mixing_flags, homogenize_regions, &
           clip_and_close_abundances
      use math_lib
      implicit none
      type(star_info), intent(inout) :: s

! timestep: s
      real(dp), intent(in) :: timestep
      type(composition_step_options), intent(in) :: opts
      integer, intent(out) :: core_cz_edge, envelope_cz_edge
      integer, intent(inout) :: mixed_zone_bounds_no_overshoot(:,:)
      integer, intent(out) :: ierr

! rate_by_zone(r_*/rv_*, zone): the composition rate vector of every
! shell, from compute_burn_rates.
      real(dp) :: rate_by_zone(num_rate_rows, json)
      integer :: radiative_zone_bounds(max_radiative_zones,2)
      logical :: deep_mix_flag(json)
      integer :: num_species
      integer :: num_radiative_zones, num_mixed_zones, &
           num_mixed_zones_no_overshoot

      ierr = 0

      if (s%physics%use_extended_composition) then
         num_species = n_species_extended
      else
         num_species = n_species_basic
      end if

! 1. The mixed regions: the convection zones with and without overshoot,
! from each shell's mixing flag: its ordinary convective flag or, with
! the deep-mixing option (physics%envelope_logp_step < 1 on a pass with
! deep_mixing), mixing forced from the centre out to the mass fraction
! envelope_logp_step, m <= envelope_logp_step M (deep_mixing_flags).
      deep_mix_flag(1:s%nz) = s%convective_flag(1:s%nz)
      if (s%physics%envelope_logp_step < 1.0d0 .and. opts%deep_mixing) &
           call deep_mixing_flags(s%convective_flag, s%m, &
           s%physics%envelope_logp_step*exp(ln10*s%log_total_mass), s%nz, &
           deep_mix_flag)
      call find_convection_zones(s%xa, s%logRho, s%logP, s%logR, &
           s%log_mass, s%logT, deep_mix_flag, s%nz, &
           radiative_zone_bounds, s%mixed_zone_bounds, &
           mixed_zone_bounds_no_overshoot, core_cz_edge, envelope_cz_edge, &
           num_radiative_zones, num_mixed_zones, &
           num_mixed_zones_no_overshoot, s%envelope_overshoot_bottom_index, s%envelope_overshoot_top_index, ierr)
      if (ierr /= 0) return

! 2-3. Burning: the rates, then the implicit network.
      call compute_burn_rates(s, opts%store_start_rates, rate_by_zone)
      call burn_network(s, radiative_zone_bounds, num_radiative_zones, &
           num_mixed_zones, rate_by_zone, timestep, ierr)
      if (ierr /= 0) return

! 4. Semiconvection, on the passes that run it.
      if (s%physics%use_semiconvection) then
         if (opts%semiconvection) &
              call extend_by_semiconvection(timestep, s%xa, s%logRho, &
              s%luminosity_lsun, s%logP, s%logR, s%log_mass, &
              s%logT, s%nz, s%mixed_zone_bounds, &
              num_mixed_zones, s%log_Teff, ierr)
              if (ierr /= 0) return
      end if

! 5. Homogenize the mixed regions: always with semiconvection on, and on
! the passes that ask for it (opts%homogenize). The bounds go to the run
! log with the solver diagnostics.
      if (s%physics%use_semiconvection .or. opts%homogenize) &
           call homogenize_regions(s%xa, s%dm, s%mixed_zone_bounds, &
           num_mixed_zones, num_species)
      if (num_mixed_zones >= 1 .and. solver_diagnostics()) &
           call log_mixed_zone_bounds(s%mixed_zone_bounds, num_mixed_zones)

! 6. Gravitational settling.
      if (s%settling_active) then
         call settle(s, timestep, envelope_cz_edge, deep_mix_flag, ierr)
         if (ierr /= 0) return
      end if

! 7. Clip every abundance to [0, 1] and close the mass fractions.
      call clip_and_close_abundances(s%xa, s%nz, num_species)

! 8. After deep mixing (MHP 1/95), recompute the zone bounds and the
! edges (core_cz_edge, envelope_cz_edge; legacy JCORE, JENV) from the
! ordinary convective flags.
      if (s%physics%envelope_logp_step < 1.0d0 .and. opts%deep_mixing) then
         call find_convection_zones(s%xa, s%logRho, s%logP, s%logR, &
              s%log_mass, s%logT, s%convective_flag, s%nz, &
              radiative_zone_bounds, s%mixed_zone_bounds, &
              mixed_zone_bounds_no_overshoot, core_cz_edge, &
              envelope_cz_edge, num_radiative_zones, num_mixed_zones, &
              num_mixed_zones_no_overshoot, s%envelope_overshoot_bottom_index, s%envelope_overshoot_top_index, ierr)
         if (ierr /= 0) return
      end if

! 9. Deuterium burning over the step (extended composition only).
      if (s%physics%use_extended_composition) call burn_deuterium(s,  &
           radiative_zone_bounds, num_radiative_zones, num_mixed_zones, &
           timestep)

end subroutine advance_composition

!----------------------------------------------------------------------
! settle
!----------------------------------------------------------------------
! Gravitational settling over the step timestep (s) (diffuse_elements;
! MHP 12/89, after Bahcall & Loeb 1990), sub-stepped so that no sub-step
! exceeds the fraction physics%settling_timestep_fraction (legacy DT_GS)
! of the settling timescale at the outer boundary (MHP 6/90). The outer
! boundary is the base of the surface convection zone (envelope_cz_edge)
! or, where Y there is below physics%helium_diffusion_min (legacy YMIN),
! the first zone inward where Y exceeds it. mixed_flag is each shell's
! mixing flag (the composition step's). Settling switches itself off for
! the rest of the run card (star%settling_active) once the central X
! drops below physics%hydrogen_diffusion_floor; without a surface
! convection zone it is skipped, with a warning in the run log at the
! first such pass of the card (star%settling_skip_reported). ierr is
! diffuse_elements' code.
!   star reads: convective_flag, gradT, log_mass, log_total_mass, logP,
!     logR, logRho, logT, nz, physics%helium_diffusion_min,
!     physics%hydrogen_diffusion_floor,
!     physics%settling_timestep_fraction
!   star writes: m, settling_active, settling_skip_reported,
!     settling_suspended_reported, xa
subroutine settle(s, timestep, envelope_cz_edge, mixed_flag, ierr)
      use star_info_lib, only: i_h1, i_he4, json
      use core_messages, only: core_log, message_length, unwritten_line
      use physical_constants, only: cgl, ln10
      use element_diffusion_lib, only: diffuse_elements, settling_substep_plan, &
           plan_settling_substeps
      use math_lib
      type(star_info), intent(inout) :: s
      real(dp), intent(in) :: timestep
      integer, intent(in) :: envelope_cz_edge
      logical, intent(in) :: mixed_flag(:)
      integer, intent(out) :: ierr
      real(dp) :: total_mass_unlogged, dlnp_dr(json)
      type(settling_substep_plan) :: substeps
      integer :: k, search_idx, substep_idx
      character(len=message_length) :: lines(1)

      ierr = 0
      if (s%xa(i_h1,1) < s%physics%hydrogen_diffusion_floor) then
         s%settling_active = .false.
         return
      end if
      total_mass_unlogged = exp(ln10*s%log_total_mass)
! d ln P/dr = -G m rho/(r^2 P) per shell (hydrostatic equilibrium).
      do k = 1, s%nz
         dlnp_dr(k) = -exp(ln10*(s%logRho(k)+cgl+ &
              s%log_mass(k)-2.0d0*s%logR(k)- &
              s%logP(k)))
      end do
      if (.not.s%convective_flag(s%nz)) then
! Without a surface convection zone, skip settling with a warning in the
! run log, once per card (DBG 2/92: a warning, not a stop).
         if (.not. s%settling_skip_reported) then
            lines = unwritten_line
            lines(1) = ' WARNING: composition step: no surface convection zone;' &
                 //' settling is skipped in the passes without one (reported once per card)'
            call core_log(lines)
            s%settling_skip_reported = .true.
         end if
         return
      end if
      do search_idx = envelope_cz_edge, 1, -1
         if (s%xa(i_he4,search_idx) > s%physics%helium_diffusion_min) exit
      end do
! Y < helium_diffusion_min everywhere from the convection zone's base
! inward: nothing to settle.
      if (search_idx < (1)) return
! The sub-steps: none longer than settling_timestep_fraction of helium's
! settling timescale at the outer point (element_diffusion's
! plan_settling_substeps, after Michaud et al. 1984).
      substeps = plan_settling_substeps(timestep, s%physics%settling_timestep_fraction, &
           total_mass_unlogged, s%m(search_idx), s%logT(search_idx))
      do substep_idx = 1, substeps%num_substeps
         call diffuse_elements(substeps%substep, s%xa, dlnp_dr, s%logR, &
              s%logRho, s%m, s%logT, s%gradT, mixed_flag, &
              s%nz, total_mass_unlogged, &
              s%settling_suspended_reported, ierr)
         if (ierr /= 0) return
      end do
end subroutine settle

! ---------------------------------------------------------------
! Sources
!   The F77's MIX (mixing/mix.f90). A deviation from it, 2026-10: its
!   predictor pass also ran an explicit burn with He3 and the CN cycle in
!   equilibrium after the network, overwriting X and, in helium burning, Z,
!   C12 and O16 with a cruder estimate of the same step; both passes now
!   burn the same way. The steps became kernels (composition_kernels) and
!   a module procedure (settle) in round 3, 2026-11.
end module composition_step
