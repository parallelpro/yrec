!----------------------------------------------------------------------
! light_elements
!----------------------------------------------------------------------
! The light elements, operator-split from the implicit network, and the
! trace-element integrator they share (2026-10: moved here from
! core/burn_lib, now core/step/burn_step.f90, with the model state as
! arguments).
!   deuterium_rate         the per-shell D(p,g) rate, with the
!                          convective-overturn cap
!   burn_deuterium_region  deuterium over a step (formerly dburn and
!                          dburnm): exponential decay with the rate
!                          linear in time, for the main step and the
!                          rotation sub-steps
!   compute_li_be_rates    the Li6, Li7 and Be9 proton-capture rates
!                          (core/step/burn_step's store_*_li_be_rates and
!                          burn_li_be store and integrate them)
!   burn_exposure, surviving_fraction, accreted_survival
!                          the trace-element integrator
! Their configuration is net_configuration's net_settings; the accreted
! gas comes in as an argument (surface_accretion).
module light_elements
      use, intrinsic :: iso_fortran_env, only: dp => real64
      use net_configuration, only: net_settings
      use reaction_rates, only: compute_deuterium_proton_capture, &
           cap_deuterium_rate, powers_of_t9, t9_powers
      implicit none
      private
      public :: deuterium_rate, burn_deuterium_region, compute_li_be_rates, &
           burn_exposure, surviving_fraction, accreted_survival, &
           linear_in_time, linear_in_log, &
           min_deuterium_step, min_deuterium_substep

! The gas accreted at the surface over a step, as burn_deuterium_region
! needs it; the caller fills it (core/step/burn_step.f90's
! surface_accretion_now) from the controls and the step's accreted mass
! (star%accreted_mass, which core/step/mass_change.f90 sets).
      type, public :: surface_accretion
! accretion is on (mass_change_active): the accreted gas is blended
! into the outermost burned region
         logical :: on = .false.
! the accretion rate is positive (physics%mass_accretion_rate > 0). The
! burn-or-zero threshold test counts the accreted deuterium only when
! this is set too; the blend needs only on. (The two tests have always
! differed.)
         logical :: inflow = .false.
! deuterium mass fraction of the accreted gas
         real(dp) :: deuterium_fraction = 0.0d0
! mass accreted over this step, g
         real(dp) :: mass = 0.0d0
      end type surface_accretion

! The deuterium mass fraction below which deuterium does not burn, as
! its users have always had it: the composition step (min_deuterium_step:
! burn_deuterium_region's threshold there, core's compute_burn_rates
! computes no rate at or below it, and nuclear_energy counts no
! deuterium energy) and the rotation sub-steps (min_deuterium_substep).
      real(dp), parameter :: min_deuterium_step = 1.0d-11
      real(dp), parameter :: min_deuterium_substep = 1.0d-14

! ---- burning a trace species over a step (2026-10) ----
! A trace species is destroyed at a rate lambda per unit abundance
! (dX/dt = -lambda X), with lambda interpolated over the step from its
! start value to its end value, linearly in time (linear_in_time:
! deuterium) or linearly in log lambda (linear_in_log: Li6, Li7, Be9).
! The exposure Lambda = integral of lambda dt has a closed form for both,
! and the species keeps exp(-Lambda) of itself (surviving_fraction).
! Gas accreted at a steady rate over the step burns from its arrival on;
! accreted_survival is its mean surviving fraction. (These replace the
! sub-stepping of the deuterium burn and the sub-stepping plus rational
! extrapolation to zero step of the Li/Be burn, which approximated the
! same integrals.)
      integer, parameter :: linear_in_time = 1, linear_in_log = 2
! burn_exposure's series for linear_in_log below |x| = series_exposure_x
! (x = ln(lambda_1/lambda_0) over the fraction; the series' error is
! below 1e-17 there); exp(-Lambda) taken as 0 beyond max_exposure, where
! it would underflow; accreted_survival's Simpson intervals, at least
! intervals_per_exposure per unit exposure, at most 2 max_half_intervals.
      real(dp), parameter :: series_exposure_x = 1.0d-4, max_exposure = 700.0d0, &
           intervals_per_exposure = 10.0d0, max_half_intervals = 10000.0d0

contains

!----------------------------------------------------------------------
! burn_exposure: Lambda over the part [0, fraction] of a step of length
! dt (s), for rates per s. linear_in_log needs both rates positive; with
! either at or below zero it falls back to linear_in_time.
pure real(dp) function burn_exposure(rate_start, rate_end, dt, &
     interpolation, fraction)
      use math_lib
      real(dp), intent(in) :: rate_start, rate_end, dt, fraction
      integer, intent(in) :: interpolation
      real(dp) :: x
      if (interpolation == linear_in_log .and. rate_start > 0.0d0 .and. &
           rate_end > 0.0d0) then
! lambda(f) = lambda_0 (lambda_1/lambda_0)^f
         x = fraction*log(rate_end/rate_start)
         if (abs(x) < series_exposure_x) then
            burn_exposure = dt*rate_start*fraction* &
                 (1.0d0 + x*(0.5d0 + x*(1.0d0/6.0d0 + x/24.0d0)))
         else
            burn_exposure = dt*rate_start*fraction*(exp(x) - 1.0d0)/x
         end if
      else
! lambda(f) = lambda_0 + f (lambda_1 - lambda_0)
         burn_exposure = dt*fraction*(rate_start + 0.5d0*fraction* &
              (rate_end - rate_start))
      end if
end function burn_exposure

!----------------------------------------------------------------------
! surviving_fraction: exp(-Lambda) over the whole step (0 once Lambda
! exceeds max_exposure, where exp would underflow).
pure real(dp) function surviving_fraction(rate_start, rate_end, dt, &
     interpolation)
      use math_lib
      real(dp), intent(in) :: rate_start, rate_end, dt
      integer, intent(in) :: interpolation
      real(dp) :: exposure
      exposure = burn_exposure(rate_start, rate_end, dt, interpolation, 1.0d0)
      if (exposure > max_exposure) then
         surviving_fraction = 0.0d0
      else
         surviving_fraction = exp(-exposure)
      end if
end function surviving_fraction

!----------------------------------------------------------------------
! accreted_survival: the mean surviving fraction at the end of the step
! of gas that arrives uniformly over it, integral over f in [0, 1] of
! exp(-(Lambda(1) - Lambda(f))) df, by the composite Simpson rule with
! the step cut into intervals that carry a mean exposure of at most 0.1
! (relative error below 1e-6, 7e-7 for a rate that falls 200-fold over
! the step; net/test/test_net).
pure real(dp) function accreted_survival(rate_start, rate_end, dt, &
     interpolation)
      use math_lib
      real(dp), intent(in) :: rate_start, rate_end, dt
      integer, intent(in) :: interpolation
      real(dp) :: total, f, weight, s
      integer :: n, i
      total = burn_exposure(rate_start, rate_end, dt, interpolation, 1.0d0)
      n = 2*(int(min(intervals_per_exposure*total, max_half_intervals)) + 1)
      s = 0.0d0
      do i = 0, n
         f = dble(i)/dble(n)
         if (i == 0 .or. i == n) then
            weight = 1.0d0
         else if (mod(i, 2) == 1) then
            weight = 4.0d0
         else
            weight = 2.0d0
         end if
         s = s + weight*exp(-min(max_exposure, total - &
              burn_exposure(rate_start, rate_end, dt, interpolation, f)))
      end do
      accreted_survival = s/(3.0d0*dble(n))
end function accreted_survival

!----------------------------------------------------------------------
! deuterium_rate (formerly deutrate)
!----------------------------------------------------------------------
! The deuterium burning rate of one shell, per s per amu: X times the
! D(p,g)He3 rate of compute_deuterium_proton_capture (Caughlan & Fowler
! 1988, unscreened -- the temperatures are low) times amu_cgs, capped in
! the surface convection zone (in_surface_cz) so that deuterium burns no
! faster than the convection overturns (cap_deuterium_rate; the energy
! generation applies the same cap). burn_deuterium_region uses it; the
! caller stores it.
! (2026: T9^(-2/3) as in CF88's fit, was T9^(+2/3). 2026-10: one rate
! with the energy generation, where this copy had divided N_A by 2
! instead of by the deuteron mass, 0.68% apart.)
pure real(dp) function deuterium_rate(log_density, log_temperature, &
     hydrogen_fraction, in_surface_cz, turnover_timescale)
      use physical_constants, only: amu_cgs, ln10
      use math_lib
      real(dp), intent(in) :: log_density, log_temperature, &
           hydrogen_fraction
      logical, intent(in) :: in_surface_cz
! turnover_timescale: s
      real(dp), intent(in) :: turnover_timescale
      type(t9_powers) :: t
      real(dp) :: rate, dlnrate_dlnt
      logical :: capped

      t = powers_of_t9(log_temperature)
      call compute_deuterium_proton_capture(exp(ln10*log_density), t, rate, &
           dlnrate_dlnt)
      call cap_deuterium_rate(hydrogen_fraction, in_surface_cz, &
           turnover_timescale, rate, capped)
      deuterium_rate = hydrogen_fraction*rate*amu_cgs
end function deuterium_rate

!----------------------------------------------------------------------
! burn_deuterium_region (formerly dburn and dburnm)
!----------------------------------------------------------------------
! Deuterium burning over a step (s) in one radiative shell
! (zone_begin = zone_end) or one convection zone (homogenized), by
! exponential decay with the rate interpolated linearly in time between
! its start- and end-of-step values (rate_start_zone, rate_end_zone, per
! s, from deuterium_rate; surviving_fraction). D + p -> He3: X changes by D/2 and He3 by
! -3D/2 of the deuterium burned, on top of the region's current X and
! He3 (composition, as the step's earlier stages left them: the
! network's burning, the homogenization, settling and the clipping);
! deuterium itself burns from its start-of-step value with the start-
! and end-of-step rates (bug_sweep M89: the F77's DBURN, and the port
! until round 3D, started X and He3 from the start of the step too,
! which undid the step's other changes to them). Under mass accretion the outermost
! region blends in the gas accreted over the step (accretion),
! mass-weighted. Below min_deuterium (after that blend) the region's
! deuterium is set to zero.
!
! 2026-10: one routine for the main step (burn_deuterium,
! min_deuterium = 1e-11) and the rotation sub-steps
! (mid_timestep_model, the sub-step's share of the
! accreted mass, min_deuterium = 1e-14) -- formerly dburn and dburnm,
! two copies that differed in units, in dburnm's grams-plus-one
! accretion blend and in its accretion-blind threshold test.
pure subroutine burn_deuterium_region(zone_begin, zone_end, num_zones, &
     shell_mass, composition, timestep, xa_start, rate_start_zone, &
     rate_end_zone, accretion, min_deuterium)
      use composition_layout, only: i_h1, i_he3, i_h2
      integer, intent(in) :: zone_begin, zone_end, num_zones
      real(dp), intent(in) :: shell_mass(:)
! composition: in, the region's current X and He3 (star%xa layout);
! out, its new X, He3 and D
      real(dp), intent(inout) :: composition(:,:)
! timestep in s; the start-of-step composition; the deuterium rates per
! shell at the start and end of the step (per s); the gas accreted over
! this step; the threshold below which deuterium is zeroed
      real(dp), intent(in) :: timestep
      real(dp), intent(in) :: xa_start(:,:), rate_start_zone(:), &
           rate_end_zone(:), min_deuterium
      type(surface_accretion), intent(in) :: accretion

      real(dp) :: region_mass, hydrogen, deuterium, helium3, rate_start, &
           rate_end
      real(dp) :: mixed_deuterium, deuterium_left, accreted_left, change, &
           change_accreted, burned, total_mass, new_hydrogen, new_helium3, &
           new_deuterium
      logical :: surface
      integer :: k

! the region's current X and He3, its start-of-step D, and its rates
! (mass-weighted over a mixed region)
      if (zone_begin == zone_end) then
         region_mass = shell_mass(zone_begin)
         hydrogen = composition(i_h1, zone_begin)
         deuterium = xa_start(i_h2, zone_begin)
         helium3 = composition(i_he3, zone_begin)
         rate_start = rate_start_zone(zone_begin)
         rate_end = rate_end_zone(zone_begin)
      else
         region_mass = 0.0d0
         rate_start = 0.0d0
         rate_end = 0.0d0
         hydrogen = 0.0d0
         deuterium = 0.0d0
         helium3 = 0.0d0
         do k = zone_begin, zone_end
            region_mass = region_mass + shell_mass(k)
            rate_start = rate_start + shell_mass(k)*rate_start_zone(k)
            rate_end = rate_end + shell_mass(k)*rate_end_zone(k)
            hydrogen = hydrogen + composition(i_h1, k)*shell_mass(k)
            deuterium = deuterium + xa_start(i_h2, k)*shell_mass(k)
            helium3 = helium3 + composition(i_he3, k)*shell_mass(k)
         end do
         rate_start = rate_start/region_mass
         rate_end = rate_end/region_mass
         hydrogen = hydrogen/region_mass
         deuterium = deuterium/region_mass
         helium3 = helium3/region_mass
      end if

! under accretion the surface region takes in the gas accreted over the
! step; too little deuterium (counting that gas when it flows in): none
      surface = accretion%on .and. zone_end == num_zones
      if (surface .and. accretion%inflow) then
         mixed_deuterium = (deuterium*region_mass + &
              accretion%deuterium_fraction*accretion%mass)/ &
              (region_mass + accretion%mass)
      else
         mixed_deuterium = deuterium
      end if
      if (mixed_deuterium < min_deuterium) then
         composition(i_h2, zone_begin:zone_end) = 0.0d0
         return
      end if

! D + p -> He3 removes deuterium at twice the per-amu rate (A_D = 2),
! the rate linear in time over the step; X gains half the deuterium
! burned and He3 loses three halves. The accreted gas burns from its
! arrival on (accreted_survival) and mixes in by mass.
      deuterium_left = deuterium*surviving_fraction(2.0d0*rate_start, &
           2.0d0*rate_end, timestep, linear_in_time)
      if (surface) then
         accreted_left = accretion%deuterium_fraction* &
              accreted_survival(2.0d0*rate_start, 2.0d0*rate_end, timestep, &
              linear_in_time)
         change = deuterium_left - deuterium
         change_accreted = accreted_left - accretion%deuterium_fraction
         burned = change*region_mass + change_accreted*accretion%mass
         total_mass = region_mass + accretion%mass
         new_deuterium = (deuterium_left*region_mass + &
              accreted_left*accretion%mass)/total_mass
         new_hydrogen = hydrogen + 0.5d0*burned/total_mass
         new_helium3 = helium3 - 1.5d0*burned/total_mass
      else
         change = deuterium_left - deuterium
         new_deuterium = deuterium_left
         new_hydrogen = hydrogen + 0.5d0*change
         new_helium3 = helium3 - 1.5d0*change
      end if
      composition(i_h1, zone_begin:zone_end) = new_hydrogen
      composition(i_he3, zone_begin:zone_end) = new_helium3
      composition(i_h2, zone_begin:zone_end) = new_deuterium
end subroutine burn_deuterium_region


!----------------------------------------------------------------------
! compute_li_be_rates
!----------------------------------------------------------------------
! The Li6, Li7 and Be9 proton-capture rates at T9, per unit rho*X
! (Caughlan & Fowler 1988; unscreened), each times its rate scale from
! net_settings: Li6(p,He3)He4, Li7(p,a)He4, and for Be9 the sum of
! Be9(p,g)B10, Be9(p,d)2He4 and Be9(p,a)Li6. store_li_be_rates
! (core/step/burn_step.f90) multiplies by rho*X and stores them per
! shell.
pure subroutine compute_li_be_rates(t9, li6_rate, li7_rate, be9_rate)
      use physical_constants, only: cc13, cc23
      use math_lib
      real(dp), intent(in) :: t9
      real(dp), intent(out) :: li6_rate, li7_rate, be9_rate
! powers of T9 (t913 = T9^(1/3), ...)
      real(dp) :: t913, t923, t943, t953, t932, t934
      real(dp) :: be9_pg, be9_pd, be9_pa, be9_nonresonant, resonance, &
           t9a, c56

      t913 = pow(t9, cc13)
      t923 = t913*t913
      t943 = t923*t923
      t953 = t943*t913
      t932 = pow(t9, 1.5d0)
      t934 = pow(t9, 7.5d-1)
! Li6(p,He3)He4. (The older rate had 0.50 for 0.050 in the T9^(1/3)
! term, a typo, and 0.006 for 0.005 in the T9^(5/3) term.)
      li6_rate = 3.73d10/t923*exp(-8.413d0/t913-(t9/5.50d0)**2)* &
           (1.d0+0.050d0*t913-0.061d0*t923-0.021d0*t9+0.006d0*t943 &
           +0.005d0*t953)+1.33d10/t932*exp(-17.763d0/t9) &
           +1.29d9/t9*exp(-21.820d0/t9)
! Li7(p,a)He4, in T9A = T9/(1 + 0.759 T9). (It replaced the older fit
! 8.04e8/T9^(2/3) exp(-8.471/T9^(1/3) - (T9/30.068)^2)(...).)
      t9a = t9/(1.0d0+0.759d0*t9)
      c56 = 1.25d0*cc23
      li7_rate = 1.096d9/t923*exp(-8.472d0/t913)-4.830d8*pow(t9a, c56)/ &
           t932*exp(-8.472d0/pow(t9a, cc13))+1.06d10/t932*exp(-30.442d0/t9)
! Be9(p,g)B10 (the last term was 2.76e6)
      be9_pg = 1.33d+07/t923*exp(-10.359d0/t913-(t9/0.846d0)**2) &
           *(1.0d0+4.0d-2*t913+1.52d0*t923+4.28d-1*t9+2.15d0*t943+ &
           1.54d0*t953) + 9.64d+4/t932*exp(-3.445d0/t9) + &
           2.72d+6/t932*exp(-10.62d0/t9)
! Be9(p,d)2He4 and Be9(p,a)Li6 share their non-resonant part
      be9_nonresonant = 2.11d+11/t923*exp(-10.359d0/t913-(t9/5.2d-1)**2) &
           *(1.0d0+4.0d-2*t913+1.09d0*t923+3.07d-1*t9+3.21d0*t943 &
           +2.3d0*t953)
      resonance = exp(-3.046d0/t9)/t9
      be9_pd = be9_nonresonant+5.79d+8*resonance+8.5d+8/t934*exp(-5.8d0/t9)
      be9_pa = be9_nonresonant+4.51d+8*resonance+6.7d+8/t934*exp(-5.16d0/t9)
! the run's rate scales (G. Somers, 2014)
      li6_rate = net_settings%li6_rate_scale*li6_rate
      li7_rate = net_settings%li7_rate_scale*li7_rate
      be9_pg = net_settings%be9_pg_rate_scale*be9_pg
      be9_pd = net_settings%be9_pd_rate_scale*be9_pd
      be9_pa = net_settings%be9_palpha_rate_scale*be9_pa
      be9_rate = be9_pg + be9_pd + be9_pa
end subroutine compute_li_be_rates

end module light_elements
