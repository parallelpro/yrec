!----------------------------------------------------------------------
! conductive_opacity
!----------------------------------------------------------------------
! Electron-conduction opacities from the table of Potekhin et al. (1999,
! A&A 346, 345; condall06.d, http://www.ioffe.rssi.ru/astro/conduct).
!     compute_conductive_opacity   the mixture's conductive opacity: the
!                                  table's conductivities for H, He and
!                                  an O proxy for the metals, weighted by
!                                  each species' share of the electrons
!     species_conductivities       the three species' conductivities,
!                                  each at its own density
!     condopacp, cinterp3          Potekhin's interpolation routines,
!                                  under their own names
! The table is a conductive_table_set (opacity_tables) passed in. The
! formulas the F77 code kept as comments are in
! kap/retired/conductive_opacity.f90.txt; the sources are at the end.
module conductive_opacity
      use, intrinsic :: iso_fortran_env, only: dp => real64
      use math_lib
      use numerics_lib, only: hunt
      use physical_constants, only: csig, ln10
      use composition_layout, only: basic_atomic_weight
      use opacity_tables, only: cond_n_rho, cond_n_temp, cond_n_z, conductive_table_set, &
           kap_settings_t, kap_table_paths_t, opacity_table_state
      use opacity_source, only: kap_point, kap_result, kap_source
      use conductive_reader, only: read_conductive_table
      implicit none
      private
      public :: conductive_source
      public :: compute_conductive_opacity

! kappa_c = 16 sigma T^3/(3 rho K) for a thermal conductivity K, sigma
! the Stefan-Boltzmann constant (physical_constants' csig):
! compute_conductive_opacity takes log10(16 sigma/3) at each call, since a
! parameter cannot call math_lib's log10 (crmath's in a crmath build).

! The table's reach: log T (K) in [conductive_logt_min,
! conductive_logt_max], log rho (g/cm^3) up to conductive_logrho_max;
! below conductive_logrho_min (the table's lowest density) the opacity
! is extrapolated where log R > -conductive_log_r_fade, and fades out
! below log R = 0 (compute_conductive_opacity). A species' own density is kept
! table_edge_margin (dex) inside the table's density range, since
! condopacp refuses a density at its ends.
      real(dp), parameter :: conductive_logt_min = 3.0d0, conductive_logt_max = 9.0d0, &
           conductive_logrho_min = -6.0d0, conductive_logrho_max = 9.75d0
      real(dp), parameter :: table_edge_margin = 1.0d-6
! The width (dex in log R) over which conduction fades out below the
! table, from log R = 0 down: 1/kappa_c is multiplied by
! f = 3 u^2 - 2 u^3, u = (log R + width)/width, which is 1 with a zero
! slope at log R = 0 and 0 with a zero slope at log R = -width, so that
! kappa and its derivatives stay continuous where conduction ends
! (bug_sweep M299: it stopped at log R = 0, a jump in kappa of
! kappa_rad/kappa_c, 1e-9 to 1e-8 relative).
      real(dp), parameter :: conductive_log_r_fade = 1.0d0
! log10 kappa_c (cm^2/g) where the table gives none (no conduction,
! kappa ~ 1e10)
      real(dp), parameter :: no_conduction_log10_opacity = 9.9998d0
! The table's species: H, He and O, the metals' proxy; their ion charges
! and their mass per unit charge A/Z when fully ionized (1, 2 and 2)
      integer, parameter :: num_species = 3, i_h1 = 1, i_he4 = 2, i_ox = 3
      real(dp), parameter :: charge_h1 = 1.0d0, charge_he4 = 2.0d0, charge_ox = 8.0d0
      real(dp), parameter :: species_charge(num_species) = [charge_h1, charge_he4, charge_ox], &
           mass_per_charge(num_species) = [1.0d0, 2.0d0, 2.0d0]
! The atomic weights the number fractions are taken with: H and He4 the
! constants module's (composition_layout's basic_atomic_weight, since
! round 3D; the F77's CONDOPACPINT had 1.008 and 4.004, and the change
! moves every deck's conductive opacity at round-off), and the metals'
! proxy O as 16
      real(dp), parameter :: atomic_weight_h1 = basic_atomic_weight(1), &
           atomic_weight_he4 = basic_atomic_weight(2), atomic_weight_ox = 16.0d0

contains


!----------------------------------------------------------------------
! compute_conductive_opacity
!----------------------------------------------------------------------
! The mixture's conductive opacity and its log derivatives (kap_eval's
! conduction step, through the family's lookup), from the table's
! conductivities K_i (condopacp) for fully ionized H, He and O, the
! metals' proxy, by the rule of Potekhin et al. (1999, section 3.3) for
! a mixture, the electron-ion collision frequencies summed:
!   kappa_c = 16 sigma T^3/(3 rho K),  1/K = sum_i x_i/K_i(rho_i),
! with x_i = n_i Z_i/sum_k n_k Z_k each species' share of the electrons
! (n_i its number fraction; Z_i its mean charge from ion_fraction: H+
! for H, He+ + 2 He++ for He, 8 for the metals, taken fully ionized),
! and each K_i read at rho_i, the density at which the pure, fully
! ionized species has the mixture's electron density
! (species_conductivities). The x_i sum to 1, so a less ionized mixture
! does not conduct better (M278).
! Below the table's lowest density (log rho = -6), the mixture's kappa_c
! at that density is extrapolated linearly in log rho to the point, with
! the mixture's slope there, and its dln kappa/dln T is the mixture's
! there too (they were the H table's alone: bug_sweep M299); below
! log R = 0 conduction fades out over conductive_log_r_fade, kappa_c
! divided by the fade factor and its derivatives with the factor's (it
! stopped at log R = 0: M299).
! got_conductive_opacity is .false. outside the table's reach (log T
! 3-9, log rho up to 9.75, and below log rho = -6 only where log R >
! -conductive_log_r_fade)
! and for a gas without free electrons (Z = 0 and no ionized H or He),
! where kappa_c = 10**no_conduction_log10_opacity is returned unused. A
! lookup the table cannot give returns ierr with the reason in message
! (written nowhere).
pure subroutine compute_conductive_opacity(tbl, log10_density, log10_temperature, &
     hydrogen_fraction, metal_fraction, conductive_opacity, &
     conductive_log10_opacity, conductive_dlnkap_dlnrho, &
     conductive_dlnkap_dlnt, ion_fraction, got_conductive_opacity, message, ierr)
      type(conductive_table_set), intent(in) :: tbl
      real(dp), intent(in) :: log10_density, log10_temperature, &
           hydrogen_fraction, metal_fraction
      real(dp), intent(out) :: conductive_opacity, &
           conductive_log10_opacity, conductive_dlnkap_dlnrho, &
           conductive_dlnkap_dlnt
      real(dp), intent(in) :: ion_fraction(:)
      logical, intent(out) :: got_conductive_opacity
      character(len=*), intent(out) :: message
      integer, intent(out) :: ierr

      real(dp) :: helium_fraction, nucleon_sum
      real(dp) :: number_fraction_h1, number_fraction_he4, number_fraction_ox
      real(dp) :: weight_h1, weight_he4, weight_ox
      real(dp) :: electron_sum, electrons_per_amu
      real(dp) :: log_r, table_logrho, log10_16_sigma_over_3
! the fade below the table: u, f(u) and d log10 f/d log R
      real(dp) :: fade_u, fade, dlog10_fade_dlog_r
! the species' log10 K and its log derivatives (i_h1, i_he4, i_ox), and
! 1/K_i = 10**(-log10 K_i)
      real(dp) :: log10_cond(num_species), dlogk_dlogrho(num_species), &
           dlogk_dlogt(num_species)
      real(dp) :: cond_h1, cond_he4, cond_ox
      real(dp) :: mix_log10_cond, mix_dlogk_dlogrho, mix_dlogk_dlogt
      logical :: in_table

      ierr = 0
      message = ''
      log10_16_sigma_over_3 = log10(16.0d0*csig/3.0d0)
! the number fractions of H1, He4 and the metals (as O)
      helium_fraction=1.0D0-hydrogen_fraction-metal_fraction
      number_fraction_h1  = (hydrogen_fraction/atomic_weight_h1)  / &
           (hydrogen_fraction/atomic_weight_h1 + &
           helium_fraction/atomic_weight_he4 + metal_fraction/atomic_weight_ox)
      number_fraction_he4 = (helium_fraction/atomic_weight_he4) / &
           (hydrogen_fraction/atomic_weight_h1 + &
           helium_fraction/atomic_weight_he4 + metal_fraction/atomic_weight_ox)
      number_fraction_ox  = (metal_fraction/atomic_weight_ox)  / &
           (hydrogen_fraction/atomic_weight_h1 + &
           helium_fraction/atomic_weight_he4 + metal_fraction/atomic_weight_ox)

! each weighted by its share of the electrons: its number fraction times
! its mean charge (ion_fraction(1) of H is ionized, ion_fraction(2) of He
! singly and ion_fraction(3) doubly; the metals, few by number, fully,
! with O's charge), over their sum
      weight_h1 = number_fraction_h1 * ion_fraction(1)
      weight_he4 = number_fraction_he4 * (ion_fraction(2) + 2D0*ion_fraction(3))
      weight_ox = number_fraction_ox * charge_ox
      electron_sum = weight_h1 + weight_he4 + weight_ox

! no conduction until the table gives one
      got_conductive_opacity=.FALSE.
      conductive_log10_opacity = no_conduction_log10_opacity
      conductive_opacity = pow(10D0, conductive_log10_opacity)
      conductive_dlnkap_dlnrho = conductive_opacity
      conductive_dlnkap_dlnt = conductive_opacity
! a gas without free electrons (no metals, H and He neutral) does not
! conduct: no conductive opacity, as outside the table's reach (the
! shares below would be 0/0)
      if (electron_sum <= 0.0d0) return

      weight_h1 = weight_h1/electron_sum
      weight_he4 = weight_he4/electron_sum
      weight_ox = weight_ox/electron_sum
! and the electrons per atomic mass unit, sum_k X_k Z_k/A_k
      electrons_per_amu = hydrogen_fraction*ion_fraction(1)/atomic_weight_h1 + &
           helium_fraction*(ion_fraction(2) + 2D0*ion_fraction(3))/atomic_weight_he4 + &
           metal_fraction*charge_ox/atomic_weight_ox

! the table's reach; below its lowest density, only where log R >
! -conductive_log_r_fade
      if (.not. (log10_temperature >= conductive_logt_min .and. &
           log10_temperature <= conductive_logt_max .and. &
           log10_density <= conductive_logrho_max)) return
      in_table = log10_density >= conductive_logrho_min
      log_r = log10_density - 3.0D0*(log10_temperature-6.0D0)
      if (.not. in_table .and. log_r <= -conductive_log_r_fade) return

! the species' conductivities at the point's density, or at the table's
! lowest below it
      table_logrho = log10_density
      if (.not. in_table) table_logrho = conductive_logrho_min
      call species_conductivities(tbl, table_logrho, log10_temperature, electrons_per_amu, &
           log10_cond, dlogk_dlogrho, dlogk_dlogt, message, ierr)
      if (ierr /= 0) return
      cond_h1 = exp10((-log10_cond(i_h1)))
      cond_he4 = exp10((-log10_cond(i_he4)))
      cond_ox = exp10((-log10_cond(i_ox)))

! mix = log10 K of the mixture, -log10(sum_i w_i 10^-K_i) for the
! species' log10 K_i; its derivative is the 1/K-weighted mean of theirs,
! d mix/dx = sum_i w_i 10^-K_i dK_i/dx / sum_i w_i 10^-K_i
      mix_log10_cond = -log10(weight_h1*cond_h1 + weight_he4*cond_he4 + &
           weight_ox*cond_ox)
! (below the table too: the mixture's derivatives at the table's lowest
! density, which the value is carried down with; they were the H table's
! alone, bug_sweep M299)
      mix_dlogk_dlogrho = (weight_h1*cond_h1*dlogk_dlogrho(i_h1) &
           + weight_he4*cond_he4*dlogk_dlogrho(i_he4) + weight_ox*cond_ox*dlogk_dlogrho(i_ox)) &
           / (weight_h1*cond_h1 + weight_he4*cond_he4 + weight_ox*cond_ox)
      mix_dlogk_dlogt = (weight_h1*cond_h1*dlogk_dlogt(i_h1) &
           + weight_he4*cond_he4*dlogk_dlogt(i_he4) + weight_ox*cond_ox*dlogk_dlogt(i_ox)) &
           / (weight_h1*cond_h1 + weight_he4*cond_he4 + weight_ox*cond_ox)

! kappa_c = 16 sigma T^3/(3 rho K) at the table's density, and below the
! table carried to the point with its slope there
      conductive_log10_opacity = log10_16_sigma_over_3+3.0D0*log10_temperature-table_logrho-mix_log10_cond
      conductive_dlnkap_dlnrho = -1.0D0-mix_dlogk_dlogrho
      conductive_dlnkap_dlnt = 3.0D0-mix_dlogk_dlogt
      if (.not. in_table) conductive_log10_opacity = conductive_log10_opacity + &
           conductive_dlnkap_dlnrho*(log10_density-conductive_logrho_min)
! the fade below the table and log R = 0: kappa_c/f, and d log R/d log
! rho = 1, d log R/d log T = -3
      if (.not. in_table .and. log_r < 0.0D0) then
         fade_u = (log_r + conductive_log_r_fade)/conductive_log_r_fade
         fade = fade_u*fade_u*(3.0D0 - 2.0D0*fade_u)
         dlog10_fade_dlog_r = 6.0D0*fade_u*(1.0D0 - fade_u)/ &
              (conductive_log_r_fade*fade*ln10)
         conductive_log10_opacity = conductive_log10_opacity - log10(fade)
         conductive_dlnkap_dlnrho = conductive_dlnkap_dlnrho - dlog10_fade_dlog_r
         conductive_dlnkap_dlnt = conductive_dlnkap_dlnt + 3.0D0*dlog10_fade_dlog_r
      end if
      got_conductive_opacity=.TRUE.
      conductive_opacity = exp10(conductive_log10_opacity)
end subroutine compute_conductive_opacity

! log10 of each species' conductivity K_i (i_h1, i_he4, i_ox) and its
! log derivatives in rho and T, from the table (condopacp) for the fully
! ionized species at the density where it alone has the mixture's
! electron density (electrons_per_amu = sum_k X_k Z_k/A_k per atomic
! mass unit, at log10_density):
!   log rho_i = log rho + log10((A_i/Z_i) electrons_per_amu),
! A/Z = 1, 2 and 2 for the table's H, He and O, kept table_edge_margin
! inside the table's density range. Where that clamp binds, K_i does
! not follow rho, and its density slope is 0 (bug_sweep M341); its
! temperature slope is the table's at the clamp.
pure subroutine species_conductivities(tbl, log10_density, log10_temperature, electrons_per_amu, &
     log10_cond, dlogk_dlogrho, dlogk_dlogt, message, ierr)
      type(conductive_table_set), intent(in) :: tbl
      real(dp), intent(in) :: log10_density, log10_temperature, electrons_per_amu
      real(dp), intent(out) :: log10_cond(:), dlogk_dlogrho(:), dlogk_dlogt(:)
      character(len=*), intent(out) :: message
      integer, intent(out) :: ierr
      real(dp) :: species_logrho, unclamped_logrho
      integer :: i

      do i = 1, num_species
         unclamped_logrho = log10_density + log10(mass_per_charge(i)*electrons_per_amu)
         species_logrho = min(max(unclamped_logrho, &
              conductive_logrho_min + table_edge_margin), conductive_logrho_max - table_edge_margin)
         call condopacp(tbl, species_charge(i), log10_temperature, species_logrho, &
              log10_cond(i), dlogk_dlogrho(i), dlogk_dlogt(i), message, ierr)
         if (ierr /= 0) return
         if (species_logrho /= unclamped_logrho) dlogk_dlogrho(i) = 0.0d0
      end do
end subroutine species_conductivities

!----------------------------------------------------------------------
! condopacp
!----------------------------------------------------------------------
!  This subroutine interpolates the electron thermal conductivity
!               from the data file "condall.d" (YREC ships condall06.d)
!  ---------------------------------------------------  Version 23.05.99
! Input: ion_charge - ion charge, log10_temperature - lg(T[K]),
!        log10_density - lg(rho[g/cc])
! Output: log10_conductivity - Log_{10} thermal conductivity (kappa) [CGS units]
!         dlnkappa_dlnrho - d log kappa / d log rho
!         dlnkappa_dlnt - d log kappa / d log T
!         message, ierr - off the table: the reason, and ierr = 1
!!!      (it is also possible to obtain all second derivatives)      !!!
!
!     This Subroutine interpolates thermal conductivity from
!     a precalculated table condall.d available at
!     http://www.ioffe.rssi.ru/astro/conduct
!     For theoretical base of this calculation, see
!      A.Y.Potekhin, D.A.Baiko, P.Haensel, D.G.Yakovlev, 1999
!                  Astron. Astrophys. 346, 345.
!     Extension from strongly- to weakly-degenerate regime
!     has been done using the thermal averaging - for example
!         A.Y.Potekhin, 1999, Astron. Astrophys. 351, 787.
!     Please quote these publication when using this program
!     (Here the table is tbl, read once per run by read_conductive_table.)
!     Please address any questions/comments to Alexander Potekhin:
!     e-mail: palex@astro.ioffe.rssi.ru
pure subroutine condopacp(tbl, ion_charge, log10_temperature, log10_density, &
     log10_conductivity, dlnkappa_dlnrho, dlnkappa_dlnt, message, ierr)
      type(conductive_table_set), intent(in) :: tbl

      real(dp), intent(in) :: ion_charge, log10_temperature, &
           log10_density
      real(dp), intent(out) :: log10_conductivity, &
           dlnkappa_dlnrho, dlnkappa_dlnt
      character(len=*), intent(out) :: message
      integer, intent(out) :: ierr
! (the grid sizes cond_n_* are opacity_tables', and must be the table
! file's)
      integer :: z_index, t_index, r_index
      real(dp) :: log10_ion_charge
      integer :: t_index_lo, t_index_hi, r_index_lo, r_index_hi
      real(dp) :: cktmz0, drktmz0, dr2ktmz0, xr
      real(dp) :: ckt0z0, drkt0z0, dr2kt0z0
      real(dp) :: ckt1z0, drkt1z0, dr2kt1z0
      real(dp) :: cktpz0, drktpz0, dr2ktpz0
      real(dp) :: cktmz1, drktmz1, dr2ktmz1
      real(dp) :: ckt0z1, drkt0z1, dr2kt0z1
      real(dp) :: ckt1z1, drkt1z1, dr2kt1z1
      real(dp) :: cktpz1, drktpz1, dr2ktpz1
      real(dp) :: xz1, xz0
      real(dp) :: cktm, drktm, dr2ktm
      real(dp) :: ckt0, drkt0, dr2kt0
      real(dp) :: ckt1, drkt1, dr2kt1
      real(dp) :: cktp, drktp, dr2ktp
      real(dp) :: dt2k, drtk, drt2k, xt

      message = ''
      if (.not. tbl%loaded) then
         message = 'the Potekhin conductive table is not loaded (kap_init reads it)'
         ierr = 1
         return
      end if
      ierr = 0
      log10_ion_charge=log10(ion_charge)
! hunt's guesses: none (each call bisects; the indices are locals, so
! there is no previous call's index to start from)
      z_index = 0
      t_index = 0
      r_index = 0
      call hunt(tbl%z_grid,cond_n_z,log10_ion_charge,z_index)
      if (z_index == 0.or.z_index == cond_n_z) then
         write(message,'(a,f5.2,a)') 'the ion charge', ion_charge, &
              ' is outside the Potekhin conductive table'
         ierr = 1
         return
      end if
      call hunt(tbl%temp_grid,cond_n_temp,log10_temperature,t_index)

      if (t_index == 0.or.t_index == cond_n_temp) then
         write(message,'(a,f9.6,a)') 'log T =', log10_temperature, &
              ' is outside the Potekhin conductive table'
         ierr = 1
         return
      end if

      call hunt(tbl%rho_grid,cond_n_rho,log10_density,r_index)
      if (r_index == 0.or.r_index == cond_n_rho) then
         write(message,'(a,f10.6,a)') 'log rho =', log10_density, &
              ' is outside the Potekhin conductive table'
         ierr = 1
         return
      end if
      t_index_lo=max(1,t_index-1)
      t_index_hi=min(cond_n_temp,t_index+2)
      r_index_lo=max(1,r_index-1)
      r_index_hi=min(cond_n_rho,r_index+2)
! Cubic interpolation in RLG:
! Z0:
      call cinterp3(tbl%rho_grid(r_index_lo),tbl%rho_grid(r_index),tbl%rho_grid(r_index+1), &
           tbl%rho_grid(r_index_hi),log10_density,r_index,cond_n_rho, &
           tbl%log10_kappa_table(t_index_lo,r_index_lo,z_index), &
           tbl%log10_kappa_table(t_index_lo,r_index,z_index), &
           tbl%log10_kappa_table(t_index_lo,r_index+1,z_index), &
           tbl%log10_kappa_table(t_index_lo,r_index_hi,z_index), &
           cktmz0,drktmz0,dr2ktmz0,xr,message,ierr)
      if (ierr /= 0) return
      call cinterp3(tbl%rho_grid(r_index_lo),tbl%rho_grid(r_index),tbl%rho_grid(r_index+1), &
           tbl%rho_grid(r_index_hi),log10_density,r_index,cond_n_rho, &
           tbl%log10_kappa_table(t_index,r_index_lo,z_index), &
           tbl%log10_kappa_table(t_index,r_index,z_index), &
           tbl%log10_kappa_table(t_index,r_index+1,z_index), &
           tbl%log10_kappa_table(t_index,r_index_hi,z_index), &
           ckt0z0,drkt0z0,dr2kt0z0,xr,message,ierr)
      if (ierr /= 0) return
      call cinterp3(tbl%rho_grid(r_index_lo),tbl%rho_grid(r_index),tbl%rho_grid(r_index+1), &
           tbl%rho_grid(r_index_hi),log10_density,r_index,cond_n_rho, &
           tbl%log10_kappa_table(t_index+1,r_index_lo,z_index), &
           tbl%log10_kappa_table(t_index+1,r_index,z_index), &
           tbl%log10_kappa_table(t_index+1,r_index+1,z_index), &
           tbl%log10_kappa_table(t_index+1,r_index_hi,z_index), &
           ckt1z0,drkt1z0,dr2kt1z0,xr,message,ierr)
      if (ierr /= 0) return
      call cinterp3(tbl%rho_grid(r_index_lo),tbl%rho_grid(r_index),tbl%rho_grid(r_index+1), &
           tbl%rho_grid(r_index_hi),log10_density,r_index,cond_n_rho, &
           tbl%log10_kappa_table(t_index_hi,r_index_lo,z_index), &
           tbl%log10_kappa_table(t_index_hi,r_index,z_index), &
           tbl%log10_kappa_table(t_index_hi,r_index+1,z_index), &
           tbl%log10_kappa_table(t_index_hi,r_index_hi,z_index), &
           cktpz0,drktpz0,dr2ktpz0,xr,message,ierr)
      if (ierr /= 0) return
! Z1:
      call cinterp3(tbl%rho_grid(r_index_lo),tbl%rho_grid(r_index),tbl%rho_grid(r_index+1), &
           tbl%rho_grid(r_index_hi),log10_density,r_index,cond_n_rho, &
           tbl%log10_kappa_table(t_index_lo,r_index_lo,z_index+1), &
           tbl%log10_kappa_table(t_index_lo,r_index,z_index+1), &
           tbl%log10_kappa_table(t_index_lo,r_index+1,z_index+1), &
           tbl%log10_kappa_table(t_index_lo,r_index_hi,z_index+1), &
           cktmz1,drktmz1,dr2ktmz1,xr,message,ierr)
      if (ierr /= 0) return
      call cinterp3(tbl%rho_grid(r_index_lo),tbl%rho_grid(r_index),tbl%rho_grid(r_index+1), &
           tbl%rho_grid(r_index_hi),log10_density,r_index,cond_n_rho, &
           tbl%log10_kappa_table(t_index,r_index_lo,z_index+1), &
           tbl%log10_kappa_table(t_index,r_index,z_index+1), &
           tbl%log10_kappa_table(t_index,r_index+1,z_index+1), &
           tbl%log10_kappa_table(t_index,r_index_hi,z_index+1), &
           ckt0z1,drkt0z1,dr2kt0z1,xr,message,ierr)
      if (ierr /= 0) return
      call cinterp3(tbl%rho_grid(r_index_lo),tbl%rho_grid(r_index),tbl%rho_grid(r_index+1), &
           tbl%rho_grid(r_index_hi),log10_density,r_index,cond_n_rho, &
           tbl%log10_kappa_table(t_index+1,r_index_lo,z_index+1), &
           tbl%log10_kappa_table(t_index+1,r_index,z_index+1), &
           tbl%log10_kappa_table(t_index+1,r_index+1,z_index+1), &
           tbl%log10_kappa_table(t_index+1,r_index_hi,z_index+1), &
           ckt1z1,drkt1z1,dr2kt1z1,xr,message,ierr)
      if (ierr /= 0) return
      call cinterp3(tbl%rho_grid(r_index_lo),tbl%rho_grid(r_index),tbl%rho_grid(r_index+1), &
           tbl%rho_grid(r_index_hi),log10_density,r_index,cond_n_rho, &
           tbl%log10_kappa_table(t_index_hi,r_index_lo,z_index+1), &
           tbl%log10_kappa_table(t_index_hi,r_index,z_index+1), &
           tbl%log10_kappa_table(t_index_hi,r_index+1,z_index+1), &
           tbl%log10_kappa_table(t_index_hi,r_index_hi,z_index+1), &
           cktpz1,drktpz1,dr2ktpz1,xr,message,ierr)
      if (ierr /= 0) return
! Linear interpolation in ZLG:
      xz1=(log10_ion_charge-tbl%z_grid(z_index))/(tbl%z_grid(z_index+1)-tbl%z_grid(z_index))
      xz0=1d0-xz1
      cktm=xz0*cktmz0+xz1*cktmz1
      drktm=xz0*drktmz0+xz1*drktmz1
      dr2ktm=xz0*dr2ktmz0+xz1*dr2ktmz1
      ckt0=xz0*ckt0z0+xz1*ckt0z1
      drkt0=xz0*drkt0z0+xz1*drkt0z1
      dr2kt0=xz0*dr2kt0z0+xz1*dr2kt0z1
      ckt1=xz0*ckt1z0+xz1*ckt1z1
      drkt1=xz0*drkt1z0+xz1*drkt1z1
      dr2kt1=xz0*dr2kt1z0+xz1*dr2kt1z1
      cktp=xz0*cktpz0+xz1*cktpz1
      drktp=xz0*drktpz0+xz1*drktpz1
      dr2ktp=xz0*dr2ktpz0+xz1*dr2ktpz1
! Cubic interpolation in TLG:
      call cinterp3(tbl%temp_grid(t_index_lo),tbl%temp_grid(t_index),tbl%temp_grid(t_index+1), &
           tbl%temp_grid(t_index_hi),log10_temperature,t_index,cond_n_temp, &
           cktm,ckt0,ckt1,cktp, & ! input: values of lg kappa
! (output: lg kappa, d lg k / d lg T, d2 lg k / d2 lg T)
           log10_conductivity,dlnkappa_dlnt,dt2k,xt,message,ierr)
      if (ierr /= 0) return
      call cinterp3(tbl%temp_grid(t_index_lo),tbl%temp_grid(t_index),tbl%temp_grid(t_index+1), &
           tbl%temp_grid(t_index_hi),log10_temperature,t_index,cond_n_temp, &
           drktm,drkt0,drkt1,drktp, & ! input: values of d lg k / d lg rho
           dlnkappa_dlnrho,drtk,drt2k,xt,message,ierr) ! d lg k / d lg rho, d2 lgk/(d lgT d lg rho)
      if (ierr /= 0) return
end subroutine condopacp

! Given 4 values of Z and 4 values of V, find VF corresponding to 5th Z
!                                                       Version 23.05.99
!   Output: interp_value - interpolated value of function
!           interp_deriv - interpolated derivative
!           interp_deriv2 - interpolated second derivative
!           interp_frac - fraction of the path from grid_index to
!                         grid_index+1
!           message, ierr - a grid index off the grid: the reason, and 1
pure subroutine cinterp3(grid_lo2,grid_lo1,grid_hi1,grid_hi2,grid_target, &
     grid_index,grid_size,val_lo2,val_lo1,val_hi1,val_hi2, &
     interp_value,interp_deriv,interp_deriv2,interp_frac, message, ierr)


      real(dp), intent(in) :: grid_lo2, grid_lo1, grid_hi1, &
           grid_hi2, grid_target
      integer, intent(in) :: grid_index, grid_size
      real(dp), intent(in) :: val_lo2, val_lo1, val_hi1, val_hi2
      real(dp), intent(out) :: interp_value, interp_deriv, &
           interp_deriv2, interp_frac
      character(len=*), intent(out) :: message
      integer, intent(out) :: ierr

      real(dp) :: x, h, hm, v01, hp, v11, c2, c3

      ierr = 0
      message = ''
      if (grid_index <= 0.or.grid_index >= grid_size) then
         write(message,'(a,i0,a,i0)') 'Potekhin''s interpolation (cinterp3) was given grid index ', &
              grid_index, ' of ', grid_size
         ierr = 1
         return
      end if
      x=grid_target-grid_lo1
      h=grid_hi1-grid_lo1   ! basic interval
      interp_frac=x/h
      if (grid_index > 1) then
         hm=grid_lo1-grid_lo2  ! left adjoint interval
         v01=((val_hi1-val_lo1)/h**2+(val_lo1-val_lo2)/hm**2)/ &
         (1d0/h+1d0/hm) ! left derivative
      end if
      if (grid_index < grid_size-1) then
         hp=grid_hi2-grid_hi1 ! right adjoint interval
         v11=((val_hi1-val_lo1)/h**2+(val_hi2-val_hi1)/hp**2)/ &
         (1d0/h+1d0/hp) ! right derivative
      end if
      if (grid_index > 1.and.grid_index < grid_size-1) then   ! Cubic interpolation
         c2=3d0*(val_hi1-val_lo1)-h*(v11+2d0*v01)
         c3=h*(v01+v11)-2d0*(val_hi1-val_lo1)
         interp_value=val_lo1+v01*x+c2*interp_frac**2+c3*interp_frac**3
         interp_deriv=v01+(2d0*c2*interp_frac+3d0*c3*interp_frac**2)/h
         interp_deriv2=(2d0*c2+6d0*c3*interp_frac)/h**2
         return
      end if
      if (grid_index == 1) then   ! Quadratic interpolation
         c2=val_lo1-val_hi1+v11*h
         interp_value=val_hi1-v11*(h-x)+c2*(1d0-interp_frac)**2
         interp_deriv=v11-2d0*c2*(1d0-interp_frac)/h
         interp_deriv2=2d0*c2/h**2
      else  ! N0=MXNV-1
         c2=val_hi1-val_lo1-v01*h
         interp_value=val_lo1+v01*x+c2*interp_frac**2
         interp_deriv=v01+2d0*c2*interp_frac/h
         interp_deriv2=2d0*c2/h**2
      end if
end subroutine cinterp3


!----------------------------------------------------------------------
! The family's descriptor (opacity_source) and its procedures
!----------------------------------------------------------------------
! The Potekhin conductive opacity: in_table is .false. where the table
! gives none (kap_eval then tries Hubbard & Lampe's fit).
pure function conductive_source(settings) result(source)
      type(kap_settings_t), intent(in) :: settings
      type(kap_source) :: source

      source%name = 'Potekhin conductive'
      source%selected = settings%use_conductive_opacity
      source%load => load_conductive
      source%lookup => lookup_conductive
end function conductive_source

subroutine load_conductive(settings, paths, envelope_hydrogen_fraction, tables, message, ierr)
      type(kap_settings_t), intent(in) :: settings
      type(kap_table_paths_t), intent(in) :: paths
      real(dp), intent(in) :: envelope_hydrogen_fraction
      type(opacity_table_state), intent(inout) :: tables
      character(len=*), intent(out) :: message
      integer, intent(out) :: ierr

! (the reader reports its own errors)
      message = ''
      call read_conductive_table(tables%conductive, paths%conductive, ierr)
end subroutine load_conductive

pure subroutine lookup_conductive(settings, tables, point, res, in_table, message, ierr)
      type(kap_settings_t), intent(in) :: settings
      type(opacity_table_state), intent(inout) :: tables
      type(kap_point), intent(in) :: point
      type(kap_result), intent(inout) :: res
      logical, intent(out) :: in_table
      character(len=*), intent(out) :: message
      integer, intent(out) :: ierr

      call compute_conductive_opacity(tables%conductive, point%log10_density, &
           point%log10_temperature, point%hydrogen_fraction, point%metal_fraction, &
           res%opacity, res%log10_opacity, res%dlnkap_dlnrho, res%dlnkap_dlnt, &
           point%ion_fraction, in_table, message, ierr)
end subroutine lookup_conductive

!----------------------------------------------------------------------
! Sources
!----------------------------------------------------------------------
! The table and condopacp, cinterp3: A. Y. Potekhin's (condall06.d and
! its interpolation code, version 23.05.99; Potekhin et al. 1999, A&A
! 346, 345; Potekhin 1999, A&A 351, 787), kept under their names.
! compute_conductive_opacity: LLP's CONDOPACPINT (5/31/04),
! after Chris Burke's conductive-opacity code. Since its conversion to
! Fortran 90 (2026): the derivatives are the mixture's (the 2026-08 bug
! sweep: they multiplied by mix and took the rho derivatives for T), the
! table is read once per run at kap_init and passed in as a table set,
! and the range stops return ierr. Round 1B (2026-11-11): below log rho
! = -6 the mixture term's sign and the extrapolation's direction
! corrected (bug_sweep M222), and log10(16 sigma/3) computed from sigma
! where the F77 code wrote -3.5194 (log10(16 csig/3) = -3.51938).

end module conductive_opacity
