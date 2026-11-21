!----------------------------------------------------------------------
! surface_boundary
!----------------------------------------------------------------------
! The outer boundary condition of the Henyey solve. Envelope
! integrations at the three vertices of a triangle in the
! (log Teff, log L) plane around the current model each give log P,
! log T and log R at the fitting point; compute_surface_boundary fits
! log R, log L and log Teff there as linear functions of the
! fitting-point log P and log T, which henyey_iterate turns into the
! surface rows of the Henyey system. The triangle's geometry and the fit
! are the star-blind kernels of triangle_fit.f90.
module surface_boundary
      use, intrinsic :: iso_fortran_env, only: dp => real64
      use star_info_lib, only: star_info
      implicit none
      private
      public :: compute_surface_boundary

contains

!----------------------------------------------------------------------
! on_gray_fallback: the run has switched the atmosphere to the gray
! T(tau) relation (atm_choice_in_use 0) from the deck's tabulated one
! (physics%atm_choice, Kurucz or Allard) because Teff left its table.
! Derived from the run copy and its control rather than kept as a latch
! (legacy LTTAU), so that every re-arm and restore of atm_choice_in_use
! (begin_monte_carlo_run at the start of every Monte-Carlo run, each
! solar-calibration cycle) ends the fallback with it.
!   star reads: atm_choice_in_use, physics%atm_choice
!   star writes: none
pure logical function on_gray_fallback(s)
      type(star_info), intent(in) :: s
      on_gray_fallback = s%atm_choice_in_use == 0 .and. s%physics%atm_choice /= 0
end function on_gray_fallback

!----------------------------------------------------------------------
! compute_surface_boundary (legacy surfbc.f)
!----------------------------------------------------------------------
! Maintains the triangle of envelope integrations around the current
! (log Teff, log L) = (log10_teff, log_luminosity) and its fit,
! envelope_coeffs = c:
!   log R    = c(1) log P + c(2) log T + c(3)
!   log L    = c(4) log P + c(5) log T + c(6)
!   log Teff = c(7) log P + c(8) log T + c(9)
! at the fitting point (a plane through the three vertices, for each).
! In steps: switch to or from the gray atmosphere when Teff crosses the
! edge of a tabulated (Kurucz or Allard) T-tau relation, returning to
! the table only when it covers the model and a fresh triangle about it;
! start a new triangle, or reflect vertices until the triangle contains
! the point; leave the table, with a fresh triangle, when it does not
! cover a vertex about to be integrated (bug_sweep M321); integrate a new
! envelope (envelope_integration's atm_get) at every vertex that needs
! one; refit the coefficients. The geometry
! (start_triangle, reflect_until_inside) and the fit
! (fit_triangle_coefficients) are triangle_fit's kernels; this routine
! gathers their inputs, integrates the envelopes, and stores the results.
! tri_teffl and tri_logl hold the vertices, and vtx_logp, vtx_logt and
! vtx_logr each vertex's fitting-point log P, log T and log R.
! start_new_triangle builds three new envelopes about the point;
! reset_triangle redoes all three and retriangulates if needed. Both
! come back false. envelope_recomputed_flag is true if any envelope was
! integrated. (log10_teff, the model's, used to come back as the last
! integrated vertex's log Teff, which the first Newton pass then read;
! each vertex now has its own, vertex_log10_teff.)
! It works on the star's triangle and fit (triangle_log_teff,
! triangle_log_l_lsun, envelope_fit_coeffs, fit_point_logP/T/R,
! triangle_orientation, stored_vertex_index, stored_envelope_state, the
! flags recompute_envelope_triangle and reset_triangle), about the
! model's log Teff and log L, with the surface X and Z and log P(nz) as
! the guess at the fitting-point pressure. The two rotation factors are
! the caller's (1 without rotation); they are intent(inout) only because
! atm_get's dummies are.
!   star reads: convective_flag, log_L_lsun, log_Teff, log_total_mass,
!     logP, nz, physics%atm_choice, physics%spot_filling_factor,
!     physics%spot_temp_contrast, physics%tri_delta_logl,
!     physics%tri_delta_teffl, surface_hydrogen_fraction,
!     surface_metal_fraction, xa
!   star writes: atm_choice_in_use, envelope_fit_coeffs, fit_point_logP,
!     fit_point_logR, fit_point_logT, recompute_envelope_triangle,
!     reset_triangle, stored_envelope_state, stored_vertex_index,
!     triangle_log_l_lsun, triangle_log_teff, triangle_orientation
subroutine compute_surface_boundary(s, pressure_rotation_factor, &
     temperature_rotation_factor, saha_iterations, envelope_recomputed_flag, &
     ierr)

      use envelope_integration, only: atm_get, fitting_vertex, surface_log10_radius_cm, &
           ambient_log10_teff
      use triangle_fit, only: start_triangle, reflect_until_inside, &
           fit_triangle_coefficients, max_reflections
      use atm_lib, only: atm_leaves_table, atm_reenters_table, atm_note_choice_switch, &
           atm_eddington_gray, atm_table_covers, atm_note_point_outside
      use run_messages, only: solver_diagnostics
      use core_messages, only: core_report, core_log, message_length, unwritten_line
      use physical_constants, only: cgl, ln10
      use math_lib
      implicit none
      type(star_info), intent(inout) :: s
      real(dp), intent(inout) :: pressure_rotation_factor, &
           temperature_rotation_factor
      integer, intent(inout) :: saha_iterations
      logical, intent(out) :: envelope_recomputed_flag

      logical :: tri_vertex_valid(3)

      integer, intent(out) :: ierr
      integer :: jerr_atm
! --- locals ---
      integer :: i, vertex_being_computed, j
      real(dp) :: tri_err
      logical :: envelope_needs_recompute, print_envelope_flag, &
           save_boundary_flag
      real(dp) :: b, gl, rl, adjusted_teffl, vertex_log10_teff
      type(fitting_vertex) :: vertex
! the surface X and Z, and log P(nz), for atm_get
      real(dp) :: hydrogen_fraction, metal_fraction, log10_pressure_limit
      character(len=message_length) :: lines(4)

      ierr = 0
      hydrogen_fraction = s%surface_hydrogen_fraction
      metal_fraction = s%surface_metal_fraction
      log10_pressure_limit = s%logP(s%nz)
      call switch_atmosphere_choice()
      call mark_triangle_vertices()
      call locate_point_in_triangle()
      if (ierr /= 0) return
      call leave_table_at_vertex_outside()
      call integrate_vertex_envelopes()
      if (ierr /= 0) return
      call refit_coefficients()
      return

contains

! ---------------------------------------------------------------
! The surface a vertex (or the model) at (log Teff, log L) gives
! atm_get: its radius from L = 4 pi R^2 sigma Teff^4, its gravity,
! log g = log G + log M - 2 log R, and the log Teff its atmosphere
! starts from (spotted runs, G. Somers: when the outermost shell is
! convective and spots are on, the Teff of the unspotted, ambient,
! surface).
subroutine surface_point(log_teff, log_l, log_radius, log_gravity, atmosphere_log_teff)
      real(dp), intent(in) :: log_teff, log_l
      real(dp), intent(out) :: log_radius, log_gravity, atmosphere_log_teff
      log_radius = surface_log10_radius_cm(s, log_l, log_teff)
      log_gravity = cgl + s%log_total_mass - log_radius - log_radius
      if (s%convective_flag(s%nz).and.s%physics%spot_filling_factor /= 0.0.and.s%physics%spot_temp_contrast /= 1.0) then
         atmosphere_log_teff = ambient_log10_teff(s, log_teff)
      else
         atmosphere_log_teff = log_teff
      end if
end subroutine surface_point

! ---------------------------------------------------------------
! Fall back to the gray atmosphere and start a new triangle when Teff
! leaves the table of the working choice (atm_leaves_table: log Teff 3.95
! for the Kurucz table, the Allard tables' last log Teff; MHP 9/01).
! Switch back to the deck's choice, with a new triangle as well, only
! when the table takes the model back (atm_reenters_table: Teff below
! the edge, and the table covering the model's log Teff and log g) and
! covers the three vertices of a fresh triangle about it
! (atm_table_covers): an Allard model whose log g is outside the tables
! stays gray, where it used to switch back at every model and fail its
! first vertex (bug_sweep M321). atm writes the note of each switch, to
! the terminal and the run log. (The switch back used to keep the
! triangle, whose vertices held gray-atmosphere envelopes, until each
! was reflected.)
subroutine switch_atmosphere_choice()
      if (atm_leaves_table(s%atm_choice_in_use, s%log_Teff)) then
         call atm_note_choice_switch(s%atm_choice_in_use, atm_eddington_gray, s%log_Teff)
         s%atm_choice_in_use = atm_eddington_gray
         s%recompute_envelope_triangle = .true.
      end if
      if (on_gray_fallback(s)) then
         if (table_takes_model_back()) then
            s%atm_choice_in_use = s%physics%atm_choice
            s%recompute_envelope_triangle = .true.
            call atm_note_choice_switch(atm_eddington_gray, s%physics%atm_choice, s%log_Teff)
         end if
      end if
end subroutine switch_atmosphere_choice

! Whether the deck's table takes the model back from the gray
! atmosphere: the model re-enters it (atm_reenters_table at its log Teff
! and log g), and it covers the vertices of the triangle that the switch
! would start about the model (start_triangle's, at the atmosphere's
! log Teff and the vertex's log g).
logical function table_takes_model_back()
      real(dp) :: fresh_log_teff(3), fresh_log_l(3), fresh_orientation, log_radius, log_gravity, &
           atmosphere_log_teff
      integer :: k
      call surface_point(s%log_Teff, s%log_L_lsun, log_radius, log_gravity, atmosphere_log_teff)
      table_takes_model_back = atm_reenters_table(s%physics%atm_choice, s%log_Teff, log_gravity)
      if (.not. table_takes_model_back) return
      call start_triangle(s%log_Teff, s%log_L_lsun, &
           s%physics%tri_delta_teffl, s%physics%tri_delta_logl, &
           fresh_log_teff, fresh_log_l, fresh_orientation)
      do k = 1, 3
         call surface_point(fresh_log_teff(k), fresh_log_l(k), log_radius, log_gravity, &
              atmosphere_log_teff)
         table_takes_model_back = table_takes_model_back .and. &
              atm_table_covers(s%physics%atm_choice, atmosphere_log_teff, log_gravity)
      end do
end function table_takes_model_back

! ---------------------------------------------------------------
! When the working table does not cover a vertex about to be integrated
! (atm_table_covers, at the atmosphere's log Teff and the vertex's log g:
! the Allard tables' range and stencil rows), the gray atmosphere becomes
! the working choice, with atm's note, and a fresh triangle about the
! model is started, so that no triangle mixes table and gray envelopes
! (the kernel used to switch inside one integration: bug_sweep M321).
subroutine leave_table_at_vertex_outside()
      real(dp) :: log_radius, log_gravity, atmosphere_log_teff
      integer :: k
      do k = 1, 3
         if (tri_vertex_valid(k)) cycle
         call surface_point(s%triangle_log_teff(k), s%triangle_log_l_lsun(k), log_radius, &
              log_gravity, atmosphere_log_teff)
         if (.not. atm_table_covers(s%atm_choice_in_use, atmosphere_log_teff, log_gravity)) then
            call atm_note_point_outside(s%atm_choice_in_use, atmosphere_log_teff, log_gravity)
            s%atm_choice_in_use = atm_eddington_gray
            s%recompute_envelope_triangle = .true.
            call mark_triangle_vertices()
            call locate_point_in_triangle()
            return
         end if
      end do
end subroutine leave_table_at_vertex_outside

! ---------------------------------------------------------------
! No envelope recomputed yet; all three vertices need new envelopes for
! a new or reset triangle, otherwise all three are still valid.
! tri_err, the tolerance of the inside test, is always zero.
subroutine mark_triangle_vertices()
      envelope_recomputed_flag = .false.
      if (s%recompute_envelope_triangle.or.s%reset_triangle) then
       tri_vertex_valid(1) = .false.
       tri_vertex_valid(2) = .false.
       tri_vertex_valid(3) = .false.
       s%stored_vertex_index = 0
       tri_err = 0.0d0
       s%reset_triangle = .false.
      else
       tri_vertex_valid(1) = .true.
       tri_vertex_valid(2) = .true.
       tri_vertex_valid(3) = .true.
       tri_err = 0.0d0
      end if
end subroutine mark_triangle_vertices

! ---------------------------------------------------------------
! Start a triangle about (Teff, L), dT = tri_delta_teffl wide and
! dL = tri_delta_logl high, or reflect vertices of the old one through
! the midpoints of their opposite edges until it contains the point; a
! reflected vertex needs a new envelope.
subroutine locate_point_in_triangle()
      logical :: reflected(3)
      integer :: n_reflections
      if (s%recompute_envelope_triangle) then
       call start_triangle(s%log_Teff, s%log_L_lsun, &
            s%physics%tri_delta_teffl, s%physics%tri_delta_logl, &
            s%triangle_log_teff, s%triangle_log_l_lsun, s%triangle_orientation)
       s%recompute_envelope_triangle = .false.
      else
       call reflect_until_inside(s%triangle_log_teff, s%triangle_log_l_lsun, s%triangle_orientation, &
            s%log_Teff, s%log_L_lsun, tri_err, reflected, n_reflections, ierr)
       if (ierr /= 0) then
          lines = unwritten_line
          write(lines,10) s%log_Teff, s%log_L_lsun, max_reflections
          call core_report(lines)
 10       format(' ERROR: surface boundary: the envelope triangle did not reach log Teff =',f8.5, &
               &  ', log L =',f9.5,' in',i5,' reflections' &
               &  /'   (a triangle of zero area, or one whose orientation', &
               &  ' disagrees with its vertices); run stopped')
          return
       end if
       do i = 1,3
          if (reflected(i)) tri_vertex_valid(i) = .false.
       end do
      end if
end subroutine locate_point_in_triangle

! ---------------------------------------------------------------
! Integrate a new envelope at every vertex that needs one; a failure
! leaves ierr nonzero.
subroutine integrate_vertex_envelopes()
      envelope_needs_recompute = .false.
      do i = 1,3
       if (.not.tri_vertex_valid(i)) then
! The vertex's L (Lsun), and its surface (surface_point).
          envelope_recomputed_flag = .true.
          vertex_log10_teff = s%triangle_log_teff(i)
          b = exp(ln10*s%triangle_log_l_lsun(i))
          call surface_point(vertex_log10_teff, s%triangle_log_l_lsun(i), rl, gl, adjusted_teffl)
          print_envelope_flag = .false.
          vertex_being_computed=i
          save_boundary_flag = .true.
! The vertex goes to atm_get as one record (fitting_vertex): the star's
! fitting point and stored envelope state in, and what the integration
! wrote back (after a failure too: it leaves what it did not reach).
          vertex = fitting_vertex(index=vertex_being_computed, &
               log10_pressure=s%fit_point_logP(i), log10_radius=s%fit_point_logR(i), &
               log10_temperature=s%fit_point_logT(i), &
               stored_state=s%stored_envelope_state, &
               stored_vertex_index=s%stored_vertex_index)
          call atm_get(s, b,pressure_rotation_factor,temperature_rotation_factor,gl, &
                 rl,adjusted_teffl,hydrogen_fraction,metal_fraction, &
                 s%xa(:,s%nz),log10_pressure_limit,saha_iterations,ierr=jerr_atm, &
                 vertex=vertex)
          s%fit_point_logP(i) = vertex%log10_pressure
          s%fit_point_logR(i) = vertex%log10_radius
          s%fit_point_logT(i) = vertex%log10_temperature
          s%stored_envelope_state = vertex%stored_state
          s%stored_vertex_index = vertex%stored_vertex_index
! An integration failure (envelope_termination) or a table error comes
! back in jerr_atm; the caller (refresh_surface_bc) propagates it.
          if (jerr_atm /= 0) then
             ierr = jerr_atm
             return
          end if
          envelope_needs_recompute = .true.
       end if
      end do
end subroutine integrate_vertex_envelopes

! ---------------------------------------------------------------
! Refit the coefficients when any envelope is new: for log R, log L and
! log Teff, the plane in the fitting-point (log P, log T) through the
! three vertices.
subroutine refit_coefficients()
      if (envelope_needs_recompute) then
       call fit_triangle_coefficients(s%fit_point_logP, s%fit_point_logT, s%fit_point_logR, &
            s%triangle_log_l_lsun, s%triangle_log_teff, s%envelope_fit_coeffs, ierr)
       if (ierr /= 0) then
          lines = unwritten_line
          write(lines,20)
          call core_report(lines)
 20       format(' ERROR: surface boundary: the envelope triangle''s fitting points are collinear', &
               &  ' in (log P, log T): no boundary condition can be fitted; run stopped')
          return
       end if
       if (solver_diagnostics()) then
        lines = unwritten_line
        write(lines,50)(i,tri_vertex_valid(i),s%triangle_log_teff(i),s%triangle_log_l_lsun(i),s%fit_point_logP(i),s%fit_point_logT(i),s%fit_point_logR(i), &
              (s%envelope_fit_coeffs(3*(i-1)+j),j=1,3), i=1,3)
        call core_log(lines)
       end if
 50      format(' ENVELOPE TRIANGLE  LOG(TE)  LOG(L)   LOG(P)   LOG(T)', &
              3X,'LOG(R)   COEFFICIENTS'/I14,L1,2X,5F9.5,8X,'LOG(R)', &
              3F10.5/ I14,L1,2X,5F9.5,5X,'LOG(L/L0)',3F10.5/ &
              I14,L1,2X,5F9.5,7X,'LOG(TE)',3F10.5)
      else
       if (solver_diagnostics()) then
          lines = unwritten_line
          write(lines,70)
          call core_log(lines)
       end if
 70      format(' ENVELOPE TRIANGLE NOT CHANGED')
      end if
end subroutine refit_coefficients

end subroutine compute_surface_boundary

end module surface_boundary
