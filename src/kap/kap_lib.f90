!----------------------------------------------------------------------
! kap_lib
!----------------------------------------------------------------------
! The public interface of kap/, the opacities: everything code outside
! kap/ may use, here and only here (check_boundaries enforces it).
!     kap_init        check and install the settings (kap_settings_t,
!                     built by the star layer's kap_settings_from_star),
!                     choose the families they select, and load their
!                     tables from the paths record
!     kap_get         the opacity of a zone and its log derivatives, in
!                     a result array (i_kap, i_log10_kap,
!                     i_dlnkap_dlnrho, i_dlnkap_dlnt)
!     kap_update_surface_tables   rebuild the surface-composition tables
!                     when the envelope X changes
!     kap_set_envelope_metal_fraction   the envelope Z, whenever it
!                     changes (a single-Z interior table serves the
!                     zones at that Z)
!     set_kap_settings   install settings without reloading tables (for
!                     test programs: choosing families the tables of
!                     which were not loaded gives an error at a lookup)
! kap_get evaluates the opacity in named steps (kap_eval): the molecular
! family's opacity below molecular_opacity_logt_max; the interior
! family's above molecular_opacity_logt_min (blended toward the pure-Z
! table in a helium-burning core); the ramp between the two; and the
! conductive opacity added harmonically (Potekhin's table, else Hubbard
! & Lampe's fit). Which family plays each role is opacity_families'
! precedence list; each family is one module (opal95_opacity, ...). kap
! reads no star, and holds its state (opacity_tables' types) here.
module kap_lib
      use, intrinsic :: iso_fortran_env, only: dp => real64
      use opacity_tables, only: kap_settings_t, kap_table_paths_t, opacity_table_state
      use opacity_source, only: kap_point, kap_result, kap_source
      use opacity_families, only: interior_families, molecular_families, select_families
      use opacity_blending, only: blend_results_in_z, ramp_to_molecular, &
           hubbard_lampe_applies, hubbard_lampe_opacity, add_conduction
      use kap_messages, only: kap_report, message_length, unwritten_line
      implicit none
      private
      public :: kap_get, kap_init, kap_update_surface_tables, &
           kap_set_envelope_metal_fraction
! the settings record (opacity_tables), its setter, and the paths record
      public :: kap_settings_t, set_kap_settings, kap_table_paths_t
! result-array slots for kap_get (MESA's kap-results shape)
      integer, parameter, public :: &
           i_kap = 1, i_log10_kap = 2, i_dlnkap_dlnrho = 3, &
           i_dlnkap_dlnt = 4
      integer, parameter, public :: num_kap_results = 4

! A helium-burning core: Z above helium_core_metal_fraction and log T
! above helium_core_logt (10^7 K) take the pure-Z table's blend. Below
! that temperature, Z above max_interior_metal_fraction is outside the
! interior tables.
      real(dp), parameter :: helium_core_metal_fraction = 0.1d0, &
           helium_core_logt = 7.0d0, max_interior_metal_fraction = 0.12d0

! kap's state: every family's tables, their warm-start cursors and
! composition caches (opacity_tables' types), and the envelope's metal
! fraction (kap_init's, then kap_set_envelope_metal_fraction's). Only
! this module writes it: the
! family routines get their sets as arguments. initial_tables is never
! written: it holds what a fresh process starts from (the grids' and
! cursors' initial values, zero elsewhere), and kap_init starts each run
! from it, so a second run in one process starts where the first did.
      type(opacity_table_state), save :: tables, initial_tables
! the run's settings (kap_init's or set_kap_settings'), which the
! families' procedures get as an argument
      type(kap_settings_t), save :: kap_settings
! the families the settings select (opacity_families), one per role
      type(kap_source), save :: interior, molecular, helium_core, conduction

contains

!----------------------------------------------------------------------
! kap_get
!----------------------------------------------------------------------
! The opacity at (log10 rho, log10 T, X, Z) and its log derivatives, in
! res (the i_* slots), from kap_eval. ion_fraction is the ionized
! fractions of H, He+ and He++ (the caller's eos_res%ion_fraction),
! which the conductive opacity weights its species by; kap does not
! change them. On an error (ierr /= 0, with its message written) res is
! left as it was.
subroutine kap_get(log10_density, log10_temperature, &
     hydrogen_fraction, metal_fraction, res, ion_fraction, ierr)
      real(dp), intent(in) :: log10_density, log10_temperature, &
           hydrogen_fraction, metal_fraction
      real(dp), intent(inout) :: res(:)
      real(dp), intent(in) :: ion_fraction(:)
      integer, intent(out) :: ierr
      type(kap_point) :: point
      type(kap_result) :: result

      point = kap_point(log10_density, log10_temperature, hydrogen_fraction, &
           metal_fraction, ion_fraction(1:3))
      call kap_eval(point, result, ierr)
      if (ierr /= 0) return
      res(i_kap) = result%opacity
      res(i_log10_kap) = result%log10_opacity
      res(i_dlnkap_dlnrho) = result%dlnkap_dlnrho
      res(i_dlnkap_dlnt) = result%dlnkap_dlnt
end subroutine kap_get

!----------------------------------------------------------------------
! kap_eval
!----------------------------------------------------------------------
! The opacity at point, in four steps:
!   1. molecular_opacity: the molecular family's, at log T up to its
!      window's top (molecular_opacity_logt_max);
!   2. interior_opacity: the interior family's, unless the point is
!      below the interior window (molecular_opacity_logt_min) and the
!      molecular family has a value there;
!   3. the ramp: between the windows' ends, linear in kappa from the
!      molecular to the interior opacity (below it, the molecular one);
!   4. conduction: the Potekhin conductive opacity, else Hubbard &
!      Lampe's where it applies, added harmonically.
! A step that fails returns ierr with the reason in message (its own, or
! the family's), and kap_eval reports it (kap_report, "kap_get: ...").
subroutine kap_eval(point, result, ierr)
      type(kap_point), intent(in) :: point
      type(kap_result), intent(out) :: result
      integer, intent(out) :: ierr
      character(len=message_length) :: message

      message = ''
      call evaluate_steps()
      if (ierr /= 0) call report_reason('kap_get', message)

contains

subroutine evaluate_steps()
      type(kap_result) :: molecular_result, conductive_result
      logical :: have_molecular, have_conductive

      call molecular_opacity(point, molecular_result, have_molecular, message, ierr)
      if (ierr /= 0) return
      if (.not. (point%log10_temperature < interior%logt_min .and. have_molecular)) then
         call interior_opacity(point, result, message, ierr)
         if (ierr /= 0) return
      end if
      if (have_molecular .and. point%log10_temperature <= molecular%logt_max) then
         call ramp_to_molecular(point%log10_temperature, interior%logt_min, &
              molecular%logt_max, molecular_result, result)
      end if
      call conductive_opacity(point, conductive_result, have_conductive, message, ierr)
      if (ierr /= 0) return
      if (.not. have_conductive) then
         if (.not. hubbard_lampe_applies(point%log10_density, point%log10_temperature)) return
         conductive_result = hubbard_lampe_opacity(point%log10_density, &
              point%log10_temperature, point%hydrogen_fraction)
      end if
      call add_conduction(result, conductive_result)
end subroutine evaluate_steps

end subroutine kap_eval

! Step 1: the molecular family's opacity, where its window reaches the
! point; have_molecular is .false. without one, or where its table has
! no value (Kurucz 1990).
subroutine molecular_opacity(point, res, have_molecular, message, ierr)
      type(kap_point), intent(in) :: point
      type(kap_result), intent(inout) :: res
      logical, intent(out) :: have_molecular
      character(len=*), intent(out) :: message
      integer, intent(out) :: ierr

      ierr = 0
      message = ''
      have_molecular = .false.
      if (.not. (molecular%selected .and. point%log10_temperature <= molecular%logt_max)) return
      call molecular%lookup(kap_settings, tables, point, res, have_molecular, message, ierr)
      if (ierr /= 0) have_molecular = .false.
end subroutine molecular_opacity

! Step 2: the interior family's opacity. A helium-burning core blends it
! toward the pure-Z table; above max_interior_metal_fraction, or at a Z
! off the envelope's (the model's now: kap_set_envelope_metal_fraction)
! for a family without a table there, there is none.
subroutine interior_opacity(point, res, message, ierr)
      type(kap_point), intent(in) :: point
      type(kap_result), intent(inout) :: res
      character(len=*), intent(out) :: message
      integer, intent(out) :: ierr
      logical :: in_table

      ierr = 0
      message = ''
      if (point%metal_fraction > helium_core_metal_fraction .and. &
           point%log10_temperature > helium_core_logt) then
         call helium_core_opacity(point, res, message, ierr)
      else if (point%metal_fraction > max_interior_metal_fraction) then
         write(message,'(a,f8.5,a,f8.5,a)') 'no interior opacity at Z =', &
              point%metal_fraction, ' and log T =', point%log10_temperature, &
              ': above Z = 0.12 the tables reach only helium-burning cores (log T > 7)'
         ierr = 1
      else if (.not. interior%selected) then
         call no_interior_family(point, message, ierr)
      else if ((abs(point%metal_fraction - tables%envelope_metal_fraction) > &
           kap_settings%metal_fraction_match_tolerance) .and. .not.kap_settings%use_two_z_tables &
           .and. .not.interior%covers_any_z) then
         write(message,'(a,f8.5,a,f8.5,a)') 'no interior opacity at Z =', &
              point%metal_fraction, ': the ' // trim(interior%name) // &
              ' table is at the envelope''s Z =', tables%envelope_metal_fraction, &
              ' (use_z_ramp or use_diffusion_z reads two)'
         ierr = 1
      else
         call interior%lookup(kap_settings, tables, point, res, in_table, message, ierr)
      end if
end subroutine interior_opacity

! Step 2 in a helium-burning core: the interior family's single-Z table
! (at its Z, table_z) blended linearly in Z toward the pure-Z table,
! placed at Z = 1.
subroutine helium_core_opacity(point, res, message, ierr)
      type(kap_point), intent(in) :: point
      type(kap_result), intent(inout) :: res
      character(len=*), intent(out) :: message
      integer, intent(out) :: ierr
      type(kap_result) :: pure_z_result
      real(dp) :: table_z
      logical :: in_table

      ierr = 0
      message = ''
      if (.not. helium_core%selected) then
         write(message,'(a,f8.5,a,f8.5,a)') 'a helium-burning core (Z =', &
              point%metal_fraction, ' above 0.1, log T =', point%log10_temperature, &
              ' above 7) needs the pure-Z table (use_pure_z_table)'
         ierr = 1
         return
      end if
      call helium_core%lookup(kap_settings, tables, point, pure_z_result, in_table, message, ierr)
      if (ierr /= 0) return
      if (.not. interior%selected) then
! (kap_init refuses these settings; set_kap_settings does not check)
         call no_interior_family(point, message, ierr)
         return
      end if
      call interior%core_lookup(kap_settings, tables, point, res, table_z, message, ierr)
      if (ierr /= 0) return
      call blend_results_in_z(res, pure_z_result, point%metal_fraction, table_z, 1.0d0)
end subroutine helium_core_opacity

subroutine no_interior_family(point, message, ierr)
      type(kap_point), intent(in) :: point
      character(len=*), intent(out) :: message
      integer, intent(out) :: ierr

      write(message,'(a,3(a,f8.5))') 'no interior opacity table chosen', &
           ' (use_opal95_tables, use_opal92_tables or use_laol89_tables); X =', &
           point%hydrogen_fraction, ', Z =', point%metal_fraction, ', log T =', &
           point%log10_temperature
      ierr = 1
end subroutine no_interior_family

! Step 4's table: the Potekhin conductive opacity, where it has one
! (have_conductive).
subroutine conductive_opacity(point, res, have_conductive, message, ierr)
      type(kap_point), intent(in) :: point
      type(kap_result), intent(inout) :: res
      logical, intent(out) :: have_conductive
      character(len=*), intent(out) :: message
      integer, intent(out) :: ierr

      ierr = 0
      message = ''
      have_conductive = .false.
      if (.not. conduction%selected) return
      call conduction%lookup(kap_settings, tables, point, res, have_conductive, message, ierr)
end subroutine conductive_opacity

! A step's or a family's reason for its ierr, reported with the entry
! point that met it (none when a table reader has reported the error).
subroutine report_reason(entry_name, message)
      character(len=*), intent(in) :: entry_name, message
      character(len=message_length) :: line

      if (len_trim(message) == 0) return
      line = entry_name // ': ' // trim(message)
      call kap_report([line])
end subroutine report_reason

!----------------------------------------------------------------------
! kap_init
!----------------------------------------------------------------------
! Once per run (setup's install_run_settings, at the start of run_yrec):
! check and install the settings, start from initial_tables, choose the
! families (opacity_families) and load their tables: the conductive
! table, the interior family's, the pure-Z table and the molecular
! family's. A setting that cannot work, or a table that cannot be read
! or built, returns ierr = 1 with its message reported (kap_messages).
! A role (interior or molecular) with more than one family selected is a
! warning: the first of its precedence list is used.
subroutine kap_init(settings, paths, envelope_hydrogen_fraction, &
     envelope_metal_fraction, ierr)
      type(kap_settings_t), intent(in) :: settings
      type(kap_table_paths_t), intent(in) :: paths
      real(dp), intent(in) :: envelope_hydrogen_fraction, &
           envelope_metal_fraction
      integer, intent(out) :: ierr

      call check_kap_settings(settings, ierr)
      if (ierr /= 0) return
      call warn_passed_over_families(interior_families(settings), 'interior')
      call warn_passed_over_families(molecular_families(settings), 'molecular')
      call set_kap_settings(settings)
      tables = initial_tables
      tables%envelope_metal_fraction = envelope_metal_fraction
      call load_family(conduction, ierr)
      if (ierr /= 0) return
      call load_family(interior, ierr)
      if (ierr /= 0) return
      call load_family(helium_core, ierr)
      if (ierr /= 0) return
      call load_family(molecular, ierr)

contains

subroutine load_family(family, ierr)
      type(kap_source), intent(in) :: family
      integer, intent(out) :: ierr
      character(len=message_length) :: message

      ierr = 0
      if (.not. family%selected) return
      call family%load(kap_settings, paths, envelope_hydrogen_fraction, tables, message, ierr)
      if (ierr /= 0) call report_reason('kap_init', message)
end subroutine load_family

end subroutine kap_init

! ---------------------------------------------------------------
! One warning when more than one of a role's families (in precedence
! order) is selected: the first is used, the others are neither loaded
! nor used.
subroutine warn_passed_over_families(families, role)
      type(kap_source), intent(in) :: families(:)
      character(len=*), intent(in) :: role
      character(len=message_length) :: lines(1), names
      integer :: k, first
      if (count(families%selected) < 2) return
      names = ''
      first = 0
      do k = 1, size(families)
         if (.not. families(k)%selected) cycle
         if (first == 0) then
            first = k
            names = trim(families(k)%name)
         else
            names = trim(names)//', '//trim(families(k)%name)
         end if
      end do
      lines = unwritten_line
      lines(1) = ' WARNING: kap_init: more than one '//role//' opacity family is selected (' &
           //trim(names)//'); the first, '//trim(families(first)%name) &
           //', is used, and the others are neither loaded nor used'
      call kap_report(lines)
end subroutine warn_passed_over_families

!----------------------------------------------------------------------
! set_kap_settings
!----------------------------------------------------------------------
! Install settings and choose their families, without loading tables
! (kap_init's first step; test programs call it to switch a family off).
subroutine set_kap_settings(settings)
      type(kap_settings_t), intent(in) :: settings

      kap_settings = settings
      call select_families(settings, interior, molecular, helium_core, conduction)
end subroutine set_kap_settings

!----------------------------------------------------------------------
! check_kap_settings
!----------------------------------------------------------------------
! Refuse, before any table is read, settings that cannot give an
! opacity (each would otherwise give a NaN or an undefined opacity with
! ierr = 0 at some lookup): ierr = 1 and a kap_report naming the
! controls.
!   - the pure-Z table blends toward an interior table above Z = 0.1, so
!     it needs one;
!   - with two Z tables (the Z ramp or Z diffusion), a family in use that
!     blends its two tables linearly in Z needs two different table Zs
!     (OPAL 1995 and the Alexander tables interpolate in Z instead);
!   - the molecular ramp needs molecular_opacity_logt_min below
!     molecular_opacity_logt_max when a molecular family is on.
! What only a family knows it checks at its load: a table file that
! states another Z than its control's (OPAL 1992, LAOL 1989), a LAOL
! tolerance that is not positive, a table without rows (Kurucz 1990).
subroutine check_kap_settings(settings, ierr)
      type(kap_settings_t), intent(in) :: settings
      integer, intent(out) :: ierr
      type(kap_source) :: interior_family, molecular_family, helium_core_family, &
           conduction_family
      character(len=message_length) :: lines(1)

      ierr = 0
      lines = unwritten_line
      call select_families(settings, interior_family, molecular_family, &
           helium_core_family, conduction_family)
      if (helium_core_family%selected .and. .not. interior_family%selected) then
         write(lines,'(a)') 'kap_init: use_pure_z_table needs an interior table ' // &
              '(use_opal95_tables, use_opal92_tables or use_laol89_tables)'
      else if (settings%use_two_z_tables .and. same_table_zs(interior_family)) then
         call two_z_message(interior_family)
      else if (settings%use_two_z_tables .and. same_table_zs(molecular_family)) then
         call two_z_message(molecular_family)
      else if (molecular_family%selected .and. .not. (settings%molecular_opacity_logt_min < &
           settings%molecular_opacity_logt_max)) then
         write(lines,'(a,2(1pe12.5,a))') 'kap_init: molecular_opacity_logt_min (', &
              settings%molecular_opacity_logt_min, ') must be below molecular_opacity_logt_max (', &
              settings%molecular_opacity_logt_max, ')'
      end if
      if (lines(1)(1:1) /= unwritten_line) then
         call kap_report(lines)
         ierr = 1
      end if

contains

logical function same_table_zs(family)
      type(kap_source), intent(in) :: family
      same_table_zs = family%selected .and. family%blends_two_z .and. &
           family%table_z(1) == family%table_z(2)
end function same_table_zs

subroutine two_z_message(family)
      type(kap_source), intent(in) :: family
      write(lines,'(a,1pe12.5)') 'kap_init: two ' // trim(family%name) // &
           ' tables (use_z_ramp or use_diffusion_z) need two Zs; ' // &
           trim(family%table_z_controls(1)) // ' = ' // trim(family%table_z_controls(2)) // &
           ' =', family%table_z(1)
end subroutine two_z_message

end subroutine check_kap_settings

!----------------------------------------------------------------------
! kap_update_surface_tables
!----------------------------------------------------------------------
! Rebuild the interior and molecular families' surface-composition
! tables (OPAL 1995-format, OPAL 1992, Alexander 1994) at a new envelope
! X, from the tables kap_init read. A table that cannot be built returns
! ierr with its reason reported.
subroutine kap_update_surface_tables(hydrogen_fraction, ierr)
      real(dp), intent(in) :: hydrogen_fraction
      integer, intent(out) :: ierr
      character(len=message_length) :: message

      ierr = 0
      if (interior%selected .and. associated(interior%refresh)) then
         call interior%refresh(kap_settings, hydrogen_fraction, tables, message, ierr)
         if (ierr /= 0) then
            call report_reason('kap_update_surface_tables', message)
            return
         end if
      end if
      if (molecular%selected .and. associated(molecular%refresh)) then
         call molecular%refresh(kap_settings, hydrogen_fraction, tables, message, ierr)
         if (ierr /= 0) call report_reason('kap_update_surface_tables', message)
      end if
end subroutine kap_update_surface_tables

!----------------------------------------------------------------------
! kap_set_envelope_metal_fraction
!----------------------------------------------------------------------
! The envelope's Z, whenever it changes (setup's
! install_surface_z_settings: the run plan's Z, the first card's model,
! a Z rescale). An interior family with one table that does not
! interpolate in Z (OPAL 1992 or LAOL 1989 without use_two_z_tables)
! serves the zones at this Z and no other (interior_opacity); kap_init
! starts from its own argument, the Z the run plan gives.
subroutine kap_set_envelope_metal_fraction(metal_fraction)
      real(dp), intent(in) :: metal_fraction

      tables%envelope_metal_fraction = metal_fraction
end subroutine kap_set_envelope_metal_fraction

end module kap_lib
