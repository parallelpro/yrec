!----------------------------------------------------------------------
! composition_layout
!----------------------------------------------------------------------
! The rows of the composition vector xa (one column per zone): the
! species each slot holds, and how many slots the two composition sets
! use. Constants only, shared by the model state (star_info_lib
! re-exports them) and the physics domains, which take the layout from
! here rather than from star_info_lib.
!
! Slot 3 is the TOTAL metal mass fraction Z (YREC evolves Z as one
! species); the heavy elements in slots 5..11 and 13..15 are diffusion
! and burning tracers carried inside Z, not independent contributions
! to it. The basic set is slots i_h1..i_o18; the extended set
! (physics%use_extended_composition) adds i_h2..i_be9. Composition arrays
! are always dimensioned for the extended set.
module composition_layout
      implicit none
      private
      integer, parameter, public :: &
           i_h1  = 1,  i_he4 = 2,  i_metals = 3,  i_he3 = 4, &
           i_c12 = 5,  i_c13 = 6,  i_n14 = 7,     i_n15 = 8, &
           i_o16 = 9,  i_o17 = 10, i_o18 = 11,    i_h2  = 12, &
           i_li6 = 13, i_li7 = 14, i_be9 = 15
      integer, parameter, public :: &
           n_species_basic = 11, n_species_extended = 15
! The atomic masses (amu) of the first four slots, H1, He4, the metals
! taken as C12, and He3, for a fully ionized gas's mean molecular weight
! (shell_physics, rotation's transport_checks), and for rotation's
! viscosity, kap's conductive opacity (H, He4) and net's Caughlan &
! Fowler prefactors (He4, C12) since round 3D: the F77's values, whose
! source is not recorded (the 2020 atomic mass evaluation gives
! 1.00782503, 4.00260325 and 3.01602932).
      real(kind(1.0d0)), parameter, public :: &
           basic_atomic_weight(4) = [1.007825d0, 4.002603d0, 12.0d0, 3.01603d0]
! The most mesh points a model may have (the size of every per-zone
! array; star_info_lib re-exports it).
      integer, parameter, public :: json = 5000
! The 12-species surface mixture (physics%mixture_weights_seed,
! envelope_number_fractions, read_starting_model's weights and atomic
! weights, read_laol_tables's table read): element per slot. H and
! He are computed from the envelope X/Z, the ten metals are the mixture.
      integer, parameter, public :: &
           ix_na = 1, ix_al = 2, ix_mg = 3, ix_fe = 4, ix_si = 5, &
           ix_c = 6, ix_h = 7, ix_o = 8, ix_n = 9, ix_ar = 10, &
           ix_ne = 11, ix_he = 12, n_mix_species = 12
end module composition_layout
