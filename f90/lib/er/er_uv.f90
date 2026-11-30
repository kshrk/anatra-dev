!-------------------------------------------------------------------------------
!
!  Module   mod_er_uv
!    Solute-solvent pair energies and the solute self energy for one solute
!    configuration (get_uv_energy in engproc.F90 of ERmod 1.0.4), and the
!    weight of a system configuration in the NPT ensemble (volcorrect)
!
!    (c) Copyright 2026 Osaka Univ. All rights reserved.
!
!-------------------------------------------------------------------------------
module mod_er_uv

  use mod_util
  use mod_const
  use mod_er_system
  use mod_er_energy
  use mod_er_pme

  implicit none

  ! subroutines
  !
  public :: calc_er_uv_energy
  public :: get_er_npt_weight

  contains

!-------------------------------------------------------------------------------
    subroutine calc_er_uv_energy(energy, ljtable, solute, system, celllist, &
                                 pme, work, exclude_mol, uvengy, eself)
!-------------------------------------------------------------------------------
!     uvengy(imol) : pair energy between the solute and the imol-th molecule
!     eself        : self energy of the solute (interaction with its images)
!     For PME, prepare_er_pme_solvent must be called beforehand.
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_energy),   intent(in)    :: energy
      type(s_er_ljtable),  intent(in)    :: ljtable
      type(s_er_solute),   intent(in)    :: solute
      type(s_er_system),   intent(in)    :: system
      type(s_er_celllist), intent(in)    :: celllist
      type(s_er_pme),      intent(in)    :: pme
      type(s_er_pme_work), intent(inout) :: work
      integer,             intent(in)    :: exclude_mol
      real(8),             intent(out)   :: uvengy(:)
      real(8),             intent(out)   :: eself

      integer :: imol
      real(8) :: eself_recp


      ! LJ and real-space electrostatics
      !
      call calc_er_real_energy(energy, ljtable, solute, system, celllist, &
                               exclude_mol, uvengy)

      eself = 0.0d0
      if (energy%elec_type /= ElecTypePME) return

      ! reciprocal space
      !
      call calc_er_pme_solute(pme, solute, system%box, work, eself_recp)
      call calc_er_pme_pair  (pme, system, work, exclude_mol, uvengy)

      ! neutralizing background
      !
      do imol = 1, system%nmol
        uvengy(imol) = uvengy(imol)                                         &
                     + calc_er_residual(energy, solute%charge_total,        &
                                        system%mol_charge(imol),            &
                                        system%volume, .false.)
      end do

      ! self energy
      !
      eself = eself_recp                                                    &
            + calc_er_self_real(energy, solute, system%box)                 &
            + calc_er_residual(energy, solute%charge_total,                 &
                               solute%charge_total, system%volume, .true.)

    end subroutine calc_er_uv_energy

!-------------------------------------------------------------------------------
    function get_er_npt_weight(energy, volume, charge_total, kT) result(weight)
!-------------------------------------------------------------------------------
!     weight of the configuration in the NPT ensemble (volcorrect in ERmod)
!       V * exp(pi Q^2 / (2 alpha^2 V kT)) for PME, V for bare Coulomb
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_energy), intent(in) :: energy
      real(8),           intent(in) :: volume
      real(8),           intent(in) :: charge_total
      real(8),           intent(in) :: kT
      real(8)                       :: weight


      weight = volume
      if (energy%elec_type == ElecTypePME) then
        weight = weight * exp(Pi * charge_total ** 2 / energy%pme_alpha ** 2 &
                              / volume / 2.0d0 / kT)
      end if

    end function get_er_npt_weight

end module mod_er_uv
!-------------------------------------------------------------------------------
