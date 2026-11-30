!=======================================================================
module mod_setup
!=======================================================================
  use mod_util
  use mod_const
  use mod_traj
  implicit none

  ! subroutines
  !
  public :: setup

  contains
!-----------------------------------------------------------------------
    subroutine setup(trajopt, traj)
!-----------------------------------------------------------------------
!     traj(1)   : solute (atoms in the solute trajectory)
!     traj(2:)  : solvent species (atoms in the reference trajectory)
!-----------------------------------------------------------------------
      implicit none

      type(s_trajopt),           intent(in)  :: trajopt
      type(s_traj), allocatable, intent(out) :: traj(:)

      integer :: itraj


      allocate(traj(trajopt%nmolinfo))

      do itraj = 1, trajopt%nmolinfo
        call setup_traj_from_args(trajopt, 1, traj(itraj), trajid = itraj)
      end do

    end subroutine setup
!-----------------------------------------------------------------------

end module mod_setup
!=======================================================================
