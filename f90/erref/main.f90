!=======================================================================
program main
!=======================================================================
!
!  erref : energy distribution functions of the inserted solute in the
!          reference solvent system for the energy-representation (ER)
!          method (counterpart of the refs calculation of erdst in ERmod)
!
!=======================================================================
  use mod_util
  use mod_const
  use mod_input
  use mod_traj
  use mod_er_mesh
  use mod_er_energy
  use mod_ctrl
  use mod_setup
  use mod_analyze

  implicit none

  type(s_input)             :: input
  type(s_option)            :: option
  type(s_binding)           :: binding
  type(s_er_energy)         :: energy
  type(s_er_hist)           :: hist
  type(s_trajopt)           :: trajopt
  type(s_traj), allocatable :: traj(:)


  call show_title
  call read_ctrl(input, option, binding, energy, hist, trajopt)
  call setup(trajopt, traj)
  call analyze(input, trajopt, option, binding, energy, hist, traj)
  call termination("erref")

end program main
!=======================================================================

!-----------------------------------------------------------------------
subroutine show_title
!-----------------------------------------------------------------------
  implicit none

  write(6,'("==================================================")')
  write(6,*)
  write(6,'("     Energy Representation: Reference System")')
  write(6,*)
  write(6,'("==================================================")')

end subroutine show_title
!-----------------------------------------------------------------------
