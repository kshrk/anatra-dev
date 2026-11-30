!=======================================================================
program main
!=======================================================================
!
!  ersoln : energy distribution functions of the solute in the solution
!           system for the energy-representation (ER) method
!           (counterpart of the soln calculation of erdst in ERmod)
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
  type(s_er_energy)         :: energy
  type(s_er_hist)           :: hist
  type(s_trajopt)           :: trajopt
  type(s_traj), allocatable :: traj(:)


  call show_title
  call read_ctrl(input, option, energy, hist, trajopt)
  call setup(trajopt, traj)
  call analyze(input, trajopt, option, energy, hist, traj)
  call termination("ersoln")

end program main
!=======================================================================

!-----------------------------------------------------------------------
subroutine show_title
!-----------------------------------------------------------------------
  implicit none

  write(6,'("==================================================")')
  write(6,*)
  write(6,'("     Energy Representation: Solution System")')
  write(6,*)
  write(6,'("==================================================")')

end subroutine show_title
!-----------------------------------------------------------------------
