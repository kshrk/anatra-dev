!=======================================================================
program main
!=======================================================================
!
!  erslv : solvation free energy from the energy distribution functions
!          in the solution and reference systems (counterpart of slvfe
!          in ERmod; 'merge' mode)
!
!=======================================================================
  use mod_util
  use mod_const
  use mod_ctrl
  use mod_analyze

  implicit none

  type(s_fe_input) :: input
  type(s_option)   :: option


  call show_title
  call read_ctrl(input, option)
  call analyze(input, option)
  call termination("erslv")

end program main
!=======================================================================

!-----------------------------------------------------------------------
subroutine show_title
!-----------------------------------------------------------------------
  implicit none

  write(6,'("==================================================")')
  write(6,*)
  write(6,'("     Energy Representation: Solvation Free Energy")')
  write(6,*)
  write(6,'("==================================================")')

end subroutine show_title
!-----------------------------------------------------------------------
