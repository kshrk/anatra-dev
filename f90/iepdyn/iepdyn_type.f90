!=======================================================================
module mod_iepdyn_type
!=======================================================================
  use mod_const
  implicit none

  ! Constants
  !
  integer, parameter :: UseForAnyState    = -1
  integer, parameter :: UseForInsideState = -2 

  ! Type of the linear problem solved in reacdyn_pint
  !
  integer, parameter :: SolveNone   = 0
  integer, parameter :: SolveSteady = 1  ! steady state (equilibrium weights)
  integer, parameter :: SolvePint   = 2  ! time-integrated populations

  ! Structures
  !
  type :: s_state
    integer :: nmol
    integer :: nstep
    integer :: unperturbed_id = -1
    integer :: use_for_Rij    = -1 
    integer, allocatable :: data(:, :) ! (nstep, nmol)
  end type s_state

  type :: s_boundary
    integer :: nboundary
    logical, allocatable :: is_connected(:, :)
    integer, allocatable :: p2b(:, :)  ! pair        => boundary id
    integer, allocatable :: b2p(:, :)  ! boundary id => pair
    integer, allocatable :: n_influx_boundary(:)
    integer, allocatable :: influx_boundary(:, :)
    logical, allocatable :: conv_direc(:)

    logical, allocatable :: is_cQij(:)
    real(8), allocatable :: cQij(:)
  end type s_boundary

  type :: s_func
    integer              :: nstep_tot
    real(8), allocatable :: K(:, :, :)
    real(8), allocatable :: M(:, :)
    real(8), allocatable :: P0(:, :)
    real(8), allocatable :: R(:, :, :), Rint(:, :, :)
    real(8), allocatable :: hit_count(:) 
  end type s_func

  type :: s_fwrk
    integer :: nkmax     = 50000
    integer :: nk        = 0
    integer :: nstep_tot = 0
    integer, allocatable :: kmesh(:, :, :)
    real(8), allocatable :: K(:, :)
    real(8), allocatable :: h(:, :)
  end type s_fwrk

  type :: s_infprop
    real(8), allocatable :: prob(:)
    real(8), allocatable :: fe(:)
    real(8), allocatable :: fe_pair(:, :)
    real(8), allocatable :: Sjk(:)
  end type s_infprop

  type :: s_inpcond
    integer                             :: nfile
    integer                             :: nkhist
    integer                             :: nrhist
    character(len=MaxChar), allocatable :: histfiles(:) 
    integer,                allocatable :: unperturbed_ids(:)
    integer,                allocatable :: use_for_Rij(:)
    integer,                allocatable :: nfile_each_state(:)
    integer,                allocatable :: nlen_each_traj(:)
    integer,                allocatable :: ista(:)
    integer,                allocatable :: iend(:)
  end type s_inpcond

end module mod_iepdyn_type
!=======================================================================
