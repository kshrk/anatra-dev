!=======================================================================
module mod_iepdyn_type
!=======================================================================
  use mod_const
  implicit none

  ! Constants
  !
  integer, parameter :: UseForAnyState    = -1

  ! Thresholds
  !
  !   OneEvent     : a count (h_jk, hit_count) above this is regarded as
  !                  at least one observed event
  !   GroupHit     : a trajectory group with hit_count above this
  !                  contributes to the weighted kernel of a boundary
  !   ZeroValue    : weights, counts and their sums below this are
  !                  regarded as zero (to avoid division by zero)
  !   TinyFunction : values of K, R, M below this are neglected in the
  !                  time-evolution solver
  !   MinfTol      : |M(inf)| below this is round-off (see calc_Mjk_from_Kijk)
  !
  real(8), parameter :: OneEvent     = 0.999d0
  real(8), parameter :: GroupHit     = 0.1d0
  real(8), parameter :: ZeroValue    = 1.0d-10
  real(8), parameter :: TinyFunction = 1.0d-10
  real(8), parameter :: MinfTol      = 1.0d-8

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

  ! Work space for K_ijk histograms
  !   K(:, ik) is the histogram of K_{is js ks} with ik = kmesh(is, js, ks)
  !   Only columns 1:nk are in use; K is extended on demand.
  !
  type :: s_fwrk
    integer :: nk        = 0
    integer :: nstep_tot = 0
    integer, allocatable :: kmesh(:, :, :)
    real(8), allocatable :: K(:, :)
    real(8), allocatable :: h(:, :)
  end type s_fwrk

  ! Steady-state properties (solve_steady_state)
  !
  type :: s_infprop
    real(8), allocatable :: prob(:)     ! populations
    real(8), allocatable :: fe(:)       ! free energies
    real(8), allocatable :: Sjk(:)      ! flux through each boundary
    integer, allocatable :: pair(:, :)  ! (from, to) of each component
    real(8), allocatable :: Qinf(:)
  end type s_infprop

  ! Time-integrated properties (solve_time_integral)
  !
  type :: s_pintprop
    real(8)              :: psum        ! sum of Pint over initial states
    real(8), allocatable :: Pint(:)
    integer, allocatable :: pair(:, :)
    real(8), allocatable :: Qint(:)
  end type s_pintprop

  ! Input files
  !
  type :: s_inpcond
    integer                             :: nfile
    integer                             :: nkhist
    integer                             :: nrhist
    character(len=MaxChar), allocatable :: histfiles(:) 
    integer,                allocatable :: unperturbed_ids(:)  ! (nfile) 0: not given
    integer,                allocatable :: use_for_Rij(:)      ! (nfile)
    integer,                allocatable :: rank_in_state(:)    ! (nfile) order among files
                                                               !   of the same unperturbed state
    integer,                allocatable :: nfile_each_state(:) ! (nstate)
    logical,                allocatable :: use_file(:)         ! (nfile) used in the analysis
                                                               !   (set by cumulative analysis)
  end type s_inpcond

  integer, parameter, private :: FwrkInitialColumns = 64

  ! Time integration on the grid t = it * dt_out (it = 0, ..., nt_range)
  ! (all integrals over time should use these routines)
  !
  interface time_integral
    module procedure time_integral_1d
    module procedure time_integral_2d
  end interface time_integral

  contains

!-----------------------------------------------------------------------
    subroutine init_fwrk(fwrk, nstate, nt_range)
!-----------------------------------------------------------------------
!
!  Allocate fwrk (only at the first call)
!
!-----------------------------------------------------------------------
      implicit none

      type(s_fwrk), intent(inout) :: fwrk
      integer,      intent(in)    :: nstate, nt_range


      if (allocated(fwrk%h)) return

      allocate(fwrk%h(nstate, nstate))
      allocate(fwrk%kmesh(nstate, nstate, nstate))
      allocate(fwrk%K(0:nt_range, FwrkInitialColumns))
      fwrk%h         = 0.0d0
      fwrk%kmesh     = 0
      fwrk%K         = 0.0d0
      fwrk%nk        = 0
      fwrk%nstep_tot = 0

    end subroutine init_fwrk
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine clear_fwrk_K(fwrk)
!-----------------------------------------------------------------------
!
!  Zero the K histograms in use (registered (i, j, k) are kept)
!
!-----------------------------------------------------------------------
      implicit none

      type(s_fwrk), intent(inout) :: fwrk


      if (fwrk%nk > 0) fwrk%K(:, 1:fwrk%nk) = 0.0d0

    end subroutine clear_fwrk_K
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    function new_fwrk_column(fwrk)
!-----------------------------------------------------------------------
!
!  Append a zero column to fwrk%K and return its index
!  (the array is doubled when full)
!
!-----------------------------------------------------------------------
      implicit none

      integer                     :: new_fwrk_column
      type(s_fwrk), intent(inout) :: fwrk

      ! Local
      !
      integer              :: ncol
      real(8), allocatable :: wrk(:, :)


      ncol = size(fwrk%K, 2)
      if (fwrk%nk >= ncol) then
        allocate(wrk(lbound(fwrk%K, 1):ubound(fwrk%K, 1), 2 * ncol))
        wrk(:, 1:ncol)  = fwrk%K
        wrk(:, ncol+1:) = 0.0d0
        call move_alloc(wrk, fwrk%K)
      end if

      fwrk%nk         = fwrk%nk + 1
      new_fwrk_column = fwrk%nk

    end function new_fwrk_column
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    pure function time_integral_1d(y, dt) result(val)
!-----------------------------------------------------------------------
!
!  int_0^T y(t) dt  (rectangle rule over all grid points)
!
!-----------------------------------------------------------------------
      implicit none

      real(8), intent(in) :: y(:)
      real(8), intent(in) :: dt
      real(8)             :: val


      val = sum(y) * dt

    end function time_integral_1d
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    pure function time_integral_2d(y, dt) result(val)
!-----------------------------------------------------------------------
!
!  sum over the 2nd index of int_0^T y(t, :) dt
!
!-----------------------------------------------------------------------
      implicit none

      real(8), intent(in) :: y(:, :)
      real(8), intent(in) :: dt
      real(8)             :: val


      val = sum(y) * dt

    end function time_integral_2d
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    pure subroutine running_time_integral(y, dt, yint)
!-----------------------------------------------------------------------
!
!  yint(it) = int_0^{t_it} y(t) dt = sum_{jt < it} y(jt) * dt
!
!-----------------------------------------------------------------------
      implicit none

      real(8), intent(in)  :: y(0:)
      real(8), intent(in)  :: dt
      real(8), intent(out) :: yint(0:)

      ! Dummy
      !
      integer :: it


      yint(0) = 0.0d0
      do it = 1, ubound(yint, 1)
        yint(it) = yint(it - 1) + y(it - 1) * dt
      end do

    end subroutine running_time_integral
!-----------------------------------------------------------------------

end module mod_iepdyn_type
!=======================================================================
