!=======================================================================
module mod_analyze_alias
!=======================================================================
!
!  Aliased states (alias_state_ids)
!
!  For each B in alias_state_ids, a new state X (= nstate + ialias) is
!  added as a copy of B:
!   - every transition into B (K_{B j k}, R_{B j}) is redirected to X,
!     so B is never re-entered and works as a source state
!     (use it as an initial state),
!   - X is an absorbing (product) state; the flux into X is the flux
!     of returning to B (e.g. for the h function of the Noyes theory),
!   - transitions out of B (K_{i j B}, R_{i B}) are kept.
!
!-----------------------------------------------------------------------
  use mod_util
  use mod_const
  use mod_input
  use mod_output
  use mod_ctrl
  use mod_iepdyn_type
  use mod_analyze_boundary
  use mod_analyze_rij
  use mod_analyze_kijk
  use mod_analyze_mij
  use mod_analyze_p0
  implicit none

  contains

!-----------------------------------------------------------------------
    subroutine add_aliased_states(option, b, f, fwrk)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(inout) :: option
      type(s_boundary), intent(inout) :: b
      type(s_func),     intent(inout) :: f
      type(s_fwrk),     intent(inout) :: fwrk

      ! Local
      !
      integer :: nstate_old, nstate, nalias, nt_range
      integer :: ialias, is_b, is_x

      ! Dummy
      !
      integer :: j, k

      ! Arrays
      !
      logical, allocatable :: conn_old(:, :)
      real(8), allocatable :: h_old(:, :), R_old(:, :, :)
      integer, allocatable :: kmesh_old(:, :, :)


      nstate_old = option%nstate
      nalias     = option%nalias
      nstate     = nstate_old + nalias
      nt_range   = option%nt_range

      write(iw,*)
      write(iw,'("Add_Aliased_States> ", i0, " state(s) added")') nalias
      do ialias = 1, nalias
        write(iw,'("  state ", i0, " : alias of state ", i0, " (absorbing)")') &
          nstate_old + ialias, option%alias_state_ids(ialias)
      end do

      ! Extend arrays (new entries are zero)
      !
      call move_alloc(b%is_connected, conn_old)
      call move_alloc(fwrk%h,         h_old)
      call move_alloc(fwrk%kmesh,     kmesh_old)
      call move_alloc(f%R,            R_old)

      allocate(b%is_connected(nstate, nstate))
      allocate(fwrk%h(nstate, nstate))
      allocate(fwrk%kmesh(nstate, nstate, nstate))
      allocate(f%R(0:nt_range, nstate, nstate))

      b%is_connected = .false.
      fwrk%h         = 0.0d0
      fwrk%kmesh     = 0
      f%R            = 0.0d0

      b%is_connected(1:nstate_old, 1:nstate_old)              = conn_old
      fwrk%h        (1:nstate_old, 1:nstate_old)              = h_old
      fwrk%kmesh    (1:nstate_old, 1:nstate_old, 1:nstate_old) = kmesh_old
      f%R           (:, 1:nstate_old, 1:nstate_old)           = R_old

      do ialias = 1, nalias

        is_b = option%alias_state_ids(ialias)
        is_x = nstate_old + ialias

        ! X is connected to the neighbors of B (not to B)
        !
        do k = 1, nstate_old
          if (k == is_b) cycle
          b%is_connected(is_x, k) = conn_old(is_b, k)
          b%is_connected(k, is_x) = conn_old(k, is_b)
        end do

        ! Entries into B (from k) are moved to X
        !
        do k = 1, nstate_old
          if (k == is_b) cycle
          fwrk%h(is_x, k) = h_old(is_b, k)
          fwrk%h(is_b, k) = 0.0d0
        end do

        ! K_{B j k} -> K_{X j k}   (leaving j to B)
        !
        do j = 1, nstate_old
          if (j == is_b) cycle
          do k = 1, nstate_old
            fwrk%kmesh(is_x, j, k) = kmesh_old(is_b, j, k)
            fwrk%kmesh(is_b, j, k) = 0
          end do
        end do

        ! R_{B j} -> R_{X j}   (leaving initial state j to B)
        !
        do j = 1, nstate_old
          if (j == is_b) cycle
          f%R(:, is_x, j) = R_old(:, is_b, j)
          f%R(:, is_b, j) = 0.0d0
        end do

        ! X is absorbing
        !
        option%nproduct                           = option%nproduct + 1
        option%product_state_ids(option%nproduct) = is_x
        option%is_product(is_x)                   = .true.

      end do
      option%use_product_state = option%nproduct > 0

      ! Arrays of option sized by the number of states
      !
      call extend_real   (option%state_weight,        nstate, 0.0d0)
      call extend_real   (option%state_weight_unnorm, nstate, 0.0d0)
      call extend_logical(option%is_errex,            nstate, .false.)

      ! Update the number of states and the boundaries
      !
      option%nstate = nstate
      call define_boundary(option, b)

      ! Rebuild K, M, and hit_count
      !
      deallocate(f%K, f%M, f%hit_count)
      call convert_Kijk_arrays(option, b, fwrk, f)
      call normalize_Kijk     (option, b, f, verbose = .false.)
      call calc_Mjk_from_Kijk (option, b, f)

      ! Rebuild running integral of R and P0
      !
      deallocate(f%Rint, f%P0)
      allocate(f%Rint(0:nt_range, nstate, nstate))
      allocate(f%P0  (0:nt_range, nstate))
      call running_integral_Rij(option, f)
      call calc_P0_from_Rij    (option, b, f)

    end subroutine add_aliased_states
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine extend_real(a, n, val)
!-----------------------------------------------------------------------
      implicit none

      real(8), allocatable, intent(inout) :: a(:)
      integer,              intent(in)    :: n
      real(8),              intent(in)    :: val

      real(8), allocatable :: wrk(:)


      allocate(wrk(n))
      wrk            = val
      wrk(1:size(a)) = a
      call move_alloc(wrk, a)

    end subroutine extend_real
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine extend_logical(a, n, val)
!-----------------------------------------------------------------------
      implicit none

      logical, allocatable, intent(inout) :: a(:)
      integer,              intent(in)    :: n
      logical,              intent(in)    :: val

      logical, allocatable :: wrk(:)


      allocate(wrk(n))
      wrk            = val
      wrk(1:size(a)) = a
      call move_alloc(wrk, a)

    end subroutine extend_logical
!-----------------------------------------------------------------------

end module mod_analyze_alias
!=======================================================================
