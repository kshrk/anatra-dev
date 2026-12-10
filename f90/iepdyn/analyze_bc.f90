!=======================================================================
module mod_analyze_bc
!=======================================================================
  use mod_util
  use mod_const
  use mod_input
  use mod_output
  use mod_ctrl
  use mod_iepdyn_type
  implicit none

  contains

!-----------------------------------------------------------------------
    subroutine set_reflection(option, b, f)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in)    :: option
      type(s_boundary), intent(inout) :: b
      type(s_func),     intent(inout) :: f

      ! Local
      !
      integer                :: nstate, nt_range, nt_extend, nboundary
      real(8)                :: dt

      ! Dummy
      !
      integer :: is, js, ib, iref


      if (.not. option%use_reflection_state) return

      ! Setup
      !
      nstate    = option%nstate
      nt_range  = option%nt_range
      nt_extend = option%nt_extend
      dt        = option%dt_out
      nboundary = b%nboundary

      if (.not. allocated(b%conv_direc)) then
        allocate(b%conv_direc(-nboundary:nboundary))
      end if
      b%conv_direc = .false.

      do iref = 1, option%nreflect
        is = option%reflection_state_ids(iref)
        do js = 1, nstate
          ib = b%p2b(is, js)
          if (ib == 0) cycle

          ! Erase transitions from reflection state
          !
          f%K(:, :, ib) = 0.0d0
          f%M(:, ib)    = 0.0d0

          ! Invert directions
          !
          b%conv_direc(ib) = .true.

        end do
        
      end do
      
    end subroutine set_reflection 
!-----------------------------------------------------------------------
!
!-----------------------------------------------------------------------
    subroutine set_product(option, b, f)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in)    :: option
      type(s_boundary), intent(inout) :: b
      type(s_func),     intent(inout) :: f

      ! Local
      !
      integer                :: nstate, nt_range, nt_extend, nboundary
      real(8)                :: dt

      ! Dummy
      !
      integer :: is, js, ib, iprod


      if (.not. option%use_product_state) return

      ! Setup
      !
      nstate    = option%nstate
      nt_range  = option%nt_range
      nt_extend = option%nt_extend
      dt        = option%dt_out
      nboundary = b%nboundary

      do iprod = 1, option%nproduct
        is = option%product_state_ids(iprod)

        do js = 1, nstate

          ib = b%p2b(is, js)

          if (ib == 0) cycle

          ! Erase transitions from reflection product i 
          ! (X<---i<---j, X<---j<---i)
          !
          f%K(:, :, ib)  = 0.0d0
          f%M(:, ib)     = 1.0d0
          f%K(:, :, -ib) = 0.0d0
          f%M(:, -ib)    = 0.0d0

        end do
        
      end do

    end subroutine set_product 
!-----------------------------------------------------------------------

end module mod_analyze_bc
!=======================================================================
