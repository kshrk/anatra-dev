!=======================================================================
module mod_analyze_smooth
!=======================================================================
  use mod_util
  use mod_const
  use mod_iepdyn_error
  use mod_input
  use mod_output
  use mod_ctrl
  use mod_iepdyn_type
  implicit none

  contains

!-----------------------------------------------------------------------
    subroutine smooth_RK(option, b, f)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in)    :: option
      type(s_boundary), intent(in)    :: b
      type(s_func),     intent(inout) :: f

      ! Local
      !
      integer :: nt_range, nstate, nboundary
      real(8) :: dt

      ! Dummy
      !
      integer :: is, js, is1, is2, ib, jb, inflx
      real(8) :: rsum, ksum

      ! Arrays
      !
      real(8), allocatable :: wrk(:) 


      ! Setup
      !
      nstate    = option%nstate
      nt_range  = option%nt_range
      nstate    = option%nstate
      dt        = option%dt_out
      nboundary = b%nboundary

      if (.not. allocated(wrk)) then
        allocate(wrk(0:nt_range))
      end if

      ! Rij
      !
      do js = 1, nstate
        do is = 1, nstate
          rsum = sum(f%R(:, is, js))
          if (rsum < ZeroValue) cycle
          call smooth_histogram(nt_range + 1,   &
                                f%R(0, is, js), &
                                wrk(0),         &
                                option%smooth_order)
          f%R(0:nt_range, is, js) = wrk(0:nt_range)
        end do
      end do

      ! Kijk
      !
      do ib = -nboundary, nboundary
        if (ib == 0) cycle
        is1 = b%b2p(1, ib)
        is2 = b%b2p(2, ib)
        do inflx = 1, b%n_influx_boundary(is1)
          jb    = b%influx_boundary(inflx, is1)
          js    = b%b2p(1, jb)
          ksum  = sum(f%K(:, is2, jb))
          if (ksum < ZeroValue) cycle
          call smooth_histogram(nt_range + 1,    &
                                f%K(0, is2, jb), &
                                wrk(0),          &
                                option%smooth_order)
          f%K(0:nt_range, is2, jb) = wrk(0:nt_range)
        end do 
      end do 

    end subroutine smooth_RK 
!-----------------------------------------------------------------------

subroutine smooth_histogram(n, x, y, nk)

    implicit none

    integer, intent(in) :: n
    integer, intent(in) :: nk          ! odd kernel size (3,5,7,...)

    real(8), intent(in)  :: x(n)
    real(8), intent(out) :: y(n)

    integer :: i, j
    integer :: idx
    integer :: m

    real(8), allocatable :: kernel(:)

    real(8) :: value
    real(8) :: sumw
    real(8) :: orig_int
    real(8) :: smooth_int
    real(8) :: scale

    !--------------------------------------------------
    ! Check kernel size
    !--------------------------------------------------

    if (mod(nk,2) == 0 .or. nk < 3) then
        call error_stop('Smooth_Histogram', 'smooth_order must be an odd integer >= 3.')
    endif

    m = nk/2

    allocate(kernel(nk))

    !--------------------------------------------------
    ! Generate Gaussian-approximation kernel
    ! using binomial coefficients
    !--------------------------------------------------

    kernel(1) = 1.d0

    do i = 2, nk
        kernel(i) = kernel(i-1) * dble(nk-i+1) / dble(i-1)
    enddo

    kernel = kernel / sum(kernel)

    !--------------------------------------------------
    ! Original rectangular integral
    !--------------------------------------------------

    orig_int = sum(x)

    !--------------------------------------------------
    ! Convolution
    !--------------------------------------------------

    do i = 1, n

        value = 0.d0
        sumw  = 0.d0

        do j = -m, m

            idx = i + j

            if (idx >= 1 .and. idx <= n) then
                value = value + kernel(j+m+1) * x(idx)
                sumw  = sumw  + kernel(j+m+1)
            endif

        enddo

        y(i) = value / sumw

    enddo

    !--------------------------------------------------
    ! Preserve rectangular integral
    !--------------------------------------------------

    smooth_int = sum(y)

    if (abs(smooth_int) > tiny(smooth_int)) then
        scale = orig_int / smooth_int
        y = y * scale
    endif

    deallocate(kernel)

end subroutine smooth_histogram

!!-----------------------------------------------------------------------

end module mod_analyze_smooth
!=======================================================================
