!=======================================================================
module mod_analyze_mij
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
    subroutine calc_Mjk_from_Kijk(option, b, f)
!-----------------------------------------------------------------------
!
!  M_jk(t): probability of staying in j (entered from k) until t
!
!    M(t_n) = sum_{m >= n} Ktot(t_m) dt + M(inf),
!    M(inf) = 1 - sum_m Ktot(t_m) dt,     Ktot = sum_i K_ijk
!
!  This equals 1 - sum_{m < n} Ktot(t_m) dt, but the tail sum of
!  non-negative K avoids the cancellation in 1 - (almost 1) and keeps
!  M >= 0. Only M(inf) is computed by subtraction: |M(inf)| < MinfTol
!  is regarded as round-off and set to zero, and a larger negative
!  value (more exits than entries) is reported.
!
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in)    :: option
      type(s_boundary), intent(in)    :: b
      type(s_func),     intent(inout) :: f 

      ! Parameters
      !
      ! Tolerance for M(inf): above round-off of histogram files written
      ! in the old f20.10 format (~1e-11), below the smallest real
      ! mismatch of counts (1/h, h: # of entries)
      !
      real(8), parameter :: MinfTol = 1.0d-8

      ! Local
      !
      integer :: nstate, nt_range, nboundary
      real(8) :: dt, Minf, tail

      ! Dummy 
      !
      integer :: istep, js, is1, is2, ib

      ! Arrays
      !
      real(8), allocatable :: ktot(:)


      nstate    = option%nstate
      nboundary = b%nboundary 
      nt_range  = option%nt_range
      dt        = option%dt_out

      if (.not. allocated(f%M)) then
        allocate(f%M(0:nt_range, -nboundary:nboundary))
      end if
      f%M = 1.0d0 

      allocate(ktot(0:nt_range))

      do ib = -nboundary, nboundary
        if (ib == 0) cycle

        is1 = b%b2p(1, ib)
        is2 = b%b2p(2, ib)

        ! Total exit rate from is2 entered through ib
        !
        ktot = 0.0d0
        do js = 1, nstate
          if (.not. b%is_connected(js, is2)) cycle
          ktot(:) = ktot(:) + f%K(:, js, ib)
        end do

        ! Probability of never leaving
        !
        Minf = 1.0d0 - time_integral(ktot, dt)
        if (Minf < - MinfTol) then
          write(iw,'("Calc_Mjk_from_Kijk> Warning.")')
          write(iw,'("Integral of K exceeds 1 at boundary ", i0, " <- ", i0, &
                     &" (M(inf) = ", es12.4, ")")') is2, is1, Minf
        end if
        if (abs(Minf) < MinfTol) Minf = 0.0d0

        ! Tail sum
        !
        tail = 0.0d0
        do istep = nt_range, 0, -1
          tail           = tail + ktot(istep) * dt
          f%M(istep, ib) = tail + Minf
        end do

      end do

      deallocate(ktot)

    end subroutine calc_Mjk_from_Kijk
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine write_Mjk(output, option, b, f)
!-----------------------------------------------------------------------
      implicit none

      type(s_output),   intent(in)    :: output
      type(s_option),   intent(in)    :: option
      type(s_boundary), intent(in)    :: b
      type(s_func),     intent(inout) :: f

      ! I/O
      !
      integer :: io

      ! Local
      !
      integer                :: nstate, nt_range, nboundary
      character(len=MaxChar) :: fname

      ! Dummy
      !
      integer :: is1, is2, ib, id, istep


      if (option%output_level < OutputIEFunc) return

      ! Setup
      !
      nstate    = option%nstate
      nt_range  = option%nt_range
      nboundary = b%nboundary

      write(fname, '(a,".Mij")') trim(output%fhead)
      call open_file(fname, io)
      write(io,'("# ib")')

      id = 1
      do ib = -nboundary, nboundary
        if (ib == 0) then
          cycle
        end if
        is1 = b%b2p(1, ib)
        is2 = b%b2p(2, ib)

        write(io,'("# Col. ", i0, " Mij : ", i0, " <= ", i0, " < ", i0)') id + 1, is2, is2, is1
        id = id + 1 

      end do

      do istep = 0, nt_range
        write(io,'(f20.10)', advance = 'no') option%dt_out * istep
        do ib = -nboundary, nboundary
          if (ib == 0) then
            cycle
          end if
          write(io,'(e15.7,2x)', advance = 'no') f%M(istep, ib)
        end do
        write(io,*)
      end do

      close(io) 

    end subroutine write_Mjk
!-----------------------------------------------------------------------

end module mod_analyze_mij
!=======================================================================
