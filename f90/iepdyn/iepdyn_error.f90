!=======================================================================
module mod_iepdyn_error
!=======================================================================
!
!  Error handling of IEPDYN
!
!    call error_stop('Routine', 'message' [, 'message 2'])
!
!  writes
!
!    Routine> Error.
!      message
!      message 2
!
!  and terminates with exit status 1 (stop 1), so that job scripts can
!  detect the failure.
!  str() converts a number to a string for building messages.
!
!=======================================================================
  use mod_const
  implicit none

  private
  public :: error_stop
  public :: str

  interface str
    module procedure str_int
    module procedure str_real
  end interface str

  contains

!-----------------------------------------------------------------------
    subroutine error_stop(where, msg1, msg2)
!-----------------------------------------------------------------------
      implicit none

      character(*),           intent(in) :: where
      character(*),           intent(in) :: msg1
      character(*), optional, intent(in) :: msg2


      write(iw,*)
      write(iw,'(a, "> Error.")') trim(where)
      write(iw,'(2x, a)') trim(msg1)
      if (present(msg2)) write(iw,'(2x, a)') trim(msg2)
      flush(iw)

      stop 1

    end subroutine error_stop
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    function str_int(i) result(s)
!-----------------------------------------------------------------------
      implicit none

      integer, intent(in)       :: i
      character(:), allocatable :: s

      character(len=32) :: buf


      write(buf,'(i0)') i
      s = trim(buf)

    end function str_int
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    function str_real(x) result(s)
!-----------------------------------------------------------------------
      implicit none

      real(8), intent(in)       :: x
      character(:), allocatable :: s

      character(len=32) :: buf


      write(buf,'(es12.4)') x
      s = trim(adjustl(buf))

    end function str_real
!-----------------------------------------------------------------------

end module mod_iepdyn_error
!=======================================================================
