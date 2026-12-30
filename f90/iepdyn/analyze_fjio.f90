!=======================================================================
module mod_analyze_fjio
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

!-------------------------------------------------------------------------------
!
!  Binary I/O of trajectory-group kernels (fj)
!
!  Instead of keeping fj(1:nstate) in memory, the kernels of each
!  trajectory group are written to
!
!      <fhead>.fj.<istate (i4.4)>.bin
!
!  and read back one at a time when needed.
!  Only the quantities used after calc_biased_kernels are stored:
!      nstep_tot, hit_count(-nb:nb), and the non-zero slices K(:, is2, jb).
!
!  File layout (stream, unformatted)
!      integer : magic (= FjMagic), version
!      integer : nt_range, nstate, nboundary, nstep_tot
!      real(8) : hit_count(-nboundary:nboundary)
!      integer : npair
!      npair x { integer : is2, jb ; real(8) : K(0:nt_range, is2, jb) }
!
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
    subroutine get_fj_fname(output, istate, fname)
!-------------------------------------------------------------------------------
      implicit none

      type(s_output),         intent(in)  :: output
      integer,                intent(in)  :: istate
      character(len=MaxChar), intent(out) :: fname

      write(fname,'(a,".fj.",i4.4,".bin")') trim(output%fhead), istate

    end subroutine get_fj_fname
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
    subroutine write_fj_bin(output, option, b, istate, fw)
!-------------------------------------------------------------------------------
      implicit none

      type(s_output),   intent(in) :: output
      type(s_option),   intent(in) :: option
      type(s_boundary), intent(in) :: b
      integer,          intent(in) :: istate
      type(s_func),     intent(in) :: fw

      integer, parameter :: FjMagic = 20261128, FjVersion = 1

      character(len=MaxChar) :: fname
      integer :: iu, ios, nt_range, nstate, nboundary
      integer :: is2, jb, npair


      nt_range  = option%nt_range
      nstate    = option%nstate
      nboundary = b%nboundary

      ! Count non-zero slices
      !
      npair = 0
      do jb = -nboundary, nboundary
        if (jb == 0) cycle
        do is2 = 1, nstate
          if (any(fw%K(:, is2, jb) /= 0.0d0)) npair = npair + 1
        end do
      end do

      call get_fj_fname(output, istate, fname)
      open(newunit = iu, file = trim(fname), access = 'stream', &
           form = 'unformatted', status = 'replace', action = 'write', iostat = ios)
      if (ios /= 0) then
        call error_stop('Write_Fj_Bin', 'Cannot open '//trim(fname))
      end if

      write(iu) FjMagic, FjVersion
      write(iu) nt_range, nstate, nboundary, fw%nstep_tot
      write(iu) fw%hit_count(-nboundary:nboundary)
      write(iu) npair
      do jb = -nboundary, nboundary
        if (jb == 0) cycle
        do is2 = 1, nstate
          if (any(fw%K(:, is2, jb) /= 0.0d0)) then
            write(iu) is2, jb
            write(iu) fw%K(0:nt_range, is2, jb)
          end if
        end do
      end do

      close(iu)

    end subroutine write_fj_bin
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
    subroutine read_fj_bin(output, option, b, istate, fw, found)
!-------------------------------------------------------------------------------
!
!  fw%K, fw%hit_count, fw%nstep_tot are (re)set.
!  If the file does not exist, fw is set to zero and found = .false.
!
      implicit none

      type(s_output),    intent(in)    :: output
      type(s_option),    intent(in)    :: option
      type(s_boundary),  intent(in)    :: b
      integer,           intent(in)    :: istate
      type(s_func),      intent(inout) :: fw
      logical, optional, intent(out)   :: found

      integer, parameter :: FjMagic = 20261128, FjVersion = 1

      character(len=MaxChar) :: fname
      integer :: iu, ios, nt_range, nstate, nboundary
      integer :: magic, version, nt_f, ns_f, nb_f
      integer :: ipair, npair, is2, jb
      logical :: ex


      nt_range  = option%nt_range
      nstate    = option%nstate
      nboundary = b%nboundary

      if (.not. allocated(fw%K)) then
        allocate(fw%K(0:nt_range, nstate, -nboundary:nboundary))
      end if
      if (.not. allocated(fw%hit_count)) then
        allocate(fw%hit_count(-nboundary:nboundary))
      end if
      fw%K         = 0.0d0
      fw%hit_count = 0.0d0
      fw%nstep_tot = 0

      call get_fj_fname(output, istate, fname)
      inquire(file = trim(fname), exist = ex)
      if (present(found)) found = ex
      if (.not. ex) return

      open(newunit = iu, file = trim(fname), access = 'stream', &
           form = 'unformatted', status = 'old', action = 'read', iostat = ios)
      if (ios /= 0) then
        call error_stop('Read_Fj_Bin', 'Cannot open '//trim(fname))
      end if

      read(iu) magic, version
      if (magic /= FjMagic .or. version /= FjVersion) then
        call error_stop('Read_Fj_Bin', 'Unknown file format: '//trim(fname))
      end if

      read(iu) nt_f, ns_f, nb_f, fw%nstep_tot
      if (nt_f /= nt_range .or. ns_f /= nstate .or. nb_f /= nboundary) then
        call error_stop('Read_Fj_Bin', 'Size mismatch in '//trim(fname),        &
          'nt_range, nstate, nboundary : file = '                                &
          //str(nt_f)//', '//str(ns_f)//', '//str(nb_f)//'; current = '          &
          //str(nt_range)//', '//str(nstate)//', '//str(nboundary))
      end if

      read(iu) fw%hit_count(-nboundary:nboundary)
      read(iu) npair
      do ipair = 1, npair
        read(iu) is2, jb
        read(iu) fw%K(0:nt_range, is2, jb)
      end do

      close(iu)

    end subroutine read_fj_bin
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
    subroutine delete_fj_bin(output, option)
!-------------------------------------------------------------------------------
      implicit none

      type(s_output), intent(in) :: output
      type(s_option), intent(in) :: option

      character(len=MaxChar) :: fname
      integer :: iu, ios, istate
      logical :: ex


      do istate = 1, option%nstate
        call get_fj_fname(output, istate, fname)
        inquire(file = trim(fname), exist = ex)
        if (.not. ex) cycle
        open(newunit = iu, file = trim(fname), status = 'old', iostat = ios)
        if (ios == 0) close(iu, status = 'delete')
      end do

    end subroutine delete_fj_bin
!-------------------------------------------------------------------------------

end module mod_analyze_fjio
!=======================================================================
