!=======================================================================
module mod_input
!=======================================================================
  use mod_util
  use mod_const

  implicit none

  ! parameters
  !
  ! The file names given directly in &input_param (ftraj, fcv, ...) are
  ! read into work arrays of this size. For more files, use the list files
  ! (flist_traj, flist_cv, ...), which have no limit.
  !
  integer, parameter :: MaxNamelistFile = 1000   ! max. files in namelist
  integer, parameter :: NamelistFileLen = 512    ! max. length of the names

  ! structures
  !
  type :: s_input

    integer                :: ntraj
    character(len=MaxChar), allocatable :: ftraj(:)
    character(len=MaxChar) :: flist_traj

    integer                :: ncv
    character(len=MaxChar), allocatable :: fcv(:)
    character(len=MaxChar) :: flist_cv

    integer                :: nweight
    character(len=MaxChar), allocatable :: fweight(:)
    character(len=MaxChar) :: flist_weight

    integer                :: nprog
    character(len=MaxChar), allocatable :: fprog(:)
    character(len=MaxChar) :: flist_prog

    integer                :: nprof
    character(len=MaxChar), allocatable :: fprof(:)
    character(len=MaxChar) :: flist_prof

    integer                :: nkhist
    character(len=MaxChar), allocatable :: fkhist(:)
    character(len=MaxChar) :: flist_khist

    integer                :: nrhist
    character(len=MaxChar), allocatable :: frhist(:)
    character(len=MaxChar) :: flist_rhist

    character(len=MaxChar) :: fdx
    character(len=MaxChar) :: fxyz

    character(len=MaxChar) :: fanaparm, fanaparm2
    character(len=MaxChar) :: fprmtop,  fprmtop2

    character(len=MaxChar) :: f_unperturbed_id  ! IEPDYN: unperturbed-state id of each file
    character(len=MaxChar) :: f_cQij            ! IEPDYN: constant Qij

  end type s_input

  ! subroutines
  !
  public  :: read_ctrl_input
  private :: setup_filelist

  contains
!-----------------------------------------------------------------------
    subroutine read_ctrl_input(iunit, input, myrank)
!-----------------------------------------------------------------------
      implicit none

      integer,           intent(in)  :: iunit
      type(s_input),     intent(out) :: input
      integer, optional, intent(in)  :: myrank

      ! Local
      !
      ! (one extra element to detect more than MaxNamelistFile files)
      !
      character(len=NamelistFileLen) :: ftraj  (MaxNamelistFile + 1)
      character(len=MaxChar)         :: flist_traj   = ''

      character(len=NamelistFileLen) :: fcv    (MaxNamelistFile + 1)
      character(len=MaxChar)         :: flist_cv     = ''

      character(len=NamelistFileLen) :: fweight(MaxNamelistFile + 1)
      character(len=MaxChar)         :: flist_weight = ''

      character(len=NamelistFileLen) :: fprog  (MaxNamelistFile + 1)
      character(len=MaxChar)         :: flist_prog   = ''

      character(len=NamelistFileLen) :: fprof  (MaxNamelistFile + 1)
      character(len=MaxChar)         :: flist_prof   = ''

      character(len=NamelistFileLen) :: fkhist (MaxNamelistFile + 1)
      character(len=MaxChar)         :: flist_khist  = ''

      character(len=NamelistFileLen) :: frhist (MaxNamelistFile + 1)
      character(len=MaxChar)         :: flist_rhist  = ''


      character(len=MaxChar) :: fdx                = ''
      character(len=MaxChar) :: fxyz               = ''

      character(len=MaxChar) :: fanaparm           = ''
      character(len=MaxChar) :: fanaparm2          = ''

      character(len=MaxChar) :: fprmtop            = ''
      character(len=MaxChar) :: fprmtop2           = ''

      character(len=MaxChar) :: f_unperturbed_id   = ''
      character(len=MaxChar) :: f_cQij             = ''

      integer :: irank

      ! I/O
      !
      integer                :: ierr
      character(len=MaxChar) :: errmsg

      namelist /input_param/  &
        ftraj,                &
        flist_traj,           &
        fcv,                  &
        flist_cv,             &
        fweight,              &
        flist_weight,         &
        fprog,                &
        flist_prog,           &
        fprof,                &
        flist_prof,           &
        fkhist,               &
        flist_khist,          &
        frhist,               &
        flist_rhist,          &
        fdx,                  &
        fxyz,                 &
        fanaparm,             &
        fanaparm2,            &
        fprmtop,              &
        fprmtop2,             &
        f_unperturbed_id,     &
        f_cQij


      if (present(myrank)) then
        irank = myrank
      else
        irank = 0
      end if

      ! Initialize
      !
      ftraj        = ''
      flist_traj   = ''

      fcv          = ''
      flist_cv     = ''

      fweight      = ''
      flist_weight = ''

      fprog        = ''
      flist_prog   = ''

      fprof        = ''
      flist_prof   = ''

      fkhist       = ''
      flist_khist  = ''

      frhist       = ''
      flist_rhist  = ''

      fdx          = ''
      fxyz         = ''
      fanaparm     = ''
      fanaparm2    = ''
      fprmtop      = ''
      fprmtop2     = ''
      f_unperturbed_id = ''
      f_cQij           = ''

      ! Read INPUT_PARAM namelist
      !
      rewind iunit
      read(iunit, input_param, iostat = ierr, iomsg = errmsg)
      if (ierr > 0) then
        write(iw,'("Read_Ctrl_Input> Error in reading input_param.")')
        write(iw,'(a)') trim(errmsg)
        write(iw,'("Note: at most ",i0," file names can be given directly ", &
                   &"to each of ftraj, fcv, fweight, fprog, fprof, fkhist ", &
                   &"and frhist.")') MaxNamelistFile
        write(iw,'("      For more files, use flist_traj, flist_cv, ... ", &
                   &"instead.")')
        stop
      end if

      call setup_filelist("ftraj",   ftraj,   flist_traj,   input%ftraj,   &
                          input%ntraj)
      call setup_filelist("fcv",     fcv,     flist_cv,     input%fcv,     &
                          input%ncv)
      call setup_filelist("fweight", fweight, flist_weight, input%fweight, &
                          input%nweight)
      call setup_filelist("fprog",   fprog,   flist_prog,   input%fprog,   &
                          input%nprog)
      call setup_filelist("fprof",   fprof,   flist_prof,   input%fprof,   &
                          input%nprof)
      call setup_filelist("fkhist",  fkhist,  flist_khist,  input%fkhist,  &
                          input%nkhist)
      call setup_filelist("frhist",  frhist,  flist_rhist,  input%frhist,  &
                          input%nrhist)

      ! Send values in input parameters to input structure
      !
      input%flist_traj   = flist_traj
      input%flist_cv     = flist_cv
      input%flist_weight = flist_weight
      input%flist_prog   = flist_prog
      input%flist_prof   = flist_prof
      input%flist_khist  = flist_khist
      input%flist_rhist  = flist_rhist

      input%fdx          = fdx
      input%fxyz         = fxyz

      input%fprmtop      = fprmtop
      input%fprmtop2     = fprmtop2

      input%fanaparm     = fanaparm
      input%fanaparm2    = fanaparm2

      input%f_unperturbed_id = f_unperturbed_id
      input%f_cQij           = f_cQij

    end subroutine read_ctrl_input
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine setup_filelist(name, fs_namelist, flist, fs, n)
!-----------------------------------------------------------------------
!     fs is allocated with the actual number of files n (at least one
!     element, which is '' when no file is given). Files in flist are
!     used when flist is given.
!-----------------------------------------------------------------------
      implicit none

      character(*),                        intent(in)  :: name
      character(*),                        intent(in)  :: fs_namelist(:)
      character(len=MaxChar),              intent(in)  :: flist
      character(len=MaxChar), allocatable, intent(out) :: fs(:)
      integer,                             intent(out) :: n

      ! I/O
      !
      integer :: io, ierr

      ! Dummy
      !
      integer :: i, j


      if (trim(flist) /= '') then

        ! files in the list file
        !
        n = 0
        call open_file(flist, io, stat = 'old')
        do while (.true.)
          read(io, *, iostat = ierr)
          if (ierr /= 0) exit
          n = n + 1
        end do
        rewind io

        allocate(fs(max(n, 1)))
        fs = ''
        do i = 1, n
          read(io, '(a)') fs(i)
        end do
        close(io)

      else

        ! files in the namelist
        !
        if (trim(fs_namelist(size(fs_namelist))) /= '') then
          write(iw,'("Setup_Filelist> Error.")')
          write(iw,'("More than ",i0," files are given to ",a, &
                     &" in input_param.")') size(fs_namelist) - 1, trim(name)
          write(iw,'("Use flist_",a," (a file listing the files) instead.")') &
            trim(name(2:))
          stop
        end if

        n = 0
        do i = 1, size(fs_namelist)
          if (trim(fs_namelist(i)) /= '') then
            n = n + 1
            if (len_trim(fs_namelist(i)) >= len(fs_namelist(i))) then
              write(iw,'("Setup_Filelist> Error.")')
              write(iw,'("A file name in ",a," is too long (>= ",i0, &
                         &" characters).")') trim(name), len(fs_namelist(i))
              write(iw,'("Use flist_",a," (a file listing the files) ", &
                         &"instead.")') trim(name(2:))
              stop
            end if
          end if
        end do

        allocate(fs(max(n, 1)))
        fs = ''
        j = 0
        do i = 1, size(fs_namelist)
          if (trim(fs_namelist(i)) /= '') then
            j = j + 1
            fs(j) = fs_namelist(i)
          end if
        end do

      end if

    end subroutine setup_filelist
!-----------------------------------------------------------------------

end module mod_input
!=======================================================================
