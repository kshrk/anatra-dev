!=======================================================================
module mod_prmtop
!=======================================================================
  use mod_util
  use mod_const

  implicit none

  ! parameters
  !

  ! structures
  !
  type :: s_prmtop
    ! FLAG POINTER
    integer :: natom
    integer :: ntypes
    integer :: nbonh
    integer :: mbona
    integer :: ntheth
    integer :: mtheta
    integer :: nphih
    integer :: mphia
    integer :: nhparm
    integer :: nparm
    integer :: nnb
    integer :: nres
    integer :: nbona
    integer :: ntheta
    integer :: nphia
    integer :: numbnd
    integer :: numang
    integer :: nptra
    integer :: natyp
    integer :: nphb
    integer :: ifpert
    integer :: nbper
    integer :: ngper
    integer :: ndper
    integer :: mbper
    integer :: mgper
    integer :: mdper
    integer :: ifbox
    integer :: nmxrs
    integer :: ifcap
    integer :: numextra
    integer :: ncopy

    ! FLAG ATOM_TYPE_INDEX
    integer, allocatable          :: iac(:)
    ! FLAG NONBONDED_PARM_INDEX
    integer, allocatable          :: ico(:)
    ! FLAG LENNARD_JONES_ACOEF
    real(8), allocatable          :: cn1(:)
    ! FLAG LENNARD_JONES_BCOEF
    real(8), allocatable          :: cn2(:)
    ! FLAG CHARGE
    real(8), allocatable          :: charge(:)
    ! FLAG NUMBER_EXCLUDED_ATOMS
    integer, allocatable          :: num_excl_atm(:)
    ! FLAG EXCLUDED_ATOMS_LIST
    integer, allocatable          :: excl_atm_list(:)
    ! FLAG SCEE_SCALE_FACTOR
    real(8), allocatable          :: scee_scale_fact(:)
    ! FLAG SCNB_SCALE_FACTOR
    real(8), allocatable          :: scnb_scale_fact(:)
    ! FLAG DIHEDRALS_INC_HYDROGEN
    integer, allocatable          :: dihed_inc_hyd(:)
    ! FLAG DIHEDRALS_WITHOUT_HYDROGEN
    integer, allocatable          :: dihed_wo_hyd(:)

  end type s_prmtop

  ! subroutines
  !
  public   :: read_prmtop
  public   :: seek_prmtop_next_flag
  private  :: seek_prmtop_flag
  private  :: get_prmtop_format
  private  :: read_prmtop_integer
  private  :: read_prmtop_real

  contains

!-----------------------------------------------------------------------
    subroutine read_prmtop(fprmtop, prmtop) 
!-----------------------------------------------------------------------
      implicit none

      integer, parameter :: npsize = 31 

      character(len=MaxChar), intent(in)  :: fprmtop
      type(s_prmtop),         intent(out) :: prmtop 

      integer :: nsize
      integer :: iunit, ierr
      integer :: pts(npsize)


      iunit = UnitPRMTOP
      open(iunit, file=trim(fprmtop), status='old', iostat=ierr)
      if (ierr /= 0) then
        write(iw,'("Read_Prmtop> Error.")')
        write(iw,'("Cannot open ", a)') trim(fprmtop)
        stop
      end if

      ! read POINTERS
      !
      call read_prmtop_integer(iunit, 'POINTERS', npsize, pts)

      prmtop%natom    = pts(1)
      prmtop%ntypes   = pts(2)
      prmtop%nbonh    = pts(3)
      prmtop%mbona    = pts(4)
      prmtop%ntheth   = pts(5)
      prmtop%mtheta   = pts(6)
      prmtop%nphih    = pts(7)
      prmtop%mphia    = pts(8)
      prmtop%nhparm   = pts(9)
      prmtop%nparm    = pts(10)
      prmtop%nnb      = pts(11)
      prmtop%nres     = pts(12)
      prmtop%nbona    = pts(13)
      prmtop%ntheta   = pts(14)
      prmtop%nphia    = pts(15)
      prmtop%numbnd   = pts(16)
      prmtop%numang   = pts(17)
      prmtop%nptra    = pts(18)
      prmtop%natyp    = pts(19)
      prmtop%nphb     = pts(20)
      prmtop%ifpert   = pts(21)
      prmtop%nbper    = pts(22)
      prmtop%ngper    = pts(23)
      prmtop%ndper    = pts(24)
      prmtop%mbper    = pts(25)
      prmtop%mgper    = pts(26)
      prmtop%mdper    = pts(27)
      prmtop%ifbox    = pts(28)
      prmtop%nmxrs    = pts(29)
      prmtop%ifcap    = pts(30)
      prmtop%numextra = pts(31)

      ! read ATOM_TYPE_INDEX
      !
      allocate(prmtop%iac(prmtop%natom))
      call read_prmtop_integer(iunit, 'ATOM_TYPE_INDEX', prmtop%natom, &
                               prmtop%iac)

      ! read NONBONDED_PARM_INDEX
      !
      nsize = prmtop%ntypes * prmtop%ntypes
      allocate(prmtop%ico(nsize))
      call read_prmtop_integer(iunit, 'NONBONDED_PARM_INDEX', nsize, prmtop%ico)

      ! read LENNARD_JONES_ACOEF
      !
      nsize = prmtop%ntypes * (prmtop%ntypes + 1) / 2
      allocate(prmtop%cn1(nsize))
      call read_prmtop_real(iunit, 'LENNARD_JONES_ACOEF', nsize, prmtop%cn1)

      ! read LENNARD_JONES_BCOEF
      !
      nsize = prmtop%ntypes * (prmtop%ntypes + 1) / 2
      allocate(prmtop%cn2(nsize))
      call read_prmtop_real(iunit, 'LENNARD_JONES_BCOEF', nsize, prmtop%cn2)

      ! read CHARGE
      !
      nsize = prmtop%natom
      allocate(prmtop%charge(nsize))
      call read_prmtop_real(iunit, 'CHARGE', nsize, prmtop%charge)

      ! read NUMBER_EXCLUDED_ATOMS
      !
      nsize = prmtop%natom
      allocate(prmtop%num_excl_atm(nsize))
      call read_prmtop_integer(iunit, 'NUMBER_EXCLUDED_ATOMS', nsize, &
                               prmtop%num_excl_atm)

      ! read EXCLUDED_ATOMS_LIST
      !
      nsize = prmtop%nnb
      allocate(prmtop%excl_atm_list(nsize))
      call read_prmtop_integer(iunit, 'EXCLUDED_ATOMS_LIST', nsize, &
                               prmtop%excl_atm_list)

      ! read SCEE_SCALE_FACTOR and SCNB_SCALE_FACTOR
      ! (absent in prmtop files older than Amber 11: Amber defaults are used)
      !
      nsize = prmtop%nptra
      allocate(prmtop%scee_scale_fact(nsize))
      allocate(prmtop%scnb_scale_fact(nsize))

      call seek_prmtop_flag(iunit, 'SCEE_SCALE_FACTOR', ierr)
      if (ierr == 0) then
        call read_prmtop_real(iunit, 'SCEE_SCALE_FACTOR', nsize, &
                              prmtop%scee_scale_fact)
      else
        prmtop%scee_scale_fact(:) = 1.2d0
        write(iw,'("Read_Prmtop> SCEE_SCALE_FACTOR is not found. ", &
                   &"1.2 is used.")')
      end if

      call seek_prmtop_flag(iunit, 'SCNB_SCALE_FACTOR', ierr)
      if (ierr == 0) then
        call read_prmtop_real(iunit, 'SCNB_SCALE_FACTOR', nsize, &
                              prmtop%scnb_scale_fact)
      else
        prmtop%scnb_scale_fact(:) = 2.0d0
        write(iw,'("Read_Prmtop> SCNB_SCALE_FACTOR is not found. ", &
                   &"2.0 is used.")')
      end if

      ! read DIHEDRALS_INC_HYDROGEN
      !
      nsize = prmtop%nphih * 5
      allocate(prmtop%dihed_inc_hyd(nsize))
      call read_prmtop_integer(iunit, 'DIHEDRALS_INC_HYDROGEN', nsize, &
                               prmtop%dihed_inc_hyd)

      ! read DIHEDRALS_WITHOUT_HYDROGEN
      !
      nsize = prmtop%nphia * 5
      allocate(prmtop%dihed_wo_hyd(nsize))
      call read_prmtop_integer(iunit, 'DIHEDRALS_WITHOUT_HYDROGEN', nsize, &
                               prmtop%dihed_wo_hyd)

      close(iunit)


    end subroutine read_prmtop 
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine seek_prmtop_next_flag(iunit, line, ierr) 
!-----------------------------------------------------------------------
      implicit none

      integer,                intent(in)  :: iunit
      character(*),           intent(out) :: line 
      integer,                intent(out) :: ierr

      character(len=MaxChar) :: c1, c2 
      logical                :: is_found


      is_found = .false.
      ierr = 0
      do while (.not. is_found)

        read(iunit,'(a)',end=100) line

        if (line(1:5) == '%FLAG') then
          return
        end if

      end do

      100 continue

      if (.not. is_found) then
        ierr = 1 
      end if


    end subroutine seek_prmtop_next_flag
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine seek_prmtop_flag(iunit, flag, ierr, fmt)
!-----------------------------------------------------------------------
!     position the file just after the %FLAG line of flag (ierr = 0),
!     or ierr = 1 if the flag is not found.
!     fmt (optional) returns the Fortran format of the data given by
!     the %FORMAT line that follows the %FLAG line, e.g. "(10I8)";
!     the file is then positioned at the first data line.
!-----------------------------------------------------------------------
      implicit none

      integer,                intent(in)  :: iunit
      character(*),           intent(in)  :: flag
      integer,                intent(out) :: ierr
      character(*), optional, intent(out) :: fmt

      character(len=MaxChar) :: line, c1, c2
      integer                :: iostat_read


      rewind iunit
      ierr = 1

      do while (.true.)
        read(iunit,'(a)',iostat=iostat_read) line
        if (iostat_read /= 0) return

        if (line(1:5) /= '%FLAG') cycle

        c2 = ''
        read(line,*,iostat=iostat_read) c1, c2
        if (trim(c2) == trim(flag)) then
          ierr = 0
          exit
        end if
      end do

      if (present(fmt)) call get_prmtop_format(iunit, flag, fmt)

    end subroutine seek_prmtop_flag
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine get_prmtop_format(iunit, flag, fmt)
!-----------------------------------------------------------------------
!     read the %FORMAT line (and skip %COMMENT lines) after %FLAG flag;
!     %FORMAT(10I8) gives fmt = "(10I8)"
!-----------------------------------------------------------------------
      implicit none

      integer,      intent(in)  :: iunit
      character(*), intent(in)  :: flag
      character(*), intent(out) :: fmt

      character(len=MaxChar) :: line
      integer                :: ibeg, iend, iostat_read


      fmt = ''

      do while (.true.)
        read(iunit,'(a)',iostat=iostat_read) line
        if (iostat_read /= 0) exit

        if (line(1:7) == '%FORMAT') then
          ibeg = index(line, '(')
          iend = index(line, ')', back = .true.)
          if (ibeg > 0 .and. iend > ibeg + 1) then
            fmt = '(' // trim(adjustl(line(ibeg+1:iend-1))) // ')'
          end if
        else if (line(1:8) == '%COMMENT') then
          cycle
        else
          ! first data line (or the next %FLAG for an empty section)
          backspace(iunit)
          exit
        end if
      end do

      if (fmt == '') then
        write(iw,'("Read_Prmtop> Error.")')
        write(iw,'("%FORMAT of ", a, " is not found or invalid.")') trim(flag)
        stop
      end if

    end subroutine get_prmtop_format
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine read_prmtop_integer(iunit, flag, nsize, arr)
!-----------------------------------------------------------------------
!     read nsize integers of %FLAG flag with the format in %FORMAT
!-----------------------------------------------------------------------
      implicit none

      integer,      intent(in)  :: iunit
      character(*), intent(in)  :: flag
      integer,      intent(in)  :: nsize
      integer,      intent(out) :: arr(nsize)

      character(len=MaxChar) :: fmt, errmsg
      integer                :: i, ierr


      call seek_prmtop_flag(iunit, flag, ierr, fmt)
      if (ierr /= 0) then
        write(iw,'("Read_Prmtop_Integer> Error.")')
        write(iw,'("%FLAG ", a, " is not found.")') trim(flag)
        stop
      end if

      if (scan(fmt, 'Ii') == 0) then
        write(iw,'("Read_Prmtop_Integer> Error.")')
        write(iw,'("%FORMAT", a, " of ", a, " is not an integer format.")') &
          trim(fmt), trim(flag)
        stop
      end if

      arr(:) = 0
      if (nsize == 0) return

      read(iunit, fmt, iostat=ierr, iomsg=errmsg) (arr(i), i = 1, nsize)
      if (ierr /= 0) then
        write(iw,'("Read_Prmtop_Integer> Error.")')
        write(iw,'("Failed to read ", i0, " data of ", a, " with format ", &
                   &a)') nsize, trim(flag), trim(fmt)
        write(iw,'(a)') trim(errmsg)
        stop
      end if

    end subroutine read_prmtop_integer
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine read_prmtop_real(iunit, flag, nsize, arr)
!-----------------------------------------------------------------------
!     read nsize reals of %FLAG flag with the format in %FORMAT
!-----------------------------------------------------------------------
      implicit none

      integer,      intent(in)  :: iunit
      character(*), intent(in)  :: flag
      integer,      intent(in)  :: nsize
      real(8),      intent(out) :: arr(nsize)

      character(len=MaxChar) :: fmt, errmsg
      integer                :: i, ierr


      call seek_prmtop_flag(iunit, flag, ierr, fmt)
      if (ierr /= 0) then
        write(iw,'("Read_Prmtop_Real> Error.")')
        write(iw,'("%FLAG ", a, " is not found.")') trim(flag)
        stop
      end if

      if (scan(fmt, 'EeFfDdGg') == 0) then
        write(iw,'("Read_Prmtop_Real> Error.")')
        write(iw,'("%FORMAT", a, " of ", a, " is not a real format.")') &
          trim(fmt), trim(flag)
        stop
      end if

      arr(:) = 0.0d0
      if (nsize == 0) return

      read(iunit, fmt, iostat=ierr, iomsg=errmsg) (arr(i), i = 1, nsize)
      if (ierr /= 0) then
        write(iw,'("Read_Prmtop_Real> Error.")')
        write(iw,'("Failed to read ", i0, " data of ", a, " with format ", &
                   &a)') nsize, trim(flag), trim(fmt)
        write(iw,'(a)') trim(errmsg)
        stop
      end if

    end subroutine read_prmtop_real
!-----------------------------------------------------------------------

end module mod_prmtop
!=======================================================================
