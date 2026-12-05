!=======================================================================
module mod_ctrl
!=======================================================================
  use mod_util
  use mod_const
  use mod_input
  use mod_traj
  use mod_com
  use mod_er_mesh
  use mod_er_energy
  use mod_er_dist
  implicit none

  ! constants
  !
  integer,      parameter :: EnsembleNVT    = 1
  integer,      parameter :: EnsembleNPT    = 2
  character(*), parameter :: EnsembleTypes(2) = (/'NVT', &
                                                  'NPT'/)

  integer,      parameter :: DivisionFRAME      = 1
  integer,      parameter :: DivisionTRAJECTORY = 2
  character(*), parameter :: DivisionTypes(2) = (/'FRAME     ', &
                                                  'TRAJECTORY'/)

  ! structures
  !
  type :: s_option
    real(8)              :: temperature   = 298.0d0
    integer              :: ensemble      = EnsembleNVT
    integer              :: division      = DivisionFRAME
    integer              :: ndiv          = 1
    logical              :: self_weight   = .false.  ! wgtslf in ERmod
    integer              :: solute_species = 1       ! for plural solutes
    logical              :: calc_or_state = .false.  ! use_eror in eror-bfe
    character(len=MaxChar) :: refs_dist_prefix = "../refs/engref"
    character(len=MaxChar) :: output_dir = "./"   ! directory of output files
    integer, allocatable :: mode(:)                  ! (nmolinfo)
  end type s_option

  ! subroutines
  !
  public  :: read_ctrl
  private :: read_ctrl_option

  contains

!-----------------------------------------------------------------------
    subroutine read_ctrl(input, option, energy, hist, trajopt)
!-----------------------------------------------------------------------
      implicit none

      type(s_input),     intent(out) :: input
      type(s_option),    intent(out) :: option
      type(s_er_energy), intent(out) :: energy
      type(s_er_hist),   intent(out) :: hist
      type(s_trajopt),   intent(out) :: trajopt

      character(len=MaxChar) :: f_ctrl
      integer                :: io


      call getarg(1, f_ctrl)

      write(iw,*)
      write(iw,'("Read_Ctrl> Reading parameters from ", a)') trim(f_ctrl)
      call open_file(f_ctrl, io, stat = 'old')
        call read_ctrl_input  (io, input)
        call read_ctrl_trajopt(io, trajopt)
        call read_ctrl_energy (io, energy)
        call read_ctrl_hist   (io, hist)
        call read_ctrl_option (io, trajopt%nmolinfo, option)
      close(io)

      if (input%ntraj == 0) then
        write(iw,'("Read_Ctrl> Error.")')
        write(iw,'("ftraj or flist_traj in input_param is empty.")')
        stop
      end if

      if (trim(input%fprmtop) == "") then
        write(iw,'("Read_Ctrl> Error.")')
        write(iw,'("fprmtop in input_param is empty.")')
        stop
      end if

      if (trajopt%nmolinfo < 2) then
        write(iw,'("Read_Ctrl> Error.")')
        write(iw,'("molinfo of the solute and at least one solvent ", &
                   &"species should be specified.")')
        stop
      end if

      if (option%division == DivisionTRAJECTORY) then
        option%ndiv = input%ntraj
        write(iw,'("Read_Ctrl> ndiv is set to the number of trajectories: ", &
                   &i0)') option%ndiv
      end if

    end subroutine read_ctrl

!-----------------------------------------------------------------------
    subroutine read_ctrl_option(iunit, nmolinfo, option)
!-----------------------------------------------------------------------
      implicit none

      integer,           intent(in)  :: iunit
      integer,           intent(in)  :: nmolinfo
      type(s_option),    intent(out) :: option

      real(8)                :: temperature  = 298.0d0
      character(len=MaxChar) :: ensemble     = "NVT"
      character(len=MaxChar) :: division     = "FRAME"
      integer                :: ndiv         = 1
      logical                :: self_weight  = .false.
      integer                :: solute_species = 1
      logical                :: calc_or_state = .false.
      character(len=MaxChar) :: refs_dist_prefix = "../refs/engref"
      character(len=MaxChar) :: output_dir = "./"
      character(len=MaxChar) :: mode(MaxMolInfo)

      integer :: i, ierr

      namelist /option_param/ temperature, &
                              ensemble,    &
                              division,    &
                              ndiv,        &
                              self_weight, &
                              solute_species, &
                              calc_or_state,  &
                              refs_dist_prefix, &
                              output_dir,     &
                              mode


      ! default: solute is a whole molecule, solvents are residues
      mode(:) = "RESIDUE"
      mode(1) = "WHOLE"

      rewind iunit
      read(iunit, option_param)

      write(iw,*)
      write(iw,'(">> Option section parameters")')
      write(iw,'("temperature  = ", f15.7)') temperature
      write(iw,'("ensemble     = ", a)')     trim(ensemble)
      write(iw,'("division     = ", a)')     trim(division)
      write(iw,'("ndiv         = ", i0)')    ndiv
      write(iw,'("self_weight  = ", a)')     get_tof(self_weight)
      write(iw,'("solute_species = ", i0)')  solute_species
      write(iw,'("output_dir     = ", a)')   trim(output_dir)
      write(iw,'("calc_or_state  = ", a)')   get_tof(calc_or_state)
      if (calc_or_state) &
        write(iw,'("refs_dist_prefix = ", a)') trim(refs_dist_prefix)
      write(iw,'("mode         = ", 50(a,2x))') (trim(mode(i)), i = 1, nmolinfo)

      option%ensemble = get_opt(ensemble, EnsembleTypes, ierr)
      if (ierr /= 0) then
        write(iw,'("Read_Ctrl_Option> Error.")')
        write(iw,'("ensemble = ",a," is not available.")') trim(ensemble)
        stop
      end if

      option%division = get_opt(division, DivisionTypes, ierr)
      if (ierr /= 0) then
        write(iw,'("Read_Ctrl_Option> Error.")')
        write(iw,'("division = ",a," is not available.")') trim(division)
        stop
      end if

      allocate(option%mode(nmolinfo))
      do i = 1, nmolinfo
        option%mode(i) = get_opt(mode(i), CoMMode, ierr)
        if (ierr /= 0) then
          write(iw,'("Read_Ctrl_Option> Error.")')
          write(iw,'("mode = ",a," is not available.")') trim(mode(i))
          stop
        end if
      end do

      if (ndiv < 1) then
        write(iw,'("Read_Ctrl_Option> Error.")')
        write(iw,'("ndiv should be larger than 0.")')
        stop
      end if

      option%temperature = temperature
      option%ndiv        = ndiv
      option%self_weight = self_weight
      option%solute_species = solute_species
      option%calc_or_state  = calc_or_state
      option%refs_dist_prefix = refs_dist_prefix

      option%output_dir     = output_dir
      call setup_er_output_dir(option%output_dir)

    end subroutine read_ctrl_option
!-----------------------------------------------------------------------

end module mod_ctrl
!=======================================================================
