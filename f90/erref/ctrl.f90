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

  ! insertion of the solute
  !   RANDOM            : random position and random orientation
  !   FIXED_ORIENTATION : random position, orientation as in the solute traj.
  !   FIXED             : position and orientation as in the solute traj.
  !   BINDING           : position in the binding region of the host defined
  !                       by a spatial distribution function (SDF),
  !                       random orientation, and optional energy criterion
  !
  integer,      parameter :: InsertionRANDOM           = 1
  integer,      parameter :: InsertionFIXEDORIENTATION = 2
  integer,      parameter :: InsertionFIXED            = 3
  integer,      parameter :: InsertionBINDING          = 4
  character(*), parameter :: InsertionTypes(4) = (/'RANDOM           ', &
                                                   'FIXED_ORIENTATION', &
                                                   'FIXED            ', &
                                                   'BINDING          '/)

  ! energy criterion of the bound state (guest-host interaction)
  !
  integer,      parameter :: BoundEnergyNONE          = 1
  integer,      parameter :: BoundEnergyVDW           = 2
  integer,      parameter :: BoundEnergyVDWATTRACTIVE = 3
  integer,      parameter :: BoundEnergyVDWREPULSIVE  = 4
  integer,      parameter :: BoundEnergyELEC          = 5
  character(*), parameter :: BoundEnergyTypes(5) = (/'NONE          ', &
                                                     'VDW           ', &
                                                     'VDW_ATTRACTIVE', &
                                                     'VDW_REPULSIVE ', &
                                                     'ELEC          '/)

  ! structures
  !
  type :: s_option
    real(8)                :: temperature    = 298.0d0
    integer                :: ensemble       = EnsembleNVT
    integer                :: division       = DivisionFRAME
    integer                :: ndiv           = 1
    logical                :: self_weight    = .true.   ! wgtslf in ERmod
    logical                :: correlation    = .true.   ! corrcal in ERmod
    integer                :: insertion      = InsertionRANDOM
    integer                :: maxins         = 1000
    integer                :: seed           = 1
    integer                :: max_trial      = 10000
    logical                :: stop_failed_insertion = .true.
    logical                :: calc_standard_correction = .false. ! V_B only
    character(len=MaxChar) :: output_dir = "./"   ! directory of output files
    character(len=MaxChar) :: ftraj_solute   = ""
    integer, allocatable   :: mode(:)                    ! (nmolinfo)
  end type s_option

  ! parameters in &binding_param (used only when insertion = BINDING)
  !
  type :: s_binding
    character(len=MaxChar) :: fsdf               = ""   ! dx file of SDF
    character(len=MaxChar) :: fhost_ref          = ""   ! xyz of host_fit atoms
    character(len=MaxChar) :: molinfo_host_fit   = ""   ! host atoms for fitting
    character(len=MaxChar) :: molinfo_guest_center = "" ! guest atoms placed
    character(len=MaxChar) :: molinfo_guest_energy = "" ! guest atoms (energy)
    character(len=MaxChar) :: molinfo_host_energy  = "" ! host atoms (energy)
    real(8)                :: sdf_threshold      = 1.0d-5
    integer                :: bound_energy       = BoundEnergyNONE
    real(8)                :: bound_energy_min   = - huge(1.0d0)
    real(8)                :: bound_energy_max   =   huge(1.0d0)
    real(8)                :: bound_energy_cutoff = 12.0d0
    character(len=MaxChar) :: molinfo_guest_distance = "" ! guest atoms (COM)
    character(len=MaxChar) :: molinfo_host_distance  = "" ! host atoms (COM)
    real(8)                :: bound_distance_min = 0.0d0
    real(8)                :: bound_distance_max = huge(1.0d0)
  end type s_binding

  ! subroutines
  !
  public  :: read_ctrl
  private :: read_ctrl_option
  private :: read_ctrl_binding

  contains

!-----------------------------------------------------------------------
    subroutine read_ctrl(input, option, binding, energy, hist, trajopt)
!-----------------------------------------------------------------------
      implicit none

      type(s_input),     intent(out) :: input
      type(s_option),    intent(out) :: option
      type(s_binding),   intent(out) :: binding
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
        call read_ctrl_option (io, trajopt%nmolinfo, option)
        if (.not. option%calc_standard_correction) then
          call read_ctrl_energy(io, energy)
          call read_ctrl_hist  (io, hist)
        end if
        if (option%insertion == InsertionBINDING) &
          call read_ctrl_binding(io, binding)
      close(io)

      ! calc_standard_correction = .true. : only the volume of the bound
      ! state is computed without the solute-solvent energy (standard-state
      ! correction), which needs the binding mode
      !
      if (option%calc_standard_correction .and. &
          option%insertion /= InsertionBINDING) then
        write(iw,'("Read_Ctrl> Error.")')
        write(iw,'("calc_standard_correction = .true. is available only ", &
                   &"with insertion = BINDING.")')
        stop
      end if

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

      if (trim(option%ftraj_solute) == "") then
        write(iw,'("Read_Ctrl> Error.")')
        write(iw,'("ftraj_solute in option_param is empty.")')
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

      ! as in ERmod, the self-energy weight is used only with PME
      !
      if (.not. option%calc_standard_correction .and. &
          energy%elec_type /= ElecTypePME .and. option%self_weight) then
        option%self_weight = .false.
        write(iw,'("Read_Ctrl> self_weight is set to .false. ", &
                   &"(elec_type is not PME)")')
      end if

    end subroutine read_ctrl

!-----------------------------------------------------------------------
    subroutine read_ctrl_option(iunit, nmolinfo, option)
!-----------------------------------------------------------------------
      implicit none

      integer,           intent(in)  :: iunit
      integer,           intent(in)  :: nmolinfo
      type(s_option),    intent(out) :: option

      real(8)                :: temperature    = 298.0d0
      character(len=MaxChar) :: ensemble       = "NVT"
      character(len=MaxChar) :: division       = "FRAME"
      integer                :: ndiv           = 1
      logical                :: self_weight    = .true.
      logical                :: correlation    = .true.
      character(len=MaxChar) :: insertion      = "RANDOM"
      integer                :: maxins         = 1000
      integer                :: seed           = 1
      integer                :: max_trial      = 10000
      logical                :: stop_failed_insertion = .true.
      logical                :: calc_standard_correction = .false.
      character(len=MaxChar) :: output_dir     = "./"
      character(len=MaxChar) :: ftraj_solute   = ""
      character(len=MaxChar) :: mode(MaxMolInfo)

      integer :: i, ierr

      namelist /option_param/ temperature,           &
                              ensemble,              &
                              division,              &
                              ndiv,                  &
                              self_weight,           &
                              correlation,           &
                              insertion,             &
                              maxins,                &
                              seed,                  &
                              max_trial,             &
                              stop_failed_insertion, &
                              calc_standard_correction, &
                              output_dir,            &
                              ftraj_solute,          &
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
      write(iw,'("correlation  = ", a)')     get_tof(correlation)
      write(iw,'("insertion    = ", a)')     trim(insertion)
      write(iw,'("maxins       = ", i0)')    maxins
      write(iw,'("seed         = ", i0)')    seed
      write(iw,'("max_trial    = ", i0)')    max_trial
      write(iw,'("stop_failed_insertion = ", a)') get_tof(stop_failed_insertion)
      write(iw,'("calc_standard_correction = ", a)') &
        get_tof(calc_standard_correction)
      write(iw,'("output_dir   = ", a)')     trim(output_dir)
      write(iw,'("ftraj_solute = ", a)')     trim(ftraj_solute)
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

      option%insertion = get_opt(insertion, InsertionTypes, ierr)
      if (ierr /= 0) then
        write(iw,'("Read_Ctrl_Option> Error.")')
        write(iw,'("insertion = ",a," is not available.")') trim(insertion)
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

      if (ndiv < 1 .or. maxins < 1 .or. max_trial < 1) then
        write(iw,'("Read_Ctrl_Option> Error.")')
        write(iw,'("ndiv, maxins and max_trial should be larger than 0.")')
        stop
      end if

      option%temperature           = temperature
      option%ndiv                  = ndiv
      option%self_weight           = self_weight
      option%correlation           = correlation
      option%maxins                = maxins
      option%seed                  = seed
      option%max_trial             = max_trial
      option%stop_failed_insertion = stop_failed_insertion
      option%calc_standard_correction = calc_standard_correction
      option%ftraj_solute          = ftraj_solute

      option%output_dir            = output_dir
      call setup_er_output_dir(option%output_dir)

    end subroutine read_ctrl_option

!-----------------------------------------------------------------------
    subroutine read_ctrl_binding(iunit, binding)
!-----------------------------------------------------------------------
      implicit none

      integer,         intent(in)  :: iunit
      type(s_binding), intent(out) :: binding

      character(len=MaxChar) :: fsdf                 = ""
      character(len=MaxChar) :: fhost_ref            = ""
      character(len=MaxChar) :: molinfo_host_fit     = ""
      character(len=MaxChar) :: molinfo_guest_center = ""
      character(len=MaxChar) :: molinfo_guest_energy = ""
      character(len=MaxChar) :: molinfo_host_energy  = ""
      real(8)                :: sdf_threshold        = 1.0d-5
      character(len=MaxChar) :: bound_energy         = "NONE"
      real(8)                :: bound_energy_min     = - huge(1.0d0)
      real(8)                :: bound_energy_max     =   huge(1.0d0)
      real(8)                :: bound_energy_cutoff  = 12.0d0
      character(len=MaxChar) :: molinfo_guest_distance = ""
      character(len=MaxChar) :: molinfo_host_distance  = ""
      real(8)                :: bound_distance_min   = 0.0d0
      real(8)                :: bound_distance_max   = huge(1.0d0)

      integer :: ierr

      namelist /binding_param/ fsdf,                 &
                               fhost_ref,            &
                               molinfo_host_fit,     &
                               molinfo_guest_center, &
                               molinfo_guest_energy, &
                               molinfo_host_energy,  &
                               sdf_threshold,        &
                               bound_energy,         &
                               bound_energy_min,     &
                               bound_energy_max,     &
                               bound_energy_cutoff,  &
                               molinfo_guest_distance, &
                               molinfo_host_distance,  &
                               bound_distance_min,   &
                               bound_distance_max


      rewind iunit
      read(iunit, binding_param)

      write(iw,*)
      write(iw,'(">> Binding section parameters")')
      write(iw,'("fsdf                 = ", a)')      trim(fsdf)
      write(iw,'("fhost_ref            = ", a)')      trim(fhost_ref)
      write(iw,'("molinfo_host_fit     = ", a)')      trim(molinfo_host_fit)
      write(iw,'("molinfo_guest_center = ", a)')      trim(molinfo_guest_center)
      write(iw,'("molinfo_guest_energy = ", a)')      trim(molinfo_guest_energy)
      write(iw,'("molinfo_host_energy  = ", a)')      trim(molinfo_host_energy)
      write(iw,'("sdf_threshold        = ", es15.7)') sdf_threshold
      write(iw,'("bound_energy         = ", a)')      trim(bound_energy)
      write(iw,'("bound_energy_min     = ", es15.7)') bound_energy_min
      write(iw,'("bound_energy_max     = ", es15.7)') bound_energy_max
      write(iw,'("bound_energy_cutoff  = ", f15.7)')  bound_energy_cutoff
      write(iw,'("molinfo_guest_distance = ", a)')    trim(molinfo_guest_distance)
      write(iw,'("molinfo_host_distance  = ", a)')    trim(molinfo_host_distance)
      write(iw,'("bound_distance_min   = ", es15.7)') bound_distance_min
      write(iw,'("bound_distance_max   = ", es15.7)') bound_distance_max

      binding%bound_energy = get_opt(bound_energy, BoundEnergyTypes, ierr)
      if (ierr /= 0) then
        write(iw,'("Read_Ctrl_Binding> Error.")')
        write(iw,'("bound_energy = ",a," is not available.")') trim(bound_energy)
        stop
      end if

      if (trim(fsdf) == "" .or. trim(fhost_ref) == "" .or. &
          trim(molinfo_host_fit) == "") then
        write(iw,'("Read_Ctrl_Binding> Error.")')
        write(iw,'("fsdf, fhost_ref and molinfo_host_fit are necessary.")')
        stop
      end if

      if (binding%bound_energy /= BoundEnergyNONE) then
        if (trim(molinfo_guest_energy) == "" .or. &
            trim(molinfo_host_energy)  == "") then
          write(iw,'("Read_Ctrl_Binding> Error.")')
          write(iw,'("molinfo_guest_energy and molinfo_host_energy are ", &
                     &"necessary for bound_energy.")')
          stop
        end if
      end if

      ! distance criterion: used when both atom groups are given
      !
      if ((trim(molinfo_guest_distance) == "") .neqv. &
          (trim(molinfo_host_distance)  == "")) then
        write(iw,'("Read_Ctrl_Binding> Error.")')
        write(iw,'("Both molinfo_guest_distance and molinfo_host_distance ", &
                   &"are necessary for the distance criterion.")')
        stop
      end if

      if (bound_distance_min > bound_distance_max) then
        write(iw,'("Read_Ctrl_Binding> Error.")')
        write(iw,'("bound_distance_min is larger than bound_distance_max.")')
        stop
      end if

      binding%fsdf                 = fsdf
      binding%fhost_ref            = fhost_ref
      binding%molinfo_host_fit     = molinfo_host_fit
      binding%molinfo_guest_center = molinfo_guest_center
      binding%molinfo_guest_energy = molinfo_guest_energy
      binding%molinfo_host_energy  = molinfo_host_energy
      binding%sdf_threshold        = sdf_threshold
      binding%bound_energy_min     = bound_energy_min
      binding%bound_energy_max     = bound_energy_max
      binding%bound_energy_cutoff  = bound_energy_cutoff
      binding%molinfo_guest_distance = molinfo_guest_distance
      binding%molinfo_host_distance  = molinfo_host_distance
      binding%bound_distance_min   = bound_distance_min
      binding%bound_distance_max   = bound_distance_max

    end subroutine read_ctrl_binding
!-----------------------------------------------------------------------

end module mod_ctrl
!=======================================================================
