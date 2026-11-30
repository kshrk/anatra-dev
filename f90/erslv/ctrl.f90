!=======================================================================
module mod_ctrl
!=======================================================================
!
!  Control parameters of erslv
!  (counterpart of &fevars in parameters_fe of slvfe in ERmod 1.0.4;
!   the corresponding ERmod names are shown in the comments)
!
!=======================================================================
  use mod_util
  use mod_const
  implicit none

  ! constants
  !
  integer,      parameter :: SolverREG = 1     ! invmtrx = 'reg'
  integer,      parameter :: SolverGCE = 2     ! invmtrx = 'gce'
  integer,      parameter :: SolverEVD = 3     ! invmtrx = 'evd'
  character(*), parameter :: SolverTypes(3) = (/'REG', &
                                                'GCE', &
                                                'EVD'/)

  integer,      parameter :: ZeroShiftECZR = 1  ! zerosft = 'eczr' (or 'orig')
  integer,      parameter :: ZeroShiftMXCO = 2  ! zerosft = 'mxco'
  integer,      parameter :: ZeroShiftZERO = 3  ! zerosft = 'zero'
  integer,      parameter :: ZeroShiftCNTR = 4  ! zerosft = 'cntr'
  character(*), parameter :: ZeroShiftTypes(4) = (/'ECZR', &
                                                   'MXCO', &
                                                   'ZERO', &
                                                   'CNTR'/)

  integer,      parameter :: WeightHARMONIC  = 1  ! wgtfnform = 'harm'
  integer,      parameter :: WeightGEOMETRIC = 2  ! wgtfnform = 'geom'
  integer,      parameter :: WeightSAMPLE    = 3  ! wgtfnform = 'smpl'
  character(*), parameter :: WeightTypes(3) = (/'HARMONIC ', &
                                                'GEOMETRIC', &
                                                'SAMPLE   '/)

  integer,      parameter :: ExtrapolationLINEAR = 1  ! extsln = 'lin'
  integer,      parameter :: ExtrapolationSIMPLE = 2  ! extsln = 'sim'
  character(*), parameter :: ExtrapolationTypes(2) = (/'LINEAR', &
                                                       'SIMPLE'/)

  integer,      parameter :: MeshErrorYES         = 1  ! write_mesherror = 'yes'
  integer,      parameter :: MeshErrorNO          = 2  ! write_mesherror = 'not'
  integer,      parameter :: MeshErrorCONDITIONAL = 3  ! write_mesherror = 'cnd'
  character(*), parameter :: MeshErrorTypes(3) = (/'YES        ', &
                                                   'NO         ', &
                                                   'CONDITIONAL'/)

  ! structures
  !
  ! files (&input_param)
  !
  type :: s_fe_input
    character(len=MaxChar) :: soln_dir         = "soln"         ! solndirec
    character(len=MaxChar) :: refs_dir         = "refs"         ! refsdirec
    character(len=MaxChar) :: soln_dist_prefix = "engsln"       ! slndnspf
    character(len=MaxChar) :: soln_corr_prefix = "corsln"       ! slncorpf
    character(len=MaxChar) :: refs_dist_prefix = "engref"       ! refdnspf
    character(len=MaxChar) :: refs_corr_prefix = "corref"       ! refcorpf
    character(len=MaxChar) :: soln_weight_file = "weight_soln"  ! wgtslnfl
    character(len=MaxChar) :: refs_weight_file = "weight_refs"  ! wgtreffl
    character(len=MaxChar) :: soln_ave_file    = "aveuv.tt"     ! aveuvfile
    character(len=MaxChar) :: cumulative_file  = "cumsfe"       ! cumuintfl
  end type s_fe_input

  ! options (&option_param)
  !
  type :: s_option
    real(8) :: temperature        = 300.0d0               ! inptemp
    integer :: nsoln              = 0                     ! numsln
    integer :: nrefs              = 0                     ! numref
    integer :: ndiv               = 0                     ! numdiv
    integer :: ngroup             = 0                     ! numprm
    integer :: group_pick         = 3                     ! pickgr
    logical :: merge_refs         = .true.                ! refmerge
    logical :: use_ave_energy     = .true.                ! uvread
    logical :: use_self_energy    = .true.                ! slfslt
    logical :: use_weight_file    = .true.                ! readwgtfl
    logical :: large_energy_check = .false.               ! infchk
    logical :: use_soln_corr      = .false.               ! slncor
    logical :: normalize          = .true.                ! normalize
    logical :: show_distribution  = .false.               ! showdst
    logical :: write_zero_shift   = .false.               ! wrtzrsft
    logical :: weight_to_sample   = .true.                ! wgtf2smpl
    logical :: write_cumulative   = .false.               ! cumuint
    integer :: solver             = SolverREG             ! invmtrx
    logical :: solver_fallback    = .true.                ! EVD on failure
    integer :: zero_shift         = ZeroShiftECZR         ! zerosft
    integer :: weight_function    = WeightHARMONIC        ! wgtfnform
    integer :: extrapolation      = ExtrapolationLINEAR   ! extsln
    integer :: extrapolation_threshold_soln = 1           ! extthres_soln
    integer :: extrapolation_threshold_refs = 1           ! extthres_refs
    integer :: zero_threshold_soln          = 0           ! minthres_soln
    integer :: zero_threshold_refs          = 0           ! minthres_refs
    integer :: mesh_error_output  = MeshErrorCONDITIONAL  ! write_mesherror
    integer :: mesh_error_group_min = 1                   ! msemin
    integer :: mesh_error_group_max = 5                   ! msemax
    real(8) :: mesh_error_threshold = 0.1d0               ! mesherr
    real(8) :: norm_error         = 1.0d-8                ! norm_error
    integer :: norm_iteration_max = 100                   ! itrmax
    integer :: nbin_max           = 15000                 ! ermax_limit
    real(8) :: tiny               = 1.0d-8                ! tiny
  end type s_option

  ! subroutines
  !
  public  :: read_ctrl
  private :: read_ctrl_fe_input
  private :: read_ctrl_option

  contains

!-----------------------------------------------------------------------
    subroutine read_ctrl(input, option)
!-----------------------------------------------------------------------
      implicit none

      type(s_fe_input), intent(out) :: input
      type(s_option),   intent(out) :: option

      character(len=MaxChar) :: f_ctrl
      integer                :: io


      call getarg(1, f_ctrl)

      write(iw,*)
      write(iw,'("Read_Ctrl> Reading parameters from ", a)') trim(f_ctrl)
      call open_file(f_ctrl, io, stat = 'old')
        call read_ctrl_fe_input(io, input)
        call read_ctrl_option  (io, option)
      close(io)

    end subroutine read_ctrl

!-----------------------------------------------------------------------
    subroutine read_ctrl_fe_input(iunit, input)
!-----------------------------------------------------------------------
      implicit none

      integer,          intent(in)  :: iunit
      type(s_fe_input), intent(out) :: input

      character(len=MaxChar) :: soln_dir, refs_dir
      character(len=MaxChar) :: soln_dist_prefix, soln_corr_prefix
      character(len=MaxChar) :: refs_dist_prefix, refs_corr_prefix
      character(len=MaxChar) :: soln_weight_file, refs_weight_file
      character(len=MaxChar) :: soln_ave_file, cumulative_file
      integer                :: ierr

      namelist /input_param/ soln_dir, refs_dir,                     &
                             soln_dist_prefix, soln_corr_prefix,     &
                             refs_dist_prefix, refs_corr_prefix,     &
                             soln_weight_file, refs_weight_file,     &
                             soln_ave_file, cumulative_file


      soln_dir         = input%soln_dir
      refs_dir         = input%refs_dir
      soln_dist_prefix = input%soln_dist_prefix
      soln_corr_prefix = input%soln_corr_prefix
      refs_dist_prefix = input%refs_dist_prefix
      refs_corr_prefix = input%refs_corr_prefix
      soln_weight_file = input%soln_weight_file
      refs_weight_file = input%refs_weight_file
      soln_ave_file    = input%soln_ave_file
      cumulative_file  = input%cumulative_file

      rewind iunit
      read(iunit, input_param, iostat = ierr)
      if (ierr > 0) then
        write(iw,'("Read_Ctrl_FE_Input> Error in input_param.")')
        stop
      end if

      write(iw,*)
      write(iw,'(">> Input section parameters")')
      write(iw,'("soln_dir         = ", a)') trim(soln_dir)
      write(iw,'("refs_dir         = ", a)') trim(refs_dir)
      write(iw,'("soln_dist_prefix = ", a)') trim(soln_dist_prefix)
      write(iw,'("refs_dist_prefix = ", a)') trim(refs_dist_prefix)
      write(iw,'("refs_corr_prefix = ", a)') trim(refs_corr_prefix)
      write(iw,'("soln_ave_file    = ", a)') trim(soln_ave_file)

      input%soln_dir         = soln_dir
      input%refs_dir         = refs_dir
      input%soln_dist_prefix = soln_dist_prefix
      input%soln_corr_prefix = soln_corr_prefix
      input%refs_dist_prefix = refs_dist_prefix
      input%refs_corr_prefix = refs_corr_prefix
      input%soln_weight_file = soln_weight_file
      input%refs_weight_file = refs_weight_file
      input%soln_ave_file    = soln_ave_file
      input%cumulative_file  = cumulative_file

    end subroutine read_ctrl_fe_input

!-----------------------------------------------------------------------
    subroutine read_ctrl_option(iunit, option)
!-----------------------------------------------------------------------
      implicit none

      integer,        intent(in)  :: iunit
      type(s_option), intent(out) :: option

      real(8)                :: temperature
      integer                :: nsoln, nrefs, ndiv, ngroup, group_pick
      logical                :: merge_refs, use_ave_energy, use_self_energy
      logical                :: use_weight_file, large_energy_check
      logical                :: use_soln_corr, normalize, show_distribution
      logical                :: write_zero_shift, weight_to_sample
      logical                :: write_cumulative, solver_fallback
      character(len=MaxChar) :: solver, zero_shift, weight_function
      character(len=MaxChar) :: extrapolation, mesh_error_output
      integer                :: extrapolation_threshold_soln
      integer                :: extrapolation_threshold_refs
      integer                :: zero_threshold_soln, zero_threshold_refs
      integer                :: mesh_error_group_min, mesh_error_group_max
      real(8)                :: mesh_error_threshold, norm_error
      integer                :: norm_iteration_max, nbin_max
      real(8)                :: tiny
      integer                :: ierr

      namelist /option_param/ temperature, nsoln, nrefs, ndiv, ngroup,       &
                              group_pick, merge_refs, use_ave_energy,        &
                              use_self_energy, use_weight_file,              &
                              large_energy_check, use_soln_corr, normalize,  &
                              show_distribution, write_zero_shift,           &
                              weight_to_sample, write_cumulative, solver,    &
                              solver_fallback,                               &
                              zero_shift, weight_function, extrapolation,    &
                              extrapolation_threshold_soln,                  &
                              extrapolation_threshold_refs,                  &
                              zero_threshold_soln, zero_threshold_refs,      &
                              mesh_error_output, mesh_error_group_min,       &
                              mesh_error_group_max, mesh_error_threshold,    &
                              norm_error, norm_iteration_max, nbin_max, tiny


      temperature        = option%temperature
      nsoln              = option%nsoln
      nrefs              = option%nrefs
      ndiv               = option%ndiv
      ngroup             = option%ngroup
      group_pick         = option%group_pick
      merge_refs         = option%merge_refs
      use_ave_energy     = option%use_ave_energy
      use_self_energy    = option%use_self_energy
      use_weight_file    = option%use_weight_file
      large_energy_check = option%large_energy_check
      use_soln_corr      = option%use_soln_corr
      normalize          = option%normalize
      show_distribution  = option%show_distribution
      write_zero_shift   = option%write_zero_shift
      weight_to_sample   = option%weight_to_sample
      write_cumulative   = option%write_cumulative
      solver             = "REG"
      solver_fallback    = option%solver_fallback
      zero_shift         = "ECZR"
      weight_function    = "HARMONIC"
      extrapolation      = "LINEAR"
      mesh_error_output  = "CONDITIONAL"
      extrapolation_threshold_soln = option%extrapolation_threshold_soln
      extrapolation_threshold_refs = option%extrapolation_threshold_refs
      zero_threshold_soln          = option%zero_threshold_soln
      zero_threshold_refs          = option%zero_threshold_refs
      mesh_error_group_min = option%mesh_error_group_min
      mesh_error_group_max = option%mesh_error_group_max
      mesh_error_threshold = option%mesh_error_threshold
      norm_error           = option%norm_error
      norm_iteration_max   = option%norm_iteration_max
      nbin_max             = option%nbin_max
      tiny                 = option%tiny

      rewind iunit
      read(iunit, option_param, iostat = ierr)
      if (ierr > 0) then
        write(iw,'("Read_Ctrl_Option> Error in option_param.")')
        stop
      end if

      ! ERmod-style name 'orig' is the same as 'eczr'
      if (trim(toupper(zero_shift)) == "ORIG") zero_shift = "ECZR"

      write(iw,*)
      write(iw,'(">> Option section parameters")')
      write(iw,'("temperature        = ", f15.7)') temperature
      write(iw,'("nsoln, nrefs, ndiv = ", 3(i0,2x))') nsoln, nrefs, ndiv
      write(iw,'("ngroup, group_pick = ", 2(i0,2x))') ngroup, group_pick
      write(iw,'("merge_refs         = ", a)') get_tof(merge_refs)
      write(iw,'("use_ave_energy     = ", a)') get_tof(use_ave_energy)
      write(iw,'("use_self_energy    = ", a)') get_tof(use_self_energy)
      write(iw,'("large_energy_check = ", a)') get_tof(large_energy_check)
      write(iw,'("use_soln_corr      = ", a)') get_tof(use_soln_corr)
      write(iw,'("solver             = ", a)') trim(solver)
      write(iw,'("solver_fallback    = ", a)') get_tof(solver_fallback)
      write(iw,'("zero_shift         = ", a)') trim(zero_shift)
      write(iw,'("weight_function    = ", a)') trim(weight_function)
      write(iw,'("extrapolation      = ", a)') trim(extrapolation)

      option%solver = get_opt(solver, SolverTypes, ierr)
      call check_opt(ierr, "solver", solver)
      option%zero_shift = get_opt(zero_shift, ZeroShiftTypes, ierr)
      call check_opt(ierr, "zero_shift", zero_shift)
      option%weight_function = get_opt(weight_function, WeightTypes, ierr)
      call check_opt(ierr, "weight_function", weight_function)
      option%extrapolation = get_opt(extrapolation, ExtrapolationTypes, ierr)
      call check_opt(ierr, "extrapolation", extrapolation)
      option%mesh_error_output = get_opt(mesh_error_output, MeshErrorTypes, ierr)
      call check_opt(ierr, "mesh_error_output", mesh_error_output)

      option%temperature        = temperature
      option%nsoln              = nsoln
      option%nrefs              = nrefs
      option%ndiv               = ndiv
      option%ngroup             = ngroup
      option%group_pick         = group_pick
      option%merge_refs         = merge_refs
      option%use_ave_energy     = use_ave_energy
      option%use_self_energy    = use_self_energy
      option%use_weight_file    = use_weight_file
      option%large_energy_check = large_energy_check
      option%use_soln_corr      = use_soln_corr
      option%normalize          = normalize
      option%show_distribution  = show_distribution
      option%write_zero_shift   = write_zero_shift
      option%weight_to_sample   = weight_to_sample
      option%write_cumulative   = write_cumulative
      option%solver_fallback    = solver_fallback
      option%extrapolation_threshold_soln = extrapolation_threshold_soln
      option%extrapolation_threshold_refs = extrapolation_threshold_refs
      option%zero_threshold_soln          = zero_threshold_soln
      option%zero_threshold_refs          = zero_threshold_refs
      option%mesh_error_group_min = mesh_error_group_min
      option%mesh_error_group_max = mesh_error_group_max
      option%mesh_error_threshold = mesh_error_threshold
      option%norm_error           = norm_error
      option%norm_iteration_max   = norm_iteration_max
      option%nbin_max             = nbin_max
      option%tiny                 = tiny

    end subroutine read_ctrl_option

!-----------------------------------------------------------------------
    subroutine check_opt(ierr, name, val)
!-----------------------------------------------------------------------
      implicit none

      integer,      intent(in) :: ierr
      character(*), intent(in) :: name
      character(*), intent(in) :: val


      if (ierr /= 0) then
        write(iw,'("Read_Ctrl_Option> Error.")')
        write(iw,'(a," = ",a," is not available.")') trim(name), trim(val)
        stop
      end if

    end subroutine check_opt
!-----------------------------------------------------------------------

end module mod_ctrl
!=======================================================================
