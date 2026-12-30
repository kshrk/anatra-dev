!=======================================================================
module mod_ctrl
!=======================================================================
!
!  Control-file reader for MMVT
!  (Markovian Milestoning with Voronoi Tessellation, soft-wall type)
!
!  This module is independent of the IEPDYN program.
!  Only the common ANATRA library (mod_util, mod_const, mod_input,
!  mod_output, mod_cv) is used.
!
!=======================================================================
  use mod_util
  use mod_const
  use mod_input
  use mod_output
  use mod_cv
  implicit none

  ! constants
  !
  integer,      parameter, public :: MaxCells     = 1000
  integer,      parameter, public :: MaxPairs     = 100
  integer,      parameter, public :: NotSpecified = -100

  integer,      parameter, public :: InputTypeTimeSeries = 1
  integer,      parameter, public :: InputTypeHistogram  = 2
  character(*), parameter, public :: InputTypes(2) = (/'TIMESERIES', &
                                                       'HISTOGRAM '/)

  integer,      parameter, public :: KonTypeNAM  = 1
  integer,      parameter, public :: KonTypeSMOL = 2
  integer,      parameter, public :: KonTypeCK   = 3
  character(*), parameter, public :: KonTypeNames(3) = (/'NAM ', &
                                                     'SMOL', &
                                                     'CK  '/)

  integer,      parameter, public :: TimeUnitFS = 1
  integer,      parameter, public :: TimeUnitPS = 2
  integer,      parameter, public :: TimeUnitNS = 3
  integer,      parameter, public :: TimeUnitUS = 4
  integer,      parameter, public :: TimeUnitMS = 5
  integer,      parameter, public :: TimeUnitS  = 6
  character(*), parameter, public :: TimeUnitNames(6) = (/'FS', 'PS', 'NS', &
                                                      'US', 'MS', 'S '/)
  real(8),      parameter, public :: TimeUnitToSec(6) = (/1.0d-15, 1.0d-12, &
                                                          1.0d-9,  1.0d-6,  &
                                                          1.0d-3,  1.0d0/)

  integer,      parameter, public :: LenUnitAngs = 1
  integer,      parameter, public :: LenUnitNm   = 2
  character(*), parameter, public :: LenUnitNames(2) = (/'ANGSTROM', &
                                                     'NM      '/)
  real(8),      parameter, public :: LenUnitToCm(2) = (/1.0d-8, 1.0d-7/)

  ! structures
  !
  type :: s_option

    ! mode
    !
    integer :: input_type        = InputTypeTimeSeries
    logical :: output_histogram  = .false.
    logical :: calc_rate         = .true.

    ! cell (Voronoi cell) definition
    !
    integer :: ncell             = NotSpecified
    integer :: ndim              = NotSpecified
    integer :: max_neighbors     = 10
    real(8), allocatable :: cell_def(:, :, :)  ! (2, ndim, ncell)

    ! cell IDs of each time series
    !
    character(len=MaxChar) :: f_unperturbed_id  = ''
    integer                :: unperturbed_id    = NotSpecified
    logical                :: is_funp_specified = .false.

    ! time grid
    !
    real(8) :: dt                = -1.0d0
    real(8) :: t_sparse          = -1.0d0
    real(8) :: t_range           = -1.0d0
    real(8) :: dt_out            =  0.0d0
    integer :: nt_sparse         =  1
    integer :: nt_range          =  0

    ! units & thermodynamic condition
    !
    integer :: time_unit         = TimeUnitPS
    integer :: length_unit       = LenUnitAngs
    real(8) :: temperature       = 298.0d0

    ! milestones used for kinetic analysis
    ! (each milestone is specified by a pair of the adjacent cell IDs)
    !
    integer :: nbound            = 0
    integer :: nunbound          = 0
    integer :: bound_milestones  (2, MaxPairs)
    integer :: unbound_milestones(2, MaxPairs)

    ! association rate constant
    !
    integer :: kon_type          = KonTypeNAM
    real(8) :: diffusion_coef    = -1.0d0   ! cm^2 s^-1
    real(8) :: surface_coverage  =  1.0d0
    integer :: b_milestone(2)    = NotSpecified
    integer :: q_milestone(2)    = NotSpecified
    integer :: inner_milestone(2)= NotSpecified
    real(8) :: r_b               = -1.0d0
    real(8) :: r_q               = -1.0d0
    real(8) :: v_inner_cell      = -1.0d0   ! volume of the cell inside b (CK, ndim > 1)

    ! output
    !
    logical :: radial_pmf        = .false.

  end type s_option

  ! subroutines
  !
  public  :: read_ctrl
  private :: read_ctrl_option
  private :: read_ctrl_state
  private :: show_input
  private :: show_output
  private :: count_pairs

  contains

!-----------------------------------------------------------------------
    subroutine read_ctrl(input, output, option)
!-----------------------------------------------------------------------
      implicit none

      type(s_input),  intent(out) :: input
      type(s_output), intent(out) :: output
      type(s_option), intent(out) :: option

      integer                :: io
      character(len=MaxChar) :: f_ctrl


      call getarg(1, f_ctrl)

      write(iw,*)
      write(iw,'("Read_Ctrl> Reading parameters from ", a)') trim(f_ctrl)
      call open_file        (f_ctrl, io, stat = 'old')
      call read_ctrl_input  (io, input)
      call show_input       (input)
      call read_ctrl_output (io, output)
      call show_output      (output)
      call read_ctrl_option (io, option)
      call read_ctrl_state  (io, option)
      close(io)

    end subroutine read_ctrl
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine read_ctrl_option(io, option)
!-----------------------------------------------------------------------
      implicit none

      integer,        intent(in)    :: io
      type(s_option), intent(inout) :: option

      character(len=MaxChar) :: input_type        = 'TIMESERIES'
      character(len=MaxChar) :: kon_type          = 'NAM'
      character(len=MaxChar) :: time_unit         = 'PS'
      character(len=MaxChar) :: length_unit       = 'ANGSTROM'
      character(len=MaxChar) :: f_unperturbed_id  = ''
      logical                :: output_histogram  = .false.
      logical                :: calc_rate         = .true.
      logical                :: radial_pmf        = .false.
      integer                :: nstate            = NotSpecified
      integer                :: ndim              = 1
      integer                :: nmol              = 1
      integer                :: max_neighbors     = 10
      integer                :: unperturbed_id    = NotSpecified
      real(8)                :: dt                = -1.0d0
      real(8)                :: t_sparse          = -1.0d0
      real(8)                :: t_range           = -1.0d0
      real(8)                :: temperature       = 298.0d0
      real(8)                :: diffusion_coef    = -1.0d0
      real(8)                :: surface_coverage  =  1.0d0
      real(8)                :: r_b               = -1.0d0
      real(8)                :: r_q               = -1.0d0
      real(8)                :: v_inner_cell      = -1.0d0
      integer                :: bound_milestones  (2 * MaxPairs)
      integer                :: unbound_milestones(2 * MaxPairs)
      integer                :: b_milestone(2)
      integer                :: q_milestone(2)
      integer                :: inner_milestone(2)

      integer :: iopt, ierr, i

      namelist /option_param/   &
        input_type,             &
        output_histogram,       &
        calc_rate,              &
        radial_pmf,             &
        f_unperturbed_id,       &
        unperturbed_id,         &
        nstate,                 &
        ndim,                   &
        nmol,                   &
        max_neighbors,          &
        dt,                     &
        t_sparse,               &
        t_range,                &
        time_unit,              &
        length_unit,            &
        temperature,            &
        bound_milestones,       &
        unbound_milestones,     &
        kon_type,               &
        diffusion_coef,         &
        surface_coverage,       &
        b_milestone,            &
        q_milestone,            &
        inner_milestone,        &
        r_b,                    &
        r_q,                    &
        v_inner_cell


      bound_milestones   = NotSpecified
      unbound_milestones = NotSpecified
      b_milestone        = NotSpecified
      q_milestone        = NotSpecified
      inner_milestone    = NotSpecified

      rewind io
      read(io, option_param)

      ! Check & convert
      !
      if (nstate == NotSpecified) then
        write(iw,'("Read_Ctrl_Option> Error. nstate (# of Voronoi cells) should be specified.")')
        stop
      end if

      if (nstate > MaxCells) then
        write(iw,'("Read_Ctrl_Option> Error. nstate should be <= ", i0)') MaxCells
        stop
      end if

      if (nmol /= 1) then
        write(iw,'("Read_Ctrl_Option> Error. nmol should be 1 in MMVT.")')
        stop
      end if

      if (dt <= 0.0d0) then
        write(iw,'("Read_Ctrl_Option> Error. dt should be specified (> 0).")')
        stop
      end if

      iopt = get_opt(input_type, InputTypes, ierr)
      if (ierr /= 0) then
        write(iw,'("Read_Ctrl_Option> Error. input_type = ",a," is not available.")') &
          trim(input_type)
        stop
      end if
      option%input_type = iopt

      ! "MWEM" is accepted as an alias of "SMOL" (backward compatibility)
      if (trim(adjustl(toupper(kon_type))) == 'MWEM') then
        write(iw,'("Read_Ctrl_Option> kon_type = MWEM is renamed to SMOL. SMOL is used.")')
        kon_type = 'SMOL'
      end if

      iopt = get_opt(kon_type, KonTypeNames, ierr)
      if (ierr /= 0) then
        write(iw,'("Read_Ctrl_Option> Error. kon_type = ",a," is not available.")') &
          trim(kon_type)
        stop
      end if
      option%kon_type = iopt

      iopt = get_opt(time_unit, TimeUnitNames, ierr)
      if (ierr /= 0) then
        write(iw,'("Read_Ctrl_Option> Error. time_unit = ",a," is not available.")') &
          trim(time_unit)
        stop
      end if
      option%time_unit = iopt

      iopt = get_opt(length_unit, LenUnitNames, ierr)
      if (ierr /= 0) then
        write(iw,'("Read_Ctrl_Option> Error. length_unit = ",a," is not available.")') &
          trim(length_unit)
        stop
      end if
      option%length_unit = iopt

      if (option%input_type == InputTypeTimeSeries) then
        if (trim(f_unperturbed_id) == '' .and. unperturbed_id == NotSpecified) then
          write(iw,'("Read_Ctrl_Option> Error.")')
          write(iw,'("f_unperturbed_id or unperturbed_id should be specified &
                     &for input_type = TIMESERIES")')
          write(iw,'("(cell ID in which each trajectory is confined)")')
          stop
        end if
      end if

      option%output_histogram  = output_histogram
      option%calc_rate         = calc_rate
      option%radial_pmf        = radial_pmf
      option%f_unperturbed_id  = f_unperturbed_id
      option%unperturbed_id    = unperturbed_id
      option%is_funp_specified = (trim(f_unperturbed_id) /= '')
      option%ncell             = nstate
      option%ndim              = ndim
      option%max_neighbors     = max_neighbors
      option%dt                = dt
      option%t_sparse          = t_sparse
      option%t_range           = t_range
      option%temperature       = temperature
      option%diffusion_coef    = diffusion_coef
      option%surface_coverage  = surface_coverage
      option%r_b               = r_b
      option%r_q               = r_q
      option%v_inner_cell      = v_inner_cell
      option%b_milestone       = b_milestone
      option%q_milestone       = q_milestone
      option%inner_milestone   = inner_milestone

      call count_pairs('bound_milestones',   bound_milestones,   &
                       option%bound_milestones,   option%nbound)
      call count_pairs('unbound_milestones', unbound_milestones, &
                       option%unbound_milestones, option%nunbound)

      ! Time grid
      !
      if (option%t_sparse <= 0.0d0) option%t_sparse = option%dt
      option%nt_sparse = max(1, nint(option%t_sparse / option%dt))
      option%dt_out    = option%dt * option%nt_sparse
      if (option%t_range > 0.0d0) then
        option%nt_range = nint(option%t_range / option%dt_out)
      else
        option%nt_range = 0
      end if

      ! Show
      !
      write(iw,*)
      write(iw,'(">> Option section parameters")')
      write(iw,'("input_type           = ", a)')      trim(InputTypes(option%input_type))
      write(iw,'("output_histogram     = ", a)')      get_tof(output_histogram)
      write(iw,'("calc_rate            = ", a)')      get_tof(calc_rate)
      if (option%is_funp_specified) then
        write(iw,'("f_unperturbed_id     = ", a)')    trim(f_unperturbed_id)
      else if (unperturbed_id /= NotSpecified) then
        write(iw,'("unperturbed_id       = ", i0)')   unperturbed_id
      end if
      write(iw,'("nstate (# of cells)  = ", i0)')     nstate
      write(iw,'("ndim                 = ", i0)')     ndim
      write(iw,'("dt                   = ", es15.7)') option%dt
      write(iw,'("t_sparse             = ", es15.7)') option%t_sparse
      write(iw,'("dt_out               = ", es15.7)') option%dt_out
      write(iw,'("t_range              = ", es15.7, &
                 &"  (time-resolved kernel; <= 0: not computed)")') option%t_range
      write(iw,'("time_unit            = ", a)')      trim(TimeUnitNames(option%time_unit))
      write(iw,'("length_unit          = ", a)')      trim(LenUnitNames(option%length_unit))
      write(iw,'("temperature          = ", f15.5)')  temperature
      write(iw,'("kon_type             = ", a)')      trim(KonTypeNames(option%kon_type))
      write(iw,'("diffusion_coef       = ", es15.7, " cm^2/s")') diffusion_coef
      write(iw,'("surface_coverage     = ", f15.7)')  surface_coverage
      do i = 1, option%nbound
        write(iw,'("bound_milestones     : ", i0, " - ", i0)') option%bound_milestones(:, i)
      end do
      do i = 1, option%nunbound
        write(iw,'("unbound_milestones   : ", i0, " - ", i0)') option%unbound_milestones(:, i)
      end do
      if (b_milestone(1) /= NotSpecified) &
        write(iw,'("b_milestone          : ", i0, " - ", i0)') b_milestone
      if (q_milestone(1) /= NotSpecified) &
        write(iw,'("q_milestone          : ", i0, " - ", i0)') q_milestone
      if (inner_milestone(1) /= NotSpecified) &
        write(iw,'("inner_milestone      : ", i0, " - ", i0)') inner_milestone

      allocate(option%cell_def(2, ndim, nstate))

    end subroutine read_ctrl_option
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine count_pairs(name, flat, pairs, npair)
!-----------------------------------------------------------------------
      implicit none

      character(*), intent(in)  :: name
      integer,      intent(in)  :: flat(2 * MaxPairs)
      integer,      intent(out) :: pairs(2, MaxPairs)
      integer,      intent(out) :: npair

      integer :: i, n


      n = 0
      do i = 1, 2 * MaxPairs
        if (flat(i) == NotSpecified) exit
        n = n + 1
      end do

      if (mod(n, 2) /= 0) then
        write(iw,'("Read_Ctrl_Option> Error. ", a, &
                   &" should be given as pairs of cell IDs.")') trim(name)
        stop
      end if

      npair = n / 2
      pairs = NotSpecified
      do i = 1, npair
        pairs(1, i) = flat(2 * i - 1)
        pairs(2, i) = flat(2 * i)
      end do

    end subroutine count_pairs
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine read_ctrl_state(io, option)
!-----------------------------------------------------------------------
!
!     &state section (same format as IEPDYN):
!       lower(CV1) upper(CV1) ... lower(CVndim) upper(CVndim) [weight]
!     The final weight column is optional and is ignored in MMVT.
!
      implicit none

      integer,        intent(in)    :: io
      type(s_option), intent(inout) :: option

      character(len=MaxChar) :: line, cdum
      integer :: icell, idm, imm, ierr


      call seek_line(io, '&state', ierr)
      if (ierr /= 0) then
        write(iw,'("Read_Ctrl_State> Error. &state section is not found.")')
        stop
      end if

      icell = 0
      option%cell_def = 0.0d0
      do while (.true.)
        read(io,'(a)', end = 100) line
        cdum = adjustl(line)
        if (cdum(1:1) == '/') exit
        if (cdum(1:1) == '#' .or. cdum(1:1) == '!' .or. trim(cdum) == '') cycle
        icell = icell + 1
        read(line,*) ((option%cell_def(imm, idm, icell), imm = 1, 2), &
                       idm = 1, option%ndim)
        if (icell == option%ncell) exit
      end do
100   continue

      if (icell /= option%ncell) then
        write(iw,'("Read_Ctrl_State> Error. # of cells in &state (", i0, &
                   &") is not consistent with nstate (", i0, ")")') icell, option%ncell
        stop
      end if

      write(iw,*)
      write(iw,'("Read_Ctrl_State> Voronoi cells are defined as")')
      do icell = 1, option%ncell
        write(iw,'("Cell ", i5)') icell
        do idm = 1, option%ndim
          write(iw,'("  component ", i5, " : ", es15.7, " <===> ", es15.7)') &
            idm, option%cell_def(1, idm, icell), option%cell_def(2, idm, icell)
        end do
      end do
      write(iw,*)

    end subroutine read_ctrl_state
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine show_input(input)
!-----------------------------------------------------------------------
      implicit none

      type(s_input), intent(in) :: input

      integer :: i


      if (input%ncv == 0) then
        write(iw,'("Error. fcv or flist_cv should be specified.")')
        stop
      end if

      write(iw,*)
      write(iw,'(">> Input section parameters")')
      if (input%ncv <= 20) then
        do i = 1, input%ncv
          write(iw,'("fcv", 3x, i0, 3x, " = ", a)') i, trim(input%fcv(i))
        end do
      else
        do i = 1, 5
          write(iw,'("fcv", 3x, i0, 3x, " = ", a)') i, trim(input%fcv(i))
        end do
        write(iw,'(" ... skipped ...")')
        do i = input%ncv - 4, input%ncv
          write(iw,'("fcv", 3x, i0, 3x, " = ", a)') i, trim(input%fcv(i))
        end do
      end if

    end subroutine show_input
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine show_output(output)
!-----------------------------------------------------------------------
      implicit none

      type(s_output), intent(in) :: output


      if (trim(output%fhead) == '') then
        write(iw,'("Error. fhead should be specified.")')
        stop
      end if

      write(iw,*)
      write(iw,'(">> Output section parameters")')
      write(iw,'("fhead          = ", a)') trim(output%fhead)

    end subroutine show_output
!-----------------------------------------------------------------------

end module mod_ctrl
!=======================================================================
