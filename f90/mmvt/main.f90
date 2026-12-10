!=======================================================================
program main
!=======================================================================
!
!  MMVT: soft-wall Markovian Milestoning with Voronoi Tessellation
!
!=======================================================================
  use mod_const
  use mod_ctrl
  use mod_analyze

  type(s_input)  :: input
  type(s_output) :: output
  type(s_option) :: option

  call show_title
  call show_usage
  call read_ctrl  (input, output, option)
  call analyze    (input, output, option)
  call termination("MMVT Analysis")

end program main
!=======================================================================

!-----------------------------------------------------------------------
subroutine show_title
!-----------------------------------------------------------------------
  implicit none

  write(6,'("========================================================")')
  write(6,*)
  write(6,'("                      M  M  V  T")')
  write(6,*)
  write(6,'("   Markovian Milestoning with Voronoi Tessellation")')
  write(6,'("                 (soft-wall restraints)")')
  write(6,*)
  write(6,'("========================================================")')
  write(6,'("[References]")')
  write(6,'("E. Vanden-Eijnden and M. Venturoli, J. Chem. Phys. 130, 194101 (2009).")')
  write(6,'("L. Maragliano, E. Vanden-Eijnden, and B. Roux,")')
  write(6,'("  J. Chem. Theory Comput. 5, 2589 (2009).")')
  write(6,'("D. Ray, S. E. Stone, and I. Andricioaei,")')
  write(6,'("  J. Chem. Theory Comput. 18, 79 (2022).")')
  write(6,*)

end subroutine show_title
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
subroutine show_usage
!-----------------------------------------------------------------------
  use mod_const

  implicit none

  character(len=MaxChar) :: f_ctrl


  call getarg(1, f_ctrl)

  if (trim(f_ctrl) == "-h") then
    write(iw,'("&input_param")')
    write(iw,'(" fcv      = ""cvdata1"" ""cvdata2"" ! CV time series (TIMESERIES) or *.mmvthist (HISTOGRAM)")')
    write(iw,'(" flist_cv = ""list""   ! file list (either fcv or flist_cv)")')
    write(iw,'(" f_unperturbed_id = ""funp"" ! cell ID of each CV file (1st column; TIMESERIES)")')
    write(iw,'("/")')
    write(iw,'("&output_param")')
    write(iw,'(" fhead = ""output""    ! header of output files")')
    write(iw,'("/")')
    write(iw,'("&option_param")')
    write(iw,'(" input_type         = ""TIMESERIES"" ! TIMESERIES or HISTOGRAM")')
    write(iw,'(" output_histogram   = .false.     ! write <fhead>.mmvthist (TIMESERIES: then stop)")')
    write(iw,'(" unperturbed_id     = 2           ! cell ID for all CV files (alternative)")')
    write(iw,'(" nstate             = 4           ! # of Voronoi cells")')
    write(iw,'(" ndim               = 1           ! # of CV dimensions")')
    write(iw,'(" dt                 = 0.1         ! time interval of CV records")')
    write(iw,'(" t_sparse           = 0.1         ! record stride used for counting (default: dt)")')
    write(iw,'(" t_range            = 100.0       ! range of time-resolved kernel (<=0: off)")')
    write(iw,'(" time_unit          = ""PS""        ! FS, PS, NS, US, MS, S")')
    write(iw,'(" length_unit        = ""ANGSTROM""  ! ANGSTROM or NM")')
    write(iw,'(" temperature        = 298.0")')
    write(iw,'(" calc_rate          = .true.      ! MFPT, k_off, committor, k_on")')
    write(iw,'(" bound_milestones   = 1 2         ! pairs of cell IDs (1D default: innermost)")')
    write(iw,'(" unbound_milestones = 3 4         ! pairs of cell IDs (1D default: outermost)")')
    write(iw,'(" diffusion_coef     = 1.0d-5      ! relative diffusion coef. [cm^2/s] (<=0: no k_on)")')
    write(iw,'(" kon_type           = ""NAM""       ! NAM, CK, or SMOL (= eq. 22 of M-WEM)")')
    write(iw,'(" b_milestone        = 2 3         ! b-surface (1D default: 2nd outermost)")')
    write(iw,'(" q_milestone        = 3 4         ! q-surface for NAM (1D default: outermost)")')
    write(iw,'(" inner_milestone    = 1 2         ! for SMOL/CK (1D default: next inner of b)")')
    write(iw,'(" v_inner_cell       = -1.0        ! CK: volume of cell between inner & b (1D: shell)")')
    write(iw,'(" r_b                = -1.0        ! radius of b (1D: taken from &state)")')
    write(iw,'(" r_q                = -1.0        ! radius of q (1D: taken from &state)")')
    write(iw,'(" surface_coverage   = 1.0         ! alpha in M-WEM (eq. 19)")')
    write(iw,'(" radial_pmf         = .false.     ! also output -kTln(pi/V_shell) (1D)")')
    write(iw,'(" max_neighbors      = 10          ! max # of neighboring cells of each cell")')
    write(iw,'("/")')
    write(iw,*)
    write(iw,'("&state")')
    write(iw,'(" 0.0   2.0     ! Cell 1 (lower upper of CV1 [, CV2, ...]; extra columns are ignored)")')
    write(iw,'(" 2.0   3.5     ! Cell 2")')
    write(iw,'(" 3.5   4.0     ! Cell 3")')
    write(iw,'(" 4.0   1.0d10  ! Cell 4")')
    write(iw,'("/")')
    stop
  end if

end subroutine show_usage
!-----------------------------------------------------------------------
