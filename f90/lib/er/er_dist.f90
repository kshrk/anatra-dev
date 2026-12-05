!-------------------------------------------------------------------------------
!
!  Module   mod_er_dist
!    Energy distribution functions in the energy-representation (ER) method
!    and their output in the ERmod format
!
!    The accumulation and output follow update_histogram / engstore in
!    engproc.F90 of ERmod 1.0.4. The output files are
!      solution  : engsln.XX, aveuv.tt, weight_soln, uvrange.tt
!      reference : engref.XX, corref.XX, weight_refs, uvrange.tt
!    (XX = 01, 02, ... or "tt" when the number of divisions is 1)
!
!    For the ER-OR method (use_eror in the ERmod version of eror-bfe), the
!    solution configurations in the OR state are also accumulated: a
!    configuration is in the OR state when all the energy bins occupied by
!    its instantaneous distribution have nonzero density in the reference
!    system (engref). The output files are
!      engovl.XX, avovl.tt, Prob_Result
!
!    (c) Copyright 2026 Osaka Univ. All rights reserved.
!
!-------------------------------------------------------------------------------
module mod_er_dist

  use mod_util
  use mod_const
  use mod_er_mesh

  implicit none

  ! constants
  !
  real(8), parameter :: GasConstant    = 8.314510d-3  ! kJ/mol/K (as ERmod)
  real(8), parameter :: CalPerJoule    = 4.184d0
  integer, parameter :: DivisionMax    = 99

  ! structures
  !
  type :: s_er_dist
    logical              :: is_soln          = .true.
    logical              :: use_self_weight  = .false.  ! wgtslf in ERmod
    logical              :: calc_correlation = .false.  ! corrcal in ERmod
    integer              :: nspecies         = 0
    integer              :: nbin             = 0
    integer              :: ndiv             = 1
    real(8)              :: kT               = 0.0d0    ! kcal/mol

    ! accumulated within one division
    real(8), allocatable :: density(:)          ! edens
    real(8), allocatable :: correlation(:, :)   ! ecorr
    real(8), allocatable :: uv_sum(:)           ! slnuv
    real(8)              :: norm         = 0.0d0  ! engnorm
    real(8)              :: nsample      = 0.0d0  ! engsmpl
    real(8)              :: norm_noself  = 0.0d0  ! avslf

    ! accumulated over the whole calculation
    real(8)              :: self_offset  = 0.0d0  ! voffset
    logical              :: is_offset_set = .false.
    real(8), allocatable :: uv_min(:)           ! (0:nspecies)
    real(8), allocatable :: uv_max(:)           ! (0:nspecies)
    real(8), allocatable :: weight_div(:, :)    ! avediv (ndiv, 2)
    real(8), allocatable :: uv_ave_div(:, :)    ! aveuv  (ndiv, nspecies)

    ! work arrays for the instantaneous histogram
    integer, allocatable :: count(:)
    integer, allocatable :: occupied(:)

    ! OR state (ER-OR method; solution only)
    logical              :: calc_or_state = .false.
    logical, allocatable :: refs_nonzero(:)     ! (nbin) .not. zerodns_crd
    real(8), allocatable :: density_or(:)       ! edovlp
    real(8), allocatable :: uv_sum_or(:)        ! uvovlp
    real(8)              :: norm_or      = 0.0d0  ! norm_ovlp (per division)
    real(8)              :: weight_total = 0.0d0  ! soln_total (whole run)
    real(8)              :: weight_or    = 0.0d0  ! soln_ovlp  (whole run)
    real(8), allocatable :: uv_ave_or_div(:, :) ! avovlp (ndiv, nspecies)

    ! directory of the output files
    character(len=MaxChar) :: output_dir = "./"
  end type s_er_dist

  ! subroutines
  !
  public :: get_kT
  public :: setup_er_dist
  public :: setup_er_output_dir
  public :: er_output_path
  public :: setup_er_dist_or
  public :: clear_er_dist
  public :: add_er_sample
  public :: store_er_dist
  public :: finalize_er_dist
  public :: get_division_suffix

  contains

!-------------------------------------------------------------------------------
    function get_kT(temperature) result(kT)
!-------------------------------------------------------------------------------
      implicit none

      real(8), intent(in) :: temperature
      real(8)             :: kT

      kT = temperature * GasConstant / CalPerJoule

    end function get_kT

!-------------------------------------------------------------------------------
    subroutine setup_er_dist(mesh, ndiv, temperature, is_soln, &
                             use_self_weight, calc_correlation, dist, &
                             output_dir)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_mesh), intent(in)  :: mesh
      integer,         intent(in)  :: ndiv
      real(8),         intent(in)  :: temperature
      logical,         intent(in)  :: is_soln
      logical,         intent(in)  :: use_self_weight
      logical,         intent(in)  :: calc_correlation
      type(s_er_dist), intent(out) :: dist
      character(*), optional, intent(in) :: output_dir


      if (ndiv > DivisionMax) then
        write(iw,'("Setup_ER_Dist> Error.")')
        write(iw,'("Number of divisions should be <= ", i0)') DivisionMax
        stop
      end if

      if (present(output_dir)) dist%output_dir = output_dir

      dist%is_soln          = is_soln
      dist%use_self_weight  = use_self_weight
      dist%calc_correlation = calc_correlation
      dist%nspecies         = mesh%nspecies
      dist%nbin             = mesh%nbin
      dist%ndiv             = ndiv
      dist%kT               = get_kT(temperature)

      allocate(dist%density(mesh%nbin))
      allocate(dist%uv_sum (mesh%nspecies))
      if (calc_correlation) allocate(dist%correlation(mesh%nbin, mesh%nbin))

      allocate(dist%uv_min    (0:mesh%nspecies))
      allocate(dist%uv_max    (0:mesh%nspecies))
      allocate(dist%weight_div(ndiv, 2))
      allocate(dist%uv_ave_div(ndiv, mesh%nspecies))
      allocate(dist%count     (mesh%nbin))
      allocate(dist%occupied  (mesh%nbin))

      dist%uv_min     =   huge(1.0d0)
      dist%uv_max     = - huge(1.0d0)
      dist%weight_div = 0.0d0
      dist%uv_ave_div = 0.0d0
      dist%count      = 0
      dist%self_offset   = - huge(1.0d0)
      dist%is_offset_set = .false.

      call clear_er_dist(dist)

    end subroutine setup_er_dist

!-------------------------------------------------------------------------------
    subroutine clear_er_dist(dist)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_dist), intent(inout) :: dist


      dist%density = 0.0d0
      dist%uv_sum  = 0.0d0
      if (dist%calc_correlation) dist%correlation = 0.0d0
      dist%norm        = 0.0d0
      dist%nsample     = 0.0d0
      dist%norm_noself = 0.0d0

      if (dist%calc_or_state) then
        dist%density_or = 0.0d0
        dist%uv_sum_or  = 0.0d0
        dist%norm_or    = 0.0d0
      end if

    end subroutine clear_er_dist

!-------------------------------------------------------------------------------
    subroutine setup_er_dist_or(mesh, refs_prefix, dist)
!-------------------------------------------------------------------------------
!     bins with nonzero density in the reference system, read from
!     refs_prefix.tt or, if it does not exist, from all of refs_prefix.01,
!     refs_prefix.02, ... (as refs_filename in the ERmod version of eror-bfe)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_mesh), intent(in)    :: mesh
      character(*),    intent(in)    :: refs_prefix
      type(s_er_dist), intent(inout) :: dist

      real(8), parameter     :: DensityTiny = 1.0d-30   ! tiny in ERmod

      character(len=MaxChar) :: fname
      character(len=3)       :: suffix
      integer                :: io, ibin, ifile, ispec, nfile, ierr, ispec_mesh
      real(8)                :: left, middle, ratio
      real(8)                :: left_mesh, middle_mesh, inv_width_mesh
      logical                :: is_exist


      if (.not. dist%is_soln) then
        write(iw,'("Setup_ER_Dist_OR> Error.")')
        write(iw,'("The OR state is available only for the solution system.")')
        stop
      end if

      dist%calc_or_state = .true.
      allocate(dist%refs_nonzero (mesh%nbin))
      allocate(dist%density_or   (mesh%nbin))
      allocate(dist%uv_sum_or    (mesh%nspecies))
      allocate(dist%uv_ave_or_div(dist%ndiv, mesh%nspecies))
      dist%refs_nonzero  = .false.
      dist%uv_ave_or_div = 0.0d0
      dist%weight_total  = 0.0d0
      dist%weight_or     = 0.0d0
      call clear_er_dist(dist)

      nfile = 0
      do ifile = 0, DivisionMax
        if (ifile == 0) then
          fname = trim(refs_prefix) // ".tt"
        else
          write(suffix,'(".",i2.2)') ifile
          fname = trim(refs_prefix) // suffix
        end if

        inquire(file = trim(fname), exist = is_exist)
        if (.not. is_exist) cycle

        call open_file(fname, io, stat = 'old')
        read(io, *)                          ! comment line
        do ibin = 1, mesh%nbin
          read(io, *, iostat = ierr) left, middle, ispec, ratio
          if (ierr /= 0) then
            write(iw,'("Setup_ER_Dist_OR> Error.")')
            write(iw,'("Failed to read bin ",i0," of ",a)') ibin, trim(fname)
            stop
          end if
          call get_bin_info(mesh, ibin, left_mesh, middle_mesh, inv_width_mesh, &
                            ispec_mesh)
          if (ispec /= ispec_mesh) then
            write(iw,'("Setup_ER_Dist_OR> Error.")')
            write(iw,'("Energy mesh of ",a," differs from that of this ", &
                       &"calculation (bin ",i0,").")') trim(fname), ibin
            write(iw,'("Use the same hist_param as the reference system.")')
            stop
          end if
          if (ratio > DensityTiny) dist%refs_nonzero(ibin) = .true.
        end do
        close(io)

        nfile = nfile + 1
        write(iw,'("Setup_ER_Dist_OR> Reference distribution: ",a)') trim(fname)

        ! refs_prefix.tt is used alone, as in ERmod
        if (ifile == 0) exit
      end do

      if (nfile == 0) then
        write(iw,'("Setup_ER_Dist_OR> Error.")')
        write(iw,'("No reference distribution is found: ",a,".tt or ", &
                   &a,".01, .02, ...")') trim(refs_prefix), trim(refs_prefix)
        stop
      end if

      write(iw,'("Setup_ER_Dist_OR> Bins with nonzero reference density = ", &
                 &i0," / ",i0)') count(dist%refs_nonzero), mesh%nbin

    end subroutine setup_er_dist_or

!-------------------------------------------------------------------------------
    subroutine add_er_sample(mesh, mol_species, exclude_mol, uvengy, eself, &
                             weight, dist, uv_species)
!-------------------------------------------------------------------------------
!     add one solute configuration to the distributions (update_histogram)
!       uvengy(imol)   : solute-solvent pair energy of molecule imol
!       mol_species(:) : solvent species of each molecule
!       exclude_mol    : molecule not counted (the solute itself, 0: none)
!       eself          : solute self energy
!       weight         : weight of the configuration (system x solute x NPT)
!       uv_species     : (out) sum of pair energies for each species
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_mesh), intent(in)    :: mesh
      integer,         intent(in)    :: mol_species(:)
      integer,         intent(in)    :: exclude_mol
      real(8),         intent(in)    :: uvengy(:)
      real(8),         intent(in)    :: eself
      real(8),         intent(in)    :: weight
      type(s_er_dist), intent(inout) :: dist
      real(8),         intent(out)   :: uv_species(:)

      integer :: imol, ispec, ibin, jbin, iocc, jocc, nocc
      real(8) :: self_factor, sample_weight


      ! weight by the self energy
      !
      self_factor = 1.0d0
      if (dist%use_self_weight) then
        if (.not. dist%is_offset_set) then
          dist%self_offset   = eself
          dist%is_offset_set = .true.
        end if
        if (dist%is_soln) then
          self_factor = exp(  (eself - dist%self_offset) / dist%kT)
        else
          self_factor = exp(- (eself - dist%self_offset) / dist%kT)
        end if
      end if

      sample_weight    = self_factor * weight
      dist%norm        = dist%norm        + sample_weight
      dist%nsample     = dist%nsample     + 1.0d0
      dist%norm_noself = dist%norm_noself + weight

      dist%uv_min(SpeciesSelf) = min(dist%uv_min(SpeciesSelf), eself)
      dist%uv_max(SpeciesSelf) = max(dist%uv_max(SpeciesSelf), eself)

      ! instantaneous histogram
      !
      uv_species(1:dist%nspecies) = 0.0d0
      nocc = 0
      do imol = 1, size(mol_species)
        if (imol == exclude_mol) cycle
        ispec = mol_species(imol)
        ibin  = get_bin_index(mesh, ispec, uvengy(imol), dist%is_soln)

        if (dist%count(ibin) == 0) then
          nocc = nocc + 1
          dist%occupied(nocc) = ibin
        end if
        dist%count(ibin)  = dist%count(ibin) + 1
        uv_species(ispec) = uv_species(ispec) + uvengy(imol)

        dist%uv_min(ispec) = min(dist%uv_min(ispec), uvengy(imol))
        dist%uv_max(ispec) = max(dist%uv_max(ispec), uvengy(imol))
      end do

      if (dist%is_soln) then
        dist%uv_sum(1:dist%nspecies) = dist%uv_sum(1:dist%nspecies) &
                                     + uv_species(1:dist%nspecies) * sample_weight
      end if

      ! OR state: every occupied bin has nonzero reference density
      !
      if (dist%calc_or_state) then
        dist%weight_total = dist%weight_total + sample_weight
        if (all(dist%refs_nonzero(dist%occupied(1:nocc)))) then
          dist%weight_or = dist%weight_or + sample_weight
          dist%norm_or   = dist%norm_or   + sample_weight
          do iocc = 1, nocc
            ibin = dist%occupied(iocc)
            dist%density_or(ibin) = dist%density_or(ibin) &
                                  + sample_weight * dble(dist%count(ibin))
          end do
          dist%uv_sum_or(1:dist%nspecies) = dist%uv_sum_or(1:dist%nspecies) &
                                + uv_species(1:dist%nspecies) * sample_weight
        end if
      end if

      do iocc = 1, nocc
        ibin = dist%occupied(iocc)
        dist%density(ibin) = dist%density(ibin) &
                           + sample_weight * dble(dist%count(ibin))
      end do

      if (dist%calc_correlation) then
        do iocc = 1, nocc
          ibin = dist%occupied(iocc)
          do jocc = 1, nocc
            jbin = dist%occupied(jocc)
            dist%correlation(jbin, ibin) = dist%correlation(jbin, ibin) &
              + sample_weight * dble(dist%count(ibin)) * dble(dist%count(jbin))
          end do
        end do
      end if

      do iocc = 1, nocc
        dist%count(dist%occupied(iocc)) = 0
      end do

    end subroutine add_er_sample

!-------------------------------------------------------------------------------
    subroutine store_er_dist(mesh, idiv, dist)
!-------------------------------------------------------------------------------
!     normalize and write the distributions of the idiv-th division
!     (engstore in ERmod), then clear the accumulators
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_mesh), intent(in)    :: mesh
      integer,         intent(in)    :: idiv
      type(s_er_dist), intent(inout) :: dist

      character(len=MaxChar) :: fname
      character(len=3)       :: suffix
      integer                :: io, ibin, ispec
      real(8)                :: left, middle, inv_width, norm_noself


      if (dist%norm <= 0.0d0) then
        write(iw,'("Store_ER_Dist> Error.")')
        write(iw,'("No sample is found in division ", i0)') idiv
        stop
      end if

      dist%density = dist%density / dist%norm
      if (dist%calc_correlation) dist%correlation = dist%correlation / dist%norm

      norm_noself = dist%norm_noself / dist%norm
      dist%weight_div(idiv, 1) = dist%norm / dist%nsample
      if (dist%is_soln) then
        dist%uv_ave_div(idiv, :) = dist%uv_sum(:) / dist%norm
        dist%weight_div(idiv, 2) = dist%self_offset - dist%kT * log(norm_noself)
      else
        dist%weight_div(idiv, 2) = dist%self_offset + dist%kT * log(norm_noself)
      end if

      call get_division_suffix(idiv, dist%ndiv, suffix)

      ! energy distribution
      !
      if (dist%is_soln) then
        fname = "engsln" // suffix
      else
        fname = "engref" // suffix
      end if

      call open_file(er_output_path(dist%output_dir, fname), io)
      write(io,'(A2,A13,A15,A5,A25,A25)') &
        "# ", "bin_left", "bin_middle", "spec", "ratio", "dens"
      do ibin = 1, mesh%nbin
        call get_bin_info(mesh, ibin, left, middle, inv_width, ispec)
        write(io,'(g15.7,g15.7,i5,g25.15,g25.15)') &
          left, middle, ispec, dist%density(ibin), dist%density(ibin) * inv_width
      end do
      close(io)

      ! correlation matrix (unformatted, as in ERmod)
      !
      if (dist%calc_correlation) then
        if (dist%is_soln) then
          fname = "corsln" // suffix
        else
          fname = "corref" // suffix
        end if
        call open_file(er_output_path(dist%output_dir, fname), io, &
                       frmt = 'UNFORMATTED')
        write(io) dist%correlation
        close(io)
      end if

      ! distribution in the OR state (engovl)
      !
      if (dist%calc_or_state) then
        if (dist%norm_or > 0.0d0) then
          dist%density_or = dist%density_or / dist%norm_or
          dist%uv_ave_or_div(idiv, :) = dist%uv_sum_or(:) / dist%norm_or
        else
          write(iw,'("Store_ER_Dist> Warning. No configuration in the OR ", &
                     &"state in division ",i0,": engovl",a," is zero.")') &
            idiv, suffix
        end if

        fname = "engovl" // suffix
        call open_file(er_output_path(dist%output_dir, fname), io)
        write(io,'(A2,A13,A15,A5,A25,A25)') &
          "# ", "bin_left", "bin_middle", "spec", "ratio", "dens"
        do ibin = 1, mesh%nbin
          call get_bin_info(mesh, ibin, left, middle, inv_width, ispec)
          write(io,'(g15.7,g15.7,i5,g25.15,g25.15)') left, middle, ispec, &
            dist%density_or(ibin), dist%density_or(ibin) * inv_width
        end do
        close(io)
      end if

      write(iw,'("Store_ER_Dist> Division ",i0," is stored (",i0," samples)")') &
        idiv, nint(dist%nsample)

      call clear_er_dist(dist)

    end subroutine store_er_dist

!-------------------------------------------------------------------------------
    subroutine finalize_er_dist(dist)
!-------------------------------------------------------------------------------
!     write aveuv.tt (solution), weight_soln / weight_refs, and uvrange.tt
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_dist), intent(in) :: dist

      integer :: io, idiv, ispec
      real(8) :: prob_or


      ! OR state: avovl.tt and Prob_Result
      !
      if (dist%calc_or_state) then
        call open_file(er_output_path(dist%output_dir, "avovl.tt"), io)
        do idiv = 1, dist%ndiv
          write(io,'(i5,9999f15.5)') idiv, dist%uv_ave_or_div(idiv, 1:dist%nspecies)
        end do
        close(io)

        prob_or = 0.0d0
        if (dist%weight_total > 0.0d0) prob_or = dist%weight_or / dist%weight_total

        call open_file(er_output_path(dist%output_dir, "Prob_Result"), io)
        write(io,'(a,f12.6)') &
          ' Probability to find the system in the OR state = ', prob_or
        write(io,'(a)') ' Free-energy change from the OR state to the simulated state'
        if (prob_or > 0.0d0) then
          write(io,'(a,f12.6,a)') &
            '                                                = ', &
            dist%kT * log(prob_or), ' kcal/mol'
        else
          write(io,'(a)') &
            '                                                = -Infinity (no OR state)'
        end if
        close(io)

        write(iw,'("Finalize_ER_Dist> Probability of the OR state = ",f12.6)') &
          prob_or
      end if

      if (dist%is_soln) then
        call open_file(er_output_path(dist%output_dir, "aveuv.tt"), io)
        do idiv = 1, dist%ndiv
          write(io,'(i5,9999f15.5)') idiv, dist%uv_ave_div(idiv, 1:dist%nspecies)
        end do
        close(io)
        call open_file(er_output_path(dist%output_dir, "weight_soln"), io)
      else
        call open_file(er_output_path(dist%output_dir, "weight_refs"), io)
      end if

      do idiv = 1, dist%ndiv
        if (dist%use_self_weight) then
          write(io,'(i5,e20.8,e20.7)') idiv, dist%weight_div(idiv, 1:2)
        else
          write(io,'(i5,e20.8)') idiv, dist%weight_div(idiv, 1)
        end if
      end do
      close(io)

      call open_file(er_output_path(dist%output_dir, "uvrange.tt"), io)
      write(io,'(A)') ' species     minimum        maximum'
      do ispec = 0, dist%nspecies
        if (dist%uv_max(ispec) < 1.0d5) then
          write(io,'(i5,2f15.5)') ispec, dist%uv_min(ispec), dist%uv_max(ispec)
        else
          write(io,'(i5,f15.5,g18.5)') ispec, dist%uv_min(ispec), &
                                       dist%uv_max(ispec)
        end if
      end do
      close(io)

    end subroutine finalize_er_dist

!-------------------------------------------------------------------------------
    subroutine setup_er_output_dir(output_dir)
!-------------------------------------------------------------------------------
!     the output directory: "/" is appended if necessary, and the
!     directory is created if it does not exist
!-------------------------------------------------------------------------------
      implicit none

      character(*), intent(inout) :: output_dir

      integer :: nchar, exit_status, cmd_status


      if (trim(output_dir) == "") output_dir = "./"

      nchar = len_trim(output_dir)
      if (output_dir(nchar:nchar) /= "/") then
        if (nchar + 1 > len(output_dir)) then
          write(iw,'("Setup_ER_Output_Dir> Error.")')
          write(iw,'("output_dir is too long.")')
          stop
        end if
        output_dir(nchar+1:nchar+1) = "/"
      end if

      if (trim(output_dir) == "./") return

      call execute_command_line("mkdir -p '" // trim(output_dir) // "'", &
                                exitstat = exit_status, cmdstat = cmd_status)
      if (cmd_status /= 0 .or. exit_status /= 0) then
        write(iw,'("Setup_ER_Output_Dir> Error.")')
        write(iw,'("Cannot create the output directory ", a)') trim(output_dir)
        stop
      end if

      write(iw,'("Setup_ER_Output_Dir> Output directory: ", a)') trim(output_dir)

    end subroutine setup_er_output_dir

!-------------------------------------------------------------------------------
    function er_output_path(output_dir, fname) result(path)
!-------------------------------------------------------------------------------
      implicit none

      character(*), intent(in) :: output_dir
      character(*), intent(in) :: fname
      character(len=MaxChar)   :: path


      if (trim(output_dir) == "" .or. trim(output_dir) == "./") then
        path = fname
      else
        path = trim(output_dir) // trim(fname)
      end if

    end function er_output_path

!-------------------------------------------------------------------------------
    subroutine get_division_suffix(idiv, ndiv, suffix)
!-------------------------------------------------------------------------------
      implicit none

      integer,          intent(in)  :: idiv
      integer,          intent(in)  :: ndiv
      character(len=3), intent(out) :: suffix


      if (ndiv == 1) then
        suffix = '.tt'
      else
        write(suffix,'(".",i2.2)') idiv
      end if

    end subroutine get_division_suffix

end module mod_er_dist
!-------------------------------------------------------------------------------
