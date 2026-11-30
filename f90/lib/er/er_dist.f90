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
  end type s_er_dist

  ! subroutines
  !
  public :: get_kT
  public :: setup_er_dist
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
                             use_self_weight, calc_correlation, dist)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_mesh), intent(in)  :: mesh
      integer,         intent(in)  :: ndiv
      real(8),         intent(in)  :: temperature
      logical,         intent(in)  :: is_soln
      logical,         intent(in)  :: use_self_weight
      logical,         intent(in)  :: calc_correlation
      type(s_er_dist), intent(out) :: dist


      if (ndiv > DivisionMax) then
        write(iw,'("Setup_ER_Dist> Error.")')
        write(iw,'("Number of divisions should be <= ", i0)') DivisionMax
        stop
      end if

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

    end subroutine clear_er_dist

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

      call open_file(fname, io)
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
        call open_file(fname, io, frmt = 'UNFORMATTED')
        write(io) dist%correlation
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


      if (dist%is_soln) then
        call open_file("aveuv.tt", io)
        do idiv = 1, dist%ndiv
          write(io,'(i5,9999f15.5)') idiv, dist%uv_ave_div(idiv, 1:dist%nspecies)
        end do
        close(io)
        call open_file("weight_soln", io)
      else
        call open_file("weight_refs", io)
      end if

      do idiv = 1, dist%ndiv
        if (dist%use_self_weight) then
          write(io,'(i5,e20.8,e20.7)') idiv, dist%weight_div(idiv, 1:2)
        else
          write(io,'(i5,e20.8)') idiv, dist%weight_div(idiv, 1)
        end if
      end do
      close(io)

      call open_file("uvrange.tt", io)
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
