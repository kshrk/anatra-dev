!-------------------------------------------------------------------------------
!
!  Module   mod_er_energy
!    Solute-solvent pair energies in the real space for the energy-
!    representation (ER) method
!
!    - Lennard-Jones with cutoff (potential/force switching as in ERmod)
!    - Electrostatics: bare Coulomb or real-space part of SPME
!    - Real-space part of the solute self energy and the neutralizing
!      (residual) terms in SPME
!
!    The functional forms follow realcal.F90 and engproc.F90 of ERmod 1.0.4.
!    Only rectangular (cuboid) boxes are supported.
!
!    (c) Copyright 2026 Osaka Univ. All rights reserved.
!
!-------------------------------------------------------------------------------
module mod_er_energy

  use mod_util
  use mod_const
  use mod_er_system

  implicit none

  ! constants (Pi is defined in mod_const)
  !
  integer,      parameter :: ElecTypeBARE = 1
  integer,      parameter :: ElecTypePME  = 2
  character(*), parameter :: ElecTypes(2) = (/'BARE', &
                                              'PME '/)

  integer,      parameter :: VdwSwitchPotentialCHARMM  = 1
  integer,      parameter :: VdwSwitchPotentialGROMACS = 2
  integer,      parameter :: VdwSwitchForceCHARMM      = 3
  integer,      parameter :: VdwSwitchForceGROMACS     = 4
  character(*), parameter :: VdwSwitchTypes(4) = (/'POTENTIAL_CHARMM ', &
                                                   'POTENTIAL_GROMACS', &
                                                   'FORCE_CHARMM     ', &
                                                   'FORCE_GROMACS    '/)

  ! structures
  !
  ! parameters in &energy_param
  !
  type :: s_er_energy
    integer :: elec_type        = ElecTypePME
    integer :: vdw_switch       = VdwSwitchPotentialCHARMM
    logical :: pbc              = .true.
    real(8) :: rvdw_switch      = 12.0d0   ! lwljcut in ERmod
    real(8) :: rvdwcut          = 12.0d0   ! upljcut in ERmod
    real(8) :: relcut           = 12.0d0   ! elecut  in ERmod
    real(8) :: pme_alpha        = 0.0d0    ! screen  in ERmod
    real(8) :: pme_tolerance    = 1.0d-5   ! ewtoler in ERmod
    integer :: pme_grids(3)     = 64       ! ms1max, ms2max, ms3max
    integer :: pme_spline_order = 4        ! splodr

    ! coefficients of force switch in GROMACS form (repulsive / attractive)
    real(8) :: gmx_rep(3)       = 0.0d0
    real(8) :: gmx_att(3)       = 0.0d0
  end type s_er_energy

  ! cell-linked list of solvent atoms
  !
  type :: s_er_celllist
    integer              :: ncell(3)  = 1
    integer              :: nrange(3) = 0    ! neighbor range (0 or 1)
    real(8)              :: cell_size(3)
    integer, allocatable :: head(:, :, :)
    integer, allocatable :: next(:)
  end type s_er_celllist

  ! subroutines
  !
  public  :: read_ctrl_energy
  public  :: setup_er_celllist
  public  :: calc_er_real_energy
  public  :: calc_er_self_real
  public  :: calc_er_residual
  private :: lj_energy
  private :: get_ewald_alpha
  private :: get_gmx_switch_coef

  contains

!-------------------------------------------------------------------------------
    subroutine read_ctrl_energy(iunit, energy)
!-------------------------------------------------------------------------------
      implicit none

      integer,           intent(in)  :: iunit
      type(s_er_energy), intent(out) :: energy

      character(len=MaxChar) :: elec_type        = "PME"
      character(len=MaxChar) :: vdw_switch       = "POTENTIAL_CHARMM"
      logical                :: pbc              = .true.
      real(8)                :: rvdw_switch      = -1.0d0
      real(8)                :: rvdwcut          = 12.0d0
      real(8)                :: relcut           = 12.0d0
      real(8)                :: pme_alpha        = 0.0d0
      real(8)                :: pme_tolerance    = 1.0d-5
      integer                :: pme_grids(3)     = 64
      integer                :: pme_spline_order = 4

      integer :: ierr

      namelist /energy_param/ elec_type,        &
                              vdw_switch,       &
                              pbc,              &
                              rvdw_switch,      &
                              rvdwcut,          &
                              relcut,           &
                              pme_alpha,        &
                              pme_tolerance,    &
                              pme_grids,        &
                              pme_spline_order


      rewind iunit
      read(iunit, energy_param)

      ! default: no switching
      if (rvdw_switch < 0.0d0) rvdw_switch = rvdwcut

      write(iw,*)
      write(iw,'(">> Energy section parameters")')
      write(iw,'("elec_type        = ", a)')        trim(elec_type)
      write(iw,'("vdw_switch       = ", a)')        trim(vdw_switch)
      write(iw,'("pbc              = ", a)')        get_tof(pbc)
      write(iw,'("rvdw_switch      = ", f15.7)')    rvdw_switch
      write(iw,'("rvdwcut          = ", f15.7)')    rvdwcut
      write(iw,'("relcut           = ", f15.7)')    relcut
      write(iw,'("pme_alpha        = ", f15.7)')    pme_alpha
      write(iw,'("pme_tolerance    = ", es15.7)')   pme_tolerance
      write(iw,'("pme_grids        = ", 3(i0,2x))') pme_grids(1:3)
      write(iw,'("pme_spline_order = ", i0)')       pme_spline_order

      energy%elec_type = get_opt(elec_type, ElecTypes, ierr)
      if (ierr /= 0) then
        write(iw,'("Read_Ctrl_Energy> Error.")')
        write(iw,'("elec_type = ",a," is not available.")') trim(elec_type)
        stop
      end if

      energy%vdw_switch = get_opt(vdw_switch, VdwSwitchTypes, ierr)
      if (ierr /= 0) then
        write(iw,'("Read_Ctrl_Energy> Error.")')
        write(iw,'("vdw_switch = ",a," is not available.")') trim(vdw_switch)
        stop
      end if

      energy%pbc              = pbc
      energy%rvdw_switch      = rvdw_switch
      energy%rvdwcut          = rvdwcut
      energy%relcut           = relcut
      energy%pme_alpha        = pme_alpha
      energy%pme_tolerance    = pme_tolerance
      energy%pme_grids        = pme_grids
      energy%pme_spline_order = pme_spline_order

      ! Combination check
      !
      if (rvdw_switch > rvdwcut) then
        write(iw,'("Read_Ctrl_Energy> Error.")')
        write(iw,'("rvdw_switch should not be larger than rvdwcut.")')
        stop
      end if

      if (energy%elec_type == ElecTypePME) then
        if (.not. pbc) then
          write(iw,'("Read_Ctrl_Energy> Error.")')
          write(iw,'("elec_type = PME requires pbc = .true.")')
          stop
        end if

        if (energy%pme_alpha <= 0.0d0) then
          energy%pme_alpha = get_ewald_alpha(pme_tolerance, relcut)
          write(iw,'("Read_Ctrl_Energy> pme_alpha is determined from ", &
                     &"pme_tolerance: ", f15.7)') energy%pme_alpha
        end if
      end if

      if (energy%vdw_switch == VdwSwitchForceGROMACS .and. &
          rvdwcut > rvdw_switch) then
        call get_gmx_switch_coef(12, rvdw_switch, rvdwcut, energy%gmx_rep)
        call get_gmx_switch_coef(6,  rvdw_switch, rvdwcut, energy%gmx_att)
      end if

    end subroutine read_ctrl_energy

!-------------------------------------------------------------------------------
    function get_ewald_alpha(tolerance, cutoff) result(alpha)
!-------------------------------------------------------------------------------
!     bisection for erfc(alpha * cutoff) = tolerance (getscrn in ERmod)
!-------------------------------------------------------------------------------
      implicit none

      real(8), intent(in) :: tolerance
      real(8), intent(in) :: cutoff
      real(8)             :: alpha

      real(8), parameter  :: Precision = 1.0d-15
      real(8)             :: alpha_min, alpha_max, val, diff


      alpha_min = 0.0d0
      alpha_max = 1.0d3
      diff      = 1.0d0 + Precision
      do while (diff > Precision)
        alpha = 0.5d0 * (alpha_min + alpha_max)
        val   = erfc(alpha * cutoff)
        if (val > tolerance) then
          alpha_min = alpha
        else
          alpha_max = alpha
        end if
        diff = abs(val - tolerance)
      end do

    end function get_ewald_alpha

!-------------------------------------------------------------------------------
    subroutine get_gmx_switch_coef(power, rsw, rcut, coef)
!-------------------------------------------------------------------------------
      implicit none

      integer, intent(in)  :: power
      real(8), intent(in)  :: rsw
      real(8), intent(in)  :: rcut
      real(8), intent(out) :: coef(3)

      real(8) :: dr, p


      p  = dble(power)
      dr = rcut - rsw
      coef(1) = - p * ((p + 4.0d0) * rcut - (p + 1.0d0) * rsw) &
                / (rcut ** (power + 2) * dr ** 2) / 3.0d0
      coef(2) =   p * ((p + 3.0d0) * rcut - (p + 1.0d0) * rsw) &
                / (rcut ** (power + 2) * dr ** 3) / 4.0d0
      coef(3) = 1.0d0 / rcut ** power - coef(1) * dr ** 3 - coef(2) * dr ** 4

    end subroutine get_gmx_switch_coef

!-------------------------------------------------------------------------------
    subroutine setup_er_celllist(energy, system, celllist)
!-------------------------------------------------------------------------------
!     cell-linked list of the solvent atoms for the current configuration
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_energy),   intent(in)    :: energy
      type(s_er_system),   intent(in)    :: system
      type(s_er_celllist), intent(inout) :: celllist

      integer :: iatm, ixyz, icell(3)
      real(8) :: rcut, frac


      if (.not. energy%pbc) then
        celllist%ncell(:)  = 1
        celllist%nrange(:) = 0
      else
        rcut = max(energy%rvdwcut, energy%relcut)
        do ixyz = 1, 3
          celllist%ncell(ixyz) = max(1, int(system%box(ixyz) / rcut))
          if (celllist%ncell(ixyz) < 3) then
            celllist%ncell(ixyz)  = 1
            celllist%nrange(ixyz) = 0
          else
            celllist%nrange(ixyz) = 1
          end if
          celllist%cell_size(ixyz) = system%box(ixyz) &
                                   / dble(celllist%ncell(ixyz))
        end do
      end if

      if (allocated(celllist%head)) deallocate(celllist%head)
      if (allocated(celllist%next)) deallocate(celllist%next)
      allocate(celllist%head(celllist%ncell(1), celllist%ncell(2), &
                             celllist%ncell(3)))
      allocate(celllist%next(system%natm))

      celllist%head = 0
      do iatm = system%natm, 1, -1
        icell(:) = 1
        if (energy%pbc) then
          do ixyz = 1, 3
            frac = system%coord(ixyz, iatm) / system%box(ixyz)
            frac = frac - floor(frac)
            icell(ixyz) = min(int(frac * celllist%ncell(ixyz)) + 1, &
                              celllist%ncell(ixyz))
          end do
        end if
        celllist%next(iatm) = celllist%head(icell(1), icell(2), icell(3))
        celllist%head(icell(1), icell(2), icell(3)) = iatm
      end do

    end subroutine setup_er_celllist

!-------------------------------------------------------------------------------
    subroutine calc_er_real_energy(energy, ljtable, solute, system, celllist, &
                                   exclude_mol, uvengy)
!-------------------------------------------------------------------------------
!     uvengy(imol) : LJ + real-space electrostatic energy between the solute
!                    and the imol-th solvent molecule
!     exclude_mol  : molecule excluded from the calculation (0: none)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_energy),   intent(in)  :: energy
      type(s_er_ljtable),  intent(in)  :: ljtable
      type(s_er_solute),   intent(in)  :: solute
      type(s_er_system),   intent(in)  :: system
      type(s_er_celllist), intent(in)  :: celllist
      integer,             intent(in)  :: exclude_mol
      real(8),             intent(out) :: uvengy(:)

      integer :: iatm, jatm, jmol, ixyz, ix, iy, iz, jx, jy, jz
      integer :: icell(3)
      real(8) :: box(3), d(3), r2, r, frac, qi, eij
      real(8) :: rvdwcut2, relcut2, rmax2


      uvengy(1:system%nmol) = 0.0d0

      box(:)   = system%box(:)
      rvdwcut2 = energy%rvdwcut ** 2
      relcut2  = energy%relcut ** 2
      if (.not. energy%pbc .and. energy%elec_type == ElecTypeBARE) &
        relcut2 = huge(1.0d0)
      rmax2    = max(rvdwcut2, relcut2)

      !$omp parallel do default(shared)                                   &
      !$omp   private(iatm, jatm, jmol, ixyz, ix, iy, iz, jx, jy, jz,     &
      !$omp           icell, d, r2, r, frac, qi, eij)                     &
      !$omp   reduction(+:uvengy)
      do iatm = 1, solute%natm

        qi = solute%charge(iatm)

        icell(:) = 1
        if (energy%pbc) then
          do ixyz = 1, 3
            frac = solute%coord(ixyz, iatm) / box(ixyz)
            frac = frac - floor(frac)
            icell(ixyz) = min(int(frac * celllist%ncell(ixyz)) + 1, &
                              celllist%ncell(ixyz))
          end do
        end if

        do iz = -celllist%nrange(3), celllist%nrange(3)
          jz = modulo(icell(3) - 1 + iz, celllist%ncell(3)) + 1
          do iy = -celllist%nrange(2), celllist%nrange(2)
            jy = modulo(icell(2) - 1 + iy, celllist%ncell(2)) + 1
            do ix = -celllist%nrange(1), celllist%nrange(1)
              jx = modulo(icell(1) - 1 + ix, celllist%ncell(1)) + 1

              jatm = celllist%head(jx, jy, jz)
              do while (jatm > 0)

                jmol = system%molid(jatm)
                if (jmol /= exclude_mol) then

                  d(:) = solute%coord(:, iatm) - system%coord(:, jatm)
                  if (energy%pbc) d(:) = d(:) - box(:) * anint(d(:) / box(:))
                  r2 = d(1) * d(1) + d(2) * d(2) + d(3) * d(3)

                  if (r2 <= rmax2) then
                    eij = 0.0d0

                    ! Lennard-Jones
                    if (r2 <= rvdwcut2) then
                      eij = eij + lj_energy(energy,                              &
                              ljtable%acoef(system%ljtype(jatm), solute%ljtype(iatm)), &
                              ljtable%bcoef(system%ljtype(jatm), solute%ljtype(iatm)), &
                              r2)
                    end if

                    ! electrostatics
                    if (energy%elec_type == ElecTypePME) then
                      if (r2 <= relcut2) then
                        r   = sqrt(r2)
                        eij = eij + qi * system%charge(jatm) &
                                  * erfc(energy%pme_alpha * r) / r
                      end if
                    else
                      if (r2 < relcut2) then
                        r   = sqrt(r2)
                        eij = eij + qi * system%charge(jatm) / r
                      end if
                    end if

                    uvengy(jmol) = uvengy(jmol) + eij
                  end if

                end if

                jatm = celllist%next(jatm)
              end do

            end do
          end do
        end do

      end do
      !$omp end parallel do

    end subroutine calc_er_real_energy

!-------------------------------------------------------------------------------
    function lj_energy(energy, acoef, bcoef, r2) result(elj)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_energy), intent(in) :: energy
      real(8),           intent(in) :: acoef
      real(8),           intent(in) :: bcoef
      real(8),           intent(in) :: r2
      real(8)                       :: elj

      real(8) :: rsw, rcut, rsw2, rcut2, r, rinv3, rinv6, rinv12
      real(8) :: sw, x, c12, c6


      elj = 0.0d0
      if (bcoef == 0.0d0) return

      rsw    = energy%rvdw_switch
      rcut   = energy%rvdwcut
      rinv6  = 1.0d0 / (r2 * r2 * r2)
      rinv12 = rinv6 * rinv6

      select case (energy%vdw_switch)

      case (VdwSwitchPotentialCHARMM, VdwSwitchPotentialGROMACS)

        elj = acoef * rinv12 - bcoef * rinv6
        if (r2 > rsw * rsw) then
          if (energy%vdw_switch == VdwSwitchPotentialCHARMM) then
            rsw2  = rsw * rsw
            rcut2 = rcut * rcut
            sw = (2.0d0 * r2 + rcut2 - 3.0d0 * rsw2) * (r2 - rcut2) ** 2 &
               / (rcut2 - rsw2) ** 3
          else
            x  = (sqrt(r2) - rsw) / (rcut - rsw)
            sw = 1.0d0 - 10.0d0 * x ** 3 + 15.0d0 * x ** 4 - 6.0d0 * x ** 5
          end if
          elj = sw * elj
        end if

      case (VdwSwitchForceCHARMM)

        if (r2 <= rsw * rsw) then
          c12 = rinv12 - 1.0d0 / (rsw ** 6 * rcut ** 6)
          c6  = rinv6  - 1.0d0 / (rsw ** 3 * rcut ** 3)
        else
          rinv3 = sqrt(rinv6)
          c12 = rcut ** 6 / (rcut ** 6 - rsw ** 6) &
              * (rinv6 - 1.0d0 / rcut ** 6) ** 2
          c6  = rcut ** 3 / (rcut ** 3 - rsw ** 3) &
              * (rinv3 - 1.0d0 / rcut ** 3) ** 2
        end if
        elj = acoef * c12 - bcoef * c6

      case (VdwSwitchForceGROMACS)

        if (r2 <= rsw * rsw) then
          c12 = rinv12 - energy%gmx_rep(3)
          c6  = rinv6  - energy%gmx_att(3)
        else
          r   = sqrt(r2)
          x   = r - rsw
          c12 = rinv12 - (energy%gmx_rep(1) * x ** 3 + energy%gmx_rep(2) * x ** 4 &
                        + energy%gmx_rep(3))
          c6  = rinv6  - (energy%gmx_att(1) * x ** 3 + energy%gmx_att(2) * x ** 4 &
                        + energy%gmx_att(3))
        end if
        elj = acoef * c12 - bcoef * c6

      end select

    end function lj_energy

!-------------------------------------------------------------------------------
    function calc_er_self_real(energy, solute, box) result(eself)
!-------------------------------------------------------------------------------
!     real-space part of the solute self energy in SPME (realcal_self):
!       - sum_i q_i^2 alpha / sqrt(pi) - sum_{i<j} q_i q_j erf(alpha r_ij) / r_ij
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_energy), intent(in) :: energy
      type(s_er_solute), intent(in) :: solute
      real(8),           intent(in) :: box(3)
      real(8)                       :: eself

      integer :: iatm, jatm
      real(8) :: d(3), r


      eself = 0.0d0
      if (energy%elec_type /= ElecTypePME) return

      do iatm = 1, solute%natm
        eself = eself - solute%charge(iatm) ** 2 * energy%pme_alpha / sqrt(Pi)
        do jatm = iatm + 1, solute%natm
          d(:) = solute%coord(:, iatm) - solute%coord(:, jatm)
          d(:) = d(:) - box(:) * anint(d(:) / box(:))
          r    = sqrt(d(1) * d(1) + d(2) * d(2) + d(3) * d(3))
          eself = eself - solute%charge(iatm) * solute%charge(jatm) &
                        * erf(energy%pme_alpha * r) / r
        end do
      end do

    end function calc_er_self_real

!-------------------------------------------------------------------------------
    function calc_er_residual(energy, charge_i, charge_j, volume, is_self) &
      result(eres)
!-------------------------------------------------------------------------------
!     interaction with the neutralizing background (residual_ene in ERmod)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_energy), intent(in) :: energy
      real(8),           intent(in) :: charge_i
      real(8),           intent(in) :: charge_j
      real(8),           intent(in) :: volume
      logical,           intent(in) :: is_self
      real(8)                       :: eres


      eres = 0.0d0
      if (energy%elec_type /= ElecTypePME) return

      eres = - Pi * charge_i * charge_j / energy%pme_alpha ** 2 / volume
      if (is_self) eres = 0.5d0 * eres

    end function calc_er_residual

end module mod_er_energy
!-------------------------------------------------------------------------------
