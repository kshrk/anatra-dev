!-------------------------------------------------------------------------------
!
!  Module   mod_er_pme
!    Reciprocal-space part of SPME for the solute-solvent pair energies in
!    the energy-representation (ER) method
!
!    The algorithm follows recpcal.F90 of ERmod 1.0.4:
!      1. charges of the solute are spread on the grid with B-splines,
!      2. the grid is Fourier transformed, multiplied by the influence
!         function, and transformed back to give the solute potential,
!      3. the pair energy with each solvent molecule is obtained by
!         interpolating the potential at the solvent sites.
!    Only rectangular (cuboid) boxes are supported.
!
!    (c) Copyright 2026 Osaka Univ. All rights reserved.
!
!-------------------------------------------------------------------------------
module mod_er_pme

  use mod_util
  use mod_const
  use mod_fft
  use mod_er_system
  use mod_er_energy

  implicit none

  ! structures
  !
  ! quantities common to all the solutes (depend on box and solvent)
  !
  type :: s_er_pme
    integer              :: ngrid(3)    = 0
    integer              :: order       = 0
    real(8)              :: alpha       = 0.0d0
    real(8)              :: box(3)      = 0.0d0  ! box of the influence func.
    real(8), allocatable :: bspline_coef(:)      ! coefficients of M_n(x)
    real(8), allocatable :: bspline_mod1(:)      ! |b(m)|^-2 along x
    real(8), allocatable :: bspline_mod2(:)      !               along y
    real(8), allocatable :: bspline_mod3(:)      !               along z
    real(8), allocatable :: influence(:, :, :)   ! (0:ngrid(1)/2, 0:.., 0:..)
    real(8), allocatable :: spline_solv(:, :, :) ! (0:order-1, 3, natm)
    integer, allocatable :: grid_solv(:, :, :)   ! (0:order-1, 3, natm)
                                                 ! grid points (1-based)
  end type s_er_pme

  ! work space for one solute (one per OpenMP thread)
  !
  type :: s_er_pme_work
    type(s_fftinfo)                 :: fftinfo
    real(8),            allocatable :: potential(:, :, :) ! (ng1, ng2, ng3)
    complex(kind(0d0)), allocatable :: structure(:, :, :) ! (ng1/2+1, ng2, ng3)
    real(8),            allocatable :: spline(:, :, :)    ! (0:order-1, 3, natm)
    integer,            allocatable :: grid(:, :)         ! (3, natm)
  end type s_er_pme_work

  ! subroutines
  !
  public  :: setup_er_pme
  public  :: setup_er_pme_work
  public  :: update_er_pme_box
  public  :: prepare_er_pme_solvent
  public  :: calc_er_pme_solute
  public  :: calc_er_pme_pair
  private :: bspline_value
  private :: calc_spline_atom

  contains

!-------------------------------------------------------------------------------
    subroutine setup_er_pme(energy, system, pme)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_energy), intent(in)  :: energy
      type(s_er_system), intent(in)  :: system
      type(s_er_pme),    intent(out) :: pme

      integer :: i, k, n
      real(8) :: factor


      pme%ngrid(1:3) = energy%pme_grids(1:3)
      pme%order      = energy%pme_spline_order
      pme%alpha      = energy%pme_alpha
      n              = pme%order

      ! coefficients of the cardinal B-spline M_n (spline_init in ERmod)
      !
      allocate(pme%bspline_coef(0:n))
      do i = 0, n
        factor = 1.0d0
        do k = 1, i
          factor = factor * dble(k)
        end do
        do k = 1, n - i
          factor = factor * dble(k)
        end do
        factor = dble(n) / factor
        if (mod(i, 2) == 1) factor = - factor
        pme%bspline_coef(i) = factor
      end do

      allocate(pme%bspline_mod1(0:pme%ngrid(1) - 1))
      allocate(pme%bspline_mod2(0:pme%ngrid(2) - 1))
      allocate(pme%bspline_mod3(0:pme%ngrid(3) - 1))
      call setup_bspline_mod(pme, pme%ngrid(1), pme%bspline_mod1)
      call setup_bspline_mod(pme, pme%ngrid(2), pme%bspline_mod2)
      call setup_bspline_mod(pme, pme%ngrid(3), pme%bspline_mod3)

      allocate(pme%influence(0:pme%ngrid(1) / 2, 0:pme%ngrid(2) - 1, &
                             0:pme%ngrid(3) - 1))
      pme%influence = 0.0d0
      pme%box       = 0.0d0

      allocate(pme%spline_solv(0:n - 1, 3, system%natm))
      allocate(pme%grid_solv  (0:n - 1, 3, system%natm))

    end subroutine setup_er_pme

!-------------------------------------------------------------------------------
    subroutine setup_er_pme_work(pme, natm_solute, work)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_pme),      intent(in)    :: pme
      integer,             intent(in)    :: natm_solute
      type(s_er_pme_work), intent(inout) :: work


      allocate(work%potential(pme%ngrid(1), pme%ngrid(2), pme%ngrid(3)))
      allocate(work%structure(pme%ngrid(1) / 2 + 1, pme%ngrid(2), pme%ngrid(3)))
      allocate(work%spline   (0:pme%order - 1, 3, natm_solute))
      allocate(work%grid     (3, natm_solute))

      work%potential = 0.0d0
      work%structure = (0.0d0, 0.0d0)

      work%fftinfo%ng3(1:3) = pme%ngrid(1:3)
      call fft_init(work%fftinfo, work%potential, work%structure)

    end subroutine setup_er_pme_work

!-------------------------------------------------------------------------------
    subroutine setup_bspline_mod(pme, ngrid, bspline_mod)
!-------------------------------------------------------------------------------
!     |sum_k M_n(k+1) exp(2 pi i k m / K)|^2 (init_spline_axis in ERmod)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_pme), intent(in)  :: pme
      integer,        intent(in)  :: ngrid
      real(8),        intent(out) :: bspline_mod(0:ngrid - 1)

      integer            :: igrid, k
      real(8)            :: phase, val
      complex(kind(0d0)) :: s


      do igrid = 0, ngrid - 1
        s = (0.0d0, 0.0d0)
        do k = 0, pme%order - 2
          val   = bspline_value(pme, dble(k + 1))
          phase = 2.0d0 * Pi * dble(k * igrid) / dble(ngrid)
          s     = s + dcmplx(val * cos(phase), val * sin(phase))
        end do
        bspline_mod(igrid) = dble(s * conjg(s))
      end do

    end subroutine setup_bspline_mod

!-------------------------------------------------------------------------------
    subroutine update_er_pme_box(box, volume, pme)
!-------------------------------------------------------------------------------
!     influence function (recpcal_spline_greenfunc in ERmod)
!     recalculated only when the box size is changed
!-------------------------------------------------------------------------------
      implicit none

      real(8),        intent(in)    :: box(3)
      real(8),        intent(in)    :: volume
      type(s_er_pme), intent(inout) :: pme

      integer :: ig(3), igx, igy, igz, ixyz
      real(8) :: m(3), m2, factor
      logical :: is_zero


      if (all(box(1:3) == pme%box(1:3))) return
      pme%box(1:3) = box(1:3)

      do igz = 0, pme%ngrid(3) - 1
        do igy = 0, pme%ngrid(2) - 1
          do igx = 0, pme%ngrid(1) / 2

            factor = 0.0d0
            ig(1:3) = (/igx, igy, igz/)
            is_zero = .false.

            do ixyz = 1, 3
              if (mod(pme%order, 2) == 1 .and. &
                  2 * abs(ig(ixyz)) == pme%ngrid(ixyz)) is_zero = .true.
              if (ig(ixyz) <= pme%ngrid(ixyz) / 2) then
                m(ixyz) = dble(ig(ixyz))
              else
                m(ixyz) = dble(ig(ixyz) - pme%ngrid(ixyz))
              end if
              m(ixyz) = m(ixyz) / box(ixyz)
            end do

            if (.not. is_zero .and. any(ig(1:3) /= 0)) then
              m2     = m(1) * m(1) + m(2) * m(2) + m(3) * m(3)
              factor = exp(- Pi * Pi * m2 / pme%alpha ** 2) / m2 / Pi / volume
              factor = factor / (pme%bspline_mod1(igx) * pme%bspline_mod2(igy) &
                               * pme%bspline_mod3(igz))
            end if

            pme%influence(igx, igy, igz) = factor
          end do
        end do
      end do

      pme%influence(0, 0, 0) = 0.0d0

    end subroutine update_er_pme_box

!-------------------------------------------------------------------------------
    subroutine prepare_er_pme_solvent(system, pme)
!-------------------------------------------------------------------------------
!     B-spline weights of the solvent sites (recpcal_prepare_solvent)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_system), intent(in)    :: system
      type(s_er_pme),    intent(inout) :: pme

      integer :: iatm, ixyz, k, grid(3)


      !$omp parallel do default(shared) private(iatm, ixyz, k, grid)
      do iatm = 1, system%natm
        call calc_spline_atom(pme, system%coord(:, iatm), system%box,     &
                              pme%spline_solv(:, :, iatm), grid)
        do ixyz = 1, 3
          do k = 0, pme%order - 1
            pme%grid_solv(k, ixyz, iatm) = modulo(grid(ixyz) - k,         &
                                                  pme%ngrid(ixyz)) + 1
          end do
        end do
      end do
      !$omp end parallel do

    end subroutine prepare_er_pme_solvent

!-------------------------------------------------------------------------------
    subroutine calc_er_pme_solute(pme, solute, box, work, eself)
!-------------------------------------------------------------------------------
!     potential of the solute on the grid and the reciprocal-space part of
!     the solute self energy (recpcal_prepare_solute in ERmod)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_pme),      intent(in)    :: pme
      type(s_er_solute),   intent(in)    :: solute
      real(8),             intent(in)    :: box(3)
      type(s_er_pme_work), intent(inout) :: work
      real(8),             intent(out)   :: eself

      integer :: iatm, kx, ky, kz, igx, igy, igz, nhalf
      real(8) :: q, wz, wyz


      ! spread the solute charges on the grid
      !
      work%potential = 0.0d0
      do iatm = 1, solute%natm
        call calc_spline_atom(pme, solute%coord(:, iatm), box,             &
                              work%spline(:, :, iatm), work%grid(:, iatm))
        q = solute%charge(iatm)
        do kz = 0, pme%order - 1
          igz = modulo(work%grid(3, iatm) - kz, pme%ngrid(3)) + 1
          wz  = q * work%spline(kz, 3, iatm)
          do ky = 0, pme%order - 1
            igy = modulo(work%grid(2, iatm) - ky, pme%ngrid(2)) + 1
            wyz = wz * work%spline(ky, 2, iatm)
            do kx = 0, pme%order - 1
              igx = modulo(work%grid(1, iatm) - kx, pme%ngrid(1)) + 1
              work%potential(igx, igy, igz) = work%potential(igx, igy, igz) &
                                            + wyz * work%spline(kx, 1, iatm)
            end do
          end do
        end do
      end do

      call fft_r2c(work%fftinfo, work%potential, work%structure)

      ! self energy (the half-complex array is counted with weights)
      !
      nhalf = pme%ngrid(1) / 2
      eself = 0.0d0
      do igz = 0, pme%ngrid(3) - 1
        do igy = 0, pme%ngrid(2) - 1
          do igx = 0, nhalf
            q = pme%influence(igx, igy, igz)                      &
              * dble(work%structure(igx + 1, igy + 1, igz + 1)    &
              * conjg(work%structure(igx + 1, igy + 1, igz + 1)))
            if (igx == 0 .or. (igx == nhalf .and. mod(pme%ngrid(1), 2) == 0)) &
              q = 0.5d0 * q
            eself = eself + q
          end do
        end do
      end do

      ! potential of the solute
      !
      do igz = 0, pme%ngrid(3) - 1
        do igy = 0, pme%ngrid(2) - 1
          do igx = 0, nhalf
            work%structure(igx + 1, igy + 1, igz + 1)              &
              = pme%influence(igx, igy, igz)                       &
              * work%structure(igx + 1, igy + 1, igz + 1)
          end do
        end do
      end do

      call fft_c2r(work%fftinfo, work%structure, work%potential)

    end subroutine calc_er_pme_solute

!-------------------------------------------------------------------------------
    subroutine calc_er_pme_pair(pme, system, work, exclude_mol, uvengy)
!-------------------------------------------------------------------------------
!     reciprocal-space pair energy with each solvent molecule (recpcal_energy)
!     uvengy is ADDED to the input values
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_pme),      intent(in)    :: pme
      type(s_er_system),   intent(in)    :: system
      type(s_er_pme_work), intent(in)    :: work
      integer,             intent(in)    :: exclude_mol
      real(8),             intent(inout) :: uvengy(:)

      integer :: iatm, jmol, kx, ky, kz, igx, igy, igz
      real(8) :: wz, wyz, eatm


      !$omp parallel do default(shared)                                 &
      !$omp   private(iatm, jmol, kx, ky, kz, igx, igy, igz, wz, wyz, eatm) &
      !$omp   reduction(+:uvengy)
      do iatm = 1, system%natm
        jmol = system%molid(iatm)
        if (jmol == exclude_mol) cycle
        if (system%charge(iatm) == 0.0d0) cycle

        eatm = 0.0d0
        do kz = 0, pme%order - 1
          igz = pme%grid_solv(kz, 3, iatm)
          wz  = pme%spline_solv(kz, 3, iatm)
          do ky = 0, pme%order - 1
            igy = pme%grid_solv(ky, 2, iatm)
            wyz = wz * pme%spline_solv(ky, 2, iatm)
            do kx = 0, pme%order - 1
              igx = pme%grid_solv(kx, 1, iatm)
              eatm = eatm + wyz * pme%spline_solv(kx, 1, iatm) &
                          * work%potential(igx, igy, igz)
            end do
          end do
        end do

        uvengy(jmol) = uvengy(jmol) + system%charge(iatm) * eatm
      end do
      !$omp end parallel do

    end subroutine calc_er_pme_pair

!-------------------------------------------------------------------------------
    subroutine calc_spline_atom(pme, coord, box, spline, grid)
!-------------------------------------------------------------------------------
!     B-spline weights and grid index of one site (calc_spline_molecule)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_pme), intent(in)  :: pme
      real(8),        intent(in)  :: coord(3)
      real(8),        intent(in)  :: box(3)
      real(8),        intent(out) :: spline(0:pme%order - 1, 3)
      integer,        intent(out) :: grid(3)

      integer :: ixyz, k, ig
      real(8) :: frac, u


      do ixyz = 1, 3
        frac = coord(ixyz) / box(ixyz)
        frac = frac - floor(frac)
        u    = frac * dble(pme%ngrid(ixyz))
        ig   = int(u)
        do k = 0, pme%order - 1
          spline(k, ixyz) = bspline_value(pme, u - dble(ig - k))
        end do
        grid(ixyz) = ig
      end do

    end subroutine calc_spline_atom

!-------------------------------------------------------------------------------
    function bspline_value(pme, x) result(val)
!-------------------------------------------------------------------------------
!     cardinal B-spline M_n(x) (spline_value in ERmod)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_pme), intent(in) :: pme
      real(8),        intent(in) :: x
      real(8)                    :: val

      integer :: i


      val = 0.0d0
      if (x > 0.0d0 .and. x < dble(pme%order)) then
        do i = 0, int(x)
          val = val + pme%bspline_coef(i) * (x - dble(i)) ** (pme%order - 1)
        end do
      end if

    end function bspline_value

end module mod_er_pme
!-------------------------------------------------------------------------------
