!=======================================================================
module mod_analyze_tinf
!=======================================================================
!
!  Long-time (t -> infinity) properties from the integral equations
!
!  Each directed boundary u (crossing is1 -> is2) is a component of
!  the boundary system built from the time integrals of the kernels:
!
!    Mint(u)    = int M_u(t) dt
!    Rint(u)    = int R_{is2 is1}(t) dt
!    Kint(u, v) = int K_{is2 is1 js1}(t) dt   (v: js1 -> js2 = is1)
!
!  solve_steady_state  : Qinf = eigenvector of Kint with the largest
!                        eigenvalue -> steady-state populations
!  solve_time_integral : (I - Kint) Qint = Rint
!                        -> time-integrated populations
!
!=======================================================================
  use mod_util
  use mod_const
  use mod_input
  use mod_output
  use mod_ctrl
  use mod_iepdyn_type
  implicit none

  ! Boundary system
  !
  type :: s_bsystem
    integer              :: nbt
    integer, allocatable :: map(:, :)    ! (1:2, u) : (from, to) states
    integer, allocatable :: mapb(:)      ! u  -> boundary id
    integer, allocatable :: mapb_inv(:)  ! boundary id -> u
    real(8), allocatable :: Mint(:)
    real(8), allocatable :: Rint(:)
    real(8), allocatable :: Kint(:, :)
  end type s_bsystem

  contains

!-----------------------------------------------------------------------
    subroutine build_boundary_system(option, b, f, bs)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in)  :: option
      type(s_boundary), intent(in)  :: b
      type(s_func),     intent(in)  :: f
      type(s_bsystem),  intent(out) :: bs

      ! Local
      !
      integer :: nt_range, nboundary, nbt
      real(8) :: dt

      ! Dummy
      !
      integer :: is1, is2, js1, js2
      integer :: iu, ju, ku
      integer :: ib, jb


      nt_range  = option%nt_range
      dt        = option%dt_out
      nboundary = b%nboundary
      nbt       = nboundary * 2
      bs%nbt    = nbt

      allocate(bs%map(2, nbt), bs%mapb(nbt), bs%mapb_inv(-nboundary:nboundary))
      allocate(bs%Mint(nbt), bs%Rint(nbt), bs%Kint(nbt, nbt))
      bs%map      = 0
      bs%mapb     = 0
      bs%mapb_inv = 0
      bs%Mint     = 0.0d0
      bs%Rint     = 0.0d0
      bs%Kint     = 0.0d0

      iu = 0
      do ib = -nboundary, nboundary
        if (ib == 0) cycle
        iu  = iu + 1
        is1 = b%b2p(1, ib)
        is2 = b%b2p(2, ib)
        bs%map(1, iu)    = is1
        bs%map(2, iu)    = is2
        bs%mapb(iu)      = ib
        bs%mapb_inv(ib)  = iu

        bs%Mint(iu) = time_integral(f%M(0:nt_range, ib),       dt)
        bs%Rint(iu) = time_integral(f%R(0:nt_range, is2, is1), dt)

        ju = 0
        do jb = -nboundary, nboundary
          if (jb == 0) cycle
          ju  = ju + 1
          js1 = b%b2p(1, jb)
          js2 = b%b2p(2, jb)

          if (is1 == js2) then
            bs%Kint(iu, ju) = time_integral(f%K(0:nt_range, is2, jb), dt)
          end if
        end do
      end do

      ! Reflecting boundary:
      ! entries through a converted boundary are moved to the reverse one
      !
      if (option%use_reflection_state) then
        do iu = 1, nbt
          ib  = bs%mapb(iu)
          is1 = b%b2p(1, ib)
          is2 = b%b2p(2, ib)
          if (b%conv_direc(ib)) then
            ju = bs%mapb_inv(-ib)
            bs%Rint(ju) = time_integral(f%R(0:nt_range, is2, is1), dt)
            bs%Rint(iu) = 0.0d0

            bs%Kint(ju, :) = 0.0d0
            do ku = 1, nbt
              bs%Kint(ju, ku) = bs%Kint(iu, ku)
              bs%Kint(iu, ku) = 0.0d0
            end do
          end if
        end do
      end if

    end subroutine build_boundary_system
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine solve_steady_state(option, b, f, ip)
!-----------------------------------------------------------------------
!
!  Steady state (calc_Steady): ip%prob, ip%fe, ip%Sjk, ip%Qinf
!
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in)    :: option
      type(s_boundary), intent(in)    :: b
      type(s_func),     intent(in)    :: f
      type(s_infprop),  intent(inout) :: ip

      ! Local
      !
      type(s_bsystem) :: bs
      integer         :: nstate, nbt, nboundary
      integer         :: info, lwork
      real(8)         :: kT, psum

      ! Dummy
      !
      integer :: is, iu, ju, ib

      ! Arrays
      !
      real(8), allocatable :: Xuu(:, :), Qinf(:), Pss(:)
      real(8), allocatable :: wr(:), wi(:), vl(:, :), vr(:, :), work(:)


      call build_boundary_system(option, b, f, bs)

      nstate    = option%nstate
      nbt       = bs%nbt
      nboundary = b%nboundary
      kT        = option%temperature * Boltz

      if (.not. allocated(ip%prob)) then
        allocate(ip%prob(nstate))
        allocate(ip%fe(nstate))
        allocate(ip%Sjk(-nboundary:nboundary))
      end if

      allocate(Xuu(nbt, nbt), Qinf(nbt), Pss(nstate))
      allocate(wr(nbt), wi(nbt), vl(nbt, nbt), vr(nbt, nbt))

      ! Eigenvalue problem of Kint
      !
      Xuu   = bs%Kint
      lwork = -1
      allocate(work(1))
      call dgeev('N', 'V', nbt, Xuu, nbt, wr, wi, vl, nbt, vr, nbt, work, lwork, info)
      lwork = int(work(1))
      deallocate(work)
      allocate(work(lwork))
      call dgeev('N', 'V', nbt, Xuu, nbt, wr, wi, vl, nbt, vr, nbt, work, lwork, info)
      deallocate(work)

      if (info /= 0) then
        write(iw,'("Solve_Steady_State> Error.")')
        write(iw,'("Failed in solving eigen equation of Kint. stop.")')
        stop
      end if

      iu      = maxloc(wr(:), dim = 1)
      Qinf(:) = abs(vr(:, iu))

      ! Steady-state populations
      !
      Pss = 0.0d0
      do is = 1, nstate
        do ju = 1, nbt
          if (bs%map(2, ju) /= is) cycle
          Pss(is) = Pss(is) + abs(bs%Mint(ju)) * abs(Qinf(ju))
        end do
      end do

      psum = 0.0
      do is = 1, nstate
        if (option%is_initial(is)) psum = psum + Pss(is)
      end do

      Pss(:)  = Pss(:)  / psum
      Qinf(:) = Qinf(:) / psum
      do is = 1, nstate
        ip%prob(is) = Pss(is)
        ip%fe(is)   = -kT * log(ip%prob(is))
      end do

      ! Steady-state flux through each boundary
      !
      ip%Sjk = 0.0d0
      do iu = 1, nbt
        ib         = bs%mapb(iu)
        ip%Sjk(ib) = abs(Qinf(iu))

        if (b%conv_direc(ib)) then
          ju         = bs%mapb_inv(-ib)
          ip%Sjk(ib) = abs(Qinf(ju))
        end if
      end do

      ! For output
      !
      ip%pair = bs%map
      ip%Qinf = Qinf

    end subroutine solve_steady_state
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine solve_time_integral(option, b, f, pp)
!-----------------------------------------------------------------------
!
!  Time-integrated populations (calc_Pint): pp%Pint, pp%Qint, pp%psum
!
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in)    :: option
      type(s_boundary), intent(in)    :: b
      type(s_func),     intent(in)    :: f
      type(s_pintprop), intent(inout) :: pp

      ! Local
      !
      type(s_bsystem) :: bs
      integer         :: nstate, nbt, nt_range, info
      real(8)         :: dt

      ! Dummy
      !
      integer :: is, iu, ju

      ! Arrays
      !
      real(8), allocatable :: Xuu(:, :), Qint(:), Pint(:)
      integer, allocatable :: ipiv(:)


      call build_boundary_system(option, b, f, bs)

      nstate   = option%nstate
      nbt      = bs%nbt
      nt_range = option%nt_range
      dt       = option%dt_out

      allocate(Xuu(nbt, nbt), Qint(nbt), Pint(nstate), ipiv(nbt))

      ! (I - Kint) Qint = Rint
      !
      Xuu = 0.0d0
      do ju = 1, nbt
        Xuu(ju, ju) = 1.0d0
        do iu = 1, nbt
          Xuu(iu, ju) = Xuu(iu, ju) - bs%Kint(iu, ju)
        end do
      end do

      Qint = bs%Rint
      ipiv = 0
      call dgesv(nbt, 1, Xuu, nbt, ipiv, Qint, nbt, info)

      ! Time-integrated populations
      !
      Pint = 0.0d0
      do is = 1, nstate
        if (option%is_dissoc(is)) cycle

        Pint(is) = time_integral(f%P0(0:nt_range, is), dt)
        do iu = 1, nbt
          if (bs%map(2, iu) /= is) cycle
          Pint(is) = Pint(is) + abs(bs%Mint(iu)) * abs(Qint(iu))
        end do
      end do

      pp%psum = 0.0
      do is = 1, nstate
        if (option%is_initial(is)) pp%psum = pp%psum + Pint(is)
      end do

      pp%Pint = Pint
      pp%Qint = Qint
      pp%pair = bs%map

    end subroutine solve_time_integral
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine write_steady(fname, option, ip)
!-----------------------------------------------------------------------
      implicit none

      character(*),    intent(in) :: fname
      type(s_option),  intent(in) :: option
      type(s_infprop), intent(in) :: ip

      ! I/O
      !
      integer :: io

      ! Dummy
      !
      integer :: is, iu


      call open_file(fname, io)
      do is = 1, option%nstate
        if (option%is_reflect(is) .or. option%is_product(is)) cycle
        write(io,'(i5, 2x, 2(e15.7,2x))') is, ip%prob(is), ip%fe(is)
      end do
      write(io,*)
      write(io,'("# Qinf")')
      do iu = 1, size(ip%Qinf)
        write(io,'(i5,2x,i5,2x,e15.7)') ip%pair(2, iu), ip%pair(1, iu), ip%Qinf(iu)
      end do
      close(io)

    end subroutine write_steady
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine write_pint(fname, option, pp, fname_qint)
!-----------------------------------------------------------------------
!
!  Write Pint to fname and, if fname_qint is given, Qint to fname_qint
!
!-----------------------------------------------------------------------
      implicit none

      character(*),           intent(in) :: fname
      type(s_option),         intent(in) :: option
      type(s_pintprop),       intent(in) :: pp
      character(*), optional, intent(in) :: fname_qint

      ! I/O
      !
      integer :: io

      ! Dummy
      !
      integer :: is, iu


      call open_file(fname, io)
      write(io,'("Pint InitTotal  ", e15.7)') pp%psum
      do is = 1, option%nstate
        if (option%is_dissoc(is) .or. option%is_reflect(is)) cycle
        write(io,'("Pint ", i9, 2x, e15.7)') is, pp%Pint(is)
      end do
      close(io)

      if (.not. present(fname_qint)) return

      call open_file(fname_qint, io)
      do iu = 1, size(pp%Qint)
        write(io,'(i9, 2x, i9, 2x, e15.7)') pp%pair(2, iu), pp%pair(1, iu), pp%Qint(iu)
      end do
      close(io)

    end subroutine write_pint
!-----------------------------------------------------------------------

end module mod_analyze_tinf
!=======================================================================
