!=======================================================================
module mod_analyze_ie_time
!=======================================================================
!
!  Time evolution by solving the integral equations (extrapolate)
!
!  The flux through each directed boundary u (is1 -> is2) is
!
!    Q_u(t) = R_{is2 is1}(t) [is1: initial]
!           + sum_{v -> is1} int_0^t K_{is2 is1 js1}(t') Q_v(t - t') dt'
!
!  and the populations follow dP_i/dt = sum_{u -> i} (Q_u - Q_{-u}).
!  K and R vanish after nt_life steps, so Q is kept only for the last
!  nt_life + 1 steps in a circular buffer.
!
!  Each step is computed in two passes:
!   1. (parallel over u) R and the convolution with Q at earlier steps
!   2. (sequential)      terms with K at t' = 0, which use Q of the
!                        current step, and reflecting boundaries
!
!  Output: <fhead>.pj  (P_i(t)), <fhead>.q (Q_u(t)),
!          <fhead>.tcf (t, sum of P over initial states, its integral)
!
!-----------------------------------------------------------------------
!$ use omp_lib
  use mod_util
  use mod_const
  use mod_input
  use mod_output
  use mod_ctrl
  use mod_iepdyn_type
  implicit none

  ! K_{is2 is1 js1}(t) > TinyFunction stored as a sparse list
  ! for each (is2, v = js1 -> is1)
  !
  type :: s_kernel_list
    integer              :: n = 0
    integer, allocatable :: it(:)    ! time step
    real(8), allocatable :: val(:)   ! K * dt
  end type s_kernel_list

  contains

!-----------------------------------------------------------------------
    subroutine solve_ie_time_evolution(output, option, b, f)
!-----------------------------------------------------------------------
      implicit none

      type(s_output),   intent(in)    :: output
      type(s_option),   intent(in)    :: option
      type(s_boundary), intent(in)    :: b
      type(s_func),     intent(inout) :: f

      ! I/O
      !
      integer :: io_tcf, io_q, io_p

      ! Local
      !
      integer :: nstate, nt_range, nt_extend, nboundary, nt_life, nbuf
      integer :: islot
      real(8) :: dt, psum, pint, time_sta

      ! Dummy
      !
      integer :: istep, is, ib, inflx

      ! Arrays
      !
      type(s_kernel_list), allocatable :: klist(:, :)   ! (nstate, -nb:nb)
      real(8),             allocatable :: Q(:, :)       ! (0:nbuf-1, -nb:nb)
      real(8),             allocatable :: qhist(:)      ! (-nb:nb)
      real(8),             allocatable :: P(:), Pnew(:)


      if (.not. option%extrapolate) return

      write(iw,*)
      write(iw,'("Solve_IE_Time_Evolution> Start propagation")')

      nstate    = option%nstate
      nt_range  = option%nt_range
      nt_extend = option%nt_extend
      dt        = option%dt_out
      nboundary = b%nboundary

      ! Memory length and sparse kernels
      !
      nt_life = get_memory_length(option, b, f)
      nbuf    = nt_life + 1

      allocate(klist(option%nstate, -nboundary:nboundary))
      call setup_kernel_list(option, b, f, nt_life, klist)

      allocate(Q(0:nbuf - 1, -nboundary:nboundary), qhist(-nboundary:nboundary))
      allocate(P(nstate), Pnew(nstate))
      Q    = 0.0d0
      P    = option%state_weight(1:nstate)
      pint = 0.0d0

      call open_file(trim(output%fhead)//'.tcf', io_tcf)
      call open_file(trim(output%fhead)//'.q',   io_q)
      call open_file(trim(output%fhead)//'.pj',  io_p)
      call write_q_header(io_q, b)

      time_sta = 0.0d0
      !$ time_sta = omp_get_wtime()

      do istep = 0, nt_extend

        if (mod(istep, 1000) == 0) then
          write(iw,'("Step: ", i20, " Time: ", f20.10)') istep, istep * dt
        end if

        islot       = mod(istep, nbuf)
        Q(islot, :) = 0.0d0

        ! Fluxes
        !
        call calc_flux_history(option, b, f, klist, Q, istep, nbuf, qhist)
        call calc_flux_current(option, b, klist, Q, istep, nbuf, qhist)

        ! Populations at this step (output) and at the next step
        !
        psum = sum(P, mask = option%is_initial(1:nstate))
        pint = pint + psum * dt

        do is = 1, nstate
          Pnew(is) = P(is)
          do inflx = 1, b%n_influx_boundary(is)
            ib       = b%influx_boundary(inflx, is)
            Pnew(is) = Pnew(is) + (Q(islot, ib) - Q(islot, -ib)) * dt
          end do
        end do

        if (mod(istep, option%nt_tcfout) == 0) then
          call write_step(io_tcf, io_q, io_p, b, dt * istep, psum, pint, &
                          Q(islot, :), P)
        end if

        P = Pnew

      end do

      !$ write(iw,'("Calculation time (sec): ", f15.7)') omp_get_wtime() - time_sta

      close(io_tcf)
      close(io_q)
      close(io_p)

    end subroutine solve_ie_time_evolution
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    function get_memory_length(option, b, f) result(nt_life)
!-----------------------------------------------------------------------
!
!  Last time step at which K (or R of an initial state) exceeds
!  TinyFunction, plus a margin of 10 steps
!
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in) :: option
      type(s_boundary), intent(in) :: b
      type(s_func),     intent(in) :: f
      integer                      :: nt_life

      ! Dummy
      !
      integer :: ib, is1, is2, js, istep


      nt_life = 0
      do ib = -b%nboundary, b%nboundary
        if (ib == 0) cycle
        is1 = b%b2p(1, ib)
        is2 = b%b2p(2, ib)

        do js = 1, option%nstate
          do istep = option%nt_range, nt_life + 1, -1
            if (f%K(istep, js, ib) > TinyFunction) then
              nt_life = istep
              exit
            end if
          end do
        end do

        if (option%is_initial(is1)) then
          do istep = option%nt_range, nt_life + 1, -1
            if (f%R(istep, is2, is1) > TinyFunction) then
              nt_life = istep
              exit
            end if
          end do
        end if
      end do

      nt_life = nt_life + 10

    end function get_memory_length
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine setup_kernel_list(option, b, f, nt_life, klist)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),      intent(in)    :: option
      type(s_boundary),    intent(in)    :: b
      type(s_func),        intent(in)    :: f
      integer,             intent(in)    :: nt_life
      type(s_kernel_list), intent(inout) :: klist(:, -b%nboundary:)

      ! Local
      !
      integer :: n, tmax

      ! Dummy
      !
      integer :: ib, jb, is1, is2, inflx, istep


      tmax = min(nt_life, option%nt_range)

      write(iw,'("Solve_IE_Time_Evolution> Construct K-matrix")')
      do ib = -b%nboundary, b%nboundary
        if (ib == 0) cycle
        is1 = b%b2p(1, ib)
        is2 = b%b2p(2, ib)

        do inflx = 1, b%n_influx_boundary(is1)
          jb = b%influx_boundary(inflx, is1)

          associate (kl => klist(is2, jb))
            n = count(f%K(0:tmax, is2, jb) > TinyFunction)
            if (allocated(kl%it)) deallocate(kl%it, kl%val)
            allocate(kl%it(n), kl%val(n))
            kl%n = 0
            do istep = 0, tmax
              if (f%K(istep, is2, jb) > TinyFunction) then
                kl%n          = kl%n + 1
                kl%it (kl%n)  = istep
                kl%val(kl%n)  = f%K(istep, is2, jb)
              end if
            end do
            write(iw,'(4i8)') is2, is1, b%b2p(1, jb), kl%n
          end associate

        end do
      end do

    end subroutine setup_kernel_list
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine calc_flux_history(option, b, f, klist, Q, istep, nbuf, qhist)
!-----------------------------------------------------------------------
!
!  qhist(u) = R term + convolution of K (t' >= 1 step) with earlier Q
!
!-----------------------------------------------------------------------
      implicit none

      type(s_option),      intent(in)  :: option
      type(s_boundary),    intent(in)  :: b
      type(s_func),        intent(in)  :: f
      type(s_kernel_list), intent(in)  :: klist(:, -b%nboundary:)
      real(8),             intent(in)  :: Q(0:, -b%nboundary:)
      integer,             intent(in)  :: istep, nbuf
      real(8),             intent(out) :: qhist(-b%nboundary:)

      ! Local
      !
      real(8) :: qval, rval, dt
      integer :: islot0, kfirst

      ! Dummy
      !
      integer :: ib, jb, is1, is2, inflx, k, islot


      dt     = option%dt_out
      islot0 = mod(istep, nbuf)
      qhist  = 0.0d0

      !$omp parallel do private(ib, jb, is1, is2, inflx, k, kfirst, islot, qval, rval) &
      !$omp schedule(dynamic)
      do ib = -b%nboundary, b%nboundary
        if (ib == 0) cycle

        is1  = b%b2p(1, ib)
        is2  = b%b2p(2, ib)
        qval = 0.0d0

        if (istep <= option%nt_range .and. option%is_initial(is1)) then
          qval = qval + f%R(istep, is2, is1)
        end if

        if (istep > 0) then
          do inflx = 1, b%n_influx_boundary(is1)
            jb   = b%influx_boundary(inflx, is1)
            rval = 0.0d0
            associate (kl => klist(is2, jb))
              kfirst = 1
              if (kl%n > 0) then
                if (kl%it(1) == 0) kfirst = 2     ! current step: pass 2
              end if
              do k = kfirst, kl%n
                if (kl%it(k) > istep) exit
                islot = islot0 - kl%it(k)
                if (islot < 0) islot = islot + nbuf
                rval  = rval + dt * kl%val(k) * Q(islot, jb)
              end do
            end associate
            qval = qval + rval
          end do
        end if

        qhist(ib) = qval
      end do
      !$omp end parallel do

    end subroutine calc_flux_history
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine calc_flux_current(option, b, klist, Q, istep, nbuf, qhist)
!-----------------------------------------------------------------------
!
!  Q(u) at the current step: qhist + K(t' = 0) terms (in the order of u,
!  with Q of the current step computed so far), reflecting boundaries
!  and constant Qij
!
!-----------------------------------------------------------------------
      implicit none

      type(s_option),      intent(in)    :: option
      type(s_boundary),    intent(in)    :: b
      type(s_kernel_list), intent(in)    :: klist(:, -b%nboundary:)
      real(8),             intent(inout) :: Q(0:, -b%nboundary:)
      integer,             intent(in)    :: istep, nbuf
      real(8),             intent(in)    :: qhist(-b%nboundary:)

      ! Local
      !
      real(8) :: qval, dt

      ! Dummy
      !
      integer :: ib, jb, is1, is2, inflx, islot


      dt    = option%dt_out
      islot = mod(istep, nbuf)

      do ib = -b%nboundary, b%nboundary
        if (ib == 0) cycle

        if (option%use_reflection_state) then
          if (b%conv_direc(-ib)) cycle
        end if

        if (option%use_constant_Qij) then
          if (b%is_cQij(ib)) then
            Q(islot, ib) = b%cQij(ib)
            cycle
          end if
        end if

        is1  = b%b2p(1, ib)
        is2  = b%b2p(2, ib)
        qval = qhist(ib)

        if (istep > 0) then
          do inflx = 1, b%n_influx_boundary(is1)
            jb = b%influx_boundary(inflx, is1)
            associate (kl => klist(is2, jb))
              if (kl%n > 0) then
                if (kl%it(1) == 0) qval = qval + dt * kl%val(1) * Q(islot, jb)
              end if
            end associate
          end do
        end if

        Q(islot, ib) = qval

        if (option%use_reflection_state) then
          if (b%conv_direc(ib)) then
            Q(islot, -ib) = Q(islot, ib)
            Q(islot,  ib) = 0.0d0
          end if
        end if

      end do

    end subroutine calc_flux_current
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine write_q_header(io_q, b)
!-----------------------------------------------------------------------
      implicit none

      integer,          intent(in) :: io_q
      type(s_boundary), intent(in) :: b

      ! Dummy
      !
      integer :: ib, icol


      icol = 1
      do ib = -b%nboundary, b%nboundary
        if (ib == 0) cycle
        icol = icol + 1
        write(io_q, '("# Col. ", i0, " : ", i0, " <--- ", i0)') icol, b%b2p(2, ib), b%b2p(1, ib)
      end do

    end subroutine write_q_header
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine write_step(io_tcf, io_q, io_p, b, t, psum, pint, Qt, P)
!-----------------------------------------------------------------------
      implicit none

      integer,          intent(in) :: io_tcf, io_q, io_p
      type(s_boundary), intent(in) :: b
      real(8),          intent(in) :: t, psum, pint
      real(8),          intent(in) :: Qt(-b%nboundary:)
      real(8),          intent(in) :: P(:)

      ! Dummy
      !
      integer :: ib, is


      write(io_tcf, '(3(e15.7,2x))') t, truncate_tiny_val(psum), pint

      write(io_q,'(e15.7,2x)', advance = 'no') t
      do ib = -b%nboundary, b%nboundary
        if (ib == 0) cycle
        write(io_q,'(e15.7,2x)', advance = 'no') Qt(ib)
      end do
      write(io_q,*)

      write(io_p,'(e15.7,2x)', advance = 'no') t
      do is = 1, size(P)
        write(io_p,'(e15.7,2x)', advance = 'no') truncate_tiny_val(P(is))
      end do
      write(io_p,*)

    end subroutine write_step
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    pure function truncate_tiny_val(val)
!-----------------------------------------------------------------------
!
!  Values below TinyFunction are written as zero
!
!-----------------------------------------------------------------------
      implicit none

      real(8), intent(in) :: val
      real(8)             :: truncate_tiny_val


      if (abs(val) < TinyFunction) then
        truncate_tiny_val = 0.0d0
      else
        truncate_tiny_val = val
      end if

    end function truncate_tiny_val
!-----------------------------------------------------------------------

end module mod_analyze_ie_time
!=======================================================================
