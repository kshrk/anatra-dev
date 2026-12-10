!=======================================================================
module mod_analyze
!=======================================================================
  use mod_util
  use mod_const
  use mod_input
  use mod_output
  use mod_ctrl
  use mod_iepdyn_type
  use mod_random
  use mod_analyze_boundary
  use mod_analyze_kernel
  use mod_analyze_rij
  use mod_analyze_kijk
  use mod_analyze_mij
  use mod_analyze_p0
  use mod_analyze_alias
  use mod_analyze_fjio
  use mod_analyze_tinf
  use mod_analyze_ie_time
  implicit none

  private
  public :: analyze

  contains

!-----------------------------------------------------------------------
    subroutine analyze(input, output, option)
!-----------------------------------------------------------------------
!
!  Main driver of IEPDYN
!
!   1. Read histograms / time series and compute K, R, M, P0
!   2. (use_weight_for_Kijk) determine weights of trajectory groups
!   3. (alias_state_ids)     add aliased states
!   4. Write functions involved in the integral equations (IEs)
!   5. (calc_Steady / calc_Pint) solve steady-state or
!                                time-integrated problems
!   6. (check_cumulative)    cumulative analysis
!   7. (extrapolate)         solve IEs on an extended time scale
!
!-----------------------------------------------------------------------
      implicit none

      type(s_input),       intent(in)    :: input
      type(s_output),      intent(in)    :: output
      type(s_option),      intent(inout) :: option

      ! Local
      !
      type(s_func)     :: f
      type(s_inpcond)  :: ic
      type(s_boundary) :: b
      type(s_fwrk)     :: fwrk
      type(s_infprop)  :: ip
      type(s_pintprop) :: pp
      integer          :: iseed
      logical          :: is_gen

      ! Arrays
      !
      real(8), allocatable :: Sjk(:, :)


      iseed = option%iseed
      call get_seed         (iseed)
      call initialize_random(iseed)

      ! Merge file lists and read unperturbed-state ids
      !
      call merge_filelist(input, ic)
      call setup_perturb (input, option, ic)

      ! Calculate Kernels
      !
      call calc_kernels(input, output, option, ic, b, f, fwrk, &
                        set_boundary = .true., verbose = .true.)

      ! Determine weights of trajectory groups
      ! (if use_weight_for_Kijk = .true.)
      !
      if (option%use_weight_for_Kijk) then

        call calc_biased_kernels(output, option, ic, b, fwrk, &
                                 verbose = .false.)

        if (option%update_weight) then
          call iterate_weights(output, option, ic, b, f, fwrk, ip, Sjk, &
                               verbose = .true.)
        end if

        ! Re-calculate weighted kernels to remove boundary cond.
        !
        call finalize_weighted_kernels(output, option, b, f, fwrk, Sjk)

        ! Remove temporary files of trajectory-group kernels
        !
        call delete_fj_bin(output, option)

        if (option%output_histogram) then
          is_gen = .false.
          call output_Kijk_hist(option, output, fwrk, is_gen)
          call output_Rij_hist (option, output, f, is_gen)
        end if

      end if

      ! Aliased states
      ! Note: nstate is changed to nstate + nalias in the following routine
      !
      if (option%nalias > 0) then
        call add_aliased_states(option, b, f, fwrk) 
      end if

      ! Write functions involved in the integral equations (IEs) as inputs
      !
      call write_IEfunc(output, option, b, f)

      ! Setup boundary conditions and constant Qij
      !
      call setup_boundary_cond(option, b, f)
      call setup_constant_Qij (input, option, b)

      ! Evaluate steady-state or time-integrated properties
      ! (calc_Steady has priority if both are specified)
      !
      if (option%calc_Steady) then
        call solve_steady_state(option, b, f, ip)
        call write_steady(trim(output%fhead)//'.steady', option, ip)
      else if (option%calc_Pint) then
        call solve_time_integral(option, b, f, pp)
        call write_pint_result(output, option, pp, '')
      end if

      ! Conduct Cumulative analysis 
      ! (if check_cumulative = .true.)
      !
      call calc_cumulative(input, output, option, b, ic, fwrk)

      ! Time evolution of Pj and Qij on an extended time scale
      ! by solving IEs (if extrapolate = .true.)
      !
      call solve_ie_time_evolution(output, option, b, f)

    end subroutine analyze
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine iterate_weights(output, option, ic, b, f, fwrk, ip, Sjk, verbose)
!-----------------------------------------------------------------------
!
!  Self-consistent determination of the weights of trajectory groups.
!  Each iteration mixes the group kernels with the current weights,
!  solves the steady-state problem, and updates option%state_weight.
!
!   weight_type = 0, 1 : mix group kernels directly
!   weight_type = 2    : weights include Sjk from patched kernels
!
!-----------------------------------------------------------------------
      implicit none

      type(s_output),       intent(in)    :: output
      type(s_option),       intent(inout) :: option
      type(s_inpcond),      intent(in)    :: ic
      type(s_boundary),     intent(inout) :: b
      type(s_func),         intent(inout) :: f
      type(s_fwrk),         intent(inout) :: fwrk
      type(s_infprop),      intent(inout) :: ip
      real(8), allocatable, intent(inout) :: Sjk(:, :)
      logical,              intent(in)    :: verbose

      ! Local
      !
      type(s_func) :: fbc

      ! Dummy
      !
      integer :: iter


      do iter = 1, option%niter_for_weight

        if (verbose) then
          write(iw,*)
          write(iw,'("Iteration for determining weights: ", i0)') iter 
          write(iw,*)
        end if

        if (option%weight_type == 2) then

          ! f receives the mixed kernels without boundary conditions;
          ! the steady state is solved for a copy
          !
          call update_patch_weighted_kernels(output, option, ic, b, f, fwrk, ip, Sjk)
          fbc = f
          call setup_boundary_cond(option, b, fbc)
          call solve_steady_state       (option, b, fbc, ip)

        else

          call calc_weighted_kernels(output, option, b, f, fwrk)
          call calc_Mjk_from_Kijk   (option, b, f)
          if (verbose) call check_Kijk(option, b, f)
          call setup_boundary_cond  (option, b, f)
          call solve_steady_state         (option, b, f, ip)

        end if

        call update_weight(option, ip, verbose = verbose)

      end do

    end subroutine iterate_weights
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine update_patch_weighted_kernels(output, option, ic, b, f, fwrk, ip, Sjk)
!-----------------------------------------------------------------------
!
!  weight_type = 2:
!  For each trajectory group, the kernels are patched by those of the
!  group and Sjk of the patched system is computed. The kernels are
!  then mixed with weights state_weight * Sjk.
!
!-----------------------------------------------------------------------
      implicit none

      type(s_output),       intent(in)    :: output
      type(s_option),       intent(in)    :: option
      type(s_inpcond),      intent(in)    :: ic
      type(s_boundary),     intent(inout) :: b
      type(s_func),         intent(inout) :: f
      type(s_fwrk),         intent(inout) :: fwrk
      type(s_infprop),      intent(inout) :: ip
      real(8), allocatable, intent(inout) :: Sjk(:, :)

      ! Local
      !
      type(s_func) :: fpatch

      ! Dummy
      !
      integer :: istate


      if (.not. allocated(Sjk)) then
        allocate(Sjk(-b%nboundary:b%nboundary, option%nstate))
      end if
      Sjk = 0.0d0

      do istate = 1, option%nstate 

        if (ic%nfile_each_state(istate) == 0) cycle

        fpatch           = f
        fpatch%nstep_tot = 0
        call calc_patch_kernels (istate, output, option, b, fpatch)
        call calc_Mjk_from_Kijk (option, b, fpatch)
        call setup_boundary_cond(option, b, fpatch)
        call solve_steady_state       (option, b, fpatch, ip)
        Sjk(:, istate) = ip%Sjk(:)

      end do

      ! Note: components of fpatch other than K and M are those of the
      !       last patched group
      !
      call calc_weighted_kernels(output, option, b, fpatch, fwrk, Sjk = Sjk)
      call calc_Mjk_from_Kijk   (option, b, fpatch)
      f = fpatch

    end subroutine update_patch_weighted_kernels
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine finalize_weighted_kernels(output, option, b, f, fwrk, Sjk)
!-----------------------------------------------------------------------
!
!  Re-calculate weighted kernels with the final weights
!  (to remove the boundary conditions used during the iteration)
!
!-----------------------------------------------------------------------
      implicit none

      type(s_output),       intent(in)    :: output
      type(s_option),       intent(in)    :: option
      type(s_boundary),     intent(inout) :: b
      type(s_func),         intent(inout) :: f
      type(s_fwrk),         intent(inout) :: fwrk
      real(8), allocatable, intent(inout) :: Sjk(:, :)


      if (option%weight_type == 2) then
        call calc_weighted_kernels(output, option, b, f, fwrk, Sjk = Sjk)
      else
        call calc_weighted_kernels(output, option, b, f, fwrk)
      end if
      call calc_Mjk_from_Kijk(option, b, f)
      call check_Kijk        (option, b, f)

    end subroutine finalize_weighted_kernels
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine write_IEfunc(output, option, b, f) 
!-----------------------------------------------------------------------
      implicit none
      
      type(s_output),   intent(in)    :: output
      type(s_option),   intent(in)    :: option 
      type(s_boundary), intent(in)    :: b
      type(s_func),     intent(inout) :: f 


      write(iw,*)
      write(iw,'("Analyze> Write functions involved in IEs")')
      call write_Rij   (output, option, b, f)
      call write_P0    (output, option, f)
      call write_Kijk  (output, option, b, f)
      call write_Mjk   (output, option, b, f)
      write(iw,'(">> Done")')

!
    end subroutine write_IEfunc
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine setup_constant_Qij(input, option, b) 
!-----------------------------------------------------------------------
      implicit none

      type(s_input),    intent(in)    :: input
      type(s_option),   intent(in)    :: option 
      type(s_boundary), intent(inout) :: b

      ! I/O
      !
      integer :: io

      ! Local
      !
      integer :: nb 

      ! Dummy
      !
      integer                :: is, js, ib
      real(8)                :: val
      character(len=MaxChar) :: line


      if (.not. option%use_constant_Qij) return

      write(iw,*)
      write(iw,'("Analyze> Setup constant Qij")')

      ! Setup
      !
      nb = b%nboundary

      ! Allocate
      !
      if (.not. allocated(b%is_cQij)) then
        allocate(b%is_cQij(-nb:nb))
        allocate(b%cQij(-nb:nb))
      end if
      b%is_cQij = .false.
      b%cQij    = 0.0d0

      ! Read
      !
      if (trim(input%f_cQij) == '') then
        write(iw,'("Setup_Constant_Qij> Error.")')
        write(iw,'("f_cQij should be specified in input_param if use_constant_Qij = .true.")')
        stop
      end if
      call open_file(input%f_cQij, io)

      do while (.true.)
        read(io, '(a)', end = 100) line
        if (line(1:1) == "#") cycle
        read(line, *) is, js, val

        ib = b%p2b(is, js)
        if (ib == 0) then
          write(iw,'("Setup_Constant_Qij> Error.")')
          write(iw,'("Constant-Qij value at unconnected (i, j) &
                     &has been detected")')
          stop
        end if
        b%is_cQij(ib) = .true.
        b%cQij(ib)    = val

        write(iw,'(i5,2x,i5,2x,e15.7)') is, js, b%cQij(ib)
      end do

 100  close(io)
      write(iw,'(">> Done")')
!
    end subroutine setup_constant_Qij
!-----------------------------------------------------------------------


!-----------------------------------------------------------------------
    subroutine calc_cumulative(input, output, option, b, ic, fwrk) 
!-----------------------------------------------------------------------
!
!  Cumulative analysis: the steady-state (calc_Steady) or
!  time-integrated (calc_Pint) properties are computed with an
!  increasing (cumdirec = INCREASE) or decreasing (DECREASE) number of
!  trajectory files and written to <fhead>.steady.NNNN / .int.NNNN.
!  States in is_errex always use all the files.
!
!-----------------------------------------------------------------------
      implicit none
     
      type(s_input),    intent(in)    :: input 
      type(s_output),   intent(in)    :: output
      type(s_option),   intent(in)    :: option
      type(s_boundary), intent(inout) :: b
      type(s_inpcond),  intent(inout) :: ic 
      type(s_fwrk),     intent(inout) :: fwrk 

      ! Local
      !
      type(s_option)   :: opt
      type(s_func)     :: fs
      type(s_pintprop) :: pp
      character(len=8) :: suffix
      real(8), allocatable :: Sjk(:, :)

      ! Dummy
      !
      integer :: iblock

      ! Array
      !
      type(s_infprop), allocatable :: ipse(:)


      if (.not. option%check_cumulative) return 

      write(iw,*)
      write(iw,'("Analyze> Start Cumulative analysis of steady-state properties")')

      allocate(ipse(option%ncum))

      do iblock = 1, option%ncum
      
        write(iw,'("Block ", i0)') iblock

        ! Each block starts from the original settings
        !
        opt              = option
        opt%state_weight = option%state_weight_unnorm / sum(option%state_weight_unnorm)

        ! Set Start and End trajectories 
        !
        call set_cumulative_block(opt, ic, iblock)

        ! Calculate Kernels from the files in this block
        !
        call calc_kernels(input, output, opt, ic, b, fs, fwrk, &
                          set_boundary = .false., verbose = .false.)

        if (opt%use_weight_for_Kijk) then
          if (iblock == 1) then
            call calc_biased_kernels(output, opt, ic, b, fwrk, &
                                     verbose = .false.)
          else
            call calc_biased_kernels(output, opt, ic, b, fwrk, &
                                     is_errex = opt%is_errex, verbose = .false.)
          end if

          if (opt%update_weight) then
            call iterate_weights(output, opt, ic, b, fs, fwrk, ipse(iblock), &
                                 Sjk, verbose = .false.)
          end if

          call finalize_weighted_kernels(output, opt, b, fs, fwrk, Sjk)

        end if

        ! Solve steady-state or time-integrated problem
        ! (calc_Pint has priority if both are specified)
        !
        if (opt%calc_Pint) then

          ! Dissociation states are not reflecting
          !
          call remove_dissoc_from_reflection(opt)

          ! Initial weights from steady-state populations
          ! (if determined by the weight iteration)
          !
          if (allocated(ipse(iblock)%prob)) then
            call update_weight(opt, ipse(iblock), make_init = .true., verbose = .false.)
          end if

          call normalize_Rij       (opt, fs)
          call running_integral_Rij(opt, fs)
          call calc_P0_from_Rij    (opt, b, fs)

        end if

        ! Setup Boundary conditions
        !
        call setup_boundary_cond(opt, b, fs)

        ! Calculate time-integrated or steady-state properties
        !
        write(suffix,'(".",i4.4)') iblock
        if (opt%calc_Pint) then
          call solve_time_integral(opt, b, fs, pp)
          call write_pint_result(output, opt, pp, trim(suffix))
        else if (opt%calc_Steady) then
          call solve_steady_state(opt, b, fs, ipse(iblock))
          call write_steady(trim(output%fhead)//'.steady'//trim(suffix), opt, ipse(iblock))
        end if

      end do 

      if (option%use_weight_for_Kijk) call delete_fj_bin(output, option)

    end subroutine calc_cumulative
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine write_pint_result(output, option, pp, suffix)
!-----------------------------------------------------------------------
!
!  <fhead>.int<suffix> (and <fhead>.qint<suffix> if init_type = Q)
!
!-----------------------------------------------------------------------
      implicit none

      type(s_output),   intent(in) :: output
      type(s_option),   intent(in) :: option
      type(s_pintprop), intent(in) :: pp
      character(*),     intent(in) :: suffix


      if (option%init_type == InitTypeQ) then
        call write_pint(trim(output%fhead)//'.int'//suffix, option, pp, &
                        fname_qint = trim(output%fhead)//'.qint'//suffix)
      else
        call write_pint(trim(output%fhead)//'.int'//suffix, option, pp)
      end if

    end subroutine write_pint_result
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine update_weight(option, ip, make_init, verbose)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),    intent(inout) :: option
      type(s_infprop),   intent(inout) :: ip
      logical, optional, intent(in)    :: make_init
      logical, optional, intent(in)    :: verbose

      ! Local
      !
      integer :: nstate
      real(8) :: wsum
      logical :: mi, vb

      ! Dummy
      !
      integer :: is


      ! Setup
      !
      nstate = option%nstate

      vb = .true.
      if (present(verbose)) then
        vb = verbose
      end if

      ! Update 
      !
      mi = .false.
      if (present(make_init)) then
        mi = make_init
      end if

      if (mi) then
        wsum = 0.0d0
        do is = 1, nstate
          if (option%is_initial(is)) then
            wsum = wsum + ip%prob(is)
          else
            ip%prob(is) = 0.0d0
          end if 
        end do
        option%state_weight(:) = ip%prob(:) / wsum
      else
        wsum                   = sum(ip%prob(:))
        option%state_weight(:) = ip%prob(:) / wsum
      end if

      if (vb) then
        write(iw,'("[ updated weights ]")')
        do is = 1, nstate
          write(iw,'(i5,2x,f20.10)') is, option%state_weight(is)
        end do
      end if

    end subroutine update_weight
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine set_cumulative_block(option, ic, iblock)
!-----------------------------------------------------------------------
!
!  Select files used in block iblock (ic%use_file).
!  For each unperturbed state with n files (block size n / ncum),
!    INCREASE : files    1 ... iblock * size
!    DECREASE : files (iblock - 1) * size + 1 ... n
!  Files of states in is_errex and files without unperturbed-state id
!  are always used.
!
!-----------------------------------------------------------------------
      implicit none

      type(s_option),  intent(in)    :: option
      type(s_inpcond), intent(inout) :: ic
      integer,         intent(in)    :: iblock

      ! Local
      !
      integer :: n, block_size

      ! Dummy
      !
      integer :: is, ifile

      ! Arrays
      !
      integer :: ista(option%nstate), iend(option%nstate)


      write(iw,'("  File block")')
      do is = 1, option%nstate

        n          = ic%nfile_each_state(is)
        block_size = n / option%ncum

        if (option%is_errex(is)) then
          ista(is) = 1
          iend(is) = n
        else if (option%cumdirec == CumDirecIncrease) then
          ista(is) = 1
          iend(is) = block_size * iblock
        else
          ista(is) = block_size * (iblock - 1) + 1
          iend(is) = n
        end if

        write(iw,'(2x,"State ", i5, " : ", i0,2x,i0)') is, ista(is), iend(is) 

      end do
      write(iw,*)

      do ifile = 1, ic%nfile
        is = ic%unperturbed_ids(ifile)
        if (is <= 0) then
          ic%use_file(ifile) = .true.
        else
          ic%use_file(ifile) = ic%rank_in_state(ifile) >= ista(is) .and. &
                               ic%rank_in_state(ifile) <= iend(is)
        end if
      end do

    end subroutine set_cumulative_block
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine remove_dissoc_from_reflection(option)
!-----------------------------------------------------------------------
      implicit none

      type(s_option), intent(inout) :: option

      ! Dummy
      !
      integer :: is, js


      where (option%is_dissoc) option%is_reflect = .false.

      option%reflection_state_ids = NotSpecified
      js = 0
      do is = 1, option%nstate
        if (option%is_reflect(is)) then
          js = js + 1
          option%reflection_state_ids(js) = is 
        end if
      end do
      option%nreflect = js

    end subroutine remove_dissoc_from_reflection
!-----------------------------------------------------------------------

end module mod_analyze
!=======================================================================
