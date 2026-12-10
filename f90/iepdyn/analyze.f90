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
  use mod_analyze_pint
  use mod_analyze_reacdyn
  implicit none

  private
  public :: analyze

  contains

!-----------------------------------------------------------------------
    subroutine analyze(input, output, option)
!-----------------------------------------------------------------------
      implicit none

      type(s_input),       intent(in)    :: input
      type(s_output),      intent(in)    :: output
      type(s_option),      intent(inout) :: option

      ! I/O
      !

      ! Local
      !
      type(s_func)     :: f, fpatch
      type(s_inpcond)  :: ic
      type(s_boundary) :: boundary
      type(s_fwrk)     :: fwrk
      type(s_infprop)  :: ip

      integer :: iseed
      integer :: niter
      logical :: is_gen

      integer :: nstate, nt_range, nboundary
      logical :: calc_Pint, calc_Steady

      ! Dummy
      !
      integer :: iter, istate

      ! Arrays
      !
      real(8),      allocatable :: Sjk(:, :)

      ! Setup
      !
      fwrk%nkmax  = option%nkmax
      niter       = option%niter_for_weight
      nstate      = option%nstate
      nt_range    = option%nt_range
      calc_Pint   = option%calc_Pint
      calc_Steady = option%calc_Steady

      iseed = option%iseed
      call get_seed         (iseed)
      call initialize_random(iseed)

      ! Merge file lists
      !
      call merge_filelist(input, ic)

      ! Read Unperturbed_ID file 
      ! (if use_perturbed_traj = .true.)
      !
      call setup_perturb(input, option, ic)

      ! Calculate Kernels
      !
      call calc_kernels(input, output, option, ic, boundary, f, fwrk, &
                        set_boundary = .true., verbose = .true.)

      nboundary = boundary%nboundary

      if (option%use_weight_for_Kijk) then

        option%calc_Pint   = .false.
        option%calc_Steady = .true.

        call calc_biased_kernels  (output, option, ic, boundary, fwrk, &
                                   verbose = .false.)

        if (option%update_weight) then
          do iter = 1, niter
            write(iw,*)
            write(iw,'("Iteration for determining weights: ", i0)') iter 
            write(iw,*)

            if (option%weight_type == 0 .or. option%weight_type == 1) then
              call calc_weighted_kernels(output, option, boundary, f, fwrk)
              call calc_Mjk_from_Kijk   (option, boundary, f)
              call check_Kijk           (option, boundary, f)
              call setup_boundary_cond  (option, boundary, f)
              call reacdyn_pint(output, option, boundary, f, ip, write_steady = .false.)
              call update_weight        (option, ip)

            else if (option%weight_type == 2) then


              ! Allocate
              !
              if (.not. allocated(fpatch%R)) then
                allocate(fpatch%R   (0:nt_range, nstate, nstate))
                allocate(fpatch%Rint(0:nt_range, nstate, nstate))
                allocate(fpatch%P0  (0:nt_range, nstate))
                allocate(fpatch%K(0:nt_range, nstate, -nboundary:nboundary))
                allocate(fpatch%M(0:nt_range, -nboundary:nboundary))
                allocate(fpatch%hit_count(-nboundary:nboundary))
              end if

              if (.not. allocated(Sjk)) then
                allocate(Sjk(-nboundary:nboundary, nstate))
              end if

              Sjk = 0.0d0

              ! Loop for patch
              !

              do istate = 1, nstate 

                if (ic%nfile_each_state(istate) == 0) cycle

                ! Initialize
                !
                fpatch%R         = 0.0d0
                fpatch%Rint      = 0.0d0
                fpatch%P0        = 0.0d0
                fpatch%K         = 0.0d0
                fpatch%M         = 0.0d0
                fpatch%hit_count = 0.0d0
                fpatch%nstep_tot = 0.0d0

                fpatch%K         = f%K
                fpatch%M         = f%M
                fpatch%P0        = f%P0
                fpatch%R         = f%R
                fpatch%Rint      = f%Rint
                fpatch%hit_count = f%hit_count

                ! Construct patched kernels
                !
                call calc_patch_kernels(istate, output, option, boundary, fpatch)
                call calc_Mjk_from_Kijk(option, boundary, fpatch)
                call setup_boundary_cond(option, boundary, fpatch)
                call reacdyn_pint(output, option, boundary, fpatch, ip, write_steady = .false.)
                Sjk(:, istate) = ip%Sjk(:)

                
              end do

              call calc_weighted_kernels(output, option, boundary, fpatch, fwrk, Sjk = Sjk)
              call calc_Mjk_from_Kijk   (option, boundary, fpatch)

              f = fpatch

              call setup_boundary_cond  (option, boundary, fpatch)
              call reacdyn_pint(output, option, boundary, fpatch, ip, write_steady = .false.)
              call update_weight        (option, ip)

            end if
          end do
        end if

        ! Re-calculate weighted kernels to remove boundary cond.
        !
        if (option%weight_type == 0 .or. option%weight_type == 1) then
          call calc_weighted_kernels(output, option, boundary, f, fwrk)
        else if (option%weight_type == 2) then
          call calc_weighted_kernels(output, option, boundary, f, fwrk, Sjk = Sjk)
        end if
        call calc_Mjk_from_Kijk   (option, boundary, f)
        call check_Kijk           (option, boundary, f)

        ! Remove temporary files of trajectory-group kernels
        !
        call delete_fj_bin(output, option)

        if (option%output_histogram) then
          is_gen = .false.
          call output_Kijk_hist(option, output, fwrk, is_gen)
          call output_Rij_hist (option, output, f, is_gen)
        end if

        option%calc_Pint   = calc_Pint
        option%calc_Steady = calc_Steady

      end if

      if (option%nalias > 0) then
        ! Note: After calling a following subroutine, nstate will be changed to nstate + nalias
        call add_aliased_states(option, boundary, f, fwrk) 
      end if

      ! Write functions involved in the integral equations (IEs) as inputs
      !
      call write_IEfunc(output, option, boundary, f)

      ! Setup boundary conditions 
      !
      call setup_boundary_cond(option, boundary, f)

      ! Setup constant Qij 
      ! (if use_constant_Qij = .true.)
      !
      call setup_constant_Qij(option, boundary)

      ! Evaluate steady-state properties 
      ! (if check_Pint = .true. or check_Steady = .true.)
      !
      if (option%calc_Pint .and. option%calc_Steady) then
        option%calc_Pint = .false.
      end if

      call reacdyn_pint(output, option, boundary, f, ip, write_steady = .true.)
      option%calc_Pint = calc_Pint

      ! Conduct Cumulative analysis 
      ! (if check_cumulative = .true.)
      !
      call calc_cumulative(input, output, option, boundary, ic, fwrk)



      ! Extend timescale of Pj by solving IEs
      ! (if extrapolate = .true.)
      call reacdyn_tcf(output, option, boundary, f)

    end subroutine analyze
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine write_IEfunc(output, option, boundary, f) 
!-----------------------------------------------------------------------
      implicit none
      
      type(s_output),   intent(in)    :: output
      type(s_option),   intent(in)    :: option 
      type(s_boundary), intent(in)    :: boundary
      type(s_func),     intent(inout) :: f 


      write(iw,*)
      write(iw,'("Analyze> Write functions involved in IEs")')
      call write_Rij   (output, option, boundary, f)
      call write_P0    (output, option, f)
      call write_Kijk  (output, option, boundary, f)
      call write_Mjk   (output, option, boundary, f)
      write(iw,'(">> Done")')

!
    end subroutine write_IEfunc
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine setup_constant_Qij(option, boundary) 
!-----------------------------------------------------------------------
      implicit none
      
      type(s_option),   intent(in)    :: option 
      type(s_boundary), intent(inout) :: boundary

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
      nb = boundary%nboundary

      ! Allocate
      !
      if (.not. allocated(boundary%is_cQij)) then
        allocate(boundary%is_cQij(-nb:nb))
        allocate(boundary%cQij(-nb:nb))
      end if
      boundary%is_cQij = .false.
      boundary%cQij    = 0.0d0

      ! Read
      !
      call open_file(option%f_cQij, io)

      do while (.true.)
        read(io, '(a)', end = 100) line
        if (line(1:1) == "#") cycle
        read(line, *) is, js, val

        ib = boundary%p2b(is, js)
        if (ib == 0) then
          write(iw,'("Setup_Constant_Qij> Error.")')
          write(iw,'("Constant-Qij value at unconnected (i, j) &
                     &has been detected")')
          stop
        end if
        boundary%is_cQij(ib) = .true.
        boundary%cQij(ib)    = val

        write(iw,'(i5,2x,i5,2x,e15.7)') is, js, boundary%cQij(ib)
      end do

 100  close(io)
      write(iw,'(">> Done")')
!
    end subroutine setup_constant_Qij
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine calc_cumulative(input, output, option, boundary, ic, fwrk) 
!-----------------------------------------------------------------------
      implicit none
     
      type(s_input),    intent(in)    :: input 
      type(s_output),   intent(in)    :: output
      type(s_option),   intent(inout) :: option
      type(s_boundary), intent(inout) :: boundary
      type(s_inpcond),  intent(inout) :: ic 
      type(s_fwrk),     intent(inout) :: fwrk 

      ! I/O
      !
      character(len=MaxChar) :: fname

      ! Local
      !
      integer      :: nstate, block_size, niter
      logical      :: calc_Pint, calc_Steady 
      type(s_func) :: fs
      integer      :: nreflect, reflection_state_ids(MaxStates)

      ! Dummy
      !
      integer :: is, js, iblock, iter

      ! Array
      !
      type(s_infprop), allocatable :: ipse(:)
      logical,         allocatable :: is_dissoc(:)
      logical,         allocatable :: is_reflect(:)
      real(8),         allocatable :: state_weight(:)


      if (.not. option%check_cumulative) return 

      write(iw,*)
      write(iw,'("Analyze> Start Cumulative analysis of steady-state properties")')

      ! Setup
      !
      nstate               = option%nstate
      niter                = option%niter_for_weight
      calc_Steady          = option%calc_Steady
      calc_Pint            = option%calc_Pint
      nreflect             = option%nreflect
      reflection_state_ids = option%reflection_state_ids

      ! Allocate
      !
      allocate(ipse(option%ncum))
      allocate(is_dissoc(nstate))
      allocate(is_reflect(nstate))
      allocate(state_weight(nstate))

      is_dissoc    = option%is_dissoc
      is_reflect   = option%is_reflect
      state_weight = option%state_weight_unnorm / sum(option%state_weight_unnorm)

      do iblock = 1, option%ncum
      
        write(iw,'("Block ", i0)') iblock

        ! Initialize
        !
        option%state_weight = state_weight

        ! Set Start and End trajectories 
        !
        write(iw,'("  File block")')
        if (option%cumdirec == CumDirecIncrease) then
          if (option%conv_check_type == ConvCheckTypeNumber) then
            do is = 1, nstate
              block_size  = ic%nfile_each_state(is) / option%ncum
              ic%ista(is) = 1
              ic%iend(is) = block_size * iblock
              if (option%is_errex(is)) then
                ic%ista(is) = 1
                ic%iend(is) = ic%nfile_each_state(is)
              end if
              write(iw,'(2x,"State ", i5, " : ", i0,2x,i0)') is, ic%ista(is), ic%iend(is) 
            end do
          else if (option%conv_check_type == ConvCheckTypeLength) then
            do is = 1, nstate
              ic%nlen_each_traj(is) = ic%nfile_each_state(is) / option%ntraj_each_state(is)
              block_size            = ic%nlen_each_traj(is)   / option%ncum 
              ic%ista(is)           = 1
              ic%iend(is)           = block_size * iblock
              if (option%is_errex(is)) then
                ic%ista(is) = 1
                ic%iend(is) = ic%nfile_each_state(is)
              end if
              write(iw,'(2x,"State ", i5, " (trjectory length) : ", i0,2x,i0)') &
                is, ic%ista(is), ic%iend(is) 
            end do
          end if
        else if (option%cumdirec == CumDirecDecrease) then

          if (option%conv_check_type == ConvCheckTypeNumber) then
            do is = 1, nstate
              block_size  = ic%nfile_each_state(is) / option%ncum
              ic%ista(is) = block_size * (iblock - 1) + 1
              ic%iend(is) = ic%nfile_each_state(is)
              if (option%is_errex(is)) then
                ic%ista(is) = 1
                ic%iend(is) = ic%nfile_each_state(is)
              end if
              write(iw,'(2x,"State ", i5, " : ", i0,2x,i0)') is, ic%ista(is), ic%iend(is) 
            end do
          else if (option%conv_check_type == ConvCheckTypeLength) then
            do is = 1, nstate
              ic%nlen_each_traj(is) = ic%nfile_each_state(is) / option%ntraj_each_state(is)
              block_size            = ic%nlen_each_traj(is)   / option%ncum 
              ic%ista(is)           = block_size * (iblock - 1) + 1 
              ic%iend(is)           = ic%nlen_each_traj(is) 
              if (option%is_errex(is)) then
                ic%ista(is) = 1
                ic%iend(is) = ic%nfile_each_state(is)
              end if
              write(iw,'(2x,"State ", i5, " (trjectory length) : ", i0,2x,i0)') &
                is, ic%ista(is), ic%iend(is) 
            end do
          end if
        end if
        write(iw,*)

        ! Calculate Kernels
        !
        if (iblock == 1) then
          call calc_kernels(input, output, option, ic, boundary, fs, fwrk, &
                            set_boundary = .false., verbose = .false.)
        end if

        if (option%use_weight_for_Kijk) then
          if (iblock == 1) then
            call calc_biased_kernels  (output, option, ic, boundary, fwrk, &
                                       verbose = .false.)
          else
            call calc_biased_kernels  (output, option, ic, boundary, fwrk, &
                                       is_errex = option%is_errex, verbose = .false.)
          end if

          option%calc_Steady = .true.
          option%calc_Pint   = .false.
          if (option%update_weight) then
            do iter = 1, niter
              call calc_weighted_kernels(output, option, boundary, fs, fwrk)
              call calc_Mjk_from_Kijk   (option, boundary, fs)
              call setup_boundary_cond  (option, boundary, fs)
              call reacdyn_pint(output, option, boundary, fs, ipse(iblock), write_steady = .false.)
              call update_weight        (option, ipse(iblock), verbose = .false.)
            end do
          end if

          ! Re-calculate weighted kernels to remove boundary cond.
          !
          call calc_weighted_kernels(output, option, boundary, fs, fwrk)
          call calc_Mjk_from_Kijk   (option, boundary, fs)
          call check_Kijk           (option, boundary, fs)

        end if

        option%calc_Steady = calc_Steady
        option%calc_Pint   = calc_Pint

        if (option%calc_Pint) then
          do is = 1, nstate
            if (is_dissoc(is)) then
              option%is_reflect(is) = .false.
            end if
          end do
          option%nreflect = 0
          option%reflection_state_ids = NotSpecified
          js = 0
          do is = 1, nstate
            if (option%is_reflect(is)) then
              js = js + 1
              option%reflection_state_ids(js) = is 
            end if
          end do
          option%nreflect = js
          option%calc_Steady = .false.
          call update_weight(option, ipse(iblock), make_init = .true., verbose = .false.)

          call normalize_Rij(option, fs)
          call running_integral_Rij(option, fs)
          call calc_P0_from_Rij    (option, boundary, fs)

        end if

        ! Setup Boundary conditions
        !

        call setup_boundary_cond(option, boundary, fs)

        ! Calculate steady-state properties
        !
        if (option%calc_Steady) then
          write(fname,'(a,".steady.",i4.4)') trim(output%fhead), iblock
        else if (option%calc_Pint) then
          write(fname,'(a,".int.",i4.4)')    trim(output%fhead), iblock
        end if

        call reacdyn_pint(output, option, boundary, fs, ipse(iblock), &
                          write_steady = .true., fname_out = fname)

        ! Load original boundary settings
        !
        option%nreflect             = nreflect
        option%reflection_state_ids = reflection_state_ids
        option%is_reflect           = is_reflect
      end do 

      if (option%use_weight_for_Kijk) call delete_fj_bin(output, option)

      option%calc_Steady = calc_Steady
      option%calc_Pint   = calc_Pint
!
    end subroutine calc_cumulative
!-----------------------------------------------------------------------

end module mod_analyze
!=======================================================================
