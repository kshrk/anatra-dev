!=======================================================================
module mod_analyze_kernel
!=======================================================================
  use mod_util
  use mod_const
  use mod_input
  use mod_output
  use mod_ctrl
  use mod_iepdyn_type
  use mod_analyze_boundary
  use mod_analyze_rij
  use mod_analyze_kijk
  use mod_analyze_mij
  use mod_analyze_p0
  use mod_analyze_smooth
  use mod_analyze_fjio
  implicit none

  contains

!-----------------------------------------------------------------------
    subroutine merge_filelist(input, ic) 
!-----------------------------------------------------------------------
      implicit none

      type(s_input),   intent(in)    :: input
      type(s_inpcond), intent(inout) :: ic

      integer :: nf


      ic%nfile = 0 
      if (input%nkhist == 0) then
        ic%nfile = input%ncv
      else
        ic%nfile = input%nkhist
      end if

      if (input%nrhist > 0) ic%nfile = ic%nfile + input%nrhist
      allocate(ic%histfiles(ic%nfile))
      ic%histfiles = ''

      nf = 0
      if (input%nkhist == 0) then
        nf = input%ncv
        ic%histfiles(1:nf) = input%fcv(1:nf)
        ic%nkhist          = nf 
      else
        write(iw,'("Merge_FileList> fkhist is specified in input_param")')
        write(iw,'(">> fcv is replaced by fkhist")')
        nf = input%nkhist
        ic%histfiles(1:nf) = input%fkhist(1:nf)
        ic%nkhist          = nf 
      end if

      ic%nrhist = 0
      if (input%nrhist > 0) then
        write(iw,'("Merge_FileList> frhist is specified in input_param")')
        write(iw,'(">> file list is appended")')
        ic%histfiles(nf + 1:nf + input%nrhist) = input%frhist(1:input%nrhist)
        ic%nrhist                              = input%nrhist
      end if

    end subroutine merge_filelist
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine setup_perturb(input, option, ic) 
!-----------------------------------------------------------------------
      implicit none

      type(s_input),   intent(in)    :: input      
      type(s_option),  intent(in)    :: option
      type(s_inpcond), intent(inout) :: ic 

      ! Local
      !
      integer :: nstate, nfile 

      ! Dummy
      !
      integer :: is, ifile 


      ! Setup
      !
      nfile  = input%ncv
      nstate = option%nstate 

      ! Get unperturbed state id for each file
      !
      allocate(ic%unperturbed_ids(nfile), ic%use_for_Rij(nfile))

      if (option%unperturbed_id /= NotSpecified) then
        ic%unperturbed_ids(:) = option%unperturbed_id
        if (option%use_traj_for_Rij) then
          ic%use_for_Rij(:) = + 1
        end if
      else
        call read_f_unperturbed_id(option, nfile, ic%unperturbed_ids, ic%use_for_Rij)
        do ifile = 1, nfile
          write(iw,'(3i10)') ifile, ic%unperturbed_ids(ifile), ic%use_for_Rij(ifile)
        end do
      end if
      
      ! Get # of files for each unperturbed state
      !
      allocate(ic%nfile_each_state(nstate))
      allocate(ic%ista(nstate), ic%iend(nstate))
      allocate(ic%nlen_each_traj(nstate))

      ic%nfile_each_state = 0
      do ifile = 1, nfile
        is                      = ic%unperturbed_ids(ifile)
        if (is <= 0) cycle
        ic%nfile_each_state(is) = ic%nfile_each_state(is) + 1
      end do

      ! Initial setting (will not be changed if check_cumulative = .false.)
      !
      do is = 1, nstate
        ic%ista(is)           = 1
        ic%iend(is)           = ic%nfile_each_state(is)
        ic%nlen_each_traj(is) = max(ic%nfile_each_state(is), 1)
      end do
!
    end subroutine setup_perturb 
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine read_f_unperturbed_id(option, nfile, unperturbed_ids, use_for_Rij)
!-----------------------------------------------------------------------
      implicit none

      type(s_option), intent(in)    :: option
      integer,        intent(in)    :: nfile 
      integer,        intent(inout) :: unperturbed_ids(nfile)
      integer,        intent(inout) :: use_for_Rij(nfile) 

      ! I/O
      !
      integer :: io

      ! Dummy
      !
      integer :: ifile


      ! Initialize 
      !
      unperturbed_ids = 0
      use_for_Rij     = 0

      ! Read
      !
      if (.not. option%is_funp_specified) return

      call open_file(option%f_unperturbed_id, io, stat = 'old')
      do ifile = 1, nfile
        read(io,*) unperturbed_ids(ifile), use_for_Rij(ifile) 
      end do
      close(io)
      
!
    end subroutine read_f_unperturbed_id 
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine calc_kernels(input, output, option, ic, b, f, fwrk, &
                            set_boundary, verbose)
!-----------------------------------------------------------------------
      implicit none

      type(s_input),     intent(in)    :: input
      type(s_output),    intent(in)    :: output
      type(s_option),    intent(in)    :: option
      type(s_inpcond),   intent(in)    :: ic
      type(s_boundary),  intent(inout) :: b
      type(s_func),      intent(inout) :: f
      type(s_fwrk),      intent(inout) :: fwrk
      logical, optional, intent(in)    :: set_boundary
      logical, optional, intent(in)    :: verbose

      ! I/O
      !
      integer                :: io

      ! Local
      !
      integer                :: ndim, nfile, nstate
      integer                :: nt_range
      integer                :: nboundary
      logical                :: is_end
      logical                :: sb, vb
      logical                :: is_gen

      type(s_cv)    :: cv
      type(s_state) :: state

      ! Dummy
      !
      integer :: ifile, iseg, ierr

      ! Arrays
      !
      integer, allocatable :: ncount_traj(:)

      ! Setup
      ! 
      ndim     = option%ndim * option%nmol 
      nfile    = ic%nfile !input%ncv
      nstate   = option%nstate
      nt_range = option%nt_range

      vb = .false.
      if (present(verbose)) vb = verbose

      ! Allocate some arrays in f structure
      !
      if (.not. allocated(f%R)) then
        allocate(f%R   (0:nt_range, nstate, nstate))
        allocate(f%Rint(0:nt_range, nstate, nstate))
        allocate(f%P0  (0:nt_range, nstate))
      end if

      f%R    = 0.0d0
      f%Rint = 0.0d0
      f%P0   = 0.0d0

      ! Allocate work space
      !
      if (.not. allocated(fwrk%h)) then
        allocate(fwrk%h(nstate, nstate))
        allocate(fwrk%K(0:nt_range, fwrk%nkmax))
        allocate(fwrk%kmesh(nstate, nstate, nstate))
        fwrk%nk        = 0
        fwrk%K         = 0.0d0
        fwrk%kmesh     = 0
        fwrk%nstep_tot = 0
      end if
      fwrk%K = 0.0d0
      fwrk%h = 0.0d0

      if (.not. allocated(ncount_traj)) then
        allocate(ncount_traj(nstate))
      end if
      ncount_traj = 0

      if (option%input_type == InputTypeTIMESERIES) then

        do ifile = 1, nfile

          ! For cumulative analysis
          !    
          if (option%is_funp_specified) then
            if (is_out_of_block(option, ic, ifile, ncount_traj, &
                                use_length = .true.)) cycle
          end if

          if (vb) then
            write(iw,'("Analyze> Read CV file: ", 2x,a)') trim(input%fcv(ifile))
          end if
       
          iseg   = 0
          is_end = .false.
          call open_file(input%fcv(ifile), io, stat = 'old')
          do while (.not. is_end)
       
            ! Initialized
            ! 
            if (allocated(cv%x)) then
              call deallocate_cv(cv)
            end if
       
            if (allocated(state%data)) then
              state%nmol  = 0
              state%nstep = 0
              deallocate(state%data)
            end if
       
            ! Read
            !
            call read_cv_split(io, ndim, '#SPLIT', cv, is_end)
       
            if (cv%nstep /= 0) then
              iseg = iseg + 1
              call get_state(option, cv, state)
       
              state%unperturbed_id = UseForAnyState 
              state%use_for_Rij    = -1
              if (option%use_perturbed_traj) then
                state%unperturbed_id = ic%unperturbed_ids(ifile)
                state%use_for_Rij    = ic%use_for_Rij(ifile)

                if (option%is_negper(state%unperturbed_id)) then
                  state%unperturbed_id = UseForInsideState 
                end if
              end if
       
              ! Update Connectivity
              !
              call get_state_connectivity(option, state, b)
       
              ! Update R- and K-functions
              !
              if (option%init_type == InitTypeP) then
                if (option%use_rsto_Rij) then
                  call update_rsto_Rij(option, state, f)
                else
                  call update_Rij_wo_normalize(option, state, f)
                end if
              end if

              call update_Kijk_wo_normalize(option, state, fwrk)

            end if
       
          end do
       
          close(io)
       
        end do

        if (option%output_histogram) then
          is_gen = .false.
          call output_Kijk_hist(option, output, fwrk, is_gen)
          call output_Rij_hist (option, output, f, is_gen)
        end if

      else if (option%input_type == InputTypeHISTOGRAM) then

        do ifile = 1, nfile

          ! For cumulative analysis (applied to K-histogram files)
          !    
          if (ifile <= ic%nkhist .and. option%is_funp_specified) then
            if (is_out_of_block(option, ic, ifile, ncount_traj, &
                                use_length = .false.)) cycle
          end if

          if (vb) then
            write(iw,'("Analyze> Read CV file: ", 2x,a)') trim(ic%histfiles(ifile))
          end if

          iseg   = 0
          is_end = .false.
          call open_file(ic%histfiles(ifile), io, stat = 'old')

          call seek_line(io, 'KIJK', ierr)
          if (ierr == 0) call update_Kijk_from_hist(io, fwrk)

          call seek_line(io, 'RIJ', ierr)
          if (ierr == 0) call update_Rij_from_hist(io, f) 
            
          close(io)
        end do
        call get_state_connectivity_from_h(option, fwrk%h, b)

        if (vb .and. option%output_histogram) then
          is_gen = .false.
          call output_Kijk_hist(option, output, fwrk, is_gen)
          call output_Rij_hist (option, output, f, is_gen)
        end if

      end if

      sb = .true.
      if (present(set_boundary)) then
        sb = set_boundary
      end if

      if (sb) then

        ! Show connectivity
        !
        if (vb) then
          write(iw,*)
          write(iw,'("Analyze> Get Connectivity")')
          call show_state_connectivity(option, b)
        end if
        
        ! Define boundary
        !
        if (vb) then
          write(iw,*)
          write(iw,'("Analyze> Define Boundary")')
        end if
        call define_boundary(option, b)
        nboundary = b%nboundary
        if (vb) write(iw,'(">> Done")')

      end if

      ! Convert arrays
      !
      call convert_Kijk_arrays(option, b, fwrk, f)

      ! Normalize R- and K-functions
      ! 
      if  (option%init_type == InitTypeP) then
        call normalize_Rij(option, f)
      else if (option%init_type == InitTypeQ) then
        call set_Rij_from_Qij_init(option, f) 
      end if

      call normalize_Kijk(option, b, f, verbose = vb)

      if (option%use_smoothing) then
        call smooth_RK(option, b, f)
      end if

      ! Check Kijk
      !
      if (vb) then
        call check_Kijk(option, b, f)
      end if

      ! Compute R-integration and P0
      !
      if (vb) then
        write(iw,*)
        write(iw,'("Analyze> Calculate P0 from Rij")')
      end if

      if (option%init_type == InitTypeP) then
        call running_integral_Rij(option, f)
        call calc_P0_from_Rij    (option, b, f)
      else if (option%init_type == InitTypeQ) then
        f%P0 = 0.0d0
      end if
      if (vb) write(iw,'(">> Done")')

      ! Compute Mij
      !
      if (vb) then
        write(iw,*)
        write(iw,'("Analyze> Calculate Mjk from Kijk")')
      end if
      call calc_Mjk_from_Kijk(option, b, f)
      if (vb) write(iw,'(">> Done")')

    end subroutine calc_kernels
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine calc_biased_kernels(output, option, ic, b, fwrk, &
                                   is_errex, verbose)
!-----------------------------------------------------------------------
!
!  Kernels of each trajectory group (unperturbed_id = istate) are
!  computed one by one in a work structure fw and written to
!  <fhead>.fj.<istate>.bin (see analyze_fjio.f90).
!  States with is_errex(istate) = .true. are skipped; their files from
!  a previous call are kept and reused.
!
!-----------------------------------------------------------------------
      implicit none

      type(s_output),    intent(in)    :: output
      type(s_option),    intent(in)    :: option
      type(s_inpcond),   intent(in)    :: ic
      type(s_boundary),  intent(inout) :: b
      type(s_fwrk),      intent(inout) :: fwrk
      logical, optional, intent(in)    :: is_errex(:) 
      logical, optional, intent(in)    :: verbose

      ! I/O
      !
      integer                :: io

      ! Local
      !
      integer                :: nstate, nt_range
      logical                :: vb
      type(s_func)           :: fw

      ! Dummy
      !
      integer :: ifile, id, ierr, istate

      ! Arrays
      !
      integer,      allocatable :: ncount_traj(:)
      logical,      allocatable :: ise(:)


      ! Setup
      ! 
      nstate   = option%nstate
      nt_range = option%nt_range

      ! Verbose setting
      !
      vb = .false.
      if (present(verbose)) vb = verbose

      ! Exception setting
      !
      allocate(ise(nstate))
      ise = .false.
      if (present(is_errex)) then
        ise = is_errex
      end if

      ! Work structure (only one group is kept in memory)
      !
      allocate(fw%R   (0:nt_range, nstate, nstate))
      allocate(fw%Rint(0:nt_range, nstate, nstate))
      allocate(fw%P0  (0:nt_range, nstate))

      ! Allocate work space
      !
      if (.not. allocated(fwrk%h)) then
        allocate(fwrk%h(nstate, nstate))
        allocate(fwrk%K(0:nt_range, fwrk%nkmax))
        allocate(fwrk%kmesh(nstate, nstate, nstate))
        fwrk%nk    = 0
        fwrk%K     = 0.0d0
        fwrk%kmesh = 0
      end if
      fwrk%K         = 0.0d0
      fwrk%h         = 0.0d0
      fwrk%nstep_tot = 0

      allocate(ncount_traj(nstate))
      ncount_traj = 0

      do istate = 1, nstate

        if (ise(istate)) cycle

        fw%R         = 0.0d0
        fw%Rint      = 0.0d0
        fw%P0        = 0.0d0
        fw%nstep_tot = 0

        fwrk%K         = 0.0d0
        fwrk%h         = 0.0d0
        fwrk%nstep_tot = 0

        do ifile = 1, ic%nkhist 

          id = ic%unperturbed_ids(ifile)
          if (istate /= id) cycle

          ! For cumulative analysis
          !    
          if (is_out_of_block(option, ic, ifile, ncount_traj, &
                              use_length = .false.)) cycle

          call open_file(ic%histfiles(ifile), io, stat = 'old')

          call seek_line(io, 'KIJK', ierr)
          if (ierr == 0) call update_Kijk_from_hist(io, fwrk)

          call seek_line(io, 'RIJ', ierr)
          if (ierr == 0) call update_Rij_from_hist(io, fw) 

          close(io)
        end do
        call get_state_connectivity_from_h(option, fwrk%h, b)

        ! Convert arrays
        !
        call convert_Kijk_arrays(option, b, fwrk, fw)

        ! Normalize K-function
        !
        call normalize_Kijk(option, b, fw, verbose = vb)

        if (option%use_smoothing) then
          call smooth_RK(option, b, fw)
        end if

        call check_Kijk(option, b, fw)

        ! Write to file
        !
        call write_fj_bin(output, option, b, istate, fw)

      end do

      deallocate(ise, ncount_traj)

    end subroutine calc_biased_kernels
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine calc_weighted_kernels(output, option, b, f, fwrk, Sjk)
!-----------------------------------------------------------------------
!
!  Mix trajectory-group kernels into f%K.
!  The group kernels are read one at a time from <fhead>.fj.<istate>.bin.
!
!  - Inclusion of a group is decided per influx boundary jb
!    (hit_count(jb) > hit_threshold), and the same weight is used for
!    all exits of (is1, jb). sum_{exits} int K is therefore preserved.
!  - weight_type = 0 : w = state_weight
!                  1 : w = state_weight * hit_count(jb) / nstep_tot
!                  2 : w = state_weight * Sjk(jb, istate)
!
!-----------------------------------------------------------------------
      implicit none

      type(s_output),    intent(in)    :: output
      type(s_option),    intent(in)    :: option
      type(s_boundary),  intent(inout) :: b
      type(s_func),      intent(inout) :: f
      type(s_fwrk),      intent(inout) :: fwrk
      real(8), optional, intent(inout) :: Sjk(-b%nboundary:b%nboundary, option%nstate)

      ! Local
      !
      integer      :: nstate, nt_range, nboundary
      real(8)      :: dt
      logical      :: found
      type(s_func) :: fw

      ! Parameter
      !
      real(8), parameter :: hit_threshold = 0.1d0

      ! Dummy
      !
      integer :: inflx, ik, js1, is1, is2, ib, jb
      integer :: istate
      real(8) :: sw, w, ksum

      ! Arrays
      !
      real(8), allocatable :: wsum(:)


      ! Setup
      ! 
      nstate    = option%nstate
      nt_range  = option%nt_range
      dt        = option%dt_out
      nboundary = b%nboundary 

      if (option%weight_type == 2 .and. .not. present(Sjk)) then
        write(iw,'("Calc_Weighted_Kernels> Error.")')
        write(iw,'("Sjk must be given for weight_type = 2. stop.")')
        stop
      end if

      if (option%weight_type < 0 .or. option%weight_type > 2) then
        write(iw,'("Calc_Weighted_Kernels> Error.")')
        write(iw,'("Unknown weight_type: ", i0, ". stop.")') option%weight_type
        stop
      end if

      allocate(wsum(-nboundary:nboundary))
      wsum   = 0.0d0
      fwrk%K = 0.0d0
      f%K    = 0.0d0 

      ! Accumulate weighted kernels group by group
      !
      do istate = 1, nstate

        call read_fj_bin(output, option, b, istate, fw, found)
        if (.not. found) cycle

        do jb = -nboundary, nboundary
          if (jb == 0) cycle

          ! Group istate has observed entries through jb
          !
          if (fw%hit_count(jb) <= hit_threshold) cycle

          if (option%weight_type == 0) then
            sw = 1.0d0
          else if (option%weight_type == 1) then
            if (fw%nstep_tot > 0) then
              sw = fw%hit_count(jb) / dble(fw%nstep_tot)
            else 
              sw = 0.0d0
            end if
          else
            sw = Sjk(jb, istate) 
          end if

          w        = sw * option%state_weight(istate)
          wsum(jb) = wsum(jb) + w

          ! All exits is2 of (is1 = b2p(2, jb), jb) at once
          ! (K(:, is2, jb) is zero for non-neighboring is2)
          !
          f%K(:, :, jb) = f%K(:, :, jb) + w * fw%K(:, :, jb)
        end do

      end do

      ! Normalize
      !
      do jb = -nboundary, nboundary
        if (jb == 0) cycle
        if (wsum(jb) < 1.0d-10) then 
          f%K(:, :, jb) = 0.0d0 
        else
          f%K(:, :, jb) = f%K(:, :, jb) / wsum(jb)
        end if 
      end do

      ! Copy to work arrays
      !
      do ib = -nboundary, nboundary
        if (ib == 0) cycle
        is1 = b%b2p(1, ib)
        is2 = b%b2p(2, ib)
        do inflx = 1, b%n_influx_boundary(is1)
          jb  = b%influx_boundary(inflx, is1)
          js1 = b%b2p(1, jb)
          ik  = fwrk%kmesh(is2, is1, js1)
          if (ik == 0) cycle
          fwrk%K(:, ik)  = f%K(:, is2, jb) * 100.0d0 * option%dt
          fwrk%nstep_tot = 1
        end do
      end do

      do ib = -nboundary, nboundary
        if (ib == 0) cycle
        is1 = b%b2p(1, ib)
        is2 = b%b2p(2, ib)
        if (sum(f%K(:, :, ib)*dt) > 1.0d-5) then
          fwrk%h(is2, is1) = 100.0d0
        end if 
      end do

      ! Report sum_{exits} int K for each influx boundary
      !
      if (option%check_Kijk) then
        write(iw,'("Calc_Weighted_Kernels> sum of int K over exits")')
        write(iw,'("  state  <- from   :  sum")')
        do jb = -nboundary, nboundary
          if (jb == 0) cycle
          ksum = sum(f%K(:, :, jb)) * dt
          write(iw,'(2x, i5, 4x, i5, 3x, ": ", f15.7)') b%b2p(2, jb), b%b2p(1, jb), ksum
        end do
        write(iw,*)
      end if

      deallocate(wsum)

    end subroutine calc_weighted_kernels
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine calc_patch_kernels(patch_id, output, option, b, fpatch)
!-----------------------------------------------------------------------
!
!  Replace kernels in fpatch by those of trajectory group patch_id
!  (read from <fhead>.fj.<patch_id>.bin) where they are available.
!
!-----------------------------------------------------------------------
      implicit none

      integer,           intent(in)    :: patch_id 
      type(s_output),    intent(in)    :: output
      type(s_option),    intent(in)    :: option
      type(s_boundary),  intent(inout) :: b
      type(s_func),      intent(inout) :: fpatch

      ! Local
      !
      integer      :: nboundary
      real(8)      :: Kint
      logical      :: found
      type(s_func) :: fw

      ! Dummy
      !
      integer :: inflx, is1, is2, ib, jb


      nboundary = b%nboundary 

      call read_fj_bin(output, option, b, patch_id, fw, found)
      if (.not. found) return

      do ib = -nboundary, nboundary
        if (ib == 0) cycle
        is1 = b%b2p(1, ib)
        is2 = b%b2p(2, ib)
        do inflx = 1, b%n_influx_boundary(is1)
          jb   = b%influx_boundary(inflx, is1)
          Kint = sum(fw%K(:, is2, jb))
          if (Kint > 1.0d-10) then
            fpatch%K(:, is2, jb) = fw%K(:, is2, jb)
          end if
        end do
      end do

    end subroutine calc_patch_kernels
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    function is_out_of_block(option, ic, ifile, ncount_traj, use_length)
!-----------------------------------------------------------------------
!
!  Cumulative analysis (check_cumulative = .true.):
!  count file ifile for its unperturbed state and return .true. if it
!  is outside the current block [ic%ista, ic%iend].
!  With use_length = .true. and conv_check_type = LENGTH, the position
!  of the file in each trajectory is compared instead.
!
!-----------------------------------------------------------------------
      implicit none

      logical                        :: is_out_of_block
      type(s_option),  intent(in)    :: option
      type(s_inpcond), intent(in)    :: ic
      integer,         intent(in)    :: ifile
      integer,         intent(inout) :: ncount_traj(:)
      logical,         intent(in)    :: use_length

      ! Local
      !
      integer :: id, ipos, id_traj


      is_out_of_block = .false.
      if (.not. option%check_cumulative) return

      id = ic%unperturbed_ids(ifile)
      if (id <= 0) return

      ncount_traj(id) = ncount_traj(id) + 1
      if (option%is_errex(id)) return

      ipos = ncount_traj(id)
      if (use_length .and. option%conv_check_type == ConvCheckTypeLength) then
        id_traj = (ipos - 1) / ic%nlen_each_traj(id) + 1
        ipos    = ipos - (id_traj - 1) * ic%nlen_each_traj(id)
      end if

      is_out_of_block = ipos < ic%ista(id) .or. ipos > ic%iend(id)

    end function is_out_of_block
!-----------------------------------------------------------------------

end module mod_analyze_kernel
!=======================================================================
