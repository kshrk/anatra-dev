!=======================================================================
module mod_analyze_kijk
!=======================================================================
  use mod_util
  use mod_const
  use mod_iepdyn_error
  use mod_input
  use mod_output
  use mod_ctrl
  use mod_iepdyn_type
  implicit none

  ! Visit to a state found in a time series
  !
  type :: s_visit
    integer :: j       = 0       ! visited state
    integer :: k       = 0       ! state before entering j
    integer :: i       = 0       ! state after leaving j (0: not left)
    integer :: it      = 0       ! residence time in j (units of nt_sparse)
    logical :: count_h = .true.  ! entry is counted in h_jk
  end type s_visit

  contains

!-----------------------------------------------------------------------
    subroutine update_Kijk_wo_normalize(option, state, fwrk)
!-----------------------------------------------------------------------
!
!  Accumulate h_jk (# of entries into j from k) and the histogram of
!  K_ijk(t) (exit to i after staying in j for t, entered from k) from
!  a state time series. For each molecule,
!
!   1. extract_visits      : visits to states from the time series
!   2. is_selected_entry   : select visits by the unperturbed-state info
!   3. accumulate_visits   : add selected visits to h and K
!
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in)    :: option
      type(s_state),    intent(in)    :: state
      type(s_fwrk),     intent(inout) :: fwrk

      ! Local
      !
      integer :: nvisit, ista_last, nlong

      ! Dummy 
      !
      integer :: imol, iv

      ! Arrays
      !
      type(s_visit), allocatable :: visits(:)
      logical,       allocatable :: selected(:)


      allocate(visits(state%nstep / option%nt_sparse + 1))
      allocate(selected(size(visits)))

      nlong = 0

      do imol = 1, option%nmol

        call extract_visits(option, state, imol, visits, nvisit, ista_last)
        if (nvisit == 0) cycle

        fwrk%nstep_tot = fwrk%nstep_tot + ista_last

        do iv = 1, nvisit
          selected(iv) = is_selected_entry(option, state%unperturbed_id, &
                                           visits(iv)%j, visits(iv)%k)
        end do

        call accumulate_visits(option, visits(1:nvisit), selected(1:nvisit), fwrk, nlong)

      end do

      if (nlong > 0) then
        write(iw,'("Update_kijk_wo_Normalize> Warning: ", i0, " visit(s) of dissociate &
                  &states exceeded t_range; their exits are not counted in K_ijk")') nlong
        write(iw,'("  (treated as not returning, as a series that ends in a dissociate &
                  &state; the entries are counted in h_jk)")')
      end if

    end subroutine update_Kijk_wo_normalize
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine extract_visits(option, state, imol, visits, nvisit, ista_last)
!-----------------------------------------------------------------------
!
!  Extract visits to states from the time series of molecule imol.
!  A visit starts with an entry into state j from state k (the first
!  state of the series is not an entry). If the molecule leaves j to i,
!  i and the residence time (in units of nt_sparse) are stored.
!
!  count_h = .false. for an entry that is not followed by enough
!  records: an entry at the last record, or a final visit which ends
!  with the series (except for dissociation states).
!  Scanning stops when the # of visited states exceeds
!  max_visit_boundaries.
!
!  ista_last : start step of the last residence (for nstep_tot)
!
!-----------------------------------------------------------------------
      implicit none

      type(s_option), intent(in)    :: option
      type(s_state),  intent(in)    :: state
      integer,        intent(in)    :: imol
      type(s_visit),  intent(inout) :: visits(:)
      integer,        intent(out)   :: nvisit
      integer,        intent(out)   :: ista_last

      ! Local
      !
      integer :: nstep, nt_sparse
      integer :: is, js, ks, ista
      logical :: is_final

      ! Dummy
      !
      integer :: istep

      ! Arrays
      !
      logical :: visited(option%nstate)


      nstep     = state%nstep
      nt_sparse = option%nt_sparse

      nvisit    = 0
      ista_last = 0
      is_final  = .false.
      visited   = .false.

      js          = state%data(1, imol)
      visited(js) = .true.
      ista        = 0

      do istep = nt_sparse + 1, nstep, nt_sparse

        is          = state%data(istep, imol)
        visited(is) = .true.

        if (is == js) cycle

        ! Leaving js (except for the first state of the series)
        !
        if (nvisit > 0) then
          visits(nvisit)%i  = is
          visits(nvisit)%it = int((istep - nt_sparse - ista) / dble(nt_sparse))

          if (istep + nt_sparse > nstep) is_final = .true.

          if (count(visited) - 1 >= option%max_visit_boundaries) then
            is_final = .true.
            ista     = istep - nt_sparse
            exit
          end if
        end if

        ! Entering is from js
        !
        ks     = js
        js     = is
        ista   = istep - nt_sparse
        nvisit = nvisit + 1
        visits(nvisit) = s_visit(j = js, k = ks, i = 0, it = 0, &
                                 count_h = .not. is_final)

      end do

      if (nvisit == 0) return

      ista_last = ista

      ! The last visit is incomplete if the series ends during the visit
      !
      if (.not. is_final .and. .not. option%is_dissoc(js)) then
        visits(nvisit)%count_h = .false.
      end if

    end subroutine extract_visits
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    function is_selected_entry(option, unp_id, j, k)
!-----------------------------------------------------------------------
!
!  An entry into j from k is used if
!   - the trajectory is not perturbed (unp_id <= UseForAnyState), or
!   - j is the unperturbed state, or
!   - k is the unperturbed state (if unperturbed_neighbor = .true.)
!
!-----------------------------------------------------------------------
      implicit none

      logical                    :: is_selected_entry
      type(s_option), intent(in) :: option
      integer,        intent(in) :: unp_id
      integer,        intent(in) :: j, k


      is_selected_entry = unp_id <= UseForAnyState                      &
                     .or. j == unp_id                                   &
                     .or. (option%unperturbed_neighbor .and. k == unp_id)

    end function is_selected_entry
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine accumulate_visits(option, visits, selected, fwrk, nlong)
!-----------------------------------------------------------------------
!
!  A visit of a dissociate state longer than t_range is not added to
!  K_ijk (it is counted in nlong; the entry is still counted in h_jk),
!  as a series ending in a dissociate state.  For other states, a
!  residence time longer than t_range is an error.
!
!-----------------------------------------------------------------------
      implicit none

      type(s_option), intent(in)    :: option
      type(s_visit),  intent(in)    :: visits(:)
      logical,        intent(in)    :: selected(:)
      type(s_fwrk),   intent(inout) :: fwrk
      integer,        intent(inout) :: nlong

      ! Local
      !
      integer :: ik

      ! Dummy
      !
      integer :: iv


      do iv = 1, size(visits)

        if (.not. selected(iv)) cycle

        associate (v => visits(iv))

          if (v%count_h) then
            fwrk%h(v%j, v%k) = fwrk%h(v%j, v%k) + 1.0d0
          end if

          if (v%i == 0) cycle

          if (v%it > option%nt_range) then
            if (option%is_dissoc(v%j)) then
              nlong = nlong + 1
              cycle
            end if
            write(iw,'("Update_kijk_wo_Normalize> i j k = ", 3i5, &
                      &", residence time ", i0, " > nt_range ", i0, " (units of nt_sparse)")') &
                      v%i, v%j, v%k, v%it, option%nt_range
            call error_stop('Update_kijk_wo_Normalize', &
                            'Observed transition time exceeded t_range')
          end if

          ik = get_kmesh_id(fwrk, v%i, v%j, v%k, verbose = .true.)

          fwrk%K(v%it, ik) = fwrk%K(v%it, ik) + 1.0d0

        end associate

      end do

    end subroutine accumulate_visits
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    function get_kmesh_id(fwrk, is, js, ks, verbose)
!-----------------------------------------------------------------------
!
!  Index of K_{is js ks} in fwrk%K (registered if new)
!
!-----------------------------------------------------------------------
      implicit none

      integer                     :: get_kmesh_id
      type(s_fwrk), intent(inout) :: fwrk
      integer,      intent(in)    :: is, js, ks
      logical,      intent(in)    :: verbose

      ! Local
      !
      integer :: ik


      ik = fwrk%kmesh(is, js, ks)
      if (ik == 0) then
        ik                     = new_fwrk_column(fwrk)
        fwrk%kmesh(is, js, ks) = ik
        if (verbose) write(iw,'("i j k = ", i5,i5,i5)') is, js, ks
      end if

      get_kmesh_id = ik

    end function get_kmesh_id
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine update_Kijk_from_hist(io, fwrk)
!-----------------------------------------------------------------------
      implicit none

      integer,          intent(in)    :: io
      type(s_fwrk),     intent(inout) :: fwrk

      ! Dummy 
      !
      character(len=MaxChar) :: line, typ
      integer                :: istep
      integer                :: is, js, ks, ik
      real(8)                :: val


      ! Setup
      !

      do while (.true.)
        read(io,'(a)',end=100) line
        if (line(1:3) == 'END') go to 100

        read(line,*) typ
        if (trim(typ) == 'H') then
          read(line,*) typ, js, ks, val
          fwrk%h(js, ks) = fwrk%h(js, ks) + val
        else if (trim(typ) == 'S') then
          read(line,*) typ, istep
          fwrk%nstep_tot = fwrk%nstep_tot + istep 
        else if (trim(typ) == 'K') then
          read(line,*) typ, is, js, ks, istep, val
          ik = get_kmesh_id(fwrk, is, js, ks, verbose = .false.)
          fwrk%K(istep, ik) = fwrk%K(istep, ik) + val
        end if 
      end do
 100  return 

    end subroutine update_Kijk_from_hist
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine convert_Kijk_arrays(option, b, fwrk, f)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in)    :: option
      type(s_boundary), intent(in)    :: b
      type(s_fwrk),     intent(inout) :: fwrk
      type(s_func),     intent(inout) :: f

      ! Local
      integer :: nstate, nboundary, nt_range

      ! Dummy
      integer :: ib, jb, is1, is2, js1, js2, ik
      integer :: inflx


      ! Setup
      !
      nstate    = option%nstate
      nboundary = b%nboundary
      nt_range  = option%nt_range

      ! Allocate
      !
      if (.not. allocated(f%K)) then
        allocate(f%K(0:nt_range, nstate, -nboundary:nboundary))
        allocate(f%hit_count(-nboundary:nboundary))
      end if
      f%K         = 0.0d0
      f%hit_count = 0.0d0
      f%nstep_tot = fwrk%nstep_tot 

      ! Convert K-arrays
      !
      do ib = -nboundary, nboundary
        if (ib == 0) cycle
        is1             = b%b2p(1, ib)
        is2             = b%b2p(2, ib)
        f%hit_count(ib) = fwrk%h(is2, is1)

        do inflx = 1, b%n_influx_boundary(is1)
          jb   = b%influx_boundary(inflx, is1)
          js1  = b%b2p(1, jb)
          js2  = b%b2p(2, jb)
          ik   = fwrk%kmesh(is2, is1, js1)
          if (ik == 0) cycle
          f%K(:, is2, jb) = fwrk%K(:, ik)
        end do 
      end do

    end subroutine convert_Kijk_arrays
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine normalize_Kijk(option, b, f, verbose)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),    intent(in)    :: option
      type(s_boundary),  intent(in)    :: b
      type(s_func),      intent(inout) :: f
      logical, optional, intent(in)    :: verbose 


      ! Local
      !
      integer :: nt_range, nstate, nboundary
      real(8) :: dt
      logical :: vb

      ! Dummy
      !
      integer :: is1, is2, ib
      real(8) :: state_sum


      ! Setup
      !
      nstate    = option%nstate
      nt_range  = option%nt_range
      nstate    = option%nstate
      nboundary = b%nboundary 
      dt        = option%dt_out

      vb = .true.
      if (present(verbose)) vb = verbose

      ! Normalize
      !
      do ib = -nboundary, nboundary

        if (ib == 0) then
          cycle
        end if

        is1       = b%b2p(1, ib)
        is2       = b%b2p(2, ib)
        state_sum = f%hit_count(ib)

        if (state_sum < ZeroValue) then
          f%K(:, :, ib) = 0.0d0
        else 
          f%K(:, :, ib) = f%K(:, :, ib) / (state_sum * dt) 
        end if
      end do

      ! Report Hit counts
      !
      if (vb) then
        write(iw,'("Normalize_Kijk> Summary of Hit counts")')
        write(iw,'("I <--- J")')
        do ib = -nboundary, nboundary
          if (ib == 0) then
            cycle
          end if
        
          is1 = b%b2p(1, ib)
          is2 = b%b2p(2, ib)
        
          write(iw,'(i5,i5," : ", f20.10)') is2, is1, f%hit_count(ib) 
        end do
        write(iw,*)
      end if
      

    end subroutine normalize_Kijk
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine write_Kijk(output, option, b, f)
!-----------------------------------------------------------------------
      implicit none

      type(s_output),   intent(in)    :: output
      type(s_option),   intent(in)    :: option
      type(s_boundary), intent(in)    :: b
      type(s_func),     intent(in)    :: f

      ! I/O
      !
      integer :: io

      ! Local
      !
      integer                :: nstate, nt_range, nboundary
      character(len=MaxChar) :: fname

      ! Dummy
      !
      integer :: js, is1, is2, ib, id, istep


      if (option%output_level < OutputIEFunc) return

      ! Setup
      !
      nstate    = option%nstate
      nt_range  = option%nt_range
      nboundary = b%nboundary


      write(fname, '(a,".Kijk")') trim(output%fhead)
      call open_file(fname, io)
      
      write(io,'("# J <--- B")')
      id = 1 
      do ib = -nboundary, nboundary

        if (ib == 0) then
          cycle
        end if

        is1 = b%b2p(1, ib)
        is2 = b%b2p(2, ib)

        do js = 1, nstate
          if (b%is_connected(js, is2)) then
            write(io,'(" # Col. ", i0, " Kijk : ", i0, " <= ", i0, " < ", i0)')  &
              id + 1, js, is2, is1

            id = id + 1
          end if

        end do

      end do

      do istep = 0, nt_range
        write(io,'(f20.10)', advance = 'no') option%dt_out * istep 
        do ib = -nboundary, nboundary

          if (ib == 0) then
            cycle
          end if

          is1 = b%b2p(1, ib)
          is2 = b%b2p(2, ib)

          do js = 1, nstate
            if (b%is_connected(js, is2)) then
              write(io,'(e15.7,2x)', advance = 'no') f%K(istep, js, ib)
            end if 
          end do
        end do
        write(io,*)
      end do
      close(io)

    end subroutine write_Kijk
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine check_Kijk(option, b, f)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in)    :: option
      type(s_boundary), intent(in)    :: b
      type(s_func),     intent(inout) :: f 

      ! Local
      !
      integer :: nt_range, nstate, nboundary
      real(8) :: dt

      ! Dummy
      !
      integer :: is1, is2, js, ib
      real(8) :: state_sum


      if (option%output_level < OutputDiagnose) return

      ! Setup
      !
      nstate    = option%nstate
      nt_range  = option%nt_range
      nstate    = option%nstate
      nboundary = b%nboundary 
      dt        = option%dt_out

      do ib = -nboundary, nboundary

        if (ib == 0) then
          cycle
        end if

        is1 = b%b2p(1, ib)
        is2 = b%b2p(2, ib)

        state_sum = 0.0d0
        do js = 1, nstate
          if (b%is_connected(js, is2)) then
            state_sum = state_sum + time_integral(f%K(:, js, ib), dt)
          end if
        end do
        write(iw,'("Kint value at Boundary ", i5, i5, " : ", f15.7)') &
              is2, is1, state_sum
      end do

      write(iw,*)
      do ib = -nboundary, nboundary
        if (ib == 0) cycle

        is1 = b%b2p(1, ib)
        is2 = b%b2p(2, ib)

        do js = 1, nstate
          if (b%is_connected(js, is2)) then
            write(iw,'("Kint for ", i5, i5, i5," : ", f15.7)') &
                    js, is2, is1, time_integral(f%K(:, js, ib), dt)
          end if
        end do
      end do
      write(iw,*)

    end subroutine check_Kijk
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine output_Kijk_hist(option, output, fwrk, is_gen)
!-----------------------------------------------------------------------
      implicit none

      type(s_option), intent(in)    :: option
      type(s_output), intent(in)    :: output
      type(s_fwrk),   intent(in)    :: fwrk
      logical,        intent(inout) :: is_gen

      ! I/O
      !
      integer :: io

      ! Local
      !
      character(len=MaxChar) :: fname
      integer                :: nt_range
      integer                :: nstate
      real(8)                :: val

      ! Dummy
      !
      integer :: is, js, ks, istep, ik



      ! Setup
      !
      nstate   = option%nstate
      nt_range = option%nt_range

      if (all(fwrk%h == 0.0d0)) return

      write(fname,'(a,".khist")') trim(output%fhead)
      call open_file(fname, io)

      write(io,'("KIJK")')

      do ks = 1, nstate
      do js = 1, nstate
        val = fwrk%h(js, ks)
        if (val /= 0.0d0) then
          write(io, '("H", 2x, i5, 2x, i5, 2x, es24.16)') js, ks, val 
        end if
      end do
      end do

      do ks = 1, nstate
      do js = 1, nstate
      do is = 1, nstate
        ik = fwrk%kmesh(is, js, ks)
        if (ik == 0) cycle
        do istep = 0, nt_range
          val = fwrk%K(istep, ik) 
          if (val /= 0.0d0) then
            write(io, '("K", 2x, i5, 2x, i5, 2x, i5, 2x, i10, 2x, es24.16)') is, js, ks, istep, val
          end if
        end do 
      end do
      end do 
      end do
      write(io, '("END")')

      close(io)

      write(fname, '(a,".krhist")') trim(output%fhead)
      if (is_gen) then
        call open_file(fname, io, pos = 'APPEND') 
      else
        call open_file(fname, io) 
      end if
      is_gen = .true.

      write(io,'("KIJK")')
      write(io, '("S",2x,i0)') fwrk%nstep_tot

      do ks = 1, nstate
      do js = 1, nstate
        val = fwrk%h(js, ks)
        if (val /= 0.0d0) then
          write(io, '("H", 2x, i5, 2x, i5, 2x, es24.16)') js, ks, val 
        end if
      end do
      end do

      do ks = 1, nstate
      do js = 1, nstate
      do is = 1, nstate
        ik = fwrk%kmesh(is, js, ks)
        if (ik == 0) cycle
        do istep = 0, nt_range
          val = fwrk%K(istep, ik) 
          if (val /= 0.0d0) then
            write(io, '("K", 2x, i5, 2x, i5, 2x, i5, 2x, i10, 2x, es24.16)') is, js, ks, istep, val
          end if
        end do 
      end do
      end do 
      end do
      write(io, '("END")')

      close(io)


    end subroutine output_Kijk_hist
!-----------------------------------------------------------------------

end module mod_analyze_kijk
!=======================================================================
