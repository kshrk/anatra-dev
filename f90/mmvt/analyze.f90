!=======================================================================
module mod_analyze
!=======================================================================
!
!  MMVT analysis (soft-wall Markovian milestoning with Voronoi cells)
!
!  [Step 1] input_type = TIMESERIES, output_histogram = .true.
!     Time-series CV data of trajectories confined in each Voronoi
!     cell (cell ID given by f_unperturbed_id or unperturbed_id) are
!     analysed, and the raw statistics are written to <fhead>.mmvthist:
!
!        T_a        : total time spent inside cell a
!        N_{a,b}    : # of collisions of the trajectory in cell a with
!                     the boundary to cell b (cell-to-cell flux)
!        N^a_{ij}   : # of transitions from milestone i to milestone j
!        R^a_i      : time spent in cell a with milestone i as the last
!                     milestone visited
!        K^a_{ij}(t): histogram of the first-passage time from i to j
!                     (only when t_range > 0)
!
!     These quantities are additive, so they can be generated
!     separately for each trajectory and merged afterwards.
!
!  [Step 2] input_type = HISTOGRAM
!     A set of *.mmvthist files is read and merged, and the following
!     quantities are evaluated (Vanden-Eijnden & Venturoli, JCP 130,
!     194101 (2009); Ray, Stone & Andricioaei, JCTC 18, 79 (2022)):
!
!        k_{ab} = N_{a,b} / T_a
!        pi_a   : sum_{b} pi_b k_{ba} = pi_a sum_{b} k_{ab}, sum pi = 1
!        N_{ij} = sum_a pi_a N^a_{ij} / T_a
!        R_i    = sum_a pi_a R^a_i    / T_a
!        Q_{ij} = N_{ij} / R_i,  Q_{ii} = - sum_{j/=i} Q_{ij}
!        MFPT   : Q^ tau = -1  (unbound milestones are absorbing)
!        k_off  = 1 / MFPT(bound -> unbound)
!        k_on   : NAM   (b-surface formula with the milestone kernel),
!                 CK    (Collins-Kimball type: 1/k_on = 1/k_D + 1/kappa),
!                 SMOL  (eq. 22 of M-WEM; perfectly absorbing boundary)
!
!  Notation of milestones:
!     A milestone is the interface between two adjacent cells and is
!     specified by the pair of the cell IDs (a, b).
!
!=======================================================================
  use mod_util
  use mod_const
  use mod_input
  use mod_output
  use mod_cv
  use mod_ctrl

  implicit none

  ! structures
  !
  type :: s_cellstat
    logical              :: used  = .false.
    integer              :: nnb   = 0
    real(8)              :: T     = 0.0d0
    real(8)              :: nover = 0.0d0
    integer, allocatable :: nb(:)        ! neighbor cell IDs  (max_nb)
    real(8), allocatable :: NC(:)        ! cell-to-cell count (max_nb)
    real(8), allocatable :: N(:, :)      ! N(i, j): i -> j    (max_nb, max_nb)
    real(8), allocatable :: R(:)         ! lifetime           (max_nb)
    integer              :: nk    = 0
    integer, allocatable :: kidx(:, :)   ! (max_nb, max_nb) -> column of K (0: none)
    real(8), allocatable :: K(:, :)      ! kernel histogram   (0:nt, nk)
  end type s_cellstat

  type :: s_mstone
    integer              :: nm = 0
    integer, allocatable :: pair(:, :)   ! (2, nm), pair(1) < pair(2)
    real(8), allocatable :: pos(:)       ! position (ndim = 1 only)
    real(8), allocatable :: N(:, :)      ! (nm, nm)
    real(8), allocatable :: R(:)         ! (nm)
    real(8), allocatable :: Q(:, :)      ! (nm, nm)
    real(8), allocatable :: Kp(:, :)     ! (nm, nm) kernel (probability)
  end type s_mstone

  integer, parameter, private :: HistVersion = 1

  ! subroutines
  !
  public  :: analyze

  contains

!-----------------------------------------------------------------------
    subroutine analyze(input, output, option)
!-----------------------------------------------------------------------
      implicit none

      type(s_input),  intent(in)    :: input
      type(s_output), intent(in)    :: output
      type(s_option), intent(inout) :: option

      type(s_cellstat), allocatable :: cells(:)
      type(s_mstone)                :: ms
      real(8),          allocatable :: pcell(:)


      allocate(cells(option%ncell))

      if (option%input_type == InputTypeTimeSeries) then

        call read_timeseries(input, option, cells)
        call show_cell_summary(option, cells)

        if (option%output_histogram) then
          call write_histogram(output, option, cells)
          return
        end if

      else if (option%input_type == InputTypeHistogram) then

        call read_histogram(input, option, cells)
        call show_cell_summary(option, cells)

        if (option%output_histogram) then
          call write_histogram(output, option, cells)
        end if

      end if

      ! Equilibrium probabilities of cells
      !
      call calc_cell_probability(option, cells, pcell)
      call write_cell_probability(output, option, cells, pcell)

      ! Milestone network
      !
      call setup_milestones(option, cells, ms)
      call calc_milestone_matrices(option, cells, pcell, ms)
      call write_milestones(output, option, ms)

      if (option%nt_range > 0) then
        call write_time_kernel(output, option, cells, pcell, ms)
      end if

      ! Kinetics
      !
      if (option%calc_rate) then
        call calc_kinetics(output, option, pcell, ms)
      end if

    end subroutine analyze
!-----------------------------------------------------------------------

!=======================================================================
!  Step 1: time series -> raw statistics
!=======================================================================

!-----------------------------------------------------------------------
    subroutine read_timeseries(input, option, cells)
!-----------------------------------------------------------------------
      implicit none

      type(s_input),    intent(in)    :: input
      type(s_option),   intent(in)    :: option
      type(s_cellstat), intent(inout) :: cells(:)

      type(s_cv)           :: cv
      integer              :: io, ifile, nfile, icell, iseg
      logical              :: is_end
      integer, allocatable :: cell_ids(:)
      integer, allocatable :: traj(:)


      nfile = input%ncv
      allocate(cell_ids(nfile))
      call get_cell_ids(option, nfile, cell_ids)

      do ifile = 1, nfile

        icell = cell_ids(ifile)
        write(iw,'("Read_Timeseries> ", a, "  (cell ", i0, ")")') &
          trim(input%fcv(ifile)), icell

        call init_cell(option, cells(icell))

        iseg   = 0
        is_end = .false.
        call open_file(input%fcv(ifile), io, stat = 'old')
        do while (.not. is_end)

          call deallocate_cv(cv)
          call read_cv_split(io, option%ndim, '#SPLIT', cv, is_end)
          if (cv%nstep == 0) cycle
          iseg = iseg + 1

          if (allocated(traj)) deallocate(traj)
          allocate(traj(cv%nstep))
          call assign_cells(option, cv, traj)
          call count_segment(option, icell, traj, cells(icell))

        end do
        close(io)

      end do

      call deallocate_cv(cv)

    end subroutine read_timeseries
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine get_cell_ids(option, nfile, cell_ids)
!-----------------------------------------------------------------------
!     f_unperturbed_id: one line per CV file. The first column is the
!     cell ID (the second column used in IEPDYN is ignored).
!
      implicit none

      type(s_option), intent(in)  :: option
      integer,        intent(in)  :: nfile
      integer,        intent(out) :: cell_ids(nfile)

      character(len=MaxChar) :: line, cdum
      integer :: io, ifile, ierr


      if (option%is_funp_specified) then

        call open_file(option%f_unperturbed_id, io, stat = 'old')
        ifile = 0
        do while (ifile < nfile)
          read(io,'(a)', iostat = ierr) line
          if (ierr /= 0) exit
          cdum = adjustl(line)
          if (cdum(1:1) == '#' .or. trim(cdum) == '') cycle
          ifile = ifile + 1
          read(line,*) cell_ids(ifile)
        end do
        close(io)

        if (ifile /= nfile) then
          write(iw,'("Get_Cell_Ids> Error. # of lines in ", a, &
                     &" is smaller than # of CV files.")') trim(option%f_unperturbed_id)
          stop
        end if

      else
        cell_ids = option%unperturbed_id
      end if

      do ifile = 1, nfile
        if (cell_ids(ifile) < 1 .or. cell_ids(ifile) > option%ncell) then
          write(iw,'("Get_Cell_Ids> Error. Invalid cell ID ", i0, &
                     &" for file ", i0)') cell_ids(ifile), ifile
          stop
        end if
      end do

    end subroutine get_cell_ids
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine assign_cells(option, cv, traj)
!-----------------------------------------------------------------------
      implicit none

      type(s_option), intent(in)  :: option
      type(s_cv),     intent(in)  :: cv
      integer,        intent(out) :: traj(:)

      integer :: istep, icell, idim, ia


      traj = -1
      do istep = 1, cv%nstep
        do icell = 1, option%ncell
          ia = 0
          do idim = 1, option%ndim
            if (cv%data(idim, istep) >= option%cell_def(1, idim, icell) .and. &
                cv%data(idim, istep) <  option%cell_def(2, idim, icell)) ia = ia + 1
          end do
          if (ia == option%ndim) then
            traj(istep) = icell
            exit
          end if
        end do

        if (traj(istep) == -1) then
          write(iw,'("Assign_Cells> Error. Cell assignment failed at record ", i0)') istep
          write(iw,'("CV = ", 10es15.7)') cv%data(1:option%ndim, istep)
          write(iw,'("Please check &state section.")')
          stop
        end if
      end do

    end subroutine assign_cells
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine count_segment(option, icell, traj, c)
!-----------------------------------------------------------------------
!
!     Soft-wall MMVT counting for one continuous trajectory segment
!     confined in cell "icell".
!
!     - Each sampled record (stride nt_sparse) inside the cell adds
!       dt_out to T (and to R_last if a milestone has been visited).
!     - When the trajectory leaves the cell (inside -> outside), it is
!       regarded as a collision with the milestone (icell, outside cell).
!       N_{a,b} is always incremented. If the milestone differs from the
!       last milestone, N_{ij} (and the kernel histogram) is updated,
!       and the last milestone is replaced.
!     - Records outside the cell are discarded.
!     - The time measured for the kernel histogram is the time spent
!       inside the cell after the first hit of the last milestone.
!
      implicit none

      type(s_option),   intent(in)    :: option
      integer,          intent(in)    :: icell
      integer,          intent(in)    :: traj(:)
      type(s_cellstat), intent(inout) :: c

      integer :: nstep, ns, istep, is, ib, ilast, it
      logical :: inside_prev
      real(8) :: dto


      nstep = size(traj)
      ns    = option%nt_sparse
      dto   = option%dt_out

      ilast       = 0
      it          = 0
      inside_prev = .false.

      do istep = 1, nstep, ns
        is = traj(istep)

        if (is == icell) then

          c%T = c%T + dto
          if (ilast > 0) then
            c%R(ilast) = c%R(ilast) + dto
            it         = it + 1
          end if
          inside_prev = .true.

        else

          if (inside_prev) then

            ! collision with milestone (icell, is)
            !
            ib = get_nb_index(option, c, is)
            c%NC(ib) = c%NC(ib) + 1.0d0

            if (ilast > 0 .and. ilast /= ib) then
              c%N(ilast, ib) = c%N(ilast, ib) + 1.0d0
              if (option%nt_range > 0) then
                if (it <= option%nt_range) then
                  call add_kernel(option, c, ilast, ib, it, 1.0d0)
                else
                  c%nover = c%nover + 1.0d0
                end if
              end if
            end if

            if (ilast /= ib) then
              ilast = ib
              it    = 0
            end if

          end if
          inside_prev = .false.

        end if
      end do

    end subroutine count_segment
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine add_kernel(option, c, i, j, it, val)
!-----------------------------------------------------------------------
!     K(it, (i,j)) += val, with the column for the pair (i, j)
!     allocated on demand.
!
      implicit none

      type(s_option),   intent(in)    :: option
      type(s_cellstat), intent(inout) :: c
      integer,          intent(in)    :: i, j, it
      real(8),          intent(in)    :: val

      real(8), allocatable :: tmp(:, :)
      integer :: nalloc


      if (c%kidx(i, j) == 0) then
        if (.not. allocated(c%K)) then
          allocate(c%K(0:option%nt_range, 2))
          c%K = 0.0d0
        else if (c%nk >= size(c%K, 2)) then
          nalloc = 2 * size(c%K, 2)
          allocate(tmp(0:option%nt_range, nalloc))
          tmp = 0.0d0
          tmp(:, 1:c%nk) = c%K(:, 1:c%nk)
          call move_alloc(tmp, c%K)
        end if
        c%nk         = c%nk + 1
        c%kidx(i, j) = c%nk
      end if

      c%K(it, c%kidx(i, j)) = c%K(it, c%kidx(i, j)) + val

    end subroutine add_kernel
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine init_cell(option, c)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in)    :: option
      type(s_cellstat), intent(inout) :: c

      integer :: mnb


      if (c%used) return

      mnb = option%max_neighbors
      allocate(c%nb(mnb), c%NC(mnb), c%N(mnb, mnb), c%R(mnb))
      if (option%nt_range > 0) then
        allocate(c%kidx(mnb, mnb))
        c%kidx = 0
        c%nk   = 0
      end if
      c%used  = .true.
      c%nnb   = 0
      c%nb    = 0
      c%NC    = 0.0d0
      c%N     = 0.0d0
      c%R     = 0.0d0
      c%T     = 0.0d0
      c%nover = 0.0d0

    end subroutine init_cell
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    function get_nb_index(option, c, jcell) result(ib)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in)    :: option
      type(s_cellstat), intent(inout) :: c
      integer,          intent(in)    :: jcell
      integer                         :: ib

      integer :: i


      do i = 1, c%nnb
        if (c%nb(i) == jcell) then
          ib = i
          return
        end if
      end do

      if (c%nnb >= option%max_neighbors) then
        write(iw,'("Get_Nb_Index> Error. # of neighboring cells exceeds &
                   &max_neighbors = ", i0)') option%max_neighbors
        write(iw,'("Please increase max_neighbors in &option_param.")')
        stop
      end if

      c%nnb       = c%nnb + 1
      ib          = c%nnb
      c%nb(ib)    = jcell

    end function get_nb_index
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine show_cell_summary(option, cells)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in) :: option
      type(s_cellstat), intent(in) :: cells(:)

      integer :: icell, i, j


      write(iw,*)
      write(iw,'("Cell_Summary> Statistics of each cell")')
      do icell = 1, option%ncell
        if (.not. cells(icell)%used) cycle
        write(iw,'("Cell ", i5, " : T = ", es15.7)') icell, cells(icell)%T
        do i = 1, cells(icell)%nnb
          write(iw,'("   boundary -> cell ", i5, " : hits = ", f15.1, &
                     &",  R = ", es15.7)') &
            cells(icell)%nb(i), cells(icell)%NC(i), cells(icell)%R(i)
        end do
        do i = 1, cells(icell)%nnb
          do j = 1, cells(icell)%nnb
            if (i == j) cycle
            write(iw,'("   N( ", i0, "-", i0, " -> ", i0, "-", i0, " ) = ", f15.1)') &
              icell, cells(icell)%nb(i), icell, cells(icell)%nb(j), cells(icell)%N(i, j)
          end do
        end do
        if (cells(icell)%nover > 0.0d0) then
          write(iw,'("   Warning: ", f12.1, " transitions exceeded t_range &
                     &(excluded only from the time-resolved kernel)")') cells(icell)%nover
        end if
      end do
      write(iw,*)

    end subroutine show_cell_summary
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine write_histogram(output, option, cells)
!-----------------------------------------------------------------------
!
!     File format of <fhead>.mmvthist
!
!       MMVTHIST  <version>
!       DT        <dt_out>
!       NTRANGE   <nt_range>
!       CELL      <a>
!       T         <T_a>
!       C   <b>          <N_{a,b}>
!       R   <b>          <R^a_(a-b)>
!       N   <b1>  <b2>   <N^a_{(a-b1)->(a-b2)}>
!       K   <b1>  <b2>  <it>  <count>
!       O         <# transitions exceeding t_range>
!       ENDCELL
!
!     Milestones are labelled by the neighbor cell IDs within each
!     CELL block (milestone (a, b) <=> label b in CELL a).
!
      implicit none

      type(s_output),   intent(in) :: output
      type(s_option),   intent(in) :: option
      type(s_cellstat), intent(in) :: cells(:)

      character(len=MaxChar) :: fname
      integer :: io, icell, i, j, it


      write(fname,'(a,".mmvthist")') trim(output%fhead)
      call open_file(fname, io)

      write(io,'("# ANATRA MMVT histogram file")')
      write(io,'("MMVTHIST", 2x, i0)')   HistVersion
      write(io,'("DT",       2x, es24.16)') option%dt_out
      write(io,'("NTRANGE",  2x, i0)')   option%nt_range

      do icell = 1, option%ncell
        if (.not. cells(icell)%used) cycle
        write(io,'("CELL", 2x, i0)') icell
        write(io,'("T",    2x, es24.16)') cells(icell)%T
        do i = 1, cells(icell)%nnb
          write(io,'("C", 2x, i0, 2x, es24.16)') cells(icell)%nb(i), cells(icell)%NC(i)
        end do
        do i = 1, cells(icell)%nnb
          write(io,'("R", 2x, i0, 2x, es24.16)') cells(icell)%nb(i), cells(icell)%R(i)
        end do
        do i = 1, cells(icell)%nnb
          do j = 1, cells(icell)%nnb
            if (cells(icell)%N(i, j) > 0.0d0) then
              write(io,'("N", 2x, i0, 2x, i0, 2x, es24.16)') &
                cells(icell)%nb(i), cells(icell)%nb(j), cells(icell)%N(i, j)
            end if
          end do
        end do
        if (option%nt_range > 0) then
          do i = 1, cells(icell)%nnb
            do j = 1, cells(icell)%nnb
              do it = 0, option%nt_range
                if (cells(icell)%kidx(i, j) == 0) exit
                if (cells(icell)%K(it, cells(icell)%kidx(i, j)) > 0.0d0) then
                  write(io,'("K", 2x, i0, 2x, i0, 2x, i0, 2x, es24.16)') &
                    cells(icell)%nb(i), cells(icell)%nb(j), it, &
                    cells(icell)%K(it, cells(icell)%kidx(i, j))
                end if
              end do
            end do
          end do
          write(io,'("O", 2x, es24.16)') cells(icell)%nover
        end if
        write(io,'("ENDCELL")')
      end do

      close(io)

      write(iw,'("Write_Histogram> ", a, " was generated.")') trim(fname)

    end subroutine write_histogram
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine read_histogram(input, option, cells)
!-----------------------------------------------------------------------
      implicit none

      type(s_input),    intent(in)    :: input
      type(s_option),   intent(in)    :: option
      type(s_cellstat), intent(inout) :: cells(:)

      character(len=MaxChar) :: line, cdum, typ
      integer :: io, ifile, ierr, icell, ib, jb, b1, b2, it, nt_file, ver
      real(8) :: val, dt_file
      logical :: use_k


      do ifile = 1, input%ncv

        write(iw,'("Read_Histogram> ", a)') trim(input%fcv(ifile))
        call open_file(input%fcv(ifile), io, stat = 'old')

        icell   = 0
        dt_file = -1.0d0
        nt_file = 0
        use_k   = .false.

        do while (.true.)
          read(io,'(a)', iostat = ierr) line
          if (ierr /= 0) exit
          cdum = adjustl(line)
          if (cdum(1:1) == '#' .or. trim(cdum) == '') cycle

          read(cdum,*) typ

          select case (trim(typ))

          case ('MMVTHIST')
            read(cdum,*) typ, ver
            if (ver /= HistVersion) then
              write(iw,'("Read_Histogram> Error. Unknown version ", i0)') ver
              stop
            end if

          case ('DT')
            read(cdum,*) typ, dt_file
            if (abs(dt_file - option%dt_out) > 1.0d-6 * abs(option%dt_out)) then
              write(iw,'("Read_Histogram> Warning. DT in file (", es15.7, &
                         &") differs from dt_out (", es15.7, ").")') dt_file, option%dt_out
              write(iw,'("  Time-resolved kernel in this file is not used.")')
            end if

          case ('NTRANGE')
            read(cdum,*) typ, nt_file
            use_k = (option%nt_range > 0 .and. &
                     abs(dt_file - option%dt_out) <= 1.0d-6 * abs(option%dt_out))

          case ('CELL')
            read(cdum,*) typ, icell
            if (icell < 1 .or. icell > option%ncell) then
              write(iw,'("Read_Histogram> Error. Invalid cell ID ", i0)') icell
              stop
            end if
            call init_cell(option, cells(icell))

          case ('ENDCELL')
            icell = 0

          case ('T')
            call check_cell(icell)
            read(cdum,*) typ, val
            cells(icell)%T = cells(icell)%T + val

          case ('C')
            call check_cell(icell)
            read(cdum,*) typ, b1, val
            ib = get_nb_index(option, cells(icell), b1)
            cells(icell)%NC(ib) = cells(icell)%NC(ib) + val

          case ('R')
            call check_cell(icell)
            read(cdum,*) typ, b1, val
            ib = get_nb_index(option, cells(icell), b1)
            cells(icell)%R(ib) = cells(icell)%R(ib) + val

          case ('N')
            call check_cell(icell)
            read(cdum,*) typ, b1, b2, val
            ib = get_nb_index(option, cells(icell), b1)
            jb = get_nb_index(option, cells(icell), b2)
            cells(icell)%N(ib, jb) = cells(icell)%N(ib, jb) + val

          case ('K')
            call check_cell(icell)
            if (.not. use_k) cycle
            read(cdum,*) typ, b1, b2, it, val
            ib = get_nb_index(option, cells(icell), b1)
            jb = get_nb_index(option, cells(icell), b2)
            if (it <= option%nt_range) then
              call add_kernel(option, cells(icell), ib, jb, it, val)
            else
              cells(icell)%nover = cells(icell)%nover + val
            end if

          case ('O')
            call check_cell(icell)
            if (.not. use_k) cycle
            read(cdum,*) typ, val
            cells(icell)%nover = cells(icell)%nover + val

          case default
            write(iw,'("Read_Histogram> Error. Unknown record: ", a)') trim(cdum)
            stop

          end select
        end do

        close(io)
      end do

    contains

      subroutine check_cell(ic)
        integer, intent(in) :: ic
        if (ic == 0) then
          write(iw,'("Read_Histogram> Error. Record outside CELL block in ", a)') &
            trim(input%fcv(ifile))
          stop
        end if
      end subroutine check_cell

    end subroutine read_histogram
!-----------------------------------------------------------------------

!=======================================================================
!  Step 2: analysis
!=======================================================================

!-----------------------------------------------------------------------
    subroutine calc_cell_probability(option, cells, pcell)
!-----------------------------------------------------------------------
!
!     Solve  sum_b pi_b k_{ba} = pi_a sum_b k_{ab},  sum_a pi_a = 1
!     with k_{ab} = N_{a,b} / T_a, restricted to the sampled cells.
!
      implicit none

      type(s_option),       intent(in)  :: option
      type(s_cellstat),     intent(in)  :: cells(:)
      real(8), allocatable, intent(out) :: pcell(:)

      integer              :: ncell, nact, ia, ja, icell, jcell, i, ierr
      integer, allocatable :: act2cell(:), cell2act(:)
      real(8), allocatable :: G(:, :), A(:, :), b(:), x(:)


      ncell = option%ncell
      allocate(pcell(ncell), cell2act(ncell), act2cell(ncell))
      pcell       = 0.0d0
      cell2act = 0

      nact = 0
      do icell = 1, ncell
        if (cells(icell)%used .and. cells(icell)%T > 0.0d0) then
          nact               = nact + 1
          cell2act(icell)    = nact
          act2cell(nact)     = icell
        end if
      end do

      if (nact == 0) then
        write(iw,'("Calc_Cell_Probability> Error. No sampled cell.")')
        stop
      end if

      ! Generator matrix G(a, b) = k_{ab}
      !
      allocate(G(nact, nact), A(nact, nact), b(nact), x(nact))
      G = 0.0d0
      do ia = 1, nact
        icell = act2cell(ia)
        do i = 1, cells(icell)%nnb
          jcell = cells(icell)%nb(i)
          ja    = cell2act(jcell)
          if (ja == 0) cycle  ! boundary to a non-sampled cell
          G(ia, ja) = G(ia, ja) + cells(icell)%NC(i) / cells(icell)%T
        end do
      end do
      do ia = 1, nact
        G(ia, ia) = - (sum(G(ia, :)) - G(ia, ia))
      end do

      ! pcell^T G = 0  ->  G^T pcell = 0, last eq. replaced by normalization
      !
      A = transpose(G)
      b = 0.0d0
      A(nact, :) = 1.0d0
      b(nact)    = 1.0d0

      call solve_linear(nact, A, b, x, ierr)
      if (ierr /= 0) then
        write(iw,'("Calc_Cell_Probability> Error. Failed to solve the balance equation.")')
        write(iw,'("The sampled cells may not be connected by observed transitions.")')
        stop
      end if

      do ia = 1, nact
        pcell(act2cell(ia)) = x(ia)
      end do

      if (any(pcell < -1.0d-12)) then
        write(iw,'("Calc_Cell_Probability> Warning. Negative probability detected.")')
      end if

    end subroutine calc_cell_probability
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine write_cell_probability(output, option, cells, pcell)
!-----------------------------------------------------------------------
      implicit none

      type(s_output),   intent(in) :: output
      type(s_option),   intent(in) :: option
      type(s_cellstat), intent(in) :: cells(:)
      real(8),          intent(in) :: pcell(:)

      character(len=MaxChar) :: fname
      integer :: io, icell
      real(8) :: kT, gmin, g, r1, r2, vol, w, wmin
      logical :: do_pmf


      kT = Boltz * option%temperature

      gmin = huge(1.0d0)
      do icell = 1, option%ncell
        if (pcell(icell) > 0.0d0) gmin = min(gmin, -kT * log(pcell(icell)))
      end do

      do_pmf = (option%radial_pmf .and. option%ndim == 1)
      wmin   = huge(1.0d0)
      if (do_pmf) then
        do icell = 1, option%ncell
          if (pcell(icell) <= 0.0d0) cycle
          call shell_volume(icell, vol)
          if (vol <= 0.0d0) cycle
          wmin = min(wmin, -kT * log(pcell(icell) / vol))
        end do
      end if

      write(fname,'(a,".pi")') trim(output%fhead)
      call open_file(fname, io)
      if (do_pmf) then
        write(io,'("# cell  pi  G=-kTln(pi) [kcal/mol]  W=-kTln(pi/V_shell) [kcal/mol]  &
                   &(lower  upper)")')
      else
        write(io,'("# cell  pi  G=-kTln(pi) [kcal/mol]  (lower upper of CV1)")')
      end if

      write(iw,'("Cell_Probability> Equilibrium probability of each cell")')
      do icell = 1, option%ncell
        if (pcell(icell) <= 0.0d0) cycle
        g = -kT * log(pcell(icell)) - gmin
        if (do_pmf) then
          call shell_volume(icell, vol)
          if (vol > 0.0d0) then
            w = -kT * log(pcell(icell) / vol) - wmin
          else
            w = 0.0d0
          end if
          write(io,'(i6, 2x, es20.10, 2x, f15.7, 2x, f15.7, 2x, 2es15.7)') &
            icell, pcell(icell), g, w, option%cell_def(1:2, 1, icell)
        else
          write(io,'(i6, 2x, es20.10, 2x, f15.7, 2x, 2es15.7)') &
            icell, pcell(icell), g, option%cell_def(1:2, 1, icell)
        end if
        write(iw,'(i6, 2x, es20.10, 2x, f15.7)') icell, pcell(icell), g
      end do
      write(iw,*)
      close(io)

    contains

      subroutine shell_volume(ic, v)
        integer, intent(in)  :: ic
        real(8), intent(out) :: v
        r1 = max(0.0d0, option%cell_def(1, 1, ic))
        r2 = option%cell_def(2, 1, ic)
        if (r2 > 1.0d6) then
          v = 0.0d0
        else
          v = 4.0d0 * Pi / 3.0d0 * (r2**3 - r1**3)
        end if
      end subroutine shell_volume

    end subroutine write_cell_probability
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine setup_milestones(option, cells, ms)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in)    :: option
      type(s_cellstat), intent(in)    :: cells(:)
      type(s_mstone),   intent(inout) :: ms

      integer :: icell, jcell, i, a, b, im, jm, nm, maxm
      integer, allocatable :: tmp(:, :)
      integer :: t1, t2


      maxm = 0
      do icell = 1, option%ncell
        if (cells(icell)%used) maxm = maxm + cells(icell)%nnb
      end do
      allocate(tmp(2, max(maxm, 1)))

      nm = 0
      do icell = 1, option%ncell
        if (.not. cells(icell)%used .or. cells(icell)%T <= 0.0d0) cycle
        do i = 1, cells(icell)%nnb
          if (cells(icell)%NC(i) <= 0.0d0) cycle
          jcell = cells(icell)%nb(i)
          a = min(icell, jcell)
          b = max(icell, jcell)
          if (find_pair(nm, tmp, a, b) == 0) then
            nm         = nm + 1
            tmp(1, nm) = a
            tmp(2, nm) = b
          end if
        end do
      end do

      ! sort (lexicographic)
      !
      do im = 1, nm - 1
        do jm = im + 1, nm
          if (tmp(1, jm) < tmp(1, im) .or. &
             (tmp(1, jm) == tmp(1, im) .and. tmp(2, jm) < tmp(2, im))) then
            t1 = tmp(1, im); t2 = tmp(2, im)
            tmp(:, im) = tmp(:, jm)
            tmp(1, jm) = t1; tmp(2, jm) = t2
          end if
        end do
      end do

      ms%nm = nm
      allocate(ms%pair(2, nm), ms%pos(nm))
      ms%pair = tmp(:, 1:nm)

      ! milestone position (1D only)
      !
      ms%pos = 0.0d0
      if (option%ndim == 1) then
        do im = 1, nm
          ms%pos(im) = milestone_position(option, ms%pair(1, im), ms%pair(2, im))
        end do
      end if

      write(iw,'("Setup_Milestones> ", i0, " milestones were found")') nm
      do im = 1, nm
        if (option%ndim == 1) then
          write(iw,'("Milestone ", i5, " : cells ", i5, " - ", i5, "  position = ", es15.7)') &
            im, ms%pair(:, im), ms%pos(im)
        else
          write(iw,'("Milestone ", i5, " : cells ", i5, " - ", i5)') im, ms%pair(:, im)
        end if
      end do
      write(iw,*)

    end subroutine setup_milestones
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    function find_pair(nm, pairs, a, b) result(im)
!-----------------------------------------------------------------------
      implicit none

      integer, intent(in) :: nm
      integer, intent(in) :: pairs(:, :)
      integer, intent(in) :: a, b
      integer             :: im

      integer :: i, aa, bb


      aa = min(a, b)
      bb = max(a, b)
      im = 0
      do i = 1, nm
        if (pairs(1, i) == aa .and. pairs(2, i) == bb) then
          im = i
          return
        end if
      end do

    end function find_pair
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    function milestone_position(option, a, b) result(pos)
!-----------------------------------------------------------------------
      implicit none

      type(s_option), intent(in) :: option
      integer,        intent(in) :: a, b
      real(8)                    :: pos

      real(8) :: tol


      tol = 1.0d-8 * max(1.0d0, abs(option%cell_def(2, 1, a)), abs(option%cell_def(1, 1, a)))
      if (abs(option%cell_def(2, 1, a) - option%cell_def(1, 1, b)) < tol) then
        pos = option%cell_def(2, 1, a)
      else if (abs(option%cell_def(1, 1, a) - option%cell_def(2, 1, b)) < tol) then
        pos = option%cell_def(1, 1, a)
      else
        ! not adjacent: use the midpoint of the facing bounds
        if (option%cell_def(2, 1, a) <= option%cell_def(1, 1, b)) then
          pos = 0.5d0 * (option%cell_def(2, 1, a) + option%cell_def(1, 1, b))
        else
          pos = 0.5d0 * (option%cell_def(1, 1, a) + option%cell_def(2, 1, b))
        end if
      end if

    end function milestone_position
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine calc_milestone_matrices(option, cells, pcell, ms)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),   intent(in)    :: option
      type(s_cellstat), intent(in)    :: cells(:)
      real(8),          intent(in)    :: pcell(:)
      type(s_mstone),   intent(inout) :: ms

      integer :: nm, icell, i, j, im, jm
      real(8) :: w, s


      nm = ms%nm
      allocate(ms%N(nm, nm), ms%R(nm), ms%Q(nm, nm), ms%Kp(nm, nm))
      ms%N  = 0.0d0
      ms%R  = 0.0d0
      ms%Q  = 0.0d0
      ms%Kp = 0.0d0

      do icell = 1, option%ncell
        if (pcell(icell) <= 0.0d0) cycle
        w = pcell(icell) / cells(icell)%T
        do i = 1, cells(icell)%nnb
          im = find_pair(nm, ms%pair, icell, cells(icell)%nb(i))
          if (im == 0) cycle
          ms%R(im) = ms%R(im) + w * cells(icell)%R(i)
          do j = 1, cells(icell)%nnb
            if (i == j) cycle
            jm = find_pair(nm, ms%pair, icell, cells(icell)%nb(j))
            if (jm == 0) cycle
            ms%N(im, jm) = ms%N(im, jm) + w * cells(icell)%N(i, j)
          end do
        end do
      end do

      do im = 1, nm
        s = sum(ms%N(im, :))
        if (s > 0.0d0) ms%Kp(im, :) = ms%N(im, :) / s
        if (ms%R(im) > 0.0d0) then
          do jm = 1, nm
            if (jm /= im) ms%Q(im, jm) = ms%N(im, jm) / ms%R(im)
          end do
        end if
        ms%Q(im, im) = - sum(ms%Q(im, :))
      end do

    end subroutine calc_milestone_matrices
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine write_milestones(output, option, ms)
!-----------------------------------------------------------------------
      implicit none

      type(s_output), intent(in) :: output
      type(s_option), intent(in) :: option
      type(s_mstone), intent(in) :: ms

      character(len=MaxChar) :: fname
      integer :: io, im, jm


      ! milestone list
      !
      write(fname,'(a,".milestone")') trim(output%fhead)
      call open_file(fname, io)
      write(io,'("# id  cell_a  cell_b  position(1D)  R_i  sum_j N_ij  &
                 &(N, R: pi-weighted, per unit time)")')
      do im = 1, ms%nm
        write(io,'(i6, 2i7, 2x, es15.7, 2x, es20.10, 2x, es20.10)') &
          im, ms%pair(:, im), ms%pos(im), ms%R(im), sum(ms%N(im, :))
      end do
      close(io)

      ! N, Q, and kernel (probability)
      !
      write(fname,'(a,".Nij")') trim(output%fhead)
      call open_file(fname, io)
      write(io,'("# i  j  (cells_i)  (cells_j)  N_ij  Q_ij  K_ij=N_ij/sum_j N_ij")')
      do im = 1, ms%nm
        do jm = 1, ms%nm
          if (im == jm) cycle
          if (ms%N(im, jm) <= 0.0d0) cycle
          write(io,'(2i6, 2x, "(", i0, "-", i0, ")", 2x, "(", i0, "-", i0, ")", &
                     &3(2x, es20.10))') &
            im, jm, ms%pair(:, im), ms%pair(:, jm), ms%N(im, jm), ms%Q(im, jm), ms%Kp(im, jm)
        end do
      end do
      close(io)

      write(fname,'(a,".Qmat")') trim(output%fhead)
      call open_file(fname, io)
      write(io,'("# rate matrix Q_ij (row i -> column j), unit: 1/time")')
      do im = 1, ms%nm
        write(io,'(1000es15.6)') ms%Q(im, 1:ms%nm)
      end do
      close(io)

      write(fname,'(a,".Kmat")') trim(output%fhead)
      call open_file(fname, io)
      write(io,'("# transition kernel K_ij = N_ij / sum_j N_ij (row i -> column j)")')
      do im = 1, ms%nm
        write(io,'(1000es15.6)') ms%Kp(im, 1:ms%nm)
      end do
      close(io)

    end subroutine write_milestones
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine write_time_kernel(output, option, cells, pcell, ms)
!-----------------------------------------------------------------------
!
!     K_ij(t) = sum_a (pi_a/T_a) K^a_ij(t) / (sum_j N_ij) / dt_out
!     (normalized such that sum_j int dt K_ij(t) = 1, except for the
!      transitions longer than t_range)
!
      implicit none

      type(s_output),   intent(in) :: output
      type(s_option),   intent(in) :: option
      type(s_cellstat), intent(in) :: cells(:)
      real(8),          intent(in) :: pcell(:)
      type(s_mstone),   intent(in) :: ms

      character(len=MaxChar) :: fname
      integer :: io, nm, nt, icell, i, j, im, jm, it, np, ip
      real(8) :: w, s
      integer, allocatable :: pidx(:, :)
      real(8), allocatable :: Kt(:, :)


      nm = ms%nm
      nt = option%nt_range

      allocate(pidx(nm, nm))
      pidx = 0
      np   = 0
      do im = 1, nm
        do jm = 1, nm
          if (im /= jm .and. ms%N(im, jm) > 0.0d0) then
            np = np + 1
            pidx(im, jm) = np
          end if
        end do
      end do
      allocate(Kt(0:nt, max(np, 1)))
      Kt = 0.0d0

      do icell = 1, option%ncell
        if (pcell(icell) <= 0.0d0) cycle
        if (.not. allocated(cells(icell)%kidx)) cycle
        w = pcell(icell) / cells(icell)%T
        do i = 1, cells(icell)%nnb
          im = find_pair(nm, ms%pair, icell, cells(icell)%nb(i))
          if (im == 0) cycle
          do j = 1, cells(icell)%nnb
            if (i == j) cycle
            jm = find_pair(nm, ms%pair, icell, cells(icell)%nb(j))
            if (jm == 0) cycle
            ip = pidx(im, jm)
            if (ip == 0 .or. cells(icell)%kidx(i, j) == 0) cycle
            Kt(:, ip) = Kt(:, ip) + w * cells(icell)%K(:, cells(icell)%kidx(i, j))
          end do
        end do
      end do

      write(fname,'(a,".kt")') trim(output%fhead)
      call open_file(fname, io)
      write(io,'("# time-resolved kernel K_ij(t) (1/time). Blocks are separated by 2 blank lines")')
      do im = 1, nm
        s = sum(ms%N(im, :))
        if (s <= 0.0d0) cycle
        do jm = 1, nm
          if (im == jm) cycle
          if (ms%N(im, jm) <= 0.0d0) cycle
          write(io,'("# ", i0, " -> ", i0, "  (", i0, "-", i0, ") -> (", i0, "-", i0, ")")') &
            im, jm, ms%pair(:, im), ms%pair(:, jm)
          do it = 0, nt
            write(io,'(es15.7, 2x, es20.10)') option%dt_out * it, &
              Kt(it, pidx(im, jm)) / (s * option%dt_out)
          end do
          write(io,*)
          write(io,*)
        end do
      end do
      close(io)

    end subroutine write_time_kernel
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine calc_kinetics(output, option, pcell, ms)
!-----------------------------------------------------------------------
!
!     k_on options (D: relative diffusion coefficient,
!                   alpha: surface coverage, r_b: radius of b milestone)
!
!     NAM : k_on = 4 pi D r_b alpha P_bind
!           P_bind = probability of reaching the bound milestones from b,
!           where trajectories reaching q return to b with prob. r_b/r_q
!           (Northrup-Allison-McCammon; MMVT-SEEKR type)
!
!     SMOL: k_on = 4 pi D r_b alpha K_(b -> inner)
!           (eq. 22 of M-WEM; equivalent to a perfectly absorbing
!            (Smoluchowski) boundary just inside b)
!
!     CK  : 1/k_on = 1/k_D + 1/kappa  (Collins-Kimball type)
!           k_D   = 4 pi D r_b alpha
!           kappa = N_(b -> inner) phi / rho_b
!           phi   = probability of reaching the bound milestones from the
!                   inner milestone before returning to b
!           rho_b = pi_c / V_c (c: cell between inner and b, g(r) ~ 1)
!           N_(b -> inner): pi-weighted # of transitions per unit time
!
      implicit none

      type(s_output), intent(in) :: output
      type(s_option), intent(in) :: option
      real(8),        intent(in) :: pcell(:)
      type(s_mstone), intent(in) :: ms

      character(len=MaxChar) :: fname
      integer :: io, nm, im, jm, n, i, ierr, isrc, ib, iq, iin
      integer :: nbound, nunbound
      real(8) :: tsec, lcm, kT, mfpt, koff, kon, kD, pbind, rb, rq, dG
      real(8) :: phi, kappa, kDa, flux, rho, vcell, r1, r2
      integer :: icin
      logical :: is_1d
      logical, allocatable :: is_bound(:), is_unbound(:), is_unk(:)
      integer, allocatable :: idx(:), bound_ids(:), unbound_ids(:)
      real(8), allocatable :: A(:, :), b(:), x(:), tau(:), comm(:)
      real(8), allocatable :: K2(:, :)


      nm    = ms%nm
      is_1d = (option%ndim == 1)
      tsec  = TimeUnitToSec(option%time_unit)
      lcm   = LenUnitToCm(option%length_unit)
      kT    = Boltz * option%temperature

      allocate(is_bound(nm), is_unbound(nm), is_unk(nm), idx(nm))
      allocate(tau(nm), comm(nm))
      is_bound   = .false.
      is_unbound = .false.

      ! Bound / unbound milestones
      !
      call get_milestone_set(option%nbound,   option%bound_milestones,   &
                             'bound_milestones',   is_bound,   pick = -1)
      call get_milestone_set(option%nunbound, option%unbound_milestones, &
                             'unbound_milestones', is_unbound, pick = +1)

      if (count(is_bound) == 0 .or. count(is_unbound) == 0) then
        write(iw,'("Calc_Kinetics> bound/unbound milestones are not defined.")')
        write(iw,'(">> kinetic analysis is skipped.")')
        return
      end if

      if (any(is_bound .and. is_unbound)) then
        write(iw,'("Calc_Kinetics> Error. A milestone is both bound and unbound.")')
        stop
      end if

      ! source milestone for MFPT (first bound milestone)
      !
      if (option%nbound > 0) then
        isrc = find_pair(nm, ms%pair, option%bound_milestones(1, 1), &
                                      option%bound_milestones(2, 1))
      else
        isrc = 0
        do im = 1, nm
          if (is_bound(im)) isrc = im
        end do
      end if

      write(iw,'("Calc_Kinetics> Bound milestones   :")', advance = 'no')
      do im = 1, nm
        if (is_bound(im)) write(iw,'(2x, "(", i0, "-", i0, ")")', advance = 'no') ms%pair(:, im)
      end do
      write(iw,*)
      write(iw,'("Calc_Kinetics> Unbound milestones :")', advance = 'no')
      do im = 1, nm
        if (is_unbound(im)) write(iw,'(2x, "(", i0, "-", i0, ")")', advance = 'no') ms%pair(:, im)
      end do
      write(iw,*)

      !-------------------------------------------------
      ! MFPT to unbound milestones:  Q^ tau = -1
      !-------------------------------------------------
      is_unk = (.not. is_unbound) .and. (ms%R > 0.0d0)
      do im = 1, nm
        if (.not. is_unbound(im) .and. ms%R(im) <= 0.0d0) then
          write(iw,'("Calc_Kinetics> Warning. R = 0 for milestone ", i0, &
                     &" (", i0, "-", i0, "); excluded from MFPT calculation.")') &
            im, ms%pair(:, im)
        end if
      end do

      call make_index(is_unk, idx, n)
      allocate(A(n, n), b(n), x(n))
      do i = 1, n
        A(i, :) = ms%Q(idx(i), idx(1:n))
      end do
      b = -1.0d0
      call solve_linear(n, A, b, x, ierr)
      if (ierr /= 0) then
        write(iw,'("Calc_Kinetics> Error. Failed to solve the MFPT equation.")')
        stop
      end if
      tau = 0.0d0
      do i = 1, n
        tau(idx(i)) = x(i)
      end do
      deallocate(A, b, x)

      mfpt = tau(isrc)
      koff = 1.0d0 / (mfpt * tsec)

      !-------------------------------------------------
      ! Committor (probability to reach unbound before bound)
      !-------------------------------------------------
      is_unk = (.not. is_unbound) .and. (.not. is_bound) .and. &
               (sum(ms%N, dim = 2) > 0.0d0)
      call make_index(is_unk, idx, n)
      comm = 0.0d0
      where (is_unbound) comm = 1.0d0
      if (n > 0) then
        allocate(A(n, n), b(n), x(n))
        do i = 1, n
          A(i, :) = - ms%Kp(idx(i), idx(1:n))
          A(i, i) = A(i, i) + 1.0d0
          b(i)    = sum(ms%Kp(idx(i), :), mask = is_unbound)
        end do
        call solve_linear(n, A, b, x, ierr)
        if (ierr == 0) then
          do i = 1, n
            comm(idx(i)) = x(i)
          end do
        else
          write(iw,'("Calc_Kinetics> Warning. Failed to calculate committor.")')
        end if
        deallocate(A, b, x)
      end if

      write(fname,'(a,".mfpt")') trim(output%fhead)
      call open_file(fname, io)
      write(io,'("# id  cell_a  cell_b  position  MFPT_to_unbound[",a,"]  committor")') &
        trim(TimeUnitNames(option%time_unit))
      do im = 1, nm
        write(io,'(i6, 2i7, 2x, es15.7, 2x, es20.10, 2x, f12.7)') &
          im, ms%pair(:, im), ms%pos(im), tau(im), comm(im)
      end do
      close(io)

      !-------------------------------------------------
      ! Association rate constant
      !-------------------------------------------------
      kon   = -1.0d0
      kD    = -1.0d0
      pbind = -1.0d0
      ib    = 0
      iq    = 0
      iin   = 0
      rb    = -1.0d0
      rq    = -1.0d0
      phi   = -1.0d0
      kappa = -1.0d0
      kDa   = -1.0d0
      icin  = 0
      vcell = -1.0d0

      if (option%diffusion_coef > 0.0d0) then

        ! b, q, inner milestones
        !
        ib  = pick_milestone(option%b_milestone,     'b_milestone',     -2)
        iq  = pick_milestone(option%q_milestone,     'q_milestone',     -3)

        rb = option%r_b
        rq = option%r_q
        if (rb <= 0.0d0 .and. is_1d .and. ib > 0) rb = ms%pos(ib)
        if (rq <= 0.0d0 .and. is_1d .and. iq > 0) rq = ms%pos(iq)

        if (ib == 0 .or. rb <= 0.0d0) then
          write(iw,'("Calc_Kinetics> Error. b_milestone (and r_b) should be specified.")')
          stop
        end if

        kD = 4.0d0 * Pi * option%diffusion_coef * rb * lcm * Avogadro * 1.0d-3

        if (option%kon_type == KonTypeNAM) then

          if (iq == 0 .or. rq <= rb) then
            write(iw,'("Calc_Kinetics> Error. q_milestone (r_q > r_b) should be &
                       &specified for kon_type = NAM.")')
            stop
          end if

          if (is_bound(ib)) then
            write(iw,'("Calc_Kinetics> Error. b_milestone should not be a bound milestone.")')
            stop
          end if

          ! Kernel with escape: from q, return to b with probability r_b/r_q
          !
          allocate(K2(nm, nm))
          K2 = ms%Kp
          K2(iq, :)  = 0.0d0
          K2(iq, ib) = rb / rq

          is_unk = (.not. is_bound) .and. (sum(K2, dim = 2) > 0.0d0)
          call make_index(is_unk, idx, n)
          allocate(A(n, n), b(n), x(n))
          do i = 1, n
            A(i, :) = - K2(idx(i), idx(1:n))
            A(i, i) = A(i, i) + 1.0d0
            b(i)    = sum(K2(idx(i), :), mask = is_bound)
          end do
          call solve_linear(n, A, b, x, ierr)
          if (ierr /= 0) then
            write(iw,'("Calc_Kinetics> Error. Failed to calculate binding probability.")')
            stop
          end if
          pbind = 0.0d0
          do i = 1, n
            if (idx(i) == ib) pbind = x(i)
          end do
          deallocate(A, b, x, K2)

        else

          iin = pick_milestone(option%inner_milestone, 'inner_milestone', -4)
          if (iin == 0) then
            write(iw,'("Calc_Kinetics> Error. inner_milestone should be specified &
                       &for kon_type = SMOL or CK.")')
            stop
          end if
          pbind = ms%Kp(ib, iin)

        end if

        kDa = kD * option%surface_coverage

        if (option%kon_type == KonTypeCK) then

          if (is_bound(ib) .or. is_bound(iin)) then
            write(iw,'("Calc_Kinetics> Error. b/inner milestones should not be &
                       &bound milestones for kon_type = CK.")')
            stop
          end if

          ! phi: from inner, reach bound before b
          !
          is_unk = (.not. is_bound) .and. (sum(ms%Kp, dim = 2) > 0.0d0)
          is_unk(ib) = .false.
          call make_index(is_unk, idx, n)
          allocate(A(n, n), b(n), x(n))
          do i = 1, n
            A(i, :) = - ms%Kp(idx(i), idx(1:n))
            A(i, i) = A(i, i) + 1.0d0
            b(i)    = sum(ms%Kp(idx(i), :), mask = is_bound)
          end do
          call solve_linear(n, A, b, x, ierr)
          if (ierr /= 0) then
            write(iw,'("Calc_Kinetics> Error. Failed to calculate phi.")')
            stop
          end if
          phi = 0.0d0
          do i = 1, n
            if (idx(i) == iin) phi = x(i)
          end do
          deallocate(A, b, x)

          ! cell between inner and b milestones
          !
          if (ms%pair(1, ib) == ms%pair(1, iin) .or. ms%pair(1, ib) == ms%pair(2, iin)) then
            icin = ms%pair(1, ib)
          else if (ms%pair(2, ib) == ms%pair(1, iin) .or. ms%pair(2, ib) == ms%pair(2, iin)) then
            icin = ms%pair(2, ib)
          else
            write(iw,'("Calc_Kinetics> Error. b and inner milestones do not share a cell.")')
            stop
          end if

          if (option%v_inner_cell > 0.0d0) then
            vcell = option%v_inner_cell
          else if (is_1d) then
            r1 = max(0.0d0, option%cell_def(1, 1, icin))
            r2 = option%cell_def(2, 1, icin)
            vcell = 4.0d0 * Pi / 3.0d0 * (r2**3 - r1**3)
          else
            write(iw,'("Calc_Kinetics> Error. v_inner_cell should be specified &
                       &for kon_type = CK (ndim > 1).")')
            stop
          end if

          if (pcell(icin) <= 0.0d0 .or. vcell <= 0.0d0) then
            write(iw,'("Calc_Kinetics> Error. Invalid probability/volume of cell ", i0)') icin
            stop
          end if

          flux  = ms%N(ib, iin) * phi / tsec                 ! s^-1
          rho   = pcell(icin) / (vcell * lcm**3)             ! cm^-3
          kappa = flux / rho * Avogadro * 1.0d-3             ! M^-1 s^-1
          kon   = 1.0d0 / (1.0d0 / kDa + 1.0d0 / kappa)

        else

          kon = kDa * pbind

        end if

      end if

      !-------------------------------------------------
      ! Summary
      !-------------------------------------------------
      write(fname,'(a,".rate")') trim(output%fhead)
      call open_file(fname, io)
      call write_summary(io)
      close(io)
      call write_summary(iw)

    contains

      !---------------------------------------------------------------
      subroutine write_summary(iu)
        integer, intent(in) :: iu
        write(iu,'("# MMVT kinetic analysis")')
        write(iu,'("Source milestone (bound)   : ", i0, "  (", i0, "-", i0, ")")') &
          isrc, ms%pair(:, isrc)
        write(iu,'("MFPT (bound -> unbound)    : ", es15.7, "  ", a)') &
          mfpt, trim(TimeUnitNames(option%time_unit))
        write(iu,'("k_off                      : ", es15.7, "  s^-1")') koff
        if (kon > 0.0d0) then
          write(iu,'("kon_type                   : ", a)') trim(KonTypeNames(option%kon_type))
          write(iu,'("D                          : ", es15.7, "  cm^2/s")') option%diffusion_coef
          write(iu,'("b milestone                : ", i0, "  (", i0, "-", i0, ")  r_b = ", es15.7)') &
            ib, ms%pair(:, ib), rb
          if (option%kon_type == KonTypeNAM) then
            write(iu,'("q milestone                : ", i0, "  (", i0, "-", i0, ")  r_q = ", es15.7)') &
              iq, ms%pair(:, iq), rq
            write(iu,'("P_bind (from b)            : ", es15.7)') pbind
          else
            write(iu,'("inner milestone            : ", i0, "  (", i0, "-", i0, ")")') &
              iin, ms%pair(:, iin)
            write(iu,'("K_(b -> inner)             : ", es15.7)') pbind
          end if
          write(iu,'("surface coverage (alpha)   : ", es15.7)') option%surface_coverage
          write(iu,'("k_D(b) = 4 pi D r_b alpha  : ", es15.7, "  M^-1 s^-1")') kDa
          if (option%kon_type == KonTypeCK) then
            write(iu,'("phi (inner -> bound | b)   : ", es15.7)') phi
            write(iu,'("reference cell (inside b)  : ", i0, "  pi = ", es15.7, &
                       &"  V = ", es15.7)') icin, pcell(icin), vcell
            write(iu,'("kappa                      : ", es15.7, "  M^-1 s^-1")') kappa
            write(iu,'("1/k_on = 1/k_D + 1/kappa")')
          end if
          write(iu,'("k_on                       : ", es15.7, "  M^-1 s^-1")') kon
          dG = kT * log(koff / kon)
          write(iu,'("K_b = k_on/k_off           : ", es15.7, "  M^-1")') kon / koff
          write(iu,'("dG_bind = kT ln(koff/kon)  : ", f15.7, "  kcal/mol (1 M std. state)")') dG
        end if
      end subroutine write_summary

      !---------------------------------------------------------------
      ! pick = -1 : default for bound   (1D: smallest position)
      ! pick = +1 : default for unbound (1D: largest position)
      subroutine get_milestone_set(np, pairs, name, mask, pick)
        integer,      intent(in)    :: np
        integer,      intent(in)    :: pairs(:, :)
        character(*), intent(in)    :: name
        logical,      intent(inout) :: mask(:)
        integer,      intent(in)    :: pick
        integer :: ip, jm2
        if (np > 0) then
          do ip = 1, np
            jm2 = find_pair(nm, ms%pair, pairs(1, ip), pairs(2, ip))
            if (jm2 == 0) then
              write(iw,'("Calc_Kinetics> Error. ", a, " (", i0, "-", i0, &
                         &") is not found in the milestone network.")') &
                trim(name), pairs(1, ip), pairs(2, ip)
              stop
            end if
            mask(jm2) = .true.
          end do
        else if (is_1d .and. nm >= 2) then
          if (pick < 0) then
            mask(minloc(ms%pos, dim = 1)) = .true.
          else
            mask(maxloc(ms%pos, dim = 1)) = .true.
          end if
          write(iw,'("Calc_Kinetics> ", a, " is not specified. Default (1D) is used.")') &
            trim(name)
        end if
      end subroutine get_milestone_set

      !---------------------------------------------------------------
      ! default:  -2 : b (1D: 2nd largest position)
      !           -3 : q (1D: largest position)
      !           -4 : inner (1D: largest position smaller than that of b)
      function pick_milestone(pair, name, mode) result(jm2)
        integer,      intent(in) :: pair(2)
        character(*), intent(in) :: name
        integer,      intent(in) :: mode
        integer :: jm2, k
        real(8) :: pmax, pref
        jm2 = 0
        if (pair(1) /= NotSpecified) then
          jm2 = find_pair(nm, ms%pair, pair(1), pair(2))
          if (jm2 == 0) then
            write(iw,'("Calc_Kinetics> Error. ", a, " (", i0, "-", i0, &
                       &") is not found in the milestone network.")') &
              trim(name), pair(1), pair(2)
            stop
          end if
          return
        end if
        if (.not. is_1d) return
        select case (mode)
        case (-3)
          jm2 = maxloc(ms%pos, dim = 1)
        case (-2, -4)
          if (mode == -2) then
            pref = maxval(ms%pos)
          else
            if (ib == 0) return
            pref = ms%pos(ib)
          end if
          pmax = -huge(1.0d0)
          do k = 1, nm
            if (ms%pos(k) < pref .and. ms%pos(k) > pmax) then
              pmax = ms%pos(k)
              jm2  = k
            end if
          end do
        end select
        if (jm2 > 0) then
          write(iw,'("Calc_Kinetics> ", a, " is not specified. Default (1D) is used: (", &
                     &i0, "-", i0, ")")') trim(name), ms%pair(:, jm2)
        end if
      end function pick_milestone

    end subroutine calc_kinetics
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine make_index(mask, idx, n)
!-----------------------------------------------------------------------
      implicit none

      logical, intent(in)  :: mask(:)
      integer, intent(out) :: idx(:)
      integer, intent(out) :: n

      integer :: i


      n = 0
      do i = 1, size(mask)
        if (mask(i)) then
          n      = n + 1
          idx(n) = i
        end if
      end do

    end subroutine make_index
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine solve_linear(n, A, b, x, ierr)
!-----------------------------------------------------------------------
!     Gaussian elimination with partial pivoting (A and b are copied)
!
      implicit none

      integer, intent(in)  :: n
      real(8), intent(in)  :: A(n, n)
      real(8), intent(in)  :: b(n)
      real(8), intent(out) :: x(n)
      integer, intent(out) :: ierr

      real(8), allocatable :: M(:, :), v(:), row(:)
      real(8) :: piv, f, amax, tmp
      integer :: i, j, k, p


      ierr = 0
      if (n == 0) return

      allocate(M(n, n), v(n), row(n))
      M = A
      v = b

      amax = maxval(abs(M))
      if (amax <= 0.0d0) then
        ierr = 1
        return
      end if

      do k = 1, n
        p   = k
        piv = abs(M(k, k))
        do i = k + 1, n
          if (abs(M(i, k)) > piv) then
            piv = abs(M(i, k))
            p   = i
          end if
        end do
        if (piv <= 1.0d-14 * amax) then
          ierr = 1
          return
        end if
        if (p /= k) then
          row     = M(k, :)
          M(k, :) = M(p, :)
          M(p, :) = row
          tmp     = v(k)
          v(k)    = v(p)
          v(p)    = tmp
        end if
        do i = k + 1, n
          f = M(i, k) / M(k, k)
          if (f /= 0.0d0) then
            M(i, k:n) = M(i, k:n) - f * M(k, k:n)
            v(i)      = v(i) - f * v(k)
          end if
        end do
      end do

      do i = n, 1, -1
        tmp = v(i)
        do j = i + 1, n
          tmp = tmp - M(i, j) * x(j)
        end do
        x(i) = tmp / M(i, i)
      end do

    end subroutine solve_linear
!-----------------------------------------------------------------------

end module mod_analyze
!=======================================================================
