!=======================================================================
module mod_analyze
!=======================================================================
!$ use omp_lib
  use mod_util
  use mod_const
  use mod_input
  use mod_traj
  use mod_com
  use mod_prmtop
  use mod_xyz
  use mod_grid3d
  use mod_fitting
  use mtmod
  use mod_er_mesh
  use mod_er_system
  use mod_er_energy
  use mod_er_pme
  use mod_er_dist
  use mod_er_uv
  use mod_er_traj
  use mod_ctrl
  implicit none

  ! constants
  !
  integer, parameter :: BatchMemoryMax = 256 * 1024 * 1024   ! bytes
  real(8), parameter :: StandardVolume = 1.0d27 / Avogadro   ! A^3 (1 M)

  ! structures
  !
  ! solute insertion
  !
  type :: s_insertion
    integer              :: mode          = InsertionRANDOM
    integer              :: natm          = 0
    real(8), allocatable :: mass(:)
    real(8), allocatable :: conf(:, :)        ! conformation (COM at origin)
    real(8), allocatable :: conf_traj(:, :)   ! conformation as read

    ! binding mode
    integer              :: nvoxel        = 0
    real(8), allocatable :: voxel(:, :)       ! (3, nvoxel) in the SDF frame
    real(8)              :: voxel_size(3) = 0.0d0
    real(8)              :: region_volume = 0.0d0
    integer, allocatable :: center_atoms(:)   ! guest atoms placed on a voxel
    type(s_fit)          :: host_fit
    integer              :: bound_energy  = BoundEnergyNONE
    real(8)              :: energy_min, energy_max, energy_cutoff
    integer, allocatable :: guest_atoms(:)    ! guest atoms for the energy
    integer, allocatable :: host_ljtype(:)
    real(8), allocatable :: host_charge(:)
    integer              :: ihost_energy   = 0  ! index in traj_bind
    logical              :: use_distance   = .false.
    real(8)              :: distance_min, distance_max
    integer, allocatable :: guest_distance_atoms(:)
    integer              :: ihost_distance = 0  ! index in traj_bind
    integer(8)           :: ntrial        = 0
    integer(8)           :: naccept       = 0
    integer(8)           :: ntrial_frame0 = 0     ! counters at frame start
    integer(8)           :: naccept_frame0 = 0
    real(8), allocatable :: ratio_sum(:)      ! (ndiv) sum of N_acc/N_trial
    integer, allocatable :: nframe(:)         ! (ndiv) number of frames
  end type s_insertion

  ! subroutines
  !
  public  :: analyze
  private :: setup_insertion
  private :: set_solute_conformation
  private :: insert_solute
  private :: place_guest_in_region
  private :: random_rotation
  private :: setup_binding
  private :: fit_host
  private :: is_bound_state
  private :: is_in_distance_range
  private :: setup_bound_count
  private :: start_bound_frame
  private :: end_bound_frame
  private :: write_bound_volume
  private :: analyze_bound_volume

  contains

!-----------------------------------------------------------------------
    subroutine analyze(input, trajopt, option, binding, energy, hist, traj)
!-----------------------------------------------------------------------
!     traj(1)       : solute (atoms in the solute trajectory)
!     traj(2:nsel)  : solvent species (atoms in the reference trajectory)
!-----------------------------------------------------------------------
      implicit none

      type(s_input),     intent(in)    :: input
      type(s_trajopt),   intent(in)    :: trajopt
      type(s_option),    intent(in)    :: option
      type(s_binding),   intent(in)    :: binding
      type(s_er_energy), intent(in)    :: energy
      type(s_er_hist),   intent(in)    :: hist
      type(s_traj),      intent(inout) :: traj(:)

      type(s_prmtop)                   :: prmtop
      type(s_er_ljtable)               :: ljtable
      type(s_er_system)                :: system
      type(s_er_solute)                :: solute
      type(s_er_mesh)                  :: mesh
      type(s_er_dist)                  :: dist
      type(s_er_celllist)              :: celllist
      type(s_er_pme)                   :: pme
      type(s_insertion)                :: ins
      type(s_er_trajfile)              :: tf, tf_solute
      type(s_traj),        allocatable :: traj_bind(:)
      type(s_er_pme_work), allocatable :: work(:)
      type(s_er_solute),   allocatable :: solute_thread(:)

      integer                          :: nsel, nspecies, isel, ispec
      integer                          :: nframe_total, nframe_div
      integer                          :: itraj, istep_tot, idiv, idiv_frame
      integer                          :: nthread, ithread, nbatch
      integer                          :: iins, ib, nb, io_progress
      integer,             allocatable :: sel_list(:), molmode(:)
      real(8)                          :: weight, kT
      real(8),             allocatable :: conf_batch(:, :, :)
      real(8),             allocatable :: uvengy(:, :), eself(:), uv_species(:)
      logical,             allocatable :: accepted(:)
      logical                          :: is_end


      nsel = size(traj)
      kT   = get_kT(option%temperature)

      ! Force field parameters
      !
      do isel = 1, nsel
        call read_er_param_index(trajopt%molinfo(isel), traj(isel))
      end do
      call read_prmtop(input%fprmtop, prmtop)
      call setup_er_ljtable(prmtop, ljtable)

      ! Solvent species and solute
      !
      nspecies = nsel - 1
      allocate(sel_list(nspecies), molmode(nspecies))
      do ispec = 1, nspecies
        sel_list(ispec) = ispec + 1
        molmode (ispec) = option%mode(ispec + 1)
      end do
      call setup_er_system(traj, sel_list, molmode, prmtop, system)
      call setup_er_solute(traj(1), 1, traj(1)%natm, prmtop, solute)

      write(iw,*)
      write(iw,'("Analyze> Number of solute atoms = ", i0)') solute%natm

      ! Insertion
      !
      call setup_insertion(option, traj(1), ins)
      if (option%insertion == InsertionBINDING) then
        call setup_binding(binding, traj(1), prmtop, traj_bind, ins)
        call setup_bound_count(option%ndiv, ins)
      end if

      ! volume of the bound state only (no solute-solvent energy)
      !
      if (option%calc_standard_correction) then
        call analyze_bound_volume(input, option, kT, solute, ljtable, &
                                  traj, traj_bind, ins)
        return
      end if

      ! Energy coordinate and distribution functions
      !
      call setup_er_mesh(hist, system%nspecies, mesh)
      call setup_er_dist(mesh, option%ndiv, option%temperature, .false.,  &
                         option%self_weight, option%correlation, dist, &
                         option%output_dir)

      ! Work space for OpenMP threads (one solute energy per thread)
      !
      nthread = 1
      !$ nthread = omp_get_max_threads()

      allocate(work(nthread), solute_thread(nthread))
      if (energy%elec_type == ElecTypePME) then
        call setup_er_pme(energy, system, pme)
        do ithread = 1, nthread
          call setup_er_pme_work(pme, solute%natm, work(ithread))
        end do
      end if
      do ithread = 1, nthread
        solute_thread(ithread) = solute
      end do

      nbatch = int(min(dble(option%maxins),                               &
                       max(dble(nthread),                                 &
                           dble(BatchMemoryMax) / (8.0d0 * system%nmol))))
      write(iw,'("Analyze> Number of threads = ", i0, &
                 &", insertions per batch = ", i0)') nthread, nbatch

      allocate(conf_batch(3, solute%natm, nbatch), accepted(nbatch))
      allocate(uvengy(system%nmol, nbatch), eself(nbatch))
      allocate(uv_species(system%nspecies))

      ! Division of the trajectories
      !
      call count_er_frames(input%ftraj, input%ntraj, nframe_total)

      if (option%division == DivisionFRAME) then
        nframe_div = nframe_total / option%ndiv
        if (nframe_div <= 0) then
          write(iw,'("Analyze> Error.")')
          write(iw,'("Number of frames (",i0,") is smaller than ndiv.")') &
            nframe_total
          stop
        end if
        write(iw,'("Analyze> Number of frames per division = ", i0)') nframe_div
      end if

      ! Main loop
      !
      call sgrnd(option%seed)
      call open_er_trajfile(option%ftraj_solute, tf_solute)
      call open_file(er_output_path(option%output_dir, "progress.tt"), &
                     io_progress)

      write(iw,*)
      write(iw,'("Analyze> Start the calculation of energy distributions")')

      istep_tot = 0
      idiv      = 1
      do itraj = 1, input%ntraj
        call open_er_trajfile(input%ftraj(itraj), tf)

        do while (.true.)
          call read_er_frame(tf, traj(2:nsel), is_end)
          if (is_end) exit

          istep_tot = istep_tot + 1
          if (option%division == DivisionFRAME) then
            if (istep_tot > nframe_div * option%ndiv) exit
          end if

          if (allocated(traj_bind)) call send_er_frame(tf, traj_bind)

          ! solvent configuration
          !
          call update_er_system_coord(traj, system)
          call setup_er_celllist(energy, system, celllist)
          if (energy%elec_type == ElecTypePME) then
            call update_er_pme_box(system%box, system%volume, pme)
            call prepare_er_pme_solvent(system, pme)
          end if
          if (option%insertion == InsertionBINDING) &
            call fit_host(traj_bind(1), system%box, ins)

          idiv_frame = idiv
          if (option%division == DivisionTRAJECTORY) idiv_frame = itraj
          if (option%insertion == InsertionBINDING) call start_bound_frame(ins)

          weight = 1.0d0
          if (option%ensemble == EnsembleNPT) &
            weight = get_er_npt_weight(energy, system%volume, &
                                       system%charge_total, kT)

          ! insertions in batches
          !
          do iins = 1, option%maxins, nbatch
            nb = min(nbatch, option%maxins - iins + 1)

            ! positions and orientations (serial for reproducibility);
            ! the solute conformation is read for each insertion from the
            ! solute trajectory (cyclic), as SltConf in ERmod
            do ib = 1, nb
              call read_er_frame_cyclic(tf_solute, traj(1:1))
              call set_solute_conformation(traj(1), ins)
              call insert_solute(option, system, solute, ljtable, traj_bind, &
                                 ins, conf_batch(:, :, ib), accepted(ib))
            end do

            ! energies (parallel over insertions)
            !$omp parallel do default(shared) private(ib, ithread) &
            !$omp   schedule(dynamic)
            do ib = 1, nb
              if (.not. accepted(ib)) cycle
              ithread = 1
              !$ ithread = omp_get_thread_num() + 1
              solute_thread(ithread)%coord(:, :) = conf_batch(:, :, ib)
              call calc_er_uv_energy(energy, ljtable, solute_thread(ithread), &
                                     system, celllist, pme, work(ithread),    &
                                     0, uvengy(:, ib), eself(ib))
            end do
            !$omp end parallel do

            ! distributions (serial, in the order of insertions)
            do ib = 1, nb
              if (.not. accepted(ib)) cycle
              call add_er_sample(mesh, system%mol_species, 0, uvengy(:, ib),   &
                                 eself(ib), weight, dist, uv_species)
            end do
          end do

          if (option%insertion == InsertionBINDING) &
            call end_bound_frame(idiv_frame, ins)

          write(io_progress, *) istep_tot

          ! end of the division
          !
          if (option%division == DivisionFRAME) then
            if (istep_tot == nframe_div * idiv) then
              call store_er_dist(mesh, idiv, dist)
              idiv = idiv + 1
            end if
          end if

        end do

        call close_er_trajfile(tf)

        if (option%division == DivisionTRAJECTORY) then
          call store_er_dist(mesh, itraj, dist)
        end if
      end do

      close(io_progress)
      call close_er_trajfile(tf_solute)

      call finalize_er_dist(dist)

      if (option%insertion == InsertionBINDING) &
        call write_bound_volume(kT, option%output_dir, ins)

    end subroutine analyze

    include 'analyze_insertion.f90'
    include 'analyze_binding.f90'
    include 'analyze_volume.f90'

end module mod_analyze
!=======================================================================
