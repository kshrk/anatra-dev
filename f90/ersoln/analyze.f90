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
  use mod_er_mesh
  use mod_er_system
  use mod_er_energy
  use mod_er_pme
  use mod_er_dist
  use mod_er_uv
  use mod_er_traj
  use mod_ctrl
  implicit none

  ! structures
  !
  ! solute molecules in the solute selection (traj(1))
  !
  type :: s_solute_list
    integer              :: nsolute = 0
    integer, allocatable :: atom_sta(:)     ! first atom in traj(1)
    integer, allocatable :: atom_end(:)     ! last  atom in traj(1)
    integer, allocatable :: system_mol(:)   ! molecule id in system (0: none)
  end type s_solute_list

  ! subroutines
  !
  public  :: analyze
  private :: setup_solute_list

  contains

!-----------------------------------------------------------------------
    subroutine analyze(input, trajopt, option, energy, hist, traj)
!-----------------------------------------------------------------------
      implicit none

      type(s_input),     intent(in)    :: input
      type(s_trajopt),   intent(in)    :: trajopt
      type(s_option),    intent(in)    :: option
      type(s_er_energy), intent(in)    :: energy
      type(s_er_hist),   intent(in)    :: hist
      type(s_traj),      intent(inout) :: traj(:)

      type(s_prmtop)                 :: prmtop
      type(s_er_ljtable)             :: ljtable
      type(s_er_system)              :: system
      type(s_er_solute)              :: solute
      type(s_solute_list)            :: slist
      type(s_er_mesh)                :: mesh
      type(s_er_dist)                :: dist
      type(s_er_celllist)            :: celllist
      type(s_er_pme)                 :: pme
      type(s_er_pme_work)            :: work
      type(s_er_trajfile)            :: tf

      integer                        :: ntraj_sel, nframe_total, nframe_div
      integer                        :: itraj, isel, istep_tot, idiv
      integer                        :: isolute
      integer                        :: io_flcuv
      integer                        :: nspecies, ispec
      integer,           allocatable :: sel_list(:), molmode(:)
      real(8)                        :: eself, weight, charge_total, kT
      real(8),           allocatable :: uvengy(:), uv_species(:)
      logical                        :: is_end


      ntraj_sel = size(traj)
      kT        = get_kT(option%temperature)

      ! Force field parameters
      !
      do isel = 1, ntraj_sel
        call read_er_param_index(trajopt%molinfo(isel), traj(isel))
      end do
      call read_prmtop(input%fprmtop, prmtop)
      call setup_er_ljtable(prmtop, ljtable)

      ! Solute molecules
      !
      call setup_solute_list(traj(1), option%mode(1), slist)

      ! Solvent species
      !   one solute molecule : traj(2:) are the solvent species 1, 2, ...
      !   plural solutes      : traj(1) is also a solvent species, placed at
      !                         the position of solute_species (as ERmod)
      !
      if (slist%nsolute == 1) then
        nspecies = ntraj_sel - 1
      else
        nspecies = ntraj_sel
        if (option%solute_species < 1 .or. option%solute_species > nspecies) then
          write(iw,'("Analyze> Error.")')
          write(iw,'("solute_species should be between 1 and ",i0)') nspecies
          stop
        end if
      end if

      allocate(sel_list(nspecies), molmode(nspecies))
      isel = 1
      do ispec = 1, nspecies
        if (slist%nsolute > 1 .and. ispec == option%solute_species) then
          sel_list(ispec) = 1
        else
          isel = isel + 1
          sel_list(ispec) = isel
        end if
        molmode(ispec) = option%mode(sel_list(ispec))
      end do

      call setup_er_system(traj, sel_list, molmode, prmtop, system)

      if (slist%nsolute > 1) then
        do isolute = 1, slist%nsolute
          slist%system_mol(isolute) = system%mol_offset(option%solute_species) &
                                    + isolute
        end do
      end if

      call setup_er_solute(traj(1), slist%atom_sta(1), slist%atom_end(1), &
                           prmtop, solute)

      ! total charge of the physical particles (for NPT weight in PME)
      !
      charge_total = system%charge_total
      if (slist%nsolute == 1) charge_total = charge_total + solute%charge_total

      ! Energy coordinate and distribution functions
      !
      call setup_er_mesh(hist, system%nspecies, mesh)
      call setup_er_dist(mesh, option%ndiv, option%temperature, .true.,   &
                         option%self_weight, .false., dist, option%output_dir)

      ! OR state for the ER-OR method (engovl, avovl.tt, Prob_Result)
      !
      if (option%calc_or_state) &
        call setup_er_dist_or(mesh, option%refs_dist_prefix, dist)

      if (energy%elec_type == ElecTypePME) then
        call setup_er_pme(energy, system, pme)
        call setup_er_pme_work(pme, solute%natm, work)
      end if

      allocate(uvengy(system%nmol), uv_species(system%nspecies))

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
      call open_file(er_output_path(option%output_dir, "flcuv.tt"), io_flcuv)

      write(iw,*)
      write(iw,'("Analyze> Start the calculation of energy distributions")')

      istep_tot = 0
      idiv      = 1
      do itraj = 1, input%ntraj
        call open_er_trajfile(input%ftraj(itraj), tf)

        do while (.true.)
          call read_er_frame(tf, traj, is_end)
          if (is_end) exit

          istep_tot = istep_tot + 1
          if (option%division == DivisionFRAME) then
            if (istep_tot > nframe_div * option%ndiv) exit
          end if

          call update_er_system_coord(traj, system)
          call setup_er_celllist(energy, system, celllist)
          if (energy%elec_type == ElecTypePME) then
            call update_er_pme_box(system%box, system%volume, pme)
            call prepare_er_pme_solvent(system, pme)
          end if

          weight = 1.0d0
          if (option%ensemble == EnsembleNPT) &
            weight = get_er_npt_weight(energy, system%volume, charge_total, kT)

          do isolute = 1, slist%nsolute
            call update_er_solute_coord(traj(1), slist%atom_sta(isolute), solute)
            call calc_er_uv_energy(energy, ljtable, solute, system, celllist, &
                                   pme, work, slist%system_mol(isolute),      &
                                   uvengy, eself)
            call add_er_sample(mesh, system%mol_species,                      &
                               slist%system_mol(isolute), uvengy, eself,      &
                               weight, dist, uv_species)

            if (slist%nsolute == 1) then
              write(io_flcuv,'(i9,9999f15.5)') istep_tot, uv_species
            else
              write(io_flcuv,'(2i9,9999f15.5)') isolute, istep_tot, uv_species
            end if
          end do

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

      close(io_flcuv)

      call finalize_er_dist(dist)

    end subroutine analyze

!-----------------------------------------------------------------------
    subroutine setup_solute_list(traj, mode, slist)
!-----------------------------------------------------------------------
      implicit none

      type(s_traj),        intent(in)  :: traj
      integer,             intent(in)  :: mode
      type(s_solute_list), intent(out) :: slist

      type(s_com) :: com
      integer     :: isolute


      call get_com(mode, traj, com, setup = .true., calc_coord = .false.)

      slist%nsolute = com%nmol
      allocate(slist%atom_sta  (com%nmol))
      allocate(slist%atom_end  (com%nmol))
      allocate(slist%system_mol(com%nmol))

      do isolute = 1, com%nmol
        slist%atom_sta(isolute) = com%molsta(isolute)
        slist%atom_end(isolute) = com%molend(isolute)
        if (com%molend(isolute) - com%molsta(isolute) /= &
            com%molend(1)       - com%molsta(1)) then
          write(iw,'("Setup_Solute_List> Error.")')
          write(iw,'("All the solute molecules should have the same ", &
                     &"number of atoms.")')
          stop
        end if
      end do
      slist%system_mol = 0

      write(iw,*)
      write(iw,'("Setup_Solute_List> Number of solute molecules = ", i0)') &
        slist%nsolute
      write(iw,'("                   Number of atoms per solute = ", i0)') &
        slist%atom_end(1) - slist%atom_sta(1) + 1

    end subroutine setup_solute_list

end module mod_analyze
!=======================================================================
