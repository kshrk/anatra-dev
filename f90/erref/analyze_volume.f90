!-----------------------------------------------------------------------
!
!  Volume of the bound state for the standard-state correction
!  (calc_standard_correction = .true., insertion = BINDING;
!   included in analyze.f90)
!
!  In each frame of the reference trajectories, maxins trial
!  configurations of the guest are generated in the SDF region of the
!  host (place_guest_in_region), and the fraction satisfying the bound-
!  state criterion (is_bound_state) is counted. The solute-solvent
!  energies and the energy distributions are not computed.
!  The result is written in bound_volume.tt:
!    P_B     = < N_accept / N_trial >_frame
!    V_B     = V_SDF * P_B
!    dG_corr = - kT ln(V_B / V0)
!  This corresponds to calc_energy = .false. (out.popul) of the ERmod
!  version in eror-bfe, where V_ins * N_b / N corresponds to V_B here.
!
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine analyze_bound_volume(input, option, kT, solute, ljtable, &
                                    traj, traj_bind, ins)
!-----------------------------------------------------------------------
      implicit none

      type(s_input),             intent(in)    :: input
      type(s_option),            intent(in)    :: option
      real(8),                   intent(in)    :: kT
      type(s_er_solute),         intent(in)    :: solute
      type(s_er_ljtable),        intent(in)    :: ljtable
      type(s_traj),              intent(inout) :: traj(:)
      type(s_traj), allocatable, intent(inout) :: traj_bind(:)
      type(s_insertion),         intent(inout) :: ins

      type(s_er_trajfile)  :: tf, tf_solute
      integer              :: nsel, nframe_total, nframe_div
      integer              :: itraj, istep_tot, idiv, iins
      integer              :: io_progress
      real(8)              :: box(3)
      real(8), allocatable :: coord(:, :)
      logical              :: is_end


      nsel = size(traj)

      ! division of the trajectories
      !
      call count_er_frames(input%ftraj, input%ntraj, nframe_total)

      nframe_div = 0
      if (option%division == DivisionFRAME) then
        nframe_div = nframe_total / option%ndiv
        if (nframe_div <= 0) then
          write(iw,'("Analyze_Bound_Volume> Error.")')
          write(iw,'("Number of frames (",i0,") is smaller than ndiv.")') &
            nframe_total
          stop
        end if
        write(iw,'("Analyze_Bound_Volume> Number of frames per division = ", &
                   &i0)') nframe_div
      end if

      allocate(coord(3, solute%natm))

      ! main loop
      !
      call sgrnd(option%seed)
      call open_er_trajfile(option%ftraj_solute, tf_solute)
      call open_file(er_output_path(option%output_dir, "progress.tt"), &
                     io_progress)

      write(iw,*)
      write(iw,'("Analyze_Bound_Volume> Start the calculation of the volume ", &
                 &"of the bound state (no solute-solvent energy)")')
      write(iw,'("                      Trials per frame = ", i0)') &
        option%maxins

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

          call send_er_frame(tf, traj_bind)

          ! host fitting in this frame
          !
          box(1:3) = traj(2)%box(1:3, 1)
          call fit_host(traj_bind(1), box, ins)

          ! trials (each counted once, no repetition until acceptance)
          !
          call start_bound_frame(ins)
          do iins = 1, option%maxins
            ! solute conformation for each trial (cyclic, as in ERmod)
            call read_er_frame_cyclic(tf_solute, traj(1:1))
            call set_solute_conformation(traj(1), ins)
            call place_guest_in_region(ins, coord)
            ins%ntrial = ins%ntrial + 1
            if (is_bound_state(ins, coord, solute, ljtable, traj_bind, box)) &
              ins%naccept = ins%naccept + 1
          end do

          if (option%division == DivisionTRAJECTORY) then
            call end_bound_frame(itraj, ins)
          else
            call end_bound_frame(idiv, ins)
            if (istep_tot == nframe_div * idiv) idiv = idiv + 1
          end if

          write(io_progress, *) istep_tot

        end do

        call close_er_trajfile(tf)
      end do

      close(io_progress)
      call close_er_trajfile(tf_solute)

      call write_bound_volume(kT, option%output_dir, ins)

    end subroutine analyze_bound_volume
!-----------------------------------------------------------------------
