!-----------------------------------------------------------------------
!
!  Binding region of the host for insertion = BINDING
!  (included in analyze.f90)
!
!  The bound state B is defined as
!    - the guest center is in the region where the SDF of the guest
!      (in the frame of the host fitted to fhost_ref) exceeds sdf_threshold
!    - bound_distance_min <= R(guest-host) <= bound_distance_max (optional;
!      R is the distance between the centers of mass of the atoms in
!      molinfo_guest_distance and molinfo_host_distance)
!    - bound_energy_min <= U(guest-host) <= bound_energy_max (optional)
!  The guest is inserted uniformly in the SDF region with random
!  orientation, and configurations not satisfying the energy criterion
!  are rejected. The acceptance ratio gives the volume of the bound state,
!    V_B = V_SDF * < N_accept(frame) / N_trial(frame) >_frame,
!  written in bound_volume.tt. The ratio is averaged over the frames,
!  since the number of trials per frame differs between the frames when
!  the trials are repeated until acceptance (energy calculation).
!  With calc_standard_correction = .true., maxins trials per frame are
!  carried out
!  without the solute-solvent energy (standard-state correction only).
!
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine setup_binding(binding, traj_solute, prmtop, traj_bind, ins)
!-----------------------------------------------------------------------
!     traj_bind(1) : host atoms for fitting
!     traj_bind(ins%ihost_energy)   : host atoms for the energy criterion
!     traj_bind(ins%ihost_distance) : host atoms for the distance criterion
!-----------------------------------------------------------------------
      implicit none

      type(s_binding),           intent(in)    :: binding
      type(s_traj),              intent(in)    :: traj_solute
      type(s_prmtop),            intent(in)    :: prmtop
      type(s_traj), allocatable, intent(out)   :: traj_bind(:)
      type(s_insertion),         intent(inout) :: ins

      type(s_trajopt) :: trajopt_bind
      type(s_func3d)  :: sdf
      type(s_xyz)     :: xyz
      integer         :: nbind, io, ix, iy, iz, ivoxel, iatm


      ! host selections
      !
      ins%use_distance = (trim(binding%molinfo_host_distance) /= "")

      nbind = 1
      if (binding%bound_energy /= BoundEnergyNONE) then
        nbind = nbind + 1
        ins%ihost_energy = nbind
      end if
      if (ins%use_distance) then
        nbind = nbind + 1
        ins%ihost_distance = nbind
      end if

      allocate(trajopt_bind%molinfo(nbind))
      trajopt_bind%dt       = 1.0d0
      trajopt_bind%nmolinfo = nbind
      trajopt_bind%molinfo(1) = binding%molinfo_host_fit
      if (ins%ihost_energy > 0) &
        trajopt_bind%molinfo(ins%ihost_energy)   = binding%molinfo_host_energy
      if (ins%use_distance) &
        trajopt_bind%molinfo(ins%ihost_distance) = binding%molinfo_host_distance

      allocate(traj_bind(nbind))
      do iatm = 1, nbind
        call setup_traj_from_args(trajopt_bind, 1, traj_bind(iatm), trajid = iatm)
      end do

      ! reference structure of the host (frame of the SDF)
      !
      call open_file(binding%fhost_ref, io, stat = 'old')
      call read_xyz(io, xyz)
      close(io)

      if (xyz%natm /= traj_bind(1)%natm) then
        write(iw,'("Setup_Binding> Error.")')
        write(iw,'("Number of atoms in fhost_ref (",i0,") differs from ", &
                   &"molinfo_host_fit (",i0,")")') xyz%natm, traj_bind(1)%natm
        stop
      end if

      call setup_fit(traj_bind(1), ins%host_fit)
      ins%host_fit%movcoord(:, :) = xyz%coord(:, :)

      ! binding region from the SDF
      !
      call read_dx(binding%fsdf, sdf)

      ins%nvoxel = count(sdf%data >= binding%sdf_threshold)
      if (ins%nvoxel == 0) then
        write(iw,'("Setup_Binding> Error.")')
        write(iw,'("No grid point of the SDF exceeds sdf_threshold.")')
        stop
      end if

      allocate(ins%voxel(3, ins%nvoxel))
      ivoxel = 0
      do iz = 1, sdf%ng3(3)
        do iy = 1, sdf%ng3(2)
          do ix = 1, sdf%ng3(1)
            if (sdf%data(ix, iy, iz) >= binding%sdf_threshold) then
              ivoxel = ivoxel + 1
              ins%voxel(:, ivoxel) = sdf%origin(:) &
                                   + sdf%del(:) * dble((/ix, iy, iz/) - 1)
            end if
          end do
        end do
      end do

      ins%voxel_size(:)  = sdf%del(:)
      ins%region_volume  = dble(ins%nvoxel) * product(sdf%del(:))

      ! guest atoms placed on the sampled point
      !
      if (trim(binding%molinfo_guest_center) /= "") then
        call setup_guest_atoms(binding%molinfo_guest_center, traj_solute, &
                               ins%center_atoms)
      end if

      ! energy criterion
      !
      ins%bound_energy  = binding%bound_energy
      ins%energy_min    = binding%bound_energy_min
      ins%energy_max    = binding%bound_energy_max
      ins%energy_cutoff = binding%bound_energy_cutoff

      if (ins%bound_energy /= BoundEnergyNONE) then
        call setup_guest_atoms(binding%molinfo_guest_energy, traj_solute, &
                               ins%guest_atoms)

        associate (host => traj_bind(ins%ihost_energy))
          call read_er_param_index(binding%molinfo_host_energy, host)
          allocate(ins%host_ljtype(host%natm))
          allocate(ins%host_charge(host%natm))
          do iatm = 1, host%natm
            ins%host_ljtype(iatm) = prmtop%iac(host%ind_ref(iatm))
            ins%host_charge(iatm) = prmtop%charge(host%ind_ref(iatm)) &
                                  / ChargeUnitPrmtop * ChargeUnitER
          end do
        end associate
      end if

      ! distance criterion
      !
      if (ins%use_distance) then
        call setup_guest_atoms(binding%molinfo_guest_distance, traj_solute, &
                               ins%guest_distance_atoms)
        ins%distance_min = binding%bound_distance_min
        ins%distance_max = binding%bound_distance_max
      end if

      write(iw,*)
      write(iw,'("Setup_Binding> Number of grid points in the SDF region = ", &
                 &i0)') ins%nvoxel
      write(iw,'("               Volume of the SDF region (A^3) = ", f15.5)') &
        ins%region_volume
      write(iw,'("               Number of guest atoms placed   = ", i0)')     &
        size(ins%center_atoms)
      if (ins%use_distance) then
        write(iw,'("               Distance criterion (A)         = ", &
                   &f10.4," - ",es12.5)') ins%distance_min, ins%distance_max
      end if

    end subroutine setup_binding

!-----------------------------------------------------------------------
    subroutine setup_guest_atoms(fmolinfo, traj_solute, atoms)
!-----------------------------------------------------------------------
!     solute atom ids (1..natm) of the atoms listed in fmolinfo
!     (matched by the trajectory index, 6th column of molinfo)
!-----------------------------------------------------------------------
      implicit none

      character(*),         intent(in)  :: fmolinfo
      type(s_traj),         intent(in)  :: traj_solute
      integer, allocatable, intent(out) :: atoms(:)

      type(s_trajopt) :: trajopt_guest
      type(s_traj)    :: traj_guest
      integer         :: iatm, jatm


      allocate(trajopt_guest%molinfo(1))
      trajopt_guest%dt         = 1.0d0
      trajopt_guest%nmolinfo   = 1
      trajopt_guest%molinfo(1) = fmolinfo
      call setup_traj_from_args(trajopt_guest, 1, traj_guest, trajid = 1)

      allocate(atoms(traj_guest%natm))
      do iatm = 1, traj_guest%natm
        atoms(iatm) = 0
        do jatm = 1, traj_solute%natm
          if (traj_solute%ind(jatm) == traj_guest%ind(iatm)) then
            atoms(iatm) = jatm
            exit
          end if
        end do
        if (atoms(iatm) == 0) then
          write(iw,'("Setup_Guest_Atoms> Error.")')
          write(iw,'("Atom ",i0," in ",a," is not in the solute.")') &
            traj_guest%ind(iatm), trim(fmolinfo)
          stop
        end if
      end do

      call dealloc_traj(traj_guest)

    end subroutine setup_guest_atoms

!-----------------------------------------------------------------------
    subroutine fit_host(traj_host, box, ins)
!-----------------------------------------------------------------------
!     superimpose the reference host (SDF frame) on the current host
!-----------------------------------------------------------------------
      implicit none

      type(s_traj),      intent(in)    :: traj_host
      real(8),           intent(in)    :: box(3)
      type(s_insertion), intent(inout) :: ins

      integer :: iatm
      real(8) :: d(3)


      ! make the host whole (minimum image from the first atom)
      ins%host_fit%refcoord(:, 1) = traj_host%coord(:, 1, 1)
      do iatm = 2, traj_host%natm
        d(:) = traj_host%coord(:, iatm, 1) - traj_host%coord(:, 1, 1)
        d(:) = d(:) - box(:) * anint(d(:) / box(:))
        ins%host_fit%refcoord(:, iatm) = traj_host%coord(:, 1, 1) + d(:)
      end do

      call get_trrot(ins%host_fit)

    end subroutine fit_host

!-----------------------------------------------------------------------
    function is_bound_state(ins, coord, solute, ljtable, traj_bind, box) &
      result(is_bound)
!-----------------------------------------------------------------------
      implicit none

      type(s_insertion),  intent(in) :: ins
      real(8),            intent(in) :: coord(:, :)
      type(s_er_solute),  intent(in) :: solute
      type(s_er_ljtable), intent(in) :: ljtable
      type(s_traj),       intent(in) :: traj_bind(:)
      real(8),            intent(in) :: box(3)
      logical                        :: is_bound

      integer :: i, iatm, jatm, itype, jtype, ihost
      real(8) :: d(3), r2, rcut2, rinv6, acoef, bcoef, rmin2, eps, u, energy


      is_bound = .true.

      ! distance between the centers of mass
      !
      if (ins%use_distance) then
        is_bound = is_in_distance_range(ins, coord, &
                                        traj_bind(ins%ihost_distance), box)
        if (.not. is_bound) return
      end if

      if (ins%bound_energy == BoundEnergyNONE) return

      ! guest-host interaction energy
      !
      ihost  = ins%ihost_energy
      rcut2  = ins%energy_cutoff ** 2
      energy = 0.0d0

      do i = 1, size(ins%guest_atoms)
        iatm  = ins%guest_atoms(i)
        itype = solute%ljtype(iatm)

        do jatm = 1, traj_bind(ihost)%natm
          d(:) = coord(:, iatm) - traj_bind(ihost)%coord(:, jatm, 1)
          d(:) = d(:) - box(:) * anint(d(:) / box(:))
          r2   = d(1) * d(1) + d(2) * d(2) + d(3) * d(3)
          if (r2 > rcut2) cycle

          if (ins%bound_energy == BoundEnergyELEC) then
            u = solute%charge(iatm) * ins%host_charge(jatm) / sqrt(r2)
          else
            jtype = ins%host_ljtype(jatm)
            acoef = ljtable%acoef(jtype, itype)
            bcoef = ljtable%bcoef(jtype, itype)
            if (bcoef == 0.0d0) cycle
            rinv6 = 1.0d0 / (r2 * r2 * r2)
            u     = acoef * rinv6 * rinv6 - bcoef * rinv6

            ! Weeks-Chandler-Andersen separation at the LJ minimum
            rmin2 = (2.0d0 * acoef / bcoef) ** (1.0d0 / 3.0d0)
            eps   = bcoef * bcoef / (4.0d0 * acoef)
            if (ins%bound_energy == BoundEnergyVDWATTRACTIVE) then
              if (r2 < rmin2) u = - eps
            else if (ins%bound_energy == BoundEnergyVDWREPULSIVE) then
              if (r2 < rmin2) then
                u = u + eps
              else
                u = 0.0d0
              end if
            end if
          end if

          energy = energy + u
        end do
      end do

      is_bound = (energy >= ins%energy_min .and. energy <= ins%energy_max)

    end function is_bound_state

!-----------------------------------------------------------------------
    function is_in_distance_range(ins, coord, traj_host, box) result(is_in)
!-----------------------------------------------------------------------
!     distance between the center of mass of the guest atoms and that
!     of the host atoms (the host is made whole by the minimum image
!     from its first atom; minimum image for the distance)
!-----------------------------------------------------------------------
      implicit none

      type(s_insertion), intent(in) :: ins
      real(8),           intent(in) :: coord(:, :)
      type(s_traj),      intent(in) :: traj_host
      real(8),           intent(in) :: box(3)
      logical                       :: is_in

      integer :: i, iatm
      real(8) :: com_guest(3), com_host(3), d(3), mass_sum, r


      com_guest(:) = 0.0d0
      mass_sum     = 0.0d0
      do i = 1, size(ins%guest_distance_atoms)
        iatm = ins%guest_distance_atoms(i)
        com_guest(:) = com_guest(:) + ins%mass(iatm) * coord(:, iatm)
        mass_sum     = mass_sum + ins%mass(iatm)
      end do
      com_guest(:) = com_guest(:) / mass_sum

      com_host(:) = 0.0d0
      mass_sum    = 0.0d0
      do iatm = 1, traj_host%natm
        d(:) = traj_host%coord(:, iatm, 1) - traj_host%coord(:, 1, 1)
        d(:) = d(:) - box(:) * anint(d(:) / box(:))
        com_host(:) = com_host(:) + traj_host%mass(iatm) * d(:)
        mass_sum    = mass_sum + traj_host%mass(iatm)
      end do
      com_host(:) = traj_host%coord(:, 1, 1) + com_host(:) / mass_sum

      d(:) = com_guest(:) - com_host(:)
      d(:) = d(:) - box(:) * anint(d(:) / box(:))
      r    = sqrt(d(1) * d(1) + d(2) * d(2) + d(3) * d(3))

      is_in = (r >= ins%distance_min .and. r <= ins%distance_max)

    end function is_in_distance_range

!-----------------------------------------------------------------------
    subroutine setup_bound_count(ndiv, ins)
!-----------------------------------------------------------------------
      implicit none

      integer,           intent(in)    :: ndiv
      type(s_insertion), intent(inout) :: ins


      allocate(ins%ratio_sum(ndiv), ins%nframe(ndiv))
      ins%ratio_sum(:) = 0.0d0
      ins%nframe(:)    = 0
      ins%ntrial       = 0
      ins%naccept      = 0

    end subroutine setup_bound_count

!-----------------------------------------------------------------------
    subroutine start_bound_frame(ins)
!-----------------------------------------------------------------------
      implicit none

      type(s_insertion), intent(inout) :: ins


      ins%ntrial_frame0  = ins%ntrial
      ins%naccept_frame0 = ins%naccept

    end subroutine start_bound_frame

!-----------------------------------------------------------------------
    subroutine end_bound_frame(idiv, ins)
!-----------------------------------------------------------------------
!     acceptance ratio of this frame, accumulated for division idiv
!-----------------------------------------------------------------------
      implicit none

      integer,           intent(in)    :: idiv
      type(s_insertion), intent(inout) :: ins

      integer(8) :: ntrial


      ntrial = ins%ntrial - ins%ntrial_frame0
      if (ntrial == 0) return

      ins%ratio_sum(idiv) = ins%ratio_sum(idiv)                       &
                          + dble(ins%naccept - ins%naccept_frame0)    &
                          / dble(ntrial)
      ins%nframe(idiv)    = ins%nframe(idiv) + 1

    end subroutine end_bound_frame

!-----------------------------------------------------------------------
    subroutine write_bound_volume(kT, output_dir, ins)
!-----------------------------------------------------------------------
!     V_B and dG_corr = - kT ln(V_B / V0) for each division and in total
!     (error: standard error over the divisions)
!-----------------------------------------------------------------------
      implicit none

      real(8),           intent(in) :: kT
      character(*),      intent(in) :: output_dir
      type(s_insertion), intent(in) :: ins

      integer :: io, idiv, ndiv, nvalid
      real(8) :: prob, bound_volume, volume_div, error_volume


      ndiv = size(ins%nframe)
      if (sum(ins%nframe) == 0) then
        write(iw,'("Write_Bound_Volume> Error.")')
        write(iw,'("No insertion is carried out.")')
        stop
      end if

      prob         = sum(ins%ratio_sum) / dble(sum(ins%nframe))
      bound_volume = ins%region_volume * prob

      call open_file(er_output_path(output_dir, "bound_volume.tt"), io)
      write(io,'("# Volume of the bound state B estimated from the insertions")')
      write(io,'("#   P_B     = < N_accept / N_trial >_frame")')
      write(io,'("#   V_B     = V_SDF * P_B")')
      write(io,'("#   dG_corr = - kT ln(V_B / V0),  V0 = ",f10.3, &
                 &" A^3 (1 M),  kT = ",f10.6," kcal/mol")') StandardVolume, kT
      write(io,'("#")')
      write(io,'("# division     N_frame             P_B         V_B (A^3)", &
                 &"  dG_corr (kcal/mol)")')

      nvalid       = 0
      error_volume = 0.0d0
      do idiv = 1, ndiv
        if (ins%nframe(idiv) == 0) then
          write(io,'(i10, i12, a)') idiv, 0, "   (no frame)"
          cycle
        end if
        volume_div = ins%region_volume * ins%ratio_sum(idiv) &
                   / dble(ins%nframe(idiv))
        if (volume_div > 0.0d0) then
          write(io,'(i10, i12, es16.7, f18.6, f20.6)') idiv, ins%nframe(idiv), &
            volume_div / ins%region_volume, volume_div,                      &
            - kT * log(volume_div / StandardVolume)
        else
          write(io,'(i10, i12, es16.7, f18.6, a20)') idiv, ins%nframe(idiv),   &
            0.0d0, 0.0d0, "-"
        end if
        nvalid       = nvalid + 1
        error_volume = error_volume + (volume_div - bound_volume) ** 2
      end do

      write(io,'("#")')
      write(io,'("N_trial              = ", i20)')   ins%ntrial
      write(io,'("N_accept             = ", i20)')   ins%naccept
      write(io,'("V_SDF   (A^3)        = ", f20.6)') ins%region_volume
      write(io,'("P_B                  = ", es20.7)') prob
      write(io,'("V_B     (A^3)        = ", f20.6)') bound_volume

      if (bound_volume > 0.0d0) then
        write(io,'("dG_corr (kcal/mol)   = ", f20.6)') &
          - kT * log(bound_volume / StandardVolume)
        if (nvalid > 1) then
          error_volume = sqrt(error_volume / dble(nvalid * (nvalid - 1)))
          write(io,'("error of V_B (A^3)   = ", f20.6, &
                     &"  (standard error over divisions)")') error_volume
          write(io,'("error of dG_corr     = ", f20.6, &
                     &"  (kT * error of V_B / V_B)")') &
            kT * error_volume / bound_volume
        end if
      else
        write(io,'("dG_corr (kcal/mol)   = ", a20, "  (no accepted insertion)")') "-"
      end if
      close(io)

      write(iw,*)
      write(iw,'("Write_Bound_Volume> V_B = ",f15.6," A^3 (",i0," / ",i0, &
                 &" accepted)")') bound_volume, ins%naccept, ins%ntrial

    end subroutine write_bound_volume
!-----------------------------------------------------------------------
