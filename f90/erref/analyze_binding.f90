!-----------------------------------------------------------------------
!
!  Binding region of the host for insertion = BINDING
!  (included in analyze.f90)
!
!  The bound state B is defined as
!    - the guest center is in the region where the SDF of the guest
!      (in the frame of the host fitted to fhost_ref) exceeds sdf_threshold
!    - bound_energy_min <= U(guest-host) <= bound_energy_max (optional)
!  The guest is inserted uniformly in the SDF region with random
!  orientation, and configurations not satisfying the energy criterion
!  are rejected. The acceptance ratio gives the volume of the bound state,
!  V_B = V_SDF * N_accept / N_trial, written in bound_volume.tt.
!
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine setup_binding(binding, traj_solute, prmtop, traj_bind, ins)
!-----------------------------------------------------------------------
!     traj_bind(1) : host atoms for fitting
!     traj_bind(2) : host atoms for the energy criterion (if used)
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
      nbind = 1
      if (binding%bound_energy /= BoundEnergyNONE) nbind = 2

      allocate(trajopt_bind%molinfo(nbind))
      trajopt_bind%dt       = 1.0d0
      trajopt_bind%nmolinfo = nbind
      trajopt_bind%molinfo(1) = binding%molinfo_host_fit
      if (nbind == 2) trajopt_bind%molinfo(2) = binding%molinfo_host_energy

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

        call read_er_param_index(binding%molinfo_host_energy, traj_bind(2))
        allocate(ins%host_ljtype(traj_bind(2)%natm))
        allocate(ins%host_charge(traj_bind(2)%natm))
        do iatm = 1, traj_bind(2)%natm
          ins%host_ljtype(iatm) = prmtop%iac(traj_bind(2)%ind_ref(iatm))
          ins%host_charge(iatm) = prmtop%charge(traj_bind(2)%ind_ref(iatm)) &
                                / ChargeUnitPrmtop * ChargeUnitER
        end do
      end if

      write(iw,*)
      write(iw,'("Setup_Binding> Number of grid points in the SDF region = ", &
                 &i0)') ins%nvoxel
      write(iw,'("               Volume of the SDF region (A^3) = ", f15.5)') &
        ins%region_volume
      write(iw,'("               Number of guest atoms placed   = ", i0)')     &
        size(ins%center_atoms)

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

      integer :: i, iatm, jatm, itype, jtype
      real(8) :: d(3), r2, rcut2, rinv6, acoef, bcoef, rmin2, eps, u, energy


      is_bound = .true.
      if (ins%bound_energy == BoundEnergyNONE) return

      rcut2  = ins%energy_cutoff ** 2
      energy = 0.0d0

      do i = 1, size(ins%guest_atoms)
        iatm  = ins%guest_atoms(i)
        itype = solute%ljtype(iatm)

        do jatm = 1, traj_bind(2)%natm
          d(:) = coord(:, iatm) - traj_bind(2)%coord(:, jatm, 1)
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
    subroutine write_bound_volume(kT, ins)
!-----------------------------------------------------------------------
      implicit none

      real(8),           intent(in) :: kT
      type(s_insertion), intent(in) :: ins

      integer :: io
      real(8) :: bound_volume


      bound_volume = ins%region_volume * dble(ins%naccept) / dble(ins%ntrial)

      call open_file("bound_volume.tt", io)
      write(io,'("# Volume of the bound state B estimated from the insertions")')
      write(io,'("# V_B = V_SDF * N_accept / N_trial")')
      write(io,'("# dG_corr = - kT ln(V_B / V0),  V0 = ",f10.3," A^3 (1 M)")') &
        StandardVolume
      write(io,'("N_trial          = ", i20)')    ins%ntrial
      write(io,'("N_accept         = ", i20)')    ins%naccept
      write(io,'("V_SDF   (A^3)    = ", f20.6)')  ins%region_volume
      write(io,'("V_B     (A^3)    = ", f20.6)')  bound_volume
      if (bound_volume > 0.0d0) then
        write(io,'("dG_corr (kcal/mol) = ", f18.6)') &
          - kT * log(bound_volume / StandardVolume)
      end if
      close(io)

      write(iw,*)
      write(iw,'("Write_Bound_Volume> V_B = ",f15.6," A^3 (",i0," / ",i0, &
                 &" accepted)")') bound_volume, ins%naccept, ins%ntrial

    end subroutine write_bound_volume
!-----------------------------------------------------------------------
