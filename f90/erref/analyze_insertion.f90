!-----------------------------------------------------------------------
!
!  Insertion of the solute (included in analyze.f90)
!
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine setup_insertion(option, traj_solute, ins)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),    intent(in)    :: option
      type(s_traj),      intent(in)    :: traj_solute
      type(s_insertion), intent(inout) :: ins

      integer :: iatm


      ins%mode = option%insertion
      ins%natm = traj_solute%natm

      allocate(ins%mass     (ins%natm))
      allocate(ins%conf     (3, ins%natm))
      allocate(ins%conf_traj(3, ins%natm))
      allocate(ins%center_atoms(ins%natm))

      ins%mass(:) = traj_solute%mass(:)
      do iatm = 1, ins%natm
        ins%center_atoms(iatm) = iatm
      end do

      write(iw,*)
      write(iw,'("Setup_Insertion> Insertion mode = ", a)') &
        trim(InsertionTypes(ins%mode))

    end subroutine setup_insertion

!-----------------------------------------------------------------------
    subroutine set_solute_conformation(traj_solute, ins)
!-----------------------------------------------------------------------
!     conformation of the solute; conf has the center of mass at origin
!-----------------------------------------------------------------------
      implicit none

      type(s_traj),      intent(in)    :: traj_solute
      type(s_insertion), intent(inout) :: ins

      integer :: iatm
      real(8) :: com(3)


      ins%conf_traj(:, :) = traj_solute%coord(:, :, 1)

      com(:) = 0.0d0
      do iatm = 1, ins%natm
        com(:) = com(:) + ins%mass(iatm) * ins%conf_traj(:, iatm)
      end do
      com(:) = com(:) / sum(ins%mass)

      do iatm = 1, ins%natm
        ins%conf(:, iatm) = ins%conf_traj(:, iatm) - com(:)
      end do

    end subroutine set_solute_conformation

!-----------------------------------------------------------------------
    subroutine insert_solute(option, system, solute, ljtable, traj_bind, &
                             ins, coord, accepted)
!-----------------------------------------------------------------------
!     coordinates of one inserted solute
!     accepted = .false. when no configuration satisfying the bound-state
!     criterion is found within max_trial (stop_failed_insertion = .false.)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),            intent(in)    :: option
      type(s_er_system),         intent(in)    :: system
      type(s_er_solute),         intent(in)    :: solute
      type(s_er_ljtable),        intent(in)    :: ljtable
      type(s_traj), allocatable, intent(in)    :: traj_bind(:)
      type(s_insertion),         intent(inout) :: ins
      real(8),                   intent(out)   :: coord(:, :)
      logical,                   intent(out)   :: accepted

      integer :: iatm, itrial
      real(8) :: rot(3, 3), pos(3)


      accepted = .true.

      select case (ins%mode)

      case (InsertionFIXED)

        coord(:, :) = ins%conf_traj(:, :)

      case (InsertionRANDOM, InsertionFIXEDORIENTATION)

        pos(1) = system%box(1) * grnd()
        pos(2) = system%box(2) * grnd()
        pos(3) = system%box(3) * grnd()

        if (ins%mode == InsertionRANDOM) then
          call random_rotation(rot)
          do iatm = 1, ins%natm
            coord(:, iatm) = matmul(rot, ins%conf(:, iatm)) + pos(:)
          end do
        else
          do iatm = 1, ins%natm
            coord(:, iatm) = ins%conf(:, iatm) + pos(:)
          end do
        end if

      case (InsertionBINDING)

        accepted = .false.
        do itrial = 1, option%max_trial
          ins%ntrial = ins%ntrial + 1

          call place_guest_in_region(ins, coord)

          if (is_bound_state(ins, coord, solute, ljtable, traj_bind, &
                             system%box)) then
            accepted    = .true.
            ins%naccept = ins%naccept + 1
            exit
          end if
        end do

        if (.not. accepted .and. option%stop_failed_insertion) then
          write(iw,'("Insert_Solute> Error.")')
          write(iw,'("No bound configuration is found within max_trial = ", &
                     &i0)') option%max_trial
          write(iw,'("Check the binding parameters, or set ", &
                     &"stop_failed_insertion = .false. to skip the insertion.")')
          stop
        end if

      end select

    end subroutine insert_solute

!-----------------------------------------------------------------------
    subroutine place_guest_in_region(ins, coord)
!-----------------------------------------------------------------------
!     one trial configuration of the guest for insertion = BINDING:
!     the guest center is placed uniformly in the SDF region (SDF frame ->
!     laboratory frame through the host fitting) with random orientation
!-----------------------------------------------------------------------
      implicit none

      type(s_insertion), intent(inout) :: ins
      real(8),           intent(out)   :: coord(:, :)

      integer :: iatm, ivoxel
      real(8) :: rot(3, 3), pos(3), center(3), r(4)


      ! point in the binding region (SDF frame -> laboratory frame)
      r(1:4) = (/grnd(), grnd(), grnd(), grnd()/)
      ivoxel = min(int(r(1) * ins%nvoxel) + 1, ins%nvoxel)
      pos(:) = ins%voxel(:, ivoxel) + ins%voxel_size(:) * (r(2:4) - 0.5d0)
      call operate_trrot(ins%host_fit, 1, pos)

      ! random orientation, then the guest center is placed on pos
      call random_rotation(rot)
      do iatm = 1, ins%natm
        coord(:, iatm) = matmul(rot, ins%conf(:, iatm))
      end do

      center(:) = 0.0d0
      do iatm = 1, size(ins%center_atoms)
        center(:) = center(:) + ins%mass(ins%center_atoms(iatm)) &
                              * coord(:, ins%center_atoms(iatm))
      end do
      center(:) = center(:) / sum(ins%mass(ins%center_atoms))

      do iatm = 1, ins%natm
        coord(:, iatm) = coord(:, iatm) - center(:) + pos(:)
      end do

    end subroutine place_guest_in_region

!-----------------------------------------------------------------------
    subroutine random_rotation(rot)
!-----------------------------------------------------------------------
!     rotation matrix from a uniformly random unit quaternion
!     (rejection sampling in the 4D ball as in apply_orientation of ERmod)
!-----------------------------------------------------------------------
      implicit none

      real(8), intent(out) :: rot(3, 3)

      real(8) :: q(0:3), norm2


      do
        q(0:3) = (/grnd(), grnd(), grnd(), grnd()/)
        q(0:3) = 2.0d0 * q(0:3) - 1.0d0
        norm2  = sum(q(0:3) ** 2)
        if (norm2 < 1.0d0 .and. norm2 > 0.0d0) exit
      end do
      q(0:3) = q(0:3) / sqrt(norm2)

      rot(1, 1) = q(0)**2 + q(1)**2 - q(2)**2 - q(3)**2
      rot(2, 2) = q(0)**2 - q(1)**2 + q(2)**2 - q(3)**2
      rot(3, 3) = q(0)**2 - q(1)**2 - q(2)**2 + q(3)**2
      rot(1, 2) = 2.0d0 * (q(1) * q(2) - q(0) * q(3))
      rot(2, 1) = 2.0d0 * (q(1) * q(2) + q(0) * q(3))
      rot(1, 3) = 2.0d0 * (q(1) * q(3) + q(0) * q(2))
      rot(3, 1) = 2.0d0 * (q(1) * q(3) - q(0) * q(2))
      rot(2, 3) = 2.0d0 * (q(2) * q(3) - q(0) * q(1))
      rot(3, 2) = 2.0d0 * (q(2) * q(3) + q(0) * q(1))

    end subroutine random_rotation
!-----------------------------------------------------------------------
