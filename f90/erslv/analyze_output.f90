!-----------------------------------------------------------------------
!
!  Output of the solvation free energy (wrtresl, wrtmerge, wrtcumu of
!  slvfe in ERmod; the format of the standard output is the same)
!  included in analyze.f90
!
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine write_result(option, fe)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),  intent(in) :: option
      type(s_fe_data), intent(in) :: fe

      integer              :: igroup, igroup_ref
      real(8)              :: mesh_error, stat_error
      real(8), allocatable :: mesh_diff(:)


      if (option%use_self_energy) &
        write(6, "(A,f12.4,A)") "  Self-energy of the solute   =   ", &
          fe%self_energy, "  kcal/mol"

      igroup_ref = 1
      do igroup = 1, fe%ngroup
        if (fe%group_size(igroup) == option%group_pick) then
          igroup_ref = igroup
          exit
        end if
      end do

      allocate(mesh_diff(option%mesh_error_group_min:option%mesh_error_group_max))
      mesh_diff(:) = -1.0d0

      call write_merge(option, fe, igroup_ref, mesh_diff, stat_error)

      mesh_error = maxval(mesh_diff, mask = (mesh_diff > 0.0d0))

      select case (option%mesh_error_output)
      case (MeshErrorNO)
      case (MeshErrorYES)
        write(6, *)
        write(6, "(A,f8.3,A)") " Mesh error is ", mesh_error, " kcal/mol"
      case default
        if (mesh_error < option%mesh_error_threshold) then
        else if (mesh_error > stat_error) then
          write(6, *)
          write(6, "(A,f8.3,A,f8.3,A)") " Warning: mesh error is ", mesh_error, &
            " kcal/mol and is larger than the 95% error of ", stat_error,     &
            " kcal/mol"
        else if (option%mesh_error_threshold > 0.0d0 .and. &
                 mesh_error > option%mesh_error_threshold) then
          write(6, *)
          write(6, "(A,f8.3,A,f8.3,A)") " Warning: mesh error is ", mesh_error, &
            " kcal/mol and is larger than the threshold value of ",           &
            option%mesh_error_threshold, " kcal/mol"
        end if
      end select

      deallocate(mesh_diff)

    end subroutine write_result

!-----------------------------------------------------------------------
    subroutine write_merge(option, fe, igroup_ref, mesh_diff, stat_error)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),  intent(in)    :: option
      type(s_fe_data), intent(in)    :: fe
      integer,         intent(in)    :: igroup_ref
      real(8),         intent(inout) :: mesh_diff(option%mesh_error_group_min:)
      real(8),         intent(out)   :: stat_error

      integer              :: ispec, igroup, irun, group, large, nrow, irow, i
      real(8)              :: ave, sd, ave_ref, nrun_r, val
      real(8), allocatable :: block(:, :), show(:)


      allocate(block(0:fe%nspecies, fe%nrun), show(fe%nrun))

      if (option%use_ave_energy) then
        block(0:fe%nspecies, 1:fe%nrun) = fe%ave_energy_block(0:fe%nspecies, 1:fe%nrun)
        write(6, *)
        write(6, *)
        write(6, "(A)") " cumulative average & 95% error for solvation energy"
        call write_cumulative_average(fe, block)
        write(6, *)
      end if

      do ispec = 0, fe%nspecies
        if (fe%nspecies == 1 .and. ispec /= 0) cycle
        ave_ref = sum(fe%free_energy(ispec, igroup_ref, 1:fe%nrun)) / dble(fe%nrun)

        do igroup = 1, fe%ngroup
          group  = fe%group_size(igroup)
          large  = fe%large_percent(igroup)
          ave    = 0.0d0
          sd     = 0.0d0
          do irun = 1, fe%nrun
            val = fe%free_energy(ispec, igroup, irun)
            ave = ave + val
            sd  = sd  + val ** 2
          end do
          nrun_r = dble(fe%nrun)
          ave    = ave / nrun_r
          if (fe%nrun > 1) then
            sd = sqrt(nrun_r / (nrun_r - 1.0d0)) * sqrt(sd / nrun_r - ave ** 2)
            sd = 2.0d0 * sd / sqrt(nrun_r)                      ! 95% error
          end if

          if (igroup == 1) then
            write(6, *)
            if (ispec == 0) then
              if (option%large_energy_check) then
                if (fe%nrun == 1) then
                  write(6, "(A)") " group  inft  solvation free energy     difference"
                else
                  write(6, "(A)") " group  inft  solvation free energy     error          difference"
                end if
              else
                if (fe%nrun == 1) then
                  write(6, "(A)") " group    solvation free energy     difference"
                else
                  write(6, "(A)") " group    solvation free energy     error          difference"
                end if
              end if
            end if
            if (fe%nspecies > 1) then
              if (ispec == 0) then
                write(6, "(A)") "  total solvation free energy"
              else
                write(6, "(A,i2,A)") "  contribution from ", ispec, "-th solvent component"
              end if
            end if
          end if

          if (option%large_energy_check) then
            if (fe%nrun == 1) then
              write(6, "(i4,i7,f17.5,f21.5)") group, large, ave, (ave - ave_ref)
            else
              write(6, "(i4,i7,f17.5,2f18.5)") group, large, ave, sd, (ave - ave_ref)
            end if
          else
            if (fe%nrun == 1) then
              write(6, "(i4,f20.5,f21.5)") group, ave, (ave - ave_ref)
            else
              write(6, "(i4,f20.5,2f18.5)") group, ave, sd, (ave - ave_ref)
            end if
          end if

          if (ispec == 0 .and. large == 0 .and. &
              group >= option%mesh_error_group_min .and. &
              group <= option%mesh_error_group_max) mesh_diff(group) = abs(ave - ave_ref)
        end do
      end do

      ! free energy of each block
      !
      if (fe%nrun > 1) then
        write(6, *)
        write(6, *)
        do ispec = 0, fe%nspecies
          if (fe%nspecies == 1 .and. ispec /= 0) cycle
          do igroup = 1, fe%ngroup
            group = fe%group_size(igroup)
            large = fe%large_percent(igroup)
            show(1:fe%nrun) = fe%free_energy(ispec, igroup, 1:fe%nrun)

            if (igroup == 1) then
              if (option%large_energy_check) then
                if (fe%nspecies == 1) then
                  write(6, "(A)") " group  inft   Estimated free energy (kcal/mol)"
                else if (ispec == 0) then
                  write(6, "(A)") " group  inft   Estimated free energy: total (kcal/mol)"
                else
                  write(6, *)
                  write(6, "(A,i2,A)") " group  inft   Estimated free energy:", ispec, &
                    "-th solvent contribution (kcal/mol)"
                end if
              else
                if (fe%nspecies == 1) then
                  write(6, "(A)") " group   Estimated free energy (kcal/mol)"
                else if (ispec == 0) then
                  write(6, "(A)") " group   Estimated free energy: total (kcal/mol)"
                else
                  write(6, *)
                  write(6, "(A,i2,A)") " group   Estimated free energy:", ispec, &
                    "-th solvent contribution (kcal/mol)"
                end if
              end if
            end if

            nrow = (fe%nrun - 1) / 5
            if (option%large_energy_check) then
              if (nrow == 0) then
                write(6, "(i4,i7,5f13.4)") group, large, show(1:fe%nrun)
              else
                write(6, "(i4,i7,5f13.4)") group, large, show(1:5)
                do irow = 1, nrow - 1
                  write(6, "('           ',5f13.4)") (show(5 * irow + i), i = 1, 5)
                end do
                if (5 * nrow < fe%nrun) &
                  write(6, "('           ',5f13.4)") (show(i), i = 5 * nrow + 1, fe%nrun)
              end if
            else
              if (nrow == 0) then
                write(6, "(i4,'  ',5f13.4)") group, show(1:fe%nrun)
              else
                write(6, "(i4,'  ',5f13.4)") group, show(1:5)
                do irow = 1, nrow - 1
                  write(6, "('      ',5f13.4)") (show(5 * irow + i), i = 1, 5)
                end do
                if (5 * nrow < fe%nrun) &
                  write(6, "('      ',5f13.4)") (show(i), i = 5 * nrow + 1, fe%nrun)
              end if
            end if
          end do
        end do
      end if

      block(0:fe%nspecies, 1:fe%nrun) = fe%free_energy(0:fe%nspecies, igroup_ref, 1:fe%nrun)
      write(6, *)
      write(6, *)
      write(6, "(A)") " cumulative average & 95% error for solvation free energy"
      call write_cumulative_average(fe, block, stat_error)

      deallocate(block, show)

    end subroutine write_merge

!-----------------------------------------------------------------------
    subroutine write_cumulative_average(fe, block, stat_error)
!-----------------------------------------------------------------------
      implicit none

      type(s_fe_data),   intent(in)  :: fe
      real(8),           intent(in)  :: block(0:, :)
      real(8), optional, intent(out) :: stat_error

      integer              :: irun, ispec
      real(8)              :: ave, var, val, nrun_r
      real(8), allocatable :: run_sum(:), run_sum2(:), out(:)


      allocate(run_sum(0:fe%nspecies), run_sum2(0:fe%nspecies))
      allocate(out(2 * fe%nspecies + 2))
      run_sum(:)  = 0.0d0
      run_sum2(:) = 0.0d0
      out(:)      = 0.0d0

      if (fe%nspecies >= 2) then
        write(6, "(A)", advance='no') &
          "              total             1st component         2nd component"
        if (fe%nspecies >= 3) write(6, "(A)", advance='no') "         3rd component"
        do ispec = 4, fe%nspecies
          select case (ispec / 10)
          case (0)
            write(6, "(A,i1,A)", advance='no') "         ", ispec, "th component"
          case (1)
            write(6, "(A,i2,A)", advance='no') "        ", ispec, "th component"
          case default
            write(6, "(A,i4,A)", advance='no') "        ", ispec, "th component"
          end select
        end do
        write(6, '(A)') ""
      end if

      do irun = 1, fe%nrun
        nrun_r = dble(irun)
        do ispec = 0, fe%nspecies
          val = block(ispec, irun)
          run_sum (ispec) = run_sum (ispec) + val
          run_sum2(ispec) = run_sum2(ispec) + val ** 2
          ave = run_sum(ispec) / nrun_r
          out(2 * ispec + 1) = ave
          if (irun > 1) then
            var = run_sum2(ispec) / nrun_r - ave ** 2
            if (var <= 0.0d0) then
              out(2 * ispec + 2) = 0.0d0
            else
              out(2 * ispec + 2) = (2.0d0 / sqrt(nrun_r)) &
                                 * sqrt(nrun_r / (nrun_r - 1.0d0)) * sqrt(var)
            end if
          end if
        end do

        if (irun == 1) then
          do ispec = 0, fe%nspecies
            out(ispec + 1) = out(2 * ispec + 1)
          end do
          if (fe%nspecies == 1) then
            write(6, "(i3,f11.4)") irun, out(1)
          else
            write(6, "(i3,f11.4,9999f22.4)") irun, out(1), out(2:fe%nspecies + 1)
          end if
        else
          if (fe%nspecies == 1) then
            write(6, "(i3,2f11.4)") irun, out(1:2)
          else
            write(6, "(i3,9999f11.4)") irun, out(1:2 * fe%nspecies + 2)
          end if
          if (present(stat_error) .and. irun == fe%nrun) stat_error = out(2)
        end if
      end do

      if (present(stat_error) .and. fe%nrun == 1) stat_error = 0.0d0

      deallocate(run_sum, run_sum2, out)

    end subroutine write_cumulative_average

!-----------------------------------------------------------------------
    subroutine write_cumulative(input, fe, mesh)
!-----------------------------------------------------------------------
!     cumulative integral of the free energy along the energy coordinate
!     (cumsfe in ERmod)
!-----------------------------------------------------------------------
      implicit none

      type(s_fe_input), intent(in)    :: input
      type(s_fe_data),  intent(inout) :: fe
      type(s_fe_mesh),  intent(in)    :: mesh

      character(len=MaxChar) :: fname
      integer                :: io, ibin, irun, ispec, nper
      logical                :: same_coord
      real(8), allocatable   :: val(:)


      do ibin = 1, mesh%nbin
        fe%cumulative(ibin, 0) = sum(fe%cumulative(ibin, 1:fe%nrun)) / dble(fe%nrun)
      end do

      nper = mesh%nbin / fe%nspecies
      same_coord = all(mesh%nbin_spec(1:fe%nspecies) == nper)
      if (same_coord) then
        do ibin = 1, nper
          do ispec = 2, fe%nspecies
            if (mesh%coord(ibin + (ispec - 1) * nper) /= mesh%coord(ibin)) &
              same_coord = .false.
          end do
        end do
      end if

      allocate(val(fe%nspecies))
      do irun = 0, fe%nrun
        if (fe%nrun == 1 .and. irun /= 0) cycle
        if (irun == 0) then
          fname = input%cumulative_file
        else
          write(fname,'(a,i2.2)') trim(input%cumulative_file), irun
        end if
        call open_file(fname, io)
        if (fe%nspecies == 1) then
          do ibin = 1, mesh%nbin
            write(io, '(g15.5, f12.5)') mesh%coord(ibin), fe%cumulative(ibin, irun)
          end do
        else if (same_coord) then
          do ibin = 1, nper
            do ispec = 1, fe%nspecies
              val(ispec) = fe%cumulative(ibin + (ispec - 1) * nper, irun)
            end do
            write(io, '(g15.5, 999f12.5)') mesh%coord(ibin), sum(val), val(:)
          end do
        else
          do ibin = 1, mesh%nbin
            write(io, '(g15.5, i5, f12.5)') mesh%coord(ibin), mesh%spec(ibin), &
                                            fe%cumulative(ibin, irun)
          end do
        end if
        close(io)
      end do
      deallocate(val)

    end subroutine write_cumulative
!-----------------------------------------------------------------------
