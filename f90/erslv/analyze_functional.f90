!-----------------------------------------------------------------------
!
!  Free-energy functional of the energy representation
!  (chmpot, getslncv, getinscv, distnorm and helpers of slvfe in ERmod)
!  included in analyze.f90
!
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
    subroutine calc_free_energy(input, option, igroup, irun, fe)
!-----------------------------------------------------------------------
      implicit none

      type(s_fe_input), intent(in)    :: input
      type(s_option),   intent(inout) :: option
      integer,          intent(in)    :: igroup
      integer,          intent(in)    :: irun
      type(s_fe_data),  intent(inout) :: fe

      type(s_fe_mesh)      :: mesh
      integer              :: group, large, ispec, ibin, jbin, ista, ioff
      integer              :: ncore_merged, nbin_spec, k
      integer, allocatable :: nbin_merged(:)
      real(8)              :: free_energy, uv_energy, local, local_soln
      real(8)              :: local_refs, ratio, weight, zero_soln, zero_refs
      logical              :: is_cumulative


      group = fe%group_size(igroup)
      large = fe%large_percent(igroup)

      ! coarse-grained mesh
      !
      allocate(mesh%bin_map(fe%nbin_raw), mesh%nbin_spec(fe%nspecies))

      mesh%nbin = 0
      do ispec = 1, fe%nspecies
        ncore_merged = fe%ncore_spec(ispec) * large / 100
        nbin_spec    = (fe%nbin_spec(ispec) - ncore_merged) / group
        mesh%nbin_spec(ispec) = nbin_spec
        mesh%nbin = mesh%nbin + nbin_spec

        ista = 1 + sum(fe%nbin_spec(1:ispec - 1))
        ioff = sum(mesh%nbin_spec(1:ispec - 1))
        do ibin = ista, ista + fe%nbin_spec(ispec) - 1
          k = (ibin - ista) / group + 1
          if (k >= nbin_spec) k = nbin_spec
          mesh%bin_map(ibin) = k + ioff
        end do
      end do

      allocate(mesh%coord(mesh%nbin), mesh%spec(mesh%nbin))
      allocate(mesh%dist_soln(mesh%nbin), mesh%dist_refs(mesh%nbin))
      allocate(mesh%corr_refs(mesh%nbin, mesh%nbin))
      if (option%use_soln_corr) allocate(mesh%corr_soln(mesh%nbin, mesh%nbin))
      allocate(mesh%pmf_soln(mesh%nbin), mesh%pmf_refs(mesh%nbin))
      allocate(mesh%zero_soln(fe%nspecies), mesh%zero_refs(fe%nspecies))
      if (option%use_soln_corr) then
        allocate(mesh%pmf_soln_corr(mesh%nbin), mesh%zero_soln_corr(fe%nspecies))
        mesh%pmf_soln_corr(:)  = 0.0d0
        mesh%zero_soln_corr(:) = 0.0d0
      end if

      mesh%coord(:)     = 0.0d0
      mesh%dist_soln(:) = 0.0d0
      mesh%dist_refs(:) = 0.0d0
      mesh%corr_refs    = 0.0d0
      if (option%use_soln_corr) mesh%corr_soln = 0.0d0
      mesh%pmf_soln(:)  = 0.0d0
      mesh%pmf_refs(:)  = 0.0d0
      mesh%zero_soln(:) = 0.0d0
      mesh%zero_refs(:) = 0.0d0

      ! energy coordinate: average in the merged bins, and the last bin of
      ! each species keeps the original value
      !
      allocate(nbin_merged(mesh%nbin))
      nbin_merged(:) = 0
      do ibin = 1, fe%nbin_raw
        k = mesh%bin_map(ibin)
        mesh%coord(k)  = mesh%coord(k) + fe%coord_raw(ibin)
        nbin_merged(k) = nbin_merged(k) + 1
        mesh%spec(k)   = fe%spec_raw(ibin)
      end do
      do k = 1, mesh%nbin
        if (nbin_merged(k) > 0) mesh%coord(k) = mesh%coord(k) / dble(nbin_merged(k))
      end do
      do ispec = 1, fe%nspecies
        mesh%coord(sum(mesh%nbin_spec(1:ispec))) = fe%coord_raw(sum(fe%nbin_spec(1:ispec)))
      end do
      deallocate(nbin_merged)

      ! distributions and correlation matrices on the merged mesh
      !
      do ibin = 1, fe%nbin_raw
        k = mesh%bin_map(ibin)
        mesh%dist_soln(k) = mesh%dist_soln(k) + fe%dist_soln_raw(ibin)
        mesh%dist_refs(k) = mesh%dist_refs(k) + fe%dist_refs_raw(ibin)
      end do
      do ibin = 1, fe%nbin_raw
        do jbin = 1, fe%nbin_raw
          mesh%corr_refs(mesh%bin_map(jbin), mesh%bin_map(ibin))      &
            = mesh%corr_refs(mesh%bin_map(jbin), mesh%bin_map(ibin))  &
            + fe%corr_refs_raw(jbin, ibin)
        end do
      end do
      if (option%use_soln_corr) then
        do ibin = 1, fe%nbin_raw
          do jbin = 1, fe%nbin_raw
            mesh%corr_soln(mesh%bin_map(jbin), mesh%bin_map(ibin))      &
              = mesh%corr_soln(mesh%bin_map(jbin), mesh%bin_map(ibin))  &
              + fe%corr_soln_raw(jbin, ibin)
          end do
        end do
      end if

      if (option%normalize)         call normalize_distribution(option, fe, mesh)
      if (option%show_distribution) call show_distribution(fe, mesh)

      call calc_pmf_soln(option, fe, mesh)
      call calc_pmf_refs(option, fe, mesh)

      if (.not. option%use_ave_energy) then
        do ispec = 1, fe%nspecies
          fe%ave_energy(ispec) = sum(mesh%coord * mesh%dist_soln, &
                                     mask = (mesh%spec == ispec))
        end do
      end if

      is_cumulative = option%write_cumulative .and. &
                      group == option%group_pick .and. large == 0

      zero_soln = option%zero_threshold_soln &
                * minval(fe%dist_soln_raw, mask = (fe%dist_soln_raw > 0.0d0))
      zero_refs = option%zero_threshold_refs &
                * minval(fe%dist_refs_raw, mask = (fe%dist_refs_raw > 0.0d0))

      ! free energy of each species
      !
      do ispec = 1, fe%nspecies
        uv_energy   = 0.0d0
        free_energy = 0.0d0
        do ibin = 1, mesh%nbin
          if (mesh%spec(ibin) /= ispec) cycle

          if (.not. (mesh%dist_soln(ibin) <= zero_soln .and. &
                     mesh%dist_refs(ibin) <= zero_refs)) then

            uv_energy   = uv_energy + mesh%coord(ibin) * mesh%dist_soln(ibin)
            free_energy = free_energy - fe%kT &
                        * (mesh%dist_soln(ibin) - mesh%dist_refs(ibin))

            local = - (mesh%pmf_soln(ibin) + mesh%zero_soln(ispec) + mesh%coord(ibin))
            if (option%use_soln_corr .and. mesh%dist_soln(ibin) > zero_soln &
                .and. mesh%dist_refs(ibin) <= zero_refs) then
              ratio = mesh%dist_refs(ibin) / mesh%dist_soln(ibin)
              local = local * ratio - (mesh%zero_soln(ispec) + mesh%coord(ibin)) &
                    * (1.0d0 - ratio)
            end if
            free_energy = free_energy + local * mesh%dist_soln(ibin)

            local_soln = py_hnc(fe%kT, mesh%pmf_soln(ibin), 1)
            local_refs = py_hnc(fe%kT, mesh%pmf_refs(ibin), 2)
            if (option%use_soln_corr .and. mesh%dist_soln(ibin) > zero_soln &
                .and. mesh%dist_refs(ibin) <= zero_refs) then
              local_soln = py_hnc(fe%kT, mesh%pmf_soln_corr(ibin)            &
                                  + mesh%zero_soln_corr(ispec), 3)
            end if

            weight = functional_weight(mesh%dist_soln(ibin), mesh%dist_refs(ibin))
            free_energy = free_energy + fe%kT                                 &
                        * (weight * local_soln + (1.0d0 - weight) * local_refs) &
                        * (mesh%dist_soln(ibin) - mesh%dist_refs(ibin))
          end if

          if (is_cumulative) fe%cumulative(ibin, irun) = uv_energy + free_energy
        end do
        fe%free_energy(ispec, igroup, irun) = free_energy + fe%ave_energy(ispec)
      end do

      if (is_cumulative .and. irun == fe%nrun) &
        call write_cumulative(input, fe, mesh)

      fe%free_energy(0, igroup, irun) = sum(fe%free_energy(1:fe%nspecies, igroup, irun))
      if (option%use_self_energy) &
        fe%free_energy(0, igroup, irun) = fe%free_energy(0, igroup, irun) &
                                        + fe%self_energy

      if (option%write_zero_shift) then
        write(6,'("  Zero shift for solution             = ", 9999f12.4)') &
          mesh%zero_soln(1:fe%nspecies)
        write(6,'("  Zero shift for reference solvent    = ", 9999f12.4)') &
          mesh%zero_refs(1:fe%nspecies)
        if (option%use_soln_corr) &
          write(6,'("  Zero shift for solution correlation = ", 9999f12.4)') &
            mesh%zero_soln_corr(1:fe%nspecies)
      end if

    end subroutine calc_free_energy

!-----------------------------------------------------------------------
    subroutine calc_pmf_soln(option, fe, mesh)
!-----------------------------------------------------------------------
!     indirect part of the PMF in solution: - kT ln(rho/rho0) - epsilon
!     with extrapolation where the sampling is poor (getslncv)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),  intent(in)    :: option
      type(s_fe_data), intent(in)    :: fe
      type(s_fe_mesh), intent(inout) :: mesh

      integer, parameter   :: OverflowDamp = 10
      integer              :: ibin, jbin, ispec, ilow, ihigh, inear
      integer              :: nmax, count_soln, count_refs
      real(8)              :: min_soln, min_refs, factor, shift, wsum
      real(8)              :: m11, m22, m12, m21, a0, a1
      real(8), allocatable :: work(:)
      logical, allocatable :: is_target(:)


      min_soln = minval(fe%dist_soln_raw, mask = (fe%dist_soln_raw > 0.0d0))
      min_refs = minval(fe%dist_refs_raw, mask = (fe%dist_refs_raw > 0.0d0))

      allocate(is_target(mesh%nbin))
      is_target(:) = .true.
      do ibin = 1, mesh%nbin
        ! sampling counts relative to the smallest nonzero value
        nmax = OverflowDamp * option%extrapolation_threshold_soln
        if (mesh%dist_soln(ibin) / min_soln > dble(nmax)) then
          count_soln = nmax
        else
          count_soln = nint(mesh%dist_soln(ibin) / min_soln)
        end if
        nmax = OverflowDamp * option%extrapolation_threshold_refs
        if (mesh%dist_refs(ibin) / min_refs > dble(nmax)) then
          count_refs = nmax
        else
          count_refs = nint(mesh%dist_refs(ibin) / min_refs)
        end if
        if (count_soln < option%extrapolation_threshold_soln .or. &
            count_refs < option%extrapolation_threshold_refs) is_target(ibin) = .false.
      end do

      do ibin = 1, mesh%nbin
        if (is_target(ibin)) then
          mesh%pmf_soln(ibin) = - fe%kT * log(mesh%dist_soln(ibin)          &
                              / mesh%dist_refs(ibin)) - mesh%coord(ibin)
        end if
      end do

      ! extrapolation for the bins with poor statistics
      !
      do ibin = 1, mesh%nbin
        if (is_target(ibin)) cycle
        if (mesh%dist_soln(ibin) <= 0.0d0) then
          mesh%pmf_soln(ibin) = 0.0d0
          cycle
        end if

        ispec = mesh%spec(ibin)
        ilow  = 1
        ihigh = mesh%nbin
        do jbin = 1, ibin - 1
          if (mesh%spec(jbin) == ispec .and. is_target(jbin) .and. ilow < jbin) &
            ilow = jbin
        end do
        do jbin = mesh%nbin, ibin + 1, -1
          if (mesh%spec(jbin) == ispec .and. is_target(jbin) .and. ihigh > jbin) &
            ihigh = jbin
        end do

        if (option%extrapolation == ExtrapolationSIMPLE) then
          if (abs(ilow - ibin) <  abs(ihigh - ibin)) factor = mesh%pmf_soln(ilow)
          if (abs(ilow - ibin) >  abs(ihigh - ibin)) factor = mesh%pmf_soln(ihigh)
          if (abs(ilow - ibin) == abs(ihigh - ibin)) &
            factor = 0.5d0 * (mesh%pmf_soln(ilow) + mesh%pmf_soln(ihigh))
        else
          if (is_target(ilow) .and. is_target(ihigh)) then
            inear = ihigh
            if (abs(ilow - ibin) < abs(ihigh - ibin)) inear = ilow
          else if (is_target(ilow)) then
            inear = ilow
          else if (is_target(ihigh)) then
            inear = ihigh
          else
            write(6, *) "Extrapolation is not possible at ", mesh%coord(ibin)
            stop
          end if

          ! linear fit weighted around the nearest sampled bin
          allocate(work(mesh%nbin))
          work(:) = 0.0d0
          do jbin = 1, mesh%nbin
            if (mesh%spec(jbin) == ispec .and. is_target(jbin)) then
              shift = mesh%coord(jbin) - mesh%coord(inear)
              if (jbin < ibin) &
                shift = - shift - 2.0d0 * (mesh%coord(inear) - mesh%coord(ibin))
              work(jbin) = exp(- shift / fe%kT)                               &
                         * dist_weight(option, mesh, jbin, 1, 'extsl',        &
                                       option%weight_function)
            end if
          end do
          wsum    = sum(work(:), mask = (work(:) > 0.0d0))
          work(:) = work(:) / wsum
          m11 = sum(work(:) * mesh%coord(:),                 mask = (work(:) > 0.0d0))
          m22 = sum(work(:) * mesh%coord(:) * mesh%coord(:), mask = (work(:) > 0.0d0))
          m12 = sum(work(:) * mesh%pmf_soln(:),              mask = (work(:) > 0.0d0))
          m21 = sum(work(:) * mesh%coord(:) * mesh%pmf_soln(:), &
                    mask = (work(:) > 0.0d0))
          a0 = (m22 * m12 - m11 * m21) / (m22 - m11 ** 2)
          a1 = (m21 - m11 * m12) / (m22 - m11 ** 2)
          factor = a0 + a1 * mesh%coord(ibin)
          deallocate(work)
        end if
        mesh%pmf_soln(ibin) = factor
      end do

      deallocate(is_target)

      ! additive constant
      !
      do ispec = 1, fe%nspecies
        select case (option%zero_shift)
        case (ZeroShiftECZR)
          shift = 0.0d0
        case (ZeroShiftMXCO)
          factor = 1.0d0 / fe%nmol(ispec)
          shift  = factor * pmf_center(option, fe, mesh, ispec, 1, 'slncv', &
                                       option%weight_function, .false.)    &
                 - (1.0d0 - factor)                                         &
                 * pmf_center(option, fe, mesh, ispec, 2, 'uvcrd', WeightSAMPLE, .true.)
        case (ZeroShiftZERO)
          shift = pmf_center(option, fe, mesh, ispec, 1, 'slncv', &
                             option%weight_function, .true.)
        case (ZeroShiftCNTR)
          shift = pmf_center(option, fe, mesh, ispec, 1, 'slncv', &
                             option%weight_function, .false.)
        end select
        where (mesh%spec == ispec) mesh%pmf_soln = mesh%pmf_soln - shift
        mesh%zero_soln(ispec) = shift
      end do

    end subroutine calc_pmf_soln

!-----------------------------------------------------------------------
    subroutine calc_pmf_refs(option, fe, mesh)
!-----------------------------------------------------------------------
!     indirect part of the PMF in the reference solvent from the
!     correlation matrix (getinscv); also in solution if use_soln_corr
!-----------------------------------------------------------------------
      implicit none

      type(s_option),  intent(in)    :: option
      type(s_fe_data), intent(in)    :: fe
      type(s_fe_mesh), intent(inout) :: mesh

      integer              :: isys, ibin, jbin, ispec, k, info, solver
      real(8)              :: shift, factor
      real(8), allocatable :: dist(:), ddiff(:), work(:), zero_uv(:)
      real(8), allocatable :: reg_factor(:), reg_count(:), eigval(:)
      real(8), allocatable :: cov(:, :), cov_inv(:, :), result(:)


      do isys = 1, 2     ! 1: solution   2: reference solvent
        if (isys == 1 .and. .not. option%use_soln_corr) cycle

        solver = option%solver
        allocate(dist(mesh%nbin), ddiff(mesh%nbin), work(mesh%nbin))
        allocate(result(mesh%nbin), zero_uv(fe%nspecies))
        allocate(cov(mesh%nbin, mesh%nbin))

        if (isys == 1) then
          dist(:)   = mesh%dist_soln(:)
          cov(:, :) = mesh%corr_soln(:, :)
        else
          dist(:)   = mesh%dist_refs(:)
          cov(:, :) = mesh%corr_refs(:, :)
        end if

        ! covariance; unit matrix for the part with zero density
        do ibin = 1, mesh%nbin
          do jbin = 1, mesh%nbin
            if (dist(jbin) > 0.0d0 .and. dist(ibin) > 0.0d0) then
              cov(jbin, ibin) = cov(jbin, ibin) - dist(jbin) * dist(ibin)
            else
              if (ibin == jbin) then
                cov(jbin, ibin) = 1.0d0
              else
                cov(jbin, ibin) = 0.0d0
              end if
            end if
          end do
        end do

        ddiff(:) = - fe%kT * (mesh%dist_soln(:) - mesh%dist_refs(:))

        if (solver == SolverGCE .or. solver == SolverREG) then
          allocate(cov_inv(mesh%nbin, mesh%nbin))
          cov_inv(:, :) = cov(:, :)
          work(:) = ddiff(:)
          where (dist(:) <= 0.0d0) work(:) = 0.0d0

          if (solver == SolverGCE) then
            ! zero-energy element removed (grand canonical ensemble)
            do ispec = 1, fe%nspecies
              k = zero_energy_bin(option, mesh, ispec, isys)
              cov_inv(k, :) = 0.0d0
              cov_inv(:, k) = 0.0d0
              cov_inv(k, k) = 1.0d0
              work(k) = 0.0d0
            end do
          else
            ! regularization with the null vectors of each species
            allocate(reg_factor(fe%nspecies), reg_count(fe%nspecies))
            reg_factor(:) = 0.0d0
            reg_count(:)  = 0.0d0
            do ibin = 1, mesh%nbin
              if (dist(ibin) > 0.0d0) then
                ispec = mesh%spec(ibin)
                reg_factor(ispec) = reg_factor(ispec) + cov(ibin, ibin)
                reg_count(ispec)  = reg_count(ispec) + 1.0d0
              end if
            end do
            reg_factor(:) = reg_factor(:) / reg_count(:) / reg_count(:)
            do ibin = 1, mesh%nbin
              if (dist(ibin) <= 0.0d0) cycle
              ispec = mesh%spec(ibin)
              do jbin = 1, mesh%nbin
                if (mesh%spec(jbin) == ispec .and. dist(jbin) > 0.0d0) &
                  cov_inv(jbin, ibin) = cov_inv(jbin, ibin) + reg_factor(ispec)
              end do
            end do
            deallocate(reg_factor, reg_count)
          end if

          call solve_cholesky(mesh%nbin, cov_inv, work, info)
          if (info == 0) then
            result(:) = work(:)
          else if (option%solver_fallback) then
            write(0, *) "Cholesky-based linear solver failed to converge. " // &
                        "Falling back to slower EVD-based solver."
            solver = SolverEVD
          else
            ! solver_fallback = .false. : the vector returned by the Cholesky
            ! solver is used even on failure (reproduces a modified slvfe)
            write(0, *) "Warning: Cholesky-based linear solver failed (info = ", &
                        info, "); the result is used without fallback."
            result(:) = work(:)
          end if
          deallocate(cov_inv)
        end if

        if (solver == SolverEVD) then
          ! pseudoinverse; the first nspecies eigenvalues are skipped
          allocate(eigval(mesh%nbin))
          call solve_eigen(mesh%nbin, cov, eigval, info)
          if (info /= 0) stop "Failed inversion of correlation matrix"
          do ibin = fe%nspecies + 1, mesh%nbin
            factor     = sum(ddiff(:) * cov(:, ibin), mask = (dist(:) > 0.0d0))
            work(ibin) = factor / eigval(ibin)
          end do
          do ibin = 1, mesh%nbin
            result(ibin) = dot_product(cov(ibin, fe%nspecies + 1:mesh%nbin), &
                                       work(fe%nspecies + 1:mesh%nbin))
          end do
          deallocate(eigval)
        end if

        if (isys == 1) then
          mesh%pmf_soln_corr(:) = result(:)
        else
          mesh%pmf_refs(:) = result(:)
        end if

        ! reference value to fix the additive constant
        do ispec = 1, fe%nspecies
          select case (option%zero_shift)
          case (ZeroShiftECZR)
            k = zero_energy_bin(option, mesh, ispec, isys)
            shift = result(k)
          case (ZeroShiftMXCO)
            shift = pmf_center(option, fe, mesh, ispec, isys, 'inscv', &
                               WeightSAMPLE, .true.)
          case default
            shift = 0.0d0
          end select
          zero_uv(ispec) = shift
        end do

        ! solute-solvent potential -> indirect PMF
        do ibin = 1, mesh%nbin
          if (dist(ibin) > 0.0d0) then
            result(ibin) = ddiff(ibin) / dist(ibin) - result(ibin)
          else
            result(ibin) = 0.0d0
          end if
        end do
        if (isys == 1) then
          mesh%pmf_soln_corr(:) = result(:)
        else
          mesh%pmf_refs(:) = result(:)
        end if

        ! additive constant of the indirect PMF
        do ispec = 1, fe%nspecies
          select case (option%zero_shift)
          case (ZeroShiftECZR)
            shift = - zero_uv(ispec)
          case (ZeroShiftMXCO)
            factor = 1.0d0 / fe%nmol(ispec)
            shift  = factor * pmf_center(option, fe, mesh, ispec, isys, 'inscv', &
                                         option%weight_function, .false.)       &
                   - (1.0d0 - factor) * zero_uv(ispec)
          case (ZeroShiftZERO)
            shift = pmf_center(option, fe, mesh, ispec, isys, 'inscv', &
                               option%weight_function, .true.)
          case (ZeroShiftCNTR)
            shift = pmf_center(option, fe, mesh, ispec, isys, 'inscv', &
                               option%weight_function, .false.)
          end select
          if (isys == 1) then
            where (mesh%spec == ispec) mesh%pmf_soln_corr = mesh%pmf_soln_corr - shift
            mesh%zero_soln_corr(ispec) = shift
          else
            where (mesh%spec == ispec) mesh%pmf_refs = mesh%pmf_refs - shift
            mesh%zero_refs(ispec) = shift
          end if
        end do

        deallocate(dist, ddiff, work, result, zero_uv, cov)
      end do

    end subroutine calc_pmf_refs

!-----------------------------------------------------------------------
    subroutine solve_cholesky(n, mat, vec, info)
!-----------------------------------------------------------------------
!     mat * x = vec by Cholesky decomposition (posv_wrap)
!     info /= 0 when the decomposition fails or the residual is large
!-----------------------------------------------------------------------
      implicit none

      integer, intent(in)    :: n
      real(8), intent(inout) :: mat(n, n)
      real(8), intent(inout) :: vec(n)
      integer, intent(out)   :: info

      real(8), parameter   :: ResidualError = 1.0d-6, AbsoluteError = 1.0d6
      real(8), allocatable :: mat0(:, :), vec0(:), residual(:)
      external             :: dposv


      allocate(mat0(n, n), vec0(n), residual(n))
      mat0(:, :) = mat(:, :)
      vec0(:)    = vec(:)

      call dposv('U', n, 1, mat, n, vec, n, info)

      if (info == 0) then
        residual(:) = abs(matmul(mat0(:, :), vec(:)) - vec0(:))
        if (maxval(residual(:))  > ResidualError) info = 1
        if (maxval(abs(vec(:))) > AbsoluteError)  info = 1
      end if

      deallocate(mat0, vec0, residual)

    end subroutine solve_cholesky

!-----------------------------------------------------------------------
    subroutine solve_eigen(n, mat, eigval, info)
!-----------------------------------------------------------------------
!     eigenvalues and eigenvectors (mat is overwritten) (syevr_wrap)
!-----------------------------------------------------------------------
      implicit none

      integer, intent(in)    :: n
      real(8), intent(inout) :: mat(n, n)
      real(8), intent(out)   :: eigval(n)
      integer, intent(out)   :: info

      real(8), allocatable :: z(:, :), work(:)
      integer, allocatable :: iwork(:), isuppz(:)
      real(8)              :: worksize(1), vdum, abstol
      integer              :: lwork, liwork, idum, m
      external             :: dsyevr


      allocate(isuppz(2 * n), z(n, n))
      abstol = 0.0d0
      liwork = 10 * n
      allocate(iwork(liwork))

      lwork = -1
      call dsyevr('V', 'A', 'U', n, mat, n, vdum, vdum, idum, idum, abstol, &
                  m, eigval, z, n, isuppz, worksize, lwork, iwork, liwork, info)
      if (info /= 0) return

      lwork = int(worksize(1))
      allocate(work(lwork))
      call dsyevr('V', 'A', 'U', n, mat, n, vdum, vdum, idum, idum, abstol, &
                  m, eigval, z, n, isuppz, work, lwork, iwork, liwork, info)
      mat(:, :) = z(:, :)

      deallocate(isuppz, z, iwork, work)

    end subroutine solve_eigen

!-----------------------------------------------------------------------
    subroutine normalize_distribution(option, fe, mesh)
!-----------------------------------------------------------------------
!     normalization to the number of molecules, and iterative
!     normalization of the correlation matrix (distnorm)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),  intent(in)    :: option
      type(s_fe_data), intent(in)    :: fe
      type(s_fe_mesh), intent(inout) :: mesh

      integer              :: isys, ibin, jbin, ispec, iter
      real(8)              :: factor, ampl, local, error
      real(8), allocatable :: correc(:), dist(:), cov(:, :)


      allocate(correc(mesh%nbin), dist(mesh%nbin), cov(mesh%nbin, mesh%nbin))

      do isys = 1, 2     ! 1: solution   2: reference solvent
        if (isys == 1) then
          dist(:) = mesh%dist_soln(:)
          if (option%use_soln_corr) cov(:, :) = mesh%corr_soln(:, :)
        else
          dist(:)   = mesh%dist_refs(:)
          cov(:, :) = mesh%corr_refs(:, :)
        end if

        do ispec = 1, fe%nspecies
          factor = sum(dist, mask = (mesh%spec == ispec))
          if (factor > 0.0d0) then
            factor = fe%nmol(ispec) / factor
          else
            factor = 0.0d0
          end if
          where (mesh%spec == ispec) dist = factor * dist
        end do

        if (isys == 2 .or. option%use_soln_corr) then
          error     = option%norm_error + 1.0d0
          iter      = 0
          correc(:) = 1.0d0
          do while (error > option%norm_error .and. &
                    iter <= option%norm_iteration_max)
            do ibin = 1, mesh%nbin
              local = 0.0d0
              do ispec = 1, fe%nspecies
                ampl = sum(correc(:) * cov(:, ibin), mask = (mesh%spec == ispec))
                if (ampl > 0.0d0) local = local + fe%nmol(ispec) / ampl
              end do
              correc(ibin) = local / dble(fe%nspecies) * dist(ibin)
            end do
            do ibin = 1, mesh%nbin
              do jbin = 1, mesh%nbin
                cov(jbin, ibin) = correc(ibin) * correc(jbin) * cov(jbin, ibin)
              end do
            end do
            error = maxval(abs(correc(:) - 1.0d0), mask = (dist(:) > 0.0d0))
            iter  = iter + 1
            if (iter >= option%norm_iteration_max) then
              write(6, *) ' The optimization of the correlation matrix'
              write(6, *) '  did not converge with an error of ', error
              stop
            end if
          end do
        end if

        if (isys == 1) then
          mesh%dist_soln(:) = dist(:)
          if (option%use_soln_corr) mesh%corr_soln(:, :) = cov(:, :)
        else
          mesh%dist_refs(:)    = dist(:)
          mesh%corr_refs(:, :) = cov(:, :)
        end if
      end do

      deallocate(correc, dist, cov)

    end subroutine normalize_distribution

!-----------------------------------------------------------------------
    subroutine show_distribution(fe, mesh)
!-----------------------------------------------------------------------
      implicit none

      type(s_fe_data), intent(in) :: fe
      type(s_fe_mesh), intent(in) :: mesh

      integer              :: isys, ispec, ibin, ista, iend, nonzero
      integer, allocatable :: ilist(:)
      real(8), allocatable :: dist(:)
      real(8)              :: ratio, total


      allocate(ilist(mesh%nbin), dist(mesh%nbin))
      do ibin = 1, mesh%nbin
        ilist(ibin) = ibin
      end do

      write(6, *)
      do ispec = 1, fe%nspecies
        do isys = 1, 2
          if (isys == 1) then
            dist(:) = mesh%dist_soln(:)
            if (fe%nspecies == 1) then
              write(6, "(A)") " SOLUTION"
            else
              write(6, "(A,i4,A)") " SOLUTION for", ispec, "-th species"
            end if
          else
            dist(:) = mesh%dist_refs(:)
            if (fe%nspecies == 1) then
              write(6, "(A)") " INSERTION"
            else
              write(6, "(A,i4,A)") " INSERTION for", ispec, "-th species"
            end if
          end if
          ista = minval(ilist, mask = (mesh%spec == ispec .and. dist > 0.0d0))
          iend = maxval(ilist, mask = (mesh%spec == ispec .and. dist > 0.0d0))
          nonzero = count(dist(ista:iend) > 0.0d0)
          ratio   = dble(nonzero) / dble(iend - ista + 1)
          total   = sum(dist(ista:iend), mask = (dist(ista:iend) > 0.0d0))
          do ibin = ista, iend
            if (isys == 2 .and. dist(ibin) <= 0.0d0) &
              write(6, "(A,i5,A,g14.6)") "     No sampling at ", ibin, &
                " with energy ", mesh%coord(ibin)
          end do
          if (isys == 1) then
            write(6, "(A,g12.4)") "     Nonzero component ratio in solution  = ", ratio
          else
            write(6, "(A,g12.4)") "     Nonzero component ratio at insertion = ", ratio
          end if
          write(6, "(A,g12.4)") "          Number of interacting molecules = ", total
          if (isys == 1) then
            write(6, "(A,g15.7)") "     Minimum energy in solution   =", mesh%coord(ista)
            write(6, "(A,g15.7)") "     Maximum energy in solution   =", mesh%coord(iend)
          else
            write(6, "(A,g15.7)") "     Minimum energy at insertion  =", mesh%coord(ista)
            write(6, "(A,g15.7)") "     Maximum energy at insertion  =", mesh%coord(iend)
          end if
        end do
      end do

      deallocate(ilist, dist)

    end subroutine show_distribution

!-----------------------------------------------------------------------
    function pmf_center(option, fe, mesh, ispec, isys, func_type, &
                        weight_type, energy_weight) result(center)
!-----------------------------------------------------------------------
!     weighted average of a function over the energy coordinate (cvfcen)
!       func_type : 'slncv' (pmf_soln), 'inscv' (pmf_refs / pmf_soln_corr),
!                   'uvcrd' (energy coordinate)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),  intent(in) :: option
      type(s_fe_data), intent(in) :: fe
      type(s_fe_mesh), intent(in) :: mesh
      integer,         intent(in) :: ispec
      integer,         intent(in) :: isys
      character(*),    intent(in) :: func_type
      integer,         intent(in) :: weight_type
      logical,         intent(in) :: energy_weight
      real(8)                     :: center

      real(8), allocatable :: weight(:)
      real(8)              :: val
      integer              :: ibin


      allocate(weight(mesh%nbin))
      call get_weight(option, fe, mesh, ispec, isys, func_type, weight_type, &
                      energy_weight, weight)

      center = 0.0d0
      do ibin = 1, mesh%nbin
        if (mesh%spec(ibin) /= ispec) cycle
        select case (func_type)
        case ('slncv')
          if (isys == 2) stop ' Bug in the program'
          val = mesh%pmf_soln(ibin)
        case ('inscv')
          if (isys == 1) then
            val = mesh%pmf_soln_corr(ibin)
          else
            val = mesh%pmf_refs(ibin)
          end if
        case default
          val = mesh%coord(ibin)
        end select
        center = center + val * weight(ibin)
      end do

      deallocate(weight)

    end function pmf_center

!-----------------------------------------------------------------------
    subroutine get_weight(option, fe, mesh, ispec, isys, func_type, &
                          weight_type, energy_weight, weight)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),  intent(in)  :: option
      type(s_fe_data), intent(in)  :: fe
      type(s_fe_mesh), intent(in)  :: mesh
      integer,         intent(in)  :: ispec
      integer,         intent(in)  :: isys
      character(*),    intent(in)  :: func_type
      integer,         intent(in)  :: weight_type
      logical,         intent(in)  :: energy_weight
      real(8),         intent(out) :: weight(:)

      integer :: ibin
      real(8) :: min_energy, total


      weight(:) = 0.0d0
      do ibin = 1, mesh%nbin
        if (mesh%spec(ibin) == ispec) &
          weight(ibin) = dist_weight(option, mesh, ibin, isys, func_type, &
                                     weight_type)
      end do

      if (energy_weight) then
        min_energy = minval(abs(mesh%coord(:)), &
                            mask = (mesh%spec == ispec .and. weight > 0.0d0))
        do ibin = 1, mesh%nbin
          if (mesh%spec(ibin) == ispec) &
            weight(ibin) = exp(- fe%nmol(ispec)                              &
                               * (abs(mesh%coord(ibin)) - min_energy) / fe%kT) &
                         * weight(ibin)
        end do
      end if

      total = sum(weight, mask = (mesh%spec == ispec))
      if (total > 0.0d0) then
        weight(:) = weight(:) / total
      else
        write(6, *) ' Zero weight at ', ispec
        stop
      end if

    end subroutine get_weight

!-----------------------------------------------------------------------
    function dist_weight(option, mesh, ibin, isys, func_type, weight_type) &
      result(weight)
!-----------------------------------------------------------------------
!     weight from the solution and reference distributions (wgtdst)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),  intent(in) :: option
      type(s_fe_mesh), intent(in) :: mesh
      integer,         intent(in) :: ibin
      integer,         intent(in) :: isys
      character(*),    intent(in) :: func_type
      integer,         intent(in) :: weight_type
      real(8)                     :: weight

      real(8) :: fsoln, frefs, factor
      integer :: source   ! 1: from both distributions, 2: reference only


      fsoln = mesh%dist_soln(ibin)
      frefs = mesh%dist_refs(ibin)

      source = 1
      if (isys == 2) then
        if (func_type == 'slncv' .or. func_type == 'extsl') source = 9
        if (weight_type == WeightSAMPLE) source = 2
        if (option%weight_to_sample)     source = 2
      end if
      if (source /= 1 .and. source /= 2) stop ' Bug in the program'

      if (source == 2) then
        weight = frefs
      else
        weight = 0.0d0
        select case (weight_type)
        case (WeightSAMPLE)
          weight = fsoln
        case (WeightGEOMETRIC)
          factor = fsoln * frefs
          if (factor > 0.0d0) weight = sqrt(factor)
        case default
          factor = fsoln + frefs
          if (factor > 0.0d0) weight = fsoln * frefs / factor
        end select
      end if

    end function dist_weight

!-----------------------------------------------------------------------
    function zero_energy_bin(option, mesh, ispec, isys) result(kbin)
!-----------------------------------------------------------------------
!     bin at which the solute-solvent energy is zero (zeroec)
!-----------------------------------------------------------------------
      implicit none

      type(s_option),  intent(in) :: option
      type(s_fe_mesh), intent(in) :: mesh
      integer,         intent(in) :: ispec
      integer,         intent(in) :: isys
      integer                     :: kbin

      integer :: ibin
      real(8) :: left, right, dlow, dhigh


      kbin = 0
      do ibin = 1, mesh%nbin - 1
        if (mesh%spec(ibin) /= ispec) cycle
        if (mesh%coord(ibin) <= 0.0d0 .and. mesh%coord(ibin + 1) >= 0.0d0) then
          left  = abs(mesh%coord(ibin))
          right = mesh%coord(ibin + 1)
          if (right > left + option%tiny) then
            kbin = ibin
          else if (right < left - option%tiny) then
            kbin = ibin + 1
          else
            if (isys == 1) then
              dlow  = mesh%dist_soln(ibin)
              dhigh = mesh%dist_soln(ibin + 1)
            else
              dlow  = mesh%dist_refs(ibin)
              dhigh = mesh%dist_refs(ibin + 1)
            end if
            if (dlow >= dhigh) then
              kbin = ibin
            else
              kbin = ibin + 1
            end if
          end if
        end if
      end do

    end function zero_energy_bin

!-----------------------------------------------------------------------
    function functional_weight(fsoln, frefs) result(weight)
!-----------------------------------------------------------------------
!     weight between the solution and reference parts (sfewgt)
!-----------------------------------------------------------------------
      implicit none

      real(8), intent(in) :: fsoln
      real(8), intent(in) :: frefs
      real(8)             :: weight


      if (fsoln >= frefs) then
        weight = 1.0d0
      else
        weight = 1.0d0 - ((fsoln - frefs) / (fsoln + frefs)) ** 2
      end if

    end function functional_weight

!-----------------------------------------------------------------------
    function py_hnc(kT, indirect_pmf, itype) result(val)
!-----------------------------------------------------------------------
!     PY / HNC type integrand (pyhnc)
!       itype = 1: solution, 2: reference solvent, 3: special case
!-----------------------------------------------------------------------
      implicit none

      real(8), intent(in) :: kT
      real(8), intent(in) :: indirect_pmf
      integer, intent(in) :: itype
      real(8)             :: val

      real(8) :: x


      x = indirect_pmf / kT
      select case (itype)
      case (1, 2)
        if (x < 0.0d0) then        ! PY
          if (itype == 1) val = x + x / (exp(- x) - 1.0d0)
          if (itype == 2) val = log(1.0d0 - x) * (1.0d0 / x - 1.0d0)
          val = val + 1.0d0
        else                       ! HNC
          val = x / 2.0d0
        end if
      case (3)
        if (x > 0.0d0) then
          val = 1.0d0 - log(1.0d0 + x) * (1.0d0 / x + 1.0d0)
        else
          val = - x / 2.0d0
        end if
      case default
        stop "Incorrect itype in py_hnc"
      end select

    end function py_hnc
!-----------------------------------------------------------------------
