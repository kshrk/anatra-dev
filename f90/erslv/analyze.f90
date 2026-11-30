!=======================================================================
module mod_analyze
!=======================================================================
!
!  Solvation free energy from the energy distribution functions
!  (port of the 'merge' mode of slvfe in ERmod 1.0.4)
!
!=======================================================================
  use mod_util
  use mod_const
  use mod_ctrl
  implicit none

  ! constants
  !
  real(8), parameter :: GasConstant = 8.314510d-3     ! kJ/mol/K (as ERmod)
  real(8), parameter :: CalPerJoule = 4.184d0
  integer, parameter :: FileMax     = 99
  integer, parameter :: LineMax     = 500000
  integer, parameter :: NgroupDefaultLarge = 11       ! large_energy_check
  integer, parameter :: NgroupDefault      = 5

  ! structures
  !
  ! energy distributions read from files (fine mesh) and results
  !
  type :: s_fe_data
    integer              :: nspecies   = 0    ! numslv
    integer              :: nbin_raw   = 0    ! ermax
    integer              :: nsoln_file = 0    ! maxsln
    integer              :: nrefs_file = 0    ! maxref
    integer              :: nrun       = 0    ! numrun (= ndiv)
    integer              :: ngroup     = 0    ! prmmax
    logical              :: soln_is_tt = .false.
    logical              :: refs_is_tt = .false.
    real(8)              :: kT          = 0.0d0
    real(8)              :: self_energy = 0.0d0  ! slfeng

    integer, allocatable :: nbin_spec(:)        ! rduvmax
    integer, allocatable :: ncore_spec(:)       ! rduvcore
    integer, allocatable :: spec_raw(:)         ! rdspec
    real(8), allocatable :: coord_raw(:)        ! rdcrd
    real(8), allocatable :: dist_soln_raw(:)    ! rddst
    real(8), allocatable :: dist_refs_raw(:)    ! rddns
    real(8), allocatable :: corr_soln_raw(:, :) ! rdslc
    real(8), allocatable :: corr_refs_raw(:, :) ! rdcor
    real(8), allocatable :: nmol(:)             ! nummol

    integer, allocatable :: group_size(:)       ! svgrp
    integer, allocatable :: large_percent(:)    ! svinf
    real(8), allocatable :: weight_soln(:)      ! wgtsln
    real(8), allocatable :: weight_refs(:)      ! wgtref
    real(8), allocatable :: ave_energy(:)       ! aveuv
    real(8), allocatable :: ave_energy_file(:, :)   ! uvene
    real(8), allocatable :: ave_energy_block(:, :)  ! blockuv
    real(8), allocatable :: free_energy(:, :, :)    ! chmpt
    real(8), allocatable :: cumulative(:, :)        ! cumsfe
  end type s_fe_data

  ! distributions on the coarse-grained mesh (one group setting)
  !
  type :: s_fe_mesh
    integer              :: nbin = 0              ! gemax
    integer, allocatable :: nbin_spec(:)          ! uvmax
    integer, allocatable :: bin_map(:)            ! idrduv
    integer, allocatable :: spec(:)               ! uvspec
    real(8), allocatable :: coord(:)              ! uvcrd
    real(8), allocatable :: dist_soln(:)          ! edist
    real(8), allocatable :: dist_refs(:)          ! edens
    real(8), allocatable :: corr_soln(:, :)       ! edscr
    real(8), allocatable :: corr_refs(:, :)       ! ecorr
    real(8), allocatable :: pmf_soln(:)           ! slncv
    real(8), allocatable :: pmf_refs(:)           ! inscv
    real(8), allocatable :: pmf_soln_corr(:)      ! sdrcv
    real(8), allocatable :: zero_soln(:)          ! zrsln
    real(8), allocatable :: zero_refs(:)          ! zrref
    real(8), allocatable :: zero_soln_corr(:)     ! zrsdr
  end type s_fe_mesh

  ! subroutines
  !
  public  :: analyze
  private :: setup_files
  private :: setup_data
  private :: read_data

  contains

!-----------------------------------------------------------------------
    subroutine analyze(input, option)
!-----------------------------------------------------------------------
      implicit none

      type(s_fe_input), intent(in)    :: input
      type(s_option),   intent(inout) :: option

      type(s_fe_data) :: fe
      integer         :: irun, igroup


      call setup_files(input, option, fe)
      call setup_data (input, option, fe)

      do irun = 1, fe%nrun
        call read_data(input, option, irun, fe)
        do igroup = 1, fe%ngroup
          call calc_free_energy(input, option, igroup, irun, fe)
        end do
      end do

      call write_result(option, fe)

    end subroutine analyze

!-----------------------------------------------------------------------
    subroutine setup_files(input, option, fe)
!-----------------------------------------------------------------------
!     number of files and divisions (init_sysvars in ERmod)
!-----------------------------------------------------------------------
      implicit none

      type(s_fe_input), intent(in)    :: input
      type(s_option),   intent(inout) :: option
      type(s_fe_data),  intent(inout) :: fe

      integer :: nsoln_found, nrefs_found, i


      call count_files(input%soln_dir, input%soln_dist_prefix, fe%soln_is_tt, &
                       nsoln_found)
      call count_files(input%refs_dir, input%refs_dist_prefix, fe%refs_is_tt, &
                       nrefs_found)

      if (option%nsoln <= 0 .or. option%nsoln > nsoln_found) &
        option%nsoln = nsoln_found
      if (option%nrefs <= 0 .or. option%nrefs > nrefs_found) &
        option%nrefs = nrefs_found

      if (option%ndiv <= 0 .or. option%ndiv >= option%nsoln) &
        option%ndiv = option%nsoln
      if (mod(option%nsoln, option%ndiv) /= 0) then
        ! the larger and closest divisor
        do i = option%ndiv + 1, option%nsoln
          if (mod(option%nsoln, i) == 0) exit
        end do
        option%ndiv = i
      end if

      if (.not. option%merge_refs) then
        if (option%ndiv > option%nrefs) then
          write(iw,'("Setup_Files> Error.")')
          write(iw,'("With merge_refs = .false., ndiv should not be ", &
                     &"larger than nrefs.")')
          stop
        end if
        if (mod(option%nrefs, option%ndiv) /= 0) then
          write(6, "(A,i2,A,i2,A)") " Note: only ",                        &
            option%ndiv * (option%nrefs / option%ndiv), " files out of ",  &
            option%nrefs, " engref and corref files prepared"
          option%nrefs = option%ndiv * (option%nrefs / option%ndiv)
        end if
      end if

      if (option%ngroup <= 0) then
        if (option%large_energy_check) then
          option%ngroup = NgroupDefaultLarge
        else
          option%ngroup = NgroupDefault
        end if
      end if

      if (option%group_pick < option%mesh_error_group_min .or. &
          option%group_pick > option%mesh_error_group_max .or. &
          option%group_pick > option%ngroup) then
        write(iw,'("Setup_Files> Error.")')
        write(iw,'("group_pick should be within mesh_error_group_min/max ", &
                   &"and not larger than ngroup.")')
        stop
      end if

      fe%nsoln_file = option%nsoln
      fe%nrefs_file = option%nrefs
      fe%nrun       = option%ndiv
      fe%ngroup     = option%ngroup

    end subroutine setup_files

!-----------------------------------------------------------------------
    subroutine count_files(dir, prefix, is_tt, nfile)
!-----------------------------------------------------------------------
!     prefix.tt, or prefix.01, prefix.02, ... (check_tt_or_numeric_files)
!-----------------------------------------------------------------------
      implicit none

      character(*), intent(in)  :: dir
      character(*), intent(in)  :: prefix
      logical,      intent(out) :: is_tt
      integer,      intent(out) :: nfile

      integer :: ifile
      logical :: exist


      inquire(file = file_path(dir, prefix, 1, .true.), exist = exist)
      if (exist) then
        do ifile = 1, FileMax
          inquire(file = file_path(dir, prefix, ifile, .false.), exist = exist)
          if (exist) then
            write(iw,'("Count_Files> Error.")')
            write(iw,'(a,".tt is not supposed to coexist with ",a,".01, ...")') &
              trim(prefix), trim(prefix)
            stop
          end if
        end do
        is_tt = .true.
        nfile = 1
        return
      end if

      is_tt = .false.
      nfile = 0
      do ifile = 1, FileMax
        inquire(file = file_path(dir, prefix, ifile, .false.), exist = exist)
        if (.not. exist) exit
        nfile = ifile
      end do

      if (nfile == 0) then
        write(iw,'("Count_Files> Error.")')
        write(iw,'("Neither ",a,".01 nor ",a,".tt exists in ",a)') &
          trim(prefix), trim(prefix), trim(dir)
        stop
      end if

    end subroutine count_files

!-----------------------------------------------------------------------
    function file_path(dir, prefix, ifile, is_tt) result(fname)
!-----------------------------------------------------------------------
      implicit none

      character(*), intent(in) :: dir
      character(*), intent(in) :: prefix
      integer,      intent(in) :: ifile
      logical,      intent(in) :: is_tt
      character(len=MaxChar)   :: fname


      if (is_tt) then
        fname = trim(dir) // '/' // trim(prefix) // '.tt'
      else
        write(fname,'(a,"/",a,".",i2.2)') trim(dir), trim(prefix), ifile
      end if

    end function file_path

!-----------------------------------------------------------------------
    subroutine setup_data(input, option, fe)
!-----------------------------------------------------------------------
!     mesh structure, group settings, weights, average energies and the
!     self energy (defcond in ERmod)
!-----------------------------------------------------------------------
      implicit none

      type(s_fe_input), intent(in)    :: input
      type(s_option),   intent(inout) :: option
      type(s_fe_data),  intent(inout) :: fe

      character(len=MaxChar) :: fname, line
      integer                :: io, ibin, ispec, ispec_prev, ifile, igroup
      integer                :: idum, ierr
      real(8)                :: left, coord, coord_prev, diff, diff_prev, val
      logical                :: exist


      ! number of bins and species from the first engsln file
      !
      fname = file_path(input%soln_dir, input%soln_dist_prefix, 1, fe%soln_is_tt)
      call open_file(fname, io, stat = 'old')
      read(io, *)
      fe%nbin_raw = 0
      fe%nspecies = 0
      ispec_prev  = 0
      do ibin = 1, LineMax
        read(io, *, end = 100) left, coord, ispec
        if (ispec /= ispec_prev) then
          fe%nspecies = fe%nspecies + 1
          ispec_prev  = ispec
        end if
        fe%nbin_raw = fe%nbin_raw + 1
      end do
100   close(io)

      allocate(fe%nmol      (fe%nspecies))
      allocate(fe%nbin_spec (fe%nspecies), fe%ncore_spec(fe%nspecies))
      allocate(fe%coord_raw (fe%nbin_raw), fe%spec_raw(fe%nbin_raw))
      allocate(fe%dist_soln_raw(fe%nbin_raw), fe%dist_refs_raw(fe%nbin_raw))
      allocate(fe%corr_refs_raw(fe%nbin_raw, fe%nbin_raw))
      if (option%use_soln_corr) &
        allocate(fe%corr_soln_raw(fe%nbin_raw, fe%nbin_raw))
      allocate(fe%free_energy(0:fe%nspecies, fe%ngroup, fe%nrun))
      allocate(fe%ave_energy (fe%nspecies))
      allocate(fe%group_size (fe%ngroup), fe%large_percent(fe%ngroup))
      allocate(fe%weight_soln(fe%nsoln_file), fe%weight_refs(fe%nrefs_file))
      if (option%use_ave_energy) then
        allocate(fe%ave_energy_file (fe%nspecies, fe%nsoln_file))
        allocate(fe%ave_energy_block(0:fe%nspecies, fe%nrun))
      end if

      ! number of bins per species and core (logarithmic) bins
      !
      call open_file(fname, io, stat = 'old')
      read(io, *)
      ispec_prev = 0
      coord_prev = 0.0d0
      diff_prev  = 0.0d0
      do ibin = 1, fe%nbin_raw
        read(io, *) left, coord, ispec, val
        if (ispec /= ispec_prev) then
          fe%nbin_spec (ispec) = 1
          fe%ncore_spec(ispec) = 0
          ispec_prev = ispec
        else
          fe%nbin_spec(ispec) = fe%nbin_spec(ispec) + 1
          diff = coord - coord_prev
          if (fe%nbin_spec(ispec) > 2) then
            if (abs(diff - diff_prev) < option%tiny) then
              fe%ncore_spec(ispec) = 0                         ! linear mesh
            else
              fe%ncore_spec(ispec) = fe%ncore_spec(ispec) + 1  ! logarithmic
            end if
          end if
          diff_prev = diff
        end if
        coord_prev = coord
      end do
      close(io)

      if (sum(fe%nbin_spec) /= fe%nbin_raw) then
        write(iw,'("Setup_Data> Error. The file format is incorrect.")')
        stop
      end if
      if (fe%nbin_raw > option%nbin_max) then
        write(iw,'("Setup_Data> Error. The number of energy bins is too large.")')
        stop
      end if

      ! group settings (number of bins merged, large-energy meshes in %)
      !
      do igroup = 1, fe%ngroup
        if (option%large_energy_check) then
          select case (igroup)
          case (1)
            fe%group_size(igroup) = 1;  fe%large_percent(igroup) = 0
          case (2)
            fe%group_size(igroup) = 1;  fe%large_percent(igroup) = 60
          case (3)
            fe%group_size(igroup) = 1;  fe%large_percent(igroup) = 80
          case (4)
            fe%group_size(igroup) = 1;  fe%large_percent(igroup) = 100
          case (5)
            fe%group_size(igroup) = 2;  fe%large_percent(igroup) = 0
          case (6)
            fe%group_size(igroup) = 3;  fe%large_percent(igroup) = 0
          case (7)
            fe%group_size(igroup) = 4;  fe%large_percent(igroup) = 0
          case (8)
            fe%group_size(igroup) = 5;  fe%large_percent(igroup) = 0
          case (9)
            fe%group_size(igroup) = 5;  fe%large_percent(igroup) = 60
          case (10)
            fe%group_size(igroup) = 5;  fe%large_percent(igroup) = 80
          case (11)
            fe%group_size(igroup) = 5;  fe%large_percent(igroup) = 100
          case (12)
            fe%group_size(igroup) = 8;  fe%large_percent(igroup) = 0
          case default
            fe%group_size(igroup) = 10 + (igroup - 13) * 5
            fe%large_percent(igroup) = 0
          end select
        else
          fe%large_percent(igroup) = 0
          if (igroup <= 10) then
            fe%group_size(igroup) = igroup
          else
            fe%group_size(igroup) = 10 + (igroup - 10) * 2
          end if
        end if
      end do

      fe%kT = option%temperature * GasConstant / CalPerJoule

      ! average solute-solvent energy in solution
      !
      if (option%use_ave_energy) then
        fname = trim(input%soln_dir) // '/' // trim(input%soln_ave_file)
        inquire(file = fname, exist = exist)
        if (exist) then
          call open_file(fname, io, stat = 'old')
          do ifile = 1, fe%nsoln_file
            read(io, *) idum, fe%ave_energy_file(1:fe%nspecies, ifile)
          end do
          close(io)
        else
          option%use_ave_energy = .false.
          write(6, '(A,A,A)') " Warning: Although use_ave_energy " //      &
            "was set to .true., it is changed into .false. " //           &
            "since the ", trim(fname), " file was not found"
        end if
      end if

      ! weights of the blocks
      !
      fe%weight_soln(:) = 1.0d0
      fe%weight_refs(:) = 1.0d0
      if (option%use_weight_file) then
        fname = trim(input%soln_dir) // '/' // trim(input%soln_weight_file)
        call open_file(fname, io, stat = 'old')
        do ifile = 1, fe%nsoln_file
          read(io, *) idum, fe%weight_soln(ifile)
        end do
        close(io)

        fname = trim(input%refs_dir) // '/' // trim(input%refs_weight_file)
        call open_file(fname, io, stat = 'old')
        do ifile = 1, fe%nrefs_file
          read(io, *) idum, fe%weight_refs(ifile)
        end do
        close(io)
      end if
      fe%weight_soln(:) = fe%weight_soln(:) / sum(fe%weight_soln)
      fe%weight_refs(:) = fe%weight_refs(:) / sum(fe%weight_refs)

      ! self energy of the solute (3rd column of weight_refs)
      !
      if (option%use_self_energy) then
        if (.not. option%use_weight_file) then
          write(iw,'("Setup_Data> Error.")')
          write(iw,'("use_weight_file should be .true. when ", &
                     &"use_self_energy = .true.")')
          stop
        end if

        fe%self_energy = 0.0d0
        fname = trim(input%refs_dir) // '/' // trim(input%refs_weight_file)
        call open_file(fname, io, stat = 'old')
        do ifile = 1, fe%nrefs_file
          read(io, '(a)') line
          read(line, *, iostat = ierr) idum, val, val
          if (ierr /= 0) then
            option%use_self_energy = .false.
            write(6, '(A)') " Warning: Although use_self_energy " //          &
              "was set to .true., it is changed into .false.. Maybe " //      &
              "the MD was done without periodic boundary condition, " //      &
              "with PME employed for the isolated solute, " //                &
              "or with Coulombic interaction in its bare form."
            exit
          end if
          fe%self_energy = fe%self_energy + fe%weight_refs(ifile) * val
        end do
        close(io)
      end if

      if (option%write_cumulative) &
        allocate(fe%cumulative(fe%nbin_raw, 0:fe%nrun))

    end subroutine setup_data

!-----------------------------------------------------------------------
    subroutine read_data(input, option, irun, fe)
!-----------------------------------------------------------------------
!     distributions and correlation matrices of the irun-th block
!     (datread in ERmod)
!-----------------------------------------------------------------------
      implicit none

      type(s_fe_input), intent(in)    :: input
      type(s_option),   intent(in)    :: option
      integer,          intent(in)    :: irun
      type(s_fe_data),  intent(inout) :: fe

      character(len=MaxChar) :: fname
      integer                :: soln_sta, soln_end, refs_sta, refs_end
      integer                :: nfile_run, ifile, ispec
      real(8)                :: nsoln, nrefs
      logical                :: read_refs, is_different


      ! files used in this block
      !
      if (fe%nsoln_file >= fe%nrun) then
        nfile_run = fe%nsoln_file / fe%nrun
        soln_sta  = (irun - 1) * nfile_run + 1
        soln_end  = irun * nfile_run
      else
        soln_sta  = mod(irun - 1, fe%nsoln_file) + 1
        soln_end  = soln_sta
      end if

      if (.not. option%merge_refs) then
        if (fe%nrefs_file >= fe%nrun) then
          nfile_run = fe%nrefs_file / fe%nrun
          refs_sta  = (irun - 1) * nfile_run + 1
          refs_end  = irun * nfile_run
        else
          refs_sta  = mod(irun - 1, fe%nrefs_file) + 1
          refs_end  = refs_sta
        end if
      else
        refs_sta = 1
        refs_end = fe%nrefs_file
      end if

      read_refs = (irun == 1) .or. (.not. option%merge_refs)

      ! solution
      !
      fe%dist_soln_raw(:) = 0.0d0
      if (option%use_soln_corr) fe%corr_soln_raw(:, :) = 0.0d0
      fe%weight_soln(soln_sta:soln_end) = fe%weight_soln(soln_sta:soln_end) &
                                        / sum(fe%weight_soln(soln_sta:soln_end))

      do ifile = soln_sta, soln_end
        fname = file_path(input%soln_dir, input%soln_dist_prefix, ifile, &
                          fe%soln_is_tt)
        call read_distribution(fname, fe, fe%weight_soln(ifile), &
                               fe%dist_soln_raw)
        if (option%use_soln_corr) then
          fname = file_path(input%soln_dir, input%soln_corr_prefix, ifile, &
                            fe%soln_is_tt)
          call read_correlation(fname, fe, fe%weight_soln(ifile), &
                                fe%corr_soln_raw)
        end if
      end do

      ! reference solvent
      !
      if (read_refs) then
        fe%dist_refs_raw(:)    = 0.0d0
        fe%corr_refs_raw(:, :) = 0.0d0
        fe%weight_refs(refs_sta:refs_end) = fe%weight_refs(refs_sta:refs_end) &
                                          / sum(fe%weight_refs(refs_sta:refs_end))

        do ifile = refs_sta, refs_end
          fname = file_path(input%refs_dir, input%refs_dist_prefix, ifile, &
                            fe%refs_is_tt)
          call read_distribution(fname, fe, fe%weight_refs(ifile), &
                                 fe%dist_refs_raw)
          fname = file_path(input%refs_dir, input%refs_corr_prefix, ifile, &
                            fe%refs_is_tt)
          call read_correlation(fname, fe, fe%weight_refs(ifile), &
                                fe%corr_refs_raw)
        end do
      end if

      ! number of solvent molecules (normalization check)
      !
      if (irun == 1) write(6, *)
      do ispec = 1, fe%nspecies
        nsoln = sum(fe%dist_soln_raw, mask = (fe%spec_raw == ispec))
        nrefs = sum(fe%dist_refs_raw, mask = (fe%spec_raw == ispec))
        is_different = abs(nsoln - nrefs) > option%tiny
        if (irun > 1) then
          if (nint(nsoln) /= nint(fe%nmol(ispec))) is_different = .true.
          if (nint(nrefs) /= nint(fe%nmol(ispec))) is_different = .true.
        end if
        if (is_different) then
          write(6, '(A,i4)') '  Incorrect normalization at ', ispec
          stop
        end if
        if (irun == 1) then
          fe%nmol(ispec) = dble(nint(nsoln))
          write(6, '(A,i3,A,i12)') '  Number of the ', ispec, &
            '-th solvent  = ', nint(fe%nmol(ispec))
        end if
      end do
      if (irun == 1) write(6, *)

      ! average energy in this block
      !
      if (option%use_ave_energy) then
        do ispec = 1, fe%nspecies
          fe%ave_energy(ispec) = sum(fe%weight_soln(soln_sta:soln_end) &
                               * fe%ave_energy_file(ispec, soln_sta:soln_end))
        end do
        fe%ave_energy_block(1:fe%nspecies, irun) = fe%ave_energy(1:fe%nspecies)
        fe%ave_energy_block(0, irun) = sum(fe%ave_energy_block(1:fe%nspecies, irun))
        if (option%use_self_energy) &
          fe%ave_energy_block(0, irun) = fe%ave_energy_block(0, irun) &
                                       + fe%self_energy
      end if

    end subroutine read_data

!-----------------------------------------------------------------------
    subroutine read_distribution(fname, fe, weight, dist)
!-----------------------------------------------------------------------
      implicit none

      character(*),    intent(in)    :: fname
      type(s_fe_data), intent(inout) :: fe
      real(8),         intent(in)    :: weight
      real(8),         intent(inout) :: dist(:)

      integer :: io, ibin, ispec, ispec_prev, ispec_count
      real(8) :: left, val


      call open_file(fname, io, stat = 'old')
      read(io, *)
      ispec_prev  = 0
      ispec_count = 0
      do ibin = 1, fe%nbin_raw
        read(io, *) left, fe%coord_raw(ibin), ispec, val
        if (ispec /= ispec_prev) then
          ispec_prev  = ispec
          ispec_count = ispec_count + 1
        end if
        dist(ibin) = dist(ibin) + weight * val
        fe%spec_raw(ibin) = ispec_count
      end do
      close(io)

    end subroutine read_distribution

!-----------------------------------------------------------------------
    subroutine read_correlation(fname, fe, weight, corr)
!-----------------------------------------------------------------------
      implicit none

      character(*),    intent(in)    :: fname
      type(s_fe_data), intent(in)    :: fe
      real(8),         intent(in)    :: weight
      real(8),         intent(inout) :: corr(:, :)

      real(8), allocatable :: corr_tmp(:, :)
      integer              :: io


      allocate(corr_tmp(fe%nbin_raw, fe%nbin_raw))
      call open_file(fname, io, frmt = 'UNFORMATTED', stat = 'old')
      read(io) corr_tmp
      close(io)
      corr(:, :) = corr(:, :) + weight * corr_tmp(:, :)
      deallocate(corr_tmp)

    end subroutine read_correlation

    include 'analyze_functional.f90'
    include 'analyze_output.f90'

end module mod_analyze
!=======================================================================
