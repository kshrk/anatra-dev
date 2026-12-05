!-------------------------------------------------------------------------------
!
!  Module   mod_er_mesh
!    Energy coordinate (mesh) used in the energy-representation (ER) method
!
!    The construction of the mesh, the bin search, and the representative
!    value of each bin follow enginit / getiduv / representative_bin_info
!    in engproc.F90 of ERmod 1.0.4, so that the output files are identical
!    to those of ERmod.
!
!    The mesh parameters can be given for each species in a file of the
!    same format as EcdInfo of ERmod (ecprread = 1), specified by fecdinfo:
!      line 1         : comment
!      species 0      : 0  eclbin ecfbin ec0bin finfac ecdmin ecfmns ecdcen eccore
!                       (self energy of the solute; no core region)
!      species i (>0) : i  eclbin ecfbin ec0bin finfac ecdmin ecfmns ecdcen eccore
!                          ecdmax pecore
!    The species not listed in the file use the values in &hist_param.
!
!    (c) Copyright 2026 Osaka Univ. All rights reserved.
!
!-------------------------------------------------------------------------------
module mod_er_mesh

  use mod_util
  use mod_const

  implicit none

  ! constants
  !
  integer, parameter :: MeshRegionMax  = 5      ! linear regions of the mesh
  integer, parameter :: MeshSizeMax    = 10000  ! max. bins for one species
  integer, parameter :: SpeciesSelf    = 0      ! species id of self energy
  real(8), parameter :: EccoreTiny     = 1.0d-30 ! tiny in ERmod

  ! structures
  !
  ! parameters in &hist_param (names are the same as &hist in ERmod)
  !
  type :: s_er_hist
    real(8) :: ecdmin = -20.0d0   ! minimum of solute-solvent energy
    real(8) :: ecfmns = -0.20d0   ! lower edge of the fine linear mesh
    real(8) :: ecdcen =  0.0d0    ! center of the energy coordinate
    real(8) :: eccore = 20.0d0    ! boundary between soft and core regions
    real(8) :: ecdmax =  1.0d11   ! maximum of solute-solvent energy
    real(8) :: eclbin =  5.0d-2   ! linear mesh width
    real(8) :: ecfbin =  2.0d-3   ! fine linear mesh width
    real(8) :: ec0bin =  2.0d-4   ! very fine linear mesh width near ecdcen
    real(8) :: finfac = 10.0d0    ! margin of the low-energy side (x ecfbin)
    integer :: pecore = 200       ! number of bins in the core region
    character(len=MaxChar) :: fecdinfo = ""   ! EcdInfo (parameters per species)
  end type s_er_hist

  ! energy coordinate for all the solvent species
  !
  type :: s_er_mesh
    integer              :: nspecies   = 0   ! number of solvent species
    integer              :: nbin       = 0   ! total number of bins (ermax)
    integer              :: nbin_self  = 0   ! bins for self energy (esmax)
    integer, allocatable :: nbin_spec(:)     ! bins of each species (uvmax)
    integer, allocatable :: nsoft_spec(:)    ! bins in soft region (uvsoft)
    integer, allocatable :: offset_spec(:)   ! first bin of species - 1
    real(8), allocatable :: coord(:)         ! left edge of each bin (uvcrd)
    real(8), allocatable :: coord_self(:)    ! left edge for self energy
  end type s_er_mesh

  ! subroutines
  !
  public  :: read_ctrl_hist
  public  :: setup_er_mesh
  public  :: get_bin_index
  public  :: get_bin_info
  public  :: get_bin_self_center
  private :: build_species_mesh
  private :: read_ecdinfo
  private :: search_bin

  contains

!-------------------------------------------------------------------------------
    subroutine read_ctrl_hist(iunit, hist)
!-------------------------------------------------------------------------------
      implicit none

      integer,         intent(in)  :: iunit
      type(s_er_hist), intent(out) :: hist

      real(8) :: ecdmin, ecfmns, ecdcen, eccore, ecdmax
      real(8) :: eclbin, ecfbin, ec0bin, finfac
      integer :: pecore
      character(len=MaxChar) :: fecdinfo
      integer :: ierr

      namelist /hist_param/ ecdmin, ecfmns, ecdcen, eccore, ecdmax, &
                            eclbin, ecfbin, ec0bin, finfac, pecore, &
                            fecdinfo


      ecdmin = hist%ecdmin
      ecfmns = hist%ecfmns
      ecdcen = hist%ecdcen
      eccore = hist%eccore
      ecdmax = hist%ecdmax
      eclbin = hist%eclbin
      ecfbin = hist%ecfbin
      ec0bin = hist%ec0bin
      finfac = hist%finfac
      pecore = hist%pecore
      fecdinfo = hist%fecdinfo

      rewind iunit
      read(iunit, hist_param, iostat = ierr)
      if (ierr > 0) then
        write(iw,'("Read_Ctrl_Hist> Error.")')
        write(iw,'("hist_param namelist is not correctly written.")')
        stop
      end if

      write(iw,*)
      write(iw,'(">> Hist section parameters")')
      write(iw,'("ecdmin = ", es15.7)') ecdmin
      write(iw,'("ecfmns = ", es15.7)') ecfmns
      write(iw,'("ecdcen = ", es15.7)') ecdcen
      write(iw,'("eccore = ", es15.7)') eccore
      write(iw,'("ecdmax = ", es15.7)') ecdmax
      write(iw,'("eclbin = ", es15.7)') eclbin
      write(iw,'("ecfbin = ", es15.7)') ecfbin
      write(iw,'("ec0bin = ", es15.7)') ec0bin
      write(iw,'("finfac = ", es15.7)') finfac
      write(iw,'("pecore = ", i0)')     pecore
      if (trim(fecdinfo) /= "") &
        write(iw,'("fecdinfo = ", a)')  trim(fecdinfo)

      if (pecore == 1 .or. pecore < 0) then
        write(iw,'("Read_Ctrl_Hist> Error.")')
        write(iw,'("pecore should be 0 or larger than 1.")')
        stop
      end if

      hist%ecdmin = ecdmin
      hist%ecfmns = ecfmns
      hist%ecdcen = ecdcen
      hist%eccore = eccore
      hist%ecdmax = ecdmax
      hist%eclbin = eclbin
      hist%ecfbin = ecfbin
      hist%ec0bin = ec0bin
      hist%finfac = finfac
      hist%pecore = pecore
      hist%fecdinfo = fecdinfo

    end subroutine read_ctrl_hist

!-------------------------------------------------------------------------------
    subroutine setup_er_mesh(hist, nspecies, mesh)
!-------------------------------------------------------------------------------
!     mesh of each species (species 0: self energy of the solute);
!     the parameters in &hist_param are used for all the species unless
!     they are given in fecdinfo (EcdInfo format)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_hist), intent(in)  :: hist
      integer,         intent(in)  :: nspecies
      type(s_er_mesh), intent(out) :: mesh

      type(s_er_hist)      :: hist_spec
      real(8), allocatable :: coord_tmp(:, :)      ! (MeshSizeMax+1, 0:nspecies)
      integer              :: nbin_tmp(0:nspecies), nsoft_tmp(0:nspecies)
      logical              :: is_listed(0:nspecies)
      integer              :: ispec, ibin


      allocate(coord_tmp(MeshSizeMax + 1, 0:nspecies))

      do ispec = 0, nspecies
        hist_spec = hist
        is_listed(ispec) = .false.
        if (trim(hist%fecdinfo) /= "") &
          call read_ecdinfo(hist%fecdinfo, ispec, hist_spec, is_listed(ispec))

        call build_species_mesh(hist_spec, coord_tmp(:, ispec), &
                                nbin_tmp(ispec), nsoft_tmp(ispec))
      end do

      mesh%nspecies  = nspecies
      mesh%nbin      = sum(nbin_tmp(1:nspecies))
      mesh%nbin_self = nsoft_tmp(0)

      allocate(mesh%nbin_spec  (nspecies))
      allocate(mesh%nsoft_spec (nspecies))
      allocate(mesh%offset_spec(nspecies))
      allocate(mesh%coord      (mesh%nbin + 1))
      allocate(mesh%coord_self (mesh%nbin_self))

      do ispec = 1, nspecies
        mesh%nbin_spec  (ispec) = nbin_tmp(ispec)
        mesh%nsoft_spec (ispec) = nsoft_tmp(ispec)
        if (ispec == 1) then
          mesh%offset_spec(ispec) = 0
        else
          mesh%offset_spec(ispec) = mesh%offset_spec(ispec - 1) &
                                  + mesh%nbin_spec(ispec - 1)
        end if
        do ibin = 1, nbin_tmp(ispec)
          mesh%coord(mesh%offset_spec(ispec) + ibin) = coord_tmp(ibin, ispec)
        end do
      end do

      ! guard for the representative value of the last bin
      mesh%coord(mesh%nbin + 1) = mesh%coord(mesh%nbin)

      mesh%coord_self(1:mesh%nbin_self) = coord_tmp(1:mesh%nbin_self, 0)

      write(iw,*)
      write(iw,'("Setup_ER_Mesh> species       bins  soft-region   parameters")')
      do ispec = 0, nspecies
        if (ispec == 0) then
          write(iw,'(15x,"self",3x,i10,a13,3x,a)') nsoft_tmp(0), "-", &
            trim(merge("fecdinfo  ", "hist_param", is_listed(0)))
        else
          write(iw,'(15x,i4,3x,i10,i13,3x,a)') ispec, nbin_tmp(ispec),  &
            nsoft_tmp(ispec),                                          &
            trim(merge("fecdinfo  ", "hist_param", is_listed(ispec)))
        end if
      end do
      write(iw,'("               Total number of bins = ", i0)') mesh%nbin

      deallocate(coord_tmp)

    end subroutine setup_er_mesh

!-------------------------------------------------------------------------------
    subroutine read_ecdinfo(fecdinfo, ispec, hist, is_listed)
!-------------------------------------------------------------------------------
!     parameters of species ispec in the EcdInfo file (ecprread = 1 in
!     ERmod); hist is overwritten if the species is listed
!-------------------------------------------------------------------------------
      implicit none

      character(*),    intent(in)    :: fecdinfo
      integer,         intent(in)    :: ispec
      type(s_er_hist), intent(inout) :: hist
      logical,         intent(out)   :: is_listed

      character(len=MaxChar) :: line
      real(8)                :: param(9)
      integer                :: io, ierr, ispec_line, pecore
      logical                :: is_exist


      is_listed = .false.

      inquire(file = trim(fecdinfo), exist = is_exist)
      if (.not. is_exist) then
        write(iw,'("Read_EcdInfo> Error.")')
        write(iw,'(a," is not found.")') trim(fecdinfo)
        stop
      end if

      call open_file(fecdinfo, io, stat = 'old')
      read(io, '(a)', iostat = ierr) line               ! comment line

      do while (.true.)
        read(io, '(a)', iostat = ierr) line
        if (ierr /= 0) exit
        if (trim(line) == "") cycle

        read(line, *, iostat = ierr) ispec_line
        if (ierr /= 0) then
          write(iw,'("Read_EcdInfo> Error.")')
          write(iw,'("Invalid line in ",a,": ",a)') trim(fecdinfo), trim(line)
          stop
        end if
        if (ispec_line /= ispec) cycle

        if (ispec == SpeciesSelf) then
          read(line, *, iostat = ierr) ispec_line, param(1:8)
          pecore = 0                       ! no core region for self energy
        else
          read(line, *, iostat = ierr) ispec_line, param(1:9), pecore
        end if
        if (ierr /= 0) then
          write(iw,'("Read_EcdInfo> Error.")')
          write(iw,'("Too few values for species ",i0," in ",a, &
                     &" (",i0," values are necessary).")') &
            ispec, trim(fecdinfo), merge(8, 10, ispec == SpeciesSelf)
          stop
        end if

        if (ispec /= SpeciesSelf) then
          if (pecore <= 1) then
            write(iw,'("Read_EcdInfo> Error.")')
            write(iw,'("pecore of species ",i0," should be larger than 1.")') &
              ispec
            stop
          end if
          hist%ecdmax = param(9)
        end if

        hist%eclbin = param(1)
        hist%ecfbin = param(2)
        hist%ec0bin = param(3)
        hist%finfac = param(4)
        hist%ecdmin = param(5)
        hist%ecfmns = param(6)
        hist%ecdcen = param(7)
        hist%eccore = param(8)
        hist%pecore = pecore
        if (hist%eccore < EccoreTiny) hist%pecore = 0

        is_listed = .true.
        exit
      end do

      close(io)

    end subroutine read_ecdinfo

!-------------------------------------------------------------------------------
    subroutine build_species_mesh(hist, coord, nbin, nsoft)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_hist), intent(in)  :: hist
      real(8),         intent(out) :: coord(:)
      integer,         intent(out) :: nbin
      integer,         intent(out) :: nsoft

      real(8) :: edge(0:MeshRegionMax + 1)
      integer :: edge_index(0:MeshRegionMax + 1)
      real(8) :: margin, width, interval, step
      integer :: iregion, nregion, ista, iend, ibin


      ! boundaries of the regions
      !
      margin  = hist%finfac * hist%ecfbin

      edge(0) = hist%ecdmin - margin                     ! ecdmin
      edge(1) = hist%ecfmns - margin                     ! ecfmns
      edge(2) = hist%ecdcen - margin                     ! ecmns0
      edge(3) = 2.0d0 * hist%ecdcen - edge(2)            ! ecpls0
      edge(4) = 2.0d0 * hist%ecdcen - edge(1)            ! ecfpls
      edge(5) = hist%eccore + edge(4) - hist%ecdcen      ! eccore
      edge(6) = hist%ecdmax                              ! ecdmax

      ! number of bins in each region
      !
      edge_index(0) = 1
      do iregion = 1, MeshRegionMax
        select case (iregion)
        case (1, 5)
          width = hist%eclbin
        case (2, 4)
          width = hist%ecfbin
        case (3)
          width = hist%ec0bin
        end select

        interval = edge(iregion) - edge(iregion - 1)
        if (interval < width) then
          write(iw,'("Build_Species_Mesh> Error.")')
          write(iw,'("Energy region ",i0," is narrower than the bin width.")') &
            iregion
          stop
        end if
        edge_index(iregion) = edge_index(iregion - 1) + nint(interval / width)
      end do

      nsoft = edge_index(MeshRegionMax) - edge_index(0)
      nbin  = nsoft + hist%pecore
      edge_index(MeshRegionMax + 1) = nbin

      if (nbin > MeshSizeMax) then
        write(iw,'("Build_Species_Mesh> Error.")')
        write(iw,'("Number of bins exceeds ", i0)') MeshSizeMax
        stop
      end if

      ! edges (assigned in the same order as ERmod)
      !
      coord(:) = 0.0d0
      coord(edge_index(0:MeshRegionMax + 1)) = edge(0:MeshRegionMax + 1)

      ! linear regions and logarithmic core region (only when pecore > 0)
      !
      if (hist%pecore == 0) then
        nregion = MeshRegionMax
      else
        nregion = MeshRegionMax + 1
      end if

      do iregion = 1, nregion
        ista = edge_index(iregion - 1)
        iend = edge_index(iregion)
        if (iregion <= MeshRegionMax) then
          interval = coord(iend) - coord(ista)
        else
          interval = log(coord(iend) / coord(ista))
        end if
        step = interval / dble(iend - ista)

        do ibin = ista, iend - 1
          if (iregion <= MeshRegionMax) then
            coord(ibin) = coord(ista) + step * dble(ibin - ista)
          else
            coord(ibin) = coord(ista) * exp(step * dble(ibin - ista))
          end if
        end do
      end do

    end subroutine build_species_mesh

!-------------------------------------------------------------------------------
    function get_bin_index(mesh, ispec, energy, is_soln) result(ibin)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_mesh), intent(in) :: mesh
      integer,         intent(in) :: ispec    ! 0: self energy, >0: solvent
      real(8),         intent(in) :: energy
      logical,         intent(in) :: is_soln
      integer                     :: ibin

      integer       :: ista, nbin, ibin_local
      logical, save :: warn_first = .true.
      real(8), parameter :: WarnThreshold = 1.0d3


      if (ispec == SpeciesSelf) then
        ista = 0
        nbin = mesh%nbin_self
        call search_bin(mesh%coord_self(1:nbin), nbin, energy, ibin_local)
      else
        ista = mesh%offset_spec(ispec)
        nbin = mesh%nbin_spec(ispec)
        call search_bin(mesh%coord(ista + 1:ista + nbin), nbin, energy, &
                        ibin_local)
      end if

      if (ibin_local <= 0) then
        write(iw,'("Get_Bin_Index> Error.")')
        write(iw,'("Energy ",es12.4," of species ",i0, &
                   &" is smaller than the minimum of the mesh.")') energy, ispec
        write(iw,'("Decrease ecdmin in hist_param.")')
        stop
      end if

      ! in solution, energy in the core region is not allowed (as in ERmod)
      !
      if (is_soln .and. ispec > 0) then
        if (ibin_local > mesh%nsoft_spec(ispec)) then
          write(iw,'("Get_Bin_Index> Error.")')
          write(iw,'("Energy ",es12.4," of species ",i0, &
                     &" is in the core region in the solution system.")') &
                     energy, ispec
          write(iw,'("Increase eccore in hist_param.")')
          stop
        end if
      end if

      if (ibin_local == nbin .and. energy < WarnThreshold .and. warn_first) then
        write(iw,'("Get_Bin_Index> Warning.")')
        write(iw,'("Energy ",es12.4," of species ",i0, &
                   &" exceeds the maximum of the mesh.")') energy, ispec
        warn_first = .false.
      end if

      ibin = ista + ibin_local

    end function get_bin_index

!-------------------------------------------------------------------------------
    subroutine search_bin(coord, n, energy, ibin)
!-------------------------------------------------------------------------------
!     returns the smallest ibin satisfying coord(ibin) >= energy
!       energy < coord(1) => ibin = 0 (out of range)
!       energy > coord(n) => ibin = n
!-------------------------------------------------------------------------------
      implicit none

      integer, intent(in)  :: n
      real(8), intent(in)  :: coord(n)
      real(8), intent(in)  :: energy
      integer, intent(out) :: ibin

      integer :: imin, imax, imid


      if (energy < coord(1)) then
        ibin = 0
        return
      end if

      if (energy > coord(n)) then
        ibin = n
        return
      end if

      imin = 1
      imax = n + 1
      do while (imax - imin > 1)
        imid = (imin + imax - 1) / 2
        if (energy > coord(imid)) then
          imin = imid + 1
        else
          imax = imid + 1
        end if
      end do
      ibin = imin - 1

    end subroutine search_bin

!-------------------------------------------------------------------------------
    subroutine get_bin_info(mesh, ibin, left, middle, inv_width, ispec)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_mesh), intent(in)  :: mesh
      integer,         intent(in)  :: ibin
      real(8),         intent(out) :: left
      real(8),         intent(out) :: middle
      real(8),         intent(out) :: inv_width
      integer,         intent(out) :: ispec

      integer :: ibin_local


      do ispec = 1, mesh%nspecies
        if (ibin <= mesh%offset_spec(ispec) + mesh%nbin_spec(ispec)) exit
      end do

      ibin_local = ibin - mesh%offset_spec(ispec)
      left       = mesh%coord(ibin)

      if (ibin_local <= mesh%nsoft_spec(ispec)) then
        ! linear graduation
        middle    = 0.5d0 * (mesh%coord(ibin) + mesh%coord(ibin + 1))
        inv_width = 1.0d0 / (mesh%coord(ibin + 1) - mesh%coord(ibin))
      else if (ibin_local < mesh%nbin_spec(ispec)) then
        ! logarithmic graduation
        middle    = sqrt(mesh%coord(ibin) * mesh%coord(ibin + 1))
        inv_width = 1.0d0 / (mesh%coord(ibin + 1) - mesh%coord(ibin))
      else
        ! last bin
        middle    = mesh%coord(ibin)
        inv_width = 0.0d0
      end if

    end subroutine get_bin_info

!-------------------------------------------------------------------------------
    function get_bin_self_center(mesh, ibin) result(center)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_mesh), intent(in) :: mesh
      integer,         intent(in) :: ibin
      real(8)                     :: center


      if (ibin < mesh%nbin_self) then
        center = 0.5d0 * (mesh%coord_self(ibin) + mesh%coord_self(ibin + 1))
      else
        center = mesh%coord_self(mesh%nbin_self)
      end if

    end function get_bin_self_center

end module mod_er_mesh
!-------------------------------------------------------------------------------
