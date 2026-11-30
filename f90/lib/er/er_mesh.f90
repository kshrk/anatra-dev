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
      integer :: ierr

      namelist /hist_param/ ecdmin, ecfmns, ecdcen, eccore, ecdmax, &
                            eclbin, ecfbin, ec0bin, finfac, pecore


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

    end subroutine read_ctrl_hist

!-------------------------------------------------------------------------------
    subroutine setup_er_mesh(hist, nspecies, mesh)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_hist), intent(in)  :: hist
      integer,         intent(in)  :: nspecies
      type(s_er_mesh), intent(out) :: mesh

      real(8) :: coord_tmp(MeshSizeMax + 1)
      integer :: ispec, nbin_one, nsoft_one, ibin


      ! the same parameters are used for all the species (as in ERmod)
      !
      call build_species_mesh(hist, coord_tmp, nbin_one, nsoft_one)

      mesh%nspecies  = nspecies
      mesh%nbin      = nbin_one * nspecies
      mesh%nbin_self = nsoft_one

      allocate(mesh%nbin_spec  (nspecies))
      allocate(mesh%nsoft_spec (nspecies))
      allocate(mesh%offset_spec(nspecies))
      allocate(mesh%coord      (mesh%nbin + 1))
      allocate(mesh%coord_self (mesh%nbin_self))

      do ispec = 1, nspecies
        mesh%nbin_spec  (ispec) = nbin_one
        mesh%nsoft_spec (ispec) = nsoft_one
        mesh%offset_spec(ispec) = nbin_one * (ispec - 1)
        do ibin = 1, nbin_one
          mesh%coord(mesh%offset_spec(ispec) + ibin) = coord_tmp(ibin)
        end do
      end do

      ! guard for the representative value of the last bin
      mesh%coord(mesh%nbin + 1) = mesh%coord(mesh%nbin)

      mesh%coord_self(1:nsoft_one) = coord_tmp(1:nsoft_one)

      write(iw,*)
      write(iw,'("Setup_ER_Mesh> Number of bins per species = ", i0)') nbin_one
      write(iw,'("               Number of bins in soft region = ", i0)') nsoft_one
      write(iw,'("               Total number of bins = ", i0)') mesh%nbin

    end subroutine setup_er_mesh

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
