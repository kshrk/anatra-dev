!-------------------------------------------------------------------------------
!
!  Module   mod_er_system
!    Solute and solvent (partner) information used in the energy-representation
!    (ER) method: atoms, molecules, species, charges and LJ parameters
!
!    Parameters are taken from an AMBER parm7 (prmtop) file.
!    In the molinfo files written for the ER programs, the 6th column is
!    the atom index in the trajectory and the 8th column is the atom index
!    in the prmtop file (stored in traj%ind_ref by read_er_param_index).
!    Units follow ERmod: length in A, energy in kcal/mol, and charge in
!    (kcal/mol A)^(1/2), i.e., q[ER] = 18.22261721 * q[e].
!
!    (c) Copyright 2026 Osaka Univ. All rights reserved.
!
!-------------------------------------------------------------------------------
module mod_er_system

  use mod_util
  use mod_const
  use mod_traj
  use mod_com
  use mod_prmtop

  implicit none

  ! constants
  !
  real(8), parameter :: ChargeUnitPrmtop = 18.2223d0     ! prmtop -> e
  real(8), parameter :: ChargeUnitER     = 18.22261721d0 ! e -> ERmod unit

  ! structures
  !
  ! LJ table (A/r^12 - B/r^6)
  !
  type :: s_er_ljtable
    integer              :: ntype = 0
    real(8), allocatable :: acoef(:, :)
    real(8), allocatable :: bcoef(:, :)
  end type s_er_ljtable

  ! solute (one molecule)
  !
  type :: s_er_solute
    integer              :: natm = 0
    integer, allocatable :: ljtype(:)
    real(8), allocatable :: charge(:)
    real(8), allocatable :: mass(:)
    real(8), allocatable :: coord(:, :)      ! (3, natm)
    real(8)              :: charge_total = 0.0d0
  end type s_er_solute

  ! solvent (partner) molecules interacting with the solute
  !
  type :: s_er_system
    integer              :: nspecies = 0     ! number of solvent species
    integer              :: natm     = 0
    integer              :: nmol     = 0
    integer, allocatable :: ljtype(:)        ! (natm)
    integer, allocatable :: molid(:)         ! (natm)
    real(8), allocatable :: charge(:)        ! (natm)
    real(8), allocatable :: coord(:, :)      ! (3, natm)
    integer, allocatable :: mol_sta(:)       ! (nmol)
    integer, allocatable :: mol_end(:)       ! (nmol)
    integer, allocatable :: mol_species(:)   ! (nmol)
    real(8), allocatable :: mol_charge(:)    ! (nmol)
    integer, allocatable :: nmol_species(:)  ! (nspecies)
    integer, allocatable :: sel_list(:)      ! selection of each species
    integer, allocatable :: atom_offset(:)   ! first atom of each species - 1
    integer, allocatable :: mol_offset(:)    ! first molecule of species - 1
    real(8)              :: box(3)       = 0.0d0
    real(8)              :: volume       = 0.0d0
    real(8)              :: charge_total = 0.0d0
  end type s_er_system

  ! subroutines
  !
  public :: read_er_param_index
  public :: setup_er_ljtable
  public :: setup_er_system
  public :: setup_er_solute
  public :: update_er_system_coord
  public :: update_er_solute_coord

  contains

!-------------------------------------------------------------------------------
    subroutine read_er_param_index(fname, traj)
!-------------------------------------------------------------------------------
!     read the prmtop atom index (8th column of molinfo) into traj%ind_ref
!-------------------------------------------------------------------------------
      implicit none

      character(*), intent(in)    :: fname
      type(s_traj), intent(inout) :: traj

      character(len=MaxChar) :: col(7)
      integer                :: io, iatm, ierr


      call open_file(fname, io, stat = 'old')
      do iatm = 1, traj%natm
        read(io, *, iostat = ierr) col(1:7), traj%ind_ref(iatm)
        if (ierr /= 0) then
          write(iw,'("Read_ER_Param_Index> Error.")')
          write(iw,'("The 8th column (prmtop atom index) is not found in ", &
                     &a)') trim(fname)
          stop
        end if
      end do
      close(io)

    end subroutine read_er_param_index

!-------------------------------------------------------------------------------
    subroutine setup_er_ljtable(prmtop, ljtable)
!-------------------------------------------------------------------------------
      implicit none

      type(s_prmtop),     intent(in)  :: prmtop
      type(s_er_ljtable), intent(out) :: ljtable

      integer :: itype, jtype, iparm


      ljtable%ntype = prmtop%ntypes
      allocate(ljtable%acoef(prmtop%ntypes, prmtop%ntypes))
      allocate(ljtable%bcoef(prmtop%ntypes, prmtop%ntypes))

      do itype = 1, prmtop%ntypes
        do jtype = 1, prmtop%ntypes
          iparm = prmtop%ico(prmtop%ntypes * (itype - 1) + jtype)
          if (iparm > 0) then
            ljtable%acoef(jtype, itype) = prmtop%cn1(iparm)
            ljtable%bcoef(jtype, itype) = prmtop%cn2(iparm)
          else
            ljtable%acoef(jtype, itype) = 0.0d0  ! 10-12 terms are ignored
            ljtable%bcoef(jtype, itype) = 0.0d0
          end if
          ! as in ERmod, LJ interaction with zero epsilon is skipped
          if (ljtable%bcoef(jtype, itype) == 0.0d0) &
            ljtable%acoef(jtype, itype) = 0.0d0
        end do
      end do

    end subroutine setup_er_ljtable

!-------------------------------------------------------------------------------
    subroutine setup_er_system(traj, sel_list, molmode, prmtop, system)
!-------------------------------------------------------------------------------
!     traj(:)         : atoms of the selections (molinfo)
!     sel_list(ispec) : selection used as the ispec-th solvent species
!     molmode(ispec)  : definition of molecules (see CoMMode in com.f90)
!-------------------------------------------------------------------------------
      implicit none

      type(s_traj),      intent(in)  :: traj(:)
      integer,           intent(in)  :: sel_list(:)
      integer,           intent(in)  :: molmode(:)
      type(s_prmtop),    intent(in)  :: prmtop
      type(s_er_system), intent(out) :: system

      type(s_com) :: com
      integer     :: ispec, isel, iatm, jatm, imol, jmol, ind


      system%nspecies = size(sel_list)

      allocate(system%sel_list(system%nspecies))
      allocate(system%atom_offset(system%nspecies))
      system%sel_list(:) = sel_list(:)

      system%natm = 0
      system%nmol = 0
      do ispec = 1, system%nspecies
        isel = sel_list(ispec)
        call get_com(molmode(ispec), traj(isel), com, setup = .true., &
                     calc_coord = .false.)
        system%atom_offset(ispec) = system%natm
        system%natm = system%natm + traj(isel)%natm
        system%nmol = system%nmol + com%nmol
        call dealloc_com(com)
      end do

      allocate(system%ljtype      (system%natm))
      allocate(system%molid       (system%natm))
      allocate(system%charge      (system%natm))
      allocate(system%coord       (3, system%natm))
      allocate(system%mol_sta     (system%nmol))
      allocate(system%mol_end     (system%nmol))
      allocate(system%mol_species (system%nmol))
      allocate(system%mol_charge  (system%nmol))
      allocate(system%nmol_species(system%nspecies))
      allocate(system%mol_offset  (system%nspecies))

      system%coord        = 0.0d0
      system%mol_charge   = 0.0d0
      system%nmol_species = 0

      jmol = 0
      do ispec = 1, system%nspecies
        isel = sel_list(ispec)
        call get_com(molmode(ispec), traj(isel), com, setup = .true., &
                     calc_coord = .false.)

        system%mol_offset(ispec) = jmol
        do imol = 1, com%nmol
          system%mol_sta    (jmol + imol) = system%atom_offset(ispec) &
                                          + com%molsta(imol)
          system%mol_end    (jmol + imol) = system%atom_offset(ispec) &
                                          + com%molend(imol)
          system%mol_species(jmol + imol) = ispec
        end do

        do iatm = 1, traj(isel)%natm
          jatm = system%atom_offset(ispec) + iatm
          ind  = traj(isel)%ind_ref(iatm)
          call check_atom_index(ind, prmtop)

          system%molid (jatm) = jmol + com%molid(iatm)
          system%ljtype(jatm) = prmtop%iac(ind)
          system%charge(jatm) = prmtop%charge(ind) / ChargeUnitPrmtop &
                              * ChargeUnitER
          system%mol_charge(system%molid(jatm))                   &
            = system%mol_charge(system%molid(jatm)) + system%charge(jatm)
        end do

        system%nmol_species(ispec) = com%nmol
        jmol = jmol + com%nmol
        call dealloc_com(com)
      end do

      system%charge_total = sum(system%charge)

      write(iw,*)
      write(iw,'("Setup_ER_System> Solvent species")')
      write(iw,'("  species   selection   molecules")')
      do ispec = 1, system%nspecies
        write(iw,'(i9,i12,i12)') ispec, sel_list(ispec), &
                                 system%nmol_species(ispec)
      end do

    end subroutine setup_er_system

!-------------------------------------------------------------------------------
    subroutine setup_er_solute(traj, atom_sta, atom_end, prmtop, solute)
!-------------------------------------------------------------------------------
!     solute is the atoms atom_sta:atom_end of traj
!-------------------------------------------------------------------------------
      implicit none

      type(s_traj),      intent(in)  :: traj
      integer,           intent(in)  :: atom_sta
      integer,           intent(in)  :: atom_end
      type(s_prmtop),    intent(in)  :: prmtop
      type(s_er_solute), intent(out) :: solute

      integer :: iatm, jatm, ind


      solute%natm = atom_end - atom_sta + 1
      allocate(solute%ljtype(solute%natm))
      allocate(solute%charge(solute%natm))
      allocate(solute%mass  (solute%natm))
      allocate(solute%coord (3, solute%natm))

      do iatm = 1, solute%natm
        jatm = atom_sta + iatm - 1
        ind  = traj%ind_ref(jatm)
        call check_atom_index(ind, prmtop)
        solute%ljtype(iatm) = prmtop%iac(ind)
        solute%charge(iatm) = prmtop%charge(ind) / ChargeUnitPrmtop &
                            * ChargeUnitER
        solute%mass  (iatm) = traj%mass(jatm)
      end do

      solute%coord        = 0.0d0
      solute%charge_total = sum(solute%charge)

    end subroutine setup_er_solute

!-------------------------------------------------------------------------------
    subroutine update_er_system_coord(traj, system)
!-------------------------------------------------------------------------------
      implicit none

      type(s_traj),      intent(in)    :: traj(:)
      type(s_er_system), intent(inout) :: system

      integer :: ispec, isel, iatm


      do ispec = 1, system%nspecies
        isel = system%sel_list(ispec)
        do iatm = 1, traj(isel)%natm
          system%coord(1:3, system%atom_offset(ispec) + iatm) &
            = traj(isel)%coord(1:3, iatm, 1)
        end do
      end do

      system%box(1:3) = traj(system%sel_list(1))%box(1:3, 1)
      system%volume   = system%box(1) * system%box(2) * system%box(3)

    end subroutine update_er_system_coord

!-------------------------------------------------------------------------------
    subroutine update_er_solute_coord(traj, atom_sta, solute)
!-------------------------------------------------------------------------------
      implicit none

      type(s_traj),      intent(in)    :: traj
      integer,           intent(in)    :: atom_sta
      type(s_er_solute), intent(inout) :: solute

      integer :: iatm


      do iatm = 1, solute%natm
        solute%coord(1:3, iatm) = traj%coord(1:3, atom_sta + iatm - 1, 1)
      end do

    end subroutine update_er_solute_coord

!-------------------------------------------------------------------------------
    subroutine check_atom_index(ind, prmtop)
!-------------------------------------------------------------------------------
      implicit none

      integer,        intent(in) :: ind
      type(s_prmtop), intent(in) :: prmtop


      if (ind < 1 .or. ind > prmtop%natom) then
        write(iw,'("Check_Atom_Index> Error.")')
        write(iw,'("Atom index ",i0," in molinfo is not found in prmtop.")') ind
        stop
      end if

    end subroutine check_atom_index

!-------------------------------------------------------------------------------
    subroutine dealloc_com(com)
!-------------------------------------------------------------------------------
      implicit none

      type(s_com), intent(inout) :: com


      if (allocated(com%molid))  deallocate(com%molid)
      if (allocated(com%molsta)) deallocate(com%molsta)
      if (allocated(com%molend)) deallocate(com%molend)
      if (allocated(com%coord))  deallocate(com%coord)
      if (allocated(com%mtot))   deallocate(com%mtot)
      com%nmol = 0

    end subroutine dealloc_com

end module mod_er_system
!-------------------------------------------------------------------------------
