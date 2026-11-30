!-------------------------------------------------------------------------------
!
!  Module   mod_er_traj
!    Trajectory handling for the energy-representation (ER) programs
!      - counting frames over a list of trajectory files
!      - reading a frame and sending coordinates to the selections
!      - a trajectory read cyclically (solute configurations for erref)
!
!    (c) Copyright 2026 Osaka Univ. All rights reserved.
!
!-------------------------------------------------------------------------------
module mod_er_traj

  use mod_util
  use mod_const
  use mod_traj
  use mod_dcdio
  use mod_xtcio
  use mod_netcdfio
  use xdr, only : xtcfile

  implicit none

  ! structures
  !
  ! a trajectory file opened for reading
  !
  type :: s_er_trajfile
    character(len=MaxChar) :: fname    = ""
    integer                :: trajtype = TrajTypeDCD
    integer                :: iunit    = 0
    integer                :: istep    = 0
    integer                :: nread    = 0     ! frames read so far
    type(s_dcd)            :: dcd
    type(xtcfile)          :: xtc
    type(s_netcdf)         :: nc
  end type s_er_trajfile

  ! subroutines
  !
  public :: count_er_frames
  public :: open_er_trajfile
  public :: close_er_trajfile
  public :: read_er_frame
  public :: send_er_frame
  public :: read_er_frame_cyclic

  contains

!-------------------------------------------------------------------------------
    subroutine count_er_frames(ftraj, ntraj, nframe_total)
!-------------------------------------------------------------------------------
!     total number of frames over all the trajectory files
!-------------------------------------------------------------------------------
      implicit none

      character(*), intent(in)  :: ftraj(:)
      integer,      intent(in)  :: ntraj
      integer,      intent(out) :: nframe_total

      type(s_er_trajfile) :: tf
      integer             :: itraj
      logical             :: is_end


      nframe_total = 0
      do itraj = 1, ntraj
        call open_er_trajfile(ftraj(itraj), tf)

        if (tf%trajtype == TrajTypeDCD) then
          nframe_total = nframe_total + tf%dcd%nstep
        else if (tf%trajtype == TrajTypeNCD) then
          nframe_total = nframe_total + tf%nc%nstep
        else
          do while (.true.)
            tf%istep = tf%istep + 1
            call read_trajfile_oneframe(tf%trajtype, tf%iunit, tf%istep,   &
                                        tf%dcd, tf%xtc, tf%nc, is_end)
            if (is_end) exit
            nframe_total = nframe_total + 1
          end do
        end if

        call close_er_trajfile(tf)
      end do

      write(iw,*)
      write(iw,'("Count_ER_Frames> Total number of frames = ", i0)') nframe_total

    end subroutine count_er_frames

!-------------------------------------------------------------------------------
    subroutine open_er_trajfile(fname, tf)
!-------------------------------------------------------------------------------
      implicit none

      character(*),        intent(in)    :: fname
      type(s_er_trajfile), intent(inout) :: tf

      integer :: natm


      tf%fname = fname
      call get_trajtype(fname, tf%trajtype)
      call open_trajfile(fname, tf%trajtype, tf%iunit, tf%dcd, tf%xtc, tf%nc)
      call init_trajfile(tf%trajtype, tf%iunit, tf%dcd, tf%xtc, tf%nc, natm, &
                         init = .true.)
      tf%istep = 0

    end subroutine open_er_trajfile

!-------------------------------------------------------------------------------
    subroutine close_er_trajfile(tf)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_trajfile), intent(inout) :: tf


      call close_trajfile(tf%trajtype, tf%iunit, tf%dcd, tf%xtc, tf%nc)

    end subroutine close_er_trajfile

!-------------------------------------------------------------------------------
    subroutine read_er_frame(tf, traj, is_end)
!-------------------------------------------------------------------------------
!     read one frame and send the coordinates to all the selections
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_trajfile), intent(inout) :: tf
      type(s_traj),        intent(inout) :: traj(:)
      logical,             intent(out)   :: is_end

      integer :: isel


      tf%istep = tf%istep + 1
      call read_trajfile_oneframe(tf%trajtype, tf%iunit, tf%istep, tf%dcd, &
                                  tf%xtc, tf%nc, is_end)
      if (is_end) return

      tf%nread = tf%nread + 1
      do isel = 1, size(traj)
        call send_coord_to_traj(1, tf%trajtype, tf%dcd, tf%xtc, tf%nc, &
                                traj(isel))
      end do

    end subroutine read_er_frame

!-------------------------------------------------------------------------------
    subroutine send_er_frame(tf, traj)
!-------------------------------------------------------------------------------
!     send the coordinates of the frame read last to other selections
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_trajfile), intent(in)    :: tf
      type(s_traj),        intent(inout) :: traj(:)

      integer :: isel


      do isel = 1, size(traj)
        call send_coord_to_traj(1, tf%trajtype, tf%dcd, tf%xtc, tf%nc, &
                                traj(isel))
      end do

    end subroutine send_er_frame

!-------------------------------------------------------------------------------
    subroutine read_er_frame_cyclic(tf, traj)
!-------------------------------------------------------------------------------
!     read the next frame; the file is rewound at the end (as SltConf in ERmod)
!-------------------------------------------------------------------------------
      implicit none

      type(s_er_trajfile), intent(inout) :: tf
      type(s_traj),        intent(inout) :: traj(:)

      character(len=MaxChar) :: fname
      logical                :: is_end


      call read_er_frame(tf, traj, is_end)
      if (.not. is_end) return

      fname = tf%fname
      call close_er_trajfile(tf)
      call open_er_trajfile(fname, tf)
      call read_er_frame(tf, traj, is_end)
      if (is_end) then
        write(iw,'("Read_ER_Frame_Cyclic> Error.")')
        write(iw,'("No frame is found in ", a)') trim(fname)
        stop
      end if

    end subroutine read_er_frame_cyclic

end module mod_er_traj
!-------------------------------------------------------------------------------
