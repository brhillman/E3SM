! Minimal stand-ins for the EAM modules used by
! components/eam/src/control/interpolate_data.F90 and
! components/eam/src/physics/rrtmgp/cloud_rad_props.F90, so that those two files
! can be compiled unmodified, outside of EAM, to generate reference values.
module shr_kind_mod
  implicit none
  integer, parameter :: shr_kind_r8 = selected_real_kind(12)
end module shr_kind_mod

module cam_logfile
  implicit none
  integer :: iulog = 0   ! stderr, so EAM log messages stay out of the generated header
end module cam_logfile

module cam_abortutils
  implicit none
contains
  subroutine endrun(msg)
    character(len=*), intent(in), optional :: msg
    if (present(msg)) write(0,*) 'endrun: ', trim(msg)
    error stop 1
  end subroutine endrun
end module cam_abortutils

module radconstants
  implicit none
  integer, parameter :: nswbands = 14, nlwbands = 16
  ! Same as components/eam/src/physics/rrtmgp/radconstants.F90
  integer, parameter, dimension(14) :: rrtmg_to_rrtmgp_swbands = (/ &
       14, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13 /)
end module radconstants

module rad_constituents
  implicit none
  character(len=256) :: iceopticsfile, liqopticsfile
end module rad_constituents

module spmd_utils
  implicit none
  logical :: masterproc = .true.
end module spmd_utils

module ioFileMod
  implicit none
contains
  subroutine getfil(fulpath, locfn, iflag)
    character(len=*), intent(in)  :: fulpath
    character(len=*), intent(out) :: locfn
    integer, optional, intent(in) :: iflag
    locfn = fulpath
  end subroutine getfil
end module ioFileMod

module error_messages
  implicit none
contains
  subroutine handle_ncerr(ret, mes)
    use netcdf
    integer, intent(in) :: ret
    character(len=*), intent(in) :: mes
    if (ret /= nf90_noerr) then
      write(0,*) 'netcdf error: ', trim(mes), ': ', trim(nf90_strerror(ret))
      error stop 1
    end if
  end subroutine handle_ncerr
end module error_messages

module constituents
  implicit none
contains
  subroutine cnst_get_ind(name, ind, abort)
    character(len=*), intent(in) :: name
    integer, intent(out) :: ind
    logical, optional, intent(in) :: abort
    ind = -1
  end subroutine cnst_get_ind
end module constituents
