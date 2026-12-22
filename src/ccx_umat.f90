!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!                                          numgeo
!                      Copyright (C) 2026 Jan Machacek, Patrick Staubach
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!
! MODULE: umat_host_
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 22.12.2026
!
! DESCRIPTION:
!> Error handling for CalculiX and the incremental driver. The include files below assemble the UMAT for
!> Hypo-IGS, Hypo-ISA and Hypo-GIS in dependency order for compilation as one free-form source file.
!
!>### History
!>* 22.12.2026, J. Machacek - Initial version
!
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
module umat_host_
  use, intrinsic :: iso_fortran_env, only: error_unit
  implicit none

  contains

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Write the message for the integration point to the error stream and stop the calculation
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Initial version
  !
  subroutine fatal(message,model,noel,npt)
    implicit none

    character(*), intent(in) :: message, model
    integer, intent(in) :: noel, npt

    write(error_unit,'(3a,i0,a,i0,2a)') 'numgeo UMAT [',trim(model),'] element ',noel,', point ',npt,': ',trim(message)
    error stop 1

  end subroutine fatal

end module umat_host_

include 'precision_.f90'
include 'compatibility_numgeo_.f90'
include 'material_hypoplasticity_isa_igs_gis_.f90'
include 'material_models.f90'
