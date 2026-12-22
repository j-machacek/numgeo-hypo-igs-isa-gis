!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!                                          numgeo
!                      Copyright (C) 2026 Jan Machacek, Patrick Staubach
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 22.12.2026
!
!> Replaces the routine XIT of Abaqus in the tests. Do not link it into a solver.
!
!>### History
!>* 22.12.2026, J. Machacek - Initial version
!
subroutine xit()
  implicit none

  error stop 'UMAT called XIT, see unit 7 for the message'

end subroutine xit
