!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!                                          numgeo
!                      Copyright (C) 2026 Jan Machacek, Patrick Staubach
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!
! MODULE: compatibility_numgeo_
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 03.11.2022
!
! DESCRIPTION:
!> Compatibility module for the use of subroutines written for numgeo in other software
!
!>### History
!>* 03.11.2022, J. Machacek - Initial version
!>* 11.04.2026, J. Machacek - Adapt for Hypo-IGS/ISA/GIS models
!
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
module compatibility_numgeo_
  use precision_, only: rk, ik, ck
  implicit none

  ! make everything private if not specified otherwise
  private
  
  public :: sq2, sq3, sq6, pi, epsilon_
  public :: delta_3x3, delta_3x3_voigt, Jdelta, Idelta, Idelta_voight, ISym
  public :: ivoigt, jvoigt, ijvoigt

  public :: operator(.out.), operator(.xx.)
  
  public :: roscoe_p, roscoe_pq, tr33, normalize33
  public :: deviator, deviator_voigt
  public :: det3x3, detNxN
    
  public :: strain_tensor_to_voigt, strain_voigt_to_tensor
  public :: stress_voigt_to_tensor, stress_tensor_to_voigt
  public :: stiffness_voigt_to_tensor, stiffness_tensor_to_voigt
  
  public :: norm_voigt_stress, norm_voigt_strain
  public :: unit_voigt_strain, unit_voigt_stress
  public :: voigt_double_contraction_strain
    
  public :: macaulay, matinv
  
  public :: string

  !
  ! some constants
  !
  integer(ik) :: i, j ! (local)
  real(rk), parameter :: pi   = 3.14159265358979311599796346854_rk
  real(rk), parameter :: epsilon_ = epsilon(1.0_rk)
  real(rk), parameter :: sq2 = 1.4142135623730950488016887242097_rk
  real(rk), parameter :: sq3 = 1.7320508075688772935274463415059_rk
  real(rk), parameter :: sq6 = 2.4494897427831780981_rk
  integer(ik), dimension(6), parameter :: ivoigt = [1,2,3,1,1,2]
  integer(ik), dimension(6), parameter :: jvoigt = [1,2,3,2,3,3]
  integer(ik), dimension(1:3,1:3), parameter :: ijvoigt= reshape((/1,5,7,4,2,9,6,8,3/),(/3,3/))
  real(rk), dimension(6)  , parameter :: delta_3x3_voigt = [1.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk]
  real(rk), dimension(3,3), parameter :: delta_3x3 = reshape([1.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk],[3,3])
  real(rk), dimension(3,3,3,3), parameter :: Jdelta = reshape([(1,(0,i=1,9),j=1,8),1],[3,3,3,3])
  real(rk), dimension(3,3,3,3), parameter :: Idelta=  reshape((/ 2,0,0,0,0,0,0,0,0,0,                           &
                                                                1,0,1,0,0,0,0,0,0,0,  1,0,0,0,1,0,0,0,1,0,      &
                                                                1,0,0,0,0,0,0,0,0,0,  2,0,0,0,0,0,0,0,0,0,      &
                                                                1,0,1,0,0,0,1,0,0,0,  1,0,0,0,0,0,0,0,1,0,      &
                                                                1,0,0,0,0,0,0,0,0,0,  2/),(/3,3,3,3/)) /2.0_rk
  real(rk), dimension(6,6), parameter :: Idelta_voight = reshape([&
                                                          1.0_rk, 0.1666666667_rk, 0.1666666667_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
                                                          0.1666666667_rk, 1.0_rk, 0.1666666667_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
                                                          0.1666666667_rk, 0.1666666667_rk, 1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
                                                             0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 0.0_rk, 0.0_rk, &
                                                          0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 0.0_rk, &
                                                          0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk], &
                                                          [6, 6])
  real(rk), dimension(6,6), parameter :: Isym = reshape([&
                                                 1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
                                                 0.0_rk, 1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
                                                 0.0_rk, 0.0_rk, 1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
                                                 0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 0.0_rk, 0.0_rk, &
                                                 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 0.0_rk, &
                                                 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk], &
                                                 [6, 6])
  
  !
  ! operators/interfaces
  !

  interface operator(.out.)
    module procedure :: outer_mat33_mat33, outer_mat3333_mat33, outer_mat33_mat3333 !, ...
  end interface

  interface operator(.xx.)
    module procedure :: contract_33_33, contract_3333_3333, contract_3333_33, contract_33_3333
  end interface
  
  interface macaulay
    procedure :: macaulay_r4, macaulay_r8
  end interface
  
  interface matinv
    module procedure :: matinv_r4, matinv_r8, matinv_symm_3333_r4, matinv_symm_3333_r8
  end interface
  
  ! Converts an integer or a real variable to a string
  interface string
    module procedure :: integer4_to_string, integer8_to_string, real4_to_string, real8_to_string
  end interface


  contains

  !
  ! subroutines / functions
  !
  

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 14.02.2019
  !
  !> Transforms the stress tensor `voigt` written in voigt notation to tensors `T` written in matrix notation.
  !> Double precision version.
  !
  !>### History
  !>* Jan Machacek, 14.02.2019 - Initial version
  !
  pure function stress_voigt_to_tensor(voigt,ntens) result(T)
    use precision_, only: rk
    implicit none
    integer                   , intent(in) :: ntens    !! (independent) stress components (symmetric)
    real(rk), dimension(ntens), intent(in) :: voigt    !! stress tensor in voigt notation
    real(rk), dimension(3,3)               :: T        !! stress tensor in

    T = 0.0_rk

    T(1,1) = voigt(1)
    T(2,2) = voigt(2)
    T(3,3) = voigt(3)
    T(1,2) = voigt(4) ; T(2,1) = T(1,2)
    if (ntens == 6) then
      T(1,3) = voigt(5) ; T(3,1) = T(1,3)
      T(2,3) = voigt(6) ; T(3,2) = T(2,3)
    end if

  end function stress_voigt_to_tensor


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 14.02.2019
  !
  !> Transforms the stress tensor `T` written in tensor notation to array `voigt` written in voigt notation.
  !> Double precision version.
  !
  !>### History
  !>* Jan Machacek, 14.02.2019 - Initial version
  !
  pure function stress_tensor_to_voigt(T,ntens) result(voigt)
    use precision_, only: rk
    implicit none
    integer                   , intent(in) :: ntens    !! (independent) stress components (symmetric)
    real(rk), dimension(3,3)  , intent(in) :: T        !! stress tensor in
    real(rk), dimension(ntens)             :: voigt    !! stress tensor in voigt notation

    voigt = 0.0_rk

    voigt(1) = T(1,1)
    voigt(2) = T(2,2)
    voigt(3) = T(3,3)
    voigt(4) = T(1,2)
    if (ntens == 6) then
      voigt(5) = T(1,3)
      voigt(6) = T(2,3)
    end if

  end function stress_tensor_to_voigt


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 14.02.2019
  !
  !> Transforms the strain tensor `voigt` written in voigt notation to tensors `T` written in matrix notation.
  !> Double precision version.
  !
  !>### History
  !>* Jan Machacek, 14.02.2019 - Initial version
  !
  !>@note
  !> As in Abaqus shear strain is stored as \(\gamma = \varepsilon_{12}+\varepsilon_{21} = 2 \varepsilon_{12}\)
  !>@endnote
  !
  pure function strain_voigt_to_tensor(voigt,ntens) result(T)
    use precision_, only: rk
    implicit none
    integer                   , intent(in) :: ntens    !! (independent) strain components (symmetric)
    real(rk), dimension(ntens), intent(in) :: voigt    !! strain tensor in voigt notation
    real(rk), dimension(3,3)               :: T        !! strain tensor in

    T = 0.0_rk

    T(1,1) = voigt(1)
    T(2,2) = voigt(2)
    T(3,3) = voigt(3)
    T(1,2) = voigt(4)/2.0_rk   ; T(2,1) = T(1,2)
    if (ntens == 6) then
      T(1,3) = voigt(5)/2.0_rk ; T(3,1) = T(1,3)
      T(2,3) = voigt(6)/2.0_rk ; T(3,2) = T(2,3)
    end if

  end function strain_voigt_to_tensor


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 14.02.2019
  !
  !> Transforms the strain tensor `T` written in tensor notation to array `voigt` written in voigt notation.
  !> Double precision version.
  !
  !>### History
  !>* Jan Machacek, 14.02.2019 - Initial version
  !
  !>@note
  !> As in Abaqus shear strain is stored as \(\gamma = \varepsilon_{12}+\varepsilon_{21} = 2 \varepsilon_{12}\)
  !>@endnote
  !
  pure function strain_tensor_to_voigt(T,ntens) result(voigt)
    use precision_, only: rk
    implicit none
    integer                   , intent(in) :: ntens    !! (independent) strain components (symmetric)
    real(rk), dimension(3,3)  , intent(in) :: T        !! strain tensor in
    real(rk), dimension(ntens)             :: voigt    !! strain tensor in voigt notation

    voigt = 0.0_rk

    voigt(1) = T(1,1)
    voigt(2) = T(2,2)
    voigt(3) = T(3,3)
    voigt(4) = T(1,2) + T(2,1)
    if (ntens == 6) then
      voigt(5) = T(1,3) + T(3,1)
      voigt(6) = T(2,3) + T(3,2)
    end if

  end function strain_tensor_to_voigt


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 26.02.2017
  !
  !> Returns the first roscoe invariant \( p = \frac{1}{3} T_{ii} \) of the stress tensor `T`
  !
  !>### History
  !>* Jan Machacek, 26.06.2017 - Initial version
  !
  pure function roscoe_p(T) result(p)
    use precision_, only: rk
    implicit none
    real(rk), intent(in), dimension(3,3) :: T                !! T matrix with dimensions (3,3)
    real(rk) :: p                                            !! p first Roscoe invariant

    p = ( T(1,1) + T(2,2) + T(3,3) ) / 3.0_rk

  end function roscoe_p
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 03.11.2022
  !
  !> Returns the first and second roscoe invariant of the stress tensor `T`
  !
  !>### History
  !>* 03.11.2022, J. Machacek - Initial version
  !
  subroutine roscoe_pq(T,p,q)
    use precision_, only: rk
    implicit none
    real(rk), dimension(3,3), intent(in)    :: T    !! input matrix
    real(rk)                , intent(inout) :: p    !! first Roscoe invariant
    real(rk)                , intent(inout) :: q    !! second Roscoe invariant
  
    p = -(T(1,1) + T(2,2) + T(3,3))/3.0_rk
  
    q = sqrt(3.0_rk/2.0_rk) * norm2(deviator(T))
  
  end subroutine roscoe_pq
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Patrick Staubach, patrick.staubach@yahoo.de
  !> date: 18.06.2020
  !
  !> Calculates the deviator stress Tdev
  !
  !>### History
  !>* 18.06.2020, P. Staubach - Initial version
  !>* 03.11.2022, J. Machacek - ... moved here
  !
  pure function deviator(T) result(Tdev)
    use precision_, only: rk
    implicit none
  
    real(rk), intent(in), dimension(3,3) :: T     !! T matrix with dimensions (3,3)
    real(rk), dimension(3,3)             :: Tdev  !! deviatoric stress portion
  
    real(rk) :: traceT
  
    traceT = T(1,1) + T(2,2) + T(3,3)
  
    Tdev = T - traceT / 3.0_rk * delta_3x3
  
  end function deviator


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 15.02.2019
  !
  !> Calculates the trace of a two dimensional array of size (3,3).
  !> Should perform faster than general (assumed shape) trace function. Double precision
  !
  !>### History
  !>* Jan Machacek, 15.02.2019 - Initial version
  !
  pure function tr33(A) result(tr)
    use precision_, only: rk
    implicit none
    real(rk), dimension(3,3), intent(in) :: A
    real(rk)                             :: tr

    tr = A(1,1) + A(2,2) + A(3,3)

  end function tr33


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 15.02.2019
  !
  !> Function to calculate the outer (kronecker) product of two tensors of rank 2 with dimensions (3,3).
  !> Returns a tensor of rank 4 (3,3,3,3). Double precision
  !
  !>### History
  !>* Jan Machacek, 15.02.2019 - Initial version
  !
  pure function outer_mat33_mat33(A,B) result(C)
    use precision_, only: ik, rk
    implicit none
    real(rk), dimension(3,3)    , intent(in) :: A
    real(rk), dimension(3,3)    , intent(in) :: B
    real(rk), dimension(3,3,3,3)             :: C
    integer(ik)                              :: i, j, k, l

    forall (i=1:3,j=1:3,k=1:3,l=1:3) C(i,j,k,l) = A(i,j)*B(k,l)

  end function outer_mat33_mat33


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 15.02.2019
  !
  !> Function to calculate the outer (kronecker) product of a tensor of rank 4 (3,3,3,3) and a tensor of rank 2 (3,3).
  !> Returns a tensor of rank 6 (3,3,3,3,3,3). Double precision
  !
  !>### History
  !>* Jan Machacek, 15.02.2019 - Initial version
  !
  pure function outer_mat3333_mat33(A,B) result(C)
    use precision_, only: ik, rk
    implicit none
    real(rk), dimension(3,3,3,3)    , intent(in) :: A
    real(rk), dimension(3,3)        , intent(in) :: B
    real(rk), dimension(3,3,3,3,3,3)             :: C
    integer(ik)                                  :: i, j, k, l, m, n

    forall (i=1:3,j=1:3,k=1:3,l=1:3,m=1:3,n=1:3) C(i,j,k,l,m,n) = A(i,j,k,l)*B(m,n)

  end function outer_mat3333_mat33


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 15.02.2019
  !
  !> Function to calculate the outer (kronecker) product of a tensor of rank 4 (3,3,3,3) and a tensor of rank 2 (3,3).
  !> Returns a tensor of rank 6 (3,3,3,3,3,3). Double precision
  !
  !>### History
  !>* Jan Machacek, 15.02.2019 - Initial version
  !
  pure function outer_mat33_mat3333(A,B) result(C)
    use precision_, only: ik, rk
    implicit none
    real(rk), dimension(3,3)        , intent(in) :: A
    real(rk), dimension(3,3,3,3)    , intent(in) :: B
    real(rk), dimension(3,3,3,3,3,3)             :: C
    integer(ik)                                  :: i, j, k, l, m, n

    forall (i=1:3,j=1:3,k=1:3,l=1:3,m=1:3,n=1:3) C(i,j,k,l,m,n) = A(i,j)*B(k,l,m,n)

  end function outer_mat33_mat3333


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 16.02.2019
  !
  !> Double contraction of two 3x3 matrices. Double precision
  !
  !>### History
  !>* Jan Machacek, 16.02.2019 - Initial version
  !
  pure function contract_33_33(A,B) result(c)
    use precision_, only: rk
    implicit none
    real(rk), dimension(3,3), intent(in)  :: A
    real(rk), dimension(3,3), intent(in)  :: B
    real(rk)                              :: C

    c = A(1,1)*B(1,1) + A(1,2)*B(1,2) + A(1,3)*B(1,3)     &
        + A(2,1)*B(2,1) + A(2,2)*B(2,2) + A(2,3)*B(2,3)   &
        + A(3,1)*B(3,1) + A(3,2)*B(3,2) + A(3,3)*B(3,3)

  end function contract_33_33
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 16.02.2019
  !
  !> Double contraction of a 3x3x3x3 with a 3x3 matrix. Double precision
  !
  !>### History
  !>* Jan Machacek, 16.02.2019 - Initial version
  !
  pure function contract_3333_33(A,B) result(C)
    use precision_, only: rk
    implicit none
    real(rk), dimension(3,3,3,3), intent(in) :: A
    real(rk), dimension(3,3)    , intent(in) :: B
    real(rk), dimension(3,3)                 :: C
    integer :: i, j

    forall(i=1:3,j=1:3) C(i,j) = sum(A(i,j,1:3,1:3)*B(1:3,1:3))

  end function contract_3333_33
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 16.02.2019
  !
  !> Double contraction of a 3x3 with a 3x3x3x3 matrix. Double precision
  !
  !>### History
  !>* Jan Machacek, 16.02.2019 - Initial version
  !
  pure function contract_33_3333(A,B) result(C)
    use precision_, only: rk
    implicit none
    real(rk), dimension(3,3)    , intent(in) :: A
    real(rk), dimension(3,3,3,3), intent(in) :: B
    real(rk), dimension(3,3)                 :: C
    integer :: i, j

    forall(i=1:3,j=1:3) C(i,j) = sum(A(1:3,1:3)*B(i,j,1:3,1:3))

  end function contract_33_3333
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 16.02.2019
  !
  !> Double contraction of two 3x3x3x3 matrices. Double precision
  !
  !>### History
  !>* Jan Machacek, 16.02.2019 - Initial version
  !
  pure function contract_3333_3333(A,B) result(C)
    use precision_, only: rk
    implicit none
    real(rk), dimension(3,3,3,3), intent(in) :: A
    real(rk), dimension(3,3,3,3), intent(in) :: B
    real(rk), dimension(3,3,3,3)             :: C
    integer :: i, j, k, l

    forall(i=1:3,j=1:3,k=1:3,l=1:3) C(i,j,k,l) = sum(A(i,j,1:3,1:3)*B(1:3,1:3,k,l))

  end function contract_3333_3333


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> Author: Jan Machacek, Jan-Machacek@outlook.com
  !> dAte: 24.11.2018
  !
  !> Performs A direct calculation of the determinant of A 3×3 matrix in double precision.
  !
  !>### History
  !>* 24.11.2018, J. Machacek - Initial version
  !
  pure function det3x3(A) result(det)
    use precision_, only: rk
    implicit none
    real(rk), intent(in) :: A(3,3)   !! matrix
    real(rk)             :: det

    ! determinant of the matrix
    det = A(1,1)*A(2,2)*A(3,3) - A(1,1)*A(2,3)*A(3,2)     &
          - A(1,2)*A(2,1)*A(3,3) + A(1,2)*A(2,3)*A(3,1)   &
          + A(1,3)*A(2,1)*A(3,2) - A(1,3)*A(2,2)*A(3,1)

  end function det3x3
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 07.04.2019
  !
  !> Performs a direct calculation of the determinant of a n×n matrix in double precision.
  !
  !>### History
  !>* 07.04.2019, J. Machacek - Initial version
  !
  recursive function detNxN(A,n) result(res)
    use precision_, only: rk, ik
    implicit none

    real(rk), dimension(n,n), intent(in) :: A
    integer(ik)             , intent(in) :: n
    real(rk)                             :: res

    real(rk), dimension(n-1,n-1) :: B
    integer(ik)                  :: i

    logical, dimension(n,n) :: mask

    res = 0.0_rk

    if (n == 1) then

      res = A(1,1)
      return

    else

      do i = 1, n
        ! generate reduced matrix
        mask = .true. ; mask(1,:) = .false. ; mask(:,i) = .false.
        B = reshape(pack(A,mask),[n-1,n-1])
        ! calculate determinant by recusive call of function
        res = res + (-1.0_rk)**(i+1) * A(1,i) * detNxN(B,n-1)
      end do

    end if

  end function detNxN
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> @author Patrick Staubach, patrick.staubach@yahoo.de
  !> date: 07.11.2020
  !
  !> Transforms the voigt matrix `C` ntens x ntens to full 3x3x3x3 matrix `T`
  !
  !>### History
  !>* 07.11.2020, P. Staubach - Initial version
  !>* 24.03.2023, J. Machacek - Genrealize it to ntens x ntens (with ntens = 4 or 6), renamed to match conventions
  !
  pure function stiffness_voigt_to_tensor(C,ntens) result(T)
    use precision_, only: rk
    implicit none
    integer                         , intent(in) :: ntens
    real(rk), dimension(ntens,ntens), intent(in) :: C      !! tensor in voigt notation
    real(rk), dimension(3,3,3,3)                 :: T      !! full tensor

    T = 0.0_rk
    T(1,1,1,1) = C(1,1)
    T(2,2,2,2) = C(2,2)
    T(3,3,3,3) = C(3,3)

    T(1,1,2,2) = C(1,2)
    T(2,2,1,1) = C(2,1)
    T(1,1,3,3) = C(1,3)
    T(3,3,1,1) = C(3,1)

    T(2,2,3,3) = C(2,3)
    T(3,3,2,2) = C(3,2)

    T(1,1,1,2) = C(1,4)
    T(1,1,2,1) = C(1,4)
    T(1,2,1,1) = C(4,1)
    T(2,1,1,1) = C(4,1)
    T(2,2,1,2) = C(2,4)
    T(2,2,2,1) = C(2,4)
    T(1,2,2,2) = C(4,2)
    T(2,1,2,2) = C(4,2)
    T(3,3,1,2) = C(3,4)
    T(3,3,2,1) = C(3,4)
    T(1,2,3,3) = C(4,3)
    T(2,1,3,3) = C(4,3)
    T(1,2,1,2) = C(4,4)
    T(2,1,1,2) = T(1,2,1,2)
    T(1,2,2,1) = T(1,2,1,2)
    T(2,1,2,1) = T(1,2,1,2)

    if (ntens == 4) return

    T(1,3,1,3) = C(5,5)
    T(3,1,1,3) = T(1,3,1,3)
    T(1,3,3,1) = T(1,3,1,3)
    T(3,1,3,1) = T(1,3,1,3)
    T(1,1,1,3) = C(1,5)
    T(1,1,3,1) = T(1,1,1,3)
    T(1,3,1,1) = T(1,1,1,3)
    T(3,1,1,1) = T(1,1,1,3)

    T(2,2,1,3) = C(2,5)
    T(2,2,3,1) = T(2,2,1,3)
    T(1,3,2,2) = T(2,2,1,3)
    T(3,1,2,2) = T(2,2,1,3)

    T(3,3,1,3) = C(3,5)
    T(3,3,3,1) = T(3,3,1,3)
    T(1,3,3,3) = T(3,3,1,3)
    T(3,1,3,3) = T(3,3,1,3)

    T(2,3,1,3) = C(6,5)
    T(3,2,1,3) = T(2,3,1,3)
    T(1,3,3,2) = T(2,3,1,3)
    T(1,3,2,3) = T(2,3,1,3)
    T(2,3,3,1) = T(2,3,1,3)
    T(3,2,3,1) = T(2,3,1,3)
    T(3,1,2,3) = T(2,3,1,3)
    T(3,1,3,2) = T(2,3,1,3)
    T(2,3,1,2) = C(6,4)
    T(3,2,1,2) = T(2,3,1,2)
    T(1,2,2,3) = T(2,3,1,2)
    T(1,2,3,2) = T(2,3,1,2)
    T(2,3,2,1) = T(2,3,1,2)
    T(3,2,2,1) = T(2,3,1,2)
    T(2,1,2,3) = T(2,3,1,2)
    T(2,1,3,2) = T(2,3,1,2)
    T(1,3,1,2) = C(5,4)
    T(3,1,1,2) = T(1,3,1,2)
    T(1,2,1,3) = T(1,3,1,2)
    T(1,2,3,1) = T(1,3,1,2)
    T(1,3,2,1) = T(1,3,1,2)
    T(3,1,2,1) = T(1,3,1,2)
    T(2,1,1,3) = T(1,3,1,2)
    T(2,1,3,1) = T(1,3,1,2)

    T(2,3,2,3) = C(6,6)
    T(3,2,3,2) = T(2,3,2,3)
    T(2,3,3,2) = T(2,3,2,3)
    T(3,2,2,3) = T(2,3,2,3)

    T(1,1,2,3) = C(1,6)
    T(1,1,3,2) = T(1,1,2,3)
    T(2,3,1,1) = T(1,1,2,3)
    T(3,2,1,1) = T(1,1,2,3)

    T(2,2,2,3) = C(2,6)
    T(2,2,3,2) = T(2,2,2,3)
    T(2,3,2,2) = T(2,2,2,3)
    T(3,2,2,2) = T(2,2,2,3)
    T(3,3,2,3) = C(3,6)
    T(3,3,3,2) = T(3,3,2,3)
    T(2,3,3,3) = T(3,3,2,3)
    T(3,2,3,3) = T(3,3,2,3)

  end function stiffness_voigt_to_tensor
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 14.02.2019
  !
  !> Transforms the stiffness tensor `T` written in tensor notation to matrix `voigt` written in voigt notation.
  !
  !>### History
  !>* Jan Machacek, 14.02.2019 - Initial version
  !
  pure function stiffness_tensor_to_voigt(T,ntens) result(voigt)
    use precision_, only: rk
    implicit none
    integer                     , intent(in) :: ntens    !! (indipendend) strain components (symmetric)
    real(rk), dimension(3,3,3,3), intent(in) :: T        !! stiffness tensor in
    real(rk), dimension(ntens,ntens)         :: voigt    !! stiffness tensor in voigt notation
    integer                                  :: i, j

    do i = 1, ntens
      do j = 1, ntens
        if (j <= 3) voigt(i,j) = T(ivoigt(i),jvoigt(i),ivoigt(j),jvoigt(j))
        if (j >  3) voigt(i,j) = (T(ivoigt(i),jvoigt(i),ivoigt(j),jvoigt(j)) + T(ivoigt(i),jvoigt(i),jvoigt(j),ivoigt(j))) / 2.0_rk
      end do
    end do

  end function stiffness_tensor_to_voigt


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 16.11.2018
  !
  !> Converts an integer to a string
  !
  !>### History
  !>* 15.08.2018, Jan Machacek - Initial version
  !>* 16.11.2018, Jan Machacek - Changed to 8-byte version
  !
  function integer8_to_string(i) result(res)
    use precision_, only: i8
    implicit none
    character(:),allocatable :: res
    integer(i8) ,intent(in)  :: i
    character(range(i)+2)    :: tmp

    write(tmp,'(i0)') i
    res = trim(tmp)

  end function integer8_to_string


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 16.11.2018
  !
  !> Converts an integer to a string
  !
  !>### History
  !>* 15.08.2018, Jan Machacek - Initial version
  !>* 16.11.2018, Jan Machacek - Changed to 4-byte version
  !
  function integer4_to_string(i) result(res)
    use precision_, only: i4
    implicit none
    character(:),allocatable :: res
    integer(i4) ,intent(in)  :: i
    character(range(i)+2)    :: tmp

    write(tmp,'(i0)') i
    res = trim(tmp)

  end function integer4_to_string


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 15.08.2018
  !
  !> Converts a 4-byte real to a string
  !
  !>### History
  !>* 15.08.2018, Jan Machacek - Initial version
  !>* 29.10.2018, Jan Machacek - Changed to 4-byte version
  !>* 22.11.2018, Jan Machacek - Added "adjustl" to remove leading blanks
  !
  function real4_to_string(r) result(res)
    use precision_, only: r4
    implicit none
    character(:),allocatable :: res
    real(r4)    ,intent(in)  :: r
    character(range(r)+2)    :: tmp

    write(tmp,*) r
    res = trim(adjustl(tmp))

  end function real4_to_string


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 15.08.2018
  !
  !> Converts a 8-byte real to a string
  !
  !>### History
  !>* 15.08.2018, Jan Machacek - Initial version
  !>* 29.10.2018, Jan Machacek - Changed to 8-byte version
  !>* 22.11.2018, Jan Machacek - Added "adjustl" to remove leading blanks
  !
  function real8_to_string(r) result(res)
    use precision_, only: r8
    implicit none
    character(:),allocatable :: res
    real(r8)    ,intent(in)  :: r
    character(range(r)+2)    :: tmp

    write(tmp,*) r
    res = trim(adjustl(tmp))

  end function real8_to_string
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 13.07.2023
  !
  !> returns the norm of tensor A in Voight notation (stress-type)
  !
  !>### History
  !>* 13.07.2023, J. Machacek - Initial version
  !
  pure function norm_voigt_stress(A,ntens) result(normA)
    use precision_, only: rk, ik
    implicit none
    integer(ik)               , intent(in) :: ntens
    real(rk), dimension(ntens), intent(in) :: A
    real(rk)                               :: normA
    
    real(rk), dimension(ntens) :: A2
    real(rk)                   :: g1
    real(rk)                   :: g2
    
    A2 = A*A
    g1 = sum(A2(1:3))
    g2 = 2.0_rk * sum(A2(4:ntens))
    normA = sqrt(g1 + g2)
    
  end function norm_voigt_stress

  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 17.03.2023
  !
  !> Macaulay brackets
  !> ... returns macaulay(x)=x if x>0 and macaulay(x)=0 if x<=0
  !
  !>### History
  !>* 14.02.2020, J. Machacek - Initial version
  !
  pure function macaulay_r4(x) result(res)
    use precision_, only: r4
    implicit none
    real(r4), intent(in) :: x
    real(r4) :: res
    res = max(x,0.0_r4)
  end function macaulay_r4


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 17.03.2023
  !
  !> Macaulay brackets
  !> ... returns macaulay(x)=x if x>0 and macaulay(x)=0 if x<=0
  !
  !>### History
  !>* 14.02.2020, J. Machacek - Initial version
  !
  pure function macaulay_r8(x) result(res)
    use precision_, only: r8
    implicit none
    real(r8), intent(in) :: x
    real(r8) :: res
    res = max(x,0.0_r8)
  end function macaulay_r8
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 13.07.2023
  !
  !> returns the deviatoric component of a stress tensor given in voight notation
  !
  !>### History
  !>* 13.07.2023, J. Machacek - Initial version
  !
  function deviator_voigt(A,ntens) result(D)
    use precision_, only: rk, ik
    implicit none
    integer(ik), intent(in) :: ntens
    real(rk), dimension(ntens), intent(in) :: A
    real(rk), dimension(ntens) :: D
  
    D = A
    D(1:3) = D(1:3) - sum(A(1:3))/3.0_rk
  
  end function deviator_voigt
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 13.07.2023
  !
  !> returns double contraction between strain and strain in voight notation
  !
  !>### History
  !>* 13.07.2023, J. Machacek - Initial version
  !
  pure function voigt_double_contraction_strain(A, A2, ntens) result(res)
    use precision_, only: rk, ik
    implicit none
    integer(ik)               , intent(in) :: ntens
    real(rk), dimension(ntens), intent(in) :: A
    real(rk), dimension(ntens), intent(in) :: A2
    real(rk)                               :: res

    res = sum(A(1:3)*A2(1:3)) + sum(A(4:ntens)*A2(4:ntens))/2.0_rk
    
  end function voigt_double_contraction_strain
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 13.07.2023
  !
  !> returns the norm of tensor A in Voight notation (strain-type)
  !
  !>### History
  !>* 13.07.2023, J. Machacek - Initial version
  !
  pure function norm_voigt_strain(A,ntens) result(normA)
    use precision_, only: rk, ik
    implicit none
    integer(ik)               , intent(in) :: ntens
    real(rk), dimension(ntens), intent(in) :: A
    real(rk)                               :: normA
    
    real(rk) :: g1, g2, multiplier
    
    g1 = sum(A(1:3)**2)
    g2 = sum(A(4:ntens)**2)*0.25_rk
    normA = sqrt(g1 + 2.0_rk * g2)
    
  end function norm_voigt_strain
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 13.07.2023
  !
  !> returns the unit tensor A in Voight notation (strain-type)
  !
  !>### History
  !>* 13.07.2023, J. Machacek - Initial version
  !
  pure function unit_voigt_strain(A,ntens) result(Aunit)
    use precision_, only: rk, ik
    implicit none
    integer(ik)               , intent(in)  :: ntens
    real(rk), dimension(ntens), intent(in)  :: A
    real(rk), dimension(ntens)              :: Aunit
    
    real(rk)            :: normA
    real(rk), parameter :: TOL = 1.0e-10_rk
    
    normA = norm_voigt_strain(A,ntens)
    if (normA <= TOL) then
      Aunit = 0.0_rk
    else
      Aunit = A / normA
    end if
    
  end function unit_voigt_strain
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 13.07.2023
  !
  !> returns the unit tensor A in Voight notation (stress-type)
  !
  !>### History
  !>* 13.07.2023, J. Machacek - Initial version
  !
  pure function unit_voigt_stress(A,ntens) result(Aunit)
    use precision_, only: rk, ik
    implicit none
    integer(ik)               , intent(in)  :: ntens
    real(rk), dimension(ntens), intent(in)  :: A
    real(rk), dimension(ntens)              :: Aunit
    
    real(rk)            :: normA
    real(rk), parameter :: TOL = 1.0e-10_rk

    normA = norm_voigt_stress(A,ntens)
    
    if (normA < TOL) then
      Aunit = 0.0_rk
    else
      Aunit = A / normA
    end if

  end function unit_voigt_stress
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.11.2018
  !
  !> Performs a direct calculation of the inverse of a 2x2, 3x3 and 4x4 matrix in double precision.
  !
  !>### History
  !>* 24.11.2018, J. Machacek - Initial version
  !
  pure function matinv_r8(A) result(B)
    use precision_, only: r8
    implicit none
    real(r8), dimension(:,:), intent(in)           :: A       !! Matrix
    real(r8), dimension(size(A(:,1)),size(A(:,1))) :: B       !! Inverse matrix

    select case (size(A(1,:)))
    case (2)
      B = matinv2x2_r8(A)
    case (3)
      B = matinv3x3_r8(A)
    case (4)
      B = matinv4x4_r8(A)
    end select

  end function matinv_r8
  
  

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.11.2018
  !
  !> Performs a direct calculation of the inverse of a 2×2 matrix in double precision.
  !
  !>### History
  !>* 24.11.2018, J. Machacek - Initial version
  !
  pure function matinv2x2_r8(A) result(B)
    use precision_, only: r8
    implicit none
    real(r8), intent(in) :: A(2,2)   !! Matrix
    real(r8)             :: B(2,2)   !! Inverse matrix
    real(r8)             :: detinv

    ! Inverse determinant of the matrix
    detinv = 1.0_r8 / (A(1,1)*A(2,2) - A(1,2)*A(2,1))

    ! Inverse of the matrix
    B(1,1) = + detinv * A(2,2)
    B(2,1) = - detinv * A(2,1)
    B(1,2) = - detinv * A(1,2)
    B(2,2) = + detinv * A(1,1)

  end function matinv2x2_r8


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.11.2018
  !
  !> Performs a direct calculation of the inverse of a 2×2 matrix in single precision.
  !
  !>### History
  !>* 24.11.2018, J. Machacek - Initial version
  !
  pure function matinv2x2_r4(A) result(B)
    use precision_, only: r4
    implicit none
    real(r4), intent(in) :: A(2,2)   !! Matrix
    real(r4)             :: B(2,2)   !! Inverse matrix
    real(r4)             :: detinv

    ! Inverse determinant of the matrix
    detinv = 1.0_r4 / (A(1,1)*A(2,2) - A(1,2)*A(2,1))

    ! Inverse of the matrix
    B(1,1) = + detinv * A(2,2)
    B(2,1) = - detinv * A(2,1)
    B(1,2) = - detinv * A(1,2)
    B(2,2) = + detinv * A(1,1)

  end function matinv2x2_r4


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.11.2018
  !
  !> Performs a direct calculation of the inverse of a 3×3 matrix in double precision.
  !
  !>### History
  !>* 24.11.2018, J. Machacek - Initial version
  !
  pure function matinv3x3_r8(A) result(B)
    use precision_, only: r8
    implicit none
    real(r8), intent(in) :: A(3,3)   !! Matrix
    real(r8)             :: B(3,3)   !! Inverse matrix
    real(r8)             :: detinv

    ! Inverse determinant of the matrix
    detinv = 1.0_r8 / ( A(1,1)*A(2,2)*A(3,3) - A(1,1)*A(2,3)*A(3,2)      &
                      - A(1,2)*A(2,1)*A(3,3) + A(1,2)*A(2,3)*A(3,1)      &
                      + A(1,3)*A(2,1)*A(3,2) - A(1,3)*A(2,2)*A(3,1) )

    ! Inverse of the matrix
    B(1,1) = + detinv * (A(2,2)*A(3,3) - A(2,3)*A(3,2))
    B(2,1) = - detinv * (A(2,1)*A(3,3) - A(2,3)*A(3,1))
    B(3,1) = + detinv * (A(2,1)*A(3,2) - A(2,2)*A(3,1))
    B(1,2) = - detinv * (A(1,2)*A(3,3) - A(1,3)*A(3,2))
    B(2,2) = + detinv * (A(1,1)*A(3,3) - A(1,3)*A(3,1))
    B(3,2) = - detinv * (A(1,1)*A(3,2) - A(1,2)*A(3,1))
    B(1,3) = + detinv * (A(1,2)*A(2,3) - A(1,3)*A(2,2))
    B(2,3) = - detinv * (A(1,1)*A(2,3) - A(1,3)*A(2,1))
    B(3,3) = + detinv * (A(1,1)*A(2,2) - A(1,2)*A(2,1))

  end function matinv3x3_r8
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.11.2018
  !
  !> Performs a direct calculation of the inverse of a 3×3 matrix in single precision.
  !
  !>### History
  !>* 24.11.2018, J. Machacek - Initial version
  !
  pure function matinv3x3_r4(A) result(B)
    use precision_, only: r4
    implicit none
    real(r4), intent(in) :: A(3,3)   !! Matrix
    real(r4)             :: B(3,3)   !! Inverse matrix
    real(r4)             :: detinv

    ! Inverse determinant of the matrix
    detinv = 1.0_r4 / ( A(1,1)*A(2,2)*A(3,3) - A(1,1)*A(2,3)*A(3,2)      &
                      - A(1,2)*A(2,1)*A(3,3) + A(1,2)*A(2,3)*A(3,1)      &
                      + A(1,3)*A(2,1)*A(3,2) - A(1,3)*A(2,2)*A(3,1) )

    ! Inverse of the matrix
    B(1,1) = + detinv * (A(2,2)*A(3,3) - A(2,3)*A(3,2))
    B(2,1) = - detinv * (A(2,1)*A(3,3) - A(2,3)*A(3,1))
    B(3,1) = + detinv * (A(2,1)*A(3,2) - A(2,2)*A(3,1))
    B(1,2) = - detinv * (A(1,2)*A(3,3) - A(1,3)*A(3,2))
    B(2,2) = + detinv * (A(1,1)*A(3,3) - A(1,3)*A(3,1))
    B(3,2) = - detinv * (A(1,1)*A(3,2) - A(1,2)*A(3,1))
    B(1,3) = + detinv * (A(1,2)*A(2,3) - A(1,3)*A(2,2))
    B(2,3) = - detinv * (A(1,1)*A(2,3) - A(1,3)*A(2,1))
    B(3,3) = + detinv * (A(1,1)*A(2,2) - A(1,2)*A(2,1))

  end function matinv3x3_r4
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.11.2018
  !
  !> Performs a direct calculation of the inverse of a 4×4 matrix in double precision.
  !
  !>### History
  !>* 24.11.2018, J. Machacek - Initial version
  !
  pure function matinv4x4_r8(A) result(B)
    use precision_, only: r8
    implicit none
    real(r8), intent(in) :: A(4,4)   !! Matrix
    real(r8)             :: B(4,4)   !! Inverse matrix
    real(r8)             :: detinv

    ! Inverse determinant of the matrix
    detinv = &
      1.0_r8 / ( A(1,1)*(A(2,2)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(2,3)*(A(3,4)*A(4,2) &
                         -A(3,2)*A(4,4))+A(2,4)*(A(3,2)*A(4,3)-A(3,3)*A(4,2)))      &
               - A(1,2)*(A(2,1)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(2,3)*(A(3,4)*A(4,1) &
                         -A(3,1)*A(4,4))+A(2,4)*(A(3,1)*A(4,3)-A(3,3)*A(4,1)))      &
               + A(1,3)*(A(2,1)*(A(3,2)*A(4,4)-A(3,4)*A(4,2))+A(2,2)*(A(3,4)*A(4,1) &
                         -A(3,1)*A(4,4))+A(2,4)*(A(3,1)*A(4,2)-A(3,2)*A(4,1)))      &
               - A(1,4)*(A(2,1)*(A(3,2)*A(4,3)-A(3,3)*A(4,2))+A(2,2)*(A(3,3)*A(4,1) &
                         -A(3,1)*A(4,3))+A(2,3)*(A(3,1)*A(4,2)-A(3,2)*A(4,1))) )

    ! Inverse of the matrix
    B(1,1) = A(2,2)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(2,3)*(A(3,4)*A(4,2)-A(3,2)*A(4,4))+A(2,4)*(A(3,2)*A(4,3)-A(3,3)*A(4,2))
    B(2,1) = A(2,1)*(A(3,4)*A(4,3)-A(3,3)*A(4,4))+A(2,3)*(A(3,1)*A(4,4)-A(3,4)*A(4,1))+A(2,4)*(A(3,3)*A(4,1)-A(3,1)*A(4,3))
    B(3,1) = A(2,1)*(A(3,2)*A(4,4)-A(3,4)*A(4,2))+A(2,2)*(A(3,4)*A(4,1)-A(3,1)*A(4,4))+A(2,4)*(A(3,1)*A(4,2)-A(3,2)*A(4,1))
    B(4,1) = A(2,1)*(A(3,3)*A(4,2)-A(3,2)*A(4,3))+A(2,2)*(A(3,1)*A(4,3)-A(3,3)*A(4,1))+A(2,3)*(A(3,2)*A(4,1)-A(3,1)*A(4,2))
    B(1,2) = A(1,2)*(A(3,4)*A(4,3)-A(3,3)*A(4,4))+A(1,3)*(A(3,2)*A(4,4)-A(3,4)*A(4,2))+A(1,4)*(A(3,3)*A(4,2)-A(3,2)*A(4,3))
    B(2,2) = A(1,1)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(1,3)*(A(3,4)*A(4,1)-A(3,1)*A(4,4))+A(1,4)*(A(3,1)*A(4,3)-A(3,3)*A(4,1))
    B(3,2) = A(1,1)*(A(3,4)*A(4,2)-A(3,2)*A(4,4))+A(1,2)*(A(3,1)*A(4,4)-A(3,4)*A(4,1))+A(1,4)*(A(3,2)*A(4,1)-A(3,1)*A(4,2))
    B(4,2) = A(1,1)*(A(3,2)*A(4,3)-A(3,3)*A(4,2))+A(1,2)*(A(3,3)*A(4,1)-A(3,1)*A(4,3))+A(1,3)*(A(3,1)*A(4,2)-A(3,2)*A(4,1))
    B(1,3) = A(1,2)*(A(2,3)*A(4,4)-A(2,4)*A(4,3))+A(1,3)*(A(2,4)*A(4,2)-A(2,2)*A(4,4))+A(1,4)*(A(2,2)*A(4,3)-A(2,3)*A(4,2))
    B(2,3) = A(1,1)*(A(2,4)*A(4,3)-A(2,3)*A(4,4))+A(1,3)*(A(2,1)*A(4,4)-A(2,4)*A(4,1))+A(1,4)*(A(2,3)*A(4,1)-A(2,1)*A(4,3))
    B(3,3) = A(1,1)*(A(2,2)*A(4,4)-A(2,4)*A(4,2))+A(1,2)*(A(2,4)*A(4,1)-A(2,1)*A(4,4))+A(1,4)*(A(2,1)*A(4,2)-A(2,2)*A(4,1))
    B(4,3) = A(1,1)*(A(2,3)*A(4,2)-A(2,2)*A(4,3))+A(1,2)*(A(2,1)*A(4,3)-A(2,3)*A(4,1))+A(1,3)*(A(2,2)*A(4,1)-A(2,1)*A(4,2))
    B(1,4) = A(1,2)*(A(2,4)*A(3,3)-A(2,3)*A(3,4))+A(1,3)*(A(2,2)*A(3,4)-A(2,4)*A(3,2))+A(1,4)*(A(2,3)*A(3,2)-A(2,2)*A(3,3))
    B(2,4) = A(1,1)*(A(2,3)*A(3,4)-A(2,4)*A(3,3))+A(1,3)*(A(2,4)*A(3,1)-A(2,1)*A(3,4))+A(1,4)*(A(2,1)*A(3,3)-A(2,3)*A(3,1))
    B(3,4) = A(1,1)*(A(2,4)*A(3,2)-A(2,2)*A(3,4))+A(1,2)*(A(2,1)*A(3,4)-A(2,4)*A(3,1))+A(1,4)*(A(2,2)*A(3,1)-A(2,1)*A(3,2))
    B(4,4) = A(1,1)*(A(2,2)*A(3,3)-A(2,3)*A(3,2))+A(1,2)*(A(2,3)*A(3,1)-A(2,1)*A(3,3))+A(1,3)*(A(2,1)*A(3,2)-A(2,2)*A(3,1))
    B = detinv * B

  end function matinv4x4_r8


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.11.2018
  !
  !> Performs a direct calculation of the inverse of a 4×4 matrix in single precision.
  !
  !>### History
  !>* 24.11.2018, J. Machacek - Initial version
  !
  pure function matinv4x4_r4(A) result(B)
    use precision_, only: r4
    implicit none
    real(r4), intent(in) :: A(4,4)   !! Matrix
    real(r4)             :: B(4,4)   !! Inverse matrix
    real(r4)             :: detinv

    ! Inverse determinant of the matrix
    detinv = &
      1.0_r4 / ( A(1,1)*(A(2,2)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(2,3)*(A(3,4)*A(4,2) &
                         -A(3,2)*A(4,4))+A(2,4)*(A(3,2)*A(4,3)-A(3,3)*A(4,2)))      &
               - A(1,2)*(A(2,1)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(2,3)*(A(3,4)*A(4,1) &
                         -A(3,1)*A(4,4))+A(2,4)*(A(3,1)*A(4,3)-A(3,3)*A(4,1)))      &
               + A(1,3)*(A(2,1)*(A(3,2)*A(4,4)-A(3,4)*A(4,2))+A(2,2)*(A(3,4)*A(4,1) &
                         -A(3,1)*A(4,4))+A(2,4)*(A(3,1)*A(4,2)-A(3,2)*A(4,1)))      &
               - A(1,4)*(A(2,1)*(A(3,2)*A(4,3)-A(3,3)*A(4,2))+A(2,2)*(A(3,3)*A(4,1) &
                         -A(3,1)*A(4,3))+A(2,3)*(A(3,1)*A(4,2)-A(3,2)*A(4,1))) )

    ! Inverse of the matrix
    B(1,1) = A(2,2)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(2,3)*(A(3,4)*A(4,2)-A(3,2)*A(4,4))+A(2,4)*(A(3,2)*A(4,3)-A(3,3)*A(4,2))
    B(2,1) = A(2,1)*(A(3,4)*A(4,3)-A(3,3)*A(4,4))+A(2,3)*(A(3,1)*A(4,4)-A(3,4)*A(4,1))+A(2,4)*(A(3,3)*A(4,1)-A(3,1)*A(4,3))
    B(3,1) = A(2,1)*(A(3,2)*A(4,4)-A(3,4)*A(4,2))+A(2,2)*(A(3,4)*A(4,1)-A(3,1)*A(4,4))+A(2,4)*(A(3,1)*A(4,2)-A(3,2)*A(4,1))
    B(4,1) = A(2,1)*(A(3,3)*A(4,2)-A(3,2)*A(4,3))+A(2,2)*(A(3,1)*A(4,3)-A(3,3)*A(4,1))+A(2,3)*(A(3,2)*A(4,1)-A(3,1)*A(4,2))
    B(1,2) = A(1,2)*(A(3,4)*A(4,3)-A(3,3)*A(4,4))+A(1,3)*(A(3,2)*A(4,4)-A(3,4)*A(4,2))+A(1,4)*(A(3,3)*A(4,2)-A(3,2)*A(4,3))
    B(2,2) = A(1,1)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))+A(1,3)*(A(3,4)*A(4,1)-A(3,1)*A(4,4))+A(1,4)*(A(3,1)*A(4,3)-A(3,3)*A(4,1))
    B(3,2) = A(1,1)*(A(3,4)*A(4,2)-A(3,2)*A(4,4))+A(1,2)*(A(3,1)*A(4,4)-A(3,4)*A(4,1))+A(1,4)*(A(3,2)*A(4,1)-A(3,1)*A(4,2))
    B(4,2) = A(1,1)*(A(3,2)*A(4,3)-A(3,3)*A(4,2))+A(1,2)*(A(3,3)*A(4,1)-A(3,1)*A(4,3))+A(1,3)*(A(3,1)*A(4,2)-A(3,2)*A(4,1))
    B(1,3) = A(1,2)*(A(2,3)*A(4,4)-A(2,4)*A(4,3))+A(1,3)*(A(2,4)*A(4,2)-A(2,2)*A(4,4))+A(1,4)*(A(2,2)*A(4,3)-A(2,3)*A(4,2))
    B(2,3) = A(1,1)*(A(2,4)*A(4,3)-A(2,3)*A(4,4))+A(1,3)*(A(2,1)*A(4,4)-A(2,4)*A(4,1))+A(1,4)*(A(2,3)*A(4,1)-A(2,1)*A(4,3))
    B(3,3) = A(1,1)*(A(2,2)*A(4,4)-A(2,4)*A(4,2))+A(1,2)*(A(2,4)*A(4,1)-A(2,1)*A(4,4))+A(1,4)*(A(2,1)*A(4,2)-A(2,2)*A(4,1))
    B(4,3) = A(1,1)*(A(2,3)*A(4,2)-A(2,2)*A(4,3))+A(1,2)*(A(2,1)*A(4,3)-A(2,3)*A(4,1))+A(1,3)*(A(2,2)*A(4,1)-A(2,1)*A(4,2))
    B(1,4) = A(1,2)*(A(2,4)*A(3,3)-A(2,3)*A(3,4))+A(1,3)*(A(2,2)*A(3,4)-A(2,4)*A(3,2))+A(1,4)*(A(2,3)*A(3,2)-A(2,2)*A(3,3))
    B(2,4) = A(1,1)*(A(2,3)*A(3,4)-A(2,4)*A(3,3))+A(1,3)*(A(2,4)*A(3,1)-A(2,1)*A(3,4))+A(1,4)*(A(2,1)*A(3,3)-A(2,3)*A(3,1))
    B(3,4) = A(1,1)*(A(2,4)*A(3,2)-A(2,2)*A(3,4))+A(1,2)*(A(2,1)*A(3,4)-A(2,4)*A(3,1))+A(1,4)*(A(2,2)*A(3,1)-A(2,1)*A(3,2))
    B(4,4) = A(1,1)*(A(2,2)*A(3,3)-A(2,3)*A(3,2))+A(1,2)*(A(2,3)*A(3,1)-A(2,1)*A(3,3))+A(1,3)*(A(2,1)*A(3,2)-A(2,2)*A(3,1))
    B = detinv * B
    
  end function matinv4x4_r4


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.11.2018
  !
  !> Performs a direct calculation of the inverse of a 2x2, 3x3 and 4x4 matrix in single precision.
  !
  !>### History
  !>* 24.11.2018, J. Machacek - Initial version
  !
  pure function matinv_r4(A) result(B)
    use precision_, only: r4
    implicit none
    real(r4), dimension(:,:), intent(in)           :: A       !! Matrix
    real(r4), dimension(size(A(:,1)),size(A(:,1))) :: B       !! Inverse matrix

    select case (size(A(1,:)))
    case (2)
      B = matinv2x2_r4(A)
    case (3)
      B = matinv3x3_r4(A)
    case (4)
      B = matinv4x4_r4(A)
    end select

  end function matinv_r4
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 12.07.2021
  !
  !> Calculates the inverse of a symmetric 4th order tensor of size (3,3,3,3).
  !> Double precision.
  !
  !>### History
  !>* 12.07.2021, J. Machacek - Initial version
  !>* 15.10.2025, J. Machacek - Fixed bug
  !
  !>@note
  !> The current implementation is based on the implementation by A. Niemunis
  !>@endnote
  !
  function matinv_symm_3333_r8(A,success) result(B)
    use precision_, only: ik, r8
    implicit none
    real(r8), dimension(3,3,3,3), intent(in) :: A
    logical, intent(out) :: success
    real(r8), dimension(3,3,3,3) :: B

    real(r8), dimension(3,3,3,3), parameter :: Jdelta = reshape([(1,(0,i=1,9),j=1,8),1],[3,3,3,3])
    logical, dimension(9) :: deleted
    real(r8), dimension(9,9) :: a99, one99
    real(r8), dimension(9,18) :: work
    real(r8) :: tmp, tmp2
    integer(ik) :: i, j, k

    integer, dimension(9), parameter :: i9 = (/1,2,3,1,2,1,3,2,3/)
    integer, dimension(9), parameter :: j9 = (/1,2,3,2,1,3,1,3,2/)

    B = 0.0_r8
    deleted = .false.
    success = .false.
    a99 = map_3333_to_99(A)
    do i = 5, 9, 2
      if ( all(a99(i-1,1:9) == a99(i,1:9)) ) then
       deleted(i) = .true.
       a99(i,1:9) = 0.0_r8
       a99(1:9,i) = 0.0_r8
       a99(i,i) = a99(i-1,i-1)
      end if
    end do
    
    one99 = map_3333_to_99(Jdelta)
    work(1:9,1:9) = a99
    work(1:9,10:18) = one99
    
    ! invert work with result  going to the right half of it (by Szmelter)
    do i = 1, 9
      tmp = work(i,i)
      if ( abs(tmp) < 1d-4 ) return  ! inversion failed
      work(i,i) = tmp-1.0_r8
      do k = i + 1, 18
         tmp2 = work(i,k)/tmp
         do j = 1, 9
           work(j,k) = work(j,k) - tmp2*work(j,i)
         end do
      end do
    end do
    
    a99 = work(1:9,10:18)
    do i = 5, 9, 2
      if (deleted(i)) then
        a99(i,1:9)   = a99(i-1,1:9)/2.0_r8
        a99(i-1,1:9) = a99(i-1,1:9)/2.0_r8
        a99(1:9,i)   = a99(1:9,i-1)/2.0_r8
        a99(1:9,i-1) = a99(1:9,i-1)/2.0_r8
      end if
    end do
    
    B = map_99_to_3333( a99 )
    success = .true.
    
  contains
  
      ! converts a 4th rank tensor 3333 to matrix 99
      function map_3333_to_99(a)
        use precision_, only: ik, r8
        implicit none
        real(r8), intent(in), dimension(1:3,1:3,1:3,1:3) :: a
        real(r8),  dimension(1:9,1:9) :: map_3333_to_99
        integer(ik) :: i, j, k, l
        do i = 1, 3
          do j = 1, 3
            do k = 1, 3
              do l = 1, 3
                map_3333_to_99(ijvoigt(i,j),ijvoigt(k,l)) = a(i,j,k,l)
              end do
            end do
          end do
        end do
      end function map_3333_to_99
         
      ! converts a matrix 99 to 4th order tensor 3333
      function map_99_to_3333(a)
        use precision_, only: ik, r8
        implicit none
        real(r8), intent(in), dimension(1:9,1:9)  :: a
        real(r8), dimension(1:3,1:3,1:3,1:3) :: map_99_to_3333
        integer(ik) :: i, j, k, l
        do i = 1, 3
          do j = 1, 3
            do k = 1, 3
              do l = 1, 3
                map_99_to_3333(i,j,k,l) = a(ijvoigt(i,j),ijvoigt(k,l))
              enddo
            enddo
          enddo
        enddo
      end function map_99_to_3333

  end function matinv_symm_3333_r8


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 12.07.2021
  !
  !> Calculates the inverse of a symmetric 4th order tensor of size (3,3,3,3).
  !> Single precision.
  !
  !>### History
  !>* 12.07.2021, J. Machacek - Initial version
  !>* 15.10.2025, J. Machacek - Fixed bug
  !
  !>@note
  !> The current implementation is based on the implementation by A. Niemunis
  !>@endnote
  !
  function matinv_symm_3333_r4(A,success) result(B)
    use precision_, only: ik, r4
    implicit none
    real(r4), dimension(3,3,3,3), intent(in) :: A
    logical, intent(out) :: success
    real(r4), dimension(3,3,3,3) :: B

    real(r4), dimension(3,3,3,3), parameter :: Jdelta = reshape([(1,(0,i=1,9),j=1,8),1],[3,3,3,3])
    logical, dimension(9) :: deleted
    real(r4), dimension(9,9) :: a99, one99
    real(r4), dimension(9,18) :: work
    real(r4) :: tmp, tmp2
    integer(ik) :: i, j, k

    integer, dimension(9), parameter :: i9 = (/1,2,3,1,2,1,3,2,3/)
    integer, dimension(9), parameter :: j9 = (/1,2,3,2,1,3,1,3,2/)

    B = 0.0_r4
    deleted = .false.
    success = .false.
    a99 = map_3333_to_99(A)
    do i = 5, 9, 2
      if ( all(a99(i-1,1:9) == a99(i,1:9)) ) then
       deleted(i) = .true.
       a99(i,1:9) = 0.0_r4
       a99(1:9,i) = 0.0_r4
       a99(i,i) = a99(i-1,i-1)
      end if
    end do
    
    one99 = map_3333_to_99(Jdelta)
    work(1:9,1:9) = a99
    work(1:9,10:18) = one99
    
    ! invert work with result  going to the right half of it (by Szmelter)
    do i = 1, 9
      tmp = work(i,i)
      if ( abs(tmp) < 1d-4 ) return  ! inversion failed
      work(i,i) = tmp-1.0_r4
      do k = i + 1, 18
         tmp2 = work(i,k)/tmp
         do j = 1, 9
           work(j,k) = work(j,k) - tmp2*work(j,i)
         end do
      end do
    end do
    
    a99 = work(1:9,10:18)
    do i = 5, 9, 2
      if (deleted(i)) then
        a99(i,1:9)   = a99(i-1,1:9)/2.0_r4
        a99(i-1,1:9) = a99(i-1,1:9)/2.0_r4
        a99(1:9,i)   = a99(1:9,i-1)/2.0_r4
        a99(1:9,i-1) = a99(1:9,i-1)/2.0_r4
      end if
    end do
    
    B = map_99_to_3333( a99 )
    success = .true.
    
  contains
  
      ! converts a 4th rank tensor 3333 to matrix 99
      function map_3333_to_99(a)
        use precision_, only: ik, r4
        implicit none
        real(r4), intent(in), dimension(1:3,1:3,1:3,1:3) :: a
        real(r4),  dimension(1:9,1:9) :: map_3333_to_99
        integer(ik) :: i, j, k, l
        do i = 1, 3
          do j = 1, 3
            do k = 1, 3
              do l = 1, 3
                map_3333_to_99(ijvoigt(i,j),ijvoigt(k,l)) = a(i,j,k,l)
              end do
            end do
          end do
        end do
      end function map_3333_to_99
         
      ! converts a matrix 99 to 4th order tensor 3333
      function map_99_to_3333(a)
        use precision_, only: ik, r4
        implicit none
        real(r4), intent(in), dimension(1:9,1:9)  :: a
        real(r4), dimension(1:3,1:3,1:3,1:3) :: map_99_to_3333
        integer(ik) :: i, j, k, l
        do i = 1, 3
          do j = 1, 3
            do k = 1, 3
              do l = 1, 3
                map_99_to_3333(i,j,k,l) = a(ijvoigt(i,j),ijvoigt(k,l))
              enddo
            enddo
          enddo
        enddo
      end function map_99_to_3333

  end function matinv_symm_3333_r4
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 07.03.2022
  !
  !> Normalize a 3*3 matrix by a given value
  !> Reimplemented from version by M. Bode 2020
  !
  !>### History
  !>* 08.03.2022, J. Machacek - Initial version
  !
  pure function normalize33(M) result(M0)
    use precision_, only: rk
    implicit none

    real(rk), dimension(3,3), intent(in) :: M
    real(rk), dimension(3,3)             :: M0
    real(rk)                             :: valM

    valM = norm2(M)

    M0 = 0.0_rk
    if(abs(valM) > 0.0_rk) M0 = M / valM

  end function normalize33


end module compatibility_numgeo_
