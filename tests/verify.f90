!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!                                          numgeo
!                      Copyright (C) 2026 Jan Machacek, Patrick Staubach
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!
! PROGRAM: verify
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 22.12.2026
!
! DESCRIPTION:
!> Checks of the UMAT at a material point, compiled once with the entry for CalculiX and once with the entry for Abaqus.
!>
!>  verify                       interface, small increments and the implicit update of Hypo-ISA
!>  verify path                  strain path from the standard input, stress and void ratio to the standard output
!>  verify name|nprops|nstatv|state   incorrect input, the UMAT has to stop with a message
!
!>### History
!>* 22.12.2026, J. Machacek - Initial version
!
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
module point_
  use precision_, only: rk
  implicit none

  ! constants of example/parameters_*.inp
  real(rk), parameter :: HYPO(8) = [0.577_rk, 4.0e6_rk, 0.27_rk, 0.677_rk, 1.054_rk, 1.15_rk, 0.14_rk, 2.5_rk]
  real(rk), parameter :: IS(5) = [2.2_rk, 1.1_rk, 0.0001_rk, 0.1_rk, 5.5_rk]
  real(rk), parameter :: DEFAULT(8) = [0.01_rk, 0.0_rk, 0.45_rk, 0.0_rk, 0.0_rk, 1.0_rk, 0.0_rk, 1.0_rk]

  type point_ty
    character(80) :: name
    integer :: ntens = 6, nprops = 0, nstatv = 43, kinc = 1
    real(rk) :: props(25) = 0.0_rk, stress(6) = 0.0_rk, statev(45) = 0.0_rk, ddsdde(6,6) = 0.0_rk, pnewdt = 1.0_rk
  end type point_ty

  contains

  ! State after isotropic compression
  function initial(model) result(pt)
    character(3), intent(in) :: model
    type(point_ty) :: pt
    real(rk) :: R

    pt%name = 'Hypo-'//model
    pt%props(1:8) = HYPO
    select case (model)
      case ('IGS')
        pt%nprops = 13 ; pt%props(9:13) = IS
      case ('ISA')
        pt%nprops = 16 ; pt%props(9:16) = [3.6_rk, 0.0001_rk, 0.1_rk, 1.5_rk, 1.5_rk, 0.02_rk, 300.0_rk, 0.1_rk]
      case ('GIS')
        pt%nprops = 18 ; pt%nstatv = 45 ; pt%props(9:18) = [IS, 1.27_rk, 1.92_rk, 2.0_rk, 1.0_rk, 48.0_rk]
    end select
    R = 0.0001_rk
    pt%stress(1:3) = -100.0_rk
    pt%statev(1) = 0.8_rk
    pt%statev(3:5) = -R/sqrt(3.0_rk)
    if (model == 'ISA') pt%statev(9:11) = -0.5_rk*R/sqrt(3.0_rk)
  end function initial

  ! Optional properties after the required ones
  subroutine set_optional(pt,integrator,isa_update)
    type(point_ty), intent(inout) :: pt
    real(rk), intent(in) :: integrator, isa_update
    integer :: n

    n = merge(8, 7, index(pt%name,'ISA') > 0)
    pt%props(pt%nprops+1:pt%nprops+n) = DEFAULT(1:n)
    pt%props(pt%nprops+6) = integrator
    if (n == 8) pt%props(pt%nprops+8) = isa_update
    pt%nprops = pt%nprops + n
  end subroutine set_optional

  subroutine advance(pt,dstran)
    type(point_ty), intent(inout) :: pt
    real(rk), intent(in) :: dstran(6)
    real(rk) :: d(pt%ntens,pt%ntens), v(6), w(6), sse, spd, scd, rpl, drpldt, I(3,3)
    integer :: n

    external :: umat

    n = pt%ntens
    sse = 0.0_rk ; spd = 0.0_rk ; scd = 0.0_rk
    I = reshape([1.0_rk,0.0_rk,0.0_rk, 0.0_rk,1.0_rk,0.0_rk, 0.0_rk,0.0_rk,1.0_rk],[3,3])
    call umat(pt%stress,pt%statev,d,sse,spd,scd,rpl,v,w,drpldt,[0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],dstran, &
              [0.0_rk,0.0_rk],1.0_rk,0.0_rk,0.0_rk,[0.0_rk],[0.0_rk],pt%name,3,n-3,n,pt%nstatv,pt%props,pt%nprops, &
              [0.0_rk,0.0_rk,0.0_rk],I,pt%pnewdt,1.0_rk,I,I,7,3,1,1,[1,1,0,0],pt%kinc)
    pt%ddsdde(1:n,1:n) = d
  end subroutine advance

end module point_


program verify
  use precision_, only: rk
  use point_
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none

  character(3), parameter :: MODELS(3) = ['IGS','ISA','GIS']
  character(20) :: mode
  integer :: i

  call get_command_argument(1,mode)
  select case (mode)
    case ('')
      do i = 1, 3
        call check_interface(MODELS(i))
        call check_small_increments(MODELS(i))
      end do
      call check_isa_update()
      call check_singular_states()
      call check_rotation()
    case ('path')
      call path()
    case default
      call incorrect_input(mode)
  end select

  contains

  subroutine require(condition,message)
    logical, intent(in) :: condition
    character(*), intent(in) :: message

    if (condition) return
    write(*,*) 'FAILED ', message
    error stop 1
  end subroutine require


  subroutine check_interface(model)
    character(3), intent(in) :: model
    type(point_ty) :: a, b, c
    real(rk) :: de(6)
    integer :: k

    ! CalculiX evaluates the initial stiffness with kinc = 0
    a = initial(model) ; b = a
    b%kinc = 0
    call advance(b,[0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk])
    call require(all(b%stress == a%stress) .and. all(b%statev == a%statev), model//' kinc = 0 changes the state')
    call require(all([(b%ddsdde(k,k) > 0.0_rk, k=1,6)]), model//' initial stiffness')

    ! upper case name, explicitly specified default values, plane strain
    a = initial(model) ; b = a ; c = a
    b%name = 'HYPO-'//model
    call set_optional(b,DEFAULT(6),DEFAULT(8))
    c%ntens = 4
    de = [0.3e-5_rk, -1.0e-5_rk, 0.0_rk, 0.5e-5_rk, 0.0_rk, 0.0_rk]
    do k = 1, 200
      if (k == 120) de = -de
      call advance(a,de) ; call advance(b,de) ; call advance(c,de)
    end do
    call require(all(a%stress == b%stress) .and. all(a%statev == b%statev), model//' upper case or default values')
    call require(maxval(abs(a%stress-c%stress)) < 1.0e-9_rk, model//' plane strain')
    call require(a%pnewdt == 1.0_rk, model//' cutback without reason')

    ! rejected increment: state unchanged, smaller increment requested
    b = a
    de(1) = ieee_value(1.0_rk,ieee_quiet_nan)
    call advance(b,de)
    call require(all(b%stress == a%stress) .and. all(b%statev == a%statev) .and. b%pnewdt == 0.25_rk, model//' cutback')
    b%pnewdt = 0.1_rk
    call advance(b,de)
    call require(b%pnewdt == 0.1_rk, model//' smaller cutback of the host is overwritten')
    b%pnewdt = -1.0_rk        ! initial value of CalculiX
    call advance(b,de)
    call require(b%pnewdt == 0.25_rk, model//' cutback in CalculiX')
    write(*,*) 'PASS interface ', model
  end subroutine check_interface


  ! The secant stiffness of an increment does not depend on its size for small increments
  subroutine check_small_increments(model)
    character(3), intent(in) :: model
    type(point_ty) :: pt
    real(rk) :: direction(6), secant(3), reference(3), size
    integer :: integrator, update, k, s

    do integrator = 1, 2
    do update = merge(0, 1, model == 'ISA'), 1
      do s = -1, 1, 2         ! continued compression and extension
        direction = real(s,kind=rk)*[1.0_rk, 1.0_rk, 1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk]
        do k = 0, 5
          size = 10.0_rk**(-6-k)
          pt = initial(model)
          call set_optional(pt,real(integrator,kind=rk),real(update,kind=rk))
          call advance(pt,size*direction)
          secant = (pt%stress(1:3)+100.0_rk)/size
          if (k == 0) reference = secant
          call require(maxval(abs(secant/reference-1.0_rk)) < 0.03_rk, model//' stiffness of small increments')
        end do
      end do
    end do
    end do
    write(*,*) 'PASS small increments ', model
  end subroutine check_small_increments


  ! Implicit update of Hypo-ISA: yield condition, bounding surfaces and continuity of the stress
  subroutine check_isa_update()
    type(point_ty) :: pt, start
    real(rk) :: de(6), h(6), c(6), jump(0:1), previous, R
    integer :: k, j, update

    R = 0.0001_rk
    start = initial('ISA')
    start%props(11) = 0.2_rk ; start%props(16) = 15.0_rk     ! beta_h0 and beta_hmax of a fine sand
    call set_optional(start,1.0_rk,1.0_rk)

    pt = start
    do k = 1, 2000
      de = 1.0e-6_rk*[real(mod(k/70,3)-1,kind=rk), real(mod(k/110,2),kind=rk)-0.6_rk, -0.5_rk, &
                      real(mod(k/90,3)-1,kind=rk), 0.7_rk, real(mod(k/130,2),kind=rk)-0.5_rk]
      call advance(pt,de)
      h = pt%statev(3:8) ; c = pt%statev(9:14)
      call require(norm(h) <= R*(1.0_rk+1.0e-10_rk) .and. norm(c) <= 0.5_rk*R*(1.0_rk+1.0e-10_rk) .and. &
                   norm(h-c) <= 0.5_rk*R*(1.0_rk+1.0e-10_rk), 'ISA surfaces')
    end do

    ! one increment of increasing size
    do update = 0, 1
      jump(update) = 0.0_rk
      previous = -100.0_rk
      do j = 1, 3000
        pt = start
        pt%props(pt%nprops) = real(update,kind=rk)
        call advance(pt,1.0e-7_rk*real(j,kind=rk)*[0.35_rk, -1.0_rk, 0.0_rk, 0.05_rk, 0.0_rk, 0.0_rk])
        jump(update) = max(jump(update), abs(pt%stress(2)-previous))
        previous = pt%stress(2)
      end do
    end do
    call require(jump(1) < 0.05_rk, 'stress jumps with the implicit update')
    call require(jump(0) > jump(1), 'explicit update')
    write(*,'(a,2(f0.4,a))') ' PASS implicit update, largest change of the stress between two increments ', jump(1), &
                             ' kPa (explicit ', jump(0), ' kPa)'
  end subroutine check_isa_update


  ! States in which the hardening rule of Hypo-ISA becomes singular and the intergranular strain jumps. The adaptive
  ! scheme must not request a cutback with the implicit update. Columns: h/R, c/R and strain increment/R
  subroutine check_singular_states()
    type(point_ty) :: pt
    real(rk), parameter :: R = 0.00014_rk
    real(rk), parameter :: STATES(18,5) = 0.01_rk*reshape([ &
      63.0_rk, 11.0_rk,-34.0_rk, 31.0_rk,-66.0_rk,-60.0_rk, 31.0_rk,  5.0_rk,-17.0_rk, 15.0_rk,-33.0_rk,-30.0_rk, &
       5.0_rk, -2.0_rk, -5.0_rk, 20.0_rk,-14.0_rk,  4.0_rk, &
      19.0_rk, 29.0_rk, 10.0_rk,-42.0_rk,-83.0_rk,-75.0_rk,  9.0_rk, 14.0_rk,  4.0_rk,-19.0_rk,-38.0_rk,-34.0_rk, &
     -12.0_rk,  8.0_rk,-26.0_rk,149.0_rk,-51.0_rk, 92.0_rk, &
     -74.0_rk, -9.0_rk,  7.0_rk,-55.0_rk, 40.0_rk,-16.0_rk,-34.0_rk, -6.0_rk,  8.0_rk,-24.0_rk, 16.0_rk, -1.0_rk, &
      65.0_rk, 32.0_rk, 53.0_rk, 55.0_rk,-41.0_rk,-199.0_rk, &
      -8.0_rk, 38.0_rk,-56.0_rk, 21.0_rk,-86.0_rk,  7.0_rk, -3.0_rk, 27.0_rk,-28.0_rk, 11.0_rk,-37.0_rk,  3.0_rk, &
       3.0_rk, 38.0_rk, 63.0_rk,111.0_rk, 40.0_rk,-26.0_rk, &
     -30.0_rk,-17.0_rk,-63.0_rk,-13.0_rk,-46.0_rk, 34.0_rk,-19.0_rk,-10.0_rk,-30.0_rk, -9.0_rk, -7.0_rk, 28.0_rk, &
     -13.0_rk,-15.0_rk, 13.0_rk, 97.0_rk,  9.0_rk, 15.0_rk], [18,5])
    integer :: k

    do k = 1, 5
      pt = initial('ISA')
      pt%props(9:16) = [5.0_rk, R, 0.2_rk, 5.0_rk, 16.7_rk, 0.018_rk, 1000.0_rk, 15.0_rk]     ! Karlsruhe fine sand
      call set_optional(pt,2.0_rk,1.0_rk)
      pt%statev(3:8) = R*STATES(1:6,k) ; pt%statev(9:14) = R*STATES(7:12,k)
      call advance(pt,R*STATES(13:18,k))
      call require(pt%pnewdt == 1.0_rk .and. all(abs(pt%stress) < 1.0e3_rk), 'cutback at a singular state of Hypo-ISA')
    end do
    write(*,*) 'PASS singular states of the hardening rule'
  end subroutine check_singular_states


  ! Vertical compression to full mobilisation, then the direction of the strain rotates by 40 degrees and back. The
  ! reference is an independent integration of the rate equations with a viscosity of 1e-5. It is the same for 3e-5
  subroutine check_rotation()
    type(point_ty) :: pt
    real(rk), parameter :: R = 0.00014_rk, PI = acos(-1.0_rk), REFERENCE = 62.3_rk
    real(rk) :: angle, p(0:1)
    integer :: k, n, fine

    do fine = 0, 1
      pt = initial('ISA')
      pt%props(9:16) = [5.0_rk, R, 0.2_rk, 5.0_rk, 16.7_rk, 0.018_rk, 1000.0_rk, 15.0_rk]     ! Karlsruhe fine sand
      pt%props(1:8) = [33.1_rk, 4.0e6_rk, 0.27_rk, 0.677_rk, 1.054_rk, 1.212_rk, 0.14_rk, 2.5_rk]
      call set_optional(pt,1.0_rk,1.0_rk)
      pt%stress(1:3) = [-25.0_rk, -25.0_rk, -50.0_rk]
      pt%statev(1) = 0.75_rk
      pt%statev(3:14) = 0.0_rk ; pt%statev(5) = -0.9_rk*R ; pt%statev(11) = -0.45_rk*R
      n = 5**fine
      do k = 1, 588*n
        angle = 40.0_rk*PI/180.0_rk * sin( PI*real(max(k-28*n,0),kind=rk)/real(560*n,kind=rk) )
        call advance(pt, 5.0e-6_rk/real(n,kind=rk)*[sin(angle), 0.0_rk, -cos(angle), 0.0_rk, 0.0_rk, 0.0_rk])
      end do
      p(fine) = -sum(pt%stress(1:3))/3.0_rk
    end do
    call require(all(abs(p-REFERENCE) < 0.1_rk), 'rotation of the strain direction')
    write(*,'(a,2f7.2,a,f6.1,a)') ' PASS rotation of the strain direction, mean pressure', p, ' kPa, reference', REFERENCE, ' kPa'
  end subroutine check_rotation


  pure real(rk) function norm(a)
    real(rk), intent(in) :: a(6)

    norm = sqrt( sum(a(1:3)**2) + 0.5_rk*sum(a(4:6)**2) )
  end function norm


  subroutine path()
    type(point_ty) :: pt
    real(rk) :: turn(6), last(6)
    integer :: count, turns, i, k

    read(*,'(a)') pt%name
    read(*,*) pt%nprops, pt%nstatv, count, turns
    read(*,*) pt%props(1:pt%nprops)
    read(*,*) pt%stress
    read(*,*) pt%statev(1:pt%nstatv)
    last = 0.0_rk
    do i = 1, turns
      read(*,*) turn
      do k = 1, count
        call advance(pt,(turn-last)/real(count,kind=rk))
        call require(pt%pnewdt == 1.0_rk, 'cutback')
        pt%kinc = pt%kinc + 1       ! the reference state is initialised in the first increment
        write(*,'(7es22.14)') pt%stress, pt%statev(1)
      end do
      last = turn
    end do
  end subroutine path


  subroutine incorrect_input(mode)
    character(*), intent(in) :: mode
    type(point_ty) :: pt

    pt = initial('ISA')
    select case (mode)
      case ('name')   ; pt%name = 'HYPOPLASTICITY'
      case ('nprops') ; pt%nprops = 15
      case ('nstatv') ; pt%nstatv = 42
      case ('state')  ; pt%statev = 0.0_rk
    end select
    call advance(pt,[0.0_rk,0.0_rk,-1.0e-6_rk,0.0_rk,0.0_rk,0.0_rk])
  end subroutine incorrect_input

end program verify
