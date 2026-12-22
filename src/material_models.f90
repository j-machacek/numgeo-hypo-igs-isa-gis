!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!                                          numgeo
!                          Copyright (C) 2026 Jan Machacek
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 11.04.2026
!
! DESCRIPTION:
!> Expose constitutive model implementations of numgeo to the Abaqus user subroutine UMAT. 
!> The implementation is designed to be flexible and allows to easily add new constitutive models 
!> as well as optional properties for the integration scheme and projection on the yield surface. 
!
!> The following models are currently exposed (the name of the material has to contain the identifier, upper or lower case):
!
!>  identifier  required constants  state variables  documentation
!>  Hypo-IGS    13                  43               https://j-machacek.github.io/numgeo/reference/material/mechanical/hypoplasticity_igs.html
!>  Hypo-ISA    16                  43               https://j-machacek.github.io/numgeo/reference/material/mechanical/hypoplasticity_isa.html
!>  Hypo-GIS    18                  45               https://j-machacek.github.io/numgeo/reference/material/mechanical/hypoplasticity_gis.html
!
!> The required constants can be followed by the optional properties of numgeo, in the order given below. Omitted
!> properties keep their default value:
!
!>  1 min_pressure    0.01  minimum mean effective stress (positive = compression)
!>  2 phantom_E       0     phantom elasticity: Young's modulus
!>  3 phantom_nu      0.45  phantom elasticity: Poisson's ratio
!>  4 projection_dev  0     projection on the Matsuoka-Nakai surface: 0 = inactive, 1 or 2 = pseudostress, >= 5 = friction angle (degree)
!>  5 bulk_water      0     bulk modulus of water for locally undrained conditions
!>  6 integrator      1     1 = Forward Euler, 2 = Euler Richardson
!>  7 projection_iso  0     projection on the Bauer curve: 0 = inactive, 1 = active
!>  8 isa_update      1     Hypo-ISA only, update of the intergranular strains: 0 = explicit, 1 = implicit return mapping
!
!>### History
!>* 11.04.2026, J. Machacek - Initial version
!>* 12.04.2026, M. Tafili - Added ISA and GIS
!>* 12.04.2026, J. Machacek - Correct typos and broken linnks
!>* 22.12.2026, J. Machacek - CalculiX: upper case names, stiffness queries and error handling of the host. Optional properties
!>                            can be specified, failed stress updates request a smaller increment. The implicit update is
!>                            the default for Hypo-ISA

!
! Abaqus and CalculiX user subroutine for constitutive models
!
  
subroutine umat(stress,statev,ddsdde,sse,spd,scd,rpl,ddsddt,drplde,drpldt, &
                stran,dstran,time,dtime,temp,dtemp,predef,dpred,cmname,&
                ndi,nshr,ntens,nstatev,props,nprops,coords,drot,pnewdt,&
                celent,dfgrd0,dfgrd1,noel,npt,layer,kspt,kstep,kinc)
      
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

  ! For compatibility with numgeo
  use precision_, only: rk, ik
  use umat_host_, only: fatal
  use material_hypoplasticity_isa_igs_gis_, only: hypoplasticity_isa_igs_gis
  
  implicit none
  
  character(80), intent(in) :: cmname
  
  integer, intent(in) :: ntens,nstatev,nprops,ndi,nshr,noel,npt,layer,kspt,kstep(*),kinc
 
  real(rk), intent(in) :: dtime,temp,dtemp,celent
  real(rk), intent(in) :: stran(ntens),dstran(ntens),time(2),predef(*),dpred(*), &
                          props(nprops),coords(3),drot(3,3),dfgrd0(3,3),dfgrd1(3,3)
  real(rk), intent(inout) :: stress(ntens),statev(nstatev),sse,spd,scd,pnewdt
  real(rk), intent(out) :: ddsdde(ntens,ntens),rpl,ddsddt(ntens),drplde(ntens),drpldt

  ! For compatibility with numgeo
  character(80) :: model                    ! string for identifying the material model to be called
  character(3) :: ISmode                    ! intergranular strain extension
  integer(ik) :: nreq                       ! number of required properties (parameters) for the constitutive model
  integer(ik) :: nstat                      ! number of state variables of the constitutive model
  integer(ik) :: noptprops                  ! number of optional properties (parameters) for the constitutive model
  real(rk) :: opt_props(8)                  ! array for optional properties (parameters) for the constitutive model
  logical :: request_cutback                ! variable allowing the constitutive model to request a cutback (in global iteration)

  real(rk) :: stress_trial(ntens), statev_trial(nstatev)
  integer :: i

  ! no thermal coupling, the energies are not evaluated
  rpl = 0.0_rk ; ddsddt = 0.0_rk ; drplde = 0.0_rk ; drpldt = 0.0_rk
  ddsdde = 0.0_rk

  !
  ! Evaluate material model identifier. Abaqus and CalculiX pass the name in upper case
  !
  
  model = adjustl(cmname)
  do i = 1, len_trim(model)
    if (model(i:i) >= 'a' .and. model(i:i) <= 'z') model(i:i) = achar(iachar(model(i:i))-32)
  end do
  
  if (index(model,'HYPO-IGS') > 0) then
    ISmode = 'IGS' ; nreq = 13 ; nstat = 43 ; noptprops = 7
  else if (index(model,'HYPO-ISA') > 0) then
    ISmode = 'ISA' ; nreq = 16 ; nstat = 43 ; noptprops = 8
  else if (index(model,'HYPO-GIS') > 0) then
    ISmode = 'GIS' ; nreq = 18 ; nstat = 45 ; noptprops = 7
  else
    call fatal('material model identifier not correct, use Hypo-IGS, Hypo-ISA or Hypo-GIS',model,noel,npt)
    return
  end if

  !
  ! Check the input
  !

  if (ndi /= 3 .or. nshr /= ntens-3 .or. (ntens /= 4 .and. ntens /= 6)) &
    call fatal('only for three-dimensional, axisymmetric and plane strain elements',model,noel,npt)

  if (nprops < nreq .or. nprops > nreq+noptprops) &
    call fatal('number of constants not correct (Hypo-IGS: 13 to 20, Hypo-ISA: 16 to 24, Hypo-GIS: 18 to 25)',model,noel,npt)

  if (nstatev < nstat) &
    call fatal('number of state variables not correct (Hypo-IGS and Hypo-ISA: 43, Hypo-GIS: 45)',model,noel,npt)

  if (.not. all(ieee_is_finite(props))) call fatal('constants are not finite',model,noel,npt)

  if (props(1) <= 0.0_rk .or. props(2) <= 0.0_rk .or. props(3) <= 0.0_rk .or. props(3) >= 1.0_rk) &
    call fatal('phi_c > 0, h_s > 0 and 0 < n < 1 required',model,noel,npt)

  if (props(4) <= 0.0_rk .or. props(5) <= props(4) .or. props(6) < props(5)) &
    call fatal('0 < e_d0 < e_c0 <= e_i0 required',model,noel,npt)

  if (props(merge(10,11,ISmode == 'ISA')) <= 0.0_rk) call fatal('R > 0 required',model,noel,npt)

  if (.not. all(ieee_is_finite(statev(1:nstat)))) call fatal('state variables are not finite',model,noel,npt)

  if (statev(1) <= 1e-2_rk .and. statev(43) == 0.0_rk) &
    call fatal('initial void ratio (state variable 1) or relative density (state variable 43) required',model,noel,npt)

  !
  ! Optional properties, default values
  !

  opt_props(1) = 1e-2_rk    ! minimum mean effective stress (positive = compression)
  opt_props(2) = 0.0_rk     ! phantom elasticity: youngs modulus
  opt_props(3) = 0.45_rk    ! phantom elasticity: poisson ratio
  opt_props(4) = 0.0_rk     ! projection on MN surface
  opt_props(5) = 0.0_rk     ! bulk modulus of water for locally undrained conditions
  opt_props(6) = 1.0_rk     ! integrator, 1 = Forward Euler, 2 = Euler Richardson
  opt_props(7) = 0.0_rk     ! projection on Bauer curve
  opt_props(8) = 1.0_rk     ! ISA only: update of the intergranular strains, 0 = explicit, 1 = implicit return mapping

  if (nprops > nreq) opt_props(1:nprops-nreq) = props(nreq+1:nprops)

  if (opt_props(1) <= 0.0_rk) call fatal('min_pressure > 0 required',model,noel,npt)
  if (opt_props(6) /= 1.0_rk .and. opt_props(6) /= 2.0_rk) call fatal('integrator has to be 1 or 2',model,noel,npt)
  if (opt_props(8) /= 0.0_rk .and. opt_props(8) /= 1.0_rk) call fatal('isa_update has to be 0 or 1',model,noel,npt)

  !
  ! Call the constitutive model. The model works on copies, a rejected or pure stiffness evaluation leaves the state unchanged
  !

  stress_trial = stress ; statev_trial = statev
  request_cutback = .not. ( all(ieee_is_finite(stress)) .and. all(ieee_is_finite(dstran)) )

  if (.not. request_cutback) then
    call hypoplasticity_isa_igs_gis(stress_trial,statev_trial,ddsdde,dstran,time,dtime,ntens,nstatev,props(1:nreq), &
                                    nreq,opt_props(1:noptprops),noptprops,noel,npt,kstep(1),max(1,kinc),ISmode,request_cutback)

    if (.not. ( all(ieee_is_finite(stress_trial)) .and. all(ieee_is_finite(statev_trial)) .and. &
                all(ieee_is_finite(ddsdde)) )) request_cutback = .true.
  end if

  if (request_cutback) then
    ! CalculiX passes a negative value if no other integration point requested a smaller increment
    if (.not. all(ieee_is_finite(ddsdde))) ddsdde = 0.0_rk
    if (pnewdt <= 0.0_rk .or. pnewdt > 0.25_rk) pnewdt = 0.25_rk
  else if (kinc > 0) then
    ! CalculiX evaluates the initial stiffness with kinc = 0
    stress = stress_trial ; statev = statev_trial
  end if
  
end subroutine umat 
