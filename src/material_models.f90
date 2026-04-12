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
!> The following models are currently exposed:
!
!>### History
!>* 11.04.2026, J. Machacek - Initial version
!>* 12.04.2026, M. Tafili - Added ISA and GIS
!>* 12.04.2026, J. Machacek - Correct typos and broken linnks

!
! Abaqus user subroutine for constitutive models
!
  
subroutine umat(stress,statev,ddsdde,sse,spd,scd,rpl,ddsddt,drplde,drpldt, &
                stran,dstran,time,dtime,temp,dtemp,predef,dpred,cmname,&
                ndi,nshr,ntens,nstatev,props,nprops,coords,drot,pnewdt,&
                celent,dfgrd0,dfgrd1,noel,npt,layer,kspt,kstep,kinc)
      
  ! For compatibility with numgeo
  use precision_, only: rk, ik
  use material_hypoplasticity_isa_igs_gis_, only: hypoplasticity_isa_igs_gis
  
  implicit none
  	
  character*80 cmname
	  
  integer :: ntens,nstatev,nprops,ndi,nshr,noel,npt,layer,kspt,kstep,kinc
	 
  real(rk) :: sse,spd,scd,rpl,drpldt,dtime,temp,dtemp,pnewdt,celent
	 
  real(rk) :: stress(ntens),statev(nstatev),ddsdde(ntens,ntens),ddsddt(ntens),drplde(ntens), &
              stran(ntens),dstran(ntens),time(2),predef(1),dpred(1), &
              props(nprops),coords(3),drot(3,3),dfgrd0(3,3),dfgrd1(3,3)

  ! For compatibility with numgeo
  character*50 :: model                     ! string for identifying the material model to be called
  integer(ik) :: noptprops                  ! number of optional properties (parameters) for the constitutive model
  real(rk), allocatable :: opt_props(:)     ! array for optional properties (parameters) for the constitutive model
  logical :: request_cutback                ! variable allowing the constitutive model to request a cutback (in global iteration)

  !
  ! Evaluate material model identifier and call corresponding constitutive model routine
  !
  
  model = trim(adjustl(trim(cmname)))
  
  if (index(model,'Hypo-IGS') > 0) then

    !
    ! Hypoplasticity with intergranular strain extension
    !
    
    ! Documentation of the required properties for the Hypo-IGS model can be found in the online numgeo documentation:
    ! https://j-machacek.github.io/numgeo/reference/material/mechanical/hypoplasticity_igs.html#hypo-igs
    
    if (nprops /= 13) then 
      write(*,*) 'Error: nprops not correct for Hypo-IGS model. required nprops = ', 13
      stop
    end if 
    
    if (nstatev /= 43) then 
      write(*,*) 'Error: nstatev not correct for Hypo-IGS model. required nstatev = ', 43
      stop
    end if 
    
    ! set optional properties
    noptprops = 7             ! number of optional constants (parameters) for the constitutive model
    allocate(opt_props(noptprops)) ; opt_props = 0.0_rk
    opt_props(1) = 1e-2_rk    ! minimum mean effective stress (positive = compression)
    opt_props(2) = 0.0_rk     ! phantom elasticity: youngs modulus
    opt_props(3) = 0.45_rk    ! phantom elasticity: poisson ratio
    opt_props(4) = 0.0_rk     ! cut off friction angle for projection on MN surface
    opt_props(5) = 0.0_rk     ! bulk modulus of water for locally undrained conditions
    opt_props(6) = 1.0_rk     ! integrator, 1 = Forward Euler, 2 = Euler Richardson
    opt_props(7) = 0.0_rk     ! cut off friction angle for projection on MN surface

    call hypoplasticity_isa_igs_gis(stress,statev,ddsdde,dstran,time,dtime,ntens,nstatev,props, &
                                    nprops,opt_props,noptprops,noel,npt,kstep,kinc,'IGS')
    
    
  elseif (index(model,'Hypo-GIS') > 0) then

    !
    ! Hypoplasticity with intergranular strain extension
    !
    
    ! Documentation of the required properties for the Hypo-GIS model can be found in the online numgeo documentation:
    ! https://j-machacek.github.io/numgeo/reference/material/mechanical/hypoplasticity_gis.html
    
    if (nprops /= 18) then 
      write(*,*) 'Error: nprops not correct for Hypo-GIS model. required nprops = ', 18
      stop
    end if 
    
    if (nstatev /= 45) then 
      write(*,*) 'Error: nstatev not correct for Hypo-GIS model. required nstatev = ', 45
      stop
    end if 
    
    ! set optional properties
    noptprops = 7             ! number of optional constants (parameters) for the constitutive model
    allocate(opt_props(noptprops)) ; opt_props = 0.0_rk
    opt_props(1) = 1e-2_rk    ! minimum mean effective stress (positive = compression)
    opt_props(2) = 0.0_rk     ! phantom elasticity: youngs modulus
    opt_props(3) = 0.45_rk    ! phantom elasticity: poisson ratio
    opt_props(4) = 0.0_rk     ! cut off friction angle for projection on MN surface
    opt_props(5) = 0.0_rk     ! bulk modulus of water for locally undrained conditions
    opt_props(6) = 1.0_rk     ! integrator, 1 = Forward Euler, 2 = Euler Richardson
    opt_props(7) = 0.0_rk     ! cut off friction angle for projection on MN surface

    call hypoplasticity_isa_igs_gis(stress,statev,ddsdde,dstran,time,dtime,ntens,nstatev,props, &
                                    nprops,opt_props,noptprops,noel,npt,kstep,kinc,'GIS')
    
  elseif (index(model,'Hypo-ISA') > 0) then

    !
    ! Hypoplasticity with intergranular strain extension
    !
    
    ! Documentation of the required properties for the Hypo-ISA model can be found in the online numgeo documentation:
    ! https://j-machacek.github.io/numgeo/reference/material/mechanical/hypoplasticity_isa.html
    
    if (nprops /= 16) then 
      write(*,*) 'Error: nprops not correct for Hypo-ISA model. required nprops = ', 16
      stop
    end if 
    
    if (nstatev /= 43) then 
      write(*,*) 'Error: nstatev not correct for Hypo-ISA model. required nstatev = ', 43
      stop
    end if 
    
    ! set optional properties
    noptprops = 7             ! number of optional constants (parameters) for the constitutive model
    allocate(opt_props(noptprops)) ; opt_props = 0.0_rk
    opt_props(1) = 1e-2_rk    ! minimum mean effective stress (positive = compression)
    opt_props(2) = 0.0_rk     ! phantom elasticity: youngs modulus
    opt_props(3) = 0.45_rk    ! phantom elasticity: poisson ratio
    opt_props(4) = 0.0_rk     ! cut off friction angle for projection on MN surface
    opt_props(5) = 0.0_rk     ! bulk modulus of water for locally undrained conditions
    opt_props(6) = 1.0_rk     ! integrator, 1 = Forward Euler, 2 = Euler Richardson
    opt_props(7) = 0.0_rk     ! cut off friction angle for projection on MN surface

    call hypoplasticity_isa_igs_gis(stress,statev,ddsdde,dstran,time,dtime,ntens,nstatev,props, &
                                    nprops,opt_props,noptprops,noel,npt,kstep,kinc,'ISA')
  else
	  
    write(*,*) ' '
    write(*,*) 'Error: material model identifier not correct.'
    write(*,*) ' '
    write(*,*) 'choose one of the following models:'
    write(*,*) 'Hypo-IGS'
    write(*,*) 'Hypo-ISA'
    write(*,*) 'Hypo-GIS'
    stop
	  
  end if
      
  return
  
end subroutine umat 
