!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!                                          numgeo
!                      Copyright (C) 2026 Jan Machacek, Patrick Staubach
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
!
! MODULE: material_hypoplasticity_isa_igs_gis_
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 13.07.2023
!
! DESCRIPTION:
!> Contains the hypoplastic constitutive model from [1] with three different intergranualr strain extensions.
!> 1) IGS: Intergranular Strain concept according to Niemunis & Herle [2]
!> 2) ISA: Intergranular Strain concept according to Fuentes et al. [3]
!> 3) GIS: Generalised Intergranular Strain concept according to Mugele et al. [4]
!
!> The implementation features the possibility to activate optional properties and to project the stress 
!> state on the yield surface (MN) and/or the isotropic stress limit curve (Bauer curve) according to [5]
!
!> Two integration schemes are currently implemented:
!> 1) Forward Euler
!> 2) Euler-Richardson with adaptive time incremenentation
!
!>### History
!>* 13.07.2023, J. Machacek - Initial version (ISA only)
!>* 21.05.2025, J. Machacek - Add optional properties and projection on MN
!>* 05.06.2025, M. Tafili - Add isotropic stress projection 
!>* 06.06.2025, J. Machacek - Work on iso stress projection +  add optional property for projection
!>* 14.08.2025, J. Machacek - Add IGS model, add IS aware max. subincrement size to Euler-Richardson
!>* 25.08.2025, J. Machacek - Added new state variable REL-DENSITY (also allows initialisation of void ratio for target rel. density)
!>* 16.10.2025, J. Machacek, L. Mugele - Added GIS support
!>* 02.09.2026, J. Machacek - Robustness overhaul: stage-state re-seeding, scale-invariant error control and
!>                            failure signalling in the Euler-Richardson scheme, , fixed undefined yield-surface normal in
!>                            the elastic branch of ISA, reinstated fd-consistency correction (sign-corrected for the mechanical convention), 
!>                            tr(T) singularity guards, determinant safeguard for the returned tangent, initialisation and bound fixes
!>* 17.10.2026, J. Machacek - Preserve fractional projection angles, guard hydrostatic MN states, and correct Bauer reference hardening
!>* 22.12.2026, J. Machacek - Implicit ISA return mapping, new default (ISA_UPDATE = 0: previous explicit update); keep the
!>                            strain direction of very small increments
!
! References for governing equations:
!
! [1] Wolffersdorff, P.-A. von, 1996. 
!     A hypoplastic relation for granular materials with a predefined limit state surface. 
!     Mechanics of Cohesive-frictional Materials 1, 251–271. 
!     https://doi.org/10.1002/(SICI)1099-1484(199607)1:3<251::AID-CFM13>3.0.CO;2-3
!
! [2] Niemunis, A., Herle, I., 1997. 
!     Hypoplastic model for cohesionless soils with elastic strain range. 
!     Mechanics of Cohesive-frictional Materials 2, 279–299. 
!     https://doi.org/10.1002/(SICI)1099-1484(199710)2:4<279::AID-CFM29>3.0.CO;2-8
!
! [3] Fuentes, W., Wichtmann, T., Gil, M., Lascarro, C., 2020. 
!     ISA-Hypoplasticity accounting for cyclic mobility effects for liquefaction analysis. 
!     Acta Geotechnica 15, 1513–1531. https://doi.org/10.1007/s11440-019-00846-2
!
! [4] Mugele, L., H.H. Stutz, and D. Mašín, 2024. 
!     ‘Generalized Intergranular Strain Concept and Its Application to Hypoplastic Models’. 
!     Computers and Geotechnics 173 (September): 106480. https://doi.org/10.1016/j.compgeo.2024.106480
!
! [5] Machacek, J., Tafili, M., Grandas-Tavera, C. E., 2026.
!     'Overshooting of hypoplastic models with intergranular strain: manifestation, implications and remedy'
!     International Journal for Numerical and Analytical Methods in Geomechanics
!
!=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~=~
module material_hypoplasticity_isa_igs_gis_
  use precision_, only: rk, ik
  implicit none

  public :: hypoplasticity_isa_igs_gis

  !
  ! material parameters
  !
  type material_properties_ty
    character(3) :: ISmode
    ! Hypoplasticity
    real(rk) :: phic
    real(rk) :: Mc
    real(rk) :: c
    real(rk) :: hs
    real(rk) :: n
    real(rk) :: ed0
    real(rk) :: ec0
    real(rk) :: ei0
    real(rk) :: alpha
    real(rk) :: beta
    real(rk) :: a
    ! IGS + ISA + GIS
    real(rk) :: R
    real(rk) :: mR
    real(rk) :: mT
    real(rk) :: beta_h0
    real(rk) :: ca
    real(rk) :: cz
    real(rk) :: beta_hmax
    real(rk) :: zmax
    real(rk) :: chiR
    real(rk) :: chi0
    real(rk) :: chi_max
    real(rk) :: comega
    real(rk) :: gammaome
    real(rk) :: gammachi
    contains
      procedure, pass(self) :: collect => material_collect_properties
  end type material_properties_ty

  type controls_ty
    real(rk) :: pmin                    ! minimum mean effective stress (positive = compression)
    real(rk) :: phantom_E               ! phantom elasticity: youngs modulus
    real(rk) :: phantom_nu              ! phantom elasticity: poisson ratio
    real(rk) :: phi_cut                 ! cut off friction angle for projection on MN surface
    real(rk) :: Kw                      ! bulk modulus of water for locally undrained conditions
    real(rk) :: FE_EPSTOL = 1e-6_rk     ! target strain subincrement (INTEGRATOR 1)
    real(rk) :: ERRTOL = 1.0e-4_rk      ! Error tolerance for Adaptive Euler scheme
    real(rk) :: ISA_YTOL = 1e-6_rk      ! tolerance for ISA-yield surface
    real(rk) :: JACOBI = 2              ! Jacobi evaluation (1: tangent at the end of the increment, 2: mean over subincrementation)
    integer(ik) :: MAX_NSUB = 50000_ik  ! Maximum number of subincrements
    integer(ik) :: INTEGRATOR           ! Integration scheme, 1 = Forward Euler, 2 = Euler Richardson
    integer(ik) :: proj_dev             ! stress projection on MN surface
    integer(ik) :: proj_iso             ! stress projection on Bauer curve
    integer(ik) :: ISA_UPDATE = 1_ik    ! update of h and c in ISA, 0 = explicit, 1 = implicit return mapping
    contains
      procedure, pass(self) :: collect => controls_collect_properties
  end type controls_ty
  
  type variables_ty
    real(rk) :: e
    real(rk) :: pw
    real(rk) :: eps_acc
    real(rk) :: Fm
    real(rk) :: fz
    real(rk) :: fb
    real(rk) :: fd
    real(rk) :: fd0
    real(rk) :: fe
    real(rk) :: fe0
    real(rk) :: fs
    real(rk) :: rho
    real(rk) :: eB0
    real(rk) :: pB
    real(rk) :: phi_mob
    real(rk) :: Dr
    real(rk) :: omega
    real(rk) :: S
    real(rk), dimension(:)  , allocatable :: h
    real(rk), dimension(:)  , allocatable :: c
    real(rk), dimension(:)  , allocatable :: z
    real(rk), dimension(:)  , allocatable :: N
    real(rk), dimension(:,:), allocatable :: L
    integer(ik) :: iproj
    contains
      procedure, pass(self) :: collect => state_variables_collect
      procedure, pass(self) :: to_matvar => state_variables_to_matvar
      procedure :: state_variables_add
      procedure :: state_variables_substract
      generic :: operator(+) => state_variables_add
      generic :: operator(-) => state_variables_substract
  end type variables_ty

  contains

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 01.12.2020
  !
  !> HCA constitutive model
  !
  !>### History
  !>* 13.07.2023, J. Machacek - Initial version (see note!)
  !>* 13.05.2024, J. Machacek - Removed coords from interface (unused)
  !>* 02.09.2026, J. Machacek - Added optional request_cutback; on integration failure or NaN the committed
  !>                            state is left untouched, the entry stress is restored and the elastic-range
  !>                            stiffness of the entry state is returned instead of a zero tangent
  !
  subroutine hypoplasticity_isa_igs_gis(stress,matvar,dds_dde,dstrain,time,dtime,ntens,nmatvar,props, &
                                    nprops,optprops,noptprops,ielem,igp,istep,iinc,ISmode,request_cutback)
    use precision_, only: rk, ik, ck
    use compatibility_numgeo_, only: norm_voigt_stress
    implicit none

    integer(ik), intent(in) :: ntens
    integer(ik), intent(in) :: ielem
    integer(ik), intent(in) :: istep
    integer(ik), intent(in) :: iinc
    integer(ik), intent(in) :: igp
    integer(ik), intent(in) :: nprops
    integer(ik), intent(in) :: noptprops
    integer(ik), intent(in) :: nmatvar
    real(rk), dimension(ntens,ntens), intent(out) :: dds_dde
    real(rk), dimension(ntens), intent(inout) :: stress
    real(rk), dimension(ntens), intent(in) :: dstrain
    real(rk), dimension(nmatvar), intent(inout) :: matvar
    real(rk), dimension(nprops), intent(in) :: props
    real(rk), dimension(noptprops), intent(in) :: optprops
    real(rk), dimension(2), intent(in) :: time
    real(rk), intent(in) :: dtime
    character(3), intent(in) :: ISmode
    logical, intent(out), optional :: request_cutback

    logical :: tension_cut
    logical :: integration_failed
    integer(ik) :: i, j
    real(rk), dimension(ntens,ntens) :: dT_dD_el
    real(rk), dimension(ntens,ntens) :: dT_dD_isa
    real(rk), dimension(ntens) :: T_el
    real(rk), dimension(ntens) :: T_hyp, T_hyp0
    real(rk) :: stress_norm
    
    type(material_properties_ty) :: mat
    type(variables_ty) :: sv, sv0
    type(controls_ty) :: ctrl
    type(controls_ty) :: ctrl_fallback
    
    mat%ISmode = ISmode
	
    dT_dD_el = 0.0_rk ; dT_dD_isa = 0.0_rk

    call mat%collect(props,nprops)
    call ctrl%collect(optprops,noptprops)
    call sv%collect(matvar,nmatvar,ntens,ISmode)
    sv0 = sv
    
    ! failure book-keeping: keep the committed (entry) stress
    integration_failed = .false.
    if (present(request_cutback)) request_cutback = .false.
    
    if (istep == 1 .and. iinc == 1) then
      ! If void ratio was not specified but relative density
      if (sv%e <= 1e-2_rk .and. sv%Dr /= 0.0_rk) then
        sv%e = (mat%ec0-sv%Dr*(mat%ec0-mat%ed0)) * exp(-(-sum(stress(1:3))/mat%hs)**mat%n)
      end if
    end if
    
    T_el(1:ntens) = matvar(27:26+ntens)
    T_hyp = stress - T_el

    ! for locally undrained conditions, substract pore water pressure
    if (ctrl%Kw > 0.0_rk) T_hyp(1:3) = T_hyp(1:3) - sv%pw
    
    stress_norm = norm_voigt_stress(T_hyp,ntens)
    
    call enforce_min_pressure(T_hyp,ntens,ctrl,tension_cut)

    if (istep == 1 .and. iinc == 1) then
      ! Initialise the Bauer reference from the resolved void ratio and bounded hypoplastic stress.
      sv%eB0 = sv%e
      sv%pB = -sum(T_hyp(1:3))/3.0_rk
    end if

    if (ctrl%ISA_UPDATE /= 0 .and. ctrl%ISA_UPDATE /= 1) then
      write(*,*) 'ERROR in hypoplasticity_isa_igs_gis: unknown ISA update'
      stop
    end if

    T_hyp0 = T_hyp
    if (stress_norm /= 0.0_rk) then
      if (ctrl%INTEGRATOR == 1) then
        call forward_euler(T_hyp,dT_dD_isa,dstrain,dtime,ntens,sv,mat,ctrl,integration_failed)
      else if (ctrl%INTEGRATOR == 2) then
        call euler_richards(T_hyp,dT_dD_isa,dstrain,dtime,ntens,sv,mat,ctrl,integration_failed)
      else
        write(*,*) 'ERROR in hypoplasticity_isa_igs_gis: unknown integration method'
        stop
      end if
    else
        T_hyp = 0.0_rk
        dT_dD_isa = 0.0_rk
    end if

    if (any(isnan(T_hyp)) .or. any(isnan(dT_dD_isa))) integration_failed = .true.
    
    if (integration_failed) then
      ! The stress-point integration could not deliver a state within tolerance (or produced NaN).
      ! Restore the entry stress and the committed state variables, hand back the elastic-range stiffness mR*L 
      ! as a bounded fallback tangent and ask the global solver for a cutback.
      sv = sv0
      call update_hypoplasticity(mat,sv0,sv,T_hyp0,ntens)
      dds_dde = max(mat%mR,1.0_rk) * sv%L
      if (any(isnan(dds_dde))) then
        ! last resort (entry state itself inadmissible): bounded isotropic elasticity
        ctrl%phantom_E  = max( -100.0_rk*sum(T_hyp0(1:3)), 1.0_rk )
        ctrl%phantom_nu = 0.3_rk
        T_el = 0.0_rk ; dds_dde = 0.0_rk
        call phantom_elasticity(ctrl,ntens,0.0_rk*dstrain,T_el,dds_dde)
      end if
      if (present(request_cutback)) request_cutback = .true.
      return
    end if
    
    sv%phi_mob = get_mobilised_friction_angle(T_hyp,ntens)
    
    ! for locally undrained simulations we need to account for the contribution to the jacobian
    if (ctrl%Kw > 0.0_rk) then
      sv%pw = sv%pw - ctrl%Kw * sum(dstrain(1:3))*(1.0_rk+sv%e)/sv%e
      do i = 1, 3
        do j = 1, 3
          dT_dD_isa(i,j) = dT_dD_isa(i,j) + (1.0_rk+sv%e)/sv%e*ctrl%Kw
        end do
      end do
      T_hyp(1:3) = T_hyp(1:3) + sv%pw
    end if

    ! The phantom elasticity was adopted from the implementation of W. Fuentes
    ! However, we offer the possibility to
    ! (1) turn it off
    ! (2) activate it only for mean effective stress falling below a limit
    ! (3) deactivate it again if the mean effective stress is larger as this limit
    T_el = 0.0_rk
    if (abs(sum(T_hyp(1:3)))/3.0_rk <= ctrl%pmin) then
      ! elastic (phantom) elastic stress evolves
      if (ctrl%phantom_E > 1d-12) call phantom_elasticity(ctrl,ntens,dstrain,T_el,dT_dD_el)
    end if
     
    dds_dde = dT_dD_isa + dT_dD_el
    stress = T_hyp + T_el
	
    call regularize_tangent(dds_dde, ntens)

    call sv%to_matvar(matvar,nmatvar,ntens,ISmode)
    matvar(27:26+ntens) = T_el(1:ntens)
    matvar(33:32+ntens) = T_hyp(1:ntens)
       
  end subroutine hypoplasticity_isa_igs_gis


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 13.07.2023
  !
  !> Forward Euler integration of the constitutive equations
  !
  !>### History
  !>* 13.07.2023, J. Machacek - Initial version
  !>* 14.08.2025, J. Machacek - Add IGS model
  !>* 07.01.2025, J. Machacek - update_IGS/ISA/GIS now return stress increments directly
  !>* 02.09.2026, J. Machacek - Flag insufficient subincrement resolution (MAX_NSUB saturation) via 'failed'
  !>* 22.12.2026, J. Machacek - Keep the strain direction of very small subincrements
  !
  subroutine forward_euler(T,dT_dD,dD,dtime,ntens,sv,mat,ctrl,failed)
    use precision_, only: rk, ik
    use compatibility_numgeo_, only: stress_voigt_to_tensor, roscoe_pq, macaulay, unit_voigt_strain, norm_voigt_strain
    implicit none

    integer(ik), intent(in) :: ntens
    real(rk), dimension(ntens,ntens), intent(inout) :: dT_dD
    real(rk), dimension(ntens), intent(inout) :: T
    real(rk), dimension(ntens), intent(in) :: dD
    real(rk), intent(in) :: dtime

    type(material_properties_ty), intent(in) :: mat
    type(controls_ty), intent(in) :: ctrl
    type(variables_ty), intent(inout) :: sv
    logical, intent(out) :: failed
    
    real(rk), dimension(ntens,ntens) :: tmp_nxn
    real(rk), dimension(ntens,ntens) :: dT_dD_sub
    real(rk), dimension(ntens) :: dD_sub
    real(rk), dimension(ntens) :: dD_unit
    real(rk), dimension(ntens) :: dD_dt
    real(rk), dimension(ntens) :: T0, Thyp, dT_sub, dT_sub_hyp
    real(rk) :: dt, tmp, phi_cut, max_size

    integer isub, nsub

    type(variables_ty) :: sv0

    dT_dD = 0.0_rk

    ! Strain rate
    dD_dt = 0.0_rk
    if (dtime /= 0.0_rk) dD_dt = dD / dtime

    failed = .false.

    max_size = min( mat%R/10, ctrl%FE_EPSTOL )
    if ( norm_voigt_strain(dD,ntens)/max_size > real(ctrl%MAX_NSUB,kind=rk) ) then
      failed = .true.
      nsub = ctrl%MAX_NSUB
    else
      nsub = max( int(norm_voigt_strain(dD,ntens)/max_size), 1 )
    end if
    
    dD_sub = dD/real(nsub,kind=rk)
    dt = dtime/real(nsub,kind=rk)

    ! Unit strain rate
    dD_unit = strain_direction(dD_sub,ntens)

    subincrement_loop: do isub = 1, nsub

      T0 = T ; sv0 = sv

      call update_hypoplasticity(mat,sv0,sv,T0,ntens)
      
      if (mat%ISmode == 'ISA') then
        call update_isa(mat,ctrl,sv,sv0,T0,dD_sub,dD_unit,dD_dt,dt,ntens,dT_sub,dT_sub_hyp,dT_dD_sub)
      else if (mat%ISmode == 'IGS') then
        call update_igs(mat,ctrl,sv,sv0,T0,dD_sub,dD_unit,dD_dt,ntens,dT_sub,dT_sub_hyp,dT_dD_sub)
      else if (mat%ISmode == 'GIS') then
        call update_gis(mat,ctrl,sv,sv0,T0,dD_sub,dD_unit,ntens,dT_sub,dT_sub_hyp,dT_dD_sub)
      end if
      
      T = T0 + dT_sub
      Thyp = T0 + dT_sub_hyp
      
      if ( ctrl%proj_dev == 1 .or. ctrl%proj_dev == 2 ) then 
        ! mobilised friciton angle from update pseudo hypoplastic stress
        phi_cut = get_mobilised_friction_angle(Thyp, ntens)
      else
        phi_cut = ctrl%phi_cut
      end if
      
      sv%e = sv0%e + sum(dD_sub(1:3)) * (1.0_rk+sv0%e)
      
      ! project state if required (and projection is active)
      call project_on_bounds(T,T0,sv,sv%e-sv0%e,phi_cut,mat,ctrl,ntens)
      
      dT_dD = dT_dD + dT_dD_sub/real(nsub,kind=rk)

    end do subincrement_loop
    
  end subroutine forward_euler

  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 09.03.2023
  !
  !> Integrates the constitutive equations using a Euler-Richards integration scheme
  !
  !>### History
  !>* 05.01.2023, J. Machacek - Initial version
  !>* 14.08.2025, J. Machacek - Add IGS model, add IS aware max. subincrement size
  !>* 07.01.2025, J. Machacek - update_IGS/ISA/GIS now return stress increments directly
  !>* 02.09.2026, J. Machacek - Re-seed the stage states from the accepted state, scale-invariant relative error measure with an intergranular-strain safety net, 
  !>                            averaged substep tangent instead of the Richardson extrapolation of the operator
  !>* 22.12.2026, J. Machacek - Keep the strain direction of very small subincrements
  !>* 22.12.2026, J. Machacek - Implicit ISA update: a jump of the intergranular strain at a singular state does not
  !>                            request a cutback, use the smallest subincrement before giving up
  !
  subroutine euler_richards(T,dT_dD,dD,dtime,ntens,sv,mat,ctrl,failed)
    use precision_, only: rk, ik
    use compatibility_numgeo_, only: stress_voigt_to_tensor, roscoe_pq, macaulay, &
                    unit_voigt_strain, norm_voigt_strain, norm_voigt_stress, epsilon_
    implicit none
  
    integer(ik), intent(in) :: ntens
    real(rk), dimension(ntens,ntens), intent(inout) :: dT_dD
    real(rk), dimension(ntens), intent(inout) :: T
    real(rk), dimension(ntens), intent(in) :: dD
    real(rk), intent(in) :: dtime
    type(material_properties_ty), intent(in) :: mat
    type(controls_ty), intent(in) :: ctrl
    type(variables_ty), intent(inout) :: sv
    logical, intent(out) :: failed
    
    real(rk), dimension(ntens) :: T0, Tm, T1, T2, dT_sub, dT_sub_hyp
    real(rk), dimension(ntens) :: Thyp, Thyp1, Thyp2, Thypm
    real(rk), dimension(ntens) :: dD_dt, dD_sub, dD_unit
    real(rk), dimension(ntens,ntens) :: dT_dD_sub, dT_dD_sub1, dT_dD_subm, dT_dD_sub2
    real(rk), dimension(ntens,ntens) :: tmp_nxn
    
    real(rk) :: dh, dh_min, dh_max, h, dt, tmp, phi_cut
    integer(ik) :: iiter, nsteps
    integer(ik), parameter :: MAXITER = 25
    real(rk), parameter :: HTOL = 1.0e-3_rk   ! tolerance for the intergranular strain error (in units of R)
  
    type(variables_ty) :: sv0, sv1, sv2, svm, sv00
  
    ! scaling factor for the next stepsize, evaluated based on the ratio between error and tolerance
    real(rk) :: s
    real(rk) :: error, error_T
  
    logical :: tension_cut
    logical :: success
    logical :: forced
  
    ! initialize
    success = .false. ; forced  = .false. ; failed  = .false.
    nsteps  = 0
    dT_dD  = 0.0_rk
    
    ! Strain rate
    dD_dt = 0.0_rk
    if (dtime /= 0.0_rk) dD_dt = dD / dtime

    T0 = T ; sv0 = sv ; sv1 = sv0 ; sv2 = sv0 ; svm = sv0 ; sv00 = sv0
    Thyp = 0.0_rk ; Thyp1 = Thyp ; Thyp2 = Thyp ; Thypm = Thyp
  
    dh_min = 1e-5_rk
    dh = 0.01_rk
    h = 0.0_rk
  
    subincrement_loop: do while (h < 1.0_rk)

      nsteps = nsteps + 1
      if (nsteps > ctrl%MAX_NSUB) then
        failed = .true. ; exit subincrement_loop
      end if
  
      iteration_loop: do iiter = 1, MAXITER
  
        success = .false.
  
        dt = dh * dtime / 2.0_rk
        dD_sub = dh * dD / 2.0_rk
        dD_unit = strain_direction(dD_sub,ntens)

        svm = sv0
        call update_hypoplasticity(mat,sv0,svm,T0,ntens)
        if (mat%ISmode == 'IGS') then
          call update_igs(mat,ctrl,svm,sv0,T0,dD_sub,dD_unit,dD_dt,ntens,dT_sub,dT_sub_hyp,dT_dD_subm)
        else if (mat%ISmode == 'ISA') then
          call update_isa(mat,ctrl,svm,sv0,T0,dD_sub,dD_unit,dD_dt,dt,ntens,dT_sub,dT_sub_hyp,dT_dD_subm)
        else if (mat%ISmode == 'GIS') then
          call update_gis(mat,ctrl,svm,sv0,T0,dD_sub,dD_unit,ntens,dT_sub,dT_sub_hyp,dT_dD_subm)
        end if
        Tm = T0 + dT_sub
        Thypm = T0 + dT_sub_hyp
        
        svm%e = sv0%e + sum(dD_sub(1:3)) * (1.0_rk+sv0%e)
        call enforce_min_pressure(Tm,ntens,ctrl,tension_cut)
  
        dt = dh * dtime
        dD_sub = dh * dD
        dD_unit = strain_direction(dD_sub,ntens)
        sv1 = sv0
        call update_hypoplasticity(mat,sv0,sv1,T0,ntens)
        if (mat%ISmode == 'IGS') then
          call update_igs(mat,ctrl,sv1,sv0,T0,dD_sub,dD_unit,dD_dt,ntens,dT_sub,dT_sub_hyp,dT_dD_sub1)
        else if (mat%ISmode == 'ISA') then
          call update_isa(mat,ctrl,sv1,sv0,T0,dD_sub,dD_unit,dD_dt,dt,ntens,dT_sub,dT_sub_hyp,dT_dD_sub1)
        else if (mat%ISmode == 'GIS') then
          call update_gis(mat,ctrl,sv1,sv0,T0,dD_sub,dD_unit,ntens,dT_sub,dT_sub_hyp,dT_dD_sub1)
        end if
        T1 = T0 + dT_sub
        Thyp1 = T0 + dT_sub_hyp
        
        sv1%e = sv0%e + sum(dD_sub(1:3)) * (1.0_rk+sv0%e)
        call enforce_min_pressure(T1,ntens,ctrl,tension_cut)
        
        dt = dh * dtime / 2.0_rk
        dD_sub = dh * dD / 2.0_rk
        dD_unit = strain_direction(dD_sub,ntens)
        sv2 = svm
        call update_hypoplasticity(mat,svm,sv2,Tm,ntens)
        if (mat%ISmode == 'IGS') then
          call update_igs(mat,ctrl,sv2,svm,Tm,dD_sub,dD_unit,dD_dt,ntens,dT_sub,dT_sub_hyp,dT_dD_sub2)
        else if (mat%ISmode == 'ISA') then
          call update_isa(mat,ctrl,sv2,svm,Tm,dD_sub,dD_unit,dD_dt,dt,ntens,dT_sub,dT_sub_hyp,dT_dD_sub2)
        else if (mat%ISmode == 'GIS') then
          call update_gis(mat,ctrl,sv2,svm,Tm,dD_sub,dD_unit,ntens,dT_sub,dT_sub_hyp,dT_dD_sub2)
        end if
        T2 = Tm + dT_sub
        Thyp2 = Thypm + dT_sub_hyp
        
        sv2%e = svm%e + sum(dD_sub(1:3)) * (1.0_rk+svm%e)
        call enforce_min_pressure(T2,ntens,ctrl,tension_cut)
        
        ! relative (scale-invariant) error measure:
        error_T = norm_voigt_stress(T2-T1,ntens) / max( norm_voigt_stress(T2,ntens), norm_voigt_stress(T0,ntens), 1.0e-30_rk )
        error = error_T
  
        if (mat%R > 0.0_rk) then
          error = max( error, ctrl%ERRTOL/HTOL * norm_voigt_strain(sv2%h-sv1%h,ntens)/mat%R )
        end if
  
        if (isnan(error)) then
          failed = .true. ; exit subincrement_loop
        end if
  
        if (error == 0.0_rk) s = 5.0_rk
        if (error > 0.0_rk) s = min(5.0_rk,0.9_rk*sqrt(ctrl%ERRTOL/error))
  
        if (error <= ctrl%ERRTOL .or. dh <= dh_min) then
          forced  = (error > ctrl%ERRTOL)
          success = .true. ; exit iteration_loop
        end if
  
        dh = max(0.1_rk,s) * dh
  
      end do iteration_loop    
      
      if ( .not. success ) then
        ! if error tolerance was not met, retry with half the increment size
        dh = dh / 2.0_rk
        ! implicit ISA update: the error decides at the smallest size, see below
        if (mat%ISmode == 'ISA' .and. ctrl%ISA_UPDATE == 1) dh = max(dh,dh_min)
        if (dh < dh_min) then
          failed = .true. ; exit subincrement_loop
        end if
        cycle
      end if
  
      ! update state
      if ( .not. forced ) then
        ! regular acceptance: local Richardson extrapolation (2nd order accurate)
        T = 2.0_rk * T2 - T1
        if ( ctrl%proj_dev == 1 .or. ctrl%proj_dev == 2 ) Thyp = 2.0_rk * Thyp2 - Thyp1
        sv = sv2 + sv2 - sv1
      else
        ! forced acceptance at dh = dh_min. 
        ! Use the branch-consistent two-half-step chain and escalate to a cutback request for excessive error.
        T = T2 ; sv = sv2
        if ( ctrl%proj_dev == 1 .or. ctrl%proj_dev == 2 ) Thyp = Thyp2

        ! The hardening rule of ISA can become singular if beta_hmax > 2. The intergranular strain then jumps
        ! for any size of the subincrement, whereas the stress is continuous. The return mapping defines the state behind
        ! the jump, a cutback would not remove it
        if (mat%ISmode == 'ISA' .and. ctrl%ISA_UPDATE == 1) error = error_T

        if (error > 100.0_rk*ctrl%ERRTOL) then
          failed = .true. ; exit subincrement_loop
        end if
      end if

      ! averaged substep tangent: the Richardson-extrapolated operator 2*K2 - K1 can turn
      ! indefinite, the mean of the two half-step operators does not
      dT_dD_sub = 0.5_rk * ( dT_dD_subm + dT_dD_sub2 )
      
      call enforce_bounds(sv,mat,ntens)
      
      ! void ratio (explicit at end of current substep)
      sv%e = sv0%e + sum(dh*dD(1:3)) * (1.0_rk+sv0%e)
      
      if ( ctrl%proj_dev == 1 .or. ctrl%proj_dev == 2 ) then 
        ! mobilised friciton angle from update pseudo hypoplastic stress
        phi_cut = get_mobilised_friction_angle(Thyp, ntens)
      else
        phi_cut = ctrl%phi_cut
      end if
      call project_on_bounds(T,T0,sv,sv%e-sv0%e,phi_cut,mat,ctrl,ntens)
      
      dT_dD = dT_dD + dh*dT_dD_sub
  
      ! save state
      T0 = T
      sv0 = sv
  
      ! update scaled time
      h = h + dh
  
      dh = max(0.2_rk,s) * dh
      
      dh = min( max(dh,dh_min) , 1.0_rk-h)
  
      if ( h >= 1.0_rk) exit subincrement_loop
  
    end do subincrement_loop
     
    if ( abs(h-1.0_rk) > 10.0_rk*epsilon_ ) then
      failed = .true.
      write(*,*) 'Hypo-' // mat%ISmode // ', Euler richardson did not converge'
    end if
  
  end subroutine euler_richards
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek
  !> date: 13.07.2023
  !
  !> Update Hypoplasticity
  !> This implementation deviates somewhat from the equations by W. Fuentes
  !> Modifications are:
  !> - if epor > eii -> special treatment taken von umat Niemunis
  !
  !>### History
  !>* 13.07.2023, J. Machacek - Initial version
  !>* 02.09.2026, J. Machacek - Guard tr(T) against a vanishing trace; reinstated the fd-consistency correction
  !
  subroutine update_hypoplasticity(mat,sv0,sv,T,ntens)
    use precision_, only: rk, ik
    use compatibility_numgeo_, only: unit_voigt_strain, unit_voigt_stress, norm_voigt_stress, norm_voigt_strain, &
                    voigt_double_contraction_strain, deviator => deviator_voigt, sq2, sq3,        &
                    stress_voigt_to_tensor, macaulay, I => Isym, delta => delta_3x3_voigt
    implicit none
    
    type(material_properties_ty), intent(in) :: mat
    type(variables_ty), intent(in) :: sv0
    type(variables_ty), intent(inout) :: sv
    real(rk), dimension(ntens), intent(in) :: T
    integer(ik), intent(in) :: ntens
    
    real(rk), dimension(ntens) :: devT
    real(rk), dimension(ntens) :: T_hat
    real(rk), dimension(ntens) :: devT_hat
    real(rk), dimension(ntens) :: rb
    real(rk), dimension(ntens) :: rbiso
    real(rk), dimension(ntens,1) :: rbiso2
    real(rk), dimension(1,ntens) :: rbiso2T
    real(rk), dimension(ntens,ntens) :: Isym
    real(rk) :: ed, ec, ei, ei2, e, mtd, fdq
    real(rk) :: rbiso_norm, cos3theta
    real(rk) :: gS
    real(rk) :: expBauer
    real(rk) :: trT

    e = sv0%e

    ! normalized T
    trT = sum(T(1:3))
    if (trT > -1.0e-10_rk) trT = -1.0e-10_rk
    T_hat = T / trT
    devT_hat = T_hat - delta(1:ntens)/3.0_rk

    devT = deviator(T,ntens)
    rb = devT / (-trT/3.0_rk)
    rbiso = rb / (sq2/sq3*mat%Mc)
    rbiso_norm = norm_voigt_stress(rbiso,ntens)
         
    ! Function F
    cos3theta = get_cos3theta(devT,ntens)
    gS = 2.0_rk*mat%c / ((1.0_rk+mat%c)-(1.0_rk-mat%c)*cos3theta)
    if (gS < mat%c) gS = mat%c
    if (gS > 1.0_rk) gS = 1.0_rk
    sv%Fm = 1.0_rk + (rbiso_norm/gS) * (gS-1.0_rk)

    ! Minimum, critical and maximum void ratio (Bauers law)
    expBauer = exp(-(-trT/mat%hs)**mat%n)
    ed = max(mat%ed0*expBauer, 1e-3_rk) ! we guard the limiting void ratios from cases where trT -> huge (e.g. locking)
    ec = max(mat%ec0*expBauer, 5e-3_rk) ! we guard the limiting void ratios from cases where trT -> huge (e.g. locking)
    ei = max(mat%ei0*expBauer, 1e-2_rk) ! we guard the limiting void ratios from cases where trT -> huge (e.g. locking)
    sv%Dr = ( ec - e ) / ( ec - ed )
    
    ! make sure that e does not fall below ed or surpasses ei
    if (e < ed) e = ed

    ! Barotropy factor fb
    sv%fb = (mat%hs/mat%n*(mat%ei0/mat%ec0)**mat%beta*(1.0_rk+ei)/ei*(-trT/mat%hs)**(1.0_rk-mat%n))    &
            * (3.0_rk+mat%a**2-mat%a*sq3*((mat%ei0-mat%ed0)/(mat%ec0-mat%ed0))**mat%alpha)**(-1.0_rk)
       
    ! Picnotropy factor fe and density factor fd
    sv%fe0 = (ec/e)**mat%beta
    sv%fd0 = ((e-ed)/(ec-ed))**mat%alpha
    
    ! correct fd to be consistent with the lower bound. Taken from umat Niemunis.
    if (sv%fd0 < 1.0_rk) then
      mtd = -ed/mat%hs * mat%n * (-trT/mat%hs)**(mat%n-1.0_rk)
      fdq = -( sq3*(1.0_rk+e) + mtd*sv%fb*sv%fe0*sq3*(3.0_rk+mat%a*mat%a) ) / (mtd*3.0_rk*sv%fb*sv%fe0*mat%a)
      sv%fd0  = sv%fd0 + (1.0_rk-sv%fd0)**4.0_rk * fdq
    end if
    
    !
    ! Effect of ISA
    !
    
    if (mat%ISmode == 'ISA') then
      sv%fe = sv%fe0 - macaulay(sv%fe0-1.0_rk) * sv0%fz
      sv%fd = sv%fd0 + macaulay(1.0_rk-sv%fd0) * sv0%fz
    else
      sv%fe = sv%fe0 ; sv%fd = sv%fd0 ; sv%fz = 0.0_rk
    end if
    sv%fs = sv%fb * sv%fe / ( (norm_voigt_stress(T_hat,ntens))**2 )
    
    rbiso2(:,1) = T_hat
    rbiso2T(1,:) = T_hat
    
    sv%L = ((sv%Fm**2)*I(1:ntens,1:ntens) + mat%a**2*(matmul(rbiso2,rbiso2T))) * sv%fs
    sv%N = sv%fd * sv%fs * mat%a * sv%Fm * (T_hat+devT_hat)
    
  end subroutine update_hypoplasticity
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek
  !> date: 13.07.2023
  !
  !> Update Intergranular Strain Anisotropy (ISA) 
  !
  !>### History
  !>* 13.07.2023, J. Machacek - Initial version
  !>* 07.01.2025, J. Machacek - Now return stress increments directly
  !>* 02.09.2026, J. Machacek - Yield-surface normal N is now defined in the elastic branch
  !>* 22.12.2026, J. Machacek - Optional implicit return mapping
  !
  subroutine update_isa(mat,ctrl,sv,sv0,T,dD,dD_unit,dD_dt,dtime,ntens,dT,dT_hyp,dT_dD)
    use precision_, only: rk, ik
    use compatibility_numgeo_, only: unit_voigt_strain, norm_voigt_strain, voigt_double_contraction_strain, &
                    stress_voigt_to_tensor, macaulay, roscoe_pq
    implicit none
    
    type(material_properties_ty), intent(in) :: mat
    type(controls_ty), intent(in) :: ctrl
    type(variables_ty), intent(inout) :: sv
    type(variables_ty), intent(in) :: sv0
    real(rk), dimension(ntens), intent(in) :: T
    real(rk), dimension(ntens), intent(in) :: dD
    real(rk), dimension(ntens), intent(in) :: dD_unit
    real(rk), dimension(ntens), intent(in) :: dD_dt
    real(rk), intent(in) :: dtime
    integer(ik), intent(in) :: ntens
    real(rk), dimension(ntens), intent(inout) :: dT
    real(rk), dimension(ntens), intent(inout) :: dT_hyp
    real(rk), dimension(ntens,ntens), intent(inout) :: dT_dD
    
    real(rk), dimension(ntens) :: N
    real(rk), dimension(ntens) :: h       ! intergranular strain h
    real(rk), dimension(ntens) :: h_unit  ! intergranular strain h
    real(rk), dimension(ntens) :: c_max   
    real(rk), dimension(ntens) :: c_bar
    real(rk), dimension(ntens) :: dD_rate ! strain rate used for the consistency parameter
    real(rk) :: dtime_eff                 ! time increment used for the consistency parameter
    real(rk) :: dD_norm
    real(rk) :: Ftrial
    real(rk) :: rho
    real(rk) :: betaR
    real(rk) :: dgamma_dt
    real(rk) :: ISA_YTOL
    real(rk) :: chi
    real(rk) :: p, q
    real(rk) :: yh
    real(rk) :: fh
    real(rk) :: w_el                      ! elastic fraction of the subincrement
    
    ! temporary variables
    real(rk), dimension(ntens,ntens) :: NxN
    real(rk), dimension(1,ntens)     :: tmp_1xn
    real(rk), dimension(ntens,1)     :: tmp_nx1
    real(rk), dimension(ntens)       :: tmp_n  
    real(rk) :: tmp, check1, check2, check3

    ! tolerance for correction
    ISA_YTOL = -ctrl%ISA_YTOL * mat%R

    call roscoe_pq(stress_voigt_to_tensor(T,ntens),p,q)
    
    dD_norm = norm_voigt_strain(dD,ntens)
    
    ! rate independence: the plastic update only depends on the product dgamma_dt*dtime = N:dD/(1+..).
    ! For a vanishing time increment (dD_dt = 0) a unit pseudo time is used, otherwise the plastic
    ! update would be switched off and h could leave the yield surface unbounded
    dD_rate = dD_dt ; dtime_eff = dtime
    if (dtime == 0.0_rk) then
      dD_rate = dD ; dtime_eff = 1.0_rk
    end if
    
    !
    ! ISA
    !

    h = sv0%h + dD
    
    ! Yield function
    Ftrial = norm_voigt_strain((h-sv0%c),ntens) - mat%R/2.0_rk
    
    if (Ftrial < 0.0_rk) then
      !
      ! Elastic
      !

      sv%h = h
      rho = 0.0_rk
      dT_dD = mat%mR * sv%L
      yh = 0.0_rk
      
      N = unit_voigt_strain((h-sv0%c),ntens)
      tmp_nx1(:,1) = sv%N
      tmp_1xn(1,:) = N
      tmp_1xn(1,4:ntens) = tmp_1xn(1,4:ntens)/2.0_rk ! stress-type
      NxN = matmul(tmp_nx1,tmp_1xn)
    
    else 
      !
      ! Plastic
      !
    
      w_el = 0.0_rk

      if (ctrl%ISA_UPDATE == 1) then

        call isa_return_mapping(mat%R,mat%beta_h0,mat%beta_hmax,sv0%h,sv0%c,dD,dD_unit,sv0%fz,ntens,sv%h,sv%c,N,w_el)

      else

        ! Normal to the yield surface N
        N = unit_voigt_strain((h-sv%c),ntens)
      
        ! check
        tmp_n = mat%R*N - sv0%h
        if (norm_voigt_strain(tmp_n,ntens) == 0.0_rk) tmp_n = N
    
        tmp_n = unit_voigt_strain(tmp_n,ntens)
        h_unit = unit_voigt_strain(sv%h,ntens)
        fh = abs(voigt_double_contraction_strain(tmp_n,h_unit,ntens))
      
        ! Eq. (33) in [1]
        betaR = mat%beta_hmax + (mat%beta_h0-mat%beta_hmax) * (1.0_rk-sv0%fz) * fh
    
        ! Projection of back-intergranular strain c_max
        c_max = mat%R / 2.0_rk * dD_unit
    
        ! Hardening function back-intergranular strain
        c_bar = (c_max-sv0%c)/mat%R * betaR
    
        ! Consistency parameter
        dgamma_dt = voigt_double_contraction_strain(N,dD_rate,ntens)
        tmp = voigt_double_contraction_strain(c_bar,N,ntens)
        dgamma_dt = dgamma_dt / (1.0_rk+tmp)
    
        ! UPDATE back intergranular strain
        sv%c = sv0%c + betaR/mat%R * (c_max-sv0%c) * dgamma_dt*dtime_eff / (1.0_rk+betaR/mat%R*dgamma_dt*dtime_eff)
    
        ! UPDATE intergranular strain
        tmp = dgamma_dt*dtime_eff/(mat%R/2.0_rk)
        sv%h = sv0%h + (dD-tmp*(sv0%h-sv%c)) / (1.0_rk+tmp)
    
        ! Normal to the yield surface N
        N = unit_voigt_strain((sv%h-sv%c),ntens)
    
        ! Back intergranular strain
        if (dgamma_dt /= 0.0_rk) sv%c = sv%h - mat%R/2.0_rk*N
    
        ! Some checks
        check1 = norm_voigt_strain(sv%c,ntens) - mat%R/2.0_rk
        check2 = voigt_double_contraction_strain(sv%c,dD_unit,ntens) - mat%R/2.0_rk
        check3 = norm_voigt_strain(sv%h,ntens) / mat%R
    
        ! Correction
        if (dgamma_dt /= 0.0_rk) then
          if ( (check1 >= ISA_YTOL) .or. (check2 >= ISA_YTOL) .or. (check3 >= (1.0_rk+ISA_YTOL)) ) then
            sv%c = mat%R/2.0_rk * unit_voigt_strain(sv%c,ntens)
            N = unit_voigt_strain((sv%h-sv%c),ntens)
            sv%h = sv%c + mat%R/2.0_rk*N
          end if
        end if
    
        N = unit_voigt_strain((sv%h-sv%c),ntens)

      end if
      
      ! Projected intergranular strain
      rho = 1.0_rk - norm_voigt_strain((mat%R*N-sv%h),ntens)/(2.0_rk*mat%R)
      if (rho > 1.0_rk) rho = 1.0_rk
      if (rho < 0.0_rk) rho = 0.0_rk
      
      ! Factor to reduce plastic accumulation
      chi = mat%chi0 + sv%eps_acc*(mat%chi_max-mat%chi0)
      yh = macaulay(voigt_double_contraction_strain(N,dD_unit,ntens)) * rho**chi
      
      ! Jacobian
      tmp_nx1(:,1) = sv%N
      tmp_1xn(1,:) = N
      tmp_1xn(1,4:ntens) = tmp_1xn(1,4:ntens)/2.0_rk ! stress-type
      NxN = matmul(tmp_nx1,tmp_1xn)
      
      dT_dD = (mat%mR+(1.0_rk-mat%mR)*yh) * (sv%L+(rho**chi)*NxN)

      ! Elastic response up to the yield surface (w_el = 0 for the explicit update)
      if (w_el > 0.0_rk) then
        dT_dD = w_el*mat%mR*sv%L + (1.0_rk-w_el)*dT_dD
        yh = (1.0_rk-w_el)*yh
      end if
    
    end if
    
    !
    ! stress increment
    !
    
    dT = matmul(dT_dD,dD)

    !
    ! Pseudo-Hypoplastic stress increment (mR = 1, rho = 1)
    !

    dT_hyp = 0.0_rk
    if ( ctrl%proj_dev == 1 .or. ctrl%proj_dev == 2 ) dT_hyp = matmul(sv%L+NxN,dD)
   
    !
    ! Cyclic mobility + Fabric
    !
    
    sv%eps_acc = sv0%eps_acc + (mat%ca/mat%R) * ((1.0_rk-yh)-sv0%eps_acc) * dD_norm
    sv%rho = rho
    
    sv%z = sv0%z + mat%cz * macaulay(q/p/(sv%fd0*mat%Mc*sv%Fm)-1.0_rk) * (mat%zmax*N-sv0%z) * dD_norm
    if (norm_voigt_strain(sv%z,ntens) >= mat%zmax) sv%z = mat%zmax * N

    sv%fz = macaulay(-voigt_double_contraction_strain(sv%z,N,ntens))
    if (sv%fz > 1.0_rk) sv%fz = 1.0_rk
    if (sv%fz < 0.0_rk) sv%fz = 0.0_rk
    
  end subroutine update_isa
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Implicit return mapping of the ISA model: integrates the evolution equations of the intergranular strain h
  !> and the back-intergranular strain c with a backward Euler step
  !>
  !>   h = h0 + dD - dgamma*N ,  c = (c0+a*cb)/(1+a) ,  a = beta*dgamma/R ,  N = (h-c)/||h-c|| ,  ||h-c|| = R/2
  !>
  !> where the hardening parameter beta is evaluated for the updated state. With db = R*N-h = R/2*N-c, eq. (33) of [3] is
  !>
  !>   fh = |db:h|/(||db||*||h||) = |(R/2)**2-||c||**2| / (||R/2*N-c||*||R/2*N+c||)
  !>
  !> All tensors enter by their scalar products only, normalised with R/2, which leaves one scalar equation for a.
  !> The smallest root is the one connected to the initial state. It is bracketed from below, starting from the
  !> lower bound given by beta >= beta_h0, and then refined by bisection and secant steps.
  !> c is a convex combination of c0 and cb, hence ||c|| <= R/2 and ||h|| <= R hold without a correction.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Initial version
  !
  subroutine isa_return_mapping(R,beta_h0,beta_hmax,h0,c0,dD,dD_unit,fz,ntens,h,c,N,w_el)
    use precision_, only: rk, ik
    use compatibility_numgeo_, only: voigt_double_contraction_strain
    implicit none

    real(rk), intent(in) :: R                          ! size of the elastic range
    real(rk), intent(in) :: beta_h0, beta_hmax         ! limits of the hardening parameter
    integer(ik), intent(in) :: ntens
    real(rk), dimension(ntens), intent(in) :: h0       ! intergranular strain at the beginning of the subincrement
    real(rk), dimension(ntens), intent(in) :: c0       ! back-intergranular strain at the beginning of the subincrement
    real(rk), dimension(ntens), intent(in) :: dD       ! strain subincrement
    real(rk), dimension(ntens), intent(in) :: dD_unit  ! direction of the strain subincrement
    real(rk), intent(in) :: fz
    real(rk), dimension(ntens), intent(out) :: h       ! updated intergranular strain
    real(rk), dimension(ntens), intent(out) :: c       ! updated back-intergranular strain
    real(rk), dimension(ntens), intent(out) :: N       ! normal to the yield surface at the end of the subincrement
    real(rk), intent(out) :: w_el                      ! elastic fraction of the subincrement

    integer(ik), parameter :: MAXITER = 10000
    real(rk), parameter :: TOL = 1.0e-12_rk

    real(rk), dimension(ntens) :: x0, xi, cn, m
    real(rk), dimension(6) :: s
    real(rk) :: half, a, a_low, a_high, f, f_low, f_high, ratio, t, dd2, xd
    integer(ik) :: iter

    half = R/2.0_rk

    x0 = (h0-c0)/half               ! relative intergranular strain at the beginning of the subincrement
    xi = x0 + dD/half               ! trial state
    cn = c0/half
    m  = dD_unit - cn               ! cb-c0, with cb = R/2*dD_unit

    ! Elastic fraction: ||x0+w_el*dD|| = 1
    dd2 = voigt_double_contraction_strain(dD/half,dD/half,ntens)
    xd  = voigt_double_contraction_strain(x0,dD/half,ntens)
    w_el = 0.0_rk
    if (dd2 > 0.0_rk) then
      w_el = 1.0_rk - min( voigt_double_contraction_strain(x0,x0,ntens) , 1.0_rk )
      w_el = ( -xd + sqrt(xd**2+dd2*w_el) ) / dd2
      w_el = max( 0.0_rk , min(w_el,1.0_rk) )
    end if

    s(1) = voigt_double_contraction_strain(xi,xi,ntens)
    s(2) = voigt_double_contraction_strain(xi,m,ntens)
    s(3) = voigt_double_contraction_strain(m,m,ntens)
    s(4) = voigt_double_contraction_strain(cn,cn,ntens)
    s(5) = voigt_double_contraction_strain(cn,m,ntens)
    s(6) = voigt_double_contraction_strain(xi,cn,ntens)

    a = 0.0_rk
    a_low = 0.0_rk ; f_low = sqrt(s(1)) - 1.0_rk

    if (f_low > 0.0_rk) then

      ! Bracket the smallest root. ratio = beta*(||xi-t*m||-1)/(2*a) is larger than one below the root
      a = f_low / ( 2.0_rk + 2.0_rk/max(min(beta_h0,beta_hmax),1.0e-3_rk) )
      do iter = 1, MAXITER      ! limited because of NaN in the initial state
        call isa_yield_condition(a,fz,beta_h0,beta_hmax,s,f,ratio)
        if (f <= 0.0_rk) exit
        a_low = a ; f_low = f
        a = a * min( max(sqrt(ratio),1.02_rk) , 1.3_rk )
      end do
      a_high = a ; f_high = f

      ! Refine
      do while (a_high-a_low > TOL*a_high)
        a = a_low + (a_high-a_low) * min( max( f_low/(f_low-f_high) , 0.01_rk ) , 0.99_rk )
        call isa_yield_condition(a,fz,beta_h0,beta_hmax,s,f,ratio)
        if (f > 0.0_rk) then
          a_low = a ; f_low = f
        else
          a_high = a ; f_high = f
        end if
        a = 0.5_rk*(a_low+a_high)
        call isa_yield_condition(a,fz,beta_h0,beta_hmax,s,f,ratio)
        if (f > 0.0_rk) then
          a_low = a ; f_low = f
        else
          a_high = a ; f_high = f
        end if
      end do
      a = a_high

    end if

    t = a/(1.0_rk+a)
    c = half * (cn+t*m)
    N = xi - t*m
    N = N / sqrt(voigt_double_contraction_strain(N,N,ntens))
    h = c + half*N

  end subroutine isa_return_mapping


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Yield condition f = ||xi-a/(1+a)*m|| - 1 - 2*a/beta of the ISA model as a function of a = beta*dgamma/R,
  !> with the hardening parameter beta, eq. (33) in [3], evaluated for the same state
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Initial version
  !
  pure subroutine isa_yield_condition(a,fz,beta_h0,beta_hmax,s,f,ratio)
    use precision_, only: rk
    implicit none

    real(rk), intent(in) :: a
    real(rk), intent(in) :: fz
    real(rk), intent(in) :: beta_h0, beta_hmax
    real(rk), dimension(6), intent(in) :: s   ! xi:xi, xi:m, m:m, c0:c0, c0:m, xi:c0 (normalised with R/2)
    real(rk), intent(out) :: f
    real(rk), intent(out) :: ratio            ! plastic increment required by the state / plastic increment given by a

    real(rk) :: t, xnorm, cc, Nc, fh, beta, denominator

    t = a/(1.0_rk+a)
    xnorm = sqrt( max( s(1)-2.0_rk*t*s(2)+t*t*s(3) , tiny(1.0_rk) ) )

    ! c:c and N:c
    cc = s(4) + 2.0_rk*t*s(5) + t*t*s(3)
    Nc = ( s(6) + t*(s(2)-s(5)) - t*t*s(3) ) / xnorm

    ! ||N-c||*||N+c||
    denominator = sqrt( max( (1.0_rk+cc)**2-4.0_rk*Nc**2 , 0.0_rk ) )

    fh = 1.0_rk     ! db parallel to h
    if (denominator > epsilon(1.0_rk)) fh = min( abs(1.0_rk-cc)/denominator , 1.0_rk )

    beta = beta_hmax + (beta_h0-beta_hmax) * (1.0_rk-fz) * fh

    f = xnorm - 1.0_rk - 2.0_rk*a/beta
    ratio = beta*(xnorm-1.0_rk)/(2.0_rk*a)

  end subroutine isa_yield_condition


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Direction of the strain subincrement. unit_voigt_strain returns zero for norms below 1e-10, which would treat
  !> the subincrements of very small strain increments as elastic (ISA) or as loading (IGS, GIS)
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Initial version
  !
  pure function strain_direction(dD,ntens) result(dD_unit)
    use precision_, only: rk, ik
    use compatibility_numgeo_, only: norm_voigt_strain
    implicit none

    integer(ik), intent(in) :: ntens
    real(rk), dimension(ntens), intent(in) :: dD
    real(rk), dimension(ntens) :: dD_unit
    real(rk) :: dD_norm

    dD_unit = 0.0_rk
    dD_norm = norm_voigt_strain(dD,ntens)
    if (dD_norm > 0.0_rk) dD_unit = dD / dD_norm

  end function strain_direction


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek
  !> date: 12.08.2025
  !
  !> Update Intergranular Strain (IGS) 
  !
  !>### History
  !>* 12.08.2025, J. Machacek - Initial version
  !>* 07.01.2025, J. Machacek - Now return stress increments directly
  !>* 02.09.2026, J. Machacek - Initialise dT_hyp unconditionally
  !
  subroutine update_igs(mat,ctrl,sv,sv0,T,dD,dD_unit,dD_dt,ntens,dT,dT_hyp,dT_dD)
    use precision_, only: rk, ik
    use compatibility_numgeo_, only: unit_voigt_strain, norm_voigt_strain, voigt_double_contraction_strain, &
                    stress_voigt_to_tensor, Isym
    implicit none
    
    type(material_properties_ty), intent(in) :: mat
    type(controls_ty), intent(in) :: ctrl
    type(variables_ty), intent(inout) :: sv
    type(variables_ty), intent(in) :: sv0
    real(rk), dimension(ntens), intent(in) :: T
    real(rk), dimension(ntens), intent(in) :: dD
    real(rk), dimension(ntens), intent(in) :: dD_unit
    real(rk), dimension(ntens), intent(in) :: dD_dt
    integer(ik), intent(in) :: ntens
    real(rk), dimension(ntens), intent(inout) :: dT
    real(rk), dimension(ntens), intent(inout) :: dT_hyp
    real(rk), dimension(ntens,ntens), intent(inout) :: dT_dD
    
    real(rk), dimension(ntens,ntens) :: Isym_strain_stress
    real(rk), dimension(ntens) :: h_unit  ! intergranular strain h
    real(rk) :: load_dir
    real(rk) :: ISA_YTOL
    
    ! temporary variables
    real(rk), dimension(ntens,ntens) :: hxh_unit
    real(rk), dimension(ntens,ntens) :: Nxh_unit
    real(rk), dimension(1,ntens)     :: tmp_1xn
    real(rk), dimension(ntens,1)     :: tmp_nx1
    real(rk), dimension(ntens)       :: tmp_n  
    
    Isym_strain_stress = Isym(1:ntens,1:ntens)
    Isym_strain_stress(4:ntens,1:ntens) = 2.0_rk * Isym(4:ntens,1:ntens)
    
    dT = 0.0_rk ; dT_hyp = 0.0_rk
    
    ! tolerance for correction
    ISA_YTOL = -ctrl%ISA_YTOL * mat%R
    
    h_unit = unit_voigt_strain(sv%h,ntens)
    
    load_dir = voigt_double_contraction_strain(h_unit,dD_unit,ntens)
    ! load_dir < 0 --> unloading
    ! load_dir >= 0 --> loading
    
    ! Projected intergranular strain
    sv%rho = norm_voigt_strain(sv%h,ntens) / mat%R
    
    tmp_nx1(:,1) = h_unit
    tmp_1xn(1,1:3) = h_unit(1:3)
    tmp_1xn(1,4:ntens) = h_unit(4:ntens)/2.0_rk ! stress-type
    hxh_unit = matmul(tmp_nx1,tmp_1xn)
    
    if (load_dir < 0.0_rk) then
      ! unloading
      sv%h = sv0%h + dD
    else
      ! loading
      sv%h = sv0%h + matmul( (Isym_strain_stress-hxh_unit*sv%rho**mat%beta_h0) , dD )
    end if

    h_unit = unit_voigt_strain(sv%h,ntens)
    sv%rho = norm_voigt_strain(sv%h,ntens)/mat%R
    
    ! Correction
    if (sv%rho > 1.0_rk) then
      sv%rho = 1.0_rk
      sv%h = h_unit * mat%R
      h_unit = unit_voigt_strain(sv%h,ntens)
    end if
    if (sv%rho < 0.0_rk) sv%rho = 0.0_rk
    
    ! Jacobian
    tmp_nx1(:,1) = sv%N
    tmp_1xn(1,1:3) = h_unit(1:3)
    tmp_1xn(1,4:ntens) = h_unit(4:ntens)/2.0_rk ! stress-type
    Nxh_unit = matmul(tmp_nx1,tmp_1xn)

    dT_dD = (sv%rho**mat%chi0*mat%mT+(1.0_rk-sv%rho**mat%chi0)*mat%mR)*sv%L
    if (load_dir < 0.0_rk) then
      ! unloading
      dT_dD = dT_dD + sv%rho**mat%chi0*(mat%mR-mat%mT)*matmul(sv%L,hxh_unit)
    else
      ! loading
      dT_dD = dT_dD + sv%rho**mat%chi0*(1.0_rk-mat%mT)*matmul(sv%L,hxh_unit) + sv%rho**mat%chi0*Nxh_unit
    end if
    
    !
    ! stress increment
    !
    
    dT = matmul(dT_dD,dD)

    !
    ! Pseudo-Hypoplastic stress increment (mR = 1, mT = 1, rho = 1)
    !
    
    if ( ctrl%proj_dev == 1 .or. ctrl%proj_dev == 2 ) then
      if (load_dir < 0.0_rk) then
        ! unloading
        dT_hyp = matmul(sv%L,dD)
      else
        ! loading
        dT_hyp = matmul(sv%L+Nxh_unit,dD)
      end if
    end if
    
    ! set ISA variables to zero for safety and output
    sv%c = 0.0_rk ; sv%z = 0.0_rk ; sv%fz = 0.0_rk ; sv%eps_acc = 0.0_rk
    
  end subroutine update_igs
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, Luis Mugele
  !> date: 14.10.2025
  !
  !> Update Generalized Intergranular Strain (GIS) 
  !
  !>### History
  !>* 14.10.2025, J. Machacek and L. Mugele - Initial version
  !>* 07.01.2025, J. Machacek - Now return stress increments directly
  !>* 02.09.2026, J. Machacek - Guard tr(T) against a vanishing trace
  !
  subroutine update_gis(mat,ctrl,sv,sv0,T,dD,dD_unit,ntens,dT,dT_hyp,dT_dD)
    use precision_, only: rk, ik
    use compatibility_numgeo_, only: unit_voigt_strain, norm_voigt_strain, voigt_double_contraction_strain, &
                    stress_voigt_to_tensor, Isym, stiffness_voigt_to_tensor, tr => tr33, &
                    delta => delta_3x3, inv => matinv, operator(.xx.), operator(.out.), normalize => normalize33, &
                    stiffness_tensor_to_voigt, strain_voigt_to_tensor, stress_tensor_to_voigt, Idelta
    implicit none
    
    type(material_properties_ty), intent(in) :: mat
    type(controls_ty), intent(in) :: ctrl
    type(variables_ty), intent(inout) :: sv
    type(variables_ty), intent(in) :: sv0
    real(rk), dimension(ntens), intent(in) :: T
    real(rk), dimension(ntens), intent(in) :: dD
    real(rk), dimension(ntens), intent(in) :: dD_unit
    integer(ik), intent(in) :: ntens
    real(rk), dimension(ntens), intent(inout) :: dT
    real(rk), dimension(ntens), intent(inout) :: dT_hyp
    real(rk), dimension(ntens,ntens), intent(inout) :: dT_dD
    
    real(rk), dimension(ntens,ntens) :: Isym_strain_stress
    real(rk), dimension(ntens) :: h_unit  ! intergranular strain h
    real(rk) :: load_dir
    real(rk) :: ISA_YTOL
    real(rk) :: k, rhoex, chigis, trT
    real(rk) :: LL(3,3,3,3), LLinv(3,3,3,3), TT(3,3), NN(3,3), TThat(3,3), devTThat(3,3)
    real(rk) :: BB(3,3), CC(3,3), mf(3,3), dDD(3,3)
    real(rk) :: G, fdA, fdASa, fdAHP1, fdAHP2, fdAHP3, fdAHP4, gamma, fac, CA, trTThat
    logical :: success
    
    ! temporary variables
    real(rk), dimension(ntens,ntens) :: hxh_unit
    real(rk), dimension(ntens,ntens) :: Nxh_unit
    real(rk), dimension(1,ntens)     :: tmp_1xn
    real(rk), dimension(ntens,1)     :: tmp_nx1
    real(rk), dimension(ntens)       :: tmp_n  
    
    Isym_strain_stress = Isym(1:ntens,1:ntens)
    Isym_strain_stress(4:ntens,1:ntens) = 2.0_rk * Isym(4:ntens,1:ntens)
    
    trT = sum(T(1:3))
    if (trT > -1.0e-10_rk) trT = -1.0e-10_rk
    
    ! tolerance for correction
    ISA_YTOL = -ctrl%ISA_YTOL * mat%R
    
    h_unit = unit_voigt_strain(sv%h,ntens)
    
    load_dir = voigt_double_contraction_strain(h_unit,dD_unit,ntens)
    ! load_dir < 0 --> unloading
    ! load_dir >= 0 --> loading
    
    ! Projected intergranular strain
    sv%rho = norm_voigt_strain(sv%h,ntens) / mat%R
    
    tmp_nx1(:,1) = h_unit
    tmp_1xn(1,1:3) = h_unit(1:3)
    tmp_1xn(1,4:ntens) = h_unit(4:ntens)/2.0_rk ! stress-type
    hxh_unit = matmul(tmp_nx1,tmp_1xn)
    
    if (load_dir < 0.0_rk) then
      ! unloading
      sv%h = sv0%h + dD
    else
      ! loading
      sv%h = sv0%h + matmul( (Isym_strain_stress-hxh_unit*sv%rho**mat%beta_h0) , dD )
    end if

    h_unit = unit_voigt_strain(sv%h,ntens)
    sv%rho = norm_voigt_strain(sv%h,ntens)/mat%R
    
    ! Correction
    if (sv%rho > 1.0_rk) then
      sv%rho = 1.0_rk
      sv%h = h_unit * mat%R
      h_unit = unit_voigt_strain(sv%h,ntens)
    end if
    if (sv%rho < 0.0_rk) sv%rho = 0.0_rk

    !
    ! GIS-concept
    !
    
    ! scalar value k
    rhoex = sv%rho**mat%chiR
    if (load_dir < 0.0_rk) then
      k = -rhoex * (mat%mR-mat%mT) * load_dir
    else
      k = rhoex * (1.0_rk-mat%mT) * load_dir
    end if
    k = k + rhoex*mat%mT + (1.0_rk-rhoex)*mat%mR   ! k between 1 and m_R
    if (k < 1.0_rk) k = 1.0_rk
 
    ! calculate chi based on previous state
    chigis = mat%chi0 + sv0%omega*(mat%chi_max-mat%chi0) 
    gamma = mat%gammachi * chiGIS

    ! change to tensor notation
    dDD = strain_voigt_to_tensor(dD,ntens)
    TT = stress_voigt_to_tensor(T,ntens)
    TThat = TT / trT
    devTThat = TThat - delta * tr(TThat)/3.0_rk

    LL = 1.0_rk / (TThat.xx.TThat) * (sv%Fm*sv%Fm*Idelta + mat%a**2*(TThat.out.TThat))
    LLinv = inv(LL,success)
    
    NN = 1.0_rk / (TThat.xx.TThat) * (sv%Fm*mat%a) * (TThat + devTThat)
    
    ! ASBS
    BB = LLinv.xx.NN
    CC = (LLinv.xx.normalize(TT)) / (sv%fb*sv%fe)
    G = tr( normalize(TT) ) * mat%n/mat%hs*(-trT/mat%hs)**(mat%n-1.0_rk)
    fac = (1.0_rk+sv%e) / sv%e
    fdAHP1 = norm2(BB)**2
    fdAHP2 = norm2(CC) * fac * tr(BB)
    fdAHP3 = G - fac*tr(CC)
    fdAHP4 = fac * 2.0_rk * (BB.xx.CC) * tr(BB)
    fdA = sqrt( 1.0_rk / (fdAHP1+(fdAHP2/fdAHP3)**2 + fdAHP4/fdAHP3) )
    sv%S = sv%fd / fdA
    
    mf = normalize(-LLinv.xx.NN)
    CA = norm2(LLinv.xx.NN) * fdA
    
    ! stress update     
    dT = stress_tensor_to_voigt( k*sv%fb*sv%fe*LL .xx. (dDD - mf*CA*sv%S**(k**gamma)*norm2(dDD)), ntens)
    
    ! stiffness update (approximation, only linear term...)
    dT_dD = stiffness_tensor_to_voigt( k * sv%fb * sv%fe * LL, ntens )
    
    !
    ! Pseudo-Hypoplastic stress increment (mR = 1, mT = 1, rho = 1 --> k = 1)
    !

    dT_hyp = 0.0_rk
    if ( ctrl%proj_dev == 1 .or. ctrl%proj_dev == 2 ) dT_hyp = stress_tensor_to_voigt( sv%fb*sv%fe*LL .xx. (dDD - mf*CA*sv%S*norm2(dDD)), ntens)
    
    ! omega update (cyclic preloading)
    sv%omega = sv0%omega + mat%comega*(1.0_rk-sv%rho**mat%gammaome-sv0%omega)*norm2(dDD)
    
    ! set ISA variables to zero for safety and output
    sv%c = 0.0_rk ; sv%z = 0.0_rk ; sv%fz = 0.0_rk ; sv%eps_acc = 0.0_rk
    
  end subroutine update_gis
  

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek
  !> date: 13.07.2023
  !
  !> Pass material properties into derived type mat
  !
  !>### History
  !>* 13.07.2023, J. Machacek - Initial version
  !>* 16.10.2025, J. Machacek - Added GIS support
  !
  subroutine material_collect_properties(self,props,nprops)
    use compatibility_numgeo_, only: sq2, sq3, pi
    use precision_, only: rk
    implicit none

    class(material_properties_ty), intent(inout) :: self
    integer, intent(in) :: nprops
    real(rk), dimension(nprops), intent(in) :: props

    ! Hypoplasticity parameters
    self%phic  = props(1)
    self%hs    = props(2)
    self%n     = props(3)
    self%ed0   = props(4)
    self%ec0   = props(5)
    self%ei0   = props(6)
    self%alpha = props(7)
    self%beta  = props(8)
        
    if (self%phic > 1.0_rk) self%phic = props(1) / 180.0_rk * pi
    self%Mc = 6.0_rk*sin(self%phic)/(3.0_rk-sin(self%phic))
    self%a = sq3*(3.0_rk-sin(self%phic))/(2.0_rk*sq2*sin(self%phic))
    self%c = 3.0_rk/(3.0_rk+self%Mc)
    
    ! IGS + ISA + GIS
    self%R = 0.0_rk
    self%mR = 0.0_rk
    self%mT = 0.0_rk
    self%beta_h0 = 0.0_rk
    self%ca = 0.0_rk
    self%cz = 0.0_rk
    self%beta_hmax = 0.0_rk
    self%chiR = 0.0_rk
    self%chi0 = 0.0_rk
    self%chi_max = 0.0_rk
    self%comega = 0.0_rk
    self%gammaome = 0.0_rk
    self%gammachi = 0.0_rk
    
    ! ISA zmax is currently hardcoded to 1
    self%zmax = 1.0_rk
    
    ! Intergranular strain parameters
    if  (self%ISmode == 'IGS') then
      self%mR        = props(9)
      self%mT        = props(10)
      self%R         = props(11)
      self%beta_h0   = props(12)
      self%chi0      = props(13)
    elseif  (self%ISmode == 'ISA') then
      self%mR        = props(9)
      self%R         = props(10)
      self%beta_h0   = props(11)
      self%chi0      = props(12)
      self%chi_max   = props(13)
      self%ca        = props(14)
      self%cz        = props(15)
      self%beta_hmax = props(16)
    elseif  (self%ISmode == 'GIS') then
      self%mR        = props(9)
      self%mT        = props(10)
      self%R         = props(11)
      self%beta_h0   = props(12)
      self%chiR      = props(13)
      self%chi0      = props(14)
      self%chi_max   = props(15)
      self%gammachi  = props(16)
      self%gammaome  = props(17)
      self%comega    = props(18)
    end if

  end subroutine material_collect_properties
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek
  !> date: 21.05.2025
  !
  !> Pass optional material properties into derived type ctrl (controls)
  !
  !>### History
  !>* 21.05.2025, J. Machacek - Initial version
  !>* 06.06.2025, J. Machacek - Added control for isotropic stress projection
  !>* 16.10.2025, J. Machacek - Added GIS support
  !>* 22.12.2026, J. Machacek - Added control for the ISA update
  !
  subroutine controls_collect_properties(self,props,nprops)
    use precision_, only: rk
    use compatibility_numgeo_, only: pi
    implicit none

    class(controls_ty), intent(inout) :: self
    integer, intent(in) :: nprops
    real(rk), dimension(nprops), intent(in) :: props

    self%pmin = props(1)                      ! minimum mean effective stress (positive = compression)
    self%phantom_E = props(2)                 ! phantom elasticity: youngs modulus
    self%phantom_nu = props(3)                ! phantom elasticity: poisson ratio
    self%phi_cut = props(4)                   ! cut off friction angle for projection on MN surface
    self%Kw = props(5)                        ! bulk modulus of water for locally undrained conditions
    self%INTEGRATOR = int(props(6), kind=ik)  ! INTEGRATOR, 1 = Forward Euler, 2 = Euler Richardson
    
    ! Values below 5 select a projection mode; values >= 5 specify a fixed angle in degrees.
    ! MN modes: 0 = inactive, 1/2 = pseudostress with different strength floors, 5 = fixed angle.
    if (props(4) < 5.0_rk) then
      self%proj_dev = int(props(4), kind=ik)
    else
      self%proj_dev = 5_ik
      self%phi_cut = props(4) / 180.0_rk * pi
    end if
       
    self%proj_iso = int(props(7), kind=ik) ! isotropic stress projection

    ! only available for ISA
    if (nprops >= 8) self%ISA_UPDATE = int(props(8), kind=ik) ! 0 = explicit, 1 = implicit return mapping

  end subroutine controls_collect_properties

  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek
  !> date: 12.07.2023
  !
  !> Pass state variables into derived type
  !
  !>### History
  !>* 12.07.2023, J. Machacek - Initial version
  !>* 13.07.2023, J. Machacek - Added deallocation to prevent memory leaks
  !>* 05.06.2025, M. Tafili - Added isotropic stress projection
  !>* 16.10.2025, J. Machacek - Added GIS support
  !>* 02.09.2026, J. Machacek - Initialise the derived (non-persistent) components
  !
  subroutine state_variables_collect(self,matvar,nmatvar,ntens,ISmode)
    use precision_, only: rk
    implicit none

    class(variables_ty), intent(inout) :: self
    integer, intent(in) :: nmatvar
    real(rk), dimension(nmatvar) , intent(in) :: matvar
    integer, intent(in) :: ntens
    character(3), intent(in) :: ISmode

    ! First deallocate if already allocated to prevent memory leaks
    if (allocated(self%h)) deallocate(self%h)
    if (allocated(self%c)) deallocate(self%c)
    if (allocated(self%z)) deallocate(self%z)
    if (allocated(self%N)) deallocate(self%N)
    if (allocated(self%L)) deallocate(self%L)
    
    self%e       = matvar(1)                         ! void ratio
    self%pw      = matvar(2)                         ! pore water pressure
    self%eps_acc = matvar(21)
    self%fz      = matvar(22)
    
    allocate(self%h, source = matvar(3:2+ntens))    ! intergranular strain
    allocate(self%c, source = matvar(9:8+ntens))    ! back-intergranular strain
    allocate(self%z, source = matvar(15:14+ntens))  ! tensor Z
    
    self%eB0 = matvar(39)
    self%pB  = matvar(40)
    
    allocate(self%N(ntens))       ; self%N = 0.0_rk
    allocate(self%L(ntens,ntens)) ; self%L = 0.0_rk
    
    self%Fm = 0.0_rk ; self%fb = 0.0_rk ; self%fd = 0.0_rk ; self%fd0 = 0.0_rk
    self%fe = 0.0_rk ; self%fe0 = 0.0_rk ; self%fs = 0.0_rk ; self%rho = 0.0_rk
    self%phi_mob = 0.0_rk ; self%omega = 0.0_rk ; self%S = 0.0_rk ; self%iproj = 0_ik
    
    self%Dr = matvar(43) ! relative density
    
    if (ISmode == 'GIS') self%omega = matvar(44)

  end subroutine state_variables_collect


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek
  !> date: 12.07.2023
  !
  !> Pass state variables from derived type to matvar vector
  !
  !>### History
  !>* 12.07.2023, J. Machacek - Initial version
  !>* 05.06.2025, M. Tafili - Isotropic stress projection variables
  !>* 16.10.2025, J. Machacek - Added GIS support
  !
  subroutine state_variables_to_matvar(self,matvar,nmatvar,ntens,ISmode)
    use precision_, only: rk
    use compatibility_numgeo_, only: pi
    implicit none

    class(variables_ty), intent(inout) :: self
    integer, intent(in) :: nmatvar
    real(rk), dimension(nmatvar), intent(inout) :: matvar
    integer, intent(in) :: ntens
    character(3), intent(in) :: ISmode
    
    matvar(1)           = self%e
    matvar(2)           = self%pw
    matvar(3:2+ntens)   = self%h
    matvar(9:8+ntens)   = self%c
    matvar(15:14+ntens) = self%z
    matvar(21)          = self%eps_acc
    matvar(22)          = self%fz
    matvar(23)          = self%fb
    matvar(24)          = self%fd
    matvar(25)          = self%fe
    matvar(26)          = self%rho
    matvar(39)          = self%eB0
    matvar(40)          = self%pB
    matvar(41)          = self%iproj
    matvar(42)          = self%phi_mob*180_rk/pi
    matvar(43)          = self%Dr
    
    if (ISmode == 'GIS') then
      matvar(44) = self%omega
      matvar(45) = self%S
    end if

  end subroutine state_variables_to_matvar
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek
  !> date: 13.06.2025
  !
  !> Add each component of the derived type
  !
  !>### History
  !>* 13.06.2025, J. Machacek - Initial version
  !>* 16.10.2025, J. Machacek - Added GIS support
  !>* 02.09.2026, J. Machacek - Added Dr
  !
  elemental function state_variables_add(sv1, sv2) result(sv)
    implicit none
    class(variables_ty), intent(in) :: sv1
    class(variables_ty), intent(in) :: sv2
    type(variables_ty) :: sv
    sv%e = sv1%e + sv2%e
    sv%pw = sv1%pw + sv2%pw
    sv%eps_acc = sv1%eps_acc + sv2%eps_acc
    sv%Fm = sv1%Fm + sv2%Fm
    sv%fz = sv1%fz + sv2%fz
    sv%fb = sv1%fb + sv2%fb
    sv%fd = sv1%fd + sv2%fd
    sv%fd0 = sv1%fd0 + sv2%fd0
    sv%fe = sv1%fe + sv2%fe
    sv%fe0 = sv1%fe0 + sv2%fe0
    sv%rho = sv1%rho + sv2%rho
    sv%eB0 = sv1%eB0 + sv2%eB0
    sv%pB = sv1%pB + sv2%pB
    sv%Dr = sv1%Dr + sv2%Dr
    sv%h = sv1%h + sv2%h
    sv%c = sv1%c + sv2%c
    sv%z = sv1%z + sv2%z
    sv%N = sv1%N + sv2%N
    sv%L = sv1%L + sv2%L
    sv%omega = sv1%omega + sv2%omega
    sv%S = sv1%S + sv2%S
  end function state_variables_add
  

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek
  !> date: 13.06.2025
  !
  !> Add each component of the derived type
  !
  !>### History
  !>* 13.06.2025, J. Machacek - Initial version
  !>* 16.10.2025, J. Machacek - Added GIS support
  !>* 02.09.2026, J. Machacek - Added Dr
  !
  elemental function state_variables_substract(sv1, sv2) result(sv)
    implicit none
    class(variables_ty), intent(in) :: sv1
    class(variables_ty), intent(in) :: sv2
    type(variables_ty) :: sv
    sv%e = sv1%e - sv2%e
    sv%pw = sv1%pw - sv2%pw
    sv%eps_acc = sv1%eps_acc - sv2%eps_acc
    sv%Fm = sv1%Fm - sv2%Fm
    sv%fz = sv1%fz - sv2%fz
    sv%fb = sv1%fb - sv2%fb
    sv%fd = sv1%fd - sv2%fd
    sv%fd0 = sv1%fd0 - sv2%fd0
    sv%fe = sv1%fe - sv2%fe
    sv%fe0 = sv1%fe0 - sv2%fe0
    sv%rho = sv1%rho - sv2%rho
    sv%eB0 = sv1%eB0 - sv2%eB0
    sv%pB = sv1%pB - sv2%pB
    sv%Dr = sv1%Dr - sv2%Dr
    sv%h = sv1%h - sv2%h
    sv%c = sv1%c - sv2%c
    sv%z = sv1%z - sv2%z
    sv%N = sv1%N - sv2%N
    sv%L = sv1%L - sv2%L
    sv%omega = sv1%omega - sv2%omega
    sv%S = sv1%S - sv2%S
  end function state_variables_substract
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan.machacek@outlook
  !> date: 07.08.2017
  !
  !> Phantom elasticity,
  !> replaces implementation of W. Fuentes. Not sure why it should be used in the first place...
  !> We'll offer it to be consistent with the available implementation on soilmodels, but deactiveate per default
  !
  !>### History
  !>* 07.08.2017, J. Machacek - Initial version
  !>* 10.04.2023, J. Machacek - Copied from material_linear_elasticity
  !
  subroutine phantom_elasticity(ctrl,ntens,dD,T,dT_dD)
    use precision_, only: rk
    implicit none

    type(controls_ty), intent(in) :: ctrl
    integer, intent(in) :: ntens
    real(rk), dimension(ntens), intent(in) :: dD
    real(rk), dimension(ntens), intent(inout) :: T
    real(rk), dimension(ntens,ntens), intent(out) :: dT_dD

    real(rk) :: k1, k2, k3

    dT_dD = 0.0_rk

    k1 = ctrl%phantom_nu * ctrl%phantom_E / (1.0_rk+ctrl%phantom_nu) / (1.0_rk-2.0_rk*ctrl%phantom_nu)
    k2 = ctrl%phantom_E / 2.0_rk / (1.0_rk+ctrl%phantom_nu)
    k3 = k1 + 2.0_rk * k2

    dT_dD(1:3,1:3) = k1
    dT_dD(1,1) = k3
    dT_dD(2,2) = k3
    dT_dD(3,3) = k3
    dT_dD(4,4) = k2

    if (ntens == 6) then
      ! 3D case
      dT_dD(5,5) = k2
      dT_dD(6,6) = k2
    end if

    T = T + matmul(dT_dD,dD)

  end subroutine phantom_elasticity


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 08.07.2025
  !
  !> returns Loda angle cos(3*theta)
  !
  !>### History
  !>* 08.07.2025, J. Machacek - Initial version
  !
  function get_cos3theta(A, ntens) result(cos3theta)
    use precision_, only: rk
    use compatibility_numgeo_, only: sq6, unit_voigt_stress, deviator => deviator_voigt
    implicit none
    
    integer, intent(in) :: ntens
    real(rk), dimension(ntens), intent(in) :: A
    real(rk) :: cos3theta
    
    real(rk), dimension(6) :: B

    B = 0.0_rk
    B(1:3) = A(1:3)
    B(4:ntens) = A(4:ntens)

    B = deviator(B,6)
    B = unit_voigt_stress(B,6)

    cos3theta = B(1)**3+B(2)**3+B(3)**3 + 3.0_rk*B(3)*B(5)**2 + 3.0_rk*B(1)*(B(4)**2+B(5)**2)  &
                + 6.0_rk*B(4)*B(5)*B(6) + 3.0_rk*B(3)*B(6)**2 + 3.0_rk*B(2)*(B(4)**2+B(6)**2)

    cos3theta = -sq6*cos3theta

  end function get_cos3theta
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 08.07.2025
  !
  !> calculates the mobilised friciton angle
  !
  !>### History
  !>* 08.07.2025, J. Machacek - Initial version
  !
  function get_mobilised_friction_angle(T, ntens) result(phi_mob)
    use precision_, only: rk
    use compatibility_numgeo_, only: deviator => deviator_voigt, stress_voigt_to_tensor, roscoe_pq
    implicit none
    
    integer, intent(in) :: ntens
    real(rk), dimension(ntens), intent(in) :: T
    real(rk) :: phi_mob, sin_phi_mob
    
    real(rk) :: cos3theta
    real(rk) :: p, q, eta
    real(rk), dimension(ntens) :: devT

    devT = deviator(T,ntens)
    
    cos3theta = get_cos3theta(devT,ntens)
    
    call roscoe_pq(stress_voigt_to_tensor(T,ntens),p,q)
    eta = q/p
    
    sin_phi_mob = 3.0_rk*eta / ( 6.0_rk + eta*cos3theta ) 
    
    if (sin_phi_mob > 1.0_rk) then
        sin_phi_mob = 1.0_rk
    elseif (sin_phi_mob < -1.0_rk) then
        sin_phi_mob = -1.0_rk
    end if

    ! Calculate the angle in radians from its sine.
    phi_mob = asin(sin_phi_mob)

  end function get_mobilised_friction_angle

  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 21.05.2025
  !
  !> Projects the current stress states on 3 different bounds:
  !
  !> 1) MIN: Enforce a minimum mean effective stress (pressure) and update the stres tensor T and mean effecitve stress p accordingly
  !
  !> 2) ISO: Radially scales a stress state that exceeds the affine Bauer pressure bound
  !>    back to pB, preserving the stress ratio q/p
  !
  !> 3) DEV: Radially projects a stress state outside the Matsuoka–Nakai (MN) failure surface
  !>    back onto the surface within the deviatoric plane, keeping the mean effective stress p constant
  !
  !> The subroutine tracks active projections using the integer sv%iproj:
  !> iproj = 0 --> no projection
  !> iproj = 1 --> MIN projection
  !> iproj = 2 --> ISO projection
  !> iproj = 3 --> MIN + ISO projection
  !> iproj = 4 --> DEV projection
  !> iproj = 5 --> MIN + DEV projection
  !> iproj = 6 --> ISO + DEV projection
  !> iproj = 7 --> MIN +ISO + DEV projection
  !
  !> based on the Publication "..."
  !> by Machacek, Tafili & Grandas, 2025
  !
  !>### History
  !>* 21.05.2025, J. Machacek - Initial version
  !>* 13.06.2025, J. Machacek, M. Tafili - merged projection on matsuoka-nakai and affine Bauer curve
  !
  subroutine project_on_bounds(T,T0,sv,de,phi_cut,mat,ctrl,ntens)
    use precision_, only: ik, rk
    use compatibility_numgeo_, only: pi, det3x3, tr => tr33, stress_tensor_to_voigt, stress_voigt_to_tensor, sq3
    implicit none

    real(rk), dimension(ntens), intent(inout) :: T     ! stress tensor (full notation) at time t
    real(rk), dimension(ntens), intent(in) :: T0       ! stress tensor (full notation) at time t0
    type(variables_ty), intent(inout) :: sv            ! state variables
    real(rk), intent(in) :: de, phi_cut                ! increment in void ratio
    type(material_properties_ty), intent(in) :: mat    ! material properties
    type(controls_ty), intent(in) :: ctrl              ! controls
    integer(ik), intent(in) :: ntens                   ! number of stress compontents

    real(rk) :: p, p0
    
    ! for affine Bauer projection
    real(rk) :: dpB, deB, fei, fdi, fb, fd, fe, ei, ec, ed, e0
    
    ! for MN projection
    real(rk) :: phi, phi_min
    real(rk) :: w, w1, w2, w3, r, rc, rr, tmp, root, q, trT
    real(rk), dimension(3,3) :: Tproj      ! projected stress
    real(rk), dimension(3,3) :: Z          ! normalized stress
    real(rk) :: normZ
    real(rk) :: detZ  
    
    sv%iproj = 0
    
    ! mean effective stress and trace of stress
    p = - sum(T(1:3)) / 3.0_rk
    p0 = - sum(T0(1:3)) / 3.0_rk
    
    !
    ! "tension cut off"
    !
    
    if (p < ctrl%pmin) then
      T(1:3) = T(1:3) + p - ctrl%pmin
      sv%iproj = sv%iproj + 1
      p = ctrl%pmin
    end if
    
    !
    ! Projection on affine Bauer
    !
    
    if (ctrl%proj_iso == 1) then
    
      ! Keep the pressure bound compatible with the minimum-pressure projection,
      ! including unloading, before evaluating fractional powers of pB.
      sv%pB = max(sv%pB,ctrl%pmin)

      if (sv%e < sv%eB0 .and. de < 0.0_rk) then
        ! Only compression beyond the historical minimum void ratio hardens the bound.
        ! A reloading subincrement may straddle that minimum.
        e0 = min(sv%e-de,sv%eB0)
        deB = sv%e-e0

        ei = mat%ei0*exp(-(3.0_rk*sv%pB/mat%hs)**mat%n)
        ec = mat%ec0*exp(-(3.0_rk*sv%pB/mat%hs)**mat%n)
        ed = mat%ed0*exp(-(3.0_rk*sv%pB/mat%hs)**mat%n)

        if (e0 < ed) e0 = ed

        fei = ( mat%ec0 / mat%ei0 )**mat%beta
        fdi = ( (mat%ei0-mat%ed0) / (mat%ec0-mat%ed0) )**mat%alpha
        fe = ( ec / e0 )**mat%beta
        fd = ( (e0-ed) / (ec-ed) )**mat%alpha
        fb = (1.0_rk/fei) * (3.0_rk*sv%pB/mat%hs)**(1.0_rk-mat%n) * ( (3.0_rk+3.0_rk*ei)*mat%hs / (3.0_rk*mat%n*ei) ) &
            * ( 3.0_rk + mat%a**2 - mat%a*sq3*fdi )**(-1.0_rk)

        dpB = - ( fb * fe * ( 3.0_rk + mat%a**2 - fd*mat%a*sq3 ) / (3.0_rk+3.0_rk*e0) ) * deB
        sv%pB = max( sv%pB + dpB ,ctrl%pmin )
        sv%eB0 = sv%e
      end if

      if (p > sv%pB) then
        ! Radial scaling preserves q/p and the principal stress directions.
        T = (sv%pB/p) * T
        sv%iproj = sv%iproj + 2
      end if
      
    end if
    
    !
    ! Projection on Matsuoka Nakai surface
    !
    
    if (ctrl%proj_dev >= 1) then
      
      if ( ctrl%proj_dev == 1 ) then
        !phi = max( mat%phic , phi_cut )
        phi_min = atan( max(1.0_rk,sv%fe0)*tan(mat%phic) )
        phi = max( phi_min , phi_cut )
      else if ( ctrl%proj_dev == 2 ) then
        phi_min = atan( max(1.0_rk,sv%fe0*sv%fd0)*tan(mat%phic) )
        phi = max( phi_min , phi_cut )
      else
        phi = ctrl%phi_cut
      end if
      
      trT = - sum(T(1:3))
      p = - trT / 3.0_rk
      
      Tproj = - stress_voigt_to_tensor(T,ntens)
      
      ! MN surface constants that depend only on the friction angle
      w  = sin(phi)**2
      rc = (1.0_rk-w) / (9.0_rk-w)
      
      ! Deviatoric part of the stress and normalise it so that ||Z|| = 1.  
      ! The MN surface can then be expressed by a scalar equation in the “radius” r
      Z = Tproj/trT
      Z(1,1) = Z(1,1) - 1.0_rk/3.0_rk
      Z(2,2) = Z(2,2) - 1.0_rk/3.0_rk
      Z(3,3) = Z(3,3) - 1.0_rk/3.0_rk
      
      ! radial distance of the current point from the hydrostatic axis
      normZ = norm2(Z)                 ! current radius sqrt(J3) / p

      ! Hydrostatic states are inside the MN surface and have no radial direction.
      if (normZ <= epsilon(1.0_rk)) return

      Z = Z / normZ
      detZ = det3x3(Z)                 ! direction-dependent J3 term
      
      ! Cubic equation that gives the admissible radius 'root' on the MN surface 
      ! in the deviatoric plane: r^3 – r^3/(2/rc–1/3) – (1/27 – rc/3) = 0
      r = rc/2.0_rk - 1.0_rk/6.0_rk
      tmp = 1.0_rk/27.0_rk - rc/3.0_rk
      
      ! Solve the cubic for 'root'
      !    (a) detZ approx 0 -->  axial stress state – one analytic root,
      !    (b) general case --> Cardano formula gives up to 3 positive roots.
      !    The physically admissible one (largest radius that still satisfies the MN inequality) is chosen.
      
      if ( abs(detZ) < 1e-6_rk*abs(r) ) then
        ! axial stress state – one analytic root
        root = 0.0_rk
        if ((-tmp/r) > 0.0_rk) root = sqrt(-tmp/r)
      else
        ! general state
        r = r/detZ
        tmp = tmp/detZ
        p = -r**2/3.0_rk
        q = 2.0_rk*r**3/27.0_rk + tmp
        rr = sqrt(abs(p)/3.0_rk)
        if (q < 0.0_rk) rr = -rr
        root = 0.0_rk
        if ( abs(q/(2.0_rk*rr**3)) <= 1.0_rk) then
          w  = acos(q/(2.0_rk*rr**3))
          w1 = -2.0_rk*rr*cos(w/3.0_rk) - r/3.0_rk
          w2 = -2.0_rk*rr*cos(w/3.0_rk+2.0_rk*pi/3.0_rk) - r/3.0_rk
          w3 = -2.0_rk*rr*cos(w/3.0_rk+4.0_rk*pi/3.0_rk) - r/3.0_rk
          if (w1 > 0.0_rk .and. 1.0_rk/w1 > w) root = w1            ! w = 1.0_rk/w1
          if (w2 > 0.0_rk .and. 1.0_rk/w2 > w) root = w2            ! w = 1.0_rk/w2
          if (w3 > 0.0_rk .and. 1.0_rk/w3 > w) root = w3            ! w = 1.0_rk/w3
        end if
      end if
      
      if ( root < normZ .and. root /= 0.0_rk ) then
        ! Radial return mapping
        ! keep mean stress p and multiply every deviatoric component by the factor root/normZ
        sv%iproj = sv%iproj + 4
        Tproj(1,1) = (Z(1,1)*root + 1.0_rk/3.0_rk)*TrT
        Tproj(2,2) = (Z(2,2)*root + 1.0_rk/3.0_rk)*TrT
        Tproj(3,3) = (Z(3,3)*root + 1.0_rk/3.0_rk)*TrT
        Tproj(1,2) = Z(1,2)*root*trT  ;  Tproj(2,1) = Tproj(1,2)
        Tproj(1,3) = Z(1,3)*root*trT  ;  Tproj(3,1) = Tproj(1,3)
        Tproj(2,3) = Z(2,3)*root*trT  ;  Tproj(3,2) = Tproj(2,3)
        T = -stress_tensor_to_voigt(Tproj,ntens)
      end if 
      
    end if
    
  end subroutine project_on_bounds
  
  
  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek
  !> date: 18.10.2022
  !
  !> Enforce a minimum mean effective stress (pressure) and update the
  !> stres tensor T and mean effecitve stress p accordingly
  !
  !>### History
  !>* 18.10.2022, J. Machacek - Initial version
  !
  subroutine enforce_min_pressure(T,ntens,ctrl,tension_cut)
    use precision_, only: rk
    use compatibility_numgeo_, only: deviator => deviator_voigt, delta => delta_3x3_voigt
    implicit none

    real(rk), dimension(ntens), intent(inout) :: T
    logical, intent(inout) :: tension_cut
    integer(ik), intent(in) :: ntens
    type(controls_ty), intent(in) :: ctrl

    real(rk), dimension(ntens) :: Tdev
    real(rk) :: p, eta, g
    
    tension_cut = .false.

    p = - sum(T(1:3)) / 3.0_rk

    if (p > ctrl%pmin) return

    T(1:3) = T(1:3) + p - ctrl%pmin
    
    tension_cut = .true.

  end subroutine enforce_min_pressure
  

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek
  !> date: 20.02.2026
  !
  !> Prevent the extrapolated state variables from exceeding their strict physical bounds
  !> Currently considered: rho, h, fz, eps_acc, omega
  !
  !>### History
  !>* 20.02.2026, J. Machacek - Initial version
  !>* 02.09.2026, J. Machacek - Added ISA back-intergranular strain bound ||c|| <= R/2
  !
  subroutine enforce_bounds(sv,mat,ntens)
    use precision_, only: rk
    use compatibility_numgeo_, only: norm_voigt_strain
    implicit none
    
    integer(ik), intent(in) :: ntens
    class(variables_ty), intent(inout) :: sv           ! state variables
    type(material_properties_ty), intent(in) :: mat    ! material properties
    
    real(rk) :: tmp

    if (sv%rho > 1.0_rk) sv%rho = 1.0_rk
    if (sv%rho < 0.0_rk) sv%rho = 0.0_rk
    
    ! 2. Clamp intergranular strain tensor 'h' to radius 'R'
    tmp = norm_voigt_strain(sv%h, ntens)
    if (tmp > mat%R .and. mat%R > 0.0_rk) then
      sv%h = sv%h * (mat%R / tmp)
    end if
    
    ! 2b. Clamp the back-intergranular strain 'c' to radius 'R/2' (ISA): the Richardson
    !     extrapolation of the state variables may violate the strict bound ||c|| <= R/2
    if (mat%ISmode == 'ISA' .and. mat%R > 0.0_rk) then
      tmp = norm_voigt_strain(sv%c, ntens)
      if (tmp > mat%R/2.0_rk) sv%c = sv%c * (mat%R / (2.0_rk*tmp))
    end if
    
    ! 3. Clamp scalar monotonic variables
    if (sv%fz > 1.0_rk) sv%fz = 1.0_rk
    if (sv%fz < 0.0_rk) sv%fz = 0.0_rk
    if (sv%eps_acc < 0.0_rk) sv%eps_acc = 0.0_rk
    
    if (mat%ISmode == 'GIS') then
      if (sv%omega > 1.0_rk) sv%omega = 1.0_rk
      if (sv%omega < 0.0_rk) sv%omega = 0.0_rk
    end if

  end subroutine enforce_bounds
  

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 17.03.2025
  !
  !> Improved matrix regularization for constitutive tangent
  !> Replace the original regularization method with this more robust approach
  !
  !>### History
  !>* 17.03.2025, J. Machacek - Initial version
  !>* 02.09.2026, J. Machacek - Added determinant safeguard (parity with material_hypoplasticity_)
  !
  subroutine regularize_tangent(C, ntens)
    use precision_, only: rk, ik
    use compatibility_numgeo_, only: detNxN
    implicit none
    
    integer(ik), intent(in) :: ntens
    real(rk), dimension(ntens,ntens), intent(inout) :: C
    
    real(rk) :: scale, min_diag, reg_factor
    integer(ik) :: i
    logical :: needs_regularization
    
    ! 1. Find the characteristic scale (max absolute diagonal term)
    scale = 0.0_rk
    do i = 1, ntens
      if (abs(C(i,i)) > scale) scale = abs(C(i,i))
    end do
    
    ! If the entire matrix is dead, add a baseline stiffness
    if (scale < 1.0e-12_rk) then
      do i = 1, ntens
        C(i,i) = C(i,i) + 1.0_rk
      end do
      return
    end if
    
    ! 2. Check for loss of ellipticity/stability on the diagonal
    ! A stable material must have positive diagonal stiffness terms.
    ! We trigger regularization if any diagonal term drops below 0.01% of the scale,
    ! or if it becomes negative.
    min_diag = 1.0e-4_rk * scale
    needs_regularization = .false.
    
    do i = 1, ntens
      if (C(i,i) < min_diag) then
        needs_regularization = .true.
        exit
      end if
    end do
    
    ! 3. Apply Regularization
    if (needs_regularization) then
      ! Use a small, conservative factor to avoid artificial locking
      reg_factor = 1.0e-3_rk * scale
      
      do i = 1, ntens
        if (i <= 3) then
          ! Normal components (11, 22, 33)
          C(i,i) = C(i,i) + reg_factor
        else
          ! Shear components (12, 13, 23) get half the factor (Voigt convention)
          C(i,i) = C(i,i) + reg_factor / 2.0_rk
        end if
      end do
    end if
    
    ! 4. Determinant safeguard (parity with the corresponding check in material_hypoplasticity_)
    reg_factor = (C(1,1) + C(2,2) + C(3,3)) / 30.0_rk
    if (reg_factor <= 0.0_rk) reg_factor = 1.0e-3_rk * max(scale, 1.0_rk)
    do i = 1, 100
      if (det_lu(C,ntens) > 0.0_rk) exit
      C(1,1) = C(1,1) + reg_factor
      C(2,2) = C(2,2) + reg_factor
      C(3,3) = C(3,3) + reg_factor
      C(4,4) = C(4,4) + reg_factor / 2.0_rk
      if (ntens == 6) then
        C(5,5) = C(5,5) + reg_factor / 2.0_rk
        C(6,6) = C(6,6) + reg_factor / 2.0_rk
      end if
    end do
    
  end subroutine regularize_tangent


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 02.09.2026
  !
  !> Determinant of a dense n x n matrix via LU factorisation with partial pivoting, O(n^3).
  !
  !>### History
  !>* 02.09.2026, J. Machacek - Initial version
  !
  pure function det_lu(A, n) result(d)
    use precision_, only: rk, ik
    implicit none
    
    integer(ik), intent(in) :: n
    real(rk), dimension(n,n), intent(in) :: A
    real(rk) :: d
    
    real(rk), dimension(n,n) :: M
    real(rk), dimension(n) :: row
    real(rk) :: piv, f
    integer(ik) :: i, j, k
    
    M = A ; d = 1.0_rk
    do k = 1, n
      ! partial pivoting
      i = k
      do j = k+1, n
        if (abs(M(j,k)) > abs(M(i,k))) i = j
      end do
      if (i /= k) then
        row = M(i,:) ; M(i,:) = M(k,:) ; M(k,:) = row
        d = -d
      end if
      piv = M(k,k)
      if (piv == 0.0_rk) then
        d = 0.0_rk ; return
      end if
      d = d * piv
      do j = k+1, n
        f = M(j,k) / piv
        M(j,k:n) = M(j,k:n) - f * M(k,k:n)
      end do
    end do
    
  end function det_lu

end module material_hypoplasticity_isa_igs_gis_
