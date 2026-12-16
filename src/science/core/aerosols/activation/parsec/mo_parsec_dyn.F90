! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: These subroutines (1) initialise temperature,
!                              pressure, height, and other parcel
!                              characteristics, and calculate (2) the adiabatic
!                              ascent of the parcel during a small time step,
!                              and (3) the expansion of the parcel due to latent
!                              heat release after condensation. Main dynamical
!                              parameters are declared here.
!
!                              Major Modification (vn 6): D. G. Partridge:
!                              Added code to allow for adiabatic ascent. The
!                              differential equations are from Lee and
!                              Pruppacher, 1977.
!
!  PARSEC Model Original: IMAU Cloud Parcel Model (2009).
!    Developed by G.J. Roelofs, IMAU, Utrecht University, November 2009
!  Updated to PARSEC (2023):
!    Daniel Partridge, University of Exeter
!    Paul Bowen, University of Exeter
!    Jamie Knight, University of Exeter
!  PARSEC code can be found: https://github.com/UoE-ACC/parsec
!  PARSEC-UKCA branch can be found: https://github.com/UoE-ACC/parsec-ukca
!
!  UKCA is a community model supported by The Met Office and
!  NCAS, with components provided by The University of Cambridge,
!  University of Leeds, University of Oxford and The Met Office.
!  See www.ukca.ac.uk
!
! Code Owners: D. G. Partridge (UoE), P. Bowen (UoE), J. Knight (UoE)
! Funding acknowledgements: NERC CLOSURE Grant, Reference : NE/W001713/1
!
! This file belongs in section: UKCA
!
!  Code Description:
!    Language:  FORTRAN 90
!
! ######################################################################
!
! Subroutine Interface:
! ----------------------------------------------------------------------
MODULE mo_parsec_dyn

  USE mo_parsec_constants,        ONLY: p0, g, xma, rgas, ca, epsilon
  USE mo_parsec_commons,          ONLY: naer, nl
  USE mo_parsec_kind,             ONLY: wp
  USE mo_parsec_iostreams,        ONLY: std_out, std_err
  USE mo_parsec_environ,          ONLY: get_tenv
  USE mo_parsec_thermotools,      ONLY: es, elet, tvirt, &
                                        water_vapor_mixing_ratio_env
  USE mo_parsec_types,            ONLY: setup, bubble
  USE mo_parsec_misc,             ONLY: error_message, warning_message

  IMPLICIT NONE

  CHARACTER(len=*), PARAMETER, PRIVATE :: module_name = 'mo_parsec_dyn'


  !-------------------------------------
  ! Declare SUBROUTINEs PUBLIC/PRIVATE
  PUBLIC :: init_dynamics, parcel, expand
  ! PRIVATE ::

  !-------------------------------------
  !> Declare dynamic temporaries derived type. This is used within the parcel
  !! subroutine where the prognostic variables are calculated. It makes the code
  !! much more readable than using vectors to hold temporary variables.
  TYPE dyn_temporaries
    REAL(wp) :: h                         !< Height above surface level [m]
    REAL(wp) :: u                         !< Updraft [m s-1]
    REAL(wp) :: p                         !< Pressure [n m-2]
    REAL(wp) :: t                         !< Air temperature [k]
    REAL(wp) :: rad                       !< Bubble radius [m]
    REAL(wp) :: q                         !< Vapour mixing ratio [g_h2o g_air-1]
    REAL(wp) :: lwc                       !< Water mixing ratio [g_h2o g_air-1]
    REAL(wp) :: Tenv                      !< Environment temp [K]
    REAL(wp) :: ssat                      !< Saturation ratio [dimensionless]
  END TYPE dyn_temporaries
  INTERFACE OPERATOR(*)
    MODULE PROCEDURE multiply_dyn_temporaries
  END INTERFACE
  INTERFACE OPERATOR(+)
    MODULE PROCEDURE add_dyn_temporaries
  END INTERFACE

  !-----------------------------------------------------------------------------
  CONTAINS
  !-----------------------------------------------------------------------------
  
  !-----------------------------------------------------------------------------
  !> Multiply a dynamic temporaries derived type by a scalar, this overloads the * operator
  FUNCTION multiply_dyn_temporaries(val, x) result(res)
    type(dyn_temporaries), intent(in) :: val
    real(wp), intent(in) :: x
    type(dyn_temporaries) :: res
    res%h     = x * val%h
    res%u     = x * val%u
    res%p     = x * val%p
    res%T     = x * val%T
    res%rad   = x * val%rad
    res%q     = x * val%q
    res%lwc   = x * val%lwc
    res%Tenv  = x * val%Tenv
    res%ssat  = x * val%ssat
  END FUNCTION multiply_dyn_temporaries

  !-----------------------------------------------------------------------------
  !> Add two dynamic temporaries derived types, this overloads the + operator
  FUNCTION add_dyn_temporaries(val_1, val_2) result(res)
    type(dyn_temporaries), intent(in) :: val_1
    type(dyn_temporaries), intent(in) :: val_2
    type(dyn_temporaries) :: res
    res%h     = val_1%h    + val_2%h
    res%u     = val_1%u    + val_2%u
    res%p     = val_1%p    + val_2%p
    res%T     = val_1%T    + val_2%T
    res%rad   = val_1%rad  + val_2%rad
    res%q     = val_1%q    + val_2%q
    res%lwc   = val_1%lwc  + val_2%lwc
    res%Tenv  = val_1%Tenv + val_2%Tenv
    res%ssat  = val_1%ssat + val_2%ssat
  END FUNCTION add_dyn_temporaries


  !-----------------------------------------------------------------------------
  !> Initialises temperature, pressure, humidity etc
  IMPURE SUBROUTINE init_dynamics(S, B)
    TYPE(setup), INTENT(IN) :: S        !< setup properties
    TYPE(bubble), INTENT(INOUT) :: B    !< bubble properties

    ! CHARACTER(len=*), PARAMETER :: routine_name = 'init_dynamics'

    ! copy initial namelist data into variables
    B%zh     = S%initial_height
    B%zh0    = S%initial_height
    B%zh00   = S%initial_height
    B%zrad   = S%initial_radius
    B%zt     = S%initial_temperature
    B%zp     = S%initial_pressure
    B%zu     = S%updraft

    ! Only calculate zt/ and zp for pseudo-adiabatic ascent simulations)
    IF (S%iupadiabat .eqv. .FALSE.) THEN
      CALL get_tenv(S, B%zh, B%zt, B%tlapse)
      B%zp = p0 * exp( -g*xma / (rgas*B%zt)*B%zh / 1000.0_wp ) !TODO: is this 1000. rhow?
    END IF

     B%zssat = (S%initial_relhum/100.0_wp) - 1.0_wp
    B%zq    = epsilon * (B%zssat+1.0_wp) * es(B%zt) / B%zp
    B%zlwc  = 0.0_wp
    B%ztenv = B%zt

    ! Air density, rhoa, in [g m-3]
    B%rhoa = ( B%zp*xma ) / ( rgas*B%zt )

    ! factor dilution parcel by dv/dt by entrainment and expansion initialised
    ! zdilut is later modified by parcel if entr>0
    B%zdilut  = 1.0_wp

    RETURN
  END SUBROUTINE init_dynamics


  !-----------------------------------------------------------------------------
  !> Calculates parcel adiabatic ascent.
  !! The differential equations are from Lee and Pruppacher, 1977.
  !! See: Lee, IY., Pruppacher, H.R. A comparative study on the growth of cloud
  !! drops by condensation using an air parcel model with and without
  !! entrainment. PAGES 115, 523–545 (1977). https://doi.org/10.1007/BF00876119
  IMPURE SUBROUTINE parcel(S, B)
    TYPE(setup), INTENT(IN) :: S        !< setup properties
    TYPE(bubble), INTENT(INOUT) :: B    !< bubble properties

    INTEGER, PARAMETER :: nmini = 1     !< Number of sub-time steps
    INTEGER :: iter, il

    REAL(wp) :: entr                    !< Entrainment parameter [dimensionless]
    REAL(wp) :: ddt                     !< Sub-timestep [s]
    REAL(wp) :: Tv                      !< Virtual temperature [K]
    REAL(wp) :: Le                      !< Latent heat of vapourization in [J kg-1]
    REAL(wp) :: wvi                     !< Vapour mixing ratio [kg_h2o kg_air-1]
    REAL(wp) :: Tiv                     !< Environmental virtual temperature [K]
    REAL(wp) :: esat                    !< Saturation water vapour pressure over water [Pa]
    REAL(wp) :: psi                     !< !TODO: check and fill in this variable
    REAL(wp) :: dTdz                    !< dT/dz [K m-1]

    ! CHARACTER(len=*), PARAMETER :: routine_name = 'parcel'

    TYPE(dyn_temporaries) :: Dtemp
    TYPE(dyn_temporaries) :: Dpack


    !-------------------------------------------------------
    ! Unpack dynair
    Dpack%h    = B%zh                   !< Height above surface level [m]
    Dpack%u    = B%zu                   !< Updraft [m s-1]
    Dpack%p    = B%zp                   !< Pressure [n m-2]
    Dpack%T    = B%zt                   !< Air temperature [k]
    Dpack%rad  = B%zrad                 !< Bubble radius [m]
    Dpack%q    = B%zq                   !< Vapour mixing ratio [g_h2o g_air-1]
    Dpack%lwc  = B%zlwc                 !< Water mixing ratio [g_h2o g_air-1]
    Dpack%Tenv = B%ztenv                !< Environment temp [K]
    Dpack%ssat = B%zssat                !< Saturation ratio [dimensionless]

    !-------------------------------------------------------
    ! Solve differential equations for parcel ascent
    ddt = S%dtsub/REAL(nmini, kind=wp)

    DO iter = 1, nmini

      entr = S%entrainment_param/dpack%rad
      Tv = tvirt(dpack%T, dpack%q)
      Le = elet(dpack%T)

      !-------------------------------------------------------------------------
      !*************************************************************************
      !-------------------------------------------------------------------------
      !! (only calculate Tenv if running pseudo-adiabatic simulations)
      IF (S%iupadiabat .eqv. .FALSE.) THEN
        !-------------------------------
        ! * PSEUDO-ADIABATIC DYNAMICS *
        !-------------------------------

        CALL get_tenv(S, dpack%h, B%zt, dTdz)

        ! Water vapour mixing ratio virt temp in environmental air
        wvi = water_vapor_mixing_ratio_env(dpack%h, dpack%Tenv)
        Tiv = tvirt(dpack%Tenv, wvi)

        ! Differential equations :: Pseudo-adiabatic case
        dtemp%h = dpack%u                                                     ! dz/dt
        IF (S%iupconst .eqv. .TRUE.) THEN
          dtemp%u = 0.0_wp
        ELSE
          ! du/dt (Eq. 7 in Lee & Prupp 1977)
          dtemp%u = (g/1.5_wp) * ((Tv - Tiv)/Tiv - dpack%lwc) - entr*dpack%u**2      ! du/dt
        END IF
        dtemp%Tenv = dTdz*dpack%u
        IF (dpack%h .gt. 5100.0_wp) dtemp%Tenv = 0.0_wp                           ! dtenv/dt
        dtemp%p = -1.0e-3*g*xma*dpack%p/rgas*(dpack%u/ dpack%Tenv - dpack%h*dtemp%Tenv/dpack%Tenv**2)     ! dp/dt
        dtemp%lwc = -entr*dpack%lwc*dpack%u
        ! dT/dt (Eq. 1 in Lee & Prupp, 1977; latent heat term is in SUBROUTINE expand;
        ! environment mixing ratio has been assumed to be equal to the mixing ratio of the parcel)
        dtemp%T = -g*dpack%u/ca - entr*(dpack%T - dpack%Tenv)*dpack%u
        dtemp%rad = (dpack%rad/3.0_wp)*(entr*dpack%u - dtemp%p/dpack%p + dtemp%T/dpack%T)          ! dr/dt
        dtemp%q = -entr*(dpack%q - wvi)*dpack%u                             ! dwg/dt
        ! ds/dt (Eq. 3 in Lee & Prupp, 1977); dwv/dt = 0 here as this is done in subroutine expand
        dtemp%ssat = (dpack%ssat + 1.0_wp) *  &
                    (dtemp%q/dpack%q - (epsilon*Le*dtemp%T*xma*1.e-3_wp / (rgas*dpack%T**2) - dtemp%p/dpack%p))       ! ds/dt

        !-----------------------------------------------------------------------
        !***********************************************************************
        !-----------------------------------------------------------------------
      ELSE !! IF (S%iupadiabat .eqv. .TRUE.) THEN
        !-------------------------------
        !  *** ADIABATIC DYNAMICS ***
        !-------------------------------

        ! Run model in adiabatic mode (Eq. from Lee and Pruppacher, 1977)
        ! Key modifications:Replace Tenv with T in equations.

        dtemp%h = dpack%u ! dz/dt
        IF (S%iupconst .eqv. .TRUE.) THEN
          dtemp%u = 0.0_wp
        ELSE
          ! Cannot use as no temperature profile input
          !      dtemp%u=(g/1.5)* &
          !          ((Tv-Tiv)/Tiv-dpack%lwc)-entr*dpack%u**2           ! du/dt
        END IF
        ! Do not use environmental (profile temperature), so set to 0.
        ! This results in dpack%Tenv=dpack(T) when CALL get_tenv cancelled above.
        dtemp%Tenv = 0.0_wp

        ! dp/dt should equal Eq.4 in Lee & Prupp: Replace Tenv with T
        dtemp%p = -1.0e-3_wp*g*xma*dpack%p/rgas*(dpack%u/dpack%T)         ! dp/dt

        !This term is always zero with entrainment turned off
        dtemp%lwc = -entr*dpack%lwc*dpack%u

        !Modify dt/dt by removing entrainment term (as zero anyway)
        dtemp%T = -g*dpack%u/ca                                               ! dT/dt

        dtemp%rad = (dpack%rad/3.0_wp)*(entr*dpack%u - dtemp%p/dpack%p + dtemp%T/dpack%T)          ! dr/dt

        !Term always zero for adiabatic case.
        !dwl/dt in Eq. (2) in Lee & Prupp performed in subroutine EXPAND.
        dtemp%q = 0.0_wp!-entr*(dpack%q - wvi)*dpack%u                      ! dwg/dt

        !Due to above mods ds/dt should now follow Eq. (3) In Lee & Prupp
        dtemp%ssat = (dpack%ssat + 1.0_wp) * &
          ( dtemp%q/dpack%q - (epsilon*Le*dtemp%T*xma*1.0e-3_wp/(rgas*dpack%T**2) - dtemp%p/dpack%p) )    ! ds/dt

      END IF
      !-------------------------------------------------------------------------
      !*************************************************************************
      !-------------------------------------------------------------------------

      dpack = dpack + dtemp*ddt         ! add increment

    END DO


    !-----------------------------------------------------
    ! Re-pack everything, ready to return
    B%zh    = dpack%h
    B%zu    = dpack%u
    B%zp    = dpack%p
    B%zt    = dpack%T
    B%zrad  = dpack%rad
    B%zq    = dpack%q
    B%zlwc  = dpack%lwc
    B%ztenv = dpack%Tenv
    B%zssat = dpack%ssat


    !-------------------------------------------------------
    ! Dilution of aerosol concentration due to entrainment

    IF (B%zu .ne. 0.0_wp) THEN
      entr = S%entrainment_param/B%zrad*B%zu*S%dtsub
    ELSE
      entr = 0.0_wp
    END IF

    ! In downdraft parcel contents simply detrain
    IF (entr .gt. 0.0_wp) THEN
      B%fa = B%fa*(1.0_wp-entr)
      B%fa_coa = B%fa_coa*(1.0_wp-entr)
      !TODO: This code needs to be brought in for use with the fa_env switch.
      ! For entraining aerosol particles, this code needs finishing
      ! when new particles are entrained, change this to
      ! DGP: Note - this is unfinished currently, G-J Roelofs was in process of adapting code from 1.5D model:
      ! Derksen, J. W. B., Roelofs, G.-J. H., and Röckmann, T.: &
      ! Influence of entrainment of CCN on microphysical properties of warm cumulus, Atmos. Chem. Phys., &
      ! 9, 6005–6015, https://doi.org/10.5194/acp-9-6005-2009, 2009.
      IF (S%entrain_aerosols) THEN
        B%fa=B%fa-1.0_wp*entr*(B%fa-S%fa_env)
        DO il=1,nl
          B%xliq(il,:,:) = (B%fa*B%xliq(il,:,:)+(entr*S%fa_env*exp(-B%zh/2000.0_wp))*S%xliq_env(il,:,:)) &
          / (B%fa+entr*S%fa_env*exp(-B%zh/2000.0_wp))
        END DO
        B%rd=( (B%fa*B%rd**3)/(B%fa+entr*S%fa_env*exp(-B%zh/2000.0_wp)) ) ** (1.0_wp/3.0_wp)
        B%fa=B%fa+S%fa_env
      END IF
    END IF
    B%zdilut = B%zdilut*(1.0_wp-entr)


    !-----------------------------------
    RETURN
  END SUBROUTINE parcel


  !-----------------------------------------------------------------------------
  !> Calculates and updates parcel properties due to expansion from latent heat
  !! release after condensation
  PURE ELEMENTAL SUBROUTINE expand(dwl, B)
    REAL(wp), INTENT(IN)    :: dwl      !< change in liquid water content [kg_h2o  kg_air-1]
    TYPE(bubble), INTENT(INOUT) :: B    !< bubble properties

    REAL(wp) :: dtemp

    ! CHARACTER(len=*), PARAMETER :: routine_name = 'expand'

    B%zq    = B%zq - dwl
    dtemp = elet(B%zt) * dwl/ca
    B%zt    = B%zt + dtemp
    B%zrad  = B%zrad + B%zrad*dtemp / (3.0_wp*B%zt)
    B%zssat = B%zq*B%zp / (epsilon*es(B%zt)) - 1.0_wp
    B%rhoa  = B%zp*xma / (rgas*B%zt)

    RETURN
  END SUBROUTINE expand


END MODULE mo_parsec_dyn


