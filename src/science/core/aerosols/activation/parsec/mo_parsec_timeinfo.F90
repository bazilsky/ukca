! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: Initialise time-related variables, and hold
!                              time-related subroutines
!                              Note: variables are written in readnamelists()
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
MODULE mo_parsec_timeinfo

  USE mo_parsec_kind,             ONLY: wp
  USE mo_parsec_iostreams,        ONLY: std_out, std_err
  USE mo_parsec_types,            ONLY: setup, diagnostics, bubble
  USE mo_parsec_misc,             ONLY: error_message, warning_message
  USE mo_parsec_thermotools,      ONLY: es, elet
  USE mo_parsec_constants,        ONLY: g, ca, Ra_const, Le, R_v, xmw, rgas

  USE errormessagelength_mod, ONLY: errormessagelength
  USE ereport_mod, ONLY: ereport
  USE umPrintMgr, ONLY: umPrint, umMessage

  IMPLICIT NONE

  CHARACTER(LEN=errormessagelength) :: cmessage
  CHARACTER(len=*), PARAMETER, PRIVATE :: module_name = 'mo_parsec_timeinfo'
  INTEGER :: icode

  LOGICAL, PARAMETER :: bool_write = .FALSE.

  !-------------------------------------
  ! Declare SUBROUTINEs as PUBLIC/PRIVATE
  PUBLIC :: init_time, check_time, adjust_dtsub
  PRIVATE :: init_variable_timestep_Delta_t0
  ! PRIVATE ::


  !-----------------------------------------------------------------------------
  CONTAINS
  !-----------------------------------------------------------------------------

    !-----------------------------------------------------------------------------
  !> From Hanel 1987 (see resources directory)
  !! Calculate Delta_t0 at t=0 for variable timestepping use.
  IMPURE SUBROUTINE init_variable_timestep_Delta_t0(S, B, Delta_t0_at_t0, T_at_t0, P_at_t0)
    TYPE(setup), INTENT(IN) :: S
    TYPE(bubble), INTENT(IN) :: B
    REAL(wp), INTENT(OUT) :: Delta_t0_at_t0 !< Delta_t0 at t=0, [s]
    REAL(wp), INTENT(OUT) :: T_at_t0        !< Temp at t=0, [K]
    REAL(wp), INTENT(OUT) :: P_at_t0        !< Press at t=0, [Pa]

    REAL(wp) :: f                       !< relative humidity [0,1]
    REAL(wp) :: w                       !< vertical velocity [cm s-1] !TODO: check that it should be in cm s-1
    REAL(wp) :: m_v                     !< mixing ratio [kg/kg]
    REAL(wp) :: cp                      !< specific heat capacity [J kg-1 K-1]
    REAL(wp) :: T                       !< temperature [K]
    REAL(wp) :: R                       !< gas constant of humid air [J kg-1 K-1]
    REAL(wp) :: e_v                     !< saturation vapor pressure [Pa]
    REAL(wp) :: p                       !< pressure [Pa]
    REAL(wp) :: R_d                     !< gas constant for dry air [J kg-1 K-1]
    REAL(wp) :: Lw                      !< latent heat of vaporization [J kg-1]
    REAL(wp) :: delta_f_at_t0           !< delta_f at t=0, [s-1]
    REAL(wp) :: L0                      !< latent heat of vaporization at 0degC [J kg-1]
    REAL(wp) :: L1                      !< Polynomial curve fits to Table 2.1. R. R. Rogers; M. K. Yau (1989). A Short Course in Cloud Physics (3rd ed.). Pergamon Press. p. 16. ISBN 0-7506-3215-1.

    REAL(wp) :: term1, term2

    CHARACTER(len=*), PARAMETER :: routine_name = 'init_variable_timestep_Delta_t0'

    ! Create everything we need to create equation 18
    f  = B%zssat+1.0_wp
    w  = B%zu
    R_d = Ra_const
    e_v = es(B%zt)
    p = B%zp
    m_v = (R_d/R_v) * ( (f*e_v) / (p - f*e_v) )
    cp = ca
    T  = B%zt
    T_at_t0 = B%zt !Pass out initial temperature (K)
    P_at_t0 = B%zp !Pass out initial pressure (Pa)
    R = R_d + m_v * R_v
    !NOTE: to calculate Lw, it looks like Hanel are using Polynomial curve fits to Table 2.1. R. R. Rogers; M. K. Yau (1989). A Short Course in Cloud Physics (3rd ed.). Pergamon Press. p. 16. ISBN 0-7506-3215-1.
    L0 = Le
    L1 = 2360.0 ![J kg-1]
    Lw = Le - L1 * T
    !NOTE: we may consider using: Lw = elet(T) from our thermotools package,
    !NOTE: these forms give different answers, especially since Lw in Hanel only considers the first order terms

    ! finally we can work out delta_f_at_t0 and Delta_t0_at_t0
    term1 =  ( f * g * w * (1.0_wp-m_v) ) / ( cp * T)
    term2 =  Lw / ( R_v*T - cp/R )
    delta_f_at_t0 = term1 * term2

    ! and then we can work out Delta_t0_at_t0, units [s]
    Delta_t0_at_t0 = 0.1_wp * (1.0_wp-f) / delta_f_at_t0

    IF (Delta_t0_at_t0 .lt. 0.0_wp) THEN
      CALL error_message(1, module_name, routine_name, 'Delta_t0_at_t0 < 0.0')
    END IF

    RETURN

  END SUBROUTINE init_variable_timestep_Delta_t0

  !-----------------------------------------------------------------------------
  !> Adjust the Global sub-timestep, using equation 19 from Hanel 1987
  SUBROUTINE adjust_dtsub(S, B, Delta_t0_at_t0, T_at_t0, P_at_t0, dtsub)
    TYPE(setup), INTENT(INOUT) :: S
    TYPE(bubble), INTENT(IN) :: B
    REAL(wp), INTENT(IN) :: Delta_t0_at_t0, T_at_t0, P_at_t0
    REAL(wp), INTENT(OUT) :: dtsub

    REAL(wp) :: f                                 !< Current relative humidity [0,1]
    REAL(wp) :: initial_relhum_as_fraction        !< Initial relative humidity as a fraction [0,1]

    CHARACTER(len=*), PARAMETER :: routine_name = 'adjust_dtsub'

    initial_relhum_as_fraction = S%initial_relhum / 100.0_wp
    f = B%zssat + 1.0_wp

    ! See equation 19 from Hanel 1987
    ! Modified by D. Partridge, 03/25. Testing further optimisations currently.
    ! Warning: the tuning of the global timestep is highly sensitive to the
    ! model configuration. Tuning performed against PySDM v2.107.

    IF ( f<0.98_wp ) THEN
      S%dtsub = Delta_t0_at_t0 + &
        (2.0_wp/B%zu - Delta_t0_at_t0) * ( (f - initial_relhum_as_fraction) / (1.0_wp - initial_relhum_as_fraction) )**3.0_wp

    ELSE IF ( f>0.998_wp ) THEN  !<1.0003 limit works
       S%dtsub = 0.1_wp / B%zu
       !IF (S%dtsub .gt. 2.0_wp) THEN
       ! S%dtsub = 2.0_wp
       !ELSE IF (S%dtsub .lt. 0.01_wp) THEN
       ! S%dtsub = 0.01_wp
       !END IF 

    ELSE 
       S%dtsub = 0.20_wp / B%zu  

    END IF
    !------------------------------------------------------------------------

    !TODO: Check last subroutine in this module, I'm not sure warnings makes sense with latest additions

    RETURN
  END SUBROUTINE adjust_dtsub


  !-----------------------------------------------------------------------------
  !> Calculate/populate the various timedata
  IMPURE SUBROUTINE init_time(S, B, D, ntsub, Delta_t0_at_t0, T_at_t0, P_at_t0)
    TYPE(setup), INTENT(INOUT) :: S
    TYPE(bubble), INTENT(IN) :: B
    INTEGER, INTENT(OUT) :: ntsub                 !< number of sub time-steps (for microphysics) [dimensionless]
    TYPE(diagnostics), INTENT(INOUT) :: D         !< simulation start time
    REAL(wp), INTENT(OUT) :: Delta_t0_at_t0       !< Delta_t0 at t=0, [s]
    REAL(wp), INTENT(OUT) :: T_at_t0              !< Temp at t=0, [K]
    REAL(wp), INTENT(OUT) :: P_at_t0              !< Press at t=0, [Pa]

    CHARACTER(10) :: temptime ! temporary string to hold the current time

    CHARACTER(len=*), PARAMETER :: routine_name = 'init_time'


    IF ( S%variable_timestep.eqv..TRUE. ) THEN
      CALL init_variable_timestep_Delta_t0(S, B, Delta_t0_at_t0, T_at_t0, P_at_t0)
      ntsub = 10 ! default value
    ELSE
      ! couple more useful things
      ntsub = NINT(S%dt / S%dtsub) ! use nint to round to nearest integer
    END IF


    ! create datetime (useful for creating output files)
    CALL date_and_time(D%date,temptime)
    D%time = temptime(1:6) ! chop off the milliseconds - not really needed
    D%datetime = D%date//'_'//D%time

    IF (bool_write) THEN
      WRITE(std_out,FMT='(a)') 'Time variables initialised'
    END IF

    RETURN
  END SUBROUTINE init_time


  !-----------------------------------------------------------------------------
  !>  Check the time variables.
  IMPURE SUBROUTINE check_time(dt, dtsub)
    REAL(wp), INTENT(IN) :: dt
    REAL(wp), INTENT(IN) :: dtsub

    CHARACTER(len=*), PARAMETER :: routine_name = 'check_time'

    IF (bool_write) THEN
      IF (dt.gt.2.5_wp) THEN
        WRITE(std_out,FMT='(a,f5.2,a)')   'WARNING: dt=', dt, ', dt recommended as <=2.5'
      END IF
      IF (dt.lt.0.05_wp) THEN
                WRITE(std_out,FMT='(a,f5.2,a)')   'WARNING: dt=', dt, ', dt recommended as >=0.05'
      END IF

      IF (dtsub.gt.0.1_wp)  THEN
        WRITE(std_out,FMT='(a,f5.2,a)')   'WARNING: dtsub=', dtsub, ', dtsub recommended as <=0.1'
      END IF

      IF (dtsub.lt.0.01_wp) THEN
        WRITE(std_out,FMT='(a,f5.2,a)')   'WARNING: dtsub=', dtsub, ', dtsub recommended as >=0.01'
      END IF

      IF (dt/dtsub .lt. 1e-2) THEN
        WRITE(std_out,FMT='(a)')             'WARNING: dtsub is small compared to dt.'
        WRITE(std_out,FMT='(a,f5.2,a,f5.2)') 'WARNING: dt=', dt, ', dtsub=', dtsub
      END IF

      !-----------------------------------
      !errors
      IF (dt.lt.dtsub) THEN
        WRITE(umMessage,FMT='(a,f5.2,a,f5.2)') 'ERROR: dt<dtsub, dt=', dt, ', dtsub=', dtsub
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_time failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF

      IF (dt.eq.0.0_wp) THEN
        WRITE(umMessage,FMT='(a)') 'ERROR: dt cannot be zero'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_time failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF

      IF (dtsub.eq.0.0_wp) THEN
        WRITE(umMessage,FMT='(a)') 'ERROR: dtsub cannot be zero'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_time failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF


      !-----------------------------------
      IF (bool_write) WRITE(std_out,FMT='(a)') 'Time checked OK'
    END IF

    RETURN

      END SUBROUTINE check_time


END MODULE mo_parsec_timeinfo


