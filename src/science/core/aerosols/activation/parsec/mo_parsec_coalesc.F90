! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
! Description: PARSEC MODULE: Module relates to coalescence, and precipitation.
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
MODULE mo_parsec_coalesc

  USE mo_parsec_commons,          ONLY: nl, naer
  USE mo_parsec_constants,        ONLY: T00, p0, avo, g, rcmin, pi43, sqrt2, &
                                        pi, air_molecule_diameter, air_weight, &
                                        rhow, eta0
  USE mo_parsec_iostreams,        ONLY: std_out, std_err
  USE mo_parsec_kind,             ONLY: wp
  USE mo_parsec_trindex,          ONLY: ihp
  USE mo_parsec_types,            ONLY: setup, bubble, nonsense
  USE mo_parsec_misc,             ONLY: error_message, warning_message, &
                                        cube_root

  USE errormessagelength_mod, ONLY: errormessagelength
  USE ereport_mod, ONLY: ereport
  USE umPrintMgr, ONLY: umPrint, umMessage

  IMPLICIT NONE

  CHARACTER(len=errormessagelength) :: cmessage
  CHARACTER(len=*), PARAMETER, PRIVATE :: module_name = 'mo_parsec_coalesc'
  INTEGER :: icode


  !-------------------------------------
  ! Declare subroutines PUBLIC/PRIVATE
  PUBLIC :: init_coalesc, coalesc
  PRIVATE :: zkernel, vter, collide, kinematic_viscosity, dynamic_viscosity


  !-----------------------------------------------------------------------------
  CONTAINS
  !-----------------------------------------------------------------------------


  !-----------------------------------------------------------------------------
  !> Initialises precipitation variables. Initialisation of the precipitation
  !! drop size distribution, number concentration and chemical composition.
  IMPURE SUBROUTINE init_coalesc(S, rd_coa)
    TYPE(setup), INTENT(INOUT) :: S
    REAL(wp), INTENT(INOUT) :: rd_coa(S%na_coa)               !< wet radius of precipitation sized drops [m]

    INTEGER :: ja

    ! CHARACTER(len=*), PARAMETER :: routine_name = 'init_coalesc'

    REAL(wp), PARAMETER :: rmin = 2.0_wp    !< lower boundary of wet aerosol sizes [um] [microns]
    REAL(wp), PARAMETER :: rmax = 2000.0_wp !< upper boundary of wet aerosol sizes [um] [microns]
    ! DGP: Careful selection of these limits are required depending on model bin resolution selected (icpm_commons) &
    ! New users of model should not modify. !NOTE: consider moving these to DEVELOPER NAMELIST later


    ! Calculate precipitation drop radii - fixed size
    S%dra_coa = (rmax/rmin)**(1.0_wp/REAL(S%na_coa-1,KIND=wp))
    DO ja = 1, S%na_coa
      rd_coa(ja) = rmin*1e-6*S%dra_coa**(ja-1)
    END DO

    ! Calculate difference in precipitation drop diameter bins
    S%dda_coa = 2.0_wp * S%dra_coa

    RETURN
  END SUBROUTINE init_coalesc


  !-----------------------------------------------------------------------------
  !> Calculates collision-coalescence and accretion in the following order:
	!! - half timestep: coalescence between precipitation and precipitation
	!! - whole step: between precipitation and cloud
	!! - half timestep: coalescence between precipitation and precipitation
	!! - whole step: between cloud and cloud
  !!
  !! Note: If irainfall in ini/control.dat is set to TRUE, the routine also
  !! calculates gravitational sedimentation of precipitation drops.
  IMPURE SUBROUTINE coalesc(S, B)
    TYPE(setup), INTENT(IN) :: S
    TYPE(bubble), INTENT(INOUT) :: B

    REAL(wp) :: prain                   !< Total rainfall [mm h-1]
    REAL(wp) :: prainrad                !< Average raindrop size [m]
    REAL(wp) :: pcumrain                !< Accumulated rainfall [mm]
    REAL(wp) :: prainconc               !< Number of raindrops [particles g_air-1 s-1]
    REAL(wp) :: prainph                 !< Rain pH [mol g-1]
    REAL(wp) :: xliq_12(nl, 2)          !< Concentrations in liquid phase in precipitation sized drops 1 & 2 [molecules particle-1]
    REAL(wp) :: fa_12(2)                !< Aerosol number concentration of precipitation drops 1 & 2 [particles g_air-1]
    REAL(wp) :: rd_12(2)                !< Radius of particles 1 & 2 [m]
    REAL(wp) :: v_12(2)                 !< Velocity of particles 1 & 2 [m s-1]
    REAL(wp) :: dtk                     !< Sub-timestep [s]
    REAL(wp) :: dcloud                  !< Cloud thickness [m]
    REAL(wp) :: zrainlwc                !< Liquid water content (lwc), in [m3 g-1]
    REAL(wp) :: fr(S%na_coa)            !< Outgoing water fraction per second [dimensionless]
    REAL(wp) :: fa_coa2(S%na_coa)       !< Number concentration of precipitation sized drops [particles g_air-1]
    REAL(wp) :: xliq_coa2(nl, S%na_coa) !< Concentrations in liquid phase in precipitation sized drops [molecules particle-1]
    INTEGER :: j1, j2, jt, ja, jt1, jt2 !< Various indexes for loops
    INTEGER :: ic1, ic2                 !< Droplet indexes
    INTEGER :: na_help
    INTEGER :: ik

    ! CHARACTER(len=*), PARAMETER :: routine_name = 'coalesc'

    !-------------------------------------------------------
    ! Step 1: Calculate terminal fall velocities of
    !         cloud and precipitation drops
    !-------------------------------------------------------
    DO ja = 1, S%na
      DO jt = 1, S%nat
        B%vter_cl(jt, ja) = vter(S, B%rd(jt, ja), B%zt, B%zp, B%rhoa)
      END DO
    END DO

    DO ja = 1, S%na_coa
      B%vter_coa(ja) = vter(S, B%rd_coa(ja), B%zt, B%zp, B%rhoa)
    END DO


    !-------------------------------------------------------
    ! Step 2: Perform coalescence
    !-------------------------------------------------------
    dtk = S%dt/REAL(S%kprecip,KIND=wp)

    DO ik = 1, S%kprecip

      !-----------------------------------------------------
      ! Step 2a: Prepare target distribution
      !-----------------------------------------------------
      fa_coa2 = 0.0_wp
      xliq_coa2 = 0.0_wp

      !-----------------------------------------------------
      ! Step 2c: PP:
      !          Coalescence between precipitation sized drops
      !-----------------------------------------------------
      ic2 = 2 ! index for the large colliding drops
      ic1 = 1 ! index for the small colliding drops
      DO j2 = S%na_coa, 1, -1
        IF (B%fa_coa(j2) .gt. 1e-20) THEN

          DO j1 = 1, j2

            IF (B%fa_coa(j1) .gt. 1e-20) THEN

              fa_12(ic1) = B%fa_coa(j1)
              fa_12(ic2) = B%fa_coa(j2)
              rd_12(ic1) = B%rd_coa(j1)
              rd_12(ic2) = B%rd_coa(j2)
              v_12(ic1)  = B%vter_coa(j1)
              v_12(ic2)  = B%vter_coa(j2)
              xliq_12(:, ic1) = B%xliq_coa(:, j1)
              xliq_12(:, ic2) = B%xliq_coa(:, j2)

              CALL collide(S, dtk/2, B%zt, B%rhoa, fa_12, rd_12, v_12, xliq_12, fa_coa2, B%rd_coa, xliq_coa2, 1, j2)

              B%fa_coa(j1) = fa_12(ic1)
              B%fa_coa(j2) = fa_12(ic2)

            END IF

          END DO

        END IF
      END DO

      !-----------------------------------------------------
      ! Step 2d: PC:
      !          coalescence between precipitation
      !          sized drops and cloud drops
      !-----------------------------------------------------
      DO j2 = S%na_coa, 1, -1
        IF (B%fa_coa(j2) .gt. 1e-20) THEN

          DO j1 = 1, S%na
            DO jt = 1, S%nat

              IF (B%fa(jt, j1) .gt. 1e-20) THEN

                IF (B%rd_coa(j2) .ge. B%rd(jt, j1)) THEN
                  ic2 = 2
                  ic1 = 1
                  ! --- B%rd_coa < B%rd highly inefficient thus not considered
                  ! ELSE IF (B%rd_coa(j2).lt.B%rd(jt,j1)) THEN
                  !   ic2=1
                  !   ic1=2
                  ! END IF

                  fa_12(ic1) = B%fa(jt, j1)
                  fa_12(ic2) = B%fa_coa(j2)
                  rd_12(ic1) = B%rd(jt, j1)
                  rd_12(ic2) = B%rd_coa(j2)
                  v_12(ic1) = B%vter_cl(jt, j1)
                  v_12(ic2) = B%vter_coa(j2)
                  xliq_12(:, ic1) = B%xliq(:, jt, j1)
                  xliq_12(:, ic2) = B%xliq_coa(:, j2)

                  CALL collide(S, dtk, B%zt, B%rhoa, fa_12, rd_12, v_12, xliq_12, fa_coa2, B%rd_coa, xliq_coa2, 1, j2)

                  B%fa(jt, j1) = fa_12(ic1)
                  B%fa_coa(j2) = fa_12(ic2)

                END IF
              END IF

            END DO

          END DO

        END IF
      END DO


      !-----------------------------------------------------
      ! Step 2e: PP:
      !          Coalescence between precipitation sized drops
      !-----------------------------------------------------
      ic2 = 2 ! index for the large colliding drops
      ic1 = 1 ! index for the small colliding drop
      DO j2 = S%na_coa, 1, -1
        IF (B%fa_coa(j2) .gt. 1e-20) THEN

          DO j1 = 1, j2

            IF (B%fa_coa(j1) .gt. 1e-20) THEN

              fa_12(ic1) = B%fa_coa(j1)
              fa_12(ic2) = B%fa_coa(j2)
              rd_12(ic1) = B%rd_coa(j1)
              rd_12(ic2) = B%rd_coa(j2)
              v_12(ic1) = B%vter_coa(j1)
              v_12(ic2) = B%vter_coa(j2)
              xliq_12(:, ic1) = B%xliq_coa(:, j1)
              xliq_12(:, ic2) = B%xliq_coa(:, j2)

              CALL collide(S, dtk/2, B%zt, B%rhoa, fa_12, rd_12, v_12, xliq_12, fa_coa2, B%rd_coa, xliq_coa2, 1, j2)

              B%fa_coa(j1) = fa_12(ic1)
              B%fa_coa(j2) = fa_12(ic2)

            END IF

          END DO

        END IF
      END DO


      !-----------------------------------------------------
      ! Step 2f: CC: Coalescence between cloud drops
      !-----------------------------------------------------
      DO jt2 = 1, S%nat
        DO j2 = S%na, 1, -1

          IF (B%fa(jt2, j2) .gt. 1e-20) THEN

            DO jt1 = 1, S%nat

              na_help = S%na
              IF (jt1 == jt2) na_help = j2 - 1

              DO j1 = 1, na_help

                IF ( (B%fa(jt1, j1).gt.1e-20) .AND. ((B%rd(jt2, j2).ge.rcmin).OR.(B%rd(jt1, j1).ge.rcmin)) ) THEN !TODO: change the order of these if statements, maybe B%rd checks should go first?

                  IF (B%rd(jt2, j2) .ge. B%rd(jt1, j1)) THEN
                    ic2 = 2
                    ic1 = 1
                  ELSE
                    ic2 = 1
                    ic1 = 2
                  END IF

                  fa_12(ic1) = B%fa(jt1, j1)
                  fa_12(ic2) = B%fa(jt2, j2)
                  rd_12(ic1) = B%rd(jt1, j1)
                  rd_12(ic2) = B%rd(jt2, j2)
                  v_12(ic1)  = B%vter_cl(jt1, j1)
                  v_12(ic2)  = B%vter_cl(jt2, j2)
                  xliq_12(:, ic1) = B%xliq(:, jt1, j1)
                  xliq_12(:, ic2) = B%xliq(:, jt2, j2)

                  CALL collide(S, dtk, B%zt, B%rhoa, fa_12, rd_12, v_12, xliq_12, fa_coa2, B%rd_coa, xliq_coa2, 0, 1)

                  B%fa(jt1, j1) = fa_12(ic1)
                  B%fa(jt2, j2) = fa_12(ic2)

                END IF

              END DO
            END DO

          END IF

        END DO
      END DO


      !-----------------------------------------------------
      ! Step 2g: --- Finish coalescence ---
      !-----------------------------------------------------
      DO j1 = 1, S%na_coa
        IF ( (B%fa_coa(j1) + fa_coa2(j1)) .gt. 1e-20 ) THEN
          B%xliq_coa(:, j1) = (B%fa_coa(j1)*B%xliq_coa(:, j1) + fa_coa2(j1)*xliq_coa2(:, j1)) / (B%fa_coa(j1) + fa_coa2(j1))
        END IF
      END DO
      B%fa_coa = B%fa_coa + fa_coa2

    END DO


    !-------------------------------------------------------
    ! Step 3: Fall-out of rain
    !-------------------------------------------------------
    IF (S%irainfall .neqv. .FALSE.) THEN

      fr = B%vter_coa/B%zrad                                   ! Outgoing water fraction per second
      prainconc = SUM(fr*B%fa_coa)

      IF (prainconc .gt. 0) THEN                            ! Calculate rain pH
        prainph  = SUM(B%xliq_coa(ihp, :)*fr*B%fa_coa)/avo      ! H+ in mol/g
        zrainlwc = SUM(pi43*fr*B%fa_coa*B%rd_coa**3)            ! lwc in m3/g
        IF (prainph .gt. 0.0_wp) THEN
          prainph  = -log10(prainph/(1.e3_wp*zrainlwc)) ! ph in [mol dm-3]
        ELSE
          prainph = 7.0_wp
        END IF
      ELSE
        prainph = -9.99_wp
      END IF

      dcloud = B%zrad*0.5_wp*sqrt2                           ! Cloud thickness: rad*sqrt(2)/2
      prain = SUM(pi43*fr*B%fa_coa*B%rd_coa**3)                 ! Total rain (mm/s)
      prain = 1000*B%rhoa*prain*3600.0_wp*dcloud               ! Total rain (mm/h)

      pcumrain = B%zrainpar(3) + prain*S%dt/3600.0_wp

      prainrad = SUM(fr*B%fa_coa*B%rd_coa**3)/prainconc         ! Average radius of precipitation drops (m)
      prainrad = cube_root(prainrad)

      B%fa_coa = (1.0_wp-S%dt*fr)*B%fa_coa

    ELSE
      prain    = 0.0_wp
      prainrad = 0.0_wp
      pcumrain = 0.0_wp
      prainconc= 0.0_wp
      prainph  = 0.0_wp
    END IF


    !-------------------------------------------------------
    ! Step 4: --- Pack B%zrainpar vector to return ---
    !-------------------------------------------------------
    B%zrainpar(1) = prain
    B%zrainpar(2) = prainrad
    B%zrainpar(3) = pcumrain
    B%zrainpar(4) = prainconc
    B%zrainpar(5) = prainph


    RETURN
  END SUBROUTINE coalesc


  !-----------------------------------------------------------------------------
  !> Calls collection kernel routine and calculates water transformation between
  !! drop bins.
  IMPURE SUBROUTINE collide(S, dt, pt, prho, fa_12, rd_12, v_12, xliq_12, fa_coa2, rd_coa, xliq_coa2, ifc, ic0)
    TYPE(setup), INTENT(IN) :: S
    REAL(wp), INTENT(IN)    :: dt                           !< Time step [s]
    REAL(wp), INTENT(IN)    :: pt                           !< Temperature [K]
    REAL(wp), INTENT(IN)    :: prho                         !< Density of air [kg m-3]
    REAL(wp), INTENT(INOUT) :: fa_12(2)                     !< Aerosol number concentration of precipitation drops 1 & 2 [particles g_air-1]
    REAL(wp), INTENT(IN)    :: rd_12(2)                     !< Radius of particles 1 & 2 [m]
    REAL(wp), INTENT(IN)    :: v_12(2)                      !< Velocity of particles 1 & 2 [m s-1]
    REAL(wp), INTENT(IN)    :: xliq_12(nl, 2)               !< Concentrations in liquid phase in precipitation sized drops 1 & 2 [molecules particle-1]
    REAL(wp), INTENT(INOUT) :: fa_coa2(S%na_coa)              !< Number concentration of precipitation sized drops [particles g_air-1]
    REAL(wp), INTENT(IN)    :: rd_coa(S%na_coa)               !< Wet radius of precipitation sized drops [m]
    REAL(wp), INTENT(INOUT) :: xliq_coa2(nl, S%na_coa)        !< Concentrations in liquid phase in precipitation sized drops [molecules particle-1]
    INTEGER, INTENT(IN) :: ifc                              !< Unused variable
    INTEGER, INTENT(IN) :: ic0

    REAL(wp) :: df1         !< Change in aerosol number concentration of precipitation drop 1 [particles g_air-1]
    REAL(wp) :: df2         !< Change in aerosol number concentration of precipitation drop 2 [particles g_air-1]
    REAL(wp) :: zkrn        !< Collision kernel for gravitational collection. [g particle-1 s-1]
    REAL(wp) :: fac         !<
    REAL(wp) :: ffac(2)     !<
    REAL(wp) :: rc          !<
    INTEGER :: ic           !<

    CHARACTER(len=*), PARAMETER :: routine_name = 'collide'

    ! Calculate coalescence
    ! df=zkernel(rd_12(1),v_12(1),rd_12(2),v_12(2))*fa_12(1)*fa_12(2)*dt
    ! NOTE: kernel is doubled
    zkrn = 2.0_wp*zkernel(pt, prho, rd_12(1), v_12(1), rd_12(2), v_12(2))

    df1 = fa_12(1)*(1.0_wp - exp(-zkrn*fa_12(2)*dt))
    df1 = min(df1, fa_12(1))
    df2 = fa_12(2)*(1.0_wp - exp(-zkrn*fa_12(1)*dt))
    df2 = min(df2, fa_12(2))

    IF (df2 .gt. 1e-20_wp) THEN

      !---------------------------------
      ! Calculate resulting radius
      rc = cube_root( (df1*rd_12(1)**3 + df2*rd_12(2)**3)/df2 )
      IF (rc .lt. rd_coa(1) .or. rc .gt. rd_coa(S%na_coa)) RETURN

      !---------------------------------
      ! Find position in coa array
      ic = ic0
      DO WHILE (rc .gt. rd_coa(ic) .and. ic .le. S%na_coa-1)
        ic = ic + 1
      END DO

      !---------------------------------
      fac = (rd_coa(ic)**3 - rc**3)/(rd_coa(ic)**3 - rd_coa(ic-1)**3)
      if (fac .lt. 0.0_wp .or. fac .gt. 1.0_wp) then
        WRITE(umMessage,FMT='(a,I1,f10.6,I6,f10.6,f10.6)') 'oh no', fac, ic, rc, rd_coa(ic)
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'growth failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF

      !---------------------------------
      ffac(1) = fac
      ffac(2) = (1.0_wp-fac)

      !---------------------------------
      IF (ffac(1)*df2 .gt. 1e-20_wp) THEN
        xliq_coa2(:, ic-1) = &
        (fa_coa2(ic-1)*xliq_coa2(:,ic-1) + ffac(1)*(df1*xliq_12(:,1) + df2*xliq_12(:,2))) / (fa_coa2(ic-1) + ffac(1)*df2)
      END IF

      IF (ffac(2)*df2 .gt. 1e-20_wp) THEN
        xliq_coa2(:, ic) = &
        (fa_coa2(ic)*xliq_coa2(:,ic) + ffac(2)*(df1*xliq_12(:,1) + df2*xliq_12(:,2))) / (fa_coa2(ic) + ffac(2)*df2)
      END IF

      fa_coa2(ic-1) = fa_coa2(ic-1) + ffac(1)*df2
      fa_coa2(ic)   = fa_coa2(ic) + ffac(2)*df2

    ELSE

      df1 = 0.0_wp
      df2 = 0.0_wp

    END IF

    fa_12(1) = fa_12(1) - df1
    fa_12(2) = fa_12(2) - df2

    RETURN
  END SUBROUTINE collide


  !-----------------------------------------------------------------------------
  !> Calculates the dynamic viscosity of air [kg m−1 s−1].
  !> Using Pruppacher & Klett (2nd Ed.) definition 10-141a, 10-141b.
  PURE FUNCTION dynamic_viscosity(pt)
    REAL(wp), INTENT(IN) :: pt          !< temperature [K]
    REAL(wp) :: dynamic_viscosity       !< Dynamic viscosity of air [kg m−1 s−1]

    ! CHARACTER(len=*), PARAMETER :: routine_name = 'dynamic_viscosity'

    !-----------------------------------
    ! Method 1 - slowest but most accurate: From M.Jacobson, eq 4.54
    ! dynamic_viscosity = (5./(16.*avo*air_molecule_diameter)) * sqrt((air_weight*avo*pt)/pi)

    !-----------------------------------
    ! Method 2 (faster, an approximation) : From M.Jacobson, eq 4.54
    ! dynamic_viscosity = 1.8325e-5 * (416.16/(pt+120.)) * (pt/296.16)**1.5

    !-----------------------------------
    ! Method 3 - also fast, from ! pruppacher & Klett (2nd Ed.) 10-141a, 10-141b
    IF (pt .ge. 273.15_wp) THEN
      dynamic_viscosity = (1.718_wp + .0049_wp*(pt - 273.15_wp))*1.e-5_wp
    ELSE
      dynamic_viscosity = (1.718_wp + .0049_wp*(pt - 273.15_wp) - 1.2e-5_wp*(pt - 273.15_wp)**2)*1e-5_wp
    END IF


    RETURN
  END FUNCTION


  !-----------------------------------------------------------------------------
  !>  Calculates the kinematic viscosity of air [m2 s−1].
  !>  From M.Jacobson, eq 4.55.
  PURE FUNCTION kinematic_viscosity(pt,prho)
    REAL(wp), INTENT(IN) :: pt          !< temperature [K]
    REAL(wp), INTENT(IN) :: prho        !< density [kg m-3]
    REAL(wp) :: kinematic_viscosity     !< kinematic viscosity of air [m2 s−1]

    CHARACTER(len=*), PARAMETER :: routine_name = 'kinetic_viscosity'

    kinematic_viscosity = dynamic_viscosity(pt)/prho

    RETURN
  END FUNCTION


  !-----------------------------------------------------------------------------
  !> Calculates collision kernel for gravitational collection. Calculation
  !! according to M. Jacobson, *Fundamentals of Atmospheric Modeling*, 2nd ed.
  !! See section 15.6.3.
  PURE FUNCTION zkernel(pt, prho, r1, v1, r2, v2)
    REAL(wp), INTENT(IN) :: pt          !< Air temperature [K]
    REAL(wp), INTENT(IN) :: prho        !< Dry air density [g m-3]
    REAL(wp), INTENT(IN) :: r1          !< Radius of particle 1 [m]
    REAL(wp), INTENT(IN) :: v1          !< Velocity of particle 1 [m s-1]
    REAL(wp), INTENT(IN) :: r2          !< Radius of particle 2 [m]
    REAL(wp), INTENT(IN) :: v2          !< Velocity of particle 2 [m s-1]
    REAL(wp) :: zkernel                 !< Collection kernel for gravitational collection [g particle-1 s-1]

    !intermediates
    REAL(wp) :: St_12                   !< Stokes number, from Jacobson, and from Ludlum 1980 [Dimensionless]
    REAL(wp) :: E_coll12                !< Collision efficiency [dimensionless]
    REAL(wp) :: Re_2                    !< Reynolds number estimate [dimensionless]
    REAL(wp) :: E_A12                   !< Intermediate quantity for calculating the collision efficiency [dimensionless]
    REAL(wp) :: E_V12                   !< Intermediate quantity for calculating the collision efficiency [dimensionless]

    ! CHARACTER(len=*), PARAMETER :: routine_name = 'zkernel'

    St_12 = v1*abs(v1 - v2)/(r2*g)

    Re_2 = 2.0_wp*r2*v2/kinematic_viscosity(pt,prho*1e-3_wp) !Estimated Reynolds number, eq. 15.26

    IF (St_12 .gt. 1.214_wp) THEN
      E_V12 = (1.0_wp + 0.75*log(2.0_wp*St_12)/(St_12 - 1.214_wp))**(-2)
    ELSE
      E_V12 = 0.0_wp
    END IF

    E_A12 = (St_12/(St_12 + 0.5_wp))**2 !15.39

    E_coll12 = (60.0_wp*E_V12 + E_A12*Re_2) / (60.0_wp+Re_2) !15.38

    zkernel = E_coll12 * pi * (r1+r2)**2.0_wp * ABS(v1-v2) * prho
    !NOTE: prhoa used to convert units from [m3 particle-1 s-1]->[g particle-1 s-1]

    RETURN
  END FUNCTION zkernel


  !-----------------------------------------------------------------------------
  !> Calculates drop fall velocity of drop for sedimentation. See: Beard, K. V.
  !! (1976). Terminal Velocity and Shape of Cloud and Precipitation Drops
  !! Aloft,  Journal of Atmospheric Sciences, 33(5), 851-864. Retrieved Jan 15,
  !! 2023, from https://journals.ametsoc.org/view/journals/atsc/33/5/1520-0469_1976_033_0851_tvasoc_2_0_co_2.xml
  PURE ELEMENTAL FUNCTION vter(S, radius, pt, pp, prho)
    TYPE(setup), INTENT(IN) :: S
    REAL(wp), INTENT(IN) :: radius      !< drop radius in [m]
    REAL(wp), INTENT(IN) :: pt          !< temp in [K]
    REAL(wp), INTENT(IN) :: pp          !< pressure in [Pa]
    REAL(wp), INTENT(IN) :: prho        !< air density, in [g m-3]
    REAL(wp) :: vter                    !< drop fall velocity in [m s-1]

    ! Intermediate variables
    REAL(wp) :: lamba                   !< mean free path of air molecules [m]
    REAL(wp) :: sigma                   !< surface tension of water [mN/m] or [milli Newtons per m]
    REAL(wp) :: rrhoa                   !< Density of air [kg m-3]
    REAL(wp) :: eta                     !< Dynamic viscosity of air [kg m−1 s−1]
    REAL(wp) :: N_Re                    !< Reynolds number [dimensionless]

    REAL(wp) :: b, bn0, x, y, N_Da, N_P !< Intermediates

    REAL(wp), PARAMETER :: zt0 = T00+20.0_wp       !< Temperature coefficient, 293.15 [K]

    REAL(wp), PARAMETER :: lamb0 = 6.62e-8_wp     !< mean free path of air molecules coefficient [m]
                                                  !! Note this is is [m], Beard gives in [cm].

    REAL(wp), PARAMETER ::  b0 = -0.318657e1_wp,  &  !< intermediate coefficient [dimensionless]
                            b1 =  0.992696e0_wp,  &  !< intermediate coefficient [dimensionless]
                            b2 = -0.153193e-2_wp, &  !< intermediate coefficient [dimensionless]
                            b3 = -0.987059e-3_wp, &  !< intermediate coefficient [dimensionless]
                            b4 = -0.578878e-3_wp, &  !< intermediate coefficient [dimensionless]
                            b5 =  0.855176e-4_wp, &  !< intermediate coefficient [dimensionless]
                            b6 = -0.327815e-5_wp     !< intermediate coefficient [dimensionless]

    REAL(wp), PARAMETER ::  a0 = -0.500015e1_wp,  &  !< intermediate coefficient [dimensionless]
                            a1 =  0.523778e1_wp,  &  !< intermediate coefficient [dimensionless]
                            a2 = -0.204914e1_wp,  &  !< intermediate coefficient [dimensionless]
                            a3 =  0.475294e0_wp,  &  !< intermediate coefficient [dimensionless]
                            a4 = -0.542810e-1_wp, &  !< intermediate coefficient [dimensionless]
                            a5 =  0.238449e-2_wp     !< intermediate coefficient [dimensionless]

    ! CHARACTER(len=*), PARAMETER :: routine_name = 'vter'

    !-----------------------------------
    !! sigma = (76.1 - .155*(pt - T00))*1.e-3 ! surface tension of water [N/m]
    ! this disagrees with the definition of our input S%surf_tens as constant
    ! this calculation is from M.Jacobson
    sigma = S%surf_tens*1e-3_wp !NOTE: temperature dependence currently neglected, consider changing this going forward


    !-----------------------------------
    ! Density of air, perform unit conversion
    rrhoa = 1e-3_wp*prho


    !-----------------------------------
    ! Dynamic viscosity of air
    eta = dynamic_viscosity(pt)


    !-------------------------------------------------------
    ! *** Now decide which droplet regime we are in ***
    !-------------------------------------------------------


    !-----------------------------------
    ! Regime 0: Smallest drops (radius<0.25um)
    IF (radius .le. 0.25e-6_wp) THEN
      vter = 0.0_wp


    !-----------------------------------
    ! Regime 3: Largest drops (0.535mm<radius)
    ELSE IF (radius .gt. 535.e-6_wp) THEN
      b = radius
      IF (b .gt. 3.5e-3_wp) b = 3.5e-3_wp ! Cap the maximum radius

      N_P = sigma**3 * rrhoa**2 / (eta**4 * (rhow - rrhoa) * g)
      !old version bn0 = (4.*(rhow-rrhoa)*g/(3.*sigma)) * (2.*b)**2            ! Original, from Beard
      bn0 = (16.0_wp*(rhow-rrhoa)*g/(3.0_wp*sigma)) * b**2              ! More efficient version
      x = log( bn0*N_P**(1.0_wp/6.0_wp) )
      !old version y = a0 + a1*x + a2*x**2 + a3*x**3 + a4*x**4 + a5*x**5       ! Original version, from Beard
      y = a0 + x*(a1 + x*(a2 + x*(a3 + x*(a4 + x*a5))))               ! More efficient version
      N_Re = N_P**(1.0_wp/6.0_wp) * exp(y)
      vter = eta * N_Re / ( rrhoa*(2.0_wp*b) )


    !-----------------------------------
    ! Regime 1: Small drops (0.25um<radius<9.5um)
    ELSE IF ( (radius.gt.0.25e-6_wp) .AND. (radius.le.9.5e-6_wp)) THEN
      lamba = lamb0 * (eta/eta0) * (pp/p0) * (pt/zt0)
      !old version: vter = ( ((rhow-rrhoa)*g) / (18.*eta) ) * ( 1. + 2.51*lamba/(2.*radius) ) * (2.*radius)**2  ! Original version, from Beard
      vter = ( ((rhow-rrhoa)*g) / (9.0_wp*eta) ) * ( 1.0_wp + 1.255_wp*lamba/radius ) * (radius)**2 * 2.0_wp       ! More efficient version



    !-----------------------------------
    ! Regime 2: Large drops (9.5um<radius<0.535mm)
    ELSE
      !old version: N_Da = (4.*rrhoa*(rhow - rrhoa)*g/(3.0_wp*eta**2) ) * (2.*radius)**3    ! Original, from Beard
      N_Da = (32.0_wp*rrhoa*(rhow - rrhoa)*g/(3.0_wp*eta**2) ) * radius**3        ! More efficient version
      x = log(N_Da)
      !old version: y = b0 + b1*x + b2*x**2 + b3*x**3 + b4*x**4 + b5*x**5 + b6*x**6        ! Original version, from Beard
      y = b0 + x*(b1 + x*(b2 + x*(b3 + x*(b4 + x*(b5 + x*b6)))))                ! More efficient version
      lamba = lamb0 * (eta/eta0) * (pp/p0) * (pt/zt0)
      N_Re = (1.0_wp + 1.255_wp*lamba/radius) * EXP(y)
      vter = eta * N_Re/( rrhoa*(2.0_wp*radius) )

    END IF


    RETURN
  END FUNCTION vter


END MODULE mo_parsec_coalesc


