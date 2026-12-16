! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
! Description: MODULE BN2010
!              WRITTEN BY ATHANASIOS NENES
!	       Daniel Partridge (UoE) / Paul Bowen (UoE) - Converted to Fortran 90, linked to UKCA
!              and merged with PARAMETR.INC (Paul Bowen)
!
!  UKCA is a community model supported by The Met Office and
!  NCAS, with components provided by The University of Cambridge,
!  University of Leeds, University of Oxford and The Met Office.
!  See www.ukca.ac.uk
!
! Code Owners: D. G. Partridge (UoE), P. Bowen (formerly at UoE)
! Funding acknowledgements: NERC CLOSURE Grant, Reference : NE/W001713/1
! This file belongs in section: UKCA
!
!  Code Description:
!    Language:  FORTRAN 90
!
! ######################################################################
!
! Subroutine Interface:
! ----------------------------------------------------------------------
MODULE BN2010

  IMPLICIT NONE

  INTEGER, PARAMETER :: NSMX = 1
  INTEGER, PARAMETER :: NpGauss = 10

  ! /INPUTS/
  DOUBLE PRECISION :: WPARCEL, TEMP, PRES

  ! /PARDBG/
  DOUBLE PRECISION :: WPDBG(NpGauss), PDDBG(NpGauss), NADBG(NpGauss), SMDBG(NpGauss)

  ! /GAUSSL/
  DOUBLE PRECISION :: XGS(NpGauss), WGS(NpGauss)

  ! /THERMO/
  DOUBLE PRECISION :: DENW, CPAIR, DHV, AKA, DV, PSAT, DAIR, SURT, PRESA
  DOUBLE PRECISION, PARAMETER :: AMW  = 18.0d-3             ! Water molecular weight
  DOUBLE PRECISION, PARAMETER :: AMA  = 29.0d-3             ! Air molecular weight
  DOUBLE PRECISION, PARAMETER :: GRAV = 9.81d0              ! g constant
  DOUBLE PRECISION, PARAMETER :: RGAS = 8.31d0              ! Universal gas constant

  ! /CCNSPC/
  DOUBLE PRECISION :: SG(NSMX), TP(NSMX), SIG(NSMX)
  INTEGER :: NMD
  REAL :: ACCOM = 0.042                                     ! Default accommodation coef

  ! /SLNPAR/
  INTEGER :: NITER
  INTEGER, PARAMETER :: MAXIT = 100                         ! Max iterations for solution
  DOUBLE PRECISION, PARAMETER :: EPS = 1.0d-4               ! Convergence criterion

  ! /OTHER/
  DOUBLE PRECISION :: DESCR, FK
  DOUBLE PRECISION, PARAMETER :: PI    = 3.1415927d0        ! Some constants
  DOUBLE PRECISION, PARAMETER :: ZERO  = 0.0d0
  DOUBLE PRECISION, PARAMETER :: GREAT = 1.0d30
  DOUBLE PRECISION, PARAMETER :: SQ2PI = 2.5066282746d0

  !/ACTVPR/
  DOUBLE PRECISION :: AKOH, SSPLT, ALFA, BET1, BET2



!===============================================================================
CONTAINS
!===============================================================================



!===============================================================================
!===============================================================================
! *** SUBROUTINE CCNSPEC
! *** THIS SUBROUTINE CALCULATES THE CCN SPECTRUM OF THE AEROSOL USING
!     THE APPROPRIATE FORM OF KOHLER THEORY
!
! *** WRITTEN BY ATHANASIOS NENES
! *** CONVERTED TO FORTRAN 90 BY PAUL BOWEN
!===============================================================================
SUBROUTINE CCNSPEC(TPI,DPGI,SIGI,AMFSI,VHFI,AMSI,DENSI,DENII,TPARC,PPARC,NMODES)
  DOUBLE PRECISION, INTENT(IN) :: TPI(NMODES)
  DOUBLE PRECISION, INTENT(IN) :: DPGI(NMODES)
  DOUBLE PRECISION, INTENT(IN) :: SIGI(NMODES)
  DOUBLE PRECISION, INTENT(IN) :: AMFSI(NMODES)
  DOUBLE PRECISION, INTENT(IN) :: VHFI(NMODES)
  DOUBLE PRECISION, INTENT(IN) :: AMSI(NMODES)
  DOUBLE PRECISION, INTENT(IN) :: DENSI(NMODES)
  DOUBLE PRECISION, INTENT(IN) :: DENII(NMODES)
  DOUBLE PRECISION, INTENT(IN) :: TPARC
  DOUBLE PRECISION, INTENT(IN) :: PPARC

  INTEGER :: NMODES

  INTEGER :: I, K
  DOUBLE PRECISION AMFI, DENP, VLFS, PAR1, PAR2

  DOUBLE PRECISION :: DPG(NSMX), VHF(NSMX), AMS(NSMX), DENS(NSMX),  &
                      AMFS(NSMX), DENI(NSMX)

  NMD  = NMODES                         ! Save aerosol params in COMMON

  DO I = 1, NMD
    DPG (I) = DPGI(I)
    VHF (I) = VHFI(I)
    AMS (I) = AMSI(I)
    DENS(I) = DENSI(I)
    SIG (I) = SIGI(I)
    TP  (I) = TPI(I)
    AMFS(I) = AMFSI(I)
    DENI(I) = DENII(I)
  END DO

  TEMP = TPARC                          ! Save parcel props in COMMON
  PRES = PPARC

  CALL PROPS                            ! Calculate thermophysical properties

  ! *** Calculate critical properties **********************
  AKOH = 4.0d0*AMW*SURT/RGAS/TEMP/DENW  ! Curvature param
  DO K = 1, NMD
    AMFI = MAX(1.0d0-AMFS(K),0.0)               ! Insoluble Mass.Frac.
    DENP = AMFS(K)*DENS(K) + AMFI*DENI(K)       ! Particle Density
    VLFS = AMFS(K)/DENS(K)/(AMFS(K)/DENS(K)+AMFI/DENI(K))   ! Vol.Fr.Salt
    PAR1 = 4.0d0*DENW*AMS(K)/27.0d0/VHF(K)/DENP/AMW/DPG(K)**3
    PAR1 = PAR1/VLFS                    ! Adjust for vol.frac. of salt
    PAR2 = SQRT(PAR1*AKOH**3)
    SG(K) =  EXP(PAR2) - 1.0d0          ! Sc of Dpg
  END DO

  RETURN

END
!===============================================================================


!===============================================================================
!===============================================================================
! *** SUBROUTINE PDFACTIV
! *** THIS SUBROUTINE CALCULATES THE CCN ACTIVATION FRACTION ACCORDING
!     TO THE Nenes and Seinfeld (2003) PARAMETERIZATION, WITH
!     MODIFICATION FOR NON-CONTUNUUM EFFECTS AS PROPOSED BY Fountoukis
!     and Nenes (2004). THIS ROUTINE CALCULATES FOR A PDF OF
!     UPDRAFT VELOCITIES.
!
! *** WRITTEN BY ATHANASIOS NENES
! *** CONVERTED TO FORTRAN 90 BY PAUL BOWEN
!===============================================================================
SUBROUTINE PDFACTIV(WPARC,SIGW,TPARC,PPARC,NACT,SMAX)
  DOUBLE PRECISION, INTENT(IN) :: WPARC
  DOUBLE PRECISION, INTENT(IN) :: SIGW
  DOUBLE PRECISION, INTENT(IN) :: TPARC
  DOUBLE PRECISION, INTENT(IN) :: PPARC
  DOUBLE PRECISION, INTENT(OUT) :: NACT
  DOUBLE PRECISION, INTENT(OUT) :: SMAX

  DOUBLE PRECISION :: DPNMX, PLIMT, PROBI, WHI, WLO, SCAL, WPI, SMAXI, NACTI, PDF
  INTEGER :: I
  INTEGER ISEC

  ! *** Case where updraft is very small *******************
  IF (WPARC.LE.1.0d-6) THEN
    SMAX  = 0.0d0
    NACT  = 0.0d0
    ISEC  = 1
    DPNMX = GREAT
    RETURN
  END IF

  ! *** Single updraft case ********************************
  IF (SIGW.LT.1.0e-10) THEN
    CALL ACTIVATE(WPARC,NACT,SMAX)
    WPDBG(1) = WParc                      ! Save debug info
    PDDBG(1) = 1.0d0
    NADBG(1) = NACT
    SMDBG(1) = SMAX

  ! *** PDF of updrafts ************************************
  ELSE
    NACT  = ZERO
    SMAX  = ZERO
    PLIMT = 1.0e-3          ! Probability of High Updraft limit
    PROBI = SQRT(-2.0d0*LOG(PLIMT*SIGW*SQ2PI))
    WHI   = WPARC + SIGW*PROBI                  ! Upper updrft limit
    WLO   = 0.05d0  ! WPARC - SIGW*PROBI        ! Low updrft limit
    SCAL  = 0.5d0*(WHI-WLO)                     ! Scaling for updrafts
    DO I = 1, Npgauss
      WPI  = WLO + SCAL*(1.0d0-XGS(I))          ! Updraft
      CALL ACTIVATE(WPI,NACTI,SMAXI)           ! # of drops
      PDF  = (1.0d0/SQ2PI/SIGW)*EXP(-0.5d0*((WPI-WPARC)/SIGW)**2) ! Prob. of updrafts
      NACT = NACT + WGS(I)*(PDF*NACTI)          ! Integral for drops
      SMAX = SMAX + WGS(I)*(PDF*SMAXI)          ! Integral for Smax
      WPDBG(I) = WPI                            ! Save debug info
      PDDBG(I) = PDF
      NADBG(I) = NACTI
      SMDBG(I) = SMAXI
      IF (PDF.LT.PLIMT) EXIT
    END DO
    NACT = NACT*SCAL                  ! Scale Integrals
    SMAX = SMAX*SCAL
  END IF

  RETURN

END SUBROUTINE PDFACTIV
!===============================================================================



!===============================================================================
!===============================================================================
! *** SUBROUTINE WACTIV
! *** THIS SUBROUTINE CALCULATES THE UPDRAFT NECESSARY TO ACHIEVE A DROP
!     CONCENTRATION.
!
! *** WRITTEN BY ATHANASIOS NENES
! *** CONVERTED TO FORTRAN 90 BY PAUL BOWEN
!===============================================================================
SUBROUTINE WACTIV(NACT, WPARC, SMAX)
  DOUBLE PRECISION, INTENT(IN) :: NACT
  DOUBLE PRECISION, INTENT(OUT) :: WPARC
  DOUBLE PRECISION, INTENT(OUT) :: SMAX

  DOUBLE PRECISION :: X1, X2, X3, Y1, Y2, Y3
  DOUBLE PRECISION :: NACT1, NACT2, NACT3
  INTEGER :: I

  ! *** INITIAL VALUES FOR BISECTION ***********************
  X1 = 1.0e-3       ! Low value of updraft
  CALL ACTIVATE(X1, NACT1, SMAX)
  Y1 = NACT1/NACT - 1.0d0
  !
  X2 = 20.0d0       ! High value of updraft
  CALL ACTIVATE(X2, NACT2, SMAX)
  Y2 = NACT2/NACT - 10.0d0

  ! *** PERFORM BISECTION **********************************
  DO I = 1, MAXIT
    X3 = 0.5d0*(X1+X2)
    CALL ACTIVATE(X3, NACT3, SMAX)
    Y3 = NACT3/NACT - 1.0d0

    IF (SIGN(1.0d0,Y1)*SIGN(1.0d0,Y3) .LE. ZERO) THEN  ! (Y1*Y3 .LE. ZERO)
      Y2 = Y3; X2 = X3
    ELSE
      Y1 = Y3; X1 = X3
    END IF
    IF (ABS(X2-X1) .LE. EPS*X1) EXIT
    NITER = I
  END DO

  ! *** CONVERGED ; RETURN *********************************
  X3 = 0.5d0*(X1+X2)
  CALL ACTIVATE(X3, NACT3, SMAX)
  Y3 = NACT3/NACT - 1.0d0
  WPARC = X3

  RETURN

END SUBROUTINE WACTIV
!===============================================================================



!===============================================================================
!===============================================================================
! *** SUBROUTINE ACTIVATE
! *** THIS SUBROUTINE CALCULATES THE CCN ACTIVATION FRACTION ACCORDING
!     TO THE Nenes and Seinfeld (2003) PARAMETERIZATION, WITH
!     MODIFICATION FOR NON-CONTUNUUM EFFECTS AS PROPOSED BY Fountoukis
!     and Nenes (in preparation).
!
! *** WRITTEN BY ATHANASIOS NENES
! *** CONVERTED TO FORTRAN 90 BY PAUL BOWEN
!===============================================================================
SUBROUTINE ACTIVATE(WPARC,NDRPL,SMAX)
  DOUBLE PRECISION, INTENT(IN) :: WPARC
  DOUBLE PRECISION, INTENT(INOUT) :: NDRPL
  DOUBLE PRECISION, INTENT(OUT) :: SMAX

  DOUBLE PRECISION :: BETAUX, BETA, CF1, CF2, X1, X2, X3, Y1, Y2, Y3
  DOUBLE PRECISION :: SINTEG1, SINTEG2
  INTEGER :: I

  ! *** Setup common block variables ***********************
  WPARCEL = WPARC

  ! *** Setup constants ************************************
  ALFA = GRAV*AMW*DHV/CPAIR/RGAS/TEMP/TEMP - GRAV*AMA/RGAS/TEMP
  BET1 = PRES*AMA/PSAT/AMW + AMW*DHV*DHV/CPAIR/RGAS/TEMP/TEMP
  BET2 = RGAS*TEMP*DENW/PSAT/DV/AMW/4.0d0 + DHV*DENW/4.0d0/AKA/TEMP*(DHV*AMW/RGAS/TEMP - 1.0d0)

  BETAUX = DHV*AMW/RGAS/TEMP/TEMP
  BETA = DENW*BET1*PI*0.5d0/DAIR/WPARC/ALFA

  CF1  = 0.5d0*SQRT((1.0d0/BET2)/(ALFA*WPARC))
  CF2  = AKOH/3.0d0

  ! *** INITIAL VALUES FOR BISECTION ***********************
  X1 = 1.0d-8       ! Min cloud supersaturation -> 0
  CALL SINTEGRAL(X1,NDRPL,SINTEG1,SINTEG2)
  Y1 = (SINTEG1*CF1 + SINTEG2*CF2)*BETA - 1.0d0
  !
  X2 = 1.0d0        ! MAX cloud supersaturation = 100%
  CALL SINTEGRAL(X2,NDRPL,SINTEG1,SINTEG2)
  Y2 = (SINTEG1*CF1 + SINTEG2*CF2)*BETA - 1.0d0

  ! *** PERFORM BISECTION **********************************
  DO I = 1, MAXIT
    X3   = 0.5d0*(X1+X2)

    CALL SINTEGRAL(X3,NDRPL,SINTEG1,SINTEG2)
    Y3 = (SINTEG1*CF1 + SINTEG2*CF2)*BETA - 1.0d0

    IF (SIGN(1.0d0,Y1)*SIGN(1.0d0,Y3) .LE. ZERO) THEN  ! (Y1*Y3 .LE. ZERO)
      Y2 = Y3; X2 = X3
    ELSE
      Y1 = Y3; X1 = X3
    END IF

    IF (ABS(Y3) .LE. EPS) EXIT
    NITER = I
  END DO

  X3 = 0.5d0*(X1+X2)

  CALL SINTEGRAL(X3,NDRPL,SINTEG1,SINTEG2)
  Y3 = (SINTEG1*CF1 + SINTEG2*CF2)*BETA - 1.0d0
  SMAX = X3

  RETURN

END SUBROUTINE ACTIVATE
!===============================================================================



!===============================================================================
!===============================================================================
! *** SUBROUTINE SINTEGRAL
! *** THIS SUBROUTINE CALCULATES THE CONDENSATION INTEGRALS, ACCORDING
!     TO THE POPULATION SPLITTING ALGORITHM OF Nenes and Seinfeld (2003)
!     Modal formulation according to Fountoukis and Nenes (2004)
!
! *** WRITTEN BY ATHANASIOS NENES
! *** CONVERTED TO FORTRAN 90 BY PAUL BOWEN
!===============================================================================
SUBROUTINE SINTEGRAL(SPAR, SUMMA, SUM, SUMMAT)
  DOUBLE PRECISION, INTENT(IN)  :: SPAR
  DOUBLE PRECISION, INTENT(OUT) :: SUMMA
  DOUBLE PRECISION, INTENT(OUT) :: SUM
  DOUBLE PRECISION, INTENT(OUT) :: SUMMAT

  DOUBLE PRECISION :: Nd(NSMX), INTEG1(NSMX), INTEG2(NSMX), AUXINT1, DEQ
  DOUBLE PRECISION :: ORISM1, ORISM2, ORISM3, ORISM4, ORISM5, ORISM6
  DOUBLE PRECISION :: RATIO, SSPLT1, SSPLT2, DLGSG, DLGSP, EKTH, DW3
  INTEGER :: j
  LOGICAL :: CRIT2

  DOUBLE PRECISION, PARAMETER :: SQTWO = SQRT(2.0d0)

  ! *** Here is where the criterion with the descriminant is put. When it
  !     is < 0, then set CRIT2 = .TRUE. Otherwise, set the two values of
  !     SSPLT and continue.
  DESCR  = 1.0d0 - (16.0d0/9.0d0)*ALFA*WPARCEL*BET2*(AKOH/SPAR**2)**2

  IF (DESCR.LE.ZERO) THEN
    CRIT2  = .TRUE.                     ! SSPLT1,SSPLT2 do not exist
    RATIO  = (2.0d7/3.0d0)*AKOH*SPAR**(-0.3824d0)
    IF (RATIO.GT.1.0d0) RATIO = 1.0d0
    SSPLT2 = SPAR*RATIO
  ELSE
    CRIT2  = .FALSE.
    SSPLT1 = 0.5d0*(1.0d0-SQRT(DESCR))  ! min root of both
    SSPLT2 = 0.5d0*(1.0d0+SQRT(DESCR))  ! max root of both
    SSPLT1 = SQRT(SSPLT1)*SPAR          ! Multiply ratios with Smax
    SSPLT2 = SQRT(SSPLT2)*SPAR
  END IF

  SSPLT = SSPLT2  ! Store Ssplit in COMMON

  ! *** Calculate integrals ********************************
  SUM    = 0.0d0
  SUMMAT = 0.0d0
  SUMMA  = 0.0d0

  DO j = 1, NMD

    DLGSG     = DLOG(SIG(j))
    DLGSP     = DLOG(SG(j)/SPAR)
    ORISM1    = 2.0d0*DLOG(SG(j)/SSPLT2)/(3.0d0*SQTWO*DLGSG)
    ORISM2    = ORISM1 - 3.0d0*DLGSG/(2.0d0*SQTWO)
    ORISM3    = 2.0d0*DLGSP/(3.0d0*SQTWO*DLGSG)-3.d0*DLGSG/(2.0d0*SQTWO)
    ORISM4    = ORISM1 + (3.0d0*DLGSG/SQTWO)
    ORISM5    = 2.0d0*DLGSP/(3*SQTWO*DLGSG)

    EKTH      = EXP(9.0d0/2.0d0*DLGSG**2)*0.5d0*((SG(j)/SPAR)**2)

    AUXINT1   = SPAR*((1.0d0-ERFN(ORISM1))-(EKTH*(1.0d0-ERFN(ORISM4))))/BET2

    INTEG1(j) = TP(j)*SPAR*(AUXINT1)

    AUXINT1   = SPAR*EXP(9.0d0/8.0d0*DLGSG*2)*(ERFN(ORISM2) - ERFN(ORISM3))/BET2

    INTEG2(j) = (TP(j)/SG(j))*AUXINT1

    ! Correction for kinetically limited large particles (Donifan Barahona)
    DLGSP  = DLOG(SG(j)/SSPLT)
    ORISM6 = (SQTWO*DLGSP/3.0d0/DLGSG)-(1.5d0*DLGSG/SQTWO)
    DEQ = AKOH*2.0d0/SG(j)/3.0d0/SQRT(3.0d0)
    DW3 = TP(j) * DEQ * EXP(9d0/8d0*DLGSG**2) * SPAR * (1.0d0-ERFN(ORISM6)) * SQRT((1.0d0/BET2)*ALFA*WPARCEL)

    ! *** Calculate number of Drops ************************
    Nd(j)   = (TP(j)/2.0d0)*(1.0d0-ERFN(ORISM5))

    SUM     = SUM    + INTEG1(j) + DW3
    SUMMAT  = SUMMAT + INTEG2(j)
    SUMMA   = SUMMA  + Nd(j)
  END DO

  RETURN

END SUBROUTINE SINTEGRAL
!===============================================================================



!===============================================================================
!===============================================================================
! *** SUBROUTINE PROPS
! *** THIS SUBROUTINE CALCULATES THE THERMOPHYSICAL PROPERTIES
!
! *** WRITTEN BY ATHANASIOS NENES
! *** CONVERTED TO FORTRAN 90 BY PAUL BOWEN
!===============================================================================
SUBROUTINE PROPS

  ! local variables
  DOUBLE PRECISION :: COEF
  DOUBLE PRECISION :: DLOW
  DOUBLE PRECISION, PARAMETER :: DBIG = 5.0d-6

  DENW  = 1.0d3                         ! Water density

  DHV   = 2.25e6                        ! Enthalpy of evaporization (J/kg)

  CPAIR = 1.0061d3                      ! Air Cp
  PRESA = PRES/1.013d5                  ! Pressure (Pa)
  DAIR  = PRES*AMA/RGAS/TEMP            ! Air density

  AKA   = (4.39d0+0.071d0*TEMP)*1.0d-3  ! Air thermal conductivity

  DV    = (0.211d0/PRESA)*(TEMP/273.0d0)**1.94d0
  DV    = DV*1.0d-4                     ! Water vapor diffusivity in air
  DLOW  = 0.207683d0*(ACCOM**(-0.33048d0))
  DLOW  = DLOW*1.0d-6

  ! Dv average
  COEF  = SQRT(2.0d0*PI*AMW/(RGAS*TEMP))
  DV    = (DV/(DBIG-DLOW)) * &
          ((DBIG-DLOW)-(2.0d0*DV/ACCOM) * COEF * (DLOG((DBIG+(2.0d0*DV/ACCOM)*COEF)/(DLOW+(2.0d0*DV/ACCOM)*COEF))))     ! Non-continuum effects

  PSAT  = VPRES(TEMP)*(1.0e5/1.0d3)     ! Saturation vapor pressure

  SURT  = SFT(TEMP)                     ! Surface Tension for water (J m-2)

  RETURN

END SUBROUTINE PROPS
!===============================================================================



!===============================================================================
!===============================================================================
! *** FUNCTION VPRES
! *** THIS FUNCTION CALCULATES SATURATED WATER VAPOUR PRESSURE AS A
!     FUNCTION OF TEMPERATURE. VALID FOR TEMPERATURES BETWEEN -50 AND 50 !.
! *** CONVERTED TO FORTRAN 90 BY PAUL BOWEN
!------------------------------ ARGUMENTS / USAGE ------------------------------
!  INPUT:
!     [T]
!     DOUBLE PRECISION variable.
!     Ambient temperature expressed in Kelvin.
!  OUTPUT:
!     [VPRES]
!     DOUBLE PRECISION variable.
!     Saturated vapor pressure expressed in mbar.
!===============================================================================
DOUBLE PRECISION FUNCTION VPRES(T)
  DOUBLE PRECISION, INTENT(IN) :: T
  REAL, PARAMETER ::  A(0:6) = [6.107799610E+0, 4.436518521E-1, &
                                1.428945805E-2, 2.650648471E-4, &
                                3.031240396E-6, 2.034080948E-8, &
                                6.136820929E-11 ]

  DOUBLE PRECISION :: TTEMP
  INTEGER :: I

  ! Calculate polynomial (without exponentiation)
  TTEMP = T-273.0d0
  VPRES = A(6)*TTEMP
  DO I = 5, 1, -1
    VPRES = (VPRES + A(I))*TTEMP
  END DO
  VPRES = VPRES + A(0)

  RETURN

END FUNCTION VPRES
!===============================================================================



!===============================================================================
!===============================================================================
! *** FUNCTION SFT
! *** THIS FUNCTION CALCULATES WATER SURFACE TENSION AS A
!     FUNCTION OF TEMPERATURE. VALID FOR TEMPERATURES BETWEEN -40 AND 40 !.
! *** CONVERTED TO FORTRAN 90 BY PAUL BOWEN
!------------------------------- ARGUMENTS / USAGE -----------------------------
!  INPUT:
!     [T]
!     DOUBLE PRECISION variable.
!     Ambient temperature expressed in Kelvin.
!  OUTPUT:
!     [SFT]
!     DOUBLE PRECISION variable.
!     Surface Tension expressed in J m-2.
!===============================================================================
DOUBLE PRECISION FUNCTION SFT(T)
  DOUBLE PRECISION, INTENT(IN) :: T

  DOUBLE PRECISION :: TPARS

  TPARS = T - 273.0d0
  SFT   = 0.0761 - 1.55e-4*TPARS

  RETURN

END FUNCTION SFT
!===============================================================================



!===============================================================================
!===============================================================================
! Calculation of points and weights for N point GAUSS integration
!===============================================================================
SUBROUTINE GAULEG(X,W,N)
  DOUBLE PRECISION, INTENT(OUT) :: X(N)
  DOUBLE PRECISION, INTENT(OUT) :: W(N)
  INTEGER, INTENT(IN) :: N

  DOUBLE PRECISION :: XM, XL, Z, Z1, P1, P2, P3, PP
  INTEGER :: M, I, J

  DOUBLE PRECISION, PARAMETER :: EPS = 1.0E-6
  DOUBLE PRECISION, PARAMETER :: X1 = -1.0d0
  DOUBLE PRECISION, PARAMETER :: X2 =  1.0d0

  ! Calculation
  M = (N+1)/2
  XM = 0.5d0*(X2+X1)
  XL = 0.5d0*(X2-X1)
  DO I = 1, M
    Z = COS(PI*(I-0.25d0)/(N+0.5d0))
    DO WHILE (.TRUE.)
      P1 = 1.0d0
      P2 = 0.0d0
      DO J = 1,N
        P3 = P2
        P2 = P1
        P1 = ((2.0d0*J-1.0d0)*Z*P2-(J-1.0d0)*P3)/J
      END DO
      PP = N*(Z*P1-P2)/(Z**2-1.0d0)
      Z1 = Z
      Z = Z1 - P1/PP
      IF (ABS(Z-Z1).LE.EPS) EXIT
    END DO
    X(I)     = XM - XL*Z
    X(N+1-I) = XM + XL*Z
    W(I)     = 2.0d0*XL/((1.0d0-Z**2)*PP**2)
    W(N+1-I) = W(I)
  END DO

  RETURN

END SUBROUTINE GAULEG
!===============================================================================



!===============================================================================
!===============================================================================
! *** FUNCTION ERFN
! *** THIS SUBROUTINE CALCULATES THE ERROR FUNCTION
!
! *** OBTAINED FROM NUMERICAL RECIPIES
! *** CONVERTED TO FORTRAN 90 BY PAUL BOWEN
!===============================================================================
DOUBLE PRECISION FUNCTION ERFN(X)
  DOUBLE PRECISION, INTENT(IN) :: X
  IF (X.LT.0.0d0) THEN
    ERFN = -GAMMP(0.5d0, X**2)
  ELSE
    ERFN =  GAMMP(0.5d0, X**2)
  END IF

  RETURN

END FUNCTION ERFN
!===============================================================================



!===============================================================================
!===============================================================================
! *** FUNCTION GAMMLN
!===============================================================================
DOUBLE PRECISION FUNCTION GAMMLN(XX)
  DOUBLE PRECISION, INTENT(IN) :: XX

  REAL*8 COF(6),STP,HALF,ONE,FPF,X,TMP,SER
  DATA COF /76.18009173d0, -86.50532033d0, 24.01409822d0, -1.231739516d0, 0.120858003d-2, -0.536382d-5/
  DATA STP /2.50662827465d0/
  DATA HALF /0.5d0/
  DATA ONE /1.0d0/
  DATA FPF /5.5d0/

  INTEGER :: J

  X = XX-ONE
  TMP = X+FPF
  TMP = (X+HALF)*LOG(TMP)-TMP
  SER = ONE
  DO J = 1, 6
    X = X+ONE
    SER = SER+COF(J)/X
  END DO
  GAMMLN = TMP+LOG(STP*SER)

  RETURN

END FUNCTION GAMMLN
!===============================================================================



!===============================================================================
!===============================================================================
! *** FUNCTION GAMMP
!===============================================================================
DOUBLE PRECISION FUNCTION GAMMP(A,X)
  DOUBLE PRECISION, INTENT(IN) :: A
  DOUBLE PRECISION, INTENT(IN) :: X

  DOUBLE PRECISION GAMSER, GAMMCF, GLN

  IF (X.LT.0.0d0 .OR. A.LE.0.0d0) STOP 'Invalid arguments in GAMMP'

  IF (X.LT.A+1.0d0) THEN
    CALL GSER(GAMSER,A,X,GLN)
    GAMMP = GAMSER
  ELSE
    CALL GCF(GAMMCF,A,X,GLN)
    GAMMP = 1.0-GAMMCF
  END IF

  RETURN

END FUNCTION GAMMP
!===============================================================================



!===============================================================================
!===============================================================================
! *** SUBROUTINE GCF
!===============================================================================
SUBROUTINE GCF(GAMMCF,A,X,GLN)
  DOUBLE PRECISION, INTENT(OUT) :: GAMMCF
  DOUBLE PRECISION, INTENT(IN)  :: A
  DOUBLE PRECISION, INTENT(IN)  :: X
  DOUBLE PRECISION, INTENT(OUT) :: GLN

  DOUBLE PRECISION :: GOLD, A0, A1, B0, B1, FAC, AN, ANA, ANF, G
  INTEGER :: N

  INTEGER, PARAMETER :: ITMAX = 100
  DOUBLE PRECISION, PARAMETER :: EPS = 3.E-7

  GLN = GAMMLN(A)
  GOLD = 0.0d0
  A0 = 1.0d0
  A1 = X
  B0 = 0.0d0
  B1 = 1.0d0
  FAC = 1.0d0
  DO N = 1, ITMAX
    AN = FLOAT(N)
    ANA = AN-A
    A0 = (A1+A0*ANA)*FAC
    B0 = (B1+B0*ANA)*FAC
    ANF = AN*FAC
    A1 = X*A0+ANF*A1
    B1 = X*B0+ANF*B1
    IF (A1.NE.0.0d0) THEN
      FAC = 1.0d0/A1
      G = B1*FAC
      IF (ABS((G-GOLD)/G).LT.EPS) THEN
        GAMMCF = EXP(-X+A*LOG(X)-GLN)*G
        RETURN ! early return if converged
      END IF
      GOLD = G
    END IF
  END DO

  STOP 'A too large, ITMAX too small'

END SUBROUTINE GCF
!===============================================================================



!===============================================================================
!===============================================================================
! *** SUBROUTINE GSER
!===============================================================================
SUBROUTINE GSER(GAMSER,A,X,GLN)
  DOUBLE PRECISION, INTENT(OUT) :: GAMSER
  DOUBLE PRECISION, INTENT(IN) :: A
  DOUBLE PRECISION, INTENT(IN) :: X
  DOUBLE PRECISION, INTENT(OUT) :: GLN

  DOUBLE PRECISION :: AP, SUM, DEL
  INTEGER :: N

  INTEGER, PARAMETER :: ITMAX = 100
  DOUBLE PRECISION, PARAMETER :: EPS = 3.0E-7

  GLN = GAMMLN(A)
  IF (X.LE.0.0d0) THEN
    IF (X.LT.0.0d0) STOP 'X less than 0 in GSER'
    GAMSER = 0.0d0
    RETURN
  END IF
  AP = A
  SUM = 1.0d0/A
  DEL = SUM
  DO N = 1, ITMAX
    AP = AP+1.0d0
    DEL = DEL*X/AP
    SUM = SUM+DEL
    IF (ABS(DEL).LT.ABS(SUM)*EPS) THEN
      GAMSER = SUM*EXP(-X+A*LOG(X)-GLN)
      RETURN ! early return if converged
    END IF
  END DO

  STOP 'A too large, ITMAX too small'

END SUBROUTINE GSER
!===============================================================================



END MODULE BN2010


