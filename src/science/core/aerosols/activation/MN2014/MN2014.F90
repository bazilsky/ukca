! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
! Description: MODULE MN2014
!              THIS SUBROUTINE PROVIDES INITIAL (DEFAULT) VALUES TO PROGRAM
!              PARAMETERS VIA DATA STATEMENTS
!              WRITTEN BY ATHANASIOS NENES
!              MODIFIED BY PRASHANT KUMAR AND ATHANASIOS NENES
!              MODIFIED FOR EC-EARTH BY TWAN VAN NOIJE AND ATHANASIOS NENES
!	       Daniel Partridge (UoE) / Paul Bowen (UoE) - Converted to Fortran 90, linked to UKCA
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
MODULE MN2014

  IMPLICIT NONE

  INTEGER, PARAMETER :: NpGauss = 3
  INTEGER, PARAMETER :: NSMX = 4 ! Maximum number of modes, (used to be =3)
  ! 4 soluble modes in UM contribute to activation ...

  !-------------------------------------
  ! thermo
  DOUBLE PRECISION, PARAMETER :: AMA   = 28.97d-3              ! Air molecular weight
  DOUBLE PRECISION, PARAMETER :: GRAV  = 9.80665d0             ! g constant
  DOUBLE PRECISION, PARAMETER :: RGAS  = 8.314d0             ! Universal gas constant
  DOUBLE PRECISION, PARAMETER :: Dw    = 2.75d-10           ! Water Molecule Diameter
  DOUBLE PRECISION, PARAMETER :: AMW   = 18.0154d-3              ! Water molecular weight
  DOUBLE PRECISION, PARAMETER :: DENW  = 1d3                ! Water density
  DOUBLE PRECISION, PARAMETER :: DHV   = 2.501d6             ! Water enthalpy of vaporization
  DOUBLE PRECISION, PARAMETER :: CPAIR = 1.00467d3           ! Air Cp
  DOUBLE PRECISION :: AKA, PSAT, DAIR, SURT, PRESA

  !-------------------------------------
  ! other
  DOUBLE PRECISION, PARAMETER :: PI    = 3.1415927d0        ! Some constants
  DOUBLE PRECISION, PARAMETER :: SQ2PI = 2.5066282746d0
  DOUBLE PRECISION, PARAMETER :: ZERO  = 0d0
  DOUBLE PRECISION, PARAMETER :: GREAT = 1D30
  ! Data for FHH exponent calculation
  REAL, PARAMETER :: D11 = -0.1907
  REAL, PARAMETER :: D12 = -1.6929
  REAL, PARAMETER :: D13 =  1.4963
  REAL, PARAMETER :: D14 = -0.5644
  REAL, PARAMETER :: D15 =  0.0711
  ! for C2
  REAL, PARAMETER :: D21 = -3.9310
  REAL, PARAMETER :: D22 =  7.0906
  REAL, PARAMETER :: D23 = -5.3436
  REAL, PARAMETER :: D24 =  1.8025
  REAL, PARAMETER :: D25 = -0.2131
  ! for C3
  REAL, PARAMETER :: D31 =  8.4825
  REAL, PARAMETER :: D32 = -14.9297
  REAL, PARAMETER :: D33 =  11.4552
  REAL, PARAMETER :: D34 = -3.9115
  REAL, PARAMETER :: D35 =  0.4647
  ! for C4
  REAL, PARAMETER :: D41 = -5.1774
  REAL, PARAMETER :: D42 =  8.8725
  REAL, PARAMETER :: D43 = -6.8527
  REAL, PARAMETER :: D44 =  2.3514
  REAL, PARAMETER :: D45 = -0.2799

  !-------------------------------------
  ! inputs
  DOUBLE PRECISION :: TEMP, PRES

  !-------------------------------------
  ! ccnspc
  DOUBLE PRECISION :: DPG(NSMX)
  ! comment out - not got FHH working for single mode inputs to ccnspec
  !DOUBLE PRECISION :: Dpc(NSMX)
  DOUBLE PRECISION :: SIG(NSMX)
  INTEGER :: MODE(NSMX)
  INTEGER :: NMD

  !-------------------------------------
  ! actvpr
  DOUBLE PRECISION :: AKOH, ALFA

  !-------------------------------------
  ! slnpar
  INTEGER :: NITER

  !-------------------------------------
  ! gaussl
  DOUBLE PRECISION :: XGS(NpGauss), WGS(NpGauss)
  LOGICAL :: FIRST_GAULEG = .TRUE.



!===============================================================================
CONTAINS
!===============================================================================



!===============================================================================
!===============================================================================
! *** SUBROUTINE CCNSPEC
! *** THIS SUBROUTINE CALCULATES THE CCN SPECTRUM OF THE AEROSOL USING
!     THE APPROPRIATE FORM OF KOHLER THEORY
!
! *** ORIGINALLY WRITTEN BY ATHANASIOS NENES FOR ONLY KOHLER PARTICLES
! *** MODIFIED BY PRASHANT KUMAR AND ATHANSIOS NENES TO INCLUDE
! *** ACTIVATION BY FHH PARTICLES
! *** CONVERTED TO FORTRAN 90 BY PAUL BOWEN
!===============================================================================
SUBROUTINE CCNSPEC (TPI,DPGI,SIGI,MODEI,TPARC,PPARC,AKKI,A,B,SG)
  DOUBLE PRECISION, INTENT(IN) :: TPI
  DOUBLE PRECISION, INTENT(IN) :: DPGI
  DOUBLE PRECISION, INTENT(IN) :: SIGI
  DOUBLE PRECISION, INTENT(IN) :: TPARC
  DOUBLE PRECISION, INTENT(IN) :: PPARC
  DOUBLE PRECISION, INTENT(IN) :: AKKI
  DOUBLE PRECISION, INTENT(IN) :: A
  DOUBLE PRECISION, INTENT(IN) :: B
  INTEGER, INTENT(IN) :: MODEI
  !INTEGER, INTENT(IN) :: NMODES

  DOUBLE PRECISION, INTENT(OUT) :: SG

  DOUBLE PRECISION :: TP
  DOUBLE PRECISION :: Dpcm

  INTEGER :: I, K
  DOUBLE PRECISION :: PAR1, PAR2

  !NMD  = NMODES     ! Save aerosol params in COMMON
  ! remove this global declarations - these are the problem when running ccnspec per mode ...
  ! and then pdfactive for all modes at once
  !DO I = 1, NMD
  !  MODE(I) = MODEI(I)
  !  DPG(I)  = DPGI(I)
  !  SIG(I)  = SIGI(I)
  !  TP(I)   = TPI(I)
  !END DO

  TEMP = TPARC      ! Save parcel properties in COMMON
  PRES = PPARC
  CALL PROPS                            ! Thermophysical properties
  AKOH = 4.0d0*AMW*SURT/RGAS/TEMP/DENW  ! Kelvin parameter

  ! enforce once mode only
  ! also have to remove FHH logic, didnt get that working for one mode ccnspec.
  !DO K = 1, NMD
  !  IF (MODE(K).EQ.1) THEN              ! Kohler modes
      PAR1   = 4.0d0/27.0d0/AKKI/DPGI**3
      PAR2   = SQRT(PAR1*AKOH**3)
      SG     = EXP(PAR2) - 1.0d0

  !  ELSE IF (MODE(K).EQ.2) THEN         ! FHH modes
  !    CALL DpcFHH(DPG(K),TPARC,A,B,Dpcm)
  !    Dpc(K) = Dpcm
  !    SG(K)  = (AKOH/Dpc(K)) + (-A*(((Dpc(K)-DPG(K))/(2.0d0*Dw))**(-B)))
  !  END IF

  !END DO

  ! This is for doing PDF of updrafts all at once ...
  ! we will never use so comment out for safety.
  !! ** INITIALIZE: CALCULATE GAUSS QUADRATURE POINTS ***********************
  !IF (FIRST_GAULEG) THEN
  !  CALL GAULEG (XGS, WGS, NpGauss)
  !  FIRST_GAULEG = .FALSE.
  !END IF

  RETURN
END SUBROUTINE CCNSPEC
!===============================================================================



!===============================================================================
!===============================================================================
! *** SUBROUTINE DpcFHH
! *** THIS SUBROUTINE CALCULATES THE CRITICAL PARTICLE DIAMETER
!     ACCORDING TO THE FHH ADSOSPRTION ISOTHERM THEORY.
!
! *** WRITTEN BY PRASHANT KUMAR AND ATHANASIOS NENES
!===============================================================================
SUBROUTINE DpcFHH(Ddry,TPARC,A,B,Dc)
  DOUBLE PRECISION, INTENT(IN) :: Ddry
  DOUBLE PRECISION, INTENT(IN) :: TPARC
  DOUBLE PRECISION, INTENT(IN) :: A
  DOUBLE PRECISION, INTENT(IN) :: B
  DOUBLE PRECISION, INTENT(OUT) :: Dc

  DOUBLE PRECISION :: mu,mu1,mu2,mu3,X1,X2l,Dpcm,Dpcl,Dpcu,&
                      X3l,X2u,X3u,FDpcl,FDpcu,FDpcm,X2m,X3m

  TEMP = TPARC
  CALL PROPS

  mu = (4.0d0*SURT*AMW) / (RGAS*TEMP*DENW)
  mu1 = (mu*2*Dw)/((A*B)*((2.0d0*Dw)**(B+1)))
  mu2 = 1.0/mu1
  mu3 = 1.0-(mu2**(1/(1+B)))

  Dpcl = 0.0e0    ! Lower Limit
  Dpcu = 10.0e-4  ! Upper Limit

  DO WHILE (.TRUE.)

    X1 = mu2**(1/(1+B))
    X2l = Dpcl**(2/(1+B))
    X3l = X1*X2l
    FDpcl = ((Dpcl-X3l)/Ddry)-1.0d0

    X1 = mu2**(1/(1+B))
    X2u = Dpcu**(2/(1+B))
    X3u = X1*X2u
    FDpcu = ((Dpcu-X3u)/Ddry)-1.0d0

    Dpcm = (Dpcu+Dpcl)/2.0d0

    X1 = mu2**(1/(1+B))
    X2m = Dpcm**(2/(1+B))
    X3m = X1*X2m
    FDpcm = ((Dpcm-X3m)/Ddry)-1.0d0

    IF ((FDpcl*FDpcm).LE.ZERO) THEN
      IF (ABS(FDpcm).LE.10.0e-8) THEN
        EXIT
      ELSE
        Dpcl = Dpcl
        Dpcu = Dpcm
        CYCLE
      END IF

    ELSE IF ((FDpcl*FDpcm).GE.ZERO) THEN
      IF (ABS(FDpcm).LE.10.0e-8) THEN
        EXIT
      ELSE
        Dpcl = Dpcm
        Dpcu = Dpcu
        CYCLE
      END IF

    ELSE IF ((FDpcl*FDpcm).EQ.ZERO) THEN
      EXIT
    END IF

  END DO

  Dc = Dpcm

  RETURN
END SUBROUTINE DpcFHH
!===============================================================================



!===============================================================================
!===============================================================================
! *** SUBROUTINE PDFACTIV
! *** THIS SUBROUTINE CALCULATES THE CCN ACTIVATION FRACTION ACCORDING
!     TO THE Nenes and Seinfeld (2003) PARAMETERIZATION, WITH
!     MODIFICATION FOR NON-CONTUNUUM EFFECTS AS PROPOSED BY Fountoukis
!     and Nenes (2004). THIS ROUTINE CALCULATES FOR A PDF OF UPDRAFT VELOCITIES.
!
! *** WRITTEN BY ATHANASIOS NENES
! *** CONVERTED TO FORTRAN 90 BY PAUL BOWEN
!===============================================================================
SUBROUTINE PDFACTIV (WPARC,TPJ,AKK,A,B,ACCOM,SG,SIGW,TPARC,PPARC,SIGJ,DPGJ,NMODES,ACOND,BCOND,NACT,SMAX)
  DOUBLE PRECISION, INTENT(IN) :: WPARC
  DOUBLE PRECISION, INTENT(IN) :: TPJ(NSMX)
  DOUBLE PRECISION, INTENT(IN) :: AKK(NSMX)
  DOUBLE PRECISION, INTENT(IN) :: A
  DOUBLE PRECISION, INTENT(IN) :: B
  DOUBLE PRECISION, INTENT(IN) :: ACCOM
  DOUBLE PRECISION, INTENT(IN) :: SG(NSMX)
  DOUBLE PRECISION, INTENT(IN) :: SIGW
  DOUBLE PRECISION, INTENT(IN) :: TPARC
  DOUBLE PRECISION, INTENT(IN) :: PPARC
  DOUBLE PRECISION, INTENT(IN) :: SIGJ(NSMX)
  DOUBLE PRECISION, INTENT(IN) :: DPGJ(NSMX)
  INTEGER, INTENT(IN) :: NMODES
  DOUBLE PRECISION, INTENT(IN) :: ACOND(NSMX)
  DOUBLE PRECISION, INTENT(IN) :: BCOND(NSMX)
  DOUBLE PRECISION, INTENT(OUT) :: NACT
  DOUBLE PRECISION, INTENT(OUT) :: SMAX

  DOUBLE PRECISION :: NACTI, DENOM
  DOUBLE PRECISION :: PDF

  DOUBLE PRECISION :: TP(NSMX)

  INTEGER :: I

  DOUBLE PRECISION :: PLIMT, PROBI, WHI, WLO, SCAL, WPI, SMAXI

  NMD  = NMODES     ! Save aerosol params in COMMON
  DO I = 1, NMD
    !  MODE = MODEI
    ! ^ set to 1, i.e., no FHH
    DPG(I)  = DPGJ(I)
    SIG(I)  = SIGJ(I)
    TP(I)   = TPJ(I)
  END DO
  ! ^ Now that we've decoupled ccnspec from these global parameters we can assign them here ...

  ! To be completely independent of ccnspec (can comment it out) need to define these also ...
  TEMP = TPARC      ! Save parcel properties in COMMON
  PRES = PPARC
  CALL PROPS                            ! Thermophysical properties
  AKOH = 4.0d0*AMW*SURT/RGAS/TEMP/DENW  ! Kelvin parameter

  ! *** Single updraft case ********************************
  IF (SIGW.LT.1.0e-10) THEN

    ! *** Case where updraft is very small *****************
    IF (WPARC.LE.1.0d-6) THEN
      SMAX  = 0.0d0
      NACT  = 0.0d0
      RETURN
    END IF

    CALL ACTIVATE (WPARC,TP,AKK,A,B,ACCOM,SG,ACOND,BCOND,NACT,SMAX)

  ELSE ! *** PDF of updrafts *******************************
    NACT  = ZERO
    SMAX  = ZERO
    DENOM = ZERO
    PLIMT = 1.0e-3                                          ! Probability of High Updraft limit
    PROBI = SQRT(-2.0d0*LOG(PLIMT*SIGW*SQ2PI))
    WHI   = WPARC + SIGW*PROBI                              ! Upper updrft limit
    WLO   = 0.05d0                                          ! Low updrft limit
    SCAL  = 0.5d0*(WHI-WLO)                                 ! Scaling for updrafts
    DO I = 1, NpGauss
      WPI  = WLO + SCAL*(1.0d0-XGS(I))                                ! Updraft
      CALL ACTIVATE(WPI,TP,AKK,A,B,ACCOM,SG,ACOND,BCOND,NACTI,SMAXI)              ! # of drops
      PDF  = (1.0d0/SQ2PI/SIGW) * EXP(-0.5d0*((WPI-WPARC)/SIGW)**2)   ! Prob. of updrafts
      NACT = NACT + WGS(I)*(PDF*NACTI)                                ! Integral for drops
      SMAX = SMAX + WGS(I)*(PDF*SMAXI)                                ! Integral for Smax
      DENOM = DENOM + WGS(I)*PDF
      IF (PDF.LT.PLIMT) EXIT ! early exit from loop if converged
    END DO
    NACT = NACT/DENOM
    SMAX = SMAX/DENOM
  END IF

  RETURN
END SUBROUTINE PDFACTIV
!===============================================================================



!===============================================================================
!===============================================================================
! *** SUBROUTINE ACTIVATE
! *** THIS SUBROUTINE CALCULATES THE CCN ACTIVATION FRACTION ACCORDING
!     TO THE Nenes and Seinfeld (2003) PARAMETERIZATION, WITH
!     MODIFICATION FOR NON-CONTUNUUM EFFECTS AS PROPOSED BY Fountoukis
!     and Nenes (in preparation).
!
! *** WRITTEN BY ATHANASIOS NENES FOR KOHLER PARTICLES
! *** MODIFIED BY PRASHANT KUMAR AND ATHANASIOS NENES TO INCLUDE FHH PARTICLES
! *** CONVERTED TO FORTRAN 90 BY PAUL BOWEN
!===============================================================================
SUBROUTINE ACTIVATE (WPARC,TP,AKK,A,B,ACCOM,SG,ACOND,BCOND,NDRPL,SMAX)
  DOUBLE PRECISION, INTENT(IN) :: WPARC
  DOUBLE PRECISION, INTENT(IN) :: TP(NSMX)
  DOUBLE PRECISION, INTENT(IN) :: AKK(NSMX)
  DOUBLE PRECISION, INTENT(IN) :: A
  DOUBLE PRECISION, INTENT(IN) :: B
  DOUBLE PRECISION, INTENT(IN) :: ACCOM
  DOUBLE PRECISION, INTENT(IN) :: SG(NSMX)
  DOUBLE PRECISION, INTENT(IN) :: ACOND(NSMX)
  DOUBLE PRECISION, INTENT(IN) :: BCOND(NSMX)
  DOUBLE PRECISION, INTENT(OUT) :: NDRPL
  DOUBLE PRECISION, INTENT(OUT) :: SMAX

  DOUBLE PRECISION :: WPARCEL
  DOUBLE PRECISION :: BET1, BET2, BETA
  DOUBLE PRECISION :: C1, C2, C3, C4, X_FHH
  DOUBLE PRECISION :: DV, DBIG, DLOW, COEF
  DOUBLE PRECISION :: CF1, CF2
  DOUBLE PRECISION :: X1, X2, X3, Y1, Y2, Y3
  DOUBLE PRECISION :: SINTEG1, SINTEG2, SINTEG3
  INTEGER :: I

  DOUBLE PRECISION, PARAMETER :: EPS = 1d-5       ! Convergence criterion
  INTEGER, PARAMETER :: MAXIT = 30                ! Max iterations for solution

  ! *** Setup common block variables
  DV    = (0.211d0/PRESA)*(TEMP/273.15d0)**1.94d0
  DV    = DV*1.0d-4                     ! Water vapor diffusivity in air
  DBIG  = 5.0d-6
  DLOW  = 0.207683d0*(ACCOM**(-0.33048d0))
  DLOW  = DLOW*1.0d-6

  ! Compute an average diffusivity Dv as a function of ACCOM
  COEF  = SQRT((2.0d0*PI*AMW/(RGAS*TEMP)))
  DV    = (DV/(DBIG-DLOW)) * ((DBIG-DLOW)-(2.0d0*DV/ACCOM) * COEF * &
            (DLOG((DBIG+(2.0d0*DV/ACCOM)*COEF)/(DLOW+(2.0d0*DV/ACCOM) * COEF)))) ! Non-continuum effects

  WPARCEL = WPARC

  ! *** Setup constants
  ALFA = GRAV*AMW*DHV/CPAIR/RGAS/TEMP/TEMP - GRAV*AMA/RGAS/TEMP
  BET1 = PRES*AMA/PSAT/AMW + AMW*DHV*DHV/CPAIR/RGAS/TEMP/TEMP
  BET2 = RGAS*TEMP*DENW/PSAT/DV/AMW/4.0d0 + &
          DHV*DENW/4.0d0/AKA/TEMP*(DHV*AMW/RGAS/TEMP - 1.0d0)
  BETA = 0.5d0*PI*BET1*DENW/BET2/ALFA/WPARC/DAIR
  CF1  = 0.5d0*SQRT((1.0d0/BET2)/(ALFA*WPARC))
  CF2  = AKOH/3.0d0

  !     DETERMINATION OF EXPONENT FOR FHH PARTICLES
  C1    = D11 + D12/A + D13/A**2 + D14/A**3 + D15/A**4
  C2    = D21 + D22/A + D23/A**2 + D24/A**3 + D25/A**4
  C3    = D31 + D32/A + D33/A**2 + D34/A**3 + D35/A**4
  C4    = D41 + D42/A + D43/A**2 + D44/A**3 + D45/A**4
  X_FHH = C1 + C2/B + C3/B**2 + C4/B**3

  ! *** INITIAL VALUES FOR BISECTION ***********************
  X1 = 1.0d-5     ! Min cloud supersaturation -> 0
  CALL SINTEGRAL(X1,NDRPL,WPARCEL,TP,X_FHH,BET2,SG,ACOND,BCOND,SINTEG1,SINTEG2,SINTEG3)
  Y1 = (SINTEG1*CF1 + SINTEG2*CF2 + SINTEG3*CF1)*BETA*X1 - 1.0d0
  !
  X2 = 0.1d0      ! MAX cloud supersaturation = 10%
  CALL SINTEGRAL(X2,NDRPL,WPARCEL,TP,X_FHH,BET2,SG,ACOND,BCOND,SINTEG1,SINTEG2,SINTEG3)
  Y2 = (SINTEG1*CF1 + SINTEG2*CF2 + SINTEG3*CF1)*BETA*X2 - 1.0d0

  ! *** PERFORM BISECTION **********************************
  DO I = 1, MAXIT
    X3 = 0.5d0*(X1+X2)
    CALL SINTEGRAL(X3,NDRPL,WPARCEL,TP,X_FHH,BET2,SG,ACOND,BCOND,SINTEG1,SINTEG2,SINTEG3)
    Y3 = (SINTEG1*CF1 + SINTEG2*CF2 + SINTEG3*CF1)*BETA*X3 - 1.0d0

    IF (SIGN(1.0d0,Y1)*SIGN(1.0d0,Y3) .LE. ZERO) THEN  ! (Y1*Y3 .LE. ZERO)
      Y2 = Y3; X2 = X3
    ELSE
      Y1 = Y3; X1 = X3
    END IF

    IF (ABS(X2-X1) .LE. EPS*X1) EXIT ! early exit from loop if converged
    NITER = I

  END DO

  ! *** CONVERGED ; RETURN *********************************
  X3 = 0.5d0*(X1+X2)
  CALL SINTEGRAL(X3,NDRPL,WPARCEL,TP,X_FHH,BET2,SG,ACOND,BCOND,SINTEG1,SINTEG2,SINTEG3)
  Y3 = (SINTEG1*CF1 + SINTEG2*CF2 + SINTEG3*CF1)*BETA*X3 - 1.0d0

  SMAX = X3

  RETURN

END SUBROUTINE ACTIVATE
!===============================================================================



!===============================================================================
!===============================================================================
! *** SUBROUTINE SINTEGRAL
! *** THIS SUBROUTINE CALCULATES THE CONDENSATION INTEGRALS, ACCORDING
!     TO THE POPULATION SPLITTING ALGORITHM AND THE SUBSEQUENT VERSIONS:
!
!       - Nenes and Seinfeld (2003)       Population Splitting
!       - Fountoukis and Nenes (2004)     Modal formulation
!       - Barahona and Nenes (2010)       Approach for large CCN
!       - Morales and Nenes (2014)        Population Splitting revised
!
! *** WRITTEN BY ATHANASIOS NENES for Kohler Particles
! *** MODFIFIED BY PRASHANT KUMAR AND ATHANASIOS NENES TO INCLUDE FHH PARTICLES
! *** CONVERTED TO FORTRAN 90 BY PAUL BOWEN
!===============================================================================
SUBROUTINE SINTEGRAL(SPAR, SUMMA, WPARCEL, TP, XFHH, BET2, SG, ACOND, BCOND, SUM, SUMMAT, SUMFHH)
  DOUBLE PRECISION, INTENT(IN) :: SPAR
  DOUBLE PRECISION, INTENT(OUT) :: SUMMA
  DOUBLE PRECISION, INTENT(IN) :: WPARCEL
  DOUBLE PRECISION, INTENT(IN) :: TP(NSMX)
  DOUBLE PRECISION, INTENT(IN) :: XFHH
  DOUBLE PRECISION, INTENT(IN) :: BET2
  DOUBLE PRECISION, INTENT(IN) :: SG(NSMX)
  DOUBLE PRECISION, INTENT(IN) :: ACOND(NSMX)
  DOUBLE PRECISION, INTENT(IN) :: BCOND(NSMX)
  DOUBLE PRECISION, INTENT(OUT) :: SUM
  DOUBLE PRECISION, INTENT(OUT) :: SUMMAT
  DOUBLE PRECISION, INTENT(OUT) :: SUMFHH

  DOUBLE PRECISION :: Nd(NSMX), &
                      INTEG1(NSMX),INTEG2(NSMX),&
                      INTEG1F(NSMX),NdF(NSMX)

  DOUBLE PRECISION :: ERF1,ERF2,ERF3,ERF4,ERF5,ERF6,ERF4F,ERF5F,ERF66F
  DOUBLE PRECISION :: ORISM1, ORISM2, ORISM3, ORISM4, ORISM5, ORISM6
  DOUBLE PRECISION :: intaux2, intaux1p1, intaux1p2, DLGSP1, DLGSP2
  DOUBLE PRECISION :: scrit

  DOUBLE PRECISION :: ORISM1F, ORISM2F, ORISM3F, ORISM4F, ORISM5F, &
                      ORISM6F, ORISM7F, ORISM8F, ORISM9F, ORISM10F, &
                      ORISM11F, ORISM66F

  DOUBLE PRECISION, PARAMETER :: SQTWO = SQRT(2.0d0)

  INTEGER :: J

  DOUBLE PRECISION :: DESCR, RATIO, SSPLT1, SSPLT2, SSPLT
  DOUBLE PRECISION :: DLGSG, DLGSP, DEQ, DW3, EKTH, DLGSGF, DLGSPF

  LOGICAL :: CRIT2

  DOUBLE PRECISION :: zeps

  ! define zeps for conditionals
  zeps=EPSILON(1.0d0)

  ! ** Population Splitting -- Modified by Ricardo Morales 2014
  DESCR  = 1.0d0 - (16.0d0/9.0d0)*ALFA*WPARCEL*BET2*(AKOH/SPAR**2)**2
  IF (DESCR.LE.0.0d0) THEN
    CRIT2  = .TRUE.
    scrit  = ((16.0d0/9.0d0)*ALFA*WPARCEL*BET2*(AKOH**2))**(0.25d0)       ! Scrit - (only for DELTA < 0 )
    RATIO  = (2.0d7/3.0)*AKOH*(SPAR**(-0.3824d0) - scrit**(-0.3824d0))    ! Computing sp1 and sp2 (sp1 = sp2)
    RATIO  = 1.0d0/SQTWO + RATIO
    IF (RATIO.GT.1.0d0) RATIO = 1.0d0
    SSPLT2 = SPAR*RATIO
  ELSE
    CRIT2  = .FALSE.
    SSPLT1 = 0.5d0*(1.0d0-SQRT(DESCR))                      ! min root --> sp1
    SSPLT2 = 0.5d0*(1.0d0+SQRT(DESCR))                      ! max root --> sp2
    SSPLT1 = SQRT(SSPLT1)*SPAR                              ! Multiply ratios with Smax
    SSPLT2 = SQRT(SSPLT2)*SPAR
  END IF

  SSPLT = SSPLT2  ! Store Ssplit in COMMON

  ! *** Computing the condensation integrals I1 and I2 *****
  SUM     = 0.0d0   ! contribution of integral 1 for Kohler
  SUMMAT  = 0.0d0   ! contribution of integral 2 for kohler
  SUMMA   = 0.0d0   ! Variable that stores all droplets
  SUMFHH  = 0.0d0   ! contribution of FHH integral

  DO J = 1, NMD

    !IF (SG(J) .GT. 0.0d0) THEN
    IF (TP(J) .GT. zeps .AND. DPG(J) .GT. 2.0d-9 .AND. &
            ACOND(J) .GT. zeps .AND. BCOND(J) .GT. zeps) THEN

      ! Again, remove FHH logic ...
      !IF (MODE(J).EQ.1) THEN              ! Kohler modes
        DLGSG  = DLOG(SIG(J))                                 ! ln(sigmai)
        DLGSP  = DLOG(SG(J)/SPAR)                             ! ln(sg/smax)
        DLGSP2 = DLOG(SG(J)/SSPLT2)                           ! ln(sg/sp2)

        ORISM1 = 2.0d0*DLGSP2/(3.0d0*SQTWO*DLGSG)             ! u(sp2)
        ORISM2 = ORISM1 - 3.0d0*DLGSG/(2.0d0*SQTWO)           ! u(sp2)-3ln(sigmai)/(2sqrt(2)
        ORISM5 = 2.0d0*DLGSP/(3.0d0*SQTWO*DLGSG)              ! u(smax)
        ORISM3 = ORISM5 - 3.0d0*DLGSG/(2.0d0*SQTWO)           ! u(smax)-3ln(sigmai)/(2sqrt(2)
        DEQ    = AKOH*2.0d0/SG(J)/3.0d0/SQRT(3.0d0)           ! Dp0 = Dpc/sqrt(3) - Equilibrium diameter

        ERF2   = ERFP(ORISM2)
        ERF3   = ERFP(ORISM3)

        INTEG2(J) = (EXP(9.0d0/8.0d0*DLGSG**2)*TP(J)/SG(J))*(ERF2 - ERF3)         ! I2(sp2,smax)

        IF (CRIT2) THEN
          ORISM6 = (SQTWO*DLGSP2/3.0d0/DLGSG) - (1.5d0*DLGSG/SQTWO)
          ERF6   = ERFP(ORISM6)

          INTEG1(J) = 0.0d0
          DW3       = TP(j) * DEQ * EXP(9.0d0/8.0d0*DLGSG**2) * (1.0d0-ERF6) * SQRT(BET2*ALFA*WPARCEL) ! 'inertially' limited particles

        ELSE
          EKTH    = EXP(9.0d0/2.0d0*DLGSG**2)
          DLGSP1  = DLOG(SG(J)/SSPLT1)                        ! ln(sg/sp1)
          ORISM4  = ORISM1 + 3.0d0*DLGSG/SQTWO                ! u(sp2) + 3ln(sigmai)/sqrt(2)
          ERF1    = ERFP(ORISM1)
          ERF4    = ERFP(ORISM4)

          intaux1p2 =  TP(J)*SPAR*((1.0d0-ERF1) - 0.5d0*((SG(J)/SPAR)**2)*EKTH*(1.0d0-ERF4))  ! I1(0,sp2)

          ORISM1  = 2.0d0*DLGSP1/(3.0d0*SQTWO*DLGSG)          ! u(sp1)
          ORISM4  = ORISM1 + 3.0d0*DLGSG/SQTWO                ! u(sp1) + 3ln(sigmai)/sqrt(2)
          ORISM6  = (SQTWO*DLGSP1/3.0d0/DLGSG)-(1.5d0*DLGSG/SQTWO)

          ERF1 = ERFP(ORISM1)
          ERF4 = ERFP(ORISM4)
          ERF6 = ERFP(ORISM6)

          intaux1p1 = TP(J)*SPAR*((1.0d0-ERF1) - 0.5d0*((SG(J)/SPAR)**2)*EKTH*(1.0d0-ERF4))    ! I1(0,sp1)

          INTEG1(J) = intaux1p2 - intaux1p1                   ! I1(sp1,sp2) = I1(0,sp2) - I1(0,sp1)

          DW3 = TP(j) * DEQ * EXP(9.0d0/8.0d0*DLGSG**2) * (1.0d0-ERF6) * SQRT(BET2*ALFA*WPARCEL)      ! 'inertially' limited particles.

        END IF

        ! *** Calculate number of Drops ***
        ERF5    = ERFP(ORISM5)

        Nd(J)   = (TP(J)/2.0d0)*(1.0d0-ERF5)
        SUM     = SUM    + INTEG1(J) + DW3          !SUM OF INTEGRAL 1 FOR KOHLER
        SUMMAT  = SUMMAT + INTEG2(J)                !SUM OF INTEGRAL 2 FOR KOHLER
        SUMMA   = SUMMA  + Nd(J)                    !SUM OF ACTIVATED KOHLER PARTICLES

      !ELSE IF (MODE(J).EQ.2) THEN                             ! FHH modes
      !  DLGSGF  = DLOG(SIG(J))                                ! ln(sigma,i)
      !  DLGSPF  = DLOG(SG(J)/SPAR)                            ! ln(sg/smax)
      !  ORISM1F = (SG(J)**2)/(SPAR**2)                        ! (sg/smax)^2
      !  ORISM2F = EXP(2.0d0*XFHH**2*DLGSGF**2)          ! exp(term)
      !  ORISM3F = SQTWO*XFHH*DLGSGF                           ! sqrt(2).x.ln(sigma,i)
      !  ORISM4F = DLGSPF/(-1.0d0*ORISM3F)                     ! Umax
      !  ORISM5F = ORISM3F - ORISM4F
      !  ERF5F   = ERFP(ORISM5F)
      !  ORISM6F = ERF5F
      !  ORISM7F = ORISM6F + 1.0d0
      !  ORISM8F = 0.5d0*ORISM1F*ORISM2F*ORISM7F
      !  ERF4F   = ERFP(ORISM4F)
      !  ORISM9F = ORISM8F + ERF4F - 1.0d0

      !  INTEG1F(J) = -1.0d0*TP(J)*SPAR*ORISM9F

      !  ! *** Calculate number of drops activated by FHH theory
      !  ERF4F   = ERFP(ORISM4F)

      !  NdF(J)  = (TP(J)/2.0d0) * (1.0d0-ERF4F)
      !  SUMFHH  = SUMFHH + INTEG1F(J)     !Sum of Integral 1 for FHH
      !  SUMMA   = SUMMA + NdF(J)          !Sum of ACTIVATED Kohler + FHH particles

      !END IF

    END IF

  END DO

  RETURN

END SUBROUTINE SINTEGRAL
!===============================================================================



!===============================================================================
!===============================================================================
! *** SUBROUTINE PROPS
! *** THIS SUBROUTINE CALCULATES THE GLOBAL THERMOPHYSICAL PROPERTIES
!
! *** WRITTEN BY ATHANASIOS NENES
! *** CONVERTED TO FORTRAN 90 BY PAUL BOWEN
!===============================================================================
SUBROUTINE PROPS
  PRESA = PRES/1.0135d5                            ! Pressure (Pa)
  DAIR  = PRES*AMA/RGAS/TEMP                      ! Air density
  !AKA   = (4.39d0+0.071d0*TEMP)*1.0d-3            ! Air thermal conductivity
  AKA   =  (5.69d0 + 0.017d0 *(TEMP-273.15d0)) * 1.0d-5 * 4.186d0 * 1.0d2 
  PSAT  = VPRES(SNGL(TEMP))*(1.0e5/1.0d3)         ! Saturation vapor pressure
  SURT  = SFT(SNGL(TEMP))                         ! Surface Tension for water (J m-2)

  RETURN

END SUBROUTINE PROPS
!===============================================================================



!===============================================================================
!===============================================================================
! *** FUNCTION VPRES
! *** THIS FUNCTION CALCULATES SATURATED WATER VAPOUR PRESSURE AS A
!     FUNCTION OF TEMPERATURE. VALID FOR TEMPERATURES BETWEEN -50 AND 50 C.
! *** CONVERTED TO FORTRAN 90 BY PAUL BOWEN
!-------------------------------ARGUMENTS / USAGE-------------------------------
!  INPUT:
!     [T]
!     REAL variable.
!     Ambient temperature expressed in Kelvin.
!  OUTPUT:
!     [VPRES]
!     REAL variable.
!     Saturated vapor pressure expressed in mbar.
!===============================================================================
DOUBLE PRECISION FUNCTION VPRES(T)
  REAL, INTENT(IN) :: T
  REAL, PARAMETER :: A(0:6) = [ 6.107799610E+0, 4.436518521E-1, &
                                1.428945805E-2, 2.650648471E-4, &
                                3.031240396E-6, 2.034080948E-8, &
                                6.136820929E-11 ]
  DOUBLE PRECISION :: TTEMP
  INTEGER :: I

  !TTEMP = T - 273.15d0
  !VPRES = A(6)*TTEMP
  !DO I = 5, 1, -1
  !  VPRES = (VPRES + A(I))*TTEMP
  !END DO
  !VPRES = VPRES + A(0)

  !VPRES = 611.d0*EXP(17.27d0*(T-273.15d0)/(T-35.85d0)) * 1.0d-3
  VPRES = 611.d0*EXP(17.27d0*(T-273.15d0)/(T-35.85d0)) * 1.0d-2

  RETURN

END
!===============================================================================



!===============================================================================
! *** FUNCTION SFT
! *** THIS FUNCTION CALCULATES WATER SURFACE TENSION AS A
!     FUNCTION OF TEMPERATURE. VALID FOR TEMPERATURES BETWEEN -40 AND 40 C.
!-------------------------------ARGUMENTS / USAGE-------------------------------
!  INPUT:
!     [T]
!     REAL variable.
!     Ambient temperature expressed in Kelvin.
!  OUTPUT:
!     [SFT]
!     REAL variable.
!     Surface Tension expressed in J m-2.
!===============================================================================
DOUBLE PRECISION FUNCTION SFT(T)
  REAL, INTENT(IN) :: T

  DOUBLE PRECISION :: TPARS

  !TPARS = T - 273.15d0
  !SFT   = 0.0761 - 1.55e-4*TPARS

  SFT   = 0.0750d0

  RETURN

END
!===============================================================================



!===============================================================================
! Calculation of points and weights for N point GAUSS integration
!===============================================================================
SUBROUTINE GAULEG(X,W,N)
  DOUBLE PRECISION, INTENT(OUT) :: X(N)
  DOUBLE PRECISION, INTENT(OUT) :: W(N)
  INTEGER, INTENT(IN) :: N

  INTEGER :: M, I, J
  DOUBLE PRECISION :: XM, XL, Z, Z1, P1, P2, P3, PP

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

END
!===============================================================================



!===============================================================================
! *** REAL FUNCTION ERFP
! *** THIS SUBROUTINE CALCULATES THE ERROR FUNCTION USING A
! *** POLYNOMIAL APPROXIMATION
!===============================================================================
DOUBLE PRECISION FUNCTION ERFP(x)
  DOUBLE PRECISION, INTENT(IN) :: x

  DOUBLE PRECISION :: axx, y

  DOUBLE PRECISION, PARAMETER :: AA(4) = [0.278393d0,0.230389d0,0.000972d0,0.078108d0]

  y = DABS(DBLE(x))
  axx = 1.0d0 + y*(AA(1) + y*(AA(2) + y*(AA(3) + y*AA(4))))
  axx = axx*axx
  axx = axx*axx
  axx = 1.0d0 - (1.0d0/axx)
  IF(x.LE.ZERO) THEN
    ERFP = -axx
  ELSE
    ERFP = axx
  END IF

  RETURN

END FUNCTION


END MODULE MN2014

