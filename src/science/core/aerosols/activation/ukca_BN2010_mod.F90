! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: Calculates number concentration of aerosol particles
!               which become "activated" into cloud droplets from MODE
!               aerosol results from BN2010 activation scheme.
!               Heavily based on the ukca_abdul_razzak_mod.F90 code.
!
!  UKCA is a community model supported by The Met Office and
!  NCAS, with components provided by The University of Cambridge,
!  University of Leeds, University of Oxford and The Met Office.
!  See www.ukca.ac.uk
!
! Code Owners: P. Bowen, D. Partridge (University of Exeter)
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
MODULE ukca_BN2010_mod

USE ukca_mode_setup,    ONLY: nmodes
USE umPrintMgr,         ONLY: umMessage, umPrint, PrintStatus, PrStatus_Diag
USE yomhook,            ONLY: lhook, dr_hook
USE parkind1,           ONLY: jprb, jpim
USE ukca_um_legacy_mod, ONLY: grav => g        ! acc due to gravity
USE ukca_constants,     ONLY: pi
USE ukca_config_constants_mod, ONLY: rgas => rmol ! gas constant

! Question, is fact this cancelled out a problem for the UM? (PB: No problem for UM, but not good practice) !TODO: fix this
IMPLICIT NONE

PUBLIC ukca_BN2010

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName = 'UKCA_BN2010_MOD'

! ** Mode Information
! Note currently these parameters are set to dummy value as not required in currently formulation of CCNSPEC subroutine within ukca_BN2010_mod.F90.
! If one wishes to use these variables in CCNSPEC subroutine they will need setting to appropriate values per mode.
! end of local variables for Barahona activation scheme
INTEGER, PARAMETER :: mode(nmodes) = 1
!currently things are not set up for anything other than MODE(nmodes)=1,

PRIVATE


INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
REAL(KIND=jprb)               :: zhook_handle

CONTAINS



SUBROUTINE ukca_BN2010(kbdim,   klev,                                          &
                                 glomap_variables_local,                       &
                                 pesw,                                         &
                                 pn,      pxtm1,                               &
                                 ptm1,    papm1,                               &
                                 pqm1,    prdry,                               &
                                 nwbins,  pwarr,                               &
                                 pwpdf,   pwbin,                               &
                                 l_fix_ukca_hygroscopicities_local,            &
                                 pcldflag,                                     &
                                 psmax,   pwchar,                              &
                                 pcdncactm, pcdncact,                          &
                                 kappam,                                       &
                                 pa, pb,                                       &
  		                           nkappa, scritm )
! *aero_activ* calculates the number of activated aerosol
!              particles from the aerosol size-distribution,
!              composition and ambient supersaturation
!
! Author:
! -------
! Philip Stier, MPI-MET                  2002/2003
! Rosalind West, AOPP, Oxford            2008
! Daniel Partridge, AOPP, Oxford         2013/2014
!
! Method:
! -------
! The calculation of the activation can be reduced to 3 tasks:
!
! I)   Calculate the maximum supersaturation
! II)  Calculate the corresponding radius of activation
!      for each mode
! III) Calculate the number of particles that are larger
!      then the radius of activation for each mode.
!
! III) Calculation of the number of activated particles:
!      See the routine aero_activ_tail below.
!
! References:
! -----------
! Abdul-Razzak et al., JGR, 103, D6, 6123-6131, 1998.
! Abdul-Razzak and Ghan, JGR, 105, D5, 6837-6844, 2000.
! Pruppbacher and Klett, Kluewer Ac. Pub., 1997.
! West et al., ACP, 14, 2014. doi:10.5194/acp-14-6369-2014
! Barahona et al., ACP, 10, 2467-2473, 2010
! Petters and Kreidenweis, 2007, ACP, 7, 1961-1971, 2007.

USE ukca_mode_setup,       ONLY: nmodes, glomap_variables_type

USE ukca_activ_mod,        ONLY: activclosest
USE ukca_um_legacy_mod,    ONLY: gg => g,  &  ! Acceleration due to gravity
                                 cp   ! Specific heat at const p J/(kg.K)
USE ukca_constants,        ONLY: mmw,      &  ! H2O molecular weight kg/mol
                                 m_air,    &  ! Dry air  ------ " ---------
                                 zsten,    &  ! surface tension of H2O [J m-2]
                                 zosm,     &  ! Osmotic coefficient
                                 pi,       &
                                 zerodegc     ! in K
USE water_constants_mod,   ONLY: tm,        & ! t melt 273.15 K
                                 rho_water, & ! density H2O kg/m^3
                                 lc           ! latent heat of condensation J/kg
USE umPrintMgr,            ONLY: umMessage, umPrint, PrintStatus, PrStatus_Diag
USE yomhook,               ONLY: lhook, dr_hook
USE parkind1,              ONLY: jprb, jpim
USE umErf_mod,             ONLY: umErf
USE ereport_mod,           ONLY: ereport
USE errormessagelength_mod,   ONLY: errormessagelength
USE ukca_config_constants_mod, ONLY: rmol ! gas constant

! Added for the kappa caculations
USE ukca_kappa_mod,        ONLY: kappa

! Added for BN2010 activation scheme and the
! calculation of critical supersaturation (Petters and Kreidenweis, 2007) if nkappa set to true.

! Added for BN2010 activation scheme and the
USE BN2010,                ONLY: CCNSPEC, PDFACTIV,AKA,NSMX ! BN2010 activation scheme

IMPLICIT NONE

!--- Arguments:

INTEGER, INTENT(IN) :: kbdim                    !
INTEGER, INTENT(IN) :: klev                     !
TYPE(glomap_variables_type), TARGET, INTENT(IN) :: glomap_variables_local
INTEGER, INTENT(IN) :: nwbins                   !
LOGICAL, INTENT(IN) :: nkappa                   ! Switch for turning on kappa-kohler
REAL, INTENT(IN)  :: ptm1(kbdim,klev)         ! temperature
REAL, INTENT(IN)  :: papm1(kbdim,klev)        ! pressure
REAL, INTENT(IN)  :: pqm1(kbdim,klev)         ! specific humidity
REAL, INTENT(IN)  :: pesw(kbdim,klev)         ! saturation water vapour pressure
REAL, INTENT(IN)  :: prdry(kbdim,klev,nmodes) ! dry radius for each mode
REAL, INTENT(IN)  :: pn (kbdim,klev,nmodes)   ! aerosol number concentration
!                                                     ! for each mode [m-3]
! aerosol tracers mass
REAL, INTENT(IN)  :: pxtm1(kbdim,klev,nmodes,glomap_variables_local%ncp)
!                                                        ! mixing ratio
! pdf of updraught velocities:
REAL,INTENT(IN)     :: pwarr(kbdim,klev,nwbins)  ! lin array of vert vel [m s-1]
REAL,INTENT(IN)     :: pwpdf(kbdim,klev,nwbins)  ! lin array of pdf of w [m s-1]
REAL,INTENT(IN)     :: pwbin(kbdim,klev,nwbins)  ! w bin width [m s-1]

! local copy of temp logical from glomap_config for hygroscopicity fix
LOGICAL,INTENT(IN) :: l_fix_ukca_hygroscopicities_local

INTEGER, INTENT(IN) :: pcldflag(kbdim,klev)  ! cloud flag=1 if cloud in grid
                                                              ! box, else 0

! max supersaturation [fraction]
REAL, INTENT(OUT)   :: psmax(kbdim,klev)

! calculated characteristic updraught vel [m s-1]
REAL, INTENT(OUT)   :: pwchar(kbdim,klev)

! expected number of activated particles in each mode
REAL, INTENT(OUT)   :: pcdncactm(kbdim,klev,nmodes)

! expected number of activated particles over all modes
REAL, INTENT(OUT)   :: pcdncact(kbdim,klev)

! Critical supersaturations
REAL, INTENT(OUT)   :: scritm(kbdim,klev,nmodes)

! Kappa values for all modes
REAL, INTENT(OUT)   :: kappam(kbdim,klev,nmodes)

! Kohler A diagnostic
REAL, INTENT(OUT)   :: pa(kbdim,klev,nmodes)

! Kohler B diagnostics for all modes
REAL, INTENT(OUT)   :: pb(kbdim,klev,nmodes)

!--- Local variables:

! Caution - pointers to TYPE glomap_variables_local%
!           have been included here to make the code easier to read
!           take care when making changes involving pointers
LOGICAL, POINTER :: component(:,:)
REAL,    POINTER :: mm(:)
LOGICAL, POINTER :: mode(:)
INTEGER, POINTER :: ncp
REAL,    POINTER :: no_ions(:)
REAL,    POINTER :: rhocomp(:)
REAL,    POINTER :: sigmag(:)
INTEGER, POINTER :: modesol(:)

REAL :: zsigmaln(nmodes)   ! ln(geometric std dev)
REAL :: zsigma(nmodes)     ! geometric std dev

INTEGER :: jmod            ! loop counters
INTEGER :: jcp
INTEGER :: jl
INTEGER :: jk
INTEGER :: jw

REAL :: zmassfrac
REAL :: zalpha
REAL :: zeps
REAL :: zgamma
REAL :: zf
REAL :: zg
REAL :: zxi
REAL :: zeta
REAL :: zsum
REAL :: zgrowth
REAL :: zdif
REAL :: zxv
REAL :: zk
REAL :: zka
REAL :: zerf_ratio
REAL :: zwpwdw                      !
REAL :: zpwdw                       !

REAL :: zsmax(kbdim,klev)           ! maximum supersaturation
REAL :: zsumtop(kbdim,klev)         !
REAL :: zsumbot(kbdim,klev)         !
REAL :: zw                          ! total vertical velocity[m s-1]

REAL :: zrc                         ! critical radius of a dry aerosol particle
                                    ! that becomes activated at the ambient
                                    ! radius of activation
REAL :: zmasssum(kbdim,klev,nmodes) !
REAL :: za(kbdim,klev,nmodes)       ! curvature parameter A of the Koehler eqn
REAL :: zb(kbdim,klev,nmodes)       ! hygroscopicity parameter B of Koehler eqn
REAL :: hygros(kbdim,klev,nmodes)   ! dummy variable for hygroscopicity
REAL :: zsm(kbdim,klev,nmodes)      ! critical supersaturation for activating
                                    ! particles with the mode No. median radius

REAL :: zcdnc(kbdim,klev,nwbins)    ! CDNC calculated at each increment of w
REAL :: zcdnc_check(kbdim,klev,nwbins)    ! TEMP CHECK VARIABLE CDNC calculated at each increment of w
REAL :: zcdncm                      ! CDNC calculated at each increment of w
                                    ! by mode
REAL :: psmax2(kbdim,klev)          ! max supersaturation [fraction]
REAL :: zndtopm(kbdim,klev,nmodes,nwbins) ! top line integral for calc
                                          ! pcdncactm
REAL :: zndbotm(kbdim,klev,nmodes,nwbins) ! bottom line integral for calc
                                          ! pcdncactm
REAL :: zndtop(kbdim,klev,nwbins)   ! top line integral for calc pcdncact
REAL :: zndbot(kbdim,klev,nwbins)   ! bottom line integral for calc pcdncact

REAL :: zrc_out(kbdim,klev,nmodes) ! stored critical radius of a dry aerosol particle
REAL :: zrc_av(kbdim,klev,nmodes) ! critical radius of a dry aerosol particle averaged over the updraft pdf

! error handling
CHARACTER(LEN=errormessagelength) :: cmessage
INTEGER :: icode

! local variables used for finding wchar
INTEGER :: zclsloc
REAL :: zcls

REAL, PARAMETER :: p0=101325.0     ! in Pa

!---constants needed which now come from mo_constants: !TODO: remove
! REAL, PARAMETER :: t0=273.15             !in K   =zerodegc
! REAL, PARAMETER :: rhoh2o= 1000.0        ! =rho_water density of liquid water
                                           ! in kg/m3
! REAL, PARAMETER :: argas = 8.314409      ! =rmol universal gas constant in
                                           ! J/K/mol
! REAL, PARAMETER :: alv   = 2.5008e6      ! =lc latent heat for vaporisation in
                                           ! J/kg
! REAL, PARAMETER :: api   = 3.14159265358979323846 ! =pi
! REAL, PARAMETER :: cpd   = 1005.46       ! =cp specific heat of dry air at
                                           ! constant
! REAL, PARAMETER :: g     = 9.80665       ! =g gravity acceleration in m/s2
! REAL, PARAMETER :: amw   = 18.0154       ! =mmw molecular wght of water vapour
! REAL, PARAMETER :: amd   = 28.970        ! =m_air molecular weight of dry air
! The replacement molecular weights are already in kg/mol units
! REAL, PARAMETER :: tmelt = 273.15        ! =tm melting temperature of ice/snow !REMOVEME:
!---------------------------------------------------------------
REAL :: cthomi
REAL :: lc_sq


REAL :: no_ions_div_mm( glomap_variables_local%ncp )

INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
REAL(KIND=jprb)               :: zhook_handle

! local variables for kappa-kohler theory
REAL :: zkappa(kbdim,klev,nmodes)               ! hygroscopicity factor

! local variables for Barahona activation scheme
INTEGER :: modes_active

REAL :: sg ! critical supersaturation
REAL :: SG_BN2010(NSMX) ! critical supersaturation returned for BN2010 activation scheme
REAL :: dry_diameter(1)    ! dry diameter of aerosol particle for BN2010 activation scheme, (has to be a vector because of how it's passed into ccnspec)
INTEGER, PARAMETER :: mode_BN2010(NSMX) = 1 ! mode array for BN2010 activation scheme


REAL, PARAMETER :: sigw=0.0                                    ! stdev of updraft PDF for BN2010 scheme. Currently not used.
REAL :: nact(kbdim,klev)                        ! number of activated particles from activation scheme

CHARACTER(LEN=*), PARAMETER :: RoutineName='UKCA_BN2010'

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)


! Caution - pointers to TYPE glomap_variables_local%
!           have been included here to make the code easier to read
!           take care when making changes involving pointers
component   => glomap_variables_local%component
mm          => glomap_variables_local%mm
mode        => glomap_variables_local%mode
ncp         => glomap_variables_local%ncp
no_ions     => glomap_variables_local%no_ions
rhocomp     => glomap_variables_local%rhocomp
sigmag      => glomap_variables_local%sigmag
modesol     => glomap_variables_local%modesol

cthomi  = tm-35.0
lc_sq=lc**2

!--- 0) Initializations:

zmasssum(:,:,:)    = 0.0
za(:,:,:)          = 0.0
zb(:,:,:)          = 0.0
pcdncact(:,:)      = 0.0
pcdncactm(:,:,:)   = 0.0
zcdnc(:,:,:)       = 0.0
zcdncm             = 0.0
zkappa(:,:,:)      = 0.0
pa(:,:,:)          = 0.0
pb(:,:,:)          = 0.0
zsm(:,:,:)         = 0.0
hygros(:,:,:)      = 0.0
scritm(:,:,:)      = 0.0
kappam(:,:,:)      = 0.0
zcdnc_check(:,:,:) = 0.0
psmax(:,:)         = 0.0
psmax2(:,:)        = 0.0
zsm(:,:,:)         = 0.0
zsmax(:,:)         = 0.0
nact(:,:)          = 0.0
zrc_out(:,:,:)     = 0.0
zrc_av(:,:,:)      = 0.0

zeps=EPSILON(1.0)

!--- calculate ln(sigmag)
DO jmod=1, nmodes
  zsigmaln(jmod) = LOG(sigmag(jmod))
  zsigma(jmod) = sigmag(jmod)
END DO

!--- Calculate Kappa coeffs (Petters and Kreidenweiss, 2007)
CALL kappa(kbdim,klev,pxtm1,glomap_variables_local,zkappa)

!--- 1) Calculate properties for each aerosol mode:

!--- 1.1) Calculate the auxiliary parameters A & B of the Koehler equation:

DO jmod=1, nmodes
  IF (mode(jmod)) THEN

    !--- 1.1.0 Initializations:

    zsumtop(:,:) = 0.0
    zsumbot(:,:) = 0.0

    !--- 1.1.1) Calculate the mean hygroscopicity parameter B:

    !--- 1) Calculate weighted properties:
    !       (Abdul-Razzak & Ghan, 2000; see also Eqn. A2 of Ghan (2011;
    !       doi:10.1029/2011MS000074))
    ! N.B. Molar masses (mm) of components in UKCA already given in kg mol-1

    IF (l_fix_ukca_hygroscopicities_local) THEN
      !Here the hygroscopicity fix is switched on which applies a bug-fix and
      !updates to hygroscopicity values. The 'soluble mass fraction' (epsilon
      !in ARG2000 and Ghan, 2011) is not required since this stems from the case
      !of a two-component insoluble core surrounded by soluble material (see
      !the Pruppacher and Klett Microphysics of Clouds and Precipitation
      !textbook), whereas we have several (internally mixed) components here with
      !varying solubilities that are taken into account through the no_ions array.

      DO jcp=1,ncp
        no_ions_div_mm(jcp)=no_ions(jcp)/mm(jcp)
        IF (component(jmod,jcp)) THEN
          DO jk=1, klev
            DO jl=1, kbdim
              zsumtop(jl,jk)=zsumtop(jl,jk)+                                   &
                (pxtm1(jl,jk,jmod,jcp)*no_ions_div_mm(jcp))

              zsumbot(jl,jk)=zsumbot(jl,jk)+                                   &
                (pxtm1(jl,jk,jmod,jcp)/rhocomp(jcp))
            END DO        ! jl
          END DO           ! jk
        END IF              ! component
      END DO                 ! loop over cpts

    ELSE
      !Hygroscopicity fix is off.

      !--- Sum properties over all composition components for the calcuation
      ! of the 'soluble mass fraction' (zmassfrac; epsilon in ARG2000
      ! and Ghan, 2011). N.B., the use of zmassfrac represents a bug that is
      ! fixed by the l_fix_ukca_hygroscopicities temporary logical.
      DO jcp=1,ncp
        IF (component(jmod,jcp)) THEN
          DO jk=1, klev
            DO jl=1, kbdim
              zmasssum(jl,jk,jmod) = zmasssum(jl,jk,jmod)+pxtm1(jl,jk,jmod,jcp)
            END DO
          END DO
        END IF
      END DO

      DO jcp=1,ncp
        IF (component(jmod,jcp) .AND. NINT(no_ions(jcp)) > 0) THEN
          !Sum properties over only the soluble compounds (nion=0 for insoluble compounds)
          DO jk=1, klev
            DO jl=1, kbdim
              IF (zmasssum(jl,jk,jmod) > zeps) THEN

                zmassfrac = pxtm1(jl,jk,jmod,jcp) / zmasssum(jl,jk,jmod)

                zsumtop(jl,jk)=zsumtop(jl,jk)+                                 &
                  (pxtm1(jl,jk,jmod,jcp)*                                      &
                  no_ions(jcp)*zosm*                                           &
                  zmassfrac/mm(jcp))
                zsumbot(jl,jk)=zsumbot(jl,jk)+                                 &
                  (pxtm1(jl,jk,jmod,jcp)/                                      &
                  rhocomp(jcp))
              END IF
            END DO        ! jl
          END DO           ! jk
        END IF              ! no_ions>0 and component
      END DO                 ! loop over cpts

    END IF
    ! END IF for hygroscopicity fix

    DO jk=1, klev
      DO jl=1, kbdim
        IF (zsumbot(jl,jk)>zeps) THEN
          !--- 1.1.1) Hygroscopicity parameter B (Eq. 4):
          zb(jl,jk,jmod) = (mmw*zsumtop(jl,jk)) / (rho_water*zsumbot(jl,jk))

          !--- Kappa value for Kappa-Kohler, Petters and Kreidenweis 2007 (Eq. 7):
          kappam(jl,jk,jmod) = zkappa(jl,jk,jmod)

          !--- 1.1.2) Calculate the curvature parameter A:
          za(jl,jk,jmod) = (2.0*zsten*mmw) / (rho_water*rmol*ptm1(jl,jk))

        END IF         !zsumbot > 0
      END DO            !jl
    END DO               !jk
  END IF                  !mode
END DO                    !jmod=1, nmodes

! Assign Kohler a/b terms to variable for output as diagnostics
pa(:,:,:)=za(:,:,:)
pb(:,:,:)=zb(:,:,:)

! Switch to select whether use Standard Kohler or Kappa-Kohler hygroscopicity term
! in calculation of critical supersaturation (zsm)
IF (nkappa) THEN
  ! Assign kappa value to hygroscopicity variable
  hygros(:,:,:)=kappam(:,:,:)
ELSE
  ! Assign Kohler B term to hygroscopicity variable
  hygros(:,:,:)=zb(:,:,:)
END IF

!2) Calculate maximum supersaturation at each increment of vertical velocity pdf

!$OMP PARALLEL DEFAULT(NONE)                                                   &
!$OMP PRIVATE(jk, jl, jmod, jw, psmax2,                                        &
!$OMP         zalpha, zcdncm, zdif, zerf_ratio, zeta,                          &
!$OMP         zf, zg, zgamma, zgrowth, zk, zka, zpwdw, zxv, sg, AKA,           &
!$OMP         zrc, zsm, zsmax, zsum, zw, zwpwdw, zxi, SG_BN2010, dry_diameter) &
!$OMP SHARED(cp, cthomi, gg, kbdim, klev, lc_sq, mode, nwbins,                 &
!$OMP        modesol, papm1, pesw, pn, pcldflag, pqm1, prdry, Printstatus,     &
!$OMP        psmax, ptm1, pwarr, pwbin, pwpdf,                                 &
!$OMP        za, zb, zcdnc, zeps,                                              &
!$OMP        zndbot, zndbotm, zndtop, zndtopm,                                 &
!$OMP        zsigmaln, l_fix_ukca_hygroscopicities_local,                      &
!$OMP        nkappa, sigmag, nact,                                             &
!$OMP        modes_active, hygros, scritm, zsigma, zcdnc_check,          &
!$OMP        zrc_out, zrc_av)
!$OMP DO SCHEDULE(DYNAMIC)
DO jw=1, nwbins

  psmax2(:,:) = 0.0 ! initialise max supersat to zero at each loop over updraft jw

  ! added for the Barahona et al. (2010) activation scheme ----------------------

  ! Initialise critical supersaturation to zero
  zsm(:,:,:) = 0.0

  DO jk=1, klev
    DO jl=1, kbdim

      zw=pwarr(jl,jk,jw)

      modes_active = 0

      IF (zw > zeps         .AND.                                              &
        pcldflag(jl,jk)==1  .AND.                                              & !NOTE: only scheme if we have a cloudy level
        pqm1(jl,jk)>zeps    .AND.                                              &
        ptm1(jl,jk)>cthomi       ) THEN

        ! Mole fraction of water:
        ! zxv=pqm1(jl,jk)*(m_air/mmw) !TODO: unused, consider removing

        !--- Thermal conductivity zk (P&K, 13.18) [cal cm-1 s-1 K-1]:
        zka=(5.69+0.017*(ptm1(jl,jk)-tm))*1.0e-5

        ! Moist air, convert to [J m-1 s-1 K-1]:
        zk=zka*4.186*1.0e2

        DO jmod=1, nmodes
          IF (mode(jmod)) THEN

            IF (pn(jl,jk,jmod)   >zeps     .AND.                               &
              prdry(jl,jk,jmod)  >1.0e-9   .AND.                               &
              za(jl,jk,jmod)     >zeps     .AND.                               &
              hygros(jl,jk,jmod) >zeps    ) THEN

              ! taken from za/zb IF further up to prevent crashing for previous error: ORISM1
              ! zsumbot(jl,jk)>zeps       ) THEN

              ! Calculate critical supersaturation according to the
              ! logical nkappa (standard Kohler theory or Kappa-Kohler theory)
              ! Note: ccnspec only concerns the calculation of the critical supersaturation for either activation scheme.
              ! and some thermodynamic constants required for the Barahona et al., 2010 activation scheme.
              ! CALL ccnspec(pn(jl,jk,jmod),                  &
              !               prdry(jl,jk,jmod),zsigma(jmod), &
              !               ptm1(jl,jk),                    &
              !               papm1(jl,jk),                   &
              !               nmodes,                         &
              !               zsm(jl,jk,jmod),                &
              !               za(jl,jk,jmod),                 &
              !               hygros(jl,jk,jmod),             &
              !               jmod,pesw(jl,jk),               &
              !               zk,                             &
              !               nkappa) !NOTE: this is the old way of calling
              !TODO: switch to new way of calling once BN2010 compiles properly
              dry_diameter=2.0*prdry(jl,jk,jmod) ! convert radius to diameter for ccnspec subroutine !TODO: removeme?
              ! CALL ccnspec( &
              !   TPI==pn(jl,jk,jmod),         & ! Total particle number concentration
              !   DPGI=dry_diameter,          & ! Dry particle diameter
              !   SIGI=zsigma(jmod),          & ! Geometric standard deviation
              !   AMFSI=? ! Soluble mass fraction
              !   VHFI=?  ! Van't Hoff factor for soluble frac.(ions molec-1)
              !   AMSI=? ! Molar mass of Soluble fraction (kg mol-1)
              !   DENSI=? ! Density of Soluble fraction (kg m-3)
              !   DENII=? ! Density of Insoluble fraction (kg m-3)
              !   TPARC=ptm1(jl,jk),          & ! Temperature
              !   PPARC=papm1(jl,jk),         & ! Pressure
              !   NMODES=nmodes
              ! )
              ! !TODO: SG_BN2010 should be output by ccnspec but it isn't currently...
              SG_BN2010(:)=0.0
              ! TODO: unfinished, not sure what to do with AMFSI, VHFI, AMSI, DENSI, DENII
              ! sg (critical supersaturation) is calculated in the CCNSPEC subroutine
              ! however, we want the option to overwrite this is nkappa is false, so do that here:
              IF (nkappa) THEN
                sg = SG_BN2010(1)
              ELSE
                ! Calculate Scrit based on standard Abdul-Razzak Ghan scheme (original). eq(9)
                sg = 2.0/SQRT(hygros(jl,jk,jmod)) * (za(jl,jk,jmod)/(3.0*prdry(jl,jk,jmod)))**1.5  ! Sc of Rp
              END IF
              zsm(jl,jk,jmod) = sg ! push sg value into zsm

              AKA = zk ! overwrite zk in BN2010 module with thermal conductivity for activation scheme !TODO: do I really want to be doing this: CHECK!!!

              modes_active = modes_active +1
            END IF
          END IF !mode
        END DO !jmod

        IF (modes_active > 0) THEN

          CALL PDFACTIV(WPARC=pwarr(jl,jk,jw),  & ! updraft velocity
                        SIGW=sigw,              & ! standard deviation of updrafts (set to zero for this configuration)
                        TPARC=ptm1(jl,jk),      & ! temperature
                        PPARC=papm1(jl,jk),     & ! pressure
                        NACT=nact(jl,jk),       & ! number of activated particles
                        SMAX=zsmax(jl,jk)       & ! maximum supersaturation
                        )

        ELSE
          zsmax(jl,jk)=0.0
        END IF
      ELSE
        zsmax(jl,jk)=0.0
      END IF

      !Assigning zsmax to new variable to save out as diagnostic
      psmax2(jl,jk)=zsmax(jl,jk)

    END DO ! jl
  END DO ! jk

  ! Convert critical supersaturation to % and assign to variable to output as diagnostic
  scritm(:,:,:)=100.0*(zsm(:,:,:))

  !--------------------------------------------------

  ! --- 3) Calculate activation:

  ! ---3.1) Calculate the critical radius (12):

  zndtopm(:,:,:,jw)= 0.0
  zndbotm(:,:,:,jw)= 0.0
  zndtop(:,:,jw)   = 0.0
  zndbot(:,:,jw)   = 0.0

  DO jk=1, klev
    DO jl=1, kbdim
      ! Calculate p(w)*dw
      zpwdw=pwpdf(jl,jk,jw)*pwbin(jl,jk,jw)
      ! Calculate w*p(w)*dw
      zwpwdw= pwarr(jl,jk,jw)*zpwdw
      IF (zwpwdw < zeps .AND. Printstatus == prstatus_diag) THEN
        WRITE(umMessage,'(A,I0,A,I0,A,F0.5)')                                  &
          'RW: zwpwdw(',jl,',',jk,')= ',  zwpwdw
        CALL umPrint(umMessage,src='ukca_BN2010')
        WRITE(umMessage,'(A,I0,A,I0,A,I0,A,F0.5)')                             &
          'RW: pwpdf(',jl,',',jk,',',jw,')=  ', pwpdf(jl,jk,jw)
        CALL umPrint(umMessage,src='ukca_BN2010')
        WRITE(umMessage,'(A,I0,A,I0,A,I0,A,F0.5)')                             &
          'RW: pwbin(',jl,',',jk,',',jw,')=  ', pwbin(jl,jk,jw)
        CALL umPrint(umMessage,src='ukca_BN2010')
        WRITE(umMessage,'(A,I0,A,I0,A,I0,A,F0.5)')                             &
          'RW: pwarr(',jl,',',jk,',',jw,')=  ', pwarr(jl,jk,jw)
        CALL umPrint(umMessage,src='ukca_BN2010')
      END IF
      DO jmod=1, nmodes
        IF (mode(jmod) .AND. (modesol(jmod) == 1 .OR. .NOT.                    &
          l_fix_ukca_hygroscopicities_local)) THEN
          IF (psmax2(jl,jk)          >zeps  .AND.                              &
            zsm(jl,jk,jmod)       >zeps  .AND.                                 &
            pn(jl,jk,jmod)        >zeps  .AND.                                 &
            prdry(jl,jk,jmod)     >1.0e-9  ) THEN

            ! Abdul-Razzak et al.
            zrc = prdry(jl,jk,jmod)*(zsm(jl,jk,jmod) /                         &
                  psmax2(jl,jk))**(2.0/3.0)

            !Storing zrc for an updraft bin loop
            zrc_out(jl,jk,jmod) = zrc

            !--- 3.2) Calculate the total number of activated droplets
            !         larger than the critical radii for each mode
            zerf_ratio=LOG(zrc/prdry(jl,jk,jmod))/SQRT(2.0)/zsigmaln(jmod)

            !--------------------------

            ! BN2010 already calculate # activated particles so just use that
            zcdnc(jl,jk,jw) = nact(jl,jk)

            !Temporary check
            zcdnc_check(jl,jk,jw)=zcdnc(jl,jk,jw)+ 0.5*pn(jl,jk,jmod)*         &
                    (1.0-umErf(zerf_ratio))

            IF ( ((jw == 1) .AND. (jl == 1) .AND. (jk == 12)) .OR. ((jw == 1) .AND. (jl == kbdim) .AND. (jk == 12)) &
                .OR. ((jw == 1) .AND. (jl == 30) .AND. (jk == 12))  ) THEN
              WRITE(umMessage,'(A,I6,A,I6,A,I6,A,E12.7)') 'After Pdfactiv zcdnc(',jl,',',jk,',',jw,'): ', zcdnc(jl,jk,jw)
              CALL umPrint(umMessage,src='ukca_BN2010')
              WRITE(umMessage,'(A,I6,A,I6,A,I6,A,E12.7)') 'After Pdfactiv zcdnc_check(',jl,',',jk,',',jw,'): ', zcdnc_check(jl,jk,jw)
              CALL umPrint(umMessage,src='ukca_BN2010')
            END IF

            !--------------------------
            ! separate out by mode
            zcdncm = 0.5*pn(jl,jk,jmod)*(1-umErf(zerf_ratio))
            !! Calculate the expected value of CDNC
            !! for each mode over the whole pdf of w
            !!pcdncactm(jl,jk,jmod)=pcdncactm(jl,jk,jmod)+    &
            !!     zcdncm*pwpdf(jl,jk,jw)*pwbin(jl,jk,jw)
            ! Calculate top integral for
            ! expected value of CDNC for each mode
            ! over the whole pdf of w, weighted by w:
            zndtopm(jl,jk,jmod,jw) = zcdncm*zpwdw
          END IF
          ! Calculate bottom integral for
          ! expected value of CDNC for each mode
          ! over the whole pdf of w, weighted by w:
          zndbotm(jl,jk,jmod,jw) = zpwdw
        END IF !mode
      END DO ! jmod

      !! Calculate the expected value of CDNC
      !! over the pdf of w
      !!pcdncact(jl,jk)=pcdncact(jl,jk) + &
      !!     zcdnc(jl,jk,jw)*pwpdf(jl,jk,jw)*pwbin(jl,jk,jw)
      ! Calculate top and bottom integrals for expected value of CDNC
      ! over the pdf of w, weighted by w:
      zndtop(jl,jk,jw) = zcdnc(jl,jk,jw)*zpwdw
      zndbot(jl,jk,jw) = zpwdw

      !output the pdf weighted mean of the critical radius
      zrc_av(jl,jk,:) = zrc_av(jl,jk,:)+zrc_out(jl,jk,:)*pwpdf(jl,jk,jw)*(1.0/sum(pwpdf(jl,jk,:)))

      !output the pdf weighted mean of the max supersaturation
      psmax(jl,jk) = psmax(jl,jk)+psmax2(jl,jk)*pwpdf(jl,jk,jw)*(1.0/SUM(pwpdf(jl,jk,:)))
    END DO ! jl
  END DO ! jk
  !NOTE: doing a bit of testing here to see if the psmax insert on line 789 changes results against control. To discuss with Andy Jones about this change.
  ! The INTENT(OUT) array psmax needs to be from last jw
  ! IF (jw == nwbins) THEN
  ! psmax(:,:) = psmax2(:,:)
  ! END IF !removed, due to calculation of psmax above, weighted mean of max supersaturation

END DO !jw
!$OMP END DO
!$OMP END PARALLEL

! For the output arrays from the DO loop above, sum over all nwbins
! and store summation in (...,1) of each array. The order of summation
! alters results, and so this cannot be done within the OpenMP DO loop
! above.
!$OMP PARALLEL DEFAULT(NONE)                                                   &
!$OMP PRIVATE(jmod, jk, jl, jw)                                                &
!$OMP SHARED(kbdim, klev, nwbins, mode, modesol,                               &
!$OMP        l_fix_ukca_hygroscopicities_local,                                &
!$OMP        zndbot, zndbotm, zndtop, zndtopm)
DO jw=2,nwbins
  DO jmod=1, nmodes
    IF ((mode(jmod) .AND. modesol(jmod) == 1) .OR. .NOT.                       &
        l_fix_ukca_hygroscopicities_local) THEN
!$OMP DO SCHEDULE(STATIC)
      DO jk=1, klev
        DO jl=1, kbdim
          zndtopm(jl,jk,jmod,1) = zndtopm(jl,jk,jmod,1) + zndtopm(jl,jk,jmod,jw)
          zndbotm(jl,jk,jmod,1) = zndbotm(jl,jk,jmod,1) + zndbotm(jl,jk,jmod,jw)
        END DO
      END DO
!$OMP END DO NOWAIT
    END IF
  END DO
!$OMP DO SCHEDULE(STATIC)
  DO jk=1, klev
    DO jl=1, kbdim
      zndtop(jl,jk,1)  = zndtop(jl,jk,1)  + zndtop(jl,jk,jw)
      zndbot(jl,jk,1)  = zndbot(jl,jk,1)  + zndbot(jl,jk,jw)
    END DO
  END DO
!$OMP END DO NOWAIT
END DO
!$OMP END PARALLEL

! Calculate the normalised expected value of CDNC for each mode weighted by w
DO jk=1, klev
  DO jl=1, kbdim
    DO jmod=1, nmodes
      IF (mode(jmod) .AND. (modesol(jmod) == 1 .OR. .NOT.                      &
        l_fix_ukca_hygroscopicities_local)) THEN
        IF (zndbotm(jl,jk,jmod,1) < zeps) THEN
          ! Initialise to zero and print warning
          IF (PrintStatus == Prstatus_diag) THEN
            WRITE(umMessage,'(A)') 'ARG_Activate: zndbotm < zeps'
            CALL umPrint(umMessage,src='ukca_BN2010')
            WRITE(umMessage,'(A,3I4,E15.6)') 'jl,jk,jmod,zndbotm= ',           &
              jl, jk, jmod, zndbotm(jl,jk,jmod,1)
            CALL umPrint(umMessage,src='ukca_BN2010')
          END IF
          pcdncactm(jl,jk,jmod) = 0.0
        ELSE
          pcdncactm(jl,jk,jmod) = zndtopm(jl,jk,jmod,1)/                       &
                                  zndbotm(jl,jk,jmod,1)
        END IF
      END IF !mode
    END DO ! jmod
    ! Calculate the normalised expected value of total CDNC weighted by w
    IF (zndbot(jl,jk,1) > zeps) THEN
      pcdncact(jl,jk)= zndtop(jl,jk,1)/zndbot(jl,jk,1)
    ELSE
      IF (PrintStatus == Prstatus_diag) THEN
        WRITE(umMessage,'(A11,I4,A1,I3,A5,E15.6)')                             &
          'RW: zndbot(',jl,',',jk,',1)= ', zndbot(jl,jk,1)
        CALL umPrint(umMessage,src='ukca_BN2010')
      END IF
    END IF
  END DO ! jl
END DO ! jk

! Calculate the normalised expected value of total CDNC
! weighted by w
! pcdncact(:,:)= zndtop(:,:,1)/zndbot(:,:,1)

! Now calculate the characteristic updraught velocity:
! i.e. find w* for which E(N_d(w))=N_d(w*)
DO jk=1, klev
  DO jl=1, kbdim
    CALL activclosest(zcdnc(jl,jk, :), nwbins, pcdncact(jl,jk), zcls, zclsloc)
    pwchar(jl,jk) = pwarr(jl,jk,zclsloc)
  END DO ! jl
END DO ! jk

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)

RETURN
END SUBROUTINE ukca_BN2010

END MODULE ukca_BN2010_mod

