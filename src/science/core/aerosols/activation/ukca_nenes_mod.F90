! *****************************COPYRIGHT*******************************
!
! In progress
!
! *****************************COPYRIGHT*******************************
!
!  Description:
!
!  UKCA is a community model supported by The Met Office and
!  NCAS, with components initially provided by The University of
!  Cambridge, University of Leeds and The Met Office. See
!  www.ukca.ac.uk
!
!  Current Code Owner:       Daniel Partridge: Modified Nenes param. to
!                            work in current UKCA framework. Based on
!                            DPs 1D box model of Nenes Param.
!  Code Description:
!    Language:  FORTRAN 90 (formatted)
!
! ######################################################################
!
!  Module containing subroutines
!
!  Author: Daniel Partridge, Oxford, 2012
!          Daniel Partridge, University of Exeter, 2020
!  -------
!
!  Question: add more detailed description
!  Purpose: Contains subroutines for Nenes droplet activation parameterisation
!  --------
!
!
!  Externals:
!  ----------
!
!
!  References:
!  -----------
!
!
!*** -------------------------------------------------------------***!
MODULE ukca_nenes_mod

USE ukca_mode_setup,    ONLY: nmodes
USE umPrintMgr,         ONLY: umMessage, umPrint, PrintStatus, PrStatus_Diag
USE yomhook,            ONLY: lhook, dr_hook
USE parkind1,           ONLY: jprb, jpim
USE ukca_um_legacy_mod, ONLY: rgas => rmol, &  ! gas constant
                              pi,           &  ! pi
                              grav => g        ! acc due to gravity


IMPLICIT NONE

PUBLIC ccnspec
PUBLIC pdfactiv
PUBLIC ukca_nenes

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName = 'UKCA_NENES_MOD'

! ** Mode Information
! Note currently these parameters are set to dummy value as not required in
! currently formulation of CCNSPEC subroutine within ukca_nenes_mod.F90.
! If one wishes to use these variables in CCNSPEC subroutine they will need
! setting to appropriate values per mode.
! end of local variables for Barahona activation scheme
INTEGER, PARAMETER :: mode(nmodes) = 1
!currently things are not set up for anything other than MODE(nmodes)=1,

PRIVATE


! PHYSICAL CONSTANTS
! REAL, PARAMETER :: grav = 9.80665     ! g constant
! (replaced with import frm ukca_um_legacy_mod)
! REAL, PARAMETER :: rgas = 8.314409    ! Universal gas constant
! (replaced with import frm ukca_um_legacy_mod)
! REAL, PARAMETER :: pi = 3.14159265358979323846  ! pi
! (replaced with import frm ukca_um_legacy_mod)
REAL, PARAMETER :: ama = 28.97e-3       ! Air molecular weight
REAL, PARAMETER :: sq2pi = SQRT(2*pi)   ! approx 2.5066282746
REAL, PARAMETER :: Dw = 2.75e-10        ! Water Molecule Diameter
REAL, PARAMETER :: surt  = 7.5e-02      ! Surface Tension for water (J m-2)
REAL, PARAMETER :: dhv   = 2.5008e6     ! Water enthalpy of vaporization
REAL, PARAMETER :: denw  = 1.0e3        ! Water density
REAL, PARAMETER :: cpair = 1.00546e3    ! Air Cp
REAL, PARAMETER :: amw   = 18.0154e-3   ! Water molecular weight

! NUMERICAL CONSTANTS
INTEGER, PARAMETER  :: NpGauss=10
INTEGER, PARAMETER  :: maxit = 100          ! Max iterations for solution
REAL, PARAMETER :: eps = 1e-6           ! Convergence criterion
REAL, PARAMETER :: zero = 0.0
REAL, PARAMETER :: great = 1.0e30

! Data for Exponent Calculation
! for C1
REAL, PARAMETER :: d11 = -0.1907
REAL, PARAMETER :: d12 = -1.6929
REAL, PARAMETER :: d13 = 1.4963
REAL, PARAMETER :: d14 = -0.5644
REAL, PARAMETER :: d15 = 0.0711
! for C2
REAL, PARAMETER :: d21 = -3.9310
REAL, PARAMETER :: d22 = 7.0906
REAL, PARAMETER :: d23 = -5.3436
REAL, PARAMETER :: d24 = 1.8025
REAL, PARAMETER :: d25 = -0.2131
! for C3
REAL, PARAMETER :: d31 = 8.4825
REAL, PARAMETER :: d32 = -14.9297
REAL, PARAMETER :: d33 = 11.4552
REAL, PARAMETER :: d34 = -3.9115
REAL, PARAMETER :: d35 = 0.4647
! for C4
REAL, PARAMETER :: d41 = -5.1774
REAL, PARAMETER :: d42 = 8.8725
REAL, PARAMETER :: d43 = -6.8527
REAL, PARAMETER :: d44 = 2.3514
REAL, PARAMETER :: d45 = -0.2799

REAL, PARAMETER :: accom  = 1.0 ! Accommodation coefficient (common for all CCN)
! DATA FOR FHH Parameters
REAL, PARAMETER :: a = 2.25   ! Afhh parameter
                              ! (predefined from dust CCN activity experiments)
REAL, PARAMETER :: a2 = a**2  ! Afhh
REAL, PARAMETER :: a3 = a**3  ! Afhh
REAL, PARAMETER :: a4 = a**4  ! Afhh
REAL, PARAMETER :: b = 1.20   ! Afhh parameter
                              ! (predefined from dust CCN activity experiments)
REAL, PARAMETER :: b2 = b**2  !
REAL, PARAMETER :: b3 = b**3  !

! DETERMINATION OF EXPONENT (taken out of sintegral for speed)
REAL, PARAMETER :: c1 = d11 + d12/a + d13/a2 + d14/a3 + d15/a4
REAL, PARAMETER :: c2 = d21 + d22/a + d23/a2 + d24/a3 + d25/a4
REAL, PARAMETER :: c3 = d31 + d32/a + d33/a2 + d34/a3 + d35/a4
REAL, PARAMETER :: c4 = d41 + d42/a + d43/a2 + d44/a3 + d45/a4

REAL, PARAMETER :: sqtwo = SQRT(2.0)
REAL, PARAMETER :: sqtwo2 = 2.0*SQRT(2.0)
REAL, PARAMETER :: sqtwo3 = 3.0*SQRT(2.0)
REAL, PARAMETER :: sixteen9 = 16.0/9.0
REAL, PARAMETER :: sqthree = SQRT(3.0)

REAL, PARAMETER :: akk(nmodes) = 1.0    ! aerosol hygroscopicity (k parameter)
REAL, PARAMETER :: ei(nmodes)  = 1.0    ! aerosol soluble mass fraction

!/CCNSPC/
! REAL, SAVE :: DPG(nmodes)
REAL, SAVE :: sig(nmodes), ams(nmodes), dens(nmodes),                          &
              deni(nmodes), Dpc(nmodes), AKK_b(nmodes)

!/ACTVPR/
!ORIGINAL
REAL, SAVE :: akoh, ssplt, alfa, bet1

!/THERMO/
REAL, SAVE :: aka, psat, dair, xfhh

!/PARDBG/
REAL, SAVE :: wpdbg(NpGauss), pddbg(NpGauss), xnadbg(NpGauss), smdbg(NpGauss)

INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
REAL(KIND=jprb)               :: zhook_handle

CONTAINS



SUBROUTINE ukca_nenes(kbdim,   klev,                                           &
                                 glomap_variables_local,                       &
                                 pesw,                                         &
                                 pn,      pxtm1,                               &
                                 ptm1,    papm1,                               &
                                 pqm1,    prdry,                               &
                                 nwbins,  pwarr,                               &
                                 pwpdf,   pwbin,                               &
                                 l_fix_ukca_hygroscopicities_local,            &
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
USE ukca_um_legacy_mod,    ONLY: rmol,     &  ! gas constant
                                 zerodegc, &  ! in K
                                 pi,                                           &
                                 gg => g,  &  ! Acceleration due to gravity
                                 cp   ! Specific heat at const p J/(kg.K)
USE ukca_constants,        ONLY: mmw,      &  ! H2O molecular weight kg/mol
                                 m_air,    &  ! Dry air  ------ " ---------
                                 zsten,    &  ! surface tension of H2O [J m-2]
                                 zosm         ! Osmotic coefficient
USE water_constants_mod,   ONLY: tm,        & ! t melt 273.15 K
                                 rho_water, & ! density H2O kg/m^3
                                 lc           ! latent heat of condensation J/kg
USE umPrintMgr,            ONLY: umMessage, umPrint, PrintStatus, PrStatus_Diag
USE yomhook,               ONLY: lhook, dr_hook
USE parkind1,              ONLY: jprb, jpim
USE umErf_mod,             ONLY: umErf

! Added for the kappa caculations
USE ukca_kappa_mod,        ONLY: kappa

! Added for Nenes activation scheme and the calculation of critical
! supersaturation (Petters and Kreidenweis, 2007) if nkappa set to true.

IMPLICIT NONE

!--- Arguments:

INTEGER, INTENT(IN) :: kbdim                    !
INTEGER, INTENT(IN) :: klev                     !
TYPE(glomap_variables_type), TARGET, INTENT(IN) :: glomap_variables_local
INTEGER, INTENT(IN) :: nwbins                   !
LOGICAL, INTENT(IN) :: nkappa           ! Switch for turning on kappa-kohler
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
REAL :: zcdnc_check(kbdim,klev,nwbins)  ! TEMP CHECK VARIABLE CDNC calculated
                                        ! at each increment of w
REAL :: zcdncm                      ! CDNC calculated at each increment of w
                                    ! by mode
REAL :: psmax2(kbdim,klev)          ! max supersaturation [fraction]
REAL :: zndtopm(kbdim,klev,nmodes,nwbins) ! top line integral for calc
                                          ! pcdncactm
REAL :: zndbotm(kbdim,klev,nmodes,nwbins) ! bottom line integral for calc
                                          ! pcdncactm
REAL :: zndtop(kbdim,klev,nwbins)   ! top line integral for calc pcdncact
REAL :: zndbot(kbdim,klev,nwbins)   ! bottom line integral for calc pcdncact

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
! REAL, PARAMETER :: tmelt = 273.15        ! =tm melting temperature of ice/snow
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


REAL :: sigw ! stdev of updraft PDF for Nenes scheme. Currently unused.
REAL :: nact(kbdim,klev) ! number of activated particles from activation scheme

CHARACTER(LEN=*), PARAMETER :: RoutineName='UKCA_NENES'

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
      ! Here the hygroscopicity fix is switched on which applies a bug-fix and
      ! updates to hygroscopicity values. The 'soluble mass fraction' (epsilon
      ! in ARG2000 and Ghan, 2011) is not required since this stems from the
      ! case of a two-component insoluble core surrounded by soluble material
      ! (see the Pruppacher and Klett Microphysics of Clouds and Precipitation
      ! textbook), whereas we have several (internally mixed) components here
      ! with varying solubilities that are taken into account through the
      ! no_ions array.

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
          !Sum properties over only the soluble compounds
          ! (nion=0 for insoluble compounds)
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

          !--- Kappa value for Kappa-Kohler, Petters and Kreidenweis 2007 (Eq.7)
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

! Switch to select Standard Kohler or Kappa-Kohler hygroscopicity term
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
!$OMP         zf, zg, zgamma, zgrowth, zk, zka, zpwdw, zxv,                    &
!$OMP         zrc, zsm, zsmax, zsum, zw, zwpwdw, zxi)                          &
!$OMP SHARED(cp, cthomi, gg, kbdim, klev, lc_sq, mode, nwbins,                 &
!$OMP        modesol, papm1, pesw, pn, pqm1, prdry, Printstatus,               &
!$OMP        psmax, ptm1, pwarr, pwbin, pwpdf,                                 &
!$OMP        za, zb, zcdnc, zeps,                                              &
!$OMP        zndbot, zndbotm, zndtop, zndtopm,                                 &
!$OMP        zsigmaln, l_fix_ukca_hygroscopicities_local,                      &
!$OMP        nkappa, sigmag, nact,                                             &
!$OMP        sigw, modes_active, hygros, scritm, zsigma, zcdnc_check)


!$OMP DO SCHEDULE(DYNAMIC)
DO jw=1, nwbins

  ! initialise max supersat to zero at each loop over updraft jw
  psmax2(:,:) = 0.0

  ! added for the Barahona et al. (2010) activation scheme --------------------

  ! Initialise critical supersaturation to zero
  zsm(:,:,:) = 0.0

  DO jk=1, klev
    DO jl=1, kbdim

      zw=pwarr(jl,jk,jw)

      modes_active = 0

      IF (zw > zeps         .AND.                                              &
        pqm1(jl,jk)>zeps   .AND.                                               &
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

              ! taken from za/zb IF further up to prevent crashing for previous
              ! error: ORISM1
              ! zsumbot(jl,jk)>zeps       ) THEN

              ! Calculate critical supersaturation according to the
              ! logical nkappa (standard Kohler theory or Kappa-Kohler theory)
              ! Note: ccnspec only concerns the calculation of the critical
              ! supersaturation for either activation scheme and some
              ! thermodynamic constants required for the
              ! Barahona et al., 2010 activation scheme.
              CALL ccnspec(pn(jl,jk,jmod),prdry(jl,jk,jmod),zsigma(jmod),      &
                            ptm1(jl,jk),papm1(jl,jk),nmodes,                   &
                            zsm(jl,jk,jmod),za(jl,jk,jmod),                    &
                            hygros(jl,jk,jmod),jmod,pesw(jl,jk),zk,nkappa)

              modes_active = modes_active +1
            END IF
          END IF !mode
        END DO !jmod

        IF (modes_active > 0) THEN

          CALL pdfactiv (pwarr(jl,jk,jw), pn(jl,jk,:), zsm(jl,jk,:),           &
                          ptm1(jl,jk), papm1(jl,jk), nact(jl,jk),              &
                          zsmax(jl,jk), zsigma(:)) ! Calculate Ndrop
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

  ! Convert critical supersaturation to % and assign to variable to output as
  ! diagnostic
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
        CALL umPrint(umMessage,src='ukca_nenes')
        WRITE(umMessage,'(A,I0,A,I0,A,I0,A,F0.5)')                             &
          'RW: pwpdf(',jl,',',jk,',',jw,')=  ', pwpdf(jl,jk,jw)
        CALL umPrint(umMessage,src='ukca_nenes')
        WRITE(umMessage,'(A,I0,A,I0,A,I0,A,F0.5)')                             &
          'RW: pwbin(',jl,',',jk,',',jw,')=  ', pwbin(jl,jk,jw)
        CALL umPrint(umMessage,src='ukca_nenes')
        WRITE(umMessage,'(A,I0,A,I0,A,I0,A,F0.5)')                             &
          'RW: pwarr(',jl,',',jk,',',jw,')=  ', pwarr(jl,jk,jw)
        CALL umPrint(umMessage,src='ukca_nenes')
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

            !--- 3.2) Calculate the total number of activated droplets
            !         larger than the critical radii for each mode
            zerf_ratio=LOG(zrc/prdry(jl,jk,jmod))/SQRT(2.0)/zsigmaln(jmod)

            !--------------------------

            ! Nenes already calculate # activated particles so just use that
            zcdnc(jl,jk,jw) = nact(jl,jk)

            !Temporary check
            zcdnc_check(jl,jk,jw)=zcdnc(jl,jk,jw)+ 0.5*pn(jl,jk,jmod)*         &
                    (1.0-umErf(zerf_ratio))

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
      ! Calculate top and bottom integrals for
      ! expected value of CDNC
      ! over the pdf of w, weighted by w:
      zndtop(jl,jk,jw) = zcdnc(jl,jk,jw)*zpwdw
      zndbot(jl,jk,jw) = zpwdw
      !output the pdf weighted mean of the max supersaturation
      psmax(jl,jk) = psmax(jl,jk) + psmax2(jl,jk)*pwpdf(jl,jk,jw)*             &
                      (1.0/SUM(pwpdf(jl,jk,:)))
    END DO ! jl
  END DO ! jk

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
            CALL umPrint(umMessage,src='ukca_nenes')
            WRITE(umMessage,'(A,3I4,E15.6)') 'jl,jk,jmod,zndbotm= ',           &
              jl, jk, jmod, zndbotm(jl,jk,jmod,1)
            CALL umPrint(umMessage,src='ukca_nenes')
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
        CALL umPrint(umMessage,src='ukca_nenes')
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
END SUBROUTINE ukca_nenes




!=======================================================================
!
! *** SUBROUTINE CCNSPEC
! *** THIS SUBROUTINE CALCULATES THE CCN SPECTRUM OF THE AEROSOL USING
!     THE APPROPRIATE FORM OF KOHLER THEORY
!
! *** ORIGINALLY WRITTEN BY ATHANASIOS NENES FOR ONLY KOHLER PARTICLES
! *** MODIFIED BY PRASHANT KUMAR AND ATHANSIOS NENES TO INCLUDE
! *** ACTIVATION BY FHH PARTICLES

! *** Modified by Daniel Partridge to work within UKCA
!=======================================================================
SUBROUTINE ccnspec(tpi,rpgi,sigi,tparc,pparc,nmodes,sg,za,hygros,jmod,psat_in, &
  zk_IN,nkappa)
REAL, INTENT(IN) :: tpi
REAL, INTENT(IN) :: rpgi
REAL, INTENT(IN) :: sigi
REAL, INTENT(IN) :: tparc
REAL, INTENT(IN) :: pparc
INTEGER, INTENT(IN) :: nmodes
REAL, INTENT(OUT) :: sg
REAL, INTENT(IN) :: za
REAL, INTENT(IN) :: hygros
INTEGER, INTENT(IN) :: jmod   ! mode number
REAL, INTENT(IN) :: psat_in
REAL, INTENT(IN) :: zk_IN
LOGICAL, INTENT(IN) :: nkappa

! local variables
REAL :: Dpcm, dpg, sig, tp
REAL :: par1, par2
! REAL :: Dpc

CHARACTER(LEN=*), PARAMETER :: RoutineName='CCNSPEC'

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

dpg = 2.0*rpgi
sig = sigi
tp  = tpi

! Calculate thermophysical properties
dair = pparc*ama/rgas/tparc            ! Air density
psat = psat_in
aka = zk_IN

! *** Calculate critical properties
akoh = 4.0*amw*surt/rgas/tparc/denw   ! Curvature param (diameter convention)

! (want to use za/zb
par1 = 4.0/27.0/hygros/(dpg)**3 !VAK KK
par2 = SQRT(par1*akoh**3)
!Using za (radius convention), gives same result as:
!PAR2 = SQRT(PAR1*(2*za)**3)

IF (nkappa) THEN
  ! Calculate Scrit based on Petters and Kreidenweis, 2007 eq(10)
  sg = EXP(par2) - 1.0         ! Sc of Dp (obtained following the diameter convention)
ELSE
  ! Calculate Scrit based on standard Abdul-Razzak Ghan scheme (original). eq(9)
  sg = 2.0/SQRT(hygros) * (za/(3.0*rpgi))**1.5  ! Sc of Rp
END IF

!         CALL DpcFHH_2(DPG,TPARC,AKK,ei,A,B,Dpcm)
!         Dpc = Dpcm

RETURN
END SUBROUTINE ccnspec
!=======================================================================


!=======================================================================
!
! *** SUBROUTINE PDFACTIV
! *** THIS SUBROUTINE CALCULATES THE CCN ACTIVATION FRACTION ACCORDING
!     TO THE Nenes and Seinfeld (2003) PARAMETERIZATION, WITH
!     MODIFICATION FOR NON-CONTUNUUM EFFECTS AS PROPOSED BY Fountoukis
!     and Nenes (2004). THIS ROUTINE CALCULATES FOR A PDF OF
!     UPDRAFT VELOCITIES.
!
! *** WRITTEN BY ATHANASIOS NENES
!
! *** Modified by Daniel Partridge to work within UKCA
!=======================================================================
SUBROUTINE pdfactiv (wparc,tp,sg,tparc,pparc,nact,smax,sig)
REAL, INTENT(IN) :: wparc
REAL, INTENT(IN) :: tp(nmodes)
REAL, INTENT(IN) :: sg(nmodes)
REAL, INTENT(IN) :: tparc
REAL, INTENT(IN) :: pparc
REAL, INTENT(OUT) :: nact
REAL, INTENT(OUT) :: smax
REAL, INTENT(IN) :: sig(nmodes)

REAL :: tpart
REAL :: nacti
REAL :: pdf
INTEGER :: isec

REAL :: dpnmx

CHARACTER(LEN=*), PARAMETER :: RoutineName='PDFACTIV'

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

! Case where updraft is very small
IF (wparc <= 1.0e-6) THEN
  smax  = 0.0
  nact  = 0.0
  isec  = 1
  dpnmx = great
  RETURN
END IF

! Single updraft case (We always have a single updraft case here)
CALL activate (tparc,pparc,wparc,tp,sg,nact,smax,sig)
wpdbg(1)  = WParc    ! Save debug info
pddbg(1)  = 1.0
xnadbg(1) = nact
smdbg(1)  = smax

RETURN

END SUBROUTINE pdfactiv
!=======================================================================


!=======================================================================
!
! *** SUBROUTINE ACTIVATE
! *** THIS SUBROUTINE CALCULATES THE CCN ACTIVATION FRACTION ACCORDING
!     TO THE Nenes and Seinfeld (2003) PARAMETERIZATION, WITH
!     MODIFICATION FOR NON-CONTUNUUM EFFECTS AS PROPOSED BY Fountoukis
!     and Nenes (in preparation).
!
! *** WRITTEN BY ATHANASIOS NENES FOR KOHLER PARTICLES
! *** MODIFIED BY PRASHANT KUMAR AND ATHANASIOS NENES TO INCLUDE FHH
!     PARTICLES
!
! *** Modified by Daniel Partridge to work within UKCA
!=======================================================================
SUBROUTINE activate (tparc,pparc,wparc,tp,sg,ndrpl,smax,sig)
REAL, INTENT(IN) :: tparc
REAL, INTENT(IN) :: pparc
REAL, INTENT(IN) :: wparc
REAL, INTENT(IN) :: tp(nmodes)
REAL, INTENT(IN) :: sg(nmodes)
REAL, INTENT(OUT) :: ndrpl
REAL, INTENT(OUT) :: smax
REAL, INTENT(IN) :: sig(nmodes)

REAL :: ndrplnr
REAL :: beta
REAL :: bet2
REAL :: wparcel
REAL :: dbig
REAL :: dlow
REAL :: dv
REAL :: presa
REAL :: coef
REAL :: sinteg1,sinteg2,sinteg3

REAL :: cf1, cf2, x1, x2, x3, y1, y2, y3
INTEGER :: i

! Definitions for ITP method
! Define intermediates for ITP method
REAL ::  n_1div2,n_max,r,delta,x_f,sigma,x_t,x_ITP,y_ITP,x_1div2
! Define hyperparameters
REAL :: k1 ! this is defined by X1 and X2
REAL, PARAMETER :: k2=2.0 !hyperparameter k2
! k2=2.0 !k2 must be between 1 and 1 + (1+sqrt(5))/2 (1+ golden ratio)
REAL, PARAMETER :: n0=1.0 !hyperparameter n0
! n0=1.0 !n0 must be between 0 and inf
! Hyperparameter defaults are based upon:
! https://docs.rs/kurbo/0.8.1/kurbo/common/fn.solve_itp.html

LOGICAL, PARAMETER :: dobisection = .TRUE. !If true, solve via bisection method,
                                            ! else, solve via ITP method

CHARACTER(LEN=*), PARAMETER :: RoutineName='ACTIVATE'

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)


!---------------------------------------
! Set up initial calculations before doing root-finding algorithm
! Set up common block variables
presa = pparc/1.013d5                   ! Pressure (Pa)
dv    = (0.211/presa)*(tparc/273.0)**1.94
dv    = dv*1.0e-4                       ! Water vapor diffusivity in air
dbig  = 5.0e-6
dlow  = 0.207683*((accom)**(-0.33048))
dlow  = dlow*1.0e-6
! Dv average
coef  = ((2.0*pi*amw/(rgas*tparc))**0.5)
dv    = (dv/(dbig-dlow)) *                                                     &
        ((dbig-dlow)-(2.0*dv/accom)*coef*(LOG((dbig+(2*dv/accom)*coef) /       &
        (dlow+(2.0*dv/accom)*coef))))   ! Non-continuum effects
! Copy WPARC
wparcel = wparc
! Set up constants
alfa = grav*amw*dhv/cpair/rgas/tparc/tparc - grav*ama/rgas/tparc
bet1 = pparc*ama/psat/amw + amw*dhv*dhv/cpair/rgas/tparc/tparc
bet2 = rgas*tparc*denw/psat/dv/amw/4.0 +                                       &
        dhv*denw/4.0/aka/tparc*(dhv*amw/rgas/tparc - 1.0)
beta = 0.5*pi*bet1*denw/bet2/alfa/wparc/dair
cf1  = 0.5*(((1.0/bet2)/(alfa*wparc))**0.5)
cf2  = akoh/3.0
!---------------------------------------

IF (dobisection .EQV. .TRUE. ) THEN
  ! *** INITIAL VALUES FOR BISECTION *************************************
  x1 = 1.0e-5   ! Min cloud supersaturation -> 0
  CALL sintegral (x1,ndrpl,wparcel,tp,bet2,sg,sinteg1,sinteg2,sinteg3,sig)
  y1 = (sinteg1*cf1+sinteg2*cf2+sinteg3*cf1)*beta*x1 - 1.0
  !
  x2 = 1.0      ! MAX cloud supersaturation = 100%
  CALL sintegral (x2,ndrpl,wparcel,tp,bet2,sg,sinteg1,sinteg2,sinteg3,sig)
  y2 = (sinteg1*cf1+sinteg2*cf2+sinteg3*cf1)*beta*x2 - 1.0

  ! *** PERFORM BISECTION ************************************************
  DO i=1,maxit
    x3 = 0.5*(x1+x2)

    CALL sintegral (x3,ndrpl,wparcel,tp,bet2,sg,sinteg1,sinteg2,sinteg3,sig)
    y3 = (sinteg1*cf1+sinteg2*cf2+sinteg3*cf1)*beta*x3 - 1.0

    IF (SIGN(1.0,y1)*SIGN(1.0,y3)  <=  zero) THEN  ! (Y1*Y3 .LE. ZERO)
      y2 = y3; x2 = x3
    ELSE
      y1 = y3; x1 = x3
    END IF

    IF (ABS(x2-x1)  <=  eps*x1) EXIT ! *** CONVERGED ; RETURN
    ! NITER = I

  END DO
  ! Set solution
  x3   = 0.5*(x1+x2)
ELSE
  ! This is the Interpolate, Truncate Project algorithm.
  ! See: `https://en.wikipedia.org/wiki/ITP_method`.
  ! Hyperparameter defaults are based upon:
  ! https://docs.rs/kurbo/0.8.1/kurbo/common/fn.solve_itp.html
  ! See original paaper doi:10.1145/3423597
  ! Set upper and lower bounds:
  x1 = 1.0e-5   ! Min cloud supersaturation -> 0
  x2 = 1.0      ! MAX cloud supersaturation = 100%
  ! Define hyperparameter k1:
  k1=0.2/(x2-x1) !k1 must be between 0 and inf
  ! A couple of pre-calculations before DO loop:
  n_1div2 = CEILING(LOG((x2-x1)/(2.0*eps)) / LOG(2.0) )
  ! (division here is to get into log base 2)
  n_max = n_1div2 + n0
  ! Calculate lower y value
  CALL sintegral (x1,ndrpl,wparcel,tp,bet2,sg,sinteg1,sinteg2,sinteg3,sig)
  y1 = (sinteg1*cf1+sinteg2*cf2+sinteg3*cf1)*beta*x1 - 1.0
  ! Calculate upper y value
  CALL sintegral (x2,ndrpl,wparcel,tp,bet2,sg,sinteg1,sinteg2,sinteg3,sig)
  y2 = (sinteg1*cf1+sinteg2*cf2+sinteg3*cf1)*beta*x2 - 1.0
  ! Check to see if Y1 and Y2 have the same sign
  ! IF (sign(1.0,Y1) == sign(1.0,Y2)) THEN
  !     PRINT*, "sign of Y1 == sign of Y2.
  ! There is no guaranteed root in the interval provided."
  ! END IF
  ! Loop and solve
  DO i=0,maxit
      ! Calculating pre-parameters:
    x_1div2 = (x1+x2)/2.0
    r = eps*2.0**(n_max - i) - (x2-x1)/2.0
    delta = k1*(x2-x1)**k2
    ! Interpolation step:
    x_f = (y2*x1 - y1*x2) / (y2-y1)
    ! Truncation step:
    sigma = SIGN(1.0, x_1div2 - x_f)
    IF (delta <= ABS(x_1div2 - x_f)) THEN
      x_t = x_f + sigma*delta
    ELSE
      x_t = x_1div2
    END IF
    ! Projection step:
    IF (ABS(x_t - x_1div2) <= r) THEN
      x_ITP = x_t
    ELSE
      x_ITP = x_1div2 - sigma*r
    END IF
    ! Update Interval:
    CALL sintegral (x_ITP,ndrpl,wparcel,tp,bet2,sg,sinteg1,sinteg2,sinteg3,sig)
    y_ITP = (sinteg1*cf1+sinteg2*cf2+sinteg3*cf1)*beta*x2 - 1.0
    ! Re-assign the bound values:
    IF (y_ITP > 0.0) THEN
      x2 = x_ITP
      y2 = y_ITP
    ELSE IF (y_ITP < 0.0) THEN
      x1 = x_ITP
      y1 = y_ITP
    ELSE
      x1 = x_ITP
      x2 = x_ITP
    END IF
    ! Check for convergence
    IF (x2-x1 < 2.0*eps)  EXIT
  END DO
  x3 = (x1+x2)/2.0 ! the solution result is defined here
END IF


!---------------------------------------
! Use solution to calculate a few final quantities before return
smax = x3 ! Copy into SMAX

CALL sintegral (x3,ndrpl,wparcel,tp,bet2,sg,sinteg1,sinteg2,sinteg3,sig)
y3 = (sinteg1*cf1+sinteg2*cf2+sinteg3*cf1)*beta*x3 - 1.0

CALL sintnr(tparc,pparc,wparcel,tp,sg,ndrplnr,x3,y3,sig)

RETURN

END SUBROUTINE activate
!=======================================================================


SUBROUTINE sintnr (tparc,pparc,wparcel,tp,sg,ndrplnr,x3,y3,sig)
REAL, INTENT(IN) :: tparc
REAL, INTENT(IN) :: pparc
REAL, INTENT(IN) :: wparcel
REAL, INTENT(IN) :: tp(nmodes)
REAL, INTENT(IN) :: sg(nmodes)
REAL, INTENT(OUT) :: ndrplnr
REAL, INTENT(IN) :: x3
REAL, INTENT(OUT) :: y3
REAL, INTENT(IN) :: sig(nmodes)

REAL :: beta
REAL :: bet2
REAL :: presa
REAL :: sinteg1,sinteg2,sinteg3
REAL :: dv, dbig, dlow, coef, cf1, cf2

CHARACTER(LEN=*), PARAMETER :: RoutineName='SINTNR'

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

! *** Setup constants
!
presa = pparc/1.013e5                  ! Pressure (Pa)
dv    = (0.211/presa)*(tparc/273.0)**1.94
dv    = dv*1.0e-4                       ! Water vapor diffusivity in air
dbig  = 5.0e-6
dlow  = 0.207683*((accom)**(-0.33048))
dlow  = dlow*1.0e-6

! Dv average
coef  = ((2.0*pi*amw/(rgas*tparc))**0.5)
dv    = (dv/(dbig-dlow)) *                                                     &
          ((dbig-dlow)-(2.0*dv/accom)*coef*(LOG((dbig+(2.0*dv/accom)*coef) /   &
          (dlow+(2.0*dv/accom)*coef))))          ! Non-continuum effects

bet2 = rgas*tparc*denw/psat/dv/amw/4.0 +                                       &
        dhv*denw/4.0/aka/tparc*(dhv*amw/rgas/tparc - 1.0)
beta = 0.5*pi*bet1*denw/bet2/alfa/wparcel/dair
cf1  = 0.5*(((1.0/bet2)/(alfa*wparcel))**0.5)
cf2  = akoh/3.0

CALL sintegral (x3,ndrplnr,wparcel,tp,bet2,sg,sinteg1,sinteg2,sinteg3,sig)

y3 = (sinteg1*cf1+sinteg2*cf2+sinteg3*cf1)*beta*x3 - 1.0

RETURN

END SUBROUTINE sintnr
!=======================================================================


!=======================================================================
!
! *** SUBROUTINE SINTEGRAL
! *** THIS SUBROUTINE CALCULATES THE CONDENSATION INTEGRALS, ACCORDING
!     TO THE POPULATION SPLITTING ALGORITHM OF Nenes and Seinfeld (2003)
!     Modal formulation according to Fountoukis and Nenes (2004)
!
! *** WRITTEN BY ATHANASIOS NENES for Kohler Particles
! *** MODFIFIED BY PRASHANT KUMAR AND ATHANASIOS NENES TO INCLUDE FHH
!     PARTICLES
!=======================================================================
!
SUBROUTINE sintegral (spar,summa,wparcel,tp,bet2,sg,SUM,summat,sumfhh,sig)
REAL, INTENT(IN) :: spar
REAL, INTENT(OUT) :: summa
REAL, INTENT(IN) :: wparcel
REAL, INTENT(IN) :: tp(nmodes)
REAL, INTENT(IN) :: bet2
REAL, INTENT(IN) :: sg(nmodes)
REAL, INTENT(OUT) :: SUM
REAL, INTENT(OUT) :: summat
REAL, INTENT(OUT) :: sumfhh
REAL, INTENT(IN) :: sig(nmodes)

REAL :: integ1f(nmodes)
REAL :: NdF(nmodes)
REAL :: Nd(nmodes), integ1(nmodes), integ2(nmodes)
REAL :: erf1,erf2,erf3,erf4,erf5,erf6,erf4f,erf5f,erf66f
REAL :: orism1, orism2, orism3, orism4, orism5,orism6
REAL :: orism1f, orism2f, orism3f, orism4f, orism5f,                           &
        orism6f, orism7f, orism8f, orism9f, orism10f,                          &
        orism11f, orism66f
REAL :: descr
REAL :: ratio
LOGICAL :: crit2
REAL :: ssplt1, ssplt2
INTEGER :: j
REAL :: dlgsg, dlgsp, ekth, deq, dw3, dlgsgf, dlgspf, deqf, dw3f

CHARACTER(LEN=*), PARAMETER :: RoutineName='SINTEGRAL'

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

! *** Here is where the criterion with the descriminant is put. When it
!     is < 0, then set CRIT2 = .TRUE. Otherwise, set the two values of
!     SSPLT and continue.
descr  = 1.0 - sixteen9*alfa*wparcel*bet2*(akoh/spar**2)**2

IF (descr <= 0.0) THEN
  crit2  = .TRUE.             ! SSPLT1,SSPLT2 do not exist
  ratio  = (2.0d7/3.0)*akoh*spar**(-0.3824)
  IF (ratio >  1.0) ratio = 1.0
  ssplt2 = spar*ratio
ELSE
  crit2  = .FALSE.
  ssplt1 = 0.5*(1.0-SQRT(descr)) ! min root of both
  ssplt2 = 0.5*(1.0+SQRT(descr)) ! max root of both
  ssplt1 = SQRT(ssplt1)*spar       ! Multiply ratios with Smax
  ssplt2 = SQRT(ssplt2)*spar
END IF
!
ssplt = ssplt2  ! Store Ssplit in COMMON

! Calculate integrals
SUM       = 0.0   !Contribution of integral 1 for Kohler
summat    = 0.0   !Contribution of integral 2 for kohler
summa     = 0.0   !Variable that stores all droplets
sumfhh    = 0.0   !Contribution of FHH integral
DO j = 1, nmodes

  IF (sg(j)  >   0.0) THEN

    ! Solve for Kohler
    IF (mode(j) == 1) THEN
      !
      dlgsg     = LOG(sig(j))      !ln(sigmai)
      dlgsp     = LOG(sg(j)/spar)  !ln(sg/smax)
      orism1    = 2.0*LOG(sg(j)/ssplt2)/(sqtwo3*dlgsg) !upart
      orism2    = orism1 - 3.0*dlgsg/(sqtwo2)
      orism3    = 2.0*dlgsp/(sqtwo3*dlgsg)-3.0*dlgsg/(sqtwo2)
      orism4    = orism1 + 3.0*dlgsg/sqtwo
      orism5    = 2.0*dlgsp/(sqtwo3*dlgsg)
      ekth      = EXP(9.0/2.0*dlgsg**2)

      erf1 = ERF(orism1)
      erf2 = ERF(orism2)
      erf3 = ERF(orism3)
      erf4 = ERF(orism4)

      integ1(j) = tp(j)*spar*((1.0-erf1) - 0.5*((sg(j)/spar)**2)*ekth*(1.0-erf4))
      integ2(j) = (EXP(9.0/8.0*dlgsg**2)*tp(j)/sg(j)) * (erf2 - erf3)


      ! Correction for kinetically limited large particles
      ! (D. Barahona et al. ACPD 2009)
      !
      dlgsp = LOG(sg(j)/ssplt)
      orism6 = (sqtwo*dlgsp/3.0/dlgsg)-(1.5*dlgsg/sqtwo)
      deq = akoh*2.0/sg(j)/3.0/sqthree

      erf6 = ERF(orism6)

      dw3 = tp(j)*deq*EXP(9.0/8.0*dlgsg**2) *                                  &
            (1.0-erf6)*((bet2*alfa*wparcel)**0.5)

      ! Calculate number of Drops
      !
      erf5 = ERF(orism5)

      Nd(j)  = (tp(j)/2.0)*(1.0-erf5)

      SUM    = SUM    + integ1(j) + dw3 !SUM OF INTEGRAL 1 FOR KOHLER
      summat = summat + integ2(j) !SUM OF INTEGRAL 2 FOR KOHLER
      summa  = summa  + Nd(j)     !SUM OF ACTIVATED KOHLER PARTICLES


      ! Solve fpr FHH
    ELSE IF (mode(j) == 2) THEN
      !
      !calculate the exponent according to the unified FHH theory
      xfhh = c1 + c2/b + c3/b2 + c4/b3
      xfhh = xfhh*EXP(LOG(-1.5/xfhh)*(1.0-ei(j))**                             &
              (0.1693*EXP(-0.988*akk(j)))) !unified FHH theory

      dlgsgf  = LOG(sig(j))                !ln(sigma,i)
      dlgspf  = LOG(sg(j)/spar)            !ln(sg/smax)
      orism1f = (sg(j)*sg(j))/(spar**2)    !(sg/smax)^2
      orism2f = EXP(2.0*xfhh**2*dlgsgf**2) !exp(term)
      orism3f = sqtwo*xfhh*dlgsgf          !sqrt(2).x.ln(sigma,i)
      orism4f = dlgspf/(-1.0*orism3f)      !Umax
      orism5f = orism3f - orism4f

      erf5f = ERF(orism5f)

      orism6f = erf5f
      orism7f = orism6f + 1.0
      orism8f = 0.5*orism1f*orism2f*orism7f

      erf4f = ERF(orism4f)

      orism9f = orism8f + erf4f - 1.0

      integ1f(j) = -tp(j)*spar*orism9f

      ! Correction for kinetically limited large particles
      ! (D. Barahona et al. ACPD 2009)
      dlgspf   = LOG(sg(j)/ssplt)
      orism66f = (-dlgspf/xfhh/sqtwo/dlgsgf)-(-xfhh*dlgsgf/sqtwo)
      deqf = Dpc(j)
      !Dpc is currently undefined!

      erf66f = ERF(orism66f)

      dw3f = tp(j)*deqf*EXP(xfhh**2*dlgsgf**2) *                               &
              (1.0-erf66f)*((bet2*alfa*wparcel)**0.5)

      ! Calculate number of drops activated by FHH theory
      !
      erf4f = ERF(orism4f)

      NdF(j) = (tp(j)/2.0)*(1.0-erf4f)
      sumfhh = sumfhh + integ1f(j) + dw3f
      !Sum of Integral 1 for FHH + GCCN correction
      summa = summa + NdF(j)
      !Sum of ACTIVATED Kohler + FHH particles
    END IF

  END IF
END DO
RETURN
END SUBROUTINE sintegral
!=======================================================================

END MODULE ukca_nenes_mod


