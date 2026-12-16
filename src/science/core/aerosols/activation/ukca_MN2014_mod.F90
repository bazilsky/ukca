! *****************************COPYRIGHT*******************************
!
! (c) [University of Oxford] [2011]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: Calculates number concentration of aerosol particles
!               which become "activated" into cloud droplets from MODE
!               aerosol results for mass mixing ratio, number and dry radius
!               together with updraught velocities.
!
!  UKCA is a community model supported by The Met Office and
!  NCAS, with components provided by The University of Cambridge,
!  University of Leeds, University of Oxford and The Met Office.
!  See www.ukca.ac.uk
!
! Code Owner: Please refer to the UM file CodeOwners.txt
! This file belongs in section: UKCA
!
!  Code Description:
!    Language:  FORTRAN 90
!
! ######################################################################
!
! Subroutine Interface:
! ----------------------------------------------------------------------

MODULE ukca_MN2014_mod

IMPLICIT NONE

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName = 'UKCA_MN2014_MOD'

CONTAINS

SUBROUTINE ukca_MN2014(kbdim,   klev,                                          &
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
                                 nkappa, scritm, pnactw, psmaxw )


! *aero_activ* calculates the number of activated aerosol
!              particles from the aerosol size-distribution,
!              composition and ambient supersaturation
!
! Author:
! -------
! Philip Stier, MPI-MET                  2002/2003
! Rosalind West, AOPP, Oxford            2008
! Daniel Partridge, AOPP, Oxford         2013/2014
! Daniel Partridge, E. Tovazzi, UoE      2020/21  
! Merged Kappa/Kohler, coupling inputs to Nenes schemes, SSmax diagnostic correction
! P. Bowen, D. Partridge, J. Knight, UoE 2023-2025
! Linked to wrapper modules for calling different activation schemes, optimised via cloud flag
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
USE ukca_um_legacy_mod,    ONLY: gg => g,  & ! Acceleration due to gravity
                                 cp,       & ! Specific heat at const p J/(kg.K)
                                 umErf

USE ukca_config_constants_mod, ONLY: rmol,      & ! gas constant
                                     rho_water, & ! density H2O kg/m^3
                                     lc,        & ! latent heat of condensation
                                                  ! J/kg
                                     l_ukca_constants_available

USE ukca_constants,        ONLY: zerodegc, &  ! 0 degrees C in K
                                 pi,       &  ! Pi
                                 mmw,      &  ! H2O molecular weight kg/mol
                                 m_air,    &  ! Dry air  ------ " ---------
                                 zsten,    &  ! surface tension of H2O [J m-2]
                                 zosm         ! Osmotic coefficient
USE umPrintMgr, ONLY: umMessage, umPrint, PrintStatus, PrStatus_Diag
USE ereport_mod, ONLY: ereport
USE errormessagelength_mod, ONLY: errormessagelength

USE yomhook,               ONLY: lhook, dr_hook
USE parkind1,              ONLY: jprb, jpim

! Added for the kappa caculations
USE ukca_kappa_mod,        ONLY: kappa

! Added for MN2014 activation scheme and the calculation of ...
! critical supersaturation (Petters and Kreidenweis, 2007) if nkappa set to true.
USE MN2014,                ONLY: CCNSPEC, PDFACTIV, AKA,NSMX ! MN2014 activation scheme

IMPLICIT NONE

!--- Arguments:

INTEGER, INTENT(IN) :: kbdim                    !
INTEGER, INTENT(IN) :: klev                     !
TYPE(glomap_variables_type), TARGET, INTENT(IN) :: glomap_variables_local
INTEGER, INTENT(IN) :: nwbins                   !
LOGICAL, INTENT(IN) :: nkappa                 ! Switch for turning on kappa-kohler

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

! Jamie - additional diags
! nact from each updraft bin
REAL, INTENT(OUT) :: pnactw(kbdim,klev,nwbins)

! smax from each updraft bin
REAL, INTENT(OUT) :: psmaxw(kbdim,klev,nwbins)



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
INTEGER, POINTER :: topmode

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
REAL :: zk
REAL :: zxv
REAL :: zka
REAL :: zerf_ratio
REAL :: zwpwdw                      !
REAL :: zpwdw                       !

REAL :: zsmax(kbdim,klev)           ! maximum supersaturation
REAL :: zsumtop(kbdim,klev)         !
REAL :: zsumbot(kbdim,klev)         !
REAL :: zw                          ! total vertical velocity[m s-1]

REAL :: zrc                         ! critical radius of a dry aerosol particle
!                                   ! that becomes activated at the ambient
!                                   ! radius of activation
REAL :: zmasssum(kbdim,klev,nmodes) !
REAL :: za(kbdim,klev,nmodes)       ! curvature parameter A of the Koehler eqn
REAL :: zb(kbdim,klev,nmodes)       ! hygroscopicity parameter B of Koehler eqn
REAL :: hygros(kbdim,klev,nmodes)   ! dummy variable for hygroscopicity
REAL :: zsm(kbdim,klev,nmodes)      ! critical supersaturation for activating
!                                   ! particles with the mode No. median radius

REAL :: zcdnc(kbdim,klev,nwbins)    ! CDNC calculated at each increment of w
REAL :: zcdnc_tmp(nwbins)           ! Temporary array for CDNC
REAL :: zcdncm                      ! CDNC calculated at each increment of w
!                                         ! by mode
REAL :: psmax2(kbdim,klev)          ! max supersaturation [fraction]
REAL :: zndtopm(kbdim,klev,nmodes,nwbins)  ! top line integral for calc
!                                               ! pcdncactm
REAL :: zndbotm(kbdim,klev,nmodes,nwbins)  ! bottom line integral for calc
!                                               ! pcdncactm
REAL :: zndtop(kbdim,klev,nwbins)   ! top line integral for calc pcdncact
REAL :: zndbot(kbdim,klev,nwbins)   ! bottom line integral for calc pcdncact

!REAL :: pn_local(kbdim,klev,nmodes) ! Addition for consistent conditionals ...
! ^ turn off for now ... testing ...

! local variables used for finding wchar
INTEGER :: zclsloc
REAL :: zcls

REAL :: par1, par2, akoh

REAL, PARAMETER :: p0=101325.0     ! in Pa

! These parameters must match with those in ukca_nenes_mod: ukca_nenes
! Looks like these are only used when kappa switch is on - 
! for safety I have changed them (rgas only required) to match UKCA values
REAL, PARAMETER :: surt = 7.5e-02      ! Surface Tension for water (J m-2)
!REAL, PARAMETER :: rgas = 8.314409     ! Universal gas constant
REAL, PARAMETER :: rgas = 8.314     ! Universal gas constant
REAL, PARAMETER :: denw = 1.0e3        ! Water density
REAL, PARAMETER :: amw  = 18.0154e-3   ! Water molecular weight

REAL :: cthomi
REAL :: lc_sq

REAL :: no_ions_div_mm( glomap_variables_local%ncp )

! error handling
!CHARACTER(LEN=errormessagelength) :: cmessage
INTEGER :: icode

INTEGER                           :: errcode  ! error code
CHARACTER(LEN=errormessagelength) :: cmessage ! error message

INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
REAL(KIND=jprb)               :: zhook_handle

! local variables for kappa-kohler theory
REAL :: zkappa(kbdim,klev,nmodes)               ! hygroscopicity factor

! local variables for Nenes activation scheme
INTEGER :: modes_active
REAL :: sg ! critical supersaturation
REAL :: SG_MN2014(NSMX) ! critical supersaturation returned for MN2014 activation scheme
!REAL :: dry_diameter(1)    ! dry diameter of aerosol particle for MN2014 activation scheme, (has to be a vector because of how it's passed into ccnspec)
!INTEGER, PARAMETER :: mode_MN2014(NSMX) = 1 ! mode array for MN2014 activation scheme
REAL, PARAMETER :: sigw=0.0                     ! stdev of updraft PDF for MN2014 scheme. Currently not used.
REAL :: nact(kbdim,klev)                        ! number of activated particles from activation scheme
REAL, PARAMETER :: accom  = 1.0         ! Accommodation coefficient (common for all CCN)

CHARACTER(LEN=*), PARAMETER :: RoutineName='UKCA_MN2014'

CHARACTER(256) :: valstr

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

! Allow for the possibility that this routine is called from outside UKCA,
! by-passing the UKCA API. This is only allowed if UKCA constants are properly
! set up.
IF (.NOT. l_ukca_constants_available) THEN
  cmessage = 'Configurable UKCA constants have not been set up'
  errcode = 1
  CALL ereport(RoutineName,errcode,cmessage)
END IF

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
topmode     => glomap_variables_local%topmode

cthomi  = zerodegc - 35.0
lc_sq=lc**2

!--- 0) Initializations:

zmasssum(:,:,:) = 0.0
za(:,:,:)       = 0.0
zb(:,:,:)       = 0.0
pcdncact(:,:)   = 0.0
pcdncactm(:,:,:)= 0.0
zcdnc(:,:,:)    = 0.0
zcdncm          = 0.0
zkappa(:,:,:)      = 0.0
pa(:,:,:)          = 0.0
pb(:,:,:)          = 0.0
zsm(:,:,:)         = 0.0
hygros(:,:,:)      = 0.0
scritm(:,:,:)      = 0.0
kappam(:,:,:)      = 0.0
psmax(:,:)         = 0.0
psmax2(:,:)        = 0.0
zsm(:,:,:)         = 0.0
zsmax(:,:)         = 0.0
nact(:,:)          = 0.0

! Jamie - additional diags
pnactw(:,:,:) = 0.0
psmaxw(:,:,:) = 0.0

zeps=EPSILON(1.0)

!--- calculate ln(sigmag)
DO jmod=1, topmode
  zsigmaln(jmod) = LOG(sigmag(jmod))
  zsigma(jmod) = sigmag(jmod)
END DO

!--- Calculate Kappa coeffs (Petters and Kreidenweiss, 2007)
CALL kappa(kbdim,klev,pxtm1,glomap_variables_local,zkappa)

!--- 1) Calculate properties for each aerosol mode:

     !--- 1.1) Calculate the auxiliary parameters A & B of the Koehler equation:

DO jmod=1, topmode
  IF (mode(jmod)) THEN

    !--- 1.1.0 Initializations:

    zsumtop(:,:)    = 0.0
    zsumbot(:,:)    = 0.0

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
      !textbook), whereas we have several (internally mixed)
      !components here with varying solubilities that are
      !taken into account through the no_ions array.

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
              zmasssum(jl,jk,jmod) = zmasssum(jl,jk,jmod) +                    &
                                      pxtm1(jl,jk,jmod,jcp)
            END DO
          END DO
        END IF
      END DO

      DO jcp=1,ncp
        IF (component(jmod,jcp) .AND.                                          &
            NINT(no_ions(jcp)) > 0) THEN
          !Sum properties over only the soluble compounds
          !(nion=0 for insoluble compounds)
          DO jk=1, klev
            DO jl=1, kbdim
              IF (zmasssum(jl,jk,jmod) > zeps) THEN

                zmassfrac=pxtm1(jl,jk,jmod,jcp)/                               &
                           zmasssum(jl,jk,jmod)

                zsumtop(jl,jk)=zsumtop(jl,jk)+                                 &
                               (pxtm1(jl,jk,jmod,jcp)*                         &
                               no_ions(jcp)*zosm*                              &
                               zmassfrac/mm(jcp))
                zsumbot(jl,jk)=zsumbot(jl,jk)+                                 &
                               (pxtm1(jl,jk,jmod,jcp)/                         &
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

          zb(jl,jk,jmod)=(mmw*zsumtop(jl,jk))/                                 &
                         (rho_water*zsumbot(jl,jk))

          !--- Kappa value for Kappa-Kohler, Petters and Kreidenweis 2007 (Eq. 7):
          kappam(jl,jk,jmod) = zkappa(jl,jk,jmod)

          !--- 1.1.2) Calculate the curvature parameter A:

          za(jl,jk,jmod)=(2.0*zsten*mmw)/                                      &
                         (rho_water*rmol*ptm1(jl,jk))

        END IF         !zsumbot > 0
      END DO            !jl
    END DO               !jk
  END IF                  !mode
END DO                    !jmod=1, topmode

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

DO jw=1, nwbins
  
  psmax2(:,:) = 0.0 ! initialise max supersat to zero at each loop over updraft jw

  ! Abbdul-Razzak and Ghan (2000)

  !    --- 2.2) Abbdul-Razzak and Ghan (2000):
  !         (Equations numbers from this paper unless otherwise quoted)

  ! Initialise critical supersaturation to zero
  zsm(:,:,:)      = 0.0

  DO jk=1, klev
    DO jl=1, kbdim
       ! get updraught velocity from pdf array
      zw=pwarr(jl,jk,jw)

      ! zero counter for activatable modes needed for Nenes
      modes_active = 0

       !--- Water vapour pressure:

      IF ( (zw > zeps)          .AND.                        &
           pcldflag(jl,jk)==1   .AND.                        & !NOTE: only scheme if we have a cloudy level
           (pqm1(jl,jk) > zeps) .AND.                        &
           (ptm1(jl,jk) > cthomi) ) THEN

         !!--- Abdul-Razzak et al. (1998) (Eq. 11):

        ! Jamie - commenting out unnecessary bits here for Nenes.

        !zalpha=(gg*mmw*lc)/(cp*rmol*ptm1(jl,jk)**2) -                          &
        !       (gg*m_air)/(rmol*ptm1(jl,jk))

        !zgamma=(rmol*ptm1(jl,jk))/(pesw(jl,jk)*mmw) +                          &
        !       (mmw*lc_sq)/(cp* papm1(jl,jk)*m_air*ptm1(jl,jk))

        !!--- Diffusivity of water vapour in air (P&K, 13.3) [m2 s-1]:
        !!---  RW Code from Steve Ghan

        !zdif=0.211*(p0/papm1(jl,jk))*                                          &
        !     ((ptm1(jl,jk)/zerodegc)**1.94)*1.0e-4 !in m^2/s

        !!--- Thermal conductivity zk (P&K, 13.18) [cal cm-1 s-1 K-1]:

        ! Mole fraction of water:
        zka=(5.69+0.017*(ptm1(jl,jk)-zerodegc))*1.0e-5

        ! Moist air, convert to [J m-1 s-1 K-1]:

        zk=zka*4.186*1.0e2

        !! --- Abdul-Razzak et al. (1998) (Eq. 16):

        !zgrowth=1.0/                                                           &
        !          ( (rho_water*rmol*ptm1(jl,jk))/                              &
        !            (pesw(jl,jk)*zdif*mmw) +                                   &
        !            (lc*rho_water)/(zk*ptm1(jl,jk)) *                          &
        !          ((lc*mmw)/(ptm1(jl,jk)*rmol) -1.0) )

        !!--- Summation for equation (6):

        !zsum=0.0



        !! Here add code to force MN to use same conditionals as ARG/Ghosh
        !! Similar to PARSEC structure
        !pn_local(:,:,:) = 0.0
        !! pn_local(:,:,:) or pn_local(jl,jk,:)? Don't think it matter ...
        ! ^ turn off for now ... testing ...

        DO jmod=1, topmode
          IF (mode(jmod) .AND. (modesol(jmod) == 1 .OR. .NOT.                  &
             l_fix_ukca_hygroscopicities_local)) THEN
            IF (pn(jl,jk,jmod)   >zeps     .AND.                               &
                 prdry(jl,jk,jmod)>1.0e-9   .AND.                              &
                 za(jl,jk,jmod)   >zeps    .AND.                               &
                 hygros(jl,jk,jmod)   >zeps        ) THEN
              ! hygros was: zb(jl,jk,jmod)   >zeps        ) THEN

              !! Here add code to force MN to use same conditionals as ARG/Ghosh
              !! Similar to PARSEC structure
              !!pn_local(jl,jk,jmod) = pn(jl,jk,jmod)
              !! ^ If conditionals met, then make number of aerosol in mode non-zero 
              ! ^ turn off for now ... testing ...

              ! Jamie - commenting out unnecessary bits here for Nenes.

               !! (7):
              !zf=0.5*EXP(2.5*zsigmaln(jmod)**2)

              !! (8):
              !zg=1.0+0.25*zsigmaln(jmod)

              !! (10):
              !zxi=2.0*za(jl,jk,jmod)/3.0 *                                     &
              !     SQRT(zalpha*zw/zgrowth)

              !! (11):
              !zeta=((zalpha*zw/zgrowth)**1.5) /                                &
              !     (2.0*pi*rho_water*zgamma*pn(jl,jk,jmod))

              ! Calculate critical supersaturation according to the
              ! logical nkappa (standard Kohler theory or Kappa-Kohler theory)

              ! Turn ccnspec call off ...  use external ARG/Ghosh/PARSEC zsm values.
              !! Note: ccnspec concerns the calculation of the critical supersaturation for either activation scheme.
              !! and some thermodynamic constants required for the MN2014 activation scheme.
              !!dry_diameter=2.0*prdry(jl,jk,jmod) ! convert radius to diameter for ccnspec subroutine
              !CALL CCNSPEC( TPI=pn(jl,jk,jmod),         & ! Total particle number concentration
              !              DPGI=2.0*prdry(jl,jk,jmod),          & ! Dry particle diameter
              !              SIGI=zsigma(jmod),          & ! Geometric standard deviation
              !              MODEI=1,          & ! Mode array !TODO: check this makes sense, 1 means use Kohler not FHH.
              !              TPARC=ptm1(jl,jk),          & ! Temperature
              !              PPARC=papm1(jl,jk),         & ! Pressure
              !              AKKI=hygros(jl,jk,jmod),    & ! Hygroscopicity (assuming only one mode used)
              !              A=za(jl,jk,jmod),           & ! Curvature parameter A
              !              B=zb(jl,jk,jmod),           & ! Hygroscopicity parameter B
              !              SG=SG_MN2014(jmod)             & ! Critical supersaturation
              !              )
              !! sg (critical supersaturation) is calculated in the CCNSPEC subroutine
              !! however, we want the option to overwrite this is nkappa is false, so do that here:
              !! Jamie - both of these are essentially what CCNSPEC does, should be equivalent, ...
              !! but safer to use same as ARG calc. below for nkappa = .false.
              IF (nkappa) THEN

                ! Jamie - commenting out unnecessary bits here for Nenes.

                !! *** Calculate critical properties
                !akoh = 4.0*amw*surt/rgas/ptm1(jl,jk)/denw
                !! Curvature param (diameter convention)
                !! (want to use za/zb
                !par1 = 4.0/27.0/hygros(jl,jk,jmod)/(2.0*prdry(jl,jk,jmod))**3 !VAK KK
                !par2 = SQRT(par1*akoh**3) !Using za (radius convention), gives same result as:
                !!PAR2 = SQRT(PAR1*(2*za)**3)
                !! Calculate Scrit based on Petters and Kreidenweis, 2007 eq(10)
                !zsm(jl,jk,jmod) = EXP(par2) - 1.0
                !!Sc of Dp (obtained following the diameter convention)

                ! Turn ccnspec call off ...  use external ARG/Ghosh/PARSEC zsm values.
                ! do nothing here now ... not set up for nkappa = .true.
                !! use from Nenes:
                !sg = SG_MN2014(1)

                ELSE

                  !! (9):
                  !zsm(jl,jk,jmod)=2.0/SQRT(zb(jl,jk,jmod)) *                       &
                  !     (za(jl,jk,jmod)/                                            &
                  !     (3.0*prdry(jl,jk,jmod)))**1.5

                  ! Calculate Scrit based on standard Abdul-Razzak Ghan scheme (original). eq(9)
                  sg = 2.0/SQRT(hygros(jl,jk,jmod)) * (za(jl,jk,jmod)/(3.0*prdry(jl,jk,jmod)))**1.5  ! Sc of Rp

                END IF

                !cmessage = 'inputs:'
                !WRITE(valstr,'(G20.10)') sg
                !cmessage = TRIM(cmessage)//' sg ='//TRIM(valstr)
                !WRITE(valstr,'(G20.10)') SG_MN2014(1)
                !cmessage = TRIM(cmessage)//' SG_MN2014(1) ='//TRIM(valstr)
                !icode = 1
                !CALL ereport(ModuleName//':'//RoutineName, icode, cmessage)
                ! ^ MN expects B in different units? Get nonsense values as currently written.
                ! But, tests offline show ccnspec now decoupled from pdfactiv (i.e., no global variables shared)
                ! and so we can use same zsm as ARG/Ghosh/PARSEC for consistency, and then call pdfactiv
                ! to calculate max supersaturation ...

              !! (6):
              !zsum=zsum + (1.0/zsm(jl,jk,jmod)**2 *                            &
              !     ( zf*(zxi/zeta)**1.5 +                                      &
              !     zg*(zsm(jl,jk,jmod)**2/                                     &
              !     (zeta+3.0*zxi))**0.75) )

              zsm(jl,jk,jmod) = sg ! push sg value into zsm

              ! test removing this ...
              !AKA = zk ! overwrite zk in MN2014 module with thermal conductivity for activation scheme !TODO: do I really want to be doing this: CHECK!!!
              ! ^ this isn't currently used in MN2014 code, I think it should be updated.

              modes_active = modes_active +1

            END IF
          END IF !mode
        END DO ! jmod

        ! replace ARG zsmax calc. with MN2014 pdfactiv call
        !IF (zsum > zeps) THEN
        !  zsmax(jl,jk)=1.0/SQRT(zsum)

        ! equivalent conditional to ARG scheme, if something to activate, activate it
        IF (modes_active > 0) THEN

          CALL PDFACTIV(WPARC=pwarr(jl,jk,jw),  & ! updraft velocity
                        TPJ=pn(jl,jk,:),         & ! total particle number concentration
                        AKK=hygros(jl,jk,:),    & ! hygroscopicity
                        A=za(jl,jk,jmod),       & ! curvature parameter A
                        B=zb(jl,jk,jmod),       & ! hygroscopicity parameter B
                        ACCOM=accom,            & ! acommodation coefficient set to 1.0 for this configuration
                        SG=zsm(jl,jk,:),        & ! critical supersaturation
                        SIGW=sigw,              & !standard deviation of updrafts (set to zero for this configuration)
                        TPARC=ptm1(jl,jk),      & ! temperature
                        PPARC=papm1(jl,jk),     & ! pressure
                        SIGJ=zsigma(:),          &
                        DPGJ=2.0*prdry(jl,jk,:), &
                        NMODES=4,               & ! four soluble modes? WARNING: check correct usage.
                        ACOND=za(jl,jk,:),       & ! arr of curvature parameter A
                        BCOND=zb(jl,jk,:),       & ! arr of hygroscopicity parameter B
                        NACT=nact(jl,jk),       & ! number of activated particles
                        SMAX=zsmax(jl,jk)       & ! maximum supersaturation
                        )

          !! add some diags here to try to debug ...
          !cmessage = 'inputs:'
          !WRITE(valstr,'(G20.10)') pwarr(jl,jk,jw)
          !cmessage = TRIM(cmessage)//' pwarr(jl,jk,jw) ='//TRIM(valstr)
          !WRITE(valstr,'(G20.10)') pn(jl,jk,4)
          !cmessage = TRIM(cmessage)//' pn(jl,jk,4) ='//TRIM(valstr)
          !WRITE(valstr,'(G20.10)') hygros(jl,jk,4)
          !cmessage = TRIM(cmessage)//' hygros(jl,jk,4) ='//TRIM(valstr)
          !WRITE(valstr,'(G20.10)') accom
          !cmessage = TRIM(cmessage)//' accom ='//TRIM(valstr)
          !WRITE(valstr,'(G20.10)') zsm(jl,jk,4)
          !cmessage = TRIM(cmessage)//' zsm(jl,jk,4) ='//TRIM(valstr)
          !WRITE(valstr,'(G20.10)') sigw
          !cmessage = TRIM(cmessage)//' sigw ='//TRIM(valstr)
          !WRITE(valstr,'(G20.10)') ptm1(jl,jk)
          !cmessage = TRIM(cmessage)//' ptm1(jl,jk) ='//TRIM(valstr)
          !WRITE(valstr,'(G20.10)') papm1(jl,jk)
          !cmessage = TRIM(cmessage)//' papm1(jl,jk) ='//TRIM(valstr)
          !icode = 1
          !CALL ereport(ModuleName//':'//RoutineName, icode, cmessage)

        ELSE
          zsmax(jl,jk)=0.0
        END IF

      ELSE
        zsmax(jl,jk)=0.0
      END IF
      !Assigning zsmax to new variable to save out as diagnostic
      psmax2(jl,jk)=zsmax(jl,jk)

      ! Fill updraft bin-dependent Smax diagnostic
      psmaxw(jl,jk,jw) = zsmax(jl,jk)

    END DO ! jl
  END DO ! jk

  ! Convert critical supersaturation to % and assign to variable to output as diagnostic
  scritm(:,:,:)=100.0*(zsm(:,:,:))

  !--- 3) Calculate activation:

  !   ---3.1) Calculate the critical radius (12):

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
        CALL umPrint(umMessage,src='ukca_MN2014')
        WRITE(umMessage,'(A,I0,A,I0,A,I0,A,F0.5)')                             &
                          'RW: pwpdf(',jl,',',jk,',',jw,')=  ', pwpdf(jl,jk,jw)
        CALL umPrint(umMessage,src='ukca_MN2014')
        WRITE(umMessage,'(A,I0,A,I0,A,I0,A,F0.5)')                             &
                          'RW: pwbin(',jl,',',jk,',',jw,')=  ', pwbin(jl,jk,jw)
        CALL umPrint(umMessage,src='ukca_MN2014')
        WRITE(umMessage,'(A,I0,A,I0,A,I0,A,F0.5)')                             &
                          'RW: pwarr(',jl,',',jk,',',jw,')=  ', pwarr(jl,jk,jw)
        CALL umPrint(umMessage,src='ukca_MN2014')
      END IF
      DO jmod=1, topmode
        IF (mode(jmod) .AND. (modesol(jmod) == 1 .OR. .NOT.                    &
            l_fix_ukca_hygroscopicities_local)) THEN
          IF (psmax2(jl,jk)          >zeps  .AND.                              &
               zsm(jl,jk,jmod)       >zeps  .AND.                              &
               pn(jl,jk,jmod)        >zeps  .AND.                              &
               prdry(jl,jk,jmod)     >1.0e-9  ) THEN

            ! Abdul-Razzak et al.
            zrc = prdry(jl,jk,jmod)*(zsm(jl,jk,jmod)/                          &
                                     psmax2(jl,jk))**(2.0/3.0)
                 !--- 3.2) Calculate the total number of activated droplets
                 !         larger than the critical radii for each mode
            zerf_ratio=LOG(zrc/prdry(jl,jk,jmod))/SQRT(2.0)/zsigmaln(jmod)

            ! Jamie - MN2014 already calculate # activated particles
            !zcdnc(jl,jk,jw) = nact(jl,jk)
            ! ^ don't use for consistency but can uses as check

            zcdnc(jl,jk,jw)=zcdnc(jl,jk,jw) + 0.5*pn(jl,jk,jmod)*              &
                             (1-umErf(zerf_ratio))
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

      ! Jamie - Fill new diag
      pnactw(jl,jk,jw) = zcdnc(jl,jk,jw)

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
      psmax(jl,jk) = psmax(jl,jk)+psmax2(jl,jk)*pwpdf(jl,jk,jw)*(1.0/SUM(pwpdf(jl,jk,:))) !TODO: uncomment later, commented out for testing against control
    END DO ! jl
  END DO ! jk
  !NOTE: test to see if the psmax insert on line 789 changes results against control.
  ! The INTENT(OUT) array psmax needs to be from last jw
  !IF (jw == nwbins) THEN
  !  psmax(:,:) = psmax2(:,:)
  !END IF

END DO !jw

! For the output arrays from the DO loop above, sum over all nwbins
! and store summation in (...,1) of each array. The order of summation
! alters results, and so this cannot be done within the OpenMP DO loop
! above.
!$OMP PARALLEL DEFAULT(NONE)                                                   &
!$OMP PRIVATE(jmod, jk, jl, jw)                                                &
!$OMP SHARED(kbdim, klev, nwbins, mode, modesol, topmode,                      &
!$OMP        l_fix_ukca_hygroscopicities_local,                                &
!$OMP        zndbot, zndbotm, zndtop, zndtopm)
DO jw=2,nwbins
  DO jmod=1, topmode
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

! Calculate the normalised expected value of CDNC for each mode
! weighted by w
DO jk=1, klev
  DO jl=1, kbdim
    DO jmod=1, topmode
      IF (mode(jmod) .AND. (modesol(jmod) == 1 .OR. .NOT.                      &
          l_fix_ukca_hygroscopicities_local)) THEN
        IF (zndbotm(jl,jk,jmod,1) < zeps) THEN
          ! Initialise to zero and print warning
          IF (PrintStatus == Prstatus_diag) THEN
            WRITE(umMessage,'(A)') 'ARG_Activate: zndbotm < zeps'
            CALL umPrint(umMessage,src='ukca_MN2014')
            WRITE(umMessage,'(A,3I4,E15.6)') 'jl,jk,jmod,zndbotm= ',           &
                   jl, jk, jmod, zndbotm(jl,jk,jmod,1)
            CALL umPrint(umMessage,src='ukca_MN2014')
          END IF
          pcdncactm(jl,jk,jmod) = 0.0
        ELSE
          pcdncactm(jl,jk,jmod)= zndtopm(jl,jk,jmod,1)/                        &
                                    zndbotm(jl,jk,jmod,1)
        END IF
      END IF !mode
    END DO ! jmod
    ! Calculate the normalised expected value of total CDNC
    ! weighted by w
    IF (zndbot(jl,jk,1) > zeps) THEN
      pcdncact(jl,jk)= zndtop(jl,jk,1)/zndbot(jl,jk,1)
    ELSE
      IF (PrintStatus == Prstatus_diag) THEN
        WRITE(umMessage,'(A11,I4,A1,I3,A5,E15.6)')                             &
                   'RW: zndbot(',jl,',',jk,',1)= ', zndbot(jl,jk,1)
        CALL umPrint(umMessage,src='ukca_MN2014')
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
    zcdnc_tmp(:) = zcdnc(jl,jk, :)
    CALL activclosest(zcdnc_tmp, nwbins, pcdncact(jl,jk),                      &
                        zcls, zclsloc)
    pwchar(jl,jk) = pwarr(jl,jk,zclsloc)
  END DO ! jl
END DO ! jk

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)

RETURN
END SUBROUTINE ukca_MN2014
END MODULE ukca_MN2014_mod
