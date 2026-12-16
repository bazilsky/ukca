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
!               aerosol results from PARSEC parcel model
!               Heavily based on the ukca_abdul_razzak_mod.F90 code.
!
!  UKCA is a community model supported by The Met Office and
!  NCAS, with components provided by The University of Cambridge,
!  University of Leeds, University of Oxford and The Met Office.
!  See www.ukca.ac.uk
!
! Code Owners: P. Bowen (UoE), D. Partridge (UoE),  J. Knight (UoE)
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
MODULE ukca_parsec_mod

IMPLICIT NONE

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName = 'UKCA_PARSEC_MOD'

CONTAINS

SUBROUTINE ukca_parsec(kbdim,   klev,                                          &
                        glomap_variables_local,                                &
                        pesw,                                                  &
                        pn,      pxtm1,                                        &
                        ptm1,    papm1,                                        &
                        pqm1,    prdry,                                        &
                        nwbins,  pwarr,                                        &
                        pwpdf,   pwbin,                                        &
                        SIGW,                                                  &
                        l_fix_ukca_hygroscopicities_local,                     &
                        pcldflag,                                              &
                        psmax,   pwchar,                                       &
                        pcdncactm, pcdncact,                                   &
                        kappam,                                                &
                        pa, pb,                                                &
                        nkappa, scritm,                                        &
                        pheight_above_CB, pnactw, psmaxw)
!
! Author:
! -------
! Philip Stier, MPI-MET                  2002/2003
! Rosalind West, AOPP, Oxford            2008
! Daniel Partridge, AOPP, Oxford         2013/2014
! Daniel Partridge, UoE, Exeter          2024
! Paul Bowen, UoE, Exeter                2024
! Jamie Knight, UoE, Exeter              2025
!
! Method:
! -------
! The calculation of the activation is done by PARSEC.
! PARSEC is an adiabatic cloud parcel model which calculates the
! maximum supersaturation and number of activated particles.
!
! References:
! -----------

USE ukca_mode_setup,          ONLY: nmodes, glomap_variables_type
USE ukca_activ_mod,           ONLY: activclosest
USE umPrintMgr,               ONLY: umMessage, umPrint, PrintStatus, PrStatus_Diag
USE yomhook,                  ONLY: lhook, dr_hook
USE parkind1,                 ONLY: jprb, jpim
USE umErf_mod,                ONLY: umErf
USE ereport_mod,              ONLY: ereport
USE errormessagelength_mod,   ONLY: errormessagelength
USE mo_parsec_interface,      ONLY: parsec_wrapper
USE mo_parsec_types,          ONLY: parsec_outputs
USE water_constants_mod,      ONLY: tm ! t melt 273.15 K
USE MN2014,                   ONLY: GAULEG

USE ukca_constants,            ONLY: mmw, zsten, zosm
USE ukca_config_constants_mod, ONLY: rmol, rho_water 



IMPLICIT NONE

!--- Arguments:

INTEGER, INTENT(IN) :: kbdim                  !
INTEGER, INTENT(IN) :: klev                   !
TYPE(glomap_variables_type), TARGET, INTENT(IN) :: glomap_variables_local
INTEGER, INTENT(IN) :: nwbins                 !
LOGICAL, INTENT(IN) :: nkappa                 ! Switch for turning on kappa-kohler (UNUSED)
REAL, INTENT(IN)  :: ptm1(kbdim,klev)         ! temperature
REAL, INTENT(IN)  :: papm1(kbdim,klev)        ! pressure
REAL, INTENT(IN)  :: pqm1(kbdim,klev)         ! specific humidity
REAL, INTENT(IN)  :: pesw(kbdim,klev)         ! saturation water vapour pressure
REAL, INTENT(IN)  :: prdry(kbdim,klev,nmodes) ! dry radius for each mode [m]
REAL, INTENT(IN)  :: pn (kbdim,klev,nmodes)   ! aerosol number concentration
!                                             ! for each mode [m-3]
! aerosol tracers mass
REAL, INTENT(IN)  :: pxtm1(kbdim,klev,nmodes,glomap_variables_local%ncp)
!                                                ! mixing ratio
! pdf of updraught velocities:
REAL,INTENT(IN)     :: pwarr(kbdim,klev,nwbins)  ! lin array of vert vel [m s-1]
REAL,INTENT(IN)     :: pwpdf(kbdim,klev,nwbins)  ! lin array of pdf of w [m s-1]
REAL,INTENT(IN)     :: pwbin(kbdim,klev,nwbins)  ! w bin width [m s-1]
REAL,INTENT(IN)     :: SIGW(kbdim,klev)            ! standard deviation of updraught

! local copy of temp logical from glomap_config for hygroscopicity fix
LOGICAL,INTENT(IN) :: l_fix_ukca_hygroscopicities_local !UNUSED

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

! max supersaturation height at each updraft (-999.999 if cloud base not found)
!REAL, INTENT(OUT) :: pheight_above_CB(kbdim,klev,nwbins)
!REAL, INTENT(INOUT) :: pheight_above_CB(kbdim,klev,nwbins)
REAL, INTENT(OUT) :: pheight_above_CB(kbdim,klev,nwbins)

! nact from each updraft bin
!REAL, INTENT(INOUT) :: pnactw(kbdim,klev,nwbins)
REAL, INTENT(OUT) :: pnactw(kbdim,klev,nwbins)

! smax from each updraft bin
!REAL, INTENT(INOUT) :: psmaxw(kbdim,klev,nwbins)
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

! error handling
!CHARACTER(LEN=errormessagelength) :: cmessage
CHARACTER(LEN=1024) :: cmessage
INTEGER :: icode

! loop counters
INTEGER :: jmod
INTEGER :: jcp
INTEGER :: jl
INTEGER :: jk
INTEGER :: jw

REAL :: zeps
REAL :: zwpwdw                      !
REAL :: zpwdw                       !
REAL :: zsmax(kbdim,klev)           ! maximum supersaturation
REAL :: zheight_above_CB(kbdim,klev,nwbins)
REAL :: znactw(kbdim,klev,nwbins)
REAL :: zsmaxw(kbdim,klev,nwbins)
REAL :: tmp_height(kbdim,klev)



LOGICAL, PARAMETER :: sanity_checking = .FALSE.
REAL :: no_ions_div_mm( glomap_variables_local%ncp )

REAL :: za_ARG(kbdim,klev,nmodes)
REAL :: zb_ARG(kbdim,klev,nmodes) 
REAL :: zsumtop_ARG(kbdim,klev)
REAL :: zsumbot_ARG(kbdim,klev)

REAL :: zsm_ARG(kbdim,klev,nmodes)
REAL :: zrc_ARG
REAL :: zerf_ratio_ARG
REAL :: zcdnc_ARG(kbdim,klev,nwbins)

! For testing - can remove later
REAL :: total_mass
REAL :: pxtm1_fix(kbdim,klev,nmodes,glomap_variables_local%ncp)

INTEGER :: k ! counter
INTEGER :: nat ! number of aerosol modes to input to parsec
REAL :: prdry_local(kbdim,klev,nmodes)
REAL :: pn_local(kbdim,klev,nmodes)
REAL :: zmasssum_local(kbdim,klev,nmodes)
REAL :: pxtm1_fix_local(kbdim,klev,nmodes,glomap_variables_local%ncp)
REAL :: sigmag_local(nmodes)
INTEGER :: mode_map(nmodes)

REAL :: zw                          ! vertical velocity[m s-1]
REAL :: zrc                         ! critical radius of a dry aerosol particle
                                    ! that becomes activated at the ambient
                                    ! radius of activation
REAL :: zmasssum(kbdim,klev,nmodes) !
REAL :: za(kbdim,klev,nmodes)       ! curvature parameter A of the Koehler eqn
REAL :: zb(kbdim,klev,nmodes)       ! hygroscopicity parameter B of Koehler eqn
REAL :: zsm(kbdim,klev,nmodes)      ! critical supersaturation for activating
                                    ! particles with the mode No. median radius

REAL :: zcdnc(kbdim,klev,nwbins)    ! CDNC calculated at each increment of w
REAL :: psmax2(kbdim,klev)          ! max supersaturation [fraction]
REAL :: zndtopm(kbdim,klev,nmodes,nwbins) ! top line integral for calc
                                          ! pcdncactm
REAL :: zndbotm(kbdim,klev,nmodes,nwbins) ! bottom line integral for calc
                                          ! pcdncactm
REAL :: zndtop(kbdim,klev,nwbins)   ! top line integral for calc pcdncact
REAL :: zndbot(kbdim,klev,nwbins)   ! bottom line integral for calc pcdncact

REAL :: zrc_out(kbdim,klev,nmodes) ! stored critical radius of a dry aerosol particle
REAL :: zrc_av(kbdim,klev,nmodes) ! critical radius of a dry aerosol particle averaged over the updraft pdf

! for finding wchar
INTEGER :: zclsloc
REAL :: zcls

REAL, PARAMETER :: cthomi = tm-35.0

!---------------------------------------

INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
REAL(KIND=jprb)               :: zhook_handle

! outputs from PARSEC_WRAPPER
REAL :: nact(kbdim,klev)                  ! number of activated particles from activation scheme
REAL :: nact_per_mode(kbdim,klev,4)  ! number of activated particles from activation scheme, per mode

REAL :: nact_per_modew(kbdim,klev,nwbins,4)


! inputs to PARSEC_WRAPPER
REAL :: MFS1(7)     ! Mass fraction list for entry into PARSEC (into aerosol 1, mode 1)
REAL :: MFS2(7)     ! Mass fraction list for entry into PARSEC (into aerosol 2, mode 1)
REAL :: MFS3(7)     ! Mass fraction list for entry into PARSEC (into aerosol 3, mode 1)
REAL :: MFS4(7)     ! Mass fraction list for entry into PARSEC (into aerosol 4, mode 1)
! useful index trackers
INTEGER :: UKCA_mappedint, PARSEC_mappedint
INTEGER :: modecount
! number of aerosols in each mode
REAL :: num_aerosols(4) ! number of aerosol in each type (nucleation, aitken, accumulation, coarse)

REAL :: zsm_sanity_check(4) ! Jamie addition to test parsec internal scrit calc. against ARG.
REAL :: scrit_sanity_check(kbdim,klev,4)
REAL :: za_sanity_check(4)
REAL :: za_arr_sanity_check(kbdim,klev,4)
REAL :: zb_sanity_check(4)
REAL :: zb_arr_sanity_check(kbdim,klev,4)



! The index map for piping the UKCA aerosol mass fractions into PARSEC
! PARSEC HAS: H2SO4, NH4HSO4, NH42SO4, organic_carbon, black_carbon, dust, sea_salt
! UKCA HAS: ['h2so4  ','bcarbon','ocarbon','nacl   ','dust   ','sec_org']
INTEGER :: UKCA2PARSECmap(6,2)

TYPE(parsec_outputs) :: outputs_from_parsec

! things added for the gauss quadrature pdf method
LOGICAL, PARAMETER :: do_pdf_estimate = .FALSE. ! switch to use the new method of estimating the nact, ssmax from the pdf (!NOTE: undergoing testing)
INTEGER, PARAMETER :: NpGauss = 4
REAL :: XGS(NpGauss) !gauss points
REAL :: WGS(NpGauss) !gauss weights
REAL :: DENOM, PLIMT, PROBI, WHI, WLO, SCAL, PDF, WPI
REAL, PARAMETER :: SQ2PI = 2.5066282746d0
INTEGER :: I


CHARACTER(LEN=*), PARAMETER :: RoutineName='UKCA_PARSEC'

CHARACTER(32) :: valstr

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

! Define the index map
UKCA2PARSECmap = transpose( reshape( [1,1,  &  ! h2so4   -> h2so4
                                      2,5,  &  ! bcarbon -> black_carbon
                                      3,4,  &  ! ocarbon -> organic_carbon
                                      4,7,  &  ! nacl    -> sea_salt
                                      5,6,  &  ! dust    -> dust
                                      6,4], &  ! sec_org -> all secondary organics to organic carbon
                                      [2,6] )) ! 6 rows, 2 columns)


! ----------------------------------------------------------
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


! ----------------------------------------------------------
! Initializations:
zmasssum(:,:,:)  = 0.0
za(:,:,:)        = 0.0
zb(:,:,:)        = 0.0
pcdncact(:,:)    = 0.0
pcdncactm(:,:,:) = 0.0
zcdnc(:,:,:)     = 0.0
pa(:,:,:)        = 0.0
pb(:,:,:)        = 0.0
zsm(:,:,:)       = 0.0
scritm(:,:,:)    = 0.0
kappam(:,:,:)    = 0.0
psmax(:,:)       = 0.0
psmax2(:,:)      = 0.0
zsmax(:,:)       = 0.0
nact(:,:)        = 0.0
nact_per_mode(:,:,:) = 0.0
zrc_out(:,:,:)     = 0.0
zrc_av(:,:,:)      = 0.0
pheight_above_CB(:,:,:) = 0.0
zheight_above_CB(:,:,:) = 0.0
pnactw(:,:,:) = 0.0
znactw(:,:,:) = 0.0
psmaxw(:,:,:) = 0.0
zsmaxw(:,:,:) = 0.0

za_ARG(:,:,:)        = 0.0
zb_ARG(:,:,:)        = 0.0
zsm_ARG(:,:,:)       = 0.0
zcdnc_ARG(:,:,:)     = 0.0

tmp_height(:,:) = 0.0
MFS1(:) = 0.0
MFS2(:) = 0.0
MFS3(:) = 0.0
MFS4(:) = 0.0

pxtm1_fix(:,:,:,:) = 0.0
no_ions_div_mm(:) = 0.0

nact_per_modew(:,:,:,:) = 0.0

! Jamie debuggin chemistry additions
zsm_sanity_check(:)        = 0.0
scrit_sanity_check(:,:,:)  = 0.0
za_sanity_check(:)         = 0.0
za_arr_sanity_check(:,:,:) = 0.0
zb_sanity_check(:)         = 0.0
zb_arr_sanity_check(:,:,:) = 0.0


pwchar(:,:) = 0.0

zeps=EPSILON(1.0)

!!---------------------------------------------
!! Collapse all component mass into jcp = 1
!!---------------------------------------------

pxtm1_fix = pxtm1
!DO jmod = 1, nmodes
!  DO jk = 1, klev
!    DO jl = 1, kbdim

!      ! Sum total mass over all species
!      total_mass = 0.0

!      DO jcp = 1, ncp
!        total_mass = total_mass + pxtm1_fix(jl,jk,jmod,jcp)
!      END DO

!      ! Zero all other species
!      DO jcp = 1, ncp
!        pxtm1_fix(jl,jk,jmod,jcp) = 0.0
!      END DO

!      ! Put all mass into species 1
!      pxtm1_fix(jl,jk,jmod,1) = total_mass/2
!      pxtm1_fix(jl,jk,jmod,4) = total_mass/2



       ! test packing of MFs
       !DO jcp = 1,ncp !we are skipping the last element here as it is the secondary organics

       !   UKCA_mappedint = UKCA2PARSECmap(jcp,1)
       !   PARSEC_mappedint = UKCA2PARSECmap(jcp,2)
       !   MFS1(PARSEC_mappedint) = MFS1(PARSEC_mappedint) + pxtm1_fix(jl,jk,1,UKCA_mappedint)    ! Nucleation soluble mode
       !   MFS2(PARSEC_mappedint) = MFS2(PARSEC_mappedint) + pxtm1_fix(jl,jk,2,UKCA_mappedint)    ! Aitken soluble mode
       !   MFS3(PARSEC_mappedint) = MFS3(PARSEC_mappedint) + pxtm1_fix(jl,jk,3,UKCA_mappedint)    ! Accumulation soluble mode
       !   MFS4(PARSEC_mappedint) = MFS4(PARSEC_mappedint) + pxtm1_fix(jl,jk,4,UKCA_mappedint)    ! Coarse soluble mode

       !END DO

       !! Check inputs
       !cmessage = 'inputs:'

       !WRITE(valstr,'(G20.10)') pxtm1_fix(jl,jk,3,1)
       !cmessage = TRIM(cmessage)//' pxtm1_fix(jl,jk,3,1) ='//TRIM(valstr)

       !WRITE(valstr,'(G20.10)') pxtm1_fix(jl,jk,3,2)
       !cmessage = TRIM(cmessage)//' pxtm1_fix(jl,jk,3,2) ='//TRIM(valstr)

       !WRITE(valstr,'(G20.10)') pxtm1_fix(jl,jk,3,3)
       !cmessage = TRIM(cmessage)//' pxtm1_fix(jl,jk,3,3) ='//TRIM(valstr)

       !WRITE(valstr,'(G20.10)') pxtm1_fix(jl,jk,3,4)
       !cmessage = TRIM(cmessage)//' pxtm1_fix(jl,jk,3,4) ='//TRIM(valstr)

       !WRITE(valstr,'(G20.10)') pxtm1_fix(jl,jk,3,5)
       !cmessage = TRIM(cmessage)//' pxtm1_fix(jl,jk,3,5) ='//TRIM(valstr)

       !WRITE(valstr,'(G20.10)') pxtm1_fix(jl,jk,3,6)
       !cmessage = TRIM(cmessage)//' pxtm1_fix(jl,jk,3,6) ='//TRIM(valstr)
   
       !WRITE(valstr,'(G20.10)') MFS3(1)
       !cmessage = TRIM(cmessage)//' MFS3(1) ='//TRIM(valstr)

       !WRITE(valstr,'(G20.10)') MFS3(5)
       !cmessage = TRIM(cmessage)//' MFS3(5) ='//TRIM(valstr)

       !WRITE(valstr,'(G20.10)') MFS3(4)
       !cmessage = TRIM(cmessage)//' MFS3(4) ='//TRIM(valstr)

       !WRITE(valstr,'(G20.10)') MFS3(7)
       !cmessage = TRIM(cmessage)//' MFS3(7) ='//TRIM(valstr)

       !WRITE(valstr,'(G20.10)') MFS3(6)
       !cmessage = TRIM(cmessage)//' MFS3(6) ='//TRIM(valstr)

       !icode = 1
       !CALL ereport(Modulename//':'//RoutineName, icode, cmessage)

!    END DO
!  END DO
!END DO
!!---------------------------------------------



!! Jamie test pushing soa to oa explicity at the start here ...
!! Does it change results?
!DO jk = 1, klev
!  DO jl = 1, kbdim
!    DO jmod = 1, nmodes
!      ! Add SOA mass to OA
!      pxtm1_fix(jl,jk,jmod,3) = pxtm1_fix(jl,jk,jmod,3) + &
!                                    pxtm1_fix(jl,jk,jmod,6)

!      ! Zero SOA
!      pxtm1_fix(jl,jk,jmod,6) = 0.0
!    END DO
!  END DO
!END DO



!! Add ARG-type compuations for za/zb - used for conditions of running parsec
!! only want to run parsec when ARG runs to facilitate direct comparison.
DO jmod=1, nmodes
  IF (mode(jmod)) THEN
    !--- 1.1.0 Initializations:
    zsumtop_ARG(:,:)    = 0.0
    zsumbot_ARG(:,:)    = 0.0

    !--- 1.1.1) Calculate the mean hygroscopicity parameter B:
    IF (l_fix_ukca_hygroscopicities_local) THEN
      DO jcp=1,ncp
      !DO jcp=6,ncp
        no_ions_div_mm(jcp)=no_ions(jcp)/mm(jcp)

        !! Check inputs
        !cmessage = 'inputs:'

        !WRITE(valstr,'(G20.10)') no_ions(1)
        !cmessage = TRIM(cmessage)//' no_ions(1) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') mm(1)
        !cmessage = TRIM(cmessage)//' mm(1) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') rhocomp(1)
        !cmessage = TRIM(cmessage)//' rhocomp(1) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') no_ions(2)
        !cmessage = TRIM(cmessage)//' no_ions(2) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') mm(2)
        !cmessage = TRIM(cmessage)//' mm(2) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') rhocomp(2)
        !cmessage = TRIM(cmessage)//' rhocomp(2) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') no_ions(3)
        !cmessage = TRIM(cmessage)//' no_ions(3) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') mm(3)
        !cmessage = TRIM(cmessage)//' mm(3) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') rhocomp(3)
        !cmessage = TRIM(cmessage)//' rhocomp(3) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') no_ions(4)
        !cmessage = TRIM(cmessage)//' no_ions(4) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') mm(4)
        !cmessage = TRIM(cmessage)//' mm(4) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') rhocomp(4)
        !cmessage = TRIM(cmessage)//' rhocomp(4) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') no_ions(5)
        !cmessage = TRIM(cmessage)//' no_ions(5) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') mm(5)
        !cmessage = TRIM(cmessage)//' mm(5) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') rhocomp(5)
        !cmessage = TRIM(cmessage)//' rhocomp(5) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') no_ions(6)
        !cmessage = TRIM(cmessage)//' no_ions(6) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') mm(6)
        !cmessage = TRIM(cmessage)//' mm(6) ='//TRIM(valstr)

        !WRITE(valstr,'(G20.10)') rhocomp(6)
        !cmessage = TRIM(cmessage)//' rhocomp(6) ='//TRIM(valstr)

        !icode = 1
        !CALL ereport(Modulename//':'//RoutineName, icode, cmessage)



        IF (component(jmod,jcp)) THEN
          DO jk=1, klev
            DO jl=1, kbdim
              zsumtop_ARG(jl,jk)=zsumtop_ARG(jl,jk)+                           &
                             (pxtm1_fix(jl,jk,jmod,jcp)*no_ions_div_mm(jcp))
              zsumbot_ARG(jl,jk)=zsumbot_ARG(jl,jk)+                           &
                             (pxtm1_fix(jl,jk,jmod,jcp)/rhocomp(jcp))
            END DO
          END DO
        END IF
      END DO
    ELSE
      !Hygroscopicity fix is off.
      ! Do nothing - not set up for use with hygros fix off.
    END IF
    ! END IF for hygroscopicity fix

    DO jk=1, klev
      DO jl=1, kbdim
        IF (zsumbot_ARG(jl,jk)>zeps) THEN
          !--- 1.1.1) Hygroscopicity parameter B (Eq. 4):
          zb_ARG(jl,jk,jmod)=(mmw*zsumtop_ARG(jl,jk))/                         &
                         (rho_water*zsumbot_ARG(jl,jk))
          !--- 1.1.2) Calculate the curvature parameter A:
          za_ARG(jl,jk,jmod)=(2.0*zsten*mmw)/                                  &
                         (rho_water*rmol*ptm1(jl,jk))

          !! Check inputs
          !cmessage = 'inputs:'

          !WRITE(valstr,'(G20.10)') mmw
          !cmessage = TRIM(cmessage)//' mmw ='//TRIM(valstr)

          !WRITE(valstr,'(G20.10)') rho_water
          !cmessage = TRIM(cmessage)//' rho_water ='//TRIM(valstr)

          !WRITE(valstr,'(G20.10)') zsten
          !cmessage = TRIM(cmessage)//' zsten ='//TRIM(valstr)

          !WRITE(valstr,'(G20.10)') rmol
          !cmessage = TRIM(cmessage)//' rmol ='//TRIM(valstr)

          !icode = 1
          !CALL ereport(Modulename//':'//RoutineName, icode, cmessage)


        END IF
      END DO
    END DO
  END IF
END DO
! end of additions to get ARG-type za/zb values. 



! ----------------------------------------------------------
! Calculate sum aerosol mass zmasssum
DO jmod=1, nmodes
  IF (mode(jmod)) THEN
    DO jcp=1,ncp
      IF (component(jmod,jcp)) THEN
        ! Sum properties
        DO jk=1, klev
          DO jl=1, kbdim
            zmasssum(jl,jk,jmod) = zmasssum(jl,jk,jmod)+pxtm1_fix(jl,jk,jmod,jcp)
          END DO
        END DO
      END IF
    END DO
  END IF                  !mode
END DO !jmod=1, nmodes

! Assign Kohler a/b terms to variable for output as diagnostics
pa(:,:,:)=-9.9 !FIXME: currently dummy value is assigned here
pb(:,:,:)=-9.9 !FIXME: currently dummy value is assigned here
scritm(:,:,:)=-9.9!FIXME: currently dummy value is assigned here


!=====
!=====
!=====
! new section for testing gauss point integration method instead of weighting updraft bins in the way of ARG.
! this method has been taken from morales and nenes 2014, and the code MN2014 provided by Thanos Nenes
! N.B., default is to use 20 updraft bins - this code is not tested and should be used at users risk.
!IF (do_pdf_estimate) THEN
!  ! Check configuration is supported
!  IF (nwbins>1) THEN ! throw error: nwbins>1
!    WRITE(umMessage,FMT='(a)') 'error: nwbins>1 but do_pdf_estimate is true. Configuration not supported'
!    WRITE(cmessage, FMT='(a)') 'error: nwbins>1 but do_pdf_estimate is true. Configuration not supported'
!    CALL umPrint(umMessage,src=RoutineName)
!    icode = 1
!    CALL ereport(Modulename//':'//RoutineName,icode,cmessage)
!  END IF
!  ! Check sigw is not too small
!  IF (ANY(sigw(:,:)<=1e-6)) THEN ! throw error: sigw too small
!    WRITE(umMessage,FMT='(a)') 'error: sigw is too small. Configuration not supported'
!    WRITE(cmessage, FMT='(a)') 'error: sigw is too small. Configuration not supported'
!    CALL umPrint(umMessage,src=RoutineName)
!    icode = 1
!    CALL ereport(Modulename//':'//RoutineName,icode,cmessage)
!  END IF
!
!  ! parallelise across klev
!  !$OMP PARALLEL DEFAULT(NONE)                                                 & !FIXME: add in the rest of the variables
!  !$OMP PRIVATE(jk, jl, I,                                                     &
!  !$OMP         XGS, WGS,                                                      &
!  !$OMP         DENOM, PLIMT, PROBI, WHI, WLO, SCAL, PDF, WPI,                 &
!  !$OMP         zw)                                                            & !FIXME: add in the rest of the variables
!  !$OMP SHARED(kbdim, klev, sigw, zeps,                                        &
!  !$OMP          zsmax, nact_per_mode, nact, zsm, zrc_out,                     &
!  !$OMP          pcdncact, pcdncactm, psmax,                                   &
!  !$OMP          pcldflag, pqm1, ptm1,                                         &
!  !$OMP          pn, papm1, zmasssum, pxtm1_fix, ncp, UKCA2PARSECmap,          &
!  !$OMP          pwarr, sigw, sigmag, prdry, zheight_above_CB)                  !FIXME: add in the rest of the variables
!  !$OMP DO SCHEDULE(DYNAMIC)                                                   !FIXME: add in the rest of the variables
!  DO jk=1, klev
!    DO jl=1, kbdim
!      !*********************************
!      ! STEP 1: run gauleg to get the updrafts and weights
!        CALL GAULEG(XGS, WGS, NpGauss)
!      !*********************************
!      ! STEP 2: run the activation scheme for each of the gauss points for the pdf of updrafts
!        pcdncact(jl,jk)    = 0.0
!        pcdncactm(jl,jk,:) = 0.0
!        psmax(jl,jk)       = 0.0
!        DENOM = 0.0
!        PLIMT = 1.0e-3                                        ! Probability of High Updraft limit
!        PROBI = SQRT(-2.0d0*LOG(PLIMT*SIGW(jk,jl)*SQ2PI))
!        zw = pwarr(jl,jk,1)                                   ! get updraft velocity from pdf array
!        WHI   = zw + SIGW(jk,jl)*PROBI                        ! Upper updraft limit
!        WLO   = 0.05d0                                        ! Low updraft limit
!        SCAL  = 0.5d0*(WHI-WLO)                               ! Scaling for updrafts
!      DO I = 1, NpGauss
!        WPI = WLO + SCAL*(1.0d0-XGS(I))                     ! Updraft
!        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!        ! now call the activation scheme
!        ! Using PARSEC, calculate zsmax(jl,jk), nact(jl,jk), nact_per_mode(jl,jk,:)
!        IF (zw > zeps         .AND.                                             &
!          pcldflag(jl,jk)==1  .AND.                                             & !NOTE: only scheme if we have a cloudy level
!          pqm1(jl,jk)>zeps    .AND.                                             &
!          ptm1(jl,jk)>cthomi) THEN
!          CALL parsec_wrapper2(zw, pn(jl,jk,:), ptm1(jl,jk), papm1(jl,jk), &
!            zmasssum(jl,jk,:), pxtm1_fix(jl,jk,:,:), ncp, UKCA2PARSECmap(:,:), &
!            prdry(jl,jk,:), sigmag(:), &
!            zsmax(jl,jk), nact_per_mode(jl,jk,:), nact(jl,jk), &
!            zsm(jl,jk,:), zrc_out(jl,jk,:), zheight_above_CB(jl,jk,I)  )
!        END IF
!        ! call of activation scheme done
!        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!        !TODO: I'm a bit unsure how WPARC should be chosen, conceivably we are running with nwbins=1, but
!        !TODO: generating a weighted pdf using the gauss quadrature points method from GAULEG...
!        PDF  = (1.0d0/SQ2PI/SIGW(jk,jl)) * EXP(-0.5d0*((WPI-zw)/SIGW(jk,jl))**2)      ! Prob. of updrafts
!        pcdncact(jl,jk)    = pcdncact(jl,jk)    + WGS(I)*(PDF*nact(jl,jk))            ! Integral for drops
!        ! pcdncactm(jl,jk,:) = pcdncactm(jl,jk,:) + WGS(I)*(PDF*nact_per_mode(jl,jk,:)) ! Integral for drops !TODO: bring this back in later
!        psmax(jl,jk)       = psmax(jl,jk)      + WGS(I)*(PDF*zsmax(jl,jk))           ! Integral for Smax
!        DENOM              = DENOM              + WGS(I)*PDF
!        IF (PDF.LT.PLIMT) EXIT ! early exit from loop if converged
!      END DO
!      pcdncact(jl,jk)    = pcdncact(jl,jk)/DENOM
!      pcdncactm(jl,jk,:) = pcdncactm(jl,jk,:)/DENOM
!      psmax(jl,jk)       = psmax(jl,jk)/DENOM
!      ! now we have done the activation scheme for the guass points for the pdf of updrafts
!      !*********************************
!
!    END DO
!  END DO
!  !$OMP END DO
!  !$OMP END PARALLEL
!
!  ! Now calculate the characteristic updraught velocity:
!  ! i.e. find w* for which E(N_d(w))=N_d(w*)
!  zcdnc(:,:,1) = nact(:,:) !NOTE: using jw=1 as we can only using one bin for this method
!  DO jk=1, klev
!    DO jl=1, kbdim
!      CALL activclosest(zcdnc(jl,jk, :), nwbins, pcdncact(jl,jk), zcls, zclsloc)
!      pwchar(jl,jk) = pwarr(jl,jk,zclsloc) !FIXME: this isn't quite right as pwarr is not the updrafts used in this method
!    END DO ! jl
!  END DO ! jk
!  !=====
!  !=====
!  !=====
!
!  ! if we don't want to use the new method of estimating the nact, ssmax from the pdf, then do old method:
!ELSE


  ! ----------------------------------------------------------
  ! Calculate maximum supersaturation and nact at each increment of vertical velocity pdf
  !$OMP PARALLEL DEFAULT(NONE)                                                   &
  !$OMP PRIVATE(jk, jl, jmod, jw, psmax2,                                        &
  !$OMP         zpwdw, cmessage, modecount,                                      &
  !$OMP         icode, UKCA_mappedint, PARSEC_mappedint,                         &
  !$OMP         zrc, zsm, zw, zwpwdw, num_aerosols, outputs_from_parsec,         &
  !$OMP         zsm_ARG, zrc_ARG, zerf_ratio_ARG, valstr, k, nat, pn_local,      &
  !$OMP         zmasssum_local, pxtm1_fix_local, prdry_local, sigmag_local,      &
  !$OMP         mode_map )                                                       &
  !$OMP SHARED(kbdim, klev, mode, nwbins, ncp,                                   &
  !$OMP        modesol, papm1, pn, pcldflag, pqm1, prdry, Printstatus,           &
  !$OMP        psmax, ptm1, pwarr, pwbin, pwpdf, zcdnc, zeps,                    &
  !$OMP        zndbot, zndbotm, zndtop, zndtopm,                                 &
  !$OMP        sigmag, nact, nact_per_mode, zmasssum, pxtm1_fix, UKCA2PARSECmap, &
  !$OMP        zrc_out, zrc_av, pnactw,                                          &
  !$OMP        psmaxw, pheight_above_CB, za_ARG, zb_ARG, zheight_above_CB,       &
  !$OMP        znactw, zsmaxw, MFs1, MFs2, MFs3, MFs4, zcdnc_ARG,                &
  !$OMP        tmp_height, zsmax, nact_per_modew, zsm_sanity_check,              &
  !$OMP        scrit_sanity_check,za_sanity_check, zb_sanity_check,              &
  !$OMP        za_arr_sanity_check, zb_arr_sanity_check )
  !$OMP DO SCHEDULE(DYNAMIC)
  DO jw=1, nwbins
    ! Initialise max supersat to zero at each loop over updraft jw
    psmax2(:,:) = 0.0
    ! Initialise critical supersaturation to zero
    zsm(:,:,:) = 0.0

    ! Initialise critical supersaturation to zero for ARG block
    zsm_ARG(:,:,:) = 0.0

    DO jk=1, klev
      DO jl=1, kbdim

        ! get updraught velocity from pdf array
        zw=pwarr(jl,jk,jw)

        ! Using PARSEC, calculate zsmax(jl,jk), nact(jl,jk), nact_per_mode(jl,jk,:)
        IF (zw > zeps         .AND.                                              &
          pcldflag(jl,jk)==1  .AND.                                              & !NOTE: only scheme if we have a cloudy level
          pqm1(jl,jk)>zeps    .AND.                                              &
          ptm1(jl,jk)>cthomi       ) THEN

          ! set number of modes to match ARG
          prdry_local = prdry
          pn_local = pn
          sigmag_local = sigmag
          zmasssum_local = zmasssum
          pxtm1_fix_local = pxtm1_fix

          k = 1
          nat = 0
          mode_map(:) = 0
          DO jmod=1, nmodes
            IF (mode(jmod) .AND. (modesol(jmod) == 1)) THEN
              IF (pn(jl,jk,jmod)   >zeps     .AND.                         &
                   prdry(jl,jk,jmod)>1.0e-9   .AND.                        &
                   za_ARG(jl,jk,jmod)   >zeps    .AND.                     &
                   zb_ARG(jl,jk,jmod)   >zeps        ) THEN
                ! If this jmod is not already at the front, shift it
                IF (jmod /= k) THEN
                  pn_local(jl,jk,k)        = pn(jl,jk,jmod)
                  zmasssum_local(jl,jk,k)  = zmasssum(jl,jk,jmod)
                  pxtm1_fix_local(jl,jk,k,:) = pxtm1_fix(jl,jk,jmod,:)
                  prdry_local(jl,jk,k)     = prdry(jl,jk,jmod)
                  sigmag_local(k)          = sigmag(jmod)
                END IF
                mode_map(k) = jmod
                k = k + 1
              END IF
            END IF
          END DO
          nat = k - 1
         
          IF (nat .gt. 0) THEN 
            CALL parsec_wrapper2(zw, pn_local(jl,jk,:), &
                                  ptm1(jl,jk), papm1(jl,jk),  &
                                  zmasssum_local(jl,jk,:),    &
                                  pxtm1_fix_local(jl,jk,:,:), &
                                  ncp, UKCA2PARSECmap(:,:),   &
                                  prdry_local(jl,jk,:),       &
                                  sigmag_local(:),            &
                                  zsmax(jl,jk),               &
                                  nact_per_mode(jl,jk,:),     &
                                  nact(jl,jk),                &
                                  zsm(jl,jk,:),               &
                                  zrc_out(jl,jk,:),           &
                                  tmp_height(jl,jk),          &
                                  nat,                        &
                                  zsm_sanity_check(:),        &
                                  za_sanity_check(:),         &
                                  zb_sanity_check(:) )

            !                      zheight_above_CB(jl,jk,jw)  )

            !WRITE(valstr,'(G20.10)') zw
            !cmessage = 'inputs:' // ' zw=' // TRIM(valstr)

            !WRITE(valstr,'(G20.10)') pn(jl,jk,1)
            !cmessage = 'inputs:' // ' pn(jl,jk,1)=' // TRIM(valstr)

            !WRITE(valstr,'(G20.10)') ptm1(jl,jk)
            !cmessage = 'inputs:' // ' ptm1(jl,jk)=' // TRIM(valstr)

            !WRITE(valstr,'(G20.10)') papm1(jl,jk)
            !cmessage = 'inputs:' // ' papm1(jl,jk)=' // TRIM(valstr)

            !WRITE(valstr,'(G20.10)') zmasssum(jl,jk,1)
            !cmessage = 'inputs:' // ' zmasssum(jl,jk,1)=' // TRIM(valstr)

            !WRITE(valstr,'(G20.10)') pxtm1_fix(jl,jk,1,1)
            !cmessage = 'inputs:' // ' pxtm1_fix(jl,jk,1,1)=' // TRIM(valstr)

            !WRITE(valstr,'(G20.10)') ncp
            !cmessage = 'inputs:' // ' ncp=' // TRIM(valstr)

            !WRITE(valstr,'(G20.10)') UKCA2PARSECmap(1,1)
            !cmessage = 'inputs:' // ' UKCA2PARSECmap(1,1)=' // TRIM(valstr)

            !WRITE(valstr,'(G20.10)') prdry(jl,jk,1)
            !cmessage = 'inputs:' // ' prdry(jl,jk,1)=' // TRIM(valstr)

            !WRITE(valstr,'(G20.10)') sigmag(1)
            !cmessage = 'inputs:' // ' sigmag(1)=' // TRIM(valstr)

            !icode = 1
            !CALL ereport(Modulename//':'//RoutineName, icode, cmessage)


            !! Check outputs
            !cmessage = 'outputs:'

            !WRITE(valstr,'(G20.10)') nact(jl,jk)
            !cmessage = TRIM(cmessage)//' nact(jl,jk) = '//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') SUM(nact_per_mode(jl,jk,:))
            !cmessage = TRIM(cmessage)//' SUM(nact_per_mode(jl,jk,:)) = '//TRIM(valstr)
          
            !WRITE(valstr,'(G20.10)') nact_per_mode(jl,jk,1)
            !cmessage = TRIM(cmessage)//' nact_per_mode(jl,jk,1) = '//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') nact_per_mode(jl,jk,2)
            !cmessage = TRIM(cmessage)//' nact_per_mode(jl,jk,2) = '//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') nact_per_mode(jl,jk,3)
            !cmessage = TRIM(cmessage)//' nact_per_mode(jl,jk,3) = '//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') nact_per_mode(jl,jk,4)
            !cmessage = TRIM(cmessage)//' nact_per_mode(jl,jk,4) = '//TRIM(valstr)

            !icode = 1
            !CALL ereport(Modulename//':'//RoutineName, icode, cmessage)


            zheight_above_CB(jl,jk,jw) = tmp_height(jl,jk)
            znactw(jl,jk,jw) = nact(jl,jk)
            zsmaxw(jl,jk,jw) = zsmax(jl,jk)

            DO k = 1, nat
              jmod = mode_map(k)
              nact_per_modew(jl,jk,jw,jmod) = nact_per_mode(jl,jk,k)


              ! Jamie pack a, b, scrit diags fro sanity checking 
              scrit_sanity_check(jl,jk,jmod) = zsm_sanity_check(k)
              za_arr_sanity_check(jl,jk,jmod) = za_sanity_check(k)
              zb_arr_sanity_check(jl,jk,jmod) = zb_sanity_check(k)

            END DO

            !! Check inputs
            !cmessage = 'inputs:'

            !WRITE(valstr,'(G20.10)') scrit_sanity_check(1)
            !cmessage = TRIM(cmessage)//' scrit_sanity_check(1) ='//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') scrit_sanity_check(2)
            !cmessage = TRIM(cmessage)//' scrit_sanity_check(2) ='//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') scrit_sanity_check(3)
            !cmessage = TRIM(cmessage)//' scrit_sanity_check(3) ='//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') scrit_sanity_check(4)
            !cmessage = TRIM(cmessage)//' scrit_sanity_check(4) ='//TRIM(valstr)

            !icode = 1
            !CALL ereport(Modulename//':'//RoutineName, icode, cmessage)



            !! Check inputs
            !cmessage = 'inputs:'

            !!WRITE(valstr,'(G20.10)') za_arr_sanity_check(jl,jk,1)
            !!cmessage = TRIM(cmessage)//' za_arr_sanity_check(jl,jk,1) ='//TRIM(valstr)

            !!WRITE(valstr,'(G20.10)') za_arr_sanity_check(jl,jk,2)
            !!cmessage = TRIM(cmessage)//' za_arr_sanity_check(jl,jk,2) ='//TRIM(valstr)

            !!WRITE(valstr,'(G20.10)') za_arr_sanity_check(jl,jk,3)
            !!cmessage = TRIM(cmessage)//' za_arr_sanity_check(jl,jk,3) ='//TRIM(valstr)

            !!WRITE(valstr,'(G20.10)') za_arr_sanity_check(jl,jk,4)
            !!cmessage = TRIM(cmessage)//' za_arr_sanity_check(jl,jk,4) ='//TRIM(valstr)

            !!WRITE(valstr,'(G20.10)') zb_arr_sanity_check(jl,jk,1)
            !!cmessage = TRIM(cmessage)//' zb_arr_sanity_check(jl,jk,1) ='//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') zb_arr_sanity_check(jl,jk,2)
            !cmessage = TRIM(cmessage)//' zb_arr_sanity_check(jl,jk,2) ='//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') zb_arr_sanity_check(jl,jk,3)
            !cmessage = TRIM(cmessage)//' zb_arr_sanity_check(jl,jk,3) ='//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') zb_arr_sanity_check(jl,jk,4)
            !cmessage = TRIM(cmessage)//' zb_arr_sanity_check(jl,jk,4) ='//TRIM(valstr)

            !!WRITE(valstr,'(G20.10)') za_ARG(jl,jk,1)
            !!cmessage = TRIM(cmessage)//' za_ARG(jl,jk,1) ='//TRIM(valstr)

            !!WRITE(valstr,'(G20.10)') za_ARG(jl,jk,2)
            !!cmessage = TRIM(cmessage)//' za_ARG(jl,jk,2) ='//TRIM(valstr)

            !!WRITE(valstr,'(G20.10)') za_ARG(jl,jk,3)
            !!cmessage = TRIM(cmessage)//' za_ARG(jl,jk,3) ='//TRIM(valstr)

            !!WRITE(valstr,'(G20.10)') za_ARG(jl,jk,4)
            !!cmessage = TRIM(cmessage)//' za_ARG(jl,jk,4) ='//TRIM(valstr)

            !!WRITE(valstr,'(G20.10)') zb_ARG(jl,jk,1)
            !!cmessage = TRIM(cmessage)//' zb_ARG(jl,jk,1) ='//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') zb_ARG(jl,jk,2)
            !cmessage = TRIM(cmessage)//' zb_ARG(jl,jk,2) ='//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') zb_ARG(jl,jk,3)
            !cmessage = TRIM(cmessage)//' zb_ARG(jl,jk,3) ='//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') zb_ARG(jl,jk,4)
            !cmessage = TRIM(cmessage)//' zb_ARG(jl,jk,4) ='//TRIM(valstr)

            !icode = 1
            !CALL ereport(Modulename//':'//RoutineName, icode, cmessage)





            ! uncomment to inspect output
            !WRITE(valstr,'(G20.10)') nact(jl,jk)
            !cmessage = 'Reached here, calls parsec wrapper2; forcing stop. nact=' // TRIM(valstr) 
            !icode = 1
            !CALL ereport(Modulename//':'//RoutineName,icode,cmessage)

            ! uncomment to inspect output - debugging height_above_CB output stash.
            !WRITE(valstr,'(G20.10)') zheight_above_CB(jl,jk,jw)
            !cmessage = 'Reached here, calls parsec wrapper2; forcing stop. height above CB =' // TRIM(valstr)
            !icode = 1
            !CALL ereport(Modulename//':'//RoutineName,icode,cmessage)

            ! zero values for NaN nact output - remove and keep as NaNs so can see where errors occur
            !IF (nact(jl,jk) /= nact(jl,jk)) THEN
            !  zsmax(jl,jk)=0.0
            !  nact_per_mode(jl,jk,:)=0.0
            !  nact(jl,jk) = 0.0
            !  zsm(jl,jk,:) = 0.0
            !  zrc_out(jl,jk,:) = 0.0
            !  height_above_CB(jl,jk,jw) = 0.0
            !END IF

            ! uncomment to inspect output
            !WRITE(valstr,'(G20.10)') nact(jl,jk)
            !cmessage = 'Reached here, calls parsec wrapper2; forcing stop. nact=' // TRIM(valstr)
            !icode = 1
            !CALL ereport(Modulename//':'//RoutineName,icode,cmessage)

            ! Jamie testing - calc. regardless so can use zsm_ARG in conditional
            !IF (sanity_checking) THEN
              DO jmod=1, nmodes
                IF (mode(jmod) .AND. (modesol(jmod) == 1)) THEN
              !DO jmod=1, topmode
              !  IF (mode(jmod) .AND. (modesol(jmod) == 1 .OR. .NOT.            &
              !     l_fix_ukca_hygroscopicities_local)) THEN
                  IF (pn(jl,jk,jmod)   >zeps     .AND.                         &
                       prdry(jl,jk,jmod)>1.0e-9   .AND.                        &
                       za_ARG(jl,jk,jmod)   >zeps    .AND.                     &
                       zb_ARG(jl,jk,jmod)   >zeps        ) THEN  

                    zsm_ARG(jl,jk,jmod)=2.0/SQRT(zb_ARG(jl,jk,jmod)) *         &
                             (za_ARG(jl,jk,jmod)/                              &
                             (3.0*prdry(jl,jk,jmod)))**1.5
                  END IF
                END IF !mode
              END DO !jmod
            !END IF



            !! Check inputs
            !cmessage = 'inputs:'

            !!WRITE(valstr,'(G20.10)') scrit_sanity_check(jl,jk,1)
            !!cmessage = TRIM(cmessage)//' scrit_sanity_check(jl,jk,1) ='//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') scrit_sanity_check(jl,jk,2)
            !cmessage = TRIM(cmessage)//' scrit_sanity_check(jl,jk,2) ='//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') scrit_sanity_check(jl,jk,3)
            !cmessage = TRIM(cmessage)//' scrit_sanity_check(jl,jk,3) ='//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') scrit_sanity_check(jl,jk,4)
            !cmessage = TRIM(cmessage)//' scrit_sanity_check(jl,jk,4) ='//TRIM(valstr)

            !!WRITE(valstr,'(G20.10)') zsm_ARG(jl,jk,1)
            !!cmessage = TRIM(cmessage)//' zsm_ARG(jl,jk,1) ='//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') zsm_ARG(jl,jk,2)
            !cmessage = TRIM(cmessage)//' zsm_ARG(jl,jk,2) ='//TRIM(valstr)
            
            !WRITE(valstr,'(G20.10)') zsm_ARG(jl,jk,3)
            !cmessage = TRIM(cmessage)//' zsm_ARG(jl,jk,3) ='//TRIM(valstr)

            !WRITE(valstr,'(G20.10)') zsm_ARG(jl,jk,4)
            !cmessage = TRIM(cmessage)//' zsm_ARG(jl,jk,4) ='//TRIM(valstr)

            !icode = 1
            !CALL ereport(Modulename//':'//RoutineName, icode, cmessage)





          ELSE
            zsmax(jl,jk)=0.0
            tmp_height(jl,jk)=0.0
            nact_per_mode(jl,jk,:)=0.0
            nact(jl,jk) = 0.0
            zsm(jl,jk,:) = 0.0
            zrc_out(jl,jk,:) = 0.0
            zheight_above_CB(jl,jk,jw) = 0.0
            znactw(jl,jk,jw) = 0.0
            zsmaxw(jl,jk,jw) = 0.0

            nact_per_modew(jl,jk,jw,:) = 0.0
          END IF



        ELSE
          zsmax(jl,jk)=0.0
          tmp_height(jl,jk)=0.0
          nact_per_mode(jl,jk,:)=0.0
          nact(jl,jk) = 0.0
          zsm(jl,jk,:) = 0.0
          zrc_out(jl,jk,:) = 0.0
          zheight_above_CB(jl,jk,jw) = 0.0
          znactw(jl,jk,jw) = 0.0
          zsmaxw(jl,jk,jw) = 0.0

          nact_per_modew(jl,jk,jw,:) = 0.0
        END IF

        !Assigning zsmax to new variable to save out as diagnostic
        psmax2(jl,jk)=zsmax(jl,jk)
        
        
        
        !pheight_above_CB(jl,jk,jw) = zheight_above_CB(jl,jk,jw)
        !! Add this for now - clean up later
        !IF (.NOT. sanity_checking) THEN
        !  pnactw(jl,jk,jw) = znactw(jl,jk,jw)
        !END IF
        !psmaxw(jl,jk,jw) = zsmaxw(jl,jk,jw)
        ! uncomment to inspect output - debugging height_above_CB output stash.
        !WRITE(valstr,'(G20.10)') pheight_above_CB(jl,jk,jw)
        !cmessage = 'Reached here, calls parsec wrapper2; forcing stop. height above CB =' // TRIM(valstr)
        !icode = 1
        !CALL ereport(Modulename//':'//RoutineName,icode,cmessage)

      END DO ! jl
    END DO ! jk

    zndtopm(:,:,:,jw)= 0.0
    zndbotm(:,:,:,jw)= 0.0
    zndtop(:,:,jw)   = 0.0
    zndbot(:,:,jw)   = 0.0

    DO jk=1, klev
      DO jl=1, kbdim

        zwpwdw = 0.0

        ! Calculate p(w)*dw
        zpwdw=pwpdf(jl,jk,jw)*pwbin(jl,jk,jw)
        !WRITE(umMessage,'(A,I0,A,I0,A,F0.5)')                                  &
        !  'RW: zwpwdw(',jl,',',jk,')= ',  zwpwdw
        !CALL umPrint(umMessage,src='ukca_parsec')
        ! Calculate w*p(w)*dw
        zwpwdw= pwarr(jl,jk,jw)*zpwdw
        IF (zwpwdw < zeps .AND. Printstatus == prstatus_diag) THEN
          WRITE(umMessage,'(A,I0,A,I0,A,F0.5)')                                  &
            'RW: zwpwdw(',jl,',',jk,')= ',  zwpwdw
          CALL umPrint(umMessage,src='ukca_parsec')
          WRITE(umMessage,'(A,I0,A,I0,A,I0,A,F0.5)')                             &
            'RW: pwpdf(',jl,',',jk,',',jw,')=  ', pwpdf(jl,jk,jw)
          CALL umPrint(umMessage,src='ukca_parsec')
          WRITE(umMessage,'(A,I0,A,I0,A,I0,A,F0.5)')                             &
            'RW: pwbin(',jl,',',jk,',',jw,')=  ', pwbin(jl,jk,jw)
          CALL umPrint(umMessage,src='ukca_parsec')
          WRITE(umMessage,'(A,I0,A,I0,A,I0,A,F0.5)')                             &
            'RW: pwarr(',jl,',',jk,',',jw,')=  ', pwarr(jl,jk,jw)
          CALL umPrint(umMessage,src='ukca_parsec')
        END IF

        ! Additional guard
        IF (.NOT. sanity_checking) THEN
          pnactw(jl,jk,jw) = 0.0
        END IF


        ! modecount = 1
        DO jmod=1, nmodes
          zrc_ARG = 0.0
          zerf_ratio_ARG = 0.0
          IF (mode(jmod) .AND. (modesol(jmod) == 1)) THEN
            !IF (psmax2(jl,jk)          >zeps  .AND.                              &
            !  pn(jl,jk,jmod)        >zeps  .AND.                                 &
            !  prdry(jl,jk,jmod)     >1.0e-9  ) THEN
            !  ! FIX ME: add zsm(jl,jk,jmod)       >zeps ??

            IF (psmax2(jl,jk)          >zeps  .AND.                              &
                 zsm_ARG(jl,jk,jmod)       >zeps  .AND.                          &
                 pn(jl,jk,jmod)        >zeps  .AND.                              &
                 prdry(jl,jk,jmod)     >1.0e-9  ) THEN

              ! PARSEC already calculate # activated particles so just use that
              !zcdnc(jl,jk,jw) = nact(jl,jk) ! needs to sum modes that match criteria
              zcdnc(jl,jk,jw) = zcdnc(jl,jk,jw) + nact_per_mode(jl,jk,jmod)
                
              ! Calculate top integral for expected value of CDNC for each mode
              ! over the whole pdf of w, weighted by w:
              zndtopm(jl,jk,jmod,jw) = nact_per_mode(jl,jk,jmod)*zpwdw


              IF (sanity_checking) THEN
                ! Abdul-Razzak et al.
                !zrc_ARG = prdry(jl,jk,jmod)*(zsm_ARG(jl,jk,jmod)/                          &
                !                         psmax2(jl,jk))**(2.0/3.0)
                
                zrc_ARG = prdry(jl,jk,jmod)*(zsm_ARG(jl,jk,jmod)/                          &
                                          zsmaxw(jl,jk,jw))**(2.0/3.0)

                ! Jamie test using zscrit output from PARSEC-GT
                !zrc_ARG = prdry(jl,jk,jmod)*(scrit_sanity_check(jl,jk,jmod)/                &
                !                          zsmaxw(jl,jk,jw))**(2.0/3.0)



                !--- 3.2) Calculate the total number of activated droplets
                !         larger than the critical radii for each mode
                zerf_ratio_ARG=LOG(zrc_ARG/prdry(jl,jk,jmod))/SQRT(2.0)/LOG(sigmag(jmod))
                zcdnc_ARG(jl,jk,jw)=zcdnc_ARG(jl,jk,jw) + 0.5*pn(jl,jk,jmod)*              &
                                 (1-umErf(zerf_ratio_ARG))
                !! Fill the output pnactw array
                !pnactw(jl,jk,jw) = zcdnc_ARG(jl,jk,jw)
              END IF
        
              ! Jamie - try here. Should then be consistent with when ARG activates?
              IF (.NOT. sanity_checking) THEN
                pnactw(jl,jk,jw) = pnactw(jl,jk,jw) + nact_per_modew(jl,jk,jw,jmod)
              END IF

              !IF (sanity_checking) THEN
              !  ! Fill the output pnactw array
              !  pnactw(jl,jk,jw) = zcdnc_ARG(jl,jk,jw)
              !END IF



            END IF
            ! Calculate bottom integral for
            ! expected value of CDNC for each mode
            ! over the whole pdf of w, weighted by w:
            zndbotm(jl,jk,jmod,jw) = zpwdw
          END IF !mode
          ! modecount=modecount+1
        END DO ! jmod
       
        IF (sanity_checking) THEN 
          ! Fill the output pnactw array
          pnactw(jl,jk,jw) = zcdnc_ARG(jl,jk,jw)
        END IF


        ! Calculate top and bottom integrals for expected value of CDNC
        ! over the pdf of w, weighted by w:
        zndtop(jl,jk,jw) = zcdnc(jl,jk,jw)*zpwdw
        zndbot(jl,jk,jw) = zpwdw

        !output the pdf weighted mean of the critical radius
        zrc_av(jl,jk,:) = zrc_av(jl,jk,:)+zrc_out(jl,jk,:)*pwpdf(jl,jk,jw)*(1.0/sum(pwpdf(jl,jk,:)))

        !TODO: are we interested in outputting the rcrit as well?

        !output the pdf weighted mean of the max supersaturation
        psmax(jl,jk) = psmax(jl,jk)+psmax2(jl,jk)*pwpdf(jl,jk,jw)*(1.0/SUM(pwpdf(jl,jk,:)))

        ! Move packing of output variables to down here to match ARG code - should give same result
        pheight_above_CB(jl,jk,jw) = zheight_above_CB(jl,jk,jw)
        

        !IF (zw > zeps         .AND.                                              &
        !  pcldflag(jl,jk)==1  .AND.                                              & !NOTE: only scheme if we have a cloudy level
        !  pqm1(jl,jk)>zeps    .AND.                                              &
        !  ptm1(jl,jk)>cthomi       ) THEN

        !  ! Check outputs
        !  cmessage = 'outputs:'

        !  WRITE(valstr,'(G20.10)') znactw(jl,jk,jw)
        !  cmessage = TRIM(cmessage)//' znactw(jl,jk,jw) = '//TRIM(valstr)

        !  WRITE(valstr,'(G20.10)') nact(jl,jk)
        !  cmessage = TRIM(cmessage)//' nact(jl,jk) = '//TRIM(valstr)

        !  WRITE(valstr,'(G20.10)') SUM(nact_per_mode(jl,jk,:))
        !  cmessage = TRIM(cmessage)//' SUM(nact_per_mode(jl,jk,:)) = '//TRIM(valstr)

        !  WRITE(valstr,'(G20.10)') SUM(nact_per_modew(jl,jk,jw,:))
        !  cmessage = TRIM(cmessage)//' SUM(nact_per_modew(jl,jk,jw,:)) = '//TRIM(valstr)

        !  icode = 1
        !  CALL ereport(Modulename//':'//RoutineName, icode, cmessage)
        !END IF


        !! Remove for testing - add back later
        !IF (.NOT. sanity_checking) THEN
        !  pnactw(jl,jk,jw) = znactw(jl,jk,jw)
        !END IF
        psmaxw(jl,jk,jw) = zsmaxw(jl,jk,jw)

        !! Jamie - try here. Should then be consistent with when ARG activates?
        !DO jmod=1, nmodes
        !  IF (mode(jmod) .AND. (modesol(jmod) == 1)) THEN
        !    IF (psmax2(jl,jk)          >zeps  .AND.                              &
        !         zsm_ARG(jl,jk,jmod)       >zeps  .AND.                          &
        !         pn(jl,jk,jmod)        >zeps  .AND.                              &
        !         prdry(jl,jk,jmod)     >1.0e-9  ) THEN
        !      IF (.NOT. sanity_checking) THEN
        !        pnactw(jl,jk,jw) = pnactw(jl,jk,jw) + nact_per_mode(jl,jk,jmod)
        !      END IF
        !    END IF
        !  END IF
        !END DO

      END DO ! jl
    END DO ! jk
  END DO
  !$OMP END DO
  !$OMP END PARALLEL
  
  ! uncomment to inspect output - debugging height_above_CB output stash.
  !WRITE(valstr,'(G20.10)') SUM(pheight_above_CB)
  !cmessage = 'Reached here, calls parsec wrapper2; forcing stop. SUM(height above CB) =' // TRIM(valstr)
  !icode = 1
  !CALL ereport(Modulename//':'//RoutineName,icode,cmessage)



  ! For the output arrays from the DO loop above, sum over all nwbins
  ! and store summation in (...,1) of each array. The order of summation
  ! alters results, and so this cannot be done within the OpenMP DO loop
  ! above.
  !$OMP PARALLEL DEFAULT(NONE)                                                   &
  !$OMP PRIVATE(jmod, jk, jl, jw)                                                &
  !$OMP SHARED(kbdim, klev, nwbins, mode, modesol,                               &
  !$OMP        zndbot, zndbotm, zndtop, zndtopm)
  DO jw=2,nwbins
    DO jmod=1, nmodes
      IF ((mode(jmod) .AND. modesol(jmod) == 1) ) THEN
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
        IF (mode(jmod) .AND. (modesol(jmod)==1)) THEN
          IF (zndbotm(jl,jk,jmod,1) < zeps) THEN
            ! Initialise to zero and print warning
            IF (PrintStatus == Prstatus_diag) THEN
              WRITE(umMessage,'(A)') 'PARSEC_Activate: zndbotm < zeps'
              CALL umPrint(umMessage,src='ukca_parsec')
              WRITE(umMessage,'(A,3I4,E15.6)') 'jl,jk,jmod,zndbotm= ',           &
                jl, jk, jmod, zndbotm(jl,jk,jmod,1)
              CALL umPrint(umMessage,src='ukca_parsec')
            END IF
            pcdncactm(jl,jk,jmod) = 0.0
          ELSE
            pcdncactm(jl,jk,jmod) = zndtopm(jl,jk,jmod,1) / zndbotm(jl,jk,jmod,1)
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
          CALL umPrint(umMessage,src='ukca_parsec')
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

!END IF

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)

RETURN
END SUBROUTINE ukca_parsec


!-----------------------------------------------------------
! SUMMARY:
!          wrapper to minimise duplication of parsec calls
SUBROUTINE parsec_wrapper2(zw, pn, ptm1, papm1, zmasssum, pxtm1_fix, ncp, &
                            UKCA2PARSECmap, prdry, sigmag, &
                            zsmax, nact_per_mode, nact, zsm, zrc_out, tmp_height, nat, &
                            zsm_sanity_check, za_sanity_check, zb_sanity_check)
!SUBROUTINE parsec_wrapper2(zw, pn, ptm1, papm1, zmasssum, pxtm1_fix, ncp, &
!                            UKCA2PARSECmap, prdry, sigmag, &
!                            zsmax, nact_per_mode, nact, zsm, zrc_out, zheight_above_CB)

  USE mo_parsec_interface, ONLY: parsec_wrapper
  USE ukca_mode_setup,     ONLY: nmodes
  USE mo_parsec_types,     ONLY: parsec_outputs

  IMPLICIT NONE

  REAL, INTENT(IN) :: zw
  REAL, INTENT(IN) :: pn(nmodes)
  REAL, INTENT(IN) :: ptm1
  REAL, INTENT(IN) :: papm1
  REAL, INTENT(IN) :: zmasssum(nmodes)
  REAL, INTENT(IN) :: pxtm1_fix(nmodes,ncp)
  INTEGER, INTENT(IN) :: ncp
  INTEGER, INTENT(IN) :: UKCA2PARSECmap(6,2)
  REAL, INTENT(IN) :: prdry(nmodes)
  REAL, INTENT(IN) :: sigmag(nmodes)

  INTEGER, INTENT(IN) :: nat

  REAL, INTENT(OUT) :: zsmax
  REAL, INTENT(OUT) :: nact_per_mode(4)
  REAL, INTENT(OUT) :: nact
  REAL, INTENT(OUT) :: zsm(nmodes)
  REAL, INTENT(OUT) :: zrc_out(nmodes)
  REAL, INTENT(OUT) :: tmp_height
  !REAL, INTENT(OUT) :: zheight_above_CB
  !REAL, INTENT(INOUT) :: ssmax_height

  ! Jamie adding a, b, and scrit diags for debugging
  REAL, INTENT(OUT) :: zsm_sanity_check(4)
  REAL, INTENT(OUT) :: za_sanity_check(4)
  REAL, INTENT(OUT) :: zb_sanity_check(4)

  REAL :: num_aerosols(4)
  REAL :: MFs1(7), MFs2(7), MFs3(7), MFs4(7)
  TYPE(parsec_outputs) :: outputs_from_parsec
  INTEGER :: UKCA_mappedint, PARSEC_mappedint
  INTEGER :: jcp

  REAL :: pxtm1_1(7)
  REAL :: pxtm1_2(7)
  REAL :: pxtm1_3(7)
  REAL :: pxtm1_4(7)

  ! Jamie, zero debugging arrs
  zsm_sanity_check(:) = 0.0
  za_sanity_check(:) = 0.0
  zb_sanity_check(:) = 0.0

  pxtm1_1(:) = 0.0
  pxtm1_2(:) = 0.0
  pxtm1_3(:) = 0.0
  pxtm1_4(:) = 0.0

  num_aerosols(1)=pn(1)
  num_aerosols(2)=pn(2)
  num_aerosols(3)=pn(3)
  num_aerosols(4)=pn(4)

  ! set up the mass fractions for PARSEC, get things into a neat order
  ! zero mass fraction vectors
  MFs1(:) = 0.0; MFs2(:) = 0.0; MFs3(:) = 0.0; MFs4(:) = 0.0
  DO jcp = 1,ncp !we are skipping the last element here as it is the secondary organics
    UKCA_mappedint = UKCA2PARSECmap(jcp,1)
    PARSEC_mappedint = UKCA2PARSECmap(jcp,2)
    !MFs1(PARSEC_mappedint) = pxtm1_fix(1,UKCA_mappedint)    ! Nucleation soluble mode
    !MFs2(PARSEC_mappedint) = pxtm1_fix(2,UKCA_mappedint)    ! Aitken soluble mode
    !MFs3(PARSEC_mappedint) = pxtm1_fix(3,UKCA_mappedint)    ! Accumulation soluble mode
    !MFs4(PARSEC_mappedint) = pxtm1_fix(4,UKCA_mappedint)    ! Coarse soluble mode

    MFs1(PARSEC_mappedint) = MFs1(PARSEC_mappedint) + pxtm1_fix(1,UKCA_mappedint)
    MFs2(PARSEC_mappedint) = MFs2(PARSEC_mappedint) + pxtm1_fix(2,UKCA_mappedint)
    MFs3(PARSEC_mappedint) = MFs3(PARSEC_mappedint) + pxtm1_fix(3,UKCA_mappedint)
    MFs4(PARSEC_mappedint) = MFs4(PARSEC_mappedint) + pxtm1_fix(4,UKCA_mappedint)

  END DO

  !! Jamie - bit of a bodge - above overwrites organics with soa. Add back organics here.
  !MFs1(4) = MFs1(4) + pxtm1_fix(1,3)
  !MFs2(4) = MFs2(4) + pxtm1_fix(2,3)
  !MFs3(4) = MFs3(4) + pxtm1_fix(3,3)
  !MFs4(4) = MFs4(4) + pxtm1_fix(4,3)

  pxtm1_1(:) = MFs1(:)
  pxtm1_2(:) = MFs2(:)
  pxtm1_3(:) = MFs3(:)
  pxtm1_4(:) = MFs4(:)

  ! mass fractions add up to 1
  MFs1(:) = MFs1(:) / SUM(MFs1(:))
  MFs2(:) = MFs2(:) / SUM(MFs2(:))
  MFs3(:) = MFs3(:) / SUM(MFs3(:))
  MFs4(:) = MFs4(:) / SUM(MFs4(:))

  ! now feed everything in to parsec_wrapper
  CALL parsec_wrapper(ptm1,papm1, zw, 5000.0, &
                      [num_aerosols(1), prdry(1)*1e6, sigmag(1)], &
                      [num_aerosols(2), prdry(2)*1e6, sigmag(2)], &
                      [num_aerosols(3), prdry(3)*1e6, sigmag(3)], &
                      [num_aerosols(4), prdry(4)*1e6, sigmag(4)], &
                      MFs1(:), MFs2(:), MFs3(:), MFs4(:),         &
                      outputs_from_parsec, nat, pxtm1_1(:),       &
                      pxtm1_2(:), pxtm1_3(:), pxtm1_4(:))

  ! pack ready to return
  tmp_height = outputs_from_parsec%altitude_above_cb
  !zheight_above_CB = outputs_from_parsec%altitude_above_cb
  zsmax = outputs_from_parsec%ssmax
  nact_per_mode(:) = outputs_from_parsec%nact(1:4,3)
  !nact_per_mode(:) = outputs_from_parsec%nact(1:4,2)
  nact = outputs_from_parsec%nact(4+1,3)
  !nact = outputs_from_parsec%nact(4+1,2)
  ! see https://github.com/UoE-ACC/PARSEC/blob/main/readme/activation_criteria.md
  ! for activation criteria details - including indexing. 
  zsm=0.0
  zsm(1:4) = outputs_from_parsec%minimum_activated_scrit(:)     !TODO: sanity check this
  zrc_out=0.0
  zrc_out(1:4) = outputs_from_parsec%minimum_activated_rcrit(:) !TODO: sanity check this

  ! Jamie , pack with debugging outputs
  zsm_sanity_check(1:nat) = outputs_from_parsec%scrit_sanity_check(:)
  za_sanity_check(1:nat) = outputs_from_parsec%za_diags(:)
  zb_sanity_check(1:nat) = outputs_from_parsec%zb_diags(:)

END SUBROUTINE parsec_wrapper2

END MODULE ukca_parsec_mod






