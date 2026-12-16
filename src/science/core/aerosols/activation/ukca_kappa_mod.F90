! *****************************COPYRIGHT*******************************
!
! ?
!
! *****************************COPYRIGHT*******************************
!
! Description: Module containing subroutine for the calculation of Kappa for
!              droplet activation parameterisations. (This subroutine was
!              adapted/modified from ECHAM-HAM, m7_kappa: Declan O'Donnell,
!              MPI-M, 2008) by Daniel Partridge & Zak Kipling (Uni Ox)
!
! UKCA is a community model supported by The Met Office and
! NCAS, with components initially provided by The University of
! Cambridge, University of Leeds and The Met Office. See
! www.ukca.ac.uk
!
! Current Code Owner: Please refer to the UM file CodeOwners.txt
! This file belongs in section: UKCA
!
! Code Description:
!   Language:  FORTRAN 90 (formatted)
!
! ######################################################################

MODULE UKCA_KAPPA_MOD

USE parkind1, ONLY: jprb, jpim

IMPLICIT NONE


CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName = 'UKCA_KAPPA_MOD'

PUBLIC kappa

INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
REAL(KIND=jprb)               :: zhook_handle

CONTAINS

! kappa implements the parameterisation of the hygroscopic
! growth of aerosols, as measured by the growth factor (gf), as a
! function of  the hygroscopicity parameter kappa and
! the ambient temperature and relative humidity. Source:
!
! A single parameter representation of hygroscopic growth and cloud
! condensation nucleus activity.
! M.D. Petters and S.M. Kreidenweis
! ACP 7, 1961-1971, 2007
!
! Note, using the growth factor the wet median radius and water
! uptake of the mode can be calculated. This should be added for
! consistency (see ECHAM-HAM code for more details).
SUBROUTINE kappa(kbdim, model_levels, pxtm1, glomap_variables_local, zkappa)
USE umPrintMgr,      ONLY: umPrint
USE yomhook,         ONLY: lhook, dr_hook
USE ukca_mode_setup, ONLY: nmodes, glomap_variables_type

INTEGER, INTENT(IN) :: kbdim            ! grid parameters
INTEGER, INTENT(IN) :: model_levels     ! grid parameters
TYPE(glomap_variables_type), TARGET, INTENT(IN) :: glomap_variables_local
REAL, INTENT(IN)  :: pxtm1(kbdim,model_levels,nmodes,glomap_variables_local%ncp)  ! aerosol tracers mass mixing ratio
REAL, INTENT(OUT) :: zkappa(kbdim,model_levels,nmodes)     ! hygroscopicity factor

!--- local variables
REAL :: zdrymass(kbdim,model_levels,nmodes)                  ! volume of dry hygroscopic material
REAL :: zdryvol(kbdim,model_levels,nmodes)                   ! volume of total dry material
REAL :: zvolh(kbdim,model_levels,nmodes)                     ! volume of hygroscopic material
REAL :: zmass, zdensity, zvolume

INTEGER :: jk, jl, jmod, jcp                        ! loop counters

REAL, PARAMETER :: cdconv  = 1.E-3                   ! density conversion from kg m-3 to g cm-3
REAL, PARAMETER :: cminvol = 1.E-23                  ! threshold for aerosol volume

! Caution - pointers to TYPE glomap_variables%
!           have been included here to make the code easier to read
!           take care when making changes involving pointers
INTEGER, POINTER :: ncp
REAL,    POINTER :: rhocomp(:)
REAL,    POINTER :: kappacomp(:)
LOGICAL, POINTER :: mode(:)
LOGICAL, POINTER :: component(:,:)
INTEGER, POINTER :: modesol(:)

CHARACTER(LEN=*), PARAMETER :: RoutineName='KAPPA'

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

! Caution - pointers to TYPE glomap_variables%
!           have been included here to make the code easier to read
!           take care when making changes involving pointers
ncp       => glomap_variables_local%ncp
rhocomp   => glomap_variables_local%rhocomp
kappacomp => glomap_variables_local%kappacomp
mode      => glomap_variables_local%mode
component => glomap_variables_local%component
modesol   => glomap_variables_local%modesol

!--- executable procedure

!---initialisations
zdrymass(:,:,:) = 0.0
zdryvol(:,:,:) = 0.0
zvolh(:,:,:) = 0.0
zkappa(:,:,:) = 0.0


DO jmod=1,nmodes
  IF (mode(jmod)) THEN
    IF (modesol(jmod) /= 0) THEN

      DO jcp=1,ncp
        IF (component(jmod,jcp)) THEN

          zdensity = cdconv * rhocomp(jcp)

          DO jk=1,model_levels
            DO jl=1,kbdim

              zmass = pxtm1(jl,jk,jmod,jcp)
              zvolume = zmass / zdensity
              zdrymass(jl,jk,jmod) = zdrymass(jl,jk,jmod) + zmass

              zdryvol(jl,jk,jmod) = zdryvol(jl,jk,jmod) + zvolume

              IF (kappacomp(jcp) > 0.) THEN
                zvolh(jl,jk,jmod) = zvolh(jl,jk,jmod) + zvolume
              END IF
            END DO
          END DO

        END IF !component
      END DO !jcp

!     IF (kappacomp(jcp) > 0.) THEN !MY bugfix

      DO jcp=1,ncp

        IF (kappacomp(jcp) > 0.) THEN !MY bugfix

          IF (component(jmod,jcp)) THEN

            zdensity = cdconv * rhocomp(jcp)

            DO jk=1,model_levels
              DO jl=1,kbdim
                IF (zvolh(jl,jk,jmod) > cminvol) THEN
                  zkappa(jl,jk,jmod) = zkappa(jl,jk,jmod) + &
                                        kappacomp(jcp) * &
                                        (pxtm1(jl,jk,jmod,jcp)/zdensity) / &
                                        zdryvol(jl,jk,jmod)
                END IF
              END DO
            END DO

          END IF !component

        END IF !kappacomp !MY bugfix

      END DO !jcp
      !END IF !kappacomp !MY bugfix
    END IF !modesol
  END IF !mode
END DO !jmod


END SUBROUTINE kappa


END MODULE UKCA_KAPPA_MOD

