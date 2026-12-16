! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: Diagnostics for cloud optical properties.
!                              Dynamically calculates cloud optical properties,
!                              such as aerosol optical thickness (this can be
!                              adapted in the model) at two wavelengths and
!                              the Angstrom exponent.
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
!>
MODULE mo_parsec_rad

  USE mo_parsec_constants,        ONLY: pi, dpi, asm, refractive_index, rd_activ
  USE mo_parsec_commons,          ONLY: naer, nact_criteria, &
                                        naer_p1, naer_p2, naer_p3
  USE mo_parsec_kind,             ONLY: wp
  USE mo_parsec_misc,             ONLY: file_length, int2str, is_ascending, &
                                        error_message, warning_message
  USE mo_parsec_iostreams,        ONLY: fname_wavelengths, &
                                        fname_wavelengths_kingair, &
                                        fname_wavelengths_ukesm1, &
                                        fname_wavelengths_activate, &
                                        chantmp, std_err, std_out
  USE mo_parsec_types,            ONLY: opticals, setup, bubble, diagnostics
  USE mo_parsec_kohler,           ONLY: calculate_activated_fraction
  USE mo_parsec_readins,          ONLY: in_wavelengths

  USE errormessagelength_mod, ONLY: errormessagelength
  USE ereport_mod, ONLY: ereport
  USE umPrintMgr, ONLY: umPrint, umMessage

  IMPLICIT NONE

  CHARACTER(LEN=errormessagelength) :: cmessage
  CHARACTER(len=*), PARAMETER, PRIVATE :: module_name = 'mo_parsec_rad'
  INTEGER :: icode

  LOGICAL, PARAMETER :: bool_write = .FALSE.

  !-------------------------------------
  ! Declare SUBROUTINEs as PUBLIC/PRIVATE
  PUBLIC :: integrate_opticals
  ! PRIVATE ::


  !-----------------------------------------------------------------------------
  CONTAINS
  !-----------------------------------------------------------------------------


  !-----------------------------------------------------------------------------
  !> Define variables and arrays related to rebinning.
  IMPURE SUBROUTINE define_rad(initwav, num_wavelengths, OP)
    INTEGER, INTENT(IN) :: initwav
    INTEGER, INTENT(OUT) :: num_wavelengths
    TYPE(opticals), INTENT(OUT) :: OP

    INTEGER :: it1
    CHARACTER(len=120) :: fname

    CHARACTER(len=*), PARAMETER :: routine_name = 'define_rad'

    !-----------------------------------
    ! Step 1: Set which file to use, and print info message

    !-----------------------------------
    ! Step 2: get file length
    ! num_wavelengths = file_length( TRIM(fname) )
    num_wavelengths = size(in_wavelengths)
    IF (bool_write) THEN
      IF (num_wavelengths.lt.2) THEN
        WRITE(umMessage,FMT='(a)') 'Two or more wavelengths must be defined'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'defining radiation consts failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
    END IF


    !-----------------------------------
    ! Step 3: allocate wavelengths
    IF (.NOT. ALLOCATED(OP%wavelengths)) ALLOCATE( OP%wavelengths(num_wavelengths) )
    IF (bool_write) WRITE(std_out,FMT='(a)') 'Wavelengths allocated'


    !-----------------------------------
    ! Step 4: read in to wavelengths vector
    OP%wavelengths(:) = in_wavelengths


    !-----------------------------------
    ! Step 5: perform checks
    ! Step 5a: check that all wavelengths are positive
    IF (bool_write) THEN
      IF ( any(OP%wavelengths .lt. 0.0_wp) ) THEN
        WRITE(umMessage,FMT='(a)') 'Wavelengths must all be positive'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = '5a failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
    END IF

    ! Step 5b: check that wavelengths are in ascending order
    IF (bool_write) THEN
      IF ( is_ascending(OP%wavelengths) .neqv. .TRUE.) THEN
        WRITE(umMessage,FMT='(a)') 'wavelengths invalid, wavelengths must be put in ascending order'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = '5b failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
    END IF


    !-----------------------------------
    IF (bool_write) WRITE(std_out,FMT='(a)') 'Wavelengths read in successfully'


    !-----------------------------------
    ! Now deal with other arrays
    !-----------------------------------

    ! Step 1: Allocate arrays now that we know nwl (number of wavelengths)
    IF (.NOT. ALLOCATED( OP%tau       )) ALLOCATE( OP%tau(naer_p3,num_wavelengths)                 )
    IF (.NOT. ALLOCATED( OP%tau00     )) ALLOCATE( OP%tau00(naer_p3,num_wavelengths)               )
    IF (.NOT. ALLOCATED( OP%tau_act   )) ALLOCATE( OP%tau_act(naer_p3,nact_criteria,num_wavelengths)    )
    IF (.NOT. ALLOCATED( OP%tau_act00 )) ALLOCATE( OP%tau_act00(naer_p3,nact_criteria,num_wavelengths)  )
    IF (.NOT. ALLOCATED( OP%tau_int   )) ALLOCATE( OP%tau_int(naer_p1,nact_criteria,num_wavelengths)    )
    IF (.NOT. ALLOCATED( OP%tau_int00 )) ALLOCATE( OP%tau_int00(naer_p1,nact_criteria,num_wavelengths)  )
    IF (.NOT. ALLOCATED( OP%COD       )) ALLOCATE( OP%COD(naer_p3,num_wavelengths)                 )
    IF (.NOT. ALLOCATED( OP%COD_act   )) ALLOCATE( OP%COD_act(naer_p3,nact_criteria,num_wavelengths)    )
    IF (.NOT. ALLOCATED( OP%COD_int   )) ALLOCATE( OP%COD_int(naer_p1,nact_criteria,num_wavelengths)    )
    IF (.NOT. ALLOCATED( OP%albedo    )) ALLOCATE( OP%albedo(naer_p3,num_wavelengths)              )
    IF (.NOT. ALLOCATED( OP%albedo_act)) ALLOCATE( OP%albedo_act(naer_p3,nact_criteria,num_wavelengths) )
    IF (.NOT. ALLOCATED( OP%albedo_int)) ALLOCATE( OP%albedo_int(naer_p1,nact_criteria,num_wavelengths) )

    IF (bool_write) WRITE(std_out,FMT='(a)') 'Radiation arrays allocated'

    !-----------------------------------
    ! Step 2: Zero arrays as appropriate
    OP%tau          = 0.0_wp
    OP%tau00        = 0.0_wp
    OP%tau_act      = 0.0_wp
    OP%tau_act00    = 0.0_wp
    OP%tau_int      = 0.0_wp
    OP%tau_int00    = 0.0_wp
    OP%COD          = 0.0_wp
    OP%COD_act      = 0.0_wp
    OP%COD_int      = 0.0_wp
    OP%albedo       = 0.0_wp
    OP%albedo_act   = 0.0_wp
    OP%albedo_int   = 0.0_wp
    OP%aexp         = 0.0_wp
    OP%aexp_act     = 0.0_wp
    OP%aexp_int     = 0.0_wp

    !-----------------------------------

    RETURN

  END SUBROUTINE define_rad


  !-----------------------------------------------------------------------------
  !> Integrate to find optical properties, cloud optical depth, albedo.
  !! This calculates the full versions, activated only, and interstitial only.
  IMPURE SUBROUTINE integrate_opticals(S, B, OP, DI, dz)
    TYPE(setup), INTENT(IN) :: S
    TYPE(bubble), INTENT(IN) :: B
    TYPE(opticals), INTENT(INOUT) :: OP
    TYPE(diagnostics), INTENT(INOUT) :: DI
    REAL(wp), INTENT(IN) :: dz                              !< depth [m]

    CHARACTER(len=*), PARAMETER :: routine_name = 'integrate_opticals'

    !-----------------------------------
    ! Calculate new tau, tau_act, tau_int values
    CALL calctau(S, B%fa, B%rd, B%fa_coa, B%rd_coa, B%rhoa, OP%wavelengths, OP%tau, OP%tau_act, OP%tau_int)

    !-----------------------------------
    ! Calculate cloud optical depths
    OP%COD = OP%COD + dz*(OP%tau+OP%tau00)/2.0_wp                        !trapezium rule integration
    OP%COD_act = OP%COD_act + dz*(OP%tau_act+OP%tau_act00)/2.0_wp        !trapezium rule integration
    OP%COD_int = OP%COD_int + dz*(OP%tau_int+OP%tau_int00)/2.0_wp        !trapezium rule integration

    !-----------------------------------
    ! Cloud albedo Bohren 1987 [dimensionless]
    OP%albedo = (1.0_wp-asm) * OP%COD / ( 2.0_wp+(1.0_wp-asm)*OP%COD )
    OP%albedo_act = (1.0_wp-asm) * OP%COD_act / ( 2.0_wp+(1.0_wp-asm)*OP%COD_act )
    OP%albedo_int = (1.0_wp-asm) * OP%COD_int / ( 2.0_wp+(1.0_wp-asm)*OP%COD_int )

    !-----------------------------------
    ! Calculate aexp
    WHERE (OP%COD(:,1).gt.0.0_wp)
      OP%aexp = log(OP%COD(:,2)/OP%COD(:,1)) / log(OP%wavelengths(1)/OP%wavelengths(2))
    END WHERE
    WHERE (OP%COD_act(:,:,1).gt.0.0_wp)
      OP%aexp_act = log(OP%COD_act(:,:,2)/OP%COD_act(:,:,1)) / log(OP%wavelengths(1)/OP%wavelengths(2))
    END WHERE
    WHERE (OP%COD_int(:,:,1).gt.0.0_wp)
      OP%aexp_int = log(OP%COD_int(:,:,2)/OP%COD_int(:,:,1)) / log(OP%wavelengths(1)/OP%wavelengths(2))
    END WHERE

    !-----------------------------------

    RETURN

    CONTAINS

   !---------------------------------------------------------------------------
    !! Used in calculating cloud optical depth, in integrate_opticals.
    !! Cannot bse used to calculate cloud optical depth on its own.
    !! This radiation code is built using van de Hulst H. C.: Light
    !! scattering by small particles, *Quarterly Journal of the Royal
    !! Meteorological Society*, 84, 360, 0035-9009, 1958.
    !! https://doi.org/10.1002/qj.49708436025, Section 11
    IMPURE SUBROUTINE calctau(S, fa, rd, fa_coa, rd_coa, rhoa, wavelengths, tau, tau_act, tau_int)
      TYPE(setup), INTENT(IN) :: S
      REAL(wp), INTENT(IN)  :: fa(naer,S%na)                !< aerosol number concentration for each bin and type [particles g_air-1]
      REAL(wp), INTENT(IN)  :: rd(naer,S%na)                !< wet aerosol radius for each bin and type [m]
      REAL(wp), INTENT(IN)  :: fa_coa(S%na_coa)             !< number concentration of precipitation sized drops [particles g_air-1]
      REAL(wp), INTENT(IN)  :: rd_coa(S%na_coa)             !< wet radius of precipitation sized drops [m]
      REAL(wp), INTENT(IN)  :: rhoa                         !< density of air [g m-3]
      REAL(wp), INTENT(IN)  :: wavelengths(S%nwl)
      REAL(wp), INTENT(OUT) :: tau(naer_p3,S%nwl)              !< Similar to cloud optical depth, but is more like COD*dz, at time=current (across activated and interstitial droplets),
                                                            !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols,
                                                            !! naer+2: coalesced drops, naer+3: total across coalesced drops and all other drops
      REAL(wp), INTENT(OUT) :: tau_act(naer_p3,nact_criteria,S%nwl) !< Similar to cloud optical depth (activated droplets only), but is more like COD*dz, at time=current
                                                            !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols,
                                                            !! naer+2: coalesced drops, naer+3: total across coalesced drops and all other drops.
                                                            !! Given for each of the activation criteria.
      REAL(wp), INTENT(OUT) :: tau_int(naer_p1,nact_criteria,S%nwl) !< Similar to cloud optical depth (interstitial), but is more like COD*dz, at time=current
                                                            !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols
                                                            !! Given for each of the activation criteria.

      REAL(wp) :: zchi, zrho, zqf, zsig, tau_addition            !< intermediates
      REAL(wp) :: fraction_unactivated(naer,S%na,nact_criteria)  !< fraction of particles unactivated
      INTEGER :: jt, ja, jw, criteria


      !---------------------------------
      ! Zero things
      tau_act=0.0_wp
      tau_int=0.0_wp
      tau=0.0_wp

      !---------------------------------
      ! Get activated fraction
      CALL calculate_activated_fraction(S, B, DI)
      fraction_unactivated = 1.0_wp - DI%fraction_activated

      !---------------------------------
      ! Calculating various tau
      DO jw = 1, S%nwl
        DO jt = 1, S%nat
          DO ja = 1, S%na

            zchi = dpi*rd(jt,ja)/wavelengths(jw)  !zchi=x in Hulst
            zrho = 2.0_wp*zchi*(refractive_index-1.0_wp)  !11.21 in Hulst
            zqf  = 2.0_wp - 4.0_wp*sin(zrho)/zrho + 4.0_wp*(1.0_wp-cos(zrho))/(zrho**2) !11.22 in Hulst 1981 Light Scattering by Small Particles
            zsig = zqf*pi*rd(jt,ja)**2
            tau_addition = zsig*fa(jt,ja)*rhoa

            tau(jt,jw) = tau(jt,jw) + tau_addition

            DO criteria = 1, nact_criteria
              tau_act(jt,criteria,jw) = tau_act(jt,criteria,jw) + DI%fraction_activated(jt,ja,criteria)*tau_addition
              tau_int(jt,criteria,jw) = tau_int(jt,criteria,jw) + fraction_unactivated(jt,ja,criteria)*tau_addition
            END DO

          END DO

        END DO


        !naer_p1
        DO criteria=1,nact_criteria
          tau_act(naer_p1,criteria,jw) = SUM( tau_act(1:S%nat,criteria,jw)) ! sum total across aerosol types, for activated
          tau_int(naer_p1,criteria,jw) = SUM( tau_int(1:S%nat,criteria,jw)) ! sum total across aerosol types, for interstitial
        END DO
        tau(naer_p1,jw) = SUM( tau(1:S%nat,jw)) ! sum total across aerosol types, for all activated+interstital


        !naer+2
        DO jt = 1, S%na_coa
          zchi = dpi*rd_coa(jt)/wavelengths(jw)
          zrho = 2.0_wp * (refractive_index-1.0_wp)*zchi
          zqf  = 2.0_wp - 4.0_wp*sin(zrho)/zrho + 4.0_wp*(1.0_wp-cos(zrho))/(zrho**2)
          zsig = zqf*pi*rd_coa(jt)**2

          tau_act(naer_p2,:,jw) = tau_act(naer_p2,:,jw) + zsig*fa_coa(jt)*rhoa !calculate coa contribution (these are all activated so we count them all here)
          tau(naer_p2,jw)       = tau(naer_p2,jw) + zsig*fa_coa(jt)*rhoa !calculate coa contribution
        END DO


        !naer+3
        DO criteria=1,nact_criteria
          tau_act(naer_p3,criteria,jw) = SUM( tau_act(naer_p1:naer_p2,criteria,jw) ) ! now calculate total across activated
        END DO
        tau(naer_p3,jw) = SUM( tau(naer_p1:naer_p2,jw) ) ! now calculate total


      END DO


      RETURN

    END SUBROUTINE calctau


  END SUBROUTINE integrate_opticals


END MODULE mo_parsec_rad



