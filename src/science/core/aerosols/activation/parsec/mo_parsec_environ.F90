! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: Subroutines and parameters related to the
!                              environmental temperature.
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
MODULE mo_parsec_environ

  USE mo_parsec_kind,             ONLY: wp
  USE mo_parsec_iostreams,        ONLY: std_out, std_err, fname_environmental_profile_user, &
                                        fname_environmental_profile_summer, fname_environmental_profile_winter, chantmp
  USE mo_parsec_misc,             ONLY: file_length, is_ascending, error_message, warning_message
  USE mo_parsec_types,            ONLY: setup
  USE mo_parsec_readins,          ONLY: in_envprofile

  USE errormessagelength_mod, ONLY: errormessagelength
  USE ereport_mod, ONLY: ereport
  USE umPrintMgr, ONLY: umPrint, umMessage

  IMPLICIT NONE

  CHARACTER(LEN=errormessagelength) :: cmessage
  CHARACTER(len=*), PARAMETER, PRIVATE :: module_name = 'mo_parsec_environ'
  INTEGER :: icode

  LOGICAL, PARAMETER :: bool_write = .FALSE.

  !-------------------------------------
  ! Declare SUBROUTINEs as PUBLIC/PRIVATE
  ! PRIVATE ::
  PUBLIC  :: get_tenvprofile, get_tenv


  !-----------------------------------------------------------------------------
  CONTAINS
  !-----------------------------------------------------------------------------


  !-----------------------------------------------------------------------------
  !> Reads environmental temperature profile from a file.
  IMPURE SUBROUTINE get_tenvprofile(S)
    TYPE(setup), INTENT(INOUT) :: S     !< setup type

    INTEGER :: ilenv
    CHARACTER(len=120) :: fname

    CHARACTER(len=*), PARAMETER :: routine_name = 'get_tenvprofile'

    !-----------------------------------
    ! Step 1: Set which file to read from, and display messages for user

    !-----------------------------------
    !Step 2: Get file length from the chosen file
    S%nlenv = size(in_envprofile,1)

    !-----------------------------------
    !Step 3: Open relevant file

    !-----------------------------------
    !Step 4: Allocate the arrays now we know the size
    IF (.NOT. ALLOCATED(S%zenv  )) ALLOCATE( S%zenv(S%nlenv)   )
    IF (.NOT. ALLOCATED(S%tenv  )) ALLOCATE( S%tenv(S%nlenv)   )
    IF (.NOT. ALLOCATED(S%tlapse)) ALLOCATE( S%tlapse(S%nlenv) )
    IF (.NOT. ALLOCATED(S%zlapse)) ALLOCATE( S%zlapse(S%nlenv) )

    !-----------------------------------
    !Step 5: Now we can read in the environmental profile
    S%zenv(:) = in_envprofile(:,1)
    S%tenv(:) = in_envprofile(:,2)

    !-----------------------------------
    !Step 6a: Check positivity
          IF ( any(S%zenv .lt. 0.0_wp) ) THEN
        WRITE(umMessage,FMT='(a)') 'zenv invalid, z heights in zenv must all be positive'
        CALL umPrint(umMessage,src=routine_name)
      cmessage = 'check_time failed'
      icode = 1
      CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      IF ( any(S%tenv .lt. 0.0_wp) ) THEN
        WRITE(umMessage,FMT='(a)') 'tenv invalid, z heights in tenv must all be positive'
        CALL umPrint(umMessage,src=routine_name)
      cmessage = 'check_time failed'
      icode = 1
      CALL ereport(module_name//':'//routine_name,icode,cmessage)
    END IF

    !-----------------------------------
    ! Step 6b: check ascending
          IF ( is_ascending(S%zenv) .neqv. .TRUE.) THEN
        WRITE(umMessage,FMT='(a)') 'zenv invalid, z heights must be in ascending order'
        CALL umPrint(umMessage,src=routine_name)
      cmessage = 'check_time failed'
      icode = 1
      CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      IF ( is_ascending(S%tenv) .neqv. .TRUE.) THEN
        WRITE(umMessage,FMT='(a)') 'tenv invalid, environmental temperatures must be in ascending order'
        CALL umPrint(umMessage,src=routine_name)
      cmessage = 'check_time failed'
      icode = 1
      CALL ereport(module_name//':'//routine_name,icode,cmessage)
    END IF

    !-----------------------------------
    !Step 7: Define lapse rate
    DO ilenv = 2, S%nlenv
      ! Temperature lapse rate defined on half-level grid
      S%zlapse(ilenv) = (S%zenv(ilenv) + S%zenv(ilenv-1))/2.0_wp
      S%tlapse(ilenv) = (S%tenv(ilenv) - S%tenv(ilenv-1))/(S%zenv(ilenv) - S%zenv(ilenv-1))
    END DO

    !-----------------------------------
    IF (bool_write) WRITE(std_out,FMT='(a)') 'Environmental temperature profile read in successfully'

    RETURN

  END SUBROUTINE get_tenvprofile


  !-----------------------------------------------------------------------------
  !> Calculates environmental temperature for the parcel dynamics
  IMPURE SUBROUTINE get_tenv(S, zz, tt, dtdz)
    TYPE(setup), INTENT(IN) :: S        !< setup properties
    REAL(wp), INTENT(IN)  :: zz         !< height [m]
    REAL(wp), INTENT(OUT) :: tt         !< temperature [K]
    REAL(wp), INTENT(OUT) :: dtdz       !< dt/dz [K m-1]

    INTEGER :: ilenv
    REAL(wp) :: fac

    CHARACTER(len=*), PARAMETER :: routine_name = 'get_tenv'

    !-----------------------------------
    IF (zz .lt. S%zenv(1) .or. zz .gt. S%zenv(S%nlenv)) THEN
      WRITE(umMessage,FMT='(a,f10.8,f10.8)') "non-matching heights", zz, S%zenv(1), S%zenv(S%nlenv)
      CALL umPrint(umMessage,src=routine_name)
      cmessage = 'check_time failed'
      icode = 1
      CALL ereport(module_name//':'//routine_name,icode,cmessage)
    END IF

    !-----------------------------------
    ilenv = 2
    DO WHILE (zz .gt. S%zenv(ilenv))
      ilenv = ilenv + 1
    END DO

    !-----------------------------------
    fac = (S%zenv(ilenv) - zz) / (S%zenv(ilenv) - S%zenv(ilenv - 1))
    tt = (1.0_wp-fac)*S%tenv(ilenv) + fac*S%tenv(ilenv - 1)

    dtdz = S%tlapse(ilenv)

    RETURN
  END SUBROUTINE get_tenv


END MODULE mo_parsec_environ


