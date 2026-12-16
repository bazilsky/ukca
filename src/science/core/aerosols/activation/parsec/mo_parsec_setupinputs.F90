! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: Set up the information related to inputs.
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
MODULE mo_parsec_setupinputs

  USE mo_parsec_kind,             ONLY: wp
  USE mo_parsec_misc,             ONLY: file_length, is_ascending, &
                                        error_message, warning_message
  USE mo_parsec_iostreams,        ONLY: chantmp, std_out, std_err, &
                                        fname_switches, fname_uservars, fname_developer, &
                                        fname_marineaverage, fname_marinearctic, fname_cleancontinental, fname_polluted, &
                                        fname_heights_profile, &
                                        fname_rebin_midpointradii, fname_rebin_sizelimits, &
                                        fname_rebin_MASEII_midpointradii, fname_rebin_MASEII_sizelimits, &
                                        fname_rebin_ACTIVATE_midpointradii, fname_rebin_ACTIVATE_sizelimits
  USE mo_parsec_types,            ONLY: setup, diagnostics
  USE mo_parsec_readins,            ONLY: in_rebin_midpoints, in_rebin_sizelims

  USE errormessagelength_mod, ONLY: errormessagelength
  USE ereport_mod, ONLY: ereport
  USE umPrintMgr, ONLY: umPrint, umMessage

  IMPLICIT NONE

  CHARACTER(LEN=errormessagelength) :: cmessage
  CHARACTER(len=*), PARAMETER, PRIVATE :: module_name = 'mo_parsec_setupinputs'
  INTEGER :: icode

  LOGICAL, PARAMETER :: bool_write = .FALSE.

  !-------------------------------------
  ! Declare subroutines PUBLIC/PRIVATE
  PUBLIC :: define_output_profiles, define_rebin_limits


  !-----------------------------------------------------------------------------
  CONTAINS
  !-----------------------------------------------------------------------------


  !-----------------------------------------------------------------------------
  !> Define variables and arrays related to rebinning.
  IMPURE SUBROUTINE define_rebin_limits(S)
    TYPE(setup), INTENT(INOUT) :: S

    INTEGER :: it1
    CHARACTER(len=120) :: fname_midpointradii, fname_sizelimits

    CHARACTER(len=*), PARAMETER :: routine_name = 'define_rebin_limits'

    !-----------------------------------
    ! Step 1: set which file to use

    !-----------------------------------
    ! Step 2a: get file length
    ! S%nbin=file_length(fname_midpointradii)
    S%nbin=size(in_rebin_midpoints)


    !-----------------------------------
    ! Step 2b: check that both files are of same length
    ! IF (S%nbin .ne. file_length(fname_sizelimits)) THEN
    IF (bool_write) THEN
      IF (S%nbin .ne. size(in_rebin_sizelims,1)) THEN
                ! WRITE(std_err,FMT='(a)') 'File lengths of '//fname_midpointradii// ' and '
        ! WRITE(std_err,FMT='(a)') fname_sizelimits// ' do not match'
        WRITE(umMessage,FMT='(a)') 'sizelims do not match'
        CALL umPrint(umMessage,src=routine_name)
          cmessage = 'check_time failed'
          icode = 1
          CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
    END IF


    !-----------------------------------
    ! Step 4: now define nbinc
    S%iccfac=1
    S%nbinc=S%nbin/S%iccfac


    !-----------------------------------
    ! Step 5: nbin and nbinc are unknown at compilation time, we have to allocate arrays:
    IF (.NOT. ALLOCATED(S%rebin_midpoints) ) ALLOCATE(S%rebin_midpoints(S%nbin))
    IF (.NOT. ALLOCATED(S%rebin_sizelims ) ) ALLOCATE(S%rebin_sizelims(S%nbin,2))


    !-----------------------------------
    ! Step 6a: read in to rebin_midpoints
    ! OPEN (unit=chantmp, file=fname_midpointradii)    ! input file
    ! READ (unit=chantmp, fmt=*) (S%rebin_midpoints(it1), it1=1, S%nbin)
    ! CLOSE (unit=chantmp)
    S%rebin_midpoints = in_rebin_midpoints


    !-----------------------------------
    ! Step 6b: check rebin_midpoints ascending
    IF (bool_write) THEN
      IF ( is_ascending(S%rebin_midpoints) .neqv. .TRUE.) THEN
                ! WRITE(std_err,FMT='(a)') fname_midpointradii//' invalid, midpoints must be in ascending order'
        WRITE(umMessage,FMT='(a)') 'rebin_midpoints invalid, midpoints must be in ascending order'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_time failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
    END IF


    !-----------------------------------
    ! Step 6c: check rebin_midpoints all are positive
    IF (bool_write) THEN
      IF ( any(S%rebin_midpoints .lt. 0.0_wp) ) THEN !check that midpoints are all positive
        WRITE(umMessage,FMT='(a)') 'rebin_midpoints values must all be positive'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_time failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
    END IF


    !-----------------------------------
    ! Step 7a: read in to rebin_sizelims
    ! OPEN (unit=chantmp, file=fname_sizelimits)          ! input file
    ! READ (unit=chantmp, fmt=*) (S%rebin_sizelims(it1, :), it1=1, S%nbin)
    ! CLOSE (unit=chantmp)
    S%rebin_sizelims = in_rebin_sizelims


    !-----------------------------------
    ! Step 7b: check rebin_sizelims ascending
    IF (bool_write) THEN
      IF ( is_ascending(S%rebin_sizelims(:,1)) .neqv. .TRUE.) THEN
        WRITE(umMessage,FMT='(a)') 'in_rebin_sizelims invalid, fname_sizelimits must be in ascending order (column 1)'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_time failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      IF ( is_ascending(S%rebin_sizelims(:,2)) .neqv. .TRUE.) THEN
        WRITE(umMessage,FMT='(a)') 'in_rebin_sizelims invalid, fname_sizelimits must be in ascending order (column 2)'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_time failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
    END IF


    !-----------------------------------
    ! Step 7c: check rebin_sizelims all are positive
    IF (bool_write) THEN
      IF ( any(S%rebin_sizelims(:,1) .lt. 0.0_wp) ) THEN !check that midpoints are all positive
        WRITE(umMessage,FMT='(a)') 'in_rebin_sizelims values must all be positive'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_time failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      IF ( any(S%rebin_sizelims(:,2) .lt. 0.0_wp) ) THEN !check that midpoints are all positive
        WRITE(umMessage,FMT='(a)') 'in_rebin_sizelims values must all be positive'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_time failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
    END IF


    !-----------------------------------
    IF (bool_write) WRITE(std_out,FMT='(a)') 'Rebinning data read in from files'


    !-----------------------------------
    RETURN

      END SUBROUTINE define_rebin_limits


  !-----------------------------------------------------------------------------
  !> Define fixed height output profile vector, as well as the specified
  !! height output profile vector (if switch ihoutputs is ON).
  IMPURE SUBROUTINE define_output_profiles(S)
    TYPE(setup), INTENT(INOUT) :: S

    INTEGER :: it1, counter

    CHARACTER(len=*), PARAMETER :: routine_name = 'define_output_profiles'

    !-----------------------------------
    ! STEP 1: Define the fixed height level profile in steps of pheightstep
    S%znout = 1 + ceiling((2000.0_wp+S%cloud_depth)/S%pheightstep)
    IF (.NOT. ALLOCATED(S%profileout)) ALLOCATE(S%profileout(S%znout))
    S%profileout = (/((it1-1)*S%pheightstep, it1=1,S%znout)/)

    !-----------------------------------
    IF (S%ihoutputs.eqv..TRUE.) THEN
      S%nhout = COUNT(S%fixed_level_altitude_outputs.ge.0.0_wp)

      ! STEP 2a: Define the user-specified height level profile
      IF (.NOT. ALLOCATED(S%zhout) ) ALLOCATE(S%zhout(S%nhout)) !Allocate length of S%zhout
      S%zhout = S%fixed_level_altitude_outputs(1:S%nhout) ! read in to S%zhout

      !---------------------------------
      ! STEP 2b: Check S%zhout is valid
      IF (bool_write) THEN
        IF ( is_ascending(S%zhout) .neqv. .TRUE.) THEN !check if in ascending order
          WRITE(umMessage,FMT='(a)') fname_heights_profile//' invalid, heights must be put in ascending order'
          CALL umPrint(umMessage,src=routine_name)
          cmessage = 'check_time failed'
          icode = 1
          CALL ereport(module_name//':'//routine_name,icode,cmessage)
        END IF

        If ( S%zhout(S%nhout).gt.S%cloud_depth ) THEN !check that height profile is not beyond cloud depth
          WRITE(umMessage,FMT='(a)') fname_heights_profile//' invalid, heights exceed cloud depth'
          CALL umPrint(umMessage,src=routine_name)
          cmessage = 'check_time failed'
          icode = 1
          CALL ereport(module_name//':'//routine_name,icode,cmessage)
        END IF

        IF ( any(S%zhout .lt. 0.0_wp) ) THEN !check that profile is all positive
          WRITE(umMessage,FMT='(a)') fname_heights_profile//' must all be positive'
          CALL umPrint(umMessage,src=routine_name)
          cmessage = 'check_time failed'
          icode = 1
          CALL ereport(module_name//':'//routine_name,icode,cmessage)
        END IF
      END IF

      !-----------------------------------
      ! STEP 2c: Generate
      IF ( (S%ihoutputs.eqv..TRUE.) .AND. (S%vcycles.gt.0) ) THEN

        IF (.NOT. ALLOCATED(S%zhout_down) ) ALLOCATE(S%zhout_down(S%nhout)) ! Allocate length of S%zhout

        counter = 1
        DO it1 = S%nhout,1, -1
          IF (S%zhout(it1).lt.S%cloud_depth) THEN
            S%zhout_down(counter) = S%cloud_depth-S%zhout(it1)
            counter = counter + 1
          END IF
        END DO
      END IF
      !---------------------------------
    END IF ! step 2 done

    !-----------------------------------
    IF (bool_write) WRITE(std_out,FMT='(a)') 'Output profiles defined'

    RETURN

      END SUBROUTINE define_output_profiles


END MODULE mo_parsec_setupinputs


