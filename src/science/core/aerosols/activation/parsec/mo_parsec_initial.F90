! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: contains initialisation routines
!                              The model input (default, M7, measurements, etc.)
!                              is chosen through the value of iniflag.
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
MODULE mo_parsec_initial

  USE mo_parsec_commons,          ONLY: naer, nl, naer_p1, naer_p2, naer_p3
  USE mo_parsec_kind,             ONLY: wp
  USE mo_parsec_constants,        ONLY: avo, pi, inv_pi43, pi43
  USE mo_parsec_iostreams,        ONLY: std_err, std_out
  USE mo_parsec_trindex
  USE mo_parsec_m7par
  USE mo_parsec_types,            ONLY: setup, diagnostics, bubble
  USE mo_parsec_misc,             ONLY: error_message, warning_message
  USE mo_parsec_thermotools,      ONLY: init_binradiuslimits

  USE errormessagelength_mod, ONLY: errormessagelength
  USE ereport_mod, ONLY: ereport
  USE umPrintMgr, ONLY: umPrint, umMessage

  IMPLICIT NONE

  CHARACTER(LEN=errormessagelength) :: cmessage
  CHARACTER(len=*), PARAMETER, PRIVATE :: module_name = 'mo_parsec_initial'
  INTEGER :: icode

  LOGICAL, PARAMETER :: bool_write = .FALSE.

  !-------------------------------------
  ! Set SUBROUTINEs PUBLIC/PRIVATE
  PUBLIC :: init_aer, init_aer_default, init_aer_m7, &
            init_chemistry, init_chemistry_constants
  PRIVATE :: convert_aerosoldata


  !-----------------------------------------------------------------------------
  CONTAINS
  !-----------------------------------------------------------------------------


  !-----------------------------------------------------------------------------
  !> This subroutine converts the aerosol data from the previously read-in
  !! namelist variables into more usable variables.
  IMPURE SUBROUTINE convert_aerosoldata(S)
    TYPE(setup), INTENT(INOUT) :: S     !< Model setup

    INTEGER :: jt,js
    REAL(wp) :: fm_sum !< aerosol mass sum

    CHARACTER(len=*), PARAMETER :: routine_name = 'convert_aerosoldata'

    !-----------------------------------
    ! --- Push to vectors ---
    ! Now push all of the aerosol values into vectors for access later
    ! Yes this is verbose, but it makes it easier on the user-end for writing the namelists.
    S%nmode=0.; S%fn=0.; S%rmean=0.; S%sig=0.; S%fv_aer=0.
    ! First read in things associated with S%nat=1
    S%nmode(1) = S%Aer1_Nlognorm_modes
                        S%fn(1,1)=S%Aer1_mode1(1); S%rmean(1,1)=S%Aer1_mode1(2); S%sig(1,1)=S%Aer1_mode1(3);
    IF(S%nmode(1)>1)THEN; S%fn(1,2)=S%Aer1_mode2(1); S%rmean(1,2)=S%Aer1_mode2(2); S%sig(1,2)=S%Aer1_mode2(3); END IF
    IF(S%nmode(1)>2)THEN; S%fn(1,3)=S%Aer1_mode3(1); S%rmean(1,3)=S%Aer1_mode3(2); S%sig(1,3)=S%Aer1_mode3(3); END IF
    IF(S%nmode(1)>3)THEN; S%fn(1,4)=S%Aer1_mode4(1); S%rmean(1,4)=S%Aer1_mode4(2); S%sig(1,4)=S%Aer1_mode4(3); END IF
    S%fm_aer(1,:) = S%Aer1_massfracs

    S%zxtm1(1,:) = S%zxtm1_1
    ! Then read in things associated with S%nat=2
    IF(S%nat>1)THEN
      S%nmode(2) = S%Aer2_Nlognorm_modes
                          S%fn(2,1)=S%Aer2_mode1(1); S%rmean(2,1)=S%Aer2_mode1(2); S%sig(2,1)=S%Aer2_mode1(3);
      IF(S%nmode(2)>1)THEN; S%fn(2,2)=S%Aer2_mode2(1); S%rmean(2,2)=S%Aer2_mode2(2); S%sig(2,2)=S%Aer2_mode2(3); END IF
      IF(S%nmode(2)>2)THEN; S%fn(2,3)=S%Aer2_mode3(1); S%rmean(2,3)=S%Aer2_mode3(2); S%sig(2,3)=S%Aer2_mode3(3); END IF
      IF(S%nmode(2)>3)THEN; S%fn(2,4)=S%Aer2_mode4(1); S%rmean(2,4)=S%Aer2_mode4(2); S%sig(2,4)=S%Aer2_mode4(3); END IF
      S%fm_aer(2,:) = S%Aer2_massfracs

      S%zxtm1(2,:) = S%zxtm1_2
    END IF
    ! Then read in things associated with S%nat=3
    IF(S%nat>2) THEN
      S%nmode(3) = S%Aer3_Nlognorm_modes
                          S%fn(3,1)=S%Aer3_mode1(1); S%rmean(3,1)=S%Aer3_mode1(2); S%sig(3,1)=S%Aer3_mode1(3);
      IF(S%nmode(3)>1)THEN; S%fn(3,2)=S%Aer3_mode2(1); S%rmean(3,2)=S%Aer3_mode2(2); S%sig(3,2)=S%Aer3_mode2(3); END IF
      IF(S%nmode(3)>2)THEN; S%fn(3,3)=S%Aer3_mode3(1); S%rmean(3,3)=S%Aer3_mode3(2); S%sig(3,3)=S%Aer3_mode3(3); END IF
      IF(S%nmode(3)>3)THEN; S%fn(3,4)=S%Aer3_mode4(1); S%rmean(3,4)=S%Aer3_mode4(2); S%sig(3,4)=S%Aer3_mode4(3); END IF
      S%fm_aer(3,:) = S%Aer3_massfracs

      S%zxtm1(3,:) = S%zxtm1_3
    END IF
    ! Then read in things associated with S%nat=4
    IF (S%nat>3) THEN
      S%nmode(4) = S%Aer4_Nlognorm_modes
                          S%fn(4,1)=S%Aer4_mode1(1); S%rmean(4,1)=S%Aer4_mode1(2); S%sig(4,1)=S%Aer4_mode1(3);
      IF(S%nmode(4)>1)THEN; S%fn(4,2)=S%Aer4_mode2(1); S%rmean(4,2)=S%Aer4_mode2(2); S%sig(4,2)=S%Aer4_mode2(3); END IF
      IF(S%nmode(4)>2)THEN; S%fn(4,3)=S%Aer4_mode3(1); S%rmean(4,3)=S%Aer4_mode3(2); S%sig(4,3)=S%Aer4_mode3(3); END IF
      IF(S%nmode(4)>3)THEN; S%fn(4,4)=S%Aer4_mode4(1); S%rmean(4,4)=S%Aer4_mode4(2); S%sig(4,4)=S%Aer4_mode4(3); END IF
      S%fm_aer(4,:) = S%Aer4_massfracs

      S%zxtm1(4,:) = S%zxtm1_4
    END IF

    !-----------------------------------
    ! check mass fractions add up to 1
    DO jt = 1, S%nat
      fm_sum = SUM(S%fm_aer(jt, :))
      IF ( ABS(fm_sum-1.0_wp) .gt. 1e-12_wp) THEN
        WRITE(umMessage,FMT='(a,f15.12,a,I2)')  'Aerosol mass fractions add up to ', fm_sum, ', for S%nat=', S%nat
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'Aerosol mass fraction sum fail'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      S%fm_aer(jt, :) = S%fm_aer(jt, :)/fm_sum ! perform scaling, in case user inputs do not exactly sum to 1
    END DO

    !-----------------------------------
    ! convert mass fractions to volume fractions as required for the model
    DO jt=1,S%nat
        DO js = 1, 7
          S%fv_aer(jt,js) = S%fm_aer(jt,js) / aer_densities(js) / sum(S%fm_aer(jt,:)/aer_densities(:))
        END DO
    END DO

    RETURN
  END SUBROUTINE convert_aerosoldata

  !-----------------------------------------------------------------------------
  !> This subroutine initialises the aerosol constants.
  IMPURE SUBROUTINE init_chemistry_constants(S)
    TYPE(setup), INTENT(IN) :: S        !< Model setup

    CHARACTER(len=*), PARAMETER :: routine_name = 'init_chemistry_constants'

    SELECT CASE (S%initchem)
    CASE (0)
      CALL set_default_chemistry_constants
    CASE (1)
      CALL set_ukca_chemistry_constants
    CASE (2)
      CALL set_echam_chemistry_constants
    CASE DEFAULT
      CALL error_message(1,module_name,routine_name,'Unknown aerosol chemistry initialisation method')
    END SELECT

    RETURN
  END SUBROUTINE init_chemistry_constants


  !-----------------------------------------------------------------------------
  !> This subroutine initialises the aerosol data.
  !! It is a wrapper which either calls init_aer_default or init_aer_m7
  !! depending upon the model setup.
  IMPURE SUBROUTINE init_aer(S, D, B)
    TYPE(setup), INTENT(INOUT) :: S       !< Model setup
    TYPE(diagnostics), INTENT(INOUT) :: D !< Model diagnostics
    TYPE(bubble), INTENT(INOUT) :: B      !< Model bubble

    CHARACTER(len=*), PARAMETER :: routine_name = 'init_aer'

    SELECT CASE (S%initaer)
    CASE (1)
      CALL init_aer_default(S, D, B)
    CASE (2)
      CALL init_aer_m7(S, D, B)
    CASE DEFAULT
      CALL error_message(1,module_name,routine_name,'Unknown aerosol initialisation method')
    END SELECT

    RETURN
  END SUBROUTINE init_aer

  !-----------------------------------------------------------------------------
  !> This subroutine declares and initialises `fa`, `ra` and `xliq`.
  IMPURE SUBROUTINE init_aer_default(S, D, B)
    TYPE(setup), INTENT(INOUT) :: S       !< Model setup
    TYPE(diagnostics), INTENT(INOUT) :: D !< Model diagnostics
    TYPE(bubble), INTENT(INOUT) :: B      !< Model bubble

    REAL(wp) :: fnp(naer,4)             !< Number concentrations per aerosol type, div by rho
    REAL(wp) :: vol                     !TODO: fill in missing descriptions
    REAL(wp) :: vsol
    REAL(wp) :: solmol
    REAL(wp) :: vorg
    REAL(wp) :: orgmol
    REAL(wp) :: fac1, fac2
    INTEGER :: jm, jt, ja, it1

    CHARACTER(len=*), PARAMETER :: routine_name = 'init_aer_default'

    !-----------------------------------
    CALL convert_aerosoldata(S) ! convert namelist input to packaged arrays

    !-----------------------------------
    ! Calculate dry radii
    S%dra = (S%rmax/S%rmin)**(1.0_wp/REAL(S%na-1, KIND=wp)) ! difference between bins
    DO ja = 1, S%na
      B%ra(ja) = S%rmin*1e-6*S%dra**(ja - 1)  !B%ra in m
    END DO

    !-----------------------------------
    ! Calculate the dry radius bin limits
    S%ra_lims = init_binradiuslimits(B%ra, S%na)

    !-----------------------------------
    ! Calculate difference in dry diameter between bins
    S%dda = 2.0_wp * S%dra

    !-----------------------------------
    ! Calculate size distribution

    !! S%fn=S%fn/3.
    fnp = S%fn ! make a copy, to keep S%fn in the units we want for printing to screen later
    B%fa = 0.0_wp
    DO jt = 1, S%nat
      DO jm = 1, S%nmode(jt)
        fac1 = 2.50663_wp*log(S%sig(jt, jm))
        fac2 = 2.0_wp*(log(S%sig(jt, jm)))**2
        fnp(jt, jm) = fnp(jt, jm)/B%rhoa   ! nu in #/g
        DO ja = 1, S%na
          B%fa(jt, ja) = B%fa(jt, ja) + log(S%dra)*fnp(jt, jm)/fac1 * exp(-1.0_wp*(log(B%ra(ja)*1e6_wp/S%rmean(jt, jm)))**2/fac2)
          S%fa_env(jt,ja)=B%fa(jt,ja) !(set S%fa_env to B%fa for constant aerosol number concentration in environment)
        END DO
      END DO
    END DO

    DO jt = 1, S%nat
      D%fa_t0(jt) = sum(B%fa(jt, :))
    END DO
    D%fa_t0(naer_p1) = sum(D%fa_t0(1:S%nat))
    D%fa_t0(naer_p2) = 0.0_wp
    D%fa_t0(naer_p3) = D%fa_t0(naer_p1)


    !-----------------------------------
    ! Calculate [# moles] sulphate, ammonium and h+ in [molec g-1] in each aerosol size class

    B%xliq = 0.0_wp

    DO jt = 1, S%nat

      DO ja = 1, S%na

        vol = pi43*B%ra(ja)**3
        ! h2so4 - molecules/particle
        vsol = S%fv_aer(jt, 1)*vol
        solmol = vsol*dh2so4*1e6_wp/wh2so4*avo
        ! Jamie adding tunings to match UM values
        B%xliq(iso4a, jt, ja) = solmol*(1.88/3.00)
        B%xliq(ihp, jt, ja) = 2.0_wp*solmol*(1.88/3.00)
        ! nh4hso4 - molecules/particle
        vsol = S%fv_aer(jt, 2)*vol
        solmol = vsol*dnh4hso4*1e6_wp/wnh4hso4*avo
        B%xliq(iso4a, jt, ja) = B%xliq(iso4a, jt, ja) + solmol
        B%xliq(inh4p, jt, ja) = solmol
        B%xliq(ihp, jt, ja) = B%xliq(ihp, jt, ja) + solmol
        ! (nh4)2so4 - molecules/particle
        vsol = S%fv_aer(jt, 3)*vol
        solmol = vsol*dnh42so4*1e6_wp/wnh42so4*avo
        B%xliq(iso4a, jt, ja) = B%xliq(iso4a, jt, ja) + solmol
        B%xliq(inh4p, jt, ja) = B%xliq(inh4p, jt, ja) + 2.0_wp*solmol
        ! organic carbon - molecules/particle
        vorg = S%fv_aer(jt, 4)*vol
        orgmol = vorg*doc*1e6_wp/woc*avo
        !B%xliq(iorgt, jt, ja) = orgmol
        ! Jamie test organics for fixed van't hoff - same as UM
        B%xliq(iorgt, jt, ja) = orgmol * (0.94/1.00)
        B%xliq(iorgm, jt, ja) = orgmol * (0.06/1.00)



        ! black carbon - mug/particle
        vorg = S%fv_aer(jt, 5)*vol
        orgmol = vorg*dbc*1e12_wp
        B%xliq(ibc, jt, ja) = orgmol
        ! dust - mug/particle
        vorg = S%fv_aer(jt, 6)*vol
        orgmol = vorg*ddust*1e12_wp
        B%xliq(idust, jt, ja) = orgmol
        ! seasalt - molecules/particle
        vsol = S%fv_aer(jt, 7)*vol
        solmol = vsol*dnacl*1e6_wp/wnacl*avo
        ! Jamie adding tunings to match UM values
        B%xliq(inap, jt, ja) = solmol*(2.23/2.00)
        B%xliq(iclm, jt, ja) = solmol*(2.23/2.00)

      END DO
    END DO

    B%xliq(iohm, :, :) = 1.0e-10_wp
    B%xliq(icheck, :, :) = 1.0_wp

    !-----------------------------------
    ! Set to zero when B%fa=0
    DO jt = 1, nl
      WHERE (B%fa(:, :).eq.0.0_wp)
        B%xliq(jt, :, :) = 0.0_wp
      END WHERE
    END DO


    !-----------------------------------
    ! Copy B%xliq into environmental B%xliq
    S%xliq_env = B%xliq

    !-----------------------------------
    ! Save initial data for evaluation at simulation end
     DO it1 = 1, S%nat
      D%so4a_t0(it1) = SUM(B%fa(it1, :)*B%xliq(iso4a, it1, :))
    END DO
    D%so4a_t0(naer + 1) = SUM(D%so4a_t0(1:S%nat))

    RETURN
  END SUBROUTINE init_aer_default

  !-----------------------------------------------------------------------------
  !> This subroutine declares and initialises `B%fa`, `B%ra` and `B%xliq`.
  ! NB: M7 output contains 4 soluble and 3 insoluble aerosol types
  !     Each type has only 1 mode. For now, only the soluble modes are used.
  IMPURE SUBROUTINE init_aer_m7(S, D, B)
    TYPE(setup), INTENT(INOUT) :: S       !< Model setup
    TYPE(diagnostics), INTENT(INOUT) :: D !< Model diagnostics
    TYPE(bubble), INTENT(INOUT) :: B      !< Model bubble

    REAL(wp) :: fnp(naer,4)             !< Number concentrations per aerosol type, div by rho
    REAL(wp) :: zconc(naermod)
    REAL(wp) :: fac1, fac2
    REAL(wp) :: vtot(naer)
    REAL(wp) :: vtotln(naer)
    INTEGER :: jm, jt, ja, js, it1

    CHARACTER(len=*), PARAMETER :: routine_name = 'init_aer_m7'

    CALL error_message(1,module_name,routine_name,'subroutine currently not operational')

    !TODO: make operational. Need to find inputs, ask DP.
    ! some work has gone in to make this subroutine operational. List of changes:
    ! now allows S%nat>1, some of the method copied across from init_aer_default.
    ! aerosol mode and mass data read in the same way.
    ! chemical composition now read in from namelists, but after this point the
    ! subroutine needs to be checked carefully.

    CALL convert_aerosoldata(S) ! convert namelist input to packaged arrays

    ! --- lees aerosol mode data

    !-----------------------------------
    ! Calculate dry aerosol radii
    S%dra = (S%rmax/S%rmin)**(1.0_wp/REAL(S%na-1, KIND=wp))
    DO ja = 1, S%na
      B%ra(ja) = S%rmin*1e-6_wp*S%dra**(ja - 1) ! B%ra in meter
    END DO

    !-----------------------------------
    ! Calculate the dry radius bin limits
    S%ra_lims = init_binradiuslimits(B%ra, S%na)

    ! Calculate difference in dry diameter between bins
    S%dda = 2.0_wp * S%dra

    !-----------------------------------
    ! Calculate size distribution
    fnp = S%fn
    B%fa = 0.0_wp
    DO jt = 1, S%nat
      DO jm = 1, S%nmode(jt)
        IF (fnp(jt,jm) .gt. 1e-20_wp) THEN
          fac1 = 2.50663_wp*log(S%sig(jt,jm))
          fac2 = 2.0_wp*(log(S%sig(jt,jm)))**2
          DO ja = 1, S%na
            B%fa(jt, ja) = B%fa(jt, ja) + log(S%dra)*fnp(jt,jm)/fac1 * exp(-1.0_wp*(log(B%ra(ja)/S%rmean(jt,jm)))**2/fac2)
            S%fa_env(jt,ja)=B%fa(jt,ja) !(set S%fa_env to B%fa for constant aerosol number concentration in environment)
          END DO
          vtot(jt) = SUM(B%fa(jt, :)*B%ra(:)**3)
          vtotln(jt) = (pi/6.0_wp)*fnp(jt,jm)*(2.0_wp*S%rmean(jt,jm))**3*exp(4.5_wp*fac2/2.0_wp)*inv_pi43
          IF (vtot(jt)/max(vtotln(jt), 1e-30_wp) .lt. 0.98_wp .or. vtot(jt)/max(vtotln(jt), 1e-30_wp) .gt. 1.02_wp) THEN
            ! WRITE(std_out,FMT='(a)') 'Integrated aerosol volume NE theoretical volume for type ', jt
          END IF
        END IF
      END DO
    END DO

    !-----------------------------------
    DO jt = 1, S%nat
      D%fa_t0(jt) = sum(B%fa(jt, :))
    END DO
    D%fa_t0(naer_p1) = sum(D%fa_t0(1:S%nat))
    D%fa_t0(naer_p2) = 0.0_wp
    D%fa_t0(naer_p3) = sum(D%fa_t0(1:S%nat))

    !-----------------------------------
    ! read chemical composition data from namelist variables
    ! sulfate in molec/g, others in ug/g
    ! NB: now only soluble modes; later also insoluble because of impaction scavenging

    ! nucl mode
    zconc(iso4ns) = S%conc_nucleation_mode(1) ! Sulfate [molec/g]
    ! aitken mode
    zconc(iso4ks) = S%conc_aitken_mode(1) ! Sulfate [molec/g]
    zconc(ibcks)  = S%conc_aitken_mode(2) ! Black carbon [ug/g]
    zconc(iocks)  = S%conc_aitken_mode(3) ! Organic carbon [ug/g]
    ! accumulation mode mode
    zconc(iso4as) = S%conc_accumulation_mode(1) ! Sulfate [molec/g]
    zconc(ibcas)  = S%conc_accumulation_mode(2) ! Black carbon [ug/g]
    zconc(iocas)  = S%conc_accumulation_mode(3) ! Organic carbon [ug/g]
    zconc(issas)  = S%conc_accumulation_mode(4) ! Sea salt [ug/g]
    zconc(iduas)  = S%conc_accumulation_mode(5) ! Dust [ug/g]
    ! coarse mode mode
    zconc(iso4cs) = S%conc_coarse_mode(1)  ! Sulfate [molec/g]
    zconc(ibccs)  = S%conc_coarse_mode(2)   ! Black carbon [ug/g]
    zconc(ioccs)  = S%conc_coarse_mode(3)   ! Organic carbon [ug/g]
    zconc(isscs)  = S%conc_coarse_mode(4)   ! Sea salt [ug/g]
    zconc(iducs)  = S%conc_coarse_mode(5)   ! Dust [ug/g]

    !-----------------------------------
    ! fill array B%xliq
    B%xliq = 0.0_wp
    ! sulfate, assume h2so4
    DO jt = 1, S%nat
      IF (jt == 1) js = iso4ns
      IF (jt == 2) js = iso4ks
      IF (jt == 3) js = iso4as
      IF (jt == 4) js = iso4cs
      IF (vtotln(jt) .gt. 1e-30) THEN
        DO ja = 1, S%na
          ! distribute matter proportionally over the distribution
          B%xliq(iso4a, jt, ja) = zconc(js)*B%ra(ja)**3/vtotln(jt)
          B%xliq(ihp, jt, ja)   = B%xliq(iso4a, jt, ja)
          B%xliq(inh4p, jt, ja) = B%xliq(iso4a, jt, ja)
        END DO
        zconc(js) = zconc(js)*(1.0_wp-vtot(jt)/vtotln(jt))   ! mass beyond distribution size boundaries
      END IF

    END DO

    ! oc; recalculate from mug g-1 to molec/particle
    DO jt = 2, S%nat
      IF (jt == 2) js = iocks
      IF (jt == 3) js = iocas
      IF (jt == 4) js = ioccs
      IF (vtotln(jt) .gt. 1e-30_wp) THEN
        DO ja = 1, S%na
          ! distribute matter proportionally over the distribution
          B%xliq(iorgt, jt, ja) = zconc(js)*B%ra(ja)**3/vtotln(jt) * 1e-6_wp*avo/woc
        END DO
        zconc(js) = zconc(js)*(1.0_wp-vtot(jt)/vtotln(jt))   ! mass beyond distribution size boundaries
      END IF
    END DO

    ! bc mug/particle
    DO jt = 2, S%nat
      IF (jt == 2) js = ibcks
      IF (jt == 3) js = ibcas
      IF (jt == 4) js = ibccs
      IF (vtotln(jt) .gt. 1e-30_wp) THEN
        DO ja = 1, S%na
          ! distribute matter proportionally over the distribution
          B%xliq(ibc, jt, ja) = zconc(js)*B%ra(ja)**3/vtotln(jt)
        END DO
        zconc(js) = zconc(js)*(1.0_wp-vtot(jt)/vtotln(jt))   ! mass beyond distribution size boundaries
      END IF
    END DO

    ! dust mug/particle
    DO jt = 3, S%nat
      IF (jt == 3) js = iduas
      IF (jt == 4) js = iducs
      IF (vtotln(jt) .gt. 1e-30_wp) THEN
        DO ja = 1, S%na
          ! distribute matter proportionally over the distribution
          B%xliq(idust, jt, ja) = zconc(js)*B%ra(ja)**3/vtotln(jt)
        END DO
        zconc(js) = zconc(js)*(1.0_wp-vtot(jt)/vtotln(jt))   ! mass beyond distribution size boundaries
      END IF
    END DO

    ! seasalt; recalculate from mug g-1 to molec/particle
    DO jt = 3, S%nat
      IF (jt == 3) js = issas
      IF (jt == 4) js = isscs
      IF (vtotln(jt) .gt. 1e-30_wp) THEN
        DO ja = 1, S%na
          ! distribute matter proportionally over the distribution
          B%xliq(inap, jt, ja) = zconc(js)*B%ra(ja)**3/vtotln(jt) * 1e-6_wp*avo/wnacl
          B%xliq(iclm, jt, ja) = B%xliq(inap, jt, ja)
        END DO
        zconc(js) = zconc(js)*(1.0_wp-vtot(jt)/vtotln(jt))   ! mass beyond distribution size boundaries
      END IF
    END DO

    B%xliq(iohm, :, :)   = 1.e-10_wp
    B%xliq(icheck, :, :) = 1.0_wp

    !-----------------------------------
    ! set to zero when B%fa=0
    DO jt = 1, nl
      WHERE (B%fa(:, :).eq.0.0_wp)
        B%xliq(jt, :, :) = 0.0_wp
      END WHERE
    END DO

    !-----------------------------------
    ! Copy B%xliq into environmental B%xliq
    S%xliq_env = B%xliq

    !-----------------------------------
    ! Save initial data for evaluation at simulation end
    DO it1 = 1, S%nat
      D%so4a_t0(it1) = SUM(B%fa(it1, :)*B%xliq(iso4a, it1, :))
    END DO
    D%so4a_t0(naer_p1) = SUM(D%so4a_t0(1:S%nat))

    RETURN
  END SUBROUTINE init_aer_m7


  !-----------------------------------------------------------------------------
  !> Initialises species names and ion charge.
  IMPURE SUBROUTINE init_chemistry(specl, icharge)
    CHARACTER(LEN=10), DIMENSION(nl), INTENT(OUT) :: specl  !< Liquid species names
    INTEGER, DIMENSION(nl), INTENT(OUT) :: icharge !< Ion charge [dimensionless]

    CHARACTER(len=*), PARAMETER :: routine_name = 'init_chemistry'

    !-----------------------------------
    ! Declaration of chemical strings
    specl(:)        = '          ' ! empty all strings
    specl(iso2l)    = 'so2       '
    specl(ihso3m)   = 'hso3-     '
    specl(iso3mm)   = 'so3--     '
    specl(iso4a)    = 'so4aer    '
    specl(inh4p)    = 'nh4+      '
    specl(ihp)      = 'h+        '
    specl(ihno3l)   = 'hno3      '
    specl(ino3m)    = 'no3-      '
    specl(ih2o2l)   = 'h2o2      '
    specl(io3l)     = 'o3        '
    specl(iso4h)    = 'so4h2o2   '
    specl(iso4o)    = 'so4o3     '
    specl(iorgm)    = 'orgdiss   '
    specl(inh3l)    = 'nh3       '
    specl(iohm)     = 'oh-       '
    specl(iorgt)    = 'orgsolid  '
    specl(icheck)   = 'inert     '
    specl(ibc)      = 'black carb'
    specl(inap)     = 'na+       '
    specl(iclm)     = 'Cl-       '
    specl(idust)    = 'dust      '

    !-----------------------------------
    ! Define the ion charges
    icharge(:)      = 0 ! set base charge to zero
    icharge(ihso3m) = -1
    icharge(iso3mm) = -2
    icharge(iso4a)  = -2
    icharge(inh4p)  = 1
    icharge(ihp)    = 1
    icharge(iso4h)  = -2
    icharge(iso4o)  = -2
    icharge(iorgm)  = -1
    icharge(iohm)   = -1
    icharge(ino3m)  = -1
    icharge(inap)   = 1
    icharge(iclm)   = -1

    IF (bool_write) WRITE(std_out,FMT='(a)') 'Chemistry initialised'

    RETURN
  END SUBROUTINE init_chemistry


END MODULE mo_parsec_initial


