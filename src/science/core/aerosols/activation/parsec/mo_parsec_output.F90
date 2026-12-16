! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: Contains routines related to outputs to .nc
!                              files, as well as to screen.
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
MODULE mo_parsec_output

  USE mo_parsec_constants,        ONLY: avo, rd_activ, pi43, rhow, nonsense, neutral_pH
  USE mo_parsec_commons,          ONLY: naer, nact_criteria, nl, &
                                        naer_p1, naer_p2, naer_p3, &
                                        nmass_species
  USE mo_parsec_iostreams,        ONLY: std_err, std_out, &
                                        fname_raw, fname_raw_ssmax, &
                                        fname_nn, fname_nn_ssmax, &
                                        fname_nn_specH, fname_nn_specH_ssmax
  USE mo_parsec_misc,             ONLY: bool2int, int2str, bannermessage, &
                                        titleline, horizontalline, &
                                        halfhorizontalline, &
                                        writing_model_diags_message, &
                                        error_message, warning_message
  USE mo_parsec_types,            ONLY: opticals, diagnostics, setup, bubble
  USE mo_parsec_kind,             ONLY: wp
  USE mo_parsec_trindex
  USE mo_parsec_m7par
  USE mo_parsec_kohler,           ONLY: calculate_activated_fraction

  USE errormessagelength_mod, ONLY: errormessagelength
  USE ereport_mod, ONLY: ereport
  USE umPrintMgr, ONLY: umPrint, umMessage

  IMPLICIT NONE
  CHARACTER(LEN=errormessagelength) :: cmessage
  CHARACTER(len=*), PARAMETER, PRIVATE :: module_name = 'mo_parsec_output'
  INTEGER :: icode


  REAL(wp), PARAMETER :: eps = 1.0e-20

  !-----------------------------------------------------------------------------
  ! Declare subroutines PUBLIC/PRIVATE
  PUBLIC :: display_initial, quicklook, printSSmax_message
  PRIVATE :: calculate_rebin

  !-----------------------------------------------------------------------------
  CONTAINS
  !-----------------------------------------------------------------------------

  !-----------------------------------------------------------------------------
  !> Compact subroutine to display SSmax message to screen.
  IMPURE SUBROUTINE printSSmax_message(ptime, pheight, pcloud_base, psmax)
    REAL(wp), INTENT(IN) :: ptime
    REAL(wp), INTENT(IN) :: pheight
    REAL(wp), INTENT(IN) :: pcloud_base
    REAL(wp), INTENT(IN) :: psmax

    CHARACTER(len=*), PARAMETER :: routine_name = 'printSSmax_message'

    !-----------------------------------
    ! Write a message to screen
    WRITE(std_out,FMT='(a)') titleline("Maximum supersaturation reached at", "-")
    WRITE(std_out,FMT=1000)   "Time                      [s] : ", ptime
    WRITE(std_out,FMT=1000)   "Altitude                  [m] : ", pheight
    IF ( pheight.gt.pcloud_base ) THEN
      WRITE(std_out,FMT=1000) "Altitude above cloud base [m] : ", pheight-pcloud_base
    END IF
    WRITE(std_out,FMT=1000)   "Maximum supersaturation   [%] : ", psmax*100.0_wp
    WRITE(std_out,FMT='(a)') horizontalline()
    WRITE(std_out,FMT='(a)') " "

    !-----------------------------------
    1000 FORMAT(a,f8.3)

    RETURN
  END SUBROUTINE printSSmax_message

  !-----------------------------------------------------------------------------
  !> Write initial model parameters to standard out.
  IMPURE SUBROUTINE display_initial(S, B, DI)
    TYPE(setup), INTENT(IN) :: S
    TYPE(bubble), INTENT(IN) :: B
    TYPE(diagnostics), INTENT(IN) :: DI

    INTEGER :: jt, it, mode
    CHARACTER(len=16) :: char1

    CHARACTER(len=*), PARAMETER :: routine_name = 'display_initial'

    !***********************************
    !          --- Title ---
    !***********************************
    CALL bannermessage('Model input summary')

    !***********************************
    !    --- Aerosol input file ---
    !***********************************
    SELECT CASE (S%initflag)
      CASE(1); WRITE(std_out,FMT='(a)') 'Aerosol input from user defined aerosol/meteorology'
      CASE(2); WRITE(std_out,FMT='(a)') 'Aerosol input from marine average, see documentation for full details'
      CASE(3); WRITE(std_out,FMT='(a)') 'Aerosol input from marine arctic, see documentation for full details'
      CASE(4); WRITE(std_out,FMT='(a)') 'Aerosol input from clean continental, see documentation for full details'
      CASE(5); WRITE(std_out,FMT='(a)') 'Aerosol input from polluted, see documentation for full details'
    END SELECT

    !***********************************
    !    --- temperature profile ---
    !***********************************
    IF (S%iupadiabat.eqv..FALSE.) THEN
      SELECT CASE (S%envprofile)
        CASE(1); WRITE(std_out,FMT='(a)') 'Temperature profile input from user defined profile'
        CASE(2); WRITE(std_out,FMT='(a)') 'Temperature profile input from summer profile, see documentation for full details'
        CASE(3); WRITE(std_out,FMT='(a)') 'Temperature profile input from winter profile, see documentation for full details'
      END SELECT
    END IF

    !***********************************
    !    --- Aerosol init method ---
    !***********************************
    SELECT CASE (S%initaer)
      CASE(1); WRITE(std_out,FMT='(a)') 'Aerosol distribution initialisation method: default'
      CASE(2); WRITE(std_out,FMT='(a)') 'Aerosol distribution initialisation method: m7'
    END SELECT

    !***********************************
    !  --- Wavelengths init method ---
    !***********************************
    SELECT CASE (S%initwav)
      CASE(1); WRITE(std_out,FMT='(a)') 'Wavelengths input from user-defined list'
      CASE(2); WRITE(std_out,FMT='(a)') 'Wavelengths input from king-air list'
      CASE(3); WRITE(std_out,FMT='(a)') 'Wavelengths input from ukesm1 list'
      CASE(4); WRITE(std_out,FMT='(a)') 'Wavelengths input from activate list'
    END SELECT

    !***********************************
    !     --- Rebin init method ---
    !***********************************
    SELECT CASE (S%initrebin)
      CASE(1); WRITE(std_out,FMT='(a)') 'Limits for rebinning input from user-defined list'
      CASE(2); WRITE(std_out,FMT='(a)') 'Limits for rebinning input from maseii list'
      CASE(3); WRITE(std_out,FMT='(a)') 'Limits for rebinning input from activate list'
    END SELECT
    WRITE(std_out,FMT='(a)') ' '

    !***********************************
    !      --- Integer switches ---
    !***********************************
    WRITE(std_out,FMT='(a)') halfhorizontalline('_')
    WRITE(std_out,FMT='(a)')             'Integer switches'
    WRITE(std_out,FMT='(a,i1,a,i1,a,i1)')     'initflag : ',S%initflag,',  envprofile      : ',S%envprofile, &
                                              ',  initaer :    ',S%initaer
    WRITE(std_out,FMT='(a,i1,a,i1,a,a4,a,a4)')'initwav  : ',S%initwav, ',  ccn_output_type : ',S%ccn_output_type, &
                                              ',  vcycles : ',TRIM(ADJUSTL(int2str(S%vcycles))),& !nicer formatting
                                              ',  kprecip : ',TRIM(ADJUSTL(int2str(S%kprecip)))

    !***********************************
    !      --- Logical switches ---
    !***********************************
    WRITE(std_out,FMT='(a)') ' '
    WRITE(std_out,FMT='(a)')             'Logical switches'
    WRITE(std_out,FMT='(a,L1,a,L1,a,L1)') 'iupconst    : ',S%iupconst, ',  istoptop    : ', S%istoptop,   &
                                          ',  istopheight : ',S%istopheight
    WRITE(std_out,FMT='(a,L1,a,L1,a,L1)') 'iaerenv     : ',S%iaerenv,  ',  irainfall   : ', S%irainfall,  &
                                          ',  iupadiabat  : ',S%iupadiabat
    WRITE(std_out,FMT='(a,L1,a,L1,a,L1)') 'interp      : ',S%interp,   ',  ihoutputs   : ', S%ihoutputs,  &
                                          ',  iendssmax   : ',S%iendssmax
    WRITE(std_out,FMT='(a,L1)')           'output_logs : ',S%output_logs
    WRITE(std_out,FMT='(a)')              ' '

    !***********************************
    !    --- Developer switches ---
    !***********************************
    IF ( (S%variable_timestep.eqv..TRUE.) .OR. &
          (S%interpolate_activated_fraction.eqv..FALSE.) ) THEN
      WRITE(std_out,FMT='(a)') halfhorizontalline('_')
      WRITE(std_out,FMT='(a)')    'Developer options'
      IF (S%variable_timestep.eqv..TRUE.) THEN
        WRITE(std_out,FMT='(a,L1)') 'variable_timestep: ', S%variable_timestep
      END IF
      IF (S%interpolate_activated_fraction.eqv..FALSE.) THEN
        WRITE(std_out,FMT='(a,L1)') 'interpolate_activated_fraction: ', S%interpolate_activated_fraction
      END IF
      WRITE(std_out,FMT='(a)')    ' '
    END IF

    !***********************************
    !          --- Vcycles ---
    !***********************************
    IF (S%vcycles.gt.0) THEN
      WRITE(std_out,FMT='(a)') halfhorizontalline('_')
      WRITE(std_out,FMT='(a)')       'Vcycles'
      WRITE(std_out,FMT='(a,f7.3)')  'Velocity during ascent  :', S%updraft
      WRITE(std_out,FMT='(a,f7.3)')  'Velocity during descent :', -S%downdraft
      WRITE(std_out,FMT='(a)')       ' '
    END IF

    !***********************************
    ! --- aerosol types & bins check ---
    !***********************************
    WRITE(std_out,FMT='(a)') halfhorizontalline('_')
    WRITE(std_out,FMT='(a)')    'Aerosol types and bins'
    WRITE(std_out,FMT='(a,i4)') 'S%nat    (different aerosol types) : ', S%nat
    WRITE(std_out,FMT='(a,i4)') 'S%na     (dry size bins per type)  : ', S%na
    WRITE(std_out,FMT='(a,i4)') 'S%na_coa (precipitation size bins) : ', S%na_coa
    WRITE(std_out,FMT='(a)')    ' '

    !***********************************
    !          --- inputs ---
    !***********************************
    WRITE(std_out,FMT='(a)') halfhorizontalline('_')
    WRITE(std_out,FMT='(a)')       'Initial parcel properties'
    WRITE(std_out,FMT='(a,f10.2)') 'Updraft velocity         [m/s] : ', B%zu
    WRITE(std_out,FMT='(a,f10.2)') 'Relative humidity          [%] : ', S%initial_relhum
    WRITE(std_out,FMT='(a,f10.2)') 'Parcel temperature         [K] : ', B%zt
    WRITE(std_out,FMT='(a,f10.2)') 'Parcel pressure           [Pa] : ', B%zp
    WRITE(std_out,FMT='(a,f10.2)') 'Parcel height              [m] : ', B%zh
    WRITE(std_out,FMT='(a,f10.2)') 'Parcel radius              [m] : ', B%zrad
    WRITE(std_out,FMT='(a,f10.2)') 'Cloud depth                [m] : ', S%cloud_depth
    WRITE(std_out,FMT='(a,f10.2)') 'Surface tension         [mN/m] : ', S%surf_tens
    WRITE(std_out,FMT='(a,f10.2)') 'Entrainment factor             : ', S%entrainment_param
    WRITE(std_out,FMT='(a,f10.2)') 'Mass accommodation coefficient : ', S%mass_accom
    WRITE(std_out,FMT='(a)')       ' '

    !***********************************
    !        --- time info ---
    !***********************************
    WRITE(std_out,FMT='(a)') halfhorizontalline('_')
    WRITE(std_out,FMT='(a)') 'Time information'
    WRITE(std_out,FMT='(a,f5.2)') 'dt    [s] : ', S%dt
    WRITE(std_out,FMT='(a,f5.2)') 'dtsub [s] : ', S%dtsub
    WRITE(std_out,FMT='(a)') ' '

    !***********************************
    !  --- aerosol mode properties ---
    !***********************************
    WRITE(std_out,FMT='(a)') halfhorizontalline('_')
    WRITE(std_out,FMT='(a)') 'Aerosol type & mode properties'
    WRITE(std_out,FMT='(a)') '______________________________'
    WRITE(std_out,FMT='(a)') '                Num. conc. [#/m3]  Mean radius [um]  GSD [nm] '
    DO it=1,S%nat
      DO mode=1,S%nmode(it)
        WRITE(std_out,FMT='(a,I1,a,I1,a,es17.4,a,f16.4,a,f8.4)') &
          'nat=',it, ', mode=',mode, ' : ', S%fn(it,mode), '  ', S%rmean(it,mode), '  ', S%sig(it,mode)
      END DO
    END DO
    WRITE(std_out,FMT='(a)') ' '

    !***********************************
    !  --- aerosol species masses ---
    !***********************************
    WRITE(std_out,FMT='(a)') halfhorizontalline('_')
    WRITE(std_out,FMT='(a)') 'Mass fractions'
    WRITE(std_out,FMT='(a)') '______________'
    WRITE(std_out,FMT='(a)') '            h2so4  (nh4)hso4  (nh4)2so4  Org. Carb   Bl. Carb       Dust    Seasalt '
    DO it=1,S%nat
      WRITE(std_out,FMT='(a,I1,a,7(f8.4,a))') 'nat=' ,it,' :  ',(S%fm_aer(it,jt),'   ',jt=1,nmass_species)
    END DO
    WRITE(std_out,FMT='(a)') ' '

    !***********************************
    !      --- aerosol header ---
    !***********************************
    WRITE(std_out,FMT='(a)') halfhorizontalline('_')
    WRITE(char1,*) S%nat
    WRITE(std_out,FMT='(a,'//TRIM(ADJUSTL(char1))//'a12,a12)')   &
      'Information for aerosol type : ', ('nat='//TRIM(ADJUSTL(int2str(jt))), jt=1, S%nat), 'Across'
    WRITE(std_out,FMT='(a,'//TRIM(ADJUSTL(char1))//'a12,a12)')   &
      '                             : ', (' ', jt=1, S%nat), 'aer types'

    !***********************************
    ! --- number concentration and ---
    !      --- mixing ratios ---
    !***********************************
    WRITE(std_out,FMT=902)     'Number concentration   [#/g] : ',      (SUM(B%fa(jt, :)), jt=1, S%nat), SUM(B%fa(1:S%nat, :))
    WRITE(std_out,FMT=903) S%specl(iso4a), '         [molec/g] : ', (DI%so4a_t0(jt), jt=1, S%nat), DI%so4a_t0(naer_p1)
    WRITE(std_out,FMT=903) S%specl(iorgt), '         [molec/g] : ', (SUM(B%fa(jt,:)*(B%xliq(iorgm,jt,:) + &
                                                                    B%xliq(iorgt,jt,:))),jt=1,S%nat),&
                                                                  SUM(B%fa(1:S%nat,:)*(B%xliq(iorgm,1:S%nat,:)+&
                                                                  B%xliq(iorgt,1:S%nat,:)))
    WRITE(std_out,FMT=903) S%specl(ibc),   '           [mug/g] : ', (SUM(B%fa(jt, :)*B%xliq(ibc, jt, :)), jt=1, S%nat), &
                                                                  SUM(B%fa(1:S%nat, :)*B%xliq(ibc, 1:S%nat, :))
    WRITE(std_out,FMT=903) S%specl(idust), '           [mug/g] : ', (SUM(B%fa(jt, :)*B%xliq(idust, jt, :)), jt=1, S%nat), &
                                                                  SUM(B%fa(1:S%nat, :)*B%xliq(idust, 1:S%nat, :))
    WRITE(std_out,FMT=903) 'seasalt Cl', '         [molec/g] : ', (SUM(B%fa(jt, :)*B%xliq(iclm, jt, :)), jt=1, S%nat), &
                                                                  SUM(B%fa(1:S%nat, :)*B%xliq(iclm, 1:S%nat, :))
    WRITE(std_out,FMT='(a)') ' '

    !***********************************
    !         --- volumes ---
    !***********************************
    WRITE(std_out,FMT=902)     'dry volume            [m3/g] : ', (pi43*SUM(B%fa(jt, :)*B%rap(jt, :)**3), jt=1, S%nat), &
                                                                  pi43*SUM(B%fa(1:S%nat, :)*B%rap(1:S%nat, :)**3)
    WRITE(std_out,FMT=903) S%specl(iso4a), '            [m3/g] : ', & ! (DI%so4a_t0(jt)*wh2so4/(dh2so4*1.0e6*avo),jt=1,S%nat)
                                                                      (DI%so4a_t0(jt)*wnh4hso4/(dnh4hso4*1.0e6*avo), jt=1, S%nat), &
                                                                      SUM(DI%so4a_t0(1:S%nat)*wnh4hso4/(dnh4hso4*1.0e6*avo))
    WRITE(std_out,FMT=903) S%specl(iorgt), '            [m3/g] : ', (SUM(B%fa(jt,:)*(B%xliq(iorgm,jt,:) + B%xliq(iorgt,jt,:))*&
                                                                      woc/(doc*1.0e6*avo)), jt=1, S%nat), &
                                                                      SUM(B%fa(1:S%nat,:)*(B%xliq(iorgm,1:S%nat,:) &
                                                                      + B%xliq(iorgt,1:S%nat,:)) * &
                                                                      woc/(doc*1.0e6*avo))
    WRITE(std_out,FMT=903) S%specl(ibc),   '            [m3/g] : ', (SUM(B%fa(jt,:)*B%xliq(ibc, jt, :)*1e-12/dbc), jt=1,S%nat),&
                                                                      SUM(B%fa(1:S%nat, :)*B%xliq(ibc, 1:S%nat, :)*1e-12/dbc)
    WRITE(std_out,FMT=903) S%specl(idust), '            [m3/g] : ', (SUM(B%fa(jt,:)*B%xliq(idust,jt,:)*1e-12/ddust),jt=1,S%nat),&
                                                                      SUM(B%fa(1:S%nat, :)*B%xliq(idust, 1:S%nat, :)*1e-12/ddust)
    WRITE(std_out,FMT=903)'seasalt Cl',  '            [m3/g] : ',(SUM(B%fa(jt,:)*B%xliq(iclm,jt,:)*wnacl/(dnacl*1.0e6*avo)),&
                                                                      jt=1,S%nat), &
                                                                      SUM(B%fa(1:S%nat,:)*B%xliq(iclm,1:S%nat,:) * &
                                                                      wnacl/(dnacl*1.0e6*avo))
    WRITE(std_out,FMT='(a)') ' '

    902 FORMAT(a,6es12.3)
    903 FORMAT(2a,6es12.3)

    RETURN
  END SUBROUTINE display_initial


  !-----------------------------------------------------------------------------
  !> Calculates output data, and displays useful information to standard out.
  IMPURE SUBROUTINE quicklook(S, B, OP, DI)
    TYPE(setup), INTENT(IN) :: S            !< setup parameters
    TYPE(bubble), INTENT(IN) :: B           !< bubble properties
    TYPE(opticals), INTENT(IN) :: OP        !< optical properties
    TYPE(diagnostics), INTENT(INOUT) :: DI  !< diagnostic outputs

    INTEGER :: jt
    CHARACTER(len=16) :: char1

    INTEGER :: criteria

    CHARACTER(len=*), PARAMETER :: routine_name = 'quicklook'

    !-----------------------------------
    CALL calculate_all(S, B, DI)

    !*******************************************************
    !                   --- Title ---
    !*******************************************************
    CALL bannermessage('Simulation output quicklook')

    !*******************************************************
    !             --- simulation info ---
    !*******************************************************
    WRITE(std_out,FMT='(a)')      ' '
    WRITE(std_out,FMT=1002)       'Time                      [s] : ', B%ztime
    WRITE(std_out,FMT=1002)       'Pressure                 [Pa] : ', B%zp
    WRITE(std_out,FMT=1002)       'Temperature               [K] : ', B%zt
    WRITE(std_out,FMT=1002)       'Air density            [g/m3] : ', B%rhoa
    WRITE(std_out,FMT=1002)       'Altitude                  [m] : ', B%zh
    IF (B%zh-DI%cloud_base.gt.0.0_wp) THEN
      WRITE(std_out,FMT=1002)     'Altitude above cloud base [m] : ', B%zh-DI%cloud_base
      WRITE(std_out,FMT=1002)     'Cloud base                [m] : ', DI%cloud_base
    ELSE
      WRITE(std_out,FMT='(a)')    'Cloud base                [m] : WARNING, cloud base not found'
    END IF
    WRITE(std_out,FMT=1004)       'Supersaturation           [%] : ', B%zssat*100.0_wp
    WRITE(std_out,FMT=1004)       'Maximum supersaturation   [%] : ', B%smax*100.0_wp
    WRITE(std_out,FMT='(a)')      ' '

    !*******************************************************
    !     --- Comparing activated fractions header ---
    !*******************************************************
    WRITE(char1,*) S%nat
    WRITE(std_out,FMT='(a)') horizontalline('_')
    WRITE(std_out,FMT='(a,'//TRIM(ADJUSTL(char1))//'a12,3a12)') &
      'Comparing activation criteria     : ', ('aerosol='//TRIM(ADJUSTL(int2str(jt))), jt=1, S%nat), &
      'Across all', 'Coalesced', 'Across aer'
    WRITE(std_out,FMT='(a,'//TRIM(ADJUSTL(char1))//'a12,3a12)') &
      '                                  : ', ('', jt=1, S%nat), &
      'aerosols',          ' ', 'type & coa'
    WRITE(std_out,FMT='(a)') horizontalline('_')

    !*******************************************************
    !            --- Activated fractions ---
    !*******************************************************
    DO criteria = 1, nact_criteria
      WRITE(std_out,FMT=1005) 'Activated fraction [criteria ',criteria,']   : ', &
                              (DI%frac_act(jt,criteria), jt=1, S%nat), &
                              (DI%frac_act(jt,criteria), jt=naer_p1, naer_p3)
    END DO
    WRITE(std_out,FMT='(a)') ' '


    !*******************************************************
    !            --- Microphysical header ---
    !*******************************************************
    WRITE(char1,*) S%nat
    WRITE(std_out,FMT='(a)') horizontalline('_')
    WRITE(std_out,FMT='(a,'//TRIM(ADJUSTL(char1))//'a12,3a12)') &
      'Microphysical output for          : ', ('aerosol='//TRIM(ADJUSTL(int2str(jt))), jt=1, S%nat), &
      'Across all', 'Coalesced', 'Across aer'
    WRITE(std_out,FMT='(a,'//TRIM(ADJUSTL(char1))//'a12,3a12)') &
      'activated drops                   : ', ('', jt=1, S%nat), &
      'aerosols',          ' ', 'type & coa'
    WRITE(std_out,FMT='(a)') horizontalline('_')

    !*******************************************************
    !          --- Aerosol activation info ---
    !*******************************************************
    criteria = 1
    WRITE(std_out,FMT=1001) 'Initial aerosols          [#/cm3] : ', &
                            (DI%fa_t0(jt)*B%rhoa*1e-6, jt=1, S%nat), (DI%fa_t0(jt)*B%rhoa*1e-6, jt=naer_p1, naer_p3) !CARE: multiply by rhoa*1e-6 to get correct units

    WRITE(std_out,FMT=1001) 'Activated aerosols        [#/cm3] : ', &
                            (DI%fa_act(jt,criteria), jt=1,S%nat), (DI%fa_act(jt,criteria), jt=naer_p1, naer_p3)

    WRITE(std_out,FMT=1001) 'Activated fraction                : ', &
                            (DI%frac_act(jt,criteria), jt=1, S%nat), &
                            (DI%frac_act(jt,criteria), jt=naer_p1, naer_p3)

    WRITE(std_out,FMT=1001) 'Min dry activation radius    [nm] : ', &
                            (DI%ra_act(jt,criteria), jt=1, S%nat)
    WRITE(std_out,FMT='(a)') ' '

    !*******************************************************
    !                   --- Radii ---
    !*******************************************************
    criteria = 1
    WRITE(std_out,FMT=1001) 'Volume mean droplet radius   [um] : ', &
                            (DI%rvmean_act(jt,criteria), jt=1, S%nat), (DI%rvmean_act(jt,criteria), jt=naer_p1, naer_p3)

    WRITE(std_out,FMT=1001) 'Mean droplet radius          [um] : ', &
                            (DI%rmean_act(jt,criteria), jt=1, S%nat), (DI%rmean_act(jt,criteria), jt=naer_p1, naer_p3)

    WRITE(std_out,FMT=1001) 'Droplet effective radius [um]     : ', &
                            (DI%reff_act(jt,criteria), jt=1, S%nat), (DI%reff_act(jt,criteria), jt=naer_p1, naer_p3)

    WRITE(std_out,FMT=1001) 'Std. dev. of droplet radius  [um] : ', &
                            (DI%rstdev_act(jt,criteria), jt=1, S%nat), (DI%rstdev_act(jt,criteria), jt=naer_p1, naer_p3)

    !*******************************************************
    !               --- Liquid water ---
    !*******************************************************
    criteria = 1
    WRITE(std_out,FMT=1000) 'Liquid water content  [m3/m3_air] : ', &
                            (DI%va_act(jt,criteria), jt=1, S%nat), (DI%va_act(jt,criteria), jt=naer_p1, naer_p3)

    WRITE(std_out,FMT=1001) 'Relative liquid water content [%] : ', &
                            (DI%va_act(jt,criteria)/MAX(DI%va_act(naer_p3,criteria), eps)*100.0_wp, jt=1, S%nat), &
                            (DI%va_act(jt,criteria)/MAX(DI%va_act(naer_p3,criteria), eps)*100.0_wp, jt=naer_p1, naer_p3)
    WRITE(std_out,FMT='(a)') ' '

    !*******************************************************
    !            --- Optical properties ---
    !*******************************************************
    WRITE(std_out,FMT='(a,f6.1,a,7f12.3)') 'Cloud optical depth (at ', OP%wavelengths(1)*1.0e9, 'nm) : ', &
                                            (OP%COD_act(jt,1,1), jt=1,S%nat), (OP%COD_act(jt,1,1), jt=naer_p1,naer_p3)
    WRITE(std_out,FMT='(a,f6.1,a,7f12.3)') 'Albedo              (at ', OP%wavelengths(1)*1.0e9, 'nm) : ', &
                                            (OP%albedo_act(jt,1,1), jt=1,S%nat), (OP%albedo_act(jt,1,1), jt=naer_p1,naer_p3)
    WRITE(std_out,FMT='(a)') ' '

    !*******************************************************
    !              --- Criteria note ---
    !*******************************************************
    criteria = 1
    WRITE(std_out,FMT='(a,I1)') 'Note: Displaying results for activation criteria ', criteria
    WRITE(std_out,FMT='(a)') ' '

    !*******************************************************
    !     --- Microphysical header for interstitial ---
    !*******************************************************
    criteria = 1
    WRITE(char1,*) S%nat
    WRITE(std_out,FMT='(a)') horizontalline('_')
    WRITE(std_out,FMT='(a,'//TRIM(ADJUSTL(char1))//'a12,3a12)') &
      'Microphysical output for          : ', ('aerosol='//TRIM(ADJUSTL(int2str(jt))), jt=1, S%nat), &
      'Across all'
    WRITE(std_out,FMT='(a,'//TRIM(ADJUSTL(char1))//'a12,3a12)') &
      'interstitial drops                : ', ('', jt=1, S%nat), &
      'aerosols'
    WRITE(std_out,FMT='(a)') horizontalline('_')


    ! WRITE(std_out,FMT=1001) 'Volume mean droplet radius   [um] : ', &
    !                         (rvmean_int(jt,criteria), jt=1, S%nat), rvmean_int(naer_p1,criteria)

    ! WRITE(std_out,FMT=1001) 'Mean droplet radius          [um] : ', &
    !                         (rmean_int(jt,criteria), jt=1, S%nat), rmean_int(naer_p1,criteria)

    ! WRITE(std_out,FMT=1001) 'Droplet effective radius                  : ', &
    !                         (reff_int(jt,criteria), jt=1, S%nat), reff_int(naer_p1,criteria)

    ! WRITE(std_out,FMT=1001) 'Std. dev. of droplet radius  [um] : ', &
    !                         (rstdev_int(jt,criteria), jt=1, S%nat), rstdev_int(naer_p1,criteria)

    !*******************************************************
    !           --- Liquid water content ---
    !*******************************************************
    criteria = 1
    WRITE(std_out,FMT=1000) 'Liquid water content  [m3/m3_air] : ', &
                            (DI%va_int(jt,criteria), jt=1, S%nat), DI%va_int(naer_p1,criteria)

    WRITE(std_out,FMT=1001) 'Relative liquid water content [%] : ', &
                            (DI%va_int(jt,criteria)/MAX(DI%va_int(naer_p1,criteria), eps)*100.0_wp, jt=1, S%nat), &
                            DI%va_int(naer_p1,criteria)/MAX(DI%va_int(naer_p1,criteria), eps)*100.0_wp
    WRITE(std_out,FMT='(a)') ' '

    !*******************************************************
    !            --- Optical properties ---
    !*******************************************************
    WRITE(std_out,FMT='(a,f6.1,a,7f12.3)') 'Cloud optical depth (at ', OP%wavelengths(1)*1.0e9, 'nm) : ', &
                                            (OP%COD_int(jt,1,1), jt=1,S%nat), OP%COD_int(naer_p1,1,1)
    WRITE(std_out,FMT='(a,f6.1,a,7f12.3)') 'Albedo              (at ', OP%wavelengths(1)*1.0e9, 'nm) : ', &
                                            (OP%albedo_int(jt,1,1), jt=1,S%nat), OP%albedo_int(naer_p1,1,1)
    WRITE(std_out,FMT='(a)') ' '

    !*******************************************************
    !              --- Criteria note ---
    !*******************************************************
    criteria = 1
    WRITE(std_out,FMT='(a,I1)') 'Note: Displaying results for activation criteria ', criteria
    WRITE(std_out,FMT='(a)') ' '

    !*******************************************************
    !     --- header for activated and interstitial ---
    !*******************************************************
    WRITE(char1,*) S%nat
    WRITE(std_out,FMT='(a)') horizontalline('_')
    WRITE(std_out,FMT='(a,'//TRIM(ADJUSTL(char1))//'a12,3a12)') &
      'Microphysical output for          : ', ('aerosol='//TRIM(ADJUSTL(int2str(jt))), jt=1, S%nat), &
      'Across all', 'Coalesced', 'Across aer'
    WRITE(std_out,FMT='(a,'//TRIM(ADJUSTL(char1))//'a12,3a12)') &
      'activated & interstitial drops    : ', ('', jt=1, S%nat), &
      'aerosols',          ' ', 'type & coa'
    WRITE(std_out,FMT='(a)') horizontalline('_')

    !*******************************************************
    ! --- ? ---
    !*******************************************************
    ! WRITE(std_out,FMT=1001) 'Volume mean droplet radius   [um] : ', &
    !                         (rvmean(jt), jt=1, S%nat), (rvmean(jt), jt=naer_p1, naer_p3)

    ! WRITE(std_out,FMT=1001) 'Mean droplet radius          [um] : ', &
    !                         (rmean(jt), jt=1, S%nat), (rmean(jt), jt=naer_p1, naer_p3)

    ! WRITE(std_out,FMT=1001) 'Drolet effective radius                  : ', &
    !                         (reff(jt), jt=1, S%nat), (reff(jt), jt=naer_p1, naer_p3)

    ! WRITE(std_out,FMT=1001) 'Std. dev. of droplet radius  [um] : ', &
    !                         (rstdev(jt), jt=1, S%nat), (rstdev(jt), jt=naer_p1, naer_p3)

    !*******************************************************
    !           --- Liquid water content ---
    !*******************************************************
    WRITE(std_out,FMT=1000) 'Liquid water content  [m3/m3_air] : ', &
                            (DI%va(jt), jt=1, S%nat), (DI%va(jt), jt=naer_p1, naer_p3)

    WRITE(std_out,FMT=1001) 'Relative liquid water content [%] : ', &
                            (DI%va(jt)/MAX(DI%va(naer_p3), eps)*100.0_wp, jt=1, S%nat), &
                            (DI%va(jt)/MAX(DI%va(naer_p3), eps)*100.0_wp, jt=naer_p1, naer_p3)
    WRITE(std_out,FMT='(a)') ' '

    !*******************************************************
    !            --- Optical properties ---
    !*******************************************************
    WRITE(std_out,FMT='(a,f6.1,a,7f12.3)') 'Cloud optical depth (at ', OP%wavelengths(1)*1.0e9, 'nm) : ', &
                                            (OP%COD(jt,1), jt=1,S%nat), (OP%COD(jt,1), jt=naer_p1,naer_p3)
    WRITE(std_out,FMT='(a,f6.1,a,7f12.3)') 'Albedo              (at ', OP%wavelengths(1)*1.0e9, 'nm) : ', &
                                            (OP%albedo(jt,1), jt=1,S%nat), (OP%albedo(jt,1), jt=naer_p1,naer_p3)
    WRITE(std_out,FMT='(a)') ' '


    !*******************************************************
    !             --- chemistry header ---
    !*******************************************************
    WRITE(char1,*) S%nat
    WRITE(std_out,FMT='(a)') horizontalline('_')
    WRITE(std_out,FMT='(a,'//TRIM(ADJUSTL(char1))//'a12,3a12)') &
      'Chemistry for activated drops     : ', ('aerosol='//TRIM(ADJUSTL(int2str(jt))), jt=1, S%nat), &
      'Across all', 'Coalesced', 'Across aer'
    WRITE(std_out,FMT='(a,'//TRIM(ADJUSTL(char1))//'a12,3a12)') &
      '                                  : ', ('', jt=1, S%nat), &
      'aerosols',          ' ', 'type & coa'
    WRITE(std_out,FMT='(a)') horizontalline('_')


    !*******************************************************
    !              --- chemistry info ---
    !*******************************************************
    criteria = 1
    WRITE(std_out,FMT=1000) 'Aerosol sulphate    [molecules/g] : ', &
                            (DI%saer_act(jt,criteria), jt=1, S%nat), (DI%saer_act(jt,criteria), jt=naer_p1, naer_p3)

    WRITE(std_out,FMT=1000) 'Sulphate from H2O2  [molecules/g] : ', &
                            (DI%sper_act(jt,criteria), jt=1, S%nat), (DI%sper_act(jt,criteria), jt=naer_p1, naer_p3)

    WRITE(std_out,FMT=1000) 'Sulphate from O3    [molecules/g] : ', &
                            (DI%so3_act(jt,criteria), jt=1, S%nat), (DI%so3_act(jt,criteria), jt=naer_p1, naer_p3)

    WRITE(std_out,FMT=1001) 'Activated sulphate            [%] : ', &
                            (DI%saer_act(jt,criteria)/MAX(DI%so4a_t0(jt), eps)*100.0_wp, jt=1, S%nat), &
                            (DI%saer_act(naer_p1,criteria)/MAX(DI%so4a_t0(naer_p1), eps)*100.0_wp)

    ! WRITE(std_out,FMT=1001) 'Sulphate formed vs. activated [%] : ', &
    !                         ((sper_act(jt,criteria)+so3_act(jt,criteria))/MAX(saer_act(jt,criteria), eps)*100., jt=1, S%nat), &
    !                         (sper_act(naer_p1,criteria) + so3_act(naer_p1,criteria))/MAX(saer_act(naer_p1,criteria), eps)*100.

    ! WRITE(std_out,FMT=1001) 'Sulphate formed vs. in mode   [%] : ', &
    !                         ((sper_act(jt,criteria)+so3_act(jt,criteria))/MAX(DI%so4a_t0(jt),eps)*100., jt=1, S%nat), &
    !                         (sper_act(naer_p1,criteria) + so3_act(naer_p1,criteria))/MAX(DI%so4a_t0(naer_p1), eps)*100.

    ! WRITE(std_out,FMT=1001) 'Sulphate formed by O3 vs. all [%] : ', &
    !                         (so3_act(jt,criteria)/MAX(sper_act(jt,criteria) + so3_act(jt,criteria), eps)*100., jt=1, S%nat), &
    !                         (so3_act(naer_p1,criteria)/MAX(sper_act(naer_p1,criteria) + so3_act(naer_p1,criteria), eps)*100.0_wp)

    IF (DI%ph_act(naer_p2,criteria).ne.nonsense) THEN
      WRITE(std_out,FMT=1001) 'Cloud water pH                 : ', &
                              (DI%ph_act(jt,criteria), jt=1, S%nat), ( DI%ph_act(jt,criteria), jt=naer_p1, naer_p3)
    ELSE
      WRITE(std_out,FMT='(a,'//int2str(S%nat+1)//'f12.3,2a)') 'Cloud water pH                    : ', &
                              (DI%ph_act(jt,criteria), jt=1, S%nat), DI%ph_act(naer_p1,criteria), '         n/a', '         n/a'
    END IF
    WRITE(std_out,FMT='(a)') ' '


    !*******************************************************
    !                 --- rainfall ---
    !*******************************************************
    WRITE(std_out,FMT='(a)') halfhorizontalline('_')
    IF (B%zrainpar(1) .gt. 0.0_wp) THEN
      WRITE(std_out,FMT=1003) 'Total rainfall               [mm/h] : ', B%zrainpar(1)
      WRITE(std_out,FMT=1003) 'Mean raindrop size             [mm] : ', B%zrainpar(2)*1e3_wp !!(1e3 converting from m to mm)
      WRITE(std_out,FMT=1003) 'Accumulated rainfall           [mm] : ', B%zrainpar(3)
      WRITE(std_out,FMT=1003) 'Number of raindrops [# g_air-1 s-1] : ', B%zrainpar(4)
      WRITE(std_out,FMT=1003) 'Rain pH                             : ', B%zrainpar(5)
    ELSE
      WRITE(std_out,FMT=1003) 'No rainfall'
    END IF
    WRITE(std_out,FMT='(a)') ' '


    !*******************************************************
    !                  --- Charges ---
    !*******************************************************
    WRITE(std_out,FMT='(a)') halfhorizontalline('_')
    IF (DI%totalcharge(1) .gt. 0.0_wp) THEN
      WRITE(std_out,FMT='(a,es12.6,a,es12.6,a)') 'Total number of electrical charges : ', &
        DI%totalcharge(1), ' /g_air,  ', DI%totalcharge(2),' mol/m3'
    ELSE
      WRITE(std_out,FMT=1003) 'Cloud has no electrical charge'
    END IF
    WRITE(std_out,FMT='(a)') ' '


    !***********************************
    !      --- string formats ---
    !***********************************
    1000  FORMAT(a, 8es12.3)
    1001  FORMAT(a, 8f12.3)
    1002  FORMAT(a, f12.2)
    1003  FORMAT(a, f12.3)
    1004  FORMAT(a, f12.4)
    1005  FORMAT(a, I1,a,8f12.3)

    RETURN
  END SUBROUTINE quicklook


  !-----------------------------------------------------------------------------
  !> Perform rebinning. This takes the droplet spectra `fa` (which has an
  !! aerosol number concentration for each type across `S%na` size bins), and
  !! rebins to `fa_rebin`, where the bins are determined by rebin_sizelims.
  !! rebin_sizelims are provided by the loaded rebin input file.
  PURE SUBROUTINE calculate_rebin(S, B, fa_rebin)
    TYPE(setup), INTENT(IN) :: S
    TYPE(bubble), INTENT(IN) :: B
    REAL(wp), INTENT(OUT) :: fa_rebin(naer,S%nbin) !< the rebinned `fa`. [particles g_air-1]

    INTEGER :: jt, jb

    CHARACTER(len=*), PARAMETER :: routine_name = 'calculate_rebin'

    DO jt=1, S%nat
      DO jb=1, S%nbin
        fa_rebin(jt,jb) = SUM(B%fa(jt,1:S%na), MASK=((B%rd(jt,1:S%na)>S%rebin_sizelims(jb,1)).AND.&
        (B%rd(jt,1:S%na)<=S%rebin_sizelims(jb,2))))
      END DO
    END DO

    RETURN
  END SUBROUTINE calculate_rebin


  !-----------------------------------------------------------------------------
  !> This is an older rebinning method, similar to `calculate_rebin`. However,
  !! currently only works only for one aerosol type. This outputs the variable
  !! `fa_rebin_alt`.
  IMPURE SUBROUTINE calculate_rebin2(S, B, rr, rrc, rr3, rr3c, ffr, ffrc)
    TYPE(setup), INTENT(IN) :: S
    TYPE(bubble), INTENT(IN) :: B
    REAL(wp), INTENT(IN) :: rr(S%nbinc)       !< FIXME: fill this description
    REAL(wp), INTENT(IN) :: rrc(S%nbinc)      !< FIXME: fill in descriptions
    REAL(wp), INTENT(IN) :: rr3(S%nbinc)      !< FIXME: fill in descriptions
    REAL(wp), INTENT(IN) :: rr3c(S%nbinc)     !< FIXME: fill in descriptions
    REAL(wp), INTENT(OUT) :: ffr(S%nbinc)     !< The rebinned aerosol number concentration for each bin and type [particles g_air-1] (rebinned `fa`)
    REAL(wp), INTENT(OUT) :: ffrc(S%nbinc)    !< The rebinned number concentration of precipitation sized drops [particles g_air-1] (rebinned `B%fa_coa`)

    INTEGER :: it, ia, ic, alt_index
    REAL(wp) :: rrmin                   !< lower bounds [m], read in from file
    REAL(wp) :: rrmax                   !< upper bounds [m], read in from file
    REAL(wp) :: rc, fac, rdtop

    LOGICAL, PARAMETER :: iprecip = .TRUE.   !< include precipitation in rebinning
    LOGICAL, PARAMETER :: ilog = .TRUE.      !< log or linear radius (currently does nothing!)

    CHARACTER(len=*), PARAMETER :: routine_name = 'calculate_rebin2'

    rrmin = rr(1)
    rrmax = rr(S%nbinc)

    ffr = 0.0_wp
    ffrc = 0.0_wp

    alt_index = 0

    DO it = 1, S%nat

      alt_index = alt_index + 1
      DO ia = 1, S%na

        rc = B%rd(it, ia)
        IF (rc .ge. rrmin .and. rc .lt. rrmax) THEN

          ic = 1
          DO WHILE (rc .gt. rr(ic))
            ic = ic + 1
            IF (ic .eq. S%nbinc + 1) THEN
              WRITE(umMessage,FMT='(a)') 'flag1a: error in rebin'
              CALL umPrint(umMessage,src=routine_name)
              cmessage = 'rebinning failed failed'
              icode = 1
              CALL ereport(module_name//':'//routine_name,icode,cmessage)
            END IF
          END DO

          fac = (rc**3 - rr3(ic - 1))/(rr3(ic) - rr3(ic - 1))
          IF (fac .lt. 0 .or. fac .gt. 1.0_wp) THEN
            WRITE(umMessage,FMT='(a)') 'flag1b: wrong rebin'
            CALL umPrint(umMessage,src=routine_name)
            cmessage = 'rebinning failed failed'
            icode = 1
            CALL ereport(module_name//':'//routine_name,icode,cmessage)
          END IF

          ffr(ic - 1) = ffr(ic - 1) + (1.0_wp - fac)*B%fa(it, ia)
          ffr(ic) = ffr(ic) + fac*B%fa(it, ia)

        END IF

      END DO
    END DO

    IF (iprecip .eqv. .TRUE.) THEN

      ! find max
      rdtop = rr(1)
      DO ic = 2, S%nbinc
        IF (ffr(ic) .gt. ffr(ic - 1)) rdtop = rr(ic)
      END DO

      DO ia = 1, S%na_coa

        rc = B%rd_coa(ia)
        IF (rc .ge. rdtop .and. rc .lt. rrmax) THEN

          ic = 1
          DO WHILE (rc .gt. rrc(ic))
            ic = ic + 1
            IF (ic .eq. S%nbinc + 1) THEN
              WRITE(umMessage,FMT='(a)') 'flag1c: error in rebin'
              CALL umPrint(umMessage,src=routine_name)
              cmessage = 'rebinning failed failed'
              icode = 1
              CALL ereport(module_name//':'//routine_name,icode,cmessage)

            END IF
          END DO

          fac = (rc**3 - rr3c(ic - 1))/(rr3c(ic) - rr3c(ic - 1))
          IF (fac .lt. 0 .or. fac .gt. 1.0_wp) THEN
            WRITE(umMessage,FMT='(a)') 'flag1d: wrong rebin'
            CALL umPrint(umMessage,src=routine_name)
            cmessage = 'rebinning failed failed'
            icode = 1
            CALL ereport(module_name//':'//routine_name,icode,cmessage)
          END IF

          ffrc(ic - 1) = ffrc(ic - 1) + (1 - fac)*B%fa_coa(ia)
          ffrc(ic) = ffrc(ic) + fac*B%fa_coa(ia)

        END IF

      END DO
    END IF

    DO ia = 1, S%nbinc
      ic = (ia - 1)/S%iccfac + 1
      ffr(ia) = ffr(ia) + ffrc(ic)/REAL(S%iccfac, KIND=wp)
    END DO

    RETURN

  END SUBROUTINE calculate_rebin2



  !-----------------------------------------------------------------------------
  !> Calculate all data
  IMPURE SUBROUTINE calculate_all(S, B, DI)
    TYPE(setup), INTENT(IN) :: S
    TYPE(bubble), INTENT(IN) :: B
    TYPE(diagnostics), INTENT(INOUT) :: DI

    INTEGER :: jt, ja, jl, criteria

    REAL(wp) :: fraction_unactivated(naer,S%na,nact_criteria)   !< fraction of particles unactivated

    CHARACTER(len=*), PARAMETER :: routine_name = 'calculate_all'

    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 0: Rebin the aerosol distribution
    CALL calculate_rebin(S, B, DI%fa_rebin)
    ! CALL calculate_rebin2(S, B, DI%rr, DI%rrc, DI%rr3, DI%rr3c, DI%ffr, DI%ffrc)
    ! NOTE: only rebin method 1 is done, as we only feed out fa_rebin, ...
    ! and rebin2 does not discern between aerosol types. 
    
    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 1: zero the activated and interstitial arrays
    DI%fa_act   = 0.0_wp;
    DI%va = 0.0_wp
    IF (.NOT.S%doing_um_run) THEN
      DI%fa_int   = 0.0_wp
      DI%va_act   = 0.0_wp;  DI%va_int   = 0.0_wp
      DI%saer_act = 0.0_wp;  DI%saer_int = 0.0_wp
      DI%sper_act = 0.0_wp;  DI%sper_int = 0.0_wp
      DI%so3_act  = 0.0_wp;  DI%so3_int  = 0.0_wp
    END IF

    DI%ra_act = nonsense ! set nonsense value

    DI%fa_sum = 0.0_wp
    DI%rvmean    = 0.0_wp
    DI%rmean     = 0.0_wp
    DI%rstdev    = 0.0_wp
    DI%rvariance = 0.0_wp
    IF (.NOT.S%doing_um_run) THEN
      DI%rvmean_act    = 0.0_wp; DI%rvmean_int     = 0.0_wp;
      DI%rmean_act     = 0.0_wp; DI%rmean_int      = 0.0_wp;
      DI%rstdev_act    = 0.0_wp; DI%rstdev_int     = 0.0_wp;
      DI%rvariance_act = 0.0_wp; DI%rvariance_int  = 0.0_wp;
    END IF

    DI%reff = nonsense

    IF (.NOT.S%doing_um_run) THEN
      DI%ph_act = 0.0_wp; DI%ph_int = 0.0_wp
    END IF


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! STEP 2: Calculate the activated fractions and ra_act
    CALL calculate_activated_fraction(S, B, DI)
    fraction_unactivated = 1.0_wp - DI%fraction_activated


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 3: Find activated fraction for each bin
    DO jt=1,S%nat
      DO ja=S%na,1,-1 ! loop down to get ra_act coming out right !TODO: I don't thin kthe loop order matters anymore, 
      ! change this to loop up and check for any changes in results.

        DI%rmean(jt)  = DI%rmean(jt)  + B%fa(jt, ja)*B%rd(jt, ja)
        DI%fa_sum(jt) = DI%fa_sum(jt) + B%fa(jt,ja) !easer to calculate this as we go
        DI%va(jt)     = DI%va(jt)     + B%fa(jt, ja)*pi43*B%rd(jt, ja)**3

        DO criteria = 1, nact_criteria
          CALL activated(criteria=criteria, activated_fraction=DI%fraction_activated(jt,ja,criteria) )
          CALL interstitial(criteria=criteria, unactivated_fraction=fraction_unactivated(jt,ja,criteria) )
        END DO

      END DO
    END DO
    !NOTE: units not yet in final form - this is done in step 13


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 4: Calculate total across all types
    jt=naer_p1
    DI%rmean(jt)  = SUM( DI%rmean(1:S%nat)  )
    DI%fa_sum(jt) = SUM( DI%fa_sum(1:S%nat) )
    DI%va(jt)     = SUM( DI%va(1:S%nat)     )
    DO criteria=1, nact_criteria
      !activated
      DI%fa_act(jt, criteria)    = SUM(DI%fa_act(1:S%nat, criteria)    )
      IF (.NOT.S%doing_um_run) THEN
        DI%va_act(jt, criteria)    = SUM(DI%va_act(1:S%nat, criteria)    )
        DI%saer_act(jt, criteria)  = SUM(DI%saer_act(1:S%nat, criteria)  )
        DI%sper_act(jt, criteria)  = SUM(DI%sper_act(1:S%nat, criteria)  )
        DI%so3_act(jt, criteria)   = SUM(DI%so3_act(1:S%nat, criteria)   )
        DI%rmean_act(jt, criteria) = SUM(DI%rmean_act(1:S%nat, criteria) )
      END IF
      !interstitial
      IF (.NOT.S%doing_um_run) THEN
        DI%fa_int(jt, criteria)    = SUM( DI%fa_int(1:S%nat, criteria)    )
        DI%va_int(jt, criteria)    = SUM( DI%va_int(1:S%nat, criteria)    )
        DI%saer_int(jt, criteria)  = SUM( DI%saer_int(1:S%nat, criteria)  )
        DI%sper_int(jt, criteria)  = SUM( DI%sper_int(1:S%nat, criteria)  )
        DI%so3_int(jt, criteria)   = SUM( DI%so3_int(1:S%nat, criteria)   )
        DI%rmean_int(jt, criteria) = SUM( DI%rmean_int(1:S%nat, criteria) )
      END IF
    END DO
    !NOTE: units not yet in final form - this is done in step 13


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 5: Calculate coalesced
    jt = naer_p2
    DO ja = 1, S%na_coa
      IF (B%fa_coa(ja) .gt. 0.0_wp) THEN
        DI%rmean(jt)  = DI%rmean(jt)  + B%fa_coa(ja)*B%rd_coa(ja)
        DI%fa_sum(jt) = DI%fa_sum(jt) + B%fa_coa(ja)
        DI%va(jt)     = DI%va(jt)     + B%fa_coa(ja)*pi43*B%rd_coa(ja)**3
        !activated
        DO criteria=1, nact_criteria
          DI%fa_act(jt,criteria)    = DI%fa_act(jt,criteria)    + B%fa_coa(ja)
          IF (.NOT.S%doing_um_run) THEN
            DI%va_act(jt,criteria)    = DI%va_act(jt,criteria)    + B%fa_coa(ja)*pi43*B%rd_coa(ja)**3
            DI%saer_act(jt,criteria)  = DI%saer_act(jt,criteria)  + B%xliq_coa(iso4a, ja)*B%fa_coa(ja)
            DI%sper_act(jt,criteria)  = DI%sper_act(jt,criteria)  + B%xliq_coa(iso4h, ja)*B%fa_coa(ja)
            DI%so3_act(jt,criteria)   = DI%so3_act(jt,criteria)   + B%xliq_coa(iso4o, ja)*B%fa_coa(ja)
            DI%rmean_act(jt,criteria) = DI%rmean_act(jt,criteria) + B%fa_coa(ja)*B%rd_coa(ja)
          END IF
        END DO
      END IF
      !! No interstitial, all coalesc'd drops are activated
    END DO
    !NOTE: units not yet in final form - this is done in step 13


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 6: Calculate total in water (activated only)
    DI%rmean(naer_p3)  = SUM( DI%rmean( naer_p1:naer_p2 ) )
    DI%fa_sum(naer_p3) = SUM( DI%fa_sum( naer_p1:naer_p2 ) )
    DI%va(naer_p3)     = SUM( DI%va( naer_p1:naer_p2 ) ) 
    IF (.NOT.S%doing_um_run) DI%va(naer+3)     = SUM( DI%va( naer+1:naer+2 ) )
    DO criteria=1, nact_criteria
      DI%fa_act(naer_p3, criteria)    = SUM( DI%fa_act( naer_p1:naer_p2, criteria ) )
      IF (.NOT.S%doing_um_run) THEN
      DI%va_act(naer_p3, criteria)    = SUM( DI%va_act( naer_p1:naer_p2, criteria ) )
      DI%saer_act(naer_p3, criteria)  = SUM( DI%saer_act( naer_p1:naer_p2, criteria ) )
      DI%sper_act(naer_p3, criteria)  = SUM( DI%sper_act( naer_p1:naer_p2, criteria ) )
      DI%so3_act(naer_p3, criteria)   = SUM( DI%so3_act( naer_p1:naer_p2, criteria ) )
      DI%rmean_act(naer_p3, criteria) = SUM( DI%rmean_act( naer_p1:naer_p2, criteria ) )
      END IF
    END DO
    !NOTE: units not yet in final form


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 7: Finish off rmean, rmean_act, and rmean_int by dividing through by number of activated/interstitial droplets
    WHERE ( DI%fa_sum .gt. 0.0_wp)
      DI%rmean = DI%rmean / DI%fa_sum
    END WHERE
    IF (.NOT.S%doing_um_run) THEN
      WHERE (DI%fa_act .gt. 0.0_wp)
        DI%rmean_act = DI%rmean_act / DI%fa_act
      END WHERE
      WHERE (DI%fa_int .gt. 0.0_wp)
        DI%rmean_int = DI%rmean_int / DI%fa_int
      END WHERE
    END IF
    !NOTE: rmean is still in metres here


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 8a: Calculate variance of mean radius per type
    DO jt = 1, S%nat
      DO ja = 1, S%na
        DI%rvariance(jt) = DI%rvariance(jt) + B%fa(jt,ja)*(B%rd(jt,ja) - DI%rmean(jt))**2

        IF (.NOT.S%doing_um_run) THEN
          ! for each activation criteria calculate the variance
          DO criteria = 1, nact_criteria
            ! CALL calculate_rvariance_act(criteria, DI%fraction_activated(jt,ja,criteria))
            ! CALL calculate_rvariance_int(criteria, fraction_unactivated(jt,ja,criteria))
          END DO
        END IF

      END DO

      ! divide through by fa to finish off variance calculation
      IF (DI%fa_sum(jt).gt.0.0_wp) DI%rvariance(jt) = DI%rvariance(jt) / DI%fa_sum(jt)

      IF (.NOT.S%doing_um_run) THEN
        DO criteria=1, nact_criteria
          IF (DI%fa_act(jt,criteria).gt.0.0_wp) DI%rvariance_act(jt,criteria) = & 
          DI%rvariance_act(jt,criteria) / DI%fa_act(jt,criteria)
          IF (DI%fa_int(jt,criteria).gt.0.0_wp) DI%rvariance_int(jt,criteria) = &
          DI%rvariance_int(jt,criteria) / DI%fa_int(jt,criteria)
        END DO
      END IF

    END DO
    ! Step 8b: Calculate variance of mean radius for the coalesced drops (all activated, so no interstitial)
    DO ja = 1, S%na_coa
      DI%rvariance(naer_p2) = DI%rvariance(naer_p2) + B%fa_coa(ja)*(B%rd_coa(ja) - DI%rmean(naer_p2) )**2
    END DO
    IF (DI%fa_sum(naer_p2).gt.0.0_wp) DI%rvariance(naer_p2) = DI%rvariance(naer_p2)/DI%fa_sum(naer_p2)

    IF (.NOT.S%doing_um_run) THEN
      DO criteria=1, nact_criteria
        DO ja = 1, S%na_coa
          DI%rvariance_act(naer_p2,criteria) = &
            DI%rvariance_act(naer_p2,criteria) + B%fa_coa(ja)*(B%rd_coa(ja) - DI%rmean_act(naer_p2,criteria) )**2
        END DO
        IF (DI%fa_act(naer_p2,criteria).gt.0.0_wp) THEN
          DI%rvariance_act(naer_p2,criteria) = DI%rvariance_act(naer_p2,criteria) / DI%fa_act(naer_p2,criteria)
        END IF
      END DO
    END IF

    ! Step 8c: Sums to find the naer_p1 (we can just add the variances)
    DI%rvariance(naer_p1) = SUM( DI%rvariance(1:S%nat) )
    IF (.NOT.S%doing_um_run) THEN
      DO criteria=1, nact_criteria
        DI%rvariance_act(naer_p1, criteria) = SUM( DI%rvariance_act(1:S%nat, criteria) ) !activated
        DI%rvariance_int(naer_p1, criteria) = SUM( DI%rvariance_int(1:S%nat, criteria) ) !interstitial
      END DO
    END IF

    ! Step 8c: Sums to find the naer_p3 (we can just add the variances)
    DI%rvariance(naer_p3) = SUM( DI%rvariance(naer_p1:naer_p2) )
    IF (.NOT.S%doing_um_run) THEN
      DO criteria=1, nact_criteria
        DI%rvariance_act(naer_p3, criteria) = SUM( DI%rvariance_act(naer_p1:naer_p2, criteria) )
      END DO
    END IF
    !NOTE: variance here is still in [m] - units conversion is done in step 13


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 9: Calculate standard deviation using the variance
    DI%rstdev = sqrt(DI%rvariance)
    IF (.NOT.S%doing_um_run) THEN
      DI%rstdev_act = sqrt(DI%rvariance_act)
      DI%rstdev_int = sqrt(DI%rvariance_int)
    END IF
    !NOTE: standard deviation here is still in [m2] - units conversion is done in step 13


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 10: Calculate coefficient of variation (standard deviation to mean ratio)
    WHERE (DI%rmean.gt.0.0_wp)
      DI%rdisp = DI%rstdev / DI%rmean
    ELSEWHERE
      DI%rdisp = -9.99_wp
    END WHERE
    IF (.NOT.S%doing_um_run) THEN
      WHERE (DI%rmean_act.gt.0.0_wp)
        DI%rdisp_act = DI%rstdev_act / DI%rmean_act
      ELSEWHERE
        DI%rdisp_act = -9.99_wp
      END WHERE
      WHERE (DI%rmean_int.gt.0.0_wp)
        DI%rdisp_int = DI%rstdev_int / DI%rmean_int
      ELSEWHERE
        DI%rdisp_int = -9.99_wp
      END WHERE
    END IF


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 11: Calculate activated fraction (do before unit conversions)
    IF (.NOT.S%doing_um_run) THEN
      DO criteria=1, nact_criteria
        DO jt=1, naer_p3
          IF (DI%fa_t0(jt).gt.0.0_wp) THEN
            DI%frac_act(jt,criteria) = DI%fa_act(jt,criteria) / DI%fa_t0(jt)
          ELSE
            DI%frac_act(jt,criteria) = 0.0_wp
          END IF
        END DO
      END DO
    END IF


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 12: Perform dilution (only has an effect with entrainment ON)
    DI%va = DI%va / B%zdilut
    !NOTE: need to carefully think about how the dilution affects the outputs. Only works with iaerenv.
    DI%fa_act   = DI%fa_act   / B%zdilut
    IF (.NOT.S%doing_um_run) THEN
      DI%va_act   = DI%va_act   / B%zdilut
      DI%saer_act = DI%saer_act / B%zdilut
      DI%sper_act = DI%sper_act / B%zdilut
      DI%so3_act  = DI%so3_act  / B%zdilut
    END IF
    !interstitial
    IF (.NOT.S%doing_um_run) THEN
      DI%fa_int   = DI%fa_int   / B%zdilut
      DI%va_int   = DI%va_int   / B%zdilut
      DI%saer_int = DI%saer_int / B%zdilut
      DI%sper_int = DI%sper_int / B%zdilut
      DI%so3_int  = DI%so3_int  / B%zdilut
    END IF


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 13: Do some unit conversions
    DI%rmean        = DI%rmean * 1.0e6_wp                   ! convert [m] to [um]
    DI%rvariance    = DI%rvariance * 1e12_wp                ! convert [m] to [um2]
    DI%rstdev       = DI%rstdev * 1.0e6_wp                  ! convert [m] to [um]
    DI%va           = DI%va * B%rhoa                        ! convert [m3_h2o g_air-1] to [m3_h2o m-3_air]
    DI%fa_sum       = DI%fa_sum * B%rhoa * 1.0e-6_wp        ! convert [# g-1] to [# cm-3]
    !activated
    DI%fa_act        = DI%fa_act * B%rhoa * 1e-6_wp         ! convert [# g-1] to [# cm-3]
    IF (.NOT.S%doing_um_run) THEN
      DI%va_act        = DI%va_act * B%rhoa                   ! convert [m3_h2o/g_air] to [m3_h2o/m3_air]
      DI%saer_act      = DI%saer_act * B%rhoa * 1e-6_wp       ! convert [molecules g_air-1] to [# cm-3]
      DI%sper_act      = DI%sper_act * B%rhoa * 1e-6_wp       ! convert [molecules g_air-1] to [# cm-3]
      DI%so3_act       = DI%so3_act * B%rhoa * 1e-6_wp        ! convert [molecules g_air-1] to [# cm-3]
      DI%ra_act        = DI%ra_act * 1.0e9_wp                 ! convert [m] to [nm]
      DI%rmean_act     = DI%rmean_act * 1.0e6_wp              ! convert [m] to [um]
      DI%rvariance_act = DI%rvariance_act * 1.0e12_wp         ! convert [m] to [um2]
      DI%rstdev_act    = DI%rstdev_act * 1.0e6_wp             ! convert [m] to [um]
    END IF
    !interstitial
    IF (.NOT.S%doing_um_run) THEN
      DI%fa_int        = DI%fa_int * B%rhoa * 1e-6_wp         ! convert [# kg-1] to [# cm-3]
      DI%va_int        = DI%va_int * B%rhoa                   ! convert [m3_h2o g_air] to [m3_h2o m-3_air]
      DI%saer_int      = DI%saer_int * B%rhoa * 1e-6_wp       ! convert [molecules g-1] to [# cm-3]
      DI%sper_int      = DI%sper_int * B%rhoa * 1e-6_wp       ! convert [molecules g-1] to [# cm-3]
      DI%so3_int       = DI%so3_int * B%rhoa * 1e-6_wp        ! convert [molecules g-1] to [# cm-3]
      DI%rmean_int     = DI%rmean_int * 1.0e6_wp              ! convert [m] to [um]
      DI%rvariance_int = DI%rvariance_int * 1.0e12_wp         ! convert [m] to [um2]
      DI%rstdev_int    = DI%rstdev_int * 1.0e6_wp             ! convert [m] to [um]
    END IF


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 14: Calculate volume mean radius
    WHERE (DI%fa_sum .gt. 0.0_wp)
      DI%rvmean = ( DI%va / DI%fa_sum / pi43 )**(1.0_wp/3.0_wp) * 1e4_wp
    END WHERE
    IF (.NOT.S%doing_um_run) THEN
      !activated
      WHERE (DI%fa_act .gt. 0.0_wp)
        DI%rvmean_act = ( DI%va_act / DI%fa_act / pi43 )**(1.0_wp/3.0_wp) * 1e4_wp
      END WHERE
      !interstitial
      WHERE (DI%fa_int .gt. 0.0_wp)
        DI%rvmean_int = ( DI%va_int / DI%fa_int / pi43 )**(1.0_wp/3.0_wp) * 1e4_wp
      END WHERE
    END IF
    !NOTE: factor of * 1e4 is converting from [cm] to [um]


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 15: Calculate droplet effective radius
    WHERE (DI%rmean .gt. 0.0_wp)
      DI%reff = DI%rvmean**3/DI%rmean**2
    END WHERE
    IF (.NOT.S%doing_um_run) THEN
      WHERE (DI%rmean_act .gt. 0.0_wp)
        DI%reff_act = DI%rvmean_act**3/DI%rmean_act**2
      END WHERE
      WHERE (DI%rmean_int .gt. 0.0_wp)
        DI%reff_int = DI%rvmean_int**3/DI%rmean_int**2
      END WHERE
    END IF


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 16: Calculate total charge of water
    IF (.NOT.S%doing_um_run) THEN
      DI%suspended_aqueous_conc=0.0_wp
      DI%totalcharge = 0.0_wp
      DO jl = 1, nl
        DO jt = 1, S%nat
          DI%suspended_aqueous_conc(jt, jl) = SUM(B%xliq(jl, jt, :)*B%fa(jt, :))
        END DO
        DI%suspended_aqueous_conc(naer_p1, jl) = SUM(DI%suspended_aqueous_conc(1:naer, jl))        ! total across all aerosol types
        DI%suspended_aqueous_conc(naer_p2, jl) = SUM(B%xliq_coa(jl, :)*B%fa_coa(:))                 ! total in coalesc'd
        DI%suspended_aqueous_conc(naer_p3, jl) = SUM(DI%suspended_aqueous_conc(naer_p1:naer_p2, jl)) ! total in water

        DI%totalcharge(1) = DI%totalcharge(1) + S%icharge(jl)*DI%suspended_aqueous_conc(naer_p3, jl)
      END DO
      !! totalcharge(1) = totalcharge(1) ![# g_air-1]
      DI%totalcharge(2) = DI%totalcharge(1) / B%zlwc * rhow / avo  ! perform unit conversion [# g_air-1] -> [# mol m-3]
    END IF

    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 17a: Calculate ph of water in droplets (and add to total)
    IF (.NOT.S%doing_um_run) THEN
      DO jt = 1, S%nat
        DO criteria=1, nact_criteria

          DI%ph_act(jt, criteria) = 1.0e-3_wp * B%rhoa * SUM(B%xliq(ihp, jt, :)*B%fa(jt, :)) / avo    ! calculate H+ ion concentration [mol l_air-3]
          DI%ph_int(jt, criteria) = 1.0e-3_wp * B%rhoa * SUM(B%xliq(ihp, jt, :)*B%fa(jt, :)) / avo    ! calculate H+ ion concentration [mol l_air-3]

          !-----------------------------
          ! Activated
          IF ( DI%va_act(jt,criteria) .gt. 0.0_wp ) THEN
            IF (DI%ph_act(jt,criteria).ne.0.0_wp) THEN
              DI%ph_act(naer_p1, criteria) = DI%ph_act(naer_p1,criteria) + DI%ph_act(jt,criteria)
              DI%ph_act(jt,criteria) = -log10( DI%ph_act(jt,criteria) / (DI%va_act(jt,criteria)) )
            ELSE  ! if no H+ ions then ph neutral
              DI%ph_act(jt,criteria) = neutral_pH
            END IF
          ELSE ! if no volume then ph_act set to nonsense value
            DI%ph_act(jt,criteria) = nonsense
          END IF

          !-----------------------------
          ! Interstitial
          IF (DI%va_int(jt,criteria) .gt. 0.0_wp ) THEN
            IF (DI%ph_int(jt,criteria).ne.0.0_wp) THEN
              DI%ph_int(naer_p1,criteria) = DI%ph_int(naer_p1,criteria) + DI%ph_int(jt,criteria)
              DI%ph_int(jt,criteria) = -log10( DI%ph_int(jt,criteria) / (DI%va_int(jt,criteria)) )
            ELSE ! if no H+ ions then ph neutral
              DI%ph_int(jt,criteria) = neutral_pH
            END IF
          ELSE ! if no volume then ph_act set to nonsense value
            DI%ph_int(jt,criteria) = nonsense
          END IF

        END DO
      END DO

      !-----------------------------------
      ! Total in droplets
      DO criteria=1, nact_criteria
        IF (DI%va_act(naer_p1,criteria) .gt. 0.0_wp) THEN
          IF (DI%ph_act(naer_p1,criteria).ne.0.0_wp) THEN
            DI%ph_act(naer_p3,criteria) = DI%ph_act(naer_p3, criteria) + DI%ph_act(naer_p1, criteria)
            DI%ph_act(naer_p1,criteria) = -log10( DI%ph_act(naer_p1,criteria) / (DI%va_act(naer_p1,criteria)) )
          ELSE ! if no H+ ions then ph neutral
            DI%ph_act(naer_p1,criteria) = neutral_pH
          END IF
        ELSE ! if no volume then ph_act set to nonsense value
          DI%ph_act(naer_p1,criteria) = nonsense
        END IF
        !---------------------------------
        IF (DI%va_int(naer_p1,criteria) .gt. 0.0_wp) THEN
          IF (DI%ph_int(naer_p1,criteria).ne.0.0_wp) THEN
            DI%ph_int(naer_p1,criteria) = -log10( DI%ph_int(naer_p1,criteria) / (DI%va_int(naer_p1,criteria)) )
          ELSE
            DI%ph_int(naer_p1,criteria) = neutral_pH
          END IF
        ELSE
          DI%ph_int(naer_p1,criteria) = nonsense
        END IF
      END DO
    END IF


    !-------------------------------------------------------
    ! Step 17b: Calculate pH in coalesced drops (and add to total)
    IF (.NOT.S%doing_um_run) THEN
      DO criteria=1, nact_criteria

        DI%ph_act(naer_p2, criteria) = 1.0e-3 * B%rhoa * SUM(B%xliq_coa(ihp, :)*B%fa_coa(:)) / avo    ! calculate H+ ion concentration [mol l_air-3]

        !---------------------------------
        IF (DI%va_act(naer_p2,criteria) .gt. 0.0_wp) THEN
          IF (DI%ph_act(naer_p2,criteria).ne.0.0_wp) THEN
            DI%ph_act(naer_p3, criteria) = DI%ph_act(naer_p3, criteria) + DI%ph_act(naer_p2, criteria)
            DI%ph_act(naer_p2, criteria) = -log10( DI%ph_act(naer_p2, criteria) / (DI%va_act(naer_p2,criteria)) )
          ELSE
            DI%ph_act(naer_p2,criteria) = neutral_pH
          END IF
        ELSE
          DI%ph_act(naer_p2,criteria) = nonsense
        END IF

        !---------------------------------
        IF ( DI%va_act(naer_p3,criteria) .gt. 0.0_wp ) THEN
          IF (DI%ph_act(naer_p3,criteria).ne.0.0_wp) THEN
            DI%ph_act(naer_p3, criteria) = -log10( DI%ph_act(naer_p3,criteria) / (DI%va_act(naer_p3,criteria)) )
          ELSE
            DI%ph_act(naer_p3,criteria) = neutral_pH
          END IF
        ELSE
          DI%ph_act(naer_p3,criteria) = nonsense
        END IF

      END DO
    END IF


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Step 18: Calculate dlogDr, dNdlogDr, dlogDp, dNdlogDp
    IF (.NOT.S%doing_um_run) THEN
      DO jt=1,S%nat
        !Calculate dlogDr, dNdlogDr,
        DI%dlogDr(jt,:) = log10(B%ra(2:S%na)) - log10(B%ra(1:S%na-1))
        DI%dNdlogDr(jt,:) = 1.0e-6 * B%rhoa * B%fa(jt,2:S%na) / DI%dlogDr(jt,:)
        !Calculate dlogDp, dNdlogDp
        DI%dlogDp(jt,:) = (log10(2.0_wp*B%ra(2:S%na)) - log10(2.0_wp*B%ra(1:S%na-1)) )
        DI%dNdlogDp(jt,:) = 1.0e-6 * B%rhoa * B%fa(jt,2:S%na) / DI%dlogDp(jt,:)
      END DO
    END IF


    !-------------------------------------------------------
    !*******************************************************
    !-------------------------------------------------------
    ! Steps complete!


    RETURN


    !-------------------------------------------------------
    CONTAINS
    !-------------------------------------------------------

    ! **** rvariance subroutines here, not sure what these do...
    ! or if necessary for UM code? ****


    !-----------------------------------
    !> Calculate the activated fractional contributions
    IMPURE SUBROUTINE activated(criteria,activated_fraction)
      INTEGER, INTENT(IN) :: criteria
      REAL(wp), INTENT(IN) :: activated_fraction

      REAL(wp) :: fa_act

      IF (activated_fraction>0.0_wp) THEN
        fa_act = activated_fraction*B%fa(jt,ja)
        DI%fa_act(jt,criteria)    = DI%fa_act(jt,criteria)    + fa_act
        IF (.NOT.S%doing_um_run) THEN
          DI%va_act(jt,criteria)    = DI%va_act(jt,criteria)    + fa_act*pi43*B%rd(jt, ja)**3
          DI%saer_act(jt,criteria)  = DI%saer_act(jt,criteria)  + fa_act*B%xliq(iso4a, jt, ja)
          DI%sper_act(jt,criteria)  = DI%sper_act(jt,criteria)  + fa_act*B%xliq(iso4h, jt, ja)
          DI%so3_act(jt,criteria)   = DI%so3_act(jt,criteria)   + fa_act*B%xliq(iso4o, jt, ja)
          DI%rmean_act(jt,criteria) = DI%rmean_act(jt,criteria) + fa_act*B%rd(jt, ja)
        END IF
      END IF

      RETURN
    END SUBROUTINE activated


    !-----------------------------------
    !> Calculate the interstitial fractional contributions
    IMPURE SUBROUTINE interstitial(criteria,unactivated_fraction)
      INTEGER, INTENT(IN) :: criteria
      REAL(wp), INTENT(IN) :: unactivated_fraction

      REAL(wp) :: fa_int

      IF (unactivated_fraction>0.0_wp) THEN
        fa_int = unactivated_fraction*B%fa(jt,ja)

        DI%fa_int(jt,criteria)    = DI%fa_int(jt,criteria)    + fa_int
        DI%va_int(jt,criteria)    = DI%va_int(jt,criteria)    + fa_int * pi43*B%rd(jt, ja)**3
        DI%saer_int(jt,criteria)  = DI%saer_int(jt,criteria)  + fa_int * B%xliq(iso4a, jt, ja)
        DI%sper_int(jt,criteria)  = DI%sper_int(jt,criteria)  + fa_int * B%xliq(iso4h, jt, ja)
        DI%so3_int(jt,criteria)   = DI%so3_int(jt,criteria)   + fa_int * B%xliq(iso4o, jt, ja)
        DI%rmean_int(jt,criteria) = DI%rmean_int(jt,criteria) + fa_int * B%rd(jt, ja)
      END IF

      RETURN
    END SUBROUTINE interstitial


  END SUBROUTINE calculate_all


END MODULE mo_parsec_output


