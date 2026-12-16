! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: Interface to the PARSEC aerosol model for UKCA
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
MODULE mo_parsec_interface

  USE mo_parsec,                   ONLY: parsec
  USE mo_parsec_commons,           ONLY: nmasses
  USE mo_parsec_iostreams,         ONLY: chantmp, &
                                          fname_developer, fname_switches, fname_uservars, &
                                          fname_cleancontinental, fname_marinearctic, fname_polluted, fname_marineaverage
  USE mo_parsec_kind,              ONLY: wp
  USE mo_parsec_types,             ONLY: parsec_inputs, parsec_outputs

  IMPLICIT NONE

  PUBLIC :: parsec_wrapper

  !-----------------------------------------------------------------------------
  CONTAINS
  !-----------------------------------------------------------------------------

  SUBROUTINE parsec_wrapper(T,p,w,max_cloud_depth,mode1,mode2,mode3,mode4,MFs1,MFs2,MFs3,MFs4,outputs_from_parsec, &
                  nat, pxtm1_1, pxtm1_2, pxtm1_3, pxtm1_4)
    REAL(wp), INTENT(IN) :: T
    REAL(wp), INTENT(IN) :: p
    REAL(wp), INTENT(IN) :: w
    REAL(wp), INTENT(IN) :: max_cloud_depth
    REAL(wp), INTENT(IN) :: mode1(3)
    REAL(wp), INTENT(IN) :: mode2(3)
    REAL(wp), INTENT(IN) :: mode3(3)
    REAL(wp), INTENT(IN) :: mode4(3)
    REAL(wp), INTENT(IN) :: MFs1(7)
    REAL(wp), INTENT(IN) :: MFs2(7)
    REAL(wp), INTENT(IN) :: MFs3(7)
    REAL(wp), INTENT(IN) :: MFs4(7)
    INTEGER, INTENT(IN) :: nat
    REAL(wp), INTENT(IN) :: pxtm1_1(7)
    REAL(wp), INTENT(IN) :: pxtm1_2(7)
    REAL(wp), INTENT(IN) :: pxtm1_3(7)
    REAL(wp), INTENT(IN) :: pxtm1_4(7)



    !TYPE(parsec_outputs) :: outputs_from_parsec
    TYPE(parsec_outputs), INTENT(OUT) :: outputs_from_parsec
    TYPE(parsec_inputs) :: inputs_to_parsec

    CALL ukca2parsec_inputs_link(REAL(T,KIND=wp),     &
                                 REAL(p,KIND=wp),     &
                                 REAL(w,KIND=wp),     &
                                 REAL(max_cloud_depth,KIND=wp),     &
                                 REAL(mode1,KIND=wp), &
                                 REAL(mode2,KIND=wp), &
                                 REAL(mode3,KIND=wp), &
                                 REAL(mode4,KIND=wp), &
                                 REAL(MFs1,KIND=wp),  &
                                 REAL(MFs2,KIND=wp),  &
                                 REAL(MFs3,KIND=wp),  &
                                 REAL(MFs4,KIND=wp),  &
                                 inputs_to_parsec,    &
                                 nat,                 &
                                 REAL(pxtm1_1,KIND=wp), &
                                 REAL(pxtm1_2,KIND=wp), &
                                 REAL(pxtm1_3,KIND=wp), &
                                 REAL(pxtm1_4,KIND=wp) ) !NOTE: we have to do a kind conversion here!

    ! print*, inputs_to_parsec
    CALL parsec(inputs_to_parsec,outputs_from_parsec)

    RETURN
  END SUBROUTINE parsec_wrapper

  !-----------------------------------------------------------------------------
  !> The inputs initialisation and reading from file.
  SUBROUTINE ukca2parsec_inputs_link(T,p,w,max_cloud_depth,mode1,mode2,mode3,mode4,MFs1,MFs2,MFs3,MFs4,inputs_to_parsec, &
                  nat, pxtm1_1, pxtm1_2, pxtm1_3, pxtm1_4)
    REAL(wp), INTENT(IN) :: T
    REAL(wp), INTENT(IN) :: p
    REAL(wp), INTENT(IN) :: w
    REAL(wp), INTENT(IN) :: max_cloud_depth
    REAL(wp), INTENT(IN) :: mode1(3)
    REAL(wp), INTENT(IN) :: mode2(3)
    REAL(wp), INTENT(IN) :: mode3(3)
    REAL(wp), INTENT(IN) :: mode4(3)
    REAL(wp), INTENT(IN) :: MFs1(7)
    REAL(wp), INTENT(IN) :: MFs2(7)
    REAL(wp), INTENT(IN) :: MFs3(7)
    REAL(wp), INTENT(IN) :: MFs4(7)
    TYPE(parsec_inputs), INTENT(OUT) :: inputs_to_parsec
    INTEGER, INTENT(IN) :: nat
    REAL(wp), INTENT(IN) :: pxtm1_1(7)
    REAL(wp), INTENT(IN) :: pxtm1_2(7)
    REAL(wp), INTENT(IN) :: pxtm1_3(7)
    REAL(wp), INTENT(IN) :: pxtm1_4(7)

    !-----------------------------------
    ! switches
    INTEGER :: initflag, kprecip, vcycles, envprofile, &
                initwav, initrebin, initaer, ccn_output_type, &
                initchem
    LOGICAL :: iupconst, istoptop, irainfall, iupadiabat, iaerenv, &
                istopheight, iendssmax, ihoutputs, interp, output_logs
    !-----------------------------------
        ! time variables
    REAL(wp) :: dt, dtsub, time_limit
    !-----------------------------------
    ! commons variables
    INTEGER :: na_coa
    INTEGER :: Aer1_Nlognorm_modes, Aer2_Nlognorm_modes, Aer3_Nlognorm_modes, Aer4_Nlognorm_modes
    REAL(wp) :: Aer1_mode1(3), Aer1_mode2(3), Aer1_mode3(3), Aer1_mode4(3)
    REAL(wp) :: Aer2_mode1(3), Aer2_mode2(3), Aer2_mode3(3), Aer2_mode4(3)
    REAL(wp) :: Aer3_mode1(3), Aer3_mode2(3), Aer3_mode3(3), Aer3_mode4(3)
    REAL(wp) :: Aer4_mode1(3), Aer4_mode2(3), Aer4_mode3(3), Aer4_mode4(3)
    REAL(wp) :: Aer1_massfracs(nmasses), Aer2_massfracs(nmasses)
    REAL(wp) :: Aer3_massfracs(nmasses), Aer4_massfracs(nmasses)
    !
    REAL(wp) :: conc_nucleation_mode(1)
    REAL(wp) :: conc_aitken_mode(3)
    REAL(wp) :: conc_accumulation_mode(5)
    REAL(wp) :: conc_coarse_mode(5)

    REAL(wp) :: zxtm1_1(7), zxtm1_2(7), zxtm1_3(7), zxtm1_4(7)

    !-----------------------------------
    ! dynamics
    REAL(wp) :: initial_temperature, initial_pressure, updraft, downdraft, &
                initial_relhum, entrainment_param, cloud_depth, &
                initial_height, initial_radius, zstopheight

    !-----------------------------------
    ! developer
    LOGICAL :: variable_timestep
    LOGICAL :: interpolate_activated_fraction
    REAL(wp) :: rmin, rmax

    !-----------------------------------
    ! DEVELOPER
    REAL(wp) :: pheightstep
    REAL(wp) :: fixed_level_altitude_outputs(1000)

    !-----------------------------------
    ! Other
    LOGICAL :: doing_um_run

    !-----------------------------------
    CALL write_inputs

    CALL pack_parsec_inputs

    !-----------------------------------
    RETURN


    !-----------------------------------
    CONTAINS
    !-----------------------------------

    SUBROUTINE write_inputs

      !-----------------------------------
      ! switches
      initflag=1
      kprecip=0
      vcycles=0
      envprofile=2
      initwav=1
      initrebin=1
      initaer=1
      ccn_output_type=1
      iupconst = .TRUE.
      istoptop = .FALSE.
      irainfall = .FALSE.
      iupadiabat = .TRUE.
      iaerenv = .FALSE.
      istopheight = .FALSE.
      iendssmax = .TRUE.
      ihoutputs = .FALSE.
      interp = .FALSE.
      output_logs = .FALSE.
      initchem=1
      !-----------------------------------
      ! time variables
      dt=0.1_wp
      dtsub=0.01_wp
      time_limit=1e12
      !-----------------------------------
      ! commons variables
      na_coa=1

      Aer1_Nlognorm_modes=1
      Aer1_mode1(:)=mode1 !FIXME: this is a hack to push all aerosols into the first aerosol type
      Aer1_massfracs(:)=MFs1

      Aer2_Nlognorm_modes=1
      Aer2_mode1(:)=mode2
      Aer2_massfracs(:)=MFs2

      Aer3_Nlognorm_modes=1
      Aer3_mode1(:)=mode3
      Aer3_massfracs(:)=MFs3

      Aer4_Nlognorm_modes=1
      Aer4_mode1(:)=mode4
      Aer4_massfracs(:)=MFs4

      zxtm1_1(:) = pxtm1_1
      zxtm1_2(:) = pxtm1_2
      zxtm1_3(:) = pxtm1_3
      zxtm1_4(:) = pxtm1_4

      !-----------------------------------
      ! dynamics
      initial_temperature=T
      initial_pressure=p
      updraft=w
      downdraft=w
      initial_relhum=99.80_wp
      entrainment_param=0.0_wp
      cloud_depth=max_cloud_depth
      initial_height=0.0_wp
      initial_radius=350.0_wp
      zstopheight=0.0_wp

      !-----------------------------------
      ! developer
      variable_timestep = .TRUE.
      interpolate_activated_fraction = .TRUE.
      rmin=0.0005_wp
      rmax=10.0_wp

      !-----------------------------------
      ! DEVELOPER
      pheightstep=1.0_wp

      !-----------------------------------
      ! Other
      doing_um_run = .TRUE.

      RETURN
    END SUBROUTINE write_inputs

    !-------------------------------------------------------
    !> Pack the inputs into the derived type.
    SUBROUTINE pack_parsec_inputs

      !---------------------------------
      ! SWITCHES
      inputs_to_parsec%iupconst         = iupconst
      inputs_to_parsec%istoptop         = istoptop
      inputs_to_parsec%initflag         = initflag
      inputs_to_parsec%kprecip          = kprecip
      inputs_to_parsec%irainfall        = irainfall
      inputs_to_parsec%iupadiabat       = iupadiabat
      inputs_to_parsec%iaerenv          = iaerenv
      inputs_to_parsec%istopheight      = istopheight
      inputs_to_parsec%iendssmax        = iendssmax
      inputs_to_parsec%ihoutputs        = ihoutputs
      inputs_to_parsec%interp           = interp
      inputs_to_parsec%initrebin        = initrebin
      inputs_to_parsec%output_logs      = output_logs
      inputs_to_parsec%vcycles          = vcycles
      inputs_to_parsec%envprofile       = envprofile
      inputs_to_parsec%initaer          = initaer
      inputs_to_parsec%initwav          = initwav
      inputs_to_parsec%ccn_output_type  = ccn_output_type
      inputs_to_parsec%initchem         = initchem

      !---------------------------------
      ! time variables
      inputs_to_parsec%dt=dt
      inputs_to_parsec%dtsub=dtsub
      inputs_to_parsec%time_limit=time_limit

      !---------------------------------
      ! COMMONS DATA
      inputs_to_parsec%na      = 120
      inputs_to_parsec%na_coa  = na_coa
      inputs_to_parsec%nat     = nat
      inputs_to_parsec%mass_accom  = 1.0
      !inputs_to_parsec%surf_tens   = 72.8
      ! below matches UM - add switch later
      inputs_to_parsec%surf_tens   = 75.0
      inputs_to_parsec%Aer1_Nlognorm_modes = Aer1_Nlognorm_modes
      inputs_to_parsec%Aer1_mode1 = Aer1_mode1
      inputs_to_parsec%Aer1_mode2 = Aer1_mode2
      inputs_to_parsec%Aer1_mode3 = Aer1_mode3
      inputs_to_parsec%Aer1_mode4 = Aer1_mode4
      inputs_to_parsec%Aer1_massfracs = Aer1_massfracs
      inputs_to_parsec%Aer2_Nlognorm_modes = Aer2_Nlognorm_modes
      inputs_to_parsec%Aer2_mode1 = Aer2_mode1
      inputs_to_parsec%Aer2_mode2 = Aer2_mode2
      inputs_to_parsec%Aer2_mode3 = Aer2_mode3
      inputs_to_parsec%Aer2_mode4 = Aer2_mode4
      inputs_to_parsec%Aer2_massfracs = Aer2_massfracs
      inputs_to_parsec%Aer3_Nlognorm_modes = Aer3_Nlognorm_modes
      inputs_to_parsec%Aer3_mode1 = Aer3_mode1
      inputs_to_parsec%Aer3_mode2 = Aer3_mode2
      inputs_to_parsec%Aer3_mode3 = Aer3_mode3
      inputs_to_parsec%Aer3_mode4 = Aer3_mode4
      inputs_to_parsec%Aer3_massfracs = Aer3_massfracs
      inputs_to_parsec%Aer4_Nlognorm_modes = Aer4_Nlognorm_modes
      inputs_to_parsec%Aer4_mode1 = Aer4_mode1
      inputs_to_parsec%Aer4_mode2 = Aer4_mode2
      inputs_to_parsec%Aer4_mode3 = Aer4_mode3
      inputs_to_parsec%Aer4_mode4 = Aer4_mode4
      inputs_to_parsec%Aer4_massfracs = Aer4_massfracs
      inputs_to_parsec%conc_nucleation_mode    = conc_nucleation_mode
      inputs_to_parsec%conc_aitken_mode        = conc_aitken_mode
      inputs_to_parsec%conc_accumulation_mode  = conc_accumulation_mode
      inputs_to_parsec%conc_coarse_mode        = conc_coarse_mode

      inputs_to_parsec%zxtm1_1 = zxtm1_1
      inputs_to_parsec%zxtm1_2 = zxtm1_2
      inputs_to_parsec%zxtm1_3 = zxtm1_3
      inputs_to_parsec%zxtm1_4 = zxtm1_4

      !---------------------------------
      ! DYNAMICS DATA
      inputs_to_parsec%initial_temperature = initial_temperature
      inputs_to_parsec%initial_pressure    = initial_pressure
      inputs_to_parsec%updraft             = updraft
      inputs_to_parsec%downdraft           = downdraft
      inputs_to_parsec%initial_relhum      = initial_relhum
      inputs_to_parsec%entrainment_param   = entrainment_param
      inputs_to_parsec%cloud_depth         = cloud_depth
      inputs_to_parsec%initial_height      = initial_height
      inputs_to_parsec%initial_radius      = initial_radius
      inputs_to_parsec%zstopheight         = zstopheight

      !---------------------------------
      ! DEVELOPER DATA
      inputs_to_parsec%variable_timestep = variable_timestep
      inputs_to_parsec%interpolate_activated_fraction = interpolate_activated_fraction
      inputs_to_parsec%rmin = rmin
      inputs_to_parsec%rmax = rmax

      !---------------------------------
      ! OUTPUTS DATA
      inputs_to_parsec%pheightstep                  = pheightstep
      inputs_to_parsec%fixed_level_altitude_outputs = fixed_level_altitude_outputs

      !---------------------------------
      ! Other
      inputs_to_parsec%doing_um_run = doing_um_run

      RETURN
    END SUBROUTINE pack_parsec_inputs


  END SUBROUTINE ukca2parsec_inputs_link

  !-----------------------------------------------------------------------------
  !> The subroutine wrapper which sets up the inputs, and runs the main parsec
  !! program loop.
  SUBROUTINE parsec_run(outputs_from_parsec)

    TYPE(parsec_inputs) :: inputs_to_parsec
    TYPE(parsec_outputs) :: outputs_from_parsec

    CALL parsec_inputs_link(inputs_to_parsec)

    ! print*, inputs_to_parsec
    CALL parsec(inputs_to_parsec, outputs_from_parsec)

    RETURN

  END SUBROUTINE parsec_run

  !-----------------------------------------------------------------------------
  !> The inputs initialisation and reading from file.
  SUBROUTINE parsec_inputs_link(inputs_to_parsec)
    TYPE(parsec_inputs), INTENT(OUT) :: inputs_to_parsec

    !-----------------------------------
    ! switches
    INTEGER :: initflag=-1, kprecip=-1, vcycles=-1, envprofile=-1, &
                initwav=-1, initrebin=-1, initaer=-1, &
                ccn_output_type=-1, initchem=-1
    LOGICAL :: iupconst, istoptop, irainfall, iupadiabat, iaerenv, &
                istopheight, iendssmax, ihoutputs, interp, output_logs
    !-----------------------------------
    ! time variables
    REAL(wp) :: dt=-1.0_wp, dtsub=-1.0_wp, time_limit=-1.0
    !-----------------------------------
    ! commons variables
    INTEGER :: na=-1, na_coa=-1, nat=-1
    REAL(wp) :: mass_accom=0.0_wp, surf_tens=0.0_wp
    INTEGER :: Aer1_Nlognorm_modes=0, Aer2_Nlognorm_modes=0, Aer3_Nlognorm_modes=0, Aer4_Nlognorm_modes=0
    REAL(wp) :: Aer1_mode1(3)=0.0_wp, Aer1_mode2(3)=0.0_wp, Aer1_mode3(3)=0.0_wp, Aer1_mode4(3)=0.0_wp
    REAL(wp) :: Aer2_mode1(3)=0.0_wp, Aer2_mode2(3)=0.0_wp, Aer2_mode3(3)=0.0_wp, Aer2_mode4(3)=0.0_wp
    REAL(wp) :: Aer3_mode1(3)=0.0_wp, Aer3_mode2(3)=0.0_wp, Aer3_mode3(3)=0.0_wp, Aer3_mode4(3)=0.0_wp
    REAL(wp) :: Aer4_mode1(3)=0.0_wp, Aer4_mode2(3)=0.0_wp, Aer4_mode3(3)=0.0_wp, Aer4_mode4(3)=0.0_wp
    REAL(wp) :: Aer1_massfracs(nmasses)=0.0_wp, Aer2_massfracs(nmasses)=0.0_wp
    REAL(wp) :: Aer3_massfracs(nmasses)=0.0_wp, Aer4_massfracs(nmasses)=0.0_wp
    REAL(wp) :: zxtm1_1(nmasses)=0.0_wp, zxtm1_2(nmasses)=0.0_wp
    REAL(wp) :: zxtm1_3(nmasses)=0.0_wp, zxtm1_4(nmasses)=0.0_wp
    !
    REAL(wp) :: conc_nucleation_mode(1)=0.0_wp
    REAL(wp) :: conc_aitken_mode(3)=0.0_wp
    REAL(wp) :: conc_accumulation_mode(5)=0.0_wp
    REAL(wp) :: conc_coarse_mode(5)=0.0_wp

    !-----------------------------------
    ! dynamics
    REAL(wp) :: initial_temperature=0.0_wp, initial_pressure=0.0_wp, updraft=0.0_wp, downdraft=0.0_wp, &
                initial_relhum=0.0_wp, entrainment_param=0.0_wp, cloud_depth=0.0_wp, &
                initial_height=0.0_wp, initial_radius=0.0_wp, zstopheight=0.0_wp

    !-----------------------------------
    ! developer
    LOGICAL :: variable_timestep
    LOGICAL :: interpolate_activated_fraction
    REAL(wp) :: rmin=0.0_wp, rmax=0.0_wp

    !-----------------------------------
    ! DEVELOPER
    REAL(wp) :: pheightstep=0.0_wp
    REAL(wp) :: fixed_level_altitude_outputs(1000) = -1.0_wp

    !-----------------------------------
    ! Other
    LOGICAL :: doing_um_run

    !-----------------------------------
    CALL read_namelists

    CALL pack_parsec_inputs

    !-----------------------------------
    RETURN


    !-----------------------------------
    CONTAINS
    !-----------------------------------


    !---------------------------------------------------------------------------
    !> Read namelist_switches.in to load switches.
    !! If `initflag=1` then `namelist_UserVars.in` is read in.
    !! If `initflag>1` then other `default_namelist_*.in` is read in.
    !! The namelists will provide data to the model.
    IMPURE SUBROUTINE read_namelists

      !---------------------------------
      ! Define all namelists
      NAMELIST /switchdata/ iupconst, istoptop, initflag, kprecip, &
                            irainfall, iupadiabat, iaerenv, istopheight, &
                            iendssmax, ihoutputs, interp, initrebin, &
                            output_logs, vcycles, envprofile, initaer, initwav, &
                            ccn_output_type, initchem

      NAMELIST /timedata/ dt, dtsub, time_limit

      NAMELIST /commonsdata/  na, na_coa, nat, mass_accom, surf_tens, &
                              Aer1_Nlognorm_modes, Aer1_mode1, Aer1_mode2, Aer1_mode3, Aer1_mode4, Aer1_massfracs, &
                              Aer2_Nlognorm_modes, Aer2_mode1, Aer2_mode2, Aer2_mode3, Aer2_mode4, Aer2_massfracs, &
                              Aer3_Nlognorm_modes, Aer3_mode1, Aer3_mode2, Aer3_mode3, Aer3_mode4, Aer3_massfracs, &
                              Aer4_Nlognorm_modes, Aer4_mode1, Aer4_mode2, Aer4_mode3, Aer4_mode4, Aer4_massfracs, &
                              conc_nucleation_mode, conc_aitken_mode, conc_accumulation_mode, conc_coarse_mode,    &
                              zxtm1_1, zxtm1_2, zxtm1_3, zxtm1_4

      NAMELIST /dynamicsdata/ initial_temperature, updraft, initial_relhum, &
                              entrainment_param, cloud_depth, &
                              initial_height, initial_radius, initial_pressure, &
                              downdraft, zstopheight

      NAMELIST /outputdata/ pheightstep, fixed_level_altitude_outputs

      NAMELIST /developer/ rmin,rmax, variable_timestep, interpolate_activated_fraction
      ! NAMELIST /developer/ rmin,rmax, variable_timestep, netCDF_output, interpolate_activated_fraction

      !---------------------------------
      ! Read in switchdata
      OPEN(chantmp, FILE=fname_switches,DELIM='APOSTROPHE')
      READ(chantmp, switchdata)
      CLOSE (chantmp)


      !---------------------------------
      ! Open namelist file based on switch initflag
      ! (and overwrite switchdata here if initflag>1)
      SELECT CASE(initflag)
        CASE(1)
          OPEN(chantmp, FILE=fname_uservars, DELIM='APOSTROPHE')
        CASE(2)
          OPEN(chantmp, FILE=fname_marineaverage, DELIM='APOSTROPHE')
          READ(chantmp, switchdata )   ! overwrite switches
        CASE(3)
          OPEN(chantmp, FILE=fname_marinearctic, DELIM='APOSTROPHE')
          READ(chantmp, switchdata )   ! overwrite switches
        CASE(4)
          OPEN(chantmp, FILE=fname_cleancontinental, DELIM='APOSTROPHE')
          READ(chantmp, switchdata )   ! overwrite switches
        CASE(5)
          OPEN(chantmp, FILE=fname_polluted, DELIM='APOSTROPHE')
          READ(chantmp, switchdata )   ! overwrite switches
      END SELECT
      ! Read in all remaining data to variables
      READ(chantmp, timedata     )
      READ(chantmp, commonsdata  )
      READ(chantmp, dynamicsdata )
      READ(chantmp, outputdata   )
      CLOSE(chantmp)


      !---------------------------------
      ! Finally, read developer namelist data into variables
      OPEN(chantmp,FILE=fname_developer,DELIM='APOSTROPHE')
      READ(chantmp, developer )
      CLOSE(chantmp)

      RETURN
    END SUBROUTINE read_namelists


    !-------------------------------------------------------
    !> Pack the inputs into the derived type.
    SUBROUTINE pack_parsec_inputs

      !---------------------------------
      ! SWITCHES
      inputs_to_parsec%iupconst         = iupconst
      inputs_to_parsec%istoptop         = istoptop
      inputs_to_parsec%initflag         = initflag
      inputs_to_parsec%kprecip          = kprecip
      inputs_to_parsec%irainfall        = irainfall
      inputs_to_parsec%iupadiabat       = iupadiabat
      inputs_to_parsec%iaerenv          = iaerenv
      inputs_to_parsec%istopheight      = istopheight
      inputs_to_parsec%iendssmax        = iendssmax
      inputs_to_parsec%ihoutputs        = ihoutputs
      inputs_to_parsec%interp           = interp
      inputs_to_parsec%initrebin        = initrebin
      inputs_to_parsec%output_logs      = output_logs
      inputs_to_parsec%vcycles          = vcycles
      inputs_to_parsec%envprofile       = envprofile
      inputs_to_parsec%initaer          = initaer
      inputs_to_parsec%initwav          = initwav
      inputs_to_parsec%ccn_output_type  = ccn_output_type
      inputs_to_parsec%initchem         = initchem

      !---------------------------------
      ! time variables
      inputs_to_parsec%dt=dt
      inputs_to_parsec%dtsub=dtsub
      inputs_to_parsec%time_limit=time_limit

      !---------------------------------
      ! COMMONS DATA
      inputs_to_parsec%na      = na
      inputs_to_parsec%na_coa  = na_coa
      inputs_to_parsec%nat     = nat
      inputs_to_parsec%mass_accom  = mass_accom
      inputs_to_parsec%surf_tens   = surf_tens
      inputs_to_parsec%Aer1_Nlognorm_modes = Aer1_Nlognorm_modes
      inputs_to_parsec%Aer1_mode1 = Aer1_mode1
      inputs_to_parsec%Aer1_mode2 = Aer1_mode2
      inputs_to_parsec%Aer1_mode3 = Aer1_mode3
      inputs_to_parsec%Aer1_mode4 = Aer1_mode4
      inputs_to_parsec%Aer1_massfracs = Aer1_massfracs
      inputs_to_parsec%Aer2_Nlognorm_modes = Aer2_Nlognorm_modes
      inputs_to_parsec%Aer2_mode1 = Aer2_mode1
      inputs_to_parsec%Aer2_mode2 = Aer2_mode2
      inputs_to_parsec%Aer2_mode3 = Aer2_mode3
      inputs_to_parsec%Aer2_mode4 = Aer2_mode4
      inputs_to_parsec%Aer2_massfracs = Aer2_massfracs
      inputs_to_parsec%Aer3_Nlognorm_modes = Aer3_Nlognorm_modes
      inputs_to_parsec%Aer3_mode1 = Aer3_mode1
      inputs_to_parsec%Aer3_mode2 = Aer3_mode2
      inputs_to_parsec%Aer3_mode3 = Aer3_mode3
      inputs_to_parsec%Aer3_mode4 = Aer3_mode4
      inputs_to_parsec%Aer3_massfracs = Aer3_massfracs
      inputs_to_parsec%Aer4_Nlognorm_modes = Aer4_Nlognorm_modes
      inputs_to_parsec%Aer4_mode1 = Aer4_mode1
      inputs_to_parsec%Aer4_mode2 = Aer4_mode2
      inputs_to_parsec%Aer4_mode3 = Aer4_mode3
      inputs_to_parsec%Aer4_mode4 = Aer4_mode4
      inputs_to_parsec%Aer4_massfracs = Aer4_massfracs
      inputs_to_parsec%conc_nucleation_mode    = conc_nucleation_mode
      inputs_to_parsec%conc_aitken_mode        = conc_aitken_mode
      inputs_to_parsec%conc_accumulation_mode  = conc_accumulation_mode
      inputs_to_parsec%conc_coarse_mode        = conc_coarse_mode

      inputs_to_parsec%zxtm1_1 = zxtm1_1
      inputs_to_parsec%zxtm1_2 = zxtm1_2
      inputs_to_parsec%zxtm1_3 = zxtm1_3
      inputs_to_parsec%zxtm1_4 = zxtm1_4

      !---------------------------------
      ! DYNAMICS DATA
      inputs_to_parsec%initial_temperature = initial_temperature
      inputs_to_parsec%initial_pressure    = initial_pressure
      inputs_to_parsec%updraft             = updraft
      inputs_to_parsec%downdraft           = downdraft
      inputs_to_parsec%initial_relhum      = initial_relhum
      inputs_to_parsec%entrainment_param   = entrainment_param
      inputs_to_parsec%cloud_depth         = cloud_depth
      inputs_to_parsec%initial_height      = initial_height
      inputs_to_parsec%initial_radius      = initial_radius
      inputs_to_parsec%zstopheight         = zstopheight

      !---------------------------------
      ! DEVELOPER DATA
      inputs_to_parsec%variable_timestep = variable_timestep
      ! inputs_to_parsec%netCDF_output = netCDF_output
      inputs_to_parsec%interpolate_activated_fraction = interpolate_activated_fraction
      inputs_to_parsec%rmin = rmin
      inputs_to_parsec%rmax = rmax

      !---------------------------------
      ! OUTPUTS DATA
      inputs_to_parsec%pheightstep                  = pheightstep
      inputs_to_parsec%fixed_level_altitude_outputs = fixed_level_altitude_outputs

      RETURN
    END SUBROUTINE pack_parsec_inputs


  END SUBROUTINE parsec_inputs_link


END MODULE mo_parsec_interface

