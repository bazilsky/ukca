! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE:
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
!!
!!----------------------------------------------------------------------------
!!----------------------------------------------------------------------------
!!
!!----------------------------------------------------------------------------
!! Main program to run the cloud parcel model
!!----------------------------------------------------------------------------
!!
!! Program summary:
!!
!> Step 0: Make local declarations
!! - Make some local declarations
!!
!> Step 1: CPU time start
!! - Set CPU time
!!
!> Step 2: Splash screen, unpack and check inputs
!!
!> Step 3: Initialisation
!! - Read in rebin data and push to variables
!! - Allocate arrays
!! - Define output profiles
!! - Read in environmental temperature profile
!! - Initailise dynamics variables
!! - Initialise time variables
!! - Initialise chemistry variables
!! - Initialise netCDF files
!! - Initialise default aerosols
!! - Calculate kohler curves, ccn spectra
!! - Initialise moisture
!!
!> Step 4: Display initial messages
!! - Print some initial diagnostic messages to screen
!!
!> Step 5: Set initial variables
!! - Estimate supersaturation
!! - Set height variables before main loop
!!
!> Step 6: Write initial data to files
!! - Write some initial parameter data to files
!! - Write initial data to other files
!!
!> Step 7: Simulation start message
!! - Print small message to file of simulation start
!!
!> Step 8: Time loop for simulation
!! INNER LOOP (dtsub steps)
!! - A) Increment time
!! - B) Display tracker message
!! - C) Parcel adiabatic ascent
!! - D) Update supersaturation variables
!! - E) Condense water vapour
!! - F) Calculate liquid water content
!! - G) Update condensed
!! - H) Expand parcel
!! - I) Update supersaturation factor
!! - J) Detect cloud base
!! - K) Option to switch to neutral buoyancy
!! - L) Option to stop ascent
!! - M) Option to do a vcycle
!! - N) Do some outputs
!! - O) Supersaturation max reached?
!! - P) Update tracers for next inner-loop
!!
!! OUTER LOOP (dt steps)
!! - A) Do collision-coalescence, accretion
!! - B) Calculate liquid water path
!! - C) Integrate optical quantities over dz
!! - D) Output on raw time-levels
!! - E) Copy tracers ready for next loop
!! - F) Break clauses
!!
!> Step 9: Output snapshot at time end
!! - Output to snapshot file after main loop complete
!!
!> Step 10: Display quick diagnostics
!! - Print some quick diagnostics to screen
!!
!> Step 11: Tidy up and end program
!! - Perform any interpolation
!! - Close netcdf files safely
!! - Display program complete message
!!
!!
MODULE mo_parsec

  USE mo_parsec_dyn,          ONLY: init_dynamics, parcel, expand
  USE mo_parsec_initial,      ONLY: init_aer, init_chemistry,                  &
                                    init_chemistry_constants
  USE mo_parsec_kohler,       ONLY: init_wetrad, condense, calculate_lwp,      &
                                    calculate_kohler_spectrum, calculate_lwc, &
                                    calculate_zeta_eta_scrit
  USE mo_parsec_output,       ONLY: display_initial, quicklook,                &
                                    printSSmax_message, calculate_all
  USE mo_parsec_coalesc,      ONLY: init_coalesc, coalesc
  USE mo_parsec_environ,      ONLY: get_tenvprofile
  USE mo_parsec_iostreams,    ONLY: std_out
  USE mo_parsec_rad,          ONLY: integrate_opticals, define_rad
  USE mo_parsec_timeinfo,     ONLY: init_time, check_time, adjust_dtsub
  USE mo_parsec_setupinputs,  ONLY: define_output_profiles, define_rebin_limits
  USE mo_parsec_misc,         ONLY: linelength, titleline, horizontalline,     &
                                    set_linelen, bannermessage,                &
                                    initial_splash, balloonsplash,             &
                                    cloud_base_splash, cloud_top_splash,       &
                                    parcel_falling_splash,                     &
                                    parcel_rising_splash,                      &
                                    writing_model_diags_message,               &
                                    print_elapsed_time,                        &
                                    display_tracker_message, error_message,    &
                                    warning_message
  USE mo_parsec_kind,         ONLY: wp
  USE mo_parsec_types,        ONLY: parsec_inputs, parsec_outputs,             &
                                    unpack_inputs,                             &
                                    opticals, bubble, diagnostics, setup,      &
                                    allocate_bubble, allocate_diagnostics,     &
                                    allocate_setup, check_inputs,              &
                                    set_outputs, push_to_outputs

  USE ereport_mod, ONLY: ereport
  USE umPrintMgr, ONLY: umPrint, umMessage

  IMPLICIT NONE

  CHARACTER(len=*), PARAMETER, PRIVATE :: module_name = 'mo_parsec'
  INTEGER :: icode

  PUBLIC :: parsec

  CONTAINS

  !-----------------------------------------------------------------------------
  !> Main subroutine to run the cloud parcel model
  !! This is the main program to run the cloud parcel model.
  SUBROUTINE parsec(inputs, outputs)

    TYPE(parsec_inputs), INTENT(IN) :: inputs !< input structure
    TYPE(parsec_outputs), INTENT(OUT) :: outputs !< output structure

    TYPE(opticals) :: opts              !< optical properties for the run
    TYPE(diagnostics) :: diags          !< diagnostics for the run
    TYPE(setup) :: S                    !< setup variables for the run
    TYPE(bubble) :: B                   !< bubble variables for the run
    LOGICAL :: lascent                  !< Flag to check for ascent regime
    LOGICAL :: ssmax_reached            !< Flag to track whether simulation has reached ssmax
    LOGICAL :: going_up                 !< Flag to track whether bubble is going up, or going down
    LOGICAL :: first_ascent             !< Flag to track whether bubble is on its first ascent, or not
    LOGICAL :: cloud_base_found         !< Flag to track whether we have found cloud base or not
    LOGICAL :: nn_written               !< Flag to check if the previous outer-loop wrote to the nn_file
    INTEGER :: ihout                    !< Count through `zhout` (user-specified) input levels
    INTEGER :: pfout                    !< Count through `profileout` levels
    INTEGER :: vcycles_count            !< Count how many times we have hit cloud base
    REAL(wp) :: ssat_fact               !< Supersaturation factor [dimensionless]
    REAL(wp) :: ssat0                   !< Supersaturation ratio at previous innter-time-step (dtsub step) [dimensionless]
    REAL(wp) :: ssat_dyn                !< Dynamic supersaturation ratio [dimensionless]
    REAL(wp) :: ssat_eff                !< Effective supersaturation ratio [dimensionless]
    INTEGER :: it2
    INTEGER :: ntsub                    !< number of sub time-steps (for microphysics) [dimensionless]
    ! For tracking output calls
    INTEGER :: raw_num_output_calls     !< number of output calls to raw time levels
    INTEGER :: nn_num_output_calls      !< number of output calls to nn time levels
    INTEGER :: nn_specH_num_output_calls!< number of output calls to nn time levels for specH
    REAL(wp) :: start_time              !< simulation start time
    REAL(wp) :: current_time            !< simulation end time

    REAL(wp) :: f                       !< relative humidity [0->1]
    REAL(wp) :: Delta_t0_at_t0          !< Delta_t0 at t=0
    REAL(wp) :: T_at_t0                 !< Temp at t=0, [K]
    REAL(wp) :: P_at_t0                 !< Press at t=0, [Pa]

    CHARACTER(len=*), PARAMETER :: routine_name = 'parsec'  !< name of the routine

    INTEGER, PARAMETER :: chemchoice = 1 ! 0=default, 1=UKCA

    !-------------------------------------------------------
    ! Step 0: Set local declarations
    !-------------------------------------------------------
    lascent          = .TRUE.
    ssmax_reached    = .FALSE.
    going_up         = .TRUE.
    first_ascent     = .TRUE.
    cloud_base_found = .FALSE.
    nn_written       = .FALSE.
    ihout = 1
    pfout = 1
    vcycles_count = 0
    ! ssat_fact = 1.0_wp
    raw_num_output_calls       = 0
    nn_num_output_calls        = 0
    nn_specH_num_output_calls  = 0


    !-------------------------------------------------------
    ! Step 1: CPU time start
    !-------------------------------------------------------
    CALL cpu_time(start_time)           ! set start time
    CALL set_linelen(1, linelength)     ! set an initial guess at linelength
    ! CALL initial_splash


    !-------------------------------------------------------
    ! Step 2: Splash screen, unpack and check inputs
    !-------------------------------------------------------
    CALL unpack_inputs(inputs, S)
    IF (.NOT.S%doing_um_run) THEN
      CALL initial_splash
      CALL bannermessage("Pre-initialization")
    END IF
    CALL set_linelen(S%nat, linelength) ! overwrite linelength
    CALL check_inputs(inputs)


    !-------------------------------------------------------
    ! Step 3: Initialisation
    !-------------------------------------------------------
    IF (.NOT.S%doing_um_run) THEN
      CALL bannermessage("Initialization")
    END IF

    CALL set_outputs(outputs)
    CALL define_rebin_limits(S)
    CALL allocate_bubble(S, B)
    CALL allocate_diagnostics(S, diags)
    CALL allocate_setup(S)
    CALL define_rad(S%initwav, S%nwl, opts)
    CALL define_output_profiles(S)
    IF (S%iupadiabat.eqv..FALSE.) CALL get_tenvprofile(S)
    CALL init_dynamics(S, B)
    CALL init_chemistry(S%specl, S%icharge)
    CALL init_chemistry_constants(S)
    CALL init_aer(S, diags, B)
    CALL init_wetrad(S, diags, B%zt, B%ra, B%rd, B%xliq, B%zssat, B%rap)

    !IF (success.eqv..FALSE.) THEN
    !  RETURN !this should spit the nonsense values back to mo_ukca_parsec
    !END IF

    IF (S%doing_um_run.eqv..FALSE.) THEN
      CALL calculate_kohler_spectrum(S, B, diags)
    END IF

    CALL init_coalesc(S, B%rd_coa)
    CALL calculate_lwc(S, B)
    CALL calculate_zeta_eta_scrit(S, B, diags)
    CALL init_time(S, B, diags, ntsub, Delta_t0_at_t0, T_at_t0, P_at_t0)

    IF (.NOT.S%doing_um_run) THEN
      WRITE(std_out,FMT='(a)') "Initialisation complete"
    END IF

    !-------------------------------------------------------
    ! Step 4: Display initial
    !-------------------------------------------------------
    IF (.NOT.S%doing_um_run) THEN
      CALL display_initial(S, B, diags)          ! summarise model input
    END IF


    !-------------------------------------------------------
    ! Step 5: Initialise some model variables
    !-------------------------------------------------------
    B%smax      = B%zssat - 0.00001_wp
    B%zssat0    = B%zssat
    B%zcondens  = B%zlwc
    B%zlwc0     = B%zlwc
    B%zlwc00    = B%zlwc
    B%ssat_fact = 1.0_wp

    !-------------------------------------------------------
    ! Step 5b: Write initial data to files
    !-------------------------------------------------------
    IF (  (size(diags%fa_rebin, DIM=1) .ne. size(outputs%rebinned_droplet_spectra, DIM=1)) .OR. &
          (size(diags%fa_rebin, DIM=2) .ne. size(outputs%rebinned_droplet_spectra, DIM=2)) ) THEN
      WRITE(umMessage,FMT='(a)') 'ERROR: diags%fa_rebin) .ne. outputs%rebinned_droplet_spectra'
      CALL umPrint(umMessage,src=routine_name)
    END IF

    !-------------------------------------------------------
    ! Step 6: Write initial data to files
    !-------------------------------------------------------
    ! DELETED FOR UKCA INTEGRATION

    !-------------------------------------------------------
    ! Step 7: Simulation start message
    !-------------------------------------------------------
    IF (.NOT.S%doing_um_run) THEN
      CALL bannermessage("Simulation start")
      CALL parcel_rising_splash
    END IF

    !-------------------------------------------------------
    ! Step 8: Time loop for simulation
    !-------------------------------------------------------
    outerloop: DO                         ! external loop for cloud chemistry
      innerloop: DO it2 = 1, ntsub        ! internal loop for dynamics and microphysics

        !-------------------------------
        ! A1) Adjust the sub-timestep (only if variable timestep is ON)
        IF (S%variable_timestep) CALL adjust_dtsub(S, B, Delta_t0_at_t0, T_at_t0, P_at_t0, S%dtsub)

        !-------------------------------
        ! A2) Increment time
        B%ztime = B%ztime + S%dtsub

        !-------------------------------
        ! B) Display tracker message
        IF (.NOT.S%doing_um_run) THEN
          IF (mod(B%ztime+0.005_wp, 100.0_wp) .lt. 0.01_wp) CALL display_tracker_message(B%ztime, B%zh, B%zu, B%zssat)
        END IF

        !-------------------------------
        ! C) Parcel adiabatic ascent
        IF ( lascent ) CALL parcel(S, B)

        !-------------------------------
        ! D) Update supersaturation variables
        B%ssat_dyn = B%zssat
        B%ssat_eff = B%zssat0 + B%ssat_fact*(B%ssat_dyn - B%zssat0)

        !-------------------------------
        ! E) Condense water vapour
        CALL condense(S, B, diags, S%dtsub)

        !-------------------------------
        ! F) Calculate liquid water content
        CALL calculate_lwc(S, B)

        !-------------------------------
        ! G) Update condensed
        B%zcondens = B%zcondens + (B%zlwc - B%zlwc0)/B%zdilut

        !-------------------------------
        ! H) Expand parcel
        CALL expand(B%zlwc-B%zlwc0, B)

        !-------------------------------
        ! I) Update supersaturation factor
        IF (B%ssat_dyn-B%zssat0.ne.0.0_wp) B%ssat_fact=(B%zssat-B%zssat0)/(B%ssat_dyn-B%zssat0)

        !-------------------------------
        ! J) Detect cloud base
        IF ( cloud_base_found.eqv..FALSE. ) THEN
          IF ( B%zssat*B%zssat0<0.0_wp ) THEN
            diags%cloud_base = B%zh0 + (0.0_wp-B%zssat0) * ( (B%zh-B%zh0) / (B%zssat-B%zssat0)  ) ! interpolate to cloud base
            ! diags%cloud_top = diags%cloud_base + S%cloud_depth ! set cloud top
            IF (.NOT.S%doing_um_run) CALL cloud_base_splash(diags%cloud_base)
            ! DELETED FOR UKCA INTEGRATION
            diags%cloud_top  = diags%cloud_base + S%cloud_depth ! set cloud top
            cloud_base_found = .TRUE.
            ! DELETED FOR UKCA INTEGRATION
          END IF
        END IF

        !-------------------------------
        ! K) Option to switch to neutral buoyancy
        IF ( (S%istoptop.eqv..TRUE.) .AND. (B%zu.lt.-0.005_wp) ) lascent = .FALSE.

        !-------------------------------
        ! L) Option to stop ascent at specified depth through cloud
        IF ( (S%istopheight.eqv..TRUE.) .AND. &
              (cloud_base_found.eqv..TRUE.) .AND. &
              (B%zh.ge.diags%cloud_base+S%zstopheight)) lascent=.FALSE. ! turn off ascent

        !-------------------------------
        ! M) Option to do a vcycle
        IF ( S%vcycles.gt.0 ) THEN
          IF ( B%zh.ge.diags%cloud_top ) THEN
            B%zu=-S%downdraft
            pfout=1; ihout=1; ! reset
            going_up=.FALSE.; first_ascent=.FALSE.
            IF (.NOT.S%doing_um_run) THEN
              CALL cloud_top_splash(B%zh); CALL parcel_falling_splash
            END IF
            !!
          ELSE IF ( (B%zh.lt.diags%cloud_base ).AND. (going_up.eqv..FALSE.) ) THEN
            B%zu = S%updraft
            pfout=1; ihout=1; ! reset
            vcycles_count=vcycles_count+1
            going_up=.TRUE.
            IF (.NOT.S%doing_um_run) THEN
              CALL cloud_base_splash(B%zh); CALL parcel_rising_splash(vcycles_count)
            END IF
            !!
          END IF
        END IF

        !-------------------------------
        ! N) Save some model outputs
        ! DELETED FOR UKCA INTEGRATION

        !-------------------------------
        ! O) Supersaturation max reached?
        IF (ssmax_reached.eqv..FALSE.) THEN
          IF (B%zssat .gt. B%smax) THEN
            B%smax = B%zssat
          ELSE
            IF (.NOT.S%doing_um_run) CALL printSSmax_message(B%ztime, B%zh, diags%cloud_base, B%smax)
            ssmax_reached = .TRUE.
            ! DELETED FOR UKCA INTEGRATION
            !---------------------------
            IF (S%iendssmax.eqv..TRUE.) THEN ! simulation ends early, at ssmax
              EXIT outerloop
            ELSE ! time continues, but we want to make some file copies
              ! DELETED FOR UKCA INTEGRATION
            END IF
            !---------------------------
          END IF
        END IF

        !-------------------------------
        ! P) Update tracers for next loop
        B%zlwc0  = B%zlwc
        B%zssat0 = B%zssat
        B%zh0    = B%zh

      END DO innerloop


      !---------------------------------
      ! A) Perform collision-coalescence, accretion
      IF ( S%kprecip>=1 ) CALL coalesc(S, B)

      !---------------------------------
      ! B) Calculate liquid water path
      CALL calculate_lwp(S, B, B%zh-B%zh00)

      !---------------------------------
      ! C) Integrate optical quantities over dz
      IF (.NOT.S%doing_um_run) THEN
        IF (cloud_base_found.eqv..TRUE.) THEN
          CALL integrate_opticals(S, B, opts, diags, B%zh-B%zh00)
        END IF
      END IF

      !---------------------------------
      ! D) Output on raw time-levels
      ! DELETED FOR UKCA INTEGRATION

      !---------------------------------
      ! E) Update tracers ready for next loop
      B%zh00      = B%zh
      B%zlwc00    = B%zlwc
      opts%tau00     = opts%tau
      opts%tau_act00 = opts%tau_act
      opts%tau_int00 = opts%tau_int

      !---------------------------------
      ! F) Break clauses
      IF ( S%vcycles.gt.0 ) THEN
        IF ( vcycles_count.eq.S%vcycles ) EXIT ! break on v-cycles completion
      ELSE IF ( B%zh .ge. diags%cloud_top ) THEN
        IF (.NOT.S%doing_um_run) CALL cloud_top_splash(diags%cloud_top)
        EXIT ! break if over cloud top
      END IF
      IF ( B%ztime.ge.S%time_limit ) EXIT     ! break if time limit reached (for safety)


    END DO outerloop


    !-----------------------------------
    ! Step 9: Output snapshot at time end
    ! DELETED FOR UKCA INTEGRATION

    !-----------------------------------
    ! Step 10: Display quick diagnostics
    IF (.NOT.S%doing_um_run) THEN
      CALL balloonsplash
      CALL quicklook(S, B, opts, diags)
    END IF

    !-----------------------------------
    ! Step 10-b: Populate outputs
    CALL calculate_all(S, B, diags) ! ensure we calculate all things before returning !FIXME: uncomment later

    !-----------------------------------
    ! Step 10-c: Push outputs into the outputs structure, ready for return
    CALL push_to_outputs(S,B,diags,opts,outputs)

    !-----------------------------------
    ! Step 11: Tiny up and end program
    CALL end_simulation; RETURN


    !---------------------------------------------------------------------------
    CONTAINS
    !---------------------------------------------------------------------------


    !---------------------------------------------------------------------------
    !> Safely end the program
    !> To be called whenever we want to safely end the program.
    !> Here we can put any useful things we want executed at end-time.
    !> We calculate elapsed CPU time, and `CALL EXIT(0)`.
    IMPURE SUBROUTINE end_simulation

      INTEGER :: it1

      !---------------------------------
      ! Ending simulation splash
      CALL cpu_time(current_time)
      IF (.NOT.S%doing_um_run) THEN
        CALL bannermessage("Ending simulation")
        CALL print_elapsed_time(start_time, current_time)
      END IF

      !---------------------------------
      ! Do interpolation
      ! DELETED FOR UKCA INTEGRATION

      !---------------------------------
      ! Close open files/units for safety
      ! DELETED FOR UKCA INTEGRATION

      !---------------------------------
      ! De-allocate all
      ! Legacy

      !---------------------------------
      ! Display elapsed CPU time
      CALL cpu_time(current_time)
      IF (.NOT.S%doing_um_run) THEN
        CALL print_elapsed_time(start_time, current_time)
        WRITE(std_out,FMT='(a)') " "
      END IF

      !---------------------------------
      ! End program display message
      IF (.NOT.S%doing_um_run) THEN
        CALL bannermessage("Simulation Complete")
        WRITE(std_out,FMT='(a)') " "
      END IF

      !---------------------------------
      ! Exit safely
      ! CALL EXIT(status=0) !exit program. Success flag status=0
      RETURN


    END SUBROUTINE end_simulation


  END SUBROUTINE parsec


END MODULE mo_parsec


