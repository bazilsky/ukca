! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: Handles condensation, determines kohler curve
!                              parameters.
!
!                              Major Modification (vn 7): D. G. Partridge:
!                              Reformulated code to allow for variable time stepping scheme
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
MODULE mo_parsec_kohler

  USE mo_parsec_constants,    ONLY: p0, T00, avo, xmw, rgas, rhow, pi43, dpi,  &
                                    Ra_const, facci, rd_activ, nonsense, pi, sqrt2
  USE mo_parsec_commons,      ONLY: nl, naer, kohl_wetrad_bins, ss_bins,       &
                                    nact_criteria, naer_p1, naer_p2, naer_p3,  &
                                    nmodes_max, nmass_species
  USE mo_parsec_iostreams,    ONLY: std_out, std_err
  USE mo_parsec_kind,         ONLY: wp
  USE mo_parsec_m7par
  USE mo_parsec_roots,        ONLY: cmplx_roots_gen, solve_cubic_eq
  USE mo_parsec_thermotools,  ONLY: es, elet, diffusivity, conductivity,       &
                                    init_binradiuslimits
  USE mo_parsec_trindex
  USE mo_parsec_types,        ONLY: setup, diagnostics, bubble
  USE mo_parsec_misc,         ONLY: error_message, warning_message,            &
                                    cube_root

  USE errormessagelength_mod, ONLY: errormessagelength
  USE ereport_mod, ONLY: ereport
  USE umPrintMgr, ONLY: umPrint, umMessage

  IMPLICIT NONE

  CHARACTER(LEN=errormessagelength) :: cmessage
  CHARACTER(len=*), PARAMETER, PRIVATE :: module_name = 'mo_parsec_kohler'
  INTEGER :: icode

  !-------------------------------------
  ! Declare SURBOUTINEs PUBLIC/PRIVATE
  PUBLIC  :: init_wetrad, condense, calculate_lwc, calculate_kohler_spectrum,  &
              calculate_lwp, calculate_activated_fraction,                     &
              calculate_zeta_eta_scrit
  PRIVATE :: calcab, linear_interpolate, portion,                              &
              calculate_intersection_betwen_two_lines


  !-----------------------------------------------------------------------------
  CONTAINS
  !-----------------------------------------------------------------------------


  !-----------------------------------------------------------------------------
  !> Calculate zeta, eta, and scrit from ARG 2000. scrit is used for the
  !! calculation of N2 activation criteria. zeta and eta are diagnostics.
  IMPURE SUBROUTINE calculate_zeta_eta_scrit(S,B,DI)
    TYPE(setup), INTENT(IN) :: S
    TYPE(bubble), INTENT(IN) :: B
    TYPE(diagnostics), INTENT(INOUT) :: DI


    !NOTE: these constants are copies of what is used in the UM
    REAL(wp), PARAMETER :: gg = 9.80665         !< accelleration due to gravity [m s-2]
    REAL(wp), PARAMETER :: lc = 2.501e6         !< latent heat of condensation of water at 0degc  J/Kg
    REAL(wp), PARAMETER :: lc_sq = lc**2        !< square of latent heat of condensation of water at 0degc
    REAL(wp), PARAMETER :: mmw = 0.0180154      !< H2O ! molecular masses in kg/mol
    REAL(wp), PARAMETER :: m_air = 0.02897      !< Air ! molecular masses in kg/mol
    REAL(wp), PARAMETER :: cp = 1005.0          !< Specific heat at const p J/(kg.K)
    REAL(wp), PARAMETER :: rmol = 8.314         !< Molar universal gas constant (J/K/mol)
    REAL(wp), PARAMETER :: p0 = 101325.0        !< in Pa
    REAL(wp), PARAMETER :: zerodegc = 273.15    !< 0 degrees Celsius in Kelvin
    REAL(wp), PARAMETER :: rho_water = 1000.0   !< density of pure water (kg/m3)
    REAL(wp), PARAMETER :: tm = 273.15          !< tm, temperature at which fresh water freezes and ice melts

    REAL(wp) :: ptm1                    !< temperature [K]
    REAL(wp) :: pesw                    !< saturation water vapour pressure [Pa]
    REAL(wp) :: papm1                   !< pressure [Pa]
    REAL(wp) :: w                       !< updraft
    !REAL(wp) :: za                      !< kohler a
    !REAL(wp) :: zb                      !< kohler b
    REAL(wp) :: prdry                   !< dry radius for this mode in m
    REAL(wp) :: pn                      !< aerosol number concentration for each mode [m-3]

    REAL(wp) :: k, ka, dif, gamma, zgrowth, alpha
    REAL(wp) :: zsum, zf, zg
    REAL(wp) :: zeps
    REAL(wp) :: zsigmaln
    REAL(wp) :: zsten !< surface tension of water [Jm-2]
    REAL(wp) :: min_diff(S%na)
    REAL(wp) :: zsmax
    REAL(wp) :: zrc(naer,nmodes_max)    !< critical radius for each mode
    REAL(wp) :: zsumtop, zsumbot
    REAL(wp) :: no_ions_div_mm(nmass_species)
    REAL(wp) :: no_ions(nmass_species), mm(nmass_species)
    INTEGER :: closest_index, jt, jcp, jmode

    zeps = EPSILON(1.0)

    ptm1 = B%zt
    papm1 = B%zp
    w = B%zu
    !!! pesw = es(ptm1) !WARNING: ensure matches UM code
    pesw = 611*exp(17.27*(ptm1-273.15)/(ptm1-35.85)) !NOTE: for now let us just use this to remain consistent with the UM

    ! these will be output to diagnostics
    DI%zeta = nonsense
    DI%eta = nonsense
    DI%zeta_over_eta = nonsense
    DI%N2_rcrit = nonsense

    !-----------------------------------
    !-----------------------------------
    ! Stuff which is independent of the mode (mostly depends on temperature, pressure, and other thermo properties)
    !--- Abdul-Razzak et al. (1998) (Eq. 11):
    alpha = (gg * mmw * lc) / (cp * rmol * ptm1**2) - (gg * m_air) / (rmol * ptm1)

    !--- Abdul-Razzak et al. (1998) (Eq. 12):
    gamma = (rmol * ptm1) / (pesw * mmw) + (mmw * lc_sq) / (cp * papm1 * m_air * ptm1)

    !--- Diffusivity of water vapour in air (P&K, 13.3) [m2 s-1]:
    !---  RW Code from Steve Ghan
    dif = 0.211 * (p0 / papm1) * ( (ptm1 / zerodegc)**1.94) * 1.0e-4 !in m^2/s

    !--- Thermal conductivity ka (P&K, 13.18) [cal cm-1 s-1 K-1]:
    ka = (5.69 + 0.017*(ptm1 - tm)) * 1.0e-5

    ! Moist air, convert to [J m-1 s-1 K-1]:
    k = ka * 4.186 * 1.0e2

    ! Abdul-Razzak et al. (1998) (Eq. 16):
    zgrowth = 1.0 / &
              ( &
              (rho_water * rmol * ptm1) / (pesw * dif * mmw) + &
              (lc * rho_water) / (k * ptm1) * ( (lc * mmw) / (ptm1 * rmol) - 1.0) &
              )

    !-----------------------------------
    DO jt=1,S%nat
      zsum = 0.0_wp
      DO jmode=1,S%nmode(jt)

        ! unpack a couple of things from the inputs
        pn = S%fn(jt,jmode)             ! aerosol number concentration for this mode
        prdry = S%rmean(jt,jmode)*1e-6  ! dry radius for this mode in m (converting from um to m as required)

        ! calculate za
        zsten = S%surf_tens * 1.0e-3 ! unpack surface tension from inputs, and convert from mN/m to J/m2
        DI%za_diags(jt,jmode) = (2.0*zsten*mmw) / (rho_water*rmol*ptm1)
     
        ! calculate zb
        mm(:) = aer_weights*1e-3 ! convert from g/mol to kg/mol
        no_ions(:) = aer_ions(:) ! get number of ions
        !!get number of ions per kg/mol
        WHERE (mm(:) /= 0.0_wp)
          no_ions_div_mm(:) = no_ions(:) / mm(:)
        ELSEWHERE
          no_ions_div_mm(:) = 0.0_wp
        END WHERE
        !
        zsumtop = 0.0
        zsumbot = 0.0
        DO jcp=1,nmass_species
          zsumtop = zsumtop + S%fm_aer(jt,jcp) * no_ions_div_mm(jcp)
          zsumbot = zsumbot + S%fm_aer(jt,jcp) / (aer_densities(jcp)*1.0e3_wp)   !NOTE: coverting aer_densities from [g cm-3] to [kg m-3]
        
          !! Jamie - testing with mass mixing ratios - matches um!
          !zsumtop = zsumtop + S%zxtm1(jt,jcp) * no_ions_div_mm(jcp)
          !zsumbot = zsumbot + S%zxtm1(jt,jcp) / (aer_densities(jcp)*1.0e3_wp)
        END DO
        DI%zb_diags(jt,jmode) = (mmw*zsumtop) / (rho_water*zsumbot)

        !--- calculate ln(sigmag)
        zsigmaln = LOG( S%sig(jt,jmode) ) ! I have checked, sig should be in nm here

        !FIXME Tidy up: answered in code review
        ! (7 in ARG 2000):
        zf = 0.5 * EXP(2.5 * zsigmaln**2) 

        ! (8 in ARG 2000):
        zg = 1.0 + 0.25 * zsigmaln

        ! (10 in ARG 2000): !NOTE: in the UM code zeta is written as zxi
        DI%zeta = 2.0 * DI%za_diags(jt,jmode) / 3.0 * SQRT(alpha * w / zgrowth)

        ! (11 in ARG 2000):
        DI%eta(jt,jmode) = ((alpha * w / zgrowth)**1.5) / (2.0 * pi * rho_water * gamma * pn)

        ! Calculate zeta/eta for output
        DI%zeta_over_eta(jt,jmode) = DI%zeta / DI%eta(jt,jmode)

        ! (9 in ARG 2000):
        DI%zsm(jt,jmode) =  2.0 / sqrt(DI%zb_diags(jt,jmode)) * (DI%za_diags(jt,jmode) / (3.0*prdry))**1.5

        ! (6 in ARG 2000): !NOTE unused in parsec, but including for reference. We use the parsec calculated smax instead
        ! zsum = zsum + (1.0 / DI%zsm(jt,jmode)**2 * &
        !       ( zf*DI%zeta_over_eta(jt,jmode)**1.5 + &
        !       zg*(DI%zsm(jt,jmode)**2 / &
        !       (DI%eta(jt,jmode) + 3.0*DI%zeta))**0.75) )

        ! IF (zsum > zeps) THEN
        !   zsmax=1.0/SQRT(zsum)
        !   IF (debug) print*, 'zsmax(jt)', zsmax
        ! ELSE
        !   zsmax=0.0
        ! END IF

      END DO
    END DO


    !-----------------------------------
    ! Calculate critical radius per mode following ARG 2000.
    ! DO jt=1,S%nat
    !   DO jmode=1,S%nmode(jt)

    !     IF (zsmax > zeps) THEN
    !       ! Abdul-Razzak et al. critical radius (12 in ARG 2000)
    !       DI%N2_rcrit(jt,jmode) = prdry * (DI%zsm(jt,jmode) / zsmax)**(2.0/3.0)
    !     END IF

    !   END DO
    ! END DO

    RETURN

  END SUBROUTINE calculate_zeta_eta_scrit


  !-----------------------------------------------------------------------------
  !> Calculates the activated and unactived fractions of droplets for each bin
  !! and type. This subroutine also calculate the minimum activated dry radius
  !! for every aerosol type and for every activation criteria.
  IMPURE SUBROUTINE calculate_activated_fraction(S, B, DI)
    TYPE(setup), INTENT(IN) :: S
    TYPE(bubble), INTENT(IN) :: B
    TYPE(diagnostics), INTENT(INOUT) :: DI

    INTEGER :: jt
    INTEGER :: criteria6_min_act_index

    INTEGER, PARAMETER :: criteria_1 = 1, &
                          criteria_2 = 2, &
                          criteria_3 = 3, &
                          criteria_4 = 4, &
                          criteria_5 = 5, &
                          criteria_6 = 6

    CHARACTER(len=*), PARAMETER :: routine_name = 'calculate_activated_fraction'

    ! initialise the activated fraction to nonsense value to begin
    DI%ra_act = nonsense

    ! Loop through the bins and calculate the activated fraction
    DO jt=1,S%nat

      !---------------------------------
      ! CRITERIA [N1]: N(R_wet>1 um) @ssmax
      !---------------------------------
      IF (nact_criteria.ge.criteria_1) CALL calculate_using_activation_criteria_method_1

      !---------------------------------
      ! CRITERIA [N2]: N(SSmax>S_crit) @T=T0
      !---------------------------------
      IF (nact_criteria.ge.criteria_2) CALL calculate_using_activation_criteria_method_2

      !---------------------------------
      ! CRITERIA [N3]: N(SSmax>S_crit) @T=T0
      !---------------------------------
      IF (nact_criteria.ge.criteria_3) CALL calculate_using_activation_scrit_method(DI%scrit00, criteria=criteria_3)

      !---------------------------------
      ! CRITERIA [N4]: N(SSmax>S_crit) @ssmax
      !---------------------------------
      IF (nact_criteria.ge.criteria_4) CALL calculate_using_activation_scrit_method(B%scrit, criteria=criteria_4)

      !---------------------------------
      ! CRITERIA [N6]: N(R_wet>R_crit) @ssmax (!NOTE:do before criteria_5 as it sets the criteria6_min_act_index required for criteria_5)
      !---------------------------------
      IF (nact_criteria.ge.criteria_6) CALL calculate_using_activation_criteria_method_6

      !---------------------------------
      ! CRITERIA [N5]: N(R_wet>R_crit) @ssmax (!NOTE:do after criteria_6 as it uses criteria6_min_act_index)
      !---------------------------------
      IF (nact_criteria.ge.criteria_5) CALL calculate_using_activation_criteria_method_5


    END DO


    ! check that the fractions are within bounds 0->1
    IF (ANY(DI%fraction_activated .lt. 0.0_wp) .OR. ANY(DI%fraction_activated .gt. 1.0_wp)) THEN
      CALL error_message(1,module_name,routine_name,'fraction_activated outside of bounds [0,1] !!!')
    END IF


    RETURN

    CONTAINS

    !---------------------------------------------------------------------------
    !> Neat way of packaging up the activation criteria method 1
    SUBROUTINE calculate_using_activation_criteria_method_1
      INTEGER :: ja, criteria
      criteria = criteria_1
      DI%fraction_activated(jt,:,criteria_1) = 0.0_wp ! set to zero initially

      DO ja=1,S%na

        IF (B%rd(jt,ja) >= rd_activ) THEN
          DI%fraction_activated(jt, ja:S%na, criteria) = 1.0_wp ! set all above the first activated index to 1.0
          DI%ra_act(jt,criteria) = B%ra(ja)
          EXIT ! exit loop as we have found the first activated bin and activated all bins after it
        END IF

      END DO

      RETURN

    END SUBROUTINE calculate_using_activation_criteria_method_1

    !---------------------------------------------------------------------------
    !> Neat way of packaging up the activation criteria method 2
    SUBROUTINE calculate_using_activation_criteria_method_2
      !TODO: this is really ugly, and probably inefficient. But it works for now. Refactor later please!
      REAL(wp) :: scrit_lims(S%na+1)
      LOGICAL :: bool1, bool2, bool3
      REAL(wp) :: portion_temp
      REAL(wp) :: rcrit
      INTEGER :: ract_i
      INTEGER :: criteria2_min_act_index
      INTEGER :: ja, criteria, jmode
      REAL(wp) :: ract_upper, ract_lower
      REAL(wp) :: zeps, prdry
      REAL(wp) :: upsilon, N2_acti, N2_act

      criteria = criteria_2
      DI%fraction_activated(jt,:,criteria) = 0.0_wp ! set to zero initially
      criteria2_min_act_index = -999


      ! Calculate N2_rcrit for each mode, using our supersaturation value
      !-----------------------------------
      zeps = EPSILON(1.0)
      ! Calculate critical radius per mode
      DO jmode=1,S%nmode(jt)

        DI%N2_rcrit(jt,jmode) = nonsense
        IF (B%zssat > zeps) THEN
          ! Abdul-Razzak et al. critical radius (12 in ARG 2000)
          prdry = S%rmean(jt,jmode)*1e-6  ! dry radius for this mode in m (converting from um to m as required)
          DI%N2_rcrit(jt,jmode) = prdry * (DI%zsm(jt,jmode) / B%zssat)**(2.0/3.0)
        END IF

      END DO

      ! grab the minimum activation radius rcrit from DI%N2_rcrit
      rcrit =  MINVAL(DI%N2_rcrit(jt,1:S%nmode(jt)), MASK=DI%N2_rcrit(jt,1:S%nmode(jt)) > 0.0_wp)

      ! Bin-based method, i.e., activation criteria N2 
      IF (S%interpolate_activated_fraction .eqv. .TRUE.) THEN ! count all bins which activate, and interpolate between activated and unactivated bins

        DO ja=1,S%na

          IF (B%ra(ja) .gt. rcrit) THEN
            ract_i = ja ! activated index

            ract_upper = S%ra_lims(ract_i+1)
            ract_lower = S%ra_lims(ract_i)
            IF (rcrit.lt.ract_lower) THEN ! little catch if we have selected one ract_i index too far along
              ract_i = ract_i-1
              ract_upper = S%ra_lims(ract_i+1)
              ract_lower = S%ra_lims(ract_i)
            END IF

            DI%fraction_activated(jt,ract_i,criteria) = (ract_upper-rcrit)/(ract_upper-ract_lower) ! fraction of the bin which activates
            DI%fraction_activated(jt,ract_i+1:,criteria) = 1.0_wp ! all bins beyond fully activate
            DI%ra_act(jt,criteria) = rcrit ! set the activated radius

            EXIT

          END IF

        END DO

      ELSE ! simply count all bins which activate with no interpolation

        DO ja=1,S%na

          !TODO: test this
          IF (B%ra(ja)>rcrit) THEN
            criteria2_min_act_index = ja
            DI%fraction_activated(jt,ja:,criteria) = 1.0_wp
            DI%ra_act(jt,criteria) = B%ra(ja)
            EXIT
          END IF
        END DO

      END IF

      ! Modal-based method, i.e., activation criteria N1_modal 
      DO jmode=1,S%nmode(jt)
        prdry = S%rmean(jt,jmode)*1e-6  ! dry radius for this mode in m (converting from um to m as required)
        upsilon = LOG(rcrit/prdry)/sqrt2/LOG(S%sig(jt,jmode))
        DI%N1_modal(jt,jmode) = 0.5*S%fn(jt,jmode)*(1-ERF(upsilon))
        !TODO: double check against met office version "ERFum()". 
      END DO

      RETURN

    END SUBROUTINE calculate_using_activation_criteria_method_2

    !---------------------------------------------------------------------------
    !> Neat way of packaging up the activation criteria method scrit
    SUBROUTINE calculate_using_activation_scrit_method(scrit, criteria)
      REAL(wp), INTENT(IN) :: scrit(naer,S%nat)
      INTEGER, INTENT(IN) :: criteria
      !TODO: this is really ugly, and probably inefficient. But it works for now. Refactor later please!
      REAL(wp) :: scrit_lims(S%na+1)
      LOGICAL :: bool1, bool2, bool3
      REAL(wp) :: portion_temp
      INTEGER :: criteria_min_act_index
      INTEGER :: ja


      DI%fraction_activated(jt,:,criteria) = 0.0_wp ! set to zero initially
      criteria_min_act_index = -999

      IF (S%interpolate_activated_fraction .eqv. .TRUE.) THEN ! count all bins which activate, and interpolate between activated and unactivated bins

        ! Step 1: set the scrit limits
        ! for bin 1 lower boundary, just set to same as scrit of that bin
        ja = 1; scrit_lims(ja) = scrit(jt,ja)
        ! for bin na upper boundary, just set to same as scrit of that bin
        ja = S%na; scrit_lims(ja+1) = scrit(jt,ja)
        ! now go through and set the scrit for all scrit bin limits
        DO ja=2,S%na
          scrit_lims(ja) = linear_interpolate(S%ra_lims(ja), [B%ra(ja-1),scrit(jt,ja-1)], [B%ra(ja),scrit(jt,ja)])
        END DO

        ! Step 2: calculate the fraction activated
        DO ja=1,S%na ! loop upwards (!NOTE: differs from interpolation method N2)

          ! Step 2a: create the boolean conditions for the lower and upper half of the bin
          bool1 = ( B%zssat > scrit_lims(ja) )
          bool2 = ( B%zssat > scrit(jt,ja) )
          bool3 = ( B%zssat > scrit_lims(ja+1) )

          ! Step 2b: test the lower half of the bin
          IF (bool1 .AND. bool2) THEN ! lower half of bin fully activates
            criteria_min_act_index = ja
            DI%fraction_activated(jt,ja,criteria) = DI%fraction_activated(jt,ja,criteria) + 0.5_wp
          ELSE IF (bool1 .AND. .NOT. bool2 ) THEN ! lower half of bin partially activates (lower portion)
            criteria_min_act_index = ja
            DI%fraction_activated(jt,ja,criteria) = DI%fraction_activated(jt,ja,criteria) + &
              0.5_wp*portion( B%zssat, scrit_lims(ja), scrit(jt,ja),scrit_lims(ja) )
          ELSE IF (.NOT.bool1.AND.bool2) THEN ! lower half of bin partially activates (upper portion)
            criteria_min_act_index = ja
            portion_temp = portion( scrit(jt,ja), B%zssat, scrit(jt,ja), scrit_lims(ja) )
            DI%fraction_activated(jt,ja,criteria) = DI%fraction_activated(jt,ja,criteria) + 0.5_wp*portion_temp
            IF (DI%ra_act(jt,criteria)==nonsense) THEN
              DI%ra_act(jt,criteria) = B%ra(ja) - portion_temp*(B%ra(ja)-S%ra_lims(ja)) !interpolate (only if not already set)
            END IF
          END IF

          ! Step 2c: test the upper half of the bin
          IF (bool2 .AND. bool3) THEN ! upper half of bin fully activates
            criteria_min_act_index = ja
            DI%fraction_activated(jt,ja,criteria) = DI%fraction_activated(jt,ja,criteria) + 0.5_wp
          ELSE IF (bool2.AND..NOT.bool3) THEN ! upper half of bin partially activates (lower portion)
            criteria_min_act_index = ja
            portion_temp = portion( B%zssat,scrit(jt,ja), scrit_lims(ja+1), B%scrit(jt,ja) )
            DI%fraction_activated(jt,ja,criteria) = DI%fraction_activated(jt,ja,criteria) + 0.5_wp*portion_temp
          ELSE IF (.NOT.bool2.AND.bool3) THEN ! upper half of bin partially activates (upper portion)
            criteria_min_act_index = ja
            portion_temp = portion( scrit_lims(ja+1), B%zssat, scrit_lims(ja+1), scrit(jt,ja) )
            DI%fraction_activated(jt,ja,criteria) = DI%fraction_activated(jt,ja,criteria) + 0.5_wp*portion_temp
            IF (DI%ra_act(jt,criteria)==nonsense) DI%ra_act(jt,criteria) = B%ra(ja) + portion_temp*(S%ra_lims(ja+1)-B%ra(ja)) !interpolate (only if not already set)
          END IF

          IF (criteria_min_act_index > 0) THEN
            DI%fraction_activated(jt, criteria_min_act_index+1:S%na, criteria) = 1.0_wp ! activate all bins from first activated index +1 to end
            EXIT ! exit loop as we have found the first activated bin and added to DI%fraction_activated
          END IF

        END DO

      ELSE

        DO ja=1,S%na
          IF (B%zssat .gt. B%scrit(jt,ja)) THEN
            DI%fraction_activated(jt,ja:S%na,criteria) = 1.0_wp ! activate all bins from first activated index to end
            DI%ra_act(jt,criteria) = B%ra(ja)
            EXIT ! exit loop as we have found the first activated bin and activated all bins after it
          END IF
        END DO

      END IF

      RETURN
    END SUBROUTINE calculate_using_activation_scrit_method

    !---------------------------------------------------------------------------
    !> Neat way of packaging up the activation criteria method 5
    SUBROUTINE calculate_using_activation_criteria_method_5
      INTEGER :: criteria
      criteria = criteria_5
      DI%fraction_activated(jt,:,criteria) = 0.0_wp ! set to zero initially

      IF (criteria6_min_act_index>0) THEN
        DI%fraction_activated(jt, criteria6_min_act_index:, criteria) = 1.0_wp ! set everything from first activated index to end to 1.0
        DI%ra_act(jt,criteria) = DI%ra_act(jt,criteria_6) ! set as same as criteria 6
      END IF

      RETURN
    END SUBROUTINE calculate_using_activation_criteria_method_5

    !---------------------------------------------------------------------------
    !> Neat way of packaging up the activation criteria method 6
    SUBROUTINE calculate_using_activation_criteria_method_6
      INTEGER :: ja, criteria
      criteria = criteria_6
      DI%fraction_activated(jt,:,criteria) = 0.0_wp ! set to zero initially
      criteria6_min_act_index = -999

      DO ja=S%na,1,-1 ! must loop down to get criteria6_min_act_index coming out correctly

        IF (B%rd(jt,ja) .gt. B%rcrit(jt,ja)) THEN
          IF ((B%rd(jt,ja)>1e-9)) THEN 
            ! Catch because wet radius for very small droplets is sometimes greater then critical wet radius. 
            ! *** More eloquent solution to be included in future revisions ***
            criteria6_min_act_index = ja ! set the first activated index
            DI%fraction_activated(jt,ja,criteria) = 1.0_wp
            DI%ra_act(jt,criteria) = B%ra(ja)
          END IF 
        END IF

      END DO

      RETURN
    END SUBROUTINE calculate_using_activation_criteria_method_6


  END SUBROUTINE calculate_activated_fraction


  !-----------------------------------------------------------------------------
  !> Calculates a half of a portion of a line
  REAL(wp) FUNCTION portion(upperx,lowerx,x2,x1)
    REAL(wp), INTENT(IN) :: x1, x2, upperx, lowerx

    portion =  (upperx-lowerx) / (x2-x1)

    RETURN
  END FUNCTION portion


  !-----------------------------------------------------------------------------
  !> Linear interpolation function
  !NOTE: could move this into its own module to package up general maths tools?
  PURE FUNCTION linear_interpolate(x,point1,point2) RESULT(y)
    REAL(wp), INTENT(IN) :: x
    REAL(wp), INTENT(IN) :: point1(2)
    REAL(wp), INTENT(IN) :: point2(2)

    REAL(wp) :: y ! this is returned

    REAL(wp) :: x1, y1, x2, y2 ! intermediate quantities

    x1 = point1(1); y1 = point1(2)
    x2 = point2(1); y2 = point2(2)

    y = y1 + (x - x1) * (y2 - y1)/(x2 - x1) ! linear interpolation equation

    RETURN

  END FUNCTION linear_interpolate


  !-----------------------------------------------------------------------------
  FUNCTION calculate_intersection_betwen_two_lines(point1, point2, point3, point4) result(intersection_point)
    REAL(wp), INTENT(IN) :: point1(2)
    REAL(wp), INTENT(IN) :: point2(2)
    REAL(wp), INTENT(IN) :: point3(2)
    REAL(wp), INTENT(IN) :: point4(2)

    ! assume there is a line from point1 to point2 and a line from point3 to point4

    REAL(wp) :: m1, c1, m2, c2
    REAL(wp) :: x, y

    REAL(wp), DIMENSION(2) :: intersection_point

    ! calculate the gradient and intercept of the first line
    m1 = (point2(2) - point1(2)) / (point2(1) - point1(1))
    c1 = point1(2) - m1*point1(1)

    ! calculate the gradient and intercept of the second line
    m2 = (point4(2) - point3(2)) / (point4(1) - point3(1))
    c2 = point3(2) - m2*point3(1)

    ! calculate the intersection point
    x = (c2 - c1) / (m1 - m2)
    y = m1*x + c1

    ! return the intersection point
    intersection_point(1) = x
    intersection_point(2) = y

    RETURN
  END FUNCTION calculate_intersection_betwen_two_lines


  !-----------------------------------------------------------------------------
  !> Calculates the liquid water content in the cloud and precipitation
  !! drop populations, as well as the total liquid water content.
  PURE SUBROUTINE calculate_lwc(S, B)
    TYPE(setup), INTENT(IN) :: S        !< setup structure
    TYPE(bubble), INTENT(INOUT) :: B    !< bubble structure

    INTEGER :: jt
    REAL(wp) :: binvol(S%na), binvol_c(S%na_coa)

    CHARACTER(len=*), PARAMETER :: routine_name = 'calculate_lwc'

    DO jt = 1, S%nat
      binvol(:)   = pi43 * B%fa(jt, :) * (B%rd(jt, :)**3 - B%rap(jt, :)**3) ! binvol in m3_h2o/g_air
      B%zlwc_cl(jt) = SUM(binvol)*1e6               ! in g_h2o/g_air
    END DO

    binvol_c(:) = pi43*B%fa_coa(:)*B%rd_coa(:)**3     ! binvol in m3_h2o/g_air

    ! final calculation ready to return
    B%zlwc_coa = SUM(binvol_c)*1e6                  ! in g_h2o/g_air
    B%zlwc = SUM(B%zlwc_cl(1:S%nat)) + B%zlwc_coa

    RETURN
  END SUBROUTINE calculate_lwc


  !-----------------------------------------------------------------------------
  !> Calculates the liquid water path in the cloud and precipitation drop
  !! populations, as well as the total liquid water content.
  PURE SUBROUTINE calculate_lwp(S, B, dz)
    TYPE(setup), INTENT(IN) :: S        !< setup structure
    TYPE(bubble), INTENT(INOUT) :: B    !< bubble structure
    REAL(wp), INTENT(IN) :: dz          !< Difference between altitudes [m]

    ! local quantities for calculation of cloud liquid water content etc
    REAL(wp) :: plwc_cl(naer)           !< Cloud liquid water content, in [g_h2o g_air-1] (zlwc_cl)
    REAL(wp) :: plwc_coa                !< Precipitation liquid water content, in [g_h2o g_air-1]
    REAL(wp) :: plwc                    !< Total liquid water content, in [g_h2o g_air-1]
    REAL(wp) :: binvol(S%na)
    REAL(wp) :: binvol_c(S%na_coa)
    INTEGER :: jt

    CHARACTER(len=*), PARAMETER :: routine_name = 'calculate_lwp'


    !-----------------------------------
    DO jt = 1, S%nat
      binvol(:) = pi43*B%fa(jt, :)*(B%rd(jt, :)**3 - B%rap(jt, :)**3)       ! binvol in m3_h2o/g_air
      plwc_cl(jt) = SUM(binvol)*1e6_wp                                ! in g_h2o/g_air
    END DO

    !-----------------------------------
    binvol_c(:) = pi43*B%fa_coa(:)*B%rd_coa(:)**3     ! binvol in m3_h2o/g_air

    !-----------------------------------
    ! Final calculation ready to return
    plwc_coa = SUM(binvol_c)*1e6_wp               ! in g_h2o/g_air
    plwc = SUM(plwc_cl(1:S%nat)) + plwc_coa

    !-----------------------------------
    ! Add to liquid water path
    B%lwp = B%lwp + B%rhoa*dz*(plwc+B%zlwc00)/2.0_wp
    !!NOTE: we are using prhoa and assuming it does not vary over dz very much.
    !! In future, we may want to carry rhoa0 as a tracer and update each timestep


    RETURN
  END SUBROUTINE calculate_lwp


  !-----------------------------------------------------------------------------
  !> Initialises wet aerosol radius inside the parcel.
  !! Calculates the initial wet radius of aerosols based on the kohler equation
  !! by solving /(s*a**4 - A*a**3 + r**3*(B-s)*a + A*r**3 = 0/).
  IMPURE SUBROUTINE init_wetrad(S, DI, pt, ra, rd, xliq, pssat, rap)
    TYPE(setup), INTENT(IN) :: S
    TYPE(diagnostics), INTENT(INOUT) :: DI
    REAL(wp), INTENT(IN)    :: pt
    REAL(wp), INTENT(IN)    :: ra(S%na)
    REAL(wp), INTENT(INOUT) :: rd(naer,S%na)
    REAL(wp), INTENT(INOUT) :: xliq(nl,naer,S%na)
    REAL(wp), INTENT(IN)    :: pssat
    REAL(wp), INTENT(OUT)   :: rap(naer,S%na)

    INTEGER, PARAMETER :: m = 4
    COMPLEX(wp) :: aa(m+1), zero
    COMPLEX(wp) :: roots(m)
    REAL(wp) :: realroots(m)
    REAL(wp) :: coef(m+1)

    REAL(wp) :: rap3
    REAL(wp) :: a, b
    LOGICAL :: polish
    INTEGER :: it, i, j, iter
    LOGICAL :: use_roots_as_starting_points

    CHARACTER(len=*), PARAMETER :: routine_name = 'init_wetrad'

    REAL(wp) :: rcrit_condense
    REAL(wp) :: scrit_condense

    polish = .TRUE.
    zero = (0.0_wp,0.0_wp)

    ! initialize coefficient vectors once
    coef(:) = 0.0_wp
    aa(:) = zero

    ! Compute coef(5) once (kept same FP expression order)
    IF (pssat .eq. 0.0_wp) THEN
      coef(5) = -1e-6_wp
    ELSE
      coef(5) = log(pssat + 1.0_wp)     ! explicit kind to avoid promotions
    END IF

    coef(3) = 0.0_wp

    DO it = 1, S%nat
      rd(it,:) = 3.0_wp*ra
      use_roots_as_starting_points = .FALSE.

      DO i = 1, S%na
        DO iter = 1, 1
          rap3 = 0.0_wp
          CALL calcab(S, pt, rap3, rd(it, i), xliq(:, it, i), a, b, &
                      DI%rcrit00(it, i), DI%scrit00(it, i), rcrit_condense, scrit_condense)

          rap(it, i) = max(cube_root(rap3), ra(i))
          rap3 = rap(it, i)**3
          b = b / rap3

          coef(4) = -a
          coef(2) = (b - coef(5)) * rap3
          coef(1) = -coef(4) * rap3

          ! --- Removed redundant aa = 0.0_wp here.
          !     Every aa(j) is written in the loop below, so the zeroing was a wasted write.
          DO j = 1, m + 1
            aa(j) = cmplx(coef(j), 0.0_wp, KIND=wp)
          END DO

          ! Root finding — kept exactly the same call/order
          CALL cmplx_roots_gen(roots, aa, m, polish, use_roots_as_starting_points)
          use_roots_as_starting_points = .TRUE.
          realroots = REAL(roots, KIND=wp)

          IF (COUNT(realroots > 0.0_wp) > 0) THEN
            rd(it, i) = MINVAL(realroots, MASK = realroots > 0.0_wp)
          ELSE
            rd(it, i) = 0.0_wp
          END IF

        END DO
      END DO
    END DO

    RETURN
  END SUBROUTINE init_wetrad

  !-----------------------------------------------------------------------------
  !> Calculation of quantities from kohler quantities.
  !-----------------------------------------------------------------------------
  IMPURE SUBROUTINE calcab(S, pt, rap3, rwet, xwet, a, b, rcrit, scrit, rcrit_condense, scrit_condense)
    TYPE(setup), INTENT(IN)    :: S
    REAL(wp),    INTENT(IN)    :: pt
    REAL(wp),    INTENT(OUT)   :: rap3
    REAL(wp),    INTENT(IN)    :: rwet
    REAL(wp),    INTENT(INOUT) :: xwet(nl)
    REAL(wp),    INTENT(OUT)   :: a, b
    REAL(wp),    OPTIONAL, INTENT(OUT) :: rcrit, scrit
    REAL(wp),    OPTIONAL, INTENT(OUT) :: rcrit_condense, scrit_condense

    INTEGER, PARAMETER :: r = 3
    COMPLEX(wp) :: rr(r+1)
    COMPLEX(wp) :: roots_r(r)
    REAL(wp)    :: realroots_r(r)
    REAL(wp)    :: coef_r(r+1)
    LOGICAL     :: polish
    INTEGER     :: k, solve_rcondense
    REAL(wp)    :: drvol, totion, orgsol, fsolv, cso4
    REAL(wp)    :: totorg, vorg, totbc, vbc, totdust, vdust, vsol, vss
    REAL(wp)    :: inv_drvol

    CHARACTER(len=*), PARAMETER :: routine_name = 'calcab'

    !-------------------------------------------------------
    ! Step 1: Calculate organic dissociation
    !-------------------------------------------------------

    ! --- Particle liquid volume ---
    drvol = pi43 * rwet**3

    IF (drvol > 0.0_wp) THEN
      !inv_drvol = 1.0_wp / drvol
      
      ! Jamie test organics for fixed van't hoff factor - same as UM
      ! N.b., this bit is different slightly to trunk parsec, ...
      ! check where this came from.

      !! Combine organics exactly as before (no reorder of ops)
      !xwet(iorgt) = xwet(iorgt) + xwet(iorgm)
      !xwet(iorgm) = 0.0_wp

      !! Replace masked SUM with counted loop for vectorization
      !totion = 0.0_wp
      !DO k = 1, nl
      !  IF (S%icharge(k) /= 0.0_wp) totion = totion + xwet(k)
      !END DO
      !totion = totion / avo

      !cso4 = totion * 1e-3_wp * inv_drvol
      !IF (cso4 < 10.0_wp) cso4 = 10.0_wp
      !cso4 = log(cso4)

      !orgsol = socfac(1) + (socfac(2) + socfac(3) * cso4) * cso4
      !orgsol = exp(orgsol) * 1.0e3_wp
      !totorg = xwet(iorgt) / avo
      !fsolv  = orgsol / (MAX(totorg, 1e-30_wp) * inv_drvol)
      !IF (fsolv > 1.0_wp) fsolv = 1.0_wp
      !IF (fsolv < 0.0_wp) fsolv = 0.0_wp

      !! Re-partition organics (same math order)
      !xwet(iorgm) = fsolv * xwet(iorgt)
      !xwet(iorgt) = (1.0_wp - fsolv) * xwet(iorgt)



      !! Jamie - should now recalculate totion, to include soluble organics
      totion = sum(xwet(:), MASK=(S%icharge(:).ne.0.0_wp) )/avo

      !-------------------------------------------------------
      ! Step 2: Calculate dry radius cubed (r**3),
      ! to be used in inirad and condense
      !-------------------------------------------------------

      !-------------------------------
      ! sulphate volumes:
      vsol  = xwet(iso4a) * wnh4hso4 / (dnh4hso4 * 1e6_wp * avo)
      vsol  = vsol + (xwet(iso4h) + xwet(iso4o)) * wh2so4 / (dh2so4 * 1e6_wp * avo)

      !-------------------------------
      ! chlorine volumes
      vss   = xwet(iclm) * wnacl / (dnacl * 1e6_wp * avo)

      !-------------------------------
      ! organics
      totorg = xwet(iorgm) + xwet(iorgt)   ! total
      vorg   = totorg * woc / (doc * 1e6_wp * avo) ! volume

      !-------------------------------
      ! black carbon
      totbc  = xwet(ibc)               ! total
      vbc    = totbc * 1e-12_wp / dbc      ! volume

      !-------------------------------
      ! dust
      totdust = xwet(idust)             ! total
      vdust   = totdust * 1e-12_wp / ddust  ! volume

      !-------------------------------
      ! radius^3 of dry matter
      rap3 = (vsol + vorg + vbc + vdust + vss) / pi43    ! radius^3 of dry matter


    ELSE
      ! Same masked sum replacement for consistency
      totion = 0.0_wp
      DO k = 1, nl
        IF (S%icharge(k) /= 0.0_wp) totion = totion + xwet(k)
      END DO
      totion = totion / avo
      rap3 = 0.0_wp
    END IF

    !-------------------------------------------------------
    ! Step 3: Calculate a and b terms from Koehler equation
    !-------------------------------------------------------

    ! Roelofs, G., Drop size dependent sulphate distribution in a growing cloud, Journal of Atmospheric Chemistry, 1992, 14:109-118
    b = xmw * totion / (1e6_wp * pi43)    ! actually B*rap^3

    ! Original scheme relates to Facchini et al.: Cloud albedo enhancement by
    ! surface-active organic solutes in growing droplets, Nature, 1999.
    !! a=xwet(iorgm)*1e-3/(avo*drvol)
    !! a=4.3337e-9*(72.8-0.0187*pt*log(1+628.14*a))/pt !Facchini
    !! a=4.3337e-9*(72.-0.17*pt*log(1+11.68*a))/pt !ACCENT formulation (measurement campaign)
    !! a = 4.3337e-9*(surf_tens)/pt
    a = facci * S%surf_tens / pt ! Facchini et al. (1999), Pruppacher and Klett 2010 (2nd Ed.)

    !-------------------------------------------------------
    ! Step 4: Calculate rcrit and scrit (if optional argument passed in)
    !-------------------------------------------------------
    !Fastest: based on simplified Kohler equation. Inclusion requires testing to elucidate impact on performance compared to PySDM.
    IF (PRESENT(rcrit)) rcrit = sqrt(3.0_wp * b / a)
    IF (PRESENT(scrit)) scrit = sqrt(4.0_wp * a**3 / (27.0_wp * b))
    ! ^ Give almost identical results to Hanel eq (20). 
    ! Equivalence of the mathmatical notation needs checking.

    !Calculate critical radius (see eqn. 14: Hanel, Beitr. Phys. ATM., 1987)

    solve_rcondense = 0
    IF (solve_rcondense == 1) THEN
      polish = .TRUE.
      coef_r(:) = 0.0_wp
      rr(:)     = CMPLX(0.0_wp,0.0_wp,KIND=wp)

      coef_r(1) = -1.0_wp * (cube_root(rap3))**2
      coef_r(2) = 0.0_wp
      coef_r(3) = -1.00_wp * sqrt(3.0_wp * cube_root(rap3) * (b / rap3) / a)
      coef_r(4) = 1.0_wp / cube_root(rap3)

      DO k = 1, r + 1
        rr(k) = CMPLX(coef_r(k), 0.0_wp, KIND=wp)
      END DO

      !-----------------------------
      ! Do the root finding using solve_cubic_eq
      CALL solve_cubic_eq(roots_r(1), roots_r(2), roots_r(3), rr)
      realroots_r = REAL(roots_r, KIND=wp)

      IF (COUNT(realroots_r > 0.0_wp) > 0) THEN
        rcrit_condense = MINVAL(realroots_r, MASK=realroots_r > 0.0_wp)
      ELSE
        rcrit_condense = 0.0_wp
      END IF

      scrit_condense = -1.0_wp + EXP((a / rcrit_condense) - ((b / rap3) / ((rcrit_condense / cube_root(rap3))**3 - 1.0_wp)))
    ELSE
      rcrit_condense = rcrit
      scrit_condense = scrit
    END IF

    RETURN
  END SUBROUTINE calcab


  !-----------------------------------------------------------------------------
  !> Calculates drop growth rate due to condensation/evaporation.
  !! Note: also calculates kohl_A, and kohl_B.
  !! calculation d(rd)/dtsub according to Hanel, Beitr. Phys. ATM., 1987.
  !! See Hänel, G., The role of aerosol properties during the condensational
  !! stage of cloud: a reinvestigation of numerics and microphysics, Beitr.
  !! *Phys. Atmosph.*, 60, 321-339, 1987.
  IMPURE SUBROUTINE condense(S, B, D, dtsub)
    TYPE(setup), INTENT(IN) :: S            !< setup structure
    TYPE(diagnostics), INTENT(INOUT) :: D   !< diagnostics structure
    TYPE(bubble), INTENT(INOUT) :: B        !< bubble structure
    REAL(wp), INTENT(INOUT) :: dtsub        !< timestep [s]

    REAL(wp) :: ra3                     !< dry aerosol radius cubed [m3]
    REAL(wp) :: zka                     !< heat conductivity [J m-1 s-1 K-1]
    REAL(wp) :: dv                      !< diffusivity in [m2 s-1]
    REAL(wp) :: rdiff                   !< difference in radius cubed [m3]
    REAL(wp) :: fr0                     !< approximation of the equilibrium relative humidity ratio at the particle surface [dimensionless]
    REAL(wp) :: ka                      !< a for kohler curve [m]
    REAL(wp) :: kb                      !< b for kohler curve [m3 mole–1]
    REAL(wp) :: zest                    !< Saturation water vapour pressure over water [Pa]
    REAL(wp) :: rv                      !< Gas constant of water vapour [J g-1 K-1]
    REAL(wp) :: r0                      !< wet aerosol radius [m]
    REAL(wp) :: r02                     !< wet aerosol radius squared [m2]
    REAL(wp) :: r03                     !< wet aerosol radius cubed [m3]
    REAL(wp) :: dff                     !< Difference in supersaturation ratio / dtsub,  [s-1]
    REAL(wp) :: f0                      !< Relative humidity ratio of ambient air [dimensionless]
    REAL(wp) :: t0                      !< Relaxation time of a particle in the case of dr0>0 [s]
    REAL(wp) :: rr2                     !< wet aerosol radius squared [m2]
    REAL(wp) :: fr                      !< Relative humidity ratio at the surface of a particle/droplet [dimensionless]
    REAL(wp) :: d0                      !< Size dependent diffusivity, in [m2 s-1]
    REAL(wp) :: c1                      !< From Hanel, eq9, term1: [m-2 s] (an inverse diffusivity)
    REAL(wp) :: c2                      !< intermediate coefficient, (an inverse diffusivity) [m-2 s]
    REAL(wp) :: c3                      !< From Hanel, eq9, term3: rhow*fr*L/(ka*T), (an inverse diffusivity) [m-2 s]
    REAL(wp) :: c4                      !< From Hanel, eq9, term4: L/(Rv*T), [dimensionless]
    REAL(wp) :: diff_param1             !< Intermediate coefficient, for optimization
    REAL(wp) :: hulp                    !< Intermediate coefficient, for optimization
    REAL(wp) :: dvstar                  !< Intermediate coefficient, for optimization
    REAL(wp) :: dr0                     !< change in relative humidity at the surface of a particle by change in wet radius squared [m-2]
    INTEGER :: it                       !< index through aerosol types `S%nat`
    INTEGER :: i                        !< index through bins `S%na`
    INTEGER :: ihulp=0                  !< flag used to track which regime we are in

    REAL(wp) :: dvhulp                  !< Intermediate coefficient, for optimization
    REAL(wp) :: pressure_over_zest      !< Intermediate coefficient, for optimization
    REAL(wp) :: rhs                     !< Intermediate coefficient, for optimization
    REAL(wp) :: rhs_equilib, rhs_unstable
    REAL(wp) :: c3c4m1                  !< Intermediate coefficient, for optimization

    !---------------
    ! For variable timestepping
    REAL(wp) :: ns(naer)                !< Number concentration of dry particles of each type at standard temperature and pressure
    REAL(wp) :: ns_m3            !< Total number concentration of dry particles at standard temperature and pressure
    REAL(wp) :: ns_tot            !< Total number concentration of dry particles at standard temperature and pressure
    REAL(wp) :: fa_sum_factor     !< Sum of number concentrations of particles of each type, multiplied by some factors for optimization
    REAL(wp) :: dtsub_hold              !< Original sub-time-step before modification [s]
    REAL(wp) :: dtsub_lim               !< [s]
    INTEGER :: niter                    !< number of sub-timesteps to take [dimensionless]
    INTEGER :: iter                     !< index through sub-timesteps `niter`
    REAL(wp) :: dtsub_progress          !< Progress through the original sub-time-step [s]
    INTEGER :: iteration                !< index through sub-timesteps

    !-----------------------------------
    ! Local parameters
    REAL(wp), PARAMETER :: log2 = log(2.0_wp)
    REAL(wp), PARAMETER :: crit_val = 1.0e4_wp              !< Critical value for comparison against dr0, tells us growth regime, [m-2]
    REAL(wp), PARAMETER :: perkg2perg = 1.0e3_wp            !< Conversion factor from per kg to per g, [dimensionless]
    INTEGER, PARAMETER :: maximum_sub_timesteps = 10000     !< Maximum number of sub-timesteps before throwing error
    LOGICAL, PARAMETER :: debug = .FALSE.                   !< debugging flag

    CHARACTER(len=*), PARAMETER :: routine_name = 'condense'

    REAL(wp) :: rcrit_condense
    REAL(wp) :: scrit_condense

    !success=.FALSE. !Assume this fails
    ! copies made in case kohler fails
    ! rd_new(:,:) = rd(:,:) !TODO: consider uncommenting later
    ! xliq_new(:,:,:) = xliq(:,:,:)

    !-----------------------------------
    dtsub_hold = dtsub
    f0 = B%zssat0 + 1.0_wp
    dff = (B%ssat_eff - B%zssat0)/dtsub
    zest = es(B%zt)
    rv = rgas/xmw
    dv = diffusivity(B%zt,B%zp)
    fr = 1.0_wp
    zka = conductivity(B%zt) ! Calculate heat conductivity

    !-----------------------------------
    ! for optimization, these quantities are calculated before loop
    c3 = rhow*fr*elet(B%zt)/(zka*B%zt)
    c4 = 1.0e-3*elet(B%zt)/(rv*B%zt)
    diff_param1 = 1.0e3_wp*rhow*rv*B%zt/zest
    hulp = sqrt( ( (dpi*xmw) / ((rgas*perkg2perg)*B%zt) ) )
    c3c4m1 = c3*(c4-1.0_wp)

    dvhulp = dv*hulp
    
    !Calculate ns (used to identify timestep limits (Hanel, 1987, eq. 17)
    !DGP: Hanel, 1987 states ns is the number concentration of dry particles
    !at standard temp/pressure.
    !Warning: the condensation scheme is extremely sensitive to the calculation of ns.
    !Please refer to the readme documentation for details.

    !Convert from [number g-1 of air]->[number cm-3] using IGL at Std T/P
    ns = 1e-3_wp * sum(B%fa, dim=2) * p0 / T00 / Ra_const ! IGL
    !ns_tot = ns
    ns_tot = sum(ns, dim=1)
    !Convert from [number cm-3]->[number m-3]
    !This conversion is required to get units in secs and match Hanel eq. 17
    !since our diffusivity is in m^2s^-1
    ns_m3 = 1e6_wp * ns_tot
    fa_sum_factor = 16000.0_wp * ns_m3 * (B%zp/zest)

!------------------------------------------------------------------------

    DO i = 1, S%na

      DO it = 1, S%nat

        dtsub_progress = 0.0_wp
        iteration = 0
         !Potential inclusion for GCM optimisation.
         !Do not use unless first validated does not degrade performance of model vs PySDM
         !IF (B%fa(it,i).gt.1e-20) THEN

        DO WHILE (dtsub_progress < dtsub_hold )

          ! size dependent diffusivity, and use accomodation coefficient
          dvstar = dv/(1.0_wp + dvhulp/(S%mass_accom*B%rd(it,i))) ! see eq 13-14 Pruppacher and Klett 2010 (2nd Ed.)
          c2 = diff_param1/dvstar
          ! c1 = c2 + c3*(c4-1.0_wp) ! see equation 9, Hanel, Beitr. Phys. ATM., 1987.
          d0 = 1.0_wp / (c2 + c3c4m1)

          CALL calcab(S, B%zt, ra3, B%rd(it, i), B%xliq(:, it, i), ka, kb, &
                      B%rcrit(it, i), B%scrit(it, i), rcrit_condense, scrit_condense) ! calculate a and b

          ! Push to Kohler a and b arrays.
          D%kohl_A(it,i) = ka
          D%kohl_B(it,i) = kb

          !!!rap(it,i)=cube_root(ra3)
          B%rap(it, i) = max(cube_root(ra3), B%ra(i)) ! do approximation

          ra3 = B%rap(it, i)**3

          r0 = B%rd(it,i)
          r02 = r0**2
          r03 = r0**3

          rdiff = r03-ra3
          fr0 = exp( ka/r0 - kb/rdiff ) ! relative humidity at the particle surface, see: eqn.7: Hanel, Beitr. Phys. ATM., 1987

          dr0 = 0.5_wp*(fr0/r02)*(3.0_wp*kb*r03/rdiff**2 - ka/r0)

         !-------------------------------------------------------------------------------------------
         !Begin the calculation linearized condensation-evaporation calculation steps
         !-------------------------------------------------------------------------------------------

         !Pre-calculation of growth that would occur using the equilibirum equation
         !!! rr2 = r02 + (f0-fr0)/dr0 + dtsub*dff/dr0
          rhs_equilib = r02 + ( f0-fr0 + dtsub*dff) / dr0       ! slightly more efficient version ! see section 4.2 first equation, Han

          t0 = 1.0_wp/(2.0_wp*d0*dr0)

           !Old version that did not take into account Rcrit (top of page 326, Hanel 1987)
           !!!IF (dtsub .ge. 10.0_wp*t0 .and. dr0.gt.0.0_wp) THEN     ! stable growth

           !Consider whether need the condition "r0 .lt. rcrit", i.e. at beginning of time step particle not activated.
           IF (dtsub .ge. 10.0_wp*t0 .and. dr0.gt.0.0_wp .and. &
              !rhs_equilib.lt.B%rcrit(it, i) .and. r0.lt.B%rcrit(it,i) ) THEN     ! stable growth
              rhs_equilib.lt.rcrit_condense .and. r0.lt.rcrit_condense ) THEN     ! stable growth
                   ihulp=2
              !If conditions met, assign to rhs
              rhs = rhs_equilib       ! slightly more efficient version ! see section 4.2 first equation, Han

            ELSEIF (abs(dr0) .lt. crit_val) THEN                  ! around critical radius
            ihulp=1
            !! rr2 = r02 + 2.0_wp*d0*(f0-fr0)*dtsub + d0*dff*dtsub**2
            rhs = r02 + (2.0_wp*d0*(f0-fr0) + d0*dff*dtsub)*dtsub ! slightly more efficient version ! eq 14 Hanel, Beitr. Phys. ATM., 1987

            ELSE                                            ! activated!?

                    ihulp=3

                dtsub_lim = log2 * (1.0_wp/abs(t0) + d0*fa_sum_factor*r0 + 0.1_wp)**(-1)

                 IF (dtsub.gt.dtsub_lim) THEN

                   dtsub = dtsub_lim  ! if current dtsub is too large, reduce it to dtsub_lim for this bin
                   !DGP: accuracy of results highly sensitive to dtsub. See readme doc for more information.
                   !Few sub-integrations required to match PySDM well.
                   !Hanel 1987, eq. 17: "several subsequent integrations".
                   !Higher accuracy if complete all sub-integrations. Below is an approximation and optimisation.
                   !Only use after testing with MCMC, may result in -ve rhs if too small timestep used
                   IF (dtsub<dtsub_hold/10.0) dtsub=dtsub_hold/10.0 ! set minimum timestep
                 END IF

              IF (-dtsub/t0.gt.500.0_wp) THEN
                !WRITE(cmessage,FMT='(a,f26.10)') 'error in kohler : -dtsub/t0>500. -dtsub/t0=', -dtsub/t0
                !CALL error_message(1,module_name,routine_name,cmessage)
                t0 = -dtsub/500.0_wp
              END IF

              rhs = r02 + ( dff*dtsub + (f0-fr0-dff*t0) * (1.0_wp - exp(-dtsub/t0)) ) / dr0 ! equation 12 Hanel, Beitr. Phys. ATM., 1987

              !TODO : Clean up. Can remove if find from MCMC runs stable.
              !This is a potential solution for cases of -ve rhs which may happen if dtsub too large.
              !rhs_unstable = ( dff*dtsub + (f0-fr0-dff*t0) * (1.0_wp - exp(-dtsub/t0)) ) / dr0 ! equation 12 Hanel, Beitr. Phys. ATM., 1987
              !IF (rhs_unstable<0.0) THEN
              !rhs = r02
              !dtsub = dtsub_lim
              !ELSE
              !rhs = r02 + rhs_unstable
              !END IF

          END IF

          ! debug message
          ! IF (debug) WRITE(std_out,FMT='(a,I1)') 'ihulp = ', ihulp

          ! update the time step variables
          dtsub_progress = dtsub_progress + dtsub ! increment dtsub_progress through the global step
          dtsub = dtsub_hold - dtsub_progress     ! update dtsub for the next sub-timestep (update after incrementing dtsub_progress)

          IF (rhs<0.0) THEN
            !WRITE(cmessage,FMT='(a,f26.10)') 'error in kohler : rhs=', rhs
            !CALL error_message(1,module_name,routine_name,cmessage)
          ELSE
            B%rd(it,i)=sqrt(rhs)
          END IF

          iteration = iteration + 1
          !IF (iteration > maximum_sub_timesteps) THEN
          !  WRITE(cmessage,FMT='(a)') 'Error: condense loop did not converge'
          !  CALL error_message(1,module_name,routine_name,cmessage)
          !END IF

        END DO

        dtsub=dtsub_hold ! reset dtsub to dtsub_hold for next bin

          !END IF

      END DO
    END DO

    !-----------------------------------
    ! success=.TRUE.
    ! copy back as condense as succeeded
    ! rd(:,:) = rd_new(:,:)
    ! xliq(:,:,:) = xliq_new(:,:,:)


    RETURN
  END SUBROUTINE condense

  !-----------------------------------------------------------------------------
  !> Calculates Kohler curves prior to main simulation sequence for
  !! determination of Kohler theories with non-analytical expressions for the
  !! critical point. Not suitable for gas-phase dependent particle composition.
  IMPURE SUBROUTINE calculate_kohler_spectrum(S, B, D)
    TYPE(setup), INTENT(IN) :: S
    TYPE(bubble), INTENT(INOUT) :: B
    TYPE(diagnostics), INTENT(INOUT) :: D

    INTEGER  :: ract_i         !< index of the first activated dry aerosol radius size bin
    REAL(wp) :: ract_lower     !< lower bin limit of the first activated size bin [m]
    REAL(wp) :: ract_upper     !< upper bin limit of the first activated size bin [m]
    REAL(wp) :: fa_act         !< CCN number concentration in the first activated size bin [particles g_air-1]
    REAL(wp) :: ract           !< dry aerosol activation radius [m]
    REAL(wp) :: grad           !< gradient for CCN spectrum interpolation
    REAL(wp) :: rap3
    REAL(wp) :: logdelta, logmin, logmax
    INTEGER  :: i, ii, it, n, k

    REAL(wp), PARAMETER :: spec_max=2.0_wp !< maximum supersaturation [%] in specrum

    CHARACTER(len=*), PARAMETER :: routine_name = 'calculate_kohler_spectrum'

    REAL(wp) :: rcrit_condense
    REAL(wp) :: scrit_condense

    !-----------------------------------
    ! STEP 1: Initialise supersaturation spectrum
    D%supersat_spectrum = (/( spec_max*REAL(ii,KIND=wp)/REAL(ss_bins,KIND=wp), ii=1, ss_bins) /)
    !supersaturation range, on high res SS grid, steps of 0.01 from 0.01% to 2% SS)

    !-----------------------------------
    ! STEP 2: Determine critical points from Kohler theory
    DO it = 1, S%nat  !Aerosol type loop
      DO i = 1, S%na  !Aerosol bin loop

        !! Alternative linear spacing (not as good in general)
        !! delta = (100.0_wp*B%ra(i)) / REAL(kohl_wetrad_bins,KIND=wp)
        !! D%wet_radii_spectrum(i,:) = (/( B%ra(i)+(REAL(ii,KIND=wp)-1.0_wp)*delta, ii=1, kohl_wetrad_bins) /)

        ! Logarithmic spacing of D%wet_radii_spectrum (better due to higher resolution at lower parts)
        logmin = log10(B%ra(i))
        logmax = log10(100.0_wp*B%ra(i))
        logdelta = (logmax-logmin) / REAL(kohl_wetrad_bins,KIND=wp)
        D%wet_radii_spectrum(i,:) = (/(  (10.0_wp**(logmin+REAL(ii-1,KIND=wp)*logdelta)) , ii=1, kohl_wetrad_bins )/)  ![m]

        DO k = 1, kohl_wetrad_bins      !Wet particle size loop
          CALL calcab(S, B%zt, rap3, D%wet_radii_spectrum(i,k), B%xliq(:,it,i), D%kohl_a(it,i), D%kohl_b(it,i), &
                      B%rcrit(it,i), B%scrit(it,i), rcrit_condense, scrit_condense)
          D%eq_sat_ratio(it,i,k) = EXP( D%kohl_a(it,i)/D%wet_radii_spectrum(i,k) - D%kohl_b(it,i)/D%wet_radii_spectrum(i,k)**3 ) !!! - B%ra(i)**3
        ENDDO

        ! calculate D%rcrit0 and D%scrit0
        D%rcrit0(it,i)  = D%wet_radii_spectrum(i, MAXLOC(D%eq_sat_ratio(it,i,:), DIM=1))
        D%scrit0(it,i)  = MAXVAL(D%eq_sat_ratio(it,i,:)) - 1.0_wp

        ! now calculate B%rcrit and B%scrit
        CALL calcab(S, B%zt, rap3, 0.0_wp, B%xliq(:,it,i), D%kohl_a(it,i), D%kohl_b(it,i), &
                    B%rcrit(it,i), B%scrit(it,i), rcrit_condense, scrit_condense)

      END DO
    END DO

    !-----------------------------------
    ! STEP 3: Evaluate critical supersaturations against prescribed ambient supersaturation range to determine CCN spectrum.
    ! See Lowe et al., Inverse modelling of Kohler theory - Part 1: A response surface analysis
    ! of CCN spectra with respect to surface-active organic species, Atmos. Chem. Phys., 16. 10941-10963, 2016.
    D%ccn_conc_spectrum = 0.0_wp
    DO n = 1, ss_bins
      DO it = 1, S%nat

        ! Step 3a: find index of first activated bin
        ract_i = 0 ! set to zero to indicate no index found
        DO i = 1, S%na
          IF ( D%supersat_spectrum(n) .gt. 100.0_wp*B%scrit(it,i) ) THEN
            ract_i = i ! index of first activated size bin
            EXIT
          END IF
        END DO

        IF (ract_i.gt.0) THEN
          ! STEP 3b: Find r_act
          ! Determine unique values of ract for each supersaturation bin using linear interpolation
          ! y = y1 + (x - x1) * (y2 -y1)/(x2 - x1)
          grad = (B%ra(ract_i) - B%ra(ract_i-1))/(100.0_wp*B%scrit(it,ract_i) - 100.0_wp*B%scrit(it,ract_i-1)) ! (y2 - y1)/(x2 - x1)
          ract = B%ra(ract_i-1) + ((D%supersat_spectrum(n) - 100.0_wp*B%scrit(it,ract_i-1)) * grad) ! dry activation radius [m]

          ! STEP 3c: Set bin limits
          ract_upper = S%ra_lims(ract_i+1)
          ract_lower = S%ra_lims(ract_i)
          IF (ract.lt.ract_lower) THEN ! little catch if we have selected wrong ract_i index
            ract_i = ract_i-1
            ract_upper = S%ra_lims(ract_i+1)
            ract_lower = S%ra_lims(ract_i)
          END IF

          ! Step 3d: Calculate CCN number concentration within the first activated size bin using fractional interpolation
          fa_act = B%fa(it,ract_i) * (ract_upper-ract)/(ract_upper-ract_lower) ! CCN number conc in first activated bin [number/g of air]

          ! Step 3e: Add to D%ccn_conc_spectrum
          D%ccn_conc_spectrum(n,it) = D%ccn_conc_spectrum(n,it) + fa_act + sum(B%fa(it,ract_i+1:S%na)) ! Add CCN number conc in first activated bin to the CCN spectrum
          D%ccn_conc_spectrum(n,naer_p1) = D%ccn_conc_spectrum(n,naer_p1) + D%ccn_conc_spectrum(n,it)
        END IF

      END DO
    END DO


    !-----------------------------------
    ! STEP 4: Perform conversions
    !Convert from [number g-1 of air]->[number cm-3] in one of two ways:
    !method 1: use the model density to do the conversion
    !method 2: use the model p, T to do the conversion via the ideal gas law
    IF (S%ccn_output_type.eq.1) THEN
      D%ccn_conc_spectrum = 1e-3_wp * D%ccn_conc_spectrum * (1e-3_wp*B%rhoa) ! convert by using model rho
    ELSE IF (S%ccn_output_type.eq.2) THEN
      D%ccn_conc_spectrum = 1e-3_wp * D%ccn_conc_spectrum * B%zp / B%zt / Ra_const ! convert by using ideal gas law
    END IF


    RETURN
  END SUBROUTINE calculate_kohler_spectrum


END MODULE mo_parsec_kohler






