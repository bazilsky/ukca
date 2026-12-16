! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: This module creates the derived types to package
!                              together the various parcel and system properties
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
MODULE mo_parsec_types

  USE mo_parsec_kind,             ONLY: wp
  USE mo_parsec_commons,          ONLY: nmasses, naer, nact_criteria, nl, ss_bins, &
                                        kohl_wetrad_bins, &
                                        naer_p1, naer_p2, naer_p3, &
                                        nmass_species, nmodes_max
  USE mo_parsec_iostreams,        ONLY: std_err, std_out
  USE mo_parsec_misc,             ONLY: error_message, warning_message
  USE mo_parsec_constants,        ONLY: nonsense

  USE errormessagelength_mod, ONLY: errormessagelength
  USE ereport_mod, ONLY: ereport
  USE umPrintMgr, ONLY: umPrint, umMessage

  IMPLICIT NONE

  CHARACTER(LEN=errormessagelength) :: cmessage
  CHARACTER(len=*), PARAMETER, PRIVATE :: module_name = 'mo_parsec_types'
  INTEGER :: icode

  ! REAL(wp), PARAMETER, PUBLIC :: nonsense = -999.999_wp

  LOGICAL, PUBLIC :: doing_um_run = .TRUE.

  LOGICAL :: bool_write = .FALSE.

  TYPE, PUBLIC :: parsec_outputs
    REAL(wp) :: ssmax                             !< Maximum supersaturation ratio [dimensionless]
    REAL(wp) :: altitude_above_cb                 !< Altitude above cloud base [m]
    REAL(wp) :: liquid_water_content              !< Liquid water content [kg_h2o kg_air-1]
    REAL(wp) :: volume_mean_radius(naer+1)        !< Volume mean radius [um], across naer aerosol types (naer+1 is a sum all aerosol types)
    REAL(wp) :: effective_radius(naer+1)          !< Effective radius [um], across naer aerosol types (naer+1 is a sum all aerosol types)
    REAL(wp) :: std_dev_radius(naer+1)            !< Standard deviation of radius [um], across naer aerosol types (naer+1 is a sum all aerosol types)
    REAL(wp) :: mean_radius(naer+1)               !< Mean radius [um], across naer aerosol types (naer+1 is a sum all aerosol types)
    ! REAL(wp) :: nact(naer+1,nactcrit)             !< Number of activated droplets per mode [# m-3], across naer aerosol types and nactcrit activation criteria (naer+1 is a sum all aerosol types)
    REAL(wp) :: nact(naer+1,nact_criteria)             !< Number of activated droplets per mode [# m-3], across naer aerosol types and nactcrit activation criteria (naer+1 is a sum all aerosol types)
    REAL(wp) :: rebinned_droplet_spectra(naer,20) !< Rebinned droplet spectra [particles g_air-1] (should be the same size as fa_rebin)
    REAL(wp) :: minimum_activated_rcrit(naer) !< Minimum critical radius for activation according to N3 and N4 activation criteria [m]
    REAL(wp) :: minimum_activated_scrit(naer) !< Minimum critical supersaturation ratio for activation according to N2 activation criteria [dimensionless]

    REAL(wp) :: scrit_sanity_check(naer) ! Jamie adding check for ARG comparison
    REAL(wp) :: za_diags(naer)
    REAL(wp) :: zb_diags(naer)
  END TYPE parsec_outputs

  !-----------------------------------------------------------------------------
  !> Derived type to hold the input information
  TYPE parsec_inputs

    !-------------------------------------------------------
    ! NAMELIST OPTIONS
    !-------------------------------------------------------
    !-----------------------------------
    ! switches
    INTEGER :: initflag, kprecip, vcycles, envprofile, initwav, initrebin, &
                initaer, ccn_output_type, initchem
    LOGICAL :: iupconst, istoptop, irainfall, iupadiabat, iaerenv, &
                istopheight, iendssmax, ihoutputs, interp, output_logs, &
                doing_um_run

    !-----------------------------------
    ! time variables
    REAL(wp), PUBLIC :: dt, dtsub, time_limit
    !-----------------------------------
    ! aer variables
    INTEGER :: na, na_coa, nat
    REAL(wp) :: mass_accom, surf_tens
    INTEGER :: Aer1_Nlognorm_modes, Aer2_Nlognorm_modes, Aer3_Nlognorm_modes, Aer4_Nlognorm_modes
    REAL(wp) :: Aer1_mode1(3), Aer1_mode2(3), Aer1_mode3(3), Aer1_mode4(3)
    REAL(wp) :: Aer2_mode1(3), Aer2_mode2(3), Aer2_mode3(3), Aer2_mode4(3)
    REAL(wp) :: Aer3_mode1(3), Aer3_mode2(3), Aer3_mode3(3), Aer3_mode4(3)
    REAL(wp) :: Aer4_mode1(3), Aer4_mode2(3), Aer4_mode3(3), Aer4_mode4(3)
    REAL(wp) :: Aer1_massfracs(nmasses), Aer2_massfracs(nmasses), Aer3_massfracs(nmasses), Aer4_massfracs(nmasses)
    REAL(wp) :: conc_nucleation_mode(1)
    REAL(wp) :: conc_aitken_mode(3)
    REAL(wp) :: conc_accumulation_mode(5)
    REAL(wp) :: conc_coarse_mode(5)
    REAL(wp) :: zxtm1_1(nmasses), zxtm1_2(nmasses), zxtm1_3(nmasses), zxtm1_4(nmasses)

    !-----------------------------------
    ! dynamics
    REAL(wp) :: initial_temperature, initial_pressure, updraft, downdraft, &
                initial_relhum, entrainment_param, cloud_depth, &
                initial_height, initial_radius, zstopheight

    !-----------------------------------
    ! developer
    LOGICAL :: variable_timestep
    ! LOGICAL :: netcdf_output
    LOGICAL :: interpolate_activated_fraction
    REAL(wp) :: rmin, rmax

    !-----------------------------------
    ! outputs
    REAL(wp) :: pheightstep
    REAL(wp) :: fixed_level_altitude_outputs(1000)

  END TYPE parsec_inputs

  !-----------------------------------------------------------------------------
  !> Derived type to hold the optical properties
  TYPE opticals
    REAL(wp), PUBLIC, ALLOCATABLE :: wavelengths(:)           !< The wavelengths, read in from file, [m]

    REAL(wp), PUBLIC, ALLOCATABLE :: COD(:,:)                 !< Cloud optical depth with respect to each wavelength in `wavelengths`, DIMENSION(naer+3,nwl), [dimensionless].
                                                              !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols,
                                                              !! naer+2: coalesced drops, naer+3: total across coalesced drops and all other drops.
    REAL(wp), PUBLIC, ALLOCATABLE :: COD_act(:,:,:)           !< Cloud optical depth (activated) with respect to each wavelength in `wavelengths`, DIMENSION(naer+3,nact_criteria,nwl), [dimensionless].
                                                              !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols,
                                                              !! naer+2: coalesced drops, naer+3: total across coalesced drops and all other drops.
                                                              !! Given for each of the activation criteria.
    REAL(wp), PUBLIC, ALLOCATABLE :: COD_int(:,:,:)           !< Cloud optical depth (interstitial) with respect to each wavelength in `wavelengths`, DIMENSION(naer+1,nact_criteria,nwl), [dimensionless]
                                                              !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols,
                                                              !! Given for each of the activation criteria.

    REAL(wp), PUBLIC, ALLOCATABLE :: albedo(:,:)              !< Albedo with respect to each wavelength in `wavelengths`, DIMENSION(naer+3,nwl), [dimensionless].
                                                              !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols,
                                                              !! naer+2: coalesced drops, naer+3: total across coalesced drops and all other drops
    REAL(wp), PUBLIC, ALLOCATABLE :: albedo_act(:,:,:)        !< Albedo (activated drops only) with respect to each wavelength in `wavelengths`, DIMENSION(naer+3,nact_criteria,nwl) [dimensionless].
                                                              !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols,
                                                              !! naer+2: coalesced drops, naer+3: total across coalesced drops and all other drops.
                                                              !! Given for each of the activation criteria.
    REAL(wp), PUBLIC, ALLOCATABLE :: albedo_int(:,:,:)        !< Albedo (interstitial) with respect to each wavelength in `wavelengths` DIMENSION(naer+1,nact_criteria,nwl) [dimensionless]
                                                              !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols,
                                                              !! Given for each of the activation criteria.

    REAL(wp), PUBLIC, ALLOCATABLE :: tau00(:,:)               !< Similar to cloud optical depth, but is more like COD*dz, at previous time=outer step (across activated and interstitial droplets), DIMENSION(naer+3,nwl).
                                                              !! This is an intermediate quantitiy, used to calculate the actual cloud optical depth `COD`.
                                                              !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols,
                                                              !! naer+2: coalesced drops, naer+3: total across coalesced drops and all other drops
    REAL(wp), PUBLIC, ALLOCATABLE :: tau_act00(:,:,:)         !< Similar to cloud optical depth (activated droplets only), but is more like COD*dz [m-1], at previous time=outer step DIMENSION(naer+3,nact_criteria,nwl).
                                                              !! This is an intermediate quantitiy, used to calculate the actual cloud optical depth `COD_act`.
                                                              !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols,
                                                              !! naer+2: coalesced drops, naer+3: total across coalesced drops and all other drops.
                                                              !! Given for each of the activation criteria.
    REAL(wp), PUBLIC, ALLOCATABLE :: tau_int00(:,:,:)         !< Similar to cloud optical depth (interstitial), but is more like COD*dz [m-1]. at time=current. DIMENSION(naer+1,nact_criteria,nwl).
                                                              !! This is an intermediate quantitiy, used to calculate the actual cloud optical depth `COD_int`.
                                                              !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols
                                                              !! Given for each of the activation criteria.

    REAL(wp), PUBLIC, ALLOCATABLE :: tau(:,:)                 !< Similar to cloud optical depth, but is more like COD*dz [m-1], at time=current (across activated and interstitial droplets), DIMENSION(naer+3,nwl).
                                                              !! This is an intermediate quantitiy, used to calculate the actual cloud optical depth `COD`.
                                                              !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols,
                                                              !! naer+2: coalesced drops, naer+3: total across coalesced drops and all other drops.
    REAL(wp), PUBLIC, ALLOCATABLE :: tau_act(:,:,:)           !< Similar to cloud optical depth (activated droplets only), but is more like COD*dz [m-1], at time=current DIMENSION(naer+3,nact_criteria,nwl).
                                                              !! This is an intermediate quantitiy, used to calculate the actual cloud optical depth `COD_act`.
                                                              !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols,
                                                              !! naer+2: coalesced drops, naer+3: total across coalesced drops and all other drops.
                                                              !! Given for each of the activation criteria.
    REAL(wp), PUBLIC, ALLOCATABLE :: tau_int(:,:,:)           !< Similar to cloud optical depth (interstitial), but is more like COD*dz [m-1], at time=current DIMENSION(naer+1,nact_criteria,nwl).
                                                              !! This is an intermediate quantitiy, used to calculate the actual cloud optical depth `COD_int`.
                                                              !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols
                                                              !! Given for each of the activation criteria.

    REAL(wp), PUBLIC, DIMENSION(naer_p3) :: aexp              !< Extinction coefficient (or attenuation coefficient), [dimensionless].
                                                              !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols,
                                                              !! naer+2: coalesced drops, naer+3: total across coalesced drops and all other drops.
    REAL(wp), PUBLIC, DIMENSION(naer_p3,nact_criteria) :: aexp_act  !< Extinction coefficient (or attenuation coefficient), (activated drops only) [dimensionless].
                                                              !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols,
                                                              !! naer+2: coalesced drops, naer+3: total across coalesced drops and all other drops.
                                                              !! Given for each of the activation criteria.

    REAL(wp), PUBLIC, DIMENSION(naer_p1,nact_criteria) :: aexp_int  !< Extinction coefficient (or attenuation coefficient), (interstitial only) [dimensionless].
                                                              !! 1->4: coefficient per each aerosol type, naer+1: total across aerosols
                                                              !! Given for each of the activation criteria.

  END TYPE opticals

  !-----------------------------------------------------------------------------
  !> Derived type to hold the diagnostics
  TYPE diagnostics
    !-----------------------------------
    ! chemicals
    REAL(wp) :: suspended_aqueous_conc(naer_p3,nl) !< suspended chemicals in liquid [molecules g_air-1]
    !-----------------------------------
    ! Declarations for the aerosols info output
    REAL(wp) :: ra_act(naer, nact_criteria)       !< Critical activation dry radius [nm]: 1-naer: per each aerosol type.
                                                  !! And for each activation criteria.

    REAL(wp) :: frac_act(naer_p3, nact_criteria)  !< fraction of aerosol partices which activate [dimensionless], calculated from model simulation start.
                                                  !! And for each activation criteria.

    REAL(wp) :: fa_sum(naer_p3)                   !< Cloud drop concentration [# cm-3]:
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
    REAL(wp) :: fa_act(naer_p3, nact_criteria)    !< Cloud drop concentration [# cm-3] (activated):
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
                                                  !! And for each activation criteria.
    REAL(wp) :: fa_int(naer_p1, nact_criteria)    !< Drop concentration [# cm-3] interstitial:
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types
                                                  !! And for each activation criteria.

    REAL(wp) :: va(naer_p3)                       !< Liquid water content [m3_h2o m-3_air]:
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
    REAL(wp) :: va_act(naer_p3, nact_criteria)    !< Liquid water content [m3_h2o m-3_air] (activated):
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
                                                  !! And for each activation criteria.
    REAL(wp) :: va_int(naer_p1, nact_criteria)    !< Liquid water content [m3_h2o m-3_air] interstitial:
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types
                                                  !! And for each activation criteria.

    REAL(wp) :: saer_act(naer_p3, nact_criteria)  !< Aerosol sulphate [molecules g-1] (activated):
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
                                                  !! And for each activation criteria.
    REAL(wp) :: saer_int(naer_p1, nact_criteria)  !< Aerosol sulphate [molecules g-1] (interstitial):
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types
                                                  !! And for each activation criteria.

    REAL(wp) :: sper_act(naer_p3, nact_criteria)  !< Sulphate from H2O2 [molecules g-1] (activated):
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
                                                  !! And for each activation criteria.
    REAL(wp) :: sper_int(naer_p1, nact_criteria)  !< Sulphate from H2O2 [molecules g-1] (interstitial):
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types
                                                  !! And for each activation criteria.

    REAL(wp) :: so3_act(naer_p3, nact_criteria)   !< Sulphate from O3 [molecules g-1] (activated):
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
                                                  !! And for each activation criteria.
    REAL(wp) :: so3_int(naer_p1, nact_criteria)   !< Sulphate from O3 [molecules g-1] (interstitial):
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types
                                                  !! And for each activation criteria.

    REAL(wp) :: ph_act(naer_p3, nact_criteria)    !< Cloud water pH (activated) [mol dm-3]:
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
                                                  !! And for each activation criteria.
    REAL(wp) :: ph_int(naer_p1, nact_criteria)    !< Cloud water pH (interstitial) mol dm-3:
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types
                                                  !! And for each activation criteria.
    !-----------------------------------
    ! Variables related to the radii
    REAL(wp) :: rvmean(naer_p3)                   !< Volume average droplet radius [um]:
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
    REAL(wp) :: rvmean_act(naer_p3,nact_criteria) !< Volume average droplet radius [um] (activated):
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
                                                  !! And for each activation criteria.
    REAL(wp) :: rvmean_int(naer_p1,nact_criteria) !< Volume average droplet radius [um] (interstitial):
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types
                                                  !! And for each activation criteria.
    REAL(wp) :: rmean(naer_p3)                    !< Average droplet radius [um].
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
    REAL(wp) :: rmean_act(naer_p3, nact_criteria) !< Average droplet radius [um] (activated).
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
                                                  !! For each activation criteria.
    REAL(wp) :: rmean_int(naer_p1, nact_criteria) !< Average droplet radius [um] (interstitial), for each activation criteria.
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types.
                                                  !! For each activation criteria.
    REAL(wp) :: rvariance(naer_p3)                !< Variance of droplet spectra radii [um2].
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
    REAL(wp) :: rvariance_act(naer_p3, nact_criteria)  !< Droplet variance [um2] (activated), for each activation criteria.
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
                                                  !! For each activation criteria.
    REAL(wp) :: rvariance_int(naer_p1, nact_criteria)  !< Droplet variance [um2] (interstitial), for each activation criteria.
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! For each activation criteria.
    REAL(wp) :: rstdev(naer_p3)                   !< Standard deviation of droplet spectra radii [um].
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
    REAL(wp) :: rstdev_act(naer_p3, nact_criteria)!< Standard deviation of droplet spectra radii [um] (activated).
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
                                                  !! For each activation criteria.
    REAL(wp) :: rstdev_int(naer_p1, nact_criteria)!< Standard deviation of droplet spectra radii [um] (interstitial).
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! For each activation criteria.
    REAL(wp) :: rdisp(naer_p3)                    !< Coefficient of variation (ratio of standard deviation to mean, = stdev/rmean)[ ].
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
    REAL(wp) :: rdisp_act(naer_p3, nact_criteria) !< Coefficient of variation (ratio of standard deviation to mean, = stdev_act/rmean_act) [ ] (activated).
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
                                                  !! For each activation criteria.
    REAL(wp) :: rdisp_int(naer_p1, nact_criteria) !< Coefficient of variation (ratio of standard deviation to mean, = stdev_int/rmean_int) [ ] (interstitial).
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! For each activation criteria.

    REAL(wp) :: reff(naer_p3)                      !< Cloud droplet effective radius of droplets, rvmean/rmean [um].
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
    REAL(wp) :: reff_act(naer_p3, nact_criteria)  !< Cloud droplet effective radius of droplets, rvmean_act/rmean_act [um] (activated).
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types,
                                                  !! naer+2: across all coalesced, naer+3: total in coa & all aerosol types.
                                                  !! For each activation criteria.
    REAL(wp) :: reff_int(naer_p1, nact_criteria)  !< Cloud droplet effective radius of droplets, rvmean_int/rmean_int [um] (interstitial).
                                                  !! 1-naer: per each aerosol type, naer+1: total across all aerosol types.
                                                  !! For each activation criteria.
    !-----------------------------------
    ! Cloud charge
    REAL(wp) :: totalcharge(2)          !< net charge, (total number of charges).
                                        !! Output with two different unit types: totalcharge(1)=[# g_air-1], totalcharge(2)=[# mol m-3]
    !-----------------------------------
    ! cloud run characteristics
    REAL(wp), PUBLIC :: cloud_base = nonsense               !< Cloud base [m]
    REAL(wp), PUBLIC :: cloud_top = 9.99e32_wp              !< Cloud top [m]. Value is overwritten with something sensible when bottom of cloud is found)      !<
    !-----------------------------------
    ! time
    CHARACTER(6), PUBLIC  :: time                           !< simulation start time
    CHARACTER(8), PUBLIC  :: date                           !< simulation start date
    CHARACTER(15), PUBLIC :: datetime                       !< concatenated start datetime
    !-----------------------------------
    ! kohler
    REAL(wp), PUBLIC :: supersat_spectrum(ss_bins)          !< Supersaturation spectrum [%]
    REAL(wp), PUBLIC :: ccn_conc_spectrum(ss_bins,naer_p1)  !< CCN concentration spectrum [Number cm-3]
    !-----------------------------------
    ! initial aerosol
    REAL(wp), PUBLIC :: fa_t0(naer_p3)                      !< initial aerosol number concentration sum for each bin and type at time=0 [particles g_air-1]
    REAL(wp), PUBLIC :: so4a_t0(naer_p1)                    !< aerosol sulphate concentration at time=0 [molecules g_air-1]
    !-----------------------------------
    ! Variables for rebinning
    REAL(wp), ALLOCATABLE :: fa_rebin(:,:)                  !< the rebinned `fa`. [particles g_air-1]
    REAL(wp), ALLOCATABLE :: rr(:)                          !< A copy of `rebin_midpoints`, [m]
    REAL(wp), ALLOCATABLE :: rr3(:)                         !< `rebin_midpoints` cubed [m3]
    REAL(wp), ALLOCATABLE :: rrc(:)                         !< A copy of `rebin_midpoints`, [m]
    REAL(wp), ALLOCATABLE :: rr3c(:)                        !< `rebin_midpoints` cubed [m3]
    REAL(wp), ALLOCATABLE :: ffr(:)                         !< The rebinned aerosol number concentration for each bin and type [particles g_air-1] (rebinned `fa`)
    REAL(wp), ALLOCATABLE :: ffrc(:)                        !< The rebinned number concentration of precipitation sized drops [particles g_air-1] (rebinned `fa_coa`)
    !-----------------------------------
    REAL(wp), ALLOCATABLE, PUBLIC :: wet_radii_spectrum(:,:)!< Wet radii spectrum. !dimensions(S%na,kohl_wetrad_bins) [m]
    REAL(wp), ALLOCATABLE, PUBLIC :: kohl_A(:,:)            !< Kohler a term. !dimensions(naer,S%na) [m]
    REAL(wp), ALLOCATABLE, PUBLIC :: kohl_B(:,:)            !< Kohler b term. !dimensions(naer,S%na) [m3 mol–1]
    REAL(wp), ALLOCATABLE, PUBLIC :: scrit0(:,:)            !< The critical supersaturation ratio [dimensionless] corresponding to eq_sat_ratio via numerical interpolation.
                                                            !! Will produce a result which differs slightly from `scrit`.
    REAL(wp), ALLOCATABLE, PUBLIC :: rcrit0(:,:)            !< The critical radius [m] corresponding to eq_sat_ratio via numerical interpolation.
                                                            !! Will produce a result which differs slightly from `rcrit`.
    REAL(wp), ALLOCATABLE, PUBLIC :: scrit00(:,:)           !< The equilibrium scrit found during solve in init_wetrad
    REAL(wp), ALLOCATABLE, PUBLIC :: rcrit00(:,:)           !< The equilibrium rcrit found during solve in init_wetrad
    REAL(wp), ALLOCATABLE, PUBLIC :: eq_sat_ratio(:,:,:)    !< Equilibrium saturation ratio, !dimensions(naer,S%na, kohl_wetrad_bins) [dimensionless]
    REAL(wp), ALLOCATABLE, DIMENSION(:,:) :: dlogDr         !< Difference in log10(radius)
    REAL(wp), ALLOCATABLE, DIMENSION(:,:) :: dNdlogDr       !< [particles cm-3]
    REAL(wp), ALLOCATABLE, DIMENSION(:,:) :: dlogDp         !< Difference in log10(diameter)
    REAL(wp), ALLOCATABLE, DIMENSION(:,:) :: dNdlogDp       !< [particles cm-3]
    !-----------------------------------
    REAL(wp), ALLOCATABLE, DIMENSION(:,:,:) :: fraction_activated !< Fraction of aerosol particles activated [dimensionless] !dimensions(naer, S%na, nact_criteria), lines up with `fa`
    !-----------------------------------
    REAL(wp) :: zeta                                        !< Quantity from eq.22 from ARG 1998, doi: 10.1029/97JD03735
    REAL(wp) :: eta(naer,nmodes_max)                        !< Quantity from eq.23 from ARG 1998, doi: 10.1029/97JD03735
    REAL(wp) :: zeta_over_eta(naer,nmodes_max)              !< See zeta, and eta.
    !-----------------------------------
    REAL(wp) :: N2_rcrit(naer,nmodes_max)                    !< Critical radius [m] for each aerosol type and mode.
    REAL(wp) :: zsm(naer,nmodes_max)    !< N2: critical supersaturation for activating particles with the mode No. median radius following ARG 2000

    REAL(wp) :: za_diags(naer,nmodes_max)
    REAL(wp) :: zb_diags(naer,nmodes_max)
    REAL(wp) :: N1_modal(naer,nmodes_max)          ! Added for N1 modal activation scheme, i.e., ARG scheme.
    
  END TYPE diagnostics

  !-----------------------------------------------------------------------------
  !> Derived type to hold the bubble properties
  TYPE bubble
    REAL(wp), PUBLIC :: zp                      !< Pressure [Pa]
    REAL(wp), PUBLIC :: zt                      !< Temperature [K]
    REAL(wp), PUBLIC :: zlwc                    !< Liquid water content, mass of water per mass of air, [kg_h2o kg_air-1]
    REAL(wp), PUBLIC :: zlwc0                   !< Previous liquid water content (updated each inner step), mass of water per mass of air, [kg_h2o kg_air-1]
    REAL(wp), PUBLIC :: zlwc00                  !< Previous liquid water content (updated each outer step), mass of water per mass of air, [kg_h2o kg_air-1]
    REAL(wp), PUBLIC :: zh                      !< Parcel altitude [m]
    REAL(wp), PUBLIC :: zh0                     !< Parcel altitude at previous inner step [m]
    REAL(wp), PUBLIC :: zh00                    !< Parcel altitude at previous outer step [m]
    REAL(wp), PUBLIC :: zu                      !< Updraft velocity [m s-1]
    REAL(wp), PUBLIC :: zrad                    !< Parcel radius [m]
    REAL(wp), PUBLIC :: zssat                   !< Supersaturation ratio [dimensionless]
        REAL(wp), PUBLIC :: zssat0                  !< Supersaturation ratio at previous inner-time-step (dtsub step) [dimensionless]
    REAL(wp), PUBLIC :: ssat_fact               !< Supersaturation factor [dimensionless]
    REAL(wp), PUBLIC :: ssat_dyn                !< Dynamic supersaturation ratio [dimensionless]
    REAL(wp), PUBLIC :: ssat_eff                !< Effective supersaturation ratio [dimensionless]
    REAL(wp), PUBLIC :: zq                      !< Vapour mixing ratio [kg_h2o kg_air-1]
    REAL(wp), PUBLIC :: ztenv                   !< Environmental temperature [K]
    REAL(wp), PUBLIC :: tlapse                  !< Temperature lapse rate (dt/dz) [K m-1]
    REAL(wp), PUBLIC :: relhum                  !< Relative humidity [%]
    REAL(wp), PUBLIC :: rhoa                    !< Air density [g m-3]
    REAL(wp), PUBLIC :: zdilut                  !< Parcel dilution factor due to entrainment of clean air [dimensionless]
    REAL(wp), PUBLIC :: smax                    !< maximum saturation ratio [dimensionless]
    REAL(wp), PUBLIC :: zcondens                !< condensed liquid water [g kg-1]
    REAL(wp), PUBLIC :: lwp = 0.0_wp            !< liquid water path [g m-2]
    REAL(wp), PUBLIC :: ztime = 0.0_wp          !< current model time [s]
    REAL(wp), PUBLIC :: zlwc_cl(naer) = 0.0_wp  !< Liquid water content in cloud, for each aerosol type, mass of water per mass of air, [kg_h2o kg_air-1]
    REAL(wp), PUBLIC :: zlwc_coa = 0.0_wp       !< Liquid water content in precipitation, mass of water per mass of air, [kg_h2o kg_air-1]
    REAL(wp), PUBLIC :: zrainpar(5) = 0.0_wp    !< Holds the variables: [zrain, zrainrad, zcumrain, zrainconc, zrainph],
                                                !! dimensions=[[mm h-1], [m], [mm], [particles g_air-1 s-1], [mol dm-3] ].
                                                !! prain -> Total rainfall [mm h-1].
                                                !! prainrad -> Average raindrop size [m].
                                                !! pcumrain -> Accumulated rainfall [mm].
                                                !! prainconc -> Number of raindrops [particles g_air-1 s-1].
                                                !! prainph -> Rain pH [mol g-1].
    !-----------------------------------
    ! Aerosol variables
    REAL(wp), ALLOCATABLE, PUBLIC :: ra(:)                  !< ra(na): dry aerosol radius for each bin [m]
    REAL(wp), ALLOCATABLE, PUBLIC :: fa(:,:)                !< fa(naer,na): aerosol number concentration for each bin and type [particles g_air-1]
    REAL(wp), ALLOCATABLE, PUBLIC :: rd(:,:)                !< rd(naer,na): wet aerosol radius for each bin and type [m]
    REAL(wp), ALLOCATABLE, PUBLIC :: fa_coa(:)              !< fa_coa(na_coa): number concentration of precipitation sized drops [particles g_air-1]
    REAL(wp), ALLOCATABLE, PUBLIC :: rd_coa(:)              !< rd_coa(na_coa): wet radius of precipitation sized drops [m]
    REAL(wp), ALLOCATABLE, PUBLIC :: xliq(:,:,:)            !< xliq(nl,naer,na): concentrations in liquid phase [molecules particle-1]
    REAL(wp), ALLOCATABLE, PUBLIC :: xliq_coa(:,:)          !< xliq_coa(nl,na_coa): concentrations in liquid phase in precipitation sized drops [molecules particle-1]
    REAL(wp), ALLOCATABLE, PUBLIC :: vter_cl(:,:)           !< Terminal fall velocity of cloud water drops [m s-1]
    REAL(wp), ALLOCATABLE, PUBLIC :: vter_coa(:)            !< Terminal fall velocity of precipitation drops [m s-1]
    REAL(wp), ALLOCATABLE, PUBLIC :: rap(:,:)               !< Approximated dry radius of processed aerosol, dimensions(naer,S%na) [m].
                                                            !! rap is an approximation of the current particle dry radius based on
                                                            !! the initial aerosol material to which sulphate is added during the
                                                            !! cloud stage. rap is equal to ra when no gas-liquid transfer of
                                                            !! chemical species occurs. This is a left over feature when gas-liquid
                                                            !! transfers took place. In this version, rap=ra.
    REAL(wp), ALLOCATABLE, PUBLIC :: scrit(:,:)             !< Critical supersaturation ratio [dimensionless]. Calculated using Pruppacher and Klett 2010 (2nd Ed.)
    REAL(wp), ALLOCATABLE, PUBLIC :: rcrit(:,:)             !< Critical radius [m]. Calculated using Pruppacher and Klett 2010 (2nd Ed.)
  END TYPE bubble

  !-----------------------------------------------------------------------------
  !> Derived type to hold the setup information
  TYPE setup
    !-----------------------------------
    ! Declare wavelengths
    INTEGER, PUBLIC :: nwl                                  !< Number of wavelengths read-in from file
    !-----------------------------------
    INTEGER, PUBLIC :: nmode(naer)                          !< Number of modes per aerosol type [dimensionless]
    REAL(wp), PUBLIC :: rmean(naer,nmodes_max)              !< Radius mean per aerosol type [um]
    REAL(wp), PUBLIC :: fn(naer,nmodes_max)                 !< Number concentrations per aerosol type [m-3]
    REAL(wp), PUBLIC :: sig(naer,nmodes_max)                !< Sigma (GSD) per aerosol type [nm]
    REAL(wp), PUBLIC :: fv_aer(naer,nmass_species)          !< Species volume fractions per aerosol type [dimensionless]
    REAL(wp), PUBLIC :: fm_aer(naer,nmass_species)          !< Species mass fractions per aerosol type [dimensionless]
    
    REAL(wp), PUBLIC :: zxtm1(naer,nmass_species)
    !-----------------------------------
    INTEGER, PUBLIC :: icharge(nl)                          !< Ion charge [dimensionless]
    CHARACTER(LEN=10), PUBLIC :: specl(nl)                  !< Liquid species names
    !-----------------------------------
    REAL(wp), ALLOCATABLE, PUBLIC :: rebin_midpoints(:)     !< rebin midpoint data [m]
    REAL(wp), ALLOCATABLE, PUBLIC :: rebin_sizelims(:,:)    !< rebin size limits data [m]
    INTEGER, PUBLIC :: nbin                                 !< number of bins (length of input file defining rebin limits) [dimensionless]
    INTEGER, PUBLIC :: iccfac                               !< number of bins [dimensionless]
    INTEGER, PUBLIC :: nbinc                                !< number of bins, =nbin/iccfac [dimensionless]
    !-----------------------------------
    ! things for entrainment
    REAL(wp), ALLOCATABLE, PUBLIC :: fa_env(:,:)            !< fa_env(naer,na): aerosol number concentration for each bin and type in environment [particles g_air-1]
    REAL(wp), ALLOCATABLE, PUBLIC :: xliq_env(:,:,:)        !< xliq_env(nl,naer,na): concentrations in liquid phase in environment [molecules particle-1]
    !-----------------------------------
    REAL(wp), PUBLIC :: dda                                 !< Dry diameter difference between bins [m]
    REAL(wp), PUBLIC :: dda_coa                             !< Dry diamter difference of precipitation drop bins [m]
    REAL(wp), PUBLIC :: dra                                 !< Dry radius difference between bins [m]
    REAL(wp), PUBLIC :: dra_coa                             !< Dry radius difference of precipitation drop bins [m]
    !-----------------------------------
    REAL(wp), PUBLIC, ALLOCATABLE :: ra_lims(:)             !< ra_lims(na+1): dry aerosol radius limits for each bin [m]
    !-----------------------------------
    ! Things for outputting at nearest-neighbour height levels
    REAL(wp), ALLOCATABLE, PUBLIC :: profileout(:)          !< output profile [m]
    REAL(wp), ALLOCATABLE, PUBLIC :: profileout_ssmax(:)    !< a copy of output profile, but it ends when ssmax is reached [m]
    INTEGER, PUBLIC :: znout                                !< number of profile heights [dimensionless]
    !-----------------------------------
    ! things for outputting at neatest=neighbour user-specified levels
    REAL(wp), ALLOCATABLE, PUBLIC :: zhout(:)               !< user output heights profile, generated using `fixed_level_alt.dat`. [m]
    REAL(wp), ALLOCATABLE, PUBLIC :: zhout_down(:)          !< special version for use with vcycles, the down profile. User output heights profile, generated using `fixed_level_alt.dat`. [m]
    REAL(wp), ALLOCATABLE, PUBLIC :: zhout_ssmax(:)         !< a copy of user output heights profiles, but it ends when ssmax is reached [m]
    INTEGER, PUBLIC :: nhout                                !< number of user-specified levels [dimensionless]
    !-----------------------------------
    ! things related to read-in of environmental temperature
    INTEGER, PUBLIC :: nlenv                                !< number of temperature levels read in [dimensionless]
    REAL(wp), ALLOCATABLE, PUBLIC :: zenv(:)                !< z height matching to temperature `tenv` [m]
    REAL(wp), ALLOCATABLE, PUBLIC :: zlapse(:)              !< z height matching to temperature lapse rate `tlapse` [m]
    REAL(wp), ALLOCATABLE, PUBLIC :: tenv(:)                !< temperature matching to z height `zenv` [K]
    REAL(wp), ALLOCATABLE, PUBLIC :: tlapse(:)              !< temperature lapse rate matching to z height `zlapse` [K m-1]

    !---------------------------------------------------------------------------
    ! These are set by the namelists
    !---------------------------------------------------------------------------
    INTEGER, PUBLIC ::  na                                  !< Number of bins per aerosol type
    INTEGER, PUBLIC ::  na_coa                              !< Number of bins in precipitation distribution
    INTEGER, PUBLIC ::  nat                                 !< Different aerosol compositions (types)
    !-----------------------------------
    REAL(wp), PUBLIC :: surf_tens                           !< surface tension [mN/m] [milli Newtons per m]
    REAL(wp), PUBLIC :: mass_accom                          !< mass accommodation coefficient [dimensionless]
    !-----------------------------------
    !Variables associated with aerosol type 1
    INTEGER, PUBLIC :: Aer1_Nlognorm_modes                  !< Number of lognormal modes associated with aerosol type 1
    REAL(wp), PUBLIC :: Aer1_mode1(3)                       !< N1,R1,GSD1 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer1_mode2(3)                       !< N2,R2,GSD2 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer1_mode3(3)                       !< N3,R3,GSD3 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer1_mode4(3)                       !< N4,R4,GSD4 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer1_massfracs(nmasses)             !< [H2SO4, NH4HSO4, NH42SO4, organic_carbon, black_carbon, dust, sea_salt], [dimensionless]
    
    REAL(wp), PUBLIC :: zxtm1_1(nmasses)
    !Variables associated with aerosol type 2
    INTEGER, PUBLIC :: Aer2_Nlognorm_modes                  !< Number of lognormal modes associated with aerosol type 2
    REAL(wp), PUBLIC :: Aer2_mode1(3)                       !< N1,R1,GSD1 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer2_mode2(3)                       !< N2,R2,GSD2 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer2_mode3(3)                       !< N3,R3,GSD3 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer2_mode4(3)                       !< N4,R4,GSD4 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer2_massfracs(nmasses)             !< [H2SO4, NH4HSO4, NH42SO4, organic_carbon, black_carbon, dust, sea_salt], [dimensionless]
    
    REAL(wp), PUBLIC :: zxtm1_2(nmasses)
    !Variables associated with aerosol type 3
    INTEGER, PUBLIC :: Aer3_Nlognorm_modes                  !< Number of lognormal modes associated with aerosol type 3
    REAL(wp), PUBLIC :: Aer3_mode1(3)                       !< N1,R1,GSD1 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer3_mode2(3)                       !< N2,R2,GSD2 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer3_mode3(3)                       !< N3,R3,GSD3 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer3_mode4(3)                       !< N4,R4,GSD4 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer3_massfracs(nmasses)             !< [H2SO4, NH4HSO4, NH42SO4, organic_carbon, black_carbon, dust, sea_salt], [dimensionless]
    
    REAL(wp), PUBLIC :: zxtm1_3(nmasses)
    !Variables associated with aerosol type 4
    INTEGER, PUBLIC :: Aer4_Nlognorm_modes                  !< Number of lognormal modes associated with aerosol type 4
    REAL(wp), PUBLIC :: Aer4_mode1(3)                       !< N1,R1,GSD1 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer4_mode2(3)                       !< N2,R2,GSD2 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer4_mode3(3)                       !< N3,R3,GSD3 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer4_mode4(3)                       !< N4,R4,GSD4 :: N: number conc [m-3] || R: mean radius (um) || GSD: standard deviation [nm]
    REAL(wp), PUBLIC :: Aer4_massfracs(nmasses)             !< [H2SO4, NH4HSO4, NH42SO4, organic_carbon, black_carbon, dust, sea_salt], [dimensionless]
    
    REAL(wp), PUBLIC :: zxtm1_4(nmasses)
    ! Used for init_aer_m7
    REAL(wp), PUBLIC :: conc_nucleation_mode(1)             !< conc_nucleation_mode: Sulfate (iso4ns) [molec/g]
    REAL(wp), PUBLIC :: conc_aitken_mode(3)                 !< conc_aitken_mode: Sulfate (iso4ks) [molec/g]; Black carbon (ibcks) [ug/g]; Organic carbon (iocks) [ug/g]
    REAL(wp), PUBLIC :: conc_accumulation_mode(5)           !< conc_accumulation_mode: Sulfate (iso4as) [molec/g]; Black carbon (ibcas) [ug/g]; Organic carbon (iocas) [ug/g]; Sea salt (issas) [ug/g]; Dust (iduas) [ug/g]
    REAL(wp), PUBLIC :: conc_coarse_mode(5)                 !< conc_coarse_mode: Sulfate (iso4cs) [molec/g]; Black carbon (ibccs) [ug/g]; Organic carbon (ioccs) [ug/g]; Sea salt (isscs) [ug/g]; Dust (iducs) [ug/g]
    !-----------------------------------
    ! Initial parcel characteristics
    REAL(wp), PUBLIC :: entrainment_param                   !< Entrainment parameter [dimensionless]
    REAL(wp), PUBLIC :: updraft                             !< Initial updraft [m s-1],
    REAL(wp), PUBLIC :: downdraft                           !< Downdraft after cloud top is reached [m s-1], (this number should be positive)
    REAL(wp), PUBLIC :: initial_temperature                 !< Initial temperature [K]
    REAL(wp), PUBLIC :: initial_pressure                    !< Initial pressure [Pa]
    REAL(wp), PUBLIC :: initial_relhum                      !< Initial relative humidity [%]
    REAL(wp), PUBLIC :: initial_radius                      !< Initial radius [m]
    REAL(wp), PUBLIC :: initial_height                      !< Initial height [m]
    !-----------------------------------
    REAL(wp), PUBLIC :: rmin                                !< Lower boundary of dry aerosol sizes [um]
    REAL(wp), PUBLIC :: rmax                                !< Upper boundary of dry aerosol sizes [um]
    REAL(wp), PUBLIC :: pheightstep                         !< profile height step [m]
    REAL(wp), PUBLIC :: cloud_depth                         !< Cloud depth [m]]
    !-----------------------------------
    ! INTEGER SWITCHES
    INTEGER, PUBLIC :: initflag         !< 1/2/3/4/5 : Sets which aerosol input is desired (2-5 are pre-defined aerosol cases)
                                        !!             1 = Will use parameters set in namelist_UserVars.in
                                        !!             2 = Pre-defined marine average parameters from DP2012, DP2011 (all other switches in this namelist will be overrided)
                                        !!             3 = Pre-defined marine arctic parameters from DP2012, DP2011 (all other switches in this namelist will be overrided)
                                        !!             4 = Pre-defined clean continental parameters from DP2012, DP2011 (all other switches in this namelist will be overrided)
                                        !!             5 = Pre-defined polluted parameters from DP2012, DP2011 (all other switches in this namelist will be overrided)
                                        !!             See documentation for full defails of the pre-defined cases and full references.
    INTEGER, PUBLIC :: kprecip          !< 0/1/2/... : Number of sub time-steps for precipitation formation through coalescence.
    INTEGER, PUBLIC :: vcycles          !< 0/1/2/... : Specify number of vertical up/down cycles through cloud.
    INTEGER, PUBLIC :: envprofile       !< 1/2/3 : Used to switch between environmental temperature profiles.
                                        !!         1 = User-defined profile
                                        !!         2 = Pre-defined summer profile
                                        !!         3 = Pre-defined winter profile
                                        !!         For full defails on these temperature profiles, see documentation.
                                        !!         NOTE: only has an effect when iupadiabat=FALSE.
    INTEGER, PUBLIC :: initwav          !< 1/2/3 : Which wavelength file to use for calculation of optical properties.
                                        !!         1 = user specified
                                        !!         2 = Pre-defined, using king air campaign instrumentation
                                        !!         3 = Pre-defined, using ukesm1 campaign instrumentation
                                        !!         4 = Pre-defined, using activate campaign instrumentation
                                        !!         For full defails on these wavelengths, see documentation.
    INTEGER, PUBLIC :: initrebin        !< 1/2/3 : Specify which limits to use in the rebinning of the droplet spectra.
                                        !!         1 = User specified
                                        !!         2 = Pre-defined, using maseii campaign instrumentation
                                        !!         3 = Pre-defined, using activate campaign instrumentation
                                        !!         For full defails on these rebin limits, see documentation.
    INTEGER, PUBLIC :: initaer          !< 1/2 : Sets which aerosol initialisation to use.
                                        !!       1 = default
                                        !!       2 = m7par.
    INTEGER, PUBLIC :: ccn_output_type  !< 1/2 : `ccn_conc_spectrum` will be converted from [number/g of air]->[Number/cm3] using either:
                                        !!       1 = rho (as calculated within the model);
                                        !!       2 = p/(RT) (following the ideal gas law).
    INTEGER, PUBLIC :: initchem         !< 0/1 : 0 = Default chemistry constants
                                        !!       1 = ukca chemistry constants
    !-----------------------------------
    ! LOGICAL SWITCHES
    LOGICAL, PUBLIC :: doing_um_run     !< T/F : T = Running within a UM, F = Not running within a UM. (default=false)
                                        !! When running within a UM, this turns off display output and some of the diagnostic calculations are not performed.
                                        !! For example in-cloud pH is not calculate for UM runs.
    LOGICAL, PUBLIC :: iupconst         !< T/F : Defines the updraft/downdraft behaviour.
                                        !!       T = Constant updraft/downdraft velocity defined by user-input
                                        !!       F = Buoyancy explicitly calculated by the model, and used to set the vertical velocity
    LOGICAL, PUBLIC :: istoptop         !< T/F : T = When parcel reaches neutral buoyancy and begins to fall, stop the vertical ascent/descent.
                                        !!       NOTE: may only be used with iupconst=FALSE.
    LOGICAL, PUBLIC :: irainfall        !< T/F : T = Perform gravitational settling of precipitation sized drops
    LOGICAL, PUBLIC :: iupadiabat       !< T/F : Specify ascent/descent dynamics type.
                                        !!       T = Adiabatic
                                        !!       F = Pseudo-adiabatic
    LOGICAL, PUBLIC :: iaerenv          !< T/F : Entraining switch.
                                        !!       T = Entraining with aerosols (not currenly operational, do not use).
                                        !!       F = Entraining without aerosols
    LOGICAL, PUBLIC :: istopheight      !< T/F : T = Parcel will stop vertical ascent at specified height through cloud, see `zstopheight` to set depth from cloud base.
                                        !!           With this TRUE, be careful to set `time_limit` to a sensible value.
    LOGICAL, PUBLIC :: iendssmax        !< T/F : T = End simulation at maximum supersaturation
    LOGICAL, PUBLIC :: ihoutputs        !< T/F : T = Use inputs/fixed_level_alt_out.dat to output at specific height levels
    LOGICAL, PUBLIC :: interp           !< T/F : T = Perform interpolation after main loop directly onto pheightstep levels
    LOGICAL, PUBLIC :: output_logs      !< T/F : T = Re-direct the standard I/O output is to `logs/logs.txt` and logs/logs_errors.txt`
    LOGICAL, PUBLIC :: entrain_aerosols = .FALSE. ! !TODO: do this Currently inactive, ready for further development later on !< T/F : T = entrain aerosols, F = do not entrain aerosols
    !-----------------------------------
    ! These switches are 'experimental', and are set in developer namelist
    LOGICAL, PUBLIC :: variable_timestep  !< ignore user-set timesteps, allow model to vary timestep dynamically
    ! LOGICAL, PUBLIC :: netcdf_output      !< output to netcdf file or not T=yes, F=no
    LOGICAL, PUBLIC :: interpolate_activated_fraction !< Interpolate between bins to calculate activated fraction or not T=yes, F=no
    !-----------------------------------
    REAL(wp), PUBLIC :: time_limit      !< upper time limit [s]
    REAL(wp), PUBLIC :: dt              !< timestep for chemistry and coalescence [s]
    REAL(wp), PUBLIC :: dtsub           !< timestep for dynamics/microphysics (< step for chemistry) [s]
    REAL(wp), PUBLIC :: zstopheight     !< height to stop the vertical ascent at, only active if `istopheight`=TRUE.
    REAL(wp), PUBLIC :: fixed_level_altitude_outputs(1000) = -1.0_wp    !< 1000 levels of output on fixed heights
  END TYPE setup


  !---------------------------------------------------------
  !*********************************************************
  !---------------------------------------------------------

  !-----------------------------------------------------------------------------
  CONTAINS
  !-----------------------------------------------------------------------------

  !-----------------------------------------------------------------------------
  !> Set outputs to nonsense values
  IMPURE SUBROUTINE set_outputs(PO)
    TYPE(parsec_outputs), INTENT(INOUT) :: PO

    ! Set to nonsense values
    PO%ssmax                     = nonsense
    PO%altitude_above_cb         = nonsense
    PO%liquid_water_content      = nonsense
    PO%volume_mean_radius        = nonsense
    PO%effective_radius          = nonsense
    PO%std_dev_radius            = nonsense
    PO%mean_radius               = nonsense
    PO%nact                      = nonsense
    PO%rebinned_droplet_spectra  = nonsense
    PO%minimum_activated_rcrit   = nonsense
    PO%minimum_activated_scrit   = nonsense

    ! Jamie adding check for ARG comparison
    PO%scrit_sanity_check   = nonsense
    PO%za_diags   = nonsense
    PO%zb_diags   = nonsense

    IF (bool_write) WRITE(std_out,FMT='(a)') 'Output arrays set'

    RETURN
  END SUBROUTINE set_outputs

  IMPURE SUBROUTINE push_to_outputs(S, B, DI, opt, PO)
    TYPE(setup),       INTENT(IN) :: S
    TYPE(bubble),      INTENT(IN) :: B
    TYPE(diagnostics), INTENT(IN) :: DI
    TYPE(opticals),    INTENT(IN) :: opt
    TYPE(parsec_outputs), INTENT(INOUT) :: PO

    ! special case for cloud depth calculation.
    ! If cloud base is negative then we have not reached point of
    ! supersaturation. Thus, return a nonsense value for later processing.
    IF (DI%cloud_base > 0.0_wp) THEN
      PO%altitude_above_cb = B%zh - DI%cloud_base
    ELSE
      PO%altitude_above_cb = nonsense
    END IF

    PO%ssmax                = B%smax
    PO%liquid_water_content = B%zlwc

    PO%volume_mean_radius(:) = DI%rvmean(1:naer+1)
    PO%effective_radius(:)   = DI%reff(1:naer+1)
    PO%std_dev_radius(:)     = DI%rstdev(1:naer+1)
    PO%mean_radius(:)        = DI%rmean(1:naer+1)

    PO%nact(:,:)                     = DI%fa_act(1:naer+1,:) * 1.0e6_wp ! do units conversion from cm-3 to m-3
    PO%rebinned_droplet_spectra(:,:) = DI%fa_rebin(:,:)

    ! Jamie adding check for ARG comparison
    PO%scrit_sanity_check(:) = DI%zsm(1:naer,1)
    PO%za_diags(:) = DI%za_diags(1:naer,1) 
    PO%zb_diags(:) = DI%zb_diags(1:naer,1)

  END SUBROUTINE push_to_outputs

  !-----------------------------------------------------------------------------
  !> Allocate bubble derived type
  IMPURE SUBROUTINE allocate_bubble(S, B)
    TYPE(setup), INTENT(INOUT) :: S
    TYPE(bubble), INTENT(INOUT) :: B

    ! Allocate
    IF (.NOT. ALLOCATED(B%rap)      ) ALLOCATE( B%rap(naer,S%na)        )
    IF (.NOT. ALLOCATED(B%scrit)    ) ALLOCATE( B%scrit(naer,S%na)      )
    IF (.NOT. ALLOCATED(B%rcrit)    ) ALLOCATE( B%rcrit(naer,S%na)      )
    IF (.NOT. ALLOCATED(B%vter_cl)  ) ALLOCATE( B%vter_cl(naer,S%na)    )
    IF (.NOT. ALLOCATED(B%vter_coa) ) ALLOCATE( B%vter_coa(S%na_coa)    )
    IF (.NOT. ALLOCATED(B%ra)       ) ALLOCATE( B%ra(S%na)              )
    IF (.NOT. ALLOCATED(B%fa)       ) ALLOCATE( B%fa(naer,S%na)         )
    IF (.NOT. ALLOCATED(B%rd)       ) ALLOCATE( B%rd(naer,S%na)         )
    IF (.NOT. ALLOCATED(B%xliq)     ) ALLOCATE( B%xliq(nl,naer,S%na)    )
    IF (.NOT. ALLOCATED(B%fa_coa)   ) ALLOCATE( B%fa_coa(S%na_coa)      )
    IF (.NOT. ALLOCATED(B%rd_coa)   ) ALLOCATE( B%rd_coa(S%na_coa)      )
    IF (.NOT. ALLOCATED(B%xliq_coa) ) ALLOCATE( B%xliq_coa(nl,S%na_coa) )

    ! Zero arrays as necessary
    B%rap      = 0.0_wp
    B%scrit    = 0.0_wp
    B%rcrit    = 0.0_wp
    B%vter_cl  = 0.0_wp
    B%vter_coa = 0.0_wp
    B%ra       = 0.0_wp
    B%fa       = 0.0_wp
    B%rd       = 0.0_wp
    B%xliq     = 0.0_wp
    B%fa_coa   = 0.0_wp
    B%rd_coa   = 0.0_wp
    B%xliq_coa = 0.0_wp

    ! Zero other members of bubble
    B%lwp       = 0.0_wp
    B%ztime     = 0.0_wp
    B%zlwc_cl   = 0.0_wp
    B%zlwc_coa  = 0.0_wp
    B%zrainpar  = 0.0_wp

    IF (bool_write) WRITE(std_out,FMT='(a)') 'Bubble arrays allocated'

    RETURN
  END SUBROUTINE allocate_bubble

  !-----------------------------------------------------------------------------
  !> Allocate diagnostics derived type
  IMPURE SUBROUTINE allocate_diagnostics(S, DI)
    TYPE(setup), INTENT(INOUT) :: S
    TYPE(diagnostics), INTENT(INOUT) :: DI

    ! Allocate
    IF (.NOT. ALLOCATED(DI%eq_sat_ratio)       ) ALLOCATE( DI%eq_sat_ratio(naer,S%na,kohl_wetrad_bins)   )
    IF (.NOT. ALLOCATED(DI%wet_radii_spectrum) ) ALLOCATE( DI%wet_radii_spectrum(S%na,kohl_wetrad_bins)  )
    IF (.NOT. ALLOCATED(DI%kohl_A)             ) ALLOCATE( DI%kohl_A(naer,S%na)                          )
    IF (.NOT. ALLOCATED(DI%kohl_B)             ) ALLOCATE( DI%kohl_B(naer,S%na)                          )
    IF (.NOT. ALLOCATED(DI%scrit0)             ) ALLOCATE( DI%scrit0(naer,S%na)                          )
    IF (.NOT. ALLOCATED(DI%rcrit0)             ) ALLOCATE( DI%rcrit0(naer,S%na)                          )
    IF (.NOT. ALLOCATED(DI%scrit00)            ) ALLOCATE( DI%scrit00(naer,S%na)                         )
    IF (.NOT. ALLOCATED(DI%rcrit00)            ) ALLOCATE( DI%rcrit00(naer,S%na)                         )
    IF (.NOT. ALLOCATED(DI%rr)                 ) ALLOCATE( DI%rr(S%nbin)                                 )
    IF (.NOT. ALLOCATED(DI%rr3c)               ) ALLOCATE( DI%rr3c(S%nbinc)                              )
    IF (.NOT. ALLOCATED(DI%rr3)                ) ALLOCATE( DI%rr3(S%nbin)                                )
    IF (.NOT. ALLOCATED(DI%rrc)                ) ALLOCATE( DI%rrc(S%nbinc)                               )
    IF (.NOT. ALLOCATED(DI%ffr)                ) ALLOCATE( DI%ffr(S%nbin)                                )
    IF (.NOT. ALLOCATED(DI%ffrc)               ) ALLOCATE( DI%ffrc(S%nbinc)                              )
    IF (.NOT. ALLOCATED(DI%fa_rebin)           ) ALLOCATE( DI%fa_rebin(naer,S%nbin)                      )
    IF (.NOT. ALLOCATED(DI%dlogDr)             ) ALLOCATE( DI%dlogDr(naer,S%na-1)                        )
    IF (.NOT. ALLOCATED(DI%dNdlogDr)           ) ALLOCATE( DI%dNdlogDr(naer,S%na-1)                      )
    IF (.NOT. ALLOCATED(DI%dlogDp)             ) ALLOCATE( DI%dlogDp(naer,S%na-1)                        )
    IF (.NOT. ALLOCATED(DI%dNdlogDp)           ) ALLOCATE( DI%dNdlogDp(naer,S%na-1)                      )
    IF (.NOT. ALLOCATED(DI%fraction_activated) ) ALLOCATE( DI%fraction_activated(naer, S%na, nact_criteria))


    ! Zero as necessary
    DI%eq_sat_ratio              = 0.0_wp
    DI%wet_radii_spectrum        = 0.0_wp
    DI%kohl_A                    = 0.0_wp
    DI%kohl_B                    = 0.0_wp
    DI%scrit0                    = 0.0_wp
    DI%rcrit0                    = 0.0_wp
    DI%scrit00                   = 0.0_wp
    DI%rcrit00                   = 0.0_wp
    DI%rr(:)                     = S%rebin_midpoints(:)
    DI%rr3(:)                    = DI%rr(:)**3
    DI%rrc(:)                    = DI%rr(:)
    DI%rr3c(:)                   = DI%rrc(:)**3
    DI%dlogDr(:,:)               = 0.0_wp
    DI%dNdlogDr(:,:)             = 0.0_wp
    DI%dlogDp(:,:)               = 0.0_wp
    DI%dNdlogDp(:,:)             = 0.0_wp
    DI%fraction_activated(:,:,:) = 0.0_wp

    DI%cloud_base = nonsense   ! value is overwritten once cloud_base is found
    DI%cloud_top  = 9.99e32_wp ! value is overwritten once cloud_base is found

    IF (bool_write) WRITE(std_out,FMT='(a)') 'Diagnostic arrays allocated'

    RETURN
  END SUBROUTINE allocate_diagnostics

  !-----------------------------------------------------------------------------
  !> Allocate parsec_setup derived type
  IMPURE SUBROUTINE allocate_setup(S)
    TYPE(setup), INTENT(INOUT) :: S

    ! Allocate
    IF (.NOT. ALLOCATED(S%ra_lims)  ) ALLOCATE( S%ra_lims(S%na+1)        )
    IF (.NOT. ALLOCATED(S%fa_env)   ) ALLOCATE( S%fa_env(naer,S%na)      )
    IF (.NOT. ALLOCATED(S%xliq_env) ) ALLOCATE( S%xliq_env(nl,naer,S%na) )

    ! Zero arrays as necessary
    S%ra_lims  = 0.0_wp
    S%fa_env   = 0.0_wp
    S%xliq_env = 0.0_wp

    ! initialise other members as necessary
    S%fixed_level_altitude_outputs = -1.0_wp

    IF (bool_write) WRITE(std_out,FMT='(a)') 'parsec_setup arrays allocated'

    RETURN
  END SUBROUTINE allocate_setup

  !-----------------------------------------------------------------------------
  !> Checking all inputs to PARSEC model
  IMPURE SUBROUTINE check_inputs(PI)
    TYPE(parsec_inputs), INTENT(IN) :: PI

    CHARACTER(len=*), PARAMETER :: routine_name = 'check_inputs'

    CALL check_switches
    CALL check_aerosols
    CALL check_time
    CALL check_developer
    CALL check_dynamics

    RETURN

    !---------------------------------------------------------------------------
    CONTAINS
    !---------------------------------------------------------------------------

    !-----------------------------------
    !> Check the dynamics variables.
    IMPURE SUBROUTINE check_developer

      CHARACTER(len=*), PARAMETER :: routine_name = 'check_developer'


      !---------------------------------
      ! THROW ERRORS
      !---------------------------------
      IF (PI%rmin.ge.PI%rmax) THEN
        WRITE(umMessage,FMT='(a,f5.2,a,f5.2)') 'ERROR: rmin>rmax, rmin=', PI%rmin, ', rmax=', PI%rmax
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_developer failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      IF (PI%rmin.lt.0.0_wp) THEN
        WRITE(umMessage,FMT='(a,f5.2,a,f5.2)') 'ERROR: rmin is negative, rmin=', PI%rmin
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_developer failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      IF (PI%rmax.lt.0.0_wp) THEN
        WRITE(umMessage,FMT='(a,f5.2,a,f5.2)') 'ERROR: rmax is negative, rmax=', PI%rmax
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_developer failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF

      !---------------------------------
      ! THROW WARNINGS
      !---------------------------------
      IF (bool_write) THEN
        IF ( (PI%variable_timestep.eqv..TRUE.) ) THEN
          WRITE(std_out,FMT='(a)') 'WARNING: Variable timestepping turned on'
        END IF
        IF ( (PI%interpolate_activated_fraction.eqv..FALSE.) ) THEN
          WRITE(std_out,FMT='(a)') 'WARNING: interpolate_activated_fraction turned off'
        END IF
      END IF

      !---------------------------------
      ! PRINT OTHER MESSAGES
      !---------------------------------

      !---------------------------------
      ! DONE
      !---------------------------------
      IF (bool_write) WRITE(std_out,FMT='(a)') 'Developer checked OK'

      RETURN

    END SUBROUTINE check_developer

    !-----------------------------------
    !> Check the dynamics variables.
    IMPURE SUBROUTINE check_dynamics

      CHARACTER(len=*), PARAMETER :: routine_name = 'check_dynamics'

      !---------------------------------
      ! THROW ERRORS
      !---------------------------------
      ! check relative humidity
      IF ( (PI%initial_relhum.le.50.0_wp) .OR. (PI%initial_relhum.ge.100.0_wp) ) THEN
        WRITE(umMessage,FMT='(a,f5.2,a)') 'ERROR: relative humidity out of bounds, relhum=',PI%initial_relhum,'%',', 50<relhum<100'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_dynamics failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      ! check entrainment parameter
      IF ( (PI%entrainment_param.lt.0.0_wp) .or. (PI%entrainment_param.gt.0.6_wp) ) THEN
        WRITE(umMessage,FMT='(a,f5.2,a)') 'ERROR: entrainment parameter invalid, entrainment_param=', &
                                        PI%entrainment_param, ', 0.0<entrainment_param<0.6'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_dynamics failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      ! check updraft
      IF (PI%updraft.lt.0.0_wp) THEN
        WRITE(umMessage,FMT='(a,f5.2)') 'ERROR: negative updraft detected, updraft=', PI%updraft
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_dynamics failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      ! check downdraft
      IF (PI%downdraft.lt.0.0_wp) THEN
        WRITE(umMessage,FMT='(a,f5.2)') 'ERROR: negative downdraft detected, downdraft=', PI%downdraft
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_dynamics failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      ! check cloud_depth
      IF (PI%cloud_depth.lt.0.0_wp) THEN
        WRITE(umMessage,FMT='(a,f5.2)') 'ERROR: negative cloud_depth detected, downdraft=', PI%cloud_depth
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_dynamics failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      ! check initial_radius
      IF (PI%initial_radius.lt.0.0_wp) THEN
        WRITE(umMessage,FMT='(a,f5.2)') 'ERROR: negative initial_radius detected, downdraft=', PI%initial_radius
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_dynamics failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      ! check initial_height
      IF (PI%initial_height.lt.0.0_wp) THEN
        WRITE(umMessage,FMT='(a,f5.2)') 'ERROR: negative initial_height detected, downdraft=', PI%initial_height
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_dynamics failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      ! check zstopheight
      IF (PI%zstopheight.lt.0.0_wp) THEN
        WRITE(umMessage,FMT='(a,f5.2)') 'ERROR: negative zstopheight detected, downdraft=', PI%zstopheight
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_dynamics failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      ! check initial_pressure (only needs to be done if running in adiabatic mode)
      IF (PI%iupadiabat .eqv. .TRUE.) THEN
        IF (PI%initial_pressure.lt.0.0_wp) THEN
          WRITE(umMessage,FMT='(a,f5.2)') 'ERROR: negative initial_pressure detected, downdraft=', PI%initial_pressure
          CALL umPrint(umMessage,src=routine_name)
          cmessage = 'check_dynamics failed'
          icode = 1
          CALL ereport(module_name//':'//routine_name,icode,cmessage)
        END IF
      END IF
      ! check initial_temperature (only needs to be done if running in adiabatic mode)
      IF (PI%iupadiabat .eqv. .TRUE.) THEN
        IF (PI%initial_temperature.lt.0.0_wp) THEN
          WRITE(umMessage,FMT='(a,f5.2)') 'ERROR: negative initial_temperature detected, downdraft=', PI%initial_temperature
          CALL umPrint(umMessage,src=routine_name)
          cmessage = 'check_dynamics failed'
          icode = 1
          CALL ereport(module_name//':'//routine_name,icode,cmessage)
        END IF
      END IF


      !---------------------------------
      ! THROW WARNINGS
      !---------------------------------
      IF (bool_write) THEN
        ! check updraft
        IF (PI%updraft.gt.2.0_wp) THEN
          WRITE(std_out,FMT='(a,f5.2)') 'WARNING: large updraft detected, updraft=', PI%updraft
        END IF
        ! check downdraft
        IF (PI%downdraft.gt.2.0_wp) THEN
          WRITE(std_out,FMT='(a,f5.2)') 'WARNING: large downdraft detected, downdraft=', PI%downdraft
        END IF
        ! check updraft
        IF (PI%cloud_depth.gt.1000.0_wp) THEN
          WRITE(std_out,FMT='(a,f5.2)') 'WARNING: large cloud_depth detected, updraft=', PI%cloud_depth
        END IF
      END IF

      !---------------------------------
      ! PRINT OTHER MESSAGES
      !---------------------------------
      IF (bool_write) THEN
        IF (PI%istopheight.eqv..TRUE.) THEN
          WRITE(std_out,FMT='(a,f6.2,a)') 'Parcel vertical velocity will be set to 0.0 at , ', PI%zstopheight, &
                                          'but microphysics will continue to evolve until time limit reached.'
        END IF
      END IF


      !---------------------------------
      ! DONE
      !---------------------------------
      IF (bool_write) WRITE(std_out,FMT='(a)') 'Dynamics checked OK'

      RETURN

    END SUBROUTINE check_dynamics

    !-----------------------------------
    !> Check the switches variables.
    IMPURE SUBROUTINE check_switches

      CHARACTER(len=*), PARAMETER :: routine_name = 'check_switches'

      !---------------------------------
      ! Print switches to screen
      !---------------------------------
      IF (bool_write) THEN
        IF (PI%iupconst.eqv..TRUE.) THEN
          WRITE(std_out,FMT='(a)') 'Constant parcel velocity'
        ELSE
          WRITE(std_out,FMT='(a)') 'Variable updraft speed'
          IF (PI%istoptop.eqv..TRUE.) WRITE(std_out,FMT='(a)') 'Parcel stops at neutral buoyancy'
        END IF
        !---------------------------------

        IF (PI%iupadiabat.eqv..TRUE.) THEN
          WRITE(std_out,FMT='(a)') 'Adiabatic Ascent'
        ELSE
          WRITE(std_out,FMT='(a)') 'Pseudo-Adiabatic Ascent'
        END IF
        !---------------------------------
        IF (PI%ihoutputs .eqv. .TRUE.) THEN
          WRITE(std_out,FMT='(a)') 'Outputting at specific heights'
        END IF
        !---------------------------------
        IF (PI%vcycles.gt.0) THEN
          WRITE(std_out,FMT='(a)') 'Up/down vcycles is ON'
          WRITE(std_out,FMT='(a,I1,a)') 'Parcel will rise and fall ', PI%vcycles, ' times through the cloud'
        END IF
        !---------------------------------
        IF (PI%iendssmax.eqv..TRUE.) THEN
          WRITE(std_out,FMT='(a)') 'Simulation will end at ssmax'
        END IF
        !---------------------------------
        IF (PI%interp.eqv..TRUE.) THEN
          WRITE(std_out,FMT='(a)') 'Interpolation ON'
        END IF
        !---------------------------------
        IF (PI%output_logs.eqv..TRUE.) THEN
          WRITE(std_out,FMT='(a)') 'Logfile output is ON, output is written to logs'
        END IF
        !---------------------------------
        IF (PI%kprecip.eq.0) THEN
          WRITE(std_out,FMT='(a)') 'Precipitation formation through coalescence is OFF'
          IF (PI%irainfall.eqv..TRUE.) THEN
            WRITE(std_out,FMT='(a)') 'WARNING: irainfall=TRUE, but kprecip=0. '//&
              'Gravitational settling of precipitation drops will not do anything in this configuration.'
          END IF
        ELSE
          WRITE(std_out,FMT='(a,I1,a)') 'Precipitation formation through coalescence is ON, with ', PI%kprecip, ' sub time steps'
          IF (PI%irainfall.eqv..FALSE.) THEN
            WRITE(std_out,FMT='(a)') 'Gravitational settling of precipitation drops is not considered'
          ELSE
            WRITE(std_out,FMT='(a)') 'Gravitational settling of precipitation drops is considered'
          END IF
        END IF
      END IF
      

      !-----------------------------------------------------
      ! Do checks, output messages, warnings, and errors
      !-----------------------------------------------------

      !---------------------------------
      IF (bool_write) THEN
        SELECT CASE (PI%ccn_output_type)
          CASE(1)
            WRITE(std_out,FMT='(a)') 'ccn_conc_spectrum conversion [number/g of air]->[number/cm3] using model density'
          CASE(2)
            WRITE(std_out,FMT='(a)') 'ccn_conc_spectrum conversion [number/g of air]->[number/cm3] using ideal gas law'
          CASE DEFAULT
            WRITE(std_out,FMT='(a)') 'ccn_output_type out of bounds'
        END SELECT
      END IF
      !---------------------------------
      IF (PI%iaerenv.eqv..TRUE.) THEN
        WRITE(umMessage,FMT='(a)') 'Entraining aerosols: configuration needs to be checked before use'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_switches failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      !---------------------------------
      IF ( (PI%interp.eqv..TRUE.) .AND. (PI%vcycles.gt.0) ) THEN
        WRITE(umMessage,FMT='(a,L1,a,L1,a)') "Conflict: Interpolation cannot be used with vcycles ON; "//&
                                            "interp=", PI%interp, ", vcycles=", PI%vcycles
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_switches failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      !---------------------------------
      IF ( (PI%initaer.lt.1) .OR. (PI%initaer.gt.2) ) THEN
        WRITE(umMessage,FMT='(a,I1,a)') 'ERORR: initaer out of bounds, initaer=', PI%initaer, ', 1<=initaer<=2'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_switches failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      !---------------------------------
      IF ( (PI%initflag.lt.1) .OR. (PI%initflag.gt.5) ) THEN
        WRITE(umMessage,FMT='(a,I1,a)') 'ERORR: initlag out of bounds, initflag=', PI%initflag, ', 1<=initflag<=5'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_switches failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      !---------------------------------
      IF ( (PI%iupadiabat.eqv..TRUE.) .AND. (PI%iaerenv.eqv..TRUE.) ) THEN
        WRITE(umMessage,FMT='(a,L1,a,L1)') 'Conflict: iupadiabat=', PI%iupadiabat, ' and iaerenv=', PI%iaerenv
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_switches failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)!NOTE: configuration needs to be properly checked before use
      END IF
      !---------------------------------
      IF ( (PI%istoptop.eqv..TRUE.) .AND. (PI%iupconst.eqv..TRUE.) ) THEN
        WRITE(umMessage,FMT='(a,L1,a,L1)') 'Conflict: istoptop=', PI%istoptop, ' and iupconst=', PI%iupconst
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_switches failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      !---------------------------------
      IF ( (PI%vcycles.gt.0) .AND. (PI%iupconst.eqv..FALSE.) ) THEN
        WRITE(umMessage,FMT='(a,I4,a,L1)') 'Conflict: vcycles=', PI%vcycles, ' and iupconst=',PI%iupconst
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_switches failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF

      !---------------------------------
      ! DONE
      !---------------------------------
      IF (bool_write) WRITE(std_out,FMT='(a)') 'Switches checked OK'

      RETURN

    END SUBROUTINE check_switches

    !-----------------------------------
    !> Check the aer variables.
    IMPURE SUBROUTINE check_aerosols

      CHARACTER(len=*), PARAMETER :: routine_name = 'check_aerosols'

      !---------------------------------
      ! Display errors
      !---------------------------------
      IF (PI%nat .ge. 1) THEN
        IF ( (PI%Aer1_Nlognorm_modes.lt.1) .OR. (PI%Aer1_Nlognorm_modes.gt.4) ) THEN
          WRITE(umMessage,FMT='(a,I1,a)') 'Aer1_Nlognorm_modes=', PI%Aer1_Nlognorm_modes,&
          '. Number of lognormal modes should be <=5'
          CALL umPrint(umMessage,src=routine_name)
          cmessage = 'check_aerosols failed1'
          icode = 1
          CALL ereport(module_name//':'//routine_name,icode,cmessage)
        END IF
      END IF
      !---------------------------------
      IF (PI%nat .ge. 2) THEN
        IF ( (PI%Aer2_Nlognorm_modes.lt.1) .OR. (PI%Aer2_Nlognorm_modes.gt.4) ) THEN
          WRITE(umMessage,FMT='(a,I1,a)') 'Aer2_Nlognorm_modes=', PI%Aer2_Nlognorm_modes,&
          '. Number of lognormal modes should be <=5'
          CALL umPrint(umMessage,src=routine_name)
          cmessage = 'check_aerosols failed2'
          icode = 1
          CALL ereport(module_name//':'//routine_name,icode,cmessage)
        END IF
        IF (PI%Aer2_Nlognorm_modes.gt.PI%Aer1_Nlognorm_modes) THEN
          WRITE(umMessage,FMT='(a)') 'Aer2_Nlognorm_modes cannot be greater than Aer1_Nlognorm_modes.'
          CALL umPrint(umMessage,src=routine_name)
          cmessage = 'check_aerosols failed3'
          icode = 1
          CALL ereport(module_name//':'//routine_name,icode,cmessage)
        END IF
      END IF
      !---------------------------------
      IF (PI%nat .ge. 3) THEN
        IF ( (PI%Aer3_Nlognorm_modes.lt.1) .OR. (PI%Aer3_Nlognorm_modes.gt.4) ) THEN
          WRITE(umMessage,FMT='(a,I1,a)') 'Aer3_Nlognorm_modes=',PI%Aer3_Nlognorm_modes,&
          '. Number of lognormal modes should be <=5'
          CALL umPrint(umMessage,src=routine_name)
          cmessage = 'check_aerosols failed4'
          icode = 1
          CALL ereport(module_name//':'//routine_name,icode,cmessage)
        END IF
        IF (PI%Aer3_Nlognorm_modes.gt.PI%Aer2_Nlognorm_modes) THEN
          WRITE(umMessage,FMT='(a)') 'Aer3_Nlognorm_modes cannot be greater than Aer2_Nlognorm_modes.'
          CALL umPrint(umMessage,src=routine_name)
          cmessage = 'check_aerosols failed5'
          icode = 1
          CALL ereport(module_name//':'//routine_name,icode,cmessage)
        END IF
      END IF
      !---------------------------------
      IF (PI%nat .eq. 4) THEN
        IF ( (PI%Aer4_Nlognorm_modes.lt.1) .OR. (PI%Aer4_Nlognorm_modes.gt.4) ) THEN
          WRITE(umMessage,FMT='(a,I1,a)') 'Aer4_Nlognorm_modes=', PI%Aer4_Nlognorm_modes,&
          '. Number of lognormal modes should be <=5'
          CALL umPrint(umMessage,src=routine_name)
          cmessage = 'check_aerosols failed6'
          icode = 1
          CALL ereport(module_name//':'//routine_name,icode,cmessage)
        END IF
        IF (PI%Aer4_Nlognorm_modes.gt.PI%Aer3_Nlognorm_modes) THEN
          WRITE(umMessage,FMT='(a)') 'Aer4_Nlognorm_modes cannot be greater than Aer3_Nlognorm_modes.'
          CALL umPrint(umMessage,src=routine_name)
          cmessage = 'check_aerosols failed7'
          icode = 1
          CALL ereport(module_name//':'//routine_name,icode,cmessage)
        END IF
      END IF
      !---------------------------------
      IF (PI%nat.gt.naer) THEN
        WRITE(umMessage,FMT='(a,I1,a,I1)') 'nat cannot be greater than naer: nat=', PI%nat,', naer=', naer
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_aerosols failed8'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      !---------------------------------
      IF (PI%nat.lt.1) THEN
        WRITE(cmessage,FMT='(a,I1,a)') 'nat<1: nat=', PI%nat, '. Number of aerosols should be non-zero and positive.'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_aerosols failed9'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      !---------------------------------
      ! IF (PI%na.lt.1) THEN
      !   WRITE(umMessage,FMT='(a,I4,a)') 'na=', PI%na, '. Number of bins per aerosol type should be non-zero and positive.'
      !   CALL umPrint(umMessage,src=routine_name)
      !   cmessage = 'check_aerosols failed10'
      !   icode = 1
      !   CALL ereport(module_name//':'//routine_name,icode,cmessage)
      ! END IF
      !---------------------------------
      IF (PI%na_coa.lt.1) THEN
        WRITE(umMessage,FMT='(a,I4,a)') 'na_coa=', PI%na_coa, &
                                      '. Number of bins in precipitation distribution should be non-zero and positive.'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_aerosols failed11'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      !---------------------------------
      ! IF (PI%na_coa.lt.25) THEN !FIXME: this should really just be a warning not a failure
      !   WRITE(umMessage,FMT='(a,I4,a)') 'na_coa=', PI%na_coa, &
      !                                 '. Number of bins in precipitation distribution should be >25.'
      !   CALL umPrint(umMessage,src=routine_name)
      !   cmessage = 'check_aerosols failed12'
      !   icode = 1
      !   CALL ereport(module_name//':'//routine_name,icode,cmessage)
      ! END IF

      !---------------------------------
      ! Display warnings
      !---------------------------------
      ! IF (PI%na.lt.100) THEN
      !   CALL warning_message(routine_name)
      !   WRITE(std_err,FMT='(a,I4,a)') 'na=', PI%na, '. Number of bins per aerosol type has been set to a low value.'
      ! END IF


      IF (bool_write) WRITE(std_out,FMT='(a)') 'Commons checked OK'

      RETURN

    END SUBROUTINE check_aerosols

    !-----------------------------------
    !>  Check the time variables.
    IMPURE SUBROUTINE check_time

      CHARACTER(len=*), PARAMETER :: routine_name = 'check_time'

      !---------------------------------
      ! THROW ERRORS
      !---------------------------------
      IF (PI%time_limit.gt.1e32_wp) THEN
        WRITE(umMessage,FMT='(a,f5.2,a)')   'ERROR: time_limit=', PI%time_limit, '. Max time_limit=1e32.'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_time failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      IF (PI%time_limit.le.0.0_wp) THEN
        WRITE(umMessage,FMT='(a,f5.2,a)')   'ERROR: time_limit=', PI%time_limit, '. Time limit cannot be negative.'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_time failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      IF (PI%dt.lt.PI%dtsub) THEN
        WRITE(umMessage,FMT='(a,f5.2,a,f5.2)') 'ERROR: dt<dtsub, dt=', PI%dt, ', dtsub=', PI%dtsub
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_time failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      !---------------------------------
      IF (PI%dt.eq.0.0_wp) THEN
        WRITE(umMessage,FMT='(a)') 'ERROR: PI%dt cannot be zero'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_time failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF
      !---------------------------------
      IF (PI%dtsub.eq.0.0_wp) THEN
        WRITE(umMessage,FMT='(a)') 'ERROR: dtsub cannot be zero'
        CALL umPrint(umMessage,src=routine_name)
        cmessage = 'check_time failed'
        icode = 1
        CALL ereport(module_name//':'//routine_name,icode,cmessage)
      END IF

      !---------------------------------
      ! THROW WARNINGS
      !---------------------------------
      IF (bool_write) THEN
        IF (PI%dt.gt.2.5_wp) THEN
          WRITE(std_out,FMT='(a,f5.2,a)')   'WARNING: dt=', PI%dt, ', dt recommended as <=2.5'
        END IF
        !---------------------------------
        IF (PI%dt.lt.0.05_wp) THEN
          WRITE(std_out,FMT='(a,f5.2,a)')   'WARNING: dt=', PI%dt, ', dt recommended as >=0.05'
        END IF
        !---------------------------------
        IF (PI%dtsub.gt.0.1_wp)  THEN
          WRITE(std_out,FMT='(a,f5.2,a)')   'WARNING: dtsub=', PI%dtsub, ', dtsub recommended as <=0.1'
        END IF
        !---------------------------------
        IF (PI%dtsub.lt.0.01_wp) THEN
          WRITE(std_out,FMT='(a,f5.2,a)')   'WARNING: dtsub=', PI%dtsub, ', dtsub recommended as >=0.01'
        END IF
        !---------------------------------
        IF (PI%dt/PI%dtsub .lt. 1e-2) THEN
          WRITE(std_out,FMT='(a)')             'WARNING: dtsub is small compared to PI.'
          WRITE(std_out,FMT='(a,f5.2,a,f5.2)') 'WARNING: dt=', PI%dt, ', dtsub=', PI%dtsub
        END IF
      END IF
      !---------------------------------
      ! Ensure that dt is a multiple of dtsub
      ! TODO: reactivate this code once happy, it may be presenting issues with variable timestepping code.
      ! IF (PI%variable_timestep.eqv..FALSE.) THEN ! no need to perform check if variable timestep is on
      !   IF (MOD(PI%dt, PI%dtsub) > 1.0e-6) THEN
      !     WRITE(cmessage, FMT='(a,f5.2,a,f5.2)') 'WARNING: dt is not an multiple of dtsub, dt=', PI%dt, ', dtsub=', PI%dtsub
      !     CALL error_message(1, module_name, routine_name, cmessage)
      !   END IF
      ! END IF

      !---------------------------------
      ! DONE
      !---------------------------------
      IF (bool_write) WRITE(std_out,FMT='(a)') 'Time checked OK'

      RETURN

    END SUBROUTINE check_time

  END SUBROUTINE check_inputs


  !-----------------------------------------------------------------------------
  !> Unpack the inputs
  IMPURE SUBROUTINE unpack_inputs(inputs, S)
    TYPE(parsec_inputs), INTENT(IN) :: inputs
    TYPE(setup), INTENT(INOUT) :: S

    !---------------------------------
    ! SWITCHES
    S%iupconst        = inputs%iupconst
    S%istoptop        = inputs%istoptop
    S%initflag        = inputs%initflag
    S%kprecip         = inputs%kprecip
    S%irainfall       = inputs%irainfall
    S%iupadiabat      = inputs%iupadiabat
    S%iaerenv         = inputs%iaerenv
    S%istopheight     = inputs%istopheight
    S%iendssmax       = inputs%iendssmax
    S%ihoutputs       = inputs%ihoutputs
    S%interp          = inputs%interp
    S%initrebin       = inputs%initrebin
    S%output_logs     = inputs%output_logs
    S%vcycles         = inputs%vcycles
    S%envprofile      = inputs%envprofile
    S%initaer         = inputs%initaer
    S%initwav         = inputs%initwav
    S%ccn_output_type = inputs%ccn_output_type
    S%initchem        = inputs%initchem

    !---------------------------------
    ! time variables
    S%dt            = inputs%dt
    S%dtsub         = inputs%dtsub
    S%time_limit    = inputs%time_limit

    !---------------------------------
    ! COMMONS DATA
    S%na                      = inputs%na
    S%na_coa                  = inputs%na_coa
    S%nat                     = inputs%nat
    S%mass_accom              = inputs%mass_accom
    S%surf_tens               = inputs%surf_tens
    S%Aer1_Nlognorm_modes     = inputs%Aer1_Nlognorm_modes
    S%Aer1_mode1              = inputs%Aer1_mode1
    S%Aer1_mode2              = inputs%Aer1_mode2
    S%Aer1_mode3              = inputs%Aer1_mode3
    S%Aer1_mode4              = inputs%Aer1_mode4
    S%Aer1_massfracs          = inputs%Aer1_massfracs
    S%Aer2_Nlognorm_modes     = inputs%Aer2_Nlognorm_modes
    S%Aer2_mode1              = inputs%Aer2_mode1
    S%Aer2_mode2              = inputs%Aer2_mode2
    S%Aer2_mode3              = inputs%Aer2_mode3
    S%Aer2_mode4              = inputs%Aer2_mode4
    S%Aer2_massfracs          = inputs%Aer2_massfracs
    S%Aer3_Nlognorm_modes     = inputs%Aer3_Nlognorm_modes
    S%Aer3_mode1              = inputs%Aer3_mode1
    S%Aer3_mode2              = inputs%Aer3_mode2
    S%Aer3_mode3              = inputs%Aer3_mode3
    S%Aer3_mode4              = inputs%Aer3_mode4
    S%Aer3_massfracs          = inputs%Aer3_massfracs
    S%Aer4_Nlognorm_modes     = inputs%Aer4_Nlognorm_modes
    S%Aer4_mode1              = inputs%Aer4_mode1
    S%Aer4_mode2              = inputs%Aer4_mode2
    S%Aer4_mode3              = inputs%Aer4_mode3
    S%Aer4_mode4              = inputs%Aer4_mode4
    S%Aer4_massfracs          = inputs%Aer4_massfracs
    S%conc_nucleation_mode    = inputs%conc_nucleation_mode
    S%conc_aitken_mode        = inputs%conc_aitken_mode
    S%conc_accumulation_mode  = inputs%conc_accumulation_mode
    S%conc_coarse_mode        = inputs%conc_coarse_mode

    S%zxtm1_1                 = inputs%zxtm1_1
    S%zxtm1_2                 = inputs%zxtm1_2
    S%zxtm1_3                 = inputs%zxtm1_3
    S%zxtm1_4                 = inputs%zxtm1_4

    !-----------------------------------
    ! DYNAMICS DATA
    S%initial_temperature     = inputs%initial_temperature        !< Temperature [K] (only needed if iupadiabat=TRUE)
    S%initial_pressure        = inputs%initial_pressure           !< Pressure [Pa]
    S%updraft                 = inputs%updraft                    !< Updraft velocity [m/s]
    S%downdraft               = inputs%downdraft                  !< Downdraft velocity [m/s] (this number should be positive, only works with vcycles>0)
    S%initial_relhum          = inputs%initial_relhum             !< Relative humidity [%]
    S%entrainment_param       = inputs%entrainment_param          !< Entrainment parameter, between 0 and 1 [dimensionless]
    S%cloud_depth             = inputs%cloud_depth                !< Cloud depth [m]
    S%initial_height          = inputs%initial_height             !< Initial parcel height [m]
    S%initial_radius          = inputs%initial_radius             !< Initial parcel radius [m]
    S%zstopheight             = inputs%zstopheight                !<

    !-----------------------------------
    ! DEVELOPER
    S%rmin = inputs%rmin
    S%rmax = inputs%rmax
    S%variable_timestep = inputs%variable_timestep
    ! S%netcdf_output = inputs%netcdf_output
    S%interpolate_activated_fraction = inputs%interpolate_activated_fraction

    !-----------------------------------
    ! DEVELOPER
    S%pheightstep = inputs%pheightstep
    S%fixed_level_altitude_outputs = inputs%fixed_level_altitude_outputs

    !-----------------------------------
    ! OTHER
    S%doing_um_run = inputs%doing_um_run

    RETURN
  END SUBROUTINE unpack_inputs


END MODULE mo_parsec_types

