! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: Tidy I/O streams list.
!                              Tidy list of all I/O streams in one place to
!                              avoid accidental overuse.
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
MODULE mo_parsec_iostreams

  IMPLICIT NONE

  !-------------------------------------
  ! Directories
  !-------------------------------------
  CHARACTER(len=*), PARAMETER, PUBLIC :: inputdir    = "inputs"           !< input directory
  CHARACTER(len=*), PARAMETER, PUBLIC :: defaultsdir = "inputs/defaults"  !< input directory
  CHARACTER(len=*), PARAMETER, PUBLIC :: outputdir   = "outputs"          !< Output directory
  CHARACTER(len=*), PARAMETER, PUBLIC :: logsdir     = "logs"             !< logs directory
  CHARACTER(len=*), PARAMETER, PUBLIC :: ncoutputdir = "outputs"          !< netCDF Output directory

  !-------------------------------------
  ! Files: netCDF outputs
  !-------------------------------------
  ! Type 1: Contains model initial parameters / info for setup
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_parameters       = ncoutputdir//"/initial_parameters.nc"

  ! Type 2: The snapshots, taken at specific times
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_snap_T0          = ncoutputdir//"/snap_time-0.nc"    ! snapshot at T0
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_snap_cloudbase   = ncoutputdir//"/snap_cloudbase.nc" ! snapshot at cloud base
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_snap_ssmax       = ncoutputdir//"/snap_ssmax.nc"     ! snapshot at ssmax
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_snap_Tend        = ncoutputdir//"/snap_time-end.nc"  ! snapshot at Tend

  ! Type 3: The files containing variables written on dt steps
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_raw              = ncoutputdir//"/raw_timeseries.nc"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_raw_ssmax        = ncoutputdir//"/raw_timeseries-ssmax.nc"

  ! Type 4: The files containing variables written on nearest-neighbour levels, as defined by the output profile
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_nn               = ncoutputdir//"/nn_timeseries.nc"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_nn_ssmax         = ncoutputdir//"/nn_timeseries-ssmax.nc"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_nn_specH         = ncoutputdir//"/nn_specH_timeseries.nc"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_nn_specH_ssmax   = ncoutputdir//"/nn_specH_timeseries-ssmax.nc"

  ! Type 5: Same as type 4, but interpolated to be exactly on the output profile
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_interpolated_nn             = ncoutputdir//"/interp_nn_timeseries.nc"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_interpolated_nn_ssmax       = ncoutputdir//"/interp_nn_timeseries-ssmax.nc"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_interpolated_nn_specH       = ncoutputdir//"/interp_nn_specH_timeseries.nc"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_interpolated_nn_specH_ssmax = ncoutputdir//"/interp_nn_specH_timeseries-ssmax.nc"

  ! Type 6: Basic file, holds some key into, with no time-dimension
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_basic = ncoutputdir//"/basic_parameters.nc"

  !-------------------------------------
  ! Files: logs
  !-------------------------------------
  !
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_logs       = logsdir//"/logs.txt"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_errorlogs  = logsdir//"/logs_errors.txt"

  !-------------------------------------
  ! Files: input wavelengths
  !-------------------------------------
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_wavelengths          = inputdir//"/wavelengths.dat"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_wavelengths_kingair  = defaultsdir//"/wavelengths_kingair.dat"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_wavelengths_ukesm1   = defaultsdir//"/wavelengths_modis.dat"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_wavelengths_activate = defaultsdir//"/wavelengths_activate.dat"

  !-------------------------------------
  ! Files: input temperature profile
  !-------------------------------------
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_environmental_profile_user   = &
                                          inputdir//"/environmental_temperature_profile_user.dat"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_environmental_profile_summer = &
                                          defaultsdir//"/environmental_temperature_profile_summer.dat"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_environmental_profile_winter = &
                                          defaultsdir//"/environmental_temperature_profile_winter.dat"

  !-------------------------------------
  ! Files: input height profile
  !-------------------------------------
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_heights_profile  = inputdir//"/fixed_level_altitude_out.dat"

  !-------------------------------------
  ! Files: rebin inputs
  !-------------------------------------
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_rebin_midpointradii          = inputdir//"/rebin-midpoint_radii.dat"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_rebin_sizelimits             = inputdir//"/rebin-size_limits.dat"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_rebin_MASEII_midpointradii   = defaultsdir//"/rebin-MASEII-midpoint_radii.dat"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_rebin_MASEII_sizelimits      = defaultsdir//"/rebin-MASEII-size_limits.dat"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_rebin_ACTIVATE_midpointradii = defaultsdir//"/rebin-ACTIVATE-midpoint_radii.dat"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_rebin_ACTIVATE_sizelimits    = defaultsdir//"/rebin-ACTIVATE-size_limits.dat"

  !-------------------------------------
  ! FILES: namelists
  !-------------------------------------
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_switches         = inputdir//"/namelist_switches.in"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_uservars         = inputdir//"/namelist_UserVars.in"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_developer        = inputdir//"/namelist_developer.in"

  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_marineaverage    = defaultsdir // "/namelist_marineaverage.in"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_marinearctic     = defaultsdir // "/namelist_marinearctic.in"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_cleancontinental = defaultsdir // "/namelist_cleancontinental.in"
  CHARACTER(len=*), PARAMETER, PUBLIC :: fname_polluted         = defaultsdir // "/namelist_polluted.in"

  !-------------------------------------
  ! input channels
  !-------------------------------------
  INTEGER, PARAMETER, PUBLIC :: chantmp = 69  !< for temporary use

  !-------------------------------------
  ! output channels
  !-------------------------------------
  ! none

  !-------------------------------------
  ! std_out & std_err channels
  !-------------------------------------
  INTEGER, PARAMETER, PUBLIC :: std_out = 6         !< default write to screen
  INTEGER, PARAMETER, PUBLIC :: std_err_reserve = 5 !< reserve value for std_err
  INTEGER, PUBLIC :: std_err = std_out              !< default write to screen



END MODULE mo_parsec_iostreams

