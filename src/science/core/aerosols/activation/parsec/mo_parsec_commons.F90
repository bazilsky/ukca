! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: Contains variables relating to the aerosol
!               composition and declares a number of variables which cannot
!               be changed.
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
MODULE mo_parsec_commons

  USE mo_parsec_kind,             ONLY: wp
  USE mo_parsec_iostreams,        ONLY: std_out, std_err

  IMPLICIT NONE

  !-------------------------------------
  ! Declare various parameters
  PUBLIC

  INTEGER, PARAMETER :: naer = 4        !< maximum different aerosol compositions (types) which can be considered

  INTEGER, PARAMETER :: ng   = 6        !< number of gases

  INTEGER, PARAMETER :: nl   = 21       !< number of species in liquid phase

  INTEGER, PARAMETER :: nmasses  = 7    !< number of different species masses

  INTEGER, PARAMETER :: nact_criteria = 6 !< number of activation criteria. See readme/activation_criteria.md for details

  INTEGER, PARAMETER :: kohl_wetrad_bins = 200      !< Number of bins for creating the kohler curves

  INTEGER, PARAMETER :: ss_bins = 200               !< Number of supersaturation bins for CCN spectrum

  INTEGER, PARAMETER :: nmodes_max = 4 !< Maximum number of modes, for each aerosol type

  INTEGER, PARAMETER :: nmass_species = 7 !< Number of mass fraction species

  !-------------------------------------
  ! Declare derived parameters
  INTEGER, PARAMETER :: naer_p1 = naer + 1
  INTEGER, PARAMETER :: naer_p2 = naer + 2
  INTEGER, PARAMETER :: naer_p3 = naer + 3


  !-------------------------------------
  ! Module name
  CHARACTER(len=*), PARAMETER, PRIVATE :: module_name = 'mo_parsec_commons'


END MODULE mo_parsec_commons


