! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: Packages variable names that point at locations
!                              (indexes) for the different chemical species
!                              in `xliq` array.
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
MODULE mo_parsec_trindex

  IMPLICIT NONE

  INTEGER, PARAMETER, PUBLIC :: iso2l   =  1      !< index for so2 in liquid
  INTEGER, PARAMETER, PUBLIC :: ihso3m  =  2      !< index for hso3- in liquid
  INTEGER, PARAMETER, PUBLIC :: iso3mm  =  3      !< index for so3-- in liquid
  INTEGER, PARAMETER, PUBLIC :: iso4a   =  4      !< index for so4aer in liquid
  INTEGER, PARAMETER, PUBLIC :: inh4p   =  5      !< index for nh4+ in liquid
  INTEGER, PARAMETER, PUBLIC :: ihp     =  6      !< index for h+ in liquid
  INTEGER, PARAMETER, PUBLIC :: ihno3l  =  7      !< index for hno3 in liquid
  INTEGER, PARAMETER, PUBLIC :: ino3m   =  8      !< index for no3- in liquid
  INTEGER, PARAMETER, PUBLIC :: ih2o2l  =  9      !< index for h2o2 in liquid
  INTEGER, PARAMETER, PUBLIC :: io3l    = 10      !< index for o3 in liquid
  INTEGER, PARAMETER, PUBLIC :: iso4h   = 11      !< index for so4h in liquid
  INTEGER, PARAMETER, PUBLIC :: iso4o   = 12      !< index for so4o in liquid
  INTEGER, PARAMETER, PUBLIC :: iorgm   = 13      !< index for orgdiss in liquid
  INTEGER, PARAMETER, PUBLIC :: inh3l   = 14      !< index for nh3 in liquid
  INTEGER, PARAMETER, PUBLIC :: iohm    = 15      !< index for oh- in liquid
  INTEGER, PARAMETER, PUBLIC :: iorgt   = 16      !< index for orgsolid in liquid
  INTEGER, PARAMETER, PUBLIC :: icheck  = 17      !< index for inert in liquid
  INTEGER, PARAMETER, PUBLIC :: ibc     = 18      !< index for black carb in liquid
  INTEGER, PARAMETER, PUBLIC :: inap    = 19      !< index for na+ in liquid
  INTEGER, PARAMETER, PUBLIC :: iclm    = 20      !< index for cl- in liquid
  INTEGER, PARAMETER, PUBLIC :: idust   = 21      !< index for dust in liquid

END MODULE mo_parsec_trindex



