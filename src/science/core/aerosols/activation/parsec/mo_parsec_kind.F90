! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: Contains parameters for precision. Ensures
!                              consistency across different compilers.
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
MODULE mo_parsec_kind

  IMPLICIT NONE

  !-------------------------------------
  ! Floating point section

  INTEGER, PARAMETER, PRIVATE :: ps = 6
  INTEGER, PARAMETER, PRIVATE :: rs = 37

  INTEGER, PARAMETER, PRIVATE :: pd = 12
  INTEGER, PARAMETER, PRIVATE :: rd = 307

  INTEGER, PARAMETER, PRIVATE :: sp = SELECTED_REAL_KIND(ps,rs)
  INTEGER, PARAMETER, PRIVATE :: dp = SELECTED_REAL_KIND(pd,rd)

  INTEGER, PARAMETER, PUBLIC :: wp = dp ! working precision


  !-------------------------------------
  ! Integer section

  INTEGER, PARAMETER, PRIVATE :: pi4 = 9
  INTEGER, PARAMETER, PRIVATE :: pi8 = 14

  INTEGER, PARAMETER, PRIVATE :: i4 = SELECTED_INT_KIND(pi4)
  INTEGER, PARAMETER, PRIVATE :: i8 = SELECTED_INT_KIND(pi8)

  INTEGER, PARAMETER, PUBLIC :: widx = i8 ! working precision for index variables


END MODULE mo_parsec_kind


