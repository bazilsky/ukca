! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: ECHAM M7 indices: parameters used in M7 for
!                              array size, and molar weight and density of
!                              aerosol species. NB: organic solubility is
!                              also set in this module. At the moment only one
!                              type of organics can be handled.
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
MODULE mo_parsec_m7par

  USE mo_parsec_kind,             ONLY: wp

  IMPLICIT NONE

  !-----------------------------------------------------------------------------
  ! *** Numbers of compounds and modes ***
  !-----------------------------------------------------------------------------
  INTEGER, PUBLIC, PARAMETER :: naermod = 18      !< number of all compounds
  INTEGER, PUBLIC, PARAMETER :: nmod    = 7       !< number of modes
  INTEGER, PUBLIC, PARAMETER :: nss     = 2       !< number of sea salt compounds
  INTEGER, PUBLIC, PARAMETER :: nsol    = 4       !< number of soluble compounds
  INTEGER, PUBLIC, PARAMETER :: ngas    = 3       !< number of gaseous compounds
  INTEGER, PUBLIC, PARAMETER :: nsulf   = 4       !< number of sulphate compounds


  !-----------------------------------------------------------------------------
  ! *** Index numbers ***
  !-----------------------------------------------------------------------------
  INTEGER, PUBLIC, PARAMETER :: iso4ns = 1        !< - Sulphate        (ns: nucleation soluble)
  INTEGER, PUBLIC, PARAMETER :: iso4ks = 2        !< - Sulphate        (ks: aitken soluble)
  INTEGER, PUBLIC, PARAMETER :: iso4as = 3        !< - Sulphate        (as: accumulation soluble)
  INTEGER, PUBLIC, PARAMETER :: iso4cs = 4        !< - Sulphate        (cs: coarse soluble)
  INTEGER, PUBLIC, PARAMETER :: ibcks  = 5        !< - Black Carbon    (ks: aitken soluble)
  INTEGER, PUBLIC, PARAMETER :: ibcas  = 6        !< - Black Carbon    (as: accumulation soluble)
  INTEGER, PUBLIC, PARAMETER :: ibccs  = 7        !< - Black Carbon    (cs: coarse soluble)
  INTEGER, PUBLIC, PARAMETER :: ibcki  = 8        !< - Black Carbon    (ki: aitken insoluble)
  INTEGER, PUBLIC, PARAMETER :: iocks  = 9        !< - Organic Carbon  (ks: aitken soluble)
  INTEGER, PUBLIC, PARAMETER :: iocas  = 10       !< - Organic Carbon  (as: accumulation soluble)
  INTEGER, PUBLIC, PARAMETER :: ioccs  = 11       !< - Organic Carbon  (cs: coarse soluble)
  INTEGER, PUBLIC, PARAMETER :: iocki  = 12       !< - Organic Carbon  (ki: aitken insoluble)
  INTEGER, PUBLIC, PARAMETER :: issas  = 13       !< - Sea Salt        (as: accumulation soluble)
  INTEGER, PUBLIC, PARAMETER :: isscs  = 14       !< - Sea Salt        (cs: coarse soluble)
  INTEGER, PUBLIC, PARAMETER :: iduas  = 15       !< - Dust            (as: accumulation soluble)
  INTEGER, PUBLIC, PARAMETER :: iducs  = 16       !< - Dust            (cs: coarse soluble)
  INTEGER, PUBLIC, PARAMETER :: iduai  = 17       !< - Dust            (ai: accumulation insoluble)
  INTEGER, PUBLIC, PARAMETER :: iduci  = 18       !< - Dust            (ci: coarse insoluble)


  !-----------------------------------------------------------------------------
  ! *** Mode index numbers ***
  !-----------------------------------------------------------------------------
  INTEGER, PUBLIC, PARAMETER :: inucs = 1         !< MODE: Nucleation soluble
  INTEGER, PUBLIC, PARAMETER :: iaits = 2         !< MODE: Aitken soluble
  INTEGER, PUBLIC, PARAMETER :: iaccs = 3         !< MODE: Accumulation soluble
  INTEGER, PUBLIC, PARAMETER :: icoas = 4         !< MODE: Coarse soluble
  INTEGER, PUBLIC, PARAMETER :: iaiti = 5         !< MODE: Aitken soluble
  INTEGER, PUBLIC, PARAMETER :: iacci = 6         !< MODE: Accumulation insoluble
  INTEGER, PUBLIC, PARAMETER :: icoai = 7         !< MODE: coarse insoluble


  !-----------------------------------------------------------------------------
  ! *** Threshold Radii ***
  !-----------------------------------------------------------------------------
  REAL(wp), PUBLIC, PARAMETER :: crdiv(5) = [-1.0_wp,   0.005e-6_wp,   0.05e-6_wp,   0.5e-6_wp,   100.0_wp] !< threshold radii between the different modes [m] (nucleation - - aitken - - accum - - coarse mode)
  !                                                   |              |             |            |
  !                                                   |              |             |            |
  !                                                  \|/            \|/           \|/          \|/
  !threshold radii between the different modes [m]: nucleation - - aitken - - - accum - - - coarse mode
  ! NOTE: Threshold radii are unused, consider removing


  !-----------------------------------------------------------------------------
  ! *** Parameters for polynomial fits of organics ***
  !-----------------------------------------------------------------------------
  REAL(wp), PUBLIC, PARAMETER :: socfac(3) = [-4.8586_wp, -0.33_wp, -0.01515_wp] !< !Three polynomials for third order polynomial fit for the solubility of organic matter [unitless] ! See article: https://agupubs.onlinelibrary.wiley.com/doi/10.1029/95GL03810



  !-----------------------------------------------------------------------------
  ! *** Type specific physical constants ***
  !-----------------------------------------------------------------------------
  REAL(wp), PUBLIC :: dh2so4,        &  !< Density of H2SO4     [g cm-3]
                      ddust,         &  !< Density of dust      [g cm-3]
                      dbc,           &  !< Density of BC        [g cm-3]
                      dnacl,         &  !< Density of NaCl      [g cm-3]
                      dna2so4,       &  !< Density of Na2SO4    [g cm-3]
                      dnahso4,       &  !< Density of NaHSO4    [g cm-3]
                      dh2o,          &  !< Density of H2O       [g cm-3]
                      doc,           &  !< Density of oc        [g cm-3] (dissolved organic carbon)
                      dnh4hso4,      &  !< Density of H2SO4     [g cm-3]
                      dnh42so4          !< Density of (NH4)2SO4 [g cm-3]

  REAL(wp), PUBLIC :: wh2so4,     &  !< Molecular weight of H2SO4     [g mol-1]
                      wdust,      &  !< Molecular weight of dust     [g mol-1]
                      wh2o,       &  !< Molecular weight of H2O       [g mol-1]
                      wso4,       &  !< Molecular weight of SO4       [g mol-1]
                      wso2,       &  !< Molecular weight of SO2       [g mol-1]
                      wna,        &  !< Atomic    weight of Na        [g mol-1]
                      wcl,        &  !< Atomic    weight of Cl        [g mol-1]
                      wbc,        &  !< Molecular weight of BC        [g mol-1]
                      woc,        &  !< Molecular weight of OC        [g mol-1]
                      wnacl,      &  !< Molecular weight of NaCl      [g mol-1]
                      wna2so4,    &  !< Molecular weight of Na2SO4    [g mol-1]
                      wnahso4,    &  !< Molecular weight of NaHSO4    [g mol-1]
                      wnh4hso4,   &  !< Molecular weight of H2SO4     [g mol-1]
                      wnh42so4       !< Molecular weight of (NH4)2SO4 [g mol-1]

  REAL(wp), PUBLIC :: ion_h2so4,     &  !< Number of dissociating ions in H2SO4     [unitless]
                      ion_nh4hso4,   &  !< Number of dissociating ions in H2SO4     [unitless]
                      ion_nh42so4,   &  !< Number of dissociating ions in H2SO4     [unitless]
                      ion_oc,        &  !< Number of dissociating ions in OC        [unitless]
                      ion_bc,        &  !< Number of dissociating ions in BC        [unitless]
                      ion_dust,      &  !< Number of dissociating ions in dust      [unitless]
                      ion_nacl          !< Number of dissociating ions in NaCl      [unitless]


  !-----------------------------------------------------------------------------
  ! *** Packaging the aerosol densities ***
  !-----------------------------------------------------------------------------
  REAL(wp), PUBLIC :: aer_densities(7)  !< = [g cm-3] [dh2so4, dnh4hso4, dnh42so4, doc, dbc, ddust, dnacl ]     !< aerosol densities = [h2so4, (nh4)hso4, (nh4)2so4,  OC,  BC,  dust, seasalt]
  REAL(wp), PUBLIC :: aer_weights(7)    !< [g mol-1]
  REAL(wp), PUBLIC :: aer_ions(7)       !< ? ! Number of dissociating ions in soluble components


  !-----------------------------------------------------------------------------
  ! *** Organic matter reference tables ***
  !-----------------------------------------------------------------------------

  !-------------------------------------
  ! Polynomal fitting parameters
  !-------------------------------------
  ! Solubility parameters for organic matter:
  ! [-4.8586,    -0.33, -0.01515]     !< cis-pinonic/phtalic
  ! [ -1.828,  -0.1298, -0.00576]     !< succinic
  ! [ 0.5734,  -0.0735, -0.00327]     !< glutaric
  ! [-2.2238,  -0.3479,  -0.0151]     !< oxalic acid
  ! [ 1.5955, -0.05448,  -0.0028]     !< malonic acid
  ! [-3.4573,  -0.1739, -0.00805]     !< adipic acid
  ! [ -2.229,   -0.697,  -0.0313]     !< hypothetical
  ! [ -1000.,   -1000.,   -1000.]     !< unsoluble

  !-------------------------------------
  ! Densities and molar weights
  !-------------------------------------
  !
  !  species        M            density(g/cm3)     mol/cm3
  !  phtalic acid   woc=166.     doc=1.593          0.0096
  !  cis-pinon acid woc=200.     doc=0.786          0.0039
  !  succinic acid  woc=118.     doc=1.572          0.0133
  !  glutaric acid  woc=132.     doc=1.424          0.0108
  !  oxalic acid    woc= 90.     doc=1.650          0.0183
  !  malonic acid   woc=104.     doc=1.619          0.0156
  !  adipic acid    woc=146.     doc=1.560          0.0107


  !-------------------------------------
  ! Set SUBROUTINEs PUBLIC/PRIVATE
  PUBLIC :: set_default_chemistry_constants, set_ukca_chemistry_constants
  ! PRIVATE ::


  !-----------------------------------------------------------------------------
  CONTAINS
  !-----------------------------------------------------------------------------


  !-----------------------------------------------------------------------------
  !> This subroutine sets the default chemistry constants
  SUBROUTINE set_default_chemistry_constants

    CHARACTER(len=*), PARAMETER :: routine_name = 'set_default_chemistry_constants'

    !-----------------------------------
    ! Type specific physical constants
    !-----------------------------------
    ! setting the densities
    dh2so4   = 1.841_wp
    ddust    = 2.650_wp
    dbc      = 2.0_wp
    dnacl    = 2.165_wp
    dna2so4  = 2.68_wp
    dnahso4  = 2.435_wp
    dh2o     = 1.0_wp
    doc      = 0.786_wp
    dnh4hso4 = 1.76_wp
    dnh42so4 = 1.77_wp

    ! setting the weights
    wh2so4   = 98.0734_wp
    wh2o     = 18.0_wp
    wso4     = 96.0576_wp
    wso2     = 64.0_wp
    wna      = 22.99_wp
    wcl      = 35.453_wp
    wnacl    = 58.443_wp
    wna2so4  = 142.0376_wp
    wnahso4  = 120.0555_wp
    wnh4hso4 = 115.0_wp
    wnh42so4 = 132.16_wp
    woc      = 16.80_wp
    wbc      = 120.0_wp
    wdust    = 100.0_wp

    ion_h2so4   = 1.88 !copied from met office UM
    ion_nh4hso4 = 3.0 !TODO: unknown values - ask jamie about these, for now I've just copied ion_h2so4
    ion_nh42so4 = 2.0 !TODO: unknown values - ask jamie about these, for now I've just copied ion_h2so4
    ion_oc      = 0.0 !copied from met office UM
    ion_bc      = 0.0  !copied from met office UM
    ion_dust    = 2.23 !copied from met office UM
    ion_nacl    = 0.06 !copied from met office UM

    !-----------------------------------
    ! Packaging the aerosol densities
    !-----------------------------------
    aer_densities(:) = [dh2so4, dnh4hso4, dnh42so4, doc, dbc, ddust, dnacl ] !< aerosol densities: (h2so4, (nh4)hso4, (nh4)2so4,  OC,  BC,  dust, seasalt)

    aer_weights(:) = [wh2so4, wnh4hso4, wnh42so4, woc, wbc, wdust, wnacl ]

    aer_ions(:) = [ion_h2so4, ion_nh4hso4, ion_nh42so4, ion_oc, ion_bc, ion_dust, ion_nacl ]


    RETURN
  END SUBROUTINE set_default_chemistry_constants


  !-----------------------------------------------------------------------------
  !> This subroutine sets the ukca chemistry constants
  ! N.B., for these values to be correct, in your rose suite:
  ! 1 - l_fix_hygroscopicities_in = .TRUE.
  ! 2 - l_fix_nacl_density_in     = .TRUE.
  ! Also note that secondary organics (SO) are not included here.
  ! In the UM SO has the same chemistry as organic carbon (OC) and so SO is assigned to OC
  SUBROUTINE set_ukca_chemistry_constants

    CHARACTER(len=*), PARAMETER :: routine_name = 'set_ukca_chemistry_constants'

    !-----------------------------------
    ! Type specific physical constants
    !-----------------------------------
    ! setting the densities
    dh2so4   = 1.769_wp
    ddust    = 2.650_wp
    dbc      = 1.5_wp
    !dnacl    = 1.6_wp ! if l_fix_nacl_density_in = .FALSE.
    dnacl    = 2.165_wp ! if l_fix_nacl_density_in = .TRUE.
    dna2so4  = 2.68_wp
    dnahso4  = 2.435_wp
    dh2o     = 1.0_wp
    doc      = 1.5_wp
    dnh4hso4 = 1.76_wp
    dnh42so4 = 1.77_wp

    ! setting the weights
    wh2so4   = 98.0_wp
    wh2o     = 18.0_wp
    wso4     = 96.0576_wp
    wso2     = 64.0_wp
    wna      = 22.99_wp
    wcl      = 35.453_wp
    wnacl    = 58.44_wp
    wna2so4  = 142.0376_wp
    wnahso4  = 120.0555_wp
    wnh4hso4 = 115.0_wp
    wnh42so4 = 132.16_wp
    woc      = 16.8_wp
    wdust    = 100.0_wp
    wbc      = 12.0_wp

    ion_h2so4   = 1.88 !copied from met office UM
    ion_nh4hso4 = 1.88 !TODO: unknown values - ask jamie about these, for now I've just copied ion_h2so4
    ion_nh42so4 = 1.88 !TODO: unknown values - ask jamie about these, for now I've just copied ion_h2so4
    ! ^ Jamie - not used in the UM, we can safely ignore. 
    ion_oc      = 0.06 !copied from met office UM
    ion_bc      = 0.0  !copied from met office UM
    ion_dust    = 0.0 !copied from met office UM
    ion_nacl    = 2.23 !copied from met office UM

    !-----------------------------------
    ! Packaging the aerosol densities
    !-----------------------------------
    aer_densities(:) = [dh2so4, dnh4hso4, dnh42so4, doc, dbc, ddust, dnacl ] !< aerosol densities: (h2so4, (nh4)hso4, (nh4)2so4,  OC,  BC,  dust, seasalt)

    aer_weights(:) = [wh2so4, wnh4hso4, wnh42so4, woc, wbc, wdust, wnacl ]

    aer_ions(:) = [ion_h2so4, ion_nh4hso4, ion_nh42so4, ion_oc, ion_bc, ion_dust, ion_nacl ]

    RETURN
  END SUBROUTINE set_ukca_chemistry_constants


  !-----------------------------------------------------------------------------
  !> This subroutine sets the echam chemistry constants
  SUBROUTINE set_echam_chemistry_constants

    CHARACTER(len=*), PARAMETER :: routine_name = 'set_echam_chemistry_constants'

    !-----------------------------------
    ! Type specific physical constants
    !-----------------------------------
    ! setting the densities
    dh2so4   = 1.841_wp
    ddust    = 2.650_wp
    dbc      = 1.800_wp
    dnacl    = 2.165_wp
    dna2so4  = 2.680_wp
    dnahso4  = 2.435_wp
    dh2o     = 1.000_wp
    doc      = 1.300_wp
    dnh4hso4 = 1.760_wp  !NOTE: echam does not have this species, so we set it to the same as dnh4hso4 in set_default_chemistry_constants
    dnh42so4 = 1.770_wp  !NOTE: echam does not have this species, so we set it to the same as dnh42so4 in set_default_chemistry_constants

    ! setting the weights
    wh2so4   =  98.0734_wp
    wh2o     =  18.0000_wp
    wso4     =  96.0576_wp
    wso2     =  64.0000_wp
    wna      =  22.9900_wp
    wcl      =  35.4530_wp
    wnacl    =  58.4430_wp
    wna2so4  = 142.0376_wp
    wnahso4  = 120.0555_wp
    wnh4hso4 = 115.0000_wp   !NOTE: echam does not have this species, so we set it to the same as wnh4hso4 in set_default_chemistry_constants
    wnh42so4 = 132.1600_wp  !NOTE: echam does not have this species, so we set it to the same as wnh42so4 in set_default_chemistry_constants

    ion_h2so4   = 1.88 !copied from met office UM !WARNING: these need to be found in ECHAM and put in here
    ion_nh4hso4 = 1.88 !TODO: unknown values - ask jamie about these, for now I've just copied ion_h2so4
    ion_nh42so4 = 1.88 !TODO: unknown values - ask jamie about these, for now I've just copied ion_h2so4
    ion_oc      = 0.0  !copied from met office UM
    ion_bc      = 0.0  !copied from met office UM
    ion_dust    = 2.23 !copied from met office UM
    ion_nacl    = 0.06 !copied from met office UM

    !-----------------------------------
    ! Packaging the aerosol densities
    !-----------------------------------
    aer_densities(:) = [dh2so4, dnh4hso4, dnh42so4, doc, dbc, ddust, dnacl ] !< aerosol densities: (h2so4, (nh4)hso4, (nh4)2so4,  OC,  BC,  dust, seasalt)

    aer_weights(:) = [wh2so4, wnh4hso4, wnh42so4, woc, wbc, wdust, wnacl ]

    aer_ions(:) = [ion_h2so4, ion_nh4hso4, ion_nh42so4, ion_oc, ion_bc, ion_dust, ion_nacl ]

    error stop 'fill in masses and ions from ECHAM, this is a TODO'

    RETURN
  END SUBROUTINE set_echam_chemistry_constants



END MODULE mo_parsec_m7par

