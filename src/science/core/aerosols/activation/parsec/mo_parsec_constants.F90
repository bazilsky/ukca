! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: holds constants, ensuring consistency
!               throughout code.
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
MODULE mo_parsec_constants

    USE mo_parsec_kind, ONLY: wp

    IMPLICIT NONE


    !-----------------------------------
    ! Other constants
    REAL(wp), PARAMETER, PUBLIC :: nonsense = -999.999_wp ! dummy nonsense value


    !-----------------------------------
    ! Mathematical constants
    !REAL(wp), PARAMETER, PUBLIC :: pi       = 3.1415926_wp            !< pi
    ! below matches UM - add switch later
    REAL(wp), PARAMETER, PUBLIC :: pi       = 3.14159265358979323846_wp            !< pi
    REAL(wp), PARAMETER, PUBLIC :: dpi      = 2.0_wp*pi                !< 2pi
    REAL(wp), PARAMETER, PUBLIC :: pi43     = (4.0_wp/3.0_wp)*pi        !< 4pi/3
    REAL(wp), PARAMETER, PUBLIC :: inv_pi43 = 3.0_wp/(4.0_wp*pi)        !< 3/4pi
    REAL(wp), PARAMETER, PUBLIC :: sqrt2    = sqrt(2.0_wp)             !< sqrt(2)


    !-----------------------------------
    ! Thermodynamics constants
    !REAL(wp), PARAMETER, PUBLIC :: rgas     = 8.3144_wp     !< Universal gas constant in [J mol-1 K-1]
    ! below matches UM - add switch later
    REAL(wp), PARAMETER, PUBLIC :: rgas     = 8.314_wp     !< Universal gas constant in [J mol-1 K-1]
    REAL(wp), PARAMETER, PUBLIC :: T00      = 273.15_wp     !< Triple point of water [K]
    REAL(wp), PARAMETER, PUBLIC :: epsilon  = 0.622_wp      !< R_a/R_v (approx) [Dimensionless]
    !REAL(wp), PARAMETER, PUBLIC :: ca       = 1004.6_wp     !< Heat capacity of dry air, at constant pressure [J kg-1 K-1]
    ! below matches UM - add switch later
    REAL(wp), PARAMETER, PUBLIC :: ca       = 1004.67_wp     !< Heat capacity of dry air, at constant pressure [J kg-1 K-1]
    !REAL(wp), PARAMETER, PUBLIC :: Le       = 2.5e6_wp      !< Latent heat of vaporization at 0degC [J kg-1]
    ! below matches UM - add switch later
    REAL(wp), PARAMETER, PUBLIC :: Le       = 2.501e6_wp      !< Latent heat of vaporization at 0degC [J kg-1]

    REAL(wp), PARAMETER, PUBLIC :: R_v = 461.5               !< (water vapor specific gas constant) [J kg-1 K-1]

    !-----------------------------------
    ! Physical constants
    REAL(wp), PARAMETER, PUBLIC :: air_molecule_diameter = 3.673e-10_wp !< Air molecule diameter [m]
    REAL(wp), PARAMETER, PUBLIC :: air_weight = 28.966_wp               !< Molecular weight of air [g mol-1]
    REAL(wp), PARAMETER, PUBLIC :: eta0       = 1.818e-4_wp             !< Constant of dynamic viscosity of air [g cm-1 s-1]
    REAL(wp), PARAMETER, PUBLIC :: p0         = 101325.0_wp             !< Pressure at surface [Pa]
    REAL(wp), PARAMETER, PUBLIC :: g          = 9.80665_wp              !< Gravity [m s-2]
    REAL(wp), PARAMETER, PUBLIC :: avo        = 6.022e23_wp             !< Avogadro constant [mol-1]
    REAL(wp), PARAMETER, PUBLIC :: rhow       = 1000.0_wp                !< Density of water, in [kg m-3]. Note: different units to `rhoa`.
    REAL(wp), PARAMETER, PUBLIC :: charge     = 1.6e-19_wp              !< Electron charge [C], [Coulombs]


    !-----------------------------------
    ! Radiation constants
    REAL(wp), PARAMETER, PUBLIC :: refractive_index = 1.33_wp   !< Refractive index. See WCP 1986. *A preliminary cloudless standard
                                                                !! atmospheres for radiation computation*
                                                                !! https://cir.nii.ac.jp/crid/1570009749995685376
    REAL(wp), PARAMETER, PUBLIC :: asm = 0.85_wp                !< Kravitz 2014, asymmetry parameter [dimensionless]


    !-----------------------------------
    ! droplet growth constants
    REAL(wp), PARAMETER, PUBLIC :: rcmin    = 10e-6_wp      !< Minimum impactor size for autoconversion (moved from subroutine coalesc) [m] !TODO: add documentation for where this comes from
    REAL(wp), PARAMETER, PUBLIC :: rd_activ = 1e-6_wp       !< Wet size criterium [m] for activation


    !-----------------------------------
    ! Other
    !REAL(wp), PARAMETER, PUBLIC :: xma  = 28.9644_wp        !< Molecular mass of air, [g mol-1]
    ! below matches UM - add switch later
    REAL(wp), PARAMETER, PUBLIC :: xma  = 28.97_wp        !< Molecular mass of air, [g mol-1]
    !REAL(wp), PARAMETER, PUBLIC :: xmw  = 18.016_wp         !< Molecular mass of water, [g mol-1]
    ! below matches UM - add switch later
    REAL(wp), PARAMETER, PUBLIC :: xmw  = 18.0154_wp         !< Molecular mass of water, [g mol-1]
    REAL(wp), PARAMETER, PUBLIC :: Ra_const = (rgas/xma) * 1.0e3_wp     !< Specific gas constant for air, in [J kg-1 K-1]

    REAL(wp), PARAMETER, PUBLIC :: neutral_pH = 7.0_wp      !< Neutral pH value
    

    !-----------------------------------
    ! kohler
    REAL(wp), PARAMETER, PUBLIC :: facci = ( (2.0_wp*xmw)/(rgas*rhow) ) * 1e-6_wp ! Declared constant, to save calculations later on


END MODULE mo_parsec_constants
