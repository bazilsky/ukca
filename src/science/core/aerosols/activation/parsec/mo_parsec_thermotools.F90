! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: This module packages together various
!                              thermodynamic calculations for use elsewhere.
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
MODULE mo_parsec_thermotools

  USE mo_parsec_kind,             ONLY: wp
  USE mo_parsec_constants,        ONLY: T00, Le, p0, epsilon, xma, g, rgas

  IMPLICIT NONE

  !-------------------------------------
  PUBLIC :: tvirt, es, elet, diffusivity, conductivity, &
            water_vapor_mixing_ratio_env, init_binradiuslimits
  ! PRIVATE ::


  !-----------------------------------------------------------------------------
  CONTAINS
  !-----------------------------------------------------------------------------

  !FIXME
  !DGP: Important fixes in this routine required before use in UM. 
  !All constants must be harmonised to UM values/equations used by ARG.
  !Suggest switch, similar to UKCA Chem Switch

  !-----------------------------------------------------------------------------
  !> Initialises aerosol radius limits.
  PURE FUNCTION init_binradiuslimits(bin_radii_midpoints, num_bins) RESULT(radius_limits)
    INTEGER, INTENT(IN) :: num_bins        !< number of bins
    REAL(wp), INTENT(IN) :: bin_radii_midpoints(num_bins) !< bin radii midpoints [m]

    REAL(wp) :: radius_limits(num_bins+1)   !< radius limits [m]

    REAL(wp) :: diff1 !< half difference between midpoints of two adjacent bins
    INTEGER :: ja     !< index through aerosol bins

    ! Set first two limits manually
    diff1 = 0.5_wp * ( bin_radii_midpoints(2)-bin_radii_midpoints(1) )
    radius_limits(1) = bin_radii_midpoints(1)-diff1
    radius_limits(2) = bin_radii_midpoints(1)+diff1

    ! Set the rest
    DO ja=2,num_bins
      diff1 = bin_radii_midpoints(ja)-radius_limits(ja)
      radius_limits(ja+1) = bin_radii_midpoints(ja)+diff1
    END DO

    RETURN
  END FUNCTION init_binradiuslimits


  !-----------------------------------------------------------------------------
  !> Calculates the approximate water vapour mixing ratio in the environment,
  !! from the environment temperature and height above sea level.
  REAL(wp) ELEMENTAL FUNCTION water_vapor_mixing_ratio_env(h, T)
    REAL(wp), INTENT(IN) :: h           !< height above sea level [m]
    REAL(wp), INTENT(IN) :: T           !< environment temperature [K]

    REAL(wp) :: psi ! ??
    REAL(wp) :: penv          !< environment pressure [Pa]

    ! polynomial fit for psi
    psi = 1.028_wp - 1.537e-4_wp*h + (h**2)*5.378e-8_wp - (h**3)*7.222e-12_wp
    IF (psi .lt. 0.0_wp) THEN
      psi = 0.0_wp
    ELSE IF (psi .gt. 0.95_wp) THEN
      psi = 0.95_wp
    END IF

    ! calculate environment pressure
    penv = p0*exp(-g*xma/(rgas*T)*h/1000.0_wp)

    ! calculate water_vapor_mixing_ratio_env
    water_vapor_mixing_ratio_env = epsilon*psi*es(T) / penv

    RETURN
  END FUNCTION water_vapor_mixing_ratio_env
  !TODO: I have no idea where this comes from, it would be really good to document it


  !-----------------------------------------------------------------------------
  !> Calculates virtual temperature, from Pruppacher and Klett 2010 (2nd Ed.).
  PURE REAL(wp) ELEMENTAL FUNCTION tvirt(pt, pw)  !< virtual temperature [K]
    REAL(wp), INTENT(IN) :: pt          !< air temperature [K]
    REAL(wp), INTENT(IN) :: pw          !< vapour mixing ratio [g_h2o g_air-1)

    tvirt = pt*(1.0_wp + pw/epsilon) / (1.0_wp + pw)  !pruppacher and klett 4.41

    RETURN
  END FUNCTION tvirt


  !-----------------------------------------------------------------------------
  !> Calculates saturation water vapour pressure over water. Equation is from
  !! Lowe, P.R. and J.M. Ficke, 1974:
  !! The computation of saturation vapor pressure. Tech. Paper No. 4-74,
  !! Environmental Prediction Research Facility, Naval Postgraduate School,
  !! Monterey, CA, 27 pp.
  !! This is the calculation over water, Lowe and Ficke also provide
  !! an equation over ice which we do not include here. This is only valid in
  !! the range -50degC<T<+50degC
  PURE REAL(wp) ELEMENTAL FUNCTION es(pt) !< saturation water vapour pressure over liquid water [Pa]
    REAL(wp), INTENT(IN) :: pt            !< environment temperature [K]

    REAL(wp), PARAMETER ::  av0 = 6.107799961e0_wp, &
                            av1 = 4.436518521e-1_wp, &
                            av2 = 1.428945805e-2_wp, &
                            av3 = 2.650648471e-4_wp, &
                            av4 = 3.031240396e-6_wp, &
                            av5 = 2.034080948e-8_wp, &
                            av6 = 6.136820929e-11_wp
    REAL(wp) :: x

    !x = pt - T00 ! convert to [C] as required
    !es = 100.0_wp*(av0 + x*(av1 + x*(av2 + x*(av3 + x*(av4 + x*(av5 + av6*x))))))
    ! factor of 100.0 to convert from [mb] to [Pa]

    !Met Office UM (Bolton, 1980). Recommend switching to this as standard approach.
    !Will require a switch for this for each GCM if they are different, is an important parameter. 
    x = pt
    es = 611*exp(17.27*(x-273.15)/(x-35.85))

    RETURN
  END FUNCTION es


  !-----------------------------------------------------------------------------
  !> Calculates the latent heat of vapourization in [J kg-1]. From
  !! Pruppacher and Klett 2010 (2nd Ed.).
  PURE REAL(wp) ELEMENTAL FUNCTION elet(pt)       !< latent heat of vapourization in [J kg-1]
    REAL(wp), INTENT(IN) :: pt                    !< air temperature [K]

    !FIXME Le is defined as a calculated parameter in the dynamics routine. Suggest renaming.
    elet = Le*(T00/pt)**(0.167_wp + 3.65e-4_wp*pt)

    RETURN
  END FUNCTION elet


  !-----------------------------------------------------------------------------
  !> Calculates diffusivity of water vapour in air. Valid only between
  !! temperatures -40degC<T<40degC. From Pruppacher and Klett 2010 (2nd Ed.),
  !! See chapter 13, eqn13.3. This equation originally came from Hall and
  !! Pruppacher 1976, 'The Survival of Ice Particles Falling from Cirrus Clouds
  !! in Subsaturated Air'.
  !!
  !! note that this formulation differs slightly, as the factor 1e-4 converts
  !! from [cm2 s-1]->[m2 s-1].
  PURE REAL(wp) ELEMENTAL FUNCTION diffusivity(pt,pp) !< Diffusivity, in [m2 s-1]
    REAL(wp), INTENT(IN) :: pt                    !< air temperature [K]
    REAL(wp), INTENT(IN) :: pp                    !< pressure [Pa]

    diffusivity = 0.211e-4_wp * (p0/pp) * ((pt/T00)**1.94_wp)

    !! Here, p0 = 101325.0, pressure at surface [Pa]
    !! and T00 = 273.15, triple point of water [K]

    RETURN
  END FUNCTION diffusivity


  !-----------------------------------------------------------------------------
  !> Calculates heat conductivity of moist air, following Pruppacher and Klett
  !! (2010) (2nd Ed.). Original calculation from Beard and Pruppacher 1971: A
  !! Wind Tunnel Investigation of the Rate of Evaporation of Small Water Drops
  !! Falling at Terminal Velocity in Air.
  PURE REAL(wp) ELEMENTAL FUNCTION conductivity(pt) !< Heat conductivity of moist air, in [J m-1 s-1 K-1]
    REAL(wp), INTENT(IN) :: pt          !< air temperature [K]

    ! REAL(wp) :: molfrac_w               !< mol fraction of water [dimensionless]
    ! REAL(wp) :: ka                      !< Heat conductivity of dry air, in [J m-1 s-1 K-1]
    ! REAL(wp) :: kv                      !< Heat conductivity of vapour, in [J m-1 s-1 K-1]

    !-----------------------------------
    ! Here is an approximation to the full method given below, valid as long as
    ! the mixing ratio is small, as it is in typical atmospheric conditions.
    ! old version: conductivity = 4.1868_wp * (5.69_wp + 0.017_wp*(pt-T00))*1.e-3
    conductivity = 4.1868_wp * (1.04645_wp + 0.017_wp*pt)*1.e-3_wp
    !NOTE: T00 has been multiplied out here, and the 4.1868_wp is the factor to convert from calories to joules.

    RETURN

    !-----------------------------------
    ! For reference: this method is the 'complete' method to find the thermal diffusivity
    !-----------------------------------
    ! REAL(wp), INTENT(IN) :: pq          !< vapour mixing ratio [kg_h2o kg_air-1] (unused)
    ! mol fraction of water:
    ! molfrac_w = pq*(xma/xmw)
    !-----------------------------------
    ! Heat concductivity of dry air
    ! ka = (5.69_wp + 0.017_wp*(pt-T00))*1.e-5
    !-----------------------------------
    ! Heat Concductivity of vapour
    ! kv = (3.78_wp + 0.020_wp*(pt-T00))*1.e-5
    !-----------------------------------
    ! Heat Conductivity of moist air, and convert to [cal cm-1 s-1 K-1]->[J m-1 s-1 K-1]:
    ! conductivity = 4.1868_wp * 1.0e2 * ka*( 1.0_wp - (1.17_wp - 1.02_wp*kv/ka)*molfrac_w )
    !-----------------------------------

  END FUNCTION conductivity


END MODULE mo_parsec_thermotools


