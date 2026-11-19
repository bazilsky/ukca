! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt.
! *****************************COPYRIGHT*******************************
!
! Description:
!   Conservative first-order conversion of absorbing Particle X component
!   mass to its bleached component within each GLOMAP mode.
!
! Code Owner: Please refer to the UM file CodeOwners.txt
! This file belongs in section: UKCA

MODULE ukca_particle_x_bleach_mod

USE ukca_mode_setup, ONLY: nmodes, cp_x_dark, cp_x_light

IMPLICIT NONE

PRIVATE
PUBLIC :: ukca_particle_x_bleach

CONTAINS

SUBROUTINE ukca_particle_x_bleach( md, component, timestep, lifetime,          &
                                   bleached_amount )

IMPLICIT NONE

REAL, INTENT(IN OUT) :: md(:,:,:)
LOGICAL, INTENT(IN) :: component(:,:)
REAL, INTENT(IN) :: timestep
REAL, INTENT(IN) :: lifetime
REAL, OPTIONAL, INTENT(OUT) :: bleached_amount(:,:)

INTEGER :: imode
REAL :: bleach_fraction
REAL :: transfer(SIZE(md,DIM=1))

IF (PRESENT(bleached_amount)) bleached_amount(:,:) = 0.0
IF (timestep <= 0.0 .OR. lifetime <= 0.0) RETURN
IF (SIZE(md,DIM=2) < nmodes .OR. SIZE(md,DIM=3) < cp_x_light) RETURN
IF (SIZE(component,DIM=1) < nmodes .OR.                                        &
    SIZE(component,DIM=2) < cp_x_light) RETURN

bleach_fraction = 1.0 - EXP(-timestep / lifetime)

DO imode = 1, nmodes
  IF (component(imode,cp_x_dark) .AND. component(imode,cp_x_light)) THEN
    transfer(:) = MAX(md(:,imode,cp_x_dark),0.0) * bleach_fraction
    md(:,imode,cp_x_dark) = md(:,imode,cp_x_dark) - transfer(:)
    md(:,imode,cp_x_light) = md(:,imode,cp_x_light) + transfer(:)
    IF (PRESENT(bleached_amount))                                              &
      bleached_amount(:,imode) = transfer(:)
  END IF
END DO

END SUBROUTINE ukca_particle_x_bleach

END MODULE ukca_particle_x_bleach_mod
