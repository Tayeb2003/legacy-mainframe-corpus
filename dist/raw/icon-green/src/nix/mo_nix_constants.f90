! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!> Swiss snow cover scheme NIX (i.e. latin for snow)
!  Module: declaring snow-related constants for NIX

! ------------------------------------------------------------------------------
! Begin of module mo_nix_constants
! ------------------------------------------------------------------------------

MODULE mo_nix_constants

  USE mo_kind,                    ONLY: wp

! ------------------------------------------------------------------------------
! DECLARATIONS
! ------------------------------------------------------------------------------

IMPLICIT NONE

PRIVATE

!------------------------------------------------------------------------------
! Anything public?
!------------------------------------------------------------------------------

PUBLIC :: rho_i
PUBLIC :: rho_a
PUBLIC :: theta_s
PUBLIC :: theta_r
PUBLIC :: e_snow
PUBLIC :: min_newsnow_layer
PUBLIC :: nix_glacier_baselayer
PUBLIC :: nix_glacier_baselayer_age
PUBLIC :: nix_max_snowheight

  ! 1. Physical constants  NOTE: a bunch of these already exists globally, but
  !                              might have slithly different values so double check and replace at some point
  ! -------------------------------------------------

  REAL  (KIND=wp), PARAMETER           ::  &

    rho_i                     = 917.0_wp                 , & ! > density of ice                 (kg/m**3)
    rho_a                     = 1.1_wp                   , & ! > density of air                 (kg/m**3)

    theta_s                   = 1.0_wp                   , & ! > Saturated Water Content, for now we say 1.0
    theta_r                   = 0.0_wp                   , & ! > Minimum amount of liquid water that will remain

    e_snow                    = 0.98_wp                  , & ! > Long-wave emissivity for snow

    min_newsnow_layer         = 0.002_wp                 , & ! > minimum new snow layer thickness, precipitation below this threshold
                                                             !   is kept in storage, until sufficient precipitation has accumulated to
                                                             !   build min_newsnow_layer (m)

    nix_glacier_baselayer     = 9._wp                    , & ! > The solid ice thickness base layer for glaciers         [m]
    nix_glacier_baselayer_age = 86400._wp*365._wp*10._wp , & ! > base layer age, set to 10 years (used for cold-starts)  [s]
    nix_max_snowheight        = 5._wp                        ! > Maximum snow height in NIX                              [m]
                                                             !   Notes:
                                                             !   Glacier tiles    : total column height is kept below:
                                                             !                      nix_glacier_baselayer + max_nix_snowheight
                                                             !   Non-glacier tiles: total column height is kept below:
                                                             !                      max_nix_snowheight
                                                             !   max_nix_snowheight is ideally lower than min_glacier_baselayer
                                                             !   for simulation domains containing glaciers. This ensures no
                                                             !   accidental re-classification (i.e., a glacier tile will
                                                             !   remain, and a non-glacier tile will not become a
                                                             !   glacier tile

    ! Constants used in ACC ROUTINEs need to be explicitly copied to device:
    !$ACC DECLARE COPYIN(rho_i)
    !$ACC DECLARE COPYIN(rho_a)
    !$ACC DECLARE COPYIN(nix_glacier_baselayer)

!------------------------------------------------------------------------------
! End of module mo_nix_constants
!------------------------------------------------------------------------------

END MODULE mo_nix_constants
