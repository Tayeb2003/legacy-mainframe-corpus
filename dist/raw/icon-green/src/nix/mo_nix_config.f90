! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!> Swiss snow cover scheme NIX (i.e. latin for snow)
!  Module: configuration setup for Swiss multi-layer snow scheme NIX

MODULE mo_nix_config

  USE mo_kind,               ONLY: wp,i8
  USE mo_io_units,           ONLY: filename_max
  USE mo_impl_constants,     ONLY: MAX_CHAR_LENGTH
  USE mo_time_config,        ONLY: time_config
  USE mtime,                 ONLY: timedelta, event, getPTStringFromMS, MAX_TIMEDELTA_STR_LEN, MAX_DATETIME_STR_LEN, &
    &                              newTimedelta, newEvent


  IMPLICIT NONE

  PUBLIC                                                  ! All switches and variables in this module are public

  !<--------------------------------------------------------------------------
  !
  ! Basic configuration setup for the Swiss multi-layer snow cover scheme (NIX)
  !
  !>--------------------------------------------------------------------------

  ! General setup

  LOGICAL :: lnix            ! > run with the Swiss multi-layer snow model NIX
  !$ACC DECLARE CREATE(lnix)

  INTEGER :: nlev_sn         ! > run with this amount of layers
  !$ACC DECLARE CREATE(nlev_sn)

  INTEGER :: itype_nix_start ! > initiation 1: hard cold start; 2: soft cold start 3: warm start, 4: warm start with applying IAU snow increments
  INTEGER :: itype_nix_alb   ! > snow albedo 0: albedo externally set (TERRA); 1: internal albedo (NIX)

  REAL (KIND = wp) ::  &

             min_height_layer     , &   ! > minimum layer thickness, snow layer below this threshold get aggregated
             max_height_layer     , &   ! > maximum layer thickness
             snow_analysis_max_hs       ! > maximum snow height to be allowed correction by snow analysis

  LOGICAL :: ldebug_nix                 ! > debug switch for nix, enabling warning messages

  ! Tuning parameter
  REAL (KIND = wp) :: &

             tune_a_eta  , &         ! tuning for settling parameterization (viscosity)
             tune_b_eta  , &
             tune_c_eta  , &
             tune_eta_0

  REAL (KIND = wp) :: &
             rho_hn_min  , &         ! minimum value of new snow density
             rho_hn_max              ! maximum value of new snow density

    REAL (KIND = wp) :: &
             alpha_sn_min  , &       ! minimum value of snow albedo
             alpha_sn_max            ! maximum value of snow albedo

    INTEGER :: &
             new_snow_period  , &    ! new snow period to follow new snow accumulation
             new_snow_subperiod      ! temporal resolution of new_snow_period: new_snow_period / new_snow_subperiod should be smaller than ke_snow

  CONTAINS

 !>-----------------------------------------------------------------------------------
 !
 ! Further configurations of the Swiss multi-layer snow scheme NIX
 !
 !<-----------------------------------------------------------------------------------

 !     - Note: Currently non required add function configure_nix() here if needed

END MODULE mo_nix_config
