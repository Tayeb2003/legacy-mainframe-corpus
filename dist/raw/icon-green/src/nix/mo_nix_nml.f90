! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!> Swiss snow cover scheme NIX (i.e. latin for snow)
!  Module: Namelist for the Swiss multi-layer snow model NIX (MCH - SNOWPOLINO)
!
!  These Subroutines are called by control model and construct the
!  multi-layer snow model NIX

MODULE mo_nix_nml

  USE mo_kind,                ONLY: wp
  USE mo_namelist,            ONLY: position_nml, positioned, open_nml, close_nml
  USE mo_mpi,                 ONLY: my_process_is_stdio
  USE mo_io_units,            ONLY: nnml, nnml_output
  USE mo_master_control,      ONLY: use_restart_namelists
  USE mo_restart_nml_and_att, ONLY: open_tmpfile, store_and_close_namelist,  &
    &                               open_and_restore_namelist, close_tmpfile
  USE mo_nml_annotate,        ONLY: temp_defaults, temp_settings
!
  USE mo_nix_config,          ONLY: config_lnix                 => lnix                  , &
   &                                config_nlev_sn              => nlev_sn               , &
   &                                config_min_height_layer     => min_height_layer      , &
   &                                config_max_height_layer     => max_height_layer      , &
   &                                config_snow_analysis_max_hs => snow_analysis_max_hs  , &
   &                                config_itype_nix_start      => itype_nix_start       , &
   &                                config_itype_nix_alb        => itype_nix_alb         , &
   &                                config_ldebug_nix           => ldebug_nix            , &
!
   &                                config_tune_a_eta           => tune_a_eta            , &
   &                                config_tune_b_eta           => tune_b_eta            , &
   &                                config_tune_c_eta           => tune_c_eta            , &
   &                                config_tune_eta_0           => tune_eta_0            , &
!
   &                                config_rho_hn_min           => rho_hn_min            , &
   &                                config_rho_hn_max           => rho_hn_max            , &
!
   &                                config_alpha_sn_min         => alpha_sn_min          , &
   &                                config_alpha_sn_max         => alpha_sn_max          , &
!
   &                                config_new_snow_period      => new_snow_period       , &
   &                                config_new_snow_subperiod   => new_snow_subperiod

  IMPLICIT NONE

  PRIVATE
  PUBLIC :: read_nix_namelist

  !-----------------------------------
  ! namelist variables and parameters
  !-----------------------------------

  LOGICAL  :: lnix                             ! > use Swiss multi-layer snow scheme

  INTEGER  :: nlev_sn                          ! > maximum number of snow layers

  INTEGER  :: itype_nix_start                  ! > initiation 1: hard cold start; 2: soft cold start;
                                               !              3: warm start; 4: warm start + snow analysis;
  INTEGER  :: itype_nix_alb                    ! > snow albedo 0: albedo externally set (TERRA);
                                               !               1: internal albedo (NIX)

  REAL (KIND = wp) ::                   &
              max_height_layer        , &      ! > maximum height of snow layer
              min_height_layer        , &      ! > minimum height of snow layer
              snow_analysis_max_hs             ! > maximum snow height to be allowed correction by snow analysis

  LOGICAL :: ldebug_nix                        ! > debug switch for nix, enabling warning messages

  REAL (KIND = wp) :: &
             tune_a_eta               , &      ! > tuning for settling parameterization (viscosity)
             tune_b_eta               , &
             tune_c_eta               , &
             tune_eta_0

  REAL (KIND = wp) :: &                         ! > lower and upper limits of new snow density
             rho_hn_min               , &
             rho_hn_max

  REAL (KIND = wp) :: &                         ! > lower and upper limits of snow albedo
             alpha_sn_min             , &
             alpha_sn_max

  INTEGER :: &
             new_snow_period          , &       ! > new snow period to follow new snow accumulation: typical useful setting is 24
             new_snow_subperiod                 ! > temporal resolution of new_snow_period: new_snow_period / new_snow_subperiod should be smaller than ke_snow: typical useful setting is 6


  NAMELIST/nix_nml/ lnix                  , &
       &            nlev_sn               , &
       &            min_height_layer      , &
       &            max_height_layer      , &
       &            snow_analysis_max_hs  , &
       &            itype_nix_start       , &
       &            itype_nix_alb         , &
       &            ldebug_nix            , &
!
       &            tune_a_eta            , &       ! > tuning for settling parameterization (viscosity)
       &            tune_b_eta            , &
       &            tune_c_eta            , &
       &            tune_eta_0            , &
!
       &            rho_hn_min            , &
       &            rho_hn_max            , &
!
       &            alpha_sn_min          , &
       &            alpha_sn_max          , &
!
       &            new_snow_period       , &
       &            new_snow_subperiod


  CONTAINS


  ! --------------------------------------------------------------------------
  !
  ! Subroutine: read_nix_namelist
  !
  ! Purpose: This subroutine
  !          - read the namelist for the Swiss multi-layer snow model NIX
  !          - sets default values
  !
  ! @par Revision Hisory
  !   by Sascha Bellaire, MCH (2021-05-14) adapted from read_nwp_lnd_namelist
  !
  ! --------------------------------------------------------------------------

  SUBROUTINE read_nix_namelist( filename )

    CHARACTER(LEN=*), INTENT(IN) :: filename

    INTEGER :: istat, funit
    INTEGER :: iunit

    !-----------------------
    ! 1. default settings
    !-----------------------

    lnix             = .FALSE.      ! > if .TRUE. run with the Swiss snow cover scheme NIX.
                                    !   default to .FALSE.

    itype_nix_start  = 2            ! > initiate with soft cold start, i.e. use available fields from FG or ANA
    itype_nix_alb    = 1            ! > snow albedo type

    nlev_sn          = 10           ! > maximum number of snow layers

    min_height_layer = 0.01_wp      ! > minimum layer thickness
    max_height_layer = 0.10_wp      ! > maximum height/thickness of new snow layers                 (m)
    snow_analysis_max_hs = 0.40_wp  ! > maximum snow height to be allowed correction by snow analysis
    ldebug_nix       = .FALSE.      ! > debug switch for nix, enabling warning messages

    tune_a_eta       = 0.1_wp       ! > tuning for settling parameterization (viscosity)
    tune_b_eta       = 0.023_wp     !
    tune_c_eta       = 250.0_wp     !
    tune_eta_0       = 7.62237E6_wp

    rho_hn_min       = 100.0_wp     ! > lower limit of new snow density
    rho_hn_max       = 250.0_wp     ! > upper limit of new snow density

    alpha_sn_min     = 0.65_wp      ! > lower limit of new snow albedo
    alpha_sn_max     = 0.90_wp      ! > upper limit of new snow albedo

    new_snow_period  = 0            ! > new snow period to follow new snow accumulation (0 disables this, typical useful setting: 24)
    new_snow_subperiod = 0          ! > temporal resolution of new_snow_period: new_snow_period / new_snow_subperiod should be smaller than ke_snow (typical useful setting is 6)

    IF (my_process_is_stdio()) THEN
      iunit = temp_defaults()
      WRITE(iunit, nix_nml)   ! write defaults to temporary text file
    END IF

    !------------------------------------------------------------------
    ! 2. If this is a resumed integration, overwrite the defaults above
    !    by values used in the previous integration.
    !------------------------------------------------------------------

    IF (use_restart_namelists()) THEN
      funit = open_and_restore_namelist('nix_nml')
      READ(funit,NML=nix_nml)
      CALL close_tmpfile(funit)
    END IF

    !-------------------------------------------------------------------------
    ! 3. Read user's (new) specifications (Done so far by all MPI processes)
    !-------------------------------------------------------------------------

    CALL open_nml(TRIM(filename))
    CALL position_nml ('nix_nml', status=istat)

    SELECT CASE (istat)
    CASE (POSITIONED)
      READ (nnml, nix_nml)                                       ! overwrite default settings
      IF (my_process_is_stdio()) THEN
        iunit = temp_settings()
        WRITE(iunit, nix_nml)   ! write settings to temporary text file
      END IF
    END SELECT
    CALL close_nml

    !----------------------------------------------------
    ! 4. Sanity check (if necessary)
    !----------------------------------------------------



    !-----------------------
    ! 5. Fill the configuration state
    !-----------------------

      config_lnix                 = lnix
      !$ACC UPDATE DEVICE(config_lnix) ASYNC(1)
      config_nlev_sn              = nlev_sn
      !$ACC UPDATE DEVICE(config_nlev_sn) ASYNC(1)
      config_min_height_layer     = min_height_layer
      config_max_height_layer     = max_height_layer
      config_snow_analysis_max_hs = snow_analysis_max_hs
      config_itype_nix_start      = itype_nix_start
      config_itype_nix_alb        = itype_nix_alb
      config_ldebug_nix           = ldebug_nix
      config_tune_a_eta           = tune_a_eta
      config_tune_b_eta           = tune_b_eta
      config_tune_c_eta           = tune_c_eta
      config_tune_eta_0           = tune_eta_0
      config_rho_hn_min           = rho_hn_min
      config_rho_hn_max           = rho_hn_max
      config_alpha_sn_min         = alpha_sn_min
      config_alpha_sn_max         = alpha_sn_max
      config_new_snow_period      = new_snow_period
      config_new_snow_subperiod   = new_snow_subperiod


    !-----------------------------------------------------
    ! 6. Store the namelist for restart
    !-----------------------------------------------------

    IF(my_process_is_stdio())  THEN
      funit = open_tmpfile()
      WRITE(funit,NML=nix_nml)
      CALL store_and_close_namelist(funit, 'nix_nml')
    ENDIF

    !-------------------------------------------------------
    ! 7. write the contents of the namelist to an ASCII file
    !-------------------------------------------------------

    IF(my_process_is_stdio()) WRITE(nnml_output,nml=nix_nml)

  END SUBROUTINE read_nix_namelist


END MODULE mo_nix_nml
