! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!> Swiss snow cover scheme NIX (i.e. latin for snow)
!  Module: functions describing the surface-atmosphere mass and energy exchange

! ------------------------------------------------------------------------------
! Begin of module mo_nix_meteo_util
! ------------------------------------------------------------------------------

MODULE mo_nix_meteo_util

  USE mo_kind,                    ONLY: wp
  USE mo_physical_constants,      ONLY: rho_w   => rhoh2o  , & ! density if liquid water
                                        b3      => t3      , & ! [K] Triple point of water at 611hPa
                                        rdv                , &
                                        o_m_rdv            , &
                                        r_d     => rd      , & ! gas constant for dry air
                                        rvd_m_o => vtmpc1  , & ! r_v/r_d - 1
                                        lh_v    => alv     , & ! latent heat of vapourization [J/kg]
                                        lh_s    => als     , & ! latent heat of sublimation   [J/kg]
                                        cp_d    => cpd         ! specific heat of dry air at constant press
  USE mo_lookup_tables_constants, ONLY: &
      & b1 => c1es, b2w => c3les, b2i => c3ies , b4w => c4les, b4i => c4ies

  USE mo_nix_types,               ONLY: t_nix_t

  USE mo_nix_config,              ONLY: itype_nix_alb, alpha_sn_min, alpha_sn_max
  USE mo_nix_snow_util,           ONLY: calc_rho


! ------------------------------------------------------------------------------
! DECLARATIONS
! ------------------------------------------------------------------------------

IMPLICIT NONE

PRIVATE

!------------------------------------------------------------------------------
! Anything public?
!------------------------------------------------------------------------------

PUBLIC :: calculate_energy_fluxes
PUBLIC :: calculate_shortwave_absorption

CONTAINS

! =============================================================================
! + Begin subroutine: calculate_turbulent_fluxes
! ============================================================================

  SUBROUTINE calculate_energy_fluxes(nvec, ivstart, ivend, nix_state_t, &
                                     run_mask, soil_flux              , &
                                     soil_thermal_cond                , &
                                     soil_temp                        , &
                                     t0, t1, q1, uv                   , &
                                     ps, dt, t_snred                  , &
                                     lacc, acc_async_queue)

    ! Subroutine arguments
    INTEGER, INTENT(IN) :: &
                nvec               , & ! < array dimensions
                ivstart            , & ! < start index for computations in the parallel program
                ivend                  ! < end index for computations in the parallel program

    TYPE(t_nix_t), INTENT(INOUT) :: &
                nix_state_t            ! < NIX fields

    LOGICAL, DIMENSION(nvec), INTENT(IN):: &
                run_mask               ! < Mask whether or not to run

    REAL (KIND = wp), DIMENSION(nvec), INTENT(INOUT) :: &
                soil_flux              ! < soil heat flux, positive = upward [W/m2]

    REAL (KIND = wp), DIMENSION(nvec), INTENT(IN) :: &
                soil_thermal_cond  , & ! < soil thermal conductance (conductivity / length) [W/m2/K]
                soil_temp          , & ! < soil temperature [K]
                t0                 , & ! < ground temperature [K]
                t1                 , & ! < "potential" air temperature (note: reduced to surface level) [K]
                q1                 , & ! < specific humidity, atmospheric value [kg/kg]
                uv                 , & ! < wind speed [m/s]
                ps                     ! < surface pressure [Pa]

    REAL (KIND = wp), INTENT(IN) :: &
                dt                     ! < time step [s]

    REAL (KIND = wp), DIMENSION(nvec), INTENT(IN), OPTIONAL :: &
                t_snred                ! < Snow temperature offset for calculating evaporation [K].

    LOGICAL, INTENT(IN) :: lacc            ! OpenACC flag
    INTEGER, INTENT(IN) :: acc_async_queue ! OpenACC queue number

    ! Local variables
    INTEGER :: i                           ! loop index in x-direction
    LOGICAL, PARAMETER :: use_flux_limiter = .TRUE.

    ! Local arrays, vectors and scalars
    REAL (KIND = wp) :: &
                e_s                , & ! < saturation water pressure
                t_v                , & ! < virtual temperature
                q0                 , & ! < surface specific humidity [kg/kg]
                rho_atm            , & ! < density of atmosphere [kg/m3]
                low_uv             , & ! < lower limit of windspeed [m/s]
                zlh                    ! < latent heat of evaporation / sublimation, depending on surface state

    REAL (KIND = wp) :: &
                b2iw               , & ! < Supporting coefficient for calculating saturation vapour pressure
                b4iw               , & ! < Supporting coefficient for calculating saturation vapour pressure
                b234iw             , & ! < Supporting coefficient for calculating saturation vapour pressure
                ztss                   ! < Snow surface temperature to use in LHF calculation [K]


    ! ------------------------------------------------------------------------------
    ! + Calculate turbulent fluxes
    ! ------------------------------------------------------------------------------

      !$ACC DATA PRESENT(ivend) ASYNC(acc_async_queue) IF(lacc)
      !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(acc_async_queue) IF(lacc)
      !$ACC LOOP GANG VECTOR PRIVATE(e_s, t_v, q0, rho_atm, low_uv, zlh, b2iw, b4iw, b234iw, ztss)
      DO i=ivstart, ivend

        IF (nix_state_t%top_sn_t(i) .EQ. 0 .OR. (.NOT. run_mask(i))) THEN
          nix_state_t%lhflx_sn_t(i) = 0._wp
          nix_state_t%shflx_sn_t(i) = 0._wp
          nix_state_t%qhflx_sn_t(i) = 0._wp
          soil_flux(i) = 0._wp
          nix_state_t%dq_sn_t(i) = 0._wp
          CYCLE
        ENDIF

        ! -------------------------
        ! + Some pre-calculations
        ! -------------------------


        ! 1. Calculate specific humidity at saturation pressure:

        ! Set snow surface temperature.
        ztss = nix_state_t%t_sn_sfc_t(i)

        ! Taken from: sfc_terra_evap.f90, subroutine calc_evapotranspiration
        b2iw = MERGE(b2w, b2i, nix_state_t%theta_w_sn_t(i,nix_state_t%top_sn_t(i)) .GE. 1E-4_wp)
        b4iw = MERGE(b4w, b4i, nix_state_t%theta_w_sn_t(i,nix_state_t%top_sn_t(i)) .GE. 1E-4_wp)
        b234iw = b2iw*(b3 - b4iw)

        ! Saturation water vapour pressure over ice or water depending on temperature ztss
        e_s = b1*EXP(b2iw*(ztss - b3)/(ztss - b4iw))
        ! Specific humidity at saturation pressure (depending on the saturation water
        !  vapour pressure e_s and the air pressure ps)
        q0 = rdv * e_s / (ps(i) - o_m_rdv * e_s)


        ! 2. Air density:

        ! Virtual temperature
        t_v = t0(i) * (1.0_wp + rvd_m_o * q0)
        ! Density of atmosphere
        rho_atm = ps(i) / (r_d * t_v)


        ! 3. Apply minimum wind speed criterion - i.e. there is always some exchange

        low_uv = MAX(0.1_wp, uv(i))


        ! -------------------------
        ! + Latent heat
        ! -------------------------
        IF (PRESENT(t_snred)) THEN
          ! For TERRA: apply snow temperature offset for calculating evaporation
          IF (t_snred(i) .GT. 0.0_wp) THEN
            ztss = ztss - t_snred(i)
            e_s = b1*EXP(b2iw*(ztss - b3)/(ztss - b4iw))
            q0 = rdv * e_s / (ps(i) - o_m_rdv * e_s)
          ENDIF
        ENDIF

        nix_state_t%dq_sn_t(i) = (q1(i) - q0)
        nix_state_t%qhflx_sn_t(i) = nix_state_t%tch_sn_t(i) * low_uv * rho_atm * nix_state_t%dq_sn_t(i)
        ! Limit negative mass flux to available mass
        IF (nix_state_t%qhflx_sn_t(i) .LT. -(nix_state_t%swe_sn_t(i) * rho_w / dt)) THEN
          nix_state_t%qhflx_sn_t(i) = -(nix_state_t%swe_sn_t(i) * rho_w / dt)
        ENDIF
        ! Convert to energy
        zlh = MERGE(lh_v, lh_s, nix_state_t%theta_w_sn_t(i,nix_state_t%top_sn_t(i)) .GE. 1E-4_wp)
        nix_state_t%lhflx_sn_t(i) = nix_state_t%qhflx_sn_t(i) * zlh
        IF (use_flux_limiter) THEN
          ! Limit latent flux
          nix_state_t%lhflx_sn_t(i) = MIN( 150.0_wp, MAX(-150.0_wp,nix_state_t%lhflx_sn_t(i)) )
          nix_state_t%qhflx_sn_t(i) = nix_state_t%lhflx_sn_t(i) / zlh
          nix_state_t%dq_sn_t(i)    = nix_state_t%qhflx_sn_t(i) / (nix_state_t%tch_sn_t(i) * low_uv * rho_atm)
        ENDIF


        ! -------------------------
        ! + Sensible heat
        ! -------------------------

        nix_state_t%shflx_sn_t(i) = nix_state_t%tch_sn_t(i) * low_uv * rho_atm * cp_d * (t1(i) - nix_state_t%t_sn_sfc_t(i))

        IF (use_flux_limiter) THEN
          ! Limit sensible heat flux
          nix_state_t%shflx_sn_t(i) = MIN( 250.0_wp, MAX(-250.0_wp,nix_state_t%shflx_sn_t(i)) )
        ENDIF


        ! -------------------------
        ! + Soil heat flux
        ! -------------------------

        ! soil_flux defined as positive = upward
        ! Notes: - in SNOWPACK, an averaging is done between the heat flux in the lowest snow layer and uppermost soil layer
        !          here, we calculate the "true" heat flux towards the lowest snow node (t_sn_n_t(i,1))
        !        - in SNOWPACK, shortwave absorption by the soil is subtracted from the heat flux. This is not done here.
        soil_flux(i) = soil_thermal_cond(i) * (soil_temp(i) - nix_state_t%t_sn_n_t(i,1))
        IF (use_flux_limiter) THEN
          soil_flux(i) = MAX(-100._wp, MIN(100._wp, soil_flux(i)))
        ENDIF

      END DO
      !$ACC END PARALLEL
      !$ACC END DATA

! =============================================================================
! - END subroutine: calculate_turbulent_fluxes
! ============================================================================

  END SUBROUTINE calculate_energy_fluxes


! =============================================================================
! + Begin subroutine: calculate_shortwave_absorption
! ============================================================================

  SUBROUTINE calculate_shortwave_absorption(nvec, ivstart, ivend, nix_state_t, run_mask, &
      &                                     sw_dn_t, dt, lacc, acc_async_queue)

    ! Subroutine arguments
    INTEGER, INTENT(IN)                          :: &
    !
                 nvec               , & ! < array dimensions
                 ivstart            , & ! < start index for computations in the parallel program
                 ivend                  ! < end index for computations in the parallel program

    TYPE(t_nix_t), INTENT(INOUT) :: &
                 nix_state_t            ! NIX fields

    LOGICAL, DIMENSION(nvec), INTENT(IN) :: &
                run_mask                ! < Mask whether or not to run

    REAL (KIND=wp), INTENT(IN), DIMENSION(nvec) :: &
                 sw_dn_t                ! Downward shortwave radiation [W/m2]

    REAL (KIND=wp), INTENT(IN)  :: &
                 dt

    LOGICAL, INTENT(IN) :: lacc            ! OpenACC flag
    INTEGER, INTENT(IN) :: acc_async_queue ! OpenACC queue number


    ! Local variables
    INTEGER :: &
                 i                  , & ! < loop index in x-direction
                 ksn                    ! < loop index in z-direction

    REAL (KIND=wp) :: &
                 rho_sn             , & ! < density of snow layer (kg/m3)
                 k_ext                  ! < extinction coeficient

    REAL (KIND=wp), DIMENSION(nvec) :: &
                 zswflx_sn_net_t        ! < net shortwave radiation [W/m2]

    REAL (KIND=wp), PARAMETER       :: &
                 tau_cold = 20._wp  , & ! < tau for cold conditions ( < -5C  ) in days
                 tau_warm = 10._wp  , & ! < tau for warm conditions (-5C - 0C) in days
                 tau_moist = 4._wp  , & ! < tau for melting conditions (> -0.1C) in days
                 alb_lw_fac = 3.75_wp   ! < factor to describe the decrease of albedo with liquid water at the surface

    ! ------------------------------------------------------------------------------
    ! + Calculate calculate_shortwave_absorption
    ! ------------------------------------------------------------------------------

    !$ACC DATA PRESENT(ivend) CREATE(zswflx_sn_net_t) ASYNC(acc_async_queue) IF(lacc)
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(acc_async_queue) IF(lacc)
    !$ACC LOOP GANG VECTOR PRIVATE(rho_sn, k_ext)
    DO i=ivstart,ivend

      IF (nix_state_t%top_sn_t(i) .EQ. 0 .OR. (.NOT. run_mask(i))) THEN
        IF (itype_nix_alb > 0) nix_state_t%alpha_sn_t(i) = alpha_sn_max
        CYCLE
      ENDIF

      ! -------------------------
      ! + Calaculate albedo
      ! -------------------------
      IF (itype_nix_alb > 0) THEN
        IF(nix_state_t%t_sn_sfc_t(i) .GE. 273.0_wp ) THEN
          nix_state_t%alpha_sn_t(i) = alpha_sn_min &
                                      + (nix_state_t%alpha_sn_t(i) - alpha_sn_min ) * exp( (-1.0_wp/(tau_moist*24.0_wp*3600.0_wp)) * dt )
        ELSEIF(nix_state_t%t_sn_sfc_t(i) .GE. 268.0_wp ) THEN
          nix_state_t%alpha_sn_t(i) = alpha_sn_min &
                                      + (nix_state_t%alpha_sn_t(i) - alpha_sn_min ) * exp( (-1.0_wp/(tau_warm*24.0_wp*3600.0_wp)) * dt )
        ELSE
          nix_state_t%alpha_sn_t(i) = alpha_sn_min &
                                      + (nix_state_t%alpha_sn_t(i) - alpha_sn_min ) * exp( (-1.0_wp/(tau_cold*24.0_wp*3600.0_wp)) * dt )
        ENDIF

        nix_state_t%alpha_sn_t(i) = MIN(alpha_sn_max, MAX(alpha_sn_min, nix_state_t%alpha_sn_t(i)))

        ! Add effect of liquid water
        IF (nix_state_t%top_sn_t(i) .GE. 1) THEN
          nix_state_t%alpha_sn_t(i) = nix_state_t%alpha_sn_t(i) - alb_lw_fac * nix_state_t%theta_w_sn_t(i,nix_state_t%top_sn_t(i))
          nix_state_t%alpha_sn_t(i) = MAX(nix_state_t%alpha_sn_t(i), 0.8_wp * alpha_sn_min)
        ENDIF
      ENDIF

      ! -------------------------
      ! + Calculate net. short-wave radiation
      ! -------------------------

      zswflx_sn_net_t(i) = sw_dn_t(i) * (1._wp - nix_state_t%alpha_sn_t(i))

      ! -------------------------
      ! + Calculate absorbed short-wave radiation
      ! -------------------------

      nix_state_t%swflx_sn_abs_t(i,:) = 0.0_wp
      !$ACC LOOP SEQ
      tbloop: DO ksn = nix_state_t%top_sn_t(i), 1, -1

                rho_sn              = calc_rho(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn))
                k_ext               = ( rho_sn / 3.0_wp ) + 50.0_wp
                nix_state_t%swflx_sn_abs_t(i,ksn) = zswflx_sn_net_t(i) * (1.0_wp - exp(-k_ext * nix_state_t%dzm_sn_t(i,ksn)))
                zswflx_sn_net_t(i)                = zswflx_sn_net_t(i) - nix_state_t%swflx_sn_abs_t(i,ksn)

                IF( zswflx_sn_net_t(i) .LE. 0.0_wp ) EXIT tbloop

              ENDDO tbloop


      ! Put the remaining energy into the bottom layer
      IF(zswflx_sn_net_t(i) .GT. 0.0_wp) THEN
        nix_state_t%swflx_sn_abs_t(i,1) = nix_state_t%swflx_sn_abs_t(i,1) + zswflx_sn_net_t(i)
      ENDIF

    ENDDO
    !$ACC END PARALLEL
    !$ACC END DATA

! =============================================================================
! - END subroutine: calculate_shortwave_absorption
! ============================================================================

  END SUBROUTINE calculate_shortwave_absorption


!------------------------------------------------------------------------------
! End of module mo_nix_meteo_util
!------------------------------------------------------------------------------

END MODULE mo_nix_meteo_util
