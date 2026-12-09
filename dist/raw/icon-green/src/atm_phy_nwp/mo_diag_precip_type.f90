! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Precipitation type diagnostic.

MODULE mo_diag_precip_type

  USE mo_exception, ONLY: finish, message_text
  USE mo_kind, ONLY: wp
  USE mo_lookup_tables_constants, ONLY: c1es, c3les, c4les
  USE mo_physical_constants, ONLY: grav, tmelt
  USE mo_thdyn_functions, ONLY: sat_pres_ice
  USE mo_util_phys, ONLY: vap_pres

  IMPLICIT NONE

  PRIVATE

  PUBLIC :: compute_precip_type_field
  PUBLIC :: ptype_precip_amount_threshold

  CHARACTER(len=*), PARAMETER :: modname = 'mo_diag_precip_type'

  ! Categorical precipitation type codes. Values follow GRIB2 Code table 4.201
  ! where available; code 13 is a local extension for freezing rain on ground.
  INTEGER, PARAMETER :: ptype_no_precip               = 0
  INTEGER, PARAMETER :: ptype_rain                    = 1
  INTEGER, PARAMETER :: ptype_freezing_rain           = 3
  INTEGER, PARAMETER :: ptype_snow                    = 5
  INTEGER, PARAMETER :: ptype_wet_snow                = 6
  INTEGER, PARAMETER :: ptype_rain_snow_mixed         = 7
  INTEGER, PARAMETER :: ptype_ice_pellets             = 8
  INTEGER, PARAMETER :: ptype_graupel                 = 9
  INTEGER, PARAMETER :: ptype_hail                    = 10
  INTEGER, PARAMETER :: ptype_freezing_drizzle        = 12
  INTEGER, PARAMETER :: ptype_freezing_rain_on_ground = 13

  ! Hydrometeor-rate thresholds used to refine the thermodynamic core code.
  REAL(wp), PARAMETER :: ptype_rate_min            = 1.e-6_wp
  REAL(wp), PARAMETER :: ptype_dominant_fraction   = 0.70_wp
  REAL(wp), PARAMETER :: ptype_mix_fraction_min    = 0.20_wp
  REAL(wp), PARAMETER :: ptype_wet_snow_tw_min     = -0.5_wp
  REAL(wp), PARAMETER :: ptype_wet_snow_tw_max     = 1.0_wp

  ! Trace precipitation mask for interval-based ptype diagnosis.
  REAL(wp), PARAMETER :: ptype_trace_rate_threshold = 0.01_wp  ! kg m-2 h-1, equivalent to mm h-1
  REAL(wp), PARAMETER :: ptype_trace_amount_floor   = 1.e-6_wp ! kg m-2

  ! Thresholds for the vertical wet-bulb-energy and precipitation-generation
  ! layer diagnostic. The strict precip-generation and sublimation pass follows
  ! Birk et al. (2021), section 3e and Eq. (2).
  REAL(wp), PARAMETER :: precip_generation_rhi_threshold = 75._wp
  REAL(wp), PARAMETER :: precip_generation_min_depth     = 1000._wp
  REAL(wp), PARAMETER :: sublimation_min_depth           = 1500._wp
  REAL(wp), PARAMETER :: prob_ice_full_threshold         = -15._wp
  REAL(wp), PARAMETER :: prob_ice_zero_threshold         = -7._wp
  REAL(wp), PARAMETER :: small_area_threshold            = 2._wp
  REAL(wp), PARAMETER :: shallow_surface_refreezing      = 1._wp
  REAL(wp), PARAMETER :: ground_freezing_threshold       = -3._wp
  REAL(wp), PARAMETER :: vertical_cutoff_m               = 12000._wp ! start at first model level below this altitude
  ! Bourgouin (2000), Eq. (5), surface warm-layer thresholds for melting
  ! snow, also applied there to ice pellets reaching a surface warm layer.
  REAL(wp), PARAMETER :: ice_pellet_surface_melt_keep_max = 5.6_wp
  REAL(wp), PARAMETER :: ice_pellet_surface_melt_rain_min = 13.2_wp
  ! Bourgouin (2000), section 4c, tentative suppression of ice pellets for large
  ! surface-based refreezing energy where the area method favored ice pellets.
  REAL(wp), PARAMETER :: large_refreezing_snow_threshold  = 600._wp

  ! Regression coefficients from Birk et al. (2021), Eqs. (7)-(9), for
  ! freezing rain, ice pellets, and snow probabilities.
  REAL(wp), PARAMETER :: snow_probability_prefactor       = 1540._wp
  REAL(wp), PARAMETER :: snow_melting_energy_decay        = 0.29_wp
  REAL(wp), PARAMETER :: freezing_rain_refreeze_coeff     = -2.1_wp
  REAL(wp), PARAMETER :: freezing_rain_melt_coeff         = 0.2_wp
  REAL(wp), PARAMETER :: freezing_rain_intercept          = 458._wp
  REAL(wp), PARAMETER :: freezing_rain_low_melt_threshold = 5._wp

  REAL(wp), PARAMETER :: wetbulb_egger_joss_delta_weight = 0.5_wp
  REAL(wp), PARAMETER :: wetbulb_egger_joss_offset       = 0.6_wp
  REAL(wp), PARAMETER :: wetbulb_egger_joss_temp_scale   = 700._wp
  REAL(wp), PARAMETER :: wetbulb_egger_joss_output_scale = 0.1_wp
  REAL(wp), PARAMETER :: wetbulb_egger_joss_exp_scale    = 6400._wp
  REAL(wp), PARAMETER :: wetbulb_egger_joss_exp_slope    = 11.564_wp
  REAL(wp), PARAMETER :: wetbulb_egger_joss_exp_offset   = 1742._wp

  INTEGER, PARAMETER :: max_profile_levels = 256

CONTAINS

  PURE REAL(wp) FUNCTION ptype_precip_amount_threshold(interval_seconds) RESULT(threshold)
    REAL(wp), INTENT(IN) :: interval_seconds

    threshold = MAX(ptype_trace_amount_floor, &
      &             ptype_trace_rate_threshold*MAX(0._wp, interval_seconds)/3600._wp)
  END FUNCTION ptype_precip_amount_threshold

  !>
  !! Compute categorical precipitation type for one horizontal block.
  !!
  !! The core diagnostic classifies the column from wet-bulb-energy areas and
  !! precipitation-generation layers, then refines the result with available
  !! surface hydrometeor rates from the active microphysics scheme.
  !!
  !! The output field ptype uses the module ptype_* codes. tot_prec0 is the
  !! accumulated total precipitation at the previous ptype diagnosis.
  !! precip_amount_threshold is the interval-scaled trace precipitation amount
  !! below which ptype is diagnosed as no precipitation.
  SUBROUTINE compute_precip_type_field(nproma, nlev, istart, iend, temp, pres, qv, z_mc, z_ifc, &
    &                                  tot_prec, tot_prec0, ground_temp, rain_gsp_rate, &
    &                                  rain_con_rate, snow_gsp_rate, snow_con_rate, &
    &                                  graupel_gsp_rate, hail_gsp_rate, precip_amount_threshold, &
    &                                  ptype, lacc)

    CHARACTER(len=*), PARAMETER :: routine = modname//':compute_precip_type_field'

    INTEGER,  INTENT(IN)    :: nproma, nlev, istart, iend
    REAL(wp), INTENT(IN)    :: temp(nproma,nlev), pres(nproma,nlev), qv(nproma,nlev)
    REAL(wp), INTENT(IN)    :: z_mc(nproma,nlev)
    REAL(wp), INTENT(IN)    :: z_ifc(nproma,nlev+1)
    REAL(wp), INTENT(IN)    :: tot_prec(nproma), tot_prec0(nproma), ground_temp(nproma)
    REAL(wp), INTENT(IN)    :: rain_gsp_rate(nproma), rain_con_rate(nproma)
    REAL(wp), INTENT(IN)    :: snow_gsp_rate(nproma), snow_con_rate(nproma)
    REAL(wp), INTENT(IN)    :: graupel_gsp_rate(nproma), hail_gsp_rate(nproma)
    REAL(wp), INTENT(IN)    :: precip_amount_threshold
    INTEGER,  INTENT(INOUT) :: ptype(nproma)
    LOGICAL,  INTENT(IN)    :: lacc

    INTEGER  :: jc, ptype_core
    REAL(wp) :: precip_amount, surface_tw_c

    IF (nlev > max_profile_levels) THEN
      WRITE(message_text,'(a,i0,a,i0,a)') 'Precipitation type diagnostic supports at most ', &
        & max_profile_levels, ' vertical levels, got ', nlev, '.'
      CALL finish(routine, TRIM(message_text))
    END IF

    !$ACC PARALLEL DEFAULT(NONE) ASYNC(1) &
    !$ACC   FIRSTPRIVATE(nproma, nlev, istart, iend, precip_amount_threshold) &
    !$ACC   PRESENT(temp, pres, qv, z_mc, z_ifc, tot_prec, tot_prec0, ground_temp) &
    !$ACC   PRESENT(rain_gsp_rate, rain_con_rate, snow_gsp_rate, snow_con_rate) &
    !$ACC   PRESENT(graupel_gsp_rate, hail_gsp_rate, ptype) IF(lacc)
    !$ACC LOOP GANG VECTOR PRIVATE(precip_amount, ptype_core, surface_tw_c)
    DO jc = istart, iend
      ! Fail closed on invalid input; NaNs would otherwise bypass the trace mask.
      IF (tot_prec(jc) /= tot_prec(jc) .OR. tot_prec0(jc) /= tot_prec0(jc) .OR. &
        & ground_temp(jc) /= ground_temp(jc)) THEN
        ptype(jc) = ptype_no_precip
        CYCLE
      END IF

      precip_amount = tot_prec(jc) - tot_prec0(jc)
      IF (precip_amount < 0._wp) precip_amount = tot_prec(jc)
      IF (precip_amount <= precip_amount_threshold) THEN
        ptype(jc) = ptype_no_precip
        CYCLE
      END IF
      CALL diagnose_column(jc, nproma, nlev, temp, pres, qv, z_mc, z_ifc, precip_amount, &
        &                  ground_temp(jc) - tmelt, ptype_core, surface_tw_c)
      ptype(jc) = refine_precip_type(ptype_core, surface_tw_c, &
        &                             rain_gsp_rate(jc) + rain_con_rate(jc), &
        &                             snow_gsp_rate(jc) + snow_con_rate(jc), &
        &                             graupel_gsp_rate(jc), hail_gsp_rate(jc))
    END DO
    !$ACC END PARALLEL

  END SUBROUTINE compute_precip_type_field


  REAL(wp) FUNCTION dewpoint_water_from_vapor_pressure(vapor_pressure, temperature_k) RESULT(dew_point_k)
    !$ACC ROUTINE SEQ

    REAL(wp), INTENT(IN) :: vapor_pressure, temperature_k

    REAL(wp) :: logfactor

    logfactor = LOG(vapor_pressure / c1es) / c3les
    dew_point_k = MIN(temperature_k, (tmelt - c4les * logfactor) / (1._wp - logfactor))

  END FUNCTION dewpoint_water_from_vapor_pressure


  ! Egger-Joss wet-bulb approximation, matching the implementation used in
  ! calsnowlmt for snow-line diagnostics.
  REAL(wp) FUNCTION wet_bulb_egger_joss(temp_c, dewpoint_c, pressure_pa) RESULT(wet_bulb_c)
    !$ACC ROUTINE SEQ

    REAL(wp), INTENT(IN) :: temp_c, dewpoint_c, pressure_pa

    REAL(wp) :: temp_tenths_c, dewpoint_tenths_c, delta_tenths_c, scaled_temperature

    temp_tenths_c = 10._wp * temp_c
    dewpoint_tenths_c = 10._wp * dewpoint_c
    delta_tenths_c = temp_tenths_c - dewpoint_tenths_c
    scaled_temperature = dewpoint_tenths_c + wetbulb_egger_joss_delta_weight * delta_tenths_c * &
      &                  (wetbulb_egger_joss_offset - dewpoint_tenths_c / wetbulb_egger_joss_temp_scale)
    wet_bulb_c = wetbulb_egger_joss_output_scale * (dewpoint_tenths_c + delta_tenths_c / &
      &          (1._wp + 10._wp * wetbulb_egger_joss_exp_scale * &
      &          EXP(wetbulb_egger_joss_exp_slope * scaled_temperature / &
      &          (wetbulb_egger_joss_exp_offset + scaled_temperature)) / pressure_pa))

  END FUNCTION wet_bulb_egger_joss


  SUBROUTINE build_profile(jc, nproma, nlev, temp, pres, qv, z_mc, z_ifc, temp_c, wet_bulb, rhi, &
    &                      valid_profile)
    !$ACC ROUTINE SEQ

    INTEGER,  INTENT(IN)  :: jc, nproma, nlev
    REAL(wp), INTENT(IN)  :: temp(nproma,nlev), pres(nproma,nlev), qv(nproma,nlev)
    REAL(wp), INTENT(IN)  :: z_mc(nproma,nlev)
    REAL(wp), INTENT(IN)  :: z_ifc(nproma,nlev+1)
    REAL(wp), INTENT(OUT) :: temp_c(max_profile_levels), wet_bulb(max_profile_levels), rhi(max_profile_levels)
    LOGICAL,  INTENT(OUT) :: valid_profile

    INTEGER  :: jk
    REAL(wp) :: temperature_k, pressure_pa, qv_kgkg, dew_point_k, vapor_pressure

    valid_profile = .TRUE.

    ! Build thermodynamic preprocessing together: layer construction uses RHi,
    ! while energy integration uses the wet-bulb profile.
    DO jk = 1, nlev
      temperature_k = temp(jc,jk)
      pressure_pa   = pres(jc,jk)
      qv_kgkg = qv(jc,jk)

      IF (temperature_k /= temperature_k .OR. pressure_pa /= pressure_pa .OR. &
        & qv_kgkg /= qv_kgkg .OR. z_mc(jc,jk) /= z_mc(jc,jk) .OR. &
        & z_ifc(jc,jk) /= z_ifc(jc,jk) .OR. z_ifc(jc,jk+1) /= z_ifc(jc,jk+1) .OR. &
        & temperature_k <= 0._wp .OR. pressure_pa <= 0._wp .OR. &
        & z_ifc(jc,jk) <= z_ifc(jc,jk+1)) THEN
        valid_profile = .FALSE.
        RETURN
      END IF

      qv_kgkg = MAX(qv_kgkg, 1.e-12_wp)
      temp_c(jk) = temperature_k - tmelt
      vapor_pressure = vap_pres(qv_kgkg, pressure_pa)
      dew_point_k = dewpoint_water_from_vapor_pressure(vapor_pressure, temperature_k)
      rhi(jk) = 100._wp * vapor_pressure / sat_pres_ice(temperature_k)
      wet_bulb(jk) = wet_bulb_egger_joss(temp_c(jk), dew_point_k - tmelt, pressure_pa)
    END DO

  END SUBROUTINE build_profile


  SUBROUTINE diagnose_column(jc, nproma, nlev, temp, pres, qv, z_mc, z_ifc, precip_amount, &
    &                        ground_temperature_c, code, surface_tw_c)
    !$ACC ROUTINE SEQ

    INTEGER,  INTENT(IN) :: jc, nproma, nlev
    REAL(wp), INTENT(IN) :: temp(nproma,nlev), pres(nproma,nlev), qv(nproma,nlev)
    REAL(wp), INTENT(IN) :: z_mc(nproma,nlev)
    REAL(wp), INTENT(IN) :: z_ifc(nproma,nlev+1)
    REAL(wp), INTENT(IN) :: precip_amount, ground_temperature_c
    INTEGER,  INTENT(OUT) :: code
    REAL(wp), INTENT(OUT) :: surface_tw_c

    REAL(wp) :: wet_bulb(max_profile_levels), temp_c(max_profile_levels), rhi(max_profile_levels)
    REAL(wp) :: depth(max_profile_levels), min_temperature(max_profile_levels)
    REAL(wp) :: energies(3)
    INTEGER  :: layer_start(max_profile_levels)
    INTEGER  :: jk, jk_start, layer_count, energy_count
    REAL(wp) :: prob_ice, column_melting_energy
    LOGICAL  :: is_precip_layer(max_profile_levels)
    LOGICAL  :: valid_profile, has_precip_generation

    surface_tw_c = 0._wp
    ! The production caller applies an interval trace threshold before calling
    ! diagnose_column; keep the local no-precipitation precondition explicit.
    IF (precip_amount <= 0._wp) THEN
      code = ptype_no_precip
      RETURN
    END IF

    CALL build_profile(jc, nproma, nlev, temp, pres, qv, z_mc, z_ifc, temp_c, wet_bulb, rhi, &
      &                valid_profile)
    IF (.NOT. valid_profile) THEN
      code = ptype_no_precip
      RETURN
    END IF

    jk_start = 1
    DO jk = 1, nlev
      IF (z_mc(jc,jk) <= vertical_cutoff_m) THEN
        jk_start = jk
        EXIT
      END IF
    END DO

    CALL build_layers(jc, nproma, nlev, jk_start, z_ifc, temp_c, rhi, layer_count, layer_start, depth, &
      &               min_temperature, is_precip_layer)

    CALL ice_probability_from_layers(nlev, layer_count, layer_start, depth, &
      &                              min_temperature, is_precip_layer, .FALSE., &
      &                              prob_ice, has_precip_generation)
    surface_tw_c = wet_bulb(nlev)

    CALL energies_surface_up(jc, nproma, nlev, jk_start, z_mc, wet_bulb, &
      &                      energy_count, energies, column_melting_energy)
    code = ptype_no_precip
    IF (has_precip_generation) THEN
      code = areas_to_code(energy_count, energies, column_melting_energy, prob_ice, &
        &                  surface_tw_c, ground_temperature_c)
    END IF

    IF (code == ptype_no_precip) THEN
      ! ICON fallback for marginal profiles after the strict Birk
      ! precipitation-generation/sublimation pass did not yield a category.
      CALL ice_probability_from_layers(nlev, layer_count, layer_start, depth, &
        &                              min_temperature, is_precip_layer, .TRUE., &
        &                              prob_ice, has_precip_generation)
      IF (has_precip_generation) THEN
        code = areas_to_code(energy_count, energies, column_melting_energy, prob_ice, &
          &                  surface_tw_c, ground_temperature_c)
      END IF
    END IF

  END SUBROUTINE diagnose_column


  INTEGER FUNCTION refine_precip_type(ptype_core, surface_tw_c, rain_rate, snow_rate, &
    &                                 graupel_rate, hail_rate) RESULT(code)
    !$ACC ROUTINE SEQ

    INTEGER,  INTENT(IN) :: ptype_core
    REAL(wp), INTENT(IN) :: surface_tw_c, rain_rate, snow_rate, graupel_rate, hail_rate

    REAL(wp) :: rain, snow, graupel, hail, total_rate
    REAL(wp) :: rain_fraction, snow_fraction, graupel_fraction, hail_fraction
    LOGICAL  :: rain_material, snow_material

    code = ptype_core
    IF (ptype_core == ptype_no_precip) RETURN

    ! ICON surface hydrometeor rates are expected nonnegative, but the
    ! dominance and fraction logic below assumes nonnegative material rates.
    rain    = MAX(0._wp, rain_rate)
    snow    = MAX(0._wp, snow_rate)
    graupel = MAX(0._wp, graupel_rate)
    hail    = MAX(0._wp, hail_rate)

    total_rate = rain + snow + graupel + hail
    IF (total_rate <= ptype_rate_min) RETURN

    rain_fraction    = rain    / total_rate
    snow_fraction    = snow    / total_rate
    graupel_fraction = graupel / total_rate
    hail_fraction    = hail    / total_rate
    rain_material = rain >= ptype_rate_min .AND. rain_fraction >= ptype_mix_fraction_min
    snow_material = snow >= ptype_rate_min .AND. snow_fraction >= ptype_mix_fraction_min

    ! Hail and graupel are explicit microphysics categories and may dominate the
    ! surface precipitation, so they override the thermodynamic Bourgouin code.
    IF (hail >= ptype_rate_min .AND. hail_fraction >= ptype_dominant_fraction) THEN
      code = ptype_hail
      RETURN
    END IF

    IF (graupel >= ptype_rate_min .AND. graupel_fraction >= ptype_dominant_fraction) THEN
      code = ptype_graupel
      RETURN
    END IF

    ! Protect high-impact Bourgouin classes from later rain/snow refinements;
    ! mixed rain/snow and wet snow only refine liquid/solid core categories.
    IF (ptype_core == ptype_freezing_rain .OR. ptype_core == ptype_freezing_drizzle .OR. &
      & ptype_core == ptype_freezing_rain_on_ground .OR. ptype_core == ptype_ice_pellets) THEN
      RETURN
    END IF

    IF (rain_material .AND. snow_material) THEN
      code = ptype_rain_snow_mixed
      RETURN
    END IF

    IF (ptype_core == ptype_snow .AND. snow >= ptype_rate_min .AND. .NOT. rain_material .AND. &
      & surface_tw_c >= ptype_wet_snow_tw_min .AND. surface_tw_c <= ptype_wet_snow_tw_max) THEN
      code = ptype_wet_snow
    END IF

  END FUNCTION refine_precip_type


  SUBROUTINE build_layers(jc, nproma, nlev, jk_start, height_ifc, temp_c, rhi, layer_count, layer_start, depth, &
    &                     min_temperature, is_precip_layer)
    !$ACC ROUTINE SEQ

    INTEGER,  INTENT(IN)  :: jc, nproma, nlev, jk_start
    REAL(wp), INTENT(IN)  :: height_ifc(nproma,nlev+1), temp_c(nlev), rhi(nlev)
    INTEGER,  INTENT(OUT) :: layer_count, layer_start(nlev)
    REAL(wp), INTENT(OUT) :: depth(nlev), min_temperature(nlev)
    LOGICAL,  INTENT(OUT) :: is_precip_layer(nlev)

    INTEGER  :: jk, current_start
    REAL(wp) :: current_min_temperature
    LOGICAL  :: current_is_precip, next_is_precip

    layer_count = 0
    current_start = jk_start
    current_is_precip = rhi(jk_start) > precip_generation_rhi_threshold
    current_min_temperature = temp_c(jk_start)

    DO jk = jk_start + 1, nlev
      next_is_precip = rhi(jk) > precip_generation_rhi_threshold

      IF (next_is_precip .NEQV. current_is_precip) THEN
        layer_count = layer_count + 1
        layer_start(layer_count) = current_start
        depth(layer_count) = height_ifc(jc,current_start) - height_ifc(jc,jk)
        min_temperature(layer_count) = current_min_temperature
        is_precip_layer(layer_count) = current_is_precip
        current_start = jk
        current_is_precip = next_is_precip
        current_min_temperature = temp_c(jk)
      ELSE
        current_min_temperature = MIN(current_min_temperature, temp_c(jk))
      END IF
    END DO

    layer_count = layer_count + 1
    layer_start(layer_count) = current_start
    depth(layer_count) = height_ifc(jc,current_start) - height_ifc(jc,nlev+1)
    min_temperature(layer_count) = current_min_temperature
    is_precip_layer(layer_count) = current_is_precip

  END SUBROUTINE build_layers


  SUBROUTINE ice_probability_from_layers(nlev, layer_count, layer_start, depth, min_temperature, &
    &                                    is_precip_layer, relaxed, prob_ice, &
    &                                    has_precip_generation)
    !$ACC ROUTINE SEQ

    INTEGER,  INTENT(IN) :: nlev, layer_count, layer_start(nlev)
    REAL(wp), INTENT(IN) :: depth(nlev), min_temperature(nlev)
    LOGICAL,  INTENT(IN) :: is_precip_layer(nlev), relaxed
    REAL(wp), INTENT(OUT) :: prob_ice
    LOGICAL,  INTENT(OUT) :: has_precip_generation

    INTEGER  :: jl, max_sublimation_start, lowest_precip_start
    REAL(wp) :: best_valid_min_temperature, lowest_min_temperature
    LOGICAL  :: has_valid_layer, has_precip_layer

    max_sublimation_start = -1
    has_valid_layer = .FALSE.
    has_precip_layer = .FALSE.
    best_valid_min_temperature = 0._wp
    lowest_precip_start = -1
    lowest_min_temperature = 0._wp
    prob_ice = 0._wp
    has_precip_generation = .FALSE.

    DO jl = 1, layer_count
      IF (.NOT. is_precip_layer(jl)) THEN
        IF (depth(jl) > sublimation_min_depth) THEN
          max_sublimation_start = MAX(max_sublimation_start, layer_start(jl))
        END IF
      END IF
    END DO

    DO jl = 1, layer_count
      IF (.NOT. is_precip_layer(jl)) CYCLE
      IF (relaxed .OR. depth(jl) > precip_generation_min_depth) THEN
        IF (.NOT. has_precip_layer .OR. layer_start(jl) > lowest_precip_start) THEN
          lowest_precip_start = layer_start(jl)
          lowest_min_temperature = min_temperature(jl)
          has_precip_layer = .TRUE.
        END IF

        IF (layer_start(jl) >= max_sublimation_start) THEN
          IF (.NOT. has_valid_layer .OR. min_temperature(jl) < best_valid_min_temperature) THEN
            best_valid_min_temperature = min_temperature(jl)
            has_valid_layer = .TRUE.
          END IF
        END IF
      END IF
    END DO

    IF (.NOT. has_precip_layer) THEN
      IF (relaxed .AND. layer_count > 0) THEN
        lowest_min_temperature = min_temperature(1)
        DO jl = 2, layer_count
          lowest_min_temperature = MIN(lowest_min_temperature, min_temperature(jl))
        END DO
        prob_ice = prob_ice_from_temperature(lowest_min_temperature)
        has_precip_generation = .TRUE.
      END IF
    ELSE IF (has_valid_layer) THEN
      prob_ice = prob_ice_from_temperature(best_valid_min_temperature)
      has_precip_generation = .TRUE.
    ELSE IF (relaxed) THEN
      prob_ice = prob_ice_from_temperature(lowest_min_temperature)
      has_precip_generation = .TRUE.
    END IF

  END SUBROUTINE ice_probability_from_layers


  REAL(wp) FUNCTION prob_ice_from_temperature(temperature_c) RESULT(prob_ice)
    !$ACC ROUTINE SEQ

    REAL(wp), INTENT(IN) :: temperature_c

    ! Birk et al. (2021), Eq. (2a-c), probability of ice initiation as a
    ! function of the minimum precip-generation-layer temperature.
    ! The piecewise branches do not meet exactly at the -15 and -7 degC
    ! thresholds; this follows the published relation.
    IF (temperature_c <= prob_ice_full_threshold) THEN
      prob_ice = 100._wp
    ELSE IF (temperature_c >= prob_ice_zero_threshold) THEN
      prob_ice = 0._wp
    ELSE
      prob_ice = clip_probability(-0.065_wp * temperature_c**4 &
        &                         - 3.1544_wp * temperature_c**3 &
        &                         - 56.414_wp * temperature_c**2 &
        &                         - 449.6_wp * temperature_c - 1308._wp)
    END IF

  END FUNCTION prob_ice_from_temperature


  SUBROUTINE energies_surface_up(jc, nproma, nlev, jk_start, height, wet_bulb, energy_count, energies, &
    &                            column_melting_energy)
    !$ACC ROUTINE SEQ

    INTEGER,  INTENT(IN)  :: jc, nproma, nlev, jk_start
    REAL(wp), INTENT(IN)  :: height(nproma,nlev), wet_bulb(nlev)
    INTEGER,  INTENT(OUT) :: energy_count
    REAL(wp), INTENT(OUT) :: energies(3)
    REAL(wp), INTENT(OUT) :: column_melting_energy

    REAL(wp) :: merged(max_profile_levels), segment_energy
    REAL(wp) :: surface_tw_c, delta_z, upper_fraction
    REAL(wp) :: layer_energy, upper_energy, lower_energy
    INTEGER  :: signs(max_profile_levels), current_sign, merged_count
    INTEGER  :: jk, limit
    LOGICAL  :: keep_segment

    energies(:) = 0._wp
    column_melting_energy = 0._wp
    surface_tw_c = wet_bulb(nlev)
    CALL prepare_signs(nlev, jk_start, wet_bulb, signs)

    merged_count = 0
    segment_energy = 0._wp
    current_sign = signs(jk_start)
    keep_segment = .FALSE.

    ! Bourgouin (2000) starts the predictor with the first wet-bulb sign
    ! change, so the topmost area above that sign change carries no
    ! melting/refreezing signal.
    DO jk = jk_start, nlev - 1
      delta_z = height(jc,jk) - height(jc,jk+1)

      IF (signs(jk+1) == current_sign) THEN
        ! Wet-bulb melting/refreezing energy area from Birk et al. (2021),
        ! Eq. (1), following the Bourgouin (2000) area-method predictor.
        layer_energy = 0.5_wp * (ABS(wet_bulb(jk)) + ABS(wet_bulb(jk+1))) / tmelt * &
          &            delta_z * grav
        segment_energy = segment_energy + REAL(current_sign, wp) * layer_energy
        IF (current_sign > 0) column_melting_energy = column_melting_energy + layer_energy
      ELSE
        upper_fraction = ABS(wet_bulb(jk)) / (ABS(wet_bulb(jk)) + ABS(wet_bulb(jk+1)))
        upper_energy = 0.5_wp * ABS(wet_bulb(jk)) / tmelt * (upper_fraction * delta_z) * grav
        lower_energy = 0.5_wp * ABS(wet_bulb(jk+1)) / tmelt * &
          &            ((1._wp - upper_fraction) * delta_z) * grav

        IF (current_sign > 0) column_melting_energy = column_melting_energy + upper_energy
        IF (signs(jk+1) > 0) column_melting_energy = column_melting_energy + lower_energy

        segment_energy = segment_energy + REAL(current_sign, wp) * upper_energy
        IF (keep_segment) CALL append_energy_segment(segment_energy, merged_count, merged)

        segment_energy = REAL(signs(jk+1), wp) * lower_energy
        current_sign = signs(jk+1)
        keep_segment = .TRUE.
      END IF
    END DO

    IF (keep_segment) CALL append_energy_segment(segment_energy, merged_count, merged)

    IF (surface_tw_c < 0._wp) THEN
      limit = 2
    ELSE
      limit = 3
    END IF
    limit = MIN(limit, merged_count)

    energy_count = 0
    DO jk = merged_count, merged_count - limit + 1, -1
      energy_count = energy_count + 1
      energies(energy_count) = merged(jk)
    END DO

  END SUBROUTINE energies_surface_up


  SUBROUTINE append_energy_segment(segment_energy, merged_count, merged)
    !$ACC ROUTINE SEQ

    REAL(wp), INTENT(IN)    :: segment_energy
    INTEGER,  INTENT(INOUT) :: merged_count
    REAL(wp), INTENT(INOUT) :: merged(max_profile_levels)

    IF (ABS(segment_energy) >= small_area_threshold) THEN
      IF (merged_count > 0 .AND. SIGN(1._wp, merged(merged_count)) == SIGN(1._wp, segment_energy)) THEN
        merged(merged_count) = merged(merged_count) + segment_energy
      ELSE
        merged_count = merged_count + 1
        merged(merged_count) = segment_energy
      END IF
    END IF

  END SUBROUTINE append_energy_segment


  SUBROUTINE prepare_signs(nlev, jk_start, wet_bulb, signs)
    !$ACC ROUTINE SEQ

    INTEGER,  INTENT(IN)  :: nlev, jk_start
    REAL(wp), INTENT(IN)  :: wet_bulb(nlev)
    INTEGER,  INTENT(OUT) :: signs(nlev)

    INTEGER :: jk, next_jk

    DO jk = jk_start, nlev
      IF (wet_bulb(jk) > 0._wp) THEN
        signs(jk) = 1
      ELSE IF (wet_bulb(jk) < 0._wp) THEN
        signs(jk) = -1
      ELSE
        signs(jk) = 0
      END IF
    END DO

    ! Preserve the reference handling of exact zero wet-bulb levels: exact zeros
    ! inherit a neighboring sign, and an all-zero profile is treated as melting.
    DO jk = jk_start, nlev
      IF (signs(jk) /= 0) CYCLE

      IF (jk > jk_start) THEN
        signs(jk) = signs(jk-1)
      ELSE
        signs(jk) = 1
        DO next_jk = jk_start + 1, nlev
          IF (signs(next_jk) /= 0) THEN
            signs(jk) = signs(next_jk)
            EXIT
          END IF
        END DO
      END IF
    END DO

  END SUBROUTINE prepare_signs


  INTEGER FUNCTION areas_to_code(energy_count, energies, column_melting_energy, prob_ice, surface_tw_c, &
    &                            ground_temperature_c) RESULT(code)
    !$ACC ROUTINE SEQ

    INTEGER,  INTENT(IN) :: energy_count
    REAL(wp), INTENT(IN) :: energies(3), column_melting_energy, prob_ice
    REAL(wp), INTENT(IN) :: surface_tw_c, ground_temperature_c

    REAL(wp) :: freezing_rain, freezing_rain_on_ground, ice_pellets
    REAL(wp) :: snow, rain
    REAL(wp) :: melting_energy, refreezing_energy, upper_melting_energy
    REAL(wp) :: surface_melting_energy
    REAL(wp) :: snow_ice, fzra_ice, rain_ice, surface_melt_factor
    REAL(wp) :: melted_ice_pellets

    IF (energy_count == 0) THEN
      code = no_areas_code(prob_ice, surface_tw_c, ground_temperature_c)
      RETURN
    END IF

    freezing_rain = 0._wp
    freezing_rain_on_ground = 0._wp
    ice_pellets = 0._wp
    snow = 0._wp
    rain = 0._wp

    IF (surface_tw_c < 0._wp) THEN
      refreezing_energy = 0._wp
      melting_energy = 0._wp

      ! Interpret retained areas by sign, not by count. A single retained
      ! negative area is refreezing only and must not enter formulas that
      ! require a melting layer.
      IF (energies(1) < 0._wp) THEN
        refreezing_energy = ABS(energies(1))
        IF (energy_count >= 2 .AND. energies(2) > 0._wp) melting_energy = energies(2)
      ELSE IF (energies(1) > 0._wp) THEN
        melting_energy = energies(1)
        refreezing_energy = shallow_surface_refreezing
      END IF

      IF (melting_energy <= 0._wp) THEN
        code = no_areas_code(prob_ice, surface_tw_c, ground_temperature_c)
        RETURN
      END IF

      ! Birk et al. (2021), Appendix, Eq. (9), snow probability from all
      ! wet-bulb melting energy in the column, scaled by the diagnosed ice
      ! probability.
      snow_ice = clip_probability(snow_probability_prefactor * &
        &                         EXP(-snow_melting_energy_decay * column_melting_energy))
      snow = prob_ice / 100._wp * snow_ice
      ice_pellets = prob_ice / 100._wp * &
        &           ice_pellet_ice_probability(refreezing_energy, melting_energy)
      IF (refreezing_energy > large_refreezing_snow_threshold) THEN
        ! Bourgouin (2000), section 4c, notes snow observations where the
        ! area method favored ice pellets for large surface refreezing areas.
        ! Suppress PL in favor of snow, without forcing snow over other classes.
        snow = MAX(snow, ice_pellets)
        ice_pellets = 0._wp
      END IF

      ! Birk et al. (2021), Eq. (7), freezing-rain probability from
      ! wet-bulb refreezing and melting energies.
      fzra_ice = freezing_rain_refreeze_coeff * refreezing_energy + &
        &        freezing_rain_melt_coeff * melting_energy + freezing_rain_intercept
      fzra_ice = clip_probability(fzra_ice)
      IF (melting_energy < freezing_rain_low_melt_threshold) &
        & fzra_ice = fzra_ice * freezing_rain_melt_coeff * melting_energy
      freezing_rain = clip_probability((100._wp - prob_ice) + &
        &                              (prob_ice / 100._wp) * fzra_ice)

    ELSE
      surface_melting_energy = 0._wp
      refreezing_energy = 0._wp
      upper_melting_energy = 0._wp

      IF (energies(1) > 0._wp) surface_melting_energy = energies(1)
      IF (energy_count >= 2 .AND. energies(2) < 0._wp) refreezing_energy = ABS(energies(2))
      IF (energy_count >= 3 .AND. energies(3) > 0._wp) upper_melting_energy = energies(3)

      IF (surface_melting_energy <= 0._wp) THEN
        code = no_areas_code(prob_ice, surface_tw_c, ground_temperature_c)
        RETURN
      END IF

      IF (refreezing_energy > 0._wp .AND. upper_melting_energy > 0._wp) THEN
        melted_ice_pellets = 0._wp

        ice_pellets = prob_ice / 100._wp * &
          &           ice_pellet_ice_probability(refreezing_energy, upper_melting_energy)
        IF (surface_melting_energy >= ice_pellet_surface_melt_rain_min) THEN
          melted_ice_pellets = ice_pellets
          ice_pellets = 0._wp
        ELSE IF (surface_melting_energy > ice_pellet_surface_melt_keep_max) THEN
          surface_melt_factor = (ice_pellet_surface_melt_rain_min - surface_melting_energy) / &
            &                   (ice_pellet_surface_melt_rain_min - ice_pellet_surface_melt_keep_max)
          melted_ice_pellets = ice_pellets * (1._wp - surface_melt_factor)
          ice_pellets = ice_pellets * surface_melt_factor
        END IF
        ! Birk et al. (2021), Eq. (7), with the upper melting layer used for
        ! the pre-surface rain/freezing-rain probability.
        rain_ice = freezing_rain_refreeze_coeff * refreezing_energy + &
          &        freezing_rain_melt_coeff * upper_melting_energy + freezing_rain_intercept
        rain_ice = clip_probability(rain_ice)
        IF (upper_melting_energy < freezing_rain_low_melt_threshold) &
          & rain_ice = rain_ice * freezing_rain_melt_coeff * upper_melting_energy
        rain = clip_probability((100._wp - prob_ice) + (prob_ice / 100._wp) * rain_ice)
        ! Converted PL is an alternate categorical candidate probability; Birk
        ! probabilities overlap and must not be accumulated as conserved mass.
        rain = MAX(rain, melted_ice_pellets)

        ! Birk et al. (2021), Appendix, Eq. (9), snow probability from all
        ! wet-bulb melting energy in the column.
        snow_ice = clip_probability(snow_probability_prefactor * &
          &                         EXP(-snow_melting_energy_decay * column_melting_energy))
        snow = prob_ice / 100._wp * snow_ice
      ELSE
        ! Surface-based warm layer only: use the all-column melting energy to
        ! split rain from snow, as in the one-area Bourgouin/Birk branch.
        snow_ice = clip_probability(snow_probability_prefactor * &
          &                         EXP(-snow_melting_energy_decay * column_melting_energy))
        snow = prob_ice / 100._wp * snow_ice
        rain = 100._wp - snow
      END IF

      IF (ground_temperature_c < ground_freezing_threshold) THEN
        freezing_rain_on_ground = rain
      END IF
    END IF

    code = categorical_code(freezing_rain, freezing_rain_on_ground, ice_pellets, &
      &                     0._wp, snow, rain)

  END FUNCTION areas_to_code


  INTEGER FUNCTION no_areas_code(prob_ice, surface_tw_c, ground_temperature_c) RESULT(code)
    !$ACC ROUTINE SEQ

    REAL(wp), INTENT(IN) :: prob_ice, surface_tw_c, ground_temperature_c

    REAL(wp) :: freezing_rain_on_ground, freezing_drizzle, snow, rain

    snow = prob_ice
    freezing_drizzle = 100._wp - snow
    freezing_rain_on_ground = 0._wp
    rain = 0._wp

    IF (surface_tw_c > 0._wp) THEN
      rain = freezing_drizzle
      freezing_drizzle = 0._wp
      IF (ground_temperature_c < ground_freezing_threshold) THEN
        freezing_rain_on_ground = rain
      END IF
    END IF

    code = categorical_code(0._wp, freezing_rain_on_ground, 0._wp, freezing_drizzle, snow, rain)

  END FUNCTION no_areas_code


  INTEGER FUNCTION categorical_code(freezing_rain, freezing_rain_on_ground, ice_pellets, &
    &                               freezing_drizzle, snow, rain) RESULT(code)
    !$ACC ROUTINE SEQ

    REAL(wp), INTENT(IN) :: freezing_rain, freezing_rain_on_ground, ice_pellets
    REAL(wp), INTENT(IN) :: freezing_drizzle, snow, rain

    REAL(wp) :: highest

    ! The public ICON field is categorical. It reports the largest candidate
    ! probability only; exact ties keep this fixed high-impact-first order.
    highest = freezing_rain
    code = ptype_freezing_rain

    IF (freezing_rain_on_ground > highest) THEN
      highest = freezing_rain_on_ground
      code = ptype_freezing_rain_on_ground
    END IF
    IF (ice_pellets > highest) THEN
      highest = ice_pellets
      code = ptype_ice_pellets
    END IF
    IF (freezing_drizzle > highest) THEN
      highest = freezing_drizzle
      code = ptype_freezing_drizzle
    END IF
    IF (snow > highest) THEN
      highest = snow
      code = ptype_snow
    END IF
    IF (rain > highest) THEN
      highest = rain
      code = ptype_rain
    END IF

    IF (highest <= 0._wp) code = ptype_no_precip

  END FUNCTION categorical_code


  REAL(wp) FUNCTION ice_pellet_ice_probability(refreezing_energy, melting_energy) &
    &                                     RESULT(probability)
    !$ACC ROUTINE SEQ

    REAL(wp), INTENT(IN) :: refreezing_energy, melting_energy

    ! Birk et al. (2021), Eq. (8), ice-pellet probability from wet-bulb
    ! refreezing and melting energies before ProbIce scaling.
    IF (melting_energy <= -1._wp) THEN
      probability = 0._wp
    ELSE
      probability = clip_probability(2.3_wp * refreezing_energy &
        &                            - 42._wp * LOG(melting_energy + 1._wp) + 3._wp)
    END IF

  END FUNCTION ice_pellet_ice_probability


  REAL(wp) FUNCTION clip_probability(probability) RESULT(clipped)
    !$ACC ROUTINE SEQ

    REAL(wp), INTENT(IN) :: probability

    IF (probability /= probability) THEN
      clipped = 0._wp
    ELSE
      clipped = MIN(100._wp, MAX(0._wp, probability))
    END IF

  END FUNCTION clip_probability

END MODULE mo_diag_precip_type
