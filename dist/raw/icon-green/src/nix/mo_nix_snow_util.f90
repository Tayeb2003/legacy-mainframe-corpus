! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!> Swiss snow cover scheme NIX (i.e. latin for snow)
!  Module: snow-related functions used by NIX

! ------------------------------------------------------------------------------
! Begin of module mo_nix_snow_util
! ------------------------------------------------------------------------------

MODULE mo_nix_snow_util

  USE mo_kind,                    ONLY: wp

  USE sfc_terra_data,             ONLY: eps_div

  USE mo_physical_constants,      ONLY: t0_melt             => tmelt   , &  ! absolute zero for temperature
                                        rho_w               => rhoh2o  , &  ! density if liquid water
                                        specific_heat_air   => cpd     , &  ! specific heat of air
                                        specific_heat_ice   => ci      , &  ! specific heat of ice
                                        specific_heat_water => clw          ! specific heat of water

  USE mo_nix_types,               ONLY: t_nix_t             , & ! NIX fields
                                        nix_state_t_is_glacier  ! NIX helper function

  USE mo_nix_constants,           ONLY: rho_i               , & ! density of ice
                                        rho_a               , & ! density of air
                                        nix_max_snowheight  , & ! maximum snow height
                                        nix_glacier_baselayer   ! glacier base layer depth [m]

  USE mo_nix_config,              ONLY: rho_hn_min          , & ! lower limit of new snow density
                                        rho_hn_max              ! upper limit of new snow density


! ------------------------------------------------------------------------------
! DECLARATIONS
! ------------------------------------------------------------------------------

IMPLICIT NONE

PRIVATE

!------------------------------------------------------------------------------
! Anything public?
!------------------------------------------------------------------------------

PUBLIC :: calc_hn_density
PUBLIC :: calc_rho
PUBLIC :: calc_res_wat_cont
PUBLIC :: calc_hcap
PUBLIC :: calc_hcon
PUBLIC :: update_nix_state
PUBLIC :: apply_max_hsnow

CONTAINS


! =============================================================================
! + Begin subroutine: calc_hn_density
! ============================================================================

  SUBROUTINE calc_hn_density(nvec, ivstart, ivend, rho_hn, uv, t_a, lacc, acc_async_queue)

    ! Subroutine arguments
    INTEGER, INTENT(IN)                          :: &
    !
                 nvec              , & ! < array dimensions
                 ivstart           , & ! < start index for computations in the parallel program
                 ivend                 ! < end index for computations in the parallel program

    REAL (KIND = wp), DIMENSION(nvec), INTENT(INOUT) :: &
    !
                 rho_hn                ! < new snow density

    REAL (KIND = wp), DIMENSION(nvec), INTENT(IN) :: &
    !
                 uv                 , & ! < wind speed
                 t_a                    ! < "potential" air temperature (note: reduced to surface level) [K]

    LOGICAL, INTENT(IN) :: lacc            ! OpenACC flag
    INTEGER, INTENT(IN) :: acc_async_queue ! OpenACC queue number


    ! Local variables
    INTEGER :: &
                  i                    ! loop index in x-direction


     REAL    (KIND = wp), PARAMETER ::  &

                  rh     = 0.8        , & ! relative humidity                          (-)

                  beta01 = 3.28       , & ! coefficients
                  beta1  = 0.03       , & !
                  beta02 = -0.36      , &
                  beta2  = -0.75      , &
                  beta3  = 0.3

     REAL    (KIND = wp) ::  &

                  vw                  , & ! wind speed limited to 2 m s-1                  (m/s)
                  t_c                 , & ! air temperature converted to degrees Celsius   (Celsius)
                  arg                     ! argument for power low


    ! ------------------------------------------------------------------------------
    ! Calculate new snow density
    ! ------------------------------------------------------------------------------

    ! -------------------------
    ! Parameterisation - SNOWPACK
    ! -------------------------
    !$ACC DATA PRESENT(ivend) ASYNC(acc_async_queue) IF(lacc)
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(acc_async_queue) IF(lacc)
    !$ACC LOOP GANG VECTOR PRIVATE(vw, t_c, arg)
    DO i = ivstart, ivend

      ! Initiations ...
      vw  = MAX(2.0_wp, uv(i))    ! Lower boundary of wind speed - 2 m/s
      t_c = t_a(i) - 273.15_wp    ! Temperature- Kelvin to Celsius

      ! ... power law argument
      IF(t_c .LT. -14.0_wp) THEN
        arg = beta01 + beta1*t_c + beta2*ASIN(SQRT(rh)) + beta3*LOG10(vw)
      ELSE
        arg = beta01 + beta1*t_c + beta2*ASIN(SQRT(rh)) + beta3*LOG10(vw) + beta02
      ENDIF

      ! Caclualte new snow density
      rho_hn(i) = 10.0_wp**arg

      ! Limit new snow density
      rho_hn(i) = MAX(rho_hn_min, MIN(rho_hn(i), rho_hn_max))

    ENDDO
    !$ACC END PARALLEL
    !$ACC END DATA

! =============================================================================
! - END subroutine: calc_hn_density
! =============================================================================

  END SUBROUTINE calc_hn_density


! =============================================================================
! + Begin function: calc_rho
! =============================================================================

ELEMENTAL FUNCTION calc_rho(theta_i, theta_w) RESULT (rho)

  !$ACC ROUTINE SEQ

  REAL(kind=wp), INTENT(IN) ::   &
    theta_i                    , &
    theta_w

  REAL(kind=wp) ::               &
    rho

  rho = (theta_i * rho_i) + (theta_w * rho_w)

END FUNCTION calc_rho

! =============================================================================
! + End function: calc_rho
! =============================================================================


! =============================================================================
! + Begin function: calc_res_wat_cont
! =============================================================================

ELEMENTAL FUNCTION calc_res_wat_cont(theta_i) RESULT (res_wat_cont)

  !$ACC ROUTINE SEQ

  REAL(kind=wp), INTENT(IN) ::   &
     theta_i

  REAL(kind=wp) ::   &
     res_wat_cont

  ! Estimate resiudal water (RWC) content by volume; Coleou and Lesaffre, 1998, Ann. Glaciol., 26, 64-68
  IF(theta_i .GT. 0.23_wp) THEN
     res_wat_cont = 0.0264_wp + 0.0099_wp * (1.0_wp - theta_i) / theta_i
  ELSE
     res_wat_cont = 0.08_wp - 0.1023_wp * (theta_i - 0.03_wp)
  ENDIF

  ! Limit residual water content
  res_wat_cont = MIN(res_wat_cont, 0.08_wp)  ! NOTE: only needed in case of theta_i < 0.03

END FUNCTION calc_res_wat_cont

! =============================================================================
! + End function: calc_res_wat_cont
! =============================================================================


! =============================================================================
! + Begin function: calc_hcap
! =============================================================================

ELEMENTAL FUNCTION calc_hcap(theta_i, theta_w) RESULT (hcap)

  !$ACC ROUTINE SEQ

  REAL(kind=wp), INTENT(IN) ::   &
    theta_i                    , &
    theta_w

  REAL(kind=wp) ::   &
    theta_a                    , &
    rho                        , &
    hcap

  theta_a = 1._wp - theta_i - theta_w
  ! --------------------------
  ! Heat capacity
  ! --------------------------
  rho = calc_rho(theta_i, theta_w)

  IF(rho .LT. eps_div) THEN
    hcap = 0.0_wp
  ELSE
    hcap = (  rho_a   * theta_a * specific_heat_air     &
            + rho_i   * theta_i * specific_heat_ice     &
            + rho_w   * theta_w * specific_heat_water)  &
            / rho
  ENDIF

END FUNCTION calc_hcap

! =============================================================================
! + End function: calc_hcap
! =============================================================================


! =============================================================================
! + Begin function: calc_hcon
! =============================================================================

ELEMENTAL FUNCTION calc_hcon(theta_i, theta_w) RESULT (hcon)

  !$ACC ROUTINE SEQ

  REAL(kind=wp), INTENT(IN) ::   &
    theta_i                    , &
    theta_w

  REAL(kind=wp) ::   &
    rho                        , &
    hcon

  ! --------------------------
  ! Heat conductivity
  ! --------------------------
  rho = calc_rho(theta_i, theta_w)

  IF(rho .LT. eps_div) THEN
    hcon = 0.0_wp
  ELSE
    hcon = 2.22_wp * EXP(1.88_wp * LOG(rho/rho_i))
  ENDIF

END FUNCTION calc_hcon

! =============================================================================
! + End function: calc_hcon
! =============================================================================


! =============================================================================
! + Begin subroutine: update_nix_state
! =============================================================================

  SUBROUTINE update_nix_state(ivstart, ivend, nix_state_t, lacc, acc_async_queue)

    ! Subroutine Arguments
    INTEGER, INTENT(IN)   :: &
                  ivstart , &
                  ivend

    TYPE(t_nix_t), INTENT(INOUT) :: &
                  nix_state_t         ! NIX fields

    LOGICAL, INTENT(IN) :: lacc            ! OpenACC flag
    INTEGER, INTENT(IN) :: acc_async_queue ! OpenACC queue number

    ! Local variables
    INTEGER  :: &
                   i       , &
                   ksn                 ! loop index over snow layers (vertical)

    REAL(kind=wp) :: &
                   rho_sn              ! temporary variable to store layer density      (kg/m3)


    ! ------------------------------------------------------------------------------
    ! Update nix dependent state variables
    ! ------------------------------------------------------------------------------
    !$ACC DATA PRESENT(ivend) ASYNC(acc_async_queue) IF(lacc)
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(acc_async_queue) IF(lacc)
    !$ACC LOOP GANG VECTOR PRIVATE(rho_sn)
    DO i = ivstart, ivend

      ! -------------------------
      ! Check glacier state
      ! -------------------------
      IF(nix_state_t_is_glacier(nix_state_t, i)) THEN
        ! This point is a glacier: make sure the base layer properties are accordingly
        nix_state_t%theta_i_sn_t(i,1) = 1.0_wp
        nix_state_t%theta_w_sn_t(i,1) = 0.0_wp
        nix_state_t%dzm_sn_t(i,1) = nix_glacier_baselayer
      ENDIF

      nix_state_t%swe_sn_t(i) = 0.0_wp  ! Initiate to zero
      nix_state_t%wliq_sn_t(i) = 0.0_wp ! Initiate to zero

      IF(nix_state_t%top_sn_t(i) .GE. 1) THEN

        ! -------------------------
        ! Remove snow layers with zero height
        ! -------------------------

        !$ACC LOOP SEQ
        DO ksn=nix_state_t%top_sn_t(i),1,-1

          IF(nix_state_t%dzm_sn_t(i,ksn) .EQ. 0) THEN
            nix_state_t%top_sn_t(i) = nix_state_t%top_sn_t(i) - 1
          ELSE
            EXIT
          ENDIF

        ENDDO ! ksn

        !$ACC LOOP SEQ
        DO ksn=1,nix_state_t%top_sn_t(i)

          ! Avoid very small fractions of water
          IF (nix_state_t%theta_w_sn_t(i,ksn) .LT. eps_div*eps_div) nix_state_t%theta_w_sn_t(i,ksn) = 0.0_wp

          ! Update state variables
          rho_sn = calc_rho(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn))
          nix_state_t%swe_sn_t(i) = nix_state_t%swe_sn_t(i) + ( nix_state_t%dzm_sn_t(i,ksn) * rho_sn ) / rho_w
          nix_state_t%wliq_sn_t(i) = nix_state_t%wliq_sn_t(i) + ( nix_state_t%dzm_sn_t(i,ksn) * nix_state_t%theta_w_sn_t(i,ksn) )

        ENDDO

        ! Update snow surface temperature with uppermost nodal temperature
        nix_state_t%t_sn_sfc_t(i) = MIN(nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+1), t0_melt)

      ENDIF ! top(i)

    ENDDO ! i
    !$ACC END PARALLEL
    !$ACC END DATA


! =============================================================================
! - END subroutine: update_nix_state
! =============================================================================

  END SUBROUTINE update_nix_state


! =============================================================================
! + Begin subroutine: apply_max_hsnow
! =============================================================================

  SUBROUTINE apply_max_hsnow(ivstart, ivend, ke_snow, nix_state_t, add_to_runoff, lacc, acc_async_queue)

    ! Subroutine Arguments
    INTEGER, INTENT(IN)   :: &
                  ivstart , &
                  ivend

    INTEGER, INTENT(IN)  ::  &
                  ke_snow             ! number of snow layers

    TYPE(t_nix_t), INTENT(INOUT) :: &
                  nix_state_t         ! NIX fields

    LOGICAL, INTENT(IN) :: add_to_runoff   ! Flag if corrected mass should be routed to nix_state_t%runoff_sn_t
    LOGICAL, INTENT(IN) :: lacc            ! OpenACC flag
    INTEGER, INTENT(IN) :: acc_async_queue ! OpenACC queue number

    ! Local variables
    INTEGER  :: &
                   i       , &
                   ksn                 ! loop index over snow layers (vertical)

    REAL(kind=wp) :: &
                   hs              , & ! temporary variable to store total snow height                [m]
                   rho_sn          , & ! temporary variable to store layer density                    [kg/m^3]
                   corr            , & ! temporary variable to store the correction factor            [-]
                   corr_max_height , & ! temporary variable to store to store the maxmium snow heigth [-]
                   swe_in              ! initial SWE                                                  [m]


    ! ------------------------------------------------------------------------------
    ! Apply max. snow height limit for NIX (nix_max_snowheight)
    ! ------------------------------------------------------------------------------
    !$ACC DATA PRESENT(ivend) ASYNC(acc_async_queue) IF(lacc)
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(acc_async_queue) IF(lacc)
    !$ACC LOOP GANG VECTOR PRIVATE(hs, rho_sn, corr, corr_max_height, swe_in)
    DO i = ivstart, ivend

      ! Assume that when the max. number of layers has not been reached, we also do not exceed the nix_max_snowheight
      IF (nix_state_t%top_sn_t(i) .LT. ke_snow) CYCLE

      swe_in = nix_state_t%swe_sn_t(i)
      ! Check maximum HS
      hs = 0._wp
      !$ACC LOOP SEQ
      DO ksn = 1, nix_state_t%top_sn_t(i)
        hs = hs + nix_state_t%dzm_sn_t(i,ksn)
      ENDDO

      ! Correct layers, when snow depth exceeds nix_max_snowheight
      IF (nix_state_t_is_glacier(nix_state_t, i)) THEN

        corr_max_height = nix_glacier_baselayer + nix_max_snowheight

        IF (hs .LE. corr_max_height) CYCLE  ! no correction needed

        ! Correct layer heights, for glaciers: skip the basal layer
        corr = 0.999_wp * (nix_max_snowheight / (hs - nix_glacier_baselayer))
        ! For convenience, we simply recalculate swe_sn_t and wliq_sn_t. Start with the basal ice layer:
        rho_sn = calc_rho(nix_state_t%theta_i_sn_t(i,1), nix_state_t%theta_w_sn_t(i,1))
        nix_state_t%swe_sn_t(i)  = ( nix_state_t%dzm_sn_t(i,1) * rho_sn ) / rho_w
        nix_state_t%wliq_sn_t(i) = ( nix_state_t%dzm_sn_t(i,1) * nix_state_t%theta_w_sn_t(i,1) )
        !$ACC LOOP SEQ
        DO ksn = 2, nix_state_t%top_sn_t(i)
          nix_state_t%dzm_sn_t(i,ksn) = nix_state_t%dzm_sn_t(i,ksn) * corr
          rho_sn = calc_rho(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn))
          nix_state_t%swe_sn_t(i) = nix_state_t%swe_sn_t(i) + ( nix_state_t%dzm_sn_t(i,ksn) * rho_sn ) / rho_w
          nix_state_t%wliq_sn_t(i) = nix_state_t%wliq_sn_t(i) + ( nix_state_t%dzm_sn_t(i,ksn) * nix_state_t%theta_w_sn_t(i,ksn) )
        ENDDO

      ELSE

        corr_max_height = nix_max_snowheight

        IF (hs .LE. corr_max_height) CYCLE  ! no correction needed

        ! Correct all layer heights
        corr = 0.999_wp * (nix_max_snowheight / hs)
        !$ACC LOOP SEQ
        DO ksn = 1, nix_state_t%top_sn_t(i)
          nix_state_t%dzm_sn_t(i,ksn) = nix_state_t%dzm_sn_t(i,ksn) * corr
        ENDDO
        nix_state_t%swe_sn_t(i) = nix_state_t%swe_sn_t(i) * corr
        nix_state_t%wliq_sn_t(i) = nix_state_t%wliq_sn_t(i) * corr

      ENDIF

      ! When requested, route mass correction to runoff
      IF (add_to_runoff) nix_state_t%runoff_sn_t(i) = &
        nix_state_t%runoff_sn_t(i) + MAX(0._wp, swe_in - nix_state_t%swe_sn_t(i)) * rho_w

    ENDDO ! i
    !$ACC END PARALLEL
    !$ACC END DATA


! =============================================================================
! - END subroutine: apply_max_hsnow
! =============================================================================
  END SUBROUTINE apply_max_hsnow
!------------------------------------------------------------------------------
! End of module mo_nix_snow_util
!------------------------------------------------------------------------------

END MODULE mo_nix_snow_util
