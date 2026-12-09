! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!> Swiss snow cover scheme NIX (i.e. latin for snow)
!  Module: functions to initialize the NIX fields

! ------------------------------------------------------------------------------
! Begin of module mo_nix_init
! ------------------------------------------------------------------------------

MODULE mo_nix_init

  USE mo_util_string,             ONLY: real2string
  USE mo_kind,                    ONLY: wp
  USE mo_impl_constants,          ONLY: MAX_CHAR_LENGTH
  USE mo_exception,               ONLY: message

  USE mo_nix_types,               ONLY: t_nix, t_nix_t
  USE mo_nix_config,              ONLY: lnix                  , &
   &                                    nlev_sn               , &
   &                                    min_height_layer      , &
   &                                    max_height_layer      , &
   &                                    snow_analysis_max_hs  , &
   &                                    new_snow_period       , &
   &                                    itype_nix_start

  USE mo_physical_constants,      ONLY: rho_w   => rhoh2o , & ! density of liquid water (kg/m^3)
   &                                    t0_melt => tmelt      ! absolute zero for temperature

  USE mo_nix_constants,           ONLY: rho_i             , &
   &                                    min_newsnow_layer , &
   &                                    nix_glacier_baselayer, &
   &                                    nix_glacier_baselayer_age, &
   &                                    nix_max_snowheight


! ------------------------------------------------------------------------------
! DECLARATIONS
! ------------------------------------------------------------------------------

IMPLICIT NONE

PRIVATE :: nix_snow_analysis

!------------------------------------------------------------------------------
! Anything public?
!------------------------------------------------------------------------------

PUBLIC :: nix_init
PUBLIC :: nix_init_adjust_tso_tsnow


CONTAINS

! =============================================================================
! + Begin subroutine: nix_snow_analysis
! ============================================================================

  SUBROUTINE nix_snow_analysis(ivstart, &
    &         ivend        , &
    &         nvec         , &
    &         ke_snow      , &
    &         nix_state_t  , & ! NIX state
    &         h_snow       , & ! snow depth in NIX (m)
    &         h_snow_in    , & ! target snow depth (m), coming from snow analysis
    &         t_surf       , & ! ground surface temperature to assign to the lowest node [K], when removing all snow
    &         ta             ) ! reference air temperature to determine melting conditions

    ! Subroutine Arguments
    INTEGER, INTENT(IN)    :: &
      ivstart      , & ! start index for computations in the parallel program
      ivend        , & ! end index for computations in the parallel program
      nvec         , & ! array dimensions
      ke_snow          ! number of snow layers

    TYPE(t_nix_t), INTENT(INOUT) :: &
        nix_state_t            ! NIX fields

    REAL    (KIND = wp), DIMENSION(nvec), INTENT(INOUT) :: &
        h_snow                 ! snow depth

    REAL    (KIND = wp), DIMENSION(nvec), INTENT(IN) :: &
        h_snow_in        , &   ! snow depth
        t_surf           , &   ! ground surface temperature to assign to the lowest node [K], when removing all snow
        ta                     ! reference temperature to determine melting conditions

    ! Local variables
    INTEGER :: &
        i            , &     ! loop index in x-direction
        ksn          , &     ! loop index in y-direction
        ksni         , &
        top_sn_new

    REAL (KIND = wp), PARAMETER :: min_hsnow_inc=0.001_wp  ! minimum hsnow increment (1mm absolute value)
                                                           ! in order to avoid grib precision problems

    REAL (KIND = wp), PARAMETER :: &
        rho_wet = 250.0      , & ! typical wet snow density
        rho_dry = 100.0      , & ! typical dry snow density
        alpha_wet = 0.7      , & ! typical albedo for wet snow
        alpha_dry = 0.85         ! typical albedo for dry snow

    REAL (KIND = wp)       :: &
        corr                 , & ! correction factor
        tmp                      ! helper variable

    DO i = ivstart, ivend

      ! Case 1: enough snow or no snow in both analysis and model, or insignificant corrections --> nothing to do, simply return
      IF (     (h_snow_in(i) .GT. snow_analysis_max_hs .AND. h_snow(i) .GT. snow_analysis_max_hs)   &
          .OR. (h_snow_in(i) .EQ. 0.0_wp      .AND. h_snow(i) .EQ. 0.0_wp)                          &
          .OR. (ABS(h_snow_in(i) - h_snow(i)) .LT. min_hsnow_inc)) THEN
        CYCLE
      ENDIF

      ! Case 2: no snow in snow analysis, snow in NIX --> remove all snow
      IF (h_snow_in(i) .LT. min_newsnow_layer) THEN

        CALL nix_state_t%reset(i, t_surf(i))

      ! Case 3: no snow in NIX, snow in snow analysis --> build snowcover
      ELSEIF (h_snow(i) .EQ. 0.0_wp) THEN

        ! Note: we enforce at least one snow layer, because the case of marginal new snow has been
        ! handled in "Case 2" above.
        nix_state_t%top_sn_t(i) = MAX(1, MIN(ke_snow, FLOOR(h_snow_in(i) / min_height_layer)))
        nix_state_t%hn_sn_t(i)  = 0.0_wp      ! reset new snow amounts - storage
        nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+1) = nix_state_t%t_sn_n_t(i,1)  ! The new top node temperature inherits the surface temperature
        ! Assume snow profile
        h_snow(i) = 0.0_wp
        DO ksn = nix_state_t%top_sn_t(i), 1, -1
          IF (ksn .GT. 1) THEN
            nix_state_t%dzm_sn_t(i,ksn)  = MIN(max_height_layer, h_snow_in(i) / REAL(nix_state_t%top_sn_t(i), KIND = wp))
          ELSE
            nix_state_t%dzm_sn_t(i,ksn)  = h_snow_in(i) - h_snow(i)
          ENDIF
          h_snow(i)    = h_snow(i) + nix_state_t%dzm_sn_t(i,ksn)
          nix_state_t%t_sn_t(i,ksn)    = MIN(t0_melt, nix_state_t%t_sn_n_t(i,ksn+1))     ! Assume snow temperature = surface temperature, while not exceeding melting point
          nix_state_t%t_sn_n_t(i,ksn)  = 2._wp * nix_state_t%t_sn_t(i,ksn) - nix_state_t%t_sn_n_t(i,ksn+1)
          IF (ta(i) .GE. t0_melt) THEN
            ! Assume melting conditions
            nix_state_t%theta_i_sn_t(i,ksn) = rho_wet / rho_i
            nix_state_t%theta_w_sn_t(i,ksn) = 0.04_wp
            nix_state_t%alpha_sn_t(i) = alpha_wet
          ELSE
            ! Assume dry conditions
            nix_state_t%theta_i_sn_t(i,ksn) = rho_dry / rho_i
            nix_state_t%theta_w_sn_t(i,ksn) = 0.0_wp
            nix_state_t%alpha_sn_t(i) = alpha_dry
          ENDIF
          nix_state_t%age_sn_t(i,ksn)  = 3600._wp * new_snow_period + 1._wp  ! Assume missing snow is old
        ENDDO

      ! Case 4: more snow in analysis than in NIX
      ELSEIF (h_snow_in(i) .GT. h_snow(i)) THEN

        ! Set all inactive snow layers to 0. depth
        DO ksn = ke_snow, nix_state_t%top_sn_t(i)+1, -1
          nix_state_t%dzm_sn_t(i,ksn) = 0.0_wp
        ENDDO

        ! Correction to apply
        corr = h_snow_in(i) - h_snow(i)
        ! (1) First, inflate the surface layer to max_height_layer
        ksni = nix_state_t%top_sn_t(i)
        IF (corr .LE. max_height_layer - nix_state_t%dzm_sn_t(i,ksni)) THEN
          ! We only need to inflate the surface layer
          nix_state_t%dzm_sn_t(i,ksni) = nix_state_t%dzm_sn_t(i,ksni) + corr
          h_snow(i) = SUM(nix_state_t%dzm_sn_t(i,:))
        ELSE
          ! We set the surface layer to max_height_layer
          corr = corr - MAX(0._wp, max_height_layer - nix_state_t%dzm_sn_t(i,ksni))
          nix_state_t%dzm_sn_t(i,ksni) = MAX(max_height_layer, nix_state_t%dzm_sn_t(i,ksni))

          ! (2) Add more layers if possible
          IF (nix_state_t%top_sn_t(i) .LT. ke_snow .AND. corr .GT. min_newsnow_layer) THEN
            top_sn_new = MIN(ke_snow, nix_state_t%top_sn_t(i) + MAX(1, CEILING(corr / max_height_layer)))
            tmp = MIN(max_height_layer, corr / (top_sn_new - nix_state_t%top_sn_t(i)))
            ! Copy surface layer
            ksni = nix_state_t%top_sn_t(i)
            DO ksn = top_sn_new, nix_state_t%top_sn_t(i) + 1, -1   ! Need to loop in reverse, to avoid overwriting elements we still need
              nix_state_t%dzm_sn_t(i,ksn)     = tmp
              corr = corr - nix_state_t%dzm_sn_t(i,ksn)
              nix_state_t%t_sn_t(i,ksn)       = nix_state_t%t_sn_t(i,ksni)
              nix_state_t%t_sn_n_t(i,ksn+1)   = nix_state_t%t_sn_n_t(i,ksni+1)
              nix_state_t%t_sn_n_t(i,ksn)     = nix_state_t%t_sn_n_t(i,ksni)
              nix_state_t%theta_i_sn_t(i,ksn) = nix_state_t%theta_i_sn_t(i,ksni)
              nix_state_t%theta_w_sn_t(i,ksn) = nix_state_t%theta_w_sn_t(i,ksni)
              nix_state_t%age_sn_t(i,ksn)     = nix_state_t%age_sn_t(i,ksni)
            ENDDO
            nix_state_t%top_sn_t(i) = top_sn_new  ! assign new top level index
          ENDIF
          ! (3) Fill remaining layer capacity, starting from the top
          DO ksn = nix_state_t%top_sn_t(i), 1, -1
            IF (corr .LE. max_height_layer - nix_state_t%dzm_sn_t(i,ksn)) THEN
              ! Last correction to be applied
              nix_state_t%dzm_sn_t(i,ksn) = nix_state_t%dzm_sn_t(i,ksn) + corr
              corr = 0.0_wp
              EXIT
            ELSE
              ! We set the layer to max_height_layer
              corr = corr - MAX(0._wp, max_height_layer - nix_state_t%dzm_sn_t(i,ksn))
              nix_state_t%dzm_sn_t(i,ksn) = MAX(max_height_layer, nix_state_t%dzm_sn_t(i,ksn))
            ENDIF
          ENDDO
          ! (4) Any remaining correction needed is absorbed by the base layer
          nix_state_t%dzm_sn_t(i,1) = nix_state_t%dzm_sn_t(i,1) + corr
          corr = 0.0_wp
        ENDIF

        nix_state_t%hn_sn_t(i)  = 0.0_wp      ! reset new snow amounts - storage
        ! Update h_snow
        h_snow(i) = SUM(nix_state_t%dzm_sn_t(i,:))

      ELSE

        ! Case 5: less snow in analysis than in NIX, simply scale all layers
        corr = (h_snow_in(i) / h_snow(i))
        IF (h_snow_in(i) .LT. h_snow(i)) THEN

          h_snow(i) = 0.0_wp
          DO ksn = 1, nix_state_t%top_sn_t(i)
            nix_state_t%dzm_sn_t(i,ksn)  = nix_state_t%dzm_sn_t(i,ksn) * corr
            h_snow(i)                    = h_snow(i) + nix_state_t%dzm_sn_t(i,ksn)
          ENDDO
          nix_state_t%hn_sn_t(i) = 0.0_wp      ! reset new snow amounts - storage

        ENDIF

      ENDIF

    ENDDO

! =============================================================================
! - END subroutine: nix_snow_analysis
! ============================================================================

  END SUBROUTINE nix_snow_analysis


! =============================================================================
! + BEGIN subroutine: nix_init
! ============================================================================

  SUBROUTINE nix_init(nvec         , &
            &         ke_snow      , &
            &         ivstart      , &
            &         ivend        , &
            &         nix_state_t  , &
            &         h_snow       , & ! snow depth                        (m H2O)
            &         w_snow       , & ! snow water content       (TERRA)
            &         rho_snow     , & ! snow density             (TERRA)
            &         t_snow       , & ! snow surface temperature (TERRA)
            &         t_so         , & ! soil temperature in uppermost layer (TERRA)
            &         ta           , & ! air temperature
            &         glacier_mask   ) ! glacier mask

    ! Subroutine Arguments
    INTEGER, INTENT(IN)    :: &
                      nvec         , & ! array dimensions
                      ke_snow      , & ! number of snow layers
                      ivstart      , & ! start index for computations in the parallel program
                      ivend            ! end index for computations in the parallel program

    TYPE(t_nix_t), INTENT(INOUT) :: &
                      nix_state_t      ! NIX fields

    REAL (KIND = wp), DIMENSION(nvec), INTENT(INOUT) :: &
                      w_snow       , & ! snow water equivalent from TERRA
                      h_snow       , & ! snow depth
                      rho_snow     , & ! snow density
                      t_snow           ! snow surface temperature

    REAL    (KIND = wp), DIMENSION(nvec), INTENT(IN)  :: &
                      ta               ! air temperature

    REAL    (KIND = wp), DIMENSION(nvec), INTENT(IN)  :: &
                      t_so             ! soil temperature in uppermost layer

    LOGICAL, DIMENSION(nvec), INTENT(IN) :: &
                      glacier_mask     ! glacier mask

    ! Local variables
    INTEGER :: &
                      i            , & ! loop index horizontal
                      ksn          , & ! loop index vertical
                      ksn_b            ! loop index start

    REAL(KIND = wp), DIMENSION(nvec) :: &
                      wliq_snow        ! bulk liquid water content

    REAL(KIND = wp), PARAMETER :: &
                      h_snow_glacier = 1.0_wp   , & ! snow depth to be added on glaciers for cold starts (itype_nix_start == 2)
                      rho_snow_glacier = 100._wp    ! minimum snow density for the snow to be added on glaciers for cold starts (itype_nix_start == 2)


    CHARACTER(len=MAX_CHAR_LENGTH), PARAMETER ::  &
      &  routine = 'mo_nix_init:nix_init'

    REAL (KIND = wp) :: &
            z_incr                 , & ! helper variable to construct temperature profile
            theta_i_init           , & ! Layer initial ice content
            theta_w_init               ! Layer initial wetness

    REAL (KIND = wp), DIMENSION(nvec) :: &
            h_snow_in


    SELECT CASE ( itype_nix_start )

    ! ------------------------------------------------------------------------------
    ! Section 1 - Hard cold start - All snow is wiped out.
    ! ------------------------------------------------------------------------------

    CASE (1)

      CALL message(TRIM(routine), "itype_nix_start = 1: hard cold start")

      ! Set snow height and top index to zero
      DO i = ivstart, ivend

        CALL nix_state_t%reset(i, t_surf=t_so(i))

      END DO


    ! ------------------------------------------------------------------------------
    ! Section 2 - Soft cold start - Use mandatory analysis fiels to initiate
    ! ------------------------------------------------------------------------------

    CASE (2)

      CALL message(TRIM(routine), "itype_nix_start = 2: soft cold start")

      ! --------------------------
      ! Compute snow height and top layer index
      ! --------------------------

      DO i = ivstart, ivend ! initial horizontal loop

        ! Calculate h_snow from w_snow. It might by due to e.g. snow analysis, that there is no water equivalent,
        ! but a significant snow height
        IF (w_snow(i) .GT. 0.0_wp .AND. rho_snow(i) .GT. 0.0_wp) THEN
          h_snow(i) = MAX(h_snow(i), (w_snow(i) * rho_w) / rho_snow(i))
        ELSE
          h_snow(i) = MAX(h_snow(i), 0.0_wp)
          w_snow(i) = 0.0_wp
        ENDIF

        ! FIXNIX: since bulk liquid water content is not in our examples, assume 0.
        wliq_snow(i) = 0.0_wp

        IF (glacier_mask(i)) THEN
          ! Glacier are build up with a base layer, consisting of solid ice, with at least h_snow_glacier snow on top (that can also be ice)
          ! This requirement makes it easy to simply always use 10 layers, and always maintain a base layer of 10m deep
          h_snow(i) = MIN(MAX(h_snow(i), (nix_glacier_baselayer + h_snow_glacier)), (nix_glacier_baselayer + nix_max_snowheight))
          w_snow(i) = MIN( &
                        MAX(w_snow(i), &
                            (nix_glacier_baselayer * rho_i + MAX(0.0_wp, h_snow(i)-nix_glacier_baselayer) * rho_snow_glacier) / rho_w), &
                      h_snow(i) * rho_i / rho_w)
        ELSE
          w_snow(i) = w_snow(i) * (nix_max_snowheight / MAX(nix_max_snowheight, h_snow(i)))
          h_snow(i) = MIN(nix_max_snowheight, h_snow(i))
        ENDIF
        ! Some validity checks. Note we aim to maintain h_snow as provided, and adjust other inputs.
        IF (h_snow(i) .GT. 0.0_wp) THEN
          ! LWC can at most be 8% volumetric content
          IF(wliq_snow(i) / h_snow(i) > 0.08_wp) THEN
            CALL message (TRIM(routine), 'Volumetric liquid water content ('//TRIM(real2string(wliq_snow(i) / h_snow(i)))//') exceeds 0.08!')
          ENDIF
          wliq_snow(i) = MIN(0.08_wp, wliq_snow(i) / h_snow(i)) * h_snow(i)
          ! Dry density must be higher than 30 kg / m3, a reasonble lower limit for snow density
          IF(w_snow(i) < (30.0_wp / rho_w) * h_snow(i) + wliq_snow(i)) THEN
            CALL message (TRIM(routine), 'Dry snow density ('//TRIM(real2string(rho_w * (w_snow(i) - wliq_snow(i)) / h_snow(i)))//') below 30 kg/m3!')
          ENDIF
          w_snow(i) = MAX((30.0_wp / rho_w) * h_snow(i) + wliq_snow(i), w_snow(i))
          ! Bulk density must be lower than ice density, otherwise theta_i > 1.0
          IF(h_snow(i) < w_snow(i)) THEN
            CALL message (TRIM(routine), 'Bulk snow density ('//TRIM(real2string(rho_w * (w_snow(i) / h_snow(i))))//') exceeds rho_w = '//TRIM(real2string(rho_w))//' kg/m3!')
          ENDIF
          w_snow(i) = MIN(h_snow(i), w_snow(i))
          ! If melt water freezes and expands, air space must be available
          IF(h_snow(i) - (wliq_snow(i) * (rho_w / rho_i - 1.0_wp)) < w_snow(i)) THEN
            CALL message (TRIM(routine), 'Insufficient pore space!')
          ENDIF
          w_snow(i) = MIN(h_snow(i) - (wliq_snow(i) * (rho_w/ rho_i - 1.0_wp)), w_snow(i))
        ELSE
          IF (w_snow(i) .GT. 0.0_wp) THEN
            CALL message (TRIM(routine), 'Snow depth = 0, with SWE = '//TRIM(real2string(w_snow(i))))
            w_snow(i) = 0.0_wp
          ENDIF
          IF (wliq_snow(i) .GT. 0.0_wp) THEN
            CALL message (TRIM(routine), 'Snow depth = 0, with total LWC = '//TRIM(real2string(wliq_snow(i))))
            wliq_snow(i) = 0.0_wp
          ENDIF
        ENDIF

        IF(h_snow(i) .LT. min_newsnow_layer) THEN ! Not enough snow for a meaningful layer

          h_snow(i) = 0.0_wp
          nix_state_t%top_sn_t(i) = 0

        ELSEIF (h_snow(i) .LT. max_height_layer) THEN

          nix_state_t%top_sn_t(i) = 1

        ELSE

          IF (glacier_mask(i)) THEN
            ! Glaciers use at least 2 layers (basal ice layer, and one or more layer representing snow, or possible ice)
            nix_state_t%top_sn_t(i) = MAX(2, MIN(ke_snow, FLOOR((h_snow(i) - nix_glacier_baselayer) / max_height_layer) + 1))
          ELSE
            ! Derive number of snow layers from snow height
            nix_state_t%top_sn_t(i) = MAX(0, MIN(ke_snow, FLOOR(h_snow(i) / max_height_layer)))
          ENDIF
        ENDIF


        ! --------------------------
        ! Compute layer thickness from snow height
        ! --------------------------

        h_snow_in(i) = h_snow(i)

        DO ksn = ke_snow, 1, -1

          ! Setup the layer spacing
          IF (ksn .GT. nix_state_t%top_sn_t(i)) THEN
            nix_state_t%dzm_sn_t(i,ksn) = 0.0_wp
          ELSEIF (ksn .GT. 1 .AND. ksn .LE. nix_state_t%top_sn_t(i)) THEN
            nix_state_t%dzm_sn_t(i,ksn) = MIN(max_height_layer, (h_snow(i) / REAL(nix_state_t%top_sn_t(i), wp)) )
            h_snow_in(i) = h_snow_in(i) - nix_state_t%dzm_sn_t(i,ksn)
          ELSE
            ! the bottom layer takes all remaining snow depth
            nix_state_t%dzm_sn_t(i,ksn) = h_snow_in(i)
          ENDIF
        ENDDO ! end of ksn

        IF (glacier_mask(i)) THEN
          ! Take care of creating a solid ice base layer with fixed depth.
          ! The overstimated depth for the bottom layer, is added to the second layer.
          nix_state_t%dzm_sn_t(i,2) = nix_state_t%dzm_sn_t(i,2) + MAX(0.0_wp, nix_state_t%dzm_sn_t(i,1) - nix_glacier_baselayer)
          nix_state_t%dzm_sn_t(i,1) = nix_glacier_baselayer
        ENDIF

        ! --------------------------
        ! Assign snow temperatures
        ! --------------------------

        ! Nodal temperatures: FIXNIX: for glaciers: maybe better to assign t_so(i) as base layer temperature, and interpolate from layer 2 up.
        ! - assign top and bottom layer to soil and snow surface temperature
        ! - and interpolate linearly in between
        nix_state_t%t_sn_n_t(i,1) = MIN(t0_melt, t_so(i))                                   ! bottom node
        IF(nix_state_t%top_sn_t(i) .GE. 1) THEN

          nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+1) = MIN(t0_melt, t_snow(i))       ! top node

          IF (nix_state_t%top_sn_t(i) .GE. 2) THEN

            z_incr = ( ( nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+1) - nix_state_t%t_sn_n_t(i,1) ) &
                       / nix_state_t%top_sn_t(i) )
            DO ksn = 2, nix_state_t%top_sn_t(i)                               ! interpolate in between
              nix_state_t%t_sn_n_t(i,ksn) = nix_state_t%t_sn_n_t(i,ksn-1) + z_incr
            ENDDO ! end of ksn

          ENDIF

        ENDIF

        ! Diagnose element temperature from nodal temperature
        DO ksn=1,nix_state_t%top_sn_t(i)

          nix_state_t%t_sn_t(i,ksn) = 0.5_wp * (nix_state_t%t_sn_n_t(i,ksn) + nix_state_t%t_sn_n_t(i,ksn+1))

        ENDDO


        ! ---------------------------------
        ! Volumetric contents and layer age
        ! ---------------------------------
        ksn_b = 1
        IF (nix_state_t%top_sn_t(i) .GT. 0) THEN
          IF (glacier_mask(i)) THEN
            ! Create a solid ice base layer
            nix_state_t%theta_i_sn_t(i,1) = 1.0_wp                                ! 100% ice
            nix_state_t%theta_w_sn_t(i,1) = 0.0_wp                                ! No water
            nix_state_t%age_sn_t(i,1) = nix_glacier_baselayer_age                 ! Glacier layer age
            ! Properties of remaining snow layers
            ksn_b = 2
            ! Initial volumetric ice content
            IF ((h_snow(i) - nix_glacier_baselayer) .GT. 0._wp) THEN
              theta_i_init = (w_snow(i) - wliq_snow(i) - nix_glacier_baselayer * (rho_i / rho_w)) / (h_snow(i) - nix_glacier_baselayer)
              ! Ensure theta_i_init after conversion to volumetric content falls between 30 kg/m3 and ice density.
              theta_i_init = MAX(0.0327_wp, MIN(1.0_wp, theta_i_init * (rho_w / rho_i)))
              ! Initial volumetric water content
              theta_w_init = wliq_snow(i) / (h_snow(i) - nix_glacier_baselayer)
              ! Ensure valid limits for theta_w_init
              theta_w_init = MAX(0.0_wp, MIN(theta_w_init, (1._wp - theta_i_init) * (rho_i / rho_w)))
            ELSE
              theta_i_init = 0.3_wp
              theta_w_init = 0.0_wp
            ENDIF
          ELSE
            ! Properties of remaining snow layers
            theta_i_init = (w_snow(i) - wliq_snow(i)) * (rho_w / rho_i) / h_snow(i)
            theta_w_init = wliq_snow(i) / h_snow(i)
          ENDIF
        ENDIF

        ! Fill layer properties
        DO ksn = ksn_b, nix_state_t%top_sn_t(i), 1

          nix_state_t%theta_i_sn_t(i,ksn) = theta_i_init
          nix_state_t%theta_w_sn_t(i,ksn) = theta_w_init
          nix_state_t%age_sn_t(i,ksn)  = 3600._wp * new_snow_period + 1._wp  ! Cold start assumes snow is old

        ENDDO ! end of ksn

        ! Finalizing cold-start initializations
        nix_state_t%hn_sn_t(i) = 0.0_wp
        nix_state_t%alpha_sn_t(i) = 0.85_wp !!FIXNIX: correct for cold-start?

      ENDDO ! end of i


    ! ------------------------------------------------------------------------------
    ! Section 3 - Warm start - required nix fields are taken from initial condition
    ! ------------------------------------------------------------------------------

    CASE (3)

      CALL message(TRIM(routine), "itype_nix_start = 3: NIX fields will be taken from initial conditions")


    ! ------------------------------------------------------------------------------------------------------------------------------
    ! Section 4 - Warm start + snow analysis - required nix fields are taken from initial condition, applying corrections for h_snow
    ! ------------------------------------------------------------------------------------------------------------------------------

    CASE (4)

      CALL message(TRIM(routine), "itype_nix_start = 4: running snow analysis on NIX fields taken from initial conditions")

      DO i = ivstart, ivend

        h_snow_in(i) = h_snow(i)  ! Store incoming snow depth, possibly modified by snow analysis
        ! Ensure a properly defined surface temperature
        IF (nix_state_t%top_sn_t(i) .GE. 1) THEN
          ! Case of snow
          nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+1) = MIN(t0_melt, t_snow(i))
        ELSE
          ! Case of no snow, set to soil temperature
          nix_state_t%t_sn_n_t(i,1) = t_so(i)
        ENDIF
        ! Recalculate snow depth based on NIX fields
        h_snow(i) = 0.0_wp
        DO ksn = 1, nix_state_t%top_sn_t(i)
          h_snow(i) = h_snow(i) + nix_state_t%dzm_sn_t(i,ksn)
        ENDDO

      ENDDO

      CALL nix_snow_analysis(ivstart      , &
            &         ivend        , &
            &         nvec         , &
            &         ke_snow      , &
            &         nix_state_t  , & ! NIX state
            &         h_snow       , & ! initial snow depth
            &         h_snow_in    , & ! target snow depth from snow analysis
            &         t_so(:)      , & ! ground surface temperature to assign to the lowest node [K], when removing all snow
            &         ta             ) ! air temperature (K)

    END SELECT

    ! Finalize initializations by doing some final checks and setting TERRA bulk variable fields
    DO i = ivstart, ivend

      h_snow(i) = 0.0_wp

      DO ksn = 1, ke_snow

        IF (ksn .LE. nix_state_t%top_sn_t(i)) THEN
          nix_state_t%dzm_sn_t(i,ksn)     = MAX(0.001_wp, nix_state_t%dzm_sn_t(i,ksn)) ! Avoiding limited precision / rounding errors in grib files
          h_snow(i) = h_snow(i) + nix_state_t%dzm_sn_t(i,ksn)
          IF (itype_nix_start .GE. 3) THEN
            ! If age_sn_t is 0., it means it wasn't read in. In that case, set reasonable values.
            IF (nix_state_t%age_sn_t(i,ksn) < 1._wp) THEN
              IF (glacier_mask(i) .AND. nix_state_t%theta_i_sn_t(i,ksn) .GT. 0.98_wp) THEN
                nix_state_t%age_sn_t(i,ksn) = nix_glacier_baselayer_age
              ELSE
                nix_state_t%age_sn_t(i,ksn) = 3600._wp * new_snow_period + 1._wp
              ENDIF
            ENDIF
          ENDIF
        ELSE
          nix_state_t%t_sn_t(i,ksn)       = 0.0_wp
          nix_state_t%t_sn_n_t(i,ksn+1)   = 0.0_wp
          nix_state_t%theta_i_sn_t(i,ksn) = 0.0_wp
          nix_state_t%theta_w_sn_t(i,ksn) = 0.0_wp
          nix_state_t%dzm_sn_t(i,ksn)     = 0.0_wp
          nix_state_t%age_sn_t(i,ksn)     = 0.0_wp
        ENDIF

      END DO

      ! Recalculate bulk and 2D NIX fields
      IF (nix_state_t%top_sn_t(i) .EQ. 0) THEN
        ! In case of no snow cover, set bottom node to ground temperature
        nix_state_t%t_sn_n_t(i,1) = t_so(i)
      ENDIF
      nix_state_t%t_sn_sfc_t(i) = nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+1)

      nix_state_t%swe_sn_t(i)    = 0.0_wp
      nix_state_t%wliq_sn_t(i)   = 0.0_wp

      DO ksn = 1, nix_state_t%top_sn_t(i)

        nix_state_t%swe_sn_t(i)  = nix_state_t%swe_sn_t(i) + &
                                   & (nix_state_t%theta_i_sn_t(i,ksn) * (rho_i/rho_w) + &
                                   & nix_state_t%theta_w_sn_t(i,ksn)) * nix_state_t%dzm_sn_t(i,ksn)
        nix_state_t%wliq_sn_t(i) = nix_state_t%wliq_sn_t(i) + &
                                   & (nix_state_t%theta_w_sn_t(i,ksn)) * nix_state_t%dzm_sn_t(i,ksn)

      END DO

      ! Reset runoff
      nix_state_t%runoff_sn_t(i) = 0.0_wp

      ! Initialize all helper arrays to 0
      nix_state_t%swflx_sn_abs_t(i,:) = 0.0_wp
      nix_state_t%shflx_sn_t(i)       = 0.0_wp
      nix_state_t%lhflx_sn_t(i)       = 0.0_wp
      nix_state_t%tch_sn_t(i)         = 0.0_wp

      ! Set TERRA bulk variables for tiles running NIX

      ! SWE
      w_snow(i) = nix_state_t%swe_sn_t(i)
      ! Snow surface temperature
      IF (nix_state_t%top_sn_t(i) .GT. 0) THEN
        t_snow(i) = nix_state_t%t_sn_sfc_t(i)
      ELSE
        t_snow(i) = t_so(i)
      ENDIF
      ! Calculate bulk snow density
      IF (h_snow(i) .EQ. 0.0_wp) THEN
        rho_snow(i) = 250.0_wp   ! Note: rho_snow should never be 0.0_wp, because that results in division by zero elsewhere
      ELSE
        rho_snow(i) = (w_snow(i) / h_snow(i)) * rho_w
      ENDIF


    END DO


! =============================================================================
! - END subroutine: nix_init
! ============================================================================

  END SUBROUTINE nix_init


  SUBROUTINE nix_init_adjust_tso_tsnow(p_nix_state, jc, jb, jt, delta_te)

    ! Subroutine Arguments
    TYPE(t_nix), TARGET, INTENT(INOUT) :: &
                      p_nix_state           ! Global NIX state at domain jg

    INTEGER, INTENT(IN) ::                &
                      jc                , & ! grid point index
                      jb                , & ! block index
                      jt                    ! tile index

    REAL (KIND = wp), INTENT(IN) ::       &
                      delta_te              ! temperature increment to apply [K]

    ! Local variables
    INTEGER ::        jk                    ! snow layer node index
    REAL (KIND = wp) :: tmp_d           , & ! helper variable: keep track of depth below surface       [ m ]
                        f                   ! helper variable: correction factor                       [ - ]

    IF (.NOT. lnix) RETURN

    IF (.NOT. ASSOCIATED(p_nix_state%top_sn_t)) RETURN

    tmp_d = 0._wp
    DO jk = p_nix_state%top_sn_t(jc,jb,jt) + 1, 1, -1

      ! Distribute the correction factor over depth
      IF (tmp_d < 0.10_wp      .OR. jk .GE. p_nix_state%top_sn_t(jc,jb,jt)) THEN
        ! Less than 10 cm depth, or the nodes belonging to the uppermost layer
        f = 1._wp
      ELSE IF (tmp_d < 0.20_wp .OR. jk .GE. p_nix_state%top_sn_t(jc,jb,jt)-2) THEN
        ! Less than 20 cm depth, or the nodes belonging to the two layers below the surface layer
        f = 0.5_wp
      ELSE
        f = 0._wp
      END IF
      IF (jk > 1) tmp_d = tmp_d + p_nix_state%dzm_sn_t(jc,jk-1,jb,jt)

      ! Temperature adjustment cannot exceed melting point
      p_nix_state%t_sn_n_t(jc,jk,jb,jt) = MIN(t0_melt, p_nix_state%t_sn_n_t(jc,jk,jb,jt) + f * delta_te)
      ! If adjacent layers contain water, the nodal temperature cannot be lowered below melting point
      IF (jk .GT. 1) THEN
        ! Layer below the node
        IF (p_nix_state%theta_w_sn_t(jc,jk-1,jb,jt) .GT. 0._wp .AND. f * delta_te .LT. 0._wp) THEN
          p_nix_state%t_sn_n_t(jc,jk,jb,jt) = MAX(t0_melt, p_nix_state%t_sn_n_t(jc,jk,jb,jt))
        ENDIF
      ENDIF
      IF (jk .LE. p_nix_state%top_sn_t(jc,jb,jt)) THEN
        ! Layer above the node
        IF (p_nix_state%theta_w_sn_t(jc,jk,jb,jt) .GT. 0._wp .AND. f * delta_te .LT. 0._wp) THEN
          p_nix_state%t_sn_n_t(jc,jk,jb,jt) = MAX(t0_melt, p_nix_state%t_sn_n_t(jc,jk,jb,jt))
        ENDIF
      ENDIF
    ENDDO

  END SUBROUTINE nix_init_adjust_tso_tsnow

!------------------------------------------------------------------------------
! End of module mo_nix_init
!------------------------------------------------------------------------------

END MODULE mo_nix_init
