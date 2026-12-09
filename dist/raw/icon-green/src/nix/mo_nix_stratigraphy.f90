! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!> Swiss snow cover scheme NIX (i.e. latin for snow)
!  Module: functions to handle the snow layering in NIX

! ------------------------------------------------------------------------------
! Begin of module mo_nix_stratigraphy
! ------------------------------------------------------------------------------

MODULE mo_nix_stratigraphy

  USE mo_kind,                    ONLY: wp

  USE mo_nix_types,               ONLY: t_nix_t, nix_state_t_is_glacier
  USE mo_nix_constants,           ONLY: rho_i, min_newsnow_layer, nix_glacier_baselayer
  USE mo_nix_config,              ONLY: itype_nix_alb, max_height_layer, &
                                        alpha_sn_max, new_snow_period, new_snow_subperiod
  USE mo_nix_snow_util,           ONLY: calc_hcap, calc_rho

! ------------------------------------------------------------------------------
! DECLARATIONS
! ------------------------------------------------------------------------------

IMPLICIT NONE

PRIVATE

CHARACTER(LEN = *), PARAMETER :: modname = 'mo_nix_stratigraphy'

!------------------------------------------------------------------------------
! Anything public?
!------------------------------------------------------------------------------

PUBLIC :: nix_stratigraphy
PUBLIC :: split_bottom_layer

CONTAINS

! =============================================================================
! + Begin subroutine: nix_stratigraphy
! ============================================================================

  SUBROUTINE nix_stratigraphy(nvec, ivstart, ivend     , &
            &                 ke_snow, nix_state_t     , &
            &                 rho_hn, dt, lacc, acc_async_queue)


    ! Subroutine Arguments
    INTEGER, INTENT(IN)   :: &
                  nvec          , & ! < array dimensions
                  ivstart       , & ! < start index for computations in the parallel program
                  ivend             ! < end index for computations in the parallel program

    INTEGER, INTENT(IN)  ::  &
                  ke_snow             ! number of snow layers

    TYPE(t_nix_t), INTENT(INOUT) :: &
                  nix_state_t         ! NIX fields

    REAL    (KIND = wp), DIMENSION(nvec),  INTENT(INOUT) :: &
                  rho_hn              ! new snow density                           (kg/m3)

    REAL    (KIND = wp), INTENT(IN) :: &
                  dt                   ! time step                                  (s)

    LOGICAL, INTENT(IN) :: lacc            ! OpenACC flag
    INTEGER, INTENT(IN) :: acc_async_queue ! OpenACC queue number

    ! Local variables

    INTEGER ::                               &
                   i                       , &   ! loop index in x-direction
                   ksn                     , &   ! loop index in z-direction (snow layers)
                   im1                     , &   ! index for layer merging
                   im2                           ! index for layer merging

    REAL    (KIND = wp) ::                   &
                   dzm_sn_new              , &   ! new surface layer depth in case of snowfall (m)
                   hcap_sn                 , &   ! Helper variable: heat capacity * density of snow layer                 [J / K / m3]
                   hcap_sn_l                     ! Helper variable: heat capacity * density of adjecent lower snow layer  [J / K / m3]

    LOGICAL :: lznew_layer                 , &   ! flag if new layer should be created
               lzage                       , &   ! flag if layer age should be considered to decide on layering
               is_glacier                  , &   ! flag if this point is a glacier
               cond1, cond2a, cond2b             ! flags for merge conditions


    ! ------------------------------------------------------------------------------
    ! Begin subroutine
    ! ------------------------------------------------------------------------------
    !$ACC DATA PRESENT(ivend) ASYNC(acc_async_queue) IF(lacc)

    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(acc_async_queue) IF(lacc)

    ! Increase layer ages
    !$ACC LOOP GANG VECTOR
    DO i = ivstart, ivend

      !$ACC LOOP SEQ
      DO ksn = 1, nix_state_t%top_sn_t(i)
        IF (dt < HUGE(nix_state_t%age_sn_t(i,ksn)) - nix_state_t%age_sn_t(i,ksn)) THEN ! Prevent overflow
          nix_state_t%age_sn_t(i,ksn) = nix_state_t%age_sn_t(i,ksn) + dt
        ENDIF
      ENDDO

    ENDDO

    ! Set if we should consider layer age to decide on layering
    lzage = (new_snow_period /= 0 .AND. new_snow_subperiod /= 0)

    !$ACC LOOP GANG VECTOR PRIVATE(dzm_sn_new, lznew_layer, is_glacier, cond1, cond2a, cond2b, im1, im2, hcap_sn, hcap_sn_l)
    DO i = ivstart, ivend

      IF (.NOT.(nix_state_t%hn_sn_t(i) .GT. 0._wp)) CYCLE

      ! Check if glacier point
      is_glacier = nix_state_t_is_glacier(nix_state_t, i)

      ! Determine if we want to create a new layer
      IF (nix_state_t%top_sn_t(i) .EQ. 0) THEN
        lznew_layer = .TRUE.
      ELSE
        IF (nix_state_t%dzm_sn_t(i,nix_state_t%top_sn_t(i)) + nix_state_t%hn_sn_t(i) .GT. max_height_layer  &
            .OR. (lzage .AND. nix_state_t%age_sn_t(i,nix_state_t%top_sn_t(i)) .GT. 3600._wp * new_snow_subperiod)) THEN
              lznew_layer = .TRUE.
        ELSE
          lznew_layer = .FALSE.
        ENDIF
      ENDIF

      IF((.NOT. lznew_layer)                                         &   ! There is snowfall, and we can add to an existing layer, ...
          .OR. nix_state_t%hn_sn_t(i) .GT. min_newsnow_layer) THEN       ! ... or there needs to be sufficient new snow to consider snowfall

        IF (lznew_layer .AND. nix_state_t%top_sn_t(i) .EQ. ke_snow) THEN

          ! -----------------------
          ! Merge two layers, when we want to create a new layer, but we already reached the maximum number of layers
          ! -----------------------

          ! Determine which layers to merge:

          ! the lower layer index for merging
          IF (is_glacier) THEN
            IF(nix_state_t%age_sn_t(i,1) - nix_state_t%age_sn_t(i,2) .LT. dt) THEN
              im1 = 1   ! Given layer age, 2nd layer is part of glacier. Thus, merge it back into ice reservoir.
            ELSE
              im1 = 2   ! For glacier, default merge layer 2 and 3, unless conditions below are met
            ENDIF
          ELSE
            im1 = 1   ! Default case, merge layer 1 and 2, unless conditions below are met
          ENDIF

          IF (lzage .AND. ((.NOT. is_glacier) .OR. im1 .EQ. 2)) THEN  ! Note: for glaciers AND when im1==1, this indicates that we already determined which layers we would like to merge
            ! Find the first adjacent layer pairs that are either both older than new_snow_subperiod hours, or from the same new_snow_subperiod hours block
            ! If no such layers are found, then it defaults to merging the bottom layer
            !$ACC LOOP SEQ
            DO ksn = im1, nix_state_t%top_sn_t(i)-1, 1
              ! Condition 1: the two layers should, when combined, not exceed max_height_layer
              cond1 = (nix_state_t%dzm_sn_t(i, ksn) + nix_state_t%dzm_sn_t(i, ksn+1) .LT. max_height_layer)
              ! Condition 2a: the two layer should be older than the new_snow_period ...
              cond2a = (nix_state_t%age_sn_t(i, ksn) .GT. (3600._wp * new_snow_period) .AND. &
                        nix_state_t%age_sn_t(i, ksn+1) .GT. (3600._wp * new_snow_period))
              ! Condition 2b: ... or the two layer should be from within the same subperiod
              cond2b = (ABS(nix_state_t%age_sn_t(i, ksn+1) - nix_state_t%age_sn_t(i, ksn)) &
                       .LT. (3600._wp * new_snow_subperiod))

              IF (cond1 .AND. (cond2a .OR. cond2b)) THEN
                ! We found the best layer combination to merge
                im1 = ksn
                EXIT
              ENDIF

            ENDDO

          ENDIF

          im2 = im1 + 1   ! the upper layer index for merging is fixed given im1

          hcap_sn               =   calc_hcap(nix_state_t%theta_i_sn_t(i,im2), nix_state_t%theta_w_sn_t(i,im2)) &
                                  * calc_rho (nix_state_t%theta_i_sn_t(i,im2), nix_state_t%theta_w_sn_t(i,im2))
          hcap_sn_l             =   calc_hcap(nix_state_t%theta_i_sn_t(i,im1), nix_state_t%theta_w_sn_t(i,im1)) &
                                  * calc_rho (nix_state_t%theta_i_sn_t(i,im1), nix_state_t%theta_w_sn_t(i,im1))

          nix_state_t%theta_i_sn_t(i,im1) = (nix_state_t%theta_i_sn_t(i,im2)*nix_state_t%dzm_sn_t(i,im2)    &
                                            + nix_state_t%theta_i_sn_t(i,im1)*nix_state_t%dzm_sn_t(i,im1))   &
                                            / (nix_state_t%dzm_sn_t(i,im2) + nix_state_t%dzm_sn_t(i,im1))      ! volumetric ice content

          nix_state_t%theta_w_sn_t(i,im1) = (nix_state_t%theta_w_sn_t(i,im2)*nix_state_t%dzm_sn_t(i,im2)    &
                                            + nix_state_t%theta_w_sn_t(i,im1)*nix_state_t%dzm_sn_t(i,im1))   &
                                            / (nix_state_t%dzm_sn_t(i,im2) + nix_state_t%dzm_sn_t(i,im1))      ! volumetric water content

          nix_state_t%t_sn_t(i,im1) = ( nix_state_t%t_sn_t(i,im2)*nix_state_t%dzm_sn_t(i,im2) * hcap_sn   &
                                        + nix_state_t%t_sn_t(i,im1)*nix_state_t%dzm_sn_t(i,im1) * hcap_sn_l ) &
                                        / (nix_state_t%dzm_sn_t(i,im2) * hcap_sn + nix_state_t%dzm_sn_t(i,im1) * hcap_sn_l ) ! layer temperature (element)

          nix_state_t%t_sn_n_t(i,im1+1) = 2.0_wp * nix_state_t%t_sn_t(i,im1) - nix_state_t%t_sn_n_t(i,im1)  ! adjusting nodal temperature for the upper node of the merged cell

          IF ((.NOT. is_glacier) .OR. (nix_state_t%age_sn_t(i,im1) .LT. nix_state_t%age_sn_t(i,1) + dt)) THEN
            ! Do not adjust age of im1 if layer im1 is a glacier layer
            nix_state_t%age_sn_t(i,im1)  = (nix_state_t%age_sn_t(i,im2)*nix_state_t%dzm_sn_t(i,im2)     &
                                            + nix_state_t%age_sn_t(i,im1)*nix_state_t%dzm_sn_t(i,im1))    &
                                            / (nix_state_t%dzm_sn_t(i,im2) + nix_state_t%dzm_sn_t(i,im1))       ! Layer age
          ENDIF

          nix_state_t%dzm_sn_t(i,im1)  = nix_state_t%dzm_sn_t(i,im2) + nix_state_t%dzm_sn_t(i,im1)            ! layer thickness

          ! -----------------------------
          ! Move layers down to free top layer
          ! -----------------------------

          !$ACC LOOP SEQ
          DO ksn = im2, nix_state_t%top_sn_t(i)-1
            nix_state_t%dzm_sn_t(i,ksn)     = nix_state_t%dzm_sn_t(i,ksn+1)
            nix_state_t%age_sn_t(i,ksn)     = nix_state_t%age_sn_t(i,ksn+1)
            nix_state_t%theta_i_sn_t(i,ksn) = nix_state_t%theta_i_sn_t(i,ksn+1)
            nix_state_t%theta_w_sn_t(i,ksn) = nix_state_t%theta_w_sn_t(i,ksn+1)
            nix_state_t%t_sn_t(i,ksn)       = nix_state_t%t_sn_t(i,ksn+1)
            IF (ksn .EQ. im2) THEN
              ! We need to take an energy-conserving average of the nodal temperatures
              hcap_sn_l =   hcap_sn   ! heat capacity of layer ksn
              hcap_sn   =   calc_hcap(nix_state_t%theta_i_sn_t(i,ksn+1), nix_state_t%theta_w_sn_t(i,ksn+1)) &
                          * calc_rho (nix_state_t%theta_i_sn_t(i,ksn+1), nix_state_t%theta_w_sn_t(i,ksn+1))
              nix_state_t%t_sn_n_t(i,ksn)   = (nix_state_t%t_sn_n_t(i,ksn) * hcap_sn_l + nix_state_t%t_sn_n_t(i,ksn+1) * hcap_sn) &
                                              / (hcap_sn_l + hcap_sn)

            ELSE
              nix_state_t%t_sn_n_t(i,ksn)   = nix_state_t%t_sn_n_t(i,ksn+1)
            ENDIF
          ENDDO
          ! Surface node
          nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)) = nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+1)

          ! Update top layer index
          nix_state_t%top_sn_t(i) = nix_state_t%top_sn_t(i) - 1

          IF (is_glacier) THEN
            nix_state_t%dzm_sn_t(i,1)     = nix_glacier_baselayer
            nix_state_t%theta_i_sn_t(i,1) = 1.0_wp
            nix_state_t%theta_w_sn_t(i,1) = 0.0_wp
          ENDIF
        ENDIF

        IF (lznew_layer) THEN

          ! -------------------
          ! Add new snow layer and assign properties
          ! -------------------

          ! Limit top layer index it can/should only be ke_snow here
          nix_state_t%top_sn_t(i) = MIN(nix_state_t%top_sn_t(i) + 1, ke_snow)

          ! Assign properties
          nix_state_t%age_sn_t(i,nix_state_t%top_sn_t(i))     = dt / 2.0_wp
          nix_state_t%dzm_sn_t(i,nix_state_t%top_sn_t(i))     = nix_state_t%hn_sn_t(i)

          nix_state_t%theta_i_sn_t(i,nix_state_t%top_sn_t(i)) = rho_hn(i) / rho_i
          nix_state_t%theta_w_sn_t(i,nix_state_t%top_sn_t(i)) = 0.0_wp           ! new snow is always dry

          nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i) + 1) = nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i))
          nix_state_t%t_sn_t(i,nix_state_t%top_sn_t(i))       = 0.5_wp * (nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)) + &
                                                                          nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+1))
        ELSE

          ! -----------------------
          ! Increase top layer thickness
          ! -----------------------

          dzm_sn_new = nix_state_t%dzm_sn_t(i,nix_state_t%top_sn_t(i)) + nix_state_t%hn_sn_t(i)

          nix_state_t%theta_i_sn_t(i,nix_state_t%top_sn_t(i)) =                                                            &
              (nix_state_t%theta_i_sn_t(i,nix_state_t%top_sn_t(i)) * nix_state_t%dzm_sn_t(i,nix_state_t%top_sn_t(i))       &
              + (nix_state_t%hn_sn_t(i)*(rho_hn(i)/rho_i))) / dzm_sn_new
          nix_state_t%theta_w_sn_t(i,nix_state_t%top_sn_t(i)) =                                                            &
              nix_state_t%theta_w_sn_t(i,nix_state_t%top_sn_t(i)) * nix_state_t%dzm_sn_t(i,nix_state_t%top_sn_t(i))        &
              / dzm_sn_new

          nix_state_t%dzm_sn_t(i,nix_state_t%top_sn_t(i)) = dzm_sn_new

        ENDIF

        ! Reset snow albedo
        IF (itype_nix_alb > 0) THEN
          IF (lznew_layer .AND. nix_state_t%top_sn_t(i) == 1) THEN
            ! First addition of snow:
            nix_state_t%alpha_sn_t(i) = 0.8_wp
          ELSE
            ! Per cm new snow, albedo increases by 0.01
            nix_state_t%alpha_sn_t(i) = MIN(alpha_sn_max, nix_state_t%alpha_sn_t(i) + nix_state_t%hn_sn_t(i))
          ENDIF
        ENDIF

        ! Reset new snow storage
        nix_state_t%hn_sn_t(i) = 0.0_wp

      ENDIF ! if enough new snow to consider snowfall ...

    END DO ! end of i
    !$ACC END PARALLEL
    !$ACC END DATA



! =============================================================================
! - END subroutine: nix_stratigraphy
! ============================================================================

  END SUBROUTINE nix_stratigraphy



! =============================================================================
! + Begin subroutine: split_bottom_layer
! ============================================================================

  SUBROUTINE split_bottom_layer(ivstart, ivend, ke_snow,            &
            &                   nix_state_t, lacc, acc_async_queue)

    ! Subroutine Arguments
    INTEGER, INTENT(IN)   :: &
                  ivstart       , & ! < start index for computations in the parallel program
                  ivend             ! < end index for computations in the parallel program

    INTEGER, INTENT(IN)  ::  &
                  ke_snow             ! number of snow layers

    TYPE(t_nix_t), INTENT(INOUT) :: &
                  nix_state_t         ! NIX fields

    LOGICAL, INTENT(IN) :: lacc            ! OpenACC flag
    INTEGER, INTENT(IN) :: acc_async_queue ! OpenACC queue number

    ! Local variables
    INTEGER ::           &
                   i            , &   ! loop index in x-direction
                   ksn          , &   ! loop index in z-direction (snow layers)
                   ksn_b              ! loop index bottom layer

    LOGICAL ::    is_glacier          ! flag if this point is a glacier


    ! ------------------------------------------------------------------------------
    ! Begin subroutine
    ! ------------------------------------------------------------------------------

    !$ACC DATA PRESENT(ivend) ASYNC(acc_async_queue) IF(lacc)
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(acc_async_queue) IF(lacc)
    !$ACC LOOP GANG VECTOR PRIVATE(ksn_b, is_glacier)
    DO i = ivstart, ivend

      is_glacier = nix_state_t_is_glacier(nix_state_t, i)
      ! Determine the snow base layer
      IF (is_glacier) THEN
        IF (nix_state_t%top_sn_t(i) .EQ. 1) THEN
          ! Only one layer, split the bottom layer
          ksn_b = 1
        ELSE
          IF (nix_state_t%dzm_sn_t(i,2) .GT. 2.0_wp*max_height_layer) THEN
            ! For glaciers, preferably split the lowest snow layer
            ksn_b = 2
          ELSE
            ! The lowest snow layer is already shallow enough, split the ice reservoir layer
            ksn_b = 1
          ENDIF
        ENDIF
      ELSE
        ! Default for non-glaciers: split the bottom layer
        ksn_b = 1
      ENDIF

      IF (nix_state_t%top_sn_t(i) .GE. ksn_b                                        &
          .AND. nix_state_t%top_sn_t(i) .LT. ke_snow                                &
          .AND. nix_state_t%dzm_sn_t(i,ksn_b) .GT. 2.0_wp*max_height_layer) THEN

        ! -----------------------
        ! Move layers up
        ! -----------------------
        nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+2) = nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+1)
        !$ACC LOOP SEQ
        DO ksn = nix_state_t%top_sn_t(i)+1, ksn_b+2, -1
          nix_state_t%dzm_sn_t(i,ksn)     = nix_state_t%dzm_sn_t(i,ksn-1)
          nix_state_t%age_sn_t(i,ksn)     = nix_state_t%age_sn_t(i,ksn-1)
          nix_state_t%theta_i_sn_t(i,ksn) = nix_state_t%theta_i_sn_t(i,ksn-1)
          nix_state_t%theta_w_sn_t(i,ksn) = nix_state_t%theta_w_sn_t(i,ksn-1)
          nix_state_t%t_sn_t(i,ksn)       = nix_state_t%t_sn_t(i,ksn-1)
          nix_state_t%t_sn_n_t(i,ksn)     = nix_state_t%t_sn_n_t(i,ksn-1)
        ENDDO

        ! -----------------------
        ! Split bottom layer
        ! -----------------------
        nix_state_t%top_sn_t(i)             = nix_state_t%top_sn_t(i) + 1

        nix_state_t%dzm_sn_t(i,ksn_b+1)     = max_height_layer
        nix_state_t%dzm_sn_t(i,ksn_b)       = nix_state_t%dzm_sn_t(i,ksn_b) - nix_state_t%dzm_sn_t(i,ksn_b+1)
        nix_state_t%age_sn_t(i,ksn_b+1)     = nix_state_t%age_sn_t(i,ksn_b)

        nix_state_t%theta_i_sn_t(i,ksn_b+1) = nix_state_t%theta_i_sn_t(i,ksn_b)
        nix_state_t%theta_w_sn_t(i,ksn_b+1) = nix_state_t%theta_w_sn_t(i,ksn_b)

        ! New center node temperature obtained from the linear temperature gradient
        ! across the bottom element
        nix_state_t%t_sn_n_t(i,ksn_b+1)     = nix_state_t%t_sn_n_t(i,ksn_b) + &
            ((nix_state_t%t_sn_n_t(i,ksn_b+2) - nix_state_t%t_sn_n_t(i,ksn_b)) / &
            (nix_state_t%dzm_sn_t(i,ksn_b+1) + nix_state_t%dzm_sn_t(i,ksn_b))) * nix_state_t%dzm_sn_t(i,ksn_b)

        ! Recalculate layer temperatures
        nix_state_t%t_sn_t(i,ksn_b)         = .5 * (nix_state_t%t_sn_n_t(i,ksn_b)   + nix_state_t%t_sn_n_t(i,ksn_b+1))
        nix_state_t%t_sn_t(i,ksn_b+1)       = .5 * (nix_state_t%t_sn_n_t(i,ksn_b+1) + nix_state_t%t_sn_n_t(i,ksn_b+2))

      ENDIF

      ! Fix glacier base layer, which might have been reduced by the code above, if a layer was split off
      IF (is_glacier) THEN
        nix_state_t%dzm_sn_t(i,1) = nix_glacier_baselayer
      ENDIF

    ENDDO ! end of i
    !$ACC END PARALLEL
    !$ACC END DATA


! =============================================================================
! - END subroutine: nix_stratigraphy
! ============================================================================

  END SUBROUTINE split_bottom_layer


!------------------------------------------------------------------------------
! End of module mo_nix_stratigraphy
!------------------------------------------------------------------------------

END MODULE mo_nix_stratigraphy
