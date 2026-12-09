! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!> Swiss snow cover scheme NIX (i.e. latin for snow)
!  Module: calculating snow compaction

! ------------------------------------------------------------------------------
! Begin of module mo_nix_settling
! ------------------------------------------------------------------------------

MODULE mo_nix_settling

USE mo_kind,                    ONLY: wp

USE mo_nix_types,               ONLY: t_nix_t            , &
                                      nix_state_t_is_glacier

USE mo_nix_constants,           ONLY: rho_i, min_newsnow_layer, nix_glacier_baselayer
USE mo_nix_config,              ONLY: min_height_layer   , &
                                      tune_a_eta         , &
                                      tune_b_eta         , &
                                      tune_c_eta         , &
                                      tune_eta_0         , &
                                      new_snow_period, new_snow_subperiod

USE mo_physical_constants,      ONLY: t0_melt => tmelt   , & ! absolute zero for temperature
                                      rho_w   => rhoh2o  , & ! density of liquid water (kg/m^3)
                                      g       => grav        ! [m/s2] av. gravitational acceleration
USE mo_nix_snow_util,           ONLY: calc_hcap          , & ! Calculates bulk snow heat capacity
                                      calc_rho               ! Calculates bulk snow density

! ------------------------------------------------------------------------------
! DECLARATIONS
! ------------------------------------------------------------------------------

IMPLICIT NONE

PRIVATE

!------------------------------------------------------------------------------
! Anything public?
!------------------------------------------------------------------------------

PUBLIC :: aggregate_layers
PUBLIC :: settling

CONTAINS

! =============================================================================
! + Begin subroutine: aggregate_layers
! ============================================================================

  SUBROUTINE aggregate_layers(ivstart, ivend, ke_snow, nix_state_t, dt, lacc, acc_async_queue)

    ! Subroutine arguments
    INTEGER, INTENT(IN)                          :: &
                 ivstart            , & ! < start index for computations in the parallel program
                 ivend                  ! < end index for computations in the parallel program

    INTEGER, INTENT(IN)                          :: &
                 ke_snow                ! < number of snow layers

    TYPE(t_nix_t), INTENT(INOUT) :: &
                 nix_state_t            ! NIX fields

    REAL (KIND=wp), INTENT(IN)  :: &
                 dt

    LOGICAL, INTENT(IN) :: lacc            ! OpenACC flag
    INTEGER, INTENT(IN) :: acc_async_queue ! OpenACC queue number


    ! Local variables
    INTEGER ::           &
                 i,j,k                  , &
                 ksn                    , &
                 ksn_b

    LOGICAL :: do_aggregate             , & ! Flag if layer can be aggregated
               is_glacier                   ! Flag if this point is a glacier
    REAL (KIND=wp) ::                     &
                 hcap_sn                , & ! Helper variable: heat capacity * density of snow layer                 [J / K / m3]
                 hcap_sn_l                  ! Helper variable: heat capacity * density of adjecent lower snow layer  [J / K / m3]


    ! ------------------------------------------------------------------------------
    ! + Aggregate Layers
    ! ------------------------------------------------------------------------------

    !$ACC DATA PRESENT(ivend) ASYNC(acc_async_queue) IF(lacc)
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(acc_async_queue) IF(lacc)
    !$ACC LOOP GANG VECTOR PRIVATE(j, do_aggregate, is_glacier, ksn_b, hcap_sn, hcap_sn_l)
    DO i = ivstart, ivend

      IF(nix_state_t%top_sn_t(i) .GE. 2) THEN ! snow on the ground, more than 1 layer required for any aggregation to be possible

        is_glacier = nix_state_t_is_glacier(nix_state_t, i)
        ! Aggregate profile if feasible - layers might have melted during phase change and/or are too thin after settling
        IF (is_glacier) THEN
          ksn_b = 2
        ELSE
          ksn_b = 1
        ENDIF
        !$ACC LOOP SEQ
        DO ksn = nix_state_t%top_sn_t(i), ksn_b+1, -1

          ! Check if layer ksn needs to be aggregated
          IF (ksn .EQ. nix_state_t%top_sn_t(i)) THEN
            do_aggregate = (nix_state_t%dzm_sn_t(i,ksn) .LT. .5_wp*min_newsnow_layer .OR. nix_state_t%theta_i_sn_t(i,ksn) .LT. 0.01_wp)
          ELSE
            do_aggregate = (nix_state_t%dzm_sn_t(i,ksn) .LT. min_height_layer .OR. nix_state_t%theta_i_sn_t(i,ksn) .LT. 0.01_wp)
          ENDIF
          ! Special case in case we want to keep track of layer ages
          IF (new_snow_period .GT. 0 .AND. new_snow_subperiod .GT. 0) THEN
            ! We want to keep track of layer ages
            IF (ABS(nix_state_t%age_sn_t(i, ksn) - nix_state_t%age_sn_t(i, ksn-1)) .GT. (3600._wp * new_snow_subperiod) &  ! The upper and lower layer differ too much in age
                .AND. nix_state_t%age_sn_t(i,ksn)     .LT. (3600._wp * new_snow_period)                                 &  ! ... and the upper layer is still within the period of interest
                .AND. nix_state_t%theta_i_sn_t(i,ksn) .GT. 0.05_wp                                                      &  ! ... and still has some ice content
                .AND. nix_state_t%dzm_sn_t(i,ksn)     .GT. .1_wp * min_height_layer) THEN                                  ! ... and is still reasonably thick
              do_aggregate = .FALSE.                                                                                       ! ... we don't merge
            ENDIF
          ENDIF
          ! Check now if the bottom layer needs to be aggregated
          IF (ksn .EQ. ksn_b+1) THEN
            IF (nix_state_t%dzm_sn_t(i,ksn-1) .LT. min_height_layer .OR. nix_state_t%theta_i_sn_t(i,ksn-1) .LT. 0.01_wp) THEN
              do_aggregate = .TRUE.
            ENDIF
          ENDIF

          IF (do_aggregate) THEN

            hcap_sn_l             =   calc_hcap(nix_state_t%theta_i_sn_t(i,ksn-1), nix_state_t%theta_w_sn_t(i,ksn-1)) &
                                    * calc_rho (nix_state_t%theta_i_sn_t(i,ksn-1), nix_state_t%theta_w_sn_t(i,ksn-1))
            hcap_sn               =   calc_hcap(nix_state_t%theta_i_sn_t(i,ksn)  , nix_state_t%theta_w_sn_t(i,ksn))   &
                                    * calc_rho (nix_state_t%theta_i_sn_t(i,ksn)  , nix_state_t%theta_w_sn_t(i,ksn))

            IF(nix_state_t%dzm_sn_t(i,ksn) + nix_state_t%dzm_sn_t(i,ksn-1) .GT. 0.0_wp .AND. &
               hcap_sn + hcap_sn_l .GT. 0.0_wp) THEN

              ! Aggregate with lower layer - Adjust properties ...
              nix_state_t%theta_i_sn_t(i,ksn-1) = (nix_state_t%theta_i_sn_t(i,ksn)*nix_state_t%dzm_sn_t(i,ksn)         &
                                                  + nix_state_t%theta_i_sn_t(i,ksn-1)*nix_state_t%dzm_sn_t(i,ksn-1))   &
                                                  / (nix_state_t%dzm_sn_t(i,ksn) + nix_state_t%dzm_sn_t(i,ksn-1))      ! volumetric ice content

              nix_state_t%theta_i_old(i,ksn-1) = (nix_state_t%theta_i_old(i,ksn)*nix_state_t%dzm_sn_t(i,ksn)           &
                                                 + nix_state_t%theta_i_old(i,ksn-1)*nix_state_t%dzm_sn_t(i,ksn-1))     &
                                                 / (nix_state_t%dzm_sn_t(i,ksn) + nix_state_t%dzm_sn_t(i,ksn-1))       ! old volumetric ice content

              nix_state_t%theta_w_sn_t(i,ksn-1) = (nix_state_t%theta_w_sn_t(i,ksn)*nix_state_t%dzm_sn_t(i,ksn)         &
                                                  + nix_state_t%theta_w_sn_t(i,ksn-1)*nix_state_t%dzm_sn_t(i,ksn-1))   &
                                                  / (nix_state_t%dzm_sn_t(i,ksn) + nix_state_t%dzm_sn_t(i,ksn-1))      ! volumetric water content

              nix_state_t%t_sn_t(i,ksn-1) = ( nix_state_t%t_sn_t(i,ksn)*nix_state_t%dzm_sn_t(i,ksn) * hcap_sn         &
                                            + nix_state_t%t_sn_t(i,ksn-1)*nix_state_t%dzm_sn_t(i,ksn-1) * hcap_sn_l ) &
                                            / (nix_state_t%dzm_sn_t(i,ksn)*hcap_sn + nix_state_t%dzm_sn_t(i,ksn-1) * hcap_sn_l ) ! layer temperature (element)

              IF ((.NOT. is_glacier) .OR. (nix_state_t%age_sn_t(i,ksn-1) .LT. nix_state_t%age_sn_t(i,1) + dt)) THEN
                ! Do not adjust age of ksn-1 if layer ksn-1 is a glacier layer
                nix_state_t%age_sn_t(i,ksn-1) = (nix_state_t%age_sn_t(i,ksn)*nix_state_t%dzm_sn_t(i,ksn)       &
                                                 + nix_state_t%age_sn_t(i,ksn-1)*nix_state_t%dzm_sn_t(i,ksn-1))  &
                                                 / (nix_state_t%dzm_sn_t(i,ksn) + nix_state_t%dzm_sn_t(i,ksn-1))       ! Layer age
              ENDIF

              nix_state_t%dzm_sn_t(i,ksn-1) = nix_state_t%dzm_sn_t(i,ksn) + nix_state_t%dzm_sn_t(i,ksn-1)              ! layer thickness

              nix_state_t%t_sn_n_t(i,ksn) = 2.0_wp * nix_state_t%t_sn_t(i,ksn-1) - nix_state_t%t_sn_n_t(i,ksn-1)       ! adjusting nodal temperature for the upper node of the merged cell

            ENDIF

            ! Set layer depth to 0, to mark for removal
            nix_state_t%dzm_sn_t(i,ksn)      = 0.0_wp

            ! ... and reset properties: FIXNIX: this should not be necessary, can be removed
            nix_state_t%age_sn_t(i,ksn)      = 0.0_wp
            nix_state_t%theta_i_sn_t(i,ksn)  = 0.0_wp
            nix_state_t%theta_w_sn_t(i,ksn)  = 0.0_wp

            nix_state_t%t_sn_t(i,ksn)        = 0.0_wp

            nix_state_t%theta_i_old(i,ksn)   = 0.0_wp

            IF (is_glacier .AND. ksn-1 .EQ. 1) THEN
              ! If a layer merged with the glacier base layer, reset base layer properties
              nix_state_t%dzm_sn_t(i,1)     = nix_glacier_baselayer
              nix_state_t%theta_i_sn_t(i,1) = 1.0_wp
              nix_state_t%theta_w_sn_t(i,1) = 0.0_wp
            ENDIF
          ENDIF

        ENDDO ! end of ksn

        ! Move layers accordingly and find new top index
        j = 0
        !$ACC LOOP SEQ
        DO k = 1,nix_state_t%top_sn_t(i),1

          IF (nix_state_t%dzm_sn_t(i,k) .GT. 0._wp) then

            j=j+1

            nix_state_t%dzm_sn_t(i,j)      = nix_state_t%dzm_sn_t(i,k)
            nix_state_t%age_sn_t(i,j)      = nix_state_t%age_sn_t(i,k)
            nix_state_t%theta_i_sn_t(i,j)  = nix_state_t%theta_i_sn_t(i,k)
            nix_state_t%theta_w_sn_t(i,j)  = nix_state_t%theta_w_sn_t(i,k)
            nix_state_t%t_sn_t(i,j)        = nix_state_t%t_sn_t(i,k)

            nix_state_t%t_sn_n_t(i,j)      = nix_state_t%t_sn_n_t(i,k)
            nix_state_t%t_sn_n_t(i,j+1)    = nix_state_t%t_sn_n_t(i,k+1)

            nix_state_t%theta_i_old(i,j)   = nix_state_t%theta_i_old(i,k)

          ENDIF

        ENDDO
        nix_state_t%top_sn_t(i) = j

        ! Reset layer properties. FIXNIX: should not be necessary
        !$ACC LOOP SEQ
        DO ksn = nix_state_t%top_sn_t(i)+1, ke_snow, 1

          nix_state_t%dzm_sn_t(i,ksn)      = 0.0_wp
          nix_state_t%age_sn_t(i,ksn)      = 0.0_wp
          nix_state_t%theta_i_sn_t(i,ksn)  = 0.0_wp
          nix_state_t%theta_w_sn_t(i,ksn)  = 0.0_wp
          nix_state_t%theta_i_old(i,ksn)   = 0.0_wp

          nix_state_t%t_sn_t(i,ksn)        = 0.0_wp
          nix_state_t%t_sn_n_t(i,ksn+1)    = 0.0_wp

        ENDDO

      ENDIF ! snow on the ground, more than 1 layer

      IF(nix_state_t%top_sn_t(i) .EQ. 1 .AND. &
        (nix_state_t%dzm_sn_t(i,1) .LT. .5_wp * min_newsnow_layer .OR. nix_state_t%theta_i_sn_t(i,1) .LT. 0.01_wp)) THEN
        ! Remove very thin last layer
        ! Add mass to runoff:
        nix_state_t%runoff_sn_t(i) = nix_state_t%runoff_sn_t(i) + &
          (nix_state_t%theta_i_sn_t(i,1) * (rho_i / rho_w) + nix_state_t%theta_w_sn_t(i,1)) * &
          nix_state_t%dzm_sn_t(i,1) * rho_w
        ! Reset top_sn
        nix_state_t%top_sn_t(i) = 0
        ! FIXNIX: Resetting other layer properties should not be necessary, remove later:
        nix_state_t%dzm_sn_t(i,1)      = 0.0_wp
        nix_state_t%age_sn_t(i,1)      = 0.0_wp
        nix_state_t%theta_i_sn_t(i,1)  = 0.0_wp
        nix_state_t%theta_w_sn_t(i,1)  = 0.0_wp
        nix_state_t%theta_i_old(i,1)   = 0.0_wp
      ENDIF

    ENDDO ! end of i
    !$ACC END PARALLEL
    !$ACC END DATA


! =============================================================================
! - END subroutine: aggregate_layers
! ============================================================================

  END SUBROUTINE aggregate_layers



! =============================================================================
! + Begin subroutine: settling
! ============================================================================


  SUBROUTINE settling(ivstart, ivend, nix_state_t, &
       &              dt, lacc, acc_async_queue)

    ! Subroutine arguments
    INTEGER, INTENT(IN)                          :: &
                 ivstart            , & ! < start index for computations in the parallel program
                 ivend                  ! < end index for computations in the parallel program

    TYPE(t_nix_t), INTENT(INOUT) :: &
                 nix_state_t            ! NIX fields

    REAL (KIND=wp), INTENT(IN)  :: &
                 dt

    LOGICAL, INTENT(IN) :: lacc            ! OpenACC flag
    INTEGER, INTENT(IN) :: acc_async_queue ! OpenACC queue number


    ! Local variables
    INTEGER ::           &
                 i                  , &
                 ksn

    REAL (KIND = wp) :: &
                 rate_1             , & ! settling rate for ice loss (s**-1)
                 rate_2             , & ! overburden stress (s**-1)
                 overburden         , & ! overburden load
                 tot_rate           , & ! total settling rates (s**-1)
                 ddz                    ! change of layer thickness

    REAL (KIND = wp)                          :: &
                 dz_old             , & ! old layer thickness before settling     (m)
                 dz_max             , & ! maximum allowed settling                (m)
                 dz_new                 ! new layer thickness after settling      (m)

    ! After Vionnet (2012) see mo_nix_nml.f90 might have been modified
    REAL (KIND=wp) ::  &

                 a_eta            , &   !  default  0.1_wp
                 b_eta            , &   !           0.023_wp
                 c_eta            , &   !           250.0_wp
                 eta_0                  !           7.62237E6_wp

     REAL (KIND = wp) :: &

                 rho_sn              , &
                 mass_sn             , &
                 f1                  , &
                 f2                  , &
                 eta


    ! ------------------------------------------------------------------------------
    ! + Start settling routine
    ! ------------------------------------------------------------------------------

    ! ----------------------
    ! Calculate settling rate
    ! ---------------------

    !$ACC DATA PRESENT(ivend) ASYNC(acc_async_queue) IF(lacc)
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(acc_async_queue) IF(lacc)
    !$ACC LOOP GANG VECTOR PRIVATE(rate_1, rate_2, overburden, tot_rate, ddz, dz_old, dz_max, dz_new) &
    !$ACC   PRIVATE(rho_sn, mass_sn, f1, f2, eta)
    DO i = ivstart, ivend

      IF(nix_state_t%top_sn_t(i) .GE. 1) THEN

        ! ----------------------
        ! Initalizations
        ! ----------------------

        ! Use ICON namelist values for calculation of eta
        a_eta = tune_a_eta
        b_eta = tune_b_eta
        c_eta = tune_c_eta
        eta_0 = tune_eta_0

        ddz          = 0.0_wp   ! total change in layer thickness
        overburden   = 0.0_wp   ! overburden stress (weight of the overlying layers times g)

        !$ACC LOOP SEQ
        DO ksn = nix_state_t%top_sn_t(i), 1, -1

          ! Reset values for settling rates
          rate_1    = 0.0_wp      ! due to ice loss
          rate_2    = 0.0_wp      ! due to overburden stress

          tot_rate  = 0.0_wp      ! total settliing rate

          dz_old    = 0.0_wp      ! old layer thickness (before settling) ...
          dz_new    = 0.0_wp      ! ... and after settling

          ! ----------------------
          ! Calculate settling rate
          ! ---------------------

          rho_sn  = calc_rho(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn))
          mass_sn = nix_state_t%dzm_sn_t(i,ksn) * rho_sn
          !  Settling due to loss of ice
          IF(nix_state_t%theta_i_sn_t(i,ksn) < nix_state_t%theta_i_old(i,ksn)) THEN ! melting ocured in that layers
            rate_1 = -1.0_wp/dt * MAX(0.0_wp,  &
                                      (nix_state_t%theta_i_old(i,ksn) - nix_state_t%theta_i_sn_t(i,ksn)) / nix_state_t%theta_i_old(i,ksn) )
          ENDIF

          ! Settling due to overburden stress - Vionnet (2012)
          f1   = 1.0_wp / (1.0_wp + 60.0_wp * ((nix_state_t%theta_w_sn_t(i,ksn)*rho_w*nix_state_t%dzm_sn_t(i,ksn)) &
                                                / (rho_w * nix_state_t%dzm_sn_t(i,ksn))))
          f2   = 4.0_wp

          eta = f1 * f2 * eta_0 * (rho_sn/c_eta) * exp(a_eta*(t0_melt - nix_state_t%t_sn_t(i,ksn)) + b_eta*rho_sn)
          rate_2 = -1.0_wp * (overburden + (mass_sn*g/2.0_wp)) / eta

          ! Increase overburden stress FIXNIX: Include slope angle (overburden = m*g*cos(alpha))
          overburden = overburden + (mass_sn * g)

          ! ----------------------
          ! Calculate change
          ! ---------------------

          ! ... of all (ice loss, overburden, destructive) settling rates (1/s)
          tot_rate = (rate_1*dt) + (rate_2*dt)

          ! ... of layer thickness, i.e. sum over all layers (m)
          ddz      = ddz + MAX(-1.0_wp * nix_state_t%dzm_sn_t(i,ksn), nix_state_t%dzm_sn_t(i,ksn) * tot_rate)

          dz_old = nix_state_t%dzm_sn_t(i,ksn)
          ! Maximum allowed settling is given by depleting all pore space. Note that we also account for expanding melt water, when it would refreeze.
          dz_max = MIN(0.0_wp, -0.99_wp * dz_old * (1.0_wp - nix_state_t%theta_i_sn_t(i, ksn)                      &
                                                    - nix_state_t%theta_w_sn_t(i, ksn) * (rho_w / rho_i)))
          dz_new = dz_old + MAX(dz_max, nix_state_t%dzm_sn_t(i,ksn) * tot_rate)

          ! ... volumetric contents
          nix_state_t%theta_i_sn_t(i,ksn) = MAX(0.0_wp, nix_state_t%theta_i_sn_t(i,ksn) * (dz_old / dz_new))    ! ice content
          nix_state_t%theta_w_sn_t(i,ksn) = MAX(0.0_wp, nix_state_t%theta_w_sn_t(i,ksn) * (dz_old / dz_new))    ! water content

          ! ... of layer thickness (m)
          nix_state_t%dzm_sn_t(i,ksn) = dz_new

        ENDDO ! ksn

      ENDIF

    ENDDO ! end of i
    !$ACC END PARALLEL
    !$ACC END DATA


! =============================================================================
! - END subroutine: settling
! ============================================================================

  END SUBROUTINE settling


!------------------------------------------------------------------------------
! End of module mo_nix_settling
!------------------------------------------------------------------------------

END MODULE mo_nix_settling
