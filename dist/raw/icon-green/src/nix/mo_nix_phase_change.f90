! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!> Swiss snow cover scheme NIX (i.e. latin for snow)
!  Module: calculating phase changes in snow

! ------------------------------------------------------------------------------
! Begin of module mo_nix_phase_change
! ------------------------------------------------------------------------------

MODULE mo_nix_phase_change

USE mo_kind,                    ONLY: wp

USE mo_physical_constants,      ONLY: t0_melt => tmelt   , & ! absolute zero for temperature
                                      lh_f    => alf     , & ! latent heat of fusion
                                      rho_w   => rhoh2o      ! density of liquid water (kg/m^3)

USE mo_nix_types,               ONLY: t_nix_t

USE mo_nix_constants,           ONLY: theta_r, theta_s, rho_i
USE mo_nix_snow_util,           ONLY: calc_rho, calc_hcap

! ------------------------------------------------------------------------------
! DECLARATIONS
! ------------------------------------------------------------------------------

IMPLICIT NONE

PRIVATE

!------------------------------------------------------------------------------
! Anything public?
!------------------------------------------------------------------------------

PUBLIC :: phase_change


CONTAINS

! =============================================================================
! + Begin subroutine: phase_change
! ============================================================================

  SUBROUTINE phase_change(nvec, ivstart, ivend, nix_state_t, run_mask, meltrate, dt, lacc, acc_async_queue)

    ! Subroutine arguments
    INTEGER, INTENT(IN)                          :: &
                 nvec               , & ! < array dimensions
                 ivstart            , & ! < start index for computations in the parallel program
                 ivend                  ! < end index for computations in the parallel program

    TYPE(t_nix_t), INTENT(INOUT) :: &
                 nix_state_t            ! < NIX fields

    LOGICAL, DIMENSION(nvec), INTENT(IN) :: &
                 run_mask               ! < Mask whether or not to run

    REAL (KIND=wp), DIMENSION(nvec), INTENT(INOUT)  :: &
                 meltrate               ! < Snow meltrate [kg/(m^2 s)].

    REAL (KIND=wp), INTENT(IN)  :: &
                 dt

    LOGICAL, INTENT(IN) :: lacc            ! OpenACC flag
    INTEGER, INTENT(IN) :: acc_async_queue ! OpenACC queue number

    ! Local variables
    INTEGER ::           &
                 i                  , &
                 ksn

    REAL (KIND = wp) ::  &
                 rho_sn             , & ! density
                 dT_sub_melt        , & ! difference between current temperature and melting temperature
                 A_sub_melt         , & ! coefficient A_sub_melt (see notes below)
                 dtheta_i           , & ! change in volumetric ice content
                 dtheta_w           , & ! change in volumetric water content
                 q_rest             , & !
                 hcap               , & ! Helper variable: heat capacity * density of snow layer           [J / K / m3]
                 hcap2                  ! Helper variable: heat capacity * density of adjacent snow layer  [J / K / m3]


    !$ACC DATA PRESENT(ivend) ASYNC(acc_async_queue) IF(lacc)


    ! ------------------------------------------------------------------------------
    ! + Calculate phase change
    ! ------------------------------------------------------------------------------


    ! ---------------------------
    ! + Melting
    ! ---------------------------

    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(acc_async_queue) IF(lacc)
    !$ACC LOOP GANG VECTOR PRIVATE(rho_sn, dT_sub_melt, A_sub_melt, dtheta_i, dtheta_w, q_rest)
    DO i = ivstart, ivend

      IF(nix_state_t%top_sn_t(i) .GE. 1 .AND. run_mask(i)) THEN ! snow on the ground

        q_rest = 0.0_wp

        !$ACC LOOP SEQ
        DO ksn = nix_state_t%top_sn_t(i), 1, -1

          IF(nix_state_t%t_sn_t(i,ksn) .GE. t0_melt &
             .AND. nix_state_t%theta_i_sn_t(i,ksn) .GT. 0.0_wp) THEN

            ! --------------------
            ! Now see if any melting is going on -- this implies that
            ! (1) the temperature of the element is above/equal the melting temperature
            ! (2) there is something to melt and
            ! (3) there is enough room to place the meltwater
            ! --------------------

            ! difference dT between actual melting temperature and layer temperature
            dT_sub_melt = 0.0_wp
            dT_sub_melt = t0_melt - nix_state_t%t_sn_t(i,ksn)

            ! --------------------
            ! Now we take into account that there might be some extra energy that could
            ! not be used by the element above because of complete melting
            ! --------------------
            rho_sn = calc_rho(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn))
            dT_sub_melt = dT_sub_melt - (q_rest / (calc_hcap(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn)) &
                                          * rho_sn * nix_state_t%dzm_sn_t(i,ksn)))

            ! Only do it when there is real potential to melt
            IF(dT_sub_melt .LT. 0.0_wp) THEN

              ! --------------------
              ! Determine the DECREASE in ice content and the INCREASE of water
              ! content. Adapt A_sub_melt to compute mass changes
              ! --------------------

              A_sub_melt = (calc_hcap(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn)) * rho_sn) / (rho_i * lh_f)
              dtheta_i   = A_sub_melt * dT_sub_melt
              dtheta_w   = - (rho_i / rho_w) * dtheta_i

              ! --------------------
              ! It could happen that there is enough energy available to melt more ice
              ! than is present. You can only melt so much ice as is there ....
              ! --------------------
              IF( (nix_state_t%theta_i_sn_t(i,ksn) + dtheta_i) .LT. 0.0_wp) THEN
                dtheta_i = - nix_state_t%theta_i_sn_t(i,ksn)
                dtheta_w = - (rho_i / rho_w) * dtheta_i
                dT_sub_melt = dtheta_i / A_sub_melt
              ENDIF


              ! --------------------
              ! It could also be that you are trying to produce more water than is allowed.
              ! --------------------
              IF( (nix_state_t%theta_w_sn_t(i,ksn) + dtheta_w) .GT. theta_s) THEN
                dtheta_w = theta_s - nix_state_t%theta_w_sn_t(i,ksn)
                dtheta_i = - (rho_w/rho_i) *dtheta_w
                dT_sub_melt = dtheta_i / A_sub_melt
              ENDIF

              ! --------------------
              ! Reset/Recalculate properties
              ! --------------------

              ! Layer temperature and transfered energy
              nix_state_t%t_sn_t(i,ksn) = nix_state_t%t_sn_t(i,ksn) + dT_sub_melt
              IF(nix_state_t%t_sn_t(i,ksn) .LE. t0_melt) THEN
                q_rest       = 0.0_wp
              ELSE
                q_rest = calc_hcap(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn)) &
                                    * rho_sn * nix_state_t%dzm_sn_t(i,ksn) * (nix_state_t%t_sn_t(i,ksn) - t0_melt)
              ENDIF
              ! if melting occured it can only be at melt point
              nix_state_t%t_sn_t(i,ksn)     = t0_melt
              nix_state_t%t_sn_n_t(i,ksn)   = t0_melt
              nix_state_t%t_sn_n_t(i,ksn+1) = t0_melt

              ! Contents of ice, water and air
              nix_state_t%theta_i_sn_t(i,ksn) = nix_state_t%theta_i_sn_t(i,ksn) + dtheta_i
              nix_state_t%theta_w_sn_t(i,ksn) = nix_state_t%theta_w_sn_t(i,ksn) + dtheta_w

              ! Update meltrate
              meltrate(i) = meltrate(i) - dtheta_i * nix_state_t%dzm_sn_t(i,ksn) * rho_i / dt

            ENDIF ! check actual melt conditions

          ENDIF ! check melt conditions

        ENDDO ! ksn

      ENDIF ! snow on the ground

    ENDDO ! end of i
    !$ACC END PARALLEL


    ! ---------------------------
    ! + Freezing
    ! ---------------------------
    !FIXNIX: this kernel can be combined with the kernel above?
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(acc_async_queue) IF(lacc)
    !$ACC LOOP GANG VECTOR PRIVATE(rho_sn, dT_sub_melt, A_sub_melt, dtheta_i, dtheta_w, hcap, hcap2)
    DO i = ivstart, ivend

      IF(nix_state_t%top_sn_t(i) .GE. 1 .AND. run_mask(i)) THEN ! snow on the ground

        !$ACC LOOP SEQ
        DO  ksn = nix_state_t%top_sn_t(i), 1, -1

          IF(nix_state_t%t_sn_t(i,ksn) .LT. t0_melt .AND. nix_state_t%theta_w_sn_t(i,ksn) .GT. theta_r) THEN

            ! -------------------------------------------
            ! Freezing within the snowpack can occur if
            ! (1) the temperature of the element is below freezing and
            ! (2) if water is present to be refrozen
            ! -------------------------------------------

            ! Difference dT between actual layer temperature and freezing temperature
            dT_sub_melt = 0.0_wp
            dT_sub_melt = t0_melt - nix_state_t%t_sn_t(i,ksn)

            ! Adapt A_sub_melt to compute mass change
            rho_sn = calc_rho(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn))
            A_sub_melt = (calc_hcap(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn)) * rho_sn) / (rho_i * lh_f)

            ! Compute change in volumetric contenst
            dtheta_i = A_sub_melt * dT_sub_melt
            dtheta_w = -(rho_i/rho_w) * dtheta_i

            ! Make sure that there is enough water to refreeze
            IF( (nix_state_t%theta_w_sn_t(i,ksn) + dtheta_w) .LT. theta_r) THEN
              dtheta_w = -ABS(nix_state_t%theta_w_sn_t(i,ksn) - theta_r)
              dtheta_i = -(rho_w / rho_i) * dtheta_w
              dT_sub_melt       = dtheta_i / A_sub_melt
            ENDIF

            ! See if the layer is pure ice
            IF( (nix_state_t%theta_i_sn_t(i,ksn) + theta_r + dtheta_i) .GE. 1.0_wp) THEN
              dtheta_w = - ABS(nix_state_t%theta_w_sn_t(i,ksn) - theta_r)
              dtheta_i = - (rho_w/rho_i) * dtheta_w
              nix_state_t%theta_i_sn_t(i,ksn)  = 1.0_wp - theta_r
              nix_state_t%theta_w_sn_t(i,ksn)  = theta_r
            ELSE
              nix_state_t%theta_i_sn_t(i,ksn) = nix_state_t%theta_i_sn_t(i,ksn) + dtheta_i
              nix_state_t%theta_w_sn_t(i,ksn) = nix_state_t%theta_w_sn_t(i,ksn) + dtheta_w
            ENDIF

            ! --------------------
            ! Reset/Recalculate properties
            ! --------------------

            ! Set some limits
            IF(nix_state_t%theta_w_sn_t(i,ksn) .GE. 1.0_wp) THEN
              nix_state_t%theta_w_sn_t(i,ksn) = 1.0_wp
            ENDIF

            ! Update nodal temperature
            hcap = nix_state_t%dzm_sn_t(i,ksn) * calc_hcap(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn)) &
                                               * calc_rho (nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn))
            IF (ksn .GT. 1) THEN
              ! Shared node
              hcap2 = nix_state_t%dzm_sn_t(i,ksn-1) * calc_hcap(nix_state_t%theta_i_sn_t(i,ksn-1), nix_state_t%theta_w_sn_t(i,ksn-1)) &
                                                    * calc_rho (nix_state_t%theta_i_sn_t(i,ksn-1), nix_state_t%theta_w_sn_t(i,ksn-1))
              nix_state_t%t_sn_n_t(i,ksn)   = nix_state_t%t_sn_n_t(i,ksn)   + (hcap / (hcap + hcap2)) * dT_sub_melt
            ELSE
              ! Bottom node
              nix_state_t%t_sn_n_t(i,ksn)   = nix_state_t%t_sn_n_t(i,ksn)   + dT_sub_melt
            ENDIF
            IF (ksn .LT. nix_state_t%top_sn_t(i)) THEN
              ! Shared node
              hcap2 = nix_state_t%dzm_sn_t(i,ksn+1) * calc_hcap(nix_state_t%theta_i_sn_t(i,ksn+1), nix_state_t%theta_w_sn_t(i,ksn+1)) &
                                                    * calc_rho (nix_state_t%theta_i_sn_t(i,ksn+1), nix_state_t%theta_w_sn_t(i,ksn+1))
              nix_state_t%t_sn_n_t(i,ksn+1) = nix_state_t%t_sn_n_t(i,ksn+1) + (hcap / (hcap + hcap2)) * dT_sub_melt
            ELSE
              ! Top node
              nix_state_t%t_sn_n_t(i,ksn+1) = nix_state_t%t_sn_n_t(i,ksn+1) + dT_sub_melt
            ENDIF

          ENDIF ! freeze check

        ENDDO ! ksn

        ! Verify node temperatures, and recalculate layer temperatures
        !$ACC LOOP SEQ
        DO ksn = nix_state_t%top_sn_t(i), 1, -1

          hcap = nix_state_t%dzm_sn_t(i,ksn) * calc_hcap(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn)) &
                                             * calc_rho (nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn))
          IF (ksn .GT. 1) THEN
            hcap2 = nix_state_t%dzm_sn_t(i,ksn-1) * calc_hcap(nix_state_t%theta_i_sn_t(i,ksn-1), nix_state_t%theta_w_sn_t(i,ksn-1)) &
                                                  * calc_rho (nix_state_t%theta_i_sn_t(i,ksn-1), nix_state_t%theta_w_sn_t(i,ksn-1))
          ELSE
            hcap2 = 0.0_wp
          ENDIF

          IF (nix_state_t%t_sn_n_t(i,ksn+1) .GT. t0_melt) THEN
            nix_state_t%t_sn_n_t(i, ksn)   = MIN(t0_melt,                                                                   &
                                                 nix_state_t%t_sn_n_t(i, ksn) + (nix_state_t%t_sn_n_t(i, ksn+1) - t0_melt)  &
                                                 * hcap / (hcap + hcap2))
            nix_state_t%t_sn_n_t(i, ksn+1) = t0_melt
          ENDIF
          ! For the lowest layer, also the bottom node needs to be verified
          IF (ksn .EQ. 1 .AND. nix_state_t%t_sn_n_t(i,1) .GT. t0_melt ) THEN
            IF (nix_state_t%top_sn_t(i) .GT. 1) THEN
              hcap2 = nix_state_t%dzm_sn_t(i,ksn+1) * calc_hcap(nix_state_t%theta_i_sn_t(i,ksn+1), nix_state_t%theta_w_sn_t(i,ksn+1)) &
                                                    * calc_rho (nix_state_t%theta_i_sn_t(i,ksn+1), nix_state_t%theta_w_sn_t(i,ksn+1))
            ELSE
              hcap2 = 0.0_wp
            ENDIF
            nix_state_t%t_sn_n_t(i, ksn+1) = MIN(t0_melt,                                                                   &
                                                 nix_state_t%t_sn_n_t(i, ksn+1) + (nix_state_t%t_sn_n_t(i, ksn) - t0_melt)  &
                                                 * hcap / (hcap + hcap2))
            nix_state_t%t_sn_n_t(i, ksn) = t0_melt
          ENDIF

        ENDDO

        ! Update layer temperature
        !$ACC LOOP SEQ
        DO ksn = nix_state_t%top_sn_t(i), 1, -1
          nix_state_t%t_sn_t(i,ksn)     = 0.5_wp * (nix_state_t%t_sn_n_t(i,ksn) + nix_state_t%t_sn_n_t(i,ksn+1))
        ENDDO

      ENDIF ! there is snow or not

    ENDDO ! end loop over horizontal pixels
    !$ACC END PARALLEL
    !$ACC END DATA


! =============================================================================
! - END subroutine: phase_change
! ============================================================================

  END SUBROUTINE phase_change


!------------------------------------------------------------------------------
! End of module mo_nix_phase_change
!------------------------------------------------------------------------------

END MODULE mo_nix_phase_change
