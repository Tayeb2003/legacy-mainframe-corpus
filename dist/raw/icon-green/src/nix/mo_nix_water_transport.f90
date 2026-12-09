! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!> Swiss snow cover scheme NIX (i.e. latin for snow)
!  Module: calculating water transport inside the snowpack

! ------------------------------------------------------------------------------
! Begin of module mo_nix_water_transport
! ------------------------------------------------------------------------------

MODULE mo_nix_water_transport

  USE mo_kind,                    ONLY: wp

  USE mo_physical_constants,      ONLY: t0_melt => tmelt   , & ! absolute zero for temperature
                                        lh_f    => alf     , & ! latent heat of fusion
                                        rho_w   => rhoh2o      ! density of liquid water (kg/m^3)

  USE mo_nix_types,               ONLY: t_nix_t

  USE mo_nix_constants,           ONLY: rho_i
  USE mo_nix_snow_util,           ONLY: calc_rho, calc_res_wat_cont, calc_hcap

  USE sfc_terra_data,             ONLY: eps_div

! ------------------------------------------------------------------------------
! DECLARATIONS
! ------------------------------------------------------------------------------

IMPLICIT NONE

PRIVATE

!------------------------------------------------------------------------------
! Anything public?
!------------------------------------------------------------------------------

PUBLIC :: surface_mass_flux
PUBLIC :: water_transport



CONTAINS

! =============================================================================
! + Begin subroutine: surface_mass_flux
! ============================================================================

  SUBROUTINE surface_mass_flux(nvec, ivstart, ivend, nix_state_t, run_mask, dt, lacc, acc_async_queue)

    ! Subroutine arguments
    INTEGER, INTENT(IN)                          :: &
                 nvec               , & ! < array dimensions
                 ivstart            , & ! < start index for computations in the parallel program
                 ivend                  ! < end index for computations in the parallel program

    TYPE(t_nix_t), INTENT(INOUT) :: &
                 nix_state_t            ! NIX fields

    LOGICAL, DIMENSION(nvec), INTENT(IN) :: &
                 run_mask               ! < Mask whether or not to run

    REAL (KIND=wp), INTENT(IN) :: &
                 dt                     ! time step

    LOGICAL, INTENT(IN) :: lacc            ! OpenACC flag
    INTEGER, INTENT(IN) :: acc_async_queue ! OpenACC queue number

    ! Local variables
    INTEGER      :: &

                 top_sn_old         , & ! temporary variable
                 i                  , & ! loop index in x-direction
                 ksn                    ! loop index in z-direction (snow layers)

    REAL (KIND = wp)        :: &

                 qhflx_sn_store   , & ! variable to keep track of used qhflx_sn [kg/m^2/s]
                 dL               , & ! change of layer thickness
                 dM               , & ! change of layer mass
                 M                , & ! initial mass and volmetric content (water of ice)
                 rho_sn           , & ! snow layer density (kg/m3)
                 dzm_sn_old           ! save old value of layer thickness


    ! ------------------------------------------------------------------------------
    ! + Water Transport
    ! ------------------------------------------------------------------------------

    !$ACC DATA PRESENT(ivend) ASYNC(acc_async_queue) IF(lacc)
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(acc_async_queue) IF(lacc)
    !$ACC LOOP GANG VECTOR PRIVATE(qhflx_sn_store, dL, dM, M, rho_sn, dzm_sn_old, top_sn_old)
    DO i = ivstart, ivend

      ! Assign mass flux associated with latent heat flux to local variable to avoid nullification
      qhflx_sn_store = nix_state_t%qhflx_sn_t(i)


      ! -----------------------------------------------------------------------
      ! + Compute Sublimation/Deposition/Condensation/Evaporation
      ! -----------------------------------------------------------------------

      IF(nix_state_t%top_sn_t(i) .GE. 1 .AND. run_mask(i)) THEN ! snow on the ground

        ! Initiate some values
        dL   = 0.0_wp
        dM   = 0.0_wp
        M    = 0.0_wp

        ! --------------------------
        ! Latent heat flux towards the surface - mass gain
        ! ---------------------------

        IF(qhflx_sn_store .GT. 0.0_wp) THEN  ! add mass

          dM = qhflx_sn_store * dt           ! calculate mass change
          qhflx_sn_store = 0.0_wp            ! reset moisture flux, i.e., full moisture flux has been applied

          IF(nix_state_t%theta_w_sn_t(i,nix_state_t%top_sn_t(i)) .LT. 1E-4_wp) THEN  ! add ice

            ! Adjust layer properties accordingly, keeping dry snow density constant

            dzm_sn_old = nix_state_t%dzm_sn_t(i,nix_state_t%top_sn_t(i))
            ! Note: rho_sn is defined here as dry snow density
            rho_sn = calc_rho(nix_state_t%theta_i_sn_t(i,nix_state_t%top_sn_t(i)), 0._wp)
            dL = dM/rho_sn

            nix_state_t%dzm_sn_t(i,nix_state_t%top_sn_t(i))     = nix_state_t%dzm_sn_t(i,nix_state_t%top_sn_t(i)) + dL
            nix_state_t%theta_i_sn_t(i,nix_state_t%top_sn_t(i)) =                                                                      &
                nix_state_t%theta_i_sn_t(i,nix_state_t%top_sn_t(i)) * (dzm_sn_old/nix_state_t%dzm_sn_t(i,nix_state_t%top_sn_t(i)))
            nix_state_t%theta_i_sn_t(i,nix_state_t%top_sn_t(i)) =                                                                      &
                nix_state_t%theta_i_sn_t(i,nix_state_t%top_sn_t(i)) + (dM/(rho_i*nix_state_t%dzm_sn_t(i,nix_state_t%top_sn_t(i))))
            nix_state_t%theta_w_sn_t(i,nix_state_t%top_sn_t(i)) =                                                                      &
                nix_state_t%theta_w_sn_t(i,nix_state_t%top_sn_t(i)) * (dzm_sn_old/nix_state_t%dzm_sn_t(i,nix_state_t%top_sn_t(i)))

          ELSE ! add water

            nix_state_t%theta_w_sn_t(i,nix_state_t%top_sn_t(i)) =                                                                      &
                nix_state_t%theta_w_sn_t(i,nix_state_t%top_sn_t(i)) + dM/(rho_w*nix_state_t%dzm_sn_t(i,nix_state_t%top_sn_t(i)))   ! update volumetric water content

          ENDIF

        ELSE

          ! --------------------------
          ! Latent heat flux away from the surface - mass loss
          ! --------------------------

          top_sn_old = nix_state_t%top_sn_t(i)
          !$ACC LOOP SEQ
          ksn_loop: DO ksn = top_sn_old, 1, -1 ! loop through snow layers

                      IF(nix_state_t%theta_w_sn_t(i,ksn) .GT. eps_div) THEN ! there is water, i.e. evaporate first ...

                        ! Calculate mass change
                        dM = qhflx_sn_store * dt
                        M = nix_state_t%theta_w_sn_t(i,ksn) * rho_w * nix_state_t%dzm_sn_t(i,ksn)

                        ! Check that you only take the available amount of water
                        IF(-dM .GE. M) dM = -M

                        nix_state_t%theta_w_sn_t(i,ksn) = MAX(0.0_wp, &
                                                              nix_state_t%theta_w_sn_t(i,ksn) + dM/(rho_w*nix_state_t%dzm_sn_t(i,ksn)))

                        qhflx_sn_store = qhflx_sn_store - dM / dt ! update mass used

                      ENDIF

                      IF (nix_state_t%theta_i_sn_t(i,ksn) .GT. eps_div) THEN ! ... then sublimate ice matrix

                        dM = qhflx_sn_store * dt
                        M = nix_state_t%theta_i_sn_t(i,ksn) * rho_i * nix_state_t%dzm_sn_t(i,ksn)

                        IF(-dM .GE. M) THEN ! all ice can be sublimated

                          dM = -M
                          nix_state_t%theta_i_sn_t(i,ksn) = 0.0_wp
                          nix_state_t%theta_w_sn_t(i,ksn) = 0.0_wp
                          nix_state_t%dzm_sn_t(i,ksn)     = 0.0_wp
                          nix_state_t%top_sn_t(i)         = nix_state_t%top_sn_t(i) - 1

                        ELSE

                          dzm_sn_old = nix_state_t%dzm_sn_t(i,ksn)
                          rho_sn = calc_rho(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn))
                          dL = dM/rho_sn

                          nix_state_t%dzm_sn_t(i,ksn)     = nix_state_t%dzm_sn_t(i,ksn) + dL
                          nix_state_t%theta_i_sn_t(i,ksn) =                                                          &
                              nix_state_t%theta_i_sn_t(i,ksn) * (dzm_sn_old/nix_state_t%dzm_sn_t(i,ksn))
                          nix_state_t%theta_i_sn_t(i,ksn) =                                                          &
                              nix_state_t%theta_i_sn_t(i,ksn) + (dM/(rho_i*nix_state_t%dzm_sn_t(i,ksn)))
                          nix_state_t%theta_w_sn_t(i,ksn) =                                                          &
                              nix_state_t%theta_w_sn_t(i,ksn) * (dzm_sn_old/nix_state_t%dzm_sn_t(i,ksn))

                        ENDIF

                        qhflx_sn_store = qhflx_sn_store - dM / dt ! update mass used

                      ENDIF

                      ! there is still part of the moisture flux left, which should technically be used
                      ! by the soil layer for now let's erase it
                      IF((ABS(qhflx_sn_store) .LT. eps_div*eps_div) .OR. ksn == 1) THEN
                        qhflx_sn_store = 0.0_wp
                        EXIT ksn_loop
                      ENDIF

                    ENDDO ksn_loop ! end of ksn

        ENDIF ! mass gain / mass loss

      ENDIF ! snow on the ground

    ENDDO ! end of i
    !$ACC END PARALLEL
    !$ACC END DATA


! =============================================================================
! - END subroutine: surface_mass_flux
! ============================================================================

  END SUBROUTINE surface_mass_flux



! =============================================================================
! + Begin subroutine: water_transport
! ============================================================================

  SUBROUTINE water_transport(nvec, ivstart, ivend, ke_snow, nix_state_t, run_mask, &
       &                     zrain_rate, dt, lacc, acc_async_queue)

    ! Subroutine arguments
    INTEGER, INTENT(IN)                          :: &
                 nvec               , &    ! < array dimensions
                 ivstart            , &    ! < start index for computations in the parallel program
                 ivend                     ! < end index for computations in the parallel program

    INTEGER, INTENT(IN)                          :: &
                 ke_snow                   ! < number of snow layers

    TYPE(t_nix_t), INTENT(INOUT) :: &
                 nix_state_t               ! < NIX fields

    LOGICAL, DIMENSION(nvec), INTENT(IN) :: &
                 run_mask                  ! < Mask whether or not to run

    REAL (KIND=wp), DIMENSION(nvec), INTENT(IN) :: &
                 zrain_rate                ! < rainfall rate [kg/(m^2 s)]

    REAL (KIND=wp), INTENT(IN) :: &
                 dt                        ! < time step [s]

    LOGICAL, INTENT(IN) :: lacc            ! OpenACC flag
    INTEGER, INTENT(IN) :: acc_async_queue ! OpenACC queue number

    ! Local variables
    INTEGER      :: &

                 i                 , &    ! loop index in x-direction
                 ksn                      ! loop index in z-direction (snow layers)

    REAL    (KIND = wp) :: &

                 rho_sn            , &    ! snow layer density                                                    [kg/m^3]
                 w_up              , &    ! water content of upper layer                                          [m^3/m^3]
                 w_low             , &    ! water content of lower layer                                          [m^3/m^3]
                 dtheta_w_up       , &    ! available water in upper layer                                        [m^3/m^3]
                 dtheta_w_low      , &    ! available water in lower layer                                        [m^3/m^3]
                 dtheta_w_low_x    , &    ! backup variable for dtheta_w_low                                      [m^3/m^3]
                 theta_w_bot       , &    ! volumetric water content of bottom snow layer                         [m^3/m^3]
                 excess_water      , &    ! excess water                                                          [m^3/m^2]
                 res_wat_cont      , &    ! potential residual water content                                      [m^3/m^3]
                 dtheta_w_sub_wtr  , &    ! additional storage capacity due to refreezing                         [m^3/m^3]
                 dz_up             , &    ! thickness above the layer of interest                                 [m]
                 dz_low                   ! thickness below the layer of interest                                 [m]

    REAL (KIND = wp), DIMENSION(nvec, ke_snow)  :: &

                 w_res                    ! effective residual water content                                      [m^3/m^3]


    ! ------------------------------------------------------------------------------
    ! + Water Transport
    ! ------------------------------------------------------------------------------

    !$ACC DATA PRESENT(ivend) CREATE(w_res) ASYNC(acc_async_queue) IF(lacc)
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(acc_async_queue) IF(lacc)
    !$ACC LOOP GANG VECTOR PRIVATE(rho_sn, w_up, w_low, dz_up, dz_low) &
    !$ACC   PRIVATE(dtheta_w_up, dtheta_w_low, dtheta_w_low_x, theta_w_bot, excess_water, res_wat_cont) &
    !$ACC   PRIVATE(dtheta_w_sub_wtr)
    DO i = ivstart, ivend

      IF (nix_state_t%top_sn_t(i) .EQ. 0 .OR. (.NOT. run_mask(i))) CYCLE

      ! --------------------------
      ! + Initializations
      ! ---------------------------

      w_res(i,:)       = 0.0_wp
      dtheta_w_sub_wtr = 0.0_wp
      excess_water     = 0.0_wp
      dtheta_w_up      = 0.0_wp
      dtheta_w_low     = 0.0_wp

      !$ACC LOOP SEQ
      DO ksn = 1, nix_state_t%top_sn_t(i), 1

        ! Determine the additional storage capacity (of water) due to refreezing
        rho_sn = calc_rho(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn))
        dtheta_w_sub_wtr = (calc_hcap(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn)) * rho_sn) &
                             * (1.0_wp / lh_f ) * (1.0_wp / rho_w) * MAX(0.0_wp, (t0_melt - nix_state_t%t_sn_t(i,ksn)))

        ! Determine residual water content
        res_wat_cont = calc_res_wat_cont(nix_state_t%theta_i_sn_t(i,ksn))

        ! Effective residual water content
        w_res(i,ksn) = MIN((1.0_wp - nix_state_t%theta_i_sn_t(i,ksn)) * rho_i/rho_w, res_wat_cont + dtheta_w_sub_wtr)
        w_res(i,ksn) = MAX(0.0_wp, w_res(i,ksn))
        IF(nix_state_t%theta_i_sn_t(i,ksn) .LT. eps_div) THEN
          ! No ice means no residual water content
          w_res(i,ksn) = 0.0_wp
        ENDIF

      ENDDO ! end of ksn

      ! -----------------------------------------------------------------------
      ! Add Rainfall
      ! -----------------------------------------------------------------------

      IF(nix_state_t%top_sn_t(i) .GE. 1 .AND. zrain_rate(i) .GT. 0.0_wp) THEN ! snow on the ground
        nix_state_t%theta_w_sn_t(i,nix_state_t%top_sn_t(i)) = nix_state_t%theta_w_sn_t(i,nix_state_t%top_sn_t(i)) &
                                                                + (zrain_rate(i) * dt / rho_w) &
                                                                / nix_state_t%dzm_sn_t(i,nix_state_t%top_sn_t(i))
      ENDIF

      ! --------------------------
      ! Now start moving the water and adjust properties accordingly
      ! --------------------------

      !$ACC LOOP SEQ
      DO ksn = nix_state_t%top_sn_t(i), 2, -1

        ! water content of the upper layer
        w_up = nix_state_t%theta_w_sn_t(i,ksn)

        IF(w_up .GT. w_res(i,ksn) .OR. excess_water .GT. 0.0_wp) THEN

          ! ...water is being transfered
          dz_up       = nix_state_t%dzm_sn_t(i,ksn)
          dz_low      = nix_state_t%dzm_sn_t(i,ksn-1)
          w_low       = nix_state_t%theta_w_sn_t(i,ksn-1)
          dtheta_w_up = MAX(0.0_wp, w_up - w_res(i,ksn))

          IF(dtheta_w_up .GT. 0.0_wp .OR. excess_water .GT. 0.0_wp) THEN

            ! ... dtheta_w_low is determined by also taking excess_water into
            ! account. Maybe excess_water can be stored in this layer.

            dtheta_w_low = dtheta_w_up * (nix_state_t%dzm_sn_t(i,ksn)/nix_state_t%dzm_sn_t(i,ksn-1)) + &
                                         (excess_water/nix_state_t%dzm_sn_t(i,ksn-1))

            ! now check whether there is enough air left - you might not be able
            ! to move the water
            ! or/and water may refreeze and expand specifically, you might want
            ! to create a water table over ice

            IF( (dtheta_w_low + w_low) .GT. (rho_i/rho_w * (1.0_wp - nix_state_t%theta_i_sn_t(i,ksn-1))) ) THEN

              ! Deal with excess water ... Look how much you can leave in the lower layer (ksn-1).
              ! If you have too much water even for the lower element (more
              ! melt or rain per time step than can be kept in this element), water is transferred
              ! to excess_water. Excess_water moves the water downward, trying to insert the
              ! water in lower layer.
              dtheta_w_low_x = dtheta_w_low    ! make backup
              dtheta_w_low   = MAX(0.0_wp, (rho_i/rho_w * (1.0_wp - nix_state_t%theta_i_sn_t(i,ksn-1)) - w_low))
              ! All the water that could not be stored in lower layer is considered excess_water.
              excess_water = (dtheta_w_low_x - dtheta_w_low) * nix_state_t%dzm_sn_t(i,ksn-1)

            ELSE

              excess_water = 0.0_wp

            ENDIF

            ! update volumetric contents, masses and density
            nix_state_t%theta_w_sn_t(i,ksn)   = w_up  - dtheta_w_up
            nix_state_t%theta_w_sn_t(i,ksn-1) = w_low + dtheta_w_low

          ENDIF ! end positive water movement

        ENDIF ! end if( W_upper > Wres )

      ENDDO ! ksn

      ! -------------------------------------
      ! Special treatment for lowermost snow layer, i.e runoff at bottom layer
      ! Note: If we want ponding on surface layer, i.e. glacier ice, sea ice, rock
      ! etc. we need to do it here, e.g. if itype = ...
      ! -------------------------------------

      theta_w_bot = nix_state_t%theta_w_sn_t(i,1)

      IF (theta_w_bot .GT. w_res(i,1) .OR. excess_water .GT. 0.0_wp) THEN

        ! Adjust dependent values accordingly
        nix_state_t%theta_w_sn_t(i,1) = MIN(nix_state_t%theta_w_sn_t(i,1), w_res(i,1))
        ! Put all excess water of bottom layer in runoff, i.e. move it out of the snow cover
        ! Note: if one comments this out you get ponding
        nix_state_t%runoff_sn_t(i) = nix_state_t%runoff_sn_t(i) + &
                                     excess_water * rho_w + &
                                     nix_state_t%dzm_sn_t(i,1) * rho_w * MAX(0._wp, theta_w_bot - w_res(i,1))
        excess_water = 0.0_wp

      ENDIF

    ENDDO ! end of i
    !$ACC END PARALLEL
    !$ACC END DATA


! =============================================================================
! - END subroutine: water_transport
! ============================================================================

  END SUBROUTINE water_transport



!------------------------------------------------------------------------------
! End of module mo_nix_water_transport
!------------------------------------------------------------------------------

END MODULE mo_nix_water_transport
