! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

MODULE mo_interface_aes_rht

  USE mo_kind,                       ONLY: wp
  USE mo_exception,                  ONLY: finish

  USE mo_aes_phy_dims,               ONLY: aes_phy_dims
  USE mo_aes_phy_config,             ONLY: aes_phy_config, aes_phy_tc
  USE mo_aes_phy_memory,             ONLY: t_aes_phy_field, prm_field, &
    &                                      t_aes_phy_tend,  prm_tend

  USE mo_aes_rad_config,             ONLY: aes_rad_config

  USE mo_timer,                      ONLY: ltimer, timer_start, timer_stop, timer_rht

  IMPLICIT NONE
  PRIVATE
  PUBLIC  :: interface_aes_rht

CONTAINS

  SUBROUTINE interface_aes_rht(jg, jb, jcs, jce)

    ! Arguments
    !
    INTEGER, INTENT(in)     :: jg, jb, jcs, jce

    ! Pointers
    !
    TYPE(t_aes_phy_field)   ,POINTER    :: field
    TYPE(t_aes_phy_tend)    ,POINTER    :: tend

    ! Shortcuts
    !
    INTEGER  :: fc_rht

    ! Local variables
    !
    INTEGER  :: nlev
    INTEGER  :: nproma
    !
    REAL(wp) :: pdtime
    LOGICAL  :: is_in_sd_ed_interval
    LOGICAL  :: is_active
    !
    INTEGER  :: jc, jk
    !
    REAL(wp) :: tend_ta_rad(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev)

    IF (ltimer) CALL timer_start(timer_rht)

    nlev   = aes_phy_dims(jg)%nlev
    nproma = aes_phy_dims(jg)%nproma

    pdtime               = aes_phy_tc(jg)%dt_phy_sec
    is_in_sd_ed_interval = aes_phy_tc(jg)%is_in_sd_ed_interval_rad
    is_active            = aes_phy_tc(jg)%is_active_rad

    ! associate pointers
    field  => prm_field(jg)
    tend   => prm_tend (jg)

    fc_rht = aes_phy_config(jg)%fc_rht

    IF ( is_in_sd_ed_interval ) THEN
       !$ACC DATA PRESENT(field, tend) &
       !$ACC   CREATE(tend_ta_rad)
       !
       ! convert    heating
       !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
       !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
       DO jk = 1, nlev
         DO jc = jcs, jce
           tend_ta_rad(jc,jk) = field%q_rad(jc,jk,jb) / field% cvair(jc,jk,jb)
         END DO
       END DO
       !
       IF (ASSOCIATED(tend% ta_rad)) THEN
         !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
         DO jk = 1, nlev
           DO jc = jcs, jce
             tend% ta_rad(jc,jk,jb) = tend_ta_rad(jc,jk)
           END DO
         END DO
       END IF
       IF (ASSOCIATED(tend% ta_rsw)) THEN
         !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
         DO jk = 1, nlev
           DO jc = jcs, jce
             tend% ta_rsw(jc,jk,jb) = field%q_rsw(jc,jk,jb) / field% cvair(jc,jk,jb)
           END DO
         END DO
       END IF
       IF (ASSOCIATED(tend% ta_rlw)) THEN
         !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
         DO jk = 1, nlev
           DO jc = jcs, jce
             tend% ta_rlw(jc,jk,jb) = field%q_rlw(jc,jk,jb) / field% cvair(jc,jk,jb)
           END DO
         END DO
       END IF
       !
       ! accumulate heating
       IF (ASSOCIATED(field% q_phy   )) THEN
         !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
         DO jk = 1, nlev
           DO jc = jcs, jce
             field% q_phy(jc,jk,jb) = field% q_phy(jc,jk,jb) + field%q_rad(jc,jk,jb)
           END DO
         END DO
       END IF
       !
       ! accumulate tendencies for later updating the model state
       SELECT CASE(fc_rht)
       CASE(0)
          ! diagnostic, do not use tendency
       CASE(1)
          ! use tendency to update the model state
         !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
         DO jk = 1, nlev
           DO jc = jcs, jce
             tend% ta_phy(jc,jk,jb) = tend% ta_phy(jc,jk,jb) + tend_ta_rad (jc,jk)
           END DO
         END DO
       END SELECT
       !
       ! update physics state for input to the next physics process
       SELECT CASE(fc_rht)
       CASE(0)
          ! diagnostic, do not use tendency
       CASE(1)
          ! use tendency to update the physics state
          !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
          DO jk = 1, nlev
            DO jc = jcs, jce
              field% ta(jc,jk,jb) = field% ta(jc,jk,jb) + tend_ta_rad(jc,jk)*pdtime
            END DO
          END DO
       END SELECT
       !$ACC END PARALLEL

       IF (ASSOCIATED(field% q_phy_vi)) THEN
        !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
        !$ACC LOOP GANG VECTOR
        DO jc = jcs, jce
          field% q_phy_vi(jc,jb) = field% q_phy_vi(jc,jb) + SUM(field%q_rad(jc,:,jb))
        END DO
        !$ACC END PARALLEL
       END IF
       !
       !$ACC WAIT(1)
       !$ACC END DATA
       !
    ELSE
       !
       !$ACC DATA PRESENT(field, tend)
       !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
       !
       IF (ASSOCIATED(tend% ta_rad)) THEN
        !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
        DO jk = 1, nlev
          DO jc = jcs, jce
            tend% ta_rad(jc,jk,jb) = 0.0_wp
          END DO
        END DO
       END IF
       !
       IF (ASSOCIATED(tend% ta_rsw)) THEN
         !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
         DO jk = 1, nlev
           DO jc = jcs, jce
             tend% ta_rsw(jc,jk,jb) = 0.0_wp
           END DO
         END DO
       END IF
       !
       IF (ASSOCIATED(tend% ta_rlw)) THEN
         !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
         DO jk = 1, nlev
           DO jc = jcs, jce
             tend% ta_rlw(jc,jk,jb) = 0.0_wp
           END DO
         END DO
       END IF
       !
       !$ACC END PARALLEL
       !$ACC WAIT(1)
       !$ACC END DATA
       !
    END IF

    ! disassociate pointers
    NULLIFY(field)
    NULLIFY(tend)

    IF (ltimer) CALL timer_stop(timer_rht)

  END SUBROUTINE interface_aes_rht

END MODULE mo_interface_aes_rht
