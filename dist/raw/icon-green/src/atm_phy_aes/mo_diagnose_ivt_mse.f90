! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Module containing a simplified cell-centered calculation of column-integrated water vapor
! transport (IVT) components and divergence, and moist static energy (MSE) transport

MODULE mo_diagnose_ivt_mse

  USE mo_kind            ,ONLY: wp
  USE mo_run_config      ,ONLY: num_lev, iqv
  USE mo_dynamics_config ,ONLY: nnew_rcf
  USE mo_nonhydro_state  ,ONLY: p_nh_state
  USE mo_aes_phy_memory  ,ONLY: prm_field
  USE mo_timer           ,ONLY: ltimer, timer_start, timer_stop, timer_opt_diag_atmo ! use timer for optional diagnostics
  USE mo_physical_constants, ONLY: cpd, alv

  IMPLICIT NONE
  PRIVATE
  PUBLIC :: diagnose_ivt
  PUBLIC :: diagnose_ivt_div
  PUBLIC :: diagnose_mse
  PUBLIC :: diagnose_mse_transport

CONTAINS

  !-------------------------------------------------------------------
  ! Compute column-integrated zonal and meridional IVT components.
  ! The caller only enters this routine if ivtu or ivtv was requested
  ! in the output namelist.
  !-------------------------------------------------------------------
  SUBROUTINE diagnose_ivt(jg, jb, jcs, jce)

    INTEGER, INTENT(IN) :: jg, jb, jcs, jce
    INTEGER             :: jc, jk, jtl_trc

    IF (ltimer) CALL timer_start(timer_opt_diag_atmo)

    jtl_trc = nnew_rcf(jg)

    ! Reset the output blocks
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
    !$ACC LOOP GANG VECTOR
    DO jc = jcs, jce
      prm_field(jg)%ivtu(jc,jb) = 0.0_wp
      prm_field(jg)%ivtv(jc,jb) = 0.0_wp
    END DO
    !$ACC END PARALLEL

    ! Vertical sum of q * cell centred u or v * layer air mass.
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
    !$ACC LOOP SEQ
    DO jk = 1, num_lev(jg)
      !$ACC LOOP GANG VECTOR
      DO jc = jcs, jce
        prm_field(jg)%ivtu(jc,jb) = prm_field(jg)%ivtu(jc,jb) + &
            p_nh_state(jg)%diag%airmass_new(jc,jk,jb) * &
            p_nh_state(jg)%diag%u(jc,jk,jb) * &
            p_nh_state(jg)%prog(jtl_trc)%tracer(jc,jk,jb,iqv)

        prm_field(jg)%ivtv(jc,jb) = prm_field(jg)%ivtv(jc,jb) + &
            p_nh_state(jg)%diag%airmass_new(jc,jk,jb) * &
            p_nh_state(jg)%diag%v(jc,jk,jb) * &
            p_nh_state(jg)%prog(jtl_trc)%tracer(jc,jk,jb,iqv)
      END DO
    END DO
    !$ACC END PARALLEL

    IF (ltimer) CALL timer_stop(timer_opt_diag_atmo)

  END SUBROUTINE diagnose_ivt


  !-------------------------------------------------------------------
  ! Compute column-integrated IVT divergence from the already computed tracer advection
  ! tendency ddt_tracer_adv for water vapour.
  ! The caller only enters this routine if ivtdiv was requested.
  !-------------------------------------------------------------------
  SUBROUTINE diagnose_ivt_div(jg, jb, jcs, jce)
    INTEGER, INTENT(IN) :: jg, jb, jcs, jce
    INTEGER             :: jc, jk

    IF (ltimer) CALL timer_start(timer_opt_diag_atmo)

    ! Reset the output block
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
    !$ACC LOOP GANG VECTOR
    DO jc = jcs, jce
      prm_field(jg)%ivtdiv(jc, jb) = 0.0_wp
    END DO

    ! Negative tracer tendency due to advection corresponds to divergence so a vertical
    ! sum of -ddt_tracer_adv(:,:,iqv) gives the column-integrated IVT divergence
    !$ACC LOOP SEQ
    DO jk = 1, num_lev(jg)
      !$ACC LOOP GANG VECTOR
      DO jc = jcs, jce
        ! Negative sign converts advection tendency back to true divergence
        prm_field(jg)%ivtdiv(jc, jb) = prm_field(jg)%ivtdiv(jc, jb) - &
                                        p_nh_state(jg)%diag%ddt_tracer_adv(jc, jk, jb, iqv)
      END DO
    END DO
    !$ACC END PARALLEL

    IF (ltimer) CALL timer_stop(timer_opt_diag_atmo)
  END SUBROUTINE diagnose_ivt_div

  !-------------------------------------------------------------------
  ! Compute column-integrated MSE.
  ! The caller only enters this routine if mse was requested
  ! in the output namelist.
  !-------------------------------------------------------------------
  SUBROUTINE diagnose_mse(jg, jb, jcs, jce)

    INTEGER, INTENT(IN) :: jg, jb, jcs, jce
    INTEGER             :: jc, jk, jtl_trc

    IF (ltimer) CALL timer_start(timer_opt_diag_atmo)

    jtl_trc = nnew_rcf(jg)

    ! Reset the output blocks
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
    !$ACC LOOP GANG VECTOR
    DO jc = jcs, jce
      prm_field(jg)%mse(jc,jb) = 0.0_wp
    END DO
    !$ACC END PARALLEL

    ! Vertical sum of mse * layer air mass.
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
    !$ACC LOOP SEQ
    DO jk = 1, num_lev(jg)
      !$ACC LOOP GANG VECTOR
      DO jc = jcs, jce

        prm_field(jg)%mse(jc,jb) = prm_field(jg)%mse(jc,jb) + &
            p_nh_state(jg)%diag%airmass_new(jc,jk,jb) * &
            ( cpd * p_nh_state(jg)%diag%temp(jc,jk,jb) + &
              alv * p_nh_state(jg)%prog(jtl_trc)%tracer(jc,jk,jb,iqv) + &
              p_nh_state(jg)%metrics%geopot(jc,jk,jb) )

      END DO
    END DO
    !$ACC END PARALLEL

    IF (ltimer) CALL timer_stop(timer_opt_diag_atmo)

  END SUBROUTINE diagnose_mse

  !-------------------------------------------------------------------
  ! Compute column-integrated zonal and meridional MSE transport components.
  ! The caller only enters this routine if mseu or msev was requested
  ! in the output namelist.
  !-------------------------------------------------------------------
  SUBROUTINE diagnose_mse_transport(jg, jb, jcs, jce)

    INTEGER, INTENT(IN) :: jg, jb, jcs, jce
    INTEGER             :: jc, jk, jtl_trc

    IF (ltimer) CALL timer_start(timer_opt_diag_atmo)

    jtl_trc = nnew_rcf(jg)

    ! Reset the output blocks
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
    !$ACC LOOP GANG VECTOR
    DO jc = jcs, jce
      prm_field(jg)%mseu(jc,jb) = 0.0_wp
      prm_field(jg)%msev(jc,jb) = 0.0_wp
    END DO
    !$ACC END PARALLEL

    ! Vertical sum of mse * cell centred u or v * layer air mass.
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
    !$ACC LOOP SEQ
    DO jk = 1, num_lev(jg)
      !$ACC LOOP GANG VECTOR
      DO jc = jcs, jce

        prm_field(jg)%mseu(jc,jb) = prm_field(jg)%mseu(jc,jb) + &
            p_nh_state(jg)%diag%airmass_new(jc,jk,jb) * &
            p_nh_state(jg)%diag%u(jc,jk,jb) * &
            ( cpd * p_nh_state(jg)%diag%temp(jc,jk,jb) + &
              alv * p_nh_state(jg)%prog(jtl_trc)%tracer(jc,jk,jb,iqv) + &
              p_nh_state(jg)%metrics%geopot(jc,jk,jb) )

        prm_field(jg)%msev(jc,jb) = prm_field(jg)%msev(jc,jb) + &
            p_nh_state(jg)%diag%airmass_new(jc,jk,jb) * &
            p_nh_state(jg)%diag%v(jc,jk,jb) * &
            ( cpd * p_nh_state(jg)%diag%temp(jc,jk,jb) + &
              alv * p_nh_state(jg)%prog(jtl_trc)%tracer(jc,jk,jb,iqv) + &
              p_nh_state(jg)%metrics%geopot(jc,jk,jb) )

      END DO
    END DO
    !$ACC END PARALLEL

    IF (ltimer) CALL timer_stop(timer_opt_diag_atmo)

  END SUBROUTINE diagnose_mse_transport

END MODULE mo_diagnose_ivt_mse
