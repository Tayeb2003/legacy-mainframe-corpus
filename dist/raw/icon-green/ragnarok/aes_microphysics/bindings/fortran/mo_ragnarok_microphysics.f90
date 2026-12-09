! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

MODULE mo_ragnarok_microphysics
#ifdef __SINGLE_PRECISION
  USE :: ISO_C_BINDING, ONLY: c_int, c_ptr, wp => c_float
#else
  USE :: ISO_C_BINDING, ONLY: c_int, c_ptr, wp => c_double
#endif

  IMPLICIT NONE
  PRIVATE

  INTERFACE

    SUBROUTINE graupel_scheme_run(dom_id, pdtime, is_in_sd_ed_interval_mig, is_active_mig, &
        &   field_dz, field_rho, field_pfull, field_ta, field_qv, field_qc, field_qi, field_qr, field_qs, field_qg, &
        &   field_rsfl, field_ssfl, field_pr, field_ufcs, tend_ta, tend_qv, tend_qc, tend_qi, tend_qr, tend_qs, tend_qg, &
        &   input_jcs, input_jce, input_pdtime, input_dz, input_rho, input_ta, input_pf, &
        &   input_qv, input_qc, input_qi, input_qr, input_qs, input_qg, &
        &   output_tend_ta_mig, output_tend_qv_mig, output_tend_qc_mig, output_tend_qi_mig, &
        &   output_tend_qr_mig, output_tend_qs_mig, output_tend_qg_mig, &
        &   output_pr_rain, output_pr_ice, output_pr_snow, output_pr_grpl, output_pr_eflx) BIND(c)

      IMPORT c_int, c_ptr, wp
      ! arguments
      INTEGER(c_int), VALUE, INTENT(IN) :: dom_id
      REAL(wp), VALUE, INTENT(IN) :: pdtime
      INTEGER(c_int), VALUE, INTENT(IN) :: is_in_sd_ed_interval_mig, is_active_mig

      REAL(wp), DIMENSION(*), INTENT(IN) :: field_dz, field_rho, field_pfull
      REAL(wp), DIMENSION(*), INTENT(INOUT) :: field_ta, tend_ta
      ! the six water species by name; ICON selects the qtrc_phy slices with its runtime tracer indices
      REAL(wp), DIMENSION(*), INTENT(INOUT) :: field_qv, field_qc, field_qi, field_qr, field_qs, field_qg
      REAL(wp), DIMENSION(*), INTENT(INOUT) :: tend_qv, tend_qc, tend_qi, tend_qr, tend_qs, tend_qg
      REAL(wp), DIMENSION(*), INTENT(INOUT) :: field_rsfl, field_ssfl, field_pr, field_ufcs

      ! conditionally allocated fields: device address or C_NULL_PTR
      TYPE(c_ptr), VALUE, INTENT(IN) :: input_jcs, input_jce
      TYPE(c_ptr), VALUE, INTENT(IN) :: input_pdtime, input_dz, input_rho, input_ta, input_pf
      TYPE(c_ptr), VALUE, INTENT(IN) :: input_qv, input_qc, input_qi, input_qr, input_qs, input_qg

      TYPE(c_ptr), VALUE, INTENT(IN) :: output_tend_ta_mig, output_tend_qv_mig, output_tend_qc_mig, output_tend_qi_mig
      TYPE(c_ptr), VALUE, INTENT(IN) :: output_tend_qr_mig, output_tend_qs_mig, output_tend_qg_mig
      TYPE(c_ptr), VALUE, INTENT(IN) :: output_pr_rain, output_pr_ice, output_pr_snow, output_pr_grpl, output_pr_eflx

    END SUBROUTINE graupel_scheme_run


  END INTERFACE

  PUBLIC :: interface_cloud_mig

CONTAINS

  SUBROUTINE interface_cloud_mig(dom_id, pdtime, is_in_sd_ed_interval_mig, is_active_mig, &
      &   field_dz, field_rho, field_pfull, field_ta, field_qv, field_qc, field_qi, field_qr, field_qs, field_qg, &
      &   field_rsfl, field_ssfl, field_pr, field_ufcs, tend_ta, tend_qv, tend_qc, tend_qi, tend_qr, tend_qs, tend_qg, &
      &   input_jcs, input_jce, input_pdtime, input_dz, input_rho, input_ta, input_pf, &
      &   input_qv, input_qc, input_qi, input_qr, input_qs, input_qg, &
      &   output_tend_ta_mig, output_tend_qv_mig, output_tend_qc_mig, output_tend_qi_mig, &
      &   output_tend_qr_mig,  output_tend_qs_mig, output_tend_qg_mig, &
      &   output_pr_rain, output_pr_ice, output_pr_snow, output_pr_grpl, output_pr_eflx)

    INTEGER, INTENT(IN) :: dom_id
    REAL(wp), INTENT(IN) :: pdtime
    LOGICAL, INTENT(IN) :: is_in_sd_ed_interval_mig, is_active_mig

    REAL(wp), DIMENSION(:, :, :), INTENT(IN) :: field_dz, field_rho, field_pfull
    REAL(wp), DIMENSION(:, :, :), INTENT(INOUT) :: field_ta, tend_ta
    REAL(wp), DIMENSION(:, :, :), INTENT(INOUT) :: field_qv, field_qc, field_qi, field_qr, field_qs, field_qg
    REAL(wp), DIMENSION(:, :, :), INTENT(INOUT) :: tend_qv, tend_qc, tend_qi, tend_qr, tend_qs, tend_qg
    REAL(wp), DIMENSION(:, :), INTENT(INOUT) :: field_rsfl, field_ssfl, field_pr, field_ufcs

    ! conditionally allocated fields: device address or C_NULL_PTR
    TYPE(c_ptr), VALUE, INTENT(IN) :: input_jcs, input_jce
    TYPE(c_ptr), VALUE, INTENT(IN) :: input_pdtime
    TYPE(c_ptr), VALUE, INTENT(IN) :: input_dz, input_rho, input_ta, input_pf
    TYPE(c_ptr), VALUE, INTENT(IN) :: input_qv, input_qc, input_qi, input_qr, input_qs, input_qg

    TYPE(c_ptr), VALUE, INTENT(IN) :: output_tend_ta_mig, output_tend_qv_mig, output_tend_qc_mig, &
        &   output_tend_qi_mig, output_tend_qr_mig, output_tend_qs_mig, output_tend_qg_mig
    TYPE(c_ptr), VALUE, INTENT(IN) :: output_pr_rain, output_pr_ice, output_pr_snow, output_pr_grpl, &
        &   output_pr_eflx

    CALL graupel_scheme_run(dom_id, pdtime, MERGE(1_c_int, 0_c_int, is_in_sd_ed_interval_mig), &
        & MERGE(1_c_int, 0_c_int, is_active_mig), field_dz, field_rho, field_pfull, field_ta, &
        &   field_qv, field_qc, field_qi, field_qr, field_qs, field_qg, &
        &   field_rsfl, field_ssfl, field_pr, field_ufcs, tend_ta, tend_qv, tend_qc, tend_qi, tend_qr, tend_qs, tend_qg, &
        &   input_jcs, input_jce, input_pdtime, input_dz, input_rho, input_ta, input_pf, &
        &   input_qv, input_qc, input_qi, input_qr, input_qs, input_qg, &
        &   output_tend_ta_mig, output_tend_qv_mig, output_tend_qc_mig, output_tend_qi_mig, &
        &   output_tend_qr_mig, output_tend_qs_mig, output_tend_qg_mig, &
        &   output_pr_rain, output_pr_ice, output_pr_snow, output_pr_grpl, output_pr_eflx)

  END SUBROUTINE interface_cloud_mig

END MODULE mo_ragnarok_microphysics
