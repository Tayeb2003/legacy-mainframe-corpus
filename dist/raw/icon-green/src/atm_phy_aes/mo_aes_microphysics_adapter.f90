! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!
! temporary module until the ragnarok microphysics will use the MemoryManager
! then: delete this file and replace the call in mo_aes_phy_main.f90
MODULE mo_aes_microphysics_adapter
  USE mo_kind                ,ONLY: wp
  USE mo_run_config          ,ONLY: iqv, iqc, iqi, iqr, iqs, iqg
  USE mo_ragnarok_microphysics ,ONLY: interface_cloud_mig
  USE mo_aes_phy_memory       ,ONLY: t_aes_phy_field, t_aes_phy_tend, &
       &                                prm_field,         prm_tend
  USE mo_cloud_mig_types     ,ONLY: t_cloud_mig_input, t_cloud_mig_output
  USE mo_cloud_mig_memory    ,ONLY:   cloud_mig_input,   cloud_mig_output
  USE iso_c_binding, ONLY: c_ptr, c_null_ptr, c_loc
#ifdef _OPENACC
  USE mo_openacc, ONLY: acc_deviceptr
#endif

  IMPLICIT NONE
  PRIVATE
  PUBLIC  :: run_microphysics_scheme

CONTAINS
 ! The mig input/output fields exist only when requested as model output, the
 ! tendencies also when needed for recycling (see mo_cloud_mig_memory)

 ! a disassociated component must never be argument-associated with a non-pointer dummy,
 ! so the null test happens here, on the pointer itself, and absent fields travel as C_NULL_PTR.
 FUNCTION dev_ptr_or_null_int2d(arr) RESULT(p)
   INTEGER, DIMENSION(:, :), POINTER, INTENT(IN) :: arr
   TYPE(c_ptr) :: p

   p = c_null_ptr
   IF (ASSOCIATED(arr)) THEN
#ifdef _OPENACC
      p = acc_deviceptr(arr)
#else
      p = c_loc(arr)
#endif
   END IF
 END FUNCTION dev_ptr_or_null_int2d

 FUNCTION dev_ptr_or_null_real2d(arr) RESULT(p)
   REAL(wp), DIMENSION(:, :), POINTER, INTENT(IN) :: arr
   TYPE(c_ptr) :: p

   p = c_null_ptr
   IF (ASSOCIATED(arr)) THEN
#ifdef _OPENACC
      p = acc_deviceptr(arr)
#else
      p = c_loc(arr)
#endif
   END IF
 END FUNCTION dev_ptr_or_null_real2d

 FUNCTION dev_ptr_or_null_real3d(arr) RESULT(p)
   REAL(wp), DIMENSION(:, :, :), POINTER, INTENT(IN) :: arr
   TYPE(c_ptr) :: p

   p = c_null_ptr
   IF (ASSOCIATED(arr)) THEN
#ifdef _OPENACC
      p = acc_deviceptr(arr)
#else
      p = c_loc(arr)
#endif
   END IF
 END FUNCTION dev_ptr_or_null_real3d

 SUBROUTINE run_microphysics_scheme(jg, pdtime, is_in_sd_ed_interval_mig, is_active_mig)

    REAL(wp), INTENT(IN) :: pdtime
    LOGICAL, INTENT(IN) :: is_in_sd_ed_interval_mig, is_active_mig

   INTEGER, INTENT(IN) :: jg

    TYPE(t_aes_phy_field),    POINTER :: aes_phy_field
    TYPE(t_aes_phy_tend),     POINTER :: aes_phy_tend
    TYPE(t_cloud_mig_input),  POINTER :: input
    TYPE(t_cloud_mig_output), POINTER :: output

    TYPE(c_ptr) :: p_input_jcs, p_input_jce, p_input_pdtime
    TYPE(c_ptr) :: p_input_dz, p_input_rho, p_input_ta, p_input_pf
    TYPE(c_ptr) :: p_input_qv, p_input_qc, p_input_qi, p_input_qr, p_input_qs, p_input_qg
    TYPE(c_ptr) :: p_output_tend_ta_mig, p_output_tend_qv_mig, p_output_tend_qc_mig, &
        &          p_output_tend_qi_mig, p_output_tend_qr_mig, p_output_tend_qs_mig, p_output_tend_qg_mig
    TYPE(c_ptr) :: p_output_pr_rain, p_output_pr_ice, p_output_pr_snow, p_output_pr_grpl, p_output_pr_eflx

    aes_phy_field  => prm_field(jg)
    aes_phy_tend   => prm_tend (jg)

    input  => cloud_mig_input(jg)
    output => cloud_mig_output(jg)

    p_input_jcs          = dev_ptr_or_null_int2d(input%jcs)
    p_input_jce          = dev_ptr_or_null_int2d(input%jce)
    p_input_pdtime       = dev_ptr_or_null_real2d(input%pdtime)
    p_input_dz           = dev_ptr_or_null_real3d(input%dz)
    p_input_rho          = dev_ptr_or_null_real3d(input%rho)
    p_input_ta           = dev_ptr_or_null_real3d(input%ta)
    p_input_pf           = dev_ptr_or_null_real3d(input%pf)
    p_input_qv           = dev_ptr_or_null_real3d(input%qv)
    p_input_qc           = dev_ptr_or_null_real3d(input%qc)
    p_input_qi           = dev_ptr_or_null_real3d(input%qi)
    p_input_qr           = dev_ptr_or_null_real3d(input%qr)
    p_input_qs           = dev_ptr_or_null_real3d(input%qs)
    p_input_qg           = dev_ptr_or_null_real3d(input%qg)
    p_output_tend_ta_mig = dev_ptr_or_null_real3d(output%tend_ta_mig)
    p_output_tend_qv_mig = dev_ptr_or_null_real3d(output%tend_qv_mig)
    p_output_tend_qc_mig = dev_ptr_or_null_real3d(output%tend_qc_mig)
    p_output_tend_qi_mig = dev_ptr_or_null_real3d(output%tend_qi_mig)
    p_output_tend_qr_mig = dev_ptr_or_null_real3d(output%tend_qr_mig)
    p_output_tend_qs_mig = dev_ptr_or_null_real3d(output%tend_qs_mig)
    p_output_tend_qg_mig = dev_ptr_or_null_real3d(output%tend_qg_mig)
    p_output_pr_rain     = dev_ptr_or_null_real2d(output%pr_rain)
    p_output_pr_ice      = dev_ptr_or_null_real2d(output%pr_ice)
    p_output_pr_snow     = dev_ptr_or_null_real2d(output%pr_snow)
    p_output_pr_grpl     = dev_ptr_or_null_real2d(output%pr_grpl)
    p_output_pr_eflx     = dev_ptr_or_null_real2d(output%pr_eflx)

    ! no ACC directives here: argument association flattens the derived-type
    ! components to simple arrays first, device-pointer handling follows below
    CALL run_microphysics_scheme_adapter(jg, pdtime, is_in_sd_ed_interval_mig, is_active_mig, &
      & aes_phy_field%dz, aes_phy_field%rho, &
      & aes_phy_field%pfull, aes_phy_field%ta, aes_phy_field%qtrc_phy,&
      & aes_phy_field%rsfl, aes_phy_field%ssfl, &
      & aes_phy_field%pr, aes_phy_field%ufcs, aes_phy_tend%ta_phy, &
      & aes_phy_tend%qtrc_phy, &
      & p_input_jcs, p_input_jce, p_input_pdtime, p_input_dz, p_input_rho, p_input_ta, p_input_pf, &
      & p_input_qv, p_input_qc, p_input_qi, p_input_qr, p_input_qs, p_input_qg, &
      & p_output_tend_ta_mig, p_output_tend_qv_mig, p_output_tend_qc_mig, &
      & p_output_tend_qi_mig, p_output_tend_qr_mig, p_output_tend_qs_mig, p_output_tend_qg_mig, &
      & p_output_pr_rain, p_output_pr_ice, p_output_pr_snow, p_output_pr_grpl, &
      & p_output_pr_eflx)

    NULLIFY(aes_phy_field, aes_phy_tend, input, output)

 END SUBROUTINE run_microphysics_scheme

 SUBROUTINE run_microphysics_scheme_adapter(jg, pdtime, is_in_sd_ed_interval_mig, is_active_mig, dz, rho, &
      & pfull, ta, qtrc_phy, rsfl, ssfl, pr, ufcs, tend_ta, tend_qx, &
      & p_input_jcs, p_input_jce, p_input_pdtime, p_input_dz, p_input_rho, p_input_ta, p_input_pf, &
      & p_input_qv, p_input_qc, p_input_qi, p_input_qr, p_input_qs, p_input_qg, &
      & p_output_tend_ta_mig, p_output_tend_qv_mig, p_output_tend_qc_mig, &
      & p_output_tend_qi_mig, p_output_tend_qr_mig, p_output_tend_qs_mig, p_output_tend_qg_mig, &
      & p_output_pr_rain, p_output_pr_ice, p_output_pr_snow, p_output_pr_grpl, p_output_pr_eflx)

    INTEGER, INTENT(IN) :: jg
    REAL(wp), INTENT(IN) :: pdtime
    LOGICAL, INTENT(IN) :: is_in_sd_ed_interval_mig, is_active_mig

    REAL(wp), DIMENSION(:, :, :), INTENT(IN) :: dz, rho, pfull
    ! no CONTIGUOUS here: for these pointer-component actuals nvhpc then passes host
    ! temporaries, which are absent on the device (HOST_DATA below fails)
    REAL(wp), DIMENSION(:, :, :, :), INTENT(INOUT) :: qtrc_phy, tend_qx
    REAL(wp), DIMENSION(:, :), INTENT(INOUT) :: rsfl, ssfl, pr, ufcs
    REAL(wp), DIMENSION(:, :, :), INTENT(INOUT) :: ta, tend_ta

    TYPE(c_ptr), VALUE, INTENT(IN) :: p_input_jcs, p_input_jce, p_input_pdtime
    TYPE(c_ptr), VALUE, INTENT(IN) :: p_input_dz, p_input_rho, p_input_ta, p_input_pf
    TYPE(c_ptr), VALUE, INTENT(IN) :: p_input_qv, p_input_qc, p_input_qi, p_input_qr, p_input_qs, p_input_qg
    TYPE(c_ptr), VALUE, INTENT(IN) :: p_output_tend_ta_mig, p_output_tend_qv_mig, p_output_tend_qc_mig, &
        &   p_output_tend_qi_mig, p_output_tend_qr_mig, p_output_tend_qs_mig, p_output_tend_qg_mig
    TYPE(c_ptr), VALUE, INTENT(IN) :: p_output_pr_rain, p_output_pr_ice, p_output_pr_snow, p_output_pr_grpl, &
        &   p_output_pr_eflx

    ! USE_DEVICE accepts only simple names (OpenACC host_data restriction);
    ! derived-type components are invalid there and nvhpc mishandles them
    ! silently, so callers pass components through these dummies instead
    !$ACC HOST_DATA USE_DEVICE(dz, rho, pfull, ta, qtrc_phy) &
    !$ACC   USE_DEVICE(rsfl, ssfl, pr, ufcs, tend_ta, tend_qx)

    ! the water species by name: ICON's tracer layout is a runtime property (iqv..iqg);
    ! mo_interface_cloud_mig selects the slices the same way
    CALL interface_cloud_mig(jg, pdtime, is_in_sd_ed_interval_mig, is_active_mig, &
        & dz, rho, pfull, ta, &
        & qtrc_phy(:,:,:,iqv), qtrc_phy(:,:,:,iqc), qtrc_phy(:,:,:,iqi), &
        & qtrc_phy(:,:,:,iqr), qtrc_phy(:,:,:,iqs), qtrc_phy(:,:,:,iqg), &
        & rsfl, ssfl, pr, ufcs, tend_ta, &
        & tend_qx(:,:,:,iqv), tend_qx(:,:,:,iqc), tend_qx(:,:,:,iqi), &
        & tend_qx(:,:,:,iqr), tend_qx(:,:,:,iqs), tend_qx(:,:,:,iqg), &
        & p_input_jcs, p_input_jce, p_input_pdtime, p_input_dz, p_input_rho, p_input_ta, p_input_pf, &
        & p_input_qv, p_input_qc, p_input_qi, p_input_qr, p_input_qs, p_input_qg, &
        & p_output_tend_ta_mig, p_output_tend_qv_mig, p_output_tend_qc_mig, &
        & p_output_tend_qi_mig, p_output_tend_qr_mig, p_output_tend_qs_mig, &
        & p_output_tend_qg_mig, p_output_pr_rain, p_output_pr_ice, &
        & p_output_pr_snow, p_output_pr_grpl, p_output_pr_eflx)

    !$ACC END HOST_DATA

 END SUBROUTINE run_microphysics_scheme_adapter

END MODULE mo_aes_microphysics_adapter
