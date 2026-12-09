! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

MODULE mo_icon4py_verification
    USE mo_kind, ONLY: wp, vp
    USE mo_nonhydro_types, ONLY: t_nh_prog, t_nh_diag, t_nh_metrics, t_nh_state
    USE mo_nwp_phy_types,        ONLY: t_nwp_phy_diag
    USE mtime, ONLY: datetime, datetimeToString, MAX_DATETIME_STR_LEN
    USE mo_icon4py_verification_config, ONLY: icon4py_config
    USE mo_model_domain, ONLY: t_patch
    USE mo_intp_data_strc, ONLY: t_int_state
    USE mo_icon4py_helpers, ONLY: reorder_geographical_coordinates, reorder_tangent_vectors, reorder_tangent_vectors_sparse, reorder_cartesian_coordinates, reorder_lsq_pseudoinv
    USE mo_prepadv_types, ONLY: t_prepare_adv
    USE mo_exception, ONLY: finish


    IMPLICIT NONE
    PRIVATE
    PUBLIC :: serialize_jabw_initial_state
    PUBLIC :: serialize_topography_fields
    PUBLIC :: icon4py_config
    PUBLIC :: serialize_advection_init
    PUBLIC :: serialize_advection_exit
    PUBLIC :: serialize_microphysics
    PUBLIC :: serialize_diffusion_init
    PUBLIC :: serialize_diffusion_exit
    PUBLIC :: serialize_satad_init
    PUBLIC :: serialize_satad_exit
    PUBLIC :: serialize_velocity_advection_init
    PUBLIC :: serialize_velocity_advection_exit
    PUBLIC :: serialize_metrics
    PUBLIC :: serialize_interpolation_state
    PUBLIC :: serialize_patch
    PUBLIC :: serialize_diagnostics
    PUBLIC :: serialize_prognostics
    PUBLIC :: serialize_solve_nonhydro_init
    PUBLIC :: serialize_solve_nonhydro_exit
    PUBLIC :: serialize_solve_nonhydro_final
    PUBLIC :: serialize_solve_nonhydro_14to28_init
    PUBLIC :: serialize_solve_nonhydro_14to28_exit
    PUBLIC :: serialize_solve_nonhydro_30to38_init
    PUBLIC :: serialize_solve_nonhydro_30to38_exit
    PUBLIC :: serialize_solve_nonhydro_41to60_init
    PUBLIC :: serialize_solve_nonhydro_41to60_exit
CONTAINS

SUBROUTINE serialize_jabw_initial_state(ptr_nh_prog, ptr_nh_diag, date, jg)

    TYPE(t_nh_prog), INTENT(IN) :: ptr_nh_prog
    TYPE(t_nh_diag), INTENT(IN) :: ptr_nh_diag
    TYPE(datetime), INTENT(IN) :: date
    INTEGER, INTENT(IN) :: jg

    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: datetime_str


   CALL datetimeToString(date, datetime_str)

   !$ser savepoint jabw-initial-state-exit id=jg date=datetime_str
   !$ser mode write

   !$ser data exner=ptr_nh_prog%exner
   !$ser data rho=ptr_nh_prog%rho
   !$ser data w=ptr_nh_prog%w
   !$ser data vn=ptr_nh_prog%vn
   !$ser data theta_v=ptr_nh_prog%theta_v
   !$ser data pressure=ptr_nh_diag%pres
   !$ser data temperature=ptr_nh_diag%temp
   !$ser data pressure_sfc=ptr_nh_diag%pres_sfc
END SUBROUTINE serialize_jabw_initial_state

SUBROUTINE serialize_topography_fields(topo_c, topo_smt_c, jg)
    ! Subroutine to serialize topography fields for ICON4py verification

    REAL(wp), INTENT(IN) :: topo_c(:,:)      ! Original topography
    REAL(wp), INTENT(IN) :: topo_smt_c(:,:)  ! Smoothed topography
    INTEGER, INTENT(IN)  :: jg               ! Current patch/domain number

    IF (icon4py_config%serialize_static) THEN
      !$ser savepoint smooth-topo-savepoint id=jg
      !$ser mode write
      !$ser data topography=topo_c
      !$ser data smooth_topography=topo_smt_c
    ENDIF

END SUBROUTINE serialize_topography_fields

SUBROUTINE serialize_advection_init(current_date, p_dtime, jg, &
                                     p_rhodz_now, p_rhodz_new, p_vn_contra_traj, &
                                     p_mflx_contra_h, p_mflx_contra_v, p_grf_tend_tracer, &
                                     p_tracer_now)
    TYPE(datetime), INTENT(IN) :: current_date
    REAL(wp), INTENT(IN) :: p_dtime
    INTEGER, INTENT(IN) :: jg
    REAL(wp), DIMENSION(:,:,:), INTENT(IN) :: p_rhodz_now, p_rhodz_new, p_vn_contra_traj, p_mflx_contra_h, p_mflx_contra_v

    REAL(wp), DIMENSION(:,:,:,:), INTENT(IN) :: p_grf_tend_tracer, p_tracer_now


    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str
    IF (icon4py_config%serialize_dynamics .AND. icon4py_config%at_serialization_time(current_date)) THEN
        CALL datetimeToString(current_date, date_str)
        !$ser savepoint advection-init id=jg date=date_str dtime=p_dtime
        !$ser mode write
        !$ser accdata airmass_now=p_rhodz_now
        !$ser accdata airmass_new=p_rhodz_new
        !$ser accdata vn_traj=p_vn_contra_traj
        !$ser accdata mass_flx_me=p_mflx_contra_h
        !$ser accdata mass_flx_ic=p_mflx_contra_v
        !$ser accdata grf_tend_tracers=p_grf_tend_tracer
        !$ser accdata tracers_now=p_tracer_now
    ENDIF
END SUBROUTINE serialize_advection_init

SUBROUTINE serialize_advection_exit(current_date, p_dtime, jg, &
                                    p_mflx_tracer_h, p_mflx_tracer_v, p_tracer_new)
    TYPE(datetime), INTENT(IN) :: current_date
    REAL(wp), INTENT(IN) :: p_dtime
    INTEGER, INTENT(IN) :: jg
    REAL(wp),DIMENSION(:,:,:,:), INTENT(IN) :: p_mflx_tracer_h, p_mflx_tracer_v, p_tracer_new

    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str
    IF (icon4py_config%serialize_dynamics .AND. icon4py_config%at_serialization_time(current_date)) THEN
        CALL datetimeToString(current_date, date_str)
        !$ser savepoint advection-exit id=jg date=date_str dtime=p_dtime
        !$ser mode write
        !$ser accdata hfl_tracers=p_mflx_tracer_h
        !$ser accdata vfl_tracers=p_mflx_tracer_v
        !$ser accdata tracers=p_tracer_new
    ENDIF
END SUBROUTINE serialize_advection_exit

SUBROUTINE serialize_microphysics(ser_point, current_date, jg, jb, dtime, p_diag, p_phy_diag, &
        p_prog, tracers, qnc, ddt_tend_t, ddt_tend_qv, ddt_tend_qc, ddt_tend_qi, ddt_tend_qr, ddt_tend_qs)
    CHARACTER(LEN=4) :: ser_point
    TYPE(datetime), INTENT(IN) :: current_date
    INTEGER, INTENT(IN) :: jg, jb
    TYPE(t_nh_diag), INTENT(IN) :: p_diag
    TYPE(t_nh_prog), INTENT(IN) :: p_prog
    TYPE(t_nwp_phy_diag), intent(in) :: p_phy_diag
    REAL(wp), INTENT(IN):: dtime
    REAL(wp), DIMENSION(:,:), INTENT(IN) :: ddt_tend_qi, ddt_tend_qr, ddt_tend_qs, ddt_tend_t, ddt_tend_qv, ddt_tend_qc
    REAL(wp), DIMENSION(:,:,:,:), INTENT(IN) :: tracers
    REAL(wp), DIMENSION(:), INTENT(IN) :: qnc
    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str


    IF (icon4py_config%serialize_physics .AND. icon4py_config%at_serialization_time(current_date)) THEN
        CALL datetimeToString(current_date, date_str)
        SELECT CASE (ser_point)
            CASE ("init")
                !$ser savepoint microphysics-init date=TRIM(date_str) id=jg block=jb
            CASE("exit")
               !$ser savepoint microphysics-exit date=TRIM(date_str) id=jg block=jb
            CASE DEFAULT
                CALL finish("unknown savepoint name: select 'init' or 'exit'")
        END SELECT
        !$ser mode write
        !$ser data dtime=dtime
        !$ser accdata temperature=p_diag%temp
        !$ser accdata pressure=p_diag%pres
        !$ser accdata rho=p_prog%rho
        !$ser accdata tracers=tracers
        !$ser accdata qnc=qnc
        !$ser accdata ddt_tend_t=ddt_tend_t
        !$ser accdata ddt_tend_qv=ddt_tend_qv
        !$ser accdata ddt_tend_qc=ddt_tend_qc
        !$ser accdata ddt_tend_qi=ddt_tend_qi
        !$ser accdata ddt_tend_qr=ddt_tend_qr
        !$ser accdata ddt_tend_qs=ddt_tend_qs
        !$ser accdata rain_gsp_rate=p_phy_diag%rain_gsp_rate
        !$ser accdata snow_gsp_rate=p_phy_diag%snow_gsp_rate
        !$ser accdata ice_gsp_rate=p_phy_diag%ice_gsp_rate
        !$ser accdata graupel_gsp_rate=p_phy_diag%graupel_gsp_rate
    END IF
END SUBROUTINE serialize_microphysics

SUBROUTINE serialize_diffusion_init(current_date, jg, dtime, linit, limited_area, &
                                    p_nh_prog, p_nh_diag, itype_sher, ltkeshs, diff_multfac_vn, diff_multfac_n2w, &
                                    diff_multfac_smag, smag_limit, enh_smag_fac, smag_offset, diff_multfac_w, &
                                    fac_bdydiff_v, nudgezone_diff, bdy_diff)
    TYPE(datetime), INTENT(IN) :: current_date
    INTEGER, INTENT(IN) :: jg, itype_sher
    REAL(wp), INTENT(IN) :: dtime
    LOGICAL, INTENT(IN) :: linit, limited_area, ltkeshs
    TYPE(t_nh_prog), INTENT(IN) :: p_nh_prog
    TYPE(t_nh_diag), INTENT(IN) :: p_nh_diag
    REAL(wp), DIMENSION(:), INTENT(IN) :: diff_multfac_vn, diff_multfac_n2w, diff_multfac_smag,smag_limit,enh_smag_fac
    REAL(wp), INTENT(IN) :: smag_offset, diff_multfac_w,fac_bdydiff_v, nudgezone_diff, bdy_diff


    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str
    IF (icon4py_config%serialize_dynamics .AND. icon4py_config%at_serialization_time(current_date)) THEN
        CALL datetimeToString(current_date, date_str)
        !$ser savepoint diffusion-init date=TRIM(date_str) id=jg dtime=dtime linit=linit limited_area=limited_area
        !$ser mode write
        IF (itype_sher > 0 .OR. ltkeshs) THEN
            !$ser accdata div_ic=p_nh_diag%div_ic(:,:,:)
            !$ser accdata hdef_ic=p_nh_diag%hdef_ic(:,:,:)
        END IF
        IF (itype_sher == 2) THEN
            !$ser accdata dwdx=p_nh_diag%dwdx(:,:,:)
            !$ser accdata dwdy=p_nh_diag%dwdy(:,:,:)
        END IF
        !$ser accdata exner=p_nh_prog%exner(:,:,:)
        !$ser accdata theta_v=p_nh_prog%theta_v(:,:,:)
        !$ser accdata vn=p_nh_prog%vn(:,:,:)
        !$ser accdata w=p_nh_prog%w(:,:,:)
        !$ser accdata rho=p_nh_prog%rho
        !$ser data nudgezone_diff=nudgezone_diff
        !$ser data bdy_diff=bdy_diff
        !$ser data fac_bdydiff_v=fac_bdydiff_v
        !$ser data smag_offset=smag_offset
        !$ser data diff_multfac_vn=diff_multfac_vn
        !$ser data diff_multfac_w=diff_multfac_w
        !$ser data enh_smag_fac=enh_smag_fac
        !$ser data smag_limit=smag_limit
        !$ser accdata diff_multfac_smag=diff_multfac_smag
        !$ser accdata diff_multfac_n2w=diff_multfac_n2w
    END IF
END SUBROUTINE serialize_diffusion_init

SUBROUTINE serialize_diffusion_exit(current_date, jg, dtime, linit, l_limited_area, &
                                    p_nh_prog, p_nh_diag, itype_sher)
    TYPE(datetime), INTENT(IN) :: current_date
    INTEGER, INTENT(IN) :: jg, itype_sher
    REAL(wp), INTENT(IN) :: dtime
    LOGICAL, INTENT(IN) :: linit, l_limited_area
    TYPE(t_nh_prog), INTENT(IN) :: p_nh_prog
    TYPE(t_nh_diag), INTENT(IN) :: p_nh_diag

    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str
    IF (icon4py_config%serialize_dynamics .AND. icon4py_config%at_serialization_time(current_date)) THEN
        CALL datetimeToString(current_date, date_str)

        !$ser savepoint diffusion-exit date=TRIM(date_str) id=jg dtime=dtime linit=linit exit=.TRUE. limited_area=l_limited_area
        !$ser mode write
        IF (itype_sher > 0) THEN
        !$ser accdata div_ic=p_nh_diag%div_ic(:,:,:)
        !$ser accdata hdef_ic=p_nh_diag%hdef_ic(:,:,:)
        END IF

        IF (itype_sher == 2) THEN
        !$ser accdata dwdx=p_nh_diag%dwdx(:,:,:)
        !$ser accdata dwdy=p_nh_diag%dwdy(:,:,:)
        END IF
        !$ser accdata exner=p_nh_prog%exner(:,:,:)
        !$ser accdata theta_v=p_nh_prog%theta_v(:,:,:)
        !$ser accdata vn=p_nh_prog%vn(:,:,:)
        !$ser accdata w=p_nh_prog%w(:,:,:)
    ENDIF
END SUBROUTINE serialize_diffusion_exit

SUBROUTINE serialize_satad_init(location, current_date, jg, jb, p_diag, tracer, p_prog)
    CHARACTER(len=*), INTENT(IN)::location
    TYPE(datetime), INTENT(IN) :: current_date
    INTEGER, INTENT(IN) :: jg, jb
    TYPE(t_nh_diag), INTENT(IN) :: p_diag
    TYPE(t_nh_prog), INTENT(IN) :: p_prog
    REAL(wp), INTENT(IN) :: tracer(:,:,:,:)


    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str

    CALL datetimeToString(current_date, date_str)

    IF (icon4py_config%serialize_physics .AND. icon4py_config%at_serialization_time(current_date)) THEN
        !$ser savepoint satad-init location=TRIM(location) date=TRIM(date_str) id=jg block=jb
        !$ser mode write
        !$ser accdata temperature=p_diag%temp
        !$ser accdata tracers=tracer
        !$ser accdata virtual_temperature=p_diag%tempv
        !$ser accdata rho=p_prog%rho
        !$ser accdata exner=p_prog%exner
        !$ser accdata pressure=p_diag%pres
        !$ser accdata pressure_ifc=p_diag%pres_ifc
        !$ser accdata pressure_sfc=p_diag%pres_sfc

    ENDIF
END SUBROUTINE serialize_satad_init

SUBROUTINE serialize_satad_exit(location, current_date, jg, jb, p_diag, tracer, p_prog)
    CHARACTER(len=*), INTENT(IN)::location
    TYPE(datetime), INTENT(IN) :: current_date
    INTEGER, INTENT(IN) :: jg, jb
    TYPE(t_nh_diag), INTENT(IN) :: p_diag
    TYPE(t_nh_prog), INTENT(IN) :: p_prog
    REAL(wp), INTENT(IN) :: tracer(:,:,:,:)
    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str

    IF (icon4py_config%serialize_physics .AND. icon4py_config%at_serialization_time(current_date)) THEN
    CALL datetimeToString(current_date, date_str)

        !$ser savepoint satad-exit location=location date=TRIM(date_str) id=jg block=jb
        !$ser mode write
        !$ser accdata temperature=p_diag%temp
        !$ser accdata tracers=tracer
        !$ser accdata virtual_temperature=p_diag%tempv
        !$ser accdata exner=p_prog%exner
        !$ser accdata pressure=p_diag%pres
        !$ser accdata pressure_ifc=p_diag%pres_ifc
        !$ser accdata pressure_sfc=p_diag%pres_sfc
    ENDIF
END SUBROUTINE serialize_satad_exit




SUBROUTINE serialize_velocity_advection_init(current_date, jg, idyn_timestep, dtime, istep, &
                                              p_diag, p_prog, z_w_con_c_full, z_w_concorr_me, &
                                              z_kin_hor_e, z_vt_ie, cfl_w_limit, scalfac_exdiff, lvn_only)
    TYPE(datetime), INTENT(IN) :: current_date
    INTEGER, INTENT(IN) :: jg, idyn_timestep, istep
    REAL(wp), INTENT(IN) :: dtime, cfl_w_limit, scalfac_exdiff
    LOGICAL, INTENT(IN) :: lvn_only
    TYPE(t_nh_diag), INTENT(IN) :: p_diag
    TYPE(t_nh_prog), INTENT(IN) :: p_prog
    REAL(vp), DIMENSION(:,:,:), INTENT(IN) :: z_w_con_c_full, z_w_concorr_me, z_kin_hor_e, z_vt_ie

    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str
    IF (icon4py_config%serialize_dynamics .AND. icon4py_config%at_serialization_time(current_date)) THEN

        CALL datetimeToString(current_date, date_str)

        !$ser savepoint velocity-tendencies-init id=jg date=date_str dyn_timestep=idyn_timestep dtime=dtime istep=istep
        !$ser mode write
        !$ser accdata vt=p_diag%vt
        !$ser accdata z_vt_ie=z_vt_ie
        !$ser accdata vn_ie=p_diag%vn_ie
        !$ser accdata vn=p_prog%vn
        !$ser accdata z_w_concorr_me=z_w_concorr_me
        !$ser accdata z_kin_hor_e=z_kin_hor_e
        !$ser accdata z_w_con_c_full=z_w_con_c_full

        !$ser accdata ddt_w_adv_pc=p_diag%ddt_w_adv_pc
        !$ser accdata ddt_vn_apc_pc=p_diag%ddt_vn_apc_pc
        !$ser accdata w_concorr_c=p_diag%w_concorr_c
        !$ser accdata max_vcfl_dyn=p_diag%max_vcfl_dyn

        !$ser accdata w=p_prog%w

        !$ser data cfl_w_limit=cfl_w_limit
        !$ser data scalfac_exdiff=scalfac_exdiff
        !$ser data vn_only=lvn_only


    ENDIF
END SUBROUTINE serialize_velocity_advection_init



SUBROUTINE serialize_velocity_advection_exit(current_date, jg, idyn_timestep, dtime, istep, max_vcfl_dyn, p_diag, z_v_grad_w, z_kin_hor_e, z_w_concorr_mc, z_w_concorr_me, z_w_con_c, z_ekinh, cfl_clipping,  z_w_con_c_full, z_vt_ie)
    TYPE(datetime), INTENT(IN) :: current_date
    INTEGER, INTENT(IN) :: jg, idyn_timestep, istep
    REAL(wp), INTENT(IN) :: dtime, max_vcfl_dyn
    TYPE(t_nh_diag), INTENT(IN) :: p_diag
    REAL(vp), DIMENSION(:,:,:), INTENT(IN) :: z_kin_hor_e, z_v_grad_w, z_w_concorr_me, z_ekinh, z_w_con_c_full, z_vt_ie
    REAL(vp), DIMENSION(:,:), INTENT(IN) :: z_w_concorr_mc, z_w_con_c
    LOGICAL, DIMENSION(:,:), INTENT(IN) :: cfl_clipping


    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str
    IF (icon4py_config%serialize_dynamics .AND. icon4py_config%at_serialization_time(current_date)) THEN

        CALL datetimeToString(current_date, date_str)
        !$ser savepoint velocity-tendencies-exit id=jg date=date_str dyn_timestep=idyn_timestep dtime=dtime istep=istep
        !$ser mode write

        !$ser data max_vcfl_dyn=max_vcfl_dyn
        !$ser accdata vt=p_diag%vt
        !$ser accdata vn_ie=p_diag%vn_ie
        !$ser accdata z_kin_hor_e=z_kin_hor_e

        !$ser accdata ddt_w_adv_pc=p_diag%ddt_w_adv_pc
        !$ser accdata ddt_vn_apc_pc=p_diag%ddt_vn_apc_pc
        !$ser accdata w_concorr_c=p_diag%w_concorr_c
        !$ser accdata z_v_grad_w=z_v_grad_w
        !$ser accdata z_w_concorr_mc=z_w_concorr_mc
        !$ser accdata z_w_concorr_me=z_w_concorr_me
        !$ser accdata z_w_con_c=z_w_con_c
        !$ser accdata z_ekinh=z_ekinh
        !$ser accdata cfl_clipping=cfl_clipping
        !$ser accdata z_w_con_c_full=z_w_con_c_full
        !$ser accdata z_vt_ie=z_vt_ie

    ENDIF
END SUBROUTINE serialize_velocity_advection_exit

SUBROUTINE serialize_metrics(jg, metrics, l_zdiffu_t, igradp_method, nflat_gradp)
    INTEGER, INTENT(IN) :: jg, igradp_method
    INTEGER, INTENT(IN) :: nflat_gradp(:)
    TYPE(t_nh_metrics), INTENT(IN) :: metrics
    LOGICAL, INTENT(IN) :: l_zdiffu_t


    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: current_date

    IF (icon4py_config%serialize_static) THEN
        !$ser savepoint metric-state id=jg
        !$ser mode write
        !$ser accdata z_ifc=metrics%z_ifc
        !$ser accdata z_mc=metrics%z_mc
        !$ser accdata wgtfac_c=metrics%wgtfac_c(:,:,:)
        !$ser accdata theta_ref_mc=metrics%theta_ref_mc(:,:,:)

        ! The zd_ fields are only allocated if l_zdiffu_t == TRUE,
        ! which is not the case for all experiments
        if (l_zdiffu_t) then
            ! They may also be empty (or not depending on the rank)
            ! if there are no grid points that require vertical diffusion
            if (size(metrics%zd_indlist(1,:)) > 0) then
                !$ser accdata zd_cellidx=metrics%zd_indlist(1,:)
                !$ser accdata zd_vertidx=metrics%zd_vertidx
                !$ser accdata zd_intcoef=metrics%zd_intcoef
                !$ser accdata zd_diffcoef=metrics%zd_diffcoef
            endif
        endif
        !!! ICON4py verification: needed in dycore
        !$ser accdata coeff_gradekin=metrics%coeff_gradekin
        !$ser accdata wgtfac_e=metrics%wgtfac_e
        !$ser accdata ddqz_z_full_e=metrics%ddqz_z_full_e
        !$ser accdata ddxn_z_full=metrics%ddxn_z_full
        !$ser accdata inv_ddqz_z_full=metrics%inv_ddqz_z_full
        !$ser accdata ddqz_z_full=metrics%ddqz_z_full
        !$ser accdata ddxt_z_full=metrics%ddxt_z_full
        !$ser accdata ddqz_z_half=metrics%ddqz_z_half
        !$ser accdata coeff1_dwdz=metrics%coeff1_dwdz
        !$ser accdata coeff2_dwdz=metrics%coeff2_dwdz
        !$ser accdata wgtfacq_e=metrics%wgtfacq_e
        !$ser accdata wgtfacq_c=metrics%wgtfacq_c
        !$ser accdata exner_exfac=metrics%exner_exfac
        !$ser accdata exner_ref_mc=metrics%exner_ref_mc
        !$ser accdata rho_ref_mc=metrics%rho_ref_mc
        !$ser accdata theta_ref_ic=metrics%theta_ref_ic
        !$ser accdata theta_ref_me=metrics%theta_ref_me
        !$ser accdata rho_ref_me=metrics%rho_ref_me

        !$ser accdata vwind_expl_wgt=metrics%vwind_expl_wgt
        if (igradp_method <= 3) then
            !$ser accdata d2dexdz2_fac1_mc=metrics%d2dexdz2_fac1_mc
            !$ser accdata d2dexdz2_fac2_mc=metrics%d2dexdz2_fac2_mc
            !$ser accdata vertidx_gradp=metrics%vertidx_gradp
            !$ser accdata zdiff_gradp=metrics%zdiff_gradp
        endif
        !$ser data nflat_gradp=nflat_gradp(jg)
        !$ser accdata mask_prog_halo_c=metrics%mask_prog_halo_c

        if (size(metrics%pg_edgeidx) > 0) then
            ! These lists might be empty in case there are no grid points
            ! that require downward extrapolation of pressure gradient
            !$ser accdata pg_edgeidx=metrics%pg_edgeidx
            !$ser accdata pg_vertidx=metrics%pg_vertidx
            !$ser accdata pg_exdist=metrics%pg_exdist
        endif

        !$ser accdata hmask_dd3d=metrics%hmask_dd3d
        !$ser accdata scalfac_dd3d=metrics%scalfac_dd3d
        !$ser accdata rayleigh_w=metrics%rayleigh_w
        !$ser accdata d_exner_dz_ref_ic=metrics%d_exner_dz_ref_ic(:,:,1)
        !$ser accdata vwind_impl_wgt=metrics%vwind_impl_wgt(:,1)
        !$ser accdata geopot=metrics%geopot

        !$ser accdata deepatmo_gradh_mc=metrics%deepatmo_gradh_mc
        !$ser accdata deepatmo_divh_mc=metrics%deepatmo_divh_mc
        !$ser accdata deepatmo_vol_mc=metrics%deepatmo_vol_mc
        !$ser accdata deepatmo_invr_mc=metrics%deepatmo_invr_mc
        !$ser accdata deepatmo_divzu_mc=metrics%deepatmo_divzU_mc
        !$ser accdata deepatmo_divzl_mc=metrics%deepatmo_divzL_mc
        !$ser accdata deepatmo_gradh_ifc=metrics%deepatmo_gradh_ifc
        !$ser accdata deepatmo_invr_ifc=metrics%deepatmo_invr_ifc

    ENDIF
END SUBROUTINE serialize_metrics

SUBROUTINE serialize_patch(jg, p_patch, p_int_state, vct_a, vct_b, nrdmax, nflatlev, nflat_gradp, n_dom, nsteps, dtime, iforcing, l_limited_area)
    INTEGER, INTENT(IN) :: jg, n_dom, nsteps, iforcing

    REAL(wp), INTENT(IN) :: dtime
    LOGICAL, INTENT(INOUT) :: l_limited_area
    TYPE(t_patch), INTENT(INOUT) :: p_patch
    TYPE(t_int_state), INTENT(INOUT) :: p_int_state
    INTEGER, DIMENSION(:), INTENT(INOUT) :: nrdmax, nflat_gradp, nflatlev
    REAL(wp), DIMENSION(:), INTENT(INOUT) :: vct_a, vct_b

    REAL(wp), AllOCATABLE :: x(:,:), y(:,:), z(:,:)
    REAL(wp), AllOCATABLE :: x3(:,:,:), y3(:,:,:)

    IF(icon4py_config%serialize_static) THEN
      !$ser savepoint icon-grid  nlev=p_patch%nlev id=jg nsteps=nsteps dtime=dtime n_dom=n_dom iforcing=iforcing limited_area=l_limited_area
      !$ser mode write

      !$ser data vct_a=vct_a(:)
      !$ser data vct_b=vct_b(:)

      !$ser data num_cells=p_patch%n_patch_cells
      !$ser data num_edges=p_patch%n_patch_edges
      !$ser data num_vert=p_patch%n_patch_verts
      !$ser data nrdmax=nrdmax(jg)
      !$ser data nflat_gradp=nflat_gradp(jg)
      !$ser data nflatlev=nflatlev(jg)
      !$ser data nlev=p_patch%nlev
      !$ser data nshift_total=p_patch%nshift_total
      !$ser data nshift=p_patch%nshift

      !$ser data mean_cell_area=p_patch%geometry_info%mean_cell_area
      !$ser data cell_areas=p_patch%cells%area(:,:)

      call reorder_geographical_coordinates(p_patch%cells%center, x, y)
      !$ser data cell_center_lat=x
      !$ser data cell_center_lon=y

      call reorder_cartesian_coordinates(p_patch%cells%cartesian_center, x, y, z)
      !$ser data cell_center_cart_x=x
      !$ser data cell_center_cart_y=y
      !$ser data cell_center_cart_z=z

      !$ser data c2e=p_patch%cells%edge_idx(:,:,:)
      !$ser data c2e2c=p_patch%cells%neighbor_idx(:,:,:)
      !$ser data c2e2c2e=p_int_state%rbf_vec_idx_c
      !$ser data c2v=p_patch%cells%vertex_idx(:,:,:)
      !$ser data c_start_index=p_patch%cells%start_idx
      !$ser data c_end_index=p_patch%cells%end_idx
      !$ser data c_refin_ctl=p_patch%cells%refin_ctrl
      !$ser data c_owner_mask=p_patch%cells%decomp_info%owner_mask
      !$ser data c_glb_index=p_patch%cells%decomp_info%glb_index
      !$ser data c_decomp_domain=p_patch%cells%decomp_info%decomp_domain
      !$ser data cells_edge_orientation=p_patch%cells%edge_orientation


      !$ser data edge_areas=p_patch%edges%area_edge(:,:)
      !$ser data edge_vert_length=p_patch%edges%edge_vert_length(:,:,:)
      !$ser data tangent_orientation=p_patch%edges%tangent_orientation(:,:)
      !$ser data inv_primal_edge_length=p_patch%edges%inv_primal_edge_length(:,:)
      !$ser data edge_cell_length=p_patch%edges%edge_cell_length
      !$ser data primal_edge_length=p_patch%edges%primal_edge_length(:,:)
      !$ser data inv_dual_edge_length=p_patch%edges%inv_dual_edge_length(:,:)
      !$ser data dual_edge_length=p_patch%edges%dual_edge_length(:,:)
      !$ser data inv_vert_vert_length=p_patch%edges%inv_vert_vert_length(:,:)
      !$ser verbatim call reorder_tangent_vectors_sparse(p_patch%edges%primal_normal_vert, x3, y3)
      !$ser data primal_normal_vert_x=x3
      !$ser data primal_normal_vert_y=y3
      !$ser verbatim call reorder_tangent_vectors_sparse(p_patch%edges%dual_normal_vert, x3, y3)
      !$ser data dual_normal_vert_x=x3
      !$ser data dual_normal_vert_y=y3
      !$ser data e2v=p_patch%edges%vertex_idx(:,:,:)
      !$ser data e2c2v=p_patch%edges%vertex_idx(:,:,:)
      call reorder_geographical_coordinates(p_patch%edges%center, x, y)
      !$ser data edges_center_lat=x
      !$ser data edges_center_lon=y
      call reorder_cartesian_coordinates(p_patch%edges%cartesian_center, x, y, z)
      !$ser data edges_center_cart_x=x
      !$ser data edges_center_cart_y=y
      !$ser data edges_center_cart_z=z

      !$ser data e2c=p_patch%edges%cell_idx(:,:,:)
      !$ser data e_owner_mask=p_patch%edges%decomp_info%owner_mask
      !$ser data e_glb_index=p_patch%edges%decomp_info%glb_index
      !$ser data e_decomp_domain=p_patch%edges%decomp_info%decomp_domain
      !$ser data e_start_index=p_patch%edges%start_idx
      !$ser data e_end_index=p_patch%edges%end_idx
      !$ser data e_refin_ctl=p_patch%edges%refin_ctrl
      !$ser data e2c2e=p_patch%edges%quad_idx(:,1,:)
      !$ser data f_e=p_patch%edges%f_e
      !$ser verbatim call reorder_tangent_vectors_sparse(p_patch%edges%primal_normal_cell, x3, y3)
      !$ser data primal_normal_cell_x=x3
      !$ser data primal_normal_cell_y=y3
      !$ser verbatim call reorder_tangent_vectors_sparse(p_patch%edges%dual_normal_cell, x3, y3)
      !$ser data dual_normal_cell_x=x3
      !$ser data dual_normal_cell_y=y3
      !$ser verbatim call reorder_tangent_vectors(p_patch%edges%primal_normal, x, y)
      !$ser data primal_normal_v1=x
      !$ser data primal_normal_v2=y
      call reorder_tangent_vectors(p_patch%edges%dual_normal, x, y)
      !$ser data dual_normal_v1=x
      !$ser data dual_normal_v2=y
      call reorder_cartesian_coordinates(p_patch%edges%primal_cart_normal, x, y, z)
      !$ser data primal_cart_normal_x=x
      !$ser data primal_cart_normal_y=y
      !$ser data primal_cart_normal_z=z
      call reorder_cartesian_coordinates(p_patch%edges%dual_cart_normal, x, y, z)
      !$ser data dual_cart_normal_x=x
      !$ser data dual_cart_normal_y=y
      !$ser data dual_cart_normal_z=z

      !$ser data v2e=p_patch%verts%edge_idx
      !$ser data v2c=p_patch%verts%cell_idx
      !$ser data v2c2v=p_patch%verts%neighbor_idx
      !$ser data v_num_edges=p_patch%verts%num_edges
      !$ser data v_dual_area=p_patch%verts%dual_area
      !$ser data v_edge_orientation=p_patch%verts%edge_orientation
      !$ser data v_start_index=p_patch%verts%start_idx
      !$ser data v_end_index=p_patch%verts%end_idx
      !$ser data v_refin_ctl=p_patch%verts%refin_ctrl
      !$ser data v_owner_mask=p_patch%verts%decomp_info%owner_mask
      !$ser data v_glb_index=p_patch%verts%decomp_info%glb_index
      !$ser data v_decomp_domain=p_patch%verts%decomp_info%decomp_domain
      call reorder_geographical_coordinates(p_patch%verts%vertex, x, y)
      !$ser data verts_vertex_lat=x
      !$ser data verts_vertex_lon=y
      call reorder_cartesian_coordinates(p_patch%verts%cartesian, x, y, z)
      !$ser data verts_vertex_cart_x=x
      !$ser data verts_vertex_cart_y=y
      !$ser data verts_vertex_cart_z=z

      !$ser data boundary_depth_index=p_patch%boundary_depth_index
      !$ser data n_patch_cells=p_patch%n_patch_cells
      !$ser data n_patch_edges=p_patch%n_patch_edges
      !$ser data n_patch_verts=p_patch%n_patch_verts
      !$ser data n_patch_cells_g=p_patch%n_patch_cells_g
      !$ser data n_patch_edges_g=p_patch%n_patch_edges_g
      !$ser data n_patch_verts_g=p_patch%n_patch_verts_g
    ENDIF
END SUBROUTINE serialize_patch

SUBROUTINE serialize_interpolation_state(jg, p_int_state)
    TYPE(t_int_state), INTENT(IN) :: p_int_state
    INTEGER, INTENT(IN) :: jg
    REAL(wp), ALLOCATABLE :: lsq_pseudoinv_dsl(:,:,:,:)

    IF(icon4py_config%serialize_static) THEN
    !$ser savepoint interpolation-state id=jg
    !$ser mode write

    !! RBF
    !$ser data rbf_vec_idx_c=p_int_state%rbf_vec_idx_c
    !$ser data rbf_vec_coeff_c1=p_int_state%rbf_vec_coeff_c(:,1,:,:)
    !$ser data rbf_vec_coeff_c2=p_int_state%rbf_vec_coeff_c(:,2,:,:)
    !$ser data rbf_vec_stencil_c=p_int_state%rbf_vec_stencil_c
    !$ser data rbf_vec_idx_v=p_int_state%rbf_vec_idx_v
    !$ser data rbf_vec_coeff_v=p_int_state%rbf_vec_coeff_v
    !$ser data rbf_vec_stencil_v=p_int_state%rbf_vec_stencil_v
    !$ser data rbf_vec_coeff_e=p_int_state%rbf_vec_coeff_e
    !$ser data rbf_vec_idx_e=p_int_state%rbf_vec_idx_e
    !$ser data rbf_vec_stencil_e=p_int_state%rbf_vec_stencil_e

    !! ICON4py verification: fields needed in diffusion
    !$ser accdata e_bln_c_s=p_int_state%e_bln_c_s
    !$ser accdata geofac_div=p_int_state%geofac_div
    !$ser accdata geofac_n2s=p_int_state%geofac_n2s
    !$ser accdata nudgecoeff_e=p_int_state%nudgecoeff_e
    !$ser accdata geofac_grg=p_int_state%geofac_grg
    !$ser accdata c_bln_avg=p_int_state%c_bln_avg

    !!  ICON4py verification: additionally needed int solve_nonhydro

    !$ser data c_lin_e=p_int_state%c_lin_e
    !$ser data geofac_grdiv=p_int_state%geofac_grdiv
    !$ser data geofac_rot=p_int_state%geofac_rot

    !$ser data c_intp=p_int_state%cells_aw_verts
    !$ser accdata pos_on_tplane_e_x=p_int_state%pos_on_tplane_e(:,:,1,1)
    !$ser accdata pos_on_tplane_e_y=p_int_state%pos_on_tplane_e(:,:,2,1)
    !$ser accdata e_flx_avg=p_int_state%e_flx_avg

    !! least square fields for tracer advection
    !$ser verbatim call reorder_lsq_pseudoinv(p_int_state%lsq_lin%lsq_pseudoinv, lsq_pseudoinv_dsl)
    !$ser data lsq_pseudoinv_1=lsq_pseudoinv_dsl(:,:,:,1)
    !$ser data lsq_pseudoinv_2=lsq_pseudoinv_dsl(:,:,:,2)
    ENDIF
END SUBROUTINE serialize_interpolation_state

SUBROUTINE serialize_diagnostics(location, jg, diag)
    CHARACTER(len=*), INTENT(IN) :: location
    INTEGER, INTENT(IN) :: jg
    TYPE(t_nh_diag), INTENT(IN) :: diag

        IF (icon4py_config%serialize_dynamics) THEN
        !$ser savepoint diagnostics location=location id=jg
        !$ser mode write
        !$ser accdata pressure=diag%pres
        !$ser accdata temperature=diag%temp
        !$ser accdata virtual_temperature=diag%tempv
        !$ser accdata temperature_ifc=diag%temp_ifc
        !$ser accdata exner_pr=diag%exner_pr
        !$ser accdata pressure_ifc=diag%pres_ifc
        !$ser accdata pressure_sfc=diag%pres_sfc
        !$ser accdata u=diag%u
        !$ser accdata v=diag%v
        !$ser accdata ddt_vn_apc_pc=diag%ddt_vn_apc_pc
        !$ser accdata ddt_w_adv_pc=diag%ddt_w_adv_pc
        !$ser accdata ddt_exner_phy=diag%ddt_exner_phy
        !$ser accdata ddt_vn_phy=diag%ddt_vn_phy
        ENDIF
END SUBROUTINE serialize_diagnostics

SUBROUTINE serialize_prognostics(location, jg, prog_now, prog_new)
    CHARACTER(len=*), INTENT(IN) :: location
    INTEGER, INTENT(IN) :: jg
    TYPE(t_nh_prog), INTENT(IN) :: prog_now, prog_new
    IF (icon4py_config%serialize_dynamics) THEN
        !$ser savepoint prognostics location=location id=jg

        !$ser mode write
        !$ser accdata rho_now=prog_now%rho
        !$ser accdata rho_new=prog_new%rho
        !$ser accdata exner_now=prog_now%exner
        !$ser accdata exner_new=prog_new%exner
        !$ser accdata theta_v_now=prog_now%theta_v
        !$ser accdata theta_v_new=prog_new%theta_v
        !$ser accdata w_now=prog_now%w
        !$ser accdata w_new=prog_new%w
        !$ser accdata vn_now=prog_now%vn
        !$ser accdata vn_new=prog_new%vn
    ENDIF
END SUBROUTINE serialize_prognostics

SUBROUTINE serialize_solve_nonhydro_init(current_date, p_prog_now, p_prog_new, p_diag, prep_adv, &
    wgt_nnow_rth, wgt_nnew_rth, wgt_nnow_vel, wgt_nnew_vel, divdamp_fac_o2, &
    scal_divdamp_o2, scal_divdamp, bdy_divdamp, z_dwdz_dd, z_graddiv_vn, &
    z_theta_v_e,z_rho_e,z_gradh_exner,z_w_expl,z_rho_expl, z_exner_expl, z_alpha, z_beta, &
    z_contr_w_fl_l, z_q,z_kin_hor_e,z_vt_ie, z_w_concorr_me, z_rth_pr,&
    idyn_timestep, dtime, istep, jg, lprep_adv, is_iau_active, iau_wgt_dyn, recompute, linit, save_mflx, clean_mflx)



    TYPE(datetime), INTENT(IN) :: current_date
    TYPE(t_nh_prog), INTENT(IN) :: p_prog_now, p_prog_new
    TYPE(t_nh_diag), INTENT(IN) :: p_diag
    TYPE(t_prepare_adv), INTENT(IN) :: prep_adv

    INTEGER, INTENT(IN) :: idyn_timestep, istep, jg
    REAL(wp), INTENT(IN) :: dtime, divdamp_fac_o2, scal_divdamp_o2, wgt_nnow_rth, wgt_nnew_rth, &
                            wgt_nnow_vel, wgt_nnew_vel, iau_wgt_dyn
    REAL(wp), DIMENSION(:), INTENT(IN) ::  scal_divdamp, bdy_divdamp
    REAL(wp), DIMENSION(:,:), INTENT(IN)::z_w_expl,z_rho_expl, z_exner_expl, z_contr_w_fl_l
    REAL(wp), DIMENSION(:,:,:),INTENT(IN)::  z_theta_v_e, z_rho_e
    REAL(vp), DIMENSION(:,:,:), INTENT(IN) :: z_dwdz_dd, z_graddiv_vn, z_vt_ie, z_kin_hor_e, z_gradh_exner, z_w_concorr_me
    REAL(vp), DIMENSION(:,:), INTENT(IN) :: z_alpha, z_beta, z_q
    REAL(vp), DIMENSION(:,:, :,:), INTENT(IN)::z_rth_pr
    LOGICAL, INTENT(IN) ::  lprep_adv, is_iau_active, save_mflx, recompute, linit, clean_mflx

    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str
    IF (icon4py_config%serialize_dynamics .AND. icon4py_config%at_serialization_time(current_date)) THEN
        CALL datetimeToString(current_date, date_str)

        !$ser savepoint solve-nonhydro-init id=jg date=date_str dyn_timestep=idyn_timestep dtime=dtime istep=istep linit=linit recompute=recompute save_mflx=save_mflx prep_adv=lprep_adv clean_mflx=clean_mflx

        !$ser data divdamp_fac_o2=divdamp_fac_o2
        !! local scalars
        !$ser data wgt_nnow_rth=wgt_nnow_rth
        !$ser data wgt_nnew_rth=wgt_nnew_rth
        !$ser data wgt_nnow_vel=wgt_nnow_vel
        !$ser data wgt_nnew_vel=wgt_nnew_vel

        !! prognostic variables
        !$ser accdata rho_now=p_prog_now%rho
        !$ser accdata rho_new=p_prog_new%rho
        !$ser accdata exner_now=p_prog_now%exner
        !$ser accdata exner_new=p_prog_new%exner
        !$ser accdata w_new=p_prog_new%w
        !$ser accdata w_now=p_prog_now%w
        !$ser accdata theta_v_now=p_prog_now%theta_v
        !$ser accdata theta_v_new=p_prog_new%theta_v
        !$ser accdata vn_now=p_prog_now%vn
        !$ser accdata vn_new=p_prog_new%vn

        !! diagnostic variables
        !$ser accdata w_concorr_c=p_diag%w_concorr_c
        !$ser accdata ddt_vn_apc_pc=p_diag%ddt_vn_apc_pc  !! contains both nnow and nnew
        !$ser accdata ddt_w_adv_pc=p_diag%ddt_w_adv_pc   !! contains both nnow and nnew
        !$ser accdata theta_v_ic=p_diag%theta_v_ic
        !$ser accdata rho_ic=p_diag%rho_ic
        !$ser accdata exner_pr=p_diag%exner_pr
        !$ser accdata exner_dyn_incr=p_diag%exner_dyn_incr
        !$ser accdata ddt_exner_phy=p_diag%ddt_exner_phy
        !$ser accdata grf_tend_rho=p_diag%grf_tend_rho
        !$ser accdata grf_tend_thv=p_diag%grf_tend_thv
        !$ser accdata grf_tend_w=p_diag%grf_tend_w
        !$ser accdata mass_fl_e=p_diag%mass_fl_e
        !$ser accdata ddt_vn_phy=p_diag%ddt_vn_phy
        !$ser accdata grf_tend_vn=p_diag%grf_tend_vn
        !$ser accdata vn_ie=p_diag%vn_ie
        !$ser accdata vt=p_diag%vt
        IF (is_iau_active) THEN
        !$ser accdata vn_incr=p_diag%vn_incr
        !$ser accdata rho_incr=p_diag%rho_incr
        !$ser accdata exner_incr=p_diag%exner_incr
        ENDIF
        ! prep advection fields
        !$ser accdata mass_flx_me=prep_adv%mass_flx_me
        !$ser accdata mass_flx_ic=prep_adv%mass_flx_ic
        !$ser accdata vol_flx_ic=prep_adv%vol_flx_ic
        !$ser accdata vn_traj=prep_adv%vn_traj

        ! local fields
        !$ser data scal_divdamp_o2=scal_divdamp_o2
        !$ser data scal_divdamp=scal_divdamp ! calculated in init -> use for test
        !$ser data bdy_divdamp=bdy_divdamp
        !$ser accdata z_dwdz_dd=z_dwdz_dd
        !$ser accdata z_graddiv_vn=z_graddiv_vn
        !$ser accdata z_theta_v_e=z_theta_v_e
        !$ser accdata z_rho_e=z_rho_e
        !$ser accdata z_gradh_exner=z_gradh_exner
        !$ser accdata z_w_expl=z_w_expl
        !$ser accdata z_rho_expl=z_rho_expl !fully calculated in stencil_48 and stencil_49?
        !$ser accdata z_exner_expl=z_exner_expl !fully calculated in stencil_48 and stencil_49?
        !$ser accdata z_alpha=z_alpha
        !$ser accdata z_beta=z_beta
        !$ser accdata z_contr_w_fl_l=z_contr_w_fl_l
        !$ser accdata z_q=z_q
        !$ser accdata z_kin_hor_e=z_kin_hor_e
        !$ser accdata z_vt_ie=z_vt_ie
        !$ser accdata z_w_concorr_me=z_w_concorr_me

    ENDIF
END SUBROUTINE serialize_solve_nonhydro_init

SUBROUTINE serialize_solve_nonhydro_14to28_init(current_date, jg, istep, idyn_timestep, is_iau_active, iau_wgt_dyn, p_prog_now, p_diag,&
    z_rho_e, z_theta_v_e, z_dwdz_dd, z_exner_ex_pr, z_hydro_corr, z_gradh_exner, z_graddiv_vn, z_beta, z_exner_ic,z_theta_v_pr_ic, z_graddiv2_vn, z_rth_pr, z_dexner_dz_c)
    TYPE(datetime), INTENT(IN) :: current_date
    TYPE(t_nh_prog), INTENT(IN) :: p_prog_now
    TYPE(t_nh_diag), INTENT(IN) :: p_diag
    LOGICAL, INTENT(IN)::is_iau_active
    REAL(wp), INTENT(IN) :: iau_wgt_dyn
    INTEGER, intent(in) :: jg, istep, idyn_timestep
    REAL(wp), DIMENSION(:,:, :), INTENT(IN)::z_theta_v_e, z_rho_e
    REAL(vp), DIMENSION(:,:,:), INTENT(IN) :: z_dwdz_dd, z_exner_ex_pr, z_gradh_exner, z_graddiv_vn
    REAL(vp), DIMENSION(:,:), INTENT(IN):: z_beta, z_exner_ic,z_theta_v_pr_ic, z_graddiv2_vn, z_hydro_corr
    REAL(vp), DIMENSION(:,:,:,:), INTENT(IN):: z_rth_pr, z_dexner_dz_c
    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str

    IF (icon4py_config%serialize_dynamics .AND. icon4py_config%at_serialization_time(current_date))  THEN
        CALL datetimeToString(current_date, date_str)
        !$ser savepoint solve-nonhydro-14to28-init_1to13-exit id=jg date=date_str dyn_timestep=idyn_timestep istep=istep
        !$ser mode write
         !! fields written by 1 to 13, not used in 14 to 28
        !$ser accdata exner_pr=p_diag%exner_pr
        !$ser accdata rho_ic=p_diag%rho_ic
        !$ser accdata z_exner_ic=z_exner_ic
        !$ser accdata z_theta_v_pr_ic=z_theta_v_pr_ic

        !$ser accdata z_rho_e=z_rho_e
        !$ser accdata vn_now=p_prog_now%vn
        !$ser accdata vt=p_diag%vt
        !$ser accdata z_rth_pr=z_rth_pr                   !! includes z_rth_pr_1, z_rth_pr_2
        !$ser accdata z_exner_ex_pr=z_exner_ex_pr
        !$ser accdata z_dexner_dz_c=z_dexner_dz_c           !! includes component z_dexner_dz_c_1 and z_dexner_dz_c_2

        !$ser accdata theta_v_now=p_prog_now%theta_v
        !$ser accdata theta_v_ic=p_diag%theta_v_ic
        !$ser accdata z_dwdz_dd=z_dwdz_dd

        !$ser accdata ddt_vn_apc_pc=p_diag%ddt_vn_apc_pc  !! includes ddt_vn_apc_nnew, ddt_vn_apc_nnow
        !$ser accdata ddt_vn_phy=p_diag%ddt_vn_phy
                !!$ser accdata bdy_divdamp=bdy_divdamp     !!! TODO- remove: same as init savepoint
        !$ser accdata z_hydro_corr=z_hydro_corr
        !$ser accdata z_graddiv2_vn=z_graddiv2_vn
                !!$ser accdata scal_divdamp=scal_divdamp   !!! TODO- remove: same as init savepoint ()
        !$ser accdata z_theta_v_e=z_theta_v_e
        !$ser accdata z_gradh_exner=z_gradh_exner  !!! TODO- remove: same as init savepoint
        !$ser accdata z_graddiv_vn=z_graddiv_vn

        IF (is_iau_active) THEN
            !$ser accdata vn_incr=p_diag%vn_incr
        ENDIF
    ENDIF


END SUBROUTINE serialize_solve_nonhydro_14to28_init

SUBROUTINE serialize_solve_nonhydro_14to28_exit(current_date, jg, istep, idyn_timestep, p_prog_new, &
    z_rho_e,z_theta_v_e,z_graddiv_vn,z_graddiv2_vn,z_gradh_exner,z_hydro_corr,scal_divdamp,scal_divdamp_o2)
    TYPE(datetime), INTENT(IN) :: current_date
    TYPE(t_nh_prog), INTENT(IN) :: p_prog_new

    INTEGER, intent(in) :: jg, istep, idyn_timestep
    REAL(wp), DIMENSION(:,:, :), INTENT(IN)::z_theta_v_e,z_rho_e
    REAL(vp), DIMENSION(:,:,:), INTENT(IN) :: z_gradh_exner, z_graddiv_vn
    REAL(vp), DIMENSION(:,:), INTENT(IN):: z_graddiv2_vn, z_hydro_corr
    REAL(wp), DIMENSION(:), INTENT(IN):: scal_divdamp
    REAL(wp), INTENT(IN):: scal_divdamp_o2


    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str

    IF (icon4py_config%serialize_dynamics .AND. icon4py_config%at_serialization_time(current_date))  THEN
        CALL datetimeToString(current_date, date_str)
        !$ser savepoint solve-nonhydro-14to28-exit id=jg date=date_str dyn_timestep=idyn_timestep istep=istep
        !$ser mode write
            !$ser accdata vn_new=p_prog_new%vn
          !$ser accdata z_rho_e=z_rho_e
          !$ser accdata z_theta_v_e=z_theta_v_e
          !$ser accdata z_graddiv_vn=z_graddiv_vn
          !$ser accdata z_graddiv2_vn=z_graddiv2_vn
          !$ser accdata z_gradd_exner=z_gradh_exner
          !$ser accdata z_hydro_corr=z_hydro_corr
          !$ser accdata scal_divdamp=scal_divdamp
          !$ser data scal_divdamp_o2=scal_divdamp_o2

    ENDIF

END SUBROUTINE serialize_solve_nonhydro_14to28_exit

SUBROUTINE serialize_solve_nonhydro_41to60_exit(current_date, jg, istep, idyn_timestep,p_prog_new, p_diag, p_prep_adv,&
    z_w_expl, z_rho_expl, z_exner_expl,z_contr_w_fl_l,&
    z_flxdiv_mass, z_flxdiv_theta, z_alpha, z_beta, z_q, z_dwdz_dd)
    TYPE(datetime), INTENT(IN) :: current_date
    TYPE(t_nh_prog), INTENT(IN) :: p_prog_new
    TYPE(t_nh_diag), INTENT(IN) :: p_diag
    TYPE(t_prepare_adv), INTENT(IN) :: p_prep_adv
    INTEGER, intent(in) :: jg, istep, idyn_timestep
    REAL(wp), DIMENSION(:,:), INTENT(IN) :: z_w_expl, z_rho_expl, z_exner_expl,z_contr_w_fl_l
    REAL(vp), DIMENSION(:,:,:), INTENT(IN) :: z_dwdz_dd
    REAL(vp), DIMENSION(:,:), INTENT(IN):: z_flxdiv_mass, z_flxdiv_theta, z_alpha, z_beta, z_q


    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str

    IF (icon4py_config%serialize_dynamics .AND. icon4py_config%at_serialization_time(current_date))  THEN
        CALL datetimeToString(current_date, date_str)
        !$ser savepoint solve-nonhydro-41to60-exit id=jg date=date_str dyn_timestep=idyn_timestep istep=istep
        !$ser mode write
        !$ser accdata z_flxdiv_mass=z_flxdiv_mass
        !$ser accdata z_flxdiv_theta=z_flxdiv_theta
        !$ser accdata z_w_expl=z_w_expl
        !$ser accdata z_rho_expl=z_rho_expl
        !$ser accdata z_exner_expl=z_exner_expl
        !$ser accdata z_contr_w_fl_l=z_contr_w_fl_l
        !$ser accdata z_beta=z_beta
        !$ser accdata z_alpha=z_alpha
        !$ser accdata z_q=z_q
        !$ser accdata w_new=p_prog_new%w
        !$ser accdata theta_v_new=p_prog_new%theta_v
        !$ser accdata exner_new=p_prog_new%exner
        !$ser accdata rho_new=p_prog_new%rho
        !$ser accdata z_dwdz_dd=z_dwdz_dd
        !$ser accdata mass_flx_ic=p_prep_adv%mass_flx_ic
        !$ser accdata vol_flx_ic=p_prep_adv%vol_flx_ic
        !$ser accdata exner_dyn_incr=p_diag%exner_dyn_incr
    ENDIF

END SUBROUTINE serialize_solve_nonhydro_41to60_exit


SUBROUTINE serialize_solve_nonhydro_30to38_init(current_date, jg, istep, idyn_timestep, p_prog_new, p_diag, z_vn_avg, z_graddiv_vn, z_theta_v_fl_e, z_vt_ie, z_kin_hor_e, z_w_concorr_me, z_rho_e, z_theta_v_e)

    TYPE(datetime), INTENT(IN) :: current_date
    TYPE(t_nh_prog), INTENT(IN) :: p_prog_new  ! vn
    TYPE(t_nh_diag), INTENT(IN) :: p_diag ! vn_ie, vt_ie
    INTEGER, intent(in) :: jg, istep, idyn_timestep
    REAL(wp), DIMENSION(:,:,:), INTENT(IN) :: z_theta_v_fl_e, z_rho_e, z_theta_v_e
    REAL(wp), DIMENSION(:,:), INTENT(IN) :: z_vn_avg
    REAL(vp), DIMENSION(:,:,:), INTENT(IN) :: z_graddiv_vn, z_vt_ie, z_kin_hor_e, z_w_concorr_me
    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: dt_string

    IF (icon4py_config%serialize_dynamics .AND. icon4py_config%at_serialization_time(current_date)) THEN
        CALL datetimeToString(current_date, dt_string)
        !$ser savepoint solve-nonhydro-30to38-init id=jg date=dt_string istep=istep dyn_timestep=idyn_timestep
        !$ser mode write
        !$ser accdata vn=p_prog_new%vn
        !$ser accdata vt=p_diag%vt
        !$ser accdata vn_ie=p_diag%vn_ie
        !$ser accdata z_vn_avg=z_vn_avg
        !$ser accdata z_graddiv_vn=z_graddiv_vn
        !$ser accdata z_theta_v_fl_e=z_theta_v_fl_e
        !$ser accdata z_vt_ie=z_vt_ie
        !$ser accdata z_kin_hor_e=z_kin_hor_e
        !$ser accdata z_w_concorr_me=z_w_concorr_me
        !$ser accdata z_rho_e=z_rho_e
        !$ser accdata z_theta_v_e=z_theta_v_e
        !$ser accdata mass_fl_e=p_diag%mass_fl_e
    ENDIF
END SUBROUTINE serialize_solve_nonhydro_30to38_init

SUBROUTINE serialize_solve_nonhydro_exit(current_date, jg, istep, idyn_substep, is_iau_active, iau_wgt_dyn, lprep_adv, p_prog_now, p_prog_new, p_diag, prep_adv,&
    z_theta_v_e, z_rho_e, z_w_expl, z_rho_expl, z_exner_expl,z_theta_v_v, z_theta_v_fl_e, &
    z_vn_avg,z_rho_v, z_contr_w_fl_l,z_dwdz_dd, z_graddiv_vn, z_vt_ie, z_kin_hor_e, z_gradh_exner, z_w_concorr_me, z_exner_ex_pr,&
    z_dexner_dz_c, z_th_ddz_exner_c,z_hydro_corr, z_alpha, z_beta, z_q, z_flxdiv_mass, z_flxdiv_theta,z_exner_ic,z_theta_v_pr_ic,z_rth_pr, z_grad_rth)

    TYPE(datetime), INTENT(IN) :: current_date
    TYPE(t_nh_prog), INTENT(IN) :: p_prog_now, p_prog_new
    TYPE(t_nh_diag), INTENT(IN) :: p_diag
    TYPE(t_prepare_adv), INTENT(IN) :: prep_adv

    INTEGER, INTENT(IN) :: idyn_substep, istep, jg
    LOGICAL, INTENT(IN) ::  lprep_adv, is_iau_active
    REAL(wp), INTENT(IN) :: iau_wgt_dyn

    REAL(wp), DIMENSION(:,:,:), INTENT(IN)::  z_theta_v_e, z_rho_e, z_theta_v_v, z_theta_v_fl_e, z_rho_v
    REAL(wp), DIMENSION(:,:), INTENT(IN):: z_vn_avg,z_contr_w_fl_l, z_w_expl, z_rho_expl, z_exner_expl
    REAL(vp),DIMENSION(:,:,:), INTENT(IN) :: z_dwdz_dd, z_graddiv_vn, z_vt_ie, z_kin_hor_e, z_gradh_exner, z_w_concorr_me, &
    z_exner_ex_pr, z_th_ddz_exner_c
    REAL(vp), DIMENSION(:,:), INTENT(IN) ::  z_alpha, z_beta, z_q, z_flxdiv_mass, z_flxdiv_theta, z_exner_ic, z_theta_v_pr_ic, z_hydro_corr
    REAL(vp), DIMENSION(:,:,:,:), INTENT(IN)::z_rth_pr, z_grad_rth, z_dexner_dz_c
    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str

    IF (icon4py_config%serialize_dynamics .AND. icon4py_config%at_serialization_time(current_date)) THEN
        CALL datetimeToString(current_date, date_str)
        !$ser savepoint solve-nonhydro-exit id=jg date=date_str dyn_timestep=idyn_substep istep=istep prep_adv=lprep_adv
        !$ser mode write
        !$ser accdata z_graddiv_vn=z_graddiv_vn
        !$ser accdata z_w_concorr_me=z_w_concorr_me
        !$ser accdata z_vt_ie=z_vt_ie
        !$ser accdata z_theta_v_e=z_theta_v_e
        !$ser accdata z_rth_pr=z_rth_pr
        !$ser accdata z_gradh_exner=z_gradh_exner
        !$ser accdata z_kin_hor_e=z_kin_hor_e
        !$ser accdata z_rho_expl=z_rho_expl
        !$ser accdata z_exner_expl=z_exner_expl
        !$ser accdata z_w_expl=z_w_expl
        !$ser accdata z_alpha=z_alpha
        !$ser accdata z_beta=z_beta
        !$ser accdata z_q=z_q
        !$ser accdata z_dwdz_dd=z_dwdz_dd
        !$ser accdata z_rho_e=z_rho_e
        !$ser accdata z_flxdiv_mass=z_flxdiv_mass
        !$ser accdata z_flxdiv_theta=z_flxdiv_theta
        !$ser accdata z_dexner_dz_c=z_dexner_dz_c
        !$ser accdata z_exner_ex_pr=z_exner_ex_pr
        !$ser accdata z_th_ddz_exner_c=z_th_ddz_exner_c

      !$ser accdata z_exner_ic=z_exner_ic
      !$ser accdata z_vn_avg=z_vn_avg
      !$ser accdata z_theta_v_pr_ic=z_theta_v_pr_ic

      !$ser accdata z_rho_v=z_rho_v
      !$ser accdata z_theta_v_v=z_theta_v_v
      !$ser accdata z_hydro_corr=z_hydro_corr
      !$ser accdata z_theta_v_fl_e=z_theta_v_fl_e
      !$ser accdata z_grad_rth=z_grad_rth
      !$ser accdata z_contr_w_fl_l=z_contr_w_fl_l
      !$ser accdata exner_pr=p_diag%exner_pr
      !$ser accdata vn_new=p_prog_new%vn
      !$ser accdata w_new=p_prog_new%w
      !$ser accdata rho_new=p_prog_new%rho
      !$ser accdata rho_now=p_prog_now%rho
      !$ser accdata exner_new=p_prog_new%exner
      !$ser accdata exner_now=p_prog_now%exner
      !$ser accdata theta_v_new=p_prog_new%theta_v
      !$ser accdata theta_v_now=p_prog_now%theta_v
      !$ser accdata vt=p_diag%vt
      !$ser accdata mass_fl_e=p_diag%mass_fl_e
      !$ser accdata w_concorr_c=p_diag%w_concorr_c
      !$ser accdata rho_ic=p_diag%rho_ic
      !$ser accdata theta_v_ic=p_diag%theta_v_ic
      !$ser accdata vn_ie=p_diag%vn_ie
      !$ser accdata exner_dyn_incr=p_diag%exner_dyn_incr
      !$ser accdata vn_traj=prep_adv%vn_traj
      !$ser accdata mass_flx_me=prep_adv%mass_flx_me
      !$ser accdata mass_flx_ic=prep_adv%mass_flx_ic
      !$ser accdata vol_flx_ic=prep_adv%vol_flx_ic

    ENDIF
END SUBROUTINE serialize_solve_nonhydro_exit

SUBROUTINE serialize_solve_nonhydro_30to38_exit(current_date, jg, istep, idyn_timestep, p_prog_new, p_diag, p_prep_adv, z_vn_avg, z_graddiv_vn, z_theta_v_fl_e, z_vt_ie, z_kin_hor_e, z_w_concorr_me)

    TYPE(datetime), INTENT(IN) :: current_date
    TYPE(t_nh_prog), INTENT(IN) :: p_prog_new
    TYPE(t_nh_diag), INTENT(IN) :: p_diag
    TYPE(t_prepare_adv), INTENT(IN) :: p_prep_adv
    INTEGER, intent(in) :: jg, istep, idyn_timestep
    REAL(wp), DIMENSION(:,:,:), INTENT(IN) :: z_theta_v_fl_e
    REAL(wp), DIMENSION(:,:), INTENT(IN) :: z_vn_avg
    REAL(vp), DIMENSION(:,:,:), INTENT(IN) :: z_graddiv_vn, z_vt_ie, z_kin_hor_e, z_w_concorr_me

    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: dt_string

    IF (icon4py_config%serialize_dynamics .AND. icon4py_config%at_serialization_time(current_date)) THEN
        CALL datetimeToString(current_date, dt_string)
        !$ser savepoint solve-nonhydro-30to38-exit id=jg date=dt_string istep=istep dyn_timestep=idyn_timestep
        !$ser mode write
        !$ser accdata vn=p_prog_new%vn
        !$ser accdata vt=p_diag%vt
        !$ser accdata vn_ie=p_diag%vn_ie
        !$ser accdata z_vn_avg=z_vn_avg
        !$ser accdata z_graddiv_vn=z_graddiv_vn
        !$ser accdata z_theta_v_fl_e=z_theta_v_fl_e
        !$ser accdata z_vt_ie=z_vt_ie
        !$ser accdata z_kin_hor_e=z_kin_hor_e
        !$ser accdata z_w_concorr_me=z_w_concorr_me
        !$ser accdata mass_fl_e=p_diag%mass_fl_e
        !$ser accdata vn_traj=p_prep_adv%vn_traj
        !$ser accdata mass_flx_me=p_prep_adv%mass_flx_me

    ENDIF
END SUBROUTINE serialize_solve_nonhydro_30to38_exit

SUBROUTINE serialize_solve_nonhydro_41to60_init(current_date, jg, istep, idyn_timestep, is_iau_active, iau_wgt_dyn, &
    p_prog_now, p_diag, p_prep_adv, &
    z_w_expl, z_rho_expl, z_exner_expl,z_contr_w_fl_l, z_th_ddz_exner_c, &
    z_dwdz_dd,z_flxdiv_mass, z_flxdiv_theta, z_alpha, z_beta, z_q, &
    z_theta_v_fl_e, z_raylfac )
    TYPE(datetime), INTENT(IN) :: current_date
    TYPE(t_nh_prog), INTENT(IN) :: p_prog_now
    TYPE(t_nh_diag), INTENT(IN) :: p_diag
    TYPE(t_prepare_adv), INTENT(IN) :: p_prep_adv
    LOGICAL, INTENT(IN)::is_iau_active
    REAL(wp), INTENT(IN) :: iau_wgt_dyn
    INTEGER, intent(in) :: jg, istep, idyn_timestep
    REAL(wp), DIMENSION(:,:,:), INTENT(IN) :: z_theta_v_fl_e
    REAL(wp), DIMENSION(:,:), INTENT(IN) :: z_w_expl, z_rho_expl, z_exner_expl,z_contr_w_fl_l
    REAL(vp), DIMENSION(:,:,:), INTENT(IN) :: z_th_ddz_exner_c, z_dwdz_dd
    REAL(vp), DIMENSION(:,:), INTENT(IN):: z_flxdiv_mass, z_flxdiv_theta, z_alpha, z_beta, z_q
    REAL(wp), DIMENSION(:), INTENT(IN):: z_raylfac

    CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str
    IF (icon4py_config%serialize_dynamics .AND. icon4py_config%at_serialization_time(current_date))  THEN
        CALL datetimeToString(current_date, date_str)
        !$ser savepoint solve-nonhydro-41to60-init id=jg date=date_str dyn_timestep=idyn_timestep istep=istep
        !$ser mode write
        !$ser accdata mass_flx_ic=p_prep_adv%mass_flx_ic
        !$ser accdata vol_flx_ic=p_prep_adv%vol_flx_ic

        !$ser accdata mass_fl_e=p_diag%mass_fl_e
        !$ser accdata ddt_w_adv_pc=p_diag%ddt_w_adv_pc
        IF (is_iau_active) THEN
            !$ser accdata exner_incr=p_diag%exner_incr
            !$ser accdata rho_incr=p_diag%rho_incr
        ENDIF

        !$ser accdata ddt_exner_phy=p_diag%ddt_exner_phy
        !$ser accdata exner_dyn_incr=p_diag%exner_dyn_incr
        !$ser accdata rho_ic=p_diag%rho_ic
        !$ser accdata theta_v_ic=p_diag%theta_v_ic
        !$ser accdata w_concorr_c=p_diag%w_concorr_c

        !$ser accdata exner_now=p_prog_now%exner
        !$ser accdata rho_now=p_prog_now%rho
        !$ser accdata w_now=p_prog_now%w
        !$ser accdata theta_v_now=p_prog_now%theta_v
        !$ser accdata exner_pr=p_diag%exner_pr

        !$ser accdata z_theta_v_fl_e=z_theta_v_fl_e
        !$ser accdata z_flxdiv_mass=z_flxdiv_mass
        !$ser accdata z_flxdiv_theta=z_flxdiv_theta
        !$ser accdata z_alpha=z_alpha
        !$ser accdata z_beta=z_beta
        !$ser accdata z_q=z_q

        !$ser accdata z_w_expl=z_w_expl
        !$ser accdata z_rho_expl=z_rho_expl
        !$ser accdata z_exner_expl=z_exner_expl
        !$ser accdata z_th_ddz_exner_c=z_th_ddz_exner_c
        !$ser accdata z_contr_w_fl_l=z_contr_w_fl_l

        !$ser accdata z_raylfac=z_raylfac
        !$ser accdata z_dwdz_dd=z_dwdz_dd


    ENDIF ! serialization
END SUBROUTINE serialize_solve_nonhydro_41to60_init


SUBROUTINE serialize_solve_nonhydro_final(current_date, jg, idyn_timestep, p_prog_new)
    TYPE(datetime), INTENT(IN) :: current_date
    TYPE(t_nh_prog), INTENT(IN) :: p_prog_new
    INTEGER, intent(in) :: jg, idyn_timestep

   CHARACTER(LEN=MAX_DATETIME_STR_LEN) :: date_str

    IF (icon4py_config%serialize_dynamics .AND. icon4py_config%at_serialization_time(current_date))  THEN
        CALL datetimeToString(current_date, date_str)

        !!! ICON4Py verification
      !$ser savepoint solve-nonhydro-final id=jg date=date_str dyn_timestep=idyn_timestep
      !$ser mode write
      !$ser accdata theta_v=p_prog_new%theta_v
      !$ser accdata exner=p_prog_new%exner
    ENDIF

END SUBROUTINE serialize_solve_nonhydro_final

END MODULE mo_icon4py_verification
