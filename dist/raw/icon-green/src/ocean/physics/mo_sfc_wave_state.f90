! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! State module for coupled fields from ICON-waves
!
! In ICON-O, adds these variables to TYPE t_wave_params
!
MODULE mo_sfc_wave_state
  !-------------------------------------------------------------------------
  USE mo_master_control,      ONLY: get_my_process_name
  USE mo_kind,                ONLY: wp
  USE mo_ocean_nml,           ONLY: n_zlev, l_couple_icon_waves
  USE mo_parallel_config,     ONLY: nproma
  USE mo_model_domain,        ONLY: t_patch, t_patch_3d
  USE mo_impl_constants,      ONLY: success, max_char_length, min_dolic, sea
  USE mo_cdi_constants,       ONLY: grid_cell, grid_edge, grid_unstructured_edge, grid_unstructured_cell
  USE mo_exception,           ONLY: message, message_text, finish
  USE mo_util_dbg_prnt,       ONLY: dbg_print, debug_print_MaxMinMean
  USE mo_ocean_types,         ONLY: t_hydro_ocean_state, t_onEdges_Pointer_3d_wp, t_onCells_HalfLevels_Pointer_wp, t_operator_coeff
  USE mo_ocean_state,         ONLY: oce_config
  USE mo_math_constants,      ONLY: dbl_eps
  USE mo_dynamics_config,     ONLY: nold!, nnew
  USE mo_run_config,          ONLY: dtime
  USE mo_var_list,            ONLY: add_var, add_ref, t_var_list_ptr
  USE mo_var_list_register,   ONLY: vlr_add, vlr_del
  USE mo_var_groups,          ONLY: groups
  USE mo_cf_convention
  USE mo_grib2,               ONLY: t_grib2_var, grib2_var
  USE mo_cdi,                 ONLY: datatype_pack16, DATATYPE_FLT32, DATATYPE_FLT64, filetype_nc2, GRID_UNSTRUCTURED
  USE mo_zaxis_type,          ONLY: za_depth_below_sea, za_depth_below_sea_half, za_surface
  USE mo_grid_subset,         ONLY: t_subset_range, get_index_range
  USE mo_sync,                ONLY: sync_c, sync_e, sync_v, sync_patch_array, global_max, sync_patch_array_mult
  USE mo_io_config,           ONLY: lnetcdf_flt64_output
  USE mo_coupling_config,     ONLY: is_coupled_to_waves

!----------------------------
#include "omp_definitions.inc"
#include "iconfor_dsl_definitions.inc"
#include "add_var_acc_macro.inc"
!----------------------------

  IMPLICIT NONE

  PRIVATE

  CHARACTER(LEN=*), PARAMETER :: this_mod_name = 'mo_sfc_wave_state'

  ! Public interface
  PUBLIC :: t_wave_params, wave_params_list

  PUBLIC :: construct_wave_params
  PUBLIC :: destruct_wave_params

  ! variables
  TYPE(t_var_list_ptr) :: wave_params_list

  TYPE t_wave_params

    REAL(wp), POINTER ::         &
      & u2d_stokes(:,:),         & ! zonal surface Stokes velocity component from surface waves (m/s)
      & v2d_stokes(:,:),         & ! meridional surface Stokes velocity component from surface waves (m/s)
      & tau_w(:,:),              & ! wave stress from surface waves (m^2/s^2)
      & swh(:,:),                & ! significant wave height from surface waves (m)
      & Tm2(:,:),                & ! m2 wave period from surface waves (s)
      & kp(:,:),                 & ! total peak wavenumber (1/m)
      & tauoc_xw(:,:),           & ! zonal wave-to-ocean stress (m^2/s^2)
      & tauoc_yw(:,:),           & ! meridional wave-to-ocean stress (m^2/s^2)
      & phioc(:,:),              & ! wave-to-ocean energy flux (kg/s^3)
      & u3d_stokes(:,:,:),       & ! zonal Stokes velocity profile from surface waves (m/s)
      & v3d_stokes(:,:,:)          ! meridional Stokes velocity profile from surface waves (m/s)

  END TYPE t_wave_params

  CONTAINS

!<Optimize:inUse:initOnly>
  SUBROUTINE construct_wave_params(patch_2D, params_wav, wave_params_list)

    TYPE(t_patch),        INTENT(IN)    :: patch_2D
    TYPE(t_wave_params),  INTENT(INOUT) :: params_wav
    TYPE(t_var_list_ptr), INTENT(INOUT) :: wave_params_list

    ! Local variables
    INTEGER :: ist, i,jtrc
    INTEGER :: alloc_cell_blocks, nblks_e
    INTEGER :: datatype_flt

    CHARACTER(LEN=max_char_length), PARAMETER :: &
      & routine = this_mod_name//':construct_wave_params'

    IF ( lnetcdf_flt64_output ) THEN
      datatype_flt = DATATYPE_FLT64
    ELSE
      datatype_flt = DATATYPE_FLT32
    ENDIF

    !-------------------------------------------------------------------------
    CALL message(TRIM(routine), 'construct surface wave parameters')

    CALL vlr_add(wave_params_list, 'wave_params_list', patch_id=patch_2D%id, &
      & lrestart=.FALSE., model_type=get_my_process_name())

    ! determine size of arrays
    alloc_cell_blocks = patch_2D%alloc_cell_blocks
    nblks_e = patch_2D%nblks_e


    CALL add_var(wave_params_list, 'u2d_stokes',params_wav%u2d_stokes, &
        & grid_unstructured_cell, za_surface, &
        & t_cf_var('u2d_stokes', 'm s-1', 'surface zonal Stokes drift component', datatype_flt),&
        & grib2_var(10, 0, 21, datatype_pack16,GRID_UNSTRUCTURED,grid_cell),&
        & ldims=(/nproma,alloc_cell_blocks/), &
        & in_group=groups("oce_waves"), lopenacc=.TRUE.)
    __acc_attach(params_wav%u2d_stokes)

     CALL add_var(wave_params_list, 'v2d_stokes',params_wav%v2d_stokes, &
        & grid_unstructured_cell, za_surface, &
        & t_cf_var('v2d_stokes', 'm s-1', 'surface meridional Stokes drift component', datatype_flt),&
        & grib2_var(10, 0, 22, datatype_pack16,GRID_UNSTRUCTURED,grid_cell),&
        & ldims=(/nproma,alloc_cell_blocks/), &
        & in_group=groups("oce_waves"), lopenacc=.TRUE.)
    __acc_attach(params_wav%v2d_stokes)

     CALL add_var(wave_params_list, 'tau_w',params_wav%tau_w, &
        & grid_unstructured_cell, za_surface, &
        & t_cf_var('tau_w', 'm 2 s-2', 'surface wave stress', datatype_flt),&
        & grib2_var(255, 255, 255, datatype_pack16,GRID_UNSTRUCTURED,grid_cell),&
        & ldims=(/nproma,alloc_cell_blocks/), &
        & in_group=groups("oce_waves"), lopenacc=.TRUE.)
    __acc_attach(params_wav%tau_w)

     CALL add_var(wave_params_list, 'swh',params_wav%swh, &
        & grid_unstructured_cell, za_surface, &
        & t_cf_var('swh', 'm', 'significant wave height', datatype_flt),&
        & grib2_var(10, 0, 3, datatype_pack16,GRID_UNSTRUCTURED,grid_cell),&
        & ldims=(/nproma,alloc_cell_blocks/), &
        & in_group=groups("oce_waves"), lopenacc=.TRUE.)
    __acc_attach(params_wav%swh)

     CALL add_var(wave_params_list, 'Tm2',params_wav%Tm2, &
        & grid_unstructured_cell, za_surface, &
        & t_cf_var('Tm2', 's', 'm2 wave period', datatype_flt),&
        & grib2_var(10, 0, 28, datatype_pack16,GRID_UNSTRUCTURED,grid_cell),&
        & ldims=(/nproma,alloc_cell_blocks/), &
        & in_group=groups("oce_waves"), lopenacc=.TRUE.)
    __acc_attach(params_wav%Tm2)

     CALL add_var(wave_params_list, 'kp',params_wav%kp, &
        & grid_unstructured_cell, za_surface, &
        & t_cf_var('kp', 'm-1', 'peak wavenumber', datatype_flt),&
        & grib2_var(255, 255, 255, datatype_pack16,GRID_UNSTRUCTURED,grid_cell),&
        & ldims=(/nproma,alloc_cell_blocks/), &
        & in_group=groups("oce_waves"), lopenacc=.TRUE.)
    __acc_attach(params_wav%kp)

     CALL add_var(wave_params_list, 'tauoc_xw',params_wav%tauoc_xw, &
        & grid_unstructured_cell, za_surface, &
        & t_cf_var('tauoc_xw', 'm2 s-2', 'zonal wave-to-ocean stress', datatype_flt),&
        & grib2_var(255, 255, 255, datatype_pack16,GRID_UNSTRUCTURED,grid_cell),&
        & ldims=(/nproma,alloc_cell_blocks/), &
        & in_group=groups("oce_waves"), lopenacc=.TRUE.)
    __acc_attach(params_wav%tauoc_xw)

     CALL add_var(wave_params_list, 'tauoc_yw',params_wav%tauoc_yw, &
        & grid_unstructured_cell, za_surface, &
        & t_cf_var('tauoc_yw', 'm2 s-2', 'meridional wave-to-ocean stress', datatype_flt),&
        & grib2_var(255, 255, 255, datatype_pack16,GRID_UNSTRUCTURED,grid_cell),&
        & ldims=(/nproma,alloc_cell_blocks/), &
        & in_group=groups("oce_waves"), lopenacc=.TRUE.)
    __acc_attach(params_wav%tauoc_yw)

     CALL add_var(wave_params_list, 'phioc',params_wav%phioc, &
        & grid_unstructured_cell, za_surface, &
        & t_cf_var('phioc', 'kg s-3', 'wave-to-ocean energy flux', datatype_flt),&
        & grib2_var(255, 255, 255, datatype_pack16,GRID_UNSTRUCTURED,grid_cell),&
        & ldims=(/nproma,alloc_cell_blocks/), &
        & in_group=groups("oce_waves"), lopenacc=.TRUE.)
    __acc_attach(params_wav%phioc)

     CALL add_var(wave_params_list, 'u3d_stokes',params_wav%u3d_stokes, &
        & grid_unstructured_cell, za_depth_below_sea, &
        & t_cf_var('u3d_stokes', 'm s-1', '3d zonal Stokes drift component', datatype_flt),&
        & grib2_var(255, 255, 255, datatype_pack16,GRID_UNSTRUCTURED,grid_cell),&
        & ldims=(/nproma,n_zlev,alloc_cell_blocks/), &
        & in_group=groups("oce_waves"), lopenacc=.TRUE.)
    __acc_attach(params_wav%u3d_stokes)

     CALL add_var(wave_params_list, 'v3d_stokes',params_wav%v3d_stokes, &
        & grid_unstructured_cell, za_depth_below_sea, &
        & t_cf_var('v3d_stokes', 'm s-1', '3d meridional Stokes drift component', datatype_flt),&
        & grib2_var(255, 255, 255, datatype_pack16,GRID_UNSTRUCTURED,grid_cell),&
        & ldims=(/nproma,n_zlev,alloc_cell_blocks/), &
        & in_group=groups("oce_waves"), lopenacc=.TRUE.)
    __acc_attach(params_wav%v3d_stokes)


  END SUBROUTINE construct_wave_params
  !-------------------------------------------------------------------------

  !-------------------------------------------------------------------------
  !>
  !! Destruction of arrays for surface wave parameters
  !!
  !
!<Optimize:inUse:initOnly>
  SUBROUTINE destruct_wave_params(params_wav)

    TYPE(t_wave_params),  INTENT(INOUT) :: params_wav

    ! Local variables
    INTEGER :: ist
    CHARACTER(LEN=max_char_length), PARAMETER :: &
      & routine = this_mod_name//':destruct_wave_params'
    !-------------------------------------------------------------------------
    CALL message(TRIM(routine), 'destruct surface wave parameters')

    CALL vlr_del(wave_params_list)

  END SUBROUTINE destruct_wave_params
  !-------------------------------------------------------------------------


END MODULE mo_sfc_wave_state
