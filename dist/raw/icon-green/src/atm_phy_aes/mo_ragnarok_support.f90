! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! provides access to icon functionlity for ragnarok
#ifndef __NO_RAGNAROK__

MODULE mo_ragnarok_support
  USE ISO_C_BINDING, ONLY: c_int, c_ptr, c_null_ptr, c_loc, c_funptr, c_FUNLOC, &
       & c_char, c_f_pointer, c_bool, c_double, c_float
  USE mo_kind, ONLY: wp
  USE mo_exception, ONLY: message, message_text, finish, warning
  USE mo_parallel_config, ONLY: nproma
  USE mo_model_domain, ONLY: t_patch, p_patch
  USE mo_intp_data_strc, ONLY: t_int_state, p_int_state
  USE mo_io_units, ONLY: filename_max
  USE mo_nonhydro_types, ONLY: t_nh_metrics
  USE mo_nonhydro_state,    ONLY: p_nh_state
  USE mo_ragnarok_f2c, ONLY: t_f2c_ftable, t_dom_info, t_f2c_patch_descr, &
       & t_patch_info, init_ragnarok_f2c, &
       & t_comm_patch, t_comm_pattern_cdescr, &
       & t_process_info, t_f2c_grid_cells, t_f2c_grid_edges, t_f2c_grid_vertices, &
       & t_f2c_int_state, t_f2c_int_state_descr, &
       & gen_repr5, make_repr5, f2c_kind_values, t_f2c_repr5, &
       & t_f2c_nh_metrics, t_f2c_nh_metrics_descr
  USE mo_ragnarok_timer, only: init_ragnarok_timer
  USE mo_communication, ONLY: t_comm_pattern, exchange_data
  USE mo_communication_types, ONLY: t_comm_pattern_descr
  USE mo_timer, ONLY: new_timer, timer_start, timer_stop, ltimer, timers_level
  USE mo_real_timer, ONLY: timer_val
  USE mo_math_types, ONLY: t_tangent_vectors, t_geographical_coordinates
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: init_ragnarok_support

  CHARACTER(len=*), PARAMETER :: module_name = 'mo_ragnarok_support'
  LOGICAL, PRIVATE :: is_initialized = .FALSE.

  ! extending imported interface:
  INTERFACE gen_repr5
    MODULE PROCEDURE gen_repr5_from_tanv_3d
    MODULE PROCEDURE gen_repr5_from_geoc_2d
  END INTERFACE gen_repr5

  ! X, LBOUND(X) as a single comma-expanding actual-argument pair for gen_repr5(arr, lb).
  ! Needed because gen_repr5's array dummy is a plain (non-pointer) assumed-shape argument,
  ! which can't recover the actual's real bounds on its own - the caller must capture
  ! LBOUND(x) itself, right next to the array expression, to avoid the two getting out of sync.
#define X_COMMA_LBOUND_X(x) x, LBOUND(x)

CONTAINS

  ! Call once p_nh_state exists (construct_nh_state has run).
  SUBROUTINE init_ragnarok_support()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::init_ragnarok_support'
    IF (is_initialized) RETURN
    CALL init_ragnarok_f2c( t_f2c_ftable( &
         & get_domain_info = c_funloc(get_domain_info), &
         & get_patch_info = c_funloc(get_patch_info), &
         & get_mo_model_domain_p_patch_descr = c_funloc(get_mo_model_domain_p_patch_descr), &
         & get_comm_patch = c_funloc(get_comm_patch), &
         & get_grid_cells = c_funloc(get_f2c_grid_cells), &
         & get_grid_edges = c_funloc(get_f2c_grid_edges), &
         & get_grid_vertices = c_funloc(get_f2c_grid_vertices), &
         & f2c_message = c_funloc(f2c_message), &
         & f2c_finish = c_funloc(f2c_finish), &
         & f2c_exchange_data_r3d = c_funloc(f2c_exchange_data_r3d), &
         & f2c_exchange_data_s3d = c_funloc(f2c_exchange_data_s3d), &
         & get_process_info = c_FUNLOC(get_process_info), &
         & f2c_new_timer = c_FUNLOC(f2c_new_timer), &
         & f2c_timer_start = c_FUNLOC(f2c_timer_start), &
         & f2c_timer_stop = c_FUNLOC(f2c_timer_stop), &
         & f2c_timer_value = c_FUNLOC(f2c_timer_value), &
         & f2c_get_timers_level = c_FUNLOC(f2c_get_timers_level), &
         & get_mo_intp_data_strc_p_int_state = c_FUNLOC(get_mo_intp_data_strc_p_int_state), &
         & get_int_state = c_FUNLOC(get_int_state), &
         & get_aes_vdf_config = c_FUNLOC(get_aes_vdf_config), &
         & get_mo_nh_metrics_descr = c_FUNLOC(get_mo_nh_metrics_descr), &
         & get_nh_metrics = c_FUNLOC(get_nh_metrics), &
         & get_aes_phy_config = c_FUNLOC(get_aes_phy_config), &
         & get_cloud_mig_config = c_FUNLOC(get_cloud_mig_config), &
         & get_tracer_config = c_FUNLOC(get_tracer_config) &
         & ))
    CALL init_ragnarok_timer()
    CALL message(context,'ragnarok_support is initialized.')
    is_initialized = .TRUE.
  END SUBROUTINE init_ragnarok_support

  FUNCTION get_process_info() RESULT(process_info) BIND(c)
    USE mo_mpi, ONLY: my_process_is_mpi_parallel
    TYPE(t_process_info) :: process_info
    process_info = t_process_info(is_mpi_parallel = my_process_is_mpi_parallel())
  END FUNCTION get_process_info

  SUBROUTINE f2c_exchange_data_r3d(pat_descr, lacc, recv, recv_shape) BIND(c)
    ! note: we do not implement the full interface (yet)
    TYPE(t_comm_pattern_cdescr), VALUE :: pat_descr
    LOGICAL(c_bool), VALUE :: lacc ! If true, use openacc
    INTEGER(c_int), INTENT(in) :: recv_shape(3)
    REAL(c_double), INTENT(INOUT) :: recv(recv_shape(1),recv_shape(2),recv_shape(3))

    CALL exchange_data(get_comm_pattern(pat_descr), LOGICAL(lacc), recv)

  END SUBROUTINE f2c_exchange_data_r3d

  SUBROUTINE f2c_exchange_data_s3d(pat_descr, lacc, recv, recv_shape) BIND(c)
    ! note: we do not implement the full interface (yet)
    TYPE(t_comm_pattern_cdescr), VALUE :: pat_descr
    LOGICAL(c_bool), VALUE :: lacc ! If true, use openacc
    INTEGER(c_int), INTENT(in) :: recv_shape(3)
    REAL(c_float), INTENT(INOUT) :: recv(recv_shape(1),recv_shape(2),recv_shape(3))

    CALL exchange_data(get_comm_pattern(pat_descr), LOGICAL(lacc), recv)

  END SUBROUTINE f2c_exchange_data_s3d

  SUBROUTINE get_domain_info(dom_info) BIND(c)
    CHARACTER(len=*), PARAMETER :: context = module_name //'::get_domain_info'
    TYPE(t_dom_info), INTENT(out) :: dom_info
    dom_info%nproma = nproma
    IF (ALLOCATED(p_patch)) THEN
      dom_info%id_min = LBOUND(p_patch,1)
      dom_info%id_max = UBOUND(p_patch,1)
    ELSE
      CALL finish(context,'p_patch not allocated')
    ENDIF
  END SUBROUTINE get_domain_info

  SUBROUTINE get_patch_info(icon_patch, patch_info) BIND(c)
    TYPE(t_f2c_patch_descr), VALUE :: icon_patch
    TYPE(t_patch_info), INTENT(out) :: patch_info
    TYPE(t_patch), POINTER :: p
    CALL c_f_POINTER(icon_patch%cptr, p)
    patch_info = t_patch_info( &
         & id = p%id, &
         & nlev = p%nlev, &
         & nblks_c = p%nblks_c, &
         & npromz_c = p%npromz_c, &
         & nblks_e = p%nblks_e, &
         & npromz_e = p%npromz_e, &
         & nblks_v = p%nblks_v, &
         & npromz_v = p%npromz_v &
         & )
  END SUBROUTINE get_patch_info

  SUBROUTINE get_comm_patch(icon_patch, comm_patch) BIND(c)
    TYPE(t_f2c_patch_descr), VALUE, INTENT(in) :: icon_patch
    TYPE(t_comm_patch), INTENT(out) :: comm_patch
    TYPE(t_patch), POINTER :: patch
    CALL c_f_POINTER(icon_patch%cptr, patch)
    comm_patch = t_comm_patch( &
         & comm_pat_c = t_comm_pattern_cdescr(c_LOC(patch%comm_pat_c%descr)), &
         & comm_pat_e = t_comm_pattern_cdescr(c_LOC(patch%comm_pat_e%descr)), &
         & comm_pat_v = t_comm_pattern_cdescr(c_LOC(patch%comm_pat_v%descr)), &
         & comm_pat_c1 = t_comm_pattern_cdescr(c_LOC(patch%comm_pat_c1%descr)) )
  END SUBROUTINE get_comm_patch

  PURE FUNCTION gen_repr5_from_tanv_3d(arr, lb) RESULT(r)
    INTEGER(c_int), PARAMETER :: tk = f2c_kind_values%tanv_c_wp
    TYPE(t_tangent_vectors), TARGET, INTENT(in) :: arr(:,:,:)
    INTEGER, INTENT(IN) :: lb(:)
    TYPE(t_f2c_repr5) :: r
    IF (SIZE(arr) > 0 .AND. IS_CONTIGUOUS(arr)) THEN
      r = make_repr5(C_LOC(arr), tk, SHAPE(arr), lb)
    ELSE
      r = make_repr5(c_null_ptr, tk, [0,0,0], [1,1,1])
    END IF
  END FUNCTION gen_repr5_from_tanv_3d

  PURE FUNCTION gen_repr5_from_geoc_2d(arr, lb) RESULT(r)
    INTEGER(c_int), PARAMETER :: tk = f2c_kind_values%geoc_c_wp
    TYPE(t_geographical_coordinates), TARGET, INTENT(in) :: arr(:,:)
    INTEGER, INTENT(IN) :: lb(:)
    TYPE(t_f2c_repr5) :: r
    IF (SIZE(arr) > 0 .AND. IS_CONTIGUOUS(arr)) THEN
      r = make_repr5(C_LOC(arr), tk, SHAPE(arr), lb)
    ELSE
      r = make_repr5(c_null_ptr, tk, [0,0], [1,1])
    END IF
  END FUNCTION gen_repr5_from_geoc_2d

  SUBROUTINE get_f2c_grid_cells(patch_descr, f2c_grid_cells) BIND(c)
    TYPE(t_f2c_patch_descr), VALUE, INTENT(in) :: patch_descr
    TYPE(t_f2c_grid_cells), INTENT(out) :: f2c_grid_cells

    TYPE(t_patch), POINTER :: patch
    CALL c_f_POINTER(patch_descr%cptr, patch)

    f2c_grid_cells = t_f2c_grid_cells( &
         & num_edges = gen_repr5(X_COMMA_LBOUND_X(patch%cells%num_edges)), &
         & area = gen_repr5(X_COMMA_LBOUND_X(patch%cells%area)), &
         & center = gen_repr5(X_COMMA_LBOUND_X(patch%cells%center)), &
         & edge_idx_f = gen_repr5(X_COMMA_LBOUND_X(patch%cells%edge_idx)), &
         & edge_blk_f = gen_repr5(X_COMMA_LBOUND_X(patch%cells%edge_blk)), &
         & start_block_f = gen_repr5(X_COMMA_LBOUND_X(patch%cells%start_block)), &
         & end_block_f = gen_repr5(X_COMMA_LBOUND_X(patch%cells%end_block)), &
         & start_index_f = gen_repr5(X_COMMA_LBOUND_X(patch%cells%start_index)), &
         & end_index_f = gen_repr5(X_COMMA_LBOUND_X(patch%cells%end_index)) &
         & )

  END SUBROUTINE get_f2c_grid_cells

  SUBROUTINE get_f2c_grid_edges(patch_descr, f2c_grid_edges) BIND(c)
    TYPE(t_f2c_patch_descr), VALUE, INTENT(in) :: patch_descr
    TYPE(t_f2c_grid_edges), INTENT(out) :: f2c_grid_edges

    TYPE(t_patch), POINTER :: patch
    CALL c_f_POINTER(patch_descr%cptr, patch)
    f2c_grid_edges = t_f2c_grid_edges( &
         & primal_normal_cell = gen_repr5(X_COMMA_LBOUND_X(patch%edges%primal_normal_cell)), &
         & primal_normal_vert = gen_repr5(X_COMMA_LBOUND_X(patch%edges%primal_normal_vert)), &
         & dual_normal_cell = gen_repr5(X_COMMA_LBOUND_X(patch%edges%dual_normal_cell)), &
         & dual_normal_vert = gen_repr5(X_COMMA_LBOUND_X(patch%edges%dual_normal_vert)), &
         & tangent_orientation = gen_repr5(X_COMMA_LBOUND_X(patch%edges%tangent_orientation)), &
         & inv_primal_edge_length = gen_repr5(X_COMMA_LBOUND_X(patch%edges%inv_primal_edge_length)), &
         & inv_dual_edge_length = gen_repr5(X_COMMA_LBOUND_X(patch%edges%inv_dual_edge_length)), &
         & inv_vert_vert_length = gen_repr5(X_COMMA_LBOUND_X(patch%edges%inv_vert_vert_length)), &
         & edge_cell_length = gen_repr5(X_COMMA_LBOUND_X(patch%edges%edge_cell_length)), &
         & cell_idx_f = gen_repr5(X_COMMA_LBOUND_X(patch%edges%cell_idx)), &
         & cell_blk_f = gen_repr5(X_COMMA_LBOUND_X(patch%edges%cell_blk)), &
         & vertex_idx_f = gen_repr5(X_COMMA_LBOUND_X(patch%edges%vertex_idx)), &
         & vertex_blk_f = gen_repr5(X_COMMA_LBOUND_X(patch%edges%vertex_blk)), &
         & start_block_f = gen_repr5(X_COMMA_LBOUND_X(patch%edges%start_block)), &
         & end_block_f = gen_repr5(X_COMMA_LBOUND_X(patch%edges%end_block)), &
         & start_index_f = gen_repr5(X_COMMA_LBOUND_X(patch%edges%start_index)), &
         & end_index_f = gen_repr5(X_COMMA_LBOUND_X(patch%edges%end_index)) &
         & )

  END SUBROUTINE get_f2c_grid_edges

  SUBROUTINE get_f2c_grid_vertices(patch_descr, f2c_grid_vertices) BIND(c)
    TYPE(t_f2c_patch_descr), VALUE, INTENT(in) :: patch_descr
    TYPE(t_f2c_grid_vertices), INTENT(out) :: f2c_grid_vertices

    TYPE(t_patch), POINTER :: patch
    CALL c_f_POINTER(patch_descr%cptr, patch)
    f2c_grid_vertices = t_f2c_grid_vertices( &
         & vertex = gen_repr5(X_COMMA_LBOUND_X(patch%verts%vertex)), &
         & cell_idx_f = gen_repr5(X_COMMA_LBOUND_X(patch%verts%cell_idx)), &
         & cell_blk_f = gen_repr5(X_COMMA_LBOUND_X(patch%verts%cell_blk)), &
         & start_block_f = gen_repr5(X_COMMA_LBOUND_X(patch%verts%start_block)), &
         & end_block_f = gen_repr5(X_COMMA_LBOUND_X(patch%verts%end_block)), &
         & start_index_f = gen_repr5(X_COMMA_LBOUND_X(patch%verts%start_index)), &
         & end_index_f = gen_repr5(X_COMMA_LBOUND_X(patch%verts%end_index)) &
         & )

  END SUBROUTINE get_f2c_grid_vertices


  FUNCTION get_mo_intp_data_strc_p_int_state(id) RESULT(descr) BIND(c)
    CHARACTER(len=*), PARAMETER :: context = module_name //'::get_mo_intp_data_strc_p_int_state'
    INTEGER(c_int), VALUE, INTENT(in) :: id
    TYPE(t_f2c_int_state_descr) :: descr
    IF (.NOT. ALLOCATED(p_int_state)) CALL finish(context,'p_int_state not allocated')
    ! ids come from dom_info; out-of-range means an internal error
    IF (id < LBOUND(p_int_state,1) .OR. id > UBOUND(p_int_state,1)) CALL finish(context,'id out of range')
    descr%cptr = c_LOC(p_int_state(id))
  END FUNCTION get_mo_intp_data_strc_p_int_state


  SUBROUTINE get_int_state(descr, f2c_int_state) BIND(c)
    CHARACTER(len=*), PARAMETER :: context = module_name //'::get_int_state'
    TYPE(t_f2c_int_state_descr), VALUE, INTENT(in) :: descr
    TYPE(t_f2c_int_state), INTENT(out) :: f2c_int_state
    TYPE(t_int_state), POINTER :: p
    CALL c_f_POINTER(descr%cptr, p)
    ! passing an unallocated field to gen_repr5 would be invalid Fortran
    IF (ANY(.NOT. [ &
      &  ALLOCATED(p%rbf_vec_idx_v),    &
      &  ALLOCATED(p%rbf_vec_blk_v),    &
      &  ALLOCATED(p%rbf_vec_idx_c),    &
      &  ALLOCATED(p%rbf_vec_blk_c),    &
      &  ALLOCATED(p%rbf_vec_idx_e),    &
      &  ALLOCATED(p%rbf_vec_blk_e),    &
      &  ALLOCATED(p%c_lin_e),          &
      &  ALLOCATED(p%cells_aw_verts),   &
      &  ALLOCATED(p%e_bln_c_s),        &
      &  ALLOCATED(p%rbf_vec_coeff_c),  &
      &  ALLOCATED(p%rbf_vec_coeff_v),  &
      &  ALLOCATED(p%rbf_vec_coeff_e),  &
      &  ALLOCATED(p%geofac_div)        &
      &  ])) CALL finish(context,'unallocated t_int_state field')
    f2c_int_state = t_f2c_int_state( &
         & rbf_vec_idx_v_f = gen_repr5(X_COMMA_LBOUND_X(p%rbf_vec_idx_v)), &
         & rbf_vec_blk_v_f = gen_repr5(X_COMMA_LBOUND_X(p%rbf_vec_blk_v)), &
         & rbf_vec_idx_c_f = gen_repr5(X_COMMA_LBOUND_X(p%rbf_vec_idx_c)), &
         & rbf_vec_blk_c_f = gen_repr5(X_COMMA_LBOUND_X(p%rbf_vec_blk_c)), &
         & rbf_vec_idx_e_f = gen_repr5(X_COMMA_LBOUND_X(p%rbf_vec_idx_e)), &
         & rbf_vec_blk_e_f = gen_repr5(X_COMMA_LBOUND_X(p%rbf_vec_blk_e)), &
         & c_lin_e = gen_repr5(X_COMMA_LBOUND_X(p%c_lin_e)), &
         & cells_aw_verts = gen_repr5(X_COMMA_LBOUND_X(p%cells_aw_verts)), &
         & e_bln_c_s = gen_repr5(X_COMMA_LBOUND_X(p%e_bln_c_s)), &
         & rbf_vec_coeff_c = gen_repr5(X_COMMA_LBOUND_X(p%rbf_vec_coeff_c)), &
         & rbf_vec_coeff_v = gen_repr5(X_COMMA_LBOUND_X(p%rbf_vec_coeff_v)), &
         & rbf_vec_coeff_e = gen_repr5(X_COMMA_LBOUND_X(p%rbf_vec_coeff_e)), &
         & geofac_div = gen_repr5(X_COMMA_LBOUND_X(p%geofac_div)) &
         & )
  END SUBROUTINE get_int_state

  FUNCTION get_mo_nh_metrics_descr(id) RESULT(descr) BIND(c)
    CHARACTER(len=*), PARAMETER :: context = module_name //'::get_mo_nh_metrics_descr'
    INTEGER(c_int), VALUE, INTENT(in) :: id
    TYPE(t_f2c_nh_metrics_descr) :: descr
    IF (.NOT. ALLOCATED(p_nh_state)) CALL finish(context,'p_nh_state not allocated')
    ! ids come from dom_info; out-of-range means an internal error
    IF (id < LBOUND(p_nh_state,1) .OR. id > UBOUND(p_nh_state,1)) CALL finish(context,'id out of range')
    descr%cptr = c_LOC(p_nh_state(id)%metrics)
  END FUNCTION get_mo_nh_metrics_descr

  SUBROUTINE get_nh_metrics(descr, f2c_nh_metrics) BIND(c)
#ifdef __MIXED_PRECISION
    CHARACTER(len=*), PARAMETER :: context = module_name //'::get_nh_metrics'
#endif
    TYPE(t_f2c_nh_metrics_descr), VALUE, INTENT(in) :: descr
    TYPE(t_f2c_nh_metrics), INTENT(out) :: f2c_nh_metrics
    TYPE(t_nh_metrics), POINTER :: p
#ifdef __MIXED_PRECISION
    ! the wgtfac* fields are REAL(vp) = sp in this configuration, but the C++ side
    ! reads them as double; the snapshot would abort over there with an unspecific
    ! type error, so fail with a clear one here until the bridge supports vp.
    CALL finish(context, 'nh_metrics vp fields are not supported under __MIXED_PRECISION')
#endif
    CALL c_f_POINTER(descr%cptr, p)
    ! inv_ddqz_z_half*/inv_ddqz_z_full_e are only add_var'd under LES/tmx-Smagorinsky
    ! physics (mo_nonhydro_state.f90); otherwise they stay disassociated (but well-defined,
    ! since new_nh_metrics_list NULLIFYs them upfront). gen_repr5's POINTER overload
    ! handles that case, yielding an empty FieldRepr instead of reading a disassociated array.
    f2c_nh_metrics = t_f2c_nh_metrics( &
        & wgtfac_c = gen_repr5(X_COMMA_LBOUND_X(p%wgtfac_c)), &
        & wgtfacq1_c = gen_repr5(X_COMMA_LBOUND_X(p%wgtfacq1_c)), &
        & inv_ddqz_z_half = gen_repr5(p%inv_ddqz_z_half), &
        & inv_ddqz_z_half_e = gen_repr5(p%inv_ddqz_z_half_e), &
        & inv_ddqz_z_half_v = gen_repr5(p%inv_ddqz_z_half_v), &
        & inv_ddqz_z_full_e = gen_repr5(p%inv_ddqz_z_full_e), &
        & wgtfac_e = gen_repr5(X_COMMA_LBOUND_X(p%wgtfac_e)), &
        & wgtfacq_e = gen_repr5(X_COMMA_LBOUND_X(p%wgtfacq_e)), &
        & wgtfacq1_e = gen_repr5(X_COMMA_LBOUND_X(p%wgtfacq1_e)) &
        & )
  END SUBROUTINE get_nh_metrics

  FUNCTION get_comm_pattern(cdescr) RESULT(pat_ptr)
    CHARACTER(len=*), PARAMETER :: context = module_name //'::get_comm_pattern'
    TYPE(t_comm_pattern_cdescr), INTENT(in) :: cdescr
    CLASS(t_comm_pattern), POINTER :: pat_ptr
    TYPE(t_comm_pattern_descr), pointer :: descr_ptr
    CALL c_f_POINTER(cdescr%cptr, descr_ptr)
    SELECT TYPE (ptr => descr_ptr%ptr)
    CLASS is (t_comm_pattern)
      pat_ptr => ptr
    CLASS DEFAULT
      CALL finish(context,"cannot resolve descr_ptr%ptr")
    END SELECT
  END FUNCTION get_comm_pattern

  FUNCTION get_mo_model_domain_p_patch_descr(id) RESULT(f2c_patch_descr) BIND(c)
    CHARACTER(len=*), PARAMETER :: context = module_name //'::get_mo_model_domain_p_patch_descr'
    INTEGER(c_int), VALUE, INTENT(in) :: id
    TYPE(t_f2c_patch_descr) :: f2c_patch_descr
    f2c_patch_descr%cptr = c_null_ptr
    IF (.NOT. ALLOCATED(p_patch)) CALL finish(context,'p_patch not allocated')
    IF (id >= LBOUND(p_patch,1) .AND. id <= UBOUND(p_patch,1)) THEN
      IF (p_patch(id)%id /= id) CALL finish(context,'unexpected patch%id')
      f2c_patch_descr%cptr = c_LOC(p_patch(id))
    ENDIF
  END FUNCTION get_mo_model_domain_p_patch_descr

  SUBROUTINE f2c_message(cname, cname_len, ctext, ctext_len) BIND(c)
    CHARACTER(c_char), DIMENSION(*), INTENT(in) :: cname, ctext
    INTEGER(c_int), VALUE :: cname_len, ctext_len
    INTEGER :: my_fname_len, my_ftext_len
    my_fname_len = MIN(cname_len, filename_max)
    my_ftext_len = MIN(ctext_len, filename_max)
    CALL my_msg()
  CONTAINS
    SUBROUTINE my_msg
      CHARACTER(len=my_fname_len) :: my_fname
      CHARACTER(len=my_ftext_len) :: my_ftext
      CALL aux_copy_cstring(cname, my_fname, my_fname_len)
      CALL aux_copy_cstring(ctext, my_ftext, my_ftext_len)
      CALL message(my_fname, my_ftext)
    END SUBROUTINE my_msg
  END SUBROUTINE f2c_message

  SUBROUTINE f2c_finish(cname, cname_len, ctext, ctext_len) BIND(c)
    CHARACTER(c_char), DIMENSION(*), INTENT(in) :: cname, ctext
    INTEGER(c_int), VALUE :: cname_len, ctext_len
    INTEGER :: my_fname_len, my_ftext_len
    my_fname_len = MIN(cname_len, filename_max)
    my_ftext_len = MIN(ctext_len, filename_max)
    CALL my_fin()
  CONTAINS
    SUBROUTINE my_fin
      CHARACTER(len=my_fname_len) :: my_fname
      CHARACTER(len=my_ftext_len) :: my_ftext
      CALL aux_copy_cstring(cname, my_fname, my_fname_len)
      IF (my_ftext_len > 0) THEN
        CALL aux_copy_cstring(ctext, my_ftext, my_ftext_len)
        CALL finish(my_fname, my_ftext)
      ELSE
        CALL finish(my_fname)
      ENDIF
    END SUBROUTINE my_fin
  END SUBROUTINE f2c_finish

  SUBROUTINE aux_copy_cstring(cstr, fstr, n)
    INTEGER, INTENT(in) :: n
    CHARACTER(c_char), DIMENSION(n), INTENT(in) :: cstr
    CHARACTER(len=n), INTENT(out) :: fstr
    INTEGER :: i
    DO i = 1, n
      fstr(i:i) = cstr(i)
    ENDDO
  END SUBROUTINE aux_copy_cstring

  FUNCTION f2c_new_timer(cname, cname_len) RESULT(itimer) BIND(c)
    CHARACTER(c_char), DIMENSION(*), INTENT(in) :: cname
    INTEGER(c_int), VALUE, INTENT(in) :: cname_len
    INTEGER(c_int) :: itimer
    INTEGER :: my_fname_len
    my_fname_len = MIN(cname_len, filename_max)
    CALL my_sub()
  CONTAINS
    SUBROUTINE my_sub
      CHARACTER(len=my_fname_len) :: my_fname
      CALL aux_copy_cstring(cname, my_fname, my_fname_len)
      itimer = new_timer(my_fname)
    END SUBROUTINE my_sub
  END FUNCTION f2c_new_timer

  SUBROUTINE f2c_timer_start(it) BIND(c)
    INTEGER(c_int), VALUE, INTENT(in) :: it
    CALL timer_start(it)
  END SUBROUTINE f2c_timer_start

  SUBROUTINE f2c_timer_stop(it) BIND(c)
    INTEGER(c_int), VALUE, INTENT(in) :: it
    CALL timer_stop(it)
  END SUBROUTINE f2c_timer_stop

  REAL(c_double) FUNCTION f2c_timer_value(it) BIND(c)
    INTEGER(c_int), VALUE, INTENT(in) :: it
    f2c_timer_value = timer_val(it)
  END FUNCTION f2c_timer_value

  ! ltimer=.false. means level 0 (mo_run_nml forces that as well); with
  ! ltimer=.true. the plain IF (ltimer) guards measure whatever timers_level
  ! says, so the ragnarok timers mirroring them (threshold 1) need level 1
  ! as the floor
  INTEGER(c_int) FUNCTION f2c_get_timers_level() BIND(c)
    f2c_get_timers_level = INT(MERGE(MAX(timers_level, 1), 0, ltimer), c_int)
  END FUNCTION f2c_get_timers_level

  SUBROUTINE get_aes_vdf_config(jg, cfg) BIND(c)
    USE mo_aes_vdf_config, ONLY: aes_vdf_config, aes_vdf_config_is_init
    USE mo_grid_config, ONLY: n_dom
    USE mo_turb_vdiff_config, ONLY: t_vdiff_config, vdiff_config_init
    USE mo_ragnarok_f2c_config, ONLY: t_f2c_turb_vdiff_config
    CHARACTER(len=*), PARAMETER :: context = module_name //'::get_aes_vdf_config'
    INTEGER(c_int), VALUE, INTENT(in) :: jg
    TYPE(t_f2c_turb_vdiff_config), INTENT(out) :: cfg
    TYPE(t_vdiff_config) :: local_cfg
    ! aes_vdf_config is statically sized (max_dom); only 1..n_dom holds real values
    IF (jg < 1 .OR. jg > n_dom) CALL finish(context,'invalid domain id')
    ! by the time init_ragnarok_support takes this snapshot (from within
    ! construct_atmo_nonhydrostatic), vdiff_config_update has already derived
    ! f_theta0, c_e and rturb_prandtl on the global config: via init_aes_phy_params
    ! under aes forcing, via prepare_test_aes_vdf_config under the testbed; and
    ! nothing touches the config once the model runs.
    !
    ! reading aes_vdf_config before it's written is uninitialised memory - a
    ! signalling NaN under NAG's -nan. Fall back to a default config unless
    ! aes_vdf_config_is_init confirms it's real; vdiff_config_init derives
    ! f_theta0, c_e and rturb_prandtl itself.
    IF (aes_vdf_config_is_init) THEN
      local_cfg = aes_vdf_config(jg)
    ELSE
      CALL vdiff_config_init(local_cfg)
      ! say so rather than passing off defaults as if they were the model's own
      IF (jg == 1) CALL warning(context, 'aes_vdf_config was never initialised: &
           &ragnarok gets a default vdiff config')
    END IF
    ASSOCIATE(c => local_cfg)
      cfg%lsfc_mom_flux = c%lsfc_mom_flux
      cfg%lsfc_heat_flux = c%lsfc_heat_flux
      cfg%pr0 = c%pr0
      cfg%f_tau0 = c%f_tau0
      cfg%f_theta0 = c%f_theta0
      cfg%f_tau_limit_fraction = c%f_tau_limit_fraction
      cfg%f_theta_limit_fraction = c%f_theta_limit_fraction
      cfg%f_tau_decay = c%f_tau_decay
      cfg%f_theta_decay = c%f_theta_decay
      cfg%ek_ep_ratio_stable = c%ek_ep_ratio_stable
      cfg%ek_ep_ratio_unstable = c%ek_ep_ratio_unstable
      cfg%c_f = c%c_f
      cfg%c_n = c%c_n
      cfg%c_e = c%c_e
      cfg%wmc = c%wmc
      cfg%fsl = c%fsl
      cfg%fbl = c%fbl
      cfg%lmix_max = c%lmix_max
      cfg%z0m_min = c%z0m_min
      cfg%z0m_ice = c%z0m_ice
      cfg%z0m_oce = c%z0m_oce
      cfg%turb = c%turb
      cfg%use_tmx = c%use_tmx
      cfg%solver_type = c%solver_type
      cfg%energy_type = c%energy_type
      cfg%dissipation_factor = c%dissipation_factor
      cfg%use_louis = c%use_louis
      cfg%use_louis_land = c%use_louis_land
      cfg%use_louis_ice = c%use_louis_ice
      cfg%louis_constant_b = c%louis_constant_b
      cfg%use_km_const = c%use_km_const
      cfg%km_const = c%km_const
      cfg%use_scale_turb_energy_flux = c%use_scale_turb_energy_flux
      cfg%scale_turb_energy_flux = c%scale_turb_energy_flux
      cfg%smag_constant = c%smag_constant
      cfg%turb_prandtl = c%turb_prandtl
      cfg%rturb_prandtl = c%rturb_prandtl
      cfg%km_min = c%km_min
      cfg%max_turb_scale = c%max_turb_scale
      cfg%min_sfc_wind = c%min_sfc_wind
      cfg%wind_g = c%wind_g
      cfg%lcuda_graph_vdf = c%lcuda_graph_vdf
    END ASSOCIATE
  END SUBROUTINE get_aes_vdf_config

  ! snapshotted at config::init(): jks_cloudy is derived by eval_aes_phy_config
  ! (init_aes_phy_params), which construct_atmo_nonhydrostatic runs before
  ! init_ragnarok_support
  SUBROUTINE get_aes_phy_config(jg, cfg) BIND(c)
    USE mo_aes_phy_config, ONLY: aes_phy_config
    USE mo_grid_config, ONLY: n_dom
    USE mo_ragnarok_f2c, ONLY: f2c_index_shift
    USE mo_ragnarok_f2c_config, ONLY: t_f2c_aes_phy_config
    CHARACTER(len=*), PARAMETER :: context = module_name //'::get_aes_phy_config'
    INTEGER(c_int), VALUE, INTENT(in) :: jg
    TYPE(t_f2c_aes_phy_config), INTENT(out) :: cfg
    ! aes_phy_config is statically sized (max_dom); only 1..n_dom holds real values
    IF (jg < 1 .OR. jg > n_dom) CALL finish(context,'invalid domain id')
    cfg%fc_mig = aes_phy_config(jg)%fc_mig
    cfg%jks_cloudy = f2c_index_shift(aes_phy_config(jg)%jks_cloudy)
  END SUBROUTINE get_aes_phy_config

  SUBROUTINE get_cloud_mig_config(jg, cfg) BIND(c)
    USE mo_cloud_mig_config, ONLY: cloud_mig_config
    USE mo_grid_config, ONLY: n_dom
    USE mo_ragnarok_f2c_config, ONLY: t_f2c_cloud_mig_config
    CHARACTER(len=*), PARAMETER :: context = module_name //'::get_cloud_mig_config'
    INTEGER(c_int), VALUE, INTENT(in) :: jg
    TYPE(t_f2c_cloud_mig_config), INTENT(out) :: cfg
    ! cloud_mig_config is statically sized (max_dom); only 1..n_dom holds real values
    IF (jg < 1 .OR. jg > n_dom) CALL finish(context,'invalid domain id')
    cfg%cia = cloud_mig_config(jg)%cia
  END SUBROUTINE get_cloud_mig_config

  ! tracer ids defined in mo_run_config and set by init_tracer_settings
  ! and, under aes forcing, overridden by init_aes_phy_tracer.
  ! These are the final values.
  ! The shift maps an unset id (0) to -1.
  SUBROUTINE get_tracer_config(cfg) BIND(c)
    USE mo_run_config, ONLY: ntracer, iqv, iqc, iqi, iqr, iqs, iqg, iqnc, iqni, iqt, ico2
    USE mo_ragnarok_f2c, ONLY: f2c_index_shift
    USE mo_ragnarok_f2c_config, ONLY: t_f2c_tracer_config
    TYPE(t_f2c_tracer_config), INTENT(out) :: cfg
    ! structure constructor: a component left out here is a compile error
    cfg = t_f2c_tracer_config( &
         & ntracer = ntracer, &
         & iqv = f2c_index_shift(iqv), &
         & iqc = f2c_index_shift(iqc), &
         & iqi = f2c_index_shift(iqi), &
         & iqr = f2c_index_shift(iqr), &
         & iqs = f2c_index_shift(iqs), &
         & iqg = f2c_index_shift(iqg), &
         & iqnc = f2c_index_shift(iqnc), &
         & iqni = f2c_index_shift(iqni), &
         & iqt = f2c_index_shift(iqt), &
         & ico2 = f2c_index_shift(ico2))
  END SUBROUTINE get_tracer_config

END MODULE mo_ragnarok_support
#endif /* __NO_RAGNAROK__ */
