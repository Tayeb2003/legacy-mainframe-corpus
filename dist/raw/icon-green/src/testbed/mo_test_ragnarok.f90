! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

MODULE mo_test_ragnarok
  USE ISO_C_BINDING,          ONLY: c_char, c_int, c_double, c_loc, c_ptr, c_associated
  USE mo_kind,                ONLY: sp, dp, wp
  USE mo_impl_constants,      ONLY: start_prog_cells, end_prog_cells, &
       &                            min_rlcell_int, grf_bdywidth_c, &
       &                            min_rledge_int, grf_bdywidth_e, &
       &                            min_rlvert, &
       &                            ON_CELLS, ON_EDGES, ON_VERTICES
  USE mo_exception,           ONLY: message, finish
  USE mo_model_domain,        ONLY: t_patch, p_patch
  USE mo_intp_data_strc,      ONLY: t_int_state, p_int_state
  USE mo_nonhydro_types,      ONLY: t_nh_metrics
  USE mo_nonhydro_state,      ONLY: p_nh_state
  USE mo_parallel_config,     ONLY: nproma
  USE mo_run_config,          ONLY: ltimer, &
       &                            ntracer, iqv, iqc, iqi, iqr, iqs, iqg, iqnc, iqni, iqt, ico2
  USE mo_real_timer,          ONLY: timer_count
  USE mo_loopindices,         ONLY: get_indices_c, get_indices_e, get_indices_v
  USE mo_sync,                ONLY: sync_patch_array, SYNC_C
  USE mo_atmo_model,          ONLY: construct_atmo_model, destruct_atmo_model
  USE mo_atmo_nonhydrostatic, ONLY: construct_atmo_nonhydrostatic, destruct_atmo_nonhydrostatic
  USE mo_async_latbc_types,   ONLY: t_latbc_data
  USE mo_aes_vdf_config,      ONLY: aes_vdf_config, aes_vdf_config_is_init
  USE mo_turb_vdiff_config,   ONLY: t_vdiff_config, vdiff_config_init, vdiff_config_update
  USE mo_aes_phy_config,      ONLY: aes_phy_config
  USE mo_cloud_mig_config,    ONLY: cloud_mig_config
  USE mo_ragnarok_testbed,    ONLY: ragnarok_icon_bridge_testbed_check_init, &
       &                            ragnarok_icon_bridge_testbed_message, &
       &                            ragnarok_icon_bridge_testbed_repr5sum, &
       &                            ragnarok_icon_bridge_get_patch_info, &
       &                            ragnarok_icon_bridge_get_domain_info, &
       &                            ragnarok_icon_bridge_avg_stencil_2d, &
       &                            ragnarok_icon_bridge_scan_2d, &
       &                            ragnarok_icon_bridge_collapse_3d, &
       &                            ragnarok_icon_bridge_testbed_get_indices, &
       &                            ragnarok_icon_bridge_testbed_get_blocks, &
       &                            ragnarok_icon_bridge_testbed_probe_cells, &
       &                            ragnarok_icon_bridge_testbed_probe_edges, &
       &                            ragnarok_icon_bridge_testbed_probe_verts, &
       &                            ragnarok_icon_bridge_testbed_probe_int_state_cells, &
       &                            ragnarok_icon_bridge_testbed_probe_int_state_edges, &
       &                            ragnarok_icon_bridge_testbed_probe_int_state_verts, &
       &                            ragnarok_icon_bridge_testbed_probe_int_state_extents, &
       &                            ragnarok_icon_bridge_testbed_probe_nh_metrics_cells, &
       &                            ragnarok_icon_bridge_testbed_probe_nh_metrics_edges, &
       &                            ragnarok_icon_bridge_testbed_probe_nh_metrics_les_extents, &
       &                            ragnarok_icon_bridge_testbed_bounds_cells, &
       &                            ragnarok_icon_bridge_testbed_bounds_edges, &
       &                            ragnarok_icon_bridge_testbed_bounds_verts, &
       &                            ragnarok_icon_bridge_testbed_get_aes_vdf_config, &
       &                            ragnarok_icon_bridge_testbed_timer, &
       &                            ragnarok_icon_bridge_testbed_timer_team, &
       &                            ragnarok_icon_bridge_testbed_get_aes_phy_config, &
       &                            ragnarok_icon_bridge_testbed_get_cloud_mig_config, &
       &                            ragnarok_icon_bridge_testbed_get_tracer_config
  USE mo_ragnarok_f2c, ONLY: ragnarok_sync_patch_array_r3_sync_c, &
       &                     ragnarok_sync_patch_array_s3_sync_c, &
       &                     t_f2c_repr5, gen_repr5, f2c_kind_values
  USE mo_ragnarok_f2c_config, ONLY: t_f2c_turb_vdiff_config, &
       &                            t_f2c_aes_phy_config, t_f2c_cloud_mig_config, &
       &                            t_f2c_tracer_config
  USE mo_ragnarok, ONLY: getKokkosVersion
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: run_ragnarok_tests

  CHARACTER(len=*), PARAMETER :: module_name = 'mo_test_ragnarok'

CONTAINS

  SUBROUTINE run_ragnarok_tests(namelist_filename,shr_namelist_filename)
    CHARACTER(LEN=*), INTENT(in) :: namelist_filename
    CHARACTER(LEN=*), INTENT(in) :: shr_namelist_filename
    TYPE(t_latbc_data) :: latbc
#ifdef __NO_RAGNAROK__
    CHARACTER(len=*), PARAMETER :: context = module_name //'::run_ragnarok_tests'
    CALL finish(context, "ragnarok tests require --enable-ragnarok")
#endif

    ! the bridge snapshots aes_vdf_config during init_ragnarok_support (run from
    ! within construct_atmo_nonhydrostatic below), so the test values must be in
    ! place before that
    CALL prepare_test_aes_vdf_config()
    CALL prepare_test_mig_configs()

    ! construct_atmo_model internally calls init_ragnarok
    CALL construct_atmo_model(namelist_filename,shr_namelist_filename)

    ! the tracer ids are (re)set by init_tracer_settings inside
    ! construct_atmo_model, so their test values go in only afterwards
    CALL prepare_test_tracer_config()

    ! brings up the nonhydrostatic state, so init_ragnarok_support (called from
    ! within, once p_nh_state exists) fires under the testbed too
    CALL construct_atmo_nonhydrostatic(latbc)

    ! tests:
    CALL test_icon_bridge

    CALL destruct_atmo_nonhydrostatic(latbc)

    ! destruct_atmo_model internally calls finalize_ragnarok
    CALL destruct_atmo_model()

  END SUBROUTINE run_ragnarok_tests

  SUBROUTINE test_icon_bridge
    CALL ragnarok_icon_bridge_testbed_check_init()
    CALL ragnarok_icon_bridge_testbed_message()
    CALL test_kokkos_version()
    CALL test_ragnarok_sync_patch_array_r3_sync_c()
    CALL test_ragnarok_sync_patch_array_s3_sync_c()
    CALL test_f2c_array_representation()
    CALL test_ragnarok_patch_info()
    CALL test_ragnarok_domain_info()
    CALL test_gridrange()
    CALL test_iteration()
    CALL test_scan_iteration()
    CALL test_collapse_iteration()
    CALL test_grid_probes()
    CALL test_int_state()
    CALL test_nh_metrics()
    CALL test_aes_vdf_config()
    CALL test_timer_backend()
    CALL test_timer_team()
    CALL test_aes_phy_config()
    CALL test_cloud_mig_config()
    CALL test_tracer_config()
  END SUBROUTINE test_icon_bridge

  SUBROUTINE test_kokkos_version()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_kokkos_version'
    CHARACTER(c_char), POINTER :: ptr(:)
    CHARACTER(:), ALLOCATABLE :: version
    INTEGER :: i, n, dot_position, major_version, read_status
    CALL getKokkosVersion(ptr)
    n = SIZE(ptr)
    ALLOCATE(CHARACTER(n) :: version)
    DO i = 1, n
      version(i:i) = ptr(i)
    END DO
    dot_position = INDEX(version, '.')
    IF (dot_position == 0) CALL finish(context,'Unexpected Kokkos version format:'//version)
    READ(version(1:dot_position-1),*,IOSTAT=read_status) major_version
    IF (read_status /= 0) CALL finish(context,'Unexpected Kokkos version format:'//version)
    IF (major_version < 4) CALL finish(context,'Kokkos version >= 4 required, found '//version)
    CALL message(context,'Test passed. Kokkos version = '//version)
  END SUBROUTINE test_kokkos_version

  SUBROUTINE test_ragnarok_sync_patch_array_r3_sync_c()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_ragnarok_sync_patch_array_r3_sync_c'
    INTEGER :: pid
    REAL(dp), ALLOCATABLE :: arr(:,:,:), ref(:,:,:)
    TYPE(t_patch), POINTER :: patch
    INTEGER :: ia, ib, k, na, p
    pid = LBOUND(p_patch,1)
    patch => p_patch(pid)
    ALLOCATE(ref(nproma, patch%nlev, patch%nblks_c))
    p = (patch%rank+1) * 10000
    ref = -REAL(p,dp)
    DO ib = 1, patch%nblks_c
      na = MERGE(nproma, patch%npromz_c, ib < patch%nblks_c)
      DO k = 1, patch%nlev
        DO ia = 1, na
          p = p + 1
          ref(ia,k,ib) = REAL(p,dp)
        ENDDO
      ENDDO
    ENDDO
    arr = ref
    CALL sync_patch_array(SYNC_C, patch, ref, lacc=.FALSE.)
    IF (ALL(arr == ref)) CALL message(context,'Note: test not significant')
    CALL ragnarok_sync_patch_array_r3_sync_c(pid, arr,[nproma, patch%nlev, patch%nblks_c])
    IF (ALL(arr == ref)) THEN
      CALL message(context,'Test passed.')
    ELSE
      CALL finish(context,'Test failed')
    ENDIF
  END SUBROUTINE test_ragnarok_sync_patch_array_r3_sync_c

  SUBROUTINE test_ragnarok_sync_patch_array_s3_sync_c()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_ragnarok_sync_patch_array_s3_sync_c'
    INTEGER :: pid
    REAL(sp), ALLOCATABLE :: arr(:,:,:), ref(:,:,:)
    TYPE(t_patch), POINTER :: patch
    INTEGER :: ia, ib, k, na, p
    pid = LBOUND(p_patch,1)
    patch => p_patch(pid)
    ALLOCATE(ref(nproma, patch%nlev, patch%nblks_c))
    p = (patch%rank+1) * 10000
    ref = -REAL(p,sp)
    DO ib = 1, patch%nblks_c
      na = MERGE(nproma, patch%npromz_c, ib < patch%nblks_c)
      DO k = 1, patch%nlev
        DO ia = 1, na
          p = p + 1
          ref(ia,k,ib) = REAL(p,sp)
        ENDDO
      ENDDO
    ENDDO
    arr = ref
    CALL sync_patch_array(SYNC_C, patch, ref, lacc=.FALSE.)
    IF (ALL(arr == ref)) CALL message(context,'Note: test not significant')
    CALL ragnarok_sync_patch_array_s3_sync_c(pid, arr,[nproma, patch%nlev, patch%nblks_c])
    IF (ALL(arr == ref)) THEN
      CALL message(context,'Test passed.')
    ELSE
      CALL finish(context,'Test failed')
    ENDIF
  END SUBROUTINE test_ragnarok_sync_patch_array_s3_sync_c

  SUBROUTINE test_f2c_array_representation
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_f2c_array_representation'
    INTEGER, TARGET :: i1(2*3*5), i2(2*3,5), i3(2,3,5), i4(2,3,1,5)
    REAL(dp), TARGET :: d2(2*3,5), d3(2,3,5), d4(2,3,1,5), dsum
    REAL(sp), TARGET :: s2(2*3,5), s3(2,3,5), s4(2,3,1,5), ssum
    INTEGER :: i, isum
    INTEGER, PARAMETER :: isum_ref = 465

    ! INTEGER suport of gen_repr5 is limited to INTEGER(c_int)
    IF (KIND(i1) /= c_int) CALL finish(context, 'default INTEGER kind /= c_int not supported')

    i1 = [(i, i=1,30)]
    CALL my_meta_data_check('i1', gen_repr5(i1, LBOUND(i1)), C_LOC(i1), f2c_kind_values%c_int, SHAPE(i1))
    CALL ragnarok_icon_bridge_testbed_repr5sum(gen_repr5(i1, LBOUND(i1)),isum)
    IF (isum /= isum_ref) CALL finish(context, 'Test i1: failed')

    i2 = RESHAPE(i1, SHAPE(i2))
    CALL my_meta_data_check('i2', gen_repr5(i2, LBOUND(i2)), C_LOC(i2), f2c_kind_values%c_int, SHAPE(i2))
    CALL ragnarok_icon_bridge_testbed_repr5sum(gen_repr5(i2, LBOUND(i2)),isum)
    IF (isum /= isum_ref) CALL finish(context, 'Test i2: failed')

    i3 = RESHAPE(i1, SHAPE(i3))
    CALL my_meta_data_check('i3', gen_repr5(i3, LBOUND(i3)), C_LOC(i3), f2c_kind_values%c_int, SHAPE(i3))
    CALL ragnarok_icon_bridge_testbed_repr5sum(gen_repr5(i3, LBOUND(i3)),isum)
    IF (isum /= isum_ref) CALL finish(context, 'Test i3: failed')

    i4 = RESHAPE(i1, SHAPE(i4))

    d2 = REAL(i2, dp)
    CALL my_meta_data_check('d2', gen_repr5(d2, LBOUND(d2)), C_LOC(d2), f2c_kind_values%c_double, SHAPE(d2))
    CALL ragnarok_icon_bridge_testbed_repr5sum(gen_repr5(d2, LBOUND(d2)),dsum)
    IF (NINT(dsum) /= isum_ref) CALL finish(context, 'Test d2: failed')

    d3 = REAL(i3, dp)
    CALL my_meta_data_check('d3', gen_repr5(d3, LBOUND(d3)), C_LOC(d3), f2c_kind_values%c_double, SHAPE(d3))
    CALL ragnarok_icon_bridge_testbed_repr5sum(gen_repr5(d3, LBOUND(d3)),dsum)
    IF (NINT(dsum) /= isum_ref) CALL finish(context, 'Test d3: failed')

    d4 = REAL(i4, dp)
    CALL my_meta_data_check('d4', gen_repr5(d4, LBOUND(d4)), C_LOC(d4), f2c_kind_values%c_double, SHAPE(d4))
    CALL ragnarok_icon_bridge_testbed_repr5sum(gen_repr5(d4, LBOUND(d4)),dsum)
    IF (NINT(dsum) /= isum_ref) CALL finish(context, 'Test d4: failed')

    s2 = REAL(i2, sp)
    CALL my_meta_data_check('s2', gen_repr5(s2, LBOUND(s2)), C_LOC(s2), f2c_kind_values%c_float, SHAPE(s2))
    CALL ragnarok_icon_bridge_testbed_repr5sum(gen_repr5(s2, LBOUND(s2)),ssum)
    IF (NINT(ssum) /= isum_ref) CALL finish(context, 'Test s2: failed')

    s3 = REAL(i3, sp)
    CALL my_meta_data_check('s3', gen_repr5(s3, LBOUND(s3)), C_LOC(s3), f2c_kind_values%c_float, SHAPE(s3))
    CALL ragnarok_icon_bridge_testbed_repr5sum(gen_repr5(s3, LBOUND(s3)),ssum)
    IF (NINT(ssum) /= isum_ref) CALL finish(context, 'Test s3: failed')

    s4 = REAL(i4, sp)
    CALL my_meta_data_check('s4', gen_repr5(s4, LBOUND(s4)), C_LOC(s4), f2c_kind_values%c_float, SHAPE(s4))
    CALL ragnarok_icon_bridge_testbed_repr5sum(gen_repr5(s4, LBOUND(s4)),ssum)
    IF (NINT(ssum) /= isum_ref) CALL finish(context, 'Test s4: failed')

    CALL message(context,'Test passed.')
  CONTAINS
    SUBROUTINE my_meta_data_check(label, r, cptr, f2c_kind, sh)
      CHARACTER(len=*), INTENT(in) :: label
      TYPE(t_f2c_repr5), INTENT(in) :: r
      TYPE(c_ptr), INTENT(in) :: cptr
      INTEGER, INTENT(in):: f2c_kind
      INTEGER, INTENT(in) :: sh(:)
      LOGICAL :: cond
      TYPE(c_ptr) :: r_cptr
      r_cptr = r%cptr ! workaround for Cray compiler bug
      cond = ALL(r%shape_vec5(1:r%rank) == sh) .AND. &
           & c_ASSOCIATED(cptr,r_cptr) .AND. &
           & (f2c_kind == r%f2c_kind)
      IF (.NOT. cond) CALL finish(context,'Test failed: '//label)
    END SUBROUTINE my_meta_data_check
  END SUBROUTINE test_f2c_array_representation

  SUBROUTINE test_ragnarok_patch_info()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_ragnarok_path_info'
    INTEGER :: id, nlev, nblks_c, nblks_e, nblks_v
    LOGICAL :: cond
    IF (UBOUND(p_patch,1) < 1 .OR. LBOUND(p_patch,1) > 1) CALL finish(context,'p_patch(1) not available')
    CALL ragnarok_icon_bridge_get_patch_info(id, nlev, nblks_c, nblks_e, nblks_v)
    cond = (id == LBOUND(p_patch,1)) .AND. &
         & (nlev == p_patch(1)%nlev) .AND. &
         & (nblks_c == p_patch(1)%nblks_c) .AND. &
         & (nblks_e == p_patch(1)%nblks_e) .AND. &
         & (nblks_v == p_patch(1)%nblks_v)
    IF (.NOT. cond) CALL finish(context,'Test failed')
    CALL message(context,'Test passed.')
  END SUBROUTINE test_ragnarok_patch_info

  SUBROUTINE test_ragnarok_domain_info()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_ragnarok_domain_info'
    INTEGER :: my_nproma, id_min, id_max
    TYPE(t_patch), POINTER :: p
    LOGICAL :: cond
    IF (UBOUND(p_patch,1) < 1 .OR. LBOUND(p_patch,1) > 1) CALL finish(context,'p_patch(1) not available')
    p => p_patch(1)
    CALL ragnarok_icon_bridge_get_domain_info(my_nproma, id_min, id_max)
    cond = (my_nproma == nproma) .AND. (id_min == LBOUND(p_patch,1)) .AND. (id_max == UBOUND(p_patch,1))
    IF (.NOT. cond) CALL finish(context,'Test failed')
    CALL message(context,'Test passed.')
  END SUBROUTINE test_ragnarok_domain_info

  FUNCTION get_patch(id) RESULT(patch)
    CHARACTER(len=*), PARAMETER :: context = module_name //'::get_patch'
    INTEGER, INTENT(in) :: id
    TYPE(t_patch), POINTER :: patch
    IF (.NOT. ALLOCATED(p_patch)) CALL finish(context,'p_patch not allocated')
    IF (.NOT. (LBOUND(p_patch,1) <= id .AND. id <= UBOUND(p_patch,1)) ) CALL finish(context,'patch id out of range')
    patch => p_patch(id)
  END FUNCTION get_patch

  SUBROUTINE test_gridrange()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_gridrange'
    TYPE(t_patch), POINTER :: patch
    INTEGER :: pid
    pid = 1
    patch => get_patch(pid)

    ! unique sequence of tests, covering all code below src/atm_phy_aes/
    ! (the vertex case is taken from src/shr_horizontal/mo_intp_coeffs.f90);
    ! comment is about one random representative example

    ! --- on cells ---

    ! tmx/mo_tmx_smagorinsky.f90::compute_mixing_length:
    CALL test_entity(ON_CELLS, 3, min_rlcell_int)

    ! tmx/mo_tmx_field_class.f90::t_domain_constructor:
    CALL test_entity(ON_CELLS, grf_bdywidth_c + 1, min_rlcell_int)

    ! tmx/mo_vdf_atmo.f90, Compute_diagnostics -> get_horizontal_divergence_strain_rate_cell:
    CALL test_entity(ON_CELLS, grf_bdywidth_c + 1, min_rlcell_int-1)

    ! tmx/mo_vdf_atmo.f90, Compute_diagnostics -> interpolate_rate_of_strain_full2half_edge2cell:
    CALL test_entity(ON_CELLS, 3, min_rlcell_int-1)

    ! tmx/mo_vdf_atmo.f90, Compute_diagnostics -> interpolate_eddy_viscosity2cell:
    CALL test_entity(ON_CELLS, grf_bdywidth_c, min_rlcell_int-1)

    ! src/atm_phy_aes/mo_aes_phy_init.f90::init_aes_phy_field:
    CALL test_entity(ON_CELLS, 1, min_rlcell_int)

    ! --- on edges ---

    ! tmx/mo_vdf.f90::Compute_diffusion_hydrometeors:
    CALL test_entity(ON_EDGES, grf_bdywidth_e, min_rledge_int-1)

    ! tmx/mo_tmx_field_class.f90::t_domain_constructor:
    CALL test_entity(ON_EDGES, grf_bdywidth_e + 1, min_rledge_int)

    ! tmx/mo_vdf_atmo.f90, Compute_diagnostics -> interpolate_normal_velocity_edge_interface:
    CALL test_entity(ON_EDGES, 2, min_rledge_int-3)

    ! tmx/mo_vdf_atmo.f90, Compute_diagnostics -> compute_velocity_gradient_tensor:
    CALL test_entity(ON_EDGES, 4, min_rledge_int-2)

    ! --- on vertices ---

    ! src/shr_horizontal/mo_intp_coeffs.f90::init_geo_factors:
    CALL test_entity(ON_VERTICES, 2, min_rlvert)

    CALL message(context,'Test passed.')

  CONTAINS

    SUBROUTINE test_entity(entity, rl_start, rl_end)
      INTEGER, INTENT(in) :: entity, rl_start, rl_end
      INTEGER :: startblk, endblk, startidx, endidx
      INTEGER :: startblk_tst, endblk_tst, startidx_tst, endidx_tst
      INTEGER :: jb, npoints
      CHARACTER(len=8) :: entity_name
      CHARACTER(len=80) :: my_text

      SELECT CASE (entity)
      CASE (ON_CELLS)
        entity_name = 'cells'
        startblk = patch%cells%start_block(rl_start)
        endblk   = patch%cells%end_block(rl_end)
      CASE (ON_EDGES)
        entity_name = 'edges'
        startblk = patch%edges%start_block(rl_start)
        endblk   = patch%edges%end_block(rl_end)
      CASE (ON_VERTICES)
        entity_name = 'verts'
        startblk = patch%verts%start_block(rl_start)
        endblk   = patch%verts%end_block(rl_end)
      CASE default
        CALL finish(context,'invalid entity')
      END SELECT

      WRITE(my_text,'(3a,i0,a,i0)') 'test_entity(', trim(entity_name), &
           & '): rl_start, rl_end = ', rl_start, ', ', rl_end
      CALL message(context, trim(my_text))

      IF (startblk > endblk) CALL message(context,'found empty block range in '//trim(entity_name)//' case')
      CALL ragnarok_icon_bridge_testbed_get_blocks(pid, entity, startblk_tst, endblk_tst, rl_start, rl_end)
      IF (.NOT. ranges_are_equivalent(startblk, endblk, startblk_tst, endblk_tst)) &
           & CALL finish(context,'range block error detected')

      npoints = 0
      DO jb = startblk, endblk
        SELECT CASE (entity)
        CASE (ON_CELLS)
          CALL get_indices_c(patch, jb, startblk, endblk, startidx, endidx, rl_start, rl_end)
        CASE (ON_EDGES)
          CALL get_indices_e(patch, jb, startblk, endblk, startidx, endidx, rl_start, rl_end)
        CASE (ON_VERTICES)
          CALL get_indices_v(patch, jb, startblk, endblk, startidx, endidx, rl_start, rl_end)
          ! unlike get_indices_c/e, get_indices_v does not clamp the start index to >= 1;
          ! iterating an unclamped startidx < 1 would address fortran arrays out of bounds
          IF (startidx < 1 .AND. startidx <= endidx) &
               & CALL finish(context,'get_indices_v returned startidx < 1 (missing clamp)')
        END SELECT
        IF (startidx > endidx) THEN
          WRITE(my_text,'(3a,i0)') 'found empty index range in ', trim(entity_name), ' case at jb = ', jb
          CALL message(context, trim(my_text))
        END IF
        CALL ragnarok_icon_bridge_testbed_get_indices(pid, entity, jb, startidx_tst, endidx_tst, rl_start, rl_end)
        IF (.NOT. ranges_are_equivalent(startidx, endidx, startidx_tst, endidx_tst)) &
             & CALL finish(context,'range index error detected')
        npoints = npoints + MAX(0, endidx - startidx + 1)
      ENDDO
      IF (npoints == 0) CALL message(context,'found empty range')

    END SUBROUTINE test_entity

    ! ranges are compared as iteration spaces: all empty ranges are
    ! equivalent, whatever integers encode them (the C++ side normalizes
    ! empty ranges, the Fortran side reports raw bounds)
    LOGICAL FUNCTION ranges_are_equivalent(start_ref, end_ref, start_tst, end_tst)
      INTEGER, INTENT(in) :: start_ref, end_ref, start_tst, end_tst
      IF (start_ref > end_ref) THEN
        ranges_are_equivalent = (start_tst > end_tst)
      ELSE
        ranges_are_equivalent = (start_tst == start_ref) .AND. (end_tst == end_ref)
      END IF
    END FUNCTION ranges_are_equivalent

  END SUBROUTINE test_gridrange

  SUBROUTINE test_iteration()
    USE mo_icon_interpolation_scalar, only: cell_avg
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_iteration'
    TYPE(t_patch), POINTER :: patch
    INTEGER :: pid, nblks
    INTEGER :: jb, jc
    REAL(wp), TARGET, ALLOCATABLE :: ref_in(:,:), ref_out(:,:), coeff(:,:,:)
    REAL(wp), TARGET, ALLOCATABLE :: tst_in(:,:), tst_out(:,:)
    REAL(wp), POINTER:: psi_in(:,:,:), psi_out(:,:,:)
    pid = 1
    patch =>  get_patch(pid)
    nblks = patch%nblks_c
    ALLOCATE(ref_in(nproma, nblks), ref_out(nproma, nblks), &
         &   tst_in(nproma, nblks), tst_out(nproma, nblks), &
         &   coeff(nproma, 4, nblks) )

    ! init data; unused tail of last block is poisoned with signaling NaNs
    ref_in = get_test_array_c(patch)
    ref_out = 0.0_wp
    coeff = 1.0_wp

    ! reference data:
    psi_in(1:nproma,1:1,1:nblks) => ref_in
    psi_out(1:nproma,1:1,1:nblks) => ref_out
    CALL cell_avg(psi_in, patch, coeff, psi_out, .FALSE., 1, 1, start_prog_cells, end_prog_cells)

    ! test data:
    tst_in = ref_in
    tst_out = 0.0_wp
    CALL ragnarok_icon_bridge_avg_stencil_2d(pid, gen_repr5(tst_in, LBOUND(tst_in)), gen_repr5(tst_out, LBOUND(tst_out)))

    ! comparison:
    ! - exact (/=) checks are used here bc we don't expect any rounding from
    !   the small whole number input
    ! - input check skip the NaN-poisoned padding (NaN /= NaN is true)
    ! - output checks cover the full array to detect writes into the padding
    DO jb = 1, nblks
      DO jc = 1, nproma
        IF (.NOT. (jb == nblks .AND. jc > patch%npromz_c)) THEN
          IF (tst_in(jc,jb) /= ref_in(jc,jb)) THEN
            CALL finish(context,'Test failed: tst_in(jc,jb) /= ref_in(jc,jb)')
          ENDIF
        ENDIF
        IF (tst_out(jc,jb) /= ref_out(jc,jb)) THEN
          CALL finish(context,'Test failed: tst_out(jc,jb) /= ref_out(jc,jb)')
        ENDIF
      ENDDO
    ENDDO
    CALL message(context,'Test passed.')
  END SUBROUTINE test_iteration

  ! checks the `serial` loop tag: a running sum with loop-carried dependencies
  ! across jc and jb must match the Fortran reference exactly - this only
  ! holds if the C++ side executes both loops serially and in order
  SUBROUTINE test_scan_iteration()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_scan_iteration'
    TYPE(t_patch), POINTER :: patch
    INTEGER :: pid, nblks
    INTEGER :: jb, jc, jbs, jbe, jcs, jce
    REAL(wp) :: current_sum
    REAL(wp), TARGET, ALLOCATABLE :: ref_in(:,:), ref_out(:,:)
    REAL(wp), TARGET, ALLOCATABLE :: tst_in(:,:), tst_out(:,:)
    pid = 1
    patch => get_patch(pid)
    nblks = patch%nblks_c
    ALLOCATE(ref_in(nproma, nblks), ref_out(nproma, nblks), &
         &   tst_in(nproma, nblks), tst_out(nproma, nblks))

    ! init data; unused tail of last block is poisoned with signaling NaNs
    ref_in = get_test_array_c(patch)
    ref_out = 0.0_wp

    ! reference data: running sum over the prognostic cells in (jc,jb) order
    jbs = patch%cells%start_block(start_prog_cells)
    jbe = patch%cells%end_block(end_prog_cells)
    current_sum = 0.0_wp
    DO jb = jbs, jbe
      CALL get_indices_c(patch, jb, jbs, jbe, jcs, jce, start_prog_cells, end_prog_cells)
      DO jc = jcs, jce
        current_sum = current_sum + ref_in(jc,jb)
        ref_out(jc,jb) = current_sum
      ENDDO
    ENDDO

    ! test data:
    tst_in = ref_in
    tst_out = 0.0_wp
    CALL ragnarok_icon_bridge_scan_2d(pid, gen_repr5(tst_in, LBOUND(tst_in)), gen_repr5(tst_out, LBOUND(tst_out)))

    ! comparison: same policy as in test_iteration (exact checks, NaN-poisoned
    ! input padding skipped, output checks cover the full array)
    DO jb = 1, nblks
      DO jc = 1, nproma
        IF (.NOT. (jb == nblks .AND. jc > patch%npromz_c)) THEN
          IF (tst_in(jc,jb) /= ref_in(jc,jb)) THEN
            CALL finish(context,'Test failed: tst_in(jc,jb) /= ref_in(jc,jb)')
          ENDIF
        ENDIF
        IF (tst_out(jc,jb) /= ref_out(jc,jb)) THEN
          CALL finish(context,'Test failed: tst_out(jc,jb) /= ref_out(jc,jb)')
        ENDIF
      ENDDO
    ENDDO
    CALL message(context,'Test passed.')
  END SUBROUTINE test_scan_iteration

  ! checks the collapsed level+index loop (index_loop with a LevelRange): a
  ! plain elemental expression out = in + (level-1) over every (jb,jk,jc)
  ! element must match the Fortran reference exactly - catches a wrong (jk,jc)
  ! / stride mapping and writes outside the iterated region (the full output
  ! array is compared). The C++ side skips level 1 (LevelRange start 1), so a
  ! wrong level offset is caught too: level 1 outputs must stay zero.
  SUBROUTINE test_collapse_iteration()
    USE, INTRINSIC :: ieee_arithmetic
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_collapse_iteration'
    TYPE(t_patch), POINTER :: patch
    INTEGER :: pid, nblks, nlev
    INTEGER :: jb, jc, jk, jbs, jbe, jcs, jce, p
    REAL(wp), TARGET, ALLOCATABLE :: ref_in(:,:,:), ref_out(:,:,:)
    REAL(wp), TARGET, ALLOCATABLE :: tst_in(:,:,:), tst_out(:,:,:)
    pid = 1
    patch => get_patch(pid)
    nblks = patch%nblks_c
    nlev  = patch%nlev
    ALLOCATE(ref_in(nproma, nlev, nblks), ref_out(nproma, nlev, nblks), &
         &   tst_in(nproma, nlev, nblks), tst_out(nproma, nlev, nblks))

    ! init data; unused tail of last block is poisoned with signaling NaNs
    p = 0
    DO jb = 1, nblks
      DO jk = 1, nlev
        DO jc = 1, nproma
          p = p + 1
          ref_in(jc,jk,jb) = REAL(p, wp)
        ENDDO
      ENDDO
    ENDDO
    DO jk = 1, nlev
      DO jc = patch%npromz_c+1, nproma
        ref_in(jc,jk,nblks) = ieee_value(ref_in(jc,jk,nblks), ieee_signaling_nan)
      ENDDO
    ENDDO
    ref_out = 0.0_wp

    ! reference data: elemental out = in + (jk-1) over the prognostic cells,
    ! levels 2..nlev only ((jk-1) matches the 0-based level index the C++
    ! collapsed loop passes; level 1 is outside its LevelRange)
    jbs = patch%cells%start_block(start_prog_cells)
    jbe = patch%cells%end_block(end_prog_cells)
    DO jb = jbs, jbe
      CALL get_indices_c(patch, jb, jbs, jbe, jcs, jce, start_prog_cells, end_prog_cells)
      DO jk = 2, nlev
        DO jc = jcs, jce
          ref_out(jc,jk,jb) = ref_in(jc,jk,jb) + REAL(jk-1, wp)
        ENDDO
      ENDDO
    ENDDO

    ! test data:
    tst_in = ref_in
    tst_out = 0.0_wp
    CALL ragnarok_icon_bridge_collapse_3d(pid, gen_repr5(tst_in, LBOUND(tst_in)), gen_repr5(tst_out, LBOUND(tst_out)))

    ! comparison: same policy as in test_iteration (exact checks, NaN-poisoned
    ! input padding skipped, output checks cover the full array)
    DO jb = 1, nblks
      DO jk = 1, nlev
        DO jc = 1, nproma
          IF (.NOT. (jb == nblks .AND. jc > patch%npromz_c)) THEN
            IF (tst_in(jc,jk,jb) /= ref_in(jc,jk,jb)) THEN
              CALL finish(context,'Test failed: tst_in(jc,jk,jb) /= ref_in(jc,jk,jb)')
            ENDIF
          ENDIF
          IF (tst_out(jc,jk,jb) /= ref_out(jc,jk,jb)) THEN
            CALL finish(context,'Test failed: tst_out(jc,jk,jb) /= ref_out(jc,jk,jb)')
          ENDIF
        ENDDO
      ENDDO
    ENDDO
    CALL message(context,'Test passed.')
  END SUBROUTINE test_collapse_iteration

  ! helper:
  FUNCTION get_test_array_c(patch) RESULT(arr)
    USE, INTRINSIC :: ieee_arithmetic
    TYPE(t_patch),INTENT(in) :: patch
    REAL(wp), ALLOCATABLE :: arr(:,:)
    INTEGER :: i, j, p
    ALLOCATE(arr(nproma, patch%nblks_c))
    p = 0
    DO j = 1, patch%nblks_c
      DO i = 1, nproma
        p = p + 1
        arr(i,j) = REAL(p,wp)
      ENDDO
    ENDDO
    j = patch%nblks_c
    DO i = patch%npromz_c+1, nproma
      arr(i,j) = ieee_value(arr(i,j), ieee_signaling_nan )
    ENDDO
  END FUNCTION get_test_array_c

  ! spot checks of the C++ patch grid views against the original Fortran patch data;
  ! exact (/=) comparisons are intended: both sides must read the very same data
  SUBROUTINE test_grid_probes()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_grid_probes'
    TYPE(t_patch), POINTER :: patch
    INTEGER :: pid
    pid = 1
    IF (UBOUND(p_patch,1) < pid .OR. LBOUND(p_patch,1) > pid) CALL finish(context,'p_patch(1) not available')
    patch => p_patch(pid)
    CALL test_cells()
    CALL test_edges()
    CALL test_verts()
    CALL message(context,'Test passed.')

  CONTAINS

    ! three sample points: first point, mid grid, last valid point
    SUBROUTINE get_samples(nblks, npromz, ji_vec, jb_vec)
      INTEGER, INTENT(in) :: nblks, npromz
      INTEGER, INTENT(out) :: ji_vec(3), jb_vec(3)
      ji_vec = [1, (nproma + 1)/2, npromz]
      jb_vec = [1, (nblks + 1)/2, nblks]
      ! keep the mid sample valid if it falls into the last block
      IF (jb_vec(2) == nblks) ji_vec(2) = MIN(ji_vec(2), npromz)
    END SUBROUTINE get_samples

    SUBROUTINE test_cells()
      INTEGER :: jc_vec(3), jb_vec(3), s, jc, jb, rl
      INTEGER :: edge1_idx, edge1_blk, startblk, endblk, startidx, endidx
      REAL(wp) :: area, center_lon
      CALL get_samples(patch%nblks_c, patch%npromz_c, jc_vec, jb_vec)
      DO s = 1, 3
        jc = jc_vec(s)
        jb = jb_vec(s)
        CALL ragnarok_icon_bridge_testbed_probe_cells(pid, jc, jb, area, center_lon, edge1_idx, edge1_blk)
        IF (area /= patch%cells%area(jc,jb)) CALL finish(context,'cells%area mismatch')
        IF (center_lon /= patch%cells%center(jc,jb)%lon) CALL finish(context,'cells%center%lon mismatch')
        IF (edge1_idx /= patch%cells%edge_idx(jc,jb,1)) CALL finish(context,'cells%edge_idx mismatch')
        IF (edge1_blk /= patch%cells%edge_blk(jc,jb,1)) CALL finish(context,'cells%edge_blk mismatch')
      ENDDO
      DO rl = LBOUND(patch%cells%start_block,1), UBOUND(patch%cells%start_block,1)
        CALL ragnarok_icon_bridge_testbed_bounds_cells(pid, rl, startblk, endblk, startidx, endidx)
        IF (startblk /= patch%cells%start_block(rl)) CALL finish(context,'cells%start_block mismatch')
        IF (endblk /= patch%cells%end_block(rl)) CALL finish(context,'cells%end_block mismatch')
        IF (startidx /= patch%cells%start_index(rl)) CALL finish(context,'cells%start_index mismatch')
        IF (endidx /= patch%cells%end_index(rl)) CALL finish(context,'cells%end_index mismatch')
      ENDDO
    END SUBROUTINE test_cells

    SUBROUTINE test_edges()
      INTEGER :: je_vec(3), jb_vec(3), s, je, jb, rl
      INTEGER :: cell1_idx, cell1_blk, startblk, endblk, startidx, endidx
      REAL(wp) :: pnc1_v1, inv_dual, ecl1
      CALL get_samples(patch%nblks_e, patch%npromz_e, je_vec, jb_vec)
      DO s = 1, 3
        je = je_vec(s)
        jb = jb_vec(s)
        CALL ragnarok_icon_bridge_testbed_probe_edges(pid, je, jb, pnc1_v1, inv_dual, ecl1, cell1_idx, cell1_blk)
        IF (pnc1_v1 /= patch%edges%primal_normal_cell(je,jb,1)%v1) &
             & CALL finish(context,'edges%primal_normal_cell%v1 mismatch')
        IF (inv_dual /= patch%edges%inv_dual_edge_length(je,jb)) &
             & CALL finish(context,'edges%inv_dual_edge_length mismatch')
        IF (ecl1 /= patch%edges%edge_cell_length(je,jb,1)) CALL finish(context,'edges%edge_cell_length mismatch')
        IF (cell1_idx /= patch%edges%cell_idx(je,jb,1)) CALL finish(context,'edges%cell_idx mismatch')
        IF (cell1_blk /= patch%edges%cell_blk(je,jb,1)) CALL finish(context,'edges%cell_blk mismatch')
      ENDDO
      DO rl = LBOUND(patch%edges%start_block,1), UBOUND(patch%edges%start_block,1)
        CALL ragnarok_icon_bridge_testbed_bounds_edges(pid, rl, startblk, endblk, startidx, endidx)
        IF (startblk /= patch%edges%start_block(rl)) CALL finish(context,'edges%start_block mismatch')
        IF (endblk /= patch%edges%end_block(rl)) CALL finish(context,'edges%end_block mismatch')
        IF (startidx /= patch%edges%start_index(rl)) CALL finish(context,'edges%start_index mismatch')
        IF (endidx /= patch%edges%end_index(rl)) CALL finish(context,'edges%end_index mismatch')
      ENDDO
    END SUBROUTINE test_edges

    SUBROUTINE test_verts()
      INTEGER :: jv_vec(3), jb_vec(3), s, jv, jb, rl
      INTEGER :: cell1_idx, cell1_blk, startblk, endblk, startidx, endidx
      REAL(wp) :: vertex_lon
      CALL get_samples(patch%nblks_v, patch%npromz_v, jv_vec, jb_vec)
      DO s = 1, 3
        jv = jv_vec(s)
        jb = jb_vec(s)
        CALL ragnarok_icon_bridge_testbed_probe_verts(pid, jv, jb, vertex_lon, cell1_idx, cell1_blk)
        IF (vertex_lon /= patch%verts%vertex(jv,jb)%lon) CALL finish(context,'verts%vertex%lon mismatch')
        IF (cell1_idx /= patch%verts%cell_idx(jv,jb,1)) CALL finish(context,'verts%cell_idx mismatch')
        IF (cell1_blk /= patch%verts%cell_blk(jv,jb,1)) CALL finish(context,'verts%cell_blk mismatch')
      ENDDO
      DO rl = LBOUND(patch%verts%start_block,1), UBOUND(patch%verts%start_block,1)
        CALL ragnarok_icon_bridge_testbed_bounds_verts(pid, rl, startblk, endblk, startidx, endidx)
        IF (startblk /= patch%verts%start_block(rl)) CALL finish(context,'verts%start_block mismatch')
        IF (endblk /= patch%verts%end_block(rl)) CALL finish(context,'verts%end_block mismatch')
        IF (startidx /= patch%verts%start_index(rl)) CALL finish(context,'verts%start_index mismatch')
        IF (endidx /= patch%verts%end_index(rl)) CALL finish(context,'verts%end_index mismatch')
      ENDDO
    END SUBROUTINE test_verts

  END SUBROUTINE test_grid_probes

  ! spot checks of the C++ interpolation-state views against the original Fortran data;
  ! exact (/=) comparisons are intended: both sides must read the very same data
  SUBROUTINE test_int_state()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_int_state'
    TYPE(t_patch), POINTER :: patch
    TYPE(t_int_state), POINTER :: intp
    INTEGER :: pid
    pid = 1
    IF (UBOUND(p_patch,1) < pid .OR. LBOUND(p_patch,1) > pid) CALL finish(context,'p_patch(1) not available')
    IF (.NOT. ALLOCATED(p_int_state)) CALL finish(context,'p_int_state not allocated')
    IF (UBOUND(p_int_state,1) < pid .OR. LBOUND(p_int_state,1) > pid) &
         & CALL finish(context,'p_int_state(1) not available')
    patch => p_patch(pid)
    intp => p_int_state(pid)
    CALL test_cells()
    CALL test_edges()
    CALL test_verts()
    CALL test_extents()
    CALL message(context,'Test passed.')

  CONTAINS

    ! three sample points: first point, mid grid, last valid point
    SUBROUTINE get_samples(nblks, npromz, ji_vec, jb_vec)
      INTEGER, INTENT(in) :: nblks, npromz
      INTEGER, INTENT(out) :: ji_vec(3), jb_vec(3)
      ji_vec = [1, (nproma + 1)/2, npromz]
      jb_vec = [1, (nblks + 1)/2, nblks]
      ! keep the mid sample valid if it falls into the last block
      IF (jb_vec(2) == nblks) ji_vec(2) = MIN(ji_vec(2), npromz)
    END SUBROUTINE get_samples

    SUBROUTINE test_cells()
      INTEGER :: jc_vec(3), jb_vec(3), s, jc, jb
      INTEGER :: rbf1_idx, rbf1_blk
      REAL(wp) :: e_bln1, geofac1, coeff22
      CALL get_samples(patch%nblks_c, patch%npromz_c, jc_vec, jb_vec)
      DO s = 1, 3
        jc = jc_vec(s)
        jb = jb_vec(s)
        CALL ragnarok_icon_bridge_testbed_probe_int_state_cells(pid, jc, jb, rbf1_idx, rbf1_blk, &
             &                                                  e_bln1, geofac1, coeff22)
        IF (rbf1_idx /= intp%rbf_vec_idx_c(1,jc,jb)) CALL finish(context,'rbf_vec_idx_c mismatch')
        IF (rbf1_blk /= intp%rbf_vec_blk_c(1,jc,jb)) CALL finish(context,'rbf_vec_blk_c mismatch')
        IF (e_bln1 /= intp%e_bln_c_s(jc,1,jb)) CALL finish(context,'e_bln_c_s mismatch')
        IF (geofac1 /= intp%geofac_div(jc,1,jb)) CALL finish(context,'geofac_div mismatch')
        IF (coeff22 /= intp%rbf_vec_coeff_c(2,2,jc,jb)) CALL finish(context,'rbf_vec_coeff_c mismatch')
      ENDDO
    END SUBROUTINE test_cells

    SUBROUTINE test_edges()
      INTEGER :: je_vec(3), jb_vec(3), s, je, jb
      INTEGER :: rbf1_idx, rbf1_blk
      REAL(wp) :: c_lin1, coeff1
      CALL get_samples(patch%nblks_e, patch%npromz_e, je_vec, jb_vec)
      DO s = 1, 3
        je = je_vec(s)
        jb = jb_vec(s)
        CALL ragnarok_icon_bridge_testbed_probe_int_state_edges(pid, je, jb, rbf1_idx, rbf1_blk, c_lin1, coeff1)
        IF (rbf1_idx /= intp%rbf_vec_idx_e(1,je,jb)) CALL finish(context,'rbf_vec_idx_e mismatch')
        IF (rbf1_blk /= intp%rbf_vec_blk_e(1,je,jb)) CALL finish(context,'rbf_vec_blk_e mismatch')
        IF (c_lin1 /= intp%c_lin_e(je,1,jb)) CALL finish(context,'c_lin_e mismatch')
        IF (coeff1 /= intp%rbf_vec_coeff_e(1,je,jb)) CALL finish(context,'rbf_vec_coeff_e mismatch')
      ENDDO
    END SUBROUTINE test_edges

    SUBROUTINE test_verts()
      INTEGER :: jv_vec(3), jb_vec(3), s, jv, jb
      INTEGER :: rbf1_idx, rbf1_blk
      REAL(wp) :: aw_verts1, coeff22
      CALL get_samples(patch%nblks_v, patch%npromz_v, jv_vec, jb_vec)
      DO s = 1, 3
        jv = jv_vec(s)
        jb = jb_vec(s)
        CALL ragnarok_icon_bridge_testbed_probe_int_state_verts(pid, jv, jb, rbf1_idx, rbf1_blk, aw_verts1, coeff22)
        IF (rbf1_idx /= intp%rbf_vec_idx_v(1,jv,jb)) CALL finish(context,'rbf_vec_idx_v mismatch')
        IF (rbf1_blk /= intp%rbf_vec_blk_v(1,jv,jb)) CALL finish(context,'rbf_vec_blk_v mismatch')
        IF (aw_verts1 /= intp%cells_aw_verts(jv,1,jb)) CALL finish(context,'cells_aw_verts mismatch')
        IF (coeff22 /= intp%rbf_vec_coeff_v(2,2,jv,jb)) CALL finish(context,'rbf_vec_coeff_v mismatch')
      ENDDO
    END SUBROUTINE test_verts

    ! the C++ view extents must be the reversed Fortran shape (rank-4 is the risky case)
    SUBROUTINE test_extents()
      INTEGER :: coeff_c_ext(4), coeff_v_ext(4), d
      CALL ragnarok_icon_bridge_testbed_probe_int_state_extents(pid, coeff_c_ext, coeff_v_ext)
      DO d = 1, 4
        IF (coeff_c_ext(d) /= SIZE(intp%rbf_vec_coeff_c, 5-d)) &
             & CALL finish(context,'rbf_vec_coeff_c extent mismatch')
        IF (coeff_v_ext(d) /= SIZE(intp%rbf_vec_coeff_v, 5-d)) &
             & CALL finish(context,'rbf_vec_coeff_v extent mismatch')
      ENDDO
    END SUBROUTINE test_extents

  END SUBROUTINE test_int_state

  ! agreement of p_nh_state(1)%metrics with its bridge representation; since the
  ! C++ side reads the same memory, this checks the field mapping, not the values
  SUBROUTINE test_nh_metrics()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_nh_metrics'
    TYPE(t_patch), POINTER :: patch
    TYPE(t_nh_metrics), POINTER :: metrics
    INTEGER :: pid
    pid = 1
    IF (UBOUND(p_patch,1) < pid .OR. LBOUND(p_patch,1) > pid) CALL finish(context,'p_patch(1) not available')
    IF (.NOT. ALLOCATED(p_nh_state)) CALL finish(context,'p_nh_state not allocated')
    IF (UBOUND(p_nh_state,1) < pid .OR. LBOUND(p_nh_state,1) > pid) &
         & CALL finish(context,'p_nh_state(1) not available')
    patch => p_patch(pid)
    metrics => p_nh_state(pid)%metrics
    CALL test_cells()
    CALL test_edges()
    CALL test_les_extents()
    CALL message(context,'Test passed.')

  CONTAINS

    ! three sample points: first point, mid grid, last valid point
    SUBROUTINE get_samples(nblks, npromz, ji_vec, jb_vec)
      INTEGER, INTENT(in) :: nblks, npromz
      INTEGER, INTENT(out) :: ji_vec(3), jb_vec(3)
      ji_vec = [1, (nproma + 1)/2, npromz]
      jb_vec = [1, (nblks + 1)/2, nblks]
      ! keep the mid sample valid if it falls into the last block
      IF (jb_vec(2) == nblks) ji_vec(2) = MIN(ji_vec(2), npromz)
    END SUBROUTINE get_samples

    SUBROUTINE test_cells()
      INTEGER :: jc_vec(3), jb_vec(3), s, jc, jb
      REAL(wp) :: wgtfac2, wgtfacq1_3
      CALL get_samples(patch%nblks_c, patch%npromz_c, jc_vec, jb_vec)
      DO s = 1, 3
        jc = jc_vec(s)
        jb = jb_vec(s)
        CALL ragnarok_icon_bridge_testbed_probe_nh_metrics_cells(pid, jc, jb, wgtfac2, wgtfacq1_3)
        IF (wgtfac2 /= metrics%wgtfac_c(jc,2,jb)) CALL finish(context,'wgtfac_c mismatch')
        IF (wgtfacq1_3 /= metrics%wgtfacq1_c(jc,3,jb)) CALL finish(context,'wgtfacq1_c mismatch')
      ENDDO
    END SUBROUTINE test_cells

    SUBROUTINE test_edges()
      INTEGER :: je_vec(3), jb_vec(3), s, je, jb
      REAL(wp) :: wgtfac2, wgtfacq3, wgtfacq1_1
      CALL get_samples(patch%nblks_e, patch%npromz_e, je_vec, jb_vec)
      DO s = 1, 3
        je = je_vec(s)
        jb = jb_vec(s)
        CALL ragnarok_icon_bridge_testbed_probe_nh_metrics_edges(pid, je, jb, wgtfac2, wgtfacq3, wgtfacq1_1)
        IF (wgtfac2 /= metrics%wgtfac_e(je,2,jb)) CALL finish(context,'wgtfac_e mismatch')
        IF (wgtfacq3 /= metrics%wgtfacq_e(je,3,jb)) CALL finish(context,'wgtfacq_e mismatch')
        IF (wgtfacq1_1 /= metrics%wgtfacq1_e(je,1,jb)) CALL finish(context,'wgtfacq1_e mismatch')
      ENDDO
    END SUBROUTINE test_edges

    ! the LES-only pointer fields must arrive as zero-extent views when disassociated
    ! (the testbed case, turb /= Smagorinsky) and with the reversed Fortran shape otherwise
    SUBROUTINE test_les_extents()
      INTEGER :: half_ext(3), half_e_ext(3), half_v_ext(3), full_e_ext(3)
      CALL ragnarok_icon_bridge_testbed_probe_nh_metrics_les_extents(pid, half_ext, half_e_ext, &
           &                                                         half_v_ext, full_e_ext)
      CALL check_les_field(metrics%inv_ddqz_z_half, half_ext, 'inv_ddqz_z_half')
      CALL check_les_field(metrics%inv_ddqz_z_half_e, half_e_ext, 'inv_ddqz_z_half_e')
      CALL check_les_field(metrics%inv_ddqz_z_half_v, half_v_ext, 'inv_ddqz_z_half_v')
      CALL check_les_field(metrics%inv_ddqz_z_full_e, full_e_ext, 'inv_ddqz_z_full_e')
    END SUBROUTINE test_les_extents

    SUBROUTINE check_les_field(arr, ext, name)
      REAL(wp), POINTER, INTENT(in) :: arr(:,:,:)
      INTEGER, INTENT(in) :: ext(3)
      CHARACTER(len=*), INTENT(in) :: name
      INTEGER :: d
      IF (ASSOCIATED(arr)) THEN
        DO d = 1, 3
          IF (ext(d) /= SIZE(arr, 4-d)) CALL finish(context, name//' extent mismatch')
        ENDDO
      ELSE
        IF (ANY(ext /= 0)) CALL finish(context, name//' expected zero extents')
      END IF
    END SUBROUTINE check_les_field

  END SUBROUTINE test_nh_metrics

  ! the testbed runs with iforcing /= iaes, so construct_atmo_model never calls
  ! init_aes_vdf_config and aes_vdf_config is all ours here:
  ! start from defaults, then give every field a unique value so that any layout
  ! disagreement or field mix-up in the transfer breaks the comparison in
  ! test_aes_vdf_config; f_theta0, c_e and rturb_prandtl are derived by
  ! vdiff_config_update, which we apply like the model does (eval_aes_vdf_config);
  ! must run before the bridge snapshots the config
  SUBROUTINE prepare_test_aes_vdf_config()
    INTEGER, PARAMETER :: jg = 1
    ! pointer instead of ASSOCIATE: Cray ftn mistypes the associate name here
    TYPE(t_vdiff_config), POINTER :: c

    CALL vdiff_config_init(aes_vdf_config(:))
    c => aes_vdf_config(jg)
    c%lsfc_mom_flux = .TRUE.
    c%lsfc_heat_flux = .FALSE.
    c%pr0 = 101._wp
    c%f_tau0 = 102._wp
    c%f_tau_limit_fraction = 104._wp
    c%f_theta_limit_fraction = 105._wp
    c%f_tau_decay = 106._wp
    c%f_theta_decay = 107._wp
    c%ek_ep_ratio_stable = 108._wp
    c%ek_ep_ratio_unstable = 109._wp
    c%c_f = 110._wp
    c%c_n = 111._wp
    c%wmc = 113._wp
    c%fsl = 114._wp
    c%fbl = 115._wp
    c%lmix_max = 116._wp
    c%z0m_min = 117._wp
    c%z0m_ice = 118._wp
    c%z0m_oce = 119._wp
    c%turb = 201
    ! use_tmx must stay at its default: construct_atmo_nonhydrostatic reads it and
    ! would run init_tmx, which needs the AES prm_field state the testbed never builds
    c%use_tmx = .FALSE.
    c%solver_type = 202
    c%energy_type = 203
    c%dissipation_factor = 120._wp
    c%use_louis = .FALSE.
    c%use_louis_land = .TRUE.
    c%use_louis_ice = .FALSE.
    c%louis_constant_b = 121._wp
    c%use_km_const = .TRUE.
    c%km_const = 122._wp
    c%use_scale_turb_energy_flux = .FALSE.
    c%scale_turb_energy_flux = 123._wp
    c%smag_constant = 124._wp
    c%turb_prandtl = 125._wp
    c%km_min = 127._wp
    c%max_turb_scale = 128._wp
    c%min_sfc_wind = 129._wp
    c%wind_g = 130._wp
    c%lcuda_graph_vdf = .TRUE.
    CALL vdiff_config_update(aes_vdf_config(jg))
    aes_vdf_config_is_init = .TRUE. ! bypasses process_aes_vdf_nml, so set explicitly
  END SUBROUTINE prepare_test_aes_vdf_config

  ! compare the bridge snapshot against the values set in prepare_test_aes_vdf_config
  SUBROUTINE test_aes_vdf_config()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_aes_vdf_config'
    INTEGER, PARAMETER :: jg = 1
    TYPE(t_f2c_turb_vdiff_config) :: cfg
    TYPE(t_vdiff_config), POINTER :: c

    IF (UBOUND(p_patch,1) < jg .OR. LBOUND(p_patch,1) > jg) &
         & CALL finish(context,'p_patch(1) not available')

    CALL ragnarok_icon_bridge_testbed_get_aes_vdf_config(jg, cfg)

    c => aes_vdf_config(jg)
    ! if anything reset aes_vdf_config after prepare_test_aes_vdf_config, the
    ! comparisons below would silently degrade to defaults vs defaults
    CALL check(context, 'sentinel: prepared test values intact', c%pr0 == 101._wp)
    CALL check(context, 'lsfc_mom_flux', LOGICAL(cfg%lsfc_mom_flux) .EQV. c%lsfc_mom_flux)
    CALL check(context, 'lsfc_heat_flux', LOGICAL(cfg%lsfc_heat_flux) .EQV. c%lsfc_heat_flux)
    CALL check(context, 'pr0', cfg%pr0 == c%pr0)
    CALL check(context, 'f_tau0', cfg%f_tau0 == c%f_tau0)
    CALL check(context, 'f_theta0', cfg%f_theta0 == c%f_theta0)
    CALL check(context, 'f_tau_limit_fraction', cfg%f_tau_limit_fraction == c%f_tau_limit_fraction)
    CALL check(context, 'f_theta_limit_fraction', cfg%f_theta_limit_fraction == c%f_theta_limit_fraction)
    CALL check(context, 'f_tau_decay', cfg%f_tau_decay == c%f_tau_decay)
    CALL check(context, 'f_theta_decay', cfg%f_theta_decay == c%f_theta_decay)
    CALL check(context, 'ek_ep_ratio_stable', cfg%ek_ep_ratio_stable == c%ek_ep_ratio_stable)
    CALL check(context, 'ek_ep_ratio_unstable', cfg%ek_ep_ratio_unstable == c%ek_ep_ratio_unstable)
    CALL check(context, 'c_f', cfg%c_f == c%c_f)
    CALL check(context, 'c_n', cfg%c_n == c%c_n)
    CALL check(context, 'c_e', cfg%c_e == c%c_e)
    CALL check(context, 'wmc', cfg%wmc == c%wmc)
    CALL check(context, 'fsl', cfg%fsl == c%fsl)
    CALL check(context, 'fbl', cfg%fbl == c%fbl)
    CALL check(context, 'lmix_max', cfg%lmix_max == c%lmix_max)
    CALL check(context, 'z0m_min', cfg%z0m_min == c%z0m_min)
    CALL check(context, 'z0m_ice', cfg%z0m_ice == c%z0m_ice)
    CALL check(context, 'z0m_oce', cfg%z0m_oce == c%z0m_oce)
    CALL check(context, 'turb', cfg%turb == c%turb)
    CALL check(context, 'use_tmx', LOGICAL(cfg%use_tmx) .EQV. c%use_tmx)
    CALL check(context, 'solver_type', cfg%solver_type == c%solver_type)
    CALL check(context, 'energy_type', cfg%energy_type == c%energy_type)
    CALL check(context, 'dissipation_factor', cfg%dissipation_factor == c%dissipation_factor)
    CALL check(context, 'use_louis', LOGICAL(cfg%use_louis) .EQV. c%use_louis)
    CALL check(context, 'use_louis_land', LOGICAL(cfg%use_louis_land) .EQV. c%use_louis_land)
    CALL check(context, 'use_louis_ice', LOGICAL(cfg%use_louis_ice) .EQV. c%use_louis_ice)
    CALL check(context, 'louis_constant_b', cfg%louis_constant_b == c%louis_constant_b)
    CALL check(context, 'use_km_const', LOGICAL(cfg%use_km_const) .EQV. c%use_km_const)
    CALL check(context, 'km_const', cfg%km_const == c%km_const)
    CALL check(context, 'use_scale_turb_energy_flux', LOGICAL(cfg%use_scale_turb_energy_flux) .EQV. c%use_scale_turb_energy_flux)
    CALL check(context, 'scale_turb_energy_flux', cfg%scale_turb_energy_flux == c%scale_turb_energy_flux)
    CALL check(context, 'smag_constant', cfg%smag_constant == c%smag_constant)
    CALL check(context, 'turb_prandtl', cfg%turb_prandtl == c%turb_prandtl)
    CALL check(context, 'rturb_prandtl', cfg%rturb_prandtl == c%rturb_prandtl)
    CALL check(context, 'km_min', cfg%km_min == c%km_min)
    CALL check(context, 'max_turb_scale', cfg%max_turb_scale == c%max_turb_scale)
    CALL check(context, 'min_sfc_wind', cfg%min_sfc_wind == c%min_sfc_wind)
    CALL check(context, 'wind_g', cfg%wind_g == c%wind_g)
    CALL check(context, 'lcuda_graph_vdf', LOGICAL(cfg%lcuda_graph_vdf) .EQV. c%lcuda_graph_vdf)
    CALL message(context,'Test passed.')
  END SUBROUTINE test_aes_vdf_config

  ! a ragnarok timer constructed before the backend switch measures through
  ! the ICON timers afterwards; with timers off it stays silent
  SUBROUTINE test_timer_backend()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_timer_backend'
    REAL(c_double), PARAMETER :: sleep_seconds = 0.02_c_double
    REAL(c_double) :: value
    CALL ragnarok_icon_bridge_testbed_timer(sleep_seconds, value)
    IF (ltimer) THEN
      ! timer_val subtracts a tiny overhead estimate, hence the margin
      IF (value < 0.9_c_double * sleep_seconds) &
           & CALL finish(context,'Test failed: measured value below the slept time')
      CALL message(context,'Test passed. Measured through the ICON timers.')
    ELSE
      IF (value /= 0._c_double) CALL finish(context,'Test failed: inactive timer recorded a value')
      CALL message(context,'Test passed. Timers off, nothing recorded.')
    END IF
  END SUBROUTINE test_timer_backend

  ! the threads of a Kokkos host kernel are the OpenMP team the ICON timers
  ! keep their thread-private counts for: every kernel thread's measurements
  ! are found again from a Fortran parallel region, none are lost
  SUBROUTINE test_timer_team()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_timer_team'
    INTEGER(c_int) :: id, nthreads, ncalls
    INTEGER :: nrecorded, ntotal, n
    CALL ragnarok_icon_bridge_testbed_timer_team(id, nthreads, ncalls)
    nrecorded = 0
    ntotal = 0
!$OMP PARALLEL PRIVATE(n) REDUCTION(+:nrecorded, ntotal)
    n = timer_count(id)
    IF (n > 0) nrecorded = nrecorded + 1
    ntotal = ntotal + n
!$OMP END PARALLEL
    IF (ltimer) THEN
      IF (nrecorded /= nthreads) CALL finish(context,'Test failed: not every kernel thread is a team thread')
      IF (ntotal /= ncalls) CALL finish(context,'Test failed: measurements lost outside the team')
      CALL message(context,'Test passed. Kernel threads = ICON timer team.')
    ELSE
      IF (ntotal /= 0) CALL finish(context,'Test failed: inactive timer recorded measurements')
      CALL message(context,'Test passed. Timers off, nothing recorded.')
    END IF
  END SUBROUTINE test_timer_team

  ! the testbed runs with iforcing /= iaes, so neither the namelist defaults nor
  ! eval_aes_phy_config touch aes_phy_config and cloud_mig_config here: stamp a
  ! unique value per mirrored field before the bridge snapshots the configs
  SUBROUTINE prepare_test_mig_configs()
    INTEGER, PARAMETER :: jg = 1

    ! the values must stay pairwise distinct after the producer's -1 shift of jks_cloudy
    aes_phy_config(jg)%fc_mig = 401
    aes_phy_config(jg)%jks_cloudy = 442
    cloud_mig_config(jg)%cia = 501._wp
  END SUBROUTINE prepare_test_mig_configs

  ! compare the bridge snapshot against prepare_test_mig_configs, then re-stamp
  ! and re-fetch: the snapshot must not follow later changes
  SUBROUTINE test_aes_phy_config()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_aes_phy_config'
    INTEGER, PARAMETER :: jg = 1
    TYPE(t_f2c_aes_phy_config) :: cfg

    CALL check(context, 'sentinel: prepared test values intact', &
         &     aes_phy_config(jg)%fc_mig == 401 .AND. aes_phy_config(jg)%jks_cloudy == 442)
    CALL ragnarok_icon_bridge_testbed_get_aes_phy_config(jg, cfg)
    CALL check(context, 'fc_mig', cfg%fc_mig == 401)
    ! the producer shifts jks_cloudy to the 0-based level convention
    CALL check(context, 'jks_cloudy', cfg%jks_cloudy == 442 - 1)

    aes_phy_config(jg)%fc_mig = 411
    aes_phy_config(jg)%jks_cloudy = 452
    CALL ragnarok_icon_bridge_testbed_get_aes_phy_config(jg, cfg)
    CALL check(context, 'fc_mig snapshot', cfg%fc_mig == 401)
    CALL check(context, 'jks_cloudy snapshot', cfg%jks_cloudy == 442 - 1)
    CALL message(context,'Test passed.')
  END SUBROUTINE test_aes_phy_config

  SUBROUTINE test_cloud_mig_config()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_cloud_mig_config'
    INTEGER, PARAMETER :: jg = 1
    TYPE(t_f2c_cloud_mig_config) :: cfg

    CALL check(context, 'sentinel: prepared test values intact', cloud_mig_config(jg)%cia == 501._wp)
    CALL ragnarok_icon_bridge_testbed_get_cloud_mig_config(jg, cfg)
    CALL check(context, 'cia', cfg%cia == 501._wp)

    cloud_mig_config(jg)%cia = 502._wp
    CALL ragnarok_icon_bridge_testbed_get_cloud_mig_config(jg, cfg)
    CALL check(context, 'cia snapshot', cfg%cia == 501._wp)
    CALL message(context,'Test passed.')
  END SUBROUTINE test_cloud_mig_config

  ! a permutation of the six water species, as transport_nml/tracer_names
  ! permits, with rain left unset (0) to exercise the absent-id mapping;
  ! ntracer is not touched, the nonhydrostatic state is allocated by it.
  ! Under the testbed's forcing nothing indexes with these ids afterwards.
  SUBROUTINE prepare_test_tracer_config()
    iqv = 3
    iqc = 1
    iqi = 2
    iqr = 0
    iqs = 5
    iqg = 4
    iqnc = 7
    iqni = 6
    iqt = 8
    ico2 = 9
  END SUBROUTINE prepare_test_tracer_config

  ! compare the bridge snapshot against prepare_test_tracer_config (0-based,
  ! unset id -> -1), then re-stamp and re-fetch: the snapshot must not follow
  SUBROUTINE test_tracer_config()
    CHARACTER(len=*), PARAMETER :: context = module_name //'::test_tracer_config'
    TYPE(t_f2c_tracer_config) :: cfg

    CALL check(context, 'sentinel: prepared test values intact', iqv == 3 .AND. iqr == 0)
    CALL ragnarok_icon_bridge_testbed_get_tracer_config(cfg)
    CALL check(context, 'ntracer', cfg%ntracer == ntracer)
    CALL check(context, 'iqv', cfg%iqv == 3 - 1)
    CALL check(context, 'iqc', cfg%iqc == 1 - 1)
    CALL check(context, 'iqi', cfg%iqi == 2 - 1)
    CALL check(context, 'iqr unset -> -1', cfg%iqr == -1)
    CALL check(context, 'iqs', cfg%iqs == 5 - 1)
    CALL check(context, 'iqg', cfg%iqg == 4 - 1)
    CALL check(context, 'iqnc', cfg%iqnc == 7 - 1)
    CALL check(context, 'iqni', cfg%iqni == 6 - 1)
    CALL check(context, 'iqt', cfg%iqt == 8 - 1)
    CALL check(context, 'ico2', cfg%ico2 == 9 - 1)

    iqv = 13
    CALL ragnarok_icon_bridge_testbed_get_tracer_config(cfg)
    CALL check(context, 'iqv snapshot', cfg%iqv == 3 - 1)
    CALL message(context,'Test passed.')
  END SUBROUTINE test_tracer_config

  ! shared assertion of the config round-trip tests
  SUBROUTINE check(context, label, cond)
    CHARACTER(len=*), INTENT(in) :: context, label
    LOGICAL, INTENT(in) :: cond
    IF (.NOT. cond) CALL finish(context,'Test failed: '//label)
  END SUBROUTINE check

END MODULE mo_test_ragnarok
