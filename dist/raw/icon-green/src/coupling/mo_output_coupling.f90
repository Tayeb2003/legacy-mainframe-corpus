! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!----------------------------
#include "omp_definitions.inc"
!----------------------------

MODULE mo_output_coupling

  USE mo_kind                ,ONLY: wp, dp
  USE mo_model_domain        ,ONLY: t_patch
  USE mo_var                 ,ONLY: t_var_ptr, level_type_ml, level_type_pl, &
       &                            level_type_hl, level_type_il
  USE mo_var_groups          ,ONLY: MAX_GROUPS, var_groups_dyn
  USE mo_var_list_register,   ONLY: t_vl_register_iter
  USE mo_var_metadata,        ONLY: get_var_timelevel, get_var_name
  USE mo_run_config          ,ONLY: nlev, msg_level
  USE mo_run_config          ,ONLY: ltimer
  USE mo_timer               ,ONLY: timer_start, timer_stop, &
       &                            timer_coupling_output_put, timer_coupling_output_1stput, &
       &                            timer_coupling_output, timer_coupling_output_buf_prep
  USE mo_util_string         ,ONLY: int2string
  USE mo_exception           ,ONLY: message, finish
  USE mo_parallel_config     ,ONLY: nproma
  USE mo_zaxis_type          ,ONLY: zaxisTypeList
  USE mo_fortran_tools       ,ONLY: set_acc_host_or_device
  USE mo_impl_constants      ,ONLY: REAL_WP_T, TLEV_NNOW, TLEV_NNEW, &
       &                            TLEV_NNOW_RCF, TLEV_NNEW_RCF
  USE mo_dynamics_config,     ONLY: nnow, nnow_rcf, nnew, nnew_rcf
  USE mo_cdi_constants,       ONLY: GRID_UNSTRUCTURED_CELL, GRID_UNSTRUCTURED_VERT
  USE mo_coupling_config,     ONLY: is_coupled_to_output
  USE mo_coupling_utils,      ONLY: cpl_def_field, cpl_def_field_metadata, &
       &                            cpl_enable_frac_mask, cpl_put_field_ptr, &
       &                            cpl_get_field_action, cpl_update_field, &
       &                            cpl_get_field_collection_size, &
       &                            cpl_get_field_comp_name, cpl_get_field_grid_name, &
       &                            cpl_get_field_is_source, cpl_get_field_is_target, &
       &                            t_cpl_dble_ptr

  USE, INTRINSIC :: ieee_arithmetic

#ifdef _OPENACC
  USE openacc
#endif

  IMPLICIT NONE

  CHARACTER(len=*), PARAMETER :: str_module = 'mo_output_coupling' ! Output of module for debug
  CHARACTER(len=2), PARAMETER :: newline = ACHAR(13) // ACHAR(10)

  TYPE, PRIVATE :: t_exposed_var
     INTEGER :: field_id
     TYPE(t_var_ptr) :: var(1:3)
     INTEGER :: tlev_source, var_size
     INTEGER :: hgrid, vgrid
     TYPE(t_exposed_var), POINTER :: next => NULL()
  END TYPE t_exposed_var

  PUBLIC :: construct_output_coupling
  PUBLIC :: construct_output_coupling_finalize
  PUBLIC :: output_coupling
  PUBLIC :: destruct_output_coupling

  TYPE(t_exposed_var), POINTER :: exposed_vars_head => NULL()
  INTEGER :: max_collection_size = 0, max_hor_size = 0, ncells = 0, nverts = 0
  INTEGER :: valid_mask_sfc_field_id, valid_mask_field_id, valid_mask_half_field_id

  ! buffers for the coupler
  REAL(dp), ALLOCATABLE, TARGET :: buffer(:,:)
  REAL(dp), ALLOCATABLE, TARGET :: frac_mask_buf(:,:)
  REAL(dp), ALLOCATABLE, TARGET :: frac_mask_verts_buf(:,:)


  INTEGER :: nblks_c, nblks_v, npromz_c, npromz_v
  INTEGER, POINTER :: vert2cell_idx(:,:,:)
  INTEGER, POINTER :: vert2cell_blk(:,:,:)
  INTEGER, POINTER :: num_neighbor_cells(:,:)

CONTAINS

  !>
  !! SUBROUTINE construct_output_coupling -- the initialisation for
  !! the coupling of atmosphere and output components This routine
  !! iterates over all variables in all variablelists and defines proper
  !! variables as a fields in the coupler.

  SUBROUTINE construct_output_coupling ( &
    p_patch, comp_id, cell_point_id, vertex_point_id, timestepstring, use_frac_mask)

    TYPE(t_patch), TARGET, INTENT(IN) :: p_patch(:)
    INTEGER, INTENT(IN) :: comp_id
    INTEGER, INTENT(IN) :: cell_point_id, vertex_point_id
    CHARACTER(LEN=*), INTENT(IN) :: timestepstring
    LOGICAL, INTENT(IN) :: use_frac_mask

    TYPE(t_vl_register_iter), ALLOCATABLE :: vl_iter
    TYPE(t_exposed_var), POINTER :: exposed_var
    CHARACTER(len=:), ALLOCATABLE :: var_name, metadata, comp_name, grid_name
    CHARACTER(len=4) :: var_name_prefix
    CHARACTER(len=5) :: grib2_discipline, grib2_category, grib2_number, grib2_bits, grib2_gridtype, grib2_subgridtype
    CHARACTER(len=11) :: grib2_int_val ! 10 digits to cover 2**31-1 + sign
    CHARACTER(len=28) :: grib2_dbl_val
    INTEGER :: iv, tl, collection_size, key_notl, count, var_size, grpi, nblks, pos(3)
    INTEGER :: point_id, var_ref_pos, grib_i

    TYPE t_tmp_timelevel_var
       INTEGER :: key_notl
       TYPE(t_exposed_var), POINTER :: exposed_var
       TYPE(t_tmp_timelevel_var), POINTER :: next => NULL()
    END type t_tmp_timelevel_var

    TYPE(t_tmp_timelevel_var), POINTER :: tmp_timelevel_var_head => NULL(), tmp_timelevel_var => NULL()

    max_hor_size = nproma*MAX(p_patch(1)%nblks_c, p_patch(1)%nblks_v)
    ncells = p_patch(1)%n_patch_cells
    nverts = p_patch(1)%n_patch_verts
    vert2cell_idx => p_patch(1)%verts%cell_idx
    vert2cell_blk => p_patch(1)%verts%cell_blk
    num_neighbor_cells => p_patch(1)%verts%num_edges
    nblks_c = p_patch(1)%nblks_c
    nblks_v = p_patch(1)%nblks_v
    npromz_c = p_patch(1)%npromz_c
    npromz_v = p_patch(1)%npromz_v

    count = 0
    ALLOCATE(vl_iter)
    VARLIST_LOOP: DO WHILE(vl_iter%next())
       IF (vl_iter%cur%p%patch_id .NE. 1) CYCLE ! support ICON horizontal grid only
       SELECT CASE(vl_iter%cur%p%vlevel_type)
       CASE (level_type_ml)
         var_name_prefix = ""
       CASE (level_type_pl)
         var_name_prefix = "pl::"
       CASE (level_type_hl)
         var_name_prefix = "hl::"
       CASE (level_type_il)
         var_name_prefix = "il::"
       CASE DEFAULT
         IF (msg_level >= 15) &
              CALL message(str_module, "Omitted vlist due to unknown vlevel type: " // TRIM(vl_iter%cur%p%vlname))
         CYCLE
       END SELECT
       DO iv = 1, vl_iter%cur%p%nvars

          ASSOCIATE( elem => vl_iter%cur%p%vl(iv)%p )

            IF (.NOT. elem%info%loutput) THEN
               IF (msg_level >= 15) &
                  CALL message(str_module, "Omitted due to missing output flag: " // TRIM(elem%info%name))
               CYCLE
            END IF

            ! donot expose container variables
            IF (elem%info%lcontainer) THEN
               IF (msg_level >= 15) &
                  CALL message(str_module, "Omitted due to lcontainer: " // TRIM(elem%info%name))
               CYCLE
            END IF

            IF(elem%info%data_type /= REAL_WP_T) THEN
              IF (msg_level >= 15) &
                   CALL message(str_module, "Omitted due to datatype: " // TRIM(elem%info%name))
              CYCLE
            END IF

            ! expose only vars on the icon grid (cells or vertices)
            IF (vl_iter%cur%p%hgrid(iv) .EQ. GRID_UNSTRUCTURED_CELL) THEN
               point_id = cell_point_id
               var_size = p_patch(1)%n_patch_cells
               nblks = p_patch(1)%nblks_c
            ELSEIF (vl_iter%cur%p%hgrid(iv) .EQ. GRID_UNSTRUCTURED_VERT) THEN
               point_id = vertex_point_id
               var_size = p_patch(1)%n_patch_verts
               nblks = p_patch(1)%nblks_v
            ELSE
               IF (msg_level >= 15) &
                  CALL message(str_module, "Omitted due to invalid grid: " // TRIM(elem%info%name))
               CYCLE
            END IF

            var_ref_pos = MERGE(elem%info%var_ref_pos, 4, elem%info%lcontained)
            IF (zaxisTypeList%is_2d(elem%info%vgrid)) THEN
               pos = (/ 1, -99, 2 /)
            ELSE
               pos = (/ 1, 2, 3 /)
            END IF
            pos = MERGE(pos, pos+1, pos <= var_ref_pos)

            ! ensure correct dimension
            IF (elem%info%used_dimensions(pos(1)) .NE. nproma .OR. &
               elem%info%used_dimensions(pos(3)) .LT. nblks)  THEN !the blk dimension could be larger than nblks
               IF (msg_level >= 15) &
                    CALL message(str_module, &
                    & "Omitted due to invalid dimensions: " // TRIM(elem%info%name) // ", " // &
                    & "nproma: " // int2string(elem%info%used_dimensions(pos(1))) // ", " // &
                    & "nblks: " // int2string(elem%info%used_dimensions(pos(3))))
               CYCLE
            END IF

            IF (zaxisTypeList%is_2d(elem%info%vgrid)) THEN
               collection_size = 1
            ELSE
               collection_size = elem%info%used_dimensions(pos(2))
            END IF

            tl = get_var_timelevel(elem%info%name)
            IF (tl > 3) THEN
              CALL message(str_module, &
                    & "Omitted due to invalid timelevel: " // TRIM(elem%info%name))
               CYCLE
            END IF
            key_notl = vl_iter%cur%p%key_notl(iv)
            var_name = TRIM(var_name_prefix) // TRIM(get_var_name(elem%info))
            exposed_var => NULL()
            IF(tl /= -1) THEN
               ! check if we already have a timelevel val registered
               tmp_timelevel_var => tmp_timelevel_var_head
               TL_VAR_LOOP: DO WHILE(ASSOCIATED(tmp_timelevel_var))
                  IF (tmp_timelevel_var%key_notl == key_notl .AND. elem%info%vgrid == tmp_timelevel_var%exposed_var%vgrid) THEN
                     exposed_var => tmp_timelevel_var%exposed_var
                     IF (msg_level >= 15) &
                          CALL message(str_module, &
                          & "Found already exposed timestep variable for: " // TRIM(elem%info%name))
                     EXIT TL_VAR_LOOP
                  ENDIF
                  tmp_timelevel_var => tmp_timelevel_var%next
               END DO TL_VAR_LOOP
            END IF
            IF (.NOT. ASSOCIATED(exposed_var)) THEN
               ALLOCATE(exposed_var)
               exposed_var%var_size = var_size
               exposed_var%hgrid = vl_iter%cur%p%hgrid(iv)
               exposed_var%vgrid = elem%info%vgrid
               IF(tl /= -1) THEN
                  exposed_var%var(tl) = vl_iter%cur%p%vl(iv)
                  exposed_var%tlev_source = elem%info%tlev_source
               ELSE
                  exposed_var%var(1) = vl_iter%cur%p%vl(iv)
                  exposed_var%tlev_source = -1
               ENDIF
               IF (msg_level >= 15) &
                    CALL message(str_module, "Register field " // var_name )
               CALL cpl_def_field(              &
                    & comp_id,                  &
                    & point_id,                 &
                    & timestepstring,           &
                    & var_name,                 &
                    & collection_size,          &
                    & exposed_var%field_id )
               count = count + 1
               max_collection_size = MAX(max_collection_size, collection_size)

               IF ( use_frac_mask ) THEN
                 CALL cpl_enable_frac_mask( &
                      exposed_var%field_id, ieee_value(1.0_wp, ieee_quiet_nan))
               ENDIF

               ! add element to list
               exposed_var%next => exposed_vars_head
               exposed_vars_head => exposed_var
               ! if it has a nontrival timelevel we add it into the temporary list
               IF (tl /= -1) THEN
                  ALLOCATE(tmp_timelevel_var)
                  tmp_timelevel_var%key_notl = key_notl
                  tmp_timelevel_var%exposed_var => exposed_var
                  tmp_timelevel_var%next => tmp_timelevel_var_head
                  tmp_timelevel_var_head => tmp_timelevel_var
                END IF

                WRITE(grib2_discipline, '(I0)') elem%info%grib2%discipline
                WRITE(grib2_category, '(I0)') elem%info%grib2%category
                WRITE(grib2_number, '(I0)') elem%info%grib2%number
                WRITE(grib2_bits, '(I0)') elem%info%grib2%bits
                WRITE(grib2_gridtype, '(I0)') elem%info%grib2%gridtype
                WRITE(grib2_subgridtype, '(I0)') elem%info%grib2%subgridtype

                ! add some metadata in JSON format
                metadata = "{" // newline &
                     // '  "cf": {' // newline &
                     // '    "standard_name": "' // TRIM(elem%info%cf%standard_name) // '",' // newline &
                     // '    "units": "' // TRIM(elem%info%cf%units) // '",' // newline &
                     // '    "short_name": "' // TRIM(elem%info%cf%short_name) // '",' // newline &
                     // '    "long_name":  "' // TRIM(elem%info%cf%long_name) // '"' // newline &
                     // '  },' // newline &
                     // '  "grib2": {' // newline &
                     // '    "discipline": ' // TRIM(grib2_discipline) // ',' // newline &
                     // '    "category": ' // TRIM(grib2_category) // ',' // newline &
                     // '    "number": ' // TRIM(grib2_number) // ',' // newline &
                     // '    "bits": ' // TRIM(grib2_bits) // ',' // newline &
                     // '    "gridtype": ' // TRIM(grib2_gridtype) // ',' // newline &
                     // '    "subgridtype": ' // TRIM(grib2_subgridtype)
                IF (elem%info%grib2%additional_keys%nint_keys > 0 .OR. elem%info%grib2%additional_keys%ndbl_keys > 0) THEN
                  metadata = metadata // ',' // newline &
                       // '    "additional_keys": {'
                  DO grib_i = 1,elem%info%grib2%additional_keys%nint_keys
                    IF (grib_i > 1) THEN
                      metadata = metadata // ','
                    ENDIF
                    WRITE(grib2_int_val, '(I0)') elem%info%grib2%additional_keys%int_key(grib_i)%val
                    metadata = metadata &
                         // newline // '      "' // TRIM(elem%info%grib2%additional_keys%int_key(grib_i)%key) // '": ' &
                         // TRIM(grib2_int_val)
                  END DO
                  DO grib_i = 1,elem%info%grib2%additional_keys%ndbl_keys
                    IF (grib_i > 1 .OR. elem%info%grib2%additional_keys%nint_keys > 0) THEN
                      metadata = metadata // ','
                    ENDIF
                    WRITE(grib2_dbl_val, '(ES28.20)') elem%info%grib2%additional_keys%dbl_key(grib_i)%val
                    metadata = metadata &
                         // newline // '      "' // TRIM(elem%info%grib2%additional_keys%dbl_key(grib_i)%key) // '": ' &
                         // TRIM(grib2_dbl_val)
                  END DO
                  metadata = metadata // newline // '    }'
                END IF
                metadata = metadata // newline &
                     // '  },' // newline &
                     // '  "groups": ['
                DO grpi = 1,SIZE(var_groups_dyn%gname)
                  IF (elem%info%in_group(grpi)) THEN
                    IF (grpi > 1) THEN
                      metadata = metadata // ','
                    ENDIF
                    metadata = metadata // newline // '    "' // TRIM(var_groups_dyn%gname(grpi)) // '"'
                  ENDIF
                END DO
                metadata = metadata // newline // "  ]" // newline &
                     // '}'
                CALL cpl_def_field_metadata( &
                  str_module, exposed_var%field_id, metadata)
            ELSE
               exposed_var%var(tl) = vl_iter%cur%p%vl(iv)
            END IF

          END ASSOCIATE

       ENDDO
    ENDDO VARLIST_LOOP
    comp_name = cpl_get_field_comp_name(str_module, exposed_vars_head%field_id)
    grid_name = cpl_get_field_grid_name(str_module, exposed_vars_head%field_id)
    IF (msg_level >= 15) &
       CALL message(str_module, int2string(count) // &
                  " variables exposed on " // comp_name // " / " // grid_name)
    tmp_timelevel_var => tmp_timelevel_var_head
    DO WHILE(ASSOCIATED(tmp_timelevel_var))
       tmp_timelevel_var_head => tmp_timelevel_var
       tmp_timelevel_var => tmp_timelevel_var%next
       DEALLOCATE(tmp_timelevel_var_head)
    END DO
    DEALLOCATE(vl_iter)

    IF (use_frac_mask) THEN
      CALL cpl_def_field(              &
           & comp_id,                  &
           & cell_point_id,            &
           & timestepstring,           &
           & "valid_mask_sfc",         &
           & 1,                        & ! collection_size
           & valid_mask_sfc_field_id )

      CALL cpl_def_field(              &
           & comp_id,                  &
           & cell_point_id,            &
           & timestepstring,           &
           & "valid_mask",             &
           & nlev,                     & ! collection_size
           & valid_mask_field_id )

      CALL cpl_def_field(              &
           & comp_id,                  &
           & cell_point_id,            &
           & timestepstring,           &
           & "valid_mask_half",        &
           & nlev + 1,                 & ! collection_size
           & valid_mask_half_field_id )
    ENDIF

  END SUBROUTINE construct_output_coupling


  !>
  !! SUBROUTINE construct_output_coupling_finalize -- sort out all non-coupled fields
  !! from the field_list (has to be called after the enddef operation)

  SUBROUTINE construct_output_coupling_finalize()

    TYPE(t_exposed_var), POINTER :: exposed_var, tmp
    INTEGER :: count

    count = 1
    ! find new head and delete
    DO WHILE(.NOT. cpl_get_field_is_source(str_module, exposed_vars_head%field_id))
       IF (cpl_get_field_is_target(str_module, exposed_vars_head%field_id)) &
            CALL finish(str_module, "invalid role for exposed variable (target)")
       tmp => exposed_vars_head
       exposed_vars_head => exposed_vars_head%next
       DEALLOCATE(tmp)
       IF (.NOT. ASSOCIATED(exposed_vars_head)) THEN
          count = 0
          IF (msg_level >= 15) &
             CALL message(str_module, "No exposed fields are coupled")
          RETURN
       END IF
    END DO

    ! remove other fields without role
    exposed_var => exposed_vars_head
    DO WHILE(ASSOCIATED(exposed_var%next))
       IF (cpl_get_field_is_source(str_module, exposed_var%next%field_id)) THEN
          count = count + 1
          exposed_var => exposed_var%next
       ELSE
          IF (cpl_get_field_is_target(str_module, exposed_var%next%field_id)) &
               CALL finish(str_module, "invalid role for exposed variable (target)")
          tmp => exposed_var%next
          exposed_var%next => exposed_var%next%next
          DEALLOCATE(tmp)
       END IF
    END DO

    IF (msg_level >= 15) &
       CALL message(str_module, int2string(count) // " exposed vars left after clean up")

  END SUBROUTINE construct_output_coupling_finalize

  !>
  !! SUBROUTINE output_coupling -- Exchange fields between
  !! atmosphere and output components.
  SUBROUTINE output_coupling (lacc, valid_mask)

    LOGICAL, INTENT(IN) :: lacc
    REAL(wp), OPTIONAL, INTENT(IN) :: valid_mask(:,:,:)

#ifndef __SINGLE_PRECISION
    REAL(dp), CONTIGUOUS, POINTER       :: tmp_buffer(:,:)
#endif

    INTEGER                             :: collection_size, nn, now, num_hor_points
    INTEGER                             :: ncontained, var_size, var_ref_pos, timer_put
    INTEGER                             :: nblocks
    TYPE(t_exposed_var), POINTER        :: cur_field
    TYPE(t_var_ptr)                     :: var_now
    TYPE(t_cpl_dble_ptr), ALLOCATABLE   :: buffer_ptr(:, :)
    TYPE(t_cpl_dble_ptr)                :: frac_mask_ptr(1, nlev+1)
    TYPE(t_cpl_dble_ptr)                :: frac_mask_verts_ptr(1, nlev+1)
    LOGICAL :: lzacc, is_2d
    LOGICAL :: will_be_active, is_accumulation, is_coupling
    INTEGER :: n_valid_mask_lev_from, n_valid_mask_lev_to

    IF( .NOT. is_coupled_to_output() ) THEN
      CALL finish(str_module // ':output_coupling', &
         "not configured for output coupling")
    END IF

    CALL set_acc_host_or_device(lzacc, lacc)

    IF (ltimer) CALL timer_start(timer_coupling_output)
    timer_put = timer_coupling_output_1stput

    IF (.NOT. ALLOCATED(buffer)) THEN
      ALLOCATE(buffer(max_hor_size, max_collection_size))
      !$ACC ENTER DATA CREATE(buffer)
    END IF
    IF (.NOT. ALLOCATED(buffer_ptr)) ALLOCATE(buffer_ptr(1, nlev+1))

    IF( PRESENT(valid_mask) ) THEN

      CALL build_frac_mask(valid_mask, GRID_UNSTRUCTURED_CELL, frac_mask_ptr, frac_mask_buf)
      CALL build_frac_mask(valid_mask, GRID_UNSTRUCTURED_VERT, frac_mask_verts_ptr, frac_mask_verts_buf)

      CALL cpl_put_field_ptr( &
        str_module, valid_mask_sfc_field_id, frac_mask_ptr(:, 2:2))
      CALL cpl_put_field_ptr( &
        str_module, valid_mask_field_id, frac_mask_ptr(:, 2:nlev+1))
      CALL cpl_put_field_ptr( &
        str_module, valid_mask_half_field_id, frac_mask_ptr(:, 1:nlev+1))
    ENDIF

    cur_field => exposed_vars_head

    DO WHILE (ASSOCIATED(cur_field))
      IF (ltimer) CALL timer_start(timer_coupling_output_buf_prep)
      IF (cur_field%tlev_source == -1) THEN
        now = 1
      ELSE
        SELECT CASE (cur_field%tlev_source)
        CASE(TLEV_NNOW);     now = nnow(1)
        CASE(TLEV_NNOW_RCF); now = nnow_rcf(1)
        CASE(TLEV_NNEW);     now = nnew(1)
        CASE(TLEV_NNEW_RCF); now = nnew_rcf(1)
        CASE DEFAULT
          CALL finish(str_module,'Unsupported tlev_source')
        END SELECT
      ENDIF
      var_now = cur_field%var(now)

      collection_size = cpl_get_field_collection_size(str_module, cur_field%field_id)

      CALL cpl_get_field_action(str_module, cur_field%field_id, will_be_active, &
           is_accumulation=is_accumulation, is_coupling=is_coupling)
      IF ( .NOT. will_be_active ) THEN
        CALL cpl_update_field(str_module, cur_field%field_id)
        cur_field => cur_field%next
        IF (msg_level >= 15) &
             CALL message(str_module, " skipping field " // TRIM(var_now%p%info%name))
        IF (ltimer) CALL timer_stop(timer_coupling_output_buf_prep)
        CYCLE
      ENDIF
      IF (msg_level >= 15) THEN
         IF (is_coupling) &
              CALL message(str_module, " sending field " // TRIM(var_now%p%info%name))
         IF (is_accumulation) &
              CALL message(str_module, " accumulating field " // TRIM(var_now%p%info%name))
      ENDIF

      IF (.NOT. ASSOCIATED(var_now%p%wp_ptr)) THEN
        CALL finish(str_module, " pointer not ASSOCIATED " // TRIM(var_now%p%info%name))
      ENDIF

      var_ref_pos = MERGE(var_now%p%info%var_ref_pos, 4, var_now%p%info%lcontained)
      ncontained = MERGE(var_now%p%info%ncontained, 1, var_now%p%info%lcontained)
      var_size = cur_field%var_size

      ! Determine spatial loop bounds (loop-invariant)
      IF (zaxisTypeList%is_2d(var_now%p%info%vgrid)) THEN
        SELECT CASE (var_ref_pos)
        CASE (1, 2)
          nblocks = SIZE(var_now%p%wp_ptr, 3)
        CASE (3, 4, 5)
          nblocks = SIZE(var_now%p%wp_ptr, 2)
        CASE DEFAULT
          CALL finish(str_module, "Unsupported var_ref_pos " // int2string(var_ref_pos) // &
               " for variable " // TRIM(var_now%p%info%name))
        END SELECT
      ELSE
        SELECT CASE (var_ref_pos)
        CASE (1, 2, 3)
          nblocks = SIZE(var_now%p%wp_ptr, 4)
        CASE (4, 5)
          nblocks = SIZE(var_now%p%wp_ptr, 3)
        CASE DEFAULT
          CALL finish(str_module, "Unsupported var_ref_pos " // int2string(var_ref_pos) // &
               " for variable " // TRIM(var_now%p%info%name))
        END SELECT
      END IF

      is_2d = zaxisTypeList%is_2d(var_now%p%info%vgrid)

      ! zero-copy of contiguous fields is only possible when wp == dp
      ! Coupler currenlty always uses double-precision internally, so we
      ! explicitly pack into a double-precision buffer if ICON is
      ! running in single-precision
#ifndef __SINGLE_PRECISION
      IF (is_2d .AND. var_ref_pos > 2) THEN
         ! We can use the buffer directly for contigouos vars
         SELECT CASE (var_ref_pos)
         CASE (3)
            !$ACC UPDATE HOST(var_now%p%wp_ptr(:,:,ncontained,:,:)) IF(lzacc)
            tmp_buffer => var_now%p%wp_ptr(:, :, ncontained, 1, 1)
            buffer_ptr(1, 1)%p(1:var_size) => tmp_buffer
         CASE (4)
            !$ACC UPDATE HOST(var_now%p%wp_ptr(:,:,:,ncontained,:)) IF(lzacc)
            tmp_buffer => var_now%p%wp_ptr(:, :, 1, ncontained, 1)
            buffer_ptr(1, 1)%p(1:var_size) => tmp_buffer
         CASE (5)
            !$ACC UPDATE HOST(var_now%p%wp_ptr(:,:,:,:,ncontained)) IF(lzacc)
            tmp_buffer => var_now%p%wp_ptr(:, :, 1, 1, ncontained)
            buffer_ptr(1, 1)%p(1:var_size) => tmp_buffer
         END SELECT
      ELSE
#endif
         DO nn = 1, collection_size
            CALL pack_field_to_buffer(var_now%p%wp_ptr, ncontained, var_ref_pos, &
                 is_2d, nn, nblocks, buffer(:, nn), lzacc)
            buffer_ptr(1, nn)%p => buffer(1:var_size, nn)
         END DO
         ! The pack kernels run on queue 1; a synchronous UPDATE HOST does not wait on it.
         !$ACC WAIT(1) IF(lzacc)
         !$ACC UPDATE HOST(buffer(:, 1:collection_size)) IF(lzacc)
#ifndef __SINGLE_PRECISION
      ENDIF
#endif


      IF (ltimer) CALL timer_stop(timer_coupling_output_buf_prep)

      IF (ltimer) CALL timer_start(timer_put)
      IF ( PRESENT(valid_mask)) THEN
        n_valid_mask_lev_from = MERGE(1, 2, collection_size > nlev)
        IF (cur_field%hgrid == GRID_UNSTRUCTURED_CELL) THEN
          CALL cpl_put_field_ptr(str_module, cur_field%field_id, &
               buffer_ptr(:, 1:collection_size), &
               frac_mask_ptr(:var_size, n_valid_mask_lev_from:n_valid_mask_lev_from+collection_size-1))
        ELSE
          CALL cpl_put_field_ptr(str_module, cur_field%field_id, &
               buffer_ptr(:, 1:collection_size), &
               frac_mask_verts_ptr(:var_size, n_valid_mask_lev_from:n_valid_mask_lev_from+collection_size-1))
        ENDIF
      ELSE
        CALL cpl_put_field_ptr(str_module, cur_field%field_id, &
             buffer_ptr(:, 1:collection_size))
      ENDIF
      IF (ltimer) CALL timer_stop(timer_put)
      timer_put = timer_coupling_output_put
      cur_field => cur_field%next
    ENDDO
    IF (ltimer) CALL timer_stop(timer_coupling_output)

  END SUBROUTINE output_coupling

  SUBROUTINE pack_field_to_buffer(wp_ptr, ncontained, var_ref_pos, is_2d, nn, nblocks, buf, lzacc)
    REAL(wp), INTENT(IN)  :: wp_ptr(:,:,:,:,:)
    INTEGER,  INTENT(IN)  :: ncontained, var_ref_pos, nn, nblocks
    LOGICAL,  INTENT(IN)  :: is_2d, lzacc
    REAL(dp), INTENT(OUT) :: buf(:)
    INTEGER :: jc, jb, i3, i4, i5

!$OMP PARALLEL
    IF (is_2d) THEN
      SELECT CASE (var_ref_pos)
      CASE (1)
!$OMP DO PRIVATE(jb, jc) ICON_OMP_DEFAULT_SCHEDULE
        DO jb = 1, nblocks
          !$ACC PARALLEL LOOP GANG VECTOR DEFAULT(PRESENT) ASYNC(1) IF(lzacc)
          DO jc = 1, nproma
            buf((jb-1)*nproma + jc) = REAL(wp_ptr(ncontained, jc, jb, 1, 1), KIND=dp)
          END DO
          !$ACC END PARALLEL LOOP
        END DO
!$OMP END DO
      CASE (2)
!$OMP DO PRIVATE(jb, jc) ICON_OMP_DEFAULT_SCHEDULE
        DO jb = 1, nblocks
          !$ACC PARALLEL LOOP GANG VECTOR DEFAULT(PRESENT) ASYNC(1) IF(lzacc)
          DO jc = 1, nproma
            buf((jb-1)*nproma + jc) = REAL(wp_ptr(jc, ncontained, jb, 1, 1), KIND=dp)
          END DO
          !$ACC END PARALLEL LOOP
        END DO
!$OMP END DO
      CASE (3, 4, 5)
        i3 = MERGE(ncontained, 1, var_ref_pos == 3)
        i4 = MERGE(ncontained, 1, var_ref_pos == 4)
        i5 = MERGE(ncontained, 1, var_ref_pos == 5)
!$OMP DO PRIVATE(jb, jc) ICON_OMP_DEFAULT_SCHEDULE
        DO jb = 1, nblocks
          !$ACC PARALLEL LOOP GANG VECTOR DEFAULT(PRESENT) ASYNC(1) IF(lzacc)
          DO jc = 1, nproma
            buf((jb-1)*nproma + jc) = REAL(wp_ptr(jc, jb, i3, i4, i5), KIND=dp)
          END DO
          !$ACC END PARALLEL LOOP
        END DO
!$OMP END DO
      END SELECT
    ELSE
      SELECT CASE (var_ref_pos)
      CASE (1)
!$OMP DO PRIVATE(jb, jc) ICON_OMP_DEFAULT_SCHEDULE
        DO jb = 1, nblocks
          !$ACC PARALLEL LOOP GANG VECTOR DEFAULT(PRESENT) ASYNC(1) IF(lzacc)
          DO jc = 1, nproma
            buf((jb-1)*nproma + jc) = REAL(wp_ptr(ncontained, jc, nn, jb, 1), KIND=dp)
          END DO
          !$ACC END PARALLEL LOOP
        END DO
!$OMP END DO
      CASE (2)
!$OMP DO PRIVATE(jb, jc) ICON_OMP_DEFAULT_SCHEDULE
        DO jb = 1, nblocks
          !$ACC PARALLEL LOOP GANG VECTOR DEFAULT(PRESENT) ASYNC(1) IF(lzacc)
          DO jc = 1, nproma
            buf((jb-1)*nproma + jc) = REAL(wp_ptr(jc, ncontained, nn, jb, 1), KIND=dp)
          END DO
          !$ACC END PARALLEL LOOP
        END DO
!$OMP END DO
      CASE (3)
!$OMP DO PRIVATE(jb, jc) ICON_OMP_DEFAULT_SCHEDULE
        DO jb = 1, nblocks
          !$ACC PARALLEL LOOP GANG VECTOR DEFAULT(PRESENT) ASYNC(1) IF(lzacc)
          DO jc = 1, nproma
            buf((jb-1)*nproma + jc) = REAL(wp_ptr(jc, nn, ncontained, jb, 1), KIND=dp)
          END DO
          !$ACC END PARALLEL LOOP
        END DO
!$OMP END DO
      CASE (4, 5)
        i4 = MERGE(ncontained, 1, var_ref_pos == 4)
        i5 = MERGE(ncontained, 1, var_ref_pos == 5)
!$OMP DO PRIVATE(jb, jc) ICON_OMP_DEFAULT_SCHEDULE
        DO jb = 1, nblocks
          !$ACC PARALLEL LOOP GANG VECTOR DEFAULT(PRESENT) ASYNC(1) IF(lzacc)
          DO jc = 1, nproma
            buf((jb-1)*nproma + jc) = REAL(wp_ptr(jc, nn, jb, i4, i5), KIND=dp)
          END DO
          !$ACC END PARALLEL LOOP
        END DO
!$OMP END DO
      END SELECT
    END IF
!$OMP END PARALLEL
  END SUBROUTINE pack_field_to_buffer

  SUBROUTINE build_frac_mask(valid_mask, hgrid, field_ptrs, buffer)
    REAL(wp), INTENT(IN) :: valid_mask(:,:,:)
    INTEGER, INTENT(IN) :: hgrid
    TYPE(t_cpl_dble_ptr), INTENT(INOUT) :: field_ptrs(1,nlev+1)
    REAL(dp), ALLOCATABLE, TARGET, INTENT(INOUT) :: buffer(:,:)

    INTEGER :: nn, jb, jc, ji, nlen
    TYPE(t_exposed_var), POINTER        :: cur_field
    INTEGER :: n_valid_mask_lev_from, n_valid_mask_lev_to, collection_size
    LOGICAL :: will_be_active
    LOGICAL :: active_valid_mask_full, active_valid_mask_half, active_valid_mask_sfc

    n_valid_mask_lev_from = 2
    n_valid_mask_lev_to = 1

    IF (.NOT. ALLOCATED(buffer)) ALLOCATE(buffer(MAX(nverts, ncells), nlev))

    ! check which frac mask is needed
    cur_field => exposed_vars_head
    DO WHILE (ASSOCIATED(cur_field))
       IF (cur_field%hgrid /= hgrid) THEN
          cur_field => cur_field%next
          CYCLE
       END IF
      CALL cpl_get_field_action(str_module, cur_field%field_id, will_be_active)
      IF (will_be_active) THEN
        collection_size = cpl_get_field_collection_size(str_module, cur_field%field_id)
        IF ( collection_size == nlev + 1 ) THEN
          n_valid_mask_lev_from = 1
          n_valid_mask_lev_to = nlev + 1
        ELSE IF ( collection_size == nlev ) THEN
          n_valid_mask_lev_to = nlev + 1
        ELSE IF ( collection_size == 1 ) THEN
          n_valid_mask_lev_to = MAX(2, n_valid_mask_lev_to)
        ELSE
          CALL finish(str_module,'Unsupported vgrid')
        ENDIF
      ENDIF
      cur_field => cur_field%next
    ENDDO

    ! handle 3d valid mask
    IF (hgrid == GRID_UNSTRUCTURED_CELL) THEN
      CALL cpl_get_field_action(str_module, valid_mask_sfc_field_id, active_valid_mask_sfc)
      CALL cpl_get_field_action(str_module, valid_mask_field_id, active_valid_mask_full)
      CALL cpl_get_field_action(str_module, valid_mask_half_field_id, active_valid_mask_half)
      IF (active_valid_mask_half) THEN
        n_valid_mask_lev_from = 1
        n_valid_mask_lev_to = nlev + 1
      ELSE IF (active_valid_mask_full) THEN
        n_valid_mask_lev_to = nlev + 1
      ELSE IF (active_valid_mask_sfc) THEN
        n_valid_mask_lev_to = MAX(2, n_valid_mask_lev_to)
      END IF
    ENDIF

!$OMP PARALLEL
    IF (hgrid == GRID_UNSTRUCTURED_CELL) THEN
!$OMP DO PRIVATE(jb,jc,nlen,nn) ICON_OMP_DEFAULT_SCHEDULE
      DO jb = 1, nblks_c
        DO nn = 1, n_valid_mask_lev_to-1
          IF (jb /= nblks_c) THEN
            nlen = nproma
          ELSE
            nlen = npromz_c
          ENDIF
          DO jc = 1, nlen
            buffer((jb-1)*nproma + jc , nn) = MERGE(1, 0, valid_mask(jc, nn, jb) >= 0.5)
          END DO
        END DO
      END DO
!$OMP END DO
   ELSE IF(hgrid == GRID_UNSTRUCTURED_VERT) THEN
!$OMP DO PRIVATE(jb,jc,ji,nlen,nn) ICON_OMP_DEFAULT_SCHEDULE
      DO jb = 1, nblks_v
        DO nn = 1, n_valid_mask_lev_to-1
          IF (jb /= nblks_v) THEN
            nlen = nproma
          ELSE
            nlen = npromz_v
          ENDIF
          DO jc = 1, nlen
            buffer((jb-1)*nproma + jc , nn) = 0
            DO ji=1,6
              IF (vert2cell_idx(jc,jb,ji) > 0) THEN
                IF (valid_mask(vert2cell_idx(jc,jb,ji), nn, vert2cell_blk(jc,jb,ji)) >= 0.5) THEN
                  buffer((jb-1)*nproma + jc , nn) = 1
                ENDIF
              ENDIF
            END DO
          END DO
        END DO
      END DO
!$OMP END DO
    ELSE
      CALL finish(str_module, "Not supported hgrid")
    ENDIF
!$OMP END PARALLEL

    DO nn = n_valid_mask_lev_from, n_valid_mask_lev_to
      field_ptrs(1, nn)%p => buffer(:,MAX(1,nn-1))
    END DO
  END SUBROUTINE build_frac_mask

  !>
  !! SUBROUTINE destruct_output_coupling -- destructs the fields list
  SUBROUTINE destruct_output_coupling()
    TYPE(t_exposed_var), POINTER :: exposed_var, tmp
    exposed_var => exposed_vars_head
    DO WHILE(ASSOCIATED(exposed_var))
       tmp => exposed_var
       exposed_var => exposed_var%next
       DEALLOCATE(tmp)
    END DO
    IF (ALLOCATED(buffer)) THEN
       !$ACC EXIT DATA DELETE(buffer)
       DEALLOCATE(buffer)
    END IF
  END SUBROUTINE destruct_output_coupling

END MODULE mo_output_coupling
