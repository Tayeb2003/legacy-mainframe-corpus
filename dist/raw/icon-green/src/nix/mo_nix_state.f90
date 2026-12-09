! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!> Swiss snow cover scheme NIX (i.e. latin for snow)
!  Module: Construction of a data object which is used to store fields used for
!          the Swiss multi-layer snow cover scheme NIX

MODULE mo_nix_state

  USE mo_kind,                    ONLY: wp
  USE mo_impl_constants,          ONLY: SUCCESS, MAX_CHAR_LENGTH, HINTP_TYPE_LONLAT_NNB
  USE mo_exception,               ONLY: message, finish
  USE mo_parallel_config,         ONLY: nproma
  USE mo_grid_config,             ONLY: n_dom
  USE mo_gribout_config,          ONLY: gribout_config
  USE mo_model_domain,            ONLY: t_patch
  USE mo_var_list,                ONLY: add_var, add_ref, t_var_list_ptr
  USE mo_var_list_register,       ONLY: vlr_add, vlr_del
  USE mo_var_groups,              ONLY: groups
  USE mo_cdi_constants,           ONLY: GRID_UNSTRUCTURED_CELL,GRID_CELL
  USE mo_zaxis_type,              ONLY: ZA_SURFACE, ZA_SNOW
  USE mo_cf_convention,           ONLY: t_cf_var
  USE mo_grib2,                   ONLY: t_grib2_var, grib2_var, t_grib2_int_key, OPERATOR(+)
  USE mo_cdi,                     ONLY: GRID_UNSTRUCTURED, DATATYPE_FLT32,      &
   &                                    DATATYPE_PACK16, DATATYPE_PACK24,       &
   &                                    DATATYPE_INT, DATATYPE_FLT64
  USE mo_var_metadata,            ONLY: create_hor_interp_metadata,             &
   &                                    post_op
  USE mo_var_metadata_types,      ONLY: CLASS_TILE_LAND, POST_OP_SCALE
  USE mo_lnd_nwp_config,          ONLY: ntiles_total

  USE mo_nix_types,               ONLY: t_nix
  USE mo_nix_config,              ONLY: nlev_sn, lnix
  USE mo_io_config,               ONLY: lnetcdf_flt64_output
  USE mo_master_control,          ONLY: get_my_process_name


#include "add_var_acc_macro.inc"

  IMPLICIT NONE
  PRIVATE

  ! Public interface
  PUBLIC :: construct_nix_state
  PUBLIC :: destruct_nix_state

  PUBLIC :: p_nix_state

  ! Complete state vector
  TYPE(t_nix),           ALLOCATABLE :: p_nix_state(:)          ! n_dom

  ! Variable list
  TYPE (t_var_list_ptr), ALLOCATABLE :: nix_list(:)  ! n_dom



  CONTAINS

  !>--------------------------------------------------------------------
  !! Constructor for prognostic and diagnostic states
  !!<-------------------------------------------------------------------

  SUBROUTINE construct_nix_state (p_patch)

    TYPE(t_patch),     TARGET, INTENT(IN)      :: p_patch(:)

    INTEGER ::                                          & !
      &        ist                                   ,  & ! status
      &        jg                                         ! grid level counter

    CHARACTER(len=MAX_CHAR_LENGTH) :: listname

    CHARACTER(len=MAX_CHAR_LENGTH), PARAMETER ::  &
      &  routine = 'mo_nix_state:construct_nix_state'


  ! < ------------------------------------------------------------------

    CALL message (TRIM(routine), 'nix state construction started')

    ! Allocate pointer arrays for NIX, as well as the corresponding list arrays.
    IF (lnix) THEN
      ALLOCATE(p_nix_state(n_dom), nix_list(n_dom), STAT=ist)
    ELSE
      ALLOCATE(p_nix_state(n_dom), STAT=ist)
    ENDIF

    IF (ist/=SUCCESS) THEN
      CALL finish (TRIM(routine), 'allocation of nix array and list failed')
    ENDIF

    !$ACC ENTER DATA CREATE(p_nix_state)

    IF (lnix) THEN

      ! Construct prognostic state
      DO jg = 1, n_dom

        WRITE(listname,'(a,i2.2)') 'nix_state_for_domain_',jg

        CALL new_nix_list(p_patch(jg), listname, nix_list(jg), p_nix_state(jg))

      ENDDO

    ENDIF

    CALL message(TRIM(routine), 'nix state construction completed')

  ! > ------------------------------------------------------------------

  END SUBROUTINE construct_nix_state


  !>--------------------------------------------------------------------
  !! Destructor for prognostic and diagnistic nix state
  !!
  !! It calls destructors to
  !! single time level prognostic states, and diagnostic states.
  !!
  !!<-------------------------------------------------------------------

  SUBROUTINE destruct_nix_state ()

   ! Local variables
   INTEGER ::             & !
     &           ist    , & ! status
     &           jg         ! grid level counter

    CHARACTER(len=MAX_CHAR_LENGTH), PARAMETER ::  &
      &  routine = 'mo_nix_state:destruct_nix_state'

    !--------------------------------------------------------------

    CALL message (TRIM(routine), 'destruction of nix state started')

    IF (lnix) THEN

      DO jg = 1, n_dom

        ! delete prognostic state list elements
        CALL vlr_del(nix_list(jg))

      END DO ! end of jg

      !$ACC WAIT(1)
      !$ACC EXIT DATA DELETE(p_nix_state)

      ! destruct state lists and arrays
      DEALLOCATE(p_nix_state, nix_list, STAT=ist)

    ELSE

      !$ACC WAIT(1)
      !$ACC EXIT DATA DELETE(p_nix_state)

      ! destruct state lists and arrays
      DEALLOCATE(p_nix_state, STAT=ist)

    ENDIF

    IF(ist/=SUCCESS)THEN
      CALL finish (TRIM(routine), 'deallocation of nix array and list failed')
    ENDIF


    CALL message (TRIM(routine), 'destruction of nix state completed')


  END SUBROUTINE destruct_nix_state

  !>--------------------------------------------------------------------
  !! Allocation of components of nix state.
  !!
  !! Initialization of components with zero.
  !!
  !!<-------------------------------------------------------------------

    SUBROUTINE new_nix_list(p_patch, listname, nix_list, p_nix_state)

      ! Subroutine arguments
      TYPE(t_patch)         , INTENT(IN)    :: p_patch

      CHARACTER(len=*)      , INTENT(IN   ) :: listname

      TYPE(t_var_list_ptr)  , INTENT(INOUT) :: nix_list
      TYPE(t_nix)           , INTENT(INOUT) :: p_nix_state


      ! Local variables
      TYPE(t_cf_var)    :: cf_desc, new_cf_desc
      TYPE(t_grib2_var) :: grib2_desc

      INTEGER :: ibits         !< "entropy" of horizontal slice
      INTEGER :: datatype_flt

      INTEGER :: DATATYPE_PACK_VAR  !< variable "entropy" for some thermodynamic fields

      INTEGER :: nblks_c

      INTEGER :: jsfc

      CHARACTER(LEN=2) :: csfc

    !------------------------------
    ! Initialisations
    !------------------------------

      nblks_c = p_patch%nblks_c

      IF ( lnetcdf_flt64_output ) THEN
        datatype_flt = DATATYPE_FLT64
      ELSE
        datatype_flt = DATATYPE_FLT32
      ENDIF

      ibits = DATATYPE_PACK16 ! packing accuracy of horizontal slice

      IF (gribout_config(p_patch%id)%lgribout_24bit) THEN  ! analysis
        ! higher accuracy for t_so
        DATATYPE_PACK_VAR = DATATYPE_PACK24
      ELSE
        ! standard accuracy for all variables
        DATATYPE_PACK_VAR = DATATYPE_PACK16
      ENDIF


    !------------------------------
    ! Ensure that all pointers have a defined association status.
    !------------------------------

    NULLIFY(p_nix_state%t_sn_n_t       , &
     &      p_nix_state%theta_i_sn_t   , &
     &      p_nix_state%theta_w_sn_t   , &
     &      p_nix_state%dzm_sn_t       , &
     &      p_nix_state%age_sn_t       , &
     &      p_nix_state%hn_sn_t        , &
     &      p_nix_state%top_sn_t       , &
     &      p_nix_state%alpha_sn_t     , &
     &      p_nix_state%wliq_sn_t        )

    ! -----------------------------
    ! Register a field list and apply default settings
    ! -----------------------------

    CALL vlr_add(nix_list, TRIM(listname), patch_id=p_patch%id, &
            & lrestart=.TRUE., model_type=get_my_process_name())

    ! Main prognostic variables describing the state of the snow cover

    ! NOTE: weighted variables are meaningless, but needed for proper I/O on tiles

    ! & p_nix_state%t_sn_n(nproma,nlev_sn, nblks_c)
    cf_desc    = t_cf_var('t_sn_n', 'K', 'weighted snow nodal temperature', datatype_flt)
    grib2_desc = grib2_var(2, 3, 208, ibits, GRID_UNSTRUCTURED, GRID_CELL)           &
         &               + t_grib2_int_key("typeOfFirstFixedSurface",  114)          &
         &               + t_grib2_int_key("typeOfSecondFixedSurface", 255)


    CALL add_var( nix_list, 't_sn_n', p_nix_state%t_sn_n,                            &
         & GRID_UNSTRUCTURED_CELL, ZA_SNOW+1, cf_desc, grib2_desc,                   &
         & ldims=(/nproma,nlev_sn+1,nblks_c/),                                       &
         & in_group=groups("land_vars","dwd_fg_sfc_vars","mode_dwd_fg_in",           &
         &                 "mode_iau_fg_in",                                         &
         &                 "mode_combined_in","mode_cosmo_in","mode_iniana"),        &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%t_sn_n)

    ! & p_nix_state%t_sn_n_t(nproma,nlev_sn,nblks_c,ntiles_total)
    cf_desc    = t_cf_var('t_sn_n_t', 'K', 'snow nodal temperature (main level)', datatype_flt)
    grib2_desc = grib2_var(2, 3, 208, ibits, GRID_UNSTRUCTURED, GRID_CELL)                        &
         &               + t_grib2_int_key("typeOfFirstFixedSurface",  114)

    CALL add_var( nix_list, 't_sn_n_t', p_nix_state%t_sn_n_t,                                     &
         & GRID_UNSTRUCTURED_CELL, ZA_SNOW+1, cf_desc, grib2_desc,                                &
         & in_group=groups("iau_restore_vars", "land_tile_vars", "dwd_fg_sfc_vars_t"),            &
         & ldims=(/nproma,nlev_sn+1,nblks_c,ntiles_total/),                                       &
         & lcontainer=.TRUE., lrestart=.FALSE., loutput=.FALSE.,                                  &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%t_sn_n_t)

    ! fill the separate variables belonging to the container t_sn
    ALLOCATE(p_nix_state%t_sn_n_ptr(ntiles_total))
    DO jsfc = 1,ntiles_total

    grib2_desc = grib2_var(2, 3, 208, DATATYPE_PACK_VAR, GRID_UNSTRUCTURED, GRID_CELL)            &
         &               + t_grib2_int_key("typeOfFirstFixedSurface",  114)

      NULLIFY(p_nix_state%t_sn_n_ptr(jsfc)%p_2d, p_nix_state%t_sn_n_ptr(jsfc)%p_3d)
      WRITE(csfc,'(i2)') jsfc
      CALL add_ref( nix_list, 't_sn_n_t',                                                         &
           & 't_sn_n_t_'//TRIM(ADJUSTL(csfc)),                                                    &
           & p_nix_state%t_sn_n_ptr(jsfc)%p_3d,                                                   &
           & GRID_UNSTRUCTURED_CELL, ZA_SNOW+1,                                                   &
           & t_cf_var('t_sn_n_t_'//csfc, '', '', datatype_flt),                                   &
           & grib2_desc,                                                                          &
           & ref_idx=jsfc,                                                                        &
           & ldims=(/nproma,nlev_sn+1,nblks_c/), lrestart=.TRUE.,                                 &
           & var_class=CLASS_TILE_LAND,                                                           &
           & in_group=groups("land_tile_vars", "dwd_fg_sfc_vars_t")  )
    ENDDO


    ! & p_nix_state%theta_i_sn(nproma,nlev_sn, nblks_c)
    cf_desc    = t_cf_var('theta_i_sn', '-', 'weighted volumetric ice content', datatype_flt)
    grib2_desc = grib2_var(2, 3, 209, ibits, GRID_UNSTRUCTURED, GRID_CELL)               &
         &            + t_grib2_int_key("typeOfFirstFixedSurface",  114)                 &
         &            + t_grib2_int_key("typeOfSecondFixedSurface", 114)

    CALL add_var( nix_list, 'theta_i_sn', p_nix_state%theta_i_sn,                        &
         & GRID_UNSTRUCTURED_CELL, ZA_SNOW, cf_desc, grib2_desc,                         &
         & ldims=(/nproma,nlev_sn,nblks_c/),                                             &
         & in_group=groups("land_vars","dwd_fg_sfc_vars","mode_dwd_fg_in",               &
         &                 "mode_iau_fg_in",                                             &
         &                 "mode_combined_in","mode_cosmo_in","mode_iniana"),            &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%theta_i_sn)

    ! & p_nix_state%theta_i_sn_t(nproma,nlev_sn,nblks_c,ntiles_total)
    cf_desc    = t_cf_var('theta_i_sn_t', '-', 'volumetric ice content (main level)', datatype_flt)
    grib2_desc = grib2_var(2, 3, 209, ibits, GRID_UNSTRUCTURED, GRID_CELL)               &
         &            + t_grib2_int_key("typeOfFirstFixedSurface",  114)                 &
         &            + t_grib2_int_key("typeOfSecondFixedSurface", 114)

    CALL add_var( nix_list, 'theta_i_sn_t', p_nix_state%theta_i_sn_t,                    &
         & GRID_UNSTRUCTURED_CELL, ZA_SNOW, cf_desc, grib2_desc,                         &
         & in_group=groups("iau_restore_vars", "land_tile_vars", "dwd_fg_sfc_vars_t"),   &
         & ldims=(/nproma,nlev_sn,nblks_c,ntiles_total/),                                &
         & lcontainer=.TRUE., lrestart=.FALSE., loutput=.FALSE.,                         &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%theta_i_sn_t)

    ! fill the separate variables belonging to the container theta_i_sn
    ALLOCATE(p_nix_state%theta_i_sn_ptr(ntiles_total))
    DO jsfc = 1,ntiles_total

      NULLIFY(p_nix_state%theta_i_sn_ptr(jsfc)%p_2d, p_nix_state%theta_i_sn_ptr(jsfc)%p_3d)
      WRITE(csfc,'(i2)') jsfc
      grib2_desc = grib2_var(2, 3, 209, ibits, GRID_UNSTRUCTURED, GRID_CELL)             &
         &            + t_grib2_int_key("typeOfFirstFixedSurface",  114)                 &
         &            + t_grib2_int_key("typeOfSecondFixedSurface", 114)

      CALL add_ref( nix_list, 'theta_i_sn_t',                                            &
           & 'theta_i_sn_t_'//TRIM(ADJUSTL(csfc)),                                       &
           & p_nix_state%theta_i_sn_ptr(jsfc)%p_3d,                                      &
           & GRID_UNSTRUCTURED_CELL, ZA_SNOW,                                            &
           & t_cf_var('theta_i_sn_t_'//csfc, '', '', datatype_flt),                      &
           & grib2_desc,                                                                 &
           & ref_idx=jsfc,                                                               &
           & ldims=(/nproma,nlev_sn,nblks_c/), lrestart=.TRUE.,                          &
           & var_class=CLASS_TILE_LAND,                                                  &
           & in_group=groups("land_tile_vars", "dwd_fg_sfc_vars_t")  )
    ENDDO


    ! & p_nix_state%theta_w_sn(nproma,nlev_sn, nblks_c)
    cf_desc    = t_cf_var('theta_w_sn', '-', 'weighted volumetric water content', datatype_flt)
    grib2_desc = grib2_var(2, 3, 210, ibits, GRID_UNSTRUCTURED, GRID_CELL)               &
         &            + t_grib2_int_key("typeOfFirstFixedSurface",  114)                 &
         &            + t_grib2_int_key("typeOfSecondFixedSurface", 114)

    CALL add_var( nix_list, 'theta_w_sn', p_nix_state%theta_w_sn,                        &
         & GRID_UNSTRUCTURED_CELL, ZA_SNOW, cf_desc, grib2_desc,                         &
         & ldims=(/nproma,nlev_sn,nblks_c/),                                             &
         & in_group=groups("land_vars","dwd_fg_sfc_vars","mode_dwd_fg_in",               &
         &                 "mode_iau_fg_in",                                             &
         &                 "mode_combined_in","mode_cosmo_in","mode_iniana"),            &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%theta_w_sn)

    ! & p_nix_state%theta_w_sn_t(nproma,nlev_sn,nblks_c,ntiles_total)
    cf_desc    = t_cf_var('theta_w_sn_t', '-', 'volumetric water content (main level)', datatype_flt)
    grib2_desc = grib2_var(2, 3, 210, ibits, GRID_UNSTRUCTURED, GRID_CELL)               &
         &            + t_grib2_int_key("typeOfFirstFixedSurface",  114)                 &
         &            + t_grib2_int_key("typeOfSecondFixedSurface", 114)

    CALL add_var( nix_list, 'theta_w_sn_t', p_nix_state%theta_w_sn_t,                    &
         & GRID_UNSTRUCTURED_CELL, ZA_SNOW, cf_desc, grib2_desc,                         &
         & in_group=groups("iau_restore_vars", "land_tile_vars", "dwd_fg_sfc_vars_t"),   &
         & ldims=(/nproma,nlev_sn,nblks_c,ntiles_total/),                                &
         & lcontainer=.TRUE., lrestart=.FALSE., loutput=.FALSE.,                         &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%theta_w_sn_t)

    ! fill the separate variables belonging to the container t_sn
    ALLOCATE(p_nix_state%theta_w_sn_ptr(ntiles_total))
    DO jsfc = 1,ntiles_total

      NULLIFY(p_nix_state%theta_w_sn_ptr(jsfc)%p_2d, p_nix_state%theta_w_sn_ptr(jsfc)%p_3d)
      WRITE(csfc,'(i2)') jsfc
      grib2_desc = grib2_var(2, 3, 210, ibits, GRID_UNSTRUCTURED, GRID_CELL)             &
         &            + t_grib2_int_key("typeOfFirstFixedSurface",  114)                 &
         &            + t_grib2_int_key("typeOfSecondFixedSurface", 114)

      CALL add_ref( nix_list, 'theta_w_sn_t',                                            &
           & 'theta_w_sn_t_'//TRIM(ADJUSTL(csfc)),                                       &
           & p_nix_state%theta_w_sn_ptr(jsfc)%p_3d,                                      &
           & GRID_UNSTRUCTURED_CELL, ZA_SNOW,                                            &
           & t_cf_var('theta_w_sn_t_'//csfc, '', '', datatype_flt),                      &
           & grib2_desc,                                                                 &
           & ref_idx=jsfc,                                                               &
           & ldims=(/nproma,nlev_sn,nblks_c/), lrestart=.TRUE.,                          &
           & var_class=CLASS_TILE_LAND,                                                  &
           & in_group=groups("land_tile_vars", "dwd_fg_sfc_vars_t")  )
    ENDDO


    ! & p_nix_state%dzm_sn(nproma,nlev_sn, nblks_c)
    cf_desc    = t_cf_var('dzm_sn', 'm', 'weighted snow layer thickness', datatype_flt)
    grib2_desc = grib2_var(0, 1, 11, DATATYPE_PACK_VAR, GRID_UNSTRUCTURED, GRID_CELL)  &
               &           + t_grib2_int_key("typeOfFirstFixedSurface",  114)          &
               &           + t_grib2_int_key("typeOfSecondFixedSurface", 114)

    CALL add_var( nix_list, 'dzm_sn', p_nix_state%dzm_sn,                              &
         & GRID_UNSTRUCTURED_CELL, ZA_SNOW, cf_desc, grib2_desc,                       &
         & ldims=(/nproma,nlev_sn,nblks_c/),                                           &
         & in_group=groups("land_vars","dwd_fg_sfc_vars","mode_dwd_fg_in",             &
         &                 "mode_iau_fg_in",                                           &
         &                 "mode_combined_in","mode_cosmo_in","mode_iniana"),          &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%dzm_sn)

    ! & p_nix_state%dzm_sn_t(nproma,nlev_sn,nblks_c,ntiles_total)
    cf_desc    = t_cf_var('dzm_sn_t', 'm', 'snow layer thickness (main level)', datatype_flt)
    grib2_desc = grib2_var(0, 1, 11, DATATYPE_PACK_VAR, GRID_UNSTRUCTURED, GRID_CELL)  &
               &           + t_grib2_int_key("typeOfFirstFixedSurface",  114)          &
               &           + t_grib2_int_key("typeOfSecondFixedSurface", 114)

    CALL add_var( nix_list, 'dzm_sn_t', p_nix_state%dzm_sn_t,                          &
         & GRID_UNSTRUCTURED_CELL, ZA_SNOW, cf_desc, grib2_desc,                       &
         & in_group=groups("iau_restore_vars", "land_tile_vars", "dwd_fg_sfc_vars_t"), &
         & ldims=(/nproma,nlev_sn,nblks_c,ntiles_total/),                              &
         & lcontainer=.TRUE., lrestart=.FALSE., loutput=.FALSE.,                       &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%dzm_sn_t)

    ! fill the separate variables belonging to the container dzm_sn
    ALLOCATE(p_nix_state%dzm_sn_ptr(ntiles_total))
    DO jsfc = 1,ntiles_total
      NULLIFY(p_nix_state%dzm_sn_ptr(jsfc)%p_2d, p_nix_state%dzm_sn_ptr(jsfc)%p_3d)
      WRITE(csfc,'(i2)') jsfc
      CALL add_ref( nix_list, 'dzm_sn_t',                                            &
           & 'dzm_sn_t_'//TRIM(ADJUSTL(csfc)),                                       &
           & p_nix_state%dzm_sn_ptr(jsfc)%p_3d,                                      &
           & GRID_UNSTRUCTURED_CELL, ZA_SNOW,                                        &
           & t_cf_var('dzm_sn_t_'//csfc, '', '', datatype_flt),                      &
           & grib2_var(0, 1, 11, DATATYPE_PACK_VAR, GRID_UNSTRUCTURED, GRID_CELL)    &
               &           + t_grib2_int_key("typeOfFirstFixedSurface",  114)        &
               &           + t_grib2_int_key("typeOfSecondFixedSurface", 114),       &
           & ref_idx=jsfc,                                                           &
           & ldims=(/nproma,nlev_sn,nblks_c/), lrestart=.TRUE.,                      &
           & var_class=CLASS_TILE_LAND,                                              &
           & in_group=groups("land_tile_vars", "dwd_fg_sfc_vars_t")  )
    ENDDO


    ! FIXNIX: using the grib code for theta_a to write age_sn. This is not ideal
    ! but the appropriate grib code 0,1,17 is already used for lnd_diag%snow_age
    !
    ! & p_nix_state%age_sn(nproma,nlev_sn, nblks_c)
    cf_desc    = t_cf_var('age_sn', 's', 'weighted snow layer age', datatype_flt)
    grib2_desc = grib2_var(2, 3, 211, DATATYPE_PACK_VAR, GRID_UNSTRUCTURED, GRID_CELL)               &
         &            + t_grib2_int_key("typeOfFirstFixedSurface",  114)                 &
         &            + t_grib2_int_key("typeOfSecondFixedSurface", 114)

    CALL add_var( nix_list, 'age_sn', p_nix_state%age_sn,                        &
         & GRID_UNSTRUCTURED_CELL, ZA_SNOW, cf_desc, grib2_desc,                         &
         & ldims=(/nproma,nlev_sn,nblks_c/),                                             &
         & in_group=groups("land_vars","dwd_fg_sfc_vars","mode_dwd_fg_in",               &
         &                 "mode_iau_fg_in",                                             &
         &                 "mode_combined_in","mode_cosmo_in","mode_iniana"),            &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%age_sn)

    ! & p_nix_state%age_sn_t(nproma,nlev_sn,nblks_c,ntiles_total)
    cf_desc    = t_cf_var('age_sn_t', 's', 'snow layer age (main level)', datatype_flt)
    new_cf_desc= t_cf_var('age_sn_t', 'd', 'snow layer age (main level)', datatype_flt)
    grib2_desc = grib2_var(2, 3, 211, DATATYPE_PACK_VAR, GRID_UNSTRUCTURED, GRID_CELL)               &
         &            + t_grib2_int_key("typeOfFirstFixedSurface",  114)                 &
         &            + t_grib2_int_key("typeOfSecondFixedSurface", 114)

    CALL add_var( nix_list, 'age_sn_t', p_nix_state%age_sn_t,                    &
         & GRID_UNSTRUCTURED_CELL, ZA_SNOW, cf_desc, grib2_desc,                         &
         & in_group=groups("iau_restore_vars", "land_tile_vars", "dwd_fg_sfc_vars_t"),   &
         & ldims=(/nproma,nlev_sn,nblks_c,ntiles_total/),                                &
         & lcontainer=.TRUE., lrestart=.FALSE., loutput=.FALSE.,                         &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%age_sn_t)

    ! fill the separate variables belonging to the container age_sn
    ALLOCATE(p_nix_state%age_sn_ptr(ntiles_total))
    DO jsfc = 1,ntiles_total

      NULLIFY(p_nix_state%age_sn_ptr(jsfc)%p_2d, p_nix_state%age_sn_ptr(jsfc)%p_3d)
      WRITE(csfc,'(i2)') jsfc
      grib2_desc = grib2_var(2, 3, 211, DATATYPE_PACK_VAR, GRID_UNSTRUCTURED, GRID_CELL)             &
         &            + t_grib2_int_key("typeOfFirstFixedSurface",  114)                 &
         &            + t_grib2_int_key("typeOfSecondFixedSurface", 114)

      CALL add_ref( nix_list, 'age_sn_t',                                            &
           & 'age_sn_t_'//TRIM(ADJUSTL(csfc)),                                       &
           & p_nix_state%age_sn_ptr(jsfc)%p_3d,                                      &
           & GRID_UNSTRUCTURED_CELL, ZA_SNOW,                                            &
           & t_cf_var('age_sn_t_'//csfc, '', '', datatype_flt),                      &
           & grib2_desc,                                                                 &
           & ref_idx=jsfc,                                                               &
           & ldims=(/nproma,nlev_sn,nblks_c/), lrestart=.TRUE.,                          &
           & var_class=CLASS_TILE_LAND,                                                  &
           & post_op=post_op(POST_OP_SCALE, arg1=(1._wp/(60._wp*60._wp*24._wp)), new_cf=new_cf_desc),    &
           & in_group=groups("land_tile_vars", "dwd_fg_sfc_vars_t") )
    ENDDO

    ! & p_nix_state%hn_sn(nproma, nblks_c)
    cf_desc    = t_cf_var('hn_sn', 'm', 'weighted new snow amounts', datatype_flt)
    grib2_desc = grib2_var(2, 3, 207, ibits, GRID_UNSTRUCTURED, GRID_CELL)
    CALL add_var( nix_list, 'hn_sn', p_nix_state%hn_sn,      &
         & GRID_UNSTRUCTURED_CELL, ZA_SURFACE, cf_desc, grib2_desc,               &
         & ldims=(/nproma,nblks_c/),                                              &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%hn_sn)

    ! & p_nix_state%hn_sn_t(nproma,nblks_c,ntiles_total)
    cf_desc    = t_cf_var('hn_sn_t', 'm', 'new snow amounts', datatype_flt)
    grib2_desc = grib2_var(2, 3, 207, DATATYPE_PACK_VAR, GRID_UNSTRUCTURED, GRID_CELL)
    CALL add_var( nix_list, 'hn_sn_t', p_nix_state%hn_sn_t,                     &
         & GRID_UNSTRUCTURED_CELL, ZA_SURFACE, cf_desc, grib2_desc,             &
         & ldims=(/nproma,nblks_c,ntiles_total/),                               &
         & lcontainer=.TRUE., lrestart=.FALSE., loutput=.FALSE.,                &
         & in_group=groups("iau_restore_vars", "land_tile_vars", "dwd_fg_sfc_vars_t"), &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%hn_sn_t)

    ! fill the separate variables belonging to the container t_sn
    ALLOCATE(p_nix_state%hn_sn_ptr(ntiles_total))
    DO jsfc = 1,ntiles_total
      NULLIFY(p_nix_state%hn_sn_ptr(jsfc)%p_2d, p_nix_state%hn_sn_ptr(jsfc)%p_3d)
      WRITE(csfc,'(i2)') jsfc
      CALL add_ref( nix_list, 'hn_sn_t',                                              &
           & 'hn_sn_t_'//TRIM(ADJUSTL(csfc)),                                         &
           & p_nix_state%hn_sn_ptr(jsfc)%p_2d,                                        &
           & GRID_UNSTRUCTURED_CELL, ZA_SURFACE,                                      &
           & t_cf_var('hn_sn_t_'//csfc, '', '', datatype_flt),                        &
           & grib2_var(2, 3, 207, DATATYPE_PACK_VAR, GRID_UNSTRUCTURED, GRID_CELL),   &
           & ref_idx=jsfc,                                                            &
           & ldims=(/nproma,nblks_c/), lrestart=.TRUE.,                               &
           & var_class=CLASS_TILE_LAND,                                               &
           & in_group=groups("land_tile_vars","dwd_fg_sfc_vars_t")  )
    ENDDO


    ! & p_nix_state%top_sn(nproma, nblks_c)
    cf_desc    = t_cf_var('top_sn', '-', 'index of first (top) snow layer', DATATYPE_INT)
    grib2_desc = grib2_var(2, 3, 206, ibits, GRID_UNSTRUCTURED, GRID_CELL)
    CALL add_var( nix_list, 'top_sn', p_nix_state%top_sn,                              &
         & GRID_UNSTRUCTURED_CELL, ZA_SURFACE, cf_desc, grib2_desc,                    &
         & ldims=(/nproma,nblks_c/),                                                   &
         & hor_interp=create_hor_interp_metadata(hor_intp_type=HINTP_TYPE_LONLAT_NNB), &
         & in_group=groups("land_vars","dwd_fg_sfc_vars","mode_dwd_fg_in",             &
         &                 "mode_iau_fg_in",                                           &
         &                 "mode_combined_in","mode_cosmo_in","mode_iniana"),          &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%top_sn)

    ! & p_nix_state%top_sn_t(nproma,nblks_c,ntiles_total)
    cf_desc    = t_cf_var('top_sn_t', '-', 'index of the first (top) snow layer', DATATYPE_INT)
    grib2_desc = grib2_var(2, 3, 206, DATATYPE_PACK_VAR, GRID_UNSTRUCTURED, GRID_CELL)
    CALL add_var( nix_list, 'top_sn_t', p_nix_state%top_sn_t,                          &
         & GRID_UNSTRUCTURED_CELL, ZA_SURFACE, cf_desc, grib2_desc,                    &
         & in_group=groups("iau_restore_vars", "land_tile_vars", "dwd_fg_sfc_vars_t"), &
         & ldims=(/nproma,nblks_c,ntiles_total/),                                      &
         & hor_interp=create_hor_interp_metadata(hor_intp_type=HINTP_TYPE_LONLAT_NNB), &
         & lcontainer=.TRUE., lrestart=.FALSE., loutput=.FALSE.,                       &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%top_sn_t)

    ! fill the separate variables belonging to the container top_sn
    ALLOCATE(p_nix_state%top_sn_ptr(ntiles_total))
    DO jsfc = 1,ntiles_total
      NULLIFY(p_nix_state%top_sn_ptr(jsfc)%p_2d, p_nix_state%top_sn_ptr(jsfc)%p_3d)
      WRITE(csfc,'(i2)') jsfc
      CALL add_ref( nix_list, 'top_sn_t',                                                 &
           & 'top_sn_t_'//TRIM(ADJUSTL(csfc)),                                            &
           & p_nix_state%top_sn_ptr(jsfc)%p_2d,                                           &
           & GRID_UNSTRUCTURED_CELL, ZA_SURFACE,                                          &
           & t_cf_var('top_sn_t_'//csfc, '', '', DATATYPE_INT),                           &
           & grib2_var(2, 3, 206, DATATYPE_PACK_VAR, GRID_UNSTRUCTURED, GRID_CELL),       &
           & hor_interp=create_hor_interp_metadata(hor_intp_type=HINTP_TYPE_LONLAT_NNB),  &
           & ref_idx=jsfc,                                                                &
           & ldims=(/nproma,nblks_c/), lrestart=.TRUE.,                                   &
           & var_class=CLASS_TILE_LAND,                                                   &
           & in_group=groups("land_tile_vars", "dwd_fg_sfc_vars_t")  )
    ENDDO

    ! NIX specific fluxes and related variables


    ! & p_nix_state%alpha_sn_t(nproma,nblks_c,ntiles_total)
    cf_desc    = t_cf_var('alpha_sn_t', '-', 'nix - snow surface albedo', datatype_flt)
    grib2_desc = grib2_var(255, 255, 255, DATATYPE_PACK_VAR, GRID_UNSTRUCTURED, GRID_CELL)
    CALL add_var( nix_list, 'alpha_sn_t', p_nix_state%alpha_sn_t,          &
         & GRID_UNSTRUCTURED_CELL, ZA_SURFACE, cf_desc, grib2_desc,        &
         & ldims=(/nproma,nblks_c,ntiles_total/),             &
         & lcontainer=.TRUE., lrestart=.FALSE., loutput=.FALSE.,           &
         & lopenacc = .TRUE.,                                              &
         & initval = 0.9_wp )
       __acc_attach(p_nix_state%alpha_sn_t)

    ! fill the separate variables belonging to the container alpha_sn
    ! This is only necessary for proper restarts
    ALLOCATE(p_nix_state%alpha_sn_ptr(ntiles_total))
    DO jsfc = 1,ntiles_total
      NULLIFY(p_nix_state%alpha_sn_ptr(jsfc)%p_2d, p_nix_state%alpha_sn_ptr(jsfc)%p_3d)
      WRITE(csfc,'(i2)') jsfc
      CALL add_ref( nix_list, 'alpha_sn_t',                                           &
           & 'alpha_sn_t_'//TRIM(ADJUSTL(csfc)),                                      &
           & p_nix_state%alpha_sn_ptr(jsfc)%p_2d,                                     &
           & GRID_UNSTRUCTURED_CELL, ZA_SURFACE,                                      &
           & t_cf_var('alpha_sn_t_'//csfc, '', '', datatype_flt),                     &
           & grib2_var(0, 19, 1, DATATYPE_PACK_VAR, GRID_UNSTRUCTURED, GRID_CELL),    &
           & ref_idx=jsfc,                                                            &
           & ldims=(/nproma,nblks_c/), lrestart=.TRUE.,                               &
           & var_class=CLASS_TILE_LAND )
    ENDDO


    ! & p_nix_state%wliq_sn(nproma, nblks_c)
    cf_desc    = t_cf_var('wliq_sn', 'kg/m2', 'weighted bulk_liquid water content', datatype_flt)
    grib2_desc = grib2_var(0, 1, 210, ibits, GRID_UNSTRUCTURED, GRID_CELL)
    CALL add_var( nix_list, 'wliq_sn', p_nix_state%wliq_sn,                       &
         & GRID_UNSTRUCTURED_CELL, ZA_SURFACE, cf_desc, grib2_desc,               &
         & ldims=(/nproma,nblks_c/),                                              &
         & lcontainer=.TRUE., lrestart=.FALSE., loutput=.FALSE.,                  &
         & in_group=groups("land_vars","dwd_fg_sfc_vars","mode_dwd_fg_in",        &
         &                 "mode_iau_fg_in", "opt_fg_vars",                       &
         &                 "mode_combined_in","mode_cosmo_in","mode_iniana"),     &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%wliq_sn)

    ! & p_nix_state%wliq_sn_t(nproma,nblks_c,ntiles_total)
    cf_desc    = t_cf_var('wliq_sn_t', '-', 'nix - bulk_liquid water content', datatype_flt)
    grib2_desc = grib2_var(0, 1, 210, DATATYPE_PACK_VAR, GRID_UNSTRUCTURED, GRID_CELL)
    CALL add_var( nix_list, 'wliq_sn_t', p_nix_state%wliq_sn_t,            &
         & GRID_UNSTRUCTURED_CELL, ZA_SNOW, cf_desc, grib2_desc,           &
         & in_group=groups("iau_restore_vars", "land_tile_vars", "dwd_fg_sfc_vars_t"), &
         & ldims=(/nproma,nblks_c,ntiles_total/),                          &
         & lcontainer=.TRUE., lrestart=.FALSE., loutput=.FALSE.,           &
         & lopenacc = .TRUE. )
       __acc_attach(p_nix_state%wliq_sn_t)

       ! fill the separate variables belonging to the container wliq_sn_t
       ALLOCATE(p_nix_state%wliq_sn_ptr(ntiles_total))
       DO jsfc = 1,ntiles_total
         NULLIFY(p_nix_state%wliq_sn_ptr(jsfc)%p_2d, p_nix_state%wliq_sn_ptr(jsfc)%p_3d)
         WRITE(csfc,'(i2)') jsfc
         CALL add_ref( nix_list, 'wliq_sn_t',                                            &
              & 'wliq_sn_t_'//TRIM(ADJUSTL(csfc)),                                       &
              & p_nix_state%wliq_sn_ptr(jsfc)%p_2d,                                      &
              & GRID_UNSTRUCTURED_CELL, ZA_SURFACE,                                      &
              & t_cf_var('wliq_sn_t_'//csfc, '', '', datatype_flt),                      &
              & grib2_var(0, 1, 210, DATATYPE_PACK_VAR, GRID_UNSTRUCTURED, GRID_CELL),   &
              & ref_idx=jsfc,                                                            &
              & ldims=(/nproma,nblks_c/), lrestart=.TRUE.,                               &
              & var_class=CLASS_TILE_LAND,                                               &
              & in_group=groups("land_tile_vars","dwd_fg_sfc_vars_t")  )
       ENDDO


  END SUBROUTINE new_nix_list

END MODULE mo_nix_state
