! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!> Swiss snow cover scheme NIX (i.e. latin for snow)
!  Module: Type definition for the Swiss the multi-layer snow cover scheme NIX

MODULE mo_nix_types

  USE mo_kind,                    ONLY: wp
  USE mo_impl_constants,          ONLY: MAX_CHAR_LENGTH
  USE mo_exception,               ONLY: finish, message_text
  USE mo_fortran_tools,           ONLY: t_ptr_2d3d, t_ptr_i2d3d
  USE mo_nix_config,              ONLY: nlev_sn
  USE mo_nix_constants,           ONLY: nix_glacier_baselayer

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: t_nix                  ! > global state vector for NIX
  PUBLIC :: t_nix_t                ! > local/helper state vector for NIX
  PUBLIC :: nix_state_t_is_glacier ! > helper function to determine if NIX point is a glacier
  PUBLIC :: nix_state_copy_in      ! > helper function to copy from global state to local state
  PUBLIC :: nix_state_copy_in_safe ! > wrapper for nix_state_copy_in with safe-guard against out-of-bound memory access
  PUBLIC :: nix_state_copy_out     ! > helper function to copy from local state to global state
  PUBLIC :: nix_state_copy         ! > helper function to copy p_nix_state between two tiles
  PUBLIC :: nix_state_reset        ! > helper function to reset the NIX snow state
  PUBLIC :: nix_state_scale        ! > helper function to scale the NIX snow state
  PUBLIC :: nix_state_combine      ! > helper function to combine two NIX snow states


  ! Local NIX variables state vector
  TYPE t_nix_t

  ! a) fields used to save the current state of prognostic variables
    REAL(wp), ALLOCATABLE         ::   &
!
    ! Main prognostic variables describing the state of the snow cover - Note: These are also input/output therefore  mandatory
    &  t_sn_t         (:,:)     , & ! snow element temperature  (nproma,nlev,nblks_c,ntiles)           [ K ]
    &  t_sn_n_t       (:,:)     , & ! snow nodal temperature    (nproma,nlev+1,nblks_c,ntiles)         [ K ]
    &  theta_i_sn_t   (:,:)     , & ! volumetric ice content                                           [ - ]
    &  theta_w_sn_t   (:,:)     , & ! volumetric water content                                         [ - ]
    &  age_sn_t       (:,:)     , & ! layer age                                                        [ s ]
    &  dzm_sn_t       (:,:)     , & ! snow layer thickness                                             [ m ]
    &  swflx_sn_abs_t (:,:)     , & ! short wave radiation - absorbed                                  [ W/m**2 ]
    &  theta_i_old    (:,:)         ! helper variable: backup of theta_i_sn_t during time stepping     [ - ]

    REAL(wp), ALLOCATABLE         ::   &
    &  hn_sn_t        (:)       , & ! new snow amounts - without settling                              [ m ]
    ! NIX specific fluxes and related variables
    &  t_sn_sfc_t     (:)       , & ! snow surface temperature                                         [ K ]
    &  alpha_sn_t     (:)       , & ! surface albedo (snow)                                            [ - ]
    &  shflx_sn_t     (:)       , & ! turbulent sensible heat flux                                     [ W/m**2 ]
    &  lhflx_sn_t     (:)       , & ! turbulent latent heat flux                                       [ W/m**2 ]
    &  qhflx_sn_t     (:)       , & ! turbulent moisture flux                                          [ kg/m**2/s ]
    &  tch_sn_t       (:)       , & ! transfer coefficient                                             [ - ]
    &  dq_sn_t        (:)       , & ! helper variable for TERRA: specific humidity difference atmosphere/surface  [kg/kg]                                               [ - ]

    ! Additional fields
    &  swe_sn_t       (:)       , & ! snow water equivalent                                            [ m ]
    &  wliq_sn_t      (:)       , & ! bulk liquid water content                                        [ m ]
    &  runoff_sn_t    (:)           ! total melt runoff                                                [ kg/m2 ]

    INTEGER, ALLOCATABLE          ::     &
       top_sn_t       (:)           ! index of the first (top) snow layer                              [ - ]


    CONTAINS

    PROCEDURE :: allocate          => nix_state_t_allocate
    PROCEDURE :: deallocate        => nix_state_t_deallocate
    PROCEDURE :: reset             => nix_state_t_reset
    PROCEDURE :: update_device     => nix_state_t_update_device
    PROCEDURE :: update_host       => nix_state_t_update_host
    PROCEDURE :: is_glacier        => nix_state_t_is_glacier

  END TYPE t_nix_t


  ! Global NIX variables state vector
  TYPE t_nix

  ! a) fields used to save the current state of prognostic variables
    REAL(wp), POINTER, CONTIGUOUS :: &
!
    ! Main prognostic variables describing the state of the snow cover - Note: These are also input/output therefore  mandatory
!
    &  t_sn_n         (:,:,:)       , & ! weighted snow nodal temperature (nproma,nlev,nblks_c)            [ K ]
    &  t_sn_n_t       (:,:,:,:)     , & ! snow nodal temperature    (nproma,nlev,nblks_c,ntiles)           [ K ]
!
    &  theta_i_sn     (:,:,:)       , & ! weighted volumetric ice content                                  [ - ]
    &  theta_i_sn_t   (:,:,:,:)     , & ! volumetric ice content                                           [ - ]
!
    &  theta_w_sn     (:,:,:)       , & ! weighted volumetric water content                                [ - ]
    &  theta_w_sn_t   (:,:,:,:)     , & ! volumetric water content                                         [ - ]
!
    &  dzm_sn         (:,:,:)       , & ! weighted snow layer thickness                                    [ m ]
    &  dzm_sn_t       (:,:,:,:)     , & ! snow layer thickness                                             [ m ]
!
    &  age_sn         (:,:,:)       , & ! weighted snow layer age                                          [ s ]
    &  age_sn_t       (:,:,:,:)     , & ! snow layer age                                                   [ s ]
!
    &  hn_sn          (:,:)         , & ! weigthed new snow amounts - without settling                     [ m ]
    &  hn_sn_t        (:,:,:)       , & ! new snow amounts - without settling                              [ m ]
!
    &  alpha_sn_t     (:,:,:)       , & ! surface albedo (snow)                                            [ - ]
!
    ! Additional fields
    &  wliq_sn        (:,:)         , & ! weighted bulk liquid water content                               [ m ]
    &  wliq_sn_t      (:,:,:)           ! bulk liquid water content                                        [ m ]

    INTEGER, POINTER, CONTIGUOUS ::               &
       top_sn         (:,:)         , & ! weighted index of first (top) snow layer                         [ - ]
       top_sn_t       (:,:,:)           ! index of the first (top) snow layer                              [ - ]

    ! 3D fields on tiles for output
    TYPE(t_ptr_2d3d),  ALLOCATABLE :: t_sn_n_ptr(:)
    TYPE(t_ptr_2d3d),  ALLOCATABLE :: theta_i_sn_ptr(:)
    TYPE(t_ptr_2d3d),  ALLOCATABLE :: theta_w_sn_ptr(:)
    TYPE(t_ptr_2d3d),  ALLOCATABLE :: dzm_sn_ptr(:)
    TYPE(t_ptr_2d3d),  ALLOCATABLE :: age_sn_ptr(:)

    ! 2D fields on tiles for output
    TYPE(t_ptr_2d3d),  ALLOCATABLE :: hn_sn_ptr(:)
    TYPE(t_ptr_2d3d),  ALLOCATABLE :: alpha_sn_ptr(:)
    TYPE(t_ptr_2d3d),  ALLOCATABLE :: wliq_sn_ptr(:)
    TYPE(t_ptr_i2d3d), ALLOCATABLE :: top_sn_ptr(:)


    CONTAINS

  END TYPE t_nix

CONTAINS

  SUBROUTINE nix_state_t_allocate(this, nproma)

    CLASS(t_nix_t), INTENT(INOUT) :: this
    INTEGER, INTENT(IN) :: nproma

    ALLOCATE(this%t_sn_t(nproma, nlev_sn), SOURCE=0._wp)
    ALLOCATE(this%t_sn_n_t(nproma, nlev_sn+1), SOURCE=0._wp)
    ALLOCATE(this%theta_i_sn_t(nproma, nlev_sn), SOURCE=0._wp)
    ALLOCATE(this%theta_w_sn_t(nproma, nlev_sn), SOURCE=0._wp)
    ALLOCATE(this%dzm_sn_t(nproma, nlev_sn), SOURCE=0._wp)
    ALLOCATE(this%age_sn_t(nproma, nlev_sn), SOURCE=0._wp)
    ALLOCATE(this%swflx_sn_abs_t(nproma, nlev_sn), SOURCE=0._wp)
    ALLOCATE(this%theta_i_old(nproma, nlev_sn), SOURCE=0._wp)
    ALLOCATE(this%hn_sn_t(nproma), SOURCE=0._wp)
    ALLOCATE(this%t_sn_sfc_t(nproma), SOURCE=0._wp)
    ALLOCATE(this%alpha_sn_t(nproma), SOURCE=0._wp)
    ALLOCATE(this%shflx_sn_t(nproma), SOURCE=0._wp)
    ALLOCATE(this%lhflx_sn_t(nproma), SOURCE=0._wp)
    ALLOCATE(this%qhflx_sn_t(nproma), SOURCE=0._wp)
    ALLOCATE(this%tch_sn_t(nproma), SOURCE=0._wp)
    ALLOCATE(this%dq_sn_t(nproma), SOURCE=0._wp)
    ALLOCATE(this%swe_sn_t(nproma), SOURCE=0._wp)
    ALLOCATE(this%wliq_sn_t(nproma), SOURCE=0._wp)
    ALLOCATE(this%runoff_sn_t(nproma), SOURCE=0._wp)
    ALLOCATE(this%top_sn_t(nproma), SOURCE=0)

  END SUBROUTINE nix_state_t_allocate


  SUBROUTINE nix_state_t_deallocate(this)

    CLASS(t_nix_t), INTENT(INOUT) :: this

    DEALLOCATE(this%t_sn_t)
    DEALLOCATE(this%t_sn_n_t)
    DEALLOCATE(this%theta_i_sn_t)
    DEALLOCATE(this%theta_w_sn_t)
    DEALLOCATE(this%dzm_sn_t)
    DEALLOCATE(this%age_sn_t)
    DEALLOCATE(this%swflx_sn_abs_t)
    DEALLOCATE(this%theta_i_old)
    DEALLOCATE(this%hn_sn_t)
    DEALLOCATE(this%t_sn_sfc_t)
    DEALLOCATE(this%alpha_sn_t)
    DEALLOCATE(this%shflx_sn_t)
    DEALLOCATE(this%lhflx_sn_t)
    DEALLOCATE(this%qhflx_sn_t)
    DEALLOCATE(this%tch_sn_t)
    DEALLOCATE(this%dq_sn_t)
    DEALLOCATE(this%swe_sn_t)
    DEALLOCATE(this%wliq_sn_t)
    DEALLOCATE(this%runoff_sn_t)
    DEALLOCATE(this%top_sn_t)

  END SUBROUTINE nix_state_t_deallocate


  SUBROUTINE nix_state_t_reset(this, idx, t_surf)

    CLASS(t_nix_t), INTENT(INOUT) :: this
    INTEGER, INTENT(IN)           :: idx
    REAL(kind=wp), INTENT(IN)     :: t_surf ! ground surface temperature to assign to the lowest node [K]

    ! Local variables
    LOGICAL, PARAMETER            :: full_reset = .FALSE.

    IF (full_reset) THEN
      this%t_sn_n_t(idx,:)       = 0.0_wp
      this%dzm_sn_t(idx,:)       = 0.0_wp
      this%theta_w_sn_t(idx,:)   = 0.0_wp
      this%theta_i_sn_t(idx,:)   = 0.0_wp
      this%t_sn_t(idx,:)         = 0.0_wp
      this%swflx_sn_abs_t(idx,:) = 0.0_wp
      this%age_sn_t(idx,:)       = 0.0_wp
    ENDIF

    ! Reset top layer
    this%top_sn_t(idx)         = 0

    ! 2D fields
    this%hn_sn_t(idx)          = 0.0_wp
    this%alpha_sn_t(idx)       = 0.0_wp
    this%shflx_sn_t(idx)       = 0.0_wp
    this%lhflx_sn_t(idx)       = 0.0_wp
    this%qhflx_sn_t(idx)       = 0.0_wp
    this%tch_sn_t(idx)         = 0.0_wp
    this%swe_sn_t(idx)         = 0.0_wp
    this%wliq_sn_t(idx)        = 0.0_wp
    this%runoff_sn_t(idx)      = 0.0_wp
    this%t_sn_sfc_t(idx)       = 0.0_wp

    ! For robustness, make sure the NIX state has a defined surface temperature
    this%t_sn_n_t(idx,1)       = t_surf
    this%t_sn_sfc_t(idx)       = this%t_sn_n_t(idx,1)

  END SUBROUTINE nix_state_t_reset


  SUBROUTINE nix_state_t_update_host(this, acc_async_queue)

    CLASS(t_nix_t), INTENT(INOUT) :: this
    INTEGER, INTENT(IN) :: acc_async_queue

    !$ACC WAIT(acc_async_queue)

    !$ACC UPDATE HOST(this%t_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%t_sn_n_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%theta_i_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%theta_w_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%dzm_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%swflx_sn_abs_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%theta_i_old) ASYNC(acc_async_queue)

    !$ACC UPDATE HOST(this%hn_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%t_sn_sfc_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%alpha_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%shflx_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%lhflx_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%qhflx_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%tch_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%dq_sn_t) ASYNC(acc_async_queue)

    !$ACC UPDATE HOST(this%swe_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%wliq_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%runoff_sn_t) ASYNC(acc_async_queue)

    !$ACC UPDATE HOST(this%top_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE HOST(this%age_sn_t) ASYNC(acc_async_queue)

    !$ACC WAIT(acc_async_queue)

  END SUBROUTINE nix_state_t_update_host


  SUBROUTINE nix_state_t_update_device(this, acc_async_queue)

    CLASS(t_nix_t), INTENT(INOUT) :: this
    INTEGER, INTENT(IN) :: acc_async_queue

    !$ACC WAIT(acc_async_queue)

    !$ACC UPDATE DEVICE(this%t_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%t_sn_n_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%theta_i_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%theta_w_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%dzm_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%swflx_sn_abs_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%theta_i_old) ASYNC(acc_async_queue)

    !$ACC UPDATE DEVICE(this%hn_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%t_sn_sfc_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%alpha_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%shflx_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%lhflx_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%qhflx_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%tch_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%dq_sn_t) ASYNC(acc_async_queue)

    !$ACC UPDATE DEVICE(this%swe_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%wliq_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%runoff_sn_t) ASYNC(acc_async_queue)

    !$ACC UPDATE DEVICE(this%top_sn_t) ASYNC(acc_async_queue)
    !$ACC UPDATE DEVICE(this%age_sn_t) ASYNC(acc_async_queue)

    !$ACC WAIT(acc_async_queue)

  END SUBROUTINE nix_state_t_update_device


  ! Check if the index is a glacier: we use a 90% tolerance to test on the glacier values, in case of melt, sublimation, etc.
  PURE FUNCTION nix_state_t_is_glacier(this, i) RESULT (is_glacier)

    !$ACC ROUTINE SEQ

    CLASS(t_nix_t), INTENT(IN)    :: this

    INTEGER, INTENT(IN)           :: i           !< i index

    LOGICAL                       :: is_glacier  !< return value

    is_glacier = .FALSE.
    IF (this%top_sn_t(i) .GE. 1) THEN
      IF(this%theta_i_sn_t(i,1) .GT. 0.9_wp .AND. this%dzm_sn_t(i,1) .GT. 0.9_wp * nix_glacier_baselayer) THEN
        is_glacier = .TRUE.
      ENDIF
    ENDIF

  END FUNCTION nix_state_t_is_glacier


  SUBROUTINE nix_state_copy_in(nix_state_t,p_nix_state,ic,jc,jb,isubs)

    !$ACC ROUTINE SEQ

    CLASS(t_nix_t), INTENT(INOUT) :: nix_state_t
    CLASS(t_nix), INTENT(IN)      :: p_nix_state

    INTEGER, INTENT(IN)           :: ic,    & !< ic index
                                     jc,    & !< jc index
                                     jb,    & !< jb index
                                     isubs    !< Tile

    ! Local variables
    INTEGER :: jk

    !$ACC LOOP SEQ
    DO jk = 1, p_nix_state%top_sn_t(jc,jb,isubs)
      ! Copy global state
      nix_state_t%t_sn_n_t(ic,jk)        = p_nix_state%t_sn_n_t(jc,jk,jb,isubs)
      nix_state_t%theta_i_sn_t(ic,jk)    = p_nix_state%theta_i_sn_t(jc,jk,jb,isubs)
      nix_state_t%theta_w_sn_t(ic,jk)    = p_nix_state%theta_w_sn_t(jc,jk,jb,isubs)
      nix_state_t%dzm_sn_t(ic,jk)        = p_nix_state%dzm_sn_t(jc,jk,jb,isubs)
      nix_state_t%age_sn_t(ic,jk)        = p_nix_state%age_sn_t(jc,jk,jb,isubs)
      ! Setting fields that are not in global state
      nix_state_t%t_sn_t(ic,jk)          = .5 * (p_nix_state%t_sn_n_t(jc,jk+1,jb,isubs) + p_nix_state%t_sn_n_t(jc,jk,jb,isubs))
      nix_state_t%swflx_sn_abs_t(ic,jk)  = 0._wp
    ENDDO
    ! Copy global state
    nix_state_t%t_sn_n_t(ic,p_nix_state%top_sn_t(jc,jb,isubs)+1) = &
      p_nix_state%t_sn_n_t(jc,p_nix_state%top_sn_t(jc,jb,isubs)+1,jb,isubs)

    nix_state_t%hn_sn_t(ic)            = p_nix_state%hn_sn_t(jc,jb,isubs)
    nix_state_t%top_sn_t(ic)           = p_nix_state%top_sn_t(jc,jb,isubs)
    nix_state_t%alpha_sn_t(ic)         = p_nix_state%alpha_sn_t(jc,jb,isubs)
    nix_state_t%wliq_sn_t(ic)          = p_nix_state%wliq_sn_t(jc,jb,isubs)

    ! Setting fields that are not in global state
    nix_state_t%t_sn_sfc_t(ic)         = nix_state_t%t_sn_n_t(ic,nix_state_t%top_sn_t(ic)+1)
    nix_state_t%shflx_sn_t(ic)         = 0._wp
    nix_state_t%lhflx_sn_t(ic)         = 0._wp
    nix_state_t%tch_sn_t(ic)           = 0._wp
    nix_state_t%swe_sn_t(ic)           = 0._wp
    nix_state_t%runoff_sn_t(ic)        = 0._wp

  END SUBROUTINE nix_state_copy_in


  SUBROUTINE nix_state_copy_in_safe(nix_state_t,p_nix_state,ic,jc,jb,isubs)

    CLASS(t_nix_t), INTENT(INOUT) :: nix_state_t
    CLASS(t_nix), INTENT(IN)      :: p_nix_state

    INTEGER, INTENT(IN)           :: ic,    & !< ic index
                                     jc,    & !< jc index
                                     jb,    & !< jb index
                                     isubs    !< Tile

    CHARACTER(len=MAX_CHAR_LENGTH), PARAMETER ::  &
      &  routine = 'mo_nix_types:nix_state_copy_in_safe'

    IF (p_nix_state%top_sn_t(jc,jb,isubs) > nlev_sn) THEN
      WRITE (message_text,'(A,I0,A,I0,A)') "Number of layers in NIX initial conditions (",  &
                                            p_nix_state%top_sn_t(jc,jb,isubs), &
                                            ") exceeds configured number of layers (", &
                                            nlev_sn, ")"
      CALL finish(TRIM(routine), message_text)
    ENDIF

    ! When safety-check passes, route call to regular nix_state_copy_in:
    CALL nix_state_copy_in(nix_state_t,p_nix_state,ic,jc,jb,isubs)

  END SUBROUTINE nix_state_copy_in_safe


  SUBROUTINE nix_state_copy_out(p_nix_state,nix_state_t,ic,jc,jb,isubs)

    !$ACC ROUTINE SEQ

    CLASS(t_nix), INTENT(INOUT)   :: p_nix_state
    CLASS(t_nix_t), INTENT(IN)    :: nix_state_t

    INTEGER, INTENT(IN)           :: ic,    & !< ic index
                                     jc,    & !< jc index
                                     jb,    & !< jb index
                                     isubs    !< Tile

    ! Local variables
    INTEGER :: jk

    !$ACC LOOP SEQ
    DO jk = 1, nix_state_t%top_sn_t(ic)
      p_nix_state%t_sn_n_t(jc,jk,jb,isubs)       = nix_state_t%t_sn_n_t(ic,jk)
      p_nix_state%theta_i_sn_t(jc,jk,jb,isubs)   = nix_state_t%theta_i_sn_t(ic,jk)
      p_nix_state%theta_w_sn_t(jc,jk,jb,isubs)   = nix_state_t%theta_w_sn_t(ic,jk)
      p_nix_state%dzm_sn_t(jc,jk,jb,isubs)       = nix_state_t%dzm_sn_t(ic,jk)
      p_nix_state%age_sn_t(jc,jk,jb,isubs)       = nix_state_t%age_sn_t(ic,jk)
    ENDDO
    p_nix_state%t_sn_n_t(jc,nix_state_t%top_sn_t(ic)+1,jb,isubs)  = nix_state_t%t_sn_n_t(ic,nix_state_t%top_sn_t(ic)+1)
    p_nix_state%hn_sn_t(jc,jb,isubs)          = nix_state_t%hn_sn_t(ic)
    p_nix_state%top_sn_t(jc,jb,isubs)         = nix_state_t%top_sn_t(ic)
    p_nix_state%alpha_sn_t(jc,jb,isubs)       = nix_state_t%alpha_sn_t(ic)
    p_nix_state%wliq_sn_t(jc,jb,isubs)        = nix_state_t%wliq_sn_t(ic)

  END SUBROUTINE nix_state_copy_out


  SUBROUTINE nix_state_copy(p_nix_state,jc,jb,is1,is2)

    !$ACC ROUTINE SEQ

    CLASS(t_nix), INTENT(INOUT)   :: p_nix_state

    INTEGER, INTENT(IN)           :: jc,    & !< jc index
                                     jb,    & !< jb index
                                     is1,   & !< Destination tile
                                     is2      !< Source tile

    ! Local variables
    INTEGER :: jk

    !$ACC LOOP SEQ
    DO jk = 1, p_nix_state%top_sn_t(jc,jb,is2)
      p_nix_state%t_sn_n_t(jc,jk,jb,is1)       = p_nix_state%t_sn_n_t(jc,jk,jb,is2)
      p_nix_state%theta_i_sn_t(jc,jk,jb,is1)   = p_nix_state%theta_i_sn_t(jc,jk,jb,is2)
      p_nix_state%theta_w_sn_t(jc,jk,jb,is1)   = p_nix_state%theta_w_sn_t(jc,jk,jb,is2)
      p_nix_state%dzm_sn_t(jc,jk,jb,is1)       = p_nix_state%dzm_sn_t(jc,jk,jb,is2)
      p_nix_state%age_sn_t(jc,jk,jb,is1)       = p_nix_state%age_sn_t(jc,jk,jb,is2)
    ENDDO
    p_nix_state%t_sn_n_t(jc,p_nix_state%top_sn_t(jc,jb,is2)+1,jb,is1) = &
      p_nix_state%t_sn_n_t(jc,p_nix_state%top_sn_t(jc,jb,is2)+1,jb,is2)

    p_nix_state%hn_sn_t(jc,jb,is1)          = p_nix_state%hn_sn_t(jc,jb,is2)
    p_nix_state%top_sn_t(jc,jb,is1)         = p_nix_state%top_sn_t(jc,jb,is2)
    p_nix_state%alpha_sn_t(jc,jb,is1)       = p_nix_state%alpha_sn_t(jc,jb,is2)
    p_nix_state%wliq_sn_t(jc,jb,is1)        = p_nix_state%wliq_sn_t(jc,jb,is2)

  END SUBROUTINE nix_state_copy


SUBROUTINE nix_state_reset(nix_state_t, jc, jb, isubs, t_surf)

    !$ACC ROUTINE SEQ

    CLASS(t_nix), INTENT(INOUT)   :: nix_state_t
    INTEGER, INTENT(IN)           :: jc,    & !< jc index
                                     jb,    & !< jb index
                                     isubs    !< Tile
    REAL(kind=wp), INTENT(IN)     :: t_surf   ! ground surface temperature to assign to the lowest node [K]

    ! Local variables
    LOGICAL, PARAMETER            :: full_reset = .FALSE.

    IF (full_reset) THEN
      nix_state_t%t_sn_n_t(jc,:,jb,isubs)       = 0.0_wp
      nix_state_t%theta_i_sn_t(jc,:,jb,isubs)   = 0.0_wp
      nix_state_t%theta_w_sn_t(jc,:,jb,isubs)   = 0.0_wp

      nix_state_t%dzm_sn_t(jc,:,jb,isubs)       = 0.0_wp
      nix_state_t%age_sn_t(jc,:,jb,isubs)       = 0.0_wp
    ENDIF

    ! Reset top layer
    nix_state_t%top_sn_t(jc,jb,isubs)         = 0

    ! 2D fields
    nix_state_t%hn_sn_t(jc,jb,isubs)          = 0.0_wp
    nix_state_t%alpha_sn_t(jc,jb,isubs)       = 0.0_wp
    nix_state_t%wliq_sn_t(jc,jb,isubs)        = 0.0_wp

    ! For robustness, make sure the NIX state has a defined surface temperature
    nix_state_t%t_sn_n_t(jc,1,jb,isubs)       = t_surf

  END SUBROUTINE nix_state_reset


  SUBROUTINE nix_state_scale(nix_state_t,jc,jb,isub,f)

    !$ACC ROUTINE SEQ

    CLASS(t_nix), INTENT(INOUT)   :: nix_state_t

    INTEGER, INTENT(IN)           :: jc,    & !< jc index
                                     jb,    & !< jb index
                                     isub     !< Tile

    REAL(kind=wp), INTENT(IN)     :: f        !< Scaling factor

    ! Local variables
    INTEGER :: jk


    !$ACC LOOP SEQ
    DO jk = 1, nix_state_t%top_sn_t(jc,jb,isub)

      nix_state_t%dzm_sn_t(jc,jk,jb,isub) = nix_state_t%dzm_sn_t(jc,jk,jb,isub) * f

    ENDDO

    nix_state_t%hn_sn_t(jc,jb,isub)     = nix_state_t%hn_sn_t(jc,jb,isub) * f
    nix_state_t%wliq_sn_t(jc,jb,isub)   = nix_state_t%wliq_sn_t(jc,jb,isub) * f

  END SUBROUTINE nix_state_scale


  SUBROUTINE nix_state_combine(p_nix_state,jc,jb,isubs,isubs_snow,t_surf_isubs,frac_sv,frac_snow_sv,frac_snow_new)

    !$ACC ROUTINE SEQ

    CLASS(t_nix), INTENT(INOUT)   :: p_nix_state

    INTEGER, INTENT(IN)           :: jc,            & !< jc index
                                     jb,            & !< jb index
                                     isubs,         & !< Destination tile
                                     isubs_snow       !< Source tile

    REAL(KIND=wp), INTENT(IN)     :: t_surf_isubs,  & !< ground surface temperature to assign to the lowest node of the snow-free tile [K]
                                     frac_sv,       & !< previous snow-free fraction
                                     frac_snow_sv,  & !< previous snow-tile fraction
                                     frac_snow_new    !< new snow-tile fraction

    ! Local variables
    INTEGER :: jk, jk1, jk2
    REAL(kind=wp) :: tmp1, tmp2, tmp3, &
                     fact1, fact2


    jk1 = p_nix_state%top_sn_t(jc,jb,isubs)
    jk2 = p_nix_state%top_sn_t(jc,jb,isubs_snow)
    p_nix_state%top_sn_t(jc,jb,isubs_snow) = MAX(jk1, jk2)

    fact1=frac_sv/frac_snow_new
    fact2=frac_snow_sv/frac_snow_new

    !$ACC LOOP SEQ PRIVATE(tmp1, tmp2, tmp3)
    DO jk=p_nix_state%top_sn_t(jc,jb,isubs_snow),1,-1
      ! Scale the volumetric ice and water content to mass equivalents
      IF (jk1 .GE. 1) THEN
        p_nix_state%theta_i_sn_t(jc,jk1,jb,isubs)      = p_nix_state%theta_i_sn_t(jc,jk1,jb,isubs) &
                                                           * p_nix_state%dzm_sn_t(jc,jk1,jb,isubs)
        p_nix_state%theta_w_sn_t(jc,jk1,jb,isubs)      = p_nix_state%theta_w_sn_t(jc,jk1,jb,isubs) &
                                                           * p_nix_state%dzm_sn_t(jc,jk1,jb,isubs)
      ENDIF
      IF (jk2 .GE. 1) THEN
        p_nix_state%theta_i_sn_t(jc,jk2,jb,isubs_snow) = p_nix_state%theta_i_sn_t(jc,jk2,jb,isubs_snow) &
                                                           * p_nix_state%dzm_sn_t(jc,jk2,jb,isubs_snow)
        p_nix_state%theta_w_sn_t(jc,jk2,jb,isubs_snow) = p_nix_state%theta_w_sn_t(jc,jk2,jb,isubs_snow) &
                                                           * p_nix_state%dzm_sn_t(jc,jk2,jb,isubs_snow)
      ENDIF
      tmp1 = 0._wp
      tmp2 = 0._wp
      tmp3 = 0._wp
      IF (jk1 .GE. 1) THEN
        ! Scale and combine the layer depths
        tmp1 = p_nix_state%dzm_sn_t(jc,jk1,jb,isubs) * fact1
        ! Scale and combine the masses
        tmp2 = p_nix_state%theta_i_sn_t(jc,jk1,jb,isubs) * fact1
        tmp3 = p_nix_state%theta_w_sn_t(jc,jk1,jb,isubs) * fact1
      ENDIF
      IF (jk2 .GE. 1) THEN
        ! Scale and combine the layer depths
        tmp1 = tmp1 + p_nix_state%dzm_sn_t(jc,jk2,jb,isubs_snow) * fact2
        ! Scale and combine the masses
        tmp2 = tmp2 + p_nix_state%theta_i_sn_t(jc,jk2,jb,isubs_snow) * fact2
        tmp3 = tmp3 + p_nix_state%theta_w_sn_t(jc,jk2,jb,isubs_snow) * fact2
      ENDIF
      p_nix_state%dzm_sn_t(jc,jk,jb,isubs_snow) = tmp1
      ! Scale and combine the masses
      p_nix_state%theta_i_sn_t(jc,jk,jb,isubs_snow) = tmp2 / tmp1
      p_nix_state%theta_w_sn_t(jc,jk,jb,isubs_snow) = tmp3 / tmp1
      ! If we now get more layers in the isubs_snow tile than there were previously, set properties equal to the isubs tile
      IF (jk2 .LT. 1) THEN
        p_nix_state%t_sn_n_t(jc,jk,jb,isubs_snow)       = p_nix_state%t_sn_n_t(jc,jk1,jb,isubs)
        p_nix_state%t_sn_n_t(jc,jk+1,jb,isubs_snow)     = p_nix_state%t_sn_n_t(jc,jk1+1,jb,isubs)
        p_nix_state%age_sn_t(jc,jk,jb,isubs_snow)       = p_nix_state%age_sn_t(jc,jk1,jb,isubs)
      ENDIF
      jk1 = jk1 - 1
      jk2 = jk2 - 1
    END DO
    p_nix_state%hn_sn_t(jc,jb,isubs_snow) = ( p_nix_state%hn_sn_t(jc,jb,isubs_snow) * frac_snow_sv &
      + p_nix_state%hn_sn_t(jc,jb,isubs) * frac_sv ) / frac_snow_new
    p_nix_state%wliq_sn_t(jc,jb,isubs_snow) = ( p_nix_state%wliq_sn_t(jc,jb,isubs_snow) * frac_snow_sv &
      + p_nix_state%wliq_sn_t(jc,jb,isubs) * frac_sv ) / frac_snow_new

    ! The snow-free tile layers must be reset
    CALL nix_state_reset(p_nix_state,jc,jb,isubs,t_surf=t_surf_isubs)

  END SUBROUTINE nix_state_combine

END MODULE mo_nix_types
