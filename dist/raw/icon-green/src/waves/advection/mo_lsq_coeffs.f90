! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Routine for computing the SVD-based Moore-Penrose pseudoinverse A^{+}, which can be used
! to solve overdetermined linear systems Ax=b in the least-squares sense via x=A^{+}b.

MODULE mo_lsq_coeffs

  USE mo_kind,                     ONLY: wp
  USE mo_exception,                ONLY: finish, message_text, message
  USE mo_impl_constants,           ONLY: SUCCESS, min_rlcell_int
  USE mo_model_domain,             ONLY: t_patch
  USE mo_loopindices,              ONLY: get_indices_c
  USE mo_math_constants,           ONLY: dbl_eps
  USE mo_math_types,               ONLY: t_geographical_coordinates
  USE mo_math_utilities,           ONLY: gnomonic_proj
  USE mo_fortran_tools,            ONLY: init
  USE mo_parallel_config,          ONLY: nproma
  USE mo_grid_config,              ONLY: grid_sphere_radius
  USE mo_sync,                     ONLY: SYNC_C, sync_patch_array, global_sum

  IMPLICIT NONE

  PRIVATE

  PUBLIC :: svd_pseudoinverse_lin

  CHARACTER(LEN=*), PARAMETER :: modname = 'mo_lsq_coeffs'
CONTAINS

  !------------------------------------------------------------------------------------------------
  !> Compute SVD-based Moore-Penrose pseudoinverse for the weighted least-squares reconstruction
  !  of a cell-based linear polynomial.
  !
  !
  SUBROUTINE svd_pseudoinverse_lin(p_patch, rlstart, lsq_dim_c, lsq_dim_unk,        &
    &                              lsq_wgt_exp, geo_moments, stencil_size,          &
    &                              lsq_idx_c, lsq_blk_c, lsq_weights_c, lsq_pseudoinv)
    TYPE(t_patch), INTENT(IN   ) :: p_patch
    INTEGER,       INTENT(IN   ) :: rlstart
    INTEGER,       INTENT(IN   ) :: lsq_dim_c               ! maximum number of rows of the LSQ system
                                                            ! (maximum size of the compute stencil)
    INTEGER,       INTENT(IN   ) :: lsq_dim_unk             ! number of colums of the LSQ system
                                                            ! (number of unknowns)
    REAL(wp),      INTENT(IN   ) :: geo_moments(:,:,:)      ! geometric moments of cells
                                                            ! (nproma,nblks_c,9)
    INTEGER,       INTENT(IN   ) :: stencil_size(:,:)       ! local stencil size
                                                            ! (nproma,nblks_c)
    INTEGER,       INTENT(IN   ) :: lsq_idx_c(:,:,:)        ! line indices of cells in the compute stencil
    INTEGER,       INTENT(IN   ) :: lsq_blk_c(:,:,:)        ! block indices of cells in the compute stencil
                                                            ! (nproma,nblks_c,lsq_dim_c)
    INTEGER,       INTENT(IN   ) :: lsq_wgt_exp             ! least squares weighting exponent

    REAL(wp),      INTENT(INOUT) :: lsq_weights_c(:,:,:)    ! LSQ weights
                                                            ! (nproma,lsq_dim_c,nblks_c)
    REAL(wp),      INTENT(INOUT) :: lsq_pseudoinv(:,:,:,:)  ! Moore-Penrose Pseudoinverse
                                                            ! (nproma,lsq_dim_unk,lsq_dim_c,nblks_c)
    ! local
    INTEGER :: rlend
    INTEGER :: i_startblk, i_endblk
    INTEGER :: i_startidx, i_endidx
    INTEGER :: ncell                  ! local stencil size (number of cells)
    INTEGER :: ilc_s, ibc_s           ! stencil member cell line and block index
    INTEGER :: jc, jb, js, ju, jjk    ! loop indices
    INTEGER :: ist, icheck            ! status flag

    REAL(wp):: max_weight             ! maximum weight
    TYPE(t_geographical_coordinates):: & ! CV center geographical coordinates
      &  gc_cv
    TYPE(t_geographical_coordinates):: & ! geogr. center coordinates of stencil member
      &  gc_cell
    REAL(wp):: &                      ! cell center distance vector in cartesian coordinates
      &  z_dist_g(2)
    REAL(wp):: &                      ! cell center distance in cartesian system
      &  z_dist
    REAL(wp):: &                      ! geometric moments of the constrained LSQ system
      &  lsq_moments_hat(lsq_dim_c,lsq_dim_unk)
    REAL(wp):: &                      ! lsq design matrix
      &  z_lsq_mat_c(nproma,lsq_dim_c,lsq_dim_unk)
    REAL(wp):: &                      ! singular values of lsq design matrix A
      &  zs(lsq_dim_unk,nproma)       ! min(lsq_dim_c,lsq_dim_unk)
    REAL(wp):: &                      ! U matrix of SVD. Columns of U are the left singular vectors of A
      &  zu(lsq_dim_c,lsq_dim_c,nproma)
    REAL(wp) ::   &                   ! TRANSPOSE of V matrix of SVD. Columns of V are the right singular vectors of A.
      &  zv_t(lsq_dim_unk,lsq_dim_unk,nproma)
    INTEGER, PARAMETER  :: &          ! size of work array for SVD lapack routine
      &  lwork=10000
    REAL(wp) ::   &                   ! work array for SVD lapack routine
      &  zwork(lwork)
    INTEGER  ::   &                   ! work array for SVD lapack routine
      &  ziwork(8*MIN(lsq_dim_c,lsq_dim_unk))

    REAL(wp) :: tolfac                ! constant tolerance factor for singular value truncation
    REAL(wp) :: tol                   ! tolerance for singular value truncation
    REAL(wp) :: safety                ! additional safety factor O(10)
    REAL(wp) :: sigma_safe
    REAL(wp) :: &                     ! inverse of singular values
      &  sigma_inv(lsq_dim_unk,nproma)
    INTEGER :: &                      ! counts number of truncated singular values
      &  cnt(p_patch%nblks_c), tot_cnt, tot_cnt_loc

    CHARACTER(len=*), PARAMETER :: routine = modname//'::svd_pseudoinverse_lin'
  !----------------------------------------------------------------

    ! sanity checks
    IF (p_patch%geometry_info%cell_type /= 3) THEN
      CALL finish (routine, 'Invalid cell geometry. Algorithm expects triangular cells')
    ENDIF
    !
    IF (SIZE(lsq_weights_c,2) /= lsq_dim_c) THEN
      CALL finish (routine, 'Invalid size of array lsq_weights_c.')
    ENDIF
    !
    IF ( ANY((/SIZE(lsq_idx_c,3),SIZE(lsq_blk_c,3)/) /= lsq_dim_c) )  THEN
      CALL finish (routine, 'Invalid size of array lsq_idx_c or lsq_dim_c.')
    ENDIF
    !
    IF ( (SIZE(lsq_pseudoinv,2) /= lsq_dim_unk)  .OR.  &
      &  (SIZE(lsq_pseudoinv,3) /= lsq_dim_c) ) THEN
      CALL finish (routine, 'Invalid size of array lsq_pseudoinv.')
    ENDIF


    ! constant tolerance factor for singular value truncation
    safety = 10._wp
    tolfac = dbl_eps * max(SIZE(z_lsq_mat_c,2),SIZE(z_lsq_mat_c,3)) * safety

    rlend = min_rlcell_int

    i_startblk = p_patch%cells%start_block(rlstart)
    i_endblk   = p_patch%cells%end_block(rlend)


    cnt(:) = 0
!$OMP PARALLEL PRIVATE(zwork,ziwork)
    CALL init(lsq_weights_c(:,:,:),   lacc=.FALSE.)
    CALL init(lsq_pseudoinv(:,:,:,:), lacc=.FALSE.)
!$OMP BARRIER

!$OMP DO PRIVATE(jb,jc,js,ju,jjk,i_startidx,i_endidx,gc_cv,ncell,ilc_s,ibc_s,gc_cell,   &
!$OMP            z_dist_g,z_dist,lsq_moments_hat,max_weight,z_lsq_mat_c,ist,icheck,     &
!$OMP            zs,zu,zv_t,tol,sigma_safe,sigma_inv)
    DO jb = i_startblk,i_endblk
      CALL get_indices_c(p_patch, jb, i_startblk, i_endblk,  &
                         i_startidx, i_endidx, rlstart, rlend)

      DO jc = i_startidx,i_endidx

        IF(.NOT. p_patch%cells%decomp_info%owner_mask(jc,jb)) CYCLE

        ! get geographical coordinates of CV center
        gc_cv = p_patch%cells%center(jc,jb)

        ncell = stencil_size(jc,jb)
        DO js = 1,ncell
          !
          ! compute local coordinates in a coordinates system originating at the CV center
          ! for all cell centers of the compute stencil.

          ! get line and block index of stencil member
          ilc_s = lsq_idx_c(jc,jb,js)
          ibc_s = lsq_blk_c(jc,jb,js)

          ! get geogr. center coordinates of stencil member
          gc_cell = p_patch%cells%center(ilc_s,ibc_s)

          !
          ! Project center coordinates of stencil member onto a plane
          ! touching the sphere at the CV cell center. Hence, the CV center has the
          ! local coordinates (x,y)=(0,0).
          !
          CALL gnomonic_proj( gc_cv%lon, gc_cv%lat, gc_cell%lon, gc_cell%lat,  &! in
           &                  z_dist_g(1), z_dist_g(2) )                        ! out

          ! multiply with earth radius
          z_dist_g(1:2) = grid_sphere_radius * z_dist_g(1:2)

          !
          ! compute normalized weights for weighted least squares system.
          ! The closest cell circumcenter is assigned a weight of w=1.
          !
          z_dist = SQRT(DOT_PRODUCT(z_dist_g(1:2),z_dist_g(1:2)))
          ! weights for weighted least squares system
          lsq_weights_c(jc,js,jb)= 1._wp/(z_dist**lsq_wgt_exp)

          ! Calculate full moments lsq_moments_hat(ilc_s(js),ibc_s(js),ju)
          !
          ! Storage docu for x^ny^m:
          ! lsq_moments_hat(:,:,:,1) : \hat{x^1y^0}
          ! lsq_moments_hat(:,:,:,2) : \hat{x^0y^1}
          !
          lsq_moments_hat(js,1) = geo_moments(ilc_s,ibc_s,1) + z_dist_g(1)
          lsq_moments_hat(js,2) = geo_moments(ilc_s,ibc_s,2) + z_dist_g(2)
        ENDDO  !js
        !
        ! Normalization of weights
        !
        max_weight = MAXVAL(lsq_weights_c(jc,1:ncell,jb))
        lsq_weights_c(jc,1:ncell,jb) = lsq_weights_c(jc,1:ncell,jb)/max_weight

        !
        ! Construct LSQ design matrix A
        !
        z_lsq_mat_c(jc,:,:) = 0.0_wp

        ! loop over rows of lsq design matrix (cells in the stencil)
        DO js = 1,ncell
          ! loop over columns of lsq design matrix (number of unknowns)
          DO ju = 1,lsq_dim_unk
            z_lsq_mat_c(jc,js,ju) = lsq_weights_c(jc,js,jb)           &
             &    * (lsq_moments_hat(js,ju)-geo_moments(jc,jb,ju))
          ENDDO
        ENDDO
      ENDDO  !jc

      !
      ! Singular Value Decomposition (SVD) of least squares design matrix A
      ! !!! does not vectorize !!!
      ist = 0
      DO jc = i_startidx,i_endidx

        IF(.NOT. p_patch%cells%decomp_info%owner_mask(jc,jb)) CYCLE

!$OMP CRITICAL
        ! A = U * SIGMA * transpose(V)
        !
        ! z_lsq_mat_c : M x N least squares design matrix A            (IN)
        ! zu          : M x M orthogonal matrix U                      (OUT)
        ! zv_t        : N x N orthogonal matrix transpose(V)           (OUT)
        ! zs          : min(M,N) Singular values of A                  (OUT)
        ! zwork       : workspace(1,LWORK)                             (OUT)
        ! lwork       : 3*min(M,N)                                     (IN)
        !              + max(max(M,N),4*min(M,N)*min(M,N)+4*min(M,N))  (IN)
        ! iwork       : workspace(8*min(M,N))                          (IN)
        !
        ! Please note that keyword arguments have been omitted explicitly,
        ! as this would require an explicit interface for DGESDD.
        ! For clarity, the keyword arguments are provided as a comment.
        !
#ifdef __SINGLE_PRECISION
        CALL SGESDD('A',                 & !JOBZ  (in)
          &         lsq_dim_c,           & !M     (in)
          &         lsq_dim_unk,         & !N     (in)
          &         z_lsq_mat_c(jc,:,:), & !A     (inout) Note: destroyed on output
          &         lsq_dim_c,           & !LDA   (in)
          &         zs(:,jc),            & !S     (out)
          &         zu(:,:,jc),          & !U     (out)
          &         lsq_dim_c,           & !LDU   (in)
          &         zv_t(:,:,jc),        & !VT    (out)
          &         lsq_dim_unk,         & !LDVT  (in)
          &         zwork,               & !WORK  (out)
          &         lwork,               & !LWORK (in)
          &         ziwork,              & !IWORK (inout)
          &         icheck               ) !INFO  (out)
#else
        CALL DGESDD('A',                 & !JOBZ  (in)
          &         lsq_dim_c,           & !M     (in)
          &         lsq_dim_unk,         & !N     (in)
          &         z_lsq_mat_c(jc,:,:), & !A     (inout) Note: destroyed on output
          &         lsq_dim_c,           & !LDA   (in)
          &         zs(:,jc),            & !S     (out)
          &         zu(:,:,jc),          & !U     (out)
          &         lsq_dim_c,           & !LDU   (in)
          &         zv_t(:,:,jc),        & !VT    (out)
          &         lsq_dim_unk,         & !LDVT  (in)
          &         zwork,               & !WORK  (out)
          &         lwork,               & !LWORK (in)
          &         ziwork,              & !IWORK (inout)
          &         icheck               ) !INFO  (out)
#endif
        ist = ist + ABS(icheck)                    ! icheck can be positive, negative, or zero
!$OMP END CRITICAL

        ! compute inverse of singular values. Set inverse to zero, if the singular value
        ! falls below the following tolerance:
        tol = MAX(tolfac * MAXVAL(zs(:,jc)), dbl_eps)
        !
        DO jjk = 1,lsq_dim_unk

          sigma_safe = MAX(zs(jjk,jc),tol)
          sigma_inv(jjk,jc) = 1._wp/sigma_safe

          IF (zs(jjk,jc) <= tol) THEN
            ! get information on total number of truncations for debugging
            cnt(jb) = cnt(jb) + 1
            sigma_inv(jjk,jc) = 0._wp
          ENDIF
        ENDDO  !jjk
      ENDDO  !jc
      IF (ist /= SUCCESS) THEN
        CALL finish (routine, 'Singular Value Decomposition failed')
      ENDIF


      ! compute Moore-Penrose inverse via SVD
      ! INVERSE(A):: V * INVERSE(SIGMA) * TRANSPOSE(U) and store.
      ! Note that the ith column is multiplied with the ith weight
      ! in order to avoid the weighting of the r.h.s. during runtime.
      DO ju = 1,lsq_dim_unk
        DO js = 1,lsq_dim_c
          DO jjk = 1,lsq_dim_unk
            DO jc = i_startidx,i_endidx
              IF(.NOT. p_patch%cells%decomp_info%owner_mask(jc,jb)) CYCLE
                lsq_pseudoinv(jc,ju,js,jb) = lsq_pseudoinv(jc,ju,js,jb) &
                  &  + zv_t(jjk,ju,jc) * sigma_inv(jjk,jc) * zu(js,jjk,jc) &
                  &  * lsq_weights_c(jc,js,jb)
            ENDDO
          ENDDO
        ENDDO
      ENDDO

    ENDDO  !jb
!$OMP END DO
!$OMP END PARALLEL

    DO ju = 1,lsq_dim_unk
      DO js = 1,lsq_dim_c
        CALL sync_patch_array(SYNC_C,p_patch,lsq_pseudoinv(:,ju,js,:), lacc=.FALSE.)
      ENDDO
    ENDDO

    ! compute total number of inverse singular values that have been truncated:
    tot_cnt_loc = SUM(cnt)
    tot_cnt = global_sum(tot_cnt_loc)
    WRITE(message_text,'(a,i6)') 'Total number of truncated singular values:', tot_cnt
    CALL message(routine, message_text)

  END SUBROUTINE svd_pseudoinverse_lin

END MODULE mo_lsq_coeffs
