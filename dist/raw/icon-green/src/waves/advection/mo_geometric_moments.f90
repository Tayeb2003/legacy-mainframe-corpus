! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Routine for computing geometric moments up to third order
! for each cell of the triangular grid.
!
MODULE mo_geometric_moments

  USE mo_kind,                     ONLY: wp
  USE mo_exception,                ONLY: finish, message, message_text
  USE mo_math_constants,           ONLY: dbl_eps
  USE mo_impl_constants,           ONLY: min_rlcell_int
  USE mo_model_domain,             ONLY: t_patch
  USE mo_loopindices,              ONLY: get_indices_c
  USE mo_math_utilities,           ONLY: gnomonic_proj
  USE mo_math_types,               ONLY: t_geographical_coordinates, t_cartesian_coordinates
  USE mo_grid_geometry_info,       ONLY: is_planar_geometry
  USE mo_grid_config,              ONLY: grid_sphere_radius
  USE mo_grid_utilities,           ONLY: plane_closest_coordinates
  USE mo_sync,                     ONLY: SYNC_C, sync_patch_array
  USE mo_mpi,                      ONLY: get_my_mpi_work_id

  IMPLICIT NONE

  PRIVATE

  PUBLIC :: compute_geometric_moments

  CHARACTER(LEN=*), PARAMETER :: modname = 'mo_geometric_moments'
CONTAINS

  !------------------------------------------------------------------------------------------------
  !> Compute geometric moments of first-, second-, and third-order for every cell
  !! of the triangular grid.
  !! Calculations are performed in a local Cartesian coordinate system on a plane tangent
  !! to the cell center.
  !!
  !
  SUBROUTINE compute_geometric_moments(p_patch, rlstart, geo_moments)
    TYPE(t_patch),   INTENT(IN   ) :: p_patch
    INTEGER,         INTENT(IN   ) :: rlstart             ! cell row where computation starts
    REAL(wp),        INTENT(INOUT) :: geo_moments(:,:,:)  ! geometric moments
                                                          ! (nproma,nblks_c,9)

    INTEGER, PARAMETER :: nvert = 3      ! number of vertices (triangular cell geometry)
    INTEGER, PARAMETER :: nmom  = 9      ! number of geometric moments

    ! local
    INTEGER :: rlend
    INTEGER :: i_startblk, i_endblk
    INTEGER :: i_startidx, i_endidx
    INTEGER :: jc, jb, jv, jm            ! loop indices
    INTEGER :: jlv, jbv                  ! cell vertex line and block index
    INTEGER :: jvp
    TYPE(t_geographical_coordinates):: & ! CV center geographical coordinates
      &  gc_cv
    TYPE(t_cartesian_coordinates)::    & ! CV center cartesian coordinates
      &  cc_cv
    TYPE(t_geographical_coordinates):: & ! vertex geographical coordinates
      &  gc_vert
    TYPE(t_cartesian_coordinates)::    & ! vertex cartesian coordinates
      &  cc_vert
    REAL(wp):: distxy_v(nvert,2)         ! planar distance vector between CV center
                                         ! and vertex in cartesian coordinates
    REAL(wp):: &
      &  kernel(nvert)
    REAL(wp), DIMENSION(nvert)::   &     ! integrands of analytic geometric moment formulas
      & fx, fy, fxx, fyy, fxy,     &     ! for each edge
      & fxxx, fyyy, fxxy, fxyy

    REAL(wp):: z_rcarea                  ! reciprocal of cell area on the plane
    CHARACTER(len=*), PARAMETER :: routine = modname//'::compute_geometric_moments'
  !----------------------------------------------------------------

    ! sanity checks
    IF (p_patch%geometry_info%cell_type /= nvert) THEN
      CALL finish (routine, 'Invalid cell geometry. Algorithm expects triangular cells')
    ENDIF
    IF (SIZE(geo_moments,3) /= nmom) THEN
      CALL finish (routine, 'Invalid array size for geo_moments')
    ENDIF

    rlend = min_rlcell_int

    i_startblk = p_patch%cells%start_block(rlstart)
    i_endblk   = p_patch%cells%end_block(rlend)

!$OMP PARALLEL
!$OMP DO PRIVATE(jb,jc,jv,jvp,i_startidx,i_endidx,jlv,jbv,gc_cv,cc_cv,          &
!$OMP            gc_vert,cc_vert,distxy_v,fx,fy,fxx,fyy,fxy,fxxx,fyyy,fxxy,fxyy,&
!$OMP            z_rcarea,kernel)
    DO jb = i_startblk, i_endblk
      CALL get_indices_c(p_patch, jb, i_startblk, i_endblk,  &
                         i_startidx, i_endidx, rlstart, rlend)

      DO jc=i_startidx,i_endidx

        ! compute distance vector between CV center and cell vertices
        !
        IF (.NOT. is_planar_geometry(p_patch%geometry_info%geometry_type)) THEN

          ! get geographical coordinates of CV center
          gc_cv = p_patch%cells%center(jc,jb)

          ! Project cell vertex coordinates onto a plane that touches the sphere
          ! at the CV cell center. The CV center has the local coordinates (x,y)=(0,0).
          !
          DO jv=1,nvert
            ! get vertex line and block index
            jlv = p_patch%cells%vertex_idx(jc,jb,jv)
            jbv = p_patch%cells%vertex_blk(jc,jb,jv)

            ! get geogr. vertex coordinates
            gc_vert = p_patch%verts%vertex(jlv,jbv)

            ! Project CV vertex coordinates and calculate local vertex coordinates
            ! in a Cartesian coordinate system with the origin at the CV center.
            CALL gnomonic_proj( gc_cv%lon, gc_cv%lat, gc_vert%lon, gc_vert%lat,  &
             &                 distxy_v(jv,1), distxy_v(jv,2) )

            ! multiply with earth radius
            distxy_v(jv,1:2) = grid_sphere_radius * distxy_v(jv,1:2)
          ENDDO

        ELSE ! planar geometry

          ! get cartesian coordinates of CV center
          cc_cv = p_patch%cells%cartesian_center(jc,jb)

          DO jv=1,nvert
            ! get vertex line and block index
            jlv = p_patch%cells%vertex_idx(jc,jb,jv)
            jbv = p_patch%cells%vertex_blk(jc,jb,jv)

            ! get cartesian vertex coordinates
            cc_vert = p_patch%verts%cartesian(jlv,jbv)

            ! Get the actual location of the vertex w.r.t the cc_cv
            cc_vert = plane_closest_coordinates(cc_cv%x, cc_vert%x, p_patch%geometry_info)

            ! get local vertex coordinates
            distxy_v(jv,1) = cc_vert%x(1) - cc_cv%x(1)
            distxy_v(jv,2) = cc_vert%x(2) - cc_cv%x(2)
          ENDDO

        ENDIF ! sphere vs planar

        ! Use Green's theorem to compute geometric cell moments analytically.
        ! (see Lauritzen CSLAM 09 for first 5 moments)
        !
        ! Correctess of the geometric moments has been verified wih the help
        ! of an alternative, quadrature-based formulation. Results have been
        ! identical up to roundoff-errors.

        ! Storage docu for moment x^ky^l:
        ! geo_moments(:,:,1) : x^1y^0
        ! geo_moments(:,:,2) : x^0y^1
        ! geo_moments(:,:,3) : x^2y^0
        ! geo_moments(:,:,4) : x^0y^2
        ! geo_moments(:,:,5) : x^1y^1
        ! geo_moments(:,:,6) : x^3y^0
        ! geo_moments(:,:,7) : x^0y^3
        ! geo_moments(:,:,8) : x^2y^1
        ! geo_moments(:,:,9) : x^1y^2
        !
        DO jv=1,nvert
          jvp = MERGE(1, jv+1, jv==nvert)

          ! signed edge-area contribution (moment kernel)
          kernel(jv) = distxy_v(jv,1)*distxy_v(jvp,2) - distxy_v(jvp,1)*distxy_v(jv,2)

          !
          ! integrand of analytic geometric moment formula for each edge
          !
          ! I. integrand for x^1y^0
          fx(jv) = distxy_v(jv,1) + distxy_v(jvp,1)

          ! II. integrand for x^0y^1
          fy(jv) = distxy_v(jv,2) + distxy_v(jvp,2)

          ! III. integrand for x^2y^0
          fxx(jv) = distxy_v(jv,1)**2 + distxy_v(jv,1)*distxy_v(jvp,1) + distxy_v(jvp,1)**2

          ! IV. integrand for x^0y^2
          fyy(jv) = distxy_v(jv,2)**2 + distxy_v(jv,2)*distxy_v(jvp,2) + distxy_v(jvp,2)**2

          ! V. integrand for x^1y^1
          fxy(jv) = 2._wp*distxy_v(jv,1)*distxy_v(jv,2) + distxy_v(jv,1)*distxy_v(jvp,2) &
            &     + distxy_v(jvp,1)*distxy_v(jv,2) + 2._wp*distxy_v(jvp,1)*distxy_v(jvp,2)

          ! VI. integrand for  x^3y^0
          fxxx(jv) = distxy_v(jv,1)**3 + distxy_v(jv,1)**2 * distxy_v(jvp,1) &
            &      + distxy_v(jv,1)*distxy_v(jvp,1)**2 + distxy_v(jvp,1)**3

          ! VII. integrand for x^0y^3
          fyyy(jv) = distxy_v(jv,2)**3 + distxy_v(jv,2)**2 * distxy_v(jvp,2) &
           &      + distxy_v(jv,2)*distxy_v(jvp,2)**2 + distxy_v(jvp,2)**3

          ! VIII. integrand for x^2y^1
          fxxy(jv) = 3._wp*distxy_v(jv,1)**2*distxy_v(jv,2) + distxy_v(jv,1)**2*distxy_v(jvp,2) &
            &      + 2._wp*distxy_v(jv,1)*distxy_v(jvp,1)*distxy_v(jv,2)                        &
            &      + 2._wp*distxy_v(jv,1)*distxy_v(jvp,1)*distxy_v(jvp,2)                       &
            &      + distxy_v(jvp,1)**2*distxy_v(jv,2) + 3._wp*distxy_v(jvp,1)**2*distxy_v(jvp,2)

          ! IX. integrand for x^1y^2
          fxyy(jv) =  3._wp*distxy_v(jv,1)*distxy_v(jv,2)**2 + distxy_v(jv,1)*distxy_v(jvp,2)**2 &
            &      + 2._wp*distxy_v(jv,1)*distxy_v(jv,2)*distxy_v(jvp,2)                         &
            &      + 2._wp*distxy_v(jvp,1)*distxy_v(jv,2)*distxy_v(jvp,2)                        &
            &      + distxy_v(jvp,1)*distxy_v(jv,2)**2 + 3._wp*distxy_v(jvp,1)*distxy_v(jvp,2)**2
        ENDDO

        ! reciprocal planar cell area
        z_rcarea = 2._wp/SUM(kernel(1:nvert))

        geo_moments(jc,jb,1) = z_rcarea/ 6._wp * DOT_PRODUCT(fx  (1:nvert),kernel(1:nvert))
        geo_moments(jc,jb,2) = z_rcarea/ 6._wp * DOT_PRODUCT(fy  (1:nvert),kernel(1:nvert))
        geo_moments(jc,jb,3) = z_rcarea/12._wp * DOT_PRODUCT(fxx (1:nvert),kernel(1:nvert))
        geo_moments(jc,jb,4) = z_rcarea/12._wp * DOT_PRODUCT(fyy (1:nvert),kernel(1:nvert))
        geo_moments(jc,jb,5) = z_rcarea/24._wp * DOT_PRODUCT(fxy (1:nvert),kernel(1:nvert))
        geo_moments(jc,jb,6) = z_rcarea/20._wp * DOT_PRODUCT(fxxx(1:nvert),kernel(1:nvert))
        geo_moments(jc,jb,7) = z_rcarea/20._wp * DOT_PRODUCT(fyyy(1:nvert),kernel(1:nvert))
        geo_moments(jc,jb,8) = z_rcarea/60._wp * DOT_PRODUCT(fxxy(1:nvert),kernel(1:nvert))
        geo_moments(jc,jb,9) = z_rcarea/60._wp * DOT_PRODUCT(fxyy(1:nvert),kernel(1:nvert))

      ENDDO  !jc
    ENDDO !jb
!$OMP END DO
!$OMP END PARALLEL

    ! halo synchronization
    DO jm=1,SIZE(geo_moments,3)
      CALL sync_patch_array(SYNC_C,p_patch,geo_moments(:,:,jm), lacc=.FALSE.)
    ENDDO

  END SUBROUTINE compute_geometric_moments

END MODULE mo_geometric_moments
