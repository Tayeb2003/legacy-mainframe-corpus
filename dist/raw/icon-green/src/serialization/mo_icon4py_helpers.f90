! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

MODULE mo_icon4py_helpers

  USE mo_math_types, only: t_geographical_coordinates, t_tangent_vectors, t_cartesian_coordinates
  USE mo_kind, ONLY: wp

  IMPLICIT NONE
  PRIVATE
  PUBLIC :: reorder_geographical_coordinates, reorder_cartesian_coordinates
  PUBLIC :: reorder_tangent_vectors, reorder_tangent_vectors_sparse
  PUBLIC :: reorder_lsq_pseudoinv

CONTAINS

  SUBROUTINE reorder_geographical_coordinates(field, lat, lon)
    TYPE(t_geographical_coordinates), INTENT(IN) :: field(:,:)
    REAL(wp), ALLOCATABLE, INTENT(OUT) :: lon(:,:), lat(:,:)
    INTEGER :: nproma, nblks, i, j

    nproma = SIZE(field, DIM=1)
    nblks = SIZE(field, DIM=2)

    ALLOCATE(lat(nproma, nblks))
    ALLOCATE(lon(nproma, nblks))

    DO j=1, nblks
      DO i=1, nproma
        lat(i, j) = field(i, j)%lat
        lon(i, j) = field(i, j)%lon
      ENDDO
    ENDDO
  END SUBROUTINE reorder_geographical_coordinates

  SUBROUTINE reorder_tangent_vectors(field, v1, v2)
    TYPE(t_tangent_vectors), INTENT(IN) :: field(:,:)
    REAL(wp), ALLOCATABLE, INTENT(OUT) :: v1(:,:), v2(:,:)
    INTEGER :: nproma, nblks, i, j

    nproma = SIZE(field, DIM=1)
    nblks = SIZE(field, DIM=2)

    ALLOCATE(v1(nproma, nblks))
    ALLOCATE(v2(nproma, nblks))

    DO j=1, nblks
      DO i=1, nproma
        v1(i, j) = field(i, j)%v1
        v2(i, j) = field(i, j)%v2
      ENDDO
    ENDDO
  END SUBROUTINE reorder_tangent_vectors

  ! reorder_tangent_vectors extracts the components of tangent vectors (primal normals) from the edges of the grid.
  SUBROUTINE reorder_tangent_vectors_sparse(field, v1, v2)

  TYPE(t_tangent_vectors), intent(in):: field(:,:,:)
  real(wp), allocatable, intent(out) :: v1(:,:,:), v2(:,:,:)
  integer:: nproma, nblks, num_neighbors, i, j, k

  nproma = size(field, DIM=1)
  nblks = size(field, DIM=2)
  num_neighbors = size(field, DIM=3)
  allocate(v1(nproma, num_neighbors, nblks))
  allocate(v2(nproma, num_neighbors, nblks))
  DO j=1, nblks
    DO k=1, num_neighbors
      DO i=1, nproma
        v1(i, k, j) = field(i, j, k)%v1
        v2(i, k, j) = field(i, j, k)%v2
      ENDDO
    ENDDO
  ENDDO

  END SUBROUTINE reorder_tangent_vectors_sparse

  SUBROUTINE reorder_cartesian_coordinates(field, x, y, z)
    TYPE(t_cartesian_coordinates), INTENT(IN) :: field(:,:)
    REAL(wp), ALLOCATABLE, INTENT(OUT) :: x(:,:), y(:,:), z(:,:)
    INTEGER :: nproma, nblks, i, j

    nproma = SIZE(field, DIM=1)
    nblks = SIZE(field, DIM=2)

    ALLOCATE(x(nproma, nblks))
    ALLOCATE(y(nproma, nblks))
    ALLOCATE(z(nproma, nblks))

    DO j=1, nblks
      DO i=1, nproma
        x(i, j) = field(i, j)%x(1)
        y(i, j) = field(i, j)%x(2)
        z(i, j) = field(i, j)%x(3)
      ENDDO
    ENDDO
  END SUBROUTINE reorder_cartesian_coordinates

  ! reorder_lsq_pseudoinv produces the dimension layout of the least-squares
  ! (Moore-Penrose) pseudo inverse expected by icon4py. It swaps the ICON layout
  ! (nproma,lsq_dim_unk,lsq_dim_c,nblks) into (nproma,lsq_dim_c,nblks,lsq_dim_unk)
  ! so that the field is serialized correctly. This is the only place where the
  ! swapped layout is needed, hence it lives in the serialization utilities.
  SUBROUTINE reorder_lsq_pseudoinv(field, pseudoinv_dsl)
    REAL(wp), INTENT(IN) :: field(:,:,:,:)
    REAL(wp), ALLOCATABLE, INTENT(OUT) :: pseudoinv_dsl(:,:,:,:)
    INTEGER :: nproma, lsq_dim_unk, lsq_dim_c, nblks, i, ja, jb, jblk

    nproma      = SIZE(field, DIM=1)
    lsq_dim_unk = SIZE(field, DIM=2)
    lsq_dim_c   = SIZE(field, DIM=3)
    nblks       = SIZE(field, DIM=4)

    ALLOCATE(pseudoinv_dsl(nproma, lsq_dim_c, nblks, lsq_dim_unk))

    DO ja = 1, lsq_dim_unk
      DO jblk = 1, nblks
        DO jb = 1, lsq_dim_c
          DO i = 1, nproma
            pseudoinv_dsl(i, jb, jblk, ja) = field(i, ja, jb, jblk)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  END SUBROUTINE reorder_lsq_pseudoinv

END MODULE mo_icon4py_helpers
