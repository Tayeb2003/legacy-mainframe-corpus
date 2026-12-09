! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Module containing types for the reading / on-the-fly generation and the writing of the vertical grid.

MODULE mo_util_vgrid_types

  USE mo_kind, ONLY: wp
  USE mo_util_uuid_types, ONLY: t_uuid
  IMPLICIT NONE

  PRIVATE

  PUBLIC :: t_vgrid_buffer
  PUBLIC :: vgrid_buffer

  CHARACTER(LEN=*), PARAMETER :: modname = 'mo_util_vgrid_types'


  TYPE t_vgrid_buffer
    ! Geom. height at vertical interface of cells and vertices (nproma,nlevp1,nblks_c/nblks_v):
    !
    ! Note: This array is deallocated after being used in
    !       mo_vertical_grid::set_nh_metrics
    !
    REAL(wp), POINTER, CONTIGUOUS :: z_ifc(:,:,:)

    ! UUID of vertical grid
    TYPE(t_uuid) :: uuid
  END TYPE t_vgrid_buffer

  ! module variable: temporary buffer for coordinate arrays
  TYPE (t_vgrid_buffer), ALLOCATABLE :: vgrid_buffer(:)


END MODULE mo_util_vgrid_types
