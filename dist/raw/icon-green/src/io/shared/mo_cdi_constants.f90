! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Some CDI-specific constants

MODULE mo_cdi_constants

  PUBLIC

  !------------------------------------------------!
  !  CDI constants for horizontal grid
  !------------------------------------------------!

  INTEGER, PARAMETER :: GRID_CELL   = 1
  INTEGER, PARAMETER :: GRID_VERTEX = 2
  INTEGER, PARAMETER :: GRID_EDGE   = 3

  INTEGER, PARAMETER :: GRID_UNSTRUCTURED_CELL = 1
  INTEGER, PARAMETER :: GRID_UNSTRUCTURED_VERT = 2
  INTEGER, PARAMETER :: GRID_UNSTRUCTURED_EDGE = 3

  INTEGER, PARAMETER :: GRID_ZONAL = 16

  INTEGER, PARAMETER :: GRID_REGULAR_LONLAT    = 45

  CHARACTER(*), PARAMETER :: LONLAT_PREFIX = "latlon_internal_"
END MODULE mo_cdi_constants
