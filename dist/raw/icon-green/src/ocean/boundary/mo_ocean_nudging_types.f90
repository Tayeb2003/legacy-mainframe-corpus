! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Provide an implementation of the ocean tracer nuding functionality.

!----------------------------
#include "iconfor_dsl_definitions.inc"
#include "omp_definitions.inc"
#include "icon_definitions.inc"
!----------------------------
MODULE mo_ocean_nudging_types
!-------------------------------------------------------------------------
  !-------------------------------------------------------------------------
  USE mo_kind,                      ONLY: wp

  IMPLICIT NONE

  TYPE t_ocean_nudge

    ! Variables for 3-dim tracer relaxation:
    onCells :: &
      & data_3dimRelax_Temp, & ! 3-dim temperature relaxation data (T*)
      & forc_3dimRelax_Temp, & ! 3-dim temperature relaxation forcing (1/tau*(T-T*))
      & data_3dimRelax_Salt, & ! 3-dim salinity relaxation data (T*)
      & forc_3dimRelax_Salt, &    ! 3-dim salinity relaxation forcing (1/tau*(T-T*))
      & relax_3dim_coefficient, & ! 3-dim relaxation coefficient when the relaxation varies
      & temp_incr, &
      & sal_incr, &
      & u_incr, &
      & v_incr, &
      & hi_incr, &
      & hs_incr, &
      & conc_incr

    onEdges :: vn_incr

    onEdges_2D :: zos_incr, &
                & stretch_incr

  END TYPE t_ocean_nudge

  PRIVATE

  PUBLIC :: t_ocean_nudge

END MODULE mo_ocean_nudging_types
