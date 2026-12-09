! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

MODULE mo_ragnarok_timer
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: init_ragnarok_timer

  INTERFACE
    SUBROUTINE init_ragnarok_timer() BIND(c)
    END SUBROUTINE init_ragnarok_timer
  END INTERFACE

END MODULE mo_ragnarok_timer
