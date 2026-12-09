! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Basic class used in turbulent mixing package (tmx)

MODULE mo_surrogate_class

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: t_surrogate

  TYPE, ABSTRACT :: t_surrogate
  END TYPE t_surrogate

END MODULE mo_surrogate_class
