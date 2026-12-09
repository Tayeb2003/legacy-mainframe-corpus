! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Read configuration parameters as Fortran namelist from an external file.

MODULE mo_ccycle_nml

  USE mo_ccycle_config    ,ONLY: ccycle_config, init_ccycle_config
  USE mo_process_nml      ,ONLY: process_nml

  IMPLICIT NONE
  PRIVATE
  PUBLIC :: process_ccycle_nml

  NAMELIST /ccycle_nml/ ccycle_config

CONTAINS

  SUBROUTINE nml_read(funit)
    INTEGER, INTENT(in) :: funit
    READ(funit, NML=ccycle_nml)
  END SUBROUTINE nml_read
  !
  SUBROUTINE nml_write(funit)
    INTEGER, INTENT(in) :: funit
    WRITE(funit, NML=ccycle_nml)
  END SUBROUTINE nml_write
  !
  SUBROUTINE process_ccycle_nml(filename)
    !
    CHARACTER(LEN=*), INTENT(in) :: filename
    !
    CALL init_ccycle_config
    !
    CALL process_nml(filename, 'ccycle_nml', nml_read, nml_write)
    !
    !$ACC ENTER DATA COPYIN(ccycle_config)
  END SUBROUTINE process_ccycle_nml

END MODULE mo_ccycle_nml
