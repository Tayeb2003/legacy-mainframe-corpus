! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Read configuration parameters as Fortran namelist from an external file.

MODULE mo_aes_vdf_nml

  USE mo_aes_vdf_config   ,ONLY: aes_vdf_config, init_aes_vdf_config
  USE mo_process_nml      ,ONLY: process_nml

  IMPLICIT NONE
  PRIVATE
  PUBLIC :: process_aes_vdf_nml

  NAMELIST /aes_vdf_nml/ aes_vdf_config

CONTAINS

  SUBROUTINE nml_read(funit)
    INTEGER, INTENT(in) :: funit
    READ(funit, NML=aes_vdf_nml)
  END SUBROUTINE nml_read
  !
  SUBROUTINE nml_write(funit)
    INTEGER, INTENT(in) :: funit
    WRITE(funit, NML=aes_vdf_nml)
  END SUBROUTINE nml_write
  !
  SUBROUTINE process_aes_vdf_nml(filename)
    !
    CHARACTER(LEN=*), INTENT(in) :: filename
    !
    CALL init_aes_vdf_config
    !
    CALL process_nml(filename, 'aes_vdf_nml', nml_read, nml_write)
    !$ACC ENTER DATA COPYIN(aes_vdf_config)
    !
  END SUBROUTINE process_aes_vdf_nml

END MODULE mo_aes_vdf_nml
