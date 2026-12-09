! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

MODULE mo_icon4py_verification_nml

  USE mo_kind,                ONLY: wp
  USE mo_exception,           ONLY: finish, message, message_text
  USE mo_mpi,                 ONLY: my_process_is_stdio
  USE mtime,                  ONLY: newDatetime, MAX_CALENDAR_STR_LEN, deallocateDatetime
  USE mo_nml_annotate,        ONLY: temp_defaults, temp_settings
  USE mo_namelist,            ONLY: position_nml, POSITIONED, open_nml, close_nml
  USE mo_io_units,            ONLY: nnml, nnml_output
  USE mo_restart_nml_and_att, ONLY: open_tmpfile, store_and_close_namelist
  USE mo_icon4py_verification_config, ONLY: icon4py_config
  USE mo_time_config,          ONLY: time_config



  IMPLICIT NONE
  PRIVATE
  PUBLIC :: read_icon4py_verification_namelist

  LOGICAL :: physics    !! whether or not to serialize physics
  LOGICAL :: dynamics    !! whether or not to serialize dynamics (dycore)

  LOGICAL :: static     !! whether or not to serialize static data: grid, metrics, interpolation, topography...
  CHARACTER(len=MAX_CALENDAR_STR_LEN) :: serialization_start_date
  CHARACTER(len=MAX_CALENDAR_STR_LEN) :: serialization_end_date


  NAMELIST /icon4py_verification_nml/ dynamics, physics, static, serialization_start_date, serialization_end_date

  CONTAINS

  SUBROUTINE read_icon4py_verification_namelist( filename )

    CHARACTER(LEN=*), INTENT(IN) :: filename
    INTEGER :: istat, funit, iunit

    CHARACTER(len=*), PARAMETER ::  &
      &  routine = 'mo_icon4py_verfication_nml: read_icon4py_verification_namelist'

   CHARACTER(len=MAX_CALENDAR_STR_LEN) :: EMPTY_DATE

   EMPTY_DATE = "0000-01-01T00:00:00Z"

   !! defaults
      physics = .FALSE.
      dynamics = .FALSE.
      static = .FALSE.
      serialization_start_date = EMPTY_DATE
      serialization_end_date = EMPTY_DATE


    !------------------------------------------------------------------------
    ! 3. Read user's (new) specifications (Done so far by all MPI processes)
    !------------------------------------------------------------------------
    CALL open_nml(TRIM(filename))
    CALL position_nml ('icon4py_verification_nml', status=istat)
    IF (my_process_is_stdio()) THEN
      iunit = temp_defaults()
      WRITE(iunit, icon4py_verification_nml)    ! write defaults to temporary text file
    ENDIF
    SELECT CASE (istat)
    CASE (POSITIONED)
      READ (nnml, icon4py_verification_nml)     ! overwrite default settings
      IF (my_process_is_stdio()) THEN
        iunit = temp_settings()
        WRITE(iunit, icon4py_verification_nml)   ! write settings to temporary text file
      ENDIF
    END SELECT
    CALL close_nml


    IF (dynamics .OR. physics .OR. static) THEN
#ifndef SERIALIZE
      CALL finish(TRIM(routine), &
        & 'icon4py_verification_nml: serialization switches require configure --enable-serialization')
#endif
    END IF

    icon4py_config%serialize_dynamics = dynamics
    icon4py_config%serialize_physics = physics
    icon4py_config%serialize_static = static
    IF (ASSOCIATED(icon4py_config%serialization_start)) THEN
      CALL deallocateDatetime(icon4py_config%serialization_start)
    ENDIF
    IF (.NOT. serialization_start_date == EMPTY_DATE) THEN
      icon4py_config%serialization_start => newDatetime(serialization_start_date)
    ELSE
      icon4py_config%serialization_start => time_config%tc_exp_startdate
    ENDIF

    IF (ASSOCIATED(icon4py_config%serialization_end)) THEN
      CALL deallocateDatetime(icon4py_config%serialization_end)
    ENDIF
    IF (.NOT. serialization_end_date == EMPTY_DATE) THEN
      icon4py_config%serialization_end => newDatetime(serialization_end_date)
    ELSE
      icon4py_config%serialization_end => time_config%tc_exp_stopdate
    ENDIF

  END SUBROUTINE read_icon4py_verification_namelist

END MODULE mo_icon4py_verification_nml
