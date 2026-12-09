! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

MODULE mo_icon4py_verification_config
    USE mtime,  ONLY: datetime, max_calendar_str_len, OPERATOR(<), OPERATOR(>=), OPERATOR(>), datetimeToString

    IMPLICIT NONE
    private
    public :: t_icon4py_verification_config, icon4py_config

    TYPE t_icon4py_verification_config
       LOGICAL :: serialize_physics = .FALSE.
       LOGICAL :: serialize_dynamics = .FALSE.
       LOGICAL :: serialize_static = .FALSE.
       TYPE(datetime),  POINTER :: serialization_start   => NULL()
       TYPE(datetime),  POINTER :: serialization_end => NULL()
       CONTAINS
       PROCEDURE :: at_serialization_time
    END TYPE t_icon4py_verification_config

    ! Define the public instance of the type
    TYPE(t_icon4py_verification_config) :: icon4py_config


    CONTAINS

    FUNCTION at_serialization_time(this, time) RESULT(res)
        CLASS(t_icon4py_verification_config), INTENT(in) :: this
        TYPE(datetime), INTENT(in) :: time
        LOGICAL :: res
        CHARACTER(len=max_calendar_str_len) :: time_str

        CALL datetimeToString(time, time_str)

        res = .TRUE.
        IF (associated(this%serialization_start) .AND. time < this%serialization_start) then
            res = .FALSE.
        ENDIF
        IF (associated(this%serialization_end) .AND. time > this%serialization_end) then
            res = .FALSE.
        ENDIF

    END FUNCTION at_serialization_time

END MODULE mo_icon4py_verification_config
