! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

MODULE mo_comin_config

  USE mo_exception,            ONLY: message, message_text
  USE mo_impl_constants,       ONLY: max_dom, vname_len

  IMPLICIT NONE
  PUBLIC

  TYPE :: t_comin_tracer_info
    CHARACTER(LEN=:), ALLOCATABLE      :: name
    INTEGER                            :: idx_tracer = -1 !< Index in ICON's tracer array
    INTEGER                            :: idx_turb   = -1 !< Index in ICON's ddt_tracer_turb array
    INTEGER                            :: idx_conv   = -1 !< Index in ICON's ddt_tracer_conv array
    TYPE(t_comin_tracer_info), POINTER :: next => NULL()
  END TYPE t_comin_tracer_info

  TYPE :: t_comin_icon_domain_config
    INTEGER :: nturb_tracer = 0
    INTEGER :: nconv_tracer = 0
    TYPE(t_comin_tracer_info), POINTER :: tracer_info_head => NULL()
  END TYPE t_comin_icon_domain_config

  TYPE :: t_comin_plugin_description
    CHARACTER(LEN=:), ALLOCATABLE             :: name
    CHARACTER(LEN=:), ALLOCATABLE             :: plugin_library
    CHARACTER(LEN=:), ALLOCATABLE             :: primary_constructor
    CHARACTER(LEN=:), ALLOCATABLE             :: options
    CHARACTER(LEN=:), ALLOCATABLE             :: comm
    LOGICAL                                   :: log_debug, log_info, log_warning
    TYPE(t_comin_plugin_description), POINTER :: next => NULL()
  END type t_comin_plugin_description

  TYPE :: t_comin_config
    INTEGER :: nplugins = 0
    TYPE(t_comin_plugin_description), POINTER :: plugin_list_head => NULL()
    TYPE(t_comin_icon_domain_config) :: comin_icon_domain_config(max_dom)
  END TYPE t_comin_config

  TYPE(t_comin_config), TARGET :: comin_config

  LOGICAL :: comin_secondary_constructor_called = .FALSE.

CONTAINS

  SUBROUTINE configure_comin()
    CHARACTER(*), PARAMETER :: routine = "mo_comin_config::configure_comin"
#ifndef __NO_ICON_COMIN__
    TYPE(t_comin_plugin_description), POINTER :: plugin_descr

    WRITE (message_text,'(a)') "ICON Community Interface (ComIn)."
    CALL message(TRIM(routine),message_text)

    plugin_descr => comin_config%plugin_list_head
    DO WHILE(ASSOCIATED(plugin_descr))
      WRITE (message_text,'(5a)') TRIM(plugin_descr%name), ": ", TRIM(plugin_descr%plugin_library), &
        &                         " ", TRIM(plugin_descr%primary_constructor)
      CALL message(TRIM(routine),message_text)
      plugin_descr => plugin_descr%next
    END DO
#endif
  END SUBROUTINE configure_comin

END MODULE mo_comin_config
