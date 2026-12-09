! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

MODULE mo_comin_plugin_nml

  USE mo_exception,           ONLY: finish
  USE mo_io_units,            ONLY: nnml, nnml_output
  USE mo_namelist,            ONLY: position_nml, POSITIONED, open_nml, close_nml
  USE mo_mpi,                 ONLY: my_process_is_stdio
  USE mo_comin_config,        ONLY: comin_config, t_comin_plugin_description

  IMPLICIT NONE
  PRIVATE
  PUBLIC :: read_comin_plugin_namelists

CONTAINS

  !> Read the `comin_plugin_nml` namelists of ICON ComIn.
  !
  !  There is one `comin_plugin_nml` namelist per plugin, i.e. the namelist
  !  group may appear several times in `filename`. The plugin descriptions are
  !  appended to `comin_config%plugin_list_head` in the order of appearance.
  !
  SUBROUTINE read_comin_plugin_namelists( filename )
    CHARACTER(LEN=*), INTENT(IN) :: filename
    !
    INTEGER :: istat
    LOGICAL :: lrewind
    TYPE(t_comin_plugin_description), POINTER :: plugin_list_tail

    ! --- advance to the end of the plugin list: this routine may be called
    !     once per ICON component, each call appends its plugins.
    !
    plugin_list_tail => comin_config%plugin_list_head
    IF (ASSOCIATED(plugin_list_tail)) THEN
      DO WHILE (ASSOCIATED(plugin_list_tail%next))
        plugin_list_tail => plugin_list_tail%next
      END DO
    END IF

    ! --- read user's specifications: loop until no further namelist group is
    !     found. Note that only the first search rewinds the file.
    !
    lrewind = .TRUE.
    CALL open_nml(TRIM(filename))
    DO
      CALL position_nml('comin_plugin_nml', lrewind=lrewind, STATUS=istat)
      IF (istat /= POSITIONED)  EXIT
      lrewind = .FALSE.
#ifdef __NO_ICON_COMIN__
      CALL finish('mo_comin_plugin_nml:read_comin_plugin_namelists', &
        &          "comin_plugin_nml found, but ICON was configured without ComIn.")
#else
      IF (ASSOCIATED(plugin_list_tail)) THEN
        ALLOCATE(plugin_list_tail%next)
        plugin_list_tail => plugin_list_tail%next
      ELSE
        ALLOCATE(comin_config%plugin_list_head)
        plugin_list_tail => comin_config%plugin_list_head
      END IF
      CALL read_comin_plugin_nml(nnml, plugin_list_tail)
      comin_config%nplugins = comin_config%nplugins + 1
#endif
    END DO
    CALL close_nml

  END SUBROUTINE read_comin_plugin_namelists

  !> Read a single `comin_plugin_nml` namelist group from `unit`.
  !
  SUBROUTINE read_comin_plugin_nml(unit, plugin_descr)
    INTEGER, INTENT(IN) :: unit
    TYPE(t_comin_plugin_description), INTENT(OUT) :: plugin_descr

    CHARACTER(LEN=256) :: name, plugin_library, primary_constructor, options, comm
    LOGICAL :: log_debug, log_info, log_warning

    NAMELIST /comin_plugin_nml/ name, plugin_library, primary_constructor, options, comm, &
      &                         log_debug, log_info, log_warning

    ! --- set up the default values. This has to happen for every namelist
    !     group, otherwise settings leak from one plugin to the next.
    !
    ! name of the plugin, currently only used for messages.
    name = ""

    ! path of the dynamic library. Empty means that the primary constructor is
    ! expected to be linked statically into the ICON binary.
    plugin_library = ""

    ! name of the primary constructor. Empty means that ComIn falls back to
    ! its default symbol name "comin_main".
    primary_constructor = ""

    ! character string containing user-defined options
    ! (e.g. a python script filename) for this plugin.
    options = ""

    ! name of the MPI communicator. Left as an empty string if the
    ! application does not require a communicator for this plugin.
    comm = ""

    ! verbosity of this plugin.
    log_debug   = .FALSE.
    log_info    = .TRUE.
    log_warning = .TRUE.

    READ(unit, nml=comin_plugin_nml)

    ! --- write the contents of the namelist to an ASCII file.
    IF (my_process_is_stdio()) WRITE (nnml_output,nml=comin_plugin_nml)

    plugin_descr%name = TRIM(name)
    plugin_descr%plugin_library = TRIM(plugin_library)
    plugin_descr%primary_constructor = TRIM(primary_constructor)
    plugin_descr%options = TRIM(options)
    plugin_descr%comm = TRIM(comm)
    plugin_descr%log_debug = log_debug
    plugin_descr%log_info = log_info
    plugin_descr%log_warning = log_warning

  END SUBROUTINE read_comin_plugin_nml

END MODULE mo_comin_plugin_nml
