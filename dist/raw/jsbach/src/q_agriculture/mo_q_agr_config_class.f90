!> QUINCY agriculture process config
!>
!> ICON-Land
!>
!> ---------------------------------------
!> Copyright (C) 2013-2026, MPI-M, MPI-BGC
!>
!> Contact: icon-model.org
!> Authors: AUTHORS.md
!> See LICENSES/ for license information
!> SPDX-License-Identifier: BSD-3-Clause
!> ---------------------------------------
!>
!> For more information on the QUINCY model see: <https://doi.org/10.17871/quincy-model-2019>
!>
!>#### define agriculture config structure, read agriculture namelist and init configuration parameters
!>
MODULE mo_q_agr_config_class
#ifndef __NO_JSBACH__

  USE mo_exception,         ONLY: message, message_text, finish
  USE mo_io_units,          ONLY: filename_max
  USE mo_kind,              ONLY: lp
  USE mo_jsb_math_constants,ONLY: eps4
  USE mo_jsb_control,       ONLY: debug_on
  USE mo_jsb_config_class,  ONLY: t_jsb_config

  IMPLICIT NONE
  PRIVATE
  PUBLIC :: t_q_agr_config

  ! ======================================================================================================= !
  !> Q_AGR_ configuration parameters
  !>
  TYPE, EXTENDS(t_jsb_config) :: t_q_agr_config
    ! IQJ options
    CHARACTER(len=filename_max) :: fertiliser_filename_prefix   !< Name of the input file of fertiliser. Note: should NOT include an ending "_"
    CHARACTER(len=filename_max) :: fertiliser_data_source       !< The type of fertiliser data wiht the option of LUH or NMIP. Note: should NOT include an ending "_"
    LOGICAL                     :: l_read_fertiliser            !< T: reads fertiliser from the input file; F: default minimum fertiliser application rate
    LOGICAL                     :: l_read_manure                !< T: reads fertiliser from the input file; F: zero manure application
  CONTAINS
    PROCEDURE :: Init => Init_q_agr_config
  END TYPE t_q_agr_config

  CHARACTER(len=*), PARAMETER :: modname = 'mo_q_agr_config_class'

CONTAINS

  ! ======================================================================================================= !
  !> read Q_AGR_ namelist and init configuration parameters
  !>
  SUBROUTINE Init_q_agr_config(config)
    USE mo_jsb_namelist_iface,    ONLY: open_nml, POSITIONED, position_nml, close_nml
    USE mo_jsb_grid_class,        ONLY: t_jsb_vgrid, new_vgrid
    USE mo_jsb_grid,              ONLY: Register_vgrid
    USE mo_jsb_io,                ONLY: ZAXIS_GENERIC
    USE mo_jsb_math_constants,    ONLY: eps4
    ! ----------------------------------------------------------------------------------------------------- !
    CLASS(t_q_agr_config), INTENT(inout) :: config
    ! ----------------------------------------------------------------------------------------------------- !
    LOGICAL                     :: active
    LOGICAL                     :: lrestart_cont
    CHARACTER(len=filename_max) :: ic_filename
    CHARACTER(len=filename_max) :: bc_filename
    CHARACTER(len=filename_max) :: fertiliser_filename_prefix !< IQJ. Name of the input file of fertiliser
    CHARACTER(len=filename_max) :: fertiliser_data_source !< IQJ. The type of fertiliser data wiht the option of LUH or NMIP

    LOGICAL   :: l_read_fertiliser !< IQJ. T reads fertiliser from the input file; F indicates default minimum fertiliser application rate
    LOGICAL   :: l_read_manure  !< IQJ. T reads manure from the input file; F indicates zero manure application

    NAMELIST /lnd_q_agr_nml/  &
      & active,                     &
      & lrestart_cont,              &
      & ic_filename,                &
      & bc_filename,                &
      & fertiliser_filename_prefix, &
      & fertiliser_data_source,     &
      & l_read_fertiliser,          &
      & l_read_manure

    INTEGER                     :: nml_handler, nml_unit, istat
    CHARACTER(len=*), PARAMETER :: routine = modname//':Init_q_agr_config'
    ! ----------------------------------------------------------------------------------------------------- !
    CALL message(TRIM(routine), 'Starting agriculture configuration')
    ! ----------------------------------------------------------------------------------------------------- !
    ! Set defaults
    active                        = .FALSE.          ! what should be the default?
    lrestart_cont                 = .FALSE.          ! TRUE: Continue even if Q_AGR variables are missing in restart file
    bc_filename                   = 'bc_land_use_static.nc'
    ic_filename                   = 'ic_land_agr.nc'
    fertiliser_filename_prefix    = 'bc_land_use_quincy'
    fertiliser_data_source        = 'LUH'
    l_read_fertiliser             = .FALSE.
    l_read_manure                 = .FALSE.

    ! ----------------------------------------------------------------------------------------------------- !
    ! Read namelist
    nml_handler = open_nml(TRIM(config%namelist_filename))
    nml_unit = position_nml('lnd_q_agr_nml', nml_handler, STATUS=istat)
    IF (istat == POSITIONED) READ(nml_unit, lnd_q_agr_nml)

    ! ----------------------------------------------------------------------------------------------------- !
    ! Write namelist values into config
    config%active                     = active
    config%lrestart_cont              = lrestart_cont
    config%ic_filename                = ic_filename
    config%bc_filename                = bc_filename
    config%fertiliser_filename_prefix = fertiliser_filename_prefix
    config%fertiliser_data_source     = fertiliser_data_source
    config%l_read_fertiliser          = l_read_fertiliser
    config%l_read_manure              = l_read_manure

    CALL close_nml(nml_handler)

  END SUBROUTINE Init_q_agr_config

#endif
END MODULE mo_q_agr_config_class
