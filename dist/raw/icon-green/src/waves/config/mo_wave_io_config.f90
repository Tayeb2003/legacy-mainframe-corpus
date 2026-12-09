! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

MODULE mo_wave_io_config
  USE mo_name_list_output_config, ONLY: is_variable_in_output_dom

  IMPLICIT NONE

  PRIVATE

  PUBLIC :: t_wave_var_in_output
  PUBLIC :: init_wave_var_in_output
  PUBLIC :: wave_var_in_output

  ! Derived type to collect logical variables indicating if optional diagnostics are requested for output
  TYPE t_wave_var_in_output
     !
     LOGICAL :: hs               = .FALSE. !< Flag. TRUE if the storage is required
     LOGICAL :: u3d_stokes       = .FALSE. ! --//--
     LOGICAL :: v3d_stokes       = .FALSE. ! --//--
     LOGICAL :: u_stokes_swell   = .FALSE. ! --//--
     LOGICAL :: v_stokes_swell   = .FALSE. ! --//--
     LOGICAL :: u_stokes_sea     = .FALSE. ! --//--
     LOGICAL :: v_stokes_sea     = .FALSE. ! --//--
     LOGICAL :: u3d_stokes_swell = .FALSE. ! --//--
     LOGICAL :: v3d_stokes_swell = .FALSE. ! --//--
     LOGICAL :: u3d_stokes_sea   = .FALSE. ! --//--
     LOGICAL :: v3d_stokes_sea   = .FALSE. ! --//--
     LOGICAL :: tauoc_x          = .FALSE. ! --//--
     LOGICAL :: tauoc_y          = .FALSE. ! --//--
     LOGICAL :: tauoc            = .FALSE. ! --//--
     LOGICAL :: phioc            = .FALSE. ! --//--
     !
  END type t_wave_var_in_output

  TYPE(t_wave_var_in_output), ALLOCATABLE :: wave_var_in_output(:)

CONTAINS

  !! Precomputation of derived type collecting logical variables indicating whether
  !! optional diagnostics are requested in the output namelists
  !!
  !! Replaces repeated calculations of the same that used to be scattered around various places in the model code
  !!
  SUBROUTINE init_wave_var_in_output(n_dom)

    INTEGER, INTENT(IN)  :: n_dom  ! number of model domains

    INTEGER :: jg

    ALLOCATE(wave_var_in_output(n_dom))

     DO jg=1,n_dom
      wave_var_in_output(jg)%hs               = is_variable_in_output_dom(var_name="hs"                , jg=jg)
      wave_var_in_output(jg)%u3d_stokes       = is_variable_in_output_dom(var_name="u3d_stokes"        , jg=jg)
      wave_var_in_output(jg)%v3d_stokes       = is_variable_in_output_dom(var_name="v3d_stokes"        , jg=jg)
      wave_var_in_output(jg)%u_stokes_swell   = is_variable_in_output_dom(var_name="u_stokes_swell"    , jg=jg)
      wave_var_in_output(jg)%v_stokes_swell   = is_variable_in_output_dom(var_name="v_stokes_swell"    , jg=jg)
      wave_var_in_output(jg)%u_stokes_sea     = is_variable_in_output_dom(var_name="u_stokes_sea"      , jg=jg)
      wave_var_in_output(jg)%v_stokes_sea     = is_variable_in_output_dom(var_name="v_stokes_sea"      , jg=jg)
      wave_var_in_output(jg)%u3d_stokes_swell = is_variable_in_output_dom(var_name="u3d_stokes_swell"  , jg=jg)
      wave_var_in_output(jg)%v3d_stokes_swell = is_variable_in_output_dom(var_name="v3d_stokes_swell"  , jg=jg)
      wave_var_in_output(jg)%u3d_stokes_sea   = is_variable_in_output_dom(var_name="u3d_stokes_sea"    , jg=jg)
      wave_var_in_output(jg)%v3d_stokes_sea   = is_variable_in_output_dom(var_name="v3d_stokes_sea"    , jg=jg)
      wave_var_in_output(jg)%tauoc_x          = is_variable_in_output_dom(var_name="tauoc_x"           , jg=jg)
      wave_var_in_output(jg)%tauoc_y          = is_variable_in_output_dom(var_name="tauoc_y"           , jg=jg)
      wave_var_in_output(jg)%tauoc            = is_variable_in_output_dom(var_name="tauoc"             , jg=jg)
      wave_var_in_output(jg)%phioc            = is_variable_in_output_dom(var_name="phioc"             , jg=jg)
    END DO

  END SUBROUTINE init_wave_var_in_output

END MODULE mo_wave_io_config
