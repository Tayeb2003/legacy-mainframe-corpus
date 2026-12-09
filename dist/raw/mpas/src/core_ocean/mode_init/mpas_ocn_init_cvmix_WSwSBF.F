! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_init_cvmix_WSwSBF
!
!> \brief MPAS ocean initialize case -- CVMix Unit Test
!> WSwSBF means Wind Stress with Surface Buoyancy Forcing
!> \author Todd Ringler
!> \date   04/23/2015
!> \details
!>  This module contains the routines for initializing the
!>  the cvmix WSwSBF unit test configuration. This in a
!>  single column configuration
!
!-----------------------------------------------------------------------

module ocn_init_cvmix_WSwSBF

   use mpas_kind_types
   use mpas_io_units
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants

   use ocn_init_cell_markers
   use ocn_init_vertical_grids

   implicit none
   private
   save

   !--------------------------------------------------------------------
   !
   ! Public parameters
   !
   !--------------------------------------------------------------------

   !--------------------------------------------------------------------
   !
   ! Public member functions
   !
   !--------------------------------------------------------------------

   public :: ocn_init_setup_cvmix_WSwSBF, &
             ocn_init_validate_cvmix_WSwSBF

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_setup_cvmix_WSwSBF
!
!> \brief   Setup for cvmix WSwSBF unit test configuration
!> \author  Todd Ringler
!> \date    04/23/2015
!> \details
!>  This routine sets up the initial conditions for the cvmix WSwSBF uni
!
!-----------------------------------------------------------------------

   subroutine ocn_init_setup_cvmix_WSwSBF(domain, iErr)!{{{

   !--------------------------------------------------------------------

      type (domain_type), intent(inout) :: domain
      integer, intent(out) :: iErr
      real (kind=RKIND) :: temperature, salinity

      type (block_type), pointer :: block_ptr

      type (mpas_pool_type), pointer :: meshPool, verticalMeshPool, stat
      type (mpas_pool_type), pointer :: diagnosticsPool, forcingPool

      type (mpas_pool_type), pointer :: tracersPool, &
                                        tracersSurfaceRestoringFieldsPoo
                                        tracersInteriorRestoringFieldsPo

      integer, pointer :: nVertLevels, nVertLevelsP1, nCellsSolve, nEdge
      integer, pointer :: index_temperature, index_salinity, index_trace

      integer, dimension(:), pointer :: maxLevelCell
      real (kind=RKIND), dimension(:), pointer :: refBottomDepth, refZMi
      real (kind=RKIND), dimension(:), pointer :: windStressZonal, windS
      real (kind=RKIND), dimension(:), pointer :: latentHeatFlux, sensib
      real (kind=RKIND), dimension(:), pointer :: evaporationFlux, rainF
      real (kind=RKIND), dimension(:), pointer :: salinityRestore, botto
      real (kind=RKIND), dimension(:), pointer :: fCell, fEdge, fVertex
      real (kind=RKIND), dimension(:, :), pointer :: layerThickness, res
      real (kind=RKIND), dimension(:, :, :), pointer :: activeTracers, d
      real (kind=RKIND), dimension(:, :), pointer ::    activeTracersPis
      real (kind=RKIND), dimension(:, :, :), pointer :: activeTracersInt

      real (kind=RKIND), dimension(:), pointer :: interfaceLocations

      integer :: iCell, iEdge, iVertex, k, kML

      real (kind=RKIND) :: BLdepth

      character (len=StrKIND), pointer :: config_init_configuration, &
                                          config_cvmix_WSwSBF_vertical_g

      integer, pointer ::                 config_cvmix_WSwSBF_vert_level

      real (kind=RKIND), pointer ::       config_cvmix_WSwSBF_surface_te
                                          config_cvmix_WSwSBF_surface_sa
                                          config_cvmix_WSwSBF_surface_re
                                          config_cvmix_WSwSBF_surface_re
                                          config_cvmix_WSwSBF_temperatur
                                          config_cvmix_WSwSBF_salinity_p
                                          config_cvmix_WSwSBF_sensible_h
                                          config_cvmix_WSwSBF_latent_hea
                                          config_cvmix_WSwSBF_shortwave_
                                          config_cvmix_WSwSBF_rain_flux,
                                          config_cvmix_WSwSBF_evaporatio
                                          config_cvmix_WSwSBF_interior_t
                                          config_cvmix_WSwSBF_interior_s
                                          config_cvmix_WSwSBF_temperatur
                                          config_cvmix_WSwSBF_salinity_g
                                          config_cvmix_WSwSBF_bottom_dep
                                          config_cvmix_WSwSBF_max_windst
                                          config_cvmix_WSwSBF_coriolis_p
                                          config_cvmix_WSwSBF_temperatur
                                          config_cvmix_WSwSBF_salinity_g
                                          config_cvmix_WSwSBF_mixed_laye
                                          config_cvmix_WSwSBF_mixed_laye
                                          config_cvmix_WSwSBF_mixed_laye
                                          config_cvmix_WSwSBF_mixed_laye
      ! assume no error
      iErr = 0

      ! get and test if this is the configuration specified
      call mpas_pool_get_config(domain % configs, 'config_init_configura
      if(config_init_configuration .ne. trim('cvmix_WSwSBF')) return

      ! build the vertical grid
      ! intent(out) is interfaceLocations. An array ranging from 0 to 1
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_v
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nVe
      allocate(interfaceLocations(nVertLevelsP1))
      call ocn_generate_vertical_grid(config_cvmix_WSwSBF_vertical_grid,

      ! load the remaining configuration parameters
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_s
                                config_cvmix_WSwSBF_surface_temperature)
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_s
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_s
                                config_cvmix_WSwSBF_surface_restoring_te
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_s
                                config_cvmix_WSwSBF_surface_restoring_sa
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_t
                                config_cvmix_WSwSBF_temperature_piston_v
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_s
                                config_cvmix_WSwSBF_salinity_piston_velo
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_s
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_l
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_s
                                config_cvmix_WSwSBF_shortwave_heat_flux)
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_r
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_e
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_i
                                config_cvmix_WSwSBF_interior_temperature
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_i
                                config_cvmix_WSwSBF_interior_salinity_re
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_t
                                config_cvmix_WSwSBF_temperature_gradient
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_s
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_b
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_m
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_c
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_t
                config_cvmix_WSwSBF_temperature_gradient_mixed_layer)
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_s
                config_cvmix_WSwSBF_salinity_gradient_mixed_layer)
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_m
                config_cvmix_WSwSBF_mixed_layer_depth_temperature)
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_m
                config_cvmix_WSwSBF_mixed_layer_depth_salinity)
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_m
                config_cvmix_WSwSBF_mixed_layer_temperature_change)
      call mpas_pool_get_config(domain % configs, 'config_cvmix_WSwSBF_m
                config_cvmix_WSwSBF_mixed_layer_salinity_change)

      ! load data that required to initialize the ocean simulation
      block_ptr => domain % blocklist
      do while(associated(block_ptr))
        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool
        call mpas_pool_get_subpool(block_ptr % structs, 'verticalMesh', 
        call mpas_pool_get_subpool(block_ptr % structs, 'state', statePo
        call mpas_pool_get_subpool(block_ptr % structs, 'diagnostics', d
        call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forci

        call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
        call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceRestoring
        call mpas_pool_get_subpool(forcingPool, 'tracersInteriorRestorin

        call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevel
        call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolv
        call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolv
        call mpas_pool_get_dimension(meshPool, 'nVerticesSolve', nVertic

        call mpas_pool_get_dimension(tracersPool, 'index_temperature', i
        call mpas_pool_get_dimension(tracersPool, 'index_salinity', inde
        call mpas_pool_get_dimension(tracersPool, 'index_tracer1', index

        call mpas_pool_get_array(meshPool, 'refBottomDepth', refBottomDe
        call mpas_pool_get_array(meshPool, 'vertCoordMovementWeights', v
        call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
        call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDepth)
        call mpas_pool_get_array(meshPool, 'angleEdge', angleEdge)

        call mpas_pool_get_array(meshPool, 'fCell', fCell)
        call mpas_pool_get_array(meshPool, 'fEdge', fEdge)
        call mpas_pool_get_array(meshPool, 'fVertex', fVertex)

        call mpas_pool_get_array(verticalMeshPool, 'refZMid', refZMid)
        call mpas_pool_get_array(verticalMeshPool, 'restingThickness', r

        call mpas_pool_get_array(tracersPool, 'activeTracers', activeTra
        call mpas_pool_get_array(tracersPool, 'debugTracers', debugTrace
        call mpas_pool_get_array(statePool, 'layerThickness', layerThick

        call mpas_pool_get_array(forcingPool, 'windStressZonal', windStr
        call mpas_pool_get_array(forcingPool, 'windStressMeridional', wi
        call mpas_pool_get_array(tracersSurfaceRestoringFieldsPool, 'act
        call mpas_pool_get_array(tracersSurfaceRestoringFieldsPool, 'act
                                 activeTracersSurfaceRestoringValue, 1)
        call mpas_pool_get_array(tracersInteriorRestoringFieldsPool, 'ac
                                 activeTracersInteriorRestoringRate, 1)
        call mpas_pool_get_array(tracersInteriorRestoringFieldsPool, 'ac
                                 activeTracersInteriorRestoringValue, 1)
        call mpas_pool_get_array(forcingPool, 'latentHeatFlux', latentHe
        call mpas_pool_get_array(forcingPool, 'sensibleHeatFlux', sensib
        call mpas_pool_get_array(forcingPool, 'shortWaveHeatFlux', short
        call mpas_pool_get_array(forcingPool, 'evaporationFlux', evapora
        call mpas_pool_get_array(forcingPool, 'rainFlux', rainFlux)


        ! Set refBottomDepth and refBottomDepthTopOfCell
        do k = 1, nVertLevels
           refBottomDepth(k) = config_cvmix_WSwSBF_bottom_depth * interf
           refZMid(k) = - 0.5_RKIND * config_cvmix_WSwSBF_bottom_depth *
        end do

        ! Set vertCoordMovementWeights
        vertCoordMovementWeights(:) = 1.0_RKIND

        do iCell = 1, nCellsSolve
           if(associated(activeTracers) ) then

           ! Loop from surface through surface layer depth
           k=1

           do while (k .le. nVertLevels .and. refZMid(k) > - config_cvmi
              temperature = config_cvmix_WSwSBF_surface_temperature + re
                            config_cvmix_WSwSBF_temperature_gradient_mix
              activeTracers(index_temperature, k, iCell) = temperature
              k = k + 1
           enddo

           ! the value of k is now the first layer below the surface lay
           if ( k > 1 ) then
              temperature = activeTracers(index_temperature, k-1, iCell)
              activeTracers(index_temperature, k, iCell) = temperature
              BLdepth = refZMid(k)
           else
              activeTracers(index_temperature, k, iCell) = config_cvmix_
              BLdepth = 0.0_RKIND
           endif

           ! find the first level below the mixed layer
           kML = k + 1

           ! now loop from the bottom of the mixed layer thru to the bot
           do k = kML, nVertLevels
              temperature = activeTracers(index_temperature, kML-1, iCel
              config_cvmix_WSwSBF_temperature_gradient
              activeTracers(index_temperature, k, iCell) = temperature
           enddo

           !
           ! next compute the salinity profile
           !

           ! Loop from surface through surface layer depth
           k=1
           do while (k .le. nVertLevels .and. refZMid(k) > - config_cvmi
              salinity = config_cvmix_WSwSBF_surface_salinity + refZMid(
              activeTracers(index_salinity, k, iCell) = salinity
              k = k + 1
           enddo

           ! the value of k is now the first layer below the surface lay
            if ( k > 1 ) then
               salinity = activeTracers(index_salinity, k-1, iCell) + co
               activeTracers(index_salinity, k, iCell) = salinity
               BLdepth = refZMid(k)
            else
               activeTracers(index_salinity, k, iCell) = config_cvmix_WS
               BLdepth = 0.0_RKIND
            endif

            ! find the first level below the mixed layer
            kML = k + 1

            ! now loop from the bottom of the mixed layer thru to the bo
            do k = kML, nVertLevels
               salinity = activeTracers(index_salinity, kML-1, iCell) + 
               config_cvmix_WSwSBF_salinity_gradient
               activeTracers(index_salinity, k, iCell) = salinity
            enddo

        endif ! if (associated(activeTracer))

        ! as a place holder, have some debug tracer in the top few layer
        if ( associated(debugTracers) ) then
           debugTracers(index_tracer1, k, iCell) = 0.0_RKIND
           do k=1,min(4,nVertLevels)
              debugTracers(index_tracer1, k, iCell) = 1.0_RKIND
           enddo
        endif

        ! Set layerThickness
        do k = 1, nVertLevels
           layerThickness(k, iCell) = config_cvmix_WSwSBF_bottom_depth *
           restingThickness(k, iCell) = layerThickness(k, iCell)
        end do

        ! Set surface temperature restoring value and rate
        ! Value in units of C, piston velocity in units of m/s
        if ( associated(activeTracersSurfaceRestoringValue) ) then
           activeTracersSurfaceRestoringValue(index_temperature, iCell) 
        end if
        if ( associated(activeTracersPistonVelocity) ) then
           activeTracersPistonVelocity(index_temperature, iCell) = confi
        end if

        ! Set surface salinity restoring value and rate
        ! Value in units of PSU, piston velocity in units of m/s
        if ( associated(activeTracersSurfaceRestoringValue) ) then
           activeTracersSurfaceRestoringValue(index_salinity, iCell) = c
        end if
        if ( associated(activeTracersPistonVelocity) ) then
           activeTracersPistonVelocity(index_salinity, iCell) = config_c
        end if

        ! Set sensible heat flux
        sensibleHeatFlux(iCell) = config_cvmix_WSwSBF_sensible_heat_flux

        ! Set latent heat flux
        latentHeatFlux(iCell) = config_cvmix_WSwSBF_latent_heat_flux

        ! Set shortwave heat flux
        shortWaveHeatFlux(iCell) = config_cvmix_WSwSBF_shortwave_heat_fl

        ! Set precipation and evaporation
        rainFlux(iCell) = config_cvmix_WSwSBF_rain_flux
        evaporationFlux(iCell) = config_cvmix_WSwSBF_evaporation_flux

        ! Set interior temperature restoring value and rate
        do k = 1, nVertLevels
           if ( associated(activeTracersInteriorRestoringValue) ) then
              activeTracersInteriorRestoringValue(index_temperature, k, 
           end if
           if ( associated(activeTracersInteriorRestoringRate) ) then
              activeTracersInteriorRestoringRate(index_temperature, k, i
                                config_cvmix_WSwSBF_interior_temperature
           end if
        enddo

        ! Set interior salinity restoring value and rate
        do k = 1, nVertLevels
           if ( associated(activeTracersInteriorRestoringValue) ) then
              activeTracersInteriorRestoringValue(index_salinity, k, iCe
           end if
           if ( associated(activeTracersInteriorRestoringRate) ) then
              activeTracersInteriorRestoringRate(index_salinity, k, iCel
           end if
        enddo

        ! Set Coriolis parameter
        fCell(iCell) = config_cvmix_WSwSBF_coriolis_parameter

        ! Set bottomDepth
        bottomDepth(iCell) = config_cvmix_WSwSBF_bottom_depth

        ! Set maxLevelCell
        maxLevelCell(iCell) = nVertLevels

     end do  ! do iCell

     do iCell = 1, nCellsSolve
        windStressZonal(iCell) = config_cvmix_WSwSBF_max_windstress
        windStressMeridional(iCell) = 0.0_RKIND
     enddo

     do iEdge = 1, nEdgesSolve
        fEdge(iEdge) = config_cvmix_WSwSBF_coriolis_parameter
     end do

     do iVertex=1, nVerticesSolve
        fVertex(iVertex) = config_cvmix_WSwSBF_coriolis_parameter
     end do

     block_ptr => block_ptr % next
   end do

   deallocate(interfaceLocations)

   !--------------------------------------------------------------------

   end subroutine ocn_init_setup_cvmix_WSwSBF!}}}

!***********************************************************************
!
!  routine ocn_init_validate_cvmix_WSwSBF
!
!> \brief   Validation for CVMix WSwSBF mixing unit test case
!> \author  Doug Jacobsen
!> \date    04/01/2015
!> \details
!>  This routine validates the configuration options for the CVMix WSwSB
!
!-----------------------------------------------------------------------

   subroutine ocn_init_validate_cvmix_WSwSBF(configPool, packagePool, io

   !--------------------------------------------------------------------

      type (mpas_pool_type), intent(inout) :: configPool
      type (mpas_pool_type), intent(inout) :: packagePool
      type (mpas_io_context_type), intent(inout) :: iocontext

      integer, intent(out) :: iErr

      character (len=StrKIND), pointer :: config_init_configuration
      integer, pointer :: config_vert_levels, config_cvmix_WSwSBF_vert_l

      iErr = 0

      call mpas_pool_get_config(configPool, 'config_init_configuration',

      if(config_init_configuration .ne. trim('cvmix_WSwSBF')) return

      call mpas_pool_get_config(configPool, 'config_vert_levels', config
      call mpas_pool_get_config(configPool, 'config_cvmix_WSwSBF_vert_le

      if(config_vert_levels <= 0 .and. config_cvmix_WSwSBF_vert_levels >
         config_vert_levels = config_cvmix_WSwSBF_vert_levels
      else if(config_vert_levels <= 0) then
         call mpas_log_write( 'Validation failed for CVMix WSwSBF unit t
                          // 'vertical levels.', MPAS_LOG_CRIT)
         iErr = 1
      end if

   !--------------------------------------------------------------------

   end subroutine ocn_init_validate_cvmix_WSwSBF!}}}

!***********************************************************************

end module ocn_init_cvmix_WSwSBF

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
