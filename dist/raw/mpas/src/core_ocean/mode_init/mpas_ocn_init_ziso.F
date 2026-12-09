! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_init_ziso
!
!> \brief MPAS ocean initialize case -- Zonally periodic Idealized South
!> \author Phillip J. Wolfram, Luke Van Roekel, Todd Ringler
!> \date   09/14/2015
!> \details
!>  This module contains the routines for initializing the
!>  ZISO initial condition.
!
!-----------------------------------------------------------------------

module ocn_init_ziso

   use mpas_kind_types
   use mpas_io_units
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants
   use mpas_stream_manager
   use mpas_dmpar

   use ocn_constants
   use ocn_init_vertical_grids
   use ocn_init_cell_markers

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

   public :: ocn_init_setup_ziso, &
             ocn_init_validate_ziso

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_setup_ziso
!
!> \brief   Setup for this initial condition
!> \author  Phillip J. Wolfram, Luke Van Roekel, Todd Ringler
!> \date    09/14/2015
!> \details
!>  This routine sets up the initial conditions for the ZISO configurati
!
!-----------------------------------------------------------------------

  subroutine ocn_init_setup_ziso(domain, iErr)!{{{

    !-------------------------------------------------------------------

    type (domain_type), intent(inout) :: domain
    integer, intent(out) :: iErr

    ! local work variables
    type (block_type), pointer :: block_ptr
    type (mpas_pool_type), pointer :: meshPool, verticalMeshPool, stateP
    type (mpas_pool_type), pointer :: tracersSurfaceRestoringFieldsPool,

    integer :: iCell, iEdge, iVertex, k, idx
    real (kind=RKIND), dimension(:), pointer :: interfaceLocations

    ! Define config variable pointers
    character (len=StrKIND), pointer :: config_init_configuration, confi
    logical, pointer :: config_write_cull_cell_mask, config_use_debugTra

    ! ZISO test case run-time configuration parameters
    logical, pointer :: config_ziso_use_slopping_bathymetry
    real (kind=RKIND), pointer :: config_ziso_meridional_extent
    real (kind=RKIND), pointer :: config_ziso_bottom_depth
    real (kind=RKIND), pointer :: config_ziso_wind_stress_max
    real (kind=RKIND), pointer :: config_ziso_reference_coriolis
    real (kind=RKIND), pointer :: config_ziso_coriolis_gradient
    real (kind=RKIND), pointer :: config_ziso_shelf_depth
    real (kind=RKIND), pointer :: config_ziso_slope_center_position
    real (kind=RKIND), pointer :: config_ziso_slope_half_width
    real (kind=RKIND), pointer :: config_ziso_initial_temp_t1
    real (kind=RKIND), pointer :: config_ziso_initial_temp_t2
    real (kind=RKIND), pointer :: config_ziso_initial_temp_h1
    real (kind=RKIND), pointer :: config_ziso_initial_temp_mt
    real (kind=RKIND), pointer :: config_ziso_mean_restoring_temp
    real (kind=RKIND), pointer :: config_ziso_restoring_temp_dev_ta
    real (kind=RKIND), pointer :: config_ziso_restoring_temp_dev_tb
    real (kind=RKIND), pointer :: config_ziso_restoring_temp_piston_vel
    real (kind=RKIND), pointer :: config_ziso_restoring_sponge_l
    real (kind=RKIND), pointer :: config_ziso_restoring_temp_tau
    real (kind=RKIND), pointer :: config_ziso_restoring_temp_ts
    real (kind=RKIND), pointer :: config_ziso_restoring_temp_ze
    real (kind=RKIND), pointer :: config_ziso_wind_transition_position
    real (kind=RKIND), pointer :: config_ziso_antarctic_shelf_front_widt
    real (kind=RKIND), pointer :: config_ziso_wind_stress_shelf_front_ma
    logical, pointer :: config_ziso_add_easterly_wind_stress_ASF

    ! configure settings related to frazil
    logical, pointer :: config_ziso_frazil_enable
    real (kind=RKIND), pointer :: config_ziso_frazil_temperature_anomaly

    integer, pointer :: config_ziso_vert_levels

    ! Define dimension pointers
    integer, pointer :: nVertLevels, nCellsSolve, nEdgesSolve, nVertices
    integer, pointer :: index_temperature, index_salinity, index_tracer1

    ! Define variable pointers
    logical, pointer :: on_a_sphere
    integer, dimension(:), pointer :: maxLevelCell
    real (kind=RKIND), dimension(:), pointer :: xCell, yCell, xEdge, yEd
         vertCoordMovementWeights, bottomDepth, &
         fCell, fEdge, fVertex, dcEdge
    real (kind=RKIND), dimension(:,:), pointer :: layerThickness, restin
    real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers, debug
    real (kind=RKIND), dimension(:, :), pointer ::    activeTracersPisto
    real (kind=RKIND), dimension(:, :, :), pointer :: activeTracersInter
    real (kind=RKIND), dimension(:), pointer :: windStressZonal, windStr

    real (kind=RKIND) :: yMin, yMax, xMin, xMax, dcEdgeMin, dcEdgeMinGlo
    real (kind=RKIND) :: yMinGlobal, yMaxGlobal, yMidGlobal, xMinGlobal,
    real(kind=RKIND), pointer :: y_period
    character (len=StrKIND) :: streamID
    integer :: directionProperty

    ! Local variable related to frazil
    real (kind=RKIND) :: distanceX, distanceY, distance, frazil_temperat

    ! assume no error
    iErr = 0

    ! test if ZISO is the desired configuration
    call mpas_pool_get_config(ocnConfigs, 'config_init_configuration', c
    if(config_init_configuration .ne. trim('ziso')) return

    call mpas_log_write( 'Starting initialization of Zonally periodic Id

    ! get config variables !{{{
    call mpas_pool_get_config(domain % configs, 'config_use_debugTracers
    call mpas_pool_get_config(domain % configs, 'config_write_cull_cell_
    call mpas_pool_get_config(domain % configs, 'config_ziso_use_sloppin
    call mpas_pool_get_config(domain % configs, 'config_ziso_bottom_dept
    call mpas_pool_get_config(domain % configs, 'config_ziso_meridional_
    call mpas_pool_get_config(domain % configs, 'config_ziso_reference_c
    call mpas_pool_get_config(domain % configs, 'config_ziso_coriolis_gr
    call mpas_pool_get_config(domain % configs, 'config_ziso_vert_levels
    call mpas_pool_get_config(domain % configs, 'config_ziso_wind_stress
    call mpas_pool_get_config(domain % configs, 'config_ziso_slope_half_
    call mpas_pool_get_config(domain % configs, 'config_ziso_shelf_depth
    call mpas_pool_get_config(domain % configs, 'config_ziso_slope_cente
    call mpas_pool_get_config(domain % configs, 'config_ziso_initial_tem
    call mpas_pool_get_config(domain % configs, 'config_ziso_initial_tem
    call mpas_pool_get_config(domain % configs, 'config_ziso_initial_tem
    call mpas_pool_get_config(domain % configs, 'config_ziso_initial_tem
    call mpas_pool_get_config(domain % configs, 'config_ziso_mean_restor
    call mpas_pool_get_config(domain % configs, 'config_ziso_restoring_t
    call mpas_pool_get_config(domain % configs, 'config_ziso_restoring_t
    call mpas_pool_get_config(domain % configs, 'config_ziso_restoring_t
    call mpas_pool_get_config(domain % configs, 'config_ziso_restoring_s
    call mpas_pool_get_config(domain % configs, 'config_ziso_restoring_t
    call mpas_pool_get_config(domain % configs, 'config_ziso_restoring_t
    call mpas_pool_get_config(domain % configs, 'config_ziso_restoring_t
    call mpas_pool_get_config(domain % configs, 'config_vertical_grid', 
    call mpas_pool_get_config(domain % configs, 'config_ziso_add_easterl
                              config_ziso_add_easterly_wind_stress_ASF)
    call mpas_pool_get_config(domain % configs, 'config_ziso_wind_transi
    call mpas_pool_get_config(domain % configs, 'config_ziso_antarctic_s
    call mpas_pool_get_config(domain % configs, 'config_ziso_wind_stress

    ! frazil configures
    call mpas_pool_get_config(domain % configs, 'config_ziso_frazil_enab
    call mpas_pool_get_config(domain % configs, 'config_ziso_frazil_temp
    !}}}

    ! Determine vertical grid for configuration
    call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', mes
    call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
    call mpas_pool_get_dimension(meshPool, 'nVertLevelsP1', nVertLevelsP
    call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)

    ! test if configure settings are invalid
    if ( on_a_sphere ) call mpas_log_write('The ZISO configuration can '
           // 'only be applied to a planar mesh. Exiting...', MPAS_LOG_C

    ! Define interface locations
    allocate(interfaceLocations(nVertLevelsP1))
    call ocn_generate_vertical_grid( config_vertical_grid, interfaceLoca

    ! assign config variables
    nVertLevels  = config_ziso_vert_levels
    nVertLevelsP1 = nVertLevels + 1

    ! keep all cells on planar, periodic mesh (no culling)

    !-------------------------------------------------------------------
    ! Use this section to find min/max of grid to allow culling
    !-------------------------------------------------------------------

    ! Initalize min/max values to large positive and negative values
    yMin = 1.0E10_RKIND
    yMax = -1.0E10_RKIND
    xMin = 1.0E10_RKIND
    xMax = -1.0E10_RKIND
    dcEdgeMin = 1.0E10_RKIND

    ! Determine local min and max values.
    block_ptr => domain % blocklist
    do while(associated(block_ptr))
      call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)

      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolve)

      call mpas_pool_get_array(meshPool, 'xCell', xCell)
      call mpas_pool_get_array(meshPool, 'yCell', yCell)
      call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)

      yMin = min( yMin, minval(yCell(1:nCellsSolve)))
      yMax = max( yMax, maxval(yCell(1:nCellsSolve)))
      xMin = min( xMin, minval(xCell(1:nCellsSolve)))
      xMax = max( xMax, maxval(xCell(1:nCellsSolve)))
      dcEdgeMin = min( dcEdgeMin, minval(dcEdge(1:nEdgesSolve)))

      block_ptr => block_ptr % next
    end do ! do while(associated(block_ptr))


    !-------------------------------------------------------------------
    ! Use this section to set initial values
    !-------------------------------------------------------------------

    block_ptr => domain % blocklist
    do while(associated(block_ptr))
       call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool)
       call mpas_pool_get_subpool(block_ptr % structs, 'state', statePoo
       call mpas_pool_get_subpool(block_ptr % structs, 'verticalMesh', v
       call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
       call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forcin

       call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels
       call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve
       call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolve
       call mpas_pool_get_dimension(meshPool, 'nVerticesSolve', nVertice

       call mpas_pool_get_dimension(tracersPool, 'index_temperature', in
       call mpas_pool_get_dimension(tracersPool, 'index_salinity', index
       call mpas_pool_get_dimension(tracersPool, 'index_tracer1', index_

       call mpas_pool_get_array(meshPool, 'xCell', xCell)
       call mpas_pool_get_array(meshPool, 'yCell', yCell)
       call mpas_pool_get_array(meshPool, 'xEdge', xEdge)
       call mpas_pool_get_array(meshPool, 'yEdge', yEdge)
       call mpas_pool_get_array(meshPool, 'xVertex', xVertex)
       call mpas_pool_get_array(meshPool, 'yVertex', yVertex)
       call mpas_pool_get_array(meshPool, 'refBottomDepth', refBottomDep
       call mpas_pool_get_array(meshPool, 'vertCoordMovementWeights', ve
       call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDepth)
       call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
       call mpas_pool_get_array(meshPool, 'fCell', fCell)
       call mpas_pool_get_array(meshPool, 'fEdge', fEdge)
       call mpas_pool_get_array(meshPool, 'fVertex', fVertex)

       call mpas_pool_get_array(tracersPool, 'activeTracers', activeTrac
       if(config_use_debugTracers) call mpas_pool_get_array(tracersPool,
       call mpas_pool_get_array(statePool, 'layerThickness', layerThickn

       call mpas_pool_get_array(verticalMeshPool, 'refZMid', refZMid)
       call mpas_pool_get_array(verticalMeshPool, 'restingThickness', re

       call mpas_pool_get_array(forcingPool, 'windStressZonal', windStre
       call mpas_pool_get_array(forcingPool, 'windStressMeridional', win
       ! tests to make sure these are allocated
       if (.not. associated(windStressZonal) .or. .not. associated(windS
         call mpas_log_write("MPAS-ocean: windStressZonal and / or windS
       end if

       call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceRestoringF
       if (.not. associated(tracersSurfaceRestoringFieldsPool)) then
         call mpas_log_write("MPAS-ocean: tracersSurfaceRestoringFieldsP
       end if
       call mpas_pool_get_subpool(forcingPool, 'tracersInteriorRestoring
       call mpas_pool_get_array(tracersSurfaceRestoringFieldsPool, 'acti
       if (.not. associated(activeTracersPistonVelocity)) then
         call mpas_log_write("MPAS-ocean: activeTracersPistonVelocity no
       end if
       call mpas_pool_get_array(tracersSurfaceRestoringFieldsPool, &
                 'activeTracersSurfaceRestoringValue', activeTracersSurf
       call mpas_pool_get_array(tracersInteriorRestoringFieldsPool, &
                 'activeTracersInteriorRestoringRate', activeTracersInte
       call mpas_pool_get_array(tracersInteriorRestoringFieldsPool, &
                 'activeTracersInteriorRestoringValue', activeTracersInt

       ! Determine global min and max values.
       call mpas_dmpar_min_real(domain % dminfo, yMin, yMinGlobal)
       call mpas_dmpar_max_real(domain % dminfo, yMax, yMaxGlobal)
       call mpas_dmpar_min_real(domain % dminfo, xMin, xMinGlobal)
       call mpas_dmpar_max_real(domain % dminfo, xMax, xMaxGlobal)
       call mpas_dmpar_min_real(domain % dminfo, dcEdgeMin, dcEdgeMinGlo

       ! mark north / south boundaries
       if(config_write_cull_cell_mask) then
         call ocn_mark_north_boundary(meshPool, yMaxGlobal, dcEdgeMinGlo
         call ocn_mark_south_boundary(meshPool, yMinGlobal, dcEdgeMinGlo
         call mpas_pool_get_config(meshPool, 'y_period', y_period)
         y_period = 0.0_RKIND
       endif
       call mpas_stream_mgr_begin_iteration(domain % streamManager)
       do while (mpas_stream_mgr_get_next_stream(domain % streamManager,
         if ( directionProperty == MPAS_STREAM_OUTPUT .or. directionProp
           call mpas_stream_mgr_add_att(domain % streamManager, 'y_perio
         end if
       end do

       activeTracersInteriorRestoringRate(:,:,:) = 0.0_RKIND
       activeTracersInteriorRestoringValue(:,:,:) = 0.0_RKIND
       activeTracersPistonVelocity(:,:)  = 0.0_RKIND
       activeTracersSurfaceRestoringValue(:,:) = 0.0_RKIND

       ! Set refBottomDepth and refZMid
       do k = 1, nVertLevels
          refBottomDepth(k) = config_ziso_bottom_depth * interfaceLocati
          refZMid(k) = - 0.5_RKIND * (interfaceLocations(k+1) + interfac
       end do

       ! set bottomDepth and maxLevelCell !{{{{
       bottomDepth(:) = 0.0_RKIND
       do iCell = 1, nCellsSolve

         if (config_ziso_use_slopping_bathymetry) then
            ! bottom depth function to be applied
            bottomDepth(iCell)  = config_ziso_shelf_depth + &
                                  0.5_RKIND*(config_ziso_bottom_depth - 
                                  (1.0_RKIND + tanh((yCell(iCell) - conf
                                  config_ziso_slope_half_width))
          else
            bottomDepth(iCell)  = config_ziso_bottom_depth
          end if

         ! Determine maxLevelCell based on bottomDepth and refBottomDept
         ! Also set botomDepth based on refBottomDepth, since
         ! above bottomDepth was set with continuous analytical function
         ! and needs to be discrete
         maxLevelCell(iCell) = nVertLevels
         if (nVertLevels > 1) then
           do k = 1, nVertLevels
             if (bottomDepth(iCell) < refBottomDepth(k)) then
               maxLevelCell(iCell) = k-1
               bottomDepth(iCell) = refBottomDepth(k-1)
               exit
             end if
           end do
         end if

       enddo ! Looping through with iCell !}}}

       ! Set vertCoordMovementWeights
       vertCoordMovementWeights(:) = 1.0_RKIND

       do iCell = 1, nCellsSolve

          ! Set initial temperature
          idx = index_temperature
          do k = 1, nVertLevels
             activeTracers(idx, k, iCell) = config_ziso_initial_temp_t1 
               config_ziso_initial_temp_t2*tanh(refZMid(k)/config_ziso_i
          end do

          ! Set initial salinity
          idx = index_salinity
          do k = 1, nVertLevels
             activeTracers(idx, k, iCell) = 34.0_RKIND
          end do

          ! Set layerThickness and restingThickness
          ! Uniform layer thickness
          do k = 1, nVertLevels
            layerThickness(k, iCell) = config_ziso_bottom_depth * ( inte
            restingThickness(k, iCell) = layerThickness(k, iCell)
          end do

          ! set a passive tracer
          if(config_use_debugTracers) then
             idx = index_tracer1
             do k = 1, nVertLevels
                debugTracers(idx, k, iCell) = 1.0_RKIND + &
                   100000.0_RKIND*exp(-(refZMid(k)+1250.0_RKIND)**2/100.
                   exp(-(yCell(iCell)-1250.0_RKIND*1000.0_RKIND)**2/(50.
             enddo
          endif

          ! set windstress
          if (config_ziso_add_easterly_wind_stress_ASF) then
            if(yCell(iCell) .ge. config_ziso_wind_transition_position) t
                   windStressZonal(iCell) = config_ziso_wind_stress_max*
                                            config_ziso_wind_transition_
                                            (config_ziso_meridional_exte
            elseif(yCell(iCell) .ge. config_ziso_wind_transition_positio
              windStressZonal(iCell) = 0.0_RKIND
              if(yCell(iCell) .lt. config_ziso_wind_transition_position)
                   windStressZonal(iCell) = config_ziso_wind_stress_shel
                                            sin((pii*(config_ziso_wind_t
                                                 - yCell(iCell)))/config
              endif
            endif
          else
            windStressZonal(iCell) = config_ziso_wind_stress_max * exp(-
                                     config_ziso_meridional_extent/2.0_R
                                     (config_ziso_meridional_extent/2.0_
                                      config_ziso_meridional_extent/2.0_
          endif
          windStressMeridional(iCell) = 0.0_RKIND

          ! surface restoring
          idx = index_temperature
          activeTracersSurfaceRestoringValue(idx,iCell) = config_ziso_me
            + config_ziso_restoring_temp_dev_ta * &
              tanh(2.0_RKIND*(yCell(iCell)-config_ziso_meridional_extent
            + config_ziso_restoring_temp_dev_tb * &
              (yCell(iCell)-config_ziso_meridional_extent/2.0_RKIND)/(co
          activeTracersPistonVelocity(idx,iCell) = config_ziso_restoring
          idx = index_salinity
          activeTracersSurfaceRestoringValue(idx,iCell) = 34.0_RKIND
          activeTracersPistonVelocity(idx,iCell) = 0.0_RKIND

          ! set restoring at equatorward (north) boundary
          do k = 1, nVertLevels
            !Interior restoring along northern wall
            if(config_ziso_meridional_extent-yCell(iCell) <= 1.5_RKIND*c
              idx = index_temperature
              activeTracersInteriorRestoringValue(idx, k, iCell) = activ
                                * exp(refZMid(k)/config_ziso_restoring_t
              activeTracersInteriorRestoringRate(idx, k, iCell) = &
                                  exp(-(config_ziso_meridional_extent-yC
                                * ( 1.0_RKIND / (config_ziso_restoring_t
              idx = index_salinity
              activeTracersInteriorRestoringValue(idx, k, iCell) = 34.0_
              activeTracersInteriorRestoringRate(idx, k, iCell) = 0.0_RK
            end if
          end do


          ! set restoring at poleward (south) boundary
          do k = 1, nVertLevels
            !Interior restoring along southern wall
            if(yCell(iCell) <= 2.0_RKIND*config_ziso_restoring_sponge_l)
              idx = index_temperature
              activeTracersInteriorRestoringValue(idx, k, iCell) = activ
              activeTracersInteriorRestoringRate(idx, k, iCell) =   exp(
                                                                  * ( 1.
              idx = index_salinity
              activeTracersInteriorRestoringValue(idx, k, iCell) = 34.0_
              activeTracersInteriorRestoringRate(idx, k, iCell) = 0.0_RK
            end if
          enddo

!***********************************************************************
! this test case is overloaded with the ability to evaluate the frazil a
! if config_ziso_enable_frazil is true, some of the configure options ar
!***********************************************************************

          if(config_ziso_frazil_enable) then
             config_ziso_initial_temp_t1 = 0.0_RKIND
             config_ziso_initial_temp_t2 = -1.0_RKIND
             config_ziso_initial_temp_h1 = 300.0_RKIND
             config_ziso_initial_temp_mt = 0.0_RKIND

             ! recompute initial temperature with altered parameters
             idx = index_temperature
             do k = 1, nVertLevels
                activeTracers(idx, k, iCell) = config_ziso_initial_temp_
                  config_ziso_initial_temp_t2*tanh(refZMid(k)/config_zis
             end do

             distanceX = config_ziso_meridional_extent/4.0_RKIND-xCell(i
             distanceY = config_ziso_meridional_extent/2.0_RKIND-yCell(i
             distance = sqrt(distanceY**2+distanceX**2)
             scaleFactor = exp(-distance/config_ziso_meridional_extent*2
             if (scaleFactor.gt.0.9_RKIND) call mpas_log_write( ' frazil
             do k = 1, nVertLevels
                frazil_temperature = config_ziso_frazil_temperature_anom
                    + config_ziso_initial_temp_t2 * tanh(refZMid(k) / co
                    + config_ziso_initial_temp_mt * refZMid(k)
                if (refZMid(k).gt.-50.0) frazil_temperature = frazil_tem
                                                            * pii / 2.0_
                activeTracers(idx, k, iCell) = (1.0_RKIND-scaleFactor)* 
                                             * frazil_temperature
             end do
          end if

!***********************************************************************
! end frazil overload
!***********************************************************************

       end do  ! do iCell

       if(config_ziso_frazil_enable) then
         call mpas_log_write( ' This test case is configured for the tes
       endif

       ! Set Coriolis parameters, if other than zero
       do iCell = 1, nCellsSolve
          fCell(iCell) = config_ziso_reference_coriolis + yCell(iCell) *
       end do
       do iEdge = 1, nEdgesSolve
          fEdge(iEdge) = config_ziso_reference_coriolis + yEdge(iEdge) *
       end do
       do iVertex = 1, nVerticesSolve
          fVertex(iVertex) = config_ziso_reference_coriolis + yVertex(iV
       end do

       block_ptr => block_ptr % next
    end do  ! do while(associated(block_ptr))

    call mpas_log_write( 'Finishing initialization of Zonally periodic I
    !-------------------------------------------------------------------

  end subroutine ocn_init_setup_ziso!}}}

!***********************************************************************
!
!  routine ocn_init_validate_ziso
!
!> \brief   Validation for this initial condition
!> \author  Phillip J. Wolfram, Luke Van Roekel, Todd Ringler
!> \date    09/14/2015
!> \details
!>  This routine validates the configuration options for this case.
!
!-----------------------------------------------------------------------

   subroutine ocn_init_validate_ziso(configPool, packagePool, iErr)!{{{

   !--------------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: configPool, packagePool
      integer, intent(out) :: iErr

      character (len=StrKIND), pointer :: config_init_configuration
      integer, pointer :: config_vert_levels, config_ziso_vert_levels

      iErr = 0

      call mpas_pool_get_config(configPool, 'config_init_configuration',
      if(config_init_configuration .ne. trim('ziso')) return

      call mpas_pool_get_config(configPool, 'config_vert_levels', config
      call mpas_pool_get_config(configPool, 'config_ziso_vert_levels', c

      if(config_vert_levels <= 0 .and. config_ziso_vert_levels > 0) then
         config_vert_levels = config_ziso_vert_levels
      else if (config_vert_levels <= 0) then
         call mpas_log_write( 'Validation failed for ziso. Not given a u
         iErr = 1
      end if

   !--------------------------------------------------------------------

   end subroutine ocn_init_validate_ziso!}}}


!***********************************************************************

end module ocn_init_ziso

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
