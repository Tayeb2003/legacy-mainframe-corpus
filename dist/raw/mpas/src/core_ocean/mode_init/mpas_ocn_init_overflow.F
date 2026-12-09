! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_init_overflow
!
!> \brief MPAS ocean initialize case -- Overflow
!> \author Doug Jacobsen
!> \date   02/18/2014
!> \details
!>  This module contains the routines for initializing the
!>  the overflow test case
!
!-----------------------------------------------------------------------

module ocn_init_overflow

   use mpas_kind_types
   use mpas_io_units
   use mpas_derived_types
   use mpas_pool_routines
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

   public :: ocn_init_setup_overflow, &
             ocn_init_validate_overflow

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_setup_overflow
!
!> \brief   Setup for overflow test case
!> \author  Doug Jacobsen
!> \date    02/18/2014
!> \details
!>  This routine sets up the initial conditions for the overflow test ca
!
!-----------------------------------------------------------------------

   subroutine ocn_init_setup_overflow(domain, iErr)!{{{

   !--------------------------------------------------------------------

      type (domain_type), intent(inout) :: domain
      integer, intent(out) :: iErr
      real (kind=RKIND) :: yMin, yMax, dcEdgeMin
      real (kind=RKIND) :: yMinGlobal, yMaxGlobal, dcEdgeMinGlobal
      real (kind=RKIND) :: plugWidth
      real (kind=RKIND) :: slopeCenter, slopeWidth

      type (block_type), pointer :: block_ptr

      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: verticalMeshPool
      type (mpas_pool_type), pointer :: tracersPool

      integer :: iCell, k

      ! Define dimensions
      integer, pointer :: nCellsSolve, nEdgesSolve, nVertLevels, nVertLe
      integer, pointer :: index_temperature, index_salinity, index_trace

      ! Define arrays
      integer, dimension(:), pointer :: maxLevelCell
      real (kind=RKIND), dimension(:), pointer :: yCell, refBottomDepth,
      real (kind=RKIND), dimension(:,:), pointer :: layerThickness, rest
      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers, deb

      ! Define configs
      character (len=StrKIND), pointer :: config_init_configuration, con
      logical, pointer :: config_overflow_use_distances
      real (kind=RKIND), pointer :: config_overflow_plug_width_dist, con
                                    config_overflow_slope_width_dist, co
                                    config_overflow_slope_center_frac, c
                                    config_overflow_bottom_depth, config
                                    config_overflow_plug_temperature, co
                                    config_overflow_salinity, config_ove


     real (kind=RKIND), dimension(:), pointer :: interfaceLocations

      iErr = 0


      call mpas_pool_get_config(ocnConfigs, 'config_init_configuration',

      if(config_init_configuration .ne. trim('overflow')) return

      call mpas_pool_get_config(ocnConfigs, 'config_vertical_grid', conf

      call mpas_pool_get_config(ocnConfigs, 'config_overflow_use_distanc
      call mpas_pool_get_config(ocnConfigs, 'config_overflow_plug_width_
      call mpas_pool_get_config(ocnConfigs, 'config_overflow_slope_cente
      call mpas_pool_get_config(ocnConfigs, 'config_overflow_slope_width
      call mpas_pool_get_config(ocnConfigs, 'config_overflow_plug_width_
      call mpas_pool_get_config(ocnConfigs, 'config_overflow_slope_cente
      call mpas_pool_get_config(ocnConfigs, 'config_overflow_slope_width
      call mpas_pool_get_config(ocnConfigs, 'config_overflow_bottom_dept
      call mpas_pool_get_config(ocnConfigs, 'config_overflow_ridge_depth
      call mpas_pool_get_config(ocnConfigs, 'config_overflow_plug_temper
      call mpas_pool_get_config(ocnConfigs, 'config_overflow_domain_temp
      call mpas_pool_get_config(ocnConfigs, 'config_overflow_salinity', 
      call mpas_pool_get_config(ocnConfigs, 'config_overflow_layer_type'
      call mpas_pool_get_config(ocnConfigs, 'config_overflow_isopycnal_m

      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_dimension(meshPool, 'nVertLevelsP1', nVertLevel

      allocate(interfaceLocations(nVertLevelsP1))
      call ocn_generate_vertical_grid(config_vertical_grid, interfaceLoc

      ! Initalize y values to large positive and negative values
      yMin = 1.0E10_RKIND
      yMax = -1.0E10_RKIND
      dcEdgeMin = 1.0E10_RKIND

      ! Determine local min and max y value.
      block_ptr => domain % blocklist
      do while(associated(block_ptr))
        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool

        call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolv
        call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolv

        call mpas_pool_get_array(meshPool, 'yCell', yCell)
        call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)

        yMin = min( yMin, minval(yCell(1:nCellssolve)))
        yMax = max( yMax, maxval(yCell(1:nCellssolve)))
        dcEdgeMin = min( dcEdgeMin, minval(dcEdge(1:nEdgessolve)))

        block_ptr => block_ptr % next
      end do

      ! Determine global min and max y value. This is so the domain
      ! can be split into north and south.
      call mpas_dmpar_min_real(domain % dminfo, yMin, yMinGlobal)
      call mpas_dmpar_max_real(domain % dminfo, yMax, yMaxGlobal)
      call mpas_dmpar_min_real(domain % dminfo, dcEdgeMin, dcEdgeMinGlob

      if ( config_overflow_use_distances ) then
         plugWidth = config_overflow_plug_width_dist
         slopeCenter = yMinGlobal + config_overflow_slope_center_dist
         slopeWidth = config_overflow_slope_width_dist
      else
         plugWidth = (yMaxGlobal - yMinGlobal) * config_overflow_plug_wi
         slopeCenter = yMinGlobal + (yMaxGlobal - yMinGlobal) * config_o
         slopeWidth = (yMaxGlobal - yMinGlobal) * config_overflow_slope_
      end if

      block_ptr => domain % blocklist
      do while(associated(block_ptr))
        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool
        call mpas_pool_get_subpool(block_ptr % structs, 'state', statePo
        call mpas_pool_get_subpool(block_ptr % structs, 'verticalMesh', 
        call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

        call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolv
        call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevel

        call mpas_pool_get_dimension(tracersPool, 'index_temperature', i
        call mpas_pool_get_dimension(tracersPool, 'index_salinity', inde
        call mpas_pool_get_dimension(tracersPool, 'index_tracer1', index

        call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
        call mpas_pool_get_array(meshPool, 'refBottomDepth', refBottomDe
        call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDepth)
        call mpas_pool_get_array(meshPool, 'vertCoordMovementWeights', v

        call mpas_pool_get_array(tracersPool, 'activeTracers', activeTra
        call mpas_pool_get_array(tracersPool, 'debugTracers', debugTrace
        call mpas_pool_get_array(statePool, 'layerThickness', layerThick

        call mpas_pool_get_array(verticalMeshPool, 'restingThickness', r

        call ocn_mark_north_boundary(meshPool, yMaxGlobal, dcEdgeMinGlob
        call ocn_mark_south_boundary(meshPool, yMinGlobal, dcEdgeMinGlob

        ! Set refBottomDepth, bottomDepth, and maxLevelCell
        do k = 1, nVertLevels
           refBottomDepth(k) = config_overflow_bottom_depth * interfaceL
        end do

        do iCell = 1, nCellsSolve
           ! From Mehmet Ilicak:
           ! depth=2000
           ! val1 = 500 is top of ridge
           ! h(i,j) = val1 + 0.5*(depth-val1) * (1.0+TANH((lon(i,j)-4000
           bottomDepth(iCell) = config_overflow_ridge_depth &
                     + 0.5_RKIND*(config_overflow_bottom_depth - config_
                     * (1.0_RKIND+tanh((yCell(iCell) - slopeCenter)/slop

           if ( trim(config_overflow_layer_type) == 'sigma' .or. trim(co
              maxLevelCell(iCell) = nVertLevels
           else if ( trim(config_overflow_layer_type) == 'z-level' ) the
              maxLevelCell(iCell) = -1
              do k = 1, nVertLevels
                 if (bottomDepth(iCell) .le. refBottomDepth(k) .and. &
                     maxLevelCell(iCell) == -1) then

                     maxLevelCell(iCell) = k
                 end if
              end do
           end if
        end do

        do iCell = 1, nCellsSolve
           ! Set temperature
           if ( associated(activeTracers) ) then
              if ( trim(config_overflow_layer_type) == 'sigma' .or. trim
                 do k = 1, maxLevelCell(iCell)
                    if(yCell(iCell) < yMinGlobal + plugWidth) then
                       activeTracers(index_temperature, k, iCell) = conf
                    else
                       activeTracers(index_temperature, k, iCell) = conf
                    end if
                 end do
              else if ( trim(config_overflow_layer_type) == 'isopycnal' 
                 activeTracers(index_temperature, 1, :) = config_overflo
                 activeTracers(index_temperature, 2:nVertLevels, :) = co
              end if
           end if

           ! Set layerThickness and restingThickness
           if ( trim(config_overflow_layer_type) == 'z-level' ) then
              do k = 1, maxLevelCell(iCell)
                 layerThickness(k, iCell) = config_overflow_bottom_depth
                 restingThickness(k, iCell) = layerThickness(k, iCell)
              end do
           else if ( trim(config_overflow_layer_type) == 'sigma' ) then
              do k = 1, nVertLevels
                 layerThickness(k, iCell) = bottomDepth(iCell) / nVertLe
                 restingThickness(k, iCell) = layerThickness(k, iCell)
              end do
           else if ( trim(config_overflow_layer_type) == 'isopycnal' ) t
              ! Set layerThickness.  Normally isopycnal overflow has onl
              if ( yCell(iCell) < yMinGlobal + plugWidth) then
                 layerThickness(1, iCell) = config_overflow_isopycnal_mi
                 layerThickness(2:nVertLevels, iCell) = bottomDepth(iCel
                 restingThickness(:, iCell) = layerThickness(:, iCell)
              else
                 layerThickness(1, iCell) = bottomDepth(iCell) - config_
                 layerThickness(2:nVertLevels, iCell) = config_overflow_
                 restingThickness(:, iCell) = layerThickness(:, iCell)
              end if
           end if

           ! Set salinity
           if ( associated(activeTracers) ) then
              activeTracers(index_salinity, :, iCell) = config_overflow_
           end if

           ! Set debug tracer
           if ( associated(debugTracers) ) then
              do k = 1, nVertLevels
                debugTracers(index_tracer1, k, iCell) = 1.0_RKIND
              end do
           end if

        end do

        ! Set vertCoordMovementWeights
        vertCoordMovementWeights(:) = 1.0_RKIND

        block_ptr => block_ptr % next
      end do

      deallocate(interfaceLocations)

   !--------------------------------------------------------------------

   end subroutine ocn_init_setup_overflow!}}}

!***********************************************************************
!
!  routine ocn_init_validate_overflow
!
!> \brief   Validation for overflow test case
!> \author  Doug Jacobsen
!> \date    02/20/2014
!> \details
!>  This routine validates the configuration options for the overflow te
!
!-----------------------------------------------------------------------

   subroutine ocn_init_validate_overflow(configPool, packagePool, iocont

   !--------------------------------------------------------------------

      type (mpas_pool_type), intent(inout) :: configPool, packagePool
      type (mpas_io_context_type), intent(inout) :: iocontext

      integer, intent(out) :: iErr

      character (len=StrKIND), pointer :: config_init_configuration
      integer, pointer :: config_overflow_vert_levels, config_vert_level

      iErr = 0

      call mpas_pool_get_config(configPool, 'config_init_configuration',

      if(config_init_configuration .ne. trim('overflow')) return

      call mpas_pool_get_config(configPool, 'config_vert_levels', config
      call mpas_pool_get_config(configPool, 'config_overflow_vert_levels

      if(config_vert_levels <= 0 .and. config_overflow_vert_levels > 0) 
         config_vert_levels = config_overflow_vert_levels
      else if(config_vert_levels <= 0) then
         call mpas_log_write( 'Validation failed for overflow test case.
         iErr = 1
      end if

   !--------------------------------------------------------------------

   end subroutine ocn_init_validate_overflow!}}}

!***********************************************************************

end module ocn_init_overflow

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
