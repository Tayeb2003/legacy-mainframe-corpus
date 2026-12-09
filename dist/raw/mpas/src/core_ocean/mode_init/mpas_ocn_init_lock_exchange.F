! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_init_lock_exchange
!
!> \brief MPAS ocean initialize case -- Lock Exchange
!> \author Doug Jacobsen
!> \date   02/18/2014
!> \details
!>  This module contains the routines for initializing the
!>  the lock exchange test case
!
!-----------------------------------------------------------------------

module ocn_init_lock_exchange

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

   public :: ocn_init_setup_lock_exchange, &
             ocn_init_validate_lock_exchange

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_setup_lock_exchange
!
!> \brief   Setup for lock exchange test case
!> \author  Doug Jacobsen
!> \date    02/18/2014
!> \details
!>  This routine sets up the initial conditions for the lock exchange te
!>  It is setup in the y direction, such that everything in the southern
!>  the domain has a temperature of 5.0C and the northern half has a val
!>  30.0C. Salinity is setup as a constant 35PSU.
!>  No windstress is specified, and layerThickness is constant depending
!>  config_lock_exchange_bottom_depth.
!
!-----------------------------------------------------------------------

   subroutine ocn_init_setup_lock_exchange(domain, iErr)!{{{

   !--------------------------------------------------------------------

      type (domain_type), intent(inout) :: domain
      integer, intent(out) :: iErr
      real (kind=RKIND) :: yMin, yMax, xMin, xMax, dcEdgeMin
      real (kind=RKIND) :: yMinGlobal, yMaxGlobal, xMinGlobal, xMaxGloba

      type (block_type), pointer :: block_ptr

      type (mpas_pool_type), pointer :: meshPool, statePool, verticalMes

      character (len=StrKIND), pointer :: config_init_configuration, con
            config_lock_exchange_direction

      integer, pointer :: nCellsSolve, nEdgesSolve, nVertLevels, nVertLe

      integer, dimension(:), pointer :: maxLevelCell

      real (kind=RKIND), pointer :: config_lock_exchange_cold_temperatur
                                    config_lock_exchange_salinity, confi
                                    config_lock_exchange_isopycnal_min_t

      real (kind=RKIND), dimension(:), pointer :: xCell, yCell, bottomDe
                                                  vertCoordMovementWeigh
      real (kind=RKIND), dimension(:,:), pointer :: layerThickness, rest
      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers, deb

      real (kind=RKIND), dimension(:), pointer :: interfaceLocations

      logical, pointer :: on_a_sphere

      integer :: iCell, k

      iErr = 0

      call mpas_pool_get_config(ocnConfigs, 'config_init_configuration',

      if (config_init_configuration .ne. trim('lock_exchange')) return

      call mpas_pool_get_config(ocnConfigs, 'config_vertical_grid', conf

      call mpas_pool_get_config(ocnConfigs, 'config_lock_exchange_cold_t
      call mpas_pool_get_config(ocnConfigs, 'config_lock_exchange_warm_t
      call mpas_pool_get_config(ocnConfigs, 'config_lock_exchange_salini
      call mpas_pool_get_config(ocnConfigs, 'config_lock_exchange_bottom
      call mpas_pool_get_config(ocnConfigs, 'config_lock_exchange_direct
      call mpas_pool_get_config(ocnConfigs, 'config_lock_exchange_isopyc
                                config_lock_exchange_isopycnal_min_thick
      call mpas_pool_get_config(ocnConfigs, 'config_lock_exchange_layer_

      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_dimension(meshPool, 'nVertLevelsP1', nVertLevel
      call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)

      if ( on_a_sphere ) call mpas_log_write('The lock exchange configur
             // 'applied to spherical meshes', MPAS_LOG_CRIT)

      ! Define interface locations
      allocate( interfaceLocations( nVertLevelsP1 ) )
      call ocn_generate_vertical_grid( config_vertical_grid, interfaceLo

      ! Initalize y values to large positive and negative values
      yMin = 1.0E10_RKIND
      yMax = -1.0E10_RKIND
      xMin = 1.0E10_RKIND
      xMax = -1.0E10_RKIND
      dcEdgeMin = 1.0E10_RKIND

      ! Determine local min and max y value.
      block_ptr => domain % blocklist
      do while(associated(block_ptr))
         call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPoo

         call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSol
         call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSol

         call mpas_pool_get_array(meshPool, 'xCell', xCell)
         call mpas_pool_get_array(meshPool, 'yCell', yCell)
         call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)

         xMin = min( xMin, minval(xCell(1:nCellssolve)))
         xMax = max( xMax, maxval(xCell(1:nCellssolve)))
         yMin = min( yMin, minval(yCell(1:nCellssolve)))
         yMax = max( yMax, maxval(yCell(1:nCellssolve)))
         dcEdgeMin = min( dcEdgeMin, minval(dcEdge(1:nEdgessolve)))

         block_ptr => block_ptr % next
      end do

      ! Determine global min and max y value. This is so the domain
      ! can be split into north and south.
      call mpas_dmpar_min_real(domain % dminfo, xMin, xMinGlobal)
      call mpas_dmpar_max_real(domain % dminfo, xMax, xMaxGlobal)
      call mpas_dmpar_min_real(domain % dminfo, yMin, yMinGlobal)
      call mpas_dmpar_max_real(domain % dminfo, yMax, yMaxGlobal)
      call mpas_dmpar_min_real(domain % dminfo, dcEdgeMin, dcEdgeMinGlob

      block_ptr => domain % blocklist
      do while(associated(block_ptr))
         call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPoo
         call mpas_pool_get_subpool(block_ptr % structs, 'state', stateP
         call mpas_pool_get_subpool(block_ptr % structs, 'verticalMesh',
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

         call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSol
         call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLeve

         call mpas_pool_get_dimension(tracersPool, 'index_temperature', 
         call mpas_pool_get_dimension(tracersPool, 'index_salinity', ind
         call mpas_pool_get_dimension(tracersPool, 'index_tracer1', inde

         call mpas_pool_get_array(meshPool, 'yCell', yCell)
         call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDepth)
         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell
         call mpas_pool_get_array(meshPool, 'refBottomDepth', refBottomD
         call mpas_pool_get_array(meshPool, 'refBottomDepthTopOfCell', r
         call mpas_pool_get_array(meshPool, 'vertCoordMovementWeights', 

         call mpas_pool_get_array(tracersPool, 'activeTracers', activeTr
         call mpas_pool_get_array(tracersPool, 'debugTracers', debugTrac
         call mpas_pool_get_array(statePool, 'layerThickness', layerThic

         call mpas_pool_get_array(verticalMeshPool, 'restingThickness', 

         call ocn_mark_north_boundary(meshPool, yMaxGlobal, dcEdgeMinGlo
         call ocn_mark_south_boundary(meshPool, yMinGlobal, dcEdgeMinGlo

         do iCell = 1, nCellsSolve
            ! Set layerThickness, and restingThickness

            if ( trim(config_lock_exchange_layer_type) == 'z-level' ) th
               ! Set layerThickness and restingThickness
               do k = 1, nVertLevels
                  layerThickness(k, iCell) = config_lock_exchange_bottom
                       - interfaceLocations(k) )
                  restingThickness(k, iCell) = layerThickness(k, iCell)
               end do

               ! Set temperature
               if ( associated(activeTracers) ) then
                  if ( trim(config_lock_exchange_direction) == 'x' ) the
                     if(xCell(iCell) < xMinGlobal + (xMaxGlobal - xMinGl
                        activeTracers(index_temperature, :, iCell) = con
                     else
                        activeTracers(index_temperature, :, iCell) = con
                     end if

                  elseif ( trim(config_lock_exchange_direction) == 'y' )
                     if(yCell(iCell) < yMinGlobal + (yMaxGlobal - yMinGl
                        activeTracers(index_temperature, :, iCell) = con
                     else
                        activeTracers(index_temperature, :, iCell) = con
                     end if

                  elseif ( trim(config_lock_exchange_direction) == 'z' )
                        activeTracers(index_temperature, 1:nVertLevels/2
                        activeTracers(index_temperature, nVertLevels/2+1
                           config_lock_exchange_cold_temperature
                  else
                     call mpas_log_write('MPAS-ocean: Error: wrong choic
                  end if
               end if

            else if ( trim(config_lock_exchange_layer_type) == 'isopycna
               if ( associated(activeTracers) ) then
                  activeTracers(index_temperature, 1, iCell) = config_lo
                  activeTracers(index_temperature, 2:nVertLevels, iCell)
               end if

               if(yCell(iCell) < (yMaxGlobal - yMinGlobal) * 0.5_RKIND) 
                  layerThickness(1, iCell) = config_lock_exchange_isopyc
                  layerThickness(2:nVertLevels, iCell) = config_lock_exc
                       - config_lock_exchange_isopycnal_min_thickness
               else
                  layerThickness(1, iCell) = config_lock_exchange_bottom
                  layerThickness(2:nVertLevels, iCell) = config_lock_exc
               end if
            else
               call mpas_log_write('MPAS-ocean: Error: wrong choice of c
            end if

            ! Set salinity
            if ( associated(activeTracers) ) then
               activeTracers(index_salinity, :, iCell) = config_lock_exc
            end if

            ! Set debugging tracer
            if ( associated(debugTracers) ) then
               do k = 1, nVertLevels
                  debugTracers(index_tracer1, k, iCell) = 1.0_RKIND
               enddo
            end if

            ! Set bottomDepth
            bottomDepth(iCell) = config_lock_exchange_bottom_depth

            ! Set maxLevelCell
            maxLevelCell(iCell) = nVertLevels
         end do

         ! Set refBottomDepth and refBottomDepthTopOfCell
         do k = 1, nVertLevels
            refBottomDepth(k) = config_lock_exchange_bottom_depth * inte
            refBottomDepthTopOfCell(k) = config_lock_exchange_bottom_dep
         end do

         refBottomDepthTopOfCell(nVertLevels+1) = interfaceLocations(nVe

         ! Set vertCoordMovementWeights
         vertCoordMovementWeights(:) = 1.0_RKIND

         block_ptr => block_ptr % next
      end do

      deallocate(interfaceLocations)

   !--------------------------------------------------------------------

   end subroutine ocn_init_setup_lock_exchange!}}}

!***********************************************************************
!
!  routine ocn_init_validate_lock_exchange
!
!> \brief   Validation for lock exchange test case
!> \author  Doug Jacobsen
!> \date    02/20/2014
!> \details
!>  This routine validates the configuration options for the lock exchan
!
!-----------------------------------------------------------------------

   subroutine ocn_init_validate_lock_exchange(configPool, packagePool, i

   !--------------------------------------------------------------------

      type (mpas_pool_type), intent(inout) :: configPool
      type (mpas_pool_type), intent(inout) :: packagePool
      type (mpas_io_context_type), intent(inout) :: iocontext

      integer, intent(out) :: iErr

      integer, pointer :: config_vert_levels, config_lock_exchange_vert_
      character (len=StrKIND), pointer :: config_init_configuration

      iErr = 0

      call mpas_pool_get_config(configPool, 'config_init_configuration',

      if(config_init_configuration .ne. trim('lock_exchange')) return


      call mpas_pool_get_config(configPool, 'config_vert_levels', config
      call mpas_pool_get_config(configPool, 'config_lock_exchange_vert_l

      if(config_vert_levels <= 0 .and. config_lock_exchange_vert_levels 
         config_vert_levels = config_lock_exchange_vert_levels
      else if(config_vert_levels <= 0) then
         call mpas_log_write( 'Validation failed for lock exchange test 
         iErr = 1
      end if

   !--------------------------------------------------------------------

   end subroutine ocn_init_validate_lock_exchange!}}}

!***********************************************************************

end module ocn_init_lock_exchange

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
