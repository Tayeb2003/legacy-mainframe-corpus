! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_init_isomip
!
!> \brief MPAS ocean initialize case -- isomip
!> \author Xylar Asay-Davis
!> \date   06/01/2015
!> \details
!>  This module contains the routines for initializing the
!>  the Ice Shelf/Ocean Model Intercomparision Project (ISOMIP) test cas
!
!-----------------------------------------------------------------------

module ocn_init_isomip

   use mpas_kind_types
   use mpas_io_units
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants
   use mpas_dmpar

   use ocn_constants
   use ocn_init_vertical_grids
   use ocn_init_cell_markers

   use ocn_init_ssh_and_landIcePressure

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

   public :: ocn_init_setup_isomip, &
             ocn_init_validate_isomip

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_setup_isomip
!
!> \brief   Setup for ISoMIP test cases
!> \author  Xylar Asay-Davis
!> \date    06/01/2015
!> \details
!>  This routine sets up the initial conditions for the ISOMIP test case
!
!-----------------------------------------------------------------------

   subroutine ocn_init_setup_isomip(domain, iErr)!{{{

   !--------------------------------------------------------------------

      type (domain_type), intent(inout) :: domain
      integer, intent(out) :: iErr

      ! Define config variable pointers
      character (len=StrKIND), pointer :: config_init_configuration, &
        config_isomip_vertical_level_distribution

      real (kind=RKIND), pointer :: config_isomip_bottom_depth, &
        config_isomip_temperature, &
        config_isomip_salinity, &
        config_isomip_restoring_temperature, &
        config_isomip_restoring_salinity, &
        config_isomip_temperature_piston_velocity, &
        config_isomip_salinity_piston_velocity, &
        config_isomip_coriolis_parameter, &
        config_isomip_southern_boundary, &
        config_isomip_northern_boundary, &
        config_isomip_western_boundary, &
        config_isomip_eastern_boundary, &
        config_isomip_angle, &
        config_isomip_y1, &
        config_isomip_z1, &
        config_isomip_ice_fraction1, &
        config_isomip_y2, &
        config_isomip_z2, &
        config_isomip_ice_fraction2, &
        config_isomip_y3, &
        config_isomip_z3, &
        config_isomip_ice_fraction3, &
        config_isomip_effective_density

      logical, pointer :: on_a_sphere

      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: verticalMeshPool
      type (mpas_pool_type), pointer :: forcingPool
      type (mpas_pool_type), pointer :: diagnosticsPool
      type (mpas_pool_type), pointer :: tracersPool
      type (mpas_pool_type), pointer :: scratchPool
      type (mpas_pool_type), pointer :: tracersSurfaceRestoringFieldsPoo

      type (block_type), pointer :: block_ptr

      ! Define dimension pointers
      integer, pointer :: nCells, nEdgesSolve, nVertLevels
      integer, pointer :: index_temperature, index_salinity, index_trace

      ! Define variable pointers
      integer, dimension(:), pointer :: maxLevelCell, modifySSHMask, lan
      real (kind=RKIND), dimension(:), pointer :: xCell, yCell,refBottom
                                                  vertCoordMovementWeigh
                                                  fCell, fEdge, fVertex,
                                                  landIceFraction, landI
                                                  refLayerThickness, ref
                                                  ssh
      !real (kind=RKIND), dimension(:), pointer :: temperatureRestore, s
      real (kind=RKIND), dimension(:,:), pointer :: layerThickness, rest
      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers, deb
      real (kind=RKIND), dimension(:, :), pointer ::    activeTracersPis

      integer :: iCell, k, iFit

      real(kind=RKIND) :: x, y, ySouth, yNorth, xWest, xEast, &
        pressure, dcEdgeMinGlobal, dcEdgeMin

      real(kind=RKIND), parameter :: eps = 1e-3_RKIND

      real(kind=RKIND), dimension(5) :: yFit, zFit, fracFit

      real(kind=RKIND), dimension(:), pointer :: columnThicknessFraction

      iErr = 0

      call mpas_pool_get_config(ocnConfigs, 'config_init_configuration',

      if(trim(config_init_configuration) .ne. trim('isomip')) return

      ! Setup configuration
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_vertical_leve
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_bottom_depth'
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_temperature',
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_salinity', co
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_restoring_tem
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_restoring_sal
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_temperature_p
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_salinity_pist
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_coriolis_para
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_southern_boun
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_northern_boun
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_western_bound
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_eastern_bound
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_y1', config_i
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_z1', config_i
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_ice_fraction1
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_y2', config_i
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_z2', config_i
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_ice_fraction2
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_y3', config_i
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_z3', config_i
      call mpas_pool_get_config(ocnConfigs, 'config_isomip_ice_fraction3

      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m

      call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)

      if ( on_a_sphere ) call mpas_log_write(&
           'The ISOMIP configuration can only be applied to a planar mes

      ySouth = config_isomip_southern_boundary
      yNorth = config_isomip_northern_boundary
      xWest = config_isomip_western_boundary
      xEast = config_isomip_eastern_boundary

      dcEdgeMin = 1.0E10_RKIND
      ! Determine local min and max values.
      block_ptr => domain % blocklist
      do while(associated(block_ptr))
        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool
        call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolv
        call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
        dcEdgeMin = min( dcEdgeMin, minval(dcEdge(1:nEdgesSolve)))
        block_ptr => block_ptr % next
      end do

      call mpas_dmpar_min_real(domain % dminfo, dcEdgeMin, dcEdgeMinGlob

      yFit(2) = config_isomip_y1
      yFit(3) = config_isomip_y2
      yFit(4) = config_isomip_y3
      zFit(2) = config_isomip_z1
      zFit(3) = config_isomip_z2
      zFit(4) = config_isomip_z3

      yFit(1) = min(yFit(2),ySouth)-eps
      zFit(1) = zFit(2)
      yFit(5) = max(yFit(4),yNorth)+eps
      zFit(5) = zFit(4)

      fracFit(2) = config_isomip_ice_fraction1
      fracFit(3) = config_isomip_ice_fraction2
      fracFit(4) = config_isomip_ice_fraction3
      fracFit(1) = fracFit(2)
      fracFit(5) = fracFit(4)

      allocate(columnThicknessFraction(nVertLevels))
      if(trim(config_isomip_vertical_level_distribution) == "constant") 
         columnThicknessFraction(:) = 1.0_RKIND/nVertLevels
      else if(trim(config_isomip_vertical_level_distribution) == "bounda
         if(mod(nVertLevels,2) == 0) then
            columnThicknessFraction(nVertLevels/2) = 0.25_RKIND
            columnThicknessFraction(nVertLevels/2+1) = 0.25_RKIND
         else
            columnThicknessFraction(nVertLevels/2) = 0.125_RKIND
            columnThicknessFraction(nVertLevels/2+1) = 0.5_RKIND
            columnThicknessFraction(nVertLevels/2+2) = 0.125_RKIND
         end if
         do k = nVertLevels/2-1, 2, -1
            columnThicknessFraction(k) = 0.5_RKIND*columnThicknessFracti
            columnThicknessFraction(nVertLevels-k+1) = 0.5_RKIND*columnT
         end do
         columnThicknessFraction(1) = columnThicknessFraction(2)
         columnThicknessFraction(nVertLevels) = columnThicknessFraction(
      end if

      block_ptr => domain % blocklist
      do while(associated(block_ptr))
        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool
        call mpas_pool_get_subpool(block_ptr % structs, 'state', statePo
        call mpas_pool_get_subpool(block_ptr % structs, 'verticalMesh', 
        call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forci
        call mpas_pool_get_subpool(block_ptr % structs, 'diagnostics', d
        call mpas_pool_get_subpool(block_ptr % structs, 'scratch', scrat

        call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevel
        call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

        call mpas_pool_get_array(meshPool, 'xCell', xCell)
        call mpas_pool_get_array(meshPool, 'yCell', yCell)
        call mpas_pool_get_array(meshPool, 'refBottomDepth', refBottomDe
        call mpas_pool_get_array(meshPool, 'vertCoordMovementWeights', v
        call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDepth)
        call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
        call mpas_pool_get_array(meshPool, 'fCell', fCell)
        call mpas_pool_get_array(meshPool, 'fEdge', fEdge)
        call mpas_pool_get_array(meshPool, 'fVertex', fVertex)

        call mpas_pool_get_array(statePool, 'layerThickness', layerThick
        call mpas_pool_get_array(statePool, 'ssh', ssh, 1)
        call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
        call mpas_pool_get_array(tracersPool, 'activeTracers', activeTra
        call mpas_pool_get_dimension(tracersPool, 'index_temperature', i
        call mpas_pool_get_dimension(tracersPool, 'index_salinity', inde
        call mpas_pool_get_array(tracersPool, 'debugTracers', debugTrace
        call mpas_pool_get_dimension(tracersPool, 'index_tracer1', index
        call mpas_pool_get_array(forcingPool, 'landIceFraction', landIce
        call mpas_pool_get_array(forcingPool, 'landIceSurfaceTemperature
        call mpas_pool_get_array(forcingPool, 'landIceMask', landIceMask

        call mpas_pool_get_array(diagnosticsPool, 'zMid', zMid)
        call mpas_pool_get_array(diagnosticsPool, 'modifySSHMask', modif

        call mpas_pool_get_array(verticalMeshPool, 'restingThickness', r
        call mpas_pool_get_array(verticalMeshPool, 'refLayerThickness', 
        call mpas_pool_get_array(verticalMeshPool, 'refZMid', refZMid)


        call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceRestoring
        call mpas_pool_get_array(tracersSurfaceRestoringFieldsPool, 'act
            activeTracersPistonVelocity, 1)
        call mpas_pool_get_array(tracersSurfaceRestoringFieldsPool, 'act
            activeTracersSurfaceRestoringValue, 1)


        ! flat bottom
        maxLevelCell(:) = nVertLevels
        maxLevelCell(nCells+1) = -1
        bottomDepth(:) =  abs(config_isomip_bottom_depth)
        do iCell = 1, nCells
          do k = 1, nVertLevels
             restingThickness(k, iCell) = columnThicknessFraction(k)*bot
          end do
        end do

        call ocn_mark_north_boundary(meshPool, yNorth, dcEdgeMinGlobal, 
        call ocn_mark_south_boundary(meshPool, ySouth, dcEdgeMinGlobal, 
        call ocn_mark_east_boundary(meshPool, xEast, dcEdgeMinGlobal, iE
        call ocn_mark_west_boundary(meshPool, xWest, dcEdgeMinGlobal, iE

        ! Set refBottomDepth
        refBottomDepth(1) =  columnThicknessFraction(1)*abs(config_isomi
        do k = 2, nVertLevels
            refBottomDepth(k) = refBottomDepth(k-1) + columnThicknessFra
        end do

        ! Compute refLayerThickness and refZMid
        call ocn_compute_layerThickness_zMid_from_bottomDepth(refLayerTh
             refBottomDepth,refBottomDepth(nVertLevels), &
             nVertLevels,nVertLevels,iErr)

        fCell(:) = config_isomip_coriolis_parameter
        fEdge(:) = config_isomip_coriolis_parameter
        fVertex(:) = config_isomip_coriolis_parameter

        landIceFraction(:) = 0.0_RKIND
        landIceSurfaceTemperature(:) = -25.0_RKIND !doesn't matter becau
        modifySSHMask(:) = 0
        landIceMask(:) = 0


        do iCell = 1, nCells
          ! tracers computed using restingThickness with no ice shelf
          x =  xCell(iCell)
          y =  yCell(iCell)

          ! Compute iceDraft by linear fit
          do iFit = 1, 4
            if((y >= yFit(iFit)) .and. (y <= yFit(iFit+1))) then
              ssh(iCell) = (zFit(iFit+1) - zFit(iFit))*(y - yFit(iFit)) 
                         / (yFit(iFit+1) - yFit(iFit)) + zFit(iFit)
              landIceFraction(iCell) = (fracFit(iFit+1) - fracFit(iFit))
                         / (yFit(iFit+1) - yFit(iFit)) + fracFit(iFit)
              exit
            end if
          end do
          if(landIceFraction(iCell) > 0.5_RKIND) then
            landIceMask(iCell) = 1
          else
            landIceFraction(iCell) = 0.0_RKIND
          end if

          if(ssh(iCell) < 0.0_RKIND) then
            modifySSHMask(iCell) = 1
          end if

          if(.not. associated(activeTracers)) then
            call mpas_log_write( 'isomip test case needs activeTracers p
            return
          end if

          activeTracers(index_temperature, :, iCell) = config_isomip_tem
          activeTracers(index_salinity, :, iCell) = config_isomip_salini
          if(associated(debugTracers)) then
            debugTracers(index_tracer1, :, iCell) = 1.0_RKIND
          end if

           ! Set surface temperature restoring value and rate
           ! Value in units of C, piston velocity in units of m/s
           if ( associated(activeTracersSurfaceRestoringValue) ) then
              activeTracersSurfaceRestoringValue(index_temperature, iCel
           end if
           if ( associated(activeTracersPistonVelocity) ) then
              ! only restore where there *isn't* land ice
              activeTracersPistonVelocity(index_temperature, iCell) = (1
                 * config_isomip_temperature_piston_velocity
           end if

           ! Set surface salinity restoring value and rate
           ! Value in units of PSU, piston velocity in units of m/s
           if ( associated(activeTracersSurfaceRestoringValue) ) then
              activeTracersSurfaceRestoringValue(index_salinity, iCell) 
           end if
           if ( associated(activeTracersPistonVelocity) ) then
              ! only restore where there *isn't* land ice
              activeTracersPistonVelocity(index_salinity, iCell) = (1.0_
                 * config_isomip_salinity_piston_velocity
           end if

        end do

        block_ptr => block_ptr % next
      end do

      deallocate(columnThicknessFraction)


      ! compute the vertical grid (layerThickness, restingThickness, max
      !  based on ssh, bottomDepth and refBottomDepth
      call ocn_init_ssh_and_landIcePressure_vertical_grid(domain, iErr)

      if(iErr .ne. 0) then
        call mpas_log_write( 'ocn_init_ssh_and_landIcePressure_vertical_
        return
      end if

      ! compute or update the land-ice pressure (or possibly SSH), also 
      ! If this is the initial guess, the vertical grid and activeTracer
      call ocn_init_ssh_and_landIcePressure_balance(domain, iErr)

      if(iErr .ne. 0) then
         call mpas_log_write( 'ocn_init_ssh_and_landIcePressure_balance 
         return
      end if

      block_ptr => domain % blocklist
      do while(associated(block_ptr))
        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool
        call mpas_pool_get_subpool(block_ptr % structs, 'diagnostics', d

        call ocn_compute_Haney_number(domain, iErr)

        if(iErr .ne. 0) then
           call mpas_log_write( 'ocn_compute_Haney_number failed.', MPAS
           return
        end if

        block_ptr => block_ptr % next
      end do

   !--------------------------------------------------------------------

   end subroutine ocn_init_setup_isomip!}}}

!***********************************************************************
!
!  routine ocn_init_validate_isomip
!
!> \brief   Validation for ISOMIP test cases
!> \author  Xylar Asay-Davis
!> \date    06/01/2015
!> \details
!>  This routine validates the configuration options for the ISOMIP test
!
!-----------------------------------------------------------------------

   subroutine ocn_init_validate_isomip(configPool, packagePool, iocontex

   !--------------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: configPool, packagePool

      type (mpas_io_context_type), intent(inout) :: iocontext

      integer, intent(out) :: iErr

      character (len=StrKIND), pointer :: config_init_configuration, &
        config_isomip_vertical_level_distribution

      integer, pointer :: config_vert_levels, config_isomip_vert_levels

      iErr = 0

      call mpas_pool_get_config(configPool, 'config_init_configuration',

      if(trim(config_init_configuration) .ne. trim('isomip')) return

      call mpas_pool_get_config(configPool, 'config_vert_levels', config
      call mpas_pool_get_config(configPool, 'config_isomip_vert_levels',

      if(config_vert_levels <= 0 .and. config_isomip_vert_levels > 0) th
         config_vert_levels = config_isomip_vert_levels
      else if (config_vert_levels <= 0) then
         call mpas_log_write( 'Validation failed for isomip. Not given a
         iErr = 1
      end if

      call mpas_pool_get_config(configPool, 'config_isomip_vertical_leve

      if((trim(config_isomip_vertical_level_distribution) .ne. "constant
         .and. (trim(config_isomip_vertical_level_distribution) .ne. "bo
         call mpas_log_write( 'Validation failed for isomip. Bad vertica
         iErr = 1
         return
      end if



   !--------------------------------------------------------------------

   end subroutine ocn_init_validate_isomip!}}}


!***********************************************************************

end module ocn_init_isomip

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
