! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_init_sub_ice_shelf_2D
!
!> \brief MPAS ocean initialize case -- sub_ice_shelf_2D
!> \author Mark Petersen
!> \date   9/2/2015
!
!-----------------------------------------------------------------------

module ocn_init_sub_ice_shelf_2D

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

   public :: ocn_init_setup_sub_ice_shelf_2D, &
             ocn_init_validate_sub_ice_shelf_2D

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

 contains

   !********************************************************************
   !
   !  routine ocn_init_setup_sub_ice_shelf_2D
   !
   !> \brief   Setup for this initial condition
   !> \author  Mark Petersen
   !> \date    9/2/2015
   !> \details
   !>  This routine sets up the initial conditions for this case.
   !
   !--------------------------------------------------------------------

   subroutine ocn_init_setup_sub_ice_shelf_2D(domain, iErr)!{{{
     !------------------------------------------------------------------

     type (domain_type), intent(inout) :: domain
     integer, intent(out) :: iErr
     real (kind=RKIND) :: yMin, yMax, xMin, xMax, dcEdgeMin, dcEdgeMinGl
     real (kind=RKIND) :: yMinGlobal, yMaxGlobal, yMidGlobal, xMinGlobal
     real (kind=RKIND) :: totalSubIceThickness, y1,y2,y3, d1,d2,d3, surf

     type (block_type), pointer :: block_ptr

     type (mpas_pool_type), pointer :: meshPool
     type (mpas_pool_type), pointer :: statePool
     type (mpas_pool_type), pointer :: tracersPool
     type (mpas_pool_type), pointer :: forcingPool
     type (mpas_pool_type), pointer :: verticalMeshPool

     integer :: iCell, k, idx

     ! Define config variable pointers
     character (len=StrKIND), pointer :: config_init_configuration, conf
     real (kind=RKIND), pointer :: config_sub_ice_shelf_2D_bottom_depth,
          config_sub_ice_shelf_2D_cavity_thickness, config_sub_ice_shelf
          config_sub_ice_shelf_2D_surface_salinity, config_sub_ice_shelf
          config_sub_ice_shelf_2D_y1, config_sub_ice_shelf_2D_y2,config_

     ! Define dimension pointers
     integer, pointer :: nCellsSolve, nEdgesSolve, nVertLevels, nVertLev
     integer, pointer :: index_temperature, index_salinity

     ! Define variable pointers
     integer, dimension(:), pointer :: maxLevelCell, modifySSHMask, land
     real (kind=RKIND), dimension(:), pointer :: xCell, yCell,refBottomD
          vertCoordMovementWeights, bottomDepth, &
          fCell, fEdge, fVertex, dcEdge, refLayerThickness
     real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers

     ! Define local interfaceLocations variable
     real (kind=RKIND), dimension(:), pointer :: interfaceLocations

     logical, pointer :: on_a_sphere

     type (mpas_pool_type), pointer :: diagnosticsPool
     real(kind=RKIND), dimension(:), pointer :: landIceFraction, ssh
     real (kind=RKIND), dimension(:,:), pointer :: zMid

     iErr = 0

     call mpas_pool_get_config(ocnConfigs, 'config_init_configuration', 
     if(config_init_configuration .ne. trim('sub_ice_shelf_2D')) return

     call mpas_pool_get_config(ocnConfigs, 'config_vertical_grid', confi
     call mpas_pool_get_config(ocnConfigs, 'config_sub_ice_shelf_2D_bott
     call mpas_pool_get_config(ocnConfigs, 'config_sub_ice_shelf_2D_cavi
     call mpas_pool_get_config(ocnConfigs, 'config_sub_ice_shelf_2D_edge
     call mpas_pool_get_config(ocnConfigs, 'config_sub_ice_shelf_2D_temp
     call mpas_pool_get_config(ocnConfigs, 'config_sub_ice_shelf_2D_surf
     call mpas_pool_get_config(ocnConfigs, 'config_sub_ice_shelf_2D_bott
     call mpas_pool_get_config(ocnConfigs, 'config_sub_ice_shelf_2D_y1',
     call mpas_pool_get_config(ocnConfigs, 'config_sub_ice_shelf_2D_y2',
     call mpas_pool_get_config(ocnConfigs, 'config_sub_ice_shelf_2D_slop

     ! points 1 and 2 are where angles on ice shelf are located.
     ! point 3 is at the surface.
     ! d variables are total water thickness below ice shelf.
     y1=config_sub_ice_shelf_2D_y1
     y2=config_sub_ice_shelf_2D_y2
     y3=config_sub_ice_shelf_2D_y2 + config_sub_ice_shelf_2D_edge_width
     d1=config_sub_ice_shelf_2D_cavity_thickness
     d2=config_sub_ice_shelf_2D_cavity_thickness+config_sub_ice_shelf_2D
     d3=config_sub_ice_shelf_2D_bottom_depth

     bottomSalinity = config_sub_ice_shelf_2D_bottom_salinity
     surfaceSalinity = config_sub_ice_shelf_2D_surface_salinity

     ! Determine vertical grid for configuration
     call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', me
     call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
     call mpas_pool_get_dimension(meshPool, 'nVertLevelsP1', nVertLevels
     call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)

     if ( on_a_sphere ) call mpas_log_write('The sub_ice_shelf_2D config
          // 'only be applied to a planar mesh. Exiting...', MPAS_LOG_CR

     allocate(interfaceLocations(nVertLevelsP1))
     call ocn_generate_vertical_grid( config_vertical_grid, interfaceLoc

     ! Initalize min/max values to large positive and negative values
     yMin = 1.0E10_RKIND
     yMax = -1.0E10_RKIND
     xMin = 1.0E10_RKIND
     xMax = -1.0E10_RKIND
     dcEdgeMin = 1.0E10_RKIND

     ! Determine local min and max values.
     block_ptr => domain % blocklist
     do while(associated(block_ptr))
        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool

        call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolv
        call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolv

        call mpas_pool_get_array(meshPool, 'xCell', xCell)
        call mpas_pool_get_array(meshPool, 'yCell', yCell)
        call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)

        yMin = min( yMin, minval(yCell(1:nCellsSolve)))
        yMax = max( yMax, maxval(yCell(1:nCellsSolve)))
        xMin = min( xMin, minval(xCell(1:nCellsSolve)))
        xMax = max( xMax, maxval(xCell(1:nCellsSolve)))
        dcEdgeMin = min( dcEdgeMin, minval(dcEdge(1:nEdgesSolve)))

        block_ptr => block_ptr % next
     end do

     ! Determine global min and max values.
     call mpas_dmpar_min_real(domain % dminfo, yMin, yMinGlobal)
     call mpas_dmpar_max_real(domain % dminfo, yMax, yMaxGlobal)
     call mpas_dmpar_min_real(domain % dminfo, xMin, xMinGlobal)
     call mpas_dmpar_max_real(domain % dminfo, xMax, xMaxGlobal)
     call mpas_dmpar_min_real(domain % dminfo, dcEdgeMin, dcEdgeMinGloba

     block_ptr => domain % blocklist
     do while(associated(block_ptr))
        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool
        call mpas_pool_get_subpool(block_ptr % structs, 'state', statePo
        call mpas_pool_get_subpool(block_ptr % structs, 'verticalMesh', 
        call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forci
        call mpas_pool_get_subpool(block_ptr % structs, 'diagnostics', d

        call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

        call mpas_pool_get_array(meshPool, 'xCell', xCell)
        call mpas_pool_get_array(meshPool, 'yCell', yCell)
        call mpas_pool_get_array(meshPool, 'refBottomDepth', refBottomDe
        call mpas_pool_get_array(meshPool, 'vertCoordMovementWeights', v
        call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDepth)
        call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)

        call mpas_pool_get_array(verticalMeshPool, 'refZMid', refZMid)
        call mpas_pool_get_array(verticalMeshPool, 'refLayerThickness', 

        call mpas_pool_get_array(forcingPool, 'landIceFraction', landIce
        call mpas_pool_get_array(forcingPool, 'landIceMask', landIceMask

        call mpas_pool_get_array(statePool, 'ssh', ssh, 1)
        call mpas_pool_get_array(diagnosticsPool, 'modifySSHMask', modif
        call ocn_mark_north_boundary(meshPool, yMaxGlobal, dcEdgeMinGlob
        call ocn_mark_south_boundary(meshPool, yMinGlobal, dcEdgeMinGlob

        ! Set refBottomDepth and refZMid
        do k = 1, nVertLevels
           refBottomDepth(k) = config_sub_ice_shelf_2D_bottom_depth * in
        end do

        ! Compute refLayerThickness and refZMid
        call ocn_compute_layerThickness_zMid_from_bottomDepth(refLayerTh
             refBottomDepth,refBottomDepth(nVertLevels), &
             nVertLevels,nVertLevels,iErr)

        ! Set vertCoordMovementWeights
        vertCoordMovementWeights(:) = 1.0_RKIND

        maxDepth = refBottomDepth(nVertLevels)

        if(associated(landIceFraction)) &
          landIceFraction(:) = 0.0_RKIND
        modifySSHMask(:) = 0
        if(associated(landIceMask)) &
          landIceMask(:) = 0

        do iCell = 1, nCells
           ! set up sub ice shelf thicknesses
           if (yCell(iCell) < y1 ) then
              totalSubIceThickness = d1
           elseif (yCell(iCell) < y2 ) then
              totalSubIceThickness = d1 + (d2-d1)*(yCell(iCell)-y1)/(y2-
           elseif (yCell(iCell) < y3 ) then
              totalSubIceThickness = d2 + (d3-d2)*(yCell(iCell)-y2)/(y3-
           else
              totalSubIceThickness = d3
           endif
           ssh(iCell) = -config_sub_ice_shelf_2D_bottom_depth + totalSub

           if(ssh(iCell) < 0.0_RKIND) then
              modifySSHMask(iCell) = 1
           end if
        end do

        do iCell = 1, nCells
           if (yCell(iCell) < y3 ) then
              if(associated(landIceFraction)) &
                landIceFraction(iCell) = 1.0_RKIND
              if(associated(landIceMask)) &
                landIceMask(iCell) = 1
           end if

           ! Set bottomDepth
           bottomDepth(iCell) = refBottomDepth(nVertLevels)

           ! Set maxLevelCell
           maxLevelCell(iCell) = nVertLevels
        end do

        block_ptr => block_ptr % next
     end do

     ! compute the vertical grid (layerThickness, restingThickness, maxL
     ! bottomDepth and refBottomDepth
     call ocn_init_ssh_and_landIcePressure_vertical_grid(domain, iErr)

     if(iErr .ne. 0) then
        call mpas_log_write( 'ocn_init_ssh_and_landIcePressure_vertical_
        call mpas_dmpar_finalize(domain % dminfo)
     end if

     block_ptr => domain % blocklist
     do while(associated(block_ptr))
        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool
        call mpas_pool_get_subpool(block_ptr % structs, 'state', statePo
        call mpas_pool_get_subpool(block_ptr % structs, 'diagnostics', d
        call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

        call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

        call mpas_pool_get_dimension(tracersPool, 'index_temperature', i
        call mpas_pool_get_dimension(tracersPool, 'index_salinity', inde

        call mpas_pool_get_array(tracersPool, 'activeTracers', activeTra

        call mpas_pool_get_array(diagnosticsPool, 'zMid', zMid)

        ! compute active tracer fields
        ! If we are constructing an initial guess (rather than reading s
        ! on a vertical grid that has not been displaced by the ssh
        do iCell = 1, nCells
           ! Set temperature
           idx = index_temperature
           do k = 1, nVertLevels
              activeTracers(idx, k, iCell) = config_sub_ice_shelf_2D_tem
           end do

           ! Set up salinity stratification
           idx = index_salinity
           do k = 1, nVertLevels
              activeTracers(idx, k, iCell) = surfaceSalinity + (bottomSa
                                                             * (zMid(k,i
           end do
        end do

        block_ptr => block_ptr % next
     end do

     ! compute or update the land-ice pressure (or possibly SSH), also c
     ! If this is the initial guess, the vertical grid and activeTracers
     call ocn_init_ssh_and_landIcePressure_balance(domain, iErr)

     if(iErr .ne. 0) then
        call mpas_log_write( 'ocn_init_ssh_and_landIcePressure_balance f
        call mpas_dmpar_finalize(domain % dminfo)
     end if

     call ocn_compute_Haney_number(domain, iErr)

     if(iErr .ne. 0) then
        call mpas_log_write( 'ocn_compute_Haney_number failed.', MPAS_LO
        call mpas_dmpar_finalize(domain % dminfo)
     end if

     !------------------------------------------------------------------

   end subroutine ocn_init_setup_sub_ice_shelf_2D!}}}

   !********************************************************************
   !
   !  routine ocn_init_validate_sub_ice_shelf_2D
   !
   !> \brief   Validation for this initial condition
   !> \author  Mark Petersen
   !> \date    9/2/2015
   !> \details
   !>  This routine validates the configuration options for this case.
   !
   !--------------------------------------------------------------------

   subroutine ocn_init_validate_sub_ice_shelf_2D(configPool, packagePool

     !------------------------------------------------------------------
     type (mpas_pool_type), intent(in) :: configPool, packagePool
      type (mpas_io_context_type), intent(inout), target :: iocontext

     integer, intent(out) :: iErr

     character (len=StrKIND), pointer :: config_init_configuration
     integer, pointer :: config_vert_levels, config_sub_ice_shelf_2D_ver

     type (mpas_io_context_type), pointer :: iocontext_ptr

     iocontext_ptr => iocontext

     iErr = 0

     call mpas_pool_get_config(configPool, 'config_init_configuration', 

     if(config_init_configuration .ne. trim('sub_ice_shelf_2D')) return

     call mpas_pool_get_config(configPool, 'config_vert_levels', config_
     call mpas_pool_get_config(configPool, 'config_sub_ice_shelf_2D_vert

     if(config_vert_levels <= 0 .and. config_sub_ice_shelf_2D_vert_level
        config_vert_levels = config_sub_ice_shelf_2D_vert_levels
     else if (config_vert_levels <= 0) then
        call mpas_log_write( 'Validation failed for sub_ice_shelf_2D. No
        iErr = 1
     end if

     !------------------------------------------------------------------

   end subroutine ocn_init_validate_sub_ice_shelf_2D!}}}


   !********************************************************************

 end module ocn_init_sub_ice_shelf_2D

 !||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
 ! vim: foldmethod=marker
