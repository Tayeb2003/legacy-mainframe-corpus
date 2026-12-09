! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_init_sea_mount
!
!> \brief MPAS ocean initialize case -- Sea Mount
!> \author Mark Petersen
!> \date   08/10/15
!> \details
!>  This module contains the routines for initializing the
!>  the sea mount test case
!
!-----------------------------------------------------------------------

module ocn_init_sea_mount

   use mpas_kind_types
   use mpas_io_units
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants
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

   public :: ocn_init_setup_sea_mount, &
             ocn_init_validate_sea_mount

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_setup_sea_mount
!
!> \brief   Setup for sea mount test case
!> \author  Mark Petersen
!> \date    08/10/15
!> \details
!>  This routine sets up the initial conditions for the sea mount test c
!>  It should also ensure the mesh that was input is valid for the confi
!
!-----------------------------------------------------------------------

   subroutine ocn_init_setup_sea_mount(domain, iErr)!{{{

   !--------------------------------------------------------------------

      type (domain_type), intent(inout) :: domain
      integer, intent(out) :: iErr
      real (kind=RKIND) :: yMin, yMax, xMin, xMax, dcEdgeMin, dcEdgeMinG
      real (kind=RKIND) :: yMinGlobal, yMaxGlobal, yMidGlobal, xMinGloba
      real (kind=RKIND) :: densityCell, z, radius

      type (block_type), pointer :: block_ptr

      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: verticalMeshPool
      type (mpas_pool_type), pointer :: tracersPool

      integer :: iCell, k, idx

      ! Define config variable pointers
      character (len=StrKIND), pointer :: config_init_configuration, con
                                          config_sea_mount_stratificatio
      real (kind=RKIND), pointer :: config_sea_mount_width, &
                                    config_sea_mount_bottom_depth, confi
                                    config_sea_mount_density_coef_linear
                                    config_sea_mount_density_gradient_li
                                    config_sea_mount_density_depth_linea
                                    config_sea_mount_density_ref, config
                                    config_sea_mount_salinity, config_se

      ! Define dimension pointers
      integer, pointer :: nCellsSolve, nEdgesSolve, nVertLevels, nVertLe
      integer, pointer :: index_temperature, index_salinity

      ! Define variable pointers
      integer, dimension(:), pointer :: maxLevelCell
      real (kind=RKIND), dimension(:), pointer :: xCell, yCell,refBottom
                                                  vertCoordMovementWeigh
                                                  fCell, fEdge, fVertex,
      real (kind=RKIND), dimension(:,:), pointer :: layerThickness, rest
      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers

      ! Define local interfaceLocations variable
      real (kind=RKIND), dimension(:), pointer :: interfaceLocations

      logical, pointer :: on_a_sphere

      iErr = 0

      call mpas_pool_get_config(ocnConfigs, 'config_init_configuration',

      if(config_init_configuration .ne. trim('sea_mount')) return

      call mpas_pool_get_config(ocnConfigs, 'config_vertical_grid', conf

      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_layer_type
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_stratifica
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_width', co
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_bottom_dep
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_height', c
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_radius', c
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_density_co
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_density_gr
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_density_de
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_density_co
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_density_gr
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_density_de
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_density_re
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_density_al
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_density_Tr
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_salinity',
      call mpas_pool_get_config(ocnConfigs, 'config_sea_mount_coriolis_p

      ! Determine vertical grid for configuration
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_dimension(meshPool, 'nVertLevelsP1', nVertLevel
      call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)

      if ( on_a_sphere ) call mpas_log_write('The sea mount configuratio
           // 'only be applied to a planar mesh. Exiting...', MPAS_LOG_C

      allocate(interfaceLocations(nVertLevelsP1))
      call ocn_generate_vertical_grid( config_vertical_grid, interfaceLo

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
      call mpas_dmpar_min_real(domain % dminfo, dcEdgeMin, dcEdgeMinGlob

      xMidGlobal = (xMinGlobal + xMaxGlobal) * 0.5_RKIND
      yMidGlobal = (yMinGlobal + yMaxGlobal) * 0.5_RKIND

      block_ptr => domain % blocklist
      do while(associated(block_ptr))
        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool
        call mpas_pool_get_subpool(block_ptr % structs, 'state', statePo
        call mpas_pool_get_subpool(block_ptr % structs, 'verticalMesh', 

        call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevel
        call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolv

        call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
        call mpas_pool_get_dimension(tracersPool, 'index_temperature', i
        call mpas_pool_get_dimension(tracersPool, 'index_salinity', inde
        call mpas_pool_get_array(tracersPool, 'activeTracers', activeTra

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

        call mpas_pool_get_array(verticalMeshPool, 'refZMid', refZMid)
        call mpas_pool_get_array(verticalMeshPool, 'restingThickness', r
        call mpas_pool_get_array(verticalMeshPool, 'refLayerThickness', 

        ! mrp note: doubly non-periodic.  Can delete these later.
        call ocn_mark_north_boundary(meshPool, yMaxGlobal, dcEdgeMinGlob
        call ocn_mark_south_boundary(meshPool, yMinGlobal, dcEdgeMinGlob
        call ocn_mark_east_boundary(meshPool, xMaxGlobal, dcEdgeMinGloba
        call ocn_mark_west_boundary(meshPool, xMinGlobal, dcEdgeMinGloba

        ! Set refBottomDepth and refZMid
        do k = 1, nVertLevels
            refBottomDepth(k) = config_sea_mount_bottom_depth * interfac
            refZMid(k) = - 0.5_RKIND * (interfaceLocations(k+1) + interf
        end do

        refLayerThickness(1) = refBottomDepth(1)
        do k = 2, nVertLevels
            refLayerThickness(k) = refBottomDepth(k) - refBottomDepth(k-
        end do

        ! Set vertCoordMovementWeights
        vertCoordMovementWeights(:) = 1.0_RKIND

        do iCell = 1, nCellsSolve

           radius =  sqrt( (xCell(iCell)-xMidGlobal)**2 + (yCell(iCell)-

           ! Set bottomDepth.  See Beckmann and Haidvogel 1993 eqn 12, S
           bottomDepth(iCell) = config_sea_mount_bottom_depth - config_s
                              * exp(-(max(radius-config_sea_mount_radius

           ! Set maxLevelCell and layerThickness
           if ( trim(config_sea_mount_layer_type) == 'z-level' ) then
              maxLevelCell(iCell) = -1
              do k = 1, nVertLevels
                 if (bottomDepth(iCell) .le. refBottomDepth(k)) then
                    maxLevelCell(iCell) = k
                    ! make full cell only:
                    bottomDepth(iCell) = refBottomDepth(k)
                    exit
                 end if
              end do
              do k = 1, maxLevelCell(iCell)
                 layerThickness(k, iCell) = refLayerThickness(k)
              end do
           else if ( trim(config_sea_mount_layer_type) == 'sigma') then
              maxLevelCell(iCell) = nVertLevels
              do k = 1, nVertLevels
                 layerThickness(k, iCell) = bottomDepth(iCell) / nVertLe
              end do
           end if

           ! Set restingThickness
           do k = 1, maxLevelCell(iCell)
              restingThickness(k, iCell) = layerThickness(k, iCell)
           end do

           ! Set stratification using temperature.  See Beckmann and Hai
           idx = index_temperature
           z = 0.0_RKIND
           do k = 1, maxLevelCell(iCell)

              z = z - 0.5_RKIND * layerThickness(k, iCell)

              if ( trim(config_sea_mount_stratification_type) == 'linear
                 densityCell =  config_sea_mount_density_coef_linear - c
                             / config_sea_mount_density_depth_linear
              elseif ( trim(config_sea_mount_stratification_type) == 'ex
                 densityCell = config_sea_mount_density_coef_exp - confi
                             / config_sea_mount_density_depth_exp)
              else
                 call mpas_log_write('MPAS-ocean: Error: Incorrect confi
                                              // config_sea_mount_strati
              end if

              ! Back-solve linear EOS for temperature, with S=S_ref
              ! T = T_ref - (rho - rho_ref)/alpha
              activeTracers(idx, k, iCell) = config_sea_mount_density_Tr
                                           / config_sea_mount_density_al
              z = z - 0.5_RKIND * layerThickness(k, iCell)

           end do

           ! Set salinity
           idx = index_salinity
           activeTracers(idx, :, iCell) = config_sea_mount_salinity

        end do

        ! Set Coriolis parameters
        fCell(:) = config_sea_mount_coriolis_parameter
        fEdge(:) = config_sea_mount_coriolis_parameter
        fVertex(:) = config_sea_mount_coriolis_parameter

        block_ptr => block_ptr % next
      end do

      deallocate(interfaceLocations)

   !--------------------------------------------------------------------

   end subroutine ocn_init_setup_sea_mount!}}}

!***********************************************************************
!
!  routine ocn_init_validate_sea_mount
!
!> \brief   Validation for sea mount test case
!> \author  Mark Petersen
!> \date    08/10/15
!> \details
!>  This routine validates the configuration options for the sea mount t
!
!-----------------------------------------------------------------------

   subroutine ocn_init_validate_sea_mount(configPool, packagePool, iocon

   !--------------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: configPool, packagePool
      type (mpas_io_context_type), intent(inout), target :: iocontext

      integer, intent(out) :: iErr

      character (len=StrKIND), pointer :: config_init_configuration
      integer, pointer :: config_vert_levels, config_sea_mount_vert_leve

      iErr = 0

      call mpas_pool_get_config(configPool, 'config_init_configuration',

      if(config_init_configuration .ne. trim('sea_mount')) return

      call mpas_pool_get_config(configPool, 'config_vert_levels', config
      call mpas_pool_get_config(configPool, 'config_sea_mount_vert_level

      if(config_vert_levels <= 0 .and. config_sea_mount_vert_levels > 0)
         config_vert_levels = config_sea_mount_vert_levels
      else if (config_vert_levels <= 0) then
         call mpas_log_write( 'Validation failed for sea mount. Not give
         iErr = 1
      end if

   !--------------------------------------------------------------------

   end subroutine ocn_init_validate_sea_mount!}}}

!***********************************************************************

end module ocn_init_sea_mount

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
