! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_init_isomip_plus
!
!> \brief MPAS ocean initialize case -- ISOMIP+
!> \author Xylar Asay-Davis
!> \date   07/21/2015
!> \details
!>  This module contains the routines for initializing the
!>  the ISOMIP+ experiments
!
!-----------------------------------------------------------------------

module ocn_init_isomip_plus

   use mpas_kind_types
   use mpas_io_units
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants
   use mpas_io
   use mpas_io_streams
   use mpas_dmpar

   use ocn_constants

   use ocn_init_cell_markers

   use ocn_init_vertical_grids
   use ocn_init_ssh_and_landIcePressure
   use ocn_init_interpolation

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

   public :: ocn_init_setup_isomip_plus, &
             ocn_init_validate_isomip_plus

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   integer :: nyTopo, nxTopo
   type (field1DReal) :: topoY, topoX
   type (field2DReal) :: iceTopoIC, bedTopoIC, oceanFracTopoIC, &
                         floatingFracTopoIC, smoothedDraftMaskTopoIC

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_setup_isomip_plus
!
!> \brief   Setup for ISOMIP+ experiments
!> \author  Xylar Asay-Davis
!> \date    07/21/2015
!> \details
!>  This routine sets up the initial conditions for the ISOMIP+ experime
!
!-----------------------------------------------------------------------

   subroutine ocn_init_setup_isomip_plus(domain, iErr)!{{{

   !--------------------------------------------------------------------

      type (domain_type), intent(inout) :: domain
      type (mpas_pool_type), pointer :: meshPool, statePool, diagnostics
                                        verticalMeshPool, forcingPool, &
                                        tracersPool
      type (mpas_pool_type), pointer :: tracersInteriorRestoringFieldsPo

      integer, intent(out) :: iErr

      character (len=StrKIND), pointer :: config_init_configuration, &
                                          config_isomip_plus_vertical_le
                                          config_land_ice_flux_mode

      real(kind=RKIND), pointer :: config_isomip_plus_max_bottom_depth, 
                                   config_isomip_plus_init_top_temp, &
                                   config_isomip_plus_init_bot_temp, &
                                   config_isomip_plus_init_top_sal, &
                                   config_isomip_plus_init_bot_sal, &
                                   config_isomip_plus_restore_top_temp, 
                                   config_isomip_plus_restore_bot_temp, 
                                   config_isomip_plus_restore_top_sal, &
                                   config_isomip_plus_restore_bot_sal, &
                                   config_isomip_plus_restore_rate, &
                                   config_isomip_plus_restore_evap_rate,
                                   config_isomip_plus_restore_xMin, &
                                   config_isomip_plus_restore_xMax, &
                                   config_isomip_plus_coriolis_parameter
                                   config_isomip_plus_effective_density

      type (block_type), pointer :: block_ptr

      logical, pointer :: on_a_sphere

      integer, pointer :: nCells, nVertLevels
      integer, pointer :: index_temperature, index_salinity, index_trace

      integer, dimension(:), pointer :: maxLevelCell

      real(kind=RKIND), dimension(:), pointer :: refBottomDepth, &
                                                 fCell, fEdge, fVertex, 
                                                 refZMid, refLayerThickn

      real(kind=RKIND), dimension(:,:), pointer :: zMid
      real(kind=RKIND), dimension(:,:), pointer :: layerThickness
      real(kind=RKIND), dimension(:,:,:), pointer :: activeTracers
      real(kind=RKIND), dimension(:,:,:), pointer :: debugTracers

      real(kind=RKIND), dimension(:,:,:), pointer :: activeTracersInteri
      real (kind=RKIND), dimension(:), pointer :: evaporationFlux, seaIc


      real(kind=RKIND), dimension(:), pointer :: columnThicknessFraction

      integer :: iCell, k
      real(kind=RKIND) :: frac, evapRate

      iErr = 0

      call mpas_pool_get_config(domain % configs, 'config_init_configura

      if (trim(config_init_configuration) /= "isomip_plus") return

      call mpas_pool_get_config(domain % configs, 'config_land_ice_flux_

      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)

      if ( on_a_sphere ) call mpas_log_write('ISOMIP+ can only be applie

      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_ve
         config_isomip_plus_vertical_level_distribution)
      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_ma
      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_in
      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_in
      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_in
      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_in
      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_re
      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_re
      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_re
      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_re
      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_re
      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_re
      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_re
      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_re
      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_co
      call mpas_pool_get_config(domain % configs, 'config_isomip_plus_ef


      allocate(columnThicknessFraction(nVertLevels))
      if(trim(config_isomip_plus_vertical_level_distribution) == "consta
         columnThicknessFraction(:) = 1.0_RKIND/nVertLevels
      end if

      block_ptr => domain % blocklist
      do while(associated(block_ptr))
        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool
        call mpas_pool_get_subpool(block_ptr % structs, 'verticalMesh', 
        call mpas_pool_get_array(meshPool, 'refBottomDepth', refBottomDe
        call mpas_pool_get_array(verticalMeshPool, 'refLayerThickness', 
        call mpas_pool_get_array(verticalMeshPool, 'refZMid', refZMid)

        ! Set refBottomDepth
        refBottomDepth(1) =  columnThicknessFraction(1)*abs(config_isomi
        do k = 2, nVertLevels
            refBottomDepth(k) = refBottomDepth(k-1) + columnThicknessFra
        end do

        ! Compute refLayerThickness and refZMid
        call ocn_compute_layerThickness_zMid_from_bottomDepth(refLayerTh
             refBottomDepth,refBottomDepth(nVertLevels), &
             nVertLevels,nVertLevels,iErr)

        block_ptr => block_ptr % next
      end do

      call mpas_log_write( 'Reading topography data.')
      call ocn_init_setup_isomip_plus_read_topo(domain, iErr)
      call mpas_log_write( 'Interpolating topography data.')
      call ocn_init_setup_isomip_plus_interpolate_topo(domain, iErr)
      call mpas_log_write( 'Cleaning up topography IC fields')
      call ocn_init_isomip_plus_destroy_topo_fields()

      ! compute the vertical grid (layerThickness, restingThickness, max
      call ocn_init_ssh_and_landIcePressure_vertical_grid(domain, iErr)

      if(iErr .ne. 0) then
        call mpas_log_write( 'ocn_init_ssh_and_landIcePressure_vertical_
        return
      end if

      block_ptr => domain % blocklist
      do while (associated(block_ptr))
        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool
        call mpas_pool_get_subpool(block_ptr % structs, 'state', statePo
        call mpas_pool_get_subpool(block_ptr % structs, 'diagnostics', d

        call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

        call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
        call mpas_pool_get_array(diagnosticsPool, 'zMid', zMid)

        call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
        call mpas_pool_get_array(tracersPool, 'activeTracers', activeTra
        call mpas_pool_get_dimension(tracersPool, 'index_temperature', i
        call mpas_pool_get_dimension(tracersPool, 'index_salinity', inde

        do iCell = 1, nCells
          do k = 1, maxLevelCell(iCell)
            frac = (0.0_RKIND-zMid(k, iCell))/(0.0_RKIND-config_isomip_p
            activeTracers(index_temperature, k, iCell) = (1.0_RKIND - fr
                                                 + frac*config_isomip_pl
            activeTracers(index_salinity, k, iCell) = (1.0_RKIND - frac)
                                              + frac*config_isomip_plus_
          end do
        end do

        block_ptr => block_ptr % next
      end do


      ! compute or update the land-ice pressure (or possibly SSH), also 
      ! If this is the initial guess, the vertical grid and activeTracer
      call ocn_init_ssh_and_landIcePressure_balance(domain, iErr)

      if(iErr .ne. 0) then
        call mpas_log_write( 'ocn_init_ssh_and_landIcePressure_balance f
        return
      end if


      block_ptr => domain % blocklist
      do while (associated(block_ptr))
        call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPool
        call mpas_pool_get_subpool(block_ptr % structs, 'state', statePo
        call mpas_pool_get_subpool(block_ptr % structs, 'diagnostics', d
        call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forci
        call mpas_pool_get_subpool(block_ptr % structs, 'verticalMesh', 

        call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

        call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
        call mpas_pool_get_array(meshPool, 'xCell', xCell)
        call mpas_pool_get_array(meshPool, 'fCell', fCell)
        call mpas_pool_get_array(meshPool, 'fEdge', fEdge)
        call mpas_pool_get_array(meshPool, 'fVertex', fVertex)

        call mpas_pool_get_array(diagnosticsPool, 'zMid', zMid)

        call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
        call mpas_pool_get_array(tracersPool, 'activeTracers', activeTra
        call mpas_pool_get_dimension(tracersPool, 'index_temperature', i
        call mpas_pool_get_dimension(tracersPool, 'index_salinity', inde
        call mpas_pool_get_array(tracersPool, 'debugTracers', debugTrace
        call mpas_pool_get_dimension(tracersPool, 'index_tracer1', index

        call mpas_pool_get_subpool(forcingPool, 'tracersInteriorRestorin
        call mpas_pool_get_array(tracersInteriorRestoringFieldsPool, 'ac
                activeTracersInteriorRestoringRate, 1)
        call mpas_pool_get_array(tracersInteriorRestoringFieldsPool, 'ac
                activeTracersInteriorRestoringValue, 1)

        call mpas_pool_get_array(forcingPool, 'evaporationFlux', evapora
        call mpas_pool_get_array(forcingPool, 'seaIceSalinityFlux', seaI
        call mpas_pool_get_array(forcingPool, 'seaIceHeatFlux', seaIceHe

        if(associated(activeTracersInteriorRestoringValue)) then
          activeTracersInteriorRestoringRate(:,:,:) = 0.0_RKIND
          activeTracersInteriorRestoringValue(:,:,:) = 0.0_RKIND
          do iCell = 1, nCells
            do k = 1, maxLevelCell(iCell)
              frac = (0.0_RKIND-zMid(k, iCell))/(0.0_RKIND-config_isomip
              activeTracersInteriorRestoringValue(index_temperature, k, 
                = (1.0_RKIND - frac)*config_isomip_plus_restore_top_temp
                + frac*config_isomip_plus_restore_bot_temp
              activeTracersInteriorRestoringValue(index_salinity, k, iCe
                = (1.0_RKIND - frac)*config_isomip_plus_restore_top_sal 
                + frac*config_isomip_plus_restore_bot_sal
            end do
            ! fraction of the way between southern and northern boundari
            frac = max((xCell(iCell)-config_isomip_plus_restore_xMin) &
              /(config_isomip_plus_restore_xMax-config_isomip_plus_resto
            ! restoring rate converted from 1/days to 1/s
            activeTracersInteriorRestoringRate(:,:,iCell) = frac*config_
          end do
        end if

        if(associated(evaporationFlux) .and. associated(seaIceSalinityFl
            .and. associated(seaIceHeatFlux)) then
          do iCell = 1, nCells
            if((xCell(iCell) >= config_isomip_plus_restore_xMin)  &
                .and. (xCell(iCell) <= config_isomip_plus_restore_xMax))
              ! convert to m/s, negative for evaporation rather than pre
              evapRate = -config_isomip_plus_restore_evap_rate/31536000.
              evaporationFlux(iCell) = rho_sw*evapRate
              ! associated salt flux in kg/m^2/s of salt
              seaIceSalinityFlux(iCell) = evapRate*config_isomip_plus_re
              ! associated heat flux in W/m^2
              seaIceHeatFlux(iCell) = evapRate*config_isomip_plus_restor
            else
              evaporationFlux(iCell) = 0.0_RKIND
              seaIceSalinityFlux(iCell) = 0.0_RKIND
              seaIceHeatFlux(iCell) = 0.0_RKIND
            end if
          end do
        end if

        if(associated(debugTracers)) then
          debugTracers(index_tracer1,:,:) = 1.0_RKIND
        end if

        call ocn_mark_maxlevelcell(meshPool, iErr)

        ! Set Coriolis parameters
        fCell(:) = config_isomip_plus_coriolis_parameter
        fEdge(:) = config_isomip_plus_coriolis_parameter
        fVertex(:) = config_isomip_plus_coriolis_parameter

        if(config_land_ice_flux_mode == 'coupled') then
          call mpas_pool_get_array(statePool, 'effectiveDensityInLandIce
          effectiveDensityInLandIce(:) = config_isomip_plus_effective_de
        end if

        block_ptr => block_ptr % next
      end do

      call ocn_compute_Haney_number(domain, iErr)

      if(iErr .ne. 0) then
        call mpas_log_write( 'ocn_compute_Haney_number failed.', MPAS_LO
        return
      end if

   !--------------------------------------------------------------------

   end subroutine ocn_init_setup_isomip_plus!}}}

!***********************************************************************
!
!  routine ocn_init_setup_isomip_plus_read_topo
!
!> \brief   Read the topography IC file
!> \author  Xylar Asay-Davis
!> \date    07/21/2015
!> \details
!>  This routine reads the topography IC file, including x and y coordin
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_isomip_plus_read_topo(domain, iErr)!{{{
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (block_type), pointer :: block_ptr

       type (MPAS_Stream_type) :: topographyStream

       character (len=StrKIND), pointer :: config_isomip_plus_topography

       integer :: iY, iX

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_isomip_plus_t

       ! Define stream for depth levels
       call MPAS_createStream(topographyStream, domain % iocontext, conf
          MPAS_IO_NETCDF, MPAS_IO_READ, ierr=iErr)

       ! Setup topoY, topoX, bedTopoIC and iceTopoIC fields for stream t
       topoY % fieldName = 'y'
       topoY % dimSizes(1) = nyTopo
       topoY % dimNames(1) = 'y'
       topoY % isVarArray = .false.
       topoY % isPersistent = .true.
       topoY % isActive = .true.
       topoY % hasTimeDimension = .false.
       topoY % block => domain % blocklist
       allocate(topoY % attLists(1))
       allocate(topoY % array(nyTopo))

       topoX % fieldName = 'x'
       topoX % dimSizes(1) = nxTopo
       topoX % dimNames(1) = 'x'
       topoX % isVarArray = .false.
       topoX % isPersistent = .true.
       topoX % isActive = .true.
       topoX % hasTimeDimension = .false.
       topoX % block => domain % blocklist
       allocate(topoX % attLists(1))
       allocate(topoX % array(nxTopo))

       bedTopoIC % fieldName = 'Z_bed'
       bedTopoIC % dimSizes(1) = nxTopo
       bedTopoIC % dimSizes(2) = nyTopo
       bedTopoIC % dimNames(1) = 'x'
       bedTopoIC % dimNames(2) = 'y'
       bedTopoIC % isVarArray = .false.
       bedTopoIC % isPersistent = .true.
       bedTopoIC % isActive = .true.
       bedTopoIC % hasTimeDimension = .false.
       bedTopoIC % block => domain % blocklist
       allocate(bedTopoIC % attLists(1))
       allocate(bedTopoIC % array(nxTopo, nyTopo))

       iceTopoIC % fieldName = 'Z_ice_draft'
       iceTopoIC % dimSizes(1) = nxTopo
       iceTopoIC % dimSizes(2) = nyTopo
       iceTopoIC % dimNames(1) = 'x'
       iceTopoIC % dimNames(2) = 'y'
       iceTopoIC % isVarArray = .false.
       iceTopoIC % isPersistent = .true.
       iceTopoIC % isActive = .true.
       iceTopoIC % hasTimeDimension = .false.
       iceTopoIC % block => domain % blocklist
       allocate(iceTopoIC % attLists(1))
       allocate(iceTopoIC % array(nxTopo, nyTopo))

       ! ocean fraction is 1.0 - landFraction
       oceanFracTopoIC % fieldName = 'landFraction'
       oceanFracTopoIC % dimSizes(1) = nxTopo
       oceanFracTopoIC % dimSizes(2) = nyTopo
       oceanFracTopoIC % dimNames(1) = 'x'
       oceanFracTopoIC % dimNames(2) = 'y'
       oceanFracTopoIC % isVarArray = .false.
       oceanFracTopoIC % isPersistent = .true.
       oceanFracTopoIC % isActive = .true.
       oceanFracTopoIC % hasTimeDimension = .false.
       oceanFracTopoIC % block => domain % blocklist
       allocate(oceanFracTopoIC % attLists(1))
       allocate(oceanFracTopoIC % array(nxTopo, nyTopo))

       floatingFracTopoIC % fieldName = 'floatingIceFraction'
       floatingFracTopoIC % dimSizes(1) = nxTopo
       floatingFracTopoIC % dimSizes(2) = nyTopo
       floatingFracTopoIC % dimNames(1) = 'x'
       floatingFracTopoIC % dimNames(2) = 'y'
       floatingFracTopoIC % isVarArray = .false.
       floatingFracTopoIC % isPersistent = .true.
       floatingFracTopoIC % isActive = .true.
       floatingFracTopoIC % hasTimeDimension = .false.
       floatingFracTopoIC % block => domain % blocklist
       allocate(floatingFracTopoIC % attLists(1))
       allocate(floatingFracTopoIC % array(nxTopo, nyTopo))

       smoothedDraftMaskTopoIC % fieldName = 'smoothedDraftMask'
       smoothedDraftMaskTopoIC % dimSizes(1) = nxTopo
       smoothedDraftMaskTopoIC % dimSizes(2) = nyTopo
       smoothedDraftMaskTopoIC % dimNames(1) = 'x'
       smoothedDraftMaskTopoIC % dimNames(2) = 'y'
       smoothedDraftMaskTopoIC % isVarArray = .false.
       smoothedDraftMaskTopoIC % isPersistent = .true.
       smoothedDraftMaskTopoIC % isActive = .true.
       smoothedDraftMaskTopoIC % hasTimeDimension = .false.
       smoothedDraftMaskTopoIC % block => domain % blocklist
       allocate(smoothedDraftMaskTopoIC % attLists(1))
       allocate(smoothedDraftMaskTopoIC % array(nxTopo, nyTopo))

       ! Add topoY, topoX, bedTopoIC and iceTopoIC fields to stream
       call MPAS_streamAddField(topographyStream, topoY, iErr)
       call MPAS_streamAddField(topographyStream, topoX, iErr)
       call MPAS_streamAddField(topographyStream, bedTopoIC, iErr)
       call MPAS_streamAddField(topographyStream, iceTopoIC, iErr)
       call MPAS_streamAddField(topographyStream, oceanFracTopoIC, iErr)
       call MPAS_streamAddField(topographyStream, floatingFracTopoIC, iE
       call MPAS_streamAddField(topographyStream, smoothedDraftMaskTopoI

       ! Read stream
       call MPAS_readStream(topographyStream, 1, iErr)

       ! Close stream
       call MPAS_closeStream(topographyStream)

       ! we read in the land fraction, and oceanFrac = 1.0 - landFractio
       oceanFracTopoIC % array(:,:) = 1.0_RKIND - oceanFracTopoIC % arra

    end subroutine ocn_init_setup_isomip_plus_read_topo!}}}

!***********************************************************************
!
!  routine ocn_init_setup_isomip_plus_interpolate_topo
!
!> \brief   Interpolate the topography IC to MPAS mesh
!> \author  Xylar Asay-Davis
!> \date    07/21/2015
!> \details
!>  This routine interpolates topography data to the MPAS mesh. Currentl
!>   uses a bilinear interpolation
!
!-----------------------------------------------------------------------

    subroutine ocn_init_setup_isomip_plus_interpolate_topo(domain, iErr)
       type (domain_type), intent(inout) :: domain
       integer, intent(out) :: iErr

       type (block_type), pointer :: block_ptr

       type (mpas_pool_type), pointer :: meshPool, verticalMeshPool, &
                                         forcingPool, diagnosticsPool, &
                                         statePool

       real (kind=RKIND), dimension(:), pointer :: yCell, xCell, bottomD
                                                   ssh, landIceFraction,
                                                   bottomDepthObserved

       integer, pointer :: nCells, nVertLevels

       integer, dimension(:), pointer :: maxLevelCell, modifySSHMask

       integer :: iCell, k, maxLevel

       integer, pointer :: config_isomip_plus_minimum_levels
       real(kind=RKIND), pointer :: config_isomip_plus_min_column_thickn

       real (kind=RKIND) :: depth

       iErr = 0

       call mpas_pool_get_config(domain % configs, 'config_isomip_plus_m
          config_isomip_plus_minimum_levels)
       call mpas_pool_get_config(domain % configs, 'config_isomip_plus_m
          config_isomip_plus_min_column_thickness)
       call mpas_pool_get_config(domain % configs, 'config_isomip_plus_m

       ! weight bed topo and ice draft by the fraction of ocean before i
       bedTopoIC % array(:,:) = bedTopoIC % array(:,:) * oceanFracTopoIC
       iceTopoIC % array(:,:) = iceTopoIC % array(:,:) * oceanFracTopoIC

       block_ptr => domain % blocklist
       do while(associated(block_ptr))
          call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshPo
          call mpas_pool_get_subpool(block_ptr % structs, 'forcing', for
          call mpas_pool_get_subpool(block_ptr % structs, 'diagnostics',
          call mpas_pool_get_subpool(block_ptr % structs, 'state', state

          call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
          call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLev

          call mpas_pool_get_array(meshPool, 'yCell', yCell)
          call mpas_pool_get_array(meshPool, 'xCell', xCell)
          call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDepth)
          call mpas_pool_get_array(meshPool, 'refBottomDepth', refBottom
          call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCel
          call mpas_pool_get_array(meshPool, 'bottomDepthObserved', bott
          call mpas_pool_get_array(meshPool, 'oceanFracObserved', oceanF

          call mpas_pool_get_array(statePool, 'ssh', ssh, 1)
          call mpas_pool_get_array(diagnosticsPool, 'modifySSHMask', mod
          call mpas_pool_get_array(forcingPool, 'landIceFraction', landI


          ! use landIceFraction as temporary storage here
          call ocn_init_interpolation_bilinear_horiz(topoX % array, topo
                                                     smoothedDraftMaskTo
                                                     xCell, yCell, landI

          do iCell = 1,nCells
            if(landIceFraction(iCell) > 0.01_RKIND) then
              modifySSHMask(iCell) = 1
            else
              modifySSHMask(iCell) = 0
            end if
          end do

          call ocn_init_interpolation_bilinear_horiz(topoX % array, topo
                                                     oceanFracTopoIC % a
                                                     xCell, yCell, ocean

          call ocn_init_interpolation_bilinear_horiz(topoX % array, topo
                                                     floatingFracTopoIC 
                                                     xCell, yCell, landI

          call ocn_init_interpolation_bilinear_horiz(topoX % array, topo
                                                     bedTopoIC % array, 
                                                     xCell, yCell, botto

          bottomDepthObserved(:) = -bottomDepthObserved(:)

          call ocn_init_interpolation_bilinear_horiz(topoX % array, topo
                                                     iceTopoIC % array, 
                                                     xCell, yCell, ssh, 

          do iCell = 1,nCells
            if(oceanFracObserved(iCell) > config_isomip_plus_min_ocean_f
              ! we multiplied by the fraction of ocean before; divide by
              bottomDepthObserved(iCell) = bottomDepthObserved(iCell)/oc
            else
              bottomDepthObserved(iCell) = 0.0_RKIND
            end if

            if(bottomDepthObserved(iCell) > 0.0_RKIND) then
              ! we multiplied by the fraction of ocean before; divide by
              ssh(iCell) = ssh(iCell)/oceanFracObserved(iCell)
              ! bottomDepth is lowered (increased) if necessary to accom
              bottomDepth(iCell) = max(bottomDepthObserved(iCell),-ssh(i
              ! landIceFraction is the fraction of the *ocean* that is c
              ! by the fraction of the cell that is ocean
              landIceFraction(iCell) = landIceFraction(iCell)/oceanFracO

              if(landIceFraction(iCell) < 0.5_RKIND) then
                 landIceFraction(iCell) = 0.0_RKIND
              end if

              maxLevelCell(iCell) = -1
              do k = 1, nVertLevels
                depth = refBottomDepth(k)

                if (depth >= bottomDepth(iCell)) then
                  maxLevelCell(iCell) = k
                  exit
                end if
              end do

              if (maxLevelCell(iCell) == -1) then
                maxLevelCell(iCell) = nVertLevels
                bottomDepth(iCell) = refBottomDepth( nVertLevels )
                ! this time we may need to raise the ssh if the column i
                ssh(iCell) = max(ssh(iCell), -bottomDepth(iCell)+config_
              else if (maxLevelCell(iCell) <= config_isomip_plus_minimum
                maxLevelCell(iCell) = config_isomip_plus_minimum_levels
                bottomDepth(iCell) = refBottomDepth( config_isomip_plus_
              end if

            else ! not an ocean cell
              bottomDepth(iCell) = 0.0_RKIND
              maxLevelCell(iCell) = -1
              ssh(iCell) = 0.0_RKIND
              landIceFraction(iCell) = 0.0_RKIND
              modifySSHMask(iCell) = 0
            end if
          end do !iCell

          ! Enforce minimum number of layers in ocean cells.
          do iCell = 1, nCells
              if (maxLevelCell(iCell) > 0 .and. maxLevelCell(iCell) < co
                  maxLevelCell(iCell) = config_isomip_plus_minimum_level
                  bottomDepth(iCell) = refBottomDepth(config_isomip_plus
              end if
          end do

          block_ptr => block_ptr % next
       end do

    end subroutine ocn_init_setup_isomip_plus_interpolate_topo!}}}

!***********************************************************************
!
!  routine ocn_init_isomip_plus_destroy_topo_fields
!
!> \brief   Topography field cleanup routine
!> \author  Xylar Asay-Davis
!> \date    07/21/2015
!> \details
!>  This routine destroys the fields that were created to hold topograph
!>  initial condition information
!
!-----------------------------------------------------------------------

    subroutine ocn_init_isomip_plus_destroy_topo_fields()!{{{
        deallocate(bedTopoIC % array)
        deallocate(iceTopoIC % array)
        deallocate(oceanFracTopoIC % array)
        deallocate(floatingFracTopoIC % array)
        deallocate(topoY % array)
        deallocate(topoX % array)
    end subroutine ocn_init_isomip_plus_destroy_topo_fields!}}}

!***********************************************************************
!
!  routine ocn_init_validate_isomip_plus
!
!> \brief   Validation for ISOMIP+ experiments
!> \author  Xylar Asay-Davis
!> \date    07/21/2015
!> \details
!>  This routine validates the configuration options for the ISOMIP+ exp
!
!-----------------------------------------------------------------------

   subroutine ocn_init_validate_isomip_plus(configPool, packagePool, ioc

   !--------------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: configPool, packagePool
      type (mpas_io_context_type), intent(inout), target :: iocontext
      integer, intent(out) :: iErr

      type (mpas_io_context_type), pointer :: iocontext_ptr

      type (MPAS_IO_Handle_type) :: inputFile

      character (len=StrKIND), pointer :: config_init_configuration, &
                                          config_isomip_plus_topography_
                                          config_isomip_plus_vertical_le
                                          config_land_ice_flux_mode

      integer, pointer :: config_vert_levels, config_isomip_plus_vert_le

      iErr = 0

      iocontext_ptr => iocontext

      call mpas_pool_get_config(configPool, 'config_init_configuration',
      if(config_init_configuration .ne. trim('isomip_plus')) return


      call mpas_pool_get_config(configPool, 'config_land_ice_flux_mode',
      if(config_land_ice_flux_mode .ne. 'standalone' .and. config_land_i
         call mpas_log_write( 'Validation failed for isomip_plus. config
            ' be standalone or coupled.', MPAS_LOG_CRIT)
         iErr = 1
         return
      end if

      call mpas_pool_get_config(configPool, 'config_vert_levels', config
      call mpas_pool_get_config(configPool, 'config_isomip_plus_vert_lev

      if(config_vert_levels <= 0 .and. config_isomip_plus_vert_levels > 
         config_vert_levels = config_isomip_plus_vert_levels
      else if (config_vert_levels <= 0) then
         call mpas_log_write( 'Validation failed for isomip_plus. Not gi
         iErr = 1
         return
      end if

      call mpas_pool_get_config(configPool, 'config_isomip_plus_vertical
         config_isomip_plus_vertical_level_distribution)

      if(trim(config_isomip_plus_vertical_level_distribution) .ne. "cons
         call mpas_log_write( 'Validation failed for isomip_plus. Bad ve
         iErr = 1
         return
      end if


      call mpas_pool_get_config(configPool, 'config_isomip_plus_topograp

      if (trim(config_isomip_plus_topography_file) == 'none') then
         call mpas_log_write( 'Validation failed for ISOMIP+. Invalid fi
         iErr = 1
         return
      end if

      inputFile = MPAS_io_open(config_isomip_plus_topography_file, MPAS_
      if(iErr > 0) then
         call mpas_log_write( 'Validation failed for isomip_plus. Could 
            trim(config_isomip_plus_topography_file) , MPAS_LOG_CRIT)
         return
      end if

      call MPAS_io_inq_dim(inputFile, 'x', nxTopo, iErr)
      if(iErr /= 0) then
         call mpas_log_write( 'Validation failed for isomip_plus. Could 
            trim(config_isomip_plus_topography_file) , MPAS_LOG_CRIT)
         return
      end if

      call MPAS_io_inq_dim(inputFile, 'y', nyTopo, iErr)
      if(iErr /= 0) then
         call mpas_log_write( 'Validation failed for isomip_plus. Could 
            trim(config_isomip_plus_topography_file) , MPAS_LOG_CRIT)
         return
      end if

      call MPAS_io_close(inputFile, iErr)
      if(iErr /= 0) then
         call mpas_log_write( 'Validation failed for isomip_plus. Could 
            trim(config_isomip_plus_topography_file), MPAS_LOG_CRIT)
         return
      end if

   !--------------------------------------------------------------------

   end subroutine ocn_init_validate_isomip_plus!}}}

!***********************************************************************

end module ocn_init_isomip_plus

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
