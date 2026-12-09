! Copyright (c) 2015-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_statistics
!
!> \MPAS land ice global and local statistics
!> \author William Lipscomb
!> \date   22 January 2015
!> \details
!>  This module contains routines for computing glocal and local
!>   statistics and other diagnostic info.
!>  It is based on a similar module in CISM.
!
!-----------------------------------------------------------------------

module li_statistics

   use mpas_derived_types
   use mpas_dmpar
   use mpas_timer
   use mpas_log

   use li_setup
   use li_mask
   use li_constants

   implicit none
   private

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

   public :: li_compute_statistics

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************
   contains

!***********************************************************************
!
!  routine li_compute_statistics
!
!> \brief   Computes global and local statistics
!> \author  William Lipscomb
!> \date    22 January 2015
!> \details
!>  This routine computes global statistics for the full domain, along w
!>  local statistics and diagnostic info for a user-specified grid cell.
!>
!-----------------------------------------------------------------------

   subroutine li_compute_statistics(domain, itimestep)

     implicit none

     ! Input/output arguments
     type (domain_type), intent(inout) :: domain !< Input/Output: domain
     integer, intent(in) :: itimestep   !< Input: current time step coun

     ! Local variables

     type (block_type),     pointer :: block
     type (dm_info),        pointer :: dminfo

     ! pools
     type (mpas_pool_type), pointer :: meshPool
     type (mpas_pool_type), pointer :: geometryPool
     type (mpas_pool_type), pointer :: velocityPool
     type (mpas_pool_type), pointer :: thermalPool
     type (mpas_pool_type), pointer :: scratchPool

     ! mesh dimensions
     integer, pointer :: nVertLevels, nVertInterfaces, nCellsSolve, nEdg

     ! mesh arrays
     integer, dimension(:),   pointer :: indexToCellID, indexToEdgeID
     integer, dimension(:,:), pointer :: cellsOnEdge, edgesOnCell
     real (kind=RKIND), dimension(:), pointer ::  areaCell
     real (kind=RKIND), dimension(:), pointer :: layerCenterSigma
     real (kind=RKIND), dimension(:), pointer :: bedTopography, sfcMassB

     ! state variables
     character (len=StrKIND),             pointer :: xtime
     integer,           dimension(:),     pointer :: cellMask
     integer,           dimension(:),     pointer :: edgeMask
     real (kind=RKIND), dimension(:),     pointer :: upperSurface
     real (kind=RKIND), dimension(:),     pointer :: thickness
     real (kind=RKIND), dimension(:),     pointer :: surfaceTemperature,
     real (kind=RKIND), dimension(:,:),   pointer :: layerThickness, nor
     real (kind=RKIND), dimension(:,:),   pointer :: temperature

     ! scratch variables
     type (field1dInteger), pointer :: iceCellMaskField
     integer, dimension(:), pointer :: iceCellMask

     type (field1dInteger), pointer :: iceEdgeMaskField
     integer, dimension(:), pointer :: iceEdgeMask

     type (field2dReal), pointer :: workLevelCellField
     real (kind=RKIND), dimension(:,:), pointer :: workLevelCell

     ! config variables
     real (kind=RKIND), pointer :: rhoi    ! ice density (kg/m^3)
     integer, pointer :: statsCellID       ! global ID of cell for which

     ! other pointers
!     integer, pointer :: indexTemperature

     ! work variables and arrays
     real (kind=RKIND) :: localSum, localMin, localMax, localVertSumMin,
     real (kind=RKIND) :: localAbsoluteMax
     integer :: localMinlocElement, localMinlocLevel
     integer :: localMaxlocElement, localMaxlocLevel
     integer :: localVertSumMinlocElement, localVertSumMaxlocElement
     real (kind=RKIND), dimension(:), allocatable :: workLevel

     ! sums and max/mins on local processor
     real (kind=RKIND) :: iceAreaSum, iceVolumeSum, iceEnergySum
     real (kind=RKIND) :: thicknessMax, thicknessMin
     real (kind=RKIND) :: temperatureMax, temperatureMin
     real (kind=RKIND) :: velocityMax, basalVelocityMax

     ! cells, edges and levels where max/min values are located (cell/ed
     integer :: thicknessMinlocCell, thicknessMaxlocCell
     integer :: temperatureMinlocCell, temperatureMinlocLevel
     integer :: temperatureMaxlocCell, temperatureMaxlocLevel
     integer :: velocityMaxlocEdge, velocityMaxlocLevel
     integer :: basalVelocityMaxlocEdge

     ! global sums and max/mins
     real (kind=RKIND) :: globalIceAreaSum, globalIceVolumeSum, globalIc
     real (kind=RKIND) :: globalThicknessMax, globalThicknessMin, global
     real (kind=RKIND) :: globalTemperatureMax, globalTemperatureMin, gl
     real (kind=RKIND) :: globalVelocityMax, globalBasalVelocityMax

     ! diagnostic info for user-specified grid cell
     integer :: diagnosticCellLocal, diagnosticBlockIDLocal, diagnosticP
     real (kind=RKIND) :: diagnosticUpperSurfaceLocal, diagnosticThickne
     real (kind=RKIND) :: diagnosticSfcMassBalLocal, diagnosticSurfaceTe

     integer :: diagnosticCell, diagnosticBlockID, diagnosticProcID
     real (kind=RKIND) :: diagnosticUpperSurface, diagnosticThickness, d
     real (kind=RKIND) :: diagnosticSfcMassBal, diagnosticSurfaceTempera
     real (kind=RKIND), dimension(:), allocatable :: diagnosticSpeed, di

     integer :: iCell, iCell1, iCell2, iEdge, kLevel
     integer :: proc

     character (len=StrKIND) :: msg !< local variable to build messages

     block => domain % blocklist
     dminfo => domain % dminfo

     ! initialize statistics for this processor
     ! If we have > 1 block/proc, these are summed or reduced over the b

     iceAreaSum   =  0.0_RKIND
     iceVolumeSum =  0.0_RKIND
     iceEnergySum =  0.0_RKIND
     thicknessMax =     -huge(0.0_RKIND)
     thicknessMin =      huge(0.0_RKIND)
     temperatureMax =   -huge(0.0_RKIND)
     temperatureMin =    huge(0.0_RKIND)
     velocityMax =      -huge(0.0_RKIND)
     basalVelocityMax = -huge(0.0_RKIND)

     thicknessMinlocCell = 0
     thicknessMaxlocCell = 0
     temperatureMinlocCell = 0
     temperatureMinlocLevel = 0
     velocityMaxlocEdge = 0
     velocityMaxlocLevel = 0
     basalVelocityMaxlocEdge = 0

     ! initialize info for diagnostic grid cell
     ! These values will be overwritten on the processor owning this gri
     diagnosticCell = 0
     diagnosticBlockID = 0
     diagnosticProcID = 0
     diagnosticUpperSurface = 0.0_RKIND
     diagnosticThickness = 0.0_RKIND
     diagnosticBedTopography = 0.0_RKIND
     diagnosticSfcMassBal = 0.0_RKIND
     diagnosticSurfaceTemperature = 0.0_RKIND
     diagnosticBasalTemperature = 0.0_RKIND

     do while (associated(block))

        ! pools

        call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
        call mpas_pool_get_subpool(block % structs, 'geometry', geometry
        call mpas_pool_get_subpool(block % structs, 'velocity', velocity
        call mpas_pool_get_subpool(block % structs, 'thermal', thermalPo
        call mpas_pool_get_subpool(block % structs, 'scratch', scratchPo

        ! mesh dimensions
        call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevel
        call mpas_pool_get_dimension(meshPool, 'nVertInterfaces', nVertI
        call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolv
        call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolv

        ! mesh arrays
        call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellI
        call mpas_pool_get_array(meshPool, 'indexToEdgeID', indexToEdgeI
        call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
        call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
        call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)

        ! LI mesh arrays
        call mpas_pool_get_array(meshPool, 'xtime', xtime)
        call mpas_pool_get_array(meshPool, 'layerCenterSigma', layerCent

        ! Geometry arrays
        call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopog
        call mpas_pool_get_array(geometryPool, 'sfcMassBal', sfcMassBal)
        call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
        call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
        call mpas_pool_get_array(geometryPool, 'thickness', thickness, t
        call mpas_pool_get_array(geometryPool, 'layerThickness', layerTh
        call mpas_pool_get_array(geometryPool, 'upperSurface', upperSurf

        ! scratch arrays
        call mpas_pool_get_field(scratchPool, 'iceCellMask', iceCellMask
        call mpas_pool_get_field(scratchPool, 'iceEdgeMask', iceEdgeMask
        call mpas_pool_get_field(scratchPool, 'workLevelCell', workLevel

        ! velocity arrays
        call mpas_pool_get_array(velocityPool, 'normalVelocity', normalV

        ! thermal arrays
        call mpas_pool_get_array(thermalPool, 'temperature', temperature
        call mpas_pool_get_array(thermalPool, 'surfaceTemperature', surf
        call mpas_pool_get_array(thermalPool, 'basalTemperature', basalT

        ! config settings
        call mpas_pool_get_config(liConfigs, 'config_ice_density', rhoi)
        call mpas_pool_get_config(liConfigs, 'config_stats_cell_ID', sta

        call mpas_allocate_scratch_field(iceCellMaskField, .true.)
        iceCellMask => iceCellMaskField % array
        call mpas_allocate_scratch_field(iceEdgeMaskField, .true.)
        iceEdgeMask => iceEdgeMaskField % array
        call mpas_allocate_scratch_field(workLevelCellField, .true.)
        workLevelCell => workLevelCellField % array

        ! compute ice cell mask (= 1 for cells where ice is present, els
        ! Note: Global sums are taken only over cells with mask = 1

        where (li_mask_is_ice(cellMask))
           iceCellMask = 1
        elsewhere
           iceCellMask = 0
        endwhere

        ! compute ice edge mask (= 1 for edges of cells where ice is pre

        where (li_mask_is_ice(edgeMask))
           iceEdgeMask = 1
        elsewhere
           iceEdgeMask = 0
        endwhere

        ! given thickness, compute layerThickness
        call li_calculate_layerThickness(meshPool, thickness, layerThick

        ! Compute statistics on local block

        ! max and min ice thickness
        ! optional maxloc/minloc arguments give the local cell IDs where

        call li_compute_field_local_stats(dminfo,                       
                                          nVertLevels,     nCellsSolve, 
                                          layerThickness,               
                                          iceCellMask(1:nCellsSolve),   
                                          localSum,                     
                                          localMin,        localMax,    
                                          localVertSumMin, localVertSumM
                                          localVertSumMinlocElement = lo
                                          localVertSumMaxlocElement = lo

        if (localVertSumMin < thicknessMin) then
           thicknessMin = localVertSumMin
           thicknessMinlocCell = indexToCellID(localVertSumMinlocElement
        endif

        if (localVertSumMax > thicknessMax) then
           thicknessMax = localVertSumMax
           thicknessMaxlocCell = indexToCellID(localVertSumMaxlocElement
        endif

        ! work array whose vertical sum = 1 everywhere
        workLevelCell(1,:) = 1.0_RKIND
        workLevelCell(2:nVertLevels,:) = 0.0_RKIND

        ! total ice area
        call li_compute_field_area_weighted_local_stats                 
                                          (dminfo,                      
                                           nVertLevels,       nCellsSolv
                                           areaCell(1:nCellsSolve),     
                                           workLevelCell(:,1:nCellsSolve
                                           iceCellMask(1:nCellsSolve),  
                                           localSum,                    
                                           localMin,          localMax, 
                                           localVertSumMin,   localVertS

        iceAreaSum = iceAreaSum + localSum

        ! work array with a value of 1 in each layer
        workLevelCell(:,:) = 1.0_RKIND

        ! total ice volume
        call li_compute_field_volume_weighted_local_stats               
                                          (dminfo,                      
                                           nVertLevels,                 
                                           areaCell(1:nCellsSolve),     
                                           layerThickness(:,1:nCellsSolv
                                           workLevelCell(:,1:nCellsSolve
                                           iceCellMask(1:nCellsSolve),  
                                           localSum,                    
                                           localMin,                    
                                           localVertSumMin,             

        iceVolumeSum = iceVolumeSum + localSum

        ! max and min temperature
        ! optional maxloc/minloc arguments give the local cell IDs where

        call li_compute_field_local_stats(dminfo,                       
                                          nVertLevels,        nCellsSolv
                                          temperature(:,1:nCellsSolve), 
                                          iceCellMask(1:nCellsSolve),   
                                          localSum,                     
                                          localMin,           localMax, 
                                          localVertSumMin,    localVertS
                                          localMinlocElement, localMinlo
                                          localMaxlocElement, localMaxlo

        if (localMin < temperatureMin) then
           temperatureMin = localMin
           temperatureMinlocCell  = indexToCellID(localMinlocElement)
           temperatureMinlocLevel = localMinlocLevel
        endif

        if (localMax > temperatureMax) then
           temperatureMax = localMax
           temperatureMaxlocCell  = indexToCellID(localMaxlocElement)
           temperatureMaxlocLevel = localMaxlocLevel
        endif

        ! total ice energy (relative to 0 deg C)
        !TODO - Compute ice energy differently if using the enthalpy sch

        call li_compute_field_volume_weighted_local_stats               
                                          (dminfo,                      
                                           nVertLevels,                 
                                           areaCell(1:nCellsSolve),     
                                           layerThickness(:,1:nCellsSolv
                                           temperature(:,1:nCellsSolve),
                                           iceCellMask(1:nCellsSolve),  
                                           localSum,                    
                                           localMin,                    
                                           localVertSumMin,             

        iceEnergySum = iceEnergySum + localSum*rhoi*cp_ice

        ! normal velocity at cell edges; find the maximum magnitude

        call li_compute_field_local_stats(dminfo,                       
                                          nVertInterfaces,        nEdges
                                          normalVelocity(:,1:nEdgesSolve
                                          iceEdgeMask(1:nEdgesSolve),   
                                          localSum,                     
                                          localMin,           localMax, 
                                          localVertSumMin,    localVertS
                                          localMinlocElement, localMinlo
                                          localMaxlocElement, localMaxlo

        localAbsoluteMax = max(localMax, -localMin)   ! take maximum mag

        if (localAbsoluteMax > velocityMax) then
           velocityMax = localAbsoluteMax
           if (localMax > abs(localMin)) then
              velocityMaxlocEdge = indexToEdgeID(localMaxlocElement)
              velocityMaxlocLevel = localMaxlocLevel
           else
              velocityMaxlocEdge = indexToEdgeId(localMinlocElement)
              velocityMaxlocLevel = localMinlocLevel
           endif
        endif

        ! basal velocity at cell edges; find the maximum magnitude
        ! Note: If velocity is located at layer midpoints, this is actua
        !       velocity in the lowest layer

        call li_compute_field_local_stats(dminfo,                       
                                          1,                  nEdgesSolv
                                          normalVelocity(nVertInterfaces
                                          iceEdgeMask(1:nEdgesSolve),   
                                          localSum,                     
                                          localMin,           localMax, 
                                          localVertSumMin,    localVertS
                                          localMinlocElement, localMinlo
                                          localMaxlocElement, localMaxlo

        localAbsoluteMax = max(localMax, -localMin)   ! take maximum mag

        if (localAbsoluteMax > basalVelocityMax) then
           basalVelocityMax = localAbsoluteMax
           if (localMax > abs(localMin)) then
              basalVelocityMaxlocEdge = indexToEdgeID(localMaxlocElement
           else
              basalVelocityMaxlocEdge = indexToEdgeID(localMinlocElement
           endif
        endif

        ! allocate and initialize some diagnostic arrays if not done alr
        if (.not. allocated(diagnosticSpeed)) then
           allocate(diagnosticSpeed(nVertInterfaces))
           diagnosticSpeed(:) = 0.0_RKIND
        endif

        if (.not. allocated(diagnosticTemperature)) then
           allocate(diagnosticTemperature(nVertLevels))
           diagnosticTemperature(:) = 0.0_RKIND
        endif

        ! Determine whether the user-specified diagnostic cell is on thi
        ! If so, then set some diagnostics to be broadcast later to the 

        do iCell = 1, nCellsSolve
           if (indexToCellId(iCell) == statsCellID) then  ! this is the 
              diagnosticCell = iCell
              diagnosticBlockID = block % localBlockID
              diagnosticProcID = dminfo % my_proc_id
              diagnosticUpperSurface = upperSurface(iCell)
!!              diagnosticThickness = sum(layerThickness(:,iCell))
              diagnosticThickness = thickness(iCell)
              diagnosticBedTopography = bedTopography(iCell)
              diagnosticSfcMassBal = sfcMassBal(iCell) * scyr / 1000.0_R
              diagnosticSurfaceTemperature = surfaceTemperature(iCell)
              diagnosticBasalTemperature = basalTemperature(iCell)
              iEdge = edgesOnCell(1,iCell)  ! arbitrarily choose edge #1
                                            ! alternatively, could write
              diagnosticSpeed(:) = normalVelocity(:,iEdge) * scyr  ! con
              diagnosticTemperature(:) = temperature(:,iCell)
           endif
        enddo

        ! clean up
        call mpas_deallocate_scratch_field(iceCellMaskField, .true.)
        call mpas_deallocate_scratch_field(iceEdgeMaskField, .true.)
        call mpas_deallocate_scratch_field(workLevelCellField, .true.)

        block => block % next
     enddo  ! block loop

     ! Compute global statistics
     ! TODO: Reduce the number of global reductions in this subroutine?
     !       This could be done by packing quantities into arrays.

     ! global sums
     call mpas_dmpar_sum_real(dminfo, iceAreaSum, globalIceAreaSum)
     call mpas_dmpar_sum_real(dminfo, iceVolumeSum, globalIceVolumeSum)
     call mpas_dmpar_sum_real(dminfo, iceEnergySum, globalIceEnergySum)

     ! global means
     !TODO - Replace temperature mean with enthalpy mean if using enthal

     if (globalIceAreaSum > 0.0_RKIND) then
        globalThicknessMean = globalIceVolumeSum / globalIceAreaSum
     else
        globalThicknessMean = 0.0_RKIND
     endif

     if (globalIceVolumeSum > 0.0_RKIND) then
        globalTemperatureMean = globalIceEnergySum / (globalIceVolumeSum
     else
        globalTemperatureMean = 0.0_RKIND
     endif

     ! global max/mins of state variables
     ! First determine the global max/min and the proc on which it resid
     ! Then broadcast the global max/min and its cell/edge/level locatio

     call mpas_dmpar_minloc_real(dminfo, thicknessMin, globalThicknessMi
     call mpas_dmpar_bcast_real (dminfo, globalThicknessMin, proc)
     call mpas_dmpar_bcast_int  (dminfo, thicknessMinlocCell, proc)

     call mpas_dmpar_maxloc_real(dminfo, thicknessMax, globalThicknessMa
     call mpas_dmpar_bcast_real (dminfo, globalThicknessMax, proc)
     call mpas_dmpar_bcast_int  (dminfo, thicknessMaxlocCell, proc)

     call mpas_dmpar_minloc_real(dminfo, temperatureMin, globalTemperatu
     call mpas_dmpar_bcast_real (dminfo, globalTemperatureMin, proc)
     call mpas_dmpar_bcast_int  (dminfo, temperatureMinlocCell, proc)
     call mpas_dmpar_bcast_int  (dminfo, temperatureMinlocLevel, proc)

     call mpas_dmpar_maxloc_real(dminfo, temperatureMax, globalTemperatu
     call mpas_dmpar_bcast_real (dminfo, globalTemperatureMax, proc)
     call mpas_dmpar_bcast_int  (dminfo, temperatureMaxlocCell, proc)
     call mpas_dmpar_bcast_int  (dminfo, temperatureMaxlocLevel, proc)

     call mpas_dmpar_maxloc_real(dminfo, velocityMax, globalVelocityMax,
     call mpas_dmpar_bcast_real (dminfo, globalVelocityMax, proc)
     call mpas_dmpar_bcast_int  (dminfo, velocityMaxlocEdge, proc)
     call mpas_dmpar_bcast_int  (dminfo, velocityMaxlocLevel, proc)

     call mpas_dmpar_maxloc_real(dminfo, basalVelocityMax, globalBasalVe
     call mpas_dmpar_bcast_real (dminfo, globalBasalVelocityMax, proc)
     call mpas_dmpar_bcast_int  (dminfo, basalVelocityMaxlocEdge, proc)

     ! global reductions for user-specified diagnostic cell
     ! Note: These reductions are done with global sums rather than broa
     !       Global sums will work provided that the quantity of interes
     !        has nonzero values on only a single processor.
     diagnosticCellLocal = diagnosticCell
     diagnosticBlockIDLocal = diagnosticBlockID
     diagnosticProcIDLocal = diagnosticProcID

     diagnosticUpperSurfaceLocal = diagnosticUpperSurface
     diagnosticThicknessLocal = diagnosticThickness
     diagnosticBedTopographyLocal = diagnosticBedTopography
     diagnosticSfcMassBalLocal = diagnosticSfcMassBal
     diagnosticSurfaceTemperatureLocal = diagnosticSurfaceTemperature
     diagnosticBasalTemperatureLocal = diagnosticBasalTemperature

     call mpas_dmpar_sum_int  (dminfo, diagnosticCellLocal, diagnosticCe
     call mpas_dmpar_sum_int  (dminfo, diagnosticBlockIDLocal, diagnosti
     call mpas_dmpar_sum_int  (dminfo, diagnosticProcIDLocal, diagnostic

     call mpas_dmpar_sum_real (dminfo, diagnosticUpperSurfaceLocal, diag
     call mpas_dmpar_sum_real (dminfo, diagnosticThicknessLocal, diagnos
     call mpas_dmpar_sum_real (dminfo, diagnosticBedTopographyLocal, dia
     call mpas_dmpar_sum_real (dminfo, diagnosticSfcMassBalLocal, diagno
     call mpas_dmpar_sum_real (dminfo, diagnosticSurfaceTemperatureLocal
     call mpas_dmpar_sum_real (dminfo, diagnosticBasalTemperatureLocal, 

     allocate (workLevel(nVertInterfaces))
     call mpas_dmpar_sum_real_array(dminfo, nVertInterfaces, diagnosticS
     diagnosticSpeed(:) = workLevel(:)
     deallocate(workLevel)

     allocate (workLevel(nVertLevels))
     call mpas_dmpar_sum_real_array(dminfo, nVertLevels, diagnosticTempe
     diagnosticTemperature(:) = workLevel(:)
     deallocate(workLevel)

     ! Write global and local stats to the log file

     if (dminfo % my_proc_id == IO_NODE) then
        call mpas_log_write(' ')
        call mpas_log_write('-------------------------------------------
        call mpas_log_write(' ')
        write(msg, '(a25,a20)')          'Global statistics: time =', tr
        call mpas_log_write(msg)
        write(msg, '(a25,i8)')           '               timestep =', it
        call mpas_log_write(msg)
        call mpas_log_write(' ')
        write(msg, '(a32,e24.16)')       'Total ice area (km^2)         
                                       globalIceAreaSum*1.0e-6_RKIND    
        call mpas_log_write(msg)
        write(msg,'(a32,e24.16)')       'Total ice volume (km^3)        
                                       globalIceVolumeSum*1.0e-9_RKIND  
        call mpas_log_write(msg)
        write(msg,'(a32,e24.16)')       'Total ice energy (J)           
                                       globalIceEnergySum
        call mpas_log_write(msg)
        write(msg,'(a32,f24.16,i8)')    'Max thickness (m), cell        
                                       globalThicknessMax, thicknessMaxl
        call mpas_log_write(msg)
        write(msg,'(a32,f24.16,i8)')    'Min thickness (m), cell        
                                       globalThicknessMin, thicknessMinl
        call mpas_log_write(msg)
        write(msg,'(a32,f24.16)')       'Mean thickness (m)             
                                       globalthicknessMean
        call mpas_log_write(msg)
        write(msg,'(a32,f24.16,i8,i4)') 'Max temperature (C), cell, leve
                                       globalTemperatureMax - kelvin_to_
        call mpas_log_write(msg)
        write(msg,'(a32,f24.16,i8,i4)') 'Min temperature (C), cell, leve
                                       globalTemperatureMin - kelvin_to_
        call mpas_log_write(msg)
        write(msg,'(a32,f24.16)')       'Mean temperature (C)           
                                       globalTemperatureMean - kelvin_to
        call mpas_log_write(msg)
        write(msg,'(a32,f24.16,i8,i4)') 'Max velocity (m/yr), edge, leve
                                       globalVelocityMax * scyr, velocit
        call mpas_log_write(msg)
        write(msg,'(a32,f24.16,i8,i4)') 'Max basal velo (m/yr), edge    
                                       globalBasalVelocityMax * scyr, ba
        call mpas_log_write(msg)
        call mpas_log_write(' ')
        write(msg,'(a30,i6)')  'Column diagnostics: cell ID = ', statsCe
        call mpas_log_write(msg)
        write(msg,'(a30,3i6)') 'Local cell ID, block, proc =  ', diagnos
        call mpas_log_write(msg)
        call mpas_log_write(' ')
        write(msg,'(a25,f24.16)') 'Upper surface (m)        ', diagnosti
        call mpas_log_write(msg)
        write(msg,'(a25,f24.16)') 'Thickness (m)            ', diagnosti
        call mpas_log_write(msg)
        write(msg,'(a25,f24.16)') 'Bed topography (m)       ', diagnosti
        call mpas_log_write(msg)
        write(msg,'(a25,f24.16)') 'Sfc mass balance (m/yr)  ', diagnosti
        call mpas_log_write(msg)
        call mpas_log_write(' ')
        write(msg,'(a55)') 'Sigma        Ice speed (m/yr)       Ice temp
        call mpas_log_write(msg)
        write(msg,'(f6.4, a25, f24.16)') 0.0_RKIND, '------', diagnostic
        call mpas_log_write(msg)
        do kLevel = 1, nVertLevels
           write(msg,'(f6.4, f25.16, f24.16)') &
                layerCenterSigma(kLevel), diagnosticSpeed(kLevel), diagn
        call mpas_log_write(msg)
        end do
        write(msg,'(f6.4, a25, f24.16)') 1.0_RKIND, '------', diagnostic
        call mpas_log_write(msg)
        call mpas_log_write(' ')
     endif   ! my_proc_id = IO_NODE

     ! clean up
     deallocate(diagnosticTemperature)
     deallocate(diagnosticSpeed)

   end subroutine li_compute_statistics

!***********************************************************************
!
!  routine li_compute_field_local_stats
!
!> \brief   Computes statistics for a field on a single block
!> \author  William Lipscomb
!> \date    22 January 2015
!> \details
!>  This routine computes statistics (sum, max/min, vertical sum max/min
!>  for a real array on a single block.
!
!-----------------------------------------------------------------------

   subroutine li_compute_field_local_stats(dminfo,                      
                                           nVertLevels,        nElements
                                           field,              mask,    
                                           localSum,                    
                                           localMin,           localMax,
                                           localVertSumMin,    localVert
                                           localMinlocElement, localMinl
                                           localMaxlocElement, localMaxl
                                           localVertSumMinlocElement,   
                                           localVertSumMaxlocElement)

     ! Compute field statistics without area or volume weighting

     implicit none

     ! Input/output arguments
     type (dm_info), intent(in) :: dminfo
     integer, intent(in) :: nVertLevels, nElements

     real (kind=RKIND), dimension(nVertLevels, nElements), intent(in) ::
          field    ! input field for which statistics are computed

     integer, dimension(nElements), intent(in) ::  &
          mask     ! = 0 or 1; compute stats only over region where mask

     real (kind=RKIND), intent(out) :: localSum, localMin, localMax
     real (kind=RKIND), intent(out) :: localVertSumMin, localVertSumMax

     integer, intent(out), optional :: localMinlocElement, localMinlocLe
     integer, intent(out), optional :: localMaxlocElement, localMaxlocLe
     integer, intent(out), optional :: localVertSumMinlocElement
     integer, intent(out), optional :: localVertSumMaxlocElement

     ! Local variables
     integer :: i, k

     localSum = 0.0_RKIND
     do i = 1, nElements
        localSum = localSum + real(mask(i),RKIND) * sum(field(:,i))
     end do

     if (present(localMinlocElement) .and. present(localMinlocLevel)) th
        localMin = 1.0e34_RKIND
        localMinlocElement = 0
        localMinlocLevel = 0
        do i = 1, nElements
           do k = 1, nVertLevels
              if (field(k,i) < localMin) then
                 localMin = field(k,i)
                 localMinlocElement = i
                 localMinlocLevel = k
              endif
           enddo
        enddo
     else
        localMin = minval(field)
     endif

     if (present(localMaxlocElement) .and. present(localMaxlocLevel)) th
        localMax = -1.0e34_RKIND
        localMaxlocElement = 0
        localMaxlocLevel = 0
        do i = 1, nElements
           do k = 1, nVertLevels
              if (field(k,i) > localMax) then
                 localMax = field(k,i)
                 localMaxlocElement = i
                 localMaxlocLevel = k
              endif
           enddo
        enddo
     else
        localMax = maxval(field)
     endif

     if (present(localVertSumMinlocElement)) then
        localVertSumMin = 1.0e34_RKIND
        localVertSumMinlocElement = 0
        do i = 1, nElements
           if (sum(field(:,i)) < localVertSumMin) then
              localVertSumMin = sum(field(:,i))
              localVertSumMinlocElement = i
           endif
        enddo
     else
        localVertSumMin = minval(sum(field,1))
     endif

     if (present(localVertSumMaxlocElement)) then
        localVertSumMax = -1.0e34_RKIND
        localVertSumMaxlocElement = 0
        do i = 1, nElements
           if (sum(field(:,i)) > localVertSumMax) then
              localVertSumMax = sum(field(:,i))
              localVertSumMaxlocElement = i
           endif
        enddo
     else
        localVertSumMax = maxval(sum(field,1))
     endif

   end subroutine li_compute_field_local_stats

!***********************************************************************
!
!  routine li_compute_field_area_weighted_local_stats
!
!> \brief   Computes area-weighted statistics for a field on a single bl
!> \author  William Lipscomb
!> \date    22 January 2015
!> \details
!>  This routine computes statistics (sum, max/min, vertical sum max/min
!>  for a real array on a single block. The sum is weighted by the input
!>  field 'areas' (typically the grid cell area).
!
!-----------------------------------------------------------------------

   subroutine li_compute_field_area_weighted_local_stats(dminfo,        
                                                         nVertLevels,   
                                                         areas,         
                                                         field,         
                                                         localSum,      
                                                         localMin,      
                                                         localVertSumMin

     ! Compute field statistics weighted by area

     implicit none

     ! Input/output arguments
     type (dm_info), intent(in) :: dminfo
     integer, intent(in) :: nVertLevels, nElements

     real (kind=RKIND), dimension(nElements), intent(in) :: &
          areas    ! grid cell areas

     real (kind=RKIND), dimension(nVertLevels, nElements), intent(in) ::
          field    ! input field for which statistics are computed

     integer, dimension(nElements), intent(in) ::  &
          mask     ! = 0 or 1; compute stats only over region where mask

     real (kind=RKIND), intent(out) :: localSum, localMin, localMax
     real (kind=RKIND), intent(out) :: localVertSumMin, localVertSumMax

     ! Local variables
     integer :: i

     localSum = 0.0_RKIND
     do i = 1, nElements
        localSum = localSum + real(mask(i),RKIND) * areas(i) * sum(field
     end do

     localMin = minval(field)
     localMax = maxval(field)

     localVertSumMin = minval(sum(field,1))
     localVertSumMax = maxval(sum(field,1))

    end subroutine li_compute_field_area_weighted_local_stats

!***********************************************************************
!
!  routine li_compute_field_volume_weighted_local_stats
!
!> \brief   Computes volume-weighted statistics for a field on a single 
!> \author  William Lipscomb
!> \date    22 January 2015
!> \details
!>  This routine computes statistics (sum, max/min, vertical sum max/min
!>  for a real array on a single block. The sum is weighted by the produ
!>  of the input fields 'areas' (typically the grid cell area) and 'laye
!
!-----------------------------------------------------------------------

    subroutine li_compute_field_volume_weighted_local_stats(dminfo,     
                                                            nVertLevels,
                                                            areas,      
                                                            field,      
                                                            localSum,   
                                                            localMin,   
                                                            localVertSum

      implicit none

      ! Input/output arguments
      type (dm_info), intent(in) :: dminfo
      integer, intent(in) :: nVertLevels, nElements

      real (kind=RKIND), dimension(nElements), intent(in) :: &
           areas    ! element areas

      real (kind=RKIND), dimension(nVertLevels, nElements), intent(in) :
           layerThickness    ! ice thickness in each layer

      real (kind=RKIND), dimension(nVertLevels, nElements), intent(in) :
           field    ! input field for which statistics are computed

      integer, dimension(nElements), intent(in) ::  &
           mask     ! = 0 or 1; compute stats only over region where mas

      real (kind=RKIND), intent(out) :: localSum, localMin, localMax
      real (kind=RKIND), intent(out) :: localVertSumMin, localVertSumMax

      ! Local variables
      integer :: i

      localSum = 0.0_RKIND
      do i = 1, nElements
         localSum = localSum + real(mask(i),RKIND) * areas(i) * sum(laye
      end do

      localMin = minval(field)
      localMax = maxval(field)

      localVertSumMin = minval(sum(layerThickness*field,1))
      localVertSumMax = maxval(sum(layerThickness*field,1))

   end subroutine li_compute_field_volume_weighted_local_stats

! The remaining code is from an older module by Matt Hoffman.
! Keeping it here for reference.
!=======================================================================

!      ! 6. Write out your global stat to the file
!      if (dminfo % my_proc_id == IO_NODE) then
!         fileID = land_ice_get_free_unit()
!
!         if (config_write_initial_stats .and. (timeIndex == 0)) then
!             open(fileID, file='GlobalIntegrals.txt',STATUS='unknown')
!         elseif ( .not.(config_write_initial_stats) .and. (timeIndex/co
!             open(fileID, file='GlobalIntegrals.txt',STATUS='unknown')
!         else
!             open(fileID, file='GlobalIntegrals.txt',POSITION='append')
!         endif
!!         write(fileID,'(1i0, 100es24.16)') timeIndex, timeIndex*dt, gl
!!             globalPotentialVorticity, globalPotentialEnstrophy, &
!!                        globalEnergy, globalCoriolisEnergyTendency, gl
!!                        globalKineticEnergy, globalPotentialEnergy
!
!      endif

!   integer function land_ice_get_free_unit()
!      implicit none

!      integer :: index
!      logical :: isOpened

!      land_ice_get_free_unit = 0
!      do index = 1,99
!         if((index /= 5) .and. (index /= 6)) then
!            inquire(unit = index, opened = isOpened)
!            if( .not. isOpened) then
!               land_ice_get_free_unit = index
!               return
!            end if
!         end if
!      end do
!   end function land_ice_get_free_unit

 end module li_statistics
