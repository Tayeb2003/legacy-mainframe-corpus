! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_global_stats
!
!> \brief MPAS ocean analysis core member: global statistics
!> \author Mark Petersen
!> \date   November 2013
!> \details
!>  MPAS ocean analysis core member: global statistics
!
!-----------------------------------------------------------------------

module ocn_global_stats

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timekeeping
   use mpas_stream_manager

   use ocn_constants
   use ocn_config
   use ocn_diagnostics_variables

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

   public :: ocn_init_global_stats, &
             ocn_compute_global_stats, &
             ocn_restart_global_stats, &
             ocn_finalize_global_stats

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_global_stats
!
!> \brief   Initialize MPAS-Ocean analysis member
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine conducts all initializations required for the
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_init_global_stats(domain, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      type (dm_info), pointer :: dminfo
      integer :: fileID, i

      err = 0

      if (config_AM_globalStats_text_file) then
      dminfo => domain % dminfo
      if (dminfo % my_proc_id == IO_NODE) then
         fileID = getFreeUnit()
         open(fileID,file=trim(config_AM_globalStats_directory)//'/stats

            write (fileID,'(a)') 'readme file for MPAS-Ocean global stat
            write (fileID,'(/,a)') 'stats_time.txt. contains: timestamp,
            write (fileID,'(/,a)') 'All other stats_*.txt. contain the f
                                // 'in rows of stats_time.txt'
            write (fileID,'(a)')   "See user's guide for units associate

            i=1
            write (fileID,'(i5,a)') i,'. time, in days'; i=i+1
            write (fileID,'(i5,a)') i,'. layerThickness'; i=i+1
            write (fileID,'(i5,a)') i,'. normalVelocity'; i=i+1
            write (fileID,'(i5,a)') i,'. tangentialVelocity'; i=i+1
            write (fileID,'(i5,a)') i,'. layerThicknessEdgeMean'; i=i+1
            write (fileID,'(i5,a)') i,'. relativeVorticity'; i=i+1
            write (fileID,'(i5,a)') i,'. enstrophy = relativeVorticity**
            write (fileID,'(i5,a)') i,'. kineticEnergyCell'; i=i+1
            write (fileID,'(i5,a)') i,'. normalizedAbsoluteVorticity = (
                                   // 'thickness'; i=i+1
            write (fileID,'(i5,a)') i,'. pressure'; i=i+1
            write (fileID,'(i5,a)') i,'. montgomeryPotential'; i=i+1
            write (fileID,'(i5,a)') i,'. vertVelocityTop vertical veloci
            write (fileID,'(i5,a)') i,'. vertAleTransportTop vertical tr
            write (fileID,'(i5,a)') i,'. lowFreqDivergence'; i=i+1
            write (fileID,'(i5,a)') i,'. highFreqThickness'; i=i+1
            write (fileID,'(i5,a)') i,'. Tracers: usually T, S, then oth

            write (fileID,'(/,a)') 'A chain of simple unix commands may 
                                // 'For example,'
            write (fileID,'(a)') 'to view the last three values of colum
            write (fileID,'(a)') "cat stats_avg.txt | awk '{print $8}' |
            write (fileID,'(a)') "cat stats_max.txt | awk '{print $8}' |

         close (fileID)
      endif

      endif

   end subroutine ocn_init_global_stats!}}}

   integer function getFreeUnit()!{{{
      implicit none

      integer :: index
      logical :: isOpened

      getFreeUnit = 0
      do index = 1,99
         if((index /= 5) .and. (index /= 6)) then
            inquire(unit = index, opened = isOpened)
            if( .not. isOpened) then
               getFreeUnit = index
               return
            end if
         end if
      end do
   end function getFreeUnit!}}}

!***********************************************************************
!
!  routine ocn_compute_global_stats
!
!> \brief   Compute MPAS-Ocean analysis member
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_compute_global_stats(domain, timeLevel, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      integer, intent(in) :: timeLevel

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), pointer :: globalStatsAMPool
      type (dm_info) :: dminfo
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: tracersPool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: scratchPool
      type (mpas_pool_type), pointer :: forcingPool
      type (mpas_pool_type), pointer :: tracersSurfaceFluxPool
      type (mpas_pool_type), pointer :: tracersSurfaceRestoringFieldsPoo

      integer :: err_tmp
      integer :: nCellsGlobal, nEdgesGlobal, nVerticesGlobal, iTracer
      integer :: iEdge, variableIndex, nVariables, nSums, nMaxes, nMins
      integer :: i, fileID
      integer, pointer :: nVertLevels, nCellsSolve, nEdgesSolve, nVertic

      integer, parameter :: kMaxVariables = 1024 ! this must be a little
      integer, dimension(:), pointer :: minLevelCell, minLevelEdgeBot, m
          maxLevelEdgeTop, maxLevelVertexBot, landIceFloatingMask

      type (MPAS_Time_type) :: xtime_timeType, simulationStartTime_timeT
      type (MPAS_TimeInterval_type) :: timeStep

      real (kind=RKIND) :: localCFL, dt, currentVolume
      real (kind=RKIND), pointer :: volumeCellGlobal, volumeEdgeGlobal, 
                                    areaEdgeGlobal, areaTriangleGlobal, 
                                    absoluteFreshWaterConservation, rela
                                    landIceFloatingAreaSum, gsRunningMea
                                    gsSFWFScalingFactor,SFWFScalingFacto

      real (kind=RKIND), dimension(:), pointer ::  areaCell, dcEdge, dvE
      real (kind=RKIND), dimension(:,:), pointer :: layerThickness, norm
            lowFreqDivergence, highFreqThickness, &
            layerThicknessPreviousTimestep, activeTracersSurfaceFlux, &
            activeTracersPistonVelocity, activeTracersSurfaceRestoringVa

      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers

      real (kind=RKIND), dimension(:), pointer :: evaporationFlux, snowF
      real (kind=RKIND), dimension(:), pointer :: seaIceFreshWaterFlux, 
      real (kind=RKIND), dimension(:), pointer :: rainFlux, landIceFresh
      real (kind=RKIND), dimension(:), pointer :: accumulatedLandIceMass
          accumulatedLandIceFrazilMass, accumulatedLandIceFrazilEnergy, 

      real (kind=RKIND), dimension(:,:), pointer :: frazilLayerThickness

      real (kind=RKIND), dimension(:), pointer :: minGlobalStats,maxGlob
          verticalSumMaxes
      real (kind=RKIND), dimension(kMaxVariables) :: sumSquares, reducti
      real (kind=RKIND), dimension(kMaxVariables) :: sums_tmp, sumSquare
             verticalSumMins_tmp, verticalSumMaxes_tmp

      real (kind=RKIND), dimension(:,:), allocatable :: enstrophy, norma

      ! package flags
      logical, pointer :: frazilIcePkgActive, landIceFluxesPkgActive
      logical, pointer :: thicknessFilterActive

      real (kind=RKIND), dimension(:), allocatable :: restoringSaltFlux

      err = 0

      dminfo = domain % dminfo

      call mpas_pool_get_package(ocnPackages, 'landIceFluxesPKGActive', 
      call mpas_pool_get_package(ocnPackages, 'frazilIceActive', frazilI
      call mpas_pool_get_package(ocnPackages, 'thicknessFilterActive', t

      ! write out data to Analysis Member output
      call mpas_pool_get_subpool(domain % blocklist % structs, 'globalSt
      call mpas_pool_get_array(globalStatsAMPool, 'minGlobalStats', minG
      call mpas_pool_get_array(globalStatsAMPool, 'maxGlobalStats', maxG
      call mpas_pool_get_array(globalStatsAMPool, 'sumGlobalStats', sumG
      call mpas_pool_get_array(globalStatsAMPool, 'rmsGlobalStats', rms)
      call mpas_pool_get_array(globalStatsAMPool, 'avgGlobalStats', aver
      call mpas_pool_get_array(globalStatsAMPool, 'vertSumMinGlobalStats
      call mpas_pool_get_array(globalStatsAMPool, 'vertSumMaxGlobalStats
      call mpas_pool_get_array(globalStatsAMPool, 'areaCellGlobal', area
      call mpas_pool_get_array(globalStatsAMPool, 'areaEdgeGlobal', area
      call mpas_pool_get_array(globalStatsAMPool, 'areaTriangleGlobal', 
      call mpas_pool_get_array(globalStatsAMPool, 'volumeCellGlobal', vo
      call mpas_pool_get_array(globalStatsAMPool, 'volumeEdgeGlobal', vo
      call mpas_pool_get_array(globalStatsAMPool, 'CFLNumberGlobal', CFL
      call mpas_pool_get_array(globalStatsAMPool, 'landIceFloatingAreaSu

      call mpas_pool_get_array(globalStatsAMPool, 'totalVolumeChange', t
      call mpas_pool_get_array(globalStatsAMPool, 'netFreshwaterInput', 
      call mpas_pool_get_array(globalStatsAMPool, 'absoluteFreshWaterCon
      call mpas_pool_get_array(globalStatsAMPool, 'relativeFreshWaterCon

      sums = 0.0_RKIND
      sumSquares = 0.0_RKIND
      mins = 1.0e34_RKIND
      maxes = -1.0e34_RKIND
      averages = 0.0_RKIND
      verticalSumMins = 1.0e34_RKIND
      verticalSumMaxes = -1.0e34_RKIND
      reductions = 0.0_RKIND

      timeStep = mpas_get_clock_timestep(domain % clock, ierr=err_tmp)
      call mpas_get_timeInterval(timeStep, dt=dt)

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_dimension(block % dimensions, 'nVertLevels',
         call mpas_pool_get_dimension(block % dimensions, 'nCellsSolve',
         call mpas_pool_get_dimension(block % dimensions, 'nEdgesSolve',
         call mpas_pool_get_dimension(block % dimensions, 'nVerticesSolv

         call mpas_pool_get_subpool(block % structs, 'state', statePool)
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'scratch', scratchP
         call mpas_pool_get_subpool(block % structs, 'globalStatsAM', gl
         call mpas_pool_get_subpool(block % structs, 'forcing', forcingP

         call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceFlux', t
         call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceRestorin

         call mpas_pool_get_dimension(tracersPool, 'num_activeTracers', 

         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
         call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
         call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
         call mpas_pool_get_array(meshPool, 'areaTriangle', areaTriangle
         call mpas_pool_get_array(meshPool, 'minLevelCell', minLevelCell
         call mpas_pool_get_array(meshPool, 'minLevelEdgeBot', minLevelE
         call mpas_pool_get_array(meshPool, 'minLevelVertexTop', minLeve
         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell
         call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelE
         call mpas_pool_get_array(meshPool, 'maxLevelVertexBot', maxLeve

         call mpas_pool_get_array(statePool, 'layerThickness', layerThic
         call mpas_pool_get_array(statePool, 'layerThickness', layerThic
         call mpas_pool_get_array(statePool, 'normalVelocity', normalVel
         call mpas_pool_get_array(tracersPool, 'activeTracers', activeTr
         if(thicknessFilterActive) then
            call mpas_pool_get_array(statePool, 'lowFreqDivergence', low
            call mpas_pool_get_array(statePool, 'highFreqThickness', hig
         end if

         call mpas_pool_get_array(forcingPool, 'evaporationFlux', evapor
         call mpas_pool_get_array(forcingPool, 'snowFlux', snowFlux)
         call mpas_pool_get_array(forcingPool, 'seaIceFreshWaterFlux', s
         call mpas_pool_get_array(forcingPool, 'icebergFreshWaterFlux', 
         call mpas_pool_get_array(forcingPool, 'riverRunoffFlux', riverR
         call mpas_pool_get_array(forcingPool, 'iceRunoffFlux', iceRunof
         call mpas_pool_get_array(forcingPool, 'rainFlux', rainFlux)
         call mpas_pool_get_array(forcingPool, 'frazilLayerThicknessTend
         call mpas_pool_get_array(forcingPool, 'landIceFreshwaterFlux', 
         call mpas_pool_get_array(forcingPool, 'landIceFreshwaterFluxTot
         call mpas_pool_get_array(forcingPool, 'frazilIceFreshwaterFlux'
         call mpas_pool_get_array(forcingPool, 'landIceFloatingMask', la

         call mpas_pool_get_array(tracersSurfaceFluxPool, 'activeTracers
         call mpas_pool_get_array(tracersSurfaceRestoringFieldsPool, 'ac
                                  activeTracersPistonVelocity)
         call mpas_pool_get_array(tracersSurfaceRestoringFieldsPool, 'ac
                                  activeTracersSurfaceRestoringValue)


         call mpas_pool_get_array(statePool, 'accumulatedLandIceMass', a
         call mpas_pool_get_array(statePool, 'accumulatedLandIceHeat', a
         call mpas_pool_get_array(statePool, 'accumulatedLandIceFrazilMa
         call mpas_pool_get_array(statePool, 'accumulatedLandIceFrazilEn


         allocate(areaEdge(1:nEdgesSolve))
         areaEdge = dcEdge(1:nEdgesSolve)*dvEdge(1:nEdgesSolve)

         allocate(landIceFloatingArea(1:nCellsSolve))
         if ( associated(landIceFloatingMask) ) then
            landIceFloatingArea = landIceFloatingMask(1:nCellsSolve)*are
         else
            landIceFloatingArea = 0.
         end if

         allocate(workArray(nVertLevels,nCellsSolve))

         variableIndex = 0
         ! layerThickness
         variableIndex = variableIndex + 1
         call ocn_compute_field_area_weighted_local_stats_max_level(dmin
                            minLevelCell(1:nCellsSolve), maxLevelCell(1:
                            layerThickness(:,1:nCellsSolve), sums_tmp(va
                            sumSquares_tmp(variableIndex), mins_tmp(vari
                            maxes_tmp(variableIndex), verticalSumMins_tm
                            verticalSumMaxes_tmp(variableIndex))
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = min(verticalSumMins(variableIn
         verticalSumMaxes(variableIndex) = max(verticalSumMaxes(variable

         ! normalVelocity
         variableIndex = variableIndex + 1
         call ocn_compute_field_volume_weighted_local_stats_max_level(dm
                              minLevelEdgeBot(1:nEdgesSolve), maxLevelEd
                              layerThickEdgeMean(:,1:nEdgesSolve), &
                              normalVelocity(:,1:nEdgesSolve), sums_tmp(
                              sumSquares_tmp(variableIndex), mins_tmp(va
                              maxes_tmp(variableIndex), &
                              verticalSumMins_tmp(variableIndex), &
                              verticalSumMaxes_tmp(variableIndex))
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = min(verticalSumMins(variableIn
         verticalSumMaxes(variableIndex) = max(verticalSumMaxes(variable

         ! tangentialVelocity
         variableIndex = variableIndex + 1
         call ocn_compute_field_volume_weighted_local_stats_max_level(dm
                              minLevelEdgeBot(1:nEdgesSolve), maxLevelEd
                              layerThickEdgeMean(:,1:nEdgesSolve), &
                              tangentialVelocity(:,1:nEdgesSolve), &
                              sums_tmp(variableIndex), sumSquares_tmp(va
                              mins_tmp(variableIndex), maxes_tmp(variabl
                              verticalSumMins_tmp(variableIndex), &
                              verticalSumMaxes_tmp(variableIndex))
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = min(verticalSumMins(variableIn
         verticalSumMaxes(variableIndex) = max(verticalSumMaxes(variable

         ! layerThicknessEdgeMean
         variableIndex = variableIndex + 1
         call ocn_compute_field_area_weighted_local_stats_max_level(dmin
                            minLevelEdgeBot(1:nEdgesSolve), maxLevelEdge
                            layerThickEdgeMean(:,1:nEdgesSolve), sums_tm
                            sumSquares_tmp(variableIndex), mins_tmp(vari
                            maxes_tmp(variableIndex), verticalSumMins_tm
                            verticalSumMaxes_tmp(variableIndex))
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = min(verticalSumMins(variableIn
         verticalSumMaxes(variableIndex) = max(verticalSumMaxes(variable

         ! relativeVorticity
         variableIndex = variableIndex + 1
         call ocn_compute_field_area_weighted_local_stats_max_level(dmin
                            minLevelVertexTop(1:nVerticesSolve), maxLeve
                            areaTriangle(1:nVerticesSolve), &
                            relativeVorticity(:,1:nVerticesSolve), &
                            sums_tmp(variableIndex), sumSquares_tmp(vari
                            mins_tmp(variableIndex), maxes_tmp(variableI
                            verticalSumMins_tmp(variableIndex), &
                            verticalSumMaxes_tmp(variableIndex))
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = min(verticalSumMins(variableIn
         verticalSumMaxes(variableIndex) = max(verticalSumMaxes(variable

         ! enstrophy
         allocate(enstrophy(nVertLevels,nVerticesSolve))
         enstrophy(:,:)=relativeVorticity(:,1:nVerticesSolve)**2
         variableIndex = variableIndex + 1
         call ocn_compute_field_area_weighted_local_stats_max_level(dmin
                            minLevelVertexTop(1:nVerticesSolve), maxLeve
                            areaTriangle(1:nVerticesSolve), enstrophy(:,
                            sums_tmp(variableIndex), sumSquares_tmp(vari
                            mins_tmp(variableIndex), maxes_tmp(variableI
                            verticalSumMins_tmp(variableIndex), &
                            verticalSumMaxes_tmp(variableIndex))
         deallocate(enstrophy)
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = min(verticalSumMins(variableIn
         verticalSumMaxes(variableIndex) = max(verticalSumMaxes(variable

         ! kineticEnergyCell
         variableIndex = variableIndex + 1
         call ocn_compute_field_volume_weighted_local_stats_max_level(dm
                              minLevelCell(1:nCellsSolve), maxLevelCell(
                              layerThickness(:,1:nCellsSolve), &
                              kineticEnergyCell(:,1:nCellsSolve), &
                              sums_tmp(variableIndex), sumSquares_tmp(va
                              mins_tmp(variableIndex), maxes_tmp(variabl
                              verticalSumMins_tmp(variableIndex), &
                              verticalSumMaxes_tmp(variableIndex))
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = min(verticalSumMins(variableIn
         verticalSumMaxes(variableIndex) = max(verticalSumMaxes(variable

         ! normalizedAbsoluteVorticity
         allocate(normalizedAbsoluteVorticity(nVertLevels,nEdgesSolve))
         normalizedAbsoluteVorticity(:,:) = normRelVortEdge(:,1:nEdgesSo
  + normPlanetVortEdge(:,1:nEdgesSolve)
         variableIndex = variableIndex + 1
         call ocn_compute_field_volume_weighted_local_stats_max_level(dm
                              minLevelEdgeBot(1:nEdgesSolve), maxLevelEd
                              layerThickEdgeMean(:,1:nEdgesSolve), &
                              normalizedAbsoluteVorticity(:,1:nEdgesSolv
                              sums_tmp(variableIndex), sumSquares_tmp(va
                              mins_tmp(variableIndex), maxes_tmp(variabl
                              verticalSumMins_tmp(variableIndex), &
                              verticalSumMaxes_tmp(variableIndex))
         deallocate(normalizedAbsoluteVorticity)
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = min(verticalSumMins(variableIn
         verticalSumMaxes(variableIndex) = max(verticalSumMaxes(variable

         ! pressure
         variableIndex = variableIndex + 1
         call ocn_compute_field_volume_weighted_local_stats_max_level(dm
                              minLevelCell(1:nCellsSolve), maxLevelCell(
                              layerThickness(:,1:nCellsSolve), pressure(
                              sums_tmp(variableIndex), sumSquares_tmp(va
                              mins_tmp(variableIndex), maxes_tmp(variabl
                              verticalSumMins_tmp(variableIndex), &
                              verticalSumMaxes_tmp(variableIndex))
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = min(verticalSumMins(variableIn
         verticalSumMaxes(variableIndex) = max(verticalSumMaxes(variable

         ! montgomeryPotential
         variableIndex = variableIndex + 1
         call ocn_compute_field_volume_weighted_local_stats_max_level(dm
                              minLevelCell(1:nCellsSolve), maxLevelCell(
                              layerThickness(:,1:nCellsSolve), &
                              montgomeryPotential(:,1:nCellsSolve), &
                              sums_tmp(variableIndex), sumSquares_tmp(va
                              mins_tmp(variableIndex), maxes_tmp(variabl
                              verticalSumMins_tmp(variableIndex), &
                              verticalSumMaxes_tmp(variableIndex))
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = min(verticalSumMins(variableIn
         verticalSumMaxes(variableIndex) = max(verticalSumMaxes(variable

         ! vertVelocityTop vertical velocity
         variableIndex = variableIndex + 1
         workArray = vertVelocityTop(1:nVertLevels,1:nCellsSolve)
         call ocn_compute_field_volume_weighted_local_stats_max_level(dm
                              minLevelCell(1:nCellsSolve), maxLevelCell(
                              layerThickness(:,1:nCellsSolve), workArray
                              sums_tmp(variableIndex), sumSquares_tmp(va
                              mins_tmp(variableIndex), maxes_tmp(variabl
                              verticalSumMins_tmp(variableIndex), &
                              verticalSumMaxes_tmp(variableIndex))
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = min(verticalSumMins(variableIn
         verticalSumMaxes(variableIndex) = max(verticalSumMaxes(variable

         ! vertAleTransportTop vertical velocity
         variableIndex = variableIndex + 1
         workArray = vertAleTransportTop(1:nVertLevels,1:nCellsSolve)
         call ocn_compute_field_volume_weighted_local_stats_max_level(dm
                              minLevelCell(1:nCellsSolve), maxLevelCell(
                              layerThickness(:,1:nCellsSolve), workArray
                              sums_tmp(variableIndex), sumSquares_tmp(va
                              mins_tmp(variableIndex), maxes_tmp(variabl
                              verticalSumMins_tmp(variableIndex), &
                              verticalSumMaxes_tmp(variableIndex))
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = min(verticalSumMins(variableIn
         verticalSumMaxes(variableIndex) = max(verticalSumMaxes(variable

         ! lowFreqDivergence
         variableIndex = variableIndex + 1
         if (thicknessFilterActive) then
            call ocn_compute_field_volume_weighted_local_stats_max_level
                                 minLevelCell(1:nCellsSolve), maxLevelCe
                                 layerThickness(:,1:nCellsSolve), &
                                 lowFreqDivergence(:,1:nCellsSolve), &
                                 sums_tmp(variableIndex), sumSquares_tmp
                                 mins_tmp(variableIndex), maxes_tmp(vari
                                 verticalSumMins_tmp(variableIndex), &
                                 verticalSumMaxes_tmp(variableIndex))
            sums(variableIndex) = sums(variableIndex) + sums_tmp(variabl
            sumSquares(variableIndex) = sumSquares(variableIndex) + sumS
            mins(variableIndex) = min(mins(variableIndex), mins_tmp(vari
            maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(v
            verticalSumMins(variableIndex) = min(verticalSumMins(variabl
            verticalSumMaxes(variableIndex) = max(verticalSumMaxes(varia
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
            verticalSumMins_tmp(variableIndex) = 0.0_RKIND
            verticalSumMaxes_tmp(variableIndex) = 0.0_RKIND
            sums(variableIndex) = 0.0_RKIND
            sumSquares(variableIndex) = 0.0_RKIND
            mins(variableIndex) = 0.0_RKIND
            maxes(variableIndex) = 0.0_RKIND
            verticalSumMins(variableIndex) = 0.0_RKIND
            verticalSumMaxes(variableIndex) = 0.0_RKIND
         end if

         ! highFreqThickness
         variableIndex = variableIndex + 1
         if (thicknessFilterActive) then
            call ocn_compute_field_volume_weighted_local_stats_max_level
                                 minLevelCell(1:nCellsSolve), maxLevelCe
                                 layerThickness(:,1:nCellsSolve), &
                                 highFreqThickness(:,1:nCellsSolve), &
                                 sums_tmp(variableIndex), sumSquares_tmp
                                 mins_tmp(variableIndex), maxes_tmp(vari
                                 verticalSumMins_tmp(variableIndex), &
                                 verticalSumMaxes_tmp(variableIndex))
            sums(variableIndex) = sums(variableIndex) + sums_tmp(variabl
            sumSquares(variableIndex) = sumSquares(variableIndex) + sumS
            mins(variableIndex) = min(mins(variableIndex), mins_tmp(vari
            maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(v
            verticalSumMins(variableIndex) = min(verticalSumMins(variabl
            verticalSumMaxes(variableIndex) = max(verticalSumMaxes(varia
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
            verticalSumMins_tmp(variableIndex) = 0.0_RKIND
            verticalSumMaxes_tmp(variableIndex) = 0.0_RKIND
            sums(variableIndex) = 0.0_RKIND
            sumSquares(variableIndex) = 0.0_RKIND
            mins(variableIndex) = 0.0_RKIND
            maxes(variableIndex) = 0.0_RKIND
            verticalSumMins(variableIndex) = 0.0_RKIND
            verticalSumMaxes(variableIndex) = 0.0_RKIND
         end if

         ! active Tracers
         do iTracer=1,num_activeTracers
            variableIndex = variableIndex + 1
            workArray = activeTracers(iTracer,:,1:nCellsSolve)
            call ocn_compute_field_volume_weighted_local_stats_max_level
                                 minLevelCell(1:nCellsSolve), maxLevelCe
                                 layerThickness(:,1:nCellsSolve), workAr
                                 sums_tmp(variableIndex), sumSquares_tmp
                                 mins_tmp(variableIndex), maxes_tmp(vari
                                 verticalSumMins_tmp(variableIndex), &
                                 verticalSumMaxes_tmp(variableIndex))
            sums(variableIndex) = sums(variableIndex) + sums_tmp(variabl
            sumSquares(variableIndex) = sumSquares(variableIndex) + sumS
            mins(variableIndex) = min(mins(variableIndex), mins_tmp(vari
            maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(v
            verticalSumMins(variableIndex) = min(verticalSumMins(variabl
            verticalSumMaxes(variableIndex) = max(verticalSumMaxes(varia
         enddo

         ! layerThickness from previous timestep
         variableIndex = variableIndex + 1
         call ocn_compute_field_area_weighted_local_stats_max_level(dmin
                            minLevelCell(1:nCellsSolve), maxLevelCell(1:
                            layerThicknessPreviousTimestep(:,1:nCellsSol
                            sums_tmp(variableIndex), sumSquares_tmp(vari
                            mins_tmp(variableIndex), maxes_tmp(variableI
                            verticalSumMins_tmp(variableIndex), &
                            verticalSumMaxes_tmp(variableIndex))
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = min(verticalSumMins(variableIn
         verticalSumMaxes(variableIndex) = max(verticalSumMaxes(variable

         ! frazilLayerThicknessTendency
         variableIndex = variableIndex + 1
         if ( associated(frazilLayerThicknessTendency) ) then
            call ocn_compute_field_area_weighted_local_stats_max_level(d
                               minLevelCell(1:nCellsSolve), maxLevelCell
                               frazilLayerThicknessTendency(:,1:nCellsSo
                               sums_tmp(variableIndex), sumSquares_tmp(v
                               mins_tmp(variableIndex), maxes_tmp(variab
                               verticalSumMins_tmp(variableIndex), &
                               verticalSumMaxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
            verticalSumMins_tmp(variableIndex) = 0.0_RKIND
            verticalSumMaxes_tmp(variableIndex) = 0.0_RKIND
         end if
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = min(verticalSumMins(variableIn
         verticalSumMaxes(variableIndex) = max(verticalSumMaxes(variable

         ! evaporationFlux
         variableIndex = variableIndex + 1
         if ( associated(evaporationFlux) ) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                         areaCell(1:nCellsSolve), &
                         evaporationFlux(1:nCellsSolve), sums_tmp(variab
                         sumSquares_tmp(variableIndex), mins_tmp(variabl
                         maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = mins(variableIndex)
         verticalSumMaxes(variableIndex) = maxes(variableIndex)


         ! rainFlux
         variableIndex = variableIndex + 1
         if ( associated(rainFlux) ) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                         areaCell(1:nCellsSolve), &
                         rainFlux(1:nCellsSolve), sums_tmp(variableIndex
                         sumSquares_tmp(variableIndex), mins_tmp(variabl
                         maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = mins(variableIndex)
         verticalSumMaxes(variableIndex) = maxes(variableIndex)


         ! snowFlux
         variableIndex = variableIndex + 1
         if ( associated(snowFlux) ) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                         areaCell(1:nCellsSolve), &
                         snowFlux(1:nCellsSolve), sums_tmp(variableIndex
                         sumSquares_tmp(variableIndex), mins_tmp(variabl
                         maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = mins(variableIndex)
         verticalSumMaxes(variableIndex) = maxes(variableIndex)


         ! seaIceFreshWaterFlux
         variableIndex = variableIndex + 1
         if ( associated(seaIceFreshWaterFlux) ) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                         areaCell(1:nCellsSolve), &
                         seaIceFreshWaterFlux(1:nCellsSolve), sums_tmp(v
                         sumSquares_tmp(variableIndex), mins_tmp(variabl
                         maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = mins(variableIndex)
         verticalSumMaxes(variableIndex) = maxes(variableIndex)


         ! icebergFreshWaterFlux
         variableIndex = variableIndex + 1
         if ( associated(icebergFreshWaterFlux) ) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                         areaCell(1:nCellsSolve), &
                         icebergFreshWaterFlux(1:nCellsSolve), sums_tmp(
                         sumSquares_tmp(variableIndex), mins_tmp(variabl
                         maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = mins(variableIndex)
         verticalSumMaxes(variableIndex) = maxes(variableIndex)


         ! riverRunoffFlux
         variableIndex = variableIndex + 1
         if ( associated(riverRunoffFlux) ) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                         areaCell(1:nCellsSolve), &
                         riverRunoffFlux(1:nCellsSolve), sums_tmp(variab
                         sumSquares_tmp(variableIndex), mins_tmp(variabl
                         maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if
         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = mins(variableIndex)
         verticalSumMaxes(variableIndex) = maxes(variableIndex)


         ! iceRunoffFlux
         variableIndex = variableIndex + 1
         if ( associated(iceRunoffFlux) ) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                         areaCell(1:nCellsSolve), &
                         iceRunoffFlux(1:nCellsSolve), sums_tmp(variable
                         sumSquares_tmp(variableIndex), mins_tmp(variabl
                         maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if

         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = mins(variableIndex)
         verticalSumMaxes(variableIndex) = maxes(variableIndex)

         ! temperature flux
         variableIndex = variableIndex + 1
         if ( associated(activeTracersSurfaceFlux) ) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                   areaCell(1:nCellsSolve), &
                   activeTracersSurfaceFlux(1,1:nCellsSolve), sums_tmp(v
                   sumSquares_tmp(variableIndex), mins_tmp(variableIndex
                   maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if

         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = mins(variableIndex)
         verticalSumMaxes(variableIndex) = maxes(variableIndex)

         ! salinity flux
         variableIndex = variableIndex + 1
         if ( associated(activeTracersSurfaceFlux) ) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                   areaCell(1:nCellsSolve), &
                   activeTracersSurfaceFlux(2,1:nCellsSolve), sums_tmp(v
                   sumSquares_tmp(variableIndex), mins_tmp(variableIndex
                   maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if

         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = mins(variableIndex)
         verticalSumMaxes(variableIndex) = maxes(variableIndex)

         ! salinity restoring flux
         variableIndex = variableIndex + 1
         if ( associated(activeTracersPistonVelocity) .and. associated(a
            allocate (restoringSaltFlux(nCellsSolve))
            restoringSaltFlux = activeTracersPistonVelocity(2,1:nCellsSo
                                activeTracersSurfaceRestoringValue(2,1:n
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                   areaCell(1:nCellsSolve), &
                   restoringSaltFlux(1:nCellsSolve), sums_tmp(variableIn
                   sumSquares_tmp(variableIndex), mins_tmp(variableIndex
                   maxes_tmp(variableIndex))
            deallocate (restoringSaltFlux)
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if

         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = mins(variableIndex)
         verticalSumMaxes(variableIndex) = maxes(variableIndex)

         ! landIceFreshwaterFlux
         variableIndex = variableIndex + 1
         if ( associated(landIceFreshwaterFlux) ) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                         landIceFloatingArea, &
                         landIceFreshwaterFlux(1:nCellsSolve), sums_tmp(
                         sumSquares_tmp(variableIndex), mins_tmp(variabl
                         maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if

         ! landIceFreshwaterFluxTotal
         variableIndex = variableIndex + 1
         if ( associated(landIceFreshwaterFluxTotal) ) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                         landIceFloatingArea, &
                         landIceFreshwaterFluxTotal(1:nCellsSolve), sums
                         sumSquares_tmp(variableIndex), mins_tmp(variabl
                         maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if

         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = mins(variableIndex)
         verticalSumMaxes(variableIndex) = maxes(variableIndex)

         ! accumulatedLandIceMass
         variableIndex = variableIndex + 1
         if ( associated(accumulatedLandIceMass) ) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                         landIceFloatingArea, &
                         accumulatedLandIceMass(1:nCellsSolve), sums_tmp
                         sumSquares_tmp(variableIndex), mins_tmp(variabl
                         maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if

         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = mins(variableIndex)
         verticalSumMaxes(variableIndex) = maxes(variableIndex)

         ! accumulatedLandIceHeat
         variableIndex = variableIndex + 1
         if ( associated(accumulatedLandIceHeat) ) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                         landIceFloatingArea, &
                         accumulatedLandIceHeat(1:nCellsSolve), sums_tmp
                         sumSquares_tmp(variableIndex), mins_tmp(variabl
                         maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if

         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = mins(variableIndex)
         verticalSumMaxes(variableIndex) = maxes(variableIndex)

         ! accumulatedLandIceFrazilMass
         variableIndex = variableIndex + 1
         if (landIceFluxesPkgActive .and. frazilIcePkgActive) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                         landIceFloatingArea, &
                         accumulatedLandIceFrazilMass(1:nCellsSolve), su
                         sumSquares_tmp(variableIndex), mins_tmp(variabl
                         maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if

         ! accumulatedLandIceFrazilEnergy
         variableIndex = variableIndex + 1
         if (landIceFluxesPkgActive .and. frazilIcePkgActive) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                         landIceFloatingArea, &
                         accumulatedLandIceFrazilEnergy(1:nCellsSolve), 
                         sumSquares_tmp(variableIndex), mins_tmp(variabl
                         maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if

         ! frazilIceFreshwaterFlux
         variableIndex = variableIndex + 1
         if ( associated(frazilIceFreshwaterFlux) ) then
            call ocn_compute_field_area_weighted_local_stats_surface(dmi
                         areaCell(1:nCellsSolve), &
                         frazilIceFreshwaterFlux(1:nCellsSolve), sums_tm
                         sumSquares_tmp(variableIndex), mins_tmp(variabl
                         maxes_tmp(variableIndex))
         else
            sums_tmp(variableIndex) = 0.0_RKIND
            sumSquares_tmp(variableIndex) = 0.0_RKIND
            mins_tmp(variableIndex) = 0.0_RKIND
            maxes_tmp(variableIndex) = 0.0_RKIND
         end if

         sums(variableIndex) = sums(variableIndex) + sums_tmp(variableIn
         sumSquares(variableIndex) = sumSquares(variableIndex) + sumSqua
         mins(variableIndex) = min(mins(variableIndex), mins_tmp(variabl
         maxes(variableIndex) = max(maxes(variableIndex), maxes_tmp(vari
         verticalSumMins(variableIndex) = mins(variableIndex)
         verticalSumMaxes(variableIndex) = maxes(variableIndex)


         deallocate(workArray)

         nVariables = variableIndex
         nSums = nVariables
         nMins = nVariables
         nMaxes = nVariables

         nSums = nSums + 1
         sums(nSums) = sums(nSums) + sum(areaCell(1:nCellsSolve))

         nSums = nSums + 1
         sums(nSums) = sums(nSums) + sum(dcEdge(1:nEdgesSolve)*dvEdge(1:

         nSums = nSums + 1
         sums(nSums) = sums(nSums) + sum(areaTriangle(1:nVerticesSolve))

         nSums = nSums + 1
         sums(nSums) = sums(nSums) + nCellsSolve

         nSums = nSums + 1
         sums(nSums) = sums(nSums) + nEdgesSolve

         nSums = nSums + 1
         sums(nSums) = sums(nSums) + nVerticesSolve

         nSums = nSums + 1
         sums(nSums) = sums(nSums) + sum(landIceFloatingArea)

         localCFL = 0.0_RKIND
         do iEdge = 1,nEdgesSolve
            localCFL = max(localCFL, &
                           maxval(dt*abs(normalVelocity(minLevelEdgeBot(
         end do
         nMaxes = nMaxes + 1
         maxes(nMaxes) = localCFL
         do i = 1, nVariables
            mins(nMins+i) = min(mins(nMins+i),verticalSumMins(i))
            maxes(nMaxes+i) = max(maxes(nMaxes+i),verticalSumMaxes(i))
         end do

         nMins = nMins + nVariables
         nMaxes = nMaxes + nVariables

         deallocate(areaEdge)

         deallocate(landIceFloatingArea)

         block => block % next
      end do

      ! global reduction of the 5 arrays (packed into 3 to minimize glob
      call mpas_dmpar_sum_real_array(dminfo, nSums, sums(1:nSums), reduc
      sums(1:nVariables) = reductions(1:nVariables)
      areaCellGlobal = reductions(nVariables+1)
      areaEdgeGlobal = reductions(nVariables+2)
      areaTriangleGlobal = reductions(nVariables+3)
      nCellsGlobal = int(reductions(nVariables+4))
      nEdgesGlobal = int(reductions(nVariables+5))
      nVerticesGlobal = int(reductions(nVariables+6))
      landIceFloatingAreaSum = reductions(nVariables+7)
      call mpas_dmpar_sum_real_array(dminfo, nVariables, sumSquares(1:nV
      sumSquares(1:nVariables) = reductions(1:nVariables)

      call mpas_dmpar_min_real_array(dminfo, nMins, mins(1:nMins), reduc
      mins(1:nVariables) = reductions(1:nVariables)
      verticalSumMins(1:nVariables) = reductions(nMins-nVariables+1:nMin

      call mpas_dmpar_max_real_array(dminfo, nMaxes, maxes(1:nMaxes), re
      maxes(1:nVariables) = reductions(1:nVariables)
      CFLNumberGlobal = reductions(nVariables+1)
      verticalSumMaxes(1:nVariables) = reductions(nMaxes-nVariables+1:nM

      volumeCellGlobal = sums(1)
      volumeEdgeGlobal = sums(4)

      ! compute the averages (slightly different depending on how the su
      variableIndex = 0

      ! layerThickness
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaCellGlobal*nVer
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaCellGloba

      ! set current ocean volume to be used for volume change diagnostic
      currentVolume = sums(variableIndex)

      ! normalVelocity
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/volumeEdgeGlobal
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/volumeEdgeGlob

      ! tangentialVelocity
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/volumeEdgeGlobal
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/volumeEdgeGlob

      ! layerThicknessEdgeMean
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaEdgeGlobal*nVer
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaEdgeGloba

      ! relativeVorticity
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaTriangleGlobal*
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaTriangleG

      ! enstrophy
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaTriangleGlobal*
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaTriangleG

      ! kineticEnergyCell
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/volumeCellGlobal
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/volumeCellGlob

      ! normalizedAbsoluteVorticity
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/volumeEdgeGlobal
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/volumeEdgeGlob

      ! pressure
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/volumeCellGlobal
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/volumeCellGlob

      ! montgomeryPotential
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/volumeCellGlobal
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/volumeCellGlob

      ! vertVelocityTop vertical velocity
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/volumeCellGlobal
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/volumeCellGlob

      ! vertAleTransportTop vertical velocity
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/volumeCellGlobal
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/volumeCellGlob

      if (thicknessFilterActive) then
         ! lowFreqDivergence
         variableIndex = variableIndex + 1
         averages(variableIndex) = sums(variableIndex)/volumeCellGlobal
         rms(variableIndex) = sqrt(sumSquares(variableIndex)/volumeCellG

         ! highFreqThickness
         variableIndex = variableIndex + 1
         averages(variableIndex) = sums(variableIndex)/volumeCellGlobal
         rms(variableIndex) = sqrt(sumSquares(variableIndex)/volumeCellG
      else
         ! lowFreqDivergence
         variableIndex = variableIndex + 1
         averages(variableIndex) = 0.0_RKIND
         rms(variableIndex) = 0.0_RKIND

         ! highFreqThickness
         variableIndex = variableIndex + 1
         averages(variableIndex) = 0.0_RKIND
         rms(variableIndex) = 0.0_RKIND
      end if

      ! active tracers
      do iTracer=1,num_activeTracers
        variableIndex = variableIndex + 1
        averages(variableIndex) = sums(variableIndex)/volumeCellGlobal
        rms(variableIndex) = sqrt(sumSquares(variableIndex)/volumeCellGl
      enddo

      ! layerThickness from previous timestep
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaCellGlobal*nVer
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaCellGloba

      ! calculate change in ocean volume
      totalVolumeChange = currentVolume - sums(variableIndex)

      ! frazilLayerThicknessTendency
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaCellGlobal*nVer
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaCellGloba

      ! start accumulating fresh water inputs
      netFreshwaterInput = dt * sums(variableIndex)

      ! evaporationFlux
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaCellGlobal)
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaCellGloba

      ! continue accumulating fresh water inputs
      netFreshwaterInput = netFreshwaterInput + sums(variableIndex) * dt

      ! rainFlux
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaCellGlobal)
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaCellGloba

      ! continue accumulating fresh water inputs
      netFreshwaterInput = netFreshwaterInput + sums(variableIndex) * dt

      ! snowFlux
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaCellGlobal)
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaCellGloba

      ! continue accumulating fresh water inputs
      netFreshwaterInput = netFreshwaterInput + sums(variableIndex) * dt

      ! seaIceFreshWaterFlux
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaCellGlobal)
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaCellGloba

      ! continue accumulating fresh water inputs
      netFreshwaterInput = netFreshwaterInput + sums(variableIndex) * dt

      ! icebergFreshWaterFlux
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaCellGlobal)
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaCellGloba

      ! continue accumulating fresh water inputs
      netFreshwaterInput = netFreshwaterInput + sums(variableIndex) * dt

      ! riverRunoffFlux
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaCellGlobal)
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaCellGloba

      ! continue accumulating fresh water inputs
      netFreshwaterInput = netFreshwaterInput + sums(variableIndex) * dt

      ! iceRunoffFlux
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaCellGlobal)
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaCellGloba

      ! continue accumulating fresh water inputs
      netFreshwaterInput = netFreshwaterInput + sums(variableIndex) * dt

      ! temperature flux
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaCellGlobal)
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaCellGloba

      ! salinity flux
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaCellGlobal)
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaCellGloba

      ! salinity restoring flux
      variableIndex = variableIndex + 1
      averages(variableIndex) = sums(variableIndex)/(areaCellGlobal)
      rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaCellGloba

      ! landIceFreshwaterFlux
      variableIndex = variableIndex + 1
      if (associated(landIceFreshwaterFlux) .and. landIceFloatingAreaSum
         averages(variableIndex) = sums(variableIndex)/(landIceFloatingA
         rms(variableIndex) = sqrt(sumSquares(variableIndex)/(landIceFlo
      else
         averages(variableIndex) = 0.0_RKIND
         rms(variableIndex) = 0.0_RKIND
      end if

      ! landIceFreshwaterFluxTotal
      variableIndex = variableIndex + 1
      if (associated(landIceFreshwaterFluxTotal) .and. landIceFloatingAr
         averages(variableIndex) = sums(variableIndex)/(landIceFloatingA
         rms(variableIndex) = sqrt(sumSquares(variableIndex)/(landIceFlo
      else
         averages(variableIndex) = 0.0_RKIND
         rms(variableIndex) = 0.0_RKIND
      end if

      ! continue accumulating fresh water inputs
      netFreshwaterInput = netFreshwaterInput + sums(variableIndex) * dt

      ! accumulatedLandIceMass
      variableIndex = variableIndex + 1
      if (associated(accumulatedLandIceMass) .and. landIceFloatingAreaSu
         averages(variableIndex) = sums(variableIndex)/(landIceFloatingA
         rms(variableIndex) = sqrt(sumSquares(variableIndex)/(landIceFlo
      else
         averages(variableIndex) = 0.0_RKIND
         rms(variableIndex) = 0.0_RKIND
      end if

      ! accumulatedLandIceHeat
      variableIndex = variableIndex + 1
      if (associated(accumulatedLandIceHeat) .and. landIceFloatingAreaSu
         averages(variableIndex) = sums(variableIndex)/(landIceFloatingA
         rms(variableIndex) = sqrt(sumSquares(variableIndex)/(landIceFlo
      else
         averages(variableIndex) = 0.0_RKIND
         rms(variableIndex) = 0.0_RKIND
      end if

      ! accumulatedLandIceFrazilMass
      variableIndex = variableIndex + 1
      if (landIceFluxesPkgActive .and. frazilIcePkgActive .and. landIceF
         averages(variableIndex) = sums(variableIndex)/(landIceFloatingA
         rms(variableIndex) = sqrt(sumSquares(variableIndex)/(landIceFlo
      else
         averages(variableIndex) = 0.0_RKIND
         rms(variableIndex) = 0.0_RKIND
      end if

      ! accumulatedLandIceFrazilEnergy
      variableIndex = variableIndex + 1
      if (landIceFluxesPkgActive .and. frazilIcePkgActive .and. landIceF
         averages(variableIndex) = sums(variableIndex)/(landIceFloatingA
         rms(variableIndex) = sqrt(sumSquares(variableIndex)/(landIceFlo
      else
         averages(variableIndex) = 0.0_RKIND
         rms(variableIndex) = 0.0_RKIND
      end if

      ! frazilIceFreshwaterFlux
      variableIndex = variableIndex + 1
      if (frazilIcePkgActive) then
         averages(variableIndex) = sums(variableIndex)/(areaCellGlobal)
         rms(variableIndex) = sqrt(sumSquares(variableIndex)/(areaCellGl
      else
         averages(variableIndex) = 0.0_RKIND
         rms(variableIndex) = 0.0_RKIND
      end if

      if (config_scale_dismf_by_removed_ice_runoff) then
         block => domain % blocklist
         call mpas_pool_get_subpool(block % structs, 'forcing', forcingP
         call mpas_pool_get_array(globalStatsAMPool, 'gsRunningMeanRemov
         call mpas_pool_get_array(forcingPool, 'runningMeanRemovedIceRun
         gsRunningMeanRemovedIceRunoff = runningMeanRemovedIceRunoff
      end if

      if (config_use_precip_scaling) then
         block => domain % blocklist
         call mpas_pool_get_subpool(block % structs, 'forcing', forcingP
         call mpas_pool_get_array(globalStatsAMPool, 'gsSFWFScalingFacto
         call mpas_pool_get_array(forcingPool, 'SFWFScalingFactor', SFWF
         gsSFWFScalingFactor = SFWFScalingFactor
      end if 

      ! calculate fresh water conservation check quantities
      absoluteFreshWaterConservation = totalVolumeChange - netFreshwater
      if (abs(totalVolumeChange) < 1e-12_RKIND) then
         relativeFreshWaterConservation = 0.0_RKIND
      else
         relativeFreshWaterConservation = (totalVolumeChange - netFreshw
      endif

      minGlobalStats(1:nVariables) =  mins(1:nVariables)
      maxGlobalStats(1:nVariables) =  maxes(1:nVariables)
      sumGlobalStats(1:nVariables) =  sums(1:nVariables)

      if (config_AM_globalStats_text_file) then

         ! write out the data to files
         if (dminfo % my_proc_id == IO_NODE) then
            fileID = getFreeUnit()
            open(fileID,file=trim(config_AM_globalStats_directory)//'/st
            write (fileID,'(100es24.14)') daysSinceStartOfSim, mins(1:nV
            close (fileID)
            open(fileID,file=trim(config_AM_globalStats_directory)//'/st
            write (fileID,'(100es24.14)') daysSinceStartOfSim, maxes(1:n
            close (fileID)
            open(fileID,file=trim(config_AM_globalStats_directory)//'/st
            write (fileID,'(100es24.14)') daysSinceStartOfSim, sums(1:nV
            close (fileID)
            open(fileID,file=trim(config_AM_globalStats_directory)//'/st
            write (fileID,'(100es24.14)') daysSinceStartOfSim, rms(1:nVa
            close (fileID)
            open(fileID,file=trim(config_AM_globalStats_directory)//'/st
            write (fileID,'(100es24.14)') daysSinceStartOfSim, averages(
            close (fileID)
            open(fileID,file=trim(config_AM_globalStats_directory)//'/st
            write (fileID,'(a,2es24.14)') trim(xtime), daysSinceStartOfS
            close (fileID)
            open(fileID,file=trim(config_AM_globalStats_directory)//'/st
            write (fileID,'(100es24.14)') verticalSumMins(1:nVariables)
            close (fileID)
            open(fileID,file=trim(config_AM_globalStats_directory)//'/st
            write (fileID,'(100es24.14)') verticalSumMaxes(1:nVariables)
            close (fileID)
         end if

      endif

   end subroutine ocn_compute_global_stats!}}}

!***********************************************************************
!
!  routine ocn_restart_global_stats
!
!> \brief   Save restart for MPAS-Ocean analysis member
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine conducts computation required to save a restart state
!>  for the MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_restart_global_stats(domain, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      err = 0

   end subroutine ocn_restart_global_stats!}}}

!***********************************************************************
!
!  routine ocn_finalize_global_stats
!
!> \brief   Finalize MPAS-Ocean analysis member
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine conducts all finalizations required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_finalize_global_stats(domain, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      err = 0

   end subroutine ocn_finalize_global_stats!}}}

   subroutine ocn_compute_field_area_weighted_local_stats_max_level(dmin
      localSum, localRMS, localMin, localMax, localVertSumMin, localVert

      implicit none

      type (dm_info), intent(in) :: dminfo
      integer, intent(in) :: nVertLevels, nElements
      integer, dimension(nElements), intent(in) :: minLevel, maxLevel
      real (kind=RKIND), dimension(nElements), intent(in) :: areas
      real (kind=RKIND), dimension(nVertLevels, nElements), intent(in) :
      real (kind=RKIND), intent(out) :: localSum, localRMS, localMin, lo
      localVertSumMax

      integer :: elementIndex
      real (kind=RKIND) :: colSum, colRMS

      localSum = 0.0_RKIND
      localRMS = 0.0_RKIND
      localMin =  1.0e34_RKIND
      localMax = -1.0e34_RKIND
      localVertSumMin =  1.0e34_RKIND
      localVertSumMax = -1.0e34_RKIND

      do elementIndex = 1, nElements
        colSum = sum(field(minLevel(elementIndex):maxLevel(elementIndex)
        localSum = localSum + areas(elementIndex) * colSum
        colRMS = sum(field(minLevel(elementIndex):maxLevel(elementIndex)
        localRMS = localRMS + areas(elementIndex) * colRMS
        localMin = min(localMin,minval(field(minLevel(elementIndex):maxL
        localMax = max(localMax,maxval(field(minLevel(elementIndex):maxL
        localVertSumMin = min(localVertSumMin,colSum)
        localVertSumMax = max(localVertSumMax,colSum)
      end do

   end subroutine ocn_compute_field_area_weighted_local_stats_max_level!

   subroutine ocn_compute_field_volume_weighted_local_stats_max_level(dm
                              layerThickness, field, localSum, localRMS,
                              localMax, localVertSumMin, localVertSumMax

      implicit none

      type (dm_info), intent(in) :: dminfo
      integer, intent(in) :: nVertLevels, nElements
      integer, dimension(nElements), intent(in) :: minLevel, maxLevel
      real (kind=RKIND), dimension(nElements), intent(in) :: areas
      real (kind=RKIND), dimension(nVertLevels, nElements), intent(in) :
      real (kind=RKIND), dimension(nVertLevels, nElements), intent(in) :
      real (kind=RKIND), intent(out) :: localSum, localRMS, localMin, lo
         localVertSumMax

      integer :: elementIndex
      real (kind=RKIND) :: thicknessWeightedColSum, thicknessWeightedCol

      localSum = 0.0_RKIND
      localRMS = 0.0_RKIND
      localMin =  1.0e34_RKIND
      localMax = -1.0e34_RKIND
      localVertSumMin =  1.0e34_RKIND
      localVertSumMax = -1.0e34_RKIND

      do elementIndex = 1, nElements
        thicknessWeightedColSum = sum(layerThickness(minLevel(elementInd
                                * field(minLevel(elementIndex):maxLevel(
        localSum = localSum + areas(elementIndex) * thicknessWeightedCol
        thicknessWeightedColRMS = sum(layerThickness(minLevel(elementInd
                                * field(minLevel(elementIndex):maxLevel(
        localRMS = localRMS + areas(elementIndex) * thicknessWeightedCol
        localMin = min(localMin,minval(field(minLevel(elementIndex):maxL
        localMax = max(localMax,maxval(field(minLevel(elementIndex):maxL
        localVertSumMin = min(localVertSumMin,thicknessWeightedColSum)
        localVertSumMax = max(localVertSumMax,thicknessWeightedColSum)
      end do

   end subroutine ocn_compute_field_volume_weighted_local_stats_max_leve

   subroutine ocn_compute_field_area_weighted_local_stats_surface(dminfo
      localSum, localRMS, localMin, localMax)

      implicit none

      type (dm_info), intent(in) :: dminfo
      integer, intent(in) :: nElements
      real (kind=RKIND), dimension(nElements), intent(in) :: areas, fiel
      real (kind=RKIND), intent(out) :: localSum, localRMS, localMin, lo

      integer :: elementIndex

      localSum = 0.0_RKIND
      localRMS = 0.0_RKIND
      localMin =  1.0e34_RKIND
      localMax = -1.0e34_RKIND

      do elementIndex = 1, nElements
        localSum = localSum + areas(elementIndex) * field(elementIndex)
        localRMS = localRMS + areas(elementIndex) * field(elementIndex)*
        localMin = min(localMin,field(elementIndex))
        localMax = max(localMax,field(elementIndex))
      end do

   end subroutine ocn_compute_field_area_weighted_local_stats_surface!}}

end module ocn_global_stats

! vim: foldmethod=marker
