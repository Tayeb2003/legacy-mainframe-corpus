! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_surface_area_weighted_averages
!
!> \brief MPAS ocean analysis member: areal-{min,max,avg} of 2D fields
!> \author Todd Ringler
!> \date   April 24, 2015
!> \details
!>  MPAS ocean analysis member: surface-area-weighted averages
!
!-----------------------------------------------------------------------

module ocn_surface_area_weighted_averages

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timekeeping
   use mpas_stream_manager
   use mpas_log

   use ocn_constants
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

   public :: ocn_init_surface_area_weighted_averages, &
             ocn_compute_surface_area_weighted_averages, &
             ocn_restart_surface_area_weighted_averages, &
             ocn_finalize_surface_area_weighted_averages

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains


!***********************************************************************
!
!  routine ocn_init_surface_area_weighted_averages
!
!> \brief   Initialize MPAS-Ocean analysis member
!> \author  Todd Ringler
!> \date    April 24, 2015
!> \details
!>  This routine conducts all initializations required for the
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_init_surface_area_weighted_averages(domain, err)!{{{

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

   end subroutine ocn_init_surface_area_weighted_averages!}}}

!***********************************************************************
!
!  routine ocn_compute_surface_area_weighted_averages
!
!> \brief   Compute MPAS-Ocean analysis member
!> \author  Todd Ringler
!> \date    April 24, 2015
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_compute_surface_area_weighted_averages(domain, timeLev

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

      type (dm_info) :: dminfo
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: surfaceAreaWeightedAveragesAMPoo
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: tracersPool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: forcingPool
      type (mpas_pool_type), pointer :: tracersSurfaceFluxPool

      real (kind=RKIND), dimension(:,:), pointer :: minValueWithinOceanR
      real (kind=RKIND), dimension(:,:), pointer :: maxValueWithinOceanR
      real (kind=RKIND), dimension(:,:), pointer :: avgValueWithinOceanR

      ! pointers to data in pools to be analyzed
      ! bulkForcing Pkg
      real (kind=RKIND), dimension(:), pointer :: latentHeatFlux
      real (kind=RKIND), dimension(:), pointer :: sensibleHeatFlux
      real (kind=RKIND), dimension(:), pointer :: longWaveHeatFluxUp
      real (kind=RKIND), dimension(:), pointer :: longWaveHeatFluxDown
      real (kind=RKIND), dimension(:), pointer :: seaIceHeatFlux
      real (kind=RKIND), dimension(:), pointer :: icebergHeatFlux
      real (kind=RKIND), dimension(:), pointer :: shortWaveHeatFlux
      real (kind=RKIND), dimension(:), pointer :: evaporationFlux
      real (kind=RKIND), dimension(:), pointer :: seaIceFreshWaterFlux
      real (kind=RKIND), dimension(:), pointer :: icebergFreshWaterFlux
      real (kind=RKIND), dimension(:), pointer :: riverRunoffFlux
      real (kind=RKIND), dimension(:), pointer :: iceRunoffFlux
      real (kind=RKIND), dimension(:), pointer :: rainFlux
      real (kind=RKIND), dimension(:), pointer :: snowFlux

      ! frazilIce Pkg
      real (kind=RKIND), dimension(:), pointer :: seaIceEnergy

      real (kind=RKIND), dimension(:), pointer :: surfaceThicknessFlux
      real (kind=RKIND), dimension(:,:), pointer :: activeTracersSurface
      real (kind=RKIND), dimension(:), pointer ::  penetrativeTemperatur

      real (kind=RKIND), dimension(:), pointer :: seaIceSalinityFlux
      real (kind=RKIND), dimension(:), pointer :: surfaceStressMagnitude
      real (kind=RKIND), dimension(:), pointer :: windStressZonal
      real (kind=RKIND), dimension(:), pointer :: windStressMeridional
      real (kind=RKIND), dimension(:), pointer :: atmosphericPressure
      real (kind=RKIND), dimension(:), pointer :: ssh
      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers

      ! pointers to data in mesh pool
      integer, pointer :: nCells, nCellsSolve, nSfcAreaWeightedAvgFields
      integer, pointer :: indexTemperature, indexSalinity
      real (kind=RKIND), dimension(:), pointer ::  areaCell, lonCell, la

      ! scratch space
      real (kind=RKIND), dimension(:,:), allocatable :: workArray
      real (kind=RKIND), dimension(:), allocatable :: workMask, workMin,

      ! local variables
      integer :: iDataField, nDefinedDataFields
      integer :: iCell, iRegion, iTracer, err_tmp
      integer :: n

      ! package flag
      logical, pointer :: activeTracersBulkRestoringPKG
      logical, pointer :: frazilIcePkgActive

      ! buffers data for message passaging
      integer :: kBuffer, kBufferLength
      real (kind=RKIND), dimension(:), allocatable :: workBufferSum, wor
      real (kind=RKIND), dimension(:), allocatable :: workBufferMin, wor
      real (kind=RKIND), dimension(:), allocatable :: workBufferMax, wor

      ! assume no error
      err = 0

      ! get status of other packages
      call mpas_pool_get_package(ocnPackages, 'activeTracersBulkRestorin
      call mpas_pool_get_package(ocnPackages, 'frazilIceActive', frazilI

      ! set highest level pointer
      dminfo = domain % dminfo

      ! find the number of regions
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nOc

      ! find the number of data fields
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nSf

      ! allocate buffer for message passing
      kBuffer=0
      kBufferLength=nOceanRegions*nSfcAreaWeightedAvgFields
      allocate(workBufferSum(kBufferLength))
      allocate(workBufferMin(kBufferLength))
      allocate(workBufferMax(kBufferLength))
      allocate(workBufferSumReduced(kBufferLength))
      allocate(workBufferMinReduced(kBufferLength))
      allocate(workBufferMaxReduced(kBufferLength))
      workBufferSum=0.0_RKIND
      workBufferMin=0.0_RKIND
      workBufferMax=0.0_RKIND
      workBufferSumReduced=0.0_RKIND
      workBufferMinReduced=0.0_RKIND
      workBufferMaxReduced=0.0_RKIND

      ! loop over all ocean regions
      do iRegion=1,nOceanRegions

         ! get pointers to analysis member arrays
         call mpas_pool_get_subpool(domain % blocklist % structs, 'surfa
         call mpas_pool_get_array(surfaceAreaWeightedAveragesAMPool, 'mi
         call mpas_pool_get_array(surfaceAreaWeightedAveragesAMPool, 'ma
         call mpas_pool_get_array(surfaceAreaWeightedAveragesAMPool, 'av
   
         ! loop over blocks
         ! NOTE: code is not valid for multiple blocks !
         block => domain % blocklist
         do while (associated(block))
            ! get pointers to pools
            call mpas_pool_get_subpool(block % structs, 'state', statePo
            call mpas_pool_get_subpool(statePool, 'tracers', tracersPool
            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool
            call mpas_pool_get_subpool(block % structs, 'forcing', forci
            call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceFlux'
   
            ! get pointers to mesh
            call mpas_pool_get_dimension(block % dimensions, 'nCellsSolv
            call mpas_pool_get_dimension(block % dimensions, 'nCells', n
            call mpas_pool_get_dimension(block % dimensions, 'nSfcAreaWe
            call mpas_pool_get_dimension(block % dimensions, 'nOceanRegi
            call mpas_pool_get_dimension(tracersPool, 'index_temperature
            call mpas_pool_get_dimension(tracersPool, 'index_salinity', 
            call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
            call mpas_pool_get_array(meshPool, 'lonCell', lonCell)
            call mpas_pool_get_array(meshPool, 'latCell', latCell)
   
            ! test to make sure the arrays are big enough
            nDefinedDataFields = size(avgValueWithinOceanRegion,dim=1)
            if (nDefinedDataFields > nSfcAreaWeightedAvgFields) then
                call mpas_log_write("nDefinedDataFields > nLayerVolWeigh
                   "    increase size of ocn_layer_volume_weighted_avera
            endif
   
            allocate(workArray(nDefinedDataFields, size(areaCell)), &
                     workMask(size(areaCell)), &
                     workMin(nDefinedDataFields), &
                     workMax(nDefinedDataFields), &
                     workSum(nDefinedDataFields))
   
            ! get pointers to data that will be analyzed
            ! listed in the order in which the fields appear in {avg,min
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            if (frazilIcePkgActive)   call mpas_pool_get_array(forcingPo
            call mpas_pool_get_array(forcingPool, 'surfaceThicknessFlux'
            call mpas_pool_get_array(tracersSurfaceFluxPool, 'activeTrac
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            call mpas_pool_get_array(forcingPool, 'surfaceStressMagnitud
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            if (activeTracersBulkRestoringPKG) call mpas_pool_get_array(
            call mpas_pool_get_array(forcingPool, 'atmosphericPressure',
            call mpas_pool_get_array(statePool, 'ssh', ssh, 1)
            call mpas_pool_get_array(tracersPool, 'activeTracers', activ
   
            ! compute mask
            call compute_mask(nCells, nCellsSolve, iRegion, lonCell, lat
   
            ! copy data into work array
            ! Note: Order of indices must match the ordering of vars in 
            !       (and all var_arrays in Registry_surface_area_weighte
   
            !initialize workArray to zeros
            workArray(:,:) = 0.0_RKIND
            n = 1
            workArray(n,:) = workMask(:)
            n = n + 1
            workArray(n,:) = areaCell(:)
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = latentHe
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = sensible
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = longWave
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = longWave
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = seaIceHe
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = icebergH
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = shortWav
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = evaporat
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = seaIceFr
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = icebergF
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = riverRun
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = iceRunof
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = rainFlux
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = snowFlux
            n = n + 1
            if (frazilIcePkgActive) workArray(n,:) = seaIceEnergy(:)
            n = n + 1
            workArray(n,:) = surfaceThicknessFlux(:)
            n = n + 1
            workArray(n,:) = activeTracersSurfaceFlux(indexTemperature,:
            n = n + 1
            workArray(n,:) = activeTracersSurfaceFlux(indexSalinity,:)
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = seaIceSa
            n = n + 1
            workArray(n,:) = surfaceStressMagnitude(:)
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = windStre
            n = n + 1
            if (activeTracersBulkRestoringPKG) workArray(n,:) = windStre
            n = n + 1
            workArray(n,:) = atmosphericPressure(:)
            n = n + 1
            workArray(n,:) = ssh(:)
            n = n + 1
            workArray(n,:) = activeTracers(indexTemperature,1,:)
            n = n + 1
            workArray(n,:) = activeTracers(indexSalinity,1,:)
            n = n + 1
            workArray(n,:) = boundaryLayerDepth(:)
   
            ! build net heat, salinity and fresh water budget
            ! net heat into ocean = latentHeatFlux + sensibleHeatFlux + 
            !                     + shortWaveHeatFlux + seaIceHeatFlux +
            ! net salinity into ocean = seaIceSalinityFlux
            ! net freshwater into ocean = evaporationFlux + seaIceFreshW
            !                           + rainFlux + snowFlux + (?seaIce
            if (activeTracersBulkRestoringPKG) then
               n = n + 1
               workArray(n,:) =   latentHeatFlux(:) &
                                 + sensibleHeatFlux(:) &
                                 + longWaveHeatFluxUp(:) &
                                 + longWaveHeatFluxDown(:) &
                                 + shortWaveHeatFlux(:)  &
                                 + seaIceHeatFlux(:) &
                                 + icebergHeatFlux(:)
                        !        + seaIceEnergy
               n = n + 1
               workArray(n,:) =   seaIceSalinityFlux(:)
               n = n + 1
               workArray(n,:) =   evaporationFlux(:) &
                                 + seaIceFreshWaterFlux(:) &
                                 + icebergFreshWaterFlux(:) &
                                 + riverRunoffFlux(:) &
                                 + iceRunoffFlux(:) &
                                 + rainFlux(:) &
                                 + snowFlux(:)
                        !        + seaIceEnergy(:)
            end if
            ! Note: if any fields get added after this, the indexing for
   
            call compute_statistics(nDefinedDataFields, nCellsSolve, wor
   
            ! store data in buffer in order to allow only three dmpar ca
            do iDataField=1,nDefinedDataFields
               kBuffer = kBuffer+1
               workBufferSum(kBuffer) = workSum(iDataField)
               workBufferMin(kBuffer) = workMin(iDataField)
               workBufferMax(kBuffer) = workMax(iDataField)
            enddo
   
            ! deallocate scratch fields
            deallocate(workArray, &
                       workMask, &
                       workMin, &
                       workMax, &
                       workSum)

            block => block % next
         end do

      end do ! iRegion

      ! communication
      call mpas_dmpar_sum_real_array(dminfo, kBufferLength, workBufferSu
      call mpas_dmpar_min_real_array(dminfo, kBufferLength, workBufferMi
      call mpas_dmpar_max_real_array(dminfo, kBufferLength, workBufferMa

      ! unpack the buffer into intent(out) of this analysis member
      ! Note: Order of indices matchies the ordering of vars in var_arra
      kBuffer=0
      do iRegion=1,nOceanRegions
        do iDataField=1,nDefinedDataFields
           kBuffer = kBuffer+1
           avgValueWithinOceanRegion(iDataField,iRegion)=workBufferSumRe
           minValueWithinOceanRegion(iDataField,iRegion)=workBufferMinRe
           maxValueWithinOceanRegion(iDataField,iRegion)=workBufferMaxRe
        enddo
      enddo

      ! normalize averages
      do iRegion=1,nOceanRegions
         ! normalize all field by total area
         do iDataField=3,nDefinedDataFields
            avgValueWithinOceanRegion(iDataField,iRegion) = avgValueWith
                                                          / max(avgValue
         enddo
         ! normalize total area by number of cells in region
         avgValueWithinOceanRegion(2,iRegion) = avgValueWithinOceanRegio
                                              / max(avgValueWithinOceanR
      enddo

      ! deallocate buffers
      deallocate(workBufferSum)
      deallocate(workBufferMin)
      deallocate(workBufferMax)
      deallocate(workBufferSumReduced)
      deallocate(workBufferMinReduced)
      deallocate(workBufferMaxReduced)

   contains

   subroutine compute_mask(nCells, nCellsSolve, iRegion, lonCell, latCel
   ! this subroutines produces a 0/1 mask that is multiplied with workAr
   ! allow for min/max/avg to represent specific regions of the ocean do
   !
   ! NOTE: computes_mask is temporary. workMask should be intent(in) to 
   !
   integer, intent(in) :: nCells, nCellsSolve, iRegion
   real(kind=RKIND), dimension(:), intent(in) :: lonCell, latCell
   real(kind=RKIND), dimension(:), intent(out) :: workMask
   integer :: iCell
   real(kind=RKIND) :: dtr

   dtr = pi / 180.0_RKIND
   workMask(:) = 0.0_RKIND
   do iCell=1,nCellsSolve
      workMask(iCell) = 1.0_RKIND
   enddo

   if (iRegion.eq.1) then
      ! Arctic
      do iCell=1,nCellsSolve
        if(latCell(iCell).lt. 60.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
      enddo
   elseif (iRegion.eq.2) then
      ! Equatorial
      do iCell=1,nCellsSolve
        if(latCell(iCell).gt. 15.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
        if(latCell(iCell).lt.-15.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
      enddo
   elseif (iRegion.eq.3) then
      ! Southern Ocean
      do iCell=1,nCellsSolve
        if(latCell(iCell).gt.-50.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
      enddo
   elseif (iRegion.eq.4) then
      ! Nino 3
      do iCell=1,nCellsSolve
        if(latCell(iCell).gt.  5.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
        if(latCell(iCell).lt. -5.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
        if(lonCell(iCell).lt.210.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
        if(lonCell(iCell).gt.270.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
      enddo
   elseif (iRegion.eq.5) then
      ! Nino 4
      do iCell=1,nCellsSolve
        if(latCell(iCell).gt.  5.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
        if(latCell(iCell).lt. -5.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
        if(lonCell(iCell).lt.160.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
        if(lonCell(iCell).gt.210.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
      enddo
   elseif (iRegion.eq.6) then
      ! Nino 3.4
      do iCell=1,nCellsSolve
        if(latCell(iCell).gt.  5.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
        if(latCell(iCell).lt. -5.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
        if(lonCell(iCell).lt.190.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
        if(lonCell(iCell).gt.240.0_RKIND*dtr) workMask(iCell) = 0.0_RKIN
      enddo
   else
      ! global (do nothing!)
   endif

   end subroutine compute_mask!}}}


   subroutine compute_statistics(nDefinedDataFields, nCellsSolve, workAr
   ! this subroutines does the actual summing, min, max, masking ect
   ! this hides the messy code from the high-level subroutine

   integer, intent(in) :: nDefinedDataFields, nCellsSolve
   real(kind=RKIND), dimension(:,:), intent(in) :: workArray
   real(kind=RKIND), dimension(:), intent(in) :: workMask
   real(kind=RKIND), dimension(:), intent(out) :: workMin, workMax, work
   integer :: iCell, iData

   workSum = 0.0_RKIND
   do iCell=1,nCellsSolve
    workSum(1) = workSum(1) + workMask(iCell)
    workSum(2) = workSum(2) + workArray(2,iCell)*workMask(iCell)
    do iData=3,nDefinedDataFields
      workSum(iData) = workSum(iData) + workArray(2,iCell)*workArray(iDa
    enddo
   enddo

   do iData=1,nDefinedDataFields
      workMin(iData) = minval(workArray(iData,1:nCellsSolve),workMask(1:
      workMax(iData) = maxval(workArray(iData,1:nCellsSolve),workMask(1:
   enddo

   end subroutine compute_statistics!}}}

   end subroutine ocn_compute_surface_area_weighted_averages!}}}

!***********************************************************************
!
!  routine ocn_restart_surface_area_weighted_averages
!
!> \brief   Save restart for MPAS-Ocean analysis member
!> \author  Todd Ringler
!> \date    April 24, 2015
!> \details
!>  This routine conducts computation required to save a restart state
!>  for the MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_restart_surface_area_weighted_averages(domain, err)!{{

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

   end subroutine ocn_restart_surface_area_weighted_averages!}}}

!***********************************************************************
!
!  routine ocn_finalize_surface_area_weighted_averages
!
!> \brief   Finalize MPAS-Ocean analysis member
!> \author  Todd Ringler
!> \date    April 24, 2015
!> \details
!>  This routine conducts all finalizations required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_finalize_surface_area_weighted_averages(domain, err)!{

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

   end subroutine ocn_finalize_surface_area_weighted_averages!}}}

end module ocn_surface_area_weighted_averages

! vim: foldmethod=marker
