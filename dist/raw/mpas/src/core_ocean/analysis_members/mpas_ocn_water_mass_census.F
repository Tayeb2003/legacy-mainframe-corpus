! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_water_mass_census
!
!> \brief MPAS ocean analysis member: water mass census
!> \author Todd Ringler, Anne Berres
!> \date   Mar 2, 2017
!> \details
!>  MPAS ocean analysis member: water_mass_census
!>  This analysis member sorts the ocean water volume based on it
!>  temperature and salinity.
!
!-----------------------------------------------------------------------

module ocn_water_mass_census

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timekeeping
   use mpas_stream_manager

   use ocn_constants
   use ocn_diagnostics_routines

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

   public :: ocn_init_water_mass_census, &
             ocn_compute_water_mass_census, &
             ocn_restart_water_mass_census, &
             ocn_finalize_water_mass_census

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_water_mass_census
!
!> \brief   Initialize MPAS-Ocean analysis member
!> \author  Todd Ringler
!> \date    May 10, 2015
!> \details
!>  This routine conducts all initializations required for the
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_init_water_mass_census(domain, err)!{{{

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

   end subroutine ocn_init_water_mass_census!}}}

!***********************************************************************
!
!  routine ocn_compute_water_mass_census
!
!> \brief   Compute MPAS-Ocean analysis member
!> \author  Todd Ringler, Anne Berres
!> \date    Mar 2, 2017
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_compute_water_mass_census(domain, timeLevel, err)!{{{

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
      type (mpas_pool_type), pointer :: waterMassCensusAMPool
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: diagnosticsPool
      type (mpas_pool_type), pointer :: tracersPool
      type (mpas_pool_type), pointer :: regionPool

      real (kind=RKIND), dimension(:,:,:), pointer :: waterMassFractiona
      real (kind=RKIND), dimension(:,:,:), pointer :: potentialDensityOf
      real (kind=RKIND), dimension(:,:,:), pointer :: zPositionOfTSDiagr
      real (kind=RKIND), dimension(:,:),   pointer :: waterMassCensusTem
      real (kind=RKIND), dimension(:,:),   pointer :: waterMassCensusSal

      ! region mask version of variables
      real (kind=RKIND), dimension(:,:,:), pointer :: waterMassFractiona
      real (kind=RKIND), dimension(:,:,:), pointer :: potentialDensityOf
      real (kind=RKIND), dimension(:,:,:), pointer :: zPositionOfTSDiagr
      real (kind=RKIND), dimension(:,:),   pointer :: waterMassCensusTem
      real (kind=RKIND), dimension(:,:),   pointer :: waterMassCensusSal

      ! pointers to data in pools required for T/S water mass census
      real (kind=RKIND), dimension(:,:),   pointer :: layerThickness
      real (kind=RKIND), dimension(:,:),   pointer :: potentialDensity
      real (kind=RKIND), dimension(:,:),   pointer :: zMid
      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers

      ! pointers to data in mesh pool
      ! (note: nOceanRegionsTmpCensus, lonCell, latCell to be removed wh
      integer, pointer :: nCells, nCellsSolve, nOceanRegionsTmpCensus
      integer, pointer :: index_temperature, index_salinity
      integer, pointer :: nTemperatureBins, nSalinityBins
      integer, pointer :: nTemperatureBinsP1, nSalinityBinsP1
      integer, dimension(:), pointer :: maxLevelCell
      real (kind=RKIND), dimension(:), pointer ::  areaCell, lonCell, la
      logical, pointer :: predefRegions

      ! local variables
      integer :: iCell, iRegion, iLevel, iTracer, iTemperatureBin, iSali
      real (kind=RKIND), pointer :: minTemperature, maxTemperature
      real (kind=RKIND), pointer :: minSalinity, maxSalinity
      real (kind=RKIND) :: deltaTemperature, deltaSalinity, temperature,

      ! buffers data for message passaging
      integer :: kBuffer, kBufferLength
      real (kind=RKIND), dimension(:), allocatable :: workBufferSum, wor
      ! (note: regionMask will (soon) be intent(in) and workMask can the
      real (kind=RKIND), dimension(:), allocatable :: workMask
      real (kind=RKIND), dimension(:,:), allocatable :: regionMask

      !!! region file variables
      integer :: curRegion, regionGroupOffset, regionGroupNumber, region
!      character (len=STRKIND) :: currentName
      character (len=STRKIND), dimension(:), pointer :: regionNames, reg
      integer, dimension(:, :), pointer :: regionCellMasks, regionVertex
      integer, dimension(:), pointer ::  nRegionsInGroup
      integer, pointer :: nRegions, nRegionGroups, maxRegionsInGroup
      character (len=STRKIND), pointer :: additionalRegion

      ! buffers data for message passaging
      integer :: kBufferRegion, kBufferLengthRegion
      real (kind=RKIND), dimension(:), allocatable :: workBufferSumRegio
      !!! end region file variables

      !!! general initialization
      ! assume no error
      err = 0

      ! set highest level pointer
      dminfo = domain % dminfo

      ! region config info for WMC
      call mpas_pool_get_config(domain % configs, 'config_AM_waterMassCe
                                predefRegions)
      call mpas_pool_get_config(domain % configs, 'config_AM_waterMassCe
                                additionalRegion)

      call mpas_pool_get_subpool(domain % blocklist % structs, 'waterMas

      ! find the number of regions, number of data fields and number of 
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nTe
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nSa
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nTe
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nSa

      ! get run-time configure variables
      call mpas_pool_get_config(domain % configs, 'config_AM_waterMassCe
      call mpas_pool_get_config(domain % configs, 'config_AM_waterMassCe
      call mpas_pool_get_config(domain % configs, 'config_AM_waterMassCe
      call mpas_pool_get_config(domain % configs, 'config_AM_waterMassCe

      if (predefRegions .eqv. .true.) then
         !!! hard-wired regions init
         call mpas_pool_get_dimension(domain % blocklist % dimensions, '
         ! allocate buffer for message passing
         kBuffer=0
         kBufferLength=3*nOceanRegionsTmpCensus*nTemperatureBins*nSalini
         allocate(workBufferSum(kBufferLength))
         allocate(workBufferSumReduced(kBufferLength))
         workBufferSum=0.0_RKIND
         workBufferSumReduced=0.0_RKIND

         ! all code below will go away when regionMask is intent(in)
         ! allocate region mask and fill array
         call mpas_pool_get_dimension(domain % blocklist % dimensions, '
         allocate(workMask(nCells))
         allocate(regionMask(nOceanRegionsTmpCensus,nCells))
         block => domain % blocklist
         do while (associated(block))
            ! get pointers to pools
            call mpas_pool_get_dimension(block % dimensions, 'nCellsSolv
            call mpas_pool_get_dimension(block % dimensions, 'nCells', n
            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool
            call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelC
            call mpas_pool_get_array(meshPool, 'lonCell', lonCell)
            call mpas_pool_get_array(meshPool, 'latCell', latCell)
            do iRegion=1,nOceanRegionsTmpCensus
              call compute_mask(maxLevelCell, nCells, nCellsSolve, iRegi
              regionMask(iRegion,:) = workMask(:)
            enddo
            block => block % next
         enddo
         ! all code above will go away when regionMask is intent(in)

         ! get pointers to analysis member arrays
         call mpas_pool_get_array(waterMassCensusAMPool, 'waterMassCensu
         call mpas_pool_get_array(waterMassCensusAMPool, 'waterMassCensu
         call mpas_pool_get_array(waterMassCensusAMPool, 'waterMassFract
         call mpas_pool_get_array(waterMassCensusAMPool, 'potentialDensi
         call mpas_pool_get_array(waterMassCensusAMPool, 'zPositionOfTSD
         !!! end hard-wired regions init

         !!! hard-wired regions compute temperature and salinity
         do iRegion=1,nOceanRegionsTmpCensus
           ! compute temperature and salinity domains
           ! (note: the ability to have different t/s domains for differ
           deltaTemperature = (maxTemperature-minTemperature)/nTemperatu
           do iTemperatureBin=1,nTemperatureBinsP1
             waterMassCensusTemperatureValues(iTemperatureBin,iRegion) =
           enddo
           deltaSalinity = (maxSalinity-minSalinity)/nSalinityBins
           do iSalinityBin=1,nSalinityBinsP1
             waterMassCensusSalinityValues(iSalinityBin,iRegion) = minSa
           enddo
         enddo ! iRegion

         ! initialize intent(out) of this analysis member
         waterMassFractionalDistribution(:,:,:)=0.0_RKIND
         potentialDensityOfTSDiagram(:,:,:)=0.0_RKIND
         zPositionOfTSDiagram(:,:,:)=0.0_RKIND
      endif

      if (additionalRegion /= '') then
         !!! region file init
         ! if a region file is given and a region is selected, set up re
         ! region file dimensions
         call mpas_pool_get_dimension(domain % blocklist % dimensions, '
         call mpas_pool_get_dimension(domain % blocklist % dimensions, '
         call mpas_pool_get_dimension(domain % blocklist % dimensions, '

         ! get region file dimensions
         call mpas_pool_get_subpool(domain % blocklist % structs, 'regio
         call mpas_pool_get_array(regionPool, 'regionsInGroup', regionsI
         call mpas_pool_get_array(regionPool, 'nRegionsInGroup', nRegion
         call mpas_pool_get_array(regionPool, 'regionNames', regionNames
         call mpas_pool_get_array(regionPool, 'regionGroupNames', region

         ! region file variables
         call mpas_pool_get_array(waterMassCensusAMPool, 'waterMassFract
                     waterMassFractionalDistributionRegion)
         call mpas_pool_get_array(waterMassCensusAMPool, 'waterMassCensu
                     waterMassCensusTemperatureValuesRegion)
         call mpas_pool_get_array(waterMassCensusAMPool, 'waterMassCensu
                     waterMassCensusSalinityValuesRegion)
         call mpas_pool_get_array(waterMassCensusAMPool, 'potentialDensi
                     potentialDensityOfTSDiagramRegion)
         call mpas_pool_get_array(waterMassCensusAMPool, 'zPositionOfTSD
                     zPositionOfTSDiagramRegion)

         regionGroupOffset = 1
         regionGroupNumber = 0

         ! region preliminaries
         ! figure out the region group number that matches the configure
         do i = 1, nRegionGroups
            if (regionGroupNames(i) .eq. additionalRegion) then
               regionGroupNumber = i
               ! determine offset to compensate for several region group
               ! regions file
               do j = 1, i - 1
                 regionGroupOffset = regionGroupOffset + nRegionsInGroup
               enddo
            endif
         enddo

         regionsInAddGroup = nRegionsInGroup(regionGroupNumber)

         ! allocate buffer for message passing in region file
         kBufferRegion=0
         kBufferLengthRegion = 3*regionsInAddGroup*nTemperatureBins*nSal
         allocate(workBufferSumRegion(kBufferLengthRegion))
         allocate(workBufferSumReducedRegion(kBufferLengthRegion))
         workBufferSumRegion(:) = 0.0_RKIND
         workBufferSumReducedRegion(:) = 0.0_RKIND
         !!! end region init

         !!! region file compute temperature and salinity
         do curRegion = 1, regionsInAddGroup
            deltaTemperature = (maxTemperature-minTemperature)/nTemperat
            do iTemperatureBin=1,nTemperatureBinsP1
               waterMassCensusTemperatureValuesRegion(iTemperatureBin,cu
                        deltaTemperature*(iTemperatureBin-1)
            enddo
            deltaSalinity = (maxSalinity-minSalinity)/nSalinityBins
            do iSalinityBin=1,nSalinityBinsP1
               waterMassCensusSalinityValuesRegion(iSalinityBin,curRegio
            enddo
         enddo

         ! initialize region file versions
         waterMassFractionalDistributionRegion(:,:,:)=0.0_RKIND
         potentialDensityOfTSDiagramRegion(:,:,:)=0.0_RKIND
         zPositionOfTSDiagramRegion(:,:,:)=0.0_RKIND
      endif


      ! loop over blocks
      block => domain % blocklist
      do while (associated(block))
         ! get pointers to pools
         call mpas_pool_get_subpool(block % structs, 'state', statePool)
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'diagnostics', diag
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

         ! get indices for T and S
         call mpas_pool_get_dimension(tracersPool, 'index_temperature', 
         call mpas_pool_get_dimension(tracersPool, 'index_salinity', ind

         ! get pointers to mesh
         call mpas_pool_get_dimension(block % dimensions, 'nCellsSolve',
         call mpas_pool_get_dimension(block % dimensions, 'nCells', nCel
         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell

         ! get pointers to data needed for analysis
         call mpas_pool_get_array(statePool, 'layerThickness', layerThic
         call mpas_pool_get_array(diagnosticsPool, 'potentialDensity', p
         call mpas_pool_get_array(diagnosticsPool, 'zMid', zMid)
         call mpas_pool_get_array(tracersPool, 'activeTracers', activeTr

         if (additionalRegion == '') then
            call mpas_pool_get_dimension(block % dimensions, 'nOceanRegi
         else
            call mpas_pool_get_array(regionPool, 'regionCellMasks', regi
         endif

         ! loop over and bin all data
         if ( associated(activeTracers) ) then
         do iCell=1,nCellsSolve
           do iLevel=1,maxLevelCell(iCell)
               ! make copies of data for convienence
               temperature = activeTracers(index_temperature,iLevel,iCel
               salinity = activeTracers(index_salinity,iLevel,iCell)
               density = potentialDensity(iLevel,iCell)
               zPosition = zMid(iLevel,iCell)
               volume = layerThickness(iLevel,iCell) * areaCell(iCell)

               ! find temperature bin, cycle if bin is out of range
               iTemperatureBin = int((temperature-minTemperature)/deltaT
               if (iTemperatureBin < 1) cycle
               if (iTemperatureBin > nTemperatureBins) cycle

               ! find salinity bin, cycle if bin is out of range
               iSalinityBin = int((salinity-minSalinity)/deltaSalinity) 
               if (iSalinityBin < 1) cycle
               if (iSalinityBin > nSalinityBins) cycle

               if (predefRegions .eqv. .true.) then
                  !!! hard-wired regions compute
                  do iRegion=1,nOceanRegionsTmpCensus
                    ! add volume into water mass census array for each r
                    waterMassFractionalDistribution(iTemperatureBin,iSal
                              waterMassFractionalDistribution(iTemperatu
                              + volume * regionMask(iRegion,iCell)
                    potentialDensityOfTSDiagram(iTemperatureBin,iSalinit
                              potentialDensityOfTSDiagram(iTemperatureBi
                              + density * volume * regionMask(iRegion,iC
                    zPositionOfTSDiagram(iTemperatureBin,iSalinityBin,iR
                              zPositionOfTSDiagram(iTemperatureBin,iSali
                              + zPosition * volume * regionMask(iRegion,
                  enddo
               endif

               !!! region file compute
               if (additionalRegion /= '') then
                  do i=1,regionsInAddGroup
                     curRegion = regionsInGroup(i, regionGroupNumber)
                     ! add volume into water mass census array for each 
                     waterMassFractionalDistributionRegion(iTemperatureB
                           waterMassFractionalDistributionRegion(iTemper
                           + volume * regionCellMasks(curRegion, iCell)
                     potentialDensityOfTSDiagramRegion(iTemperatureBin,i
                           potentialDensityOfTSDiagramRegion(iTemperatur
                           + density * volume * regionCellMasks(curRegio
                     zPositionOfTSDiagramRegion(iTemperatureBin,iSalinit
                           zPositionOfTSDiagramRegion(iTemperatureBin,iS
                           + zPosition * volume * regionCellMasks(curReg
                  enddo
               endif
             enddo   ! iLevel
           enddo   ! iCell
         endif   ! associated(activeTracers)
         block => block % next
      enddo   ! block loop

      if (predefRegions .eqv. .true.) then
         !!! hard-wired regions efficient computed
         ! store data in buffer in order to allow only one dmpar calls
         kBuffer=0
         do iTemperatureBin=1,nTemperatureBins
            do iSalinityBin=1,nSalinityBins
               do iRegion=1,nOceanRegionsTmpCensus
                   kBuffer = kBuffer+1
                   workBufferSum(kBuffer) = waterMassFractionalDistribut
                   kBuffer = kBuffer+1
                   workBufferSum(kBuffer) = potentialDensityOfTSDiagram(
                   kBuffer = kBuffer+1
                   workBufferSum(kBuffer) = zPositionOfTSDiagram(iTemper
               enddo
            enddo
         enddo

         ! communication
         call mpas_dmpar_sum_real_array(dminfo, kBufferLength, workBuffe

         ! unpack the buffer into intent(out) of this analysis member
         kBuffer=0
         do iTemperatureBin=1,nTemperatureBins
            do iSalinityBin=1,nSalinityBins
               do iRegion=1,nOceanRegionsTmpCensus
                  kBuffer = kBuffer+1
                  waterMassFractionalDistribution(iTemperatureBin,iSalin
                  kBuffer = kBuffer+1
                  potentialDensityOfTSDiagram(iTemperatureBin,iSalinityB
                  kBuffer = kBuffer+1
                  zPositionOfTSDiagram(iTemperatureBin,iSalinityBin,iReg
               enddo
            enddo
         enddo

         ! normalize potentialDensityOfTSDiagram by volume in each T,S b
         do iTemperatureBin=1,nTemperatureBins
            do iSalinityBin=1,nSalinityBins
               do iRegion=1,nOceanRegionsTmpCensus
                 potentialDensityOfTSDiagram(iTemperatureBin,iSalinityBi
                   potentialDensityOfTSDiagram(iTemperatureBin,iSalinity
                   max(waterMassFractionalDistribution(iTemperatureBin,i
                 zPositionOfTSDiagram(iTemperatureBin,iSalinityBin,iRegi
                   zPositionOfTSDiagram(iTemperatureBin,iSalinityBin,iRe
                   max(waterMassFractionalDistribution(iTemperatureBin,i
               enddo
            enddo
         enddo

         ! use workBufferSum as workspace to find total volume for each 
         workBufferSum = 0.0_RKIND
         do iTemperatureBin=1,nTemperatureBins
            do iSalinityBin=1,nSalinityBins
               do iRegion=1,nOceanRegionsTmpCensus
                 workBufferSum(iRegion) = workBufferSum(iRegion) &
                                        + waterMassFractionalDistributio
               enddo
            enddo
         enddo

         ! use this sum to convert waterMassFractionalDistribution from 
         do iRegion=1,nOceanRegionsTmpCensus
            waterMassFractionalDistribution(:,:,iRegion) = waterMassFrac
                  / max(workBufferSum(iRegion), 1.0e-8_RKIND)
         enddo
         !!! end hard-wired version

         ! deallocate buffers
         deallocate(workBufferSum)
         deallocate(workBufferSumReduced)
         deallocate(regionMask)
         deallocate(workMask)
      endif

      !!!region file version efficient computed
      ! store data in buffer in order to allow only one dmpar calls
      if (additionalRegion /= '') then
         kBufferRegion=0
         do iTemperatureBin=1,nTemperatureBins
            do iSalinityBin=1,nSalinityBins
               do curRegion=1,regionsInAddGroup
                   kBufferRegion = kBufferRegion+1
                   workBufferSumRegion(kBufferRegion) = &
                        waterMassFractionalDistributionRegion(iTemperatu
                   kBufferRegion = kBufferRegion+1
                   workBufferSumRegion(kBufferRegion) = potentialDensity
                   kBufferRegion = kBufferRegion+1
                   workBufferSumRegion(kBufferRegion) = zPositionOfTSDia
               enddo
            enddo
         enddo

         ! communication
         call mpas_dmpar_sum_real_array(dminfo, kBufferLengthRegion, wor

         ! unpack the buffer into intent(out) of this analysis member
         kBufferRegion=0
         do iTemperatureBin=1,nTemperatureBins
            do iSalinityBin=1,nSalinityBins
               do curRegion=1,regionsInAddGroup
                  kBufferRegion = kBufferRegion+1
                  waterMassFractionalDistributionRegion(iTemperatureBin,
                        workBufferSumReducedRegion(kBufferRegion)
                  kBufferRegion = kBufferRegion+1
                  potentialDensityOfTSDiagramRegion(iTemperatureBin,iSal
                        workBufferSumReducedRegion(kBufferRegion)
                  kBufferRegion = kBufferRegion+1
                  zPositionOfTSDiagramRegion(iTemperatureBin,iSalinityBi
                        workBufferSumReducedRegion(kBufferRegion)
               enddo
            enddo
         enddo

         ! normalize potentialDensityOfTSDiagram by volume in each T,S b
         do iTemperatureBin=1,nTemperatureBins
            do iSalinityBin=1,nSalinityBins
               do curRegion=1,regionsInAddGroup
                 potentialDensityOfTSDiagramRegion(iTemperatureBin,iSali
                       potentialDensityOfTSDiagramRegion(iTemperatureBin
                       max(waterMassFractionalDistributionRegion(iTemper
                 zPositionOfTSDiagramRegion(iTemperatureBin,iSalinityBin
                       zPositionOfTSDiagramRegion(iTemperatureBin,iSalin
                       max(waterMassFractionalDistributionRegion(iTemper
               enddo
            enddo
         enddo

         ! use workBufferSum as workspace to find total volume for each 
         workBufferSumRegion = 0.0_RKIND
         do iTemperatureBin=1,nTemperatureBins
            do iSalinityBin=1,nSalinityBins
               do curRegion=1,regionsInAddGroup
                 workBufferSumRegion(curRegion) = workBufferSumRegion(cu
                        + waterMassFractionalDistributionRegion(iTempera
               enddo
            enddo
         enddo

         do curRegion=1,regionsInAddGroup
            waterMassFractionalDistributionRegion(:,:,curRegion) = water
                  / max(workBufferSumRegion(curRegion), 1.0e-8_RKIND)
         enddo

         ! deallocate buffers
         deallocate(workBufferSumRegion)
         deallocate(workBufferSumReducedRegion)
      endif

   contains

   subroutine compute_mask(maxLevelCell, nCells, nCellsSolve, iRegion, l
   ! this subroutines produces a 0/1 mask that is multiplied with workAr
   ! allow for min/max/avg to represent specific regions of the ocean do
   !
   ! NOTE: computes_mask is temporary. workMask should be intent(in) to 
   !
   integer, intent(in) :: nCells, nCellsSolve, iRegion
   integer, intent(in), dimension(:) :: maxLevelCell
   real(kind=RKIND), dimension(:), intent(in) :: lonCell, latCell
   real(kind=RKIND), dimension(:), intent(out) :: workMask
   integer :: iCell
   real(kind=RKIND) :: dtr

   dtr = 4.0_RKIND*atan(1.0_RKIND) / 180.0_RKIND
   workMask(:) = 0.0_RKIND
   do iCell=1,nCellsSolve
      workMask(iCell) = 1.0_RKIND
   enddo

   if (iRegion.eq.1) then
      ! Arctic
      do iCell=1,nCellsSolve
        if (latCell(iCell).lt. 60.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
      enddo
!      print *,  ' Arctic ', sum(workMask)
   elseif (iRegion.eq.2) then
      ! Equatorial
      do iCell=1,nCellsSolve
        if (latCell(iCell).gt. 15.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
        if (latCell(iCell).lt.-15.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
      enddo
!      print *,  ' Equatorial ', sum(workMask)
   elseif (iRegion.eq.3) then
      ! Southern Ocean
      do iCell=1,nCellsSolve
        if (latCell(iCell).gt.-50.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
      enddo
!      print *,  ' Southern Ocean ', sum(workMask)
   elseif (iRegion.eq.4) then
      ! Nino 3
      do iCell=1,nCellsSolve
        if (latCell(iCell).gt.  5.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
        if (latCell(iCell).lt. -5.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
        if (lonCell(iCell).lt.210.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
        if (lonCell(iCell).gt.270.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
      enddo
!      print *,  ' Nino 3 ', sum(workMask)
   elseif (iRegion.eq.5) then
      ! Nino 4
      do iCell=1,nCellsSolve
        if (latCell(iCell).gt.  5.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
        if (latCell(iCell).lt. -5.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
        if (lonCell(iCell).lt.160.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
        if (lonCell(iCell).gt.210.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
      enddo
!      print *,  ' Nino 4 ', sum(workMask)
   elseif (iRegion.eq.6) then
      ! Nino 3.4
      do iCell=1,nCellsSolve
        if (latCell(iCell).gt.  5.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
        if (latCell(iCell).lt. -5.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
        if (lonCell(iCell).lt.190.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
        if (lonCell(iCell).gt.240.0_RKIND*dtr) workMask(iCell) = 0.0_RKI
      enddo
!      print *,  ' Nino 3.4 ', sum(workMask)
   else
      ! global (do nothing!)
!      print *,  ' Global ', sum(workMask)
   endif

   end subroutine compute_mask

   end subroutine ocn_compute_water_mass_census!}}}

!***********************************************************************
!
!  routine ocn_restart_water_mass_census
!
!> \brief   Save restart for MPAS-Ocean analysis member
!> \author  Todd Ringler
!> \date    May 10, 2015
!> \details
!>  This routine conducts computation required to save a restart state
!>  for the MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_restart_water_mass_census(domain, err)!{{{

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

   end subroutine ocn_restart_water_mass_census!}}}

!***********************************************************************
!
!  routine ocn_finalize_water_mass_census
!
!> \brief   Finalize MPAS-Ocean analysis member
!> \author  Todd Ringler
!> \date    May 10, 2015
!> \details
!>  This routine conducts all finalizations required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_finalize_water_mass_census(domain, err)!{{{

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

   end subroutine ocn_finalize_water_mass_census!}}}

end module ocn_water_mass_census

! vim: foldmethod=marker
