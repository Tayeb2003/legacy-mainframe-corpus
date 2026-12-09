! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_moc_streamfunction
!
!> \brief MPAS ocean analysis mode member: moc_streamfunction
!> \author  Nils H. Feige, Mark R. Petersen
!> \date    2016-04-08
!> \brief   Computes Meridional Overturning Circulation streamfunction.
!>
!-----------------------------------------------------------------------

module ocn_moc_streamfunction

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

   public :: ocn_init_moc_streamfunction, &
             ocn_compute_moc_streamfunction, &
             ocn_restart_moc_streamfunction, &
             ocn_finalize_moc_streamfunction

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   integer :: nMocStreamfunctionBinsUsed

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_moc_streamfunction
!
!> \brief   Initialize MPAS-Ocean analysis member
!> \author  Nils H. Feige, Mark R. Petersen
!> \date    2016-04-08
!> \details
!>  This routine conducts all initializations required for the
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_init_moc_streamfunction(domain, err)!{{{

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

      type (dm_info) :: dminfo
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: mocStreamfunctionAMPool
      type (mpas_pool_type), pointer :: meshPool

      integer ::  iBin

      real (kind=RKIND) :: binWidth
      ! These are array size 1 because mpas_dmpar_min_real_array calls r
      real (kind=RKIND), dimension(1) :: minBin, maxBin, minBinDomain, m
      ! the variable used to discriminate cells into Bins (either the y-
      real (kind=RKIND), dimension(:), pointer :: binVariable, binBounda

      !determines if the simulation was run on a sphere or on a plane
      logical, pointer :: on_a_sphere

      !!!! REGION STUFF
      !! region moc calculation variables
      integer :: currentRegion, i, iCell

      !! region arrays/variables
      character (len=StrKIND), dimension(:), pointer :: regionGroupNames
      integer, dimension(:, :), pointer :: regionCellMasks, regionsInGro
      integer, dimension(:), pointer ::  nRegionsInGroup
      integer, pointer :: nRegions, nRegionGroups, maxRegionsInGroup, nC
      real (kind=RKIND), dimension(:,:), pointer :: minMaxLatRegion
      real (kind=RKIND), dimension(:)  , pointer :: minLatRegionLocal, m

      !! region preliminary variables
      integer :: regionGroupNumber, regionsInAddGroup

      !!region pool
      type (mpas_pool_type), pointer :: regionPool

      !! region dimensions
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nRe
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nRe
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'max

      !! get region values
      call mpas_pool_get_subpool(domain % blocklist % structs, 'regions'
      call mpas_pool_get_array(regionPool, 'regionsInGroup', regionsInGr
      call mpas_pool_get_array(regionPool, 'nRegionsInGroup', nRegionsIn
      call mpas_pool_get_array(regionPool, 'regionGroupNames', regionGro

      !!! region preliminaries
      regionGroupNumber=0
      do i = 1, nRegionGroups
         if (regionGroupNames(i) .eq. config_AM_mocStreamfunction_region
            regionGroupNumber = i
         end if
      end do
      if (regionGroupNumber.eq.0) then
         call mpas_log_write &
            ('ocn_moc_streamfunction AM: config_AM_mocStreamfunction_reg
         call mpas_log_write &
            ('ocn_moc_streamfunction AM: setting regionGroupNumber=1')
         regionGroupNumber = 1
      end if

      regionsInAddGroup = MIN(nRegionsInGroup(regionGroupNumber), maxReg
      !!!! END REGION STUFF

      allocate(minLatRegionLocal(maxRegionsInGroup))
      allocate(maxLatRegionLocal(maxRegionsInGroup))
      allocate(tminLatRegionLocal(maxRegionsInGroup))
      allocate(tmaxLatRegionLocal(maxRegionsInGroup))

      dminfo = domain % dminfo

      err = 0

      minBin =  1.0e34_RKIND
      maxBin = -1.0e34_RKIND

      call mpas_pool_get_subpool(domain % blocklist % structs, 'mocStrea

      call mpas_pool_get_array(mocStreamfunctionAMPool, 'minMaxLatRegion

      minLatRegionLocal(:) =  4.0_RKIND
      maxLatRegionLocal(:) = -4.0_RKIND

      nMocStreamfunctionBinsUsed = config_AM_mocStreamfunction_num_bins

      call mpas_pool_get_array(mocStreamfunctionAMPool, 'binBoundaryMocS

      ! Find min and max values of binning variable. For the whole domai
      ! in the current region group.
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_dimension(block % dimensions, 'nCellsSolve',

         call mpas_pool_get_array(regionPool, 'regionCellMasks', regionC
         call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)

         ! Bin by latitude on a sphere, by yCell otherwise.
         if (on_a_sphere) then
            call mpas_pool_get_array(meshPool, 'latCell', binVariable)
         else
            call mpas_pool_get_array(meshPool, 'yCell', binVariable)
         end if

         minBin = min(minBin, minval(binVariable) )
         maxBin = max(maxBin, maxval(binVariable) )

         do i = 1, regionsInAddGroup
            currentRegion = regionsInGroup(i, regionGroupNumber)
            do iCell = 1, nCellsSolve
               if (regionCellMasks(currentRegion, iCell) .eq. 1) then
                  minLatRegionLocal(i) = min(minLatRegionLocal(i), binVa
                  maxLatRegionLocal(i) = max(maxLatRegionLocal(i), binVa
               end if
            end do
         end do

         block => block % next
      end do

      call mpas_dmpar_min_real_array(dminfo, 1, minBin, minBinDomain)
      call mpas_dmpar_max_real_array(dminfo, 1, maxBin, maxBinDomain)

      call mpas_dmpar_min_real_array(dminfo, maxRegionsInGroup, minLatRe
      call mpas_dmpar_max_real_array(dminfo, maxRegionsInGroup, maxLatRe
      minMaxLatRegion(1, :) = tminLatRegionLocal(:)
      minMaxLatRegion(2, :) = tmaxLatRegionLocal(:)

      deallocate(minLatRegionLocal)
      deallocate(maxLatRegionLocal)
      deallocate(tminLatRegionLocal)
      deallocate(tmaxLatRegionLocal)

      !print *, 'mins:', minMaxLatRegion(1,:)
      !print *, 'maxs:', minMaxLatRegion(2,:)

      ! Set up bins.
      binBoundaryMocStreamfunction = -1.0e34_RKIND

      ! Change min and max bin bounds to configuration settings, if appl
      if (config_AM_mocStreamfunction_min_bin > -1.0e33_RKIND) then
         minBinDomain(1) = config_AM_mocStreamfunction_min_bin
      else
         ! use measured min value, but decrease slightly to include leas
         minBinDomain(1) = minBinDomain(1) - 1.0e-10_RKIND * abs(minBinD
      end if

      if (config_AM_mocStreamfunction_max_bin > -1.0e33_RKIND) then
         maxBinDomain(1) = config_AM_mocStreamfunction_max_bin
      else
         ! use measured max value, but increase slightly to include max 
         maxBinDomain(1) = maxBinDomain(1) + 1.0e-10_RKIND * abs(maxBinD
      end if

      binBoundaryMocStreamfunction(1) = minBinDomain(1)
      binWidth = (maxBinDomain(1) - minBinDomain(1)) / nMocStreamfunctio

      ! Use the same bin boundaries for the regions and the global MOC.
      do iBin = 2, nMocStreamfunctionBinsUsed + 1
         binBoundaryMocStreamfunction(iBin) = binBoundaryMocStreamfuncti
      end do

   end subroutine ocn_init_moc_streamfunction!}}}

!***********************************************************************
!
!  routine ocn_compute_moc_streamfunction
!
!> \brief   Compute MPAS-Ocean analysis member
!> \author  Nils H. Feige, Mark R. Petersen
!> \date    2016-04-08
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_compute_moc_streamfunction(domain, timeLevel, err)!{{{
      implicit none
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

      type (mpas_pool_type), pointer :: mocStreamfunctionAMPool
      type (dm_info) :: dminfo
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: regionPool
      type (mpas_pool_type), pointer :: transectPool

      integer, pointer :: nVertLevels, nCellsSolve
      integer :: iCell, iBin, genericCounter, k
      real (kind=RKIND) :: binWidth
      real (kind=RKIND), dimension(:,:), pointer :: mocStreamValLatAndDe
      real (kind=RKIND), dimension(:), pointer :: latCell
      real (kind=RKIND), dimension(:), pointer ::  areaCell, binBoundary
      real (kind=RKIND), dimension(:,:), pointer :: mocStreamvalLatAndDe
      real (kind=RKIND), dimension(:,:), pointer :: mocStreamvalLatAndDe
      real (kind=RKIND), dimension(:,:), pointer :: sumVertBinVelocity

      !!!! TRANSECT VARIABLES !!!!
      integer, pointer :: nEdgesSolve, num_tracers
      integer :: iEdge, iTransect, c1, c2, currentTransect
      integer, dimension(:), pointer :: maxLevelCell, maxLevelEdgeTop
      integer, dimension(:,:), pointer :: transectEdgeMasks, transectEdg
            transectsInGroup

      real (kind=RKIND) :: m3ps_to_Sv
      real (kind=RKIND), dimension(:), pointer ::  dvEdge, refLayerThick
      real (kind=RKIND), dimension(:,:), pointer :: layerThickness, norm
      real (kind=RKIND), dimension(:,:), allocatable ::  sumTransport, t
      character (len=STRKIND), dimension(:), pointer :: transectNames, t
      integer, dimension(:), pointer ::  nTransectsInGroup
      integer, pointer :: nTransects, nTransectGroups, maxTransectsInGro
      integer :: transectGroupNumber, transectsInAddGroup
      !!!! END TRANSECT VARIABLES !!!!

      !!!! REGION VARIABLES
      real (kind=RKIND) :: maskFactor
      integer :: currentRegion, i
      real (kind=RKIND), dimension(:,:,:), pointer :: mocStreamValLatAnd
                         mocStreamvalLatAndDepthRegion, mocStreamValLatA
                         sumVertBinVelocityRegion, mocStreamvalLatAndDep
                         mocStreamvalLatAndDepthRegionMLE
      integer, dimension(:, :), pointer :: regionCellMasks, regionVertex
      character (len=STRKIND), dimension(:), pointer :: regionNames, reg
      integer, dimension(:), pointer ::  nRegionsInGroup
      integer, pointer :: nRegions, nRegionGroups, maxRegionsInGroup
      integer :: regionGroupNumber, regionsInAddGroup

      !!!! END REGION VARIABLES

      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nVe

      !!!! REGION INITIALIZATION
      !! region dimensions
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nRe
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nRe
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'max

      !! get region values
      call mpas_pool_get_subpool(domain % blocklist % structs, 'regions'
      call mpas_pool_get_array(regionPool, 'regionsInGroup', regionsInGr
      call mpas_pool_get_array(regionPool, 'nRegionsInGroup', nRegionsIn
      call mpas_pool_get_array(regionPool, 'regionNames', regionNames)
      call mpas_pool_get_array(regionPool, 'regionGroupNames', regionGro

      regionGroupNumber=0
      do i = 1, nRegionGroups
         if (regionGroupNames(i) .eq. config_AM_mocStreamfunction_region
            regionGroupNumber = i
         end if
      end do
      if (regionGroupNumber.eq.0) then
         call mpas_log_write &
            ('ocn_moc_streamfunction AM: config_AM_mocStreamfunction_reg
         call mpas_log_write &
            ('ocn_moc_streamfunction AM: setting regionGroupNumber=1')
         regionGroupNumber = 1
      end if

      regionsInAddGroup = MIN(nRegionsInGroup(regionGroupNumber), maxReg

      !! allocate regional moc calculation arrays
      allocate(mocStreamValLatAndDepthRegionLocal(nMocStreamfunctionBins
      allocate(sumVertBinVelocityRegion(nMocStreamfunctionBinsUsed + 1, 
      allocate(mocStreamValLatAndDepthRegionTotal(nMocStreamfunctionBins

      mocStreamValLatAndDepthRegionLocal = 0.0_RKIND
      mocStreamValLatAndDepthRegionTotal = 0.0_RKIND
      sumVertBinVelocityRegion = 0.0_RKIND
      !!!! END REGION INITIALIZATION

      !!!! TRANSECT INITIALIZATION
      !! transect dimensions
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nTr
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nTr
      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'max

      !! get transect values
      call mpas_pool_get_subpool(domain % blocklist % structs, 'transect
      call mpas_pool_get_array(transectPool, 'transectsInGroup', transec
      call mpas_pool_get_array(transectPool, 'nTransectsInGroup', nTrans
      call mpas_pool_get_array(transectPool, 'transectNames', transectNa
      call mpas_pool_get_array(transectPool, 'transectGroupNames', trans

      transectGroupNumber=0
      do i = 1, nTransectGroups
         if (transectGroupNames(i) .eq. config_AM_mocStreamfunction_tran
            transectGroupNumber = i
         end if
      end do
      if (transectGroupNumber.eq.0) then
         call mpas_log_write &
            ('ocn_moc_streamfunction AM: config_AM_mocStreamfunction_tra
         call mpas_log_write &
            ('ocn_moc_streamfunction AM: setting transectGroupNumber=1')
         transectGroupNumber = 1
      end if

      transectsInAddGroup = nTransectsInGroup(transectGroupNumber)

      allocate(sumTransport(nVertLevels,maxTransectsInGroup))
      allocate(totalSumTransport(nVertLevels,maxTransectsInGroup))

      m3ps_to_Sv = 1e-6
      !!!! END TRANSECT INITIALIZATION

      if (transectsInAddGroup .ne. regionsInAddGroup) then
         ! This writes output every step, and is too verbose.
         !call mpas_log_write ('ocn_moc_streamfunction AM: transectsInGr
         !   // 'match regionsInGroup count: $i, $i', intArgs = (/ trans
         i = min(transectsInAddGroup, regionsInAddGroup)
         transectsInAddGroup = i
         regionsInAddGroup = i
         !call mpas_log_write ('Setting both to min: $i, $i', intArgs = 
      end if

      err = 0

      dminfo = domain % dminfo

      allocate(mocStreamValLatAndDepthLocal(nMocStreamfunctionBinsUsed +
      allocate(sumVertBinVelocity(nMocStreamfunctionBinsUsed + 1, nVertL
      allocate(mocStreamValLatAndDepthTotal(nMocStreamfunctionBinsUsed +

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'mocStreamfunctionA

         call mpas_pool_get_array(mocStreamfunctionAMPool, 'binBoundaryM

         binWidth = (binBoundaryMocStreamfunction(nMocStreamfunctionBins
         / nMocStreamfunctionBinsUsed

         call mpas_pool_get_dimension(block % dimensions, 'nCellsSolve',

         call mpas_pool_get_array(meshPool, 'latCell', latCell)
         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)

         call mpas_pool_get_array(regionPool, 'regionCellMasks', regionC

         !!!! TRANSECT DOMAINSPLIT VARIABLES
         call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
         call mpas_pool_get_dimension(block % dimensions, 'nEdgesSolve',
         call mpas_pool_get_array(transectPool,'transectEdgeMaskSigns',t
         call mpas_pool_get_array(transectPool,'transectEdgeMasks',trans
         call mpas_pool_get_subpool(block % structs, 'state', statePool)
         call mpas_pool_get_array(statePool, 'normalVelocity', normalVel
         call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
         call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelE
         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell
         call mpas_pool_get_array(statePool, 'layerThickness', layerThic


         !!!! TRANSECT CALCULATION
         sumTransport = 0.0_RKIND
         mocStreamValLatAndDepthLocal = 0.0_RKIND
         mocStreamValLatAndDepthTotal = 0.0_RKIND
         sumVertBinVelocity = 0.0_RKIND
         mocStreamValLatAndDepthRegionLocal = 0.0_RKIND
         mocStreamValLatAndDepthRegionTotal = 0.0_RKIND
         sumVertBinVelocityRegion = 0.0_RKIND

         do iTransect = 1,transectsInAddGroup
            currentTransect = transectsInGroup(iTransect, transectGroupN
            do iEdge = 1,nEdgesSolve
               c1 = cellsOnEdge(1,iEdge)
               c2 = cellsOnEdge(2,iEdge)
               do k = 1, maxLevelEdgeTop(iEdge)
                  sumTransport(k,iTransect) = sumTransport(k,iTransect) 
                     transectEdgeMaskSigns(currentTransect,iEdge) &
                     * transectEdgeMasks(currentTransect, iEdge) &
                     * normalVelocity(k,iEdge)*dvEdge(iEdge) &
                     * 0.5_RKIND*(layerThickness(k,c1) + layerThickness(
               end do
            end do
            !Integrate transport from bottom to top, which switches the 
            !there is also an implicit moc(nVertLevels+1,iTransect) = 0
            k = nVertLevels
            mocStreamValLatAndDepthRegionLocal(1, k, iTransect) = &
               - sumTransport(k, iTransect)
            do k = nVertLevels-1, 1, -1
               mocStreamValLatAndDepthRegionLocal(1, k, iTransect) = &
                  mocStreamValLatAndDepthRegionLocal(1, k + 1, iTransect
                  - sumTransport(k, iTransect)
            end do
         end do

         !!!! END TRANSECT CALCULATION

         do iCell = 1,nCellsSolve
            iBin = MAX(int((latCell(iCell) - binBoundaryMocStreamfunctio
            do k = 1,maxLevelCell(iCell)
               do i = 1, regionsInAddGroup
                  currentRegion = regionsInGroup(i, regionGroupNumber)
                  sumVertBinVelocityRegion(iBin, k, i) = sumVertBinVeloc
                        areaCell(iCell) * regionCellMasks(currentRegion,
               end do
               sumVertBinVelocity(iBin, k) = sumVertBinVelocity(iBin, k)
            end do
         end do

         do i = 1, regionsInAddGroup
            do k = 1,nVertLevels
               do iBin = 2, nMocStreamfunctionBinsUsed + 1
                  mocStreamValLatAndDepthLocal(iBin, k) = mocStreamValLa
                     + sumVertBinVelocity(iBin, k)
                  mocStreamValLatAndDepthRegionLocal(iBin, k, i) = mocSt
                     + sumVertBinVelocityRegion(iBin, k, i)
               end do
            end do
         end do

         block => block % next
     end do

     call mpas_dmpar_sum_real_array(dminfo, nVertLevels * (nMocStreamfun
         mocStreamvalLatAndDepthTotal)

     call mpas_dmpar_sum_real_array(dminfo, nVertLevels * (nMocStreamfun
         mocStreamValLatAndDepthRegionLocal, mocStreamvalLatAndDepthRegi

     call mpas_pool_get_subpool(domain % blocklist % structs, 'mocStream
     call mpas_pool_get_array(mocStreamfunctionAMPool, 'mocStreamvalLatA
     mocStreamvalLatAndDepth = mocStreamvalLatAndDepthTotal * m3ps_to_Sv

     call mpas_pool_get_array(mocStreamfunctionAMPool, 'mocStreamvalLatA
     mocStreamvalLatAndDepthRegion = mocStreamvalLatAndDepthRegionTotal 

     if(config_use_GM) THEN !compute GM bolus contribution to the stream
       block => domain % blocklist
       do while (associated(block))
           call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
           call mpas_pool_get_subpool(block % structs, 'mocStreamfunctio

           call mpas_pool_get_array(mocStreamfunctionAMPool, 'binBoundar

           binWidth = (binBoundaryMocStreamfunction(nMocStreamfunctionBi
           / nMocStreamfunctionBinsUsed

           call mpas_pool_get_dimension(block % dimensions, 'nCellsSolve

           call mpas_pool_get_array(meshPool, 'latCell', latCell)
           call mpas_pool_get_array(meshPool, 'areaCell', areaCell)

           call mpas_pool_get_array(regionPool, 'regionCellMasks', regio

           !!!! TRANSECT DOMAINSPLIT VARIABLES
           call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
           call mpas_pool_get_dimension(block % dimensions, 'nEdgesSolve
           call mpas_pool_get_array(transectPool,'transectEdgeMaskSigns'
           call mpas_pool_get_array(transectPool,'transectEdgeMasks',tra
           call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge
           call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLeve
           call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCe
           call mpas_pool_get_array(statePool, 'layerThickness', layerTh

           !!!! TRANSECT CALCULATION
           sumTransport = 0.0_RKIND
           mocStreamValLatAndDepthLocal = 0.0_RKIND
           mocStreamValLatAndDepthTotal = 0.0_RKIND
           sumVertBinVelocity = 0.0_RKIND
           mocStreamValLatAndDepthRegionLocal = 0.0_RKIND
           mocStreamValLatAndDepthRegionTotal = 0.0_RKIND
           sumVertBinVelocityRegion = 0.0_RKIND

           do iTransect = 1,transectsInAddGroup
              currentTransect = transectsInGroup(iTransect, transectGrou
              do iEdge = 1,nEdgesSolve
                 c1 = cellsOnEdge(1,iEdge)
                 c2 = cellsOnEdge(2,iEdge)
                 do k = 1, maxLevelEdgeTop(iEdge)
                    sumTransport(k,iTransect) = sumTransport(k,iTransect
                       transectEdgeMaskSigns(currentTransect,iEdge) &
                       * transectEdgeMasks(currentTransect, iEdge) &
                       * normalGMBolusVelocity(k,iEdge)*dvEdge(iEdge) &
                       * 0.5_RKIND*(layerThickness(k,c1) + layerThicknes
                 end do
              end do
              !Integrate transport from bottom to top, which switches th
              !there is also an implicit moc(nVertLevels+1,iTransect) = 
              k = nVertLevels
              mocStreamValLatAndDepthRegionLocal(1, k, iTransect) = &
                 - sumTransport(k, iTransect)
              do k = nVertLevels - 1, 1, -1
                 mocStreamValLatAndDepthRegionLocal(1, k, iTransect) = &
                    mocStreamValLatAndDepthRegionLocal(1, k + 1, iTranse
                    - sumTransport(k, iTransect)
              end do
           end do

           !!!! END TRANSECT CALCULATION

           do iCell = 1,nCellsSolve
              iBin = MAX(int((latCell(iCell) - binBoundaryMocStreamfunct
              do k = 1,maxLevelCell(iCell)
                 do i = 1, regionsInAddGroup
                    currentRegion = regionsInGroup(i, regionGroupNumber)
                    sumVertBinVelocityRegion(iBin, k, i) = sumVertBinVel
                          (vertGMBolusVelocityTop(k, iCell) * &
                          areaCell(iCell) * regionCellMasks(currentRegio
                 end do
                 sumVertBinVelocity(iBin, k) = sumVertBinVelocity(iBin, 
                          (vertGMBolusVelocityTop(k, iCell) * areaCell(i
              end do
           end do

           do i = 1, regionsInAddGroup
              do k = 1,nVertLevels
                 do iBin = 2, nMocStreamfunctionBinsUsed + 1
                    mocStreamValLatAndDepthLocal(iBin, k) = mocStreamVal
                       + sumVertBinVelocity(iBin, k)
                    mocStreamValLatAndDepthRegionLocal(iBin, k, i) = moc
                       + sumVertBinVelocityRegion(iBin, k, i)
                 end do
              end do
           end do

           block => block % next
       end do

       call mpas_dmpar_sum_real_array(dminfo, nVertLevels * (nMocStreamf
           mocStreamvalLatAndDepthTotal)

       call mpas_dmpar_sum_real_array(dminfo, nVertLevels * (nMocStreamf
           mocStreamValLatAndDepthRegionLocal, mocStreamvalLatAndDepthRe

       call mpas_pool_get_subpool(domain % blocklist % structs, 'mocStre
       call mpas_pool_get_array(mocStreamfunctionAMPool, 'mocStreamvalLa
       mocStreamvalLatAndDepthGM = mocStreamvalLatAndDepthTotal * m3ps_t

       call mpas_pool_get_array(mocStreamfunctionAMPool, 'mocStreamvalLa
       mocStreamvalLatAndDepthRegionGM = mocStreamvalLatAndDepthRegionTo

       !Add GM bolus contribution to resolved streamfunction to create t
       mocStreamvalLatAndDepthRegion = mocStreamvalLatAndDepthRegion + m
       mocStreamvalLatAndDepth = mocStreamvalLatAndDepth + mocStreamvalL

     endif !config_use_GM

     if(config_submesoscale_enable) THEN !compute submesoscale eddy bolu
       block => domain % blocklist
       do while (associated(block))
           call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
           call mpas_pool_get_subpool(block % structs, 'mocStreamfunctio

           call mpas_pool_get_array(mocStreamfunctionAMPool, 'binBoundar

           binWidth = (binBoundaryMocStreamfunction(nMocStreamfunctionBi
           / nMocStreamfunctionBinsUsed

           call mpas_pool_get_dimension(block % dimensions, 'nCellsSolve

           call mpas_pool_get_array(meshPool, 'latCell', latCell)
           call mpas_pool_get_array(meshPool, 'areaCell', areaCell)

           call mpas_pool_get_array(regionPool, 'regionCellMasks', regio

           !!!! TRANSECT DOMAINSPLIT VARIABLES
           call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
           call mpas_pool_get_dimension(block % dimensions, 'nEdgesSolve
           call mpas_pool_get_array(transectPool,'transectEdgeMaskSigns'
           call mpas_pool_get_array(transectPool,'transectEdgeMasks',tra
           call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge
           call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLeve
           call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCe
           call mpas_pool_get_array(statePool, 'layerThickness', layerTh

           !!!! TRANSECT CALCULATION
           sumTransport = 0.0_RKIND
           mocStreamValLatAndDepthLocal = 0.0_RKIND
           mocStreamValLatAndDepthTotal = 0.0_RKIND
           sumVertBinVelocity = 0.0_RKIND
           mocStreamValLatAndDepthRegionLocal = 0.0_RKIND
           mocStreamValLatAndDepthRegionTotal = 0.0_RKIND
           sumVertBinVelocityRegion = 0.0_RKIND

           do iTransect = 1,transectsInAddGroup
              currentTransect = transectsInGroup(iTransect, transectGrou
              do iEdge = 1,nEdgesSolve
                 c1 = cellsOnEdge(1,iEdge)
                 c2 = cellsOnEdge(2,iEdge)
                 do k = 1, maxLevelEdgeTop(iEdge)
                    sumTransport(k,iTransect) = sumTransport(k,iTransect
                       transectEdgeMaskSigns(currentTransect,iEdge) &
                       * transectEdgeMasks(currentTransect, iEdge) &
                       * normalMLEvelocity(k,iEdge)*dvEdge(iEdge) &
                       * 0.5_RKIND*(layerThickness(k,c1) + layerThicknes
                 end do
              end do
              !Integrate transport from bottom to top, which switches th
              !there is also an implicit moc(nVertLevels+1,iTransect) = 
              k = nVertLevels
              mocStreamValLatAndDepthRegionLocal(1, k, iTransect) = &
                 - sumTransport(k, iTransect)
              do k = nVertLevels - 1, 1, -1
                 mocStreamValLatAndDepthRegionLocal(1, k, iTransect) = &
                    mocStreamValLatAndDepthRegionLocal(1, k + 1, iTranse
                    - sumTransport(k, iTransect)
              end do
           end do

           !!!! END TRANSECT CALCULATION

           do iCell = 1,nCellsSolve
              iBin = MAX(int((latCell(iCell) - binBoundaryMocStreamfunct
              do k = 1,maxLevelCell(iCell)
                 do i = 1, regionsInAddGroup
                    currentRegion = regionsInGroup(i, regionGroupNumber)
                    sumVertBinVelocityRegion(iBin, k, i) = sumVertBinVel
                          (vertMLEBolusVelocityTop(k,iCell) * &
                          areaCell(iCell) * regionCellMasks(currentRegio
                 end do
                 sumVertBinVelocity(iBin, k) = sumVertBinVelocity(iBin, 
                          (vertMLEBolusVelocityTop(k,iCell) * areaCell(i
              end do
           end do

           do i = 1, regionsInAddGroup
              do k = 1,nVertLevels
                 do iBin = 2, nMocStreamfunctionBinsUsed + 1
                    mocStreamValLatAndDepthLocal(iBin, k) = mocStreamVal
                       + sumVertBinVelocity(iBin, k)
                    mocStreamValLatAndDepthRegionLocal(iBin, k, i) = moc
                       + sumVertBinVelocityRegion(iBin, k, i)
                 end do
              end do
           end do

           block => block % next
       end do

       call mpas_dmpar_sum_real_array(dminfo, nVertLevels * (nMocStreamf
           mocStreamvalLatAndDepthTotal)

       call mpas_dmpar_sum_real_array(dminfo, nVertLevels * (nMocStreamf
           mocStreamValLatAndDepthRegionLocal, mocStreamvalLatAndDepthRe

       call mpas_pool_get_subpool(domain % blocklist % structs, 'mocStre
       call mpas_pool_get_array(mocStreamfunctionAMPool, 'mocStreamvalLa
       mocStreamvalLatAndDepthMLE = mocStreamvalLatAndDepthTotal * m3ps_

       call mpas_pool_get_array(mocStreamfunctionAMPool, 'mocStreamvalLa
       mocStreamvalLatAndDepthRegionMLE = mocStreamvalLatAndDepthRegionT

       !Add submesoscale eddy bolus contribution to resolved streamfunct
       mocStreamvalLatAndDepthRegion = mocStreamvalLatAndDepthRegion + m
       mocStreamvalLatAndDepth = mocStreamvalLatAndDepth + mocStreamvalL

     endif !config_submesoscale_enable

     deallocate(mocStreamvalLatAndDepthTotal)
     deallocate(mocStreamvalLatAndDepthLocal)
     deallocate(sumVertBinVelocity)

     deallocate(mocStreamvalLatAndDepthRegionTotal)
     deallocate(mocStreamvalLatAndDepthRegionLocal)
     deallocate(sumVertBinVelocityRegion)

     !!!! TRANSECT CELANUP
     deallocate(sumTransport)
     deallocate(totalSumTransport)

   end subroutine ocn_compute_moc_streamfunction!}}}

!***********************************************************************
!
!  routine ocn_restart_moc_streamfunction
!
!> \brief   Save restart for MPAS-Ocean analysis member
!> \author  Nils H. Feige, Mark R. Petersen
!> \date    2016-04-08
!> \details
!>  This routine conducts computation required to save a restart state
!>  for the MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_restart_moc_streamfunction(domain, err)!{{{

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

   end subroutine ocn_restart_moc_streamfunction!}}}

!***********************************************************************
!
!  routine ocn_finalize_moc_streamfunction
!
!> \brief   Finalize MPAS-Ocean analysis member
!> \author  Nils H. Feige, Mark R. Petersen
!> \date    2016-04-08
!> \details
!>  This routine conducts all finalizations required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_finalize_moc_streamfunction(domain, err)!{{{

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

   end subroutine ocn_finalize_moc_streamfunction!}}}

end module ocn_moc_streamfunction
