! Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  mpas_li_regional_stats
!
!> \brief MPAS land ice analysis mode member: mpas_li_regional_stats
!> \author Stephen Price
!> \date   4-29-2016
!> \details
!>
!>
!-----------------------------------------------------------------------
module li_regional_stats

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timekeeping
   use mpas_stream_manager

   use li_mask
   use li_constants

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

   public :: li_init_regional_stats, &
             li_compute_regional_stats, &
             li_restart_regional_stats, &
             li_finalize_regional_stats

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine li_init_regional_stats
!
!> \brief   Initialize MPAS-Land Ice analysis member
!> \author  S. Price
!> \date    9/9/2015
!> \details
!>  This routine conducts all initializations required for the
!>  MPAS-Land Ice analysis member.
!
!-----------------------------------------------------------------------

   subroutine li_init_regional_stats(domain, memberName, err)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character (len=*), intent(in) :: memberName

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

   end subroutine li_init_regional_stats

!***********************************************************************
!
!  routine li_compute_regional_stats
!
!> \brief   Compute MPAS-Land Ice analysis member
!> \author  S. Price
!> \date   4-29-2016
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Land Ice analysis member.
!
!-----------------------------------------------------------------------

   subroutine li_compute_regional_stats(domain, memberName, timeLevel, e

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      integer, intent(in) :: timeLevel
      character (len=*), intent(in) :: memberName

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
      type (mpas_pool_type), pointer :: regionalStatsAMPool
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: scratchPool
      type (mpas_pool_type), pointer :: diagnosticsPool
      type (mpas_pool_type), pointer :: regionalStatsAM
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: regionsPool
      type (mpas_pool_type), pointer :: velocityPool
      type (mpas_pool_type), pointer :: hydroPool

      ! arrays, vars needed from other pools for calculations here
      real (kind=RKIND), pointer ::  config_ice_density
      real (kind=RKIND), pointer ::  deltat
      real (kind=RKIND), dimension(:), pointer ::  areaCell
      real (kind=RKIND), dimension(:), pointer ::  dvEdge
      real (kind=RKIND), dimension(:), pointer ::  dcEdge
      real (kind=RKIND), dimension(:), pointer ::  thickness
      real (kind=RKIND), dimension(:), pointer ::  bedTopography
      real (kind=RKIND), dimension(:), pointer ::  sfcMassBalApplied
      real (kind=RKIND), dimension(:), pointer ::  groundedSfcMassBalApp
      real (kind=RKIND), dimension(:), pointer ::  basalMassBalApplied
      real (kind=RKIND), dimension(:), pointer ::  groundedBasalMassBalA
      real (kind=RKIND), dimension(:), pointer ::  floatingBasalMassBalA
      real (kind=RKIND), dimension(:), pointer ::  calvingThickness
      real (kind=RKIND), dimension(:), pointer ::  calvingThicknessGroun
      real (kind=RKIND), dimension(:), pointer ::  faceMeltingThickness
      real (kind=RKIND), dimension(:), pointer ::  surfaceSpeed
      real (kind=RKIND), dimension(:), pointer ::  basalSpeed
      real (kind=RKIND), dimension(:), pointer ::  fluxAcrossGroundingLi
      real (kind=RKIND), dimension(:), pointer ::  groundedToFloatingThi
      real (kind=RKIND), dimension(:,:), pointer ::  normalVelocity

      real (kind=RKIND), dimension(:), pointer ::  waterThickness
      real (kind=RKIND), dimension(:), pointer ::  basalMeltInput
      real (kind=RKIND), dimension(:), pointer ::  externalWaterInput
      real (kind=RKIND), dimension(:), pointer ::  channelMelt
      real (kind=RKIND), dimension(:), pointer ::  waterFlux
      real (kind=RKIND), dimension(:), pointer ::  channelDischarge
      real (kind=RKIND), dimension(:), pointer ::  waterPressure

      ! config options needed
      real (kind=RKIND), pointer :: config_sea_level
      real (kind=RKIND), pointer :: rhoi ! config_ice_density
      real (kind=RKIND), pointer :: rhow ! config_ocean_density
      real (kind=RKIND), pointer :: bedBumpMax ! config_SGH_bed_roughnes
      logical, pointer :: config_SGH

      integer, dimension(:,:), pointer :: regionCellMasks
      integer, dimension(:,:), pointer :: regionEdgeMasks
      integer, dimension(:), pointer :: cellMask
      integer, dimension(:), pointer :: edgeMask
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, dimension(:), pointer :: hydroMarineMarginMask
      integer, dimension(:), pointer :: hydroTerrestrialMarginMask
      integer, pointer :: nRegions, nRegionGroups !, maxRegionsInGroup  
      integer, pointer :: nCellsSolve, nEdgesSolve, nVertLevels
      integer :: k, iCell, iEdge
      integer :: upwindCell
      integer :: iRegion, iGroup

      ! scalars to be calculated here from regional sums
      real (kind=RKIND), dimension(:), pointer ::  regionalIceArea, regi
      real (kind=RKIND), dimension(:), pointer ::  regionalVolumeAboveFl
      real (kind=RKIND), dimension(:), pointer ::  regionalGroundedIceAr
      real (kind=RKIND), dimension(:), pointer ::  regionalFloatingIceAr
      real (kind=RKIND), dimension(:), pointer ::  regionalIceThicknessM
      real (kind=RKIND), dimension(:), pointer ::  regionalSumSfcMassBal
      real (kind=RKIND), dimension(:), pointer ::  regionalSumGroundedSf
      real (kind=RKIND), dimension(:), pointer ::  regionalSumGroundedBa
      real (kind=RKIND), dimension(:), pointer ::  regionalSumCalvingFlu
      real (kind=RKIND), dimension(:), pointer ::  regionalSumCalvingFlu
      real (kind=RKIND), dimension(:), pointer ::  regionalSumFaceMeltin
      real (kind=RKIND), dimension(:), pointer ::  regionalSumGroundingL
      real (kind=RKIND), dimension(:), pointer ::  regionalSumGroundingL
      real (kind=RKIND), dimension(:), pointer ::  regionalAvgNetAccumul
      real (kind=RKIND), dimension(:), pointer ::  regionalAvgGroundedBa
      real (kind=RKIND), dimension(:), pointer ::  regionalAvgSubshelfMe
      real (kind=RKIND), dimension(:), pointer ::  regionalSurfaceSpeedM
      real (kind=RKIND), dimension(:), pointer ::  regionalBasalSpeedMax
      real (kind=RKIND), dimension(:), pointer ::  regionalSumSubglacial
      real (kind=RKIND), dimension(:), pointer ::  regionalSumBasalMeltI
      real (kind=RKIND), dimension(:), pointer ::  regionalSumExternalWa
      real (kind=RKIND), dimension(:), pointer ::  regionalSumChannelMel
      real (kind=RKIND), dimension(:), pointer ::  regionalSumSubglacial
      real (kind=RKIND), dimension(:), pointer ::  regionalSumSubglacial
      real (kind=RKIND), dimension(:), pointer ::  regionalSumDistWaterF
      real (kind=RKIND), dimension(:), pointer ::  regionalSumDistWaterF
      real (kind=RKIND), dimension(:), pointer ::  regionalSumChnlWaterF
      real (kind=RKIND), dimension(:), pointer ::  regionalSumChnlWaterF
      real (kind=RKIND), dimension(:), pointer ::  regionalAvgFlotationF

      ! storage for sums over blocks
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionIce
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionVAF
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionGro
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionFlo
      real (kind=RKIND), dimension(:), allocatable ::  blockRegionThickM
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionSfc
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionGro
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionGro
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionCal
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionCal
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionFac
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionGLf
      real (kind=RKIND), dimension(:), allocatable ::  blockRegionGLMigr
      real (kind=RKIND), dimension(:), allocatable ::  blockRegionMaxSur
      real (kind=RKIND), dimension(:), allocatable ::  blockRegionMaxBas
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionSub
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionBas
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionExt
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionCha
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionLak
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionLak
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionGLM
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionTer
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionCha
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionCha
      real (kind=RKIND), dimension(:), allocatable ::  blockSumRegionFlo
      ! local variable needed calculating numerator of regionalAvgFlotat
      real (kind=RKIND), dimension(:), allocatable:: regionalSumFlotatio

      ! local variables
      real (kind=RKIND) :: fluxSign

      ! variables for processing stats
      integer, parameter :: kMaxVariables = 43 ! Increase if number of s
      integer :: nVars
      real (kind=RKIND), dimension(kMaxVariables) :: reductions, sums, m

      err = 0

      dminfo = domain % dminfo

      ! Get needed configs
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_config(liConfigs, 'config_ice_density', rhoi)
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', rhow)
      call mpas_pool_get_config(liConfigs, 'config_SGH_bed_roughness_max
      call mpas_pool_get_config(liConfigs, 'config_SGH', config_SGH)

      ! loop over blocks
      block => domain % blocklist
      do while (associated(block))

         !! get dimensions assocated with region masks
         call mpas_pool_get_dimension(block % dimensions, 'nRegions', nR
         call mpas_pool_get_dimension(block % dimensions, 'nRegionGroups

         ! get structs from pools
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'regions', regionsP
         call mpas_pool_get_subpool(block % structs, 'hydro', hydroPool)
!        call mpas_pool_get_subpool(block % structs, 'regionalStatsAM', 

         ! get values and arrays from standard pools
         call mpas_pool_get_config(liConfigs, 'config_ice_density', conf
         call mpas_pool_get_dimension(block % dimensions, 'nCellsSolve',
         call mpas_pool_get_dimension(block % dimensions, 'nEdgesSolve',
         call mpas_pool_get_dimension(block % dimensions, 'nVertLevels',
         call mpas_pool_get_array(meshPool, 'deltat', deltat)
         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
         call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
         call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)
         call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopo
         call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
         call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
         call mpas_pool_get_array(geometryPool, 'sfcMassBalApplied', sfc
         call mpas_pool_get_array(geometryPool, 'groundedSfcMassBalAppli
         call mpas_pool_get_array(geometryPool, 'basalMassBalApplied', b
         call mpas_pool_get_array(geometryPool, 'groundedBasalMassBalApp
         call mpas_pool_get_array(geometryPool, 'floatingBasalMassBalApp
         call mpas_pool_get_array(geometryPool, 'calvingThickness', calv
         call mpas_pool_get_array(geometryPool, 'calvingThicknessGrounde
         call mpas_pool_get_array(geometryPool, 'faceMeltingThickness', 
         call mpas_pool_get_array(geometryPool, 'groundedToFloatingThick
         call mpas_pool_get_array(velocityPool, 'surfaceSpeed', surfaceS
         call mpas_pool_get_array(velocityPool, 'basalSpeed', basalSpeed
         call mpas_pool_get_array(velocityPool, 'fluxAcrossGroundingLine
         call mpas_pool_get_array(velocityPool, 'normalVelocity', normal
         if (config_SGH) then
            call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
            call mpas_pool_get_array(hydroPool, 'waterThickness', waterT
            call mpas_pool_get_array(hydroPool, 'basalMeltInput', basalM
            call mpas_pool_get_array(hydroPool, 'externalWaterInput', ex
            call mpas_pool_get_array(hydroPool, 'channelMelt', channelMe
            call mpas_pool_get_array(hydroPool, 'hydroMarineMarginMask',
            call mpas_pool_get_array(hydroPool, 'hydroTerrestrialMarginM
            call mpas_pool_get_array(hydroPool, 'waterFlux', waterFlux)
            call mpas_pool_get_array(hydroPool, 'channelDischarge', chan
            call mpas_pool_get_array(hydroPool, 'waterPressure', waterPr
         endif 

         ! get region cell masks from regionMasks.nc input file
         call mpas_pool_get_array(regionsPool, 'regionCellMasks', region
         if (config_SGH) then
             ! regionEdgeMasks is required if calculating regional stats
             ! in the fututre will probably be required for standalone r
             ! but this is used a stopgap to forestall backwards compati
            call mpas_pool_get_array(regionsPool, 'regionEdgeMasks', reg
         endif
         ! allocate & initialize sums over blocks to 0
         allocate(blockSumRegionIceArea(nRegions)); allocate(blockSumReg
         allocate(blockSumRegionVAF(nRegions))
         allocate(blockSumRegionGroundedIceArea(nRegions)); allocate(blo
         allocate(blockSumRegionFloatingIceArea(nRegions)); allocate(blo
         allocate(blockRegionThickMin(nRegions)); allocate(blockRegionTh
         allocate(blockRegionMaxBasalSpeed(nRegions)); allocate(blockReg
         allocate(blockSumRegionSfcMassBal(nRegions)); allocate(blockSum
         allocate(blockSumRegionGroundedBasalMassBal(nRegions)); allocat
         allocate(blockSumRegionGroundedSfcMassBal(nRegions)); allocate(
         allocate(blockSumRegionCalvingFlux(nRegions))
         allocate(blockSumRegionCalvingFluxGrounded(nRegions))
         allocate(blockSumRegionFaceMeltingFlux(nRegions))
         allocate(blockSumRegionGLflux(nRegions))
         allocate(blockRegionGLMigrationFlux(nRegions))
         if (config_SGH) then
            allocate(blockSumRegionSubglacialWaterVolume(nRegions))
            allocate(blockSumRegionBasalMeltInput(nRegions))
            allocate(blockSumRegionExternalWaterInput(nRegions))
            allocate(blockSumRegionChannelMelt(nRegions))
            allocate(blockSumRegionLakeVolume(nRegions))
            allocate(blockSumRegionLakeArea(nRegions))
            allocate(blockSumRegionGLMeltFlux(nRegions))
            allocate(blockSumRegionTerrestrialMeltFlux(nRegions))
            allocate(blockSumRegionChannelGLMeltFlux(nRegions))
            allocate(blockSumRegionChannelTerrestrialMeltFlux(nRegions))
            allocate(blockSumRegionFlotationFraction(nRegions))
            allocate(regionalSumFlotationFraction(nRegions))
         endif 

         blockSumRegionIceArea = 0.0_RKIND; blockSumRegionIceVolume = 0.
         blockSumRegionVAF = 0.0_RKIND
         blockSumRegionGroundedIceArea = 0.0_RKIND; blockSumRegionGround
         blockSumRegionFloatingIceArea = 0.0_RKIND; blockSumRegionFloati
         blockRegionThickMin = 10000.0_RKIND; blockRegionThickMax = 0.0_
         blockRegionMaxBasalSpeed = 0.0_RKIND; blockRegionMaxSurfaceSpee
         blockSumRegionSfcMassBal = 0.0_RKIND; blockSumRegionBasalMassBa
         blockSumRegionGroundedSfcMassBal = 0.0_RKIND; blockSumRegionFlo
         blockSumRegionGroundedBasalMassBal = 0.0_RKIND; blockSumRegionF
         blockSumRegionCalvingFlux = 0.0_RKIND
         blockSumRegionCalvingFluxGrounded = 0.0_RKIND
         blockSumRegionFaceMeltingFlux = 0.0_RKIND
         blockSumRegionGLflux = 0.0_RKIND
         blockRegionGLMigrationFlux = 0.0_RKIND
         
         if (config_SGH) then 
            blockSumRegionSubglacialWaterVolume = 0.0_RKIND
            blockSumRegionBasalMeltInput = 0.0_RKIND
            blockSumRegionExternalWaterInput = 0.0_RKIND
            blockSumRegionChannelMelt = 0.0_RKIND
            blockSumRegionLakeVolume = 0.0_RKIND
            blockSumRegionLakeArea = 0.0_RKIND
            blockSumRegionGLMeltFlux = 0.0_RKIND
            blockSumRegionTerrestrialMeltFlux = 0.0_RKIND
            blockSumRegionChannelGLMeltFlux = 0.0_RKIND
            blockSumRegionChannelTerrestrialMeltFlux = 0.0_RKIND
            blockSumRegionFlotationFraction = 0.0_RKIND
            regionalSumFlotationFraction = 0.0_RKIND
         endif

         do iCell = 1,nCellsSolve      ! loop over cells
 !         do iGroup = 1,nRegionGroups  ! loop over groups
           do iRegion = 1,nRegions     ! loop over regions

            ! regional sums of ice area over cells with ice (m^2)
            blockSumRegionIceArea(iRegion) = blockSumRegionIceArea(iRegi
               * areaCell(iCell) * real(li_mask_is_ice_int(cellMask(iCel

            ! regional sums of ice volume over cells with ice (m^3)
            blockSumRegionIceVolume(iRegion) = blockSumRegionIceVolume(i
               * areaCell(iCell) * thickness(iCell) * real(li_mask_is_ic

            ! regional sums of ice volume above floatation over cells wi
            blockSumRegionVAF(iRegion) = blockSumRegionVAF(iRegion) + re
               * real(regionCellMasks(iRegion,iCell),RKIND) * areaCell(i
               * min(0.0_RKIND, (bedTopography(iCell) - config_sea_level

            ! regional sums of grounded ice area over cells with ice (m^
            blockSumRegionGroundedIceArea(iRegion) = blockSumRegionGroun
               ( real(regionCellMasks(iRegion,iCell),RKIND) * areaCell(i
                * (real(li_mask_is_grounded_ice_int(cellMask(iCell)),RKI
                   real(li_mask_is_grounded_floating_fringe_int(cellMask

            ! regional sums of grounded ice volume over cells with ice (
            blockSumRegionGroundedIceVolume(iRegion) = blockSumRegionGro
              real(regionCellMasks(iRegion,iCell),RKIND) * areaCell(iCel
              (real(li_mask_is_grounded_ice_int(cellMask(iCell)),RKIND) 
              ! For the purposes of grounded ice volume, consider the gr
               real(li_mask_is_grounded_floating_fringe_int(cellMask(iCe

            ! regional sums of floating ice area over cells with ice (m^
            blockSumRegionFloatingIceArea(iRegion) = blockSumRegionFloat
              ( real(regionCellMasks(iRegion,iCell),RKIND) * areaCell(iC
                        * (real(li_mask_is_floating_ice_int(cellMask(iCe
                            real(li_mask_is_grounded_floating_fringe_int

            ! regional sums of floating ice volume over cells with ice (
            blockSumRegionFloatingIceVolume(iRegion) = blockSumRegionFlo
            ( real(regionCellMasks(iRegion,iCell),RKIND) * areaCell(iCel
                     * thickness(iCell) * (real(li_mask_is_floating_ice_
                     real(li_mask_is_grounded_floating_fringe_int(cellMa

            ! regional sum of sfc mass balance (kg yr^{-1})
            blockSumRegionSfcMassBal(iRegion) = blockSumRegionSfcMassBal
                * areaCell(iCell) * sfcMassBalApplied(iCell) * scyr )

            ! regional sum of sfc mass balance on grounded ice (kg yr^{-
            blockSumRegionGroundedSfcMassBal(iRegion) = blockSumRegionGr
                ( real(regionCellMasks(iRegion,iCell),RKIND) &
                * areaCell(iCell) * groundedSfcMassBalApplied(iCell) * s

            ! regional sum of sfc mass balance on floatingice (kg yr^{-1
            blockSumRegionFloatingSfcMassBal(iRegion) = blockSumRegionFl
                ( real(regionCellMasks(iRegion,iCell),RKIND) &
                * areaCell(iCell) * (sfcMassBalApplied(iCell) - grounded

            ! regional sum of basal mass balance (kg yr^{-1})
            blockSumRegionBasalMassBal(iRegion) = blockSumRegionBasalMas
              ( real(regionCellMasks(iRegion,iCell),RKIND) * areaCell(iC

            ! regional sum of floating basal mass balance (kg yr^{-1})
            blockSumRegionFloatingBasalMassBal(iRegion) = blockSumRegion
              ( real(regionCellMasks(iRegion,iCell),RKIND) * areaCell(iC

            ! regional sum of grounded basal mass balance (kg yr^{-1})
            blockSumRegionGroundedBasalMassBal(iRegion) = blockSumRegion
              ( real(regionCellMasks(iRegion,iCell),RKIND) * areaCell(iC

            ! regional sum of mass lass due do calving (kg yr^{-1})
            blockSumRegionCalvingFlux(iRegion) = blockSumRegionCalvingFl
            ( real(regionCellMasks(iRegion,iCell),RKIND) &
              * calvingThickness(iCell) * areaCell(iCell) * config_ice_d

            ! regional sum of mass loss due to calving from grounded ice
            blockSumRegionCalvingFluxGrounded(iRegion) = blockSumRegionC
            ( real(regionCellMasks(iRegion,iCell),RKIND) &
              * calvingThicknessGrounded(iCell) * areaCell(iCell) * conf

            ! regional sum of mass lass due do face-melting (kg yr^{-1})
            blockSumRegionFaceMeltingFlux(iRegion) = blockSumRegionFaceM
            ( real(regionCellMasks(iRegion,iCell),RKIND) &
              * faceMeltingThickness(iCell) * areaCell(iCell) * config_i

            ! max, min thickness values (m)
            if( ( thickness(iCell) * real(regionCellMasks(iRegion,iCell)
               real(li_mask_is_ice_int(cellMask(iCell)),RKIND) ) > block
               blockRegionThickMax(iRegion) = thickness(iCell)
            endif
            if( ( thickness(iCell) * real(regionCellMasks(iRegion,iCell)
               real(li_mask_is_ice_int(cellMask(iCell)),RKIND) ) < block
               ( thickness(iCell) * real(regionCellMasks(iRegion,iCell),
               * real(li_mask_is_ice_int(cellMask(iCell)),RKIND) ) > 0.0
               blockRegionThickMin(iRegion) = thickness(iCell)
            endif

            ! max basal and sfc speeds (m/yr)
            if( ( surfaceSpeed(iCell) * real(regionCellMasks(iRegion,iCe
               real(li_mask_is_ice_int(cellMask(iCell)),RKIND) ) > block
               blockRegionMaxSurfaceSpeed(iRegion) = surfaceSpeed(iCell)
            endif
            if( ( basalSpeed(iCell) * real(regionCellMasks(iRegion,iCell
               real(li_mask_is_ice_int(cellMask(iCell)),RKIND) ) > block
               blockRegionMaxBasalSpeed(iRegion) = basalSpeed(iCell)
            endif

            ! GL migration flux
            blockRegionGLMigrationFlux(iRegion) = blockRegionGLMigration
               real(regionCellMasks(iRegion,iCell),RKIND) * &
               groundedToFloatingThickness(iCell) * areaCell(iCell) * rh

            !! Subglacial Hydrology Calculations
            if (config_SGH) then

               ! Subglacial Water Volume
               blockSumRegionSubglacialWaterVolume(iRegion) = blockSumRe
                 (real(regionCellMasks(iRegion,iCell),RKIND) * waterThic
               
               if (li_mask_is_grounded_ice(cellMask(iCell))) then
                  ! Basal melt input
                  blockSumRegionBasalMeltInput(iRegion) = blockSumRegion
                    (real(regionCellMasks(iRegion,iCell),RKIND) * basalM
               endif

               ! External water input
               blockSumRegionExternalWaterInput(iRegion) = blockSumRegio
                                                           (real(regionC
                                                            real(li_mask
                                                            externalWate

               ! Lake Volume
               if (waterThickness(iCell) > bedBumpMax) then
                  blockSumRegionLakeVolume(iRegion) = blockSumRegionLake
                    (real(regionCellMasks(iRegion,iCell),RKIND) * (water
               endif

               ! Lake Area
               if (waterThickness(iCell) > bedBumpMax) then
                   blockSumRegionLakeArea(iRegion) = blockSumRegionLakeA
                    (real(regionCellMasks(iRegion,iCell),RKIND) * areaCe
               endif

               ! Area-weighted flotation fraction for grounded ice
               if (li_mask_is_grounded_ice(cellMask(iCell))) then
                   blockSumRegionFlotationFraction(iRegion) = blockSumRe
                     (real(regionCellMasks(iRegion,iCell),RKIND) * &
                     ( waterPressure(iCell) / rhoi / gravity / thickness
               endif
            endif
           end do ! end loop over regions
         end do ! end loop over cells


         do iEdge = 1,nEdgesSolve      ! loop over edges

            if (li_mask_is_grounding_line(edgeMask(iEdge))) then
               ! Determine upwind cell - we are choosing to assign edge 
               if (normalVelocity(1,iEdge) > 0.0_RKIND) then  ! using su
                  ! upwind cell is cell 1 on this edge
                  upwindCell = cellsOnEdge(1,iEdge)
               else
                  ! upwind cell is cell 2 on this edge
                  upwindCell = cellsOnEdge(2,iEdge)
               endif

               do iRegion = 1,nRegions     ! find this edge's region(s)
                  if(regionCellMasks(iRegion, upwindCell) == 1) then
                     ! assign the GL flux from this edge to the stat
                     blockSumRegionGLflux(iRegion) = blockSumRegionGLflu
                        fluxAcrossGroundingLine(iEdge) * dvEdge(iEdge) *
                  end if ! if edge is on cell in region of interest
               end do ! end loop over regions
            end if ! if GL

            ! assign the SGH stats based on edge values using the region
            if (config_SGH) then

               do iRegion = 1,nRegions ! loop over regions
                  ! Channel Melt
                  blockSumRegionChannelMelt(iRegion) = blockSumRegionCha
                    (real(regionEdgeMasks(iRegion,iEdge),RKIND) * abs(ch

                  ! Meltwater Flux across the grounding line
                  blockSumRegionGLMeltFlux(iRegion) = blockSumRegionGLMe
                    (real(regionEdgeMasks(iRegion,iEdge),RKIND) * &
                    abs(hydroMarineMarginMask(iEdge) * waterFlux(iEdge) 

                  ! Meltwater Flux across terrestrial margins
                  blockSumRegionTerrestrialMeltFlux(iRegion) = blockSumR
                    (real(regionEdgeMasks(iRegion,iEdge),RKIND) * &
                    abs(hydroTerrestrialMarginMask(iEdge) * waterFlux(iE

                  ! Meltwater Discharge in channels across grounding lin
                  blockSumRegionChannelGLMeltFlux(iRegion) = blockSumReg
                    (real(regionEdgeMasks(iRegion,iEdge),RKIND) * &
                    abs(hydroMarineMarginMask(iEdge) * channelDischarge(

                  ! Meltwater discharge in channels across terrestrial m
                  blockSumRegionChannelTerrestrialMeltFlux(iRegion) = bl
                    (real(regionEdgeMasks(iRegion,iEdge),RKIND) * &
                    abs( hydroTerrestrialMarginMask(iEdge) * channelDisc
               end do ! end loop over regions 
            endif ! if SGH is on
         end do ! end loop over edges

         block => block % next

      end do    ! end loop over blocks

      ! --- Perform Reductions ---
      ! For each type of reduction (sum, min, max), set up an array so w
      ! a single reduction for each type, rather than a reduction for ea
      ! since these global communications can be expensive on many proce
      ! For now, the mapping of variable names to indices is handled man
      ! but if the number of variables grows, we could consider using a 
      ! or some other strategy for automating the relationships.
      ! Once the reduction is complete, stick the reduced value into the
      ! Even though some (most?) variables do not include an index that 
      ! domain partitions, we assign them within a block loop so that al
      ! correct values for writing output.

      ! ---------------------------
      ! compute sums (and means) over all procs
      ! ---------------------------

      do iRegion = 1,nRegions     ! loop over regions

        sums = 0.0_RKIND
        reductions = 0.0_RKIND

        sums(1) = blockSumRegionIceArea(iRegion)
        sums(2) = blockSumRegionIceVolume(iRegion)
        sums(3) = blockSumRegionGroundedIceArea(iRegion)
        sums(4) = blockSumRegionGroundedIceVolume(iRegion)
        sums(5) = blockSumRegionFloatingIceArea(iRegion)
        sums(6) = blockSumRegionFloatingIceVolume(iRegion)
        sums(7) = blockSumRegionSfcMassBal(iRegion)
        sums(8) = blockSumRegionGroundedSfcMassBal(iRegion)
        sums(9) = blockSumRegionFloatingSfcMassBal(iRegion)
        sums(10) = blockSumRegionBasalMassBal(iRegion)
        sums(11) = blockSumRegionGroundedBasalMassBal(iRegion)
        sums(12) = blockSumRegionFloatingBasalMassBal(iRegion)
        sums(13) = blockSumRegionCalvingFlux(iRegion)
        sums(14) = blockSumRegionFaceMeltingFlux(iRegion)
        sums(15) = blockSumRegionVAF(iRegion)
        sums(16) = blockSumRegionGLflux(iRegion)
        sums(17) = blockRegionGLMigrationFlux(iRegion)
        sums(18) = blockSumRegionCalvingFluxGrounded(iRegion)
        if (config_SGH) then
           sums(19) = blockSumRegionSubglacialWaterVolume(iRegion)
           sums(20) = blockSumRegionBasalMeltInput(iRegion)
           sums(21) = blockSumRegionExternalWaterInput(iRegion)
           sums(22) = blockSumRegionChannelMelt(iRegion)
           sums(23) = blockSumRegionLakeVolume(iRegion)
           sums(24) = blockSumRegionLakeArea(iRegion)
           sums(25) = blockSumRegionGLMeltFlux(iRegion)
           sums(26) = blockSumRegionTerrestrialMeltFlux(iRegion)
           sums(27) = blockSumRegionChannelGLMeltFlux(iRegion)
           sums(28) = blockSumRegionChannelTerrestrialMeltFlux(iRegion)
           sums(29) = blockSumRegionFlotationFraction(iRegion)
           nVars = 29
        else
           nVars = 18
        endif

        call mpas_dmpar_sum_real_array(dminfo, nVars, sums(1:nVars), red

        block => domain % blocklist
        do while (associated(block))

           call mpas_pool_get_subpool(block % structs, 'regionalStatsAM'

           ! get values from regional stats pool
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalIceAre
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalIceVol
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalVolume
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalGround
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalGround
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalFloati
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalFloati
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalIceThi
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalSumSfc
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalAvgNet
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalSumGro
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalSumFlo
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalSumBas
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalSumGro
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalAvgGro
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalSumFlo
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalAvgSub
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalSumCal
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalSumCal
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalSumFac
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalSumGro
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalSumGro
                   regionalSumGroundingLineMigrationFlux)
           if (config_SGH) then
              call mpas_pool_get_array(regionalStatsAMPool, 'regionalSum
              call mpas_pool_get_array(regionalStatsAMPool, 'regionalSum
              call mpas_pool_get_array(regionalStatsAMPool, 'regionalSum
              call mpas_pool_get_array(regionalStatsAMPool, 'regionalSum
              call mpas_pool_get_array(regionalStatsAMPool, 'regionalSum
              call mpas_pool_get_array(regionalStatsAMPool, 'regionalSum
              call mpas_pool_get_array(regionalStatsAMPool, 'regionalSum
              call mpas_pool_get_array(regionalStatsAMPool, 'regionalSum
              call mpas_pool_get_array(regionalStatsAMPool, 'regionalSum
              call mpas_pool_get_array(regionalStatsAMPool, 'regionalSum
              call mpas_pool_get_array(regionalStatsAMPool, 'regionalAvg
           endif

           regionalIceArea(iRegion) = reductions(1)
           regionalIceVolume(iRegion) = reductions(2)
           regionalGroundedIceArea(iRegion) = reductions(3)
           regionalGroundedIceVolume(iRegion) = reductions(4)
           regionalFloatingIceArea(iRegion) = reductions(5)
           regionalFloatingIceVolume(iRegion) = reductions(6)
           regionalSumSfcMassBal(iRegion) = reductions(7)
           regionalSumGroundedSfcMassBal(iRegion) = reductions(8)
           regionalSumFloatingSfcMassBal(iRegion) = reductions(9)
           regionalSumBasalMassBal(iRegion) = reductions(10)
           regionalSumGroundedBasalMassBal(iRegion) = reductions(11)
           regionalSumFloatingBasalMassBal(iRegion) = reductions(12)
           regionalSumCalvingFlux(iRegion) = reductions(13)
           regionalSumFaceMeltingFlux(iRegion) = reductions(14)
           regionalVolumeAboveFloatation(iRegion) = reductions(15)
           regionalSumGroundingLineFlux(iRegion) = reductions(16)
           regionalSumGroundingLineMigrationFlux(iRegion) = reductions(1
           regionalSumCalvingFluxGrounded(iRegion) = reductions(18)
           if (config_SGH) then
              regionalSumSubglacialWaterVolume(iRegion) = reductions(19)
              regionalSumBasalMeltInput(iRegion) = reductions(20)
              regionalSumExternalWaterInput(iRegion) = reductions(21)
              regionalSumChannelMelt(iRegion) = reductions(22)
              regionalSumSubglacialLakeVolume(iRegion) = reductions(23)
              regionalSumSubglacialLakeArea(iRegion) = reductions(24)
              regionalSumDistWaterFluxMarineMargin(iRegion) = reductions
              regionalSumDistWaterFluxTerrestrialMargin(iRegion) = reduc
              regionalSumChnlWaterFluxMarineMargin(iRegion) = reductions
              regionalSumChnlWaterFluxTerrestrialMargin(iRegion) = reduc
              regionalSumFlotationFraction(iRegion) = reductions(29)
           endif

           if (regionalIceArea(iRegion) > 0.0_RKIND) then
              regionalIceThicknessMean(iRegion) = regionalIceVolume(iReg
              regionalAvgNetAccumulation(iRegion) = regionalSumSfcMassBa
           else
              regionalIceThicknessMean(iRegion) = 0.0_RKIND
              regionalAvgNetAccumulation(iRegion) = 0.0_RKIND
           endif
           if (regionalGroundedIceArea(iRegion) > 0.0_RKIND) then
              regionalAvgGroundedBasalMelt(iRegion) = -1.0_RKIND * regio
                 regionalGroundedIceArea(iRegion) / rhoi
           else
              regionalAvgGroundedBasalMelt(iRegion) = 0.0_RKIND
           endif
           if (regionalFloatingIceArea(iRegion) > 0.0_RKIND) then
              regionalAvgSubshelfMelt(iRegion) = -1.0_RKIND * regionalSu
                 regionalFloatingIceArea(iRegion) / rhoi
           else
              regionalAvgSubshelfMelt(iRegion) = 0.0_RKIND
           endif

           if (config_SGH) then
              if (regionalGroundedIceArea(iRegion) > 0.0_RKIND) then
                  regionalAvgFlotationFraction(iRegion) = regionalSumFlo
              else
                  regionalAvgFlotationFraction(iRegion) = 0.0_RKIND
              endif
           endif

        block => block % next
        end do

        ! ---------------------------
        ! compute mins
        ! ---------------------------
        mins = 0.0_RKIND
        reductions = 0.0_RKIND
        mins(1) = blockRegionThickMin(iRegion)
        nVars = 1
        call mpas_dmpar_min_real_array(dminfo, nVars, mins(1:nVars), red

        block => domain % blocklist
        do while (associated(block))
           call mpas_pool_get_subpool(block % structs, 'regionalStatsAM'
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalIceThi
           regionalIceThicknessMin(iRegion) = reductions(1)
           block => block % next
        end do

        ! ---------------------------
        ! compute maxes
        ! ---------------------------
        maxes = 0.0_RKIND
        reductions = 0.0_RKIND
        maxes(1) = blockRegionThickMax(iRegion)
        maxes(2) = blockRegionMaxSurfaceSpeed(iRegion)* scyr  ! convert 
        maxes(3) = blockRegionMaxBasalSpeed(iRegion)* scyr    ! convert 
        nVars = 3
        call mpas_dmpar_max_real_array(dminfo, nVars, maxes(1:nVars), re

        block => domain % blocklist
        do while (associated(block))
           call mpas_pool_get_subpool(block % structs, 'regionalStatsAM'
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalIceThi
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalSurfac
           call mpas_pool_get_array(regionalStatsAMPool, 'regionalBasalS
           regionalIceThicknessMax(iRegion) = reductions(1)
           regionalSurfaceSpeedMax(iRegion) = reductions(2)
           regionalBasalSpeedMax(iRegion) = reductions(3)
           block => block % next
        end do

      end do    ! loop over regions

      ! deallocate storage for sums over blocks
      deallocate(blockSumRegionIceArea); deallocate(blockSumRegionIceVol
      deallocate(blockSumRegionVAF)
      deallocate(blockSumRegionGroundedIceArea); deallocate(blockSumRegi
      deallocate(blockSumRegionFloatingIceArea); deallocate(blockSumRegi
      deallocate(blockRegionThickMin); deallocate(blockRegionThickMax)
      deallocate(blockRegionMaxBasalSpeed); deallocate(blockRegionMaxSur
      deallocate(blockSumRegionSfcMassBal); deallocate(blockSumRegionBas
      deallocate(blockSumRegionGroundedSfcMassBal); deallocate(blockSumR
      deallocate(blockSumRegionGroundedBasalMassBal); deallocate(blockSu
      deallocate(blockSumRegionCalvingFlux)
      deallocate(blockSumRegionCalvingFluxGrounded)
      deallocate(blockSumRegionFaceMeltingFlux)
      deallocate(blockSumRegionGLflux)
      deallocate(blockRegionGLMigrationflux)
      if (config_SGH) then
         deallocate(blockSumRegionSubglacialWaterVolume)
         deallocate(blockSumRegionBasalMeltInput)
         deallocate(blockSumRegionExternalWaterInput)
         deallocate(blockSumRegionChannelMelt)
         deallocate(blockSumRegionLakeVolume)
         deallocate(blockSumRegionLakeArea)
         deallocate(blockSumRegionGLMeltFlux)
         deallocate(blockSumRegionTerrestrialMeltFlux)
         deallocate(blockSumRegionChannelGLMeltFlux)
         deallocate(blockSumRegionChannelTerrestrialMeltFlux)
         deallocate(blockSumRegionFlotationFraction)
         ! local variable needed for calculating numerator of regionalAv
         deallocate(regionalSumFlotationFraction)
      endif 

   end subroutine li_compute_regional_stats

!***********************************************************************
!
!  routine li_restart_regional_stats
!
!> \brief   Save restart for MPAS-Land Ice analysis member
!> \author  S. Price
!> \date    9/9/2015
!> \details
!>  This routine conducts computation required to save a restart state
!>  for the MPAS-Land Ice analysis member.
!
!-----------------------------------------------------------------------

   subroutine li_restart_regional_stats(domain, memberName, err)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character (len=*), intent(in) :: memberName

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

   end subroutine li_restart_regional_stats

!***********************************************************************
!
!  routine li_finalize_regional_stats
!
!> \brief   Finalize MPAS-Land Ice analysis member
!> \author  S. Price
!> \date    9/9/2015
!> \details
!>  This routine conducts all finalizations required for this
!>  MPAS-Land Ice analysis member.
!
!-----------------------------------------------------------------------

   subroutine li_finalize_regional_stats(domain, memberName, err)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character (len=*), intent(in) :: memberName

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

   end subroutine li_finalize_regional_stats

end module li_regional_stats

! vim: foldmethod=marker
