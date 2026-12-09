!Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_high_frequency_output
!
!> \brief MPAS ocean analysis mode member: high_frequency_output
!> \author Todd Ringler and Phillip Wolfram
!> \date   2015/06/12
!> \details
!>  MPAS ocean analysis mode member: high_frequency_output
!>
!-----------------------------------------------------------------------

module ocn_high_frequency_output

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

   public :: ocn_init_high_frequency_output, &
             ocn_compute_high_frequency_output, &
             ocn_restart_high_frequency_output, &
             ocn_finalize_high_frequency_output

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   !--------------------------------------------------------------------
   !
   ! Replace calls to mpas_allocate_scratch_Field with straight allocate
   ! These variables were moved from the subroutines, but will be moved 
   ! threading implementation is changed to more localized threading
   !
   !--------------------------------------------------------------------
   ! normalThicknessFluxSum: Flux of thickness through an edge over full
   !                  units: m^{2} s^{-1}
   real (kind=RKIND), dimension(:), allocatable :: normalThicknessFluxSu
   ! layerThicknessSumEdge: total thickness at edge, sum(h)
   !                 units: m
   real (kind=RKIND), dimension(:), allocatable :: layerThicknessSumEdge

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_high_frequency_output
!
!> \brief   Initialize MPAS-Ocean analysis member
!> \author  Todd Ringler and Phillip Wolfram
!> \date    2015/06/12
!> \details
!>  This routine conducts all initializations required for the
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_init_high_frequency_output(domain, err)!{{{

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

   end subroutine ocn_init_high_frequency_output!}}}

!***********************************************************************
!
!  routine ocn_compute_high_frequency_output
!
!> \brief   Compute MPAS-Ocean analysis member
!> \author  Todd Ringler and Phillip Wolfram
!> \date    2015/06/12
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_compute_high_frequency_output(domain, timeLevel, err)!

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
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: diagnosticsPool
      type (mpas_pool_type), pointer :: forcingPool
      type (mpas_pool_type), pointer :: highFrequencyOutputAMPool
      type (mpas_pool_type), pointer :: tracersPool

      integer :: iLevel, iCell, iEdge, i, cell1, cell2, k, eoe
      integer :: iLevel0100, iLevel0250, iLevel0700, iLevel2000
      real (kind=RKIND) :: sumLayerThickness
      integer, pointer :: nVertLevels, nCells, nEdges
      integer, dimension(:), pointer :: nEdgesOnCell, maxLevelEdgeTop, m
      integer, dimension(:,:), pointer :: edgesOnCell, cellsOnEdge, edge

      real (kind=RKIND) :: invAreaCell1, layerThicknessEdge1, coeff, wei
      real (kind=RKIND), dimension(:), pointer :: refBottomDepth, kineti
      real (kind=RKIND), dimension(:), pointer :: divergenceAt250m, rela
      real (kind=RKIND), dimension(:), pointer :: divergenceAtBottom,rel
      real (kind=RKIND), dimension(:), pointer :: vertVelAt250m
      real (kind=RKIND), dimension(:), pointer :: BruntVaisalaFreqTopAtS

      real (kind=RKIND), dimension(:), pointer :: normalVelAtSFC, normal
      real (kind=RKIND), dimension(:), pointer :: tangentialVelAtSFC, ta
      real (kind=RKIND), dimension(:), pointer :: zonalVelAtSFC, zonalVe
      real (kind=RKIND), dimension(:), pointer :: meridionalVelAtSFC, me

      real (kind=RKIND), dimension(:), pointer :: zonalAreaWeightedCellV
      real (kind=RKIND), dimension(:), pointer :: meridionalAreaWeighted

      real (kind=RKIND), dimension(:), pointer :: normalBarotropicVel
      real (kind=RKIND), dimension(:), pointer :: tangentialBarotropicVe
      real (kind=RKIND), dimension(:), pointer :: zonalBarotropicVel
      real (kind=RKIND), dimension(:), pointer :: meridionalBarotropicVe

      real (kind=RKIND), dimension(:), pointer :: normalBaroclinicVelAtS
      real (kind=RKIND), dimension(:), pointer :: tangentialBaroclinicVe
      real (kind=RKIND), dimension(:), pointer :: zonalBaroclinicVelAtSF
      real (kind=RKIND), dimension(:), pointer :: meridionalBaroclinicVe

      real (kind=RKIND), dimension(:), pointer :: normalGMBolusVelAtSFC,
      real (kind=RKIND), dimension(:), pointer :: tangentialGMBolusVelAt
      real (kind=RKIND), dimension(:), pointer :: zonalGMBolusVelAtSFC, 
      real (kind=RKIND), dimension(:), pointer :: meridionalGMBolusVelAt

      real (kind=RKIND), dimension(:), pointer :: angleEdge
      real (kind=RKIND), dimension(:,:), pointer :: weightsOnEdge
      real (kind=RKIND), dimension(:), pointer :: vertTransportVelocityA
      real (kind=RKIND), dimension(:), pointer :: vertVelSFC, vertTransp
      real (kind=RKIND), dimension(:), pointer :: barotropicSpeed, colum
      real (kind=RKIND), dimension(:,:), pointer :: kineticEnergyCell, r
      real (kind=RKIND), dimension(:,:), pointer :: activeTracersAt250m,
      real (kind=RKIND), dimension(:,:), pointer :: activeTracersAtSurfa
      real (kind=RKIND), dimension(:,:), pointer :: activeTracersAvg0250
      real (kind=RKIND), dimension(:,:), pointer :: relativeVorticity, d
      real (kind=RKIND), dimension(:,:), pointer :: normalVelocity
      real (kind=RKIND), dimension(:,:), pointer :: normalBaroclinicVelo
      real (kind=RKIND), dimension(:), pointer :: normalBarotropicVeloci
      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers

      err = 0

      dminfo = domain % dminfo

      block => domain % blocklist
      do while (associated(block))
         ! get dimensions
         call mpas_pool_get_dimension(block % dimensions, 'nCells', nCel
         call mpas_pool_get_dimension(block % dimensions, 'nEdges', nEdg
         call mpas_pool_get_dimension(block % dimensions, 'nVertLevels',

         allocate(normalThicknessFluxSum(nEdges))
         allocate(layerThicknessSumEdge(nEdges))

         ! get pointers to pools
         call mpas_pool_get_subpool(block % structs, 'state', statePool)
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'diagnostics', diag
         call mpas_pool_get_subpool(block % structs, 'forcing', forcingP
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_subpool(domain % blocklist % structs, 'highF

         ! get static data from mesh pool
         call mpas_pool_get_array(meshPool, 'refBottomDepth', refBottomD

         ! get arrays that will be 'sliced' and put into high frequency 
         call mpas_pool_get_array(diagnosticsPool, 'kineticEnergyCell', 
         call mpas_pool_get_array(diagnosticsPool, 'relativeVorticityCel
         call mpas_pool_get_array(diagnosticsPool, 'relativeVorticity', 
         call mpas_pool_get_array(diagnosticsPool, 'divergence', diverge
         call mpas_pool_get_array(tracersPool, 'activeTracers', activeTr

         ! get arrays that can be written to output at high freqency
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'kineticEne
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'kineticEne
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'relativeVo
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'relativeVo
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'divergence
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'divergence
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'relativeVo
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'divergence
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'kineticEne
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'relativeVo
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'activeTrac
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'activeTrac
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'activeTrac
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'activeTrac
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'activeTrac
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'activeTrac
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'activeTrac
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'activeTrac
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'vertGMvelo
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'vertTransp
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'vertVelAt2

         call mpas_pool_get_array(highFrequencyOutputAMPool, 'normalVelA
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'normalVelA
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'normalVelA

         call mpas_pool_get_array(highFrequencyOutputAMPool, 'tangential
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'tangential
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'tangential

         call mpas_pool_get_array(highFrequencyOutputAMPool, 'zonalVelAt
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'zonalVelAt
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'zonalVelAt

         call mpas_pool_get_array(highFrequencyOutputAMPool, 'meridional
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'meridional
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'meridional

         call mpas_pool_get_array(highFrequencyOutputAMPool, 'zonalAreaW
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'zonalAreaW
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'zonalAreaW

         call mpas_pool_get_array(highFrequencyOutputAMPool, 'meridional
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'meridional
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'meridional

         call mpas_pool_get_array(highFrequencyOutputAMPool, 'normalBaro
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'tangential
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'zonalBarot
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'meridional

         call mpas_pool_get_array(highFrequencyOutputAMPool, 'normalBaro
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'normalBaro
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'normalBaro

         call mpas_pool_get_array(highFrequencyOutputAMPool, 'tangential
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'tangential
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'tangential

         call mpas_pool_get_array(highFrequencyOutputAMPool, 'zonalBaroc
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'zonalBaroc
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'zonalBaroc

         call mpas_pool_get_array(highFrequencyOutputAMPool, 'meridional
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'meridional
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'meridional

         if (config_use_gm) then
            call mpas_pool_get_array(highFrequencyOutputAMPool, 'normalG
            call mpas_pool_get_array(highFrequencyOutputAMPool, 'normalG
            call mpas_pool_get_array(highFrequencyOutputAMPool, 'normalG

            call mpas_pool_get_array(highFrequencyOutputAMPool, 'tangent
            call mpas_pool_get_array(highFrequencyOutputAMPool, 'tangent
            call mpas_pool_get_array(highFrequencyOutputAMPool, 'tangent

            call mpas_pool_get_array(highFrequencyOutputAMPool, 'zonalGM
            call mpas_pool_get_array(highFrequencyOutputAMPool, 'zonalGM
            call mpas_pool_get_array(highFrequencyOutputAMPool, 'zonalGM

            call mpas_pool_get_array(highFrequencyOutputAMPool, 'meridio
            call mpas_pool_get_array(highFrequencyOutputAMPool, 'meridio
            call mpas_pool_get_array(highFrequencyOutputAMPool, 'meridio
         end if

         call mpas_pool_get_array(highFrequencyOutputAMPool, 'BruntVaisa
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'BruntVaisa
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'BruntVaisa

         call mpas_pool_get_array(highFrequencyOutputAMPool, 'vertGMvelo
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'vertTransp
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'vertVelSFC

         ! split explicit specific arrays
         if ( config_time_integrator == trim('split_explicit') .or.  con
                                                               .or.  con
           call mpas_pool_get_array(statePool, 'normalBaroclinicVelocity
           call mpas_pool_get_array(statePool, 'normalBarotropicVelocity
         endif

         call mpas_pool_get_array(statePool, 'layerThickness', layerThic
         call mpas_pool_get_array(statePool, 'normalVelocity', normalVel
         call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelE
         call mpas_pool_get_array(meshPool, 'maxLevelEdgeBot', maxLevelE
         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell
         call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell
         call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
         call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
         call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
         call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
         call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
         call mpas_pool_get_array(meshPool, 'angleEdge', angleEdge)
         call mpas_pool_get_array(meshPool, 'edgesOnEdge', edgesOnEdge)
         call mpas_pool_get_array(meshPool, 'weightsOnEdge', weightsOnEd
         call mpas_pool_get_array(meshPool, 'nEdgesOnEdge', nEdgesOnEdge
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'barotropic
         call mpas_pool_get_array(highFrequencyOutputAMPool, 'columnInte

         ! find vertical level that is just above the 100 m reference le
         ! if even the bottom level isn't deep enough, we still default 
         iLevel0100 = nVertLevels
         do iLevel=1,nVertLevels
           if(refBottomDepth(iLevel) > 100.0_RKIND) then
              iLevel0100 = iLevel
              exit
           endif
         enddo

         ! find vertical level that is just above the 250 m reference le
         ! if even the bottom level isn't deep enough, we still default 
         iLevel0250 = nVertLevels
         do iLevel=iLevel0100,nVertLevels
           if(refBottomDepth(iLevel) > 250.0_RKIND) then
              iLevel0250 = iLevel
              exit
           endif
         enddo

         ! find vertical level that is just above the 700 m reference le
         ! if even the bottom level isn't deep enough, we still default 
         iLevel0700 = nVertLevels
         do iLevel=iLevel0250,nVertLevels
           if(refBottomDepth(iLevel) > 700.0_RKIND) then
              iLevel0700 = iLevel
              exit
           endif
         enddo

         ! find vertical level that is just above the 2000 m reference l
         ! if even the bottom level isn't deep enough, we still default 
         iLevel2000 = nVertLevels
         do iLevel=iLevel0700,nVertLevels
           if(refBottomDepth(iLevel) > 2000.0_RKIND) then
              iLevel2000 = iLevel
              exit
           endif
         enddo

         ! copy data into high frequency output fields
         kineticEnergyAt250m(:) = kineticEnergyCell(iLevel0250,:)
         relativeVorticityAt250m(:) = relativeVorticityCell(iLevel0250,:
         divergenceAt250m(:) = divergence(iLevel0250,:)
         relativeVorticityVertexAt250m(:) = relativeVorticity(iLevel0250
         kineticEnergyAtSurface(:) = kineticEnergyCell(1,:)
         relativeVorticityAtSurface(:) = relativeVorticityCell(1,:)
         divergenceAtSurface(:) = divergence(1,:)
         activeTracersAtSurface(1,:) = activeTracers(1,1,:)
         activeTracersAtSurface(2,:) = activeTracers(2,1,:)
         activeTracersAt250m(1,:) = activeTracers(1,iLevel0250,:)
         activeTracersAt250m(2,:) = activeTracers(2,iLevel0250,:)
         vertTransportVelocitySFC(:) = vertTransportVelocityTop(1,:)
         vertVelSFC(:) = vertVelocityTop(1,:)
         vertTransportVelocityAt250m(:) = vertTransportVelocityTop(iLeve
         vertVelAt250m(:) = vertVelocityTop(iLevel0250,:)

         if (config_use_gm) then
            vertGMvelocitySFC(:) = vertGMBolusVelocityTop(1,:)
            vertGMvelocityAt250m(:) = vertGMBolusVelocityTop(iLevel0250,
            do iEdge = 1, nEdges
               normalGMBolusVelAtSFC(iEdge) = normalGMBolusVelocity(1,iE
               normalGMBolusVelAt250m(iEdge) = normalGMBolusVelocity(iLe
               normalGMBolusVelAtBottom(iEdge) = normalGMBolusVelocity(m
            end do

            do iEdge = 1, nEdges
              tangentialGMBolusVelAtSFC(iEdge) = 0.0_RKIND
              tangentialGMBolusVelAt250m(iEdge) = 0.0_RKIND
              tangentialGMBolusVelAtBottom(iEdge) = 0.0_RKIND
              do i = 1, nEdgesOnEdge(iEdge)
                eoe = edgesOnEdge(i,iEdge)
                tangentialGMBolusVelAtSFC(iEdge) = tangentialGMBolusVelA
                tangentialGMBolusVelAt250m(iEdge) = tangentialGMBolusVel
                tangentialGMBolusVelAtBottom(iEdge) = tangentialGMBolusV
              end do

              zonalGMBolusVelAtSFC(iEdge) = normalGMBolusVelAtSFC(iEdge)
                - tangentialGMBolusVelAtSFC(iEdge)*sin(angleEdge(iEdge))
              meridionalGMBolusVelAtSFC(iEdge) = normalGMBolusVelAtSFC(i
                + tangentialGMBolusVelAtSFC(iEdge)*cos(angleEdge(iEdge))

              zonalGMBolusVelAt250m(iEdge) = normalGMBolusVelAt250m(iEdg
                - tangentialGMBolusVelAt250m(iEdge)*sin(angleEdge(iEdge)
              meridionalGMBolusVelAt250m(iEdge) = normalGMBolusVelAt250m
                + tangentialGMBolusVelAt250m(iEdge)*cos(angleEdge(iEdge)

              zonalGMBolusVelAtBottom(iEdge) = normalGMBolusVelAtBottom(
                - tangentialGMBolusVelAtBottom(iEdge)*sin(angleEdge(iEdg
              meridionalGMBolusVelAtBottom(iEdge) = normalGMBolusVelAtBo
                + tangentialGMBolusVelAtBottom(iEdge)*cos(angleEdge(iEdg
            end do
         end if

         do iEdge = 1, nEdges

           tangentialVelAtSFC(iEdge) = tangentialVelocity(1,iEdge)
           tangentialVelAt250m(iEdge) = tangentialVelocity(iLevel0250,iE
           tangentialVelAtBottom(iEdge) = tangentialVelocity(maxLevelEdg

           normalVelAtSFC(iEdge) = normalVelocity(1,iEdge)
           normalVelAt250m(iEdge) = normalVelocity(iLevel0250,iEdge)
           normalVelAtBottom(iEdge) = normalVelocity(maxLevelEdgeBot(iEd

           zonalVelAtSFC(iEdge) = normalVelAtSFC(iEdge)*cos(angleEdge(iE
                                  - tangentialVelAtSFC(iEdge)*sin(angleE
           meridionalVelAtSFC(iEdge) = normalVelAtSFC(iEdge)*sin(angleEd
                                       + tangentialVelAtSFC(iEdge)*cos(a

           zonalVelAt250m(iEdge) = normalVelAt250m(iEdge)*cos(angleEdge(
                                  - tangentialVelAt250m(iEdge)*sin(angle
           meridionalVelAt250m(iEdge) = normalVelAt250m(iEdge)*sin(angle
                                       + tangentialVelAt250m(iEdge)*cos(

           zonalVelAtBottom(iEdge) = normalVelAtBottom(iEdge)*cos(angleE
                                  - tangentialVelAtBottom(iEdge)*sin(ang
           meridionalVelAtBottom(iEdge) = normalVelAtBottom(iEdge)*sin(a
                                       + tangentialVelAtBottom(iEdge)*co
         end do

         do iCell=1,nCells
           relativeVorticityAtBottom(iCell) = relativeVorticityCell(maxL
           divergenceAtBottom(iCell) = divergence(maxLevelCell(iCell),iC
           kineticEnergyAtBottom(iCell) = kineticEnergyCell(maxLevelCell
           activeTracersAtBottom(1,iCell) = activeTracers(1,maxLevelCell
           activeTracersAtBottom(2,iCell) = activeTracers(2,maxLevelCell

           BruntVaisalaFreqTopAtSFC(iCell) = BruntVaisalaFreqTop(1,iCell
           BruntVaisalaFreqTopAt250m(iCell) = BruntVaisalaFreqTop(iLevel
           BruntVaisalaFreqTopAtBottom(iCell) = BruntVaisalaFreqTop(maxL
         end do

         do iCell = 1, nCells
           zonalAreaWeightedCellVelAtSFC(iCell) = 0.0_RKIND
           zonalAreaWeightedCellVelAt250m(iCell) = 0.0_RKIND
           zonalAreaWeightedCellVelAtBottom(iCell) = 0.0_RKIND

           meridionalAreaWeightedCellVelAtSFC(iCell) = 0.0_RKIND
           meridionalAreaWeightedCellVelAt250m(iCell) = 0.0_RKIND
           meridionalAreaWeightedCellVelAtBottom(iCell) = 0.0_RKIND

           cellArea = 0.0_RKIND
            do i = 1, nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i, iCell)
               ! note, we don't necessarily have d_{i,j} computed (Fring
               ! segment of cell area d_{i,j}-- the key is that the edge
               cellArea = cellArea + 0.5_RKIND*dcEdge(iEdge)*dvEdge(iEdg

               weightedNormalVel = normalVelAtSFC(iEdge)*0.5_RKIND*dcEdg
               zonalAreaWeightedCellVelAtSFC(iCell) = zonalAreaWeightedC
               meridionalAreaWeightedCellVelAtSFC(iCell) = meridionalAre

               weightedNormalVel = normalVelAt250m(iEdge)*0.5_RKIND*dcEd
               zonalAreaWeightedCellVelAt250m(iCell) = zonalAreaWeighted
               meridionalAreaWeightedCellVelAt250m(iCell) = meridionalAr

               weightedNormalVel = normalVelAtBottom(iEdge)*0.5_RKIND*dc
               zonalAreaWeightedCellVelAtBottom(iCell) = zonalAreaWeight
               meridionalAreaWeightedCellVelAtBottom(iCell) = meridional
           end do
           zonalAreaWeightedCellVelAtSFC(iCell) = zonalAreaWeightedCellV
           meridionalAreaWeightedCellVelAtSFC(iCell) = meridionalAreaWei

           zonalAreaWeightedCellVelAt250m(iCell) = zonalAreaWeightedCell
           meridionalAreaWeightedCellVelAt250m(iCell) = meridionalAreaWe

           zonalAreaWeightedCellVelAtBottom(iCell) = zonalAreaWeightedCe
           meridionalAreaWeightedCellVelAtBottom(iCell) = meridionalArea
         end do

         if ( config_time_integrator == trim('split_explicit') .or.  con
                                                               .or.  con

           do iEdge = 1, nEdges
             normalBarotropicVel(iEdge) = normalBarotropicVelocity(iEdge
             normalBaroclinicVelAtSFC(iEdge) = normalBaroclinicVelocity(
             normalBaroclinicVelAt250m(iEdge) = normalBaroclinicVelocity
             normalBaroclinicVelAtBottom(iEdge) = normalBaroclinicVeloci
           end do

           do iEdge = 1, nEdges
             tangentialBarotropicVel(iEdge) = 0.0_RKIND
             tangentialBaroclinicVelAtSFC(iEdge) = 0.0_RKIND
             tangentialBaroclinicVelAt250m(iEdge) = 0.0_RKIND
             tangentialBaroclinicVelAtBottom(iEdge) = 0.0_RKIND
             do i = 1, nEdgesOnEdge(iEdge)
               eoe = edgesOnEdge(i,iEdge)
               tangentialBarotropicVel(iEdge) = tangentialBarotropicVel(
               tangentialBaroclinicVelAtSFC(iEdge) = tangentialBaroclini
               tangentialBaroclinicVelAt250m(iEdge) = tangentialBaroclin
               tangentialBaroclinicVelAtBottom(iEdge) = tangentialBarocl
             end do

             zonalBarotropicVel(iEdge) = normalBarotropicVel(iEdge)*cos(
               - tangentialBarotropicVel(iEdge)*sin(angleEdge(iEdge))
             meridionalBarotropicVel(iEdge) = normalBarotropicVel(iEdge)
               + tangentialBarotropicVel(iEdge)*cos(angleEdge(iEdge))

             zonalBaroclinicVelAtSFC(iEdge) = normalBaroclinicVelAtSFC(i
               - tangentialBaroclinicVelAtSFC(iEdge)*sin(angleEdge(iEdge
             meridionalBaroclinicVelAtSFC(iEdge) = normalBaroclinicVelAt
               + tangentialBaroclinicVelAtSFC(iEdge)*cos(angleEdge(iEdge

             zonalBaroclinicVelAt250m(iEdge) = normalBaroclinicVelAt250m
               - tangentialBaroclinicVelAt250m(iEdge)*sin(angleEdge(iEdg
             meridionalBaroclinicVelAt250m(iEdge) = normalBaroclinicVelA
               + tangentialBaroclinicVelAt250m(iEdge)*cos(angleEdge(iEdg

             zonalBaroclinicVelAtBottom(iEdge) = normalBaroclinicVelAtBo
               - tangentialBaroclinicVelAtBottom(iEdge)*sin(angleEdge(iE
             meridionalBaroclinicVelAtBottom(iEdge) = normalBaroclinicVe
               + tangentialBaroclinicVelAtBottom(iEdge)*cos(angleEdge(iE
           end do

         endif

         !
         ! compute layer averaged tracers
         !
         activeTracersAvgTopto0100(:,:) = -1.0e34_RKIND
         activeTracersAvg0100to0250(:,:) = -1.0e34_RKIND
         activeTracersAvg0250to0700(:,:) = -1.0e34_RKIND
         activeTracersAvg0700to2000(:,:) = -1.0e34_RKIND
         activeTracersAvg2000toBottom(:,:) = -1.0e34_RKIND
         do iCell = 1, nCells
           sumLayerThickness = layerThickness(1,iCell)
           activeTracersAvgTopto0100(:,iCell) = activeTracers(:,1,iCell)
           do k=2, min(maxLevelCell(iCell),iLevel0100)
              sumLayerThickness = sumLayerThickness + layerThickness(k,i
              activeTracersAvgTopto0100(:,iCell) = activeTracersAvgTopto
           enddo
           activeTracersAvgTopto0100(:,iCell) = activeTracersAvgTopto010

           if (iLevel0100+1.le.maxLevelCell(iCell)) then
              sumLayerThickness = layerThickness(iLevel0100+1,iCell)
              activeTracersAvg0100to0250(:,iCell) = activeTracers(:,iLev
              do k=iLevel0100+2, min(maxLevelCell(iCell),iLevel0250)
                 sumLayerThickness = sumLayerThickness + layerThickness(
                 activeTracersAvg0100to0250(:,iCell) = activeTracersAvg0
              enddo
              activeTracersAvg0100to0250(:,iCell) = activeTracersAvg0100
           endif

           if (iLevel0250+1.le.maxLevelCell(iCell)) then
              sumLayerThickness = layerThickness(iLevel0250+1,iCell)
              activeTracersAvg0250to0700(:,iCell) = activeTracers(:,iLev
              do k=iLevel0250+2, min(maxLevelCell(iCell),iLevel0700)
                 sumLayerThickness = sumLayerThickness + layerThickness(
                 activeTracersAvg0250to0700(:,iCell) = activeTracersAvg0
              enddo
              activeTracersAvg0250to0700(:,iCell) = activeTracersAvg0250
           endif

           if (iLevel0700+1.le.maxLevelCell(iCell)) then
              sumLayerThickness = layerThickness(iLevel0700+1,iCell)
              activeTracersAvg0700to2000(:,iCell) = activeTracers(:,iLev
              do k=iLevel0700+2, min(maxLevelCell(iCell),iLevel2000)
                 sumLayerThickness = sumLayerThickness + layerThickness(
                 activeTracersAvg0700to2000(:,iCell) = activeTracersAvg0
              enddo
              activeTracersAvg0700to2000(:,iCell) = activeTracersAvg0700
           endif

           if (iLevel2000+1.le.maxLevelCell(iCell)) then
              sumLayerThickness = layerThickness(iLevel2000+1,iCell)
              activeTracersAvg2000toBottom(:,iCell) = activeTracers(:,iL
              do k=iLevel2000+2, maxLevelCell(iCell)
                 sumLayerThickness = sumLayerThickness + layerThickness(
                 activeTracersAvg2000toBottom(:,iCell) = activeTracersAv
              enddo
              activeTracersAvg2000toBottom(:,iCell) = activeTracersAvg20
           endif
         enddo

         !
         ! compute barotropic kinetic energy
         !

         do iEdge = 1, nEdges
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)

            ! normal Barotropic Velocity = sum(h*u)/sum(h) on each edge
            layerThicknessEdge1 = 0.5_RKIND*( layerThickness(1,cell1) + 
            normalThicknessFluxSum(iEdge) = layerThicknessEdge1 * normal
            layerThicknessSumEdge(iEdge) = layerThicknessEdge1

            do k=2, maxLevelEdgeTop(iEdge)
               layerThicknessEdge1 = 0.5_RKIND*( layerThickness(k,cell1)

               normalThicknessFluxSum(iEdge) = normalThicknessFluxSum(iE
               layerThicknessSumEdge(iEdge) = layerThicknessSumEdge(iEdg
            enddo
         enddo

         do iCell = 1, nCells
            invAreaCell1 = 1.0_RKIND / areaCell(iCell)
            barotropicSpeed(iCell) = 0.0_RKIND
            !columnIntegratedSpeed(iCell) = 0.0_RKIND
            do i = 1, nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i, iCell)

               coeff = 0.25_RKIND * dcEdge(iEdge) * dvEdge(iEdge) * invA
               ! this is kinetic energy, in units of m^2/sec^2
               barotropicSpeed(iCell)    = barotropicSpeed(iCell) &
                    + coeff * (normalThicknessFluxSum(iEdge) / layerThic

            end do
            barotropicSpeed(iCell)    = sqrt(2.0_RKIND*barotropicSpeed(i

            ! columnIntegratedSpeed = sum(h*sqrt(2*ke)), where ke is kin
            !   and the sum is over the full column at cell centers.
            columnIntegratedSpeed(iCell) = layerThickness(1,iCell)*sqrt(
            do k=2, maxLevelCell(iCell)
               columnIntegratedSpeed(iCell) = columnIntegratedSpeed(iCel
                    + layerThickness(k,iCell)*sqrt( 2.0_RKIND * kineticE
            enddo

         end do

         ! scratch arrays
         deallocate(normalThicknessFluxSum)
         deallocate(layerThicknessSumEdge)

         block => block % next
      end do

   end subroutine ocn_compute_high_frequency_output!}}}

!***********************************************************************
!
!  routine ocn_restart_high_frequency_output
!
!> \brief   Save restart for MPAS-Ocean analysis member
!> \author  Todd Ringler and Phillip Wolfram
!> \date    2015/06/12
!> \details
!>  This routine conducts computation required to save a restart state
!>  for the MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_restart_high_frequency_output(domain, err)!{{{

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

   end subroutine ocn_restart_high_frequency_output!}}}

!***********************************************************************
!
!  routine ocn_finalize_high_frequency_output
!
!> \brief   Finalize MPAS-Ocean analysis member
!> \author  Todd Ringler and Phillip Wolfram
!> \date    2015/06/12
!> \details
!>  This routine conducts all finalizations required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_finalize_high_frequency_output(domain, err)!{{{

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

   end subroutine ocn_finalize_high_frequency_output!}}}

end module ocn_high_frequency_output

! vim: foldmethod=marker
