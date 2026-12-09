! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_diagnostics
!
!> \brief MPAS ocean diagnostics driver
!> \author Mark Petersen
!> \date   23 September 2011
!> \details
!>  This module contains the routines for computing
!>  diagnostic variables, and other quantities such as vertAleTransportT
!
!-----------------------------------------------------------------------

module ocn_diagnostics

   use mpas_timer
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants
   use mpas_threading
   use mpas_vector_reconstruction
   use mpas_stream_manager
   use mpas_io_units

   use ocn_constants
   use ocn_gm
   use ocn_equation_of_state
   use ocn_thick_ale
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

   public :: ocn_diagnostic_solve, &
             ocn_vert_transport_velocity_top, &
             ocn_fuperp, &
             ocn_filter_btr_mode_vel, &
             ocn_filter_btr_mode_tend_vel, &
             ocn_reconstruct_gm_vectors, &
             ocn_diagnostics_init, &
             ocn_compute_kpp_input_fields, &
             ocn_validate_state

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   integer :: ke_cell_flag, ke_vertex_flag
   real (kind=RKIND) ::  fCoef
   real (kind=RKIND), pointer ::  coef_3rd_order

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_diagnostic_solve
!
!> \brief   Computes diagnostic variables
!> \author  Mark Petersen
!> \date    23 September 2011
!> \details
!>  This routine computes the diagnostic variables for the ocean
!
!-----------------------------------------------------------------------

   subroutine ocn_diagnostic_solve(dt, statePool, forcingPool, meshPool,
                                   timeLevelIn)

      real (kind=RKIND), intent(in) :: dt !< Input: Time step
      type (mpas_pool_type), intent(in) :: statePool !< Input: State inf
      type (mpas_pool_type), intent(in) :: forcingPool !< Input: Forcing
      type (mpas_pool_type), intent(in) :: meshPool !< Input: mesh infor
      type (mpas_pool_type), intent(inout) :: diagnosticsPool  !< Input:
      type (mpas_pool_type), intent(in) :: scratchPool !< Input: scratch
      type (mpas_pool_type), intent(in) :: tracersPool !< Input: tracer 
      integer, intent(in), optional :: timeLevelIn !< Input: Time level 

      integer :: iEdge, iCell, iVertex, k, cell1, cell2, vertex1, vertex
      integer :: boundaryMask, velMask, err, nCells, nEdges, nVertices
      integer, pointer  :: nVertLevels, vertexDegree
      integer, dimension(:), pointer :: nCellsArray, nEdgesArray, nVerti

      integer, dimension(:), pointer :: nEdgesOnCell, nEdgesOnEdge, &
        maxLevelCell, maxLevelEdgeTop, maxLevelEdgeBot, &
        maxLevelVertexBot
      integer, dimension(:,:), pointer :: cellsOnEdge, cellsOnVertex, &
        verticesOnEdge, edgesOnEdge, edgesOnVertex,boundaryCell, kiteInd
        verticesOnCell, edgeSignOnVertex, edgeSignOnCell, edgesOnCell, e

      real (kind=RKIND) :: d2fdx2_cell1, d2fdx2_cell2, coef_3rd_order, r
        invAreaCell1, invAreaCell2, invAreaTri1, invAreaTri2, invLength,
        shearMean, shearSquared, factor, delU2, sumSurfaceLayer, surface

      real (kind=RKIND), dimension(:), allocatable:: pTop, div_hu,div_hu

      real (kind=RKIND), dimension(:), pointer :: &
        bottomDepth, fVertex, dvEdge, dcEdge, areaCell, areaTriangle, ss
        pressureAdjustedSSH, gradSSH, landIcePressure, landIceDraft
      real (kind=RKIND), dimension(:,:), pointer :: &
        weightsOnEdge, kiteAreasOnVertex, layerThicknessEdge, layerThick
        normalGMBolusVelocity, tangentialVelocity, pressure, circulation
        vertAleTransportTop, zMid, zTop, divergence, relativeVorticity, 
        normalizedPlanetaryVorticityEdge, normalizedPlanetaryVorticityVe
        normalizedRelativeVorticityVertex, normalizedRelativeVorticityCe
        temperature, salinity, kineticEnergyVertex, kineticEnergyVertexO
        vertGMBolusVelocityTop, BruntVaisalaFreqTop, vorticityGradientNo
        RiTopOfCell, inSituThermalExpansionCoeff, inSituSalineContractio

      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers, der
      character :: c1*6

      real (kind=RKIND), dimension(:,:), pointer :: tracersSurfaceValue
      real (kind=RKIND), dimension(:,:), pointer :: tracersSurfaceLayerV
      real (kind=RKIND), dimension(:),   pointer :: normalVelocitySurfac
      real (kind=RKIND), dimension(:),   pointer :: indexSurfaceLayerDep

      type (field2DReal), pointer :: kineticEnergyVertexField, kineticEn
      type (field2DReal), pointer :: normalizedRelativeVorticityVertexFi
      type (field2DReal), pointer :: vorticityGradientNormalComponentFie

      integer :: timeLevel
      integer, pointer :: indexTemperature, indexSalinity
      logical, pointer :: config_use_cvmix_kpp
      real (kind=RKIND), pointer :: config_apvm_scale_factor,  config_co
      character (len=StrKIND), pointer :: config_pressure_gradient_type

      real (kind=RKIND), pointer :: config_flux_attenuation_coefficient
      real (kind=RKIND), pointer :: config_flux_attenuation_coefficient_
      real (kind=RKIND), dimension(:), pointer :: surfaceFluxAttenuation
      real (kind=RKIND), dimension(:), pointer :: surfaceFluxAttenuation

      real (kind=RKIND) :: areaTri1, layerThicknessVertexInv, tempRiVal,
      real (kind=RKIND), dimension(:), allocatable:: layerThicknessVerte
      integer :: edgeSignOnCell_temp

      call mpas_timer_start('diagnostic solve')

      if (present(timeLevelIn)) then
         timeLevel = timeLevelIn
      else
         timeLevel = 1
      end if

      call mpas_pool_get_config(ocnConfigs, 'config_apvm_scale_factor', 
      call mpas_pool_get_config(ocnConfigs, 'config_pressure_gradient_ty
      call mpas_pool_get_config(ocnConfigs, 'config_coef_3rd_order', con
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_surface_la
      call mpas_pool_get_config(ocnConfigs, 'config_use_cvmix_kpp', conf
      call mpas_pool_get_config(ocnConfigs, 'config_flux_attenuation_coe
      call mpas_pool_get_config(ocnConfigs, 'config_flux_attenuation_coe
                                             config_flux_attenuation_coe

      call mpas_pool_get_dimension(tracersPool, 'index_temperature', ind
      call mpas_pool_get_dimension(tracersPool, 'index_salinity', indexS

      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci
      call mpas_pool_get_array(tracersPool, 'activeTracers', activeTrace
      call mpas_pool_get_array(statePool, 'ssh', ssh, timeLevel)

      call mpas_pool_get_array(diagnosticsPool, 'zMid', zMid)
      call mpas_pool_get_array(diagnosticsPool, 'zTop', zTop)
      call mpas_pool_get_array(diagnosticsPool, 'divergence', divergence
      call mpas_pool_get_array(diagnosticsPool, 'circulation', circulati
      call mpas_pool_get_array(diagnosticsPool, 'relativeVorticity', rel
      call mpas_pool_get_array(diagnosticsPool, 'relativeVorticityCell',
      call mpas_pool_get_array(diagnosticsPool, 'normalizedPlanetaryVort
      call mpas_pool_get_array(diagnosticsPool, 'normalizedRelativeVorti
      call mpas_pool_get_array(diagnosticsPool, 'normalizedRelativeVorti
      call mpas_pool_get_array(diagnosticsPool, 'density', density)
      call mpas_pool_get_array(diagnosticsPool, 'displacedDensity', disp
      call mpas_pool_get_array(diagnosticsPool, 'potentialDensity', pote
      call mpas_pool_get_array(diagnosticsPool, 'montgomeryPotential', m
      call mpas_pool_get_array(diagnosticsPool, 'pressure', pressure)
      call mpas_pool_get_array(diagnosticsPool, 'BruntVaisalaFreqTop', B
      call mpas_pool_get_array(diagnosticsPool, 'tangentialVelocity', ta
      call mpas_pool_get_array(diagnosticsPool, 'layerThicknessEdge', la
      call mpas_pool_get_array(diagnosticsPool, 'kineticEnergyCell', kin
      call mpas_pool_get_array(diagnosticsPool, 'vertVelocityTop', vertV
      call mpas_pool_get_array(diagnosticsPool, 'vertTransportVelocityTo
      call mpas_pool_get_array(diagnosticsPool, 'vertGMBolusVelocityTop'
      call mpas_pool_get_array(diagnosticsPool, 'normalGMBolusVelocity',
      call mpas_pool_get_array(diagnosticsPool, 'normalTransportVelocity
      call mpas_pool_get_array(diagnosticsPool, 'gradSSH', gradSSH)
      call mpas_pool_get_array(diagnosticsPool, 'RiTopOfCell', RiTopOfCe
      call mpas_pool_get_array(diagnosticsPool, 'pressureAdjustedSSH', p

      call mpas_pool_get_array(meshPool, 'weightsOnEdge', weightsOnEdge)
      call mpas_pool_get_array(meshPool, 'kiteAreasOnVertex', kiteAreasO
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'cellsOnVertex', cellsOnVertex)
      call mpas_pool_get_array(meshPool, 'verticesOnEdge', verticesOnEdg
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'nEdgesOnEdge', nEdgesOnEdge)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'edgesOnEdge', edgesOnEdge)
      call mpas_pool_get_array(meshPool, 'edgesOnVertex', edgesOnVertex)
      call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
      call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
      call mpas_pool_get_array(meshPool, 'areaTriangle', areaTriangle)
      call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDepth)
      call mpas_pool_get_array(meshPool, 'fVertex', fVertex)
      call mpas_pool_get_array(meshPool, 'derivTwo', derivTwo)
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelEdge
      call mpas_pool_get_array(meshPool, 'maxLevelEdgeBot', maxLevelEdge
      call mpas_pool_get_array(meshPool, 'maxLevelVertexBot', maxLevelVe
      call mpas_pool_get_array(meshPool, 'kiteIndexOnCell', kiteIndexOnC
      call mpas_pool_get_array(meshPool, 'verticesOnCell', verticesOnCel
      call mpas_pool_get_array(meshPool, 'boundaryCell', boundaryCell)
      call mpas_pool_get_array(meshPool, 'edgeSignOnVertex', edgeSignOnV
      call mpas_pool_get_array(meshPool, 'edgeSignOnCell', edgeSignOnCel
      call mpas_pool_get_array(meshPool, 'edgeMask', edgeMask)

      call mpas_pool_get_array(forcingPool, 'seaIcePressure', seaIcePres
      call mpas_pool_get_array(forcingPool, 'atmosphericPressure', atmos
      call mpas_pool_get_array(forcingPool, 'landIcePressure', landIcePr
      call mpas_pool_get_array(forcingPool, 'landIceDraft', landIceDraft
      call mpas_pool_get_array(forcingPool, 'frazilSurfacePressure', fra

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_dimension(meshPool, 'nEdgesArray', nEdgesArray)
      call mpas_pool_get_dimension(meshPool, 'nVerticesArray', nVertices
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(meshPool, 'vertexDegree', vertexDegre

      call mpas_pool_get_array(diagnosticsPool, 'tracersSurfaceValue', t
      call mpas_pool_get_array(diagnosticsPool, 'tracersSurfaceLayerValu
      call mpas_pool_get_array(diagnosticsPool, 'normalVelocitySurfaceLa
      call mpas_pool_get_array(diagnosticsPool, 'indexSurfaceLayerDepth'

      call mpas_pool_get_array(diagnosticsPool, 'surfaceFluxAttenuationC
      call mpas_pool_get_array(diagnosticsPool, 'surfaceFluxAttenuationC
      !
      ! Compute height on cell edges at velocity locations
      !   Namelist options control the order of accuracy of the reconstr
      !

      nEdges = nEdgesArray( size(nEdgesArray) )
      nCells = nCellsArray( size(nCellsArray) )
      nVertices = nVerticesArray( size(nVerticesArray) )


      !$omp do schedule(runtime) private(cell1, cell2, k)
      do iEdge = 1, nEdges
         ! initialize layerThicknessEdge to avoid divide by zero and NaN
         layerThicknessEdge(:, iEdge) = -1.0e34_RKIND
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)
         do k = 1, maxLevelEdgeTop(iEdge)
            layerThicknessEdge(k,iEdge) = 0.5_RKIND * (layerThickness(k,
         end do
      end do
      !$omp end do

      coef_3rd_order = config_coef_3rd_order

      !
      ! set the velocity and height at dummy address
      !    used -1e34 so error clearly occurs if these values are used.
      !

      !$omp single
      normalVelocity(:,nEdges+1) = -1e34
      layerThickness(:,nCells+1) = -1e34
      activeTracers(indexTemperature,:,nCells+1) = -1e34
      activeTracers(indexSalinity,:,nCells+1) = -1e34
      !$omp end single

      call ocn_relativeVorticity_circulation(relativeVorticity, circulat

      ! Need owned cells for relativeVorticityCell
      nCells = nCellsArray( 1 )

      !$omp do schedule(runtime) private(invAreaCell1, i, j, k, iVertex)
      do iCell = 1, nCells
        relativeVorticityCell(:,iCell) = 0.0_RKIND
        invAreaCell1 = 1.0_RKIND / areaCell(iCell)

        do i = 1, nEdgesOnCell(iCell)
          j = kiteIndexOnCell(i, iCell)
          iVertex = verticesOnCell(i, iCell)
          do k = 1, maxLevelCell(iCell)
            relativeVorticityCell(k, iCell) = relativeVorticityCell(k, i
                                            * relativeVorticity(k, iVert
          end do
        end do
      end do
      !$omp end do

      ! Need 0 and 1 halo cells
      nCells = nCellsArray( 2 )
      !
      ! Compute divergence, kinetic energy, and vertical velocity
      !
      allocate(div_hu(nVertLevels),div_huTransport(nVertLevels),div_huGM

      !$omp do schedule(runtime) private(invAreaCell1, iEdge, r_tmp, i, 
      do iCell = 1, nCells
         divergence(:, iCell) = 0.0_RKIND
         kineticEnergyCell(:, iCell) = 0.0_RKIND
         div_hu(:) = 0.0_RKIND
         div_huTransport(:) = 0.0_RKIND
         div_huGMBolus(:) = 0.0_RKIND
         invAreaCell1 = 1.0_RKIND / areaCell(iCell)
         do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            edgeSignOnCell_temp = edgeSignOnCell(i, iCell)
            dcEdge_temp = dcEdge(iEdge)
            dvEdge_temp = dvEdge(iEdge)
            do k = 1, maxLevelCell(iCell)
               r_tmp = dvEdge_temp * normalVelocity(k, iEdge) * invAreaC

               divergence(k, iCell) = divergence(k, iCell) - edgeSignOnC
               div_hu(k) = div_hu(k) - layerThicknessEdge(k, iEdge) * ed
               kineticEnergyCell(k, iCell) = kineticEnergyCell(k, iCell)
                                              + 0.25 * r_tmp * dcEdge_te
               ! Compute vertical velocity from the horizontal total tra
               div_huTransport(k) = div_huTransport(k) &
                                    - layerThicknessEdge(k, iEdge) * edg
                                    * dvEdge_temp * normalTransportVeloc
               ! Compute vertical velocity from the horizontal GM Bolus 
               div_huGMBolus(k) = div_huGMBolus(k) &
                                  - layerThicknessEdge(k, iEdge) * edgeS
                                  * normalGMBolusVelocity(k, iEdge) * in
            end do
         end do
         ! Vertical velocity at bottom (maxLevelCell(iCell)+1) is zero, 
         vertVelocityTop(maxLevelCell(iCell)+1, iCell) = 0.0_RKIND
         do k=maxLevelCell(iCell),1,-1
            vertVelocityTop(k,iCell) = vertVelocityTop(k+1,iCell) - div_
            vertTransportVelocityTop(k,iCell) = vertTransportVelocityTop
            vertGMBolusVelocityTop(k,iCell) = vertGMBolusVelocityTop(k+1
         end do
      end do
      !$omp end do

      deallocate(div_hu,div_huTransport,div_huGMBolus)

      nEdges = nEdgesArray( 2 )

      !$omp do schedule(runtime) private(eoe, i, k)
      do iEdge = 1, nEdges
         tangentialVelocity(:, iEdge) = 0.0_RKIND
         ! Compute v (tangential) velocities
         do i = 1, nEdgesOnEdge(iEdge)
            eoe = edgesOnEdge(i,iEdge)
            weightsOnEdge_temp = weightsOnEdge(i, iEdge)
            do k = 1, maxLevelEdgeTop(iEdge)
               tangentialVelocity(k,iEdge) = tangentialVelocity(k,iEdge)
                                              + weightsOnEdge_temp * nor
            end do
         end do
      end do
      !$omp end do

      nCells = nCellsArray( size(nCellsArray) )

      !
      ! Compute kinetic energy
      !
      if ( ke_vertex_flag == 1 ) then
         call mpas_pool_get_field(scratchPool, 'kineticEnergyVertex', ki
         call mpas_pool_get_field(scratchPool, 'kineticEnergyVertexOnCel
         call mpas_allocate_scratch_field(kineticEnergyVertexField, .tru
         call mpas_allocate_scratch_field(kineticEnergyVertexOnCellsFiel
         call mpas_threading_barrier()

         kineticEnergyVertex         => kineticEnergyVertexField % array
         kineticEnergyVertexOnCells  => kineticEnergyVertexOnCellsField 

         !$omp do schedule(runtime) private(i, iEdge, r_tmp, k)
         do iVertex = 1, nVertices
           kineticEnergyVertex(:, iVertex) = 0.0_RKIND
           do i = 1, vertexDegree
             iEdge = edgesOnVertex(i, iVertex)
             r_tmp = dcEdge(iEdge) * dvEdge(iEdge) * 0.25_RKIND / areaTr
             do k = 1, nVertLevels
               kineticEnergyVertex(k, iVertex) = kineticEnergyVertex(k, 
             end do
           end do
         end do
         !$omp end do

         !$omp do schedule(runtime) private(invAreaCell1, i, j, iVertex,
         do iCell = 1, nCells
           kineticEnergyVertexOnCells(:, iCell) = 0.0_RKIND
           invAreaCell1 = 1.0_RKIND / areaCell(iCell)
           do i = 1, nEdgesOnCell(iCell)
             j = kiteIndexOnCell(i, iCell)
             iVertex = verticesOnCell(i, iCell)
             do k = 1, nVertLevels
               kineticEnergyVertexOnCells(k, iCell) = kineticEnergyVerte
                                                    * kineticEnergyVerte
             end do
           end do
         end do
         !$omp end do

         !
         ! Compute kinetic energy in each cell by blending kineticEnergy
         !
         !$omp do schedule(runtime) private(k)
         do iCell = 1, nCells
            do k = 1, nVertLevels
               kineticEnergyCell(k,iCell) = 5.0_RKIND / 8.0_RKIND * kine
                                          * kineticEnergyVertexOnCells(k
            end do
         end do
         !$omp end do

         call mpas_threading_barrier()
         call mpas_deallocate_scratch_field(kineticEnergyVertexField, .t
         call mpas_deallocate_scratch_field(kineticEnergyVertexOnCellsFi
      end if

      !
      ! Compute normalized relative and planetary vorticity
      !
      call mpas_pool_get_field(scratchPool, 'normalizedRelativeVorticity
      call mpas_pool_get_field(scratchPool, 'normalizedPlanetaryVorticit
      call mpas_allocate_scratch_field(normalizedRelativeVorticityVertex
      call mpas_allocate_scratch_field(normalizedPlanetaryVorticityVerte
      call mpas_threading_barrier()

      normalizedPlanetaryVorticityVertex  => normalizedPlanetaryVorticit
      normalizedRelativeVorticityVertex  => normalizedRelativeVorticityV

      nVertices = nVerticesArray( 3 )

      !$omp do schedule(runtime) private(invAreaTri1, k, layerThicknessV
      do iVertex = 1, nVertices
         invAreaTri1 = 1.0_RKIND / areaTriangle(iVertex)
         do k = 1, maxLevelVertexBot(iVertex)
            layerThicknessVertex = 0.0_RKIND
            do i = 1, vertexDegree
               layerThicknessVertex = layerThicknessVertex + layerThickn
                                    * kiteAreasOnVertex(i,iVertex)
            end do
            layerThicknessVertex = layerThicknessVertex * invAreaTri1

            normalizedRelativeVorticityVertex(k,iVertex) = relativeVorti
            normalizedPlanetaryVorticityVertex(k,iVertex) = fVertex(iVer
         end do
      end do
      !$omp end do

      nEdges = nEdgesArray( 3 )

      !$omp do schedule(runtime) private(vertex1, vertex2, k)
      do iEdge = 1, nEdges
        normalizedRelativeVorticityEdge(:, iEdge) = 0.0_RKIND
        normalizedPlanetaryVorticityEdge(:, iEdge) = 0.0_RKIND
        vertex1 = verticesOnEdge(1, iEdge)
        vertex2 = verticesOnEdge(2, iEdge)
        do k = 1, maxLevelEdgeBot(iEdge)
          normalizedRelativeVorticityEdge(k, iEdge) = 0.5_RKIND * (norma
                                                    + normalizedRelative
          normalizedPlanetaryVorticityEdge(k, iEdge) = 0.5_RKIND * (norm
                                                     + normalizedPlaneta
        end do
      end do
      !$omp end do

      nCells = nCellsArray( 2 )

      !$omp do schedule(runtime) private(invAreaCell1, i, j, iVertex, k)
      do iCell = 1, nCells
        normalizedRelativeVorticityCell(:, iCell) = 0.0_RKIND
        invAreaCell1 = 1.0_RKIND / areaCell(iCell)

        do i = 1, nEdgesOnCell(iCell)
          j = kiteIndexOnCell(i, iCell)
          iVertex = verticesOnCell(i, iCell)
          do k = 1, maxLevelCell(iCell)
            normalizedRelativeVorticityCell(k, iCell) = normalizedRelati
              + kiteAreasOnVertex(j, iVertex) * normalizedRelativeVortic
          end do
        end do
      end do
      !$omp end do

      nCells = nCellsArray( size(nCellsArray) )
      nVertices = nVerticesArray( size(nVerticesArray) )
      nEdges = nCellsArray( size(nCellsArray) )

      ! Diagnostics required for the Anticipated Potential Vorticity Met
      if (config_apvm_scale_factor>1e-10) then

         call mpas_pool_get_field(scratchPool, 'vorticityGradientNormalC
         call mpas_pool_get_field(scratchPool, 'vorticityGradientTangent
         call mpas_allocate_scratch_field(vorticityGradientNormalCompone
         call mpas_allocate_scratch_field(vorticityGradientTangentialCom
         call mpas_threading_barrier()

         vorticityGradientNormalComponent => vorticityGradientNormalComp
         vorticityGradientTangentialComponent => vorticityGradientTangen

         nEdges = nEdgesArray( 2 )

         !$omp do schedule(runtime) private(cell1, cell2, vertex1, verte
         do iEdge = 1,nEdges
            cell1 = cellsOnEdge(1, iEdge)
            cell2 = cellsOnEdge(2, iEdge)
            vertex1 = verticesOnedge(1, iEdge)
            vertex2 = verticesOnedge(2, iEdge)

            invLength = 1.0_RKIND / dcEdge(iEdge)
            ! Compute gradient of PV in normal direction
            !   ( this computes the gradient for all edges bounding real
            do k=1,maxLevelEdgeTop(iEdge)
               vorticityGradientNormalComponent(k,iEdge) = &
                  (normalizedRelativeVorticityCell(k,cell2) - normalized
            enddo

            invLength = 1.0_RKIND / dvEdge(iEdge)
            ! Compute gradient of PV in the tangent direction
            !   ( this computes the gradient at all edges bounding real 
            do k = 1,maxLevelEdgeBot(iEdge)
              vorticityGradientTangentialComponent(k,iEdge) = &
                 (normalizedRelativeVorticityVertex(k,vertex2) - normali
            enddo

         enddo
         !$omp end do

         !
         ! Modify PV edge with upstream bias.
         !
         !$omp do schedule(runtime) private(k)
         do iEdge = 1,nEdges
            do k = 1,maxLevelEdgeBot(iEdge)
              normalizedRelativeVorticityEdge(k,iEdge) = normalizedRelat
                - config_apvm_scale_factor * dt * &
                    (  normalVelocity(k,iEdge)     * vorticityGradientNo
                     + tangentialVelocity(k,iEdge) * vorticityGradientTa
            enddo
         enddo
         !$omp end do

         call mpas_threading_barrier()
         call mpas_deallocate_scratch_field(vorticityGradientNormalCompo
         call mpas_deallocate_scratch_field(vorticityGradientTangentialC

      endif

      call mpas_threading_barrier()
      call mpas_deallocate_scratch_field(normalizedRelativeVorticityVert
      call mpas_deallocate_scratch_field(normalizedPlanetaryVorticityVer

      !
      ! equation of state
      !

      ! Only need densities on 0, 1, and 2 halo cells
      nCells = nCellsArray( 3 )

      ! compute in-place density
      if (config_pressure_gradient_type.eq.'Jacobian_from_TS') then
         ! only compute EOS derivatives if needed.
         call mpas_pool_get_array(diagnosticsPool, 'inSituThermalExpansi
         call mpas_pool_get_array(diagnosticsPool, 'inSituSalineContract
         call ocn_equation_of_state_density(statePool, diagnosticsPool, 
                                            nCells, 0, 'relative', densi
                                            inSituThermalExpansionCoeff,
                                            timeLevelIn=timeLevel)
      else
         call ocn_equation_of_state_density(statePool, diagnosticsPool, 
                                            nCells, 0, 'relative', densi
                                            timeLevelIn=timeLevel)
      endif
      call mpas_threading_barrier()

      ! compute potentialDensity, the density displaced adiabatically to
      call ocn_equation_of_state_density(statePool, diagnosticsPool, mes
                                         nCells, 1, 'absolute', potentia
                                         err, timeLevelIn=timeLevel)

      ! compute displacedDensity, density displaced adiabatically to the
      ! That is, layer k has been displaced to the depth of layer k+1.
      call ocn_equation_of_state_density(statePool, diagnosticsPool, mes
                                         nCells, 1, 'relative', displace
                                         err, timeLevelIn=timeLevel)
      call mpas_threading_barrier()

      !
      ! Pressure
      ! This section must be placed in the code after computing the dens
      !
      nCells = nCellsArray( size(nCellsArray) )
      if (config_pressure_gradient_type.eq.'MontgomeryPotential') then

        ! use Montgomery Potential when layers are isopycnal.
        ! However, one may use 'pressure_and_zmid' when layers are isopy
        ! Compute pressure at top of each layer, and then Montgomery Pot

        allocate(pTop(nVertLevels))

        !$omp do schedule(runtime) private(k)
        do iCell = 1, nCells

           ! assume atmospheric pressure at the surface is zero for now.
           pTop(1) = 0.0_RKIND
           ! At top layer it is g*SSH, where SSH may be off by a
           ! constant (ie, bottomDepth can be relative to top or bottom)
           montgomeryPotential(1,iCell) = gravity &
              * (bottomDepth(iCell) + sum(layerThickness(1:nVertLevels,i

           do k = 2, nVertLevels
              pTop(k) = pTop(k-1) + density(k-1,iCell)*gravity* layerThi

              ! from delta M = p delta / density
              montgomeryPotential(k,iCell) = montgomeryPotential(k-1,iCe
                 + pTop(k)*(1.0_RKIND/density(k,iCell) - 1.0_RKIND/densi
           end do

        end do
        !$omp end do

        deallocate(pTop)

      else

        !$omp do schedule(runtime) private(k)
        do iCell = 1, nCells
           ! Pressure for generalized coordinates.
           ! Pressure at top surface may be due to atmospheric pressure
           ! or an ice-shelf depression.
           pressure(1,iCell) = atmosphericPressure(iCell) + seaIcePressu
           if ( associated(frazilSurfacePressure) ) pressure(1,iCell) = 
           if ( associated(landIcePressure) ) pressure(1,iCell) = pressu
           pressure(1,iCell) = pressure(1,iCell) + density(1,iCell)*grav

           do k = 2, maxLevelCell(iCell)
              pressure(k,iCell) = pressure(k-1,iCell)  &
                + 0.5_RKIND*gravity*(  density(k-1,iCell)*layerThickness
                               + density(k  ,iCell)*layerThickness(k  ,i
           end do

           ! Compute zMid, the z-coordinate of the middle of the layer.
           ! Compute zTop, the z-coordinate of the top of the layer.
           ! Note the negative sign, since bottomDepth is positive
           ! and z-coordinates are negative below the surface.
           k = maxLevelCell(iCell)
           zMid(k:nVertLevels,iCell) = -bottomDepth(iCell) + 0.5_RKIND*l
           zTop(k:nVertLevels,iCell) = -bottomDepth(iCell) +     layerTh

           do k = maxLevelCell(iCell)-1, 1, -1
              zMid(k,iCell) = zMid(k+1,iCell)  &
                + 0.5_RKIND*(  layerThickness(k+1,iCell) &
                       + layerThickness(k  ,iCell))
              zTop(k,iCell) = zTop(k+1,iCell)  &
                       + layerThickness(k  ,iCell)
           end do

           ! copy zTop(1,iCell) into sea-surface height array
           ssh(iCell) = zTop(1,iCell)

        end do
        !$omp end do

      endif

      nCells = nCellsArray( 3 )

      !
      ! Brunt-Vaisala frequency (this has units of s^{-2})
      !
      coef = -gravity / rho_sw
      !$omp do schedule(runtime) private(k)
      do iCell = 1, nCells
         BruntVaisalaFreqTop(1,iCell) = 0.0_RKIND
         do k = 2, maxLevelCell(iCell)
            BruntVaisalaFreqTop(k,iCell) = coef * (displacedDensity(k-1,
              / (zMid(k-1,iCell) - zMid(k,iCell))
          end do
      end do
      !$omp end do

      !
      ! Gradient Richardson number
      !

      !$omp do schedule(runtime) private(invAreaCell1, k, shearSquared, 
      do iCell=1,nCells
         RiTopOfCell(:,iCell) = 100.0_RKIND
         invAreaCell1 = 1.0_RKIND / areaCell(iCell)
         do k=2,maxLevelCell(iCell)
           shearSquared = 0.0_RKIND
           do i = 1, nEdgesOnCell(iCell)
             iEdge = edgesOnCell(i, iCell)
             factor = 0.5_RKIND * dcEdge(iEdge) * dvEdge(iEdge) * invAre
             delU2 = (normalVelocity(k-1,iEdge) - normalVelocity(k,iEdge
             shearSquared = shearSquared + factor * delU2
           enddo
           shearMean = sqrt(shearSquared)
           shearMean = shearMean / (zMid(k-1,iCell) - zMid(k,iCell))
           RiTopOfCell(k,iCell) = BruntVaisalaFreqTop(k,iCell) / (shearM
          end do
          RiTopOfCell(1,iCell) = RiTopOfCell(2,iCell)
      end do
      !$omp end do

      !
      ! extrapolate tracer values to ocean surface
      ! this eventually be a modelled process
      ! at present, just copy k=1 tracer values onto surface values
      ! field will be updated below is better approximations are availab

!TDR need to consider how to handle tracersSurfaceValues
      !$omp do schedule(runtime)
      do iCell = 1, nCells
         tracersSurfaceValue(:, iCell) = activeTracers(:,1, iCell)
      end do
      !$omp end do

      !$omp do schedule(runtime)
      do iEdge = 1, nEdges
         normalVelocitySurfaceLayer(iEdge) = normalVelocity(1, iEdge)
      end do
      !$omp end do

      !
      ! average tracer values over the ocean surface layer
      ! the ocean surface layer is generally assumed to be about 0.1 of 
      if(config_use_cvmix_kpp) then

        nCells = nCellsArray( 1 )

        !$omp do schedule(runtime) private(surfaceLayerDepth, sumSurface
        do iCell=1,nCells
          surfaceLayerDepth = config_cvmix_kpp_surface_layer_averaging
          sumSurfaceLayer=0.0_RKIND
          tracersSurfaceLayerValue(:,iCell) = 0.0_RKIND
          indexSurfaceLayerDepth(iCell) = -9.e30
          do k=1,maxLevelCell(iCell)
           sumSurfaceLayer = sumSurfaceLayer + layerThickness(k,iCell)
           rSurfaceLayer = maxLevelCell(iCell)
           if(sumSurfaceLayer.gt.surfaceLayerDepth) then
             sumSurfaceLayer = sumSurfaceLayer - layerThickness(k,iCell)
             rSurfaceLayer = int(k-1) + (surfaceLayerDepth-sumSurfaceLay
             indexSurfaceLayerDepth(iCell) = rSurfaceLayer
             exit
           endif
          end do
          tracersSurfaceLayerValue(:, iCell) = 0.0_RKIND
          do k=1,int(rSurfaceLayer)
            tracersSurfaceLayerValue(:,iCell) = tracersSurfaceLayerValue
                                              * layerThickness(k,iCell)
          enddo
          k=min( int(rSurfaceLayer)+1, maxLevelCell(iCell) )
          tracersSurfaceLayerValue(:,iCell) = (tracersSurfaceLayerValue(
                                            * activeTracers(:,k,iCell) *
        enddo
        !$omp end do

        nEdges = nEdgesArray( 1 )

        !
        ! average normal velocity values over the ocean surface layer
        ! the ocean surface layer is generally assumed to be about 0.1 o
        !

        !$omp do schedule(runtime) private(cell1, cell2, surfaceLayerDep
        do iEdge=1,nEdges
          normalVelocitySurfaceLayer(iEdge) = 0.0_RKIND
          cell1=cellsOnEdge(1,iEdge)
          cell2=cellsOnEdge(2,iEdge)
          surfaceLayerDepth = config_cvmix_kpp_surface_layer_averaging
          sumSurfaceLayer=0.0_RKIND
          rSurfaceLayer = min(1, maxLevelEdgeTop(iEdge))
          do k=1,maxLevelEdgeTop(iEdge)
           rSurfaceLayer = k
           sumSurfaceLayer = sumSurfaceLayer + layerThicknessEdge(k,iEdg
           if(sumSurfaceLayer.gt.surfaceLayerDepth) then
             sumSurfaceLayer = sumSurfaceLayer - layerThicknessEdge(k,iE
             rSurfaceLayer = int(k-1) + (surfaceLayerDepth-sumSurfaceLay
             exit
           endif
          end do
          normalVelocitySurfaceLayer(iEdge) = 0.0_RKIND
          do k=1,int(rSurfaceLayer)
            normalVelocitySurfaceLayer(iEdge) = normalVelocitySurfaceLay
                                              * layerThicknessEdge(k,iEd
          enddo
          k=int(rSurfaceLayer)+1
          if(k.le.maxLevelEdgeTop(iEdge)) then
            normalVelocitySurfaceLayer(iEdge) = (normalVelocitySurfaceLa
                                              * normalVelocity(k,iEdge) 
          end if
        enddo
        !$omp end do

      endif

      nCells = nCellsArray( 2 )

      ! compute the attenuation coefficient for surface fluxes
      !$omp do schedule(runtime)
      do iCell = 1, nCells
         surfaceFluxAttenuationCoefficient(iCell) = config_flux_attenuat
         surfaceFluxAttenuationCoefficientRunoff(iCell) = config_flux_at
      end do
      !$omp end do

      !
      !  compute fields needed to compute land-ice fluxes, either in the
      call ocn_compute_land_ice_flux_input_fields(meshPool, statePool, f
                                         diagnosticsPool, timeLevel)

      nCells = nCellsArray( 2 )
      !$omp do schedule(runtime)
      do iCell = 1, nCells
         pressureAdjustedSSH(iCell) = ssh(iCell) + ( seaIcePressure(iCel
      end do
      !$omp end do

      if(associated(landIceDraft)) then
         !$omp do schedule(runtime)
         do iCell = 1, nCells
            ! subtract the land ice draft from the SSH so sea ice doesn'
            ! toward land ice
            pressureAdjustedSSH(iCell) = pressureAdjustedSSH(iCell) - la
         end do
         !$omp end do
      end if

      nEdges = nEdgesArray( 2 )

      !$omp do schedule(runtime) private(cell1, cell2)
      do iEdge = 1, nEdges
         cell1 = cellsOnEdge(1, iEdge)
         cell2 = cellsOnEdge(2, iEdge)

         gradSSH(iEdge) = edgeMask(1, iEdge) * ( pressureAdjustedSSH(cel
      end do
      !$omp end do

      call mpas_threading_barrier()

      call mpas_deallocate_scratch_field(normalizedRelativeVorticityVert
      call mpas_deallocate_scratch_field(normalizedPlanetaryVorticityVer
      call mpas_timer_stop('diagnostic solve')

   end subroutine ocn_diagnostic_solve!}}}

!***********************************************************************
!
!  routine ocn_vert_transport_velocity_top
!
!> \brief   Computes vertical transport
!> \author  Mark Petersen
!> \date    August 2013
!> \details
!>  This routine computes the vertical transport through the top of each
!>  cell.
!
!-----------------------------------------------------------------------
   subroutine ocn_vert_transport_velocity_top(meshPool, verticalMeshPool
     normalVelocity, oldSSH, dt, vertAleTransportTop, err, newHighFreqTh

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         meshPool           !< Input: horizonal mesh information

      type (mpas_pool_type), intent(in) :: &
         verticalMeshPool   !< Input: vertical mesh information

      type (mpas_pool_type), intent(in) :: scratchPool !< Input: scratch

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         oldLayerThickness    !< Input: layer thickness at old time

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         layerThicknessEdge     !< Input: layerThickness interpolated to

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         normalVelocity     !< Input: transport

      real (kind=RKIND), dimension(:), intent(in) :: &
         oldSSH     !< Input: sea surface height at old time

      real (kind=RKIND), dimension(:,:), intent(in), optional :: &
         newHighFreqThickness   !< Input: high frequency thickness.  Alt

      real (kind=RKIND), intent(in) :: &
         dt     !< Input: time step

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(out) :: &
         vertAleTransportTop     !< Output: vertical transport at top of

      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer :: iEdge, iCell, k, i, nCells
      integer, pointer :: nVertLevels
      integer, dimension(:), pointer :: nCellsArray
      integer, dimension(:), pointer :: nEdgesOnCell, nEdgesOnEdge, &
        maxLevelCell, maxLevelEdgeBot
      integer, dimension(:,:), pointer :: edgesOnCell, edgeSignOnCell

      real (kind=RKIND) :: flux, invAreaCell, div_hu_btr
      real (kind=RKIND), dimension(:), pointer :: dvEdge, areaCell
      real (kind=RKIND), dimension(:), pointer :: &
         projectedSSH       !> projected SSH at new time
      type (field1DReal), pointer :: projectedSSHField
      real (kind=RKIND), dimension(:,:), pointer :: &
         ALE_Thickness, & !> ALE thickness at new time
         div_hu           !> divergence of (thickness*velocity)
      type (field2DReal), pointer :: ALE_ThicknessField, div_huField

      character (len=StrKIND), pointer :: config_vert_coord_movement

      err = 0

      call mpas_pool_get_config(ocnConfigs, 'config_vert_coord_movement'

      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'edgeSignOnCell', edgeSignOnCel
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_array(meshPool, 'maxLevelEdgeBot', maxLevelEdge
      call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)

      if (config_vert_coord_movement.eq.'impermeable_interfaces') then
        vertAleTransportTop=0.0_RKIND
        return
      end if

      ! Only need to compute over 0 and 1 halos
      nCells = nCellsArray( 2 )

      call mpas_pool_get_field(scratchPool, 'div_hu', div_huField)
      call mpas_pool_get_field(scratchPool, 'projectedSSH', projectedSSH
      call mpas_pool_get_field(scratchPool, 'ALE_Thickness', ALE_Thickne
      call mpas_allocate_scratch_field(div_huField, .true.)
      call mpas_allocate_scratch_field(projectedSSHField, .true.)
      call mpas_allocate_scratch_field(ALE_ThicknessField, .true.)

      call mpas_threading_barrier()

      div_hu => div_huField % array
      projectedSSH => projectedSSHField % array
      ALE_Thickness => ALE_ThicknessField % array

      !
      ! thickness-weighted divergence and barotropic divergence
      !
      ! See Ringler et al. (2010) jcp paper, eqn 19, 21, and fig. 3.
      !$omp do schedule(runtime) private(invAreaCell, i, iEdge, k, flux,
      do iCell = 1, nCells
         div_hu(:,iCell) = 0.0_RKIND
         div_hu_btr = 0.0_RKIND
         invAreaCell = 1.0_RKIND / areaCell(iCell)
         do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)

            do k = 1, maxLevelEdgeBot(iEdge)
               flux = layerThicknessEdge(k, iEdge) * normalVelocity(k, i
                    * invAreaCell
               div_hu(k,iCell) = div_hu(k,iCell) - flux
               div_hu_btr = div_hu_btr - flux
            end do
         end do
         projectedSSH(iCell) = oldSSH(iCell) - dt*div_hu_btr
      end do
      !$omp end do

      !
      ! Compute desired thickness at new time
      !
      if (present(newHighFreqThickness)) then
        call ocn_ALE_thickness(meshPool, verticalMeshPool, projectedSSH,
      else
        call ocn_ALE_thickness(meshPool, verticalMeshPool, projectedSSH,
      endif

      call mpas_threading_barrier()

      !
      ! Vertical transport through layer interfaces
      !
      ! Vertical transport through layer interface at top and bottom is 
      ! Here we are using solving the continuity equation for vertAleTra
      ! and using ALE_Thickness for thickness at the new time.

      !$omp do schedule(runtime) private(k)
      do iCell = 1,nCells
         vertAleTransportTop(1,iCell) = 0.0_RKIND
         vertAleTransportTop(maxLevelCell(iCell)+1,iCell) = 0.0_RKIND
         do k = maxLevelCell(iCell),2,-1
            vertAleTransportTop(k,iCell) = vertAleTransportTop(k+1,iCell
              - (ALE_Thickness(k,iCell) - oldLayerThickness(k,iCell))/dt
         end do
      end do
      !$omp end do

      call mpas_threading_barrier()
      call mpas_deallocate_scratch_field(div_huField, .true.)
      call mpas_deallocate_scratch_field(projectedSSHField, .true.)
      call mpas_deallocate_scratch_field(ALE_ThicknessField, .true.)

   end subroutine ocn_vert_transport_velocity_top!}}}

!***********************************************************************
!
!  routine ocn_fuperp
!
!> \brief   Computes f u_perp
!> \author  Mark Petersen
!> \date    23 September 2011
!> \details
!>  This routine computes f u_perp for the ocean
!
!-----------------------------------------------------------------------

   subroutine ocn_fuperp(statePool, meshPool, timeLevelIn)!{{{

      type (mpas_pool_type), intent(inout) :: statePool !< Input/Output:
      type (mpas_pool_type), intent(in) :: meshPool !< Input: mesh infor
      integer, intent(in), optional :: timeLevelIn !< Input: Input time 

      integer :: iEdge, cell1, cell2, eoe, i, j, k
      integer, pointer :: nEdgesSolve
      real (kind=RKIND), dimension(:), pointer :: fEdge
      real (kind=RKIND), dimension(:,:), pointer :: weightsOnEdge, norma
      type (dm_info) :: dminfo

      integer, dimension(:), pointer :: maxLevelEdgeTop, nEdgesOnEdge
      integer, dimension(:,:), pointer :: cellsOnEdge, edgesOnEdge

      integer :: timeLevel

      if (present(timeLevelIn)) then
         timeLevel = timeLevelIn
      else
         timeLevel = 1
      end if

      call mpas_timer_start("ocn_fuperp")
      call mpas_threading_barrier()

      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci
      call mpas_pool_get_array(statePool, 'normalBaroclinicVelocity', no

      call mpas_pool_get_array(meshPool, 'weightsOnEdge', weightsOnEdge)
      call mpas_pool_get_array(meshPool, 'fEdge', fEdge)
      call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelEdge
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'nEdgesOnEdge', nEdgesOnEdge)
      call mpas_pool_get_array(meshPool, 'edgesOnEdge', edgesOnEdge)

      call mpas_pool_get_array(meshPool, 'fEdge', fEdge)

      call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolve)

      !DWJ: ADD OMP (Only needed for split explicit)

      !
      ! Put f*normalBaroclinicVelocity^{perp} in u as a work variable
      !
      !$omp do schedule(runtime) private(cell1, cell2, k, eoe)
      do iEdge = 1, nEdgesSolve
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)

         do k = 1, maxLevelEdgeTop(iEdge)

            normalVelocity(k,iEdge) = 0.0_RKIND
            do j = 1,nEdgesOnEdge(iEdge)
               eoe = edgesOnEdge(j,iEdge)
               normalVelocity(k,iEdge) = normalVelocity(k,iEdge) + weigh
                                       * fEdge(eoe)
            end do
         end do
      end do
      !$omp end do

      call mpas_threading_barrier()
      call mpas_timer_stop("ocn_fuperp")

   end subroutine ocn_fuperp!}}}

!***********************************************************************
!
!  routine ocn_filter_btr_mode_vel
!
!> \brief   filters barotropic mode out of the velocity variable.
!> \author  Mark Petersen
!> \date    23 September 2011
!> \details
!>  This routine filters barotropic mode out of the velocity variable.
!
!-----------------------------------------------------------------------
   subroutine ocn_filter_btr_mode_vel(statePool, diagnosticsPool, meshPo

      type (mpas_pool_type), intent(inout) :: statePool !< Input/Output:
      type (mpas_pool_type), intent(in) :: diagnosticsPool !< Input: Dia
      type (mpas_pool_type), intent(in) :: meshPool !< Input: Mesh infor
      integer, intent(in), optional :: timeLevelIn !< Input: Time level 

      integer :: iEdge, k
      integer, pointer :: nEdges
      real (kind=RKIND) :: vertSum, normalThicknessFluxSum, thicknessSum
      real (kind=RKIND), dimension(:,:), pointer :: layerThicknessEdge, 
      integer, dimension(:), pointer :: maxLevelEdgeTop

      integer :: timeLevel

      call mpas_timer_start("ocn_filter_btr_mode_vel")

      if (present(timeLevelIn)) then
         timeLevel = timeLevelIn
      else
         timeLevel = 1
      end if

      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci

      call mpas_pool_get_array(diagnosticsPool, 'layerThicknessEdge', la

      call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelEdge

      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)

      !$omp do schedule(runtime) private(normalThicknessFluxSum, thickne
      do iEdge = 1, nEdges

        ! thicknessSum is initialized outside the loop because on land b
        ! maxLevelEdgeTop=0, but I want to initialize thicknessSum with 
        ! nonzero value to avoid a NaN.
        normalThicknessFluxSum = layerThicknessEdge(1,iEdge) * normalVel
        thicknessSum  = layerThicknessEdge(1,iEdge)

        do k = 2, maxLevelEdgeTop(iEdge)
          normalThicknessFluxSum = normalThicknessFluxSum + layerThickne
          thicknessSum  =  thicknessSum + layerThicknessEdge(k,iEdge)
        enddo

        vertSum = normalThicknessFluxSum/thicknessSum
        do k = 1, maxLevelEdgeTop(iEdge)
          normalVelocity(k,iEdge) = normalVelocity(k,iEdge) - vertSum
        enddo
      enddo ! iEdge
      !$omp end do

      call mpas_threading_barrier()

      call mpas_timer_stop("ocn_filter_btr_mode_vel")

   end subroutine ocn_filter_btr_mode_vel!}}}

!***********************************************************************
!
!  routine ocn_filter_btr_mode_tend_vel
!
!> \brief   ocn_filters barotropic mode out of the velocity tendency
!> \author  Mark Petersen
!> \date    23 September 2011
!> \details
!>  This routine filters barotropic mode out of the velocity tendency.
!
!-----------------------------------------------------------------------
   subroutine ocn_filter_btr_mode_tend_vel(tendPool, statePool, diagnost

      type (mpas_pool_type), intent(inout) :: tendPool !< Input/Output: 
      type (mpas_pool_type), intent(in) :: statePool !< Input: State inf
      type (mpas_pool_type), intent(in) :: diagnosticsPool !< Input: Dia
      type (mpas_pool_type), intent(in) :: meshPool !< Input: Mesh infor
      integer, intent(in), optional :: timeLevelIn !< Input: Time level 

      integer :: iEdge, k
      integer, pointer :: nEdges
      real (kind=RKIND) :: vertSum, normalThicknessFluxSum, thicknessSum
      real (kind=RKIND), dimension(:,:), pointer :: layerThicknessEdge, 

      integer, dimension(:), pointer :: maxLevelEdgeTop

      integer :: timeLevel

      call mpas_timer_start("ocn_filter_btr_mode_tend_vel")

      if (present(timeLevelIn)) then
         timeLevel = timeLevelIn
      else
         timeLevel = 1
      end if

      call mpas_pool_get_array(tendPool, 'normalVelocity', tend_normalVe

      call mpas_pool_get_array(diagnosticsPool, 'layerThicknessEdge', la

      call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelEdge

      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)

      !$omp do schedule(runtime) private(normalThicknessFluxSum, thickne
      do iEdge = 1, nEdges

        ! thicknessSum is initialized outside the loop because on land b
        ! maxLevelEdgeTop=0, but I want to initialize thicknessSum with 
        ! nonzero value to avoid a NaN.
        normalThicknessFluxSum = layerThicknessEdge(1,iEdge) * tend_norm
        thicknessSum  = layerThicknessEdge(1,iEdge)

        do k = 2, maxLevelEdgeTop(iEdge)
          normalThicknessFluxSum = normalThicknessFluxSum + layerThickne
          thicknessSum  =  thicknessSum + layerThicknessEdge(k,iEdge)
        enddo

        vertSum = normalThicknessFluxSum / thicknessSum
        do k = 1, maxLevelEdgeTop(iEdge)
          tend_normalVelocity(k,iEdge) = tend_normalVelocity(k,iEdge) - 
        enddo
      enddo ! iEdge
      !$omp end do

      call mpas_timer_stop("ocn_filter_btr_mode_tend_vel")

   end subroutine ocn_filter_btr_mode_tend_vel!}}}

!***********************************************************************
!
!  routine ocn_diagnostics_init
!
!> \brief   Initializes flags used within diagnostics routines.
!> \author  Mark Petersen
!> \date    4 November 2011
!> \details
!>  This routine initializes flags related to quantities computed within
!>  other diagnostics routines.
!
!-----------------------------------------------------------------------
   subroutine ocn_diagnostics_init(err)!{{{
      integer, intent(out) :: err !< Output: Error flag

      logical, pointer :: config_include_KE_vertex
      character (len=StrKIND), pointer :: config_time_integrator

      err = 0

      call mpas_pool_get_config(ocnConfigs, 'config_include_KE_vertex', 
      call mpas_pool_get_config(ocnConfigs, 'config_time_integrator', co

      if(config_include_KE_vertex) then
         ke_vertex_flag = 1
         ke_cell_flag = 0
      else
         ke_vertex_flag = 0
         ke_cell_flag = 1
      endif

      if (trim(config_time_integrator) == 'RK4') then
         ! For RK4, PV includes f: PV = (eta+f)/h.
         fCoef = 1
      elseif (trim(config_time_integrator) == 'split_explicit' &
        .or.trim(config_time_integrator) == 'unsplit_explicit') then
          ! For split explicit, PV is eta/h because the Coriolis term
          ! is added separately to the momentum tendencies.
          fCoef = 0
      end if

    end subroutine ocn_diagnostics_init!}}}

!***********************************************************************
!
!  routine ocn_compute_KPP_input_fields
!
!> \brief
!>    Compute fields necessary to drive the CVMix KPP module
!> \author  Todd Ringler
!> \date    20 August 2013
!> \details
!>    CVMix/KPP requires the following fields as intent(in):
!>       surfaceBuoyancyForcing
!>       surfaceFrictionVelocity
!>       bulkRichardsonNumberBuoy
!>       bulkRichardsonNumberShear
!>
!
!-----------------------------------------------------------------------

    subroutine ocn_compute_KPP_input_fields(statePool, forcingPool, mesh

      type (mpas_pool_type), intent(in) :: statePool !< Input/Output: St
      type (mpas_pool_type), intent(in) :: forcingPool !< Input: Forcing
      type (mpas_pool_type), intent(in) :: meshPool !< Input: Mesh infor
      type (mpas_pool_type), intent(inout) :: diagnosticsPool !< Diagnos
      type (mpas_pool_type), intent(in) :: scratchPool !< Input: scratch
      integer, intent(in), optional :: timeLevelIn

      ! pool pointers
      type (mpas_pool_type), pointer :: tracersSurfaceFluxPool
      type (mpas_pool_type), pointer :: tracersPool

      ! scalars
      integer :: nCells
      integer, pointer :: nVertLevels
      integer, dimension(:), pointer :: nCellsArray

      ! integer pointers
      integer, dimension(:), pointer :: maxLevelCell, nEdgesOnCell
      integer, dimension(:,:), pointer :: edgesOnCell

      ! real pointers
      real (kind=RKIND), dimension(:), pointer :: dcEdge, dvEdge, areaCe
      real (kind=RKIND), dimension(:), pointer :: penetrativeTemperature
           surfaceBuoyancyForcing, surfaceFrictionVelocity, penetrativeT
           normalVelocitySurfaceLayer, surfaceThicknessFluxRunoff
      real (kind=RKIND), pointer :: config_flux_attenuation_coefficient,

      real (kind=RKIND), dimension(:), pointer :: surfaceStress, surface
      real (kind=RKIND), dimension(:,:), pointer ::  &
           layerThickness, zMid, zTop, densitySurfaceDisplaced, density,
           normalVelocity, activeTracersSurfaceFlux, thermalExpansionCoe
           activeTracersSurfaceFluxRunoff, nonLocalSurfaceTracerFlux

      real (kind=RKIND), dimension(:), pointer :: &
           indexSurfaceLayerDepth

      real (kind=RKIND), dimension(:,:,:), pointer :: &
           activeTracers

      real (kind=RKIND), dimension(:,:), pointer ::  &
           bulkRichardsonNumberBuoy, bulkRichardsonNumberShear

      ! local
      integer :: iCell, iEdge, i, k, err, timeLevel
      integer, pointer :: indexTempFlux, indexSaltFlux
      real (kind=RKIND) :: numerator, denominator, turbulentVelocitySqua
      real (kind=RKIND) :: factor, deltaVelocitySquared, delU2, invAreaC

      type (field2DReal), pointer :: densitySurfaceDisplacedField, therm

      call mpas_timer_start('KPP input fields')

      if (present(timeLevelIn)) then
         timeLevel = timeLevelIn
      else
         timeLevel = 1
      end if

      call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceFlux', trac
      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
      call mpas_pool_get_config(ocnConfigs, 'config_flux_attenuation_coe
      call mpas_pool_get_config(ocnConfigs, 'config_flux_attenuation_coe
              config_flux_attenuation_coefficient_runoff)
      ! set the parameter turbulentVelocitySquared
      turbulentVelocitySquared = 0.001_RKIND

      ! set scalar values
      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_temper
      call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_salini

      ! set pointers into state, mesh, diagnostics and scratch
      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci
      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne

      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
      call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
      call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)

      call mpas_pool_get_array(diagnosticsPool, 'zMid', zMid)
      call mpas_pool_get_array(diagnosticsPool, 'zTop', zTop)
      call mpas_pool_get_array(diagnosticsPool, 'density', density)
      call mpas_pool_get_array(diagnosticsPool, 'surfaceFrictionVelocity
      call mpas_pool_get_array(diagnosticsPool, 'penetrativeTemperatureF
      call mpas_pool_get_array(diagnosticsPool, 'indexSurfaceLayerDepth'
      call mpas_pool_get_array(diagnosticsPool, 'surfaceBuoyancyForcing'
      call mpas_pool_get_array(diagnosticsPool, 'normalVelocitySurfaceLa
      call mpas_pool_get_array(tracersSurfaceFluxPool, 'nonLocalSurfaceT

      call mpas_pool_get_array(forcingPool, 'surfaceThicknessFlux', surf
      call mpas_pool_get_array(forcingPool, 'surfaceThicknessFluxRunoff'
      call mpas_pool_get_array(forcingPool, 'penetrativeTemperatureFlux'
      call mpas_pool_get_array(forcingPool, 'surfaceStress', surfaceStre
      call mpas_pool_get_array(forcingPool, 'surfaceStressMagnitude', su

      call mpas_pool_get_array(tracersPool, 'activeTracers', activeTrace
      call mpas_pool_get_array(tracersSurfaceFluxPool, 'activeTracersSur
      call mpas_pool_get_array(tracersSurfaceFluxPool, 'activeTracersSur
      ! allocate scratch space displaced density computation
      call mpas_pool_get_field(scratchPool, 'densitySurfaceDisplaced', d
      call mpas_pool_get_field(scratchPool, 'thermalExpansionCoeff', the
      call mpas_pool_get_field(scratchPool, 'salineContractionCoeff', sa
      call mpas_allocate_scratch_field(densitySurfaceDisplacedField, .tr
      call mpas_allocate_scratch_field(thermalExpansionCoeffField, .true
      call mpas_allocate_scratch_field(salineContractionCoeffField, .tru
      call mpas_threading_barrier()

      densitySurfaceDisplaced => densitySurfaceDisplacedField % array
      thermalExpansionCoeff => thermalExpansionCoeffField % array
      salineContractionCoeff => salineContractionCoeffField % array

      ! Only need to compute over the 0 and 1 halos
      nCells = nCellsArray( 3 )

      ! compute EOS by displacing SST/SSS to every vertical layer in col
      call ocn_equation_of_state_density(statePool, diagnosticsPool, mes
                                         densitySurfaceDisplaced, err, t
                                         timeLevel)

      !$omp do schedule(runtime) private(invAreaCell, deltaVelocitySquar
      !$omp                              fracAbsorbedRunoff)
      do iCell = 1, nCells
       invAreaCell = 1.0_RKIND / areaCell(iCell)

       ! compute surface buoyancy forcing based on surface fluxes of mas
       !                                (frazil to be added later)
       ! since this computation is confusing, variables, units and sign 
       ! everything below should be consistent with that specified in Re
       ! everything below should be consistent with the CVMix/KPP docume
       !           https://www.dropbox.com/s/6hqgc0rsoa828nf/cvmix_20aug
       !
       !    surfaceThicknessFlux: surface mass flux, m/s, positive into 
       !    activeTracersSurfaceFlux(indexTempFlux): non-penetrative tem
       !    penetrativeTemperatureFlux: penetrative surface temperature 
       !    activeTracersSurfaceFlux(indexSaltFlux): salinity flux, PSU 
       !    penetrativeTemperatureFluxOBL: penetrative temperature flux 
       !
       ! note: the following fields used the CVMix/KPP computation of bu
       !    1. Tm: temperature associated with surfaceThicknessFlux, C  
       !    2. Sm: salinity associated with surfaceThicknessFlux, PSU (h
       !           salinity flux in activeTracersSurfaceFlux array)
       !

       ! Compute fraction of thickness flux that is in the top model lay
       fracAbsorbed = 1.0_RKIND - exp( max(-layerThickness(1, iCell) / c
       fracAbsorbedRunoff = 1.0_RKIND - exp( max(-layerThickness(1, iCel
                            -100.0_RKIND) )
       ! Store the total tracer flux below in nonLocalSurfaceTemperature
       ! transport code.  This includes tracer forcing due to thickness

       nonLocalSurfaceTracerFlux(indexTempFlux, iCell) = activeTracersSu
               + penetrativeTemperatureFlux(iCell) - penetrativeTemperat
               surfaceThicknessFlux(iCell) * activeTracers(indexTempFlux
               activeTracersSurfaceFluxRunoff(indexTempFlux,iCell) * fra

       nonLocalSurfaceTracerFlux(indexSaltFlux,iCell) = activeTracersSur
               - fracAbsorbed * surfaceThicknessFlux(iCell) * activeTrac

       surfaceBuoyancyForcing(iCell) =  thermalExpansionCoeff (1,iCell) 
              * nonLocalSurfaceTracerFlux(indexTempFlux,iCell) &
              - salineContractionCoeff(1,iCell) * nonLocalSurfaceTracerF

       ! at this point, surfaceBuoyancyForcing has units of m/s
       ! change into units of m^2/s^3 (which can be thought of as the fl
         surfaceBuoyancyForcing(iCell) = surfaceBuoyancyForcing(iCell) *

       ! compute magnitude of surface stress
        deltaVelocitySquared = 0.0_RKIND
        do i = 1, nEdgesOnCell(iCell)
          iEdge = edgesOnCell(i, iCell)
          factor = 0.5_RKIND * dcEdge(iEdge) * dvEdge(iEdge) * invAreaCe
          delU2 =  (surfaceStress(iEdge))**2
          deltaVelocitySquared = deltaVelocitySquared + factor * delU2
        enddo
        surfaceStressMagnitude(iCell) = sqrt(deltaVelocitySquared)

       ! compute surface friction velocity
         surfaceFrictionVelocity(iCell) = sqrt(surfaceStressMagnitude(iC


      enddo
      !$omp end do

      call mpas_threading_barrier()

      ! deallocate scratch space
      call mpas_deallocate_scratch_field(thermalExpansionCoeffField, .tr
      call mpas_deallocate_scratch_field(salineContractionCoeffField, .t
      call mpas_deallocate_scratch_field(densitySurfaceDisplacedField, .

      call mpas_timer_stop('KPP input fields')

    end subroutine ocn_compute_KPP_input_fields!}}}


!***********************************************************************
!
!  routine ocn_compute_land_ice_flux_input_fields
!
!> \brief Builds the forcing array for land-ice forcing
!> \author Xylar Asay-Davis
!> \date   09/14/2015
!> \details
!>  This routine builds surface flux arrays related to land-ice forcing.
!
!-----------------------------------------------------------------------

   subroutine ocn_compute_land_ice_flux_input_fields(meshPool, statePool
      forcingPool, scratchPool, diagnosticsPool, timeLevel)!{{{

      type (mpas_pool_type), intent(in) :: meshPool !< Input: Mesh infor
      type (mpas_pool_type), intent(in) :: statePool !< Input: State inf
      type (mpas_pool_type), intent(in) :: forcingPool !< Input: Forcing
      type (mpas_pool_type), intent(in) :: scratchPool !< Input/Output: 
      type (mpas_pool_type), intent(inout) :: diagnosticsPool !< Input/O

      integer, intent(in) :: timeLevel

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), pointer :: tracersPool

      integer :: iCell, iEdge, cell1, cell2, iLevel, i
      integer, pointer :: nCells, nEdges

      integer, dimension(:,:), pointer :: cellsOnCell, cellsOnEdge, cell

      integer, dimension(:), pointer :: maxLevelCell, nEdgesOnCell

      integer, pointer :: indexT, indexS, indexBLT, indexBLS, indexHeatT

      character (len=StrKIND), pointer :: config_land_ice_flux_formulati

      real (kind=RKIND), pointer :: config_land_ice_flux_boundaryLayerTh
                                    config_land_ice_flux_boundaryLayerNe
                                    config_land_ice_flux_topDragCoeff, &
                                    config_land_ice_flux_rms_tidal_veloc
                                    config_land_ice_flux_jenkins_heat_tr
                                    config_land_ice_flux_jenkins_salt_tr
                                    config_land_ice_flux_attenuation_coe

      real (kind=RKIND) :: blThickness, dz, weightSum, h_nu, Gamma_turb,

      real (kind=RKIND), dimension(:), pointer :: landIceFraction, &
                                                  landIceFrictionVelocit
                                                  topDrag, &
                                                  topDragMagnitude, &
                                                  fCell, &
                                                  blTempScratch, blSaltS
                                                  surfaceFluxAttenuation

      integer, dimension(:), pointer :: landIceMask

      real (kind=RKIND), dimension(:,:), pointer :: kineticEnergyCell, l
                                                    landIceBoundaryLayer
      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers
      type (field1DReal), pointer :: boundaryLayerTemperatureField, boun

      logical :: jenkinsOn, hollandJenkinsOn

      ! constants for Holland and Jenkins 1999 parameterization of the b
      real (kind=RKIND), parameter :: &
         Pr = 13.8_RKIND, &             ! the Prandtl number
         Sc = 2432.0_RKIND, &           ! the Schmidt number
         nuSaltWater = 1.95e-6_RKIND, & ! molecular viscosity of sea wat
         kVonKarman = 0.4_RKIND, &      ! the von Karman constant
         xiN = 0.052_RKIND              ! dimensionless planetary bounda


      call mpas_pool_get_config(ocnConfigs, 'config_land_ice_flux_mode',
      if ( trim(config_land_ice_flux_mode) .ne. 'off' ) then

         ! we need to compute the landiceMask regardless of which mode w
         ! added to the restart file

         call mpas_pool_get_array(forcingPool, 'landIceFraction', landIc
         call mpas_pool_get_array(forcingPool, 'landIceMask', landIceMas

         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
         ! compute landIceMask from landIceFraction
         !$omp do schedule(runtime)
         do iCell = 1, nCells
            if (landIceFraction(iCell) >= 0.5_RKIND) then
               landIceMask(iCell) = 1
            else
               landIceMask(iCell) = 0
               ! don't allow land-ice fluxes if land ice is masked out
               landIceFraction(iCell) = 0.0_RKIND
            end if
         end do
         !$omp end do

      end if

      if ( trim(config_land_ice_flux_mode) .ne. 'standalone' .and. trim(
         return
      end if

      call mpas_timer_start("land_ice_diagnostic_fields", .false.)

      jenkinsOn = .false.
      hollandJenkinsOn = .false.
      call mpas_pool_get_config(ocnConfigs, 'config_land_ice_flux_formul
      if ( trim(config_land_ice_flux_formulation) == 'Jenkins' ) then
         jenkinsOn = .true.
      else if ( trim(config_land_ice_flux_formulation) == 'HollandJenkin
         hollandJenkinsOn = .true.
      end if

      call mpas_pool_get_config(ocnConfigs, 'config_land_ice_flux_topDra
      call mpas_pool_get_config(ocnConfigs, 'config_land_ice_flux_bounda
                                config_land_ice_flux_boundaryLayerThickn
      call mpas_pool_get_config(ocnConfigs, 'config_land_ice_flux_bounda
                                config_land_ice_flux_boundaryLayerNeighb
      call mpas_pool_get_config(ocnConfigs, 'config_land_ice_flux_rms_ti
      call mpas_pool_get_config(ocnConfigs, 'config_land_ice_flux_attenu
                                config_land_ice_flux_attenuation_coeffic

      if(jenkinsOn) then
         call mpas_pool_get_config(ocnConfigs, 'config_land_ice_flux_jen
                                   config_land_ice_flux_jenkins_heat_tra
         call mpas_pool_get_config(ocnConfigs, 'config_land_ice_flux_jen
                                   config_land_ice_flux_jenkins_salt_tra
      end if

      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)

      call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'cellMask', cellMask)

      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci
      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
      call mpas_pool_get_array(tracersPool, 'activeTracers', activeTrace
      call mpas_pool_get_dimension(tracersPool, 'index_temperature', ind
      call mpas_pool_get_dimension(tracersPool, 'index_salinity', indexS

      call mpas_pool_get_array(forcingPool, 'landIceFraction', landIceFr

      call mpas_pool_get_array(diagnosticsPool, 'kineticEnergyCell', kin

      call mpas_pool_get_array(diagnosticsPool, 'landIceFrictionVelocity
      call mpas_pool_get_array(diagnosticsPool, 'topDrag', topDrag)
      call mpas_pool_get_array(diagnosticsPool, 'topDragMagnitude', topD

      call mpas_pool_get_array(diagnosticsPool, 'landIceBoundaryLayerTra
      call mpas_pool_get_dimension(diagnosticsPool, 'index_landIceBounda
      call mpas_pool_get_dimension(diagnosticsPool, 'index_landIceBounda

      if(jenkinsOn .or. hollandJenkinsOn) then
        call mpas_pool_get_array(diagnosticsPool, 'landIceTracerTransfer
        call mpas_pool_get_dimension(diagnosticsPool, 'index_landIceHeat
        call mpas_pool_get_dimension(diagnosticsPool, 'index_landIceSalt
      end if
      call mpas_pool_get_array(diagnosticsPool, 'surfaceFluxAttenuationC

      call mpas_pool_get_field(scratchPool, 'boundaryLayerTemperatureScr
      call mpas_pool_get_field(scratchPool, 'boundaryLayerSalinityScratc
      call mpas_allocate_scratch_field(boundaryLayerTemperatureField, .t
      call mpas_allocate_scratch_field(boundaryLayerSalinityField, .true
      call mpas_threading_barrier()
      blTempScratch => boundaryLayerTemperatureField % array
      blSaltScratch => boundaryLayerSalinityField % array

      if(hollandJenkinsOn) then
         call mpas_pool_get_array(meshPool, 'fCell', fCell)
      end if

      ! Compute top drag
      !$omp do schedule(runtime) private(cell1, cell2, velocityMagnitude
      do iEdge = 1, nEdges
         cell1 = cellsOnEdge(1, iEdge)
         cell2 = cellsOnEdge(2, iEdge)

         ! top drag tau = - CD*|u|*u, where |u| = sqrt(2*KE) = sqrt(KE1 
         velocityMagnitude = sqrt(kineticEnergyCell(1,cell1) + kineticEn
         landIceEdgeFraction = 0.5_RKIND*(landIceFraction(cell1)+landIce

         topDrag(iEdge) = - rho_sw * landIceEdgeFraction * config_land_i
                          * velocityMagnitude * normalVelocity(1,iEdge)

      end do
      !$omp end do

      ! compute top drag magnitude and friction velocity at cell centers
      !$omp do schedule(runtime)
      do iCell = 1, nCells
         ! the magnitude of the top drag is CD*u**2 = CD*(2*KE)
         topDragMagnitude(iCell) = rho_sw * landIceFraction(iCell) &
                                   * 2.0_RKIND * config_land_ice_flux_to

         ! the friction velocity is the square root of the top drag + va
         ! (computed regardless of land-ice coverage)
         landIceFrictionVelocity(iCell) = sqrt(config_land_ice_flux_topD
                                   + config_land_ice_flux_rms_tidal_velo
      end do
      !$omp end do



      ! average temperature and salinity over horizontal neighbors and t
      !$omp do schedule(runtime) private(blThickness, iLevel, dz)
      do iCell = 1, nCells
         blThickness = 0.0_RKIND
         blTempScratch(iCell) = 0.0_RKIND
         blSaltScratch(iCell) = 0.0_RKIND
         do iLevel = 1, maxLevelCell(iCell)
            dz = min(layerThickness(iLevel,iCell),config_land_ice_flux_b
            if(dz <= 0.0_RKIND) exit
            blTempScratch(iCell) = blTempScratch(iCell) + activeTracers(
            blSaltScratch(iCell) = blSaltScratch(iCell) + activeTracers(
            blThickness = blThickness + dz
         end do
         if(blThickness > 0.0_RKIND) then
           blTempScratch(iCell) = blTempScratch(iCell)/blThickness
           blSaltScratch(iCell) = blSaltScratch(iCell)/blThickness
         end if
      end do
      !$omp end do

      !$omp do schedule(runtime) private(weightSum, i, cell2)
      do iCell = 1, nCells
         landIceBoundaryLayerTracers(indexBLT, iCell) = blTempScratch(iC
         landIceBoundaryLayerTracers(indexBLS, iCell) = blSaltScratch(iC
         if(config_land_ice_flux_boundaryLayerNeighborWeight > 0.0_RKIND
            weightSum = 1.0_RKIND
            do i = 1, nEdgesOnCell(iCell)
               cell2 = cellsOnCell(i,iCell)

               landIceBoundaryLayerTracers(indexBLT, iCell) = landIceBou
                 + cellMask(1,cell2)*config_land_ice_flux_boundaryLayerN
               landIceBoundaryLayerTracers(indexBLS, iCell) = landIceBou
                 + cellMask(1,cell2)*config_land_ice_flux_boundaryLayerN
               weightSum = weightSum + cellMask(1,cell2)*config_land_ice
            end do
            landIceBoundaryLayerTracers(:, iCell) = landIceBoundaryLayer
         end if
      end do
      !$omp end do

      if(jenkinsOn) then
         !$omp do schedule(runtime)
         do iCell = 1, nCells
            ! transfer coefficients from namelist
            landIceTracerTransferVelocities(indexHeatTrans, iCell) = lan
                                             * config_land_ice_flux_jenk
            landIceTracerTransferVelocities(indexSaltTrans, iCell) = lan
                                             * config_land_ice_flux_jenk
         end do
         !$omp end do
      else if(hollandJenkinsOn) then
         !$omp do schedule(runtime) private(h_nu, Gamma_turb)
         do iCell = 1, nCells
            ! friction-velocity dependent non-dimensional transfer coeff
            ! Holland and Jenkins 1999, (14)-(16) with eta_* = 1
            h_nu = 5.0_RKIND*nuSaltWater/landIceFrictionVelocity(iCell) 

            Gamma_turb = 1.0_RKIND/(2.0_RKIND*xiN) - 1.0_RKIND/kVonKarma
            if(abs(fCell(iCell)) > 0.0_RKIND) then
              Gamma_turb = Gamma_turb + 1.0_RKIND/kVonKarman*log(landIce
                *xiN/(abs(fCell(iCell))*h_nu))
            end if

            landIceTracerTransferVelocities(indexHeatTrans, iCell) = 1.0
                                                                   * Pr*
            landIceTracerTransferVelocities(indexSaltTrans, iCell) = 1.0
                                                                   * Sc*
         end do
         !$omp end do
      end if

      call mpas_threading_barrier()
      call mpas_deallocate_scratch_field(boundaryLayerTemperatureField, 
      call mpas_deallocate_scratch_field(boundaryLayerSalinityField, .tr

      ! modify the spatially-varying attenuation coefficient where there
      !$omp do schedule(runtime)
      do iCell = 1, nCells
         if(landIceMask(iCell) == 1) then
            surfaceFluxAttenuationCoefficient(iCell) = config_land_ice_f
         end if
      end do
      !$omp end do

      call mpas_timer_stop("land_ice_diagnostic_fields")

   !--------------------------------------------------------------------

   end subroutine ocn_compute_land_ice_flux_input_fields!}}}

!***********************************************************************
!
!  routine ocn_reconstruct_gm_vectors
!
!> \brief   Computes cell-centered vector diagnostics
!> \author  Mark Petersen
!> \date    May 2014
!> \details
!>  This routine computes cell-centered vector diagnostics
!
!-----------------------------------------------------------------------

   subroutine ocn_reconstruct_gm_vectors(diagnosticsPool, meshPool) !{{{

      type (mpas_pool_type), intent(in) :: meshPool !< Input: mesh infor
      type (mpas_pool_type), intent(in) :: diagnosticsPool !< Input: Dia

      real (kind=RKIND), dimension(:,:), pointer :: &
         normalTransportVelocity, transportVelocityX, transportVelocityY
         transportVelocityMeridional, normalGMBolusVelocity, GMBolusVelo
         GMBolusVelocityZonal, GMBolusVelocityMeridional, relativeSlopeT
         relativeSlopeTopOfCellY, relativeSlopeTopOfCellZ, relativeSlope
         gmStreamFuncTopOfEdge, GMStreamFuncX, GMStreamFuncY, GMStreamFu

      call mpas_timer_start('reconstruct gm vecs')

      call mpas_pool_get_array(diagnosticsPool, 'normalTransportVelocity
      call mpas_pool_get_array(diagnosticsPool, 'transportVelocityX', tr
      call mpas_pool_get_array(diagnosticsPool, 'transportVelocityY', tr
      call mpas_pool_get_array(diagnosticsPool, 'transportVelocityZ', tr
      call mpas_pool_get_array(diagnosticsPool, 'transportVelocityZonal'
      call mpas_pool_get_array(diagnosticsPool, 'transportVelocityMeridi

      call mpas_pool_get_array(diagnosticsPool, 'normalGMBolusVelocity',
      call mpas_pool_get_array(diagnosticsPool, 'GMBolusVelocityX', GMBo
      call mpas_pool_get_array(diagnosticsPool, 'GMBolusVelocityY', GMBo
      call mpas_pool_get_array(diagnosticsPool, 'GMBolusVelocityZ', GMBo
      call mpas_pool_get_array(diagnosticsPool, 'GMBolusVelocityZonal', 
      call mpas_pool_get_array(diagnosticsPool, 'GMBolusVelocityMeridion

      call mpas_pool_get_array(diagnosticsPool, 'relativeSlopeTopOfEdge'
      call mpas_pool_get_array(diagnosticsPool, 'relativeSlopeTopOfCellX
      call mpas_pool_get_array(diagnosticsPool, 'relativeSlopeTopOfCellY
      call mpas_pool_get_array(diagnosticsPool, 'relativeSlopeTopOfCellZ
      call mpas_pool_get_array(diagnosticsPool, 'relativeSlopeTopOfCellZ
      call mpas_pool_get_array(diagnosticsPool, 'relativeSlopeTopOfCellM

      call mpas_pool_get_array(diagnosticsPool, 'gmStreamFuncTopOfEdge',
      call mpas_pool_get_array(diagnosticsPool, 'GMStreamFuncX', GMStrea
      call mpas_pool_get_array(diagnosticsPool, 'GMStreamFuncY', GMStrea
      call mpas_pool_get_array(diagnosticsPool, 'GMStreamFuncZ', GMStrea
      call mpas_pool_get_array(diagnosticsPool, 'GMStreamFuncZonal', GMS
      call mpas_pool_get_array(diagnosticsPool, 'GMStreamFuncMeridional'

      call mpas_reconstruct(meshPool, normalTransportVelocity,          
                       transportVelocityX,            &
                       transportVelocityY,            &
                       transportVelocityZ,            &
                       transportVelocityZonal,        &
                       transportVelocityMeridional    &
                      )

      call mpas_reconstruct(meshPool, normalGMBolusVelocity,          &
                       GMBolusVelocityX,            &
                       GMBolusVelocityY,            &
                       GMBolusVelocityZ,            &
                       GMBolusVelocityZonal,        &
                       GMBolusVelocityMeridional    &
                      )

      call mpas_reconstruct(meshPool, relativeSlopeTopOfEdge,          &
                      relativeSlopeTopOfCellX,            &
                      relativeSlopeTopOfCellY,            &
                      relativeSlopeTopOfCellZ,            &
                      relativeSlopeTopOfCellZonal,        &
                      relativeSlopeTopOfCellMeridional    &
                     )

      call mpas_reconstruct(meshPool, gmStreamFuncTopOfEdge,          &
                      GMStreamFuncX,            &
                      GMStreamFuncY,            &
                      GMStreamFuncZ,            &
                      GMStreamFuncZonal,        &
                      GMStreamFuncMeridional    &
                     )

      call mpas_timer_stop('reconstruct gm vecs')

   end subroutine ocn_reconstruct_gm_vectors!}}}


!***********************************************************************
!
!  routine ocn_validate_state
!
!> \brief   Ocean state validation routine
!> \author  Doug Jacobsen
!> \date    08/11/2016
!> \details
!>  This routine validates that the ocean state is able to continue runn
!>  with for the next time step.
!>  If a processor detects that it is unable to continue running, some
!>  diagnostic information is written out about it.
!>  This routine relies on the definition that a NaN does not equal itse
!>  for detecting issues with the state.
!
!-----------------------------------------------------------------------
   subroutine ocn_validate_state(domain, timeLevel)!{{{
      type (domain_type), intent(inout) :: domain
      integer, intent(in), optional :: timeLevel

      integer :: timeLevelLocal

      type (block_type), pointer :: block

      integer, pointer :: nCellsSolve, nEdgesSolve, nVerticesSolve

      type (mpas_pool_type), pointer :: meshPool, statePool, tracersPool
      type (mpas_pool_type), pointer :: forcingPool

      real (kind=RKIND), dimension(:, :), pointer :: layerThickness, nor
      real (kind=RKIND), dimension(:, :, :), pointer :: activeTracers

      integer, dimension(:), pointer :: maxLevelCell, maxLevelEdgeBot, m

      real (kind=RKIND), dimension(:), pointer :: real1DArr
      real (kind=RKIND), dimension(:, :), pointer :: real2DArr
      real (kind=RKIND), dimension(:, :, :), pointer :: real3DArr
      real (kind=RKIND), dimension(:, :, :, :), pointer :: real4DArr
      real (kind=RKIND), dimension(:, :, :, :, :), pointer :: real5DArr
      integer, dimension(:), pointer :: int1DArr
      integer, dimension(:, :), pointer :: int2DArr
      integer, dimension(:, :, :), pointer :: int3DArr

      integer :: iCell, iEdge, iVertex, iTracer, k

      logical :: fatalErrorDetected

      logical :: thickNanFound, velNanFound, tracersNanFound

      real (kind=RKIND) :: minValue, maxValue

      integer :: debugUnit
      character (len=StrKIND) :: debugFilename, fieldName

      if ( present(timeLevel) ) then
         timeLevelLocal = timeLevel
      else
         timeLevelLocal = 1
      end if

      fatalErrorDetected = .false.

      call mpas_new_unit(debugUnit)

      block => domain % blocklist
      do while ( associated(block) )
         thickNanFound = .false.
         velNanFound = .false.
         tracersNanFound = .false.

         debugFilename = ocn_build_log_filename('mpas_ocean_block_stats_

         ! Get standard fields, for checking errors
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'state', statePool)
         call mpas_pool_get_subpool(block % structs, 'forcing', forcingP
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

         call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSol
         call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSol
         call mpas_pool_get_dimension(meshPool, 'nVerticesSolve', nVerti

         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell
         call mpas_pool_get_array(meshPool, 'maxLevelEdgeBot', maxLevelE
         call mpas_pool_get_array(meshPool, 'maxLevelVertexBot', maxLeve

         call mpas_pool_get_array(statePool, 'layerThickness', layerThic
         call mpas_pool_get_array(statePool, 'normalVelocity', normalVel
         call mpas_pool_get_array(tracersPool, 'activeTracers', activeTr

         ! Check for errors in the state fields
         do iCell = 1, nCellsSolve
            do k = 1, maxLevelCell(iCell)
               thickNanFound = thickNanFound .or. ( .not. layerThickness
               do iTracer = 1, size(activeTracers, dim=1)
                  tracersNanFound = tracersNanFound .or. &
                                  ( .not. activeTracers(iTracer, k, iCel
               end do
            end do
         end do

         do iEdge = 1, nEdgesSolve
            do k = 1, maxLevelEdgeBot(iEdge)
               velNanFound = velNanFound .or. ( .not. normalVelocity(k, 
            end do
         end do

         ! If an error was found, we need to open the file to write data
         if ( thickNanFound .or. tracersNanFound .or. velNanFound ) then
            open(unit=debugUnit, file=debugFilename, form='formatted', s

            write(debugUnit, *) 'ERROR: NaN Detected in state see below 
            write(debugUnit, *) '  -- Statistics information for block f

            if ( mpas_stream_mgr_stream_exists(domain % streamManager, '
               call mpas_stream_mgr_block_Write(domain % streamManager, 
                  forceWriteNow=.true.)
            end if

            ! Also, write general block information, like lat/lon bounds

            ! Test latCell
            fieldName = 'latCell'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(meshPool, fieldName, real1DArr)
            do iCell = 1, nCellsSolve
               minValue = min( minValue, real1DArr(iCell) )
               maxValue = max( maxValue, real1DArr(iCell) )
            end do
            call ocn_write_field_statistics(debugUnit, fieldName, minVal

            ! Test lonCell
            fieldName = 'lonCell'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(meshPool, fieldName, real1DArr)
            do iCell = 1, nCellsSolve
               minValue = min( minValue, real1DArr(iCell) )
               maxValue = max( maxValue, real1DArr(iCell) )
            end do
            call ocn_write_field_statistics(debugUnit, fieldName, minVal

            ! Test xCell
            fieldName = 'xCell'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(meshPool, fieldName, real1DArr)
            do iCell = 1, nCellsSolve
               minValue = min( minValue, real1DArr(iCell) )
               maxValue = max( maxValue, real1DArr(iCell) )
            end do
            call ocn_write_field_statistics(debugUnit, fieldName, minVal

            ! Test yCell
            fieldName = 'yCell'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(meshPool, fieldName, real1DArr)
            do iCell = 1, nCellsSolve
               minValue = min( minValue, real1DArr(iCell) )
               maxValue = max( maxValue, real1DArr(iCell) )
            end do
            call ocn_write_field_statistics(debugUnit, fieldName, minVal

            ! Test zCell
            fieldName = 'zCell'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(meshPool, fieldName, real1DArr)
            do iCell = 1, nCellsSolve
               minValue = min( minValue, real1DArr(iCell) )
               maxValue = max( maxValue, real1DArr(iCell) )
            end do
            call ocn_write_field_statistics(debugUnit, fieldName, minVal

            ! Test areaCell
            fieldName = 'areaCell'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(meshPool, fieldName, real1DArr)
            do iCell = 1, nCellsSolve
               minValue = min( minValue, real1DArr(iCell) )
               maxValue = max( maxValue, real1DArr(iCell) )
            end do
            call ocn_write_field_statistics(debugUnit, fieldName, minVal
         end if!}}}

         ! If there was a thickness NaN found, write out information abo
         if ( thickNanFound ) then!{{{
            write(debugUnit, *) ''
            write(debugUnit, *) ''
            write(debugUnit, *) 'ERROR: NaN Detected in layerThickness.'
            write(debugUnit, *) '  -- Statistics information for layerTh

            ! Test seaIcePressure
            fieldName = 'seaIcePressure'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test atmosphericPressure
            fieldName = 'atmosphericPressure'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test rainFlux
            fieldName = 'rainFlux'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test evaporationFlux
            fieldName = 'evaporationFlux'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test snowFlow
            fieldName = 'snowFlow'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test seaIceFreshWaterFlux
            fieldName = 'seaIceFreshWaterFlux'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test iceRunoffFlux
            fieldName = 'iceRunoffFlux'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test riverRunoffFlux
            fieldName = 'riverRunoffFlux'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if
         end if!}}}

         ! If there was a velocity NaN found, write out information abou
         if ( velNanFound ) then!{{{
            write(debugUnit, *) ''
            write(debugUnit, *) ''
            write(debugUnit, *) 'ERROR: NaN Detected in normalVelocity.'
            write(debugUnit, *) '  -- Statistics information for normalV

            ! Test seaIcePressure
            fieldName = 'seaIcePressure'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test atmosphericPressure
            fieldName = 'atmosphericPressure'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test windStressZonal
            fieldName = 'windStressZonal'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test windStressMeridional
            fieldName = 'windStressMeridional'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test surfaceStressMagnitude
            fieldName = 'surfaceStressMagnitude'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test surfaceStress
            fieldName = 'surfaceStress'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iEdge = 1, nEdgesSolve
                  minValue = min( minValue, real1DArr(iEdge) )
                  maxValue = max( maxValue, real1DArr(iEdge) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test angleEdge
            fieldName = 'angleEdge'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(meshPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iEdge = 1, nEdgesSolve
                  minValue = min( minValue, real1DArr(iEdge) )
                  maxValue = max( maxValue, real1DArr(iEdge) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if
         end if!}}}

         ! If there was a tracers NaN found, write out information about
         if ( tracersNanFound ) then!{{{
            write(debugUnit, *) ''
            write(debugUnit, *) ''
            write(debugUnit, *) 'ERROR: NaN Detected in activeTracers.'
            write(debugUnit, *) '  -- Statistics information for activeT

            ! Test latentHeatFlux
            fieldName = 'latentHeatFlux'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test sensibleHeatFlux
            fieldName = 'sensibleHeatFlux'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test longWaveHeatFluxUp
            fieldName = 'longWaveHeatFluxUp'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test longWaveHeatFluxDown
            fieldName = 'longWaveHeatFluxDown'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test seaIceHeatFlux
            fieldName = 'seaIceHeatFlux'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test seaIceFreshWaterFlux
            fieldName = 'snowFlux'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if


            ! Test rainFlux
            fieldName = 'rainFlux'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test snowFlux
            fieldName = 'snowFlux'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test iceRunoffFlux
            fieldName = 'iceRunoffFlux'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test riverRunoffFlux
            fieldName = 'riverRunoffFlux'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test seaIceSalinityFlux
            fieldName = 'seaIceSalinityFlux'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if

            ! Test shortWaveHeatFlux
            fieldName = 'shortWaveHeatFlux'
            minValue = HUGE(minValue)
            maxValue = -HUGE(maxValue)
            call mpas_pool_get_array(forcingPool, fieldName, real1DArr)
            if ( associated(real1DArr) ) then
               do iCell = 1, nCellsSolve
                  minValue = min( minValue, real1DArr(iCell) )
                  maxValue = max( maxValue, real1DArr(iCell) )
               end do
               call ocn_write_field_statistics(debugUnit, fieldName, min
            end if
         end if!}}}

         ! If an error was found, we need to close the file now.
         if ( thickNanFound .or. tracersNanFound .or. velNanFound ) then
            flush(debugUnit)
            close(debugUnit)
            fatalErrorDetected = .true.
         end if!}}}

         block => block % next
      end do

      call mpas_release_unit(debugUnit)

      if ( fatalErrorDetected ) then
         call mpas_log_write( &
            'ERROR: State validation failed. See block stats files for m
            MPAS_LOG_CRIT)
      end if

   end subroutine ocn_validate_state!}}}

   function ocn_build_log_filename(prefix, identifier) result(filename)!
      character (len=*), intent(in) :: prefix
      integer, intent(in) :: identifier

      character (len=StrKIND) :: filename

      character (len=StrKIND) :: identifierString

      if ( identifier .lt. 10 ) then
         write(identifierString, '(I1)') identifier
      else if ( identifier .lt. 100 ) then
         write(identifierString, '(I2)') identifier
      else if ( identifier .lt. 1000 ) then
         write(identifierString, '(I3)') identifier
      else if ( identifier .lt. 10000 ) then
         write(identifierString, '(I4)') identifier
      else if ( identifier .lt. 100000 ) then
         write(identifierString, '(I5)') identifier
      else if ( identifier .lt. 1000000 ) then
         write(identifierString, '(I6)') identifier
      else if ( identifier .lt. 10000000 ) then
         write(identifierString, '(I7)') identifier
      else
         write(identifierString, '(I99)') identifier
      end if

      filename = trim(prefix) // trim(identifierString)

   end function ocn_build_log_filename!}}}

   subroutine ocn_write_field_statistics(unitNumber, fieldName, minValue
      integer, intent(in) :: unitNumber
      character (len=*), intent(in) :: fieldName
      real (kind=RKIND), intent(in) :: minValue, maxValue

      write(unitNumber, *) '    Field: ', trim(fieldName)
      write(unitNumber, *) '        Min: ', minValue
      write(unitNumber, *) '        Max: ', maxValue

   end subroutine ocn_write_field_statistics!}}}

!***********************************************************************

end module ocn_diagnostics

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
