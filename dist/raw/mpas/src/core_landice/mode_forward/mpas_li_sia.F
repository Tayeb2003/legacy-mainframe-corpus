! Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_sia
!
!> \MPAS land-ice SIA velocity driver
!> \author Matt Hoffman
!> \date   16 March 2012
!> \details
!>  This module contains the routines for calculating velocity using the
!>
!
!-----------------------------------------------------------------------

module li_sia

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_log
   use li_mask
   use li_setup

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
   public :: li_sia_init, &
             li_sia_finalize, &
             li_sia_block_init, &
             li_sia_solve

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------



!***********************************************************************

contains

!***********************************************************************
!
!  routine li_sia_init
!
!> \brief   Initializes SIA velocity solver
!> \author  Matt Hoffman/Xylar Asay-Davis
!> \date    16 March 2012
!> \details
!>  This routine initializes the SIA ice velocity solver.
!
!-----------------------------------------------------------------------

   subroutine li_sia_init(domain, err)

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

      type (domain_type), intent(inout) :: domain  !< Input/Output: doma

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


      ! No init is needed.
      err = 0

   !--------------------------------------------------------------------

   end subroutine li_sia_init



!***********************************************************************
!
!  routine li_sia_block_init
!
!> \brief   Initializes blocks for SIA velocity solver
!> \author  Matt Hoffman/Xylar Asay-Davis
!> \date    16 March 2012
!> \details
!>  This routine initializes each block of the SIA ice velocity solver.
!
!-----------------------------------------------------------------------

   subroutine li_sia_block_init(block, err)

      use mpas_geometry_utils, only: mpas_calculate_barycentric_weights_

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
      type (block_type), intent(inout) :: &
         block          !< Input/Output: block object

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
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: scratchPool
      integer :: iCell, iLevel, i, iVertex, err_tmp
      integer, pointer :: nVertices
      character (len=StrKIND), pointer :: config_sia_tangent_slope_calcu
      integer, dimension(:,:), pointer :: baryCellsOnVertex
      real (kind=RKIND), dimension(:,:), pointer :: baryWeightsOnVertex
      real (kind=RKIND), dimension(:), pointer :: xVertex, yVertex, zVer
      type (field1dInteger), pointer :: vertexIndicesField

      ! No block init needed.
      err = 0
      err_tmp = 0

      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'scratch', scratchPool
      call mpas_pool_get_array(meshPool, 'baryCellsOnVertex', baryCellsO
      call mpas_pool_get_array(meshPool, 'baryWeightsOnVertex', baryWeig
      call mpas_pool_get_array(meshPool, 'xVertex', xVertex)
      call mpas_pool_get_array(meshPool, 'yVertex', yVertex)
      call mpas_pool_get_array(meshPool, 'zVertex', zVertex)
      call mpas_pool_get_config(liConfigs, 'config_sia_tangent_slope_cal
      call mpas_pool_get_field(scratchPool, 'vertexIndices', vertexIndic
      call mpas_pool_get_dimension(meshPool, 'nVertices', nVertices)

      ! The SIA solver may need to setup these weights for calculating u
      if (trim(config_sia_tangent_slope_calculation) == 'from_vertex_bar
         call mpas_allocate_scratch_field(vertexIndicesField, .true.)
         do iVertex = 1, nVertices
            vertexIndicesField % array(iVertex) = iVertex
         enddo
         call mpas_calculate_barycentric_weights_for_points(meshPool, &
                xVertex(1:nVertices), yVertex(1:nVertices), zVertex(1:nV
                vertexIndicesField % array(1:nVertices), &
                baryCellsOnVertex(:, 1:nVertices), baryWeightsOnVertex(:
         ! TODO: Until framework can handle periodic meshs gracefully, t
         ! for periodic meshes.  This error means that the velocity solv
         ! the periodicity, but it will be fine everywhere else.  For no
         ! don't make this a fatal error.
         !err = ior(err, err_tmp)
         if (err_tmp > 0) then
            call mpas_log_write("The 'from_vertex_barycentric' option fo
                 // "does NOT work across the periodicity in periodic me
                 // "of the mesh.", MPAS_LOG_WARN)
         endif
         call mpas_deallocate_scratch_field(vertexIndicesField, .true.)
      endif

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_sia_block_ini
      endif

   !--------------------------------------------------------------------
   end subroutine li_sia_block_init



!***********************************************************************
!
!  subroutine li_sia_solve
!
!> \brief   Computes velocity using Shallow Ice Appoximation
!> \author  Matt Hoffman
!> \date    21 May 2012
!> \details
!>  This routine computes the normal velocity on edges for each layer
!>  using the Shallow Ice Approximation.  It calculates ice thickness on
!>  on an edge using the average of the two neighboring cells (2nd order
!
!-----------------------------------------------------------------------
   subroutine li_sia_solve(meshPool, geometryPool, thermalPool, velocity

      use mpas_vector_operations, only: mpas_tangential_vector_1d
      use mpas_geometry_utils, only: mpas_cells_to_points_using_baryweig

      use li_setup, only: li_cells_to_vertices_1dfield_using_kiteAreas
      use li_constants, only: gravity
      use li_thermal
      use li_diagnostic_vars

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         meshPool          !< Input: mesh information

      type (mpas_pool_type), intent(in) :: &
         geometryPool          !< Input: geometry information

      type (mpas_pool_type), intent(in) :: &
         thermalPool          !< Input: thermal information

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(inout) :: &
         velocityPool          !< Input/Output: velocity information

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

      real (kind=RKIND), dimension(:), pointer :: thickness, layerInterf
      real (kind=RKIND), dimension(:), pointer :: slopeEdge, normalSlope
      real (kind=RKIND), dimension(:,:), pointer :: normalVelocity, flow
      real (kind=RKIND), dimension(:,:), pointer :: temperature
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, dimension(:), pointer :: edgeMask, cellMask
      integer, pointer :: nVertInterfaces, nEdgesSolve
      integer, pointer :: nEdges, nVertices
      integer :: iLevel, iEdge
      integer :: cell1, cell2
      real (kind=RKIND) :: thicknessEdge, flwaLevelEdge
      real (kind=RKIND) :: positionIndependentFactor ! The portion of th
                                                     ! is completely ind
      real (kind=RKIND) :: levelIndependentFactor ! The portion of the v
                                                  ! horizontal location 
      real (kind=RKIND), pointer :: rhoi         ! ice density
      real (kind=RKIND), pointer :: n            ! flow law exponent, n
      character (len=StrKIND), pointer :: config_sia_tangent_slope_calcu
      integer, dimension(:,:), pointer :: verticesOnEdge
      real (kind=RKIND), dimension(:), pointer :: dvEdge, tangentSlopeEd
      real (kind=RKIND), dimension(:), pointer :: upperSurfaceVertex
      real (kind=RKIND), dimension(:), pointer :: upperSurface
      integer, dimension(:,:), pointer :: baryCellsOnVertex
      real (kind=RKIND), dimension(:,:), pointer :: baryWeightsOnVertex
      integer :: cell1_is_dynamic, cell2_is_dynamic
      integer :: err_tmp

      err = 0
      err_tmp = 0

      ! Set needed variables and pointers
      call mpas_pool_get_dimension(meshPool, 'nVertInterfaces', nVertInt
      call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolve)
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'nVertices', nVertices)

      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'layerInterfaceSigma', layerInt

      call mpas_pool_get_array(velocityPool, 'normalVelocity', normalVel
      call mpas_pool_get_array(velocityPool, 'flowParamA', flowParamA)
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'slopeEdge', slopeEdge)
      call mpas_pool_get_array(geometryPool, 'normalSlopeEdge', normalSl
      call mpas_pool_get_array(thermalPool, 'temperature', temperature)


      ! Get parameters specified in the namelist
      call mpas_pool_get_config(liConfigs, 'config_ice_density', rhoi)
      call mpas_pool_get_config(liConfigs, 'config_flowLawExponent', n)


      ! -----------
      ! First prepare some necessary fields
      ! -----------


      ! Calculate flowA
      call li_calculate_flowParamA(meshPool, temperature(:,:), thickness
      if (err_tmp > 0) call mpas_log_write('li_calculate_flowParamA retu
      err = ior(err, err_tmp)

      call mpas_pool_get_config(liConfigs, 'config_sia_tangent_slope_cal
      call mpas_pool_get_array(meshPool, 'verticesOnEdge', verticesOnEdg
      call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
      call mpas_pool_get_array(geometryPool, 'slopeEdge', slopeEdge)
      call mpas_pool_get_array(geometryPool, 'tangentSlopeEdge', tangent
      call mpas_pool_get_array(geometryPool, 'upperSurfaceVertex', upper
      call mpas_pool_get_array(geometryPool, 'upperSurface', upperSurfac
      call mpas_pool_get_array(meshPool, 'baryCellsOnVertex', baryCellsO
      call mpas_pool_get_array(meshPool, 'baryWeightsOnVertex', baryWeig

      ! Calculate upperSurfaceVertex if needed
      select case (trim(config_sia_tangent_slope_calculation))
      case ('from_vertex_barycentric')
         call mpas_cells_to_points_using_baryweights(meshPool, baryCells
            baryWeightsOnVertex(:, 1:nVertices), upperSurface, upperSurf
         if (err_tmp > 0) call mpas_log_write('mpas_cells_to_points_usin
         err = ior(err, err_tmp)
      case ('from_vertex_barycentric_kiteareas')
         call li_cells_to_vertices_1dfield_using_kiteAreas(meshPool, upp
      end select

      ! Calculate tangent slope
      select case (trim(config_sia_tangent_slope_calculation))
      case ('from_vertex_barycentric', 'from_vertex_barycentric_kitearea
         do iEdge = 1, nEdges
            ! Only calculate slope for edges that have ice on at least o
            if ( li_mask_is_dynamic_ice(edgeMask(iEdge)) ) then
               tangentSlopeEdge(iEdge) = ( upperSurfaceVertex(verticesOn
                     upperSurfaceVertex(verticesOnEdge(2,iEdge)) ) / dvE
            else
               tangentSlopeEdge(iEdge) = 0.0_RKIND
            endif
         end do  ! edges
      case ('from_normal_slope')
         call mpas_tangential_vector_1d(normalSlopeEdge, meshPool, &
                includeHalo=.true., tangentialVector=tangentSlopeEdge)
      case default
         call mpas_log_write('Invalid value for config_sia_tangent_slope
         err = 1
      end select

      ! Now calculate the slope magnitude
      slopeEdge = sqrt(normalSlopeEdge**2 + tangentSlopeEdge**2)

      ! Note: the outer halo may be wrong, but that's ok as long as numh
      ! because the velocity on the 0-halo will still be correct.


      ! -----------------
      ! Now solve velocity
      ! -----------------
      positionIndependentFactor = -0.5_RKIND * (rhoi * gravity)**n  ! co

      ! Loop over edges
      do iEdge = 1, nEdgesSolve

         ! Only calculate velocity for edges that are part of the dynami
         ! Also, the velocity calculation should be valid for non-ice ed
         if ( li_mask_is_dynamic_ice(edgeMask(iEdge)) ) then
             cell1 = cellsOnEdge(1,iEdge)
             cell2 = cellsOnEdge(2,iEdge)
             cell1_is_dynamic = li_mask_is_dynamic_ice_int(cellMask(cell
             cell2_is_dynamic = li_mask_is_dynamic_ice_int(cellMask(cell

             ! Calculate thickness on edge - 2nd order
             thicknessEdge = (thickness(cell1) + thickness(cell2) ) * 0.
!             thicknessEdge = (thickness(cell1) * cell1_is_dynamic + thi
!                 / (cell1_is_dynamic + cell2_is_dynamic)
!            <- this version does an upwind thickness on margin edges on
             ! Also tried upwind everywhere [for dome can be hacked with
             !This results in Halfar errors that are about 5x larger tha

             levelIndependentFactor = slopeEdge(iEdge)**(n-1) * normalSl

             normalVelocity(nVertInterfaces, iEdge) = 0.0_RKIND  ! Assum

             do iLevel = nVertInterfaces-1, 1, -1  ! Loop upwards from s
                ! Calculate flwa on edge for this level - 2nd order, exc
                ! into areas where flwa may not be valid, so excluding t
!                flwaLevelEdge = (flowParamA(iLevel, cell1) + flowParamA
                flwaLevelEdge = (flowParamA(iLevel, cell1) * cell1_is_dy
                   flowParamA(iLevel, cell2) * cell2_is_dynamic) / &
                   (cell1_is_dynamic + cell2_is_dynamic)

                ! Calculate SIA velocity for this layer interface by add
                ! (This requires that flwa be constant over that layer, 
                normalVelocity(iLevel, iEdge) = normalVelocity(iLevel+1,
                   positionIndependentFactor * levelIndependentFactor * 
                   ( (layerInterfaceSigma(iLevel))**(n+1) - (layerInterf
             end do
         else
             normalVelocity(:,iEdge) = 0.0_RKIND  ! zero velocity on non
         endif
      end do  ! edges

     ! === error check
     if (err > 0) then
         call mpas_log_write("An error has occurred in li_sia_solve.", M
     endif

   !--------------------------------------------------------------------

   end subroutine li_sia_solve




!***********************************************************************
!
!  routine li_sia_finalize
!
!> \brief   finalizes SIA velocity solver
!> \author  Matt Hoffman/Xylar Asay-Davis
!> \date    16 March 2012
!> \details
!>  This routine initializes the SIA ice velocity solver.
!
!-----------------------------------------------------------------------

   subroutine li_sia_finalize(domain, err)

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


   !--------------------------------------------------------------------

   end subroutine li_sia_finalize



   ! private subroutines




!***********************************************************************

end module li_sia

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
