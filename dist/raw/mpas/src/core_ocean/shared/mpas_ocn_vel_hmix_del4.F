! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_vel_hmix_del4
!
!> \brief Ocean horizontal mixing - biharmonic parameterization
!> \author Mark Petersen, Doug Jacobsen, Todd Ringler
!> \date   September 2011
!> \details
!>  This module contains routines and variables for computing
!>  horizontal mixing tendencies using a biharmonic formulation.
!
!-----------------------------------------------------------------------

module ocn_vel_hmix_del4

   use mpas_timer
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_threading
   use mpas_vector_operations
   use mpas_matrix_operations
   use mpas_tensor_operations
   use ocn_constants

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

   public :: ocn_vel_hmix_del4_tend, &
             ocn_vel_hmix_del4_tensor_tend, &
             ocn_vel_hmix_del4_init

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   logical :: hmixDel4On       !< local flag to determine whether del4 c

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_vel_hmix_del4_tend
!
!> \brief   Computes tendency term for biharmonic horizontal momentum mi
!> \author  Mark Petersen, Doug Jacobsen, Todd Ringler
!> \date    September 2011
!> \details
!>  This routine computes the horizontal mixing tendency for momentum
!>  based on a biharmonic form for the mixing.  This mixing tendency
!>  takes the form  \f$-\nu_4 \nabla^4 u\f$
!>  but is computed as
!>  \f$\nabla^2 u = \nabla divergence + k \times \nabla relativeVorticit
!>  applied recursively.
!>  This formulation is only valid for constant \f$\nu_4\f$ .
!
!-----------------------------------------------------------------------

   subroutine ocn_vel_hmix_del4_tend(meshPool, scratchPool, divergence, 

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         divergence      !< Input: velocity divergence

      type (mpas_pool_type), intent(in) :: scratchPool !< Input: scratch

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         relativeVorticity       !< Input: relative vorticity

      type (mpas_pool_type), intent(in) :: &
         meshPool           !< Input: mesh information

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         tend       !< Input/Output: velocity tendency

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

      integer :: iEdge, cell1, cell2, vertex1, vertex2, k, i
      integer :: iCell, iVertex, nEdges, nCells, nVertices
      integer, pointer :: nVertLevels, vertexDegree
      integer, dimension(:), pointer :: nEdgesArray, nCellsArray, nVerti

      integer, dimension(:), pointer :: maxLevelEdgeTop, maxLevelVertexT
            maxLevelCell, nEdgesOnCell
      integer, dimension(:,:), pointer :: cellsOnEdge, verticesOnEdge, e
                                          edgeSignOnCell


      real (kind=RKIND) :: u_diffusion, invAreaCell1, invAreaCell2, invA
            invAreaTri2, invDcEdge, invDvEdge, r_tmp
      real (kind=RKIND), dimension(:), pointer :: dcEdge, dvEdge, areaTr
            meshScalingDel4, areaCell

      real (kind=RKIND), dimension(:,:), pointer :: delsq_divergence, de
      type (field2DReal), pointer :: delsq_uField, delsq_divergenceField

      real (kind=RKIND), pointer :: config_mom_del4, config_mom_del4_div

      err = 0

      if(.not.hmixDel4On) return

      call mpas_timer_start("vel del4")

      call mpas_pool_get_config(ocnConfigs, 'config_mom_del4', config_mo
      call mpas_pool_get_config(ocnConfigs, 'config_mom_del4_div_factor'

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_dimension(meshPool, 'nEdgesArray', nEdgesArray)
      call mpas_pool_get_dimension(meshPool, 'nVerticesArray', nVertices
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(meshPool, 'vertexDegree', vertexDegre

      call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelEdge
      call mpas_pool_get_array(meshPool, 'maxLevelVertexTop', maxLevelVe
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'verticesOnEdge', verticesOnEdg
      call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
      call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
      call mpas_pool_get_array(meshPool, 'areaTriangle', areaTriangle)
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
      call mpas_pool_get_array(meshPool, 'meshScalingDel4', meshScalingD
      call mpas_pool_get_array(meshPool, 'edgeMask', edgeMask)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'edgesOnVertex', edgesOnVertex)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'edgeSignOnVertex', edgeSignOnV
      call mpas_pool_get_array(meshPool, 'edgeSignOnCell', edgeSignOnCel

      call mpas_pool_get_field(scratchPool, 'delsq_u', delsq_uField)
      call mpas_pool_get_field(scratchPool, 'delsq_divergence', delsq_di
      call mpas_pool_get_field(scratchPool, 'delsq_relativeVorticity', d
      call mpas_allocate_scratch_field(delsq_uField, .true., .false.)
      call mpas_allocate_scratch_field(delsq_divergenceField, .true., .f
      call mpas_allocate_scratch_field(delsq_relativeVorticityField, .tr
      call mpas_threading_barrier()

      delsq_u => delsq_uField % array
      delsq_divergence => delsq_divergenceField % array
      delsq_relativeVorticity => delsq_relativeVorticityField % array

      nEdges = nEdgesArray( 3 )

      !Compute delsq_u
      !$omp do schedule(runtime) private(cell1, cell2, vertex1, vertex2,
      do iEdge = 1, nEdges
         delsq_u(:, iEdge) = 0.0_RKIND
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)

         vertex1 = verticesOnEdge(1,iEdge)
         vertex2 = verticesOnEdge(2,iEdge)

         invDcEdge = 1.0_RKIND / dcEdge(iEdge)
         invDvEdge = 1.0_RKIND / max(dvEdge(iEdge), 0.25_RKIND*dcEdge(iE

         do k=1,maxLevelEdgeTop(iEdge)
            ! Compute \nabla^2 u = \nabla divergence + k \times \nabla r
            delsq_u(k, iEdge) = ( divergence(k,cell2)  - divergence(k,ce
                               -( relativeVorticity(k,vertex2) - relativ
         end do
      end do
      !$omp end do

      nVertices = nVerticesArray( 2 )

      ! Compute delsq_relativeVorticity
      !$omp do schedule(runtime) private(invAreaTri1, i, iEdge, k)
      do iVertex = 1, nVertices
         delsq_relativeVorticity(:, iVertex) = 0.0_RKIND
         invAreaTri1 = 1.0_RKIND / areaTriangle(iVertex)
         do i = 1, vertexDegree
            iEdge = edgesOnVertex(i, iVertex)
            do k = 1, maxLevelVertexTop(iVertex)
               delsq_relativeVorticity(k, iVertex) = delsq_relativeVorti
                                                   * dcEdge(iEdge) * del
            end do
         end do
      end do
      !$omp end do

      nCells = nCellsArray( 2 )

      ! Compute delsq_divergence
      !$omp do schedule(runtime) private(invAreaCell1, i, iEdge, k)
      do iCell = 1, nCells
         delsq_divergence(:, iCell) = 0.0_RKIND
         invAreaCell1 = 1.0_RKIND / areaCell(iCell)
         do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            do k = 1, maxLevelCell(iCell)
               delsq_divergence(k, iCell) = delsq_divergence(k, iCell) -
                                          * delsq_u(k, iEdge) * invAreaC
            end do
         end do
      end do
      !$omp end do

      nEdges = nEdgesArray( 1 )

      ! Compute - \kappa \nabla^4 u
      ! as  \nabla div(\nabla^2 u) + k \times \nabla ( k \cross curl(\na
      !$omp do schedule(runtime) private(cell1, cell2, vertex1, vertex2,
      do iEdge = 1, nEdges
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)
         vertex1 = verticesOnEdge(1,iEdge)
         vertex2 = verticesOnEdge(2,iEdge)

         invDcEdge = 1.0_RKIND / dcEdge(iEdge)
         invDvEdge = 1.0_RKIND / dvEdge(iEdge)
         r_tmp = config_mom_del4 * meshScalingDel4(iEdge)

         do k=1,maxLevelEdgeTop(iEdge)
            u_diffusion = config_mom_del4_div_factor*(delsq_divergence(k
                        - (delsq_relativeVorticity(k,vertex2) - delsq_re

            tend(k,iEdge) = tend(k,iEdge) - edgeMask(k, iEdge) * u_diffu
         end do
      end do
      !$omp end do

      call mpas_threading_barrier()
      call mpas_deallocate_scratch_field(delsq_uField, .true.)
      call mpas_deallocate_scratch_field(delsq_divergenceField, .true.)
      call mpas_deallocate_scratch_field(delsq_relativeVorticityField, .

      call mpas_timer_stop("vel del4")

   !--------------------------------------------------------------------

   end subroutine ocn_vel_hmix_del4_tend!}}}

!***********************************************************************
!
!  routine ocn_vel_hmix_del4_tensor_tend
!
!> \brief   Computes tendency term for Laplacian horizontal momentum mix
!> \author  Mark Petersen
!> \date    July 2013
!> \details
!>  This routine computes the horizontal mixing tendency for momentum
!>  using tensor operations,
!>  based on a Laplacian form for the mixing,
!>  \f$-\nabla\cdot( \sqrt{\nu_4} \nabla(\nabla\cdot( \sqrt{\nu_4} \nabl
!>  where \f$\nu_4\f$ is the del4 viscosity.
!
!-----------------------------------------------------------------------

   subroutine ocn_vel_hmix_del4_tensor_tend(meshPool, normalVelocity, ta

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         normalVelocity     !< Input: velocity normal to an edge

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         tangentialVelocity     !< Input: velocity, tangent to an edge

      type (mpas_pool_type), intent(in) :: &
         meshPool            !< Input: mesh information

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         viscosity       !< Input/Output: viscosity

      type (mpas_pool_type), intent(inout) :: &
         scratchPool !< Input/Output: Scratch structure

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         tend             !< Input/Output: velocity tendency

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

      integer :: iEdge, k, nEdges
      integer, pointer :: nVertLevels
      integer, dimension(:), pointer :: nEdgesArray
      integer, dimension(:), pointer :: maxLevelEdgeTop
      integer, dimension(:,:), pointer :: edgeMask, edgeSignOnCell

      real (kind=RKIND) :: visc4_sqrt
      real (kind=RKIND), dimension(:), pointer :: meshScalingDel4
      real (kind=RKIND), dimension(:,:), pointer :: normalVectorEdge, ta
      real (kind=RKIND), dimension(:,:,:), pointer :: &
         strainRateR3Cell, strainRateR3Edge, divTensorR3Cell, outerProdu

      type (field2DReal), pointer :: normalVectorEdgeField, tangentialVe
      type (field3DReal), pointer :: strainRateR3CellField, strainRateR3

      logical, pointer :: config_use_mom_del4_tensor
      real (kind=RKIND), pointer :: config_mom_del4_tensor


      !-----------------------------------------------------------------
      !
      ! exit if this mixing is not selected
      !
      !-----------------------------------------------------------------

      err = 0

      call mpas_pool_get_config(ocnConfigs, 'config_use_mom_del4_tensor'

      if(.not.config_use_mom_del4_tensor) return

      call mpas_timer_start("vel del4_tensor")

      call mpas_pool_get_config(ocnConfigs, 'config_mom_del4_tensor', co

      call mpas_pool_get_dimension(meshPool, 'nEdgesArray', nEdgesArray)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelEdge
      call mpas_pool_get_array(meshPool, 'meshScalingDel4', meshScalingD
      call mpas_pool_get_array(meshPool, 'edgeMask', edgeMask)
      call mpas_pool_get_array(meshPool, 'edgeSignOnCell', edgeSignOnCel
      call mpas_pool_get_array(meshPool, 'edgeTangentVectors', edgeTange

      call mpas_pool_get_field(scratchPool, 'strainRateR3Cell', strainRa
      call mpas_pool_get_field(scratchPool, 'strainRateR3Edge', strainRa
      call mpas_pool_get_field(scratchPool, 'divTensorR3Cell', divTensor
      call mpas_pool_get_field(scratchPool, 'outerProductEdge', outerPro
      call mpas_pool_get_field(scratchPool, 'normalVectorEdge', normalVe
      call mpas_pool_get_field(scratchPool, 'tangentialVectorEdge', tang

      call mpas_allocate_scratch_field(strainRateR3CellField, .true.)
      call mpas_allocate_scratch_field(strainRateR3EdgeField, .true.)
      call mpas_allocate_scratch_field(divTensorR3CellField, .true.)
      call mpas_allocate_scratch_field(outerProductEdgeField, .true.)
      call mpas_allocate_scratch_field(normalVectorEdgeField, .true.)
      call mpas_allocate_scratch_field(tangentialVectorEdgeField, .true.
      call mpas_threading_barrier()

      strainRateR3Cell => strainRateR3CellField % array
      strainRateR3Edge => strainRateR3EdgeField % array
      divTensorR3Cell  => divTensorR3CellField % array
      outerProductEdge => outerProductEdgeField % array
      normalVectorEdge => normalVectorEdgeField % array
      tangentialVectorEdge => tangentialVectorEdgeField % array

      !!!!!!! first div(grad())

      call mpas_strain_rate_R3Cell(normalVelocity, tangentialVelocity, &
         meshPool, edgeSignOnCell, edgeTangentVectors, .true., &
         outerProductEdge, strainRateR3Cell)

      call mpas_matrix_cell_to_edge(strainRateR3Cell, meshPool, .true., 

      ! Need to compute strain rate on all edges
      nEdges = nEdgesArray( size(nEdgesArray) )

      ! The following loop could possibly be reduced to nEdgesSolve
      !$omp do schedule(runtime) private(visc4_sqrt, k)
      do iEdge = 1, nEdges
         visc4_sqrt = sqrt(config_mom_del4_tensor * meshScalingDel4(iEdg
         do k = 1, maxLevelEdgeTop(iEdge)
            strainRateR3Edge(:,k,iEdge) = visc4_sqrt * strainRateR3Edge(
         end do
         ! Impose zero strain rate at land boundaries
         do k = maxLevelEdgeTop(iEdge)+1, nVertLevels
            strainRateR3Edge(:,k,iEdge) = 0.0_RKIND
         end do
      end do
      !$omp end do

      ! may change boundaries to false later
      call mpas_divergence_of_tensor_R3Cell(strainRateR3Edge, meshPool, 

      call mpas_vector_R3Cell_to_2DEdge(divTensorR3Cell, meshPool, edgeT
                                        tangentialVectorEdge)

      !!!!!!! second div(grad())

      call mpas_strain_rate_R3Cell(normalVectorEdge, tangentialVectorEdg
         meshPool, edgeSignOnCell, edgeTangentVectors, .true., &
         outerProductEdge, strainRateR3Cell)

      call mpas_matrix_cell_to_edge(strainRateR3Cell, meshPool, .true., 

      ! The following loop could possibly be reduced to nEdgesSolve
      !$omp do schedule(runtime) private(visc4_sqrt, k)
      do iEdge = 1, nEdges
         visc4_sqrt = sqrt(config_mom_del4_tensor * meshScalingDel4(iEdg
         viscosity(:,iEdge) = viscosity(:,iEdge) + config_mom_del4_tenso
         do k = 1, maxLevelEdgeTop(iEdge)
            strainRateR3Edge(:,k,iEdge) = visc4_sqrt * strainRateR3Edge(
         end do
         ! Impose zero strain rate at land boundaries
         do k = maxLevelEdgeTop(iEdge)+1, nVertLevels
            strainRateR3Edge(:,k,iEdge) = 0.0_RKIND
         end do
      end do
      !$omp end do

      ! may change boundaries to false later
      call mpas_divergence_of_tensor_R3Cell(strainRateR3Edge, meshPool, 

      call mpas_vector_R3Cell_to_normalVectorEdge(divTensorR3Cell, meshP

      ! only need to compute tendency on owned edges
      nEdges = nEdgesArray( 1 )

      ! The following loop could possibly be reduced to nEdgesSolve
      !$omp do schedule(runtime) private(k)
      do iEdge = 1,nEdges
         do k = 1,maxLevelEdgeTop(iEdge)
            tend(k,iEdge) = tend(k,iEdge) - edgeMask(k, iEdge) * normalV
         end do
      end do
      !$omp end do

      call mpas_threading_barrier()
      call mpas_deallocate_scratch_field(strainRateR3CellField, .true.)
      call mpas_deallocate_scratch_field(strainRateR3EdgeField, .true.)
      call mpas_deallocate_scratch_field(divTensorR3CellField, .true.)
      call mpas_deallocate_scratch_field(outerProductEdgeField, .true.)
      call mpas_deallocate_scratch_field(normalVectorEdgeField, .true.)
      call mpas_deallocate_scratch_field(tangentialVectorEdgeField, .tru

      call mpas_timer_stop("vel del4_tensor")

   !--------------------------------------------------------------------

   end subroutine ocn_vel_hmix_del4_tensor_tend!}}}

!***********************************************************************
!
!  routine ocn_vel_hmix_del4_init
!
!> \brief   Initializes ocean momentum biharmonic horizontal mixing
!> \author  Mark Petersen, Doug Jacobsen, Todd Ringler
!> \date    September 2011
!> \details
!>  This routine initializes a variety of quantities related to
!>  biharmonic horizontal tracer mixing in the ocean.
!
!-----------------------------------------------------------------------

   subroutine ocn_vel_hmix_del4_init(err)!{{{

   integer, intent(out) :: err !< Output: error flag

   !--------------------------------------------------------------------
   !
   ! set some local module variables based on input config choices
   !
   !--------------------------------------------------------------------

   real (kind=RKIND), pointer :: config_mom_del4
   logical, pointer :: config_use_mom_del4

   err = 0

   call mpas_pool_get_config(ocnConfigs, 'config_mom_del4', config_mom_d
   call mpas_pool_get_config(ocnConfigs, 'config_use_mom_del4', config_u

   hmixDel4On = .false.

   if ( config_mom_del4 > 0.0_RKIND ) then
      hmixDel4On = .true.
   endif

   if(.not.config_use_mom_del4) hmixDel4On = .false.

   !--------------------------------------------------------------------

   end subroutine ocn_vel_hmix_del4_init!}}}

!***********************************************************************

end module ocn_vel_hmix_del4

!||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
