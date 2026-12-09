! Copyright (c) 2015,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  mpas_seaice_advection_incremental_remap
!
!> \brief  incremental remapping transport scheme
!> \author William Lipscomb
!> \date   September 2015
!> \details
!>  This module contains routines for transport of sea-ice mass and trac
!>  using incremental remapping
!
!-----------------------------------------------------------------------

module seaice_advection_incremental_remap

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timer
   use mpas_log, only: mpas_log_write

   use seaice_advection_incremental_remap_tracers, only: &
        tracer_type, &
        tracersHead, &
        seaice_add_tracers_to_linked_list, &
        seaice_set_tracer_array_pointers, &
        seaice_update_tracer_halo

   use seaice_error

   implicit none
   private
   save

   public :: &
        seaice_init_advection_incremental_remap, &
        seaice_run_advection_incremental_remap

   ! variables private to this module

   type :: geometric_avg_cell_type
      real(kind=RKIND), dimension(:), pointer :: x    => null()   ! grid
      real(kind=RKIND), dimension(:), pointer :: y    => null()   ! grid
      real(kind=RKIND), dimension(:), pointer :: xx   => null()   ! grid
      real(kind=RKIND), dimension(:), pointer :: xy   => null()   ! grid
      real(kind=RKIND), dimension(:), pointer :: yy   => null()   ! grid
      real(kind=RKIND), dimension(:), pointer :: xxx  => null()   ! grid
      real(kind=RKIND), dimension(:), pointer :: xxy  => null()   ! grid
      real(kind=RKIND), dimension(:), pointer :: xyy  => null()   ! grid
      real(kind=RKIND), dimension(:), pointer :: yyy  => null()   ! grid
      real(kind=RKIND), dimension(:), pointer :: xxxx => null()   ! grid
      real(kind=RKIND), dimension(:), pointer :: xxxy => null()   ! grid
      real(kind=RKIND), dimension(:), pointer :: xxyy => null()   ! grid
      real(kind=RKIND), dimension(:), pointer :: xyyy => null()   ! grid
      real(kind=RKIND), dimension(:), pointer :: yyyy => null()   ! grid
   end type geometric_avg_cell_type

   ! parameters private to this module
   real(kind=RKIND), parameter :: &
        eps11 = 1.0e-11_RKIND           ! small number (= puny in CICE)

   real(kind=RKIND), parameter :: &
        w1TriangleQP = 1.09951743655321885e-01_RKIND, &  ! weighting fac
        w2TriangleQP = 2.23381589678011389e-01_RKIND     ! (3rd and 4th 

   real(kind=RKIND), parameter :: &                      ! geometric fac
        q1TriangleQP = 9.15762135097710761e-02_RKIND, &  ! (3rd and 4th 
        q2TriangleQP = 8.16847572980458514e-01_RKIND, &
        q3TriangleQP = 1.08103018168070275e-01_RKIND, &
        q4TriangleQP = 4.45948490915965612e-01_RKIND

   integer, pointer :: &
        nQuadPoints   ! number of triangle quadrature points
                      ! = 6 for exact integration of polynomials up to d
                      ! = 3 for exact integration of polynomials up to d

   real(kind=RKIND), dimension(:), allocatable ::   &
        weightQuadPoint                               ! weighting factor

   ! local diagnostic indices and IDs
   ! These are included for writing detailed diagnostic output for indiv
   integer :: ctest, etest, vtest   ! local cell, edge and vertex indice
   logical :: ctestOnProc,  etestOnProc,  vtestOnProc     ! true if ctes
                                                          ! Note: Can be
   integer :: ctestBlockID, etestBlockID, vtestBlockID    ! ID for block

   ! global indices for diagnostic cells, edges and vertices
   ! Uncomment to choose appropriate values for specific meshes

   ! default values that should work on any mesh
   integer, parameter :: ctestGlobal = 1
   integer, parameter :: etestGlobal = 1
   integer, parameter :: vtestGlobal = 1

   ! planar quad
!   integer, parameter :: ctestGlobal = 3244    ! test cell for planar q
!   integer, parameter :: etestGlobal = 6529    ! test edge for planar q
!   integer, parameter :: vtestGlobal = 3366    ! test vertex for planar

   ! planar hex
!   integer, parameter :: ctestGlobal = 3240     ! test cell for planar 
!   integer, parameter :: etestGlobal = 9801     ! test edge for planer 
!   integer, parameter :: vtestGlobal = 6720     ! test vertex for plana

   ! spherical quad (gx3)
!   integer, parameter :: ctestGlobal = 1        ! test cell for spheric
!   integer, parameter :: etestGlobal = 13898    ! test edge for spheric
!   integer, parameter :: vtestGlobal = 1        ! test vertex for spher
!!   integer, parameter :: ctestGlobal = 5411    ! test cell for spheric
!!   integer, parameter :: etestGlobal = 5706    ! test edge for spheric
!!   integer, parameter :: vtestGlobal = 5511    ! test vertex for spher

   ! spherical quad (gx1)
!   integer, parameter :: ctestGlobal = 2         ! test cell for spheri
!   integer, parameter :: etestGlobal = 124953    ! test edge for spheri
!   integer, parameter :: vtestGlobal = 2         ! test vertex for sphe
!!   integer, parameter :: ctestGlobal = 51157    ! test cell for spheri
!!   integer, parameter :: etestGlobal = 126267   ! test edge for spheri
!!   integer, parameter :: vtestGlobal = 52059    ! test vertex for sphe

   ! spherical hex (2562 mesh)
!   integer, parameter :: ctestGlobal = 3          ! test cell for spher
!   integer, parameter :: etestGlobal = 473        ! test edge for spher
!   integer, parameter :: vtestGlobal = 12         ! test vertex for sph
!!   integer, parameter :: ctestGlobal = 2354       ! test cell for sphe
!!   integer, parameter :: etestGlobal = 3473       ! test edge for sphe
!!   integer, parameter :: vtestGlobal = 2585       ! test vertex for sp

   integer, parameter :: iCatTest = 1
   integer, parameter :: iLayerTest = 1

   ! verbose options; set to true for extensive diagnostic output
   ! WHL: I often debug with verboseInit/Run/Construct/Geometry/Fluxes/G
!   logical, parameter :: verboseInit = .true.
!   logical, parameter :: verboseRun = .true.
!   logical, parameter :: verboseConstruct = .true.
!   logical, parameter :: verboseGeometry = .true.
!   logical, parameter :: verboseFluxes = .true.
!   logical, parameter :: verboseGlobal = .true.
   logical, parameter :: verboseInit = .false.
   logical, parameter :: verboseRun = .false.
   logical, parameter :: verboseConstruct = .false.
   logical, parameter :: verboseGeometry = .false.
   logical, parameter :: verboseFluxes = .false.
   logical, parameter :: verboseGlobal = .false.
   logical, parameter :: verboseGeomAvg = .false.

   logical :: first_call = .true.  ! set to false after the first call

contains

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine seaice_init_advection_incremental_remap
!
!> \brief MPAS-Seaice incremental remapping initialization
!> \author William Lipscomb
!> \date   March 2015
!> \details
!>  Given input mesh quantities, this routine computes some geometric
!>  quantities required for incremental remapping.
!
!-----------------------------------------------------------------------

  subroutine seaice_init_advection_incremental_remap(domain)

    use mpas_rbf_interpolation, only: mpas_rbf_interp_initialize
    use mpas_vector_reconstruction, only: mpas_init_reconstruct
    use seaice_advection_incremental_remap_tracers, only: &
         seaice_init_update_tracer_halo_exch_group

    type (domain_type), intent(inout) :: &
         domain !< Input/Output:

    ! local variables

    type(block_type), pointer :: block

    type (mpas_pool_type), pointer :: meshPool
    type (mpas_pool_type), pointer :: rotatedMeshPool
    type (mpas_pool_type), pointer :: incrementalRemapPool
    type (mpas_pool_type), pointer :: configPool

    real(kind=RKIND), dimension(:,:), pointer ::  &
         xVertexOnCell, yVertexOnCell,  & ! local x/y coordinates of ver
         xVertexOnEdge, yVertexOnEdge     ! local x/y coordinates of ver

    type(geometric_avg_cell_type), pointer :: &
         geomAvgCell          ! derived type holding geometric averages

    integer, pointer ::   &
         nCells,          &   ! number of cells
         nVertices,       &   ! number of vertices
         nEdges,          &   ! number of edges
         nCellsSolve,     &   ! number of locally owned cells
         nVerticesSolve,  &   ! number of locally owned vertices
         nEdgesSolve,     &   ! number of locally owned edges
         maxEdges,        &   ! max number of edges per cell
         vertexDegree         ! number of edges that meet at each vertex

    integer, dimension(:), pointer :: &
         nEdgesOnCell,      & ! number of edges for each cell
         remapEdge            ! = 1 if IR fluxes need to be computed acr
                              ! = 1 for all edges of locally owned cells

    integer, dimension(:,:), pointer ::  &
         cellsOnCell,       & ! index for each neighbor cell of a given 
         edgesOnCell,       & ! index for each edge of a given cell
         verticesOnCell,    & ! index for each vertex of a given cell
         verticesOnEdge,    & ! index for each vertex of a given edge
         cellsOnEdge,       & ! index for each cell on a given edge
         cellsOnVertex,     & ! index for each cell on a given vertex
         edgesOnVertex,     & ! index for each edge neighbor of a given 
         cellsOnEdgeRemap,  & ! cell index for each cell neighbor of a g
                              !  including cells that share a vertex wit
         edgesOnEdgeRemap     ! edge index for nearest edge neighbors of
                              ! (i.e., those sharing a vertex with the e

    real(kind=RKIND), dimension(:), pointer :: &
         areaCell,      &  ! cell area
         dcEdge,        &  ! distance between the 2 cell centers on each
         dvEdge            ! distance between the 2 vertices of an edge

    real(kind=RKIND), dimension(:), pointer :: &
         xCell, yCell, zCell,         & ! global coordinates of cell cen
         xVertex, yVertex, zVertex,   & ! global coordinates of vertices
         xEdge, yEdge, zEdge            ! global coordinates of edge mid

    real(kind=RKIND), dimension(:), pointer :: &
         xCellRotate, yCellRotate, zCellRotate,         & ! rotated glob
         xVertexRotate, yVertexRotate, zVertexRotate,   & ! rotated glob
         xEdgeRotate, yEdgeRotate, zEdgeRotate            ! rotated glob

    real(kind=RKIND), dimension(:), pointer :: &
         minLengthEdgesOnVertex         ! minimum length of the edges on
                                        ! used for CFL diagnostics

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         transGlobalToCell,    &  ! 3x3 matrix for transforming vectors 
         transGlobalToVertex,  &  ! 3x3 matrix for transforming vectors 
         transGlobalToEdge        ! 3x3 matrix for transforming vectors 

    !Note: The matrices transCellToGlobal, transVertexToGlobal and trans
    !      but they are computed just in case.
    real(kind=RKIND), dimension(:,:,:), pointer :: &
         transCellToGlobal,    &  ! 3x3 matrix for transforming vectors 
         transVertexToGlobal,  &  ! 3x3 matrix for transforming vectors 
         transEdgeToGlobal        ! 3x3 matrix for transforming vectors 

    real(kind=RKIND), dimension(:,:,:), pointer ::  &
         coeffsReconstruct        ! coefficients for reconstructing edge

    logical, pointer :: &
         on_a_sphere,                & ! if true, then the mesh lives on
         config_rotate_cartesian_grid  ! if true, then rotate the true N

    ! IDs for diagnostics
    integer, dimension(:), pointer ::  &
         indexToCellID,   & ! global index for each cell on a block
         indexToVertexID, & ! global index for each vertex on a block
         indexToEdgeID      ! global index for each edge on a block

    integer :: i, n, iCell, iEdge, iVertex, iCellNeighbor, iEdgeNeighbor
    integer :: iVertexOnCell, iEdgeOnCell, iCellOnEdge, iCellOnCell, iVe
    integer :: nCellsOnEdgeRemap, nEdgesOnEdgeRemap, nVerticesOnEdgeRema

    character(len=strKIND) :: &
         errorMessage ! error message for critical error

    ! check the number of halos against the vertex degree
    call check_halo_layer_number(domain)

    if (verboseInit) then
       call mpas_log_write(' ')
       call mpas_log_write('In seaice_init_advection_incremental_remap')
       call mpas_log_write('Add tracers to linked list')
    endif

    ! construct a linked list of tracers
    call seaice_add_tracers_to_linked_list(domain)

    ! set up halo exchange group
    call seaice_init_update_tracer_halo_exch_group(tracersHead, domain)

    ! assign pointers
    block => domain % blocklist

    ! loop over the blocks in the domain

    do while (associated(block))

       if (verboseInit) call mpas_log_write('Get arrays from pools')

       ! get pools
       call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
       call mpas_pool_get_subpool(block % structs, 'rotated_mesh', rotat
       call mpas_pool_get_subpool(block % structs, 'incremental_remap', 

       ! get config options
       configPool => block % configs
       call mpas_pool_get_config(configPool, 'config_rotate_cartesian_gr
       call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)

       if (verboseInit) call mpas_log_write('rotate = $l', logicArgs=(/c

       ! get mesh dimensions
       call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
       call mpas_pool_get_dimension(meshPool, 'nVertices', nVertices)
       call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
       call mpas_pool_get_dimension(meshPool, 'maxEdges', maxEdges)
       call mpas_pool_get_dimension(meshPool, 'vertexDegree', vertexDegr
       call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve
       call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolve
       call mpas_pool_get_dimension(meshPool, 'nVerticesSolve', nVertice

       ! get some mesh arrays
       call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
       call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
       call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
       call mpas_pool_get_array(meshPool, 'verticesOnCell', verticesOnCe
       call mpas_pool_get_array(meshPool, 'verticesOnEdge', verticesOnEd
       call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
       call mpas_pool_get_array(meshPool, 'cellsOnVertex', cellsOnVertex
       call mpas_pool_get_array(meshPool, 'edgesOnVertex', edgesOnVertex
       call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
       call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
       call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
       call mpas_pool_get_array(meshPool, 'xCell', xCell)
       call mpas_pool_get_array(meshPool, 'yCell', yCell)
       call mpas_pool_get_array(meshPool, 'zCell', zCell)
       call mpas_pool_get_array(meshPool, 'xVertex', xVertex)
       call mpas_pool_get_array(meshPool, 'yVertex', yVertex)
       call mpas_pool_get_array(meshPool, 'zVertex', zVertex)
       call mpas_pool_get_array(meshPool, 'xEdge', xEdge)
       call mpas_pool_get_array(meshPool, 'yEdge', yEdge)
       call mpas_pool_get_array(meshPool, 'zEdge', zEdge)
       call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellID
       call mpas_pool_get_array(meshPool, 'indexToVertexID', indexToVert
       call mpas_pool_get_array(meshPool, 'indexToEdgeID', indexToEdgeID

       ! If on a rotated spherical grid, get arrays for rotated cell, ve
       ! These vectors will be rotated to put the North and South Poles 
       ! After rotation, we will assign the standard pointers (without t
       !  to these vectors so that subroutine arguments are the same wit

       if (config_rotate_cartesian_grid .and. on_a_sphere) then
          call mpas_pool_get_array(rotatedMeshPool, 'xCellRotate', xCell
          call mpas_pool_get_array(rotatedMeshPool, 'yCellRotate', yCell
          call mpas_pool_get_array(rotatedMeshPool, 'zCellRotate', zCell
          call mpas_pool_get_array(rotatedMeshPool, 'xVertexRotate', xVe
          call mpas_pool_get_array(rotatedMeshPool, 'yVertexRotate', yVe
          call mpas_pool_get_array(rotatedMeshPool, 'zVertexRotate', zVe
          call mpas_pool_get_array(rotatedMeshPool, 'xEdgeRotate', xEdge
          call mpas_pool_get_array(rotatedMeshPool, 'yEdgeRotate', yEdge
          call mpas_pool_get_array(rotatedMeshPool, 'zEdgeRotate', zEdge
       endif

       ! get IR arrays
       allocate(geomAvgCell)
       call get_incremental_remap_geometry_pointers(geomAvgCell, block)

       call mpas_pool_get_array(incrementalRemapPool, 'transCellToGlobal
       call mpas_pool_get_array(incrementalRemapPool, 'transGlobalToCell
       call mpas_pool_get_array(incrementalRemapPool, 'transVertexToGlob
       call mpas_pool_get_array(incrementalRemapPool, 'transGlobalToVert
       call mpas_pool_get_array(incrementalRemapPool, 'transEdgeToGlobal
       call mpas_pool_get_array(incrementalRemapPool, 'transGlobalToEdge

       call mpas_pool_get_array(incrementalRemapPool, 'xVertexOnCell', x
       call mpas_pool_get_array(incrementalRemapPool, 'yVertexOnCell', y
       call mpas_pool_get_array(incrementalRemapPool, 'xVertexOnEdge', x
       call mpas_pool_get_array(incrementalRemapPool, 'yVertexOnEdge', y

       call mpas_pool_get_array(incrementalRemapPool, 'remapEdge', remap
       call mpas_pool_get_array(incrementalRemapPool, 'cellsOnEdgeRemap'
       call mpas_pool_get_array(incrementalRemapPool, 'edgesOnEdgeRemap'
       call mpas_pool_get_array(incrementalRemapPool, 'minLengthEdgesOnV

       ! Find the local index, block ID and proc ID associated with glob
       ! Note: If ctest/etest/vtest lie on a processor other than the he
       !       only if the code is built in debug mode.

       if (ctestGlobal > 0) then

          call get_local_index(&
               block,          &
               nCells,         &
               indexToCellID,  &
               ctestGlobal,    &
               ctest,          &
               ctestBlockID,   &
               ctestOnProc)

          if (verboseInit) then
             if (ctestOnProc) then
                call mpas_log_write('ctestGlobal: $i, local ctest: $i, b
             else
                call mpas_log_write('Not on this proc: ctestGlobal = $i'
             endif
          endif

       endif   ! ctestGlobal > 0

       if (etestGlobal > 0) then

          call get_local_index(&
               block,          &
               nEdges,         &
               indexToEdgeID,  &
               etestGlobal,    &
               etest,          &
               etestBlockID,   &
               etestOnProc)

          if (verboseInit) then
             if (etestOnProc) then
                call mpas_log_write('etestGlobal: $i, local etest: $i, b
             else
                call mpas_log_write('Not on this proc: etestGlobal = $i'
             endif
          endif

       endif   ! etestGlobal > 0

       if (vtestGlobal > 0) then

          call get_local_index(&
               block,          &
               nVertices,      &
               indexToVertexID,&
               vtestGlobal,    &
               vtest,          &
               vtestBlockID,   &
               vtestOnProc)

          if (verboseInit) then
             if (vtestOnProc) then
                call mpas_log_write('vtestGlobal: $i, local vtest: $i, b
             else
                call mpas_log_write('Not on this proc: vtestGlobal =', i
             endif
          endif

       endif   ! vtestGlobal > 0

       ! If on a rotated spherical grid, then rotate the global vectors 

       if (config_rotate_cartesian_grid .and. on_a_sphere) then

          call rotate_global_vectors(&
               xCell,       yCell,       zCell, &
               xCellRotate, yCellRotate, zCellRotate, &
               nCells)

          call rotate_global_vectors(&
               xVertex,       yVertex,       zVertex, &
               xVertexRotate, yVertexRotate, zVertexRotate, &
               nVertices)

          call rotate_global_vectors(&
               xEdge,       yEdge,       zEdge, &
               xEdgeRotate, yEdgeRotate, zEdgeRotate, &
               nEdges)

          if (verboseInit) then
             call mpas_log_write(' ')
             call mpas_log_write('Rotated the global Cell, Vertex and Ed
             if (ctestOnProc .and. block % localBlockID == ctestBlockID)
                iCell = ctest
                call mpas_log_write('iCell, xCell, yCell, zCell: $i $r $
                                     intArgs=(/iCell/), realArgs=(/xCell
                call mpas_log_write('Rotated iCell, xCell, yCell, zCell:
                                     intArgs=(/iCell/), realArgs=(/xCell
             endif
          endif

          ! We do not need the unrotated vectors again in this subroutin
          !  to point to the rotated vectors.

          xCell => xCellRotate
          yCell => yCellRotate
          zCell => zCellRotate
          xEdge => xEdgeRotate
          yEdge => yEdgeRotate
          zEdge => zEdgeRotate
          xVertex => xVertexRotate
          yVertex => yVertexRotate
          zVertex => zVertexRotate

       endif  ! config_rotate_cartesian_grid and on_a_sphere

       ! set up some matrices for transformation between global coordina

       if (on_a_sphere) then

          call define_local_to_global_transformations(&
               xCell, yCell, zCell,  &
               nCells,               &
               transCellToGlobal,    &
               transGlobalToCell)

          call define_local_to_global_transformations(&
               xVertex, yVertex, zVertex,  &
               nVertices,                  &
               transVertexToGlobal,        &
               transGlobalToVertex)

          call define_local_to_global_transformations(&
               xEdge, yEdge, zEdge,  &
               nEdges,               &
               transEdgeToGlobal,    &
               transGlobalToEdge)

          if (verboseInit .and. ctestOnProc .and. block % localBlockID =
             iCell = ctest
             call mpas_log_write(' ')
             call mpas_log_write('Defined local to global transformation
             call mpas_log_write(' ')
             call mpas_log_write('iCell, transCellToGlobal')
             do n = 1, 3
                do j = 1, size(transCellToGlobal,2)
                   call mpas_log_write('$i %i $r', intArgs=(/n,j/), real
                enddo ! j
             enddo
             call mpas_log_write(' ')
             call mpas_log_write('iCell, transGlobalToCell')
             do n = 1, 3
                do j = 1, size(transCellToGlobal,2)
                   call mpas_log_write('$i %i $r', intArgs=(/n,j/), real
                enddo ! j
             enddo
          endif

       endif   ! on a sphere

       ! compute local vertex coordinates relative to cell center
       ! Note: This calculation could be done in subroutine get_geometry
       !       but I kept it separate in case we want to make it availab
       call get_vertex_on_cell_coordinates(&
            nCells,                       &
            nEdgesOnCell,                 &
            verticesOnCell,               &
            xVertex, yVertex, zVertex,    &
            xCell,   yCell,   zCell,      &
            on_a_sphere,                  &
            transGlobalToCell,            &
            xVertexOnCell, yVertexOnCell)

       ! compute other geometric data structures used for IR
       call get_geometry_incremental_remap(&
            nEdges,                    &
            nVertices,                 &
            nCells,                    &
            nCellsSolve,               &
            nEdgesOnCell,              &
            maxEdges,                  &
            xCell,   yCell,   zCell,   &
            xVertex, yVertex, zVertex, &
            xEdge,   yEdge,   zEdge,   &
            indexToEdgeID,             &
            vertexDegree,              &
            cellsOnEdge,               &
            verticesOnEdge,            &
            verticesOnCell,            &
            edgesOnCell,               &
            edgesOnVertex,             &
            cellsOnVertex,             &
            xVertexOnCell, yVertexOnCell, &
            on_a_sphere,               &
            transGlobalToEdge,         &
            transGlobalToVertex,       &
            remapEdge,                 &
            cellsOnEdgeRemap,          &
            edgesOnEdgeRemap,          &
            xVertexOnEdge, yVertexOnEdge, &
            minLengthEdgesOnVertex)

       ! Write diagnostics for the test cell
       if (verboseInit .and. ctestOnProc .and. block % localBlockID == c

          iCell = ctest
          call mpas_log_write(' ')
          call mpas_log_write('iCell (local ID, global ID) = $i $i', int

          call mpas_log_write(' ')
          call mpas_log_write('cellsOnCell:')
          do iCellOnCell = 1, nEdgesOnCell(iCell)
             call mpas_log_write('$i $i $i', &
                  intArgs=(/ iCellOnCell, cellsOnCell(iCellOnCell, iCell
                             indexToCellID(cellsOnCell(iCellOnCell,iCell
          enddo

          call mpas_log_write(' ')
          call mpas_log_write('edgesOnCell:')
          do iEdgeOnCell = 1, nEdgesOnCell(iCell)
             call mpas_log_write('$i $i $i', &
                  intArgs=(/iEdgeOnCell, edgesOnCell(iEdgeOnCell, iCell)
                            indexToEdgeID(edgesOnCell(iEdgeOnCell,iCell)
          enddo

          call mpas_log_write(' ')
          call mpas_log_write('verticesOnCell:')
          do iVertexOnCell = 1, nEdgesOnCell(iCell)
             call mpas_log_write('$i $i $i', &
                  intArgs=(/iVertexOnCell, verticesOnCell(iVertexOnCell,
                            indexToVertexID(verticesOnCell(iVertexOnCell
          enddo

          call mpas_log_write(' ')
          call mpas_log_write('xVertexOnCell, yVertexOnCell:')
          do iVertexOnCell = 1, nEdgesOnCell(iCell)
             call mpas_log_write('$i $r $r', &
                  intArgs=(/iVertexOnCell/), realArgs=(/xVertexOnCell(iV
                            yVertexOnCell(iVertexOnCell, iCell) /))
          enddo

       endif   ! ctestOnProc & ctestBlockID

       ! Write diagnostics for the test edge
       if (verboseInit .and. etestOnProc .and. block % localBlockID == e

          iEdge = etest
          call mpas_log_write(' ')
          call mpas_log_write('iEdge (local ID, global ID) = $i $i', int

          call mpas_log_write(' ')
          call mpas_log_write('cellsOnEdge:')
          do iCellOnEdge = 1, 2
             call mpas_log_write('$i $i $i', &
                  intArgs=(/iCellOnEdge, cellsOnEdge(iCellOnEdge, iEdge)
                            indexToCellID(cellsOnEdge(iCellOnEdge, iEdge
          enddo

          call mpas_log_write(' ')
          call mpas_log_write('verticesOnEdge:')
          do iVertexOnEdge = 1, 2
             call mpas_log_write('$i $i $i', &
                  intArgs=(/iVertexOnEdge, verticesOnEdge(iVertexOnEdge,
                            indexToVertexID(verticesOnEdge(iVertexOnEdge
          enddo

          if (vertexDegree == 3) then   ! hex mesh
             nCellsOnEdgeRemap = 4
             nEdgesOnEdgeRemap = 4
             nVerticesOnEdgeRemap = 6
          elseif (vertexDegree == 4) then   ! quad mesh
             nCellsOnEdgeRemap = 6
             nEdgesOnEdgeRemap = 6
             nVerticesOnEdgeRemap = 8
          endif

          call mpas_log_write(' ')
          call mpas_log_write('cellsOnEdgeRemap:')
          do iCellOnEdge = 1, nCellsOnEdgeRemap
             iCellNeighbor = cellsOnEdgeRemap(iCellOnEdge,iEdge)
             if (iCellNeighbor >= 1) then
                call mpas_log_write('$i $i $i', intArgs=(/iCellOnEdge, i
             else  ! no global ID if local ID = 0
                call mpas_log_write('$i $i', intArgs=(/iCellOnEdge, iCel
             endif
          enddo

          call mpas_log_write(' ')
          call mpas_log_write('edgesOnEdgeRemap:')
          do iEdgeOnEdge = 1, nEdgesOnEdgeRemap
             iEdgeNeighbor = edgesOnEdgeRemap(iEdgeOnEdge,iEdge)
             if (iEdgeNeighbor >= 1) then
                call mpas_log_write('$i $i $i', intArgs=(/iEdgeOnEdge, i
             else  ! no global ID if local ID = 0
                call mpas_log_write('$i $i', intArgs=(/iEdgeOnEdge, iEdg
             endif
          enddo

          call mpas_log_write(' ')
          call mpas_log_write('xVertexOnEdge, yVertexOnEdge: $i', intArg
          call mpas_log_write('vertex, x, y:')
          do iVertexOnEdge = 1, nVerticesOnEdgeRemap
             call mpas_log_write('$i $r $r', intArgs=(/iVertexOnEdge/), 
                  yVertexOnEdge(iVertexOnEdge,iEdge)/))
          enddo

          call mpas_log_write(' ')

       endif  ! etestOnProc & etestBlockID

       ! Write diagnostics for the test vertex
       if (verboseInit .and. vtestOnProc .and. block % localBlockID == v

          iVertex = vtest
          call mpas_log_write(' ')
          call mpas_log_write('iVertex (local ID, global ID) = $i $i', i
          call mpas_log_write(' ')
          call mpas_log_write('edgesOnVertex:')
          do iEdgeOnVertex = 1, vertexDegree
             call mpas_log_write('$i $i $i', intArgs=(/iEdgeOnVertex, ed
                  indexToEdgeID(edgesOnVertex(iEdgeOnVertex,iVertex))/))
          enddo

       endif

       ! compute geometric means of x, y, xx, xy, yy, etc.

       call compute_geometric_cell_averages(&
            xVertexOnCell, yVertexOnCell,  &
            nCells,                        &
            maxEdges,                      &
            edgesOnCell,                   &
            nEdgesOnCell,                  &
            dcEdge,                        &
            dvEdge,                        &
            geomAvgCell)

       if (verboseInit .and. ctestOnProc .and. block % localBlockID == c
          iCell = ctest
          call mpas_log_write(' ')
          call mpas_log_write('Grid cell averages, iCell = $i', intArgs=
          call mpas_log_write(' ')
          call mpas_log_write('x $r', realArgs=(/geomAvgCell % x(iCell)/
          call mpas_log_write('y $r', realArgs=(/geomAvgCell % y(iCell)/
          call mpas_log_write('xx $r', realArgs=(/geomAvgCell % xx(iCell
          call mpas_log_write('xy $r', realArgs=(/geomAvgCell % xy(iCell
          call mpas_log_write('yy $r', realArgs=(/geomAvgCell % yy(iCell
          call mpas_log_write('xxx $r', realArgs=(/geomAvgCell % xxx(iCe
          call mpas_log_write('xxy $r', realArgs=(/geomAvgCell % xxy(iCe
          call mpas_log_write('xyy $r', realArgs=(/geomAvgCell % xyy(iCe
          call mpas_log_write('yyy $r', realArgs=(/geomAvgCell % yyy(iCe
          call mpas_log_write('xxxx $r', realArgs=(/geomAvgCell % xxxx(i
          call mpas_log_write('xxxy $r', realArgs=(/geomAvgCell % xxxy(i
          call mpas_log_write('xxyy $r', realArgs=(/geomAvgCell % xxyy(i
          call mpas_log_write('xyyy $r', realArgs=(/geomAvgCell % xyyy(i
          call mpas_log_write('yyyy $r', realArgs=(/geomAvgCell % yyyy(i
       endif   ! ctestOnProc & ctestBlockID

       ! compute coefficients needed for reconstructing tracer gradients
       ! Note: This field gets a halo update outside the block loop.
       ! Note: The 3D gradient vector that is computed using these coeff
       !       Cartesian x-y-z space. If working on a rotated sea ice me
       !       before transforming to the local tangent plane.  This is 
       !       subroutines below.
       ! Note: The operator subroutines assume this field is called 'coe
       !       It would be better to call it 'coeffsReconstruct', but th
       !       in the operators.

       call mpas_rbf_interp_initialize(meshPool)
       call mpas_init_reconstruct(meshPool)
       call mpas_pool_get_array(meshPool, 'coeffs_reconstruct', coeffsRe

       if (verboseInit .and. ctestOnProc .and. block % localBlockID == c
          iCell = ctest
          call mpas_log_write(' ')
          call mpas_log_write('Reconstruction coefficients, iCell = $i',
          call mpas_log_write(' ')
          do iEdgeOnCell = 1, nEdgesOnCell(iCell)
             do j = 1, size(coeffsReconstruct, 1)
                call mpas_log_write('$i $i $r', &
                     intArgs=(/iEdgeOnCell, j/), realArgs=(/coeffsRecons
             enddo ! j
          enddo
       endif   ! ctestOnProc & ctestBlockID

       ! clean up
       deallocate(geomAvgCell)

       block => block % next

    enddo  ! associated(block)

    ! Do a halo update for the reconstruction coefficients.
    ! Otherwise the coefficients are zero in halo cells.
    call MPAS_dmpar_field_halo_exch(domain, 'coeffs_reconstruct')

    ! get the number of points for triangle quadrature
    ! = 6 for exact integration of polynomials up to degree 4
    ! = 3 for exact integration of polynomials up to degree 2
    call mpas_pool_get_dimension(meshPool, 'nQuadPoints', nQuadPoints)

    ! set weights for triangle quadrature

    allocate(weightQuadPoint(nQuadPoints))
    if (nQuadPoints == 3) then
       weightQuadPoint(:) = 1.0_RKIND / 3.0_RKIND
    elseif (nQuadPoints == 6) then
       weightQuadPoint(1:3) = w1TriangleQP    ! 0.010995...
       weightQuadPoint(4:6) = w2TriangleQP    ! 0.022338...
    else
       call mpas_log_write('ERROR: must have nQuadPoints = 3 or 6 for IR
    endif

    ! check for non-positive cell areas
    ! Note: As of Sept. 2015, the mesh converter tool had a bug that can
    !       for some cells on a spherical quad mesh.
    do iCell = 1, nCellsSolve
       if (areaCell(iCell) <= 0.0_RKIND) then
          call mpas_log_write('IR: Bad cell area, iCell $i, area: $r',&
               MPAS_LOG_CRIT, intArgs=(/iCell/), realArgs=(/areaCell(iCe
       endif
    enddo

    ! uncomment to get a list of cells and edges with local and global I
    if (verboseInit) then
       call mpas_log_write('nCells, nEdges, nVertices: $i $i $i', intArg
       call mpas_log_write('nCellsSolve, nEdgesSolve, nVerticesSolve: $i
       call mpas_log_write(' ')

       !  call mpas_log_write('Cells (local ID, global ID)')
       do iCell = 1, nCells
          !  call mpas_log_write('$i $i', intArgs=(/iCell, indexToCellID
       enddo

       !  call mpas_log_write('Edges (local ID, global ID)')
       do iEdge = 1, nEdges
          !  call mpas_log_write('$i $i', intArgs=(/iEdge, indexToEdgeID
       enddo
    endif

  end subroutine seaice_init_advection_incremental_remap

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine check_halo_layer_number
!
!> \brief Checks the number of halo layers against vertex degree
!> \author Adrian K. Turner
!> \date   5th November 2015
!> \details
!>
!-----------------------------------------------------------------------

  subroutine check_halo_layer_number(domain)

    type (domain_type), intent(inout) :: &
         domain !< Input/Output:

    integer, pointer :: &
         config_num_halos, &
         vertexDegree

    integer :: &
         numHalosOptimal

    ! get the number of halo layers
    call MPAS_pool_get_config(domain % blocklist % configs, "config_num_

    ! get the vertex degree
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "verte

    ! determine the optimal number of halo layers
    if (vertexDegree == 3) then
       numHalosOptimal = 2 ! SCVT grids
    else if (vertexDegree == 4) then
       numHalosOptimal = 3 ! Quad grids
    endif

    ! check the number of halo layers against the vertex degree
    if (config_num_halos < numHalosOptimal) then

       ! too few layers
       call mpas_log_write("IR: too few halo layers for incremental rema
       call mpas_log_write("-- vertexDegree:     $i", MPAS_LOG_ERR, intA
       call mpas_log_write("-- config_num_halos: $i", MPAS_LOG_ERR, intA
       call mpas_log_write("-- numHalosOptimal:  $i", MPAS_LOG_ERR, intA
       call mpas_log_write("MPAS-seaice: IR too few halo layers for incr

    else if (config_num_halos > numHalosOptimal) then

       ! too many layers
       call mpas_log_write("Warning: too many halo layers for incrementa
       call mpas_log_write("-- vertexDegree:     $i", MPAS_LOG_WARN, int
       call mpas_log_write("-- config_num_halos: $i", MPAS_LOG_WARN, int
       call mpas_log_write("-- numHalosOptimal:  $i", MPAS_LOG_WARN, int

    endif

  end subroutine check_halo_layer_number

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine get_local_index
!
!> \brief  find local index, blockID and procID given a global index
!> \author William Lipscomb
!> \date   June 2015
!> \details
!>  This routine finds the local index, block ID and proc ID for an elem
!>  (edge, vertex or cell), given the global index.
!-----------------------------------------------------------------------

  subroutine get_local_index(&
       block,              &
       nElements,          &
       indexToElementID,   &
       testElementGlobal,  &
       testElementLocal,   &
       testBlockID,        &
       testOnProc)

    type(block_type), intent(in) :: block

    integer, intent(in) :: &
         nElements             !< Input:  number of elements (cells, ver

    integer, dimension(:), intent(in) ::  &
         indexToElementID      !< Input:  global index corresponding to 

    integer, intent(in) ::  &
         testElementGlobal     !< Input:  global index for test element

    integer, intent(out) ::  &
         testElementLocal, &   !< Output: local index for test element
         testBlockId           !< Output: block ID for test element

    logical, intent(out) ::  &
         testOnProc            !< Output: true if testElementGlobal is o

    integer :: iElement

    ! initialize output
    testElementLocal = 0
    testBlockID = -999  ! not 0, because 0 is an actual block ID
    testOnProc = .false.

    ! loop over elements and check whether the test element is on this b

    do iElement = 1, nElements
       if (indexToElementID(iElement) == testElementGlobal) then
          testElementLocal = iElement
          testBlockID = block % localBlockID
          testOnProc = .true.
       endif
    enddo

  end subroutine get_local_index

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine rotate_global_vectors
!
!> \brief  rotate global vectors through 90 degrees
!> \author William Lipscomb
!> \date   June 2015
!> \details
!>  This routine rotates global vectors through 90 degrees such that the
!>  true poles have z = 0 and the true equator has x = 0.
!>  It is similar to seaice_grid_rotation_forward, except that it operat
!>  on a global array instead of a single vector.
!-----------------------------------------------------------------------

  subroutine rotate_global_vectors(&
       xElement,       yElement,       zElement, &
       xElementRotate, yElementRotate, zElementRotate, &
       nElements)

    real(kind=RKIND), dimension(:), intent(in) :: &
         xElement, yElement, zElement   !< Input: components of a global
                                        !         to an element (cell, v

    real(kind=RKIND), dimension(:), intent(out) :: &
         xElementRotate, yElementRotate, zElementRotate   !< Output: glo

    integer, intent(in) :: nElements    ! number of elements

    integer :: iElement

    ! Rotate the vectors by 90 degrees, such that the true North Pole go
    ! and the true South Pole to (1,0,0).  The true equator will have x 

    do iElement = 1, nElements

       xElementRotate(iElement) = -zElement(iElement)
       yElementRotate(iElement) =  yElement(iElement)
       zElementRotate(iElement) =  xElement(iElement)

    enddo

  end subroutine rotate_global_vectors

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine define_local_to_global_transformations
!
!> \brief  compute matrices for transforming between local and global co
!> \author William Lipscomb
!> \date   April 2015
!> \details
!>  This routine computes 3x3 matrices for transforming between global x
!>  and local coordinates based at a cell center, vertex or edge.
!
!-----------------------------------------------------------------------

  subroutine define_local_to_global_transformations(&
       xGlobal, yGlobal, zGlobal,  &
       nElements,                  &
       transLocalToGlobal,         &
       transGlobalToLocal)

    real(kind=RKIND), dimension(nElements), intent(in) ::  &
         xGlobal, yGlobal, zGlobal  !< Input: global coordinates of poin

    integer, intent(in) :: &
         nElements                  !< Input: number of points (typicall

    real(kind=RKIND), dimension(3, 3, nElements), intent(out) ::  &
         transLocalToGlobal         !< Output: 3 x 3 matrix for transfor

    real(kind=RKIND), dimension(3, 3, nElements), intent(out) ::  &
         transGlobalToLocal         !< Output: 3 x 3 matrix for transfor

    ! local variables

    integer :: iElement

    real(kind=RKIND), dimension(3,3) :: &
         unitVectorGlobal,       &  ! unit vectors for global coordinate
         unitVectorLocal            ! unit vectors for local coordinate 
                                    ! (expressed in global coordinates)

    transLocalToGlobal(:,:,:) = 0.0_RKIND
    transGlobalToLocal(:,:,:) = 0.0_RKIND

    ! set unit vectors for the global coordinate system

    ! global x
    unitVectorGlobal(1,1) = 1.0_RKIND
    unitVectorGlobal(2,1) = 0.0_RKIND
    unitVectorGlobal(3,1) = 0.0_RKIND

    ! global y
    unitVectorGlobal(1,2) = 0.0_RKIND
    unitVectorGlobal(2,2) = 1.0_RKIND
    unitVectorGlobal(3,2) = 0.0_RKIND

    ! global z
    unitVectorGlobal(1,3) = 0.0_RKIND
    unitVectorGlobal(2,3) = 0.0_RKIND
    unitVectorGlobal(3,3) = 1.0_RKIND

    do iElement = 1, nElements

       ! compute unit vectors for the local coordinate system
       ! Note: If using a rotating Cartesian grid, then the input global

       ! local vertical
       ! this is the same as the vector from the center of the sphere to
       unitVectorLocal(1,3) = xGlobal(iElement)
       unitVectorLocal(2,3) = yGlobal(iElement)
       unitVectorLocal(3,3) = zGlobal(iElement)
       call unit_vector_3d(unitVectorLocal(:,3))

       if (abs(xGlobal(iElement)**2 + yGlobal(iElement)**2) > eps11) the

          ! local east
          ! this is obtained by a 90-degree rotation of (xGlobal, yGloba

          unitVectorLocal(1,1) = -yGlobal(iElement)
          unitVectorLocal(2,1) =  xGlobal(iElement)
          unitVectorLocal(3,1) =  0.0_RKIND
          call unit_vector_3d(unitVectorLocal(:,1))

          ! local north
          ! this is found by taking the cross product of the local verti
          call cross_product_3d(unitVectorLocal(:,3), unitVectorLocal(:,

       else  ! xGlobal = yGlobal = 0; at a pole

          ! take local east and local north to lie in a plane parallel t
          if (zGlobal(iElement) > 0.0_RKIND) then  ! North Pole
             unitVectorLocal(:,1) = unitVectorGlobal(:,1)
             unitVectorLocal(:,2) = unitVectorGlobal(:,2)
          else   ! South Pole (reverse the order of east and north to ob
             unitVectorLocal(:,1) = unitVectorGlobal(:,2)
             unitVectorLocal(:,2) = unitVectorGlobal(:,1)
          endif

       endif   ! at the pole or not

       ! compute matrix for transforming from local to global coordinate
       transLocalToGlobal(:,:,iElement) = matmul(transpose(unitVectorGlo

       ! compute matrix for transforming from local to global coordinate
       transGlobalToLocal(:,:,iElement) = matmul(transpose(unitVectorLoc

    enddo   ! iElement

  end subroutine define_local_to_global_transformations

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine get_geometry_incremental_remap
!
!> \brief MPAS-Seaice find various mesh-related quantities for increment
!> \author William Lipscomb
!> \date   May 2015
!> \details
!>  This routine finds several mesh quantities needed for incremental re
!>  (1) cellsOnEdgeRemap, which is like cellsOnEdge but includes additio
!>  (2) edgesOnEdgeRemap, which is like edgesOnEdge but includes fewer e
!>  (3) xVertexOnEdge, yVertexOnEdge, the local x/y coordinates of the v
!>      of each edge included in edgesOnEdgeRemap
!>  (4) minLengthEdgesOnVertex, which is used to detect potential CFL vi
!>  It also checks that cell 1 is in the left half-plane (and cell 2 in 
!>   half-plane) for each edge.
!>  See the diagrams below for labeling conventions.
!-----------------------------------------------------------------------

  subroutine get_geometry_incremental_remap(&
       nEdges,                    &
       nVertices,                 &
       nCells,                    &
       nCellsSolve,               &
       nEdgesOnCell,              &
       maxEdges,                  &
       xCell,   yCell,   zCell,   &
       xVertex, yVertex, zVertex, &
       xEdge,   yEdge,   zEdge,   &
       indexToEdgeID,             &
       vertexDegree,              &
       cellsOnEdge,               &
       verticesOnEdge,            &
       verticesOnCell,            &
       edgesOnCell,               &
       edgesOnVertex,             &
       cellsOnVertex,             &
       xVertexOnCell, yVertexOnCell, &
       on_a_sphere,               &
       transGlobalToEdge,         &
       transGlobalToVertex,       &
       remapEdge,                 &
       cellsOnEdgeRemap,          &
       edgesOnEdgeRemap,          &
       xVertexOnEdge, yVertexOnEdge, &
       minLengthEdgesOnVertex)

       !----------------------------------------------------------------
       !                                                                
       ! The IR edge-numbering and cell-numbering conventions are as fol
       ! The main edge (E0) has vertices V1 and V2 and is shared by cell
       ! C1 lies in the left half-plane of the vector pointing from C1 t
       ! Edges E1 and E2 lie on C1, and edges E3 and E4 lie on C2.      
       ! C3 is the cell sharing V1 with the main edge, and C4 is the cel
       ! Vertices 3-6 lie on the distant ends of edges 1-4, respectively
       !                                                                
       !                       V3                       V4              
       !                        \                       /               
       !                         \                     /                
       !                          \E1      C1       E2/                 
       !                           \                 /                  
       !                    C3      \V1___________V2/      C4           
       !                            /      E0       \                   
       !                           /                 \                  
       !                          /E3      C2       E4\                 
       !                         /                     \                
       !                        /                       \               
       !                       V5                       V6              
       !                                                                
       ! On a quad mesh (vertexDegree = 4), we add the 2 edges that are 
       ! (E5 containing V1/V7 and E6 containing V2/V8).                 
       ! We also add two cells that share a vertex with the main edge (C
       !                                                                
       !                             V3            V4                   
       !                             |             |                    
       !                             |             |                    
       !                    C3       |E1    C1     |E2     C4           
       !                             |             |                    
       !                V7 _________ |V1___________|V2_________V8       
       !                       E5    |      E0     |     E6             
       !                             |             |                    
       !                    C5       |E3    C2     |E4     C6           
       !                             |             |                    
       !                             |             |                    
       !                             V5            V6                   
       !                                                                
       !----------------------------------------------------------------

    integer, intent(in) :: &
         nEdges,         & !< Input: number of edges
         nVertices,      & !< Input: number of vertices
         nCells,         & !< Input: number of locally owned cells
         nCellsSolve,    & !< Input: number of cells
         maxEdges,       & !< Input: max number of edges (and vertices) 
         vertexDegree      !< Input: number of edges that meet at each v

    integer, dimension(:), intent(in) ::  &
         nEdgesOnCell      !< Input: number of edges of each cell

    real(kind=RKIND), dimension(:), intent(in) ::  &
         xCell,   yCell,   zCell,    & !< Input: global coordinates of c
         xVertex, yVertex, zVertex,  & !< Input: global coordinates of v
         xEdge,   yEdge,   zEdge       !< Input: global coordinates of e

    integer, dimension(:), intent(in) ::  &
         indexToEdgeID     !< Input: global index for each edge on a blo

    integer, dimension(:,:), intent(in) :: &
         cellsOnEdge,    & !< Input: index for each cell sharing a given
         verticesOnEdge, & !< Input: index for each vertex of a given ed
         verticesOnCell, & !< Input: index for each vertex of a given ce
         edgesOnVertex,  & !< Input: index for each edge neighbor of a g
         edgesOnCell,    & !< Input: index for each edge of a given cell
         cellsOnVertex     !< Input: cell index for each cell of a given

    real(kind=RKIND), dimension(:,:), intent(in) ::  &
         xVertexOnCell,  & !< Output: x (east) coordinate of vertex rela
         yVertexOnCell     !< Output: y (north) coordinate of vertex rel

    logical, intent(in) ::  &
         on_a_sphere       !< Input: if true, then the mesh lives on the

    real(kind=RKIND), dimension(3, 3, nEdges), intent(in) ::  &
         transGlobalToEdge    !< Input:  3 x 3 matrix for transforming f

    real(kind=RKIND), dimension(3, 3, nEdges), intent(in) ::  &
         transGlobalToVertex  !< Input:  3 x 3 matrix for transforming f

    !Note: remapEdge could be a logical array, but logical fields are no
    integer, dimension(:), intent(out) :: &
         remapEdge          !< Output: = 1 if IR fluxes need to be compu
                            !         (i.e., = 1 for all edges of locall

    integer, dimension(:,:), intent(out) ::  &
         cellsOnEdgeRemap, &!< Output: index for each cell neighbor of a
                            !          including cells that share a vert
         edgesOnEdgeRemap   !< Output: index for nearest edge neighbors 

    real(kind=RKIND), dimension(:,:), intent(out) ::  &
         xVertexOnEdge,  &  !< Output: x (east) coordinate of vertex rel
         yVertexOnEdge      !< Output: y (north) coordinate of vertex re

    real(kind=RKIND), dimension(:), intent(out) :: &
         minLengthEdgesOnVertex     !< Output: minimum length of the edg

    ! local variables

    integer :: iEdge, iVertex, iCell, iMainVertex, iSideVertex, iVertex1
    integer :: iVertexOnEdge, iCellOnVertex, iVertexOnCell, iEdgeOnEdge,
    integer :: iMainEdgeOnCell
    integer :: iCellNeighbor, iEdgeNeighbor

    real(kind=RKIND), dimension(2) :: cellCenter   ! x/y coordinates of 
    real(kind=RKIND), dimension(3) :: workVector   ! x/y/z coordinates o

    real(kind=RKIND) :: xVector, yVector, edgeLength

    real(kind=RKIND), dimension(2,2) :: &
         edgeVertex    ! x/y coordinates of each of 2 vertices on an edg

    integer :: count, m, m1, m2, n, n1

    integer :: nEdgesOnEdgeRemap

    logical :: newRemapEdge  ! true if this edge is to be added to edges

    character(len=strKIND) :: &
         errorMessage ! error message for abort

    ! Identify edges of locally owned cells.  These are the edges that r

    remapEdge(:) = 0
    do iCell = 1, nCellsSolve
       do iEdgeOnCell = 1, nEdgesOnCell(iCell)
          iEdge = edgesOnCell(iEdgeOnCell,iCell)
          remapEdge(iEdge) = 1
       enddo
    enddo   ! iCell

    ! Exclude edges that do not have cell neighbors on each side.
    ! This amounts to a no-flux condition at any global boundary
    ! (unless halo cells exist beyond the boundary).

    do iEdge = 1, nEdges
       if (remapEdge(iEdge) == 1) then
          do iCellOnEdge = 1, 2
             iCell = cellsOnEdge(iCellOnEdge,iEdge)
             if (iCell < 1 .or. iCell > nCells) then
                remapEdge(iEdge) = 0
!!                call mpas_log_write('Excluding edge, iedge (local, glo
!!                call mpas_log_write('Cell neighbors: $i $i', intArgs=(
                exit
             endif   ! cell neighbor does not exist
          enddo   ! iCellOnEdge
       endif
    enddo

    if (verboseInit) then
!!       call mpas_log_write('Edges not used for IR:')
       do iEdge = 1, nEdges
          if (remapEdge(iEdge) == 0) then
!!             call mpas_log_write('$i', intArgs=(/iEdge/))
          endif
       enddo
    endif

    ! Make sure cell 1 is in the left half-plane (implying that cell 2 i
    !  for each edge.  This should be true for MPAS-conforming meshes.
    ! If this check fails, then the user will need to apply the mpas mes

    if (on_a_sphere) then

       ! loop over edges
       do iEdge = 1, nEdges
          if (remapEdge(iEdge) == 1) then

             do iVertexOnEdge = 1, 2

                ! Compute coordinates of this vertex (relative to the ed
                iVertex = verticesOnEdge(iVertexOnEdge,iEdge)

                workVector(1) = xVertex(iVertex) - xEdge(iEdge)
                workVector(2) = yVertex(iVertex) - yEdge(iEdge)
                workVector(3) = zVertex(iVertex) - zEdge(iEdge)

                ! transform to coordinates of iEdge
                edgeVertex(1,iVertexOnEdge) = transGlobalToEdge(1,1,iEdg
                                            + transGlobalToEdge(1,2,iEdg
                                            + transGlobalToEdge(1,3,iEdg

                edgeVertex(2,iVertexOnEdge) = transGlobalToEdge(2,1,iEdg
                                            + transGlobalToEdge(2,2,iEdg
                                            + transGlobalToEdge(2,3,iEdg

             enddo   ! iVertexOnEdge

             ! compute global coordinates of the center of neighboring c

             iCell = cellsOnEdge(1,iEdge)

             if (iCell >= 1 .and. iCell <= nCells) then  ! neighbor cell

                workVector(1) = xCell(iCell) - xEdge(iEdge)
                workVector(2) = yCell(iCell) - yEdge(iEdge)
                workVector(3) = zCell(iCell) - zEdge(iEdge)

                ! transform to coordinates of iEdge
                cellCenter(1) = transGlobalToEdge(1,1,iEdge) * workVecto
                              + transGlobalToEdge(1,2,iEdge) * workVecto
                              + transGlobalToEdge(1,3,iEdge) * workVecto

                cellCenter(2) = transGlobalToEdge(2,1,iEdge) * workVecto
                              + transGlobalToEdge(2,2,iEdge) * workVecto
                              + transGlobalToEdge(2,3,iEdge) * workVecto

                ! find whether this cell center is in the left half-plan
                if (point_in_half_plane(edgeVertex(:,1), edgeVertex(:,2)
                   ! cell 1 is in the left half-plane, as required
                else
                   call mpas_log_write('cell 1 is not in the left half-p
                        MPAS_LOG_ERR, intArgs=(/iEdge, indexToEdgeID(iEd
                   call mpas_log_write('edgeVertex(:,1): $r', MPAS_LOG_E
                   call mpas_log_write('edgeVertex(:,2): $r', MPAS_LOG_E
                   call mpas_log_write('cellCenter(:): $r', MPAS_LOG_ERR
                   call mpas_log_write('IR: '//trim(errorMessage), MPAS_
                endif

             endif  ! neighbor cell exists

          endif  ! remapEdge = 1
       enddo  ! iEdge

    else   ! on a plane

       do iEdge = 1, nEdges
          if (remapEdge(iEdge) == 1) then

             do iVertexOnEdge = 1, 2

                iVertex = verticesOnEdge(iVertexOnEdge,iEdge)

                edgeVertex(1,iVertexOnEdge) = xVertex(iVertex) - xEdge(i
                edgeVertex(2,iVertexOnEdge) = yVertex(iVertex) - yEdge(i

             enddo   ! iVertexOnEdge

             iCell = cellsOnEdge(1,iEdge)

             if (iCell >= 1 .and. iCell <= nCells) then  ! neighbor cell

                cellCenter(1) = xCell(iCell) - xEdge(iEdge)
                cellCenter(2) = yCell(iCell) - yEdge(iEdge)

                ! find whether this cell center is in the left half plan
                if (point_in_half_plane(edgeVertex(:,1), edgeVertex(:,2)
                   ! cell 1 is in the left half-plane, as required
                else
                   call mpas_log_write('cell 1 is not in the left half-p
                        MPAS_LOG_ERR, intArgs=(/iEdge, indexToEdgeID(iEd
                   call mpas_log_write('edgeVertex(:,1): $r', MPAS_LOG_E
                   call mpas_log_write('edgeVertex(:,2): $r', MPAS_LOG_E
                   call mpas_log_write('cellCenter(:): $r', MPAS_LOG_CRI
                endif

             endif  ! neighbor cell exists

          endif   ! remapEdge = 1
       enddo   ! iEdge

    endif   ! on a sphere

    ! Compute indices of each edge neighbor of each edge: i.e., each edg
    !  with a given edge (4 edge neighbors for hexes, 6 for quads).
    ! Also compute indices of each cell neighbor of each edge: i.e., eac
    !  of a given edge (4 cell neighbors for hexes, 6 for quads).
    ! Note: This can get tricky at a global boundary. If a cell or edge 
    !        to the main edge does not exist, it receives index 0, nCell
    !       I have tried to write this in a way that we find all the cel
    !        even if some neighbor cells and edges do not exist.

    edgesOnEdgeRemap(:,:) = 0
    cellsOnEdgeRemap(:,:) = 0

    ! loop over edges
    do iEdge = 1, nEdges
       if (remapEdge(iEdge) == 1) then  ! this edge is a boundary of a l
                                        ! (but might be on the global bo

          ! identify the 2 cells that share the edge
          do iCellOnEdge = 1, 2
             iCell = cellsOnEdge(iCellOnEdge,iEdge)
             cellsOnEdgeRemap(iCellOnEdge,iEdge) = iCell   ! C1, then C2
          enddo

          ! Identify the side edges (4 for a hex mesh, 6 for a quad mesh
          ! Note: I first coded a method looping over edgesOnVertex for 
          !       However, that method fails if there are non-existent e
          !        pushed to the end of the array, as can happen using t
          !       The following method (using edgesOnCell) is less elega
          !        in the required order as shown in the diagrams above.

          ! loop over the 2 cells on the edge
          do iCellOnEdge = 1, 2

             iCell = cellsOnEdge(iCellOnEdge,iEdge)

             if (iCell >= 1 .and. iCell <= nCells) then  ! this cell exi

                ! Of the several edges of cell 1, identify the one that 

                do iEdgeOnCell = 1, nEdgesOnCell(iCell)
                   if (edgesOnCell(iEdgeOnCell,iCell) == iEdge) then
                      iMainEdgeOnCell = iEdgeOnCell
                      exit
                   endif
                enddo

                ! Having found the index of iEdgeOnCell corresponding to
                !  neighboring edges on iCell that share a vertex with i
                !  (E3 and E4 for C2).

                if (iCellOnEdge == 1) then

                   ! find E1
                   iEdgeOnCell = iMainEdgeOnCell - 1
                   if (iEdgeOnCell < 1) iEdgeOnCell = iEdgeOnCell + nEdg
                   edgesOnEdgeRemap(1,iEdge) = edgesOnCell(iEdgeOnCell,i

                   ! find E2
                   iEdgeOnCell = iMainEdgeOnCell + 1
                   if (iEdgeOnCell > nEdgesOnCell(iCell)) iEdgeOnCell = 
                   edgesOnEdgeRemap(2,iEdge) = edgesOnCell(iEdgeOnCell,i

                elseif (iCellOnEdge == 2) then

                   ! find E3
                   iEdgeOnCell = iMainEdgeOnCell + 1
                   if (iEdgeOnCell > nEdgesOnCell(iCell)) iEdgeOnCell = 
                   edgesOnEdgeRemap(3,iEdge) = edgesOnCell(iEdgeOnCell,i

                   ! find E4
                   iEdgeOnCell = iMainEdgeOnCell - 1
                   if (iEdgeOnCell < 1) iEdgeOnCell = iEdgeOnCell + nEdg
                   edgesOnEdgeRemap(4,iEdge) = edgesOnCell(iEdgeOnCell,i

                endif  ! iCellOnEdge

             endif  ! this cell exists

          enddo  ! iCellOnEdge

          ! For quad meshes, we still need to pick up E5 and E6, which s

          if (vertexDegree == 4) then  ! quad mesh

             do iVertexOnEdge = 1, 2

                iVertex = verticesOnEdge(iVertexOnEdge,iEdge)  ! V1 or V

                ! Of the 4 edges meeting at this vertex, find the one th
                do iEdgeOnVertex = 1, vertexDegree  ! loop through candi
                   iEdgeNeighbor = edgesOnVertex(iEdgeOnVertex,iVertex)
                   if (iEdgeNeighbor >= 1 .and. iEdgeNeighbor <= nEdges)
                      newRemapEdge = .true.  ! true until found to be fa
                      do iEdgeOnEdge = 1, 4  ! loop over the 4 remap edg
                         if (iEdgeNeighbor == edgesOnEdgeRemap(iEdgeOnEd
                              iEdgeNeighbor == iEdge) then  ! already pi
                            newRemapEdge = .false.
                            exit   ! exit loop over iEdgeOnEdgeRemap
                         endif
                      enddo   ! iEdgeOnEdgeRemap
                      ! If we get this far and newRemapEdge = true, then
                      if (newRemapEdge) then
                         edgesOnEdgeRemap(iVertexOnEdge+4,iEdge) = iEdge
                         exit   ! exit loop over iEdgeOnVertex
                      endif
                   endif   ! this is a real edge
                enddo

             enddo   ! iVertexOnEdge

          endif   ! vertexDegree = 4 (quad mesh)

          ! At this point we have C1 and C2, along with all the side edg
          ! Finally, find C3, C4 and (on quad mesh) C5 and C6
          ! V1 lies on C3 (and C5); V2 lies on C4 (and C6)

          if (vertexDegree == 3) then  ! hex mesh

             ! initialize cellsOnEdgeRemap to nCells+1 (in case no cell 
             cellsOnEdgeRemap(3:4,iEdge) = nCells + 1

             do iVertexOnEdge = 1, 2

                ! if E1 (or E2) exists, find the other cell (apart from 
                ! else if E3 (or E4) exists, find the other cell (apart 

                iEdgeNeighbor = edgesOnEdgeRemap(iVertexOnEdge,iEdge)  !
                if (iEdgeNeighbor < 1 .or. iEdgeNeighbor > nEdges) then 
                   iEdgeNeighbor = edgesOnEdgeRemap(iVertexOnEdge+2,iEdg
                endif

                ! look for a cell that lies on this edge and is not C1 o
                do iCellOnEdge = 1, 2
                   iCellNeighbor = cellsOnEdge(iCellOnEdge,iEdgeNeighbor
                   if (iCellNeighbor >= 1 .and. iCellNeighbor <= nCells)
                      if (iCellNeighbor /= cellsOnEdgeRemap(1,iEdge) .an
                          iCellNeighbor /= cellsOnEdgeRemap(2,iEdge)) th
                         cellsOnEdgeRemap(iVertexOnEdge+2,iEdge) = iCell
                      endif
                   endif
                enddo

             enddo  ! iVertexOnEdge

          elseif (vertexDegree == 4) then   ! quad mesh

             ! initialize cellsOnEdgeRemap to nCells+1 (in case no cell 
             cellsOnEdgeRemap(3:6,iEdge) = nCells + 1

             do iVertexOnEdge = 1, 2

                ! if E1 (or E2) exists, find the other cell (apart from 
                iEdgeNeighbor = edgesOnEdgeRemap(iVertexOnEdge,iEdge)  !
                if (iEdgeNeighbor >= 1 .and. iEdgeNeighbor <= nEdges) th
                   ! look for a cell that lies on this edge and is not C
                   do iCellOnEdge = 1, 2
                      iCellNeighbor = cellsOnEdge(iCellOnEdge,iEdgeNeigh
                      if (iCellNeighbor >= 1 .and. iCellNeighbor <= nCel
                         if (iCellNeighbor /= cellsOnEdgeRemap(1,iEdge))
                            cellsOnEdgeRemap(iVertexOnEdge+2,iEdge) = iC
                         endif
                      endif
                   enddo  ! iCellOnEdge
                endif  ! E1 (or E2) exists

                ! if E3 (or E4) exists, find the other cell (apart from 
                iEdgeNeighbor = edgesOnEdgeRemap(iVertexOnEdge+2,iEdge) 
                if (iEdgeNeighbor >= 1 .and. iEdgeNeighbor <= nEdges) th
                   ! look for a cell that lies on this edge and is not C
                   do iCellOnEdge = 1, 2
                      iCellNeighbor = cellsOnEdge(iCellOnEdge,iEdgeNeigh
                      if (iCellNeighbor >= 1 .and. iCellNeighbor <= nCel
                         if (iCellNeighbor /= cellsOnEdgeRemap(2,iEdge))
                            cellsOnEdgeRemap(iVertexOnEdge+4,iEdge) = iC
                         endif
                      endif

                   enddo  ! iCellOnEdge

                endif  ! E1 (or E2) exists

             enddo  ! iVertexOnEdge

          endif  ! vertexDegree

       endif  ! remapEdge = 1
    enddo  ! iEdge

    ! compute vertex coordinates relative to each edge

    if (vertexDegree == 3) then   ! hex mesh
       nEdgesOnEdgeRemap = 4
    elseif (vertexDegree == 4) then   ! quad mesh
       nEdgesOnEdgeRemap = 6
    endif

    if (on_a_sphere) then

       ! first loop: compute the local x/y coordinates of the 2 vertices
       ! Note: This loop is not limited to edges with remapEdge = 1, bec
       !       some values in cells without remapEdge = 1 are needed in 
       ! Note: Previously, the global vectors (x/y/zVertex - x/y/zEdge) 
       !       to the plane, one vertex at a time. This resulted in edge
       !       did not lie exactly halfway between the 2 vertices. With 
       !       below, the edge midpoints (by construction) exactly bisec
       !       joining the 2 vertices in the plane.

       do iEdge = 1, nEdges

          ! Compute a global vector pointing from vertex 1 to vertex 2 o

          iVertex1 = verticesOnEdge(1,iEdge)
          iVertex2 = verticesOnEdge(2,iEdge)

          workVector(1) = xVertex(iVertex2) - xVertex(iVertex1)
          workVector(2) = yVertex(iVertex2) - yVertex(iVertex1)
          workVector(3) = zVertex(iVertex2) - zVertex(iVertex1)

          ! Transform this vector from global to edge-based coordinates
          ! (Ignore the small component in the z direction)

          xVector = transGlobalToEdge(1,1,iEdge) * workVector(1)  &
                  + transGlobalToEdge(1,2,iEdge) * workVector(2)  &
                  + transGlobalToEdge(1,3,iEdge) * workVector(3)

          yVector = transGlobalToEdge(2,1,iEdge) * workVector(1)  &
                  + transGlobalToEdge(2,2,iEdge) * workVector(2)  &
                  + transGlobalToEdge(2,3,iEdge) * workVector(3)

          ! Compute xVertexToEdge and yVertexToEdge such that the edge m
          !  and is exactly halfway between the 2 vertices.

          xVertexOnEdge(1,iEdge) = -0.5_RKIND * xVector
          yVertexOnEdge(1,iEdge) = -0.5_RKIND * yVector

          xVertexOnEdge(2,iEdge) =  0.5_RKIND * xVector
          yVertexOnEdge(2,iEdge) =  0.5_RKIND * yVector

       enddo   ! iEdge

       ! Second loop: For each edge, compute the coordinates of the more
       ! (i.e., those edges that share a single vertex with iEdge).
       ! This is done in a separate loop because we make use of the near
       ! That is, the distance from an edge midpoint to a more distant v
       !  is computed as the sum of (1) the distance to the nearby verte
       !  (2) the distance from the nearby vertex to the distant vertex,
       !  is taken in the reference frame of the neighbor edge.
       ! Note: There are other ways to compute these coordinates, but th
       !       consistency in the angles between departure trajectories 
       !       the point of view of different edge midpoints. Without th
       !       for a departure triangle to have a greater area upon leav
       !       which can result in negative masses.

       do iEdge = 1, nEdges
          if (remapEdge(iEdge) == 1) then

             do iEdgeOnEdge = 1, nEdgesOnEdgeRemap   ! 4 neighbor edges 

                iEdgeNeighbor = edgesOnEdgeRemap(iEdgeOnEdge,iEdge)

                if (iEdgeNeighbor >= 1 .and. iEdgeNeighbor <= nEdges) th

                   ! identify which vertex of the neighbor edge is share
                   do n = 1, 2      ! vertices of iEdge
                      do m = 1, 2   ! vertices of iEdgeNeighbor

                         if (verticesOnEdge(m,iEdgeNeighbor) == vertices

                            ! save the index of the shared vertex, relat
                            n1 = n

                            ! save the index of the shared and distant v
                            if (m == 1) then
                               m1 = 1
                               m2 = 2
                            else ! m = 2
                               m1 = 2
                               m2 = 1
                            endif

                            iMainVertex = verticesOnEdge(n1,iEdge)
                            iSideVertex = verticesOnEdge(m2,iEdgeNeighbo
                            exit

                         endif   ! shared vertex
                      enddo   ! vertices of iEdgeNeighbor
                   enddo   ! vertices of iEdge

                   ! Compute x/yVertexOnEdge for the more distant vertex

                   iVertexOnEdge = 2 + iEdgeOnEdge  ! vertex index = edg

                   xVertexOnEdge(iVertexOnEdge,iEdge) = xVertexOnEdge(n1
                                                     + (xVertexOnEdge(m2
                   yVertexOnEdge(iVertexOnEdge,iEdge) = yVertexOnEdge(n1
                                                     + (yVertexOnEdge(m2

                endif  ! neighbor edge exists

             enddo  ! iEdgeOnEdge

          endif   ! remapEdge
       enddo   ! iEdge

    else  ! on a plane

       do iEdge = 1, nEdges
          if (remapEdge(iEdge) == 1) then

             ! first, compute the local x/y coordinates of the 2 vertice

             do iVertexOnEdge = 1, 2

                iVertex = verticesOnEdge(iVertexOnEdge,iEdge)

                ! Compute a vector pointing from the edge to the vertex

                xVertexOnEdge(iVertexOnEdge,iEdge) = xVertex(iVertex) - 
                yVertexOnEdge(iVertexOnEdge,iEdge) = yVertex(iVertex) - 

             enddo   ! iVertexOnEdge

             ! next, compute the coordinates of the vertices of the neig
             ! (i.e., those that share a vertex with iEdge)

             count = 2   ! 2 vertices already computed above

             do iEdgeOnEdge = 1, nEdgesOnEdgeRemap   ! 4 neighbor edges 

                iEdgeNeighbor = edgesOnEdgeRemap(iEdgeOnEdge,iEdge)

                if (iEdgeNeighbor >= 1 .and. iEdgeNeighbor <= nEdges) th

                   ! identify the side vertex of the neighbor edge
                   do n = 1, 2    ! vertices of iEdge
                      do m = 1, 2   ! vertices of iEdgeNeighbor

                         if (verticesOnEdge(m,iEdgeNeighbor) == vertices

                            ! identify the other vertex of this neighbor
                            if (m == 1) then
                               m2 = 2  ! the other vertex of iEdgeNeighb
                            else ! m = 2
                               m2 = 1
                            endif
                            iVertex = verticesOnEdge(m2,iEdgeNeighbor)
                            count = count + 1
                            exit

                         endif   ! shared vertex

                      enddo   ! vertices of iEdgeNeighbor
                   enddo   ! vertices of iEdge

                   ! Compute a global vector pointing from the midpoint 
                   xVertexOnEdge(count,iEdge) = xVertex(iVertex) - xEdge
                   yVertexOnEdge(count,iEdge) = yVertex(iVertex) - yEdge

                endif   ! neighbor edge exists

             enddo  ! iEdgeOnEdge

          endif   ! remapEdge
       enddo   ! iEdge

    endif  ! on a sphere

    ! Find the minimum length of the edges that meet at each vertex.
    ! This length is used to detect potential CFL violations.

    ! initialize
    minLengthEdgesOnVertex(:) = huge(0.0_RKIND)

    ! loop over vertices
    do iVertex = 1, nVertices

       ! loop over the edges on this vertex (3 for hexes, 4 for quads)
       do iEdgeOnVertex = 1, vertexDegree

          iEdge = edgesOnVertex(iEdgeOnVertex,iVertex)

          if (iEdge >= 1 .and. iEdge <= nEdges) then  ! this edge exists

             ! compute the length of the edge
             ! Note: On a sphere, this length will not exactly equal the
             !       projected onto a local tangent plane, but should be

             iVertex1 = verticesOnEdge(1,iEdge)
             iVertex2 = verticesOnEdge(2,iEdge)

             workVector(1) = xVertex(iVertex2) - xVertex(iVertex1)
             workVector(2) = yVertex(iVertex2) - yVertex(iVertex1)
             workVector(3) = zVertex(iVertex2) - zVertex(iVertex1)

             edgeLength = sqrt(workVector(1)**2 + workVector(2)**2 + wor

             ! adjust the minimum as appropriate
             if (edgeLength < minLengthEdgesOnVertex(iVertex)) &
                  minLengthEdgesOnVertex(iVertex) = edgeLength

!!             if (verboseInit .and. vtestOnProc .and. block % localBloc
!!                call mpas_log_write('iVertex, iEdge, edgeLength, minLe
!!                     intArgs=(/iVertex, iEdge/), realArgs=(/edgeLength
!!             endif

          endif  ! edge exists

       enddo  ! iEdgeOnVertex

    enddo  ! iVertex

  end subroutine get_geometry_incremental_remap

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine get_vertex_on_cell_coordinates
!
!> \brief MPAS-Seaice get vertex coordinates relative to cell centers
!> \author William Lipscomb
!> \date   April 2015
!> \details
!>  This routine computes the coordinates of each vertex of each cell,
!>  in the local tangent plane of the cell center.
!
!-----------------------------------------------------------------------

  subroutine get_vertex_on_cell_coordinates(&
       nCells,                       &
       nEdgesOnCell,                 &
       verticesOnCell,               &
       xVertex, yVertex, zVertex,    &
       xCell,   yCell,   zCell,      &
       on_a_sphere,                  &
       transGlobalToCell,            &
       xVertexOnCell, yVertexOnCell)

    integer, intent(in) ::  &
         nCells            !< Input: number of cells

    integer, dimension(:), intent(in) ::  &
         nEdgesOnCell      !< Input: number of edges per cell

    integer, dimension(:,:), intent(in) ::  &
         verticesOnCell    !< Input: vertex index for each vertex of a g

    real(kind=RKIND), dimension(:), intent(in) ::  &
         xVertex, yVertex, zVertex,  & !< Input: global coordinates of v
         xCell,   yCell,   zCell       !< Input: global coordinates of e

    logical, intent(in) :: &
         on_a_sphere        !< Input: if true, then the mesh lives on th

    real(kind=RKIND), dimension(:,:,:), intent(in) :: &
         transGlobalToCell  !< Input: 3x3 matrix for transforming vector

    real(kind=RKIND), dimension(:,:), intent(out) ::  &
         xVertexOnCell,  &  !< Output: x (east) coordinate of vertex rel
         yVertexOnCell      !< Output: y (north) coordinate of vertex re

    ! local variables

    integer :: iCell, iVertex, iVertexOnCell, iVertexP1, iVertexP2, iVer

    real(kind=RKIND), dimension(3) :: workVector

    real(kind=RKIND), dimension(2,2) :: &
         edgeVertex         ! x/y coordinates of each vertex on an edge

    real(kind=RKIND), dimension(2) :: &
         nextVertex         ! x/y coordinates of a vertex

    real(kind=RKIND), dimension(3) :: workVector1, workVector2, workVect
    real(kind=RKIND) :: dotProduct, crossProduct

    ! compute vertex coordinates relative to cell center

    if (on_a_sphere) then

       do iCell = 1, nCells

          do iVertexOnCell = 1, nEdgesOnCell(iCell)

             iVertex = verticesOnCell(iVertexOnCell, iCell)

             ! Compute global vector pointing from cell center to vertex

             workVector(1) = xVertex(iVertex) - xCell(iCell)
             workVector(2) = yVertex(iVertex) - yCell(iCell)
             workVector(3) = zVertex(iVertex) - zCell(iCell)

             ! Transform this vector from global to local cell-based coo

             xVertexOnCell(iVertexOnCell,iCell) = transGlobalToCell(1,1,
                                                + transGlobalToCell(1,2,
                                                + transGlobalToCell(1,3,

             yVertexOnCell(iVertexOnCell,iCell) = transGlobalToCell(2,1,
                                                + transGlobalToCell(2,2,
                                                + transGlobalToCell(2,3,

             ! The z component would be computed as follows, but is thro
             ! It is small compared to the x and y components.
!             workVector(3) = transGlobalToCell(3,1,iCell) * workVector(
!                           + transGlobalToCell(3,2,iCell) * workVector(
!                           + transGlobalToCell(3,3,iCell) * workVector(

!             if (iCell == ctest) then
!                call mpas_log_write('Local: $i $r $r $r', &
!                     intArgs=(/iVertexOnCell/), &
!                     realArgs=(/xVertexOnCell(iVertexOnCell,iCell), yVe
!             endif

          enddo  ! VertexOnCell

       enddo     ! iCell

    else  ! on a plane

       do iCell = 1, nCells

          do iVertexOnCell = 1, nEdgesOnCell(iCell)

             iVertex = verticesOnCell(iVertexOnCell, iCell)

             xVertexOnCell(iVertexOnCell,iCell) = xVertex(iVertex) - xCe
             yVertexOnCell(iVertexOnCell,iCell) = yVertex(iVertex) - yCe

          enddo ! iVertexOnCell

       enddo ! iCell

    endif

    ! Bug check - Make sure each cell is convex with vertices ordered co
    ! This should be true for conforming MPAS meshes.

    ! First check for CCW ordering in 3D spherical coordinates

    workVector1(:) = 0.0_RKIND
    workVector2(:) = 0.0_RKIND
    workVector3(:) = 0.0_RKIND

    if (on_a_sphere) then

       do iCell = 1, nCells

          do iVertexOnCell = 1, nEdgesOnCell(iCell)

             ! set the next vertex
             iVertexP1 = iVertexOnCell + 1
             if (iVertexP1 > nEdgesOnCell(iCell)) iVertexP1 = 1

             ! vector from cell center to vertex
             iVertex = verticesOnCell(iVertexOnCell,iCell)
             workVector1(1) = xVertex(iVertex) - xCell(iCell)
             workVector1(2) = yVertex(iVertex) - yCell(iCell)
             workVector1(3) = zVertex(iVertex) - zCell(iCell)

             ! vector from cell center to the next vertex
             iVertex = verticesOnCell(iVertexP1,iCell)
             workVector2(1) = xVertex(iVertex) - xCell(iCell)
             workVector2(2) = yVertex(iVertex) - yCell(iCell)
             workVector2(3) = zVertex(iVertex) - zCell(iCell)

             ! cross product of vector1 and vector 2
             call cross_product_3d(workVector1, workVector2, workVector)

             ! vector from center of Earth to cell center
             workVector3(1) = xCell(iCell)
             workVector3(2) = yCell(iCell)
             workVector3(3) = zCell(iCell)

             ! dot product of the result with vector3

             call dot_product_3d(workVector, workVector3, dotProduct)

             if (dotProduct >= 0.0_RKIND) then
                continue
             else
                call mpas_log_write('IR requires convex cells with verti
                call mpas_log_write('Violation for cell: $i', MPAS_LOG_E
                call mpas_log_write('iVertexOnCell, xVertex, yVertex, zV
                do iVertexCell = 1, nEdgesOnCell(iCell)
                   iVertex = verticesOnCell(iVertexCell,iCell)
                   call mpas_log_write('$i $r $r $r', MPAS_LOG_ERR, &
                        intArgs=(/iVertexCell/), realArgs=(/xVertex(iVer
                enddo
                call mpas_log_write('IR requires convex cells with verti
             endif

          enddo   ! iVertexOnCell

       enddo   ! iCell

       if (verboseInit) call mpas_log_write('CCW ordering of cell vertic

    endif  ! on a sphere

    ! Bug check: Verify CCW ordering on the plane. This makes sure the p

    do iCell = 1, nCells

       do iVertexOnCell = 1, nEdgesOnCell(iCell)

          ! set the next vertex
          iVertexP1 = iVertexOnCell + 1
          if (iVertexP1 > nEdgesOnCell(iCell)) iVertexP1 = 1

          ! vector from cell center to vertex
          workVector1(1) = xVertexOnCell(iVertexOnCell,iCell)
          workVector1(2) = yVertexOnCell(iVertexOnCell,iCell)

          ! vector from cell center to the next vertex
          workVector2(1) = xVertexOnCell(iVertexP1,iCell)
          workVector2(2) = yVertexOnCell(iVertexP1,iCell)

          ! cross product of vector1 and vector 2
          call cross_product_2d(workVector1(1:2), workVector2(1:2), cros

          if (crossProduct >= 0.0_RKIND) then
             continue
          else
             call mpas_log_write('ERROR: IR requires convex cells with v
             call mpas_log_write('Violation for cell: $i', MPAS_LOG_ERR,
             call mpas_log_write('iVertexOnCell, xVertexOnCell, yVertexO
             do iVertexCell = 1, nEdgesOnCell(iCell)
                call mpas_log_write('$i $r $r', MPAS_LOG_ERR, &
                     intArgs=(/iVertexCell/), realArgs=(/xVertexOnCell(i
             enddo
             call mpas_log_write('MPAS-seaice: IR requires convex cells 
                  MPAS_LOG_CRIT)
          endif

       enddo   ! iVertexOnCell

    enddo   ! iCell

    if (verboseInit) call mpas_log_write('CCW ordering of cell vertices 

  end subroutine get_vertex_on_cell_coordinates

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine get_incremental_remap_geometry_pointers
!
!> \brief MPAS-Seaice get pointers to geometric quantities used for IR
!> \author William Lipscomb
!> \date   April 2015
!> \details
!>  This routine assigns pointers to various geometric quantities used
!>  for incremental remapping.
!
!-----------------------------------------------------------------------

  subroutine get_incremental_remap_geometry_pointers(geomAvgCell, block)

    type(geometric_avg_cell_type), pointer :: &
         geomAvgCell       ! derived type holding geometric averages

    type(block_type), intent(in) :: block

    ! local variables

    type (mpas_pool_type), pointer :: incrementalRemapPool

    ! get IR pool
    call MPAS_pool_get_subpool(block % structs, 'incremental_remap', inc

    ! get arrays and assign pointers

    call MPAS_pool_get_array(incrementalRemapPool, 'xAvgCell',     geomA
    call MPAS_pool_get_array(incrementalRemapPool, 'yAvgCell',     geomA
    call MPAS_pool_get_array(incrementalRemapPool, 'xxAvgCell',    geomA
    call MPAS_pool_get_array(incrementalRemapPool, 'xyAvgCell',    geomA
    call MPAS_pool_get_array(incrementalRemapPool, 'yyAvgCell',    geomA
    call MPAS_pool_get_array(incrementalRemapPool, 'xxxAvgCell',   geomA
    call MPAS_pool_get_array(incrementalRemapPool, 'xxyAvgCell',   geomA
    call MPAS_pool_get_array(incrementalRemapPool, 'xyyAvgCell',   geomA
    call MPAS_pool_get_array(incrementalRemapPool, 'yyyAvgCell',   geomA
    call MPAS_pool_get_array(incrementalRemapPool, 'xxxxAvgCell',  geomA
    call MPAS_pool_get_array(incrementalRemapPool, 'xxxyAvgCell',  geomA
    call MPAS_pool_get_array(incrementalRemapPool, 'xxyyAvgCell',  geomA
    call MPAS_pool_get_array(incrementalRemapPool, 'xyyyAvgCell',  geomA
    call MPAS_pool_get_array(incrementalRemapPool, 'yyyyAvgCell',  geomA

  end subroutine get_incremental_remap_geometry_pointers

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine compute_geometric_cell_averages
!
!> \brief MPAS-Seaice compute some geometric averages over each cell for
!> \author William Lipscomb
!> \date   March 2015
!> \details
!>  This routine computes the average values of x, y, x^2, xy, y^2, etc.
!>  for each grid cell, as required for incremental remapping
!
!-----------------------------------------------------------------------

  subroutine compute_geometric_cell_averages(&
       xVertexOnCell, yVertexOnCell,  &
       nCells,                        &
       maxEdges,                      &
       edgesOnCell,                   &
       nEdgesOnCell,                  &
       dcEdge,                        &
       dvEdge,                        &
       geomAvgCell)

    real(kind=RKIND), dimension(:,:), intent(in) ::  &
         xVertexOnCell,  & !< Input: x (east) coordinate of vertex relat
         yVertexOnCell     !< Input: y (north) coordinate of vertex rela

    integer, intent(in) ::  &
         nCells,        &  !< Input: number of cells
         maxEdges          !< Input: maximum number of edges per cell

    integer, dimension(:,:), intent(in) ::  &
         edgesOnCell       !< Input: edge index for each edge of a given

    integer, dimension(:), intent(in) :: &
         nEdgesOnCell      !< Input: number of edges for each cell

    real(kind=RKIND), dimension(:), intent(in) :: &
         dcEdge,        &  !< Input: distance between the 2 cell centers
         dvEdge            !< Input: distance between the 2 vertices of 

    type(geometric_avg_cell_type), pointer :: &
         geomAvgCell       !< Output: derived type holding geometric ave

    ! local variables

    real(kind=RKIND), dimension(maxEdges) :: &
         fracEdgeArea      ! fractional area of the triangle joining the
                           ! (relative to the total cell area)
    real(kind=RKIND) :: &
         sumArea           ! sum of edge areas for a cell

    real(kind=RKIND) :: &
         x1Vertex, y1Vertex, x2Vertex, y2Vertex, x3Vertex, y3Vertex  ! c

    real(kind=RKIND), dimension(6) ::  &
         xQP, yQP,      &  ! x and y coordinates of 6 quadrature points 
         wQP               ! weight assigned to each quadrature point

    real(kind=RKIND) ::    &
         xavg,    yavg,    &    ! geometric averages for a given triangl
         xxavg,   xyavg,   yyavg,    &
         xxxavg,  xxyavg,  xyyavg,  yyyavg,  &
         xxxxavg, xxxyavg, xxyyavg, xyyyavg, yyyyavg

    integer :: n, iCell, iEdge, iEdgeOnCell, iVertexOnCell

    ! loop over cells
    do iCell = 1, nCells

       fracEdgeArea(:) = 0.0_RKIND
       sumArea = 0.0_RKIND

       ! compute the area of the triangle joining the cell center to the
       do iEdgeOnCell = 1, nEdgesOnCell(iCell)

          iEdge = edgesOnCell(iEdgeOnCell, iCell)
          fracEdgeArea(iEdgeOnCell) = 0.25_RKIND * dcEdge(iEdge) * dvEdg
          sumArea = sumArea + fracEdgeArea(iEdgeOnCell)

       enddo

       ! convert this area to a fraction of the total cell area
       do iEdgeOnCell = 1, nEdgesOnCell(iCell)

          fracEdgeArea(iEdgeOnCell) = fracEdgeArea(iEdgeOnCell) / sumAre

       enddo

       ! initialize geometric averages for this cell
       geomAvgCell % x(iCell)    = 0.0_RKIND
       geomAvgCell % y(iCell)    = 0.0_RKIND
       geomAvgCell % xx(iCell)   = 0.0_RKIND
       geomAvgCell % xy(iCell)   = 0.0_RKIND
       geomAvgCell % yy(iCell)   = 0.0_RKIND
       geomAvgCell % xxx(iCell)  = 0.0_RKIND
       geomAvgCell % xxy(iCell)  = 0.0_RKIND
       geomAvgCell % xyy(iCell)  = 0.0_RKIND
       geomAvgCell % yyy(iCell)  = 0.0_RKIND
       geomAvgCell % xxxx(iCell) = 0.0_RKIND
       geomAvgCell % xxxy(iCell) = 0.0_RKIND
       geomAvgCell % xxyy(iCell) = 0.0_RKIND
       geomAvgCell % xyyy(iCell) = 0.0_RKIND
       geomAvgCell % yyyy(iCell) = 0.0_RKIND

       ! loop over edges to compute the cell-average values of x, y, xx,

       do iEdgeOnCell = 1, nEdgesOnCell(iCell)

          ! find the coordinates of the triangle vertices associated wit
          ! Note: Vertex indices lead edge indices, so edge n has vertic
          x1Vertex = 0.0_RKIND   ! cell center
          y1Vertex = 0.0_RKIND

          iVertexOnCell = iEdgeOnCell   ! one vertex of this edge
          x2Vertex = xVertexOnCell(iVertexOnCell, iCell)
          y2Vertex = yVertexOnCell(iVertexOnCell, iCell)

          iVertexOnCell = iEdgeOnCell+1  ! the other vertex of this edge
          if (iVertexOnCell > nEdgesOnCell(iCell)) iVertexOnCell = 1
          x3Vertex = xVertexOnCell(iVertexOnCell, iCell)
          y3Vertex = yVertexOnCell(iVertexOnCell, iCell)

          ! find the coordinates of 6 quadrature points
          ! Note: 6 points are sufficient for exact integration of 4th o

          xQP(1) = q1TriangleQP * x1Vertex + q1TriangleQP * x2Vertex + q
          yQP(1) = q1TriangleQP * y1Vertex + q1TriangleQP * y2Vertex + q

          xQP(2) = q1TriangleQP * x1Vertex + q2TriangleQP * x2Vertex + q
          yQP(2) = q1TriangleQP * y1Vertex + q2TriangleQP * y2Vertex + q

          xQP(3) = q2TriangleQP * x1Vertex + q1TriangleQP * x2Vertex + q
          yQP(3) = q2TriangleQP * y1Vertex + q1TriangleQP * y2Vertex + q

          xQP(4) = q3TriangleQP * x1Vertex + q4TriangleQP * x2Vertex + q
          yQP(4) = q3TriangleQP * y1Vertex + q4TriangleQP * y2Vertex + q

          xQP(5) = q4TriangleQP * x1Vertex + q3TriangleQP * x2Vertex + q
          yQP(5) = q4TriangleQP * y1Vertex + q3TriangleQP * y2Vertex + q

          xQP(6) = q4TriangleQP * x1Vertex + q4TriangleQP * x2Vertex + q
          yQP(6) = q4TriangleQP * y1Vertex + q4TriangleQP * y2Vertex + q

          ! set weight of each quadrature point
          wQP(1:3) = w1TriangleQP
          wQP(4:6) = w2TriangleQP

          if (verboseGeomAvg .and. ctestOnProc) then
             if (iCell == ctest) then
                call mpas_log_write(' ')
                call mpas_log_write('edge = $i', intArgs=(/iEdgeOnCell/)
                call mpas_log_write('x1, y1: $r $r', realArgs=(/x1Vertex
                call mpas_log_write('x2, y2: $r $r', realArgs=(/x2Vertex
                call mpas_log_write('x3, y3: $r $r', realArgs=(/x3Vertex
                call mpas_log_write('quad point x, y, w:')
                do n = 1, 6
                   call mpas_log_write('$i $r $r $r', intArgs=(/n/), rea
                enddo
             endif
          endif

          ! compute geometric averages for this triangle

          xavg = 0.0_RKIND
          yavg = 0.0_RKIND
          xxavg = 0.0_RKIND
          xyavg = 0.0_RKIND
          yyavg = 0.0_RKIND
          xxxavg = 0.0_RKIND
          xxyavg = 0.0_RKIND
          xyyavg = 0.0_RKIND
          yyyavg = 0.0_RKIND
          xxxxavg = 0.0_RKIND
          xxxyavg = 0.0_RKIND
          xxyyavg = 0.0_RKIND
          xyyyavg = 0.0_RKIND
          yyyyavg = 0.0_RKIND

          ! sum over quadrature points
          do n = 1, 6
             xavg    = xavg    + wQP(n) * xqp(n)
             yavg    = yavg    + wQP(n) * yqp(n)
             xxavg   = xxavg   + wQP(n) * xqp(n)**2
             xyavg   = xyavg   + wQP(n) * xqp(n) * yqp(n)
             yyavg   = yyavg   + wQP(n) * yqp(n)**2
             xxxavg  = xxxavg  + wQP(n) * xqp(n)**3
             xxyavg  = xxyavg  + wQP(n) * xqp(n)**2 * yqp(n)
             xyyavg  = xyyavg  + wQP(n) * xqp(n) * yqp(n)**2
             yyyavg  = yyyavg  + wQP(n) * yqp(n)**3
             xxxxavg = xxxxavg + wQP(n) * xqp(n)**4
             xxxyavg = xxxyavg + wQP(n) * xqp(n)**3 * yqp(n)
             xxyyavg = xxyyavg + wQP(n) * xqp(n)**2 * yqp(n)**2
             xyyyavg = xyyyavg + wQP(n) * xqp(n) * yqp(n)**3
             yyyyavg = yyyyavg + wQP(n) * yqp(n)**4
          enddo

          if (verboseGeomAvg .and. ctestOnProc) then
             if (iCell == ctest) then
                call mpas_log_write(' ')
                call mpas_log_write('Averages for edge $i', intArgs=(/iE
                call mpas_log_write('x: $r', realArgs=(/xavg/))
                call mpas_log_write('y: $r', realArgs=(/yavg/))
                call mpas_log_write('xx: $r', realArgs=(/xxavg/))
                call mpas_log_write('xy: $r', realArgs=(/xyavg/))
                call mpas_log_write('yy: $r', realArgs=(/yyavg/))
                call mpas_log_write('xxx: $r', realArgs=(/xxxavg/))
                call mpas_log_write('xxy: $r', realArgs=(/xxyavg/))
                call mpas_log_write('xyy: $r', realArgs=(/xyyavg/))
                call mpas_log_write('yyy: $r', realArgs=(/yyyavg/))
                call mpas_log_write('xxxx: $r', realArgs=(/xxxxavg/))
                call mpas_log_write('xxxy: $r', realArgs=(/xxxyavg/))
                call mpas_log_write('xxyy: $r', realArgs=(/xxyyavg/))
                call mpas_log_write('xyyy: $r', realArgs=(/xyyyavg/))
                call mpas_log_write('yyyy: $r', realArgs=(/yyyyavg/))
             endif
          endif

          ! add this triangle contribution to the cumulative sum for the
          ! weighted by the fractional area of the triangle
          geomAvgCell % x   (iCell) = geomAvgCell % x   (iCell) + fracEd
          geomAvgCell % y   (iCell) = geomAvgCell % y   (iCell) + fracEd
          geomAvgCell % xx  (iCell) = geomAvgCell % xx  (iCell) + fracEd
          geomAvgCell % xy  (iCell) = geomAvgCell % xy  (iCell) + fracEd
          geomAvgCell % yy  (iCell) = geomAvgCell % yy  (iCell) + fracEd
          geomAvgCell % xxx (iCell) = geomAvgCell % xxx (iCell) + fracEd
          geomAvgCell % xxy (iCell) = geomAvgCell % xxy (iCell) + fracEd
          geomAvgCell % xyy (iCell) = geomAvgCell % xyy (iCell) + fracEd
          geomAvgCell % yyy (iCell) = geomAvgCell % yyy (iCell) + fracEd
          geomAvgCell % xxxx(iCell) = geomAvgCell % xxxx(iCell) + fracEd
          geomAvgCell % xxxy(iCell) = geomAvgCell % xxxy(iCell) + fracEd
          geomAvgCell % xxyy(iCell) = geomAvgCell % xxyy(iCell) + fracEd
          geomAvgCell % xyyy(iCell) = geomAvgCell % xyyy(iCell) + fracEd
          geomAvgCell % yyyy(iCell) = geomAvgCell % yyyy(iCell) + fracEd

       enddo  ! iEdgeOnCell

    enddo     ! iCell

  end subroutine compute_geometric_cell_averages

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine seaice_run_advection_incremental_remap
!
!> \brief MPAS-Seaice incremental remapping driver
!> \author William Lipscomb
!> \date   March 2015
!> \details
!>  This routine loops over blocks, setting up tracer data structures
!>  and calling the main incremental remap subroutine for each block
!
!-----------------------------------------------------------------------

  subroutine seaice_run_advection_incremental_remap(&
       domain,      &
       clock,       &
       ierr,        &
       timeLevelIn, &
       updateHaloInitIn,  &
       updateHaloFinalIn)

    use mpas_dmpar

    use seaice_diagnostics, only: &
         seaice_load_balance_timers

    type (domain_type), intent(inout) :: &
         domain    !< Input/Output: domain info

    type (MPAS_Clock_type), intent(in) :: &
         clock     !< Input: clock

    integer, intent(inout) :: &
         ierr      !< Input/Output: error code

    integer, intent(in), optional :: &
         timeLevelIn    !< Input: time level of input fields (1 or 2)

    logical, intent(in), optional :: &
         updateHaloInitIn,   & !< Input: if true, do initial halo update
         updateHaloFinalIn     !< Input: if true, do final halo updates 

    ! Local variables

    integer :: &
         timeLevel, & ! time level of input fields (1 or 2)
         ierrHalo     ! error code for aggregated haslo exchange

    logical :: &
         updateHaloInit,   & ! if true, do initial halo updates for velo
         updateHaloFinal     ! if true, do final halo updates for mass a

    type (mpas_pool_type), pointer :: velocitySolverPool
    type (mpas_pool_type), pointer :: incrementalRemapPool
    type (mpas_pool_type), pointer :: tracerPool

    type(block_type), pointer :: block

    type (dm_info), pointer :: dminfo

    type(tracer_type), pointer :: thisTracer

    real(kind=RKIND), dimension(:,:), pointer ::  &
         workCategoryCell        ! work array with dimension(nCategories

    logical, pointer :: &
         configConservationCheck, &    ! namelist configuration whether 
         configMonotonicityCheck, &    ! namelist configuration whether 
         config_use_halo_exch, &       ! perform halo exchanges
         config_aggregate_halo_exch, & ! perform aggregated halo exchang
         config_reuse_halo_exch        ! reuse halo exchange cell lists

    ! dynamics time step
    real(kind=RKIND), pointer :: &
         dynamicsTimeStep

    ! assign pointers
    dminfo => domain % dminfo

    ! Set time level
    if (present(timeLevelIn)) then
       timeLevel = timeLevelIn
    else
       timeLevel = 1        ! old time by default
    endif

    ! Set logical variables for halo updates

    if (present(updateHaloInitIn)) then
       updateHaloInit = updateHaloInitIn
    else
       updateHaloInit = .true.    ! do initial updates to be safe
    endif

    if (present(updateHaloFinalIn)) then
       updateHaloFinal = updateHaloFinalIn
    else
       updateHaloFinal = .false.  ! another module can take care of halo
    endif

    if (verboseRun) then
       call mpas_log_write(' ')
       call mpas_log_write('In seaice_incremental remap: timeLevel = $i'
    endif

    ! halo updates
    ! NOTE: In order to use incremental_remap_block to update mass and t
    !       correctly for all locally owned cells in a block, the input 
    !       and tracer fields must be up to date in a halo of 2 or more 
    !TODO - Make sure there are at least two layers of halo cells.
    !       (Is this part of the field info?)

    if (updateHaloInit) then

       if (verboseRun) call mpas_log_write('Doing initial halo updates f

       call seaice_load_balance_timers(domain, "advection before")

       call mpas_timer_start("incr remap init halo")
       ! velocity

       call MPAS_pool_get_config(domain % configs, "config_use_halo_exch
       if (config_use_halo_exch) then

          call MPAS_pool_get_config(domain % configs, "config_aggregate_
          if (config_aggregate_halo_exch) then

             ! aggregated halo exchange
             call MPAS_pool_get_config(domain % configs, "config_reuse_h
             if (.not. config_reuse_halo_exch) then

                ! without reuse
                call mpas_dmpar_exch_group_full_halo_exch(domain, 'veloc
                if (ierrHalo /= MPAS_DMPAR_NOERR) then
                   call MPAS_log_write("failure to perform halo exchange
                endif

             else

                ! with reuse
                call mpas_dmpar_exch_group_reuse_halo_exch(domain, 'velo
                if (ierr /= MPAS_DMPAR_NOERR) then
                   call MPAS_log_write("failure to perform reuse halo ex
                endif

             endif ! config_reuse_halo_exch

          else

             ! no aggregated halo exchange
             call MPAS_dmpar_field_halo_exch(domain, 'uVelocity')
             call MPAS_dmpar_field_halo_exch(domain, 'vVelocity')

          endif ! config_aggregate_halo_exch

       endif ! config_use_halo_exch

       call seaice_load_balance_timers(domain, "advection after")

       ! mass and tracers
       call seaice_update_tracer_halo(tracersHead, domain, timeLevel)
       call mpas_timer_stop("incr remap init halo")

    endif  ! halo update

    ! Convert the ice and snow volume to thickness.
    ! The IR code assumes that all tracers except the first (fractional 
    !  which is a mass-like field) are true tracers, and not the product
    ! Note: The volume_to_thickness calls could go inside subroutine inc
    !       saving some subpool calls. But the thickness_to_volume calls
    !       the monotonicity check, which is outside incremental_remap_b
    !       For symmetry, I've put both the volume_to_thickness and thic
    !       outside incremental_remap_block.
    ! TODO: Switch iceVolume and snowVolume to iceThickness and snowThic
    !       This would require some code rewrites outside the IR.

    ! loop over blocks

    block => domain % blocklist

    do while (associated(block))

       if (verboseRun) call mpas_log_write('Convert volume to thickness'

       ! get tracer pool and work array
       call mpas_pool_get_subpool(block % structs, 'tracers', tracerPool
       call mpas_pool_get_subpool(block % structs, 'incremental_remap', 
       call mpas_pool_get_array(incrementalRemapPool, 'workCategoryCell'

       ! set pointers to tracer arrays
       call seaice_set_tracer_array_pointers(tracersHead, block, timeLev

       ! loop over tracers
       thisTracer => tracersHead

       do while (associated(thisTracer))

          if (trim(thisTracer % tracerName) == 'iceAreaCategory') then

             ! copy the ice area (assumed to be 2D) to a scratch array
             ! Note: iceArea always precedes iceVolume and snowVolume in

             workCategoryCell(:,:) = thisTracer % array2D(:,:)

          elseif (trim(thisTracer % tracerName) == 'iceVolumeCategory' .
                  trim(thisTracer % tracerName) == 'snowVolumeCategory')

             ! convert volume to thickness
             call volume_to_thickness(&
                  workCategoryCell(:,:),  &
                  thisTracer % array2D(:,:))

          endif

          thisTracer => thisTracer % next

       enddo   ! associated(thisTracer)

       block => block % next

    enddo  ! associated(block)

    ! Call the main IR algorithm for each block

    block => domain % blocklist

    call mpas_timer_start("incr remap blocks")
    do while (associated(block))

       if (verboseRun) call mpas_log_write('Call incremental_remap_block

       ! get dynamics time step
       call MPAS_pool_get_subpool(block % structs, "velocity_solver", ve
       call MPAS_pool_get_array(velocitySolverPool, "dynamicsTimeStep", 

       ! do IR for this block
       call incremental_remap_block(&
            domain, &
            block, &
            dynamicsTimeStep, &
            tracersHead, &
            ierr)
       if (ierr > 0) exit

       block  => block % next

    enddo  ! associated(block)
    call mpas_timer_stop("incr remap blocks")
    if (ierr > 0) return

    ! Optional check for conservation of mass and mass*tracer
    ! Note: This check must be done outside the block loop because it re

    call MPAS_pool_get_config(domain % configs, "config_conservation_che
    if (configConservationCheck) then

       if (verboseRun) call mpas_log_write('Check conservation')

       call mpas_timer_start("incr remap tracer cons check")
       call check_tracer_conservation(dminfo, tracersHead, ierr)
       call mpas_timer_stop("incr remap tracer cons check")
       if (ierr > 0) return

    endif

    ! Optional check for tracer monotonicity
    ! Note: This check should be done outside the block loop because it 
    !       (However, monotonicity should hold in most cases without the

    call MPAS_pool_get_config(domain % configs, "config_monotonicity_che
    if (configMonotonicityCheck) then

       if (verboseRun) call mpas_log_write('Check monotonicity')

       call mpas_timer_start("incr remap tracer mono check")
       call check_tracer_monotonicity(domain, tracersHead, ierr)
       call mpas_timer_stop("incr remap tracer mono check")
       if (ierr > 0) return

    endif

    ! Convert the ice and snow thickness back to volume.
    ! Note: This conversion must be done after the monotonicity check, w
    !       that iceVolumeCategory and snowVolumeCategory are actually t

    ! loop over blocks

    block => domain % blocklist

    do while (associated(block))

       if (verboseRun) call mpas_log_write('Convert thickness to volume'

       ! get tracer pool and work array
       call mpas_pool_get_subpool(block % structs, 'tracers', tracerPool
       call mpas_pool_get_subpool(block % structs, 'incremental_remap', 
       call mpas_pool_get_array(incrementalRemapPool, 'workCategoryCell'

       ! set pointers to tracer arrays
       call seaice_set_tracer_array_pointers(tracersHead, block, timeLev

       ! loop over tracers
       thisTracer => tracersHead

       do while (associated(thisTracer))

          if (trim(thisTracer % tracerName) == 'iceAreaCategory') then

             ! copy the ice area (assumed to be 2D) to a scratch array
             ! Note: iceArea always precedes iceVolume and snowVolume in

             workCategoryCell(:,:) = thisTracer % array2D(:,:)

          elseif (trim(thisTracer % tracerName) == 'iceVolumeCategory' .
                  trim(thisTracer % tracerName) == 'snowVolumeCategory')

             ! convert thickness to volume
             call thickness_to_volume(&
                  workCategoryCell(:,:),  &
                  thisTracer % array2D(:,:))

          endif

          thisTracer => thisTracer % next

       enddo   ! associated(thisTracer)

       block  => block % next

    enddo  ! associated(block)

    ! final halo updates

    if (updateHaloFinal) then

       if (verboseRun) call mpas_log_write('Doing final halo updates for

       ! mass and tracers
       call mpas_timer_start("incr remap final halo")
       call seaice_update_tracer_halo(tracersHead, domain, timeLevel)
       call mpas_timer_stop("incr remap final halo")

    endif  ! halo update

    if (verboseRun) call mpas_log_write('Done in IR')

  end subroutine seaice_run_advection_incremental_remap

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine incremental_remap_block
!
!> \brief MPAS-Seaice incremental remapping driver
!> \author William Lipscomb
!> \date   March 2015
!> \details
!>  This routine carries out the incremental remapping algorithm for a b
!>  returning updated mass and tracer fields
!
!-----------------------------------------------------------------------
! Some notes on incremental remapping:
!
! References:
!
! Dukowicz, J. K., and J. R. Baumgardner, 2000: Incremental
!  remapping as a transport/advection algorithm, J. Comput. Phys.,
!  160, 318-335.
!
! Lipscomb, W. H., and E. C. Hunke, 2004: Modeling sea ice
!  transport using incremental remapping, Mon. Wea. Rev., 132,
!  1341-1354.
!
! The remapping routine is designed to transport a generic mass-like
! field (in MPAS-Seaice, the ice fractional area) along with an arbitrar
! of tracers in two dimensions.  The velocity components are assumed
! to lie at cell vertices and the transported scalars at cell centers.
! Incremental remapping has the following desirable properties:
!
! (1) Tracer monotonicity is preserved.  That is, no new local
!     extrema are produced in fields like ice thickness or internal
!     energy.
! (2) The reconstucted mass and tracer fields vary linearly in x and y.
!     This means that remapping is second-order accurate in space,
!     except where horizontal gradients are limited to preserve
!     monotonicity.
! (3) There are economies of scale.  Transporting a single field
!     is fairly expensive, but additional fields have a relatively
!     low marginal cost.
!
! The following generic conservation equations may be solved:
!
!            dm/dt = del*(u*m)             (0)
!       d(m*T1)/dt = del*(u*m*T1)          (1)
!    d(m*T1*T2)/dt = del*(u*m*T1*T2)       (2)
! d(m*T1*T2*T3)/dt = del*(u*m*T1*T2*T3)    (3)
!
! where d is a partial derivative, del is the 2D divergence operator,
! u is the horizontal velocity, m is the mass density field, and
! T1, T2, and T3 are tracers.
!
! We say that T1 has one parent (the mass field m), T2 has two parents,
! and T3 has three parents.
!
! In MPAS-Seaice, m corresponds to ice fractional concentration.
! The paradigm for T1 is ice or snow thickness, and the paradigm for T2
! (assuming constant density) is ice or snow enthalpy.
! If density is variable, then density is T2 and enthalpy is T3.
!
! Requirements for input fields::
! (1) The input mass and tracer fields must be up to date in two or more
!     of halo cells. Else the output mass and tracers will not be correc
!     for all locally owned cells in the block.
! (2) The velocity must be up to date for all vertices of locally owned 
!     plus the vertices in the first halo layer.
! (3) In the tracer linked list, all T1 tracers must appear before their
!     and all T2 tracers before their T3 children.
!
!-----------------------------------------------------------------------

  subroutine incremental_remap_block(&
       domain,      &
       block,       &
       dt,          &
       tracersHead, &
       ierr,        &
       timeLevelIn)

    ! in/out arguments
    type(domain_type), intent(in) :: &
         domain       !< Input: domain

    type(block_type), intent(inout) :: &
         block        !< Input: block info

    real(kind=RKIND), intent(in) :: &
         dt           !< Input: time step

    integer, intent(inout) :: &
         ierr         !< Input/Output: error code

    type(tracer_type), pointer :: &
         tracersHead  !< Input/output: pointer to first element of linke
                      ! The pointer stays attached to the first tracer, 

    integer, intent(in), optional :: timeLevelIn

    ! local arguments

    ! pools
    type (mpas_pool_type), pointer :: tracerPool
    type (mpas_pool_type), pointer :: meshPool
    type (mpas_pool_type), pointer :: velocityPool
    type (mpas_pool_type), pointer :: incrementalRemapPool
    type (mpas_pool_type), pointer :: configPool

    ! state variables
    real(kind=RKIND), dimension(:), pointer :: &
         uVelocity,   &     ! velocity components at vertices
         vVelocity

    ! mesh quantities
    integer, pointer :: &
         nCells,          & ! number of cells on block
         nVertices,       & ! number of vertices on block
         nEdges,          & ! number of edges on block
         nCellsSolve,     & ! number of locally owned cells on block
         maxEdges,        & ! max number of edges per cell
         vertexDegree,    & ! number of edges that meet at each vertex
         nTriPerEdgeRemap   ! max number of departure triangles per edge

    logical, pointer ::  &
         on_a_sphere,                & ! if true, then the mesh lives on
         config_rotate_cartesian_grid  ! if true, then the North and Sou

    ! mesh arrays

    integer, dimension(:), pointer :: &
         nEdgesOnCell       ! number of edges for each cell

    integer, dimension(:,:), pointer ::  &
         edgesOnCell,  &    ! edge index for each edge of a given cell
         cellsOnEdge,  &    ! cell index for each of two cells sharing a
         cellsOnCell,  &    ! cell index for each edge neighbor of a giv
         verticesOnCell,  & ! vertex index for each vertex of a given ce
         verticesOnEdge     ! vertex index for each vertex of a given ed

    real(kind=RKIND), dimension(:), pointer :: &
         areaCell,                  &  ! cell area
         dcEdge,                    &  ! distance between the 2 cell cen
         dvEdge,                    &  ! distance between the 2 vertices
         minLengthEdgesOnVertex        ! minimum length of the edges on 

    real(kind=RKIND), dimension(:), pointer :: &
         xCell,   yCell,   zCell       ! global coordinates of cells; di

    !Note: The indexTo*ID arrays are for diagnostics only
    integer, dimension(:), pointer ::  &
         indexToCellID,   & ! global index for each cell on a block
         indexToVertexID, & ! global index for each vertex on a block
         indexToEdgeID      ! global index for each edge on a block

    ! IR-specific arrays

    type(geometric_avg_cell_type), pointer :: &
         geomAvgCell        ! derived type holding geometric averages

    integer, dimension(:), pointer :: &
         remapEdge          ! = 1 if IR fluxes need to be computed acros
                            ! (i.e., = 1 for all edges of locally owned 

    integer, dimension(:,:), pointer ::  &
         cellsOnEdgeRemap,& ! index for each cell neighbor of a given ed
                            !  including cells that share a vertex with 
         edgesOnEdgeRemap   ! edge index for nearest edge neighbors of a
                            ! (i.e., those sharing a vertex with the edg

    integer, dimension(:,:), pointer ::  &
         iCellTriangle      ! index of cell containing a departure trian

    real(kind=RKIND), dimension(:,:), pointer ::  &
         xVertexOnCell, yVertexOnCell,    & ! local x/y coordinates of v
                                            ! 1st dimension = maxEdges, 
         xVertexOnEdge, yVertexOnEdge       ! local x/y coordinates of v
                                            ! 1st dimension = maxVertice

    real(kind=RKIND), dimension(:,:), pointer ::  &
         departurePoint,                & ! x/y coordinates of departure
                                          ! 1st dimension = 2, 2nd dimen
         triangleArea                     ! area of departure triangle
                                          ! 1st dimension = nTriPerEdgeR

    real(kind=RKIND), dimension(:,:,:), pointer ::  &
         coeffsReconstruct,    & ! coefficients for reconstructing the g
         xTriangle, yTriangle    ! x and y coordinates of vertices and/o
                                 ! 1st dimension = nQuadPoints, 2nd dime

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         transGlobalToCell       ! 3x3 matrix for transforming vectors f

    integer, dimension(:), pointer ::  &
         maskEdge,             & ! mask array with dimension(nEdges)
                                 ! = 1 where departure area is nonzero, 
         maskCell                ! mask array with dimension(nCells)
                                 ! = 1 where ice is present, else = 0

    integer, dimension(:,:), pointer ::  &
         maskCategoryCell        ! mask array with dimension(nCategories

    real(kind=RKIND), dimension(:,:), pointer ::  &
         workCategoryCell        ! work array with dimension(nCategories

    integer :: timeLevel

    logical, parameter :: zapSmallMass = .true.  ! if true, remove mass 
                                                 ! Note: The default thr
                                                 !TODO - Turn off if thi

    type(tracer_type), pointer :: thisTracer
    integer :: n, m, iEdge, iCat, iLayer, iCell
    integer :: nCategories, nLayers, count

    logical, pointer :: &
         configConservationCheck, & ! namelist configuration whether per
         configMonotonicityCheck, & ! namelist configuration whether per
         configRecoverTracerMeansCheck       ! namelist configuration wh

    if (present(timeLevelIn)) then
       timeLevel = timeLevelIn
    else
       timeLevel = 1
    endif

    ! get pools
    call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
    call mpas_pool_get_subpool(block % structs, 'velocity_solver', veloc
    call mpas_pool_get_subpool(block % structs, 'tracers', tracerPool)
    call mpas_pool_get_subpool(block % structs, 'incremental_remap', inc

    ! get config options
    configPool => block % configs
    call mpas_pool_get_config(configPool, 'config_rotate_cartesian_grid'
    call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)

    ! get velocity
    call mpas_pool_get_array(velocityPool, 'uVelocity', uVelocity)
    call mpas_pool_get_array(velocityPool, 'vVelocity', vVelocity)

    ! set pointers to tracer arrays
    call seaice_set_tracer_array_pointers(tracersHead, block, timeLevel)

    ! get mesh dimensions
    call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
    call mpas_pool_get_dimension(meshPool, 'nVertices', nVertices)
    call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
    call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
    call mpas_pool_get_dimension(meshPool, 'maxEdges', maxEdges)
    call mpas_pool_get_dimension(meshPool, 'vertexDegree', vertexDegree)
    call mpas_pool_get_dimension(meshPool, 'nTriPerEdgeRemap', nTriPerEd

    ! get some mesh arrays
    call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
    call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
    call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
    call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
    call mpas_pool_get_array(meshPool, 'verticesOnCell', verticesOnCell)
    call mpas_pool_get_array(meshPool, 'verticesOnEdge', verticesOnEdge)
    call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
    call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
    call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
    call mpas_pool_get_array(meshPool, 'coeffs_reconstruct', coeffsRecon
    call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellID)
    call mpas_pool_get_array(meshPool, 'indexToVertexID', indexToVertexI
    call mpas_pool_get_array(meshPool, 'indexToEdgeID', indexToEdgeID)

    call mpas_pool_get_array(meshPool, 'xCell', xCell)  ! x/y/zCell are 
    call mpas_pool_get_array(meshPool, 'yCell', yCell)
    call mpas_pool_get_array(meshPool, 'zCell', zCell)

    ! get IR geometry arrays
    allocate(geomAvgCell)
    call get_incremental_remap_geometry_pointers(geomAvgCell, block)

    call mpas_pool_get_array(incrementalRemapPool, 'xVertexOnCell', xVer
    call mpas_pool_get_array(incrementalRemapPool, 'yVertexOnCell', yVer
    call mpas_pool_get_array(incrementalRemapPool, 'xVertexOnEdge', xVer
    call mpas_pool_get_array(incrementalRemapPool, 'yVertexOnEdge', yVer
    call mpas_pool_get_array(incrementalRemapPool, 'departurePoint', dep
    call mpas_pool_get_array(incrementalRemapPool, 'remapEdge', remapEdg
    call mpas_pool_get_array(incrementalRemapPool, 'cellsOnEdgeRemap', c
    call mpas_pool_get_array(incrementalRemapPool, 'edgesOnEdgeRemap', e
    call mpas_pool_get_array(incrementalRemapPool, 'xTriangle', xTriangl
    call mpas_pool_get_array(incrementalRemapPool, 'yTriangle', yTriangl
    call mpas_pool_get_array(incrementalRemapPool, 'iCellTriangle', iCel
    call mpas_pool_get_array(incrementalRemapPool, 'triangleArea', trian
    call mpas_pool_get_array(incrementalRemapPool, 'transGlobalToCell', 
    call mpas_pool_get_array(incrementalRemapPool, 'minLengthEdgesOnVert
    call mpas_pool_get_array(incrementalRemapPool, 'maskEdge', maskEdge)
    call mpas_pool_get_array(incrementalRemapPool, 'maskCell', maskCell)
    call mpas_pool_get_array(incrementalRemapPool, 'maskCategoryCell', m
    call mpas_pool_get_array(incrementalRemapPool, 'workCategoryCell', w

    ! Optional initial diagnostics: Write a list of cells with ice
    ! If verboseGlobal = true, then this info is also written at the end

    if (first_call) then
       first_call = .false.
       thisTracer => tracersHead  ! point to the mass-like field, iceAre
       if (verboseGlobal .and. trim(thisTracer % tracerName) == 'iceArea
          call mpas_log_write(' ')
          call mpas_log_write('Cells with initial ice:')
          call mpas_log_write('iCell (local), iCell(global), ice area, x
          if (thisTracer % ndims == 2) then  ! the pointer to iceAreaCat
             do iCell = 1, nCellsSolve
                if (thisTracer % array2D(iCatTest,iCell) > 0.0_RKIND) th
                   call mpas_log_write("$i $i $r $r $r $r", &
                        intArgs=(/iCell, indexToCellID(iCell)/), &
                        realArgs=(/thisTracer % array2D(iCatTest,iCell),
                endif
             enddo
          endif  ! ndims
       endif   ! verbose and iceAreaCategory
    endif   ! first_call

    !-------------------------------------------------------------------
    ! Compute masks.
    ! The tracer mask identifies cells whose values are physically meani
    ! For example, the ice thickness is meaningful if and only if the ar
    !  and the ice enthalpy is meaningful if and only if the area and th
    ! Note: There are two calls to the mask routine:
    !   (1) The first mask is used in computing local maxes and mins for
    !       It counts any positive ice area or thickness, however small,
    !       Once the local maxes and mins are computed, this mask is no 
    !   (2) The second mask is used below in gradient calculations. It m
    !       values that are very small but nonzero, to ensure that junk 
    !       not used in computations.
    !-------------------------------------------------------------------

    if (verboseRun) call mpas_log_write('Make masks')

    call MPAS_pool_get_config(block % configs, "config_monotonicity_chec
    if (configMonotonicityCheck) then

       if (verboseRun) call mpas_log_write('Compute local mins and maxes

       call mpas_timer_start("incr remap masks")
       call make_masks(&
            nCells,      &
            maskCell,    &
            tracersHead, &
            threshold_in = 0.0_RKIND)
       call mpas_timer_stop("incr remap masks")

       call mpas_timer_start("incr remap monotonicity check")
       call tracer_local_min_max(&
            tracersHead,   &
            nCells,        &
            nCellsSolve,   &
            nEdgesOnCell,  &
            cellsOnCell)
       call mpas_timer_stop("incr remap monotonicity check")

    endif

    call mpas_timer_start("incr remap masks")
    call make_masks(&
         nCells,      &
         maskCell,    &
         tracersHead, &
         threshold_in = eps11)
    call mpas_timer_stop("incr remap masks")

    !-------------------------------------------------------------------
    ! Construct each tracer field as a linear function of x and y in eac
    !-------------------------------------------------------------------

    if (verboseRun) call mpas_log_write('Construct fields')

    call mpas_timer_start("incr remap construct fields")
    call construct_linear_tracer_fields(&
         nCells,                        &
         maxEdges,                      &
         nEdgesOnCell,                  &
         edgesOnCell,                   &
         cellsOnCell,                   &
         cellsOnEdge,                   &
         xVertexOnCell, yVertexOnCell,  &
         dcEdge,                        &
         on_a_sphere,                   &
         config_rotate_cartesian_grid,  &
         transGlobalToCell,             &
         coeffsReconstruct,             &
         maskCell,                      &
         geomAvgCell,                   &
         tracersHead,                   &
         indexToCellID,                 &
         indexToEdgeID,                 &
         block)
    call mpas_timer_stop("incr remap construct fields")

    !-------------------------------------------------------------------
    ! Find the locations of departure points for each edge.
    ! Both the velocity components and the departure points are given in
    !-------------------------------------------------------------------

    if (verboseRun) then
       call mpas_log_write('Find departure points')
       call mpas_log_write('Max (uvel, vvel) = $r $r', realArgs=(/maxval
       call mpas_log_write('Max (uvel, vvel)*dt = $r $r', realArgs=(/max
    endif

    call mpas_timer_start("incr remap departure points")
    call find_departure_points(&
         domain,                              &
         nVertices,                           &
         dt,                                  &
         uVelocity,    vVelocity,             &
         minLengthEdgesOnVertex,              &
         indexToVertexID,                     &
         departurePoint,                      &
         on_a_sphere)
    call mpas_timer_stop("incr remap departure points")

    !-------------------------------------------------------------------
    ! For each edge, divide the departure region into triangles, with on
    ! or two triangles for each cell contributing a flux across the edge
    ! Note: This is done for nEdges, which (unlike nEdgesSolve) includes
    !       all edges of locally owned cells.
    !-------------------------------------------------------------------

    if (verboseRun) call mpas_log_write('Locate departure triangles')

    call mpas_timer_start("incr remap departure triangles")
    call find_departure_triangles(&
         nEdges,                                    &
         nCells,                                    &
         maxEdges,                                  &
         nTriPerEdgeRemap,                          &
         nEdgesOnCell,                              &
         xVertexOnEdge,    yVertexOnEdge,           &
         xVertexOnCell,    yVertexOnCell,           &
         verticesOnCell,                            &
         verticesOnEdge,                            &
         edgesOnCell,                               &
         cellsOnEdge,                               &
         remapEdge,                                 &
         cellsOnEdgeRemap,                          &
         edgesOnEdgeRemap,                          &
         vertexDegree,                              &
         departurePoint,                            &
         maskEdge,                                  &
         xTriangle,        yTriangle,               &
         iCellTriangle,                             &
         triangleArea,                              &
         on_a_sphere,                               &
         transGlobalToCell,                         &
         indexToCellID,                             &
         indexToEdgeID,                             &
         indexToVertexID,                           &
         block)
    call mpas_timer_stop("incr remap departure triangles")

    if (verboseGeometry .and. etestOnProc .and. block % localBlockID == 
       iEdge = etest
       call mpas_log_write(' ')
       call mpas_log_write('Triangles, iEdge = $i', intArgs=(/indexToEdg
       do n = 1, nTriPerEdgeRemap
          iCell = iCellTriangle(n,iEdge)
          if (iCell >= 1 .and. iCell <= nCells) then
             call mpas_log_write('$i cell, area = $i $r', intArgs=(/n, i
             do m = 1, 3
                call mpas_log_write('$i $r $r', intArgs=(/m/), realArgs=
             enddo
          endif
       enddo
    endif

    !-------------------------------------------------------------------
    ! Compute quadrature points for each departure triangle.
    !-------------------------------------------------------------------

    call mpas_timer_start("incr remap quadrature points")
    call get_triangle_quadrature_points (&
         nEdges,             &
         nTriPerEdgeRemap,   &
         maskEdge,          &
         xTriangle, yTriangle)
    call mpas_timer_stop("incr remap quadrature points")

    if (verboseGeometry .and. etestOnProc .and. block % localBlockID == 
       iEdge = etest
       call mpas_log_write(' ')
       call mpas_log_write('Quad points, iEdge = $i', intArgs=(/indexToE
       do n = 1, nTriPerEdgeRemap
          if (maxval(xTriangle(:,n,iEdge)) /= 0.0_RKIND) then
             call mpas_log_write('Triangle', intArgs=(/n/))
             do m = 1, nQuadPoints
                call mpas_log_write('$i $r $r', intArgs=(/m/), realArgs=
             enddo
          endif
       enddo
    endif

    !-------------------------------------------------------------------
    ! Integrate mass and tracer fluxes over each departure triangle.
    !-------------------------------------------------------------------

    call mpas_timer_start("incr remap integrate fluxes")
    call integrate_fluxes_over_triangles(&
         tracersHead,          &
         nCells,               &
         nEdges,               &
         maskEdge,             &
         xTriangle, yTriangle, &
         triangleArea,         &
         cellsOnEdge,          &
         iCellTriangle,        &
         indexToCellID,        &
         indexToEdgeID,        &
         block,                &
         ierr)
    call mpas_timer_stop("incr remap integrate fluxes")
    if (ierr > 0) then
       call seaice_critical_error_write_block(domain, block)
       return
    endif

    if (verboseFluxes .and. etestOnProc .and. block % localBlockID == et
       iEdge = etest
       thisTracer => tracersHead   ! point to the mass-like field, iceAr

       do while(associated(thisTracer))
          if (trim(thisTracer % tracerName) == 'iceAreaCategory') then
             call mpas_log_write(' ')
             call mpas_log_write('Fluxes, iEdge, tracer = $i '//trim(thi
             if (thisTracer % ndims == 2) then
                nCategories = size(thisTracer % edgeFlux2D, 1)
                call mpas_log_write('category, flux:')
                do iCat = 1, nCategories
                   call mpas_log_write('$i $r', intArgs=(/iCat/), realAr
                enddo
             elseif (thisTracer % ndims == 3) then
                nLayers = size(thisTracer % edgeFlux3D, 1)
                nCategories = size(thisTracer % edgeFlux3D, 2)
                call mpas_log_write('layer, category, flux:')
                do iLayer = 1, nLayers
                   do iCat = 1, nCategories
                      call mpas_log_write("$i $i $r", intArgs=(/iLayer, 
                   enddo
                enddo
             endif
          endif

          thisTracer => thisTracer % next
       enddo     ! associated(thisTracer)
    endif     ! verboseFluxes & etestProcId & etestBlockID

    !-------------------------------------------------------------------
    ! Compute mass*tracer products
    ! Note: This subroutine must be called before calling sum_tracers or
    !       (So it is needed even if conservationCheck = .false.)
    !-------------------------------------------------------------------

    call mpas_timer_start("incr remap mass-tracer products")
    call compute_mass_tracer_products(&
         nCells,           &
         tracersHead)
    call mpas_timer_stop("incr remap mass-tracer products")

    !-------------------------------------------------------------------
    ! Optionally, compare these mass*tracer products to the values compu
    !  by analytically integrating the reconstructed tracer fields over 
    !  (using the center/xGrad/yGrad values found in construct_linear_tr
    !-------------------------------------------------------------------

    call MPAS_pool_get_config(block % configs, "config_recover_tracer_me
    if (configRecoverTracerMeansCheck) then

       if (verboseRun) then
          call mpas_log_write('Recover tracer means')
          call mpas_log_write('WARNING: This subroutine will considerabl
       endif

       call mpas_timer_start("incr remap recover tracer means")
       call recover_tracer_means(&
            nCells,                        &
            maxEdges,                      &
            nEdgesOnCell,                  &
            xVertexOnCell, yVertexOnCell,  &
            edgesOnCell,                   &
            dcEdge,                        &
            dvEdge, &
            tracersHead)
       call mpas_timer_stop("incr remap recover tracer means")

    endif

    !-------------------------------------------------------------------
    ! Compute initial sums of mass*tracer over the locally owned cells
    !-------------------------------------------------------------------

    call MPAS_pool_get_config(block % configs, "config_conservation_chec
    if (configConservationCheck) then

       ! compute initial sums of mass*tracer
       call mpas_timer_start("incr remap conservation check")
       call sum_tracers(&
            tracersHead, &
            nCellsSolve, &
            areaCell,    &
            init=.true.)
       call mpas_timer_stop("incr remap conservation check")

    endif

    !-------------------------------------------------------------------
    ! Compute the new values of mass and tracers in each locally owned c
    !-------------------------------------------------------------------

    call mpas_timer_start("incr remap update tracers")
    call update_mass_and_tracers(&
         nCellsSolve,      &
         nEdgesOnCell,     &
         edgesOnCell,      &
         cellsOnEdge,      &
         areaCell,         &
         tracersHead,      &
         indexToCellID,    &
         indexToEdgeID,    &
         block, &
         ierr)
    call mpas_timer_stop("incr remap update tracers")
    if (ierr > 0) then
       call seaice_critical_error_write_block(domain, block)
       return
    endif

    !-------------------------------------------------------------------
    ! Compute final sums of mass*tracer over the locally owned cells
    !-------------------------------------------------------------------

    call MPAS_pool_get_config(block % configs, "config_conservation_chec
    if (configConservationCheck) then

       ! compute new mass*tracer products
       call mpas_timer_start("incr remap conservation check")

       call compute_mass_tracer_products(&
            nCells,        &
            tracersHead)

       ! compute final sums of mass*tracer
       call sum_tracers(&
            tracersHead, &
            nCellsSolve, &
            areaCell,    &
            init=.false.)

       call mpas_timer_stop("incr remap conservation check")

    endif

    ! Optionally, zero out the ice area and tracers in cells with very s
    ! TODO - Turn off this call if not needed (for example, if very smal
    !        in the column-physics calculation).

    if (zapSmallMass) then

       if (verboseRun) call mpas_log_write('Zap small mass')

       call zap_small_mass(&
            tracersHead,   &
            nCellsSolve,   &
            maskCategoryCell)

    endif

    ! clean up
    deallocate(geomAvgCell)

    ! More optional diagnostics
    if (verboseRun .and. ctestOnProc .and. block % localBlockID == ctest

       count = 0
       thisTracer => tracersHead

       do while(count < 3)  ! output for first 3 tracers
          count = count + 1

          iCell = ctest
          call mpas_log_write(' ')
          call mpas_log_write('New values, iCell, tracer = $i '//trim(th
          if (thisTracer % ndims == 2) then
             call mpas_log_write('category, value:')
             nCategories = size(thisTracer % array2D, 1)
             do iCat = 1, nCategories
                call mpas_log_write("$i $f", intArgs=(/iCat/), realArgs=
             enddo
          elseif (thisTracer % ndims == 3) then
             call mpas_log_write('layer, category, value:')
             nLayers = size(thisTracer % array3D, 1)
             nCategories = size(thisTracer % array3D, 2)
             do iCat = 1, nCategories
                do iLayer = 1, nLayers
                   call mpas_log_write('$i $i $r', intArgs=(/iLayer, iCa
                enddo
             enddo
          endif  ! ndims

          thisTracer => thisTracer % next
       enddo   ! count < 3

    endif   ! verboseRun & ctestOnProc & ctestBlockID

    ! Optional diagnostics: Write a list of cells with ice

    thisTracer => tracersHead  ! point to the mass-like field, iceAreaCa
    if (verboseGlobal .and. trim(thisTracer % tracerName) == 'iceAreaCat
       call mpas_log_write(' ')
       call mpas_log_write('Cells with ice:')
       call mpas_log_write('iCell (local), iCell(global), ice area, xCel
       if (thisTracer % ndims == 2) then  ! the pointer to iceAreaCatego
          do iCell = 1, nCellsSolve
             if (thisTracer % array2D(iCatTest,iCell) > 0.0_RKIND) then
                call mpas_log_write("$i $i $f $f $f $f", &
                     intArgs=(/iCell, indexToCellID(iCell)/), &
                     realArgs=(/thisTracer % array2D(iCatTest,iCell), xC
             endif
          enddo
       endif  ! ndims
    endif   ! verbose and iceAreaCategory

  end subroutine incremental_remap_block

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine make_masks
!
!> \brief  integer masks for incremental remapping tracers
!> \author William Lipscomb
!> \date   March 2015
!> \details
!>  This routine sets integer masks to indicate where tracer values
!>  are physically meaningful.
!
!-----------------------------------------------------------------------

  subroutine make_masks(&
       nCells,          &
       maskCell,        &
       tracersHead,     &
       threshold_in)

    integer, intent(in) ::  &
         nCells       ! number of cells on block

    integer, intent(out), dimension(:) :: &
         maskCell     ! = 1 for cells with initial nonzero mass, else = 

    type(tracer_type), pointer :: &
         tracersHead  !< Input/output: pointer to first element of linke
                      ! The 'arrayMask' variable of the tracer derived t

    real(kind=RKIND), intent(in), optional :: &
         threshold_in ! threshold for deciding whether a small value is 

    type(tracer_type), pointer :: &
         thisTracer   ! pointer that loops through linked list of tracer

    type(tracer_type), pointer :: &
         parentTracer ! pointer to parent of this tracer

    real(kind=RKIND) :: massSumCell

    real(kind=RKIND) :: &
         threshold    ! threshold for deciding whether a small value is 

    integer :: nCategories, nLayers
    integer :: iCat, iCell, iLayer

    if (present(threshold_in)) then
       threshold = threshold_in
    else
       threshold = 0.0_RKIND
    endif

    ! Set tracer masks.
    ! The mask is set to 1 where tracer values are physically meaningful
    ! For the mass-like field (fractional ice concentration for MPAS_Sea
    ! For tracers with parents, the value is deemed physically meaningfu
    !  or some small threshold value.
    ! The reason for the optional threshold is as follows:
    ! - For some applications, such as monotonicity checks, we want the 
    !   to count very small ice area or ice/snow thickness as real. So t
    ! - For other applications, such as gradient computations, we want t
    !   to definitely ignore tracer values if the area or thickness is w
    !   (in which case the tracer values could be junk). So a good thres
    !
    ! Note: This is different from the convention in standard CICE, wher
    !       wherever the *parent* tracer mask = 1.
    !
    ! Note: An earlier version of this subroutine used 'where' statement
    !       However, this led to errors when the pondArea mask was set t
    !        as a result of its parent, levelIceArea, being initialized 
    !       The masks are now initialized to 0 everywhere, and then set 

    thisTracer => tracersHead

    do while (associated(thisTracer))

       !  initialize
       if (associated(thisTracer % array2D)) then
          thisTracer % arrayMask2D(:,:) = 0
          nCategories = size(thisTracer % array2D, 1)
       elseif (associated(thisTracer % array3D)) then
          thisTracer % arrayMask3D(:,:,:) = 0
          nLayers = size(thisTracer % array3D, 1)
          nCategories = size(thisTracer % array3D, 2)
       endif

       if (thisTracer % nParents == 0) then  ! mass-like field

          if (associated(thisTracer % array2D)) then

             do iCell = 1, nCells

                ! set mask = 1 to indicate the value is meaningful every
                thisTracer % arrayMask2D(:,iCell) = 1

                ! Set maskCell = 1 if ice exists in any category or laye
                massSumCell = sum(thisTracer%array2D(:,iCell))
                if (massSumCell > 0.0_RKIND) then
                   maskCell(iCell) = 1
                else
                   maskCell(iCell) = 0
                endif

             enddo

          elseif (associated(thisTracer % array3D)) then

             do iCell = 1, nCells

                ! set mask = 1 to indicate the value is meaningful every
                thisTracer % arrayMask3D(:,:,iCell) = 1

                ! Set maskCell = 1 if ice exists in any category or laye
                massSumCell = sum(thisTracer%array3D(:,:,iCell))
                if (massSumCell > 0.0_RKIND) then
                   maskCell(iCell) = 1
                else
                   maskCell(iCell) = 0
                endif

             enddo

          endif

       else   ! nParents = 1, 2 or 3; value is meaningful where parent v
              !TODO - Confirm that there are no physically meaningful pa
              !TODO - Change eps11 threshold to 0.0?

          parentTracer => thisTracer % parent

          if (associated(thisTracer % array2D)) then  ! parent must also

             do iCell = 1, nCells
                do iCat = 1, nCategories
                   if (parentTracer % array2D(iCat,iCell) > threshold) t
                      thisTracer % arrayMask2D(iCat,iCell) = 1
                   endif
                enddo
             enddo

          elseif (associated(thisTracer % array3D)) then  ! parent can b

             if (parentTracer % ndims == 2) then

                do iCell = 1, nCells
                   do iCat = 1, nCategories
                      if (parentTracer % array2D(iCat,iCell) > threshold
                         thisTracer % arrayMask3D(:,iCat,iCell) = 1
                      endif
                   enddo
                enddo

             else   ! parent tracer is 3D

                do iCell = 1, nCells
                   do iCat = 1, nCategories
                      do iLayer = 1, nLayers
                         if (parentTracer % array3D(iLayer,iCat,iCell) >
                            thisTracer % arrayMask3D(iLayer,iCat,iCell) 
                         endif
                      enddo
                   enddo
                enddo

             endif  ! parentTracer % ndims

          endif     ! associated(thisTracer % array2D)

       endif        ! thisTracer % nParents

       thisTracer => thisTracer % next

    enddo   ! associated(thisTracer)

  end subroutine make_masks

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine construct_linear_tracer_fields
!
!> \brief  construct each tracer field as a linear function of x and y
!> \author William Lipscomb
!> \date   April 2015
!> \details
!>  This routine constructs tracer fields (center value, plus x and y gr
!>  components), such that the area-integrated value recovers the grid c
!
!-----------------------------------------------------------------------

  subroutine construct_linear_tracer_fields(&
       nCells,                       &
       maxEdges,                     &
       nEdgesOnCell,                 &
       edgesOnCell,                  &
       cellsOnCell,                  &
       cellsOnEdge,                  &
       xVertexOnCell, yVertexOnCell, &
       dcEdge,                       &
       on_a_sphere,                  &
       config_rotate_cartesian_grid, &
       transGlobalToCell,            &
       coeffsReconstruct,            &
       maskCell,                     &
       geomAvgCell,                  &
       tracersHead,                  &
       indexToCellID,                &
       indexToEdgeID,                &
       block)

    integer, intent(in) :: &
         nCells,         & !< Input: number of cells
                           !   Note: Need to construct fields in a layer
         maxEdges          !< Input: max number of edges per cell

    integer, dimension(:), intent(in) :: &
         nEdgesOnCell      !< Input: number of edges per cell

    integer, dimension(:,:), intent(in) ::  &
         edgesOnCell,    & !< Input: index for each edge of a given cell
         cellsOnCell,    & !< Input: index for each cell neighbor of a g
         cellsOnEdge       !< Input: index for each cell neighbor of a g

    real(kind=RKIND), dimension(:,:), intent(in) ::  &
         xVertexOnCell,  &  !< Input: x (east) coordinate of vertex rela
         yVertexOnCell      !< Input: y (north) coordinate of vertex rel

    real(kind=RKIND), dimension(:), intent(in) :: &
         dcEdge             !< Input: distance between the 2 cell center

    logical, intent(in) ::   &
         on_a_sphere,               &  !< Input: T if flow is on a spher
         config_rotate_cartesian_grid  !< Input: if true, then the North

    real(kind=RKIND), dimension(:,:,:), intent(in) :: &
         transGlobalToCell  !< Input: 3x3 matrix for transforming vector

    real(kind=RKIND), dimension(:,:,:), intent(in) ::  &
         coeffsReconstruct  !< Input: coefficients for reconstructing th
                            !         given normal components on edges

    integer, dimension(:), intent(in) :: &
         maskCell           !< Input: = 1 for cells with ice, else = 0

    type(geometric_avg_cell_type), pointer :: &
         geomAvgCell        !< Input: derived type holding geometric ave

    type(tracer_type), pointer :: &
         tracersHead        !< Input/output: pointer to first element of
                            ! unlimited gradients on input; limited grad

    integer, dimension(:), intent(in) ::  &
         indexToCellID,   & !< Input: global index for each cell on a bl
         indexToEdgeID      !< Input: global index for each edge on a bl

    type(block_type), intent(in) :: &
         block             !< Input: local block (diagnostic only)

    ! local variables

    type(tracer_type), pointer :: &
         thisTracer,        &   ! pointer that loops through linked list
         parentTracer,      &   ! parent of thisTracer
         grandparentTracer, &   ! parent of parentTracer
         dummyTracer            ! dummy tracer with barycenter at cell c

    integer :: iCell, iCat, iLayer

    real(kind=RKIND) :: &
         c0, cx, cy, cxx, cxy, cyy,  &   ! coefficients in equations for
         cxxx, cxxy, cxyy, cyyy

    real(kind=RKIND) :: reciprocal

    integer :: nCategories   ! number of categories
    integer :: nLayers       ! number of layers

    ! loop through linked list of tracers

    thisTracer => tracersHead
    do while (associated(thisTracer))

       if (verboseConstruct) then
          call mpas_log_write(' ')
          call mpas_log_write('tracer: '//trim(thisTracer % tracerName))
       endif

       ! initialize quantities needed for tracer reconstruction
       if (thisTracer % ndims == 2) then

          nCategories = size(thisTracer % array2D, 1)

          thisTracer % center2D(:,:) = 0.0_RKIND
          thisTracer % xGrad2D (:,:) = 0.0_RKIND
          thisTracer % yGrad2D (:,:) = 0.0_RKIND
          thisTracer % xBarycenter2D(:,:) = 0.0_RKIND
          thisTracer % yBarycenter2D(:,:) = 0.0_RKIND

       elseif (thisTracer % ndims == 3) then

          nLayers     = size(thisTracer % array3D, 1)
          nCategories = size(thisTracer % array3D, 2)

          thisTracer % center3D(:,:,:) = 0.0_RKIND
          thisTracer % xGrad3D (:,:,:) = 0.0_RKIND
          thisTracer % yGrad3D (:,:,:) = 0.0_RKIND
          thisTracer % xBarycenter3D(:,:,:) = 0.0_RKIND
          thisTracer % yBarycenter3D(:,:,:) = 0.0_RKIND

       endif   ! ndims

       ! set parent tracer
       if (thisTracer % nParents == 0) then   ! mass-like field (fractio

          ! This tracer has no parent, but create a dummy parent tracer 
          ! This ensures correct values for xBarycenter and yBarycenter 
          allocate(dummyTracer)

          if (thisTracer % ndims == 2) then

             allocate(dummyTracer % xBarycenter2D(nCategories, nCells))
             allocate(dummyTracer % yBarycenter2D(nCategories, nCells))
             do iCell = 1, nCells
                dummyTracer % xBarycenter2D(:,iCell) = geomAvgCell % x(i
                dummyTracer % yBarycenter2D(:,iCell) = geomAvgCell % y(i
             enddo
             dummyTracer % ndims = 2

          elseif (thisTracer % ndims == 3) then

             allocate(dummyTracer % xBarycenter3D(nLayers, nCategories, 
             allocate(dummyTracer % yBarycenter3D(nLayers, nCategories, 
             do iCell = 1, nCells
                dummyTracer % xBarycenter3D(:,:,iCell) = geomAvgCell % x
                dummyTracer % yBarycenter3D(:,:,iCell) = geomAvgCell % y
             enddo
             dummyTracer % ndims = 3

          endif

          parentTracer => dummyTracer

       elseif (thisTracer % nParents == 1) then

          parentTracer => thisTracer % parent

       else   ! nParents = 2 or 3

          parentTracer => thisTracer % parent
          grandparentTracer => parentTracer % parent

       endif  ! nParents

       ! compute quantities needed for linear reconstruction: cell cente

       if (thisTracer % ndims == 2) then

          ! compute unlimited gradient
          call compute_gradient_2d(&
               nCells,                       &
               maxEdges,                     &
               nEdgesOnCell,                 &
               edgesOnCell,                  &
               cellsOnCell,                  &
               cellsOnEdge,                  &
               dcEdge,                       &
               coeffsReconstruct,            &
               on_a_sphere,                  &
               config_rotate_cartesian_grid, &
               transGlobalToCell,            &
               maskCell,                     &
               thisTracer % array2D,         &
               thisTracer % arrayMask2D,     &
               thisTracer % xGrad2D,         &
               thisTracer % yGrad2D,         &
               indexToCellID,                &
               indexToEdgeID,                &
               block)

          ! limit the gradient
          call limit_tracer_gradient_2d(&
               nCells,                        &
               nEdgesOnCell,                  &
               cellsOnCell,                   &
               xVertexOnCell, yVertexOnCell,  &
               maskCell,                      &
               thisTracer % array2D,          &
               thisTracer % arrayMask2D,      &
               parentTracer % xBarycenter2D,  &
               parentTracer % yBarycenter2D,  &
               thisTracer % xGrad2D,          &
               thisTracer % yGrad2D)

          ! compute the value of the field at the geometric center of th

          do iCell = 1, nCells
             do iCat = 1, nCategories
                thisTracer % center2D(iCat,iCell) = thisTracer % array2D
                                                  - thisTracer % xGrad2D
                                                  - thisTracer % yGrad2D
             enddo
          enddo

          if (verboseConstruct .and. ctestOnProc .and. block % localBloc
             iCell = ctest
             call mpas_log_write('Limited center gradient: $f $f', &
                  realArgs=(/thisTracer % xGrad2D(iCatTest,iCell), thisT
             call mpas_log_write('Center value: $f', realArgs=(/thisTrac
          endif

          ! if this tracer has children, then compute its barycenter, as

          if (thisTracer % hasChild) then

             if (thisTracer % nParents == 0) then   ! this tracer is the

                do iCell = 1, nCells
                   if (maskCell(iCell) == 1) then
                      do iCat = 1, nCategories

                         call compute_barycenter_coordinates(&
                              geomAvgCell,                             &
                              iCell,                                   &
                              thisTracer % xBarycenter2D(iCat,iCell),  &
                              thisTracer % yBarycenter2D(iCat,iCell),  &
                              thisTracer % array2D      (iCat,iCell),  &
                              thisTracer % center2D     (iCat,iCell),  &
                              thisTracer % xGrad2D      (iCat,iCell),  &
                              thisTracer % yGrad2D      (iCat,iCell))

                      enddo  ! iCat
                   endif    ! maskCell
                enddo     ! iCell

             elseif (thisTracer % nParents == 1) then   ! the mass-like 

                do iCell = 1, nCells
                   if (maskCell(iCell) == 1) then
                      do iCat = 1, nCategories

                         call compute_barycenter_coordinates(&
                              geomAvgCell,                             &
                              iCell,                                   &
                              thisTracer % xBarycenter2D(iCat,iCell),  &
                              thisTracer % yBarycenter2D(iCat,iCell),  &
                              parentTracer % array2D    (iCat,iCell),  &
                              parentTracer % center2D   (iCat,iCell),  &
                              parentTracer % xGrad2D    (iCat,iCell),  &
                              parentTracer % yGrad2D    (iCat,iCell),  &
                              thisTracer % array2D      (iCat,iCell),  &
                              thisTracer % center2D     (iCat,iCell),  &
                              thisTracer % xGrad2D      (iCat,iCell),  &
                              thisTracer % yGrad2D      (iCat,iCell))

                      enddo  ! iCat
                   endif    ! maskCell
                enddo     ! iCell

             elseif (thisTracer % nParents == 2) then   ! the mass-like 

                do iCell = 1, nCells
                   if (maskCell(iCell) == 1) then
                      do iCat = 1, nCategories

                         call compute_barycenter_coordinates(&
                              geomAvgCell,                              
                              iCell,                                    
                              thisTracer % xBarycenter2D  (iCat,iCell), 
                              thisTracer % yBarycenter2D  (iCat,iCell), 
                              grandparentTracer % array2D (iCat,iCell), 
                              grandparentTracer % center2D(iCat,iCell), 
                              grandparentTracer % xGrad2D (iCat,iCell), 
                              grandparentTracer % yGrad2D (iCat,iCell), 
                              parentTracer % array2D      (iCat,iCell), 
                              parentTracer % center2D     (iCat,iCell), 
                              parentTracer % xGrad2D      (iCat,iCell), 
                              parentTracer % yGrad2D      (iCat,iCell), 
                              thisTracer % array2D        (iCat,iCell), 
                              thisTracer % center2D       (iCat,iCell), 
                              thisTracer % xGrad2D        (iCat,iCell), 
                              thisTracer % yGrad2D        (iCat,iCell))

                      enddo  ! iCat
                   endif    ! maskCell
                enddo     ! iCell

             elseif (thisTracer % nParents == 3) then

                call mpas_log_write('IR, construct_linear_tracer_fields:
                     MPAS_LOG_CRIT)

             endif   ! nParents

          endif      ! hasChild

       elseif (thisTracer % ndims == 3) then

          ! compute unlimited gradient
          call compute_gradient_3d(&
               nCells,                       &
               maxEdges,                     &
               nEdgesOnCell,                 &
               edgesOnCell,                  &
               cellsOnCell,                  &
               cellsOnEdge,                  &
               dcEdge,                       &
               coeffsReconstruct,            &
               on_a_sphere,                  &
               config_rotate_cartesian_grid, &
               transGlobalToCell,            &
               maskCell,                     &
               thisTracer % array3D,         &
               thisTracer % arrayMask3D,     &
               thisTracer % xGrad3D,         &
               thisTracer % yGrad3D,         &
               indexToCellID,                &
               indexToEdgeID,                &
               block)

          ! Note: The following argument lists are different depending o

          if (parentTracer % ndims == 2) then

             ! limit the gradient

             call limit_tracer_gradient_3d(&
                  nCells,                        &
                  nEdgesOnCell,                  &
                  cellsOnCell,                   &
                  xVertexOnCell, yVertexOnCell,  &
                  maskCell,                      &
                  thisTracer % array3D,          &
                  thisTracer % arrayMask3D,      &
                  thisTracer % xGrad3D,          &
                  thisTracer % yGrad3D,          &
                  xBarycenter2D = parentTracer % xBarycenter2D,  &
                  yBarycenter2D = parentTracer % yBarycenter2D)

             ! compute the value of the field at the geometric center of

             do iCell = 1, nCells
                do iCat = 1, nCategories
                   do iLayer = 1, nLayers
                      thisTracer % center3D(iLayer,iCat,iCell) = &
                           thisTracer % array3D(iLayer,iCat,iCell)  &
                         - thisTracer % xGrad3D(iLayer,iCat,iCell) * par
                         - thisTracer % yGrad3D(iLayer,iCat,iCell) * par
                   enddo
                enddo
             enddo

          elseif (parentTracer % ndims == 3) then

             ! limit the gradient

             call limit_tracer_gradient_3d(&
                  nCells,                        &
                  nEdgesOnCell,                  &
                  cellsOnCell,                   &
                  xVertexOnCell, yVertexOnCell,  &
                  maskCell,                      &
                  thisTracer % array3D,          &
                  thisTracer % arrayMask3D,      &
                  thisTracer % xGrad3D,          &
                  thisTracer % yGrad3D,          &
                  xBarycenter3D = parentTracer % xBarycenter3D,  &
                  yBarycenter3D = parentTracer % yBarycenter3D)

             ! compute the value of the field at the geometric center of

             do iCell = 1, nCells
                do iCat = 1, nCategories
                   do iLayer = 1, nLayers
                      thisTracer % center3D(iLayer,iCat,iCell) = &
                           thisTracer % array3D(iLayer,iCat,iCell)  &
                         - thisTracer % xGrad3D(iLayer,iCat,iCell) * par
                         - thisTracer % yGrad3D(iLayer,iCat,iCell) * par
                   enddo
                enddo
             enddo

          endif  ! parentTracer % ndims

          if (verboseConstruct .and. ctestOnProc .and. block % localBloc
             iCell = ctest
             call mpas_log_write('Limited center gradient: $r $r', &
                  realArgs=(/thisTracer % xGrad3D(iLayerTest,iCatTest,iC
             call mpas_log_write('Center value: $r', realArgs=(/thisTrac
          endif

          ! if this tracer has children, then compute its barycenter, as

          if (thisTracer % hasChild) then

             if (thisTracer % nParents == 0) then   ! this tracer is the

                do iCell = 1, nCells
                   if (maskCell(iCell) == 1) then
                      do iCat = 1, nCategories
                         do iLayer = 1, nLayers

                            call compute_barycenter_coordinates(&
                                 geomAvgCell,                           
                                 iCell,                                 
                                 thisTracer % xBarycenter3D(iLayer,iCat,
                                 thisTracer % yBarycenter3D(iLayer,iCat,
                                 thisTracer % array3D      (iLayer,iCat,
                                 thisTracer % center3D     (iLayer,iCat,
                                 thisTracer % xGrad3D      (iLayer,iCat,
                                 thisTracer % yGrad3D      (iLayer,iCat,

                         enddo  ! iLayer
                      enddo     ! iCat
                   endif       ! maskCell
                enddo        ! iCell

             elseif (thisTracer % nParents == 1) then   ! the parent is 

                if (parentTracer % ndims == 2) then

                   do iCell = 1, nCells
                      if (maskCell(iCell) == 1) then
                         do iCat = 1, nCategories
                            do iLayer = 1, nLayers

                               call compute_barycenter_coordinates(&
                                    geomAvgCell,                        
                                    iCell,                              
                                    thisTracer % xBarycenter3D(iLayer,iC
                                    thisTracer % yBarycenter3D(iLayer,iC
                                    parentTracer % array2D           (iC
                                    parentTracer % center2D          (iC
                                    parentTracer % xGrad2D           (iC
                                    parentTracer % yGrad2D           (iC
                                    thisTracer % array3D      (iLayer,iC
                                    thisTracer % center3D     (iLayer,iC
                                    thisTracer % xGrad3D      (iLayer,iC
                                    thisTracer % yGrad3D      (iLayer,iC

                            enddo  ! iLayer
                         enddo     ! iCat
                      endif       ! maskCell
                   enddo        ! iCell

                elseif (parentTracer % ndims == 3) then

                   do iCell = 1, nCells
                      if (maskCell(iCell) == 1) then
                         do iCat = 1, nCategories
                            do iLayer = 1, nLayers

                               call compute_barycenter_coordinates(&
                                    geomAvgCell,                        
                                    iCell,                              
                                    thisTracer % xBarycenter3D(iLayer,iC
                                    thisTracer % yBarycenter3D(iLayer,iC
                                    parentTracer % array3D    (iLayer,iC
                                    parentTracer % center3D   (iLayer,iC
                                    parentTracer % xGrad3D    (iLayer,iC
                                    parentTracer % yGrad3D    (iLayer,iC
                                    thisTracer % array3D      (iLayer,iC
                                    thisTracer % center3D     (iLayer,iC
                                    thisTracer % xGrad3D      (iLayer,iC
                                    thisTracer % yGrad3D      (iLayer,iC

                            enddo  ! iLayer
                         enddo     ! iCat
                      endif       ! maskCell
                   enddo        ! iCell

                endif   ! parentTracer % ndims

             elseif (thisTracer % nParents == 2) then   ! the grandparen

                if (parentTracer % ndims == 2) then   ! grandparent also

                   do iCell = 1, nCells
                      if (maskCell(iCell) == 1) then
                         do iCat = 1, nCategories
                            do iLayer = 1, nLayers

                               call compute_barycenter_coordinates(&
                                    geomAvgCell,                        
                                    iCell,                              
                                    thisTracer % xBarycenter3D  (iLayer,
                                    thisTracer % yBarycenter3D  (iLayer,
                                    grandparentTracer % array2D        (
                                    grandparentTracer % center2D       (
                                    grandparentTracer % xGrad2D        (
                                    grandparentTracer % yGrad2D        (
                                    parentTracer % array2D             (
                                    parentTracer % center2D            (
                                    parentTracer % xGrad2D             (
                                    parentTracer % yGrad2D             (
                                    thisTracer % array3D        (iLayer,
                                    thisTracer % center3D       (iLayer,
                                    thisTracer % xGrad3D        (iLayer,
                                    thisTracer % yGrad3D        (iLayer,

                            enddo  ! iLayer
                         enddo     ! iCat
                      endif       ! maskCell
                   enddo        ! iCell

                elseif (parentTracer % ndims == 3) then

                   if (grandparentTracer % ndims == 2) then

                      do iCell = 1, nCells
                         if (maskCell(iCell) == 1) then
                            do iCat = 1, nCategories
                               do iLayer = 1, nLayers

                                  call compute_barycenter_coordinates(&
                                       geomAvgCell,                     
                                       iCell,                           
                                       thisTracer % xBarycenter3D  (iLay
                                       thisTracer % yBarycenter3D  (iLay
                                       grandparentTracer % array2D      
                                       grandparentTracer % center2D     
                                       grandparentTracer % xGrad2D      
                                       grandparentTracer % yGrad2D      
                                       parentTracer % array3D      (iLay
                                       parentTracer % center3D     (iLay
                                       parentTracer % xGrad3D      (iLay
                                       parentTracer % yGrad3D      (iLay
                                       thisTracer % array3D        (iLay
                                       thisTracer % center3D       (iLay
                                       thisTracer % xGrad3D        (iLay
                                       thisTracer % yGrad3D        (iLay

                               enddo  ! iLayer
                            enddo     ! iCat
                         endif       ! maskCell
                      enddo        ! iCell

                   elseif (grandparentTracer % ndims == 3) then

                      do iCell = 1, nCells
                         if (maskCell(iCell) == 1) then
                            do iCat = 1, nCategories
                               do iLayer = 1, nLayers

                                  call compute_barycenter_coordinates(&
                                       geomAvgCell,                     
                                       iCell,                           
                                       thisTracer % xBarycenter3D  (iLay
                                       thisTracer % yBarycenter3D  (iLay
                                       grandparentTracer % array3D (iLay
                                       grandparentTracer % center3D(iLay
                                       grandparentTracer % xGrad3D (iLay
                                       grandparentTracer % yGrad3D (iLay
                                       parentTracer % array3D      (iLay
                                       parentTracer % center3D     (iLay
                                       parentTracer % xGrad3D      (iLay
                                       parentTracer % yGrad3D      (iLay
                                       thisTracer % array3D        (iLay
                                       thisTracer % center3D       (iLay
                                       thisTracer % xGrad3D        (iLay
                                       thisTracer % yGrad3D        (iLay

                               enddo  ! iLayer
                            enddo     ! iCat
                         endif       ! maskCell
                      enddo        ! iCell

                   endif   ! grandparentTracer % ndims

                elseif (thisTracer % nParents == 3) then

                   call mpas_log_write('IR, construct_linear_tracer_fiel
                        MPAS_LOG_CRIT)

                endif   ! parentTracer % ndims

             endif      ! thisTracer % nParents

          endif         ! thisTracer % hasChild

       endif            ! thisTracer % ndims

       ! clean up
       if (associated(dummyTracer)) then

          if (dummyTracer % ndims == 2) then
             if (associated(dummyTracer%xBarycenter2D)) deallocate(dummy
             if (associated(dummyTracer%yBarycenter2D)) deallocate(dummy
          elseif (dummyTracer % ndims == 3) then
             if (associated(dummyTracer%xBarycenter3D)) deallocate(dummy
             if (associated(dummyTracer%yBarycenter3D)) deallocate(dummy
          endif
          deallocate(dummyTracer)

       endif

       thisTracer => thisTracer % next

    enddo   ! while(associated)

  end subroutine construct_linear_tracer_fields

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine compute_gradient_2d
!
!> \brief  compute the gradient of a 2D scalar field
!> \author William Lipscomb
!> \date   April 2015
!> \details
!>  This routine computes the x and y coordinates of the gradient of a
!>  2D scalar field. The gradient is located at cell centers.
!
!-----------------------------------------------------------------------

  subroutine compute_gradient_2d(&
       nCells,                       &
       maxEdges,                     &
       nEdgesOnCell,                 &
       edgesOnCell,                  &
       cellsOnCell,                  &
       cellsOnEdge,                  &
       dcEdge,                       &
       coeffsReconstruct,            &
       on_a_sphere,                  &
       config_rotate_cartesian_grid, &
       transGlobalToCell,            &
       maskCell,                     &
       field,                        &
       mask,                         &
       xGrad,  yGrad,                &
       indexToCellID,                &
       indexToEdgeID,                &
       block)

    integer, intent(in) :: &
         nCells,           & !< Input: number of cells
         maxEdges            !< Input: max number of edges per cell

    integer, dimension(:), intent(in) :: &
         nEdgesOnCell        !< Input: number of edges per cell

    integer, dimension(:,:), intent(in) ::  &
         edgesOnCell,      & !< Input: index for each edge of a given ce
         cellsOnCell,      & !< Input: index for each cell neighbor of a
         cellsOnEdge         !< Input: index for each cell neighbor of a

    real(kind=RKIND), dimension(:), intent(in) :: &
         dcEdge              !< Input: distance between the 2 cell cente

    real(kind=RKIND), dimension(:,:,:), intent(in) ::  &
         coeffsReconstruct   !< Input: coefficients for reconstructing t
                             !         given normal components on edges

    logical, intent(in) ::   &
         on_a_sphere,               &  !< Input: T if flow is on a spher
         config_rotate_cartesian_grid  !< Input: if true, then the North

    real(kind=RKIND), dimension(:,:,:), intent(in) :: &
         transGlobalToCell   !< Input: 3x3 matrix for transforming vecto

    integer, dimension(:), intent(in) :: &
         maskCell            !< Input: = 1 for cells with ice, else = 0

    real(kind=RKIND), dimension(:,:), intent(in) :: &
         field               !< Input: 2D scalar field defined at cell c
                             !         1st index = nLayers; 2nd index = 

    integer, dimension(:,:), intent(in) :: &
         mask                !< Input: integer mask for parent tracer;
                             !         = 1 where field values for this t

    real(kind=RKIND), dimension(:,:), intent(out) :: &
         xGrad, yGrad        !< Output: x and y components of the gradie

    integer, dimension(:), intent(in) ::  &
         indexToCellID,    & !< Input: global index for each cell on a b
         indexToEdgeID       !< Input: global index for each edge on a b

    type(block_type), intent(in) :: &
         block               !< Input: local block (diagnostic only)

    ! local variables

    integer :: iCat, nCategories

    integer :: iCell, iEdge, iEdgeOnCell, iCellNeighbor

    real(kind=RKIND) :: &
         signGradient      ! = 1 or -1, depending on which direction is 

    real(kind=RKIND), dimension(:,:), allocatable ::   &
         normalGrad,     & ! normal components of the gradient, defined 
         globalGrad,     & ! gradient at cell center, in global x/y/z co
         globalGradRotate  ! rotated globalGrad vector

    real(kind=RKIND), dimension(:), allocatable ::   &
         zGrad             ! diagnostic only; should be much smaller tha

    ! find dimensions and allocate arrays
    nCategories = size(field,1)
    allocate(zGrad(nCategories))
    allocate(normalGrad(nCategories,maxEdges))
    allocate(globalGrad(nCategories,3))
    if (config_rotate_cartesian_grid) allocate(globalGradRotate(nCategor

    ! initialize the gradient
    xGrad(:,:) = 0.0_RKIND
    yGrad(:,:) = 0.0_RKIND
    zGrad(:) = 0.0_RKIND  ! diagnostic only

    ! loop over cells
    do iCell = 1, nCells

       if (maskCell(iCell) == 1) then  ! ice is present in the cell

          ! initialize gradient components
          normalGrad(:,:) = 0.0_RKIND
          globalGrad(:,:) = 0.0_RKIND

          ! loop over edges of this cell
          do iEdgeOnCell = 1, nEdgesOnCell(iCell)

             iCellNeighbor = cellsOnCell(iEdgeOnCell, iCell)

             ! compute the normal component of the gradient on this edge
             if (iCellNeighbor >= 1 .and. iCellNeighbor <= nCells) then 

                iEdge = edgesOnCell(iEdgeOnCell,iCell)

                do iCat = 1, nCategories

                   ! field values in cell and its neighbor have physical
                   if (mask(iCat,iCell) == 1 .and. mask(iCat,iCellNeighb

                      if (iCell == cellsOnEdge(1,iEdge)) then
                         signGradient =  1.0_RKIND
                      else
                         signGradient = -1.0_RKIND
                      end if

                      normalGrad(iCat,iEdgeOnCell) = signGradient * (fie

                   else   ! either or both field values do not have phys

                      normalGrad(iCat,iEdgeOnCell) = 0.0_RKIND

                   endif

                enddo   ! iCat

             else   ! there is no cell neighbor on this edge

                ! set gradient component = 0
                normalGrad(:,iEdgeOnCell) = 0.0_RKIND

             endif

             ! add the contribution of this normal component to the reco
             ! gradient at the cell center (in global x/y/z coordinates)
             globalGrad(:,1) = globalGrad(:,1) + coeffsReconstruct(1,iEd
             globalGrad(:,2) = globalGrad(:,2) + coeffsReconstruct(2,iEd
             globalGrad(:,3) = globalGrad(:,3) + coeffsReconstruct(3,iEd

          enddo  ! iEdgeOnCell

          ! The global gradient vector lives in Cartesian x/y/z space.
          ! If on a rotated grid, then rotate the vector by 90 degrees, 
          !  the true North Pole goes to (-1,0,0) and the true South Pol

          !TODO - Rotate the gradient vector if on a plane?

          if (config_rotate_cartesian_grid .and. on_a_sphere) then
             globalGradRotate(:,1) = -globalGrad(:,3)   ! xR = -z
             globalGradRotate(:,2) =  globalGrad(:,2)   ! yR = y
             globalGradRotate(:,3) =  globalGrad(:,1)   ! zR = x
             globalGrad(:,:) = globalGradRotate(:,:)
          endif

          ! transform from global x/y/z coordinates to local east/west c

          if (on_a_sphere) then

             xGrad(:,iCell) = transGlobalToCell(1,1,iCell) * globalGrad(
                            + transGlobalToCell(1,2,iCell) * globalGrad(
                            + transGlobalToCell(1,3,iCell) * globalGrad(

             yGrad(:,iCell) = transGlobalToCell(2,1,iCell) * globalGrad(
                            + transGlobalToCell(2,2,iCell) * globalGrad(
                            + transGlobalToCell(2,3,iCell) * globalGrad(

             ! Note: The zGrad component is never used; it is simply com
             !TODO - Comment out zGrad computation?
             zGrad(:) = transGlobalToCell(3,1,iCell) * globalGrad(:,1)  
                      + transGlobalToCell(3,2,iCell) * globalGrad(:,2)  
                      + transGlobalToCell(3,3,iCell) * globalGrad(:,3)

          else  ! on a plane; do a simple copy

             xGrad(:,iCell) = globalGrad(:,1)
             yGrad(:,iCell) = globalGrad(:,2)

          endif

       endif   ! maskCell = 1

       if (verboseConstruct .and. ctestOnProc .and. block % localBlockID
          if (iCell == ctest) then
             call mpas_log_write(' ')
             call mpas_log_write('iCat, iCell = $i $i', intArgs=(/iCatTe
             call mpas_log_write('field value = $r', realArgs=(/field(iC
             call mpas_log_write('neighbor values and edge gradients:')
             do iEdgeOnCell = 1, nEdgesOnCell(iCell)
                iCellNeighbor = cellsOnCell(iEdgeOnCell,iCell)
                iEdge = edgesOnCell(iEdgeOnCell,iCell)
                call mpas_log_write("$i $i $r $r", intArgs=(/iEdgeOnCell
                     realArgs=(/field(iCatTest,iCellNeighbor), normalGra
             enddo
             call mpas_log_write(' ')
             call mpas_log_write('Unlimited center gradient: $r $r $r', 
                  realArgs=(/xGrad(iCatTest,iCell), yGrad(iCatTest,iCell
          endif
       endif

    enddo  ! iCell

    ! cleanup
    deallocate(zGrad)
    deallocate(normalGrad)
    deallocate(globalGrad)
    if (config_rotate_cartesian_grid) deallocate(globalGradRotate)

  end subroutine compute_gradient_2d

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine compute_gradient_3d
!
!> \brief  compute the gradient of a 3D scalar field
!> \author William Lipscomb
!> \date   April 2015
!> \details
!>  This routine computes the x and y coordinates of the gradient of a
!>  3D scalar field. The gradient is located at cell centers.
!
!-----------------------------------------------------------------------

  subroutine compute_gradient_3d(&
       nCells,                       &
       maxEdges,                     &
       nEdgesOnCell,                 &
       edgesOnCell,                  &
       cellsOnCell,                  &
       cellsOnEdge,                  &
       dcEdge,                       &
       coeffsReconstruct,            &
       on_a_sphere,                  &
       config_rotate_cartesian_grid, &
       transGlobalToCell,            &
       maskCell,                     &
       field,                        &
       mask,                         &
       xGrad,  yGrad,                &
       indexToCellID,                &
       indexToEdgeID,                &
       block)

    integer, intent(in) :: &
         nCells,           & !< Input: number of cells
         maxEdges            !< Input: max number of edges per cell

    integer, dimension(:), intent(in) :: &
         nEdgesOnCell        !< Input: number of edges per cell

    integer, dimension(:,:), intent(in) ::  &
         edgesOnCell,      & !< Input: index for each edge of a given ce
         cellsOnCell,      & !< Input: index for each cell neighbor of a
         cellsOnEdge         !< Input: index for each cell neighbor of a

    real(kind=RKIND), dimension(:), intent(in) :: &
         dcEdge              !< Input: distance between the 2 cell cente

    real(kind=RKIND), dimension(:,:,:), intent(in) ::  &
         coeffsReconstruct   !< Input: coefficients for reconstructing t
                             ! given normal components on edges

    logical, intent(in) ::   &
         on_a_sphere,               &  !< Input: T if flow is on a spher
         config_rotate_cartesian_grid  !< Input: if true, then the North

    real(kind=RKIND), dimension(:,:,:), intent(in) :: &
         transGlobalToCell   !< Input: 3x3 matrix for transforming vecto

    integer, dimension(:), intent(in) :: &
         maskCell            !< Input: = 1 for cells with ice, else = 0

    real(kind=RKIND), dimension(:,:,:), intent(in) :: &
         field               !< Input: 3D scalar field defined at cell c
                             !         1st index = nCategories, 2nd inde

    integer, dimension(:,:,:), intent(in) :: &
         mask                !< Input: integer mask for parent tracer;
                             !         = 1 where field values for this t

    real(kind=RKIND), dimension(:,:,:), intent(out) :: &
         xGrad, yGrad        !< Output: x and y components of the gradie

    integer, dimension(:), intent(in) ::  &
         indexToCellID,    & !< Input: global index for each cell on a b
         indexToEdgeID       !< Input: global index for each edge on a b

    type(block_type), intent(in) :: &
         block               !< Input: local block (diagnostic only)

    ! local variables

    integer :: iCat, iLayer, nCategories, nLayers

    integer :: iCell, iEdge, iEdgeOnCell, iCellNeighbor

    real(kind=RKIND), dimension(:,:,:), allocatable ::   &
         normalGrad,     & ! normal components of the gradient, defined 
         globalGrad,     & ! gradient at cell center, in global x/y/z co
         globalGradRotate  ! rotated globalGrad vector

    real(kind=RKIND) :: &
         signGradient      ! = 1 or -1, depending on which direction is 

    real(kind=RKIND), dimension(:,:), allocatable :: &
         zGrad             ! diagnostic only; should be much smaller tha

    ! find dimensions and allocate arrays
    nLayers = size(field,1)
    nCategories = size(field,2)
    allocate(zGrad(nLayers,nCategories))
    allocate(normalGrad(nLayers,nCategories,maxEdges))
    allocate(globalGrad(nLayers,nCategories,3))
    if (config_rotate_cartesian_grid) allocate(globalGradRotate(nLayers,

    ! initialize the gradient
    xGrad(:,:,:) = 0.0_RKIND
    yGrad(:,:,:) = 0.0_RKIND
    zGrad(:,:) = 0.0_RKIND     ! diagnostic only

    ! loop over cells
    do iCell = 1, nCells

       if (maskCell(iCell) == 1) then  ! ice is present in the cell

          ! initialize gradient components
          normalGrad(:,:,:) = 0.0_RKIND
          globalGrad(:,:,:) = 0.0_RKIND

          ! loop over edges of this cell
          do iEdgeOnCell = 1, nEdgesOnCell(iCell)

             iCellNeighbor = cellsOnCell(iEdgeOnCell, iCell)

             ! compute the normal component of the gradient on this edge

             if (iCellNeighbor >= 1 .and. iCellNeighbor <= nCells) then 

                iEdge = edgesOnCell(iEdgeOnCell,iCell)

                do iCat = 1, nCategories
                   do iLayer = 1, nLayers

                      if (mask(iLayer,iCat,iCell) == 1 .and. mask(iLayer

                         ! field values in cell and its neighbor have ph
                         if (iCell == cellsOnEdge(1,iEdge)) then
                            signGradient =  1.0_RKIND
                         else
                            signGradient = -1.0_RKIND
                         end if

                         normalGrad(iLayer,iCat,iEdgeOnCell) = &
                              signGradient * (field(iLayer,iCat,iCellNei

                      else   ! either or both field values do not have p

                         normalGrad(iLayer,iCat,iEdgeOnCell) = 0.0_RKIND

                      endif

                   enddo   ! iCat
                enddo      ! iLayer

             else   ! there is no cell neighbor on this edge

                ! set gradient component = 0
                normalGrad(:,:,iEdgeOnCell) = 0.0_RKIND

             endif

             ! add the contribution of this normal component to the reco
             ! at the cell center (in global x/y/z coordinates)
             globalGrad(:,:,1) = globalGrad(:,:,1) + coeffsReconstruct(1
             globalGrad(:,:,2) = globalGrad(:,:,2) + coeffsReconstruct(2
             globalGrad(:,:,3) = globalGrad(:,:,3) + coeffsReconstruct(3

          enddo  ! iEdgeOnCell

          ! The global gradient vector lives in Cartesian x/y/z space.
          ! If on a rotated grid, then rotate the vector by 90 degrees, 
          !  the true North Pole goes to (-1,0,0) and the true South Pol

          !TODO - Rotate the gradient vector if on a plane?

          if (config_rotate_cartesian_grid .and. on_a_sphere) then
             globalGradRotate(:,:,1) = -globalGrad(:,:,3)   ! xR = -z
             globalGradRotate(:,:,2) =  globalGrad(:,:,2)   ! yR = y
             globalGradRotate(:,:,3) =  globalGrad(:,:,1)   ! zR = x
             globalGrad(:,:,:) = globalGradRotate(:,:,:)
          endif

          ! transform from global x/y/z coordinates to local east/west c

          if (on_a_sphere) then

             xGrad(:,:,iCell) = transGlobalToCell(1,1,iCell) * globalGra
                              + transGlobalToCell(1,2,iCell) * globalGra
                              + transGlobalToCell(1,3,iCell) * globalGra

             yGrad(:,:,iCell) = transGlobalToCell(2,1,iCell) * globalGra
                              + transGlobalToCell(2,2,iCell) * globalGra
                              + transGlobalToCell(2,3,iCell) * globalGra

             ! Note: The zGrad component is never used; it is simply com
             !TODO - Comment out zGrad computation?
             zGrad(:,:) = transGlobalToCell(3,1,iCell) * globalGrad(:,:,
                        + transGlobalToCell(3,2,iCell) * globalGrad(:,:,
                        + transGlobalToCell(3,3,iCell) * globalGrad(:,:,

          else  ! on a plane; do a simple copy

             xGrad(:,:,iCell) = globalGrad(:,:,1)
             yGrad(:,:,iCell) = globalGrad(:,:,2)

          endif

       endif   ! maskCell = 1

       if (verboseConstruct .and. ctestOnProc .and. block % localBlockID
          if (iCell == ctest) then
             call mpas_log_write(' ')
             call mpas_log_write('iLayer, iCat, iCell = $i $i $i', intAr
             call mpas_log_write('field value = $r', realArgs=(/field(iL
             call mpas_log_write('neighbor values and edge gradients:')
             do iEdgeOnCell = 1, nEdgesOnCell(iCell)
                iCellNeighbor = cellsOnCell(iEdgeOnCell,iCell)
                iEdge = edgesOnCell(iEdgeOnCell,iCell)
                call mpas_log_write('$i $i $r $r', intArgs=(/iEdgeOnCell
                     realArgs=(/field(iLayerTest,iCatTest,iCellNeighbor)
             enddo
             call mpas_log_write(' ')
             call mpas_log_write('Unlimited center gradient: $r $r $r', 
                  realArgs=(/xGrad(iLayerTest,iCatTest,iCell), yGrad(iLa
          endif
       endif

    enddo  ! iCell

    ! cleanup
    deallocate(zGrad)
    deallocate(normalGrad)
    deallocate(globalGrad)
    if (config_rotate_cartesian_grid) deallocate(globalGradRotate)

  end subroutine compute_gradient_3d

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine compute_barycenter_coordinates
!
!> \brief  compute the coordinates of the center of mass and related qua
!> \author William Lipscomb
!> \date   April 2015
!> \details
!>  This routine computes the x and y coordinates of a cell's center of 
!>  center of mass*tracer1, or center of mass*tracer1*tracer2.
!
!-----------------------------------------------------------------------

  subroutine compute_barycenter_coordinates(&
       geomAvgCell,                     &
       iCell,                           &
       xBarycenter,    yBarycenter,     &
       mean0, center0, xGrad0, yGrad0,  &
       mean1, center1, xGrad1, yGrad1,  &
       mean2, center2, xGrad2, yGrad2)

    type(geometric_avg_cell_type), pointer :: &
         geomAvgCell                       !< Input: derived type holdin

    integer, intent(in) :: iCell           !< Input: cell for which bary

    real(kind=RKIND), intent(out) ::  &
         xBarycenter, yBarycenter          !< Output: coordinates of bar

    real(kind=RKIND), intent(in), optional ::  &
         mean0, center0, xGrad0, yGrad0    !< Input:  mean value, center

    real(kind=RKIND), intent(in), optional ::  &
         mean1, center1, xGrad1, yGrad1    !< Input:  mean value, center

    real(kind=RKIND), intent(in), optional ::  &
         mean2, center2, xGrad2, yGrad2    !< Input:  mean value, center

    ! local variables

    real(kind=RKIND) ::  &
         c0,  &            ! coefficients in barycenter formulas
         cx,    cy,  &
         cxx,   cxy,   cyy,  &
         cxxx,  cxxy,  cxyy,  cyyy,   &
         cxxxx, cxxxy, cxxyy, cxyyy, cyyyy

    real(kind=RKIND) :: reciprocal, massTracerProd

    ! compute the barycenter coordinates, depending on how many tracer t
    ! Note: These formulas become more complex as the tracer hierarchy d

    if (.not.present(mean0) .and. .not.present(mean1) .and. .not.present

       ! barycenter = centroid
       xBarycenter = geomAvgCell % x(iCell)
       yBarycenter = geomAvgCell % y(iCell)

    elseif (.not.present(mean1) .and. .not.present(mean2)) then

       ! barycenter = center of mass
       c0 = center0
       cx = xGrad0
       cy = yGrad0
       if (abs(mean0) > 0.0_RKIND) then
          reciprocal = 1.0_RKIND / mean0
       else
          reciprocal = 0.0_RKIND
       endif

       xBarycenter = (c0 * geomAvgCell % x (iCell)  &
                    + cx * geomAvgCell % xx(iCell)  + cy * geomAvgCell %
                    * reciprocal
       yBarycenter = (c0 * geomAvgCell % y (iCell)  &
                    + cx * geomAvgCell % xy(iCell)  + cy * geomAvgCell %
                    * reciprocal

    elseif (.not.present(mean2)) then

       ! barycenter = center of mass*tracer1

       c0  = center0 * center1
       cx  = center0 * xGrad1  + xGrad0  * center1
       cy  = center0 * yGrad1  + yGrad0  * center1
       cxx = xGrad0  * xGrad1
       cxy = xGrad0  * yGrad1  + yGrad0  * xGrad1
       cyy = yGrad0  * yGrad1

       massTracerProd = mean0 * mean1
       if (abs(massTracerProd) > 0.0_RKIND) then
          reciprocal = 1.0_RKIND / massTracerProd
       else
          reciprocal = 0.0_RKIND
       endif

       xBarycenter = (c0  * geomAvgCell % x  (iCell) &
                    + cx  * geomAvgCell % xx (iCell) + cy  * geomAvgCell
                    + cxx * geomAvgCell % xxx(iCell) + cxy * geomAvgCell
                    * reciprocal
       yBarycenter = (c0  * geomAvgCell % y  (iCell) &
                    + cx  * geomAvgCell % xy (iCell) + cy  * geomAvgCell
                    + cxx * geomAvgCell % xxy(iCell) + cxy * geomAvgCell
                    * reciprocal

    else  ! mass field, tracer1 and tracer2 are all present

       ! barycenter = center of mass*tracer1*tracer2

       c0    = center0 * center1 * center2
       cx    = center0 * center1 * xGrad2   + center0 * xGrad1  * center
       cy    = center0 * center1 * yGrad2   + center0 * yGrad1  * center
       cxx   = center0 * xGrad1  * xGrad2   + xGrad0  * center1 * xGrad2
       cxy   = center0 * xGrad1  * yGrad2   + xGrad0  * yGrad1  * center
             + center0 * yGrad1  * xGrad2   + xGrad0  * center1 * yGrad2
       cyy   = center0 * yGrad1  * yGrad2   + yGrad0  * center1 * yGrad2
       cxxx  = xGrad0  * xGrad1  * xGrad2
       cxxy  = xGrad0  * xGrad1  * yGrad2   + xGrad0  * yGrad1  * xGrad2
       cxyy  = yGrad0  * yGrad1  * xGrad2   + yGrad0  * xGrad1  * yGrad2
       cyyy  = yGrad0  * yGrad1  * yGrad2

       massTracerProd = mean0 * mean1 * mean2
       if (abs(massTracerProd) > 0.0_RKIND) then
          reciprocal = 1.0_RKIND / massTracerProd
       else
          reciprocal = 0.0_RKIND
       endif

       xBarycenter = (c0   * geomAvgCell % x   (iCell) &
                    + cx   * geomAvgCell % xx  (iCell) + cy   * geomAvgC
                    + cxx  * geomAvgCell % xxx (iCell) + cxy  * geomAvgC
                    + cxxx * geomAvgCell % xxxx(iCell) + cxxy * geomAvgC
                                                                        
                    * reciprocal
       yBarycenter = (c0   * geomAvgCell % y   (iCell) &
                    + cx   * geomAvgCell % xy  (iCell) + cy   * geomAvgC
                    + cxx  * geomAvgCell % xxy (iCell) + cxy  * geomAvgC
                    + cxxx * geomAvgCell % xxxy(iCell) + cxxy * geomAvgC
                                                                        
                    * reciprocal

    endif

  end subroutine compute_barycenter_coordinates

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine limit_tracer_gradient_2d
!
!> \brief  limit the gradient of a 2d tracer field
!> \author William Lipscomb
!> \date   April 2015
!> \details
!>  This routine limits the gradient of a 2d tracer field so that the re
!>  value within a cell falls within the range of the values in the neig
!
!-----------------------------------------------------------------------

  subroutine limit_tracer_gradient_2d(&
       nCells,                       &
       nEdgesOnCell,                 &
       cellsOnCell,                  &
       xVertexOnCell, yVertexOnCell, &
       maskCell,                     &
       field,                        &
       fieldMask,                    &
       xBarycenter,   yBarycenter,   &
       xGrad,         yGrad)

    integer, intent(in) :: &
         nCells            !< Input: number of cells

    integer, dimension(:), intent(in) :: &
         nEdgesOnCell      !< Input: number of edges per cell

    integer, dimension(:,:), intent(in) ::  &
         cellsOnCell       !< Input: cell index for each edge neighbor o

    real(kind=RKIND), dimension(:,:), intent(in) ::  &
         field             !< Input: 2d field for which we are limiting 

    integer, dimension(:,:), intent(in) ::  &
         fieldMask         !< Input: mask = 1 where field value is physi

    real(kind=RKIND), dimension(:,:), intent(in) ::  &
         xVertexOnCell,  & !< Input: x (east) coordinate of vertex relat
         yVertexOnCell     !< Input: y (north) coordinate of vertex rela

    integer, dimension(:), intent(in) :: &
         maskCell          !< Input: = 1 for cells with ice, else = 0

    real(kind=RKIND), dimension(:,:), intent(in) ::  &
         xBarycenter,   &  !< Input: x (east) coordinate of barycenter o
         yBarycenter       !< Input: y (north) coordinate of barycenter 

    real(kind=RKIND), dimension(:,:), intent(inout) ::  &
         xGrad,         &  !< Input/output: x (east) component of gradie
         yGrad             !< Input/output: y (north) coordinate of bary
                           !  Gradient components are unlimited on input

    ! local variables

    integer :: nCategories   ! number of categories

    integer :: iCell, iVertex, iCat, iEdgeOnCell  ! counting indices
    integer :: iCellNeighbor   ! index of neighbor cell

    real(kind=RKIND), dimension(:), allocatable ::  &
         maxNeighbor,    &    ! max value of the field in a cell and its
         minNeighbor          ! min value of the field in a cell and its

    real(kind=RKIND), dimension(:), allocatable ::  &
         maxLocal,    &       ! max reconstructed value of the field wit
         minLocal             ! min reconstructed value of the field wit

    real(kind=RKIND) :: &
         deviationAtVertex          ! tracer deviation (i.e., difference

    real(kind=RKIND) ::  &
         gradFactor,     &          ! limiting factor for gradient, 0 < 
         gradFactor1, gradFactor2   ! the two candidates for gradFactor,
                                    ! (the smaller value is chosen)

    nCategories = size(field, 1)

    ! allocate temporary arrays
    allocate(maxNeighbor(nCategories))
    allocate(minNeighbor(nCategories))
    allocate(maxLocal(nCategories))
    allocate(minLocal(nCategories))

    ! loop over cells
    do iCell = 1, nCells

       if (maskCell(iCell) == 1) then   ! ice is present

          ! compute max and min values of this tracer in the cell and it

          ! initialize neighbor max and min to the value in iCell
          maxNeighbor(:) = field(:,iCell)
          minNeighbor(:) = field(:,iCell)

          ! loop over edges of the cell
          do iEdgeOnCell = 1, nEdgesOnCell(iCell)

             ! find the index of the neighbor cell
             iCellNeighbor = cellsOnCell(iEdgeOnCell,iCell)

             ! loop over categories
             do iCat = 1, nCategories

                ! modify the max and min, as appropriate
                if (fieldMask(iCat,iCellNeighbor) == 1) then
                   maxNeighbor(iCat) = max(maxNeighbor(iCat), field(iCat
                   minNeighbor(iCat) = min(minNeighbor(iCat), field(iCat
                endif

             enddo   ! iCat

          enddo      ! iEdgeOnCell

          ! convert the max and min to differences
          maxNeighbor(:) = maxNeighbor(:) - field(:,iCell)
          minNeighbor(:) = minNeighbor(:) - field(:,iCell)

          ! compute the max and min deviation of the reconstructed trace

          ! initialize local max and min for each category
          !TODO - huge and -huge?
          maxLocal(:) = 0.0_RKIND
          minLocal(:) = 0.0_RKIND

          ! loop over vertices of this cell
          do iVertex = 1, nEdgesOnCell(iCell)

             ! loop over categories
             do iCat = 1, nCategories

                ! for each vertex, compute the deviation from the mean v
                !  Note: The barycenter (i.e., the location were the tra
                !         coincides with the geometric center only for m
                !        This is why the x and y terms consist of the di
                !        the vertex coordinate and the barycenter coordi
                !        For nParents = 1, the barycenter is the center 
                !        For nParents = 2, the barycenter is the center 

                deviationAtVertex = xGrad(iCat,iCell) * (xVertexOnCell(i
                                  + yGrad(iCat,iCell) * (yVertexOnCell(i

                ! modify the max and min, as appropriate
                maxLocal(iCat) = max(maxLocal(iCat), deviationAtVertex)
                minLocal(iCat) = min(minLocal(iCat), deviationAtVertex)

             enddo  ! iCat

          enddo     ! iVertex

          ! compute the gradient limiting factor

          do iCat = 1, nCategories

             if (abs(maxLocal(iCat)) > abs(maxNeighbor(iCat))) then
                gradFactor1 = max (0.0_RKIND, maxNeighbor(iCat)/maxLocal
             else
                gradFactor1 = 1.0_RKIND
             endif

             if (abs(minLocal(iCat)) > abs(minNeighbor(iCat))) then
                gradFactor2 = max (0.0_RKIND, minNeighbor(iCat)/minLocal
             else
                gradFactor2 = 1.0_RKIND
             endif

             gradFactor = min(gradFactor1, gradFactor2)

             ! Reduce this factor slightly to avoid going out of bounds 
             ! This can happen with the current (Aug. 2015) geometry cal
             !  and an edge are very nearly parallel. In this case their
             !  in a small triangle lying very slightly outside the cell
             gradFactor = max(0.0_RKIND, gradFactor - eps11)

             ! limit the gradient components

             xGrad(iCat,iCell) = xGrad(iCat,iCell) * gradFactor
             yGrad(iCat,iCell) = yGrad(iCat,iCell) * gradFactor

          enddo   ! iCat

       endif     ! maskCell = 1

    enddo      ! iCell

    ! cleanup
    deallocate(maxNeighbor)
    deallocate(minNeighbor)
    deallocate(maxLocal)
    deallocate(minLocal)

  end subroutine limit_tracer_gradient_2d

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine limit_tracer_gradient_3d
!
!> \brief  limit the gradient of a 3d tracer field
!> \author William Lipscomb
!> \date   April 2015
!> \details
!>  This routine limits the gradient of a 3d tracer field so that the re
!>  value within a cell falls within the range of the values in the neig
!
!-----------------------------------------------------------------------

  subroutine limit_tracer_gradient_3d(&
       nCells,                       &
       nEdgesOnCell,                 &
       cellsOnCell,                  &
       xVertexOnCell, yVertexOnCell, &
       maskCell,                     &
       field,                        &
       fieldMask,                    &
       xGrad,         yGrad,         &
       xBarycenter2D, yBarycenter2D, &
       xBarycenter3D, yBarycenter3D)

    integer, intent(in) :: &
         nCells            !< Input: number of cells

    integer, dimension(:), intent(in) :: &
         nEdgesOnCell      !< Input: number of edges per cell

    integer, dimension(:,:), intent(in) ::  &
         cellsOnCell       !< Input: cell index for each edge neighbor o

    real(kind=RKIND), dimension(:,:,:), intent(in) ::  &
         field             !< Input: 3d field for which we are limiting 

    integer, dimension(:,:,:), intent(in) ::  &
         fieldMask         !< Input: mask = 1 where field value is physi

    real(kind=RKIND), dimension(:,:), intent(in) ::  &
         xVertexOnCell,  & !< Input: x (east) coordinate of vertex relat
         yVertexOnCell     !< Input: y (north) coordinate of vertex rela

    integer, dimension(:), intent(in) :: &
         maskCell            !< Input: = 1 for cells with ice, else = 0

    real(kind=RKIND), dimension(:,:,:), intent(inout) ::  &
         xGrad,         &  !< Input/output: x (east) component of gradie
         yGrad             !< Input/output: y (north) coordinate of bary
                           !  Gradient components are unlimited on input

    real(kind=RKIND), dimension(:,:), intent(in), optional ::  &
         xBarycenter2D, &  !< Input: x (east) coordinate of barycenter o
         yBarycenter2D     !< Input: y (north) coordinate of barycenter 

    real(kind=RKIND), dimension(:,:,:), intent(in), optional ::  &
         xBarycenter3D, &  !< Input: x (east) coordinate of barycenter o
         yBarycenter3D     !< Input: y (north) coordinate of barycenter 

    ! local variables

    integer :: nLayers       ! number of layers
    integer :: nCategories   ! number of categories

    integer :: iCell, iVertex, iCat, iLayer, iEdgeOnCell  ! counting ind
    integer :: iCellNeighbor   ! index of neighbor cell

    real(kind=RKIND), dimension(:,:), allocatable ::  &
         maxNeighbor,    &    ! max value of the field in a cell and its
         minNeighbor          ! min value of the field in a cell and its

    real(kind=RKIND), dimension(:,:), allocatable ::  &
         maxLocal,    &       ! max reconstructed value of the field wit
         minLocal             ! min reconstructed value of the field wit

    real(kind=RKIND) :: &
         deviationAtVertex          ! tracer deviation (i.e., difference

    real(kind=RKIND) ::  &
         gradFactor,     &          ! limiting factor for gradient, 0 < 
         gradFactor1, gradFactor2   ! the two candidates for gradFactor,
                                    ! (the smaller value is chosen)

    ! Make sure one set of barycentric coordinates was passed in.
    ! Note: The parent tracer can be either 2D or 3D. Rather than write 
    !       I made the barycenter coordinates optional arguments. But th
    !       one set or the other must be present.

    if (.not. (present(xBarycenter2D) .and. present(yBarycenter2D)) .and
        .not. (present(xBarycenter3D) .and. present(yBarycenter3D))) the
       call mpas_log_write('IR subroutine limit_tracer_gradient_3d requi
    endif

    nLayers     = size(field, 1)
    nCategories = size(field, 2)

    ! allocate temporary arrays
    allocate(maxNeighbor(nLayers,nCategories))
    allocate(minNeighbor(nLayers,nCategories))
    allocate(maxLocal(nLayers,nCategories))
    allocate(minLocal(nLayers,nCategories))

    ! loop over cells
    do iCell = 1, nCells

       if (maskCell(iCell) == 1) then  ! ice is present

          ! compute max and min values of this tracer in the cell and it

          ! initialize neighbor max and min for each category
          maxNeighbor(:,:) = field(:,:,iCell)
          minNeighbor(:,:) = field(:,:,iCell)

          ! loop over edges of the cell
          do iEdgeOnCell = 1, nEdgesOnCell(iCell)

             ! find the index of the neighbor cell
             iCellNeighbor = cellsOnCell(iEdgeOnCell,iCell)

             ! loop over layers and categories
             do iCat = 1, nCategories
                do iLayer = 1, nLayers

                   ! modify the max and min, as appropriate
                   if (fieldMask(iLayer,iCat,iCellNeighbor) == 1) then
                      maxNeighbor(iLayer,iCat) = max(maxNeighbor(iLayer,
                      minNeighbor(iLayer,iCat) = min(minNeighbor(iLayer,
                   endif

                enddo   ! iCat
             enddo      ! iLayer

          enddo      ! iEdgeOnCell

          ! convert the max and min to differences
          maxNeighbor(:,:) = maxNeighbor(:,:) - field(:,:,iCell)
          minNeighbor(:,:) = minNeighbor(:,:) - field(:,:,iCell)

          ! compute the max and min deviation of the reconstructed trace

          ! initialize local max and min for each category
          !TODO - huge and -huge?
          maxLocal(:,:) = 0.0_RKIND
          minLocal(:,:) = 0.0_RKIND

          if (present(xBarycenter2D) .and. present(yBarycenter2D)) then 

             ! loop over vertices of this cell
             do iVertex = 1, nEdgesOnCell(iCell)

                ! loop over layers and categories
                do iCat = 1, nCategories
                   do iLayer = 1, nLayers

                      ! for each vertex, compute the deviation from the 
                      !  Note: The barycenter (i.e., the location were t
                      !         coincides with the geometric center only
                      !        This is why the x and y terms consist of 
                      !        between the vertex coordinate and the bar
                      !        For nParents = 1, the barycenter is the c
                      !        For nParents = 2, the barycenter is the c

                      deviationAtVertex = &
                           xGrad(iLayer,iCat,iCell) * (xVertexOnCell(iVe
                         + yGrad(iLayer,iCat,iCell) * (yVertexOnCell(iVe

                      ! modify the max and min, as appropriate
                      maxLocal(iLayer,iCat) = max(maxLocal(iLayer,iCat),
                      minLocal(iLayer,iCat) = min(minLocal(iLayer,iCat),

                   enddo  ! iCat
                enddo     ! iLayer

             enddo     ! iVertex

          elseif (present(xBarycenter3D) .and. present(yBarycenter3D)) t

             ! loop over vertices of this cell
             do iVertex = 1, nEdgesOnCell(iCell)

                ! loop over layers and categories
                do iCat = 1, nCategories
                   do iLayer = 1, nLayers

                      ! for each vertex, compute the deviation from the 
                      !  Note: The barycenter (i.e., the location were t
                      !         coincides with the geometric center only
                      !        This is why the x and y terms consist of 
                      !        between the vertex coordinate and the bar
                      !        For nParents = 1, the barycenter is the c
                      !        For nParents = 2, the barycenter is the c

                      deviationAtVertex = &
                           xGrad(iLayer,iCat,iCell) * (xVertexOnCell(iVe
                         + yGrad(iLayer,iCat,iCell) * (yVertexOnCell(iVe

                      ! modify the max and min, as appropriate
                      maxLocal(iLayer,iCat) = max(maxLocal(iLayer,iCat),
                      minLocal(iLayer,iCat) = min(minLocal(iLayer,iCat),

                   enddo  ! iCat
                enddo     ! iLayer

             enddo     ! iVertex

          endif   ! xBarycenter and yBarycenter are 2d or 3d

          ! compute the gradient limiting factor

          do iCat = 1, nCategories
             do iLayer = 1, nLayers

                if (abs(maxLocal(iLayer,iCat)) > abs(maxNeighbor(iLayer,
                   gradFactor1 = max (0.0_RKIND, maxNeighbor(iLayer,iCat
                else
                   gradFactor1 = 1.0_RKIND
                endif

                if (abs(minLocal(iLayer,iCat)) > abs(minNeighbor(iLayer,
                   gradFactor2 = max (0.0_RKIND, minNeighbor(iLayer,iCat
                else
                   gradFactor2 = 1.0_RKIND
                endif

                gradFactor = min(gradFactor1, gradFactor2)

                ! Reduce this factor slightly to avoid going out of boun
                ! This can happen with the current (Aug. 2015) geometry 
                !  and an edge are very nearly parallel. In this case th
                !  in a small triangle lying very slightly outside the c

                gradFactor = max(0.0_RKIND, gradFactor - eps11)

                ! limit the gradient components

                xGrad(iLayer,iCat,iCell) = xGrad(iLayer,iCat,iCell) * gr
                yGrad(iLayer,iCat,iCell) = yGrad(iLayer,iCat,iCell) * gr

             enddo   ! iCat
          enddo      ! iLayer

       endif        ! maskCell = 1

    enddo         ! iCell

    ! cleanup
    deallocate(maxNeighbor)
    deallocate(minNeighbor)
    deallocate(maxLocal)
    deallocate(minLocal)

  end subroutine limit_tracer_gradient_3d

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine find_departure_points
!
!> \brief  find departure points associated with each vertex
!> \author William Lipscomb
!> \date   April 2015
!> \details
!>  This routine traces backward trajectories to locate the departure
!>  points associated with each vertex.
!
!-----------------------------------------------------------------------

  subroutine find_departure_points(&
       domain,                              &
       nVertices,                           &
       dt,                                  &
       uVelocity,    vVelocity,             &
       minLengthEdgesOnVertex,              &
       indexToVertexID,                     &
       departurePoint,                      &
       on_a_sphere)

    type(domain_type), intent(in) :: &
         domain             !< Input: domain

    integer, intent(in) :: &
         nVertices          !< Input: number of vertices

    real(kind=RKIND) ::  &
         dt                 !< Input: time step

    real(kind=RKIND), dimension(:) ::   &
         uVelocity, vVelocity   !< Input: eastward and northward compone

    real(kind=RKIND), dimension(:) ::  &
         minLengthEdgesOnVertex !< Input: minimum length of the edges on

    integer, dimension(:), pointer ::  &
         indexToVertexID        !< Input: global index for each vertex

    real(kind=RKIND), dimension(:,:), intent(out) :: &
         departurePoint         !< Output: x/y coordinates of departure 
                                !          1st index = 2, 2nd index = nV

    logical, intent(in) :: &
         on_a_sphere       !< Input: T if flow is on a sphere, F if on a

    ! local variables

    integer :: iVertex

    real(kind=RKIND), dimension(3) ::  &
         velocityGlobal   ! 3D velocity in global coordinates`

    real(kind=RKIND) :: trajectoryLength

    character(len=strKIND) :: &
         errorMessage ! error message for CFL warning

    ! initialize
    departurePoint(:,:) = 0.0_RKIND

    ! compute 3D velocity in global coordinates
    ! Note: The logic on a sphere is the same as on a plane.
    !TODO: Add an option to compute DPs more accurately using midpoint a

    ! loop over vertices
    do iVertex = 1, nVertices

       ! Note: Departure points are computed in vertex-based coordinates
       !       I tried translating to global coordinates, from which the
       !       further translated to edge-based coordinates.  But becaus
       !       projection differences, this led to negative areas.
       !       See the comments in subroutine get_geometry_incremental_r

       departurePoint(1,iVertex) = -uVelocity(iVertex) * dt
       departurePoint(2,iVertex) = -vVelocity(iVertex) * dt

    enddo   ! iVertex

    !TODO - The midpoint option could go here

    ! Check for potential CFL violations
    ! IR requires that the departure trajectory does not extend beyond t
    ! (4 cellneighbors for hexes, 6 for quads).  Here, for each vertex w
    ! is longer than the shortest of the edges that meet at the vertex. 
    ! The code might run successfully, but there are no guarantees.

    do iVertex = 1, nVertices

       ! compute the length of the departure trajectory
       trajectoryLength = sqrt(departurePoint(1,iVertex)**2 + departureP

       ! compare to the length of the shortest edge that meets at this v

       if (trajectoryLength > minLengthEdgesOnVertex(iVertex)) then
          write(errorMessage,*) 'Potential CFL violation in IR advection
          call mpas_log_write(trim(errorMessage), MPAS_LOG_ERR) ! We wil
          write(errorMessage,*) 'Speed at vertex =', trajectoryLength/dt
          call mpas_log_write(trim(errorMessage), MPAS_LOG_ERR) ! We wil
          write(errorMessage,*) 'Maximum safe speed =', minLengthEdgesOn
          call mpas_log_write(trim(errorMessage), MPAS_LOG_ERR) ! We wil
       endif

    enddo

  end subroutine find_departure_points

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine find_departure_triangles
!
!> \brief  find the departure triangles associated with each edge
!> \author William Lipscomb
!> \date   June 2015
!> \details
!>  This routine computes the vertices of the triangles in the departure
!>  regions associated with each edge, along with the triangle areas
!>  and the cell where each triangle lies.
!
!-----------------------------------------------------------------------

  subroutine find_departure_triangles(&
       nEdges,                                    &
       nCells,                                    &
       maxEdges,                                  &
       nTriPerEdgeRemap,                          &
       nEdgesOnCell,                              &
       xVertexOnEdge,    yVertexOnEdge,           &
       xVertexOnCell,    yVertexOnCell,           &
       verticesOnCell,                            &
       verticesOnEdge,                            &
       edgesOnCell,                               &
       cellsOnEdge,                               &
       remapEdge,                                 &
       cellsOnEdgeRemap,                          &
       edgesOnEdgeRemap,                          &
       vertexDegree,                              &
       departurePointIn,                          &
       maskEdge,                                  &
       xTriangle,        yTriangle,               &
       iCellTriangle,                             &
       triangleArea,                              &
       on_a_sphere,                               &
       transGlobalToCell,                         &
       indexToCellID,                             &
       indexToEdgeID,                             &
       indexToVertexID,                           &
       block)

    !-------------------------------------------------------------------
    ! Here is a diagram of the IR geometry on a hex mesh (vertexDegree =
    ! C denotes cells, V denotes vertices, E denotes edges, and D denote
    !                                                                   
    ! Note the following:                                               
    ! (1) IR computes fluxes across edges. The main edge has vertices V1
    ! (2) Cells C1 and C2 correspond to iCellOnEdge = 1 and 2, respectiv
    !     C1 lies in the left half-plane of the vector pointing from ver
    ! (3) There are two adjacent side cells: C3 and C4.                 
    !     C3 includes V1, and C4 includes V2.                           
    ! (4) There are four adjacent edges: E1, E2, E3 and E4.             
    !     Edges E1 and E3 include V1, with E1 in the left half-plane and
    !     Similarly, edges E2 and E4 contain V2, with E2 in the left hal
    ! (5) Each adjacent edge includes one vertex (V1 or V2) on the main 
    !     Vertices V3 to V6 lie on edges E1 to E4. That is, the vertex i
    ! (6) Departure point D1 connects to V1, and departure point D2 conn
    !     D1 and D2 may lie in either half-plane. (In the diagram, both 
    !     The line segment joining D1 or D2 may intersect one or more ed
    ! (7) The quadrilateral defined by points V1-V2-D2-D1 can lie in up 
    !     and can consist of up to 4 subtriangles (1 triangle in each si
    !     in C1 and/or C2.                                              
    !                                                                   
    !                      V3                         V4                
    !                        \                       /                  
    !                         \   D1-----------D2   /                   
    !                        E1\  |     C1     |   /E2                  
    !                           \ |            |  /                     
    !                    C3      \V1___________V2/     C4               
    !                            /               \                      
    !                           /                 \                     
    !                        E3/        C2         \E4                  
    !                         /                     \                   
    !                        /                       \                  
    !                      V5                         V6                
    !                                                                   
    ! Suppose we have a quad mesh (vertexDegree = 4) instead of a hex me
    ! Then the labeling is as follows.                                  
    !                                                                   
    !                             V3            V4                      
    !                             |             |                       
    !                         D1--|----------D2 |                       
    !                    C3    \  |E1    C1   \ |E2     C4              
    !                           \ |            \|                       
    !                 V7_________\|V1___________|V2_________V8          
    !                       E5    |             |     E6                
    !                             |             |                       
    !                    C5       |E3    C2     |E4     C6              
    !                             |             |                       
    !                             |             |                       
    !                             V5            V6                      
    !                                                                   
    ! Note:                                                             
    ! (1) We have two additional cells, C3 and C5.                      
    !     C3 and C5 include V1, with C3 in the left half-plane of the ed
    !     Similarly, C4 and C6 include V2, with C4 in the left half-plan
    ! (2) We have two additional edges, E5 and E6, that are (at least ap
    !     E5 includes V1, and E6 includes V2.                           
    ! (3) We have two additional vertices, V7 and V8. These lie on edges
    ! (4) The maximum number of departure triangles is 6 instead of 4, i
    !     in each of the 4 side cells in addition to the 2 triangles in 
    !     (This can happen if E5 and E6 bend up or down away from the ma
    !                                                                   
    ! The values of nTriPerEdgeRemap, maxCellsPerEdgeRemap, maxEdgesPerE
    ! in the Registry (6, 6, 6 and 8 respectively) are based on the quad
    ! are 4, 4, 4 and 6.                                                
    ! TODO - Modify the setup so that these remap dimensions are based o
    !                                                                   
    ! Most of the logic below is agnostic with respect to vertexDegree. 
    ! The main difference is that on the hex mesh, side triangles lie in
    !  for the quad mesh these triangles can also lie in C5 or C6.      
    !                                                                   
    !-------------------------------------------------------------------

    integer, intent(in) :: &
         nEdges,         &  !< Input: number of edges
         nCells,         &  !< Input: number of cells
         maxEdges,       &  !< Input: max number of edges per cell
         nTriPerEdgeRemap, &!< Input: max number of departure triangles 
         vertexDegree       !< Input: number of edges that meet at each 

    integer, dimension(:), intent(in) :: &
         nEdgesOnCell       !< Input: number of edges per cell

    real(kind=RKIND), dimension(:,:), intent(in) ::  &
         xVertexOnEdge, yVertexOnEdge,  & !< Input: x/y coordinates of v
         xVertexOnCell, yVertexOnCell     !< Input: x/y coordinates of v

    integer, dimension(:), intent(in) ::  &
         remapEdge            !< Input: = 1 if IR fluxes need to be comp
                              !        (i.e., = 1 for all edges of local

    integer, dimension(:,:), intent(in) :: &
         verticesOnCell,      & !< Input: vertex index for each vertex o
         verticesOnEdge,      & !< Input: vertex index for each vertex o
         edgesOnCell,         & !< Input: edge index for each edge of a 
         cellsOnEdge,         & !< Input: index for each cell neighborin
         cellsOnEdgeRemap,    & !< Input: index for each cell neighborin
                                !  Note:  Unlike cellsOnEdge, this inclu
         edgesOnEdgeRemap       !< Input: index for each edges neighbori
                                !  Note:  Unlike edgessOnEdge, this incl

    real(kind=RKIND), dimension(:,:), intent(inout) :: &
         departurePointIn       !< Input: x/y coordinates of departure p
                                !         1st index = 2, 2nd index = nVe

    integer, dimension(:), intent(out) :: &
         maskEdge               !< Output: = 1 for edges with potential 

    real(kind=RKIND), dimension(:,:,:), intent(out) ::  &
         xTriangle, yTriangle   !< Output: x and y coordinates of vertic
                                !          relative to the center of the
                                !          1st index = nQuadPoints, 2nd 

    real(kind=RKIND), dimension(:,:), intent(out) ::  &
         triangleArea           !< Output: area of departure triangles
                                !          positive if the triangle move

    integer, dimension(:,:), intent(out) :: &
         iCellTriangle          !< Output: index of the cell containing 

    logical, intent(in) :: &
         on_a_sphere            !< Input: T if flow is on a sphere, F if

    real(kind=RKIND), dimension(:,:,:), intent(in) :: &
         transGlobalToCell      !< Input: 3x3 matrix for transforming ve

    integer, dimension(:), intent(in) ::  &
         indexToCellID,   & !< Input: global index for each cell on a bl
         indexToVertexID, & !< Input: global index for each vertex on a 
         indexToEdgeID      !< Input: global index for each edge on a bl

    type(block_type), intent(in) :: &
         block              !< Input: local block (diagnostic only)

    ! local variables

    integer :: &
         triangleCount          ! running total of the number of departu

    logical :: &
         edgeIntersect,        &! true if the line segment joining the d
         edgeIntersectMain      ! true if the line segment joining the d

    real(kind=RKIND), dimension(2) ::  &
         intersectionPoint,   & ! x and y coordinates of the intersectio
                                ! one line is a side edge; the other lin
         intersectionPointMain  ! x and y coordinates of the intersectio
                                ! one line is the main (central) edge or
                                ! the other line joins the two departure

    integer, dimension(nTriPerEdgeRemap) ::  &
         triangleVertexOnEdge, &! vertexOnEdge index for a given triangl
         triangleVertexOnCell, &! vertexOnCell index for a given triangl
         fluxSign               ! sign of the flux across a given edge
                                ! (positive if going from cell 1 to cell

    real(kind=RKIND), dimension(2,2) ::  &
         edgeVertex,         & ! x/y coordinates of 2 vertices of edge
         edgeNeighborVertex    ! x/y coordinates of 2 vertices of neighb

    real(kind=RKIND), dimension(2,nTriPerEdgeRemap) ::  &
         edgeVector1,        & ! 2D vectors pointing along adjacent edge
         edgeVector2

    real(kind=RKIND), dimension(2,2) ::  &
         departurePoint        ! x/y coordinates of 2 departure points r
                               ! Note: The input vector, departurePointI

    real(kind=RKIND) :: quadArea, lenSquared

    logical, dimension(2) ::  &
         dpInHalfPlane         ! true if a departure point lies in the l

    integer :: iEdge, iCell, iVertex, iVertexOnCell, iEdgeOnCell, iVerte
    integer :: iCellOnEdgeRemap, iEdgeOnEdgeRemap, iVertexOnEdgeRemap
    integer :: iVertex1, iVertex2, iSideIndex, iOtherEdge, iOtherVertex
    integer :: n

    if (verboseGeometry) then
       call mpas_log_write('In find_departure_triangles')
       call mpas_log_write('nCells, maxEdges = $i $i', intArgs=(/nCells,

       if (etestOnProc .and. block % localBlockID == etestBlockID) then
          iEdge = etest
          call mpas_log_write('cellsOnEdgeRemap, test edge = $i', intArg
          do n = 1, 6
             iCell = cellsOnEdgeRemap(n,iEdge)
             if (iCell >= 1) then
                call mpas_log_write("$i", intArgs=(/indexToCellID(iCell)
             endif
          enddo
       endif
    endif   ! verbose

    ! initialize
    xTriangle(:,:,:) = 0.0_RKIND
    yTriangle(:,:,:) = 0.0_RKIND
    triangleArea(:,:) = 0.0_RKIND
    iCellTriangle(:,:) = 0
    fluxSign(:) = 0
    edgeVector1(:,:) = 0.0_RKIND
    edgeVector2(:,:) = 0.0_RKIND
    triangleVertexOnEdge(:) = 0
    triangleVertexOnCell(:) = 0

    ! Compute a mask of edges that potentially have nonzero fluxes.
    ! Must have (1) remapEdge = 1 and (2) departurePointIn has nonzero l

    maskEdge(:) = 0
    do iEdge = 1, nEdges
       if (remapEdge(iEdge) == 1) then
          do iVertexOnEdge = 1, 2
             iVertex = verticesOnEdge(iVertexOnEdge,iEdge)
             lenSquared = departurePointIn(1,iVertex)**2 + departurePoin
             if (lenSquared > 0.0_RKIND) maskEdge(iEdge) = 1
          enddo  ! iVertexOnEdge
       endif     ! remapEdge = 1
    enddo        ! iEdge

    ! loop over edges
    ! Note: The loop is over nEdges, which (unlike nEdgesSolve) includes

    do iEdge = 1, nEdges
       if (maskEdge(iEdge) == 1) then   !TODO - Modify indentation from 

          ! Compute the coordinates of the departure points in local edg
          ! Note: The logic is the same on a sphere as on a plane, becau
          !        vector uses vertex-based coordinates.
          !       I tried a different method where the departurePoint ve
          !        and then edge-based coordinates, but this led to nega
          !        See comments in subroutine get_geometry_incremental_r

          if (verboseGeometry .and. etestOnProc .and. block % localBlock
             if (iEdge == etest) then
                call mpas_log_write(' ')
                call mpas_log_write('Departure points, iEdge = $i', intA
             endif
          endif

          do iVertexOnEdge = 1, 2

             iVertex = verticesOnEdge(iVertexOnEdge,iEdge)

             ! Add the departurePoint vector computed above (in vertex-b
             ! The resulting vector points from the edge midpoint to the
             departurePoint(1,iVertexOnEdge) = xVertexOnEdge(iVertexOnEd
             departurePoint(2,iVertexOnEdge) = yVertexOnEdge(iVertexOnEd

             if (verboseGeometry .and. etestOnProc .and. block % localBl
                if (iEdge == etest) then
                   call mpas_log_write("$i $r $r", &
                        intArgs=(/indexToVertexID(iVertex)/), &
                        realArgs=(/departurePoint(1,iVertexOnEdge), depa
                endif
             endif

          enddo   ! iVertexOnEdge

          ! Set the coordinates of the 2 vertices on iEdge

          iVertex1 = verticesOnEdge(1,iEdge)
          iVertex2 = verticesOnEdge(2,iEdge)

          edgeVertex(1,1) = xVertexOnEdge(1,iEdge)
          edgeVertex(2,1) = yVertexOnEdge(1,iEdge)

          edgeVertex(1,2) = xVertexOnEdge(2,iEdge)
          edgeVertex(2,2) = yVertexOnEdge(2,iEdge)

          ! Determine whether each departure point lies in the left half
          !
          !  The possibilities are:
          ! (1) Both departure points lie in the left half-plane.
          !     The departure region is a convex quadrilateral.
          !     The flux across the edge is from cell 1 to cell 2 and is
          ! (2) Neither departure point lies in the left half-plane.
          !     The departure region is a convex quadrilateral.
          !     The flux across the edge is from cell 2 to cell 1 and is
          ! (3) One departure point lies in the left half-plane, and the
          !     The departure region consists of two triangles, one in t
          !     (a) The line segment connecting D1 and D2 intersects the
          !         contributes a positive flux; the other triangle cont
          !     (b) The line segment connecting D1 and D2 does not inter
          !         a flux of the same sign.  The flux is positive if th
          !         lies in the left half-plane, else the flux is negati
          !     Note: In case 3b the departure region is a quadrilateral

          do iVertexOnEdge = 1,2
             dpInHalfPlane(iVertexOnEdge) = point_in_half_plane(edgeVert
          enddo

          if (verboseGeometry .and. etestOnProc .and. block % localBlock
             if (iEdge == etest) then
                call mpas_log_write(' ')
                call mpas_log_write('edge vertex 1: $r', realArgs=(/edge
                call mpas_log_write('edge vertex 2: $r', realArgs=(/edge
                call mpas_log_write('Distance 1: $r', realArgs=(/&
                     sqrt( (edgeVertex(1,1) - departurePoint(1,1))**2 + 
                call mpas_log_write('Distance 2: $r', realArgs=(/&
                     sqrt( (edgeVertex(1,2) - departurePoint(1,2))**2 + 
                call mpas_log_write('Length of edge: $r', realArgs=(/&
                     sqrt( (edgeVertex(1,2) - edgeVertex(1,1))**2 + (edg
                call mpas_log_write('Length of D12: $r', realArgs=(/&
                     sqrt( (departurePoint(1,2) - departurePoint(1,1))**
                call mpas_log_write('dp1 in left half plane = $l', logic
                call mpas_log_write('dp2 in left half plane = $l', logic
             endif
          endif

          ! Compute the vertices and area of the departure triangles acr

          ! initialize the number of flux triangles for this edge
          triangleCount = 0

          ! Loop over the 4 side edges (E1, E2, E3 and E4).
          ! For each edge, determine whether the line segment joining D1
          ! If so, then add a side triangle.

          do iVertexOnEdge = 1, 2

             edgeNeighborVertex(:,1) = edgeVertex(:,iVertexOnEdge)   ! o

             do iSideIndex = 0, 1   ! 0 = left half-plane, 1 = right hal

                ! choose one of the 4 side edges
                iEdgeOnEdgeRemap = iVertexOnEdge + 2*iSideIndex   ! E1 a

                ! save the vertex of this side edge for later reference
                iVertexOnEdgeRemap = iEdgeOnEdgeRemap + 2  ! V3 and V5 f

                ! if the side edge exists, then compute its intersection

                iEdgeNeighbor = edgesOnEdgeRemap(iEdgeOnEdgeRemap,iEdge)

                if (iEdgeNeighbor >= 1 .and. iEdgeNeighbor <= nEdges) th

                   edgeNeighborVertex(1,2) = xVertexOnEdge(iVertexOnEdge
                   edgeNeighborVertex(2,2) = yVertexOnEdge(iVertexOnEdge

                   ! find whether the line segment joining D1 and D2 int
                   call find_line_intersection(&
                        departurePoint(:,1),     departurePoint(:,2),   
                        edgeNeighborVertex(:,1), edgeNeighborVertex(:,2)
                        edgeIntersect,                                  
                        intersectionPoint)

                else   ! the side edge does not exist

                   edgeIntersect = .false.

                endif

                if (edgeIntersect) then

                   ! add a triangle with vertices V1/D1/IP or V2/D2/IP
                   triangleCount = triangleCount + 1
                   xTriangle(1,triangleCount,iEdge) = edgeVertex(1,iVert
                   yTriangle(1,triangleCount,iEdge) = edgeVertex(2,iVert
                   xTriangle(2,triangleCount,iEdge) = departurePoint(1,i
                   yTriangle(2,triangleCount,iEdge) = departurePoint(2,i
                   xTriangle(3,triangleCount,iEdge) = intersectionPoint(
                   yTriangle(3,triangleCount,iEdge) = intersectionPoint(

                   ! identify the vertexOnEdge value (1 or 2) for this t
                   triangleVertexOnEdge(triangleCount) = iVertexOnEdge

                   ! identify the source cell where the triangle is loca
                   iCellTriangle(triangleCount,iEdge) = cellsOnEdgeRemap

                   ! identify the vertexOnCell value (1 to nEdgesOnCell)
                   iCell = iCellTriangle(triangleCount,iEdge)
                   do iVertexOnCell = 1, nEdgesOnCell(iCell)
                      if (verticesOnEdge(iVertexOnEdge,iEdge) == vertice
                         ! this is the vertex shared by iCell and iEdge
                         triangleVertexOnCell(triangleCount) = iVertexOn
                      endif
                   enddo

                   ! set the vectors that will be used as a basis for tr

                   if (on_a_sphere) then

                      ! first the edge on which the intersection point l
                      edgeVector1(:,triangleCount) = edgeNeighborVertex(

                      ! now the other side edge at this vertex
                      ! For vertexDegree = 3, E3 is paired with E1, and 
                      ! For vertexDegree = 4, either E1 or E3 is paired 

                      if (vertexDegree == 3) then  ! hex mesh
                         iOtherEdge = iEdgeOnEdgeRemap + 2
                         if (iOtherEdge > 4) iOtherEdge = iOtherEdge - 4
                      elseif (vertexDegree == 4) then  ! quad mesh
                         iOtherEdge = iVertexOnEdge + 4  ! E5 for V1; E6
                      endif  ! vertexDegree

                      iOtherVertex = iOtherEdge + 2 ! V3 and V5 for edge
                                                    ! V4 and V6 for E2 a
                      edgeNeighborVertex(1,2) = xVertexOnEdge(iOtherVert
                      edgeNeighborVertex(2,2) = yVertexOnEdge(iOtherVert
                      edgeVector2(:,triangleCount) = edgeNeighborVertex(

                   endif  ! on a sphere

                   ! set the sign of the flux
                   if (iSideIndex == 0) then  ! IP in left half-plane
                      fluxSign(triangleCount) = 1
                   else   ! IP in right half-plane
                      fluxSign(triangleCount) = -1
                   endif

                   ! If vertexDegree = 4 (quad mesh), then check whether
                   ! intersects E5 or E6.  If so, break the triangle abo

                   if (vertexDegree == 4) then

                      ! if E5 or E6 exists, then compute its intersectio

                      iEdgeOnEdgeRemap = iVertexOnEdge + 4  ! E5 or E6
                      iEdgeNeighbor = edgesOnEdgeRemap(iEdgeOnEdgeRemap,
                      if (iEdgeNeighbor >= 1 .and. iEdgeNeighbor <= nEdg

                         ! set edgeNeighborVertex(:,2) to V7 or V8; edge
                         edgeNeighborVertex(1,2) = xVertexOnEdge(iVertex
                         edgeNeighborVertex(2,2) = yVertexOnEdge(iVertex

                         ! find whether the line segment joining D1 and 
                         ! (not actually the main edge, but colinear wit
                         call find_line_intersection(&
                              departurePoint(:,1),     departurePoint(:,
                              edgeNeighborVertex(:,1), edgeNeighborVerte
                              edgeIntersectMain,                        
                              intersectionPointMain)

                      else  ! E5 or E6 does not exist

                         edgeIntersectMain = .false.

                      endif

                      if (edgeIntersectMain) then

                         ! change one vertex of the triangle just comput
                         xTriangle(3,triangleCount,iEdge) = intersection
                         yTriangle(3,triangleCount,iEdge) = intersection

                         ! change the source cell if necessary
                         if (iSideIndex == 0) then  ! IP in left half-pl
                            iCellTriangle(triangleCount,iEdge) = cellsOn

                            ! change triangleVertexOnCell
                            iCell = iCellTriangle(triangleCount,iEdge)
                            do iVertexOnCell = 1, nEdgesOnCell(iCell)
                               if (verticesOnEdge(iVertexOnEdge,iEdge) =
                                  ! this is the vertex shared by iCell a
                                  triangleVertexOnCell(triangleCount) = 
                               endif
                            enddo

                            if (on_a_sphere) then

                               ! change edgeVector1 (spherical mesh only
                               ! Currently, iVertexOnEdgeRemap = V3 or V
                               ! switch to V5 or V6 in right half-plane
                               ! Since edgeVector2 already points along 

                               iOtherVertex = iVertexOnEdgeRemap + 2    
                               edgeNeighborVertex(1,2) = xVertexOnEdge(i
                               edgeNeighborVertex(2,2) = yVertexOnEdge(i
                               edgeVector1(:,triangleCount) = edgeNeighb

                            endif

                         else    ! iSideIndex = 1; IP in right half-plan
                                 ! iCellTriangle is already correct (C3 
                                 ! Thus triangleVertexOnCell is also cor

                            if (on_a_sphere) then

                               ! change edgeVector1
                               ! Currently, iVertexOnEdgeRemap = V5 or V
                               ! switch to V3 or V4 in right half-plane
                               ! Since edgeVector2 already points along 

                               iOtherVertex = iVertexOnEdgeRemap - 2    
                               edgeNeighborVertex(1,2) = xVertexOnEdge(i
                               edgeNeighborVertex(2,2) = yVertexOnEdge(i
                               edgeVector1(:,triangleCount) = edgeNeighb

                            endif  ! on a sphere

                         endif  ! iSideIndex

                         ! add a triangle with vertices V1/V2, IP0 and I
                         triangleCount = triangleCount + 1
                         xTriangle(1,triangleCount,iEdge) = edgeVertex(1
                         yTriangle(1,triangleCount,iEdge) = edgeVertex(2
                         xTriangle(2,triangleCount,iEdge) = intersection
                         yTriangle(2,triangleCount,iEdge) = intersection
                         xTriangle(3,triangleCount,iEdge) = intersection
                         yTriangle(3,triangleCount,iEdge) = intersection

                         ! identify the source cell
                         if (iSideIndex == 0) then  ! IP in left half-pl
                            iCellTriangle(triangleCount,iEdge) = cellsOn
                         else    ! iSideIndex = 1; IP in right half-plan
                            iCellTriangle(triangleCount,iEdge) = cellsOn
                         endif

                         ! set vertexOnEdge (same as for the previous tr
                         triangleVertexOnEdge(triangleCount) = triangleV

                         ! set vertexOnCell (different from previous tri
                         iCell = iCellTriangle(triangleCount,iEdge)
                         do iVertexOnCell = 1, nEdgesOnCell(iCell)
                            if (verticesOnEdge(iVertexOnEdge,iEdge) == v
                               ! this is the vertex shared by iCell and 
                               triangleVertexOnCell(triangleCount) = iVe
                            endif
                         enddo

                         if (on_a_sphere) then

                            ! set the vectors that will be used as a bas
                            ! edgeVector1 should point toward iVertexOnE
                            edgeNeighborVertex(1,2) = xVertexOnEdge(iVer
                            edgeNeighborVertex(2,2) = yVertexOnEdge(iVer
                            edgeVector1(:,triangleCount) = edgeNeighborV

                            ! edgeVector2 is either E5 or E6, as for the
                            edgeVector2(:,triangleCount) = edgeVector2(:

                         endif

                         ! set the sign of the flux (same as for the pre
                         fluxSign(triangleCount) = fluxSign(triangleCoun

                      else    ! no intersection with E5 or E6, but may h

                         if (iSideIndex == 0) then  ! IP in left half-pl

                            ! iCellTriangle is already correct (C3 or C4

                         else   ! IP in right half-plane, where this tri

                            ! change the source cell
                            iCellTriangle(triangleCount,iEdge) = cellsOn

                            ! change triangleVertexOnCell
                            iCell = iCellTriangle(triangleCount,iEdge)
                            do iVertexOnCell = 1, nEdgesOnCell(iCell)
                               if (verticesOnEdge(iVertexOnEdge,iEdge) =
                                  ! this is the vertex shared by iCell a
                                  triangleVertexOnCell(triangleCount) = 
                               endif
                            enddo

                            ! Note: edgeVectors do not need to be change
                            !       edgeVector1 already points toward iV
                            !       edgeVector2 points toward V7 or V8

                         endif   ! iSideIndex

                      endif   ! edgeIntersectMain (E5 or E6)

                   endif   ! vertexDegree = 4 (quad mesh)

                   ! Switch the departure point to the side intersection
                   ! (for the purpose of computing triangle vertices in 
                   departurePoint(:,iVertexOnEdge) = intersectionPoint(:

                endif   ! edgeIntersect (E1, E2, E3 or E4)

             enddo   ! iSideIndex

          enddo   ! iVertexOnEdge

          ! Next compute vertices of the departure triangles in C1 and/o
          ! Either there is a departure quad on one side of the edge, wh
          !  or there is a departure triangle on each side of the edge.

          ! find whether the line segment joining D1 and D2 intersects t
          call find_line_intersection(&
               departurePoint(:,1), departurePoint(:,2),  &
               edgeVertex(:,1),     edgeVertex(:,2),      &
               edgeIntersectMain,                         &
               intersectionPointMain)

          if (edgeIntersectMain) then   !  one departure triangle on eac

             do iVertexOnEdge = 1, 2

                ! add triangle associated with this departure point; ver
                triangleCount = triangleCount + 1
                xTriangle(1,triangleCount,iEdge) = edgeVertex(1,iVertexO
                yTriangle(1,triangleCount,iEdge) = edgeVertex(2,iVertexO
                xTriangle(2,triangleCount,iEdge) = departurePoint(1,iVer
                yTriangle(2,triangleCount,iEdge) = departurePoint(2,iVer
                xTriangle(3,triangleCount,iEdge) = intersectionPointMain
                yTriangle(3,triangleCount,iEdge) = intersectionPointMain

                ! identify the vertexOnEdge value (1 or 2) for this tria
                ! Although the intersection point may lie much closer to
                !  the vertexOnEdge value is chosen based on iVertexOnEd
                triangleVertexOnEdge(triangleCount) = iVertexOnEdge

                ! choose the cell location and set the sign of the flux
                dpInHalfPlane(iVertexOnEdge) = &
                     point_in_half_plane(edgeVertex(:,1), edgeVertex(:,2
                if (dpInHalfPlane(iVertexOnEdge)) then  ! departure poin
                   iCellTriangle(triangleCount,iEdge) = cellsOnEdgeRemap
                   fluxSign(triangleCount) = 1
                else   ! departure point in right half-plane
                   iCellTriangle(triangleCount,iEdge) = cellsOnEdgeRemap
                   fluxSign(triangleCount) = -1
                endif

                ! identify the vertexOnCell value (1 to nEdgesOnCell) fo
                iCell = iCellTriangle(triangleCount,iEdge)
                do iVertexOnCell = 1, nEdgesOnCell(iCell)
                   if (verticesOnEdge(iVertexOnEdge,iEdge) == verticesOn
                      ! this is the vertex shared by iCell and iEdge
                      triangleVertexOnCell(triangleCount) = iVertexOnCel
                   endif
                enddo

                if (on_a_sphere) then  ! set the vectors that will be us

                   ! first the main edge that on which the intersection 
                   if (iVertexOnEdge == 1) then
                      iOtherVertex = 2
                   else
                      iOtherVertex = 1
                   endif
                   edgeVector1(:,triangleCount) = edgeVertex(:,iOtherVer

                   ! now the side edge at this vertex
                   ! Choose E1 or E3 if iVertexOnEdge = 1, else choose E

                   if (dpInHalfPlane(iVertexOnEdge)) then  ! departure p
                      iOtherEdge = iVertexOnEdge
                   else  ! departure point in right half-plane; choose E
                      iOtherEdge = iVertexOnEdge + 2
                   endif
                   edgeNeighborVertex(1,2) = &
                        xVertexOnEdge(iOtherEdge+2,iEdge)   ! V3 and V5 
                   edgeNeighborVertex(2,2) = yVertexOnEdge(iOtherEdge+2,
                   edgeVector2(:,triangleCount) = edgeNeighborVertex(:,2

                endif  ! on a sphere

             enddo

          else  ! no intersection with main edge; departure quad on one 

             ! There is a possible degenerate case where both departure 
             !  resulting in a departure quad with zero area.  Check for
             ! Note: You might think such a triangle would be harmless. 
             !       become slightly greater than zero on transformation
             !       Then if either or both DPs lies outside the central
             !       the range of the gradient limiter, leading to negat

             call quadrilateral_area(edgeVertex(:,1), edgeVertex(:,2), d

             if (quadArea > 0.0_RKIND) then  !TODO - change minimum quad

                ! add triangle with vertices V1, V2 and D1
                triangleCount = triangleCount + 1
                xTriangle(1,triangleCount,iEdge) = edgeVertex(1,1)      
                yTriangle(1,triangleCount,iEdge) = edgeVertex(2,1)
                xTriangle(2,triangleCount,iEdge) = edgeVertex(1,2)      
                yTriangle(2,triangleCount,iEdge) = edgeVertex(2,2)
                xTriangle(3,triangleCount,iEdge) = departurePoint(1,1)  
                yTriangle(3,triangleCount,iEdge) = departurePoint(2,1)

                ! identify the vertexOnEdge value (1 or 2) for this tria
                ! Somewhat arbitrarily, the triangle with vertices V1/V2
                ! The other triangle (with vertices V2/D1/D2) is assigne
                ! TODO: Think about handling this differently by constru
                !        assigning V1/D1 to vertex 1, and V2/D2 to verte
                !        would then be done later, after V1/D1 and V2/D2
                !       This would be conceptually cleaner, and might co

                triangleVertexOnEdge(triangleCount) = 1

                ! choose the source cell and set the sign of the flux
                dpInHalfPlane(1) = point_in_half_plane(edgeVertex(:,1), 
                if (dpInHalfPlane(1)) then  ! departure quad in C1
                   iCellTriangle(triangleCount,iEdge) = cellsOnEdgeRemap
                   fluxSign(triangleCount) = 1
                else
                   iCellTriangle(triangleCount,iEdge) = cellsOnEdgeRemap
                   fluxSign(triangleCount) = -1
                endif

                ! identify the vertexOnCell value (1 to nEdgesOnCell) fo
                iCell = iCellTriangle(triangleCount,iEdge)
                do iVertexOnCell = 1, nEdgesOnCell(iCell)
                   if (verticesOnEdge(1,iEdge) == verticesOnCell(iVertex
                      ! this is the vertex of iCell corresponding to ver
                      triangleVertexOnCell(triangleCount) = iVertexOnCel
                   endif
                enddo

                if (on_a_sphere) then  ! set the vectors that will be us

                   ! first the main edge that on which the intersection 
                   ! (recalling that this triangle is assigned to vertex
                   iVertexOnEdge = 1
                   iOtherVertex = 2
                   edgeVector1(:,triangleCount) = edgeVertex(:,iOtherVer

                   ! now a side edge at this vertex
                   ! Choose E1 or E3, since iVertexOnEdge = 1

                   if (dpInHalfPlane(iVertexOnEdge)) then  ! departure p
                      iOtherEdge = iVertexOnEdge
                   else  ! departure point in right half-plane; choose E
                      iOtherEdge = iVertexOnEdge + 2
                   endif
                   edgeNeighborVertex(1,2) = xVertexOnEdge(iOtherEdge+2,
                   edgeNeighborVertex(2,2) = yVertexOnEdge(iOtherEdge+2,
                   edgeVector2(:,triangleCount) = edgeNeighborVertex(:,2

                endif  ! on a sphere

                ! add triangle with vertices V2, D1 and D2
                triangleCount = triangleCount + 1
                xTriangle(1,triangleCount,iEdge) = edgeVertex(1,2)      
                yTriangle(1,triangleCount,iEdge) = edgeVertex(2,2)
                xTriangle(2,triangleCount,iEdge) = departurePoint(1,1)  
                yTriangle(2,triangleCount,iEdge) = departurePoint(2,1)
                xTriangle(3,triangleCount,iEdge) = departurePoint(1,2)  
                yTriangle(3,triangleCount,iEdge) = departurePoint(2,2)

                ! identify the vertexOnEdge value (1 or 2) for this tria
                ! Somewhat arbitrarily, this triangle is assigned to ver
                !  see comment above for the other central triangle
                triangleVertexOnEdge(triangleCount) = 2

                ! choose the source cell and set the sign of the flux
                ! Note: Since there is no intersection with the main edg
                !        so you might think they should always have the 
                !       However, suppose D1 lies directly on the edge an
                !       By definition, the edge itself is in the LHP. Th
                !        and triangle 2 (with nonzero area) is in the RH
                !        lies in the same half-plane (with the same sour

                dpInHalfPlane(2) = point_in_half_plane(edgeVertex(:,1), 
                if (dpInHalfPlane(2)) then  ! departure quad in C1
                   iCellTriangle(triangleCount,iEdge) = cellsOnEdgeRemap
                   fluxSign(triangleCount) = 1
                else
                   iCellTriangle(triangleCount,iEdge) = cellsOnEdgeRemap
                   fluxSign(triangleCount) = -1
                endif

                ! identify the vertexOnCell value (1 to nEdgesOnCell) fo
                iCell = iCellTriangle(triangleCount,iEdge)
                do iVertexOnCell = 1, nEdgesOnCell(iCell)
                   if (verticesOnEdge(2,iEdge) == verticesOnCell(iVertex
                      ! this is the vertex of iCell corresponding to ver
                      triangleVertexOnCell(triangleCount) = iVertexOnCel
                   endif
                enddo

                if (on_a_sphere) then  ! set the vectors that will be us

                   ! first the main edge on which the intersection point
                   ! (recalling that this triangle is assigned to vertex
                   iVertexOnEdge = 2
                   iOtherVertex = 1
                   edgeVector1(:,triangleCount) = edgeVertex(:,iOtherVer

                   ! now a side edge at this vertex
                   ! Choose E2 or E4, since iVertexOnEdge = 2

                   if (dpInHalfPlane(iVertexOnEdge)) then  ! departure p
                      iOtherEdge = iVertexOnEdge
                   else  ! departure point in right half-plane; choose E
                      iOtherEdge = iVertexOnEdge + 2
                   endif
                   edgeNeighborVertex(1,2) = xVertexOnEdge(iOtherEdge+2,
                   edgeNeighborVertex(2,2) = yVertexOnEdge(iOtherEdge+2,
                   edgeVector2(:,triangleCount) = edgeNeighborVertex(:,2

                endif  ! on a sphere

             endif  ! quadrilateral area > 0

          endif   ! edgeIntersectMain

          ! Above, we have found the vertices of each departure triangle
          ! Now find the vertices of each triangle relative to the cell 
          ! Also find the triangle area (positive if the flux is from ce

          do iTri = 1, triangleCount

             iCell = iCellTriangle(iTri,iEdge)

             if (iCell >= 1 .and. iCell <= nCells) then  ! source cell e

                if (verboseGeometry .and. etestOnProc .and. block % loca
                   if (iEdge == etest) then
                      call mpas_log_write(' ')
                      call mpas_log_write('vertices in edge-based coordi
                      do n = 1, 3
                         call mpas_log_write("$i $r $r", intArgs=(/n/), 
                      enddo
                      call mpas_log_write('edge-based triangle area = $f
                           abs (0.5_RKIND * ( (xTriangle(2,iTri,iEdge) -
                                              (yTriangle(3,iTri,iEdge) -
                                            - (yTriangle(2,iTri,iEdge) -
                                              (xTriangle(3,iTri,iEdge) -
                      call mpas_log_write('source cell = $i', intArgs=(/
                   endif
                endif

                !TODO: Compute triangle area in edge-based coordinates?
                !Then would use the edge-based triangle area instead of 

                call shift_vertices_of_departure_triangle(&
                     iEdge,                         &
                     iCell,                         &
                     nEdgesOnCell,                  &
                     on_a_sphere,                   &
                     xVertexOnEdge, yVertexOnEdge,  &
                     xVertexOnCell, yVertexOnCell,  &
                     edgeVector1(:,iTri),           &
                     edgeVector2(:,iTri),           &
                     xTriangle(1:3,iTri,iEdge),     &
                     yTriangle(1:3,iTri,iEdge),     &
                     triangleVertexOnEdge(iTri),    &
                     triangleVertexOnCell(iTri),    &
                     triangleArea(iTri,iEdge))

                ! choose the sign of the flux
                !TODO - Eliminate triangles with very small areas?
                triangleArea(iTri,iEdge) = triangleArea(iTri,iEdge) * fl

                if (verboseGeometry .and. etestOnProc .and. block % loca
                   if (iEdge == etest) then
                      call mpas_log_write('vertices in cell-based coordi
                      do n = 1, 3
                         call mpas_log_write('$i $f $f', intArgs=(/n/), 
                      enddo
                      call mpas_log_write('cell-based triangle area = $f
                   endif
                endif

             else   ! source cell does not exist

                ! do nothing, since we already have triangleArea = 0

             endif  ! source cell exists

          enddo   ! iTri

       endif      ! maskEdge = 1
    enddo         ! iEdge

  end subroutine find_departure_triangles

!-----------------------------------------------------------------------
!  routine shift_vertices_of_departure_triangle
!
!> \brief  find vertices of a departure triangle relative to the cell ce
!> \author William Lipscomb
!> \date   August 2015
!> \details
!>  This routine translates the vertex coordinates of a departure triang
!>  from edge-based to cell-based coordinates. It does this by locating
!>  triangle vertices in a basis defined by adjacent cell edges, and the
!>  transforming to a cell-centered basis.
!
!-----------------------------------------------------------------------

  subroutine shift_vertices_of_departure_triangle(&
       iEdge,                         &
       iCell,                         &
       nEdgesOnCell,                  &
       on_a_sphere,                   &
       xVertexOnEdge, yVertexOnEdge,  &
       xVertexOnCell, yVertexOnCell,  &
       edgeVector1,   edgeVector2,    &
       xTriangle,     yTriangle,      &
       triangleVertexOnEdge,          &
       triangleVertexOnCell,          &
       triangleArea)

    integer, intent(in) :: &
         iEdge,          &   !< Input: edge across which the triangle is
         iCell               !< Input: source cell where the triangle is

    integer, dimension(:), intent(in) :: &
         nEdgesOnCell        !< Input: number of edges per cell

    logical, intent(in) :: &
         on_a_sphere         !< Input: T if flow is on a sphere, F if on

    real(kind=RKIND), dimension(:,:), intent(in) ::  &
         xVertexOnEdge,    & !< Input: x (east) coordinate of edge verte
         yVertexOnEdge       !< Input: y (north) coordinate of edge vert

    real(kind=RKIND), dimension(:,:), intent(in) ::  &
         xVertexOnCell,    & !< Input: x (east) coordinate of cell verte
         yVertexOnCell       !< Input: y (north) coordinate of cell vert

    ! Note: Together, edgeVector1 and edgeVector2 define a basis for loc
    !       Both edges are among the edges included in the diagrams at t
    !       find_departure_triangles (7 for quads, 5 for hexes).
    !       The edges are assumed to be adjacent and to share a vertex; 
    !       Both edges must belong to the source cell, with the second e
    !       when proceeding CCW around the cell. This implies that the c

    real(kind=RKIND), dimension(2), intent(inout) ::  &
         edgeVector1,      & !< Input: x and y coordinates of a vector p
         edgeVector2         !< Input: x and y coordinates for a vector 
                             ! These are intent(inout) in case they need

    real(kind=RKIND), dimension(3), intent(inout) ::  &
         xTriangle, yTriangle  !< Input/output: x and y coordinates of v
                               !                On input: relative to th
                               !                On output: relative to t
                               ! Note: It is assumed that the first of t
                               !       The other two points will be depa
                               !       (or possibly another edge vertex)

    integer, intent(in) ::  &
         triangleVertexOnEdge, &!< Input: vertexOnEdge index for a given
         triangleVertexOnCell   !< Input: vertexOnCell index for a given

    real(kind=RKIND), intent(out) ::  &
         triangleArea           !< Output: area of the triangle

    ! local variables

    integer :: iTrivert

    integer :: iVertexOnCell, iVertexOnCell_p1, iVertexOnCell_m1

    real(kind=RKIND) :: coeff_a, coeff_b, denom, crossProduct

    real(kind=RKIND), dimension(2) :: &
         edgeVectorTemp,   &  ! temporary vector
         edgeVector1OnCell, edgeVector2OnCell  ! input edgeVectors in ce

    character(len=strKIND) :: &
         errorMessage ! error message for abort

    ! This subroutine has two methods for transforming from edge-based t
    !  a simple method for planar meshes and a more complex method for s
    !
    ! A picture may be useful in understanding the more complex method, 
    ! Consider a side triangle that shares one vertex with iEdge and lie
    ! (This is for a quad mesh, but the same method applies to a hex mes
    !
    !                V3            V4
    !                |             |
    !         D1-----|I            |
    !            \   |             |
    !             \  |E1           |E2
    !              \ |             |
    !    V7________ \V1____________V2__________V8
    !          E5    |             |     E6
    !                |             |
    !                |E3           |E4
    !                |             |
    !                |             |
    !                V5            V6
    !
    ! The 2D basis vectors are u1 = V3 - V1  (the vector pointing along 
    !                          u2 = V7 - V1  (the vector pointing along 
    !
    ! The steps for each triangle vertex (V1, D1 or I) are as follows:
    ! (1) Given the (x,y) coordinates relative to the midpoint of the ma
    !     subtract x/yVertexOnEdge to get coordinates relative to V1.
    !     Thus V1 will have coordinates (0,0).
    ! (2) Next, express the triangle vertex coordinates relative to V1 a
    !     linear combination of the basis vectors u1 and u2:
    !           (x,y) = a*u1 + b*u2
    !     The formulas are as follows:
    !           a = (x*u2(2) - y*u2(1)) / (u1(1)*u2(2) - u2(1)*u1(2))
    !           b = (y*u1(1) - x*u1(2)) / (u1(1)*u2(2) - u2(1)*u1(2))
    !     Note: The denominator is just the magnitude of the cross-produ
    !     Since the two vectors are never parallel, it must be nonzero.
    ! (3) Given the coefficients a and b, transform to the cell-centered
    !           (x_c, y_c) = a*u1_c + b*u2_c
    !     where u1_c and u2_c are the same edges as u1 and u2, but given
    !     cell-based coordinates.
    ! One property of this method is that any point lying on an edge in 
    ! coordinates (such that either a = 0 or b = 0) will also lie on tha
    ! in cell-based coordinates.
    !
    ! You might ask: Why go to all this trouble?  For instance, why not 
    !  x/yVertexOnEdge and add x/yVertexOnCell, as for a plane?
    !
    ! The answer is that on a sphere, a point lying on an edge in edge-b
    !  will not necessarily lie on that edge in cell-based coordinates. 
    !  slightly outside the source cell and therefore outside the range 
    !  determined by the gradient limiter.  This can result in small neg
    !  under transport.
    !
    ! For future reference: A drawback of this method--at least aestheti
    ! when we have two central triangles that are part of a departure qu
    ! one triangle is (somewhat arbitrarily) referenced to V1 and the ot
    ! This means that when the two triangles are separately transformed 
    ! they can overlap.
    ! I am not sure whether this is a bad thing.  I don't think it will 
    ! (e.g., tracer monotonicity).  If we decide later that it is a bad 
    ! an alternative would be to write a separate procedure to deal with

    if (on_a_sphere) then   ! use the more complex method with an expans

       ! This method requires edgeVector1 x edgeVector2 < 0.
       ! If this is not already the case, then interchange the two vecto

       ! Also check that the cross product is nonzero; else the vectors 
       ! This can happen on a sphere for cells near the poles.
       ! TODO - Mask out cells and edges near the poles on the spherical

       call cross_product_2d(edgeVector1, edgeVector2, &
            crossProduct)

       if (abs(crossProduct) < eps11) then  ! the two vectors are (nearl
          call mpas_log_write('IR: basis vectors for IR coordinate trans
               MPAS_LOG_CRIT, intArgs=(/iEdge, iCell/))
       endif

       if (crossProduct > 0.0_RKIND) then
          edgeVectorTemp(:) = edgeVector1(:)
          edgeVector1(:)    = edgeVector2(:)
          edgeVector2(:)    = edgeVectorTemp(:)
       endif

       ! Transform the two edge vectors to cell-based coordinates.
       ! Note: It is assumed that edgeVector2 follows edgeVector1 when p
       !       Thus edgeVector1 is the difference between iVertexOnCell 
       !        whereas edgeVector2 is the difference between iVertexOnC
       iVertexOnCell = triangleVertexOnCell
       iVertexOnCell_m1 = iVertexOnCell - 1
       if (iVertexOnCell_m1 < 1) &
            iVertexOnCell_m1 = iVertexOnCell_m1 + nEdgesOnCell(iCell)
       iVertexOnCell_p1 = iVertexOnCell + 1
       if (iVertexOnCell_p1 > nEdgesOnCell(iCell)) &
            iVertexOnCell_p1 = iVertexOnCell_p1 - nEdgesOnCell(iCell)

       edgeVector1OnCell(1) = xVertexOnCell(iVertexOnCell_m1,iCell) - xV
       edgeVector1OnCell(2) = yVertexOnCell(iVertexOnCell_m1,iCell) - yV

       edgeVector2OnCell(1) = xVertexOnCell(iVertexOnCell_p1,iCell) - xV
       edgeVector2OnCell(2) = yVertexOnCell(iVertexOnCell_p1,iCell) - yV

       denom = edgeVector1(1)*edgeVector2(2) - edgeVector2(1)*edgeVector

       ! loop over the 3 triangle vertices
       do iTriVert = 1, 3

          ! Given the x/y coordinates relative to iEdge, compute x/y coo
          ! relative to the first triangle vertex (which itself is a ver

          xTriangle(iTriVert) = xTriangle(iTriVert)  &
                              - xVertexOnEdge(triangleVertexOnEdge,iEdge

          yTriangle(iTriVert) = yTriangle(iTriVert)  &
                              - yVertexOnEdge(triangleVertexOnEdge,iEdge

          ! Compute the coefficients a and b in the basis defined by the

          coeff_a = (xTriangle(iTriVert) * edgeVector2(2) - yTriangle(iT
          coeff_b = (yTriangle(iTriVert) * edgeVector1(1) - xTriangle(iT

          ! Express the triangle vertex in cell-based coordinates by tak
          ! of the two edge vectors

          xTriangle(iTriVert) = xVertexOnCell(triangleVertexOnCell,iCell
                              + coeff_a * edgeVector1OnCell(1) + coeff_b
          yTriangle(iTriVert) = yVertexOnCell(triangleVertexOnCell,iCell
                              + coeff_a * edgeVector1OnCell(2) + coeff_b

       enddo  ! iTriVert

    else   ! on a plane; do a simpler calculation that gives the same re

       ! loop over triangle vertices
       do iTriVert = 1, 3

          xTriangle(iTriVert) = xTriangle(iTriVert)  &
                              - xVertexOnEdge(triangleVertexOnEdge,iEdge
                              + xVertexOnCell(triangleVertexOnCell,iCell

          yTriangle(iTriVert) = yTriangle(iTriVert)  &
                              - yVertexOnEdge(triangleVertexOnEdge,iEdge
                              + yVertexOnCell(triangleVertexOnCell,iCell

       enddo   ! iTriVert

    endif  ! on a sphere

    ! compute the area of the triangle

    triangleArea = abs (0.5_RKIND * ( (xTriangle(2) - xTriangle(1)) * (y
                                    - (yTriangle(2) - yTriangle(1)) * (x

  end subroutine shift_vertices_of_departure_triangle

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine get_triangle_quadrature_points
!
!> \brief  quadrature points for integrating over triangles
!> \author William Lipscomb
!> \date   March 2015
!> \details
!>  This routine computes quadrature points for integrating over triangl
!>  up to 6 points as required to integrate 4th degree polynomials exact
!
!-----------------------------------------------------------------------
!
! For each triangle, find the coordinates of the quadrature points neede
!  to compute integrals of polynomials up to 4th degree.
! Two options here: Either compute 3 quadrature points as required for
!  linear/quadratic polynomials, or 6 points as required for cubic/quart
!
! I2 = A * (f(p1) + f(p2) + f(p3))
! where A is the triangle area, and the three quadrature points are loca
! halfway between the midpoint and the three vertices of the triangle.
!
! I4 = A * { w1 * [f(p1) + f(p2) + f(p3)]
!          + w2 * [f(p4) + f(p5) + f(p6)]}
!
! where w1 = 0.109951743655321885
!       w2 = 0.223381589678011389
!
!       p1 = q1*(x1,y1) +  q1*(x2,y2) + q2*(x3,y3)
!       p2 = q1*(x1,y1) +  q2*(x2,y2) + q1*(x3,y3)
!       p3 = q2*(x1,y1) +  q1*(x2,y2) + q1*(x3,y3)
!       p4 = q3*(x1,y1) +  q4*(x2,y2) + q4*(x3,y3)
!       p5 = q4*(x1,y1) +  q3*(x2,y2) + q4*(x3,y3)
!       p6 = q4*(x1,y1) +  q4*(x2,y2) + q3*(x3,y3)
!
!       (x1,y1), (x2,y2) and (x3,y3) are the triangle vertices
!
!       q1 = 0.0915762135097704655
!       q2 = 0.816847572980458514
!       q3 = 0.108103018168070275
!       q4 = 0.445948490915964113
!
!-----------------------------------------------------------------------

  subroutine get_triangle_quadrature_points (&
       nEdges,            &
       nTriPerEdgeRemap,  &
       maskEdge,          &
       xTriangle, yTriangle)

    integer, intent(in) :: &
         nEdges,           & !< Input: number of edges
         nTriPerEdgeRemap    !< Input: number of triangles per edge

    integer, dimension(:), intent(in) ::  &
         maskEdge           !< Input: = 1 if IR fluxes need to be comput

    real(kind=RKIND), dimension(:,:,:), intent(inout) :: &  ! nQuadPoint
         xTriangle, yTriangle   !< Input/output: on input, coordinates o
                                !<               on output, coordinates 

    ! local variables

    integer ::   &
         iEdge, iTri            ! counting indices

    real(kind=RKIND) ::  &
         xMidpoint, yMidpoint   ! coordinates of triangle midpoint

    real(kind=RKIND) ::  &
         x1Vertex, y1Vertex,  &     ! coordinates of triangle vertices
         x2Vertex, y2Vertex,  &
         x3Vertex, y3Vertex

    if (nQuadPoints == 3) then

       ! compute 3 quadrature points that are accurate for polynomials u
       ! Not used in CICE (which uses 6 quadrature points), but likely t

       do iEdge = 1, nEdges
          if (maskEdge(iEdge) == 1) then

             do iTri = 1, nTriPerEdgeRemap

                ! coordinates of triangle midpoint
                xMidpoint = (xTriangle(1,iTri,iEdge) + xTriangle(2,iTri,
                yMidpoint = (xTriangle(1,iTri,iEdge) + xTriangle(2,iTri,

                ! coordinates of 3 quadrature points
                xTriangle(1,iTri,iEdge) = 0.5_RKIND * (xTriangle(1,iTri,
                yTriangle(1,iTri,iEdge) = 0.5_RKIND * (yTriangle(1,iTri,

                xTriangle(2,iTri,iEdge) = 0.5_RKIND * (xTriangle(2,iTri,
                yTriangle(2,iTri,iEdge) = 0.5_RKIND * (yTriangle(2,iTri,

                xTriangle(3,iTri,iEdge) = 0.5_RKIND * (xTriangle(3,iTri,
                yTriangle(3,iTri,iEdge) = 0.5_RKIND * (yTriangle(3,iTri,

             enddo     ! nTriPerEdgeRemap

          endif        ! maskEdge = 1
       enddo           ! iEdge

    elseif (nQuadPoints == 6) then

       ! compute coordinates of 6 quadrature points that are accurate fo
       do iEdge = 1, nEdges
          if (maskEdge(iEdge) == 1) then

             do iTri = 1, nTriPerEdgeRemap

                ! save coordinates of the 3 vertices
                x1Vertex = xTriangle(1,iTri,iEdge)
                y1Vertex = yTriangle(1,iTri,iEdge)
                x2Vertex = xTriangle(2,iTri,iEdge)
                y2Vertex = yTriangle(2,iTri,iEdge)
                x3Vertex = xTriangle(3,iTri,iEdge)
                y3Vertex = yTriangle(3,iTri,iEdge)

                ! coordinates of 6 quadrature points

                xTriangle(1,iTri,iEdge) = q1TriangleQP * x1Vertex + q1Tr
                yTriangle(1,iTri,iEdge) = q1TriangleQP * y1Vertex + q1Tr

                xTriangle(2,iTri,iEdge) = q1TriangleQP * x1Vertex + q2Tr
                yTriangle(2,iTri,iEdge) = q1TriangleQP * y1Vertex + q2Tr

                xTriangle(3,iTri,iEdge) = q2TriangleQP * x1Vertex + q1Tr
                yTriangle(3,iTri,iEdge) = q2TriangleQP * y1Vertex + q1Tr

                xTriangle(4,iTri,iEdge) = q3TriangleQP * x1Vertex + q4Tr
                yTriangle(4,iTri,iEdge) = q3TriangleQP * y1Vertex + q4Tr

                xTriangle(5,iTri,iEdge) = q4TriangleQP * x1Vertex + q3Tr
                yTriangle(5,iTri,iEdge) = q4TriangleQP * y1Vertex + q3Tr

                xTriangle(6,iTri,iEdge) = q4TriangleQP * x1Vertex + q4Tr
                yTriangle(6,iTri,iEdge) = q4TriangleQP * y1Vertex + q4Tr

             enddo   ! nTriPerEdgeRemap

          endif      ! maskEdge = 1
       enddo         ! nEdges

    else   ! nQuadPoint /= 3 or 6

       call mpas_log_write('IR must have nQuadPoints = 3 or 6', MPAS_LOG

    endif            ! nQuadPoints

  end subroutine get_triangle_quadrature_points

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine integrate_fluxes_over_triangles
!
!> \brief  integration of mass and tracer fluxes over departure triangle
!> \author William Lipscomb
!> \date   March 2015
!> \details
!>  This routine sums over quadrature points in each departure triangle 
!>  obtain the area-integrated fluxes of masses and tracers across cell 
!
!-----------------------------------------------------------------------

  subroutine integrate_fluxes_over_triangles(&
       tracersHead,          &
       nCells,               &
       nEdges,               &
       maskEdge,             &
       xTriangle, yTriangle, &
       triangleArea,         &
       cellsOnEdge,          &
       iCellTriangle,        &
       indexToCellID,        &
       indexToEdgeID,        &
       block,                &
       ierr)

    type(tracer_type), pointer :: &
         tracersHead      !< Input/output: pointer to first element of l
                          !                This subroutine outputs thisT

    integer, intent(in) :: &
         nCells, &        !< Input: number of cells
         nEdges           !< Input: number of edges

    integer, dimension(:), intent(in) ::  &
         maskEdge         !< Input: = 1 if IR fluxes need to be computed

    real(kind=RKIND), dimension(:,:,:), intent(in) :: &  ! nQuadPoints, 
         xTriangle, yTriangle     !< Input: coordinates of triangle quad

    real(kind=RKIND), dimension(:,:), intent(in) :: &  ! nTriPerEdgeRema
         triangleArea             !< Input: triangle area
                                  !   Note: Area is positive if flux acr

    integer, dimension(:,:), intent(in) :: &  ! 2, nEdges
         cellsOnEdge              !< Input: index for each cell neighbor

    integer, dimension(:,:), intent(in) :: &  ! nTriPerEdgeRemap, nEdges
         iCellTriangle            !< Input: index of cell where each dep

    integer, dimension(:), intent(in) ::  &
         indexToCellID,  & !< Input: global index for each cell on a blo
         indexToEdgeID     !< Input: global index for each edge on a blo

    type(block_type), intent(in) :: &
         block             !< Input: local block (diagnostic only)

    integer, intent(inout) :: &
         ierr              !< Input: error code

    ! local variables

    type(tracer_type), pointer :: &
         thisTracer,   &   ! pointer that loops through linked list of t
         parentTracer, &   ! parent of thisTracer
         dummyTracer       ! dummy tracer with value of 1 everywhere

    integer ::   &
         iEdge, iCell, iCat, iLayer, iTri, iqp

    integer :: &
         nTriPerEdgeRemap,          & ! number of triangles per edge
         nCategories,               & ! number of ice thickness categori
         nLayers                      ! number of layers

    real(kind=RKIND), dimension(:), allocatable ::   &
         tracerIntegral2D         ! integral over a triangle of mass, ma
                                  ! for each category

    real(kind=RKIND), dimension(:,:), allocatable ::   &
         tracerIntegral3D         ! integral over a triangle of mass, ma
                                  ! for each category and layer

    nTriPerEdgeRemap = size(triangleArea,1)

    ! loop through linked list of tracers

    thisTracer => tracersHead
    do while (associated(thisTracer))

       if (verboseFluxes) then
          call mpas_log_write(' ')
          call mpas_log_write('Tracer: '//trim(thisTracer % tracerName))
       endif

       ! check that nParents <= 3
       if (thisTracer % nParents > 3) then
          call mpas_log_write('Tracer has > 3 parents: '//trim(thisTrace
       endif

       ! initialize edge flux and allocate tracerIntegral array
       if (thisTracer % ndims == 2) then

          thisTracer % edgeFlux2D(:,:) = 0.0_RKIND
          nCategories = size(thisTracer % array2D, 1)
          allocate(tracerIntegral2D(nCategories))

       elseif (thisTracer % ndims == 3) then

          thisTracer % edgeFlux3D(:,:,:) = 0.0_RKIND
          nLayers = size(thisTracer % array3D, 1)
          nCategories = size(thisTracer % array3D, 2)
          allocate(tracerIntegral3D(nLayers,nCategories))

       endif

       ! set parent tracer
       if (thisTracer % nParents == 0) then   ! mass-like field (fractio

          ! This field has no parent, but set a parentTracer pointer to 
          ! This ensures correct values for triangleValue2D/3D below.

          allocate(dummyTracer)
          if (thisTracer % ndims == 2) then

             allocate(dummyTracer % triangleValue2D(nCategories,nQuadPoi
             dummyTracer % triangleValue2D(:,:,:,:) = 1.0_RKIND
             dummyTracer % ndims = 2

          elseif (thisTracer % ndims == 3) then

             allocate(dummyTracer % triangleValue3D(nLayers,nCategories,
             dummyTracer % triangleValue3D(:,:,:,:,:) = 1.0_RKIND
             dummyTracer % ndims = 3

          endif
          parentTracer => dummyTracer

       else  ! nParents = 1, 2 or 3

          parentTracer => thisTracer % parent

       endif

       if (verboseFluxes) then
          if (thisTracer % nParents > 0) then
             call mpas_log_write('Parent: '//trim(parentTracer % tracerN
          endif
       endif

       ! Integrate the fluxes of this tracer (for each category and laye
       ! The integral formulas are described above in get_triangle_quadr

       if (thisTracer % ndims == 2) then

          do iEdge = 1, nEdges
             if (maskEdge(iEdge) == 1) then

                do iTri = 1, nTriPerEdgeRemap

                   if (triangleArea(iTri,iEdge) /= 0.0_RKIND) then

                      ! In the following arrays:
                      ! 1st index of triangleValue2D = category; 2nd ind
                      ! 1st index of center/xGrad/yGrad = category
                      ! 1st index of xTriangle/yTriangle = QP
                      ! 1st index of tracerIntegral2D = category
                      ! 1st index of edgeFlux2D = category

                      ! identify the cell where the triangle is located
                      iCell = iCellTriangle(iTri,iEdge)

                      ! evaluate the tracer at each quadrature point
                      do iqp = 1, nQuadPoints
                         thisTracer % triangleValue2D(:,iqp,iTri,iEdge) 
                              thisTracer % center2D(:,iCell)            
                            + thisTracer % xGrad2D(:,iCell) * xTriangle(
                            + thisTracer % yGrad2D(:,iCell) * yTriangle(
                      enddo

                      ! evaluate the product mass*tracer at each quadrat
                      ! In nParents = 0, this is mass
                      ! If nParents = 1, this is mass*tracer1
                      ! If nParents = 2, this is mass*tracer1*tracer2
                      ! If nParents = 3, this is mass*tracer1*tracer2*tr
                      ! Note: Parent tracer must have ndims = 2
                      thisTracer % triangleValue2D(:,:,iTri,iEdge) = par
                                                                     * t

                      ! integrate over the triangle by summing over quad
                      tracerIntegral2D(:) = 0.0_RKIND
                      do iqp = 1, nQuadPoints
                         tracerIntegral2D(:) = tracerIntegral2D(:) &
                                             + weightQuadPoint(iqp) * th
                      enddo

                      ! increment the area-weighted flux across the edge
                      thisTracer % edgeFlux2D(:,iEdge) = thisTracer % ed
                                                       + triangleArea(iT

                   endif ! triangleArea /= 0

                enddo    ! nTriPerEdgeRemap

             endif       ! maskEdge = 1
          enddo          ! nEdges

          ! Check for negative reconstructed ice area
          if (trim(thisTracer % tracerName) == 'iceAreaCategory') then
             do iEdge = 1, nEdges
                do iTri = 1, nTriPerEdgeRemap
                   if (triangleArea(iTri,iEdge) /= 0.0_RKIND) then
                      iCell = iCellTriangle(iTri,iEdge)
                      do iqp = 1, nQuadPoints
                         do iCat = 1, nCategories
                            if (thisTracer % triangleValue2D(iCat,iqp,iT
                               call mpas_log_write('Negative reconstruct
                               call mpas_log_write('nCells = $i', MPAS_L
                               call mpas_log_write('iCat, iCell, global 
                                    intArgs=(/iCat, iCell, indexToCellID
                               call mpas_log_write('iEdge, global iEdge,
                                    intArgs=(/iEdge, indexToEdgeID(iEdge
                               call mpas_log_write('triangle area: $r', 
                               call mpas_log_write('tracer val: $r', MPA
                               call mpas_log_write('center val: $r', MPA
                               call mpas_log_write('x gradient: $r', MPA
                               call mpas_log_write('y gradient: $r', MPA
                               call mpas_log_write('IR negative reconstr
                               ierr = SEAICE_ERROR_IR_NEG_AREA
                               return
                            endif  ! negative area
                         enddo   ! iCat
                      enddo   ! iqp
                   endif   ! triangleArea > 0
                enddo   ! iTri
             enddo   ! iEdge
          endif   ! iceAreaCategory

          deallocate(tracerIntegral2D)

       elseif (thisTracer % ndims == 3) then

          do iEdge = 1, nEdges
             if (maskEdge(iEdge) == 1) then

                do iTri = 1, nTriPerEdgeRemap

                   if (triangleArea(iTri,iEdge) /= 0.0_RKIND) then

                      ! In the following arrays:
                      ! 1st index of triangleValue3D = layer; 2nd index 
                      ! 1st index of center/xGrad/yGrad = layer; 2nd ind
                      ! 1st index of xTriangle/yTriangle = QP
                      ! 1st index of tracerIntegral = layer; 2nd index =
                      ! 1st index of edgeFlux = layer; 2nd index = categ

                      ! identify the cell where the triangle is located
                      iCell = iCellTriangle(iTri,iEdge)

                      ! evaluate the tracer at each quadrature point
                      do iqp = 1, nQuadPoints
                         thisTracer % triangleValue3D(:,:,iqp,iTri,iEdge
                              thisTracer % center3D(:,:,iCell)   &
                            + thisTracer % xGrad3D(:,:,iCell) * xTriangl
                            + thisTracer % yGrad3D(:,:,iCell) * yTriangl
                      enddo

                      ! evaluate the product mass*tracer at each quadrat
                      ! In nParents = 0, this is mass
                      ! If nParents = 1, this is mass*tracer1
                      ! If nParents = 2, this is mass*tracer1*tracer2
                      ! If nParents = 3, this is mass*tracer1*tracer2*tr
                      ! Note: Parent tracer can have ndims = 2 or 3
                      if (parentTracer % ndims == 2) then
                         do iLayer = 1, nLayers
                            thisTracer % triangleValue3D(iLayer,:,:,iTri
                                 parentTracer % triangleValue2D(:,:,iTri
                                 thisTracer % triangleValue3D(iLayer,:,:
                         enddo
                      else  ! parents has ndims = 3
                         thisTracer % triangleValue3D(:,:,:,iTri,iEdge) 
                                                                        
                      endif

                      ! integrate over the triangle by summing over quad
                      tracerIntegral3D(:,:) = 0.0_RKIND
                      do iqp = 1, nQuadPoints
                         tracerIntegral3D(:,:) = tracerIntegral3D(:,:) &
                                               + weightQuadPoint(iqp) * 
                      enddo

                      ! increment the area-weighted flux across the edge
                      thisTracer % edgeFlux3D(:,:,iEdge) = thisTracer % 
                                                         + triangleArea(

                   endif ! triangleArea /= 0

                enddo    ! nTriPerEdgeRemap

             endif       ! maskEdge = 1
          enddo          ! nEdges

          ! Check for negative reconstructed ice area
          if (trim(thisTracer % tracerName) == 'iceAreaCategory') then
             do iEdge = 1, nEdges
                do iTri = 1, nTriPerEdgeRemap
                   if (triangleArea(iTri,iEdge) /= 0.0_RKIND) then
                      iCell = iCellTriangle(iTri,iEdge)
                      do iqp = 1, nQuadPoints
                         do iCat = 1, nCategories
                            do iLayer = 1, nLayers
                               if (thisTracer % triangleValue3D(iLayer,i
                                  call mpas_log_write('Negative reconstr
                                  call mpas_log_write('nCells = $i', mes
                                  call mpas_log_write('iLayer, iCat, iCe
                                       messageType=MPAS_LOG_ERR, &
                                       intArgs=(/iLayer, iCat, iCell, in
                                  call mpas_log_write('iEdge, global iEd
                                       messageType=MPAS_LOG_ERR, &
                                       intArgs=(/iEdge, indexToEdgeID(iE
                                  call mpas_log_write('triangle area: $r
                                       realArgs=(/triangleArea(iTri,iEdg
                                  call mpas_log_write('tracer val: $r', 
                                       realArgs=(/thisTracer % triangleV
                                  call mpas_log_write('center val: $r', 
                                       realArgs=(/thisTracer % center3D(
                                  call mpas_log_write('x gradient: $r', 
                                       realArgs=(/thisTracer % xGrad3D(i
                                  call mpas_log_write('y gradient: $r', 
                                       realArgs=(/thisTracer % yGrad3D(i
                                  call mpas_log_write('MPAS-seaice: IR n
                                       messageType=MPAS_LOG_ERR)
                                  ierr = SEAICE_ERROR_IR_NEG_AREA
                                  return
                               endif  ! negative area
                            enddo   ! iLayer
                         enddo   ! iCat
                      enddo   ! iqp
                   endif   ! triangleArea > 0
                enddo   ! iTri
             enddo   ! iEdge
          endif   ! iceAreaCategory

          deallocate(tracerIntegral3D)

       endif   ! ndims

       ! clean up

       if (associated(dummyTracer)) then
          if (dummyTracer % ndims == 2) then
             if (associated(dummyTracer % triangleValue2D)) deallocate(d
          elseif (dummyTracer % ndims == 3) then
             if (associated(dummyTracer % triangleValue3D)) deallocate(d
          endif
          deallocate(dummyTracer)
       endif

       thisTracer => thisTracer % next

    enddo   ! associated(thisTracer)

  end subroutine integrate_fluxes_over_triangles

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine compute_mass_tracer_products
!
!> \brief  compute mass*tracer products in each cell
!> \author William Lipscomb
!> \date   May 2015
!> \details
!>  This routine computes values of mass, mass*tracer, mass*tracer*trace
!>  in each grid cell.
!
!-----------------------------------------------------------------------

  subroutine compute_mass_tracer_products(&
       nCells,        &
       tracersHead)

    integer, intent(in) :: &
         nCells            !< Input: number of cells to be updated

    type(tracer_type), pointer :: &
         tracersHead       !< Input/output: pointer to first element of 
                           ! old values on input; new values on output

    ! local variables

    type(tracer_type), pointer :: &
         thisTracer,   &   ! pointer that loops through linked list of t
         parentTracer, &   ! pointer to parent of a given tracer
         dummyTracer       ! dummy tracer with value of 1 everywhere

    integer :: &
         nCategories, &    ! number of categories
         nLayers           ! number of layers

    integer :: iCell, iCat, iLayer

    ! loop through linked list of tracers

    thisTracer => tracersHead
    do while (associated(thisTracer))

       ! get array sizes

       if (thisTracer % ndims == 2) then

          nCategories = size(thisTracer % array2D, 1)

       elseif (thisTracer % ndims == 3) then

          nLayers = size(thisTracer % array3D, 1)
          nCategories = size(thisTracer % array3D, 2)

       endif

       ! set parent tracer
       if (thisTracer % nParents == 0) then   ! mass-like field (fractio

          ! Set a parentTracer pointer to have a mass-tracer product of 
          ! This ensures correct values for massTracerProduct below.
          allocate(dummyTracer)
          if (thisTracer % ndims == 2) then

             allocate(dummyTracer % massTracerProduct2D(nCategories,nCel
             dummyTracer % massTracerProduct2D(:,:) = 1.0_RKIND
             dummyTracer % ndims = 2

          elseif (thisTracer % ndims == 3) then

             allocate(dummyTracer % massTracerProduct3D(nLayers,nCategor
             dummyTracer % massTracerProduct3D(:,:,:) = 1.0_RKIND
             dummyTracer % ndims = 3

          endif  ! ndims

          parentTracer => dummyTracer

       else  ! nParents = 1, 2 or 3

          parentTracer => thisTracer % parent

       endif ! nParents

       ! evaluate the product mass*tracer
       ! If nParents = 0, this is mass
       ! If nParents = 1, this is mass*tracer1
       ! If nParents = 2, this is mass*tracer1*tracer2
       ! If nParents = 3, this is mass*tracer1*tracer2*tracer3

       if (thisTracer % ndims == 2) then

          do iCell = 1, nCells
             do iCat = 1, nCategories
                thisTracer % massTracerProduct2D(iCat,iCell) = parentTra
                                                             * thisTrace
             enddo
          enddo

       elseif (thisTracer % ndims == 3) then   ! Note: Parent tracer can

          if (parentTracer % ndims == 2) then

             do iCell = 1, nCells
                do iCat = 1, nCategories
                   do iLayer = 1, nLayers
                      thisTracer % massTracerProduct3D(iLayer,iCat,iCell
                                                                        
                   enddo
                enddo
             enddo

          elseif (parentTracer % ndims == 3) then

             do iCell = 1, nCells
                do iCat = 1, nCategories
                   do iLayer = 1, nLayers
                      thisTracer % massTracerProduct3D(iLayer,iCat,iCell
                                                                        
                   enddo
                enddo
             enddo

          endif

       endif  ! ndims

       ! clean up
       if (associated(dummyTracer)) then
          if (dummyTracer % ndims == 2) then
             if (associated(dummyTracer % massTracerProduct2D)) dealloca
          elseif (dummyTracer % ndims == 3) then
             if (associated(dummyTracer % massTracerProduct3D)) dealloca
          endif
          deallocate(dummyTracer)
       endif

       thisTracer => thisTracer % next

    enddo  ! while(associated)

  end subroutine compute_mass_tracer_products

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine update_mass_and_tracers
!
!> \brief  new values of mass and tracers in each cell
!> \author William Lipscomb
!> \date   March 2015
!> \details
!>  This routine updates mass and tracer values in each grid cell by
!>  summing over the fluxes across each cell edge.
!>  NOTE: This routine should be called after compute_mass_tracer_produc
!
!-----------------------------------------------------------------------

  subroutine update_mass_and_tracers(&
       nCellsSolve,      &
       nEdgesOnCell,     &
       edgesOnCell,      &
       cellsOnEdge,      &
       areaCell,         &
       tracersHead,      &
       indexToCellID,    &
       indexToEdgeID,    &
       block,            &
       ierr)

    integer, intent(in) :: &
         nCellsSolve       !< Input: number of locally owned cells to be

    integer, dimension(:), intent(in) :: &
         nEdgesOnCell      !< Input: number of edges per cell

    integer, dimension(:,:), intent(in) ::  &
         edgesOnCell,  &   !< Input: edge index for each edge of a given
         cellsOnEdge       !< Input: cell index for each of two cells sh

    real(kind=RKIND), dimension(:), intent(in) :: &
         areaCell          !< Input: cell area

    type(tracer_type), pointer :: &
         tracersHead       !< Input/output: pointer to first element of 
                           ! old tracer values on input; new values on o

    integer, dimension(:), intent(in) ::  &
         indexToCellID,  & !< Input: global index for each edge on a blo
         indexToEdgeID     !< Input: global index for each edge on a blo

    type(block_type), intent(in) :: &
         block             !< Input: local block (diagnostic only)

    integer, intent(inout) :: &
         ierr              !< Input/Output: error code

    ! local variables

    type(tracer_type), pointer :: &
         thisTracer,   &   ! pointer that loops through linked list of t
         parentTracer, &   ! pointer to parent of a given tracer
         dummyTracer       ! dummy tracer with value of 1 everywhere

    integer :: iCell, iEdge, iEdgeOnCell, iLayer, iCat

    integer :: &
         edgeSignOnCell    ! = 1 or -1, depending on which side of the e

    integer :: &
         nCategories, &    ! number of categories
         nLayers           ! number of layers

    real(kind=RKIND), dimension(:), allocatable :: &
         fluxFromCell2D      ! net flux*dt out of a grid cell ('2D' suff

    real(kind=RKIND), dimension(:,:), allocatable :: &
         fluxFromCell3D      ! net flux*dt out of a grid cell ('3D' suff

    character(len=strKIND) :: &
         errorMessage ! error message for abort

    ! initial loop through linked list of tracers

    thisTracer => tracersHead
    do while (associated(thisTracer))

       ! get dimension sizes

       if (thisTracer % ndims == 2) then

          nCategories = size(thisTracer % array2D, 1)

       elseif (thisTracer % ndims == 3) then

          nLayers = size(thisTracer % array3D, 1)
          nCategories = size(thisTracer % array3D, 2)

       endif

       ! set parent tracer
       if (thisTracer % nParents == 0) then   ! mass-like field (fractio

          ! Set a parentTracer pointer to have a mass-tracer product of 
          ! This ensures correct values for massTracerProduct below.
          allocate(dummyTracer)
          if (thisTracer % ndims == 2) then

             allocate(dummyTracer % massTracerProduct2D(nCategories,nCel
             dummyTracer % massTracerProduct2D(:,:) = 1.0_RKIND
             dummyTracer % ndims = 2

          elseif (thisTracer % ndims == 3) then

             allocate(dummyTracer % massTracerProduct3D(nLayers,nCategor
             dummyTracer % massTracerProduct3D(:,:,:) = 1.0_RKIND
             dummyTracer % ndims = 3

          endif  ! ndims

          parentTracer => dummyTracer

       else  ! nParents = 1, 2 or 3

          parentTracer => thisTracer % parent

       endif ! nParents

       thisTracer => thisTracer % next

    enddo  ! while(associated)

    ! update loop through linked list of tracers
    ! Note: Must begin with up-to-date values of massTracerProduct from 

    thisTracer => tracersHead
    do while (associated(thisTracer))

       ! set parent tracer
       if (thisTracer % nParents == 0) then   ! mass-like field (fractio

          parentTracer => dummyTracer

       else  ! nParents = 1, 2 or 3

          parentTracer => thisTracer % parent

       endif ! nParents

       if (thisTracer % ndims == 2) then

          ! get size of 1st dimension
          nCategories = size(thisTracer % array2D, 1)

          allocate (fluxFromCell2D(nCategories))

          do iCell = 1, nCellsSolve

             fluxFromCell2D = 0.0_RKIND

             if (ctestOnProc .and. block % localBlockID == ctestBlockID)
                if (verboseFluxes .and. iCell == ctest .and. trim(thisTr
                   call mpas_log_write(' ')
                   call mpas_log_write('Update: iCell, tracer = $i '//tr
                   call mpas_log_write('Edge, flux from cell:')
                endif
             endif

             do iEdgeOnCell = 1, nEdgesOnCell(iCell)

                ! find the index for this edge
                iEdge = edgesOnCell(iEdgeOnCell,iCell)

                ! choose the correct sign
                ! If this is cell 1, then a positive flux across an edge
                !  else a positive flux adds mass
                if (iCell == cellsOnEdge(1,iEdge)) then
                   edgeSignOnCell = 1
                else
                   edgeSignOnCell = -1
                end if

                ! acccumulate the edge flux

                fluxFromCell2D(:) = fluxFromCell2D(:) + thisTracer % edg

                if (verboseFluxes .and. ctestOnProc .and. block % localB
                   if (iCell == ctest .and. trim(thisTracer % tracerName
                      call mpas_log_write("$i $r", intArgs=(/indexToEdge
                   endif
                endif

             enddo   ! nEdgesOnCell

             ! update the tracer
             ! Note: This expression uses the old value of massTracerPro
             ! but the new value for the parent tracer
             do iCat = 1, nCategories
                if (parentTracer % massTracerProduct2D(iCat,iCell) > 0.0
                   thisTracer % array2D(iCat,iCell) = &
                        (thisTracer % massTracerProduct2D(iCat,iCell) - 
                        parentTracer % massTracerProduct2D(iCat,iCell)
                else
                   thisTracer % array2D(iCat,iCell) = 0.0_RKIND
                endif
             enddo

             if (verboseFluxes .and. ctestOnProc .and. block % localBloc
                if (iCell == ctest .and. trim(thisTracer % tracerName) =
                   call mpas_log_write('cell area: $r', realArgs=(/areaC
                   call mpas_log_write('iceAreaCategory, massTracerProdu
                   call mpas_log_write('flux/area: $r', realArgs=(/fluxF
                   call mpas_log_write('difference: $r', &
                        realArgs=(/(thisTracer % massTracerProduct2D(iCa
                   call mpas_log_write('parent massTracerProduct: $r', r
                   call mpas_log_write('new value: $r', realArgs=(/thisT
                endif
             endif

             ! update the mass-tracer product, as needed for child trace
             !TODO - Do this only if hasChild = T?

             thisTracer % massTracerProduct2D(:,iCell) = parentTracer % 
                                                         * thisTracer % 

          enddo  ! nCells

          deallocate (fluxFromCell2D)

       elseif (thisTracer % ndims == 3) then

          ! get size of 1st and 2nd dimensions
          nLayers = size(thisTracer % array3D, 1)
          nCategories = size(thisTracer % array3D, 2)

          allocate (fluxFromCell3D(nLayers,nCategories))

          do iCell = 1, nCellsSolve

             fluxFromCell3D = 0.0_RKIND

             if (ctestOnProc .and. block % localBlockID == ctestBlockID)
                if (verboseFluxes .and. iCell == ctest .and. trim(thisTr
                   call mpas_log_write(' ')
                   call mpas_log_write('Update: iCell, tracer = $i '//tr
                   call mpas_log_write('Edge, flux from cell:')
                endif
             endif

             do iEdgeOnCell = 1, nEdgesOnCell(iCell)

                ! find the index for this edge
                iEdge = edgesOnCell(iEdgeOnCell, iCell)

                ! choose the correct sign
                ! If this is cell 1, then a positive flux across an edge
                !  else a positive flux adds mass
                if (iCell == cellsOnEdge(1,iEdge)) then
                   edgeSignOnCell = 1
                else
                   edgeSignOnCell = -1
                end if

                ! acccumulate the edge flux

                fluxFromCell3D(:,:) = fluxFromCell3D(:,:) + thisTracer %

                if (verboseFluxes .and. ctestOnProc .and. block % localB
                   if (iCell == ctest .and. trim(thisTracer % tracerName
                      call mpas_log_write("$i $r", intArgs=(/indexToEdge
                           realArgs=(/thisTracer % edgeFlux3D(iLayerTest
                   endif
                endif

             enddo  ! iEdgeOnCell

             ! update the tracer
             ! Note: This expression uses the old value of massTracerPro
             ! but the new value for the parent tracer

             if (parentTracer % ndims == 2) then

                do iCat = 1, nCategories
                   do iLayer = 1, nLayers
                      if (parentTracer % massTracerProduct2D(iCat,iCell)
                         thisTracer % array3D(iLayer,iCat,iCell) = (this
                                                                       -
                                                                  / pare
                      else
                         thisTracer % array3D(iLayer,iCat,iCell) = 0.0_R
                      endif
                   enddo
                enddo

                if (verboseFluxes .and. ctestOnProc .and. block % localB
                   if (iCell == ctest .and. trim(thisTracer % tracerName
                      call mpas_log_write('cell area: $r', realArgs=(/ar
                      call mpas_log_write('massTracerProduct: $r', realA
                      call mpas_log_write('parent massTracerProduct: $r'
                      call mpas_log_write('new value: $r', realArgs=(/th
                   endif
                endif

                ! update the mass-tracer product, as needed for child tr
                !TODO - Do this only if hasChild = T?

                do iCat = 1, nCategories

                   thisTracer % massTracerProduct3D(:,iCat,iCell) = pare
                                                                    * th

                enddo

             elseif (parentTracer % ndims == 3) then

                do iCat = 1, nCategories
                   do iLayer = 1, nLayers
                      if (parentTracer % massTracerProduct3D(iLayer,iCat
                         thisTracer % array3D(iLayer,iCat,iCell) = (this
                                                                       -
                                                                  / pare
                      else
                         thisTracer % array3D(iLayer,iCat,iCell) = 0.0_R
                      endif
                   enddo
                enddo

                if (verboseFluxes .and. ctestOnProc .and. block % localB
                   if (iCell == ctest .and. trim(thisTracer % tracerName
                      call mpas_log_write('cell area: $r', realArgs=(/ar
                      call mpas_log_write('massTracerProduct: $r', realA
                      call mpas_log_write('parent massTracerProduct: $r'
                           realArgs=(/parentTracer % massTracerProduct3D
                      call mpas_log_write('new value: $r', realArgs=(/th
                   endif
                endif

                ! update the mass-tracer product, as needed for child tr
                !TODO - Do this only if hasChild = T?

                thisTracer % massTracerProduct3D(:,:,iCell) = parentTrac
                                                              * thisTrac

             endif   ! parentTracer % ndims

          enddo  ! nCells

          deallocate (fluxFromCell3D)

       endif

       ! Check for negative values

       if (thisTracer % nParents == 0) then   ! mass-like field

          if (thisTracer % ndims == 2) then

             do iCell = 1, nCellsSolve
                do iCat = 1, nCategories
                   if (thisTracer % array2D(iCat,iCell) < 0.0_RKIND) the
                      call mpas_log_write('IR: Negative mass in IR: iCat
                           messageType=MPAS_LOG_ERR, &
                           intArgs=(/iCat, iCell, indexToCellID(iCell)/)
                           realArgs=(/thisTracer % array2D(iCat,iCell)/)
                      ierr = SEAICE_ERROR_IR_NEG_MASS
                      return
                   endif
                enddo
             enddo

          elseif (thisTracer % ndims == 3) then

             do iCell = 1, nCellsSolve
                do iCat = 1, nCategories
                   do iLayer = 1, nLayers
                      if (thisTracer % array3D(iLayer,iCat,iCell) < 0.0_
                         call mpas_log_write('IR: Negative mass in IR: i
                              messageType=MPAS_LOG_ERR, &
                              intArgs=(/iLayer, iCat, iCell, indexToCell
                              realArgs=(/thisTracer % array3D(iLayer,iCa
                         ierr = SEAICE_ERROR_IR_NEG_MASS
                         return
                      endif
                   enddo
                enddo
             enddo

          endif   ! ndims

       endif      ! nParents

       ! clean up
       if (associated(dummyTracer)) then
          if (dummyTracer % ndims == 2) then
             if (associated(dummyTracer % massTracerProduct2D)) dealloca
          elseif (dummyTracer % ndims == 3) then
             if (associated(dummyTracer % massTracerProduct3D)) dealloca
          endif
          deallocate(dummyTracer)
       endif

       thisTracer => thisTracer % next

    enddo   ! while(associated)

  end subroutine update_mass_and_tracers

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine recover_tracer_means
!
!> \brief MPAS-Seaice check whether reconstructed tracer fields recover 
!> \author William Lipscomb
!> \date   September 2015
!> \details
!>  This routine integrates mass and mass*tracer for each cell to verify
!>  that the integrals recover the mean values.
!>  It is just a check; it is not required for production runs.
!>  Note: It is coded with embedded tracer loops, such that is has a sma
!>        but runs very slowly.
!
!-----------------------------------------------------------------------

  subroutine recover_tracer_means(&
       nCells,                        &
       maxEdges,                      &
       nEdgesOnCell,                  &
       xVertexOnCell, yVertexOnCell,  &
       edgesOnCell,                   &
       dcEdge,                        &
       dvEdge, &
       tracersHead)

    integer, intent(in) ::  &
         nCells,        &  !< Input: number of cells
         maxEdges          !< Input: maximum number of edges per cell

    integer, dimension(:), intent(in) :: &
         nEdgesOnCell      !< Input: number of edges for each cell

    real(kind=RKIND), dimension(:,:), intent(in) ::  &
         xVertexOnCell,  & !< Input: x (east) coordinate of vertex relat
         yVertexOnCell     !< Input: y (north) coordinate of vertex rela

    integer, dimension(:,:), intent(in) ::  &
         edgesOnCell       !< Input: edge index for each edge of a given

    real(kind=RKIND), dimension(:), intent(in) :: &
         dcEdge,        &  !< Input: distance between the 2 cell centers
         dvEdge            !< Input: distance between the 2 vertices of 

    type(tracer_type), pointer :: &
         tracersHead       !< Input/output: pointer to first element of 
                           ! The pointer stays attached to the first tra
    ! local variables

    type(tracer_type), pointer :: &
         thisTracer,        &   ! pointer that loops through linked list
         parentTracer,      &   ! parent of thisTracer
         dummyTracer            ! dummy tracer with barycenter at cell c

    real(kind=RKIND), dimension(maxEdges) :: &
         fracEdgeArea      ! fractional area of the triangle joining the
                           ! (relative to the total cell area)
    real(kind=RKIND) :: &
         sumArea           ! sum of edge areas for a cell

    real(kind=RKIND) :: &
         x1Vertex, y1Vertex, x2Vertex, y2Vertex, x3Vertex, y3Vertex  ! c

    real(kind=RKIND) :: difference  ! difference between two values

    real(kind=RKIND), dimension(nQuadPoints) ::  &
         xQP, yQP,      &  ! x and y coordinates of quadrature points in
         wQP               ! weight assigned to each quadrature point

    integer :: iCell, iEdge, iCat, iLayer, iEdgeOnCell, iVertexOnCell, i

    ! loop over tracers, allocating some local arrays

    thisTracer => tracersHead

    do while (associated(thisTracer))

       if (thisTracer % ndims == 2) then

          nCategories = size(thisTracer % array2D, 1)
          allocate(thisTracer % massTracerProductCell2D(nCategories))
          allocate(thisTracer % massTracerProductTriangle2D(nCategories)
          allocate(thisTracer % valueQP2D(nCategories,6))

       elseif (thisTracer % ndims == 3) then

          nLayers = size(thisTracer % array3D, 1)
          nCategories = size(thisTracer % array3D, 2)
          allocate(thisTracer % massTracerProductCell3D(nLayers,nCategor
          allocate(thisTracer % massTracerProductTriangle3D(nLayers,nCat
          allocate(thisTracer % valueQP3D(nLayers,nCategories,6))

       endif   ! ndims

       if (thisTracer % nParents == 0) then   ! mass-like field; set up 

          allocate(dummyTracer)
          dummyTracer % ndims = 2
          allocate(dummyTracer % valueQP2D(nCategories,6))   ! hardwire 
          dummyTracer % valueQP2D(:,:) = 1.0_RKIND
          thisTracer % parent => dummyTracer

       else   ! nParents = 1, 2 or 3

          ! do nothing

       endif  ! nParents

       thisTracer => thisTracer % next

    enddo   ! associated(thisTracer)

    ! Note: The following loop over cells contains embedded loops over t
    !       However, since this subroutine is just for bug-checking and 
    !        I am trading speed for simplicity (and reduced memory footp
    !       It could be sped up by defining some additional tracer field

    ! loop over cells
    do iCell = 1, nCells

       if (verboseConstruct .and. ctestOnProc) then
          if (iCell == ctest) then
             call mpas_log_write('Reconstructed mass*tracer products for
          endif
       endif

       ! loop over tracers, initializing the mass*tracer products for th

       thisTracer => tracersHead

       do while(associated(thisTracer))

          if (thisTracer % ndims == 2) then
             thisTracer % massTracerProductCell2D(:) = 0.0_RKIND
          elseif (thisTracer % ndims == 3) then
             thisTracer % massTracerProductCell3D(:,:) = 0.0_RKIND
          endif

          thisTracer => thisTracer % next

       enddo  ! associate(thisTracer)

       ! loop over edges of the cell
       ! For each edge, compute the area of the triangle joining the cel
       ! Accumulate the sum

       fracEdgeArea(:) = 0.0_RKIND
       sumArea = 0.0_RKIND

       do iEdgeOnCell = 1, nEdgesOnCell(iCell)

          iEdge = edgesOnCell(iEdgeOnCell, iCell)
          fracEdgeArea(iEdgeOnCell) = 0.25_RKIND * dcEdge(iEdge) * dvEdg
          sumArea = sumArea + fracEdgeArea(iEdgeOnCell)

       enddo

       ! loop over edges again
       ! Each edge is associated with a triangle joining the cell center
       !  do various calculations on each triangle

       do iEdgeOnCell = 1, nEdgesOnCell(iCell)

          ! convert the area of this triangle to a fraction of the total
          fracEdgeArea(iEdgeOnCell) = fracEdgeArea(iEdgeOnCell) / sumAre

          if (verboseConstruct .and. ctestOnProc) then
             if (iCell == ctest) then
                call mpas_log_write(' ')
                call mpas_log_write('Edge triangle, fracEdgeArea: $i $r'
                     intArgs=(/iEdgeOnCell/), realArgs=(/fracEdgeArea(iE
             endif
          endif

          ! find the coordinates of the triangle vertices associated wit
          ! Note: Vertex indices lead edge indices, so edge n has vertic
          x1Vertex = 0.0_RKIND   ! cell center
          y1Vertex = 0.0_RKIND

          iVertexOnCell = iEdgeOnCell   ! one vertex of this edge
          x2Vertex = xVertexOnCell(iVertexOnCell, iCell)
          y2Vertex = yVertexOnCell(iVertexOnCell, iCell)

          iVertexOnCell = iEdgeOnCell+1  ! the other vertex of this edge
          if (iVertexOnCell > nEdgesOnCell(iCell)) iVertexOnCell = 1
          x3Vertex = xVertexOnCell(iVertexOnCell, iCell)
          y3Vertex = yVertexOnCell(iVertexOnCell, iCell)

          if (verboseConstruct .and. ctestOnProc) then
             if (iCell == ctest) then
                call mpas_log_write('Vertices: $r $r $r $r $r $r', &
                     realArgs=(/x1Vertex, y1Vertex, x2Vertex, y2Vertex, 
             endif
          endif

          ! find the coordinates of 6 quadrature points
          ! Note: 6 points are sufficient for exact integration of polyn

          xQP(1) = q1TriangleQP * x1Vertex + q1TriangleQP * x2Vertex + q
          yQP(1) = q1TriangleQP * y1Vertex + q1TriangleQP * y2Vertex + q

          xQP(2) = q1TriangleQP * x1Vertex + q2TriangleQP * x2Vertex + q
          yQP(2) = q1TriangleQP * y1Vertex + q2TriangleQP * y2Vertex + q

          xQP(3) = q2TriangleQP * x1Vertex + q1TriangleQP * x2Vertex + q
          yQP(3) = q2TriangleQP * y1Vertex + q1TriangleQP * y2Vertex + q

          xQP(4) = q3TriangleQP * x1Vertex + q4TriangleQP * x2Vertex + q
          yQP(4) = q3TriangleQP * y1Vertex + q4TriangleQP * y2Vertex + q

          xQP(5) = q4TriangleQP * x1Vertex + q3TriangleQP * x2Vertex + q
          yQP(5) = q4TriangleQP * y1Vertex + q3TriangleQP * y2Vertex + q

          xQP(6) = q4TriangleQP * x1Vertex + q4TriangleQP * x2Vertex + q
          yQP(6) = q4TriangleQP * y1Vertex + q4TriangleQP * y2Vertex + q

          ! set weight of each quadrature point
          wQP(1:3) = w1TriangleQP
          wQP(4:6) = w2TriangleQP

          ! loop over tracers

          thisTracer => tracersHead

          do while (associated(thisTracer))

             if (verboseConstruct .and. ctestOnProc) then
                if (iCell == ctest) then

                endif
             endif

             parentTracer => thisTracer % parent

             ! Integrate mass*tracer over this triangle by computing a s

             if (thisTracer % ndims == 2) then

                ! initialize
                thisTracer % massTracerProductTriangle2D(:) = 0.0_RKIND

                ! sum over quadrature points
                ! For each QP, evaluate this tracer at the quadrature po
                ! For nParents = 0, this is the value of the mass-like f
                ! For nParents = 1, it is mass*tracer1
                ! For nParents = 2, it is mass*tracer1*tracer2
                ! For nParents = 3, it is mass*tracer1*tracer2*tracer3

                do iqp = 1, 6

                   thisTracer % valueQP2D(:,iqp) = thisTracer % center2D
                                                 + thisTracer % xGrad2D(
                                                 + thisTracer % yGrad2D(

                   ! reset the current tracer value to the product of th
                   ! Note: The parent of a 2D tracer always has ndims = 
                   thisTracer % valueQP2D(:,iqp) = thisTracer % valueQP2

                   ! increment the sum over QPs
                   thisTracer % massTracerProductTriangle2D(:) = thisTra
                                                               + wQP(iqp

                enddo  ! iqp

                if (verboseConstruct .and. ctestOnProc) then
                   if (iCell == ctest) then
                      call mpas_log_write('   Tracer, triangle value: $r
                           realArgs=(/thisTracer % massTracerProductTria
                   endif
                endif

                ! add this triangle contribution to the cumulative sum f
                ! weighted by the fractional area of the triangle

                thisTracer % massTracerProductCell2D(:) = thisTracer % m
                                                        + fracEdgeArea(i

             elseif (thisTracer % ndims == 3) then

                ! initialize
                thisTracer % massTracerProductTriangle3D(:,:) = 0.0_RKIN

                ! sum over quadrature points
                ! For each QP, evaluate this tracer at the quadrature po
                ! For nParents = 0, this is the value of the mass-like f
                ! For nParents = 1, it is mass*tracer1
                ! For nParents = 2, it is mass*tracer1*tracer2
                ! For nParents = 3, it is mass*tracer1*tracer2*tracer3

                do iqp = 1, 6

                   thisTracer % valueQP3D(:,:,iqp) = thisTracer % center
                                                   + thisTracer % xGrad3
                                                   + thisTracer % yGrad3

                   ! Note: parent tracer can have ndims = 2 or 3

                   if (parentTracer % ndims == 2) then

                      do iLayer = 1, nLayers

                         ! reset the current tracer value to the product
                         thisTracer % valueQP3D(iLayer,:,iqp) = &
                              thisTracer % valueQP3D(iLayer,:,iqp) * par

                         ! increment the sum over QPs
                         thisTracer % massTracerProductTriangle3D(iLayer
                              thisTracer % massTracerProductTriangle3D(i
                            + wQP(iqp) * thisTracer % valueQP3D(iLayer,:

                      enddo   ! nLayers

                   elseif (parentTracer % ndims == 3) then

                      ! reset the current tracer value to the product of
                      thisTracer % valueQP3D(:,:,iqp) = thisTracer % val

                      ! increment the sum over QPs
                      thisTracer % massTracerProductTriangle3D(:,:) = th
                                                                    + wQ

                   endif  ! parentTracer % ndims

                enddo  ! iqp

                if (verboseConstruct .and. ctestOnProc) then
                   if (iCell == ctest) then
                      call mpas_log_write('   Tracer, triangle value: '/
                           realArgs=(/thisTracer % massTracerProductTria
                   endif
                endif

                ! add this triangle contribution to the cumulative sum f
                ! weighted by the fractional area of the triangle

                thisTracer % massTracerProductCell3D(:,:) = &
                     thisTracer % massTracerProductCell3D(:,:) &
                   + fracEdgeArea(iEdgeOnCell) * thisTracer % massTracer

             endif   ! thisTracer % ndims

             thisTracer => thisTracer % next

          enddo   ! associated(thisTracer)

       enddo  ! iEdgeOnCell

       ! We now have the integral of mass*tracer over the cell for each 
       ! Loop over tracers again, and compare to the known mass*tracer p

       thisTracer => tracersHead   ! start by pointing to the mass-like 

       do while (associated(thisTracer))

          if (thisTracer % ndims == 2) then

             do iCat = 1, nCategories

                !TODO - Figure out a criterion based on nParents?
                ! Relative errors are largest for tracers with 3 parents
                difference = thisTracer % massTracerProductCell2D(iCat) 
                if (abs(difference) > eps11 * abs(thisTracer % massTrace
                   call mpas_log_write(&
                        'Reconstructed tracer does not recover the mean,
                        //trim(thisTracer % tracerName), MPAS_LOG_WARN, 
                   call mpas_log_write(&
                        'Product of means:      $r', MPAS_LOG_WARN, real
                   call mpas_log_write(&
                        'Reconstructed product: $r', MPAS_LOG_WARN, real
                   call mpas_log_write(&
                        'Difference:            $r', MPAS_LOG_WARN, real
                endif

             enddo

             if (verboseConstruct .and. ctestOnProc) then
                if (iCell == ctest) then
                   call mpas_log_write('   Tracer, reconstructed and des
                        trim(thisTracer % tracerName)//"$r $r",  realArg
                        thisTracer % massTracerProductCell2D(iCatTest), 
                        thisTracer % massTracerProduct2D(iCatTest,iCell)
                endif
             endif

          elseif (thisTracer % ndims == 3) then

             do iCat = 1, nCategories
                do iLayer = 1, nLayers

                   difference = &
                        thisTracer % massTracerProductCell3D(iLayer,iCat
                   if (abs(difference) > eps11 * abs(thisTracer % massTr
                        abs(difference) > eps11) then
                      call mpas_log_write(&
                           'Reconstructed tracer does not recover the me
                           trim(thisTracer % tracerName), MPAS_LOG_WARN,
                      call mpas_log_write('Product of means:      $r', &
                           MPAS_LOG_WARN, realArgs=(/thisTracer % massTr
                      call mpas_log_write('Reconstructed product: $r', &
                           MPAS_LOG_WARN, realArgs=(/thisTracer % massTr
                      call mpas_log_write('Difference:            $r', &
                           MPAS_LOG_WARN, realArgs=(/difference/))
                   endif

                enddo   ! iLayer
             enddo   ! iCat

             if (verboseConstruct .and. ctestOnProc) then
                if (iCell == ctest) then
                   call mpas_log_write('   Tracer, reconstructed and des
                        trim(thisTracer % tracerName)//" $r $r", realArg
                        thisTracer % massTracerProductCell3D(iLayerTest,
                        thisTracer % massTracerProduct3D(iLayerTest,iCat
                endif
             endif

          endif  ! ndims

          thisTracer => thisTracer % next

       enddo   ! associated(thisTracer)

    enddo     ! iCell

    ! clean up

    thisTracer => tracersHead

    do while (associated(thisTracer))

       if (thisTracer % ndims == 2) then

          deallocate(thisTracer % massTracerProductTriangle2D)
          deallocate(thisTracer % massTracerProductCell2D)
          deallocate(thisTracer % valueQP2D)

       elseif (thisTracer % ndims == 3) then

          deallocate(thisTracer % massTracerProductTriangle3D)
          deallocate(thisTracer % massTracerProductCell3D)
          deallocate(thisTracer % valueQP3D)

       endif  ! ndims

       if (associated(dummyTracer)) then
          if (dummyTracer % ndims == 2) then
             if (associated(dummyTracer % valueQP2D)) deallocate(dummyTr
          elseif (dummyTracer % ndims == 3) then
             if (associated(dummyTracer % valueQP3D)) deallocate(dummyTr
          endif
          deallocate(dummyTracer)
       endif

       thisTracer => thisTracer % next

    enddo   ! associated(thisTracer)

  end subroutine recover_tracer_means

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine sum_tracers
!
!> \brief  sum mass*tracer products over all sums in block
!> \author William Lipscomb
!> \date   May 2015
!> \details
!>  This routine computes sums of mass, mass*tracer, mass*tracer*tracer,
!>  over all grid cells in the block.
!>  NOTE: This routine should be called after compute_mass_tracer_produc
!
!-----------------------------------------------------------------------

  subroutine sum_tracers(&
       tracersHead,   &
       nCellsSolve,   &
       areaCell,      &
       init)

    type(tracer_type), pointer :: &
         tracersHead  !< Input/output: pointer to first element of linke
                      ! The pointer stays attached to the first tracer, 

    integer, intent(in) ::  &
         nCellsSolve  !< Input: number of locally owned cells

    real(kind=RKIND), dimension(:), intent(in) ::   &
         areaCell     !< Input: grid cell area

    logical, intent(in) :: &
         init         !< Input: If true, then compute initial tracer sum
                      !         Else compute final tracer sums

    ! local variables
    type(tracer_type), pointer :: thisTracer

    integer :: nCategories, nLayers

    integer :: iCell

    integer :: iCat, iLayer

    real(kind=RKIND), dimension(:), allocatable ::  &
         tracerSum2D

    real(kind=RKIND), dimension(:,:), allocatable ::  &
         tracerSum3D

    thisTracer => tracersHead

    do while (associated(thisTracer))

       if (thisTracer % ndims == 2) then

          nCategories = size(thisTracer % array2D, 1)
          allocate(tracerSum2D(nCategories))

          tracerSum2D(:) = 0.0_RKIND
          do iCell = 1, nCellsSolve
             do iCat = 1, nCategories
                tracerSum2D(iCat) = tracerSum2D(iCat) + areaCell(iCell) 
             enddo
          enddo

          if (init) then
             thisTracer % globalSumInit2D(:) = tracerSum2D(:)
          else
             thisTracer % globalSumFinal2D(:) = tracerSum2D(:)
          endif

          deallocate(tracerSum2D)

          if (verboseRun) then
             if (trim(thisTracer % tracerName) == 'iceAreaCategory' .or.
                call mpas_log_write(' ')
                call mpas_log_write('Check conservation: '//trim(thisTra
                if (init) then
                   call mpas_log_write('Initial sum on block: $r', realA
                else
                   call mpas_log_write('Final sum on block: $r', realArg
                endif
             endif
          endif   ! verbose

       elseif (thisTracer % ndims == 3) then

          nLayers = size(thisTracer % array3D, 1)
          nCategories = size(thisTracer % array3D, 2)
          allocate(tracerSum3D(nLayers, nCategories))
          tracerSum3D(:,:) = 0.0_RKIND

          do iCell = 1, nCellsSolve
             do iCat = 1, nCategories
                do iLayer = 1, nLayers
                   tracerSum3D(iLayer,iCat) = &
                        tracerSum3D(iLayer,iCat) + areaCell(iCell) * thi
                enddo
             enddo
          enddo

          if (init) then
             thisTracer % globalSumInit3D(:,:) = tracerSum3D(:,:)
          else
             thisTracer % globalSumFinal3D(:,:) = tracerSum3D(:,:)
          endif

          deallocate(tracerSum3D)

          if (verboseRun) then
             if (trim(thisTracer % tracerName) == 'iceAreaCategory' .or.
                call mpas_log_write(' ')
                call mpas_log_write('Check conservation: '//trim(thisTra
                if (init) then
                   call mpas_log_write('Initial sum on block: $r', realA
                else
                   call mpas_log_write('Final sum on block: $r', realArg
                endif
             endif
          endif   ! verbose

       endif   ! ndims

       thisTracer => thisTracer % next

    enddo   ! associated(thisTracer)

  end subroutine sum_tracers

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine check_tracer_conservation
!
!> \brief  check for conservation of global mass*tracer
!> \author William Lipscomb
!> \date   May 2015
!> \details
!>  This routine checks that mass*tracer values are globally conserved.
!   NOTE: Includes global sums, so cannot be called inside a block loop.
!
!-----------------------------------------------------------------------

  subroutine check_tracer_conservation(dminfo, tracersHead, ierr)

    type (dm_info), intent(in) :: dminfo   !< Input: domain info

    type(tracer_type), pointer :: &
         tracersHead    !< Input/output: pointer to first element of lin
                        ! The pointer stays attached to the first tracer

    integer, intent(inout) :: &
         ierr           !<Input/Output: error code

    ! local variables
    type(tracer_type), pointer :: thisTracer

    real(kind=RKIND) :: difference, ratio, localSum

    integer :: nCategories, nLayers

    integer :: iCat, iLayer

    character(len=strKIND) :: &
         errorMessage ! error message for abort

    thisTracer => tracersHead

    do while (associated(thisTracer))

       if (thisTracer % ndims == 2) then

          nCategories = size(thisTracer % array2D, 1)

          do iCat = 1, nCategories

             ! global sums
             call mpas_timer_start("tracer cons check 2D glbsum")
             localSum = thisTracer % globalSumInit2D(iCat)
             call mpas_dmpar_sum_real (dminfo, localSum, thisTracer % gl
             localSum = thisTracer % globalSumFinal2D(iCat)
             call mpas_dmpar_sum_real (dminfo, localSum, thisTracer % gl
             call mpas_timer_stop("tracer cons check 2D glbsum")

             if (verboseRun .and. iCat == 1) then
                if (trim(thisTracer % tracerName) == 'iceAreaCategory' .
                    trim(thisTracer % tracerName) == 'iceVolumeCategory'
                   call mpas_log_write(' ')
                   call mpas_log_write('Tracer conservation, init global
                        trim(thisTracer % tracerName)//' $r $r', &
                        realArgs=(/thisTracer % globalSumInit2D(iCat), t
                endif
             endif

             ! check for equality of initial and final sums

             if (abs(thisTracer % globalSumInit2D(iCat)) > eps11) then

                difference = thisTracer % globalSumFinal2D(iCat) - thisT
                ratio = difference / thisTracer % globalSumInit2D(iCat)

                !TODO - Verify that eps11 will work as a threshold
                if (abs(ratio) > eps11) then
                   call mpas_log_write('IR: Tracer conservation error: t
                        trim(thisTracer % tracerName)//" $i", MPAS_LOG_E
                   call mpas_log_write('Init value, final value: $r $r',
                        realArgs=(/thisTracer % globalSumInit2D(iCat), t
                   call mpas_log_write('Difference, ratio: $r $r', MPAS_
                   ierr = SEAICE_ERROR_IR_CONS
                   return
                endif

             endif

          enddo    ! iCat

       elseif (thisTracer % ndims == 3) then

          nLayers = size(thisTracer % array3D, 1)
          nCategories = size(thisTracer % array3D, 2)

          do iCat = 1, nCategories
             do iLayer = 1, nLayers

                ! global sums
                call mpas_timer_start("tracer cons check 3D glbsum")
                localSum = thisTracer % globalSumInit3D(iLayer,iCat)
                call mpas_dmpar_sum_real (dminfo, localSum, thisTracer %
                localSum = thisTracer % globalSumFinal3D(iLayer,iCat)
                call mpas_dmpar_sum_real (dminfo, localSum, thisTracer %
                call mpas_timer_stop("tracer cons check 3D glbsum")

                if (verboseRun .and. iCat == 1 .and. iLayer == 1) then
                   if (trim(thisTracer % tracerName) == 'iceAreaCategory
                       trim(thisTracer % tracerName) == 'iceVolumeCatego
                      call mpas_log_write(' ')
                      call mpas_log_write('Tracer conservation, init glo
                           trim(thisTracer % tracerName)//" $r $r", real
                           thisTracer % globalSumInit3D(iLayer,iCat), th
                   endif
                endif

                if (abs(thisTracer % globalSumInit3D(iLayer,iCat)) > eps

                   difference = thisTracer % globalSumFinal3D(iLayer,iCa
                   ratio = difference/ thisTracer % globalSumInit3D(iLay

                   !TODO - Verify that eps11 will work as a threshold
                   if (abs(ratio) > eps11) then
                      call mpas_log_write('IR: Tracer conservation error
                           trim(thisTracer % tracerName)//' $i $i', MPAS
                      call mpas_log_write('Init value, final value: $r $
                           realArgs=(/thisTracer % globalSumInit3D(iLaye
                      call mpas_log_write('Difference, ratio: $r $r', MP
                           realArgs=(/difference, ratio/))
                      ierr = SEAICE_ERROR_IR_CONS
                      return
                   endif

                endif

             enddo   ! iLayer
          enddo   ! iCat

       endif  ! ndims

       thisTracer => thisTracer % next

    enddo     ! while(associated)

  end subroutine check_tracer_conservation

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine tracer_local_min_max
!
!> \brief  find the local min and max values for tracers
!> \author William Lipscomb
!> \date   May 2015
!> \details
!>  This routine computes for each tracer the maximum and minimum values
!>  in a grid cell and its nearest neighbors.
!
!-----------------------------------------------------------------------

  subroutine tracer_local_min_max(&
       tracersHead,   &
       nCells,        &
       nCellsSolve,   &
       nEdgesOnCell,  &
       cellsOnCell)

    type(tracer_type), pointer :: &
         tracersHead   !< Input/output: pointer to first element of link
                       ! The pointer stays attached to the first tracer,

    integer, intent(in) ::  &
         nCells,     & !< Input: number of cells
         nCellsSolve   !< Input: number of cells to be updated

    integer, dimension(:), intent(in) ::  &
         nEdgesOnCell  !< Input: number of edges per cell

    integer, dimension(:,:), intent(in) ::  &
         cellsOnCell   !< Input: cell index for each edge neighbor of a 

    ! local variables
    type(tracer_type), pointer :: thisTracer

    integer :: nCategories, nLayers

    integer :: iCell, iCellOnCell, iCellNeighbor, iCat, iLayer

    ! This routine is called to support a monotonicity check following a
    !  the tracer values in a given cell at the new time should always l
    !  values in that cell's neighborhood at the old time. This routines
    !  the local neighborhood (a cell plus its nearest neighbors).
    ! If a tracer has a parent tracer with a value of zero (e.g., enthal
    !  ice/snow thickness), the tracer value is masked as unmeaningful a

    thisTracer => tracersHead

    do while (associated(thisTracer))

       if (thisTracer % ndims == 2) then

          nCategories = size(thisTracer % array2D, 1)

          !TODO - huge and -huge?
          thisTracer % localMin2D(:,:) = 0.0_RKIND
          thisTracer % localMax2D(:,:) = 0.0_RKIND

          do iCell = 1, nCellsSolve
             do iCat = 1, nCategories

                ! initialize to the values in the cell itself
                if (thisTracer % arrayMask2D(iCat,iCell) == 1) then   ! 
                   thisTracer % localMin2D(iCat,iCell) = thisTracer % ar
                   thisTracer % localMax2D(iCat,iCell) = thisTracer % ar
                endif

                do iCellOnCell = 1, nEdgesOnCell(iCell)

                   iCellNeighbor = cellsOnCell(iCellOnCell, iCell)

                   if (iCellNeighbor >= 1 .and. iCellNeighbor <= nCells)
                      ! the tracer value in the neighbor cell has physic
                      if (thisTracer % arrayMask2D(iCat,iCellNeighbor) =
                         if (thisTracer % array2D(iCat,iCellNeighbor) < 
                            thisTracer % localMin2D(iCat,iCell) = thisTr
                         endif
                         if (thisTracer % array2D(iCat,iCellNeighbor) > 
                            thisTracer % localMax2D(iCat,iCell) = thisTr
                         endif
                      endif   ! mask = 1
                   endif      ! cell exists

                enddo   ! iCellOnCell

             enddo   ! iCat
          enddo   ! iCell

       elseif (thisTracer % ndims == 3) then

          nLayers = size(thisTracer % array3D, 1)
          nCategories = size(thisTracer % array3D, 2)

          !TODO - huge and -huge?
          thisTracer % localMin3D(:,:,:) = 0.0_RKIND
          thisTracer % localMax3D(:,:,:) = 0.0_RKIND

          do iCell = 1, nCellsSolve
             do iCat = 1, nCategories
                do iLayer = 1, nLayers

                   ! initialize to the values in the cell itself
                   if (thisTracer % arrayMask3D(iLayer,iCat,iCell) == 1)
                      thisTracer % localMin3D(iLayer,iCat,iCell) = thisT
                      thisTracer % localMax3D(iLayer,iCat,iCell) = thisT
                   endif

                   do iCellOnCell = 1, nEdgesOnCell(iCell)

                      iCellNeighbor = cellsOnCell(iCellOnCell, iCell)

                      if (iCellNeighbor >= 1 .and. iCellNeighbor <= nCel
                         ! the tracer value in the neighbor cell has phy
                         if (thisTracer % arrayMask3D(iLayer,iCat,iCellN
                            if (thisTracer % array3D(iLayer,iCat,iCellNe
                               thisTracer % localMin3D(iLayer,iCat,iCell
                            endif
                            if (thisTracer % array3D(iLayer,iCat,iCellNe
                               thisTracer % localMax3D(iLayer,iCat,iCell
                            endif
                         endif   ! mask = 1
                      endif      ! cell exists

                   enddo   ! iCellOnCell

                enddo   ! iLayer
             enddo   ! iCat
          enddo   ! iCell

       endif   ! ndims

       thisTracer => thisTracer % next

    enddo   ! while (associated)

  end subroutine tracer_local_min_max

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine check_tracer_monotonicity
!
!> \brief  check tracer monotonicity
!> \author William Lipscomb
!> \date   May 2015
!> \details
!>  Given the initial range of tracer values in a cell and its nearest n
!>  verify that the new values are within this range.
!>  Note: In rare cases, IR gives tracer values outside the range of the
!>        but values should always be within the range of the extended m
!>        computed here.
!>  Note: This routine includes halo updates and should not be called fr
!>        inside a block loop.
!
!-----------------------------------------------------------------------

  !TODO - Recompute the tracer mask before calling this subroutine?
  !       Might not work to do so without the extended min/max, because 
  !        will not be computed correctly for initially ice-free cells

  subroutine check_tracer_monotonicity(domain, tracersHead, ierr)

    type (domain_type), intent(inout) :: &
         domain        !< Input: domain info

    type(tracer_type), pointer :: &
         tracersHead   !< Input/output: pointer to first element of link
                       ! The pointer stays attached to the first tracer,

    integer, intent(inout) :: &
         ierr          !<Input/Output: error code

    ! local variables

    type (mpas_pool_type), pointer :: meshPool
    type(MPAS_pool_type), pointer :: tracerMonotonicityPool

    integer, pointer :: &
         nCells,          & ! number of cells on block
         nCellsSolve        ! number of locally owned cells on block

    integer, dimension(:), pointer :: &
         nEdgesOnCell, &    ! number of edges for each cell
         indexToCellID      ! index to the global cell ID

    integer, dimension(:,:), pointer ::  &
         cellsOnCell        ! cell index for each edge neighbor of a giv

    type(tracer_type), pointer :: &
         thisTracer

    type(dm_info), pointer :: &
         dminfo

    type(block_type), pointer :: &
         block

    real(kind=RKIND) :: toleranceMin  ! error tolerance below local min
    real(kind=RKIND) :: toleranceMax  ! error tolerance above local max

    integer :: nCategories, nLayers

    integer :: iCell, iCellOnCell, iCellNeighbor, iCat, iLayer

    logical, parameter :: &
         extendedMinMax = .true.  ! if true, then extend the local min/m
                                  ! may be necessary for complex fields 

    ! get pools

    call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', mes
    call mpas_pool_get_subpool(domain % blocklist % structs, 'tracer_mon

    ! get grid quantities

    call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
    call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
    call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
    call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
    call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellID)

    ! loop over tracers

    thisTracer => tracersHead

    do while (associated(thisTracer))

       if (thisTracer % nParents > 0) then   ! Note: monotonicity holds 

          if (thisTracer % ndims == 2) then

             nCategories = size(thisTracer % array2D, 1)

             if (extendedMinMax) then      ! extend local max/min by 1 l

                ! halo update for local max/min

                call mpas_timer_start("tracer mono check 2D halo")

                call MPAS_dmpar_field_halo_exch(domain, trim(thisTracer 
                call MPAS_dmpar_field_halo_exch(domain, trim(thisTracer 

                call mpas_timer_stop("tracer mono check 2D halo")

                ! loop over blocks

                block => domain % blocklist

                do while(associated(block))

                   do iCell = 1, nCellsSolve
                      do iCat = 1, nCategories

                         if (thisTracer % arrayMask2D(iCat,iCell) == 1) 

                            do iCellOnCell = 1, nEdgesOnCell(iCell)

                               iCellNeighbor = cellsOnCell(iCellOnCell, 

                               if (iCellNeighbor >= 1 .and. iCellNeighbo
                                  ! the tracer value in the neighbor cel
                                  if (thisTracer % arrayMask2D(iCat,iCel

                                     if (thisTracer % localMin2D(iCat,iC
                                        thisTracer % localMin2D(iCat,iCe
                                     endif

                                     if (thisTracer % localMax2D(iCat,iC
                                        thisTracer % localMax2D(iCat,iCe
                                     endif

                                  endif  ! tracer value in neighbor cell
                               endif     ! neighbor cell exists

                            enddo   ! iCellOnCell

                         endif      ! tracer value has physical meaning

                      enddo   ! iCat
                   enddo   ! iCell

                   block  => block % next

                end do  ! associated(block)

             endif    ! extendedMinMax

             ! loop over blocks

             block => domain % blocklist

             do while(associated(block))

                ! check for monotonicity;
                ! compare the new value in each cell with the max/min of

                do iCell = 1, nCellsSolve
                   do iCat = 1, nCategories

                      if (thisTracer % arrayMask2D(iCat,iCell) == 1) the

                         toleranceMin = eps11 * max(1.0_RKIND, abs(thisT
                         toleranceMax = eps11 * max(1.0_RKIND, abs(thisT

                         if (thisTracer % array2D(iCat,iCell) < thisTrac

                            call mpas_log_write(' ', MPAS_LOG_ERR)
                            call mpas_log_write('IR advection, monotonic
                            call mpas_log_write(&
                                 'Tracer, iCat, iCell, global iCell ='//
                                 MPAS_LOG_ERR, intArgs=(/iCat, iCell, in
                            call mpas_log_write('Old min value in neighb
                                 MPAS_LOG_ERR, realArgs=(/thisTracer % l
                            call mpas_log_write('New value in cell = $r'
                                 MPAS_LOG_ERR, realArgs=(/thisTracer % a
                            call mpas_log_write('Tolerance, difference: 
                                 realArgs=(/toleranceMin, thisTracer % l
                            call mpas_log_write('IR advection, monotonic
                            ierr = SEAICE_ERROR_IR_MONO
                            call seaice_critical_error_write_block(domai
                            return

                         elseif (thisTracer % array2D(iCat,iCell) > this

                            call mpas_log_write(' ', MPAS_LOG_ERR)
                            call mpas_log_write('IR advection, monotonic
                            call mpas_log_write(&
                                 'Tracer, iCat, iCell, global iCell = '/
                                 MPAS_LOG_ERR, intArgs=(/iCat, iCell, in
                            call mpas_log_write('Old max value in neighb
                                 MPAS_LOG_ERR, realArgs=(/thisTracer % l
                            call mpas_log_write('New value in cell = $r'
                                 MPAS_LOG_ERR, realArgs=(/thisTracer % a
                            call mpas_log_write('Tolerance, difference: 
                                 realArgs=(/toleranceMax, thisTracer % a
                            call mpas_log_write('IR advection, monotonic
                            ierr = SEAICE_ERROR_IR_MONO
                            call seaice_critical_error_write_block(domai
                            return

                         endif

                      endif   ! tracer value has physical meaning

                   enddo   ! iCat
                enddo   ! iCell

                block => block % next

             enddo   ! associated(block)

          elseif (thisTracer % ndims == 3) then

             nLayers = size(thisTracer % array3D, 1)
             nCategories = size(thisTracer % array3D, 2)

             if (extendedMinMax) then      ! extend local max/min by 1 l

                ! halo update for local max/min

                call mpas_timer_start("tracer mono check 3D halo")

                call MPAS_dmpar_field_halo_exch(domain, trim(thisTracer 
                call MPAS_dmpar_field_halo_exch(domain, trim(thisTracer 

                call mpas_timer_stop("tracer mono check 3D halo")

                ! loop over blocks

                block => domain % blocklist

                do while(associated(block))

                   do iCell = 1, nCellsSolve
                      do iCat = 1, nCategories
                         do iLayer = 1, nLayers

                            ! the tracer value in this cell has physical
                            if (thisTracer % arrayMask3D(iLayer,iCat,iCe

                               do iCellOnCell = 1, nEdgesOnCell(iCell)

                                  iCellNeighbor = cellsOnCell(iCellOnCel

                                  if (iCellNeighbor >= 1 .and. iCellNeig
                                     ! the tracer value in the neighbor 
                                     if (thisTracer % arrayMask3D(iLayer

                                        if (thisTracer % localMin3D(iLay
                                            thisTracer % localMin3D(iLay
                                           thisTracer % localMin3D(iLaye
                                                thisTracer % localMin3D(
                                        endif

                                        if (thisTracer % localMax3D(iLay
                                            thisTracer % localMax3D(iLay
                                           thisTracer % localMax3D(iLaye
                                                thisTracer % localMax3D(
                                        endif

                                     endif  ! tracer value in neighbor c
                                  endif     ! neighbor cell exists

                               enddo   ! iCellOnCell

                            endif   ! tracer value has physical meaning

                         enddo   ! iLayer
                      enddo   ! iCat
                   enddo   ! iCell

                   block => block % next

                enddo    ! associated(block)

             endif    ! extendedMinMax

             ! loop over blocks

             block => domain % blocklist

             do while(associated(block))

                ! check for monotonicity;
                ! compare the new value in each cell with the max/min of

                do iCell = 1, nCellsSolve
                   do iCat = 1, nCategories
                      do iLayer = 1, nLayers

                         ! the tracer value in this cell has physical me
                         if (thisTracer % arrayMask3D(iLayer,iCat,iCell)

                            toleranceMin = eps11 * max(1.0_RKIND, abs(th
                            toleranceMax = eps11 * max(1.0_RKIND, abs(th

                            if (thisTracer % array3D(iLayer,iCat,iCell) 
                                thisTracer % localMin3D(iLayer,iCat,iCel

                               call mpas_log_write(' ', MPAS_LOG_ERR)
                               call mpas_log_write('IR advection, monoto
                               call mpas_log_write('Tracer, iLayer, iCat
                                    trim(thisTracer % tracerName)//' $i 
                                    MPAS_LOG_ERR, intArgs=(/iLayer, iCat
                               call mpas_log_write('Old min value in nei
                                    realArgs=(/thisTracer % localMin3D(i
                               call mpas_log_write('New value in cell = 
                                    realArgs=(/thisTracer % array3D(iLay
                               call mpas_log_write('Tolerance, differenc
                                    realArgs=(/toleranceMin, thisTracer 
                               call mpas_log_write('IR advection, monoto
                               ierr = SEAICE_ERROR_IR_MONO
                               call seaice_critical_error_write_block(do
                               return

                            elseif (thisTracer % array3D(iLayer,iCat,iCe
                                    thisTracer % localMax3D(iLayer,iCat,

                               call mpas_log_write(' ', MPAS_LOG_ERR)
                               call mpas_log_write('IR advection, monoto
                               call mpas_log_write('Tracer, iLayer, iCat
                                    trim(thisTracer % tracerName)//' $i 
                                    MPAS_LOG_ERR, intArgs=(/iLayer, iCat
                               call mpas_log_write('Old max value in nei
                                    realArgs=(/thisTracer % localMax3D(i
                               call mpas_log_write('New value in cell = 
                                    realArgs=(/thisTracer % array3D(iLay
                               call mpas_log_write('Tolerance, differenc
                                    realArgs=(/toleranceMax, thisTracer 
                               call mpas_log_write('IR advection, monoto
                               ierr = SEAICE_ERROR_IR_MONO
                               call seaice_critical_error_write_block(do
                               return

                            endif

                         endif     ! tracer value has physical meaning

                      enddo   ! iLayer
                   enddo   ! iCell
                enddo   ! iCat

                block => block % next

             enddo     ! associated(block)

          endif        ! ndims
       endif           ! nparents

       thisTracer => thisTracer % next

    enddo      ! while(associated)

  end subroutine check_tracer_monotonicity

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine zap_small_mass
!
!> \brief  set mass and tracers to zero in cells with very small mass
!> \author William Lipscomb
!> \date   August 2015
!> \details
!>  This routine zeroes out the mass and tracer values in cells with a
!>  very small mass.

!-----------------------------------------------------------------------

  subroutine zap_small_mass(&
       tracersHead,   &
       nCellsSolve,   &
       maskCategoryCell)

    type(tracer_type), pointer :: &
         tracersHead     !< Input/output: pointer to first element of li
                         ! The pointer stays attached to the first trace

    integer, intent(in) ::  &
         nCellsSolve     !< Input: number of locally owned cells

    integer, dimension(:,:), intent(out) ::  &
         maskCategoryCell   !< Output: work array with dimensions (nCate
                            !  Here, it is a mask indicating which cells

    ! local variables

    type(tracer_type), pointer :: thisTracer

    integer :: nCategories

    integer :: iCell, iCat

    ! Make the threshold very small (<< eps11) so as not to sweep potent

    real(kind=RKIND), parameter :: &
!!         smallMassThreshold = eps11
         smallMassThreshold = 1.0e-22_RKIND

    maskCategoryCell(:,:) = 0

    ! Starting with the mass-like field, loop over each cell and categor
    ! Zap those whose mass is below a small threshold.

    thisTracer => tracersHead   ! point to mass-like field

    if (thisTracer % ndims == 2) then

       nCategories = size(thisTracer % array2D, 1)

       do iCell = 1, nCellsSolve
          do iCat = 1, nCategories

             if (thisTracer % array2D(iCat,iCell) > 0.0_RKIND .and. &
                 thisTracer % array2D(iCat,iCell) < smallMassThreshold) 

!!                call mpas_log_write('Zap mass: iCell, iCat = $i $i', i

                ! zero out the mass and mask for this category and cell
                thisTracer % array2D(iCat,iCell) = 0.0_RKIND
                thisTracer % arrayMask2D(iCat,iCell) = 0

                ! for future reference, set a mask = 1 for this category
                maskCategoryCell(iCat,iCell) = 1

             endif

          enddo  ! iCat
       enddo   ! iCell

    elseif (thisTracer % ndims == 3) then

       ! mass-like field must be 2D
       call mpas_log_write('IR: mass-like field must be 2D', MPAS_LOG_CR

    endif   ! ndims

    ! Now loop through the tracers, setting tracer = 0 wherever iceCellC

    thisTracer => thisTracer % next

    do while (associated(thisTracer))

       if (thisTracer % ndims == 2) then

          nCategories = size(thisTracer % array2D, 1)

          do iCell = 1, nCellsSolve
             do iCat = 1, nCategories

                if (maskCategoryCell(iCat,iCell) == 1) then

                   ! zero out the tracer and mask
                   thisTracer % array2D(iCat,iCell) = 0.0_RKIND
                   thisTracer % arrayMask2D(iCat,iCell) = 0

!!                   call mpas_log_write('Zap tracer: name, iCell, iCat 
!!                   intArgs=(/iCell, iCat/))

                endif

             enddo   ! iCat
          enddo  ! iCell

       elseif (thisTracer % ndims == 3) then

          nCategories = size(thisTracer % array3D, 2)

          do iCell = 1, nCellsSolve
             do iCat = 1, nCategories

                if (maskCategoryCell(iCat,iCell) == 1) then

                   ! zero the tracer value and mask in each layer
                   thisTracer % array3D(:,iCat,iCell) = 0.0_RKIND
                   thisTracer % arrayMask3D(:,iCat,iCell) = 0

!!                   call mpas_log_write('Zap tracer: name, iCell, iCat 
!!                   intArgs=(/iCell, iCat/)

                endif

             enddo
          enddo

       endif   ! ndims

       thisTracer => thisTracer % next

    enddo  ! associated(thisTracer)

  end subroutine zap_small_mass

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine unit_vector_3d
!
!> \brief  normalize a 3D vector to have unit length
!> \author William Lipscomb
!> \date   April 2015
!> \details
!>  Given a 3D vector, return a vector with unit length
!
!-----------------------------------------------------------------------

  subroutine unit_vector_3d(vector)

    real(kind=RKIND), dimension(3), intent(inout) ::  &
         vector        !< Input/output: on input, any 3D Cartesian vecto
                       !                on output, a vector of unit leng

    ! local variables

    real(kind=RKIND) :: magnitude

    magnitude = sqrt(vector(1)**2 + vector(2)**2 + vector(3)**2)

    if (magnitude > 0.0_RKIND) then
       vector(:) = vector(:) / magnitude
    else
       vector(:) = 0.0_RKIND
    endif

  end subroutine unit_vector_3d

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine find_line_intersection
!
!> \brief  find the intersection point of two line segments in a plane
!> \author William Lipscomb
!> \date   May 2015
!> \details
!>  Given the Cartesian coordinates of the endpoints of 2 line segments 
!>  find the point where the two line segments intersect (if they inters
!>  If the lines extending these segments intersect (even if the segment
!>  do not), this routine returns the vertices of their intersection poi
!-----------------------------------------------------------------------

  subroutine find_line_intersection(&
       p1, p2,             &
       p3, p4,             &
       lineIntersect,      &
       intersectionPoint,  &
       scalar)

    real(kind=RKIND), dimension(2), intent(in) :: &
         p1, p2,     & !< Input: x and y coordinates of the endpoints of
         p3, p4        !< Input: x and y coordinates of the endpoints of

    logical, intent(out) :: &
         lineIntersect !< Output: true if the lines intersect, else fals
                       !    Note: If the lines share one or both endpoin

    real(kind=RKIND), dimension(2), intent(out) :: &
         intersectionPoint !< Output:  x and y coordinates of the inters
                           !           returns (huge,huge) if the lines 

    real(kind=RKIND), intent(out), optional :: &
         scalar        !< Output: a number describing where the intersec
                       !          0 <= scalar <= 1 if the IP lies on the
                       !          scalar < 0 if the IP lies nearer p3 th
                       !          scalar > 1 if the IP lies nearer p4 th

    real(kind=RKIND) :: x1, x2, x3, x4, y1, y2, y3, y4
    real(kind=RKIND) :: rx, ry, sx, sy, t1, t2, rsCross, rsCrossMin

    ! initialize
    lineIntersect = .false.

    x1 = p1(1); y1 = p1(2)
    x2 = p2(1); y2 = p2(2)
    x3 = p3(1); y3 = p3(2)
    x4 = p4(1); y4 = p4(2)

    ! vector r = (x2,y2) - (x1,y1)
    rx = x2 - x1
    ry = y2 - y1

    ! vector s = (x4,y4) - (x3,y3)
    sx = x4 - x3
    sy = y4 - y3

    ! z component of cross product, r x s
    rsCross = rx*sy - ry*sx

    !TODO - Adjust this tolerance for single precision?
    ! Min value for cross product (if smaller than this, the lines are d
    rsCrossMin = eps11 * sqrt( (rx*rx + ry*ry) * (sx*sx + sy*sy) )

    ! Compute t1 and t2 such that (x1,y1) + t1*(rx,ry) = (x3,y3) + t2*(s
    ! If both t1 and t2 are in the range [0,1], then the line segments i

    if (abs(rsCross) > rsCrossMin) then

       t1 = (sy*(x3-x1) - sx*(y3-y1)) / rsCross
       t2 = (ry*(x3-x1) - rx*(y3-y1)) / rsCross

       intersectionPoint(1) = x1 + t1*rx
       intersectionPoint(2) = y1 + t1*ry

       ! Note: The algorithm uses  > and < rather than >= and <=
       !       This means that if a vertex of one segment lies exactly o
       !        the segments are deemed not to intersect.
       !       In this way we avoid creating triangles with degenerate v
!!       if (t1 >= 0.0_RKIND .and. t1 <= 1.0_RKIND .and. t2 >= 0.0_RKIND
       if (t1 > 0.0_RKIND .and. t1 < 1.0_RKIND .and. t2 > 0.0_RKIND .and
          lineIntersect = .true.
       endif

       if (present(scalar)) scalar = t2

    else   ! r x s <= rsCrossMin; the two lines are deemed to be paralle

       intersectionPoint(1) = huge(0.0_RKIND)
       intersectionPoint(2) = huge(0.0_RKIND)

       if (present(scalar)) scalar = huge(0.0_RKIND)

    endif

  end subroutine find_line_intersection

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine dot_product_2d
!
!> \brief  compute the dot product of two 2D vectors
!> \author William Lipscomb
!> \date   May 2015
!> \details
!>  Given two 2D vectors, return the dot product
!
!-----------------------------------------------------------------------

  subroutine dot_product_2d(&
       vector1, vector2,    &
       dotProduct)

    real(kind=RKIND), dimension(2), intent(in) ::  &
         vector1, vector2        !< Input: x/y/z coordinates of two 3D C

    real(kind=RKIND), intent(out) ::  &
         dotProduct              !< Output: dot product

    dotProduct = vector1(1)*vector2(1) + vector1(2)*vector2(2)

  end subroutine dot_product_2d

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine dot_product_3d
!
!> \brief  compute the dot product of two 3D vectors
!> \author William Lipscomb
!> \date   May 2015
!> \details
!>  Given two 3D vectors, return the dot product
!
!-----------------------------------------------------------------------

  subroutine dot_product_3d(&
       vector1, vector2,      &
       dotProduct)

    real(kind=RKIND), dimension(3), intent(in) ::  &
         vector1, vector2        !< Input: x/y/z coordinates of two 3D C

    real(kind=RKIND), intent(out) ::  &
         dotProduct              !< Output: dot product

    dotProduct = vector1(1)*vector2(1) + vector1(2)*vector2(2) + vector1

  end subroutine dot_product_3d

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine cross_product_2d
!
!> \brief  compute the scalar value of the z component of the cross prod
!> \author William Lipscomb
!> \date   April 2015
!> \details
!>  Given the components of two 2D vectors in the x-y plane, return the
!>  scalar equal to the z component of the cross product
!
!-----------------------------------------------------------------------

  subroutine cross_product_2d(&
       vector1, vector2,      &
       scalarOut)

    real(kind=RKIND), dimension(2), intent(in) ::  &
         vector1, vector2        !< Input: x/y coordinates of two 2D Car

    real(kind=RKIND), intent(out) ::  &
         scalarOut               !< Output: z component of the cross pro

    scalarOut = vector1(1)*vector2(2) - vector1(2)*vector2(1)

  end subroutine cross_product_2d

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine cross_product_3d
!
!> \brief  compute the cross product of two 3D vectors
!> \author William Lipscomb
!> \date   April 2015
!> \details
!>  Given two 3D vectors, return the cross product
!
!-----------------------------------------------------------------------

  subroutine cross_product_3d(&
       vector1, vector2,      &
       vectorOut)

    real(kind=RKIND), dimension(3), intent(in) ::  &
         vector1, vector2        !< Input: x/y/z coordinates of two 3D C

    real(kind=RKIND), dimension(3), intent(out) ::  &
         vectorOut               !< Output: x/y/z coordinates of the cro

    vectorOut(1) = vector1(2)*vector2(3) - vector1(3)*vector2(2)
    vectorOut(2) = vector1(3)*vector2(1) - vector1(1)*vector2(3)
    vectorOut(3) = vector1(1)*vector2(2) - vector1(2)*vector2(1)

  end subroutine cross_product_3d

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine quadrilateral_area
!
!> \brief  compute the area of a quadrilateral in a plane
!> \author William Lipscomb
!> \date   August 2015
!> \details
!>  Given four vertices of a quadrilateral, return its area.
!
!-----------------------------------------------------------------------

  subroutine quadrilateral_area(&
       vertex1, vertex2, vertex3, vertex4, &
       quadrilateralArea)

    real(kind=RKIND), dimension(2), intent(in) ::  &
         vertex1, vertex2, vertex3, vertex4    !< Input: x/y coordinates
                                               ! Note: These should be i
                                               !       (either clockwise
    real(kind=RKIND), intent(out) ::  &
         quadrilateralArea        !< Output: area of a quadrilateral

    real(kind=RKIND), dimension(2) :: triangleArea

    ! Compute quadrilateral area by splitting into 2 triangles

    call triangle_area(vertex1, vertex2, vertex3, triangleArea(1))

    call triangle_area(vertex1, vertex3, vertex4, triangleArea(2))

    quadrilateralArea = triangleArea(1) + triangleArea(2)

  end subroutine quadrilateral_area

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine triangle_area
!
!> \brief  compute the area of a triangle in a plane
!> \author William Lipscomb
!> \date   August 2015
!> \details
!>  Given three vertices of a triangle, return its area.
!
!-----------------------------------------------------------------------

  subroutine triangle_area(&
       vertex1, vertex2, vertex3, &
       triangleArea)

    real(kind=RKIND), dimension(2), intent(in) ::  &
         vertex1, vertex2, vertex3    !< Input: x/y coordinates of three

    real(kind=RKIND), intent(out) ::  &
         triangleArea                 !< Output: area of a triangle

    triangleArea = abs (0.5_RKIND * ( (vertex2(1) - vertex1(1)) * (verte
                                    - (vertex2(2) - vertex1(2)) * (verte

  end subroutine triangle_area

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine point_in_half_plane
!
!> \brief  determine whether a given point is in the half-plane of a giv
!> \author William Lipscomb
!> \date   May 2015
!> \details
!>  Given the 2D Cartesian coordinates of two points on a line, along wi
!>  third point, determine whether the third point lies in the left half
!>  of the line.
!
!-----------------------------------------------------------------------

  logical function point_in_half_plane(point, lineStart, lineEnd)

    real(kind=RKIND), dimension(2), intent(in) ::  &
         point          !< Input: x/y coordinates of an input point

    real(kind=RKIND), dimension(2), intent(in) ::  &
         lineStart, &   !< Input: x/y coordinates of starting point on a
         lineEnd        !< Input: x/y coordinates of ending point on a l

    ! local variables

    real(kind=RKIND), dimension(2) :: &
         vector1, vector2   ! 2D work vectors in the x/y plane

    real(kind=RKIND) ::  &
         crossProduct       ! z component of the cross product

    ! vector from start point to end point of the input line
    vector1(:) = lineEnd(:) - lineStart(:)

    ! vector from start point of line to the input point
    vector2(:) = point(:) - lineStart(:)

    ! cross product
    call cross_product_2d(vector1, vector2, crossProduct)

    ! determine whether the point is in the half plane of the line
    if (crossProduct >= 0.0_RKIND) then
       point_in_half_plane = .true.
    else
       point_in_half_plane = .false.
    endif

  end function point_in_half_plane

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine volume_to_thickness
!
!> \brief  convert ice or snow volume to thickness
!> \author William Lipscomb
!> \date   September 2015
!> \details
!>  Given the area and volume of ice or snow, compute the thickness.
!
!-----------------------------------------------------------------------

  subroutine volume_to_thickness(&
       area,    &
       volumeToThickness)

    !Note: For the current version of MPAS-Seaice (as of Sept. 2015), ic
    !      However, volume is not a tracer, but the product of area and 
    !      This subroutine converts volume to thickness for purposes of 

    real(kind=RKIND), dimension(:,:), intent(in) ::  &
         area               !< Input: fractional area; first index is nC

    real(kind=RKIND), dimension(:,:), intent(inout) ::  &
         volumeToThickness  !< Input/output: volume = area*thickness on 

    integer :: nCategories, nCells

    integer :: iCat, iCell

    nCategories = size(area,1)
    nCells = size(area,2)

    do iCell = 1, nCells
       do iCat = 1, nCategories

          if (area(iCat,iCell) > 0.0_RKIND) then
             volumeToThickness(iCat,iCell) = volumeToThickness(iCat,iCel
          else
             volumeToThickness(iCat,iCell) = 0.0_RKIND
          endif

       enddo
    enddo

  end subroutine volume_to_thickness

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine thickness_to_volume
!
!> \brief  convert ice or snow thickness to volume
!> \author William Lipscomb
!> \date   September 2015
!> \details
!>  Given the area and thickness of ice or snow, compute the volume.
!
!-----------------------------------------------------------------------

  subroutine thickness_to_volume(&
       area,       &
       thicknessToVolume)

    !Note: For the current version of MPAS-Seaice (as of Sept. 2015), ic
    !      However, volume is not a tracer, but the product of area and 
    !      This subroutine converts thickness back to volume for purpose

    real(kind=RKIND), dimension(:,:), intent(in) ::  &
         area             !< Input: fractional area; first index is nCat

    real(kind=RKIND), dimension(:,:), intent(inout) ::  &
         thicknessToVolume   !< Input/output: thickness on input; volume

    integer :: nCategories, nCells

    integer :: iCat, iCell

    nCategories = size(area,1)
    nCells = size(area,2)

    do iCell = 1, nCells
       do iCat = 1, nCategories

          thicknessToVolume(iCat,iCell) = area(iCat,iCell) * thicknessTo

       enddo
    enddo

  end subroutine thickness_to_volume

end module seaice_advection_incremental_remap
