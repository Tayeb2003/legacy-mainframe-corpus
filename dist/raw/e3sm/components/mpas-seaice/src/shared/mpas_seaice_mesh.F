!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_mesh
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

module seaice_mesh

  use mpas_derived_types
  use mpas_pool_routines
  use mpas_dmpar
  use mpas_log, only: mpas_log_write

  implicit none

  private
  save

  public :: &
       seaice_init_mesh, &
       seaice_wrapped_index, &
       seaice_calc_local_coords, &
       seaice_normal_vectors, &
       seaice_normal_vectors_polygon, &
       seaice_dot_product_3space, &
       seaice_grid_rotation_forward, &
       seaice_latlon_vector_rotation_forward, &
       seaice_latlon_vector_rotation_backward, &
       seaice_latlon_from_xyz, &
       seaice_interpolate_cell_to_vertex, &
       seaice_interpolate_vertex_to_cell, &
       seaice_project_3D_vector_onto_local_2D

contains

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_init_mesh
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 7th August 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_init_mesh(&
       domain)!{{{

    type (domain_type), intent(inout) :: &
         domain !< Input/Output:

    ! rescale mesh quantities
    call rescale_mesh(domain)

    ! calculate coriolois parameter
    call coriolis_parameter(domain)

    ! boundary variables
    call init_boundary(domain)

  end subroutine seaice_init_mesh!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  rescale_mesh
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 7th August 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine rescale_mesh(&
       domain)!{{{

    use mpas_stream_manager

    type (domain_type), intent(inout) :: &
         domain !< Input/Output:

    logical, pointer :: &
         on_a_sphere, &
         config_do_restart

    real(kind=RKIND), pointer :: &
         oldRadius, &
         sphere_radius, &
         earthRadius

    real(kind=RKIND) :: &
         newRadius

    type(block_type), pointer :: &
         block

    type(MPAS_pool_type), pointer :: &
         meshPool

    integer, pointer :: &
         nCells, &
         nEdges, &
         nVertices, &
         vertexDegree

    real(kind=RKIND), dimension(:), pointer :: &
         xCell, &
         yCell, &
         zCell, &
         areaCell, &
         xEdge, &
         yEdge, &
         zEdge, &
         dvEdge, &
         dcEdge, &
         xVertex, &
         yVertex, &
         zVertex, &
         areaTriangle

    real(kind=RKIND), dimension(:,:), pointer :: &
         kiteAreasOnVertex

    integer, dimension(:,:), pointer :: &
         cellsOnVertex

    real(kind=RKIND) :: &
         oldX, &
         oldY, &
         oldZ, &
         norm

    integer :: &
         iCell, &
         iVertex, &
         iEdge, &
         iVertexDegree

    ! stream manipulation
    character (len=StrKIND) :: &
         streamID

    integer :: &
         directionProperty

    call MPAS_pool_get_config(domain % blocklist % configs, "config_do_r
    call MPAS_pool_get_config(domain % blocklist % configs, "config_eart

    if (.not. config_do_restart) then

       block => domain % blocklist
       do while(associated(block))

          call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)

          call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere

          if (on_a_sphere) then

             ! get the old radius
             call mpas_pool_get_config(meshPool, 'sphere_radius', oldRad

             call mpas_log_write('Expanding mesh to a radius of size: $r

             call mpas_stream_mgr_begin_iteration(domain % streamManager
             do while (mpas_stream_mgr_get_next_stream(domain % streamMa
                if ( directionProperty == MPAS_STREAM_OUTPUT .or. direct
                   call mpas_stream_mgr_add_att(domain % streamManager, 
                end if
             end do

             ! get the new radius
             newRadius = earthRadius

             call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
             call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
             call mpas_pool_get_dimension(meshPool, 'nVertices', nVertic
             call mpas_pool_get_dimension(meshPool, 'vertexDegree', vert

             call mpas_pool_get_array(meshPool, 'xCell', xCell)
             call mpas_pool_get_array(meshPool, 'yCell', yCell)
             call mpas_pool_get_array(meshPool, 'zCell', zCell)
             call mpas_pool_get_array(meshPool, 'areaCell', areaCell)

             call mpas_pool_get_array(meshPool, 'xEdge', xEdge)
             call mpas_pool_get_array(meshPool, 'yEdge', yEdge)
             call mpas_pool_get_array(meshPool, 'zEdge', zEdge)
             call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
             call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)

             call mpas_pool_get_array(meshPool, 'xVertex', xVertex)
             call mpas_pool_get_array(meshPool, 'yVertex', yVertex)
             call mpas_pool_get_array(meshPool, 'zVertex', zVertex)
             call mpas_pool_get_array(meshPool, 'areaTriangle', areaTria
             call mpas_pool_get_array(meshPool, 'kiteAreasOnVertex', kit
             call mpas_pool_get_array(meshPool, 'cellsOnVertex', cellsOn

             ! rescale cell quantities
             do iCell = 1, nCells

                oldX = xCell(iCell)
                oldY = yCell(iCell)
                oldZ = zCell(iCell)

                norm = sqrt(oldX**2 + oldY**2 + oldZ**2)

                xCell(iCell) = (oldX / norm) * newRadius
                yCell(iCell) = (oldY / norm) * newRadius
                zCell(iCell) = (oldZ / norm) * newRadius
                areaCell(iCell) = (areaCell(iCell) / (oldRadius**2) )* n

             end do

             ! rescale vertex quantities
             do iVertex = 1, nVertices

                oldX = xVertex(iVertex)
                oldY = yVertex(iVertex)
                oldZ = zVertex(iVertex)

                norm = sqrt(oldX**2 + oldY**2 + oldZ**2)

                xVertex(iVertex) = (oldX / norm) * newRadius
                yVertex(iVertex) = (oldY / norm) * newRadius
                zVertex(iVertex) = (oldZ / norm) * newRadius
                areaTriangle(iVertex) = 0.0_RKIND

                do iVertexDegree = 1, vertexDegree
                   kiteAreasOnVertex(iVertexDegree, iVertex) = &
                        ( kiteAreasOnVertex(iVertexDegree, iVertex) / ol
                   areaTriangle(iVertex) = areaTriangle(iVertex) + kiteA
                end do

             end do

             ! Expand edge quantities
             do iEdge = 1, nEdges

                oldX = xEdge(iEdge)
                oldY = yEdge(iEdge)
                oldZ = zEdge(iEdge)

                norm = sqrt(oldX**2 + oldY**2 + oldZ**2)

                xEdge(iEdge) = (oldX / norm) * newRadius
                yEdge(iEdge) = (oldY / norm) * newRadius
                zEdge(iEdge) = (oldZ / norm) * newRadius
                dvEdge(iEdge) = (dvEdge(iEdge) / oldRadius) * newRadius
                dcEdge(iEdge) = (dcEdge(iEdge) / oldRadius) * newRadius

             end do

             ! reset sphere_radius
             oldRadius = earthRadius

          endif

          block => block % next
       end do

    else

       block => domain % blocklist
       do while(associated(block))

          call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)

          ! check with restart that file radius is equal to defined radi
          call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere
          call mpas_pool_get_config(meshPool, 'sphere_radius', sphere_ra

          if (on_a_sphere .and. sphere_radius /= earthRadius) then

             call mpas_log_write(&
                  "rescale_mesh: inconsistent radii: sphere_radius: $r, 
                  messageType=MPAS_LOG_CRIT, realArgs=(/sphere_radius,ea

          endif

          block => block % next
       end do

    endif

  end subroutine rescale_mesh!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  coriolis_parameter
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 7th August 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine coriolis_parameter(&
       domain)!{{{

    use seaice_constants, only: &
         omega

    type (domain_type), intent(inout) :: &
         domain !< Input/Output:

    type(block_type), pointer :: &
         block

    type(MPAS_pool_type), pointer :: &
         meshPool

    real(kind=RKIND), dimension(:), pointer :: &
         latVertex, &
         fVertex

    integer, pointer :: &
         nVertices

    integer :: &
         iVertex
    logical, pointer :: &
         config_calculate_coriolis

    call MPAS_pool_get_config(domain % configs, "config_calculate_coriol
    if (config_calculate_coriolis) then

       block => domain % blocklist
       do while (associated(block))

          call MPAS_pool_get_subpool(block % structs, "mesh", meshPool)

          call MPAS_pool_get_dimension(meshPool, "nVertices", nVertices)

          call MPAS_pool_get_array(meshPool, "latVertex", latVertex)
          call MPAS_pool_get_array(meshPool, "fVertex", fVertex)

          do iVertex = 1, nVertices

             fVertex(iVertex) = 2.0_RKIND * omega * sin(latVertex(iVerte

          enddo ! iVertex

          block => block % next
       enddo

    endif

  end subroutine coriolis_parameter!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_boundary
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_boundary(&
       domain)!{{{

    type (domain_type), intent(inout) :: &
         domain !< Input/Output:

    type(block_type), pointer :: &
         block

    type (MPAS_pool_type), pointer :: &
         mesh, &
         boundary

    integer, dimension(:), pointer :: &
         blockIDout

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "boundary", boundary)

       call MPAS_pool_get_array(boundary, "blockIDout", blockIDout)
       blockIDout = block % blockID

       call interior_vertices(mesh, boundary)
       call interior_cells(mesh, boundary)
       call interior_edges(mesh, boundary)

       block => block % next
    end do

    ! exchange fields
    call MPAS_dmpar_field_halo_exch(domain, 'interiorVertex')
    call MPAS_dmpar_field_halo_exch(domain, 'interiorCell')
    call MPAS_dmpar_field_halo_exch(domain, 'interiorEdge')

  end subroutine init_boundary!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  interior_vertices
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine interior_vertices(&
       mesh, &
       boundary)!{{{

    type (MPAS_pool_type), pointer, intent(in) :: &
         mesh

    type (MPAS_pool_type), pointer :: &
         boundary !< Input:

    integer :: &
         nInteriorAdjacentCells

    integer, dimension(:,:), pointer :: &
         cellsOnVertex

    integer, pointer :: &
         nVerticesSolve, &
         vertexDegree, &
         nCells

    integer, dimension(:), pointer :: &
         interiorVertex

    integer :: &
         iVertex, &
         iVertexDegree, &
         iCell

    call MPAS_pool_get_array(boundary, "interiorVertex", interiorVertex)

    call MPAS_pool_get_dimension(mesh, "nVerticesSolve", nVerticesSolve)
    call MPAS_pool_get_dimension(mesh, "vertexDegree", vertexDegree)
    call MPAS_pool_get_dimension(mesh, "nCells", nCells)

    call MPAS_pool_get_array(mesh, "cellsOnVertex", cellsOnVertex)

    ! boundary vertices
    do iVertex = 1, nVerticesSolve

       interiorVertex(iVertex) = 0

       nInteriorAdjacentCells = 0

       do iVertexDegree = 1, vertexDegree

          iCell = cellsOnVertex(iVertexDegree, iVertex)

          if (iCell >= 1 .and. iCell <= nCells) then

             nInteriorAdjacentCells = nInteriorAdjacentCells + 1

          endif

       enddo ! iVertexDegree

       ! vertex points we directly calculate on
       if (nInteriorAdjacentCells == vertexDegree) then

          interiorVertex(iVertex) = 1

       endif

    enddo ! iVertex

  end subroutine interior_vertices!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  interior_cells
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine interior_cells(&
       mesh, &
       boundary)!{{{

    type (MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    type (MPAS_pool_type), pointer, intent(inout) :: &
         boundary !< Input:

    integer :: &
         iCell, &
         iEdgeOnCell

    integer, pointer :: &
         nCellsSolve, &
         nCells

    integer, dimension(:), pointer :: &
         nEdgesOnCell

    integer, dimension(:,:), pointer :: &
         cellsOnCell

    integer, dimension(:), pointer :: &
         interiorCell

    call MPAS_pool_get_array(boundary, "interiorCell", interiorCell)

    call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
    call MPAS_pool_get_dimension(mesh, "nCells", nCells)

    call MPAS_pool_get_array(mesh, "nEdgesOnCell", nEdgesOnCell)
    call MPAS_pool_get_array(mesh, "cellsOnCell", cellsOnCell)

    do iCell = 1, nCellsSolve

       interiorCell(iCell) = 1

       do iEdgeOnCell = 1, nEdgesOnCell(iCell)

          if (cellsOnCell(iEdgeOnCell,iCell) > nCells) then

             interiorCell(iCell) = 0

          endif

       enddo ! iEdgeOnCell

    enddo ! iCell

  end subroutine interior_cells!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  interior_cells
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine interior_edges(&
       mesh, &
       boundary)!{{{

    type (MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    type (MPAS_pool_type), pointer, intent(inout) :: &
         boundary !< Input:

    integer, pointer :: &
         nCells, &
         nEdgesSolve

    integer, dimension(:,:), pointer :: &
         cellsOnEdge

    integer, dimension(:), pointer :: &
         interiorEdge

    integer :: &
         iEdge, &
         iCellOnEdge

    call MPAS_pool_get_array(boundary, "interiorEdge", interiorEdge)

    call MPAS_pool_get_dimension(mesh, "nEdgesSolve", nEdgesSolve)
    call MPAS_pool_get_dimension(mesh, "nCells", nCells)

    call MPAS_pool_get_array(mesh, "cellsOnEdge", cellsOnEdge)

    do iEdge = 1, nEdgesSolve

       interiorEdge(iEdge) = 1

       do iCellOnEdge = 1, 2

          if (cellsOnEdge(iCellOnEdge,iEdge) > nCells) then

             interiorEdge(iEdge) = 0

          endif

       enddo ! iCellOnEdge

    end do ! iEdge

  end subroutine interior_edges

!-----------------------------------------------------------------------
! misc
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_wrapped_index
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  function seaice_wrapped_index(&
       input, &
       nelements) &
       result(output)!{{{

    integer, intent(in) :: &
         input, &  !< Input:
         nelements !< Input:

    integer :: output

    output = modulo(input - 1, nelements) + 1

  end function seaice_wrapped_index!}}}
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_calc_local_coords
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 22 October 2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_calc_local_coords(&
       xLocal, &
       yLocal, &
       nCells, &
       nEdgesOnCell, &
       verticesOnCell, &
       xVertex, &
       yVertex, &
       zVertex, &
       xCell, &
       yCell, &
       zCell, &
       rotateCartesianGrid, &
       onASphere)!{{{

    real(kind=RKIND), dimension(:,:), intent(out) :: &
         xLocal, & !< Output:
         yLocal    !< Output:

    integer, intent(in) :: &
         nCells !< Input:

    integer, dimension(:), intent(in) :: &
         nEdgesOnCell !< Input:

    integer, dimension(:,:), intent(in) :: &
         verticesOnCell !< Input:

    real(kind=RKIND), dimension(:), intent(in) :: &
         xVertex, & !< Input:
         yVertex, & !< Input:
         zVertex, & !< Input:
         xCell, &   !< Input:
         yCell, &   !< Input:
         zCell      !< Input:

    logical, intent(in) :: &
         rotateCartesianGrid, & !< Input:
         onASphere              !< Input:

    if (onASphere) then
       call calc_local_coords_spherical(&
            xLocal, &
            yLocal, &
            nCells, &
            nEdgesOnCell, &
            verticesOnCell, &
            xVertex, &
            yVertex, &
            zVertex, &
            xCell, &
            yCell, &
            zCell, &
            rotateCartesianGrid)
    else
       call calc_local_coords_planar(&
            xLocal, &
            yLocal, &
            nCells, &
            nEdgesOnCell, &
            verticesOnCell, &
            xVertex, &
            yVertex, &
            zVertex, &
            xCell, &
            yCell, &
            zCell)
    endif

  end subroutine seaice_calc_local_coords!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  calc_local_coords_planar
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine calc_local_coords_planar(&
       xLocal, &
       yLocal, &
       nCells, &
       nEdgesOnCell, &
       verticesOnCell, &
       xVertex, &
       yVertex, &
       zVertex, &
       xCell, &
       yCell, &
       zCell)!{{{

    real(kind=RKIND), dimension(:,:), intent(out) :: &
         xLocal, & !< Output:
         yLocal    !< Output:

    integer, intent(in) :: &
         nCells !< Input:

    integer, dimension(:), intent(in) :: &
         nEdgesOnCell !< Input:

    integer, dimension(:,:), intent(in) :: &
         verticesOnCell !< Input:

    real(kind=RKIND), dimension(:), intent(in) :: &
         xVertex, & !< Input:
         yVertex, & !< Input:
         zVertex, & !< Input:
         xCell, &   !< Input:
         yCell, &   !< Input:
         zCell      !< Input:

    integer :: &
         iCell, &
         iVertex, &
         iVertexOnCell

    do iCell = 1, nCells

       do iVertexOnCell = 1, nEdgesOnCell(iCell)

          iVertex = verticesOnCell(iVertexOnCell, iCell)

          xLocal(iVertexOnCell,iCell) = xVertex(iVertex) - xCell(iCell)
          yLocal(iVertexOnCell,iCell) = yVertex(iVertex) - yCell(iCell)

       enddo ! iVertexOnCell

    enddo ! iCell

  end subroutine calc_local_coords_planar!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  calc_local_coords_spherical
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 22 October 2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine calc_local_coords_spherical(&
       xLocal, &
       yLocal, &
       nCells, &
       nEdgesOnCell, &
       verticesOnCell, &
       xVertex, &
       yVertex, &
       zVertex, &
       xCell, &
       yCell, &
       zCell, &
       rotateCartesianGrid)!{{{

    real(kind=RKIND), dimension(:,:), intent(out) :: &
         xLocal, & !< Output:
         yLocal    !< Output:

    integer, intent(in) :: &
         nCells !< Input:

    integer, dimension(:), intent(in) :: &
         nEdgesOnCell !< Input:

    integer, dimension(:,:), intent(in) :: &
         verticesOnCell !< Input:

    real(kind=RKIND), dimension(:), intent(in) :: &
         xVertex, & !< Input:
         yVertex, & !< Input:
         zVertex, & !< Input:
         xCell, &   !< Input:
         yCell, &   !< Input:
         zCell      !< Input:

    logical, intent(in) :: &
         rotateCartesianGrid !< Input:

    real(kind=RKIND), dimension(3) :: &
         normalVector3D

    real(kind=RKIND), dimension(2) :: &
         normalVector2D

    integer :: &
         iCell, &
         iVertex, &
         iVertexOnCell

    real(kind=RKIND) :: &
         xCellRotated, &
         yCellRotated, &
         zCellRotated

    do iCell = 1, nCells

       call seaice_grid_rotation_forward(&
            xCellRotated, yCellRotated, zCellRotated, &
            xCell(iCell), yCell(iCell), zCell(iCell), &
            rotateCartesianGrid)

       do iVertexOnCell = 1, nEdgesOnCell(iCell)

          iVertex = verticesOnCell(iVertexOnCell, iCell)

          call seaice_grid_rotation_forward(&
               normalVector3D(1), normalVector3D(2), normalVector3D(3), 
               xVertex(iVertex),  yVertex(iVertex),  zVertex(iVertex), &
               rotateCartesianGrid)

          call seaice_project_3D_vector_onto_local_2D(&
               normalVector2D, &
               normalVector3D, &
               xCellRotated, &
               yCellRotated, &
               zCellRotated)

          xLocal(iVertexOnCell,iCell) = normalVector2D(1)
          yLocal(iVertexOnCell,iCell) = normalVector2D(2)

       enddo ! iVertexOnCell

    enddo ! iCell

  end subroutine calc_local_coords_spherical!}}}

!-----------------------------------------------------------------------
! normal vectors
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_normal_vectors
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_normal_vectors(&
       mesh, &
       normalVectorPolygon, &
       normalVectorTriangle, &
       interiorVertex, &
       rotateCartesianGrid, &
       removeMetricTerms, &
       latCellRotated, &
       latVertexRotated)!{{{

    type(MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    real(kind=RKIND), dimension(:,:,:), intent(out) :: &
         normalVectorPolygon, & !< Output:
         normalVectorTriangle   !< Output:

    integer, dimension(:), intent(in) :: &
         interiorVertex !< Input:

    logical, intent(in) :: &
         rotateCartesianGrid, & !< Input:
         removeMetricTerms !< Input:

    real(kind=RKIND), dimension(:), intent(out) :: &
         latCellRotated, & !< Output:
         latVertexRotated  !< Output:

    call seaice_normal_vectors_polygon(&
         mesh, &
         normalVectorPolygon, &
         rotateCartesianGrid, &
         removeMetricTerms, &
         latCellRotated)

    call seaice_normal_vectors_triangle(&
         mesh, &
         normalVectorTriangle, &
         interiorVertex, &
         rotateCartesianGrid, &
         removeMetricTerms, &
         latVertexRotated)

  end subroutine seaice_normal_vectors!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_normal_vectors_polygon
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_normal_vectors_polygon(&
       mesh, &
       normalVectorPolygon, &
       rotateCartesianGrid, &
       removeMetricTerms, &
       latCellRotated)!{{{

    type(MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    real(kind=RKIND), dimension(:,:,:), intent(out) :: &
         normalVectorPolygon !< Output:

    logical, intent(in) :: &
         rotateCartesianGrid, & !< Input:
         removeMetricTerms !< Input:

    real(kind=RKIND), dimension(:), optional, intent(out) :: &
         latCellRotated !< Output:

    logical, pointer :: &
         on_a_sphere

    call MPAS_pool_get_config(mesh, "on_a_sphere", on_a_sphere)

    if (on_a_sphere) then
       call normal_vectors_spherical_polygon_metric(&
            mesh, rotateCartesianGrid, removeMetricTerms, normalVectorPo
    else
       call normal_vectors_planar_polygon(mesh, normalVectorPolygon)
       if (present(latCellRotated)) latCellRotated = 0.0_RKIND
    endif

  end subroutine seaice_normal_vectors_polygon!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_normal_vectors_triangle
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_normal_vectors_triangle(&
       mesh, &
       normalVectorTriangle, &
       interiorVertex, &
       rotateCartesianGrid, &
       removeMetricTerms, &
       latVertexRotated)!{{{

    type(MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    real(kind=RKIND), dimension(:,:,:), intent(out) :: &
         normalVectorTriangle !< Output:

    integer, dimension(:), intent(in) :: &
         interiorVertex !< Input:

    logical, intent(in) :: &
         rotateCartesianGrid, & !< Input:
         removeMetricTerms !< Input:

    real(kind=RKIND), dimension(:), optional, intent(out) :: &
         latVertexRotated !< Output:

    logical, pointer :: &
         on_a_sphere

    call MPAS_pool_get_config(mesh, "on_a_sphere", on_a_sphere)

    if (on_a_sphere) then
       call normal_vectors_spherical_triangle_metric(&
            mesh, rotateCartesianGrid, removeMetricTerms, normalVectorTr
    else
       call normal_vectors_planar_triangle(mesh, normalVectorTriangle, i
       if (present(latVertexRotated)) latVertexRotated = 0.0_RKIND
    endif

  end subroutine seaice_normal_vectors_triangle!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  normal_vectors_planar_polygon
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine normal_vectors_planar_polygon(&
       mesh, &
       normalVectorPolygon)!{{{

    type(MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    real(kind=RKIND), dimension(:,:,:), intent(out) :: &
         normalVectorPolygon !< Output:

    integer, pointer :: &
         nCells

    integer, dimension(:), pointer :: &
         nEdgesOnCell

    integer, dimension(:,:), pointer :: &
         edgesOnCell, &
         verticesOnEdge

    real(kind=RKIND), dimension(:), pointer :: &
         xVertex, &
         yVertex, &
         xCell, &
         yCell, &
         xEdge, &
         yEdge

    integer :: &
         iCell, &
         iEdgeOnCell, &
         iEdge, &
         iVertex1, &
         iVertex2

    real(kind=RKIND) :: &
         tx, &
         ty, &
         tmag, &
         nx, &
         ny

    ! init variables
    call MPAS_pool_get_dimension(mesh, "nCells", nCells)

    call MPAS_pool_get_array(mesh, "nEdgesOnCell", nEdgesOnCell)
    call MPAS_pool_get_array(mesh, "edgesOnCell", edgesOnCell)
    call MPAS_pool_get_array(mesh, "verticesOnEdge", verticesOnEdge)
    call MPAS_pool_get_array(mesh, "xVertex", xVertex)
    call MPAS_pool_get_array(mesh, "yVertex", yVertex)
    call MPAS_pool_get_array(mesh, "xCell", xCell)
    call MPAS_pool_get_array(mesh, "yCell", yCell)
    call MPAS_pool_get_array(mesh, "xEdge", xEdge)
    call MPAS_pool_get_array(mesh, "yEdge", yEdge)

    do iCell = 1, nCells

       do iEdgeOnCell = 1, nEdgesOnCell(iCell)

          iEdge = edgesOnCell(iEdgeOnCell,iCell)

          iVertex1 = verticesOnEdge(1,iEdge)
          iVertex2 = verticesOnEdge(2,iEdge)

          tx = xVertex(iVertex2) - xVertex(iVertex1)
          ty = yVertex(iVertex2) - yVertex(iVertex1)
          tmag = sqrt(tx**2 + ty**2)
          tx = tx / tmag
          ty = ty / tmag

          nx = xEdge(iEdge) - xCell(iCell)
          ny = yEdge(iEdge) - yCell(iCell)

          if ((nx * ty - ny * tx) < 0.0_RKIND) then
             tx = -tx
             ty = -ty
          endif

          normalVectorPolygon(1,iEdgeOnCell,iCell) =  ty
          normalVectorPolygon(2,iEdgeOnCell,iCell) = -tx

       enddo ! iEdgeOnCell

    enddo ! iCell

  end subroutine normal_vectors_planar_polygon!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  normal_vectors_planar_triangle
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine normal_vectors_planar_triangle(&
       mesh, &
       normalVectorTriangle, &
       interiorVertex)!{{{

    type(MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    real(kind=RKIND), dimension(:,:,:), intent(out) :: &
         normalVectorTriangle !< Output:

    integer, dimension(:), intent(in) :: &
         interiorVertex !< Input:

    integer, pointer :: &
         nVertices, &
         vertexDegree

    integer, dimension(:,:), pointer :: &
         edgesOnVertex

    real(kind=RKIND), dimension(:), pointer :: &
         xEdge, &
         yEdge, &
         xVertex, &
         yVertex

    integer :: &
         iVertex, &
         iVertexDegree, &
         iEdge

    real(kind=RKIND) :: &
         dx, dy

    ! init variables
    call MPAS_pool_get_dimension(mesh, "nVertices", nVertices)
    call MPAS_pool_get_dimension(mesh, "vertexDegree", vertexDegree)

    call MPAS_pool_get_array(mesh, "edgesOnVertex", edgesOnVertex)
    call MPAS_pool_get_array(mesh, "xEdge", xEdge)
    call MPAS_pool_get_array(mesh, "yEdge", yEdge)
    call MPAS_pool_get_array(mesh, "xVertex", xVertex)
    call MPAS_pool_get_array(mesh, "yVertex", yVertex)

    do iVertex = 1, nVertices

       normalVectorTriangle(:,:,iVertex) = 0.0_RKIND

       if (interiorVertex(iVertex) == 1) then

          do iVertexDegree = 1, vertexDegree

             iEdge = edgesOnVertex(iVertexDegree,iVertex)

             dx = xEdge(iEdge) - xVertex(iVertex)
             dy = yEdge(iEdge) - yVertex(iVertex)

             normalVectorTriangle(1,iVertexDegree,iVertex) = dx / sqrt(d
             normalVectorTriangle(2,iVertexDegree,iVertex) = dy / sqrt(d

          enddo ! iVertexDegree

       endif ! interiorVertex

    enddo ! iVertex

  end subroutine normal_vectors_planar_triangle!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  normal_vectors_spherical_polygon_metric
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine normal_vectors_spherical_polygon_metric(&
       mesh, &
       rotateCartesianGrid, &
       removeMetricTerms, &
       normalVectorPolygon, &
       latCellRotatedOut)!{{{

    type(MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    logical, intent(in) :: &
         rotateCartesianGrid, & !< Input:
         removeMetricTerms !< Input:

    real(kind=RKIND), dimension(:,:,:), intent(out) :: &
         normalVectorPolygon !< Output:

    real(kind=RKIND), dimension(:), optional, intent(out) :: &
         latCellRotatedOut !< Output:

    real(kind=RKIND), dimension(3) :: &
         cellCentreRotated, &
         cellCentreEquator, &
         edgeRotated, &
         vertexRotated1, &
         vertexRotated2, &
         edgeEquator, &
         vertexEquator1, &
         vertexEquator2, &
         vertexVector, &
         normalGreatCircle, &
         eastwardsVector

    real(kind=RKIND) :: &
         latCellRotated, &
         lonCellRotated, &
         normalGreatCircleNorm

    real(kind=RKIND), dimension(3,3) :: &
         yRotationMatrix, &
         zRotationMatrix

    integer, pointer :: &
         nCells

    integer, dimension(:), pointer :: &
         nEdgesOnCell

    integer, dimension(:,:), pointer :: &
         edgesOnCell, &
         verticesOnEdge, &
         cellsOnEdge

    real(kind=RKIND), pointer :: &
         sphere_radius

    real(kind=RKIND), dimension(:), pointer :: &
         xCell, &
         yCell, &
         zCell, &
         xEdge, &
         yEdge, &
         zEdge, &
         xVertex, &
         yVertex, &
         zVertex

    integer :: &
         iCell, &
         iEdgeOnCell, &
         iEdge, &
         iVertex1, &
         iVertex2

    ! init variables
    call MPAS_pool_get_dimension(mesh, "nCells", nCells)
    call MPAS_pool_get_config(mesh, "sphere_radius", sphere_radius)

    call MPAS_pool_get_array(mesh, "nEdgesOnCell", nEdgesOnCell)
    call MPAS_pool_get_array(mesh, "edgesOnCell", edgesOnCell)
    call MPAS_pool_get_array(mesh, "verticesOnEdge", verticesOnEdge)
    call MPAS_pool_get_array(mesh, "cellsOnEdge", cellsOnEdge)
    call MPAS_pool_get_array(mesh, "xCell", xCell)
    call MPAS_pool_get_array(mesh, "yCell", yCell)
    call MPAS_pool_get_array(mesh, "zCell", zCell)
    call MPAS_pool_get_array(mesh, "xEdge", xEdge)
    call MPAS_pool_get_array(mesh, "yEdge", yEdge)
    call MPAS_pool_get_array(mesh, "zEdge", zEdge)
    call MPAS_pool_get_array(mesh, "xVertex", xVertex)
    call MPAS_pool_get_array(mesh, "yVertex", yVertex)
    call MPAS_pool_get_array(mesh, "zVertex", zVertex)

    yRotationMatrix = 0.0_RKIND
    zRotationMatrix = 0.0_RKIND

    yRotationMatrix(2,2) = 1.0_RKIND
    zRotationMatrix(3,3) = 1.0_RKIND

    do iCell = 1, nCells

       ! rotate the cell centre to rotated geographical grid
       call seaice_grid_rotation_forward(&
            cellCentreRotated(1), cellCentreRotated(2), cellCentreRotate
            xCell(iCell),         yCell(iCell),         zCell(iCell), &
            rotateCartesianGrid)

       ! calculate lon and lat of the cell centre in the rotated coordin
       lonCellRotated = atan2(cellCentreRotated(2), cellCentreRotated(1)
       latCellRotated = asin(cellCentreRotated(3) / sphere_radius)

       ! rotate the cell centre onto the rotated equator
       if (removeMetricTerms) then
          yRotationMatrix(1,1) =  cos(latCellRotated)
          yRotationMatrix(1,3) =  sin(latCellRotated)
          yRotationMatrix(3,1) = -sin(latCellRotated)
          yRotationMatrix(3,3) =  cos(latCellRotated)

          zRotationMatrix(1,1) =  cos(-lonCellRotated)
          zRotationMatrix(1,2) = -sin(-lonCellRotated)
          zRotationMatrix(2,1) =  sin(-lonCellRotated)
          zRotationMatrix(2,2) =  cos(-lonCellRotated)
       else
          yRotationMatrix(1,1) = 1.0_RKIND
          yRotationMatrix(1,3) = 0.0_RKIND
          yRotationMatrix(3,1) = 0.0_RKIND
          yRotationMatrix(3,3) = 1.0_RKIND

          zRotationMatrix(1,1) = 1.0_RKIND
          zRotationMatrix(1,2) = 0.0_RKIND
          zRotationMatrix(2,1) = 0.0_RKIND
          zRotationMatrix(2,2) = 1.0_RKIND
       endif

       ! this should be (r, 0, 0)
       !cellCentreEquator = matmul(yRotationMatrix, matmul(zRotationMatr

       do iEdgeOnCell = 1, nEdgesOnCell(iCell)

          iEdge = edgesOnCell(iEdgeOnCell,iCell)

          ! vector in great circle plane
          iVertex1 = verticesOnEdge(1,iEdge)
          iVertex2 = verticesOnEdge(2,iEdge)

          ! perform grid rotations
          call seaice_grid_rotation_forward(&
               edgeRotated(1), edgeRotated(2), edgeRotated(3), &
               xEdge(iEdge),   yEdge(iEdge),   zEdge(iEdge), &
               rotateCartesianGrid)

          call seaice_grid_rotation_forward(&
               vertexRotated1(1), vertexRotated1(2), vertexRotated1(3), 
               xVertex(iVertex1), yVertex(iVertex1), zVertex(iVertex1), 
               rotateCartesianGrid)

          call seaice_grid_rotation_forward(&
               vertexRotated2(1), vertexRotated2(2), vertexRotated2(3), 
               xVertex(iVertex2), yVertex(iVertex2), zVertex(iVertex2), 
               rotateCartesianGrid)

          ! rotate to equator in new coords
          edgeEquator    = matmul(yRotationMatrix, matmul(zRotationMatri
          vertexEquator1 = matmul(yRotationMatrix, matmul(zRotationMatri
          vertexEquator2 = matmul(yRotationMatrix, matmul(zRotationMatri

          ! vector joining vertices
          vertexVector = vertexEquator2 - vertexEquator1

          ! form great circle plane normal vector
          call cross_product_3space(normalGreatCircle(1), normalGreatCir
                                    vertexVector(1),      vertexVector(2
                                    edgeEquator(1),       edgeEquator(2)

          if (iCell == cellsOnEdge(2,iEdge)) then
             normalGreatCircle = -1.0_RKIND * normalGreatCircle
          endif

          ! normalize normal vector
          normalGreatCircleNorm = sqrt(normalGreatCircle(1)**2 + normalG
          normalGreatCircle(1) = normalGreatCircle(1) / normalGreatCircl
          normalGreatCircle(2) = normalGreatCircle(2) / normalGreatCircl
          normalGreatCircle(3) = normalGreatCircle(3) / normalGreatCircl

          ! eastwards vector at edge
          eastwardsVector(1) = -edgeEquator(2)
          eastwardsVector(2) =  edgeEquator(1)
          eastwardsVector(3) = 0.0_RKIND
          eastwardsVector = eastwardsVector / &
                            sqrt(eastwardsVector(1)**2 + eastwardsVector

          call seaice_dot_product_3space(normalVectorPolygon(1,iEdgeOnCe
                                       normalGreatCircle(1), normalGreat
                                       eastwardsVector(1),   eastwardsVe

          normalVectorPolygon(2,iEdgeOnCell,iCell) = sign(1.0_RKIND,norm
               * sqrt(1.0_RKIND - max(min(normalVectorPolygon(1,iEdgeOnC

       enddo ! iEdgeOnCell

       if (present(latCellRotatedOut)) latCellRotatedOut(iCell) = latCel

    enddo ! iCell

  end subroutine normal_vectors_spherical_polygon_metric!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  normal_vectors_spherical_polygon
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine normal_vectors_spherical_polygon(&
       mesh, &
       rotateCartesianGrid, &
       normalVectorPolygon)!{{{

    type(MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    logical, intent(in) :: &
         rotateCartesianGrid !< Input:

    real(kind=RKIND), dimension(:,:,:), intent(out) :: &
         normalVectorPolygon !< Output:

    real(kind=RKIND), dimension(3) :: &
         normalGreatCircle, &
         eastwardsVector

    real(kind=RKIND) :: &
         xEdge0,   yEdge0,   zEdge0,   &
         xVertex1, yVertex1, zVertex1, &
         xVertex2, yVertex2, zVertex2

    real(kind=RKIND) :: &
         normalGreatCircleNorm

    integer, pointer :: &
         nCells

    integer, dimension(:), pointer :: &
         nEdgesOnCell

    integer, dimension(:,:), pointer :: &
         edgesOnCell, &
         verticesOnEdge, &
         cellsOnEdge

    real(kind=RKIND), dimension(:), pointer :: &
         xEdge, &
         yEdge, &
         zEdge, &
         xVertex, &
         yVertex, &
         zVertex

    integer :: &
         iCell, &
         iEdgeOnCell, &
         iEdge, &
         iVertex1, &
         iVertex2

    ! init variables
    call MPAS_pool_get_dimension(mesh, "nCells", nCells)

    call MPAS_pool_get_array(mesh, "nEdgesOnCell", nEdgesOnCell)
    call MPAS_pool_get_array(mesh, "verticesOnEdge", verticesOnEdge)
    call MPAS_pool_get_array(mesh, "cellsOnEdge", cellsOnEdge)
    call MPAS_pool_get_array(mesh, "xEdge", xEdge)
    call MPAS_pool_get_array(mesh, "yEdge", yEdge)
    call MPAS_pool_get_array(mesh, "zEdge", zEdge)
    call MPAS_pool_get_array(mesh, "xVertex", xVertex)
    call MPAS_pool_get_array(mesh, "yVertex", yVertex)
    call MPAS_pool_get_array(mesh, "zVertex", zVertex)

    do iCell = 1, nCells

       do iEdgeOnCell = 1, nEdgesOnCell(iCell)

          iEdge = edgesOnCell(iEdgeOnCell,iCell)

          ! vector in great circle plane
          iVertex1 = verticesOnEdge(1,iEdge)
          iVertex2 = verticesOnEdge(2,iEdge)

          ! perform grid rotations
          call seaice_grid_rotation_forward(&
               xEdge0,       yEdge0,       zEdge0, &
               xEdge(iEdge), yEdge(iEdge), zEdge(iEdge), &
               rotateCartesianGrid)

          call seaice_grid_rotation_forward(&
               xVertex1,          yVertex1,          zVertex1, &
               xVertex(iVertex1), yVertex(iVertex1), zVertex(iVertex1), 
               rotateCartesianGrid)

          call seaice_grid_rotation_forward(&
               xVertex2,          yVertex2,          zVertex2, &
               xVertex(iVertex2), yVertex(iVertex2), zVertex(iVertex2), 
               rotateCartesianGrid)

          ! form great circle plane normal vector
          call cross_product_3space(normalGreatCircle(1), normalGreatCir
                                    xVertex2 - xVertex1,  yVertex2 - yVe
                                    xEdge0,               yEdge0,       

          if (iCell == cellsOnEdge(2,iEdge)) then
             normalGreatCircle = -1.0_RKIND * normalGreatCircle
          endif

          ! normalize normal vector
          normalGreatCircleNorm = sqrt(normalGreatCircle(1)**2 + normalG
          normalGreatCircle(1) = normalGreatCircle(1) / normalGreatCircl
          normalGreatCircle(2) = normalGreatCircle(2) / normalGreatCircl
          normalGreatCircle(3) = normalGreatCircle(3) / normalGreatCircl

          ! eastwards vector at edge
          eastwardsVector(1) = -yEdge0
          eastwardsVector(2) =  xEdge0
          eastwardsVector(3) = 0.0_RKIND
          eastwardsVector = eastwardsVector / &
                            sqrt(eastwardsVector(1)**2 + eastwardsVector

          call seaice_dot_product_3space(normalVectorPolygon(1,iEdgeOnCe
                                       normalGreatCircle(1), normalGreat
                                       eastwardsVector(1),   eastwardsVe

          normalVectorPolygon(2,iEdgeOnCell,iCell) = sign(1.0_RKIND,norm
               * sqrt(1.0_RKIND - max(min(normalVectorPolygon(1,iEdgeOnC

       enddo ! iEdgeOnCell

    enddo ! iCell

  end subroutine normal_vectors_spherical_polygon!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  normal_vectors_spherical_triangle_metric
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine normal_vectors_spherical_triangle_metric(&
       mesh, &
       rotateCartesianGrid, &
       removeMetricTerms, &
       normalVectorTriangle, &
       interiorVertex, &
       latVertexRotatedOut)!{{{

    type(MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    logical, intent(in) :: &
         rotateCartesianGrid, & !< Input:
         removeMetricTerms !< Input:

    real(kind=RKIND), dimension(:,:,:), intent(out) :: &
         normalVectorTriangle !< Output:

    integer, dimension(:), intent(in) :: &
         interiorVertex !< Input:

    real(kind=RKIND), dimension(:), optional, intent(out) :: &
         latVertexRotatedOut !< Output:

    real(kind=RKIND), dimension(3) :: &
         vertexRotated, &
         vertexEquator, &
         edgeRotated, &
         cellRotated1, &
         cellRotated2, &
         edgeEquator, &
         cellEquator1, &
         cellEquator2, &
         cellVector, &
         normalGreatCircle, &
         eastwardsVector

    real(kind=RKIND) :: &
         latVertexRotated, &
         lonVertexRotated, &
         normalGreatCircleNorm

    real(kind=RKIND), dimension(3,3) :: &
         yRotationMatrix, &
         zRotationMatrix

    integer, pointer :: &
         nVerticesSolve, &
         vertexDegree

    integer, dimension(:,:), pointer :: &
         edgesOnVertex, &
         cellsOnEdge, &
         verticesOnEdge

    real(kind=RKIND), pointer :: &
         sphere_radius

    real(kind=RKIND), dimension(:), pointer :: &
         xVertex, &
         yVertex, &
         zVertex, &
         xEdge, &
         yEdge, &
         zEdge, &
         xCell, &
         yCell, &
         zCell

    integer :: &
         iVertex, &
         iVertexDegree, &
         iEdge, &
         iCell1, &
         iCell2

    yRotationMatrix = 0.0_RKIND
    zRotationMatrix = 0.0_RKIND

    yRotationMatrix(2,2) = 1.0_RKIND
    zRotationMatrix(3,3) = 1.0_RKIND

    ! init variables
    call MPAS_pool_get_dimension(mesh, "nVerticesSolve", nVerticesSolve)
    call MPAS_pool_get_dimension(mesh, "vertexDegree", vertexDegree)
    call MPAS_pool_get_config(mesh, "sphere_radius", sphere_radius)

    call MPAS_pool_get_array(mesh, "edgesOnVertex", edgesOnVertex)
    call MPAS_pool_get_array(mesh, "cellsOnEdge", cellsOnEdge)
    call MPAS_pool_get_array(mesh, "verticesOnEdge", verticesOnEdge)
    call MPAS_pool_get_array(mesh, "xVertex", xVertex)
    call MPAS_pool_get_array(mesh, "yVertex", yVertex)
    call MPAS_pool_get_array(mesh, "zVertex", zVertex)
    call MPAS_pool_get_array(mesh, "xEdge", xEdge)
    call MPAS_pool_get_array(mesh, "yEdge", yEdge)
    call MPAS_pool_get_array(mesh, "zEdge", zEdge)
    call MPAS_pool_get_array(mesh, "xCell", xCell)
    call MPAS_pool_get_array(mesh, "yCell", yCell)
    call MPAS_pool_get_array(mesh, "zCell", zCell)

    do iVertex = 1, nVerticesSolve

       normalVectorTriangle(:,:,iVertex) = 0.0_RKIND

       if (present(latVertexRotatedOut)) latVertexRotatedOut(iVertex) = 

       if (interiorVertex(iVertex) == 1) then

          ! rotate the cell centre to rotated geographical grid
          call seaice_grid_rotation_forward(&
               vertexRotated(1), vertexRotated(2), vertexRotated(3), &
               xVertex(iVertex), yVertex(iVertex), zVertex(iVertex), &
               rotateCartesianGrid)

          ! calculate lon and lat of the cell centre in the rotated coor
          lonVertexRotated = atan2(vertexRotated(2), vertexRotated(1))
          latVertexRotated = asin(vertexRotated(3) / sphere_radius)

          ! rotate the cell centre onto the rotated equator
          if (removeMetricTerms) then
             yRotationMatrix(1,1) =  cos(latVertexRotated)
             yRotationMatrix(1,3) =  sin(latVertexRotated)
             yRotationMatrix(3,1) = -sin(latVertexRotated)
             yRotationMatrix(3,3) =  cos(latVertexRotated)

             zRotationMatrix(1,1) =  cos(-lonVertexRotated)
             zRotationMatrix(1,2) = -sin(-lonVertexRotated)
             zRotationMatrix(2,1) =  sin(-lonVertexRotated)
             zRotationMatrix(2,2) =  cos(-lonVertexRotated)
          else
             yRotationMatrix(1,1) = 1.0_RKIND
             yRotationMatrix(1,3) = 0.0_RKIND
             yRotationMatrix(3,1) = 0.0_RKIND
             yRotationMatrix(3,3) = 1.0_RKIND

             zRotationMatrix(1,1) = 1.0_RKIND
             zRotationMatrix(1,2) = 0.0_RKIND
             zRotationMatrix(2,1) = 0.0_RKIND
             zRotationMatrix(2,2) = 1.0_RKIND
          endif

          ! this should be (r, 0, 0)
          !vertexEquator = matmul(yRotationMatrix, matmul(zRotationMatri

          do iVertexDegree = 1, vertexDegree

             iEdge = edgesOnVertex(iVertexDegree,iVertex)

             ! vector in great circle plane
             iCell1 = cellsOnEdge(1,iEdge)
             iCell2 = cellsOnEdge(2,iEdge)

             ! perform grid rotations
             call seaice_grid_rotation_forward(&
                  edgeRotated(1), edgeRotated(2), edgeRotated(3), &
                  xEdge(iEdge),   yEdge(iEdge),   zEdge(iEdge), &
                  rotateCartesianGrid)

             call seaice_grid_rotation_forward(&
                  cellRotated1(1), cellRotated1(2), cellRotated1(3), &
                  xCell(iCell1),   yCell(iCell1),   zCell(iCell1), &
                  rotateCartesianGrid)

             call seaice_grid_rotation_forward(&
                  cellRotated2(1), cellRotated2(2), cellRotated2(3), &
                  xCell(iCell2),   yCell(iCell2),   zCell(iCell2), &
                  rotateCartesianGrid)

             ! rotate to equator in new coords
             edgeEquator  = matmul(yRotationMatrix, matmul(zRotationMatr
             cellEquator1 = matmul(yRotationMatrix, matmul(zRotationMatr
             cellEquator2 = matmul(yRotationMatrix, matmul(zRotationMatr

             ! vector joining vertices
             cellVector = cellEquator2 - cellEquator1

             ! form great circle plane normal vector
             call cross_product_3space(normalGreatCircle(1), normalGreat
                                       cellVector(1),        cellVector(
                                       edgeEquator(1),       edgeEquator

             if (iVertex == verticesOnEdge(1,iEdge)) then
                normalGreatCircle = -1.0_RKIND * normalGreatCircle
             endif

             ! normalize normal vector
             normalGreatCircleNorm = sqrt(normalGreatCircle(1)**2 + norm
             normalGreatCircle(1) = normalGreatCircle(1) / normalGreatCi
             normalGreatCircle(2) = normalGreatCircle(2) / normalGreatCi
             normalGreatCircle(3) = normalGreatCircle(3) / normalGreatCi

             ! eastwards vector at edge
             eastwardsVector(1) = -edgeEquator(2)
             eastwardsVector(2) =  edgeEquator(1)
             eastwardsVector(3) = 0.0_RKIND
             eastwardsVector = eastwardsVector / &
                               sqrt(eastwardsVector(1)**2 + eastwardsVec

             call seaice_dot_product_3space(normalVectorTriangle(1,iVert
                                          normalGreatCircle(1), normalGr
                                          eastwardsVector(1),   eastward

             normalVectorTriangle(2,iVertexDegree,iVertex) = sign(1.0_RK
                  * sqrt(1.0_RKIND - max(min(normalVectorTriangle(1,iVer

          enddo ! iVertexDegree

          if (present(latVertexRotatedOut)) latVertexRotatedOut(iVertex)

       endif ! interiorVertex

    enddo ! iVertex

  end subroutine normal_vectors_spherical_triangle_metric!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  normal_vectors_spherical_triangle
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine normal_vectors_spherical_triangle(&
       mesh, &
       rotateCartesianGrid, &
       normalVectorTriangle, &
       interiorVertex)!{{{

    type(MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    logical, intent(in) :: &
         rotateCartesianGrid !< Input:

    real(kind=RKIND), dimension(:,:,:), intent(out) :: &
         normalVectorTriangle !< Output:

    integer, dimension(:), intent(in) :: &
         interiorVertex !< Input:

    real(kind=RKIND), dimension(3) :: &
         normalGreatCircle, &
         eastwardsVector

    real(kind=RKIND) :: &
         xEdge0, yEdge0, zEdge0,  &
         xCell1, yCell1, zCell1, &
         xCell2, yCell2, zCell2

    integer, pointer :: &
         nVertices, &
         vertexDegree

    integer, dimension(:,:), pointer :: &
         edgesOnVertex, &
         cellsOnEdge, &
         verticesOnEdge

    real(kind=RKIND), dimension(:), pointer :: &
         xCell, &
         yCell, &
         zCell, &
         xEdge, &
         yEdge, &
         zEdge

    integer :: &
         iVertex, &
         iVertexDegree, &
         iEdge, &
         iCell1, &
         iCell2

    ! init variables
    call MPAS_pool_get_dimension(mesh, "nVertices", nVertices)
    call MPAS_pool_get_dimension(mesh, "vertexDegree", vertexDegree)

    call MPAS_pool_get_array(mesh, "edgesOnVertex", edgesOnVertex)
    call MPAS_pool_get_array(mesh, "cellsOnEdge", cellsOnEdge)
    call MPAS_pool_get_array(mesh, "verticesOnEdge", verticesOnEdge)
    call MPAS_pool_get_array(mesh, "xCell", xCell)
    call MPAS_pool_get_array(mesh, "yCell", yCell)
    call MPAS_pool_get_array(mesh, "zCell", zCell)
    call MPAS_pool_get_array(mesh, "xEdge", xEdge)
    call MPAS_pool_get_array(mesh, "yEdge", yEdge)
    call MPAS_pool_get_array(mesh, "zEdge", zEdge)

    do iVertex = 1, nVertices

       normalVectorTriangle(:,:,iVertex) = 0.0_RKIND

       if (interiorVertex(iVertex) == 1) then

          do iVertexDegree = 1, vertexDegree

             iEdge = edgesOnVertex(iVertexDegree,iVertex)

             ! vector in great circle plane
             iCell1 = cellsOnEdge(1,iEdge)
             iCell2 = cellsOnEdge(2,iEdge)

             ! perform grid rotations
             call seaice_grid_rotation_forward(&
                  xEdge0,       yEdge0,       zEdge0, &
                  xEdge(iEdge), yEdge(iEdge), zEdge(iEdge), &
                  rotateCartesianGrid)

             call seaice_grid_rotation_forward(&
                  xCell1,        yCell1,        zCell1, &
                  xCell(iCell1), yCell(iCell1), zCell(iCell1), &
                  rotateCartesianGrid)

             call seaice_grid_rotation_forward(&
                  xCell2,        yCell2,        zCell2, &
                  xCell(iCell2), yCell(iCell2), zCell(iCell2), &
                  rotateCartesianGrid)

             ! form great circle plane normal vector
             call cross_product_3space(normalGreatCircle(1), normalGreat
                                       xCell2 - xCell1,      yCell2 - yC
                                       xEdge0,               yEdge0,    

             if (iVertex == verticesOnEdge(2,iEdge)) then
                normalGreatCircle = -1.0_RKIND * normalGreatCircle
             endif

             ! eastwards vector at edge
             eastwardsVector(1) = -yEdge0
             eastwardsVector(2) =  xEdge0
             eastwardsVector(3) = 0.0_RKIND
             eastwardsVector = eastwardsVector / &
                               sqrt(eastwardsVector(1)**2 + eastwardsVec

             call seaice_dot_product_3space(normalVectorTriangle(1,iVert
                                          normalGreatCircle(1), normalGr
                                          eastwardsVector(1),   eastward

             normalVectorTriangle(2,iVertexDegree,iVertex) = sign(1.0_RK
                  * sqrt(1.0_RKIND - min(normalVectorTriangle(1,iVertexD

          enddo ! iVertexDegree

       endif ! interiorVertex

    enddo ! iVertex

  end subroutine normal_vectors_spherical_triangle!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_dot_product_3space
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_dot_product_3space(dot, x1, y1, z1, x2, y2, z2)!{{{

    real(kind=RKIND), intent(out) :: &
         dot !< Output:

    real(kind=RKIND), intent(in) :: &
         x1, y1, z1, & !< Input:
         x2, y2, z2    !< Input:

    dot = x1 * x2 + y1 * y2 + z1 * z2

  end subroutine seaice_dot_product_3space!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  cross_product_3space
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine cross_product_3space(cp1, cp2, cp3, x1, y1, z1, x2, y2, z2)

    real(kind=RKIND), intent(out) :: &
         cp1, cp2, cp3 !< Output:

    real(kind=RKIND), intent(in) :: &
         x1, y1, z1, & !< Input:
         x2, y2, z2    !< Input:

    cp1 = y1 * z2 - z1 * y2
    cp2 = z1 * x2 - x1 * z2
    cp3 = x1 * y2 - y1 * x2

  end subroutine cross_product_3space!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  normal_vectors_spherical_polygon_2
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine normal_vectors_spherical_polygon_2(&
       mesh, &
       rotateCartesianGrid, &
       normalVectorPolygon, &
       latCellRotated)!{{{

    type(MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    logical, intent(in) :: &
         rotateCartesianGrid !< Input:

    real(kind=RKIND), dimension(:,:,:), intent(out) :: &
         normalVectorPolygon !< Output: TWO maxEdges nCells

    real(kind=RKIND), dimension(:), intent(out) :: &
         latCellRotated !< Output:

    integer :: &
         iCell, &
         iEdgeOnCell, &
         iCell2, &
         iEdge

    real(kind=RKIND), dimension(3) :: &
         normalVector3D, &
         unitVectorEast, &
         unitVectorNorth

    real(kind=RKIND) :: &
         xCell0, yCell0, zCell0, &
         xCell2, yCell2, zCell2, &
         xEdge,  yEdge,  zEdge, &
         vectorMagnitude

    integer, pointer :: &
         nCells

    integer, dimension(:), pointer :: &
         nEdgesOnCell

    real(kind=RKIND), pointer :: &
         sphere_radius

    real(kind=RKIND), dimension(:), pointer :: &
         xCell, &
         yCell, &
         zCell

    ! init variables
    call MPAS_pool_get_dimension(mesh, "nCells", nCells)
    call MPAS_pool_get_config(mesh, "sphere_radius", sphere_radius)

    call MPAS_pool_get_array(mesh, "nEdgesOnCell", nEdgesOnCell)
    call MPAS_pool_get_array(mesh, "xCell", xCell)
    call MPAS_pool_get_array(mesh, "yCell", yCell)
    call MPAS_pool_get_array(mesh, "zCell", zCell)

    ! loop over all cells
    do iCell = 1, nCells

       ! get rotated three space positions
       call seaice_grid_rotation_forward(&
            xCell0,       yCell0,       zCell0, &
            xCell(iCell), yCell(iCell), zCell(iCell), &
            rotateCartesianGrid)

       ! get the rotated latitude
       latCellRotated(iCell) = asin(zCell0 / sphere_radius)

       ! loop over edges of cell
       do iEdgeOnCell = 1, nEdgesOnCell(iCell)

          ! get the polygon side normal unit vector
          call get_polygon_side_normal_3D_vector(&
               mesh, iCell, iEdgeOnCell, xCell0, yCell0, zCell0, rotateC

          ! project the 3D vector onto the local 2D plane
          call seaice_project_3D_vector_onto_local_2D(&
               normalVectorPolygon(:,iEdgeOnCell,iCell), normalVector3D,

          ! normalize the projected vector
          vectorMagnitude = sqrt(normalVectorPolygon(1,iEdgeOnCell,iCell
          normalVectorPolygon(1,iEdgeOnCell,iCell) = normalVectorPolygon
          normalVectorPolygon(2,iEdgeOnCell,iCell) = normalVectorPolygon

       enddo ! iEdgeOnCell

    enddo ! iCell

  end subroutine normal_vectors_spherical_polygon_2!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  normal_vectors_spherical_triangle_2
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine normal_vectors_spherical_triangle_2(&
       mesh, &
       rotateCartesianGrid, &
       normalVectorTriangle, &
       latVertexRotated, &
       interiorVertex)!{{{

    type(MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    logical, intent(in) :: &
         rotateCartesianGrid !< Input:

    real(kind=RKIND), dimension(:,:,:), intent(out) :: &
         normalVectorTriangle !< Output: TWO vertexDegree nVertices

    real(kind=RKIND), dimension(:), intent(out) :: &
         latVertexRotated !< Output:

    integer, dimension(:), intent(in) :: &
         interiorVertex !< Input:

    integer :: &
         iVertex, &
         iVertexDegree

    real(kind=RKIND), dimension(3) :: &
         normalVector3D

    real(kind=RKIND) :: &
         xVertex0, yVertex0, zVertex0, &
         vectorMagnitude

    integer, pointer :: &
         nVertices, &
         vertexDegree

    real(kind=RKIND), pointer :: &
         sphere_radius

    real(kind=RKIND), dimension(:), pointer :: &
         xVertex, &
         yVertex, &
         zVertex

    ! init variables
    call MPAS_pool_get_dimension(mesh, "nVertices", nVertices)
    call MPAS_pool_get_dimension(mesh, "vertexDegree", vertexDegree)
    call MPAS_pool_get_config(mesh, "sphere_radius", sphere_radius)

    call MPAS_pool_get_array(mesh, "xVertex", xVertex)
    call MPAS_pool_get_array(mesh, "yVertex", yVertex)
    call MPAS_pool_get_array(mesh, "zVertex", zVertex)

    ! loop over interior vertices
    do iVertex = 1, nVertices

       normalVectorTriangle(:,:,iVertex) = 0.0_RKIND

       if (interiorVertex(iVertex) == 1) then

          ! get rotated three space positions
          call seaice_grid_rotation_forward(&
               xVertex0,         yVertex0,         zVertex0, &
               xVertex(iVertex), yVertex(iVertex), zVertex(iVertex), &
               rotateCartesianGrid)

          ! get the rotated latitude
          latVertexRotated(iVertex) = asin(zVertex0 / sphere_radius)

          ! loop over edges of triangle
          do iVertexDegree = 1, vertexDegree

             ! get the triangle side normal unit vector
             call get_triangle_side_normal_3D_vector(&
                  mesh, iVertex, iVertexDegree, xVertex0, yVertex0, zVer

             ! project the 3D vector onto the local 2D plane
             call seaice_project_3D_vector_onto_local_2D(&
                  normalVectorTriangle(:,iVertexDegree,iVertex), normalV

             ! normalize the projected vector
             vectorMagnitude = sqrt(normalVectorTriangle(&
                  1,iVertexDegree,iVertex)**2 + normalVectorTriangle(2,i
             normalVectorTriangle(1,iVertexDegree,iVertex) = normalVecto
             normalVectorTriangle(2,iVertexDegree,iVertex) = normalVecto

          enddo ! iVertexDegree

       end if ! interiorVertex

    enddo ! iVertex

  end subroutine normal_vectors_spherical_triangle_2!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_project_3D_vector_onto_local_2D
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_project_3D_vector_onto_local_2D(&
       normalVector2D, &
       normalVector3D, &
       xPoint, &
       yPoint, &
       zPoint)!{{{

    real(kind=RKIND), dimension(2), intent(out) :: &
         normalVector2D !< Output:

    real(kind=RKIND), dimension(3), intent(in) :: &
         normalVector3D !< Input:

    real(kind=RKIND), intent(in) :: &
         xPoint, & !< Input:
         yPoint, & !< Input:
         zPoint    !< Input:

    real(kind=RKIND), dimension(3) :: &
         unitVectorEast, &
         unitVectorNorth

    ! calculate the local eastern and northern unit vectors at the point
    call local_eastern_and_northern_unit_vectors(&
         xPoint, yPoint, zPoint, &
         unitVectorEast, &
         unitVectorNorth)

    ! project normal 3D vector onto U 2D direction - eastwards
    call seaice_dot_product_3space(&
         normalVector2D(1), &
         normalVector3D(1), normalVector3D(2), normalVector3D(3), &
         unitVectorEast(1), unitVectorEast(2), unitVectorEast(3))

    ! project normal 3D vector onto V 2D direction - northwards
    call seaice_dot_product_3space(&
         normalVector2D(2), &
         normalVector3D(1),  normalVector3D(2),  normalVector3D(3), &
         unitVectorNorth(1), unitVectorNorth(2), unitVectorNorth(3))

  end subroutine seaice_project_3D_vector_onto_local_2D!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_polygon_side_normal_3D_vector
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine get_polygon_side_normal_3D_vector(&
       mesh, &
       iCell, &
       iEdgeOnCell, &
       xCell0, &
       yCell0, &
       zCell0, &
       rotateCartesianGrid, &
       normalVector3D)!{{{

    type(MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    integer, intent(in) :: &
         iCell, &    !< Input:
         iEdgeOnCell !< Input:

    real(kind=RKIND), intent(in) :: &
         xCell0, & !< Input:
         yCell0, & !< Input:
         zCell0    !< Input:

    logical, intent(in) :: &
         rotateCartesianGrid !< Input:

    real(kind=RKIND), dimension(3), intent(out) :: &
         normalVector3D !< Output:

    integer :: &
         iCell2, &
         iEdge

    real(kind=RKIND) :: &
         xCell2, yCell2, zCell2, &
         xEdge0, yEdge0, zEdge0

    integer, pointer :: &
         nCells

    integer, dimension(:,:), pointer :: &
         cellsOnCell, &
         edgesOnCell

    real(kind=RKIND), dimension(:), pointer :: &
         xCell, &
         yCell, &
         zCell, &
         xEdge, &
         yEdge, &
         zEdge

    ! init variables
    call MPAS_pool_get_dimension(mesh, "nCells", nCells)

    call MPAS_pool_get_array(mesh, "cellsOnCell", cellsOnCell)
    call MPAS_pool_get_array(mesh, "edgesOnCell", edgesOnCell)
    call MPAS_pool_get_array(mesh, "xCell", xCell)
    call MPAS_pool_get_array(mesh, "yCell", yCell)
    call MPAS_pool_get_array(mesh, "zCell", zCell)
    call MPAS_pool_get_array(mesh, "xEdge", xEdge)
    call MPAS_pool_get_array(mesh, "yEdge", yEdge)
    call MPAS_pool_get_array(mesh, "zEdge", zEdge)

    ! get cell other side of edge
    iCell2 = cellsOnCell(iEdgeOnCell, iCell)

    ! check if opposite cell exists
    if (iCell2 <= nCells) then

       ! interior

       ! get rotated three space positions
       call seaice_grid_rotation_forward(&
            xCell2,        yCell2,        zCell2, &
            xCell(iCell2), yCell(iCell2), zCell(iCell2), &
            rotateCartesianGrid)

       normalVector3D(1) = xCell2 - xCell0
       normalVector3D(2) = yCell2 - yCell0
       normalVector3D(3) = zCell2 - zCell0

    else

       ! at domain edge

       iEdge = edgesOnCell(iEdgeOnCell, iCell)

       ! get rotated three space positions
       call seaice_grid_rotation_forward(&
            xEdge0,       yEdge0,       zEdge0, &
            xEdge(iEdge), yEdge(iEdge), zEdge(iEdge), &
            rotateCartesianGrid)

       normalVector3D(1) = xEdge0 - xCell0
       normalVector3D(2) = yEdge0 - yCell0
       normalVector3D(3) = zEdge0 - zCell0

    endif

  end subroutine get_polygon_side_normal_3D_vector!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_triangle_side_normal_3D_vector
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine get_triangle_side_normal_3D_vector(&
       mesh, &
       iVertex, &
       iVertexDegree, &
       xVertex0, &
       yVertex0, &
       zVertex0, &
       rotateCartesianGrid, &
       normalVector3D)!{{{

    type(MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    integer, intent(in) :: &
         iVertex, &    !< Input:
         iVertexDegree !< Input:

    real(kind=RKIND), intent(in) :: &
         xVertex0, & !< Input:
         yVertex0, & !< Input:
         zVertex0    !< Input:

    logical, intent(in) :: &
         rotateCartesianGrid !< Input:

    real(kind=RKIND), dimension(3), intent(out) :: &
         normalVector3D !< Output:

    integer :: &
         iEdge, &
         iVertexOnEdge, &
         iVertex2

    real(kind=RKIND) :: &
         xVertex2, yVertex2, zVertex2

    integer, dimension(:,:), pointer :: &
         edgesOnVertex, &
         verticesOnEdge

    real(kind=RKIND), dimension(:), pointer :: &
         xVertex, &
         yVertex, &
         zVertex

    ! init variables
    call MPAS_pool_get_array(mesh, "edgesOnVertex", edgesOnVertex)
    call MPAS_pool_get_array(mesh, "verticesOnEdge", verticesOnEdge)
    call MPAS_pool_get_array(mesh, "xVertex", xVertex)
    call MPAS_pool_get_array(mesh, "yVertex", yVertex)
    call MPAS_pool_get_array(mesh, "zVertex", zVertex)

    ! get vertex other side of edge
    iEdge = edgesOnVertex(iVertexDegree, iVertex)

    do iVertexOnEdge = 1, 2
       iVertex2 = verticesOnEdge(iVertexOnEdge, iEdge)
       if (iVertex2 /= iVertex) exit
    enddo ! iVertexOnEdge

    ! get rotated three space positions
    call seaice_grid_rotation_forward(&
         xVertex2,          yVertex2,          zVertex2, &
         xVertex(iVertex2), yVertex(iVertex2), zVertex(iVertex2), &
         rotateCartesianGrid)

    normalVector3D(1) = xVertex2 - xVertex0
    normalVector3D(2) = yVertex2 - yVertex0
    normalVector3D(3) = zVertex2 - zVertex0

  end subroutine get_triangle_side_normal_3D_vector!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  local_eastern_and_northern_unit_vectors
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine local_eastern_and_northern_unit_vectors(&
       xPoint, &
       yPoint, &
       zPoint, &
       unitVectorEast, &
       unitVectorNorth)!{{{

    real(kind=RKIND), intent(in) :: &
         xPoint, & !< Input:
         yPoint, & !< Input:
         zPoint    !< Input:

    real(kind=RKIND), dimension(3), intent(out) :: &
         unitVectorEast, & !< Output:
         unitVectorNorth   !< Output:

    real(kind=RKIND) :: &
         vectorMagnitude

    ! determine unit vector at cell centre pointing in U directions - lo
    unitVectorEast(1) = -yPoint
    unitVectorEast(2) =  xPoint
    unitVectorEast(3) =  0.0_RKIND

    vectorMagnitude = sqrt(unitVectorEast(1)**2 + unitVectorEast(2)**2 +

    unitVectorEast(1) = unitVectorEast(1) / vectorMagnitude
    unitVectorEast(2) = unitVectorEast(2) / vectorMagnitude
    unitVectorEast(3) = unitVectorEast(3) / vectorMagnitude

    ! determine unit vector at cell centre pointing in V directions - lo
    if (zPoint /= 0.0_RKIND) then

       unitVectorNorth(1) = -xPoint
       unitVectorNorth(2) = -yPoint
       unitVectorNorth(3) = (xPoint**2 + yPoint**2) / zPoint

       vectorMagnitude = sqrt(unitVectorNorth(1)**2 + unitVectorNorth(2)

       unitVectorNorth(1) = unitVectorNorth(1) / vectorMagnitude
       unitVectorNorth(2) = unitVectorNorth(2) / vectorMagnitude
       unitVectorNorth(3) = unitVectorNorth(3) / vectorMagnitude

       if (zPoint < 0.0_RKIND) then

          ! have calculated due south vector if in southern hemisphere
          unitVectorNorth(1) = -unitVectorNorth(1)
          unitVectorNorth(2) = -unitVectorNorth(2)
          unitVectorNorth(3) = -unitVectorNorth(3)

       endif

    else

       unitVectorNorth(1) = 0.0_RKIND
       unitVectorNorth(2) = 0.0_RKIND
       unitVectorNorth(3) = 1.0_RKIND

    endif

  end subroutine local_eastern_and_northern_unit_vectors!}}}

!-----------------------------------------------------------------------
! rotated lat-lon grid
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_grid_rotation_forward
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_grid_rotation_forward(xp, yp, zp, x, y, z, rotateCar

    ! rotate xyz coordinates from geographical grid to rotated grid with

    real(kind=RKIND), intent(out) :: &
         xp, & !< Output: x position of point on rotated grid
         yp, & !< Output: y position of point on rotated grid
         zp    !< Output: z position of point on rotated grid

    real(kind=RKIND), intent(in) :: &
         x,  & !< Input: x position of point on geographical grid
         y,  & !< Input: y position of point on geographical grid
         z     !< Input: z position of point on geographical grid

    logical, intent(in) :: &
         rotateCartesianGrid

    if (rotateCartesianGrid) then

       xp = -z
       yp = y
       zp = x

    else

       xp = x
       yp = y
       zp = z

    endif

  end subroutine seaice_grid_rotation_forward!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  grid_rotation_backward
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine grid_rotation_backward(x, y, z, xp, yp, zp, rotateCartesian

    ! rotate xyz coordinates from rotated grid with poles on real equato

    real(kind=RKIND), intent(out) :: &
         x,  & !< Output: x position of point on geographical grid
         y,  & !< Output: y position of point on geographical grid
         z     !< Output: z position of point on geographical grid

    real(kind=RKIND), intent(in) :: &
         xp, & !< Input: x position of point on rotated grid
         yp, & !< Input: y position of point on rotated grid
         zp    !< Input: z position of point on rotated grid

    logical, intent(in) :: &
         rotateCartesianGrid

    if (rotateCartesianGrid) then

       x = zp
       y = yp
       z = -xp

    else

       x = xp
       y = yp
       z = zp

    endif

  end subroutine grid_rotation_backward!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  xyz_vector_rotation_forward
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine xyz_vector_rotation_forward(vxp, vyp, vzp, vx, vy, vz, rota

    ! rotate a xyz vector from geographical grid to rotated grid with po

    real(kind=RKIND), intent(out) :: &
         vxp, & !< Output: x component of velocity vector on rotated gri
         vyp, & !< Output: y component of velocity vector on rotated gri
         vzp    !< Output: z component of velocity vector on rotated gri

    real(kind=RKIND), intent(in) :: &
         vx,  & !< Input: x component of velocity vector on geographical
         vy,  & !< Input: y component of velocity vector on geographical
         vz     !< Input: z component of velocity vector on geographical

    logical, intent(in) :: &
         rotateCartesianGrid

    if (rotateCartesianGrid) then

       vxp = -vz
       vyp =  vy
       vzp =  vx

    else

       vxp = vx
       vyp = vy
       vzp = vz

    endif

  end subroutine xyz_vector_rotation_forward!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  xyz_vector_rotation_backward
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine xyz_vector_rotation_backward(vx, vy, vz, vxp, vyp, vzp, rot

    ! rotate xyz vector from rotated grid with poles on real equator to 

    real(kind=RKIND), intent(out) :: &
         vx,  & !< Output: x component of velocity vector on geographica
         vy,  & !< Output: y component of velocity vector on geographica
         vz     !< Output: z component of velocity vector on geographica

    real(kind=RKIND), intent(in) :: &
         vxp, & !< Input: x component of velocity vector on rotated grid
         vyp, & !< Input: y component of velocity vector on rotated grid
         vzp    !< Input: z component of velocity vector on rotated grid

    logical, intent(in) :: &
         rotateCartesianGrid

    if (rotateCartesianGrid) then

       vx =  vzp
       vy =  vyp
       vz = -vxp

    else

       vx = vxp
       vy = vyp
       vz = vzp

    endif

  end subroutine xyz_vector_rotation_backward!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_latlon_vector_rotation_forward
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_latlon_vector_rotation_forward(up, vp, u, v, lat, lo

    ! rotate a latlon vector from geographical grid to rotated grid with

    real(kind=RKIND), intent(out) :: &
         up,   & !< Output: u component of velocity in rotated grid
         vp      !< Output: v component of velocity in rotated grid

    real(kind=RKIND), intent(in) :: &
         u,    & !< Input: u component of velocity on geographical grid
         v,    & !< Input: v component of velocity on geographical grid
         lat,  & !< Input: latitude of point on geographical grid
         lon,  & !< Input: longitude of point on geographical grid
         x,    & !< Input: x position of point on geographical grid
         y,    & !< Input: y position of point on geographical grid
         z,    & !< Input: z position of point on geographical grid
         r       !< Input: radius of the earth

    logical, intent(in) :: &
         rotateCartesianGrid !< Input:

    real(kind=RKIND) :: &
         xp,   & ! x position of point on rotated grid
         yp,   & ! y position of point on rotated grid
         zp,   & ! z position of point on rotated grid
         latp, & ! latitude of point on rotated grid
         lonp, & ! longitude of point on rotated grid
         vx,   & ! x component of velocity vector on geographical grid
         vy,   & ! y component of velocity vector on geographical grid
         vz,   & ! z component of velocity vector on geographical grid
         vxp,  & ! x component of velocity vector on rotated grid
         vyp,  & ! y component of velocity vector on rotated grid
         vzp     ! z component of velocity vector on rotated grid

    ! perform rotation of the point from geographical grid to rotated gr
    call seaice_grid_rotation_forward(xp, yp, zp, x, y, z, rotateCartesi

    ! calculate latitude and longitude of the point in the rotated grid
    call seaice_latlon_from_xyz(latp, lonp, xp, yp, zp, r)

    ! convert lat lon vector to xyz vector on gegraphical grid
    call latlon_vector_to_xyz_vector(vx, vy, vz, u, v, lat, lon)

    ! perform rotation of geographical xyz vector to rotated grid
    call xyz_vector_rotation_forward(vxp, vyp, vzp, vx, vy, vz, rotateCa

    ! convert xyz vector to lat lon vector on rotated grid
    call xyz_vector_to_latlon_vector(up, vp, vxp, vyp, vzp, latp, lonp)

  end subroutine seaice_latlon_vector_rotation_forward!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_latlon_vector_rotation_backward
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_latlon_vector_rotation_backward(u, v, up, vp, lat, l

    ! rotate latlon vector from rotated grid with poles on real equator 

    real(kind=RKIND), intent(out) :: &
         u,    & !< Output: u component of velocity on geographical grid
         v       !< Output: v component of velocity on geographical grid

    real(kind=RKIND), intent(in) :: &
         up,   & !< Input: u component of velocity in rotated grid
         vp,   & !< Input: v component of velocity in rotated grid
         lat,  & !< Input: latitude of point on geographical grid
         lon,  & !< Input: longitude of point on geographical grid
         x,    & !< Input: x position of point on geographical grid
         y,    & !< Input: y position of point on geographical grid
         z,    & !< Input: z position of point on geographical grid
         r       !< Input: radius of the earth

    logical, intent(in) :: &
         rotateCartesianGrid !< Input:

    real(kind=RKIND) :: &
         xp,   & ! x position of point on rotated grid
         yp,   & ! y position of point on rotated grid
         zp,   & ! z position of point on rotated grid
         latp, & ! latitude of point on rotated grid
         lonp, & ! longitude of point on rotated grid
         vx,   & ! x component of velocity vector on geographical grid
         vy,   & ! y component of velocity vector on geographical grid
         vz,   & ! z component of velocity vector on geographical grid
         vxp,  & ! x component of velocity vector on rotated grid
         vyp,  & ! y component of velocity vector on rotated grid
         vzp     ! z component of velocity vector on rotated grid

    ! perform rotation of the point from geographical grid to rotated gr
    call seaice_grid_rotation_forward(xp, yp, zp, x, y, z, rotateCartesi

    ! calculate latitude and longitude of the point in the rotated grid
    call seaice_latlon_from_xyz(latp, lonp, xp, yp, zp, r)

    ! convert lat lon vector to xyz vector on rotated grid
    call latlon_vector_to_xyz_vector(vxp, vyp, vzp, up, vp, latp, lonp)

    ! perform rotation of rotated xyz vector to geographical grid
    call xyz_vector_rotation_backward(vx, vy, vz, vxp, vyp, vzp, rotateC

    ! convert xyz vector to lat lon vector on geographical grid
    call xyz_vector_to_latlon_vector(u, v, vx, vy, vz, lat, lon)

  end subroutine seaice_latlon_vector_rotation_backward!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  latlon_vector_to_xyz_vector
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine latlon_vector_to_xyz_vector(vx, vy, vz, u, v, lat, lon)!{{{

    ! convert a latlon vector to a xyz vector

    real(kind=RKIND), intent(out) :: &
         vx,  & !< Output: x component of velocity vector
         vy,  & !< Output: y component of velocity vector
         vz     !< Output: z component of velocity vector

    real(kind=RKIND), intent(in) :: &
         u,   & !< Input: u component of velocity
         v,   & !< Input: v component of velocity
         lat, & !< Input: latitude of point
         lon    !< Input: longitude of point

    vx = (-u) * sin(lon) - v * sin(lat) * cos(lon)
    vy =   u  * cos(lon) - v * sin(lat) * sin(lon)
    vz =                   v * cos(lat)

  end subroutine latlon_vector_to_xyz_vector!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  xyz_vector_to_latlon_vector
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine xyz_vector_to_latlon_vector(u, v, vx, vy, vz, lat, lon)!{{{

    ! convert a xyz vector vector to a latlon vector

    real(kind=RKIND), intent(out) :: &
         u,   & !< Output: u component of velocity
         v      !< Output: v component of velocity

    real(kind=RKIND), intent(in) :: &
         vx,  & !< Input: x component of velocity vector
         vy,  & !< Input: y component of velocity vector
         vz,  & !< Input: z component of velocity vector
         lat, & !< Input: latitude of point
         lon    !< Input: longitude of point

    u = (-sin(lon)) * vx + &
          cos(lon)  * vy

    v = (-sin(lat)) * cos(lon) * vx + &
        (-sin(lat)) * sin(lon) * vy + &
          cos(lat)  * vz

  end subroutine xyz_vector_to_latlon_vector!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_latlon_from_xyz
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_latlon_from_xyz(lat, lon, x, y, z, r)!{{{

    ! given xyz coordinates determine the latitude and longitude

    real(kind=RKIND), intent(out) :: &
         lat, & !< Output: latitude of point
         lon    !< Output: longitude of point

    real(kind=RKIND), intent(in) :: &
         x,   & !< Input: x position of point
         y,   & !< Input: y position of point
         z,   & !< Input: z position of point
         r      !< Input: radius of earth

    lon = atan2(y, x)
    lat = asin(z/r)

  end subroutine seaice_latlon_from_xyz!}}}

!-----------------------------------------------------------------------
! interpolaton
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_interpolate_cell_to_vertex
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_interpolate_cell_to_vertex(&
       mesh, &
       variableVertex, &
       variableCell)!{{{

    type(MPAS_pool_type), pointer, intent(in) :: &
         mesh !< Input:

    real(kind=RKIND), dimension(:), intent(out) :: &
         variableVertex !< Output:

    real(kind=RKIND), dimension(:), intent(in) :: &
         variableCell !< Input:

    real(kind=RKIND) :: &
         totalArea

    integer :: &
         iVertex, &
         iVertexDegree, &
         iCell

    integer, pointer :: &
         nVerticesSolve, &
         vertexDegree

    integer, dimension(:,:), pointer :: &
         cellsOnVertex

    real(kind=RKIND), dimension(:), pointer :: &
         areaCell, &
         areaTriangle

    real(kind=RKIND), dimension(:,:), pointer :: &
         kiteAreasOnVertex


    integer :: &
         iCellOnVertex

    integer, dimension(:,:), pointer :: &
         verticesOnCell

    ! init variables
    call MPAS_pool_get_dimension(mesh, "nVerticesSolve", nVerticesSolve)
    call MPAS_pool_get_dimension(mesh, "vertexDegree", vertexDegree)

    call MPAS_pool_get_array(mesh, "cellsOnVertex", cellsOnVertex)
    call MPAS_pool_get_array(mesh, "areaCell", areaCell)
    call MPAS_pool_get_array(mesh, "areaTriangle", areaTriangle)
    call MPAS_pool_get_array(mesh, "kiteAreasOnVertex", kiteAreasOnVerte

    call MPAS_pool_get_array(mesh, "verticesOnCell", verticesOnCell)

#if 0
    ! kite area
    do iVertex = 1, nVerticesSolve

       variableVertex(iVertex) = 0.0_RKIND

       do iVertexDegree = 1, vertexDegree

          iCell = cellsOnVertex(iVertexDegree,iVertex)

          variableVertex(iVertex) = variableVertex(iVertex) + kiteAreasO

       enddo ! iVertexDegree

       variableVertex(iVertex) = variableVertex(iVertex) / areaTriangle(

    enddo ! iVertex
#endif

#if 1
    ! cell area
    do iVertex = 1, nVerticesSolve

       variableVertex(iVertex) = 0.0_RKIND
       totalArea = 0.0_RKIND

       do iVertexDegree = 1, vertexDegree

          iCell = cellsOnVertex(iVertexDegree,iVertex)

          variableVertex(iVertex) = variableVertex(iVertex) + areaCell(i
          totalArea = totalArea + areaCell(iCell)

       enddo ! iVertexDegree

       variableVertex(iVertex) = variableVertex(iVertex) / totalArea

    enddo ! iVertex
#endif

#if 0
    ! cice i,j -> i,j
    do iVertex = 1, nVerticesSolve

       do iCellOnVertex = 1, vertexDegree

          iCell = cellsOnVertex(iCellOnVertex,iVertex)

          if (verticesOnCell(3,iCell) == iVertex) exit

       enddo ! iCellOnVertex

       variableVertex(iVertex) = variableCell(iCell)

    enddo ! iVertex
#endif

#if 0
    ! w=0.25
    do iVertex = 1, nVerticesSolve

       variableVertex(iVertex) = 0.0_RKIND
       totalArea = 0.0_RKIND

       do iCellOnVertex = 1, vertexDegree

          iCell = cellsOnVertex(iCellOnVertex,iVertex)

          variableVertex(iVertex) = variableVertex(iVertex) + variableCe
          totalArea = totalArea + 1.0_RKIND

       enddo ! iCellOnVertex

       variableVertex(iVertex) = variableVertex(iVertex) / totalArea

    enddo ! iVertex
#endif

  end subroutine seaice_interpolate_cell_to_vertex!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_interpolate_vertex_to_cell
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 29th August 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_interpolate_vertex_to_cell(&
       mesh, &
       boundary, &
       variableCell, &
       variableVertex)!{{{

    type(MPAS_pool_type), pointer, intent(in) :: &
         mesh, & !< Input:
         boundary !< Input:

    real(kind=RKIND), dimension(:), intent(out) :: &
         variableCell !< Output:

    real(kind=RKIND), dimension(:), intent(in) :: &
         variableVertex !< Input:

    real(kind=RKIND) :: &
         totalArea

    integer :: &
         iCell, &
         iVertexOnCell, &
         iVertex

    integer, pointer :: &
         nCellsSolve

    integer, dimension(:), pointer :: &
         nEdgesOnCell

    integer, dimension(:,:), pointer :: &
         verticesOnCell

    real(kind=RKIND), dimension(:), pointer :: &
         areaTriangle

    integer, dimension(:), pointer :: &
         interiorVertex

    ! init variables
    call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)

    call MPAS_pool_get_array(mesh, "nEdgesOnCell", nEdgesOnCell)
    call MPAS_pool_get_array(mesh, "verticesOnCell", verticesOnCell)
    call MPAS_pool_get_array(mesh, "areaTriangle", areaTriangle)
    call MPAS_pool_get_array(mesh, "verticesOnCell", verticesOnCell)

    call MPAS_pool_get_array(boundary, "interiorVertex", interiorVertex)

    do iCell = 1, nCellsSolve

       variableCell(iCell) = 0.0_RKIND
       totalArea = 0.0_RKIND

       do iVertexOnCell = 1, nEdgesOnCell(iCell)

          iVertex = verticesOnCell(iVertexOnCell,iCell)

          variableCell(iCell) = variableCell(iCell) + &
               areaTriangle(iVertex) * variableVertex(iVertex) * real(in
          totalArea = totalArea + &
               areaTriangle(iVertex) * real(interiorVertex(iVertex))

       enddo ! iVertexOnCell

       if (totalArea > 0.0_RKIND) &
            variableCell(iCell) = variableCell(iCell) / totalArea

    enddo ! iCell

  end subroutine seaice_interpolate_vertex_to_cell

!-----------------------------------------------------------------------
! Testing
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_test_rotation
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 24th August 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_test_rotation(domain)

    type(domain_type) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         meshPool

    integer, pointer :: &
         nCells

    integer :: &
         iCell

    real(kind=RKIND), pointer :: &
         sphere_radius

    logical, parameter :: &
         rotateGrid = .true.

    real(kind=RKIND), parameter :: &
         lonCellUA   = 3.0_RKIND, &
         lonCellUB   = 6.0_RKIND, &
         latCellUA   = 2.0_RKIND, &
         latCellUB   = 8.0_RKIND, &
         lonCellVA   = 5.0_RKIND, &
         lonCellVB   = 2.0_RKIND, &
         latCellVA   = 4.0_RKIND, &
         latCellVB   = 9.0_RKIND

    real(kind=RKIND), dimension(:), allocatable :: &
         vectorCellU, &
         vectorCellV, &
         vectorCellMagnitude, &
         vectorCellURotate, &
         vectorCellVRotate, &
         vectorCellMagnitudeRotate, &
         vectorCellMagnitudeDiff, &
         vectorCellURotateRotate, &
         vectorCellVRotateRotate, &
         vectorCellURotateRotateDiff, &
         vectorCellVRotateRotateDiff

    real(kind=RKIND), dimension(:), pointer :: &
         latCell, &
         lonCell, &
         xCell, &
         yCell, &
         zCell

    real(kind=RKIND), dimension(:), allocatable :: &
         xCellRotate, &
         yCellRotate, &
         zCellRotate

    real(kind=RKIND), dimension(3) :: &
         unitVectorEast, &
         unitVectorNorth

    real(kind=RKIND), dimension(:), allocatable :: &
         xVectorEnd, &
         yVectorEnd, &
         zVectorEnd, &
         xVectorEndRotate, &
         yVectorEndRotate, &
         zVectorEndRotate, &
         vectorEndDistance

    real(kind=RKIND) :: &
         xVectorEndRotateTmp, &
         yVectorEndRotateTmp, &
         zVectorEndRotateTmp

    write(*,*) "-------------------------------------------------"
    write(*,*) "Rotation test"
    write(*,*)

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", meshPool)

       call MPAS_pool_get_config(meshPool, "sphere_radius", sphere_radiu

       call MPAS_pool_get_dimension(meshPool, "nCells", nCells)

       call MPAS_pool_get_array(meshPool, "latCell", latCell)
       call MPAS_pool_get_array(meshPool, "lonCell", lonCell)
       call MPAS_pool_get_array(meshPool, "xCell", xCell)
       call MPAS_pool_get_array(meshPool, "yCell", yCell)
       call MPAS_pool_get_array(meshPool, "zCell", zCell)

       allocate(vectorCellU(nCells))
       allocate(vectorCellV(nCells))
       allocate(vectorCellMagnitude(nCells))
       allocate(vectorCellURotate(nCells))
       allocate(vectorCellVRotate(nCells))
       allocate(vectorCellMagnitudeRotate(nCells))
       allocate(vectorCellMagnitudeDiff(nCells))
       allocate(vectorCellURotateRotate(nCells))
       allocate(vectorCellVRotateRotate(nCells))
       allocate(vectorCellURotateRotateDiff(nCells))
       allocate(vectorCellVRotateRotateDiff(nCells))

       allocate(xCellRotate(nCells))
       allocate(yCellRotate(nCells))
       allocate(zCellRotate(nCells))

       allocate(xVectorEnd(nCells))
       allocate(yVectorEnd(nCells))
       allocate(zVectorEnd(nCells))
       allocate(xVectorEndRotate(nCells))
       allocate(yVectorEndRotate(nCells))
       allocate(zVectorEndRotate(nCells))
       allocate(vectorEndDistance(nCells))

       ! trial fields
       do iCell = 1, nCells

          vectorCellU(iCell) = sin(lonCellUA * lonCell(iCell) + lonCellU
                               sin(latCellUA * latCell(iCell) + latCellU
                               cos(latCell(iCell))
          vectorCellV(iCell) = sin(lonCellVA * lonCell(iCell) + lonCellV
                               sin(latCellVA * latCell(iCell) + latCellV
                               cos(latCell(iCell))

          vectorCellMagnitude(iCell) = sqrt(vectorCellU(iCell)**2 + vect

       enddo ! iCell

       write(*,*) "vectorCellU: ", minval(vectorCellU), maxval(vectorCel
       write(*,*) "vectorCellV: ", minval(vectorCellV), maxval(vectorCel
       write(*,*)

       ! rotate forward
       do iCell = 1, nCells

          call seaice_latlon_vector_rotation_forward(&
               vectorCellURotate(iCell), &
               vectorCellVRotate(iCell), &
               vectorCellU(iCell), &
               vectorCellV(iCell), &
               latCell(iCell), &
               lonCell(iCell), &
               xCell(iCell), &
               yCell(iCell), &
               zCell(iCell), &
               sphere_radius, &
               rotateGrid)

       enddo ! iCell

       ! rotated magnitude
       do iCell = 1, nCells

          vectorCellMagnitudeRotate(iCell) = sqrt(vectorCellURotate(iCel

       enddo ! iCell

       vectorCellMagnitudeDiff = vectorCellMagnitudeRotate - vectorCellM

       write(*,*) "Magnitude difference: ", minval(vectorCellMagnitudeDi
       write(*,*)

       ! rotate back
       do iCell = 1, nCells

          call seaice_latlon_vector_rotation_backward(&
               vectorCellURotateRotate(iCell), &
               vectorCellVRotateRotate(iCell), &
               vectorCellURotate(iCell), &
               vectorCellVRotate(iCell), &
               latCell(iCell), &
               lonCell(iCell), &
               xCell(iCell), &
               yCell(iCell), &
               zCell(iCell), &
               sphere_radius, &
               rotateGrid)

       enddo ! iCell

       vectorCellURotateRotateDiff = vectorCellURotateRotate - vectorCel
       vectorCellVRotateRotateDiff = vectorCellVRotateRotate - vectorCel

       write(*,*) "U double rotate diff: ", minval(vectorCellURotateRota
       write(*,*) "V double rotate diff: ", minval(vectorCellVRotateRota
       write(*,*)

       ! rotated coords
       do iCell = 1, nCells
          call seaice_grid_rotation_forward(&
               xCellRotate(iCell), &
               yCellRotate(iCell), &
               zCellRotate(iCell), &
               xCell(iCell), &
               yCell(iCell), &
               zCell(iCell), &
               rotateGrid)
       enddo ! iCell

       ! regular end of vector
       do iCell = 1, nCells

          call local_eastern_and_northern_unit_vectors(&
               xCell(iCell), &
               yCell(iCell), &
               zCell(iCell), &
               unitVectorEast, &
               unitVectorNorth)

          xVectorEnd(iCell) = xCell(iCell) + unitVectorEast(1) * vectorC
          yVectorEnd(iCell) = yCell(iCell) + unitVectorEast(2) * vectorC
          zVectorEnd(iCell) = zCell(iCell) + unitVectorEast(3) * vectorC

       enddo

       ! rotated end of vector
       do iCell = 1, nCells

          call local_eastern_and_northern_unit_vectors(&
               xCellRotate(iCell), &
               yCellRotate(iCell), &
               zCellRotate(iCell), &
               unitVectorEast, &
               unitVectorNorth)

          xVectorEndRotateTmp = &
               xCellRotate(iCell) + unitVectorEast(1) * vectorCellURotat
          yVectorEndRotateTmp = &
               yCellRotate(iCell) + unitVectorEast(2) * vectorCellURotat
          zVectorEndRotateTmp = &
               zCellRotate(iCell) + unitVectorEast(3) * vectorCellURotat

          call grid_rotation_backward(&
               xVectorEndRotate(iCell), yVectorEndRotate(iCell), zVector
               xVectorEndRotateTmp,     yVectorEndRotateTmp,     zVector
               rotateGrid)

       enddo

       ! distance from ends of vectors
       do iCell = 1, nCells

          vectorEndDistance(iCell) = &
               sqrt((xVectorEndRotate(iCell) - xVectorEnd(iCell))**2 + &
                    (yVectorEndRotate(iCell) - yVectorEnd(iCell))**2 + &
                    (zVectorEndRotate(iCell) - zVectorEnd(iCell))**2)

       enddo ! iCell

       write(*,*) "vector end distance: ", minval(vectorEndDistance), ma
       write(*,*)

       deallocate(vectorCellU)
       deallocate(vectorCellV)
       deallocate(vectorCellMagnitude)
       deallocate(vectorCellURotate)
       deallocate(vectorCellVRotate)
       deallocate(vectorCellMagnitudeRotate)
       deallocate(vectorCellMagnitudeDiff)
       deallocate(vectorCellURotateRotate)
       deallocate(vectorCellVRotateRotate)
       deallocate(vectorCellURotateRotateDiff)
       deallocate(vectorCellVRotateRotateDiff)

       deallocate(xCellRotate)
       deallocate(yCellRotate)
       deallocate(zCellRotate)

       deallocate(xVectorEnd)
       deallocate(yVectorEnd)
       deallocate(zVectorEnd)
       deallocate(xVectorEndRotate)
       deallocate(yVectorEndRotate)
       deallocate(zVectorEndRotate)
       deallocate(vectorEndDistance)

       block => block % next
    enddo

    write(*,*) "-------------------------------------------------"

    stop

  end subroutine seaice_test_rotation

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_test_mesh_conversions
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 21st August 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_test_mesh_conversions(domain)

    use seaice_constants, only: &
         pii

    type(domain_type) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         meshPool, &
         meshTestPool, &
         boundaryPool

    real(kind=RKIND), dimension(:), pointer :: &
         latCell, &
         lonCell, &
         xCell, &
         yCell, &
         zCell, &
         latVertex, &
         lonVertex, &
         xVertex, &
         yVertex, &
         zVertex

    real(kind=RKIND), dimension(:), pointer :: &
         vectorCellU, &
         vectorCellV, &
         vectorVertexU, &
         vectorVertexV

    real(kind=RKIND), dimension(:), pointer :: &
         vectorCellURotate, &
         vectorCellVRotate, &
         vectorVertexURotate, &
         vectorVertexVRotate

    real(kind=RKIND), dimension(:), pointer :: &
         vectorVertexUInterpolate, &
         vectorVertexVInterpolate, &
         vectorVertexURotateInterpolate, &
         vectorVertexVRotateInterpolate

    real(kind=RKIND), dimension(:), pointer :: &
         vectorCellURotateRotate, &
         vectorCellVRotateRotate, &
         vectorVertexURotateRotate, &
         vectorVertexVRotateRotate, &
         vectorVertexURotateInterpolateRotate, &
         vectorVertexVRotateInterpolateRotate

    real(kind=RKIND), dimension(:), pointer :: &
         vectorCellUDiff, &
         vectorCellVDiff, &
         vectorVertexUDiff, &
         vectorVertexVDiff, &
         vectorVertexUInterpolateDiff, &
         vectorVertexVInterpolateDiff, &
         vectorVertexUDiffRotate, &
         vectorVertexVDiffRotate, &
         vectorVertexUDiffNoRotate, &
         vectorVertexVDiffNoRotate

    integer, pointer :: &
         nCells, &
         nVertices

    integer :: &
         iCell, &
         iVertex

    real(kind=RKIND), pointer :: &
         sphere_radius

    logical, parameter :: &
         rotateGrid = .true.

    real(kind=RKIND), parameter :: &
         lonCellUA   = 11.0_RKIND, &
         lonCellUB   = 6.0_RKIND, &
         latCellUA   = 15.0_RKIND, &
         latCellUB   = 8.0_RKIND, &
         lonCellVA   = 16.0_RKIND, &
         lonCellVB   = 2.0_RKIND, &
         latCellVA   = 12.0_RKIND, &
         latCellVB   = 9.0_RKIND, &
         lonVertexUA = lonCellUA, &
         lonVertexUB = lonCellUB, &
         latVertexUA = latCellUA, &
         latVertexUB = latCellUB, &
         lonVertexVA = lonCellVA, &
         lonVertexVB = lonCellVB, &
         latVertexVA = latCellVA, &
         latVertexVB = latCellVB

    real(kind=RKIND) :: &
         xCellRotate, &
         yCellRotate, &
         zCellRotate, &
         latCellRotate, &
         lonCellRotate, &
         xVertexRotate, &
         yVertexRotate, &
         zVertexRotate, &
         latVertexRotate, &
         lonVertexRotate, &
         x3D, y3D, z3D

    character(len=500), parameter :: &
         fieldType = "3d"

    real(kind=RKIND), dimension(3) :: &
         unitVectorEast, &
         unitVectorNorth

    integer, dimension(:), pointer :: &
         interiorVertex

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", meshPool)
       call MPAS_pool_get_subpool(block % structs, "mesh_test", meshTest
       call MPAS_pool_get_subpool(block % structs, "boundary", boundaryP

       call MPAS_pool_get_config(meshPool, "sphere_radius", sphere_radiu

       call MPAS_pool_get_dimension(meshPool, "nCells", nCells)
       call MPAS_pool_get_dimension(meshPool, "nVertices", nVertices)

       call MPAS_pool_get_array(meshPool, "latCell", latCell)
       call MPAS_pool_get_array(meshPool, "lonCell", lonCell)
       call MPAS_pool_get_array(meshPool, "xCell", xCell)
       call MPAS_pool_get_array(meshPool, "yCell", yCell)
       call MPAS_pool_get_array(meshPool, "zCell", zCell)

       call MPAS_pool_get_array(meshPool, "latVertex", latVertex)
       call MPAS_pool_get_array(meshPool, "lonVertex", lonVertex)
       call MPAS_pool_get_array(meshPool, "xVertex", xVertex)
       call MPAS_pool_get_array(meshPool, "yVertex", yVertex)
       call MPAS_pool_get_array(meshPool, "zVertex", zVertex)

       call MPAS_pool_get_array(meshTestPool, "vectorCellU", vectorCellU
       call MPAS_pool_get_array(meshTestPool, "vectorCellV", vectorCellV
       call MPAS_pool_get_array(meshTestPool, "vectorVertexU", vectorVer
       call MPAS_pool_get_array(meshTestPool, "vectorVertexV", vectorVer

       call MPAS_pool_get_array(meshTestPool, "vectorCellURotate", vecto
       call MPAS_pool_get_array(meshTestPool, "vectorCellVRotate", vecto
       call MPAS_pool_get_array(meshTestPool, "vectorVertexURotate", vec
       call MPAS_pool_get_array(meshTestPool, "vectorVertexVRotate", vec

       call MPAS_pool_get_array(meshTestPool, "vectorVertexUInterpolate"
       call MPAS_pool_get_array(meshTestPool, "vectorVertexVInterpolate"
       call MPAS_pool_get_array(meshTestPool, "vectorVertexURotateInterp
       call MPAS_pool_get_array(meshTestPool, "vectorVertexVRotateInterp

       call MPAS_pool_get_array(meshTestPool, "vectorCellURotateRotate",
       call MPAS_pool_get_array(meshTestPool, "vectorCellVRotateRotate",
       call MPAS_pool_get_array(meshTestPool, "vectorVertexURotateRotate
       call MPAS_pool_get_array(meshTestPool, "vectorVertexVRotateRotate
       call MPAS_pool_get_array(meshTestPool, "vectorVertexURotateInterp
       call MPAS_pool_get_array(meshTestPool, "vectorVertexVRotateInterp

       call MPAS_pool_get_array(meshTestPool, "vectorCellUDiff", vectorC
       call MPAS_pool_get_array(meshTestPool, "vectorCellVDiff", vectorC
       call MPAS_pool_get_array(meshTestPool, "vectorVertexUDiff", vecto
       call MPAS_pool_get_array(meshTestPool, "vectorVertexVDiff", vecto
       call MPAS_pool_get_array(meshTestPool, "vectorVertexUInterpolateD
       call MPAS_pool_get_array(meshTestPool, "vectorVertexVInterpolateD

       call MPAS_pool_get_array(meshTestPool, "vectorVertexUDiffRotate",
       call MPAS_pool_get_array(meshTestPool, "vectorVertexVDiffRotate",
       call MPAS_pool_get_array(meshTestPool, "vectorVertexUDiffNoRotate
       call MPAS_pool_get_array(meshTestPool, "vectorVertexVDiffNoRotate

       call MPAS_pool_get_array(boundaryPool, "interiorVertex", interior

       if (trim(fieldType) == "3d") then

          !-------------------------------------------------------------
          ! 3d
          !-------------------------------------------------------------

          do iCell = 1, nCells

             !write(*,*) iCell, "x: ", xCell(iCell) - sphere_radius * co
             !write(*,*) iCell, "y: ", yCell(iCell) - sphere_radius * co
             !write(*,*) iCell, "z: ", zCell(iCell) - sphere_radius * si

             x3D = sin(12.0_RKIND * (xCell(iCell)/sphere_radius) + 3.2_R
             y3D = sin( 8.0_RKIND * (yCell(iCell)/sphere_radius) + 6.8_R
             z3D = sin(15.0_RKIND * (zCell(iCell)/sphere_radius) + 1.5_R

             call local_eastern_and_northern_unit_vectors(&
                xCell(iCell), &
                yCell(iCell), &
                zCell(iCell), &
                unitVectorEast, &
                unitVectorNorth)

             vectorCellU(iCell) = unitVectorEast(1)  * x3D + unitVectorE
             vectorCellV(iCell) = unitVectorNorth(1) * x3D + unitVectorN

          enddo ! iCell

          do iVertex = 1, nVertices

             x3D = sin(12.0_RKIND * (xVertex(iVertex)/sphere_radius) + 3
             y3D = sin( 8.0_RKIND * (yVertex(iVertex)/sphere_radius) + 6
             z3D = sin(15.0_RKIND * (zVertex(iVertex)/sphere_radius) + 1

             call local_eastern_and_northern_unit_vectors(&
                xVertex(iVertex), &
                yVertex(iVertex), &
                zVertex(iVertex), &
                unitVectorEast, &
                unitVectorNorth)

             vectorVertexU(iVertex) = unitVectorEast(1)  * x3D + unitVec
             vectorVertexV(iVertex) = unitVectorNorth(1) * x3D + unitVec

          enddo ! iVertices

       else if (trim(fieldType) == "sinusoidal") then

          !-------------------------------------------------------------
          ! sinusoidal
          !-------------------------------------------------------------

          ! initial fields
          do iCell = 1, nCells

             call seaice_grid_rotation_forward(&
                  xCellRotate, yCellRotate, zCellRotate, xCell(iCell), y
             call seaice_latlon_from_xyz(latCellRotate, lonCellRotate, x

             !lonCellRotate = lonCell(iCell)
             !latCellRotate = latCell(iCell)

             vectorCellU(iCell) = sin(lonCellUA * lonCellRotate + lonCel
                                  sin(latCellUA * latCellRotate + latCel
                                  cos(latCellRotate)
             vectorCellV(iCell) = sin(lonCellVA * lonCellRotate + lonCel
                                  sin(latCellVA * latCellRotate + latCel
                                  cos(latCellRotate)

          enddo ! iCell

          do iVertex = 1, nVertices

             call seaice_grid_rotation_forward(&
                  xVertexRotate, yVertexRotate, zVertexRotate, xVertex(i
             call seaice_latlon_from_xyz(&
                  latVertexRotate, lonVertexRotate, xVertexRotate, yVert

             !lonVertexRotate = lonVertex(iVertex)
             !latVertexRotate = latVertex(iVertex)

             vectorVertexU(iVertex) = sin(lonVertexUA * lonVertexRotate 
                                      sin(latVertexUA * latVertexRotate 
                                      cos(latVertexRotate)
             vectorVertexV(iVertex) = sin(lonVertexVA * lonVertexRotate 
                                      sin(latVertexVA * latVertexRotate 
                                      cos(latVertexRotate)

          enddo ! iVertices

       else if (trim(fieldType) == "u") then

       !----------------------------------------------------------------
       ! U only
       !----------------------------------------------------------------

          ! initial fields
          do iCell = 1, nCells

             vectorCellU(iCell) = 1.0_RKIND
             vectorCellV(iCell) = 0.0_RKIND

          enddo ! iCell

          do iVertex = 1, nVertices

             vectorVertexU(iVertex) = 1.0_RKIND
             vectorVertexV(iVertex) = 0.0_RKIND

          enddo ! iVertices

       else if (trim(fieldType) == "v") then

       !----------------------------------------------------------------
       ! V only
       !----------------------------------------------------------------

          ! initial fields
          do iCell = 1, nCells

             vectorCellU(iCell) = 0.0_RKIND
             vectorCellV(iCell) = 1.0_RKIND

          enddo ! iCell

          do iVertex = 1, nVertices

             vectorVertexU(iVertex) = 0.0_RKIND
             vectorVertexV(iVertex) = 1.0_RKIND

          enddo ! iVertices

       else if (trim(fieldType) == "uv") then

       !----------------------------------------------------------------
       ! UV only
       !----------------------------------------------------------------

          ! initial fields
          do iCell = 1, nCells

             vectorCellU(iCell) = 1.0_RKIND
             vectorCellV(iCell) = 1.0_RKIND

          enddo ! iCell

          do iVertex = 1, nVertices

             vectorVertexU(iVertex) = 1.0_RKIND
             vectorVertexV(iVertex) = 1.0_RKIND

          enddo ! iVertices

       endif

       ! rotate fields forward
       do iCell = 1, nCells

          call seaice_latlon_vector_rotation_forward(&
               vectorCellURotate(iCell), &
               vectorCellVRotate(iCell), &
               vectorCellU(iCell), &
               vectorCellV(iCell), &
               latCell(iCell), &
               lonCell(iCell), &
               xCell(iCell), &
               yCell(iCell), &
               zCell(iCell), &
               sphere_radius, &
               rotateGrid)

       enddo ! iCell

       do iVertex = 1, nVertices

          call seaice_latlon_vector_rotation_forward(&
               vectorVertexURotate(iVertex), &
               vectorVertexVRotate(iVertex), &
               vectorVertexU(iVertex), &
               vectorVertexV(iVertex), &
               latVertex(iVertex), &
               lonVertex(iVertex), &
               xVertex(iVertex), &
               yVertex(iVertex), &
               zVertex(iVertex), &
               sphere_radius, &
               rotateGrid)

       enddo ! iVertex

       ! interpolate
       call seaice_interpolate_cell_to_vertex(&
            meshPool, &
            vectorVertexUInterpolate, &
            vectorCellU)
       call seaice_interpolate_cell_to_vertex(&
            meshPool, &
            vectorVertexVInterpolate, &
            vectorCellV)

       call seaice_interpolate_cell_to_vertex(&
            meshPool, &
            vectorVertexURotateInterpolate, &
            vectorCellURotate)
       call seaice_interpolate_cell_to_vertex(&
            meshPool, &
            vectorVertexVRotateInterpolate, &
            vectorCellVRotate)

       ! convert back
       do iCell = 1, nCells

          call seaice_latlon_vector_rotation_backward(&
               vectorCellURotateRotate(iCell), &
               vectorCellVRotateRotate(iCell), &
               vectorCellURotate(iCell), &
               vectorCellVRotate(iCell), &
               latCell(iCell), &
               lonCell(iCell), &
               xCell(iCell), &
               yCell(iCell), &
               zCell(iCell), &
               sphere_radius, &
               rotateGrid)

       enddo ! iCell

       do iVertex = 1, nVertices

          call seaice_latlon_vector_rotation_backward(&
               vectorVertexURotateRotate(iVertex), &
               vectorVertexVRotateRotate(iVertex), &
               vectorVertexURotate(iVertex), &
               vectorVertexVRotate(iVertex), &
               latVertex(iVertex), &
               lonVertex(iVertex), &
               xVertex(iVertex), &
               yVertex(iVertex), &
               zVertex(iVertex), &
               sphere_radius, &
               rotateGrid)

          call seaice_latlon_vector_rotation_backward(&
               vectorVertexURotateInterpolateRotate(iVertex), &
               vectorVertexVRotateInterpolateRotate(iVertex), &
               vectorVertexURotateInterpolate(iVertex), &
               vectorVertexVRotateInterpolate(iVertex), &
               latVertex(iVertex), &
               lonVertex(iVertex), &
               xVertex(iVertex), &
               yVertex(iVertex), &
               zVertex(iVertex), &
               sphere_radius, &
               rotateGrid)

       enddo ! iVertex

       ! difference
       vectorCellUDiff              = vectorCellURotateRotate           
       vectorCellVDiff              = vectorCellVRotateRotate           

       vectorVertexUDiff            = vectorVertexURotateRotate         
       vectorVertexVDiff            = vectorVertexVRotateRotate         

       vectorVertexUInterpolateDiff = vectorVertexURotateInterpolateRota
       vectorVertexVInterpolateDiff = vectorVertexVRotateInterpolateRota

       vectorVertexUDiffRotate      = vectorVertexURotateInterpolateRota
       vectorVertexVDiffRotate      = vectorVertexVRotateInterpolateRota

       vectorVertexUDiffNoRotate    = vectorVertexUInterpolate          
       vectorVertexVDiffNoRotate    = vectorVertexVInterpolate          

       do iVertex = 1, nVertices

          ! remove equatorial belt
          if (latVertex(iVertex) > -pii*0.05_RKIND .and. &
              latVertex(iVertex) <  pii*0.05_RKIND) then

             vectorVertexUInterpolateDiff(iVertex) = 0.0_RKIND
             vectorVertexVInterpolateDiff(iVertex) = 0.0_RKIND

             vectorVertexUDiffRotate(iVertex)   = 0.0_RKIND
             vectorVertexVDiffRotate(iVertex)   = 0.0_RKIND
             vectorVertexUDiffNoRotate(iVertex) = 0.0_RKIND
             vectorVertexVDiffNoRotate(iVertex) = 0.0_RKIND

          endif

          ! remove north pole
          !if (latVertex(iVertex) > pii*0.5_RKIND*0.95_RKIND) then

          !   vectorVertexUInterpolateDiff(iVertex) = 0.0_RKIND
          !   vectorVertexVInterpolateDiff(iVertex) = 0.0_RKIND

          !endif

          ! remove boundary vertices
          if (interiorVertex(iVertex) == 0) then
             vectorVertexUDiffRotate(iVertex)   = 0.0_RKIND
             vectorVertexVDiffRotate(iVertex)   = 0.0_RKIND
             vectorVertexUDiffNoRotate(iVertex) = 0.0_RKIND
             vectorVertexVDiffNoRotate(iVertex) = 0.0_RKIND
          endif

       enddo ! iVertex

       ! write out
       write(*,*)
       write(*,*) "vectorCellUDiff:              ", minval(vectorCellUDi
       write(*,*) "vectorCellVDiff:              ", minval(vectorCellVDi
       write(*,*)
       write(*,*) "vectorVertexUDiff:            ", minval(vectorVertexU
       write(*,*) "vectorVertexVDiff:            ", minval(vectorVertexV
       write(*,*)
       write(*,*) "vectorVertexUInterpolateDiff: ", minval(vectorVertexU
       write(*,*) "vectorVertexVInterpolateDiff: ", minval(vectorVertexV
       write(*,*)
       write(*,*) "vectorVertexUDiffRotate:      ", minval(vectorVertexU
       write(*,*) "vectorVertexVDiffRotate:      ", minval(vectorVertexV
       write(*,*)
       write(*,*) "vectorVertexUDiffNoRotate:    ", minval(vectorVertexU
       write(*,*) "vectorVertexVDiffNoRotate:    ", minval(vectorVertexV

       block => block % next
    enddo

    !stop

  end subroutine seaice_test_mesh_conversions

!-----------------------------------------------------------------------

end module seaice_mesh
