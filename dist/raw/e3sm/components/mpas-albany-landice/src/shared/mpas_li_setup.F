! Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_setup
!
!> \brief MPAS land ice setup module
!> \author Matt Hoffman
!> \date   17 April 2011
!> \details
!>  This module contains various subroutines for
!>  setting up the land ice core.
!
!-----------------------------------------------------------------------
module li_setup

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_kind_types
   use mpas_dmpar
   use mpas_log

   implicit none
   private
   save

   !--------------------------------------------------------------------
   !
   ! Public parameters
   !
   !--------------------------------------------------------------------

   type (mpas_pool_type), public, pointer :: liConfigs  !< Public parame
   type (mpas_pool_type), public, pointer :: liPackages


   !--------------------------------------------------------------------
   !
   ! Public member functions
   !
   !--------------------------------------------------------------------
   public :: li_setup_config_options, &
             li_setup_vertical_grid, &
             li_setup_sign_and_index_fields, &
             li_setup_wachspress_vertex_to_cell_weights, &
             li_interpolate_vertex_to_cell_1d, &
             li_interpolate_vertex_to_cell_2d, &
             li_cells_to_vertices_1dfield_using_kiteAreas, &
             li_calculate_layerThickness, &
             li_compute_gradient_2d, &
             li_init_barycentric_weights_vertex


   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------



!***********************************************************************

contains


!***********************************************************************
!
!  routine li_setup_config_options
!
!> \brief   Makes any setup changes needed based on chosen config option
!> \author  Matt Hoffman
!> \date    16 April 2014
!> \details
!>  This routine makes any adjustments as needed based on which
!>  config options were chosen.
!
!-----------------------------------------------------------------------

   subroutine li_setup_config_options( domain, err )

      use mpas_timekeeping

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain  !< Input/Output: doma

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err            !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      character(len=StrKIND), pointer :: config_thermal_solver
      character(len=StrKIND), pointer :: config_tracer_advection

      err = 0

      ! Make config pool publicly available in this module
      liConfigs => domain % configs
      liPackages => domain % packages

      ! ---
      ! Config-specific setup occurs here
      ! ---

      ! If thermal evolution is enabled, force tracer advection to be on
      call mpas_pool_get_config(liConfigs, 'config_thermal_solver', conf
      call mpas_pool_get_config(liConfigs, 'config_tracer_advection', co
      if (( (trim(config_thermal_solver) == 'temperature') .or. &
            (trim(config_thermal_solver) == 'enthalpy') ) .and. &
            ( (trim(config_tracer_advection) /= 'fo') .and. (trim(config
         call mpas_log_write("Setting config_tracer_advection='fo' becau
            "(config_tracer_advection was set to: " // trim(config_trace
         config_tracer_advection = 'fo'
      endif


      ! ---
      ! Print this run's configs to the log file
      ! ---
      call mpas_log_write("")
      call mpas_log_write("MPASLI is using the following configuration:"
      call mpas_log_write("============================================"
      call mpas_pool_print_summary(liConfigs, MPAS_POOL_CONFIG)
      call mpas_log_write("============================================"
      call mpas_log_write("")

   !--------------------------------------------------------------------
   end subroutine li_setup_config_options



!***********************************************************************
!
!  routine li_setup_vertical_grid
!
!> \brief   Initializes vertical coord system
!> \author  Matt Hoffman
!> \date    20 April 2012
!> \details
!>  This routine initializes the vertical coord system.
!
!-----------------------------------------------------------------------

   subroutine li_setup_vertical_grid(meshPool, geometryPool, err)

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
      type (mpas_pool_type), intent(inout) :: meshPool  !< Input/Output:
      type (mpas_pool_type), intent(inout) :: geometryPool  !< Input/Out

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err            !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      ! Pool pointers
      integer, pointer :: nVertLevels ! Dimensions
      real (kind=RKIND), dimension(:), pointer :: layerThicknessFraction
      real (kind=RKIND), dimension(:), pointer :: layerInterfaceFraction
      real (kind=RKIND), dimension(:), pointer :: thickness
      logical, pointer :: config_do_restart
      ! Truly locals
      integer :: k
      real (kind=RKIND) :: fractionTotal

      err = 0

      ! Get pool stuff
      call mpas_pool_get_config(liConfigs, 'config_do_restart', config_d
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      ! layerThicknessFractions is provided by input
      call mpas_pool_get_array(meshPool, 'layerThicknessFractions', laye
      call mpas_pool_get_array(meshPool, 'layerCenterSigma', layerCenter
      call mpas_pool_get_array(meshPool, 'layerInterfaceSigma', layerInt
      call mpas_pool_get_array(meshPool, 'layerInterfaceFractions', laye
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)

      ! Check that layerThicknessFractions are valid
      ! TODO - switch to having the user input the sigma levels instead?
      if (.not. config_do_restart) then   ! This would be applied an add
                                          ! messing up the vertical leve
      fractionTotal = sum(layerThicknessFractions)
      if (fractionTotal /= 1.0_RKIND) then
         if (abs(fractionTotal - 1.0_RKIND) > 0.001_RKIND) then
            call mpas_log_write('The sum of layerThicknessFractions is d
            err = 1
         end if
         call mpas_log_write('Adjusting upper layerThicknessFrac by smal
            'layerThicknessFractions is slightly different from 1.0.')
         layerThicknessFractions(1) = layerThicknessFractions(1) - (frac
      endif
      endif

      ! layerCenterSigma is the fractional vertical position (0-1) of ea
      ! with 0.0 at the ice surface and 1.0 at the ice bed
      ! layerInterfaceSigma is the fractional vertical position (0-1) of
      ! with 0.0 at the ice surface and 1.0 at the ice bed.
      ! Interface 1 is the surface, interface 2 is between layers 1 and 
      layerCenterSigma(1) = 0.5_RKIND * layerThicknessFractions(1)
      layerInterfaceSigma(1) = 0.0_RKIND
      do k = 2, nVertLevels
         layerCenterSigma(k) = layerCenterSigma(k-1) + 0.5_RKIND * layer
            + 0.5_RKIND * layerThicknessFractions(k)
         layerInterfaceSigma(k) = layerInterfaceSigma(k-1) + layerThickn
      end do
      layerInterfaceSigma(nVertLevels+1) = 1.0_RKIND

      ! layerInterfaceFractions are the fraction associated with each in
      layerInterfaceFractions(1) = 0.5_RKIND * layerThicknessFractions(1
      do k = 2, nVertLevels
         layerInterfaceFractions(k) = 0.5_RKIND * (layerThicknessFractio
      end do
      layerInterfaceFractions(nVertLevels+1) = 0.5_RKIND * layerThicknes

   !--------------------------------------------------------------------
   end subroutine li_setup_vertical_grid



!***********************************************************************
!
!  routine li_setup_sign_and_index_fields
!
!> \brief   Determines signs for various mesh items
!> \author  Matt Hoffman - based on code by Doug Jacobsen
!> \date    20 April 2012
!> \details
!>  This routine determines the sign for various mesh items.
!
!-----------------------------------------------------------------------
   subroutine li_setup_sign_and_index_fields(meshPool)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: meshPool  !< Input: mesh obje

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

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      ! Pool pointers
      integer, pointer :: nCells !, nVertices, vertexDegree
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: edgesOnCell, cellsOnEdge !, ed
      integer, dimension(:,:), pointer :: edgeSignOnCell !, edgeSignOnVe
      ! Truly locals
       integer :: iCell, iEdge, iVertex, i, j, k

      ! Get pool stuff
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'edgeSignOnCell', edgeSignOnCel

       edgeSignOnCell = 0.0_RKIND
       !edgeSignOnVertex = 0.0_RKIND
       !kiteIndexOnCell = 0.0_RKIND
       ! If needed, edgeSignOnVertex and kiteIndexOnCell can also be set

       do iCell = 1, nCells
         do i = 1, nEdgesOnCell(iCell)
           iEdge = edgesOnCell(i, iCell)
           !iVertex = verticesOnCell(i, iCell)

           ! Vector points from cell 1 to cell 2
           if(iCell == cellsOnEdge(1, iEdge)) then
             edgeSignOnCell(i, iCell) = -1
           else
             edgeSignOnCell(i, iCell) =  1
           end if

           !do j = 1, vertexDegree
           !  if(cellsOnVertex(j, iVertex) == iCell) then
           !    kiteIndexOnCell(i, iCell) = j
           !  end if
           !end do
         end do
       end do

       !do iVertex = 1, nVertices
       !  do i = 1, vertexDegree
       !    iEdge = edgesOnVertex(i, iVertex)
       !
       !    ! Vector points from vertex 1 to vertex 2
       !    if(iVertex == verticesOnEdge(1, iEdge)) then
       !      edgeSignOnVertex(i, iVertex) = -1
       !    else
       !      edgeSignOnVertex(i, iVertex) =  1
       !    end if
       !  end do
       !end do

   !--------------------------------------------------------------------
   end subroutine li_setup_sign_and_index_fields


!***********************************************************************
!
!  routine li_setup_wachspress_vertex_to_cell_weights
!
!> \brief   Calculates weights to interpolate from vertices to cell cent
!> \author  Matt Hoffman
!> \date    29 Aug 2016
!> \details
!>  This routine determines the sign for various mesh items.
!
!-----------------------------------------------------------------------
   subroutine li_setup_wachspress_vertex_to_cell_weights(meshPool)
      use mpas_geometry_utils

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(inout), target :: meshPool  !< Input

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      ! Pool pointers
      real(kind=RKIND), dimension(:,:), pointer :: wachspressWeightVerte
      real(kind=RKIND), dimension(:), pointer :: xCell, yCell, zCell
      real(kind=RKIND), dimension(:), pointer :: xVertex, yVertex, zVert
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: verticesOnCell
      integer, pointer :: nCells, maxEdges
      integer :: iCell, iVertex, v
      integer :: nVerticesOnThisCell
      real(kind=RKIND), dimension(:,:), allocatable :: vertexCoordsOnCel
      type (mpas_pool_type), pointer :: meshPoolPointer
      real(kind=RKIND), dimension(3) :: coords
      ! Get pool stuff
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'maxEdges', maxEdges)
      call mpas_pool_get_array(meshPool, 'wachspressWeightVertex', wachs
      call mpas_pool_get_array(meshPool, 'xCell', xCell)
      call mpas_pool_get_array(meshPool, 'yCell', yCell)
      call mpas_pool_get_array(meshPool, 'zCell', zCell)
      call mpas_pool_get_array(meshPool, 'xVertex', xVertex)
      call mpas_pool_get_array(meshPool, 'yVertex', yVertex)
      call mpas_pool_get_array(meshPool, 'zVertex', zVertex)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'verticesOnCell', verticesOnCel

      meshPoolPointer => meshPool ! mpas_wachspress_coordinates expected
                                  ! instead of just the mesh pool itself

      allocate(vertexCoordsOnCell(3, maxEdges))

      do iCell = 1, nCells
         nVerticesOnThisCell = nEdgesOnCell(iCell)
         do v = 1, nVerticesOnThisCell
            iVertex = verticesOnCell(v, iCell)
            vertexCoordsOnCell(:, v) = (/ xVertex(iVertex), yVertex(iVer
         enddo
         coords(1) = xCell(iCell)
         coords(2) = yCell(iCell)
         coords(3) = zCell(iCell)
         wachspressWeightVertex(1:nVerticesOnThisCell, iCell) = mpas_wac
               nVerticesOnThisCell, vertexCoordsOnCell(:, 1:nVerticesOnT
               coords, meshPoolPointer)
      end do

      deallocate(vertexCoordsOnCell)
   !--------------------------------------------------------------------
   end subroutine li_setup_wachspress_vertex_to_cell_weights


!***********************************************************************
!
!  routine li_interpolate_vertex_to_cell_1d
!
!> \brief   Interpolates from vertices to cell centers using Wachspress 
!> \author  Matt Hoffman
!> \date    03 March 2020
!> \details
!>  This routine interpolated from vertices to cell center values using
!>  Wachspress functions in MPAS operators.
!
!-----------------------------------------------------------------------
   subroutine li_interpolate_vertex_to_cell_1d(meshPool, vertexValue, ce
      use mpas_geometry_utils

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: meshPool  !< Input: mesh obje

      real(kind=RKIND), dimension(:), pointer, intent(in) :: vertexValue

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      real(kind=RKIND), dimension(:), intent(out) :: cellValue  !< value

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      ! Pool pointers
      real(kind=RKIND), dimension(:,:), pointer :: wachspressWeightVerte
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: verticesOnCell
      integer, pointer :: nCells, maxEdges
      integer :: iCell, iVertex, v
      integer :: nVerticesOnThisCell

      ! Get pool stuff
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'maxEdges', maxEdges)
      call mpas_pool_get_array(meshPool, 'wachspressWeightVertex', wachs
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'verticesOnCell', verticesOnCel

      cellValue(:) = 0.0_RKIND
      do iCell = 1, nCells
         nVerticesOnThisCell = nEdgesOnCell(iCell)
         do v = 1, nVerticesOnThisCell
            iVertex = verticesOnCell(v, iCell)
            cellValue(iCell) = cellValue(iCell) + wachspressWeightVertex
         enddo
      end do

   !--------------------------------------------------------------------
   end subroutine li_interpolate_vertex_to_cell_1d


!***********************************************************************
!
!  routine li_interpolate_vertex_to_cell_2d
!
!> \brief   Interpolates from vertices to cell centers using Wachspress 
!> \author  Matt Hoffman
!> \date    29 Aug 2016
!> \details
!>  This routine interpolated from vertices to cell center values using
!>  Wachspress functions in MPAS operators.
!
!-----------------------------------------------------------------------
   subroutine li_interpolate_vertex_to_cell_2d(meshPool, vertexValue, ce
      use mpas_geometry_utils

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: meshPool  !< Input: mesh obje

      real(kind=RKIND), dimension(:,:), pointer, intent(in) :: vertexVal

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      real(kind=RKIND), dimension(:,:), intent(out) :: cellValue  !< val

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      ! Pool pointers
      real(kind=RKIND), dimension(:,:), pointer :: wachspressWeightVerte
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: verticesOnCell
      integer, pointer :: nCells, maxEdges
      integer :: iCell, iVertex, v
      integer :: nVerticesOnThisCell

      ! Get pool stuff
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'maxEdges', maxEdges)
      call mpas_pool_get_array(meshPool, 'wachspressWeightVertex', wachs
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'verticesOnCell', verticesOnCel

      cellValue(:,:) = 0.0_RKIND
      do iCell = 1, nCells
         nVerticesOnThisCell = nEdgesOnCell(iCell)
         do v = 1, nVerticesOnThisCell
            iVertex = verticesOnCell(v, iCell)
            cellValue(:, iCell) = cellValue(:, iCell) + wachspressWeight
         enddo
      end do

   !--------------------------------------------------------------------
   end subroutine li_interpolate_vertex_to_cell_2d


!***********************************************************************
!
!  subroutine li_cells_to_vertices_1dfield_using_kiteAreas
!
!> \brief   Converts a 1d scalar field from cells to vertices
!> \author  Matt Hoffman
!> \date    21 May 2012
!> \details
!>  This routine converts a 1d scalar field from cells to vertices.
!>  It will give garbage values on obtuse triangles!  But it does work
!>  on periodic meshes.
!>  TODO: It would be more efficient to calculate the weights once on in
!>  perform the interp. in this routine.
!-----------------------------------------------------------------------
   subroutine li_cells_to_vertices_1dfield_using_kiteAreas(meshPool, fie
      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: &
         meshPool          !< Input: mesh information
      real (kind=RKIND), dimension(:), intent(in) :: &
         fieldCells    !< Input: field on cells

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      real (kind=RKIND), dimension(:), intent(out) :: &
         fieldVertices    !< Input: field on vertices

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      real (kind=RKIND), dimension(:,:), pointer :: kiteAreasOnVertex
      integer, dimension(:,:), pointer :: cellsOnVertex
      integer, pointer :: nVertices, vertexDegree
      integer :: iCell, icell2, iVertex, cellIndex
      real (kind=RKIND) :: fVertexAccum, baryweight, weightAccum

      ! Get needed items from mesh pool
      call mpas_pool_get_dimension(meshPool, 'nVertices', nVertices)
      call mpas_pool_get_dimension(meshPool, 'vertexDegree', vertexDegre

      call mpas_pool_get_array(meshPool, 'kiteAreasOnVertex', kiteAreasO
      call mpas_pool_get_array(meshPool, 'cellsOnVertex', cellsOnVertex)

      ! Calculate h on vertices using barycentric interpolation
      do iVertex = 1, nVertices  ! Loop over vertices
        fVertexAccum = 0.0_RKIND
        weightAccum = 0.0_RKIND
        ! Loop over cells on this vertex
        do iCell = 1, vertexDegree
          cellIndex = cellsOnVertex(iCell, iVertex)
          baryweight = 0.0_RKIND
          do iCell2 = 1, vertexDegree
            if (iCell2 /= icell) baryweight = baryweight + 0.5_RKIND * k
          enddo
          fVertexAccum = fVertexAccum + baryweight * fieldCells(cellInde
          weightAccum = weightAccum + kiteAreasOnVertex(iCell, iVertex) 
        enddo
        fieldVertices(iVertex) = fVertexAccum / weightAccum  ! I assume 
      enddo

   end subroutine li_cells_to_vertices_1dfield_using_kiteAreas


!***********************************************************************
!
!  subroutine li_calculate_layerThickness
!
!> \brief   Calculates the thickness of each layer, given the total thic
!> \author  William Lipscomb
!> \date    16 Feb 2016
!> \details
!> This routine calculates layerThickness in each cell and column,
!> given thickness in each cell. The calculation is very simple, but is
!> packaged in a subroutine to ensure that it is done the same way
!> in different parts of the code.
!-----------------------------------------------------------------------

   subroutine li_calculate_layerThickness(meshPool, thickness, layerThic

     !-----------------------------------------------------------------
     !
     ! input variables
     !
     !-----------------------------------------------------------------

     type (mpas_pool_type), intent(in) :: &
          meshPool                                     !< Input: mesh ob

     real(kind=RKIND), dimension(:), intent(in) :: &
          thickness                                    !< Input: ice thi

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

     real(kind=RKIND), dimension(:,:), intent(out) :: &
          layerThickness                               !< Output: thickn

     !-----------------------------------------------------------------
     !
     ! local variables
     !
     !-----------------------------------------------------------------

     integer, pointer :: &
          nCells,                    & ! number of cells
          nVertLevels                  ! number of vertical layers

     real (kind=RKIND), dimension(:), pointer :: &
          layerThicknessFractions      ! fractional thickness in each la

     integer :: iCell, k

     call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
     call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)

     call mpas_pool_get_array(meshPool, 'layerThicknessFractions', layer

     do iCell = 1, nCells
        do k = 1, nVertLevels
           layerThickness(k,iCell) = thickness(iCell) * layerThicknessFr
        enddo
     enddo

   end subroutine li_calculate_layerThickness


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine li_compute_gradient_2d
!
!> \brief  compute the gradient of a 2D scalar field
!> \author Matt Hoffman, William Lipscomb
!> \date   April 2015, Feb 2018
!> \details
!>  This routine computes the x and y coordinates of the gradient of a
!>  2D scalar field. The gradient is located at cell centers.
!>  Modified from a version in sea ice incremental remapping.
!
!-----------------------------------------------------------------------

  subroutine li_compute_gradient_2d(&
       meshPool,                     &
       field,                        &
       xGrad,  yGrad,                &
       err)

    !-----------------------------------------------------------------
    ! input variables
    !-----------------------------------------------------------------
    type (mpas_pool_type), intent(in) :: &
         meshPool                                     !< Input: mesh obj

    real(kind=RKIND), dimension(:), intent(in) :: &
         field               !< Input: scalar field defined at cell cent

    !-----------------------------------------------------------------
    ! input/output variables
    !-----------------------------------------------------------------

    !-----------------------------------------------------------------
    ! output variables
    !-----------------------------------------------------------------
    real(kind=RKIND), dimension(:), intent(out) :: &
         xGrad, & !< Output: gradient in x-direction
         yGrad    !< Output: gradient in y-direction

    integer, intent(out) :: err            !< Output: error flag

    !-----------------------------------------------------------------
    ! local variables
    !-----------------------------------------------------------------
    integer, pointer :: &
         nCells,           & !< number of cells
         maxEdges            !< max number of edges per cell

    integer, dimension(:), pointer :: &
         nEdgesOnCell        !< number of edges per cell

    integer, dimension(:,:), pointer ::  &
         edgesOnCell,      & !< index for each edge of a given cell
         cellsOnCell,      & !< index for each cell neighbor of a given 
         cellsOnEdge         !< index for each cell neighbor of a given 

    real(kind=RKIND), dimension(:), pointer :: &
         dcEdge              !< distance between the 2 cell centers on e

    real(kind=RKIND), dimension(:,:,:), pointer ::  &
         coeffs_reconstruct   !< coefficients for reconstructing the gra
                             !<  given normal components on edges

    integer :: iCell, iEdge, iEdgeOnCell, iCellNeighbor

    real(kind=RKIND) :: &
         signGradient      ! = 1 or -1, depending on which direction is 

    real(kind=RKIND), dimension(:), allocatable ::   &
         normalGrad  ! normal components of the gradient, defined on cel

    err = 0

    ! get needed variables
    call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
    call mpas_pool_get_dimension(meshPool, 'maxEdges', maxEdges)
    call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
    call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
    call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
    call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
    call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
    call mpas_pool_get_array(meshPool, 'coeffs_reconstruct', coeffs_reco

    ! find dimensions and allocate arrays
    allocate(normalGrad(maxEdges))

    ! initialize the gradient
    xGrad(:) = 0.0_RKIND
    yGrad(:) = 0.0_RKIND

    ! loop over cells
    do iCell = 1, nCells

       ! initialize normal gradient components on edges of this cell
       normalGrad(:) = 0.0_RKIND

       ! loop over edges of this cell
       do iEdgeOnCell = 1, nEdgesOnCell(iCell)

          iCellNeighbor = cellsOnCell(iEdgeOnCell, iCell)

          ! compute the normal component of the gradient on this edge
          if (iCellNeighbor >= 1 .and. iCellNeighbor <= nCells) then ! t
             iEdge = edgesOnCell(iEdgeOnCell,iCell)
             if (iCell == cellsOnEdge(1,iEdge)) then
                signGradient =  1.0_RKIND
             else
                signGradient = -1.0_RKIND
             end if
             normalGrad(iEdgeOnCell) = signGradient * (field(iCellNeighb
          else   ! there is no cell neighbor on this edge
             ! set gradient component = 0
             normalGrad(iEdgeOnCell) = 0.0_RKIND
          endif

          ! add the contribution of this normal component to the reconst
          ! gradient at the cell center (in global x/y/z coordinates)
          xGrad(iCell) = xGrad(iCell) + coeffs_reconstruct(1,iEdgeOnCell
          yGrad(iCell) = yGrad(iCell) + coeffs_reconstruct(2,iEdgeOnCell
       enddo  ! iEdgeOnCell

    enddo  ! iCell

    ! cleanup
    deallocate(normalGrad)

  end subroutine li_compute_gradient_2d


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine li_init_barycentric_weights_vertex
!
!> \brief  compute barycentric weights for interpolating cells to vertic
!> \author Matt Hoffman
!> \date   May 2023
!> \details
!>  This routine uses a framework routine to compute the barycentric
!>  weights for interpolating from cells to vertices
!
!-----------------------------------------------------------------------

    subroutine li_init_barycentric_weights_vertex(block, err)

      use mpas_geometry_utils, only: mpas_calculate_barycentric_weights_

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (block_type), intent(inout) :: &
         block          !< Input/Output: block object

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err            !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: scratchPool
      integer :: iCell, iLevel, i, iVertex, err_tmp
      integer, pointer :: nVertices
      character (len=StrKIND), pointer :: config_velocity_solver
      character (len=StrKIND), pointer :: config_sia_tangent_slope_calcu
      logical, pointer :: config_SGH
      character (len=StrKIND), pointer :: config_SGH_tangent_slope_calcu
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
      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', con
      call mpas_pool_get_config(liConfigs, 'config_sia_tangent_slope_cal
      call mpas_pool_get_config(liConfigs, 'config_SGH', config_SGH)
      call mpas_pool_get_config(liConfigs, 'config_SGH_tangent_slope_cal
      call mpas_pool_get_field(scratchPool, 'vertexIndices', vertexIndic
      call mpas_pool_get_dimension(meshPool, 'nVertices', nVertices)

      if ( &
          (trim(config_velocity_solver) == 'sia' .and. &
           trim(config_sia_tangent_slope_calculation) == 'from_vertex_ba
          .or. &
          (config_SGH .and. trim(config_SGH_tangent_slope_calculation) =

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
                 // "'config_SGH_tangent_slope_calculation' " &
                 // "does NOT work across the periodicity in periodic me
                 // "of the mesh.", MPAS_LOG_WARN)
         endif
         call mpas_deallocate_scratch_field(vertexIndicesField, .true.)

      endif

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_init_barycent
      endif

  end subroutine li_init_barycentric_weights_vertex


!***********************************************************************
!***********************************************************************
! Private subroutines:
!***********************************************************************
!***********************************************************************



end module li_setup
