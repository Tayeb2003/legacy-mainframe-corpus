! Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_mask
!
!> \MPAS land-ice mask calculations
!> \author Matt Hoffman
!> \date   10 May 2012
!> \details
!>  This module contains the routines for calculating masks for land ice
!>
!
!-----------------------------------------------------------------------

module li_mask

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timer
   use li_setup

   implicit none

   !--------------------------------------------------------------------
   !
   ! Public parameters
   !
   !--------------------------------------------------------------------
   integer, parameter :: li_mask_ValueIce                   =  32
      !< Giving this the highest current value so it is obvious during v
   integer, parameter :: li_mask_ValueDynamicIce            =   2
   integer, parameter :: li_mask_ValueFloating              =   4
   integer, parameter :: li_mask_ValueMargin                =   8  ! Thi
   integer, parameter :: li_mask_ValueDynamicMargin         =  16  ! Thi
   integer, parameter :: li_mask_ValueInitialIceExtent      =   1
   integer, parameter :: li_mask_ValueAlbanyActive          =  64  ! The
   integer, parameter :: li_mask_ValueAlbanyMarginNeighbor  = 128  ! Thi
   integer, parameter :: li_mask_ValueGroundingLine         = 256
      !< This is grounded cell that has a floating neighbor, or vertex/e

   !--------------------------------------------------------------------
   !
   ! Public member functions
   !
   !--------------------------------------------------------------------
   ! all subroutines and functions in this module are public!


   ! interfaces without a suffix return logicals
   ! interfaces with names that end with '_int' return 0/1
   ! TODO Eventually we may decide to only keep and maintain one of thes

   interface li_mask_is_ice
      module procedure li_mask_is_ice_logout_1d
      module procedure li_mask_is_ice_logout_0d
   end interface


   interface li_mask_is_ice_int
      module procedure li_mask_is_ice_intout_1d
      module procedure li_mask_is_ice_intout_0d
   end interface


   interface li_mask_is_dynamic_ice
      module procedure li_mask_is_dynamic_ice_logout_1d
      module procedure li_mask_is_dynamic_ice_logout_0d
   end interface


   interface li_mask_is_albany_active
      module procedure li_mask_is_albany_active_logout_1d
      module procedure li_mask_is_albany_active_logout_0d
   end interface


   interface li_mask_is_dynamic_ice_int
      module procedure li_mask_is_dynamic_ice_intout_1d
      module procedure li_mask_is_dynamic_ice_intout_0d
   end interface


   interface li_mask_is_margin
      module procedure li_mask_is_margin_logout_1d
      module procedure li_mask_is_margin_logout_0d
   end interface


   interface li_mask_is_dynamic_margin
      module procedure li_mask_is_dynamic_margin_logout_1d
      module procedure li_mask_is_dynamic_margin_logout_0d
   end interface


   interface li_mask_is_dynamic_margin_int
      module procedure li_mask_is_dynamic_margin_intout_1d
      module procedure li_mask_is_dynamic_margin_intout_0d
   end interface


   interface li_mask_is_albany_margin_neighbor
      module procedure li_mask_is_albany_margin_neighbor_logout_1d
      module procedure li_mask_is_albany_margin_neighbor_logout_0d
   end interface


   interface li_mask_is_floating_ice
      module procedure li_mask_is_floating_ice_logout_1d
      module procedure li_mask_is_floating_ice_logout_0d
   end interface


   interface li_mask_is_floating_ice_int
      module procedure li_mask_is_floating_ice_intout_1d
      module procedure li_mask_is_floating_ice_intout_0d
   end interface

   interface li_mask_is_grounded_ice
      module procedure li_mask_is_grounded_ice_logout_1d
      module procedure li_mask_is_grounded_ice_logout_0d
   end interface

   interface li_mask_is_initial_ice
      module procedure li_mask_is_initial_ice_logout_1d
      module procedure li_mask_is_initial_ice_logout_0d
   end interface

   interface li_mask_is_grounded_ice_int
      module procedure li_mask_is_grounded_ice_intout_1d
      module procedure li_mask_is_grounded_ice_intout_0d
   end interface

   interface li_mask_is_grounding_line
      module procedure li_mask_is_grounding_line_logout_1d
      module procedure li_mask_is_grounding_line_logout_0d
   end interface

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------



!***********************************************************************

contains



!***********************************************************************
!
!  routine li_calculate_mask_init
!
!> \brief   Calculates masks for land ice for info needed from initial c
!> \author  Matt Hoffman
!> \date    25 June 2012
!> \details
!>  This routine Calculates masks for land ice for info needed from init
!
!-----------------------------------------------------------------------

   subroutine li_calculate_mask_init(geometryPool, err)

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
      type (mpas_pool_type), intent(inout) :: &
         geometryPool          !< Input/Output: geometry information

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
      integer, dimension(:), pointer :: cellMask
      real(KIND=RKIND), dimension(:), pointer :: thickness
      logical, pointer :: config_do_restart

      err = 0

      ! Assign pointers and variables
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)

      call mpas_pool_get_config(liConfigs, 'config_do_restart', config_d

      if (config_do_restart .eqv. .false.) then  ! We only want to set t
                                                 ! but not during a rest
         ! Initialize cell mask to 0 everywhere before we assign anythin
         cellMask = 0
         where (thickness > 0.0_RKIND)
            cellMask = ior(cellMask, li_mask_ValueInitialIceExtent)
         end where
      endif

   !--------------------------------------------------------------------

   end subroutine li_calculate_mask_init



!***********************************************************************
!
!  routine land_ice_calculate_mask
!
!> \brief   Calculates masks for land ice
!> \author  Matt Hoffman
!> \date    10 May 2012
!> \details
!>  This routine Calculates masks for land ice.
!
!-----------------------------------------------------------------------

   subroutine li_calculate_mask(meshPool, velocityPool, geometryPool, er

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         meshPool          !< Input: mesh information

      type (mpas_pool_type), intent(inout) :: &
         velocityPool          !< Input: velocity information

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(inout) :: &
         geometryPool          !< Input/Output: geometry information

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
      integer, pointer :: nCells, nVertices, nEdges, vertexDegree
      integer, pointer :: nVertInterfaces
      real(KIND=RKIND), dimension(:), pointer :: thickness, bedTopograph
      integer, dimension(:), pointer :: nEdgesOnCell, cellMask, vertexMa
      integer, dimension(:,:), pointer :: cellsOnCell, cellsOnVertex, ce
      real (kind=RKIND), pointer :: config_ice_density, config_ocean_den
            config_sea_level, config_dynamic_thickness
      character (len=StrKIND), pointer :: config_velocity_solver

      integer :: i, j, iCell
      logical :: isMargin
      logical :: isAlbanyMarginNeighbor
      logical :: aCellOnVertexHasIce, aCellOnVertexHasNoIce, aCellOnVert
         aCellOnVertexIsFloating, aCellOnVertexIsAlbanyActive
      logical :: aCellOnVertexIsGrounded
      logical :: aCellOnEdgeHasIce, aCellOnEdgeHasNoIce, aCellOnEdgeHasD
         aCellOnEdgeIsFloating
      logical :: aCellOnEdgeIsGrounded
      integer :: numCellsOnVertex
      integer :: numDiriDynamicCells, numDiriNondynamicCells, numExtende
      logical :: validVertex
      real (kind=RKIND) :: thinnestNeighborHeight
      integer :: iCellNeighbor
      logical :: openOceanNeighbor

      call mpas_timer_start('calculate mask')

      err = 0

      ! Assign pointers and variables
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nVertices', nVertices)
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'vertexDegree', vertexDegre
      call mpas_pool_get_dimension(meshPool, 'nVertInterfaces', nVertInt

      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(meshPool, 'cellsOnVertex', cellsOnVertex)
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)

      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
      call mpas_pool_get_array(geometryPool, 'vertexMask', vertexMask, t
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)

      call mpas_pool_get_config(liConfigs, 'config_ice_density', config_
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', confi
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_config(liConfigs, 'config_dynamic_thickness', c
      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', con

      if ( .not. ((trim(config_velocity_solver) == 'sia') .or. (trim(con
         call mpas_pool_get_array(velocityPool, 'dirichletVelocityMask',
      endif

      ! ====
      ! Calculate cellMask values===========================
      ! ====

      !call mpas_timer_start('calculate mask cell')
      ! Set mask to 0 everywhere, but need to preserve bits the initial 
      do i=1, nCells
        cellMask(i) = iand(cellMask(i), li_mask_ValueInitialIceExtent)
      enddo

      ! Identify cells with ice
      where (thickness > 0)
          cellMask = ior(cellMask, li_mask_ValueIce)
      end where

      ! Is it floating? (ice thickness equal to floatation is considered
      ! For now floating ice and grounded ice are mutually exclusive.
      ! This may change if a grounding line parameterization is added.
      where (  li_mask_is_ice(cellMask) .and. (config_ice_density / conf
               (config_sea_level - bedTopography) )
          cellMask = ior(cellMask, li_mask_ValueFloating)
      end where

      ! Identify the margin
      ! For a cell, we define the margin as the last cell with ice (the 
      do i=1,nCells
          if (li_mask_is_ice(cellMask(i))) then
              isMargin = .false.
              do j=1,nEdgesOnCell(i) ! Check if any neighbors are non-ic
                  isMargin = ( isMargin .or. (.not. li_mask_is_ice(cellM
              enddo
              if (isMargin) then
                 cellMask(i) = ior(cellMask(i), li_mask_ValueMargin)
              endif
          endif
      enddo

      ! Identify cells where the ice is above the ice dynamics thickness
      where ( thickness > config_dynamic_thickness )
         cellMask = ior(cellMask, li_mask_ValueDynamicIce)
      end where
      ! Exclude floating margin cells that are thinner than all their no
       do i=1,nCells
          if (li_mask_is_margin(cellMask(i)) .and. li_mask_is_floating_i
              openOceanNeighbor = .false.
              thinnestNeighborHeight = 1.0e36_RKIND
              do j=1,nEdgesOnCell(i) ! Find height of thickest neighbor
                 iCellNeighbor = cellsOnCell(j,i)
                 if (thickness(iCellNeighbor) > 0.0_RKIND .and. .not. li
                    thinnestNeighborHeight = min(thinnestNeighborHeight,
                 endif
                 if ((bedTopography(iCellNeighbor) < config_sea_level) .
                    openOceanNeighbor = .true.
                 endif
              enddo
              if ((openOceanNeighbor) .and. (thickness(i) < 0.95_RKIND *
                 ! Consider this NOT dynamic if the ice shelf margin is 
                 ! Only do this for a non-dynamic cell adjacent to open 
                 ! (if the floating cell was marked as a margin because 
                 !  we want to still consider it as dynamic)
                 cellMask(i) = iand(cellMask(i), not(li_mask_ValueDynami
              endif
          endif
      enddo

      ! Identify cells that Albany would consider as active
      if ( (trim(config_velocity_solver) == 'L1L2') .or. &
           (trim(config_velocity_solver) == 'FO') .or. &
           (trim(config_velocity_solver) == 'Stokes') ) then
         ! HO external FEM dycore
         ! Identify cells where the ice is above the ice dynamics thickn
         where ( li_mask_is_dynamic_ice(cellMask) .and.    &  ! same as 
                 (maxval(dirichletVelocityMask(1:nVertInterfaces-1, :), 
                    ! locations set as lateral b.c.  We don't want to co
                    ! so we ignore the basal level
            cellMask = ior(cellMask, li_mask_ValueAlbanyActive)
         end where
      endif

      ! Identify the dynamic margin
      ! For a cell, we define the dynamic margin as the last cell with d
      ! (the cell is dynamic and at least one neighboring cell is not dy
      do i=1,nCells
          if (li_mask_is_dynamic_ice(cellMask(i))) then
              isMargin = .false.
              do j=1,nEdgesOnCell(i) ! Check if any neighbors are not dy
                  isMargin = ( isMargin .or. (.not. li_mask_is_dynamic_i
              enddo
              if (isMargin) then
                 cellMask(i) = ior(cellMask(i), li_mask_ValueDynamicMarg
              endif
          endif
      enddo

      ! Identify first cell outside of active albany extent
      if ( (trim(config_velocity_solver) == 'L1L2') .or. &
           (trim(config_velocity_solver) == 'FO') .or. &
           (trim(config_velocity_solver) == 'Stokes') ) then
         do i=1,nCells
            if ( (.not. li_mask_is_albany_active(cellMask(i)))) then  ! 
              isAlbanyMarginNeighbor = .false.
              do j=1,nEdgesOnCell(i) ! Check if any neighbors are dynami
                  isAlbanyMarginNeighbor = ( isAlbanyMarginNeighbor .or.
              enddo
              if (isAlbanyMarginNeighbor) then
                 cellMask(i) = ior(cellMask(i), li_mask_ValueAlbanyMargi
              endif
          endif
         enddo
      endif

      ! Identify the grounding line
      ! For a cell, we define the GL as a grounded cell with ice with at
      do i=1,nCells
          if (li_mask_is_grounded_ice(cellMask(i))) then  ! only need to
              do j=1,nEdgesOnCell(i) ! Check if any neighbors are floati
                 iCellNeighbor = cellsOnCell(j,i)
                 if (li_mask_is_floating_ice(cellMask(iCellNeighbor)) .o
                       ((bedTopography(iCellNeighbor) < config_sea_level
                    cellMask(i) = ior(cellMask(i), li_mask_ValueGroundin
                 endif
                 cycle  ! no need to look at additional neighbors
              enddo
          endif
      enddo

      !call mpas_timer_stop('calculate mask cell')

      ! ====
      ! Calculate vertexMask values based on cellMask values============
      ! ====
      ! Bit: Vertices with ice are ones with at least one adjacent cell 
      ! Bit: Vertices with dynamic ice are ones with at least one adjace
      ! Bit: Floating vertices have at least one neighboring cell floati
      ! Bit: Vertices on margin are vertices with at least one neighbori
      !      and at least one neighboring cell without ice
      ! Bit: Vertices on dynamic margin are vertices with at least one n
      !      dynamic ice and at least one neighboring cell without dynam
      ! NOTE: Vertices are only considered 'valid' if they have three va
      !       cells (i.e., the cells exist in the mesh).  This allows ex
      !       vertexMask to get information about triangles in the Delau
      !       (This is done in a way which does not assume vertexMask==3
      ! Bit: GL is a vertex with at least one neighboring cell grounded 

      !call mpas_timer_start('calculate mask vertex')

      vertexMask = 0
      do i = 1,nVertices
          aCellOnVertexHasIce = .false.
          aCellOnVertexHasNoIce = .false.
          aCellOnVertexHasDynamicIce = .false.
          aCellOnVertexHasNoDynamicIce = .false.
          aCellOnVertexIsFloating = .false.
          aCellOnVertexIsGrounded = .false.
          do j = 1, vertexDegree  ! vertexDegree is usually 3 (e.g. CVT 
              iCell = cellsOnVertex(j,i)
              aCellOnVertexHasIce = (aCellOnVertexHasIce .or. li_mask_is
              aCellOnVertexHasNoIce = (aCellOnVertexHasNoIce .or. (.not.
              aCellOnVertexHasDynamicIce = (aCellOnVertexHasDynamicIce .
              aCellOnVertexHasNoDynamicIce = (aCellOnVertexHasNoDynamicI
              aCellOnVertexIsFloating = (aCellOnVertexIsFloating .or. li
              aCellOnVertexIsGrounded = (aCellOnVertexIsGrounded .or. li
          end do
          if (aCellOnVertexHasIce) then
             vertexMask(i) = ior(vertexMask(i), li_mask_ValueIce)
          endif
          if (aCellOnVertexHasDynamicIce) then
             vertexMask(i) = ior(vertexMask(i), li_mask_ValueDynamicIce)
          endif
          if (aCellOnVertexIsFloating) then
             vertexMask(i) = ior(vertexMask(i), li_mask_ValueFloating)
          endif
          if (aCellOnVertexIsFloating .and. aCellOnVertexIsGrounded) the
             vertexMask(i) = ior(vertexMask(i), li_mask_ValueGroundingLi
          endif
          if (aCellOnVertexHasIce .and. aCellOnVertexHasNoIce) then
             vertexMask(i) = ior(vertexMask(i), li_mask_ValueMargin)
             ! vertex with both 1+ ice cell and 1+ non-ice cell as neigh
          endif
          if (aCellOnVertexHasDynamicIce .and. aCellOnVertexHasNoDynamic
             vertexMask(i) = ior(vertexMask(i), li_mask_ValueDynamicMarg
             ! vertex with both 1+ dynamic ice cell(s) and 1+ non-dynami
          endif
      end do


      ! Re-loop over vertices for information only needed by Albany
      ! This is 10x more expensive to conditionally include in the above
      if ( (trim(config_velocity_solver) == 'L1L2') .or. &
           (trim(config_velocity_solver) == 'FO') .or. &
           (trim(config_velocity_solver) == 'Stokes') ) then
         do i = 1,nVertices
            aCellOnVertexIsAlbanyActive = .false.
            numCellsOnVertex = 0
            validVertex = .false.
            numDiriDynamicCells = 0
            numDiriNondynamicCells = 0
            numExtendedCells = 0
            do j = 1, vertexDegree  ! vertexDegree is usually 3 (e.g. CV
               iCell = cellsOnVertex(j,i)
               if (iCell < nCells+1) then
                  numCellsOnVertex = numCellsOnVertex + 1
               endif
               aCellOnVertexIsAlbanyActive = (aCellOnVertexIsAlbanyActiv

               !if (li_mask_is_dynamic_ice(cellMask(iCell)) .and. .not. 
               !!< this finds diri cells

               if ( (maxval(dirichletVelocityMask(1:nVertInterfaces-1, i
                       (li_mask_is_dynamic_ice(cellMask(iCell)) ) ) then
                       numDiriDynamicCells = numDiriDynamicCells + 1
               elseif ( (maxval(dirichletVelocityMask(1:nVertInterfaces-
                       (.not. li_mask_is_dynamic_ice(cellMask(iCell)) ) 
                       numDiriNondynamicCells = numDiriNondynamicCells +
               elseif (li_mask_is_albany_margin_neighbor(cellMask(iCell)
                       numExtendedCells = numExtendedCells + 1
               endif
            end do
            if (numCellsOnVertex == vertexDegree) validVertex = .true.
            if (aCellOnVertexIsAlbanyActive .and. validVertex)  vertexMa
            if ( (numDiriDynamicCells == 1) .and. (numDiriNondynamicCell
                 (numExtendedCells == 1) .and. validVertex) then
               ! This is a special case needed for MISMIP
               vertexMask(i) = ior(vertexMask(i), li_mask_ValueAlbanyAct
               vertexMask(i) = ior(vertexMask(i), li_mask_ValueAlbanyMar
            endif
         end do  ! vertices loop
      endif  ! HO velocity solver

      !call mpas_timer_stop('calculate mask vertex')

      ! ====
      ! Calculate edgeMask values based on cellMask values==============
      ! ====
      ! Bit: Edges with ice are ones with at least one adjacent cell wit
      ! Bit: Edges with dynamic ice are ones with at least one adjacent 
      ! Bit: Floating Edges have at least one neighboring cell floating
      ! Bit: Edges on margin are edges with one neighboring cell with ic
      ! Bit: Edges on dynamic margin are edges with one neighboring cell
      !      one neighboring cell without dynamic ice
      ! Bit: GL is an edge with one cell grounded ice and one cell float

      !call mpas_timer_start('calculate mask edge')

      edgeMask = 0
      do i = 1,nEdges
          aCellOnEdgeHasIce = .false.
          aCellOnEdgeHasNoIce = .false.
          aCellOnEdgeHasDynamicIce = .false.
          aCellOnEdgeHasNoDynamicIce = .false.
          aCellOnEdgeIsFloating = .false.
          aCellOnEdgeIsGrounded = .false.
          do j = 1, 2
              iCell = cellsOnEdge(j,i)
              aCellOnEdgeHasIce = (aCellOnEdgeHasIce .or. li_mask_is_ice
              aCellOnEdgeHasNoIce = (aCellOnEdgeHasNoIce .or. (.not. li_
              aCellOnEdgeHasDynamicIce = (aCellOnEdgeHasDynamicIce .or. 
              aCellOnEdgeHasNoDynamicIce = (aCellOnEdgeHasNoDynamicIce .
              aCellOnEdgeIsFloating = (aCellOnEdgeIsFloating .or. li_mas
              aCellOnEdgeIsGrounded = (aCellOnEdgeIsGrounded .or. li_mas
          end do
          if (aCellOnEdgeHasIce) then
             edgeMask(i) = ior(edgeMask(i), li_mask_ValueIce)
          endif
          if (aCellOnEdgeHasDynamicIce) then
             edgeMask(i) = ior(edgeMask(i), li_mask_ValueDynamicIce)
             edgeMask(i) = ior(edgeMask(i), li_mask_ValueAlbanyActive)
             !< Note: Albany does not use edgeMask, but setting this any
          endif
          if (aCellOnEdgeIsFloating) then
             edgeMask(i) = ior(edgeMask(i), li_mask_ValueFloating)
          endif
          if (aCellOnEdgeIsFloating .and. aCellOnEdgeIsGrounded) then
             edgeMask(i) = ior(edgeMask(i), li_mask_ValueGroundingLine)
          endif
          if (aCellOnEdgeHasIce .and. aCellOnEdgeHasNoIce) then
             edgeMask(i) = ior(edgeMask(i), li_mask_ValueMargin)
          endif
          if (aCellOnEdgeHasDynamicIce .and. aCellOnEdgeHasNoDynamicIce)
             edgeMask(i) = ior(edgeMask(i), li_mask_ValueDynamicMargin)
          endif

      end do
      !call mpas_timer_stop('calculate mask edge')

      ! vertexMask and edgeMask needs halo updates before they can be us

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_calculate_mas
      endif

      call mpas_timer_stop('calculate mask')

   !--------------------------------------------------------------------
   end subroutine li_calculate_mask


!***********************************************************************
!
!  routine li_calculate_extrapolate_floating_edgemask
!
!> \brief   Extrapolates floating edges forward as needed by external FE
!> \author  Matt Hoffman
!> \date    29 January 2015
!> \details
!>  External FEM dycores include the first non-ice cells in their mesh. 
!>  also use a mask to apply floating lateral boundary conditions on edg
!>  Because they include extra cell center locations in their meshes, th
!>  edges connecting these extra nodes will not be covered by the standa
!>  MPAS edge mask.  This routine deals with this problem by 'extrapolat
!>  the floating edge mask forward to cover the edges connecting these e
!>  It does so by looping over edges, and setting as floating any edge t
!>  at least one neighboring vertex that is 'floating'.  This makes use 
!>  convention that "Floating vertices have at least one neighboring cel
!
!-----------------------------------------------------------------------

   subroutine li_calculate_extrapolate_floating_edgemask(meshPool, verte

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: &
         meshPool          !< Input: mesh information
      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      integer, dimension(:), intent(inout) :: &
         vertexMask          !< Input/Output: vertexMask

      integer, dimension(:), intent(inout) :: &
         floatingEdges          !< Input/Output: 0/1 mask of floating ed

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      integer, dimension(:,:), pointer :: verticesOnEdge
      integer, pointer :: nEdges
      integer :: iEdge

      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_array(meshPool, 'verticesOnEdge', verticesOnEdg

      ! Build floatingEdges mask that is extended forward one extra edge
      do iEdge = 1, nEdges
         floatingEdges(iEdge) = maxval(li_mask_is_floating_ice_int(verte
      enddo

      ! Now includes vertices that include 2 cells with ice and one exte
      ! This will be when the two cells with ice were Dirichlet cells
   end subroutine li_calculate_extrapolate_floating_edgemask


   ! ===================================
   ! Functions for decoding bitmasks - will work with cellMask, edgeMask
   ! ===================================
   ! Only adding the minimum needed for now.  These should be added as n
   ! functions with names that include '_logout' return logical types
   !    -- these should be used with 'if' and 'where' statements
   ! functions with names that include '_intout' return integers types w
   !    -- these should be used when multiplying against numeric arrays


   ! -- Functions that check for presence of ice --
   function li_mask_is_ice_logout_1d(mask)
      integer, dimension(:), intent(in) :: mask
      logical, dimension(size(mask)) :: li_mask_is_ice_logout_1d

      li_mask_is_ice_logout_1d = (iand(mask, li_mask_ValueIce) == li_mas
   end function li_mask_is_ice_logout_1d

   function li_mask_is_ice_logout_0d(mask)
      integer, intent(in) :: mask
      logical :: li_mask_is_ice_logout_0d

      li_mask_is_ice_logout_0d = (iand(mask, li_mask_ValueIce) == li_mas
   end function li_mask_is_ice_logout_0d


   function li_mask_is_ice_intout_1d(mask)
      integer, dimension(:), intent(in) :: mask
      integer, dimension(size(mask)) :: li_mask_is_ice_intout_1d

      li_mask_is_ice_intout_1d = iand(mask, li_mask_ValueIce) / li_mask_
   end function li_mask_is_ice_intout_1d

   function li_mask_is_ice_intout_0d(mask)
      integer, intent(in) :: mask
      integer :: li_mask_is_ice_intout_0d

      li_mask_is_ice_intout_0d = iand(mask, li_mask_ValueIce) / li_mask_
   end function li_mask_is_ice_intout_0d


   ! -- Functions that check for presence of dynamic ice --
   function li_mask_is_dynamic_ice_logout_1d(mask)
      integer, dimension(:), intent(in) :: mask
      logical, dimension(size(mask)) :: li_mask_is_dynamic_ice_logout_1d

      li_mask_is_dynamic_ice_logout_1d = (iand(mask, li_mask_ValueDynami
   end function li_mask_is_dynamic_ice_logout_1d

   function li_mask_is_dynamic_ice_logout_0d(mask)
      integer, intent(in) :: mask
      logical :: li_mask_is_dynamic_ice_logout_0d

      li_mask_is_dynamic_ice_logout_0d = (iand(mask, li_mask_ValueDynami
   end function li_mask_is_dynamic_ice_logout_0d

   function li_mask_is_dynamic_ice_intout_1d(mask)
      integer, dimension(:), intent(in) :: mask
      integer, dimension(size(mask)) :: li_mask_is_dynamic_ice_intout_1d

      li_mask_is_dynamic_ice_intout_1d = iand(mask, li_mask_ValueDynamic
   end function li_mask_is_dynamic_ice_intout_1d

   function li_mask_is_dynamic_ice_intout_0d(mask)
      integer, intent(in) :: mask
      integer :: li_mask_is_dynamic_ice_intout_0d

      li_mask_is_dynamic_ice_intout_0d = iand(mask, li_mask_ValueDynamic
   end function li_mask_is_dynamic_ice_intout_0d


   ! -- Functions that check for presence of margin --
   function li_mask_is_margin_logout_1d(mask)
      integer, dimension(:), intent(in) :: mask
      logical, dimension(size(mask)) :: li_mask_is_margin_logout_1d

      li_mask_is_margin_logout_1d = (iand(mask, li_mask_ValueMargin) == 
   end function li_mask_is_margin_logout_1d

   function li_mask_is_margin_logout_0d(mask)
      integer, intent(in) :: mask
      logical :: li_mask_is_margin_logout_0d

      li_mask_is_margin_logout_0d = (iand(mask, li_mask_ValueMargin) == 
   end function li_mask_is_margin_logout_0d


   ! -- Functions that check for presence of active albany --
   function li_mask_is_albany_active_logout_1d(mask)
      integer, dimension(:), intent(in) :: mask
      logical, dimension(size(mask)) :: li_mask_is_albany_active_logout_

      li_mask_is_albany_active_logout_1d = (iand(mask, li_mask_ValueAlba
   end function li_mask_is_albany_active_logout_1d

   function li_mask_is_albany_active_logout_0d(mask)
      integer, intent(in) :: mask
      logical :: li_mask_is_albany_active_logout_0d

      li_mask_is_albany_active_logout_0d = (iand(mask, li_mask_ValueAlba
   end function li_mask_is_albany_active_logout_0d


   ! -- Functions that check for presence of dynamic margin --
   function li_mask_is_dynamic_margin_logout_1d(mask)
      integer, dimension(:), intent(in) :: mask
      logical, dimension(size(mask)) :: li_mask_is_dynamic_margin_logout

      li_mask_is_dynamic_margin_logout_1d = (iand(mask, li_mask_ValueDyn
   end function li_mask_is_dynamic_margin_logout_1d

   function li_mask_is_dynamic_margin_logout_0d(mask)
      integer, intent(in) :: mask
      logical :: li_mask_is_dynamic_margin_logout_0d

      li_mask_is_dynamic_margin_logout_0d = (iand(mask, li_mask_ValueDyn
   end function li_mask_is_dynamic_margin_logout_0d

   function li_mask_is_dynamic_margin_intout_1d(mask)
      integer, dimension(:), intent(in) :: mask
      integer, dimension(size(mask)) :: li_mask_is_dynamic_margin_intout

      li_mask_is_dynamic_margin_intout_1d = iand(mask, li_mask_ValueDyna
   end function li_mask_is_dynamic_margin_intout_1d

   function li_mask_is_dynamic_margin_intout_0d(mask)
      integer, intent(in) :: mask
      integer :: li_mask_is_dynamic_margin_intout_0d

      li_mask_is_dynamic_margin_intout_0d = iand(mask, li_mask_ValueDyna
   end function li_mask_is_dynamic_margin_intout_0d


   ! -- Functions that check for presence of albany margin neighbor --
   function li_mask_is_albany_margin_neighbor_logout_1d(mask)
      integer, dimension(:), intent(in) :: mask
      logical, dimension(size(mask)) :: li_mask_is_albany_margin_neighbo

      li_mask_is_albany_margin_neighbor_logout_1d = (iand(mask, li_mask_
         li_mask_ValueAlbanyMarginNeighbor)
   end function li_mask_is_albany_margin_neighbor_logout_1d

   function li_mask_is_albany_margin_neighbor_logout_0d(mask)
      integer, intent(in) :: mask
      logical :: li_mask_is_albany_margin_neighbor_logout_0d

      li_mask_is_albany_margin_neighbor_logout_0d = (iand(mask, li_mask_
         li_mask_ValueAlbanyMarginNeighbor)
   end function li_mask_is_albany_margin_neighbor_logout_0d


   ! -- Functions that check for presence of floating ice --
   function li_mask_is_floating_ice_logout_1d(mask)
      integer, dimension(:), intent(in) :: mask
      logical, dimension(size(mask)) :: li_mask_is_floating_ice_logout_1

      li_mask_is_floating_ice_logout_1d = (iand(mask, li_mask_ValueFloat
   end function li_mask_is_floating_ice_logout_1d

   function li_mask_is_floating_ice_logout_0d(mask)
      integer, intent(in) :: mask
      logical :: li_mask_is_floating_ice_logout_0d

      li_mask_is_floating_ice_logout_0d = (iand(mask, li_mask_ValueFloat
   end function li_mask_is_floating_ice_logout_0d

   function li_mask_is_floating_ice_intout_1d(mask)
      integer, dimension(:), intent(in) :: mask
      integer, dimension(size(mask)) :: li_mask_is_floating_ice_intout_1

      li_mask_is_floating_ice_intout_1d = iand(mask, li_mask_ValueFloati
   end function li_mask_is_floating_ice_intout_1d

   function li_mask_is_floating_ice_intout_0d(mask)
      integer, intent(in) :: mask
      integer :: li_mask_is_floating_ice_intout_0d

      li_mask_is_floating_ice_intout_0d = iand(mask, li_mask_ValueFloati
   end function li_mask_is_floating_ice_intout_0d

   ! -- Functions that check for presence of grounded ice --
   function li_mask_is_grounded_ice_logout_1d(mask)
      integer, dimension(:), intent(in) :: mask
      logical, dimension(size(mask)) :: li_mask_is_grounded_ice_logout_1

      li_mask_is_grounded_ice_logout_1d = ( (iand(mask, li_mask_ValueFlo
                                .and. (li_mask_is_ice(mask)) )
   end function li_mask_is_grounded_ice_logout_1d

   function li_mask_is_grounded_ice_logout_0d(mask)
      integer, intent(in) :: mask
      logical :: li_mask_is_grounded_ice_logout_0d

      li_mask_is_grounded_ice_logout_0d = ( (iand(mask, li_mask_ValueFlo
                                .and. (li_mask_is_ice(mask)) )
   end function li_mask_is_grounded_ice_logout_0d

   function li_mask_is_grounded_ice_intout_1d(mask)
      integer, dimension(:), intent(in) :: mask
      integer, dimension(size(mask)) :: li_mask_is_grounded_ice_intout_1

      where( li_mask_is_ice(mask) )
        li_mask_is_grounded_ice_intout_1d = int(mask*0 + 1) - ( iand(mas
      elsewhere
        li_mask_is_grounded_ice_intout_1d = 0
      endwhere
   end function li_mask_is_grounded_ice_intout_1d

   function li_mask_is_grounded_ice_intout_0d(mask)
      integer, intent(in) :: mask
      integer :: li_mask_is_grounded_ice_intout_0d

      if( li_mask_is_ice(mask) )then
        li_mask_is_grounded_ice_intout_0d = 1 - ( iand(mask, li_mask_Val
      else
        li_mask_is_grounded_ice_intout_0d = 0
      endif
   end function li_mask_is_grounded_ice_intout_0d

   function li_mask_is_grounding_line_logout_1d(mask)
      integer, dimension(:), intent(in) :: mask
      logical, dimension(size(mask)) :: li_mask_is_grounding_line_logout

      li_mask_is_grounding_line_logout_1d = (iand(mask, li_mask_ValueGro
   end function li_mask_is_grounding_line_logout_1d

   function li_mask_is_grounding_line_logout_0d(mask)
      integer, intent(in) :: mask
      logical :: li_mask_is_grounding_line_logout_0d

      li_mask_is_grounding_line_logout_0d = (iand(mask, li_mask_ValueGro
   end function li_mask_is_grounding_line_logout_0d

   function li_mask_is_initial_ice_logout_1d(mask)
      integer, dimension(:), intent(in) :: mask
      logical, dimension(size(mask)) :: li_mask_is_initial_ice_logout_1d

      li_mask_is_initial_ice_logout_1d = (iand(mask, li_mask_ValueInitia
   end function li_mask_is_initial_ice_logout_1d

   function li_mask_is_initial_ice_logout_0d(mask)
      integer, intent(in) :: mask
      logical :: li_mask_is_initial_ice_logout_0d

      li_mask_is_initial_ice_logout_0d = (iand(mask, li_mask_ValueInitia
   end function li_mask_is_initial_ice_logout_0d



!***********************************************************************
! Private subroutines:
!***********************************************************************

! - no private subroutines - (module is not declared private)


end module li_mask

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||

