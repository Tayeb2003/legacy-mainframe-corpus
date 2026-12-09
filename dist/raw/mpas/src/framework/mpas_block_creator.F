! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!***********************************************************************
!
!  mpas_block_creator
!
!> \brief   This module is responsible for the intial creation and setup
!> \author  Doug Jacobsen
!> \date    05/31/12
!> \details 
!> This module provides routines for the creation of blocks, with both a
!> arbitrary number of blocks per processor and an arbitrary number of h
!> each block. The provided routines also setup the exchange lists for e
!> block.
!
!-----------------------------------------------------------------------

#define REPORT_FIELD_ALLOCATION(F,B) ! call field_allocate_mesg(F, B)
#define REPORT_TOTAL_ALLOCATION(B) ! call total_allocated_mesg(B)

module mpas_block_creator

   use mpas_dmpar
   use mpas_block_decomp
   use mpas_hash
   use mpas_sort
   use mpas_derived_types
   use mpas_domain_routines
   use mpas_field_routines
   use mpas_pool_routines
   use mpas_log

   contains

!***********************************************************************
!
!  routine mpas_block_creator_setup_blocks_and_0halo_cells
!
!> \brief   Initializes the list of blocks, and determines 0 halo cell i
!> \author  Doug Jacobsen
!> \date    05/31/12
!> \details 
!>  This routine sets up the linked list of blocks, and creates the
!>  indexToCellID field for the 0 halo. The information required to setu
!>  structures is provided as input in cellList, blockID, blockStart, an
!>  blockCount.
!
!-----------------------------------------------------------------------

   subroutine mpas_block_creator_setup_blocks_and_0halo_cells(nHalos, do
     integer, intent(in) :: nHalos !< Input: Number of halos for cell fi
     type (domain_type), pointer :: domain !< Input: Domain information
     type (field1dInteger), pointer :: indexToCellID !< Input/Output: in
     integer, dimension(:), intent(in) :: cellList !< Input: List of cel
     integer, dimension(:), intent(in) :: blockID !< Input: List of bloc
     integer, dimension(:), intent(in) :: blockStart !< Input: Indices o
     integer, dimension(:), intent(in) :: blockCount !< Input: Number of
 
     type (block_type), pointer :: blockCursor
     type (field1dInteger), pointer :: fieldCursor
 
     integer :: i
     integer :: nBlocks
 
     nBlocks = size(blockID)

     ! Setup first block
     allocate(domain % blocklist)
     nullify(domain % blocklist % prev)
     nullify(domain % blocklist % next)
  
     ! Setup first block field
     allocate(indexToCellID)
     nullify(indexToCellID % next)
 
     ! Loop over blocks
     blockCursor => domain % blocklist
     fieldCursor => indexToCellID
     do i = 1, nBlocks
       ! Initialize block information
       blockCursor % blockID = blockID(i)
       blockCursor % localBlockID = i - 1
       blockCursor % domain => domain
  
       ! Link to block, and setup array size
       fieldCursor % block => blockCursor
       fieldCursor % dimSizes(1) = blockCount(i)
 
       ! Initialize exchange lists
       call mpas_dmpar_init_multihalo_exchange_list(fieldCursor % sendLi
       call mpas_dmpar_init_multihalo_exchange_list(fieldCursor % recvLi
       call mpas_dmpar_init_multihalo_exchange_list(fieldCursor % copyLi
 
       ! Allocate array, and copy indices into array
       allocate(fieldCursor % array(fieldCursor % dimSizes(1)))
       fieldCursor % array(:) = cellList(blockStart(i)+1:blockStart(i)+b
       call mpas_quicksort(fieldCursor % dimSizes(1), fieldCursor % arra
  
       ! Advance cursors, and create new blocks as needed
       if(i < nBlocks) then
         allocate(blockCursor % next)
         allocate(fieldCursor % next)
 
         blockCursor % next % prev => blockCursor

         blockCursor => blockCursor % next
         fieldCursor => fieldCursor % next
       end if
 
       ! Nullify next pointers
       nullify(blockCursor % next)
       nullify(fieldCursor % next)
     end do
   end subroutine mpas_block_creator_setup_blocks_and_0halo_cells!}}}

!***********************************************************************
!
!  routine mpas_block_creator_build_0halo_cell_fields
!
!> \brief   Initializes 0 halo cell based fields requried to work out ha
!> \author  Doug Jacobsen
!> \date    05/31/12
!> \details 
!>  This routine uses the previously setup 0 halo cell field, and the bl
!>  data read in by other routhers to determine all of the connectivity 
!>  halo cell fields on all blocks on a processor.
!
!-----------------------------------------------------------------------

   subroutine mpas_block_creator_build_0halo_cell_fields(nHalos, indexTo
              nEdgesOnCellBlock, cellsOnCellBlock, verticesOnCellBlock, 
              indexToCellID_0Halo, nEdgesOnCell_0Halo, cellsOnCell_0Halo
              verticesOnCell_0Halo, edgesOnCell_0Halo)!{{{
     integer, intent(in) :: nHalos !< Input: Number of halos for cell fi
     type(field1dInteger), pointer :: indexToCellIDBlock !< Input: Block
     type(field1dInteger), pointer :: nEdgesOnCellBlock !< Input: Block 
     type(field2dInteger), pointer :: cellsOnCellBlock !< Input: Block o
     type(field2dInteger), pointer :: verticesOnCellBlock !< Input: Bloc
     type(field2dInteger), pointer :: edgesOnCellBlock !< Input: Block o

     type(field1dInteger), pointer :: indexToCellID_0Halo !< Input: 0-Ha
     type(field1dInteger), pointer :: nEdgesOnCell_0Halo !< Output: nEdg
     type(field2dInteger), pointer :: cellsOnCell_0Halo !< Output: cells
     type(field2dInteger), pointer :: verticesOnCell_0Halo !< Output: ve
     type(field2dInteger), pointer :: edgesOnCell_0Halo !< Output: edges

     type(field1dInteger), pointer :: indexCursor, nEdgesCursor
     type(field2dInteger), pointer :: cellsOnCellCursor, verticesOnCellC

     integer, dimension(:), pointer :: sendingHaloLayers

     integer :: nCellsInBlock, maxEdges

     ! Only sending from halo layer 1 for setup
     allocate(sendingHaloLayers(1))
     sendingHaloLayers(1) = 1

     maxEdges = cellsOnCellBlock % dimSizes(1)

     ! Build exchange list from the block of read in data to each block'
     call mpas_dmpar_get_exch_list(1, indexToCellIDBlock, indexToCellID_

     ! Setup header fields if at least 1 block exists
     allocate(nEdgesOnCell_0Halo)
     nullify(nEdgesOncell_0Halo % next)

     allocate(cellsOnCell_0Halo)
     nullify(cellsOnCell_0Halo % next)
  
     allocate(verticesOnCell_0Halo)
     nullify(verticesOnCell_0Halo % next)
  
     allocate(edgesOnCell_0Halo)
     nullify(edgesOnCell_0Halo % next)

     ! Loop over blocks
     indexCursor => indexToCellID_0Halo
     nEdgesCursor => nEdgesOnCell_0Halo
     cellsOnCellCursor => cellsOnCell_0Halo
     verticesOnCellCursor => verticesOnCell_0Halo
     edgesOnCellCursor => edgesOnCell_0Halo
     do while(associated(indexCursor))
       nCellsInBlock = indexCursor % dimSizes(1)

       ! Link to block structure
       nEdgesCursor % block => indexCursor % block
       cellsOnCellCursor % block => indexCursor % block
       verticesOnCellCursor % block => indexCursor % block
       edgesOnCellCursor % block => indexCursor % block

       ! Setup array sizes
       nEdgesCursor % dimSizes(1) = nCellsInBlock
       cellsOnCellCursor % dimSizes(1) = maxEdges
       cellsOnCellCursor % dimSizes(2) = nCellsInBlock
       verticesOnCellCursor % dimSizes(1) = maxEdges
       verticesOnCellCursor % dimSizes(2) = nCellsInBlock
       edgesOnCellCursor % dimSizes(1) = maxEdges
       edgesOnCellCursor % dimSizes(2) = nCellsInBlock

       ! Link exchange lists
       nEdgesCursor % sendList => indexCursor % sendList
       nEdgesCursor % recvList => indexCursor % recvList
       nEdgesCursor % copyList => indexCursor % copyList
       cellsOnCellCursor % sendList => indexCursor % sendList
       cellsOnCellCursor % recvList => indexCursor % recvList
       cellsOnCellCursor % copyList => indexCursor % copyList
       verticesOnCellCursor % sendList => indexCursor % sendList
       verticesOnCellCursor % recvList => indexCursor % recvList
       verticesOnCellCursor % copyList => indexCursor % copyList
       edgesOnCellCursor % sendList => indexCursor % sendList
       edgesOnCellCursor % recvList => indexCursor % recvList
       edgesOnCellCursor % copyList => indexCursor % copyList

       ! Allocate arrays
       allocate(nEdgesCursor % array(nEdgesCursor % dimSizes(1)))
       allocate(cellsOnCellCursor % array(cellsOnCellCursor % dimSizes(1
       allocate(verticesOnCellCursor % array(verticesOnCellCursor % dimS
       allocate(edgesOnCellCursor % array(edgesOnCellCursor % dimSizes(1
       
       ! Create new blocks and advance cursors as needed
       indexCursor => indexCursor % next
       if(associated(indexCursor)) then
         allocate(nEdgesCursor % next)
         allocate(cellsOnCellCursor % next)
         allocate(verticesOnCellCursor % next)
         allocate(edgesOnCellCursor % next)

         nEdgesCursor => nEdgesCursor % next
         cellsOnCellCursor => cellsOnCellCursor % next
         verticesOnCellCursor => verticesOnCellCursor % next
         edgesOnCellCursor => edgesOnCellCursor % next

       end if

       ! Nullify next pointers
       nullify(nEdgesCursor % next)
       nullify(cellsOnCellCursor % next)
       nullify(verticesOnCellCursor % next)
       nullify(edgesOnCellCursor % next)
     end do ! indexCursor loop over blocks

     ! Communicate data from read in blocks to each block's fields
     call mpas_dmpar_alltoall_field(nEdgesOnCellBlock, nEdgesOnCell_0Hal
     call mpas_dmpar_alltoall_field(cellsOnCellBlock, cellsOnCell_0Halo,
     call mpas_dmpar_alltoall_field(verticesOnCellBlock, verticesOnCell_
     call mpas_dmpar_alltoall_field(edgesOnCellBlock, edgesOnCell_0Halo,
   end subroutine mpas_block_creator_build_0halo_cell_fields!}}}

!***********************************************************************
!
!  routine mpas_block_creator_build_0_and_1halo_edge_fields
!
!> \brief   Initializes 0 and 1 halo edge based fields requried to work 
!> \author  Doug Jacobsen
!> \date    05/31/12
!> \details 
!>  This routine uses the previously setup 0 halo cell fields, and the b
!>  data read in by other routhers to determine which edges are in a blo
!>  0 and 1 halo for all blocks on a processor.
!>  NOTE: This routine can be used on either edges or vertices
!
!-----------------------------------------------------------------------

   subroutine mpas_block_creator_build_0_and_1halo_edge_fields(nHalos, i
     integer, intent(in) :: nHalos !< Input: Number of halos for cell fi
     type (field1dInteger), pointer :: indexToEdgeIDBlock !< Input: inde
     type (field2dInteger), pointer :: cellsOnEdgeBlock !< Input: cellsO
     type (field1dInteger), pointer :: indexToCellID_0Halo !< Input: ind
     type (field1dInteger), pointer :: nEdgesOnCell_0Halo !< Input: nEdg
     type (field2dInteger), pointer :: edgesOnCell_0Halo !< Input: edges
     type (field1dInteger), pointer :: indexToEdgeID_0Halo !< Output: in
     type (field2dInteger), pointer :: cellsOnEdge_0Halo !< Output: Cell
     type (field1dInteger), pointer :: nEdgesSolve !< Output: Array with

     type (field0dInteger), pointer :: offSetField, edgeLimitField
     type (field1dInteger), pointer :: haloIndices

     type (field0dInteger), pointer :: offSetCursor, edgeLimitCursor
     type (field1dInteger), pointer :: indexToCellCursor, indexToEdgeCur
     type (field2dInteger), pointer :: edgesOnCellCursor, cellsOnEdgeCur

     integer, dimension(:), pointer :: localEdgeList
     integer, dimension(:), pointer :: sendingHaloLayers
     integer :: nEdgesLocal, nCellsInBlock, maxEdges, edgeDegree
     integer :: haloStart

     ! Setup sendingHaloLayers
     allocate(sendingHaloLayers(1))
     sendingHaloLayers(1) = 1

     ! Get dimension information
     maxEdges = edgesOnCell_0Halo % dimSizes(1)
     edgeDegree = cellsOnEdgeBlock % dimSizes(1)

     ! Setup initial block for each field
     allocate(cellsOnEdge_0Halo)
     allocate(indexToEdgeID_0Halo)

     nullify(cellsOnEdge_0Halo % next)
     nullify(indexToEdgeID_0Halo % next)

     ! Loop over blocks
     indexToCellCursor => indexToCellID_0Halo
     edgesOnCellCursor => edgesOnCell_0Halo
     nEdgesCursor => nEdgesOnCell_0Halo
     indexToEdgeCursor => indexToEdgeID_0Halo
     cellsOnEdgeCursor => cellsOnEdge_0Halo
     do while(associated(indexToCellCursor))
       ! Determine number of cells in block
       nCellsInBlock = indexToCellCursor % dimSizes(1)

       ! Determine all edges in block
       call mpas_block_decomp_all_edges_in_block(maxEdges, nCellsInBlock

       ! Setup indexToEdge block
       indexToEdgeCursor % block => indexToCellCursor % block
       indexToEdgeCursor % dimSizes(1) = nEdgesLocal
       allocate(indexToEdgeCursor % array(indexToEdgeCursor % dimSizes(1
       indexToEdgeCursor % array(:) = localEdgeList(:)

       ! Setup cellsOnEdge block
       cellsOnEdgeCursor % block => indexToCellCursor % block
       cellsOnEdgeCursor % dimSizes(1) = edgeDegree
       cellsOnEdgeCursor % dimSizes(2) = nEdgesLocal
       allocate(cellsOnEdgeCursor % array(cellsOnEdgeCursor % dimSizes(1

       ! Setup exchange lists
       call mpas_dmpar_init_multihalo_exchange_list(indexToEdgeCursor % 
       call mpas_dmpar_init_multihalo_exchange_list(indexToEdgeCursor % 
       call mpas_dmpar_init_multihalo_exchange_list(indexToEdgeCursor % 

       ! Link exchange lists
       cellsOnEdgeCursor % sendList => indexToEdgeCursor % sendList
       cellsOnEdgeCursor % recvList => indexToEdgeCursor % recvList
       cellsOnEdgeCursor % copyList => indexToEdgeCursor % copyList
       
       ! Remove localEdgeList array
       deallocate(localEdgeList)

       ! Advance cursors, and create new blocks if needed
       indexToCellCursor => indexToCellCursor % next
       edgesOnCellCursor => edgesOnCellCursor % next
       nEdgescursor => nEdgesCursor % next
       if(associated(indexToCellCursor)) then
         allocate(indexToEdgeCursor % next)
         indexToEdgeCursor => indexToEdgeCursor % next

         allocate(cellsOnEdgeCursor % next)
         cellsOnEdgeCursor => cellsOnEdgeCursor % next
       end if

       ! Nullify next pointers
       nullify(indexToEdgeCursor % next)
       nullify(cellsOnEdgeCursor % next)
     end do ! indexToCursor loop over blocks

     ! Build exchangel ists from read in blocks to owned blocks.
     call mpas_dmpar_get_exch_list(1, indexToEdgeIDBlock, indexToEdgeID_

     ! Perform all to all to get owned block data
     call mpas_dmpar_alltoall_field(cellsOnEdgeBlock, cellsOnEdge_0Halo,

     ! Setup first block's fields if there is at least 1 block.
     if(associated(indexToEdgeID_0Halo)) then
       allocate(haloIndices)
       allocate(offSetField)
       allocate(edgeLimitField)
       allocate(nEdgesSolve)
     else
       nullify(haloIndices)
       nullify(offSetField)
       nullify(edgeLimitField)
       nullify(nEdgesSolve)
     end if

     ! Loop over blocks
     indexToEdgeCursor => indexToEdgeID_0Halo
     cellsOnEdgeCursor => cellsOnEdge_0Halo
     indexToCellCursor => indexToCellID_0Halo
     haloCursor => haloIndices
     offSetCursor => offSetField
     edgeLimitCursor => edgeLimitField
     nEdgesSolveCursor => nEdgesSolve
     do while(associated(indexToEdgeCursor))
       ! Determine 0 and 1 halo edges
       call mpas_block_decomp_partitioned_edge_list(indexToCellCursor % 
                                                    edgeDegree, indexToE
                                                    indexToEdgeCursor % 

       ! Link blocks                                                
       haloCursor % block => indexToEdgeCursor % block
       offSetCursor % block => indexToEdgeCursor % block
       edgeLimitCursor % block => indexToEdgeCursor % block
       nEdgesSolveCursor % block => indexToEdgeCursor % block

       ! Setup haloIndices
       haloCursor % dimSizes(1) = indexToEdgeCursor % dimSizes(1) - (hal
       allocate(haloCursor % array(haloCursor % dimSizes(1)))
       haloCursor % array(:) = indexToEdgeCursor % array(haloStart:index

       ! Link exchange lists
       haloCursor % sendList => indexToEdgeCursor % sendList
       haloCursor % recvList => indexToEdgeCursor % recvList
       haloCursor % copyList => indexToEdgeCursor % copyList

       ! Determine offSet and limit on 0 halo edges for exchange list cr
       offSetCursor % scalar = haloStart - 1
       edgeLimitCursor % scalar = haloStart - 1

       ! Setup nEdgesSolve
       nEdgesSolveCursor % dimSizes(1) = nHalos+2 
       allocate(nEdgesSolveCursor % array(nEdgesSolve % dimSizes(1)))
       nEdgesSolveCursor % array = -1
       nEdgesSolveCursor % array(1) = haloStart - 1
       nEdgesSolveCursor % array(2) = indexToEdgeCursor % dimSizes(1)

       ! Advance cursors, and create new blocks if needed
       indexToEdgeCursor => indexToEdgeCursor % next
       cellsOnEdgeCursor => cellsOnEdgeCursor % next
       indexToCellCursor => indexToCellCursor % next
       if(associateD(indexToEdgeCursor)) then
         allocate(haloCursor % next)
         haloCursor => haloCursor % next

         allocate(offSetcursor % next)
         offSetCursor => offSetCursor % next

         allocate(edgeLimitCursor % next)
         edgeLimitCursor => edgeLimitCursor % next

         allocate(nEdgesSolveCursor % next)
         nEdgesSolveCursor => nEdgesSolveCursor % next
       end if

       ! Nullify next pointers
       nullify(haloCursor % next)
       nullify(offSetCursor % next)
       nullify(edgeLimitCursor % next)
       nullify(nEdgesSolveCursor % next)
     end do

     ! Create exchange lists from 0 halo to 1 haloedges 
     call mpas_dmpar_get_exch_list(1, indexToEdgeID_0Halo, haloIndices, 

     ! Deallocate fields that are not needed anymore.
     call mpas_deallocate_field(haloIndices)
     call mpas_deallocate_field(offSetField)
     call mpas_deallocate_field(edgeLimitCursor)
     deallocate(sendingHaloLayers)

   end subroutine mpas_block_creator_build_0_and_1halo_edge_fields!}}}

!***********************************************************************
!
!  routine mpas_block_creator_build_cell_halos
!
!> \brief   Builds cell halos
!> \author  Doug Jacobsen
!> \date    05/31/12
!> \details 
!>  This routine uses the previously setup 0 halo cell fields to determi
!>  which cells fall in each halo layer for a block. During this process
!>  halo's exchange lists are created. This process is performed for all
!>  a processor.
!
!-----------------------------------------------------------------------

   subroutine mpas_block_creator_build_cell_halos(nHalos, indexToCellID,
     integer, intent(in) :: nHalos !< Input: Number of halos for cell fi
     type (field1dInteger), pointer :: indexToCellID !< Input/Output: in
     type (field1dInteger), pointer :: nEdgesOnCell !< Input/Output: nEd
     type (field2dInteger), pointer :: cellsOnCell !< Input/Output: cell
     type (field2dInteger), pointer :: verticesOnCell !< Input/Output: v
     type (field2dInteger), pointer :: edgesOnCell !< Input/Output: edge
     type (field1dInteger), pointer :: nCellsSolve !< Output: Field with

     type (dm_info), pointer :: dminfo

     type (field1dInteger), pointer :: haloIndices

     type (field0dInteger), pointer :: offSetCursor, cellLimitCursor
     type (field1dInteger), pointer :: indexCursor, nEdgesCursor, haloCu
     type (field2dInteger), pointer :: cellsOnCellCursor, verticesOnCell

     type (field0dInteger), pointer :: offSetField
     type (field0dInteger), pointer :: cellLimitField

     integer, dimension(:), pointer :: sendingHaloLayers
     integer, dimension(:), pointer :: field1dArrayHolder
     integer, dimension(:,:), pointer :: field2dArrayHolder

     type (graph), pointer :: blockGraph, blockGraphWithHalo

     integer :: nCellsInBlock, nCellsInHalo, maxEdges
     integer :: iHalo

     dminfo => indexToCellID % block % domain % dminfo
     allocate(sendingHaloLayers(1))

     ! Setup header fields
     allocate(nCellsSolve)
     allocate(cellLimitField)
     allocate(offSetField)

     nullify(nCellsSolve % next)
     nullify(cellLimitField % next)
     nullify(offSetField % next)

     ! Loop over blocks
     offSetCursor => offsetField
     cellLimitCursor => cellLimitField
     indexCursor => indexToCellID
     nCellsSolveCursor => nCellsSolve
     do while (associated(indexCursor))
       ! Setup offset
       offSetCursor % scalar = indexCursor % dimSizes(1)
       offSetCursor % block => indexCursor % block

       ! Setup nCellsSolve
       nCellsSolveCursor % dimSizes(1) = nHalos+1
       allocate(nCellsSolveCursor % array(nCellsSolveCursor % dimSizes(1
       nCellsSolveCursor % array(1) = indexCursor % dimSizes(1)
       nCellsSolveCursor % block => indexCursor % block

       ! Setup owned cellLimit
       cellLimitCursor % scalar = indexCursor % dimSizes(1)
       cellLimitCursor % block => indexCursor % block

       ! Advance cursors and create new blocks if needed
       indexCursor => indexCursor % next
       if(associated(indexCursor)) then
         allocate(offSetCursor % next)
         offSetCursor => offSetCursor % next

         allocate(nCellsSolveCursor % next)
         nCellsSolveCursor => nCellsSolveCursor % next

         allocate(cellLimitCursor % next)
         cellLimitCursor => cellLimitCursor % next
       end if

       ! Nullify next pointers
       nullify(offSetCursor % next)
       nullify(nCellssolveCursor % next)
       nullify(cellLimitCursor % next)
     end do

     ! Loop over halos
     do iHalo = 1, nHalos
       ! Sending halo layer is the current halo
       sendingHaloLayers(1) = iHalo

       if(associated(indexToCellID)) then
         allocate(haloIndices)
         nullify(haloIndices % next)
       else
         nullify(haloIndices)
       end if

       ! Loop over blocks
       indexCursor => indexToCellID
       nEdgesCursor => nEdgesOnCell
       cellsOnCellCursor => cellsOnCell
       verticesOnCellCursor => verticesOnCell
       edgesOnCellCursor => edgesOnCell
       haloCursor => haloIndices
       offSetCursor => offSetField
       do while(associated(indexCursor))
         ! Determine block dimensions
         nCellsInBlock = indexCursor % dimSizes(1)
         maxEdges = cellsOnCellCursor % dimSizes(1)

         ! Setup offSet
         offSetCursor % scalar = nCellsInBlock 

         ! Setup block graphs
         allocate(blockGraphWithHalo)
         allocate(blockGraph)
         allocate(blockGraph % vertexID(nCellsInBlock))
         allocate(blockGraph % nAdjacent(nCellsInBlock))
         allocate(blockGraph % adjacencyList(maxEdges, nCellsInBlock))

         blockGraph % nVertices = nCellsInBlock
         blockGraph % nVerticesTotal = nCellsInBlock
         blockGraph % maxDegree = maxEdges
         blockGraph % ghostStart = nCellsInBlock + 1

         blockGraph % vertexID(:) = indexCursor % array(:)
         blockGraph % nAdjacent(:) = nEdgesCursor % array(:)
         blockGraph % adjacencyList(:,:) = cellsOnCellCursor % array(:,:

         ! Determine all cell id's with the next halo added
         call mpas_block_decomp_add_halo(dminfo, blockGraph, blockGraphW

         ! Setup haloIndices
         haloCursor % dimSizes(1) = blockGraphWithHalo % nVerticesTotal 
         allocate(haloCursor % array(haloCursor % dimSizes(1)))
         haloCursor % array(:) = blockGraphWithHalo % vertexID(blockGrap
         call mpas_quicksort(haloCursor % dimSizes(1), haloCursor % arra
         haloCursor % sendList => indexCursor % sendList
         haloCursor % recvList => indexCursor % recvList
         haloCursor % copyList => indexCursor % copyList
         haloCursor % block => indexCursor % block

         ! Deallocate block graphs
         deallocate(blockGraphWithHalo % vertexID)
         deallocate(blockGraphWithHalo % nAdjacent)
         deallocate(blockGraphWithHalo % adjacencyList)
         deallocate(blockGraphWithHalo)

         deallocate(blockGraph % vertexID)
         deallocate(blockGraph % nAdjacent)
         deallocate(blockGraph % adjacencyList)
         deallocate(blockGraph)

         ! Advance cursors and create new block if needed
         indexCursor => indexCursor % next
         nEdgesCursor => nEdgesCursor % next
         cellsOnCellCursor => cellsOnCellCursor % next
         verticesOnCellCursor => verticesOnCellCursor % next
         edgesOnCellCursor => edgesOnCellCursor % next
         offSetCursor => offSetCursor % next
         if(associated(indexCursor)) then
           allocate(haloCursor % next)
           haloCursor => haloCursor % next
         end if
         ! Nullify next pointer
         nullify(haloCursor % next)
       end do ! indexCursor loop over blocks

       ! Create exchange lists for current halo layer
       call mpas_dmpar_get_exch_list(iHalo, indexToCellID, haloIndices, 

       ! Loop over blocks
       indexCursor => indexToCellID
       nEdgesCursor => nEdgesOnCell
       cellsOnCellCursor => cellsOnCell
       verticesOnCellCursor => verticesOnCell
       edgesOnCellCursor => edgesOnCell
       haloCursor => haloIndices
       nCellsSolveCursor => nCellsSolve
       do while(associated(indexCursor))
         ! Determine block dimensions
         nCellsInBlock = indexCursor % dimSizes(1)
         nCellsInHalo = haloCursor % dimSizes(1) 

         ! Setup new layer's nCellsSolve
         nCellsSolveCursor % array(iHalo+1) = nCellsInBlock + nCellsInHa

         ! Copy cell indices into indexToCellID field
         field1dArrayHolder => indexCursor % array
         indexCursor % dimSizes(1) = nCellsSolveCursor % array(iHalo+1)
         allocate(indexCursor % array(indexCursor % dimSizes(1)))
         indexCursor % array(1:nCellsInBlock) = field1dArrayHolder(:)
         indexCursor % array(nCellsInBlock+1:nCellsSolveCursor % array(i
         deallocate(field1dArrayHolder)

         ! Allocate space in nEdgesOnCell
         field1dArrayHolder => nEdgesCursor % array
         nEdgesCursor % dimSizes(1) = nCellsSolveCursor % array(iHalo+1)
         allocate(nEdgesCursor % array(nEdgesCursor % dimSizes(1)))
         nEdgesCursor % array = -1
         nEdgesCursor % array(1:nCellsInBlock) = field1dArrayHolder(:)
         deallocate(field1dArrayHolder)

         ! Allocate space in cellsOnCell
         field2dArrayHolder => cellsOnCellCursor % array
         cellsOnCellCursor  % dimSizes(2) = nCellsSolveCursor % array(iH
         allocate(cellsOnCellCursor % array(cellsOnCellCursor % dimSizes
         cellsOnCellCursor % array = -1
         cellsOnCellCursor % array(:,1:nCellsInBlock) = field2dArrayHold
         deallocate(field2dArrayHolder)

         ! Allocate space in verticesOnCell
         field2dArrayHolder => verticesOnCellCursor % array
         verticesOnCellCursor  % dimSizes(2) = nCellsSolveCursor % array
         allocate(verticesOnCellCursor % array(verticesOnCellCursor % di
         verticesOnCellCursor % array = -1
         verticesOnCellCursor % array(:,1:nCellsInBlock) = field2dArrayH
         deallocate(field2dArrayHolder)

         ! Allocate space in edgesOnCell
         field2dArrayHolder => edgesOnCellCursor % array
         edgesOnCellCursor  % dimSizes(2) = nCellsSolveCursor % array(iH
         allocate(edgesOnCellCursor % array(edgesOnCellCursor % dimSizes
         edgesOnCellCursor % array = -1
         edgesOnCellCursor % array(:,1:nCellsInBlock) = field2dArrayHold
         deallocate(field2dArrayHolder)
        
         indexCursor => indexCursor % next
         nEdgesCursor => nEdgesCursor % next
         cellsOnCellCursor => cellsOnCellCursor % next
         verticesOnCellCursor => verticesOnCellCursor % next
         edgesOnCellCursor => edgesOnCellCursor % next
         haloCursor => haloCursor % next
         nCellsSolveCursor => nCellsSolveCursor % next
       end do

       ! Perform allToAll communications
       call mpas_dmpar_alltoall_field(indexToCellID, indexToCellID, send
       call mpas_dmpar_alltoall_field(nEdgesOnCell, nEdgesOncell, sendin
       call mpas_dmpar_alltoall_field(cellsOnCell, cellsOnCell, sendingH
       call mpas_dmpar_alltoall_field(verticesOnCell, verticesOnCell, se
       call mpas_dmpar_alltoall_field(edgesOnCell, edgesOnCell, sendingH

       ! Deallocate haloindices field
       call mpas_deallocate_field(haloIndices)
     end do ! iHalo loop over nHalos

     ! Deallocate array and field.
     deallocate(sendingHaloLayers)
     call mpas_deallocate_field(offSetField)
     call mpas_deallocate_field(cellLimitField)

   end subroutine mpas_block_creator_build_cell_halos!}}}

!***********************************************************************
!
!  routine mpas_block_creator_build_edge_halos
!
!> \brief   Builds edge halos
!> \author  Doug Jacobsen
!> \date    05/31/12
!> \details 
!>  This routine uses the previously setup 0 and 1 edge fields and 0 hal
!>  which edges fall in each halo layer for a block. During this process
!>  halo's exchange lists are created. This process is performed for all
!>  a processor. 
!>  NOTE: This routine can be used on either edges or edges
!
!-----------------------------------------------------------------------

   subroutine mpas_block_creator_build_edge_halos(nHalos, indexToCellID,
     integer, intent(in) :: nHalos !< Input: Number of halos for cell fi
     type (field1dInteger), pointer :: indexToCellID !< Input: indexToCe
     type (field1dInteger), pointer :: nEdgesOnCell !< Input: nEdgesOnCe
     type (field1dInteger), pointer :: nCellsSolve !< Input: nCellsSolve
     type (field2dInteger), pointer :: edgesOnCell !< Input/Output: edge
     type (field1dInteger), pointer :: indexToEdgeID !< Input/Output: in
     type (field2dInteger), pointer :: cellsOnEdge !< Output: cellsOnEdg
     type (field1dInteger), pointer :: nEdgesSolve !< Input/Output: nEdg

     type (field0dInteger), pointer :: offSetField, edgeLimitField
     type (field1dInteger), pointer :: haloIndices

     type (field0dInteger), pointer :: offSetCursor, edgeLimitCursor
     type (field1dInteger), pointer :: nEdgesCursor, nCellsSolveCursor, 
     type (field2dInteger), pointer :: edgesOnCellCursor, cellsOnEdgeCur

     integer, dimension(:), pointer :: sendingHaloLayers
     integer, dimension(:), pointer :: array1dHolder, localEdgeList
     integer, dimension(:,:), pointer :: array2dHolder

     integer :: iHalo, iBlock, i, j
     integer :: nBlocks, nCellsInBlock, nEdgesLocal, haloSize
     integer :: maxEdges, edgeDegree

     type (hashtable), dimension(:), pointer :: edgeList

     ! Determine dimensions
     maxEdges = edgesOnCell % dimSizes(1)
     edgeDegree = cellsOnEdge % dimSizes(1)

     ! Allocate some needed arrays and fields
     allocate(sendingHaloLayers(1))

     allocate(haloIndices)
     allocate(offSetField)
     allocate(edgeLimitField)

     nullify(haloIndices % next)
     nullify(offSetField % next)
     nullify(edgeLimitField % next)

     ! Determine number of blocks, and setup field lists
     ! Loop over blocks
     nBlocks = 0
     indexToEdgeCursor => indexToEdgeID
     haloCursor => haloIndices
     offSetCursor => offSetField
     edgeLimitCursor => edgeLimitField
     nEdgesSolveCursor => nEdgesSolve
     do while(associated(indexToEdgeCursor))
       nBlocks = nBlocks + 1

       ! Setup edgeLimit and offSet
       edgeLimitCursor % scalar = nEdgesSolveCursor % array(1)
       offSetCursor % scalar = nEdgesSolveCursor % array(2)

       ! Link blocks
       edgeLimitCursor % block => indexToEdgeCursor % block
       offSetCursor % block => indexToEdgeCursor % block
       haloCursor % block => indexToEdgeCursor % block

       ! Link exchange lists
       haloCursor % sendList => indexToEdgeCursor % sendList
       haloCursor % recvList => indexToEdgeCursor % recvList
       haloCursor % copyList => indexToEdgeCursor % copyList

       ! Advance cursors and create new blocks if needed
       indexToEdgeCursor => indexToEdgeCursor % next
       nEdgesSolveCursor => nEdgesSolveCursor % next
       if(associated(indexToEdgeCursor)) then
         allocate(haloCursor % next)
         haloCursor => haloCursor % next

         allocate(offSetCursor % next)
         offSetCursor => offSetCursor % next

         allocate(edgeLimitCursor % next)
         edgeLimitCursor =>edgeLimitCursor % next
       end if

       ! Nullify next pointers
       nullify(haloCursor % next)
       nullify(offSetCursor % next)
       nullify(edgeLimitCursor % next)
     end do

     ! Allocate and initialize hashtables
     allocate(edgeList(nBlocks))
     do iBlock = 1, nBlocks
       call mpas_hash_init(edgeList(iBlock))
     end do

     ! Build unique 0 and 1 halo list for each block
     indexToEdgeCursor => indexToEdgeID
     do while(associated(indexToEdgeCursor))
       iBlock = indexToEdgeCursor % block % localBlockID + 1

       do i = 1, indexToEdgeCursor % dimSizes(1)
         if(.not. mpas_hash_search(edgeList(iBlock), indexToEdgeCursor %
           call mpas_hash_insert(edgeList(iBlock), indexToEdgeCursor % a
         end if
       end do

       indexToEdgeCursor => indexToEdgeCursor % next
     end do

     ! Append new unique edge id's to indexToEdgeID field.
     do iHalo = 3, nHalos+2
       sendingHaloLayers(1) = iHalo-1

       ! Loop over blocks
       indexToEdgeCursor => indexToEdgeID
       nEdgesCursor => nEdgesOnCell
       nCellsSolveCursor => nCellsSolve
       edgesOnCellCursor => edgesOnCell
       nEdgesSolveCursor => nEdgesSolve
       haloCursor => haloIndices
       offSetCursor => offSetField
       do while(associated(indexToEdgeCursor))
         iBlock = indexToEdgeCursor % block % localBlockID+1
         nCellsInBlock = nCellsSolveCursor % array(iHalo-1)
         offSetCursor % scalar = nEdgesSolveCursor % array(iHalo-1)
  
         ! Determine all edges in block
         call mpas_block_decomp_all_edges_in_block(maxEdges, nCellsInBlo

         nEdgesSolveCursor % array(iHalo) = nEdgesLocal
         haloSize = nEdgesLocal - nEdgesSolveCursor % array(iHalo-1)
         haloCursor % dimSizes(1) = haloSize

         allocate(haloCursor % array(haloCursor % dimSizes(1)))

         ! Add all edges into block, and figure out which are new edges 
         j = 1
         do i = 1, nEdgesLocal
           if(.not. mpas_hash_search(edgeList(iBlock), localEdgeList(i))
             call mpas_hash_insert(edgeList(iBlock), localEdgeList(i))
             haloCursor % array(j) = localEdgeList(i)
             j = j + 1
           end if
         end do

         deallocate(localEdgeList)

         ! Advance Cursors
         indexToEdgeCursor => indexToEdgeCursor % next
         nEdgesCursor => nEdgesCursor % next
         nCellsSolveCursor => nCellsSolveCursor % next
         edgesOnCellCursor => edgesOnCellCursor % next
         nEdgesSolveCursor => nEdgesSolveCursor % next
         haloCursor => haloCursor % next
         offSetCursor => offSetCursor % next
       end do

       ! Build current layers exchange list
       call mpas_dmpar_get_exch_list(iHalo-1, indexToEdgeID, haloIndices

       ! Loop over blocks
       indexToEdgeCursor => indexToEdgeID
       cellsOnEdgeCursor => cellsOnEdge
       nEdgesSolveCursor => nEdgesSolve
       haloCursor => haloIndices
       do while(associated(indexToEdgeCursor))
         ! Copy in new halo indices
         array1dHolder => indexToEdgeCursor % array
         indexToEdgeCursor % dimSizes(1) = nEdgesSolveCursor % array(iHa
         allocate(indexToEdgeCursor % array(indexToEdgeCursor % dimSizes
         indexToEdgeCursor % array(1:nEdgesSolveCursor % array(iHalo-1))
         indexToEdgeCursor % array(nEdgesSolveCursor % array(iHalo-1)+1:
         deallocate(array1dHolder)

         ! Allocate space in cellsOnEdge
         array2dHolder => cellsOnEdgeCursor % array
         cellsOnEdgeCursor % dimSizes(2) = nEdgesSolveCursor % array(iHa
         allocate(cellsOnEdgeCursor % array(cellsOnEdgeCursor % dimSizes
         cellsOnEdgeCursor % array(:,1:nEdgesSolveCursor % array(iHalo-1
         deallocate(array2dHolder)

         ! Deallocate haloCursor array
         deallocate(haloCursor % array)

         ! Advance cursors
         indexToEdgeCursor => indexToEdgeCursor % next
         cellsOnEdgeCursor => cellsOnEdgeCursor % next
         nEdgesSolveCursor => nEdgesSolveCursor % next
         haloCursor => haloCursor % next
       end do

       ! Performe allToAll communication
       call mpas_dmpar_alltoall_field(cellsOnEdge, cellsOnEdge, sendingH
     end do

     ! Deallocate fields, hashtables, and arrays
     call mpas_deallocate_field(haloIndices)
     call mpas_deallocate_field(edgeLimitField)
     call mpas_deallocate_field(offSetField)
     do iBlock=1,nBlocks
       call mpas_hash_destroy(edgeList(iBlock))
     end do
     deallocate(edgeList)
     deallocate(sendingHaloLayers)


   end subroutine mpas_block_creator_build_edge_halos!}}}

!***********************************************************************
!
!  routine mpas_block_creator_finalize_block_phase1
!
!> \brief   Phase 1 of block creation finalization
!> \author  Doug Jacobsen
!> \date    05/31/12
!> \details 
!>  This routine finalizes the block initialization processor. It calls
!>  mpas_block_allocate to allocate space for all fields in a block. The
!>  halo indices for each element and the exchange lists are copied into
!>  appropriate block. A halo update is required after this routine is c
!>  to make sure all data in a block is valid.
!>
!>  Fields and non-framework required dimensions are not setup after thi
!>  routine returns. To complete setup, a call to
!>  mpas_block_creator_finalize_block_phase2 must follow.
!
!-----------------------------------------------------------------------

   subroutine mpas_block_creator_finalize_block_phase1(nHalos, blocklist
                                                       nEdgesSolve, nVer
                                                       indexToCellID, in
                                                       indexToVertexID)
     integer, intent(in) :: nHalos !< Input: Number of halos for cell fi
     type (block_type), pointer :: blocklist !< Input/Output: Linked Lis
     type (field1dInteger), pointer :: nCellsSolve !< Input: nCellsSolve
     type (field1dInteger), pointer :: nEdgesSolve !< Input: nEdgesSolve
     type (field1dInteger), pointer :: nVerticesSolve !< Input: nVertice
     integer, intent(in) :: vertexDegree !< Input: vertexDegree dimensio
     integer, intent(in) :: maxEdges !< Input: maxEdges dimension
     type (field1dInteger), pointer :: indexToCellID !< Input: indexToCe
     type (field1dInteger), pointer :: indexToEdgeID !< Input: indexToEd
     type (field1dInteger), pointer :: indexToVertexID !< Input: indexTo

     type (domain_type), pointer :: domain

     type (field1dInteger), pointer :: indexToCellIDPoolField, indexToEd
     integer, dimension(:), pointer :: indexToCellIDPool, indexToEdgeIDP

     type (block_type), pointer :: block_ptr
     type (field1dInteger), pointer :: nCellsCursor, nEdgesCursor, nVert
     type (field1dInteger), pointer :: indexToCellCursor, indexToEdgeCur

     integer :: nCells, nEdges, nVertices
     integer :: nCellsSolve_0Halo, nVerticesSolve_0Halo, nEdgesSolve_0Ha
     integer :: blockID, localBlockID, err_level, iErr

     domain => blocklist % domain

     ! Loop over blocks
     block_ptr => blocklist
     nCellsCursor => nCellsSolve
     nEdgesCursor => nEdgesSolve
     nVerticesCursor => nVerticesSolve
     indexToCellCursor => indexToCellID
     indexToEdgeCursor => indexToEdgeID
     indexToVertexCursor => indexToVertexID
     do while(associated(block_ptr))
       ! Determine block dimensions
       nCells = nCellsCursor % array(nHalos+1)
       nEdges = nEdgesCursor % array(nHalos+2)
       nVertices = nVerticesCursor % array(nHalos+2)

       nCellsSolve_0Halo = nCellsCursor % array(1)
       nEdgesSolve_0Halo = nEdgesCursor % array(1)
       nVerticesSolve_0Halo = nVerticesCursor % array(1)

       ! Determine block IDs
       blockID = block_ptr % blockID
       localBlockID = block_ptr % localBlockID

       ! Allocate fields in block
       call mpas_allocate_block(nHalos, block_ptr, domain, blockID)

       ! Define block's static dimensions
       call mpas_pool_add_dimension(block_ptr % dimensions, 'nCells', nC
       call mpas_pool_add_dimension(block_ptr % dimensions, 'nEdges', nE
       call mpas_pool_add_dimension(block_ptr % dimensions, 'nVertices',
       call mpas_pool_add_dimension(block_ptr % dimensions, 'vertexDegre
       call mpas_pool_add_dimension(block_ptr % dimensions, 'maxEdges', 

       ! Set block's *Solve dimensions
       call mpas_pool_add_dimension(block_ptr % dimensions, 'nCellsSolve
       call mpas_pool_add_dimension(block_ptr % dimensions, 'nEdgesSolve
       call mpas_pool_add_dimension(block_ptr % dimensions, 'nVerticesSo

       call mpas_pool_add_dimension(block_ptr % dimensions, 'nCellsArray
       call mpas_pool_add_dimension(block_ptr % dimensions, 'nEdgesArray
       call mpas_pool_add_dimension(block_ptr % dimensions, 'nVerticesAr

       iErr = block_ptr % domain % core % setup_block(block_ptr)
       if ( iErr /= 0 ) then
          call mpas_log_write('Block setup failed for core ' // trim(blo
       end if

       ! Set block's local id
       block_ptr % localBlockID = localBlockID

       err_level = mpas_pool_get_error_level()
       call mpas_pool_set_error_level(MPAS_POOL_SILENT)

       ! Setup block's index fields
       allocate(indexToCellIDPoolField)
       indexToCellIDPoolField % block => block_ptr
       indexToCellIDPoolField % fieldName = 'indexToCellID'
       indexToCellIDPoolField % dimNames(1) = 'nCells'
       indexToCellIDPoolField % dimSizes(1) = nCells+1
       indexToCellIDPoolField % hasTimeDimension = .false.
       indexToCellIDPoolField % isActive = .true.
       indexToCellIDPoolField % isVarArray = .false.
       indexToCellIDPoolField % isPersistent = .true.
       nullify(indexToCellIDPoolField % next)
       nullify(indexToCellIDPoolField % prev)
       nullify(indexToCellIDPoolField % sendList)
       nullify(indexToCellIDPoolField % recvList)
       nullify(indexToCellIDPoolField % copyList)
       allocate(indexToCellIDPoolField % attLists(1))
       allocate(indexToCellIDPoolField % attLists(1) % attList)
       indexToCellIDPoolField % attLists(1) % attList % attName = ''
       indexToCellIDPoolField % attLists(1) % attList % attType = -1
       nullify(indexToCellIDPoolField % attLists(1) % attList % next)
       nullify(indexToCellIDPoolField % attLists(1) % attList % attValue
       nullify(indexToCellIDPoolField % attLists(1) % attList % attValue
       allocate(indexToCellIDPoolField % array(nCells+1))
       indexToCellIDPoolField % array(nCells+1) = 0

       call mpas_pool_add_field(block_ptr % allFields, 'indexToCellID_bl

       allocate(indexToEdgeIDPoolField)
       indexToEdgeIDPoolField % block => block_ptr
       indexToEdgeIDPoolField % fieldName = 'indexToEdgeID'
       indexToEdgeIDPoolField % dimNames(1) = 'nEdges'
       indexToEdgeIDPoolField % dimSizes(1) = nEdges+1
       indexToEdgeIDPoolField % hasTimeDimension = .false.
       indexToEdgeIDPoolField % isActive = .true.
       indexToEdgeIDPoolField % isVarArray = .false.
       indexToEdgeIDPoolField % isPersistent = .true.
       nullify(indexToEdgeIDPoolField % next)
       nullify(indexToEdgeIDPoolField % prev)
       nullify(indexToEdgeIDPoolField % sendList)
       nullify(indexToEdgeIDPoolField % recvList)
       nullify(indexToEdgeIDPoolField % copyList)
       allocate(indexToEdgeIDPoolField % attLists(1))
       allocate(indexToEdgeIDPoolField % attLists(1) % attList)
       indexToEdgeIDPoolField % attLists(1) % attList % attName = ''
       indexToEdgeIDPoolField % attLists(1) % attList % attType = -1
       nullify(indexToEdgeIDPoolField % attLists(1) % attList % next)
       nullify(indexToEdgeIDPoolField % attLists(1) % attList % attValue
       nullify(indexToEdgeIDPoolField % attLists(1) % attList % attValue
       allocate(indexToEdgeIDPoolField % array(nEdges+1))
       indexToEdgeIDPoolField % array(nEdges+1) = 0

       call mpas_pool_add_field(block_ptr % allFields, 'indexToEdgeID_bl

       allocate(indexToVertexIDPoolField)

       indexToVertexIDPoolField % block => block_ptr
       indexToVertexIDPoolField % fieldName = 'indexToVertexID'
       indexToVertexIDPoolField % dimNames(1) = 'nVertices'
       indexToVertexIDPoolField % dimSizes(1) = nVertices+1
       indexToVertexIDPoolField % hasTimeDimension = .false.
       indexToVertexIDPoolField % isActive = .true.
       indexToVertexIDPoolField % isVarArray = .false.
       indexToVertexIDPoolField % isPersistent = .true.
       nullify(indexToVertexIDPoolField % next)
       nullify(indexToVertexIDPoolField % prev)
       nullify(indexToVertexIDPoolField % sendList)
       nullify(indexToVertexIDPoolField % recvList)
       nullify(indexToVertexIDPoolField % copyList)
       allocate(indexToVertexIDPoolField % attLists(1))
       allocate(indexToVertexIDPoolField % attLists(1) % attList)
       indexToVertexIDPoolField % attLists(1) % attList % attName = ''
       indexToVertexIDPoolField % attLists(1) % attList % attType = -1
       nullify(indexToVertexIDPoolField % attLists(1) % attList % next)
       nullify(indexToVertexIDPoolField % attLists(1) % attList % attVal
       nullify(indexToVertexIDPoolField % attLists(1) % attList % attVal
       allocate(indexToVertexIDPoolField % array(nVertices+1))
       indexToVertexIDPoolField % array(nVertices+1) = 0

       call mpas_pool_add_field(block_ptr % allFields, 'indexToVertexID_

       ! Set block's 0 halo indices
       call mpas_pool_get_array(block_ptr % allFields, 'indexToCellID_bl
       call mpas_pool_get_array(block_ptr % allFields, 'indexToEdgeID_bl
       call mpas_pool_get_array(block_ptr % allFields, 'indexToVertexID_
       indexToCellIDPool(1:nCellsSolve_0Halo) = indexToCellCursor % arra
       indexToEdgeIDPool(1:nEdgesSolve_0Halo) = indexToEdgeCursor % arra
       indexToVertexIDPool(1:nVerticesSolve_0Halo) = indexToVertexCursor
       call mpas_pool_set_error_level(err_level)

       ! Set block's exchange lists and nullify unneeded exchange lists
       block_ptr % parinfo % cellsToSend => indexToCellCursor % sendList
       block_ptr % parinfo % cellsToRecv => indexToCellCursor % recvList
       block_ptr % parinfo % cellsToCopy => indexToCellCursor % copyList
       nullify(indexToCellCursor % sendList)
       nullify(indexToCellCursor % recvList)
       nullify(indexToCellCursor % copyList)

       block_ptr % parinfo % edgesToSend => indexToEdgeCursor % sendList
       block_ptr % parinfo % edgesToRecv => indexToEdgeCursor % recvList
       block_ptr % parinfo % edgesToCopy => indexToEdgeCursor % copyList
       nullify(indexToEdgeCursor % sendList)
       nullify(indexToEdgeCursor % recvList)
       nullify(indexToEdgeCursor % copyList)

       block_ptr % parinfo % verticesToSend => indexToVertexCursor % sen
       block_ptr % parinfo % verticesToRecv => indexToVertexCursor % rec
       block_ptr % parinfo % verticesToCopy => indexToVertexCursor % cop
       nullify(indexToVertexCursor % sendList)
       nullify(indexToVertexCursor % recvList)
       nullify(indexToVertexCursor % copyList)

       ! Setup next/prev multihalo exchange list pointers
       !   (block 'next' pointers should be setup by now, but setting up
       if ( associated(block_ptr % prev) ) then
          ! == Setup this block's 'prev' pointers ==
          ! 1. For Cell exchange lists
          block_ptr % parinfo % cellsToSend % prev => block_ptr % prev %
          block_ptr % parinfo % cellsToRecv % prev => block_ptr % prev %
          block_ptr % parinfo % cellsToCopy % prev => block_ptr % prev %
          ! 2. For Edge exchange lists
          block_ptr % parinfo % edgesToSend % prev => block_ptr % prev %
          block_ptr % parinfo % edgesToRecv % prev => block_ptr % prev %
          block_ptr % parinfo % edgesToCopy % prev => block_ptr % prev %
          ! 3. For Vertex exchange lists
          block_ptr % parinfo % verticesToSend % prev => block_ptr % pre
          block_ptr % parinfo % verticesToRecv % prev => block_ptr % pre
          block_ptr % parinfo % verticesToCopy % prev => block_ptr % pre
          ! == Setup the previous block's 'next' pointers ==
          ! 1. For Cell exchange lists
          block_ptr % prev % parinfo % cellsToSend % next => block_ptr %
          block_ptr % prev % parinfo % cellsToRecv % next => block_ptr %
          block_ptr % prev % parinfo % cellsToCopy % next => block_ptr %
          ! 2. For Edge exchange lists
          block_ptr % prev % parinfo % edgesToSend % next => block_ptr %
          block_ptr % prev % parinfo % edgesToRecv % next => block_ptr %
          block_ptr % prev % parinfo % edgesToCopy % next => block_ptr %
          ! 3. For Vertex exchange lists
          block_ptr % prev % parinfo % verticesToSend % next => block_pt
          block_ptr % prev % parinfo % verticesToRecv % next => block_pt
          block_ptr % prev % parinfo % verticesToCopy % next => block_pt
          ! (the final block's 'next' pointer does not need to be dealt 
       end if

       ! Advance cursors
       block_ptr => block_ptr % next
       nCellsCursor => nCellsCursor % next
       nEdgesCursor => nEdgesCursor % next
       nVerticesCursor => nVerticesCursor % next
       indexToCellCursor => indexToCellCursor % next
       indexToEdgeCursor => indexToEdgeCursor % next
       indexToVertexCursor => indexToVertexcursor % next
     end do

   end subroutine mpas_block_creator_finalize_block_phase1!}}}

!***********************************************************************
!
!  routine mpas_block_creator_finalize_block_phase2
!
!> \brief   Phase 2 of block creation finalization
!> \author  Doug Jacobsen
!> \date    05/31/12
!> \details
!>  This routine finalizes the block setup process. It sets up all addit
!>  dimensions, and allocates space for fields. In addition, it groups a
!>  into their respective structures and puts them into the correct bloc
!
!-----------------------------------------------------------------------

   subroutine mpas_block_creator_finalize_block_phase2(stream_manager, b

     use mpas_stream_manager
     use mpas_block_decomp

     type (mpas_streamManager_type), pointer :: stream_manager !< Input:
     type (block_type), pointer :: blocklist !< Input/Output: Linked Lis
     type (mpas_pool_type), intent(inout) :: readableDimensions

     type (domain_type), pointer :: domain

     type (block_type), pointer :: block_ptr

     type (mpas_pool_iterator_type) :: itr

     type (field1dInteger), pointer :: indexField, indexFieldBlk, ownedI

     integer :: err_level, iErr
     integer, pointer :: dim0d
     integer, dimension(:), pointer :: dim1d

     integer(kind=I8KIND) :: allocated_bytes
     integer :: total_allocated_mb


     domain => blocklist % domain

     ! Loop over blocks
     block_ptr => blocklist
     do while(associated(block_ptr))

       err_level = mpas_pool_get_error_level()
       call mpas_pool_set_error_level(MPAS_POOL_SILENT)
       call mpas_pool_begin_iteration(readableDimensions)
       do while (mpas_pool_get_next_member(readableDimensions, itr))
          if ( itr % memberType == MPAS_POOL_DIMENSION ) then
             if ( itr % nDims == 0 ) then
                call mpas_pool_get_dimension(block_ptr % dimensions, tri
                if ( .not. associated(dim0d) ) then
                    call mpas_pool_get_dimension(readableDimensions, itr
                    call mpas_pool_add_dimension(block_ptr % dimensions,
                end if
             else if ( itr % nDims == 1 ) then
                call mpas_pool_get_dimension(block_ptr % dimensions, tri
                if ( .not. associated(dim1d) ) then
                    call mpas_pool_get_dimension(readableDimensions, itr
                    call mpas_pool_add_dimension(block_ptr % dimensions,
                end if
             end if
          end if
       end do
       call mpas_pool_set_error_level(err_level)

       iErr = block_ptr % domain % core % setup_decomposed_dimensions(bl
       if ( iErr /= 0 ) then
          call mpas_log_write('Decomposed dimension setup failed for cor
       end if

       iErr = block_ptr % domain % core % setup_derived_dimensions(reada
       if ( iErr /= 0 ) then
          call mpas_log_write('Derived dimension setup failed for core '
       end if


       call mpas_log_write('Allocating fields ...')
       allocated_bytes = 0_I8KIND

       call mpas_block_creator_allocate_pool_fields(block_ptr % structs,
       if (ierr /= 0) then
          call mpas_log_write('Allocation of fields failed for core ' //
       end if

       call mpas_log_write(' $i MB allocated for fields on this task', i
       if (domain % dminfo % nprocs > 1) then
          call mpas_dmpar_sum_int(domain % dminfo, int(allocated_bytes /
          call mpas_log_write(' $i MB total allocated for fields across 
       end if
       call mpas_log_write(' ----- done allocating fields -----')
       call mpas_log_write('')

       err_level = mpas_pool_get_error_level()
       call mpas_pool_set_error_level(MPAS_POOL_SILENT)
       call mpas_pool_get_field(block_ptr % allFields, 'indexToCellID', 
       call mpas_pool_get_field(block_ptr % allFields, 'indexToCellID_bl
       call mpas_pool_get_dimension(block_ptr % dimensions, 'nCellsSolve
       allocate(ownedIndices)
       ownedIndices % fieldName = 'nCellsOwnedIndices'
       ownedIndices % dimNames(1) = 'nCells'
       ownedIndices % dimSizes(1) = dim0d
       allocate(ownedIndices % array(dim0d))
       ownedIndices % isDecomposed = .false.
       ownedIndices % hasTimeDimension = .false.
       ownedIndices % isActive = .true.
       ownedIndices % isVarArray = .false.
       ownedIndices % isPersistent = .true.
       allocate(ownedIndices % attLists(1))
       allocate(ownedIndices % attLists(1) % attList)
       ownedIndices % attLists(1) % attList % attName = ''
       ownedIndices % attLists(1) % attList % attType = -1
       nullify(ownedIndices % attLists(1) % attList % next)
       nullify(ownedIndices % attLists(1) % attList % attValueIntA)
       nullify(ownedIndices % attLists(1) % attList % attValueRealA)
       call mpas_pool_add_field(block_ptr % allFields, 'nCellsOwnedIndic

       indexField % array(:) = indexFieldBlk % array(:)

       call mpas_pool_remove_field(block_ptr % allFields, 'indexToCellID
       call mpas_deallocate_field(indexFieldBlk)

       call mpas_pool_get_field(block_ptr % allFields, 'indexToEdgeID', 
       call mpas_pool_get_field(block_ptr % allFields, 'indexToEdgeID_bl
       call mpas_pool_get_dimension(block_ptr % dimensions, 'nEdgesSolve
       allocate(ownedIndices)
       ownedIndices % fieldName = 'nEdgesOwnedIndices'
       ownedIndices % dimNames(1) = 'nEdges'
       ownedIndices % dimSizes(1) = dim0d
       allocate(ownedIndices % array(dim0d))
       ownedIndices % isDecomposed = .false.
       ownedIndices % hasTimeDimension = .false.
       ownedIndices % isActive = .true.
       ownedIndices % isVarArray = .false.
       ownedIndices % isPersistent = .true.
       allocate(ownedIndices % attLists(1))
       allocate(ownedIndices % attLists(1) % attList)
       ownedIndices % attLists(1) % attList % attName = ''
       ownedIndices % attLists(1) % attList % attType = -1
       nullify(ownedIndices % attLists(1) % attList % next)
       nullify(ownedIndices % attLists(1) % attList % attValueIntA)
       nullify(ownedIndices % attLists(1) % attList % attValueRealA)
       call mpas_pool_add_field(block_ptr % allFields, 'nEdgesOwnedIndic

       indexField % array(:) = indexFieldBlk % array(:)

       call mpas_pool_remove_field(block_ptr % allFields, 'indexToEdgeID
       call mpas_deallocate_field(indexFieldBlk)

       call mpas_pool_get_field(block_ptr % allFields, 'indexToVertexID'
       call mpas_pool_get_field(block_ptr % allFields, 'indexToVertexID_
       call mpas_pool_get_dimension(block_ptr % dimensions, 'nVerticesSo
       allocate(ownedIndices)
       ownedIndices % fieldName = 'nVerticesOwnedIndices'
       ownedIndices % dimNames(1) = 'nVertices'
       ownedIndices % dimSizes(1) = dim0d
       allocate(ownedIndices % array(dim0d))
       ownedIndices % isDecomposed = .false.
       ownedIndices % hasTimeDimension = .false.
       ownedIndices % isActive = .true.
       ownedIndices % isVarArray = .false.
       ownedIndices % isPersistent = .true.
       allocate(ownedIndices % attLists(1))
       allocate(ownedIndices % attLists(1) % attList)
       ownedIndices % attLists(1) % attList % attName = ''
       ownedIndices % attLists(1) % attList % attType = -1
       nullify(ownedIndices % attLists(1) % attList % next)
       nullify(ownedIndices % attLists(1) % attList % attValueIntA)
       nullify(ownedIndices % attLists(1) % attList % attValueRealA)
       call mpas_pool_add_field(block_ptr % allFields, 'nVerticesOwnedIn

       indexField % array(:) = indexFieldBlk % array(:)

       call mpas_pool_remove_field(block_ptr % allFields, 'indexToVertex
       call mpas_deallocate_field(indexFieldBlk)
       call mpas_pool_set_error_level(err_level)

       block_ptr => block_ptr % next
     end do

   end subroutine mpas_block_creator_finalize_block_phase2!}}}


!***********************************************************************
!
!  routine mpas_block_creator_reindex_block_fields
!
!> \brief   Reindex mesh connectivity arrays
!> \author  Doug Jacobsen
!> \date    05/31/12
!> \details 
!>  This routine re-indexes the connectivity arrays for the mesh data
!>  structure. Prior to this routine, all indices are given as global in
!>  can later be found in the indexTo* arrays). After this routine is ca
!>  indices are provided as local indices now (1:nCells+1 ... etc).
!
!-----------------------------------------------------------------------

   subroutine mpas_block_creator_reindex_block_fields(blocklist)!{{{
     type (block_type), pointer :: blocklist !< Input/Output: Linked lis

     type (block_type), pointer :: block_ptr

     integer :: i, j, k
     integer, dimension(:,:), pointer :: cellIDSorted, edgeIDSorted, ver

     integer, pointer :: nCells, nEdges, nVertices, vertexDegree
     integer, dimension(:), pointer :: indexToCellID, indexToEdgeID, ind
     integer, dimension(:), pointer :: nEdgesOnCell, nEdgesOnEdge
     integer, dimension(:,:), pointer :: cellsOnCell, cellsOnVertex, cel
     integer, dimension(:,:), pointer :: edgesOnCell, edgesOnVertex, edg
     integer, dimension(:,:), pointer :: verticesOnCell, verticesOnEdge

     ! Loop over blocks
     block_ptr => blocklist
     do while(associated(block_ptr))
       call mpas_pool_get_dimension(block_ptr % dimensions, 'nCells', nC
       call mpas_pool_get_dimension(block_ptr % dimensions, 'nEdges', nE
       call mpas_pool_get_dimension(block_ptr % dimensions, 'nVertices',
       call mpas_pool_get_dimension(block_ptr % dimensions, 'vertexDegre

       call mpas_pool_get_array(block_ptr % allFields, 'indexToCellID', 
       call mpas_pool_get_array(block_ptr % allFields, 'indexToEdgeID', 
       call mpas_pool_get_array(block_ptr % allFields, 'indexToVertexID'
       call mpas_pool_get_array(block_ptr % allFields, 'nEdgesOnCell', n
       call mpas_pool_get_array(block_ptr % allFields, 'nEdgesOnEdge', n
       call mpas_pool_get_array(block_ptr % allFields, 'cellsOnCell', ce
       call mpas_pool_get_array(block_ptr % allFields, 'cellsOnVertex', 
       call mpas_pool_get_array(block_ptr % allFields, 'cellsOnEdge', ce
       call mpas_pool_get_array(block_ptr % allFields, 'edgesOnCell', ed
       call mpas_pool_get_array(block_ptr % allFields, 'edgesOnVertex', 
       call mpas_pool_get_array(block_ptr % allFields, 'verticesOnCell',
       call mpas_pool_get_array(block_ptr % allFields, 'verticesOnEdge',
       call mpas_pool_get_array(block_ptr % allFields, 'edgesOnEdge', ed

       !
       ! Rename vertices in cellsOnCell, edgesOnCell, etc. to local indi
       !
       allocate(cellIDSorted(2, nCells))
       allocate(edgeIDSorted(2, nEdges))
       allocate(vertexIDSorted(2, nVertices))
 
       do i = 1, nCells
         cellIDSorted(1,i) = indexToCellID(i)
         cellIDSorted(2,i) = i
       end do
       call mpas_quicksort(nCells, cellIDSorted)
 
       do i = 1, nEdges
         edgeIDSorted(1,i) = indexToEdgeID(i)
         edgeIDSorted(2,i) = i
       end do
       call mpas_quicksort(nEdges, edgeIDSorted)
 
       do i = 1, nVertices
         vertexIDSorted(1,i) = indexToVertexID(i)
         vertexIDSorted(2,i) = i
       end do
       call mpas_quicksort(nVertices, vertexIDSorted)
 
 
       do i = 1, nCells
         do j = 1, nEdgesOnCell(i)
           k = mpas_binary_search(cellIDSorted, 2, 1, nCells, cellsOnCel
           if (k <= nCells) then
             cellsOnCell(j,i) = cellIDSorted(2,k)
           else
             cellsOnCell(j,i) = nCells + 1
           end if
 
           k = mpas_binary_search(edgeIDSorted, 2, 1, nEdges, edgesOnCel
           if (k <= nEdges) then
             edgesOnCell(j,i) = edgeIDSorted(2,k)
           else
             edgesOnCell(j,i) = nEdges + 1
           end if
  
           k = mpas_binary_search(vertexIDSorted, 2, 1, nVertices, verti
           if (k <= nVertices) then
             verticesOnCell(j,i) = vertexIDSorted(2,k)
           else
             verticesOnCell(j,i) = nVertices + 1
           end if
         end do
       end do
  
       do i = 1, nEdges
         do j = 1, 2
  
           k = mpas_binary_search(cellIDSorted, 2, 1, nCells, cellsOnEdg
           if (k <= nCells) then
             cellsOnEdge(j,i) = cellIDSorted(2,k)
           else
             cellsOnEdge(j,i) = nCells + 1
           end if
  
           k = mpas_binary_search(vertexIDSorted, 2, 1, nVertices, verti
           if (k <= nVertices) then
             verticesOnEdge(j,i) = vertexIDSorted(2,k)
           else
             verticesOnEdge(j,i) = nVertices + 1
           end if
  
         end do
  
         do j = 1, nEdgesOnEdge(i)
  
           k = mpas_binary_search(edgeIDSorted, 2, 1, nEdges, edgesOnEdg
           if (k <= nEdges) then
             edgesOnEdge(j,i) = edgeIDSorted(2,k)
           else
             edgesOnEdge(j,i) = nEdges + 1
           end if
         end do
       end do
  
       do i = 1, nVertices
         do j = 1, vertexDegree
  
           k = mpas_binary_search(cellIDSorted, 2, 1, nCells, cellsOnVer
           if (k <= nCells) then
             cellsOnVertex(j,i) = cellIDSorted(2,k)
           else
             cellsOnVertex(j,i) = nCells + 1
           end if
  
           k = mpas_binary_search(edgeIDSorted, 2, 1, nEdges, edgesOnVer
           if (k <= nEdges) then
             edgesOnVertex(j,i) = edgeIDSorted(2,k)
           else
             edgesOnVertex(j,i) = nEdges + 1
           end if
         end do
       end do
  
       deallocate(cellIDSorted)
       deallocate(edgeIDSorted)
       deallocate(vertexIDSorted)

       block_ptr => block_ptr % next
     end do

   end subroutine mpas_block_creator_reindex_block_fields!}}}

!***********************************************************************
!
!  routine mpas_block_creator_allocate_pool_fields
!
!> \brief   Pool field allocator
!> \author  Doug Jacobsen
!> \date    02/05/2015
!> \details
!>  This routine iterates over all pools, and allocates the fields in ea
!>  based on their pre-defined dimension information.
!>  On each field, the dimNames array is used to query the correct dimen
!>  and populate the dimSizes array.
!>  This routine also copies all dimensions from dimensionPool to curren
!
!-----------------------------------------------------------------------
   recursive subroutine mpas_block_creator_allocate_pool_fields(currentP

      type (mpas_pool_type), pointer :: currentPool !< Input: Current po
      type (mpas_pool_type), pointer :: dimensionPool !< Input: Pool of 
      integer(kind=I8KIND), intent(inout) :: allocated_bytes !< Input/Ou
      integer, intent(out) :: ierr !< Output: Return status code, 0 = su

#ifdef SINGLE_PRECISION
      integer(kind=I8KIND), parameter :: real_size = 4_I8KIND
#else
      integer(kind=I8KIND), parameter :: real_size = 8_I8KIND
#endif
      integer(kind=I8KIND), parameter :: int_size = 4_I8KIND

      type (mpas_pool_type), pointer :: subPool
      type (mpas_pool_iterator_type) :: poolItr

      type (field1DReal), pointer :: real1DField
      type (field2DReal), pointer :: real2DField
      type (field3DReal), pointer :: real3DField
      type (field4DReal), pointer :: real4DField
      type (field5DReal), pointer :: real5DField
      type (field1DInteger), pointer :: int1DField
      type (field2DInteger), pointer :: int2DField
      type (field3DInteger), pointer :: int3DField
      type (field1DChar), pointer :: char1DField

      integer :: timeLev, iDim
      integer, pointer :: tempDim
      integer, dimension(:), pointer :: tempDim1D
      integer :: dimSize
      integer :: localErr
      integer :: ierr_alloc

      integer(kind=I8KIND) :: field_bytes

      ierr = 0

      call mpas_pool_begin_iteration(dimensionPool)
      do while( mpas_pool_get_next_member(dimensionPool, poolItr) )
         if (poolItr % memberType == MPAS_POOL_DIMENSION) then
            if (poolItr % nDims == 0) then
               call mpas_pool_get_dimension(dimensionPool, poolItr % mem
               call mpas_pool_add_dimension(currentPool, poolItr % membe
            else if (poolItr % nDims == 1) then
               call mpas_pool_get_dimension(dimensionPool, poolItr % mem
               call mpas_pool_add_dimension(currentPool, poolItr % membe
            end if
         end if
      end do

      call mpas_pool_begin_iteration(currentPool)
      do while ( mpas_pool_get_next_member(currentPool, poolItr) )
         if ( poolItr % memberType == MPAS_POOL_SUBPOOL ) then
            call mpas_pool_get_subpool(currentPool, poolItr % memberName
            call mpas_block_creator_allocate_pool_fields(subPool, dimens
            if (ierr /= 0) then
               call mpas_log_write('failed to allocate fields in pool '/
               return
            end if
         else if ( poolItr % memberType == MPAS_POOL_FIELD ) then
            if ( poolItr % dataType == MPAS_POOL_REAL ) then
               if ( poolItr % nDims == 1 ) then
                  do timeLev = 1, poolItr % nTimeLevels
                     call mpas_pool_get_field(currentPool, poolItr % mem

                     if ( real1DField % isActive ) then
                        do iDim = 1, poolItr % nDims
                           call mpas_pool_get_dimension(currentPool, rea

                           if ( .not. associated(tempDim) .or. tempDim =
                               call missing_dim_abort(real1DField % dimN
                           end if
                           real1DField % dimSizes(iDim) = tempDim + mpas
                                                          real1DField % 
                        end do

                        if ( real1DField % isPersistent ) then
                           field_bytes = int(real1DField % dimSizes(1), 
                           REPORT_FIELD_ALLOCATION(real1DField % fieldNa
                           allocate(real1DField % array(real1DField % di
                           if (ierr_alloc /= 0) then
                              call mpas_log_write('failed to allocate '/
                              ierr = 1
                              return
                           end if
                           allocated_bytes = allocated_bytes + field_byt
                           REPORT_TOTAL_ALLOCATION(allocated_bytes)
                           real1DField % array(:) = real1DField % defaul
                        end if
                     end if
                  end do
               else if ( poolItr % nDims == 2 ) then
                  do timeLev = 1, poolItr % nTimeLevels
                     call mpas_pool_get_field(currentPool, poolItr % mem

                     if ( real2DField % isActive ) then
                        do iDim = 1, poolItr % nDims
                           call mpas_pool_get_dimension(currentPool, rea
                           if ( .not. associated(tempDim) .or. tempDim =
                               call missing_dim_abort(real2DField % dimN
                           end if
                           real2DField % dimSizes(iDim) = tempDim + mpas
                                                          real2DField % 
                        end do

                        if ( real2DField % isPersistent ) then
                           field_bytes = int(real2DField % dimSizes(1), 
                                       * int(real2DField % dimSizes(2), 
                                       * real_size
                           REPORT_FIELD_ALLOCATION(real2DField % fieldNa
                           allocate(real2DField % array(real2DField % di
                           if (ierr_alloc /= 0) then
                              call mpas_log_write('failed to allocate '/
                              ierr = 1
                              return
                           end if
                           allocated_bytes = allocated_bytes + field_byt
                           REPORT_TOTAL_ALLOCATION(allocated_bytes)
                           real2DField % array(:,:) = real2DField % defa
                        end if
                     end if
                  end do
               else if ( poolItr % nDims == 3 ) then
                  do timeLev = 1, poolItr % nTimeLevels
                     call mpas_pool_get_field(currentPool, poolItr % mem

                     if ( real3DField % isActive ) then
                        do iDim = 1, poolItr % nDims
                           call mpas_pool_get_dimension(currentPool, rea
                           if ( .not. associated(tempDim) .or. tempDim =
                               call missing_dim_abort(real3DField % dimN
                           end if
                           real3DField % dimSizes(iDim) = tempDim + mpas
                                                          real3DField % 
                        end do

                        if ( real3DField % isPersistent ) then
                           field_bytes = int(real3DField % dimSizes(1), 
                                       * int(real3DField % dimSizes(2), 
                                       * int(real3DField % dimSizes(3), 
                                       * real_size
                           REPORT_FIELD_ALLOCATION(real3DField % fieldNa
                           allocate(real3DField % array(real3DField % di
                                                        real3DField % di
                           if (ierr_alloc /= 0) then
                              call mpas_log_write('failed to allocate '/
                              ierr = 1
                              return
                           end if
                           allocated_bytes = allocated_bytes + field_byt
                           REPORT_TOTAL_ALLOCATION(allocated_bytes)
                           real3DField % array(:,:,:) = real3DField % de
                        end if
                     end if
                  end do
               else if ( poolItr % nDims == 4 ) then
                  do timeLev = 1, poolItr % nTimeLevels
                     call mpas_pool_get_field(currentPool, poolItr % mem

                     if ( real4DField % isActive ) then
                        do iDim = 1, poolItr % nDims
                           call mpas_pool_get_dimension(currentPool, rea
                           if ( .not. associated(tempDim) .or. tempDim =
                               call missing_dim_abort(real4DField % dimN
                           end if
                           real4DField % dimSizes(iDim) = tempDim + mpas
                                                          real4DField % 
                        end do

                        if ( real4DField % isPersistent ) then
                           field_bytes = int(real4DField % dimSizes(1), 
                                       * int(real4DField % dimSizes(2), 
                                       * int(real4DField % dimSizes(3), 
                                       * int(real4DField % dimSizes(4), 
                                       * real_size
                           REPORT_FIELD_ALLOCATION(real4DField % fieldNa
                           allocate(real4DField % array(real4DField % di
                                                        real4DField % di
                                                        stat=ierr_alloc)
                           if (ierr_alloc /= 0) then
                              call mpas_log_write('failed to allocate '/
                              ierr = 1
                              return
                           end if
                           allocated_bytes = allocated_bytes + field_byt
                           REPORT_TOTAL_ALLOCATION(allocated_bytes)
                           real4DField % array(:,:,:,:) = real4DField % 
                        end if
                     end if
                  end do
               else if ( poolItr % nDims == 5 ) then
                  do timeLev = 1, poolItr % nTimeLevels
                     call mpas_pool_get_field(currentPool, poolItr % mem

                     if ( real5DField % isActive ) then
                        do iDim = 1, poolItr % nDims
                           call mpas_pool_get_dimension(currentPool, rea
                           if ( .not. associated(tempDim) .or. tempDim =
                               call missing_dim_abort(real5DField % dimN
                           end if
                           real5DField % dimSizes(iDim) = tempDim + mpas
                                                          real5DField % 
                        end do

                        if ( real5DField % isPersistent ) then
                           field_bytes = int(real5DField % dimSizes(1), 
                                       * int(real5DField % dimSizes(2), 
                                       * int(real5DField % dimSizes(3), 
                                       * int(real5DField % dimSizes(4), 
                                       * int(real5DField % dimSizes(5), 
                                       * real_size
                           REPORT_FIELD_ALLOCATION(real5DField % fieldNa
                           allocate(real5DField % array(real5DField % di
                                                        real5DField % di
                                                        real5DField % di
                           if (ierr_alloc /= 0) then
                              call mpas_log_write('failed to allocate '/
                              ierr = 1
                              return
                           end if
                           allocated_bytes = allocated_bytes + field_byt
                           REPORT_TOTAL_ALLOCATION(allocated_bytes)
                           real5DField % array(:,:,:,:,:) = real5DField 
                        end if
                     end if
                  end do
               end if
            else if ( poolItr % dataType == MPAS_POOL_INTEGER ) then
               if ( poolItr % nDims == 1 ) then
                  do timeLev = 1, poolItr % nTimeLevels
                     call mpas_pool_get_field(currentPool, poolItr % mem

                     if ( int1DField % isActive ) then
                        do iDim = 1, poolItr % nDims
                           call mpas_pool_get_dimension(currentPool, int
                           if ( .not. associated(tempDim) .or. tempDim =
                               call missing_dim_abort(int1DField % dimNa
                           end if
                           int1DField % dimSizes(iDim) = tempDim + mpas_
                                                         int1DField % di
                        end do

                        if ( int1DField % isPersistent ) then
                           field_bytes = int(int1DField % dimSizes(1), k
                           REPORT_FIELD_ALLOCATION(int1DField % fieldNam
                           allocate(int1DField % array(int1DField % dimS
                           if (ierr_alloc /= 0) then
                              call mpas_log_write('failed to allocate '/
                              ierr = 1
                              return
                           end if
                           allocated_bytes = allocated_bytes + field_byt
                           REPORT_TOTAL_ALLOCATION(allocated_bytes)
                           int1DField % array(:) = int1DField % defaultV
                        end if
                     end if
                  end do
               else if ( poolItr % nDims == 2 ) then
                  do timeLev = 1, poolItr % nTimeLevels
                     call mpas_pool_get_field(currentPool, poolItr % mem

                     if ( int2DField % isActive ) then
                        do iDim = 1, poolItr % nDims
                           call mpas_pool_get_dimension(currentPool, int
                           if ( .not. associated(tempDim) .or. tempDim =
                               call missing_dim_abort(int2DField % dimNa
                           end if
                           int2DField % dimSizes(iDim) = tempDim + mpas_
                                                         int2DField % di
                        end do

                        if ( int2DField % isPersistent ) then
                           field_bytes = int(int2DField % dimSizes(1), k
                                       * int(int2DField % dimSizes(2), k
                                       * int_size
                           REPORT_FIELD_ALLOCATION(int2DField % fieldNam
                           allocate(int2DField % array(int2DField % dimS
                           if (ierr_alloc /= 0) then
                              call mpas_log_write('failed to allocate '/
                              ierr = 1
                              return
                           end if
                           allocated_bytes = allocated_bytes + field_byt
                           REPORT_TOTAL_ALLOCATION(allocated_bytes)
                           int2DField % array(:,:) = int2DField % defaul
                        end if
                     end if
                  end do
               else if ( poolItr % nDims == 3 ) then
                  do timeLev = 1, poolItr % nTimeLevels
                     call mpas_pool_get_field(currentPool, poolItr % mem

                     if ( int3DField % isActive ) then
                        do iDim = 1, poolItr % nDims
                           call mpas_pool_get_dimension(currentPool, int
                           if ( .not. associated(tempDim) .or. tempDim =
                               call missing_dim_abort(int3DField % dimNa
                           end if
                           int3DField % dimSizes(iDim) = tempDim + mpas_
                                                         int3DField % di
                        end do

                        if ( int3DField % isPersistent ) then
                           field_bytes = int(int3DField % dimSizes(1), k
                                       * int(int3DField % dimSizes(2), k
                                       * int(int3DField % dimSizes(3), k
                                       * int_size
                           REPORT_FIELD_ALLOCATION(int3DField % fieldNam
                           allocate(int3DField % array(int3DField % dimS
                                                       int3DField % dimS
                           if (ierr_alloc /= 0) then
                              call mpas_log_write('failed to allocate '/
                              ierr = 1
                              return
                           end if
                           allocated_bytes = allocated_bytes + field_byt
                           REPORT_TOTAL_ALLOCATION(allocated_bytes)
                           int3DField % array(:,:,:) = int3DField % defa
                        end if
                     end if
                  end do
               end if
            else if ( poolItr % dataType == MPAS_POOL_CHARACTER ) then
               if ( poolItr % nDims == 1 ) then
                  do timeLev = 1, poolItr % nTimeLevels
                     call mpas_pool_get_field(currentPool, poolItr % mem

                     if ( char1DField % isActive ) then
                        do iDim = 1, poolItr % nDims
                           call mpas_pool_get_dimension(currentPool, cha
                           if ( .not. associated(tempDim) .or. tempDim =
                               call missing_dim_abort(char1DField % dimN
                           end if
                           char1DField % dimSizes(iDim) = tempDim + mpas
                                                          char1DField % 
                        end do

                        if ( char1DField % isPersistent ) then
                           field_bytes = char1DField % dimSizes(1)
                           REPORT_FIELD_ALLOCATION(char1DField % fieldNa
                           allocate(char1DField % array(char1DField % di
                           if (ierr_alloc /= 0) then
                              call mpas_log_write('failed to allocate '/
                              ierr = 1
                              return
                           end if
                           allocated_bytes = allocated_bytes + field_byt
                           REPORT_TOTAL_ALLOCATION(allocated_bytes)
                           char1DField % array(:) = char1DField % defaul
                        end if
                     end if
                  end do
               end if
            end if
         end if
      end do

   end subroutine mpas_block_creator_allocate_pool_fields!}}}


   subroutine missing_dim_abort(dimName, fieldName)

      implicit none

      character(len=*), intent(in) :: dimName
      character(len=*), intent(in) :: fieldName


      call mpas_log_write('Dimension '''//trim(dimName)//''' required by
                          //' was neither read nor defined.', MPAS_LOG_C

   end subroutine missing_dim_abort 


!***********************************************************************
!
!  routine field_allocate_mesg
!
!> \brief   Adds message to log file about memory to be allocated for a 
!> \author  Michael Duda
!> \date    8 February 2022
!> \details 
!>  Given the name of a field and the number of bytes to be allocated fo
!>  field, write a message to the log file indicating that the specified
!>  of bytes will be allocated for the field.
!
!-----------------------------------------------------------------------
   subroutine field_allocate_mesg(fieldName, field_bytes)

      character(len=*), intent(in) :: fieldName
      integer(kind=I8KIND), intent(in) :: field_bytes

      call mpas_log_write(' allocating $i bytes for '//trim(fieldName), 

   end subroutine field_allocate_mesg


!***********************************************************************
!
!  routine total_allocated_mesg
!
!> \brief   Adds message to log file about total memory allocated for fi
!> \author  Michael Duda
!> \date    8 February 2022
!> \details 
!>  Given the the total number of bytes allocated as of the call to this
!>  write a message to the log file indicating the total number of kB th
!>  been allocated for fields. The allocated_bytes argument is measured 
!>  and this value is internally converted to kB by this routine.
!
!-----------------------------------------------------------------------
   subroutine total_allocated_mesg(allocated_bytes)

      integer(kind=I8KIND), intent(in) :: allocated_bytes

      call mpas_log_write('  total $i kB allocated on this task', intArg

   end subroutine total_allocated_mesg

end module mpas_block_creator
