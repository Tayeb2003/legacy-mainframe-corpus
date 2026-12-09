! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!***********************************************************************
!
!  mpas_block_decomp
!
!> \brief   This module contains routines related to the block decomposi
!> \author  Doug Jacobsen
!> \date    03/26/13
!> \details 
!>   This module is repsonsible for reading the decomposition files, and
!>   It also provides interfaces to find out how blocks map to processor
!
!-----------------------------------------------------------------------
module mpas_block_decomp

   use mpas_dmpar
   use mpas_hash
   use mpas_sort
   use mpas_derived_types
   use mpas_io_units
   use mpas_log
#ifdef MPAS_SCOTCH
   use mpas_ptscotch_interface
#endif

   type graph
      integer :: nVerticesTotal
      integer :: nVertices, maxDegree
      integer :: ghostStart
      integer, dimension(:), pointer :: vertexID
      integer, dimension(:), pointer :: nAdjacent
      integer, dimension(:,:), pointer :: adjacencyList
   end type graph

   contains

!***********************************************************************
!
!  routine mpas_block_decomp_cells_for_proc
!
!> \brief   Determines list of cells for a specific processor
!> \author  Doug Jacobsen
!> \date    03/26/13
!> \details 
!>  This routine determines a list of cells for each processor, and what
!
!-----------------------------------------------------------------------
   subroutine mpas_block_decomp_cells_for_proc(dminfo, partial_global_gr
                                               block_count, numBlocks, e

      use mpas_timer, only : mpas_timer_start, mpas_timer_stop

      implicit none

      type (dm_info), intent(inout) :: dminfo !< Input: domain informati
      type (graph), intent(in) :: partial_global_graph_info !< Input: Gl
      integer, dimension(:), pointer :: local_cell_list !< Output: list 
      integer, dimension(:), pointer :: block_id !< Output: list of glob
      integer, dimension(:), pointer :: block_start !< Output: offset in
      integer, dimension(:), pointer :: block_count !< Output: number of

      integer, intent(in) :: numBlocks !< Input: Number of blocks (from 
      logical, intent(in) :: explicitProcDecomp !< Input: Logical flag c
      character (len=*), intent(in) :: blockFilePrefix, & !< Input: File
                                       procFilePrefix !< Input: File pre

      integer, dimension(:), pointer :: global_list
      integer, dimension(:), pointer :: global_start

      integer, dimension(:), allocatable :: local_block_list
      integer, dimension(:,:), allocatable :: sorted_local_cell_list

      integer :: i, global_block_id, local_block_id, owning_proc, iunit,
      integer :: blocks_per_proc, err
      integer, dimension(:), pointer :: local_nvertices
      character (len=StrKIND) :: filename

      logical :: no_blocks
      logical :: useScotch

      no_blocks = .false.

      call mpas_timer_start('mpas_block_decomp_cells_for_proc')

      if (numBlocks == 0) then
        dminfo % total_blocks = dminfo % nProcs
      else
        dminfo % total_blocks = numBlocks
      end if

      dminfo % explicitDecomp = explicitProcDecomp

      call mpas_build_block_proc_list(dminfo, procFilePrefix)
      call mpas_get_blocks_per_proc(dminfo, dminfo % my_proc_id, blocks_

      if(dminfo % total_blocks > 1) then
        allocate(local_nvertices(dminfo % nprocs))
        allocate(global_start(dminfo % nprocs))
        allocate(global_list(partial_global_graph_info % nVerticesTotal)
 
         if (dminfo % my_proc_id == IO_NODE) then

            if (dminfo % total_blocks < 10) then
               write(filename,'(a,i1)') trim(blockFilePrefix), dminfo % 
            else if (dminfo % total_blocks < 100) then
               write(filename,'(a,i2)') trim(blockFilePrefix), dminfo % 
            else if (dminfo % total_blocks < 1000) then
               write(filename,'(a,i3)') trim(blockFilePrefix), dminfo % 
            else if (dminfo % total_blocks < 10000) then
               write(filename,'(a,i4)') trim(blockFilePrefix), dminfo % 
            else if (dminfo % total_blocks < 100000) then
               write(filename,'(a,i5)') trim(blockFilePrefix), dminfo % 
            else if (dminfo % total_blocks < 1000000) then
               write(filename,'(a,i6)') trim(blockFilePrefix), dminfo % 
            else if (dminfo % total_blocks < 10000000) then
               write(filename,'(a,i7)') trim(blockFilePrefix), dminfo % 
            else if (dminfo % total_blocks < 100000000) then
               write(filename,'(a,i8)') trim(blockFilePrefix), dminfo % 
            end if

            call mpas_new_unit(iunit)
            open(unit=iunit, file=trim(filename), form='formatted', stat
            
            if (istatus /= 0) then
#ifdef MPAS_SCOTCH
               useScotch = .true.
#else
               call mpas_log_write('Could not open block decomposition f
               call mpas_log_write('Filename: '//trim(filename), MPAS_LO
#endif
            else
               useScotch = .false.
            end if
         end if

#ifdef MPAS_SCOTCH
         call mpas_dmpar_bcast_logical(dminfo, useScotch)

         if (useScotch) then ! Using PT-Scotch across all MPI ranks

            ! Pre-emptively blocking this untested code path. 
            if (numBlocks /= 0) then
               call mpas_log_write('Scotch partitioning not available wh
            end if

            call mpas_log_write('No existing block decomposition file fo
            call mpas_block_decomp_scotch(dminfo, partial_global_graph_i

            if (dminfo % my_proc_id == IO_NODE) then
               open(unit=iunit, file=trim(filename), form='formatted', s
               if (istatus /= 0) then
                  call mpas_log_write('Could not open block decompositio
                  call mpas_log_write('Filename: '//trim(filename), MPAS
               end if
            end if
         end if
#endif

         if (dminfo % my_proc_id == IO_NODE) then

               local_nvertices(:) = 0
               do i=1,partial_global_graph_info % nVerticesTotal
                  read(unit=iunit, fmt=*, iostat=err) global_block_id

                  if ( err .ne. 0 ) then
                     call mpas_log_write('Decomoposition file: ' // trim
                                          MPAS_LOG_CRIT, intArgs=(/parti
                  end if
                  call mpas_get_owning_proc(dminfo, global_block_id, own
                  local_nvertices(owning_proc+1) = local_nvertices(ownin
               end do

               read(unit=iunit, fmt=*, iostat=err)

               if ( err == 0 ) then
                  call mpas_log_write('Decomposition file: ' // trim(fil
                                       MPAS_LOG_CRIT, intArgs=(/partial_
               end if

           global_start(1) = 1
           do i=2,dminfo % nprocs
              global_start(i) = global_start(i-1) + local_nvertices(i-1)
           end do

           rewind(unit=iunit)

           do i=1,partial_global_graph_info % nVerticesTotal
              read(unit=iunit, fmt=*, iostat=err) global_block_id
              call mpas_get_owning_proc(dminfo, global_block_id, owning_
              global_list(global_start(owning_proc+1)) = i
              global_start(owning_proc+1) = global_start(owning_proc+1) 
           end do

           global_start(1) = 0
           do i=2,dminfo % nprocs
              global_start(i) = global_start(i-1) + local_nvertices(i-1)
           end do

           call mpas_dmpar_bcast_ints(dminfo, dminfo % nprocs, local_nve
           allocate(local_cell_list(local_nvertices(dminfo % my_proc_id 
           allocate(local_block_list(local_nvertices(dminfo % my_proc_id

           call mpas_dmpar_scatter_ints(dminfo, dminfo % nprocs, local_n
                                   global_start, local_nvertices, global

           ! Reset global start for second read of global_block_list
           global_start(1) = 1
           do i=2,dminfo % nprocs
              global_start(i) = global_start(i-1) + local_nvertices(i-1)
           end do

           rewind(unit=iunit)

           do i=1,partial_global_graph_info % nVerticesTotal
              read(unit=iunit, fmt=*) global_block_id
              call mpas_get_owning_proc(dminfo, global_block_id, owning_
              global_list(global_start(owning_proc+1)) = global_block_id
              global_start(owning_proc+1) = global_start(owning_proc+1) 
           end do

           ! Recompute global start after second read of global_block_li
           global_start(1) = 0
           do i=2,dminfo % nprocs
              global_start(i) = global_start(i-1) + local_nvertices(i-1)
           end do

           call mpas_dmpar_scatter_ints(dminfo, dminfo % nprocs, local_n
                                   global_start, local_nvertices, global

           close(unit=iunit)
           call mpas_release_unit(iunit)

        else

           call mpas_dmpar_bcast_ints(dminfo, dminfo % nprocs, local_nve
           allocate(local_cell_list(local_nvertices(dminfo % my_proc_id 
           allocate(local_block_list(local_nvertices(dminfo % my_proc_id

           call mpas_dmpar_scatter_ints(dminfo, dminfo % nprocs, local_n
                                   global_start, local_nvertices, global

           call mpas_dmpar_scatter_ints(dminfo, dminfo % nprocs, local_n
                                   global_start, local_nvertices, global
        end if

        if(blocks_per_proc == 0) then
           no_blocks = .true.
           blocks_per_proc = 1
        end if

        if(no_blocks) then
           allocate(block_id(blocks_per_proc))
           allocate(block_start(blocks_per_proc))
           allocate(block_count(blocks_per_proc))

           block_id(1) = numBlocks + 1
           block_start(1) = 0
           block_count(1) = 0
        else
           allocate(sorted_local_cell_list(2, local_nvertices(dminfo % m
           allocate(block_id(blocks_per_proc))
           allocate(block_start(blocks_per_proc))
           allocate(block_count(blocks_per_proc))

           do i = 1, blocks_per_proc
             block_start = 0
             block_count = 0
           end do
   
           do i = 1,local_nvertices(dminfo % my_proc_id +1)
             call mpas_get_local_block_id(dminfo, local_block_list(i), l
     
             block_id(local_block_id+1) = local_block_list(i)
     
             sorted_local_cell_list(1, i) = local_block_list(i)
             sorted_local_cell_list(2, i) = local_cell_list(i)
     
             block_count(local_block_id+1) = block_count(local_block_id+
           end do
   
           call mpas_quicksort(local_nvertices(dminfo % my_proc_id + 1),
   
           do i = 1, local_nvertices(dminfo % my_proc_id+1)
             local_cell_list(i) = sorted_local_cell_list(2, i)
           end do
   
           do i = 2,blocks_per_proc
             block_start(i) = block_start(i-1) + block_count(i-1)
           end do

           deallocate(sorted_local_cell_list)
           deallocate(local_block_list)
           deallocate(local_nvertices)
           deallocate(global_start)
           deallocate(global_list)
        end if
      else

        if (dminfo % my_proc_id == IO_NODE) then
           allocate(local_cell_list(partial_global_graph_info % nVertice
           allocate(block_id(1))
           allocate(block_start(1))
           allocate(block_count(1))
           block_id(1) = 0
           block_start(1) = 0
           block_count(1) = size(local_cell_list)
           do i=1,size(local_cell_list)
             local_cell_list(i) = i
           end do
        else
           allocate(local_cell_list(1))
           allocate(block_id(1))
           allocate(block_start(1))
           allocate(block_count(1))
           local_cell_list(1) = 0
           block_id(1) = numBlocks + 1
           block_start(1) = 0
           block_count(1) = 0
        end if
      end if

      call mpas_timer_stop('mpas_block_decomp_cells_for_proc')

   end subroutine mpas_block_decomp_cells_for_proc!}}}

!***********************************************************************
!
!  routine mpas_block_decomp_scotch
!
!> \brief   Use PT-Scotch to generate the graph partitioning
!> \author  Abishek Gopal
!> \date    12/05/25
!> \details
!>  This routine invokes the PT-Scotch library to first construct a dist
!>  partial global graph information read by each processor, then partit
!>  specified number of blocks, and after redistributing the graph, it f
!>  local block ids (for each MPI rank) to the IO_NODE to write out to a
!>  specified prefix.
!
!-----------------------------------------------------------------------
#ifdef MPAS_SCOTCH
   subroutine mpas_block_decomp_scotch(dminfo, partial_global_graph_info

      use mpas_timer, only : mpas_timer_start, mpas_timer_stop
#ifdef MPAS_USE_MPI_F08
      use mpi_f08, only : MPI_Comm, MPI_INTEGER, MPI_Comm_dup, MPI_Comm_
#else
      use mpi
#endif

      implicit none

      type (dm_info), intent(inout) :: dminfo !< Input: domain informati
      type (graph), intent(in) :: partial_global_graph_info !< Input: Gl
      character (len=*), intent(in) :: blockFilePrefix !< Input: File pr
      character (len=*), intent(out) :: blockFilename !< Output: Block d

      integer, dimension(:), pointer :: global_start
      ! integer, dimension(:), allocatable :: local_cell_list ! May be n
      integer, dimension(:), allocatable :: local_block_list

      integer, dimension(:), allocatable ::global_block_id_arr, local_bl
      integer :: i, ounit, ostatus, j, k
      integer :: err, ierr
      integer, dimension(:), pointer :: local_nvertices
      integer :: num_local_vertices !< Number of local vertices for this

      integer :: nLocEdgesGraph = 0, nLocVerticesGraph = 0, edgelocsiz =
      character (len=StrKIND) :: partitionFilePrefix
      integer, dimension(:), allocatable :: edgeloctab, vertloctab
      type(scotchm_strat) :: stradat
      type(scotchm_dgraph) :: scotchdgraph
      type(scotchm_dgraph) :: scotchdgraph_redist
      integer :: mpi_ierr
#ifdef MPAS_USE_MPI_F08
      type (MPI_Comm) :: localcomm
#else
      integer :: localcomm
#endif

      ! Check that Scotch has not been built with 64-bit integers
      ! Exit otherwise
      call scotch_checkintsize()

      allocate(local_nvertices(dminfo % nprocs))
      allocate(global_start(dminfo % nprocs))
      allocate(global_block_id_arr(partial_global_graph_info % nVertices
      allocate(local_block_id_arr(partial_global_graph_info % nVertices)

      call mpas_timer_start('scotch_total')

      ! Count the number of edges (including to ghost cells) in the port
      ! owned by the current rank. Each edge is counted twice, once for 
      ! with the exception of edges to ghost vertices, which are counted
      do i=1,partial_global_graph_info % nVertices
         do j=1,partial_global_graph_info % nAdjacent(i)
            if (partial_global_graph_info % adjacencyList(j,i) == 0) cyc
            nLocEdgesGraph = nLocEdgesGraph + 1
            ! call mpas_log_write('i=$i j=$i adj= $i', intArgs=(/i,j,par
         end do
      end do

      ! Holds the adjacency array for every local vertex
      allocate(edgeloctab(nLocEdgesGraph))
      ! Array of start indices in edgeloctab for each local vertex
      allocate(vertloctab(partial_global_graph_info % nVertices + 1))

      ! Fill up edgeloctab and vertloctab
      k = 1
      do i=1,partial_global_graph_info % nVertices
         vertloctab(i) = k
         do j=1,partial_global_graph_info % nAdjacent(i)
            if (partial_global_graph_info % adjacencyList(j,i) == 0) cyc
            edgeloctab(k) = partial_global_graph_info % adjacencyList(j,
            k = k + 1
         end do
      end do
      vertloctab(partial_global_graph_info % nVertices+1) = nLocEdgesGra

      ! Duplicate the communicator to be used by Scotch
      call MPI_Comm_dup(dminfo % comm, localcomm, mpi_ierr)
      if (mpi_ierr /= 0) then
         call mpas_log_write('Cannot duplicate communicator', MPAS_LOG_C
      endif
      ! Initialize the Scotch graph data structure, and an extra one to 
#ifdef MPAS_USE_MPI_F08
      call scotch_dgraphinit(scotchdgraph, localcomm% mpi_val)
      call scotch_dgraphinit(scotchdgraph_redist, localcomm% mpi_val)
#else
      call scotch_dgraphinit(scotchdgraph, localcomm)
      call scotch_dgraphinit(scotchdgraph_redist, localcomm)
#endif

      ! From Scotch documentation: edgelocsiz is lower-bounded by the mi
      ! of the edge array required to encompass all used adjacency value
      ! therefore at least equal to the maximum of the vendloctab entrie
      ! local vertices, minus baseval; it can be set to edgelocnbr if th
      edgelocsiz = maxval(vertloctab) - 1

      nLocVerticesGraph = partial_global_graph_info % nVertices

      ! Build the distributed Scotch graph and save it in scotchdgraph
      ! Note: Optional arguments veloloctab, vlblloctab, edgegsttab, and
      call scotch_dgraphbuild (scotchdgraph, &
                        nLocVerticesGraph, & ! num of local vertices on 
                        vertloctab, & ! Array of start indices in edgelo
                        nLocEdgesGraph, & ! Number of local edges, inclu
                        edgelocsiz, & ! Defined previously
                        edgeloctab) ! Holds the adjacency array for ever

      ! Only needed during development/debugging. 
      call scotch_dgraphcheck (scotchdgraph)

      ! Initialize the strategy data structure
      call scotch_stratinit (stradat)

      call mpas_timer_start('scotch_graph_partitioning')
      ! Partition the distributed graph and save the result in local_blo
      npart = dminfo % nProcs
      call scotch_dgraphpart (scotchdgraph, npart, stradat, local_block_

      call mpas_timer_stop('scotch_graph_partitioning')

      ! After the paritioning above, each processor would not necessaril
      ! vertices it owns. To obtain this information, Scotch provides a 
      ! to all processors, so that each processor has information about 
      call scotch_dgraphredist(scotchdgraph, & ! Input: original distrib
                                 local_block_id_arr, & ! Input: the part
                                 scotchdgraph_redist, & ! Output: re-dis
                                 num_local_vertices) ! Output: number of

      ! DO NOT REMOVE: This call is required if we want to read the loca
      ! instead of reading it from the output partition file.
      ! Extract the local cell list from the re-distributed graph.
      ! allocate(local_cell_list(num_local_vertices))
      ! call scotch_dgraphdata(scotchdgraph_redist, local_cell_list)
      ! do i=1,num_local_vertices
      !    call mpas_log_write('local_cell_list($i): $i',MPAS_LOG_ERR, i
      ! end do

      allocate(local_block_list(num_local_vertices))

      local_block_list(:)=dminfo % my_proc_id

      ! Using the local_nvertices array to hold the original number of v
      ! the partial graph readb by each processor. Might need to use a d
      ! to clear up potential confusion.
      local_nvertices(dminfo % my_proc_id + 1) = partial_global_graph_in

      ! call mpas_log_write('local_nvertices($i): $i', MPAS_LOG_ERR, int

      ! Gather all the partial_global_graph_info % nVertices to IO_NODE.
      ! num_local_vertices is the number of vertices that this processor
      ! Scotch paritioning. Whereas artial_global_graph_info % nVertices
      ! resident in the partial graph read by this processor. The latter
      ! local_block_id_arr.
      call MPI_Gather( partial_global_graph_info % nVertices, 1, MPI_INT
                           1, MPI_INTEGER, 0, localcomm, ierr)

      ! Compute the displacements for gathering all the local_block_id_a
      global_start(1) = 0
      do i=2,dminfo % nprocs
         global_start(i) = global_start(i-1) + local_nvertices(i-1)
      end do

      ! Gather all the local block ids to global_block_id_arr so IO_NODE
      call MPI_Gatherv( local_block_id_arr, partial_global_graph_info % 
                              local_nvertices, global_start, MPI_INTEGER
      ! Write out the paritioning data to a file from IO_NODE
      if (dminfo % my_proc_id == IO_NODE) then
         partitionFilePrefix=trim(blockFilePrefix)
         if (trim(partitionFilePrefix) == '') then
            write(partitionFilePrefix,'(i0,a)') partial_global_graph_inf
         end if
         write(blockFilename,'(a,i0)') trim(partitionFilePrefix), dminfo

         call mpas_log_write('Writing out Scotch Graph partitioning data
         call mpas_new_unit(ounit)
         open(unit=ounit, file=trim(blockFilename), form='formatted', st
         do i=1,partial_global_graph_info % nVerticesTotal
            write(unit=ounit, fmt='(i0)', iostat=err) global_block_id_ar
         end do
         close(unit=ounit)
         call mpas_release_unit(ounit)
      end if

      ! Clean up
      call scotch_dgraphexit (scotchdgraph)
      call scotch_dgraphexit (scotchdgraph_redist)
      call scotch_stratexit (stradat)

      deallocate(edgeloctab)
      deallocate(vertloctab)
      deallocate(local_block_list)
      deallocate(local_nvertices)
      deallocate(global_start)
      deallocate(global_block_id_arr)
      deallocate(local_block_id_arr)

      call MPI_Comm_free(localcomm, mpi_ierr)

      call mpas_timer_stop('scotch_total')

   end subroutine mpas_block_decomp_scotch
#endif

!***********************************************************************
!
!  routine mpas_block_decomp_partitioned_edge_list
!
!> \brief   Partitions list of edges for a processor
!> \author  Doug Jacobsen
!> \date    03/26/13
!> \details 
!>  This routine partitions a list of edges for each processor, based on
!>  Output edge list has 0-Halo edges first, followed by halo edges.
!
!-----------------------------------------------------------------------
   subroutine mpas_block_decomp_partitioned_edge_list(nCells, cellIDList

      implicit none

      integer, intent(in) :: nCells !< Input: Number of owned cells
      integer, intent(in) :: maxCells !< Input: Maximum number of cells 
      integer, intent(in) :: nEdges !< Input: Number of edges
      integer, dimension(nCells), intent(in) :: cellIDList !< Input: Lis
      integer, dimension(maxCells, nEdges), intent(in) :: cellsOnEdge !<
      integer, dimension(nEdges), intent(inout) :: edgeIDList !< Input/O
      integer, intent(inout) :: ghostEdgeStart !< Input/Output: Index to

      integer :: i, j, lastEdge
      integer, dimension(nEdges) :: edgeIDListLocal
      type (hashtable) :: h

      call mpas_hash_init(h)

      do i=1,nCells
         ! OPTIMIZATION: Actually, if we can assume that all cellIDs are
         if (.not. mpas_hash_search(h, cellIDList(i))) call mpas_hash_in
      end do

      lastEdge = 0
      ghostEdgeStart = nEdges+1

      edgeIDListLocal(:) = edgeIDList(:)

      do i=1,nEdges
         do j=1,maxCells
            if (cellsOnEdge(j,i) /= 0) exit
         end do
         if (j > maxCells) &
            call mpas_log_write('Error in block_decomp_partitioned_edge_
               'edge/vertex is not adjacent to any valid cells', MPAS_LO
         if (mpas_hash_search(h, cellsOnEdge(j,i))) then
            lastEdge = lastEdge + 1
            edgeIDList(lastEdge) = edgeIDListLocal(i)
         else
            ghostEdgeStart = ghostEdgeStart - 1
            edgeIDList(ghostEdgeStart) = edgeIDListLocal(i)
         end if
         if (ghostEdgeStart <= lastEdge) then
           call mpas_log_write('block_decomp_partitioned_edge_list: ' //
              'Somehow we have more edges than we thought we should.', M
         end if
      end do

      if (ghostEdgeStart /= lastEdge + 1) then
         call mpas_log_write('block_decomp_partitioned_edge_list:' // &
            ' Somehow we didn''t have enough edges to fill edgeIDList.',
      end if

      call mpas_hash_destroy(h)

   end subroutine mpas_block_decomp_partitioned_edge_list!}}}

!***********************************************************************
!
!  routine mpas_block_decomp_all_edges_in_block
!
!> \brief   Determines all edges in a block.
!> \author  Doug Jacobsen
!> \date    03/26/13
!> \details 
!>  This routine creates a list of all edges that are in a block, based 
!
!-----------------------------------------------------------------------
   subroutine mpas_block_decomp_all_edges_in_block(maxEdges, nCells, nEd

      implicit none

      integer, intent(in) :: maxEdges !< Input: Maximum number of edges 
      integer, intent(in) :: nCells !< Input: Number of owned cells
      integer, dimension(nCells), intent(in) :: nEdgesOnCell !< Input: N
      integer, dimension(maxEdges, nCells), intent(in) :: edgesOnCell !<
      integer, intent(out) :: nEdges !< Output: Number of edges in block
      integer, dimension(:), pointer :: edgeList !< Output: List of edge

      integer :: i, j, k
      type (hashtable) :: h

      call mpas_hash_init(h)

      do i=1,nCells
         do j=1,nEdgesOnCell(i)
            if (.not. mpas_hash_search(h, edgesOnCell(j,i))) call mpas_h
         end do
      end do

      nEdges = mpas_hash_size(h)
      allocate(edgeList(nEdges))

      call mpas_hash_destroy(h)

      call mpas_hash_init(h)

      k = 0
      do i=1,nCells
         do j=1,nEdgesOnCell(i)
            if (.not. mpas_hash_search(h, edgesOnCell(j,i))) then
               k = k + 1
               if (k > nEdges) then
                 call mpas_log_write('block_decomp_all_edges_in_block: '
                    'Trying to add more edges than expected.', MPAS_LOG_
                 return
               end if
               edgeList(k) = edgesOnCell(j,i)
               call mpas_hash_insert(h, edgesOnCell(j,i)) 
            end if
         end do
      end do

      call mpas_hash_destroy(h)

      if (k < nEdges) then
         call mpas_log_write('block_decomp_all_edges_in_block: ' // &
            'Listed fewer edges than expected.', MPAS_LOG_CRIT)
      end if

   end subroutine mpas_block_decomp_all_edges_in_block!}}}

!***********************************************************************
!
!  routine mpas_block_decomp_add_halo
!
!> \brief   Add halo to block
!> \author  Doug Jacobsen
!> \date    03/26/13
!> \details 
!>  This routine adds a halo layer to the block.
!
!-----------------------------------------------------------------------
   subroutine mpas_block_decomp_add_halo(dminfo, local_graph_info, local

      implicit none

      type (dm_info), intent(in) :: dminfo !< Input: Domain information
      type (graph), intent(in) :: local_graph_info !< Input: Local graph
      type (graph), intent(out) :: local_graph_with_halo !< Output: Loca

      integer :: i, j, k
      type (hashtable) :: h


      call mpas_hash_init(h)

      do i=1,local_graph_info % nVertices
         call mpas_hash_insert(h, local_graph_info % vertexID(i))
      end do

      do i=1,local_graph_info % nVertices
         do j=1,local_graph_info % nAdjacent(i)
            if (local_graph_info % adjacencyList(j,i) /= 0) then
               if (.not. mpas_hash_search(h, local_graph_info % adjacenc
                  call mpas_hash_insert(h, local_graph_info % adjacencyL
               end if
            end if
         end do
      end do 


      local_graph_with_halo % nVertices = local_graph_info % nVertices
      local_graph_with_halo % maxDegree = local_graph_info % maxDegree
      local_graph_with_halo % nVerticesTotal = mpas_hash_size(h)
      local_graph_with_halo % ghostStart = local_graph_with_halo % nVert
      allocate(local_graph_with_halo % vertexID(local_graph_with_halo % 
      allocate(local_graph_with_halo % nAdjacent(local_graph_with_halo %
      allocate(local_graph_with_halo % adjacencyList(local_graph_with_ha

      call mpas_hash_destroy(h)

      call mpas_hash_init(h)

      do i=1,local_graph_info % nVertices
         if (mpas_hash_search(h, local_graph_info % vertexID(i))) &
           call mpas_log_write('block_decomp_add_halo: ' // &
             'There appear to be duplicates in vertexID list.', MPAS_LOG
         call mpas_hash_insert(h, local_graph_info % vertexID(i)) 
         local_graph_with_halo % vertexID(i) = local_graph_info % vertex
         local_graph_with_halo % nAdjacent(i) = local_graph_info % nAdja
         local_graph_with_halo % adjacencyList(:,i) = local_graph_info %
      end do

      k = local_graph_with_halo % ghostStart
      if (mpas_hash_size(h) /= k-1) &
         call mpas_log_write('block_decomp_add_halo: ' // &
           'Somehow we don''t have the right number of non-ghost cells.'
      do i=1,local_graph_info % nVertices
         do j=1,local_graph_info % nAdjacent(i)
            if (local_graph_info % adjacencyList(j,i) /= 0) then
               if (.not. mpas_hash_search(h, local_graph_info % adjacenc
                  call mpas_hash_insert(h, local_graph_info % adjacencyL
                  local_graph_with_halo % vertexID(k) = local_graph_info
                  k = k + 1
               end if
            end if
         end do
      end do 
      if (local_graph_with_halo % nVerticesTotal /= k-1) &
         call mpas_log_write('block_decomp_add_halo: ' // &
           'Somehow we don''t have the right number of total cells.', MP

      call mpas_hash_destroy(h)

   end subroutine mpas_block_decomp_add_halo!}}}

!***********************************************************************
!
!  routine mpas_get_blocks_per_proc
!
!> \brief   Determine number of blocks per processor
!> \author  Doug Jacobsen
!> \date    03/26/13
!> \details 
!>  This routine returns the number of blocks a specific processor owns.
!
!-----------------------------------------------------------------------
   subroutine mpas_get_blocks_per_proc(dminfo, proc_number, blocks_per_p
     type(dm_info), intent(in) :: dminfo !< Input: Domain Information
     integer, intent(in) :: proc_number !< Input: Processor number
     integer, intent(out) :: blocks_per_proc !< Output: Number of blocks

     integer :: blocks_per_proc_min, even_blocks, remaining_blocks
     integer :: i, owning_proc, local_block_id

     if(.not. dminfo % explicitDecomp) then
       if(dminfo % total_blocks > dminfo % nProcs) then
         blocks_per_proc_min = dminfo % total_blocks / dminfo % nProcs
         remaining_blocks = dminfo % total_blocks - (blocks_per_proc_min
         even_blocks = dminfo % total_blocks - remaining_blocks
  
         blocks_per_proc = blocks_per_proc_min
  
         if(proc_number < remaining_blocks) then
           blocks_per_proc = blocks_per_proc + 1
         end if
       else
         if(dminfo % my_proc_id < dminfo % total_blocks) then
           blocks_per_proc = 1
         else
           blocks_per_proc = 0
         end if
       end if
     else
       blocks_per_proc = 0
       do i = 0, dminfo % total_blocks-1
         call mpas_get_owning_proc(dminfo, i, owning_proc)
         if(owning_proc == proc_number) then
           call mpas_get_local_block_id(dminfo, i, local_block_id)
           blocks_per_proc = max(blocks_per_proc, local_block_id+1)
         end if
       end do
     end if

   end subroutine mpas_get_blocks_per_proc!}}}

!***********************************************************************
!
!  routine mpas_get_local_block_id
!
!> \brief   Determine the local ID of a block
!> \author  Doug Jacobsen
!> \date    03/26/13
!> \details 
!>  This routine returns the local block ID on the owning processor.
!
!-----------------------------------------------------------------------
   subroutine mpas_get_local_block_id(dminfo, global_block_number, local
     type(dm_info), intent(in) :: dminfo !< Input: Domain Information
     integer, intent(in) :: global_block_number !< Input: Global block i
     integer, intent(out) :: local_block_number !< Output: Local block i

     integer :: blocks_per_proc_min, even_blocks, remaining_blocks

     if(.not.dminfo % explicitDecomp) then
       if(dminfo % total_blocks > dminfo % nProcs) then
         blocks_per_proc_min = dminfo % total_blocks / dminfo % nProcs
         remaining_blocks = dminfo % total_blocks - (blocks_per_proc_min
         even_blocks = dminfo % total_blocks - remaining_blocks
  
         if(global_block_number > even_blocks) then
             local_block_number = blocks_per_proc_min
         else
             local_block_number = mod(global_block_number, blocks_per_pr
         end if
       else
         local_block_number = 0
       end if
     else
       local_block_number = dminfo % block_local_id_list(global_block_nu
     end if
   end subroutine mpas_get_local_block_id!}}}

!***********************************************************************
!
!  routine mpas_get_owning_proc
!
!> \brief   Determine the owning processor ID for a specific block.
!> \author  Doug Jacobsen
!> \date    03/26/13
!> \details 
!>  This routine returns the ID of the processor that owns a specific bl
!
!-----------------------------------------------------------------------
   subroutine mpas_get_owning_proc(dminfo, global_block_number, owning_p
     type(dm_info), intent(in) :: dminfo !< Input: Domain Information
     integer, intent(in) :: global_block_number !< Input: Global block i
     integer, intent(out) :: owning_proc !< Output: Processor number tha

     integer :: blocks_per_proc_min, even_blocks, remaining_blocks

     if(.not.dminfo % explicitDecomp) then
       if(dminfo % total_blocks >= dminfo % nProcs) then
         blocks_per_proc_min = dminfo % total_blocks / dminfo % nProcs
         remaining_blocks = dminfo % total_blocks - (blocks_per_proc_min
         even_blocks = dminfo % total_blocks - remaining_blocks

         if((global_block_number+1) > even_blocks) then
             owning_proc = global_block_number - even_blocks
         else
             owning_proc = global_block_number / blocks_per_proc_min
         end if
       else
         owning_proc = global_block_number
       end if
     else
       owning_proc = dminfo % block_proc_list(global_block_number+1)
     end if
   end subroutine mpas_get_owning_proc!}}}

!***********************************************************************
!
!  routine mpas_build_block_proc_list
!
!> \brief   Build list of blocks per processor
!> \author  Doug Jacobsen
!> \date    03/26/13
!> \details 
!>  This routine builds the mapping of blocks to processors. Most useful
!
!-----------------------------------------------------------------------
   subroutine mpas_build_block_proc_list(dminfo, procFilePrefix)!{{{

     implicit none

     type(dm_info), intent(inout) :: dminfo !< Input: Domain information
     character (len=*), intent(in) :: procFilePrefix

     integer :: iounit, istatus, i, owning_proc
     character (len=StrKIND) :: filename

     integer, dimension(:), allocatable :: block_counter

     if(.not.dminfo % explicitDecomp) return

     allocate(dminfo % block_proc_list(dminfo % total_blocks))
     allocate(dminfo % block_local_id_list(dminfo % total_blocks))

     if (dminfo % my_proc_id == IO_NODE) then
         allocate(block_counter(dminfo % nProcs))
         block_counter = 0

         if (dminfo % nProcs < 10) then
            write(filename,'(a,i1)') trim(procFilePrefix), dminfo % nPro
         else if (dminfo % nProcs < 100) then
            write(filename,'(a,i2)') trim(procFilePrefix), dminfo % nPro
         else if (dminfo % nProcs < 1000) then
            write(filename,'(a,i3)') trim(procFilePrefix), dminfo % nPro
         else if (dminfo % nProcs < 10000) then
            write(filename,'(a,i4)') trim(procFilePrefix), dminfo % nPro
         else if (dminfo % nProcs < 100000) then
            write(filename,'(a,i5)') trim(procFilePrefix), dminfo % nPro
         else if (dminfo % nProcs < 1000000) then
            write(filename,'(a,i6)') trim(procFilePrefix), dminfo % nPro
         else if (dminfo % nProcs < 10000000) then
            write(filename,'(a,i7)') trim(procFilePrefix), dminfo % nPro
         end if        

         call mpas_new_unit(iounit)
         open(unit=iounit, file=trim(filename), form='formatted', status

         do i=1,dminfo % total_blocks
           read(unit=iounit, fmt=*) owning_proc

           dminfo % block_proc_list(i) = owning_proc
           dminfo % block_local_id_list(i) = block_counter(owning_proc+1

           block_counter(owning_proc+1) = block_counter(owning_proc+1) +
         end do

         close(unit=iounit)
         call mpas_release_unit(iounit)
         deallocate(block_counter)
         call mpas_dmpar_bcast_ints(dminfo, dminfo % total_blocks, dminf
         call mpas_dmpar_bcast_ints(dminfo, dminfo % total_blocks, dminf
     else
         call mpas_dmpar_bcast_ints(dminfo, dminfo % total_blocks, dminf
         call mpas_dmpar_bcast_ints(dminfo, dminfo % total_blocks, dminf
     endif

   end subroutine mpas_build_block_proc_list!}}}

!***********************************************************************
!
!  routine mpas_finish_block_proc_list
!
!> \brief   Destroy list of blocks per processor
!> \author  Doug Jacobsen
!> \date    03/26/13
!> \details 
!>  This routine destroys the mapping of blocks to processors.
!
!-----------------------------------------------------------------------
   subroutine mpas_finish_block_proc_list(dminfo)!{{{
     type (dm_info), intent(inout) :: dminfo

     if(.not.dminfo % explicitDecomp) return
     deallocate(dminfo % block_proc_list)
     deallocate(dminfo % block_local_id_list)
   end subroutine mpas_finish_block_proc_list!}}}

end module mpas_block_decomp
