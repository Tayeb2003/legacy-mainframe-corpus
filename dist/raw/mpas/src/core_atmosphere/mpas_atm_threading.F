! Copyright (c) 2015,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
module mpas_atm_threading


    contains


    !-------------------------------------------------------------------
    !  routine mpas_atm_threading_init
    !
    !> \brief  Pre-computes thread loop bounds for cell, edge, and verte
    !> \author Michael Duda
    !> \date   6 July 2015
    !> \details
    !>  This routine is responsible for computing thread loop bounds for
    !>  edge, and vertex elements in each block of the input blocklist a
    !>  Starting and ending loop bounds are computed for these three ele
    !>  types for all elements (e.g., nCells) as well as owned elements 
    !>  nCellsSolve).
    !>
    !>  When MPAS is compiled without OpenMP support, this routine compu
    !>  bounds as though there is just a single thread; otherwise, it is
    !>  that all threads (given by OMP_get_num_threads()) will be used t
    !>  decompose each of the element ranges.
    !>
    !>  At present, a return value of 0 is always returned in the option
    !>  output argument, ierr.
    !
    !-------------------------------------------------------------------
    subroutine mpas_atm_threading_init(blocklist, ierr) 

        use mpas_derived_types, only : block_type
        use mpas_pool_routines, only : mpas_pool_get_dimension, mpas_poo
#ifdef MPAS_OPENMP
        use omp_lib
#endif

        implicit none

        type (block_type), pointer :: blocklist
        integer, intent(out), optional :: ierr

        type (block_type), pointer :: block
        integer :: threadid
        integer, pointer :: nCells, nCellsSolve, nEdges, nEdgesSolve, nV

        integer :: nThreads
        integer, dimension(:), pointer :: cellThreadStart, cellThreadEnd
        integer, dimension(:), pointer :: cellSolveThreadStart, cellSolv
        integer, dimension(:), pointer :: edgeThreadStart, edgeThreadEnd
        integer, dimension(:), pointer :: edgeSolveThreadStart, edgeSolv
        integer, dimension(:), pointer :: vertexThreadStart, vertexThrea
        integer, dimension(:), pointer :: vertexSolveThreadStart, vertex

        
        if (present(ierr)) ierr = 0

        block => blocklist
        do while (associated(block))
#ifdef MPAS_OPENMP
!$OMP PARALLEL
!$OMP MASTER
            nThreads = OMP_get_num_threads()
!$OMP END MASTER
!$OMP END PARALLEL
#else 
            nThreads = 1
#endif 

            allocate(cellThreadStart(nThreads))
            allocate(cellThreadEnd(nThreads))
            allocate(cellSolveThreadStart(nThreads))
            allocate(cellSolveThreadEnd(nThreads))
            allocate(edgeThreadStart(nThreads))
            allocate(edgeThreadEnd(nThreads))
            allocate(edgeSolveThreadStart(nThreads))
            allocate(edgeSolveThreadEnd(nThreads))
            allocate(vertexThreadStart(nThreads))
            allocate(vertexThreadEnd(nThreads))
            allocate(vertexSolveThreadStart(nThreads))
            allocate(vertexSolveThreadEnd(nThreads))

            call mpas_pool_get_dimension(block % dimensions, 'nCells', n
            call mpas_pool_get_dimension(block % dimensions, 'nCellsSolv
            call mpas_pool_get_dimension(block % dimensions, 'nEdges', n
            call mpas_pool_get_dimension(block % dimensions, 'nEdgesSolv
            call mpas_pool_get_dimension(block % dimensions, 'nVertices'
            call mpas_pool_get_dimension(block % dimensions, 'nVerticesS

#ifdef MPAS_OPENMP
!$OMP PARALLEL PRIVATE(threadid)
            threadid = OMP_get_thread_num()

            cellThreadStart(threadid+1) = (threadid * nCells / nThreads)
            cellThreadEnd(threadid+1)   = ((threadid+1) * nCells / nThre
            cellSolveThreadStart(threadid+1) = (threadid * nCellsSolve /
            cellSolveThreadEnd(threadid+1)   = ((threadid+1) * nCellsSol
            edgeThreadStart(threadid+1) = (threadid * nEdges / nThreads)
            edgeThreadEnd(threadid+1)   = ((threadid+1) * nEdges / nThre
            edgeSolveThreadStart(threadid+1) = (threadid * nEdgesSolve /
            edgeSolveThreadEnd(threadid+1)   = ((threadid+1) * nEdgesSol
            vertexThreadStart(threadid+1) = (threadid * nVertices / nThr
            vertexThreadEnd(threadid+1)   = ((threadid+1) * nVertices / 
            vertexSolveThreadStart(threadid+1) = (threadid * nVerticesSo
            vertexSolveThreadEnd(threadid+1)   = ((threadid+1) * nVertic
!$OMP END PARALLEL
#else 
            cellThreadStart(1) = 1
            cellThreadEnd(1)   = nCells
            cellSolveThreadStart(1) = 1
            cellSolveThreadEnd(1)   = nCellsSolve
            edgeThreadStart(1) = 1
            edgeThreadEnd(1)   = nEdges
            edgeSolveThreadStart(1) = 1
            edgeSolveThreadEnd(1)   = nEdgesSolve
            vertexThreadStart(1) = 1
            vertexThreadEnd(1)   = nVertices
            vertexSolveThreadStart(1) = 1
            vertexSolveThreadEnd(1)   = nVerticesSolve
#endif 

            call mpas_pool_add_dimension(block % dimensions, 'nThreads',

            call mpas_pool_add_dimension(block % dimensions, 'cellThread
            call mpas_pool_add_dimension(block % dimensions, 'cellThread
            call mpas_pool_add_dimension(block % dimensions, 'cellSolveT
            call mpas_pool_add_dimension(block % dimensions, 'cellSolveT

            call mpas_pool_add_dimension(block % dimensions, 'edgeThread
            call mpas_pool_add_dimension(block % dimensions, 'edgeThread
            call mpas_pool_add_dimension(block % dimensions, 'edgeSolveT
            call mpas_pool_add_dimension(block % dimensions, 'edgeSolveT

            call mpas_pool_add_dimension(block % dimensions, 'vertexThre
            call mpas_pool_add_dimension(block % dimensions, 'vertexThre
            call mpas_pool_add_dimension(block % dimensions, 'vertexSolv
            call mpas_pool_add_dimension(block % dimensions, 'vertexSolv

            !
            ! Because pools make an internal copy of dimensions, we can 
            ! delete our copies of the thread bounds arrays
            !
            deallocate(cellThreadStart)
            deallocate(cellThreadEnd)
            deallocate(cellSolveThreadStart)
            deallocate(cellSolveThreadEnd)
            deallocate(edgeThreadStart)
            deallocate(edgeThreadEnd)
            deallocate(edgeSolveThreadStart)
            deallocate(edgeSolveThreadEnd)
            deallocate(vertexThreadStart)
            deallocate(vertexThreadEnd)
            deallocate(vertexSolveThreadStart)
            deallocate(vertexSolveThreadEnd)

            block => block % next
        end do

    end subroutine mpas_atm_threading_init


    !-------------------------------------------------------------------
    !  routine mpas_atm_threading_finalize
    !
    !> \brief  Deallocates memory associated with threading in MPAS
    !> \author Michael Duda
    !> \date   6 July 2015
    !> \details
    !>  This routine deallocates any memory that was allocated in the ca
    !>  mpas_atm_threading_init() for each block in the input block list
    !>
    !>  At present, a return value of 0 is always returned in the option
    !>  output argument, ierr.
    !
    !-------------------------------------------------------------------
    subroutine mpas_atm_threading_finalize(blocklist, ierr) 

        use mpas_derived_types, only : block_type
        use mpas_pool_routines, only : mpas_pool_remove_dimension

        implicit none

        type (block_type), pointer :: blocklist
        integer, intent(out), optional :: ierr

        type (block_type), pointer :: block


        if (present(ierr)) ierr = 0

        block => blocklist
        do while (associated(block))

            call mpas_pool_remove_dimension(block % dimensions, 'nThread

            call mpas_pool_remove_dimension(block % dimensions, 'cellThr
            call mpas_pool_remove_dimension(block % dimensions, 'cellThr
            call mpas_pool_remove_dimension(block % dimensions, 'cellSol
            call mpas_pool_remove_dimension(block % dimensions, 'cellSol

            call mpas_pool_remove_dimension(block % dimensions, 'edgeThr
            call mpas_pool_remove_dimension(block % dimensions, 'edgeThr
            call mpas_pool_remove_dimension(block % dimensions, 'edgeSol
            call mpas_pool_remove_dimension(block % dimensions, 'edgeSol

            call mpas_pool_remove_dimension(block % dimensions, 'vertexT
            call mpas_pool_remove_dimension(block % dimensions, 'vertexT
            call mpas_pool_remove_dimension(block % dimensions, 'vertexS
            call mpas_pool_remove_dimension(block % dimensions, 'vertexS

            block => block % next
        end do

    end subroutine mpas_atm_threading_finalize
 
end module mpas_atm_threading
