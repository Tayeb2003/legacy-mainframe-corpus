#define CONTIGUOUS contiguous,

! Copyright (c) 2021-2023 The University Corporation for Atmospheric Res
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at https://mpas-dev.github.io/license.h
!
!-----------------------------------------------------------------------
!  mpas_halo
!
!> \brief Communication of halos for groups of fields
!> \author Michael Duda
!> \date   29 September 2021
!> \details
!>  This module provides routines for defining groups of fields, and for
!>  communicating the halos of all fields in a group.
!
!-----------------------------------------------------------------------
module mpas_halo

    implicit none

    private

    public :: mpas_halo_init, &
              mpas_halo_finalize, &
              mpas_halo_exch_group_create, &
              mpas_halo_exch_group_complete, &
              mpas_halo_exch_group_destroy, &
              mpas_halo_exch_group_add_field, &
              mpas_halo_exch_group_full_halo_exch


    contains


    !-------------------------------------------------------------------
    !  routine mpas_halo_init
    !
    !> \brief Initialize halo exchange module
    !> \author Michael Duda
    !> \date   17 November 2021
    !> \details
    !>  This routine initialize the halo exchange module and must be
    !>  called before any other routine for building or exchanging halos
    !
    !-------------------------------------------------------------------
    subroutine mpas_halo_init(domain, iErr)

        use mpas_derived_types, only : domain_type
        use mpas_pool_routines, only : mpas_pool_create_pool

        ! Arguments
        type (domain_type), intent(inout) :: domain
        integer, optional, intent(out) :: iErr


        if (present(iErr)) then
           iErr = 0
        end if

        call mpas_pool_create_pool(domain % haloGroupPool)

    end subroutine mpas_halo_init


    !-------------------------------------------------------------------
    !  routine mpas_halo_finalize
    !
    !> \brief Finalize halo exchange module
    !> \author Michael Duda
    !> \date   17 November 2021
    !> \details
    !>  This routine finalize the halo exchange module and must be
    !>  called after all other calls for building or exchanging halos.
    !
    !-------------------------------------------------------------------
    subroutine mpas_halo_finalize(domain, iErr)

        use mpas_derived_types, only : domain_type
        use mpas_pool_routines, only : mpas_pool_destroy_pool

        ! Arguments
        type (domain_type), intent(inout) :: domain
        integer, optional, intent(out) :: iErr


        if (present(iErr)) then
           iErr = 0
        end if

        call mpas_pool_destroy_pool(domain % haloGroupPool)

    end subroutine mpas_halo_finalize


    !-------------------------------------------------------------------
    !  routine mpas_halo_exch_group_create
    !
    !> \brief Create a new group, to which fields can be later added
    !> \author Michael Duda
    !> \date   17 November 2021
    !> \details
    !>  This routine creates a new group, into which fields can be added
    !>  subsequent calls to mpas_halo_exch_group_add_field. After one or
    !>  fields have been added to a group created by this routine, a cal
    !>  mpas_halo_exch_group_complete must be made before the halos of f
    !>  in the group can be exchanged with a call to
    !>  mpas_halo_exch_group_full_halo_exch.
    !
    !-------------------------------------------------------------------
    subroutine mpas_halo_exch_group_create(domain, groupName, iErr)

        use mpas_derived_types, only : domain_type, mpas_pool_type
        use mpas_pool_routines, only : mpas_pool_create_pool, mpas_pool_

        ! Arguments
        type (domain_type), intent(inout) :: domain
        character (len=*), intent(in) :: groupName
        integer, optional, intent(out) :: iErr

        ! Local variables
        type (mpas_pool_type), pointer :: newGroup


        if (present(iErr)) then
           iErr = 0
        end if

        call mpas_pool_create_pool(newGroup)
        call mpas_pool_add_subpool(domain % haloGroupPool, groupName, ne

    end subroutine mpas_halo_exch_group_create


    !-------------------------------------------------------------------
    !  routine mpas_halo_exch_group_complete
    !
    !> \brief Complete the creation of an exchange group
    !> \author Michael Duda
    !> \date   29 September 2021
    !> \details
    !>  Complete the creation of an exchange group that was defined via 
    !>  to the mpas_halo_exch_group_create routine, and to which fields 
    !>  added through calls to mpas_halo_exch_group_add_field. This rout
    !>  must be called for an exchange group before the group can be use
    !>  calls to the mpas_halo_exch_group_full_halo_exch routine.
    !
    !-------------------------------------------------------------------
    subroutine mpas_halo_exch_group_complete(domain, groupName, iErr)

        use mpas_derived_types, only : domain_type, mpas_pool_type, mpas
                                       MPAS_POOL_REAL, MPAS_HALO_REAL, m
                                       field1DReal, field2DReal, field3D
        use mpas_pool_routines, only : mpas_pool_get_subpool, mpas_pool_
                                       mpas_pool_begin_iteration, mpas_p
                                       mpas_pool_remove_field, mpas_pool
        use mpas_log, only : mpas_log_write

        ! Arguments
        type (domain_type), intent(inout) :: domain
        character (len=*), intent(in) :: groupName
        integer, optional, intent(out) :: iErr

        ! Local variables
        integer :: i
        type (mpas_pool_type), pointer :: completedGroup
        type (mpas_pool_iterator_type) :: itr
        integer, dimension(:), pointer :: fieldHaloInfo
        integer, dimension(:), pointer :: haloLayers
        type (mpas_halo_group), pointer :: newGroup
        type (field1DReal), pointer :: r1d
        type (field2DReal), pointer :: r2d
        type (field3DReal), pointer :: r3d
        integer, pointer :: timeLevel


        if (present(iErr)) then
           iErr = 0
        end if

        call mpas_pool_get_subpool(domain % haloGroupPool, groupName, co

        !
        ! Add new mpas_halo_group to list of haloGroups in domain
        !
        allocate(newGroup)
        newGroup % groupName = groupName
        newGroup % next => domain % haloGroups
        domain % haloGroups => newGroup

        !
        ! Figure out how many fields are in this group
        !
        newGroup % nFields = 0
        call mpas_pool_begin_iteration(completedGroup)
        do while (mpas_pool_get_next_member(completedGroup, itr))
            if (itr % memberType == MPAS_POOL_CONFIG) then
                newGroup % nFields = newGroup % nFields + 1
            end if
        end do

        allocate(newGroup % fields(newGroup % nFields))

        !
        ! Fill in field entries for this group
        !
        i = 1
        call mpas_pool_begin_iteration(completedGroup)
        do while (mpas_pool_get_next_member(completedGroup, itr))
            if (itr % memberType == MPAS_POOL_CONFIG) then
                newGroup % fields(i) % fieldName = trim(itr % memberName

                call mpas_pool_get_dimension(completedGroup, trim(itr % 

                call mpas_pool_get_dimension(completedGroup, trim(itr % 

                call mpas_pool_get_dimension(completedGroup, trim(itr % 

                newGroup % fields(i) % nDims = fieldHaloInfo(2)
                newGroup % fields(i) % timeLevel = timeLevel

                select case (fieldHaloInfo(1))
                case (MPAS_POOL_REAL)
                    newGroup % fields(i) % fieldType = MPAS_HALO_REAL
                case default
                    call mpas_log_write('Only real-valued fields are sup
                                        messageType=MPAS_LOG_CRIT)
                end select

                if (fieldHaloInfo(1) == MPAS_POOL_REAL) then
                    if (fieldHaloInfo(2) == 1) then
                        call mpas_pool_get_field(completedGroup, trim(it
                        call mpas_halo_compact_halo_info(domain, r1d % s
                                                         haloLayers, &
                                                         newGroup % fiel
                                                         newGroup % fiel
                                                         newGroup % fiel
                    else if (fieldHaloInfo(2) == 2) then
                        call mpas_pool_get_field(completedGroup, trim(it
                        call mpas_halo_compact_halo_info(domain, r2d % s
                                                         haloLayers, &
                                                         newGroup % fiel
                                                         newGroup % fiel
                                                         newGroup % fiel
                    else if (fieldHaloInfo(2) == 3) then
                        call mpas_pool_get_field(completedGroup, trim(it
                        call mpas_halo_compact_halo_info(domain, r3d % s
                                                         haloLayers, &
                                                         newGroup % fiel
                                                         newGroup % fiel
                                                         newGroup % fiel
                    else
                        call mpas_log_write('Unsupported dimensionality 
                                            messageType=MPAS_LOG_CRIT)
                    end if
                else
                    call mpas_log_write('Unsupported field type in mpas_
                                        messageType=MPAS_LOG_CRIT)
                end if

                call mpas_pool_remove_field(completedGroup, trim(itr % m
                i = i + 1
            end if
        end do

        call mpas_halo_aggregate_group_info(newGroup)

        !
        ! Pre-allocate buffers and MPI request lists
        !
        allocate(newGroup % sendBuf(newGroup % groupSendBufSize))
        allocate(newGroup % recvBuf(newGroup % groupRecvBufSize))
        allocate(newGroup % sendRequests(newGroup % nGroupSendNeighbors)
        allocate(newGroup % recvRequests(newGroup % nGroupRecvNeighbors)

        call mpas_pool_destroy_pool(completedGroup)
        call mpas_pool_remove_subpool(domain % haloGroupPool, groupName)

        call refactor_lists(domain, groupName, iErr)

        ! Logic to return early if there are no neighbors to send to
        if ( newGroup% nGroupSendNeighbors <=0 ) then
            return
        end if


        ! Always copy in the main data member first
        !$acc enter data copyin(newGroup)
        ! Then the data in the members of the type
        !$acc enter data copyin(newGroup % recvBuf(:), newGroup % sendBu
        !$acc enter data copyin(newGroup % fields(:))
        do i = 1, newGroup % nFields
            !$acc enter data copyin(newGroup % fields(i))
            !$acc enter data copyin(newGroup % fields(i) % nSendLists(:,
            !$acc enter data copyin(newGroup % fields(i) % packOffsets(:
            !$acc enter data copyin(newGroup % fields(i) % sendListSrc(:
            !$acc enter data copyin(newGroup % fields(i) % sendListDst(:
            !$acc enter data copyin(newGroup % fields(i) % nRecvLists(:,
            !$acc enter data copyin(newGroup % fields(i) % unpackOffsets
            !$acc enter data copyin(newGroup % fields(i) % recvListSrc(:
            !$acc enter data copyin(newGroup % fields(i) % recvListDst(:
        end do

    end subroutine mpas_halo_exch_group_complete


    !-------------------------------------------------------------------
    !  routine mpas_halo_exch_group_destroy
    !
    !> \brief Destroys a halo exchange group
    !> \author Michael Duda
    !> \date   17 November 2021
    !> \details
    !>  This routine frees memory associated with the named group, which
    !>  have been previously created with calls to mpas_halo_exch_group_
    !>  and mpas_halo_exch_group_complete.
    !
    !-------------------------------------------------------------------
    subroutine mpas_halo_exch_group_destroy(domain, groupName, iErr)

        use mpas_derived_types, only : domain_type, mpas_halo_group, MPA
        use mpas_log, only : mpas_log_write

        ! Arguments
        type (domain_type), intent(inout) :: domain
        character (len=*), intent(in) :: groupName
        integer, optional, intent(out) :: iErr

        ! Local variables
        integer :: i
        type (mpas_halo_group), pointer :: cursor, prev


        if (present(iErr)) then
           iErr = 0
        end if

        !
        ! Find this halo exhange group in the list of groups
        !
        nullify(prev)
        cursor => domain % haloGroups
        do while (associated(cursor))
            if (trim(cursor % groupName) == trim(groupName)) then
                exit
            end if

            prev => cursor
            cursor => cursor % next
        end do

        if (.not. associated(cursor)) then
            call mpas_log_write('Halo exchange group '//trim(groupName)/
                                messageType=MPAS_LOG_CRIT)
        end if

        !
        ! Unlink this exchange group
        !
        if (.not. associated(prev)) then
            domain % haloGroups => cursor % next
        else
            prev % next => cursor % next
        end if

        !
        ! Deallocate this exchange group
        !
        do i = 1, cursor % nFields
            deallocate(cursor % fields(i) % compactHaloInfo)
            deallocate(cursor % fields(i) % compactSendLists)
            deallocate(cursor % fields(i) % compactRecvLists)
            !$acc exit data delete(cursor % fields(i) % nSendLists(:,:))
            deallocate(cursor % fields(i) % nSendLists)
            !$acc exit data delete(cursor % fields(i) % sendListSrc(:,:,
            deallocate(cursor % fields(i) % sendListSrc)
            !$acc exit data delete(cursor % fields(i) % sendListDst(:,:,
            deallocate(cursor % fields(i) % sendListDst)
            !$acc exit data delete(cursor % fields(i) % packOffsets(:))
            deallocate(cursor % fields(i) % packOffsets)
            !$acc exit data delete(cursor % fields(i) % nRecvLists(:,:))
            deallocate(cursor % fields(i) % nRecvLists)
            !$acc exit data delete(cursor % fields(i) % recvListSrc(:,:,
            deallocate(cursor % fields(i) % recvListSrc)
            !$acc exit data delete(cursor % fields(i) % recvListDst(:,:,
            deallocate(cursor % fields(i) % recvListDst)
            !$acc exit data delete(cursor % fields(i) % unpackOffsets(:)
            deallocate(cursor % fields(i) % unpackOffsets)
            !$acc exit data delete(cursor % fields(i))
        end do
        ! Use finalize here in-case the copyins in ..._complete incremen
        !$acc exit data finalize delete(cursor % fields(:))
        deallocate(cursor % fields)
        deallocate(cursor % groupPackOffsets)
        deallocate(cursor % groupSendNeighbors)
        deallocate(cursor % groupSendOffsets)
        deallocate(cursor % groupSendCounts)
        deallocate(cursor % groupUnpackOffsets)
        deallocate(cursor % groupRecvNeighbors)
        deallocate(cursor % groupToFieldRecvIdx)
        deallocate(cursor % groupRecvOffsets)
        deallocate(cursor % groupRecvCounts)
        !$acc exit data delete(cursor % sendBuf(:))
        deallocate(cursor % sendBuf)
        !$acc exit data delete(cursor % recvBuf(:))
        deallocate(cursor % recvBuf)
        deallocate(cursor % sendRequests)
        deallocate(cursor % recvRequests)
        ! Finalize here as well, just in-case
        !$acc exit data finalize delete(cursor)
        deallocate(cursor)

    end subroutine mpas_halo_exch_group_destroy


    !-------------------------------------------------------------------
    !  routine mpas_halo_exch_group_add_field
    !
    !> \brief Add a field to a halo exchange group
    !> \author Michael Duda
    !> \date   17 November 2021
    !> \details
    !>  This routine adds the field named fieldName to the exchange grou
    !>  groupName. The timeLevel argument provides control over which ti
    !>  will be exchanged for the field. If the timeLevel argument is om
    !>  time level 1 of the field will be exchanged. The haloLayers argu
    !>  specifies which halo layers will be exchanged for the field; if 
    !>  is not specified, all halo layers will be exchanged.
    !
    !-------------------------------------------------------------------
    subroutine mpas_halo_exch_group_add_field(domain, groupName, fieldNa

        use mpas_derived_types, only : domain_type, mpas_pool_type, mpas
                                       field1DReal, field2DReal, field3D
        use mpas_pool_routines, only : mpas_pool_get_subpool, mpas_pool_
                                       mpas_pool_add_dimension, mpas_poo
        use mpas_log, only : mpas_log_write

        ! Arguments
        type (domain_type), intent(inout) :: domain
        character (len=*), intent(in) :: groupName
        character (len=*), intent(in) :: fieldName
        integer, optional, intent(in) :: timeLevel
        integer, dimension(:), optional, intent(in) :: haloLayers
        integer, optional, intent(out) :: iErr

        ! Local variables
        type (mpas_pool_type), pointer :: group
        type (mpas_pool_field_info_type) :: info
        integer, allocatable, dimension(:) :: fieldHaloInfo
        integer :: local_timeLevel
        type (field1DReal), pointer :: r1d
        type (field2DReal), pointer :: r2d
        type (field3DReal), pointer :: r3d


        if (present(iErr)) then
           iErr = 0
        end if

        call mpas_pool_get_subpool(domain % haloGroupPool, groupName, gr

        !
        ! Store an item in the pool to signal the field whose halo is to
        !
        call mpas_pool_add_config(group, fieldName, 1)

        call mpas_pool_get_field_info(domain % blocklist % allFields, fi

        !
        ! Store an item in the pool with basic info about this field
        !
        allocate(fieldHaloInfo(4))
        fieldHaloInfo(1) = info % fieldType
        fieldHaloInfo(2) = info % nDims
        fieldHaloInfo(3) = info % nTimeLevels
        fieldHaloInfo(4) = info % nHaloLayers
        call mpas_pool_add_dimension(group, fieldName//'.info', fieldHal
        deallocate(fieldHaloInfo)

        !
        ! Store an item in the pool with list of halo layers to exchange
        !
        if (present(haloLayers)) then
            call mpas_pool_add_dimension(group, fieldName//'.layers', ha
        else
            call mpas_pool_add_dimension(group, fieldName//'.layers', (/
        end if

        !
        ! Store an item in the pool indicating which time level to excha
        !
        if (present(timeLevel)) then
            local_timeLevel = timeLevel
        else
            local_timeLevel = 1
        end if
        call mpas_pool_add_dimension(group, fieldName//'.timelevel', loc

        !
        ! Store a reference to the field itself in the pool
        !
        if (info % fieldType == MPAS_POOL_REAL) then
            if (info % nDims == 1) then
                call mpas_pool_get_field(domain % blocklist % allFields,
                call mpas_pool_add_field(group, fieldName//'.field', r1d
            else if (info % nDims == 2) then
                call mpas_pool_get_field(domain % blocklist % allFields,
                call mpas_pool_add_field(group, fieldName//'.field', r2d
            else if (info % nDims == 3) then
                call mpas_pool_get_field(domain % blocklist % allFields,
                call mpas_pool_add_field(group, fieldName//'.field', r3d
            else
                call mpas_log_write('Unsupported dimensionality for real
            end if
        else
            call mpas_log_write('Unsupported field type for field '//tri
        end if

    end subroutine mpas_halo_exch_group_add_field


    !-------------------------------------------------------------------
    !  routine mpas_halo_exch_group_full_halo_exch
    !
    !> \brief Communicate halos for all fields in a group
    !> \author Michael Duda
    !> \date   15 August 2022
    !> \details
    !>  This routine exchanges the halos for all fields in the named hal
    !>  exchange group.
    !
    !-------------------------------------------------------------------
    subroutine mpas_halo_exch_group_full_halo_exch(domain, groupName, wi

#ifdef MPAS_USE_MPI_F08
        use mpi_f08, only : MPI_Datatype, MPI_Comm
        use mpi_f08, only : MPI_REAL, MPI_DOUBLE_PRECISION, MPI_REQUEST_
                            MPI_STATUS_IGNORE, MPI_STATUSES_IGNORE
        use mpi_f08, only : MPI_Irecv, MPI_Isend, MPI_Waitany, MPI_Waita
#else
        use mpi
#endif
        use mpas_derived_types, only : domain_type, mpas_halo_group, MPA
        use mpas_pool_routines, only : mpas_pool_get_array
        use mpas_log, only : mpas_log_write

        ! Parameters
#ifdef MPAS_USE_MPI_F08
#ifdef SINGLE_PRECISION
        type (MPI_Datatype), parameter :: MPI_REALKIND = MPI_REAL
#else
        type (MPI_Datatype), parameter :: MPI_REALKIND = MPI_DOUBLE_PREC
#endif
#else
#ifdef SINGLE_PRECISION
        integer, parameter :: MPI_REALKIND = MPI_REAL
#else
        integer, parameter :: MPI_REALKIND = MPI_DOUBLE_PRECISION
#endif
#endif

        ! Arguments
        type (domain_type), intent(inout) :: domain
        character (len=*), intent(in) :: groupName
        logical, optional, intent(in) :: withGPUAwareMPI
        integer, optional, intent(out) :: iErr

        ! Local variables
        integer :: i, bufstart, bufend
        integer :: dim1, dim2
        integer :: i1, i2, j, iNeighbor, iReq
        integer :: iHalo, iEndp
        integer :: nHalos, nSendEndpts, nRecvEndpts
        integer :: rank
#ifdef MPAS_USE_MPI_F08
        type (MPI_Comm) :: comm
#else
        integer :: comm
#endif
        integer :: mpi_ierr
        logical:: useGPUAwareMPI
        type (mpas_halo_group), pointer :: group
        integer, dimension(:), pointer :: compactHaloInfo
        integer, dimension(:), pointer :: compactSendLists
        integer, dimension(:), pointer :: compactRecvLists
        integer, dimension(:,:), CONTIGUOUS pointer :: nSendLists
        integer :: maxNSendList
        integer, dimension(:,:,:), CONTIGUOUS pointer :: sendListSrc, se
        integer, dimension(:), CONTIGUOUS pointer :: packOffsets
        integer, dimension(:,:), CONTIGUOUS pointer :: nRecvLists
        integer :: maxNRecvList
        integer, dimension(:,:,:), CONTIGUOUS pointer :: recvListSrc, re
        integer, dimension(:), CONTIGUOUS pointer :: unpackOffsets


        if (present(iErr)) then
           iErr = 0
        end if

        useGPUAwareMPI = .false.
        if (present(withGPUAwareMPI)) then
           useGPUAwareMPI = withGPUAwareMPI
        end if

        !
        ! Find this halo exhange group in the list of groups
        !
        group => domain % haloGroups
        do while (associated(group))
            if (trim(group % groupName) == trim(groupName)) then
                exit
            end if

            group => group % next
        end do

        if (.not. associated(group)) then
            call mpas_log_write('Halo exchange group '//trim(groupName)/
                                messageType=MPAS_LOG_CRIT)
        end if

        ! Logic to return early if there are no neighbors to send to
        if ( group% nGroupSendNeighbors <= 0 ) then
            return
        end if

        !
        ! Get the rank of this task and the MPI communicator to use from
        ! the group; all fields should be using the same communicator, s
        ! be problematic
        !
#ifdef MPAS_USE_MPI_F08
        comm % mpi_val = group % fields(1) % compactHaloInfo(7)
#else
        comm = group % fields(1) % compactHaloInfo(7)
#endif
        rank = group % fields(1) % compactHaloInfo(8)


        !
        ! Initiate non-blocking MPI receives for all neighbors
        !
        do i = 1, group % nGroupRecvNeighbors
            if (group % groupRecvCounts(i) > 0) then
                bufstart = group % groupRecvOffsets(i)
                bufend = group % groupRecvOffsets(i) + group % groupRecv
!TO DO: how do we determine appropriate type here?
                !$acc host_data use_device(group % recvBuf) if(useGPUAwa
                call MPI_Irecv(group % recvBuf(bufstart:bufend), group %
                               group % groupRecvNeighbors(i), group % gr
                               group % recvRequests(i), mpi_ierr)
                !$acc end host_data
            else
                group % recvRequests(i) = MPI_REQUEST_NULL
            end if
        end do

        !
        ! Pack the segmented send buffer with elements from all fields a
        !
        do i = 1, group % nFields

            compactHaloInfo => group % fields(i) % compactHaloInfo
            compactSendLists => group % fields(i) % compactSendLists

            !
            ! Packing code for real-valued fields
            !
            if (group % fields(i) % fieldType == MPAS_HALO_REAL) then
                dim1 = compactHaloInfo(2)
                dim2 = compactHaloInfo(3)

                nHalos = compactHaloInfo(9)
                nSendEndpts = compactHaloInfo(10)

                sendListSrc => group % fields(i) % sendListSrc
                sendListDst => group % fields(i) % sendListDst
                nSendLists => group % fields(i) % nSendLists
                packOffsets => group % fields(i) % packOffsets
                maxNSendList = group % fields(i) % maxNSendList

                select case (group % fields(i) % nDims)

                !
                ! Packing code for 1-d real-valued fields
                !
                case (1)
                    call mpas_pool_get_array(domain % blocklist % allFie
                                             group % fields(i) % r1arr, 

                    !
                    ! Pack send buffer for all neighbors for current fie
                    !
                    !$acc parallel default(present) attach(group % field
                    !$acc loop gang collapse(2)
                    do iEndp = 1, nSendEndpts
                        do iHalo = 1, nHalos
                            !$acc loop vector
                            do j = 1, maxNSendList
                                if (j <= nSendLists(iHalo,iEndp)) then
                                    group % sendBuf(packOffsets(iEndp) +
                                        group % fields(i) % r1arr(sendLi
                                end if
                            end do
                        end do
                    end do
                    !$acc end parallel

                !
                ! Packing code for 2-d real-valued fields
                !
                case (2)
                    call mpas_pool_get_array(domain % blocklist % allFie
                                             group % fields(i) % r2arr, 

                    !
                    ! Pack send buffer for all neighbors for current fie
                    !
                    ! Use data regions for specificity and so the refere
                    ! Present should also cause an attach action. OpenAC
                    ! !$acc data present(group) present(group % fields(i

                    !$acc parallel default(present) attach(group % field
                    !$acc loop gang collapse(3)
                    do iEndp = 1, nSendEndpts
                        do iHalo = 1, nHalos
                            do j = 1, maxNSendList
                                !$acc loop vector
                                do i1 = 1, dim1
                                    if (j <= nSendLists(iHalo,iEndp)) th
                                        group % sendBuf(packOffsets(iEnd
                                            group % fields(i) % r2arr(i1
                                    end if
                                end do
                            end do
                        end do
                    end do
                    !$acc end parallel

                !
                ! Packing code for 3-d real-valued fields
                !
                case (3)
                    call mpas_pool_get_array(domain % blocklist % allFie
                                             group % fields(i) % r3arr, 

                    !
                    ! Pack send buffer for all neighbors for current fie
                    !
                    !$acc parallel default(present) attach(group % field
                    !$acc loop gang collapse(4)
                    do iEndp = 1, nSendEndpts
                        do iHalo = 1, nHalos
                            do j = 1, maxNSendList
                                do i2 = 1, dim2
                                !$acc loop vector
                                do i1 = 1, dim1
                                    if (j <= nSendLists(iHalo,iEndp)) th
                                        group % sendBuf(packOffsets(iEnd
                                                        + dim1*(i2-1) + 
                                            group % fields(i) % r3arr(i1
                                    end if
                                end do
                                end do
                            end do
                        end do
                    end do
                    !$acc end parallel

                end select
            end if
        end do

        !
        ! Initiate non-blocking sends to all neighbors
        !
        do i = 1, group % nGroupSendNeighbors
            if (group % groupSendCounts(i) > 0) then
                bufstart = group % groupSendOffsets(i)
                bufend = group % groupSendOffsets(i) + group % groupSend
!TO DO: how do we determine appropriate type here?
                !$acc host_data use_device(group % sendBuf) if(useGPUAwa
                call MPI_Isend(group % sendBuf(bufstart:bufend), group %
                               group % groupSendNeighbors(i), rank, comm
                               group % sendRequests(i), mpi_ierr)
                !$acc end host_data
            else
                group % sendRequests(i) = MPI_REQUEST_NULL
            end if
        end do

        !
        ! Unpack messages as they are received
        !
        do iNeighbor = 1, group % nGroupRecvNeighbors

            call MPI_Waitany(group % nGroupRecvNeighbors, group % recvRe

            !
            ! Unpack the segmented recv buffer with elements for all fie
            !
            do i = 1, group % nFields

                ! Find field-local neighbor index corresponding to the n
                ! just received a message. If iEndp == 0, then field i d
                ! values from neighbor iReq
                iEndp = group % groupToFieldRecvIdx(iReq, i)

                if (iEndp == 0) cycle     ! No unpacking needed from thi


                compactHaloInfo => group % fields(i) % compactHaloInfo
                compactRecvLists => group % fields(i) % compactRecvLists

                nHalos = compactHaloInfo(9)
                nRecvEndpts = compactHaloInfo(11)

                recvListSrc => group % fields(i) % recvListSrc
                recvListDst => group % fields(i) % recvListDst
                nRecvLists => group % fields(i) % nRecvLists
                unpackOffsets => group % fields(i) % unpackOffsets
                maxNRecvList = group % fields(i) % maxNRecvList


                !
                ! Unpacking code for real-valued fields
                !
                if (group % fields(i) % fieldType == MPAS_HALO_REAL) the
                    dim1 = compactHaloInfo(2)
                    dim2 = compactHaloInfo(3)

                    select case (group % fields(i) % nDims)

                    !
                    ! Unpacking code for 1-d real-valued fields
                    !
                    case (1)
                        !
                        ! Unpack recv buffer from all neighbors for curr
                        !
                        !$acc parallel default(present) attach(group % f
                        !$acc loop gang
                        do iHalo = 1, nHalos
                            !$acc loop vector
                            do j = 1, maxNRecvList
                                if (j <= nRecvLists(iHalo,iEndp)) then
                                    group % fields(i) % r1arr(recvListDs
                                        group % recvBuf(unpackOffsets(iE
                                end if
                            end do
                        end do
                        !$acc end parallel

                    !
                    ! Unpacking code for 2-d real-valued fields
                    !
                    case (2)
                        !
                        ! Unpack recv buffer from all neighbors for curr
                        !
                        !$acc parallel default(present) attach(group % f
                        !$acc loop gang
                        do iHalo = 1, nHalos
                            !$acc loop worker
                            do j = 1, maxNRecvList
                                !$acc loop vector
                                do i1 = 1, dim1
                                    if (j <= nRecvLists(iHalo,iEndp)) th
                                        group % fields(i) % r2arr(i1, re
                                            group % recvBuf(unpackOffset
                                    end if
                                end do
                            end do
                        end do
                        !$acc end parallel

                    !
                    ! Unpacking code for 3-d real-valued fields
                    !
                    case (3)
                        !
                        ! Unpack recv buffer from all neighbors for curr
                        !
                        !$acc parallel default(present) attach(group % f
                        !$acc loop gang collapse(2)
                        do iHalo = 1, nHalos
                            do j = 1, maxNRecvList
                                !$acc loop vector collapse(2)
                                do i2 = 1, dim2
                                do i1 = 1, dim1
                                    if (j <= nRecvLists(iHalo,iEndp)) th
                                        group % fields(i) % r3arr(i1, i2
                                            group % recvBuf(unpackOffset
                                                            + dim1*(i2-1
                                    end if
                                end do
                                end do
                            end do
                        end do
                        !$acc end parallel

                    end select
                end if
            end do
        end do

        !
        ! Nullify array pointers - not necessary for correctness, but he
        ! to not leave pointers to what might later be incorrect targets
        !
        do i = 1, group % nFields
            if (group % fields(i) % nDims == 1) then
                nullify(group % fields(i) % r1arr)
            else if (group % fields(i) % nDims == 2) then
                nullify(group % fields(i) % r2arr)
            else if (group % fields(i) % nDims == 3) then
                nullify(group % fields(i) % r3arr)
            end if
        end do

        !
        ! Wait for all sends to complete before returning
        !
        call MPI_Waitall(group % nGroupSendNeighbors, group % sendReques

    end subroutine mpas_halo_exch_group_full_halo_exch


    !-------------------------------------------------------------------
    !  routine mpas_halo_compact_halo_info
    !
    !> \brief Compacts information needed for halo exchanges
    !> \author Michael Duda
    !> \date 7 December 2017
    !> \details
    !>  This routine extracts all information needed to perform a halo e
    !>  from dynamic data types and places it into a single, contiguous 
    !>  for use by the mpas_halo_exch_halo_acc routines.
    !>  The resulting compactHaloInfo array has the following elements:
    !>    1 - The dimensionality of the field
    !>    2 - Dimension 1 of the field (i.e., the left-most dimension)
    !>    3 - Dimension 2 of the field
    !>    4 - Dimension 3 of the field
    !>    5 - Dimension 4 of the field
    !>    6 - Dimension 5 of the field
    !>    7 - The MPI communicator
    !>    8 - The MPI rank of the current process
    !>    9 - The number of halo layers for the field
    !>   10 - The number of endpoints to send to
    !>   11 - The number of endpoints to recv from
    !>
    !>  The compactSendLists and compactRecvLists arrays have the follow
    !>   foreach (send endpoint) { endPointID foreach (halolayer) {nList
    !>   foreach (recv endpoint) { endPointID foreach (halolayer) {nList
    !
    !-------------------------------------------------------------------
    subroutine mpas_halo_compact_halo_info(domain, sendList, recvList, d
                                           compactHaloInfo, compactSendL

        use mpas_derived_types, only : domain_type, mpas_multihalo_excha
        use mpas_log, only : mpas_log_write

        implicit none

        ! Arguments
        type (domain_type), intent(in) :: domain
        type (mpas_multihalo_exchange_list), pointer :: sendList
        type (mpas_multihalo_exchange_list), pointer :: recvList
        integer, dimension(:), intent(in) :: dimsizes
        integer, dimension(:), intent(in) :: haloLayers
        integer, dimension(:), pointer :: compactHaloInfo
        integer, dimension(:), pointer :: compactSendLists
        integer, dimension(:), pointer :: compactRecvLists

        ! Local variables
        integer :: i, iendpt, j, ioffset
        integer :: idx
        integer :: nSendEndpoints
        integer :: maxSendEndpoints
        integer :: totSendListSize
        integer :: nRecvEndpoints
        integer :: maxRecvEndpoints
        integer :: totRecvListSize
        integer :: nHaloLayers
        logical :: found
        integer, allocatable, dimension(:) :: sendEndpoints
        integer, allocatable, dimension(:) :: recvEndpoints
        type (mpas_multihalo_exchange_list), pointer :: sendListCursor, 
        type (mpas_exchange_list), pointer :: exchListPtr
        integer :: activeHaloLayers
        logical, dimension(:), allocatable :: useHalo


        !
        ! Find number of halo layers
        !
        nHaloLayers = size(sendList % halos)
        if (nHaloLayers /= size(recvList % halos)) then
            call mpas_log_write('The number of halo layers in the recv l
                                messageType=MPAS_LOG_CRIT)
        end if

        !
        ! Create logical array indicating, for each halo layer, whether 
        ! used in a halo exchange
        !
        allocate(useHalo(nHaloLayers))

        if (haloLayers(1) == -1) then     ! Use all halo layers
            useHalo(:) = .true.
            activeHaloLayers = nHaloLayers
        else
            useHalo(:) = .false.
            activeHaloLayers = size(haloLayers)
            do i = 1, activeHaloLayers
                useHalo(haloLayers(i)) = .true.
            end do
        end if

        !
        ! Find the maximum number of "endpoints" that we will need to se
        ! as well as the total size of the send lists for all halo layer
        !
        maxSendEndpoints = 0
        totSendListSize = 0
        sendListCursor => sendList
        do while (associated(sendListCursor))
            do i=1,nHaloLayers
                if (useHalo(i)) then
                    nSendEndpoints = 0
                    exchListPtr => sendListCursor % halos(i) % exchList
                    do while (associated(exchListPtr))
                        nSendEndpoints = nSendEndpoints + 1
                        totSendListSize = totSendListSize + 2 * exchList
                        exchListPtr => exchListPtr % next
                    end do
                    maxSendEndpoints = max(nSendEndpoints, maxSendEndpoi
                end if
            end do
            sendListCursor => sendListCursor % next     ! Expected to it
        end do

        allocate(sendEndpoints(maxSendEndpoints * activeHaloLayers))

        !
        ! Gather a list of the unique endpoints that we will need to sen
        !
        nSendEndpoints = 0
        sendListCursor => sendList
        do while (associated(sendListCursor))
            do i=1,nHaloLayers
                if (useHalo(i)) then
                    exchListPtr => sendListCursor % halos(i) % exchList
                    do while (associated(exchListPtr))

                        ! If the current endpoint is not already in the 
                        do j=1,nSendEndpoints
                            if (exchListPtr % endPointID == sendEndpoint
                        end do
                        if (j > nSendEndpoints) then
                            nSendEndpoints = nSendEndpoints + 1
                            sendEndpoints(nSendEndpoints) = exchListPtr 
                        end if

                        exchListPtr => exchListPtr % next
                    end do
                end if
            end do
            sendListCursor => sendListCursor % next     ! Expected to it
        end do

        !
        ! Find the maximum number of "endpoints" that we will need to re
        ! as well as the total size of the recv lists for all halo layer
        !
        maxRecvEndpoints = 0
        totRecvListSize = 0
        recvListCursor => recvList
        do while (associated(recvListCursor))
            do i=1,nHaloLayers
                if (useHalo(i)) then
                    nRecvEndpoints = 0
                    exchListPtr => recvListCursor % halos(i) % exchList
                    do while (associated(exchListPtr))
                        nRecvEndpoints = nRecvEndpoints + 1
                        totRecvListSize = totRecvListSize + 2 * exchList
                        exchListPtr => exchListPtr % next
                    end do
                    maxRecvEndpoints = max(nRecvEndpoints, maxRecvEndpoi
                end if
            end do
            recvListCursor => recvListCursor % next     ! Expected to it
        end do

        allocate(recvEndpoints(maxRecvEndpoints * activeHaloLayers))

        !
        ! Gather a list of the unique endpoints that we will need to rec
        !
        nRecvEndpoints = 0
        recvListCursor => recvList
        do while (associated(recvListCursor))
            do i=1,nHaloLayers
                if (useHalo(i)) then
                    exchListPtr => recvListCursor % halos(i) % exchList
                    do while (associated(exchListPtr))

                        ! If the current endpoint is not already in the 
                        do j=1,nRecvEndpoints
                            if (exchListPtr % endPointID == recvEndpoint
                        end do
                        if (j > nRecvEndpoints) then
                            nRecvEndpoints = nRecvEndpoints + 1
                            recvEndpoints(nRecvEndpoints) = exchListPtr 
                        end if

                        exchListPtr => exchListPtr % next
                    end do
                end if
            end do
            recvListCursor => recvListCursor % next     ! Expected to it
        end do


        !
        ! Compute the number of elements we will need in compactHaloInfo
        !
        allocate(compactHaloInfo(11))
        allocate(compactSendLists(nSendEndpoints + activeHaloLayers * nS
        allocate(compactRecvLists(nRecvEndpoints + activeHaloLayers * nR

        compactHaloInfo(:) = 0
        compactSendLists(:) = 0
        compactRecvLists(:) = 0

        !
        ! 1-6: Add field dimensionality and dimensions
        !
        compactHaloInfo(1) = size(dimSizes)    ! Dimensionality of the f
        idx = 2
        do i=1,compactHaloInfo(1)
            compactHaloInfo(idx) = dimSizes(i)
            idx = idx + 1
        end do

        !
        ! 7-8: Add MPI info
        !
        idx = 7
#ifdef MPAS_USE_MPI_F08
        compactHaloInfo(idx) = domain % dminfo % comm % mpi_val
#else
        compactHaloInfo(idx) = domain % dminfo % comm
#endif
        idx = idx + 1
        compactHaloInfo(idx) = domain % dminfo % my_proc_id
        idx = idx + 1

        !
        ! 9: Add number of halo layers
        !
        compactHaloInfo(idx) = activeHaloLayers
        idx = idx + 1

        !
        ! 10: Add number of send endpoints
        !
        compactHaloInfo(idx) = nSendEndpoints
        idx = idx + 1

        !
        ! 11: Add number of receive endpoints
        !
        compactHaloInfo(idx) = nRecvEndpoints
        idx = idx + 1

        !
        ! foreach (endpoint) { endPointID foreach (halolayer) {nList src
        !
        idx = 1
        do iendpt=1,nSendEndpoints
            compactSendLists(idx) = sendEndpoints(iendpt)
            idx = idx + 1
            ioffset = 0
            do i=1,nHaloLayers
                if (useHalo(i)) then
                    sendListCursor => sendList
                    do while (associated(sendListCursor))
                        found = .false.
                        exchListPtr => sendListCursor % halos(i) % exchL
                        do while (associated(exchListPtr))
                            if (exchListPtr % endPointID == sendEndpoint
                                found = .true.
                                compactSendLists(idx) = exchListPtr % nL
                                idx = idx + 1
                                compactSendLists(idx:idx+exchListPtr % n
                                idx = idx + exchListPtr % nList
                                compactSendLists(idx:idx+exchListPtr % n
                                                                        
                                idx = idx + exchListPtr % nList
                                ioffset = ioffset + exchListPtr % nList
                                exit
                            end if
                            exchListPtr => exchListPtr % next
                        end do
                        if (.not. found) then
                            compactSendLists(idx) = 0
                            idx = idx + 1
                        end if
                        sendListCursor => sendListCursor % next     ! Ex
                    end do
                end if
            end do
        end do

        deallocate(sendEndpoints)

        !
        ! foreach (endpoint) { endPointID foreach (halolayer) {nList src
        !
        idx = 1
        do iendpt=1,nRecvEndpoints
            compactRecvLists(idx) = recvEndpoints(iendpt)
            idx = idx + 1
            ioffset = 0
            do i=1,nHaloLayers
                if (useHalo(i)) then
                    recvListCursor => recvList
                    do while (associated(recvListCursor))
                        found = .false.
                        exchListPtr => recvListCursor % halos(i) % exchL
                        do while (associated(exchListPtr))
                            if (exchListPtr % endPointID == recvEndpoint
                                found = .true.
                                compactRecvLists(idx) = exchListPtr % nL
                                idx = idx + 1
                                compactRecvLists(idx:idx+exchListPtr % n
                                                                        
                                idx = idx + exchListPtr % nList
                                compactRecvLists(idx:idx+exchListPtr % n
                                idx = idx + exchListPtr % nList
                                ioffset = ioffset + exchListPtr % nList
                                exit
                            end if
                            exchListPtr => exchListPtr % next
                        end do
                        if (.not. found) then
                            compactRecvLists(idx) = 0
                            idx = idx + 1
                        end if
                        recvListCursor => recvListCursor % next     ! Ex
                    end do
                end if
            end do
        end do

        deallocate(recvEndpoints)

        deallocate(useHalo)

    end subroutine mpas_halo_compact_halo_info


    !-------------------------------------------------------------------
    !  routine mpas_halo_aggregate_group_info
    !
    !> \brief Aggregate exchange info from all fields in a halo exchange
    !> \author Michael Duda
    !> \date   23 November 2021
    !> \details
    !>  Given an mpas_halo_group, this routine aggregates information fr
    !>  all mpas_halo_field members of the group.
    !>  The end result of this routine is a set of arrays that can be us
    !>  the mpas_halo_exch_group_full_halo_exch routine to pack/unpack b
    !>  and launch MPI sends and receives:
    !>
    !>    nGroupSendNeighbors
    !>    groupSendBufSize
    !>    groupPackOffsets
    !>    groupSendNeighbors
    !>    groupSendOffsets
    !>    groupSendCounts
    !>
    !>    nGroupRecvNeighbors
    !>    groupRecvBufSize
    !>    groupUnpackOffsets
    !>    groupRecvNeighbors
    !>    groupToFieldRecvEndpt
    !>    groupRecvOffsets
    !>    groupRecvCounts
    !
    !-------------------------------------------------------------------
    subroutine mpas_halo_aggregate_group_info(group, ierr)

        use mpas_derived_types, only : mpas_halo_group

        ! Arguments
        type (mpas_halo_group), intent(inout) :: group
        integer, intent(out), optional :: ierr

        ! Local variables
        integer :: i, j, idx, ihalo, iendp, nlist
        integer :: ndims, ninnerelems
        integer :: maxGroupSendNeighbors, maxGroupRecvNeighbors
        integer, allocatable, dimension(:) :: sendNeighbors, recvNeighbo
        integer, allocatable, dimension(:,:) :: sendCounts, recvCounts


        if (present(ierr)) then
            ierr = 0
        end if

        !
        ! Compute an upper bound on the number of send and recv neighbor
        !
        maxGroupSendNeighbors = 0
        maxGroupRecvNeighbors = 0
        do i = 1, group % nFields
            maxGroupSendNeighbors = maxGroupSendNeighbors + group % fiel
            maxGroupRecvNeighbors = maxGroupRecvNeighbors + group % fiel
        end do


        !
        ! Create a list of unique send and recv neighbors for this group
        !
        allocate(sendNeighbors(maxGroupSendNeighbors))
        allocate(recvNeighbors(maxGroupRecvNeighbors))

        sendNeighbors(:) = -1
        recvNeighbors(:) = -1

        group % nGroupSendNeighbors = 0
        group % nGroupRecvNeighbors = 0

        do i = 1, group % nFields
            idx = 1
            do iendp = 1, group % fields(i) % compactHaloInfo(10)

                ! Try to locate this endPointID in the list
                do j = 1, group % nGroupSendNeighbors
                    if (sendNeighbors(j) == group % fields(i) % compactS
                        exit
                    end if
                end do

                ! If endPointID was not found, add it to the list
                if (j > group % nGroupSendNeighbors) then
                    group % nGroupSendNeighbors = group % nGroupSendNeig
                    sendNeighbors(group % nGroupSendNeighbors) = group %
                end if

                ! Skip over remaining info for this endpoint
                idx = idx + 1                ! skip over endPointID
                do ihalo = 1, group % fields(i) % compactHaloInfo(9)
                    nlist = group % fields(i) % compactSendLists(idx)
                    idx = idx + 1            ! skip over nList
                    idx = idx + 2 * nlist    ! skip over srcList and des
                end do
            end do

            idx = 1
            do iendp = 1, group % fields(i) % compactHaloInfo(11)

                ! Try to locate this endPointID in the list
                do j = 1, group % nGroupRecvNeighbors
                    if (recvNeighbors(j) == group % fields(i) % compactR
                        exit
                    end if
                end do

                ! If endPointID was not found, add it to the list
                if (j > group % nGroupRecvNeighbors) then
                    group % nGroupRecvNeighbors = group % nGroupRecvNeig
                    recvNeighbors(group % nGroupRecvNeighbors) = group %
                end if

                ! Skip over remaining info for this endpoint
                idx = idx + 1                ! skip over endPointID
                do ihalo = 1, group % fields(i) % compactHaloInfo(9)
                    nlist = group % fields(i) % compactRecvLists(idx)
                    idx = idx + 1            ! skip over nList
                    idx = idx + 2 * nlist    ! skip over srcList and des
                end do
            end do

        end do

        allocate(group % groupSendNeighbors(group % nGroupSendNeighbors)
        group % groupSendNeighbors(:) = sendNeighbors(1:group % nGroupSe

        allocate(group % groupRecvNeighbors(group % nGroupRecvNeighbors)
        group % groupRecvNeighbors(:) = recvNeighbors(1:group % nGroupRe

        allocate(group % groupToFieldRecvIdx(group % nGroupRecvNeighbors
        group % groupToFieldRecvIdx(:,:) = 0

        deallocate(sendNeighbors)
        deallocate(recvNeighbors)


        !
        ! Compute total size of send and receive buffers for this group
        !
        group % groupSendBufSize = 0
        group % groupRecvBufSize = 0

        do i = 1, group % nFields

            ndims = group % fields(i) % compactHaloInfo(1)
            ninnerelems = 1
            do j = 1, ndims - 1    ! Do not include right-most dimension
                ninnerelems = ninnerelems * group % fields(i) % compactH
            end do

            idx = 1
            do iendp = 1, group % fields(i) % compactHaloInfo(10)

                idx = idx + 1                ! skip over endPointID
                do ihalo = 1, group % fields(i) % compactHaloInfo(9)
                    nlist = group % fields(i) % compactSendLists(idx)
                    group % groupSendBufSize = group % groupSendBufSize 

                    idx = idx + 1            ! skip over nList
                    idx = idx + 2 * nlist    ! skip over srcList and des
                end do
            end do

            idx = 1
            do iendp = 1, group % fields(i) % compactHaloInfo(11)

                idx = idx + 1                ! skip over endPointID
                do ihalo = 1, group % fields(i) % compactHaloInfo(9)
                    nlist = group % fields(i) % compactRecvLists(idx)
                    group % groupRecvBufSize = group % groupRecvBufSize 

                    idx = idx + 1            ! skip over nList
                    idx = idx + 2 * nlist    ! skip over srcList and des
                end do
            end do

        end do


        !
        ! Compute sizes and offsets in group send and recv buffers for a
        !
        allocate(group % groupPackOffsets(group % nGroupSendNeighbors, g
        allocate(group % groupSendOffsets(group % nGroupSendNeighbors))
        allocate(group % groupSendCounts(group % nGroupSendNeighbors))
        group % groupPackOffsets(:,:) = -1
        group % groupSendOffsets(:) = -1
        group % groupSendCounts(:) = -1

        allocate(group % groupUnpackOffsets(group % nGroupRecvNeighbors,
        allocate(group % groupRecvOffsets(group % nGroupRecvNeighbors))
        allocate(group % groupRecvCounts(group % nGroupRecvNeighbors))
        group % groupUnpackOffsets(:,:) = -1
        group % groupRecvOffsets(:) = -1
        group % groupRecvCounts(:) = -1

        allocate(sendCounts(group % nGroupSendNeighbors, group % nFields
        allocate(recvCounts(group % nGroupRecvNeighbors, group % nFields
        sendCounts(:,:) = 0
        recvCounts(:,:) = 0

        do i = 1, group % nFields

            ndims = group % fields(i) % compactHaloInfo(1)
            ninnerelems = 1
            do j = 1, ndims - 1    ! Do not include right-most dimension
                ninnerelems = ninnerelems * group % fields(i) % compactH
            end do

            idx = 1
            do iendp = 1, group % fields(i) % compactHaloInfo(10)

                ! Find neighbor in groupSendNeighbors
                do j = 1, group % nGroupSendNeighbors
                    if (group % fields(i) % compactSendLists(idx) == gro
                        exit
                    end if
                end do

                idx = idx + 1                ! skip over endPointID
                sendCounts(j, i) = 0
                do ihalo = 1, group % fields(i) % compactHaloInfo(9)
                    nlist = group % fields(i) % compactSendLists(idx)
                    sendCounts(j, i) = sendCounts(j, i) + nlist * ninner

                    idx = idx + 1            ! skip over nList
                    idx = idx + 2 * nlist    ! skip over srcList and des
                end do
            end do

            idx = 1
            do iendp = 1, group % fields(i) % compactHaloInfo(11)

                ! Find neighbor in groupRecvNeighbors
                do j = 1, group % nGroupRecvNeighbors
                    if (group % fields(i) % compactRecvLists(idx) == gro
                        group % groupToFieldRecvIdx(j, i) = iendp
                        exit
                    end if
                end do

                idx = idx + 1                ! skip over endPointID
                recvCounts(j, i) = 0
                do ihalo = 1, group % fields(i) % compactHaloInfo(9)
                    nlist = group % fields(i) % compactRecvLists(idx)
                    recvCounts(j, i) = recvCounts(j, i) + nlist * ninner

                    idx = idx + 1            ! skip over nList
                    idx = idx + 2 * nlist    ! skip over srcList and des
                end do
            end do

        end do

        do j = 1, group % nGroupSendNeighbors
            group % groupPackOffsets(j, 1) = 0
            do i = 2, group % nFields
                group % groupPackOffsets(j, i) = group % groupPackOffset
            end do
        end do

        do j = 1, group % nGroupRecvNeighbors
            group % groupUnpackOffsets(j, 1) = 0
            do i = 2, group % nFields
                group % groupUnpackOffsets(j, i) = group % groupUnpackOf
            end do
        end do

        do j = 1, group % nGroupSendNeighbors
            group % groupSendCounts(j) = 0
            do i = 1, group % nFields
                group % groupSendCounts(j) = group % groupSendCounts(j) 
            end do

            if (j == 1) then
                group % groupSendOffsets(j) = 1
            else
                group % groupSendOffsets(j) = group % groupSendOffsets(j

                do i = 1, group % nFields
                    group % groupPackOffsets(j, i) = group % groupPackOf
                end do
            end if
        end do

        do j = 1, group % nGroupRecvNeighbors
            group % groupRecvCounts(j) = 0
            do i = 1, group % nFields
                group % groupRecvCounts(j) = group % groupRecvCounts(j) 
            end do

            if (j == 1) then
                group % groupRecvOffsets(j) = 1
            else
                group % groupRecvOffsets(j) = group % groupRecvOffsets(j

                do i = 1, group % nFields
                    group % groupUnpackOffsets(j, i) = group % groupUnpa
                end do
            end if
        end do

        deallocate(sendCounts)
        deallocate(recvCounts)

    end subroutine mpas_halo_aggregate_group_info


    !-------------------------------------------------------------------
    !  routine refactor_lists
    !
    !> \brief Convert compact{Send,Recv}Lists into multi-dimensional arr
    !> \author Michael Duda
    !> \date   25 May 2022
    !> \details
    !>  For each field in the halo exchange group identified by groupNam
    !>  convert the compact{Send,Recv}Lists 1-d arrays into multi-dimens
    !>  arrays that allow for more optimal pack and unpack loops in the
    !>  mpas_halo_exch_group_full_halo_exch routine.
    !>
    !>  The following members in the mpas_halo_field type are allocated 
    !>  set by this routine:
    !>
    !>    nSendLists
    !>    maxNSendList
    !>    sendListSrc
    !>    sendListDst
    !>    packOffsets
    !>
    !>    nRecvLists
    !>    maxNRecvList
    !>    recvListSrc
    !>    recvListDst
    !>    unpackOffsets
    !
    !-------------------------------------------------------------------
    subroutine refactor_lists(domain, groupName, iErr)

        use mpas_derived_types, only : domain_type, mpas_halo_group, MPA
        use mpas_pool_routines, only : mpas_pool_get_array
        use mpas_log, only : mpas_log_write

        ! Arguments
        type (domain_type), intent(inout) :: domain
        character (len=*), intent(in) :: groupName
        integer, optional, intent(out) :: iErr

        ! Local variables
        integer :: i
        integer :: iNeighbor, j
        integer :: iHalo, iEndp
        integer :: nHalos, nSendEndpts, nRecvEndpts
        integer :: idx, idx_local
        type (mpas_halo_group), pointer :: group
        integer, dimension(:), pointer :: compactHaloInfo
        integer, dimension(:), pointer :: compactSendLists
        integer, dimension(:), pointer :: compactRecvLists
        integer :: maxNSendList
        integer, dimension(:,:), CONTIGUOUS pointer :: nSendLists
        integer, dimension(:,:,:), CONTIGUOUS pointer :: sendListSrc, se
        integer, dimension(:), CONTIGUOUS pointer :: packOffsets
        integer :: maxNRecvList
        integer, dimension(:,:), CONTIGUOUS pointer :: nRecvLists
        integer, dimension(:,:,:), CONTIGUOUS pointer :: recvListSrc, re
        integer, dimension(:), CONTIGUOUS pointer :: unpackOffsets


        if (present(iErr)) then
           iErr = 0
        end if

        !
        ! Find this halo exhange group in the list of groups
        !
        group => domain % haloGroups
        do while (associated(group))
            if (trim(group % groupName) == trim(groupName)) then
                exit
            end if

            group => group % next
        end do

        if (.not. associated(group)) then
            call mpas_log_write('Halo exchange group '//trim(groupName)/
                                messageType=MPAS_LOG_CRIT)
        end if


        !
        ! Pack the segmented send buffer with elements from all fields a
        !
        do i = 1, group % nFields

            compactHaloInfo => group % fields(i) % compactHaloInfo
            compactSendLists => group % fields(i) % compactSendLists

            !
            ! Packing code for real-valued fields
            !
            if (group % fields(i) % fieldType == MPAS_HALO_REAL) then
                nHalos = compactHaloInfo(9)
                nSendEndpts = compactHaloInfo(10)
                idx = 1

                allocate(group % fields(i) % nSendLists(3,nSendEndpts)) 
                allocate(group % fields(i) % packOffsets(nSendEndpts))

                nSendLists => group % fields(i) % nSendLists
                packOffsets => group % fields(i) % packOffsets

                nSendLists(:,:) = 0
                packOffsets(:) = 0

                idx_local = idx

                do iEndp = 1, nSendEndpts
                    ! Find this endpoint in the list of neighbors
                    do iNeighbor = 1, group % nGroupSendNeighbors
                        if (group % groupSendNeighbors(iNeighbor) == com
                    end do
                    idx = idx + 1

                    packOffsets(iEndp) = group % groupPackOffsets(iNeigh

                    do iHalo = 1, nHalos
                        nSendLists(iHalo,iEndp) = compactSendLists(idx)
                        idx = idx + 1
                        idx = idx + 2*nSendLists(iHalo,iEndp)
                    end do
                end do

                maxNSendList = maxval(nSendLists)
                group % fields(i) % maxNSendList = maxNSendList

                allocate(group % fields(i) % sendListSrc(maxNSendList,nH
                allocate(group % fields(i) % sendListDst(maxNSendList,nH

                sendListSrc => group % fields(i) % sendListSrc
                sendListDst => group % fields(i) % sendListDst

                sendListSrc(:,:,:) = 0
                sendListDst(:,:,:) = 0

                idx = idx_local

                do iEndp = 1, nSendEndpts
                    idx = idx + 1

                    do iHalo = 1, nHalos
                        idx = idx + 1
                        do j = 1, nSendLists(iHalo,iEndp)
                            sendListSrc(j,iHalo,iEndp) = compactSendList
                            sendListDst(j,iHalo,iEndp) = compactSendList
                        end do
                        idx = idx + 2*nSendLists(iHalo,iEndp)
                    end do
                end do

            end if
        end do


        !
        ! Unpack the segmented recv buffer with elements for all fields 
        !
        do i = 1, group % nFields

            compactHaloInfo => group % fields(i) % compactHaloInfo
            compactRecvLists => group % fields(i) % compactRecvLists

            idx = 1

            !
            ! Unpacking code for real-valued fields
            !
            if (group % fields(i) % fieldType == MPAS_HALO_REAL) then
                nHalos = compactHaloInfo(9)
                nRecvEndpts = compactHaloInfo(11)
                idx = 1

                allocate(group % fields(i) % nRecvLists(3,nRecvEndpts)) 
                allocate(group % fields(i) % unpackOffsets(nRecvEndpts))

                nRecvLists => group % fields(i) % nRecvLists
                unpackOffsets => group % fields(i) % unpackOffsets

                nRecvLists(:,:) = 0
                unpackOffsets(:) = 0

                idx_local = idx

                do iEndp = 1, nRecvEndpts
                    ! Find this endpoint in the list of neighbors
                    do iNeighbor = 1, group % nGroupRecvNeighbors
                        if (group % groupRecvNeighbors(iNeighbor) == com
                    end do
                    idx = idx + 1

                    unpackOffsets(iEndp) = group % groupUnpackOffsets(iN

                    do iHalo = 1, nHalos
                        nRecvLists(iHalo,iEndp) = compactRecvLists(idx)
                        idx = idx + 1
                        idx = idx + 2*nRecvLists(iHalo,iEndp)
                    end do
                end do

                maxNRecvList = maxval(nRecvLists)
                group % fields(i) % maxNRecvList = maxNRecvList

                allocate(group % fields(i) % recvListSrc(maxNRecvList,nH
                allocate(group % fields(i) % recvListDst(maxNRecvList,nH

                recvListSrc => group % fields(i) % recvListSrc
                recvListDst => group % fields(i) % recvListDst

                recvListSrc(:,:,:) = 0
                recvListDst(:,:,:) = 0

                idx = idx_local

                do iEndp = 1, nRecvEndpts
                    idx = idx + 1

                    do iHalo = 1, nHalos
                        idx = idx + 1
                        do j = 1, nRecvLists(iHalo,iEndp)
                            recvListSrc(j,iHalo,iEndp) = compactRecvList
                            recvListDst(j,iHalo,iEndp) = compactRecvList
                        end do
                        idx = idx + 2*nRecvLists(iHalo,iEndp)
                    end do
                end do

            end if
        end do

    end subroutine refactor_lists

end module mpas_halo
