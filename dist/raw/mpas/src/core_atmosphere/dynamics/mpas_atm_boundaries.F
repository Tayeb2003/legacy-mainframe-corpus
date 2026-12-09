! Copyright (c) 2016,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
module mpas_atm_boundaries

#ifdef MPAS_OPENACC
    use mpas_timer, only: mpas_timer_start, mpas_timer_stop
#define MPAS_ACC_TIMER_START(X) call mpas_timer_start(X)
#define MPAS_ACC_TIMER_STOP(X) call mpas_timer_stop(X)
#else
#define MPAS_ACC_TIMER_START(X)
#define MPAS_ACC_TIMER_STOP(X)
#endif

    use mpas_derived_types, only : mpas_pool_type, mpas_clock_type, bloc
                                   MPAS_STREAM_LATEST_BEFORE, MPAS_STREA
                                   MPAS_streamManager_type
    use mpas_pool_routines, only : mpas_pool_get_array, mpas_pool_get_di
    use mpas_kind_types, only : RKIND, StrKIND
    use mpas_timekeeping, only : mpas_get_clock_time, mpas_get_timeInter
#ifdef __NVCOMPILER
    !
    ! Some versions of the nvfortran compiler complain about the illegal
    ! of an operator on a derived type if the following specific
    ! implementation of the (-) operator is not explicitly imported
    !
    use mpas_timekeeping, only : sub_t_t
#endif

    ! Important note: At present, the code in mpas_atm_setup_bdy_masks f
    ! deriving the nearestRelaxationCell field assumes that nSpecZone ==
    integer, parameter :: nSpecZone = 2
    integer, parameter :: nRelaxZone = 5
    integer, parameter :: nBdyZone = nSpecZone + nRelaxZone

    public :: mpas_atm_update_bdy_tend, &
              mpas_atm_get_bdy_tend, &
              mpas_atm_get_bdy_state, &
              mpas_atm_setup_bdy_masks, &
              mpas_atm_bdy_checks

    public :: nBdyZone, nSpecZone, nRelaxZone

    interface mpas_atm_get_bdy_state
        module procedure mpas_atm_get_bdy_state_2d
        module procedure mpas_atm_get_bdy_state_3d
    end interface mpas_atm_get_bdy_state

    private

    type (MPAS_Time_Type) :: LBC_intv_end


    contains


    !*******************************************************************
    !
    !  routine mpas_atm_update_bdy_tend
    !
    !> \brief   Reads new boundary data and updates the LBC tendencies
    !> \author  Michael Duda
    !> \date    27 September 2016
    !> \details 
    !>  This routine reads from the 'lbc_in' stream all variables in the
    !>  pool. When called with firstCall=.true., the latest time before 
    !>  present is read into time level 2 of the lbc pool; otherwise, th
    !>  contents of time level 2 are shifted to time level 1, the earlie
    !>  time strictly later than the present is read into time level 2, 
    !>  the tendencies for all fields in the lbc pool are computed and s
    !>  in time level 1.
    !
    !-------------------------------------------------------------------
    subroutine mpas_atm_update_bdy_tend(clock, streamManager, block, fir

        use mpas_constants, only : rvord
        use mpas_stream_manager, only : mpas_stream_mgr_read
        use mpas_log, only : mpas_log_write
        use mpas_derived_types, only : MPAS_STREAM_MGR_NOERR, MPAS_LOG_E
        use mpas_timekeeping, only : mpas_get_time

        implicit none

        type (mpas_clock_type), intent(in) :: clock
        type (MPAS_streamManager_type), intent(inout) :: streamManager
        type (block_type), intent(inout) :: block
        logical, intent(in) :: firstCall
        integer, intent(out) :: ierr

        character(len=StrKIND) :: lbc_intv_start_string
        character(len=StrKIND) :: lbc_intv_end_string

        type (mpas_pool_type), pointer :: mesh
        type (mpas_pool_type), pointer :: state
        type (mpas_pool_type), pointer :: lbc
        real (kind=RKIND) :: dt

        integer, pointer :: nCells_ptr
        integer, pointer :: nEdges_ptr
        integer, pointer :: nVertLevels_ptr
        integer, pointer :: index_qv_ptr
        integer, pointer :: nScalars_ptr
        integer :: nCells, nEdges, nVertLevels, index_qv, nScalars

        real (kind=RKIND), dimension(:,:), pointer :: u
        real (kind=RKIND), dimension(:,:), pointer :: ru
        real (kind=RKIND), dimension(:,:), pointer :: rho_edge
        real (kind=RKIND), dimension(:,:), pointer :: w
        real (kind=RKIND), dimension(:,:), pointer :: theta
        real (kind=RKIND), dimension(:,:), pointer :: rtheta_m
        real (kind=RKIND), dimension(:,:), pointer :: rho_zz
        real (kind=RKIND), dimension(:,:), pointer :: rho
        real (kind=RKIND), dimension(:,:,:), pointer :: scalars
        real (kind=RKIND), dimension(:,:), pointer :: lbc_tend_u
        real (kind=RKIND), dimension(:,:), pointer :: lbc_tend_ru
        real (kind=RKIND), dimension(:,:), pointer :: lbc_tend_rho_edge
        real (kind=RKIND), dimension(:,:), pointer :: lbc_tend_w
        real (kind=RKIND), dimension(:,:), pointer :: lbc_tend_theta
        real (kind=RKIND), dimension(:,:), pointer :: lbc_tend_rtheta_m
        real (kind=RKIND), dimension(:,:), pointer :: lbc_tend_rho_zz
        real (kind=RKIND), dimension(:,:), pointer :: lbc_tend_rho
        real (kind=RKIND), dimension(:,:,:), pointer :: lbc_tend_scalars

        integer, dimension(:,:), pointer :: cellsOnEdge
        real (kind=RKIND), dimension(:,:), pointer :: zz

        integer :: dd_intv, s_intv, sn_intv, sd_intv
        type (MPAS_Time_Type) :: currTime
        type (MPAS_TimeInterval_Type) :: lbc_interval
        character(len=StrKIND) :: read_time
        integer :: iEdge, iCell, k, j
        integer :: cell1, cell2


        ierr = 0

        call mpas_pool_get_subpool(block % structs, 'mesh', mesh)
        call mpas_pool_get_subpool(block % structs, 'state', state)
        call mpas_pool_get_subpool(block % structs, 'lbc', lbc)

        if (firstCall) then
            call MPAS_stream_mgr_read(streamManager, streamID='lbc_in', 
                                      actualWhen=read_time, ierr=ierr)
            if (ierr /= MPAS_STREAM_MGR_NOERR) then
               call mpas_log_write('Could not read from ''lbc_in'' strea
                                   'to update lateral boundary tendencie
               ierr = 1
            end if
        else
            call mpas_pool_shift_time_levels(lbc)
            call MPAS_stream_mgr_read(streamManager, streamID='lbc_in', 
                                      actualWhen=read_time, ierr=ierr)
            if (ierr /= MPAS_STREAM_MGR_NOERR) then
               call mpas_log_write('Could not read from ''lbc_in'' strea
                                   'to update lateral boundary tendencie
               ierr = 1
            end if
        end if
        if (ierr /= 0) then
           return
        end if

        call mpas_set_time(currTime, dateTimeString=trim(read_time))

        !
        ! Compute any derived fields from those that were read from the 
        !
        call mpas_pool_get_array(lbc, 'lbc_u', u, 2)
        call mpas_pool_get_array(lbc, 'lbc_ru', ru, 2)
        call mpas_pool_get_array(lbc, 'lbc_rho_edge', rho_edge, 2)
        call mpas_pool_get_array(lbc, 'lbc_w', w, 2)
        call mpas_pool_get_array(lbc, 'lbc_theta', theta, 2)
        call mpas_pool_get_array(lbc, 'lbc_rtheta_m', rtheta_m, 2)
        call mpas_pool_get_array(lbc, 'lbc_rho_zz', rho_zz, 2)
        call mpas_pool_get_array(lbc, 'lbc_rho', rho, 2)
        call mpas_pool_get_array(lbc, 'lbc_scalars', scalars, 2)

        call mpas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
        call mpas_pool_get_dimension(mesh, 'nCells', nCells_ptr)
        call mpas_pool_get_dimension(mesh, 'nEdges', nEdges_ptr)
        call mpas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels_pt
        call mpas_pool_get_dimension(state, 'num_scalars', nScalars_ptr)
        call mpas_pool_get_dimension(lbc, 'index_qv', index_qv_ptr)
        call mpas_pool_get_array(mesh, 'zz', zz)

        MPAS_ACC_TIMER_START('mpas_atm_update_bdy_tend [ACC_data_xfer]')
        if (.not. firstCall) then
            call mpas_pool_get_array(lbc, 'lbc_u', lbc_tend_u, 1)
            call mpas_pool_get_array(lbc, 'lbc_ru', lbc_tend_ru, 1)
            call mpas_pool_get_array(lbc, 'lbc_rho_edge', lbc_tend_rho_e
            call mpas_pool_get_array(lbc, 'lbc_w', lbc_tend_w, 1)
            call mpas_pool_get_array(lbc, 'lbc_theta', lbc_tend_theta, 1
            call mpas_pool_get_array(lbc, 'lbc_rtheta_m', lbc_tend_rthet
            call mpas_pool_get_array(lbc, 'lbc_rho_zz', lbc_tend_rho_zz,
            call mpas_pool_get_array(lbc, 'lbc_rho', lbc_tend_rho, 1)
            call mpas_pool_get_array(lbc, 'lbc_scalars', lbc_tend_scalar

            !$acc enter data copyin(lbc_tend_u, lbc_tend_ru, lbc_tend_rh
            !$acc                   lbc_tend_theta, lbc_tend_rtheta_m, l
            !$acc                   lbc_tend_rho, lbc_tend_scalars)
        end if
        !$acc enter data copyin(u, w, theta, rho, scalars)
        !$acc enter data create(ru, rho_edge, rtheta_m, rho_zz)
        MPAS_ACC_TIMER_STOP('mpas_atm_update_bdy_tend [ACC_data_xfer]')

        ! Dereference the pointers to avoid non-array pointer for OpenAC
        nCells = nCells_ptr
        nEdges = nEdges_ptr
        nVertLevels = nVertLevels_ptr
        nScalars = nScalars_ptr
        index_qv = index_qv_ptr

        ! Compute lbc_rho_zz
        !$acc parallel default(present)
        !$acc loop vector
        do k=1,nVertLevels
            zz(k,nCells+1) = 1.0_RKIND          ! Avoid potential divisi
        end do
        !$acc end parallel

        !$acc parallel default(present)
        !$acc loop gang vector collapse(2)
        do iCell=1,nCells+1
            do k=1,nVertLevels
                rho_zz(k,iCell) = rho(k,iCell) / zz(k,iCell)
            end do
        end do
        !$acc end parallel

        ! Average lbc_rho_zz to edges
        !$acc parallel default(present)
        !$acc loop gang worker
        do iEdge=1,nEdges
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
            if (cell1 > 0 .and. cell2 > 0) then
                !$acc loop vector
                do k = 1, nVertLevels
                    rho_edge(k,iEdge) = 0.5_RKIND * (rho_zz(k,cell1) + r
                end do
            end if
        end do
        !$acc end parallel

        !$acc parallel default(present)
        !$acc loop gang vector collapse(2)
        do iEdge=1,nEdges+1
            do k=1,nVertLevels
                ru(k,iEdge) = u(k,iEdge) * rho_edge(k,iEdge)
            end do
        end do

        !$acc loop gang vector collapse(2)
        do iCell=1,nCells+1
            do k=1,nVertLevels
                rtheta_m(k,iCell) = theta(k,iCell) * rho_zz(k,iCell) * (
            end do
        end do
        !$acc end parallel

        if (.not. firstCall) then
            lbc_interval = currTime - LBC_intv_end
            call mpas_get_timeInterval(interval=lbc_interval, DD=dd_intv
            dt = 86400.0_RKIND * real(dd_intv, kind=RKIND) + real(s_intv
                 + (real(sn_intv, kind=RKIND) / real(sd_intv, kind=RKIND


            dt = 1.0_RKIND / dt

            !$acc parallel default(present)
            !$acc loop gang vector collapse(2)
            do iEdge=1,nEdges+1
                do k=1,nVertLevels
                    lbc_tend_u(k,iEdge) = (u(k,iEdge) - lbc_tend_u(k,iEd
                    lbc_tend_ru(k,iEdge) = (ru(k,iEdge) - lbc_tend_ru(k,
                    lbc_tend_rho_edge(k,iEdge) = (rho_edge(k,iEdge) - lb
                 end do
             end do

            !$acc loop gang vector collapse(2)
            do iCell=1,nCells+1
                do k=1,nVertLevels+1
                    lbc_tend_w(k,iCell) = (w(k,iCell) - lbc_tend_w(k,iCe
                end do
            end do

            !$acc loop gang vector collapse(2)
            do iCell=1,nCells+1
                do k=1,nVertLevels
                    lbc_tend_theta(k,iCell) = (theta(k,iCell) - lbc_tend
                    lbc_tend_rtheta_m(k,iCell) = (rtheta_m(k,iCell) - lb
                    lbc_tend_rho_zz(k,iCell) = (rho_zz(k,iCell) - lbc_te
                    lbc_tend_rho(k,iCell) = (rho(k,iCell) - lbc_tend_rho
                end do
            end do
 
            !$acc loop gang
            do iCell=1,nCells+1
                !$acc loop vector collapse(2)
                do k=1,nVertLevels
                    do j = 1,nScalars
                        lbc_tend_scalars(j,k,iCell) = (scalars(j,k,iCell
                    end do
                end do
            end do
            !$acc end parallel

            !
            ! Logging the lbc start and end times appears to be backward
            ! until the end of this function, LBC_intv_end == the last i
            ! time and currTime == the next interval time.
            !
            call mpas_get_time(LBC_intv_end, dateTimeString=lbc_intv_sta
            call mpas_get_time(currTime, dateTimeString=lbc_intv_end_str
            call mpas_log_write('---------------------------------------
            call mpas_log_write('Updated lateral boundary conditions. LB
            call mpas_log_write('from '//trim(lbc_intv_start_string)//' 
            call mpas_log_write('---------------------------------------

        end if

        MPAS_ACC_TIMER_START('mpas_atm_update_bdy_tend [ACC_data_xfer]')
        if (.not. firstCall) then
            !$acc exit data copyout(lbc_tend_u, lbc_tend_ru, lbc_tend_rh
            !$acc                   lbc_tend_theta, lbc_tend_rtheta_m, l
            !$acc                   lbc_tend_rho, lbc_tend_scalars)
        end if

        !$acc exit data copyout(ru, rho_edge, rtheta_m, rho_zz)
        !$acc exit data delete(u, w, theta, rho, scalars)
        MPAS_ACC_TIMER_STOP('mpas_atm_update_bdy_tend [ACC_data_xfer]')

        LBC_intv_end = currTime

    end subroutine mpas_atm_update_bdy_tend


    !*******************************************************************
    !
    !  routine mpas_atm_get_bdy_tend
    !
    !> \brief   Provide LBC tendencies a specified delta-t in the future
    !> \author  Michael Duda
    !> \date    28 September 2016
    !> \details 
    !>  This subroutine returns an array with the tendency for the reque
    !>  progostic variable delta_t in the future from the current time k
    !>  by the simulation clock (which is typically the time at the star
    !>  the current timestep).
    !>
    !>  The vertDim and horizDim should match the nominal block dimensio
    !>  the field to be returned by the call; for example, a call to ret
    !>  the tendency for the 'u' field would set vertDim=nVertLevels and
    !>  horizDim=nEdges. This routine internally adds 1 to the horizonta
    !>  dimension to account for the "garbage" element.
    !>
    !>  The field is identified by the 'field' argument, and this argume
    !>  prefixed with 'lbc_' before attempting to retrieve the field fro
    !>  the 'lbc' pool. For scalars, the field argument should give the 
    !>  of the constituent, e.g., 'qv'.
    !>
    !>  Example calls to this subroutine:
    !>  
    !>   call mpas_atm_get_bdy_tend(clock, domain % blocklist, nVertLeve
    !>   call mpas_atm_get_bdy_tend(clock, domain % blocklist, nVertLeve
    !>   call mpas_atm_get_bdy_tend(clock, domain % blocklist, nVertLeve
    !>   call mpas_atm_get_bdy_tend(clock, domain % blocklist, nVertLeve
    !>   call mpas_atm_get_bdy_tend(clock, domain % blocklist, nVertLeve
    !
    !-------------------------------------------------------------------
    subroutine mpas_atm_get_bdy_tend(clock, block, vertDim, horizDim, fi

        implicit none

        type (mpas_clock_type), intent(in) :: clock
        type (block_type), intent(inout) :: block
        integer, intent(in) :: vertDim, horizDim
        character(len=*), intent(in) :: field
        real (kind=RKIND), intent(in) :: delta_t
        real (kind=RKIND), dimension(vertDim,horizDim+1), intent(out) ::

        type (mpas_pool_type), pointer :: lbc
        integer, pointer :: idx_ptr
        real (kind=RKIND), dimension(:,:), pointer :: tend
        real (kind=RKIND), dimension(:,:,:), pointer :: tend_scalars
        integer :: idx, i, j


        call mpas_pool_get_subpool(block % structs, 'lbc', lbc)

        nullify(tend)
        call mpas_pool_get_array(lbc, 'lbc_'//trim(field), tend, 1)

        if (associated(tend)) then
        else
            call mpas_pool_get_array(lbc, 'lbc_scalars', tend_scalars, 1

            ! Ensure the integer pointed to by idx_ptr is copied to the 
            call mpas_pool_get_dimension(lbc, 'index_'//trim(field), idx
            idx = idx_ptr
        end if

        !$acc parallel default(present)
        if (associated(tend)) then
            !$acc loop gang vector collapse(2)
            do j=1,horizDim+1
                do i=1,vertDim
                    return_tend(i,j) = tend(i,j)
                end do
            end do
        else
            !$acc loop gang vector collapse(2)
            do j=1,horizDim+1
                do i=1,vertDim
                    return_tend(i,j) = tend_scalars(idx,i,j)
                end do
            end do
        end if
        !$acc end parallel


    end subroutine mpas_atm_get_bdy_tend


    !*******************************************************************
    !
    !  routine mpas_atm_get_bdy_state_2d
    !
    !> \brief   Provides LBC state at a specified delta-t in the future
    !> \author  Michael Duda
    !> \date    28 September 2016
    !> \details 
    !>  This subroutine returns an array providing the state for the req
    !>  progostic variable delta_t in the future from the current time k
    !>  by the simulation clock (which is typically the time at the star
    !>  the current timestep).
    !>
    !>  The vertDim and horizDim should match the nominal block dimensio
    !>  the field to be returned by the call; for example, a call to ret
    !>  the state of the 'u' field would set vertDim=nVertLevels and 
    !>  horizDim=nEdges. This routine internally adds 1 to the horizonta
    !>  dimension to account for the "garbage" element.
    !>
    !>  The field is identified by the 'field' argument, and this argume
    !>  prefixed with 'lbc_' before attempting to retrieve the field fro
    !>  the 'lbc' pool. For scalars, the field argument should give the 
    !>  of the constituent, e.g., 'qv'.
    !>
    !>  Example calls to this subroutine:
    !> 
    !>   call mpas_atm_get_bdy_state(clock, domain % blocklist, nVertLev
    !>   call mpas_atm_get_bdy_state(clock, domain % blocklist, nVertLev
    !>   call mpas_atm_get_bdy_state(clock, domain % blocklist, nVertLev
    !>   call mpas_atm_get_bdy_state(clock, domain % blocklist, nVertLev
    !>   call mpas_atm_get_bdy_state(clock, domain % blocklist, nVertLev
    !
    !-------------------------------------------------------------------
    subroutine mpas_atm_get_bdy_state_2d(clock, block, vertDim, horizDim

        use mpas_pool_routines, only : mpas_pool_get_error_level, mpas_p
        use mpas_derived_types, only : MPAS_POOL_SILENT

        implicit none

        type (mpas_clock_type), intent(in) :: clock
        type (block_type), intent(inout) :: block
        integer, intent(in) :: vertDim, horizDim
        character(len=*), intent(in) :: field
        real (kind=RKIND), intent(in) :: delta_t
        real (kind=RKIND), dimension(vertDim,horizDim+1), intent(out) ::

        type (mpas_pool_type), pointer :: lbc
        integer, pointer :: idx_ptr
        real (kind=RKIND), dimension(:,:), pointer :: tend
        real (kind=RKIND), dimension(:,:), pointer :: state
        real (kind=RKIND), dimension(:,:,:), pointer :: tend_scalars
        real (kind=RKIND), dimension(:,:,:), pointer :: state_scalars
        type (MPAS_Time_Type) :: currTime
        type (MPAS_TimeInterval_Type) :: lbc_interval
        integer :: dd_intv, s_intv, sn_intv, sd_intv
        real (kind=RKIND) :: dt
        integer :: err_level
        integer :: ierr
        integer :: i,j,idx


        currTime = mpas_get_clock_time(clock, MPAS_NOW, ierr)

        lbc_interval = LBC_intv_end - currTime

        call mpas_get_timeInterval(interval=lbc_interval, DD=dd_intv, S=
        dt = 86400.0_RKIND * real(dd_intv, kind=RKIND) + real(s_intv, ki
             + (real(sn_intv, kind=RKIND) / real(sd_intv, kind=RKIND))

        dt = dt - delta_t

        call mpas_pool_get_subpool(block % structs, 'lbc', lbc)

        !
        ! The first two calls to mpas_pool_get_array, below, may cause h
        ! messages, which we can silence by setting the pool error level
        !
        err_level = mpas_pool_get_error_level()
        call mpas_pool_set_error_level(MPAS_POOL_SILENT)

        nullify(tend)
        nullify(state)

        call mpas_pool_get_array(lbc, 'lbc_'//trim(field), tend, 1)
        call mpas_pool_get_array(lbc, 'lbc_'//trim(field), state, 2)

        ! Reset the pool error level to its previous value
        call mpas_pool_set_error_level(err_level)

        !
        ! If we have both a tendency and state for this boundary field f
        ! pools, then the requested field was not a scalar constituent; 
        ! query the field as a scalar constituent
        !
        if (associated(tend) .and. associated(state)) then

            !$acc parallel default(present)
            !$acc loop gang vector collapse(2)
            do i=1, horizDim+1
                do j=1, vertDim
                    return_state(j,i) = state(j,i) - dt * tend(j,i)
                end do
            end do
            !$acc end parallel

        else
            call mpas_pool_get_array(lbc, 'lbc_scalars', tend_scalars, 1
            call mpas_pool_get_array(lbc, 'lbc_scalars', state_scalars, 
            call mpas_pool_get_dimension(lbc, 'index_'//trim(field), idx

            idx=idx_ptr ! Avoid non-array pointer for OpenACC

            !$acc parallel default(present)
            !$acc loop gang vector collapse(2)
            do i=1, horizDim+1
                do j=1, vertDim
                    return_state(j,i) = state_scalars(idx,j,i) - dt * te
                end do
            end do
            !$acc end parallel

        end if

    end subroutine mpas_atm_get_bdy_state_2d


    !*******************************************************************
    !
    !  routine mpas_atm_get_bdy_state_3d
    !
    !> \brief   Provides LBC state at a specified delta-t in the future
    !> \author  Michael Duda
    !> \date    4 September 2024
    !> \details
    !>  This subroutine returns an array providing the state for the req
    !>  progostic variable delta_t in the future from the current time k
    !>  by the simulation clock (which is typically the time at the star
    !>  the current timestep).
    !>
    !>  The innerDim, vertDim, and horizDim should match the nominal blo
    !>  dimensions of the field to be returned by the call; for example,
    !>  call to retrieve the state of the 'scalars' field would set
    !>  innerDim=num_scalars, vertDim=nVertLevels, and horizDim=nCells. 
    !>  routine internally adds 1 to the horizontal dimension to account
    !>  the "garbage" element.
    !>
    !>  The field is identified by the 'field' argument, and this argume
    !>  prefixed with 'lbc_' before attempting to retrieve the field fro
    !>  the 'lbc' pool.
    !>
    !>  Example call to this subroutine:
    !>
    !>   call mpas_atm_get_bdy_state(clock, domain % blocklist, &
    !>                               num_scalars, nVertLevels, nCells, '
    !>                               0.0_RKIND, scalars)
    !
    !-------------------------------------------------------------------
    subroutine mpas_atm_get_bdy_state_3d(clock, block, innerDim, vertDim

        use mpas_pool_routines, only : mpas_pool_get_error_level, mpas_p
        use mpas_derived_types, only : MPAS_POOL_SILENT

        implicit none

        type (mpas_clock_type), intent(in) :: clock
        type (block_type), intent(inout) :: block
        integer, intent(in) :: innerDim, vertDim, horizDim
        character(len=*), intent(in) :: field
        real (kind=RKIND), intent(in) :: delta_t
        real (kind=RKIND), dimension(innerDim,vertDim,horizDim+1), inten

        type (mpas_pool_type), pointer :: lbc
        real (kind=RKIND), dimension(:,:,:), pointer :: tend
        real (kind=RKIND), dimension(:,:,:), pointer :: state
        type (MPAS_Time_Type) :: currTime
        type (MPAS_TimeInterval_Type) :: lbc_interval
        integer :: dd_intv, s_intv, sn_intv, sd_intv
        real (kind=RKIND) :: dt
        integer :: err_level
        integer :: ierr
        integer :: i,j,k


        currTime = mpas_get_clock_time(clock, MPAS_NOW, ierr)

        lbc_interval = LBC_intv_end - currTime

        call mpas_get_timeInterval(interval=lbc_interval, DD=dd_intv, S=
        dt = 86400.0_RKIND * real(dd_intv, kind=RKIND) + real(s_intv, ki
             + (real(sn_intv, kind=RKIND) / real(sd_intv, kind=RKIND))

        dt = dt - delta_t

        call mpas_pool_get_subpool(block % structs, 'lbc', lbc)

        nullify(tend)
        nullify(state)

        call mpas_pool_get_array(lbc, 'lbc_'//trim(field), tend, 1)
        call mpas_pool_get_array(lbc, 'lbc_'//trim(field), state, 2)

        !$acc parallel default(present)
        !$acc loop gang vector collapse(3)
        do i=1, horizDim+1
            do j=1, vertDim
                do k=1, innerDim
                    return_state(k,j,i) = state(k,j,i) - dt * tend(k,j,i
                end do
            end do
        end do
        !$acc end parallel

    end subroutine mpas_atm_get_bdy_state_3d


    !*******************************************************************
    !
    !  routine mpas_atm_setup_bdy_masks
    !
    !> \brief   Prepares various fields for boundaries of limited-area
    !> \author  Michael Duda
    !> \date    28 September 2016
    !> \details 
    !>  This routine prepares (1) the mask field needed to distinguish c
    !>  the specified zone from those in the relaxation zone, and (2) a 
    !>  of indices identifying the closest relaxation cell to each cell 
    !>  the specified zone..
    !
    !-------------------------------------------------------------------
    subroutine mpas_atm_setup_bdy_masks(mesh, configs)

        implicit none

        type (mpas_pool_type), intent(inout) :: mesh
        type (mpas_pool_type), intent(in) :: configs

        integer :: iCell, i, j, ii, jj
        real (kind=RKIND) :: d, dmin

        integer, pointer :: nCells
        integer, dimension(:), pointer :: bdyMaskCell, bdyMaskEdge, bdyM
        integer, dimension(:), pointer :: nearestRelaxationCell
        integer, dimension(:), pointer :: nEdgesOnCell
        integer, dimension(:,:), pointer :: cellsOnCell
        real (kind=RKIND), dimension(:), pointer :: specZoneMaskCell, sp
        real (kind=RKIND), dimension(:), pointer :: xCell, yCell, zCell

        call mpas_pool_get_dimension(mesh, 'nCells', nCells)

        call mpas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
        call mpas_pool_get_array(mesh, 'bdyMaskEdge', bdyMaskEdge)
        call mpas_pool_get_array(mesh, 'bdyMaskVertex', bdyMaskVertex)
        call mpas_pool_get_array(mesh, 'specZoneMaskCell', specZoneMaskC
        call mpas_pool_get_array(mesh, 'specZoneMaskEdge', specZoneMaskE
        call mpas_pool_get_array(mesh, 'specZoneMaskVertex', specZoneMas
        call mpas_pool_get_array(mesh, 'nearestRelaxationCell', nearestR
        call mpas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
        call mpas_pool_get_array(mesh, 'cellsOnCell', cellsOnCell)
        call mpas_pool_get_array(mesh, 'xCell', xCell)
        call mpas_pool_get_array(mesh, 'yCell', yCell)
        call mpas_pool_get_array(mesh, 'zCell', zCell)

        !
        ! Setup mask identifying cells/edges/vertices in the specified z
        ! NB: The specZoneMask{Cell,Edge,Vertex} fields receive a defaul
        !     so no need to initialize them here
        !
        where (bdyMaskCell(:) > nRelaxZone) specZoneMaskCell(:) = 1.0_RK
        where (bdyMaskEdge(:) > nRelaxZone) specZoneMaskEdge(:) = 1.0_RK
        where (bdyMaskVertex(:) > nRelaxZone) specZoneMaskVertex(:) = 1.


        nearestRelaxationCell(:) = nCells+1

        !
        ! For nearest relaxation cell to inner specified zone, just sear
        ! all cellsOnCell with bdyMaskCell == nRelaxZone
        !
        do iCell=1,nCells
            if (bdyMaskCell(iCell) == (nRelaxZone+1)) then
                dmin = 1.0e36
                do j=1,nEdgesOnCell(iCell)
                    i = cellsOnCell(j,iCell)
                    if (bdyMaskCell(i) == nRelaxZone) then
                        d = (xCell(i) - xCell(iCell))**2 + (yCell(i) - y
                        if (d < dmin) then
                            dmin = d
                            nearestRelaxationCell(iCell) = i
                        end if
                    end if
                end do
            end if
        end do

        !
        ! For nearest relaxation cell to outer specified zone, search
        ! all cellsOnCell of cellsOnCell
        !
        do iCell=1,nCells
            if (bdyMaskCell(iCell) == (nRelaxZone+2)) then
                dmin = 1.0e36
                do j=1,nEdgesOnCell(iCell)
                    i = cellsOnCell(j,iCell)
                    if (bdyMaskCell(i) == (nRelaxZone+1)) then

                        do jj=1,nEdgesOnCell(i)
                            ii = cellsOnCell(jj,i)
                            if (bdyMaskCell(ii) == nRelaxZone) then

                                d = (xCell(ii) - xCell(iCell))**2 + (yCe
                                if (d < dmin) then
                                    dmin = d
                                    nearestRelaxationCell(iCell) = ii
                                end if

                            end if
                        end do

                    end if
                end do
            end if
        end do

    end subroutine mpas_atm_setup_bdy_masks


    !*******************************************************************
    !
    !  routine mpas_atm_bdy_checks
    !
    !> \brief   Checks compatibility of limited-area settings
    !> \author  Michael Duda
    !> \date    12 May 2019
    !> \details 
    !>  This routine checks that settings related to limited-area simula
    !>  are compatible. Specifically, the following are checked by this 
    !>
    !>  1) If config_apply_lbcs = true, the bdyMaskCell field must have 
    !>  2) If config_apply_lbcs = false, the bdyMaskCell field must not 
    !>  3) If config_apply_lbcs = true, the lbc_in stream must have a va
    !>
    !>  If any of the above are not true, this routine prints an error m
    !>  returns a non-zero value in ierr; otherwise, a value of 0 is ret
    !
    !-------------------------------------------------------------------
    subroutine mpas_atm_bdy_checks(dminfo, blockList, streamManager, ier

        use mpas_log, only : mpas_log_write
        use mpas_kind_types, only : StrKIND
        use mpas_derived_types, only : dm_info, block_type, mpas_pool_ty
                                       MPAS_STREAM_MGR_NOERR, MPAS_STREA
        use mpas_stream_manager, only : mpas_stream_mgr_get_property
        use mpas_pool_routines, only : mpas_pool_get_config, mpas_pool_g
        use mpas_dmpar, only : mpas_dmpar_max_int

        implicit none

        type (dm_info), pointer :: dminfo
        type (block_type), pointer :: blockList
        type (MPAS_streamManager_type), pointer :: streamManager
        integer, intent(out) :: ierr

        character(len=StrKIND) :: input_interval
        logical, pointer :: config_apply_lbcs => null()
        integer, pointer :: nCellsSolve => null()
        type (mpas_pool_type), pointer :: meshPool => null()
        type (block_type), pointer :: block => null()
        integer, dimension(:), pointer :: bdyMaskCell => null()
        integer :: maxvar2d_local, maxvar2d_global


        call mpas_pool_get_config(blocklist % configs, 'config_apply_lbc

        call mpas_log_write('')
        call mpas_log_write('Checking consistency of limited-area settin
        call mpas_log_write(' - config_apply_lbcs = $l', logicArgs=(/con

        !
        ! Check whether any elements of bdyMaskCell have non-zero values
        !
        maxvar2d_local = -huge(maxvar2d_local)
        block => blockList
        do while (associated(block))
            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool
            call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCells
            call mpas_pool_get_array(meshPool, 'bdyMaskCell', bdyMaskCel

            maxvar2d_local = max(maxvar2d_local, maxval(bdyMaskCell(1:nC

            block => block % next
        end do

        call mpas_dmpar_max_int(dminfo, maxvar2d_local, maxvar2d_global)
        call mpas_log_write(' - Maximum value in bdyMaskCell = $i', intA

        !
        ! If there are boundary cells, config_apply_lbcs must be set to 
        !
        if (.not. config_apply_lbcs .and. maxvar2d_global > 0) then
            call mpas_log_write('Boundary cells found in the bdyMaskCell
                                messageType=MPAS_LOG_ERR)
            call mpas_log_write('Please ensure that config_apply_lbcs = 
                                messageType=MPAS_LOG_ERR)
            ierr = 1
            return
        end if

        !
        ! If there are no boundary cells, config_apply_lbcs must be set 
        !
        if (config_apply_lbcs .and. maxvar2d_global == 0) then
            call mpas_log_write('config_apply_lbcs = true, but no bounda
                                messageType=MPAS_LOG_ERR)
            call mpas_log_write('Please ensure that config_apply_lbcs = 
                                messageType=MPAS_LOG_ERR)
            ierr = 1
            return
        end if

        !
        ! If config_apply_lbcs = true, check that the 'lbc_in' stream ha
        !
        if (config_apply_lbcs) then
            call mpas_stream_mgr_get_property(streamManager, 'lbc_in', M
                                              input_interval, MPAS_STREA
            if (ierr /= MPAS_STREAM_MGR_NOERR) then
                call mpas_log_write('Unable to retrieve input interval f
                ierr = 1
                return
            end if

            call mpas_log_write(' - Input interval for ''lbc_in'' stream
            if (trim(input_interval) == 'none') then
                call mpas_log_write('Input interval for the ''lbc_in'' s
                                    'when config_apply_lbcs = true.', me
                ierr = 1
                return
            end if
        end if

        call mpas_log_write(' ----- done checking limited-area settings 
        call mpas_log_write('')
        ierr = 0

    end subroutine mpas_atm_bdy_checks

end module mpas_atm_boundaries
