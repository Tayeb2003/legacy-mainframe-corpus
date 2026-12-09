! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_vel_self_attraction_loading
!
!> \brief MPAS ocean module
!> \author Kristin Barton and Steven Brus
!> \date   August 2020
!> \details
!>  This module contains routines for the tidal potential forcing.
!>  Design document located in :
!>    MPAS-Model/docs/ocean/design_docs
!
!-----------------------------------------------------------------------

module ocn_vel_self_attraction_loading

    use mpas_kind_types
    use mpas_constants
    use mpas_derived_types
    use mpas_pool_routines
    use mpas_timekeeping
    use mpas_timer
    use mpas_threading, only : mpas_threading_get_thread_num
    use mpas_dmpar
    use ocn_constants
    use ocn_diagnostics
    use ocn_diagnostics_variables
    use ocn_config
    use ocn_mesh
    use netcdf
    use mpas_global_sum_mod
#ifdef _MPI
    use mpi
#endif
    use iso_c_binding
    use iso_fortran_env, only: real64

    implicit none
    private
    save

#ifdef USE_SHTNS
    include 'shtns.f03'
#endif

    !-------------------------------------------------------------------
    !
    ! Public parameters
    !
    !-------------------------------------------------------------------

    !-------------------------------------------------------------------
    !
    ! Public member functions
    !
    !-------------------------------------------------------------------

    public :: ocn_compute_self_attraction_loading, &
              ocn_vel_self_attraction_loading_init

    !-------------------------------------------------------------------
    !
    ! Private module variables
    !
    !-------------------------------------------------------------------

    logical :: selfAttractionLoadingOn

    ! Interpolation weights variables
    integer, dimension(:), allocatable :: toRowValues, toColValues
    integer, dimension(:), allocatable :: fromRowValues, fromColValues
    real(kind=RKIND), dimension(:), allocatable :: toSValues, fromSValue
    integer:: nMpas, nGrid

    ! SHTns routine variables
    integer, parameter :: dp=real64
#ifdef USE_SHTNS
    type(c_ptr) :: shtns_c
    type(shtns_info), pointer :: shtns
#endif
    complex(dp), allocatable :: Slm(:)
    complex(dp), allocatable :: Slm_local(:)

    ! MPI variables
    integer :: nCellsGlobal
    integer, dimension(:), allocatable :: nCellsDisplacement, indexToCel
    integer, dimension(:), allocatable :: nCellsPerProc

    integer :: nOrder
    real(kind=RKIND),    dimension(:,:), allocatable :: aRecurrenceCoeff
    real(kind=RKIND),    dimension(:),   allocatable :: pmnm2, pmnm1, pm
    real(kind=RKIND),    dimension(:),   allocatable :: sinLatCell, cosL
    real(kind=RKIND),    dimension(:),   allocatable :: LoveScaling
    real(kind=RKIND), dimension(:,:), allocatable :: complexFactorRe, co
    real(kind=RKIND), dimension(:,:), allocatable :: complexExpRe, compl
    real(kind=RKIND), dimension(:),   allocatable :: Snm, SnmRe, SnmIm
    real(kind=RKIND), dimension(:),   allocatable :: Snm_local, SnmRe_lo
    real(kind=RKIND), dimension(:,:), allocatable :: Snm_local_reproSum,
    real(kind=RKIND), dimension(:),   allocatable :: btrPressure
    real(kind=RKIND), dimension(:), pointer :: coastalSmoothingFactor
    integer, dimension(:,:), allocatable :: blockIdxForward
    integer, dimension(:,:), allocatable :: blockIdxInverse
    integer :: nBlocks
    integer :: lmax

!***********************************************************************

contains


!***********************************************************************
!
!  routine ocn_compute_self_attraction_loading
!
!> \brief   Computes self-attraction and loading
!> \author  Kristin Barton and Steven Brus
!> \date    August 2020
!> \details
!>  This routine computes the sea surface height perturbation due to
!>     self-attraction and loading.
!
!-----------------------------------------------------------------------

    subroutine ocn_compute_self_attraction_loading(domain, forcingPool, 
        dminfo, ssh, surfacePressure, err)!{{{

        !---------------------------------------------------------------
        !
        ! input variables
        !
        !---------------------------------------------------------------
        type (dm_info), intent(in) :: dminfo
        real (kind=RKIND), dimension(:), intent(in) :: ssh
        real (kind=RKIND), dimension(:), intent(in) :: surfacePressure

        !---------------------------------------------------------------
        !
        ! input/output variables
        !
        !---------------------------------------------------------------
        type (domain_type), intent(inout) :: domain !< Input/Output: dom
        type (mpas_pool_type), intent(inout) :: forcingPool

        !---------------------------------------------------------------
        !
        ! output variables
        !
        !---------------------------------------------------------------

        integer, intent(out) :: err !< Output: Error flag

        !---------------------------------------------------------------
        !
        ! local variables
        !
        !---------------------------------------------------------------

        integer :: iCell
        real (kind=RKIND) :: rho0gInv
        
        call mpas_timer_start('SAL Calculation')

        err = 0
        if (.not. selfAttractionLoadingOn) then
            call mpas_timer_stop('SAL Calculation')
            return
        endif

        rho0gInv = 1.0_RKIND / rho_sw / gravity

        do iCell = 1,nCellsAll
          ! compute SAL wrt. the full barotropic bottom pressure
          btrPressure(iCell) = coastalSmoothingFactor(iCell) * ( &
              ssh(iCell) + rho0gInv * surfacePressure(iCell) )
        enddo

        if (.not. config_use_parallel_self_attraction_loading) then

          call self_attraction_loading_serial(domain, dminfo, err)

        else

          call self_attraction_loading_parallel(domain, dminfo)

        endif

        ! pgf_sal currently computed on host but must be transferred
        ! to device for later tendency calculations
        !$acc update device(pgf_sal)

        call mpas_timer_stop('SAL Calculation')

    end subroutine ocn_compute_self_attraction_loading!}}}

!***********************************************************************
!
!  routine self_attraction_loading_serial
!
!> \brief   Computes self-attraction and loading
!> \author  Kristin Barton 
!> \date    August 2020
!> \details
!>  This routine computes the sea surface height perturbation due to
!>     self-attraction and loading.
!
!-----------------------------------------------------------------------

    subroutine self_attraction_loading_serial(domain, dminfo, err)!{{{

        !---------------------------------------------------------------
        !
        ! input variables
        !
        !---------------------------------------------------------------
        type (dm_info), intent(in) :: dminfo

        !---------------------------------------------------------------
        !
        ! input/output variables
        !
        !---------------------------------------------------------------
        type (domain_type), intent(inout) :: domain !< Input/Output: dom

        !---------------------------------------------------------------
        !
        ! output variables
        !
        !---------------------------------------------------------------

        integer, intent(out) :: err !< Output: Error flag

        !---------------------------------------------------------------
        !
        ! local variables
        !
        !---------------------------------------------------------------

        ! SAL variables
        real (kind=RKIND), dimension(:), pointer :: pgf_gg

        ! MPI Variables
        integer :: iCell, ilm, curProc
        integer :: err_tmp
        real (kind=RKIND), dimension(:), allocatable :: globalArray, gat
        
        err = 0 

        call mpas_timer_start('Serial SAL: Gather')
        ! Allocate globalArray and gatheredArray only on process 0
        call MPI_COMM_RANK( dminfo % comm, curProc, err_tmp)
        err = ior(err, err_tmp)
        if (curProc.eq.0) then
            allocate(globalArray(nCellsGlobal), gatheredArray(nCellsGlob
        endif

        ! Gather only the nCellsOwned from pgf (does not include Halos)
        call MPI_GATHERV(btrPressure, nCellsOwned, MPI_DOUBLE, gatheredA
                        nCellsDisplacement, MPI_DOUBLE, 0, dminfo % comm
        err = ior(err, err_tmp)
        call mpas_timer_stop('Serial SAL: Gather')

        ! Perform SAL calculation only on process 0
        if (curProc.eq.0) then
            call mpas_timer_start('Serial SAL: Forward')
            allocate(pgf_gg(nGrid))
            pgf_gg(:) = 0.0_dp
            Slm(:)=(0.0_dp, 0.0_dp)

            ! Rearrange into CellID order
            do iCell = 1,nCellsGlobal
               globalArray(indexToCellIDGathered(iCell)) = gatheredArray
            enddo

            ! Interpolate pgf onto Gaussian Grid
            call interpolate( toColValues, toRowValues, toSValues, globa
            ! Perform spherical harmonic transform
#ifdef USE_SHTNS
            call Spat_to_SH(shtns_c, pgf_gg, Slm)
            call mpas_timer_stop('Serial SAL: Forward')
            call mpas_timer_start('Serial SAL: Inverse')
            ! Multiply each harmonic coefficient by the scaling factor
            do ilm = 1,shtns%nlm
                Slm(ilm) = Slm(ilm) * LoveScaling(ilm)
            enddo
            ! Perform inverse spherical harmonic transform
            call SH_to_spat(shtns_c, Slm, pgf_gg)
#endif
            ! Interpolate back to MPAS mesh
            call interpolate( fromColValues, fromRowValues, fromSValues,

            ! Rearrange back to index order
            do iCell = 1,nCellsGlobal
                gatheredArray(iCell) = globalArray(indexToCellIDGathered
            enddo
            call mpas_timer_stop('Serial SAL: Inverse')
        else
            call mpas_timer_start('Serial SAL: Forward')
            call mpas_timer_stop('Serial SAL: Forward')
            call mpas_timer_start('Serial SAL: Inverse')
            call mpas_timer_stop('Serial SAL: Inverse')
        endif

        ! Scatter back to pgf_sal
        call mpas_timer_start('Serial SAL: Scatter')
        call MPI_SCATTERV(gatheredArray, nCellsPerProc, nCellsDisplaceme
                    pgf_sal, nCellsAll, MPI_DOUBLE, 0, dminfo % comm, er
        err = ior(err, err_tmp)

        if (curProc.eq.0) then
          deallocate(globalArray, gatheredArray, pgf_gg)
        endif

        ! Perform Halo exchange update
        call mpas_dmpar_field_halo_exch(domain,'pgf_sal')
        call mpas_timer_stop('Serial SAL: Scatter')

    end subroutine self_attraction_loading_serial!}}}

!***********************************************************************
!
!  routine self_attraction_loading_parallel
!
!> \brief   Computes self-attraction and loading
!> \author  Steven Brus 
!> \date    August 2020
!> \details
!>  This routine computes the sea surface height perturbation due to
!>     self-attraction and loading.
!
!-----------------------------------------------------------------------

    subroutine self_attraction_loading_parallel(domain, dminfo)!{{{

        !---------------------------------------------------------------
        !
        ! input variables
        !
        !---------------------------------------------------------------
        type (dm_info), intent(in) :: dminfo

        !---------------------------------------------------------------
        !
        ! input/output variables
        !
        !---------------------------------------------------------------
        type (domain_type), intent(inout) :: domain !< Input/Output: dom

        !---------------------------------------------------------------
        !
        ! local variables
        !
        !---------------------------------------------------------------

        integer :: iCell 
        integer :: n, m, l, blk
        integer :: startIdx, endIdx
        integer :: threadNum
        real (kind=RKIND) :: mFac

        call mpas_timer_start('Parallel SAL: Forward Transform')
        !!!!!!!!!!!!!!!!!!!!!
        ! Forward Transform
        !!!!!!!!!!!!!!!!!!!!!

        do m = 0,nOrder
            do n = m,nOrder
                l = SHOrderDegreeToIndex(n,m)
                if (config_parallel_self_attraction_loading_bfb) then
                  do iCell = 1,nCellsOwned
                      SnmRe_local_reproSum(iCell,l) = 0.0_RKIND 
                      SnmIm_local_reproSum(iCell,l) = 0.0_RKIND
                   enddo
                else
                  SnmRe_local(l) = 0.0_RKIND
                  SnmIm_local(l) = 0.0_RKIND
                endif
            enddo
        enddo

        do m = 0,nOrder

            do blk = 1,nBlocks
                startIdx = blockIdxForward(1,blk)
                endIdx = blockIdxForward(2,blk)

                !------------
                ! n = m
                !------------
                n = m

                ! Calculate associated Legendre polynomial for n=m (outp
                call associatedLegendrePolynomials(n, m, startIdx, endId

                ! Compute local integral contribution
                if (config_parallel_self_attraction_loading_bfb) then
                  do iCell = endIdx, startIdx, -1
                      SnmRe_local_reproSum(iCell,l) = SnmRe_local_reproS
                      SnmIm_local_reproSum(iCell,l) = SnmIm_local_reproS
                  enddo
                else
                  do iCell = endIdx, startIdx, -1
                      SnmRe_local(l) = SnmRe_local(l) + btrPressure(iCel
                      SnmIm_local(l) = SnmIm_local(l) + btrPressure(iCel
                  enddo
                endif

                !------------
                ! n = m+1
                !------------
                n = m+1
                if (n <= nOrder) then

                    ! Calculate associated Legendre polynomial for n = m
                    call associatedLegendrePolynomials(n, m, startIdx, e

                    ! Compute local integral contribution
                    if (config_parallel_self_attraction_loading_bfb) the
                      do iCell = endIdx, startIdx, -1
                          SnmRe_local_reproSum(iCell,l) = SnmRe_local_re
                          SnmIm_local_reproSum(iCell,l) = SnmIm_local_re
                      enddo
                    else
                      do iCell = endIdx, startIdx, -1
                          SnmRe_local(l) = SnmRe_local(l) + btrPressure(
                          SnmIm_local(l) = SnmIm_local(l) + btrPressure(
                      enddo
                    endif

                endif

                !------------
                ! n > m+1
                !------------
                do n = m+2,nOrder

                    ! Calculate associated Legendre polynomial using rec
                    call associatedLegendrePolynomials(n, m, startIdx, e

                    ! Update associated Ledgendre polynomial values for 
                    do iCell = endIdx, startIdx, -1
                        pmnm2(iCell) = pmnm1(iCell)
                    enddo
                    do iCell = startIdx, endIdx
                        pmnm1(iCell) = pmn(iCell)
                    enddo

                    ! Compute local integral contribution
                    if (config_parallel_self_attraction_loading_bfb) the
                      do iCell = endIdx, startIdx, -1
                          SnmRe_local_reproSum(iCell,l) = SnmRe_local_re
                          SnmIm_local_reproSum(iCell,l) = SnmIm_local_re
                      enddo
                    else
                      do iCell = endIdx, startIdx, -1
                          SnmRe_local(l) = SnmRe_local(l) + btrPressure(
                          SnmIm_local(l) = SnmIm_local(l) + btrPressure(
                      enddo
                    endif

                enddo ! n loop
            enddo ! blocks loop
        enddo ! m loop

        call mpas_timer_stop('Parallel SAL: Forward Transform')

        call mpas_timer_start('Parallel SAL: Communication')
        if (config_parallel_self_attraction_loading_bfb) then
          do m = 1,lmax
              do iCell = 1,nCellsOwned 
                Snm_local_reproSum(iCell,m) = SnmRe_local_reproSum(iCell
                Snm_local_reproSum(iCell,lmax+m) = SnmIm_local_reproSum(
              enddo
          enddo
        else
          do m = 1,lmax
              Snm_local(m) = SnmRe_local(m)
              Snm_local(lmax+m) = SnmIm_local(m)
          enddo
        endif

        ! Compute global integral by summing local contributions
        if (config_parallel_self_attraction_loading_bfb) then
           !threadNum = mpas_threading_get_thread_num()
           !if ( threadNum == 0 ) then
               Snm = mpas_global_sum_nfld(Snm_local_reproSum,dminfo%comm
           !endif
        else
          CALL mpas_dmpar_sum_real_array(dminfo, 2*lmax, Snm_local, Snm)
        endif

        do m = 1,lmax
            SnmRe(m) = Snm(m)
            SnmIm(m) = Snm(lmax+m)
        enddo

        call mpas_timer_stop('Parallel SAL: Communication')

        call mpas_timer_start('Parallel SAL: Inverse Transform')

        !!!!!!!!!!!!!!!!!!!!!
        ! Apply SAL scaling
        !!!!!!!!!!!!!!!!!!!!!

        do m = 0,nOrder
            do n = m,nOrder
                l = SHOrderDegreeToIndex(n,m)
                SnmRe(l) = SnmRe(l)*LoveScaling(l)
                SnmIm(l) = SnmIm(l)*LoveScaling(l)
            enddo
        enddo

        !!!!!!!!!!!!!!!!!!!!
        ! Inverse transform
        !!!!!!!!!!!!!!!!!!!!

        do iCell = 1,nCellsAll
           pgf_sal(iCell) = 0.0_RKIND
        enddo

        do m = 0,nOrder

            if (m>0) then
                mFac = 2.0_RKIND
            else
                mFac = 1.0_RKIND
            endif

            do blk = 1,nBlocks
                startIdx = blockIdxInverse(1,blk)
                endIdx = blockIdxInverse(2,blk)

                !------------
                ! n = m
                !------------
                n = m

                ! Calculate associated Legendre polynomial using recurre
                call associatedLegendrePolynomials(n, m, startIdx, endId

                ! Sum together product of spherical harmonic functions a
                do iCell = endIdx, startIdx, -1
                    pgf_sal(iCell) = pgf_sal(iCell) + mFac*pmnm2(iCell)*
                enddo

                !------------
                ! n = m+1
                !------------
                n = m+1
                if (n <= nOrder) then

                    ! Calculate associated Legendre polynomial using rec
                    call associatedLegendrePolynomials(n, m, startIdx, e

                    ! Sum together product of spherical harmonic functio
                    do iCell = endIdx, startIdx, -1
                        pgf_sal(iCell) = pgf_sal(iCell) + mFac*pmnm1(iCe
                    enddo

                endif

                !------------
                ! n > m+1
                !------------
                do n = m+2,nOrder

                    ! Calculate associated Legendre polynomial using rec
                    call associatedLegendrePolynomials(n, m, startIdx, e

                    ! Update associated Ledgendre polynomial values for 
                    do iCell = endIdx, startIdx, -1
                        pmnm2(iCell) = pmnm1(iCell)
                    enddo
                    do iCell = startIdx, endIdx
                        pmnm1(iCell) = pmn(iCell)
                    enddo

                    ! Sum together product of spherical harmonic functio
                    do iCell = endIdx, startIdx, -1
                        pgf_sal(iCell) = pgf_sal(iCell) + mFac*pmn(iCell
                    enddo

                enddo ! n loop
            enddo ! block loop
        enddo ! m loop

        call mpas_timer_stop('Parallel SAL: Inverse Transform')


    end subroutine self_attraction_loading_parallel!}}}

!***********************************************************************
!
!  routine ocn_vel_self_attraction_loading_init
!
!> \brief   Initializes ocean tidal protential forcing module.
!> \author  Kristin Barton
!> \date    August 2020
!> \details
!>  This routine initializes the ocean self-attraction and loading modul
!>  and variables.
!
!-----------------------------------------------------------------------

    subroutine ocn_vel_self_attraction_loading_init(domain,err)!{{{

        type (domain_type), intent(inout) :: domain
        integer, intent(out) :: err !< Output: error flag

        ! Config variables
        type (block_type), pointer :: block_ptr
        type (mpas_pool_type), pointer :: forcingPool
        type (mpas_pool_type), pointer :: statePool

        ! NetCDF and weights file variables
        integer :: toNcId, toNsDimId, toRowId, toColId, toSId
        integer :: fromNcId, fromNsDimId, fromRowId, fromColId, fromSId
        integer:: nMpasDimId, nGridDimId, toNsLen, fromNsLen
        character (len = NF90_MAX_NAME) :: toNsName, fromNsName, nMpasNa
        character(len=StrKIND) :: mpasToGridFile, gridToMpasFile

        ! SHTns routine variables
        character(len=StrKIND) :: loadLoveFile
        integer :: mmax, mres, layout, norm
        integer :: nphi, nlat
        real(dp),parameter :: pi=real(pii, dp)
        real(dp), pointer :: cosTheta(:), sinTheta(:)
        real(dp) :: eps_polar
        real(dp), allocatable :: Sh(:,:), Sh_init(:,:)
        integer, allocatable :: lvec(:)

        ! MPI variables
        integer :: curProc
        integer :: iProc, l, ilm, nProcs

        ! Alarm variables
        type (MPAS_Time_Type) :: alarmTime
        type (MPAS_TimeInterval_type) :: alarmTimeStep

        integer :: n, m, i
        integer :: iCell
        integer :: nl
        integer :: nCellBlock
        integer :: err_tmp

        real(kind=RKIND), dimension(:), pointer :: ssh
        real(kind=RKIND) :: depth, depth_tol

        call mpas_timer_start('SAL Init')

        err = 0

        selfAttractionLoadingOn= .false.
        if (config_use_self_attraction_loading) then
            selfAttractionLoadingOn = .true.
        else
            call mpas_timer_stop('SAL Init')
            return
        endif

        if (.not. config_use_tidal_potential_forcing) then
          call mpas_log_write('config_use_self_attraction_loading = .tru
        endif

        nlat = config_nLatitude
        nphi = config_nLongitude

        block_ptr => domain % blocklist
        call mpas_pool_get_subpool(block_ptr % structs, 'forcing', forci
        call mpas_pool_get_subpool(block_ptr % structs, 'state', statePo

        call mpas_pool_get_array(forcingPool, 'coastalSmoothingFactor', 
                                               coastalSmoothingFactor)
        call mpas_pool_get_array(statePool, 'ssh', ssh, 1)

        ! Set up coastal smoothing
        allocate(btrPressure(nCellsAll))

        ! Set-up smoothing mask for shallow regions where SAL should not
        ! be computed across e.g. wet-dry cells
        depth_tol = config_self_attraction_loading_depth_cutoff
        do iCell = 1,nCellsAll
           depth = ssh(iCell) + bottomDepth(iCell)
           coastalSmoothingFactor(iCell) = 0.5_RKIND*(tanh( &
              (depth - 0.5_RKIND*depth_tol) / (0.2_RKIND*depth_tol)) + 1
        enddo
        
        ! Setup Alarm for SAL
        alarmTime = mpas_get_clock_time(domain % clock, MPAS_START_TIME,
        call mpas_set_timeInterval(alarmTimeStep, timeString = &
              config_self_attraction_loading_compute_interval, ierr = er
        if (config_do_restart) then
          call mpas_add_clock_alarm(domain % clock, 'salComputeAlarm', a
                alarmTimeInterval=alarmTimeStep, ierr=err)
        else
          call mpas_add_clock_alarm(domain % clock, 'salComputeAlarm', a
                alarmTimeInterval=alarmTimeStep, ierr=err)
        endif

        if (.not. config_use_parallel_self_attraction_loading) then

#ifndef USE_SHTNS
            call mpas_log_write('MPAS-Ocean must be compiled with USE_SH
#endif

            ! Begin MPI portion
            call MPI_COMM_RANK( domain % dminfo % comm, curProc, err_tmp
            err = ior(err, err_tmp)
            call MPI_COMM_SIZE( domain % dminfo % comm, nProcs, err_tmp)
            err = ior(err, err_tmp)

            if (curProc.eq.0) then
                allocate(nCellsPerProc(nProcs))
                allocate(nCellsDisplacement(nProcs))
            endif

            ! Gather nCellsOwned
            call MPI_GATHER( nCellsOwned, 1, MPI_INTEGER, nCellsPerProc,
                             0, domain % dminfo % comm, err_tmp)
            err = ior(err, err_tmp)

            ! Set Displacement variable for GATHERV command
            if (curProc.eq.0) then
                nCellsGlobal = sum(nCellsPerProc)
                allocate(indexToCellIDGathered(nCellsGlobal))
                nCellsDisplacement(1) = 0
                if (nProcs > 1) then
                    do iProc=2,nProcs
                        nCellsDisplacement(iProc) = nCellsDisplacement(i
                    enddo
                endif
            endif

            ! Gather indexToCellID
            call MPI_GATHERV( indexToCellID, nCellsOwned, MPI_INTEGER, i
                    nCellsPerProc, nCellsDisplacement, MPI_INTEGER, 0, d
            err = ior(err, err_tmp)

            ! SAL calculations only need to be initialized on process 1
            if (curProc.eq.0) then
                ! Set variables for file locations
                mpasToGridFile = trim(config_mpas_to_grid_weights_file)
                gridToMpasFile = trim(config_grid_to_mpas_weights_file)

                ! Open netcdf weights files
                call check( nf90_open(path = mpasToGridFile, mode = nf90
                call check( nf90_open(path = gridToMpasFile, mode = nf90

                ! Get dimension ID
                call check( nf90_inq_dimid(toNcId, "n_s", toNsDimId) ,er
                call check( nf90_inq_dimid(fromNcId, "n_s", fromNsDimId)
                call check( nf90_inq_dimid(toNcId, "n_a", nMpasDimId) ,e
                call check( nf90_inq_dimid(fromNcId, "n_a", nGridDimId) 

                ! Get Variable IDs
                call check( nf90_inq_varid(toNcId, "row", toRowId) ,err)
                call check( nf90_inq_varid(toNcId, "col", toColId) ,err)
                call check( nf90_inq_varid(toNcId, "S", toSId) ,err)
                call check( nf90_inq_varid(fromNcId, "row", fromRowId) ,
                call check( nf90_inq_varid(fromNcId, "col", fromColId) ,
                call check( nf90_inq_varid(fromNcId, "S", fromSId) ,err)

                ! Get Dimension Length
                call check( nf90_inquire_dimension(toNcId, toNsDimId, to
                call check( nf90_inquire_dimension(fromNcId, fromNsDimId
                call check( nf90_inquire_dimension(toNcId, nMpasDimId, n
                call check( nf90_inquire_dimension(fromNcId, nGridDimId,

                ! Allocate matrices to read data into
                allocate ( toRowValues (toNsLen) )
                allocate ( toColValues (toNsLen) )
                allocate ( toSValues (toNsLen) )
                allocate ( fromRowValues (fromNsLen) )
                allocate ( fromColValues (fromNsLen) )
                allocate ( fromSValues (fromNsLen) )

                ! Retrieve data
                call check( nf90_get_var(toNcId, toColId, toColValues(:)
                call check( nf90_get_var(toNcId, toRowId, toRowValues(:)
                call check( nf90_get_var(toNcId, toSId, toSValues(:) ) ,
                call check( nf90_get_var(fromNcId, fromColId, fromColVal
                call check( nf90_get_var(fromNcId, fromRowId, fromRowVal
                call check( nf90_get_var(fromNcId, fromSId, fromSValues(

                ! Initialize SHTns routine
                !lmax = nlat-1
                lmax = int(nlat/2)-1
                mmax = lmax
                mres = 1
                eps_polar = 1.0e-10_dp
#ifdef USE_SHTNS
                norm = SHT_ORTHONORMAL + SHT_NO_CS_PHASE
                layout = SHT_GAUSS + SHT_PHI_CONTIGUOUS
                call shtns_verbose(0)
                shtns_c = shtns_create(lmax,mmax,mres,norm)
                call shtns_set_grid(shtns_c, layout, eps_polar, nlat, np
                call c_f_pointer(cptr=shtns_c, fptr=shtns)
                call c_f_pointer(cptr=shtns%ct, fptr=cosTheta, shape=[sh
                call c_f_pointer(cptr=shtns%st, fptr=sinTheta, shape=[sh
                allocate( Slm(1:shtns%nlm), LoveScaling(1:shtns%nlm), lv

                ! List l values in lvec (for use in reading load Love nu
                lvec = 0
                do ilm = 1,shtns%nlm
                    l = shtns_lm2l(shtns_c, ilm)
                    lvec(ilm) = l
                enddo

                call getloadLoveNums(shtns%nlm, lvec, LoveScaling)
#endif
            endif

        else

            allocate(pmn(nCellsAll),pmnm1(nCellsAll),pmnm2(nCellsAll))

            nOrder = config_parallel_self_attraction_loading_order
            lmax = (nOrder+1)*(nOrder+2)/2
            allocate(Snm_local(2*lmax),Snm(2*lmax))
            allocate(SnmRe_local(lmax),SnmRe(lmax))
            allocate(SnmIm_local(lmax),SnmIm(lmax))
            allocate(SnmIm_local_reproSum(nCellsOwned,lmax))
            allocate(SnmRe_local_reproSum(nCellsOwned,lmax))
            allocate(Snm_local_reproSum(nCellsOwned,2*lmax))

            ! Compute recurrence relationship coefficients
            allocate(aRecurrenceCoeff(nOrder+1,nOrder+1))
            allocate(bRecurrenceCoeff(nOrder+1,nOrder+1))
            do m = 0,nOrder
                do n = m,nOrder
                    if (m /= n) then
                       aRecurrenceCoeff(n+1,m+1) = sqrt(real((2*n-1)*(2*
                                                 /      real((n-m)*(n+m)
                       bRecurrenceCoeff(n+1,m+1) = sqrt(real((2*n+1)*(n+
                                                 /      real((n-m)*(n+m)
                    endif
                enddo
            enddo

            ! Precompute complex exponential factors
            allocate(complexFactorRe(nCellsAll,nOrder+1),complexExpRe(nC
            allocate(complexFactorIm(nCellsAll,nOrder+1),complexExpIm(nC
            do m = 0,nOrder
                do iCell = 1,nCellsAll
                    complexExpRe(iCell,m+1)    = cos(real(m,RKIND)*lonCe
                    complexExpIm(iCell,m+1)    = sin(real(m,RKIND)*lonCe
                    complexFactorRe(iCell,m+1) = complexExpRe(iCell,m+1)
                    complexFactorIm(iCell,m+1) = complexExpIm(iCell,m+1)
                enddo
            enddo

            ! Get SAL scaling factors
            allocate(lvec(lmax))
            allocate(LoveScaling(lmax))
            call getloadLoveNums(nOrder, lvec, LoveScaling)

            ! Pre-compute sin and cos of latCell (co-latitude) values
            allocate(sinLatCell(nCellsAll), cosLatCell(nCellsAll))
            do iCell = 1,nCellsAll
                sinLatCell(iCell) = sin(0.5_RKIND*pi-latCell(iCell))
                cosLatCell(iCell) = cos(0.5_RKIND*pi-latCell(iCell))
            enddo

            ! Calculate blocking indices
            nCellBlock = config_parallel_self_attraction_loading_n_cells
            nBlocks = ceiling(real(nCellsOwned,RKIND)/real(nCellBlock,RK
            allocate(blockIdxForward(2,nBlocks),blockIdxInverse(2,nBlock
            blockIdxForward(1,1) = 1
            do i = 1,nBlocks-1
               blockIdxForward(2,i) = i*nCellBlock
               blockIdxForward(1,i+1) = blockIdxForward(2,i) + 1
            enddo
            blockIdxForward(2,nBlocks) = nCellsOwned

            blockIdxInverse(1,1) = 1
            do i = 1,nBlocks-1
               blockIdxInverse(2,i) = i*nCellBlock
               blockIdxInverse(1,i+1) = blockIdxInverse(2,i) + 1
            enddo
            blockIdxInverse(2,nBlocks) = nCellsAll

        endif

        call MPI_Barrier(domain % dminfo % comm, err_tmp)
        err = ior(err, err_tmp)

        call mpas_timer_stop('SAL Init')

   end subroutine ocn_vel_self_attraction_loading_init!}}}

!***********************************************************************
!
!  routine check
!
!> \brief   Check status of netcdf operations
!> \author  Kristin Barton
!> \date    August 2020
!> \details
!>  This routine checks to status of the netcdf file
!
!-----------------------------------------------------------------------

    subroutine check(status,err) !{{{
        integer, intent ( in) :: status
        integer, intent(inout) :: err
        integer :: err_tmp

        if(status /= nf90_noerr) then
            err_tmp = 1
            err = ior(err, err_tmp)
        end if
    end subroutine!}}}

!***********************************************************************
!
!  routine interpolate
!
!> \brief   Perform interpolation
!> \author  Kristin Barton
!> \date    August 2020
!> \details
!>  This routine contains the sparse matrix multiplication
!>    algorithm to interpolate between MPAS and Gaussian Grid
!
!-----------------------------------------------------------------------

    subroutine interpolate(colValues, rowValues, sValues, dataIn, dataOu

        integer, dimension(:) :: rowValues, colValues
        real (kind=RKIND), dimension(:) :: sValues, dataOut, dataIn
        real (kind=RKIND) :: rhs
        integer :: n_S, n, nRow, nCol

        n_S = size(sValues)
        n = 1
        rhs = 0.0_RKIND

        do while (n .LE. n_S)

            nRow = rowValues(n)

            ! Iterate up until the second to last element
            do while ( (n.LT.(n_S)) .AND. (rowValues(n).EQ.nRow) )
                nCol = colValues(n)
                rhs = rhs + dataIn(nCol) * sValues(n)
                n = n + 1
            end do
            ! If we're at the last element, do one last calucation, no l
            if ( (n.EQ.n_S) .AND. (rowValues(n).EQ.nRow) ) then
                nCol = colValues(n)
                rhs = rhs + dataIn(nCol) * sValues(n)
                n = n + 1
            endif
            
            dataOut(nRow) = rhs
            rhs = 0.0_RKIND
        end do

    end subroutine!}}}

!***********************************************************************
!
!  routine getloadLoveNums
!
!> \brief   Get the load Love numbers
!> \author  Kristin Barton
!> \date    February 2021
!> \details
!>  Modified by Kristin Barton from routine Written by K. Quinn (March
!>     2010) and modifed by M. Schindelegger (May 2017)
!> 	This program contains load Love numbers Wang et al. (2012):
!>  https://www.sciencedirect.com/science/article/pii/S0098300412002245
!>      Note:  these load love number are in the CM reference frame,
!>      i.e. center of mass of total Earth system (solid+hydro+atmos).
!>      To convert to other reference frames, see Blewitt, JGR, 2003,
!>      https://doi.org/10.1029/2002JB002082
!>      For CE (center of mass solid Earth), ke0 = 0, he1 = hm1 + 1,
!>      le1 = lm1 + 1, ke1 = km1 + 1.  For CF (center of figure ~ CE, wi
!>      kf0 = 0, hf1 = 2/3(hm1 - lm1), lf1 = -1/3(hm1 - lm1),
!>      kf1 = -1/3*hm1 -2/3*lm1 - 1.
!>      All love numbers for degree >= 2 are the same for all ref frames
!
!-----------------------------------------------------------------------

    subroutine getloadLoveNums(nlm, lvec, LoveScaling) !{{{

        integer, intent(in) :: nlm
        integer, dimension(:), intent(in) :: lvec
        real(kind=RKIND), dimension(:), intent(out) :: LoveScaling

        real(kind=RKIND), dimension(:), allocatable :: H, L, K
        real(kind=RKIND), dimension(:,:), allocatable :: LoveDat
        real(kind=RKIND) :: H1, L1, K1
        integer :: i, j, n, m
        real(kind=RKIND), parameter :: rhoE=5517.0_RKIND ! Average densi
        real(kind=RKIND), parameter :: rhoW=1035.0_RKIND ! Density of wa
        integer, parameter :: lmax=1440

        allocate(LoveDat(4,lmax+1))

        LoveDat(1:4,1) = (/ 0.0_RKIND, 0.0000000000_RKIND, 0.0000000000_
        LoveDat(1:4,2) = (/ 1.0_RKIND, -1.2858777580_RKIND, -8.960817937
        LoveDat(1:4,3) = (/ 2.0_RKIND, -9.9079949000e-1_RKIND, 2.3286695
        LoveDat(1:4,4) = (/ 3.0_RKIND, -1.0499631000_RKIND, 6.9892136000
        LoveDat(1:4,5) = (/ 4.0_RKIND, -1.0526477000_RKIND, 5.8670467000
        LoveDat(1:4,6) = (/ 5.0_RKIND, -1.0855918000_RKIND, 4.6165153000
        LoveDat(1:4,7) = (/ 6.0_RKIND, -1.1431163000_RKIND, 3.8586926000
        LoveDat(1:4,8) = (/ 7.0_RKIND, -1.2116273000_RKIND, 3.4198827000
        LoveDat(1:4,9) = (/ 8.0_RKIND, -1.2831157000_RKIND, 3.1474998000
        LoveDat(1:4,10) = (/ 9.0_RKIND, -1.3538554000_RKIND, 2.962440700
        LoveDat(1:4,11) = (/ 10.0_RKIND, -1.4223516000_RKIND, 2.82739610
        LoveDat(1:4,12) = (/ 11.0_RKIND, -1.4881117000_RKIND, 2.72422780
        LoveDat(1:4,13) = (/ 12.0_RKIND, -1.5510428000_RKIND, 2.64311240
        LoveDat(1:4,14) = (/ 13.0_RKIND, -1.6111895000_RKIND, 2.57795070
        LoveDat(1:4,15) = (/ 14.0_RKIND, -1.6686329000_RKIND, 2.52451390
        LoveDat(1:4,16) = (/ 15.0_RKIND, -1.7234569000_RKIND, 2.47968030
        LoveDat(1:4,17) = (/ 16.0_RKIND, -1.7757418000_RKIND, 2.44108610
        LoveDat(1:4,18) = (/ 17.0_RKIND, -1.8255646000_RKIND, 2.40693360
        LoveDat(1:4,19) = (/ 18.0_RKIND, -1.8730019000_RKIND, 2.37586450
        LoveDat(1:4,20) = (/ 19.0_RKIND, -1.9181321000_RKIND, 2.34686460
        LoveDat(1:4,21) = (/ 20.0_RKIND, -1.9610366000_RKIND, 2.31918930
        LoveDat(1:4,22) = (/ 21.0_RKIND, -2.0018000000_RKIND, 2.29230320
        LoveDat(1:4,23) = (/ 22.0_RKIND, -2.0405101000_RKIND, 2.26583210
        LoveDat(1:4,24) = (/ 23.0_RKIND, -2.0772571000_RKIND, 2.23952420
        LoveDat(1:4,25) = (/ 24.0_RKIND, -2.1121328000_RKIND, 2.21322000
        LoveDat(1:4,26) = (/ 25.0_RKIND, -2.1452296000_RKIND, 2.18682800
        LoveDat(1:4,27) = (/ 26.0_RKIND, -2.1766398000_RKIND, 2.16030630
        LoveDat(1:4,28) = (/ 27.0_RKIND, -2.2064546000_RKIND, 2.13364790
        LoveDat(1:4,29) = (/ 28.0_RKIND, -2.2347634000_RKIND, 2.10687000
        LoveDat(1:4,30) = (/ 29.0_RKIND, -2.2616531000_RKIND, 2.08000530
        LoveDat(1:4,31) = (/ 30.0_RKIND, -2.2872080000_RKIND, 2.05309620
        LoveDat(1:4,32) = (/ 31.0_RKIND, -2.3115088000_RKIND, 2.02618970
        LoveDat(1:4,33) = (/ 32.0_RKIND, -2.3346328000_RKIND, 1.99933460
        LoveDat(1:4,34) = (/ 33.0_RKIND, -2.3566536000_RKIND, 1.97257900
        LoveDat(1:4,35) = (/ 34.0_RKIND, -2.3776409000_RKIND, 1.94596860
        LoveDat(1:4,36) = (/ 35.0_RKIND, -2.3976605000_RKIND, 1.91954590
        LoveDat(1:4,37) = (/ 36.0_RKIND, -2.4167746000_RKIND, 1.89334940
        LoveDat(1:4,38) = (/ 37.0_RKIND, -2.4350414000_RKIND, 1.86741360
        LoveDat(1:4,39) = (/ 38.0_RKIND, -2.4525156000_RKIND, 1.84176870
        LoveDat(1:4,40) = (/ 39.0_RKIND, -2.4692484000_RKIND, 1.81644070
        LoveDat(1:4,41) = (/ 40.0_RKIND, -2.4852876000_RKIND, 1.79145180
        LoveDat(1:4,42) = (/ 41.0_RKIND, -2.5006779000_RKIND, 1.76682030
        LoveDat(1:4,43) = (/ 42.0_RKIND, -2.5154609000_RKIND, 1.74256130
        LoveDat(1:4,44) = (/ 43.0_RKIND, -2.5296755000_RKIND, 1.71868660
        LoveDat(1:4,45) = (/ 44.0_RKIND, -2.5433577000_RKIND, 1.69520530
        LoveDat(1:4,46) = (/ 45.0_RKIND, -2.5565412000_RKIND, 1.67212400
        LoveDat(1:4,47) = (/ 46.0_RKIND, -2.5692574000_RKIND, 1.64944700
        LoveDat(1:4,48) = (/ 47.0_RKIND, -2.5815353000_RKIND, 1.62717690
        LoveDat(1:4,49) = (/ 48.0_RKIND, -2.5934022000_RKIND, 1.60531440
        LoveDat(1:4,50) = (/ 49.0_RKIND, -2.6048833000_RKIND, 1.58385860
        LoveDat(1:4,51) = (/ 50.0_RKIND, -2.6160021000_RKIND, 1.56280770
        LoveDat(1:4,52) = (/ 51.0_RKIND, -2.6267805000_RKIND, 1.54215850
        LoveDat(1:4,53) = (/ 52.0_RKIND, -2.6372389000_RKIND, 1.52190710
        LoveDat(1:4,54) = (/ 53.0_RKIND, -2.6473964000_RKIND, 1.50204860
        LoveDat(1:4,55) = (/ 54.0_RKIND, -2.6572706000_RKIND, 1.48257790
        LoveDat(1:4,56) = (/ 55.0_RKIND, -2.6668781000_RKIND, 1.46348880
        LoveDat(1:4,57) = (/ 56.0_RKIND, -2.6762345000_RKIND, 1.44477520
        LoveDat(1:4,58) = (/ 57.0_RKIND, -2.6853540000_RKIND, 1.42643030
        LoveDat(1:4,59) = (/ 58.0_RKIND, -2.6942503000_RKIND, 1.40844740
        LoveDat(1:4,60) = (/ 59.0_RKIND, -2.7029358000_RKIND, 1.39081920
        LoveDat(1:4,61) = (/ 60.0_RKIND, -2.7114225000_RKIND, 1.37353860
        LoveDat(1:4,62) = (/ 61.0_RKIND, -2.7197214000_RKIND, 1.35659830
        LoveDat(1:4,63) = (/ 62.0_RKIND, -2.7278428000_RKIND, 1.33999090
        LoveDat(1:4,64) = (/ 63.0_RKIND, -2.7357965000_RKIND, 1.32370920
        LoveDat(1:4,65) = (/ 64.0_RKIND, -2.7435916000_RKIND, 1.30774580
        LoveDat(1:4,66) = (/ 65.0_RKIND, -2.7512366000_RKIND, 1.29209350
        LoveDat(1:4,67) = (/ 66.0_RKIND, -2.7587397000_RKIND, 1.27674510
        LoveDat(1:4,68) = (/ 67.0_RKIND, -2.7661083000_RKIND, 1.26169360
        LoveDat(1:4,69) = (/ 68.0_RKIND, -2.7733496000_RKIND, 1.24693190
        LoveDat(1:4,70) = (/ 69.0_RKIND, -2.7804703000_RKIND, 1.23245320
        LoveDat(1:4,71) = (/ 70.0_RKIND, -2.7874767000_RKIND, 1.21825080
        LoveDat(1:4,72) = (/ 71.0_RKIND, -2.7943748000_RKIND, 1.20431810
        LoveDat(1:4,73) = (/ 72.0_RKIND, -2.8011702000_RKIND, 1.19064870
        LoveDat(1:4,74) = (/ 73.0_RKIND, -2.8078682000_RKIND, 1.17723620
        LoveDat(1:4,75) = (/ 74.0_RKIND, -2.8144738000_RKIND, 1.16407460
        LoveDat(1:4,76) = (/ 75.0_RKIND, -2.8209918000_RKIND, 1.15115780
        LoveDat(1:4,77) = (/ 76.0_RKIND, -2.8274266000_RKIND, 1.13847990
        LoveDat(1:4,78) = (/ 77.0_RKIND, -2.8337824000_RKIND, 1.12603520
        LoveDat(1:4,79) = (/ 78.0_RKIND, -2.8400633000_RKIND, 1.11381830
        LoveDat(1:4,80) = (/ 79.0_RKIND, -2.8462730000_RKIND, 1.10182360
        LoveDat(1:4,81) = (/ 80.0_RKIND, -2.8524152000_RKIND, 1.09004600
        LoveDat(1:4,82) = (/ 81.0_RKIND, -2.8584932000_RKIND, 1.07848020
        LoveDat(1:4,83) = (/ 82.0_RKIND, -2.8645103000_RKIND, 1.06712130
        LoveDat(1:4,84) = (/ 83.0_RKIND, -2.8704696000_RKIND, 1.05596450
        LoveDat(1:4,85) = (/ 84.0_RKIND, -2.8763739000_RKIND, 1.04500510
        LoveDat(1:4,86) = (/ 85.0_RKIND, -2.8822260000_RKIND, 1.03423840
        LoveDat(1:4,87) = (/ 86.0_RKIND, -2.8880285000_RKIND, 1.02365990
        LoveDat(1:4,88) = (/ 87.0_RKIND, -2.8937839000_RKIND, 1.01326550
        LoveDat(1:4,89) = (/ 88.0_RKIND, -2.8994945000_RKIND, 1.00305080
        LoveDat(1:4,90) = (/ 89.0_RKIND, -2.9051627000_RKIND, 9.93011690
        LoveDat(1:4,91) = (/ 90.0_RKIND, -2.9107905000_RKIND, 9.83144290
        LoveDat(1:4,92) = (/ 91.0_RKIND, -2.9163799000_RKIND, 9.73444670
        LoveDat(1:4,93) = (/ 92.0_RKIND, -2.9219330000_RKIND, 9.63909070
        LoveDat(1:4,94) = (/ 93.0_RKIND, -2.9274514000_RKIND, 9.54533830
        LoveDat(1:4,95) = (/ 94.0_RKIND, -2.9329370000_RKIND, 9.45315380
        LoveDat(1:4,96) = (/ 95.0_RKIND, -2.9383913000_RKIND, 9.36250260
        LoveDat(1:4,97) = (/ 96.0_RKIND, -2.9438161000_RKIND, 9.27335090
        LoveDat(1:4,98) = (/ 97.0_RKIND, -2.9492127000_RKIND, 9.18566600
        LoveDat(1:4,99) = (/ 98.0_RKIND, -2.9545826000_RKIND, 9.09941590
        LoveDat(1:4,100) = (/ 99.0_RKIND, -2.9599272000_RKIND, 9.0145695
        LoveDat(1:4,101) = (/ 100.0_RKIND, -2.9652476000_RKIND, 8.931096
        LoveDat(1:4,102) = (/ 101.0_RKIND, -2.9705453000_RKIND, 8.848968
        LoveDat(1:4,103) = (/ 102.0_RKIND, -2.9758213000_RKIND, 8.768154
        LoveDat(1:4,104) = (/ 103.0_RKIND, -2.9810767000_RKIND, 8.688629
        LoveDat(1:4,105) = (/ 104.0_RKIND, -2.9863125000_RKIND, 8.610364
        LoveDat(1:4,106) = (/ 105.0_RKIND, -2.9915299000_RKIND, 8.533332
        LoveDat(1:4,107) = (/ 106.0_RKIND, -2.9967298000_RKIND, 8.457509
        LoveDat(1:4,108) = (/ 107.0_RKIND, -3.0019129000_RKIND, 8.382869
        LoveDat(1:4,109) = (/ 108.0_RKIND, -3.0070803000_RKIND, 8.309388
        LoveDat(1:4,110) = (/ 109.0_RKIND, -3.0122328000_RKIND, 8.237042
        LoveDat(1:4,111) = (/ 110.0_RKIND, -3.0173710000_RKIND, 8.165807
        LoveDat(1:4,112) = (/ 111.0_RKIND, -3.0224958000_RKIND, 8.095661
        LoveDat(1:4,113) = (/ 112.0_RKIND, -3.0276079000_RKIND, 8.026583
        LoveDat(1:4,114) = (/ 113.0_RKIND, -3.0327080000_RKIND, 7.958550
        LoveDat(1:4,115) = (/ 114.0_RKIND, -3.0377966000_RKIND, 7.891541
        LoveDat(1:4,116) = (/ 115.0_RKIND, -3.0428744000_RKIND, 7.825536
        LoveDat(1:4,117) = (/ 116.0_RKIND, -3.0479420000_RKIND, 7.760516
        LoveDat(1:4,118) = (/ 117.0_RKIND, -3.0529999000_RKIND, 7.696460
        LoveDat(1:4,119) = (/ 118.0_RKIND, -3.0580486000_RKIND, 7.633350
        LoveDat(1:4,120) = (/ 119.0_RKIND, -3.0630887000_RKIND, 7.571168
        LoveDat(1:4,121) = (/ 120.0_RKIND, -3.0681205000_RKIND, 7.509894
        LoveDat(1:4,122) = (/ 121.0_RKIND, -3.0731446000_RKIND, 7.449512
        LoveDat(1:4,123) = (/ 122.0_RKIND, -3.0781614000_RKIND, 7.390005
        LoveDat(1:4,124) = (/ 123.0_RKIND, -3.0831713000_RKIND, 7.331355
        LoveDat(1:4,125) = (/ 124.0_RKIND, -3.0881747000_RKIND, 7.273547
        LoveDat(1:4,126) = (/ 125.0_RKIND, -3.0931718000_RKIND, 7.216564
        LoveDat(1:4,127) = (/ 126.0_RKIND, -3.0981632000_RKIND, 7.160391
        LoveDat(1:4,128) = (/ 127.0_RKIND, -3.1031490000_RKIND, 7.105012
        LoveDat(1:4,129) = (/ 128.0_RKIND, -3.1081296000_RKIND, 7.050413
        LoveDat(1:4,130) = (/ 129.0_RKIND, -3.1131054000_RKIND, 6.996579
        LoveDat(1:4,131) = (/ 130.0_RKIND, -3.1180765000_RKIND, 6.943496
        LoveDat(1:4,132) = (/ 131.0_RKIND, -3.1230433000_RKIND, 6.891150
        LoveDat(1:4,133) = (/ 132.0_RKIND, -3.1280059000_RKIND, 6.839528
        LoveDat(1:4,134) = (/ 133.0_RKIND, -3.1329647000_RKIND, 6.788617
        LoveDat(1:4,135) = (/ 134.0_RKIND, -3.1379199000_RKIND, 6.738402
        LoveDat(1:4,136) = (/ 135.0_RKIND, -3.1428716000_RKIND, 6.688873
        LoveDat(1:4,137) = (/ 136.0_RKIND, -3.1478201000_RKIND, 6.640016
        LoveDat(1:4,138) = (/ 137.0_RKIND, -3.1527656000_RKIND, 6.591820
        LoveDat(1:4,139) = (/ 138.0_RKIND, -3.1577082000_RKIND, 6.544273
        LoveDat(1:4,140) = (/ 139.0_RKIND, -3.1626481000_RKIND, 6.497363
        LoveDat(1:4,141) = (/ 140.0_RKIND, -3.1675855000_RKIND, 6.451079
        LoveDat(1:4,142) = (/ 141.0_RKIND, -3.1725205000_RKIND, 6.405409
        LoveDat(1:4,143) = (/ 142.0_RKIND, -3.1774533000_RKIND, 6.360345
        LoveDat(1:4,144) = (/ 143.0_RKIND, -3.1823840000_RKIND, 6.315874
        LoveDat(1:4,145) = (/ 144.0_RKIND, -3.1873127000_RKIND, 6.271986
        LoveDat(1:4,146) = (/ 145.0_RKIND, -3.1922396000_RKIND, 6.228672
        LoveDat(1:4,147) = (/ 146.0_RKIND, -3.1971648000_RKIND, 6.185922
        LoveDat(1:4,148) = (/ 147.0_RKIND, -3.2020883000_RKIND, 6.143726
        LoveDat(1:4,149) = (/ 148.0_RKIND, -3.2070102000_RKIND, 6.102074
        LoveDat(1:4,150) = (/ 149.0_RKIND, -3.2119308000_RKIND, 6.060958
        LoveDat(1:4,151) = (/ 150.0_RKIND, -3.2168500000_RKIND, 6.020369
        LoveDat(1:4,152) = (/ 151.0_RKIND, -3.2217679000_RKIND, 5.980297
        LoveDat(1:4,153) = (/ 152.0_RKIND, -3.2266847000_RKIND, 5.940734
        LoveDat(1:4,154) = (/ 153.0_RKIND, -3.2316003000_RKIND, 5.901672
        LoveDat(1:4,155) = (/ 154.0_RKIND, -3.2365149000_RKIND, 5.863102
        LoveDat(1:4,156) = (/ 155.0_RKIND, -3.2414284000_RKIND, 5.825017
        LoveDat(1:4,157) = (/ 156.0_RKIND, -3.2463411000_RKIND, 5.787408
        LoveDat(1:4,158) = (/ 157.0_RKIND, -3.2512529000_RKIND, 5.750267
        LoveDat(1:4,159) = (/ 158.0_RKIND, -3.2561639000_RKIND, 5.713588
        LoveDat(1:4,160) = (/ 159.0_RKIND, -3.2610741000_RKIND, 5.677363
        LoveDat(1:4,161) = (/ 160.0_RKIND, -3.2659835000_RKIND, 5.641583
        LoveDat(1:4,162) = (/ 161.0_RKIND, -3.2708923000_RKIND, 5.606244
        LoveDat(1:4,163) = (/ 162.0_RKIND, -3.2758004000_RKIND, 5.571336
        LoveDat(1:4,164) = (/ 163.0_RKIND, -3.2807079000_RKIND, 5.536855
        LoveDat(1:4,165) = (/ 164.0_RKIND, -3.2856148000_RKIND, 5.502792
        LoveDat(1:4,166) = (/ 165.0_RKIND, -3.2905211000_RKIND, 5.469141
        LoveDat(1:4,167) = (/ 166.0_RKIND, -3.2954269000_RKIND, 5.435896
        LoveDat(1:4,168) = (/ 167.0_RKIND, -3.3003322000_RKIND, 5.403051
        LoveDat(1:4,169) = (/ 168.0_RKIND, -3.3052370000_RKIND, 5.370599
        LoveDat(1:4,170) = (/ 169.0_RKIND, -3.3101414000_RKIND, 5.338535
        LoveDat(1:4,171) = (/ 170.0_RKIND, -3.3150452000_RKIND, 5.306852
        LoveDat(1:4,172) = (/ 171.0_RKIND, -3.3199486000_RKIND, 5.275545
        LoveDat(1:4,173) = (/ 172.0_RKIND, -3.3248516000_RKIND, 5.244608
        LoveDat(1:4,174) = (/ 173.0_RKIND, -3.3297541000_RKIND, 5.214036
        LoveDat(1:4,175) = (/ 174.0_RKIND, -3.3346563000_RKIND, 5.183822
        LoveDat(1:4,176) = (/ 175.0_RKIND, -3.3395580000_RKIND, 5.153963
        LoveDat(1:4,177) = (/ 176.0_RKIND, -3.3444593000_RKIND, 5.124451
        LoveDat(1:4,178) = (/ 177.0_RKIND, -3.3493602000_RKIND, 5.095283
        LoveDat(1:4,179) = (/ 178.0_RKIND, -3.3542607000_RKIND, 5.066453
        LoveDat(1:4,180) = (/ 179.0_RKIND, -3.3591609000_RKIND, 5.037956
        LoveDat(1:4,181) = (/ 180.0_RKIND, -3.3640606000_RKIND, 5.009787
        LoveDat(1:4,182) = (/ 181.0_RKIND, -3.3689599000_RKIND, 4.981943
        LoveDat(1:4,183) = (/ 182.0_RKIND, -3.3738588000_RKIND, 4.954417
        LoveDat(1:4,184) = (/ 183.0_RKIND, -3.3787572000_RKIND, 4.927205
        LoveDat(1:4,185) = (/ 184.0_RKIND, -3.3836553000_RKIND, 4.900303
        LoveDat(1:4,186) = (/ 185.0_RKIND, -3.3885529000_RKIND, 4.873706
        LoveDat(1:4,187) = (/ 186.0_RKIND, -3.3934501000_RKIND, 4.847411
        LoveDat(1:4,188) = (/ 187.0_RKIND, -3.3983469000_RKIND, 4.821412
        LoveDat(1:4,189) = (/ 188.0_RKIND, -3.4032432000_RKIND, 4.795706
        LoveDat(1:4,190) = (/ 189.0_RKIND, -3.4081390000_RKIND, 4.770288
        LoveDat(1:4,191) = (/ 190.0_RKIND, -3.4130344000_RKIND, 4.745155
        LoveDat(1:4,192) = (/ 191.0_RKIND, -3.4179292000_RKIND, 4.720303
        LoveDat(1:4,193) = (/ 192.0_RKIND, -3.4228236000_RKIND, 4.695726
        LoveDat(1:4,194) = (/ 193.0_RKIND, -3.4277174000_RKIND, 4.671423
        LoveDat(1:4,195) = (/ 194.0_RKIND, -3.4326107000_RKIND, 4.647389
        LoveDat(1:4,196) = (/ 195.0_RKIND, -3.4375035000_RKIND, 4.623620
        LoveDat(1:4,197) = (/ 196.0_RKIND, -3.4423957000_RKIND, 4.600112
        LoveDat(1:4,198) = (/ 197.0_RKIND, -3.4472873000_RKIND, 4.576863
        LoveDat(1:4,199) = (/ 198.0_RKIND, -3.4521783000_RKIND, 4.553868
        LoveDat(1:4,200) = (/ 199.0_RKIND, -3.4570687000_RKIND, 4.531125
        LoveDat(1:4,201) = (/ 200.0_RKIND, -3.4619585000_RKIND, 4.508629
        LoveDat(1:4,202) = (/ 201.0_RKIND, -3.4668476000_RKIND, 4.486378
        LoveDat(1:4,203) = (/ 202.0_RKIND, -3.4717360000_RKIND, 4.464368
        LoveDat(1:4,204) = (/ 203.0_RKIND, -3.4766237000_RKIND, 4.442597
        LoveDat(1:4,205) = (/ 204.0_RKIND, -3.4815107000_RKIND, 4.421060
        LoveDat(1:4,206) = (/ 205.0_RKIND, -3.4863970000_RKIND, 4.399755
        LoveDat(1:4,207) = (/ 206.0_RKIND, -3.4912825000_RKIND, 4.378678
        LoveDat(1:4,208) = (/ 207.0_RKIND, -3.4961672000_RKIND, 4.357827
        LoveDat(1:4,209) = (/ 208.0_RKIND, -3.5010512000_RKIND, 4.337199
        LoveDat(1:4,210) = (/ 209.0_RKIND, -3.5059343000_RKIND, 4.316791
        LoveDat(1:4,211) = (/ 210.0_RKIND, -3.5108165000_RKIND, 4.296600
        LoveDat(1:4,212) = (/ 211.0_RKIND, -3.5156979000_RKIND, 4.276623
        LoveDat(1:4,213) = (/ 212.0_RKIND, -3.5205784000_RKIND, 4.256858
        LoveDat(1:4,214) = (/ 213.0_RKIND, -3.5254580000_RKIND, 4.237301
        LoveDat(1:4,215) = (/ 214.0_RKIND, -3.5303366000_RKIND, 4.217951
        LoveDat(1:4,216) = (/ 215.0_RKIND, -3.5352143000_RKIND, 4.198804
        LoveDat(1:4,217) = (/ 216.0_RKIND, -3.5400909000_RKIND, 4.179858
        LoveDat(1:4,218) = (/ 217.0_RKIND, -3.5449666000_RKIND, 4.161110
        LoveDat(1:4,219) = (/ 218.0_RKIND, -3.5498412000_RKIND, 4.142558
        LoveDat(1:4,220) = (/ 219.0_RKIND, -3.5547147000_RKIND, 4.124199
        LoveDat(1:4,221) = (/ 220.0_RKIND, -3.5595871000_RKIND, 4.106031
        LoveDat(1:4,222) = (/ 221.0_RKIND, -3.5644584000_RKIND, 4.088052
        LoveDat(1:4,223) = (/ 222.0_RKIND, -3.5693286000_RKIND, 4.070258
        LoveDat(1:4,224) = (/ 223.0_RKIND, -3.5741976000_RKIND, 4.052649
        LoveDat(1:4,225) = (/ 224.0_RKIND, -3.5790654000_RKIND, 4.035221
        LoveDat(1:4,226) = (/ 225.0_RKIND, -3.5839320000_RKIND, 4.017973
        LoveDat(1:4,227) = (/ 226.0_RKIND, -3.5887973000_RKIND, 4.000902
        LoveDat(1:4,228) = (/ 227.0_RKIND, -3.5936613000_RKIND, 3.984005
        LoveDat(1:4,229) = (/ 228.0_RKIND, -3.5985240000_RKIND, 3.967282
        LoveDat(1:4,230) = (/ 229.0_RKIND, -3.6033854000_RKIND, 3.950729
        LoveDat(1:4,231) = (/ 230.0_RKIND, -3.6082455000_RKIND, 3.934345
        LoveDat(1:4,232) = (/ 231.0_RKIND, -3.6131041000_RKIND, 3.918127
        LoveDat(1:4,233) = (/ 232.0_RKIND, -3.6179613000_RKIND, 3.902074
        LoveDat(1:4,234) = (/ 233.0_RKIND, -3.6228171000_RKIND, 3.886183
        LoveDat(1:4,235) = (/ 234.0_RKIND, -3.6276714000_RKIND, 3.870453
        LoveDat(1:4,236) = (/ 235.0_RKIND, -3.6325242000_RKIND, 3.854882
        LoveDat(1:4,237) = (/ 236.0_RKIND, -3.6373754000_RKIND, 3.839467
        LoveDat(1:4,238) = (/ 237.0_RKIND, -3.6422252000_RKIND, 3.824208
        LoveDat(1:4,239) = (/ 238.0_RKIND, -3.6470733000_RKIND, 3.809101
        LoveDat(1:4,240) = (/ 239.0_RKIND, -3.6519198000_RKIND, 3.794145
        LoveDat(1:4,241) = (/ 240.0_RKIND, -3.6567647000_RKIND, 3.779339
        LoveDat(1:4,242) = (/ 241.0_RKIND, -3.6616079000_RKIND, 3.764681
        LoveDat(1:4,243) = (/ 242.0_RKIND, -3.6664494000_RKIND, 3.750169
        LoveDat(1:4,244) = (/ 243.0_RKIND, -3.6712891000_RKIND, 3.735800
        LoveDat(1:4,245) = (/ 244.0_RKIND, -3.6761271000_RKIND, 3.721574
        LoveDat(1:4,246) = (/ 245.0_RKIND, -3.6809634000_RKIND, 3.707489
        LoveDat(1:4,247) = (/ 246.0_RKIND, -3.6857978000_RKIND, 3.693544
        LoveDat(1:4,248) = (/ 247.0_RKIND, -3.6906303000_RKIND, 3.679735
        LoveDat(1:4,249) = (/ 248.0_RKIND, -3.6954610000_RKIND, 3.666063
        LoveDat(1:4,250) = (/ 249.0_RKIND, -3.7002898000_RKIND, 3.652525
        LoveDat(1:4,251) = (/ 250.0_RKIND, -3.7051167000_RKIND, 3.639120
        LoveDat(1:4,252) = (/ 251.0_RKIND, -3.7099416000_RKIND, 3.625846
        LoveDat(1:4,253) = (/ 252.0_RKIND, -3.7147645000_RKIND, 3.612702
        LoveDat(1:4,254) = (/ 253.0_RKIND, -3.7195854000_RKIND, 3.599686
        LoveDat(1:4,255) = (/ 254.0_RKIND, -3.7244043000_RKIND, 3.586797
        LoveDat(1:4,256) = (/ 255.0_RKIND, -3.7292211000_RKIND, 3.574034
        LoveDat(1:4,257) = (/ 256.0_RKIND, -3.7340357000_RKIND, 3.561394
        LoveDat(1:4,258) = (/ 257.0_RKIND, -3.7388483000_RKIND, 3.548877
        LoveDat(1:4,259) = (/ 258.0_RKIND, -3.7436587000_RKIND, 3.536481
        LoveDat(1:4,260) = (/ 259.0_RKIND, -3.7484669000_RKIND, 3.524204
        LoveDat(1:4,261) = (/ 260.0_RKIND, -3.7532729000_RKIND, 3.512046
        LoveDat(1:4,262) = (/ 261.0_RKIND, -3.7580766000_RKIND, 3.500005
        LoveDat(1:4,263) = (/ 262.0_RKIND, -3.7628780000_RKIND, 3.488079
        LoveDat(1:4,264) = (/ 263.0_RKIND, -3.7676772000_RKIND, 3.476268
        LoveDat(1:4,265) = (/ 264.0_RKIND, -3.7724740000_RKIND, 3.464571
        LoveDat(1:4,266) = (/ 265.0_RKIND, -3.7772685000_RKIND, 3.452984
        LoveDat(1:4,267) = (/ 266.0_RKIND, -3.7820605000_RKIND, 3.441509
        LoveDat(1:4,268) = (/ 267.0_RKIND, -3.7868501000_RKIND, 3.430143
        LoveDat(1:4,269) = (/ 268.0_RKIND, -3.7916373000_RKIND, 3.418885
        LoveDat(1:4,270) = (/ 269.0_RKIND, -3.7964220000_RKIND, 3.407733
        LoveDat(1:4,271) = (/ 270.0_RKIND, -3.8012042000_RKIND, 3.396688
        LoveDat(1:4,272) = (/ 271.0_RKIND, -3.8059839000_RKIND, 3.385747
        LoveDat(1:4,273) = (/ 272.0_RKIND, -3.8107610000_RKIND, 3.374909
        LoveDat(1:4,274) = (/ 273.0_RKIND, -3.8155355000_RKIND, 3.364174
        LoveDat(1:4,275) = (/ 274.0_RKIND, -3.8203074000_RKIND, 3.353540
        LoveDat(1:4,276) = (/ 275.0_RKIND, -3.8250766000_RKIND, 3.343006
        LoveDat(1:4,277) = (/ 276.0_RKIND, -3.8298432000_RKIND, 3.332570
        LoveDat(1:4,278) = (/ 277.0_RKIND, -3.8346070000_RKIND, 3.322233
        LoveDat(1:4,279) = (/ 278.0_RKIND, -3.8393682000_RKIND, 3.311992
        LoveDat(1:4,280) = (/ 279.0_RKIND, -3.8441265000_RKIND, 3.301847
        LoveDat(1:4,281) = (/ 280.0_RKIND, -3.8488821000_RKIND, 3.291796
        LoveDat(1:4,282) = (/ 281.0_RKIND, -3.8536348000_RKIND, 3.281839
        LoveDat(1:4,283) = (/ 282.0_RKIND, -3.8583847000_RKIND, 3.271974
        LoveDat(1:4,284) = (/ 283.0_RKIND, -3.8631317000_RKIND, 3.262201
        LoveDat(1:4,285) = (/ 284.0_RKIND, -3.8678759000_RKIND, 3.252519
        LoveDat(1:4,286) = (/ 285.0_RKIND, -3.8726170000_RKIND, 3.242926
        LoveDat(1:4,287) = (/ 286.0_RKIND, -3.8773553000_RKIND, 3.233422
        LoveDat(1:4,288) = (/ 287.0_RKIND, -3.8820905000_RKIND, 3.224005
        LoveDat(1:4,289) = (/ 288.0_RKIND, -3.8868227000_RKIND, 3.214675
        LoveDat(1:4,290) = (/ 289.0_RKIND, -3.8915519000_RKIND, 3.205431
        LoveDat(1:4,291) = (/ 290.0_RKIND, -3.8962780000_RKIND, 3.196271
        LoveDat(1:4,292) = (/ 291.0_RKIND, -3.9010010000_RKIND, 3.187195
        LoveDat(1:4,293) = (/ 292.0_RKIND, -3.9057209000_RKIND, 3.178203
        LoveDat(1:4,294) = (/ 293.0_RKIND, -3.9104377000_RKIND, 3.169292
        LoveDat(1:4,295) = (/ 294.0_RKIND, -3.9151512000_RKIND, 3.160463
        LoveDat(1:4,296) = (/ 295.0_RKIND, -3.9198616000_RKIND, 3.151714
        LoveDat(1:4,297) = (/ 296.0_RKIND, -3.9245687000_RKIND, 3.143044
        LoveDat(1:4,298) = (/ 297.0_RKIND, -3.9292725000_RKIND, 3.134453
        LoveDat(1:4,299) = (/ 298.0_RKIND, -3.9339731000_RKIND, 3.125940
        LoveDat(1:4,300) = (/ 299.0_RKIND, -3.9386704000_RKIND, 3.117504
        LoveDat(1:4,301) = (/ 300.0_RKIND, -3.9433643000_RKIND, 3.109144
        LoveDat(1:4,302) = (/ 301.0_RKIND, -3.9480548000_RKIND, 3.100859
        LoveDat(1:4,303) = (/ 302.0_RKIND, -3.9527420000_RKIND, 3.092649
        LoveDat(1:4,304) = (/ 303.0_RKIND, -3.9574257000_RKIND, 3.084512
        LoveDat(1:4,305) = (/ 304.0_RKIND, -3.9621060000_RKIND, 3.076449
        LoveDat(1:4,306) = (/ 305.0_RKIND, -3.9667828000_RKIND, 3.068457
        LoveDat(1:4,307) = (/ 306.0_RKIND, -3.9714561000_RKIND, 3.060537
        LoveDat(1:4,308) = (/ 307.0_RKIND, -3.9761259000_RKIND, 3.052688
        LoveDat(1:4,309) = (/ 308.0_RKIND, -3.9807921000_RKIND, 3.044908
        LoveDat(1:4,310) = (/ 309.0_RKIND, -3.9854548000_RKIND, 3.037198
        LoveDat(1:4,311) = (/ 310.0_RKIND, -3.9901138000_RKIND, 3.029556
        LoveDat(1:4,312) = (/ 311.0_RKIND, -3.9947693000_RKIND, 3.021982
        LoveDat(1:4,313) = (/ 312.0_RKIND, -3.9994210000_RKIND, 3.014474
        LoveDat(1:4,314) = (/ 313.0_RKIND, -4.0040691000_RKIND, 3.007033
        LoveDat(1:4,315) = (/ 314.0_RKIND, -4.0087135000_RKIND, 2.999658
        LoveDat(1:4,316) = (/ 315.0_RKIND, -4.0133542000_RKIND, 2.992347
        LoveDat(1:4,317) = (/ 316.0_RKIND, -4.0179911000_RKIND, 2.985101
        LoveDat(1:4,318) = (/ 317.0_RKIND, -4.0226242000_RKIND, 2.977918
        LoveDat(1:4,319) = (/ 318.0_RKIND, -4.0272535000_RKIND, 2.970799
        LoveDat(1:4,320) = (/ 319.0_RKIND, -4.0318790000_RKIND, 2.963741
        LoveDat(1:4,321) = (/ 320.0_RKIND, -4.0365006000_RKIND, 2.956745
        LoveDat(1:4,322) = (/ 321.0_RKIND, -4.0411184000_RKIND, 2.949810
        LoveDat(1:4,323) = (/ 322.0_RKIND, -4.0457322000_RKIND, 2.942935
        LoveDat(1:4,324) = (/ 323.0_RKIND, -4.0503421000_RKIND, 2.936120
        LoveDat(1:4,325) = (/ 324.0_RKIND, -4.0549481000_RKIND, 2.929363
        LoveDat(1:4,326) = (/ 325.0_RKIND, -4.0595501000_RKIND, 2.922666
        LoveDat(1:4,327) = (/ 326.0_RKIND, -4.0641480000_RKIND, 2.916026
        LoveDat(1:4,328) = (/ 327.0_RKIND, -4.0687420000_RKIND, 2.909443
        LoveDat(1:4,329) = (/ 328.0_RKIND, -4.0733319000_RKIND, 2.902917
        LoveDat(1:4,330) = (/ 329.0_RKIND, -4.0779177000_RKIND, 2.896447
        LoveDat(1:4,331) = (/ 330.0_RKIND, -4.0824995000_RKIND, 2.890032
        LoveDat(1:4,332) = (/ 331.0_RKIND, -4.0870771000_RKIND, 2.883673
        LoveDat(1:4,333) = (/ 332.0_RKIND, -4.0916505000_RKIND, 2.877367
        LoveDat(1:4,334) = (/ 333.0_RKIND, -4.0962198000_RKIND, 2.871115
        LoveDat(1:4,335) = (/ 334.0_RKIND, -4.1007850000_RKIND, 2.864917
        LoveDat(1:4,336) = (/ 335.0_RKIND, -4.1053459000_RKIND, 2.858771
        LoveDat(1:4,337) = (/ 336.0_RKIND, -4.1099025000_RKIND, 2.852677
        LoveDat(1:4,338) = (/ 337.0_RKIND, -4.1144549000_RKIND, 2.846635
        LoveDat(1:4,339) = (/ 338.0_RKIND, -4.1190030000_RKIND, 2.840644
        LoveDat(1:4,340) = (/ 339.0_RKIND, -4.1235469000_RKIND, 2.834703
        LoveDat(1:4,341) = (/ 340.0_RKIND, -4.1280863000_RKIND, 2.828812
        LoveDat(1:4,342) = (/ 341.0_RKIND, -4.1326215000_RKIND, 2.822971
        LoveDat(1:4,343) = (/ 342.0_RKIND, -4.1371523000_RKIND, 2.817179
        LoveDat(1:4,344) = (/ 343.0_RKIND, -4.1416786000_RKIND, 2.811435
        LoveDat(1:4,345) = (/ 344.0_RKIND, -4.1462006000_RKIND, 2.805739
        LoveDat(1:4,346) = (/ 345.0_RKIND, -4.1507181000_RKIND, 2.800090
        LoveDat(1:4,347) = (/ 346.0_RKIND, -4.1552312000_RKIND, 2.794489
        LoveDat(1:4,348) = (/ 347.0_RKIND, -4.1597397000_RKIND, 2.788934
        LoveDat(1:4,349) = (/ 348.0_RKIND, -4.1642438000_RKIND, 2.783425
        LoveDat(1:4,350) = (/ 349.0_RKIND, -4.1687434000_RKIND, 2.777962
        LoveDat(1:4,351) = (/ 350.0_RKIND, -4.1732384000_RKIND, 2.772543
        LoveDat(1:4,352) = (/ 351.0_RKIND, -4.1777288000_RKIND, 2.767169
        LoveDat(1:4,353) = (/ 352.0_RKIND, -4.1822147000_RKIND, 2.761840
        LoveDat(1:4,354) = (/ 353.0_RKIND, -4.1866959000_RKIND, 2.756554
        LoveDat(1:4,355) = (/ 354.0_RKIND, -4.1911725000_RKIND, 2.751311
        LoveDat(1:4,356) = (/ 355.0_RKIND, -4.1956445000_RKIND, 2.746111
        LoveDat(1:4,357) = (/ 356.0_RKIND, -4.2001118000_RKIND, 2.740954
        LoveDat(1:4,358) = (/ 357.0_RKIND, -4.2045744000_RKIND, 2.735838
        LoveDat(1:4,359) = (/ 358.0_RKIND, -4.2090323000_RKIND, 2.730764
        LoveDat(1:4,360) = (/ 359.0_RKIND, -4.2134854000_RKIND, 2.725731
        LoveDat(1:4,361) = (/ 360.0_RKIND, -4.2179338000_RKIND, 2.720739
        LoveDat(1:4,362) = (/ 361.0_RKIND, -4.2223775000_RKIND, 2.715787
        LoveDat(1:4,363) = (/ 362.0_RKIND, -4.2268163000_RKIND, 2.710875
        LoveDat(1:4,364) = (/ 363.0_RKIND, -4.2312503000_RKIND, 2.706002
        LoveDat(1:4,365) = (/ 364.0_RKIND, -4.2356795000_RKIND, 2.701169
        LoveDat(1:4,366) = (/ 365.0_RKIND, -4.2401039000_RKIND, 2.696374
        LoveDat(1:4,367) = (/ 366.0_RKIND, -4.2445234000_RKIND, 2.691617
        LoveDat(1:4,368) = (/ 367.0_RKIND, -4.2489380000_RKIND, 2.686898
        LoveDat(1:4,369) = (/ 368.0_RKIND, -4.2533476000_RKIND, 2.682217
        LoveDat(1:4,370) = (/ 369.0_RKIND, -4.2577524000_RKIND, 2.677572
        LoveDat(1:4,371) = (/ 370.0_RKIND, -4.2621522000_RKIND, 2.672965
        LoveDat(1:4,372) = (/ 371.0_RKIND, -4.2665470000_RKIND, 2.668394
        LoveDat(1:4,373) = (/ 372.0_RKIND, -4.2709369000_RKIND, 2.663858
        LoveDat(1:4,374) = (/ 373.0_RKIND, -4.2753218000_RKIND, 2.659359
        LoveDat(1:4,375) = (/ 374.0_RKIND, -4.2797016000_RKIND, 2.654894
        LoveDat(1:4,376) = (/ 375.0_RKIND, -4.2840764000_RKIND, 2.650465
        LoveDat(1:4,377) = (/ 376.0_RKIND, -4.2884462000_RKIND, 2.646070
        LoveDat(1:4,378) = (/ 377.0_RKIND, -4.2928108000_RKIND, 2.641709
        LoveDat(1:4,379) = (/ 378.0_RKIND, -4.2971704000_RKIND, 2.637382
        LoveDat(1:4,380) = (/ 379.0_RKIND, -4.3015249000_RKIND, 2.633088
        LoveDat(1:4,381) = (/ 380.0_RKIND, -4.3058742000_RKIND, 2.628828
        LoveDat(1:4,382) = (/ 381.0_RKIND, -4.3102184000_RKIND, 2.624601
        LoveDat(1:4,383) = (/ 382.0_RKIND, -4.3145575000_RKIND, 2.620406
        LoveDat(1:4,384) = (/ 383.0_RKIND, -4.3188914000_RKIND, 2.616243
        LoveDat(1:4,385) = (/ 384.0_RKIND, -4.3232200000_RKIND, 2.612112
        LoveDat(1:4,386) = (/ 385.0_RKIND, -4.3275435000_RKIND, 2.608012
        LoveDat(1:4,387) = (/ 386.0_RKIND, -4.3318617000_RKIND, 2.603944
        LoveDat(1:4,388) = (/ 387.0_RKIND, -4.3361747000_RKIND, 2.599907
        LoveDat(1:4,389) = (/ 388.0_RKIND, -4.3404824000_RKIND, 2.595900
        LoveDat(1:4,390) = (/ 389.0_RKIND, -4.3447848000_RKIND, 2.591923
        LoveDat(1:4,391) = (/ 390.0_RKIND, -4.3490820000_RKIND, 2.587977
        LoveDat(1:4,392) = (/ 391.0_RKIND, -4.3533738000_RKIND, 2.584060
        LoveDat(1:4,393) = (/ 392.0_RKIND, -4.3576603000_RKIND, 2.580172
        LoveDat(1:4,394) = (/ 393.0_RKIND, -4.3619414000_RKIND, 2.576313
        LoveDat(1:4,395) = (/ 394.0_RKIND, -4.3662172000_RKIND, 2.572484
        LoveDat(1:4,396) = (/ 395.0_RKIND, -4.3704876000_RKIND, 2.568682
        LoveDat(1:4,397) = (/ 396.0_RKIND, -4.3747527000_RKIND, 2.564909
        LoveDat(1:4,398) = (/ 397.0_RKIND, -4.3790123000_RKIND, 2.561164
        LoveDat(1:4,399) = (/ 398.0_RKIND, -4.3832665000_RKIND, 2.557446
        LoveDat(1:4,400) = (/ 399.0_RKIND, -4.3875152000_RKIND, 2.553756
        LoveDat(1:4,401) = (/ 400.0_RKIND, -4.3917586000_RKIND, 2.550093
        LoveDat(1:4,402) = (/ 401.0_RKIND, -4.3959964000_RKIND, 2.546456
        LoveDat(1:4,403) = (/ 402.0_RKIND, -4.4002288000_RKIND, 2.542846
        LoveDat(1:4,404) = (/ 403.0_RKIND, -4.4044556000_RKIND, 2.539262
        LoveDat(1:4,405) = (/ 404.0_RKIND, -4.4086770000_RKIND, 2.535705
        LoveDat(1:4,406) = (/ 405.0_RKIND, -4.4128928000_RKIND, 2.532173
        LoveDat(1:4,407) = (/ 406.0_RKIND, -4.4171031000_RKIND, 2.528666
        LoveDat(1:4,408) = (/ 407.0_RKIND, -4.4213078000_RKIND, 2.525185
        LoveDat(1:4,409) = (/ 408.0_RKIND, -4.4255070000_RKIND, 2.521728
        LoveDat(1:4,410) = (/ 409.0_RKIND, -4.4297006000_RKIND, 2.518297
        LoveDat(1:4,411) = (/ 410.0_RKIND, -4.4338886000_RKIND, 2.514889
        LoveDat(1:4,412) = (/ 411.0_RKIND, -4.4380709000_RKIND, 2.511506
        LoveDat(1:4,413) = (/ 412.0_RKIND, -4.4422477000_RKIND, 2.508147
        LoveDat(1:4,414) = (/ 413.0_RKIND, -4.4464188000_RKIND, 2.504812
        LoveDat(1:4,415) = (/ 414.0_RKIND, -4.4505843000_RKIND, 2.501500
        LoveDat(1:4,416) = (/ 415.0_RKIND, -4.4547441000_RKIND, 2.498211
        LoveDat(1:4,417) = (/ 416.0_RKIND, -4.4588982000_RKIND, 2.494946
        LoveDat(1:4,418) = (/ 417.0_RKIND, -4.4630466000_RKIND, 2.491703
        LoveDat(1:4,419) = (/ 418.0_RKIND, -4.4671894000_RKIND, 2.488483
        LoveDat(1:4,420) = (/ 419.0_RKIND, -4.4713264000_RKIND, 2.485285
        LoveDat(1:4,421) = (/ 420.0_RKIND, -4.4754577000_RKIND, 2.482109
        LoveDat(1:4,422) = (/ 421.0_RKIND, -4.4795832000_RKIND, 2.478955
        LoveDat(1:4,423) = (/ 422.0_RKIND, -4.4837030000_RKIND, 2.475822
        LoveDat(1:4,424) = (/ 423.0_RKIND, -4.4878171000_RKIND, 2.472711
        LoveDat(1:4,425) = (/ 424.0_RKIND, -4.4919253000_RKIND, 2.469622
        LoveDat(1:4,426) = (/ 425.0_RKIND, -4.4960278000_RKIND, 2.466553
        LoveDat(1:4,427) = (/ 426.0_RKIND, -4.5001245000_RKIND, 2.463505
        LoveDat(1:4,428) = (/ 427.0_RKIND, -4.5042153000_RKIND, 2.460477
        LoveDat(1:4,429) = (/ 428.0_RKIND, -4.5083003000_RKIND, 2.457470
        LoveDat(1:4,430) = (/ 429.0_RKIND, -4.5123795000_RKIND, 2.454483
        LoveDat(1:4,431) = (/ 430.0_RKIND, -4.5164529000_RKIND, 2.451517
        LoveDat(1:4,432) = (/ 431.0_RKIND, -4.5205204000_RKIND, 2.448569
        LoveDat(1:4,433) = (/ 432.0_RKIND, -4.5245820000_RKIND, 2.445642
        LoveDat(1:4,434) = (/ 433.0_RKIND, -4.5286377000_RKIND, 2.442734
        LoveDat(1:4,435) = (/ 434.0_RKIND, -4.5326876000_RKIND, 2.439845
        LoveDat(1:4,436) = (/ 435.0_RKIND, -4.5367315000_RKIND, 2.436974
        LoveDat(1:4,437) = (/ 436.0_RKIND, -4.5407695000_RKIND, 2.434123
        LoveDat(1:4,438) = (/ 437.0_RKIND, -4.5448016000_RKIND, 2.431290
        LoveDat(1:4,439) = (/ 438.0_RKIND, -4.5488278000_RKIND, 2.428476
        LoveDat(1:4,440) = (/ 439.0_RKIND, -4.5528480000_RKIND, 2.425680
        LoveDat(1:4,441) = (/ 440.0_RKIND, -4.5568623000_RKIND, 2.422902
        LoveDat(1:4,442) = (/ 441.0_RKIND, -4.5608706000_RKIND, 2.420142
        LoveDat(1:4,443) = (/ 442.0_RKIND, -4.5648729000_RKIND, 2.417399
        LoveDat(1:4,444) = (/ 443.0_RKIND, -4.5688693000_RKIND, 2.414674
        LoveDat(1:4,445) = (/ 444.0_RKIND, -4.5728596000_RKIND, 2.411966
        LoveDat(1:4,446) = (/ 445.0_RKIND, -4.5768440000_RKIND, 2.409276
        LoveDat(1:4,447) = (/ 446.0_RKIND, -4.5808223000_RKIND, 2.406602
        LoveDat(1:4,448) = (/ 447.0_RKIND, -4.5847946000_RKIND, 2.403945
        LoveDat(1:4,449) = (/ 448.0_RKIND, -4.5887608000_RKIND, 2.401305
        LoveDat(1:4,450) = (/ 449.0_RKIND, -4.5927211000_RKIND, 2.398681
        LoveDat(1:4,451) = (/ 450.0_RKIND, -4.5966752000_RKIND, 2.396073
        LoveDat(1:4,452) = (/ 451.0_RKIND, -4.6006234000_RKIND, 2.393482
        LoveDat(1:4,453) = (/ 452.0_RKIND, -4.6045654000_RKIND, 2.390907
        LoveDat(1:4,454) = (/ 453.0_RKIND, -4.6085014000_RKIND, 2.388347
        LoveDat(1:4,455) = (/ 454.0_RKIND, -4.6124313000_RKIND, 2.385803
        LoveDat(1:4,456) = (/ 455.0_RKIND, -4.6163550000_RKIND, 2.383274
        LoveDat(1:4,457) = (/ 456.0_RKIND, -4.6202727000_RKIND, 2.380761
        LoveDat(1:4,458) = (/ 457.0_RKIND, -4.6241843000_RKIND, 2.378263
        LoveDat(1:4,459) = (/ 458.0_RKIND, -4.6280897000_RKIND, 2.375780
        LoveDat(1:4,460) = (/ 459.0_RKIND, -4.6319890000_RKIND, 2.373312
        LoveDat(1:4,461) = (/ 460.0_RKIND, -4.6358822000_RKIND, 2.370858
        LoveDat(1:4,462) = (/ 461.0_RKIND, -4.6397692000_RKIND, 2.368419
        LoveDat(1:4,463) = (/ 462.0_RKIND, -4.6436501000_RKIND, 2.365995
        LoveDat(1:4,464) = (/ 463.0_RKIND, -4.6475249000_RKIND, 2.363585
        LoveDat(1:4,465) = (/ 464.0_RKIND, -4.6513934000_RKIND, 2.361188
        LoveDat(1:4,466) = (/ 465.0_RKIND, -4.6552558000_RKIND, 2.358806
        LoveDat(1:4,467) = (/ 466.0_RKIND, -4.6591120000_RKIND, 2.356438
        LoveDat(1:4,468) = (/ 467.0_RKIND, -4.6629620000_RKIND, 2.354083
        LoveDat(1:4,469) = (/ 468.0_RKIND, -4.6668058000_RKIND, 2.351742
        LoveDat(1:4,470) = (/ 469.0_RKIND, -4.6706434000_RKIND, 2.349415
        LoveDat(1:4,471) = (/ 470.0_RKIND, -4.6744748000_RKIND, 2.347100
        LoveDat(1:4,472) = (/ 471.0_RKIND, -4.6783000000_RKIND, 2.344799
        LoveDat(1:4,473) = (/ 472.0_RKIND, -4.6821189000_RKIND, 2.342511
        LoveDat(1:4,474) = (/ 473.0_RKIND, -4.6859316000_RKIND, 2.340235
        LoveDat(1:4,475) = (/ 474.0_RKIND, -4.6897381000_RKIND, 2.337973
        LoveDat(1:4,476) = (/ 475.0_RKIND, -4.6935383000_RKIND, 2.335723
        LoveDat(1:4,477) = (/ 476.0_RKIND, -4.6973323000_RKIND, 2.333485
        LoveDat(1:4,478) = (/ 477.0_RKIND, -4.7011201000_RKIND, 2.331260
        LoveDat(1:4,479) = (/ 478.0_RKIND, -4.7049015000_RKIND, 2.329047
        LoveDat(1:4,480) = (/ 479.0_RKIND, -4.7086767000_RKIND, 2.326846
        LoveDat(1:4,481) = (/ 480.0_RKIND, -4.7124456000_RKIND, 2.324657
        LoveDat(1:4,482) = (/ 481.0_RKIND, -4.7162083000_RKIND, 2.322480
        LoveDat(1:4,483) = (/ 482.0_RKIND, -4.7199646000_RKIND, 2.320315
        LoveDat(1:4,484) = (/ 483.0_RKIND, -4.7237147000_RKIND, 2.318161
        LoveDat(1:4,485) = (/ 484.0_RKIND, -4.7274585000_RKIND, 2.316019
        LoveDat(1:4,486) = (/ 485.0_RKIND, -4.7311959000_RKIND, 2.313888
        LoveDat(1:4,487) = (/ 486.0_RKIND, -4.7349271000_RKIND, 2.311769
        LoveDat(1:4,488) = (/ 487.0_RKIND, -4.7386519000_RKIND, 2.309661
        LoveDat(1:4,489) = (/ 488.0_RKIND, -4.7423704000_RKIND, 2.307563
        LoveDat(1:4,490) = (/ 489.0_RKIND, -4.7460826000_RKIND, 2.305477
        LoveDat(1:4,491) = (/ 490.0_RKIND, -4.7497885000_RKIND, 2.303401
        LoveDat(1:4,492) = (/ 491.0_RKIND, -4.7534880000_RKIND, 2.301336
        LoveDat(1:4,493) = (/ 492.0_RKIND, -4.7571812000_RKIND, 2.299282
        LoveDat(1:4,494) = (/ 493.0_RKIND, -4.7608681000_RKIND, 2.297238
        LoveDat(1:4,495) = (/ 494.0_RKIND, -4.7645486000_RKIND, 2.295205
        LoveDat(1:4,496) = (/ 495.0_RKIND, -4.7682227000_RKIND, 2.293182
        LoveDat(1:4,497) = (/ 496.0_RKIND, -4.7718905000_RKIND, 2.291169
        LoveDat(1:4,498) = (/ 497.0_RKIND, -4.7755520000_RKIND, 2.289166
        LoveDat(1:4,499) = (/ 498.0_RKIND, -4.7792071000_RKIND, 2.287172
        LoveDat(1:4,500) = (/ 499.0_RKIND, -4.7828558000_RKIND, 2.285189
        LoveDat(1:4,501) = (/ 500.0_RKIND, -4.7864981000_RKIND, 2.283216
        LoveDat(1:4,502) = (/ 501.0_RKIND, -4.7901341000_RKIND, 2.281252
        LoveDat(1:4,503) = (/ 502.0_RKIND, -4.7937636000_RKIND, 2.279298
        LoveDat(1:4,504) = (/ 503.0_RKIND, -4.7973868000_RKIND, 2.277353
        LoveDat(1:4,505) = (/ 504.0_RKIND, -4.8010036000_RKIND, 2.275418
        LoveDat(1:4,506) = (/ 505.0_RKIND, -4.8046141000_RKIND, 2.273491
        LoveDat(1:4,507) = (/ 506.0_RKIND, -4.8082181000_RKIND, 2.271574
        LoveDat(1:4,508) = (/ 507.0_RKIND, -4.8118157000_RKIND, 2.269666
        LoveDat(1:4,509) = (/ 508.0_RKIND, -4.8154069000_RKIND, 2.267767
        LoveDat(1:4,510) = (/ 509.0_RKIND, -4.8189918000_RKIND, 2.265877
        LoveDat(1:4,511) = (/ 510.0_RKIND, -4.8225702000_RKIND, 2.263996
        LoveDat(1:4,512) = (/ 511.0_RKIND, -4.8261422000_RKIND, 2.262123
        LoveDat(1:4,513) = (/ 512.0_RKIND, -4.8297078000_RKIND, 2.260259
        LoveDat(1:4,514) = (/ 513.0_RKIND, -4.8332670000_RKIND, 2.258404
        LoveDat(1:4,515) = (/ 514.0_RKIND, -4.8368197000_RKIND, 2.256557
        LoveDat(1:4,516) = (/ 515.0_RKIND, -4.8403661000_RKIND, 2.254718
        LoveDat(1:4,517) = (/ 516.0_RKIND, -4.8439060000_RKIND, 2.252887
        LoveDat(1:4,518) = (/ 517.0_RKIND, -4.8474395000_RKIND, 2.251065
        LoveDat(1:4,519) = (/ 518.0_RKIND, -4.8509666000_RKIND, 2.249251
        LoveDat(1:4,520) = (/ 519.0_RKIND, -4.8544872000_RKIND, 2.247444
        LoveDat(1:4,521) = (/ 520.0_RKIND, -4.8580014000_RKIND, 2.245646
        LoveDat(1:4,522) = (/ 521.0_RKIND, -4.8615092000_RKIND, 2.243856
        LoveDat(1:4,523) = (/ 522.0_RKIND, -4.8650105000_RKIND, 2.242073
        LoveDat(1:4,524) = (/ 523.0_RKIND, -4.8685054000_RKIND, 2.240298
        LoveDat(1:4,525) = (/ 524.0_RKIND, -4.8719939000_RKIND, 2.238530
        LoveDat(1:4,526) = (/ 525.0_RKIND, -4.8754759000_RKIND, 2.236770
        LoveDat(1:4,527) = (/ 526.0_RKIND, -4.8789515000_RKIND, 2.235017
        LoveDat(1:4,528) = (/ 527.0_RKIND, -4.8824206000_RKIND, 2.233272
        LoveDat(1:4,529) = (/ 528.0_RKIND, -4.8858833000_RKIND, 2.231534
        LoveDat(1:4,530) = (/ 529.0_RKIND, -4.8893395000_RKIND, 2.229804
        LoveDat(1:4,531) = (/ 530.0_RKIND, -4.8927893000_RKIND, 2.228080
        LoveDat(1:4,532) = (/ 531.0_RKIND, -4.8962327000_RKIND, 2.226363
        LoveDat(1:4,533) = (/ 532.0_RKIND, -4.8996696000_RKIND, 2.224654
        LoveDat(1:4,534) = (/ 533.0_RKIND, -4.9031000000_RKIND, 2.222951
        LoveDat(1:4,535) = (/ 534.0_RKIND, -4.9065240000_RKIND, 2.221255
        LoveDat(1:4,536) = (/ 535.0_RKIND, -4.9099415000_RKIND, 2.219566
        LoveDat(1:4,537) = (/ 536.0_RKIND, -4.9133526000_RKIND, 2.217884
        LoveDat(1:4,538) = (/ 537.0_RKIND, -4.9167573000_RKIND, 2.216208
        LoveDat(1:4,539) = (/ 538.0_RKIND, -4.9201554000_RKIND, 2.214539
        LoveDat(1:4,540) = (/ 539.0_RKIND, -4.9235472000_RKIND, 2.212876
        LoveDat(1:4,541) = (/ 540.0_RKIND, -4.9269324000_RKIND, 2.211219
        LoveDat(1:4,542) = (/ 541.0_RKIND, -4.9303112000_RKIND, 2.209569
        LoveDat(1:4,543) = (/ 542.0_RKIND, -4.9336836000_RKIND, 2.207926
        LoveDat(1:4,544) = (/ 543.0_RKIND, -4.9370495000_RKIND, 2.206288
        LoveDat(1:4,545) = (/ 544.0_RKIND, -4.9404089000_RKIND, 2.204657
        LoveDat(1:4,546) = (/ 545.0_RKIND, -4.9437619000_RKIND, 2.203031
        LoveDat(1:4,547) = (/ 546.0_RKIND, -4.9471084000_RKIND, 2.201412
        LoveDat(1:4,548) = (/ 547.0_RKIND, -4.9504485000_RKIND, 2.199799
        LoveDat(1:4,549) = (/ 548.0_RKIND, -4.9537821000_RKIND, 2.198191
        LoveDat(1:4,550) = (/ 549.0_RKIND, -4.9571092000_RKIND, 2.196590
        LoveDat(1:4,551) = (/ 550.0_RKIND, -4.9604299000_RKIND, 2.194994
        LoveDat(1:4,552) = (/ 551.0_RKIND, -4.9637442000_RKIND, 2.193404
        LoveDat(1:4,553) = (/ 552.0_RKIND, -4.9670519000_RKIND, 2.191819
        LoveDat(1:4,554) = (/ 553.0_RKIND, -4.9703533000_RKIND, 2.190240
        LoveDat(1:4,555) = (/ 554.0_RKIND, -4.9736481000_RKIND, 2.188667
        LoveDat(1:4,556) = (/ 555.0_RKIND, -4.9769366000_RKIND, 2.187099
        LoveDat(1:4,557) = (/ 556.0_RKIND, -4.9802185000_RKIND, 2.185536
        LoveDat(1:4,558) = (/ 557.0_RKIND, -4.9834940000_RKIND, 2.183979
        LoveDat(1:4,559) = (/ 558.0_RKIND, -4.9867631000_RKIND, 2.182427
        LoveDat(1:4,560) = (/ 559.0_RKIND, -4.9900257000_RKIND, 2.180880
        LoveDat(1:4,561) = (/ 560.0_RKIND, -4.9932819000_RKIND, 2.179339
        LoveDat(1:4,562) = (/ 561.0_RKIND, -4.9965316000_RKIND, 2.177803
        LoveDat(1:4,563) = (/ 562.0_RKIND, -4.9997749000_RKIND, 2.176271
        LoveDat(1:4,564) = (/ 563.0_RKIND, -5.0030117000_RKIND, 2.174745
        LoveDat(1:4,565) = (/ 564.0_RKIND, -5.0062421000_RKIND, 2.173224
        LoveDat(1:4,566) = (/ 565.0_RKIND, -5.0094660000_RKIND, 2.171707
        LoveDat(1:4,567) = (/ 566.0_RKIND, -5.0126835000_RKIND, 2.170196
        LoveDat(1:4,568) = (/ 567.0_RKIND, -5.0158946000_RKIND, 2.168689
        LoveDat(1:4,569) = (/ 568.0_RKIND, -5.0190992000_RKIND, 2.167187
        LoveDat(1:4,570) = (/ 569.0_RKIND, -5.0222974000_RKIND, 2.165690
        LoveDat(1:4,571) = (/ 570.0_RKIND, -5.0254891000_RKIND, 2.164197
        LoveDat(1:4,572) = (/ 571.0_RKIND, -5.0286744000_RKIND, 2.162709
        LoveDat(1:4,573) = (/ 572.0_RKIND, -5.0318533000_RKIND, 2.161226
        LoveDat(1:4,574) = (/ 573.0_RKIND, -5.0350258000_RKIND, 2.159747
        LoveDat(1:4,575) = (/ 574.0_RKIND, -5.0381918000_RKIND, 2.158272
        LoveDat(1:4,576) = (/ 575.0_RKIND, -5.0413514000_RKIND, 2.156802
        LoveDat(1:4,577) = (/ 576.0_RKIND, -5.0445046000_RKIND, 2.155336
        LoveDat(1:4,578) = (/ 577.0_RKIND, -5.0476514000_RKIND, 2.153875
        LoveDat(1:4,579) = (/ 578.0_RKIND, -5.0507917000_RKIND, 2.152418
        LoveDat(1:4,580) = (/ 579.0_RKIND, -5.0539256000_RKIND, 2.150965
        LoveDat(1:4,581) = (/ 580.0_RKIND, -5.0570532000_RKIND, 2.149516
        LoveDat(1:4,582) = (/ 581.0_RKIND, -5.0601743000_RKIND, 2.148072
        LoveDat(1:4,583) = (/ 582.0_RKIND, -5.0632890000_RKIND, 2.146631
        LoveDat(1:4,584) = (/ 583.0_RKIND, -5.0663973000_RKIND, 2.145195
        LoveDat(1:4,585) = (/ 584.0_RKIND, -5.0694991000_RKIND, 2.143762
        LoveDat(1:4,586) = (/ 585.0_RKIND, -5.0725946000_RKIND, 2.142333
        LoveDat(1:4,587) = (/ 586.0_RKIND, -5.0756837000_RKIND, 2.140909
        LoveDat(1:4,588) = (/ 587.0_RKIND, -5.0787664000_RKIND, 2.139488
        LoveDat(1:4,589) = (/ 588.0_RKIND, -5.0818427000_RKIND, 2.138071
        LoveDat(1:4,590) = (/ 589.0_RKIND, -5.0849126000_RKIND, 2.136658
        LoveDat(1:4,591) = (/ 590.0_RKIND, -5.0879762000_RKIND, 2.135249
        LoveDat(1:4,592) = (/ 591.0_RKIND, -5.0910333000_RKIND, 2.133843
        LoveDat(1:4,593) = (/ 592.0_RKIND, -5.0940841000_RKIND, 2.132441
        LoveDat(1:4,594) = (/ 593.0_RKIND, -5.0971285000_RKIND, 2.131042
        LoveDat(1:4,595) = (/ 594.0_RKIND, -5.1001665000_RKIND, 2.129648
        LoveDat(1:4,596) = (/ 595.0_RKIND, -5.1031982000_RKIND, 2.128256
        LoveDat(1:4,597) = (/ 596.0_RKIND, -5.1062234000_RKIND, 2.126869
        LoveDat(1:4,598) = (/ 597.0_RKIND, -5.1092424000_RKIND, 2.125484
        LoveDat(1:4,599) = (/ 598.0_RKIND, -5.1122549000_RKIND, 2.124103
        LoveDat(1:4,600) = (/ 599.0_RKIND, -5.1152611000_RKIND, 2.122726
        LoveDat(1:4,601) = (/ 600.0_RKIND, -5.1182610000_RKIND, 2.121352
        LoveDat(1:4,602) = (/ 601.0_RKIND, -5.1212545000_RKIND, 2.119981
        LoveDat(1:4,603) = (/ 602.0_RKIND, -5.1242417000_RKIND, 2.118614
        LoveDat(1:4,604) = (/ 603.0_RKIND, -5.1272225000_RKIND, 2.117249
        LoveDat(1:4,605) = (/ 604.0_RKIND, -5.1301970000_RKIND, 2.115888
        LoveDat(1:4,606) = (/ 605.0_RKIND, -5.1331651000_RKIND, 2.114530
        LoveDat(1:4,607) = (/ 606.0_RKIND, -5.1361270000_RKIND, 2.113176
        LoveDat(1:4,608) = (/ 607.0_RKIND, -5.1390825000_RKIND, 2.111824
        LoveDat(1:4,609) = (/ 608.0_RKIND, -5.1420316000_RKIND, 2.110476
        LoveDat(1:4,610) = (/ 609.0_RKIND, -5.1449745000_RKIND, 2.109130
        LoveDat(1:4,611) = (/ 610.0_RKIND, -5.1479111000_RKIND, 2.107788
        LoveDat(1:4,612) = (/ 611.0_RKIND, -5.1508413000_RKIND, 2.106448
        LoveDat(1:4,613) = (/ 612.0_RKIND, -5.1537652000_RKIND, 2.105112
        LoveDat(1:4,614) = (/ 613.0_RKIND, -5.1566829000_RKIND, 2.103778
        LoveDat(1:4,615) = (/ 614.0_RKIND, -5.1595942000_RKIND, 2.102447
        LoveDat(1:4,616) = (/ 615.0_RKIND, -5.1624993000_RKIND, 2.101119
        LoveDat(1:4,617) = (/ 616.0_RKIND, -5.1653981000_RKIND, 2.099794
        LoveDat(1:4,618) = (/ 617.0_RKIND, -5.1682905000_RKIND, 2.098472
        LoveDat(1:4,619) = (/ 618.0_RKIND, -5.1711768000_RKIND, 2.097152
        LoveDat(1:4,620) = (/ 619.0_RKIND, -5.1740567000_RKIND, 2.095835
        LoveDat(1:4,621) = (/ 620.0_RKIND, -5.1769304000_RKIND, 2.094521
        LoveDat(1:4,622) = (/ 621.0_RKIND, -5.1797978000_RKIND, 2.093210
        LoveDat(1:4,623) = (/ 622.0_RKIND, -5.1826589000_RKIND, 2.091901
        LoveDat(1:4,624) = (/ 623.0_RKIND, -5.1855138000_RKIND, 2.090595
        LoveDat(1:4,625) = (/ 624.0_RKIND, -5.1883625000_RKIND, 2.089291
        LoveDat(1:4,626) = (/ 625.0_RKIND, -5.1912049000_RKIND, 2.087990
        LoveDat(1:4,627) = (/ 626.0_RKIND, -5.1940410000_RKIND, 2.086691
        LoveDat(1:4,628) = (/ 627.0_RKIND, -5.1968710000_RKIND, 2.085395
        LoveDat(1:4,629) = (/ 628.0_RKIND, -5.1996947000_RKIND, 2.084101
        LoveDat(1:4,630) = (/ 629.0_RKIND, -5.2025121000_RKIND, 2.082810
        LoveDat(1:4,631) = (/ 630.0_RKIND, -5.2053234000_RKIND, 2.081521
        LoveDat(1:4,632) = (/ 631.0_RKIND, -5.2081285000_RKIND, 2.080235
        LoveDat(1:4,633) = (/ 632.0_RKIND, -5.2109273000_RKIND, 2.078951
        LoveDat(1:4,634) = (/ 633.0_RKIND, -5.2137199000_RKIND, 2.077669
        LoveDat(1:4,635) = (/ 634.0_RKIND, -5.2165064000_RKIND, 2.076390
        LoveDat(1:4,636) = (/ 635.0_RKIND, -5.2192866000_RKIND, 2.075112
        LoveDat(1:4,637) = (/ 636.0_RKIND, -5.2220607000_RKIND, 2.073838
        LoveDat(1:4,638) = (/ 637.0_RKIND, -5.2248286000_RKIND, 2.072565
        LoveDat(1:4,639) = (/ 638.0_RKIND, -5.2275903000_RKIND, 2.071294
        LoveDat(1:4,640) = (/ 639.0_RKIND, -5.2303458000_RKIND, 2.070026
        LoveDat(1:4,641) = (/ 640.0_RKIND, -5.2330952000_RKIND, 2.068760
        LoveDat(1:4,642) = (/ 641.0_RKIND, -5.2358384000_RKIND, 2.067496
        LoveDat(1:4,643) = (/ 642.0_RKIND, -5.2385755000_RKIND, 2.066234
        LoveDat(1:4,644) = (/ 643.0_RKIND, -5.2413064000_RKIND, 2.064974
        LoveDat(1:4,645) = (/ 644.0_RKIND, -5.2440312000_RKIND, 2.063717
        LoveDat(1:4,646) = (/ 645.0_RKIND, -5.2467498000_RKIND, 2.062461
        LoveDat(1:4,647) = (/ 646.0_RKIND, -5.2494624000_RKIND, 2.061207
        LoveDat(1:4,648) = (/ 647.0_RKIND, -5.2521688000_RKIND, 2.059955
        LoveDat(1:4,649) = (/ 648.0_RKIND, -5.2548690000_RKIND, 2.058706
        LoveDat(1:4,650) = (/ 649.0_RKIND, -5.2575632000_RKIND, 2.057458
        LoveDat(1:4,651) = (/ 650.0_RKIND, -5.2602513000_RKIND, 2.056212
        LoveDat(1:4,652) = (/ 651.0_RKIND, -5.2629332000_RKIND, 2.054968
        LoveDat(1:4,653) = (/ 652.0_RKIND, -5.2656091000_RKIND, 2.053726
        LoveDat(1:4,654) = (/ 653.0_RKIND, -5.2682789000_RKIND, 2.052486
        LoveDat(1:4,655) = (/ 654.0_RKIND, -5.2709426000_RKIND, 2.051248
        LoveDat(1:4,656) = (/ 655.0_RKIND, -5.2736002000_RKIND, 2.050011
        LoveDat(1:4,657) = (/ 656.0_RKIND, -5.2762518000_RKIND, 2.048776
        LoveDat(1:4,658) = (/ 657.0_RKIND, -5.2788973000_RKIND, 2.047544
        LoveDat(1:4,659) = (/ 658.0_RKIND, -5.2815367000_RKIND, 2.046312
        LoveDat(1:4,660) = (/ 659.0_RKIND, -5.2841701000_RKIND, 2.045083
        LoveDat(1:4,661) = (/ 660.0_RKIND, -5.2867975000_RKIND, 2.043855
        LoveDat(1:4,662) = (/ 661.0_RKIND, -5.2894188000_RKIND, 2.042629
        LoveDat(1:4,663) = (/ 662.0_RKIND, -5.2920341000_RKIND, 2.041405
        LoveDat(1:4,664) = (/ 663.0_RKIND, -5.2946433000_RKIND, 2.040182
        LoveDat(1:4,665) = (/ 664.0_RKIND, -5.2972466000_RKIND, 2.038961
        LoveDat(1:4,666) = (/ 665.0_RKIND, -5.2998438000_RKIND, 2.037742
        LoveDat(1:4,667) = (/ 666.0_RKIND, -5.3024350000_RKIND, 2.036524
        LoveDat(1:4,668) = (/ 667.0_RKIND, -5.3050203000_RKIND, 2.035308
        LoveDat(1:4,669) = (/ 668.0_RKIND, -5.3075995000_RKIND, 2.034094
        LoveDat(1:4,670) = (/ 669.0_RKIND, -5.3101728000_RKIND, 2.032881
        LoveDat(1:4,671) = (/ 670.0_RKIND, -5.3127401000_RKIND, 2.031669
        LoveDat(1:4,672) = (/ 671.0_RKIND, -5.3153014000_RKIND, 2.030459
        LoveDat(1:4,673) = (/ 672.0_RKIND, -5.3178568000_RKIND, 2.029251
        LoveDat(1:4,674) = (/ 673.0_RKIND, -5.3204062000_RKIND, 2.028044
        LoveDat(1:4,675) = (/ 674.0_RKIND, -5.3229496000_RKIND, 2.026838
        LoveDat(1:4,676) = (/ 675.0_RKIND, -5.3254871000_RKIND, 2.025634
        LoveDat(1:4,677) = (/ 676.0_RKIND, -5.3280187000_RKIND, 2.024432
        LoveDat(1:4,678) = (/ 677.0_RKIND, -5.3305444000_RKIND, 2.023231
        LoveDat(1:4,679) = (/ 678.0_RKIND, -5.3330641000_RKIND, 2.022031
        LoveDat(1:4,680) = (/ 679.0_RKIND, -5.3355779000_RKIND, 2.020833
        LoveDat(1:4,681) = (/ 680.0_RKIND, -5.3380858000_RKIND, 2.019636
        LoveDat(1:4,682) = (/ 681.0_RKIND, -5.3405878000_RKIND, 2.018440
        LoveDat(1:4,683) = (/ 682.0_RKIND, -5.3430840000_RKIND, 2.017246
        LoveDat(1:4,684) = (/ 683.0_RKIND, -5.3455742000_RKIND, 2.016053
        LoveDat(1:4,685) = (/ 684.0_RKIND, -5.3480585000_RKIND, 2.014861
        LoveDat(1:4,686) = (/ 685.0_RKIND, -5.3505370000_RKIND, 2.013671
        LoveDat(1:4,687) = (/ 686.0_RKIND, -5.3530097000_RKIND, 2.012482
        LoveDat(1:4,688) = (/ 687.0_RKIND, -5.3554764000_RKIND, 2.011294
        LoveDat(1:4,689) = (/ 688.0_RKIND, -5.3579373000_RKIND, 2.010108
        LoveDat(1:4,690) = (/ 689.0_RKIND, -5.3603924000_RKIND, 2.008923
        LoveDat(1:4,691) = (/ 690.0_RKIND, -5.3628417000_RKIND, 2.007739
        LoveDat(1:4,692) = (/ 691.0_RKIND, -5.3652851000_RKIND, 2.006556
        LoveDat(1:4,693) = (/ 692.0_RKIND, -5.3677227000_RKIND, 2.005375
        LoveDat(1:4,694) = (/ 693.0_RKIND, -5.3701545000_RKIND, 2.004194
        LoveDat(1:4,695) = (/ 694.0_RKIND, -5.3725805000_RKIND, 2.003015
        LoveDat(1:4,696) = (/ 695.0_RKIND, -5.3750006000_RKIND, 2.001837
        LoveDat(1:4,697) = (/ 696.0_RKIND, -5.3774150000_RKIND, 2.000660
        LoveDat(1:4,698) = (/ 697.0_RKIND, -5.3798237000_RKIND, 1.999485
        LoveDat(1:4,699) = (/ 698.0_RKIND, -5.3822265000_RKIND, 1.998310
        LoveDat(1:4,700) = (/ 699.0_RKIND, -5.3846236000_RKIND, 1.997137
        LoveDat(1:4,701) = (/ 700.0_RKIND, -5.3870149000_RKIND, 1.995965
        LoveDat(1:4,702) = (/ 701.0_RKIND, -5.3894005000_RKIND, 1.994793
        LoveDat(1:4,703) = (/ 702.0_RKIND, -5.3917803000_RKIND, 1.993623
        LoveDat(1:4,704) = (/ 703.0_RKIND, -5.3941544000_RKIND, 1.992454
        LoveDat(1:4,705) = (/ 704.0_RKIND, -5.3965228000_RKIND, 1.991286
        LoveDat(1:4,706) = (/ 705.0_RKIND, -5.3988854000_RKIND, 1.990119
        LoveDat(1:4,707) = (/ 706.0_RKIND, -5.4012423000_RKIND, 1.988953
        LoveDat(1:4,708) = (/ 707.0_RKIND, -5.4035936000_RKIND, 1.987789
        LoveDat(1:4,709) = (/ 708.0_RKIND, -5.4059391000_RKIND, 1.986625
        LoveDat(1:4,710) = (/ 709.0_RKIND, -5.4082790000_RKIND, 1.985462
        LoveDat(1:4,711) = (/ 710.0_RKIND, -5.4106131000_RKIND, 1.984300
        LoveDat(1:4,712) = (/ 711.0_RKIND, -5.4129416000_RKIND, 1.983139
        LoveDat(1:4,713) = (/ 712.0_RKIND, -5.4152645000_RKIND, 1.981979
        LoveDat(1:4,714) = (/ 713.0_RKIND, -5.4175816000_RKIND, 1.980820
        LoveDat(1:4,715) = (/ 714.0_RKIND, -5.4198932000_RKIND, 1.979662
        LoveDat(1:4,716) = (/ 715.0_RKIND, -5.4221991000_RKIND, 1.978505
        LoveDat(1:4,717) = (/ 716.0_RKIND, -5.4244993000_RKIND, 1.977349
        LoveDat(1:4,718) = (/ 717.0_RKIND, -5.4267939000_RKIND, 1.976194
        LoveDat(1:4,719) = (/ 718.0_RKIND, -5.4290830000_RKIND, 1.975040
        LoveDat(1:4,720) = (/ 719.0_RKIND, -5.4313664000_RKIND, 1.973886
        LoveDat(1:4,721) = (/ 720.0_RKIND, -5.4336442000_RKIND, 1.972734
        LoveDat(1:4,722) = (/ 721.0_RKIND, -5.4359164000_RKIND, 1.971582
        LoveDat(1:4,723) = (/ 722.0_RKIND, -5.4381830000_RKIND, 1.970432
        LoveDat(1:4,724) = (/ 723.0_RKIND, -5.4404441000_RKIND, 1.969282
        LoveDat(1:4,725) = (/ 724.0_RKIND, -5.4426996000_RKIND, 1.968133
        LoveDat(1:4,726) = (/ 725.0_RKIND, -5.4449495000_RKIND, 1.966985
        LoveDat(1:4,727) = (/ 726.0_RKIND, -5.4471939000_RKIND, 1.965837
        LoveDat(1:4,728) = (/ 727.0_RKIND, -5.4494328000_RKIND, 1.964691
        LoveDat(1:4,729) = (/ 728.0_RKIND, -5.4516661000_RKIND, 1.963545
        LoveDat(1:4,730) = (/ 729.0_RKIND, -5.4538938000_RKIND, 1.962401
        LoveDat(1:4,731) = (/ 730.0_RKIND, -5.4561161000_RKIND, 1.961257
        LoveDat(1:4,732) = (/ 731.0_RKIND, -5.4583329000_RKIND, 1.960113
        LoveDat(1:4,733) = (/ 732.0_RKIND, -5.4605441000_RKIND, 1.958971
        LoveDat(1:4,734) = (/ 733.0_RKIND, -5.4627499000_RKIND, 1.957829
        LoveDat(1:4,735) = (/ 734.0_RKIND, -5.4649502000_RKIND, 1.956688
        LoveDat(1:4,736) = (/ 735.0_RKIND, -5.4671450000_RKIND, 1.955548
        LoveDat(1:4,737) = (/ 736.0_RKIND, -5.4693343000_RKIND, 1.954409
        LoveDat(1:4,738) = (/ 737.0_RKIND, -5.4715182000_RKIND, 1.953270
        LoveDat(1:4,739) = (/ 738.0_RKIND, -5.4736966000_RKIND, 1.952133
        LoveDat(1:4,740) = (/ 739.0_RKIND, -5.4758696000_RKIND, 1.950996
        LoveDat(1:4,741) = (/ 740.0_RKIND, -5.4780372000_RKIND, 1.949859
        LoveDat(1:4,742) = (/ 741.0_RKIND, -5.4801993000_RKIND, 1.948724
        LoveDat(1:4,743) = (/ 742.0_RKIND, -5.4823560000_RKIND, 1.947589
        LoveDat(1:4,744) = (/ 743.0_RKIND, -5.4845073000_RKIND, 1.946454
        LoveDat(1:4,745) = (/ 744.0_RKIND, -5.4866533000_RKIND, 1.945321
        LoveDat(1:4,746) = (/ 745.0_RKIND, -5.4887938000_RKIND, 1.944188
        LoveDat(1:4,747) = (/ 746.0_RKIND, -5.4909289000_RKIND, 1.943056
        LoveDat(1:4,748) = (/ 747.0_RKIND, -5.4930587000_RKIND, 1.941925
        LoveDat(1:4,749) = (/ 748.0_RKIND, -5.4951831000_RKIND, 1.940794
        LoveDat(1:4,750) = (/ 749.0_RKIND, -5.4973021000_RKIND, 1.939664
        LoveDat(1:4,751) = (/ 750.0_RKIND, -5.4994158000_RKIND, 1.938534
        LoveDat(1:4,752) = (/ 751.0_RKIND, -5.5015242000_RKIND, 1.937405
        LoveDat(1:4,753) = (/ 752.0_RKIND, -5.5036272000_RKIND, 1.936277
        LoveDat(1:4,754) = (/ 753.0_RKIND, -5.5057250000_RKIND, 1.935150
        LoveDat(1:4,755) = (/ 754.0_RKIND, -5.5078174000_RKIND, 1.934023
        LoveDat(1:4,756) = (/ 755.0_RKIND, -5.5099044000_RKIND, 1.932897
        LoveDat(1:4,757) = (/ 756.0_RKIND, -5.5119863000_RKIND, 1.931771
        LoveDat(1:4,758) = (/ 757.0_RKIND, -5.5140628000_RKIND, 1.930646
        LoveDat(1:4,759) = (/ 758.0_RKIND, -5.5161340000_RKIND, 1.929522
        LoveDat(1:4,760) = (/ 759.0_RKIND, -5.5182000000_RKIND, 1.928398
        LoveDat(1:4,761) = (/ 760.0_RKIND, -5.5202607000_RKIND, 1.927275
        LoveDat(1:4,762) = (/ 761.0_RKIND, -5.5223161000_RKIND, 1.926153
        LoveDat(1:4,763) = (/ 762.0_RKIND, -5.5243664000_RKIND, 1.925031
        LoveDat(1:4,764) = (/ 763.0_RKIND, -5.5264113000_RKIND, 1.923909
        LoveDat(1:4,765) = (/ 764.0_RKIND, -5.5284511000_RKIND, 1.922789
        LoveDat(1:4,766) = (/ 765.0_RKIND, -5.5304856000_RKIND, 1.921668
        LoveDat(1:4,767) = (/ 766.0_RKIND, -5.5325150000_RKIND, 1.920549
        LoveDat(1:4,768) = (/ 767.0_RKIND, -5.5345391000_RKIND, 1.919430
        LoveDat(1:4,769) = (/ 768.0_RKIND, -5.5365581000_RKIND, 1.918311
        LoveDat(1:4,770) = (/ 769.0_RKIND, -5.5385718000_RKIND, 1.917193
        LoveDat(1:4,771) = (/ 770.0_RKIND, -5.5405804000_RKIND, 1.916076
        LoveDat(1:4,772) = (/ 771.0_RKIND, -5.5425839000_RKIND, 1.914959
        LoveDat(1:4,773) = (/ 772.0_RKIND, -5.5445822000_RKIND, 1.913843
        LoveDat(1:4,774) = (/ 773.0_RKIND, -5.5465753000_RKIND, 1.912727
        LoveDat(1:4,775) = (/ 774.0_RKIND, -5.5485633000_RKIND, 1.911612
        LoveDat(1:4,776) = (/ 775.0_RKIND, -5.5505462000_RKIND, 1.910498
        LoveDat(1:4,777) = (/ 776.0_RKIND, -5.5525239000_RKIND, 1.909384
        LoveDat(1:4,778) = (/ 777.0_RKIND, -5.5544966000_RKIND, 1.908270
        LoveDat(1:4,779) = (/ 778.0_RKIND, -5.5564641000_RKIND, 1.907157
        LoveDat(1:4,780) = (/ 779.0_RKIND, -5.5584266000_RKIND, 1.906044
        LoveDat(1:4,781) = (/ 780.0_RKIND, -5.5603840000_RKIND, 1.904932
        LoveDat(1:4,782) = (/ 781.0_RKIND, -5.5623363000_RKIND, 1.903821
        LoveDat(1:4,783) = (/ 782.0_RKIND, -5.5642835000_RKIND, 1.902710
        LoveDat(1:4,784) = (/ 783.0_RKIND, -5.5662257000_RKIND, 1.901599
        LoveDat(1:4,785) = (/ 784.0_RKIND, -5.5681628000_RKIND, 1.900489
        LoveDat(1:4,786) = (/ 785.0_RKIND, -5.5700949000_RKIND, 1.899380
        LoveDat(1:4,787) = (/ 786.0_RKIND, -5.5720220000_RKIND, 1.898271
        LoveDat(1:4,788) = (/ 787.0_RKIND, -5.5739440000_RKIND, 1.897162
        LoveDat(1:4,789) = (/ 788.0_RKIND, -5.5758611000_RKIND, 1.896054
        LoveDat(1:4,790) = (/ 789.0_RKIND, -5.5777731000_RKIND, 1.894947
        LoveDat(1:4,791) = (/ 790.0_RKIND, -5.5796802000_RKIND, 1.893840
        LoveDat(1:4,792) = (/ 791.0_RKIND, -5.5815822000_RKIND, 1.892733
        LoveDat(1:4,793) = (/ 792.0_RKIND, -5.5834793000_RKIND, 1.891627
        LoveDat(1:4,794) = (/ 793.0_RKIND, -5.5853715000_RKIND, 1.890521
        LoveDat(1:4,795) = (/ 794.0_RKIND, -5.5872586000_RKIND, 1.889416
        LoveDat(1:4,796) = (/ 795.0_RKIND, -5.5891409000_RKIND, 1.888311
        LoveDat(1:4,797) = (/ 796.0_RKIND, -5.5910182000_RKIND, 1.887207
        LoveDat(1:4,798) = (/ 797.0_RKIND, -5.5928905000_RKIND, 1.886103
        LoveDat(1:4,799) = (/ 798.0_RKIND, -5.5947580000_RKIND, 1.885000
        LoveDat(1:4,800) = (/ 799.0_RKIND, -5.5966205000_RKIND, 1.883897
        LoveDat(1:4,801) = (/ 800.0_RKIND, -5.5984781000_RKIND, 1.882794
        LoveDat(1:4,802) = (/ 801.0_RKIND, -5.6003309000_RKIND, 1.881692
        LoveDat(1:4,803) = (/ 802.0_RKIND, -5.6021787000_RKIND, 1.880591
        LoveDat(1:4,804) = (/ 803.0_RKIND, -5.6040217000_RKIND, 1.879490
        LoveDat(1:4,805) = (/ 804.0_RKIND, -5.6058598000_RKIND, 1.878389
        LoveDat(1:4,806) = (/ 805.0_RKIND, -5.6076931000_RKIND, 1.877289
        LoveDat(1:4,807) = (/ 806.0_RKIND, -5.6095215000_RKIND, 1.876189
        LoveDat(1:4,808) = (/ 807.0_RKIND, -5.6113451000_RKIND, 1.875089
        LoveDat(1:4,809) = (/ 808.0_RKIND, -5.6131638000_RKIND, 1.873990
        LoveDat(1:4,810) = (/ 809.0_RKIND, -5.6149777000_RKIND, 1.872892
        LoveDat(1:4,811) = (/ 810.0_RKIND, -5.6167869000_RKIND, 1.871794
        LoveDat(1:4,812) = (/ 811.0_RKIND, -5.6185912000_RKIND, 1.870696
        LoveDat(1:4,813) = (/ 812.0_RKIND, -5.6203907000_RKIND, 1.869599
        LoveDat(1:4,814) = (/ 813.0_RKIND, -5.6221855000_RKIND, 1.868502
        LoveDat(1:4,815) = (/ 814.0_RKIND, -5.6239754000_RKIND, 1.867405
        LoveDat(1:4,816) = (/ 815.0_RKIND, -5.6257606000_RKIND, 1.866309
        LoveDat(1:4,817) = (/ 816.0_RKIND, -5.6275411000_RKIND, 1.865214
        LoveDat(1:4,818) = (/ 817.0_RKIND, -5.6293168000_RKIND, 1.864118
        LoveDat(1:4,819) = (/ 818.0_RKIND, -5.6310878000_RKIND, 1.863024
        LoveDat(1:4,820) = (/ 819.0_RKIND, -5.6328540000_RKIND, 1.861929
        LoveDat(1:4,821) = (/ 820.0_RKIND, -5.6346155000_RKIND, 1.860835
        LoveDat(1:4,822) = (/ 821.0_RKIND, -5.6363723000_RKIND, 1.859742
        LoveDat(1:4,823) = (/ 822.0_RKIND, -5.6381245000_RKIND, 1.858648
        LoveDat(1:4,824) = (/ 823.0_RKIND, -5.6398719000_RKIND, 1.857556
        LoveDat(1:4,825) = (/ 824.0_RKIND, -5.6416146000_RKIND, 1.856463
        LoveDat(1:4,826) = (/ 825.0_RKIND, -5.6433527000_RKIND, 1.855371
        LoveDat(1:4,827) = (/ 826.0_RKIND, -5.6450861000_RKIND, 1.854279
        LoveDat(1:4,828) = (/ 827.0_RKIND, -5.6468149000_RKIND, 1.853188
        LoveDat(1:4,829) = (/ 828.0_RKIND, -5.6485390000_RKIND, 1.852097
        LoveDat(1:4,830) = (/ 829.0_RKIND, -5.6502584000_RKIND, 1.851007
        LoveDat(1:4,831) = (/ 830.0_RKIND, -5.6519733000_RKIND, 1.849917
        LoveDat(1:4,832) = (/ 831.0_RKIND, -5.6536835000_RKIND, 1.848827
        LoveDat(1:4,833) = (/ 832.0_RKIND, -5.6553891000_RKIND, 1.847738
        LoveDat(1:4,834) = (/ 833.0_RKIND, -5.6570901000_RKIND, 1.846649
        LoveDat(1:4,835) = (/ 834.0_RKIND, -5.6587866000_RKIND, 1.845560
        LoveDat(1:4,836) = (/ 835.0_RKIND, -5.6604784000_RKIND, 1.844472
        LoveDat(1:4,837) = (/ 836.0_RKIND, -5.6621657000_RKIND, 1.843385
        LoveDat(1:4,838) = (/ 837.0_RKIND, -5.6638484000_RKIND, 1.842297
        LoveDat(1:4,839) = (/ 838.0_RKIND, -5.6655266000_RKIND, 1.841210
        LoveDat(1:4,840) = (/ 839.0_RKIND, -5.6672002000_RKIND, 1.840123
        LoveDat(1:4,841) = (/ 840.0_RKIND, -5.6688693000_RKIND, 1.839037
        LoveDat(1:4,842) = (/ 841.0_RKIND, -5.6705338000_RKIND, 1.837951
        LoveDat(1:4,843) = (/ 842.0_RKIND, -5.6721939000_RKIND, 1.836866
        LoveDat(1:4,844) = (/ 843.0_RKIND, -5.6738494000_RKIND, 1.835781
        LoveDat(1:4,845) = (/ 844.0_RKIND, -5.6755004000_RKIND, 1.834696
        LoveDat(1:4,846) = (/ 845.0_RKIND, -5.6771470000_RKIND, 1.833612
        LoveDat(1:4,847) = (/ 846.0_RKIND, -5.6787890000_RKIND, 1.832527
        LoveDat(1:4,848) = (/ 847.0_RKIND, -5.6804266000_RKIND, 1.831444
        LoveDat(1:4,849) = (/ 848.0_RKIND, -5.6820597000_RKIND, 1.830361
        LoveDat(1:4,850) = (/ 849.0_RKIND, -5.6836884000_RKIND, 1.829278
        LoveDat(1:4,851) = (/ 850.0_RKIND, -5.6853127000_RKIND, 1.828195
        LoveDat(1:4,852) = (/ 851.0_RKIND, -5.6869325000_RKIND, 1.827113
        LoveDat(1:4,853) = (/ 852.0_RKIND, -5.6885478000_RKIND, 1.826031
        LoveDat(1:4,854) = (/ 853.0_RKIND, -5.6901588000_RKIND, 1.824950
        LoveDat(1:4,855) = (/ 854.0_RKIND, -5.6917653000_RKIND, 1.823869
        LoveDat(1:4,856) = (/ 855.0_RKIND, -5.6933675000_RKIND, 1.822788
        LoveDat(1:4,857) = (/ 856.0_RKIND, -5.6949653000_RKIND, 1.821707
        LoveDat(1:4,858) = (/ 857.0_RKIND, -5.6965586000_RKIND, 1.820627
        LoveDat(1:4,859) = (/ 858.0_RKIND, -5.6981477000_RKIND, 1.819548
        LoveDat(1:4,860) = (/ 859.0_RKIND, -5.6997323000_RKIND, 1.818469
        LoveDat(1:4,861) = (/ 860.0_RKIND, -5.7013126000_RKIND, 1.817390
        LoveDat(1:4,862) = (/ 861.0_RKIND, -5.7028886000_RKIND, 1.816311
        LoveDat(1:4,863) = (/ 862.0_RKIND, -5.7044602000_RKIND, 1.815233
        LoveDat(1:4,864) = (/ 863.0_RKIND, -5.7060275000_RKIND, 1.814155
        LoveDat(1:4,865) = (/ 864.0_RKIND, -5.7075905000_RKIND, 1.813078
        LoveDat(1:4,866) = (/ 865.0_RKIND, -5.7091492000_RKIND, 1.812000
        LoveDat(1:4,867) = (/ 866.0_RKIND, -5.7107035000_RKIND, 1.810924
        LoveDat(1:4,868) = (/ 867.0_RKIND, -5.7122536000_RKIND, 1.809847
        LoveDat(1:4,869) = (/ 868.0_RKIND, -5.7137995000_RKIND, 1.808771
        LoveDat(1:4,870) = (/ 869.0_RKIND, -5.7153410000_RKIND, 1.807696
        LoveDat(1:4,871) = (/ 870.0_RKIND, -5.7168783000_RKIND, 1.806620
        LoveDat(1:4,872) = (/ 871.0_RKIND, -5.7184113000_RKIND, 1.805545
        LoveDat(1:4,873) = (/ 872.0_RKIND, -5.7199401000_RKIND, 1.804471
        LoveDat(1:4,874) = (/ 873.0_RKIND, -5.7214646000_RKIND, 1.803396
        LoveDat(1:4,875) = (/ 874.0_RKIND, -5.7229850000_RKIND, 1.802323
        LoveDat(1:4,876) = (/ 875.0_RKIND, -5.7245011000_RKIND, 1.801249
        LoveDat(1:4,877) = (/ 876.0_RKIND, -5.7260130000_RKIND, 1.800176
        LoveDat(1:4,878) = (/ 877.0_RKIND, -5.7275207000_RKIND, 1.799103
        LoveDat(1:4,879) = (/ 878.0_RKIND, -5.7290242000_RKIND, 1.798031
        LoveDat(1:4,880) = (/ 879.0_RKIND, -5.7305236000_RKIND, 1.796959
        LoveDat(1:4,881) = (/ 880.0_RKIND, -5.7320187000_RKIND, 1.795887
        LoveDat(1:4,882) = (/ 881.0_RKIND, -5.7335097000_RKIND, 1.794815
        LoveDat(1:4,883) = (/ 882.0_RKIND, -5.7349966000_RKIND, 1.793744
        LoveDat(1:4,884) = (/ 883.0_RKIND, -5.7364793000_RKIND, 1.792674
        LoveDat(1:4,885) = (/ 884.0_RKIND, -5.7379579000_RKIND, 1.791603
        LoveDat(1:4,886) = (/ 885.0_RKIND, -5.7394323000_RKIND, 1.790534
        LoveDat(1:4,887) = (/ 886.0_RKIND, -5.7409027000_RKIND, 1.789464
        LoveDat(1:4,888) = (/ 887.0_RKIND, -5.7423689000_RKIND, 1.788395
        LoveDat(1:4,889) = (/ 888.0_RKIND, -5.7438310000_RKIND, 1.787326
        LoveDat(1:4,890) = (/ 889.0_RKIND, -5.7452891000_RKIND, 1.786257
        LoveDat(1:4,891) = (/ 890.0_RKIND, -5.7467430000_RKIND, 1.785189
        LoveDat(1:4,892) = (/ 891.0_RKIND, -5.7481929000_RKIND, 1.784121
        LoveDat(1:4,893) = (/ 892.0_RKIND, -5.7496387000_RKIND, 1.783054
        LoveDat(1:4,894) = (/ 893.0_RKIND, -5.7510805000_RKIND, 1.781987
        LoveDat(1:4,895) = (/ 894.0_RKIND, -5.7525182000_RKIND, 1.780920
        LoveDat(1:4,896) = (/ 895.0_RKIND, -5.7539519000_RKIND, 1.779854
        LoveDat(1:4,897) = (/ 896.0_RKIND, -5.7553816000_RKIND, 1.778788
        LoveDat(1:4,898) = (/ 897.0_RKIND, -5.7568072000_RKIND, 1.777722
        LoveDat(1:4,899) = (/ 898.0_RKIND, -5.7582289000_RKIND, 1.776657
        LoveDat(1:4,900) = (/ 899.0_RKIND, -5.7596465000_RKIND, 1.775592
        LoveDat(1:4,901) = (/ 900.0_RKIND, -5.7610602000_RKIND, 1.774528
        LoveDat(1:4,902) = (/ 901.0_RKIND, -5.7624698000_RKIND, 1.773463
        LoveDat(1:4,903) = (/ 902.0_RKIND, -5.7638755000_RKIND, 1.772400
        LoveDat(1:4,904) = (/ 903.0_RKIND, -5.7652772000_RKIND, 1.771336
        LoveDat(1:4,905) = (/ 904.0_RKIND, -5.7666750000_RKIND, 1.770273
        LoveDat(1:4,906) = (/ 905.0_RKIND, -5.7680688000_RKIND, 1.769210
        LoveDat(1:4,907) = (/ 906.0_RKIND, -5.7694587000_RKIND, 1.768148
        LoveDat(1:4,908) = (/ 907.0_RKIND, -5.7708447000_RKIND, 1.767086
        LoveDat(1:4,909) = (/ 908.0_RKIND, -5.7722267000_RKIND, 1.766024
        LoveDat(1:4,910) = (/ 909.0_RKIND, -5.7736048000_RKIND, 1.764963
        LoveDat(1:4,911) = (/ 910.0_RKIND, -5.7749791000_RKIND, 1.763902
        LoveDat(1:4,912) = (/ 911.0_RKIND, -5.7763494000_RKIND, 1.762842
        LoveDat(1:4,913) = (/ 912.0_RKIND, -5.7777158000_RKIND, 1.761781
        LoveDat(1:4,914) = (/ 913.0_RKIND, -5.7790784000_RKIND, 1.760722
        LoveDat(1:4,915) = (/ 914.0_RKIND, -5.7804371000_RKIND, 1.759662
        LoveDat(1:4,916) = (/ 915.0_RKIND, -5.7817919000_RKIND, 1.758603
        LoveDat(1:4,917) = (/ 916.0_RKIND, -5.7831429000_RKIND, 1.757545
        LoveDat(1:4,918) = (/ 917.0_RKIND, -5.7844901000_RKIND, 1.756486
        LoveDat(1:4,919) = (/ 918.0_RKIND, -5.7858334000_RKIND, 1.755428
        LoveDat(1:4,920) = (/ 919.0_RKIND, -5.7871729000_RKIND, 1.754371
        LoveDat(1:4,921) = (/ 920.0_RKIND, -5.7885086000_RKIND, 1.753314
        LoveDat(1:4,922) = (/ 921.0_RKIND, -5.7898405000_RKIND, 1.752257
        LoveDat(1:4,923) = (/ 922.0_RKIND, -5.7911686000_RKIND, 1.751200
        LoveDat(1:4,924) = (/ 923.0_RKIND, -5.7924928000_RKIND, 1.750144
        LoveDat(1:4,925) = (/ 924.0_RKIND, -5.7938134000_RKIND, 1.749089
        LoveDat(1:4,926) = (/ 925.0_RKIND, -5.7951301000_RKIND, 1.748033
        LoveDat(1:4,927) = (/ 926.0_RKIND, -5.7964431000_RKIND, 1.746978
        LoveDat(1:4,928) = (/ 927.0_RKIND, -5.7977523000_RKIND, 1.745924
        LoveDat(1:4,929) = (/ 928.0_RKIND, -5.7990578000_RKIND, 1.744870
        LoveDat(1:4,930) = (/ 929.0_RKIND, -5.8003595000_RKIND, 1.743816
        LoveDat(1:4,931) = (/ 930.0_RKIND, -5.8016575000_RKIND, 1.742762
        LoveDat(1:4,932) = (/ 931.0_RKIND, -5.8029518000_RKIND, 1.741709
        LoveDat(1:4,933) = (/ 932.0_RKIND, -5.8042424000_RKIND, 1.740657
        LoveDat(1:4,934) = (/ 933.0_RKIND, -5.8055293000_RKIND, 1.739604
        LoveDat(1:4,935) = (/ 934.0_RKIND, -5.8068125000_RKIND, 1.738553
        LoveDat(1:4,936) = (/ 935.0_RKIND, -5.8080920000_RKIND, 1.737501
        LoveDat(1:4,937) = (/ 936.0_RKIND, -5.8093679000_RKIND, 1.736450
        LoveDat(1:4,938) = (/ 937.0_RKIND, -5.8106400000_RKIND, 1.735399
        LoveDat(1:4,939) = (/ 938.0_RKIND, -5.8119085000_RKIND, 1.734349
        LoveDat(1:4,940) = (/ 939.0_RKIND, -5.8131734000_RKIND, 1.733299
        LoveDat(1:4,941) = (/ 940.0_RKIND, -5.8144346000_RKIND, 1.732249
        LoveDat(1:4,942) = (/ 941.0_RKIND, -5.8156922000_RKIND, 1.731200
        LoveDat(1:4,943) = (/ 942.0_RKIND, -5.8169461000_RKIND, 1.730151
        LoveDat(1:4,944) = (/ 943.0_RKIND, -5.8181965000_RKIND, 1.729103
        LoveDat(1:4,945) = (/ 944.0_RKIND, -5.8194432000_RKIND, 1.728055
        LoveDat(1:4,946) = (/ 945.0_RKIND, -5.8206864000_RKIND, 1.727007
        LoveDat(1:4,947) = (/ 946.0_RKIND, -5.8219259000_RKIND, 1.725960
        LoveDat(1:4,948) = (/ 947.0_RKIND, -5.8231619000_RKIND, 1.724913
        LoveDat(1:4,949) = (/ 948.0_RKIND, -5.8243943000_RKIND, 1.723867
        LoveDat(1:4,950) = (/ 949.0_RKIND, -5.8256231000_RKIND, 1.722821
        LoveDat(1:4,951) = (/ 950.0_RKIND, -5.8268484000_RKIND, 1.721775
        LoveDat(1:4,952) = (/ 951.0_RKIND, -5.8280701000_RKIND, 1.720730
        LoveDat(1:4,953) = (/ 952.0_RKIND, -5.8292883000_RKIND, 1.719685
        LoveDat(1:4,954) = (/ 953.0_RKIND, -5.8305029000_RKIND, 1.718641
        LoveDat(1:4,955) = (/ 954.0_RKIND, -5.8317141000_RKIND, 1.717597
        LoveDat(1:4,956) = (/ 955.0_RKIND, -5.8329217000_RKIND, 1.716553
        LoveDat(1:4,957) = (/ 956.0_RKIND, -5.8341258000_RKIND, 1.715510
        LoveDat(1:4,958) = (/ 957.0_RKIND, -5.8353264000_RKIND, 1.714467
        LoveDat(1:4,959) = (/ 958.0_RKIND, -5.8365235000_RKIND, 1.713424
        LoveDat(1:4,960) = (/ 959.0_RKIND, -5.8377172000_RKIND, 1.712382
        LoveDat(1:4,961) = (/ 960.0_RKIND, -5.8389074000_RKIND, 1.711341
        LoveDat(1:4,962) = (/ 961.0_RKIND, -5.8400941000_RKIND, 1.710299
        LoveDat(1:4,963) = (/ 962.0_RKIND, -5.8412773000_RKIND, 1.709259
        LoveDat(1:4,964) = (/ 963.0_RKIND, -5.8424571000_RKIND, 1.708218
        LoveDat(1:4,965) = (/ 964.0_RKIND, -5.8436335000_RKIND, 1.707178
        LoveDat(1:4,966) = (/ 965.0_RKIND, -5.8448065000_RKIND, 1.706139
        LoveDat(1:4,967) = (/ 966.0_RKIND, -5.8459760000_RKIND, 1.705100
        LoveDat(1:4,968) = (/ 967.0_RKIND, -5.8471421000_RKIND, 1.704061
        LoveDat(1:4,969) = (/ 968.0_RKIND, -5.8483048000_RKIND, 1.703022
        LoveDat(1:4,970) = (/ 969.0_RKIND, -5.8494641000_RKIND, 1.701985
        LoveDat(1:4,971) = (/ 970.0_RKIND, -5.8506200000_RKIND, 1.700947
        LoveDat(1:4,972) = (/ 971.0_RKIND, -5.8517725000_RKIND, 1.699910
        LoveDat(1:4,973) = (/ 972.0_RKIND, -5.8529217000_RKIND, 1.698873
        LoveDat(1:4,974) = (/ 973.0_RKIND, -5.8540675000_RKIND, 1.697837
        LoveDat(1:4,975) = (/ 974.0_RKIND, -5.8552099000_RKIND, 1.696801
        LoveDat(1:4,976) = (/ 975.0_RKIND, -5.8563490000_RKIND, 1.695766
        LoveDat(1:4,977) = (/ 976.0_RKIND, -5.8574847000_RKIND, 1.694731
        LoveDat(1:4,978) = (/ 977.0_RKIND, -5.8586172000_RKIND, 1.693696
        LoveDat(1:4,979) = (/ 978.0_RKIND, -5.8597463000_RKIND, 1.692662
        LoveDat(1:4,980) = (/ 979.0_RKIND, -5.8608720000_RKIND, 1.691628
        LoveDat(1:4,981) = (/ 980.0_RKIND, -5.8619945000_RKIND, 1.690595
        LoveDat(1:4,982) = (/ 981.0_RKIND, -5.8631137000_RKIND, 1.689562
        LoveDat(1:4,983) = (/ 982.0_RKIND, -5.8642296000_RKIND, 1.688530
        LoveDat(1:4,984) = (/ 983.0_RKIND, -5.8653422000_RKIND, 1.687498
        LoveDat(1:4,985) = (/ 984.0_RKIND, -5.8664515000_RKIND, 1.686466
        LoveDat(1:4,986) = (/ 985.0_RKIND, -5.8675576000_RKIND, 1.685435
        LoveDat(1:4,987) = (/ 986.0_RKIND, -5.8686604000_RKIND, 1.684404
        LoveDat(1:4,988) = (/ 987.0_RKIND, -5.8697599000_RKIND, 1.683374
        LoveDat(1:4,989) = (/ 988.0_RKIND, -5.8708562000_RKIND, 1.682344
        LoveDat(1:4,990) = (/ 989.0_RKIND, -5.8719493000_RKIND, 1.681315
        LoveDat(1:4,991) = (/ 990.0_RKIND, -5.8730391000_RKIND, 1.680286
        LoveDat(1:4,992) = (/ 991.0_RKIND, -5.8741258000_RKIND, 1.679257
        LoveDat(1:4,993) = (/ 992.0_RKIND, -5.8752092000_RKIND, 1.678229
        LoveDat(1:4,994) = (/ 993.0_RKIND, -5.8762894000_RKIND, 1.677202
        LoveDat(1:4,995) = (/ 994.0_RKIND, -5.8773664000_RKIND, 1.676174
        LoveDat(1:4,996) = (/ 995.0_RKIND, -5.8784403000_RKIND, 1.675148
        LoveDat(1:4,997) = (/ 996.0_RKIND, -5.8795109000_RKIND, 1.674121
        LoveDat(1:4,998) = (/ 997.0_RKIND, -5.8805784000_RKIND, 1.673095
        LoveDat(1:4,999) = (/ 998.0_RKIND, -5.8816427000_RKIND, 1.672070
        LoveDat(1:4,1000) = (/ 999.0_RKIND, -5.8827039000_RKIND, 1.67104
        LoveDat(1:4,1001) = (/ 1000.0_RKIND, -5.8837619000_RKIND, 1.6700
        LoveDat(1:4,1002) = (/ 1001.0_RKIND, -5.8848168000_RKIND, 1.6689
        LoveDat(1:4,1003) = (/ 1002.0_RKIND, -5.8858686000_RKIND, 1.6679
        LoveDat(1:4,1004) = (/ 1003.0_RKIND, -5.8869172000_RKIND, 1.6669
        LoveDat(1:4,1005) = (/ 1004.0_RKIND, -5.8879627000_RKIND, 1.6659
        LoveDat(1:4,1006) = (/ 1005.0_RKIND, -5.8890051000_RKIND, 1.6649
        LoveDat(1:4,1007) = (/ 1006.0_RKIND, -5.8900444000_RKIND, 1.6638
        LoveDat(1:4,1008) = (/ 1007.0_RKIND, -5.8910807000_RKIND, 1.6628
        LoveDat(1:4,1009) = (/ 1008.0_RKIND, -5.8921138000_RKIND, 1.6618
        LoveDat(1:4,1010) = (/ 1009.0_RKIND, -5.8931439000_RKIND, 1.6608
        LoveDat(1:4,1011) = (/ 1010.0_RKIND, -5.8941708000_RKIND, 1.6598
        LoveDat(1:4,1012) = (/ 1011.0_RKIND, -5.8951948000_RKIND, 1.6587
        LoveDat(1:4,1013) = (/ 1012.0_RKIND, -5.8962156000_RKIND, 1.6577
        LoveDat(1:4,1014) = (/ 1013.0_RKIND, -5.8972335000_RKIND, 1.6567
        LoveDat(1:4,1015) = (/ 1014.0_RKIND, -5.8982483000_RKIND, 1.6557
        LoveDat(1:4,1016) = (/ 1015.0_RKIND, -5.8992600000_RKIND, 1.6547
        LoveDat(1:4,1017) = (/ 1016.0_RKIND, -5.9002688000_RKIND, 1.6536
        LoveDat(1:4,1018) = (/ 1017.0_RKIND, -5.9012745000_RKIND, 1.6526
        LoveDat(1:4,1019) = (/ 1018.0_RKIND, -5.9022772000_RKIND, 1.6516
        LoveDat(1:4,1020) = (/ 1019.0_RKIND, -5.9032769000_RKIND, 1.6506
        LoveDat(1:4,1021) = (/ 1020.0_RKIND, -5.9042737000_RKIND, 1.6496
        LoveDat(1:4,1022) = (/ 1021.0_RKIND, -5.9052674000_RKIND, 1.6486
        LoveDat(1:4,1023) = (/ 1022.0_RKIND, -5.9062582000_RKIND, 1.6475
        LoveDat(1:4,1024) = (/ 1023.0_RKIND, -5.9072460000_RKIND, 1.6465
        LoveDat(1:4,1025) = (/ 1024.0_RKIND, -5.9082308000_RKIND, 1.6455
        LoveDat(1:4,1026) = (/ 1025.0_RKIND, -5.9092127000_RKIND, 1.6445
        LoveDat(1:4,1027) = (/ 1026.0_RKIND, -5.9101917000_RKIND, 1.6435
        LoveDat(1:4,1028) = (/ 1027.0_RKIND, -5.9111677000_RKIND, 1.6425
        LoveDat(1:4,1029) = (/ 1028.0_RKIND, -5.9121408000_RKIND, 1.6415
        LoveDat(1:4,1030) = (/ 1029.0_RKIND, -5.9131109000_RKIND, 1.6405
        LoveDat(1:4,1031) = (/ 1030.0_RKIND, -5.9140782000_RKIND, 1.6394
        LoveDat(1:4,1032) = (/ 1031.0_RKIND, -5.9150425000_RKIND, 1.6384
        LoveDat(1:4,1033) = (/ 1032.0_RKIND, -5.9160039000_RKIND, 1.6374
        LoveDat(1:4,1034) = (/ 1033.0_RKIND, -5.9169625000_RKIND, 1.6364
        LoveDat(1:4,1035) = (/ 1034.0_RKIND, -5.9179181000_RKIND, 1.6354
        LoveDat(1:4,1036) = (/ 1035.0_RKIND, -5.9188709000_RKIND, 1.6344
        LoveDat(1:4,1037) = (/ 1036.0_RKIND, -5.9198208000_RKIND, 1.6334
        LoveDat(1:4,1038) = (/ 1037.0_RKIND, -5.9207678000_RKIND, 1.6324
        LoveDat(1:4,1039) = (/ 1038.0_RKIND, -5.9217120000_RKIND, 1.6314
        LoveDat(1:4,1040) = (/ 1039.0_RKIND, -5.9226533000_RKIND, 1.6304
        LoveDat(1:4,1041) = (/ 1040.0_RKIND, -5.9235918000_RKIND, 1.6294
        LoveDat(1:4,1042) = (/ 1041.0_RKIND, -5.9245275000_RKIND, 1.6284
        LoveDat(1:4,1043) = (/ 1042.0_RKIND, -5.9254603000_RKIND, 1.6274
        LoveDat(1:4,1044) = (/ 1043.0_RKIND, -5.9263904000_RKIND, 1.6264
        LoveDat(1:4,1045) = (/ 1044.0_RKIND, -5.9273176000_RKIND, 1.6254
        LoveDat(1:4,1046) = (/ 1045.0_RKIND, -5.9282420000_RKIND, 1.6243
        LoveDat(1:4,1047) = (/ 1046.0_RKIND, -5.9291636000_RKIND, 1.6233
        LoveDat(1:4,1048) = (/ 1047.0_RKIND, -5.9300824000_RKIND, 1.6223
        LoveDat(1:4,1049) = (/ 1048.0_RKIND, -5.9309984000_RKIND, 1.6213
        LoveDat(1:4,1050) = (/ 1049.0_RKIND, -5.9319117000_RKIND, 1.6203
        LoveDat(1:4,1051) = (/ 1050.0_RKIND, -5.9328222000_RKIND, 1.6193
        LoveDat(1:4,1052) = (/ 1051.0_RKIND, -5.9337299000_RKIND, 1.6183
        LoveDat(1:4,1053) = (/ 1052.0_RKIND, -5.9346349000_RKIND, 1.6173
        LoveDat(1:4,1054) = (/ 1053.0_RKIND, -5.9355371000_RKIND, 1.6163
        LoveDat(1:4,1055) = (/ 1054.0_RKIND, -5.9364366000_RKIND, 1.6153
        LoveDat(1:4,1056) = (/ 1055.0_RKIND, -5.9373334000_RKIND, 1.6143
        LoveDat(1:4,1057) = (/ 1056.0_RKIND, -5.9382274000_RKIND, 1.6133
        LoveDat(1:4,1058) = (/ 1057.0_RKIND, -5.9391187000_RKIND, 1.6123
        LoveDat(1:4,1059) = (/ 1058.0_RKIND, -5.9400074000_RKIND, 1.6114
        LoveDat(1:4,1060) = (/ 1059.0_RKIND, -5.9408933000_RKIND, 1.6104
        LoveDat(1:4,1061) = (/ 1060.0_RKIND, -5.9417765000_RKIND, 1.6094
        LoveDat(1:4,1062) = (/ 1061.0_RKIND, -5.9426570000_RKIND, 1.6084
        LoveDat(1:4,1063) = (/ 1062.0_RKIND, -5.9435349000_RKIND, 1.6074
        LoveDat(1:4,1064) = (/ 1063.0_RKIND, -5.9444100000_RKIND, 1.6064
        LoveDat(1:4,1065) = (/ 1064.0_RKIND, -5.9452825000_RKIND, 1.6054
        LoveDat(1:4,1066) = (/ 1065.0_RKIND, -5.9461524000_RKIND, 1.6044
        LoveDat(1:4,1067) = (/ 1066.0_RKIND, -5.9470196000_RKIND, 1.6034
        LoveDat(1:4,1068) = (/ 1067.0_RKIND, -5.9478841000_RKIND, 1.6024
        LoveDat(1:4,1069) = (/ 1068.0_RKIND, -5.9487460000_RKIND, 1.6014
        LoveDat(1:4,1070) = (/ 1069.0_RKIND, -5.9496053000_RKIND, 1.6004
        LoveDat(1:4,1071) = (/ 1070.0_RKIND, -5.9504619000_RKIND, 1.5994
        LoveDat(1:4,1072) = (/ 1071.0_RKIND, -5.9513160000_RKIND, 1.5984
        LoveDat(1:4,1073) = (/ 1072.0_RKIND, -5.9521674000_RKIND, 1.5975
        LoveDat(1:4,1074) = (/ 1073.0_RKIND, -5.9530162000_RKIND, 1.5965
        LoveDat(1:4,1075) = (/ 1074.0_RKIND, -5.9538624000_RKIND, 1.5955
        LoveDat(1:4,1076) = (/ 1075.0_RKIND, -5.9547061000_RKIND, 1.5945
        LoveDat(1:4,1077) = (/ 1076.0_RKIND, -5.9555471000_RKIND, 1.5935
        LoveDat(1:4,1078) = (/ 1077.0_RKIND, -5.9563856000_RKIND, 1.5925
        LoveDat(1:4,1079) = (/ 1078.0_RKIND, -5.9572215000_RKIND, 1.5915
        LoveDat(1:4,1080) = (/ 1079.0_RKIND, -5.9580548000_RKIND, 1.5905
        LoveDat(1:4,1081) = (/ 1080.0_RKIND, -5.9588856000_RKIND, 1.5896
        LoveDat(1:4,1082) = (/ 1081.0_RKIND, -5.9597138000_RKIND, 1.5886
        LoveDat(1:4,1083) = (/ 1082.0_RKIND, -5.9605395000_RKIND, 1.5876
        LoveDat(1:4,1084) = (/ 1083.0_RKIND, -5.9613627000_RKIND, 1.5866
        LoveDat(1:4,1085) = (/ 1084.0_RKIND, -5.9621833000_RKIND, 1.5856
        LoveDat(1:4,1086) = (/ 1085.0_RKIND, -5.9630014000_RKIND, 1.5846
        LoveDat(1:4,1087) = (/ 1086.0_RKIND, -5.9638170000_RKIND, 1.5837
        LoveDat(1:4,1088) = (/ 1087.0_RKIND, -5.9646301000_RKIND, 1.5827
        LoveDat(1:4,1089) = (/ 1088.0_RKIND, -5.9654407000_RKIND, 1.5817
        LoveDat(1:4,1090) = (/ 1089.0_RKIND, -5.9662488000_RKIND, 1.5807
        LoveDat(1:4,1091) = (/ 1090.0_RKIND, -5.9670544000_RKIND, 1.5797
        LoveDat(1:4,1092) = (/ 1091.0_RKIND, -5.9678575000_RKIND, 1.5788
        LoveDat(1:4,1093) = (/ 1092.0_RKIND, -5.9686582000_RKIND, 1.5778
        LoveDat(1:4,1094) = (/ 1093.0_RKIND, -5.9694563000_RKIND, 1.5768
        LoveDat(1:4,1095) = (/ 1094.0_RKIND, -5.9702521000_RKIND, 1.5758
        LoveDat(1:4,1096) = (/ 1095.0_RKIND, -5.9710453000_RKIND, 1.5748
        LoveDat(1:4,1097) = (/ 1096.0_RKIND, -5.9718361000_RKIND, 1.5739
        LoveDat(1:4,1098) = (/ 1097.0_RKIND, -5.9726245000_RKIND, 1.5729
        LoveDat(1:4,1099) = (/ 1098.0_RKIND, -5.9734105000_RKIND, 1.5719
        LoveDat(1:4,1100) = (/ 1099.0_RKIND, -5.9741940000_RKIND, 1.5709
        LoveDat(1:4,1101) = (/ 1100.0_RKIND, -5.9749751000_RKIND, 1.5700
        LoveDat(1:4,1102) = (/ 1101.0_RKIND, -5.9757538000_RKIND, 1.5690
        LoveDat(1:4,1103) = (/ 1102.0_RKIND, -5.9765300000_RKIND, 1.5680
        LoveDat(1:4,1104) = (/ 1103.0_RKIND, -5.9773039000_RKIND, 1.5670
        LoveDat(1:4,1105) = (/ 1104.0_RKIND, -5.9780754000_RKIND, 1.5661
        LoveDat(1:4,1106) = (/ 1105.0_RKIND, -5.9788445000_RKIND, 1.5651
        LoveDat(1:4,1107) = (/ 1106.0_RKIND, -5.9796112000_RKIND, 1.5641
        LoveDat(1:4,1108) = (/ 1107.0_RKIND, -5.9803755000_RKIND, 1.5632
        LoveDat(1:4,1109) = (/ 1108.0_RKIND, -5.9811375000_RKIND, 1.5622
        LoveDat(1:4,1110) = (/ 1109.0_RKIND, -5.9818971000_RKIND, 1.5612
        LoveDat(1:4,1111) = (/ 1110.0_RKIND, -5.9826543000_RKIND, 1.5602
        LoveDat(1:4,1112) = (/ 1111.0_RKIND, -5.9834092000_RKIND, 1.5593
        LoveDat(1:4,1113) = (/ 1112.0_RKIND, -5.9841618000_RKIND, 1.5583
        LoveDat(1:4,1114) = (/ 1113.0_RKIND, -5.9849120000_RKIND, 1.5573
        LoveDat(1:4,1115) = (/ 1114.0_RKIND, -5.9856599000_RKIND, 1.5564
        LoveDat(1:4,1116) = (/ 1115.0_RKIND, -5.9864054000_RKIND, 1.5554
        LoveDat(1:4,1117) = (/ 1116.0_RKIND, -5.9871487000_RKIND, 1.5544
        LoveDat(1:4,1118) = (/ 1117.0_RKIND, -5.9878896000_RKIND, 1.5535
        LoveDat(1:4,1119) = (/ 1118.0_RKIND, -5.9886282000_RKIND, 1.5525
        LoveDat(1:4,1120) = (/ 1119.0_RKIND, -5.9893646000_RKIND, 1.5516
        LoveDat(1:4,1121) = (/ 1120.0_RKIND, -5.9900986000_RKIND, 1.5506
        LoveDat(1:4,1122) = (/ 1121.0_RKIND, -5.9908304000_RKIND, 1.5496
        LoveDat(1:4,1123) = (/ 1122.0_RKIND, -5.9915599000_RKIND, 1.5487
        LoveDat(1:4,1124) = (/ 1123.0_RKIND, -5.9922871000_RKIND, 1.5477
        LoveDat(1:4,1125) = (/ 1124.0_RKIND, -5.9930120000_RKIND, 1.5467
        LoveDat(1:4,1126) = (/ 1125.0_RKIND, -5.9937347000_RKIND, 1.5458
        LoveDat(1:4,1127) = (/ 1126.0_RKIND, -5.9944551000_RKIND, 1.5448
        LoveDat(1:4,1128) = (/ 1127.0_RKIND, -5.9951733000_RKIND, 1.5439
        LoveDat(1:4,1129) = (/ 1128.0_RKIND, -5.9958892000_RKIND, 1.5429
        LoveDat(1:4,1130) = (/ 1129.0_RKIND, -5.9966029000_RKIND, 1.5419
        LoveDat(1:4,1131) = (/ 1130.0_RKIND, -5.9973144000_RKIND, 1.5410
        LoveDat(1:4,1132) = (/ 1131.0_RKIND, -5.9980236000_RKIND, 1.5400
        LoveDat(1:4,1133) = (/ 1132.0_RKIND, -5.9987307000_RKIND, 1.5391
        LoveDat(1:4,1134) = (/ 1133.0_RKIND, -5.9994355000_RKIND, 1.5381
        LoveDat(1:4,1135) = (/ 1134.0_RKIND, -6.0001381000_RKIND, 1.5372
        LoveDat(1:4,1136) = (/ 1135.0_RKIND, -6.0008385000_RKIND, 1.5362
        LoveDat(1:4,1137) = (/ 1136.0_RKIND, -6.0015367000_RKIND, 1.5353
        LoveDat(1:4,1138) = (/ 1137.0_RKIND, -6.0022328000_RKIND, 1.5343
        LoveDat(1:4,1139) = (/ 1138.0_RKIND, -6.0029266000_RKIND, 1.5334
        LoveDat(1:4,1140) = (/ 1139.0_RKIND, -6.0036183000_RKIND, 1.5324
        LoveDat(1:4,1141) = (/ 1140.0_RKIND, -6.0043078000_RKIND, 1.5314
        LoveDat(1:4,1142) = (/ 1141.0_RKIND, -6.0049952000_RKIND, 1.5305
        LoveDat(1:4,1143) = (/ 1142.0_RKIND, -6.0056804000_RKIND, 1.5295
        LoveDat(1:4,1144) = (/ 1143.0_RKIND, -6.0063635000_RKIND, 1.5286
        LoveDat(1:4,1145) = (/ 1144.0_RKIND, -6.0070444000_RKIND, 1.5276
        LoveDat(1:4,1146) = (/ 1145.0_RKIND, -6.0077231000_RKIND, 1.5267
        LoveDat(1:4,1147) = (/ 1146.0_RKIND, -6.0083998000_RKIND, 1.5258
        LoveDat(1:4,1148) = (/ 1147.0_RKIND, -6.0090743000_RKIND, 1.5248
        LoveDat(1:4,1149) = (/ 1148.0_RKIND, -6.0097467000_RKIND, 1.5239
        LoveDat(1:4,1150) = (/ 1149.0_RKIND, -6.0104170000_RKIND, 1.5229
        LoveDat(1:4,1151) = (/ 1150.0_RKIND, -6.0110851000_RKIND, 1.5220
        LoveDat(1:4,1152) = (/ 1151.0_RKIND, -6.0117512000_RKIND, 1.5210
        LoveDat(1:4,1153) = (/ 1152.0_RKIND, -6.0124152000_RKIND, 1.5201
        LoveDat(1:4,1154) = (/ 1153.0_RKIND, -6.0130771000_RKIND, 1.5191
        LoveDat(1:4,1155) = (/ 1154.0_RKIND, -6.0137369000_RKIND, 1.5182
        LoveDat(1:4,1156) = (/ 1155.0_RKIND, -6.0143946000_RKIND, 1.5172
        LoveDat(1:4,1157) = (/ 1156.0_RKIND, -6.0150502000_RKIND, 1.5163
        LoveDat(1:4,1158) = (/ 1157.0_RKIND, -6.0157038000_RKIND, 1.5154
        LoveDat(1:4,1159) = (/ 1158.0_RKIND, -6.0163553000_RKIND, 1.5144
        LoveDat(1:4,1160) = (/ 1159.0_RKIND, -6.0170048000_RKIND, 1.5135
        LoveDat(1:4,1161) = (/ 1160.0_RKIND, -6.0176522000_RKIND, 1.5125
        LoveDat(1:4,1162) = (/ 1161.0_RKIND, -6.0182976000_RKIND, 1.5116
        LoveDat(1:4,1163) = (/ 1162.0_RKIND, -6.0189409000_RKIND, 1.5107
        LoveDat(1:4,1164) = (/ 1163.0_RKIND, -6.0195822000_RKIND, 1.5097
        LoveDat(1:4,1165) = (/ 1164.0_RKIND, -6.0202215000_RKIND, 1.5088
        LoveDat(1:4,1166) = (/ 1165.0_RKIND, -6.0208588000_RKIND, 1.5079
        LoveDat(1:4,1167) = (/ 1166.0_RKIND, -6.0214940000_RKIND, 1.5069
        LoveDat(1:4,1168) = (/ 1167.0_RKIND, -6.0221273000_RKIND, 1.5060
        LoveDat(1:4,1169) = (/ 1168.0_RKIND, -6.0227585000_RKIND, 1.5050
        LoveDat(1:4,1170) = (/ 1169.0_RKIND, -6.0233877000_RKIND, 1.5041
        LoveDat(1:4,1171) = (/ 1170.0_RKIND, -6.0240150000_RKIND, 1.5032
        LoveDat(1:4,1172) = (/ 1171.0_RKIND, -6.0246402000_RKIND, 1.5022
        LoveDat(1:4,1173) = (/ 1172.0_RKIND, -6.0252635000_RKIND, 1.5013
        LoveDat(1:4,1174) = (/ 1173.0_RKIND, -6.0258848000_RKIND, 1.5004
        LoveDat(1:4,1175) = (/ 1174.0_RKIND, -6.0265042000_RKIND, 1.4994
        LoveDat(1:4,1176) = (/ 1175.0_RKIND, -6.0271215000_RKIND, 1.4985
        LoveDat(1:4,1177) = (/ 1176.0_RKIND, -6.0277369000_RKIND, 1.4976
        LoveDat(1:4,1178) = (/ 1177.0_RKIND, -6.0283504000_RKIND, 1.4967
        LoveDat(1:4,1179) = (/ 1178.0_RKIND, -6.0289619000_RKIND, 1.4957
        LoveDat(1:4,1180) = (/ 1179.0_RKIND, -6.0295715000_RKIND, 1.4948
        LoveDat(1:4,1181) = (/ 1180.0_RKIND, -6.0301791000_RKIND, 1.4939
        LoveDat(1:4,1182) = (/ 1181.0_RKIND, -6.0307848000_RKIND, 1.4929
        LoveDat(1:4,1183) = (/ 1182.0_RKIND, -6.0313886000_RKIND, 1.4920
        LoveDat(1:4,1184) = (/ 1183.0_RKIND, -6.0319905000_RKIND, 1.4911
        LoveDat(1:4,1185) = (/ 1184.0_RKIND, -6.0325904000_RKIND, 1.4902
        LoveDat(1:4,1186) = (/ 1185.0_RKIND, -6.0331885000_RKIND, 1.4892
        LoveDat(1:4,1187) = (/ 1186.0_RKIND, -6.0337846000_RKIND, 1.4883
        LoveDat(1:4,1188) = (/ 1187.0_RKIND, -6.0343789000_RKIND, 1.4874
        LoveDat(1:4,1189) = (/ 1188.0_RKIND, -6.0349712000_RKIND, 1.4865
        LoveDat(1:4,1190) = (/ 1189.0_RKIND, -6.0355617000_RKIND, 1.4856
        LoveDat(1:4,1191) = (/ 1190.0_RKIND, -6.0361503000_RKIND, 1.4846
        LoveDat(1:4,1192) = (/ 1191.0_RKIND, -6.0367370000_RKIND, 1.4837
        LoveDat(1:4,1193) = (/ 1192.0_RKIND, -6.0373218000_RKIND, 1.4828
        LoveDat(1:4,1194) = (/ 1193.0_RKIND, -6.0379048000_RKIND, 1.4819
        LoveDat(1:4,1195) = (/ 1194.0_RKIND, -6.0384859000_RKIND, 1.4809
        LoveDat(1:4,1196) = (/ 1195.0_RKIND, -6.0390651000_RKIND, 1.4800
        LoveDat(1:4,1197) = (/ 1196.0_RKIND, -6.0396426000_RKIND, 1.4791
        LoveDat(1:4,1198) = (/ 1197.0_RKIND, -6.0402181000_RKIND, 1.4782
        LoveDat(1:4,1199) = (/ 1198.0_RKIND, -6.0407919000_RKIND, 1.4773
        LoveDat(1:4,1200) = (/ 1199.0_RKIND, -6.0413638000_RKIND, 1.4764
        LoveDat(1:4,1201) = (/ 1200.0_RKIND, -6.0419338000_RKIND, 1.4754
        LoveDat(1:4,1202) = (/ 1201.0_RKIND, -6.0425021000_RKIND, 1.4745
        LoveDat(1:4,1203) = (/ 1202.0_RKIND, -6.0430685000_RKIND, 1.4736
        LoveDat(1:4,1204) = (/ 1203.0_RKIND, -6.0436331000_RKIND, 1.4727
        LoveDat(1:4,1205) = (/ 1204.0_RKIND, -6.0441959000_RKIND, 1.4718
        LoveDat(1:4,1206) = (/ 1205.0_RKIND, -6.0447570000_RKIND, 1.4709
        LoveDat(1:4,1207) = (/ 1206.0_RKIND, -6.0453162000_RKIND, 1.4700
        LoveDat(1:4,1208) = (/ 1207.0_RKIND, -6.0458736000_RKIND, 1.4691
        LoveDat(1:4,1209) = (/ 1208.0_RKIND, -6.0464292000_RKIND, 1.4681
        LoveDat(1:4,1210) = (/ 1209.0_RKIND, -6.0469831000_RKIND, 1.4672
        LoveDat(1:4,1211) = (/ 1210.0_RKIND, -6.0475352000_RKIND, 1.4663
        LoveDat(1:4,1212) = (/ 1211.0_RKIND, -6.0480855000_RKIND, 1.4654
        LoveDat(1:4,1213) = (/ 1212.0_RKIND, -6.0486341000_RKIND, 1.4645
        LoveDat(1:4,1214) = (/ 1213.0_RKIND, -6.0491809000_RKIND, 1.4636
        LoveDat(1:4,1215) = (/ 1214.0_RKIND, -6.0497259000_RKIND, 1.4627
        LoveDat(1:4,1216) = (/ 1215.0_RKIND, -6.0502692000_RKIND, 1.4618
        LoveDat(1:4,1217) = (/ 1216.0_RKIND, -6.0508107000_RKIND, 1.4609
        LoveDat(1:4,1218) = (/ 1217.0_RKIND, -6.0513505000_RKIND, 1.4600
        LoveDat(1:4,1219) = (/ 1218.0_RKIND, -6.0518886000_RKIND, 1.4591
        LoveDat(1:4,1220) = (/ 1219.0_RKIND, -6.0524250000_RKIND, 1.4582
        LoveDat(1:4,1221) = (/ 1220.0_RKIND, -6.0529596000_RKIND, 1.4573
        LoveDat(1:4,1222) = (/ 1221.0_RKIND, -6.0534925000_RKIND, 1.4564
        LoveDat(1:4,1223) = (/ 1222.0_RKIND, -6.0540237000_RKIND, 1.4555
        LoveDat(1:4,1224) = (/ 1223.0_RKIND, -6.0545531000_RKIND, 1.4546
        LoveDat(1:4,1225) = (/ 1224.0_RKIND, -6.0550809000_RKIND, 1.4537
        LoveDat(1:4,1226) = (/ 1225.0_RKIND, -6.0556070000_RKIND, 1.4528
        LoveDat(1:4,1227) = (/ 1226.0_RKIND, -6.0561314000_RKIND, 1.4519
        LoveDat(1:4,1228) = (/ 1227.0_RKIND, -6.0566541000_RKIND, 1.4510
        LoveDat(1:4,1229) = (/ 1228.0_RKIND, -6.0571751000_RKIND, 1.4501
        LoveDat(1:4,1230) = (/ 1229.0_RKIND, -6.0576944000_RKIND, 1.4492
        LoveDat(1:4,1231) = (/ 1230.0_RKIND, -6.0582120000_RKIND, 1.4483
        LoveDat(1:4,1232) = (/ 1231.0_RKIND, -6.0587280000_RKIND, 1.4474
        LoveDat(1:4,1233) = (/ 1232.0_RKIND, -6.0592424000_RKIND, 1.4465
        LoveDat(1:4,1234) = (/ 1233.0_RKIND, -6.0597550000_RKIND, 1.4456
        LoveDat(1:4,1235) = (/ 1234.0_RKIND, -6.0602660000_RKIND, 1.4447
        LoveDat(1:4,1236) = (/ 1235.0_RKIND, -6.0607754000_RKIND, 1.4438
        LoveDat(1:4,1237) = (/ 1236.0_RKIND, -6.0612831000_RKIND, 1.4429
        LoveDat(1:4,1238) = (/ 1237.0_RKIND, -6.0617892000_RKIND, 1.4420
        LoveDat(1:4,1239) = (/ 1238.0_RKIND, -6.0622936000_RKIND, 1.4411
        LoveDat(1:4,1240) = (/ 1239.0_RKIND, -6.0627964000_RKIND, 1.4402
        LoveDat(1:4,1241) = (/ 1240.0_RKIND, -6.0632976000_RKIND, 1.4394
        LoveDat(1:4,1242) = (/ 1241.0_RKIND, -6.0637972000_RKIND, 1.4385
        LoveDat(1:4,1243) = (/ 1242.0_RKIND, -6.0642951000_RKIND, 1.4376
        LoveDat(1:4,1244) = (/ 1243.0_RKIND, -6.0647914000_RKIND, 1.4367
        LoveDat(1:4,1245) = (/ 1244.0_RKIND, -6.0652862000_RKIND, 1.4358
        LoveDat(1:4,1246) = (/ 1245.0_RKIND, -6.0657793000_RKIND, 1.4349
        LoveDat(1:4,1247) = (/ 1246.0_RKIND, -6.0662708000_RKIND, 1.4340
        LoveDat(1:4,1248) = (/ 1247.0_RKIND, -6.0667608000_RKIND, 1.4331
        LoveDat(1:4,1249) = (/ 1248.0_RKIND, -6.0672491000_RKIND, 1.4323
        LoveDat(1:4,1250) = (/ 1249.0_RKIND, -6.0677359000_RKIND, 1.4314
        LoveDat(1:4,1251) = (/ 1250.0_RKIND, -6.0682211000_RKIND, 1.4305
        LoveDat(1:4,1252) = (/ 1251.0_RKIND, -6.0687047000_RKIND, 1.4296
        LoveDat(1:4,1253) = (/ 1252.0_RKIND, -6.0691867000_RKIND, 1.4287
        LoveDat(1:4,1254) = (/ 1253.0_RKIND, -6.0696672000_RKIND, 1.4278
        LoveDat(1:4,1255) = (/ 1254.0_RKIND, -6.0701462000_RKIND, 1.4270
        LoveDat(1:4,1256) = (/ 1255.0_RKIND, -6.0706235000_RKIND, 1.4261
        LoveDat(1:4,1257) = (/ 1256.0_RKIND, -6.0710993000_RKIND, 1.4252
        LoveDat(1:4,1258) = (/ 1257.0_RKIND, -6.0715736000_RKIND, 1.4243
        LoveDat(1:4,1259) = (/ 1258.0_RKIND, -6.0720464000_RKIND, 1.4234
        LoveDat(1:4,1260) = (/ 1259.0_RKIND, -6.0725175000_RKIND, 1.4226
        LoveDat(1:4,1261) = (/ 1260.0_RKIND, -6.0729872000_RKIND, 1.4217
        LoveDat(1:4,1262) = (/ 1261.0_RKIND, -6.0734554000_RKIND, 1.4208
        LoveDat(1:4,1263) = (/ 1262.0_RKIND, -6.0739220000_RKIND, 1.4199
        LoveDat(1:4,1264) = (/ 1263.0_RKIND, -6.0743871000_RKIND, 1.4191
        LoveDat(1:4,1265) = (/ 1264.0_RKIND, -6.0748507000_RKIND, 1.4182
        LoveDat(1:4,1266) = (/ 1265.0_RKIND, -6.0753127000_RKIND, 1.4173
        LoveDat(1:4,1267) = (/ 1266.0_RKIND, -6.0757733000_RKIND, 1.4164
        LoveDat(1:4,1268) = (/ 1267.0_RKIND, -6.0762324000_RKIND, 1.4156
        LoveDat(1:4,1269) = (/ 1268.0_RKIND, -6.0766899000_RKIND, 1.4147
        LoveDat(1:4,1270) = (/ 1269.0_RKIND, -6.0771460000_RKIND, 1.4138
        LoveDat(1:4,1271) = (/ 1270.0_RKIND, -6.0776006000_RKIND, 1.4130
        LoveDat(1:4,1272) = (/ 1271.0_RKIND, -6.0780537000_RKIND, 1.4121
        LoveDat(1:4,1273) = (/ 1272.0_RKIND, -6.0785054000_RKIND, 1.4112
        LoveDat(1:4,1274) = (/ 1273.0_RKIND, -6.0789555000_RKIND, 1.4103
        LoveDat(1:4,1275) = (/ 1274.0_RKIND, -6.0794042000_RKIND, 1.4095
        LoveDat(1:4,1276) = (/ 1275.0_RKIND, -6.0798515000_RKIND, 1.4086
        LoveDat(1:4,1277) = (/ 1276.0_RKIND, -6.0802972000_RKIND, 1.4077
        LoveDat(1:4,1278) = (/ 1277.0_RKIND, -6.0807415000_RKIND, 1.4069
        LoveDat(1:4,1279) = (/ 1278.0_RKIND, -6.0811844000_RKIND, 1.4060
        LoveDat(1:4,1280) = (/ 1279.0_RKIND, -6.0816258000_RKIND, 1.4051
        LoveDat(1:4,1281) = (/ 1280.0_RKIND, -6.0820658000_RKIND, 1.4043
        LoveDat(1:4,1282) = (/ 1281.0_RKIND, -6.0825043000_RKIND, 1.4034
        LoveDat(1:4,1283) = (/ 1282.0_RKIND, -6.0829414000_RKIND, 1.4026
        LoveDat(1:4,1284) = (/ 1283.0_RKIND, -6.0833771000_RKIND, 1.4017
        LoveDat(1:4,1285) = (/ 1284.0_RKIND, -6.0838114000_RKIND, 1.4008
        LoveDat(1:4,1286) = (/ 1285.0_RKIND, -6.0842442000_RKIND, 1.4000
        LoveDat(1:4,1287) = (/ 1286.0_RKIND, -6.0846756000_RKIND, 1.3991
        LoveDat(1:4,1288) = (/ 1287.0_RKIND, -6.0851056000_RKIND, 1.3983
        LoveDat(1:4,1289) = (/ 1288.0_RKIND, -6.0855342000_RKIND, 1.3974
        LoveDat(1:4,1290) = (/ 1289.0_RKIND, -6.0859614000_RKIND, 1.3965
        LoveDat(1:4,1291) = (/ 1290.0_RKIND, -6.0863871000_RKIND, 1.3957
        LoveDat(1:4,1292) = (/ 1291.0_RKIND, -6.0868115000_RKIND, 1.3948
        LoveDat(1:4,1293) = (/ 1292.0_RKIND, -6.0872345000_RKIND, 1.3940
        LoveDat(1:4,1294) = (/ 1293.0_RKIND, -6.0876561000_RKIND, 1.3931
        LoveDat(1:4,1295) = (/ 1294.0_RKIND, -6.0880764000_RKIND, 1.3923
        LoveDat(1:4,1296) = (/ 1295.0_RKIND, -6.0884952000_RKIND, 1.3914
        LoveDat(1:4,1297) = (/ 1296.0_RKIND, -6.0889127000_RKIND, 1.3906
        LoveDat(1:4,1298) = (/ 1297.0_RKIND, -6.0893288000_RKIND, 1.3897
        LoveDat(1:4,1299) = (/ 1298.0_RKIND, -6.0897435000_RKIND, 1.3888
        LoveDat(1:4,1300) = (/ 1299.0_RKIND, -6.0901569000_RKIND, 1.3880
        LoveDat(1:4,1301) = (/ 1300.0_RKIND, -6.0905689000_RKIND, 1.3871
        LoveDat(1:4,1302) = (/ 1301.0_RKIND, -6.0909796000_RKIND, 1.3863
        LoveDat(1:4,1303) = (/ 1302.0_RKIND, -6.0913889000_RKIND, 1.3854
        LoveDat(1:4,1304) = (/ 1303.0_RKIND, -6.0917969000_RKIND, 1.3846
        LoveDat(1:4,1305) = (/ 1304.0_RKIND, -6.0922035000_RKIND, 1.3837
        LoveDat(1:4,1306) = (/ 1305.0_RKIND, -6.0926088000_RKIND, 1.3829
        LoveDat(1:4,1307) = (/ 1306.0_RKIND, -6.0930127000_RKIND, 1.3821
        LoveDat(1:4,1308) = (/ 1307.0_RKIND, -6.0934154000_RKIND, 1.3812
        LoveDat(1:4,1309) = (/ 1308.0_RKIND, -6.0938167000_RKIND, 1.3804
        LoveDat(1:4,1310) = (/ 1309.0_RKIND, -6.0942166000_RKIND, 1.3795
        LoveDat(1:4,1311) = (/ 1310.0_RKIND, -6.0946153000_RKIND, 1.3787
        LoveDat(1:4,1312) = (/ 1311.0_RKIND, -6.0950127000_RKIND, 1.3778
        LoveDat(1:4,1313) = (/ 1312.0_RKIND, -6.0954087000_RKIND, 1.3770
        LoveDat(1:4,1314) = (/ 1313.0_RKIND, -6.0958034000_RKIND, 1.3761
        LoveDat(1:4,1315) = (/ 1314.0_RKIND, -6.0961969000_RKIND, 1.3753
        LoveDat(1:4,1316) = (/ 1315.0_RKIND, -6.0965890000_RKIND, 1.3745
        LoveDat(1:4,1317) = (/ 1316.0_RKIND, -6.0969798000_RKIND, 1.3736
        LoveDat(1:4,1318) = (/ 1317.0_RKIND, -6.0973694000_RKIND, 1.3728
        LoveDat(1:4,1319) = (/ 1318.0_RKIND, -6.0977577000_RKIND, 1.3719
        LoveDat(1:4,1320) = (/ 1319.0_RKIND, -6.0981446000_RKIND, 1.3711
        LoveDat(1:4,1321) = (/ 1320.0_RKIND, -6.0985303000_RKIND, 1.3703
        LoveDat(1:4,1322) = (/ 1321.0_RKIND, -6.0989148000_RKIND, 1.3694
        LoveDat(1:4,1323) = (/ 1322.0_RKIND, -6.0992979000_RKIND, 1.3686
        LoveDat(1:4,1324) = (/ 1323.0_RKIND, -6.0996798000_RKIND, 1.3678
        LoveDat(1:4,1325) = (/ 1324.0_RKIND, -6.1000605000_RKIND, 1.3669
        LoveDat(1:4,1326) = (/ 1325.0_RKIND, -6.1004399000_RKIND, 1.3661
        LoveDat(1:4,1327) = (/ 1326.0_RKIND, -6.1008180000_RKIND, 1.3653
        LoveDat(1:4,1328) = (/ 1327.0_RKIND, -6.1011948000_RKIND, 1.3644
        LoveDat(1:4,1329) = (/ 1328.0_RKIND, -6.1015705000_RKIND, 1.3636
        LoveDat(1:4,1330) = (/ 1329.0_RKIND, -6.1019449000_RKIND, 1.3628
        LoveDat(1:4,1331) = (/ 1330.0_RKIND, -6.1023180000_RKIND, 1.3619
        LoveDat(1:4,1332) = (/ 1331.0_RKIND, -6.1026899000_RKIND, 1.3611
        LoveDat(1:4,1333) = (/ 1332.0_RKIND, -6.1030606000_RKIND, 1.3603
        LoveDat(1:4,1334) = (/ 1333.0_RKIND, -6.1034300000_RKIND, 1.3594
        LoveDat(1:4,1335) = (/ 1334.0_RKIND, -6.1037983000_RKIND, 1.3586
        LoveDat(1:4,1336) = (/ 1335.0_RKIND, -6.1041653000_RKIND, 1.3578
        LoveDat(1:4,1337) = (/ 1336.0_RKIND, -6.1045311000_RKIND, 1.3569
        LoveDat(1:4,1338) = (/ 1337.0_RKIND, -6.1048956000_RKIND, 1.3561
        LoveDat(1:4,1339) = (/ 1338.0_RKIND, -6.1052590000_RKIND, 1.3553
        LoveDat(1:4,1340) = (/ 1339.0_RKIND, -6.1056212000_RKIND, 1.3545
        LoveDat(1:4,1341) = (/ 1340.0_RKIND, -6.1059821000_RKIND, 1.3536
        LoveDat(1:4,1342) = (/ 1341.0_RKIND, -6.1063419000_RKIND, 1.3528
        LoveDat(1:4,1343) = (/ 1342.0_RKIND, -6.1067005000_RKIND, 1.3520
        LoveDat(1:4,1344) = (/ 1343.0_RKIND, -6.1070578000_RKIND, 1.3512
        LoveDat(1:4,1345) = (/ 1344.0_RKIND, -6.1074140000_RKIND, 1.3504
        LoveDat(1:4,1346) = (/ 1345.0_RKIND, -6.1077690000_RKIND, 1.3495
        LoveDat(1:4,1347) = (/ 1346.0_RKIND, -6.1081229000_RKIND, 1.3487
        LoveDat(1:4,1348) = (/ 1347.0_RKIND, -6.1084755000_RKIND, 1.3479
        LoveDat(1:4,1349) = (/ 1348.0_RKIND, -6.1088270000_RKIND, 1.3471
        LoveDat(1:4,1350) = (/ 1349.0_RKIND, -6.1091773000_RKIND, 1.3463
        LoveDat(1:4,1351) = (/ 1350.0_RKIND, -6.1095265000_RKIND, 1.3454
        LoveDat(1:4,1352) = (/ 1351.0_RKIND, -6.1098744000_RKIND, 1.3446
        LoveDat(1:4,1353) = (/ 1352.0_RKIND, -6.1102213000_RKIND, 1.3438
        LoveDat(1:4,1354) = (/ 1353.0_RKIND, -6.1105669000_RKIND, 1.3430
        LoveDat(1:4,1355) = (/ 1354.0_RKIND, -6.1109115000_RKIND, 1.3422
        LoveDat(1:4,1356) = (/ 1355.0_RKIND, -6.1112548000_RKIND, 1.3414
        LoveDat(1:4,1357) = (/ 1356.0_RKIND, -6.1115971000_RKIND, 1.3405
        LoveDat(1:4,1358) = (/ 1357.0_RKIND, -6.1119382000_RKIND, 1.3397
        LoveDat(1:4,1359) = (/ 1358.0_RKIND, -6.1122781000_RKIND, 1.3389
        LoveDat(1:4,1360) = (/ 1359.0_RKIND, -6.1126170000_RKIND, 1.3381
        LoveDat(1:4,1361) = (/ 1360.0_RKIND, -6.1129546000_RKIND, 1.3373
        LoveDat(1:4,1362) = (/ 1361.0_RKIND, -6.1132912000_RKIND, 1.3365
        LoveDat(1:4,1363) = (/ 1362.0_RKIND, -6.1136267000_RKIND, 1.3357
        LoveDat(1:4,1364) = (/ 1363.0_RKIND, -6.1139610000_RKIND, 1.3349
        LoveDat(1:4,1365) = (/ 1364.0_RKIND, -6.1142942000_RKIND, 1.3341
        LoveDat(1:4,1366) = (/ 1365.0_RKIND, -6.1146263000_RKIND, 1.3332
        LoveDat(1:4,1367) = (/ 1366.0_RKIND, -6.1149573000_RKIND, 1.3324
        LoveDat(1:4,1368) = (/ 1367.0_RKIND, -6.1152872000_RKIND, 1.3316
        LoveDat(1:4,1369) = (/ 1368.0_RKIND, -6.1156160000_RKIND, 1.3308
        LoveDat(1:4,1370) = (/ 1369.0_RKIND, -6.1159437000_RKIND, 1.3300
        LoveDat(1:4,1371) = (/ 1370.0_RKIND, -6.1162702000_RKIND, 1.3292
        LoveDat(1:4,1372) = (/ 1371.0_RKIND, -6.1165957000_RKIND, 1.3284
        LoveDat(1:4,1373) = (/ 1372.0_RKIND, -6.1169202000_RKIND, 1.3276
        LoveDat(1:4,1374) = (/ 1373.0_RKIND, -6.1172435000_RKIND, 1.3268
        LoveDat(1:4,1375) = (/ 1374.0_RKIND, -6.1175657000_RKIND, 1.3260
        LoveDat(1:4,1376) = (/ 1375.0_RKIND, -6.1178869000_RKIND, 1.3252
        LoveDat(1:4,1377) = (/ 1376.0_RKIND, -6.1182070000_RKIND, 1.3244
        LoveDat(1:4,1378) = (/ 1377.0_RKIND, -6.1185260000_RKIND, 1.3236
        LoveDat(1:4,1379) = (/ 1378.0_RKIND, -6.1188440000_RKIND, 1.3228
        LoveDat(1:4,1380) = (/ 1379.0_RKIND, -6.1191609000_RKIND, 1.3220
        LoveDat(1:4,1381) = (/ 1380.0_RKIND, -6.1194767000_RKIND, 1.3212
        LoveDat(1:4,1382) = (/ 1381.0_RKIND, -6.1197915000_RKIND, 1.3204
        LoveDat(1:4,1383) = (/ 1382.0_RKIND, -6.1201052000_RKIND, 1.3196
        LoveDat(1:4,1384) = (/ 1383.0_RKIND, -6.1204179000_RKIND, 1.3188
        LoveDat(1:4,1385) = (/ 1384.0_RKIND, -6.1207295000_RKIND, 1.3180
        LoveDat(1:4,1386) = (/ 1385.0_RKIND, -6.1210401000_RKIND, 1.3172
        LoveDat(1:4,1387) = (/ 1386.0_RKIND, -6.1213496000_RKIND, 1.3164
        LoveDat(1:4,1388) = (/ 1387.0_RKIND, -6.1216581000_RKIND, 1.3156
        LoveDat(1:4,1389) = (/ 1388.0_RKIND, -6.1219656000_RKIND, 1.3148
        LoveDat(1:4,1390) = (/ 1389.0_RKIND, -6.1222720000_RKIND, 1.3141
        LoveDat(1:4,1391) = (/ 1390.0_RKIND, -6.1225774000_RKIND, 1.3133
        LoveDat(1:4,1392) = (/ 1391.0_RKIND, -6.1228818000_RKIND, 1.3125
        LoveDat(1:4,1393) = (/ 1392.0_RKIND, -6.1231851000_RKIND, 1.3117
        LoveDat(1:4,1394) = (/ 1393.0_RKIND, -6.1234875000_RKIND, 1.3109
        LoveDat(1:4,1395) = (/ 1394.0_RKIND, -6.1237888000_RKIND, 1.3101
        LoveDat(1:4,1396) = (/ 1395.0_RKIND, -6.1240891000_RKIND, 1.3093
        LoveDat(1:4,1397) = (/ 1396.0_RKIND, -6.1243884000_RKIND, 1.3085
        LoveDat(1:4,1398) = (/ 1397.0_RKIND, -6.1246867000_RKIND, 1.3077
        LoveDat(1:4,1399) = (/ 1398.0_RKIND, -6.1249840000_RKIND, 1.3070
        LoveDat(1:4,1400) = (/ 1399.0_RKIND, -6.1252803000_RKIND, 1.3062
        LoveDat(1:4,1401) = (/ 1400.0_RKIND, -6.1255756000_RKIND, 1.3054
        LoveDat(1:4,1402) = (/ 1401.0_RKIND, -6.1258699000_RKIND, 1.3046
        LoveDat(1:4,1403) = (/ 1402.0_RKIND, -6.1261632000_RKIND, 1.3038
        LoveDat(1:4,1404) = (/ 1403.0_RKIND, -6.1264555000_RKIND, 1.3030
        LoveDat(1:4,1405) = (/ 1404.0_RKIND, -6.1267469000_RKIND, 1.3023
        LoveDat(1:4,1406) = (/ 1405.0_RKIND, -6.1270372000_RKIND, 1.3015
        LoveDat(1:4,1407) = (/ 1406.0_RKIND, -6.1273266000_RKIND, 1.3007
        LoveDat(1:4,1408) = (/ 1407.0_RKIND, -6.1276150000_RKIND, 1.2999
        LoveDat(1:4,1409) = (/ 1408.0_RKIND, -6.1279024000_RKIND, 1.2991
        LoveDat(1:4,1410) = (/ 1409.0_RKIND, -6.1281889000_RKIND, 1.2984
        LoveDat(1:4,1411) = (/ 1410.0_RKIND, -6.1284744000_RKIND, 1.2976
        LoveDat(1:4,1412) = (/ 1411.0_RKIND, -6.1287590000_RKIND, 1.2968
        LoveDat(1:4,1413) = (/ 1412.0_RKIND, -6.1290425000_RKIND, 1.2960
        LoveDat(1:4,1414) = (/ 1413.0_RKIND, -6.1293252000_RKIND, 1.2952
        LoveDat(1:4,1415) = (/ 1414.0_RKIND, -6.1296068000_RKIND, 1.2945
        LoveDat(1:4,1416) = (/ 1415.0_RKIND, -6.1298876000_RKIND, 1.2937
        LoveDat(1:4,1417) = (/ 1416.0_RKIND, -6.1301673000_RKIND, 1.2929
        LoveDat(1:4,1418) = (/ 1417.0_RKIND, -6.1304462000_RKIND, 1.2921
        LoveDat(1:4,1419) = (/ 1418.0_RKIND, -6.1307241000_RKIND, 1.2914
        LoveDat(1:4,1420) = (/ 1419.0_RKIND, -6.1310010000_RKIND, 1.2906
        LoveDat(1:4,1421) = (/ 1420.0_RKIND, -6.1312770000_RKIND, 1.2898
        LoveDat(1:4,1422) = (/ 1421.0_RKIND, -6.1315521000_RKIND, 1.2891
        LoveDat(1:4,1423) = (/ 1422.0_RKIND, -6.1318263000_RKIND, 1.2883
        LoveDat(1:4,1424) = (/ 1423.0_RKIND, -6.1320995000_RKIND, 1.2875
        LoveDat(1:4,1425) = (/ 1424.0_RKIND, -6.1323718000_RKIND, 1.2867
        LoveDat(1:4,1426) = (/ 1425.0_RKIND, -6.1326432000_RKIND, 1.2860
        LoveDat(1:4,1427) = (/ 1426.0_RKIND, -6.1329136000_RKIND, 1.2852
        LoveDat(1:4,1428) = (/ 1427.0_RKIND, -6.1331832000_RKIND, 1.2844
        LoveDat(1:4,1429) = (/ 1428.0_RKIND, -6.1334518000_RKIND, 1.2837
        LoveDat(1:4,1430) = (/ 1429.0_RKIND, -6.1337196000_RKIND, 1.2829
        LoveDat(1:4,1431) = (/ 1430.0_RKIND, -6.1339864000_RKIND, 1.2821
        LoveDat(1:4,1432) = (/ 1431.0_RKIND, -6.1342523000_RKIND, 1.2814
        LoveDat(1:4,1433) = (/ 1432.0_RKIND, -6.1345173000_RKIND, 1.2806
        LoveDat(1:4,1434) = (/ 1433.0_RKIND, -6.1347815000_RKIND, 1.2799
        LoveDat(1:4,1435) = (/ 1434.0_RKIND, -6.1350447000_RKIND, 1.2791
        LoveDat(1:4,1436) = (/ 1435.0_RKIND, -6.1353070000_RKIND, 1.2783
        LoveDat(1:4,1437) = (/ 1436.0_RKIND, -6.1355685000_RKIND, 1.2776
        LoveDat(1:4,1438) = (/ 1437.0_RKIND, -6.1358290000_RKIND, 1.2768
        LoveDat(1:4,1439) = (/ 1438.0_RKIND, -6.1360887000_RKIND, 1.2760
        LoveDat(1:4,1440) = (/ 1439.0_RKIND, -6.1363475000_RKIND, 1.2753
        LoveDat(1:4,1441) = (/ 1440.0_RKIND, -6.1366054000_RKIND, 1.2745


        if (trim(config_ocean_run_mode) .eq. 'init') then

            LoveScaling(:) = 1.0_RKIND

        else

            allocate(H(lmax+1),L(lmax+1),K(lmax+1))

            H(1:lmax+1) = LoveDat(2,1:lmax+1)
            L(1:lmax+1) = LoveDat(3,1:lmax+1)
            K(1:lmax+1) = LoveDat(4,1:lmax+1)

            ! Convert from CM to CF
            H1 = H(2)
            L1 = L(2)
            K1 = K(2)
            H(2) = 2.0_RKIND/3.0_RKIND*(H1 - L1)
            L(2) = -1.0_RKIND/3.0_RKIND*(H1 - L1)
            K(2) = -1.0_RKIND/3.0_RKIND*H1 - 2.0_RKIND/3.0_RKIND*L1 - 1.

            ! Get scaling factors from load Love numbers
            if (.not. config_use_parallel_self_attraction_loading) then
                do i=1,nlm
                    j = lvec(i)
                    LoveScaling(i) = (1.0_RKIND + K(j+1) - H(j+1)) / ((2
                enddo
            else
                do m = 0,nlm
                    do n = m,nlm
                        i = SHOrderDegreeToIndex(n,m)
                        LoveScaling(i) = (1.0_RKIND + K(n+1) - H(n+1))/r
                    enddo
                enddo
            endif
            LoveScaling = LoveScaling * 3.0_RKIND * rhoW / rhoE

        endif

    end subroutine!}}}

!***********************************************************************
!
!  routine associatedLegendrePolynomials
!
!> \brief   Compute the associated Legendre polynomials via recurrence r
!> \author  Steven Brus
!> \date    July 2021
!> \details
!>  This routine computes the associated Legendre polyonials at each cel
!>  center.
!>  For n=m, output array is pmnm2; pmnm1 and pmn are not required
!>  For n=m+1, output array is pmnm1; only pmnm2 is required
!>  For n>=m+2, output array is pmn; pmnm2 and pmnm1 are required
!>  The recurrence coefficients, aRecurrenceCoeff and bRecurrenceCoeff,
!>  and the cos/sin of the cell center latatides, cosLatCell and sinLatC
!>  are precomputed in ocn_vel_self_attraction_loading_init
!
!-----------------------------------------------------------------------

    subroutine associatedLegendrePolynomials(n, m, startIdx, endIdx, l, 


        integer, intent(in) :: n
        integer, intent(in) :: m
        integer, intent(in) :: startIdx
        integer, intent(in) :: endIdx
        integer, intent(out) :: l
        real(kind=RKIND), dimension(:), intent(inout) :: pmnm2
        real(kind=RKIND), dimension(:), intent(inout) :: pmnm1
        real(kind=RKIND), dimension(:), intent(inout) :: pmn

        integer :: iCell, i
        real(kind=RKIND) :: sqrt3

        l = SHOrderDegreeToIndex(n,m)

        if (n == m) then

            do iCell = startIdx,endIdx
                pmnm2(iCell) = sqrt(1.0_RKIND/(4.0_RKIND*pi))*sinLatCell
                do i = 1,m
                    pmnm2(iCell) = pmnm2(iCell)*sqrt(real(2*i+1,RKIND)/r
                enddo
            enddo

        else if (n == m+1) then

            do iCell = startIdx,endIdx
              pmnm1(iCell) = aRecurrenceCoeff(n+1,m+1)*cosLatCell(iCell)
            enddo

        else

            do iCell = startIdx,endIdx
                pmn(iCell) = aRecurrenceCoeff(n+1,m+1)*cosLatCell(iCell)
                           - bRecurrenceCoeff(n+1,m+1)*pmnm2(iCell)
            enddo

        endif

    end subroutine!}}}

!***********************************************************************
!
!  function SHOrderDegreeToIndex
!
!> \brief   Compute array index from spherical order n and degree m
!> \author  Steven Brus
!> \date    September 2021
!> \details
!>
!
!-----------------------------------------------------------------------

    function SHOrderDegreeToIndex(n,m) result(l)!{{{

        integer :: l
        integer :: n
        integer :: m

        l = (nOrder+1)*m - m*(m+1)/2 + n+1

    end function SHOrderDegreeToIndex

end module ocn_vel_self_attraction_loading!}}}


!***********************************************************************

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
