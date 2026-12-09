! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_tracer_surface_restoring
!
!> \brief MPAS ocean restoring
!> \author Todd Ringler
!> \date   06/08/2015
!> \details
!>  This module contains routines for computing the surface tracer flux 
!
!-----------------------------------------------------------------------

module ocn_tracer_surface_restoring

   use mpas_kind_types
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_timer
   use mpas_timekeeping
   use mpas_forcing
   use mpas_stream_manager
   use ocn_constants
   use ocn_framework_forcing

   implicit none

   private
   save

   !--------------------------------------------------------------------
   !
   ! Public parameters
   !
   !--------------------------------------------------------------------

   !--------------------------------------------------------------------
   !
   ! Public member functions
   !
   !--------------------------------------------------------------------

   public :: ocn_tracer_surface_restoring_compute,          &
             ocn_get_surfaceSalinityData,                   &
             ocn_salinity_restoring_forcing_write_restart,  &
             ocn_tracer_surface_restoring_init

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_tracer_surface_restoring_compute
!
!> \brief   computes a surface tracer flux due to surface restoring
!> \author  Todd Ringler
!> \date    06/09/2015
!> \details
!>  This routine computes a surface tracer flux due to surface restoring
!
!-----------------------------------------------------------------------

   subroutine ocn_tracer_surface_restoring_compute(groupName, nTracers, 
                 tracersSurfaceRestoringValue, tracersSurfaceFlux, index
                 use_surface_salinity_monthly_restoring, salinity_restor

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character (len=*), intent(in) :: groupName !< Input: Name of trace

      ! scalars
      integer, intent(in) ::  &
          nTracers,           &
          indexSalinity,      &
          nCells

      real (kind=RKIND), intent(in) :: salinity_restoring_constant_pisto

      ! logicals
      logical, intent(in) ::  &
          use_surface_salinity_monthly_restoring

      ! three dimensional arrays
      real (kind=RKIND), dimension(:,:,:), intent(in) :: &
         tracers

      ! two dimensional ararys
      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         pistonVelocity,     &
         tracersSurfaceRestoringValue

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
        tracersSurfaceFlux

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: Error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer :: iCell, iLevel, iTracer

      err = 0

      iLevel = 1  ! base surface flux restoring on tracer fields in the 

      !$omp do schedule(runtime) private(iTracer)
      do iCell=1,nCells
        do iTracer=1,nTracers

          ! For monthly salinity restoring, tracersSurfaceRestoringValue
          if (trim(groupName) == 'activeTracers' &
                .and. iTracer == indexSalinity   &
                .and. use_surface_salinity_monthly_restoring) then
          tracersSurfaceFlux(iTracer, iCell) =   tracersSurfaceFlux(iTra
                                                 salinity_restoring_cons
                                                 tracersSurfaceRestoring
          else
          tracersSurfaceFlux(iTracer, iCell) =  tracersSurfaceFlux(iTrac
                                                pistonVelocity(iTracer,i
                                                 (tracers(iTracer, iLeve
          endif
        enddo
      enddo
      !$omp end do

   !--------------------------------------------------------------------

   end subroutine ocn_tracer_surface_restoring_compute!}}}

!***********************************************************************
!
!  routine ocn_tracer_surface_restoring_init
!
!> \brief   Initializes ocean surface restoring
!> \author  Todd Ringler
!> \date    06/09/2015
!> \details
!>  This routine initializes fields required for tracer surface flux res
!
!-----------------------------------------------------------------------

   subroutine ocn_tracer_surface_restoring_init(err)!{{{

      integer, intent(out) :: err !< Output: error flag

      err = 0

   !--------------------------------------------------------------------

   end subroutine ocn_tracer_surface_restoring_init!}}}

!***********************************************************************

!***********************************************************************
!
!  routine get_surfaceSalinityData
!
!> \brief   retrieve data needed to compute surface salinity restoring u
!> \author  Mathew Maltrud
!> \date    09/23/16
!> \details
!>  This routine calls mpas_forcing routines to acquire needed surface s
!>    between time levels.
!
!-----------------------------------------------------------------------

    subroutine ocn_get_surfaceSalinityData( streamManager, &
        domain, &
        simulationClock, &
        firstTimeStep) !{{{

        type (MPAS_streamManager_type), intent(inout) :: streamManager

        type (domain_type) :: domain
        type (MPAS_timeInterval_type) :: timeStepSurfaceSalinity
        type (MPAS_clock_type) :: simulationClock

        type (MPAS_Time_Type) :: currTime
        character(len=strKind) :: timeStamp

        logical, intent(in) :: firstTimeStep
        character(len=strKind), pointer :: config_dt
        real(kind=RKIND) :: dt, sumAreaDeltaS, sumArea, avgDeltaS, delta
        real(kind=RKIND) :: avgDeltaS1
        type (block_type), pointer :: block

        type (dm_info) :: dminfo

        type (mpas_pool_type), pointer :: diagnosticsPool
        type (mpas_pool_type), pointer :: forcingPool
        type (mpas_pool_type), pointer :: meshPool
        type (mpas_pool_type), pointer :: statePool
        type (mpas_pool_type), pointer :: tracersPool
        type (mpas_pool_type), pointer :: surfaceSalinityMonthlyForcing
        type (mpas_pool_type), pointer :: tracersSurfaceRestoringFieldsP

        real (kind=RKIND), pointer :: salinity_restoring_max_difference,

        real (kind=RKIND), dimension(:), pointer :: &
           surfaceSalinityMonthlyClimatologyValue, iceFraction, areaCell

        real (kind=RKIND), dimension(:,:), pointer :: &
           activeTracersSurfaceRestoringValue

        real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers

        integer, pointer :: nCells, nCellsSolve, indexSalinity, indexSal
        integer :: iCell, timeLevel
        integer, dimension(:), pointer :: landIceMask

        character(len=strKIND) :: &
           forcingIntervalMonthly,  &
           forcingReferenceTimeMonthly

        integer :: ierr
        logical, pointer :: &
           config_do_restart, config_salinity_restoring_under_sea_ice

        integer, parameter :: nSums = 2
        real (kind=RKIND), dimension(nSums) :: reductions, sums

        ! initialize monthly forcing to be read from file

        call MPAS_pool_get_config(domain % configs, 'config_do_restart',

        if (firstTimeStep) then

           currTime = mpas_get_clock_time( simulationClock, MPAS_NOW, ie
           call mpas_get_time(curr_time=currTime, dateTimeString=timeSta
           timeStamp = '0000'//trim(timeStamp(5:))

           forcingIntervalMonthly = "0000-01-00_00:00:00"
           forcingReferenceTimeMonthly = "0000-01-15_00:00:00"

           call MPAS_forcing_init_group( forcingGroupHead,  &
                "surfaceSalinityMonthlyClimatology", &
                domain, &
                timeStamp, &
                '0000-01-01_00:00:00', &
                '0001-00-00_00:00:00', &
                config_do_restart)

           call MPAS_forcing_init_field( domain % streamManager, &
                forcingGroupHead, &
                'surfaceSalinityMonthlyClimatology', &  !  forcing group
                'surfaceSalinityMonthlyClimatologyValue', &  !  array na
                'surface_salinity_monthly_data', &  !  stream name
                'surfaceSalinityMonthlyForcing',  & !  pool name
                'surfaceSalinityMonthlyClimatologyValue',  &   !  array 
                'linear',  &
                forcingReferenceTimeMonthly,  &
                forcingIntervalMonthly)

           call MPAS_forcing_init_field_data( forcingGroupHead, &
                'surfaceSalinityMonthlyClimatology', &
                domain % streamManager, &
                config_do_restart, &
                .false.)

           return
        endif  !  first timestep

        call MPAS_pool_get_config(domain%configs, 'config_dt', config_dt
        call MPAS_pool_get_config(domain%configs, 'config_salinity_resto
                                                          salinity_resto

        call mpas_pool_get_config(domain%configs, 'config_salinity_resto
                                                   config_salinity_resto
        call MPAS_pool_get_config(domain%configs, 'config_salinity_resto
                                                   salinity_restoring_co
        call mpas_set_timeInterval(timeStepSurfaceSalinity,timeString=co
        call mpas_get_timeInterval(timeStepSurfaceSalinity,dt=dt)

        call mpas_pool_get_subpool(domain % blocklist % structs, 'surfac
                                                                  surfac
        call mpas_pool_get_array(surfaceSalinityMonthlyForcing, 'surface
                                                                 surface

        if(firstTimestep .and. config_do_restart) then
           call MPAS_forcing_get_forcing(forcingGroupHead, &
                'surfaceSalinityMonthlyClimatology', streamManager, 0.0_
        else
           call MPAS_forcing_get_forcing(forcingGroupHead, &
                'surfaceSalinityMonthlyClimatology', streamManager, dt)
        end if

      sumAreaDeltaS = 0.0_RKIND
      sumArea = 0.0_RKIND

      block => domain % blocklist
      do while (associated(block))

        call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
        call mpas_pool_get_subpool(block % structs, 'forcing', forcingPo
        call mpas_pool_get_subpool(block % structs, 'state', statePool)
        call mpas_pool_get_subpool(block % structs, 'diagnostics', diagn
        call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
        call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceRestoring
        ! Use time level 1, which is always the new time level
        timeLevel = 1
        call mpas_pool_get_array(tracersPool, 'activeTracers', activeTra

        call mpas_pool_get_dimension(block % dimensions, 'nCells', nCell
        call mpas_pool_get_dimension(block % dimensions, 'nCellsSolve', 
        call mpas_pool_get_dimension(tracersPool, 'index_salinity', inde
        call mpas_pool_get_dimension(tracersSurfaceRestoringFieldsPool, 
                                                                        
        call mpas_pool_get_subpool(block % structs, 'surfaceSalinityMont
                                                                  surfac
        call mpas_pool_get_array(surfaceSalinityMonthlyForcing, 'surface
                                                                 surface

        call mpas_pool_get_array(tracersSurfaceRestoringFieldsPool, 'act
           activeTracersSurfaceRestoringValue)

        call mpas_pool_get_array(forcingPool, 'iceFraction', iceFraction
        call mpas_pool_get_array(forcingPool, 'landIceMask', landIceMask
        call mpas_pool_get_array(meshPool, 'areaCell', areaCell)

        ! This is not in a threaded region, so no openMP pragmas are nee
        if ( associated(landIceMask)) then

          if (config_salinity_restoring_under_sea_ice) then

            ! Simulation has landIceMask AND config_salinity_restoring_u
            do iCell = 1, nCells
              if (landIceMask(iCell)==1) then
                ! Turn off salinity restoring in this cell
                activeTracersSurfaceRestoringValue(indexSalinitySurfaceR
              else
                ! Turn on salinity restoring in this cell
                deltaS = surfaceSalinityMonthlyClimatologyValue(iCell) -
                if (deltaS >  salinity_restoring_max_difference) deltaS 
                if (deltaS < -salinity_restoring_max_difference) deltaS 

                ! Salinity restoring below sea ice is always on, regardl
                activeTracersSurfaceRestoringValue(indexSalinitySurfaceR
              endif
            end do

          else ! config_salinity_restoring_under_sea_ice = .false.

            ! Simulation has landIceMask AND config_salinity_restoring_u
            do iCell = 1, nCells
              if (landIceMask(iCell)==1) then
                ! Turn off salinity restoring in this cell
                activeTracersSurfaceRestoringValue(indexSalinitySurfaceR
              else
                ! Turn on salinity restoring in this cell
                deltaS = surfaceSalinityMonthlyClimatologyValue(iCell) -
                if (deltaS >  salinity_restoring_max_difference) deltaS 
                if (deltaS < -salinity_restoring_max_difference) deltaS 

                ! Salinity restoring below sea ice tapers below partial 
                ! coverage, from full in the open ocean to zero when ice
                activeTracersSurfaceRestoringValue(indexSalinitySurfaceR
                   deltaS*(1.0_RKIND - iceFraction(iCell))
              endif
            end do

          endif

        else  ! associated(landIceMask)) = .false.

          if (config_salinity_restoring_under_sea_ice) then

            ! Simulation has NO landIceMask AND config_salinity_restorin
            do iCell = 1, nCells
              deltaS = surfaceSalinityMonthlyClimatologyValue(iCell) - a
              if (deltaS >  salinity_restoring_max_difference) deltaS = 
              if (deltaS < -salinity_restoring_max_difference) deltaS = 

              ! Salinity restoring below sea ice is always on, regardles
              activeTracersSurfaceRestoringValue(indexSalinitySurfaceRes
            end do

          else ! config_salinity_restoring_under_sea_ice = .false.

            ! Simulation has NO landIceMask AND config_salinity_restorin
            do iCell = 1, nCells
              deltaS = surfaceSalinityMonthlyClimatologyValue(iCell) - a
              if (deltaS >  salinity_restoring_max_difference) deltaS = 
              if (deltaS < -salinity_restoring_max_difference) deltaS = 

              ! Salinity restoring below sea ice tapers below partial se
              ! coverage, from full in the open ocean to zero when iceFr
              activeTracersSurfaceRestoringValue(indexSalinitySurfaceRes
                 deltaS*(1.0_RKIND - iceFraction(iCell))
            end do

          endif

        endif

        do iCell=1,nCellsSolve
           deltaS = activeTracersSurfaceRestoringValue(indexSalinitySurf
           if (deltaS .ne. 0.0_RKIND) then
              sumAreaDeltaS = sumAreaDeltaS + deltaS*areaCell(iCell)
              sumArea = sumArea + areaCell(iCell)
           endif
        enddo

        block => block % next
      end do

      ! Global sum to subtract global mean of deltaS
      dminfo = domain % dminfo
      sums(1) = sumAreaDeltaS
      sums(2) = sumArea
      call mpas_dmpar_sum_real_array(dminfo, nSums, sums(1:nSums), reduc
      sumAreaDeltaSGlobal = reductions(1)
      sumAreaGlobal       = reductions(2)
      avgDeltaS1 = sumAreaDeltaSGlobal/(sumAreaGlobal + 1.e-20_RKIND)
      !LPV: There is no guarantee that a global sum of deltaS is BFB acr
      !decompositions, the next line rounds each value to 10 decimal pla
      !ensure BFB results
      avgDeltaS = float (int(avgDeltaS1 * 1.0E10_RKIND + 0.5_RKIND)) / 1

      block => domain % blocklist
      do while (associated(block))

        call mpas_pool_get_dimension(block % dimensions, 'nCells', nCell
        call mpas_pool_get_subpool(block % structs, 'forcing', forcingPo
        call mpas_pool_get_array(forcingPool, 'iceFraction', iceFraction
        call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceRestoring
        call mpas_pool_get_array(diagnosticsPool,'salinitySurfaceRestori
        call mpas_pool_get_array(tracersSurfaceRestoringFieldsPool, 'act
           activeTracersSurfaceRestoringValue)
        call mpas_pool_get_dimension(tracersSurfaceRestoringFieldsPool, 
                                                                        

        do iCell = 1, nCells
          deltaS = activeTracersSurfaceRestoringValue(indexSalinitySurfa
          if (deltaS .ne. 0.0_RKIND) then
             activeTracersSurfaceRestoringValue(indexSalinitySurfaceRest
                deltaS - avgDeltaS
             salinitySurfaceRestoringTendency(iCell) = &
                activeTracersSurfaceRestoringValue(indexSalinitySurfaceR
                * salinity_restoring_constant_piston_velocity
          else
             salinitySurfaceRestoringTendency(iCell) = 0.0_RKIND
          endif
        enddo

        block => block % next
      end do

    end subroutine ocn_get_surfaceSalinityData!}}}

!***********************************************************************
!
!  routine ocn_salinity_restoring_forcing_write_restart
!
!> \brief   writes restart timestamp for salinity restoring data to be r
!> \author  Mathew Maltrud
!> \date    10/17/2016

!
!-----------------------------------------------------------------------

   subroutine ocn_salinity_restoring_forcing_write_restart(domain)!{{{

      type(domain_type) :: domain

      call MPAS_forcing_write_restart_times(forcingGroupHead)

    end subroutine ocn_salinity_restoring_forcing_write_restart!}}}

!***********************************************************************

end module ocn_tracer_surface_restoring

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
