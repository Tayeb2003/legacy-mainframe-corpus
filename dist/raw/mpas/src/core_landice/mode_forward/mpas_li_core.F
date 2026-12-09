! Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
module li_core

   use mpas_framework
   use mpas_timekeeping
   use mpas_log

   use li_analysis_driver
   use li_velocity
   use li_setup
   use li_mask

   implicit none
   private


   !--------------------------------------------------------------------
   !
   ! Public member functions
   !
   !--------------------------------------------------------------------

   public :: li_core_init, &
             li_core_run, &
             li_core_finalize, &
             li_simulation_clock_init, &
             li_core_initial_solve

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------


!***********************************************************************

   contains

!***********************************************************************



!***********************************************************************
!
!  function li_core_init
!
!> \brief   Initializes land ice core
!> \author  Matt Hoffman
!> \date    11 September 2013
!> \details
!>  This routine initializes the land ice core.
!
!-----------------------------------------------------------------------

   function li_core_init(domain, startTimeStamp) result(err)

      use mpas_derived_types
      use mpas_pool_routines
      use mpas_stream_manager
      use li_velocity
      use li_velocity_external
      use li_thermal
      use li_setup
      use li_constants
      use li_subglacial_hydro
!!!      use mpas_tracer_advection
!!!      use li_global_diagnostics

      implicit none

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
      type (domain_type), intent(inout) :: domain  !< Input/output: Doma

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------
      character(len=*), intent(out) :: startTimeStamp   !< Output: start

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      type (MPAS_Time_Type) :: startTime
      integer :: i, err, err_tmp, globalErr
      logical, pointer :: config_do_restart
      real (kind=RKIND), pointer :: deltat  ! variable in each block
      real (kind=RKIND) :: dtSeconds ! local variable
      type (MPAS_Pool_type), pointer :: meshPool
      type (MPAS_TimeInterval_type) :: timeStepInterval
      character (len=StrKIND), pointer :: xtime, simulationStartTime
      real (kind=RKIND), pointer :: daysSinceStart
      integer, dimension(:), pointer :: cellProcID
      type (MPAS_Time_type) :: xtime_timeType, simulationStartTime_timeT


      err = 0
      err_tmp = 0
      globalErr = 0

      call mpas_pool_get_config(domain % configs, 'config_do_restart', c

      !
      ! Initialize config option settings as needed
      !
      call li_setup_config_options( domain, err_tmp )
      err = ior(err, err_tmp)

      if (config_do_restart) then
         call mpas_stream_mgr_read(domain % streamManager, streamID='res
         err = ior(err, err_tmp)
      else
         call mpas_stream_mgr_read(domain % streamManager, streamID='inp
         err = ior(err, err_tmp)
      end if
      call MPAS_stream_mgr_reset_alarms(domain % streamManager, streamID
      err = ior(err, err_tmp)
      call MPAS_stream_mgr_reset_alarms(domain % streamManager, streamID
      err = ior(err, err_tmp)
      call mpas_stream_mgr_reset_alarms(domain % streamManager, directio
      err = ior(err, err_tmp)

      !
      ! Read the remaining input streams
      !
      call mpas_timer_start('io_read', .false.)
      call mpas_stream_mgr_read(domain % streamManager, ierr=err_tmp)
      err = ior(err, err_tmp)
      call mpas_timer_stop('io_read')
      call mpas_timer_start('reset_io_alarms', .false.)
      call mpas_stream_mgr_reset_alarms(domain % streamManager, directio
      err = ior(err, err_tmp)
      call mpas_timer_stop('reset_io_alarms')

      ! ===
      ! Initialize some time stuff on each block
      ! ===
      ! Set startTimeStamp based on the start time of the simulation clo
      startTime = mpas_get_clock_time(domain % clock, MPAS_START_TIME, e
      call mpas_get_time(startTime, dateTimeString=startTimeStamp) ! Get
      err = ior(err, err_tmp)

      timeStepInterval = mpas_get_clock_timestep(domain % clock, ierr=er
      err = ior(err,err_tmp)
      call mpas_get_timeInterval(timeStepInterval, StartTimeIn=startTime
      err = ior(err,err_tmp)

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)

         ! Assign initial time stamp
         call mpas_pool_get_array(meshPool, 'xtime', xtime)
         xtime = startTimeStamp

         ! Set simulationStartTime on a cold start only - it should have
         call mpas_pool_get_array(meshPool, 'simulationStartTime', simul
         if (trim(simulationStartTime)=="no_date_available") then
            if (config_do_restart) then
               call mpas_log_write("simulationStartTime is undefined but
                  "so setting its value to the current start time which 
            endif
            simulationStartTime = startTimeStamp
         elseif ((trim(simulationStartTime)/="no_date_available") .and. 
            call mpas_log_write("This is a cold start but simulationStar
               "so its value may be incorrect.", MPAS_LOG_WARN)
         endif

         ! compute time since start of simulation, in days
         call mpas_pool_get_array(meshPool, 'daysSinceStart',daysSinceSt
         call mpas_set_time(xtime_timeType, dateTimeString=xtime)
         call mpas_set_time(simulationStartTime_timeType, dateTimeString
         call mpas_get_timeInterval(xtime_timeType - simulationStartTime
         daysSinceStart = daysSinceStart / seconds_per_day

         ! Initialize dt in seconds
         call mpas_pool_get_array(meshPool, 'deltat', deltat)
         deltat = dtSeconds

         block => block % next
      end do

      ! ===
      ! === Initialize modules ===
      ! ===

      call li_velocity_init(domain, err_tmp)
      err = ior(err, err_tmp)

!!!      call mpas_tracer_advection_init(err_tmp)  ! Calling signature m
!!!      err = ior(err,err_tmp)

      ! ===
      ! === Initialize blocks ===
      ! ===
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(meshPool, 'cellProcID', cellProcID)
         cellProcID(:) = domain % dminfo % my_proc_id

         call landice_init_block(block, domain % dminfo, err_tmp)
         err = ior(err, err_tmp)

         block => block % next
      end do

      ! initialize thermal solver
      ! Note: This subroutine includes a loop over blocks
      call li_thermal_init(domain, err_tmp)
      err = ior(err, err_tmp)

      ! Initialize subglacial hydrology solver
      call li_SGH_init(domain, err_tmp)
      err = ior(err, err_tmp)

      ! initialize analysis driver
      call li_analysis_init(domain, err_tmp)
      err = ior(err, err_tmp)

      ! halo update for reconstruction coefficients
      ! Note: Results on multiple processors may be incorrect without th

      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'coeffs_reconstruct')
      call mpas_timer_stop("halo updates")

      ! ===
      ! Perform albany mesh write if requested - Note: model terminates 
      ! I think this has to come here so we 1. have the vertical coordin
      ! which occurs in landice_init_block and 2. have li_velocity_init.
      ! ===
      call li_velocity_external_write_albany_mesh(domain)

      ! check for errors and exit

      call mpas_dmpar_max_int(domain % dminfo, err, globalErr)  ! Find o
      if (globalErr > 0) then
          call mpas_log_write("An error has occurred in li_core_init. Ab
      endif

   !--------------------------------------------------------------------
   end function li_core_init



!***********************************************************************
!
!  function li_core_run
!
!> \brief   Runs the land ice core
!> \author  Matt Hoffman
!> \date    11 September 2013
!> \details
!>  This routine runs the land ice core.
!
!-----------------------------------------------------------------------

   function li_core_run(domain) result(err)

      use mpas_derived_types
      use mpas_pool_routines
      use mpas_kind_types
      use mpas_stream_manager
      use mpas_timer
      use mpas_io_streams, only: MPAS_STREAM_LATEST_BEFORE
      use mpas_io_units
      use li_diagnostic_vars
      use li_setup
      use li_statistics
      use li_time_integration

      implicit none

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
      type (domain_type), intent(inout) :: domain   !< Input/output: Dom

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
      integer, pointer :: timestepNumber
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool, meshPool
      integer, pointer :: config_stats_interval   !< interval (number of
      character(len=StrKIND), pointer :: config_restart_timestamp_name
      character(len=StrKIND), pointer :: config_velocity_solver
      ! Variables needed for printing timestamps
      type (MPAS_Time_Type) :: currTime
      character(len=StrKIND) :: timeStamp
      logical :: isRinging
      integer :: restartTimestampUnit

      integer :: err, err_tmp, err_tmp2, globalErr


      err = 0
      err_tmp = 0
      globalErr = 0

      ! Get Pool stuff that will be needed
      call mpas_pool_get_config(liConfigs, 'config_restart_timestamp_nam
      call mpas_pool_get_config(liConfigs, 'config_stats_interval', conf
      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', con

      call mpas_timer_start("land ice core run")

      ! initialize time step number.  initial time is 0
      block => domain % blocklist
      do while(associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(meshPool, 'timestepNumber', timestepNu
         timestepNumber = 0
         block => block % next
      end do

      ! ===
      ! Solve initial state before beginning time stepping
      ! ===
      err_tmp = li_core_initial_solve(domain)
      err = ior(err,err_tmp)  ! li_core_initial_solve would abort if the

      ! During integration, time level 1 stores the model state at the b
      !   time step, and time level 2 stores the state advanced dt in ti
      ! ===
      ! === Time step loop
      ! ===
      do while (.not. mpas_is_clock_stop_time(domain % clock))

         ! Update time step number
         block => domain % blocklist
         do while(associated(block))
            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool
            call mpas_pool_get_array(meshPool, 'timestepNumber', timeste
            timestepNumber = timestepNumber + 1
            block => block % next
         end do

         call mpas_log_write('Starting timestep number $i', intArgs=(/ti

         ! ===
         ! === Perform Timestep
         ! ===
         call mpas_timer_start("time integration")

         call li_timestep(domain, err_tmp)
         err = ior(err,err_tmp)

         ! Write statistics at designated interval
         if (config_stats_interval > 0) then
            if (mod(timestepNumber, config_stats_interval) == 0) then
               call mpas_timer_start("compute_statistics")
               call li_compute_statistics(domain, timestepNumber)
               call mpas_timer_stop("compute_statistics")
            end if
         end if

         call mpas_timer_stop("time integration")

         ! ===
         ! === Read time-varying inputs, if present (i.e., forcing)
         ! ===
         ! This should happen at the end of the time step so that if we 
         ! the forcing it is at the correct time level.
         ! For an explicit time-stepping method, we want the forcing to 
         ! *old* time when it is applied during time integration.  Readi
         ! will allow that.
         ! Finally, set whence to latest_before so we have piecewise-con
         ! Could add, e.g., linear interpolation later.
         call mpas_stream_mgr_read(domain % streamManager, whence=MPAS_S
         err = ior(err, err_tmp)
         call mpas_stream_mgr_reset_alarms(domain % streamManager, direc
         err = ior(err, err_tmp)

         ! call analysis driver compute, restart, write subroutines
         ! (note: alarms and timers are handled by the analysis member c
         call li_analysis_compute(domain, err_tmp)
         err = ior(err, err_tmp)
         call li_analysis_restart(domain, err_tmp)
         err = ior(err, err_tmp)
         call li_analysis_write(domain, err_tmp)
         err = ior(err, err_tmp)

         ! ===
         ! === Write Output and/or Restart, if needed
         ! ===

         call mpas_timer_start("write streams")
         call mpas_stream_mgr_write(domain % streamManager, ierr=err_tmp
         if (err_tmp > 0) then
            call mpas_log_write('Error writing output or restart streams
         endif
         err = ior(err, err_tmp)
         ! Update the restart_timestamp file with the new time, if neede
         if ( domain % dminfo % my_proc_id == 0 ) then  ! Only have 1 ta
            ! Do this only after writing has completed successfully.
            ! (Otherwise we would be setting the restart_timestamp to an
            ! (This ignores the situation where restart wrote successful
            if (err_tmp == 0) then
               isRinging = mpas_stream_mgr_ringing_alarms(domain % strea
                              direction=MPAS_STREAM_OUTPUT, ierr=err_tmp
               if (err_tmp2 > 0) then
                  call mpas_log_write('Error checking restart stream ala
               endif
               err = ior(err, err_tmp2)

               if (isRinging) then
                  ! Need updated timestamp for writing restart timestamp
                  currTime = mpas_get_clock_time(domain % clock, MPAS_NO
                  if (err_tmp2 > 0) then
                     call mpas_log_write('Error in mpas_get_clock_time w
                  endif
                  err = ior(err, err_tmp2)
                  call mpas_get_time(curr_time=currTime, dateTimeString=
                  if (err_tmp2 > 0) then
                     call mpas_log_write('Error in mpas_get_time when wr
                  endif
                  err = ior(err, err_tmp2)

                  ! write the timestamp to file
                  call mpas_new_unit(restartTimestampUnit)
                  open(restartTimestampUnit, file=config_restart_timesta
                  if (err_tmp2 > 0) then
                     call mpas_log_write('Error opening file to write re
                              trim(config_restart_timestamp_name), MPAS_
                  endif
                  err = ior(err, err_tmp2)
                  write(restartTimestampUnit, *, iostat=err_tmp2) timeSt
                  if (err_tmp2 > 0) then
                     call mpas_log_write('Error writing restart timestam
                              trim(config_restart_timestamp_name), MPAS_
                  endif
                  err = ior(err, err_tmp2)
                  close(restartTimestampUnit)
                  call mpas_release_unit(restartTimestampUnit)
               end if ! isRinging
            end if ! err_tmp==0
         end if ! master task
         ! Now that we are done here, reset output alarms (can be called
         call mpas_stream_mgr_reset_alarms(domain % streamManager, direc
         if (err_tmp > 0) then
            call mpas_log_write('Error resetting output-direction stream
         endif
         err = ior(err, err_tmp)
         call mpas_timer_stop("write streams")

         ! === (end of output section) ===


         ! Move time level 1 fields (current values) into time level 2 (
         ! (for those fields with multiple time levels)
         block => domain % blocklist
         do while(associated(block))
            call mpas_pool_get_subpool(block % structs, 'geometry', geom
            call mpas_pool_shift_time_levels(geometryPool)
            block => block % next
         end do

         ! Reset the alarm for checking for force setting of the adaptiv
         if (mpas_is_alarm_ringing(domain % clock, 'adaptiveTimestepForc
            err = ior(err, err_tmp)
            call mpas_reset_clock_alarm(domain % clock, 'adaptiveTimeste
            err = ior(err, err_tmp)
         endif
         err = ior(err, err_tmp)

         ! === error check and exit
         call mpas_dmpar_max_int(domain % dminfo, err, globalErr)  ! Fin
         if (globalErr > 0) then
             call mpas_log_write("An error has occurred in li_core_run. 
         endif

      end do
      call mpas_timer_stop("land ice core run")

   !--------------------------------------------------------------------
   end function li_core_run



!***********************************************************************
!
!  function li_core_finalize
!
!> \brief   Finalizes the land ice core
!> \author  Matt Hoffman
!> \date    11 September 2013
!> \details
!>  This routine finalizes the land ice core.
!
!-----------------------------------------------------------------------
   function li_core_finalize(domain) result(err)

      use mpas_derived_types
      use mpas_decomp
      use li_velocity, only: li_velocity_finalize
      use li_subglacial_hydro, only: li_SGH_finalize

      implicit none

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
      type (domain_type), intent(inout) :: domain    !< Input/output: Do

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
      integer :: err, err_tmp, globalErr

      call mpas_timer_start("land ice finalize")

      err = 0
      err_tmp = 0
      globalErr = 0

      ! velocity finalize
      call li_velocity_finalize(domain, err_tmp)
      err = ior(err, err_tmp)

      ! subglacial hydro finalize
      call li_SGH_finalize(domain, err_tmp)
      err = ior(err, err_tmp)

      ! call finalize subroutine in analysis driver
      call li_analysis_finalize(domain, err_tmp)
      err = ior(err, err_tmp)

      call mpas_destroy_clock(domain % clock, err_tmp)
      err = ior(err, err_tmp)

      call mpas_decomp_destroy_decomp_list(domain % decompositions)

      err = ior(err, err_tmp)

      ! === error check and exit
      call mpas_dmpar_max_int(domain % dminfo, err, globalErr)  ! Find o
      if (globalErr > 0) then
          call mpas_log_write("An error has occurred in li_core_finalize
      endif

      call mpas_timer_stop("land ice finalize")

   end function li_core_finalize
   !--------------------------------------------------------------------



!***********************************************************************
!
!  function li_core_initial_solve
!
!> \brief   Performs the initial diagnostic solve for the LI core
!> \author  Matt Hoffman
!> \date    23 September 2015
!> \details
!>  This routine performs the initial diagnostic solve for the LI core.
!>  Rather than inlining these calculations, there are done in this
!>  routine to keep them modular.
!>  This has been made public so it can be called from an ESM.
!
!-----------------------------------------------------------------------
   function li_core_initial_solve(domain) result(err)

      use mpas_derived_types
      use mpas_pool_routines
      use mpas_kind_types
      use mpas_stream_manager
      use mpas_timer
      use li_diagnostic_vars
      use li_setup
      use li_statistics
      use li_advection
      use mpas_io_streams, only: MPAS_STREAM_LATEST_BEFORE

      implicit none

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
      type (domain_type), intent(inout) :: domain   !< Input/output: Dom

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
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool, meshPool, velocity
      logical, pointer :: config_do_restart, config_write_output_on_star
      character(len=StrKIND), pointer :: config_velocity_solver
      ! Variables needed for printing timestamps
      type (MPAS_Time_Type) :: currTime
      character(len=StrKIND) :: timeStamp

      integer :: err, err_tmp, globalErr
      logical :: solveVelo

      integer, dimension(:), pointer :: vertexMask


      err = 0
      err_tmp = 0
      globalErr = 0

      ! Get Pool stuff that will be needed
      call mpas_pool_get_config(liConfigs, 'config_do_restart', config_d
      call mpas_pool_get_config(liConfigs, 'config_write_output_on_start
      call mpas_pool_get_config(liConfigs, 'config_write_stats_on_startu
      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', con

      currTime = mpas_get_clock_time(domain % clock, MPAS_NOW, err_tmp)
      err = ior(err, err_tmp)
      call mpas_get_time(curr_time=currTime, dateTimeString=timeStamp, i
      err = ior(err, err_tmp)
      call mpas_log_write('Initial timestep ' // trim(timeStamp))


      ! ===
      ! === Calculate Initial state
      ! ===
      call mpas_timer_start("initial state calculation")

      ! On a restart, we already have the exact velocity field we need,
      ! so don't do the expensive calculation again.
      if (config_do_restart) then
         solveVelo = .false.
      else
      ! Otherwise, we need to calculate velocity for the initial state
      !  (Note: even if the velocity is supplied, we should still calcul
      !   to ensure it is consistent with the current geometry/B.C.  If 
      !   velocity solver is iterative, the supplied field will be used 
      !   initial guess, so the solution should be quick.
         solveVelo = .true.
      endif

      ! Update mask and geometry
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr

         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         call li_update_geometry(geometryPool)

         block => block % next
      end do

      ! Initial velocity solve
      call li_velocity_solve(domain, solveVelo=solveVelo, err=err_tmp)
      err = ior(err, err_tmp)

      ! Calculate diagnostic vars
      call li_calculate_diagnostic_vars(domain, err=err_tmp)
      err = ior(err, err_tmp)

      call mpas_timer_stop("initial state calculation")

      if (config_write_stats_on_startup) then
         call mpas_timer_start("compute_statistics")
         call li_compute_statistics(domain, 0)     ! itimestep = 0
         call mpas_timer_stop("compute_statistics")
      endif

      ! compute analysis members on startup if option activated (checked
      ! If we are doing a restart, any required output from this time le
      ! Note: for debugging inexact restarts, it can be useful to enable
      if (.not. config_do_restart) then
          call mpas_timer_start("analysis member startup calculations")
          call li_analysis_compute_startup(domain, err_tmp)
          err = ior(err, err_tmp)
          call mpas_timer_stop("analysis member startup calculations")
      endif

      ! ===
      ! === Write Initial Output
      ! ===

      if (config_write_output_on_startup) then
         ! If we are doing a restart, any required output from this time
         ! Note: for debugging inexact restarts, it can be useful to ena
         if (.not. config_do_restart) then
            call mpas_timer_start("write output")
            call mpas_stream_mgr_write(domain % streamManager, 'output',
            call mpas_timer_stop("write output")
         endif
      endif


      ! Move time level 1 fields (current values) into time level 2 (old
      ! (for those fields with multiple time levels)
      block => domain % blocklist
      do while(associated(block))
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_shift_time_levels(geometryPool)
         block => block % next
      end do

      if (config_do_restart .and. (trim(config_velocity_solver) /= 'sia'
         ! On a restart with the HO dycore, we need to make sure the FEM
         ! on the first time step.  Force this by setting the vertexMask
         ! initial time to 0.  (Do this after writing output.)
         block => domain % blocklist
         do while(associated(block))
            call mpas_pool_get_subpool(block % structs, 'geometry', geom
            call mpas_pool_get_array(geometryPool, 'vertexMask', vertexM
            vertexMask = 0
            block => block % next
         end do
      endif

      ! === error check and exit
      call mpas_dmpar_max_int(domain % dminfo, err, globalErr)  ! Find o
      if (globalErr > 0) then
          call mpas_log_write("An error has occurred in li_core_initial_
      endif


   end function li_core_initial_solve
   !--------------------------------------------------------------------



!***********************************************************************
!***********************************************************************
! Private subroutines:
!***********************************************************************
!***********************************************************************



!***********************************************************************
!
!  routine landice_init_block
!
!> \brief   Initializes blocks for the land ice core
!> \author  Matt Hoffman
!> \date    11 September 2013
!> \details
!>  This routine initializes blocks for the land ice core.
!
!-----------------------------------------------------------------------
   subroutine landice_init_block(block, dminfo, err)

      use mpas_derived_types
      use mpas_pool_routines
      use mpas_rbf_interpolation
      use mpas_vector_reconstruction
      use li_setup
      use li_mask
      use li_velocity

      implicit none

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      type (dm_info), intent(in) :: dminfo             !< Input: Domain 

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (block_type), intent(inout) :: block         !< Input/output:

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------
      integer, intent(out) :: err  !< error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: geometryPool
      integer, dimension(:), pointer :: vertexMask
      real (kind=RKIND), dimension(:), pointer :: thickness, thicknessOl
      character (len=StrKIND), pointer :: config_velocity_solver
      logical, pointer :: config_do_velocity_reconstruction_for_external
      logical, pointer :: config_adaptive_timestep_include_DCFL
      logical, pointer :: config_SGH
      integer :: err_tmp

      err = 0
      err_tmp = 0

      ! Get pool stuff
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'geometry', geometryPo
      call mpas_pool_get_config(liConfigs, 'config_velocity_solver', con
      call mpas_pool_get_config(liConfigs, 'config_do_velocity_reconstru
         config_do_velocity_reconstruction_for_external_dycore)
      call mpas_pool_get_config(liConfigs, 'config_adaptive_timestep_inc
      call mpas_pool_get_config(liConfigs, 'config_SGH', config_SGH)

      ! Copy data from first time level into all other time levels
      call mpas_pool_initialize_time_levels(geometryPool)

      ! Initialize vertexMask on time level 2 to 0, so diagnostic_solve_
      ! says that the vertexMask has changed (needed by external dycore)
      call mpas_pool_get_array(geometryPool, 'vertexMask', vertexMask, t
      vertexMask = 0

      ! ===
      ! === Call init routines ===
      ! ===
      call li_setup_vertical_grid(meshPool, geometryPool, err_tmp)
      err = ior(err, err_tmp)

      call li_setup_sign_and_index_fields(meshPool)

! This was needed to init FCT once.
!!!      ! Init for FCT tracer advection
!!!      mesh % maxLevelCell % array = mesh % nVertLevels ! Needed for F
!!!      mesh % maxLevelEdgeTop % array = mesh % nVertLevels ! Needed fo
!!!      mesh % maxLevelEdgeBot % array = mesh % nVertLevels ! Needed fo
!!!      call ocn_initialize_advection_rk(mesh, err)
!!!      call mpas_ocn_tracer_advection_coefficients(mesh, err_tmp)
!!!      err = ior(err, err_tmp)

      ! Init for reconstruction of velocity
      !    Note: mpas_init_reconstruct fails with the MISMIP3d periodic 
      !      because x_period and y_period are not set properly.
      !      That should be fixed for that test, but a workaround is to 
      !      disable these two calls for those runs.
      call mpas_rbf_interp_initialize(meshPool)
      call mpas_init_reconstruct(meshPool)

      ! Initialize velocity solver
      !WHL - This is now after the call to mpas_init_reconstruct, so tha
      call mpas_timer_start("initialize velocity")
      call li_velocity_block_init(block, err_tmp)
      err = ior(err, err_tmp)
      call mpas_timer_stop("initialize velocity")

      ! Higher-order velo solvers needs vertex-to-cell interp routine in
      if ( (trim(config_velocity_solver) == 'L1L2') .or.    &
           (trim(config_velocity_solver) == 'FO') .or.      &
           (trim(config_velocity_solver) == 'Stokes') ) then
         call li_setup_wachspress_vertex_to_cell_weights(meshPool)
      endif

      ! Mask init identifies initial ice extent
      call li_calculate_mask_init(geometryPool, err=err_tmp)
      err = ior(err, err_tmp)

      ! Initialize thicknessOld variable used to calculate dHdt
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'thicknessOld', thicknessOl
      thicknessOld = thickness

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in landice_init_blo
      endif

   !--------------------------------------------------------------------
   end subroutine landice_init_block



!***********************************************************************
!
!  routine simulation_clock_init
!
!> \brief   Initializes the simulation clock
!> \author  ??
!> \date    ??
!> \details
!>  This routine initializes the simulation clock.
!
!-----------------------------------------------------------------------

   subroutine li_simulation_clock_init(core_clock, configs, ierr)

      use mpas_derived_types
      use mpas_pool_routines

      implicit none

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
      type (MPAS_Clock_type), intent(inout) :: core_clock  !< Input/outp
      type (mpas_pool_type), intent(inout) :: configs      !< Input/outp

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------
      integer, intent(out) :: ierr !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      type (MPAS_Time_Type) :: startTime, stopTime, alarmStartTime
      type (MPAS_TimeInterval_type) :: runDuration, timeStep, alarmTimeS
      type (MPAS_TimeInterval_type) :: adaptDtForceInterval
      character (len=StrKIND), pointer :: config_start_time, config_run_
         config_output_interval, config_restart_interval ! MPAS standard
      character (len=StrKIND), pointer :: config_dt  ! MPAS LI-specific 
      character (len=StrKIND), pointer :: config_adaptive_timestep_force
      character (len=StrKIND), pointer :: config_restart_timestamp_name
      character (len=StrKIND) :: restartTimeStamp !< string to be read f
      integer, pointer :: config_year_digits
      integer :: err_tmp

      ierr = 0
      err_tmp = 0

      ! Adjust number of digits representing the year
      call mpas_pool_get_config(configs, 'config_year_digits', config_ye
      call mpas_timekeeping_set_year_width(config_year_digits)

      ! Get configs needed for rest of routine
      call mpas_pool_get_config(configs, 'config_dt', config_dt)
      call mpas_pool_get_config(configs, 'config_start_time', config_sta
      call mpas_pool_get_config(configs, 'config_run_duration', config_r
      call mpas_pool_get_config(configs, 'config_stop_time', config_stop
      call mpas_pool_get_config(configs, 'config_restart_timestamp_name'
      call mpas_pool_get_config(configs, 'config_adaptive_timestep_force


      ! Set time to the user-specified start time OR use a restart time 
      if ( trim(config_start_time) == "file" ) then
         open(22, file=config_restart_timestamp_name, form='formatted', 
         read(22,*) restartTimeStamp
         close(22)
         call mpas_set_time(curr_time=startTime, dateTimeString=restartT
         ierr = ior(ierr,err_tmp)
      else
         call mpas_set_time(curr_time=startTime, dateTimeString=config_s
         ierr = ior(ierr,err_tmp)
      end if

      ! Set interval to the user-specified time interval string
      call mpas_set_timeInterval(timeStep, timeString=config_dt, ierr=er
      ierr = ior(ierr,err_tmp)

      ! Setup start/stop/duration times
      ! config_run_duration takes precedence over config_stop_time
      if (trim(config_run_duration) /= "none") then
         call mpas_set_timeInterval(runDuration, timeString=config_run_d
         ierr = ior(ierr,err_tmp)
         call mpas_create_clock(core_clock, startTime=startTime, timeSte
         ierr = ior(ierr,err_tmp)

         if (trim(config_stop_time) /= "none") then
            call mpas_set_time(curr_time=stopTime, dateTimeString=config
            ierr = ior(ierr,err_tmp)
            if(startTime + runduration /= stopTime) then
               call mpas_log_write('config_run_duration and config_stop_
            end if
         end if
      else if (trim(config_stop_time) /= "none") then
         call mpas_set_time(curr_time=stopTime, dateTimeString=config_st
         ierr = ior(ierr,err_tmp)
         if (stopTime .lt. startTime) then
            call mpas_log_write('config_stop_time is earlier than config
            ierr = 1
         endif
         call mpas_create_clock(core_clock, startTime=startTime, timeSte
         ierr = ior(ierr,err_tmp)
      else
          call mpas_log_write('Neither config_run_duration nor config_st
          ierr = 1
      end if

      ! Set up the adaptiveTimestepForceInterval alarm.
      ! This is only needed if the adaptive time stepper is being used, 
      call mpas_set_timeInterval(adaptDtForceInterval, timeString=config
      ierr = ior(ierr,err_tmp)
      call mpas_add_clock_alarm(core_clock, 'adaptiveTimestepForceInterv
              alarmTimeInterval=adaptDtForceInterval, ierr=err_tmp)
      ierr = ior(ierr,err_tmp)
      ! Reset the alarm for checking for force setting of the adaptive t
      if (mpas_is_alarm_ringing(core_clock, 'adaptiveTimestepForceInterv
         ierr = ior(ierr, err_tmp)
         call mpas_reset_clock_alarm(core_clock, 'adaptiveTimestepForceI
         ierr = ior(ierr, err_tmp)
      endif
      ierr = ior(ierr, err_tmp)

      ! === error check
      if (ierr > 0) then
          call mpas_log_write("An error has occurred in li_simulation_cl
      endif

   !--------------------------------------------------------------------
   end subroutine li_simulation_clock_init



end module li_core
