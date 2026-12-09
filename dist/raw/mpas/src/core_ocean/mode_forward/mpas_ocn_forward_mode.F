! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_forward_mode
!
!> \brief Main driver for MPAS ocean core
!> \author Doug Jacobsen, Mark Petersen, Todd Ringler
!> \date   September 2011
!> \details
!>  This module contains initialization and timestep drivers for
!>  the MPAS ocean core.
!
!-----------------------------------------------------------------------

module ocn_forward_mode

   use mpas_kind_types
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_stream_manager
   use mpas_timekeeping
   use mpas_dmpar
   use mpas_timer
   use mpas_log
   use mpas_decomp
   use mpas_log

   use ocn_analysis_driver
   use ocn_init_routines

   use ocn_time_integration
   use ocn_time_integration_split
   use ocn_tendency
   use ocn_diagnostics
   use ocn_test

   use ocn_thick_hadv
   use ocn_thick_vadv
   use ocn_thick_ale
   use ocn_thick_surface_flux

   use ocn_vel_pressure_grad
   use ocn_vel_vadv
   use ocn_vel_hmix
   use ocn_vel_forcing
   use ocn_vel_coriolis
   use ocn_vel_forcing_surface_stress
   use ocn_surface_bulk_forcing
   use ocn_surface_land_ice_fluxes
   use ocn_frazil_forcing

   use ocn_tracer_hmix
   use ocn_tracer_hmix_redi
   use ocn_tracer_surface_flux_to_tend
   use ocn_tracer_short_wave_absorption
   use ocn_tracer_short_wave_absorption_variable
   use ocn_tracer_nonlocalflux
   use ocn_tracer_advection
   use ocn_tracer_ecosys
   use ocn_tracer_DMS
   use ocn_tracer_MacroMolecules
   use ocn_tracer_surface_restoring
   use ocn_gm

   use ocn_high_freq_thickness_hmix_del2

   use ocn_equation_of_state

   use ocn_vmix

   use ocn_forcing
   use ocn_sea_ice

   use ocn_constants

   implicit none
   private

   public :: ocn_forward_mode_init, ocn_forward_mode_run, ocn_forward_mo
   public :: ocn_forward_mode_setup_clock

   contains

!***********************************************************************
!
!  function ocn_forward_mode_init
!
!> \brief   Initialize MPAS-Ocean core
!> \author  Doug Jacobsen, Mark Petersen, Todd Ringler
!> \date    September 2011
!> \details
!>  This function calls all initializations required to begin a
!>  simulation with MPAS-Ocean
!
!-----------------------------------------------------------------------

   function ocn_forward_mode_init(domain, startTimeStamp) result(ierr)!{

      type (domain_type), intent(inout) :: domain
      character(len=*), intent(out) :: startTimeStamp
      integer :: ierr

      real (kind=RKIND) :: dt
      type (block_type), pointer :: block

      integer :: err_tmp
      integer, pointer :: nVertLevels
      real (kind=RKIND) :: maxDensity, maxDensity_global
      real (kind=RKIND), dimension(:), pointer :: meshDensity
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: diagnosticsPool

      character (len=StrKIND), pointer :: xtime, simulationStartTime
      real (kind=RKIND), pointer :: daysSinceStartOfSim
      type (MPAS_Time_type) :: xtime_timeType, simulationStartTime_timeT
      type (MPAS_Time_Type) :: startTime, alarmTime
      type (MPAS_TimeInterval_type) :: timeStep
      type (MPAS_TimeInterval_type) :: alarmTimeStep

      logical, pointer :: config_do_restart, config_read_nearest_restart
      character (len=StrKIND), pointer :: config_vert_coord_movement, co
      character (len=StrKIND), pointer :: config_surface_salinity_monthl

      real (kind=RKIND), pointer :: config_maxMeshDensity
      logical, pointer :: config_use_surface_salinity_monthly_restoring
      ierr = 0

      !
      ! Set startTimeStamp based on the start time of the simulation clo
      !
      startTime = mpas_get_clock_time(domain % clock, MPAS_START_TIME, e
      call mpas_get_time(startTime, dateTimeString=startTimeStamp)
      ierr = ior(ierr, err_tmp)

      ! Setup ocean config pool
      call ocn_constants_init(domain % configs, domain % packages)

      call mpas_pool_get_config(domain % configs, 'config_do_restart', c
      call mpas_pool_get_config(domain % configs, 'config_read_nearest_r
      call mpas_pool_get_config(domain % configs, 'config_vert_coord_mov
      call mpas_pool_get_config(domain % configs, 'config_pressure_gradi
      call mpas_pool_get_config(domain % configs, 'config_filter_btr_mod
      call mpas_pool_get_config(domain % configs, 'config_maxMeshDensity
      call mpas_pool_get_config(domain % configs, 'config_conduct_tests'
      call mpas_pool_get_config(domain % configs, 'config_use_surface_sa
                                config_use_surface_salinity_monthly_rest
      call mpas_pool_get_config(domain % configs, 'config_surface_salini
              config_surface_salinity_monthly_restoring_compute_interval
      !
      ! Read input data for model
      !
      call mpas_timer_start('io_read')
      call MPAS_stream_mgr_read(domain % streamManager, streamID='mesh',

      if ( config_do_restart ) then
         if ( config_read_nearest_restart ) then
            call MPAS_stream_mgr_read(domain % streamManager, streamID='
         else
            call MPAS_stream_mgr_read(domain % streamManager, streamID='
         end if
      else
         call MPAS_stream_mgr_read(domain % streamManager, streamID='inp
      end if

      call ocn_analysis_bootstrap(domain, err=err_tmp)

      call mpas_timer_stop('io_read')
      call mpas_timer_start('reset_io_alarms')
      call mpas_stream_mgr_reset_alarms(domain % streamManager, streamID
      call mpas_stream_mgr_reset_alarms(domain % streamManager, streamID
      call mpas_stream_mgr_reset_alarms(domain % streamManager, directio
      call mpas_timer_stop('reset_io_alarms')

      ! Read the remaining input streams
      call mpas_timer_start('io_read')
      call mpas_stream_mgr_read(domain % streamManager, ierr=err_tmp)
      ierr = ior(ierr, err_tmp)
      call mpas_timer_stop('io_read')
      call mpas_timer_start('reset_io_alarms')
      call mpas_stream_mgr_reset_alarms(domain % streamManager, directio
      ierr = ior(ierr, err_tmp)
      call mpas_timer_stop('reset_io_alarms')

      ! Initialize submodules before initializing blocks.
      call ocn_timestep_init(ierr)

      call ocn_thick_hadv_init(err_tmp)
      ierr = ior(ierr, err_tmp)
      call ocn_thick_vadv_init(err_tmp)
      ierr = ior(ierr, err_tmp)
      call ocn_thick_surface_flux_init(err_tmp)
      ierr = ior(ierr, err_tmp)
      call ocn_thick_ale_init(err_tmp)
      ierr = ior(ierr,err_tmp)

      call ocn_vel_coriolis_init(err_tmp)
      ierr = ior(ierr, err_tmp)
      call ocn_vel_pressure_grad_init(err_tmp)
      ierr = ior(ierr, err_tmp)
      call ocn_vel_vadv_init(err_tmp)
      ierr = ior(ierr, err_tmp)
      call ocn_vel_hmix_init(err_tmp)
      ierr = ior(ierr, err_tmp)
      call ocn_vel_forcing_init(err_tmp)
      ierr = ior(ierr, err_tmp)
      call ocn_vel_forcing_surface_stress_init(err_tmp)
      ierr = ior(ierr, err_tmp)
      call ocn_surface_bulk_forcing_init(err_tmp)
      ierr = ior(ierr, err_tmp)
      call ocn_surface_land_ice_fluxes_init(err_tmp)
      ierr = ior(ierr, err_tmp)
      call ocn_frazil_forcing_init(err_tmp)
      ierr = ior(ierr, err_tmp)

      call ocn_tracer_hmix_init(err_tmp)
      ierr = ior(ierr, err_tmp)
      call ocn_tracer_hmix_redi_init(err_tmp)
      ierr = ior(ierr, err_tmp)
      call ocn_tracer_surface_flux_init(err_tmp)
      ierr = ior(ierr, err_tmp)
      call ocn_tracer_advection_init(err_tmp)
      ierr = ior(ierr,err_tmp)
      call ocn_tracer_short_wave_absorption_init(domain,err_tmp)
      ierr = ior(ierr,err_tmp)
      call ocn_gm_init(err_tmp)
      ierr = ior(ierr,err_tmp)
      call ocn_tracer_nonlocalflux_init(err_tmp)
      ierr = ior(ierr,err_tmp)
      call ocn_tracer_ecosys_init(domain, err_tmp)
      ierr = ior(ierr,err_tmp)
      call ocn_tracer_DMS_init(domain, err_tmp)
      ierr = ior(ierr,err_tmp)
      call ocn_tracer_MacroMolecules_init(domain, err_tmp)
      ierr = ior(ierr,err_tmp)

      call ocn_vmix_init(domain, err_tmp)
      ierr = ior(ierr, err_tmp)

      call ocn_equation_of_state_init(err_tmp)
      ierr = ior(ierr, err_tmp)

      call ocn_tendency_init(err_tmp)
      ierr = ior(ierr,err_tmp)
      call ocn_diagnostics_init(err_tmp)
      ierr = ior(ierr,err_tmp)

      call ocn_forcing_init(err_tmp)
      ierr = ior(ierr,err_tmp)

      call ocn_high_freq_thickness_hmix_del2_init(err_tmp)
      ierr = ior(ierr,err_tmp)

      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nVe
      call ocn_sea_ice_init(nVertLevels, err_tmp)
      ierr = ior(ierr, err_tmp)

      if(ierr.eq.1) then
          call mpas_log_write('An error was encountered while initializi
      endif

      call ocn_init_metadata(domain)

      call ocn_init_routines_vert_coord(domain)

      call ocn_init_routines_compute_max_level(domain)

      call ocn_time_integration_split_init(domain)

      call mpas_log_write(' Vertical coordinate movement is: ' // trim(c

      if (config_vert_coord_movement.ne.'fixed'.and. &
          config_vert_coord_movement.ne.'uniform_stretching'.and. &
          config_vert_coord_movement.ne.'impermeable_interfaces'.and. &
          config_vert_coord_movement.ne.'user_specified') then
         call mpas_log_write(' Incorrect choice of config_vert_coord_mov
         call mpas_log_write('Incorrect choice of config_vert_coord_move
      endif

      if (config_vert_coord_movement .ne. 'impermeable_interfaces' &
             .and. config_pressure_gradient_type .eq. 'MontgomeryPotenti
         call mpas_log_write( &
             'Incorrect combination of config_vert_coord_movement and co
      end if

      if (config_filter_btr_mode.and. &
          config_vert_coord_movement.ne.'fixed')then
         call mpas_log_write('filter_btr_mode has only been tested with 
      endif

      ! find the maximum value of the meshDensity
      if (config_maxMeshDensity < 0.0_RKIND) then
        maxDensity=-1
        block => domain % blocklist
        do while (associated(block))
          call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
          call mpas_pool_get_array(meshPool, 'meshDensity', meshDensity)
          maxDensity = max(maxDensity, maxval(meshDensity))
          block => block % next
        end do
        call mpas_dmpar_max_real(domain % dminfo, maxDensity, maxDensity
        config_maxMeshDensity = maxDensity_global
      endif

      !
      ! Initialize core
      !
      timeStep = mpas_get_clock_timestep(domain % clock, ierr=err_tmp)
      call mpas_get_timeInterval(timeStep, dt=dt)

      block => domain % blocklist
      do while (associated(block))
         call ocn_init_routines_block(block, dt, ierr)

         if(ierr.eq.1) then
             call mpas_log_write('An error was encountered in ocn_init_r
         endif

         call mpas_pool_get_subpool(block % structs, 'diagnostics', diag
         call mpas_pool_get_array(diagnosticsPool, 'xtime', xtime)
         xtime = startTimeStamp

         ! Set simulationStartTime only if that variable is not read fro
         call mpas_pool_get_array(diagnosticsPool, 'simulationStartTime'
         if (trim(simulationStartTime)=="no_date_available") then
            simulationStartTime = startTimeStamp
         end if

         ! compute time since start of simulation, in days
         call mpas_pool_get_array(diagnosticsPool, 'daysSinceStartOfSim'
         call mpas_set_time(xtime_timeType, dateTimeString=xtime)
         call mpas_set_time(simulationStartTime_timeType, dateTimeString
         call mpas_get_timeInterval(xtime_timeType - simulationStartTime
         daysSinceStartOfSim = daysSinceStartOfSim*days_per_second

         block => block % next
      end do

      if (config_conduct_tests) then
         call mpas_timer_start("test suite")
         call ocn_test_suite(domain,ierr)
         call mpas_timer_stop("test suite")
      endif

      call ocn_analysis_init(domain, err_tmp)
      ierr = ior(ierr, err_tmp)
      if(ierr.eq.1) then
          call mpas_log_write('An error was encountered while initializi
               // 'the analysis members in the MPAS-Ocean forward mode',
      endif

      if (config_use_surface_salinity_monthly_restoring) then
      !initialize the alarm for reading salinity data for restoring
      if ( config_surface_salinity_monthly_restoring_compute_interval ==
         alarmTimeStep = mpas_get_clock_timestep(domain % clock, err_tmp
         call mpas_get_timeInterval(alarmTimeStep, timeString= &
                      config_surface_salinity_monthly_restoring_compute_
      endif
      alarmTime = mpas_get_clock_time(domain % clock, MPAS_START_TIME, i

      call mpas_set_timeInterval(alarmTimeStep, timeString= &
              config_surface_salinity_monthly_restoring_compute_interval

      call mpas_add_clock_alarm(domain % clock, 'salinityDataReadAlarm',
                alarmTimeInterval=alarmTimeStep, ierr=err_tmp)
      call mpas_reset_clock_alarm(domain % clock, 'salinityDataReadAlarm

      endif

      call mpas_dmpar_exch_group_create(domain, 'subcycleFields')
      call mpas_dmpar_exch_group_add_field(domain, 'subcycleFields', 'ss
      call mpas_dmpar_exch_group_add_field(domain, 'subcycleFields', 'no
      call mpas_dmpar_exch_group_build_reusable_buffers(domain, 'subcycl

   end function ocn_forward_mode_init!}}}

!***********************************************************************
!
!  function ocn_forward_mode_setup_clock
!
!> \brief   Initialize timer variables
!> \author  Doug Jacobsen, Mark Petersen, Todd Ringler
!> \date    September 2011
!> \details
!>  This routine initializes all timer variables
!
!-----------------------------------------------------------------------

   function ocn_forward_mode_setup_clock(core_clock, configs) result(ier

      implicit none

      type (MPAS_Clock_type), intent(inout) :: core_clock
      type (mpas_pool_type), intent(inout) :: configs
      integer :: ierr

      type (MPAS_Time_Type) :: startTime, stopTime, alarmStartTime
      type (MPAS_TimeInterval_type) :: runDuration, timeStep, alarmTimeS
      character(len=StrKIND) :: restartTimeStamp
      character(len=StrKIND), pointer :: config_start_time, config_stop_
      character(len=StrKIND), pointer :: config_dt, config_restart_times
      integer :: err_tmp

      ierr = 0

      call mpas_pool_get_config(configs, 'config_dt', config_dt)
      call mpas_pool_get_config(configs, 'config_start_time', config_sta
      call mpas_pool_get_config(configs, 'config_stop_time', config_stop
      call mpas_pool_get_config(configs, 'config_run_duration', config_r
      call mpas_pool_get_config(configs, 'config_restart_timestamp_name'

      if ( trim(config_start_time) == "file" ) then
         open(22,file=config_restart_timestamp_name,form='formatted',sta
         read(22,*) restartTimeStamp
         close(22)
         call mpas_set_time(curr_time=startTime, dateTimeString=restartT
      else
         call mpas_set_time(curr_time=startTime, dateTimeString=config_s
      end if

      call mpas_set_timeInterval(timeStep, timeString=config_dt, ierr=er
      if (trim(config_run_duration) /= "none") then
         call mpas_set_timeInterval(runDuration, timeString=config_run_d
         call mpas_create_clock(core_clock, startTime=startTime, timeSte

         if (trim(config_stop_time) /= "none") then
            call mpas_set_time(curr_time=stopTime, dateTimeString=config
            if(startTime + runduration /= stopTime) then
               call mpas_log_write('Warning: config_run_duration and con
            end if
         end if
      else if (trim(config_stop_time) /= "none") then
         call mpas_set_time(curr_time=stopTime, dateTimeString=config_st
         call mpas_create_clock(core_clock, startTime=startTime, timeSte
      else
          call mpas_log_write('Error: Neither config_run_duration nor co
          ierr = 1
      end if

   end function ocn_forward_mode_setup_clock!}}}

!***********************************************************************
!
!  function ocn_forward_mode_run
!
!> \brief   Main driver for MPAS-Ocean time-stepping
!> \author  Doug Jacobsen, Mark Petersen, Todd Ringler
!> \date    September 2011
!> \details
!>  This function includes the time-stepping loop, and calls
!>  routines to write output and restart files.
!
!-----------------------------------------------------------------------

   function ocn_forward_mode_run(domain) result(ierr)!{{{

      type (domain_type), intent(inout) :: domain

      integer :: itimestep, err
      real (kind=RKIND) :: dt
      type (block_type), pointer :: block_ptr

      type (MPAS_Time_Type) :: currTime
      character(len=StrKIND) :: timeStamp
      integer :: ierr, err_tmp

      type (mpas_pool_type), pointer :: averagePool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: forcingPool
      type (mpas_pool_type), pointer :: diagnosticsPool
      type (mpas_pool_type), pointer :: scratchPool


      type (MPAS_timeInterval_type) :: timeStep
      character(len=StrKIND), pointer :: config_restart_timestamp_name, 

      logical, pointer :: config_write_output_on_startup
      logical, pointer :: config_use_ecosysTracers
      logical, pointer :: config_use_activeTracers_surface_restoring
      logical, pointer :: config_use_surface_salinity_monthly_restoring

      ierr = 0

      call mpas_pool_get_config(domain % configs, 'config_write_output_o
      call mpas_pool_get_config(domain % configs, 'config_restart_timest
      call mpas_pool_get_config(domain % configs, 'config_sw_absorption_
      call mpas_pool_get_config(domain % configs, 'config_use_ecosysTrac
      call mpas_pool_get_config(domain % configs, 'config_use_activeTrac
                                                   config_use_activeTrac
      call mpas_pool_get_config(domain % configs, 'config_use_surface_sa
                                                   config_use_surface_sa

      ! Eventually, dt should be domain specific
      timeStep = mpas_get_clock_timestep(domain % clock, ierr=ierr)
      call mpas_get_timeInterval(timeStep, dt=dt)

      currTime = mpas_get_clock_time(domain % clock, MPAS_NOW, ierr)
      call mpas_get_time(curr_time=currTime, dateTimeString=timeStamp, i
#ifdef MPAS_DEBUG
      call mpas_log_write('Initial time ' // trim(timeStamp))
#endif

      call ocn_analysis_compute_startup(domain, err)

      if (config_write_output_on_startup) then
          call mpas_timer_start('io_write')
          call mpas_stream_mgr_write(domain % streamManager, 'output', f
          call mpas_timer_stop('io_write')
      endif

      ! read initial data required for variable shortwave
      call mpas_timer_start('io_shortwave',.false.)
      call ocn_get_shortWaveData(domain % streamManager, domain, domain 
      call mpas_timer_stop('io_shortwave')

      ! read initial data required for ecosys forcing
      if (config_use_ecosysTracers) then
        call mpas_timer_start('io_ecosys',.false.)
        call ocn_get_ecosysData(domain % streamManager, domain, domain %
        call mpas_timer_stop('io_ecosys')
      endif

      ! read initial data required for monthly surface salinity restorin
      ! always execute this call as initial data needed regardless of al
      if (config_use_activeTracers_surface_restoring .and. config_use_su
        call mpas_timer_start('io_monthly_surface_salinity',.false.)
        call ocn_get_surfaceSalinityData(domain % streamManager, domain,
        call mpas_timer_stop('io_monthly_surface_salinity')
      endif

      ! During integration, time level 1 stores the model state at the b
      !   time step, and time level 2 stores the state advanced dt in ti
      itimestep = 0

      do while (.not. mpas_is_clock_stop_time(domain % clock))
         call mpas_timer_start('io_read')
         call mpas_stream_mgr_read(domain % streamManager, ierr=ierr)
         call mpas_timer_stop('io_read')
         call mpas_timer_start('reset_io_alarms')
         call mpas_stream_mgr_reset_alarms(domain % streamManager, direc

         ! Also restart all block_* streams, if any are defined.
         if ( mpas_stream_mgr_stream_exists(domain % streamManager, 'blo
            call mpas_stream_mgr_reset_alarms(domain % streamManager, st
         end if
         call mpas_timer_stop('reset_io_alarms')

         itimestep = itimestep + 1
         call mpas_advance_clock(domain % clock)

         currTime = mpas_get_clock_time(domain % clock, MPAS_NOW, ierr)
         call mpas_get_time(curr_time=currTime, dateTimeString=timeStamp
         call mpas_log_write('Doing timestep ' // trim(timeStamp))

#ifdef MPAS_DEBUG
         call mpas_log_write( '   Computing surface flux arrays')
#endif
         block_ptr => domain % blocklist
         do while(associated(block_ptr))
           call mpas_pool_get_subpool(block_ptr % structs, 'mesh', meshP
           call mpas_pool_get_subpool(block_ptr % structs, 'state', stat
           call mpas_pool_get_subpool(block_ptr % structs, 'forcing', fo
           call mpas_pool_get_subpool(block_ptr % structs, 'diagnostics'
           call mpas_pool_get_subpool(block_ptr % structs, 'scratch', sc
           call ocn_forcing_build_fraction_absorbed_array(meshPool, stat
           call mpas_timer_start("land_ice_build_arrays")
           call ocn_surface_land_ice_fluxes_build_arrays(meshPool, diagn
                                                         forcingPool, sc
           call mpas_timer_stop("land_ice_build_arrays")

           call ocn_frazil_forcing_build_arrays(domain, meshPool, forcin

           block_ptr => block_ptr % next
         end do

         call mpas_timer_start("time integration")

#ifdef MPAS_DEBUG
         call mpas_log_write( '   Computing forward time step')
#endif
         !$omp parallel default(firstprivate) shared(domain, dt, timeSta

         call ocn_timestep(domain, dt, timeStamp)

         !$omp end parallel

         call mpas_timer_stop("time integration")

         ! Move time level 2 fields back into time level 1 for next time
#ifdef MPAS_DEBUG
         call mpas_log_write( '   Shifting time levels')
#endif
         call mpas_pool_get_subpool(domain % blocklist % structs, 'state
         call mpas_pool_shift_time_levels(statePool)

#ifdef MPAS_DEBUG
         call mpas_log_write( '   Handling analysis members')
#endif
         call ocn_analysis_compute(domain, err)
         call ocn_analysis_restart(domain, err)
         call ocn_analysis_write(domain, err)

#ifdef MPAS_DEBUG
         call mpas_log_write( '   Performing I/O')
#endif
         call mpas_timer_start('io_write')
         call mpas_stream_mgr_write(domain % streamManager, streamID='ou
         call mpas_timer_stop('io_write')
         call mpas_timer_start('reset_io_alarms')
         call mpas_stream_mgr_reset_alarms(domain % streamManager, strea
         call mpas_timer_stop('reset_io_alarms')

         if ( mpas_stream_mgr_ringing_alarms(domain % streamManager, str
                                             ierr=ierr) ) then
#ifdef MPAS_DEBUG
            call mpas_log_write( '   Writing restart timestamp file')
#endif
            if ( domain % dminfo % my_proc_id == 0 ) then
               open(22, file=config_restart_timestamp_name, form='format
               write(22, *) trim(timeStamp)
               close(22)
            end if

            if(trim(config_sw_absorption_type)=='ohlmann00') call ocn_sh

            if (config_use_ecosysTracers) call ocn_ecosys_forcing_write_

            if (config_use_activeTracers_surface_restoring .and. config_
               call ocn_salinity_restoring_forcing_write_restart(domain)

         end if

         call mpas_timer_start('io_write')
         call mpas_stream_mgr_write(domain % streamManager, streamID='re
         call mpas_timer_stop('io_write')


         call mpas_timer_start('reset_io_alarms')
         call mpas_stream_mgr_reset_alarms(domain % streamManager, strea
         call mpas_timer_stop('reset_io_alarms')

         call mpas_timer_start('io_write')
         call mpas_stream_mgr_write(domain % streamManager, ierr=ierr)
         call mpas_timer_stop('io_write')
         call mpas_timer_start('reset_io_alarms')
         call mpas_stream_mgr_reset_alarms(domain % streamManager, direc
         call mpas_timer_stop('reset_io_alarms')

         ! read next time level data required for variable shortwave
         call mpas_timer_start('io_shortwave',.false.)
         call ocn_get_shortWaveData(domain % streamManager, domain, doma
         call mpas_timer_stop('io_shortwave')

         ! read next time level data required for ecosys forcing
         if (config_use_ecosysTracers) then
           call mpas_timer_start('io_ecosys',.false.)
           call ocn_get_ecosysData(domain % streamManager, domain, domai
           call mpas_timer_stop('io_ecosys')
         endif

         ! read next time level data required for monthly surface salini
         if (config_use_activeTracers_surface_restoring .and. config_use
           if ( mpas_is_alarm_ringing(domain % clock, 'salinityDataReadA
              call mpas_reset_clock_alarm(domain % clock, 'salinityDataR
              call mpas_timer_start('io_monthly_surface_salinity',.false
              call ocn_get_surfaceSalinityData(domain % streamManager, d
              call mpas_timer_stop('io_monthly_surface_salinity')
           endif
         endif

         ! Validate that the state is OK to run with for the next timest
         call ocn_validate_state(domain, timeLevel=1)

      end do

   end function ocn_forward_mode_run!}}}

!***********************************************************************
!
!  function ocn_forward_mode_finalize
!
!> \brief   Finalize MPAS-Ocean Forward Mode
!> \author  Doug Jacobsen, Mark Petersen, Todd Ringler
!> \date    September 2011
!> \details
!>  This function finalizes the MPAS-Ocean core in forward mode.
!
!-----------------------------------------------------------------------

   function ocn_forward_mode_finalize(domain) result(iErr)!{{{

      type (domain_type), intent(inout) :: domain

      integer :: ierr

      call mpas_dmpar_exch_group_destroy_reusable_buffers(domain, 'subcy

      call ocn_analysis_finalize(domain, ierr)

      call mpas_destroy_clock(domain % clock, ierr)

      call mpas_decomp_destroy_decomp_list(domain % decompositions)

   end function ocn_forward_mode_finalize!}}}

end module ocn_forward_mode

! vim: foldmethod=marker
