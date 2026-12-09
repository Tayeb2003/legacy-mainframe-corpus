! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_analysis_driver
!
!> \brief Driver for MPAS ocean analysis core
!> \author Mark Petersen
!> \date   November 2013
!> \details
!>  This is the driver for the MPAS ocean core.
!
!-----------------------------------------------------------------------

module ocn_analysis_driver

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_timekeeping
   use mpas_timer
   use mpas_stream_manager
   use mpas_log

   use ocn_constants
   use ocn_config
   use ocn_global_stats
   use ocn_surface_area_weighted_averages
   use ocn_layer_volume_weighted_averages
   use ocn_zonal_mean
   use ocn_okubo_weiss
   use ocn_water_mass_census
   use ocn_meridional_heat_transport
   use ocn_test_compute_interval
   use ocn_high_frequency_output
   use ocn_time_filters
   use ocn_lagrangian_particle_tracking
   use ocn_eliassen_palm
   use ocn_mixed_layer_depths
   use ocn_time_series_stats
   use ocn_pointwise_stats
   use ocn_debug_diagnostics
   use ocn_regional_stats
   use ocn_rpn_calculator
   use ocn_transect_transport
   use ocn_eddy_product_variables
   use ocn_moc_streamfunction
   use ocn_ocean_heat_content
   use ocn_mixed_layer_heat_budget
   use ocn_sediment_flux_index
   use ocn_sediment_transport
   use ocn_harmonic_analysis
   use ocn_conservation_check
!   use ocn_TEM_PLATE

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

   public :: ocn_analysis_setup_packages, &
             ocn_analysis_bootstrap, &
             ocn_analysis_init, &
             ocn_analysis_compute_startup, &
             ocn_analysis_precompute, &
             ocn_analysis_compute, &
             ocn_analysis_write, &
             ocn_analysis_restart, &
             ocn_analysis_finalize

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------


   character (len=*), parameter :: initReadTimerPrefix = 'init_read_'
   character (len=*), parameter :: initTimerPrefix = 'init_'
   character (len=*), parameter :: precomputeTimerPrefix = 'precompute_'
   character (len=*), parameter :: computeTimerPrefix = 'compute_'
   character (len=*), parameter :: computeStartupTimerPrefix = 'compute_
   character (len=*), parameter :: writeTimerPrefix = 'write_'
   character (len=*), parameter :: alarmTimerPrefix = 'reset_alarm_'
   character (len=*), parameter :: restartTimerPrefix = 'restart_'
   character (len=*), parameter :: finalizeTimerPrefix = 'finalize_'
   character (len=*), parameter :: computeAlarmSuffix = 'CMPALRM'

   character (len=StrKIND), parameter :: timeSeriesDailyTAG = 'Daily'
   character (len=StrKIND), parameter :: timeSeriesMonthlyTAG = 'Monthly
   character (len=StrKIND), parameter :: timeSeriesMonthlyMinTAG = 'Mont
   character (len=StrKIND), parameter :: timeSeriesMonthlyMaxTAG = 'Mont
   character (len=StrKIND), parameter :: timeSeriesClimatologyTAG = 'Cli
   character (len=StrKIND), parameter :: timeSeriesCustomTAG = 'Custom'
   character (len=StrKIND), parameter :: regionalStatsDailyTAG = 'Daily'
   character (len=StrKIND), parameter :: regionalStatsMonthlyTAG = 'Mont
   character (len=StrKIND), parameter :: regionalStatsWeeklyTAG = 'Weekl
   character (len=StrKIND), parameter :: regionalStatsCustomTAG = 'Custo

   type (mpas_pool_type), pointer :: analysisMemberList

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_analysis_setup_packages
!
!> \brief   Setup packages for MPAS-Ocean analysis driver
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine is intended to configure the packages for all
!>   ocean analysis members.
!
!-----------------------------------------------------------------------

   subroutine ocn_analysis_setup_packages(configPool, packagePool, iocon

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(inout) :: configPool
      type (mpas_pool_type), intent(inout) :: packagePool
      type (mpas_io_context_type), intent(inout) :: iocontext

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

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

      integer :: err_tmp

      character (len=StrKIND) :: configName, packageName
      logical, pointer :: config_AM_enable
      logical, pointer :: AMPackageActive
      type (mpas_pool_iterator_type) :: poolItr
      integer :: nameLength

      err = 0

      call mpas_pool_create_pool(analysisMemberList)
      call mpas_pool_add_config(analysisMemberList, 'globalStats', 1)
      call mpas_pool_add_config(analysisMemberList, 'layerVolumeWeighted
      call mpas_pool_add_config(analysisMemberList, 'meridionalHeatTrans
      call mpas_pool_add_config(analysisMemberList, 'okuboWeiss', 1)
      call mpas_pool_add_config(analysisMemberList, 'surfaceAreaWeighted
      call mpas_pool_add_config(analysisMemberList, 'waterMassCensus', 1
      call mpas_pool_add_config(analysisMemberList, 'zonalMean', 1)
      call mpas_pool_add_config(analysisMemberList, 'highFrequencyOutput
      call mpas_pool_add_config(analysisMemberList, 'timeFilters', 1)
      call mpas_pool_add_config(analysisMemberList, 'lagrPartTrack', 1)
      call mpas_pool_add_config(analysisMemberList, 'eliassenPalm', 1)
      call mpas_pool_add_config(analysisMemberList, 'mixedLayerDepths', 
      call mpas_pool_add_config(analysisMemberList, 'mixedLayerHeatBudge
      call mpas_pool_add_config(analysisMemberList, 'rpnCalculator', 1)
      call mpas_pool_add_config(analysisMemberList, 'timeSeriesStatsDail
      call mpas_pool_add_config(analysisMemberList, 'timeSeriesStatsMont
      call mpas_pool_add_config(analysisMemberList, 'timeSeriesStatsClim
      call mpas_pool_add_config(analysisMemberList, 'timeSeriesStatsCust
      call mpas_pool_add_config(analysisMemberList, 'timeSeriesStatsMont
      call mpas_pool_add_config(analysisMemberList, 'timeSeriesStatsMont
      call mpas_pool_add_config(analysisMemberList, 'regionalStatsDaily'
      call mpas_pool_add_config(analysisMemberList, 'regionalStatsWeekly
      call mpas_pool_add_config(analysisMemberList, 'regionalStatsMonthl
      call mpas_pool_add_config(analysisMemberList, 'regionalStatsCustom
      call mpas_pool_add_config(analysisMemberList, 'pointwiseStats', 1)
      call mpas_pool_add_config(analysisMemberList, 'debugDiagnostics', 
      call mpas_pool_add_config(analysisMemberList, 'transectTransport',
      call mpas_pool_add_config(analysisMemberList, 'eddyProductVariable
      call mpas_pool_add_config(analysisMemberList, 'mocStreamfunction',
      call mpas_pool_add_config(analysisMemberList, 'oceanHeatContent', 
      call mpas_pool_add_config(analysisMemberList, 'sedimentFluxIndex',
      call mpas_pool_add_config(analysisMemberList, 'sedimentTransport',
      call mpas_pool_add_config(analysisMemberList, 'harmonicAnalysis', 
      call mpas_pool_add_config(analysisMemberList, 'conservationCheck',
!     call mpas_pool_add_config(analysisMemberList, 'temPlate', 1)

      ! DON'T EDIT BELOW HERE

      ! Iterate over all analysis members to setup packages
      call mpas_pool_begin_iteration(analysisMemberList)
      do while ( mpas_pool_get_next_member(analysisMemberList, poolItr) 
         nameLength = len_trim(poolItr % memberName)
         configName = 'config_AM_' // poolItr % memberName(1:nameLength)
         call mpas_pool_get_config(configPool, configName, config_AM_ena

         if ( config_AM_enable ) then
            packageName = poolItr % memberName(1:nameLength) // 'AMPKGAc
            call mpas_pool_get_package(packagePool, packageName, AMPacka
            AMPackageActive = .true.
         end if
      end do

   end subroutine ocn_analysis_setup_packages!}}}

!***********************************************************************
!
!  routine ocn_analysis_bootstrap
!
!> \brief   Bootstrap analysis members (pre-init configuration)
!> \author  Doug Jacobsen
!> \date    10/08/2015
!> \details
!>  This routine will read either a restart or an input stream for each 
!>  The stream names that will be read are controlled via the analysis m
!>     - config_AM_${AM}_restart_stream
!>     - config_AM_${AM}_input_stream
!>  namelist options.
!>
!>  If the AM doesn't specify either of these, it will be ignored. If th
!>  specifies only the restart stream, it will only be read if the confi
!>  for the model is set to true. If the AM specifies both, the restart_
!>  config_do_restart is true, and the input_stream will be read if conf
!>
!>  After this call, alarms on both streams are reset.
!>
!>  Additionally, if a bootstrap subroutine has been defined properly fo
!>  analysis member, it will be called here.
!
!-----------------------------------------------------------------------

   subroutine ocn_analysis_bootstrap(domain, err)!{{{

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

      type (domain_type), intent(inout) :: domain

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

      integer :: err_tmp

      character (len=StrKIND) :: configName, alarmName, restartStreamNam
      logical, pointer :: config_AM_enable
      character (len=StrKIND), pointer :: config_AM_restart_stream, conf
      integer :: nameLength
      type (mpas_pool_iterator_type) :: poolItr

      logical :: streamFound
      character  (len=StrKIND) :: referenceTimeString, outputIntervalStr
      type (MPAS_Time_Type) :: referenceTime
      type (MPAS_TimeInterval_type) :: alarmTimeStep

      integer :: poolErrorLevel

      err = 0

      poolErrorLevel = mpas_pool_get_error_level()
      call mpas_pool_set_error_level(MPAS_POOL_SILENT)

      call mpas_timer_start('analysis_bootstrap')

      call mpas_pool_begin_iteration(analysisMemberList)
      do while ( mpas_pool_get_next_member(analysisMemberList, poolItr) 
         nameLength = len_trim(poolItr % memberName)
         configName = 'config_AM_' // poolItr % memberName(1:nameLength)

         call mpas_pool_get_config(domain % configs, configName, config_

         if ( config_AM_enable ) then
            timerName = trim(initReadTimerPrefix) // poolItr % memberNam
            call mpas_timer_start(timerName)

#ifdef MPAS_DEBUG
            call mpas_log_write( '      Bootstrapping AM ' // poolItr % 
#endif
            call ocn_bootstrap_analysis_members(domain, poolItr % member

            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            nullify(config_AM_restart_stream)
            call mpas_pool_get_config(domain % configs, configName, conf

            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            nullify(config_AM_input_stream)
            call mpas_pool_get_config(domain % configs, configName, conf

            ! Verify the restart stream exists
            if ( associated(config_AM_restart_stream) ) then
               if ( trim(config_AM_restart_stream) == 'none' ) then
                  ! If the stream is set to 'none' nullify the config, s
                  nullify(config_AM_restart_stream)
               else if ( .not. mpas_stream_mgr_stream_exists(domain % st
                  call mpas_log_write('Stream named ''' // trim(config_A
                                               ''' does not exist in con
                                               trim(poolItr % memberName
               end if
            end if

            ! Verify the input stream exists
            if ( associated(config_AM_input_stream) ) then
               if ( trim(config_AM_input_stream) == 'none' ) then
                  ! If the stream is set to 'none' nullify the config, s
                  nullify(config_AM_input_stream)
               else if ( .not. mpas_stream_mgr_stream_exists(domain % st
                  call mpas_log_write('Stream named ''' // trim(config_A
                                               ''' does not exist in con
                                               trim(poolItr % memberName
               end if
            end if

            ! Handle reading of streams that exist.
            if ( associated(config_AM_restart_stream) .and. associated(c

               if ( config_do_restart ) then
                  call mpas_stream_mgr_read(domain % streamManager, stre
               else
                  call mpas_stream_mgr_read(domain % streamManager, stre
               end if
               call mpas_stream_mgr_reset_alarms(domain % streamManager,
                                                 direction=MPAS_STREAM_I
               call mpas_stream_mgr_reset_alarms(domain % streamManager,
                                                 direction=MPAS_STREAM_I
            else if ( associated(config_AM_restart_stream) ) then
               if ( config_do_restart ) then
                  call mpas_stream_mgr_read(domain % streamManager, stre
               end if
               call mpas_stream_mgr_reset_alarms(domain % streamManager,
                                                 direction=MPAS_STREAM_I
            else if ( associated(config_AM_input_stream) ) then
               if ( .not. config_do_restart ) then
                  call mpas_stream_mgr_read(domain % streamManager, stre
               end if
               call mpas_stream_mgr_reset_alarms(domain % streamManager,
                                                 direction=MPAS_STREAM_I
            end if
            call mpas_timer_stop(timerName)
         end if
      end do

      call mpas_timer_stop('analysis_bootstrap')

      call mpas_pool_set_error_level(poolErrorLevel)

   end subroutine ocn_analysis_bootstrap!}}}

!***********************************************************************
!
!  routine ocn_analysis_init
!
!> \brief   Initialize MPAS-Ocean analysis driver
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine calls all initializations required for the
!>  MPAS-Ocean analysis driver.
!
!-----------------------------------------------------------------------

   subroutine ocn_analysis_init(domain, err)!{{{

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

      type (domain_type), intent(inout) :: domain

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

      integer :: err_tmp

      character (len=StrKIND) :: configName, alarmName, streamName, time
      logical, pointer :: config_AM_enable
      character (len=StrKIND), pointer :: config_AM_compute_interval, co
      integer :: nameLength
      type (mpas_pool_iterator_type) :: poolItr

      logical :: streamFound
      character  (len=StrKIND) :: referenceTimeString, outputIntervalStr
      type (MPAS_Time_Type) :: referenceTime
      type (MPAS_TimeInterval_type) :: alarmTimeStep

      err = 0
      err_tmp = 0

      call mpas_timer_start('analysis_init')

      call mpas_pool_begin_iteration(analysisMemberList)
      do while ( mpas_pool_get_next_member(analysisMemberList, poolItr) 
         nameLength = len_trim(poolItr % memberName)
         configName = 'config_AM_' // poolItr % memberName(1:nameLength)
         call mpas_pool_get_config(domain % configs, configName, config_

         if ( poolItr % memberName(1:nameLength) == 'mixedLayerHeatBudge
            call mpas_log_write( &
               'Cannot run mixed layer heat budget AM without config_com
                MPAS_LOG_WARN)
            config_AM_enable = .false.
         end if

         if ( config_AM_enable ) then
#ifdef MPAS_DEBUG
            call mpas_log_write( '      Initializing AM ' // poolItr % m
#endif
            timerName = trim(initTimerPrefix) // poolItr % memberName(1:
            call mpas_timer_start(timerName)
            call ocn_init_analysis_members(domain, poolItr % memberName,
            err = ior(err, err_tmp)

            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            call mpas_pool_get_config(domain % configs, configName, conf

            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            call mpas_pool_get_config(domain % configs, configName, conf

            if ( config_AM_compute_interval == 'dt' ) then
               alarmTimeStep = mpas_get_clock_timestep(domain % clock, e
               call mpas_get_timeInterval(alarmTimeStep, timeString=conf
            end if

            ! Verify stream exists before trying to use output_interval
            if ( config_AM_output_stream /= 'none' ) then
               streamFound = .false.

               call mpas_stream_mgr_begin_iteration(domain % streamManag
               do while ( mpas_stream_mgr_get_next_stream(domain % strea
                  if ( trim(streamName) == trim(config_AM_output_stream)
                     streamFound = .true.
                  end if
               end do

               if ( .not. streamFound ) then
                  call mpas_log_write('Stream ' // trim(config_AM_output
               end if
            end if

            if ( config_AM_compute_interval == 'output_interval' .and. c
               call mpas_log_write('Analysis member has compute_interval
                                            'without an output stream.',
            end if

            if ( config_AM_compute_interval /= 'output_interval' ) then
               alarmName = poolItr % memberName(1:nameLength) // compute
               call mpas_set_timeInterval(alarmTimeStep, timeString=conf
               if ( config_AM_output_stream /= 'none' ) then
                  call MPAS_stream_mgr_get_property(domain % streamManag
                                                    MPAS_STREAM_PROPERTY
                  call mpas_set_time(referenceTime, dateTimeString=refer
               else
                  ! TODO FIXME I'm not sure what it's supposed to be
                  !            but 'file' is causing the code to fail
                  if (trim(config_start_time) == 'file') then
                    ! FIXME big kludge
                    call mpas_set_time(referenceTime, &
                      dateTimeString='0000-01-01_00:00:00', ierr=err_tmp
                  else
                    ! FIXME this is what it was without the if-else
                    !       I suppose it's supposed to actually read it 
                    !       the file first
                    call mpas_set_time(referenceTime, dateTimeString=con
                  end if

               end if
               call mpas_add_clock_alarm(domain % clock, alarmName, refe
               call mpas_reset_clock_alarm(domain % clock, alarmName, ie
            end if

            call mpas_timer_stop(timerName)
         end if
      end do

      call mpas_timer_stop('analysis_init')

   end subroutine ocn_analysis_init!}}}

!***********************************************************************
!
!  routine ocn_analysis_compute_startup
!
!> \brief   Driver for MPAS-Ocean analysis computations
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine calls all computation subroutines required for the
!>  MPAS-Ocean analysis driver.
!
!-----------------------------------------------------------------------

   subroutine ocn_analysis_compute_startup(domain, err)!{{{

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

      type (domain_type), intent(inout) :: domain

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

      integer :: timeLevel, err_tmp

      character (len=StrKIND) :: configName, timerName
      character (len=StrKIND), pointer :: config_AM_output_stream
      logical, pointer :: config_AM_enable, config_AM_write_on_startup, 
      type (mpas_pool_iterator_type) :: poolItr
      integer :: nameLength

      err = 0

      call mpas_timer_start('analysis_compute_startup')

      timeLevel=1

      call mpas_pool_begin_iteration(analysisMemberList)
      do while ( mpas_pool_get_next_member(analysisMemberList, poolItr) 
         nameLength = len_trim(poolItr % memberName)
         configName = 'config_AM_' // poolItr % memberName(1:nameLength)
         call mpas_pool_get_config(domain % configs, configName, config_

         if ( config_AM_enable ) then
            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            call mpas_pool_get_config(domain % configs, configName, conf
            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            call mpas_pool_get_config(domain % configs, configName, conf

            if ( config_AM_compute_on_startup ) then
               timerName = trim(computeStartupTimerPrefix) // poolItr % 
#ifdef MPAS_DEBUG
               call mpas_log_write( '      Computing AM ' // poolItr % m
#endif
               call mpas_timer_start(timerName)
               call ocn_compute_analysis_members(domain, timeLevel, pool
               call mpas_timer_stop(timerName)
               err = ior(err, err_tmp)
            end if

            if ( config_AM_write_on_startup ) then
               configName = 'config_AM_' // poolItr % memberName(1:nameL
               call mpas_pool_get_config(domain % configs, configName, c
               if ( config_AM_output_stream /= 'none' ) then
#ifdef MPAS_DEBUG
                  call mpas_log_write( '      Writing AM ' // poolItr % 
#endif
                  call mpas_stream_mgr_write(domain % streamManager, str
                                             forceWriteNow=.true., ierr=
               end if
            else
               if ( config_AM_write_on_startup ) then
                  call mpas_log_write('write_on_startup called without c
                     // poolItr % memberName(1:nameLength) // '. Skippin
               end if
            end if

            ! Reset configs to false, so we don't write or compute the s
            ! This ensures that these startup options are only done once
            if ( config_AM_compute_on_startup) then
              config_AM_compute_on_startup = .false.
            end if
            if ( config_AM_write_on_startup ) then
              config_AM_write_on_startup = .false.
            end if

         end if
      end do

      call mpas_timer_stop('analysis_compute_startup')

   end subroutine ocn_analysis_compute_startup!}}}

!***********************************************************************
!
!  routine ocn_analysis_precompute
!
!> \brief   Driver for MPAS-OCN analysis computations
!> \author  MPAS-Ocean/OCN development team
!> \date    November 2013
!> \details
!>  This routine calls all pre timestep computation subroutines
!>  required for the MPAS-OCN analysis driver.
!
!-----------------------------------------------------------------------

   subroutine ocn_analysis_precompute(domain, err)!{{{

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

      type (domain_type), intent(inout) :: domain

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

      integer :: timeLevel, err_tmp

      character (len=StrKIND) :: configName, alarmName, timerName
      character (len=StrKIND), pointer :: config_AM_output_stream, confi
      logical, pointer :: config_AM_enable
      type (mpas_pool_iterator_type) :: poolItr
      integer :: nameLength

      err = 0

      call mpas_timer_start('analysis_precompute', .false.)

      timeLevel=1

      call mpas_pool_begin_iteration(analysisMemberList)
      do while ( mpas_pool_get_next_member(analysisMemberList, poolItr) 
         nameLength = len_trim(poolItr % memberName)

         configName = 'config_AM_' // poolItr % memberName(1:nameLength)
         call mpas_pool_get_config(domain % configs, configName, config_

         if ( config_AM_enable ) then
            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            call mpas_pool_get_config(domain % configs, configName, conf
            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            call mpas_pool_get_config(domain % configs, configName, conf

            ! Build name of alarm for analysis member
            alarmName = poolItr % memberName(1:nameLength) // computeAla
            timerName = trim(precomputeTimerPrefix) // poolItr % memberN

            ! Compute analysis member just before output
            if ( config_AM_compute_interval == 'output_interval' .and. c
               if ( mpas_stream_mgr_ringing_alarms(domain % streamManage
                    streamID=config_AM_output_stream, direction=MPAS_STR
                  call mpas_timer_start(timerName, .false.)
                  call ocn_precompute_analysis_members(domain, timeLevel
                  call mpas_timer_stop(timerName)
               end if
            else if ( mpas_is_alarm_ringing(domain % clock, alarmName, i
               !call mpas_reset_clock_alarm(domain % clock, alarmName, i
               call mpas_timer_start(timerName, .false.)
               call ocn_precompute_analysis_members(domain, timeLevel, p
               call mpas_timer_stop(timerName)
            end if
         end if
      end do

      call mpas_timer_stop('analysis_precompute')

   end subroutine ocn_analysis_precompute!}}}

!***********************************************************************
!
!  routine ocn_analysis_compute
!
!> \brief   Driver for MPAS-Ocean analysis computations
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine calls all computation subroutines required for the
!>  MPAS-Ocean analysis driver.
!
!-----------------------------------------------------------------------

   subroutine ocn_analysis_compute(domain, err)!{{{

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

      type (domain_type), intent(inout) :: domain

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

      integer :: timeLevel, err_tmp

      character (len=StrKIND) :: configName, alarmName, timerName
      character (len=StrKIND), pointer :: config_AM_output_stream, confi
      logical, pointer :: config_AM_enable
      type (mpas_pool_iterator_type) :: poolItr
      integer :: nameLength

      err = 0

      call mpas_timer_start('analysis_compute')

      timeLevel=1

      call mpas_pool_begin_iteration(analysisMemberList)
      do while ( mpas_pool_get_next_member(analysisMemberList, poolItr) 
         nameLength = len_trim(poolItr % memberName)
         configName = 'config_AM_' // poolItr % memberName(1:nameLength)
         call mpas_pool_get_config(domain % configs, configName, config_

         if ( config_AM_enable ) then
            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            call mpas_pool_get_config(domain % configs, configName, conf
            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            call mpas_pool_get_config(domain % configs, configName, conf

            ! Build name of alarm for analysis member
            alarmName = poolItr % memberName(1:nameLength) // computeAla
            timerName = trim(computeTimerPrefix) // poolItr % memberName

            ! Compute analysis member just before output
            if ( config_AM_compute_interval == 'output_interval' .and. c
               if ( mpas_stream_mgr_ringing_alarms(domain % streamManage
                    direction=MPAS_STREAM_OUTPUT, ierr=err_tmp) ) then
#ifdef MPAS_DEBUG
                  call mpas_log_write( '      Computing AM ' // poolItr 
#endif
                  call mpas_timer_start(timerName)
                  call ocn_compute_analysis_members(domain, timeLevel, p
                  call mpas_timer_stop(timerName)
               end if
            else if ( mpas_is_alarm_ringing(domain % clock, alarmName, i
               call mpas_reset_clock_alarm(domain % clock, alarmName, ie
#ifdef MPAS_DEBUG
               call mpas_log_write( '      Computing AM ' // poolItr % m
#endif
               call mpas_timer_start(timerName)
               call ocn_compute_analysis_members(domain, timeLevel, pool
               call mpas_timer_stop(timerName)
            end if
         end if
      end do

      call mpas_timer_stop('analysis_compute')

   end subroutine ocn_analysis_compute!}}}

!***********************************************************************
!
!  routine ocn_analysis_restart
!
!> \brief   Save restart for MPAS-Ocean analysis driver
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine calls all subroutines required to prepare to save
!>  the restart state for the MPAS-Ocean analysis driver.
!
!-----------------------------------------------------------------------

   subroutine ocn_analysis_restart(domain, err)!{{{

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

      type (domain_type), intent(inout) :: domain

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

      integer :: err_tmp

      character (len=StrKIND) :: configName, timerName
      type (mpas_pool_iterator_type) :: poolItr
      logical, pointer :: config_AM_enable
      integer :: nameLength

      err = 0

      call mpas_timer_start('analysis_restart')

      call mpas_pool_begin_iteration(analysisMemberList)
      do while ( mpas_pool_get_next_member(analysisMemberList, poolItr) 
         nameLength = len_trim(poolItr % memberName)
         configName = 'config_AM_' // poolItr % memberName(1:nameLength)
         call mpas_pool_get_config(domain % configs, configName, config_

         if ( config_AM_enable ) then
#ifdef MPAS_DEBUG
            call mpas_log_write( '      Preparing AM ' // poolItr % memb
#endif
            timerName = trim(restartTimerPrefix) // poolItr % memberName
            call mpas_timer_start(timerName)
            call ocn_restart_analysis_members(domain, poolItr % memberNa
            err = ior(err, err_tmp)
            call mpas_timer_stop(timerName)
         end if
      end do

      call mpas_timer_stop('analysis_restart')

   end subroutine ocn_analysis_restart!}}}

!***********************************************************************
!
!  routine ocn_analysis_write
!
!> \brief   Driver for MPAS-Ocean analysis output
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine calls all output writing subroutines required for the
!>  MPAS-Ocean analysis driver.
!>  At this time this is just a stub, and all analysis output is written
!>  to the output file specified by config_output_name.
!
!-----------------------------------------------------------------------

   subroutine ocn_analysis_write(domain, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(in) :: domain

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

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

      integer :: err_tmp

      character (len=StrKIND) :: configName, timerName, outputTimeString
      character (len=StrKIND), pointer :: config_AM_output_stream
      character (len=StrKIND), pointer :: config_AM_backwardOffset, conf
      logical, pointer :: config_AM_enable
      type (mpas_pool_iterator_type) :: poolItr
      type (mpas_time_type) :: outputTime, nowTime
      type (mpas_timeinterval_type) :: offsetInt
      integer :: nameLength

      integer :: poolErrorLevel

      err = 0

      call mpas_timer_start('analysis_write')
      nowTime = mpas_get_clock_time(domain % clock, MPAS_NOW, ierr=err_t

      call mpas_pool_begin_iteration(analysisMemberList)
      do while ( mpas_pool_get_next_member(analysisMemberList, poolItr) 
         nameLength = len_trim(poolItr % memberName)
         configName = 'config_AM_' // poolItr % memberName(1:nameLength)
         call mpas_pool_get_config(domain % configs, configName, config_

         if ( config_AM_enable ) then

            poolErrorLevel = mpas_pool_get_error_level()
            call mpas_pool_set_error_level(MPAS_POOL_SILENT)

            nullify(config_AM_backwardOffset)
            nullify(config_AM_forwardOffset)
#ifdef MPAS_DEBUG
            call mpas_log_write( '      Writing AM ' // poolItr % member
#endif
            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            call mpas_pool_get_config(domain % configs, configName, conf
            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            call mpas_pool_get_config(domain % configs, configName, conf
            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            call mpas_pool_get_config(domain % configs, configName, conf

            call mpas_pool_set_error_level(poolErrorLevel)
            if ( config_AM_output_stream /= 'none' ) then
               timerName = trim(writeTimerPrefix) // poolItr % memberNam
               call mpas_timer_start(timerName)

               if ( associated(config_AM_backwardOffset) ) then
                  if ( associated(config_AM_forwardOffset) ) then
                     call mpas_log_write( 'Both backward and forward off
                        poolItr % memberName(1:nameLength), MPAS_LOG_WAR
                     call mpas_log_write( '         will only use backwa
                  end if
                  call mpas_set_timeinterval(offsetInt, timeString=confi
                  outputTime = nowTime - offsetInt
                  call mpas_get_time(outputTime, dateTimeString=outputTi
               else if ( associated(config_AM_forwardOffset) ) then
                  call mpas_set_timeinterval(offsetInt, timeString=confi
                  outputTime = nowTime + offsetInt
                  call mpas_stream_mgr_write(domain % streamManager, str
               else
                  outputTime = nowTime
               end if

               call mpas_get_time(outputTime, dateTimeString=outputTimeS
               call mpas_stream_mgr_write(domain % streamManager, stream
                  writeTime=outputTimeString, ierr=err_tmp)
               call mpas_timer_stop(timerName)
               timerName = trim(alarmTimerPrefix) // poolItr % memberNam
               call mpas_timer_start(timerName)
               call mpas_stream_mgr_reset_alarms(domain % streamManager,
               call mpas_timer_stop(timerName)
            end if
         end if
      end do

      call mpas_timer_stop('analysis_write')

   end subroutine ocn_analysis_write!}}}

!***********************************************************************
!
!  routine ocn_analysis_finalize
!
!> \brief   Finalize MPAS-Ocean analysis driver
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine calls all finalize routines required for the
!>  MPAS-Ocean analysis driver.
!
!-----------------------------------------------------------------------

   subroutine ocn_analysis_finalize(domain, err)!{{{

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

      type (domain_type), intent(inout) :: domain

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

      integer :: err_tmp

      character (len=StrKIND) :: configName, timerName
      logical, pointer :: config_AM_enable
      type (mpas_pool_iterator_type) :: poolItr
      integer :: nameLength

      err = 0

      call mpas_timer_start('analysis_finalize')

      call mpas_pool_begin_iteration(analysisMemberList)

      do while ( mpas_pool_get_next_member(analysisMemberList, poolItr) 
         nameLength = len_trim(poolItr % memberName)
         configName = 'config_AM_' // poolItr % memberName(1:nameLength)
         call mpas_pool_get_config(domain % configs, configName, config_

         if ( config_AM_enable ) then
#ifdef MPAS_DEBUG
            call mpas_log_write( '      Finalizing AM ' // poolItr % mem
#endif
            timerName = trim(finalizeTimerPrefix) // poolItr % memberNam
            call mpas_timer_start(timerName)
            call ocn_finalize_analysis_members(domain, poolItr % memberN
            err = ior(err, err_tmp)
            call mpas_timer_stop(timerName)
         end if
      end do

      call mpas_timer_stop('analysis_finalize')

   end subroutine ocn_analysis_finalize!}}}

!***********************************************************************
!
!  routine ocn_bootstrap_analysis_members
!
!> \brief Analysis member initialization driver
!> \author Doug Jacobsen
!> \date 07/01/2015
!> \details
!>  This private routine calls the correct init routine for each analysi
!
!-----------------------------------------------------------------------
   subroutine ocn_bootstrap_analysis_members(domain, analysisMemberName,
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code

      integer :: nameLength, err_tmp

      iErr = 0
      err_tmp = 0

      nameLength = len_trim(analysisMemberName)

      !if ( analysisMemberName(1:nameLength) == 'testComputeInterval' ) 
      !   call ocn_bootstrap_test_compute_interval(domain, err_tmp)
      if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsDaily' ) 
         call ocn_bootstrap_time_series_stats(domain, timeSeriesDailyTAG
           err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call ocn_bootstrap_time_series_stats(domain, timeSeriesMonthlyT
           err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsClim
         call ocn_bootstrap_time_series_stats(domain, timeSeriesClimatol
           err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsCust
         call ocn_bootstrap_time_series_stats(domain, timeSeriesCustomTA
           err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call ocn_bootstrap_time_series_stats(domain, timeSeriesMonthlyM
           err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call ocn_bootstrap_time_series_stats(domain, timeSeriesMonthlyM
           err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'pointwiseStats' ) t
         call ocn_bootstrap_pointwise_stats(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'transectTransport' 
        call ocn_init_transect_transport(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'conservationCheck' 
         call ocn_init_conservation_check(domain, err_tmp)
!     else if ( analysisMemberName(1:nameLength) == 'temPlate' ) then
!        call ocn_init_TEM_PLATE(domain, err_tmp)
      end if

      iErr = ior(iErr, err_tmp)

   end subroutine ocn_bootstrap_analysis_members!}}}

!***********************************************************************
!
!  routine ocn_init_analysis_members
!
!> \brief Analysis member initialization driver
!> \author Doug Jacobsen
!> \date 07/01/2015
!> \details
!>  This private routine calls the correct init routine for each analysi
!
!-----------------------------------------------------------------------
   subroutine ocn_init_analysis_members(domain, analysisMemberName, iErr
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code

      integer :: nameLength, err_tmp

      iErr = 0
       err_tmp = 0

      nameLength = len_trim(analysisMemberName)

      if ( analysisMemberName(1:nameLength) == 'globalStats' ) then
         call ocn_init_global_stats(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'testComputeInterval
         call ocn_init_test_compute_interval(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'layerVolumeWeighted
         call ocn_init_layer_volume_weighted_averages(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'meridionalHeatTrans
         call ocn_init_meridional_heat_transport(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'okuboWeiss' ) then
         call ocn_init_okubo_weiss(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'surfaceAreaWeighted
         call ocn_init_surface_area_weighted_averages(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'waterMassCensus' ) 
         call ocn_init_water_mass_census(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'zonalMean' ) then
         call ocn_init_zonal_mean(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'highFrequencyOutput
         call ocn_init_high_frequency_output(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeFilters' ) then
         call ocn_init_time_filters(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'lagrPartTrack' ) th
         call ocn_init_lagrangian_particle_tracking(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'eliassenPalm' ) the
         call ocn_init_eliassen_palm(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'mixedLayerDepths' )
         call ocn_init_mixed_layer_depths(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'pointwiseStats' ) t
         call ocn_init_pointwise_stats(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'debugDiagnostics' )
         call ocn_init_debug_diagnostics(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'transectTransport' 
        call ocn_init_transect_transport(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'eddyProductVariable
        call ocn_init_eddy_product_variables(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'mocStreamfunction' 
         call ocn_init_moc_streamfunction(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'oceanHeatContent' )
         call ocn_init_ocean_heat_content(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'mixedLayerHeatBudge
         call ocn_init_mixed_layer_heat_budget(domain,err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'sedimentFluxIndex' 
         call ocn_init_sediment_flux_index(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'sedimentTransport' 
         call ocn_init_sediment_transport(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'harmonicAnalysis' )
        call ocn_init_harmonic_analysis(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'conservationCheck' 
         call ocn_init_conservation_check(domain, err_tmp)
!     else if ( analysisMemberName(1:nameLength) == 'temPlate' ) then
!        call ocn_init_TEM_PLATE(domain, err_tmp)
      ! rpn is third to last
      else if ( analysisMemberName(1:nameLength) == 'rpnCalculator' ) th
         call ocn_init_rpn_calculator(domain, err_tmp)
      ! regional is second to last
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsDaily'
         call ocn_init_regional_stats(domain, regionalStatsDailyTAG, err
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsMonthl
         call ocn_init_regional_stats(domain, regionalStatsMonthlyTAG, e
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsWeekly
         call ocn_init_regional_stats(domain, regionalStatsWeeklyTAG, er
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsCustom
         call ocn_init_regional_stats(domain, regionalStatsCustomTAG, er
      ! time is last
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsDail
         call ocn_init_time_series_stats(domain, timeSeriesDailyTAG, err
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call ocn_init_time_series_stats(domain, timeSeriesMonthlyTAG, e
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsClim
         call ocn_init_time_series_stats(domain, timeSeriesClimatologyTA
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsCust
         call ocn_init_time_series_stats(domain, timeSeriesCustomTAG, er
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call ocn_init_time_series_stats(domain, timeSeriesMonthlyMinTAG
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call ocn_init_time_series_stats(domain, timeSeriesMonthlyMaxTAG
      end if

      iErr = ior(iErr, err_tmp)

   end subroutine ocn_init_analysis_members!}}}

!***********************************************************************
!
!  routine ocn_precompute_analysis_members
!
!> \brief Analysis member compute driver
!> \author Adrian K. Turner
!> \date 09/09/2015
!> \details
!>  This private routine calls the correct precompute routine for each a
!
!-----------------------------------------------------------------------
   subroutine ocn_precompute_analysis_members(domain, timeLevel, analysi
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      integer, intent(in) :: timeLevel !< Input: Time level to compute w
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code
      integer :: nameLength, err_tmp

      iErr = 0
      err_tmp = 0 ! needed since time series stats is commented out

      nameLength = len_trim(analysisMemberName)

      if ( analysisMemberName(1:nameLength) == 'conservationCheck' ) the
         call ocn_precompute_conservation_check(domain, timeLevel, err_t
      end if

      iErr = ior(iErr, err_tmp)

   end subroutine ocn_precompute_analysis_members!}}}

!***********************************************************************
!
!  routine ocn_compute_analysis_members
!
!> \brief Analysis member compute driver
!> \author Doug Jacobsen
!> \date 07/01/2015
!> \details
!>  This private routine calls the correct compute routine for each anal
!
!-----------------------------------------------------------------------
   subroutine ocn_compute_analysis_members(domain, timeLevel, analysisMe
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      integer, intent(in) :: timeLevel !< Input: Time level to compute w
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code

      integer :: nameLength, err_tmp

      iErr = 0
      err_tmp = 0
      nameLength = len_trim(analysisMemberName)

      if ( analysisMemberName(1:nameLength) == 'globalStats' ) then
         call ocn_compute_global_stats(domain, timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'testComputeInterval
         call ocn_compute_test_compute_interval(domain, timeLevel, err_t
      else if ( analysisMemberName(1:nameLength) == 'layerVolumeWeighted
         call ocn_compute_layer_volume_weighted_averages(domain, timeLev
      else if ( analysisMemberName(1:nameLength) == 'meridionalHeatTrans
         call ocn_compute_meridional_heat_transport(domain, timeLevel, e
      else if ( analysisMemberName(1:nameLength) == 'okuboWeiss' ) then
         call ocn_compute_okubo_weiss(domain, timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'surfaceAreaWeighted
         call ocn_compute_surface_area_weighted_averages(domain, timeLev
      else if ( analysisMemberName(1:nameLength) == 'waterMassCensus' ) 
         call ocn_compute_water_mass_census(domain, timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'zonalMean' ) then
         call ocn_compute_zonal_mean(domain, timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'highFrequencyOutput
         call ocn_compute_high_frequency_output(domain, timeLevel, err_t
      else if ( analysisMemberName(1:nameLength) == 'timeFilters' ) then
         call ocn_compute_time_filters(domain, timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'lagrPartTrack' ) th
         call ocn_compute_lagrangian_particle_tracking(domain, timeLevel
      else if ( analysisMemberName(1:nameLength) == 'eliassenPalm' ) the
         call ocn_compute_eliassen_palm(domain, timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'mixedLayerDepths' )
         call ocn_compute_mixed_layer_depths(domain, timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'pointwiseStats' ) t
         call ocn_compute_pointwise_stats(domain, timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'debugDiagnostics' )
         call ocn_compute_debug_diagnostics(domain, timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'transectTransport' 
        call ocn_compute_transect_transport(domain, timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'eddyProductVariable
        call ocn_compute_eddy_product_variables(domain, timeLevel, err_t
      else if ( analysisMemberName(1:nameLength) == 'mocStreamfunction' 
         call ocn_compute_moc_streamfunction(domain, timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'oceanHeatContent' )
         call ocn_compute_ocean_heat_content(domain, timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'mixedLayerHeatBudge
         call ocn_compute_mixed_layer_heat_budget(domain, timeLevel, err
      else if ( analysisMemberName(1:nameLength) == 'sedimentFluxIndex' 
         call ocn_compute_sediment_flux_index(domain, timeLevel, err_tmp
      else if ( analysisMemberName(1:nameLength) == 'sedimentTransport' 
         call ocn_compute_sediment_transport(domain, timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'harmonicAnalysis' )
         call ocn_compute_harmonic_analysis(domain, timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'conservationCheck' 
         call ocn_compute_conservation_check(domain, timeLevel, err_tmp)
!     else if ( analysisMemberName(1:nameLength) == 'temPlate' ) then
!        call ocn_compute_TEM_PLATE(domain, timeLevel, err_tmp)
      ! rpn is third to last
      else if ( analysisMemberName(1:nameLength) == 'rpnCalculator' ) th
         call ocn_compute_rpn_calculator(domain, timeLevel, err_tmp)
      ! regional is second to last
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsDaily'
         call ocn_compute_regional_stats(domain, timeLevel, regionalStat
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsMonthl
         call ocn_compute_regional_stats(domain, timeLevel, regionalStat
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsWeekly
         call ocn_compute_regional_stats(domain, timeLevel, regionalStat
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsCustom
         call ocn_compute_regional_stats(domain, timeLevel, regionalStat
      ! time is last
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsDail
         call ocn_compute_time_series_stats(domain, timeLevel, &
           timeSeriesDailyTAG, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call ocn_compute_time_series_stats(domain, timeLevel, &
           timeSeriesMonthlyTAG, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsClim
         call ocn_compute_time_series_stats(domain, timeLevel, &
           timeSeriesClimatologyTAG, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsCust
         call ocn_compute_time_series_stats(domain, timeLevel, &
           timeSeriesCustomTAG, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call ocn_compute_time_series_stats(domain, timeLevel, &
           timeSeriesMonthlyMinTAG, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call ocn_compute_time_series_stats(domain, timeLevel, &
           timeSeriesMonthlyMaxTAG, err_tmp)
      end if

      iErr = ior(iErr, err_tmp)

   end subroutine ocn_compute_analysis_members!}}}

!***********************************************************************
!
!  routine ocn_restart_analysis_members
!
!> \brief Analysis member restart driver
!> \author Doug Jacobsen
!> \date 07/01/2015
!> \details
!>  This private routine calls the correct restart routine for each anal
!
!-----------------------------------------------------------------------
   subroutine ocn_restart_analysis_members(domain, analysisMemberName, i
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code

      integer :: nameLength, err_tmp

      iErr = 0
      err_tmp = 0
      nameLength = len_trim(analysisMemberName)

      if ( analysisMemberName(1:nameLength) == 'globalStats' ) then
         call ocn_restart_global_stats(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'testComputeInterval
         call ocn_restart_test_compute_interval(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'layerVolumeWeighted
         call ocn_restart_layer_volume_weighted_averages(domain, err_tmp
      else if ( analysisMemberName(1:nameLength) == 'meridionalHeatTrans
         call ocn_restart_meridional_heat_transport(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'okuboWeiss' ) then
         call ocn_restart_okubo_weiss(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'surfaceAreaWeighted
         call ocn_restart_surface_area_weighted_averages(domain, err_tmp
      else if ( analysisMemberName(1:nameLength) == 'waterMassCensus' ) 
         call ocn_restart_water_mass_census(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'zonalMean' ) then
         call ocn_restart_zonal_mean(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'highFrequencyOutput
         call ocn_restart_high_frequency_output(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeFilters' ) then
         call ocn_restart_time_filters(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'lagrPartTrack' ) th
         call ocn_restart_lagrangian_particle_tracking(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'eliassenPalm' ) the
         call ocn_restart_eliassen_palm(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'mixedLayerDepths' )
         call ocn_restart_mixed_layer_depths(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'pointwiseStats' ) t
         call ocn_restart_pointwise_stats(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'debugDiagnostics' )
         call ocn_restart_debug_diagnostics(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'transectTransport' 
        call ocn_restart_transect_transport(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'eddyProductVariable
        call ocn_restart_eddy_product_variables(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'mocStreamfunction' 
         call ocn_restart_moc_streamfunction(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'oceanHeatContent' )
         call ocn_restart_ocean_heat_content(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'mixedLayerHeatBudge
         call ocn_restart_mixed_layer_heat_budget(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'sedimentFluxIndex' 
         call ocn_restart_sediment_flux_index(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'sedimentTransport' 
         call ocn_restart_sediment_transport(domain, err_tmp)
     else if ( analysisMemberName(1:nameLength) == 'harmonicAnalysis' ) 
        call ocn_restart_harmonic_analysis(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'conservationCheck' 
         call ocn_restart_conservation_check(domain, err_tmp)
!     else if ( analysisMemberName(1:nameLength) == 'temPlate' ) then
!        call ocn_restart_TEM_PLATE(domain, err_tmp)
      ! rpn is third to last
      else if ( analysisMemberName(1:nameLength) == 'rpnCalculator' ) th
         call ocn_restart_rpn_calculator(domain, err_tmp)
      ! regional is second to last
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsDaily'
         call ocn_restart_regional_stats(domain, regionalStatsDailyTAG, 
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsMonthl
         call ocn_restart_regional_stats(domain, regionalStatsMonthlyTAG
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsWeekly
         call ocn_restart_regional_stats(domain, regionalStatsWeeklyTAG,
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsCustom
         call ocn_restart_regional_stats(domain, regionalStatsCustomTAG,
      ! time is last
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsDail
         call ocn_restart_time_series_stats(domain, timeSeriesDailyTAG, 
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call ocn_restart_time_series_stats(domain, timeSeriesMonthlyTAG
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsClim
         call ocn_restart_time_series_stats(domain, timeSeriesClimatolog
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsCust
         call ocn_restart_time_series_stats(domain, timeSeriesCustomTAG,
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call ocn_restart_time_series_stats(domain, timeSeriesMonthlyMin
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call ocn_restart_time_series_stats(domain, timeSeriesMonthlyMax
      end if

      iErr = ior(iErr, err_tmp)

   end subroutine ocn_restart_analysis_members!}}}

!***********************************************************************
!
!  routine ocn_finalize_analysis_members
!
!> \brief Analysis member finalize driver
!> \author Doug Jacobsen
!> \date 07/01/2015
!> \details
!>  This private routine calls the correct finalize routine for each ana
!
!-----------------------------------------------------------------------
   subroutine ocn_finalize_analysis_members(domain, analysisMemberName, 
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code

      integer :: nameLength, err_tmp

      iErr = 0
      err_tmp = 0
      nameLength = len_trim(analysisMemberName)

      if ( analysisMemberName(1:nameLength) == 'globalStats' ) then
         call ocn_finalize_global_stats(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'testComputeInterval
         call ocn_finalize_test_compute_interval(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'layerVolumeWeighted
         call ocn_finalize_layer_volume_weighted_averages(domain, err_tm
      else if ( analysisMemberName(1:nameLength) == 'meridionalHeatTrans
         call ocn_finalize_meridional_heat_transport(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'okuboWeiss' ) then
         call ocn_finalize_okubo_weiss(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'surfaceAreaWeighted
         call ocn_finalize_surface_area_weighted_averages(domain, err_tm
      else if ( analysisMemberName(1:nameLength) == 'waterMassCensus' ) 
         call ocn_finalize_water_mass_census(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'zonalMean' ) then
         call ocn_finalize_zonal_mean(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'highFrequencyOutput
         call ocn_finalize_high_frequency_output(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeFilters' ) then
         call ocn_finalize_time_filters(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'lagrPartTrack' ) th
         call ocn_finalize_lagrangian_particle_tracking(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'eliassenPalm' ) the
         call ocn_finalize_eliassen_palm(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'mixedLayerDepths' )
         call ocn_finalize_mixed_layer_depths(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'pointwiseStats' ) t
         call ocn_finalize_pointwise_stats(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'debugDiagnostics' )
         call ocn_finalize_debug_diagnostics(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'transectTransport' 
        call ocn_finalize_transect_transport(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'eddyProductVariable
        call ocn_finalize_eddy_product_variables(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'mocStreamfunction' 
         call ocn_finalize_moc_streamfunction(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'oceanHeatContent' )
         call ocn_finalize_ocean_heat_content(domain,err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'mixedLayerHeatBudge
         call ocn_finalize_mixed_layer_heat_budget(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'sedimentFluxIndex' 
         call ocn_finalize_sediment_flux_index(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'sedimentTransport' 
         call ocn_finalize_sediment_transport(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'harmonicAnalysis' )
         call ocn_finalize_harmonic_analysis(domain, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'conservationCheck' 
         call ocn_finalize_conservation_check(domain, err_tmp)
!     else if ( analysisMemberName(1:nameLength) == 'temPlate' ) then
!        call ocn_finalize_TEM_PLATE(domain, err_tmp)
      ! rpn is third to last
      else if ( analysisMemberName(1:nameLength) == 'rpnCalculator' ) th
         call ocn_finalize_rpn_calculator(domain, err_tmp)
      ! regional is second to last
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsDaily'
         call ocn_finalize_regional_stats(domain, regionalStatsDailyTAG,
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsMonthl
         call ocn_finalize_regional_stats(domain, regionalStatsMonthlyTA
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsWeekly
         call ocn_finalize_regional_stats(domain, regionalStatsWeeklyTAG
      else if ( analysisMemberName(1:nameLength) == 'regionalStatsCustom
         call ocn_finalize_regional_stats(domain, regionalStatsCustomTAG
      ! time is last
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsDail
         call ocn_finalize_time_series_stats(domain, timeSeriesDailyTAG,
           err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call ocn_finalize_time_series_stats(domain, timeSeriesMonthlyTA
           err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsClim
         call ocn_finalize_time_series_stats(domain, timeSeriesClimatolo
           err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsCust
         call ocn_finalize_time_series_stats(domain, timeSeriesCustomTAG
           err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call ocn_finalize_time_series_stats(domain, timeSeriesMonthlyMi
           err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call ocn_finalize_time_series_stats(domain, timeSeriesMonthlyMa
           err_tmp)
      end if

      iErr = ior(iErr, err_tmp)

   end subroutine ocn_finalize_analysis_members!}}}

end module ocn_analysis_driver

! vim: foldmethod=marker
