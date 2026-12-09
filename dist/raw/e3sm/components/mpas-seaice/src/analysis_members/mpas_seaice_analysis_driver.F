!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_analysis_driver
!
!> \brief Driver for MPAS ocean analysis core
!> \author Mark Petersen
!> \date   November 2013
!> \details
!>  This is the driver for the MPAS ocean core.
!
!-----------------------------------------------------------------------

module seaice_analysis_driver

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_timekeeping
   use mpas_timer
   use mpas_stream_manager
   use mpas_log, only: mpas_log_write

   use seaice_high_frequency_output
   use seaice_temperatures
   use seaice_thicknesses
   use seaice_regional_statistics
   use seaice_ridging_diagnostics
   use seaice_conservation_check
   use seaice_geographical_vectors
   use seaice_load_balance
   use seaice_maximum_ice_presence
   use seaice_miscellaneous
   use seaice_area_variables
   use seaice_pond_diagnostics
   use seaice_ice_present
   use seaice_time_series_stats
   use seaice_pointwise_stats
   use seaice_unit_conversion
   use seaice_ice_shelves
!   use seaice_TEM_PLATE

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

   public :: seaice_analysis_setup_packages, &
             seaice_analysis_bootstrap, &
             seaice_analysis_init, &
             seaice_analysis_compute_startup, &
             seaice_analysis_precompute, &
             seaice_analysis_compute, &
             seaice_analysis_write, &
             seaice_analysis_restart, &
             seaice_analysis_finalize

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
   character (len=StrKIND), parameter :: timeSeriesClimatologyTAG = 'Cli
   character (len=StrKIND), parameter :: timeSeriesCustomTAG = 'Custom'

   type (mpas_pool_type), pointer :: analysisMemberList

!***********************************************************************

contains

!***********************************************************************
!
!  routine seaice_analysis_setup_packages
!
!> \brief   Setup packages for MPAS-Seaice analysis driver
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine is intended to configure the packages for all
!>   ocean analysis members.
!
!-----------------------------------------------------------------------

   subroutine seaice_analysis_setup_packages(configPool, packagePool, io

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
      call mpas_pool_add_config(analysisMemberList, 'highFrequencyOutput
      call mpas_pool_add_config(analysisMemberList, 'temperatures', 1)
      call mpas_pool_add_config(analysisMemberList, 'thicknesses', 1)
      call mpas_pool_add_config(analysisMemberList, 'regionalStatistics'
      call mpas_pool_add_config(analysisMemberList, 'ridgingDiagnostics'
      call mpas_pool_add_config(analysisMemberList, 'conservationCheck',
      call mpas_pool_add_config(analysisMemberList, 'geographicalVectors
      call mpas_pool_add_config(analysisMemberList, 'loadBalance', 1)
      call mpas_pool_add_config(analysisMemberList, 'maximumIcePresence'
      call mpas_pool_add_config(analysisMemberList, 'miscellaneous', 1)
      call mpas_pool_add_config(analysisMemberList, 'areaVariables', 1)
      call mpas_pool_add_config(analysisMemberList, 'pondDiagnostics', 1
      call mpas_pool_add_config(analysisMemberList, 'unitConversion', 1)
      call mpas_pool_add_config(analysisMemberList, 'pointwiseStats', 1)
      call mpas_pool_add_config(analysisMemberList, 'iceShelves', 1)
      call mpas_pool_add_config(analysisMemberList, 'icePresent', 1)
      call mpas_pool_add_config(analysisMemberList, 'timeSeriesStatsDail
      call mpas_pool_add_config(analysisMemberList, 'timeSeriesStatsMont
      call mpas_pool_add_config(analysisMemberList, 'timeSeriesStatsClim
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

   end subroutine seaice_analysis_setup_packages!}}}

!***********************************************************************
!
!  routine seaice_analysis_bootstrap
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

   subroutine seaice_analysis_bootstrap(domain, err)!{{{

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
      logical, pointer :: config_AM_enable, config_do_restart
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

      call mpas_pool_get_config(domain % configs, 'config_do_restart', c

      call mpas_pool_begin_iteration(analysisMemberList)
      do while ( mpas_pool_get_next_member(analysisMemberList, poolItr) 
         nameLength = len_trim(poolItr % memberName)
         configName = 'config_AM_' // poolItr % memberName(1:nameLength)

         call mpas_pool_get_config(domain % configs, configName, config_

         if ( config_AM_enable ) then
            timerName = trim(initReadTimerPrefix) // poolItr % memberNam
            call mpas_timer_start(timerName)

            !call mpas_log_write('      Bootstrapping AM ' // poolItr % 
            call seaice_bootstrap_analysis_members(domain, poolItr % mem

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
                  call mpas_log_write('MPAS-ocean: ERROR: Stream named '
                                      ''' does not exist in config for a
                                      trim(poolItr % memberName(1:nameLe
               end if
            end if

            ! Verify the input stream exists
            if ( associated(config_AM_input_stream) ) then
               if ( trim(config_AM_input_stream) == 'none' ) then
                  ! If the stream is set to 'none' nullify the config, s
                  nullify(config_AM_input_stream)
               else if ( .not. mpas_stream_mgr_stream_exists(domain % st
                  call mpas_log_write('MPAS-ocean: ERROR: Stream named '
                                      ''' does not exist in config for a
                                      trim(poolItr % memberName(1:nameLe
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

   end subroutine seaice_analysis_bootstrap!}}}

!***********************************************************************
!
!  routine seaice_analysis_init
!
!> \brief   Initialize MPAS-Seaice analysis driver
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine calls all initializations required for the
!>  MPAS-Seaice analysis driver.
!
!-----------------------------------------------------------------------

   subroutine seaice_analysis_init(domain, err)!{{{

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

      call mpas_timer_start('analysis_init')

      call mpas_pool_begin_iteration(analysisMemberList)
      do while ( mpas_pool_get_next_member(analysisMemberList, poolItr) 
         nameLength = len_trim(poolItr % memberName)
         configName = 'config_AM_' // poolItr % memberName(1:nameLength)
         call mpas_pool_get_config(domain % configs, configName, config_

         if ( config_AM_enable ) then
            !call mpas_log_write('      Initializing AM ' // poolItr % m
            timerName = trim(initTimerPrefix) // poolItr % memberName(1:
            call mpas_timer_start(timerName)
            call seaice_init_analysis_members(domain, poolItr % memberNa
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
                  call mpas_log_write('MPAS-ocean: ERROR: Stream ' // tr
                                      ' does not exist. Exiting...', MPA
               end if
            end if

            if ( config_AM_compute_interval == 'output_interval' .and. c
               call mpas_log_write('MPAS-ocean: ERROR: Analysis member h
                                   'without an output stream.', MPAS_LOG
            end if

            if ( config_AM_compute_interval /= 'output_interval' ) then
               alarmName = poolItr % memberName(1:nameLength) // compute
               call mpas_set_timeInterval(alarmTimeStep, timeString=conf
               if ( config_AM_output_stream /= 'none' ) then
                  call MPAS_stream_mgr_get_property(domain % streamManag
                                                    MPAS_STREAM_PROPERTY
                  call mpas_set_time(referenceTime, dateTimeString=refer
               else
                  call mpas_pool_get_config(domain % configs, 'config_st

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

   end subroutine seaice_analysis_init!}}}

!***********************************************************************
!
!  routine seaice_analysis_compute_startup
!
!> \brief   Driver for MPAS-Seaice analysis computations
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine calls all computation subroutines required for the
!>  MPAS-Seaice analysis driver.
!
!-----------------------------------------------------------------------

   subroutine seaice_analysis_compute_startup(domain, err)!{{{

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
               !call mpas_log_write('      Computing AM ' // poolItr % m
               call mpas_timer_start(timerName)
               call seaice_compute_analysis_members(domain, timeLevel, p
               call mpas_timer_stop(timerName)
               err = ior(err, err_tmp)
            end if

            if ( config_AM_write_on_startup ) then
               configName = 'config_AM_' // poolItr % memberName(1:nameL
               call mpas_pool_get_config(domain % configs, configName, c
               if ( config_AM_output_stream /= 'none' ) then
                  !call mpas_log_write('      Writing AM ' // poolItr % 
                  call mpas_stream_mgr_write(domain % streamManager, str
                                             forceWriteNow=.true., ierr=
               end if
               if (.not. config_AM_compute_on_startup) then
                  call mpas_log_write(' *** WARNING: write_on_startup ca
                    // poolItr % memberName(1:nameLength) // '.')
               end if
            end if
         end if
      end do

      call mpas_timer_stop('analysis_compute_startup')

   end subroutine seaice_analysis_compute_startup!}}}

!***********************************************************************
!
!  routine seaice_analysis_precompute
!
!> \brief   Driver for MPAS-Seaice analysis computations
!> \author  MPAS-Seaice/Seaice development team
!> \date    November 2013
!> \details
!>  This routine calls all pre timestep computation subroutines
!>  required for the MPAS-Seaice analysis driver.
!
!-----------------------------------------------------------------------

   subroutine seaice_analysis_precompute(domain, err)!{{{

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
                  call seaice_precompute_analysis_members(domain, timeLe
                  call mpas_timer_stop(timerName)
               end if
            else if ( mpas_is_alarm_ringing(domain % clock, alarmName, i
               !call mpas_reset_clock_alarm(domain % clock, alarmName, i
               call mpas_timer_start(timerName, .false.)
               call seaice_precompute_analysis_members(domain, timeLevel
               call mpas_timer_stop(timerName)
            end if
         end if
      end do

      call mpas_timer_stop('analysis_precompute')

   end subroutine seaice_analysis_precompute!}}}

!***********************************************************************
!
!  routine seaice_analysis_compute
!
!> \brief   Driver for MPAS-Seaice analysis computations
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine calls all computation subroutines required for the
!>  MPAS-Seaice analysis driver.
!
!-----------------------------------------------------------------------

   subroutine seaice_analysis_compute(domain, err)!{{{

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
                  !call mpas_log_write('      Computing AM ' // poolItr 
                  call mpas_timer_start(timerName)
                  call seaice_compute_analysis_members(domain, timeLevel
                  call mpas_timer_stop(timerName)
               end if
            else if ( mpas_is_alarm_ringing(domain % clock, alarmName, i
               call mpas_reset_clock_alarm(domain % clock, alarmName, ie
               !call mpas_log_write('      Computing AM ' // poolItr % m
               call mpas_timer_start(timerName)
               call seaice_compute_analysis_members(domain, timeLevel, p
               call mpas_timer_stop(timerName)
            end if
         end if
      end do

      call mpas_timer_stop('analysis_compute')

   end subroutine seaice_analysis_compute!}}}

!***********************************************************************
!
!  routine seaice_analysis_restart
!
!> \brief   Save restart for MPAS-Seaice analysis driver
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine calls all subroutines required to prepare to save
!>  the restart state for the MPAS-Seaice analysis driver.
!
!-----------------------------------------------------------------------

   subroutine seaice_analysis_restart(domain, err)!{{{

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
            !call mpas_log_write('      Preparing AM ' // poolItr % memb
            timerName = trim(restartTimerPrefix) // poolItr % memberName
            call mpas_timer_start(timerName)
            call seaice_restart_analysis_members(domain, poolItr % membe
            err = ior(err, err_tmp)
            call mpas_timer_stop(timerName)
         end if
      end do

      call mpas_timer_stop('analysis_restart')

   end subroutine seaice_analysis_restart!}}}

!***********************************************************************
!
!  routine seaice_analysis_write
!
!> \brief   Driver for MPAS-Seaice analysis output
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine calls all output writing subroutines required for the
!>  MPAS-Seaice analysis driver.
!>  At this time this is just a stub, and all analysis output is written
!>  to the output file specified by config_output_name.
!
!-----------------------------------------------------------------------

   subroutine seaice_analysis_write(domain, err)!{{{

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
            !call mpas_log_write('      Writing AM ' // poolItr % member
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
                     call mpas_log_write( &
                          'Both backward and forward offsets are set for
                          MPAS_LOG_WARN)
                     call mpas_log_write('         will only use backwar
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
               call mpas_stream_mgr_write(domain % streamManager, &
                    streamID=config_AM_output_stream, writeTime=outputTi
               call mpas_timer_stop(timerName)
               timerName = trim(alarmTimerPrefix) // poolItr % memberNam
               call mpas_timer_start(timerName)
               call mpas_stream_mgr_reset_alarms(domain % streamManager,
               call mpas_timer_stop(timerName)
            end if
         end if
      end do

      call mpas_timer_stop('analysis_write')

   end subroutine seaice_analysis_write!}}}

!***********************************************************************
!
!  routine seaice_analysis_finalize
!
!> \brief   Finalize MPAS-Seaice analysis driver
!> \author  Mark Petersen
!> \date    November 2013
!> \details
!>  This routine calls all finalize routines required for the
!>  MPAS-Seaice analysis driver.
!
!-----------------------------------------------------------------------

   subroutine seaice_analysis_finalize(domain, err)!{{{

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
            !call mpas_log_write('      Finalizing AM ' // poolItr % mem
            timerName = trim(finalizeTimerPrefix) // poolItr % memberNam
            call mpas_timer_start(timerName)
            call seaice_finalize_analysis_members(domain, poolItr % memb
            err = ior(err, err_tmp)
            call mpas_timer_stop(timerName)
         end if
      end do

      call mpas_timer_stop('analysis_finalize')

   end subroutine seaice_analysis_finalize!}}}

!***********************************************************************
!
!  routine seaice_bootstrap_analysis_members
!
!> \brief Analysis member initialization driver
!> \author Doug Jacobsen
!> \date 07/01/2015
!> \details
!>  This private routine calls the correct init routine for each analysi
!
!-----------------------------------------------------------------------
   subroutine seaice_bootstrap_analysis_members(domain, analysisMemberNa
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code

      integer :: nameLength, err_tmp

      iErr = 0
      err_tmp = 0

      nameLength = len_trim(analysisMemberName)

      if ( analysisMemberName(1:nameLength) == 'highFrequencyOutput' ) t
         call seaice_bootstrap_high_frequency_output(domain, '', err_tmp
      else if ( analysisMemberName(1:nameLength) == 'temperatures' ) the
         call seaice_bootstrap_temperatures(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'thicknesses' ) then
         call seaice_bootstrap_thicknesses(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'regionalStatistics'
         call seaice_bootstrap_regional_statistics(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'ridgingDiagnostics'
         call seaice_bootstrap_ridging_diagnostics(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'conservationCheck' 
         call seaice_bootstrap_conservation_check(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'geographicalVectors
         call seaice_bootstrap_geographical_vectors(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'loadBalance' ) then
         call seaice_bootstrap_load_balance(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'maximumIcePresence'
         call seaice_bootstrap_maximum_ice_presence(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'miscellaneous' ) th
         call seaice_bootstrap_miscellaneous(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'areaVariables' ) th
         call seaice_bootstrap_area_variables(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'pondDiagnostics' ) 
         call seaice_bootstrap_pond_diagnostics(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'pointwiseStats' ) t
         call seaice_bootstrap_pointwise_stats(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'unitConversion' ) t
         call seaice_bootstrap_unit_conversion(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'iceShelves' ) then
         call seaice_bootstrap_ice_shelves(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'icePresent' ) then
         call seaice_bootstrap_ice_present(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsDail
         call seaice_bootstrap_time_series_stats(domain, timeSeriesDaily
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call seaice_bootstrap_time_series_stats(domain, timeSeriesMonth
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsClim
         call seaice_bootstrap_time_series_stats(domain, timeSeriesClima
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsCust
         call seaice_bootstrap_time_series_stats(domain, timeSeriesCusto
!     else if ( analysisMemberName(1:nameLength) == 'surfaceAreaWeighted
!        call seaice_bootstrap_surface_area_weighted_averages(domain, ''
!     else if ( analysisMemberName(1:nameLength) == 'TEMPLATE' ) then
!        call seaice_bootstrap_TEMP_LATE(domain, '', err_tmp)
      end if

      iErr = ior(iErr, err_tmp)

   end subroutine seaice_bootstrap_analysis_members!}}}

!***********************************************************************
!
!  routine seaice_init_analysis_members
!
!> \brief Analysis member initialization driver
!> \author Doug Jacobsen
!> \date 07/01/2015
!> \details
!>  This private routine calls the correct init routine for each analysi
!
!-----------------------------------------------------------------------
   subroutine seaice_init_analysis_members(domain, analysisMemberName, i
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code

      integer :: nameLength, err_tmp

      iErr = 0

      nameLength = len_trim(analysisMemberName)

      if ( analysisMemberName(1:nameLength) == 'highFrequencyOutput' ) t
         call seaice_init_high_frequency_output(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'temperatures' ) the
         call seaice_init_temperatures(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'thicknesses' ) then
         call seaice_init_thicknesses(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'regionalStatistics'
         call seaice_init_regional_statistics(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'ridgingDiagnostics'
         call seaice_init_ridging_diagnostics(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'conservationCheck' 
         call seaice_init_conservation_check(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'geographicalVectors
         call seaice_init_geographical_vectors(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'loadBalance' ) then
         call seaice_init_load_balance(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'maximumIcePresence'
         call seaice_init_maximum_ice_presence(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'miscellaneous' ) th
         call seaice_init_miscellaneous(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'areaVariables' ) th
         call seaice_init_area_variables(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'pondDiagnostics' ) 
         call seaice_init_pond_diagnostics(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'pointwiseStats' ) t
         call seaice_init_pointwise_stats(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'unitConversion' ) t
         call seaice_init_unit_conversion(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'iceShelves' ) then
         call seaice_init_ice_shelves(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'icePresent' ) then
         call seaice_init_ice_present(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsDail
         call seaice_init_time_series_stats(domain, timeSeriesDailyTAG, 
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call seaice_init_time_series_stats(domain, timeSeriesMonthlyTAG
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsClim
         call seaice_init_time_series_stats(domain, timeSeriesClimatolog
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsCust
         call seaice_init_time_series_stats(domain, timeSeriesCustomTAG,
!     else if ( analysisMemberName(1:nameLength) == 'surfaceAreaWeighted
!        call seaice_init_surface_area_weighted_averages(domain, '', err
!     else if ( analysisMemberName(1:nameLength) == 'TEMPLATE' ) then
!        call seaice_init_TEMP_LATE(domain, '', err_tmp)
      end if

      iErr = ior(iErr, err_tmp)

   end subroutine seaice_init_analysis_members!}}}

!***********************************************************************
!
!  routine seaice_precompute_analysis_members
!
!> \brief Analysis member compute driver
!> \author Adrian K. Turner
!> \date 09/09/2015
!> \details
!>  This private routine calls the correct precompute routine for each a
!
!-----------------------------------------------------------------------
   subroutine seaice_precompute_analysis_members(domain, timeLevel, anal
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      integer, intent(in) :: timeLevel !< Input: Time level to compute w
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code

      integer :: nameLength, err_tmp

      iErr = 0

      err_tmp = 0 ! needed since time series stats is commented out

      nameLength = len_trim(analysisMemberName)

      if ( analysisMemberName(1:nameLength) == 'highFrequencyOutput' ) t
         call seaice_precompute_high_frequency_output(domain, '', timeLe
      else if ( analysisMemberName(1:nameLength) == 'temperatures' ) the
         call seaice_precompute_temperatures(domain, '', timeLevel, err_
      else if ( analysisMemberName(1:nameLength) == 'thicknesses' ) then
         call seaice_precompute_thicknesses(domain, '', timeLevel, err_t
      else if ( analysisMemberName(1:nameLength) == 'regionalStatistics'
         call seaice_precompute_regional_statistics(domain, '', timeLeve
      else if ( analysisMemberName(1:nameLength) == 'ridgingDiagnostics'
         call seaice_precompute_ridging_diagnostics(domain, '', timeLeve
      else if ( analysisMemberName(1:nameLength) == 'conservationCheck' 
         call seaice_precompute_conservation_check(domain, '', timeLevel
      else if ( analysisMemberName(1:nameLength) == 'geographicalVectors
         call seaice_precompute_geographical_vectors(domain, '', timeLev
      else if ( analysisMemberName(1:nameLength) == 'loadBalance' ) then
         call seaice_precompute_load_balance(domain, '', timeLevel, err_
      else if ( analysisMemberName(1:nameLength) == 'maximumIcePresence'
         call seaice_precompute_maximum_ice_presence(domain, '', timeLev
      else if ( analysisMemberName(1:nameLength) == 'miscellaneous' ) th
         call seaice_precompute_miscellaneous(domain, '', timeLevel, err
      else if ( analysisMemberName(1:nameLength) == 'areaVariables' ) th
         call seaice_precompute_area_variables(domain, '', timeLevel, er
      else if ( analysisMemberName(1:nameLength) == 'pondDiagnostics' ) 
         call seaice_precompute_pond_diagnostics(domain, '', timeLevel, 
      else if ( analysisMemberName(1:nameLength) == 'pointwiseStats' ) t
         call seaice_precompute_pointwise_stats(domain, '', timeLevel, e
      else if ( analysisMemberName(1:nameLength) == 'unitConversion' ) t
         call seaice_precompute_unit_conversion(domain, '', timeLevel, e
      else if ( analysisMemberName(1:nameLength) == 'iceShelves' ) then
         call seaice_precompute_ice_shelves(domain, '', timeLevel, err_t
      else if ( analysisMemberName(1:nameLength) == 'icePresent' ) then
         call seaice_precompute_ice_present(domain, '', timeLevel, err_t
      !else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsDai
      !   call seaice_precompute_time_series_stats(domain, timeSeriesDai
      !else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMon
      !   call seaice_precompute_time_series_stats(domain, timeSeriesMon
      !else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsCli
      !   call seaice_precompute_time_series_stats(domain, timeSeriesCli
      !else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsCus
      !   call seaice_precompute_time_series_stats(domain, timeSeriesCus
!     else if ( analysisMemberName(1:nameLength) == 'surfaceAreaWeighted
!        call seaice_precompute_surface_area_weighted_averages(domain, '
!     else if ( analysisMemberName(1:nameLength) == 'TEMPLATE' ) then
!        call seaice_precompute_TEMP_LATE(domain, '', timeLevel, err_tmp
      end if

      iErr = ior(iErr, err_tmp)

   end subroutine seaice_precompute_analysis_members!}}}

!***********************************************************************
!
!  routine seaice_compute_analysis_members
!
!> \brief Analysis member compute driver
!> \author Doug Jacobsen
!> \date 07/01/2015
!> \details
!>  This private routine calls the correct compute routine for each anal
!
!-----------------------------------------------------------------------
   subroutine seaice_compute_analysis_members(domain, timeLevel, analysi
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      integer, intent(in) :: timeLevel !< Input: Time level to compute w
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code

      integer :: nameLength, err_tmp

      iErr = 0

      nameLength = len_trim(analysisMemberName)

      if ( analysisMemberName(1:nameLength) == 'highFrequencyOutput' ) t
         call seaice_compute_high_frequency_output(domain, '', timeLevel
      else if ( analysisMemberName(1:nameLength) == 'temperatures' ) the
         call seaice_compute_temperatures(domain, '', timeLevel, err_tmp
      else if ( analysisMemberName(1:nameLength) == 'thicknesses' ) then
         call seaice_compute_thicknesses(domain, '', timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'regionalStatistics'
         call seaice_compute_regional_statistics(domain, '', timeLevel, 
      else if ( analysisMemberName(1:nameLength) == 'ridgingDiagnostics'
         call seaice_compute_ridging_diagnostics(domain, '', timeLevel, 
      else if ( analysisMemberName(1:nameLength) == 'conservationCheck' 
         call seaice_compute_conservation_check(domain, '', timeLevel, e
      else if ( analysisMemberName(1:nameLength) == 'geographicalVectors
         call seaice_compute_geographical_vectors(domain, '', timeLevel,
      else if ( analysisMemberName(1:nameLength) == 'loadBalance' ) then
         call seaice_compute_load_balance(domain, '', timeLevel, err_tmp
      else if ( analysisMemberName(1:nameLength) == 'maximumIcePresence'
         call seaice_compute_maximum_ice_presence(domain, '', timeLevel,
      else if ( analysisMemberName(1:nameLength) == 'miscellaneous' ) th
         call seaice_compute_miscellaneous(domain, '', timeLevel, err_tm
      else if ( analysisMemberName(1:nameLength) == 'areaVariables' ) th
         call seaice_compute_area_variables(domain, '', timeLevel, err_t
      else if ( analysisMemberName(1:nameLength) == 'pondDiagnostics' ) 
         call seaice_compute_pond_diagnostics(domain, '', timeLevel, err
      else if ( analysisMemberName(1:nameLength) == 'pointwiseStats' ) t
         call seaice_compute_pointwise_stats(domain, '', timeLevel, err_
      else if ( analysisMemberName(1:nameLength) == 'unitConversion' ) t
         call seaice_compute_unit_conversion(domain, '', timeLevel, err_
      else if ( analysisMemberName(1:nameLength) == 'iceShelves' ) then
         call seaice_compute_ice_shelves(domain, '', timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'icePresent' ) then
         call seaice_compute_ice_present(domain, '', timeLevel, err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsDail
         call seaice_compute_time_series_stats(domain, timeLevel, timeSe
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call seaice_compute_time_series_stats(domain, timeLevel, timeSe
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsClim
         call seaice_compute_time_series_stats(domain, timeLevel, timeSe
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsCust
         call seaice_compute_time_series_stats(domain, timeLevel, timeSe
!     else if ( analysisMemberName(1:nameLength) == 'surfaceAreaWeighted
!        call seaice_compute_surface_area_weighted_averages(domain, '', 
!     else if ( analysisMemberName(1:nameLength) == 'TEMPLATE' ) then
!        call seaice_compute_TEMP_LATE(domain, '', timeLevel, err_tmp)
      end if

      iErr = ior(iErr, err_tmp)

   end subroutine seaice_compute_analysis_members!}}}

!***********************************************************************
!
!  routine seaice_restart_analysis_members
!
!> \brief Analysis member restart driver
!> \author Doug Jacobsen
!> \date 07/01/2015
!> \details
!>  This private routine calls the correct restart routine for each anal
!
!-----------------------------------------------------------------------
   subroutine seaice_restart_analysis_members(domain, analysisMemberName
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code

      integer :: nameLength, err_tmp

      iErr = 0

      nameLength = len_trim(analysisMemberName)

      if ( analysisMemberName(1:nameLength) == 'highFrequencyOutput' ) t
         call seaice_restart_high_frequency_output(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'temperatures' ) the
         call seaice_restart_temperatures(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'thicknesses' ) then
         call seaice_restart_thicknesses(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'regionalStatistics'
         call seaice_restart_regional_statistics(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'ridgingDiagnostics'
         call seaice_restart_ridging_diagnostics(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'conservationCheck' 
         call seaice_restart_conservation_check(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'geographicalVectors
         call seaice_restart_geographical_vectors(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'loadBalance' ) then
         call seaice_restart_load_balance(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'maximumIcePresence'
         call seaice_restart_maximum_ice_presence(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'miscellaneous' ) th
         call seaice_restart_miscellaneous(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'areaVariables' ) th
         call seaice_restart_area_variables(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'pondDiagnostics' ) 
         call seaice_restart_pond_diagnostics(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'pointwiseStats' ) t
         call seaice_restart_pointwise_stats(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'unitConversion' ) t
         call seaice_restart_unit_conversion(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'iceShelves' ) then
         call seaice_restart_ice_shelves(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'icePresent' ) then
         call seaice_restart_ice_present(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsDail
         call seaice_restart_time_series_stats(domain, timeSeriesDailyTA
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call seaice_restart_time_series_stats(domain, timeSeriesMonthly
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsClim
         call seaice_restart_time_series_stats(domain, timeSeriesClimato
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsCust
         call seaice_restart_time_series_stats(domain, timeSeriesCustomT
!     else if ( analysisMemberName(1:nameLength) == 'surfaceAreaWeighted
!        call seaice_restart_surface_area_weighted_averages(domain, '', 
!     else if ( analysisMemberName(1:nameLength) == 'TEMPLATE' ) then
!        call seaice_restart_TEMP_LATE(domain, '', err_tmp)
      end if

      iErr = ior(iErr, err_tmp)

   end subroutine seaice_restart_analysis_members!}}}

!***********************************************************************
!
!  routine seaice_finalize_analysis_members
!
!> \brief Analysis member finalize driver
!> \author Doug Jacobsen
!> \date 07/01/2015
!> \details
!>  This private routine calls the correct finalize routine for each ana
!
!-----------------------------------------------------------------------
   subroutine seaice_finalize_analysis_members(domain, analysisMemberNam
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code

      integer :: nameLength, err_tmp

      iErr = 0

      nameLength = len_trim(analysisMemberName)

      if ( analysisMemberName(1:nameLength) == 'highFrequencyOutput' ) t
         call seaice_finalize_high_frequency_output(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'temperatures' ) the
         call seaice_finalize_temperatures(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'thicknesses' ) then
         call seaice_finalize_thicknesses(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'regionalStatistics'
         call seaice_finalize_regional_statistics(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'ridgingDiagnostics'
         call seaice_finalize_ridging_diagnostics(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'conservationCheck' 
         call seaice_finalize_conservation_check(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'geographicalVectors
         call seaice_finalize_geographical_vectors(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'loadBalance' ) then
         call seaice_finalize_load_balance(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'maximumIcePresence'
         call seaice_finalize_maximum_ice_presence(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'miscellaneous' ) th
         call seaice_finalize_miscellaneous(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'areaVariables' ) th
         call seaice_finalize_area_variables(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'pondDiagnostics' ) 
         call seaice_finalize_pond_diagnostics(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'pointwiseStats' ) t
         call seaice_finalize_pointwise_stats(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'unitConversion' ) t
         call seaice_finalize_unit_conversion(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'iceShelves' ) then
         call seaice_finalize_ice_shelves(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'icePresent' ) then
         call seaice_finalize_ice_present(domain, '', err_tmp)
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsDail
         call seaice_finalize_time_series_stats(domain, timeSeriesDailyT
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsMont
         call seaice_finalize_time_series_stats(domain, timeSeriesMonthl
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsClim
         call seaice_finalize_time_series_stats(domain, timeSeriesClimat
      else if ( analysisMemberName(1:nameLength) == 'timeSeriesStatsCust
         call seaice_finalize_time_series_stats(domain, timeSeriesCustom
!     else if ( analysisMemberName(1:nameLength) == 'surfaceAreaWeighted
!        call seaice_finalize_surface_area_weighted_averages(domain, '',
!     else if ( analysisMemberName(1:nameLength) == 'TEMPLATE' ) then
!        call seaice_finalize_TEMP_LATE(domain, '', err_tmp)
      end if

      iErr = ior(iErr, err_tmp)

   end subroutine seaice_finalize_analysis_members!}}}

end module seaice_analysis_driver

! vim: foldmethod=marker
