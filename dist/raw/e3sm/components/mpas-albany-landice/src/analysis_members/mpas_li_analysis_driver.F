! Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_analysis_driver
!
!> \brief Driver for MPAS Land Ice analysis members
!> \author S. Price
!> \date   9/10/2015
!> \details
!>  This is the driver for the MPAS Land Ice members.
!
!-----------------------------------------------------------------------

module li_analysis_driver

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_timekeeping
   use mpas_timer
   use mpas_stream_manager
   use mpas_abort

   use li_constants
   use li_global_stats
   use li_regional_stats
   use li_flux_gates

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

   public :: li_analysis_setup_packages, &
             li_analysis_init, &
             li_analysis_compute_startup, &
             li_analysis_compute, &
             li_analysis_write, &
             li_analysis_restart, &
             li_analysis_finalize

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------


   character (len=*), parameter :: initTimerPrefix = 'init_'
   character (len=*), parameter :: computeTimerPrefix = 'compute_'
   character (len=*), parameter :: writeTimerPrefix = 'write_'
   character (len=*), parameter :: alarmTimerPrefix = 'reset_alarm_'
   character (len=*), parameter :: restartTimerPrefix = 'restart_'
   character (len=*), parameter :: finalizeTimerPrefix = 'finalize_'
   character (len=*), parameter :: computeAlarmSuffix = 'CMPALRM'
   type (mpas_pool_type), pointer :: analysisMemberList

!***********************************************************************

contains

!***********************************************************************
!
!  routine li_analysis_setup_packages
!
!> \brief   Setup packages for MPAS-Land Ice analysis driver
!> \author S. Price
!> \date   9/10/2015
!> \details
!>  This routine is intended to configure the packages for all
!>   Land Ice analysis members.
!
!-----------------------------------------------------------------------

   subroutine li_analysis_setup_packages(configPool, packagePool, err)!{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: configPool
      type (mpas_pool_type), intent(in) :: packagePool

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

      err_tmp = 0
      err = 0

      call mpas_pool_create_pool(analysisMemberList)
      call mpas_pool_add_config(analysisMemberList, 'globalStats', 1)
      call mpas_pool_add_config(analysisMemberList, 'regionalStats', 1)
      call mpas_pool_add_config(analysisMemberList, 'fluxGates', 1)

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

   end subroutine li_analysis_setup_packages!}}}

!***********************************************************************
!
!  routine li_analysis_init
!
!> \brief   Initialize MPAS-Land Ice analysis driver
!> \author S. Price
!> \date   9/10/2015
!> \details
!>  This routine calls all initializations required for the
!>  MPAS-Land Ice analysis driver.
!
!-----------------------------------------------------------------------

   subroutine li_analysis_init(domain, err)!{{{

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

      err_tmp = 0
      err = 0

      call mpas_timer_start('analysis_init', .false.)

      call mpas_pool_begin_iteration(analysisMemberList)
      do while ( mpas_pool_get_next_member(analysisMemberList, poolItr) 
         nameLength = len_trim(poolItr % memberName)
         configName = 'config_AM_' // poolItr % memberName(1:nameLength)
         call mpas_pool_get_config(domain % configs, configName, config_

         if ( config_AM_enable ) then
            timerName = trim(initTimerPrefix) // poolItr % memberName(1:
            call mpas_timer_start(timerName, .false.)
            call li_init_analysis_members(domain, poolItr % memberName, 
            err = ior(err, err_tmp)
            if (err>0) call mpas_log_write("error in li_init_analysis_me

            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            call mpas_pool_get_config(domain % configs, configName, conf

            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            call mpas_pool_get_config(domain % configs, configName, conf

            if ( config_AM_compute_interval == 'dt' ) then
               alarmTimeStep = mpas_get_clock_timestep(domain % clock, e
               call mpas_get_timeInterval(alarmTimeStep, timeString=conf
            end if

            ! Verify stream exists before trying to use output_interval
            if ( config_AM_stream_name /= 'none' ) then
               streamFound = .false.

               call mpas_stream_mgr_begin_iteration(domain % streamManag
               do while ( mpas_stream_mgr_get_next_stream(domain % strea
                  if ( trim(streamName) == trim(config_AM_stream_name) )
                     streamFound = .true.
                  end if
               end do

               if ( .not. streamFound ) then
                  call mpas_dmpar_global_abort('MPAS-landice: ERROR: Str
                    // trim(config_AM_stream_name) // ' does not exist. 
               end if
            end if


            if ( config_AM_compute_interval /= 'output_interval' .and. c
               alarmName = poolItr % memberName(1:nameLength) // compute
               call mpas_set_timeInterval(alarmTimeStep, timeString=conf
               call MPAS_stream_mgr_get_property(domain % streamManager,
               MPAS_STREAM_PROPERTY_REF_TIME, referenceTimeString, err_t
               call mpas_set_time(referenceTime, dateTimeString=referenc
               call mpas_add_clock_alarm(domain % clock, alarmName, refe
               call mpas_reset_clock_alarm(domain % clock, alarmName, ie
            end if
            call mpas_timer_stop(timerName)
         end if
      end do

      call mpas_timer_stop('analysis_init')

   end subroutine li_analysis_init!}}}

!***********************************************************************
!
!  routine li_analysis_compute_startup
!
!> \brief   Driver for MPAS-Land Ice analysis computations
!> \author S. Price
!> \date   9/10/2015
!> \details
!>  This routine calls all computation subroutines required for the
!>  MPAS-Land Ice analysis driver.
!
!-----------------------------------------------------------------------

   subroutine li_analysis_compute_startup(domain, err)!{{{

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
      character (len=StrKIND), pointer :: config_AM_stream_name
      logical, pointer :: config_AM_enable, config_AM_write_on_startup, 
      type (mpas_pool_iterator_type) :: poolItr
      integer :: nameLength

      err_tmp = 0
      err = 0

      call mpas_timer_start('analysis_compute', .false.)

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
               timerName = trim(computeTimerPrefix) // poolItr % memberN
               call mpas_timer_start(timerName, .false.)
               call li_compute_analysis_members(domain, timeLevel, poolI
               call mpas_timer_stop(timerName)
               err = ior(err, err_tmp)

               if ( config_AM_write_on_startup ) then
                  configName = 'config_AM_' // poolItr % memberName(1:na
                  call mpas_pool_get_config(domain % configs, configName
                  if ( config_AM_stream_name /= 'none' ) then
                     call mpas_stream_mgr_write(domain % streamManager, 
                     forceWriteNow=.true., ierr=err_tmp)
                  end if
               end if
            else
               if ( config_AM_write_on_startup ) then
                  call mpas_log_write('write_on_startup called without c
                                        // poolItr % memberName(1:nameLe
               end if
            end if
         end if
      end do

      call mpas_timer_stop('analysis_compute')

   end subroutine li_analysis_compute_startup!}}}

!***********************************************************************
!
!  routine li_analysis_compute
!
!> \brief   Driver for MPAS-Land Ice analysis computations
!> \author S. Price
!> \date   9/10/2015
!> \details
!>  This routine calls all computation subroutines required for the
!>  MPAS-Land Ice analysis driver.
!
!-----------------------------------------------------------------------

   subroutine li_analysis_compute(domain, err)!{{{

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
      character (len=StrKIND), pointer :: config_AM_stream_name, config_
      logical, pointer :: config_AM_enable
      type (mpas_pool_iterator_type) :: poolItr
      integer :: nameLength

      err_tmp = 0
      err = 0

      call mpas_timer_start('analysis_compute', .false.)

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
                  call mpas_timer_start(timerName, .false.)
                  call li_compute_analysis_members(domain, timeLevel, po
                  call mpas_timer_stop(timerName)
               end if
            else if ( mpas_is_alarm_ringing(domain % clock, alarmName, i
               call mpas_reset_clock_alarm(domain % clock, alarmName, ie
               call mpas_timer_start(timerName, .false.)
               call li_compute_analysis_members(domain, timeLevel, poolI
               call mpas_timer_stop(timerName)
            end if
         end if
      end do

      call mpas_timer_stop('analysis_compute')

   end subroutine li_analysis_compute!}}}

!***********************************************************************
!
!  routine li_analysis_restart
!
!> \brief   Save restart for MPAS-Land Ice analysis driver
!> \author S. Price
!> \date   9/10/2015
!> \details
!>  This routine calls all subroutines required to prepare to save
!>  the restart state for the MPAS-Land Ice analysis driver.
!
!-----------------------------------------------------------------------

   subroutine li_analysis_restart(domain, err)!{{{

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

      err_tmp = 0
      err = 0

      call mpas_timer_start('analysis_restart', .false.)

      call mpas_pool_begin_iteration(analysisMemberList)
      do while ( mpas_pool_get_next_member(analysisMemberList, poolItr) 
         nameLength = len_trim(poolItr % memberName)
         configName = 'config_AM_' // poolItr % memberName(1:nameLength)
         call mpas_pool_get_config(domain % configs, configName, config_

         if ( config_AM_enable ) then
            timerName = trim(restartTimerPrefix) // poolItr % memberName
            call mpas_timer_start(timerName, .false.)
            call li_restart_analysis_members(domain, poolItr % memberNam
            err = ior(err, err_tmp)
            call mpas_timer_stop(timerName)
         end if
      end do

      call mpas_timer_stop('analysis_restart')

   end subroutine li_analysis_restart!}}}

!***********************************************************************
!
!  routine li_analysis_write
!
!> \brief   Driver for MPAS-Land Ice analysis output
!> \author S. Price
!> \date   9/10/2015
!> \details
!>  This routine calls all output writing subroutines required for the
!>  MPAS-Land Ice analysis driver.
!
!-----------------------------------------------------------------------

   subroutine li_analysis_write(domain, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain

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

      character (len=StrKIND) :: configName, timerName
      character (len=StrKIND), pointer :: config_AM_stream_name
      logical, pointer :: config_AM_enable
      type (mpas_pool_iterator_type) :: poolItr
      integer :: nameLength

      err_tmp = 0
      err = 0

      call mpas_timer_start('analysis_write', .false.)

      call mpas_pool_begin_iteration(analysisMemberList)
      do while ( mpas_pool_get_next_member(analysisMemberList, poolItr) 
         nameLength = len_trim(poolItr % memberName)
         configName = 'config_AM_' // poolItr % memberName(1:nameLength)
         call mpas_pool_get_config(domain % configs, configName, config_

         if ( config_AM_enable ) then
            configName = 'config_AM_' // poolItr % memberName(1:nameLeng
            call mpas_pool_get_config(domain % configs, configName, conf
            if ( config_AM_stream_name /= 'none' ) then
               timerName = trim(writeTimerPrefix) // poolItr % memberNam
               call mpas_timer_start(timerName, .false.)
               call mpas_stream_mgr_write(domain % streamManager, stream
               call mpas_timer_stop(timerName)
               timerName = trim(alarmTimerPrefix) // poolItr % memberNam
               call mpas_timer_start(timerName, .false.)
               call mpas_stream_mgr_reset_alarms(domain % streamManager,
               call mpas_timer_stop(timerName)
            end if
         end if
      end do

      call mpas_timer_stop('analysis_write')

   end subroutine li_analysis_write!}}}

!***********************************************************************
!
!  routine li_analysis_finalize
!
!> \brief   Finalize MPAS-Land Ice analysis driver
!> \author S. Price
!> \date   9/10/2015
!> \details
!>  This routine calls all finalize routines required for the
!>  MPAS-Land Ice analysis driver.
!
!-----------------------------------------------------------------------

   subroutine li_analysis_finalize(domain, err)!{{{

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

      err_tmp = 0
      err = 0

      call mpas_timer_start('analysis_finalize', .false.)

      call mpas_pool_begin_iteration(analysisMemberList)

      do while ( mpas_pool_get_next_member(analysisMemberList, poolItr) 
         nameLength = len_trim(poolItr % memberName)
         configName = 'config_AM_' // poolItr % memberName(1:nameLength)
         call mpas_pool_get_config(domain % configs, configName, config_

         if ( config_AM_enable ) then
            timerName = trim(finalizeTimerPrefix) // poolItr % memberNam
            call mpas_timer_start(timerName, .false.)
            call li_finalize_analysis_members(domain, poolItr % memberNa
            err = ior(err, err_tmp)
            call mpas_timer_stop(timerName)
         end if
      end do

      call mpas_timer_stop('analysis_finalize')

   end subroutine li_analysis_finalize!}}}

!***********************************************************************
!
!  routine li_init_analysis_members
!
!> \brief Analysis member initialization driver
!> \author Doug Jacobsen
!> \date 07/01/2015
!> \details
!>  This private routine calls the correct init routine for each analysi
!
!-----------------------------------------------------------------------

   subroutine li_init_analysis_members(domain, analysisMemberName, iErr)
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code

      integer :: nameLength, err_tmp

      iErr = 0
      err_tmp = 0

      nameLength = len_trim(analysisMemberName)

      if ( analysisMemberName(1:nameLength) == 'globalStats' ) then
        call li_init_global_stats(domain, analysisMemberName, err_tmp)
      end if
      if (err_tmp>0) call mpas_log_write("error in li_init_global_stats"
      if ( analysisMemberName(1:nameLength) == 'regionalStats' ) then
        call li_init_regional_stats(domain, analysisMemberName, err_tmp)
      end if
      if (err_tmp>0) call mpas_log_write("error in li_init_regional_stat

      iErr = ior(iErr, err_tmp)

   end subroutine li_init_analysis_members!}}}

!***********************************************************************
!
!  routine li_compute_analysis_members
!
!> \brief Analysis member compute driver
!> \author Doug Jacobsen
!> \date 07/01/2015
!> \details
!>  This private routine calls the correct compute routine for each anal
!
!-----------------------------------------------------------------------
   subroutine li_compute_analysis_members(domain, timeLevel, analysisMem
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      integer, intent(in) :: timeLevel !< Input: Time level to compute w
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code
      integer, pointer :: nFluxGates

      integer :: nameLength, err_tmp

      iErr = 0
      err_tmp = 0

      nameLength = len_trim(analysisMemberName)

      if ( analysisMemberName(1:nameLength) == 'globalStats' ) then
        call li_compute_global_stats(domain, analysisMemberName, timeLev
        if (err_tmp>0) call mpas_log_write("Error in li_compute_global_s
      end if
      if ( analysisMemberName(1:nameLength) == 'regionalStats' ) then
        call li_compute_regional_stats(domain, analysisMemberName, timeL
        if (err_tmp>0) call mpas_log_write("Error in li_compute_regional
      end if
      if ( analysisMemberName(1:nameLength) == 'fluxGates' ) then
        call mpas_pool_get_dimension(domain % blocklist % dimensions, 'n
        call li_compute_flux_across_gates(domain, analysisMemberName, ti
        if (err_tmp>0) call mpas_log_write("Error in li_compute_flux_acr
      end if

      iErr = ior(iErr, err_tmp)

   end subroutine li_compute_analysis_members!}}}

!***********************************************************************
!
!  routine li_restart_analysis_members
!
!> \brief Analysis member restart driver
!> \author Doug Jacobsen
!> \date 07/01/2015
!> \details
!>  This private routine calls the correct restart routine for each anal
!
!-----------------------------------------------------------------------
   subroutine li_restart_analysis_members(domain, analysisMemberName, iE
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code

      integer :: nameLength, err_tmp

      err_tmp = 0
      iErr = 0

      nameLength = len_trim(analysisMemberName)

      if ( analysisMemberName(1:nameLength) == 'globalStats' ) then
        call li_restart_global_stats(domain, analysisMemberName, err_tmp
      end if
      if ( analysisMemberName(1:nameLength) == 'regionalStats' ) then
        call li_restart_regional_stats(domain, analysisMemberName, err_t
      end if

      iErr = ior(iErr, err_tmp)

   end subroutine li_restart_analysis_members!}}}

!***********************************************************************
!
!  routine li_finalize_analysis_members
!
!> \brief Analysis member finalize driver
!> \author Doug Jacobsen
!> \date 07/01/2015
!> \details
!>  This private routine calls the correct finalize routine for each ana
!
!-----------------------------------------------------------------------
   subroutine li_finalize_analysis_members(domain, analysisMemberName, i
      type (domain_type), intent(inout) :: domain !< Input: Domain infor
      character (len=*), intent(in) :: analysisMemberName !< Input: Name
      integer, intent(out) :: iErr !< Output: Error code

      integer :: nameLength, err_tmp

      err_tmp = 0
      iErr = 0

      nameLength = len_trim(analysisMemberName)

      if ( analysisMemberName(1:nameLength) == 'globalStats' ) then
        call li_finalize_global_stats(domain, analysisMemberName, err_tm
      end if
      if ( analysisMemberName(1:nameLength) == 'regionalStats' ) then
        call li_finalize_regional_stats(domain, analysisMemberName, err_
      end if

      iErr = ior(iErr, err_tmp)

   end subroutine li_finalize_analysis_members!}}}

end module li_analysis_driver

! vim: foldmethod=marker
