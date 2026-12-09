! Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_time_integration
!
!> \brief MPAS land ice time integration driver
!> \author Matt Hoffman
!> \date   17 April 2011
!> \details
!>  This module contains the main driver routine for calling
!>  time integration schemes
!
!-----------------------------------------------------------------------

module li_time_integration

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_timekeeping
   use mpas_log

   use li_time_integration_fe
   use li_setup
   use li_constants

   implicit none
   private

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

   public :: li_timestep

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------


!***********************************************************************
   contains


!***********************************************************************
!
!  routine li_timestep
!
!> \brief   Advance model state forward in time by the specified time st
!> \author  Matt Hoffman
!> \date    20 April 2012
!> \details
!>  This routine advances model state forward in time by the specified t
!> Input: domain - current model state in time level 1 plus mesh data
!> Output: domain - upon exit, time level 2 contains
!>                  model state advanced forward in time by dt seconds
!-----------------------------------------------------------------------
   subroutine li_timestep(domain, err)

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
      type (domain_type), intent(inout) :: domain  !< Input/Output: doma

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
      ! Pools pointers
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: meshPool
      character (len=StrKIND), pointer :: xtime
      real (kind=RKIND), pointer :: daysSinceStart
      character (len=StrKIND), pointer :: simulationStartTime
      character (len=StrKIND), pointer :: config_time_integration
      logical, pointer :: config_adaptive_timestep
      real (kind=RKIND), pointer :: deltat !< the current time step in s

      ! Other local variables
      type (MPAS_TimeInterval_type) :: timeStepInterval !< the current t
      real (kind=RKIND) :: dtSeconds !< the current time step in seconds
      type (MPAS_Time_Type) :: currTime  !< current time as time type
      character(len=StrKIND) :: timeStamp !< current time as a string
      type (MPAS_Time_type) :: simulationStartTime_timeType

      integer :: err_tmp

      err = 0
      err_tmp = 0

      call mpas_pool_get_config(liConfigs, 'config_time_integration', co
      call mpas_pool_get_config(liConfigs, 'config_adaptive_timestep', c

      currTime = mpas_get_clock_time(domain % clock, MPAS_NOW, err_tmp)
      call mpas_get_time(curr_time=currTime, dateTimeString=timeStamp, i

      ! ===
      ! === Non-adaptive timestep: Get dt in seconds
      ! ===
      if (.not. config_adaptive_timestep) then
         ! Get the interval at this point in time - will be fixed for no
         timeStepInterval = mpas_get_clock_timestep(domain % clock, ierr
         err = ior(err,err_tmp)
         ! Convert the clock's time interval into a dt in seconds to be 
         ! using the currTime as the start time for this interval.
         ! (We want to do this conversion before doint the timestep and 
         !  in seconds may change as the base time changes, and we want 
         !  For example, the number of seconds in a year will be longer 
         !  That is why nonadaptive timesteps have to be handled before 
         !  adaptive timesteps are handled after the timestep.
         !  It may be possible to have them handled in the same place wi
         call mpas_get_timeInterval(timeStepInterval, StartTimeIn=currTi
         err = ior(err,err_tmp)
      else
         ! initialize the dt to 0 when using the adaptive timestepper
         !   it will be set by the time stepper but needs to avoid trigg
         dtSeconds = 0.0_RKIND
      endif

      ! Assign current value to variabels in all blocks
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(meshPool, 'deltat', deltat)
         deltat = dtSeconds

         block => block % next
      end do


      ! ===
      ! === Perform timestep
      ! ===
      !call mpas_log_write('Using ' // trim(config_time_integration) // 
      select case (config_time_integration)
      case ('forward_euler')
         call li_time_integrator_forwardeuler(domain, err_tmp)
      case ('rk4')
         call mpas_log_write(trim(config_time_integration) // ' is not c
         err_tmp = 1
      case default
         call mpas_log_write(trim(config_time_integration) // ' is not a
         err_tmp = 1
      end select
      err = ior(err,err_tmp)


      ! ===
      ! === Adaptive timestep: update clock information
      ! ===
      ! Set time step in clock object since the time step could have cha
      ! Need to get value out of a block, but all blocks should have the
      if (config_adaptive_timestep) then
         block => domain % blocklist
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(meshPool, 'deltat', deltat)
         ! convert dt in seconds to timeInterval type
         call mpas_set_timeInterval(timeStepInterval, dt=deltat, ierr=er
         err = ior(err,err_tmp)
         ! update the clock with the timeInterval
         call mpas_set_clock_timestep(domain % clock, timeStepInterval, 
         err = ior(err,err_tmp)
      endif

      ! ===
      ! === Update clock information
      ! ===
      ! Advance clock - needed to wait until after time step is complete
      call mpas_advance_clock(domain % clock)
      currTime = mpas_get_clock_time(domain % clock, MPAS_NOW, err_tmp)
      call mpas_get_time(curr_time=currTime, dateTimeString=timeStamp, i
      err = ior(err, err_tmp)
      call mpas_log_write('  Completed timestep.  New time is: ' // trim


      block => domain % blocklist
      do while (associated(block))
         ! Assign the time stamp for this time step
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(meshPool, 'xtime', xtime)
         xtime = timeStamp

         ! compute time since start of simulation, in days
         call mpas_pool_get_array(meshPool, 'simulationStartTime', simul
         call mpas_pool_get_array(meshPool, 'daysSinceStart',daysSinceSt
         call mpas_set_time(simulationStartTime_timeType, dateTimeString
         call mpas_get_timeInterval(currTime - simulationStartTime_timeT
         daysSinceStart = daysSinceStart / seconds_per_day

         block => block % next
      end do

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_timestep.", M
      endif

   !--------------------------------------------------------------------
   end subroutine li_timestep


end module li_time_integration
