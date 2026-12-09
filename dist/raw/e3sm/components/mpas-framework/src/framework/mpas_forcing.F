!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  mpas_forcing
!
!> \brief retreives forcing fields
!> \author Adrian K. Turner, LANL
!> \date September 25th 2014
!> \details
!>  Reads in external data and performs time interpolation on that data
!
!-----------------------------------------------------------------------

module mpas_forcing

#define COMMA ,
#define FORCING_DEBUG_WRITE(M) !call mpas_log_write( M )
#define FORCING_WARNING_WRITE(M) call mpas_log_write( M , messageType=MP
#define FORCING_ERROR_WRITE(M) call mpas_log_write( M , messageType=MPAS

  use mpas_derived_types
  use mpas_field_routines
  use mpas_pool_routines
  use mpas_timekeeping
  use mpas_io_streams
  use mpas_stream_manager
  use mpas_log
  use mpas_io_units

  implicit none

  private
  public :: &
       mpas_forcing_init_group, &
       mpas_forcing_init_field, &
       mpas_forcing_init_field_data, &
       mpas_forcing_get_forcing, &
       mpas_forcing_get_forcing_time, &
       mpas_forcing_write_restart_times, &
       mpas_advance_forcing_clock

contains

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  mpas_forcing_init_group
!
!> \brief Add a forcing group to the forcing group list
!> \author Adrian K. Turner, LANL
!> \date September 25th 2014
!> \details 
!>  Adds a forcing group to the forcing group list. Each forcing group 
!>  contains a forcing clock that can be cycled and a list of associated
!>  forcing fields that use the forcing group clock. 'forcingGroupHead' 
!>  is a pointer to the forcing group object. 'forcingGroupName' is the 
!>  name of the forcing group to add to the forcing group list. 'domain'
!>  is the domain type instance that contains the fields that will be re
!>  into. 'startTimeStr' is the timestamp of the starting time of the 
!>  forcing group clock. 'forcingCycleStart' is the timestamp of startin
!>  time of the forcing group clock. Specify 'none' for this if no forci
!>  is desired. 'forcingCycleDuration' is the 
!>  timestamp of duration of the forcing clock. 'restart' is true if the
!>  model is restarting. 'forcingCycleStartInclusive' (default: true) is
!>  true if the start time of the forcing cycle is included in the cycle
!
!-----------------------------------------------------------------------

  subroutine mpas_forcing_init_group(&!{{{
       forcingGroupHead, &
       forcingGroupName, &
       domain, &
       startTimeStr, &
       forcingCycleStart, &
       forcingCycleDuration, &
       restart, &
       forcingCycleStartInclusive)

    type(mpas_forcing_group_type), pointer :: &
         forcingGroupHead ! !< Input: The forcing group linked list

    character(len=*), intent(in) :: &
         forcingGroupName !< Input: the identifying name of the forcing 

    type(domain_type), target :: &
         domain !< Input: the domain to which data will be put

    character(len=*), intent(in) :: &
         startTimeStr, &      !< Input: the forcing start time
         forcingCycleStart, & !< Input: the forcing cycle start time str
         forcingCycleDuration !< Input: the forcing cycle duration time 

    logical, intent(in) :: &
         restart !< Input: whether this is a restarted run

    logical, optional, intent(in) :: &
         forcingCycleStartInclusive !< Input: whether the start of the c

    type(MPAS_Time_type) :: &
         startTime, & ! start time of the forcing clock
         stopTime     ! stop time of forcing clock - !!!! SHOULDNT BE NE

    type(MPAS_TimeInterval_type) :: &
         timeStep, & ! simulation time step
         zeroDuration, & ! a zero duration interval
         timeInterval ! time interval to get to preforcing time

    type(mpas_forcing_group_type), pointer :: &
         forcingGroupNew ! a local instance of the mpas_forcing_group_ty

    FORCING_DEBUG_WRITE('-- Forcing: mpas_forcing_init: startTimeStr: '/
    FORCING_DEBUG_WRITE('-- Forcing: mpas_forcing_init: forcingCycleStar
    FORCING_DEBUG_WRITE('-- Forcing: mpas_forcing_init: forcingCycleDura

    ! loop through the linked list
    if (.not. associated(forcingGroupHead)) then
       allocate(forcingGroupHead)
       nullify(forcingGroupHead % next)
       forcingGroupNew => forcingGroupHead
    else
       forcingGroupNew => forcingGroupHead
       do while (associated(forcingGroupNew % next))
          if (trim(forcingGroupNew % forcingGroupName) == trim(forcingGr
             FORCING_ERROR_WRITE('-- Forcing: forcing group name already
             call mpas_log_write('Forcing: forcing group name already ex
          endif
          forcingGroupNew => forcingGroupNew % next
       enddo
       allocate(forcingGroupNew % next)
       forcingGroupNew => forcingGroupNew % next
       nullify(forcingGroupNew % next)
    endif

    ! set the forcings name
    forcingGroupNew % forcingGroupName = trim(forcingGroupName)

    ! set the forcing group domain
    forcingGroupNew % domain_ptr => domain

    ! add forcing group to restart counter
    call add_forcing_group_to_restart_counter(forcingGroupNew)

    ! create the forcing clock
    call mpas_set_timeInterval(timeStep, dt=0.0_RKIND)
    call mpas_set_time(stopTime, dateTimeString="9999-12-31_23:59:59") !
    if (restart) then
       call get_restart_times(forcingGroupNew, timeStep, stopTime)
    else
       call mpas_set_time(startTime, dateTimeString=startTimeStr)
       call mpas_create_clock(forcingGroupNew % forcingClock, startTime=
    endif

    ! determine if we will cycle the forcing clock
    forcingGroupNew % forcingCycleUse = .true.
    if (trim(forcingCycleStart) == "none") then
       forcingGroupNew % forcingCycleUse = .false.
    endif

    ! set forcing clock cycling
    if (forcingGroupNew % forcingCycleUse) then

       ! set the forcing cycle times
       call MPAS_set_time(forcingGroupNew % forcingCycleStart, dateTimeS
       call MPAS_set_timeInterval(forcingGroupNew % forcingCycleDuration

       ! set the forcing end time
       call MPAS_set_timeInterval(zeroDuration, DD=0)

       if (forcingGroupNew % forcingCycleDuration .gt. zeroDuration) the
          forcingGroupNew % forcingCycleEnd = forcingGroupNew % forcingC
       else if (forcingGroupNew % forcingCycleDuration .le. zeroDuration
          ! no cycle so set before cycle start
          call MPAS_set_timeInterval(timeInterval, DD=1000)
          forcingGroupNew % forcingCycleEnd = forcingGroupNew % forcingC
       endif

       ! start time is inclusive or not (default: start is inclusive)
       forcingGroupNew % forcingCycleStartInclusive = .true.
       if (present(forcingCycleStartInclusive)) then
          forcingGroupNew % forcingCycleStartInclusive = forcingCycleSta
       endif

       ! set the forcing cycle alarm
       call mpas_add_clock_alarm(&
            forcingGroupNew % forcingClock, forcingGroupNew % forcingCyc

    endif

  end subroutine mpas_forcing_init_group!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  mpas_forcing_init_field
!
!> \brief Add a field to the forcing group
!> \author Adrian K. Turner, LANL
!> \date September 25th 2014
!> \details
!>  Add a individual forcing field to the forcing group. All the fields
!>  in a forcing group use the same cycling forcing clock. 'streammanage
!>  is the streams manager object that will perform the IO. 'forcingGrou
!>  is the forcing group object that the field will be added to and
!>  'forcingGroupName' is the name of that forcing group. 'forcingName' 
!>  an identifying string for the forcing field. 'forcingStreamID' is th
!>  stream identifier associtiated with the field. In registry, the outp
!>  field is called 'fieldname' and is in the 'poolname' pool. The inter
!>  for this field will use the 'interpolationType' interpolation type
!>  (currently one of 'linear', 'constant' or 'four_point_polynomial').
!>  'forcingReferenceTimeStr' gives a reference time for the forcing dat
!>  of the input data and 'forcingIntervalStr' (optional) gives the fixe
!>  time interval between input data times. If 'forcingIntervalStr' is n
!>  specified function pointers must be given that calculate a variable
!>  interval. One is for the interval forward from a given forcing data 
!>  ('variable_interval_forward') and the other is for backwards from th
!>  time ('variable_interval_backward').
!
!-----------------------------------------------------------------------

  subroutine mpas_forcing_init_field(&!{{{
       streamManager, &
       forcingGroupHead, &
       forcingGroupName, &
       forcingName, &
       forcingStreamID, &
       poolname, &
       fieldname, &
       interpolationType, &
       forcingReferenceTimeStr, &
       forcingIntervalStr, &
       forcingInitializationType, &
       variable_interval_forward, &
       variable_interval_backward)

    type (MPAS_streamManager_type), intent(inout) :: &
         streamManager ! the stream manager handle

    type(mpas_forcing_group_type), pointer :: &
         forcingGroupHead !< Input: the forcing group linked list

    character(len=*), intent(in) :: &
         forcingGroupName, &     !< Input: the identifying name of the f
         forcingName, &          !< Input: the identifying name of the i
         forcingStreamID, &      !< Input: the stream ID attached to the
         poolname, &             !< Input: the pool name with the output
         fieldname, &            !< Input: the output field name
         interpolationType, &    !< Input: the interpolation type (e.g. 
         forcingReferenceTimeStr !< Input: a reference time for the forc

    character(len=*), intent(in), optional :: &
         forcingIntervalStr, &     !< Input: the interval between forcin
         forcingInitializationType !< Input: the forcing initialization 

    ! forward variable interval function
    interface
       function variable_interval_forward(currentTime) result(variableIn
         use mpas_timekeeping
         type(MPAS_Time_type), intent(in) :: currentTime
         type(MPAS_TimeInterval_type) :: variableInterval
       end function variable_interval_forward
    end interface

    ! backward variable interval function
    interface
       function variable_interval_backward(currentTime) result(variableI
         use mpas_timekeeping
         type(MPAS_Time_type), intent(in) :: currentTime
         type(MPAS_TimeInterval_type) :: variableInterval
       end function variable_interval_backward
    end interface

    optional :: variable_interval_forward
    optional :: variable_interval_backward

    type(mpas_forcing_group_type), pointer :: &
         forcingGroup ! forcing group iterating instance

    type(mpas_forcing_stream_type), pointer :: &
         forcingStreamNew ! the new forcing object pointer

    type(MPAS_Time_type) :: &
         forcingAlarmTime ! forcing alarm time

    type(MPAS_TimeInterval_type) :: &
         forcingAlarmInterval ! forcing alarm interval

    ! loop over forcings linked list
    forcingGroup => forcingGroupHead
    do while (associated(forcingGroup))

       ! only get forcings for correct forcings
       if (trim(forcingGroup % forcingGroupName) == trim(forcingGroupNam

          FORCING_DEBUG_WRITE('-- Forcing: mpas_forcing_init_forcing '//

          ! loop through the stream linked list
          if (.not. associated(forcingGroup % stream)) then
             allocate(forcingGroup % stream)
             nullify(forcingGroup % stream % next)
             forcingStreamNew => forcingGroup % stream
          else
             forcingStreamNew => forcingGroup % stream
             do while (associated(forcingStreamNew % next))
                FORCING_DEBUG_WRITE('-- Forcing: mpas_forcing_init_forci
                if (trim(forcingStreamNew % forcingStreamID) == trim(for
                   ! forcing stream already exists
                   FORCING_DEBUG_WRITE('-- Forcing: mpas_forcing_init_fo
                   call add_forcing_field_to_forcing_stream(&
                        forcingStreamNew, &
                        forcingGroup % domain_ptr, &
                        streamManager, &
                        forcingName, &
                        poolname, &
                        fieldname, &
                        interpolationType, &
                        forcingReferenceTimeStr, &
                        forcingIntervalStr, &
                        forcingInitializationType, &
                        variable_interval_forward, &
                        variable_interval_backward)
                   return
                endif
                forcingStreamNew => forcingStreamNew % next
             enddo
             if (trim(forcingStreamNew % forcingStreamID) == trim(forcin
                ! forcing stream already exists
                FORCING_DEBUG_WRITE('-- Forcing: mpas_forcing_init_forci
                call add_forcing_field_to_forcing_stream(&
                     forcingStreamNew, &
                     forcingGroup % domain_ptr, &
                     streamManager, &
                     forcingName, &
                     poolname, &
                     fieldname, &
                     interpolationType, &
                     forcingReferenceTimeStr, &
                     forcingIntervalStr, &
                     forcingInitializationType, &
                     variable_interval_forward, &
                     variable_interval_backward)
                return
             endif
             allocate(forcingStreamNew % next)
             forcingStreamNew => forcingStreamNew % next
             nullify(forcingStreamNew % next)
          endif

          FORCING_DEBUG_WRITE('-- Forcing: mpas_forcing_init_forcing cre
          call create_new_forcing_stream(&
               forcingStreamNew, &
               forcingGroup, &
               streamManager, &
               forcingName, &
               forcingStreamID, &
               interpolationType, &
               forcingReferenceTimeStr, &
               forcingIntervalStr, &
               forcingInitializationType, &
               variable_interval_forward, &
               variable_interval_backward)

          call add_forcing_field_to_forcing_stream(&
               forcingStreamNew, &
               forcingGroup % domain_ptr, &
               streamManager, &
               forcingName, &
               poolname, &
               fieldname, &
               interpolationType, &
               forcingReferenceTimeStr, &
               forcingIntervalStr, &
               forcingInitializationType, &
               variable_interval_forward, &
               variable_interval_backward)

          return
       endif

       forcingGroup => forcingGroup % next
    end do

  end subroutine mpas_forcing_init_field!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  create_new_forcing_stream
!
!> \brief create a new forcing stream
!> \author Adrian K. Turner, LANL
!> \date 24th November 2014
!> \details When adding a forcing field, if its stream is not a member o
!>  the foricng group yet add a new instance to the linked list
!
!-----------------------------------------------------------------------

  subroutine create_new_forcing_stream(&!{{{
       forcingStreamNew, &
       forcingGroup, &
       streamManager, &
       forcingName, &
       forcingStreamID, &
       interpolationType, &
       forcingReferenceTimeStr, &
       forcingIntervalStr, &
       forcingInitializationType, &
       variable_interval_forward, &
       variable_interval_backward)

    type(mpas_forcing_stream_type), pointer :: &
         forcingStreamNew ! the new forcing stream

    type(mpas_forcing_group_type), pointer :: &
         forcingGroup ! the forcing group linekd list

    type (MPAS_streamManager_type), intent(inout) :: &
         streamManager ! the stream manager

    character(len=*), intent(in) :: &
         forcingName, &          !< Input: the name of the forcing field
         forcingStreamID, &      !< Input: the stream ID attached to the
         interpolationType, &    !< Input: the interpolation type (e.g. 
         forcingReferenceTimeStr !< Input: a reference time for the forc

    character(len=*), intent(in), optional :: &
         forcingIntervalStr, &     !< Input: the interval between forcin
         forcingInitializationType !< Input: the forcing initialization 

    ! forward variable interval function
    interface
       function variable_interval_forward(currentTime) result(variableIn
         use mpas_timekeeping
         type(MPAS_Time_type), intent(in) :: currentTime
         type(MPAS_TimeInterval_type) :: variableInterval
       end function variable_interval_forward
    end interface

    ! backward variable interval function
    interface
       function variable_interval_backward(currentTime) result(variableI
         use mpas_timekeeping
         type(MPAS_Time_type), intent(in) :: currentTime
         type(MPAS_TimeInterval_type) :: variableInterval
       end function variable_interval_backward
    end interface

    optional :: variable_interval_forward  ! forward variable interval f
    optional :: variable_interval_backward ! backward variable interval 

    type(MPAS_Time_type) :: &
         forcingAlarmTime

    type(MPAS_TimeInterval_type) :: &
         forcingAlarmInterval

    type(MPAS_clock_type), pointer :: &
         streamClock

    character(len=strKIND) :: &
         streamAlarmID

    integer :: &
         ierr

    FORCING_DEBUG_WRITE('-- Forcing: create_new_forcing_stream streamID:

    ! set the forcing stream ID
    forcingStreamNew % forcingStreamID = trim(forcingStreamID)

    FORCING_DEBUG_WRITE('-- Forcing: create_new_forcing_stream interpola

    ! interpolation type
    forcingStreamNew % interpolationType = trim(interpolationType)
    call interpolation_time_stencil_info(&
         trim(forcingStreamNew % interpolationType), &
         forcingStreamNew % nTimeStencil, &
         forcingStreamNew % nTimeStencilLower, &
         forcingStreamNew % nTimeStencilUpper)
    allocate(forcingStreamNew % forcingTimes(forcingStreamNew % nTimeSte

    ! forcing times definition
    FORCING_DEBUG_WRITE('-- Forcing: create_new_forcing_stream forcingIn
    FORCING_DEBUG_WRITE('-- Forcing: create_new_forcing_stream forcingRe

    ! set the stream forcing reference time
    call mpas_set_time(forcingStreamNew % forcingReferenceTime, dateTime

    ! set the stream interval
    if (present(forcingIntervalStr) .and. &
         .not. present(variable_interval_forward) .and. &
         .not. present(variable_interval_backward)) then

       ! constant stream interval
       call mpas_set_timeInterval(forcingStreamNew % forcingIntervalCons

    else if (.not. present(forcingIntervalStr) .and. &
         present(variable_interval_forward) .and. &
         present(variable_interval_backward)) then

       ! variable stream interval
       forcingStreamNew % variable_interval_forward_ptr  => variable_int
       forcingStreamNew % variable_interval_backward_ptr => variable_int

    else
       call mpas_log_write('Forcing: create_new_forcing_stream: incorrec
                            trim(forcingName), MPAS_LOG_CRIT)
    endif

    ! get initial forcing times
    call get_initial_forcing_times(&
         forcingGroup, &
         forcingStreamNew)

    ! set the forcing alarm
    forcingStreamNew % forcingAlarmID = trim(forcingStreamID)

    forcingAlarmTime = forcingStreamNew % forcingTimes(forcingStreamNew 
    forcingAlarmInterval = forcing_interval(forcingStreamNew, forcingAla

    FORCING_DEBUG_WRITE('-- Forcing: create_new_forcing_stream forcingGr
    call mpas_add_clock_alarm(&
         forcingGroup % forcingClock, forcingStreamNew % forcingAlarmID,

    ! check no alarms defined on stream
    call mpas_stream_mgr_get_clock(streamManager, streamClock, ierr)
    streamAlarmID = trim(forcingStreamID)//'_input'
    if (mpas_is_alarm_defined(streamClock, streamAlarmID, ierr)) then
       call mpas_log_write('Forcing: create_new_forcing_stream: stream h
    endif

    ! set the initialization type
    forcingStreamNew % forcingInitializationType = "default"
    if (present(forcingInitializationType)) then
       if (trim(forcingInitializationType) == "default" .or. &
           trim(forcingInitializationType) == "noncycled" .or. &
           trim(forcingInitializationType) == "next") then
          forcingStreamNew % forcingInitializationType = trim(forcingIni
       else
          call mpas_log_write('Forcing: invalid forcing initialization t
                              'for forcing name: ' // trim(forcingName),
       endif
    endif

  end subroutine create_new_forcing_stream!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  add_forcing_field_to_forcing_stream
!
!> \brief add a new forcing field to the forcing stream
!> \author Adrian K. Turner, LANL
!> \date 24th November 2014
!> \details add the details of a new forcing field to the linked list
!>  contained within the forcing stream type
!
!-----------------------------------------------------------------------

  subroutine add_forcing_field_to_forcing_stream(&!{{{
       forcingStream, &
       domain, &
       streamManager, &
       forcingName, &
       poolname, &
       fieldname, &
       interpolationType, &
       forcingReferenceTimeStr, &
       forcingIntervalStr, &
       forcingInitializationType, &
       variable_interval_forward, &
       variable_interval_backward)

    type(mpas_forcing_stream_type), pointer :: &
         forcingStream ! the forcing stream to add the new field to

    type(domain_type), pointer :: &
         domain ! the domain

    type (MPAS_streamManager_type), intent(inout) :: &
         streamManager ! the stream manager

    character(len=*), intent(in) :: &
         forcingName, &          !< Input: the identifying name of the i
         poolname, &             !< Input: the pool name with the output
         fieldname, &            !< Input: the output field name
         interpolationType, &    !< Input: the interpolation type (e.g. 
         forcingReferenceTimeStr !< Input: a reference time for the forc

    character(len=*), intent(in), optional :: &
         forcingIntervalStr, &     !< Input: the interval between forcin
         forcingInitializationType !< Input: the forcing initialization 

    ! forward variable interval function
    interface
       function variable_interval_forward(currentTime) result(variableIn
         use mpas_timekeeping
         type(MPAS_Time_type), intent(in) :: currentTime
         type(MPAS_TimeInterval_type) :: variableInterval
       end function variable_interval_forward
    end interface

    ! backward variable interval function
    interface
       function variable_interval_backward(currentTime) result(variableI
         use mpas_timekeeping
         type(MPAS_Time_type), intent(in) :: currentTime
         type(MPAS_TimeInterval_type) :: variableInterval
       end function variable_interval_backward
    end interface

    optional :: variable_interval_forward
    optional :: variable_interval_backward

    type(MPAS_TimeInterval_type) :: &
         forcingIntervalConstant

    type(MPAS_Time_type) :: &
         forcingReferenceTime

    type(mpas_forcing_field_type), pointer :: &
         forcingFieldNew

    ! check interpolationType
    if (trim(forcingStream % interpolationType) /= trim(interpolationTyp
       call mpas_log_write('Forcing: add_forcing_field_to_forcing_stream
           trim(forcingStream % forcingStreamID), MPAS_LOG_CRIT )
    endif

    ! check forcingReferenceTime
    call mpas_set_time(forcingReferenceTime, dateTimeString=forcingRefer
    if (forcingStream % forcingReferenceTime /= forcingReferenceTime) th
       call mpas_log_write('Forcing: add_forcing_field_to_forcing_stream
                            //trim(forcingStream % forcingStreamID), MPA
    endif

    ! check forcing interval optional arguments
    if (present(forcingIntervalStr)) then

       ! constant interval present in forcing specification
       if (present(variable_interval_forward) .or. present(variable_inte
          call mpas_log_write('Forcing: add_forcing_field_to_forcing_str
                               //trim(forcingName), MPAS_LOG_CRIT)
       endif
       if (associated(forcingStream % variable_interval_forward_ptr)) th
          call mpas_log_write('Forcing: add_forcing_field_to_forcing_str
                               //trim(forcingName), MPAS_LOG_CRIT)
       endif
       call mpas_set_timeInterval(forcingIntervalConstant, timeString=fo
       if (forcingStream % forcingIntervalConstant /= forcingIntervalCon
          call mpas_log_write('Forcing: add_forcing_field_to_forcing_str
                               //trim(forcingName), MPAS_LOG_CRIT)
       endif

    else

       ! variable interval present in forcing specification
       if (.not. present(variable_interval_forward) .or. .not. present(v
          call mpas_log_write('Forcing: add_forcing_field_to_forcing_str
                               //trim(forcingName), MPAS_LOG_CRIT)
       endif
       if (.not. associated(forcingStream % variable_interval_forward_pt
          call mpas_log_write('Forcing: add_forcing_field_to_forcing_str
                               //trim(forcingName), MPAS_LOG_CRIT)
       endif
       forcingStream % variable_interval_forward_test_ptr  => variable_i
       forcingStream % variable_interval_backward_test_ptr => variable_i
       if (.not. associated(forcingStream % variable_interval_forward_te
                            forcingStream % variable_interval_forward_pt
           .not. associated(forcingStream % variable_interval_backward_t
                            forcingStream % variable_interval_backward_p
          call mpas_log_write('Forcing: add_forcing_field_to_forcing_str
                               //trim(forcingName), MPAS_LOG_CRIT)
       endif

    endif

    ! loop through the stream linked list
    if (.not. associated(forcingStream % field)) then
       allocate(forcingStream % field)
       nullify(forcingStream % field % next)
       forcingFieldNew => forcingStream % field
    else
       forcingFieldNew => forcingStream % field
       do while (associated(forcingFieldNew % next))
          if (trim(forcingFieldNew % forcingName) == trim(forcingName)) 
             ! forcing already exists
             call mpas_log_write('Forcing: add_forcing_field_to_forcing_
                                  // ' already exists: ' // trim(forcing
          endif
          forcingFieldNew => forcingFieldNew % next
       enddo
       allocate(forcingFieldNew % next)
       forcingFieldNew => forcingFieldNew % next
       nullify(forcingFieldNew % next)
    endif

    ! check the initialization type
    if (present(forcingInitializationType)) then
       if (trim(forcingInitializationType) /= trim(forcingStream % forci
          FORCING_ERROR_WRITE('-- Forcing: add_forcing_field_to_forcing_
          FORCING_ERROR_WRITE('-- Forcing: stream initialization type: '
          FORCING_ERROR_WRITE('-- Forcing: field initialization type: '/
          FORCING_ERROR_WRITE('-- Forcing: for forcing name: '//trim(for
          call mpas_log_write('Forcing: inconsistent initialization type
       endif
    endif

    ! set the forcing name
    forcingFieldNew % forcingName = trim(forcingName)

    ! set the field names
    forcingFieldNew % poolname  = trim(poolname)
    forcingFieldNew % fieldname = trim(fieldname)

    ! set up the input fields
    call setup_input_fields(&
         forcingFieldNew, &
         forcingStream, &
         streamManager, &
         domain)

  end subroutine add_forcing_field_to_forcing_stream!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  forcing_interval
!
!> \brief returns the forcing interval given a forcing time
!> \author Adrian K. Turner, LANL
!> \date September 25th 2014
!> \details
!>  Given a forcing time this returns the forcing interval either
!>  forwards or backwards to the next forcing time.
!
!-----------------------------------------------------------------------

  function forcing_interval(forcingStream, currentTime, forward) result(

    type(mpas_forcing_stream_type), intent(in) :: &
         forcingStream !< Input: forcing object

    type(MPAS_Time_type), intent(in) :: &
         currentTime !< Input: the forcing time

    logical, optional, intent(in) :: &
         forward !< Input: is the interval forward or backwards from the

    type(MPAS_TimeInterval_type) :: &
         forcingInterval ! the output forcing interval

    logical :: &
         forward_use

    forward_use = .true.
    if (present(forward)) forward_use = forward

    if (.not. associated(forcingStream % variable_interval_forward_ptr))
       ! use constant interval
       forcingInterval = forcingStream % forcingIntervalConstant
    else
       ! use variable interval
       if (forward_use) then
          forcingInterval = forcingStream % variable_interval_forward_pt
       else
          forcingInterval = forcingStream % variable_interval_backward_p
       endif
    end if

  end function forcing_interval!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_initial_forcing_times
!
!> \brief get the initial forcing times
!> \author Adrian K. Turner, LANL
!> \date September 25th 2014
!> \details
!>  Given the forcing reference time and interval determine the initial
!>  forcing times given the current forcing clock time. This searches
!>  for the initial times so reference time is not restricted.
!
!-----------------------------------------------------------------------

  subroutine get_initial_forcing_times(&!{{{
       forcingGroup, &
       forcingStream)

    type(mpas_forcing_group_type), pointer :: &
         forcingGroup ! the forcing group interval

    type(mpas_forcing_stream_type), pointer :: &
         forcingStream ! the individual forcing object

    type(MPAS_Time_type) :: &
         currentTime, & ! the current forcing time from the forcing cloc
         forcingTime1, & ! the beginning forcing time of a forcing inter
         forcingTime2    ! the ending forcing time of a forcing interval

    integer :: &
         iTime ! index of forcing times

    ! set the current forcing time
    currentTime = mpas_get_clock_time(forcingGroup % forcingClock, MPAS_

    ! initialize the forcing data time
    forcingTime1 = forcingStream % forcingReferenceTime
    forcingTime2 = forcingStream % forcingReferenceTime + forcing_interv

    if (currentTime .ge. forcingTime1 .and. &
        currentTime .lt. forcingTime2) then
       ! current forcing clock time is in the current interval

       call populate_forcing_times(forcingStream, forcingTime1, forcingS

    else if (currentTime .lt. forcingTime1) then
       ! current forcing clock time earlier than the current interval

       backward_search: do

          forcingTime2 = forcingTime1
          forcingTime1 = forcingTime2 - forcing_interval(forcingStream, 

          if (currentTime .ge. forcingTime1 .and. &
              currentTime .lt. forcingTime2) then
             call populate_forcing_times(forcingStream, forcingTime1, fo
             exit
          endif

       end do backward_search

    else if (currentTime .ge. forcingTime2) then
       ! current forcing clock time later than the current interval

       forward_search: do

          forcingTime1 = forcingTime2
          forcingTime2 = forcingTime1 + forcing_interval(forcingStream, 

          if (currentTime .ge. forcingTime1 .and. &
              currentTime .lt. forcingTime2) then
             call populate_forcing_times(forcingStream, forcingTime1, fo
             exit
          endif

       end do forward_search

    endif

  end subroutine get_initial_forcing_times!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  populate_forcing_times
!
!> \brief given one of the forcing times populate the others
!> \author Adrian K. Turner, LANL
!> \date September 25th 2014
!> \details
!>  This subroutine fills the time stencil with forcing times given
!>  one of the forcing times at the forcingSlot slot
!
!-----------------------------------------------------------------------

  subroutine populate_forcing_times(&!{{{
       forcingStream, &
       forcingTimeSlot, &
       forcingSlot)

    type(mpas_forcing_stream_type), pointer :: &
         forcingStream ! forcing object

    type(MPAS_Time_type), intent(in) :: &
         forcingTimeSlot !< Input: the given forcing time

    integer, intent(in) :: &
         forcingSlot !< Input: the slot in the times stencil for forcing

    type(MPAS_Time_type) :: &
         forcingTime ! a forcing time for the other slots

    integer :: &
         iTime ! index of forcing time slots

    character(len=strKIND) :: strout

    ! fill given slot
    forcingStream % forcingTimes(forcingSlot) = forcingTimeSlot

    ! fill out higher
    forcingTime = forcingTimeSlot
    do iTime = forcingSlot+1, forcingStream % nTimeStencil

       forcingTime = forcingTime + forcing_interval(forcingStream, forci
       forcingStream % forcingTimes(iTime) = forcingTime

    enddo ! iTime

    ! fill out lower
    forcingTime = forcingTimeSlot
    do iTime = forcingSlot-1, 1, -1

       forcingTime = forcingTime - forcing_interval(forcingStream, forci
       forcingStream % forcingTimes(iTime) = forcingTime

    enddo ! iTime

  end subroutine populate_forcing_times!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  mpas_forcing_init_field_data
!
!> \brief get the initial forcing data
!> \author Adrian K. Turner, LANL
!> \date 24th November 2014
!> \details
!>  Once all the fields have been added to the forcing group object read
!>  in all the data for all initial forcing times for all the fields in
!>  the forcing group. 'forcingGroupHead' is the forcing group object,
!>  'forcingGroupName' is the name of the forcing group to read data int
!>  and 'streamManager' is the stream manager that will perform the IO.
!
!-----------------------------------------------------------------------

  subroutine mpas_forcing_init_field_data(&!{{{
       forcingGroupHead, &
       forcingGroupName, &
       streamManager, &
       restart, &
       interpolateAtInit)

    type(mpas_forcing_group_type), pointer :: &
         forcingGroupHead ! the forcing group linked list

    character(len=*), intent(in) :: &
         forcingGroupName !< Input: the idenifying name of the forcing g

    type (MPAS_streamManager_type), intent(inout) :: &
         streamManager ! the stream manager

    logical, intent(in) :: &
         restart !< Input: whether this is a restarted run

    logical, intent(in) :: &
         interpolateAtInit !< Input: interpolate to forcing variables at

    type(mpas_forcing_group_type), pointer :: &
         forcingGroup ! forcing group iterator

    type(mpas_forcing_stream_type), pointer :: &
         forcingStream ! forcing stream iterator

    ! loop over forcings linked list
    forcingGroup => forcingGroupHead
    do while (associated(forcingGroup))

       if (trim(forcingGroup % forcingGroupName) == trim(forcingGroupNam

          ! loop over streams linked list
          forcingStream => forcingGroup % stream
          do while (associated(forcingStream))

             call get_initial_forcing_data(&
                  forcingGroup, &
                  forcingStream, &
                  streamManager, &
                  restart, &
                  interpolateAtInit)

             forcingStream => forcingStream % next
          end do

       endif

       forcingGroup => forcingGroup % next
    end do

  end subroutine mpas_forcing_init_field_data!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_initial_forcing_data
!
!> \brief read in the initial forcing data
!> \author Adrian K. Turner, LANL
!> \date September 25th 2014
!> \details
!>  Given a set of forcing times read in all the data for each slot in
!>  the time stencil for the fields in one stream
!
!-----------------------------------------------------------------------

  subroutine get_initial_forcing_data(&!{{{
       forcingGroup, &
       forcingStream, &
       streamManager, &
       restart, &
       interpolateAtInit)

    type(mpas_forcing_group_type), pointer :: &
         forcingGroup ! the forcing group object

    type(mpas_forcing_stream_type), pointer :: &
         forcingStream ! the forcing object

    type (MPAS_streamManager_type), intent(inout) :: &
         streamManager ! stream manager

    logical, intent(in) :: &
         restart !< Input: whether this is a restarted run

    logical, intent(in) :: &
         interpolateAtInit !< Input: interpolate to forcing variables at

    type(MPAS_Time_type) :: &
         forcingTimeCycle, & ! the forcing time after cycling
         currentForcingTime

    character(len=strKIND) :: &
         forcingTimeStr ! the timestamp of the forcing time

    integer :: &
         iTime, & ! index of the forcing time stops
         iTime2, &
         ierr

    FORCING_DEBUG_WRITE('-------------------------------------------')

    ! loop over the forcing time slots
    do iTime = 1, forcingStream % nTimeStencil

       ! get the forcing time of the slot
       forcingTimeCycle = forcingStream % forcingTimes(iTime)

       ! cycle this clock time to ensure its in the correct range
       if (forcingGroup % forcingCycleUse .and. &
            trim(forcingStream % forcingInitializationType) == "default"

          if (forcingGroup % forcingCycleStartInclusive) then

             ! cycle start time is inclusive to the cycle

             if (forcingTimeCycle .lt. forcingGroup % forcingCycleStart)
                do
                   forcingTimeCycle = forcingTimeCycle + forcingGroup % 
                   if (forcingTimeCycle .ge. forcingGroup % forcingCycle
                        forcingTimeCycle .lt. forcingGroup % forcingCycl
                enddo
             endif

             if (forcingTimeCycle .ge. forcingGroup % forcingCycleEnd) t
                do
                   forcingTimeCycle = forcingTimeCycle - forcingGroup % 
                   if (forcingTimeCycle .ge. forcingGroup % forcingCycle
                        forcingTimeCycle .lt. forcingGroup % forcingCycl
                enddo
             endif

          else

             ! cycle start time is not inclusive to the cycle

             if (forcingTimeCycle .le. forcingGroup % forcingCycleStart)
                do
                   forcingTimeCycle = forcingTimeCycle + forcingGroup % 
                   if (forcingTimeCycle .gt. forcingGroup % forcingCycle
                        forcingTimeCycle .le. forcingGroup % forcingCycl
                enddo
             endif

             if (forcingTimeCycle .gt. forcingGroup % forcingCycleEnd) t
                do
                   forcingTimeCycle = forcingTimeCycle - forcingGroup % 
                   if (forcingTimeCycle .gt. forcingGroup % forcingCycle
                        forcingTimeCycle .le. forcingGroup % forcingCycl
                enddo
             endif

          endif

       endif

       ! other initialization types
       if (trim(forcingStream % forcingInitializationType) == "next") th

          if (forcingGroup % forcingCycleStartInclusive) then

             if (forcingTimeCycle .lt. forcingGroup % forcingCycleStart)

                do iTime2 = 1, forcingStream % nTimeStencil
                   if (forcingStream % forcingTimes(iTime2) .ge. forcing
                      forcingTimeCycle = forcingStream % forcingTimes(iT
                      exit
                   endif
                enddo ! iTime2

             endif

          else

             if (forcingTimeCycle .le. forcingGroup % forcingCycleStart)

                do iTime2 = 1, forcingStream % nTimeStencil
                   if (forcingStream % forcingTimes(iTime2) .gt. forcing
                      forcingTimeCycle = forcingStream % forcingTimes(iT
                      exit
                   endif
                enddo ! iTime2

             endif

          endif

       endif

       ! load the data into the slot
       call mpas_get_time(forcingTimeCycle, dateTimeString=forcingTimeSt
       FORCING_DEBUG_WRITE('-- Forcing: get_initial_forcing_data: READ A
       call MPAS_stream_mgr_read(&
            streamManager, &
            forcingStream % forcingStreamID, &
            timeLevel=iTime, &
            when=forcingTimeStr, &
            whence=MPAS_STREAM_EXACT_TIME, &
            rightNow=.true., &
            ierr=ierr)

       if (ierr /= 0) then
          call mpas_log_write('Forcing: get_initial_forcing_data: READ: 
       endif

       FORCING_DEBUG_WRITE('-- Forcing: get_initial_forcing_data: $i '//

    enddo ! iTime

    if (interpolateAtInit .and. .not. restart) then

       ! interpolate data
       currentForcingTime = mpas_get_clock_time(forcingGroup % forcingCl

       call forcing_data_interpolation(&
            forcingGroup % domain_ptr, &
            forcingStream, &
            currentForcingTime)

    endif

  end subroutine get_initial_forcing_data!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  mpas_forcing_get_forcing
!
!> \brief Get the forcing data and do interpolation for a forcing group
!> \author Adrian K. Turner, LANL
!> \date September 25th 2014
!> \details
!>  Loop over all the individual forcing fields  in the forcing group
!>  and get the data and perform the time interpolation.
!>  'forcingGroupHead' is the forcing group object, 'forcingGroupName'
!>  is the name of the forcing group to read data into, 'streamManager'
!>  is the stream manager that will perform the IO and 'dt' is the curre
!>  time step duration.
!
!-----------------------------------------------------------------------

  subroutine mpas_forcing_get_forcing(&!{{{
       forcingGroupHead, &
       forcingGroupName, &
       streamManager, &
       dt)

    type(mpas_forcing_group_type), pointer :: &
         forcingGroupHead ! the forcing group linked list

    character(len=*), intent(in) :: &
         forcingGroupName !< Input: the idenifying name of the forcing g

    type (MPAS_streamManager_type), intent(inout) :: &
         streamManager ! stream manager

    real(kind=RKIND), intent(in) :: &
         dt !< Input: the current time step

    type(mpas_forcing_group_type), pointer :: &
         forcingGroup ! the forcing group linked list

    type(mpas_forcing_stream_type), pointer :: &
         forcingStream ! forcing stream iterator

    FORCING_DEBUG_WRITE('-- Forcing: mpas_forcing_get_forcings: forcingG

    ! loop over forcings linked list
    forcingGroup => forcingGroupHead
    do while (associated(forcingGroup))

       ! only get forcings for correct forcings
       if (trim(forcingGroup % forcingGroupName) == trim(forcingGroupNam

          ! advance the forcing time
          call mpas_advance_forcing_clock(forcingGroup, dt)

          ! cycle the forcing clock
          if (forcingGroup % forcingCycleUse) then
             if (forcingGroup % forcingCycleStartInclusive) &
                  call cycle_forcing_clock(forcingGroup)
          endif

          ! loop over individual forcing fields
          forcingStream => forcingGroup % stream
          do while (associated(forcingStream))

             ! get the individual forcing
             call get_forcing(&
                  forcingGroup, &
                  forcingStream, &
                  streamManager)

             forcingStream => forcingStream % next
          enddo

          ! cycle the forcing clock
          if (forcingGroup % forcingCycleUse) then
             if (.not. forcingGroup % forcingCycleStartInclusive) &
                  call cycle_forcing_clock(forcingGroup)
          endif

          exit
       endif

       forcingGroup => forcingGroup % next
    end do

  end subroutine mpas_forcing_get_forcing!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  mpas_advance_forcing_clock
!
!> \brief set the forcing clock
!> \author Adrian K. Turner, LANL
!> \date September 29th 2014
!> \details
!>  Before doing the forcing read and interpolation increment the forcin
!>  group clock forward by the timestep
!
!-----------------------------------------------------------------------

  subroutine mpas_advance_forcing_clock(&!{{{
       forcingGroup, &
       dt)

    type(mpas_forcing_group_type), pointer :: &
         forcingGroup ! the forcing group object

    real(kind=RKIND), intent(in) :: &
         dt !< Input: the simulation time step

    type(MPAS_TimeInterval_type) :: &
         timeStep ! time step interval

    ! increment clock with timestep
    call mpas_set_timeInterval(timeStep, dt=dt)
    !call mpas_log_write('time step from mpas_set_timeInterval: $i $i $i
    call mpas_advance_clock(forcingGroup % forcingClock, timeStep)

  end subroutine mpas_advance_forcing_clock!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  cycle_forcing_clock
!
!> \brief cycle the forcing clock
!> \author Adrian K. Turner, LANL
!> \date September 29th 2014
!> \details
!>  Check to see if it needs cycling and cycle it if it does
!
!-----------------------------------------------------------------------

  subroutine cycle_forcing_clock(&!{{{
       forcingGroup)

    type(mpas_forcing_group_type), pointer :: &
         forcingGroup ! the forcing group object

    type(MPAS_Time_type) :: &
         oldForingClockTime, & ! the initial forcing clock time
         newForcingClockTime ! the forcing clock time after cycling

    integer :: &
         iTime ! forcing times index

    type(mpas_forcing_stream_type), pointer :: &
         forcingStream

    ! check if cycling alarm is ringing
    if (mpas_is_alarm_ringing(forcingGroup % forcingClock, forcingGroup 

       FORCING_DEBUG_WRITE('-- Forcing: set_forcing_clock: cycle forcing

       ! if ringing cycle the clock
       oldForingClockTime = mpas_get_clock_time(forcingGroup % forcingCl
       newForcingClockTime = oldForingClockTime - forcingGroup % forcing
       call mpas_set_clock_time(forcingGroup % forcingClock, newForcingC

       ! if ringing cycle the forcing times
       forcingStream => forcingGroup % stream
       do while (associated(forcingStream))

          ! cycle all the current forcing times
          do iTime = 1, forcingStream % nTimeStencil
             forcingStream % forcingTimes(iTime) = forcingStream % forci
          enddo ! iTime

          forcingStream => forcingStream % next
       enddo

    endif ! forcingCycleAlarmID ringing

  end subroutine cycle_forcing_clock!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  mpas_forcing_get_forcing_time
!
!> \brief return the current forcing time
!> \author Adrian K. Turner, LANL
!> \date 24th November 2014
!> \details
!>  Return the current forcing clock time for a forcing group.
!>  'forcingGroupHead' is the forcing group object, 'forcingGroupName'
!>  is the name of the forcing group to get the time for and
!>  'forcingTime' is the output forcing group current clock time.
!
!-----------------------------------------------------------------------

  subroutine mpas_forcing_get_forcing_time(&!{{{
       forcingGroupHead, &
       forcingGroupName, &
       forcingTime)

    type(mpas_forcing_group_type), pointer :: &
         forcingGroupHead ! the forcing group linked list

    character(len=*), intent(in) :: &
         forcingGroupName !< Input: the idenifying name of the forcing g

    type(MPAS_Time_type), intent(out) :: &
         forcingTime ! the current forcing time for the forcing group

    type(mpas_forcing_group_type), pointer :: &
         forcingGroup ! forcing group iterator

    ! loop over forcings linked list
    forcingGroup => forcingGroupHead
    do while (associated(forcingGroup))

       ! only get forcings for correct forcings
       if (trim(forcingGroup % forcingGroupName) == trim(forcingGroupNam

          forcingTime = mpas_get_clock_time(forcingGroup % forcingClock,

       endif

       forcingGroup => forcingGroup % next
    end do

  end subroutine mpas_forcing_get_forcing_time!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_forcing
!
!> \brief Perform the forcing on the individual forcing stream
!> \author Adrian K. Turner, LANL
!> \date September 25th 2014
!> \details
!>  Get the data for the new forcing time and perform the time
!>  interpolation for all the fields in a forcing stream
!
!-----------------------------------------------------------------------

  subroutine get_forcing(&!{{{
       forcingGroup, &
       forcingStream, &
       streamManager)

    type(mpas_forcing_group_type), pointer :: &
         forcingGroup ! the forcing group object

    type(mpas_forcing_stream_type), pointer :: &
         forcingStream ! the forcing object

    type (MPAS_streamManager_type), intent(inout) :: &
         streamManager ! the stream manager

    type(MPAS_Time_type) :: &
         currentTime, & ! the current forcing time
         forcingTimeNew ! the next forcing time

    character(len=strKIND) :: &
         forcingTimeCycleStr, & ! the cycled forcing time
         forcingTimeStr         ! time string of forcing

    integer :: &
         iTime, & ! forcing times index
         ierr ! status of stream read

    FORCING_DEBUG_WRITE('-- Forcing: mpas_forcing_get_forcing: $l' COMMA

    ! get current forcing time
    currentTime = mpas_get_clock_time(forcingGroup % forcingClock, MPAS_

    ! check alarm to see if ringing for crossed forcing time
    if (mpas_is_alarm_ringing(forcingGroup % forcingClock, forcingStream
       ! need to load new data

       FORCING_DEBUG_WRITE('-- Forcing: mpas_forcing_get_forcing: READ')

       ! reset the forcing alarm
       call mpas_reset_clock_alarm(forcingGroup % forcingClock, forcingS

       ! swap times
       do iTime = 1, forcingStream % nTimeStencil-1
          forcingStream % forcingTimes(iTime) = forcingStream % forcingT
       enddo ! iTime

       ! shift data
       call forcing_shift_data(&
            forcingGroup % domain_ptr, &
            forcingStream)

       ! determine new time to load data from
       forcingTimeNew = forcingStream % forcingTimes(forcingStream % nTi
            forcing_interval(forcingStream, forcingStream % forcingTimes

       ! add the new time to the final time slot
       forcingStream % forcingTimes(forcingStream % nTimeStencil) = forc

       ! cycle this new time if needed
       if (forcingGroup % forcingCycleUse) then
          if ( (      forcingGroup % forcingCycleStartInclusive .and. fo
               (.not. forcingGroup % forcingCycleStartInclusive .and. fo
             forcingTimeNew = forcingTimeNew - forcingGroup % forcingCyc
          endif
       endif

       ! load the data into last slot
       call mpas_get_time(forcingTimeNew, dateTimeString=forcingTimeCycl
       call MPAS_stream_mgr_read(&
            streamManager, &
            forcingStream % forcingStreamID, &
            timeLevel=forcingStream % nTimeStencil, &
            when=forcingTimeCycleStr, &
            whence=MPAS_STREAM_EXACT_TIME, &
            rightNow=.true., &
            ierr=ierr)

       if (ierr /= 0) then
          call mpas_log_write('Forcing: mpas_forcing_get_forcing: READ: 
       endif

       FORCING_DEBUG_WRITE('-- Forcing: mpas_forcing_get_forcing: READ: 

    endif ! forcingAlarmID ringing

    ! interpolate data
    call forcing_data_interpolation(&
         forcingGroup % domain_ptr, &
         forcingStream, &
         currentTime)

  end subroutine get_forcing!}}}

!-----------------------------------------------------------------------
! Interpolation
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  interpolation_time_stencil_info
!
!> \brief return time stencil info
!> \author Adrian K. Turner, LANL
!> \date September 25th 2014
!> \details
!>  Given a particular interpolation type return the size of the time
!>  stencil and the number of forcing times earlier and later than the
!>  current forcing time
!
!-----------------------------------------------------------------------

  subroutine interpolation_time_stencil_info(&!{{{
       interpolationType, &
       stencilSize, &
       stencilSizeLower, &
       stencilSizeUpper)

    character(len=*), intent(in) :: &
         interpolationType !< Input: the interpolation type

    integer, intent(out) :: &
         stencilSize, &      !< Output: the time stencil size
         stencilSizeLower, & !< Output: the time stencil size below the 
         stencilSizeUpper    !< Output: the time stencil size above the 

    select case (trim(interpolationType))
    case ("linear")
       stencilSize = 2
       stencilSizeLower = 1
       stencilSizeUpper = 1
    case ("constant")
       stencilSize = 2
       stencilSizeLower = 1
       stencilSizeUpper = 1
    case ("four_point_polynomial")
       stencilSize = 4
       stencilSizeLower = 2
       stencilSizeUpper = 2
    case default
       call mpas_log_write('Forcing: Unknown forcing interpolation type'
    end select

  end subroutine interpolation_time_stencil_info!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_interpolants
!
!> \brief Calculate the interpolants used to perform forcing interpolati
!> \author Adrian K. Turner, LANL
!> \date September 25th 2014
!> \details
!>  Given the current time and forcing times calculate the correct
!>  interpolants given the interpolation type
!
!-----------------------------------------------------------------------

  subroutine get_interpolants(interpolants, forcingStream, currentTime)!

    real(kind=RKIND), dimension(:), intent(out) :: &
         interpolants !< Output: interpolation weights

    type (mpas_forcing_stream_type), intent(in) :: &
         forcingStream !< Input: the forcing object

    type (MPAS_Time_Type), intent(in) :: &
         currentTime !< Input: the current forcing clock time

    select case (trim(forcingStream % interpolationType))
    case ("linear")
       call get_interpolants_linear(interpolants, forcingStream, current
    case ("constant")
       call get_interpolants_constant(interpolants, forcingStream, curre
    case ("four_point_polynomial")
       call get_interpolants_four_point_polynomial(interpolants, forcing
    case default
       call mpas_log_write('Forcing: Unknown forcing interpolation type'
    end select

  end subroutine get_interpolants!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_interpolants_linear
!
!> \brief Calculate the interpolants used to perform forcing interpolati
!> \author Adrian K. Turner, LANL
!> \date September 25th 2014
!> \details
!>  Given the current time and forcing times calculate the correct
!>  interpolants with linear interpolation
!
!-----------------------------------------------------------------------

  subroutine get_interpolants_linear(interpolants, forcingStream, curren

    real(kind=RKIND), dimension(:), intent(out) :: &
         interpolants !< Output: interpolation weights

    type (mpas_forcing_stream_type), intent(in) :: &
         forcingStream !< Input: the forcing object

    type (MPAS_Time_Type), intent(in) :: &
         currentTime !< Input: the current forcing clock time

    type (MPAS_TimeInterval_Type) :: &
         diff, &  ! time interval between forcing times
         diff1, & ! time interval between current time and earlier forci
         diff2    ! time interval between current time and later forcing

    real(kind=RKIND) :: &
         diffr, &  ! real versions of above
         diffr1, & ! real versions of above
         diffr2    ! real versions of above

    diff = forcingStream % forcingTimes(2) - forcingStream % forcingTime
    diff1 = currentTime - forcingStream % forcingTimes(1)
    diff2 = forcingStream % forcingTimes(2) - currentTime

    call mpas_get_timeInterval(diff, forcingStream % forcingTimes(1), dt
    call mpas_get_timeInterval(diff1, forcingStream % forcingTimes(1), d
    call mpas_get_timeInterval(diff2, currentTime, dt=diffr2)

    !call mpas_log_write('diffr2 $r, diffr, $r', realArgs=(/ diffr2, dif
    interpolants(1) = diffr2 / diffr
    interpolants(2) = 1.0_RKIND - interpolants(1) !diffr1 / diffr
    

  end subroutine get_interpolants_linear!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_interpolants_constant
!
!> \brief Calculate the interpolants used to perform forcing interpolati
!> \author Adrian K. Turner, LANL
!> \date September 25th 2014
!> \details
!>  Given the current time and forcing times calculate the correct
!>  interpolants with piecewise constant interpolation

!-----------------------------------------------------------------------

  subroutine get_interpolants_constant(interpolants, forcingStream, curr

    real(kind=RKIND), dimension(:), intent(out) :: &
         interpolants !< Output: interpolation weights

    type (mpas_forcing_stream_type), intent(in) :: &
         forcingStream !< Input: the forcing object

    type (MPAS_Time_Type), intent(in) :: &
         currentTime !< Input: the current forcing clock time

    type (MPAS_TimeInterval_Type) :: &
         diff1, & ! time interval between current time and earlier forci
         diff2    ! time interval between current time and later forcing

    diff1 = currentTime - forcingStream % forcingTimes(1)
    diff2 = forcingStream % forcingTimes(2) - currentTime

    if (diff2 > diff1) then
       interpolants(1) = 1.0_RKIND
       interpolants(2) = 0.0_RKIND
    else
       interpolants(1) = 0.0_RKIND
       interpolants(2) = 1.0_RKIND
    endif

  end subroutine get_interpolants_constant!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_interpolants_four_point_polynomial
!
!> \brief Calculate the interpolants used to perform forcing interpolati
!> \author Adrian K. Turner, LANL
!> \date September 25th 2014
!> \details
!>  Given the forcing times calculate the interpolation weights for
!>  a four point Lagrange polynomial interpolation
!
!-----------------------------------------------------------------------

  subroutine get_interpolants_four_point_polynomial(interpolants, forcin

    real(kind=RKIND), dimension(:), intent(out) :: &
         interpolants !< Output: interpolation weights

    type (mpas_forcing_stream_type), intent(in) :: &
         forcingStream !< Input: the forcing object

    type (MPAS_Time_Type), intent(in) :: &
         currentTime !< Input: the current forcing clock time

    type (MPAS_TimeInterval_Type) :: &
         x0_interval, x1_interval, x2_interval, x3_interval, x4_interval

    real(kind=RKIND) :: &
         x0, x1, x2, x3, x4

    x0_interval = currentTime - currentTime
    x1_interval = forcingStream % forcingTimes(1) - currentTime
    x2_interval = forcingStream % forcingTimes(2) - currentTime
    x3_interval = forcingStream % forcingTimes(3) - currentTime
    x4_interval = forcingStream % forcingTimes(4) - currentTime

    call mpas_get_timeInterval(x0_interval, currentTime, dt=x0)
    call mpas_get_timeInterval(x1_interval, currentTime, dt=x1)
    call mpas_get_timeInterval(x2_interval, currentTime, dt=x2)
    call mpas_get_timeInterval(x3_interval, currentTime, dt=x3)
    call mpas_get_timeInterval(x4_interval, currentTime, dt=x4)

    interpolants(1) = ((x0 - x2) / (x1 - x2)) * ((x0 - x3) / (x1 - x3)) 
    interpolants(2) = ((x0 - x1) / (x2 - x1)) * ((x0 - x3) / (x2 - x3)) 
    interpolants(3) = ((x0 - x1) / (x3 - x1)) * ((x0 - x2) / (x3 - x2)) 
    interpolants(4) = ((x0 - x1) / (x4 - x1)) * ((x0 - x2) / (x4 - x2)) 

  end subroutine get_interpolants_four_point_polynomial!}}}

!-----------------------------------------------------------------------
! arrays
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  setup_input_fields
!
!> \brief creates the input fields
!> \author Adrian K. Turner, LANL
!> \date October 9th, 2014
!> \details
!>  This duplicates the output field with the same number of time levels
!>  as the time stencil. Data is read into here before interpolation.
!
!-----------------------------------------------------------------------

  subroutine setup_input_fields(&!{{{
       forcingField, &
       forcingStream, &
       streamManager, &
       domain)

    type(mpas_forcing_field_type), pointer :: &
         forcingField ! forcing field object

    type(mpas_forcing_stream_type), pointer :: &
         forcingStream ! forcing stream

    type (MPAS_streamManager_type), intent(inout) :: &
         streamManager ! stream manager

    type(domain_type), pointer :: domain

    type (block_type), pointer :: &
         block ! block object

    type (MPAS_pool_type), pointer :: &
         forcingPoolOutput, & ! forcing output pool
         forcingPoolInput, &  ! forcing input pool
         forcingPoolInputPrev

    type (MPAS_pool_field_info_type) :: &
         forcingPoolInfo ! pool info

    ! input and output fields
    type(field0DReal), pointer :: field0DRealInput, field0DRealOutput, f
    type(field1DReal), pointer :: field1DRealInput, field1DRealOutput, f
    type(field2DReal), pointer :: field2DRealInput, field2DRealOutput, f
    type(field3DReal), pointer :: field3DRealInput, field3DRealOutput, f
    type(field4DReal), pointer :: field4DRealInput, field4DRealOutput, f
    type(field5DReal), pointer :: field5DRealInput, field5DRealOutput, f

    type(field0DInteger), pointer :: field0DIntInput, field0DIntOutput, 
    type(field1DInteger), pointer :: field1DIntInput, field1DIntOutput, 
    type(field2DInteger), pointer :: field2DIntInput, field2DIntOutput, 
    type(field3DInteger), pointer :: field3DIntInput, field3DIntOutput, 

    ! field arrays
    type(field0DReal), dimension(:), pointer :: field0DRealArray
    type(field1DReal), dimension(:), pointer :: field1DRealArray
    type(field2DReal), dimension(:), pointer :: field2DRealArray
    type(field3DReal), dimension(:), pointer :: field3DRealArray
    type(field4DReal), dimension(:), pointer :: field4DRealArray
    type(field5DReal), dimension(:), pointer :: field5DRealArray

    type(field0DInteger), dimension(:), pointer :: field0DIntArray
    type(field1DInteger), dimension(:), pointer :: field1DIntArray
    type(field2DInteger), dimension(:), pointer :: field2DIntArray
    type(field3DInteger), dimension(:), pointer :: field3DIntArray

    character(len=strKIND) :: &
         fieldnameInput, & ! input field name
         poolnameInput     ! input pool name

    integer :: &
         iTime, & ! index of forcing times
         ierr ! error flag

    logical :: &
         lInputPoolCreated

    ! get the input field and pool name
    fieldnameInput = trim(forcingField % fieldname)//"_forcing_input"
    poolnameInput  = trim(forcingField % poolname)//"_forcing_input"

    ! remove the ouput field to the stream
    call MPAS_stream_mgr_set_property(&
         streamManager, trim(forcingStream % forcingStreamID), MPAS_STRE
    if (ierr /= 0) then
       call mpas_log_write('Forcing: setup_input_fields: MPAS_stream_mgr
    endif
    call MPAS_stream_mgr_remove_field(&
         streamManager, trim(forcingStream % forcingStreamID), trim(forc
    if (ierr /= 0) then
       call mpas_log_write('Forcing: setup_input_fields: MPAS_stream_mgr
    endif

    ! loop over blocks
    block => domain % blocklist
    do while (associated(block))

       ! get the output pool
       call MPAS_pool_get_subpool(block % structs, trim(forcingField % p
       forcingPoolInfo % nDims = -1
       call MPAS_pool_get_field_info(forcingPoolOutput, trim(forcingFiel
       if (forcingPoolInfo % nDims == -1) then
          call mpas_log_write('Forcing: setup_input_fields: fieldname ' 
               ' does not exist in poolname: ' // trim(forcingField % po
       endif

       ! create the new input forcing pool if needed
       lInputPoolCreated = .false.

       nullify(forcingPoolInput)

       if (MPAS_pool_exists(block % structs, trim(poolnameInput), forcin
          call MPAS_pool_get_subpool(block % structs, trim(poolnameInput
       endif

       if (.not. associated(forcingPoolInput)) then
          call MPAS_pool_create_pool(forcingPoolInput)
          lInputPoolCreated = .true.
       endif

       if (forcingPoolInfo % fieldType == MPAS_POOL_REAL) then

          select case (forcingPoolInfo % nDims)
          case (0)

             ! get the output field
             call MPAS_pool_get_field(forcingPoolOutput, trim(forcingFie
             ! allocate the time levels for the input field
             allocate(field0DRealArray(forcingStream % nTimeStencil))
             ! loop over the desired time levels
             do iTime = 1, forcingStream % nTimeStencil
                ! get temporary copy of output field
                call MPAS_duplicate_field(field0DRealOutput, field0DReal
                ! set the input time level field to the temporary field
                field0DRealArray(iTime) = field0DRealInput
                ! nullify the next/prev pointers in the input time level
                nullify(field0DRealArray(iTime) % next)
                nullify(field0DRealArray(iTime) % prev)
                ! if we have a previous block link the fields in the blo
                if (associated(block % prev)) then
                   ! get the input field from the previous block
                   call mpas_pool_get_subpool(block % prev % structs, po
                   call mpas_pool_get_field(forcingPoolInputPrev, fieldn
                   ! link the previous and current fields
                   field0DRealInputPrev % next => field0DRealArray(iTime
                   field0DRealArray(iTime) % prev => field0DRealInputPre
                endif
             enddo ! iTime
             ! add the input field to the pools
             call MPAS_pool_add_field(forcingPoolInput, fieldnameInput, 
             call MPAS_pool_add_field(block % allFields, fieldnameInput,

          case (1)

             ! get the output field
             call MPAS_pool_get_field(forcingPoolOutput, trim(forcingFie
             ! allocate the time levels for the input field
             allocate(field1DRealArray(forcingStream % nTimeStencil))
             ! loop over the desired time levels
             do iTime = 1, forcingStream % nTimeStencil
                ! get temporary copy of output field
                call MPAS_duplicate_field(field1DRealOutput, field1DReal
                ! set the input time level field to the temporary field
                field1DRealArray(iTime) = field1DRealInput
                ! nullify the next/prev pointers in the input time level
                nullify(field1DRealArray(iTime) % next)
                nullify(field1DRealArray(iTime) % prev)
                ! if we have a previous block link the fields in the blo
                if (associated(block % prev)) then
                   ! get the input field from the previous block
                   call mpas_pool_get_subpool(block % prev % structs, po
                   call mpas_pool_get_field(forcingPoolInputPrev, fieldn
                   ! link the previous and current fields
                   field1DRealInputPrev % next => field1DRealArray(iTime
                   field1DRealArray(iTime) % prev => field1DRealInputPre
                endif
             enddo ! iTime
             ! add the input field to the pools
             call MPAS_pool_add_field(forcingPoolInput, fieldnameInput, 
             call MPAS_pool_add_field(block % allFields, fieldnameInput,

          case (2)

             ! get the output field
             call MPAS_pool_get_field(forcingPoolOutput, trim(forcingFie
             ! allocate the time levels for the input field
             allocate(field2DRealArray(forcingStream % nTimeStencil))
             ! loop over the desired time levels
             do iTime = 1, forcingStream % nTimeStencil
                ! get temporary copy of output field
                call MPAS_duplicate_field(field2DRealOutput, field2DReal
                ! set the input time level field to the temporary field
                field2DRealArray(iTime) = field2DRealInput
                ! nullify the next/prev pointers in the input time level
                nullify(field2DRealArray(iTime) % next)
                nullify(field2DRealArray(iTime) % prev)
                ! if we have a previous block link the fields in the blo
                if (associated(block % prev)) then
                   ! get the input field from the previous block
                   call mpas_pool_get_subpool(block % prev % structs, po
                   call mpas_pool_get_field(forcingPoolInputPrev, fieldn
                   ! link the previous and current fields
                   field2DRealInputPrev % next => field2DRealArray(iTime
                   field2DRealArray(iTime) % prev => field2DRealInputPre
                endif
             enddo ! iTime
             ! add the input field to the pools
             call MPAS_pool_add_field(forcingPoolInput, fieldnameInput, 
             call MPAS_pool_add_field(block % allFields, fieldnameInput,

          case (3)

             ! get the output field
             call MPAS_pool_get_field(forcingPoolOutput, trim(forcingFie
             ! allocate the time levels for the input field
             allocate(field3DRealArray(forcingStream % nTimeStencil))
             ! loop over the desired time levels
             do iTime = 1, forcingStream % nTimeStencil
                ! get temporary copy of output field
                call MPAS_duplicate_field(field3DRealOutput, field3DReal
                ! set the input time level field to the temporary field
                field3DRealArray(iTime) = field3DRealInput
                ! nullify the next/prev pointers in the input time level
                nullify(field3DRealArray(iTime) % next)
                nullify(field3DRealArray(iTime) % prev)
                ! if we have a previous block link the fields in the blo
                if (associated(block % prev)) then
                   ! get the input field from the previous block
                   call mpas_pool_get_subpool(block % prev % structs, po
                   call mpas_pool_get_field(forcingPoolInputPrev, fieldn
                   ! link the previous and current fields
                   field3DRealInputPrev % next => field3DRealArray(iTime
                   field3DRealArray(iTime) % prev => field3DRealInputPre
                endif
             enddo ! iTime
             ! add the input field to the pools
             call MPAS_pool_add_field(forcingPoolInput, fieldnameInput, 
             call MPAS_pool_add_field(block % allFields, fieldnameInput,

          case (4)

             ! get the output field
             call MPAS_pool_get_field(forcingPoolOutput, trim(forcingFie
             ! allocate the time levels for the input field
             allocate(field4DRealArray(forcingStream % nTimeStencil))
             ! loop over the desired time levels
             do iTime = 1, forcingStream % nTimeStencil
                ! get temporary copy of output field
                call MPAS_duplicate_field(field4DRealOutput, field4DReal
                ! set the input time level field to the temporary field
                field4DRealArray(iTime) = field4DRealInput
                ! nullify the next/prev pointers in the input time level
                nullify(field4DRealArray(iTime) % next)
                nullify(field4DRealArray(iTime) % prev)
                ! if we have a previous block link the fields in the blo
                if (associated(block % prev)) then
                   ! get the input field from the previous block
                   call mpas_pool_get_subpool(block % prev % structs, po
                   call mpas_pool_get_field(forcingPoolInputPrev, fieldn
                   ! link the previous and current fields
                   field4DRealInputPrev % next => field4DRealArray(iTime
                   field4DRealArray(iTime) % prev => field4DRealInputPre
                endif
             enddo ! iTime
             ! add the input field to the pools
             call MPAS_pool_add_field(forcingPoolInput, fieldnameInput, 
             call MPAS_pool_add_field(block % allFields, fieldnameInput,

          case (5)

             ! get the output field
             call MPAS_pool_get_field(forcingPoolOutput, trim(forcingFie
             ! allocate the time levels for the input field
             allocate(field5DRealArray(forcingStream % nTimeStencil))
             ! loop over the desired time levels
             do iTime = 1, forcingStream % nTimeStencil
                ! get temporary copy of output field
                call MPAS_duplicate_field(field5DRealOutput, field5DReal
                ! set the input time level field to the temporary field
                field5DRealArray(iTime) = field5DRealInput
                ! nullify the next/prev pointers in the input time level
                nullify(field5DRealArray(iTime) % next)
                nullify(field5DRealArray(iTime) % prev)
                ! if we have a previous block link the fields in the blo
                if (associated(block % prev)) then
                   ! get the input field from the previous block
                   call mpas_pool_get_subpool(block % prev % structs, po
                   call mpas_pool_get_field(forcingPoolInputPrev, fieldn
                   ! link the previous and current fields
                   field5DRealInputPrev % next => field5DRealArray(iTime
                   field5DRealArray(iTime) % prev => field5DRealInputPre
                endif
             enddo ! iTime
             ! add the input field to the pools
             call MPAS_pool_add_field(forcingPoolInput, fieldnameInput, 
             call MPAS_pool_add_field(block % allFields, fieldnameInput,

          end select

       else if (forcingPoolInfo % fieldType == MPAS_POOL_INTEGER) then

          select case (forcingPoolInfo % nDims)
          case (0)

             ! get the output field
             call MPAS_pool_get_field(forcingPoolOutput, trim(forcingFie
             ! allocate the time levels for the input field
             allocate(field0DIntArray(forcingStream % nTimeStencil))
             ! loop over the desired time levels
             do iTime = 1, forcingStream % nTimeStencil
                ! get temporary copy of output field
                call MPAS_duplicate_field(field0DIntOutput, field0DIntIn
                ! set the input time level field to the temporary field
                field0DIntArray(iTime) = field0DIntInput
                ! nullify the next/prev pointers in the input time level
                nullify(field0DIntArray(iTime) % next)
                nullify(field0DIntArray(iTime) % prev)
                ! if we have a previous block link the fields in the blo
                if (associated(block % prev)) then
                   ! get the input field from the previous block
                   call mpas_pool_get_subpool(block % prev % structs, po
                   call mpas_pool_get_field(forcingPoolInputPrev, fieldn
                   ! link the previous and current fields
                   field0DIntInputPrev % next => field0DIntArray(iTime)
                   field0DIntArray(iTime) % prev => field0DIntInputPrev
                endif
             enddo ! iTime
             ! add the input field to the pools
             call MPAS_pool_add_field(forcingPoolInput, fieldnameInput, 
             call MPAS_pool_add_field(block % allFields, fieldnameInput,

          case (1)

             ! get the output field
             call MPAS_pool_get_field(forcingPoolOutput, trim(forcingFie
             ! allocate the time levels for the input field
             allocate(field1DIntArray(forcingStream % nTimeStencil))
             ! loop over the desired time levels
             do iTime = 1, forcingStream % nTimeStencil
                ! get temporary copy of output field
                call MPAS_duplicate_field(field1DIntOutput, field1DIntIn
                ! set the input time level field to the temporary field
                field1DIntArray(iTime) = field1DIntInput
                ! nullify the next/prev pointers in the input time level
                nullify(field1DIntArray(iTime) % next)
                nullify(field1DIntArray(iTime) % prev)
                ! if we have a previous block link the fields in the blo
                if (associated(block % prev)) then
                   ! get the input field from the previous block
                   call mpas_pool_get_subpool(block % prev % structs, po
                   call mpas_pool_get_field(forcingPoolInputPrev, fieldn
                   ! link the previous and current fields
                   field1DIntInputPrev % next => field1DIntArray(iTime)
                   field1DIntArray(iTime) % prev => field1DIntInputPrev
                endif
             enddo ! iTime
             ! add the input field to the pools
             call MPAS_pool_add_field(forcingPoolInput, fieldnameInput, 
             call MPAS_pool_add_field(block % allFields, fieldnameInput,

          case (2)

             ! get the output field
             call MPAS_pool_get_field(forcingPoolOutput, trim(forcingFie
             ! allocate the time levels for the input field
             allocate(field2DIntArray(forcingStream % nTimeStencil))
             ! loop over the desired time levels
             do iTime = 1, forcingStream % nTimeStencil
                ! get temporary copy of output field
                call MPAS_duplicate_field(field2DIntOutput, field2DIntIn
                ! set the input time level field to the temporary field
                field2DIntArray(iTime) = field2DIntInput
                ! nullify the next/prev pointers in the input time level
                nullify(field2DIntArray(iTime) % next)
                nullify(field2DIntArray(iTime) % prev)
                ! if we have a previous block link the fields in the blo
                if (associated(block % prev)) then
                   ! get the input field from the previous block
                   call mpas_pool_get_subpool(block % prev % structs, po
                   call mpas_pool_get_field(forcingPoolInputPrev, fieldn
                   ! link the previous and current fields
                   field2DIntInputPrev % next => field2DIntArray(iTime)
                   field2DIntArray(iTime) % prev => field2DIntInputPrev
                endif
             enddo ! iTime
             ! add the input field to the pools
             call MPAS_pool_add_field(forcingPoolInput, fieldnameInput, 
             call MPAS_pool_add_field(block % allFields, fieldnameInput,

          case (3)

             ! get the output field
             call MPAS_pool_get_field(forcingPoolOutput, trim(forcingFie
             ! allocate the time levels for the input field
             allocate(field3DIntArray(forcingStream % nTimeStencil))
             ! loop over the desired time levels
             do iTime = 1, forcingStream % nTimeStencil
                ! get temporary copy of output field
                call MPAS_duplicate_field(field3DIntOutput, field3DIntIn
                ! set the input time level field to the temporary field
                field3DIntArray(iTime) = field3DIntInput
                ! nullify the next/prev pointers in the input time level
                nullify(field3DIntArray(iTime) % next)
                nullify(field3DIntArray(iTime) % prev)
                ! if we have a previous block link the fields in the blo
                if (associated(block % prev)) then
                   ! get the input field from the previous block
                   call mpas_pool_get_subpool(block % prev % structs, po
                   call mpas_pool_get_field(forcingPoolInputPrev, fieldn
                   ! link the previous and current fields
                   field3DIntInputPrev % next => field3DIntArray(iTime)
                   field3DIntArray(iTime) % prev => field3DIntInputPrev
                endif
             enddo ! iTime
             ! add the input field to the pools
             call MPAS_pool_add_field(forcingPoolInput, fieldnameInput, 
             call MPAS_pool_add_field(block % allFields, fieldnameInput,

             !call MPAS_pool_links_pools

          end select

       else

          ! unsupported forcing type
          call mpas_log_write('Forcing: Forcing only supports REAL and I
               intArgs=(/forcingPoolInfo % fieldType/))

       endif

       ! add the new input pool to the block
       if (lInputPoolCreated) then
          call MPAS_pool_add_subpool(block % structs, trim(poolnameInput
       endif

       block => block % next
    enddo ! blocklist

    ! add the input field to the stream
    call MPAS_stream_mgr_add_field(&
         streamManager, trim(forcingStream % forcingStreamID), trim(fiel
    if (ierr /= 0) then
       call mpas_log_write('Forcing: setup_input_fields: MPAS_stream_mgr
    endif
    call MPAS_stream_mgr_set_property(&
         streamManager, trim(forcingStream % forcingStreamID), MPAS_STRE
    if (ierr /= 0) then
       call mpas_log_write('Forcing: setup_input_fields: MPAS_stream_mgr
    endif

  end subroutine setup_input_fields!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  forcing_data_interpolation
!
!> \brief Perform forcing interpolation
!> \author Adrian K. Turner, LANL
!> \date September 25th 2014
!> \details
!>  Given two input times and time level data perform interpolation
!>  to produce output data
!
!-----------------------------------------------------------------------

  subroutine forcing_data_interpolation(&!{{{
       domain, &
       forcingStream, &
       currentTime)

    type (domain_type), pointer :: &
         domain ! domain object

    type (mpas_forcing_stream_type), intent(in) :: &
         forcingStream !< Input: forcing object

    type (MPAS_Time_Type), intent(in) :: &
         currentTime !< Input: the current forcing time

    type (MPAS_pool_type), pointer :: &
         forcingPoolInput, & ! the input pool
         forcingPoolOutput   ! the output pool

    type (MPAS_pool_field_info_type) :: &
         forcingPoolInfo ! the pool info object

    real(kind=RKIND), dimension(:), allocatable :: &
         interpolants ! the interpolation weights

    ! data arrays
    real(kind=RKIND),                       pointer :: field0DRealInput,
    real(kind=RKIND), dimension(:),         pointer :: field1DRealInput,
    real(kind=RKIND), dimension(:,:),       pointer :: field2DRealInput,
    real(kind=RKIND), dimension(:,:,:),     pointer :: field3DRealInput,
    real(kind=RKIND), dimension(:,:,:,:),   pointer :: field4DRealInput,
    real(kind=RKIND), dimension(:,:,:,:,:), pointer :: field5DRealInput,

    integer,                   pointer :: field0DIntInput, field0DIntOut
    integer, dimension(:),     pointer :: field1DIntInput, field1DIntOut
    integer, dimension(:,:),   pointer :: field2DIntInput, field2DIntOut
    integer, dimension(:,:,:), pointer :: field3DIntInput, field3DIntOut

    integer :: &
         iTime ! index of forcing times

    character(len=strKIND) :: &
         poolnameInput, & ! input pool name
         fieldnameInput   ! input pool name

    type(block_type), pointer :: &
         block ! block type

    type(mpas_forcing_field_type), pointer :: &
         forcingField

    ! get the interpolant weights
    allocate(interpolants(forcingStream % nTimeStencil))
    call get_interpolants(interpolants, forcingStream, currentTime)

    ! loop over forcing fields in stream
    forcingField => forcingStream % field
    do while (associated(forcingField))

       ! get input names
       poolnameInput  = trim(forcingField % poolname)//"_forcing_input"
       fieldnameInput = trim(forcingField % fieldname)//"_forcing_input"

       FORCING_DEBUG_WRITE('-- Forcing: forcing_data_interpolation pool:

       ! loop over blocks
       block => domain % blocklist
       do while (associated(block))

          call MPAS_pool_get_subpool(block % structs, trim(forcingField 
          call MPAS_pool_get_field_info(forcingPoolOutput, trim(forcingF

          call MPAS_pool_get_subpool(block % structs, trim(poolnameInput

          if (forcingPoolInfo % fieldType == MPAS_POOL_REAL) then

             select case (forcingPoolInfo % nDims)
             case (0)

                call MPAS_pool_get_array(forcingPoolOutput, trim(forcing
                call MPAS_pool_get_array(forcingPoolInput,  trim(fieldna
                field0DRealOutput = field0DRealInput * interpolants(1)
                do iTime = 2, forcingStream % nTimeStencil
                   call MPAS_pool_get_array(forcingPoolInput,  trim(fiel
                   field0DRealOutput = field0DRealOutput + field0DRealIn
                enddo ! iTime

             case (1)

                call MPAS_pool_get_array(forcingPoolOutput, trim(forcing
                call MPAS_pool_get_array(forcingPoolInput,  trim(fieldna
                field1DRealOutput = field1DRealInput * interpolants(1)
                do iTime = 2, forcingStream % nTimeStencil
                   call MPAS_pool_get_array(forcingPoolInput,  trim(fiel
                   field1DRealOutput = field1DRealOutput + field1DRealIn
                enddo ! iTime

             case (2)

                call MPAS_pool_get_array(forcingPoolOutput, trim(forcing
                call MPAS_pool_get_array(forcingPoolInput,  trim(fieldna
                field2DRealOutput = field2DRealInput * interpolants(1)
                do iTime = 2, forcingStream % nTimeStencil
                   call MPAS_pool_get_array(forcingPoolInput,  trim(fiel
                   field2DRealOutput = field2DRealOutput + field2DRealIn
                enddo ! iTime

             case (3)

                call MPAS_pool_get_array(forcingPoolOutput, trim(forcing
                call MPAS_pool_get_array(forcingPoolInput,  trim(fieldna
                field3DRealOutput = field3DRealInput * interpolants(1)
                do iTime = 2, forcingStream % nTimeStencil
                   call MPAS_pool_get_array(forcingPoolInput,  trim(fiel
                   field3DRealOutput = field3DRealOutput + field3DRealIn
                enddo ! iTime

             case (4)

                call MPAS_pool_get_array(forcingPoolOutput, trim(forcing
                call MPAS_pool_get_array(forcingPoolInput,  trim(fieldna
                field4DRealOutput = field4DRealInput * interpolants(1)
                do iTime = 2, forcingStream % nTimeStencil
                   call MPAS_pool_get_array(forcingPoolInput,  trim(fiel
                   field4DRealOutput = field4DRealOutput + field4DRealIn
                enddo ! iTime

             case (5)

                call MPAS_pool_get_array(forcingPoolOutput, trim(forcing
                call MPAS_pool_get_array(forcingPoolInput,  trim(fieldna
                field5DRealOutput = field5DRealInput * interpolants(1)
                do iTime = 2, forcingStream % nTimeStencil
                   call MPAS_pool_get_array(forcingPoolInput,  trim(fiel
                   field5DRealOutput = field5DRealOutput + field5DRealIn
                enddo ! iTime

             end select

          else if (forcingPoolInfo % fieldType == MPAS_POOL_INTEGER) the

             select case (forcingPoolInfo % nDims)
             case (0)

                call MPAS_pool_get_array(forcingPoolOutput, trim(forcing
                call MPAS_pool_get_array(forcingPoolInput,  trim(fieldna
                field0DIntOutput = field0DIntInput * interpolants(1)
                do iTime = 2, forcingStream % nTimeStencil
                   call MPAS_pool_get_array(forcingPoolInput,  trim(fiel
                   field0DIntOutput = field0DIntOutput + field0DIntInput
                enddo ! iTime

             case (1)

                call MPAS_pool_get_array(forcingPoolOutput, trim(forcing
                call MPAS_pool_get_array(forcingPoolInput,  trim(fieldna
                field1DIntOutput = field1DIntInput * interpolants(1)
                do iTime = 2, forcingStream % nTimeStencil
                   call MPAS_pool_get_array(forcingPoolInput,  trim(fiel
                   field1DIntOutput = field1DIntOutput + field1DIntInput
                enddo ! iTime

             case (2)

                call MPAS_pool_get_array(forcingPoolOutput, trim(forcing
                call MPAS_pool_get_array(forcingPoolInput,  trim(fieldna
                field2DIntOutput = field2DIntInput * interpolants(1)
                do iTime = 2, forcingStream % nTimeStencil
                   call MPAS_pool_get_array(forcingPoolInput,  trim(fiel
                   field2DIntOutput = field2DIntOutput + field2DIntInput
                enddo ! iTime

             case (3)

                call MPAS_pool_get_array(forcingPoolOutput, trim(forcing
                call MPAS_pool_get_array(forcingPoolInput,  trim(fieldna
                field3DIntOutput = field3DIntInput * interpolants(1)
                do iTime = 2, forcingStream % nTimeStencil
                   call MPAS_pool_get_array(forcingPoolInput,  trim(fiel
                   field3DIntOutput = field3DIntOutput + field3DIntInput
                enddo ! iTime

             end select

          endif

          block => block % next
       end do

       forcingField => forcingField % next
    end do

    deallocate(interpolants)

  end subroutine forcing_data_interpolation!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  forcing_shift_data
!
!> \brief shift the data in the fields down one time level
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>  the input field pointers are shifted so there is room in the last
!>  time level for new data
!
!-----------------------------------------------------------------------

  subroutine forcing_shift_data(&!{{{
       domain, &
       forcingStream)

    type(domain_type), pointer :: &
         domain ! domain type

    type(mpas_forcing_stream_type) :: &
         forcingStream ! forcing object

    type(block_type), pointer :: &
         block ! block type

    type(MPAS_pool_field_info_type) :: &
         forcingPoolInfo ! pool info type

    type(MPAS_pool_type), pointer :: &
         forcingPoolInput ! input pool

    ! input field pointers
    type(field0DReal), pointer :: field0DRealInput1, field0DRealInput2
    type(field1DReal), pointer :: field1DRealInput1, field1DRealInput2
    type(field2DReal), pointer :: field2DRealInput1, field2DRealInput2
    type(field3DReal), pointer :: field3DRealInput1, field3DRealInput2
    type(field4DReal), pointer :: field4DRealInput1, field4DRealInput2
    type(field5DReal), pointer :: field5DRealInput1, field5DRealInput2

    type(field0DInteger), pointer :: field0DIntInput1, field0DIntInput2
    type(field1DInteger), pointer :: field1DIntInput1, field1DIntInput2
    type(field2DInteger), pointer :: field2DIntInput1, field2DIntInput2
    type(field3DInteger), pointer :: field3DIntInput1, field3DIntInput2

    integer :: &
         iTime ! index of forcing times

    character(len=strKIND) :: &
         poolnameInput, & ! input pool name
         fieldnameInput   ! input pool name

    type(MPAS_pool_data_type), pointer :: &
         forcingFieldInput

    type(mpas_forcing_field_type), pointer :: &
         forcingField

    ! loop over forcing fields in stream
    forcingField => forcingStream % field
    do while (associated(forcingField))

       ! get input names
       poolnameInput  = trim(forcingField % poolname)//"_forcing_input"
       fieldnameInput = trim(forcingField % fieldname)//"_forcing_input"

       FORCING_DEBUG_WRITE('-- Forcing: forcing_shift_data pool: '//trim
       
       ! No need to loop over blocks since mpas_shift_time_levs does thi

       block => domain % blocklist

       call MPAS_pool_get_subpool(block % structs, trim(poolnameInput), 

       forcingFieldInput => pool_get_member(forcingPoolInput, trim(field

       if (forcingFieldInput % contentsTimeLevs < 2) then
          FORCING_ERROR_WRITE('-- Forcing: forcing_shift_data: too few t
          call mpas_log_write('Forcing: forcing_shift_data: too few time
               ' Field: '//trim(fieldnameInput), MPAS_LOG_CRIT)
       endif

       if (forcingFieldInput % contentsType == MPAS_POOL_REAL) then

          select case (forcingFieldInput % contentsDims)
          case (0)
             call mpas_shift_time_levs(forcingFieldInput % r0a)
          case (1)
             call mpas_shift_time_levs(forcingFieldInput % r1a)
          case (2)
             call mpas_shift_time_levs(forcingFieldInput % r2a)
          case (3)
             call mpas_shift_time_levs(forcingFieldInput % r3a)
          case (4)
             call mpas_shift_time_levs(forcingFieldInput % r4a)
          case (5)
             call mpas_shift_time_levs(forcingFieldInput % r5a)
          end select

       else if (forcingFieldInput % contentsType == MPAS_POOL_INTEGER) t

          select case (forcingFieldInput % contentsDims)
          case (0)
             call mpas_shift_time_levs(forcingFieldInput % i0a)
          case (1)
             call mpas_shift_time_levs(forcingFieldInput % i1a)
          case (2)
             call mpas_shift_time_levs(forcingFieldInput % i2a)
          case (3)
             call mpas_shift_time_levs(forcingFieldInput % i3a)
          end select

          endif

       forcingField => forcingField % next
    end do

  end subroutine forcing_shift_data!}}}

!-----------------------------------------------------------------------
! restarts
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  mpas_forcing_write_restart_times
!
!> \brief set forcing restart times registry variables
!> \author Adrian K. Turner, LANL
!> \date 9th December 2014
!> \details
!>  loop over the forcing groups in the forcing group object and write
!>  out the forcing clock times to registry variables that are included
!>  in the restart stream. 'forcingGroupHead' is the forcing group
!>  object
!
!-----------------------------------------------------------------------

  subroutine mpas_forcing_write_restart_times(forcingGroupHead)!{{{

    type(mpas_forcing_group_type), pointer :: &
         forcingGroupHead ! forcing group linked list head pointer

    type(mpas_forcing_group_type), pointer :: &
         forcingGroup ! forcing group iterator

    type(MPAS_time_type) :: &
         forcingClockTime

    character(len=strKIND) :: &
         forcingClockTimeStr

    type(block_type), pointer :: &
         block

    type(mpas_pool_type), pointer :: &
         forcingPool

    integer, pointer :: &
         nForcingGroupCounter

    character(len=strKIND), dimension(:), pointer :: &
         forcingGroupNames, &
         forcingGroupRestartTimes

    ! loop over forcing groups
    forcingGroup => forcingGroupHead
    do while (associated(forcingGroup))

       block => forcingGroup % domain_ptr % blocklist
       do while (associated(block))

          call MPAS_pool_get_subpool(block % structs, "forcing", forcing

          call MPAS_pool_get_array(forcingPool, "nForcingGroupCounter", 

          nforcingGroupCounter = 0

          block => block % next
       end do

       forcingGroup => forcingGroup % next
    end do

    ! loop over forcing groups
    forcingGroup => forcingGroupHead
    do while (associated(forcingGroup))

       ! get the forcing clock time
       forcingClockTime = MPAS_get_clock_time(forcingGroup % forcingCloc

       call MPAS_get_time(forcingClockTime, dateTimeString=forcingClockT

       block => forcingGroup % domain_ptr % blocklist
       do while (associated(block))

          call MPAS_pool_get_subpool(block % structs, "forcing", forcing

          call MPAS_pool_get_array(forcingPool, "nForcingGroupCounter", 
          call MPAS_pool_get_array(forcingPool, "forcingGroupNames",    
          call MPAS_pool_get_array(forcingPool, "forcingGroupRestartTime

          nForcingGroupCounter = nForcingGroupCounter + 1
          forcingGroupNames       (nforcingGroupCounter) = trim(forcingG
          forcingGroupRestartTimes(nforcingGroupCounter) = trim(forcingC

          block => block % next
       end do

       forcingGroup => forcingGroup % next
    end do

  end subroutine mpas_forcing_write_restart_times!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  add_forcing_group_to_restart_counter
!
!> \brief checks number of forcing groups
!> \author Adrian K. Turner, LANL
!> \date 16th May 2017
!> \details
!>  This routine checks that the number of forcing groups per domain
!>  does not exceed the maximum allowed.
!
!-----------------------------------------------------------------------

  subroutine add_forcing_group_to_restart_counter(forcingGroup)

    type(mpas_forcing_group_type), pointer :: &
         forcingGroup ! forcing group

    type(block_type), pointer :: &
         block

    integer, pointer :: &
         nForcingGroupsMax, &
         nforcingGroupCounter

    type(mpas_pool_type), pointer :: &
         forcingPool

    block => forcingGroup % domain_ptr % blocklist
    do while (associated(block))

       call MPAS_pool_get_dimension(block % dimensions, "nForcingGroupsM

       call MPAS_pool_get_subpool(block % structs, "forcing", forcingPoo

       call MPAS_pool_get_array(forcingPool, "nForcingGroupCounter", nfo

       nforcingGroupCounter = nforcingGroupCounter + 1

       if (nforcingGroupCounter > nForcingGroupsMax) then

          call mpas_log_write(&
               "Init forcing group: "//trim(forcingGroup % forcingGroupN
               ", nForcingGroupsMax too small, nForcingGroupsMax: $i, nf
               MPAS_LOG_CRIT, &
               intArgs=(/nForcingGroupsMax,nforcingGroupCounter/))

       endif

       block => block % next
    end do

  end subroutine add_forcing_group_to_restart_counter

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_restart_times
!
!> \brief get forcing restart times and create forcing clocks.
!> \author Adrian K. Turner, LANL
!> \date 9th December 2014
!> \details
!>  The forcing clock restart times have been read in from the restart
!>  file. This routine sets the forcing group clock from those times.
!
!-----------------------------------------------------------------------

  subroutine get_restart_times(&!{{{
       forcingGroup, &
       timeStep, &
       stopTime)

    type(mpas_forcing_group_type), pointer :: &
         forcingGroup ! forcing group to restart

    type(MPAS_TimeInterval_type), intent(in) :: &
         timeStep ! simulation time step

    type(MPAS_Time_type), intent(in) :: &
         stopTime     ! stop time of forcing clock - !!!! SHOULDNT BE NE

    type(MPAS_time_type) :: &
         forcingClockTime

    type(mpas_pool_type), pointer :: &
         forcingPool

    integer, pointer :: &
         nForcingGroupsMax

    integer :: &
         iForcingGroup

    character(len=strKIND), dimension(:), pointer :: &
         forcingGroupNames, &
         forcingGroupRestartTimes

    call mpas_pool_get_subpool(forcingGroup % domain_ptr % blocklist % s

    call MPAS_pool_get_array(forcingPool, "forcingGroupNames",        fo
    call MPAS_pool_get_array(forcingPool, "forcingGroupRestartTimes", fo

    call mpas_pool_get_dimension(forcingGroup % domain_ptr % blocklist %

    do iForcingGroup = 1, nForcingGroupsMax

       if (trim(forcingGroup % forcingGroupName) == trim(forcingGroupNam

          ! set the forcing group time
          call MPAS_set_time(forcingClockTime, dateTimeString=trim(forci
          call mpas_create_clock(forcingGroup % forcingClock, startTime=

       endif

    enddo ! iForcingGroup

  end subroutine get_restart_times!}}}

!-----------------------------------------------------------------------

end module mpas_forcing
