! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!
! Control routines for dynamics substeps adaption
!
MODULE mo_cfl_monitoring

  USE mo_kind,                    ONLY: wp, vp
  USE mo_impl_constants,          ONLY: SUCCESS
  USE mo_exception,               ONLY: message, message_text, finish
  USE mo_model_domain,            ONLY: t_patch
  USE mo_time_config,             ONLY: t_time_config
  USE mtime,                      ONLY: datetime, timedelta, OPERATOR(*), OPERATOR(+),  &
    &                                   no_Error, event, eventGroup,       &
    &                                   newEvent, addEventToEventGroup, MAX_EVENTNAME_STR_LEN, &
    &                                   deallocateEventGroup
  USE mo_util_mtime,              ONLY: event_write_dbg_info
  USE mo_event_manager,           ONLY: addEventGroup, getEventGroup, printEventGroup
  USE mo_nonhydrostatic_config,   ONLY: ndyn_substeps, ndyn_substeps_max, vcfl_threshold
  USE mo_sync,                    ONLY: global_max

  IMPLICIT NONE

  PRIVATE

  CHARACTER(LEN=*), PARAMETER :: modname   = 'mo_cfl_monitoring'

  TYPE t_CFLcheckEvent_wrapper
    TYPE(event), POINTER :: ev => NULL()
  END TYPE t_CFLcheckEvent_wrapper

  TYPE(t_CFLcheckEvent_wrapper), ALLOCATABLE:: CFLcheckEvent(:)
  TYPE(eventGroup), POINTER :: CFLcheckEventGroup      => NULL()

  ! routines
  PUBLIC :: set_ndyn_substeps
  PUBLIC :: create_CFLcheck_events
  PUBLIC :: delete_CFLcheck_events

  ! variables
  PUBLIC :: CFLcheckEvent

CONTAINS

  !-------------------------------------------------------------------------
  !> Control routine for adaptive number of dynamic substeps
  !!
  SUBROUTINE set_ndyn_substeps(jg, max_hcfl_dyn, max_vcfl_dyn, lspinup, lcfl_watch_mode, &
    &                          ndyn_substeps_var, advconf_ivcfl_max, opt_lverbose)

    CHARACTER(len=*), PARAMETER :: routine = modname//':set_ndyn_substeps'

    INTEGER,  INTENT(IN)   :: jg                 !< patch ID
    REAL(wp), INTENT(IN)   :: max_hcfl_dyn       !< maximum horizontal CFL number of the previous dynamics step
    REAL(vp), INTENT(INOUT):: max_vcfl_dyn       !< maximum vertcial CFL number of the previous dynamics step
    LOGICAL,  INTENT(IN)   :: lspinup            !< applies more restrictive CFL number thresholds, if TRUE
                                                 !  currently activated during model spinup phase
    LOGICAL, INTENT(INOUT) :: lcfl_watch_mode    !< activates CFL surveillance mode, if TRUE
    INTEGER, INTENT(INOUT) :: ndyn_substeps_var  !< actual number of dynamics substeps
    INTEGER, INTENT(INOUT) :: advconf_ivcfl_max  !< allowed maximum CFL number for scalar vertical transport
                                                 !  the buffer sizes of the transport scheme are proportional to this value
    LOGICAL, OPTIONAL, INTENT(IN):: opt_lverbose !< print additional log  messages, if TRUE

    ! local
    REAL(wp):: mhcfl, mvcfl                      !< global maxima of max_hcfl_dyn and max_vcfl_dyn
    REAL(wp):: thresh1_hcfl, thresh2_hcfl        !< actually applied horizontal CFL number thresholds
    REAL(wp):: thresh1_vcfl, thresh2_vcfl        !< actually applied vertical CFL number thresholds
    INTEGER :: ndyn_substeps_enh, nsubs_add
    REAL(wp):: subsfac
    LOGICAL :: lskip
    LOGICAL :: lverbose                          !< print additional log messages, if TRUE

    REAL(wp), PARAMETER :: hcfl_threshold=0.7_wp ! empirical value

    lverbose = .FALSE.
    IF (PRESENT(opt_lverbose)) THEN
      lverbose = opt_lverbose
    ENDIF

    IF (lverbose) THEN
      WRITE(message_text,'(a,i2)') "Monitor dynamics substeps for domain: ", jg
      CALL message(routine, message_text)
    ENDIF

    lskip = .FALSE.

    thresh1_vcfl = MERGE(0.9_wp*vcfl_threshold,vcfl_threshold,lspinup)
    thresh2_vcfl = MERGE(0.85_wp*vcfl_threshold,0.9_wp*vcfl_threshold,lspinup)
    thresh1_hcfl = hcfl_threshold
    thresh2_hcfl = 0.9_wp*hcfl_threshold

    ndyn_substeps_enh = MERGE(1,0,lspinup)

    mvcfl = global_max(REAL(max_vcfl_dyn,wp))
    mhcfl = global_max(REAL(max_hcfl_dyn,wp))

    ! ATTENTION: Reinitialization of the vertical maximum CFL number.
    !            The actual computation happens in mo_velocity_advection:velocity_tendencies
    max_vcfl_dyn = 0._vp

    IF (((mvcfl > 0.81_wp*vcfl_threshold) .OR. (mhcfl > 0.9_wp*hcfl_threshold)) .AND. .NOT. lcfl_watch_mode) THEN
      WRITE(message_text,'(a,i2)') 'High CFL number for horizontal or vertical advection in dynamical core on domain ', jg
      CALL message('',message_text)
      WRITE(message_text,'(a,i2)') 'Entering watch mode for domain ', jg
      CALL message('',message_text)
      lcfl_watch_mode = .TRUE.
    ENDIF

    IF (lcfl_watch_mode) THEN
      ! Write monitoring output for the CFL number that is close to or above the critical value for increasing the substep ratio;
      ! to check this, we convert the CFL numbers to what they would be with the default timestep
      subsfac = REAL(ndyn_substeps_var,wp)/REAL(ndyn_substeps,wp)
      IF (mvcfl*subsfac > 0.9_wp*vcfl_threshold) THEN
        WRITE(message_text,'(a,i3,a,f7.4)') 'Maximum vertical CFL number in domain ', jg,':', mvcfl
        CALL message('',message_text)
      ENDIF
      IF (mhcfl*subsfac > 0.9_wp*hcfl_threshold) THEN
        WRITE(message_text,'(a,i3,a,f7.4)') 'Maximum horizontal CFL number in domain ', jg,':', mhcfl
        CALL message('',message_text)
      ENDIF

      IF (mvcfl > thresh1_vcfl .OR. mhcfl > thresh1_hcfl) THEN
        nsubs_add         = MAX(1,NINT(REAL(ndyn_substeps_var,wp)*(mvcfl-thresh1_vcfl)/thresh1_vcfl))
        ndyn_substeps_var = MIN(ndyn_substeps_var+nsubs_add,ndyn_substeps_max+ndyn_substeps_enh)
        advconf_ivcfl_max = MIN(ndyn_substeps_var,ndyn_substeps_max)
        IF (ndyn_substeps_var > 999 .OR. ndyn_substeps_var < 1) THEN
          WRITE(message_text,'(a,i3,a,i0)') 'Number of dynamics substeps in domain ', &
          jg,' went out of bounds: ', ndyn_substeps_var
          CALL finish(routine, message_text)
        ENDIF
        WRITE(message_text,'(a,i3,a,i3)') 'Number of dynamics substeps in domain ', &
          jg,' increased to ', ndyn_substeps_var
        CALL message('',message_text)
      ENDIF
      IF (ndyn_substeps_var > ndyn_substeps .AND.                                            &
          mhcfl*REAL(ndyn_substeps_var,wp)/REAL(ndyn_substeps_var-1,wp) < thresh2_hcfl .AND. &
          mvcfl*REAL(ndyn_substeps_var,wp)/REAL(ndyn_substeps_var-1,wp) < thresh2_vcfl) THEN
        ndyn_substeps_var = ndyn_substeps_var-1
        advconf_ivcfl_max = ndyn_substeps_var
        WRITE(message_text,'(a,i3,a,i3)') 'Number of dynamics substeps in domain ', &
          jg,' decreased to ', ndyn_substeps_var
        CALL message('',message_text)
        lskip = .TRUE.
      ENDIF
    ENDIF

    IF ((ndyn_substeps_var == ndyn_substeps) .AND. (mvcfl < 0.76_wp*vcfl_threshold) .AND. &
        (mhcfl < 0.85_wp*hcfl_threshold) .AND. lcfl_watch_mode .AND. .NOT. lskip) THEN
      WRITE(message_text,'(a,i2)') 'CFL number for vertical advection has decreased, leaving watch mode for domain ', jg
      CALL message('',message_text)
      lcfl_watch_mode = .FALSE.
    ENDIF

  END SUBROUTINE set_ndyn_substeps


  !>
  !! Create mtime events for CFL number monitoring
  !!
  !! This routine creates mtime events for CFL number monitoring and
  !! puts them into a suitable event group.
  !!
  SUBROUTINE create_CFLcheck_events (p_patch, time_config, cfl_monitoring_freq, n_dom, opt_lverbose)

    CHARACTER(len=*), PARAMETER :: routine = modname//':create_CFLcheck_events'

    TYPE(t_patch),       INTENT(IN) :: p_patch(:)
    TYPE(t_time_config), INTENT(IN) :: time_config         !< information for time control
    INTEGER,             INTENT(IN) :: cfl_monitoring_freq !< monitoring frequency in units of
                                                           !  domain-specific fast-physics time steps
    INTEGER,             INTENT(IN) :: n_dom               !< total number of domains
    LOGICAL, OPTIONAL,   INTENT(IN) :: opt_lverbose        !< write additional log messages, if TRUE

    ! local
    TYPE(datetime), TARGET          :: eventStartDate, &
      &                                eventRefDate
    TYPE(datetime), POINTER         :: ptr_eventStartDate    => NULL(), &
      &                                ptr_eventRefDate      => NULL(), &
      &                                ptr_eventEndDate      => NULL()

    TYPE(timedelta), TARGET         :: eventInterval
    TYPE(timedelta), POINTER        :: ptr_eventInterval     => NULL()
    INTEGER                         :: CFLcheckEventsGroupID

    INTEGER                             :: ierr
    LOGICAL                             :: lret
    LOGICAL                             :: lverbose        !< write additional log messages, if TRUE
    CHARACTER(len=MAX_EVENTNAME_STR_LEN):: eventName
    INTEGER                             :: jg

    lverbose = .FALSE.
    IF (PRESENT(opt_lverbose)) THEN
      lverbose = opt_lverbose
    ENDIF

    ALLOCATE(CFLcheckEvent(n_dom), STAT=ierr)
    IF (ierr/=SUCCESS) CALL finish(routine, 'ALLOCATION of CFLcheckEvent failed.')

    ! create an event group for CFL number monitoring
    CFLcheckEventsGroupID = addEventGroup('CFLcheckEventGroup')
    CFLcheckEventGroup    => getEventGroup(CFLcheckEventsGroupID)

    ! take into account potential time shift when specifying the event reference date and start date
    !
    eventRefDate   = time_config%tc_exp_startdate + time_config%timeshift%mtime_shift
    eventStartDate = time_config%tc_exp_startdate + time_config%timeshift%mtime_shift

    ptr_eventRefDate   => eventRefDate
    ptr_eventStartDate => eventStartDate
    ptr_eventEndDate   => time_config%tc_exp_stopdate

    !
    ! create events
    !
    DO jg = 1,n_dom
      ! define the event interval as an integer multiple of the domain specific fast physics time step
      eventInterval     = time_config%get_model_timestep_td(p_patch(jg)%nest_level) * cfl_monitoring_freq
      ptr_eventInterval => eventInterval
      WRITE(eventName,'(a,i2)') "CFLcheckEvent_", jg

      CFLcheckEvent(jg)%ev => newEvent(TRIM(eventName), ptr_eventRefDate, ptr_eventStartDate, &
        &                       ptr_eventEndDate, ptr_eventInterval, errno=ierr)
      IF (ierr /= no_Error) THEN
        CALL event_write_dbg_info(eventName, ptr_eventRefDate, ptr_eventStartDate, ptr_eventEndDate, ptr_eventInterval, ierr)
      ENDIF
      !
      lret = addEventToEventGroup(CFLcheckEvent(jg)%ev, CFLcheckEventGroup)
    ENDDO

    NULLIFY(ptr_eventRefDate,ptr_eventStartDate,ptr_eventEndDate,ptr_eventInterval)

    IF (lverbose) CALL printEventGroup(CFLcheckEventsGroupID)

  END SUBROUTINE create_CFLcheck_events


  !>
  !! Delete mtime events for CFL number monitoring
  !!
  SUBROUTINE delete_CFLcheck_events ()
    CHARACTER(len=*), PARAMETER :: routine = modname//':delete_CFLcheck_events'
    INTEGER :: ierr

    IF (.NOT. ALLOCATED(CFLcheckEvent)) RETURN

    CALL deallocateEventGroup(CFLcheckEventGroup)

    DEALLOCATE(CFLcheckEvent, STAT=ierr)
    IF (ierr/=SUCCESS) CALL finish(routine, 'DEALLOCATION of CFLcheckEvent failed.')
  END SUBROUTINE delete_CFLcheck_events

END MODULE mo_cfl_monitoring
