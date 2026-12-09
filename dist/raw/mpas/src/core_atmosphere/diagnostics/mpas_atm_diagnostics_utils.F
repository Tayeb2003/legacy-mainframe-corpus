! Copyright (c) 2016,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
module mpas_atm_diagnostics_utils

    use mpas_derived_types, only : MPAS_streamManager_type 

    private

    public :: mpas_atm_diag_utils_init, &
              mpas_atm_diag_utils_finalize, &
              mpas_field_will_be_written, &
              mpas_stream_inclusion_count


    type (MPAS_streamManager_type), pointer :: streamManager

    contains


    !-------------------------------------------------------------------
    !  routine MPAS_atm_diag_utils_init
    !
    !> \brief Prepares diagnostics utilities for use by diagnostics modu
    !> \author Michael Duda
    !> \date   12 October 2016
    !> \details
    !>  This routine prepares the diagnostics utilities for use by diagn
    !>  modules.
    !
    !-------------------------------------------------------------------
    subroutine mpas_atm_diag_utils_init(stream_mgr)

        use mpas_derived_types, only : MPAS_streamManager_type

        implicit none

        type (MPAS_streamManager_type), target, intent(inout) :: stream_

        streamManager => stream_mgr

    end subroutine mpas_atm_diag_utils_init


    !-------------------------------------------------------------------
    !  routine MPAS_atm_diag_utils_finalize
    !
    !> \brief Performs cleanup after diagnostics utilities will no longe
    !> \author Michael Duda
    !> \date   12 October 2016
    !> \details
    !>  This routine performs cleanup after diagnostics utilities will n
    !>  longer be used
    !
    !-------------------------------------------------------------------
    subroutine mpas_atm_diag_utils_finalize()

        implicit none

        ! Nothing to do here at present...

    end subroutine mpas_atm_diag_utils_finalize


    !-------------------------------------------------------------------
    !  routine MPAS_field_will_be_written
    !
    !> \brief Decide if a field will be written in next call to mpas_str
    !> \author Michael Duda
    !> \date   12 October 2016
    !> \details
    !>  This function queries the stream manager to see whether there ar
    !>  streams that contain the field 'fieldName' and whose output alar
    !>  are also ringing. If so, the function returns .true..
    !>  The assumption is that, between the call to this function and th
    !>  call to write all streams with mpas_stream_mgr_write(), the stre
    !>  (or streams) containing the named field will not have their alar
    !>  externally reset.
    !
    !-------------------------------------------------------------------
    logical function mpas_field_will_be_written(fieldName)

        use mpas_kind_types, only : StrKIND
        use mpas_derived_types, only : MPAS_STREAM_OUTPUT, MPAS_STREAM_I
        use mpas_stream_manager, only : mpas_stream_mgr_begin_iteration,
                                        MPAS_stream_mgr_ringing_alarms, 

        implicit none

        character(len=*), intent(in) :: fieldName

        character (len=StrKIND) :: streamNameItr
        character (len=StrKIND) :: fieldNameItr
        integer :: streamDirection
        logical :: streamActive
        logical :: fieldActive
        integer :: ierr

        mpas_field_will_be_written = .false.

        call mpas_stream_mgr_begin_iteration(streamManager)
        do while (mpas_stream_mgr_get_next_stream(streamManager, streamI
                                                  directionProperty = st

            if (streamActive .and. ( streamDirection == MPAS_STREAM_OUTP

                if (MPAS_stream_mgr_ringing_alarms(streamManager, stream
                                                   direction=MPAS_STREAM

                    call mpas_stream_mgr_begin_iteration(streamManager, 
                    do while (mpas_stream_mgr_get_next_field(streamManag

                        if (fieldActive .and. (fieldNameItr == fieldName
                            mpas_field_will_be_written = .true.
                            return
                        end if

                    end do
                end if

            end if

        end do

    end function mpas_field_will_be_written


    !-------------------------------------------------------------------
    !  routine MPAS_stream_inclusion_count
    !
    !> \brief Returns the number of streams containing the specified fie
    !> \author Michael Duda
    !> \date   18 October 2016
    !> \details
    !>  This function queries the stream manager to determine how many s
    !>  contain the specified field. The optional argument 'direction' c
    !>  used to limit the count to only input streams, only output strea
    !>  both input and output streams. By default, the function only cou
    !>  streams that have a non-'none' input/output interval, but even s
    !>  with input_interval or output_interval equal to 'none' can be co
    !>  by setting the optional argument 'includeInactive' to .true..
    !
    !-------------------------------------------------------------------
    integer function mpas_stream_inclusion_count(fieldName, direction, i

        use mpas_kind_types, only : StrKIND
        use mpas_derived_types, only : MPAS_STREAM_INPUT, MPAS_STREAM_OU
                                       MPAS_STREAM_PROPERTY_RECORD_INTV
        use mpas_stream_manager, only : mpas_stream_mgr_begin_iteration,
                                        MPAS_stream_mgr_ringing_alarms, 
                                        mpas_stream_mgr_get_property

        implicit none

        character(len=*), intent(in) :: fieldName
        integer, intent(in), optional :: direction
        logical, intent(in), optional :: includeInactive

        character (len=StrKIND) :: streamNameItr
        character (len=StrKIND) :: fieldNameItr
        character (len=StrKIND) :: recordIntervalIn
        character (len=StrKIND) :: recordIntervalOut
        integer :: streamDirection
        logical :: streamActive
        logical :: fieldActive
        integer :: ierr

        integer :: local_direction
        logical :: local_includeInactive


        if (present(direction)) then
            local_direction = direction
        else
            local_direction = MPAS_STREAM_INPUT_OUTPUT
        end if

        if (present(includeInactive)) then
            local_includeInactive = includeInactive
        else
            local_includeInactive = .false.
        end if


        mpas_stream_inclusion_count = 0

        call mpas_stream_mgr_begin_iteration(streamManager)
        STREAM_LOOP: do while (mpas_stream_mgr_get_next_stream(streamMan
                                                               direction

            call MPAS_stream_mgr_get_property(streamManager, trim(stream
                                              recordIntervalIn, directio

            call MPAS_stream_mgr_get_property(streamManager, trim(stream
                                              recordIntervalOut, directi

            ! Determine whether this stream is "active" for the purposes
            if (.not. local_includeInactive) then 
                if (streamActive) then
                    streamActive = ((local_direction == MPAS_STREAM_INPU
                                    .or. (local_direction == MPAS_STREAM
                                    .or. (local_direction == MPAS_STREAM
                                                                        
                end if
            else
                streamActive = .true.
            end if

            if (streamActive .and. ((local_direction == MPAS_STREAM_INPU
                                    .or. (local_direction == MPAS_STREAM
                                    .or. (local_direction == MPAS_STREAM
                                    .or. (streamDirection == MPAS_STREAM

                call mpas_stream_mgr_begin_iteration(streamManager, stre
                do while (mpas_stream_mgr_get_next_field(streamManager, 

                    if (fieldActive .and. (fieldNameItr == fieldName)) t
                        mpas_stream_inclusion_count = mpas_stream_inclus
                        cycle STREAM_LOOP
                    end if

                end do

            end if

        end do STREAM_LOOP

    end function mpas_stream_inclusion_count


end module mpas_atm_diagnostics_utils
