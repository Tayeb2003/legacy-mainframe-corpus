module mpas_stream_manager

#define COMMA ,
#define STREAM_DEBUG_WRITE(M) ! call mpas_log_write(M)
#define STREAM_WARNING_WRITE(M) call mpas_log_write( M , messageType=MPA
#define STREAM_ERROR_WRITE(M) call mpas_log_write( M , messageType=MPAS_

    use mpas_kind_types
    use mpas_derived_types
    use mpas_field_routines
    use mpas_pool_routines
    use mpas_timekeeping
    use mpas_log
    use mpas_io_streams
    use mpas_stream_list
    use mpas_sort
    use mpas_threading


    public :: MPAS_stream_mgr_init, &
              MPAS_stream_mgr_finalize, &
              MPAS_stream_mgr_create_stream, &
              MPAS_stream_mgr_validate_streams, &
              MPAS_stream_mgr_destroy_stream, &
              MPAS_stream_mgr_get_clock, &
              MPAS_stream_mgr_set_property, &
              MPAS_stream_mgr_get_property, &
              MPAS_stream_mgr_add_pkg, &
              MPAS_stream_mgr_remove_pkg, &
              MPAS_stream_mgr_add_pool, &
              MPAS_stream_mgr_add_field, &
              MPAS_stream_mgr_add_stream_fields, &
              MPAS_stream_mgr_remove_field, &
              MPAS_stream_mgr_add_alarm, &
              MPAS_stream_mgr_remove_alarm, &
              MPAS_stream_mgr_reset_alarms, &
              MPAS_stream_mgr_ringing_alarms, &
              MPAS_stream_mgr_add_att, &
              MPAS_stream_mgr_get_att, &
              MPAS_stream_mgr_write, &
              MPAS_stream_mgr_block_write, &
              MPAS_stream_mgr_read, &
              MPAS_stream_mgr_begin_iteration, &
              MPAS_stream_mgr_get_next_stream, &
              MPAS_stream_mgr_get_next_field, &
              MPAS_stream_mgr_stream_exists, &
              MPAS_stream_mgr_get_stream_interval, &
              MPAS_get_stream_filename, &
              MPAS_build_stream_filename

    private

    interface MPAS_stream_mgr_set_property
        module procedure MPAS_stream_mgr_set_property_int
        module procedure MPAS_stream_mgr_set_property_char
        module procedure MPAS_stream_mgr_set_property_logical
    end interface


    interface MPAS_stream_mgr_get_property
        module procedure MPAS_stream_mgr_get_property_int
        module procedure MPAS_stream_mgr_get_property_char
        module procedure MPAS_stream_mgr_get_property_logical
    end interface


    interface MPAS_stream_mgr_add_att
        module procedure MPAS_stream_mgr_add_att_int
        module procedure MPAS_stream_mgr_add_att_real
        module procedure MPAS_stream_mgr_add_att_char
        module procedure MPAS_stream_mgr_add_att_logical
    end interface

    interface MPAS_stream_mgr_get_att
        module procedure MPAS_stream_mgr_get_att_int
        module procedure MPAS_stream_mgr_get_att_int1d
        module procedure MPAS_stream_mgr_get_att_real
        module procedure MPAS_stream_mgr_get_att_real1d
        module procedure MPAS_stream_mgr_get_att_char
    end interface


    !
    ! Used for reindexing connectivity arrays during stream writes by th
    ! Before a stream is written, we set the pointers here to be the hea
    ! After a stream is written, we reset the arrays for connectivity fi
    !
    type (field2DInteger), pointer :: cellsOnCell_save
    type (field2DInteger), pointer :: edgesOnCell_save
    type (field2DInteger), pointer :: verticesOnCell_save
    type (field2DInteger), pointer :: cellsOnEdge_save
    type (field2DInteger), pointer :: verticesOnEdge_save
    type (field2DInteger), pointer :: edgesOnEdge_save
    type (field2DInteger), pointer :: cellsOnVertex_save
    type (field2DInteger), pointer :: edgesOnVertex_save


    contains


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_init
    !
    !> \brief Initialize a new MPAS stream manager.
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Instantiates and initializes a streamManager type with a timekee
    !>  clock and a pool from which fields may be drawn and added to str
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_init(manager, ioContext, clock, allFields

        implicit none

        interface
          subroutine seed_random() bind(c)
          end subroutine seed_random
        end interface

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_init'

        type (MPAS_streamManager_type), pointer :: manager
        type (MPAS_IO_context_type), pointer :: ioContext
        type (MPAS_Clock_type), pointer :: clock
        type (MPAS_Pool_type), pointer :: allFields
        type (MPAS_Pool_type), pointer :: allPackages
        type (MPAS_Pool_type), pointer :: allStructs
        integer, intent(out), optional :: ierr

        integer :: err_local, threadNum

        threadNum = mpas_threading_get_thread_num()

        if ( threadNum == 0 ) then
           call seed_random()

           STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_init()')

           if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

           allocate(manager)
           manager % ioContext => ioContext
           manager % allFields => allFields
           manager % allPackages => allPackages
           manager % allStructs => allStructs
           manager % streamClock => clock
           manager % numStreams = 0
           manager % errorLevel = MPAS_STREAM_ERR_SILENT

           !
           ! Set up linked list of streams
           !
           call MPAS_stream_list_create(manager % streams, ierr=err_loca
           if (err_local /= MPAS_STREAM_LIST_NOERR) then
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               STREAM_ERROR_WRITE('Problems while creating stream list')
               return
           end if

           !
           ! Set up linked list of input alarms
           !
           call MPAS_stream_list_create(manager % alarms_in, ierr=err_lo
           if (err_local /= MPAS_STREAM_LIST_NOERR) then
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               STREAM_ERROR_WRITE('Problems while creating input alarm l
               return
           end if

           !
           ! Set up linked list of output alarms
           !
           call MPAS_stream_list_create(manager % alarms_out, ierr=err_l
           if (err_local /= MPAS_STREAM_LIST_NOERR) then
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               STREAM_ERROR_WRITE('Problems while creating output alarm 
               return
           end if

           !
           ! Create a pool to hold default global attributes that every 
           !
           call mpas_pool_create_pool(manager % defaultAtts)
        end if

    end subroutine MPAS_stream_mgr_init!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_finalize
    !
    !> \brief Free all memory associated with an MPAS stream manager.
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Destroys a streamManager type, freeing all memory that was creat
    !>  part of the manager; the external clock and field pool associate
    !>  the streamManager are unaffected.
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_finalize(manager, ierr)!{{{

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_finalize'

        type (MPAS_streamManager_type), pointer:: manager
        integer, intent(out), optional :: ierr

        integer :: err_local, threadNum
        type (MPAS_stream_list_type), pointer :: stream_cursor

        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_finalize()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        if ( threadNum == 0 ) then
           !
           ! Remove all streams
           !
           stream_cursor => manager % streams % head
           do while (associated(stream_cursor))
               STREAM_DEBUG_WRITE(' -- deleting stream '//trim(stream_cu
               call MPAS_stream_mgr_destroy_stream(manager, stream_curso
               stream_cursor => manager % streams % head
           end do

           !
           ! Free up list of streams
           !
           call MPAS_stream_list_destroy(manager % streams, ierr=err_loc
           if (err_local /= MPAS_STREAM_LIST_NOERR) then
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               STREAM_ERROR_WRITE('Problems while destroying stream list
           end if

           !
           ! Free up list of input alarms
           !
           call MPAS_stream_list_destroy(manager % alarms_in, ierr=err_l
           if (err_local /= MPAS_STREAM_LIST_NOERR) then
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               STREAM_ERROR_WRITE('Problems while destroying input alarm
           end if

           !
           ! Free up list of output alarms
           !
           call MPAS_stream_list_destroy(manager % alarms_out, ierr=err_
           if (err_local /= MPAS_STREAM_LIST_NOERR) then
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               STREAM_ERROR_WRITE('Problems while destroying output alar
           end if

           !
           ! Free up default attribute pool
           !
           call mpas_pool_destroy_pool(manager % defaultAtts)

           deallocate(manager)
        end if

    end subroutine MPAS_stream_mgr_finalize!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_create_stream
    !
    !> \brief Instantiate a new stream within an MPAS stream manager.
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Creates a new stream within the stream manager. The "direction"
    !>  argument may be either MPAS_STREAM_INPUT, MPAS_STREAM_OUTPUT,
    !>  MPAS_STREAM_INPUT_OUTPUT, or MPAS_STREAM_NONE. The "filename" ar
    !>  is the template of the filenames that are associated with the st
    !>  Knowing the interval between files, and
    !>  the filename template, a "referenceTime" argument must be provid
    !>  specify the first timestamp appearing in any of the files associ
    !>  the stream, thereby determining where the "file breaks" will occ
    !>  timestamps. If no "referenceTime" is specified, the start time o
    !>  clock associated with the stream handler will be used as the ref
    !>  time. Additionally, the interval between records in the file may
    !>  specified using the optional "recordInterval" argument; if this 
    !>  is not supplied, the stream manager will assume that this interv
    !>  equal to the shortest period of any periodic alarm attached to t
    !>  The optional argument 'realPrecision' specifies the precision of
    !>  real-valued fields in the files associated with the stream; this
    !>  argument may take on values MPAS_IO_SINGLE_PRECISION,
    !>  MPAS_IO_DOUBLE_PRECISION, or MPAS_IO_NATIVE_PRECISION; if this a
    !>  not supplied, native precision is assumed.
    !>  The optional argument clobberMode determines how the stream mana
    !>  deal with existing files; possible options include MPAS_STREAM_C
    !>  MPAS_STREAM_CLOBBER_APPEND, MPAS_STREAM_CLOBBER_TRUNCATE,
    !>  and MPAS_STREAM_CLOBBER_OVERWRITE. The default behavior is to ne
    !>  existing files (MPAS_STREAM_CLOBBER_NEVER).
    !>  The optional argument ioType specifies the I/O type to use for t
    !>  stream; possible values are defined by constants in the mpas_io 
    !>  include: MPAS_IO_NETCDF, MPAS_IO_NETCDF4, MPAS_IO_PNETCDF, MPAS_
    !>  MPAS_IO_ADIOSC, MPAS_IO_HDF5, MPAS_IO_HDF5C and MPAS_IO_PNETCDF5
    !>  specified, the io_type will default to MPAS_IO_PNETCDF.
    !>  NOTE: This routine does not support regular expressions for Stre
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_create_stream(manager, streamID, directio
                                             filenameInterval, reference
                                             realPrecision, clobberMode,
                                             ioType, ierr) !{{{

        use mpas_io, only : MPAS_IO_PNETCDF

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_create_st

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        integer, intent(in) :: direction
        character (len=*), intent(in) :: filename
        character (len=*), intent(in), optional :: filenameInterval
        type (MPAS_Time_type), intent(in), optional :: referenceTime
        type (MPAS_TimeInterval_type), intent(in), optional :: recordInt
        integer, intent(in), optional :: realPrecision
        integer, intent(in), optional :: clobberMode
        logical , intent(in), optional :: useMissingValMask
        integer, intent(in), optional :: ioType
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: new_stream
        type (MPAS_Time_type) :: mostRecentAccessTime
        integer :: err_local, threadNum


        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_create_stream() fo

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        if ( threadNum == 0 ) then
           !
           ! Check that the stream does not already exist
           !
           nullify(new_stream)
           if (MPAS_stream_list_query(manager % streams, streamID, new_s
               STREAM_DEBUG_WRITE('-- Stream '//trim(streamID)//' alread
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               return
           end if

           !
           ! Allocate a stream node to store the new stream
           !
           allocate(new_stream)
           new_stream % name = streamID
           new_stream % direction = direction
           new_stream % valid = .false.
!TODO: ensure that filename does not contain ':' characters, which PNETC
           new_stream % filename_template = filename

           ! Filename interval is 'none' by deault, but is set through t
           if (present(filenameInterval)) then
               new_stream % filename_interval = filenameInterval
           else
               new_stream % filename_interval = 'none'
           end if

           new_stream % nRecords = 0
           if (present(clobberMode)) then
               new_stream % clobber_mode = clobberMode
           else
               new_stream % clobber_mode = MPAS_STREAM_CLOBBER_NEVER
           end if
           if (present(useMissingValMask)) then
               new_stream % useMissingValMask = useMissingValMask
           else
               new_stream % useMissingValMask = .false.
           end if
           if (present(ioType)) then
               new_stream % io_type = ioType
           else
               new_stream % io_type = MPAS_IO_PNETCDF
           end if
           allocate(new_stream % referenceTime)
           if (present(referenceTime)) then
               new_stream % referenceTime = referenceTime
           else
               new_stream % referenceTime = mpas_get_clock_time(manager 
           end if
           if (present(recordInterval)) then
               allocate(new_stream % recordInterval)
               new_stream % recordInterval = recordInterval
           end if
           if (present(realPrecision)) then
               new_stream % precision = realPrecision
           end if
           allocate(new_stream % mostRecentAccessTime)
           call mpas_set_time(mostRecentAccessTime, dateTimeString = '99
           new_stream % mostRecentAccessTime = mostRecentAccessTime
           ! Not sure what the best value to init to is.  Need undefined

           call MPAS_stream_list_create(new_stream % alarmList_in, ierr=
           if (err_local /= MPAS_STREAM_LIST_NOERR) then
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               STREAM_ERROR_WRITE('Problems while creating input alarm l
               deallocate(new_stream)
               return
           end if
           call MPAS_stream_list_create(new_stream % alarmList_out, ierr
           if (err_local /= MPAS_STREAM_LIST_NOERR) then
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               STREAM_ERROR_WRITE('Problems while creating output alarm 
               deallocate(new_stream)
               return
           end if
           call mpas_pool_create_pool(new_stream % att_pool)
           call mpas_pool_clone_pool(manager % defaultAtts, new_stream %
           call mpas_pool_create_pool(new_stream % field_pool)
           call mpas_pool_create_pool(new_stream % field_pkg_pool)
           call mpas_pool_create_pool(new_stream % pkg_pool)
           nullify(new_stream % next)


           !
           ! Add stream to list
           !
           call MPAS_stream_list_insert(manager % streams, new_stream, i
           if (err_local /= MPAS_STREAM_LIST_NOERR) then
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               STREAM_ERROR_WRITE('Problems while adding stream to list'
               return
           end if

           manager % numStreams = manager % numStreams + 1
        end if

    end subroutine MPAS_stream_mgr_create_stream!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_validate_streams
    !
    !> \brief Validate all streams or one stream, if optional argument s
    !> \author Dom Heinzeller
    !> \date   12 September 2017
    !> \details
    !>  Validates all streams of a stream manager, or one stream if opti
    !>  streamID is specified. A low-level validation of streams happens
    !>  xml_stream_parser in xml_stream_parser.c (e.g. immutable streams
    !>  specified as mutable streams etc.). MPAS_stream_mgr_validate_str
    !>  higher-level checks that should stay separate from the low-level
    !>  that may require additional logic or settings not necessarily pr
    !>  calling xml_stream_parser.
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_validate_streams(manager, streamID, ierr)

        implicit none

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in), optional :: streamID
        integer, intent(out), optional :: ierr

        character(len=StrKIND) :: stream_name
        character(len=StrKIND) :: filename_interval
        integer :: direction, io_type
        character (len=StrKIND) :: message
        integer :: err_local

        ! For future validation of SIONlib data - need to check that the
        type (MPAS_TimeInterval_type) :: time_interval_zero, time_interv

        if (present(streamID)) then
           STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_validate_stream
        else
           STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_validate_stream
        end if

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR
        call mpas_set_timeInterval(time_interval_zero, dt = 0.0_RKIND)

        if (present(streamID)) then
           call MPAS_stream_mgr_begin_iteration(manager, streamID, ierr=
           if (err_local .eq. MPAS_STREAM_MGR_ERROR) then
              if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
              return
           end if
        end if

        call MPAS_stream_mgr_begin_iteration(manager)
        do while (MPAS_stream_mgr_get_next_stream(manager, streamID = st
                                                  filenameIntervalProper
           if (present(streamID)) then
              if (trim(streamID) .ne. trim(stream_name)) cycle
           end if
           STREAM_DEBUG_WRITE('-- Validating stream '//trim(stream_name)
           call MPAS_stream_mgr_get_property(manager, stream_name, MPAS_

#if 0
           ! Placeholder for testing additional consistency checks for f
           ! and demo of how to use MPAS_stream_mgr_get_stream_interval 
           if (io_type == MPAS_IO_SIONLIB) then

               if (trim(filename_interval) /= 'none') then
                  call mpas_set_timeInterval(time_interval_file, timeStr
               else
                  call mpas_set_timeInterval(time_interval_file, dt = 0.
               end if

               if (direction == MPAS_STREAM_INPUT .or. direction == MPAS
                  time_interval_input = MPAS_stream_mgr_get_stream_inter
                  if (err_local /= MPAS_STREAM_MGR_NOERR) then
                     if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                     return
                  end if
                  if (time_interval_input .gt. time_interval_zero) then
                     if ( (time_interval_file .eq. time_interval_zero) .
                        message = 'Filename interval is larger than inpu
                        call mpas_log_write(message, MPAS_LOG_CRIT)
                     end if
                  end if
               end if

               if (direction == MPAS_STREAM_OUTPUT .or. direction == MPA
                  time_interval_output = MPAS_stream_mgr_get_stream_inte
                  if (err_local /= MPAS_STREAM_MGR_NOERR) then
                     if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                     return
                  end if
                  if (time_interval_output .gt. time_interval_zero) then
                     if ( (time_interval_file .eq. time_interval_zero) .
                        message = 'Filename interval is larger than outp
                        call mpas_log_write(message, MPAS_LOG_CRIT)
                     end if
                  end if
               end if

           end if
#endif

        end do

    end subroutine MPAS_stream_mgr_validate_streams!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_destroy_stream
    !
    !> \brief Free all memory associated with a stream in an MPAS stream
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Destroy the stream, including freeing all memory explicitly asso
    !>  This will not deallocate the memory associated with the fields i
    !>  NOTE: This routine does not support regular expressions for Stre
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_destroy_stream(manager, streamID, ierr)!{

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_destroy_s

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        integer, intent(out), optional :: ierr

        integer :: err_local, threadNum
        type (MPAS_stream_list_type), pointer :: stream, alarm_cursor, d

        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_destroy_stream()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        if ( threadNum == 0 ) then
           !
           ! Remove stream from list
           !
           call MPAS_stream_list_remove(manager % streams, streamID, str
           if (err_local /= MPAS_STREAM_LIST_NOERR) then
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               STREAM_ERROR_WRITE('Problems while removing stream from l
               return
           end if

           !
           ! Unlink stream from input alarms
           !
           alarm_cursor => stream % alarmList_in % head
           do while (associated(alarm_cursor))
               call MPAS_stream_list_remove(alarm_cursor % xref % stream
               if (err_local == MPAS_STREAM_LIST_NOERR) then
                   deallocate(delete_me)
               else
                   if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                   STREAM_ERROR_WRITE('Problems while removing stream fr
                   return
               end if
               alarm_cursor => alarm_cursor % next
           end do

           !
           ! Unlink stream from output alarms
           !
           alarm_cursor => stream % alarmList_out % head
           do while (associated(alarm_cursor))
               call MPAS_stream_list_remove(alarm_cursor % xref % stream
               if (err_local == MPAS_STREAM_LIST_NOERR) then
                   deallocate(delete_me)
               else
                   if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                   STREAM_ERROR_WRITE('Problems while removing stream fr
                   return
               end if
               alarm_cursor => alarm_cursor % next
           end do

           !
           ! Free up stream storage -- reverse of whatever was done when
           !
           call MPAS_stream_list_destroy(stream % alarmList_in, ierr=err
           call MPAS_stream_list_destroy(stream % alarmList_out, ierr=er
           call mpas_pool_destroy_pool(stream % att_pool)
           call mpas_pool_destroy_pool(stream % field_pool)
           call mpas_pool_destroy_pool(stream % field_pkg_pool)
           call mpas_pool_destroy_pool(stream % pkg_pool)
           if (associated(stream % referenceTime)) then
               deallocate(stream % referenceTime)
           end if
           if (associated(stream % recordInterval)) then
               deallocate(stream % recordInterval)
           end if
           if (stream % valid) then
               call MPAS_closeStream(stream % stream, ierr=err_local)
               if (err_local /= MPAS_STREAM_NOERR) then
                   if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                   STREAM_ERROR_WRITE('Problems while closing stream '//
               end if
               deallocate(stream % stream)
           end if
           deallocate(stream)

           manager % numStreams = manager % numStreams - 1
        end if

    end subroutine MPAS_stream_mgr_destroy_stream!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_get_clock
    !
    !> \brief Retrieves the clock used by the stream manager.
    !> \author Michael Duda
    !> \date   22 August 2014
    !> \details
    !>  Returns a pointer to the clock associated with the stream manage
    !>  in which any stream alarms should be defined before being added 
    !>  the stream manager via the MPAS_stream_mgr_add_alarm() routine.
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_get_clock(manager, clock, ierr) !{{{

        implicit none

        type (MPAS_streamManager_type), intent(in) :: manager
        type (MPAS_Clock_type), pointer :: clock
        integer, intent(out), optional :: ierr

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_get_clock()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        clock => manager % streamClock

    end subroutine MPAS_stream_mgr_get_clock !}}}

    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_add_pool
    !
    !> \brief Add a pool of fields to the specified stream in an MPAS st
    !> \author Doug Jacobsen, Michael Duda
    !> \date   09/15/2014
    !> \details
    !>  Adds a pool from the allStructs pool to the specified stream in 
    !>   stream manager. Currently, it adds only explicitly named var's 
    !>   var_array's to the stream, but commented code will allow adding
    !>   structs as well. If the optional 'packages' argument is supplie
    !>   specified packages will be attached to all var and var_array me
    !>   added to the stream.
    !>   NOTE: This routine does not support regular expressions for Str
    !
    !-------------------------------------------------------------------
    recursive subroutine MPAS_stream_mgr_add_pool(manager, streamID, poo

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_add_pool'

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        character (len=*), intent(in) :: poolName
        character (len=*), intent(in), optional :: packages
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream
        type (mpas_pool_field_info_type) :: info
        integer, pointer :: test_ptr
        integer :: err_local, threadNum

        type (mpas_pool_type), pointer :: fieldPool
        type (mpas_pool_iterator_type) :: poolItr

        type (field0DReal), pointer :: real0DField
        type (field1DReal), pointer :: real1DField
        type (field2DReal), pointer :: real2DField
        type (field3DReal), pointer :: real3DField
        type (field4DReal), pointer :: real4DField
        type (field5DReal), pointer :: real5DField
        type (field0DInteger), pointer :: int0DField
        type (field1DInteger), pointer :: int1DField
        type (field2DInteger), pointer :: int2DField
        type (field3DInteger), pointer :: int3DField
        type (field0DChar), pointer :: char0DField
        type (field1DChar), pointer :: char1DField

        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_add_pool()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        if ( threadNum == 0 ) then
           !
           ! Check that stream exists
           !
           nullify(stream)
           if (.not. MPAS_stream_list_query(manager % streams, streamID,
               STREAM_ERROR_WRITE('Requested stream '//trim(streamID)//'
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               return
           end if

           !
           ! Don't modify an immutable stream
           !
           if (stream % immutable) then
               STREAM_ERROR_WRITE('Requested stream '//trim(streamID)//'
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               return
           end if

           !
           ! Check that the pool exists
           !
           call mpas_pool_get_subpool(manager % allStructs, poolName, fi
           if (.not. associated(fieldPool) ) then
               STREAM_ERROR_WRITE('Requested pool '//trim(poolName)//' d
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               return
           end if

           !
           ! Iterate over pool, adding each field to the stream, and rec
           !
           call mpas_pool_begin_iteration(fieldPool)
           do while (mpas_pool_get_next_member(fieldPool, poolItr))
               if (poolItr % memberType == MPAS_POOL_SUBPOOL) then
                   STREAM_DEBUG_WRITE('-- Try to add subpool...')
                   ! call mpas_stream_mgr_add_pool(manager, streamId, po
               else if (poolItr % memberType == MPAS_POOL_FIELD) then
                   if (poolItr % dataType == MPAS_POOL_REAL) then
                       if (poolItr % nDims == 0) then
                           call mpas_pool_get_field(fieldPool, poolItr %
                           call mpas_stream_mgr_add_field(manager, strea
                       else if (poolItr % nDims == 1) then
                           call mpas_pool_get_field(fieldPool, poolItr %
                           call mpas_stream_mgr_add_field(manager, strea
                       else if (poolItr % nDims == 2) then
                           call mpas_pool_get_field(fieldPool, poolItr %
                           call mpas_stream_mgr_add_field(manager, strea
                       else if (poolItr % nDims == 3) then
                           call mpas_pool_get_field(fieldPool, poolItr %
                           call mpas_stream_mgr_add_field(manager, strea
                       else if (poolItr % nDims == 4) then
                           call mpas_pool_get_field(fieldPool, poolItr %
                           call mpas_stream_mgr_add_field(manager, strea
                       else if (poolItr % nDims == 5) then
                           call mpas_pool_get_field(fieldPool, poolItr %
                           call mpas_stream_mgr_add_field(manager, strea
                       end if
                   else if (poolItr % dataType == MPAS_POOL_INTEGER) the
                       if (poolItr % nDims == 0) then
                           call mpas_pool_get_field(fieldPool, poolItr %
                           call mpas_stream_mgr_add_field(manager, strea
                       else if (poolItr % nDims == 1) then
                           call mpas_pool_get_field(fieldPool, poolItr %
                           call mpas_stream_mgr_add_field(manager, strea
                       else if (poolItr % nDims == 2) then
                           call mpas_pool_get_field(fieldPool, poolItr %
                           call mpas_stream_mgr_add_field(manager, strea
                       else if (poolItr % nDims == 3) then
                           call mpas_pool_get_field(fieldPool, poolItr %
                           call mpas_stream_mgr_add_field(manager, strea
                       end if
                   else if (poolItr % dataType == MPAS_POOL_CHARACTER) t
                       if (poolItr % nDims == 0) then
                           call mpas_pool_get_field(fieldPool, poolItr %
                           call mpas_stream_mgr_add_field(manager, strea
                       else if (poolItr % nDims == 1) then
                           call mpas_pool_get_field(fieldPool, poolItr %
                           call mpas_stream_mgr_add_field(manager, strea
                       end if
                   end if
               end if
           end do
        end if

    end subroutine MPAS_stream_mgr_add_pool!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_add_field
    !
    !> \brief Add a field to the specified stream in an MPAS stream mana
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Adds a field from the allFields pool to a stream. If the optiona
    !>  argument 'packages' is present, those packages will be attached 
    !>  the field as well.
    !>  NOTE: This routine does not support regular expressions for Stre
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_add_field(manager, streamID, fieldName, p

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_add_field

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        character (len=*), intent(in) :: fieldName
        character (len=*), intent(in), optional :: packages
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream
        type (mpas_pool_field_info_type) :: info
        character (len=StrKIND) :: field_pkg
        integer, pointer :: test_ptr
        logical :: test_logical
        integer :: err_level
        integer :: err_local, threadNum

        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_add_field()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        if ( threadNum == 0 ) then
           !
           ! Check that stream exists
           !
           nullify(stream)
           if (.not. MPAS_stream_list_query(manager % streams, streamID,
               STREAM_ERROR_WRITE('Requested stream '//trim(streamID)//'
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               return
           end if

           !
           ! Don't modify an immutable stream
           !
           if (stream % immutable) then
               STREAM_ERROR_WRITE('Requested stream '//trim(streamID)//'
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               return
           end if

           !
           ! Check that field exists
           !
           info % nDims = -1
           call mpas_pool_get_field_info(manager % allFields, fieldName,
           if (info % nDims == -1) then
               STREAM_ERROR_WRITE('Requested field '//trim(fieldName)//'
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               return
           end if

           !
           ! Check that the field does not already exist in the stream
           !
           nullify(test_ptr)
           err_level = mpas_pool_get_error_level()
           call mpas_pool_set_error_level(MPAS_POOL_SILENT)
           call mpas_pool_get_config(stream % field_pool, fieldName, val
           call mpas_pool_set_error_level(err_level)
           if (associated(test_ptr)) then
               STREAM_WARNING_WRITE('Requested field '//trim(fieldName)/
               return
           end if

           !
           ! Validate packages
           !
           if (present(packages)) then
               test_logical = parse_package_list(manager % allPackages, 
               if (err_local /= 0) then
                   STREAM_WARNING_WRITE('One or more packages in '''//tr
               end if
           end if

           !
           ! Add field to field pool in stream if the field is activated
           !
           if (info % isActive) then
               call mpas_pool_add_config(stream % field_pool, fieldName,

               if (present(packages)) then
                  STREAM_DEBUG_WRITE('-- Attaching packages '//trim(pack
                  write(field_pkg,'(a)') trim(fieldName)//':packages'
                  call mpas_pool_add_config(stream % field_pkg_pool, fie
               end if
           else
               call mpas_log_write(' * Requested field '//trim(fieldName
           end if
        end if

    end subroutine MPAS_stream_mgr_add_field!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_add_stream_fields
    !
    !> \brief Add all fields from another stream to the specified stream
    !> \author Michael Duda, Doug Jacobsen
    !> \date   5 November 2014
    !> \details
    !>  Adds all fields from another specified stream into the new speci
    !>  Both streams need to exist within the same stream manager. If th
    !>  optional 'packages' argument is supplied, the specified packages
    !>  attached to all fields added from refStreamID.
    !>  NOTE: This routine does not support regular expressions for Stre
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_add_stream_fields(manager, streamID, refS

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_add_strea

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID  !< stream to have fie
        character (len=*), intent(in) :: refStreamID  !< stream to suppl
        character (len=*), intent(in), optional :: packages
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream, refStream
        type (mpas_pool_field_info_type) :: info
        type (mpas_pool_iterator_type) :: itr
        character (len=StrKIND) :: field_pkg
        integer, pointer :: test_ptr
        logical :: test_logical
        integer :: err_level
        integer :: err_local, threadNum

        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_add_stream_fields(

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        !
        ! Check that reference stream exists
        !
        nullify(refStream)
        if (.not. MPAS_stream_list_query(manager % streams, refStreamID,
            STREAM_ERROR_WRITE('Requested reference stream '//trim(refSt
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        !
        ! Check that stream exists
        !
        nullify(stream)
        if (.not. MPAS_stream_list_query(manager % streams, streamID, st
            STREAM_ERROR_WRITE('Requested stream '//trim(streamID)//' do
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        !
        ! Don't modify an immutable stream
        !
        if (stream % immutable) then
            STREAM_ERROR_WRITE('Requested stream '//trim(streamID)//' is
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        !
        ! Validate packages
        !
        if (present(packages)) then
            test_logical = parse_package_list(manager % allPackages, tri
            if (err_local /= 0) then
                STREAM_WARNING_WRITE('One or more packages in '''//trim(
            end if
        end if

        !
        ! Loop over all fields in refStream and add them one by one to s
        !
        err_level = mpas_pool_get_error_level()
        call mpas_pool_set_error_level(MPAS_POOL_SILENT)

        if ( threadNum == 0 ) then
           call mpas_pool_begin_iteration(refStream % field_pool)
           do while (mpas_pool_get_next_member(refStream % field_pool, i
               if ( itr % memberType == MPAS_POOL_CONFIG ) then
                   if ( itr % dataType == MPAS_POOL_INTEGER ) then

                       !
                       ! Check that field exists
                       !
                       info % nDims = -1
                       call mpas_pool_get_field_info(manager % allFields
                       if (info % nDims == -1) then
                           STREAM_ERROR_WRITE('Requested field '//trim(i
                           if (present(ierr)) ierr = MPAS_STREAM_MGR_ERR
                           return
                       end if

                       ! Test that the field does not already exist in s
                       nullify(test_ptr)
                       call mpas_pool_get_config(stream % field_pool, it

                       if ( associated(test_ptr) ) then
                           STREAM_WARNING_WRITE('Requested field '//trim
                           cycle  ! skip the rest of this do-loop iterat
                       end if

                       if ( info % isActive ) then
                           call mpas_pool_add_config(stream % field_pool

                           if (present(packages)) then
                              STREAM_DEBUG_WRITE('-- Attaching packages 
                              write(field_pkg,'(a)') trim(itr % memberNa
                              call mpas_pool_add_config(stream % field_p
                           end if
                       else
                           call mpas_log_write(' * Requested field '//tr
                                   ' is deactivated due to packages, or 
                       end if

                   end if
               end if
           end do
        end if
        call mpas_pool_set_error_level(err_level)

    end subroutine MPAS_stream_mgr_add_stream_fields!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_remove_field
    !
    !> \brief Remove a field from the specified stream in an MPAS stream
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Removes a field from a stream.
    !>  NOTE: This routine does not support regular expressions for Stre
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_remove_field(manager, streamID, fieldName

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_remove_fi

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        character (len=*), intent(in) :: fieldName
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream
        integer, pointer :: test_ptr
        integer :: err_local, threadNum

        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_remove_field()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        !
        ! Check that stream exists
        !
        nullify(stream)
        if (.not. MPAS_stream_list_query(manager % streams, streamID, st
            STREAM_ERROR_WRITE('Requested stream '//trim(streamID)//' do
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        !
        ! Don't modify an immutable stream
        !
        if (stream % immutable) then
            STREAM_ERROR_WRITE('Requested stream '//trim(streamID)//' is
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        !
        ! Check that field exists in stream's field pool
        !
        nullify(test_ptr)
        call mpas_pool_get_config(stream % field_pool, fieldName, value=
        if (.not. associated(test_ptr)) then
            STREAM_ERROR_WRITE('Requested field '//trim(fieldName)//' no
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        !
        ! Remove field from stream's field pool
        !
        if ( threadNum == 0 ) then
           call mpas_pool_remove_config(stream % field_pool, fieldName)
        end if

    end subroutine MPAS_stream_mgr_remove_field!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_add_alarm
    !
    !> \brief Add an I/O alarm to a stream in an MPAS stream manager.
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  This routine will add a stream direction to be associated with a
    !>  alarm. It will not add the alarm to the manager's clock, but it 
    !>  that the alarmID is used in the clock's alarm list.
    !>
    !>  It will create a subpool within the alarms pool that represents 
    !>  alarm (if it doesn't exist already). The pool representing this 
    !>  will be added to the alarm pool, along with an integer that has 
    !>  name as the stream whose value will represent the direction the 
    !>  will be handled when this alarm rings.
    !>  NOTE: This routine does not support regular expressions for Stre
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_add_alarm(manager, streamID, alarmID, dir

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_add_alarm

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        character (len=*), intent(in) :: alarmID
        integer, intent(in) :: direction
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream, new_alarm, new_
        integer :: err_local, threadNum

        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_add_alarm()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        !
        ! Check that stream exists
        !
        nullify(stream)
        if (.not. MPAS_stream_list_query(manager % streams, streamID, st
            STREAM_ERROR_WRITE('Requested stream '//trim(streamID)//' do
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        !
        ! Check that the specified direction makes sense for the stream
        !
        if (stream % direction == MPAS_STREAM_OUTPUT .and. direction == 
            stream % direction == MPAS_STREAM_OUTPUT .and. direction == 
            stream % direction == MPAS_STREAM_INPUT .and. direction == M
            stream % direction == MPAS_STREAM_INPUT .and. direction == M
            stream % direction == MPAS_STREAM_NONE) then

            STREAM_ERROR_WRITE('Attempting to add an alarm '//trim(alarm
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        !
        ! Check that alarm exists on clock
        !
        if (.not. mpas_is_alarm_defined(manager % streamClock, alarmID, 
            STREAM_ERROR_WRITE('Attempting to add an alarm '//trim(alarm
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        !
        ! Check that the alarm does not already exist for the stream in 
        !
        if (direction == MPAS_STREAM_INPUT .or. direction == MPAS_STREAM
            nullify(new_alarm)
            if (MPAS_stream_list_query(stream % alarmList_in, alarmID, n
                STREAM_ERROR_WRITE('Requested input alarm '//trim(alarmI
                if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                return
            end if
        end if
        if (direction == MPAS_STREAM_OUTPUT .or. direction == MPAS_STREA
            nullify(new_alarm)
            if (MPAS_stream_list_query(stream % alarmList_out, alarmID, 
                STREAM_ERROR_WRITE('Requested output alarm '//trim(alarm
                if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                return
            end if
        end if


        !
        ! Add alarm to alarm to the alarms_in and/or alarms_out list
        ! Add alarm to the alarmList_in and/or alarmList_out list for th
        !
        if ( threadNum == 0 ) then
           if (direction == MPAS_STREAM_INPUT .or. direction == MPAS_STR

               ! If alarm is not already defined, we need to create a ne
               nullify(new_alarm)
               if (.not. MPAS_stream_list_query(manager % alarms_in, ala
                   allocate(new_alarm)
                   new_alarm % name = alarmID
                   call MPAS_stream_list_create(new_alarm % streamList, 
                   if (err_local /= MPAS_STREAM_LIST_NOERR) then
                       if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                       STREAM_ERROR_WRITE('Problems while creating strea
                       return
                   end if
                   nullify(new_alarm % next)

                   call MPAS_stream_list_insert(manager % alarms_in, new
                   if (err_local /= MPAS_STREAM_LIST_NOERR) then
                       if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                       STREAM_ERROR_WRITE('Problems while adding input a
                       return
                   end if
               end if

               ! Add specified stream to alarm node stream list
               allocate(new_xref)
               new_xref % name = streamID
               new_xref % xref => stream
               call MPAS_stream_list_insert(new_alarm % streamList, new_
               if (err_local /= MPAS_STREAM_LIST_NOERR) then
                   if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                   STREAM_ERROR_WRITE('Problems while adding stream to a
                   return
               end if

               ! Add alarm to stream alarm list
               allocate(new_xref)
               new_xref % name = alarmID
               new_xref % xref => new_alarm
               call MPAS_stream_list_insert(stream % alarmList_in, new_x
               if (err_local /= MPAS_STREAM_LIST_NOERR) then
                   if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                   STREAM_ERROR_WRITE('Problems while adding alarm to st
                   return
               end if
           end if

           if (direction == MPAS_STREAM_OUTPUT .or. direction == MPAS_ST

               ! If alarm is not already defined, we need to create a ne
               nullify(new_alarm)
               if (.not. MPAS_stream_list_query(manager % alarms_out, al
                   allocate(new_alarm)
                   new_alarm % name = alarmID
                   call MPAS_stream_list_create(new_alarm % streamList, 
                   if (err_local /= MPAS_STREAM_LIST_NOERR) then
                       if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                       STREAM_ERROR_WRITE('Problems while creating strea
                       return
                   end if
                   nullify(new_alarm % next)

                   call MPAS_stream_list_insert(manager % alarms_out, ne
                   if (err_local /= MPAS_STREAM_LIST_NOERR) then
                       if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                       STREAM_ERROR_WRITE('Problems while adding output 
                       return
                   end if
               end if

               ! Add specified stream to alarm node stream list
               allocate(new_xref)
               new_xref % name = streamID
               new_xref % xref => stream
               call MPAS_stream_list_insert(new_alarm % streamList, new_
               if (err_local /= MPAS_STREAM_LIST_NOERR) then
                   if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                   STREAM_ERROR_WRITE('Problems while adding stream to a
                   return
               end if

               ! Add alarm to stream alarm list
               allocate(new_xref)
               new_xref % name = alarmID
               new_xref % xref => new_alarm
               call MPAS_stream_list_insert(stream % alarmList_out, new_
               if (err_local /= MPAS_STREAM_LIST_NOERR) then
                   if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                   STREAM_ERROR_WRITE('Problems while adding alarm to st
                   return
               end if
           end if
        end if

    end subroutine MPAS_stream_mgr_add_alarm!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_remove_alarm
    !
    !> \brief Remove an I/O alarm from a stream in an MPAS stream manage
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  This routine will remove the association of a stream to an alarm
    !>  the stream manager.
    !>  NOTE: This routine does not support regular expressions for Stre
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_remove_alarm(manager, streamID, alarmID, 

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_remove_al

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        character (len=*), intent(in) :: alarmID
        integer, intent(in) :: direction
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream
        type (MPAS_stream_list_type), pointer :: alarmNode
        type (MPAS_stream_list_type), pointer :: streamNode
        integer :: err_local, threadNum

        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_remove_alarm()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        !
        ! Check that stream exists
        !
        nullify(stream)
        if (.not. MPAS_stream_list_query(manager % streams, streamID, st
            STREAM_ERROR_WRITE('Requested stream '//trim(streamID)//' do
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        if ( threadNum == 0 ) then
           !
           ! Unlink alarm from alarmList_in or alarmList_out for stream
           !
           nullify(alarmNode)
           if (direction == MPAS_STREAM_INPUT) then
               call MPAS_stream_list_remove(stream % alarmList_in, alarm
           else if (direction == MPAS_STREAM_OUTPUT) then
               call MPAS_stream_list_remove(stream % alarmList_out, alar
           else
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               STREAM_ERROR_WRITE('Requested to remove alarm from invali
               return
           end if

           !
           ! Remove stream from alarm's streamList in alarms_in or alarm
           !
           if (associated(alarmNode)) then
               call MPAS_stream_list_remove(alarmNode % xref % streamLis
           else
               if (direction == MPAS_STREAM_INPUT) then
                   STREAM_ERROR_WRITE('Input alarm '//trim(alarmID)//' d
               else
                   STREAM_ERROR_WRITE('Output alarm '//trim(alarmID)//' 
               end if
               return
           end if
           if (.not. associated(streamNode)) then
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               STREAM_ERROR_WRITE('Alarm '//trim(alarmID)//' does not ha
               return
           end if

           !
           ! If the alarm has no associated streams, should we remove it
           !
           if (MPAS_stream_list_length(alarmNode % xref % streamList) ==
               if (direction == MPAS_STREAM_INPUT) then
                   STREAM_ERROR_WRITE('Input alarm '//trim(alarmID)//' h
                   call MPAS_stream_list_remove(manager % alarms_in, ala
               else
                   STREAM_ERROR_WRITE('Output alarm '//trim(alarmID)//' 
                   call MPAS_stream_list_remove(manager % alarms_out, al
               end if
           end if
        end if

    end subroutine MPAS_stream_mgr_remove_alarm!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_reset_alarms
    !
    !> \brief Reset I/O alarms in a stream manager
    !> \author Michael Duda
    !> \date   2 September 2014
    !> \details
    !>  Resets all alarms used by the stream manager. If the optional ar
    !>  'streamID' is provided, only alarms associated with streams that
    !>  the 'streamID' regular expression will be
    !>  reset. If the optional 'direction' argument is provided, only al
    !>  associated with that direction will be reset.
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_reset_alarms(manager, streamID, direction

        implicit none

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in), optional :: streamID
        integer, intent(in), optional :: direction
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream
        type (MPAS_stream_list_type), pointer :: alarm_cursor
        integer :: local_direction
        integer :: local_ierr, threadNum
        logical :: resetAlarms

        threadNum = mpas_threading_get_thread_num()

        if (present(streamID)) then
            STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_reset_alarms()
        else
            STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_reset_alarms()
        end if

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR


        !
        ! Check for optional direction argument; default direction is bo
        !
        if (present(direction)) then
            local_direction = direction
        else
            local_direction = MPAS_STREAM_INPUT_OUTPUT
        end if


        if ( threadNum == 0 ) then
            !
            ! Check for optional streamID argument; default is to handle
            !
            nullify(stream)
            if (present(streamID)) then
                resetAlarms = .false.
                do while (MPAS_stream_list_query(manager % streams, stre
                    resetAlarms = .true.
                    if (local_direction == MPAS_STREAM_INPUT .or. local_
                        alarm_cursor => stream % alarmList_in % head
                        do while (associated(alarm_cursor))
                            if (mpas_is_alarm_ringing(manager % streamCl
                                call mpas_reset_clock_alarm(manager % st
                            end if
                            alarm_cursor => alarm_cursor % next
                        end do
                    end if

                    if (local_direction == MPAS_STREAM_OUTPUT .or. local
                        alarm_cursor => stream % alarmList_out % head
                        do while (associated(alarm_cursor))
                            if (mpas_is_alarm_ringing(manager % streamCl
                                call mpas_reset_clock_alarm(manager % st
                            end if
                            alarm_cursor => alarm_cursor % next
                        end do
                    end if
                end do

                if ( .not. resetAlarms ) then
                    STREAM_ERROR_WRITE('No stream matching '//trim(strea
                    if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                    return
                end if
            else

                if (local_direction == MPAS_STREAM_INPUT .or. local_dire
                    alarm_cursor => manager % alarms_in % head
                    do while (associated(alarm_cursor))
                        if (mpas_is_alarm_ringing(manager % streamClock,
                            call mpas_reset_clock_alarm(manager % stream
                        end if
                        alarm_cursor => alarm_cursor % next
                    end do
                end if


                if (local_direction == MPAS_STREAM_OUTPUT .or. local_dir
                    alarm_cursor => manager % alarms_out % head
                    do while (associated(alarm_cursor))
                        if (mpas_is_alarm_ringing(manager % streamClock,
                            call mpas_reset_clock_alarm(manager % stream
                        end if
                        alarm_cursor => alarm_cursor % next
                    end do
                end if
            end if
        end if

    end subroutine MPAS_stream_mgr_reset_alarms!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_ringing_alarms
    !
    !> \brief Test whether any I/O alarms in a stream manager are ringin
    !> \author Michael Duda
    !> \date   30 September 2014
    !> \details
    !>  Tests whether any I/O alarms in a stream manager are ringing; if
    !>  'streamID' argument is given, only alarms for that stream are te
    !>  the optional argument 'direction' is given, only alarms for the 
    !>  direction are tested. If any of the tested alarms is ringing, th
    !>  returns .true.; otherwise, it returns .false..
    !>  Note: This function doesn't support streamID regular expressions
    !
    !-------------------------------------------------------------------
    logical function MPAS_stream_mgr_ringing_alarms(manager, streamID, d

        implicit none

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in), optional :: streamID
        integer, intent(in), optional :: direction
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream
        type (MPAS_stream_list_type), pointer :: alarm_cursor
        integer :: local_direction
        integer :: local_ierr, threadNum

        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_ringing_alarms()')

        MPAS_stream_mgr_ringing_alarms = .false.

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR


        !
        ! Check for optional direction argument; default direction is bo
        !
        if (present(direction)) then
            local_direction = direction
        else
            local_direction = MPAS_STREAM_INPUT_OUTPUT
        end if


        !
        ! Check for optional streamID argument; default is to handle all
        !
        nullify(stream)
        if (present(streamID)) then
            if (.not. MPAS_stream_list_query(manager % streams, streamID
                STREAM_DEBUG_WRITE('-- Stream '//trim(streamID)//' does 
                if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                return
            end if
        end if

        if ( threadNum == 0 ) then
           if (local_direction == MPAS_STREAM_INPUT .or. local_direction
               if (associated(stream)) then
                   alarm_cursor => stream % alarmList_in % head
               else
                   alarm_cursor => manager % alarms_in % head
               end if
               do while (associated(alarm_cursor))
                   if (mpas_is_alarm_ringing(manager % streamClock, alar
                       MPAS_stream_mgr_ringing_alarms = .true.
                       return
                   end if
                   alarm_cursor => alarm_cursor % next
               end do
           end if


           if (local_direction == MPAS_STREAM_OUTPUT .or. local_directio
               if (associated(stream)) then
                   alarm_cursor => stream % alarmList_out % head
               else
                   alarm_cursor => manager % alarms_out % head
               end if
               do while (associated(alarm_cursor))
                   if (mpas_is_alarm_ringing(manager % streamClock, alar
                       MPAS_stream_mgr_ringing_alarms = .true.
                       return
                   end if
                   alarm_cursor => alarm_cursor % next
               end do
           end if
        end if

    end function MPAS_stream_mgr_ringing_alarms !}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_get_stream_interval
    !
    !> \brief Returns the minimum input/output interval for a stream
    !> \author Dom Heinzeller
    !> \date   28 August 2017
    !> \details
    !>  Returns the minimum input or output interval for a given stream 
    !>  to a stream manager. The mandatory input argument direction can 
    !>  values of MPAS_STREAM_INPUT (return minimum input interval) or
    !>  MPAS_STREAM_OUTPUT (return minimum output interval). If an error
    !>  a time interval of length zero and an error flag != MPAS_STREAM_
    !>  are returned.
    !>  Note: This function doesn't support streamID regular expressions
    !
    !-------------------------------------------------------------------
    function MPAS_stream_mgr_get_stream_interval(manager, streamID, dire

       implicit none

       type (MPAS_TimeInterval_type) :: interval

       type (MPAS_streamManager_type), intent(in) :: manager
       character(len=*), intent(in) :: streamID
       integer, intent(in) :: direction
       integer, intent(out) :: ierr

       type (mpas_stream_list_type), pointer :: streamCursor, alarmCurso

       ierr = MPAS_STREAM_MGR_NOERR
       nullify(streamCursor)
       call mpas_set_timeInterval(interval, dt = 0.0_RKIND)

       if ( mpas_stream_list_query(manager % streams, streamID, streamCu

          if (direction == MPAS_STREAM_INPUT) then

             if (streamCursor % direction == MPAS_STREAM_INPUT .or. stre
                alarmCursor => streamCursor % alarmList_in % head
                call mpas_minimum_alarm_interval(manager % streamClock, 
             else if (streamCursor % direction == MPAS_STREAM_OUTPUT) th
                ierr = MPAS_STREAM_MGR_ERROR
                call MPAS_stream_mesg(manager % errorLevel, 'Requested a
             else if (streamCursor % direction == MPAS_STREAM_NONE) then
                ierr = MPAS_STREAM_MGR_ERROR
                call MPAS_stream_mesg(manager % errorLevel, 'Requested a
             else
                ierr = MPAS_STREAM_MGR_ERROR
                call MPAS_stream_mesg(manager % errorLevel, 'Requested a
             end if

          else if (direction == MPAS_STREAM_OUTPUT) then

             if (streamCursor % direction == MPAS_STREAM_OUTPUT .or. str
                alarmCursor => streamCursor % alarmList_out % head
                call mpas_minimum_alarm_interval(manager % streamClock, 
             else if (streamCursor % direction == MPAS_STREAM_INPUT) the
                ierr = MPAS_STREAM_MGR_ERROR
                call MPAS_stream_mesg(manager % errorLevel, 'Requested a
             else if (streamCursor % direction == MPAS_STREAM_NONE) then
                ierr = MPAS_STREAM_MGR_ERROR
                call MPAS_stream_mesg(manager % errorLevel, 'Requested a
             else
                ierr = MPAS_STREAM_MGR_ERROR
                call MPAS_stream_mesg(manager % errorLevel, 'Requested a
             end if

          else

             ierr = MPAS_STREAM_MGR_ERROR
             call MPAS_stream_mesg(manager % errorLevel, 'Invalid direct

          end if

       else

          ierr = MPAS_STREAM_MGR_ERROR
          call MPAS_stream_mesg(manager % errorLevel, 'Stream ''' // tri

       end if

    end function MPAS_stream_mgr_get_stream_interval


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_set_property_int
    !
    !> \brief Sets a property of a stream in an MPAS stream manager.
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Sets the value of a stream property within an MPAS stream manage
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_set_property_int(manager, streamID, prope

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_set_prope

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        integer, intent(in) :: propertyName
        integer, intent(in) :: propertyValue
        integer, intent(in), optional :: direction
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        integer :: err_local, threadNum
        logical :: setProperties

        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_set_property()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        !
        ! Find requested stream
        !
        setProperties = .false.
        nullify(stream_cursor)
        do while (MPAS_stream_list_query(manager % streams, streamID, st
           setProperties = .true.
           !
           ! Set property
           !
           if ( threadNum == 0 ) then
              select case (propertyName)

                  case (MPAS_STREAM_PROPERTY_PRECISION)
                      stream_cursor % precision = propertyValue

                  case (MPAS_STREAM_PROPERTY_CLOBBER)
                      stream_cursor % clobber_mode = propertyValue

                  case (MPAS_STREAM_PROPERTY_IOTYPE)
                      stream_cursor % io_type = propertyValue

                  case default
                      STREAM_ERROR_WRITE('MPAS_stream_mgr_set_property()
                      STREAM_ERROR_WRITE('    or specified property is n
                      if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
              end select
           end if
        end do

        call mpas_threading_barrier()

        if ( .not. setProperties ) then
            STREAM_ERROR_WRITE('No stream matching '//trim(streamID)//' 
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if


    end subroutine MPAS_stream_mgr_set_property_int !}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_set_property_char
    !
    !> \brief Sets a property of a stream in an MPAS stream manager.
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Sets the value of a stream property within an MPAS stream manage
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_set_property_char(manager, streamID, prop

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_set_prope

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        integer, intent(in) :: propertyName
        character (len=*), intent(in) :: propertyValue
        integer, intent(in), optional :: direction
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        integer :: err_local, threadNum
        logical :: setProperties

        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_set_property()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        !
        ! Find requested stream
        !
        setProperties = .false.
        nullify(stream_cursor)
        do while (MPAS_stream_list_query(manager % streams, streamID, st
            setProperties = .true.
            if ( threadNum == 0 ) then
               !
               ! Set property
               !
               select case (propertyName)

                   case (MPAS_STREAM_PROPERTY_FILENAME)
!TODO: ensure that filename does not contain ':' characters, which PNETC
                       stream_cursor % filename_template = propertyValue

                   case (MPAS_STREAM_PROPERTY_FILENAME_INTV)
                       stream_cursor % filename_interval = propertyValue

                   case (MPAS_STREAM_PROPERTY_REF_TIME)
                       call mpas_set_time(stream_cursor % referenceTime,

                   case (MPAS_STREAM_PROPERTY_RECORD_INTV)

                       ! The interval between records may not have been 
                       !    argument was not provided when the stream wa
                       if (.not. associated(stream_cursor % recordInterv
                           allocate(stream_cursor % recordInterval)
                       end if
                       call mpas_set_timeInterval(stream_cursor % record

                   case default
                       STREAM_ERROR_WRITE('  MPAS_stream_mgr_set_propert
                       STREAM_ERROR_WRITE('    or specified property is 
                       if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               end select
            end if
        end do

        call mpas_threading_barrier()

        if ( .not. setProperties ) then
            STREAM_ERROR_WRITE('No stream matching '//trim(streamID)//' 
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if


    end subroutine MPAS_stream_mgr_set_property_char !}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_set_property_logical
    !
    !> \brief Sets a property of a stream in an MPAS stream manager.
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Sets the value of a stream property within an MPAS stream manage
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_set_property_logical(manager, streamID, p

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_set_prope

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        integer, intent(in) :: propertyName
        logical, intent(in) :: propertyValue
        integer, intent(in), optional :: direction
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        integer :: err_local, threadNum
        logical :: setProperties

        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_set_property()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        !
        ! Find requested stream
        !
        setProperties = .false.
        nullify(stream_cursor)
        do while (MPAS_stream_list_query(manager % streams, streamID, st
            setProperties = .true.

            if ( threadNum == 0 ) then
               !
               ! Set property
               !
               select case (propertyName)

                   case (MPAS_STREAM_PROPERTY_MASK)
                       stream_cursor % useMissingValMask = propertyValue

                   case (MPAS_STREAM_PROPERTY_ACTIVE)
                       stream_cursor % active_stream = propertyValue

                   case (MPAS_STREAM_PROPERTY_IMMUTABLE)
                       stream_cursor % immutable = propertyValue

                   case default
                       STREAM_ERROR_WRITE('  MPAS_stream_mgr_set_propert
                       STREAM_ERROR_WRITE('      or specified property i
                       if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               end select
            end if
        end do

        call mpas_threading_barrier()

        if ( .not. setProperties ) then
            STREAM_ERROR_WRITE('No stream matching '//trim(streamID)//' 
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if


    end subroutine MPAS_stream_mgr_set_property_logical !}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_get_property_int
    !
    !> \brief Gets a property of a stream in an MPAS stream manager.
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Retrieves the value of a stream property within an MPAS stream m
    !>  NOTE: This routine does not support streamID regular expressions
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_get_property_int(manager, streamID, prope

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_set_prope

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        integer, intent(in) :: propertyName
        integer, intent(out) :: propertyValue
        integer, intent(in), optional :: direction
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        integer :: err_local

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_get_property()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        !
        ! Find requested stream
        !
        nullify(stream_cursor)
        if (.not. MPAS_stream_list_query(manager % streams, streamID, st
            STREAM_ERROR_WRITE('Stream '//trim(streamID)//' does not exi
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        !
        ! Set property
        !
        select case (propertyName)

            case (MPAS_STREAM_PROPERTY_PRECISION)
                propertyValue = stream_cursor % precision

            case (MPAS_STREAM_PROPERTY_CLOBBER)
                propertyValue = stream_cursor % clobber_mode

            case (MPAS_STREAM_PROPERTY_IOTYPE)
                propertyValue = stream_cursor % io_type

            case default
                STREAM_ERROR_WRITE('MPAS_stream_mgr_get_property(): No s
                STREAM_ERROR_WRITE('    or specified property is not of 
                if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
        end select

    end subroutine MPAS_stream_mgr_get_property_int !}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_get_property_char
    !
    !> \brief Gets a property of a stream in an MPAS stream manager.
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Retrieves the value of a stream property within an MPAS stream m
    !>  NOTE: This routine does not support streamID regular expressions
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_get_property_char(manager, streamID, prop

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_get_prope

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        integer, intent(in) :: propertyName
        character (len=*), intent(out) :: propertyValue
        integer, intent(in), optional :: direction
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        type (MPAS_stream_list_type), pointer :: alarm_cursor
        type (MPAS_timeInterval_type) :: temp_interval, interval
        integer :: nAlarms
        integer :: err_local

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_get_property()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        !
        ! Find requested stream
        !
        nullify(stream_cursor)
        if (.not. MPAS_stream_list_query(manager % streams, streamID, st
            STREAM_ERROR_WRITE('Stream '//trim(streamID)//' does not exi
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        !
        ! Set property
        !
        select case (propertyName)

            case (MPAS_STREAM_PROPERTY_FILENAME)
                propertyValue = stream_cursor % filename_template

            case (MPAS_STREAM_PROPERTY_FILENAME_INTV)
                propertyValue = stream_cursor % filename_interval

            case (MPAS_STREAM_PROPERTY_REF_TIME)
                call mpas_get_time(stream_cursor % referenceTime, dateTi

            case (MPAS_STREAM_PROPERTY_RECORD_INTV)

                ! The interval between records may not have been allocat
                !    argument was not provided when the stream was creat
                !    assume that the interval is the shortest interval b
                !    recordInterval is only used for reading, use the in
                if (.not. associated(stream_cursor % recordInterval)) th

                    !
                    ! If no direction is specified, return the read inte
                    !    use of the recordInterval for a stream.
                    !
                    if (present(direction)) then
                        if (direction == MPAS_STREAM_OUTPUT) then
                            alarm_cursor => stream_cursor % alarmList_ou
                        else
                            alarm_cursor => stream_cursor % alarmList_in
                        end if
                    else
                        alarm_cursor => stream_cursor % alarmList_in % h
                    end if
                    nAlarms = 0
                    do while (associated(alarm_cursor))
                        temp_interval = mpas_alarm_interval(manager % st
                        if (err_local == 0) then
                            if (nAlarms == 0) then
                                interval = temp_interval
                            else if (temp_interval < interval) then
                                interval = temp_interval
                            end if
                            nAlarms = nAlarms + 1
                        end if
                        alarm_cursor => alarm_cursor % next
                    end do
                    if (nAlarms > 0) then
                        call mpas_get_timeInterval(interval, timeString=
                    else
                        propertyValue = 'none'
                    end if
                else
                    call mpas_get_timeInterval(stream_cursor % recordInt
                end if

            case default
                STREAM_ERROR_WRITE(' MPAS_stream_mgr_get_property(): No 
                STREAM_ERROR_WRITE('   or specified property is not of t
                if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
        end select

    end subroutine MPAS_stream_mgr_get_property_char !}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_get_property_logical
    !
    !> \brief Gets a property of a stream in an MPAS stream manager.
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Retrieves the value of a stream property within an MPAS stream m
    !>  NOTE: This routine does not support streamID regular expressions
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_get_property_logical(manager, streamID, p

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_get_prope

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        integer, intent(in) :: propertyName
        logical, intent(out) :: propertyValue
        integer, intent(in), optional :: direction
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        integer :: err_local

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_get_property_logic

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        !
        ! Find requested stream
        !
        nullify(stream_cursor)
        if (.not. MPAS_stream_list_query(manager % streams, streamID, st
            STREAM_ERROR_WRITE('Stream '//trim(streamID)//' does not exi
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        !
        ! Set property
        !
        select case (propertyName)

            case (MPAS_STREAM_PROPERTY_MASK)
                propertyValue = stream_cursor % useMissingValMask

            case (MPAS_STREAM_PROPERTY_ACTIVE)
                propertyValue = stream_cursor % active_stream

            case (MPAS_STREAM_PROPERTY_IMMUTABLE)
                propertyValue = stream_cursor % immutable

            case default
                STREAM_ERROR_WRITE('MPAS_stream_mgr_get_property(): No s
                STREAM_ERROR_WRITE('    or specified property is not of 
                if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
        end select

    end subroutine MPAS_stream_mgr_get_property_logical !}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_add_pkg
    !
    !> \brief Attach a package logical to the specified stream.
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Attaches a package logical to a specific stream within an MPAS s
    !>  manager.
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_add_pkg(manager, streamID, packageName, i

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_add_pkg'

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        character (len=*), intent(in) :: packageName
        integer, intent(out), optional :: ierr

        logical, pointer :: package
        type (MPAS_stream_list_type), pointer :: stream_cursor
        integer :: err_local
        logical :: addedPackages


        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_add_pkg()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        !
        ! Query pointer to package in the manager-wide package pool
        !
        nullify(package)
        call mpas_pool_get_package(manager % allPackages, packageName, p
        if (.not. associated(package)) then
            STREAM_ERROR_WRITE('Package '//trim(packageName)//' not foun
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        !
        ! Find requested stream
        !
        addedPackages = .false.
        nullify(stream_cursor)
        do while (MPAS_stream_list_query(manager % streams, streamID, st

           addedPackages = .true.

           !
           ! Add package to the packages pool for the stream
           !
           call mpas_pool_add_package(stream_cursor % pkg_pool, packageN

        end do

        if ( .not. addedPackages ) then
            STREAM_ERROR_WRITE('No stream matching '//trim(streamID)//' 
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if


    end subroutine MPAS_stream_mgr_add_pkg!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_remove_pkg
    !
    !> \brief Detaches a package logical from the specified stream.
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Removes a package from a stream, so the package no longer contro
    !>  whether or not the stream is active.
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_remove_pkg(manager, streamID, packageName

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_remove_pk

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        character (len=*), intent(in), target :: packageName
        integer, intent(out), optional :: ierr

        logical, pointer :: package
        type (MPAS_stream_list_type), pointer :: stream_cursor
        integer :: err_local
        logical :: removedPackage


        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_remove_pkg()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        !
        ! Find requested stream
        !
        removedPackage = .false.
        nullify(stream_cursor)
        do while (MPAS_stream_list_query(manager % streams, streamID, st

            removedPackage = .true.

            !
            ! Remove package from the packages pool for the stream
            !
            call mpas_pool_remove_package(stream_cursor % pkg_pool, pack

        end do

        if ( .not. removedPackage ) then
            STREAM_ERROR_WRITE('No stream matching '//trim(streamID)//' 
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if


    end subroutine MPAS_stream_mgr_remove_pkg!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_add_att_int
    !
    !> \brief Add an integer attribute to the specified stream in an MPA
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Add a global integer attribute to the stream within an MPAS stre
    !>  If the optional streamID argument is not supplied, the attribute
    !>  applied to every stream created after the call to add the attrib
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_add_att_int(manager, attName, attVal, str

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_add_att_i

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: attName
        integer, intent(in) :: attVal
        character (len=*), intent(in), optional :: streamID
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        type (MPAS_pool_type), pointer :: att_pool
        integer, pointer :: queryVal
        integer :: att_type
        integer :: err_level
        integer :: err_local
        logical :: addedAttribute


        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_add_att()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR
        nullify(queryVal)

        if (present(streamID)) then
            addedAttribute = .false.
            nullify(stream_cursor)
            do while (MPAS_stream_list_query(manager % streams, streamID
                addedAttribute = .true.
                att_pool => stream_cursor % att_pool
                err_level = mpas_pool_get_error_level()
                call mpas_pool_set_error_level(MPAS_POOL_SILENT)
                call mpas_pool_get_config(att_pool, attName, queryVal)
                call mpas_pool_set_error_level(err_level)
                if (.not. associated(queryVal)) then
                    !
                    ! Querying the type of the attribute should return M
                    !    does not exist in the pool; otherwise, the attr
                    !    in the call above to mpas_pool_get_config()
                    !
                    if (mpas_pool_config_type(att_pool, attName) /= MPAS
                        STREAM_ERROR_WRITE('Attribute '//trim(attName)//
                        if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                        return
                    end if
                    call mpas_pool_add_config(att_pool, attName, attVal)
                else
                    queryVal = attVal
                end if
            end do

            if ( .not. addedAttribute ) then
                STREAM_ERROR_WRITE('No stream matching '//trim(streamID)
                if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                return
            end if

        else
            att_pool => manager % defaultAtts
            err_level = mpas_pool_get_error_level()
            call mpas_pool_set_error_level(MPAS_POOL_SILENT)
            call mpas_pool_get_config(att_pool, attName, queryVal)
            call mpas_pool_set_error_level(err_level)
            if (.not. associated(queryVal)) then
                !
                ! Querying the type of the attribute should return MPAS_
                !    does not exist in the pool; otherwise, the attribut
                !    in the call above to mpas_pool_get_config()
                !
                if (mpas_pool_config_type(att_pool, attName) /= MPAS_POO
                    STREAM_ERROR_WRITE('Attribute '//trim(attName)//' in
                    if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                    return
                end if
                call mpas_pool_add_config(att_pool, attName, attVal)
            else
                queryVal = attVal
            end if
        end if

    end subroutine MPAS_stream_mgr_add_att_int!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_add_att_real
    !
    !> \brief Add a real attribute to the specified stream in an MPAS st
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Add a global real attribute to the stream within an MPAS stream 
    !>  If the optional streamID argument is not supplied, the attribute
    !>  applied to every stream created after the call to add the attrib
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_add_att_real(manager, attName, attVal, st

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_add_att_r

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: attName
        real (kind=RKIND), intent(in) :: attVal
        character (len=*), intent(in), optional :: streamID
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        type (MPAS_pool_type), pointer :: att_pool
        real (kind=RKIND), pointer :: queryVal
        integer :: att_type
        integer :: err_level
        integer :: err_local
        logical :: addedAttribute


        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_add_att()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR
        nullify(queryVal)

        if (present(streamID)) then
            addedAttribute = .false.
            nullify(stream_cursor)
            do while (MPAS_stream_list_query(manager % streams, streamID

                addedAttribute = .true.
                att_pool => stream_cursor % att_pool

                err_level = mpas_pool_get_error_level()
                call mpas_pool_set_error_level(MPAS_POOL_SILENT)
                call mpas_pool_get_config(att_pool, attName, queryVal)
                call mpas_pool_set_error_level(err_level)
                if (.not. associated(queryVal)) then
                    !
                    ! Querying the type of the attribute should return M
                    !    does not exist in the pool; otherwise, the attr
                    !    in the call above to mpas_pool_get_config()
                    !
                    if (mpas_pool_config_type(att_pool, attName) /= MPAS
                        STREAM_ERROR_WRITE('Attribute '//trim(attName)//
                        if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                        return
                    end if
                    call mpas_pool_add_config(att_pool, attName, attVal)
                else
                    queryVal = attVal
                end if
            end do

            if ( .not. addedAttribute ) then
                STREAM_ERROR_WRITE('No stream matching '//trim(streamID)
                if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                return
            end if

        else
            att_pool => manager % defaultAtts

            err_level = mpas_pool_get_error_level()
            call mpas_pool_set_error_level(MPAS_POOL_SILENT)
            call mpas_pool_get_config(att_pool, attName, queryVal)
            call mpas_pool_set_error_level(err_level)
            if (.not. associated(queryVal)) then
                !
                ! Querying the type of the attribute should return MPAS_
                !    does not exist in the pool; otherwise, the attribut
                !    in the call above to mpas_pool_get_config()
                !
                if (mpas_pool_config_type(att_pool, attName) /= MPAS_POO
                    STREAM_ERROR_WRITE('Attribute '//trim(attName)//' in
                    if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                    return
                end if
                call mpas_pool_add_config(att_pool, attName, attVal)
            else
                queryVal = attVal
            end if

        end if

    end subroutine MPAS_stream_mgr_add_att_real!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_add_att_char
    !
    !> \brief Add a character attribute to the specified stream in an MP
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Add a global character attribute to the stream within an MPAS st
    !>  If the optional streamID argument is not supplied, the attribute
    !>  applied to every stream created after the call to add the attrib
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_add_att_char(manager, attName, attVal, st

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_add_att_c

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: attName
        character (len=*), intent(in) :: attVal
        character (len=*), intent(in), optional :: streamID
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        type (MPAS_pool_type), pointer :: att_pool
        character (len=StrKIND), pointer :: queryVal
        integer :: att_type
        integer :: err_level
        integer :: err_local
        logical :: addedAttribute


        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_add_att()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR
        nullify(queryVal)

        if (present(streamID)) then
            addedAttribute = .false.
            nullify(stream_cursor)
            do while (MPAS_stream_list_query(manager % streams, streamID
                addedAttribute = .true.
                att_pool => stream_cursor % att_pool

                err_level = mpas_pool_get_error_level()
                call mpas_pool_set_error_level(MPAS_POOL_SILENT)
                call mpas_pool_get_config(att_pool, attName, queryVal)
                call mpas_pool_set_error_level(err_level)
                if (.not. associated(queryVal)) then
                    !
                    ! Querying the type of the attribute should return M
                    !    does not exist in the pool; otherwise, the attr
                    !    in the call above to mpas_pool_get_config()
                    !
                    if (mpas_pool_config_type(att_pool, attName) /= MPAS
                        STREAM_ERROR_WRITE('Attribute '//trim(attName)//
                        if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                        return
                    end if
                    call mpas_pool_add_config(att_pool, attName, attVal)
                else
                    queryVal = attVal
                end if
            end do

            if ( .not. addedAttribute ) then
                STREAM_ERROR_WRITE('No stream matching '//trim(streamID)
                if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                return
            end if

        else
            att_pool => manager % defaultAtts

            err_level = mpas_pool_get_error_level()
            call mpas_pool_set_error_level(MPAS_POOL_SILENT)
            call mpas_pool_get_config(att_pool, attName, queryVal)
            call mpas_pool_set_error_level(err_level)
            if (.not. associated(queryVal)) then
                !
                ! Querying the type of the attribute should return MPAS_
                !    does not exist in the pool; otherwise, the attribut
                !    in the call above to mpas_pool_get_config()
                !
                if (mpas_pool_config_type(att_pool, attName) /= MPAS_POO
                    STREAM_ERROR_WRITE('Attribute '//trim(attName)//' in
                    if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                    return
                end if
                call mpas_pool_add_config(att_pool, attName, attVal)
            else
                queryVal = attVal
            end if

        end if

    end subroutine MPAS_stream_mgr_add_att_char!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_add_att_logical
    !
    !> \brief Add a logical attribute to the specified stream in an MPAS
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  Add a global logical attribute to the stream within an MPAS stre
    !>  If the optional streamID argument is not supplied, the attribute
    !>  applied to every stream created after the call to add the attrib
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_add_att_logical(manager, attName, attVal,

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_add_att_l

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: attName
        logical, intent(in) :: attVal
        character (len=*), intent(in), optional :: streamID
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        type (MPAS_pool_type), pointer :: att_pool
        logical, pointer :: queryVal
        integer :: att_type
        integer :: err_level
        integer :: err_local
        logical :: addedAttribute


        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_add_att()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR
        nullify(queryVal)

        if (present(streamID)) then
            addedAttribute = .false.
            nullify(stream_cursor)
            do while (MPAS_stream_list_query(manager % streams, streamID
                addedAttribute = .true.
                att_pool => stream_cursor % att_pool

                err_level = mpas_pool_get_error_level()
                call mpas_pool_set_error_level(MPAS_POOL_SILENT)
                call mpas_pool_get_config(att_pool, attName, queryVal)
                call mpas_pool_set_error_level(err_level)
                if (.not. associated(queryVal)) then
                    !
                    ! Querying the type of the attribute should return M
                    !    does not exist in the pool; otherwise, the attr
                    !    in the call above to mpas_pool_get_config()
                    !
                    if (mpas_pool_config_type(att_pool, attName) /= MPAS
                        STREAM_ERROR_WRITE('Attribute '//trim(attName)//
                        if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                        return
                    end if
                    call mpas_pool_add_config(att_pool, attName, attVal)
                else
                    queryVal = attVal
                end if
            end do

            if ( .not. addedAttribute ) then
                STREAM_ERROR_WRITE('No stream matching '//trim(streamID)
                if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                return
            end if

        else
            att_pool => manager % defaultAtts

            err_level = mpas_pool_get_error_level()
            call mpas_pool_set_error_level(MPAS_POOL_SILENT)
            call mpas_pool_get_config(att_pool, attName, queryVal)
            call mpas_pool_set_error_level(err_level)
            if (.not. associated(queryVal)) then
                !
                ! Querying the type of the attribute should return MPAS_
                !    does not exist in the pool; otherwise, the attribut
                !    in the call above to mpas_pool_get_config()
                !
                if (mpas_pool_config_type(att_pool, attName) /= MPAS_POO
                    STREAM_ERROR_WRITE('Attribute '//trim(attName)//' in
                    if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                    return
                end if
                call mpas_pool_add_config(att_pool, attName, attVal)
            else
                queryVal = attVal
            end if
        end if

    end subroutine MPAS_stream_mgr_add_att_logical!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_get_att_int
    !
    !> \brief Read a global integer attribute from the file(s) associate
    !> \details
    !>  Reads a global integer attribute directly from the netCDF/PIO fi
    !>  currently associated with the given stream in an MPAS stream man
    !>  Unlike MPAS_stream_mgr_add_att(), which stages an attribute to b
    !>  the next time the stream is written, this routine reads a value 
    !>  already present on disk. The stream must have already been read 
    !>  written at least once (i.e., its underlying file must be open) b
    !>  calling this routine; this will normally be the case immediately
    !>  call to MPAS_stream_mgr_read() for the same streamID.
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_get_att_int(manager, streamID, attName, a

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_get_att_i

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        character (len=*), intent(in) :: attName
        integer, intent(out) :: attValue
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        integer :: err_local

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_get_att()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        nullify(stream_cursor)
        if (.not. MPAS_stream_list_query(manager % streams, streamID, st
            STREAM_ERROR_WRITE('No stream matching '//trim(streamID)//' 
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        if ((.not. associated(stream_cursor % stream)) .or. (.not. strea
            STREAM_ERROR_WRITE('Stream '//trim(streamID)//' has not yet 
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        call MPAS_readStreamAtt(stream_cursor % stream, attName, attValu
        if (err_local /= MPAS_STREAM_NOERR) then
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
        end if

    end subroutine MPAS_stream_mgr_get_att_int!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_get_att_int1d
    !
    !> \brief Read a global 1-D integer attribute from the file(s) assoc
    !> \details
    !>  See MPAS_stream_mgr_get_att_int() for details.
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_get_att_int1d(manager, streamID, attName,

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_get_att_i

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        character (len=*), intent(in) :: attName
        integer, dimension(:), intent(out) :: attValue
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        integer, dimension(:), pointer :: attValue_ptr
        integer :: err_local

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_get_att()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        nullify(stream_cursor)
        if (.not. MPAS_stream_list_query(manager % streams, streamID, st
            STREAM_ERROR_WRITE('No stream matching '//trim(streamID)//' 
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        if ((.not. associated(stream_cursor % stream)) .or. (.not. strea
            STREAM_ERROR_WRITE('Stream '//trim(streamID)//' has not yet 
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        nullify(attValue_ptr)
        call MPAS_readStreamAtt(stream_cursor % stream, attName, attValu
        if (err_local /= MPAS_STREAM_NOERR) then
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
        else if (associated(attValue_ptr)) then
            attValue(1:min(size(attValue), size(attValue_ptr))) = attVal
            deallocate(attValue_ptr)
        end if

    end subroutine MPAS_stream_mgr_get_att_int1d!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_get_att_real
    !
    !> \brief Read a global real attribute from the file(s) associated w
    !> \details
    !>  See MPAS_stream_mgr_get_att_int() for details.
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_get_att_real(manager, streamID, attName, 

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_get_att_r

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        character (len=*), intent(in) :: attName
        real (kind=RKIND), intent(out) :: attValue
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        integer :: err_local

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_get_att()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        nullify(stream_cursor)
        if (.not. MPAS_stream_list_query(manager % streams, streamID, st
            STREAM_ERROR_WRITE('No stream matching '//trim(streamID)//' 
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        if ((.not. associated(stream_cursor % stream)) .or. (.not. strea
            STREAM_ERROR_WRITE('Stream '//trim(streamID)//' has not yet 
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        call MPAS_readStreamAtt(stream_cursor % stream, attName, attValu
        if (err_local /= MPAS_STREAM_NOERR) then
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
        end if

    end subroutine MPAS_stream_mgr_get_att_real!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_get_att_real1d
    !
    !> \brief Read a global 1-D real attribute from the file(s) associat
    !> \details
    !>  See MPAS_stream_mgr_get_att_int() for details.
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_get_att_real1d(manager, streamID, attName

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_get_att_r

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        character (len=*), intent(in) :: attName
        real (kind=RKIND), dimension(:), intent(out) :: attValue
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        real (kind=RKIND), dimension(:), pointer :: attValue_ptr
        integer :: err_local

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_get_att()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        nullify(stream_cursor)
        if (.not. MPAS_stream_list_query(manager % streams, streamID, st
            STREAM_ERROR_WRITE('No stream matching '//trim(streamID)//' 
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        if ((.not. associated(stream_cursor % stream)) .or. (.not. strea
            STREAM_ERROR_WRITE('Stream '//trim(streamID)//' has not yet 
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        nullify(attValue_ptr)
        call MPAS_readStreamAtt(stream_cursor % stream, attName, attValu
        if (err_local /= MPAS_STREAM_NOERR) then
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
        else if (associated(attValue_ptr)) then
            attValue(1:min(size(attValue), size(attValue_ptr))) = attVal
            deallocate(attValue_ptr)
        end if

    end subroutine MPAS_stream_mgr_get_att_real1d!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_get_att_char
    !
    !> \brief Read a global text attribute from the file(s) associated w
    !> \details
    !>  See MPAS_stream_mgr_get_att_int() for details.
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_get_att_char(manager, streamID, attName, 

        implicit none

        character (len=*), parameter :: sub = 'MPAS_stream_mgr_get_att_c

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in) :: streamID
        character (len=*), intent(in) :: attName
        character (len=*), intent(out) :: attValue
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        integer :: err_local

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_get_att()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        nullify(stream_cursor)
        if (.not. MPAS_stream_list_query(manager % streams, streamID, st
            STREAM_ERROR_WRITE('No stream matching '//trim(streamID)//' 
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        if ((.not. associated(stream_cursor % stream)) .or. (.not. strea
            STREAM_ERROR_WRITE('Stream '//trim(streamID)//' has not yet 
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
            return
        end if

        call MPAS_readStreamAtt(stream_cursor % stream, attName, attValu
        if (err_local /= MPAS_STREAM_NOERR) then
            if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
        end if

    end subroutine MPAS_stream_mgr_get_att_char!}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_write
    !
    !> \brief Write streams that are managed by an MPAS stream manager.
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  With no optional arguments, writes all streams whose alarms are 
    !>  The "streamID" argument optionally specifies a regular expressio
    !>  to be written; if no other optional arguments are given, the spe
    !>  stream is only written if any of its alarms are ringing.
    !>  The "timeLevel" argument optionally specifies, for fields with m
    !>  time levels, the time level from which fields should be written.
    !>  The "mgLevel" argument optionally specifies, for fields that exi
    !>  multiple grid levels, the grid level from which fields should be
    !>  The "forceWriteNow" argument optionally specifies that all strea
    !>  the stream specified by the "streamID" argument -- should be wri
    !>  the call regardless of whether any alarms associated with the st
    !>  are ringing. The "writeTime" argument optionally specifies a tim
    !>  to be used for expanding a filename template, when it is not pas
    !>  the current time of the streamManager's clock is used to expand 
    !>  templates.
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_write(manager, streamID, timeLevel, mgLev

        implicit none

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in), optional :: streamID
        integer, intent(in), optional :: timeLevel
        integer, intent(in), optional :: mgLevel
        logical, intent(in), optional :: forceWriteNow
        character (len=*), intent(in), optional :: writeTime
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        integer :: blockID
        integer :: local_timeLevel
        integer :: local_mgLevel
        logical :: local_forceWrite
        integer :: local_ierr
        type (MPAS_Time_type) :: local_writeTime
        integer :: temp_ierr
        integer :: threadNum
        logical :: wroteStreams

        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_write()')
        local_ierr = MPAS_STREAM_MGR_NOERR

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        !
        ! Use optional arguments or set defaults
        !
        if (present(timeLevel)) then
            local_timeLevel = timeLevel
        else
            local_timeLevel = 1
        end if

        if (present(mgLevel)) then
            local_mgLevel = mgLevel
        else
            local_mgLevel = 1
        end if

        if (present(forceWriteNow)) then
            local_forceWrite = forceWriteNow
        else
            local_forceWrite = .false.
        end if


        if ( present(writeTime) ) then
            call mpas_set_time(local_writeTime, dateTimeString=writeTime
        else
            local_writeTime = mpas_get_clock_time(manager % streamClock,
        end if

        ! This routine assumes global writes, so set blockID = -1
        blockID = -1

        if ( threadNum == 0 ) then
           !
           ! If a stream is specified, we process just that stream; othe
           !    process all streams
           !
           if (present(streamID)) then
               wroteStreams = .false.
               nullify(stream_cursor)
               do while (MPAS_stream_list_query(manager % streams, strea
                   STREAM_DEBUG_WRITE('-- Handling write of stream '//tr

                   ! Verify that the stream is an output stream
                   if (stream_cursor % direction == MPAS_STREAM_OUTPUT .
                       stream_cursor % direction == MPAS_STREAM_INPUT_OU

                      wroteStreams = .true.
                      stream_cursor % blockWrite = .false.
                      call write_stream(manager, stream_cursor, blockID,
                      stream_cursor % mostRecentAccessTime = local_write
                   end if
               end do

               if ( .not. wroteStreams ) then
                   STREAM_ERROR_WRITE('No output stream matching '//trim
                   if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                   return
               end if
           else
               nullify(stream_cursor)
               stream_cursor => manager % streams % head
               do while (associated(stream_cursor))
                   STREAM_DEBUG_WRITE('-- Handling write of stream '//tr

                   ! Verify that the stream is an output stream
                   if (stream_cursor % direction == MPAS_STREAM_OUTPUT .
                       stream_cursor % direction == MPAS_STREAM_INPUT_OU

                       stream_cursor % blockWrite = .false.
                       call write_stream(manager, stream_cursor, blockID
                       stream_cursor % mostRecentAccessTime = local_writ
                       if (temp_ierr /= MPAS_STREAM_MGR_NOERR) then
                           local_ierr = temp_ierr
                       end if

                   end if
                   stream_cursor => stream_cursor % next
               end do
           end if
        end if

        if (present(ierr)) ierr = local_ierr

    end subroutine MPAS_stream_mgr_write !}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_block_write
    !
    !> \brief Write streams that are managed by an MPAS stream manager, 
    !> \author Michael Duda, Doug Jacobsen
    !> \date   08/25/2016
    !> \details
    !>  This routine performs block writes of any streams requested with
    !>  MPAS stream manger. Block writes imply each processor should wri
    !>  their own file(s). Additionally, block writes disable global rei
    !>  before and after writing the stream.
    !>
    !>  With no optional arguments, writes all streams whose alarms are 
    !>  The "streamID" argument optionally specifies a regular expressio
    !>  to be written; if no other optional arguments are given, the spe
    !>  stream is only written if any of its alarms are ringing.
    !>  The "timeLevel" argument optionally specifies, for fields with m
    !>  time levels, the time level from which fields should be written.
    !>  The "mgLevel" argument optionally specifies, for fields that exi
    !>  multiple grid levels, the grid level from which fields should be
    !>  The "forceWriteNow" argument optionally specifies that all strea
    !>  the stream specified by the "streamID" argument -- should be wri
    !>  the call regardless of whether any alarms associated with the st
    !>  are ringing. The "writeTime" argument optionally specifies a tim
    !>  to be used for expanding a filename template, when it is not pas
    !>  the current time of the streamManager's clock is used to expand 
    !>  templates.
    !>
    !>  Swapping write types on a stream can cause unexpected behavior. 
    !>    - Writing a stream using the normal write routine, followed by
    !>          block write routine, and again by the normal write routi
    !>          data in the files prior to the last normal write to be l
    !>
    !>  Additionally, this routine is only valid for writing out a singl
    !>  at a time.  If the block write stream is required at multiple ti
    !>  levels, the filename template and filename intervals need to be 
    !>  give unique files for each record.
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_block_write(manager, writeBlock, streamID

        use mpas_dmpar, only : MPI_COMM_SELF

        implicit none

        type (MPAS_streamManager_type), intent(inout) :: manager
        type (block_type), intent(in) :: writeBlock
        character (len=*), intent(in), optional :: streamID
        integer, intent(in), optional :: timeLevel
        integer, intent(in), optional :: mgLevel
        logical, intent(in), optional :: forceWriteNow
        character (len=*), intent(in), optional :: writeTime
        integer, intent(out), optional :: ierr

        type (mpas_pool_type), pointer :: backupAllFields, backupAllStru

        type (MPAS_stream_list_type), pointer :: stream_cursor
        integer :: local_timeLevel
        integer :: local_mgLevel
        logical :: local_forceWrite
        integer :: local_ierr
        type (MPAS_Time_type) :: local_writeTime
        integer :: temp_ierr
        integer :: threadNum
        logical :: wroteStreams

        type (mpas_io_context_type), pointer :: debugContext, backupCont

        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_block_write()')
        local_ierr = MPAS_STREAM_MGR_NOERR

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR

        !
        ! Use optional arguments or set defaults
        !
        if (present(timeLevel)) then
            local_timeLevel = timeLevel
        else
            local_timeLevel = 1
        end if

        if (present(mgLevel)) then
            local_mgLevel = mgLevel
        else
            local_mgLevel = 1
        end if

        if (present(forceWriteNow)) then
            local_forceWrite = forceWriteNow
        else
            local_forceWrite = .false.
        end if


        if ( present(writeTime) ) then
            call mpas_set_time(local_writeTime, dateTimeString=writeTime
        else
            local_writeTime = mpas_get_clock_time(manager % streamClock,
        end if


        if ( threadNum == 0 ) then
           ! Setup the debugging ioContext
           allocate(debugContext)
           allocate(debugContext % dminfo)
           call mpas_dmpar_init(debugContext % dminfo, MPI_COMM_SELF)

           backupContext => manager % ioContext
           manager % ioContext => debugContext

           call mpas_io_init(debugContext, 1, 1)

           ! Setup the backup pools, and swap the manager's allFields / 
           backupAllFields => manager % allFields
           backupAllStructs => manager % allStructs
           manager % allFields => writeBlock % allFields
           manager % allStructs => writeBlock % allStructs

           !
           ! If a stream is specified, we process just that stream; othe
           !    process all streams
           !
           if (present(streamID)) then
               wroteStreams = .false.
               nullify(stream_cursor)
               do while (MPAS_stream_list_query(manager % streams, strea
                   STREAM_DEBUG_WRITE('-- Handling local write of stream

                   ! Verify that the stream is an output stream
                   if (stream_cursor % direction == MPAS_STREAM_OUTPUT .
                       stream_cursor % direction == MPAS_STREAM_INPUT_OU

                      wroteStreams = .true.
                      stream_cursor % blockWrite = .true.
                      call write_stream(manager, stream_cursor, writeBlo
                                        local_forceWrite, local_writeTim
                      stream_cursor % mostRecentAccessTime = local_write
                      stream_cursor % blockWrite = .false.
                      if ( associated(stream_cursor % stream) ) then
                         stream_cursor % valid = .false.
                         call MPAS_closeStream(stream_cursor % stream, i
                         deallocate(stream_cursor % stream)
                      end if
                   end if
               end do

               if ( .not. wroteStreams ) then
                   STREAM_ERROR_WRITE('No output stream matching '//trim
                   if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                   return
               end if
           else
               nullify(stream_cursor)
               stream_cursor => manager % streams % head
               do while (associated(stream_cursor))
                   STREAM_DEBUG_WRITE('-- Handling local write of stream

                   ! Verify that the stream is an output stream
                   if (stream_cursor % direction == MPAS_STREAM_OUTPUT .
                       stream_cursor % direction == MPAS_STREAM_INPUT_OU

                       stream_cursor % blockWrite = .true.
                       call write_stream(manager, stream_cursor, writeBl
                                         local_forceWrite, local_writeTi
                       stream_cursor % mostRecentAccessTime = local_writ
                       stream_cursor % blockWrite = .false.
                       if ( associated(stream_cursor % stream) ) then
                          stream_cursor % valid = .false.
                          call MPAS_closeStream(stream_cursor % stream, 
                          deallocate(stream_cursor % stream)
                       end if
                       if (temp_ierr /= MPAS_STREAM_MGR_NOERR) then
                           local_ierr = temp_ierr
                       end if

                   end if
                   stream_cursor => stream_cursor % next
               end do
           end if
           ! Swap the allFields / allStructs back to the backups.
           manager % allFields => backupAllFields
           manager % allStructs => backupAllStructs

           ! Destroy the IO context, and dminfo that was created
           call MPAS_io_finalize(debugContext, .true.)

           manager % ioContext => backupContext

           call mpas_dmpar_finalize(debugContext % dminfo)

           deallocate(debugContext % dminfo)
           deallocate(debugContext)
        end if

        call mpas_threading_barrier()

        if (present(ierr)) ierr = local_ierr

    end subroutine MPAS_stream_mgr_block_write !}}}


    !-------------------------------------------------------------------
    !  routine write_stream
    !
    !> \brief Handle the writing of a stream pointed to by the stream li
    !> \author Michael Duda
    !> \date   2 September 2014
    !> \details
    !>  Private subroutine to handle the details of actually writing a s
    !
    !-------------------------------------------------------------------
    subroutine write_stream(manager, stream, blockID, timeLevel, mgLevel

        use mpas_dmpar, only : IO_NODE

        implicit none

        type (MPAS_streamManager_type), intent(inout) :: manager
        type (MPAS_stream_list_type), intent(inout) :: stream
        integer, intent(in) :: blockID
        integer, intent(in) :: timeLevel
        integer, intent(in) :: mgLevel
        logical, intent(in) :: forceWriteNow
        type (MPAS_Time_type), intent(in) :: writeTime
        integer, intent(out) :: ierr

        type (MPAS_stream_list_type), pointer :: alarm_cursor
        type (MPAS_Time_type) :: ref_time
        type (MPAS_TimeInterval_type) :: temp_interval
        type (MPAS_TimeInterval_type) :: filename_interval
        character (len=StrKIND) :: now_string, time_string
        character (len=StrKIND) :: temp_filename, actualWhen
        character (len=StrKIND) :: err_string
        logical :: ringing_alarm, recordSeek, swapRecords
        logical :: useMissingValMask
        logical :: clobberRecords, clobberFiles, truncateFiles
        integer :: maxRecords, tempRecord
        integer :: local_ierr, threadNum

        threadNum = mpas_threading_get_thread_num()

        ierr = MPAS_STREAM_MGR_NOERR
        if ( threadNum == 0 ) then
           swapRecords = .false.

           !
           ! Check whether this stream is active
           !
           if (.not. stream % active_stream) then
               STREAM_DEBUG_WRITE('-- Stream '//trim(stream % name)//' i
               return
           end if

           !
           ! Check whether all packages for this stream are inactive
           ! Note: if the stream has no packages, it is assumed to be ac
           !
           if (.not. stream_active_pkg_check(stream)) then
               STREAM_DEBUG_WRITE('-- Stream '//trim(stream % name)//' h
               return
           end if

           !
           ! Check whether any of the output alarms for the stream are r
           !
           ringing_alarm = .false.
           alarm_cursor => stream % alarmList_out % head
           do while (associated(alarm_cursor))
               if (mpas_is_alarm_ringing(manager % streamClock, alarm_cu
                   ringing_alarm = .true.
                   exit
               end if
               alarm_cursor => alarm_cursor % next
           end do

           if ((.not. ringing_alarm) .and. (.not. forceWriteNow)) then
               return
           end if

           !
           ! Work out file clobbering options
           !
           if (stream % clobber_mode == MPAS_STREAM_CLOBBER_OVERWRITE) t
               clobberRecords = .true.
           else
               clobberRecords = .false.
           end if

           if (stream % clobber_mode == MPAS_STREAM_CLOBBER_OVERWRITE .o
               stream % clobber_mode == MPAS_STREAM_CLOBBER_TRUNCATE .or
               stream % clobber_mode == MPAS_STREAM_CLOBBER_APPEND) then
               clobberFiles = .true.
           else
               clobberFiles = .false.
           end if

           if (stream % clobber_mode == MPAS_STREAM_CLOBBER_TRUNCATE) th
               truncateFiles = .true.
           else
               truncateFiles = .false.
           end if

           useMissingValMask = stream % useMissingValMask

           !
           ! If the stream is not valid, assume that we have not yet wri
           ! stream, in which case we create the stream from scratch
           !
           if (.not. stream % valid) then
               if ( stream % filename_interval /= 'none' ) then
                   call mpas_set_timeInterval(filename_interval, timeStr
                   call mpas_build_stream_filename(stream % referenceTim
               else
                   call mpas_get_time(stream % referenceTime, dateTimeSt
                   call mpas_expand_string(time_string, blockID, stream 
               end if

               stream % nRecords = 1

               recordSeek = .false.
               ! Based on clobber_mode, determine if it matters if the f
               if ( stream % clobber_mode == MPAS_STREAM_CLOBBER_OVERWRI
                   STREAM_DEBUG_WRITE(' -- Cobber mode is overwrite or a

                   ! Check if the file exists
                   if (manager % ioContext % dminfo % my_proc_id == IO_N
                       inquire(file=trim(stream % filename), exist=recor
                   end if
                   call mpas_dmpar_bcast_logical(manager % ioContext % d
               end if

               !
               ! Build stream from pools of fields and attributes
               !
               allocate(stream % stream)
               call MPAS_createStream(stream % stream, manager % ioConte
                                      precision=stream % precision, clob
                                      clobberFiles=clobberFiles, truncat
               stream % stream % blockWrite = stream % blockWrite
               if (local_ierr /= MPAS_STREAM_NOERR) then
                   if (local_ierr == MPAS_STREAM_CLOBBER_FILE) then
                       !
                       ! We should have only reached this point if clobb
                       !
                       write(err_string,'(a)') 'Writing to stream '''//t
                                               trim(stream % filename)//
                       STREAM_ERROR_WRITE(trim(err_string))
                       write(err_string,'(a)') '    but clobber_mode is 
                       STREAM_ERROR_WRITE(trim(err_string))
                       ierr = MPAS_STREAM_MGR_ERR_CLOBBER_FILE
                   else
                       ierr = MPAS_STREAM_MGR_ERROR
                   end if
                   return
               end if

               ! File exists on disk, prior to creating stream. Need to 
               if ( recordSeek ) then
                   STREAM_DEBUG_WRITE(' -- File exists on disk: ' // tri
                   call mpas_get_time(writeTime, dateTimeString=now_stri

                   ! Look for exact record (in the case of overwriting)
                   ! This also gets the number of records in the file.
                   stream % nRecords = MPAS_seekStream(stream % stream, 
                   STREAM_DEBUG_WRITE(' -- Seeked record is: $i with cur

                   if ( stream % nRecords == 0 ) then
                       ! If we didn't find an exact time, set record to 
                       ! This might result in non-monotonic timestamps i
                       stream % nRecords = maxRecords + 1
                       STREAM_DEBUG_WRITE(' -- No exact time match found
                       STREAM_DEBUG_WRITE(' -- Setting record to: $i' CO
                   end if
               end if

               call build_stream(stream, MPAS_STREAM_OUTPUT, manager % a
               if (local_ierr /= MPAS_STREAM_NOERR) then
                   ierr = MPAS_STREAM_MGR_ERROR
                   return
               end if
               stream % timeLevel = timeLevel

               stream % valid = .true.
           else
               if ( stream % filename_interval /= 'none' ) then
                   call mpas_set_timeInterval(filename_interval, timeStr
                   call mpas_build_stream_filename(stream % referenceTim
               else
                   call mpas_get_time(stream % referenceTime, dateTimeSt
                   call mpas_expand_string(time_string, blockID, stream 
               end if

               if (temp_filename /= stream % filename) then

                   stream % filename = temp_filename

                   !
                   ! Close existing stream
                   !
                   call MPAS_closeStream(stream % stream, ierr=local_ier
                   if (local_ierr /= MPAS_STREAM_NOERR) then
                       ierr = MPAS_STREAM_MGR_ERROR
                       return
                   end if

                   recordSeek = .false.
                   ! Based on clobber_mode, determine if it matters if t
                   if ( stream % clobber_mode == MPAS_STREAM_CLOBBER_OVE
                       STREAM_DEBUG_WRITE(' -- Cobber mode is overwrite 

                       ! Check if the file exists
                       if (manager % ioContext % dminfo % my_proc_id == 
                           inquire(file=trim(stream % filename), exist=r
                       end if
                       call mpas_dmpar_bcast_logical(manager % ioContext
                   end if

                   stream % nRecords = 1

                   !
                   ! Build new stream from pools of fields and attribute
                   !
                   call MPAS_createStream(stream % stream, manager % ioC
                                          precision=stream % precision, 
                                          clobberFiles=clobberFiles, tru
                   stream % stream % blockWrite = stream % blockWrite
                   if (local_ierr /= MPAS_STREAM_NOERR) then
                       if (local_ierr == MPAS_STREAM_CLOBBER_FILE) then
                           !
                           ! We should have only reached this point if c
                           !
                           write(err_string,'(a)') 'Writing to stream ''
                                                   trim(stream % filenam
                           STREAM_ERROR_WRITE(trim(err_string))
                           write(err_string,'(a)') '    but clobber_mode
                           STREAM_ERROR_WRITE(trim(err_string))
                           ierr = MPAS_STREAM_MGR_ERR_CLOBBER_FILE
                       else
                           ierr = MPAS_STREAM_MGR_ERROR
                       end if
                       stream % valid = .false.
                       return
                   end if

                   ! File exists on disk, prior to creating stream. Need
                   if ( recordSeek ) then
                       STREAM_DEBUG_WRITE(' -- File exists on disk: ' //
                       call mpas_get_time(writeTime, dateTimeString=now_

                       ! Look for exact record (in the case of overwriti
                       ! This also gets the number of records in the fil
                       stream % nRecords = MPAS_seekStream(stream % stre
                       STREAM_DEBUG_WRITE(' -- Seeked record is: $i with

                       if ( stream % nRecords == 0 ) then
                           ! If we didn't find an exact time, set record
                           ! This might result in non-monotonic timestam
                           stream % nRecords = maxRecords + 1
                           STREAM_DEBUG_WRITE(' -- No exact time match f
                           STREAM_DEBUG_WRITE(' -- Setting record to: $i
                       end if
                   end if

                   call build_stream(stream, MPAS_STREAM_OUTPUT, manager
                   if (local_ierr /= MPAS_STREAM_NOERR) then
                       ierr = MPAS_STREAM_MGR_ERROR
                       return
                   end if
                   stream % timeLevel = timeLevel
               else
                   stream % nRecords = stream % nRecords + 1
                   if ( stream % clobber_mode == MPAS_STREAM_CLOBBER_OVE
                       call mpas_get_time(writeTime, dateTimeString=now_

                       ! Look for exact record (in the case of overwriti
                       ! This also gets the number of records in the fil
                       tempRecord = MPAS_seekStream(stream % stream, now
                       STREAM_DEBUG_WRITE(' -- Seeked record is: $i with

                       if ( tempRecord /= 0 .and. stream % nRecords < ma
                           ! If we found an exact result
                           ! This might result in non-monotonic timestam
                           swapRecords = .true.
                           maxRecords = stream % nRecords
                           stream % nRecords = tempRecord
                           tempRecord = maxRecords
                           STREAM_DEBUG_WRITE(' -- Exact time match foun
                           STREAM_DEBUG_WRITE(' -- Setting record to: $i
                       else if ( tempRecord == 0 .and. stream % nRecords
                           ! If we didn't find an exact time, set record
                           ! This might result in non-monotonic timestam
                           stream % nRecords = maxRecords + 1
                           STREAM_DEBUG_WRITE(' -- No exact time match f
                           STREAM_DEBUG_WRITE(' -- Setting record to: $i
                       end if
                   end if
               end if
           end if

           if (timeLevel /= stream % timeLevel) then

               call update_stream(stream, manager % allFields, timeLevel
               if (local_ierr /= MPAS_STREAM_NOERR) then
                   ierr = MPAS_STREAM_MGR_ERROR
                   return
               end if
               stream % timeLevel = timeLevel
           end if

           !
           ! For any connectivity arrays in the stream, temporarily conv
           ! unless this stream is using blockWrite
           !
           if ( .not. stream % blockWrite ) then
              STREAM_DEBUG_WRITE(' -- Prewrite reindex for stream ' // t
              call prewrite_reindex(manager % allFields, stream % field_
           end if

           !
           ! Write the stream
           !
           STREAM_DEBUG_WRITE(' -- Writing stream ' // trim(stream % nam
           call MPAS_writeStream(stream % stream, stream % nRecords, &
                                 useMissingValMask, ierr=local_ierr)

           !
           ! Regardless of the error code from MPAS_writeStream, we need
           ! unless this stream is using blockWrite
           !
           if ( .not. stream % blockWrite ) then
              STREAM_DEBUG_WRITE(' -- Postwrite reindex for stream ' // 
              call postwrite_reindex(manager % allFields, stream % field
           end if

           if (local_ierr /= MPAS_STREAM_NOERR) then
               if (local_ierr == MPAS_STREAM_CLOBBER_RECORD) then
                   !
                   ! We should have only reached this point if clobber_m
                   !
                   write(err_string,'(a,i4,a)') 'Writing to stream '''//
                                                stream % nRecords, ' in 
                   STREAM_WARNING_WRITE(trim(err_string))
                   write(err_string,'(a)') '    but clobber_mode is set 
                   STREAM_WARNING_WRITE(trim(err_string))
               else
                   ierr = MPAS_STREAM_MGR_ERROR
               end if

               if ( swapRecords ) then
                   stream % nRecords = tempRecord
               end if
               return
           end if

           if ( swapRecords ) then
               stream % nRecords = tempRecord
           end if
        end if

    end subroutine write_stream !}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_read
    !
    !> \brief Read streams that are managed by an MPAS stream manager.
    !> \author Michael Duda, Doug Jacobsen
    !> \date   13 June 2014
    !> \details
    !>  With no optional arguments, reads all streams whose alarms are r
    !>  The "streamID" argument optionally specifies a regular expressio
    !>  to be read; if no other optional arguments are given, the specif
    !>  is only read if any of its alarms are ringing.
    !>  The "timeLevel" argument optionally specifies, for fields with m
    !>  time levels, the time level into which fields should be read.
    !>  The "mgLevel" argument optionally specifies, for fields that exi
    !>  multiple grid levels, the grid level into which fields should be
    !>  The "when" argument optionally specifies the timestamp from whic
    !>  are to be read.
    !>  The "whence" argument optionally specifies the method for determ
    !>  the timestamp to read from in case an exact match is not found f
    !>  read timestamp, which is the current time unless the optional "w
    !>  argument is given; possible values are MPAS_STREAM_EXACT_TIME,
    !>  MPAS_STREAM_NEAREST, MPAS_STREAM_LATEST_BEFORE,
    !>  MPAS_STREAM_LATEST_STRICTLY_BEFORE, MPAS_STREAM_EARLIEST_AFTER, 
    !>  MPAS_STREAM_EARLIEST_STRICTLY_AFTER.
    !>  The optional output argument "saveActualWhen" will save the actu
    !>  from a stream in case an exact match for the "when" time is not 
    !>  and a nearby time is selected using the "whence" argument.  This
    !>  is stored in the streams "mostRecentAccessTime" attribute.
    !>  An error will occur if saveActualWhen==.true. for a stream that 
    !>  include the xtime variable.  That is why saveActualWhen is an op
    !>  argument that defaults to .false.  Thus, it is the responsibilit
    !>  calling code to include saveActualWhen for calls to MPAS_stream_
    !>  that require saving of the actualWhen time.  Attempts to use i/o
    !>  codes to ignore streams without xtime were found to be unreliabl
    !>  pervasive occurrence of the generic MPAS_IO_ERR_PIO error.
    !>  The optional output argument "readInputOutputStreams" provides t
    !>  to include or exclude streams with the INPUT_OUTPUT direction.  
    !>  be situations where it is desired to only read strictly directio
    !>  streams.  The default value is .true. for backwards compatibilit
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_read(manager, streamID, timeLevel, mgLeve

        implicit none

        type (MPAS_streamManager_type), intent(inout) :: manager
        character (len=*), intent(in), optional :: streamID
        integer, intent(in), optional :: timeLevel
        integer, intent(in), optional :: mgLevel
        logical, intent(in), optional :: rightNow
        character (len=*), intent(in), optional :: when
        integer, intent(in), optional :: whence
        logical, intent(in), optional :: saveActualWhen
        logical, intent(in), optional :: readInputOutputStreams
        integer, intent(out), optional :: ierr

        type (MPAS_stream_list_type), pointer :: stream_cursor
        integer :: local_timeLevel
        integer :: local_mgLevel
        logical :: local_rightNow
        character (len=StrKIND) :: local_when
        integer :: local_whence
        integer :: local_ierr
        integer :: temp_ierr
        type (MPAS_Time_type) :: now_time
        character (len=StrKIND) :: actualWhen_local
        logical :: local_saveActualWhen
        logical :: local_readInputOutputStreams
        type (MPAS_Time_type) :: actualWhen_time
        integer :: threadNum
        logical :: readStreams

        threadNum = mpas_threading_get_thread_num()

        STREAM_DEBUG_WRITE('-- Called MPAS_stream_mgr_read()')

        if (present(ierr)) ierr = MPAS_STREAM_MGR_NOERR
        write(actualWhen_local,'(a)') 'UNKNOWN'

        !
        ! Use optional arguments or set defaults
        !
        if (present(timeLevel)) then
            local_timeLevel = timeLevel
        else
            local_timeLevel = 1
        end if

        if (present(mgLevel)) then
            local_mgLevel = mgLevel
        else
            local_mgLevel = 1
        end if

        if (present(rightNow)) then
            local_rightNow = rightNow
        else
            local_rightNow = .false.
        end if

        if (present(when)) then
            local_when = when
        else
            now_time = mpas_get_clock_time(manager % streamClock, MPAS_N
            call mpas_get_time(now_time, dateTimeString=local_when)
        end if

        if (present(whence)) then
            local_whence = whence
        else
            local_whence = MPAS_STREAM_EXACT_TIME
        end if

        if (present(saveActualWhen)) then
            local_saveActualWhen = saveActualWhen
        else
            local_saveActualWhen = .false.
        end if

        if (present(readInputOutputStreams)) then
            local_readInputOutputStreams = readInputOutputStreams
        else
            local_readInputOutputStreams = .true.
        end if

        if ( threadNum == 0 ) then
           !
           ! If a stream is specified, we process just that stream; othe
           !    process all streams
           !
           if (present(streamID)) then
               readStreams = .false.
               nullify(stream_cursor)
               do while (MPAS_stream_list_query(manager % streams, strea
                   STREAM_DEBUG_WRITE('-- Handling read of stream '//tri

                   ! Verify that the stream is an input stream
                   if (local_readInputOutputStreams) then
                      if (stream_cursor % direction == MPAS_STREAM_INPUT
                         readStreams = .true.
                      endif
                   else
                      if (stream_cursor % direction == MPAS_STREAM_INPUT
                         readStreams = .true.
                      endif
                   endif

                   if (readStreams) then
                      if (local_saveActualWhen) then
                         call read_stream(manager, stream_cursor, local_
                                       local_whence, actualWhen_local, l
                         if (trim(actualWhen_local) /= 'UNKNOWN') then
                            ! Only set mostRecentAccessTime if the strea
                            call mpas_set_time(actualWhen_time, dateTime
                            stream_cursor % mostRecentAccessTime = actua
                         endif
                      else
                         call read_stream(manager, stream_cursor, local_
                                       local_whence, ierr=local_ierr)
                      endif
                   end if
               end do

               if ( .not. readStreams ) then
                   STREAM_ERROR_WRITE('No input stream matching '//trim(
                   if (.not. local_readInputOutputStreams) then
                      STREAM_ERROR_WRITE('This may be because requested 
                      STREAM_ERROR_WRITE(' strictly INPUT direction were
                   endif
                   if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
                   return
               end if
           else  ! try to read any stream of input direction
               nullify(stream_cursor)
               stream_cursor => manager % streams % head
               do while (associated(stream_cursor))
                   STREAM_DEBUG_WRITE('-- Handling read of stream '//tri

                   ! Determine if we should attempt this stream
                   readStreams = .false.
                   if (local_readInputOutputStreams) then
                      if (stream_cursor % direction == MPAS_STREAM_INPUT
                         readStreams = .true.
                      endif
                   else
                      if (stream_cursor % direction == MPAS_STREAM_INPUT
                         readStreams = .true.
                      endif
                   endif

                   ! Verify that the stream is an input stream
                   if (readStreams) then
                       !
                       ! What should be the meaning of actualWhen if we 
                       !
                       if (local_saveActualWhen) then
                          call read_stream(manager, stream_cursor, local
                                        local_when, local_whence, actual
                          if (trim(actualWhen_local) /= 'UNKNOWN') then
                             ! Only set mostRecentAccessTime if the stre
                             call mpas_set_time(actualWhen_time, dateTim
                             stream_cursor % mostRecentAccessTime = actu
                          endif
                       else
                          call read_stream(manager, stream_cursor, local
                                        local_when, local_whence, ierr=t
                       endif
                       if (temp_ierr /= MPAS_STREAM_MGR_NOERR) then
                           local_ierr = MPAS_STREAM_MGR_ERROR
                       end if
                   end if

                   stream_cursor => stream_cursor % next
               end do
           end if
        end if

        if (present(ierr)) ierr = local_ierr

    end subroutine MPAS_stream_mgr_read !}}}


    !-------------------------------------------------------------------
    !  routine read_stream
    !
    !> \brief Handle the reading of a stream pointed to by the stream li
    !> \author Michael Duda, Doug Jacobsen
    !> \date   4 September 2014
    !> \details
    !>  Private subroutine to handle the details of actually reading a s
    !
    !-------------------------------------------------------------------
    subroutine read_stream(manager, stream, timeLevel, mgLevel, forceRea

        use mpas_dmpar, only : IO_NODE

        implicit none

        type (MPAS_streamManager_type), intent(inout) :: manager
        type (MPAS_stream_list_type), intent(inout) :: stream
        integer, intent(in) :: timeLevel
        integer, intent(in) :: mgLevel
        logical, intent(in) :: forceReadNow
        character (len=*), intent(in) :: when
        integer, intent(in) :: whence
        character (len=*), intent(out), optional :: actualWhen
        integer, intent(out) :: ierr

        integer :: blockID_local
        character (len=StrKIND) :: err_string

        type (MPAS_stream_list_type), pointer :: alarm_cursor
        type (MPAS_Time_type) :: now_time, ref_time, temp_time
        type (MPAS_TimeInterval_type) :: temp_interval
        type (MPAS_TimeInterval_type) :: filename_interval
        character (len=StrKIND) :: temp_filename
        character (len=StrKIND) :: temp_actualWhen
        logical :: ringing_alarm
        integer :: temp_maxRecords
        integer :: local_ierr

        type (MPAS_Time_Type) :: currentTime, filenameTime
        type (MPAS_TimeInterval_Type) :: filenameInterval
        type (MPAS_Time_Type) :: whenTime, firstTime, secondTime
        type (MPAS_TimeInterval_Type) :: firstDiff, secondDiff

        type (MPAS_Stream_type) :: testStream
        character (len=StrKIND) :: test_when
        character (len=StrKIND) :: test_filename
        character (len=StrKIND) :: test_actualWhen
        integer :: test_record, test_maxRecords
        logical :: retestFile, rebuildStream
        integer :: threadNum

        threadNum = mpas_threading_get_thread_num()

        ! For now, reading only supports global reads.
        ! In the future, if reading is supposed to support local reads a
        ! blockID can become an input argument and then blockID_local ca
        ! set to blockID
        blockID_local = -1

        ierr = MPAS_STREAM_MGR_NOERR

        if ( threadNum == 0 ) then
           rebuildStream = .false.

           !
           ! Check whether this stream is active
           !
           if (.not. stream % active_stream) then
               STREAM_DEBUG_WRITE('-- Stream '//trim(stream % name)//' i
               return
           end if

           !
           ! Check whether all packages for this stream are inactive
           ! Note: if the stream has no packages, it is assumed to be ac
           !
           if (.not. stream_active_pkg_check(stream)) then
               STREAM_DEBUG_WRITE('-- Stream '//trim(stream % name)//' h
               return
           end if

           !
           ! Check whether any of the input alarms for the stream are ri
           !
           ringing_alarm = .false.
           alarm_cursor => stream % alarmList_in % head
           do while (associated(alarm_cursor))
               if (mpas_is_alarm_ringing(manager % streamClock, alarm_cu
                   ringing_alarm = .true.
                   exit
               end if
               alarm_cursor => alarm_cursor % next
           end do

           if ((.not. ringing_alarm) .and. (.not. forceReadNow)) then
               return
           end if

           !
           ! First we need to build the filename for the current read ti
           !
           if ( stream % filename_interval /= 'none' ) then
               call mpas_set_time(now_time, dateTimeString=when, ierr=lo
               call mpas_set_timeInterval(filename_interval, timeString=

               call mpas_build_stream_filename(stream % referenceTime, n
           else
               call mpas_expand_string(when, blockID_local, stream % fil
           end if

           STREAM_DEBUG_WRITE(' -- Stream filename is: ' // trim(temp_fi

           !
           ! If the stream is not valid, assume that we have not yet wri
           ! stream, in which case we create the stream from scratch
           !
           if (.not. stream % valid) then
               stream % filename = temp_filename

               !
               ! Build stream from pools of fields and attributes
               !
               allocate(stream % stream)
               call MPAS_createStream(stream % stream, manager % ioConte
                                      precision=stream % precision, ierr
               if (local_ierr /= MPAS_STREAM_NOERR) then
                   if (local_ierr == MPAS_IO_ERR_NOEXIST_READ) then
                       write(err_string,'(a)') 'Stream '''//trim(stream 
                       STREAM_ERROR_WRITE(trim(err_string))
                       ierr = MPAS_STREAM_MGR_ERROR
                   else
                       ierr = MPAS_STREAM_MGR_ERROR
                   end if
                   return
               end if

               call build_stream(stream, MPAS_STREAM_INPUT, manager % al
               if (local_ierr /= MPAS_STREAM_NOERR) then
                   ierr = MPAS_STREAM_MGR_ERROR
                   return
               end if
               stream % timeLevel = timeLevel

               stream % valid = .true.
           else if (temp_filename /= stream % filename) then
              STREAM_DEBUG_WRITE('-- Changing filename from '//trim(stre

              stream % filename = temp_filename

              !
              ! Close existing stream
              !
              call MPAS_closeStream(stream % stream, ierr=local_ierr)
              if (local_ierr /= MPAS_STREAM_NOERR) then
                  ierr = MPAS_STREAM_MGR_ERROR
                  return
              end if

              !
              ! Build new stream from pools of fields and attributes
              !
              call MPAS_createStream(stream % stream, manager % ioContex
              if (local_ierr /= MPAS_STREAM_NOERR) then
                  if (local_ierr == MPAS_IO_ERR_NOEXIST_READ) then
                      write(err_string,'(a)') 'Stream '''//trim(stream %
                      STREAM_ERROR_WRITE(trim(err_string))
                      ierr = MPAS_STREAM_MGR_ERROR
                  else
                      ierr = MPAS_STREAM_MGR_ERROR
                  end if
                  return
              end if

              call build_stream(stream, MPAS_STREAM_INPUT, manager % all
              if (local_ierr /= MPAS_STREAM_NOERR) then
                  ierr = MPAS_STREAM_MGR_ERROR
                  return
              end if
              stream % timeLevel = timeLevel
           end if

           STREAM_DEBUG_WRITE(' Seeking time of ' // trim(when))

           !
           ! With multiple times per file, we need to get the record num
           !
           stream % nRecords = MPAS_seekStream(stream % stream, when, wh

           if ( stream % nRecords == 0 .and. temp_maxRecords == 0 ) then
               stream % nRecords = 1
               STREAM_WARNING_WRITE('File ' // trim(stream % filename) /
           else if (stream % nRecords /= 0) then
               STREAM_DEBUG_WRITE('   Seeked record is: $i out of $i wit
           else if (temp_maxRecords /= 0 .and. whence == MPAS_STREAM_EXA
               STREAM_ERROR_WRITE('File ' // trim(stream % filename) // 
               ierr = MPAS_STREAM_MGR_ERROR
               return
           end if

           retestFile = .false.
           if ( trim(stream % filename_interval) /= 'none' .and. whence 
              currentTime = mpas_get_clock_time(manager % streamClock, M
              call mpas_set_timeInterval(filenameInterval, timeString=st

              ! Need to handle the case where the time requested was not
              !
              ! Things that need to be handled here are when we're at th
              ! or end of a file and we're looking for the next or previ
              ! record.
              !
              ! Currently this only checks one file each direction (forw
              ! backward). It will fail finding a file more than one int
              ! from when.
              if ( stream % nRecords == 0) then
                 if ( ( whence == MPAS_STREAM_LATEST_BEFORE .and. temp_a
                    ! Subtract filename_interval from when, build new fi
                    ! check for a time latest before in that file.
                    filenameTime = currentTime - filenameInterval
                    retestFile = .true.
                    STREAM_DEBUG_WRITE(' Retest latest before...')
                 else if ( ( whence == MPAS_STREAM_EARLIEST_AFTER .and. 
                    ! Add filename_interval from when, build new filenam
                    ! check for a time latest before in that file.
                    filenameTime = currentTime + filenameInterval
                    retestFile = .true.
                    STREAM_DEBUG_WRITE(' Retest earliest after...')
                 end if
              else
                 ! If time was found, and we were looking for nearest ne
                 !
                 ! This only needs to be checked if we found the first o
                 if ( whence == MPAS_STREAM_NEAREST ) then
                    if ( stream % nRecords == 1 .and. stream % nRecords 
                        call mpas_set_time(temp_time, dateTimeString=tem

                        ! If an exact time was found, read that one, and
                        if ( currentTime == temp_time ) then
                           retestFile = .false.

                        ! If current time is before the time that was re
                        else if ( currentTime < temp_time ) then
                           filenameTime = currentTime - filenameInterval
                           retestFile = .true.
                           STREAM_DEBUG_WRITE('Retest nearest prev file'

                        ! If current time is before the time that was re
                        else if ( currentTime > temp_time ) then
                           filenameTime = currentTime + filenameInterval
                           retestFile = .true.
                           STREAM_DEBUG_WRITE('Retest nearest next file'
                        end if
                    else if ( stream % nRecords == 1 ) then
                        ! Subtract filename_interval from when, build ne
                        ! Compare the two, and keep the one closest to w
                        filenameTime = currentTime - filenameInterval
                        retestFile = .true.
                        STREAM_DEBUG_WRITE('Retest nearest beginning')
                    else if ( stream % nRecords == temp_maxRecords ) the
                        ! Add filename_interval from when, build new fil
                        ! Compare the two, and keep the one closest to w
                        filenameTime = currentTime + filenameInterval
                        retestFile = .true.
                        STREAM_DEBUG_WRITE('Retest nearest end')
                    end if
                 end if
              end if
           end if

           if ( retestFile ) then
              STREAM_DEBUG_WRITE(' --- Retesting file... ')
              call mpas_get_time(filenameTime, dateTimeString=test_when)

              call mpas_set_timeInterval(filename_interval, timeString=s

              call mpas_build_stream_filename(stream % referenceTime, fi

              STREAM_DEBUG_WRITE(' --- Retesting filename is ' // trim(t

              if (manager % ioContext % dminfo % my_proc_id == IO_NODE) 
                 inquire(file=trim(test_filename), exist=retestFile)
              end if
              call mpas_dmpar_bcast_logical(manager % ioContext % dminfo

              ! If file exists, the testing stream needs to be built.
              if ( retestFile ) then
                  call mpas_createStream(testStream, manager % ioContext
              else
                  STREAM_DEBUG_WRITE(' Filename: ' // trim(test_filename
                  ierr = MPAS_STREAM_MGR_ERROR
                  return
              end if
           end if

           ! Only continue testing file it if was found.
           if ( retestFile ) then
              test_record = MPAS_seekStream(testStream, when, whence, te

              STREAM_DEBUG_WRITE(' -- Test record is $i out of $i with a

              if ( test_record /= 0 ) then
                 if ( whence == MPAS_STREAM_NEAREST ) then
                     call mpas_set_time(whenTime, dateTimeString=when)
                     call mpas_set_time(firstTime, dateTimeString=temp_a
                     call mpas_set_time(secondTime, dateTimeString=test_

                     ! Build first diff
                     if ( firstTime > whenTime ) then
                        firstDiff = firstTime - whenTime
                     else
                        firstDiff = whenTime - firstTime
                     end if

                     ! Build second diff
                     if ( secondTime > whenTime ) then
                        secondDiff = secondTime - whenTime
                     else
                        secondDiff = whenTime - secondTime
                     end if

                     ! Compare first and second diff, keeping the closes
                     ! Only need to rebuild stream if the second* ones a
                     if ( secondDiff == firstDiff ) then

                        ! If times are equidistance, take the later of t
                        if ( firstTime > secondTime ) then
                           rebuildStream = .false.
                        else
                           rebuildStream = .true.
                        end if
                     else if ( secondDiff < firstDiff ) then
                        rebuildStream = .true.
                        STREAM_DEBUG_WRITE(' --- New time is closer than
                     else
                        STREAM_DEBUG_WRITE(' --- Old time is closer than
                     end if
                 else if ( stream % nRecords == 0 ) then
                     rebuildStream = .true.
                 end if
              else
                  rebuildStream = .false.
              end if
              call MPAS_closeStream(testStream, ierr=local_ierr)
           end if

           ! Rebuild stream if we need to, because a different file has 
           if ( rebuildStream ) then
              STREAM_DEBUG_WRITE(' --- rebuilding stream...')
              stream % filename = test_filename

              !
              ! Close existing stream
              !
              call MPAS_closeStream(stream % stream, ierr=local_ierr)
              if (local_ierr /= MPAS_STREAM_NOERR) then
                  ierr = MPAS_STREAM_MGR_ERROR
                  return
              end if

              !
              ! Build new stream from pools of fields and attributes
              !
              call MPAS_createStream(stream % stream, manager % ioContex
              if (local_ierr /= MPAS_STREAM_NOERR) then
                  ierr = MPAS_STREAM_MGR_ERROR
                  return
              end if

              call build_stream(stream, MPAS_STREAM_INPUT, manager % all
              if (local_ierr /= MPAS_STREAM_NOERR) then
                  ierr = MPAS_STREAM_MGR_ERROR
                  return
              end if
              stream % timeLevel = timeLevel

              ! Set record number based on test_record from the read we 
              stream % nRecords = test_record
           end if

           if (timeLevel /= stream % timeLevel) then

               call update_stream(stream, manager % allFields, timeLevel
               if (local_ierr /= MPAS_STREAM_NOERR) then
                   ierr = MPAS_STREAM_MGR_ERROR
                   return
               end if
               stream % timeLevel = timeLevel
           end if

           !
           ! Read the stream
           !
           call MPAS_readStream(stream % stream, stream % nRecords, ierr
           if (local_ierr /= MPAS_STREAM_NOERR) then
               ierr = MPAS_STREAM_MGR_ERROR
               return
           end if

           if (present(actualWhen)) then
               call MPAS_streamTime(stream % stream, stream % nRecords, 
               if (local_ierr /= MPAS_STREAM_NOERR) then
!
! TODO: Add debug prints for all error conditions
!
                   ierr = MPAS_STREAM_MGR_ERROR
                   return
               end if
           end if

           !
           ! Exchange halos for all decomposed fields in this stream
           !
           call exch_all_halos(manager % allFields, stream % field_pool,

           !
           ! For any connectivity arrays in this stream, convert global 
           !
           call postread_reindex(manager % allFields, stream % field_poo
        end if

    end subroutine read_stream !}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mesg
    !
    !> \brief Write an error message (if the level requires it) to
    !> \author Michael Duda, Doug Jacobsen
    !> \date   07/16/2014
    !> \details Using the input error level,
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mesg(level, mesg)!{{{

        use mpas_dmpar

        implicit none

        integer, intent(in) :: level
        character(len=*), intent(in) :: mesg

        if (level /= MPAS_STREAM_ERR_SILENT) then
            call mpas_log_write(trim(mesg), MPAS_LOG_ERR)
            if  (level == MPAS_STREAM_ERR_FATAL) then
                call mpas_log_write(mesg, MPAS_LOG_CRIT)
            end if
        end if

    end subroutine MPAS_stream_mesg!}}}


    !-------------------------------------------------------------------
    !  routine mpas_get_stream_filename
    !
    !> \brief Determine the filename that contains a specific time in a 
    !> \author Michael Duda, Doug Jacobsen
    !> \date   21 August 2014
    !> \details
    !>  Given a stream manger, a stream name, and an optional time stamp
    !>  return the filename that would contain that time stamp, or the f
    !>  that should contain the current time as defined by the clock ass
    !>  with the stream manager.
    !>
    !>  Return error codes:
    !>  0 no error
    !>
    !>  NOTE: This routine does not support streamID regular expressions
    !-------------------------------------------------------------------
    subroutine mpas_get_stream_filename(manager, streamID, when, blockID

        implicit none

        type (MPAS_streamManager_type), intent(in) :: manager !< Input: 
        character (len=*), intent(in) :: streamID !< Input: Stream name 
        character (len=*), intent(in), optional :: when !< Optional Inpu
        integer, intent(in), optional :: blockID !< Input: ID of the blo
        character (len=StrKIND), intent(out) :: filename !< Output: Name
        integer, intent(out), optional :: ierr !< Optional Output: Error

        type (mpas_stream_list_type), pointer :: streamCursor

        integer :: err_local, blockID_local

        character(len=StrKIND) :: when_string
        type (MPAS_TimeInterval_type) :: filename_interval
        type (MPAS_Time_type) :: now_time

        ierr = 0

        if ( present(blockID) ) then
           blockID_local = blockID
        else
           blockID_local = -1
        end if

        nullify(streamCursor)
        if ( mpas_stream_list_query(manager % streams, streamID, streamC
           if ( present(when) ) then
              call mpas_set_time(now_time, dateTimeString=when, ierr=err
           else
              now_time = mpas_get_clock_time(manager % streamClock, MPAS
           end if

           !
           ! First we need to build the filename for the current read ti
           !
           if ( streamCursor % filename_interval /= 'none' ) then
               call mpas_set_timeInterval(filename_interval, timeString=
               call mpas_build_stream_filename(streamCursor % referenceT
           else
               call mpas_get_time(now_time, dateTimeString=when_string, 
               call mpas_expand_string(when_string, blockID_local, strea
           end if

        else
            if ( present(ierr) ) ierr = MPAS_STREAM_MGR_ERROR
            if ( manager % errorLevel /= MPAS_STREAM_ERR_SILENT ) then
                call mpas_log_write('ERROR: Stream ' // trim(streamID) /
            end if
        end if

    end subroutine mpas_get_stream_filename !}}}


    !-------------------------------------------------------------------
    !  routine mpas_build_stream_filename
    !
    !> \brief Construct the filename that contains a specific time in a 
    !> \author Michael Duda, Doug Jacobsen
    !> \date   21 August 2014
    !> \details
    !>  Given a filename template and the information necessary to deter
    !>  in the stream that matches a time available in any of the files 
    !>  the stream, returns a specific filename that should contain that
    !>
    !>  Filenames are assumed to start at the earliest time. In other wo
    !>  file name is expanded using the earliest time that could possibl
    !>  stored in the file.
    !>
    !>  This is a low level subroutine to complement the
    !>  mpas_get_stream_Filename routine
    !>
    !>  Return error codes:
    !>  0 no error
    !-------------------------------------------------------------------
    subroutine mpas_build_stream_filename(ref_time, when, filename_inter

        implicit none

        type (MPAS_Time_type), intent(in) :: ref_time
        type (MPAS_Time_type), intent(in) :: when
        type (MPAS_TimeInterval_type), intent(in) :: filename_interval
        character(len=*), intent(in) :: filename_template
        integer, intent(in) :: blockID
        character(len=*), intent(out) :: filename
        integer, intent(out) :: ierr

        character(len=StrKIND) :: temp_string
        character(len=StrKIND) :: when_string
        type (MPAS_Time_type) :: filetime
        type (MPAS_TimeInterval_type) :: intv, rem, zeroIntv
        integer (kind=I8KIND) :: nrecs
        integer :: nfiles, irec, direction
        logical :: in_future

        STREAM_DEBUG_WRITE(' ** Building Filename')

        ierr = 0

        ! If current time (when) is further ahead than ref_time
        ! the interval we want is when - ref_time (time between now and 
        if ( when >= ref_time ) then
           intv = when - ref_time
           direction = 1
        else
           intv = ref_time - when
           direction = -1
        end if

        call mpas_get_time(when, dateTimeString=temp_string)
        STREAM_DEBUG_WRITE(' ** when is: ' // trim(temp_string))

        call mpas_get_time(ref_time, dateTimeString=temp_string)
        STREAM_DEBUG_WRITE(' ** ref_time is: ' // trim(temp_string))

        call mpas_get_timeInterval(intv, timeString=temp_string)
        STREAM_DEBUG_WRITE(' ** intv is: ' // trim(temp_string))

        call mpas_interval_division(ref_time, intv, filename_interval, n

!       STREAM_DEBUG_WRITE(' ** Divisions are: $i' COMMA intArgs=(/nrecs

        call mpas_set_timeInterval(zeroIntv, s=0)

        if ( rem /= zeroIntv ) then
            ! direction == 1 means when is later than ref_time
            if (direction == 1) then
                filetime = when - rem
            else
                filetime = when + rem
                filetime = filetime - filename_interval
            end if
        else
            filetime = when
        end if
        call mpas_get_time(filetime, dateTimeString=when_string)
        STREAM_DEBUG_WRITE(' ** filetime start is: ' // trim(when_string

        call mpas_expand_string(when_string, blockID, filename_template,

    end subroutine mpas_build_stream_filename !}}}


    !-------------------------------------------------------------------
    !  routine build_stream
    !
    !> \brief This is a utility routine to build a stream type from a po
    !> \author Michael Duda, Doug Jacobsen
    !> \date   07/23/2014
    !> \details
    !>  This routine will take as input a pool representing a stream.
    !>  It will then generate a stream type based on this pool, and retu
    !-------------------------------------------------------------------
    subroutine build_stream(stream, direction, allFields, allPackages, t

        use iso_c_binding, only : c_int, c_char
        use mpas_c_interfacing, only : mpas_c_to_f_string

        implicit none

        interface
          subroutine gen_random(len, id) bind(c)
             use iso_c_binding, only : c_int, c_char
             integer (c_int), intent(in), value :: len
             character (c_char), dimension(*), intent(inout) :: id
          end subroutine gen_random
        end interface

        type (MPAS_stream_list_type), intent(inout) :: stream
        integer, intent(in) :: direction
        type (MPAS_Pool_type), intent(in) :: allFields
        type (MPAS_Pool_type), intent(in) :: allPackages
        integer, intent(in) :: timeLevelIn
        integer, intent(in) :: mgLevelIn
        integer, intent(out) :: ierr

        type (MPAS_Pool_iterator_type) :: itr
        type (mpas_pool_field_info_type) :: info
        integer :: timeLevel

        type (field5DReal), pointer :: real5d
        type (field4DReal), pointer :: real4d
        type (field3DReal), pointer :: real3d
        type (field2DReal), pointer :: real2d
        type (field1DReal), pointer :: real1d
        type (field0DReal), pointer :: real0d

        type (field3DInteger), pointer :: int3d
        type (field2DInteger), pointer :: int2d
        type (field1DInteger), pointer :: int1d
        type (field0DInteger), pointer :: int0d

        type (field1DChar), pointer :: char1d
        type (field0DChar), pointer :: char0d

        integer, pointer :: intAtt
        logical, pointer :: logAtt
        character (len=StrKIND), pointer :: charAtt
        real (kind=RKIND), pointer :: realAtt

        integer :: local_ierr

        integer (c_int), parameter :: idLength = 10
        character(len=idLength) :: f_file_id
        character(kind=c_char), dimension(idLength+1) :: c_file_id

        character (len=StrKIND), pointer :: packages
        logical :: active_field
        integer :: err_level


        if (direction == MPAS_STREAM_OUTPUT) then

            !
            ! Write attributes to stream
            !
            call mpas_pool_begin_iteration(stream % att_pool)
            do while (mpas_pool_get_next_member(stream % att_pool, itr))
                if ( itr % memberType == MPAS_POOL_CONFIG) then
                    if ( itr % dataType == MPAS_POOL_REAL ) then
                        call mpas_pool_get_config(stream % att_pool, itr
                        call mpas_writeStreamAtt(stream % stream, itr % 
                    else if ( itr % dataType == MPAS_POOL_INTEGER ) then
                        call mpas_pool_get_config(stream % att_pool, itr
                        call mpas_writeStreamAtt(stream % stream, itr % 
                    else if ( itr % dataType == MPAS_POOL_CHARACTER ) th
                        call mpas_pool_get_config(stream % att_pool, itr
                        local_ierr = MPAS_STREAM_NOERR
                        if (len_trim(charAtt) > 0) then
                            call mpas_writeStreamAtt(stream % stream, it
                        end if
                    else if ( itr % dataType == MPAS_POOL_LOGICAL ) then
                        call mpas_pool_get_config(stream % att_pool, itr
                        if (logAtt) then
                            call mpas_writeStreamAtt(stream % stream, it
                        else
                            call mpas_writeStreamAtt(stream % stream, it
                        end if
                    end if

                    if (local_ierr /= MPAS_STREAM_NOERR) then
                        ierr = MPAS_STREAM_MGR_ERROR
                        return
                    end if
                end if
            end do

            !
            ! Generate file_id and write to stream
            !
            call gen_random(idLength, c_file_id)
            call mpas_c_to_f_string(c_file_id, f_file_id)
            call mpas_writeStreamAtt(stream % stream, 'file_id', f_file_
            if (local_ierr /= MPAS_STREAM_NOERR) then
                ierr = MPAS_STREAM_MGR_ERROR
                return
            end if

        end if


        ierr = MPAS_STREAM_MGR_NOERR

        call mpas_pool_begin_iteration(stream % field_pool)

        FIELD_LOOP: do while ( mpas_pool_get_next_member(stream % field_

            if (itr % memberType == MPAS_POOL_CONFIG) then

                err_level = mpas_pool_get_error_level()
                call mpas_pool_set_error_level(MPAS_POOL_SILENT)

                nullify(packages)
                call mpas_pool_get_config(stream % field_pkg_pool, trim(
                if (associated(packages)) then
                    active_field = parse_package_list(allPackages, trim(
                else
                    active_field = .true.
                end if
                call mpas_pool_set_error_level(err_level)

                STREAM_DEBUG_WRITE('Is field '''//trim(itr % memberName)

                if (.not. active_field) cycle FIELD_LOOP

                ! To avoid accidentally matching in case statements belo
                info % fieldType = -1

                call mpas_pool_get_field_info(allFields, itr % memberNam

                ! Set time level to read
                if (info % nTimeLevels >= timeLevelIn) then
                    timeLevel = timeLevelIn
                else
                    timeLevel = 1
                end if

                select case (info % fieldType)
                    case (MPAS_POOL_REAL)
                        select case (info % nDims)
                            case (0)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamAddField(stream % stream
                            case (1)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamAddField(stream % stream
                            case (2)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamAddField(stream % stream
                            case (3)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamAddField(stream % stream
                            case (4)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamAddField(stream % stream
                            case (5)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamAddField(stream % stream
                        end select
                    case (MPAS_POOL_INTEGER)
                        select case (info % nDims)
                            case (0)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamAddField(stream % stream
                            case (1)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamAddField(stream % stream
                            case (2)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamAddField(stream % stream
                            case (3)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamAddField(stream % stream
                        end select
                    case (MPAS_POOL_CHARACTER)
                        select case (info % nDims)
                            case (0)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamAddField(stream % stream
                            case (1)
                                 call mpas_pool_get_field(allFields, itr
                                 call MPAS_streamAddField(stream % strea
                        end select
                end select

            end if
        end do FIELD_LOOP

    end subroutine build_stream !}}}


    !-------------------------------------------------------------------
    !  routine update_stream
    !
    !> \brief Updates the time level for fields in a stream
    !> \author Michael Duda, Doug Jacobsen
    !> \date   07/23/2014
    !> \details
    !>  For an existing stream, updates the time levels for all fields i
    !>  the stream so that subsequent reads/writes of the stream will re
    !>  from / write to the specified time level.
    !-------------------------------------------------------------------
    subroutine update_stream(stream, allFields, timeLevelIn, mgLevelIn, 

        implicit none

        type (MPAS_stream_list_type), intent(inout) :: stream
        type (MPAS_Pool_type), intent(in) :: allFields
        integer, intent(in) :: timeLevelIn
        integer, intent(in) :: mgLevelIn
        integer, intent(out) :: ierr

        type (MPAS_Pool_iterator_type) :: itr
        type (mpas_pool_field_info_type) :: info
        integer :: timeLevel

        type (field5DReal), pointer :: real5d
        type (field4DReal), pointer :: real4d
        type (field3DReal), pointer :: real3d
        type (field2DReal), pointer :: real2d
        type (field1DReal), pointer :: real1d
        type (field0DReal), pointer :: real0d

        type (field3DInteger), pointer :: int3d
        type (field2DInteger), pointer :: int2d
        type (field1DInteger), pointer :: int1d
        type (field0DInteger), pointer :: int0d

        type (field1DChar), pointer :: char1d
        type (field0DChar), pointer :: char0d


        ierr = MPAS_STREAM_MGR_NOERR

        call mpas_pool_begin_iteration(stream % field_pool)

        do while ( mpas_pool_get_next_member(stream % field_pool, itr) )

            if (itr % memberType == MPAS_POOL_CONFIG) then

                ! To avoid accidentally matching in case statements belo
                info % fieldType = -1

                call mpas_pool_get_field_info(allFields, itr % memberNam

                ! Set time level to read
                if (info % nTimeLevels >= timeLevelIn) then
                    timeLevel = timeLevelIn
                else
                    timeLevel = 1
                end if

                select case (info % fieldType)
                    case (MPAS_POOL_REAL)
                        select case (info % nDims)
                            case (0)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamUpdateField(stream % str
                            case (1)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamUpdateField(stream % str
                            case (2)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamUpdateField(stream % str
                            case (3)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamUpdateField(stream % str
                            case (4)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamUpdateField(stream % str
                            case (5)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamUpdateField(stream % str
                        end select
                    case (MPAS_POOL_INTEGER)
                        select case (info % nDims)
                            case (0)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamUpdateField(stream % str
                            case (1)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamUpdateField(stream % str
                            case (2)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamUpdateField(stream % str
                            case (3)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamUpdateField(stream % str
                        end select
                    case (MPAS_POOL_CHARACTER)
                        select case (info % nDims)
                            case (0)
                                call mpas_pool_get_field(allFields, itr 
                                call MPAS_streamUpdateField(stream % str
                            case (1)
!                                call mpas_pool_get_field(allFields, itr
!                                call MPAS_streamUpdateField(stream % st
                                 call mpas_log_write('In update_stream, 
                        end select
                end select

            end if
        end do

    end subroutine update_stream !}}}


    !-------------------------------------------------------------------
    !  routine stream_active_pkg_check
    !
    !> \brief Checks whether a stream has any active packages (or none a
    !> \author Michael Duda
    !> \date   23 September 2014
    !> \details
    !>  This function determines whether a stream has any active package
    !>  associated with it. If the stream has at least one active packag
    !>  or no packages at all, the function returns true; else, if all p
    !>  associated with the package are inactive, the function returns f
    !
    !-------------------------------------------------------------------
    logical function stream_active_pkg_check(stream) !{{{

        implicit none

        type (MPAS_stream_list_type), intent(inout) :: stream

        type (MPAS_Pool_iterator_type) :: itr
        logical, pointer :: pkg_val
        integer :: npkgs


        stream_active_pkg_check = .false.
        npkgs = 0
        call mpas_pool_begin_iteration(stream % pkg_pool)

        do while ( mpas_pool_get_next_member(stream % pkg_pool, itr) )
            if (itr % memberType == MPAS_POOL_PACKAGE) then
                nullify(pkg_val)
                call mpas_pool_get_package(stream % pkg_pool, trim(itr %
                if (associated(pkg_val)) then
                    npkgs = npkgs + 1
                    stream_active_pkg_check = stream_active_pkg_check .o
                end if
            else
                ! This is unexpected...
                STREAM_DEBUG_WRITE('... found non-package '//trim(itr % 
            end if
        end do

        if (npkgs == 0) then
            stream_active_pkg_check = .true.
        end if

    end function stream_active_pkg_check !}}}


    !-------------------------------------------------------------------
    !  routine parse_package_list
    !
    !> \brief Parses a semi-colon-separated list of package names, indic
    !> \author Michael Duda
    !> \date   19 March 2015
    !> \details
    !>  This function determines whether any of the named strings in
    !>  the semi-colon-separated list provided in the 'packages' argumen
    !>  active.
    !>  If any of the packages does not exist in the package pool, the o
    !>  argument ierr is set to a non-zero value; otherwise, if all pack
    !>  ierr will be set to zero upon return.
    !
    !-------------------------------------------------------------------
    logical function parse_package_list(package_pool, packages, ierr) re

        implicit none

        type (mpas_pool_type), intent(in) :: package_pool
        character (len=*), intent(in) :: packages
        integer, intent(out), optional :: ierr

        integer :: i, j, slen
        integer :: err_level
        logical, pointer :: pkg_val


        if (present(ierr)) ierr = 0

        slen = len_trim(packages)


        !
        ! No packages
        !
        if (slen == 0) then
            active = .true.
            return
        end if

        active = .false.

        err_level = mpas_pool_get_error_level()
        call mpas_pool_set_error_level(MPAS_POOL_SILENT)


        !
        ! Possible semi-colons in 'packages'
        !
        i = 1
        j = index(packages,';')
        do while (j >= i)
            if (j > i) then
                nullify(pkg_val)
                call mpas_pool_get_package(package_pool, packages(i:j-1)
                if (associated(pkg_val)) then
                    if (pkg_val) then
                        active = .true.
                        call mpas_pool_set_error_level(err_level)
                        return
                    end if
                else
                    if (present(ierr)) ierr = 1
                end if
            end if
            i = j+1
            j = index(packages(i:slen),';') + i - 1
        end do


        !
        ! No more semi-colons to worry about
        !
        if (i < slen) then
            nullify(pkg_val)
            call mpas_pool_get_package(package_pool, packages(i:slen)//'
            if (associated(pkg_val)) then
                if (pkg_val) then
                    active = .true.
                    call mpas_pool_set_error_level(err_level)
                    return
                end if
            else
                if (present(ierr)) ierr = 1
            end if
        end if

        call mpas_pool_set_error_level(err_level)

    end function parse_package_list


    !-------------------------------------------------------------------
    !  routine exch_all_halos
    !
    !> \brief Exchange halos of all fields in stream
    !> \author Doug Jacobsen, Michael Duda
    !> \date   09/12/2014
    !> \details
    !>  This routine performs a halo exchange of each decomposed field w
    !
    !-------------------------------------------------------------------
    subroutine exch_all_halos(allFields, streamFields, timeLevel, ierr) 

        implicit none

        type (mpas_pool_type), pointer :: allFields
        type (mpas_pool_type), pointer :: streamFields
        integer, intent(in) :: timeLevel
        integer, intent(out) :: ierr

        type (mpas_pool_iterator_type) :: fieldItr
        type (mpas_pool_field_info_type) :: fieldInfo

        type (field1DReal), pointer :: real1DField
        type (field2DReal), pointer :: real2DField
        type (field3DReal), pointer :: real3DField
        type (field4DReal), pointer :: real4DField
        type (field5DReal), pointer :: real5DField
        type (field1DInteger), pointer :: int1DField
        type (field2DInteger), pointer :: int2DField
        type (field3DInteger), pointer :: int3DField


        ierr = MPAS_STREAM_MGR_NOERR

        call mpas_pool_begin_iteration(streamFields)

        do while ( mpas_pool_get_next_member(streamFields, fieldItr) )

            ! Note: in a stream's field_pool, the names of fields are st
            if ( fieldItr % memberType == MPAS_POOL_CONFIG ) then

                call mpas_pool_get_field_info(allFields, fieldItr % memb

                if ( fieldInfo % nDims == 1) then
                    if ( fieldInfo % fieldType == MPAS_POOL_REAL ) then
                        if ( timeLevel <= fieldInfo % nTimeLevels ) then
                            call mpas_pool_get_field(allFields, fieldItr
                        else
                            call mpas_pool_get_field(allFields, fieldItr
                        end if

                        if ( is_decomposed_dim(real1DField % dimNames(1)
                            STREAM_DEBUG_WRITE(' -- Exchange halo for '/
                            call mpas_dmpar_field_halo_exch(real1DField 
                        end if
                    else if ( fieldInfo % fieldType == MPAS_POOL_INTEGER
                        if ( timeLevel <= fieldInfo % nTimeLevels ) then
                          call mpas_pool_get_field(allFields, fieldItr %
                        else
                          call mpas_pool_get_field(allFields, fieldItr %
                        end if
                        if ( is_decomposed_dim(int1DField % dimNames(1))
                            STREAM_DEBUG_WRITE(' -- Exchange halo for '/
                            call mpas_dmpar_field_halo_exch(int1DField %
                        end if
                    end if

                else if ( fieldInfo % nDims == 2) then
                    if ( fieldInfo % fieldType == MPAS_POOL_REAL ) then
                        if ( timeLevel <= fieldInfo % nTimeLevels ) then
                            call mpas_pool_get_field(allFields, fieldItr
                        else
                            call mpas_pool_get_field(allFields, fieldItr
                        end if
                        if ( is_decomposed_dim(real2DField % dimNames(2)
                            STREAM_DEBUG_WRITE(' -- Exchange halo for '/
                            call mpas_dmpar_field_halo_exch(real2DField 
                        end if
                    else if ( fieldInfo % fieldType == MPAS_POOL_INTEGER
                        if ( timeLevel <= fieldInfo % nTimeLevels ) then
                            call mpas_pool_get_field(allFields, fieldItr
                        else
                            call mpas_pool_get_field(allFields, fieldItr
                        end if
                        if ( is_decomposed_dim(int2DField % dimNames(2))
                            STREAM_DEBUG_WRITE(' -- Exchange halo for '/
                            call mpas_dmpar_field_halo_exch(int2DField %
                        end if
                    end if

                else if ( fieldInfo % nDims == 3) then
                    if ( fieldInfo % fieldType == MPAS_POOL_REAL ) then
                        if ( timeLevel <= fieldInfo % nTimeLevels ) then
                            call mpas_pool_get_field(allFields, fieldItr
                        else
                            call mpas_pool_get_field(allFields, fieldItr
                        end if
                        if ( is_decomposed_dim(real3DField % dimNames(3)
                            STREAM_DEBUG_WRITE(' -- Exchange halo for '/
                            call mpas_dmpar_field_halo_exch(real3DField 
                        end if
                    else if ( fieldInfo % fieldType == MPAS_POOL_INTEGER
                        if ( timeLevel <= fieldInfo % nTimeLevels ) then
                            call mpas_pool_get_field(allFields, fieldItr
                        else
                            call mpas_pool_get_field(allFields, fieldItr
                        end if
                        if ( is_decomposed_dim(int3DField % dimNames(3))
                            STREAM_DEBUG_WRITE(' -- Exchange halo for '/
                            call mpas_dmpar_field_halo_exch(int3DField %
                        end if
                    end if

                else if ( fieldInfo % nDims == 4) then
                    if ( fieldInfo % fieldType == MPAS_POOL_REAL ) then
                        if ( timeLevel <= fieldInfo % nTimeLevels ) then
                            call mpas_pool_get_field(allFields, fieldItr
                        else
                            call mpas_pool_get_field(allFields, fieldItr
                        end if
                        if ( is_decomposed_dim(real4DField % dimNames(4)
                            STREAM_DEBUG_WRITE(' -- Exchange halo for '/
                            call mpas_dmpar_field_halo_exch(real4DField 
                        end if
                    end if

                else if ( fieldInfo % nDims == 5) then
                    if ( fieldInfo % fieldType == MPAS_POOL_REAL ) then
                        if ( timeLevel <= fieldInfo % nTimeLevels ) then
                            call mpas_pool_get_field(allFields, fieldItr
                        else
                            call mpas_pool_get_field(allFields, fieldItr
                        end if
                        if ( is_decomposed_dim(real5DField % dimNames(5)
                            STREAM_DEBUG_WRITE(' -- Exchange halo for '/
                            call mpas_dmpar_field_halo_exch(real5DField 
                        end if
                    end if
                end if

            end if

        end do

    end subroutine exch_all_halos !}}}


    !-------------------------------------------------------------------
    !  routine is_decomposed_dim
    !
    !> \brief Determines whether a dimension represents a decomposed dim
    !> \author Michael Duda
    !> \date   24 September 2014
    !> \details
    !>  This function determines whether the name of the input argument 
    !>  a decompsed dimension or not. Currently in MPAS, the only decomp
    !>  dimensions are:
    !>      nCells
    !>      nEdges
    !>      nVertices
    !
    !-------------------------------------------------------------------
    logical function is_decomposed_dim(dimName) !{{{

        implicit none

        character(len=*), intent(in) :: dimName

        if (trim(dimName) == 'nCells' .or. &
            trim(dimName) == 'nEdges' .or. &
            trim(dimName) == 'nVertices') then

            is_decomposed_dim = .true.

        else

            is_decomposed_dim = .false.

        end if

    end function is_decomposed_dim !}}}


    !-------------------------------------------------------------------
    !  routine prewrite_reindex
    !
    !> \brief Reindex connectivity fields from local to global index spa
    !> \author Doug Jacobsen, Michael Duda
    !> \date   24 September 2014
    !> \details
    !>  For any connectivity fields contained in the stream to be writte
    !>  whose fields include those in the streamFields pool, save the lo
    !>  indexed fields in module variables *_save, and allocate new arra
    !>  the fields, which are set to contain global indices.
    !>  This routine should be called immediately before a write of a st
    !
    !-------------------------------------------------------------------
    subroutine prewrite_reindex(allFields, streamFields) !{{{

        implicit none

        integer, parameter :: UNUSED_CELL = 0
        integer, parameter :: UNUSED_EDGE = 0
        integer, parameter :: UNUSED_VERTEX = 0

        type (mpas_pool_type), pointer :: allFields
        type (mpas_pool_type), pointer :: streamFields

        type (mpas_pool_iterator_type) :: fieldItr
        type (mpas_pool_field_info_type) :: fieldInfo

        integer, pointer :: nCells, nEdges, nVertices, vertexDegree
        integer, pointer :: maxEdges, maxEdges2, nEdgesSolve, nCellsSolv

        type (field1dInteger), pointer :: nEdgesOnCell, nEdgesOnEdge, in

        type (field2dInteger), pointer :: cellsOnCell_ptr, edgesOnCell_p
                                 cellsOnEdge_ptr, verticesOnEdge_ptr, ed
                                 cellsOnVertex_ptr, edgesOnVertex_ptr

        type (field2dInteger), pointer :: cellsOnCell, edgesOnCell, vert
                                 cellsOnEdge, verticesOnEdge, edgesOnEdg
                                 cellsOnVertex, edgesOnVertex

        logical :: handle_cellsOnCell, handle_edgesOnCell, handle_vertic
                   handle_edgesOnEdge, handle_cellsOnVertex, handle_edge

        integer :: i, j, threadNum

        threadNum = mpas_threading_get_thread_num()

        if ( threadNum == 0 ) then
           nullify(cellsOnCell_save)
           nullify(edgesOnCell_save)
           nullify(verticesOnCell_save)
           nullify(cellsOnEdge_save)
           nullify(verticesOnEdge_save)
           nullify(edgesOnEdge_save)
           nullify(cellsOnVertex_save)
           nullify(edgesOnVertex_save)

           nullify(cellsOnCell)
           nullify(edgesOnCell)
           nullify(verticesOnCell)
           nullify(cellsOnEdge)
           nullify(verticesOnEdge)
           nullify(edgesOnEdge)
           nullify(cellsOnVertex)
           nullify(edgesOnVertex)

           !
           ! Determine which connectivity fields exist in this stream
           !
           call mpas_pool_begin_iteration(streamFields)
           do while ( mpas_pool_get_next_member(streamFields, fieldItr) 

               ! Note: in a stream's field_pool, the names of fields are
               if ( fieldItr % memberType == MPAS_POOL_CONFIG ) then
                   call mpas_pool_get_field_info(allFields, fieldItr % m

                   if (trim(fieldItr % memberName) == 'cellsOnCell') the
                       allocate(cellsOnCell_save)
                       cellsOnCell_ptr => cellsOnCell_save
                       call mpas_pool_get_field(allFields, 'cellsOnCell'
                   else if (trim(fieldItr % memberName) == 'edgesOnCell'
                       allocate(edgesOnCell_save)
                       edgesOnCell_ptr => edgesOnCell_save
                       call mpas_pool_get_field(allFields, 'edgesOnCell'
                   else if (trim(fieldItr % memberName) == 'verticesOnCe
                       allocate(verticesOnCell_save)
                       verticesOnCell_ptr => verticesOnCell_save
                       call mpas_pool_get_field(allFields, 'verticesOnCe
                   else if (trim(fieldItr % memberName) == 'cellsOnEdge'
                       allocate(cellsOnEdge_save)
                       cellsOnEdge_ptr => cellsOnEdge_save
                       call mpas_pool_get_field(allFields, 'cellsOnEdge'
                   else if (trim(fieldItr % memberName) == 'verticesOnEd
                       allocate(verticesOnEdge_save)
                       verticesOnEdge_ptr => verticesOnEdge_save
                       call mpas_pool_get_field(allFields, 'verticesOnEd
                   else if (trim(fieldItr % memberName) == 'edgesOnEdge'
                       allocate(edgesOnEdge_save)
                       edgesOnEdge_ptr => edgesOnEdge_save
                       call mpas_pool_get_field(allFields, 'edgesOnEdge'
                   else if (trim(fieldItr % memberName) == 'cellsOnVerte
                       allocate(cellsOnVertex_save)
                       cellsOnVertex_ptr => cellsOnVertex_save
                       call mpas_pool_get_field(allFields, 'cellsOnVerte
                   else if (trim(fieldItr % memberName) == 'edgesOnVerte
                       allocate(edgesOnVertex_save)
                       edgesOnVertex_ptr => edgesOnVertex_save
                       call mpas_pool_get_field(allFields, 'edgesOnVerte
                   end if
               end if

           end do

           !
           ! Reindex connectivity from local to global index space
           !
           call mpas_pool_get_field(allFields, 'nEdgesOnCell', nEdgesOnC
           call mpas_pool_get_field(allFields, 'nEdgesOnEdge', nEdgesOnE
           call mpas_pool_get_field(allFields, 'indexToCellID', indexToC
           call mpas_pool_get_field(allFields, 'indexToEdgeID', indexToE
           call mpas_pool_get_field(allFields, 'indexToVertexID', indexT

           do while (associated(indexToCellID))

               call mpas_pool_get_dimension(indexToCellID % block % dime
               call mpas_pool_get_dimension(indexToCellID % block % dime
               call mpas_pool_get_dimension(indexToCellID % block % dime
               call mpas_pool_get_dimension(indexToCellID % block % dime
               call mpas_pool_get_dimension(indexToCellID % block % dime
               call mpas_pool_get_dimension(indexToCellID % block % dime
               call mpas_pool_get_dimension(indexToCellID % block % dime
               call mpas_pool_get_dimension(indexToCellID % block % dime
               call mpas_pool_get_dimension(indexToCellID % block % dime

               if (associated(cellsOnCell)) then
                   cellsOnCell_ptr % array => cellsOnCell % array
                   allocate(cellsOnCell % array(maxEdges, nCells+1))

                   do i = 1, nCellsSolve
                       do j = 1, nEdgesOnCell % array(i)
                           cellsOnCell % array(j,i) = indexToCellID % ar
                       end do

                       cellsOnCell % array(nEdgesOnCell%array(i)+1:maxEd
                   end do

                   cellsOnCell => cellsOnCell % next
                   if (associated(cellsOnCell)) then
                       allocate(cellsOnCell_ptr % next)
                       cellsOnCell_ptr => cellsOnCell_ptr % next
                   end if
                   nullify(cellsOnCell_ptr % next)
               end if

               if (associated(edgesOnCell)) then
                   edgesOnCell_ptr % array => edgesOnCell % array
                   allocate(edgesOnCell % array(maxEdges, nCells+1))

                   do i = 1, nCellsSolve
                       do j = 1, nEdgesOnCell % array(i)
                           edgesOnCell % array(j,i) = indexToEdgeID % ar
                       end do

                       edgesOnCell % array(nEdgesOnCell%array(i)+1:maxEd
                   end do

                   edgesOnCell => edgesOnCell % next
                   if (associated(edgesOnCell)) then
                       allocate(edgesOnCell_ptr % next)
                       edgesOnCell_ptr => edgesOnCell_ptr % next
                   end if
                   nullify(edgesOnCell_ptr % next)
               end if

               if (associated(verticesOnCell)) then
                   verticesOnCell_ptr % array => verticesOnCell % array
                   allocate(verticesOnCell % array(maxEdges, nCells+1))

                   do i = 1, nCellsSolve
                       do j = 1, nEdgesOnCell % array(i)
                           verticesOnCell % array(j,i) = indexToVertexID
                       end do

                       verticesOnCell % array(nEdgesOnCell%array(i)+1:ma
                   end do

                   verticesOnCell => verticesOnCell % next
                   if (associated(verticesOnCell)) then
                       allocate(verticesOnCell_ptr % next)
                       verticesOnCell_ptr => verticesOnCell_ptr % next
                   end if
                   nullify(verticesOnCell_ptr % next)
               end if

               if (associated(cellsOnEdge)) then
                   cellsOnEdge_ptr % array => cellsOnEdge % array
                   allocate(cellsOnEdge % array(2, nEdges+1))

                   do i = 1, nEdgesSolve
                       cellsOnEdge % array(1,i) = indexToCellID % array(
                       cellsOnEdge % array(2,i) = indexToCellID % array(
                   end do

                   cellsOnEdge => cellsOnEdge % next
                   if (associated(cellsOnEdge)) then
                       allocate(cellsOnEdge_ptr % next)
                       cellsOnEdge_ptr => cellsOnEdge_ptr % next
                   end if
                   nullify(cellsOnEdge_ptr % next)
               end if

               if (associated(verticesOnEdge)) then
                   verticesOnEdge_ptr % array => verticesOnEdge % array
                   allocate(verticesOnEdge % array(2, nEdges+1))

                   do i = 1, nEdgesSolve
                       verticesOnEdge % array(1,i) = indexToVertexID % a
                       verticesOnEdge % array(2,i) = indexToVertexID % a
                   end do

                   verticesOnEdge => verticesOnEdge % next
                   if (associated(verticesOnEdge)) then
                       allocate(verticesOnEdge_ptr % next)
                       verticesOnEdge_ptr => verticesOnEdge_ptr % next
                   end if
                   nullify(verticesOnEdge_ptr % next)
               end if

               if (associated(edgesOnEdge)) then
                   edgesOnEdge_ptr % array => edgesOnEdge % array
                   allocate(edgesOnEdge % array(maxEdges2, nEdges+1))

                   do i = 1, nEdgesSolve
                       do j = 1, nEdgesOnEdge % array(i)
                           edgesOnEdge % array(j,i) = indexToEdgeID % ar
                       end do

                       edgesOnEdge % array(nEdgesOnEdge%array(i)+1:maxEd
                   end do

                   edgesOnEdge => edgesOnEdge % next
                   if (associated(edgesOnEdge)) then
                       allocate(edgesOnEdge_ptr % next)
                       edgesOnEdge_ptr => edgesOnEdge_ptr % next
                   end if
                   nullify(edgesOnEdge_ptr % next)
               end if

               if (associated(cellsOnVertex)) then
                   cellsOnVertex_ptr % array => cellsOnVertex % array
                   allocate(cellsOnVertex % array(vertexDegree, nVertice

                   do i = 1, nVerticesSolve
                       do j = 1, vertexDegree
                           cellsOnVertex % array(j,i) = indexToCellID % 
                       end do
                   end do

                   cellsOnVertex => cellsOnVertex % next
                   if (associated(cellsOnVertex)) then
                       allocate(cellsOnVertex_ptr % next)
                       cellsOnVertex_ptr => cellsOnVertex_ptr % next
                   end if
                   nullify(cellsOnVertex_ptr % next)
               end if

               if (associated(edgesOnVertex)) then
                   edgesOnVertex_ptr % array => edgesOnVertex % array
                   allocate(edgesOnVertex % array(vertexDegree, nVertice

                   do i = 1, nVerticesSolve
                       do j = 1, vertexDegree
                           edgesOnVertex % array(j,i) = indexToEdgeID % 
                       end do
                   end do

                   edgesOnVertex => edgesOnVertex % next
                   if (associated(edgesOnVertex)) then
                       allocate(edgesOnVertex_ptr % next)
                       edgesOnVertex_ptr => edgesOnVertex_ptr % next
                   end if
                   nullify(edgesOnVertex_ptr % next)
               end if

               nEdgesOnCell => nEdgesOnCell % next
               nEdgesOnEdge => nEdgesOnEdge % next
               indexToCellID => indexToCellID % next
               indexToEdgeID => indexToEdgeID % next
               indexToVertexID => indexToVertexID % next

           end do
        end if

    end subroutine prewrite_reindex !}}}


    !-------------------------------------------------------------------
    !  routine postwrite_reindex
    !
    !> \brief Reindex connectivity fields from global to local index spa
    !> \author Doug Jacobsen, Michael Duda
    !> \date   24 September 2014
    !> \details
    !>  For any connectivity fields contained in the stream to be writte
    !>  whose fields include those in the streamFields pool, restore the
    !>  indexed fields from module variables *_save.
    !>  This routine should be called immediately after a write of a str
    !>
    !>  NB: Even if the write of a stream fails, it is important to stil
    !>      this routine to reset the connectivity fields to contain loc
    !
    !-------------------------------------------------------------------
    subroutine postwrite_reindex(allFields, streamFields) !{{{

        implicit none

        type (mpas_pool_type), pointer :: allFields
        type (mpas_pool_type), pointer :: streamFields

        type (field1dInteger), pointer :: indexToCellID

        type (field2dInteger), pointer :: cellsOnCell_ptr, edgesOnCell_p
                                 cellsOnEdge_ptr, verticesOnEdge_ptr, ed
                                 cellsOnVertex_ptr, edgesOnVertex_ptr

        type (field2dInteger), pointer :: cellsOnCell, edgesOnCell, vert
                                 cellsOnEdge, verticesOnEdge, edgesOnEdg
                                 cellsOnVertex, edgesOnVertex

        integer :: i, j, threadNum

        threadNum = mpas_threading_get_thread_num()

        if ( threadNum == 0 ) then
           nullify(cellsOnCell)
           nullify(edgesOnCell)
           nullify(verticesOnCell)
           nullify(cellsOnEdge)
           nullify(verticesOnEdge)
           nullify(edgesOnEdge)
           nullify(cellsOnVertex)
           nullify(edgesOnVertex)

           if (associated(cellsOnCell_save)) then
               cellsOnCell_ptr => cellsOnCell_save
               call mpas_pool_get_field(allFields, 'cellsOnCell', cellsO
           end if
           if (associated(edgesOnCell_save)) then
               edgesOnCell_ptr => edgesOnCell_save
               call mpas_pool_get_field(allFields, 'edgesOnCell', edgesO
           end if
           if (associated(verticesOnCell_save)) then
               verticesOnCell_ptr => verticesOnCell_save
               call mpas_pool_get_field(allFields, 'verticesOnCell', ver
           end if
           if (associated(cellsOnEdge_save)) then
               cellsOnEdge_ptr => cellsOnEdge_save
               call mpas_pool_get_field(allFields, 'cellsOnEdge', cellsO
           end if
           if (associated(verticesOnEdge_save)) then
               verticesOnEdge_ptr => verticesOnEdge_save
               call mpas_pool_get_field(allFields, 'verticesOnEdge', ver
           end if
           if (associated(edgesOnEdge_save)) then
               edgesOnEdge_ptr => edgesOnEdge_save
               call mpas_pool_get_field(allFields, 'edgesOnEdge', edgesO
           end if
           if (associated(cellsOnVertex_save)) then
               cellsOnVertex_ptr => cellsOnVertex_save
               call mpas_pool_get_field(allFields, 'cellsOnVertex', cell
           end if
           if (associated(edgesOnVertex_save)) then
               edgesOnVertex_ptr => edgesOnVertex_save
               call mpas_pool_get_field(allFields, 'edgesOnVertex', edge
           end if

           !
           ! Reset indices for  connectivity arrays from global to local
           !
           call mpas_pool_get_field(allFields, 'indexToCellID', indexToC
           do while (associated(indexToCellID))

               if (associated(cellsOnCell)) then
                   deallocate(cellsOnCell % array)
                   cellsOnCell % array => cellsOnCell_ptr % array
                   nullify(cellsOnCell_ptr % array)
                   cellsOnCell_ptr => cellsOnCell_ptr % next
                   cellsOnCell => cellsOnCell % next
               end if

               if (associated(edgesOnCell)) then
                   deallocate(edgesOnCell % array)
                   edgesOnCell % array => edgesOnCell_ptr % array
                   nullify(edgesOnCell_ptr % array)
                   edgesOnCell_ptr => edgesOnCell_ptr % next
                   edgesOnCell => edgesOnCell % next
               end if

               if (associated(verticesOnCell)) then
                   deallocate(verticesOnCell % array)
                   verticesOnCell % array => verticesOnCell_ptr % array
                   nullify(verticesOnCell_ptr % array)
                   verticesOnCell_ptr => verticesOnCell_ptr % next
                   verticesOnCell => verticesOnCell % next
               end if

               if (associated(cellsOnEdge)) then
                   deallocate(cellsOnEdge % array)
                   cellsOnEdge % array => cellsOnEdge_ptr % array
                   nullify(cellsOnEdge_ptr % array)
                   cellsOnEdge_ptr => cellsOnEdge_ptr % next
                   cellsOnEdge => cellsOnEdge % next
               end if

               if (associated(verticesOnEdge)) then
                   deallocate(verticesOnEdge % array)
                   verticesOnEdge % array => verticesOnEdge_ptr % array
                   nullify(verticesOnEdge_ptr % array)
                   verticesOnEdge_ptr => verticesOnEdge_ptr % next
                   verticesOnEdge => verticesOnEdge % next
               end if

               if (associated(edgesOnEdge)) then
                   deallocate(edgesOnEdge % array)
                   edgesOnEdge % array => edgesOnEdge_ptr % array
                   nullify(edgesOnEdge_ptr % array)
                   edgesOnEdge_ptr => edgesOnEdge_ptr % next
                   edgesOnEdge => edgesOnEdge % next
               end if

               if (associated(cellsOnVertex)) then
                   deallocate(cellsOnVertex % array)
                   cellsOnVertex % array => cellsOnVertex_ptr % array
                   nullify(cellsOnVertex_ptr % array)
                   cellsOnVertex_ptr => cellsOnVertex_ptr % next
                   cellsOnVertex => cellsOnVertex % next
               end if

               if (associated(edgesOnVertex)) then
                   deallocate(edgesOnVertex % array)
                   edgesOnVertex % array => edgesOnVertex_ptr % array
                   nullify(edgesOnVertex_ptr % array)
                   edgesOnVertex_ptr => edgesOnVertex_ptr % next
                   edgesOnVertex => edgesOnVertex % next
               end if

               indexToCellID => indexToCellID % next
           end do

           if (associated(cellsOnCell_save))    call mpas_deallocate_fie
           if (associated(edgesOnCell_save))    call mpas_deallocate_fie
           if (associated(verticesOnCell_save)) call mpas_deallocate_fie
           if (associated(cellsOnEdge_save))    call mpas_deallocate_fie
           if (associated(verticesOnEdge_save)) call mpas_deallocate_fie
           if (associated(edgesOnEdge_save))    call mpas_deallocate_fie
           if (associated(cellsOnVertex_save))  call mpas_deallocate_fie
           if (associated(edgesOnVertex_save))  call mpas_deallocate_fie

           nullify(cellsOnCell_save)
           nullify(edgesOnCell_save)
           nullify(verticesOnCell_save)
           nullify(cellsOnEdge_save)
           nullify(verticesOnEdge_save)
           nullify(edgesOnEdge_save)
           nullify(cellsOnVertex_save)
           nullify(edgesOnVertex_save)
        end if

    end subroutine postwrite_reindex !}}}


    !-------------------------------------------------------------------
    !  routine postread_reindex
    !
    !> \brief Reindex connectivity fields from global to local index spa
    !> \author Doug Jacobsen, Michael Duda
    !> \date   24 September 2014
    !> \details
    !>  For any connectivity fields contained in the stream that was rea
    !>  whose fields include those in the streamFields pool, convert the
    !>  globally indexed connectivity fields in the stream to local inde
    !>  This routine should be called immediately after a read of a stre
    !
    !-------------------------------------------------------------------
    subroutine postread_reindex(allFields, streamFields) !{{{

        implicit none

        type (mpas_pool_type), pointer :: allFields
        type (mpas_pool_type), pointer :: streamFields

        type (mpas_pool_iterator_type) :: fieldItr
        type (mpas_pool_field_info_type) :: fieldInfo

        type (field1DInteger), pointer :: indexToCellID, indexToVertexID
        type (field2DInteger), pointer :: int2DField
!TODO: Use a short string kind here?
        character(len=32) :: outDimName, indexSpaceName
        integer, dimension(:,:), pointer :: sortedID
        integer :: innerDim
        integer, pointer :: outerDim, indexSpaceDim
        logical :: skip_field
        integer :: i, j, k


        call mpas_pool_get_field(allFields, 'indexToCellID', indexToCell
        call mpas_pool_get_field(allFields, 'indexToEdgeID', indexToEdge
        call mpas_pool_get_field(allFields, 'indexToVertexID', indexToVe

        call mpas_pool_begin_iteration(streamFields)

        do while ( mpas_pool_get_next_member(streamFields, fieldItr) )

            ! Note: in a stream's field_pool, the names of fields are st
            if ( fieldItr % memberType == MPAS_POOL_CONFIG ) then

                call mpas_pool_get_field_info(allFields, fieldItr % memb

                skip_field = .false.
                if (trim(fieldItr % memberName) == 'cellsOnCell') then

                    STREAM_DEBUG_WRITE('-- Reindexing cellsOnCell')

                    ! Get pointer to the field to be reindexed
                    call mpas_pool_get_field(allFields, 'cellsOnCell', i

                    ! Set the name of the outer dimension
                    outDimName = 'nCells'

                    ! Set the name of the dimension of the space within 
                    indexSpaceName = 'nCells'

                    ! Get pointer to appropriate global index field
                    cursor => indexToCellID

                else if (trim(fieldItr % memberName) == 'edgesOnCell') t

                    STREAM_DEBUG_WRITE('-- Reindexing edgesOnCell')

                    ! Get pointer to the field to be reindexed
                    call mpas_pool_get_field(allFields, 'edgesOnCell', i

                    ! Set the name of the outer dimension
                    outDimName = 'nCells'

                    ! Set the name of the dimension of the space within 
                    indexSpaceName = 'nEdges'

                    ! Get pointer to appropriate global index field
                    cursor => indexToEdgeID

                else if (trim(fieldItr % memberName) == 'verticesOnCell'

                    STREAM_DEBUG_WRITE('-- Reindexing verticesOnCell')

                    ! Get pointer to the field to be reindexed
                    call mpas_pool_get_field(allFields, 'verticesOnCell'

                    ! Set the name of the outer dimension
                    outDimName = 'nCells'

                    ! Set the name of the dimension of the space within 
                    indexSpaceName = 'nVertices'

                    ! Get pointer to appropriate global index field
                    cursor => indexToVertexID

                else if (trim(fieldItr % memberName) == 'cellsOnEdge') t

                    STREAM_DEBUG_WRITE('-- Reindexing cellsOnEdge')

                    ! Get pointer to the field to be reindexed
                    call mpas_pool_get_field(allFields, 'cellsOnEdge', i

                    ! Set the name of the outer dimension
                    outDimName = 'nEdges'

                    ! Set the name of the dimension of the space within 
                    indexSpaceName = 'nCells'

                    ! Get pointer to appropriate global index field
                    cursor => indexToCellID

                else if (trim(fieldItr % memberName) == 'verticesOnEdge'

                    STREAM_DEBUG_WRITE('-- Reindexing verticesOnEdge')

                    ! Get pointer to the field to be reindexed
                    call mpas_pool_get_field(allFields, 'verticesOnEdge'

                    ! Set the name of the outer dimension
                    outDimName = 'nEdges'

                    ! Set the name of the dimension of the space within 
                    indexSpaceName = 'nVertices'

                    ! Get pointer to appropriate global index field
                    cursor => indexToVertexID

                else if (trim(fieldItr % memberName) == 'edgesOnEdge') t

                    STREAM_DEBUG_WRITE('-- Reindexing edgesOnEdge')

                    ! Get pointer to the field to be reindexed
                    call mpas_pool_get_field(allFields, 'edgesOnEdge', i

                    ! Set the name of the outer dimension
                    outDimName = 'nEdges'

                    ! Set the name of the dimension of the space within 
                    indexSpaceName = 'nEdges'

                    ! Get pointer to appropriate global index field
                    cursor => indexToEdgeID

                else if (trim(fieldItr % memberName) == 'cellsOnVertex')

                    STREAM_DEBUG_WRITE('-- Reindexing cellsOnVertex')

                    ! Get pointer to the field to be reindexed
                    call mpas_pool_get_field(allFields, 'cellsOnVertex',

                    ! Set the name of the outer dimension
                    outDimName = 'nVertices'

                    ! Set the name of the dimension of the space within 
                    indexSpaceName = 'nCells'

                    ! Get pointer to appropriate global index field
                    cursor => indexToCellID

                else if (trim(fieldItr % memberName) == 'edgesOnVertex')

                    STREAM_DEBUG_WRITE('-- Reindexing edgesOnVertex')

                    ! Get pointer to the field to be reindexed
                    call mpas_pool_get_field(allFields, 'edgesOnVertex',

                    ! Set the name of the outer dimension
                    outDimName = 'nVertices'

                    ! Set the name of the dimension of the space within 
                    indexSpaceName = 'nEdges'

                    ! Get pointer to appropriate global index field
                    cursor => indexToEdgeID

                else
                    skip_field = .true.
                end if

                if (.not. skip_field) then

                    ! Get inner dimension of field to be reindexed (assu
                    innerDim = int2DField % dimSizes(1)

                    ! Reindex all blocks for the field
                    do while (associated(int2DField))

                        ! Get outer dimension of field for this block
                        call mpas_pool_get_dimension(cursor % block % di
                        call mpas_pool_get_dimension(cursor % block % di

                        ! Set-up reindexing map
                        allocate(sortedID(2,indexSpaceDim))
                        do i = 1, indexSpaceDim
                            sortedID(1,i) = cursor % array(i)
                            sortedID(2,i) = i
                        end do
                        call mpas_quicksort(indexSpaceDim, sortedID)

                        ! Reindex the field
                        do i = 1, outerDim
                            do j = 1, innerDim
                                k = mpas_binary_search(sortedID, 2, 1, i
                                if (k <= indexSpaceDim) then
                                    int2DField % array(j,i) = sortedID(2
                                else
                                    int2DField % array(j,i) = indexSpace
                                end if
                            end do
                        end do

                        deallocate(sortedID)
                        int2DField => int2DField % next
                        cursor => cursor % next

                    end do

                end if

            end if

        end do

    end subroutine postread_reindex !}}}


    !-------------------------------------------------------------------
    !  routine MPAS_stream_mgr_begin_iteration
    !
    !> \brief Reset iterator within stream manager
    !> \author Doug Jacobsen, Michael Duda
    !> \date   03/03/2015
    !> \details
    !>  If the optional 'streamID' argument is provided, this routine re
    !>  the iterator  within a stream manager so that streams may subseq
    !>  be iterated over using the MPAS_stream_mgr_get_next_stream funct
    !>
    !>  If an optional stream name is provided via the 'streamID' argume
    !>  routine will reset the iterator for fields within the specified 
    !>  which may subsequently iterated over using the
    !>  MPAS_stream_mgr_get_next_field() routine.
    !>
    !>  NOTE: This routine does not support regular expressions for Stre
    !
    !-------------------------------------------------------------------
    subroutine MPAS_stream_mgr_begin_iteration(manager, streamID, ierr) 

        implicit none

        type (MPAS_streamManager_type), intent(inout) :: manager     !< 
        character (len=*), intent(in), optional :: streamID          !< 
        integer, intent(out), optional :: ierr                       !< 

        type (MPAS_stream_list_type), pointer :: stream
        integer :: err_local, threadNum

        threadNum = mpas_threading_get_thread_num()


        if (.not. present(streamID)) then

           if ( threadNum == 0 ) then
              nullify(manager % currentStream)
           end if

        else

           !
           ! Check that stream exists
           !
           nullify(stream)
           if (.not. MPAS_stream_list_query(manager % streams, streamID,
               STREAM_ERROR_WRITE('Requested stream '//trim(streamID)//'
               if (present(ierr)) ierr = MPAS_STREAM_MGR_ERROR
               return
           end if

           call mpas_pool_begin_iteration(stream % field_pool)

        end if

        !$omp barrier

    end subroutine MPAS_stream_mgr_begin_iteration !}}}


    !-------------------------------------------------------------------
    !  logical function MPAS_stream_mgr_get_next_stream
    !
    !> \brief Retrieve information about next stream
    !> \author Doug Jacobsen
    !> \date   03/03/2015
    !> \details
    !>  This routine advances the internal iterator to the next stream, 
    !>  returns information about it.
    !
    !-------------------------------------------------------------------
    logical function MPAS_stream_mgr_get_next_stream(manager, streamID, 
                                                     immutableProperty, 
                                                     referenceTimeProper
                                                     filenameIntervalPro

        implicit none

        type (MPAS_streamManager_type), intent(inout) :: manager        
        character (len=StrKIND), intent(out), optional :: streamID      
        integer, intent(out), optional :: directionProperty             
        logical, intent(out), optional :: activeProperty                
        logical, intent(out), optional :: immutableProperty             
        character (len=StrKIND), intent(out), optional :: filenameTempla
        character (len=StrKIND), intent(out), optional :: referenceTimeP
        character (len=StrKIND), intent(out), optional :: recordInterval
        integer, intent(out), optional :: precisionProperty             
        character (len=StrKIND), intent(out), optional :: filenameInterv
        integer, intent(out), optional :: clobberProperty               

        integer :: threadNum

        threadNum = mpas_threading_get_thread_num()

        if ( associated(manager % currentStream) ) then
            if (.not. associated(manager % currentStream % next) ) then
                validStream = .false.
                return
            else
                validStream = .true.
                if ( threadNum == 0 ) then
                   manager % currentStream => manager % currentStream % 
                end if
            end if
        else if ( associated(manager % streams % head) ) then
           validStream = .true.
           if ( threadNum == 0 ) then
              manager % currentStream => manager % streams % head
           end if
        else
           validStream = .false.
           return
        end if

        !$omp barrier

        if ( present(streamID) ) then
           streamID = manager % currentStream % name
        end if

        if ( present(directionProperty) ) then
            directionProperty = manager % currentStream % direction
        end if

        if ( present(activeProperty) ) then
            activeProperty = manager % currentStream % active_stream
        end if

        if ( present(immutableProperty) ) then
            immutableProperty = manager % currentStream % immutable
        end if

        if ( present(filenameTemplateProperty) ) then
            filenameTemplateProperty = manager % currentStream % filenam
        end if

        if ( present(referenceTimeProperty) ) then
            call mpas_get_time(manager % currentStream % referenceTime, 
        end if

        if ( present(recordIntervalProperty) ) then
            call mpas_get_timeInterval(manager % currentStream % recordI
        end if

        if ( present(precisionProperty) ) then
            precisionProperty = manager % currentStream % precision
        end if

        if ( present(filenameIntervalProperty)) then
            filenameIntervalProperty = manager % currentStream % filenam
        end if

        if ( present(clobberProperty) ) then
            clobberProperty = manager % currentStream % clobber_mode
        end if

    end function MPAS_stream_mgr_get_next_stream !}}}


    !-------------------------------------------------------------------
    !  logical function MPAS_stream_mgr_get_next_field
    !
    !> \brief Retrieve the name of the next field in a stream
    !> \author Michael Duda
    !> \date   06 March 2015
    !> \details
    !>  This function queries the name of the next field belonging to th
    !>  indicated by the streamID argument. Before the first call to thi
    !>  routine for a stream, the routine MPAS_stream_mgr_begin_iteratio
    !>  have been called to initialize iteration for the specified strea
    !>  the stream manager.
    !>
    !>  This function returns .TRUE. if the stream contains another fiel
    !>  whether active or not, in which case the output argument fieldNa
    !>  provides the name of this field, and .FALSE. otherwise. If a fie
    !>  is returned, the optional logical argument isActive may be used 
    !>  determine whether the field is currently active in the stream.
    !>  NOTE: This routine does not support regular expressions for Stre
    !
    !-------------------------------------------------------------------
    logical function MPAS_stream_mgr_get_next_field(manager, streamID, f

        implicit none

        type (MPAS_streamManager_type), intent(inout) :: manager    !< I
        character (len=*), intent(in) :: streamID                   !< I
        character (len=StrKIND), intent(out) :: fieldName           !< O
        logical, intent(out), optional :: isActive                  !< O

        type (MPAS_stream_list_type), pointer :: stream
        type (mpas_pool_iterator_type) :: poolItr
        character (len=StrKIND), pointer :: packages
        integer :: err_level
        integer :: err_local


        validField = .false.

        !
        ! Check that stream exists
        !
        nullify(stream)
        if (.not. MPAS_stream_list_query(manager % streams, streamID, st
            STREAM_ERROR_WRITE('Requested stream '//trim(streamID)//' do
            return
        end if

        !
        ! Get the name of the next field, if one exists
        !
        if (mpas_pool_get_next_member(stream % field_pool, poolItr)) the
            fieldName = poolItr % memberName
            validField = .true.
        end if

        !
        ! Optionally, set the isActive variable
        !
        if (validField .and. present(isActive)) then
            err_level = mpas_pool_get_error_level()
            call mpas_pool_set_error_level(MPAS_POOL_SILENT)

            nullify(packages)
            call mpas_pool_get_config(stream % field_pkg_pool, trim(fiel
            if (associated(packages)) then
                isActive = parse_package_list(manager % allPackages, tri
            else
                isActive = .true.
            end if

            call mpas_pool_set_error_level(err_level)
        end if

    end function MPAS_stream_mgr_get_next_field !}}}


    !-------------------------------------------------------------------
    !  logical function MPAS_stream_mgr_stream_exists
    !
    !> \brief Determine if a stream exists in a stream manager
    !> \author Doug Jacobsen
    !> \date   07/29/2015
    !> \details
    !>  This function takes a stream manager and the name of a stream, a
    !>  returns a logical describing if the stream exists within the man
    !>  not. It gives no information about if the stream will be "handle
    !>  any point in time, only if it exists within the manager queried.
    !>  NOTE: This routine does not support regular expressions for Stre
    !
    !-------------------------------------------------------------------
    logical function MPAS_stream_mgr_stream_exists(manager, streamID) re

       implicit none

       type (MPAS_streamManager_type), intent(inout) :: manager
       character (len=*), intent(in) :: streamID

       type (mpas_stream_list_type), pointer :: streamPtr

       nullify(streamPtr)
       validStream = mpas_stream_list_query(manager % streams, streamID,

       return

    end function MPAS_stream_mgr_stream_exists!}}}


end module mpas_stream_manager


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! C interface routines for building streams at run-time
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


subroutine stream_mgr_create_stream_c(manager_c, streamID_c, direction_c
                                      immutable_c, precision_c, clobber_

    use mpas_c_interfacing, only : mpas_c_to_f_string
    use iso_c_binding, only : c_char, c_int, c_ptr, c_f_pointer
    use mpas_derived_types, only : MPAS_streamManager_type, &
                                        MPAS_STREAM_MGR_NOERR, MPAS_STRE
                                        MPAS_STREAM_PROPERTY_FILENAME_IN
                                        MPAS_STREAM_PROPERTY_RECORD_INTV
                                        MPAS_STREAM_PROPERTY_CLOBBER, MP
                                        MPAS_STREAM_CLOBBER_TRUNCATE, MP
                                        MPAS_STREAM_PROPERTY_MASK, MPAS_
    use mpas_stream_manager, only : MPAS_stream_mgr_create_stream, MPAS_
    use mpas_kind_types, only : StrKIND
    use mpas_derived_types, only : MPAS_LOG_ERR
    use mpas_log
    use mpas_io, only : MPAS_IO_SINGLE_PRECISION, MPAS_IO_DOUBLE_PRECISI
                        MPAS_IO_NETCDF, MPAS_IO_PNETCDF, MPAS_IO_NETCDF4
                        MPAS_IO_ADIOS, MPAS_IO_ADIOSC, MPAS_IO_HDF5, MPA

    implicit none

    type (c_ptr) :: manager_c
    character(kind=c_char) :: streamID_c(*)
    integer(kind=c_int) :: direction_c
    character(kind=c_char) :: filename_c(*)
    character(kind=c_char) :: filename_intv_c(*)
    character(kind=c_char) :: ref_time_c(*)
    character(kind=c_char) :: rec_intv_c(*)
    integer(kind=c_int) :: immutable_c
    integer(kind=c_int) :: precision_c
    integer(kind=c_int) :: clobber_c
    integer(kind=c_int) :: mask_c
    integer(kind=c_int) :: iotype_c
    integer(kind=c_int) :: ierr_c

    type (MPAS_streamManager_type), pointer :: manager
    character(len=StrKIND) :: streamID, filename, filename_interval, ref
    integer :: direction, immutable, prec, ierr
    integer :: clobber_mode, iotype
    logical :: useMissingValMask

    call c_f_pointer(manager_c, manager)
    call mpas_c_to_f_string(streamID_c, streamID)
    direction = direction_c
    call mpas_c_to_f_string(filename_c, filename)
    call mpas_c_to_f_string(filename_intv_c, filename_interval)
    call mpas_c_to_f_string(ref_time_c, reference_time)
    call mpas_c_to_f_string(rec_intv_c, record_interval)
    immutable = immutable_c

    if (precision_c == 4) then
        prec = MPAS_IO_SINGLE_PRECISION
    else if (precision_c == 8) then
        prec = MPAS_IO_DOUBLE_PRECISION
    else
        prec = MPAS_IO_NATIVE_PRECISION
    end if

    if (clobber_c == 0) then
       clobber_mode = MPAS_STREAM_CLOBBER_NEVER
    else if (clobber_c == 1) then
       clobber_mode = MPAS_STREAM_CLOBBER_APPEND
    else if (clobber_c == 2) then
       clobber_mode = MPAS_STREAM_CLOBBER_TRUNCATE
    else if (clobber_c == 3) then
       clobber_mode = MPAS_STREAM_CLOBBER_OVERWRITE
    else
       clobber_mode = MPAS_STREAM_CLOBBER_NEVER
    end if

    if (mask_c == 1) then
       useMissingValMask = .true.
    else
       useMissingValMask = .false.
    end if

    if (iotype_c == 0) then
       iotype = MPAS_IO_PNETCDF
    else if (iotype_c == 1) then
       iotype = MPAS_IO_PNETCDF5
    else if (iotype_c == 2) then
       iotype = MPAS_IO_NETCDF
    else if (iotype_c == 3) then
       iotype = MPAS_IO_NETCDF4
    else if (iotype_c == 4) then
       iotype = MPAS_IO_ADIOS
    else if (iotype_c == 5) then
       iotype = MPAS_IO_ADIOSC
    else if (iotype_c == 6) then
       iotype = MPAS_IO_HDF5
    else if (iotype_c == 7) then
       iotype = MPAS_IO_HDF5C
    else
       iotype = MPAS_IO_PNETCDF
    end if

    STREAM_DEBUG_WRITE('Creating stream from c...')

    !
    ! For immutable streams, the stream should have already been defined
    !    all we need to do is update the stream's filename template;
    !    otherwise, we need to create a new stream
    !
    ierr = 0
    if (immutable == 1) then
        call MPAS_stream_mgr_set_property(manager, streamID, MPAS_STREAM

        ! If we can't set a property on this immutable stream, most like
        if (ierr /= MPAS_STREAM_MGR_NOERR) then
            call mpas_log_write('***************************************
            call mpas_log_write(' Error: Stream '''//trim(streamID)//'''
            call mpas_log_write('        an immutable stream. Immutable 
            call mpas_log_write('        file for a core.', MPAS_LOG_ERR
            call mpas_log_write('***************************************
            ierr_c = 1
            return
        end if
        call MPAS_stream_mgr_set_property(manager, streamID, MPAS_STREAM
        call MPAS_stream_mgr_set_property(manager, streamID, MPAS_STREAM
        call MPAS_stream_mgr_set_property(manager, streamID, MPAS_STREAM
        call MPAS_stream_mgr_set_property(manager, streamID, MPAS_STREAM
    else
        call MPAS_stream_mgr_create_stream(manager, streamID, direction,
                                           clobberMode=clobber_mode, use
                                           ioType=iotype, ierr=ierr)
    end if

    if (reference_time /= 'initial_time') then
        call MPAS_stream_mgr_set_property(manager, streamID, MPAS_STREAM
    end if

    if (record_interval /= 'none') then
        call MPAS_stream_mgr_set_property(manager, streamID, MPAS_STREAM
    end if

    if (trim(filename_interval) /= 'none') then
        call MPAS_stream_mgr_set_property(manager, streamID, MPAS_STREAM
    end if

    if (direction_c == 4) then
       call MPAS_stream_mgr_set_property(manager, streamID, MPAS_STREAM_
    end if

    if (ierr == MPAS_STREAM_MGR_NOERR) then
        ierr_c = 0
    else
        ierr_c = 1
    end if

end subroutine stream_mgr_create_stream_c !}}}


subroutine stream_mgr_add_pool_c(manager_c, streamID_c, poolName_c, pack

    use mpas_c_interfacing, only : mpas_c_to_f_string
    use iso_c_binding, only : c_char, c_int, c_ptr, c_f_pointer
    use mpas_derived_types, only : MPAS_streamManager_type, MPAS_STREAM_
    use mpas_stream_manager, only : MPAS_stream_mgr_add_pool
    use mpas_kind_types, only : StrKIND

    implicit none

    type (c_ptr) :: manager_c
    character(kind=c_char) :: streamID_c(*)
    character(kind=c_char) :: poolName_c(*)
    character(kind=c_char) :: packages_c(*)
    integer(kind=c_int) :: ierr_c

    type (MPAS_streamManager_type), pointer :: manager
    character(len=StrKIND) :: streamID, poolName, packages
    integer :: ierr


    call c_f_pointer(manager_c, manager)
    call mpas_c_to_f_string(streamID_c, streamID)
    call mpas_c_to_f_string(poolName_c, poolName)
    call mpas_c_to_f_string(packages_c, packages)

    if (len_trim(packages) > 0) then
       call MPAS_stream_mgr_add_pool(manager, streamID, poolName, packag
    else
       call MPAS_stream_mgr_add_pool(manager, streamID, poolName, ierr=i
    end if

    if (ierr == MPAS_STREAM_MGR_NOERR) then
        ierr_c = 0
    else
        ierr_c = 1
    end if

end subroutine stream_mgr_add_pool_c!}}}


subroutine stream_mgr_add_field_c(manager_c, streamID_c, fieldName_c, pa

    use mpas_c_interfacing, only : mpas_c_to_f_string
    use iso_c_binding, only : c_char, c_int, c_ptr, c_f_pointer
    use mpas_derived_types, only : MPAS_streamManager_type, MPAS_STREAM_
    use mpas_stream_manager, only : MPAS_stream_mgr_add_field
    use mpas_kind_types, only : StrKIND

    implicit none

    type (c_ptr) :: manager_c
    character(kind=c_char) :: streamID_c(*)
    character(kind=c_char) :: fieldName_c(*)
    character(kind=c_char) :: packages_c(*)
    integer(kind=c_int) :: ierr_c

    type (MPAS_streamManager_type), pointer :: manager
    character(len=StrKIND) :: streamID, fieldName, packages
    integer :: ierr


    call c_f_pointer(manager_c, manager)
    call mpas_c_to_f_string(streamID_c, streamID)
    call mpas_c_to_f_string(fieldName_c, fieldName)
    call mpas_c_to_f_string(packages_c, packages)

    if (len_trim(packages) > 0) then
       call MPAS_stream_mgr_add_field(manager, streamID, fieldName, pack
    else
       call MPAS_stream_mgr_add_field(manager, streamID, fieldName, ierr
    end if

    if (ierr == MPAS_STREAM_MGR_NOERR) then
        ierr_c = 0
    else
        ierr_c = 1
    end if

end subroutine stream_mgr_add_field_c !}}}


subroutine stream_mgr_add_immutable_stream_fields_c(manager_c, streamID_

    use mpas_c_interfacing, only : mpas_c_to_f_string
    use iso_c_binding, only : c_char, c_int, c_ptr, c_f_pointer
    use mpas_derived_types, only : MPAS_streamManager_type, MPAS_STREAM_
    use mpas_stream_manager, only : MPAS_stream_mgr_add_stream_fields, M
    use mpas_kind_types, only : StrKIND

    implicit none

    type (c_ptr) :: manager_c
    character(kind=c_char) :: streamID_c(*)    !< stream to add fields t
    character(kind=c_char) :: refStreamID_c(*) !< stream to supply list 
    character(kind=c_char) :: packages_c(*)
    integer(kind=c_int) :: ierr_c

    type (MPAS_streamManager_type), pointer :: manager
    character(len=StrKIND) :: streamID, refStreamID, packages
    logical :: is_immutable
    integer :: ierr


    call c_f_pointer(manager_c, manager)
    call mpas_c_to_f_string(streamID_c, streamID)
    call mpas_c_to_f_string(refStreamID_c, refStreamID)
    call mpas_c_to_f_string(packages_c, packages)


    call MPAS_stream_mgr_get_property(manager, refStreamID, MPAS_STREAM_
    if (.not. is_immutable) then
       if (ierr == MPAS_STREAM_MGR_NOERR) then
          ierr_c = 0
       else
          ierr_c = 1
       end if
       return ! This stream is not immutable so do not continue.
    endif

    if (len_trim(packages) > 0) then
       call MPAS_stream_mgr_add_stream_fields(manager, streamID, refStre
    else
       call MPAS_stream_mgr_add_stream_fields(manager, streamID, refStre
    end if

    if (ierr == MPAS_STREAM_MGR_NOERR) then
        ierr_c = 0
    else
        ierr_c = 1
    end if

end subroutine stream_mgr_add_immutable_stream_fields_c !}}}


subroutine stream_mgr_add_alarm_c(manager_c, streamID_c, direction_c, al

    use mpas_c_interfacing, only : mpas_c_to_f_string
    use iso_c_binding, only : c_char, c_int, c_ptr, c_f_pointer
    use mpas_derived_types, only : MPAS_streamManager_type, MPAS_Clock_t
                                   MPAS_STREAM_MGR_NOERR, MPAS_STREAM_IN
                                   MPAS_STOP_TIME, MPAS_STREAM_PROPERTY_
    use mpas_stream_manager, only : MPAS_stream_mgr_get_clock, MPAS_stre
                                    MPAS_stream_mgr_get_property
    use mpas_kind_types, only : StrKIND
    use mpas_timekeeping, only : mpas_add_clock_alarm, mpas_set_time, mp
                                 mpas_adjust_alarm_to_reference_time

    implicit none

    type (c_ptr) :: manager_c
    character(kind=c_char) :: streamID_c(*)
    character(kind=c_char) :: direction_c(*)
    character(kind=c_char) :: alarmTime_c(*)
    character(kind=c_char) :: alarmInterval_c(*)
    integer(kind=c_int) :: ierr_c

    type (MPAS_streamManager_type), pointer :: manager
    type (MPAS_Clock_type), pointer :: clock
    character(len=StrKIND) :: streamID, direction, alarmID, alarmTime, a
    type (MPAS_Time_type) :: alarmTime_local
    type (MPAS_TimeInterval_type) :: alarmInterval_local
    character(len=StrKIND) :: streamReferenceTimeString
    type (MPAS_Time_type) :: streamReferenceTime
    integer :: idirection
    integer :: ierr, ierr_tmp


    ierr = 0
    ierr_tmp = 0

    call c_f_pointer(manager_c, manager)
    call mpas_c_to_f_string(streamID_c, streamID)
    call mpas_c_to_f_string(direction_c, direction)
    call mpas_c_to_f_string(alarmTime_c, alarmTime)
    call mpas_c_to_f_string(alarmInterval_c, alarmInterval)
    write(alarmID, '(a)') trim(streamID)//'_'//trim(direction)

    ! Nothing to do for this stream
    if (trim(alarmInterval) == 'none') then
        return
    end if

    if (trim(direction) == 'input') then
        idirection = MPAS_STREAM_INPUT
    else if (trim(direction) == 'output') then
        idirection = MPAS_STREAM_OUTPUT
    end if

    call MPAS_stream_mgr_get_clock(manager, clock)

    if (trim(alarmTime) == 'start' .and. trim(alarmInterval) == 'final_o
        alarmTime_local = mpas_get_clock_time(clock, MPAS_STOP_TIME, ier
        ierr = ior(ierr, ierr_tmp)
        call mpas_get_time(alarmTime_local, dateTimeString=alarmString)
        call MPAS_stream_mgr_set_property(manager, streamID, MPAS_STREAM
        ierr = ior(ierr, ierr_tmp)
    else if (trim(alarmTime) == 'start') then
        alarmTime_local = mpas_get_clock_time(clock, MPAS_START_TIME, ie
        ierr = ior(ierr, ierr_tmp)
    else
        call mpas_set_time(alarmTime_local, dateTimeString=alarmTime)
    end if

    if (trim(alarmInterval) == 'initial_only' .or. trim(alarmInterval) =
        call mpas_add_clock_alarm(clock, alarmID, alarmTime_local, ierr=
        ierr = ior(ierr, ierr_tmp)
    else
        call mpas_set_timeInterval(alarmInterval_local, timeString=alarm
        call mpas_add_clock_alarm(clock, alarmID, alarmTime_local, alarm
        ierr = ior(ierr, ierr_tmp)
        ! Now calibrate alarm to use the stream's reference time as the 
        call MPAS_stream_mgr_get_property(manager, streamID, MPAS_STREAM
        ierr = ior(ierr, ierr_tmp)
        call mpas_set_time(streamReferenceTime, dateTimeString=streamRef
        ierr = ior(ierr, ierr_tmp)
        call mpas_adjust_alarm_to_reference_time(clock, alarmID, streamR
        ierr = ior(ierr, ierr_tmp)
    end if

    call MPAS_stream_mgr_add_alarm(manager, streamID, alarmID, idirectio
    ierr = ior(ierr, ierr_tmp)

    if (ierr == MPAS_STREAM_MGR_NOERR) then
        ierr_c = 0
    else
        ierr_c = 1
    end if

end subroutine stream_mgr_add_alarm_c !}}}


subroutine stream_mgr_add_pkg_c(manager_c, streamID_c, package_c, ierr_c

    use mpas_c_interfacing, only : mpas_c_to_f_string
    use iso_c_binding, only : c_char, c_int, c_ptr, c_f_pointer
    use mpas_derived_types, only : MPAS_streamManager_type, MPAS_STREAM_
    use mpas_stream_manager, only : MPAS_stream_mgr_add_pkg
    use mpas_kind_types, only : StrKIND

    implicit none

    type (c_ptr) :: manager_c
    character(kind=c_char) :: streamID_c(*)
    character(kind=c_char) :: package_c(*)
    integer(kind=c_int) :: ierr_c

    type (MPAS_streamManager_type), pointer :: manager
    character(len=StrKIND) :: streamID, package
    integer :: ierr


    ierr = 0

    call c_f_pointer(manager_c, manager)
    call mpas_c_to_f_string(streamID_c, streamID)
    call mpas_c_to_f_string(package_c, package)
    write(package, '(a)') trim(package)//'Active'

    call MPAS_stream_mgr_add_pkg(manager, streamID, package, ierr=ierr)

    if (ierr == MPAS_STREAM_MGR_NOERR) then
        ierr_c = 0
    else
        ierr_c = 1
    end if

end subroutine stream_mgr_add_pkg_c !}}}
