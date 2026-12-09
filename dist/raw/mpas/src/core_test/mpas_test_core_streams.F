! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
module test_core_streams

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_field_routines
   use mpas_dmpar
   use mpas_log


   contains


   !********************************************************************
   !
   !  routine test_read_write_real_streams
   !
   !> \brief   tests reading/writing single- and double-precision stream
   !> \author  Michael Duda
   !> \date    2 February 2016
   !> \details 
   !>  This routine verifies that both single- and double-precision stre
   !>  can be written via the mpas_stream_manager module. Only real-valu
   !>  fields are read/written, under the assumption that any precision
   !>  changes would not affect logical, character, or integer data.
   !>
   !>  It is assumed that there is a var_struct containing fields 
   !>  cellPersistReal{0,1,2,3,4,5}D that can be added to the streams
   !>  that are created by this routine.
   !
   !--------------------------------------------------------------------
   subroutine test_read_write_real_streams(domain, threadErrs, ierr)

      use mpas_stream_manager

      implicit none

      type (domain_type), intent(inout) :: domain
      integer, dimension(:), intent(out) :: threadErrs
      integer, intent(out) :: ierr

      integer :: i, j, k, l, m
      integer :: iDim1, iDim2, iDim3, iDim4, iDim5
      integer :: local_ierr
      integer, pointer :: nCellsSolve
      integer, dimension(:), pointer :: indexToCellID
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: haloExchTestPool

      real (kind=RKIND), dimension(:, :, :, :, :), pointer :: real5D
      real (kind=RKIND), dimension(:, :, :, :), pointer :: real4D
      real (kind=RKIND), dimension(:, :, :), pointer :: real3D
      real (kind=RKIND), dimension(:, :), pointer :: real2D
      real (kind=RKIND), dimension(:), pointer :: real1D
      real (kind=RKIND), pointer :: real0D
      real (kind=RKIND) :: realValue
      real (kind=RKIND), dimension(5) :: d


      ierr = 0

      block => domain % blocklist
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'haloExchTest', haloEx
      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellID)
      call mpas_pool_get_array(haloExchTestPool, 'cellPersistReal5D', re
      call mpas_pool_get_array(haloExchTestPool, 'cellPersistReal4D', re
      call mpas_pool_get_array(haloExchTestPool, 'cellPersistReal3D', re
      call mpas_pool_get_array(haloExchTestPool, 'cellPersistReal2D', re
      call mpas_pool_get_array(haloExchTestPool, 'cellPersistReal1D', re
      call mpas_pool_get_array(haloExchTestPool, 'cellPersistReal0D', re


      !
      ! Initialize fields before writing them out
      !
      iDim1 = nCellsSolve
      iDim2 = size(real5D, dim=4)
      iDim3 = size(real5D, dim=3)
      iDim4 = size(real5D, dim=2)
      iDim5 = size(real5D, dim=1)

      do i = 1, iDim1
         realValue = real(indexToCellID(i), kind=RKIND)/10.0_RKIND
         do j = 1, iDim2
            do k = 1, iDim3
               do l = 1, iDim4
                  do m = 1, iDim5
                     real5D(m, l, k, j, i) = realValue
                  end do
                  real4D(l, k, j, i) = realValue
               end do
               real3D(k, j, i) = realValue
            end do
            real2D(j, i) = realValue
         end do
         real1D(i) = realValue
      end do
      real0D = 2.0_RKIND * asin(1.0_RKIND)


      !
      ! Create output streams and write real-valued fields in both r4 an
      !
      call MPAS_stream_mgr_create_stream(domain % streamManager, 'R4_str
                                         realPrecision=MPAS_IO_SINGLE_PR
                                         clobberMode=MPAS_STREAM_CLOBBER
                                         ierr=local_ierr)
      if (local_ierr /= MPAS_STREAM_MGR_NOERR) then
         ierr = 1
         call mpas_log_write('Error creating ''R4_stream''.')
         return
      end if

      call MPAS_stream_mgr_create_stream(domain % streamManager, 'R8_str
                                         realPrecision=MPAS_IO_DOUBLE_PR
                                         clobberMode=MPAS_STREAM_CLOBBER
                                         ierr=local_ierr)
      if (local_ierr /= MPAS_STREAM_MGR_NOERR) then
         ierr = 1
         call mpas_log_write('Error creating ''R8_stream''.')
         return
      end if

      call MPAS_stream_mgr_create_stream(domain % streamManager, 'R8_tim
                                         filenameInterval="0001-00-00_00
                                         realPrecision=MPAS_IO_DOUBLE_PR
                                         clobberMode=MPAS_STREAM_CLOBBER
                                         ierr=local_ierr)
      if (local_ierr /= MPAS_STREAM_MGR_NOERR) then
         ierr = 1
         call mpas_log_write('Error creating ''R8_stream''.')
         return
      end if


      call MPAS_stream_mgr_add_field(domain % streamManager, 'R4_stream'
      call MPAS_stream_mgr_add_field(domain % streamManager, 'R4_stream'
      call MPAS_stream_mgr_add_field(domain % streamManager, 'R4_stream'
      call MPAS_stream_mgr_add_field(domain % streamManager, 'R4_stream'
      call MPAS_stream_mgr_add_field(domain % streamManager, 'R4_stream'
      call MPAS_stream_mgr_add_field(domain % streamManager, 'R4_stream'
      call MPAS_stream_mgr_add_field(domain % streamManager, 'R4_stream'

      call MPAS_stream_mgr_add_stream_fields(domain % streamManager, 'R8

      call MPAS_stream_mgr_add_stream_fields(domain % streamManager, 'R8

      call MPAS_stream_mgr_write(domain % streamManager, 'R4_stream', fo
      call MPAS_stream_mgr_write(domain % streamManager, 'R8_stream', fo
      call MPAS_stream_mgr_write(domain % streamManager, 'R8_time_stream
      call MPAS_stream_mgr_write(domain % streamManager, 'R8_time_stream


      !
      ! Destroy streams
      !
      call MPAS_stream_mgr_destroy_stream(domain % streamManager, 'R4_st
      if (local_ierr /= MPAS_STREAM_MGR_NOERR) then
         ierr = 1
         call mpas_log_write('Error destroying ''R4_stream''.', MPAS_LOG
         return
      end if

      call MPAS_stream_mgr_destroy_stream(domain % streamManager, 'R8_st
      if (local_ierr /= MPAS_STREAM_MGR_NOERR) then
         ierr = 1
         call mpas_log_write('Error destroying ''R8_stream''.', MPAS_LOG
         return
      end if




      !
      ! Create input streams and read real-valued fields in both r4 and 
      !
      call MPAS_stream_mgr_create_stream(domain % streamManager, 'R4_str
                                         realPrecision=MPAS_IO_SINGLE_PR
                                         clobberMode=MPAS_STREAM_CLOBBER
                                         ierr=local_ierr)
      if (local_ierr /= MPAS_STREAM_MGR_NOERR) then
         ierr = 1
         call mpas_log_write('Error creating ''R4_stream''.', MPAS_LOG_E
         return
      end if

      call MPAS_stream_mgr_create_stream(domain % streamManager, 'R8_str
                                         realPrecision=MPAS_IO_DOUBLE_PR
                                         clobberMode=MPAS_STREAM_CLOBBER
                                         ierr=local_ierr)
      if (local_ierr /= MPAS_STREAM_MGR_NOERR) then
         ierr = 1
         call mpas_log_write('Error creating ''R8_stream''.', MPAS_LOG_E
         return
      end if

      call MPAS_stream_mgr_add_field(domain % streamManager, 'R4_stream'
      call MPAS_stream_mgr_add_field(domain % streamManager, 'R4_stream'
      call MPAS_stream_mgr_add_field(domain % streamManager, 'R4_stream'
      call MPAS_stream_mgr_add_field(domain % streamManager, 'R4_stream'
      call MPAS_stream_mgr_add_field(domain % streamManager, 'R4_stream'
      call MPAS_stream_mgr_add_field(domain % streamManager, 'R4_stream'
      call MPAS_stream_mgr_add_field(domain % streamManager, 'R4_stream'

      call MPAS_stream_mgr_add_stream_fields(domain % streamManager, 'R8

      !
      ! Reset contents of real arrays before reading back from streams
      !
      do i = 1, iDim1
         realValue = -1.0
         do j = 1, iDim2
            do k = 1, iDim3
               do l = 1, iDim4
                  do m = 1, iDim5
                     real5D(m, l, k, j, i) = realValue
                  end do
                  real4D(l, k, j, i) = realValue
               end do
               real3D(k, j, i) = realValue
            end do
            real2D(j, i) = realValue
         end do
         real1D(i) = realValue
      end do
      real0D = -1.0

      call MPAS_stream_mgr_read(domain % streamManager, 'R4_stream', rig

      !
      ! Verify contents of real arrays after reading back from streams
      !
      d(:) = 0.0
      do i = 1, iDim1
         realValue = real(real(indexToCellID(i), kind=RKIND)/10.0_RKIND,
         do j = 1, iDim2
            do k = 1, iDim3
               do l = 1, iDim4
                  do m = 1, iDim5
                     d(5) = d(5) + (real5D(m, l, k, j, i) - realValue)
                  end do
                  d(4) = d(4) + (real4D(l, k, j, i) - realValue)
               end do
               d(3) = d(3) + (real3D(k, j, i) - realValue)
            end do
            d(2) = d(2) + (real2D(j, i) - realValue)
         end do
         d(1) = d(1) + (real1D(i) - realValue)
      end do
      if (real0D /= real(2.0_RKIND * asin(1.0_RKIND),kind=R4KIND)) then
         call mpas_log_write('   Difference detected when reading back 0
         ierr = ierr + 1
      else
         call mpas_log_write('   Reading 0-d field from single-precision
      end if
      if (d(1) /= 0.0) then
         call mpas_log_write('   Difference detected when reading back 1
         ierr = ierr + 1
      else
         call mpas_log_write('   Reading 1-d field from single-precision
      end if
      if (d(2) /= 0.0) then
         call mpas_log_write('   Difference detected when reading back 2
         ierr = ierr + 1
      else
         call mpas_log_write('   Reading 2-d field from single-precision
      end if
      if (d(3) /= 0.0) then
         call mpas_log_write('   Difference detected when reading back 3
         ierr = ierr + 1
      else
         call mpas_log_write('   Reading 3-d field from single-precision
      end if
      if (d(4) /= 0.0) then
         call mpas_log_write('   Difference detected when reading back 4
         ierr = ierr + 1
      else
         call mpas_log_write('   Reading 4-d field from single-precision
      end if
      if (d(5) /= 0.0) then
         call mpas_log_write('   Difference detected when reading back 5
         ierr = ierr + 1
      else
         call mpas_log_write('   Reading 5-d field from single-precision
      end if

      !
      ! Reset contents of real arrays before reading back from streams
      !
      do i = 1, iDim1
         realValue = -1.0
         do j = 1, iDim2
            do k = 1, iDim3
               do l = 1, iDim4
                  do m = 1, iDim5
                     real5D(m, l, k, j, i) = realValue
                  end do
                  real4D(l, k, j, i) = realValue
               end do
               real3D(k, j, i) = realValue
            end do
            real2D(j, i) = realValue
         end do
         real1D(i) = realValue
      end do
      real0D = -1.0

      call MPAS_stream_mgr_read(domain % streamManager, 'R8_stream', rig

      !
      ! Verify contents of real arrays after reading back from streams
      !
      d(:) = 0.0
      do i = 1, iDim1
         realValue = real(indexToCellID(i), kind=RKIND)/10.0_RKIND
         do j = 1, iDim2
            do k = 1, iDim3
               do l = 1, iDim4
                  do m = 1, iDim5
                     d(5) = d(5) + (real5D(m, l, k, j, i) - realValue)
                  end do
                  d(4) = d(4) + (real4D(l, k, j, i) - realValue)
               end do
               d(3) = d(3) + (real3D(k, j, i) - realValue)
            end do
            d(2) = d(2) + (real2D(j, i) - realValue)
         end do
         d(1) = d(1) + (real1D(i) - realValue)
      end do
      if (real0D /= (2.0_RKIND * asin(1.0_RKIND))) then
         call mpas_log_write('   Difference detected when reading back 0
         ierr = ierr + 1
      else
         call mpas_log_write('   Reading 0-d field from double-precision
      end if
      if (d(1) /= 0.0) then
         call mpas_log_write('   Difference detected when reading back 1
         ierr = ierr + 1
      else
         call mpas_log_write('   Reading 1-d field from double-precision
      end if
      if (d(2) /= 0.0) then
         call mpas_log_write('   Difference detected when reading back 2
         ierr = ierr + 1
      else
         call mpas_log_write('   Reading 2-d field from double-precision
      end if
      if (d(3) /= 0.0) then
         call mpas_log_write('   Difference detected when reading back 3
         ierr = ierr + 1
      else
         call mpas_log_write('   Reading 3-d field from double-precision
      end if
      if (d(4) /= 0.0) then
         call mpas_log_write('   Difference detected when reading back 4
         ierr = ierr + 1
      else
         call mpas_log_write('   Reading 4-d field from double-precision
      end if
      if (d(5) /= 0.0) then
         call mpas_log_write('   Difference detected when reading back 5
         ierr = ierr + 1
      else
         call mpas_log_write('   Reading 5-d field from double-precision
      end if


      !
      ! Destroy streams
      !
      call MPAS_stream_mgr_destroy_stream(domain % streamManager, 'R4_st
      if (local_ierr /= MPAS_STREAM_MGR_NOERR) then
         ierr = 1
         call mpas_log_write('Error destroying ''R4_stream''.', MPAS_LOG
         return
      end if

      call MPAS_stream_mgr_destroy_stream(domain % streamManager, 'R8_st
      if (local_ierr /= MPAS_STREAM_MGR_NOERR) then
         ierr = 1
         call mpas_log_write('Error destroying ''R8_stream''.', MPAS_LOG
         return
      end if

   end subroutine test_read_write_real_streams

   !********************************************************************
   !  Subroutine test_remove_alarm
   !
   !> \brief   Tests the functionality of adding and removing alarms fro
   !>          input and output streams in the stream manager.
   !>
   !> \details This subroutine creates a stream, adds an alarm to both
   !>          the stream and the clock, and verifies the correct handli
   !>          of alarms in different scenarios. It ensures that alarms
   !>          cannot be removed from the opposite list and can be remov
   !>          from the correct list. The stream type (input or output)
   !>          is passed as an argument to test both scenarios.
   !>
   !> \param domain      The domain object that contains the stream mana
   !>                    and clock.
   !> \param streamType  The type of the stream being tested (input or o
   !> \param ierr        The error code that indicates the result of the
   !
   !--------------------------------------------------------------------
   subroutine test_remove_alarm(domain, streamType, ierr)
      use mpas_stream_manager
      use mpas_timekeeping

      implicit none

      ! Arguments
      type (domain_type), intent(inout) :: domain
      integer, intent(in) :: streamType  ! MPAS_STREAM_INPUT or MPAS_STR
      integer, intent(out) :: ierr

      ! Local variables
      character(len = :), allocatable :: streamID
      character(len = :), allocatable :: alarmID
      character(len = :), allocatable :: fileName
      integer :: oppositeType
      type(MPAS_Time_type) :: alarmTime
      integer :: err

      ierr = 0
      err = 0

      ! Assign IDs and file name based on type
      if (streamType == MPAS_STREAM_INPUT) then
         streamID = 'test_input_alarm_stream'
         alarmID = 'test_input_alarm'
         fileName = 'test_input_alarm_stream.nc'
         oppositeType = MPAS_STREAM_OUTPUT
      else if (streamType == MPAS_STREAM_OUTPUT) then
         streamID = 'test_output_alarm_stream'
         alarmID = 'test_output_alarm'
         fileName = 'test_output_alarm_stream.nc'
         oppositeType = MPAS_STREAM_INPUT
      else
         call mpas_log_write('Invalid stream type passed to test_remove_
         ierr = 1
         return
      end if

      ! Create the stream
      call MPAS_stream_mgr_create_stream(domain % streamManager, streamI
            realPrecision = MPAS_IO_SINGLE_PRECISION, &
            clobberMode = MPAS_STREAM_CLOBBER_TRUNCATE, &
            ierr = err)
      if (err /= MPAS_STREAM_MGR_NOERR) then
         call mpas_log_write('Error creating stream.', MPAS_LOG_ERR)
         ierr = ierr + abs(err)
      end if

      ! Add alarm to the clock
      call mpas_add_clock_alarm(domain % clock, alarmID, alarmTime, ierr
      if (err /= 0) then
         call mpas_log_write('Error adding alarm to clock.', MPAS_LOG_ER
         ierr = ierr + abs(err)
      end if

      ! Add alarm to the stream
      call MPAS_stream_mgr_add_alarm(domain % streamManager, streamID, a
      if (err /= MPAS_STREAM_MGR_NOERR) then
         call mpas_log_write('Error adding alarm to stream.', MPAS_LOG_E
         ierr = ierr + abs(err)
      end if

      ! Try removing from opposite list — should fail
      call MPAS_stream_mgr_remove_alarm(domain % streamManager, streamID
      if (err /= MPAS_STREAM_MGR_ERROR) then
         if (streamType == MPAS_STREAM_INPUT) then
            call mpas_log_write('Expected error when removing input alar
         else
            call mpas_log_write('Expected error when removing output ala
         end if
         err = 1
         ierr = ierr + abs(err)
      end if

      ! Remove from correct list — should succeed
      call MPAS_stream_mgr_remove_alarm(domain % streamManager, streamID
      if (err /= MPAS_STREAM_MGR_NOERR) then
         call mpas_log_write('Error removing alarm from stream.', MPAS_L
         ierr = ierr + abs(err)
      end if

   end subroutine test_remove_alarm

   !********************************************************************
   !  Subroutine test_core_streams_test
   !
   !> \brief   Core test suite for stream I/O and alarm management in MP
   !>
   !> \details This subroutine tests the functionality of reading/writin
   !>          real-valued streams and managing alarms in streams. It ca
   !>          individual tests for stream I/O operations and for adding
   !>          alarms from input and output streams. The results of each
   !>          are logged with a success or failure message.
   !>
   !> \param domain      The domain object that contains the stream mana
   !>                    and clock.
   !> \param threadErrs  An array to store any errors encountered during
   !>                    the test.
   !> \param ierr        The error code that indicates the result of the
   !
   !--------------------------------------------------------------------
   subroutine test_core_streams_test(domain, threadErrs, ierr)

      use mpas_log

      implicit none

      type (domain_type), intent(inout) :: domain
      integer, dimension(:), intent(out) :: threadErrs
      integer, intent(out) :: ierr

      integer :: test_status

      ierr = 0
      test_status = 0

      call mpas_log_write('Testing reading/writing real-valued streams')
      call test_read_write_real_streams(domain, threadErrs, test_status)
      if (test_status == 0) then
         call mpas_log_write('Stream I/O tests: SUCCESS')
      else
         call mpas_log_write('Stream I/O tests: FAILURE', MPAS_LOG_ERR)
         ierr = ierr + abs(test_status)
      end if

      call mpas_log_write('Testing removing an output alarm from a strea
      call test_remove_alarm(domain, MPAS_STREAM_OUTPUT, test_status)
      if (test_status == 0) then
         call mpas_log_write('Removing output alarm test: SUCCESS')
      else
         call mpas_log_write('Removing output alarm test: FAILURE', MPAS
         ierr = ierr + abs(test_status)
      end if

      call mpas_log_write('Testing removing an input alarm from a stream
      call test_remove_alarm(domain, MPAS_STREAM_INPUT, test_status)
      if (test_status == 0) then
         call mpas_log_write('Removing input alarm test: SUCCESS')
      else
         call mpas_log_write('Removing input alarm test: FAILURE', MPAS_
         ierr = ierr + abs(test_status)
      end if

   end subroutine test_core_streams_test

end module test_core_streams
