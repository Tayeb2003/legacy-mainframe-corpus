!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_pointwise_stats
!
!> \brief MPAS-seaice analysis mode member: pointwise_stats
!> \author Mark Petersen (adapted for MPAS-seaice by Adrian K. Turner)
!> \date   Jan 2016
!> \details
!>  MPAS-seaice analysis mode member: pointwise_stats
!>
!-----------------------------------------------------------------------

#define COMMA ,
#define PWAM_DEBUG_WRITE(M) !call mpas_log_write( M )
#define PWAM_WARNING_WRITE(M) call mpas_log_write( M , messageType=MPAS_
#define PWAM_ERROR_WRITE(M) call mpas_log_write( M , messageType=MPAS_LO

module seaice_pointwise_stats

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timekeeping
   use mpas_stream_manager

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

   public :: seaice_bootstrap_pointwise_stats, &
             seaice_init_pointwise_stats, &
             seaice_precompute_pointwise_stats, &
             seaice_compute_pointwise_stats, &
             seaice_restart_pointwise_stats, &
             seaice_finalize_pointwise_stats

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   character (len=*), parameter :: AMPoolSuffix = 'FieldMapping'
   character (len=*), parameter :: AMFieldNameSuffix = 'PointStats'

!***********************************************************************

contains

!***********************************************************************
!
!  routine seaice_bootstrap_pointwise_stats
!
!> \brief   Bootstrap pointwise stats AM
!> \author  Doug Jacobsen (adapted for MPAS-seaice by Adrian K. Turner)
!> \date    02/03/2016
!> \details
!>  This routine builds out the fields needed for the pointwise stats AM
!
!-----------------------------------------------------------------------

   subroutine seaice_bootstrap_pointwise_stats(domain, instance, err)!{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character(len=*), intent(in) :: instance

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

      character (len=*), parameter :: AMName = 'pointwiseStats'
      character (len=StrKIND), pointer :: config_AM_output_stream

      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: AMInputFields

      type (field0DInteger), pointer :: ptr0DInt, ptr0DIntNew
      type (field1DInteger), pointer :: ptr1DInt, ptr1DIntNew
      type (field2DInteger), pointer :: ptr2DInt, ptr2DIntNew
      type (field3DInteger), pointer :: ptr3DInt, ptr3DIntNew
      type (field0DReal), pointer :: ptr0DReal, ptr0DRealNew
      type (field1DReal), pointer :: ptr1DReal, ptr1DRealNew
      type (field2DReal), pointer :: ptr2DReal, ptr2DRealNew
      type (field3DReal), pointer :: ptr3DReal, ptr3DRealNew
      type (field4DReal), pointer :: ptr4DReal, ptr4DRealNew
      type (field5DReal), pointer :: ptr5DReal, ptr5DRealNew

      type (mpas_pool_iterator_type) :: poolItr
      type (mpas_pool_field_info_type) :: fieldInfo
      character (len=StrKIND), pointer :: charPtr
      character (len=StrKIND) :: fieldName
      logical :: fieldActive

      logical :: keepField
      integer :: iConst, iDim, iDim2

      integer, pointer :: nPoints

      err = 0

      call mpas_pool_get_config(domain % configs, 'config_AM_' // trim(A

      call mpas_pool_create_pool(AMInputFields)

      if ( config_AM_output_stream /= 'none' ) then
         call mpas_stream_mgr_begin_iteration(domain % streamManager, co
         do while ( mpas_stream_mgr_get_next_field(domain % streamManage
            keepField = .false.
            if ( fieldActive ) then
               call mpas_pool_get_field_info(domain % blocklist % allFie

               if ( fieldInfo % fieldType == MPAS_POOL_REAL ) then
                  if ( fieldInfo % nDims == 0 ) then
                     ! Can't compute stats for 0D real...
                  else if ( fieldInfo % nDims == 1 ) then
                     block => domain % blocklist
                     do while ( associated(block) )
                        call mpas_pool_get_field(block % allFields, fiel
                        call mpas_pool_get_dimension(block % dimensions,

                        ! Check for nCells as a dimension, since that's 
                        do iDim = 1, fieldInfo % nDims
                           if ( trim(ptr1DReal % dimNames(iDim)) == 'nCe
                                trim(ptr1DReal % dimNames(iDim)) == 'nVe
                              keepField = .true.
                           end if
                        end do

                        if ( keepField ) then
                           ! Need to create a copy of the field, And cha
                           allocate(ptr1DRealNew)
                           call mpas_duplicate_field(ptr1DReal, ptr1DRea

                           ptr1DRealNew % fieldName = trim(ptr1DReal % f
                           ptr1DRealNew % outputFieldName = ptr1DRealNew
                           PWAM_DEBUG_WRITE(' -- New Name: ' // trim(ptr

                           ! Change constituent names, if it's a var arr
                           if ( ptr1DRealNew % isVarArray ) then
                              do iConst = 1, size(ptr1DRealNew % constit
                                 ptr1DRealNew % constituentNames(iConst)
                                                                        
                              end do
                           end if

                           ! Add input name to input name pool, with a v
                           call mpas_pool_add_config(AMInputFields, trim

                           ! Deallocate array, so we can resize it.
                           deallocate(ptr1DRealNew % array)

                           ! Swap out nCells with nPoints
                           do iDim = 1, fieldInfo % nDims
                              if ( trim(ptr1DRealNew % dimNames(iDim)) =
                                   trim(ptr1DRealNew % dimNames(iDim)) =
                                 PWAM_DEBUG_WRITE(' -- Changing nCells/n
                                 ptr1DRealNew % dimNames(iDim) = 'nPoint
                                 ptr1DRealNew % dimSizes(iDim) = nPoints
                              end if
                           end do

                           ! Allocate new array size
                           allocate(ptr1DRealNew % array(ptr1DRealNew % 
                           ptr1DRealNew % array(:) = 0.0_RKIND

                           ! Mark the field as non-decomposed, since nPo
                           ptr1DRealNew % isDecomposed = .false.

                           ! Link with previous block
                           if ( associated(block % prev) ) then
                              call mpas_pool_get_field(block % prev % al

                              ptr1DReal % next => ptr1DRealNew
                              ptr1DRealNew % prev => ptr1DReal
                           end if

                           ! Add field to allFields pool
                           call mpas_pool_add_field(block % allFields, p
                        end if
                        block => block % next
                     end do
                  else if ( fieldInfo % nDims == 2 ) then
                     block => domain % blocklist
                     do while ( associated(block) )
                        call mpas_pool_get_field(block % allFields, fiel
                        call mpas_pool_get_dimension(block % dimensions,

                        ! Check for nCells as a dimension, since that's 
                        do iDim = 1, fieldInfo % nDims
                           if ( trim(ptr2DReal % dimNames(iDim)) == 'nCe
                                trim(ptr2DReal % dimNames(iDim)) == 'nVe
                              keepField = .true.
                           end if
                        end do

                        if ( keepField ) then
                           ! Need to create a copy of the field, And cha
                           allocate(ptr2DRealNew)
                           call mpas_duplicate_field(ptr2DReal, ptr2DRea

                           ptr2DRealNew % fieldName = trim(ptr2DReal % f
                           ptr2DRealNew % outputFieldName = ptr2DRealNew
                           PWAM_DEBUG_WRITE(' -- New Name: ' // trim(ptr

                           if ( ptr2DRealNew % isVarArray ) then
                              do iConst = 1, size(ptr2DRealNew % constit
                                 ptr2DRealNew % constituentNames(iConst)
                                                                        
                              end do
                           end if


                           ! Add input name to input name pool, with a v
                           call mpas_pool_add_config(AMInputFields, trim

                           ! Deallocate array, so we can resize it.
                           deallocate(ptr2DRealNew % array)

                           ! Swap out nCells with nPoints
                           do iDim = 1, fieldInfo % nDims
                              if ( trim(ptr2DRealNew % dimNames(iDim)) =
                                   trim(ptr2DRealNew % dimNames(iDim)) =
                                 PWAM_DEBUG_WRITE(' -- Changing nCells/n
                                 ptr2DRealNew % dimNames(iDim) = 'nPoint
                                 ptr2DRealNew % dimSizes(iDim) = nPoints
                              end if
                           end do

                           ! Allocate new array size
                           allocate(ptr2DRealNew % array(ptr2DRealNew % 
                           ptr2DRealNew % array(:, :) = 0.0_RKIND

                           ! Mark the field as non-decomposed, since nPo
                           ptr2DRealNew % isDecomposed = .false.

                           ! Link with previous block
                           if ( associated(block % prev) ) then
                              call mpas_pool_get_field(block % prev % al

                              ptr2DReal % next => ptr2DRealNew
                              ptr2DRealNew % prev => ptr2DReal
                           end if

                           ! Add field to allFields pool
                           call mpas_pool_add_field(block % allFields, p
                        end if
                        block => block % next
                     end do
                  else if ( fieldInfo % nDims == 3 ) then
                     block => domain % blocklist
                     do while ( associated(block) )
                        call mpas_pool_get_field(block % allFields, fiel
                        call mpas_pool_get_dimension(block % dimensions,

                        ! Check for nCells as a dimension, since that's 
                        do iDim = 1, fieldInfo % nDims
                           if ( trim(ptr3DReal % dimNames(iDim)) == 'nCe
                                trim(ptr3DReal % dimNames(iDim)) == 'nVe
                              keepField = .true.
                           end if
                        end do

                        if ( keepField ) then
                           ! Need to create a copy of the field, And cha
                           allocate(ptr3DRealNew)
                           call mpas_duplicate_field(ptr3DReal, ptr3DRea

                           ptr3DRealNew % fieldName = trim(ptr3DReal % f
                           ptr3DRealNew % outputFieldName = ptr3DRealNew
                           PWAM_DEBUG_WRITE(' -- New Name: ' // trim(ptr

                           if ( ptr3DRealNew % isVarArray ) then
                              do iConst = 1, size(ptr3DRealNew % constit
                                 ptr3DRealNew % constituentNames(iConst)
                                                                        
                              end do
                           end if

                           ! Add input name to input name pool, with a v
                           call mpas_pool_add_config(AMInputFields, trim

                           ! Deallocate array, so we can resize it.
                           deallocate(ptr3DRealNew % array)

                           ! Swap out nCells with nPoints
                           do iDim = 1, fieldInfo % nDims
                              if ( trim(ptr3DRealNew % dimNames(iDim)) =
                                   trim(ptr3DRealNew % dimNames(iDim)) =
                                 PWAM_DEBUG_WRITE(' -- Changing nCells/n
                                 ptr3DRealNew % dimNames(iDim) = 'nPoint
                                 ptr3DRealNew % dimSizes(iDim) = nPoints
                              end if
                           end do

                           ! Allocate new array size
                           allocate(ptr3DRealNew % array(ptr3DRealNew % 
                                                         ptr3DRealNew % 
                           ptr3DRealNew % array(:, :, :) = 0.0_RKIND

                           ! Mark the field as non-decomposed, since nPo
                           ptr3DRealNew % isDecomposed = .false.

                           ! Link with previous block
                           if ( associated(block % prev) ) then
                              call mpas_pool_get_field(block % prev % al

                              ptr3DReal % next => ptr3DRealNew
                              ptr3DRealNew % prev => ptr3DReal
                           end if

                           ! Add field to allFields pool
                           call mpas_pool_add_field(block % allFields, p
                        end if
                        block => block % next
                     end do
                  else if ( fieldInfo % nDims == 4 ) then
                     block => domain % blocklist
                     do while ( associated(block) )
                        call mpas_pool_get_field(block % allFields, fiel
                        call mpas_pool_get_dimension(block % dimensions,

                        ! Check for nCells as a dimension, since that's 
                        do iDim = 1, fieldInfo % nDims
                           if ( trim(ptr4DReal % dimNames(iDim)) == 'nCe
                                trim(ptr4DReal % dimNames(iDim)) == 'nVe
                              keepField = .true.
                           end if
                        end do

                        if ( keepField ) then
                           ! Need to create a copy of the field, And cha
                           allocate(ptr4DRealNew)
                           call mpas_duplicate_field(ptr4DReal, ptr4DRea

                           ptr4DRealNew % fieldName = trim(ptr4DReal % f
                           ptr4DRealNew % outputFieldName = ptr4DRealNew
                           PWAM_DEBUG_WRITE(' -- New Name: ' // trim(ptr

                           if ( ptr4DRealNew % isVarArray ) then
                              do iConst = 1, size(ptr4DRealNew % constit
                                 ptr4DRealNew % constituentNames(iConst)
                                                                        
                              end do
                           end if

                           ! Add input name to input name pool, with a v
                           call mpas_pool_add_config(AMInputFields, trim

                           ! Deallocate array, so we can resize it.
                           deallocate(ptr4DRealNew % array)

                           ! Swap out nCells with nPoints
                           do iDim = 1, fieldInfo % nDims
                              if ( trim(ptr4DRealNew % dimNames(iDim)) =
                                   trim(ptr4DRealNew % dimNames(iDim)) =
                                 PWAM_DEBUG_WRITE(' -- Changing nCells/n
                                 ptr4DRealNew % dimNames(iDim) = 'nPoint
                                 ptr4DRealNew % dimSizes(iDim) = nPoints
                              end if
                           end do

                           ! Allocate new array size
                           allocate(ptr4DRealNew % array(ptr4DRealNew % 
                                                         ptr4DRealNew % 
                           ptr4DRealNew % array(:, :, :, :) = 0.0_RKIND

                           ! Mark the field as non-decomposed, since nPo
                           ptr4DRealNew % isDecomposed = .false.

                           ! Link with previous block
                           if ( associated(block % prev) ) then
                              call mpas_pool_get_field(block % prev % al

                              ptr4DReal % next => ptr4DRealNew
                              ptr4DRealNew % prev => ptr4DReal
                           end if

                           ! Add field to allFields pool
                           call mpas_pool_add_field(block % allFields, p
                        end if
                        block => block % next
                     end do
                  else if ( fieldInfo % nDims == 5 ) then
                     block => domain % blocklist
                     do while ( associated(block) )
                        call mpas_pool_get_field(block % allFields, fiel
                        call mpas_pool_get_dimension(block % dimensions,

                        ! Check for nCells as a dimension, since that's 
                        do iDim = 1, fieldInfo % nDims
                           if ( trim(ptr5DReal % dimNames(iDim)) == 'nCe
                                trim(ptr5DReal % dimNames(iDim)) == 'nVe
                              keepField = .true.
                           end if
                        end do

                        if ( keepField ) then
                           ! Need to create a copy of the field, And cha
                           allocate(ptr5DRealNew)
                           call mpas_duplicate_field(ptr5DReal, ptr5DRea

                           ptr5DRealNew % fieldName = trim(ptr5DReal % f
                           ptr5DRealNew % outputFieldName = ptr5DRealNew
                           PWAM_DEBUG_WRITE(' -- New Name: ' // trim(ptr

                           if ( ptr5DRealNew % isVarArray ) then
                              do iConst = 1, size(ptr5DRealNew % constit
                                 ptr5DRealNew % constituentNames(iConst)
                                                                        
                              end do
                           end if

                           ! Add input name to input name pool, with a v
                           call mpas_pool_add_config(AMInputFields, trim

                           ! Deallocate array, so we can resize it.
                           deallocate(ptr5DRealNew % array)

                           ! Swap out nCells with nPoints
                           do iDim = 1, fieldInfo % nDims
                              if ( trim(ptr5DRealNew % dimNames(iDim)) =
                                   trim(ptr5DRealNew % dimNames(iDim)) =
                                 PWAM_DEBUG_WRITE(' -- Changing nCells/n
                                 ptr5DRealNew % dimNames(iDim) = 'nPoint
                                 ptr5DRealNew % dimSizes(iDim) = nPoints
                              end if
                           end do

                           ! Allocate new array size
                           allocate(ptr5DRealNew % array( ptr5DRealNew %
                                                          ptr5DRealNew %
                                                          ptr5DRealNew %
                           ptr5DRealNew % array(:, :, :, :, :) = 0.0_RKI

                           ! Mark the field as non-decomposed, since nPo
                           ptr5DRealNew % isDecomposed = .false.

                           ! Link with previous block
                           if ( associated(block % prev) ) then
                              call mpas_pool_get_field(block % prev % al

                              ptr5DReal % next => ptr5DRealNew
                              ptr5DRealNew % prev => ptr5DReal
                           end if

                           ! Add field to allFields pool
                           call mpas_pool_add_field(block % allFields, p
                        end if
                        block => block % next
                     end do
                  end if
               else if ( fieldInfo % fieldType == MPAS_POOL_INTEGER ) th
                  if ( fieldInfo % nDims == 0 ) then
                     ! Can't compute stats for 0D integer...
                  else if ( fieldInfo % nDims == 1 ) then
                     block => domain % blocklist
                     do while ( associated(block) )
                        call mpas_pool_get_field(block % allFields, fiel
                        call mpas_pool_get_dimension(block % dimensions,

                        ! Check for nCells as a dimension, since that's 
                        do iDim = 1, fieldInfo % nDims
                           if ( trim(ptr1DInt % dimNames(iDim)) == 'nCel
                                trim(ptr1DInt % dimNames(iDim)) == 'nVer
                              keepField = .true.
                           end if
                        end do

                        if ( keepField ) then
                           ! Need to create a copy of the field, And cha
                           allocate(ptr1DIntNew)
                           call mpas_duplicate_field(ptr1DInt, ptr1DIntN

                           ptr1DIntNew % fieldName = trim(ptr1DInt % fie
                           ptr1DIntNew % outputFieldName = ptr1DIntNew %
                           PWAM_DEBUG_WRITE(' -- New Name: ' // trim(ptr

                           if ( ptr1DIntNew % isVarArray ) then
                              do iConst = 1, size(ptr1DIntNew % constitu
                                 ptr1DIntNew % constituentNames(iConst) 
                                                                        
                              end do
                           end if

                           ! Add input name to input name pool, with a v
                           call mpas_pool_add_config(AMInputFields, trim

                           ! Deallocate array, so we can resize it.
                           deallocate(ptr1DIntNew % array)

                           ! Swap out nCells with nPoints
                           do iDim = 1, fieldInfo % nDims
                              if ( trim(ptr1DIntNew % dimNames(iDim)) ==
                                   trim(ptr1DIntNew % dimNames(iDim)) ==
                                 PWAM_DEBUG_WRITE(' -- Changing nCells/n
                                 ptr1DIntNew % dimNames(iDim) = 'nPoints
                                 ptr1DIntNew % dimSizes(iDim) = nPoints
                              end if
                           end do

                           ! Allocate new array size
                           allocate(ptr1DIntNew % array(ptr1DIntNew % di
                           ptr1DIntNew % array(:) = 0

                           ! Mark the field as non-decomposed, since nPo
                           ptr1DIntNew % isDecomposed = .false.

                           ! Link with previous block
                           if ( associated(block % prev) ) then
                              call mpas_pool_get_field(block % prev % al

                              ptr1DInt % next => ptr1DIntNew
                              ptr1DIntNew % prev => ptr1DInt
                           end if

                           ! Add field to allFields pool
                           call mpas_pool_add_field(block % allFields, p
                        end if
                        block => block % next
                     end do
                  else if ( fieldInfo % nDims == 2 ) then
                     block => domain % blocklist
                     do while ( associated(block) )
                        call mpas_pool_get_field(block % allFields, fiel
                        call mpas_pool_get_dimension(block % dimensions,

                        ! Check for nCells as a dimension, since that's 
                        do iDim = 1, fieldInfo % nDims
                           if ( trim(ptr2DInt % dimNames(iDim)) == 'nCel
                                trim(ptr2DInt % dimNames(iDim)) == 'nVer
                              keepField = .true.
                           end if
                        end do

                        if ( keepField ) then
                           ! Need to create a copy of the field, And cha
                           allocate(ptr2DIntNew)
                           call mpas_duplicate_field(ptr2DInt, ptr2DIntN

                           ptr2DIntNew % fieldName = trim(ptr2DInt % fie
                           ptr2DIntNew % outputFieldName = ptr2DIntNew %
                           PWAM_DEBUG_WRITE(' -- New Name: ' // trim(ptr

                           if ( ptr2DIntNew % isVarArray ) then
                              do iConst = 1, size(ptr2DIntNew % constitu
                                 ptr2DIntNew % constituentNames(iConst) 
                                                                        
                              end do
                           end if

                           ! Add input name to input name pool, with a v
                           call mpas_pool_add_config(AMInputFields, trim

                           ! Deallocate array, so we can resize it.
                           deallocate(ptr2DIntNew % array)

                           ! Swap out nCells with nPoints
                           do iDim = 1, fieldInfo % nDims
                              if ( trim(ptr2DIntNew % dimNames(iDim)) ==
                                   trim(ptr2DIntNew % dimNames(iDim)) ==
                                 PWAM_DEBUG_WRITE(' -- Changing nCells/n
                                 ptr2DIntNew % dimNames(iDim) = 'nPoints
                                 ptr2DIntNew % dimSizes(iDim) = nPoints
                              end if
                           end do

                           ! Allocate new array size
                           allocate(ptr2DIntNew % array(ptr2DIntNew % di
                           ptr2DIntNew % array(:, :) = 0

                           ! Mark the field as non-decomposed, since nPo
                           ptr2DIntNew % isDecomposed = .false.

                           ! Link with previous block
                           if ( associated(block % prev) ) then
                              call mpas_pool_get_field(block % prev % al

                              ptr2DInt % next => ptr2DIntNew
                              ptr2DIntNew % prev => ptr2DInt
                           end if

                           ! Add field to allFields pool
                           call mpas_pool_add_field(block % allFields, p
                        end if
                        block => block % next
                     end do
                  else if ( fieldInfo % nDims == 3 ) then
                     block => domain % blocklist
                     do while ( associated(block) )
                        call mpas_pool_get_field(block % allFields, fiel
                        call mpas_pool_get_dimension(block % dimensions,

                        ! Check for nCells as a dimension, since that's 
                        do iDim = 1, fieldInfo % nDims
                           if ( trim(ptr3DInt % dimNames(iDim)) == 'nCel
                                trim(ptr3DInt % dimNames(iDim)) == 'nVer
                              keepField = .true.
                           end if
                        end do

                        if ( keepField ) then
                           ! Need to create a copy of the field, And cha
                           allocate(ptr3DIntNew)
                           call mpas_duplicate_field(ptr3DInt, ptr3DIntN

                           ptr3DIntNew % fieldName = trim(ptr3DInt % fie
                           ptr3DIntNew % outputFieldName = ptr3DIntNew %
                           PWAM_DEBUG_WRITE(' -- New Name: ' // trim(ptr

                           if ( ptr3DIntNew % isVarArray ) then
                              do iConst = 1, size(ptr3DIntNew % constitu
                                 ptr3DIntNew % constituentNames(iConst) 
                                                                        
                              end do
                           end if

                           ! Add input name to input name pool, with a v
                           call mpas_pool_add_config(AMInputFields, trim

                           ! Deallocate array, so we can resize it.
                           deallocate(ptr3DIntNew % array)

                           ! Swap out nCells with nPoints
                           do iDim = 1, fieldInfo % nDims
                              if ( trim(ptr3DIntNew % dimNames(iDim)) ==
                                   trim(ptr3DIntNew % dimNames(iDim)) ==
                                 PWAM_DEBUG_WRITE(' -- Changing nCells/n
                                 ptr3DIntNew % dimNames(iDim) = 'nPoints
                                 ptr3DIntNew % dimSizes(iDim) = nPoints
                              end if
                           end do

                           ! Allocate new array size
                           allocate(ptr3DIntNew % array(ptr3DIntNew % di
                                    ptr3DIntNew % dimSizes(3)))
                           ptr3DIntNew % array(:, :, :) = 0

                           ! Mark the field as non-decomposed, since nPo
                           ptr3DIntNew % isDecomposed = .false.

                           ! Link with previous block
                           if ( associated(block % prev) ) then
                              call mpas_pool_get_field(block % prev % al

                              ptr3DInt % next => ptr3DIntNew
                              ptr3DIntNew % prev => ptr3DInt
                           end if

                           ! Add field to allFields pool
                           call mpas_pool_add_field(block % allFields, p
                        end if
                        block => block % next
                     end do
                  end if
               end if
            end if
         end do
      end if

      ! Swap fields in the stream
      call mpas_pool_begin_iteration(AMInputFields)
      do while ( mpas_pool_get_next_member(AMInputFields, poolItr) )
         if ( poolItr % memberType == MPAS_POOL_CONFIG ) then
            if ( poolItr % dataType == MPAS_POOL_CHARACTER ) then
               call mpas_pool_get_config(AMInputFields, poolItr % member

               call mpas_stream_mgr_remove_field(domain % streamManager,
               call mpas_stream_mgr_add_field(domain % streamManager, co
            end if
         end if
      end do

      call mpas_pool_add_subpool(domain % blocklist % structs, trim(AMNa
      nullify(AMInputFields)

   end subroutine seaice_bootstrap_pointwise_stats!}}}

!***********************************************************************
!
!  routine seaice_init_pointwise_stats
!
!> \brief   Initialize MPAS-Seaice analysis member
!> \author  Mark Petersen (adapted for MPAS-seaice by Adrian K. Turner)
!> \date    Jan 2016
!> \details
!>  This routine conducts all initializations required for the
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_init_pointwise_stats(domain, instance, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character(len=*), intent(in) :: instance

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

      type (dm_info) :: dminfo
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: pointPool

      integer, pointer :: nCells, nCellsSolve, nVertices, nVerticesSolve
      integer :: iCell, iVertex, iPoint, i
      integer, dimension(:), pointer :: indexToCellID,pointCellGlobalID,
      integer, dimension(:), pointer :: indexToVertexID,pointVertexGloba

      err = 0

      dminfo = domain % dminfo

      call mpas_pool_get_dimension(domain % blocklist % dimensions, 'nPo

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)

         call mpas_pool_get_subpool(block % structs, 'pointLocations', p

         call mpas_pool_get_dimension(block % dimensions, 'nCells', nCel
         call mpas_pool_get_dimension(block % dimensions, 'nCellsSolve',
         call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCell
         call mpas_pool_get_array(pointPool, 'pointCellGlobalID', pointC
         call mpas_pool_get_array(pointPool, 'pointCellLocalID', pointCe
         call mpas_pool_get_array(pointPool, 'indexToPointCellLocalID', 

         call mpas_pool_get_dimension(block % dimensions, 'nVertices', n
         call mpas_pool_get_dimension(block % dimensions, 'nVerticesSolv
         call mpas_pool_get_array(meshPool, 'indexToVertexID', indexToVe
         call mpas_pool_get_array(pointPool, 'pointVertexGlobalID', poin
         call mpas_pool_get_array(pointPool, 'pointVertexLocalID', point
         call mpas_pool_get_array(pointPool, 'indexToPointVertexLocalID'

         pointCellLocalID = nCells + 1
         indexToPointCellLocalID = 0

         ! Initialize nCells index arrays to record pointwise data.
         i = 0
         do iCell = 1,nCellsSolve
            do iPoint = 1,nPoints
               if (indexToCellID(iCell).eq.pointCellGlobalID(iPoint)) th
                  i = i + 1
                  indexToPointCellLocalID(i) = iPoint
                  pointCellLocalID(iPoint) = iCell
               endif
            end do
         end do

         pointVertexLocalID = nVertices + 1
         indexToPointVertexLocalID = 0

         ! Initialize nVertices index arrays to record pointwise data.
         i = 0
         do iVertex = 1,nVerticesSolve
            do iPoint = 1,nPoints
               if (indexToVertexID(iVertex).eq.pointVertexGlobalID(iPoin
                  i = i + 1
                  indexToPointVertexLocalID(i) = iPoint
                  pointVertexLocalID(iPoint) = iVertex
               endif
            end do
         end do

         block => block % next
      end do

   end subroutine seaice_init_pointwise_stats!}}}

!***********************************************************************
!
!  routine seaice_precompute_pointwise_stats
!
!> \brief   Compute MPAS-Seaice analysis member
!> \author  Mark Petersen (adapted for MPAS-seaice by Adrian K. Turner)
!> \date    Jan 2016
!> \details
!>  This routine conducts all pre-computation required for this
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_precompute_pointwise_stats(domain, instance, timeLe

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character(len=*), intent(in) :: instance

      integer, intent(in) :: timeLevel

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

      err = 0

    end subroutine seaice_precompute_pointwise_stats

!***********************************************************************
!
!  routine seaice_compute_pointwise_stats
!
!> \brief   Compute MPAS-Seaice analysis member
!> \author  Mark Petersen (adapted for MPAS-seaice by Adrian K. Turner)
!> \date    Jan 2016
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_compute_pointwise_stats(domain, instance, timeLevel

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character(len=*), intent(in) :: instance

      integer, intent(in) :: timeLevel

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

      type (dm_info) :: dminfo
      type (block_type), pointer :: block

      integer, pointer :: nPoints, nCells, maxDim
      integer :: iPoint, i
      integer, dimension(:), pointer :: pointCellGlobalID, pointCellLoca

      character (len=*), parameter :: AMName = 'pointwiseStats'

      type(field0DReal), pointer :: ptr0DReal1
      type(field1DReal), pointer :: ptr1DReal1
      type(field2DReal), pointer :: ptr2DReal1
      type(field3DReal), pointer :: ptr3DReal1
      type(field4DReal), pointer :: ptr4DReal1
      type(field5DReal), pointer :: ptr5DReal1

      real (kind=RKIND), pointer :: ptr0DReal2
      real (kind=RKIND), dimension(:), pointer :: ptr1DReal2
      real (kind=RKIND), dimension(:, :), pointer :: ptr2DReal2
      real (kind=RKIND), dimension(:, :, :), pointer :: ptr3DReal2
      real (kind=RKIND), dimension(:, :, :, :), pointer :: ptr4DReal2
      real (kind=RKIND), dimension(:, :, :, :, :), pointer :: ptr5DReal2

      type(field0DInteger), pointer :: ptr0DInt1
      type(field1DInteger), pointer :: ptr1DInt1
      type(field2DInteger), pointer :: ptr2DInt1
      type(field3DInteger), pointer :: ptr3DInt1

      integer, pointer :: ptr0DInt2
      integer, dimension(:), pointer :: ptr1DInt2
      integer, dimension(:, :), pointer :: ptr2DInt2
      integer, dimension(:, :, :), pointer :: ptr3DInt2

      character (len=StrKIND), pointer :: mappedName
      type (mpas_pool_type), pointer :: AMFieldMapping, pointPool
      type (mpas_pool_iterator_type) :: poolItr
      type (mpas_pool_field_info_type) :: fieldInfo
      integer :: nElements
      integer, dimension(:), pointer :: arrShape

      real (kind=RKIND), dimension(:), pointer :: tempRealArrLocal, temp
      integer, dimension(:), pointer :: tempIntArrLocal, tempIntArrGloba
      integer :: iDim, iElement, iDim1, iDim2, iDim3, iDim4, iDim5
      integer :: fieldTimeLevel

      err = 0

      call mpas_pool_get_subpool(domain % blocklist % structs, trim(AMNa

      call mpas_pool_begin_iteration(AMFieldMapping)

      do while ( mpas_pool_get_next_member(AMFieldMapping, poolItr) )
         if ( poolItr % memberType == MPAS_POOL_CONFIG ) then
            call mpas_pool_get_config(AMFieldMapping, poolItr % memberNa
            call mpas_pool_get_field_info(domain % blocklist % allFields
            call mpas_pool_get_dimension(domain % blocklist % dimensions
            nElements = 0

            ! Set field time level, for retrieving the correct time leve
            if ( fieldInfo % nTimeLevels < timeLevel ) then
               fieldTimeLevel = 1
            else
               fieldTimeLevel = timeLevel
            end if

            PWAM_DEBUG_WRITE(' -- Building pointer')
            ! Get pointer to field in the first block, to store processo
            if ( fieldInfo % fieldType == MPAS_POOL_REAL ) then
               if ( fieldInfo % nDims == 0 ) then
               else if ( fieldInfo % nDims == 1 ) then
                  call mpas_pool_get_array(domain % blocklist % allField
                  ptr1DReal2(:) = 0.0_RKIND
                  nElements = size(ptr1DReal2)
               else if ( fieldInfo % nDims == 2 ) then
                  call mpas_pool_get_array(domain % blocklist % allField
                  ptr2DReal2(:, :) = 0.0_RKIND
                  nElements = size(ptr2DReal2)
               else if ( fieldInfo % nDims == 3 ) then
                  call mpas_pool_get_array(domain % blocklist % allField
                  ptr3DReal2(:, :, :) = 0.0_RKIND
                  nElements = size(ptr3DReal2)
               else if ( fieldInfo % nDims == 4 ) then
                  call mpas_pool_get_array(domain % blocklist % allField
                  ptr4DReal2(:, :, :, :) = 0.0_RKIND
                  nElements = size(ptr4DReal2)
               else if ( fieldInfo % nDims == 5 ) then
                  call mpas_pool_get_array(domain % blocklist % allField
                  ptr5DReal2(:, :, :, :, :) = 0.0_RKIND
                  nElements = size(ptr5DReal2)
               end if
            else if ( fieldInfo % fieldType == MPAS_POOL_INTEGER ) then
               if ( fieldInfo % nDims == 0 ) then
               else if ( fieldInfo % nDims == 1 ) then
                  call mpas_pool_get_array(domain % blocklist % allField
                  ptr1DInt2(:) = 0
                  nElements = size(ptr1DInt2)
               else if ( fieldInfo % nDims == 2 ) then
                  call mpas_pool_get_array(domain % blocklist % allField
                  ptr2DInt2(:, :) = 0
                  nElements = size(ptr2DInt2)
               else if ( fieldInfo % nDims == 3 ) then
                  call mpas_pool_get_array(domain % blocklist % allField
                  ptr3DInt2(:, :, :) = 0
                  nElements = size(ptr3DInt2)
               end if
            end if

            ! Accumulate point data into the first block's field
            PWAM_DEBUG_WRITE(' -- Accumulating field pointer ' // trim(p
            block => domain % blocklist
            do while ( associated(block) )
               call mpas_pool_get_subpool(block % structs, 'pointLocatio

               if ( fieldInfo % fieldType == MPAS_POOL_REAL ) then
                  if ( fieldInfo % nDims == 0 ) then
                     ! Can't do 0D reals currently...
                  else if ( fieldInfo % nDims == 1 ) then

                     call mpas_pool_get_field(block % allFields, poolItr

                     do iDim = 1, fieldInfo % nDims
                        if (trim(ptr1DReal1 % dimNames(iDim)) == "nCells
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointCel
                        else if (trim(ptr1DReal1 % dimNames(iDim)) == "n
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointVer
                        end if
                     enddo ! iDim

                     do iPoint = 1, nPoints
                        if ( pointLocalElementID(iPoint) < maxDim + 1 ) 
                           ptr1DReal2(iPoint) = ptr1DReal1 % array( poin
                        end if
                     end do

                  else if ( fieldInfo % nDims == 2 ) then

                     call mpas_pool_get_field(block % allFields, poolItr

                     do iDim = 1, fieldInfo % nDims
                        if (trim(ptr2DReal1 % dimNames(iDim)) == "nCells
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointCel
                        else if (trim(ptr2DReal1 % dimNames(iDim)) == "n
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointVer
                        end if
                     enddo ! iDim

                     do iPoint = 1, nPoints
                        if ( pointLocalElementID(iPoint) < maxDim + 1 ) 
                           ptr2DReal2(:, iPoint) = ptr2DReal1 % array(:,
                        end if
                     end do

                  else if ( fieldInfo % nDims == 3 ) then

                     call mpas_pool_get_field(block % allFields, poolItr

                     do iDim = 1, fieldInfo % nDims
                        if (trim(ptr3DReal1 % dimNames(iDim)) == "nCells
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointCel
                        else if (trim(ptr3DReal1 % dimNames(iDim)) == "n
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointVer
                        end if
                     enddo ! iDim

                     do iPoint = 1, nPoints
                        if ( pointLocalElementID(iPoint) < maxDim + 1 ) 
                           ptr3DReal2(:, :, iPoint) = ptr3DReal1 % array
                        end if
                     end do

                  else if ( fieldInfo % nDims == 4 ) then

                     call mpas_pool_get_field(block % allFields, poolItr

                     do iDim = 1, fieldInfo % nDims
                        if (trim(ptr4DReal1 % dimNames(iDim)) == "nCells
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointCel
                        else if (trim(ptr4DReal1 % dimNames(iDim)) == "n
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointVer
                        end if
                     enddo ! iDim

                     do iPoint = 1, nPoints
                        if ( pointLocalElementID(iPoint) < maxDim + 1 ) 
                           ptr4DReal2(:, :, :, iPoint) = ptr4DReal1 % ar
                        end if
                     end do

                  else if ( fieldInfo % nDims == 5 ) then

                     call mpas_pool_get_field(block % allFields, poolItr

                     do iDim = 1, fieldInfo % nDims
                        if (trim(ptr5DReal1 % dimNames(iDim)) == "nCells
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointCel
                        else if (trim(ptr5DReal1 % dimNames(iDim)) == "n
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointVer
                        end if
                     enddo ! iDim

                     do iPoint = 1, nPoints
                        if ( pointLocalElementID(iPoint) < maxDim + 1 ) 
                           ptr5DReal2(:, :, :, :, iPoint) = ptr5DReal1 %
                        end if
                     end do

                  end if
               else if ( fieldInfo % fieldType == MPAS_POOL_INTEGER ) th
                  if ( fieldInfo % nDims == 0 ) then
                     ! Can't do 0D ints currently...
                  else if ( fieldInfo % nDims == 1 ) then

                     call mpas_pool_get_field(block % allFields, poolItr

                     do iDim = 1, fieldInfo % nDims
                        if (trim(ptr1DInt1 % dimNames(iDim)) == "nCells"
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointCel
                        else if (trim(ptr1DInt1 % dimNames(iDim)) == "nV
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointVer
                        end if
                     enddo ! iDim

                     do iPoint = 1, nPoints
                        if ( pointLocalElementID(iPoint) < maxDim + 1 ) 
                           ptr1DInt2(iPoint) = ptr1DInt1 % array( pointL
                        end if
                     end do

                  else if ( fieldInfo % nDims == 2 ) then

                     call mpas_pool_get_field(block % allFields, poolItr

                     do iDim = 1, fieldInfo % nDims
                        if (trim(ptr2DInt1 % dimNames(iDim)) == "nCells"
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointCel
                        else if (trim(ptr2DInt1 % dimNames(iDim)) == "nV
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointVer
                        end if
                     enddo ! iDim

                     do iPoint = 1, nPoints
                        if ( pointLocalElementID(iPoint) < maxDim + 1 ) 
                           ptr2DInt2(:, iPoint) = ptr2DInt1 % array(:, p
                        end if
                     end do

                  else if ( fieldInfo % nDims == 3 ) then

                     call mpas_pool_get_field(block % allFields, poolItr

                     do iDim = 1, fieldInfo % nDims
                        if (trim(ptr3DInt1 % dimNames(iDim)) == "nCells"
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointCel
                        else if (trim(ptr3DInt1 % dimNames(iDim)) == "nV
                           call mpas_pool_get_dimension(block % dimensio
                           call mpas_pool_get_array(pointPool, 'pointVer
                        end if
                     enddo ! iDim

                     do iPoint = 1, nPoints
                        if ( pointLocalElementID(iPoint) < maxDim + 1 ) 
                           ptr3DInt2(:, :, iPoint) = ptr3DInt1 % array(:
                        end if
                     end do

                  end if
               end if
               block => block % next
            end do

            PWAM_DEBUG_WRITE(' -- Reducing field ' // trim(poolItr % mem
            ! Need to sum field across processors
            if ( fieldInfo % fieldType == MPAS_POOL_REAL ) then
               allocate( tempRealArrLocal(nElements) )
               allocate( tempRealArrGlobal(nElements) )
               if ( fieldInfo % nDims == 0 ) then
               else if ( fieldInfo % nDims == 1 ) then
                  ! Pack local array
                  iElement = 1
                  do iDim1 = 1, size(ptr1DReal2, dim=1)
                     tempRealArrLocal(iElement) = ptr1DReal2(iDim1)

                     iElement = iElement + 1
                  end do

                  call mpas_dmpar_sum_real_array(domain % dminfo, nEleme

                  ! Unpack global array
                  iElement = 1
                  do iDim1 = 1, size(ptr1DReal2, dim=1)
                     ptr1DReal2(iDim1) = tempRealArrGlobal(iElement)
                     iElement = iElement + 1
                  end do
               else if ( fieldInfo % nDims == 2 ) then
                  ! Pack local array
                  iElement = 1
                  do iDim1 = 1, size(ptr2DReal2, dim=2)
                     do iDim2 = 1, size(ptr2DReal2, dim=1)
                        tempRealArrLocal(iElement) = ptr2DReal2(iDim2, i

                        iElement = iElement + 1
                     end do
                  end do

                  call mpas_dmpar_sum_real_array(domain % dminfo, nEleme

                  ! Unpack global array
                  iElement = 1
                  do iDim1 = 1, size(ptr2DReal2, dim=2)
                     do iDim2 = 1, size(ptr2DReal2, dim=1)
                        ptr2DReal2(iDim2, iDim1) = tempRealArrGlobal(iEl
                        iElement = iElement + 1
                     end do
                  end do
               else if ( fieldInfo % nDims == 3 ) then
                  ! Pack local array
                  iElement = 1
                  do iDim1 = 1, size(ptr3DReal2, dim=3)
                     do iDim2 = 1, size(ptr3DReal2, dim=2)
                        do iDim3 = 1, size(ptr3DReal2, dim=1)
                           tempRealArrLocal(iElement) = ptr3DReal2(iDim3

                           iElement = iElement + 1
                        end do
                     end do
                  end do

                  call mpas_dmpar_sum_real_array(domain % dminfo, nEleme

                  ! Unpack global array
                  iElement = 1
                  do iDim1 = 1, size(ptr3DReal2, dim=3)
                     do iDim2 = 1, size(ptr3DReal2, dim=2)
                        do iDim3 = 1, size(ptr3DReal2, dim=1)
                           ptr3DReal2(iDim3, iDim2, iDim1) = tempRealArr
                           iElement = iElement + 1
                        end do
                     end do
                  end do
               else if ( fieldInfo % nDims == 4 ) then
                  ! Pack local array
                  iElement = 1
                  do iDim1 = 1, size(ptr4DReal2, dim=4)
                     do iDim2 = 1, size(ptr4DReal2, dim=3)
                        do iDim3 = 1, size(ptr4DReal2, dim=2)
                           do iDim4 = 1, size(ptr4DReal2, dim=1)
                              tempRealArrLocal(iElement) = ptr4DReal2(iD

                              iElement = iElement + 1
                           end do
                        end do
                     end do
                  end do

                  call mpas_dmpar_sum_real_array(domain % dminfo, nEleme

                  ! Unpack global array
                  iElement = 1
                  do iDim1 = 1, size(ptr4DReal2, dim=4)
                     do iDim2 = 1, size(ptr4DReal2, dim=3)
                        do iDim3 = 1, size(ptr4DReal2, dim=2)
                           do iDim4 = 1, size(ptr4DReal2, dim=1)
                              ptr4DReal2(iDim4, iDim3, iDim2, iDim1) = t
                              iElement = iElement + 1
                           end do
                        end do
                     end do
                  end do
               else if ( fieldInfo % nDims == 5 ) then
                  ! Pack local array
                  iElement = 1
                  do iDim1 = 1, size(ptr5DReal2, dim=5)
                     do iDim2 = 1, size(ptr5DReal2, dim=4)
                        do iDim3 = 1, size(ptr5DReal2, dim=3)
                           do iDim4 = 1, size(ptr5DReal2, dim=2)
                              do iDim5 = 1, size(ptr5DReal2, dim=1)
                                 tempRealArrLocal(iElement) = ptr5DReal2

                                 iElement = iElement + 1
                              end do
                           end do
                        end do
                     end do
                  end do

                  call mpas_dmpar_sum_real_array(domain % dminfo, nEleme

                  ! Unpack global array
                  iElement = 1
                  do iDim1 = 1, size(ptr5DReal2, dim=5)
                     do iDim2 = 1, size(ptr5DReal2, dim=4)
                        do iDim3 = 1, size(ptr5DReal2, dim=3)
                           do iDim4 = 1, size(ptr5DReal2, dim=2)
                              do iDim5 = 1, size(ptr5DReal2, dim=1)
                                 ptr5DReal2(iDim5, iDim4, iDim3, iDim2, 
                                 iElement = iElement + 1
                              end do
                           end do
                        end do
                     end do
                  end do
               end if
               deallocate( tempRealArrLocal )
               deallocate( tempRealArrGlobal )
            else if ( fieldInfo % fieldType == MPAS_POOL_INTEGER ) then
               allocate( tempIntArrLocal(nElements) )
               allocate( tempIntArrGlobal(nElements) )
               if ( fieldInfo % nDims == 0 ) then
               else if ( fieldInfo % nDims == 1 ) then
                  ! Pack local array
                  iElement = 1
                  do iDim1 = 1, size(ptr1DInt2, dim=1)
                     tempIntArrLocal(iElement) = ptr1DInt2(iDim1)

                     iElement = iElement + 1
                  end do

                  call mpas_dmpar_sum_int_array(domain % dminfo, nElemen

                  ! Unpack global array
                  iElement = 1
                  do iDim1 = 1, size(ptr1DInt2, dim=1)
                     ptr1DInt2(iDim1) = tempIntArrGlobal(iElement)
                     iElement = iElement + 1
                  end do
               else if ( fieldInfo % nDims == 2 ) then
                  ! Pack local array
                  iElement = 1
                  do iDim1 = 1, size(ptr2DInt2, dim=2)
                     do iDim2 = 1, size(ptr2DInt2, dim=1)
                        tempIntArrLocal(iElement) = ptr2DInt2(iDim2, iDi

                        iElement = iElement + 1
                     end do
                  end do

                  call mpas_dmpar_sum_int_array(domain % dminfo, nElemen

                  ! Unpack global array
                  iElement = 1
                  do iDim1 = 1, size(ptr2DInt2, dim=2)
                     do iDim2 = 1, size(ptr2DInt2, dim=1)
                        ptr2DInt2(iDim2, iDim1) = tempIntArrGlobal(iElem
                        iElement = iElement + 1
                     end do
                  end do
               else if ( fieldInfo % nDims == 3 ) then
                  ! Pack local array
                  iElement = 1
                  do iDim1 = 1, size(ptr3DInt2, dim=3)
                     do iDim2 = 1, size(ptr3DInt2, dim=2)
                        do iDim3 = 1, size(ptr3DInt2, dim=1)
                           tempIntArrLocal(iElement) = ptr3DInt2(iDim3, 

                           iElement = iElement + 1
                        end do
                     end do
                  end do

                  call mpas_dmpar_sum_int_array(domain % dminfo, nElemen

                  ! Unpack global array
                  iElement = 1
                  do iDim1 = 1, size(ptr3DInt2, dim=3)
                     do iDim2 = 1, size(ptr3DInt2, dim=2)
                        do iDim3 = 1, size(ptr3DInt2, dim=1)
                           ptr3DInt2(iDim3, iDim2, iDim1) = tempIntArrGl
                           iElement = iElement + 1
                        end do
                     end do
                  end do
               end if
               deallocate( tempIntArrLocal )
               deallocate( tempIntArrGlobal )
            end if
            PWAM_DEBUG_WRITE(' -- Completed field ' // trim(poolItr % me
         end if
      end do

    end subroutine seaice_compute_pointwise_stats!}}}

!***********************************************************************
!
!  routine seaice_restart_pointwise_stats
!
!> \brief   Save restart for MPAS-Seaice analysis member
!> \author  Mark Petersen (adapted for MPAS-seaice by Adrian K. Turner)
!> \date    Jan 2016
!> \details
!>  This routine conducts computation required to save a restart state
!>  for the MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_restart_pointwise_stats(domain, instance, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character(len=*), intent(in) :: instance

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

      err = 0

   end subroutine seaice_restart_pointwise_stats!}}}

!***********************************************************************
!
!  routine seaice_finalize_pointwise_stats
!
!> \brief   Finalize MPAS-Seaice analysis member
!> \author  Mark Petersen (adapted for MPAS-seaice by Adrian K. Turner)
!> \date    Jan 2016
!> \details
!>  This routine conducts all finalizations required for this
!>  MPAS-Seaice analysis member.
!
!-----------------------------------------------------------------------

   subroutine seaice_finalize_pointwise_stats(domain, instance, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      character(len=*), intent(in) :: instance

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

      err = 0

   end subroutine seaice_finalize_pointwise_stats!}}}

end module seaice_pointwise_stats

! vim: foldmethod=marker
