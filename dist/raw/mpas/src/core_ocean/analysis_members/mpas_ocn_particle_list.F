! Copyright (c) 2014,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_particle_list
!
!> \brief Particle framework
!> \author Phillip Wolfram
!> \date   04/10/2014
!> \details
!>  This module contains a general definition of particles which can be
!>  used in implementation of Lagrangian Particles Tracking.
!-----------------------------------------------------------------------
#define COMMA ,
#ifdef MPAS_DEBUG
#define LIGHT_DEBUG_WRITE(Z)   print *, Z
#define LIGHT_DEBUG_ALL_WRITE(Z)  print *, Z
#else
#define LIGHT_DEBUG_WRITE(Z)  ! print *, Z
#define LIGHT_DEBUG_ALL_WRITE(Z) ! print *, Z
#endif

#define LIGHT_ERROR_WRITE(Z)  print *, Z
#define LIGHT_WARNING_WRITE(Z)  print *, Z

module ocn_particle_list

  ! declare general packages used
#ifdef _MPI
  use mpi
#endif
  use mpas_kind_types
  use mpas_io_units
  use mpas_derived_types
  use mpas_dmpar
  use mpas_block_decomp
  use mpas_pool_routines
  use mpas_timer

  ! blanket statments to restrict implicit module's scope
  implicit none
  private

  ! mpi defines
#ifdef _MPI
   integer, parameter :: MPI_INTEGERKIND = MPI_INTEGER
   integer, parameter :: MPI_2INTEGERKIND = MPI_2INTEGER

#ifdef SINGLE_PRECISION
   integer, parameter :: MPI_REALKIND = MPI_REAL
   integer, parameter :: MPI_2REALKIND = MPI_2REAL
#else
   integer, parameter :: MPI_REALKIND = MPI_DOUBLE_PRECISION
   integer, parameter :: MPI_2REALKIND = MPI_2DOUBLE_PRECISION
#endif
#endif

  ! custom structures defined in mpas_grid_types

  ! define private interfaces

  ! add routines
  interface add_halo_data_to_particle_list
    !(particlelist, dataName, data)
    module procedure add_halo_data_to_particle_list_1Dreal
    module procedure add_halo_data_to_particle_list_1Dint
  end interface

  interface add_halo_data_to_particle_list_array
    module procedure add_halo_data_to_particle_list_1Dreal_array
    module procedure add_halo_data_to_particle_list_1Dint_array
  end interface

! interface add_nonhalo_data_to_particle_list
!   !(particlelist, dataName, data)
!   module procedure add_nonhalo_data_to_particle_list_1Dreal
!   module procedure add_nonhalo_data_to_particle_list_1Dint
! end interface

! interface add_nonhalo_data_to_particle_list_array
!   module procedure add_nonhalo_data_to_particle_list_1Dreal_array
!   module procedure add_nonhalo_data_to_particle_list_1Dint_array
! end interface

  ! get routines
  interface get_halo_data_from_particle_list
    !(particlelist, dataName, data)
    module procedure get_halo_data_from_particle_list_1Dreal
    module procedure get_halo_data_from_particle_list_1Dint
  end interface

  interface get_halo_data_from_particle_list_array
    module procedure get_halo_data_from_particle_list_1Dreal_array
    module procedure get_halo_data_from_particle_list_1Dint_array
  end interface

! interface get_nonhalo_data_from_particle_list
!   !(particlelist, dataName, data)
!   module procedure  get_nonhalo_data_from_particle_list_1Dreal
!   module procedure  get_nonhalo_data_from_particle_list_1Dint
! end interface

! interface get_nonhalo_data_from_particle_list_array
!   !(particlelist, dataName, data)
!   module procedure  get_nonhalo_data_from_particle_list_1Dreal_array
!   module procedure  get_nonhalo_data_from_particle_list_1Dint_array
! end interface

  !-----------------------------------------------------------------
  ! public routines and interfaces
  !-----------------------------------------------------------------
  ! define publically accessible subroutines, functions, interfaces
  public :: mpas_particle_list_build_and_assign_particle_list
  public :: mpas_particle_list_destroy_particle_list, mpas_particle_list
  public :: mpas_particle_list_build_computation_halos, mpas_particle_li
  public :: mpas_particle_list_update_particle_block
  public :: mpas_particle_list_update_halos_start, mpas_particle_list_up
  public :: mpas_particle_list_transfer_particles_from_block_to_named_bl
  public :: mpas_particle_list_write_halo_data !, mpas_particle_list_wri
  public :: mpas_particle_list_test_neighscalc, mpas_particle_list_test_
  public :: mpas_particle_list_test_num_current_particlelist
  public :: mpas_particle_list_self_union_halo_lists

  ! subroutine / function definition
contains

!***********************************************************************
!
!  routine mpas_particle_list_build_and_assign_particle_list
!
!> \brief   Allocates particles for initialization
!> \author  Phillip Wolfram
!> \date    07/01/2014
!> \details
!>  This routine builds and allocates particlces following initalization
!
!-----------------------------------------------------------------------
   subroutine mpas_particle_list_build_and_assign_particle_list(domain,e
     implicit none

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

     type (domain_type), intent(in) :: domain

     !-----------------------------------------------------------------
     !
     ! output variables
     !
     !-----------------------------------------------------------------

     integer, intent(out) :: err !< Output: error flag

     err = 0
     ! build / allocate the listPLSend, setting ioProc (currentBlock rea
     call build_block_particlelists(domain, err)
#ifdef MPAS_DEBUG
     LIGHT_DEBUG_ALL_WRITE('finished build_block_particlelists 1')
     call MPI_Barrier(domain % dminfo % comm, err)
#endif

     ! read in data from netCDF-injected data structures
     ! nonhalo-data is diagnostic
     call read_haloData(domain, err)
#ifdef MPAS_DEBUG
     LIGHT_DEBUG_ALL_WRITE('finished read_haloData 1')
     call MPI_Barrier(domain % dminfo % comm, err)
#endif

     ! currently there is no nonhalo data
     !! note that nonhalo data is just initialized with 0
     !! values are not imported from netCDF input file
     !call read_nonhaloData(domain, err)
#ifdef MPAS_DEBUG
     !LIGHT_DEBUG_ALL_WRITE('finished read_nonhaloData 1')
     !call MPI_Barrier(domain % dminfo % comm, err)

     !call mpas_particle_list_test_num_current_particlelist(domain)
     !LIGHT_DEBUG_ALL_WRITE('finished test in mpas_particle_list_build_a
     !call MPI_Barrier(domain % dminfo % comm, err)
#endif
     !! test to make sure deallocation is ok before transfer...!{{{
#ifdef MPAS_DEBUG
     LIGHT_DEBUG_ALL_WRITE('    Trying to clear particlelist memory on b
     call clear_block_particlelists(domain,err)
     call build_block_particlelists(domain, err)
     call read_haloData(domain, err)
     !call read_nonhaloData(domain, err)
     call mpas_particle_list_test_num_current_particlelist(domain)
     call test_currentBlock(domain)
     LIGHT_DEBUG_ALL_WRITE('    Rebuilt data structures-- ok')
     call MPI_Barrier(domain % dminfo % comm, err)
#endif
     !}}}
   end subroutine mpas_particle_list_build_and_assign_particle_list !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_particle_list_destroy_particle_list
!
!> \brief MPAS destroy particlelist
!> \author Phillip Wolfram
!> \date   06/27/2014
!> \details
!>  This routine destroys a particlelist, deallocating its memory
!>  including that of all pointers it contains
!
!-----------------------------------------------------------------------
subroutine mpas_particle_list_destroy_particle_list(particlelist) !{{{
  type (mpas_particle_list_type), pointer, intent(in) :: particlelist
  type (mpas_particle_list_type), pointer :: pLCurr, pLCurrTemp

  if(associated(particlelist)) then
    plCurr => particlelist
    do while(associated(plCurr))
      pLCurrTemp => pLCurr
      pLCurr => pLCurr % next
      ! destroy the particle too
      if(associated(pLCurrTemp % particle)) then
        call destroy_particle(pLCurrTemp % particle)
      end if
      deallocate(pLCurrTemp)
    end do
  end if

end subroutine mpas_particle_list_destroy_particle_list !}}}

!***********************************************************************
!
!  routine mpas_particle_list_remove_particles_not_on_current_block
!
!> \brief   Remove particles on block % particlelist that are not on cur
!> \author  Phillip Wolfram
!> \date    07/03/2014
!> \details
!>  This routine removes particles that were transfered strictly for IO.
!>  If the particle's currentBlock is not the same as the current block,
!>  the particle is removed.
!
!-----------------------------------------------------------------------
   subroutine mpas_particle_list_remove_particles_not_on_current_block(d
     implicit none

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

     type (domain_type), intent(in) :: domain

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
     type (block_type), pointer :: block
     type (mpas_particle_list_type), pointer :: particlelist, particleli
     integer :: thisBlock
     integer, pointer :: particleBlock
     integer :: arrayIndex
     !type (mpas_pool_type), pointer :: lagrPartTrackPool
     type (mpas_particle_type), pointer :: particle

     err = 0

     block => domain % blocklist
     do while(associated(block))
       ! for each particle on each block
       particlelist => block % particlelist
       do while(associated(particlelist))
         particle => particlelist % particle
         call mpas_pool_get_array(particle % haloDataPool, 'currentBlock

         if(particleBlock /= block % blockID) then
           ! REMOVE PARTICLE FROM EXISTING PARTICLELIST
           ! remove particle and particle reference from existing partic
           ! 3 cases: head, middle, tail

           call destroy_particle(particle)

           if(associated(particlelist % prev)) then
             particlelisttemp => particlelist % prev
             if (associated(particlelist % next)) then
               ! case of the middle
               particlelisttemp % next => particlelist % next
               particlelisttemp2 => particlelisttemp
               ! want to keep particle memory intact because their point
               ! so just empty the list, don't destroy it and its conten
               particlelisttemp => particlelist % next
               particlelisttemp % prev => particlelisttemp2
               ! just need to remove the single link, particle memory ne
               !deallocate(particlelist % particle)
               deallocate(particlelist)
               ! get next pointer
               particlelist => particlelisttemp
             else
               ! case of tail
               nullify(particlelisttemp % next)
               !deallocate(particlelist % particle)
               deallocate(particlelist)
               ! set back to final
             end if
           else
             if(associated(particlelist % next)) then
               ! case of head, set new head (assumes more than one parti
               particlelisttemp => particlelist % next
               nullify(particlelisttemp % prev)
               block % particlelist => particlelisttemp
               !deallocate(particlelist % particle)
               deallocate(particlelist)
               particlelist => particlelisttemp
             else
               ! case of single link / particle
               !deallocate(particlelist % particle)
               deallocate(particlelist)
               nullify(block % particlelist)
             end if
           end if
         else
           particlelist => particlelist % next
         end if
       end do

       ! this is done for each block because we want processor - process
       block => block % next
     end do

   end subroutine mpas_particle_list_remove_particles_not_on_current_blo

!***********************************************************************
!
!  routine  mpas_particle_list_build_computation_halos
!
!> \brief   Build up necessary info for communication of particle in
!>          halo to neighboring cell during computation step.
!> \author  Phillip Wolfram
!> \date    07/02/2014
!> \details
!>  This routine builds g_compProcNeighs which is the neighboring proces
!>  list needed to process MPI communication, assuming a list of
!>  particlelists is built up corresponding to the processors in this
!>  array.  The end result is that g_compProcNeighs is populated.
!
!-----------------------------------------------------------------------
   subroutine mpas_particle_list_build_computation_halos(domain, err, pr
     implicit none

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
     integer, dimension(:), pointer :: procNeighs

     err = 0

     ! compute the cellOwnerBlock for cells
     ! owning processor can be obtained from
     ! mpas_get_owning_proc in mpas_block_decomp (src/framework)
     call compute_cellOwnerBlock(domain, err)

     ! in order to mediate MPI exchanges, need to determine
     ! 1. list of blockNeighs (global)
     ! stored in block % blockNeighs
     ! basically Neighs are processors who own the halo including itself
     call compute_blockNeighs(domain, err)

     ! 2. list of procNeighs (extracted from blockNeighs, also global)
     ! this information is necessary in order to know where to send data
     ! (this is like a block exchange list for particles)
     ! stored in block % procNeighs
     ! this is just the list of processors who own blockNeighs
     call compute_block_procNeighs(domain, err)

     ! need to aggregate procNeighs to be global for the processor (over
     ! processor), total number of neighboring processors to a particula
     call compute_procNeighs(domain, err, procNeighs)

   end subroutine mpas_particle_list_build_computation_halos !}}}

!***********************************************************************
!
!  routine mpas_particle_list_build_halos
!
!> \brief   Build the IO halo information to transmit particles from the
!>          initial host IO processor to the appropriate currentBlock
!>          processor.
!> \author  Phillip Wolfram
!> \date    07/02/2014
!> \details
!>  This routine builds the IO halo information to transmit  particles
!>  from their initial host IO processor to the appropriate currentBlock
!>  processor.  The end result is that g_ioProcNeighs is populated.
!
!-----------------------------------------------------------------------
    subroutine mpas_particle_list_build_halos(domain, err, namedBlock, i
      !{{{ initialization
      implicit none

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      character(len=*), intent(in) :: namedBlock

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(in) :: domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, dimension(:), pointer, intent(out) :: ioProcNeighs
      integer, intent(out) :: err !< Output: error flag

      !}}}
      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      integer, dimension(:), pointer :: currentBlocks, tempInt
      integer :: i, nBlocks, nTotProcs, mpi_ierr
      logical, dimension(:), pointer :: sendNeigh, recvNeigh

      err = 0

      ! get unique list of currentBlock to determine all currentProcs
      ! that the particles must be communicated to
      ! determine complete set of ioProcs, which are assigned based on t
      ! way that PIO decomposes the nParticle dimension.
      ! at this point, processors owning the particle (at read-in) are
      ! assumed to be the ioProcessor
      call compute_all_particle_values_unique_int(domain, err, namedBloc

      nTotProcs = domain % dminfo % nprocs
      allocate(sendNeigh(nTotProcs))
      allocate(recvNeigh(nTotProcs))
      sendNeigh = .false.
      recvNeigh = .false.

      ! Get processors for currentBlocks. Note, however, this is one-sid
      ! only the IO processors know their send location, the receivers d
      ! their sending processors
      if(associated(currentBlocks)) then
        nBlocks = size(currentBlocks)
        !print *,  'nBlocks = ', nBlocks, ' currentBlocks = ', currentBl
        allocate(ioProcNeighs(nBlocks))
        do i=1, nBlocks
          call mpas_get_owning_proc(domain % dminfo, currentBlocks(i), i
        end do

        ! note, each ioProc knows where it is sending data.  However, th
        ! do not know they should receive data (their halos are empty). 
        ! are not symmetric and the communication cannot occur unless th
        ! this is fixed via an all-to-all communication (only at initial
        ! parallelism can be broken)
        ! set counter for connectivity
        do i=1,size(ioProcNeighs)
          sendNeigh(ioProcNeighs(i)+1) = .true.
        end do
        deallocate(ioProcNeighs)
      end if

      LIGHT_DEBUG_WRITE('sendNeigh = ' COMMA sendNeigh)
      LIGHT_DEBUG_WRITE('recvNeigh= ' COMMA recvNeigh)
#ifdef _MPI
      !call MPI_Barrier(domain % dminfo % comm, mpi_ierr)
#endif
      ! send with MPI all to update in recvNeigh (should only have to be
#ifdef _MPI
      call MPI_Alltoall(sendNeigh, 1, MPI_LOGICAL, recvNeigh, 1, MPI_LOG
#endif
#ifdef _MPI
      !call MPI_Barrier(domain % dminfo % comm, err)
#endif
      LIGHT_DEBUG_WRITE('Finished all to all with mpi_ierr = ' COMMA mpi
      LIGHT_DEBUG_WRITE('sendNeigh = ' COMMA sendNeigh)
      LIGHT_DEBUG_WRITE('recvNeigh= ' COMMA recvNeigh)
      LIGHT_DEBUG_WRITE('communicate = ' COMMA sendNeigh .or. recvNeigh)

      ! could possibly optimize here by keeping track of send / recv lis
      ! however, if there is nothing to be sent the only message that is
      ! is the number of particles to be transferred...
      ! update ioProcNeighs from logical lists
      ! "add" the lists
      recvNeigh = recvNeigh .or. sendNeigh
      allocate(tempInt(nTotProcs))
      ! this can artificially create a problem if there isn't a single b
      tempInt = domain % dminfo % my_proc_id
      do i=1,nTotProcs
        if (recvNeigh(i))   tempInt(i) = i-1
      end do
      deallocate(sendNeigh)
      deallocate(recvNeigh)

      ! get a complete list of the processors (including itself)
      call uniqueIntegerList(tempInt,ioProcNeighs)
      call removeValueFromIntList(ioProcNeighs, domain % dminfo % my_pro
      LIGHT_DEBUG_WRITE('ioProcNeighs = ' COMMA ioProcNeighs)
      deallocate(tempInt)

    end subroutine mpas_particle_list_build_halos !}}}

!***********************************************************************
!
!  routine  mpas_particle_list_update_halos_end
!
!> \brief   Updates halo processors for communication, noting that
!>          the receiving processors must be informed of changes
!> \author  Phillip Wolfram
!> \date    07/08/2014
!> \details
!>  This routine transmits a logical list of processors that will
!>  transmit data for each compProc or ioProc.  On the compProcs or
!>  ioProcs, these lists must be aggregated to build out the full list
!>  of processors from which data will be received.
!
!-----------------------------------------------------------------------
   subroutine mpas_particle_list_update_halos_end(domain, err, destinati
                                                  sendProcRecvList)
      implicit none
      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      logical, dimension(:,:), intent(in) :: sendProcRecvList !< x: send
                                                              !<    proc
      ! 'ioBlock' and 'currentBlock' are options for destinationName
      character(len=*), intent(in) :: destinationName
      logical, dimension(:), pointer, intent(inout) :: sendProcSendList 
      type (domain_type), intent(in) :: domain

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      integer, dimension(:), pointer, intent(inout)   :: sendProcNeighs 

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

      integer :: i, nsendProcNeighs, nProcs
      logical, dimension(:), pointer :: completeList
      logical, dimension(:,:), pointer :: recvList
      integer, dimension(:), pointer :: intArray
      integer, dimension(:), pointer :: sendRequestID, recvRequestID
      integer :: mpi_ierr
      logical :: firstTime

      err = 0

      ! compute send list now that all particles reside on correct block
      ! didn't show up with serial IO because all computational processo
      ! note that this could be missing communication where before trans
      ! has sendProc of A and is sent to B (must have previously kept a 
      ! note, may be slightly redundant because we could update sendProc
      call compute_additional_particle_send_list(domain, destinationName

      ! need to update IO processors as to the change also so that they 
      LIGHT_DEBUG_WRITE('destinationName= ' COMMA destinationName)
      LIGHT_DEBUG_WRITE('sendProcSendList = ' COMMA sendProcSendList)
      LIGHT_DEBUG_WRITE('sendProcRecvList = ' COMMA sendProcRecvList)
      LIGHT_DEBUG_WRITE('sendProcNeighs before = ' COMMA sendProcNeighs)

      ! proceed to update the halo
      nProcs = domain % dminfo % nprocs
      nsendProcNeighs = size(sendProcNeighs)
      allocate(completeList(nProcs), recvList(nProcs,nsendProcNeighs))
      allocate(sendRequestID(nsendProcNeighs), recvRequestID(nsendProcNe

      completeList = .False.
      recvList = .False.
      ! for each sendProc, send logical array information
      do i = 1, nsendProcNeighs
#ifdef _MPI
        call MPI_ISend(sendProcRecvList(:,i), nProcs, MPI_LOGICAL, sendP
          domain % dminfo % comm, sendRequestID(i), mpi_ierr)
#endif
        LIGHT_DEBUG_WRITE('sendProcNeigh= ' COMMA sendProcNeighs(i))
        LIGHT_DEBUG_WRITE('send data = ' COMMA sendProcRecvList(i,:))
#ifdef _MPI
        call MPI_IRecv(recvList(:,i), nProcs, MPI_LOGICAL, sendProcNeigh
          domain % dminfo % comm, recvRequestID(i), mpi_ierr)
#endif
      end do

#ifdef _MPI
      ! wait until the data is in the buffer
      call MPI_WaitAll(nsendProcNeighs,recvRequestID, MPI_STATUSES_IGNOR
#endif

      do i = 1, nsendProcNeighs
        ! aggregate results after wait, making sure that we have the mos
        ! comprehensive list of sendProcs for receiving
        LIGHT_DEBUG_WRITE('sendProcNeigh= ' COMMA sendProcNeighs(i))
        LIGHT_DEBUG_WRITE('recvList before = ' COMMA recvList(:,i))
        LIGHT_DEBUG_WRITE('completeList before = ' COMMA completeList)
        completeList = completeList .or. recvList(:,i)
        LIGHT_DEBUG_WRITE('recvList after = ' COMMA recvList(:,i))
        LIGHT_DEBUG_WRITE('completeList after = ' COMMA completeList)
      end do

      ! wait to make sure (just in case) that all sends have completed
#ifdef _MPI
      call MPI_WaitAll(nsendProcNeighs, sendRequestID, MPI_STATUSES_IGNO
#endif

      ! "add" receiving and sending lists into a comple list
      completeList = completeList .or. sendProcSendList
      !print *,  'completeList = ', completeList

      ! convert complete list into a unique list of processor numbers
      allocate(intArray(nProcs))
      firstTime = .True.
      do i = 1, nProcs
        if (completeList(i)) then
          if (firstTime) then
            intArray = i - 1
            firstTime = .False.
          else
            intArray(i) = i - 1
          end if
        end if
      end do

      ! now get the desired integer halo list
      deallocate(sendProcNeighs)
      call uniqueIntegerList(intArray, sendProcNeighs)
      call removeValueFromIntList(sendProcNeighs, domain % dminfo % my_p

      deallocate(intArray, completeList, sendRequestID, recvRequestID)
      ! need to update IO processors as to the change also so that they 
      ! should uncomment for testing when multiple sendProcs are utilize
      LIGHT_DEBUG_WRITE('sendProcSendList after = ' COMMA sendProcSendLi
      LIGHT_DEBUG_WRITE('sendProcRecvList after = ' COMMA sendProcRecvLi
      LIGHT_DEBUG_WRITE('sendProcNeighs after = ' COMMA sendProcNeighs)

   end subroutine mpas_particle_list_update_halos_end !}}}

!***********************************************************************
!
!  routine  mpas_particle_list_transfer_particles_from_block_to_named_bl
!
!> \brief   Move particles to the appropriate currentBlock
!> \author  Phillip Wolfram
!> \date    07/01/2014
!> \details
!>  This routine uses MPI communication to ensure particles end up
!>  on their appropriate currentBlock.
!
!-----------------------------------------------------------------------
   subroutine mpas_particle_list_transfer_particles_from_block_to_named_
       haloOnly, copyOnly, namedBlock, procNeighs)
     implicit none
     !-----------------------------------------------------------------
     !
     ! input variables
     !
     !-----------------------------------------------------------------
     integer, dimension(:), pointer, intent(in) :: procNeighs
     character(len=*), intent(in) :: namedBlock
     logical, intent(in) :: copyOnly, haloOnly

     !-----------------------------------------------------------------
     !
     ! input/output variables
     !
     !-----------------------------------------------------------------

     type (domain_type), intent(in) :: domain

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
     integer, dimension(:), pointer :: nPartSend => NULL(), nPartRecv =>
     type (block_type), pointer :: block
     type (mpas_pool_type), pointer :: lagrPartTrackPool
     type (mpas_list_of_particle_list_type), dimension(:), pointer :: li

     err = 0

     ! allocate particle list in terms of its communication dimesion to 
     allocate(listPLSend(size(procNeighs)),listPLRecv(size(procNeighs)))
     allocate(nPartSend(size(procNeighs)),nPartRecv(size(procNeighs)))

     ! if statement inside each of the group's subroutines needs removed
     ! assumes a high-level nParticle decomposition which will allocate 
     ! decomposition


     ! this is the communication list and it needs to be a bi-directiona
     ! sending processors have their receiving processor listening, even
     ! data transfer required

     ! presently don't distribute particles from each block to correct, 
     !1. communicating from block to block (basically like make_proc_to_
     ! this is all done locally and all it will do is affect the particl
     ! and then appending particles on these temporary lists back to blo
     !this doesn't have to be tested unless there is more than one block
     !which presently is not how things are done
     ! this takes the block % particlelist on the first block and makes 
     ! it is appropriately distributed on other blocks on the same proce
     ! call make_block_to_block_particlelists(domain)


     ! 1. Make temporary particle lists for transfers based on currentBo
     !    These lists live on each block and correspond to other
     !    blocks that the list must be moved to.  The particle must end 
     ! convention on particles lists is that g_compProcNeighs specifies 
     ! corresponding to each index in the particlelists pointer array.  
     ! because processor neighbors are typically going to be somewhere l
     ! (perfect partitioning of plane gives hexagons with 6 cell neighbo
     ! strategy is to make linked list corresponding to each gProcNeigh 
     ! particles beloning to the list on the list
     LIGHT_DEBUG_WRITE('before make_proc_to_proc_particlelists')
#ifdef MPAS_DEBUG
     call MPI_Barrier(domain % dminfo % comm, err)
     call mpas_particle_list_test_numparticles_to_neighprocs(domain % dm
     call MPI_Barrier(domain % dminfo % comm, err)
#endif
     call make_proc_to_proc_particlelists(domain, copyOnly, namedBlock, 
     LIGHT_DEBUG_WRITE('after make_proc_to_proc_particlelists')
#ifdef MPAS_DEBUG
     call MPI_Barrier(domain % dminfo % comm, err)
     call mpas_particle_list_test_numparticles_to_neighprocs(domain % dm
     call MPI_Barrier(domain % dminfo % comm, err)
#endif
     LIGHT_DEBUG_WRITE('finished make_proc_to_proc_particlelists')
#ifdef MPAS_DEBUG
     call MPI_Barrier(domain % dminfo % comm, err)
     call mpas_particle_list_test_num_current_particlelist(domain)
     call MPI_Barrier(domain % dminfo % comm, err)
     call test_num_particles_on_particlelist(listPLSend, size(procNeighs
     call MPI_Barrier(domain % dminfo % comm, err)
#endif

     ! now move data from one proc to another, assuming that data is mov
     ! on foreign processor
     ! tell other processors how many particles are going to be communic
     call get_num_particlelists(listPLSend, size(procNeighs), nPartSend)
#ifdef MPAS_DEBUG
     LIGHT_DEBUG_WRITE('finished get_num_particlelists')
     LIGHT_DEBUG_WRITE('proc id=' COMMA domain % dminfo % my_proc_id COM
     LIGHT_DEBUG_WRITE('before 1st barrier communicate_num_particles_sen
     call MPI_Barrier(domain % dminfo % comm, err)
     LIGHT_DEBUG_WRITE('after 1st barrier communicate_num_particles_send
#endif
     call communicate_num_particles_send_recv(domain, procNeighs, nPartS
#ifdef MPAS_DEBUG
     ! Error is above of here
     LIGHT_DEBUG_WRITE('before 2nd barrier communicate_num_particles_sen
     call MPI_Barrier(domain % dminfo % comm, err)
     LIGHT_DEBUG_WRITE('after 2nd barrier communicate_num_particles_send
     LIGHT_DEBUG_WRITE('finished communicate_num_particles_send_recv')
#endif

     !2. communicating from processor to processor
     ! make appropriate list
     call allocate_list_particlelists(nPartRecv, listPLRecv)

     ! communicate data (assumes that each processor has knowledge about
     ! from the registry.  If this changes, this will break this member.
     ! and that pools are built and computed the exact same way on each 
     call mpas_timer_start("communicate_data_halo_LPT")
     !call MPI_Barrier(domain % dminfo % comm, err)
     call communicate_particle_halo_data(domain, procNeighs, nPartSend, 
     !call MPI_Barrier(domain % dminfo % comm, err)
     call mpas_timer_stop("communicate_data_halo_LPT")
     LIGHT_DEBUG_WRITE('finished communicate_particle_halo_data')

     ! note that at present there is no halo data
     LIGHT_DEBUG_WRITE('there is no halo data to transfer currently')
     !call mpas_timer_start("communicate_data_nonhalo_LPT")
     !if(haloOnly) then
     !  ! need to also allocate the nonHalo data somehow, it just needs 
     !  ! necessary for output
     !  ! can utilize empty 0'd fields for the nonhalo data portion to i
     !  call allocate_list_nonHalo_data(domain, listPLRecv)
     !else
     !  !call communicate_particle_nonhalo_data(domain, procNeighs, nPar
     !end if
     !call mpas_timer_stop("communicate_data_nonhalo_LPT")

     ! now there should be the complete particles on listPLRecv.  These,
     ! for use in calculations
     !3. communicating from block to block
     call distribute_particlelist_to_blocks(domain, namedBlock, listPLRe

     LIGHT_DEBUG_WRITE('finished distributing particlelist')
     LIGHT_DEBUG_WRITE('halo procs = ' COMMA procNeighs)
     LIGHT_DEBUG_WRITE('nSend = ' COMMA nPartSend COMMA ' nRecv = ' COMM

     ! deallocate listPLSend and listPLRecv
     if (copyOnly) then
       ! just empty the list without destroying the particle data
       !call mpas_log_write( 'just emptying the particlelist')
       call empty_list_particlelists(listPLSend)
     else
       ! remove list of particles as well as particle data because it wa
       call destory_list_particlelists(listPLSend)
     endif
     ! just empty the list without destroying the particle data (because
     call empty_list_particlelists(listPLRecv)

     deallocate(nPartSend, nPartRecv)

     LIGHT_DEBUG_WRITE('finished mpas_particle_list_test_num_current_par

   end subroutine mpas_particle_list_transfer_particles_from_block_to_na

!***********************************************************************
!
!  routine mpas_particle_list_write_halo_data
!
!> \brief   Writes haloData to struct arrays for output
!> \author  Phillip Wolfram
!> \date    06/03/2014
!> \details
!>  This routine writes haloData output for this MPAS-Ocean analysis mem
!
!-----------------------------------------------------------------------
   subroutine mpas_particle_list_write_halo_data(domain, err)!{{{

      implicit none

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      type (domain_type), intent(in) :: domain

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      type (mpas_particle_list_type), pointer :: particlelist
      type (mpas_pool_type), pointer :: lagrPartTrackPool
      type (mpas_pool_iterator_type) :: dimItr
      type (field1DReal), pointer :: field1DRealPointer
      type (field1DInteger), pointer :: field1DIntPointer
      real (kind=RKIND), dimension(:), pointer :: Array1DRealPointer => 
      integer, dimension(:), pointer :: Array1DIntPointer => NULL()
      integer, dimension(:), pointer :: indexToParticleIDOriginal => NUL
                                        indexToParticleIDNew => NULL(), 
                                        orderingVector => NULL()
      character (len=StrKIND) :: message

      err = 0

      block => domain % blocklist
      do while (associated(block))
        ! particle related pointers
        particlelist => block % particlelist
        ! iterate over each member of the pool and make the relevant ass
        call mpas_pool_get_subpool(block % structs, 'lagrPartTrackHalo',
        ! need to compute the ordering matrices
        call mpas_pool_get_array(lagrPartTrackPool, 'indexToParticleID',
        call get_halo_data_from_particle_list_array(particlelist, 'index
        ! note: orderingVector can be a subset of indexToParticleIDNew b
        !       as IO particles however, it must be of the same size as 
        call compute_ordering_vector(indexToParticleIDOriginal, indexToP
              LIGHT_DEBUG_WRITE('write halo data')
              LIGHT_DEBUG_WRITE('indexToParticleIDOriginal =' COMMA inde
              LIGHT_DEBUG_WRITE('indexToParticleIDNew =' COMMA indexToPa
              LIGHT_DEBUG_WRITE('ordering vector=' COMMA orderingVector)

        allocate(Array1DRealPointer(count_particlelist(particlelist)))
        allocate(Array1DIntPointer(count_particlelist(particlelist)))

        ! iterate over contents of pool and transfer
        call mpas_pool_begin_iteration(lagrPartTrackPool)
        do while(mpas_pool_get_next_member(lagrPartTrackPool, dimItr))
          ! determine the type of data
          if (dimItr % memberType == MPAS_POOL_FIELD) then
            if (dimItr % dataType == MPAS_POOL_REAL) then
              ! get data and place it in appropriate array
              call mpas_pool_get_field(lagrPartTrackPool, dimItr % membe
                !{{{
              LIGHT_DEBUG_WRITE('write halo data')
              LIGHT_DEBUG_WRITE('member name =' COMMA trim(dimItr % memb
              LIGHT_DEBUG_WRITE('particlelistSize= ' COMMA  count_partic
              LIGHT_DEBUG_WRITE('memory arraysize= ' COMMA  size(field1D
              LIGHT_DEBUG_WRITE(trim(dimItr % memberName) COMMA ' = ' CO
              !}}}
              call get_halo_data_from_particle_list_array(particlelist, 
              ! reorder
              field1DRealPointer % array = Array1DRealPointer(orderingVe
            elseif (dimItr % dataType == MPAS_POOL_INTEGER) then
              ! get data and place it in appropriate array
              call mpas_pool_get_field(lagrPartTrackPool, dimItr % membe
              call get_halo_data_from_particle_list_array(particlelist, 
              ! reorder
              field1DIntPointer % array = Array1DIntPointer(orderingVect
            else
              LIGHT_DEBUG_ALL_WRITE("Different field type than implement
            end if
          elseif (dimItr % memberType == MPAS_POOL_DIMENSION) then
            ! ignore dimensions for now and have this code so they aren'
          else
            write(message, *) "Different type expected in registry for k
                              " in Halo data for write-- don't know what
            LIGHT_DEBUG_ALL_WRITE(message)
          end if
        end do

        ! free memory for the next loop
        deallocate(indexToParticleIDNew)
        deallocate(orderingVector)
        deallocate(Array1DRealPointer)
        deallocate(Array1DIntPointer)

        block => block % next
      end do

   end subroutine mpas_particle_list_write_halo_data!}}}

!***********************************************************************
!
!  routine mpas_particle_list_write_nonhalo_data
!
!> \brief   Writes nonhaloData to struct arrays for output
!> \author  Phillip Wolfram
!> \date    06/03/2014
!> \details
!>  This routine writes nonhaloData output for this MPAS-Ocean analysis 
!
!-----------------------------------------------------------------------
!  subroutine mpas_particle_list_write_nonhalo_data(domain, err)!{{{

!     implicit none

!     !-----------------------------------------------------------------
!     ! input variables
!     !-----------------------------------------------------------------
!     type (domain_type), intent(in) :: domain

!     !-----------------------------------------------------------------
!     ! output variables
!     !-----------------------------------------------------------------
!     integer, intent(out) :: err !< Output: error flag

!     !-----------------------------------------------------------------
!     ! local variables
!     !-----------------------------------------------------------------
!     type (block_type), pointer :: block
!     type (mpas_particle_list_type), pointer :: particlelist
!     type (mpas_pool_type), pointer :: lagrPartTrackPool
!     type (mpas_pool_iterator_type) :: dimItr
!     type (field1DReal), pointer :: field1DRealPointer
!     type (field1DInteger), pointer :: field1DIntPointer
!     real (kind=RKIND), dimension(:), pointer :: Array1DRealPointer => 
!     integer, dimension(:), pointer :: Array1DIntPointer => NULL()
!     integer, dimension(:), pointer :: indexToParticleIDOriginal => NUL
!                                       indexToParticleIDNew => NULL(), 
!                                       orderingVector =>NULL()
!     character (len=StrKIND) :: message

!     err = 0

!     block => domain % blocklist
!     do while (associated(block))
!       ! particle related pointers
!       particlelist => block % particlelist
!       ! iterate over each member of the pool and make the relevant ass
!       call mpas_pool_get_subpool(block % structs, 'lagrPartTrackHalo',
!       ! need to compute the ordering matrices
!       call mpas_pool_get_array(lagrPartTrackPool, 'indexToParticleID',
!       call get_halo_data_from_particle_list_array(particlelist, 'index
!       ! note: orderingVector can be a subset of indexToParticleIDNew b
!       !       IO particles however, it must be of the same size as ind
!       call compute_ordering_vector(indexToParticleIDOriginal, indexToP

!       ! iterate over each member of the pool and make the relevant ass
!       call mpas_pool_get_subpool(block % structs, 'lagrPartTrackNonHal
!       call mpas_pool_begin_iteration(lagrPartTrackPool)
!       do while(mpas_pool_get_next_member(lagrPartTrackPool, dimItr))
!         ! determine the type of data
!         if (dimItr % memberType == MPAS_POOL_FIELD) then
!           if (dimItr % dataType == MPAS_POOL_REAL) then
!             ! get data and place it in appropriate array
!             call mpas_pool_get_field(lagrPartTrackPool, dimItr % membe
!               !{{{
!             LIGHT_DEBUG_WRITE('write nonhalo data')
!             LIGHT_DEBUG_WRITE('member name =' COMMA  dimItr % memberNa
!             LIGHT_DEBUG_WRITE('particlelistSize= ' COMMA  count_partic
!             LIGHT_DEBUG_WRITE('memory arraysize= ' COMMA  size(field1D
!             !}}}
!             allocate(Array1DRealPointer(count_particlelist(particlelis
!             call get_nonhalo_data_from_particle_list_array(particlelis
!             ! reorder
!             field1DRealPointer % array = Array1DRealPointer(orderingVe
!             deallocate(Array1DRealPointer)
!           elseif (dimItr % dataType == MPAS_POOL_INTEGER) then
!             write(message, *) "Integer type in registry for key ", dim
!                               " in nonHalo data for write, not yet tes
!             LIGHT_DEBUG_ALL_WRITE(message)
!             ! get data and place it in appropriate array
!             call mpas_pool_get_field(lagrPartTrackPool, dimItr % membe
!             allocate(Array1DIntPointer(count_particlelist(particlelist
!             call get_nonhalo_data_from_particle_list_array(particlelis
!             ! reorder
!             field1DIntPointer % array = Array1DIntPointer(orderingVect
!             deallocate(Array1DIntPointer)
!           else
!             LIGHT_DEBUG_ALL_WRITE("Different field type than implement
!           end if
!         elseif (dimItr % memberType == MPAS_POOL_DIMENSION) then
!           ! ignore dimensions for now and have this code so they aren'
!         else
!           write(message, *) "Different type expected in registry for k
!                             " in nonHalo data for write-- don't know w
!           LIGHT_DEBUG_ALL_WRITE(message)
!         end if
!       end do

!       ! free memory for the next loop
!       deallocate(indexToParticleIDNew)
!       deallocate(orderingVector)

!       block => block % next
!       end do

!  end subroutine mpas_particle_list_write_nonhalo_data!}}}

!-----------------------------------------------------------------------
!
! PRIVATE SUBROUTINES
!
!-----------------------------------------------------------------------
!{{{

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine append_particle_to_particlelist
!
!> \brief MPAS add particle to particlelist, starting new list if
!>        not allocated
!> \author Phillip Wolfram
!> \date   06/26/2014
!> \details
!>  This routine takes a particle and places it on an existing particlel
!>  or in the event of no list, initializes the list with the particle
!
!-----------------------------------------------------------------------
subroutine append_particle_to_particlelist(particle, particlelist)!{{{
  implicit none
  type (mpas_particle_type), pointer, intent(in) :: particle
  type (mpas_particle_list_type), pointer, intent(inout) :: particlelist
  type (mpas_particle_list_type), pointer :: headPL=>NULL(), tempPL=>NUL

  ! case where particeList needs to be created and populated by particle
  if(.not.associated(particlelist)) then
    allocate(particlelist)
    nullify(particlelist % next)
    nullify(particlelist % prev)
    particlelist % particle => particle
  else
    ! case where list exists get the head
    headPL => particlelist
    if (.not.associated(headPL % particle)) then
      ! populate empty link
      headPL % particle => particle
    else
      ! build new link
      allocate(tempPL)
      tempPL % particle => particle
      nullify(tempPL % prev)
      tempPL % next => headPL
      ! connect to the list
      headPL % prev => tempPL
      particlelist => tempPL
    end if
  end if

end subroutine append_particle_to_particlelist !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_get_halodata_to_particlelist_1Dreal_array
!
!> \brief MPAS get halodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   07/01/2014
!> \details
!>  This routine reads 0D real arrays in each particle of the particleli
!>  and places the data into a 1D real field output.
!
!-----------------------------------------------------------------------
subroutine get_halo_data_from_particle_list_1Dreal_array &  !{{{
    (particlelist, dataName, array1DRealPointer)
    ! input data
    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
    character(len=*), intent(in) :: dataName
    real (kind=RKIND), dimension(:), pointer, intent(out) :: array1DReal

    ! subroutine data
    integer :: dataNumber
    type (mpas_particle_list_type), pointer :: particlelistCurr
    type (field0DReal), pointer :: field0DRealPointer

    ! allocate the array if it isn't allocated
    if(.not.associated(array1DRealPointer)) then
      allocate(array1DRealPointer(count_particlelist(particlelist)))
    end if

    ! loop over all elements of the list and insert the data
    dataNumber = 1
    particlelistCurr => particlelist
    ! while we have a real link
    do while(associated(particlelistCurr))

      call mpas_pool_get_field(particlelistCurr % particle % haloDataPoo
      array1DRealPointer(dataNumber) = field0DRealPointer % scalar

      ! increment for new dataNumber
      dataNumber = dataNumber + 1
      ! get next link
      particlelistCurr => particlelistCurr % next
    end do

end subroutine get_halo_data_from_particle_list_1Dreal_array !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_get_halodata_to_particlelist_1Dreal
!
!> \brief MPAS get halodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   06/03/2014
!> \details
!>  This routine reads 0D real arrays in each particle of the particleli
!>  and places the data into a 1D real field output.
!
!-----------------------------------------------------------------------
subroutine get_halo_data_from_particle_list_1Dreal &  !{{{
    (particlelist, dataName, field1DRealPointer)
    ! input data
    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
    character(len=*), intent(in) :: dataName
    type (field1DReal), pointer, intent(out) :: field1DRealPointer

    ! subroutine data
    integer :: dataNumber
    type (mpas_particle_list_type), pointer :: particlelistCurr
    type (field0DReal), pointer :: field0DRealPointer

    ! loop over all elements of the list and insert the data
    dataNumber = 1
    particlelistCurr => particlelist
    ! while we have a real link
    do while(associated(particlelistCurr))

      call mpas_pool_get_field(particlelistCurr % particle % haloDataPoo
      field1DRealPointer % array(dataNumber) = field0DRealPointer % scal

      ! increment for new dataNumber
      dataNumber = dataNumber + 1
      ! get next link
      particlelistCurr => particlelistCurr % next
    end do

end subroutine get_halo_data_from_particle_list_1Dreal !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_get_nonhalodata_to_particlelist_1Dint
!
!> \brief MPAS get nonhalodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   07/07/2014
!> \details
!
!-----------------------------------------------------------------------
!subroutine get_nonhalo_data_from_particle_list_1Dint&  !{{{
!    (particlelist, dataName, field1DIntPointer)
!    ! input data
!    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
!    character(len=*), intent(in) :: dataName
!    type (field1DInteger), pointer, intent(out) :: field1DIntPointer
!
!    ! subroutine data
!    integer :: dataNumber
!    type (mpas_particle_list_type), pointer :: particlelistCurr
!    type (field0DInteger), pointer :: field0DIntPointer
!
!    ! loop over all elements of the list and insert the data
!    dataNumber = 1
!    particlelistCurr => particlelist
!    ! while we have a real link
!    do while(associated(particlelistCurr))
!      call mpas_pool_get_field(particlelistCurr % particle % nonhaloDat
!      field1DIntPointer % array(dataNumber) = field0DIntPointer % scala
!
!      ! increment for new dataNumber
!      dataNumber = dataNumber + 1
!      ! get next link
!      particlelistCurr => particlelistCurr % next
!    end do
!
!end subroutine get_nonhalo_data_from_particle_list_1Dint !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_get_nonhalodata_to_particlelist_1Dint_array
!
!> \brief MPAS get nonhalodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   07/07/2014
!> \details
!
!-----------------------------------------------------------------------
!subroutine get_nonhalo_data_from_particle_list_1Dint_array &  !{{{
!    (particlelist, dataName, array1DIntPointer)
!    ! input data
!    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
!    character(len=*), intent(in) :: dataName
!    integer, dimension(:), pointer, intent(out) :: array1DIntPointer
!
!    ! subroutine data
!    integer :: dataNumber
!    type (mpas_particle_list_type), pointer :: particlelistCurr
!    type (field0DInteger), pointer :: field0DIntPointer
!
!    ! allocate the array if it isn't allocated
!    if(.not.associated(array1DIntPointer)) then
!      allocate(array1DIntPointer(count_particlelist(particlelist)))
!    end if
!
!    ! loop over all elements of the list and insert the data
!    dataNumber = 1
!    particlelistCurr => particlelist
!    ! while we have a real link
!    do while(associated(particlelistCurr))
!      call mpas_pool_get_field(particlelistCurr % particle % nonhaloDat
!      array1DIntPointer(dataNumber) = field0DIntPointer % scalar
!
!      ! increment for new dataNumber
!      dataNumber = dataNumber + 1
!      ! get next link
!      particlelistCurr => particlelistCurr % next
!    end do
!
!end subroutine get_nonhalo_data_from_particle_list_1Dint_array !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_get_nonhalodata_to_particlelist_1Dreal
!
!> \brief MPAS get nonhalodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   06/04/2014
!> \details
!
!-----------------------------------------------------------------------
!subroutine get_nonhalo_data_from_particle_list_1Dreal &  !{{{
!    (particlelist, dataName, field1DRealPointer)
!    ! input data
!    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
!    character(len=*), intent(in) :: dataName
!    type (field1DReal), pointer, intent(out) :: field1DRealPointer
!
!    ! subroutine data
!    integer :: dataNumber
!    type (mpas_particle_list_type), pointer :: particlelistCurr
!    type (field0DReal), pointer :: field0DRealPointer
!
!    ! loop over all elements of the list and insert the data
!    dataNumber = 1
!    particlelistCurr => particlelist
!    ! while we have a real link
!    do while(associated(particlelistCurr))
!      call mpas_pool_get_field(particlelistCurr % particle % nonhaloDat
!      field1DRealPointer % array(dataNumber) = field0DRealPointer % sca
!
!      ! increment for new dataNumber
!      dataNumber = dataNumber + 1
!      ! get next link
!      particlelistCurr => particlelistCurr % next
!    end do
!
!end subroutine get_nonhalo_data_from_particle_list_1Dreal !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_get_nonhalodata_to_particlelist_1Dreal_array
!
!> \brief MPAS get nonhalodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   07/07/2014
!> \details
!
!-----------------------------------------------------------------------
!subroutine get_nonhalo_data_from_particle_list_1Dreal_array &  !{{{
!    (particlelist, dataName, array1DRealPointer)
!    ! input data
!    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
!    character(len=*), intent(in) :: dataName
!    real (kind=RKIND), dimension(:), pointer, intent(out) :: array1DRea
!
!    ! subroutine data
!    integer :: dataNumber
!    type (mpas_particle_list_type), pointer :: particlelistCurr
!    type (field0DReal), pointer :: field0DRealPointer
!
!    ! allocate the array if it isn't allocated
!    if(.not.associated(array1DRealPointer)) then
!      allocate(array1DRealPointer(count_particlelist(particlelist)))
!    end if
!
!    ! loop over all elements of the list and insert the data
!    dataNumber = 1
!    particlelistCurr => particlelist
!    ! while we have a real link
!    do while(associated(particlelistCurr))
!      call mpas_pool_get_field(particlelistCurr % particle % nonhaloDat
!      array1DRealPointer(dataNumber) = field0DRealPointer % scalar
!
!      ! increment for new dataNumber
!      dataNumber = dataNumber + 1
!      ! get next link
!      particlelistCurr => particlelistCurr % next
!    end do
!
!end subroutine get_nonhalo_data_from_particle_list_1Dreal_array !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_get_nonhalodata_to_particlelist_2Dreal
!
!> \brief MPAS get nonhalodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   04/10/2014
!> \details
!>  This routine takes a an array of 1D real arrays and places the data 
!>  the nonhaloData pool of the particles in the list.  It is assumed
!>  that the dimensionality of the field is reduced in order by one
!>  on each particle.
!
!-----------------------------------------------------------------------
!subroutine get_nonhalo_data_from_particle_list_2Dreal &  !{{{
!    (particlelist, dataName, field2DRealPointer)
!    ! input data
!    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
!    character(len=*), intent(in) :: dataName
!    type (field2DReal), pointer, intent(out) :: field2DRealPointer
!
!    ! subroutine data
!    integer :: dataNumber
!    type (mpas_particle_list_type), pointer :: particlelistCurr
!    type (field1DReal), pointer :: field1DRealPointer
!
!    ! loop over all elements of the list and insert the data
!    dataNumber = 1
!    particlelistCurr => particlelist
!    ! while we have a real link
!    do while(associated(particlelistCurr))
!      call mpas_pool_get_field(particlelistCurr % particle % nonhaloDat
!      field2DRealPointer % array(dataNumber, :) = field1DRealPointer % 
!
!      ! increment for new dataNumber
!      dataNumber = dataNumber + 1
!      ! get next link
!      particlelistCurr => particlelistCurr % next
!    end do
!
!end subroutine get_nonhalo_data_from_particle_list_2Dreal !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_get_halodata_to_particlelist_1Dint_array
!
!> \brief MPAS get halodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   04/10/2014
!> \details
!>  This routine takes a an array of 1D int arrays and places the data i
!>  the haloData pool of the particles in the list.  It is assumed
!>  that the dimensionality of the field is reduced in order by one
!>  on each particle.
!
!-----------------------------------------------------------------------
subroutine get_halo_data_from_particle_list_1Dint_array &  !{{{
    (particlelist, dataName, array1DIntPointer)
  ! input data
  type (mpas_particle_list_type), pointer, intent(in) :: particlelist
  character(len=*), intent(in) :: dataName
  integer, dimension(:), pointer, intent(out) :: array1DIntPointer

  ! subroutine data
  integer :: dataNumber
  type (mpas_particle_list_type), pointer :: particlelistCurr
  type (field0DInteger), pointer :: field0DIntPointer

  ! allocate the array if it isn't allocated
  if(.not.associated(array1DIntPointer)) then
    allocate(array1DIntPointer(count_particlelist(particlelist)))
  end if

  ! loop over all elements of the list and insert the data
  dataNumber = 1
  particlelistCurr => particlelist
  ! while we have a int link
  do while(associated(particlelistCurr))
    call mpas_pool_get_field(particlelistCurr % particle % haloDataPool,
    array1DIntPointer(dataNumber) = field0DIntPointer % scalar

    ! increment for new dataNumber
    dataNumber = dataNumber + 1
    ! get next link
    particlelistCurr => particlelistCurr % next
  end do

end subroutine get_halo_data_from_particle_list_1Dint_array !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_get_halodata_to_particlelist_1Dint
!
!> \brief MPAS get halodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   04/10/2014
!> \details
!>  This routine takes a an array of 1D int arrays and places the data i
!>  the haloData pool of the particles in the list.  It is assumed
!>  that the dimensionality of the field is reduced in order by one
!>  on each particle.
!
!-----------------------------------------------------------------------
subroutine get_halo_data_from_particle_list_1Dint &  !{{{
    (particlelist, dataName, field1DIntPointer)
  ! input data
  type (mpas_particle_list_type), pointer, intent(in) :: particlelist
  character(len=*), intent(in) :: dataName
  type (field1DInteger), pointer, intent(out) :: field1DIntPointer

  ! subroutine data
  integer :: dataNumber
  type (mpas_particle_list_type), pointer :: particlelistCurr
  type (field0DInteger), pointer :: field0DIntPointer

  ! loop over all elements of the list and insert the data
  dataNumber = 1
  particlelistCurr => particlelist
  ! while we have a int link
  do while(associated(particlelistCurr))
    call mpas_pool_get_field(particlelistCurr % particle % haloDataPool,
    field1DIntPointer % array(dataNumber) = field0DIntPointer % scalar

    ! increment for new dataNumber
    dataNumber = dataNumber + 1
    ! get next link
    particlelistCurr => particlelistCurr % next
  end do

end subroutine get_halo_data_from_particle_list_1Dint !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_add_halodata_to_particlelist_1Dreal_array
!
!> \brief MPAS add halodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   07/01/2014
!> \details
!>  This routine takes a an array of real scalars and places the data in
!>  the haloData pool of the particles in the list.  It is assumed
!>  that the dimensionality of the field is reduced in order by one
!>  on each particle.
!
!-----------------------------------------------------------------------
subroutine add_halo_data_to_particle_list_1Dreal_array & !{{{
    (particlelist, dataName, array1DRealPointer)
    ! input data
    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
    character(len=*), intent(in) :: dataName
    real (kind=RKIND), dimension(:), intent(in) :: array1DRealPointer

    ! subroutine data
    integer :: dataNumber
    type (mpas_particle_list_type), pointer :: particlelistCurr
    type (field0DReal), pointer :: field0DRealPointer

    ! loop over all elements of the list and insert the data
    dataNumber = 1
    particlelistCurr => particlelist
    ! while we have a real link
    do while(associated(particlelistCurr))

      allocate(field0DRealPointer)
      field0DRealPointer % scalar = array1DRealPointer(dataNumber)
      call mpas_pool_add_field(particlelistCurr % particle % haloDataPoo

      ! increment for new dataNumber
      dataNumber = dataNumber + 1
      ! get next link
      particlelistCurr => particlelistCurr % next
    end do

end subroutine add_halo_data_to_particle_list_1Dreal_array !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_add_halodata_to_particlelist_1Dreal
!
!> \brief MPAS add halodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   06/03/2014
!> \details
!>  This routine takes a an array of real scalars and places the data in
!>  the haloData pool of the particles in the list.  It is assumed
!>  that the dimensionality of the field is reduced in order by one
!>  on each particle.
!
!-----------------------------------------------------------------------
subroutine add_halo_data_to_particle_list_1Dreal & !{{{
    (particlelist, dataName, field1DRealPointer)
    ! input data
    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
    character(len=*), intent(in) :: dataName
    type (field1DReal), pointer, intent(in) :: field1DRealPointer

    ! subroutine data
    integer :: dataNumber
    type (mpas_particle_list_type), pointer :: particlelistCurr
    type (field0DReal), pointer :: field0DRealPointer

    ! loop over all elements of the list and insert the data
    dataNumber = 1
    particlelistCurr => particlelist
    ! while we have a real link
    do while(associated(particlelistCurr))

      allocate(field0DRealPointer)
      field0DRealPointer % scalar = field1DRealPointer % array(dataNumbe
      call mpas_pool_add_field(particlelistCurr % particle % haloDataPoo

      ! increment for new dataNumber
      dataNumber = dataNumber + 1
      ! get next link
      particlelistCurr => particlelistCurr % next
    end do

end subroutine add_halo_data_to_particle_list_1Dreal !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_add_nonhalodata_to_particlelist_1Dreal_array
!
!> \brief MPAS add nonhalodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   07/01/2014
!> \details
!>  This routine takes a an array of real scalars and places the data in
!>  the nonhaloData pool of the particles in the list.  It is assumed
!>  that the dimensionality of the field is reduced in order by one
!>  on each particle.
!
!-----------------------------------------------------------------------
!subroutine add_nonhalo_data_to_particle_list_1Dreal_array & !{{{
!    (particlelist, dataName, array1DRealPointer)
!    ! input data
!    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
!    character(len=*), intent(in) :: dataName
!    real (kind=RKIND), dimension(:), pointer :: array1DRealPointer
!
!    ! subroutine data
!    integer :: dataNumber
!    type (mpas_particle_list_type), pointer :: particlelistCurr
!    type (field0DReal), pointer :: field0DRealPointer
!
!    ! loop over all elements of the list and insert the data
!    dataNumber = 1
!    particlelistCurr => particlelist
!    ! while we have a real link
!    do while(associated(particlelistCurr))
!
!      allocate(field0DRealPointer)
!      field0DRealPointer % scalar = array1DRealPointer(dataNumber)
!      call mpas_pool_add_field(particlelistCurr % particle % nonhaloDat
!
!      ! increment for new dataNumber
!      dataNumber = dataNumber + 1
!      ! get next link
!      particlelistCurr => particlelistCurr % next
!    end do
!
!end subroutine add_nonhalo_data_to_particle_list_1Dreal_array !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_add_nonhalodata_to_particlelist_1Dreal
!
!> \brief MPAS add nonhalodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   06/03/2014
!> \details
!>  This routine takes a an array of real scalars and places the data in
!>  the nonhaloData pool of the particles in the list.  It is assumed
!>  that the dimensionality of the field is reduced in order by one
!>  on each particle.
!
!-----------------------------------------------------------------------
!subroutine add_nonhalo_data_to_particle_list_1Dreal & !{{{
!    (particlelist, dataName, field1DRealPointer)
!    ! input data
!    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
!    character(len=*), intent(in) :: dataName
!    type (field1DReal), pointer :: field1DRealPointer
!
!    ! subroutine data
!    integer :: dataNumber
!    type (mpas_particle_list_type), pointer :: particlelistCurr
!    type (field0DReal), pointer :: field0DRealPointer
!
!    ! loop over all elements of the list and insert the data
!    dataNumber = 1
!    particlelistCurr => particlelist
!    ! while we have a real link
!    do while(associated(particlelistCurr))
!
!      allocate(field0DRealPointer)
!      field0DRealPointer % scalar = field1DRealPointer % array(dataNumb
!      call mpas_pool_add_field(particlelistCurr % particle % nonhaloDat
!
!      ! increment for new dataNumber
!      dataNumber = dataNumber + 1
!      ! get next link
!      particlelistCurr => particlelistCurr % next
!    end do
!
!end subroutine add_nonhalo_data_to_particle_list_1Dreal !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_add_halodata_to_particlelist_1Dint_array
!
!> \brief MPAS add halodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   07/01/2014
!> \details
!>  This routine takes a an array of int scalars and places the data int
!>  the haloData pool of the particles in the list.  It is assumed
!>  that the dimensionality of the field is reduced in order by one
!>  on each particle.
!
!-----------------------------------------------------------------------
subroutine add_halo_data_to_particle_list_1Dint_array & !{{{
    (particlelist, dataName, array1DIntPointer)
    ! input data
    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
    character(len=*), intent(in) :: dataName
    integer, dimension(:), intent(in) :: array1DIntPointer

    ! subroutine data
    integer :: dataNumber
    type (mpas_particle_list_type), pointer :: particlelistCurr
    type (field0DInteger), pointer :: field0DIntPointer

    ! loop over all elements of the list and insert the data
    dataNumber = 1
    particlelistCurr => particlelist
    ! while we have a int link
    do while(associated(particlelistCurr))

      allocate(field0DIntPointer)
      field0DIntPointer % scalar = array1DIntPointer(dataNumber)
      call mpas_pool_add_field(particlelistCurr % particle % haloDataPoo

      ! increment for new dataNumber
      dataNumber = dataNumber + 1
      ! get next link
      particlelistCurr => particlelistCurr % next
    end do

end subroutine add_halo_data_to_particle_list_1Dint_array !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_add_halodata_to_particlelist_1Dint
!
!> \brief MPAS add halodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   06/03/2014
!> \details
!>  This routine takes a an array of int scalars and places the data int
!>  the haloData pool of the particles in the list.  It is assumed
!>  that the dimensionality of the field is reduced in order by one
!>  on each particle.
!
!-----------------------------------------------------------------------
subroutine add_halo_data_to_particle_list_1Dint & !{{{
    (particlelist, dataName, field1DIntPointer)
    ! input data
    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
    character(len=*), intent(in) :: dataName
    type (field1DInteger), pointer, intent(in) :: field1DIntPointer

    ! subroutine data
    integer :: dataNumber
    type (mpas_particle_list_type), pointer :: particlelistCurr
    type (field0DInteger), pointer :: field0DIntPointer

    ! loop over all elements of the list and insert the data
    dataNumber = 1
    particlelistCurr => particlelist
    ! while we have a int link
    do while(associated(particlelistCurr))

      allocate(field0DIntPointer)
      field0DIntPointer % scalar = field1DIntPointer % array(dataNumber)
      call mpas_pool_add_field(particlelistCurr % particle % haloDataPoo

      ! increment for new dataNumber
      dataNumber = dataNumber + 1
      ! get next link
      particlelistCurr => particlelistCurr % next
    end do

end subroutine add_halo_data_to_particle_list_1Dint !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_add_nonhalodata_to_particlelist_1Dint_array
!
!> \brief MPAS add nonhalodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   07/01/2014
!> \details
!>  This routine takes a an array of int scalars and places the data int
!>  the nonhaloData pool of the particles in the list.  It is assumed
!>  that the dimensionality of the field is reduced in order by one
!>  on each particle.
!
!-----------------------------------------------------------------------
!subroutine add_nonhalo_data_to_particle_list_1Dint_array & !{{{
!    (particlelist, dataName, array1DIntPointer)
!    ! input data
!    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
!    character(len=*), intent(in) :: dataName
!    integer, dimension(:), pointer, intent(in) :: array1DIntPointer
!
!    ! subroutine data
!    integer :: dataNumber
!    type (mpas_particle_list_type), pointer :: particlelistCurr
!    type (field0DInteger), pointer :: field0DIntPointer
!
!    ! loop over all elements of the list and insert the data
!    dataNumber = 1
!    particlelistCurr => particlelist
!    ! while we have a int link
!    do while(associated(particlelistCurr))
!
!      allocate(field0DIntPointer)
!      field0DIntPointer % scalar = array1DIntPointer(dataNumber)
!      call mpas_pool_add_field(particlelistCurr % particle % nonhaloDat
!
!      ! increment for new dataNumber
!      dataNumber = dataNumber + 1
!      ! get next link
!      particlelistCurr => particlelistCurr % next
!    end do
!
!end subroutine add_nonhalo_data_to_particle_list_1Dint_array !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_add_nonhalodata_to_particlelist_1Dint
!
!> \brief MPAS add nonhalodata to particle contained in a list
!> \author Phillip Wolfram
!> \date   06/03/2014
!> \details
!>  This routine takes a an array of int scalars and places the data int
!>  the nonhaloData pool of the particles in the list.  It is assumed
!>  that the dimensionality of the field is reduced in order by one
!>  on each particle.
!
!-----------------------------------------------------------------------
!subroutine add_nonhalo_data_to_particle_list_1Dint & !{{{
!    (particlelist, dataName, field1DIntPointer)
!    ! input data
!    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
!    character(len=*), intent(in) :: dataName
!    type (field1DInteger), pointer, intent(in) :: field1DIntPointer
!
!    ! subroutine data
!    integer :: dataNumber
!    type (mpas_particle_list_type), pointer :: particlelistCurr
!    type (field0DInteger), pointer :: field0DIntPointer
!
!    ! loop over all elements of the list and insert the data
!    dataNumber = 1
!    particlelistCurr => particlelist
!    ! while we have a int link
!    do while(associated(particlelistCurr))
!
!      allocate(field0DIntPointer)
!      field0DIntPointer % scalar = field1DIntPointer % array(dataNumber
!      call mpas_pool_add_field(particlelistCurr % particle % nonhaloDat
!
!      ! increment for new dataNumber
!      dataNumber = dataNumber + 1
!      ! get next link
!      particlelistCurr => particlelistCurr % next
!    end do
!
!end subroutine add_nonhalo_data_to_particle_list_1Dint !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine count_particlelist_particles
!
!> \brief MPAS count particles in particlelist (must be allocated)
!> \author Phillip Wolfram
!> \date   04/14/2014
!> \details
!>  This routine counts number of particles in particlelist.
!
!-----------------------------------------------------------------------
integer function count_particlelist_particles(particlelist) !{{{
  implicit none
    ! input/output data
    type (mpas_particle_list_type), pointer, intent(in) :: particlelist

    ! subroutine data
    type (mpas_particle_list_type), pointer :: ParticleLinkCurr

    count_particlelist_particles = 0
    !call mpas_log_write( 'count_particlelist')
    !if(.not.associated(particlelist)) then
    !  call mpas_log_write( 'particleLinkCurr not associated')
    !  return
    !end if

    ! current link
    particleLinkCurr => particlelist

    do while (associated(particleLinkCurr))
      ! increment the list
      if (associated(particleLinkCurr % particle)) then
        count_particlelist_particles = count_particlelist_particles + 1
      end if
      ! get next item on the list
      particleLinkCurr => particleLinkCurr % next
    end do

    return

end function count_particlelist_particles !}}}


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine build_new_particlelist
!
!> \brief MPAS build list of particles
!> \author Phillip Wolfram
!> \date   06/03/2014
!> \details
!>  This routine builds up a list of empty particles ready to be populat
!>  This is just a raw constructor for a particle list.  This assumes
!>  that a list is more than 1 link, such that nParticles >= 2.
!
!-----------------------------------------------------------------------
subroutine build_new_particlelist(nParticles, particlelist, ioBlock) !{{
    ! input/output data
    ! number of particles
    integer, intent(in) :: nParticles
    integer, intent(in), optional :: ioBlock
    type (field0dInteger), pointer :: ioBlockfield
    type (mpas_particle_list_type), pointer, intent(inout) :: particleli
    ! subroutine data
    integer aParticle
    type (mpas_particle_type), pointer :: particle
    type (mpas_particle_list_type), pointer :: newParticleLink
    type (mpas_particle_list_type), pointer :: ParticleLinkCurr

    integer :: counter

    if(nParticles == 0) then
      return
    end if

    ! instantiate a list of empty particles of dimension nParticles
    if(.not.associated(particlelist)) then
      allocate(particlelist)
    end if

    ! allocate memory for the new particle
    allocate(particle)
    call mpas_pool_create_pool(particle % haloDataPool)
    !call mpas_pool_create_pool(particle % nonhaloDataPool)
    if (present(ioBlock)) then
      allocate(ioBlockfield)
      ioBlockfield % scalar = ioBlock
      call mpas_pool_add_field(particle % haloDataPool, 'ioBlock', ioBlo
    end if

    !! allocate start of list link (this must have already been done!
    ! assign allocated particle memory to link
    particlelist % particle => particle

    ! current link
    particleLinkCurr => particlelist

    ! add more links
    do aParticle = 2, nParticles
      ! allocate memory for the  new particle
      allocate(particle)
      call mpas_pool_create_pool(particle % haloDataPool)
      !call mpas_pool_create_pool(particle % nonhaloDataPool)
      if(present(ioBlock)) then
        allocate(ioBlockfield)
        ioBlockfield % scalar = ioBlock
        call mpas_pool_add_field(particle % haloDataPool, 'ioBlock', ioB
      end if
      ! we already have one link so make a new one
      allocate(newParticleLink)
      ! place the particle in the list link
      newParticleLink % particle => particle
      nullify(newParticleLink % next)
      ! connect new link to current link
      newParticleLink % prev => particleLinkCurr
      ! next  link is the new link
      particleLinkCurr % next => newParticleLink
      ! reset link to last link
      particleLinkCurr => newParticleLink
    end do

end subroutine build_new_particlelist !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine count_particlelist
!
!> \brief MPAS count particles in particlelist
!> \author Phillip Wolfram
!> \date   04/14/2014
!> \details
!>  This routine counts number of particles in particlelist.
!
!-----------------------------------------------------------------------
integer function count_particlelist(particlelist) !{{{
  implicit none
    ! input/output data
    type (mpas_particle_list_type), pointer, intent(in) :: particlelist

    ! subroutine data
    type (mpas_particle_list_type), pointer :: ParticleLinkCurr

    count_particlelist = 0
    !call mpas_log_write( 'count_particlelist')
    !if(.not.associated(particlelist)) then
    !  call mpas_log_write( 'particleLinkCurr not associated')
    !  return
    !end if

    ! current link
    particleLinkCurr => particlelist

    do while (associated(particleLinkCurr))
      ! increment the list
      count_particlelist = count_particlelist + 1
      !print *,  'count_particlelist = ', count_particlelist
      ! get next item on the list
      particleLinkCurr => particleLinkCurr % next
    end do

    return

end function count_particlelist !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine destroy_particle
!
!> \brief MPAS destroy particle
!> \author Phillip Wolfram
!> \date   06/03/2014
!> \details
!>  This routine destroys a particle, deallocating its memory
!
!-----------------------------------------------------------------------
subroutine destroy_particle(particle) !{{{
  implicit none

  type (mpas_particle_type), pointer, intent(inout) :: particle

  if(associated(particle)) then
    if(associated(particle % haloDataPool)) then
      call mpas_pool_destroy_pool(particle % haloDataPool)
    end if
    !if(associated(particle % nonhaloDataPool)) then
    !  call mpas_pool_destroy_pool(particle % nonhaloDataPool)
    !end if
    deallocate(particle)
  end if

end subroutine destroy_particle !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine empty_particlelist
!
!> \brief MPAS empty particlelist
!> \author Phillip Wolfram
!> \date   06/27/2014
!> \details
!>  This routine emptys a particlelist, deallocating its memory
!>  but keeping memory of particles it contains intact
!
!-----------------------------------------------------------------------
subroutine empty_particlelist(particlelist) !{{{
  type (mpas_particle_list_type), pointer, intent(in) :: particlelist
  type (mpas_particle_list_type), pointer :: pLCurr, pLCurrTemp

  plCurr => particlelist
  do while(associated(plCurr))
    pLCurrTemp => pLCurr
    pLCurr => pLCurr % next
    deallocate(pLCurrTemp)
    ! N.B., particle contained in pLCurrTemp is not deallocated!!!
  end do

end subroutine empty_particlelist !}}}

subroutine destory_list_particlelists(listParticleLists) !{{{
  type (mpas_list_of_particle_list_type), dimension(:), pointer, intent(
  integer :: i, sizeList

  if(associated(listParticleLists)) then
    sizeList = size(listParticleLists)
    do i=1,sizeList
      call mpas_particle_list_destroy_particle_list(listParticleLists(i)
    end do
    deallocate(listParticleLists)
  end if

end subroutine destory_list_particlelists !}}}

subroutine empty_list_particlelists(listParticleLists) !{{{
  type (mpas_list_of_particle_list_type), dimension(:), pointer, intent(
  integer :: i, sizeList

  if(associated(listParticleLists)) then
    sizeList = size(listParticleLists)
    do i=1,sizeList
      call empty_particlelist(listParticleLists(i) % list)
    end do
    deallocate(listParticleLists)
  end if

end subroutine empty_list_particlelists!}}}

!***********************************************************************
!
!  routine compute_cellOwnerBlock(domain, err)
!
!> \brief   Compute owner block arrays to specify halo ownership
!> \author  Phillip Wolfram
!> \date    06/25/2014
!> \details
!>  This routine computes the cellOwnerBlock for all cells on a block,
!>  diagnosing the block which owns each cell.  Could potentially be
!>  generalized and put in framework (probably need package variables
!>  if particles are used).
!
!-----------------------------------------------------------------------
   subroutine compute_cellOwnerBlock(domain, err) !{{{
      implicit none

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

      type (domain_type), intent(in) :: domain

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
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: lagrPartTrackPool
      type (field1DInteger), pointer :: cellOwnerBlock

      err = 0

      block => domain % blocklist
      do while (associated(block))
        ! get pool to access cellOwnerBlock
        call mpas_pool_get_subpool(block % structs, 'lagrPartTrackCells'
        ! prepare cellOwnerBlock for use in determining blockID to
        ! be passed from one processor to another
        call mpas_pool_get_field(lagrPartTrackPool, 'cellOwnerBlock', ce
        ! set cellOwnerBlock to be current block
        cellOwnerBlock % array(:) = block % blockID

        block => block % next
      end do
      ! exchange halos
      call mpas_dmpar_exch_halo_field(cellOwnerBlock)

   end subroutine compute_cellOwnerBlock !}}}

!***********************************************************************
!
!  routine compute_blockNeighs(domain, err)
!
!> \brief   Compute neighboring blocks from owner block,
!>          parsing the halo to get unique values
!> \author  Phillip Wolfram
!> \date    06/26/2014
!> \details
!>  This routine computes the neighboring blocks block % blockNeighs
!>  for each block.  Note that the size of this is not predetermined
!>  and depends on the partitioning (typically in graph.info.part.#)
!
!-----------------------------------------------------------------------
   subroutine compute_blockNeighs(domain, err) !{{{
      implicit none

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
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: lagrPartTrackPool
      type (field1DInteger), pointer :: cellOwnerBlock

      err = 0

      block => domain % blocklist
      do while (associated(block))
        ! get pool to access cellOwnerBlock
        call mpas_pool_get_subpool(block % structs, 'lagrPartTrackCells'
        ! get cellOwnerBlock
        call mpas_pool_get_field(lagrPartTrackPool, 'cellOwnerBlock', ce

        ! compute unique list obtained from cellOwnerBlock
        call uniqueIntegerList(cellOwnerBlock % array, block % blockNeig

        block => block % next
      end do

   end subroutine compute_blockNeighs !}}}

!***********************************************************************
!
!  routine compute_block_procNeighs(domain, err)
!
!> \brief   Compute neighboring processors from blockNeighs,
!>          getting unique values on a block
!> \author  Phillip Wolfram
!> \date    06/26/2014
!> \details
!>  This routine computes the neighboring processors corresponding to
!>  block % blockNeighs for each block.
!
!-----------------------------------------------------------------------
   subroutine compute_block_procNeighs(domain, err) !{{{
      implicit none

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

      type (domain_type), intent(in) :: domain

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
      type (block_type), pointer :: block
      !type (mpas_pool_type), pointer :: lagrPartTrackPool
      integer, dimension(:), pointer :: array
      integer :: numBlockNeighs, i

      err = 0

      block => domain % blocklist
      do while (associated(block))
        ! convert blockNeighs to procNeighs array
        numBlockNeighs = size(block % blockNeighs)
        allocate(array(numBlockNeighs))
        do i=1, numBlockNeighs
          call mpas_get_owning_proc(domain % dminfo, block % blockNeighs
        end do
        ! compute unique list for processor neighbors
        call uniqueIntegerList(array, block % procNeighs)

        ! free up temporary memory
        deallocate(array)

        ! get the next block
        block => block % next
      end do

   end subroutine compute_block_procNeighs !}}}

!***********************************************************************
!
!  routine compute_procNeighs(domain, err)
!
!> \brief   Compute neighboring processors from blockNeighs,
!>          getting unique values across all blocks
!> \author  Phillip Wolfram
!> \date    06/26/2014
!> \details
!>  This routine computes the neighboring processors corresponding to
!>  block % procNeighs for each block.
!
!-----------------------------------------------------------------------
   subroutine compute_procNeighs(domain, err, procNeighs) !{{{
      implicit none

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

      type (domain_type), intent(in) :: domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag
      integer, dimension(:), pointer, intent(out) :: procNeighs

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      integer, dimension(:), pointer :: tempIntegerArray
      integer :: localSize, totalSize, iStart

      err = 0

      totalSize = 0

      block => domain % blocklist
      do while(associated(block))
        totalSize = totalSize + size(block % procNeighs)
        block => block % next
      end do

      allocate(tempIntegerArray(totalSize))

      block => domain % blocklist
      iStart = 1
      do while(associated(block))
        localSize = size(block % procNeighs)
        tempIntegerArray(iStart:iStart+localSize-1) = block % procNeighs
        iStart = iStart + localSize
        block => block % next
      end do

      ! get unique array for complete list
      call uniqueIntegerList(tempIntegerArray, procNeighs)
      call removeValueFromIntList(procNeighs, domain % dminfo % my_proc_

      deallocate(tempIntegerArray)

   end subroutine compute_procNeighs !}}}


!***********************************************************************
!
!  routine removeValueFromIntList(list, removeval)
!
!> \brief   Remove value removeval from list vector
!> \author  Phillip Wolfram
!> \date    10/22/2015
!> \details
!>  This routine remotes the removeval value from the list in-place.
!
!-----------------------------------------------------------------------
   subroutine removeValueFromIntList(list, removeval) !{{{
     implicit none
     integer, dimension(:), pointer, intent(inout) :: list
     integer, intent(in) :: removeval

     integer, dimension(:), pointer :: tmparray
     integer :: nsize, i

     ! get size of new array
     nsize = 0
     do i = 1, size(list)
       if (list(i) /= removeval) then
         nsize = nsize + 1
       end if
     end do

     allocate(tmparray(nsize))
     nsize = 0
     do i = 1, size(list)
       if (list(i) /= removeval) then
         nsize = nsize + 1
         tmparray(nsize) = list(i)
       end if
     end do

     ! resize the list
     deallocate(list)
     allocate(list(nsize))

     ! transfer contents back to list
     do i = 1, nsize
       list(i) = tmparray(i)
     end do

     deallocate(tmparray)

   end subroutine removeValueFromIntList

!***********************************************************************
!
!  routine mpas_particle_list_self_union_halo_lists(self, list)
!
!> \brief   Taken union of self and list and store in self
!> \author  Phillip J. Wolfram
!> \date    10/29/2015
!> \details
!>  This routine computes the unique entries in an array using a
!>  linked list for dynamic memory storage
!
!-----------------------------------------------------------------------
   subroutine mpas_particle_list_self_union_halo_lists(self, list, nproc
     implicit none
     integer, dimension(:), pointer, intent(inout) :: self
     integer, dimension(:), pointer, intent(in) :: list
     integer, intent(in) :: nprocs
     integer, intent(in) :: procid

     logical, dimension(:), pointer :: theunion
     integer :: i, thesum

     allocate(theunion(nprocs))
     theunion = .False.

     ! use Fortran integer indexing
     theunion(self+1) = .True.
     theunion(list+1) = .True.

     ! compute number of processors in halo
     thesum = 0
     do i=1,nprocs
       if (theunion(i)) then
         thesum = thesum + 1
       end if
     end do

     ! rebuild up self
     deallocate(self)
     allocate(self(thesum))

     ! store processor number in new list
     thesum = 0
     do i=1,nprocs
       if (theunion(i)) then
         thesum = thesum + 1
         self(thesum) = i-1
       end if
     end do

     deallocate(theunion)
     call removeValueFromIntList(self, procid)

   end subroutine mpas_particle_list_self_union_halo_lists !}}}

!***********************************************************************
!
!  routine uniqueIntegerList(array, uniqueList)
!
!> \brief   Compute unique entries in array with output in uniqueList
!> \author  Phillip Wolfram
!> \date    06/26/2014
!> \details
!>  This routine computes the unique entries in an array using a
!>  linked list for dynamic memory storage
!
!-----------------------------------------------------------------------
   subroutine uniqueIntegerList(array, uniqueList) !{{{
     implicit none
     integer, dimension(:), pointer, intent(out) :: uniqueList
     integer, dimension(:), pointer, intent(in) :: array

      type simplelist
        type (simplelist), pointer :: next => null()
        integer :: num
      end type simplelist

      type (simplelist), pointer :: listhead, templist, currlist

      integer :: nlist, i

      ! parse the simple list, looking for unique values
      ! algorithm will scale like Nblocks*NCells

      if(.not.associated(array)) then
        uniqueList => null()
        return
      end if

      ! first entry
      allocate(listhead)
      listhead % num = array(1)
      nlist = 1

      do i = 2, size(array)
        currlist => listhead
        ! check to see if value is on list
        do while(associated(currlist))
          if(currlist % num == array(i)) then
            exit
          else
            if(.not.associated(currlist % next)) then
              ! we are on the end of the list, so we should add the entr
              allocate(templist)
              templist % num = array(i)
              nlist = nlist + 1
              currlist % next => templist
            end if
            currlist => currlist % next
          end if
        end do
      end do

      ! now we have a complete, unique list so store it
      if(associated(uniqueList)) LIGHT_ERROR_WRITE('Trying to allocate u
      allocate(uniqueList(nlist))

      currlist => listhead
      i = 1
      do while(associated(currlist))
        uniqueList(i) = currlist % num
        currlist => currlist % next
        i = i + 1
      end do

      ! deallocate linked list
      currlist => listhead
      do while(associated(currlist))
        templist => currlist % next
        deallocate(currlist)
        currlist => templist
      end do

   end subroutine uniqueIntegerList !}}}

!***********************************************************************
!
!  routine  compute_all_particle_values_unique_int
!
!> \brief   Get a unique list of values across particlelists on all bloc
!> \author  Phillip Wolfram
!> \date    07/02/2014
!> \details
!>  This routine computes a unique list of values for all the particles
!>  on the processor.
!
!-----------------------------------------------------------------------
     subroutine compute_all_particle_values_unique_int(domain, err, attr
      implicit none

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      character(len=*) :: attrName

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(in) :: domain

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag
      integer, dimension(:), pointer, intent(out) :: attrData

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      integer, dimension(:), pointer :: tempIntegerArray
      integer :: localSize, totalSize, iStart, nPart

      err = 0

      ! need to get full set of attrData from each processor and form un

      totalSize = 0

      block => domain % blocklist
      do while(associated(block))
        nPart = count_particlelist(block % particlelist)
        if (nPart > 0) then
          allocate(attrData(nPart))
          call get_halo_data_from_particle_list_array(block % particleli
          totalSize = totalSize + size(attrData)
          deallocate(attrData)
        end if
        block => block % next
      end do

      if (totalSize > 0) allocate(tempIntegerArray(totalSize))

      block => domain % blocklist
      iStart = 1
      do while(associated(block))
        nPart = count_particlelist(block % particlelist)
        if (nPart > 0) then
          allocate(attrData(nPart))
          call get_halo_data_from_particle_list_array(block % particleli
          localSize = size(attrData)
          tempIntegerArray(iStart:iStart+localSize-1) = attrData
          iStart = iStart + localSize
          deallocate(attrData)
        end if
        block => block % next
      end do

      ! get unique array for complete list
      !if(associated(tempIntegerArray)) print *,  'tempIntegerArray = ',
      call uniqueIntegerList(tempIntegerArray, attrData)

      if (associated(tempIntegerArray)) deallocate(tempIntegerArray)

     end subroutine compute_all_particle_values_unique_int !}}}

!***********************************************************************
!
!  routine make_proc_to_proc_particlelist(domain, err)
!
!> \brief   Compute neighboring processors from blockNeighs,
!>          getting unique values across all blocks and forming the list
!> \author  Phillip Wolfram
!> \date    06/26/2014
!> \details
!>  This routine computes the lists of neighboring processors
!
!-----------------------------------------------------------------------
   subroutine make_proc_to_proc_particlelists(domain, copyOnly, blockSen
      implicit none

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      character(len=*), intent(in) :: blockSendToName
      logical, intent(in) :: copyOnly

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (domain_type), intent(in) :: domain
      integer, dimension(:), pointer, intent(in) :: procNeighs
      type (mpas_list_of_particle_list_type), dimension(:), &
                            pointer, intent(inout) :: interProcPLArray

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
      type (block_type), pointer :: block
      type (mpas_particle_list_type), pointer :: particlelist, particlel
      integer :: thisBlock
      integer, pointer :: particleBlock
      integer :: particleProc, arrayIndex
      !type (mpas_pool_type), pointer :: lagrPartTrackPool
      type (mpas_particle_type), pointer :: particle
      character (len=StrKIND) :: message

      err = 0

      LIGHT_DEBUG_WRITE('make_proc_to_proc_particlelists')

      block => domain % blocklist
      do while(associated(block))
        ! for each particle on each block
        particlelist => block % particlelist
        do while(associated(particlelist))
          LIGHT_DEBUG_ALL_WRITE('link on particlelist ' COMMA  loc(parti
#ifdef MPAS_DEBUG
          if(.not.associated(particlelist % particle)) then
            LIGHT_ERROR_WRITE('particle not associated!')
          end if
#endif
          particle => particlelist % particle
#ifdef MPAS_DEBUG
          if(.not.associated(particle % haloDataPool)) then
            LIGHT_ERROR_WRITE('particle haloDataPool not associated!')
          end if
#endif
          call mpas_pool_get_array(particle % haloDataPool, blockSendToN
          ! For example:
          !call mpas_pool_get_array(particle % haloDataPool, 'currentBlo

          LIGHT_DEBUG_ALL_WRITE('particleBlock ' COMMA  particleBlock CO
          LIGHT_DEBUG_ALL_WRITE('before mpas call')
          call mpas_get_owning_proc(domain % dminfo, particleBlock, part
#ifdef MPAS_DEBUG
          if(particleBlock /= particleProc) then
            write(message, *) 'Error if one block per proc: currentBlock
            LIGHT_ERROR_WRITE(message)
          end if
#endif
          LIGHT_DEBUG_WRITE('after mpas call')
          ! determine whether it belongs on thisBlock
          LIGHT_DEBUG_WRITE('myproc= ' COMMA  domain % dminfo % my_proc_
          ! eventual support for multiple blocks
          !if(particleBlock /= block % blockID) then
          if(particleProc /= domain % dminfo % my_proc_id) then
            ! we need to move the particle to a list for export to parti
            ! get index for array and place particle in list at that ind
            !call mpas_log_write( 'get array index')
            arrayIndex = find_index(procNeighs, particleProc)
            if(arrayIndex == -1) LIGHT_ERROR_WRITE('Found processor is n
            LIGHT_DEBUG_WRITE('ammending particle to processor index  ' 
            call append_particle_to_particlelist(particle, interProcPLAr
            write(message, *) 'added particle ', loc(particle), ' on lin
            LIGHT_DEBUG_ALL_WRITE(message)
            if (.not.copyOnly) then
              ! REMOVE PARTICLE FROM EXISTING PARTICLELIST
              ! remove particle reference from existing particle list to
              ! particle if particle is deallocated when interProcPLArra
              ! next two lines mean (particlelist % prev) % next => part
              ! fortran doesn't allow even though syntactically this mak
              ! 3 cases: head, middle, tail
              if(associated(particlelist % prev)) then
                LIGHT_DEBUG_ALL_WRITE('have previous particlelist link')
                particlelisttemp => particlelist % prev
                if (associated(particlelist % next)) then
                  LIGHT_DEBUG_ALL_WRITE('in middle of list')
                  ! case of the middle
                  particlelisttemp % next => particlelist % next
                  particlelisttemp2 => particlelisttemp
                  ! want to keep particle memory intact because their po
                  ! so just empty the list, don't destroy it and its con
                  particlelisttemp => particlelist % next
                  particlelisttemp % prev => particlelisttemp2

                  particlelisttemp => particlelisttemp % prev
                  ! just need to remove the single link, particle memory
                  !print *,  'deallocating link ', loc(particlelist)
                  ! deallocate link and get next link
                  deallocate(particlelist)
                  particlelist => particlelisttemp
                else
                  LIGHT_DEBUG_ALL_WRITE('in tail of list')
                  ! case of tail
                  nullify(particlelisttemp % next)
                  !print *,  'deallocating link ', loc(particlelist)
                  ! deallocate link and get next link
                  deallocate(particlelist)
                  ! no other links to process
                end if
              else
                if(associated(particlelist % next)) then
                  LIGHT_DEBUG_ALL_WRITE('in head of list')
                  ! case of head, set new head (assumes more than one pa
                  particlelisttemp => particlelist % next
                  nullify(particlelisttemp % prev)
                  deallocate(particlelist)
                  block % particlelist => particlelisttemp
                  !print *,  'deallocating link ', loc(particlelist)
                  ! deallocate link and get next link
                  particlelist => particlelisttemp
                else
                  LIGHT_DEBUG_ALL_WRITE('single link ' COMMA  loc(partic
                  LIGHT_DEBUG_ALL_WRITE('block % particlelist' COMMA  lo
                  ! case of single link / particle
                  LIGHT_DEBUG_ALL_WRITE('deallocating link ' COMMA  loc(
                  deallocate(particlelist)
                  nullify(block % particlelist) !deallocate(block % part
                  ! there is no other particle in the list (we now have 
                end if
              end if
            else
              particlelist => particlelist % next
            end if
          else
            LIGHT_DEBUG_ALL_WRITE('just go to the next particle')
            particlelist => particlelist % next
          end if
        end do

        ! this is done for each block because we want processor - proces
        block => block % next
      end do

   end subroutine make_proc_to_proc_particlelists!}}}

   subroutine get_num_particlelists(particlelists, numLists, nPartList) 
      implicit none

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      type (mpas_list_of_particle_list_type), dimension(:), &
                            pointer, intent(in) :: particlelists
      integer, intent(in) :: numLists

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------
      integer, dimension(:), pointer, intent(inout) :: nPartList

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------
      integer :: i, allerr=0

      ! now get number of particles in each list
      ! for each entry in list of particlelist
      nPartList = -1
      do i=1, numLists
        nPartList(i) = count_particlelist(particlelists(i)%list)
        LIGHT_DEBUG_WRITE('nPartList(i)=' COMMA  nPartList(i))
      end do

   end subroutine get_num_particlelists !}}}

!***********************************************************************
!
!  routine communicate_num_particles_send_recv
!
!> \brief   Communicate the number of particles to be sent/recv'd
!>          from adjacent processors
!> \author  Phillip Wolfram
!> \date    06/27/2014
!> \details
!>  This routine transmitts nPartSend to be stored in nPartRecv of
!>  adjacent processors in procNeighs.  Not that matrix with
!>  procNeighs in columns stored in rows for each processor
!>  must be symmetric for this to work.
!
!-----------------------------------------------------------------------
   subroutine communicate_num_particles_send_recv(domain, procNeighs, nP
     implicit none

     type (domain_type), intent(in) :: domain
     integer, dimension(:), pointer, intent(in) :: procNeighs
     integer, dimension(:), pointer, intent(in) :: nPartSend
     integer, dimension(:), pointer, intent(inout) :: nPartRecv

     integer :: i, j, numProcs
     integer, dimension(:), pointer :: requestID
     integer :: mpi_ierr
     character (len=StrKIND) :: message

     numProcs = size(procNeighs)

     ! set to be -1 for error catching
     nPartRecv = -1

     ! want to send individual values in nPartSend to each entry in proc
     ! values obtained after communication are to be stored in nPartRecv

#ifdef MPAS_DEBUG
     !i = 990 + domain % dminfo % my_proc_id
     !write(message,*) 'proc_debug_message_', domain % dminfo % my_proc_
     !open(unit=i, file=message)
     !write(i,*) 'procNeighs=', procNeighs
     !write(i,*) '\n'
     !write(i,*) 'nPartSend=', nPartSend
     !close(unit=i)

#ifdef _MPI
     call MPI_Barrier(domain % dminfo % comm, mpi_ierr)
#endif
#endif

     allocate(requestID(2*numProcs))
#ifdef MPAS_DEBUG
     LIGHT_DEBUG_WRITE('before 1st barrier')
#ifdef _MPI
     call MPI_Barrier(domain % dminfo % comm, mpi_ierr)
#endif
     LIGHT_DEBUG_WRITE('after 1st barrier')
     LIGHT_DEBUG_WRITE('receiving data')
     LIGHT_DEBUG_WRITE('numProcs =' COMMA  numProcs)
#endif
     do i=1,numProcs
       LIGHT_DEBUG_WRITE('receiving data i=' COMMA i COMMA  ' procNeighs
#ifdef _MPI
         call MPI_IRecv(nPartRecv(i), 1, MPI_INTEGERKIND, procNeighs(i),
           domain % dminfo % comm, requestID(i), mpi_ierr)
#endif
     end do
     do i=1,numProcs
       LIGHT_DEBUG_WRITE('procNeighs=' COMMA  procNeighs)
       write(message, *) 'sending data i=', i,  ' procNeighs(i)=',  proc
       LIGHT_DEBUG_WRITE(message)
#ifdef _MPI
         call MPI_ISend(nPartSend(i), 1, MPI_INTEGERKIND, procNeighs(i),
           domain % dminfo % comm, requestID(numProcs + i), mpi_ierr)
#endif
     end do
     LIGHT_DEBUG_WRITE('done with send receive calls')
#ifdef _MPI
     call MPI_WaitAll(2*numProcs, requestID, MPI_STATUSES_IGNORE, mpi_ie
#endif
#ifdef MPAS_DEBUG
     LIGHT_DEBUG_WRITE('before 2nd barrier')
#ifdef _MPI
     call MPI_Barrier(domain % dminfo % comm, mpi_ierr)
#endif
     LIGHT_DEBUG_WRITE('after 2nd barrier')
     LIGHT_DEBUG_WRITE('done with wait')
#endif
     deallocate(requestID)

   end subroutine communicate_num_particles_send_recv !}}}

!***********************************************************************
!
!  routine compute_additional_particle_send_list
!
!> \brief   Update send list
!> \author  Phillip Wolfram
!> \date    06/24/2015
!> \details
!>  Compute send list for all particles residing on correct block 'curre
!-----------------------------------------------------------------------
   subroutine compute_additional_particle_send_list(domain, destinationN
     implicit none
     type (domain_type), intent(in) :: domain
     character(len=*), intent(in) :: destinationName
     logical, dimension(:), pointer, intent(inout) :: ioProcSendList

     ! local variables
     type (block_type), pointer :: block
     type (mpas_particle_list_type), pointer :: particlelist
     type (mpas_particle_type), pointer :: particle
     integer, pointer :: sendBlock
     integer :: ioProc

     block => domain % blocklist
     do while (associated(block)) !{{{
       particlelist => block % particlelist
       do while(associated(particlelist)) !{{{
         particle => particlelist % particle
         call mpas_pool_get_array(particle % haloDataPool, destinationNa
         call mpas_get_owning_proc(domain % dminfo, sendBlock, ioProc)
         ioProcSendList(ioProc+1) = .True.
         ! get next particle to process on the list
         particlelist => particlelist % next
       end do !}}}
       ! get next block
       block => block % next
     end do !}}}

   end subroutine compute_additional_particle_send_list !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine allocate_list_particlelists
!
!> \brief MPAS allocate list of particlelists
!> \author Phillip Wolfram
!> \date   07/01/2014
!> \details
!>  This routine allocates a list of particlelists.  Useful in preparati
!>  to receive data from MPI communication
!
!-----------------------------------------------------------------------
subroutine allocate_list_particlelists(nPart, listPL) !{{{
  implicit none

  type (mpas_list_of_particle_list_type), dimension(:), intent(inout), p
  integer, dimension(:), pointer, intent(in) :: nPart

  integer :: nProcs, i

  nProcs = size(nPart)

  ! allocate size of particeLists
  do i=1,nProcs
    call build_new_particlelist(nPart(i), listPL(i)%list)
  end do

end subroutine allocate_list_particlelists !}}}

!***********************************************************************
!
!  routine distribute_particlelist_to_blocks
!
!> \brief   Take a list of particlelists and move them onto the appropri
!>          block on the processor
!> \author  Phillip Wolfram
!> \date    07/01/2014
!> \details
!>  This routine places particles in a list of particlelist on the appro
!>  block (currentBlock) on the processor
!
!-----------------------------------------------------------------------
   subroutine distribute_particlelist_to_blocks(domain, blockSendToName,
     implicit none

     type (domain_type), intent(in) :: domain
     type (mpas_list_of_particle_list_type), dimension(:), pointer, inte
     character(len=*), intent(in) :: blockSendToName

     integer :: i, numLists
     type (block_type), pointer :: block
     type (mpas_particle_list_type), pointer :: tempPL
     type (mpas_particle_type), pointer :: particle
     type (mpas_pool_type), pointer :: lagrPartTrackPool
     integer, pointer :: blockNum

     ! need to copy pointers to particles from each entry of the listPL 
     ! particle to the appropriate block

     ! loop over each part of the particle list
     numLists = size(listPL)
     do i=1,numLists
       ! get a single list of particles
       tempPL => listPL(i) % list
       ! iterate through the list and assign particles
       do while(associated(tempPL))
         ! get the particle blockNum
         particle => tempPL % particle
         call mpas_pool_get_array(particle % haloDataPool, blockSendToNa

         ! determine the block the particle should be moved to
         block => domain % blocklist
         LIGHT_DEBUG_ALL_WRITE('blockNum = '  COMMA  blockNum)
         blocksearch: do while(associated(block))
           !print *,  'blockID = ', block % blockID, 'blockNum = ', bloc
           if (block % blockID == blockNum) then
             ! we have the correct block
             exit blocksearch
           end if
           block => block % next
         end do blocksearch

         ! check to make sure block is correct
         LIGHT_DEBUG_ALL_WRITE('blockNum = ' COMMA  blockNum)
         if (blockNum /= block % blockID) then
           LIGHT_DEBUG_WRITE('block is not correct! for blockNum =' COMM
         end if

         ! move the particle to the block
         call append_particle_to_particlelist(particle, block % particle

         ! get the next particle in the list
         tempPL => tempPL % next
       end do

     end do

   end subroutine distribute_particlelist_to_blocks !}}}

!***********************************************************************
!
!  routine compute_ordering_vector
!
!> \brief   Compute the orderingVector for restructuring of mixed up par
!>          into original order
!> \author  Phillip Wolfram
!> \date    07/03/2014
!> \details
!>  This routine ensures that the particles are ordered consistently wit
!>  the ordering of the original data.
!
!-----------------------------------------------------------------------
   subroutine compute_ordering_vector(arrayOrig, arrayNew, orderingVecto
     implicit none

     integer, dimension(:), pointer, intent(in) :: arrayOrig, arrayNew
     integer, dimension(:), pointer, intent(out) :: orderingVector

     integer :: i, idx

     allocate(orderingVector(size(arrayOrig)))
     ! allocate to -1 to that if a value isn't found it isn't random dat
     ! are all indexed starting from 1
     orderingVector = -1
     ! loop over each element and figure out index
     do i=1,size(arrayOrig)
       !N.B. should in principle check to make sure index is found
       idx = find_index(arrayNew, arrayOrig(i))
#ifdef MPAS_DEBUG
       if ( idx  > 0 ) then
#endif
         orderingVector(i) = idx
#ifdef MPAS_DEBUG
       else
         LIGHT_ERROR_WRITE("ERROR! Didn't find correct ordering index")
       end if
#endif
     end do

   end subroutine compute_ordering_vector !}}}

!***********************************************************************
!
!  routine  find_index
!
!> \brief   find the index corresponding to num in array
!> \author  Phillip Wolfram
!> \date    07/03/2014
!> \details
!>  This routine returns the index such that array(find_index) = num.
!>  If the index doesn't exist it returns -1.
!
!-----------------------------------------------------------------------
   integer function find_index(array, num) !{{{
     implicit none

     integer, dimension(:), pointer, intent(in) :: array
     integer, intent(in) :: num

     integer :: i

     ! allocate to negative number to make sure it breaks if
     ! an index is not found

     find_index = -1
     ! an error here could be caused by running with different
     ! processors (blocks) specified in the input file
     ! than run with MPI
     do i=1,size(array)
       if(num == array(i)) then
         find_index = i
         return
       end if
     end do

#ifdef MPAS_DEBUG
     if(find_index == -1) LIGHT_WARNING_WRITE('Error: Index number ' COM
#endif

   end function find_index !}}}

!***********************************************************************
!
!  routine communicate_particle_nonhalo_data
!
!> \brief   Communicate particle nonhalo data to relevant processors
!>          based on particlelists
!> \author  Phillip Wolfram
!> \date    07/07/2014
!> \details
!>  This routine transmitts nonHaloData from particlelists
!
!-----------------------------------------------------------------------
!  subroutine communicate_particle_nonhalo_data(domain, procNeighs, nPar
!    implicit none

!    type (domain_type), intent(in) :: domain
!    integer, dimension(:), pointer, intent(in) :: procNeighs
!    integer, dimension(:), pointer, intent(in) :: nPartSend
!    integer, dimension(:), pointer, intent(in) :: nPartRecv
!    type (mpas_list_of_particle_list_type), dimension(:), pointer :: li

!    integer :: i, j, numProcs, numFields, numRecv, numSends
!    integer, dimension(:), pointer :: recvRequestID, sendRequestID
!    integer :: mpi_ierr
!    type (mpas_pool_type), pointer :: lagrPartTrackPool
!    type (mpas_pool_iterator_type) :: dimItr
!    type array1DReal_list
!      real (kind=RKIND), dimension(:), pointer :: val
!    end type
!    type array1DInt_list
!      integer, dimension(:), pointer :: val
!    end type
!    type (array1DInt_list), dimension(:), pointer :: array1DIntSend, ar
!    type (array1DReal_list), dimension(:), pointer :: array1DRealSend, 
!    character (len=StrKIND) :: message

!    ! for each entry in the halo pool, want to send and recv the data

!ifdef _MPI
!    !call MPI_Barrier(domain % dminfo % comm)
!endif

!    numProcs = size(procNeighs)
!    allocate(array1DRealSend(numProcs), array1DRealRecv(numProcs))
!    allocate(array1DIntSend(numProcs),  array1DIntRecv(numProcs))

!    numSends = 0
!    do i = 1, numProcs
!      if (nPartSend(i) > 0) numSends = numSends + 1
!    end do
!    allocate(sendRequestID(numSends))

!    numRecv = 0
!    do i = 1, numProcs
!      if (nPartRecv(i) > 0) numRecv = numRecv + 1
!    end do
!    allocate(recvRequestID(numRecv))

!    !Notes !{{{
!    !! get number of items that need transfered from halo pool, numFiel
!    !call mpas_pool_get_subpool(domain % blocklist % structs, 'lagrPart
!    !call mpas_pool_begin_iteration(lagrPartTrackPool)
!    !numFields = 0
!    !do while(mpas_pool_get_next_member(lagrPartTrackPool, dimItr))
!    !  ! only need to transfer pool
!    !  if (dimItr % memberType == MPAS_POOL_FIELD) then
!    !    numFields = numFields + 1
!    !  end if
!    !end do
!    !! assume, for now, that this will be constant accross processors. 
!    !! processors too.  This also presumes that properties will be fixe
!    !}}}

!    ! on each list, transmit relevant fields to associated processors (
!    ! required and this information is on each processor, even if the p
!    ! are there from the registry).
!    call mpas_pool_get_subpool(domain % blocklist % structs, 'lagrPartT
!    call mpas_pool_begin_iteration(lagrPartTrackPool)
!    do while(mpas_pool_get_next_member(lagrPartTrackPool, dimItr))
!      if (dimItr % memberType == MPAS_POOL_FIELD) then
!        !print *,  'transfering ', trim(dimItr % memberName)
!        if (dimItr % dataType == MPAS_POOL_REAL) then
!          ! recv
!          j = 1
!          do i=1,numProcs
!            if(nPartRecv(i) > 0) then
!              allocate(array1DRealRecv(i)%val(nPartRecv(i)))
!             !print *,  'receiving real ', trim(dimItr % memberName), '
!              ! receive communicated data
!ifdef _MPI
!              call MPI_IRecv(array1DRealRecv(i)%val, nPartRecv(i), MPI_
!                domain % dminfo % comm, recvRequestID(j), mpi_ierr)
!endif
!              j = j + 1
!            end if
!          end do
!          ! send
!          j = 1
!          do i=1,numProcs
!            if (nPartSend(i) > 0) then
!              allocate(array1DRealSend(i)%val(nPartSend(i)))
!              !print *,  'sending real ', trim(dimItr % memberName), ' 
!              call get_nonhalo_data_from_particle_list_array(listSend(i
!                array1DRealSend(i)%val)
!ifdef _MPI
!              call MPI_ISend(array1DRealSend(i)%val, nPartSend(i), MPI_
!                domain % dminfo % my_proc_id, domain % dminfo % comm, s
!endif
!              j = j + 1
!            end if
!          end do

!ifdef _MPI
!         call MPI_WaitAll(numRecv, recvRequestID, MPI_STATUSES_IGNORE, 
!endif
!         if (mpi_ierr /= 0) call mpas_log_write('recv: mpi_ierr = ' COM
!ifdef _MPI
!         call MPI_WaitAll(numSends, sendRequestID, MPI_STATUSES_IGNORE,
!endif
!         if (mpi_ierr /= 0) call mpas_log_write('send: mpi_ierr = ' COM

!         ! store values
!         j = 1
!         do i=1,numProcs
!           if(nPartRecv(i) > 0) then
!             ! place it in particle list
!             call add_nonhalo_data_to_particle_list_array(listRecv(i)%l
!               array1DRealRecv(i)%val)
!             j = j + 1
!           end if
!         end do

!          do i=1,numProcs
!            if(nPartSend(i) > 0) deallocate(array1DRealSend(i)%val)
!          end do
!          do i=1,numProcs
!            if(nPartRecv(i) > 0) deallocate(array1DRealRecv(i)%val)
!          end do
!         !call mpas_log_write( 'finished'

!       elseif (dimItr % dataType == MPAS_POOL_INTEGER) then
!         ! recv
!         j = 1
!         do i=1,numProcs
!           if(nPartRecv(i) > 0) then
!             allocate(array1DIntRecv(i)%val(nPartRecv(i)))
!             ! receive communicated data
!             !print *,  'receiving int ', trim(dimItr % memberName), ' 
!ifdef _MPI
!             call MPI_IRecv(array1DIntRecv(i)%val, nPartRecv(i), MPI_IN
!               domain % dminfo % comm, recvRequestID(j), mpi_ierr)
!endif
!             !if( trim(dimItr % memberName) == 'currentBlock') print *,
!             !                                                 nPartRec
!             j = j + 1
!           end if
!         end do
!         ! send
!         j = 1
!         do i=1,numProcs
!           if(nPartSend(i) > 0) then
!             allocate(array1DIntSend(i)%val(nPartSend(i)))
!             !print *,  'sending int ', trim(dimItr % memberName), ' to
!             call get_nonhalo_data_from_particle_list_array(listSend(i)
!             !if( trim(dimItr % memberName) == 'currentBlock') print *,
!             !                                                 ' to ', 
!ifdef _MPI
!             call MPI_ISend(array1DIntSend(i)%val, nPartSend(i), MPI_IN
!               domain % dminfo % my_proc_id, domain % dminfo % comm, se
!endif
!             j = j + 1
!           end if
!         end do

!ifdef _MPI
!         call MPI_WaitAll(numRecv, recvRequestID, MPI_STATUSES_IGNORE, 
!endif
!         if (mpi_ierr /= 0) call mpas_log_write('mpi_ierr = ' COMMA mpi
!ifdef _MPI
!         call MPI_WaitAll(numSends, sendRequestID, MPI_STATUSES_IGNORE,
!endif
!         if (mpi_ierr /= 0) print *,  'mpi_ierr = ', mpi_ierr

!         !do i=1,numProcs
!         !  if(nPartRecv(i) > 0) print *,  'Received ', trim(dimItr % m
!         !end do

!         ! store values
!         do i=1,numProcs
!           if(nPartRecv(i) > 0) then
!             ! place it in particle list
!             call add_nonhalo_data_to_particle_list_array(listRecv(i)%l
!             j = j + 1
!           end if
!         end do

!         do i=1,numProcs
!           if(nPartSend(i) > 0) deallocate(array1DIntSend(i)%val)
!         end do
!         do i=1,numProcs
!           if(nPartRecv(i) > 0) deallocate(array1DIntRecv(i)%val)
!         end do
!         !call mpas_log_write( 'finished')
!       else
!          !call mpas_log_write( "Different field type than implemented 
!        end if
!      elseif (dimItr % memberType == MPAS_POOL_DIMENSION) then
!        ! ignore dimensions for now and have this code so they aren't p
!      else
!        write(message, *) "Different type expected in registry for key 
!                          " in nonHalo data for communication-- don't k
!        LIGHT_DEBUG_ALL_WRITE(message)
!      end if
!    end do

!    deallocate(array1DIntSend, array1DIntRecv, array1DRealSend, array1D
!    LIGHT_DEBUG_WRITE('Finished primary MPI communication for nonhalo')

!  end subroutine communicate_particle_nonhalo_data!}}}

!***********************************************************************
!
!  routine communicate_particle_halo_data
!
!> \brief   Communicate particle halo data to relevant processors
!>          based on particlelists
!> \author  Phillip Wolfram
!> \date    07/01/2014
!> \details
!>  This routine transmitts haloData from particlelists
!
!-----------------------------------------------------------------------
   subroutine communicate_particle_halo_data(domain, procNeighs, nPartSe
     implicit none

     type (domain_type), intent(in) :: domain
     integer, dimension(:), pointer, intent(in) :: procNeighs
     integer, dimension(:), pointer, intent(in) :: nPartSend
     integer, dimension(:), pointer, intent(in) :: nPartRecv
     integer :: MPI_TYPE
     type (mpas_list_of_particle_list_type), dimension(:), pointer :: li

     integer :: i, j, ii, numProcs, numFields, numRecv, numSends, numRea
     integer, dimension(:), pointer :: recvRequestID, sendRequestID
     integer :: mpi_ierr
     type (mpas_pool_type), pointer :: lagrPartTrackPool
     type (mpas_pool_iterator_type) :: dimItr
     type array1DReal_list
       real (kind=RKIND), dimension(:), pointer :: val
     end type
     real (kind=RKIND), dimension(:), pointer :: realVal
     type array1DInt_list
       integer, dimension(:), pointer :: val
     end type
     integer, dimension(:), pointer :: intVal
     type (array1DInt_list), dimension(:), pointer :: array1DIntSend, ar
     type (array1DReal_list), dimension(:), pointer :: array1DRealSend, 
     character (len=StrKIND) :: message

     ! for each entry in the halo pool, want to send and recv the data

#ifdef _MPI
     !call MPI_Barrier(domain % dminfo % comm)
#endif
     
     numReals = 0
     numInts = 0
     call mpas_pool_get_subpool(domain % blocklist % structs, 'lagrPartT
     call mpas_pool_begin_iteration(lagrPartTrackPool)
     do while(mpas_pool_get_next_member(lagrPartTrackPool, dimItr))
       if (dimItr % memberType == MPAS_POOL_FIELD) then
         !print *,  'transfering ', trim(dimItr % memberName)
         if (dimItr % dataType == MPAS_POOL_REAL) then 
           numReals = numReals + 1
         elseif (dimItr % dataType == MPAS_POOL_INTEGER) then 
           numInts = numInts + 1
         end if
       else
         ! only need to print this warning once in this function to simp
         write(message, *) "Different type expected in registry for key 
                           " of type", dimItr % memberType, "in halo dat
         LIGHT_DEBUG_ALL_WRITE(message)
       end if 
     end do

! NOTE, code assumes that memberName is consistent between processors in
!#ifdef mpas_debug
!     ! verify that membername order is the same between processors
!     call mpas_log_write('printing particle pool contents (verify that 
!     call mpas_pool_print_summary(lagrPartTrackPool, mpas_pool_field, .
!#endif

     numProcs = size(procNeighs)

     numSends = 0
     do i = 1, numProcs
       if (nPartSend(i) > 0) numSends = numSends + 1
     end do
     allocate(sendRequestID(numSends))

     numRecv = 0
     do i = 1, numProcs
       if (nPartRecv(i) > 0) numRecv = numRecv + 1
     end do
     allocate(recvRequestID(numRecv))

     !!!!! begin REALS !!!! ! {{{
     allocate(array1DRealSend(numProcs), array1DRealRecv(numProcs))
     ! recv
     j = 1
     do i=1,numProcs ! {{{ 
       if(nPartRecv(i) > 0) then
         allocate(array1DRealRecv(i)%val(nPartRecv(i)*numReals))
#ifdef _MPI
         call MPI_IRecv(array1DRealRecv(i)%val, nPartRecv(i)*numReals, M
           procNeighs(i), procNeighs(i), domain % dminfo % comm, recvReq
#endif
         j = j + 1
       end if
     end do ! }}}

     ! aggregate data to send
     do i=1,numProcs ! {{{
       if (nPartSend(i) > 0) then
         allocate(array1DRealSend(i)%val(nPartSend(i)*numReals))
         allocate(realVal(nPartSend(i)))
         j = 1
         ! perform the parallel communication
         call mpas_pool_begin_iteration(lagrPartTrackPool)
         do while(mpas_pool_get_next_member(lagrPartTrackPool, dimItr))
           if (dimItr % memberType == MPAS_POOL_FIELD) then
             if (dimItr % dataType == MPAS_POOL_REAL) then ! {{{
               call get_halo_data_from_particle_list_array(listSend(i)%l
                 realVal)
               do ii=1,nPartSend(i)
                 array1DRealSend(i)%val((ii+(j-1)*nPartSend(i))) = realv
               end do
               j = j + 1
             end if ! }}}
           end if
         end do
         deallocate(realVal)
       end if
     end do !}}}

     ! send
     j = 1
     do i=1,numProcs ! {{{
       if (nPartSend(i) > 0) then
#ifdef _MPI
         call MPI_ISend(array1DRealSend(i)%val, nPartSend(i)*numReals, M
           domain % dminfo % my_proc_id, domain % dminfo % comm, sendReq
#endif
         j = j + 1
       end if
     end do !}}}

#ifdef _MPI
     call MPI_WaitAll(numRecv, recvRequestID, MPI_STATUSES_IGNORE, mpi_i
#endif
     if (mpi_ierr /= 0) call mpas_log_write('recv: mpi_ierr = %i', intAr
#ifdef _MPI
     call MPI_WaitAll(numSends, sendRequestID, MPI_STATUSES_IGNORE, mpi_
#endif
     if (mpi_ierr /= 0) call mpas_log_write('send: mpi_ierr = %i', intAr

     ! store values
     do i=1,numProcs ! {{{{
       if(nPartRecv(i) > 0) then
         j = 1
         call mpas_pool_begin_iteration(lagrPartTrackPool)
         do while(mpas_pool_get_next_member(lagrPartTrackPool, dimItr))
           if (dimItr % memberType == MPAS_POOL_FIELD) then
             if (dimItr % dataType == MPAS_POOL_REAL) then ! {{{
               ! place it in particle list
               call add_halo_data_to_particle_list_array(listRecv(i)%lis
                       array1DRealRecv(i)%val((1+(j-1)*nPartRecv(i)) : (
               j = j + 1
             end if ! }}}
           end if
         end do
       end if
     end do ! }}}

     do i=1,numProcs
       if(nPartSend(i) > 0) deallocate(array1DRealSend(i)%val)
     end do
     do i=1,numProcs
       if(nPartRecv(i) > 0) deallocate(array1DRealRecv(i)%val)
     end do

     deallocate(array1DRealSend, array1DRealRecv)
     !!!! end REALS !!!! ! }}}
     
     !!!!! begin INTS !!!! ! {{{
     allocate(array1DIntSend(numProcs), array1DIntRecv(numProcs))
     ! recv
     j = 1
     do i=1,numProcs ! {{{ 
       if(nPartRecv(i) > 0) then
         allocate(array1DIntRecv(i)%val(nPartRecv(i)*numInts))
#ifdef _MPI
         call MPI_IRecv(array1DIntRecv(i)%val, nPartRecv(i)*numInts, MPI
           procNeighs(i), procNeighs(i), domain % dminfo % comm, recvReq
#endif
         j = j + 1
       end if
     end do ! }}}

     ! aggregate data to send
     do i=1,numProcs ! {{{
       if (nPartSend(i) > 0) then
         allocate(array1DIntSend(i)%val(nPartSend(i)*numInts))
         allocate(intVal(nPartSend(i)))
         j = 1
         ! perform the parallel communication
         call mpas_pool_begin_iteration(lagrPartTrackPool)
         do while(mpas_pool_get_next_member(lagrPartTrackPool, dimItr))
           if (dimItr % memberType == MPAS_POOL_FIELD) then
             if (dimItr % dataType == MPAS_POOL_INTEGER) then ! {{{
               call get_halo_data_from_particle_list_array(listSend(i)%l
                 intVal)
               do ii=1,nPartSend(i)
                 array1DIntSend(i)%val((ii+(j-1)*nPartSend(i))) = intval
               end do
               j = j + 1
             end if ! }}}
           end if
         end do
         deallocate(intVal)
       end if
     end do !}}}

     ! send
     j = 1
     do i=1,numProcs ! {{{
       if (nPartSend(i) > 0) then
#ifdef _MPI
         call MPI_ISend(array1DIntSend(i)%val, nPartSend(i)*numInts, MPI
           domain % dminfo % my_proc_id, domain % dminfo % comm, sendReq
#endif
         j = j + 1
       end if
     end do !}}}

#ifdef _MPI
     call MPI_WaitAll(numRecv, recvRequestID, MPI_STATUSES_IGNORE, mpi_i
#endif
     if (mpi_ierr /= 0) call mpas_log_write('recv: mpi_ierr = %i', intAr
#ifdef _MPI
     call MPI_WaitAll(numSends, sendRequestID, MPI_STATUSES_IGNORE, mpi_
#endif
     if (mpi_ierr /= 0) call mpas_log_write('send: mpi_ierr = %i', intAr

     ! store values
     do i=1,numProcs ! {{{{
       if(nPartRecv(i) > 0) then
         j = 1
         call mpas_pool_begin_iteration(lagrPartTrackPool)
         do while(mpas_pool_get_next_member(lagrPartTrackPool, dimItr))
           if (dimItr % memberType == MPAS_POOL_FIELD) then
             if (dimItr % dataType == MPAS_POOL_INTEGER) then ! {{{
               ! place it in particle list
               call add_halo_data_to_particle_list_array(listRecv(i)%lis
                       array1DIntRecv(i)%val((1+(j-1)*nPartRecv(i)) : (j
               j = j + 1
             end if ! }}}
           end if
         end do
       end if
     end do ! }}}

     do i=1,numProcs
       if(nPartSend(i) > 0) deallocate(array1DIntSend(i)%val)
     end do
     do i=1,numProcs
       if(nPartRecv(i) > 0) deallocate(array1DIntRecv(i)%val)
     end do

     deallocate(array1DIntSend, array1DIntRecv)
     !!!! end INTS !!!! ! }}}
     
     deallocate(recvRequestID, sendRequestID)
     LIGHT_DEBUG_WRITE('Finished primary MPI communication for halo')

   end subroutine communicate_particle_halo_data!}}}

!***********************************************************************
!
!  routine allocate_nonHalo_data
!
!> \brief   Allocate space for nonHalo data for diagnostic output
!>          on particlelists
!> \author  Phillip Wolfram
!> \date    07/01/2014
!> \details
!>  This routine allocates space for nonHaloData on the particlelist
!
!-----------------------------------------------------------------------
!  subroutine allocate_nonHalo_data(domain, particlelist) !{{{
!    implicit none

!    type (domain_type), intent(in) :: domain
!    type (mpas_particle_list_type), pointer, intent(in) :: particlelist
!    type (mpas_pool_type), pointer :: lagrPartTrackPool
!    type (mpas_pool_iterator_type) :: dimItr

!    integer :: i, nPart
!    real (kind=RKIND), dimension(:), pointer :: array1DRealPointer
!    integer, dimension(:), pointer :: array1DIntPointer
!    character (len=StrKIND) :: message


!    ! get number of particle on list
!    nPart = count_particlelist(particlelist)

!    ! allocate zero arrays
!    allocate(array1DRealPointer(nPart))
!    allocate(array1DIntPointer(nPart))
!    array1DRealPointer = 0.0_RKIND
!    array1DIntPointer = 0

!    ! on each list, transmit relevant fields to associated processors
!    call mpas_pool_get_subpool(domain % blocklist % structs, 'lagrPartT
!    call mpas_pool_begin_iteration(lagrPartTrackPool)
!    do while(mpas_pool_get_next_member(lagrPartTrackPool, dimItr))
!      if (dimItr % memberType == MPAS_POOL_FIELD) then
!        if (dimItr % dataType == MPAS_POOL_REAL) then
!            call add_nonhalo_data_to_particle_list_array(particlelist, 
!        elseif (dimItr % dataType == MPAS_POOL_INTEGER) then
!            call add_nonhalo_data_to_particle_list_array(particlelist, 
!        else
!          LIGHT_DEBUG_ALL_WRITE("Different field type than implemented 
!        end if
!      elseif (dimItr % memberType == MPAS_POOL_DIMENSION) then
!        ! ignore dimensions for now and have this code so they aren't p
!      else
!        write(message, *) "Different type expected in registry for key 
!                          " in halo data for communication-- don't know
!        LIGHT_DEBUG_ALL_WRITE(message)
!      end if
!    end do

!    ! deallocate arrays
!    deallocate(array1DRealPointer)
!    deallocate(array1DIntPointer)

!  end subroutine allocate_nonHalo_data !}}}

!  subroutine allocate_list_nonHalo_data(domain, listPL) !{{{
!    implicit none

!    type (domain_type), intent(in) :: domain
!    type (mpas_list_of_particle_list_type), dimension(:), pointer, inte

!    integer :: i, numList

!    numList = size(listPL)
!    do i=1, numList
!      call allocate_nonHalo_data(domain, listPL(i)%list)
!    end do

!  end subroutine allocate_list_nonHalo_data !}}}

!***********************************************************************
!
!  routine build_block_particlelists
!
!> \brief   Allocates empty particlelist
!> \author  Phillip Wolfram
!> \date    04/15/2014
!> \details
!>  This routine allocates empty particlelist data structures
!
!-----------------------------------------------------------------------
   subroutine build_block_particlelists(domain, err)!{{{

      implicit none

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(in) :: domain

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_particle_list_type), pointer :: particlelist
      integer, pointer :: nParticles

      err = 0

      block => domain % blocklist
      do while (associated(block))
        ! allocate pointers
        call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
        call mpas_pool_get_dimension(meshPool, 'nParticles', nParticles)

        ! allocate the memory in its location for use
        LIGHT_DEBUG_WRITE('in build_block_particlelists: nParticles = ' 

        if (nParticles > 0) then
          allocate(block % particlelist)
          particlelist => block % particlelist

          !-------------------------------------------------------------
          ! populate list of particles from input data structures
          !-------------------------------------------------------------

          ! initialize the particlelist for population
          call build_new_particlelist(nParticles, particlelist, block % 
        end if

        block => block % next
      end do

   end subroutine build_block_particlelists!}}}

   subroutine clear_block_particlelists(domain, err) !{{{
     implicit none

     !-----------------------------------------------------------------
     ! input/output variables
     !-----------------------------------------------------------------
     type (domain_type), intent(in) :: domain

     !-----------------------------------------------------------------
     ! output variables
     !-----------------------------------------------------------------
     integer, intent(out) :: err !< Output: error flag

     !-----------------------------------------------------------------
     ! local variables
     !-----------------------------------------------------------------
     type (block_type), pointer :: block

     err = 0

     block => domain % blocklist
     do while (associated(block))

       call mpas_particle_list_destroy_particle_list(block % particlelis

       block => block % next
     end do

   end subroutine clear_block_particlelists !}}}

!***********************************************************************
!
!  routine read_haloData
!
!> \brief   Reads haloData from netCDF-injected struct arrays
!> \author  Phillip Wolfram
!> \date    04/15/2014
!> \details
!>  This routine reads haloData input for this MPAS-Ocean analysis membe
!
!-----------------------------------------------------------------------
   subroutine read_haloData(domain, err)!{{{

      implicit none

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(in) :: domain

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: lagrPartTrackPool
      type (mpas_pool_iterator_type) :: dimItr
      type (mpas_particle_list_type), pointer :: particlelist
      type (field1DReal), pointer :: field1DRealPointer
      !type (field2DReal), pointer :: field2DRealPointer
      type (field1DInteger), pointer :: field1DIntPointer
      integer, dimension(:), pointer :: array1DInt
      character (len=StrKIND) :: message

      err = 0

      block => domain % blocklist
      do while (associated(block))
        ! allocate pointers
        particlelist => block % particlelist
        call mpas_pool_get_subpool(block % structs, 'lagrPartTrackHalo',

        ! iterate over each member of the pool and make the relevant ass
        call mpas_pool_begin_iteration(lagrPartTrackPool)
        do while(mpas_pool_get_next_member(lagrPartTrackPool, dimItr))
          ! determine the type of data
          if (dimItr % memberType == MPAS_POOL_FIELD) then
            if (dimItr % dataType == MPAS_POOL_REAL) then
              call mpas_pool_get_field(lagrPartTrackPool, dimItr % membe
              LIGHT_DEBUG_WRITE(dimItr % memberName COMMA  ' = ')
              LIGHT_DEBUG_WRITE(field1DRealPointer % array)
              call add_halo_data_to_particle_list(particlelist, dimItr %
            elseif (dimItr % dataType == MPAS_POOL_INTEGER) then
              call mpas_pool_get_field(lagrPartTrackPool, dimItr % membe
              ! assign ioBlock explicitly during initial read
              if (dimItr % memberName == 'ioBlock') then
                field1DIntPointer % array = domain % dminfo % my_proc_id
                LIGHT_DEBUG_WRITE('ioBlock = ' COMMA  field1DIntPointer 
              end if
              LIGHT_DEBUG_WRITE(dimItr % memberName COMMA ' = ')
              LIGHT_DEBUG_WRITE(field1DIntPointer % array)
              call add_halo_data_to_particle_list(particlelist, dimItr %
            else
              LIGHT_DEBUG_WRITE("Different field type than implemented d
            end if
          elseif (dimItr % memberType == MPAS_POOL_DIMENSION) then
            ! ignore dimensions for now and have this code so they aren'
          else
            write(message, *) "Different type expected in registry for k
                              " in halo data for read-- don't know what 
            LIGHT_DEBUG_WRITE(message)
            ! false warning for
            !Different type expected in registry for key on_a_sphere in 
            !Different type expected in registry for key sphere_radius i
            !Different type expected in registry for key is_periodic in 
            !Different type expected in registry for key x_period in Hal
            !Different type expected in registry for key y_period in Hal
          end if
        end do

         block => block % next
      end do
      LIGHT_DEBUG_WRITE('Finished reading halo data')

   end subroutine read_haloData!}}}

!***********************************************************************
!
!  routine read_nonhaloData
!
!> \brief   Reads nonhaloData from netCDF-injected struct arrays
!> \author  Phillip Wolfram
!> \date    04/15/2014
!> \details
!>  This routine reads nonhaloData input for this MPAS-Ocean analysis me
!
!-----------------------------------------------------------------------
!  subroutine read_nonhaloData(domain, err)!{{{

!     implicit none

!     !-----------------------------------------------------------------
!     ! input/output variables
!     !-----------------------------------------------------------------
!     type (domain_type), intent(in) :: domain

!     !-----------------------------------------------------------------
!     ! output variables
!     !-----------------------------------------------------------------
!     integer, intent(out) :: err !< Output: error flag

!     !-----------------------------------------------------------------
!     ! local variables
!     !-----------------------------------------------------------------
!     type (block_type), pointer :: block
!     type (mpas_pool_type), pointer :: lagrPartTrackPool
!     type (mpas_pool_iterator_type) :: dimItr
!     type (mpas_particle_list_type), pointer :: particlelist
!     type (field1DReal), pointer :: field1DRealPointer
!     type (field1DInteger), pointer :: field1DIntPointer
!     character (len=StrKIND) :: message

!     err = 0

!     block => domain % blocklist
!     do while (associated(block))
!       ! allocate pointers
!       particlelist => block % particlelist
!       call mpas_pool_get_subpool(block % structs, 'lagrPartTrackNonHal

!       ! iterate over each member of the pool and make the relevant ass
!       call mpas_pool_begin_iteration(lagrPartTrackPool)
!       do while(mpas_pool_get_next_member(lagrPartTrackPool, dimItr))
!         ! determine the type of data
!         if (dimItr % memberType == MPAS_POOL_FIELD) then
!           if (dimItr % dataType == MPAS_POOL_REAL) then
!             call mpas_pool_get_field(lagrPartTrackPool, dimItr % membe
!             call add_nonhalo_data_to_particle_list(particlelist, dimIt
!           elseif (dimItr % dataType == MPAS_POOL_INTEGER) then
!             call mpas_pool_get_field(lagrPartTrackPool, dimItr % membe
!             call add_nonhalo_data_to_particle_list(particlelist, dimIt
!           else
!             LIGHT_DEBUG_WRITE("Different field type than implemented i
!           end if
!         elseif (dimItr % memberType == MPAS_POOL_DIMENSION) then
!           ! ignore dimensions for now and have this code so they aren'
!         else
!           write(message, *) "Different type expected in registry for k
!                             " in nonHalo data for read-- don't know wh
!           LIGHT_DEBUG_WRITE(message)
!         end if
!       end do

!       ! alternatively, could initialize these fields or just make sure

!        block => block % next
!     end do
!     LIGHT_DEBUG_WRITE('Finished reading non-halo data')

!  end subroutine read_nonhaloData!}}}

!***********************************************************************
!
!  routine mpas_particle_list_update_particle_block
!
!> \brief   Update particle block
!> \author  Phillip Wolfram
!> \date    10/28/2015
!> \details
!>  This routine updates the currentBlock for particles within the
!>  particlelist loop.
!
!-----------------------------------------------------------------------
   subroutine mpas_particle_list_update_particle_block(domain, block, pa
     implicit none
     type (domain_type), intent(inout) :: domain
     type (block_type), intent(inout), pointer :: block
     type (mpas_particle_type), intent(inout), pointer :: particle
     character(len=*), intent(in) :: poolname
     integer, intent(inout) :: iCell

     ! local variables
     type (mpas_pool_type), pointer :: lagrPartTrackCellsPool
     integer, dimension(:), pointer :: cellOwnerBlock
     integer, pointer :: currentBlock, transfered

     call mpas_pool_get_subpool(block % structs, trim(poolname), lagrPar
     call mpas_pool_get_array(lagrPartTrackCellsPool, 'cellOwnerBlock', 
     call mpas_pool_get_array(particle % haloDataPool, 'currentBlock', c
     if(cellOwnerBlock(iCell) /= currentBlock) then
       ! increment transfer counter
       call mpas_pool_get_array(particle % haloDataPool, 'transfered', t
       transfered = transfered + 1
       ! set new current block
       currentBlock = cellOwnerBlock(iCell)
       ! reset cell_id to be brute force computed on new block after tra
       iCell = -1
     end if

   end subroutine mpas_particle_list_update_particle_block !}}}

!***********************************************************************
!
!  routine mpas_particle_list_update_halos_start
!
!> \brief   Update halo
!> \author  Phillip Wolfram
!> \date    10/28/2015
!> \details
!>  This routine updates the halos for particles within the particlelist
!>  This facilitates a computational transfer of a particle from one dom
!>  to another.
!
!-----------------------------------------------------------------------
   subroutine mpas_particle_list_update_halos_start(domain, block, parti
       arrayIndex, destinationName, sendProcRecvList, sendProcSendList, 
     implicit none
     type (domain_type), intent(inout) :: domain
     type (block_type), intent(inout), pointer :: block
     type (mpas_particle_type), intent(inout), pointer :: particle
     character(len=*), intent(in) :: poolname
     ! 'ioBlock' and 'currentBlock' are options for destinationName
     character(len=*), intent(in) :: destinationName
     integer, intent(inout) :: iCell, arrayIndex
     integer, dimension(:), pointer, intent(inout) :: gsendProcNeighs
     logical, dimension(:,:), pointer, intent(inout) :: sendProcRecvList
     logical, dimension(:), pointer, intent(inout) :: sendProcSendList

     ! local variables
     integer :: currentProc, sendProc
     type (mpas_pool_type), pointer :: lagrPartTrackCellsPool
     integer, pointer :: currentBlock, sendBlock

     call mpas_pool_get_subpool(block % structs, trim(poolname), lagrPar
     call mpas_pool_get_array(particle % haloDataPool, 'currentBlock', c
     call mpas_pool_get_array(particle % haloDataPool, destinationName, 
     call mpas_get_owning_proc(domain % dminfo, currentBlock, currentPro
     call mpas_get_owning_proc(domain % dminfo, sendBlock, sendProc)

     ! increment data for receiving processors (sum should be total numb
     LIGHT_DEBUG_WRITE('destinationName=' COMMA destinationName)
     LIGHT_DEBUG_WRITE('g_sendProcNeighs=' COMMA gsendProcNeighs)
     LIGHT_DEBUG_WRITE('sendProc=' COMMA sendProc)
     ! do not need to transfer information for particles on-processor, t
     ! which is dependent upon current, on-processor particles
     if (sendProc /= domain % dminfo % my_proc_id) then
       arrayIndex = find_index(gsendProcNeighs, sendProc)
       sendProcRecvList(currentProc+1, arrayIndex) = .True.
     else
       ! consider the case where a particle on A has an sendProc of A an
       sendProcSendList(currentProc+1) = .True.
     end if
     ! must be computed after computational particles are transferred (t
   end subroutine mpas_particle_list_update_halos_start!}}}

!}}}

!-----------------------------------------------------------------------
!
! TESTING SUBROUTINES
!
!-----------------------------------------------------------------------
!{{{
   subroutine mpas_particle_list_test_neighscalc(domain, err) !{{{
      implicit none

      type (domain_type), intent(in) :: domain
      integer, intent(out) :: err !< Output: error flag
      type (block_type), pointer :: block

      err = 0
      block => domain % blocklist
      do while (associated(block))

        ! write out all blockNeighs and procNeighs
        call mpas_log_write( 'blockID = $i', intArgs=(/  block % blockID
        call mpas_log_write( 'blockNeighs = $i', intArgs=(/ block % bloc
        call mpas_log_write( 'procNeighs = $i', intArgs=(/ block % procN

        block => block % next
      end do

   end subroutine mpas_particle_list_test_neighscalc !}}}

   subroutine mpas_particle_list_test_numparticles_to_neighprocs(myproc,
     implicit none
     integer, intent(in) :: myproc
     integer, dimension(:), pointer, intent(in) :: procNeighs, ioProcNei

     integer :: i, numNeighs

     numNeighs = size(procNeighs)

     LIGHT_DEBUG_WRITE( 'myproc, procNeighs')
     do i=1,numNeighs
       LIGHT_DEBUG_WRITE(myproc COMMA procNeighs(i))
     end do
     if(associated(ioProcNeighs)) then
       LIGHT_DEBUG_WRITE( 'myproc, ioProcNeighs')
       numNeighs = size(ioProcNeighs)
       do i=1,numNeighs
         LIGHT_DEBUG_WRITE(myproc COMMA ioProcNeighs(i))
       end do
     end if

   end subroutine mpas_particle_list_test_numparticles_to_neighprocs !}}

   subroutine mpas_particle_list_test_num_current_particlelist(domain) !
     implicit none
     type (domain_type), intent(in) :: domain
     type (block_type), pointer :: block
     integer :: nPartList, nPartList_particles

     block => domain % blocklist
     do while(associated(block))
       ! THIS LINE CAUSED A VERY, VERY, VERY NASTY BUG-- BE CAREFUL ABOU
       nPartList = count_particlelist(block % particlelist)
       nPartList_particles = count_particlelist_particles(block % partic
       LIGHT_DEBUG_WRITE('block = ' COMMA block % blockID COMMA ' nPartL
       if (nPartList > nPartList_particles) then
         LIGHT_DEBUG_WRITE('Possible error! ' COMMA nPartList - nPartLis
       end if

       block => block % next
     end do

   end subroutine mpas_particle_list_test_num_current_particlelist!}}}

   subroutine test_currentBlock(domain) !{{{
     implicit none
     type (domain_type), intent(in) :: domain
     type (block_type), pointer :: block
     type (mpas_pool_type), pointer :: lagrPartTrackPool
     integer, dimension(:), pointer :: field1DInt
     integer :: currentBlock, countOnProc, i
     countOnProc = 0
     block => domain % blocklist
     do while(associated(block))
       call mpas_pool_get_subpool(block % structs, 'lagrPartTrackHalo', 
       call mpas_pool_get_array(lagrPartTrackPool, 'currentBlock', field
       do i=1,size(field1DInt(:))
         if (field1DInt(i) == block % blockID) countOnProc = countOnProc
       end do

       block => block % next
     end do
     LIGHT_DEBUG_WRITE('number of particles on processor = ' COMMA count

   end subroutine test_currentBlock !}}}

   subroutine test_num_particles_on_particlelist(listPL, nlist) !{{{
     implicit none
     integer, intent(in) :: nlist
     type (mpas_list_of_particle_list_type), dimension(:), pointer, inte

     integer :: i, sumtot, listparticles

     sumtot = 0
     do i = 1, nlist
       listparticles = count_particlelist(listPL(i)%list)
       LIGHT_DEBUG_WRITE('list i=' COMMA i COMMA ' nparticles=' COMMA li
       sumtot = sumtot + listparticles
     end do
     LIGHT_DEBUG_WRITE('total_on_list=' COMMA sumtot)
   end subroutine test_num_particles_on_particlelist !}}}
!}}}


end module ocn_particle_list
! vim: foldmethod=marker
