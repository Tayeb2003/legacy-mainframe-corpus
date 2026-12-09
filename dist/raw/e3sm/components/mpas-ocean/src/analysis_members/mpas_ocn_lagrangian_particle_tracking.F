! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_lagrangian_particle_tracking
!
!> \brief MPAS ocean analysis mode member: lagrangian_particle_tracking
!> \author Phillip J. Wolfram
!> \date   02/20/14 and 07/23/2015
!> \details
!>  MPAS ocean analysis core member: lagrangian particle tracking
!>  module computes Lagrangian particle trajectories and associated
!>  diagnostics
!-----------------------------------------------------------------------
#define COMMA ,
#ifdef MPAS_DEBUG
#define LIGHT_DEBUG_WRITE(Z) !  print *, Z
#define LIGHT_DEBUG_ALL_WRITE(Z) ! print *, Z
#else
#define LIGHT_DEBUG_WRITE(Z)  ! print *, Z
#define LIGHT_DEBUG_ALL_WRITE(Z) ! print *, Z
#endif

#define LIGHT_ERROR_WRITE(Z)  print *, Z
#define LIGHT_WARNING_WRITE(Z)  print *, Z

module ocn_lagrangian_particle_tracking

   use mpas_timer
   use mpas_dmpar
   use mpas_timekeeping
   use mpas_stream_manager

   use ocn_constants
   use ocn_config
   use ocn_diagnostics_variables

   use ocn_particle_list
   use ocn_lagrangian_particle_tracking_interpolations
   use ocn_lagrangian_particle_tracking_reset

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

   public :: ocn_init_lagrangian_particle_tracking, &
             ocn_compute_lagrangian_particle_tracking, &
             ocn_restart_lagrangian_particle_tracking, &
             ocn_finalize_lagrangian_particle_tracking

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   ! neighboring processors and arrays for send numbers / recvs, total n
   ! allocated in init, deallocated in finalize
   ! these globals could be moved to the framework component, as well
   ! as quite a few of the subroutines
   integer, dimension(:), pointer :: g_compProcNeighsNearby => null(), g

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_lagrangian_particle_tracking
!
!> \brief   Initialize MPAS-Ocean analysis member
!> \author  Phillip J. Wolfram
!> \date    02/20/14
!> \details
!>  This routine conducts all initializations required for the
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_init_lagrangian_particle_tracking(domain, err)!{{{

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
      logical :: resetParticles

      err = 0

      LIGHT_DEBUG_WRITE('starting ocn_init_lagrangian_particle_tracking'
      !call mpas_timer_start("totalLPT")
      call mpas_timer_start("initLPT")

      ! resets likely are unnecessary
      !call mpas_stream_mgr_reset_alarms(stream_manager, streamID='lagrP
      !call mpas_stream_mgr_reset_alarms(stream_manager, streamID='lagrP

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! init
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      ! build up the particles lists and fill them with their data
      call mpas_particle_list_build_and_assign_particle_list(domain, err
      ! now we have built the particlelist for a given block
      LIGHT_DEBUG_WRITE('finished building and allocating particles in i

      ! parallel code:

      ! get "MPI halos" for communication of particles in halo during co
      call mpas_particle_list_build_computation_halos(domain, err, g_com
      LIGHT_DEBUG_WRITE('finished building and computational halos')

      ! get "MPI halos" for IO communication during write and restart st
      ! AllToAll Computation!
      call mpas_particle_list_build_halos(domain, err, 'currentBlock', g
      LIGHT_DEBUG_WRITE('g_ioProcNeighs=' COMMA g_ioProcNeighs)
      LIGHT_DEBUG_WRITE('finished building io halos')

      ! transfer particles to their appropriate blocks (currentBlock) vi
      ! note, don't necessarily need to have g_ionSend and g_ionRecv com
#ifdef MPAS_DEBUG
      call mpas_timer_start("trans_from_block_to_blockLPT")
      call mpas_particle_list_test_numparticles_to_neighprocs(domain % d
#endif
      ! move particles to the 'currentBlock'
      call mpas_particle_list_transfer_particles_from_block_to_named_blo
        g_ioProcNeighs)
#ifdef MPAS_DEBUG
      call mpas_timer_stop("trans_from_block_to_blockLPT")
      !call MPI_Barrier(domain % dminfo % comm, err)
#endif

      ! tests to make sure all the values are ok !{{{
#ifdef MPAS_DEBUG
      call mpas_particle_list_test_neighscalc(domain, err)
      call mpas_particle_list_test_numparticles_to_neighprocs(domain % d
      call mpas_particle_list_test_num_current_particlelist(domain)
#endif
      LIGHT_DEBUG_WRITE('g_compProcNeighsNearby = ' COMMA g_compProcNeig
      !}}}

!      ! now set sums for autocorrelation calculation to be zero
!      call zero_autocorrelation_sums(domain)

      ! previous compute startup calls
      call intialize_wachspress_coefficients(domain, err)
      call initalize_fields(domain, err)
      call compute_velocity_on_potentialdensity_surface(domain,err,1)
      call compute_velocity_on_potentialdensity_surface(domain,err,2)
      call initialize_particle_properties(domain,2,err)
      call write_lagrangian_particle_tracking(domain, err)

      ! set up particle reset condition
      call ocn_setup_particle_reset_condition(domain, err)

      LIGHT_DEBUG_WRITE('finished ocn_init_lagrangian_particle_tracking'
      call mpas_timer_stop("initLPT")

      !call mpas_timer_stop("totalLPT")

   end subroutine ocn_init_lagrangian_particle_tracking!}}}


!***********************************************************************
!
!  routine ocn_compute_lagrangian_particle_tracking
!
!> \brief   Compute MPAS-Ocean analysis member
!> \author  Phillip J. Wolfram
!> \date    02/20/14
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------
   subroutine ocn_compute_lagrangian_particle_tracking(domain, timeLevel

      implicit none
      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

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
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: scratchPool
      type (mpas_pool_type), pointer :: tracersPool
      type (mpas_pool_type), pointer :: lagrPartTrackFieldsPool, lagrPar
      integer, dimension(:), pointer :: cellOwnerBlock
      integer, pointer :: currentBlock, ioBlock, indexToParticleID, tran
      type (mpas_particle_list_type), pointer :: particlelist
      type (mpas_particle_type), pointer :: particle

      real (kind=RKIND), dimension(3) :: particlePosition, particleVeloc
      real (kind=RKIND), pointer :: xParticle, yParticle, zParticle, buo
!        lonVel, latVel, sumU, sumV, sumUU, sumUV, sumVV
      real (kind=RKIND), pointer :: lonParticle, latParticle
      real (kind=RKIND), dimension(3) :: xSubStep, diffSubStep, diffPart
      real (kind=RKIND), pointer :: zLevelParticle
      real (kind=RKIND), dimension(:,:), pointer :: areaBArray
      real (kind=RKIND), dimension(:), pointer :: bottomDepth, ssh
      type (field2DReal), pointer :: normalVelocity, uVertexVelocity, vV

      real (kind=RKIND), dimension(:,:), pointer :: uVertexVelocityArray
                                                    buoyancyTimeInterp

      real(kind=RKIND), dimension(:), pointer :: xCell, yCell, zCell
      real(kind=RKIND), dimension(:), pointer :: xVertex, yVertex, zVert

      integer, dimension(:,:), pointer :: verticesOnCell, boundaryVertex
      integer, dimension(:), pointer :: maxLevelCell, indexToCellID

      integer theVertex, iLevel, iLevelBuoyancy, aVertex, &
        nSteps, timeStep, subStep, subStepOrder, timeInterpOrder, aTimeL
      integer, pointer :: nCells, nVertLevels, iCell
      integer, dimension(:), pointer :: nCellVerticesArray
      integer, dimension(:,:), pointer :: cellsOnCell
      integer, dimension(:,:), pointer :: cellsOnVertex
      logical :: resetParticles

      real (kind=RKIND), dimension(4) :: kWeightK, kWeightKVert
      real (kind=RKIND), dimension(3,4) :: kWeightX
      real (kind=RKIND), dimension(4) :: kWeightXVert
      real (kind=RKIND), dimension(4) :: kWeightT, kWeightTVert
      real (kind=RKIND), dimension(3,5) :: kCoeff
      real (kind=RKIND), dimension(5) :: kCoeffVert
      real (kind=RKIND), dimension(2) :: timeCoeff
      real (kind=RKIND) :: dt, dtSim, tSubStep
      real (kind=RKIND), pointer :: dtParticle
      real (kind=RKIND) :: zSubStep
      real (kind=RKIND) :: diffSubStepVert, diffParticlePositionVert, pa
      real (kind=RKIND) :: buoyancyInterp
      integer, pointer :: verticalTreatment, indexLevel
      type (MPAS_timeInterval_type) :: timeStepESMF
      logical :: resetParticle, resetParticleAny
      integer :: err_tmp

      ! sampling variables
      ! active tracers
      integer, pointer :: index_temperature, &
                          index_salinity
      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers

      real (kind=RKIND), pointer :: particleTemperature

      real (kind=RKIND), pointer :: particleSalinity

      ! BGC tracers
      integer, pointer :: index_DIC, &
                          index_ALK, &
                          index_PO4, &
                          index_NO3, &
                          index_SiO3, &
                          index_NH4, &
                          index_Fe, &
                          index_O2
      real (kind=RKIND), dimension(:,:,:), pointer :: ecosysTracers

      ! DIC
      real (kind=RKIND), pointer :: particleDIC

      ! ALK
      real (kind=RKIND), pointer :: particleALK

      ! PO4
      real (kind=RKIND), pointer :: particlePO4

      ! NO3
      real (kind=RKIND), pointer :: particleNO3

      ! SiO3
      real (kind=RKIND), pointer :: particleSiO3

      ! NH4
      real (kind=RKIND), pointer :: particleNH4

      ! Fe
      real (kind=RKIND), pointer :: particleFe

      ! O2
      real (kind=RKIND), pointer :: particleO2

      REAL (kind=RKIND), parameter :: eps=1e-12


      err = 0

      !! don't do compute for debugging purposes
      !call mpas_log_write( 'Computing Lagrangian Particle Tracking -- N
      !return

      dminfo = domain % dminfo

      LIGHT_DEBUG_WRITE('Computing Lagrangian Particle Tracking...')
      !call mpas_timer_start("totalLPT")
      call mpas_timer_start("computeLPT")

      if (trim(config_AM_lagrPartTrack_reset_criteria) == 'none') then
        resetParticles = .False.
      else
        resetParticles = .True.
      end if

      ! get the most recent velocities on the potential density surfaces
#ifdef MPAS_DEBUG
      call mpas_timer_start("velocity_pot_density_LPT")
#endif
      call compute_velocity_on_potentialdensity_surface(domain,err,2)
#ifdef MPAS_DEBUG
      call mpas_timer_stop("velocity_pot_density_LPT")
#endif

      resetParticleAny = .False.

      block => domain % blocklist
      do while (associated(block)) !{{{
#ifdef MPAS_DEBUG
        call mpas_timer_start("memtasksLPT")
#endif
        ! allocate scratch memory / setup pointers / get block !{{{
        call mpas_pool_get_subpool(block % structs, 'state', statePool)
        call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
        call mpas_pool_get_subpool(block % structs, 'scratch', scratchPo
        call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
        call mpas_pool_get_subpool(block % structs, 'lagrPartTrackFields
        call mpas_pool_get_subpool(block % structs, 'lagrPartTrackScratc
        call mpas_pool_get_subpool(block % structs, 'lagrPartTrackCells'

        ! particlelist should be stored in the structs pool probably (ne
        particlelist => block % particlelist

        call mpas_pool_get_array(meshPool, 'xCell', xCell)
        call mpas_pool_get_array(meshPool, 'yCell', yCell)
        call mpas_pool_get_array(meshPool, 'zCell', zCell)
        call mpas_pool_get_array(meshPool, 'xVertex', xVertex)
        call mpas_pool_get_array(meshPool, 'yVertex', yVertex)
        call mpas_pool_get_array(meshPool, 'zVertex', zVertex)
        call mpas_pool_get_array(lagrPartTrackCellsPool, 'wachspressArea
        buoyancyTimeInterp => potentialDensity

        ! note, originally this was diagnostics % state % normalVelocity
        ! now there is a time level so selection of the correct time lev
        ! the issue is large, nearly NAN normalVelocities with timeLevel
        call mpas_pool_get_field(statePool, 'normalVelocity', normalVelo
        call mpas_pool_get_array(statePool, 'ssh', ssh, timeLevel=timeLe
        ! potentially a costly function call, but ensures halos are ok
        !call mpas_dmpar_exch_halo_field(normalVelocity)
        call mpas_pool_get_field(statePool, 'layerThickness', layerThick

        ! sampling variables
        call mpas_pool_get_array(tracersPool, 'activeTracers', activeTra
        call mpas_pool_get_dimension(tracersPool, 'index_temperature', i
        call mpas_pool_get_dimension(tracersPool, 'index_salinity', inde
        if (config_use_ecosysTracers) then
          call mpas_pool_get_array(tracersPool, 'ecosysTracers', ecosysT
          call mpas_pool_get_dimension(tracersPool, 'index_DIC', index_D
          call mpas_pool_get_dimension(tracersPool, 'index_ALK', index_A
          call mpas_pool_get_dimension(tracersPool, 'index_PO4', index_P
          call mpas_pool_get_dimension(tracersPool, 'index_NO3', index_N
          call mpas_pool_get_dimension(tracersPool, 'index_SiO3', index_
          call mpas_pool_get_dimension(tracersPool, 'index_NH4', index_N
          call mpas_pool_get_dimension(tracersPool, 'index_Fe', index_Fe
          call mpas_pool_get_dimension(tracersPool, 'index_O2', index_O2
        end if

        call mpas_pool_get_array(meshPool, 'verticesOnCell', verticesOnC
        call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDepth)
        call mpas_pool_get_array(meshPool, 'boundaryVertex', boundaryVer
        call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)

        call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
        call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevel
        call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nCellVertices
        call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
        call mpas_pool_get_array(meshPool, 'cellsOnVertex', cellsOnVerte
        call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellI
        !}}}

        ! super-cycling:
        ! get the appropriate time scale for particle integration, e.g.,
        if (trim(config_AM_lagrPartTrack_compute_interval) == 'dt') then
          ! from time step value
          ! would eventually need to correspond to domain dt, but for no
          ! global constant
          call mpas_set_timeInterval(timeStepESMF, timeString=config_dt,
          ! using the output interval
        else if (trim(config_AM_lagrPartTrack_compute_interval) == 'outp
          LIGHT_ERROR_WRITE('LIGHT output mode is not yet supported!')
          !! from output interval
          !call MPAS_stream_mgr_get_property(domain % streamManager, con
          !                                  MPAS_STREAM_PROPERTY_REF_TI
          !write(*,*) 'config_AM_lagrPartTrack_output_stream = ', config
          !write(*,*) 'config_dt= ', config_dt
          !call mpas_set_timeInterval(timeStepESMF, timeString=config_dt
        else
          ! using specified interval from timestring
          call mpas_set_timeInterval(timeStepESMF, timeString=trim(confi
        end if
        call mpas_get_timeInterval(timeStepESMF, dt=dtSim)
        LIGHT_DEBUG_WRITE('dtSim = ' COMMA dtSim)

        !{{{
        ! flip previous time level to back (switching memory pointers)
        call mpas_pool_shift_time_levels(lagrPartTrackFieldsPool)
        call mpas_pool_get_field(lagrPartTrackFieldsPool, 'uVertexVeloci
        call mpas_pool_get_field(lagrPartTrackFieldsPool, 'vVertexVeloci
        call mpas_pool_get_field(lagrPartTrackFieldsPool, 'wVertexVeloci
#ifdef MPAS_DEBUG
        call mpas_timer_stop("memtasksLPT")
#endif

#ifdef MPAS_DEBUG
        call mpas_timer_start("reconst_filter_LPT")
#endif
        ! need to handle periodicity within functions below for vertex r
        call ocn_vertex_reconstruction(config_AM_lagrPartTrack_filter_nu
          layerThickness % array, normalVelocity % array, &
          uVertexVelocity, vVertexVelocity, wVertexVelocity)
#ifdef MPAS_DEBUG
        call mpas_timer_stop("reconst_filter_LPT")
        LIGHT_DEBUG_ALL_WRITE('uVertexVelocity=' COMMA uVertexVelocity %
        LIGHT_DEBUG_ALL_WRITE('vVertexVelocity=' COMMA vVertexVelocity %
        LIGHT_DEBUG_ALL_WRITE('wVertexVelocity=' COMMA wVertexVelocity %
#endif
        !}}}

        LIGHT_DEBUG_WRITE('beginning particle loop with particlelist ass
#ifdef MPAS_DEBUG
        call mpas_particle_list_test_num_current_particlelist(domain)
#endif

        !!!!!!!!!! LOOP OVER PARTICLES !!!!!!!!!!
        ! update the particle position (just from initialized value for 
        ! this is a loop over particle list and its datastructures
        do while(associated(particlelist)) !{{{
          ! get pointers / option values
          particle => particlelist % particle

          ! get values {{{
#ifdef MPAS_DEBUG
          call mpas_timer_start("memtasksLPT")
#endif
          call mpas_pool_get_array(particle % haloDataPool, 'xParticle',
          call mpas_pool_get_array(particle % haloDataPool, 'yParticle',
          call mpas_pool_get_array(particle % haloDataPool, 'zParticle',
          call mpas_pool_get_array(particle % haloDataPool, 'lonParticle
          call mpas_pool_get_array(particle % haloDataPool, 'latParticle

          ! compute particle lat/lon position
          call convert_latlon_from_xyz(latParticle, lonParticle, xPartic

          particlePosition(1) = xParticle
          particlePosition(2) = yParticle
          particlePosition(3) = zParticle

          call mpas_pool_get_array(particle % haloDataPool, 'zLevelParti

          call mpas_pool_get_array(particle % haloDataPool, 'verticalTre
          call mpas_pool_get_array(particle % haloDataPool, 'indexLevel'
          call mpas_pool_get_array(particle % haloDataPool, 'dtParticle'
          call mpas_pool_get_array(particle % haloDataPool, 'buoyancyPar
          call mpas_pool_get_array(particle % haloDataPool, 'indexToPart
          call mpas_pool_get_array(particle % haloDataPool, 'currentCell
          call mpas_pool_get_array(particle % haloDataPool, 'currentCell

          ! sampling variables
          call mpas_pool_get_array(particle % haloDataPool, 'particleTem
          call mpas_pool_get_array(particle % haloDataPool, 'particleSal

          if (config_use_ecosysTracers) then
            call mpas_pool_get_array(particle % haloDataPool, 'particleD
            call mpas_pool_get_array(particle % haloDataPool, 'particleA
            call mpas_pool_get_array(particle % haloDataPool, 'particleP
            call mpas_pool_get_array(particle % haloDataPool, 'particleN
            call mpas_pool_get_array(particle % haloDataPool, 'particleS
            call mpas_pool_get_array(particle % haloDataPool, 'particleN
            call mpas_pool_get_array(particle % haloDataPool, 'particleF
            call mpas_pool_get_array(particle % haloDataPool, 'particleO
          end if

!          call mpas_pool_get_array(particle % haloDataPool, 'lonVel', l
!          call mpas_pool_get_array(particle % haloDataPool, 'latVel', l
!          call mpas_pool_get_array(particle % haloDataPool, 'sumU', sum
!          call mpas_pool_get_array(particle % haloDataPool, 'sumV', sum
!          call mpas_pool_get_array(particle % haloDataPool, 'sumUU', su
!          call mpas_pool_get_array(particle % haloDataPool, 'sumUV', su
!          call mpas_pool_get_array(particle % haloDataPool, 'sumVV', su
#ifdef MPAS_DEBUG
          call mpas_timer_stop("memtasksLPT")
#endif
          ! process timers / particle reset functions here (need a timer
          ! some set of initial values for the reset
          !}}}

          !!!!!!!!!! COMPUTE TIME STEP INFORMATION !!!!!!!!!!
#ifdef MPAS_DEBUG
          call mpas_timer_start("time_step_LPT")
#endif
          ! adjust time step for consistency with integer number of step
          nSteps = ceiling(dtSim/dtParticle)
          dt = dtSim/nSteps

          !!!!!!!!!! ASSIGN TEMPORAL INTEGRATION COEFFICIENTS !!!!!!!!!!
          ! kCoeff   is (3,subStepOrder+1)
          ! kWeightX is subStepOrder
          ! kWeightK is subStepOrder
          ! kWeightT is subStepOrder
          select case (config_AM_lagrPartTrack_timeIntegration) !{{{
            case(1) ! EE integration
              kWeightK(1) = 0.0_RKIND

              kWeightT(1) = 0.0_RKIND

              kWeightX(:,1) = 1.0_RKIND

              subStepOrder = 1
            case(2) ! RK2 integration
              kWeightK(1) = 0.0_RKIND
              kWeightK(2) = 0.5_RKIND

              kWeightT(1) = 0.0_RKIND
              kWeightT(2) = 0.5_RKIND

              kWeightX(:,1) = 0.0_RKIND
              kWeightX(:,2) = 1.0_RKIND

              subStepOrder = 2
            case(4) ! RK4 integration
              kWeightK(1) = 0.0_RKIND
              kWeightK(2) = 0.5_RKIND
              kWeightK(3) = 0.5_RKIND
              kWeightK(4) = 1.0_RKIND

              kWeightT(1) = 0.0_RKIND
              kWeightT(2) = 0.5_RKIND
              kWeightT(3) = 0.5_RKIND
              kWeightT(4) = 1.0_RKIND

              kWeightX(:,1) = 1.0_RKIND/6.0_RKIND
              kWeightX(:,2) = 1.0_RKIND/3.0_RKIND
              kWeightX(:,3) = 1.0_RKIND/3.0_RKIND
              kWeightX(:,4) = 1.0_RKIND/6.0_RKIND

              subStepOrder = 4
            case default ! RK2 integration
              kWeightK(1) = 0.0_RKIND
              kWeightK(2) = 0.5_RKIND

              kWeightT(1) = 0.0_RKIND
              kWeightT(2) = 0.5_RKIND

              kWeightX(:,1) = 0.0_RKIND
              kWeightX(:,2) = 1.0_RKIND

              subStepOrder = 2
          end select  !}}}

          ! use same integration coefficients for the vertical
          kWeightKVert = kWeightK
          kWeightXVert = kWeightX(1,:)
          kWeightTVert = kWeightT
          kCoeffVert   = kCoeff(1,:)

          !!!!!!!!!! LOOP OVER TIME STEPS !!!!!!!!!!
          do timeStep = 1, nSteps !{{{
            ! kCoeff   is (3,subStepOrder+1)
            kCoeff = 0.0_RKIND
            kCoeffVert = 0.0_RKIND
            ! compute first
            do subStep = 1, subStepOrder !{{{

              !!!!!!!!!! COMPUTE PARTICLE SUBSTEP POSITIONS USE FOR VELO
              ! horizontal
              xSubStep = particlePosition
              diffSubStep = kWeightK(subStep) * kCoeff(:,subStep)

              if(kWeightK(subStep) /= 0.0_RKIND) then
                ! project substep to correct spherical shell because dif
#ifdef MPAS_DEBUG
                call mpas_timer_start("particle_horizontal_movementLPT")
#endif
                call particle_horizontal_movement(meshPool, xSubStep, di
#ifdef MPAS_DEBUG
                call mpas_timer_stop("particle_horizontal_movementLPT")
#endif
              end if

              ! vertical
              zSubStep = zLevelParticle
              diffSubStepVert = kWeightKVert(subStep) * kCoeffVert(subSt

              if(kWeightKVert(subStep) /= 0.0_RKIND) then
                zSubStep = zSubStep + diffSubStepVert
              end if

              ! get new time step (tm = (timestep-1)*dt)
              tSubStep = (timeStep-1 + kWeightT(subStep)) * dt

              !!!!!!!!!! GET SPECIFIC CELL INDICES AND GEOMETRY !!!!!!!!

              ! determine cell location
#ifdef MPAS_DEBUG
              call mpas_timer_start("get_validated_cell_idLPT")
#endif
              LIGHT_DEBUG_WRITE('beginning of substeps')
              call get_validated_cell_id(nCells, xCell,yCell,zCell , xVe
                xSubStep(1),xSubStep(2),xSubStep(3), meshPool, &
                nCellVerticesArray, verticesOnCell, iCell, nCellVertices
              LIGHT_DEBUG_WRITE('iCell=' COMMA iCell)
#ifdef MPAS_DEBUG
              call mpas_timer_stop("get_validated_cell_idLPT")
#endif

              if(verticalTreatment /= 4) then
                ! other cases using zSubStep for iLevel and vertical int
#ifdef MPAS_DEBUG
                call mpas_timer_start("mpas_get_vertical_idLPT")
#endif
                ! must have inputs into mpas_get_vertical_id be positive
                iLevel = mpas_get_vertical_id(maxLevelCell(iCell), -zSub
#ifdef MPAS_DEBUG
                call mpas_timer_stop("mpas_get_vertical_idLPT")
#endif
                LIGHT_DEBUG_WRITE('iLevel=' COMMA iLevel)
              end if

              !!!!!!!!!! TEMPORALLY INTERPOLATE TIME FIELD !!!!!!!!!!
              ! use these coefficients to just get the velocity at n
              !timeInterpOrder = 1
              !timeCoeff(1) =1.0_RKIND
              ! use these coefficients to just get the velocity at n+1
              !timeInterpOrder = 2
              !timeCoeff(1) =0.0_RKIND
              !timeCoeff(2) =1.0_RKIND
              ! get interpolation coefficients for linear interpolation 
              timeInterpOrder = 2
              timeCoeff(1) = tSubStep / dtSim
              timeCoeff(2) = 1.0_RKIND - timeCoeff(1)

              ! ensure that buoyancy is fixed for each run
              buoyancyInterp = buoyancyParticle
              ! return interpolated horizontal velocity "particleVelocit

#ifdef MPAS_DEBUG
              call mpas_timer_start("velocity_time_interpolationLPT")
#endif
              call velocity_time_interpolation(particleVelocity, particl
                lagrPartTrackFieldsPool, &
                timeInterpOrder, timeCoeff, iCell, iLevel, buoyancyInter
                verticalTreatment, indexLevel, nCellVertices, verticesOn
                xSubStep, zSubStep, zMid, zTop, vertVelocityTop, xVertex
#ifdef MPAS_DEBUG
              call mpas_timer_stop("velocity_time_interpolationLPT")
#endif

              !!!!!!!!!! FORM INTEGRATION WEIGHTS kj !!!!!!!!!!
              kCoeff(:,subStep+1) = dt * particleVelocity
              kCoeffVert(subStep+1) = dt * particleVelocityVert
            end do

            !!!!!!!!!! UPDATE PARTICLE POSITIONS !!!!!!!!!!
            !!!!!!!!!! HORIZONTAL AND VERTICAL CONSIDERED SEPARATELY !!!
            diffParticlePosition = 0.0_RKIND
            diffParticlePositionVert = 0.0_RKIND
            do subStep = 1, subStepOrder
              ! first complete particle integration
              diffParticlePosition = diffParticlePosition + kWeightX(:,s
              diffParticlePositionVert = diffParticlePositionVert + kWei
            end do
            ! now, make sure particle position is still on same spherica
#ifdef MPAS_DEBUG
            call mpas_timer_start("particle_horizontal_movementLPT")
#endif
            call particle_horizontal_movement(meshPool, particlePosition
#ifdef MPAS_DEBUG
            call mpas_timer_stop("particle_horizontal_movementLPT")
#endif
            ! now can do any vertical movements independent of the horiz
            ! that was just calculated ( probably need to have more outp
            ! and aggregate here
            zLevelParticle = zLevelParticle + diffParticlePositionVert

          end do !}}}
#ifdef MPAS_DEBUG
          call mpas_timer_stop("time_step_LPT")
#endif
          !}}}

          !!!!!!!!!! PERFORM SAMPLING (VELOCITY, TEMP, SALINITY, ETC) AN
          ! this could be done just before the output anyway

          ! need iCell computed for final position
          ! need scalar values interpolated in time to yield single valu
          ! probably need to store zMid too, including flipping it
          ! get updated cell location
#ifdef MPAS_DEBUG
          call mpas_timer_start("get_validated_cell_idLPT")
#endif
          LIGHT_DEBUG_WRITE('do sampling')
          call get_validated_cell_id(nCells, xCell,yCell,zCell , xVertex
            particlePosition(1),particlePosition(2),particlePosition(3),
            nCellVerticesArray, verticesOnCell, iCell, nCellVertices, ce
#ifdef MPAS_DEBUG
          call mpas_timer_stop("get_validated_cell_idLPT")
#endif

          call get_vertical_level_info(iLevel, zLevelParticle, &
            verticalTreatment, maxLevelCell, iCell, buoyancyInterp, buoy
            zMid, indexLevel, ssh, bottomDepth, indexToParticleID)

           !! sampling setup (if needed)
           !if (&
           !  config_AM_lagrPartTrack_sample_temperature .or. &
           !  config_AM_lagrPartTrack_sample_salinity) then

           !end if

           ! store global cell ID
           currentCellGlobalID = indexToCellID(iCell)

           if ( associated(activeTracers) ) then
             if (config_AM_lagrPartTrack_sample_temperature) then
              !call mpas_log_write(' testing output for temperature')
              if (config_AM_lagrPartTrack_sample_horizontal_interp) then
                call interp_scalars(particleTemperature, activeTracers(i
                  verticesOnCell(:,iCell), nCellVerticesArray(iCell), &
                  particlePosition(1),particlePosition(2),particlePositi
                  xVertex(verticesOnCell(1:nCellVerticesArray(iCell),iCe
                  yVertex(verticesOnCell(1:nCellVerticesArray(iCell),iCe
                  zVertex(verticesOnCell(1:nCellVerticesArray(iCell),iCe
                  xCell, yCell, zCell, &
                  meshPool, &
                  cellsOnVertex, &
                  verticalTreatment, maxLevelCell, iCell, buoyancyPartic
                  zLevelParticle, zMid, indexLevel)
              else
                call interp_cell_scalars(iLevel, maxLevelCell(iCell), -z
                  activeTracers(index_temperature,:,iCell), particleTemp
              end if
              !call mpas_log_write('done testing output for temperature'
             end if

             if (config_AM_lagrPartTrack_sample_salinity) then
              !call mpas_log_write(' testing output for salinity')
              if (config_AM_lagrPartTrack_sample_horizontal_interp) then
                call interp_scalars(particleSalinity, activeTracers(inde
                  verticesOnCell(:,iCell), nCellVerticesArray(iCell), &
                  particlePosition(1),particlePosition(2),particlePositi
                  xVertex(verticesOnCell(1:nCellVerticesArray(iCell),iCe
                  yVertex(verticesOnCell(1:nCellVerticesArray(iCell),iCe
                  zVertex(verticesOnCell(1:nCellVerticesArray(iCell),iCe
                  xCell, yCell, zCell, &
                  meshPool, &
                  cellsOnVertex, &
                  verticalTreatment, maxLevelCell, iCell, buoyancyPartic
                  zLevelParticle, zMid, indexLevel)
              else
                call interp_cell_scalars(iLevel, maxLevelCell(iCell), -z
                  activeTracers(index_salinity,:,iCell), particleSalinit
              end if
              !call mpas_log_write('done testing output for salinity')
             end if
           end if

           if (config_use_ecosysTracers) then
             call mpas_pool_get_array(tracersPool, 'ecosysTracers', ecos
             if ( associated(ecosysTracers) ) then
               if (config_AM_lagrPartTrack_sample_DIC) then
                 !call mpas_log_write('testing output for DIC')
                 if (config_AM_lagrPartTrack_sample_horizontal_interp) t
                   call interp_scalars(particleDIC, ecosysTracers(index_
                     verticesOnCell(:,iCell), nCellVerticesArray(iCell),
                     particlePosition(1),particlePosition(2),particlePos
                     xVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     yVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     zVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     xCell, yCell, zCell, &
                     meshPool, &
                     cellsOnVertex, &
                     verticalTreatment, maxLevelCell, iCell, buoyancyPar
                     zLevelParticle, zMid, indexLevel)
                 else
                   call interp_cell_scalars(iLevel, maxLevelCell(iCell),
                     ecosysTracers(index_DIC,:,iCell), particleDIC)
                 end if
                 !call mpas_log_write('done testing output for DIC')
               end if

               if (config_AM_lagrPartTrack_sample_ALK) then
                 !call mpas_log_write('testing output for ALK')
                 if (config_AM_lagrPartTrack_sample_horizontal_interp) t
                   call interp_scalars(particleALK, ecosysTracers(index_
                     verticesOnCell(:,iCell), nCellVerticesArray(iCell),
                     particlePosition(1),particlePosition(2),particlePos
                     xVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     yVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     zVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     xCell, yCell, zCell, &
                     meshPool, &
                     cellsOnVertex, &
                     verticalTreatment, maxLevelCell, iCell, buoyancyPar
                     zLevelParticle, zMid, indexLevel)
                 else
                   call interp_cell_scalars(iLevel, maxLevelCell(iCell),
                     ecosysTracers(index_ALK,:,iCell), particleALK)
                 end if
                 !call mpas_log_write('done testing output for ALK')
               end if

               if (config_AM_lagrPartTrack_sample_PO4) then
                 !call mpas_log_write('testing output for PO4')
                 if (config_AM_lagrPartTrack_sample_horizontal_interp) t
                   call interp_scalars(particlePO4, ecosysTracers(index_
                     verticesOnCell(:,iCell), nCellVerticesArray(iCell),
                     particlePosition(1),particlePosition(2),particlePos
                     xVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     yVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     zVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     xCell, yCell, zCell, &
                     meshPool, &
                     cellsOnVertex, &
                     verticalTreatment, maxLevelCell, iCell, buoyancyPar
                     zLevelParticle, zMid, indexLevel)
                 else
                   call interp_cell_scalars(iLevel, maxLevelCell(iCell),
                     ecosysTracers(index_PO4,:,iCell), particlePO4)
                 end if
                 !call mpas_log_write('done testing output for PO4')
               end if

               if (config_AM_lagrPartTrack_sample_NO3) then
                 !call mpas_log_write('testing output for NO3')
                 if (config_AM_lagrPartTrack_sample_horizontal_interp) t
                   call interp_scalars(particleNO3, ecosysTracers(index_
                     verticesOnCell(:,iCell), nCellVerticesArray(iCell),
                     particlePosition(1),particlePosition(2),particlePos
                     xVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     yVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     zVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     xCell, yCell, zCell, &
                     meshPool, &
                     cellsOnVertex, &
                     verticalTreatment, maxLevelCell, iCell, buoyancyPar
                     zLevelParticle, zMid, indexLevel)
                 else
                   call interp_cell_scalars(iLevel, maxLevelCell(iCell),
                     ecosysTracers(index_NO3,:,iCell), particleNO3)
                 end if
                 !call mpas_log_write('done testing output for NO3')
               end if

               if (config_AM_lagrPartTrack_sample_SiO3) then
                 !call mpas_log_write('testing output for SiO3')
                 if (config_AM_lagrPartTrack_sample_horizontal_interp) t
                   call interp_scalars(particleSiO3, ecosysTracers(index
                     verticesOnCell(:,iCell), nCellVerticesArray(iCell),
                     particlePosition(1),particlePosition(2),particlePos
                     xVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     yVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     zVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     xCell, yCell, zCell, &
                     meshPool, &
                     cellsOnVertex, &
                     verticalTreatment, maxLevelCell, iCell, buoyancyPar
                     zLevelParticle, zMid, indexLevel)
                 else
                   call interp_cell_scalars(iLevel, maxLevelCell(iCell),
                     ecosysTracers(index_SiO3,:,iCell), particleSiO3)
                 end if
                 !call mpas_log_write('done testing output for SiO3')
               end if

               if (config_AM_lagrPartTrack_sample_NH4) then
                 !call mpas_log_write('testing output for NH4')
                 if (config_AM_lagrPartTrack_sample_horizontal_interp) t
                   call interp_scalars(particleNH4, ecosysTracers(index_
                     verticesOnCell(:,iCell), nCellVerticesArray(iCell),
                     particlePosition(1),particlePosition(2),particlePos
                     xVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     yVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     zVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     xCell, yCell, zCell, &
                     meshPool, &
                     cellsOnVertex, &
                     verticalTreatment, maxLevelCell, iCell, buoyancyPar
                     zLevelParticle, zMid, indexLevel)
                 else
                   call interp_cell_scalars(iLevel, maxLevelCell(iCell),
                     ecosysTracers(index_NH4,:,iCell), particleNH4)
                 end if
                 !call mpas_log_write('done testing output for NH4')
               end if

               if (config_AM_lagrPartTrack_sample_Fe) then
                 !call mpas_log_write('testing output for Fe')
                 if (config_AM_lagrPartTrack_sample_horizontal_interp) t
                   call interp_scalars(particleFe, ecosysTracers(index_F
                     verticesOnCell(:,iCell), nCellVerticesArray(iCell),
                     particlePosition(1),particlePosition(2),particlePos
                     xVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     yVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     zVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     xCell, yCell, zCell, &
                     meshPool, &
                     cellsOnVertex, &
                     verticalTreatment, maxLevelCell, iCell, buoyancyPar
                     zLevelParticle, zMid, indexLevel)
                 else
                   call interp_cell_scalars(iLevel, maxLevelCell(iCell),
                     ecosysTracers(index_Fe,:,iCell), particleFe)
                 end if
                 !call mpas_log_write('done testing output for Fe')
               end if

               if (config_AM_lagrPartTrack_sample_O2) then
                 !call mpas_log_write('testing output for O2')
                 if (config_AM_lagrPartTrack_sample_horizontal_interp) t
                   call interp_scalars(particleO2, ecosysTracers(index_O
                     verticesOnCell(:,iCell), nCellVerticesArray(iCell),
                     particlePosition(1),particlePosition(2),particlePos
                     xVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     yVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     zVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     xCell, yCell, zCell, &
                     meshPool, &
                     cellsOnVertex, &
                     verticalTreatment, maxLevelCell, iCell, buoyancyPar
                     zLevelParticle, zMid, indexLevel)
                 else
                   call interp_cell_scalars(iLevel, maxLevelCell(iCell),
                     ecosysTracers(index_O2,:,iCell), particleO2)
                 end if
                 !call mpas_log_write('done testing output for O2')
               end if
             end if
           end if

!          ! compute necessary information for autocorrelation !{{{
!          ! get the updated velocity
!          ! ensure that buoyancy is fixed for each run
!          buoyancyInterp = buoyancyParticle
!          ! we just need the last part of the velocity field interpolat
!          timeInterpOrder = 2
!          timeCoeff(1) = 0.0_RKIND
!          timeCoeff(2) = 1.0_RKIND
!          ! return interpolated horizontal velocity "particleVelocity" 
!          ! noting we use the final positions
!#ifdef MPAS_DEBUG
!          call mpas_timer_start("velocity_time_interpolationLPT")
!#endif
!          call velocity_time_interpolation(particleVelocity, particleVe
!            lagrPartTrackFieldsPool, &
!            timeInterpOrder, timeCoeff, iCell, iLevel, buoyancyInterp, 
!            verticalTreatment, indexLevel, nCellVertices, verticesOnCel
!            particlePosition, zLevelParticle, zMid, zTop, vertVelocityT
!            meshPool, areaBArray)
!#ifdef MPAS_DEBUG
!          call mpas_timer_stop("velocity_time_interpolationLPT")
!#endif
          ! convert horizontal velocity to lat/lon velocity

!          ! store velocity for use in computing normalized autocorrelat
!#ifdef MPAS_DEBUG
!          call mpas_timer_start("mpas_convert_xyz_velocity_to_latlonLPT
!#endif
!          call mpas_convert_xyz_velocity_to_latlon(lonVel, latVel, part
!#ifdef MPAS_DEBUG
!          call mpas_timer_stop("mpas_convert_xyz_velocity_to_latlonLPT"
!#endif

!          ! now store components needed to compute integral timescale
!#ifdef MPAS_DEBUG
!          call mpas_timer_start("storeSingleParticleStats")
!#endif
!          sumU = sumU + lonVel
!          sumV = sumV + latVel
!          sumUU = sumUU + lonVel*lonVel
!          sumUV = sumUV + lonVel*latVel
!          sumVV = sumVV + latVel*latVel
!#ifdef MPAS_DEBUG
!          call mpas_timer_stop("storeSingleParticleStats")
!#endif
          !}}}

          ! properly store particle position (because we can't store arr
          ! work entirely in vectors
          xParticle = particlePosition(1)
          yParticle = particlePosition(2)
          zParticle = particlePosition(3)

          ! compute particle lat/lon position
          call convert_latlon_from_xyz(latParticle, lonParticle, xPartic

          !!!!!!!!!! PASS PARTICLES FROM PROCESSOR TO PROCESSOR !!!!!!!!
          ! note, assumes that integration above didn't move particle pa
          !{{{
          ! 1. determine if iCell is on halo (just set each particle's c
          ! 2. determine owning block in halo, update particle's current

          ! determine currentBlock ownership of iCell
          ! and set cellOwnerBlock to be current block
#ifdef MPAS_DEBUG
          call mpas_timer_start("particleAssignments")
#endif

          resetParticle = .False.
          if (resetParticles) then   ! need to link to currentBlockReset
            ! determine if particles should be reset based on different 
            call ocn_evaluate_particle_reset_condition(domain, block, pa
          end if
          resetParticleAny = resetParticleAny .or. resetParticle

          if (.not. resetParticle) then
            ! update halo fields for particles moving from adjacent comp
            call mpas_particle_list_update_particle_block(domain, block,
          end if

#ifdef MPAS_DEBUG
          call mpas_timer_stop("particleAssignments")
#endif
          !}}}

          ! get next particle to process on the list
          particlelist => particlelist % next
        end do !}}}

        ! get next block
        block => block % next
      end do !}}}

      !!!!!!!!!! PASS PARTICLES FROM PROCESSOR TO PROCESSOR !!!!!!!!!!
      ! MPI calls
      ! 3. place particle on temporary list to be sent to processor, rem
      ! 4. pass list of particles to owning block (outside block loop so
      ! 5. delete all particles on the temporary lists (potentially if o
      !    because they have been permenantly moved to block owning the 
      !
      ! Items 3-5 should be able to be described in terms of current cod
      ! noting that the most important thing is to ensure that the parti
      ! updated.  Then, a routine can be called to make sure particles a
      ! currentBlocks

      ! particle transfer can then occur from computational processor to
#ifdef MPAS_DEBUG
      call mpas_timer_start("trans_from_block_to_blockLPT")
#endif
      if (resetParticles .and. resetParticleAny) then
         ! need to link to currentBlockReset for communication
         call mpas_particle_list_build_halos(domain, err, 'currentBlockR
         ! take the union of this halo with the particle computation hal
         call mpas_particle_list_self_union_halo_lists(g_compProcNeighs,
                                                       domain % dminfo %
      else
        allocate(g_compProcNeighs(size(g_compProcNeighsNearby)))
        g_compProcNeighs = g_compProcNeighsNearby
      end if
      call mpas_particle_list_transfer_particles_from_block_to_named_blo
        g_compProcNeighs)
      deallocate(g_compProcNeighs)
#ifdef MPAS_DEBUG
      call mpas_timer_stop("trans_from_block_to_blockLPT")
#endif

      ! do IO communications if this is an output time step
      if (mpas_stream_mgr_ringing_alarms(domain % streamManager, streamI
          direction=MPAS_STREAM_OUTPUT, ierr=err)) then
        call write_lagrangian_particle_tracking(domain, err)
      end if

      call mpas_timer_stop("computeLPT")
      !call mpas_timer_stop("totalLPT")

      LIGHT_DEBUG_WRITE('finished computing Lagrangian Particle Tracking

   end subroutine ocn_compute_lagrangian_particle_tracking!}}}

!***********************************************************************
!
!  routine ocn_restart_lagrangian_particle_tracking
!
!> \brief   Save restart for MPAS-Ocean analysis member
!> \author  Phillip J. Wolfram
!> \date    02/20/14 and 07/23/15
!> \details
!>  This routine conducts computation required to save a restart state
!>  for the MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------
   subroutine ocn_restart_lagrangian_particle_tracking(domain, err)!{{{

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

      err = 0

      !call mpas_timer_start("totalLPT")

      ! do restart if this is a restart step
      if (mpas_stream_mgr_ringing_alarms(domain % streamManager, streamI
          direction=MPAS_STREAM_OUTPUT, ierr=err)) then

        call mpas_timer_start("restartLPT")
        LIGHT_DEBUG_WRITE('start ocn_restart_lagrangian_particle_trackin

        ! note, difference here is that nonhalo data may not be needed f
        ! restart, but including here for now for simplity of the code
        call write_lagrangian_particle_tracking(domain, err)

        LIGHT_DEBUG_WRITE('end ocn_restart_lagrangian_particle_tracking'
        call mpas_timer_stop("restartLPT")
      end if

      !call mpas_timer_stop("totalLPT")

   end subroutine ocn_restart_lagrangian_particle_tracking!}}}

!***********************************************************************
!
!  routine write_lagrangian_particle_tracking
!
!> \brief   Driver for MPAS-Ocean analysis output
!> \author  Phillip Wolfram
!> \date    02/20/14
!> \details
!>  This routine writes all output for this MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------
   subroutine write_lagrangian_particle_tracking(domain, err)!{{{

      implicit none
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

      err = 0

      LIGHT_DEBUG_WRITE('start write_lagrangian_particle_tracking')
      !call mpas_timer_start("totalLPT")
      call mpas_timer_start("writeLPT")

      !call mpas_particle_list_test_num_current_particlelist(domain)

      ! transfer particles to their appropriate blocks (ioBlock) via MPI
      ! note, don't necessarily need to have g_ionSend and g_ionRecv com
      !call mpas_log_write( 'g_ioProcNeighs = $i',MPAS_LOG_OUT, intArgs=
#ifdef MPAS_DEBUG
      call mpas_timer_start("trans_from_block_to_blockLPT")
#endif
      ! depreciated (can just use update_halo_io to keep g_ioProcNeighs 
      !! get "MPI halos" for IO communication during write and restart s
      call mpas_particle_list_build_halos(domain, err, 'ioBlock', g_ioPr
      ! transfer the data
      call mpas_particle_list_transfer_particles_from_block_to_named_blo
        g_ioProcNeighs)
      deallocate(g_ioProcNeighs)
#ifdef MPAS_DEBUG
      call mpas_timer_stop("trans_from_block_to_blockLPT")
#endif

      ! write out all the data, sorting to make sure that shuffled parti
      ! are ouptut correctly (done separately in each function, could be
      ! pulled out as an optimization)
      call mpas_particle_list_write_halo_data(domain, err)
      ! there is not currently any halo data (don't need to communicate 
      !call mpas_particle_list_write_nonhalo_data(domain, err)

#ifdef MPAS_DEBUG
      call mpas_particle_list_test_num_current_particlelist(domain)
#endif
      ! need to now remove the io particles (remove particles that don't
      ! correct currentBlock)
      call mpas_particle_list_remove_particles_not_on_current_block(doma

#ifdef MPAS_DEBUG
      call mpas_particle_list_test_num_current_particlelist(domain)
#endif
      LIGHT_DEBUG_WRITE('end write_lagrangian_particle_tracking')
      call mpas_timer_stop("writeLPT")
      !call mpas_timer_stop("totalLPT")


   end subroutine write_lagrangian_particle_tracking!}}}

!***********************************************************************
!
!  routine ocn_finalize_lagrangian_particle_tracking
!
!> \brief   Finalize MPAS-Ocean analysis member
!> \author  Phillip J. Wolfram
!> \date    02/20/14
!> \details
!>  This routine conducts all finalizations required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------
   subroutine ocn_finalize_lagrangian_particle_tracking(domain, err)!{{{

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
      integer :: timeLev

      !call mpas_timer_start("totalLPT")
      call mpas_timer_start("finalizeLPT")
      err = 0

      LIGHT_DEBUG_WRITE('start ocn_finalize_lagrangian_particle_tracking
      block => domain % blocklist
      do while (associated(block))
        call mpas_particle_list_destroy_particle_list(block % particleli
        block => block %  next
      end do

      deallocate(g_compProcNeighsNearby)

      LIGHT_DEBUG_WRITE('end ocn_finalize_lagrangian_particle_tracking')
      call mpas_timer_stop("finalizeLPT")
      !call mpas_timer_stop("totalLPT")

   end subroutine ocn_finalize_lagrangian_particle_tracking!}}}

!-----------------------------------------------------------------------
!
! PRIVATE SUBROUTINES
!
!-----------------------------------------------------------------------
!{{{

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! SUBROUTINE GET_VALIDATED_CELL_ID
   !
   ! Computes the validated cell ID for a particular location base on pr
   ! Phillip Wolfram 06/18/2014
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine get_validated_cell_id(nCells, xCell,yCell,zCell , xVertex,
       xSubStep,ySubStep,zSubStep, meshPool, nCellVerticesArray, vertice
       iCell, nCellVertices, cellsOnCell)

     implicit none

     ! intent (in)
     integer, intent(in) :: nCells  !< number of cells
     integer, dimension(:,:), pointer, intent(in) :: verticesOnCell   !<
     integer, dimension(:), pointer, intent(in) :: nCellVerticesArray
     real (kind=RKIND), dimension(:), intent(in) :: xCell,yCell,zCell  !
     real (kind=RKIND), dimension(:), intent(in) :: xVertex,yVertex,zVer
     real (kind=RKIND), intent(in) :: xSubStep,ySubStep,zSubStep
     type (mpas_pool_type), intent(in), pointer :: meshPool   ! meshPool
     integer, dimension(:,:), intent(in) :: cellsOnCell       ! cell con

     !intent (out)
     integer, intent(inout) :: iCell
     integer, intent(out) :: nCellVertices
     character (len=StrKIND) :: message
#ifdef MPAS_DEBUG
     logical, pointer :: is_periodic
     real(kind=RKIND), pointer :: x_period, y_period
     logical, pointer :: on_a_sphere
     real(kind=RKIND), dimension(:), pointer :: xtmp, ytmp
     integer :: i
     call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)
     call mpas_pool_get_config(meshPool, 'is_periodic', is_periodic)
     call mpas_pool_get_config(meshPool, 'x_period', x_period)
     call mpas_pool_get_config(meshPool, 'y_period', y_period)
#endif

     ! get cell index
!#ifdef MPAS_DEBUG
!     iCell = -1
!#endif
     call mpas_get_nearby_cell_index(nCells, xCell,yCell,zCell ,  &
       xSubStep,ySubStep,zSubStep, meshPool, iCell, cellsOnCell, nCellVe

     nCellVertices = nCellVerticesArray(iCell)

#ifdef MPAS_DEBUG
     ! check to make sure the horizontal location is valid, otherwise re
     ! call mpas_log_write( 'max verticesOnCell = $i nVertices = $i',MPA
     if (on_a_sphere .or. .not. is_periodic) then
       if(.not. point_in_cell(nCellVertices, &
         xVertex(verticesOnCell(1:nCellVertices,iCell)), &
         yVertex(verticesOnCell(1:nCellVertices,iCell)), &
         zVertex(verticesOnCell(1:nCellVertices,iCell)), &
         xSubStep,ySubStep,zSubStep , on_a_sphere)) then
           write(message, *) 'Point (', xSubStep, ySubStep, zSubStep , '
           LIGHT_DEBUG_WRITE(message)
           write(message, *) 'Cell  (', xCell(iCell), yCell(iCell), zCel
           LIGHT_DEBUG_WRITE(message)
           LIGHT_DEBUG_WRITE('xVertex = ' COMMA xVertex(verticesOnCell(1
           LIGHT_DEBUG_WRITE('yVertex = ' COMMA yVertex(verticesOnCell(1
           LIGHT_DEBUG_WRITE('zVertex = ' COMMA zVertex(verticesOnCell(1
       end if
     else
       allocate(xtmp(nCellVertices), ytmp(nCellVertices))
       do i = 1, nCellVertices
         xtmp(i) = mpas_fix_periodicity(xVertex(verticesOnCell(i,iCell))
         ytmp(i) = mpas_fix_periodicity(yVertex(verticesOnCell(i,iCell))
       end do
       if(.not. point_in_cell(nCellVertices, xtmp, ytmp, &
         zVertex(verticesOnCell(1:nCellVertices,iCell)), &
         xSubStep,ySubStep,zSubStep , on_a_sphere)) then
           write(message, *) 'Point (', xSubStep, ySubStep, zSubStep, ')
           LIGHT_DEBUG_WRITE(message)
           write(message, *) 'Cell  (', xCell(iCell), yCell(iCell), zCel
           LIGHT_DEBUG_WRITE(message)
           LIGHT_DEBUG_WRITE('xVertex = ' COMMA xtmp)
           LIGHT_DEBUG_WRITE('yVertex = ' COMMA ytmp)
           LIGHT_DEBUG_WRITE('zVertex = ' COMMA zVertex(verticesOnCell(1
       end if
       deallocate(xtmp, ytmp)
     end if
#endif

   end subroutine get_validated_cell_id

#ifdef MPAS_DEBUG
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! FUNCTION POINT_IN_CELL
   !
   ! Check to make sure point (xp,yp,zp) is within cell iCell (implicit 
   ! Phillip Wolfram 05/01/2014
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   logical function point_in_cell(nVertices, xv,yv,zv , xp,yp,zp, on_a_s
     implicit none

     integer, intent(in) :: nVertices                         ! number o
     real (kind=RKIND), dimension(:), intent(in) :: xv,yv,zv  ! cell ver
     real (kind=RKIND), intent(in) :: xp,yp,zp                ! point lo
     logical, intent(in) :: on_a_sphere                       ! flag des

     integer :: aPoint, v1, v0
     real (kind=RKIND) :: pointRadius   ! magnitude of a point radius
     real (kind=RKIND), dimension(3) :: pPoint                    ! poin
     real (kind=RKIND), dimension(3, nVertices) :: pVertices      ! vert
     real (kind=RKIND), dimension(3) :: vec1, vec2, crossProd     ! temp
     integer, dimension(nVertices+1) :: cyclePlusOne

     ! normalize locations to same spherical shell (unit) for direct com
     if (on_a_sphere) then
       pointRadius = sqrt(xp*xp + yp*yp + zp*zp)
       pPoint = (/ xp/pointRadius , yp/pointRadius , zp/pointRadius /)
       do aPoint = 1, nVertices
         pointRadius = sqrt(xv(aPoint)*xv(aPoint) + yv(aPoint)*yv(aPoint
         pVertices(:,aPoint) = (/ xv(aPoint), yv(aPoint), zv(aPoint) /) 
       end do
     else
       pPoint = (/ xp,yp,zp /)
       do aPoint = 1, nVertices
         pVertices(:, aPoint) = (/ xv(aPoint), yv(aPoint), zv(aPoint) /)
       end do
     end if

     ! build up vertex cycle for the cell
     do aPoint = 1, nVertices-1
       cyclePlusOne(aPoint) = aPoint + 1
     end do
     cyclePlusOne(nVertices) = 1

     ! check, using cross-products, that point is within the cell, assum
     point_in_cell = .true.
     do aPoint = 1, nVertices
       ! get indices of points
       v0 = aPoint
       v1 = cyclePlusOne(aPoint)

       ! compute the local vectors
       vec1 = pVertices(:,v1) - pVertices(:,v0)
       vec2 = pPoint - pVertices(:,v0)

       ! compute the cross product and dot with normal, if negative we a
       ! we only need to fail on a single test!
       call mpas_cross_product_in_r3(vec1,vec2,crossProd)
       if (on_a_sphere) then
         if(sum(crossProd*pVertices(:,v0)) < 0) then
           point_in_cell = .false.
         end if
       else
         if(crossProd(3) < 0) then
           point_in_cell = .false.
         end if
       end if

     end do

   end function point_in_cell!}}}
#endif

!***********************************************************************
!
!  routine initalize_fields
!
!> \brief   Initialize fields
!> \author  Phillip Wolfram
!> \date    05/22/2014
!> \details
!>  This routine inializes the fields necessary for particle tracking
!
!-----------------------------------------------------------------------
   subroutine initalize_fields(domain, err)!{{{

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
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: lagrPartTrackFieldsPool, lagrPar
      real(kind=RKIND), dimension(:,:), pointer :: normalVelocity, layer
      integer :: timeLev
      type (field2DReal), pointer :: uVV, vVV, wVV
      real (kind=RKIND), dimension(:,:), pointer :: potentialDensity

      !call mpas_log_write( 'inialize_vertex_velocity start')

      err = 0

      block => domain % blocklist
      do while (associated(block))
        ! setup pointers / get block
        call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
        call mpas_pool_get_subpool(block % structs, 'lagrPartTrackFields
        call mpas_pool_get_subpool(block % structs, 'lagrPartTrackScratc
        call mpas_pool_get_subpool(block % structs, 'lagrPartTrackCells'

        !! initialize field for RBF (needed depending upon calling patte
        !call mpas_initialize_vectors(meshPool)
        !call mpas_init_reconstruct(meshPool)

        ! initialize fresh memory for both levels
        do timeLev = 1, 2
          ! connect variables to pointer array
          call mpas_pool_get_field(lagrPartTrackFieldsPool, 'uVertexVelo
          call mpas_pool_get_field(lagrPartTrackFieldsPool, 'vVertexVelo
          call mpas_pool_get_field(lagrPartTrackFieldsPool, 'wVertexVelo

          ! initialize, but could potentially remove these lines
          uVV % array = 0.0_RKIND
          vVV % array = 0.0_RKIND
          wVV % array = 0.0_RKIND

         ! make sure memory has been allocated
#ifdef MPAS_DEBUG
         if(.not.associated(uVV) .or. &
            .not.associated(vVV) .or. &
            .not.associated(wVV)) then
            LIGHT_DEBUG_WRITE('[u,v,w]VertexVelocity memory not allocate
          end if
#endif

          call mpas_pool_get_subpool(block % structs, 'state', statePool
          call mpas_pool_get_array(statePool, 'normalVelocity', normalVe
          call mpas_pool_get_array(statePool, 'layerThickness', layerThi

          ! get new time level velocity (linear RBF)
          !call mpas_log_write( 'uVV= $f',MPAS_LOG_OUT, realArgs=(/ uVV 
#ifdef MPAS_DEBUG
          call mpas_timer_start("init_reconst_filter_LPT")
#endif
          call ocn_vertex_reconstruction(config_AM_lagrPartTrack_filter_
            lagrPartTrackScratchPool, lagrPartTrackCellsPool, &
            layerThickness, normalVelocity, uVV, vVV, wVV)
#ifdef MPAS_DEBUG
          call mpas_timer_stop("init_reconst_filter_LPT")
#endif

        end do

        block => block %  next
      end do
      !call mpas_log_write( 'inialize_vertex_velocity end')

   end subroutine initalize_fields!}}}

!***********************************************************************
!
!  routine initalize_wachspress_coefficients
!
!> \brief   Initialize Wachspress coefficients
!> \author  Phillip Wolfram
!> \date    01/26/2015
!> \details
!>  This routine inializes the B_i Wachspress coefficients which are
!>  static in time
!
!-----------------------------------------------------------------------
   subroutine intialize_wachspress_coefficients(domain, err) !{{{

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
      type (mpas_pool_type), pointer :: lagrPartTrackCellsPool
      type (mpas_pool_type), pointer :: meshPool
      integer  :: nVertices, iCell, i, im1, i0, ip1, iVertex
      integer, pointer :: nCells
      real (kind=RKIND), dimension(:), allocatable :: xv,yv,zv
      real (kind=RKIND), dimension(3) :: v1, v2, v3
      real (kind=RKIND), pointer :: radiusLocal
      integer, dimension(:,:), pointer :: verticesOnCell
      integer, dimension(:), pointer :: nCellVerticesArray
      real (kind=RKIND), dimension(:), pointer :: xVertex, yVertex, zVer
      real (kind=RKIND), dimension(:), pointer :: xCell, yCell, zCell
      real (kind=RKIND), dimension(:,:), pointer :: areaBArray
      logical, pointer :: on_a_sphere, is_periodic
      real(kind=RKIND), pointer :: x_period, y_period

      err = 0

      block => domain % blocklist
      do while (associated(block))
        ! setup pointers / get block
        call mpas_pool_get_subpool(block % structs, 'lagrPartTrackCells'
        call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
        call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)
        call mpas_pool_get_config(meshPool, 'is_periodic', is_periodic)
        call mpas_pool_get_config(meshPool, 'x_period', x_period)
        call mpas_pool_get_config(meshPool, 'y_period', y_period)
        call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
        call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nCellVertices
        call mpas_pool_get_config(meshPool, 'sphere_radius', radiusLocal
        call mpas_pool_get_array(meshPool, 'verticesOnCell', verticesOnC
        call mpas_pool_get_array(meshPool, 'xVertex', xVertex)
        call mpas_pool_get_array(meshPool, 'yVertex', yVertex)
        call mpas_pool_get_array(meshPool, 'zVertex', zVertex)
        call mpas_pool_get_array(meshPool, 'xCell', xCell)
        call mpas_pool_get_array(meshPool, 'yCell', yCell)
        call mpas_pool_get_array(meshPool, 'zCell', zCell)
        call mpas_pool_get_array(lagrPartTrackCellsPool, 'wachspressArea

        ! compute B_i coefficients
        areaBArray = 0.0_RKIND
        do iCell = 1, nCells
          nVertices = nCellVerticesArray(iCell)
          allocate(xv(nVertices), yv(nVertices), zv(nVertices))
          if (on_a_sphere .or. .not. is_periodic) then
            xv = xVertex(verticesOnCell(:,iCell))
            yv = yVertex(verticesOnCell(:,iCell))
            zv = zVertex(verticesOnCell(:,iCell))
          else
            do iVertex=1,nVertices
              xv(iVertex) = mpas_fix_periodicity(xVertex(verticesOnCell(
                xCell(iCell), x_period)
              yv(iVertex) = mpas_fix_periodicity(yVertex(verticesOnCell(
                yCell(iCell), y_period)
              zv(iVertex) = zVertex(verticesOnCell(iVertex,iCell))
            end do
          end if
          do i = 1, nVertices
            ! compute first area B_i
            ! get vertex indices
            im1 = mod(nVertices + i - 2, nVertices) + 1
            i0  = mod(nVertices + i - 1, nVertices) + 1
            ip1 = mod(nVertices + i    , nVertices) + 1

            ! precompute B_i areas
            ! always the same because B_i independent of xp,yp,zp
            v1(1) = xv(im1)
            v1(2) = yv(im1)
            v1(3) = zv(im1)
            v2(1) = xv(i0)
            v2(2) = yv(i0)
            v2(3) = zv(i0)
            v3(1) = xv(ip1)
            v3(2) = yv(ip1)
            v3(3) = zv(ip1)
            areaBArray(iCell, i) = mpas_triangle_signed_area(v1, v2, v3,
          end do
          deallocate(xv, yv, zv)

        end do


        block => block %  next
      end do

   end subroutine intialize_wachspress_coefficients !}}}

!***********************************************************************
!
!  routine compute_velocity_on_potentialdensity_surface
!
!> \brief   compute_velocity_on_potentialdensity_surface
!> \author  Phillip Wolfram
!> \date    09/15/2014
!> \details
!>  This routine interpolates the velocity field onto the potential
!>  density surface
!
!-----------------------------------------------------------------------
  subroutine compute_velocity_on_potentialdensity_surface(domain,err,aTi

      implicit none

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(in) :: domain
      integer, intent(in) :: aTimeLevel

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: meshPool, lagrPartTrackCellsPool
      real (kind=RKIND), dimension(:,:), pointer :: zonVel, merVel, dept
      real (kind=RKIND), dimension(:), pointer :: buoyancySurfaceValues
      integer, pointer :: nBuoyancySurfaces, nCells
      real (kind=RKIND), dimension(:,:), pointer :: buoyancy
      integer :: iLevel, aBuoyancySurface, iCell
      integer, dimension(:), pointer :: maxLevelCell
      real (kind=RKIND) :: phiInterp                       !< location t
      real (kind=RKIND) :: alpha
      integer :: iHigh, iLow, aval
      real (kind=RKIND) :: eps=1e-14_RKIND

      LIGHT_DEBUG_WRITE('compute_velocity_on_potentialdensity_surface st

      err = 0

      block => domain % blocklist
      do while (associated(block))
        ! get pools
        call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
        call mpas_pool_get_subpool(block % structs, 'lagrPartTrackCells'
        ! connect variables to pointer array
        normalVelocityMer => velocityMeridional
        normalVelocityZon => velocityZonal
        call mpas_pool_get_array(lagrPartTrackCellsPool, 'buoyancySurfac
        call mpas_pool_get_array(lagrPartTrackCellsPool, 'buoyancySurfac
        call mpas_pool_get_array(lagrPartTrackCellsPool, 'buoyancySurfac
        buoyancy => potentialDensity
        call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
        call mpas_pool_get_dimension(meshPool, 'nBuoyancySurfaces', nBuo
        call mpas_pool_get_array(lagrPartTrackCellsPool,'buoyancySurface
        call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)

        LIGHT_DEBUG_ALL_WRITE('nBuoyancySurfaces  =' COMMA nBuoyancySurf
        LIGHT_DEBUG_ALL_WRITE('buoyancySurfaceValues=' COMMA buoyancySur
        LIGHT_DEBUG_ALL_WRITE('size(buoyancy)=' COMMA size(buoyancy))
        LIGHT_DEBUG_ALL_WRITE('shape(buoyancy)=' COMMA shape(buoyancy))
        zonVel = -9999.0_RKIND
        merVel = -9999.0_RKIND
        ! for each buoyancy surface
        do aBuoyancySurface = 1, nBuoyancySurfaces
          ! for each cell
          do iCell = 1, nCells

            phiInterp = buoyancySurfaceValues(aBuoyancySurface)

            ! get correct vertical levels

            iLevel = mpas_get_vertical_id(maxLevelCell(iCell), phiInterp

            if(iLevel < 1) then
              ! top level
              if (iLevel == 0) then
                aval = maxloc(buoyancy(1:maxLevelCell(iCell),iCell),1)
                ! bottom level
              else if (iLevel == -1) then
                aval = minloc(buoyancy(1:maxLevelCell(iCell),iCell),1)
              end if
              zonVel(aBuoyancySurface, iCell) = normalVelocityZon(aval,i
              merVel(aBuoyancySurface, iCell) = normalVelocityMer(aval,i
              depth(aBuoyancySurface, iCell)  = zMid(aval,iCell)
            else
              ! perform the interpolation
              call get_bounding_indices(iLow, iHigh, phiInterp, buoyancy
              ! get alpha between points
              if(abs(buoyancy(iHigh,iCell) - buoyancy(iLow,iCell)) < eps
                ! we really can't distinguish between each of these poin
                ! average of both
                alpha = 0.5_RKIND
              else
                alpha = (phiInterp - buoyancy(iLow,iCell))/(buoyancy(iHi
              end if

              ! interpolate to the correct surface
              zonVel(aBuoyancySurface, iCell) = alpha * normalVelocityZo
                                  (1.0_RKIND - alpha) * normalVelocityZo
              merVel(aBuoyancySurface, iCell) = alpha * normalVelocityMe
                                  (1.0_RKIND - alpha) * normalVelocityMe
              depth(aBuoyancySurface, iCell)  = alpha * zMid(iHigh, iCel
                                  (1.0_RKIND - alpha) * zMid(iLow, iCell
            end if

          end do

        end do

        block => block %  next
      end do
      LIGHT_DEBUG_WRITE('compute_velocity_on_potentialdensity_surface en

   end subroutine compute_velocity_on_potentialdensity_surface !}}}

!***********************************************************************
!
!  routine initialize_particle_properties
!
!> \brief   Initialize particle properties
!> \author  Phillip Wolfram
!> \date    09/24/2014
!> \details
!>  This routine initializes particle data for
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------
   subroutine initialize_particle_properties(domain, timeLevel, err)!{{{

      implicit none
      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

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
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: scratchPool
      type (mpas_pool_type), pointer :: lagrPartTrackFieldsPool, lagrPar
      integer, dimension(:), pointer :: cellOwnerBlock
      integer, pointer :: currentBlock, ioBlock, indexToParticleID, tran
      integer :: currentProc, ioProc
      type (mpas_particle_list_type), pointer :: particlelist
      type (mpas_particle_type), pointer :: particle

      real (kind=RKIND), dimension(3) :: particlePosition, particleVeloc
      real (kind=RKIND), pointer :: xParticle, yParticle, zParticle, lon
!        lonVel, latVel, sumU, sumV, sumUU, sumUV, sumVV
      real (kind=RKIND), pointer :: lonParticle, latParticle
      real (kind=RKIND), dimension(3) :: xSubStep, diffSubStep, diffPart
      real (kind=RKIND), pointer :: zLevelParticle
      real (kind=RKIND), dimension(:,:), pointer :: areaBArray
      real (kind=RKIND), dimension(:), pointer :: bottomDepth
      type (field2DReal), pointer :: normalVelocity, uVertexVelocity, vV

      real (kind=RKIND), dimension(:,:), pointer :: uVertexVelocityArray
                                                    buoyancyTimeInterp

      real(kind=RKIND), dimension(:), pointer :: xCell, yCell, zCell
      real(kind=RKIND), dimension(:), pointer :: xVertex, yVertex, zVert

      integer, dimension(:,:), pointer :: verticesOnCell, boundaryVertex
      integer, dimension(:), pointer :: maxLevelCell, indexToCellID

      integer theVertex, iLevel, iLevelBuoyancy, aVertex, &
        nSteps, timeStep, subStep, subStepOrder, timeInterpOrder, aTimeL
      integer, pointer :: nCells, nVertLevels
      integer, dimension(:), pointer :: nCellVerticesArray
      integer, dimension(:,:), pointer :: cellsOnCell
      integer, dimension(:,:), pointer :: cellsOnVertex
      logical, dimension(:,:), pointer :: ioProcRecvList
      logical, dimension(:), pointer :: ioProcSendList
      logical, pointer :: onSphere

      real (kind=RKIND), dimension(4) :: kWeightK, kWeightKVert
      real (kind=RKIND), dimension(3,4) :: kWeightX
      real (kind=RKIND), dimension(4) :: kWeightXVert
      real (kind=RKIND), dimension(4) :: kWeightT, kWeightTVert
      real (kind=RKIND), dimension(3,5) :: kCoeff
      real (kind=RKIND), dimension(5) :: kCoeffVert
      real (kind=RKIND), dimension(2) :: timeCoeff
      real (kind=RKIND) :: dt, dtSim, tSubStep
      real (kind=RKIND), pointer :: dtParticle
      real (kind=RKIND) :: zSubStep
      real (kind=RKIND) :: diffSubStepVert, diffParticlePositionVert, pa
      real (kind=RKIND) :: buoyancyInterp
      real (kind=RKIND), pointer :: sphereRadius
      integer, pointer :: verticalTreatment, indexLevel, iCell, currentC

      type (mpas_pool_type), pointer :: tracersPool
      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers
      integer, pointer :: index_temperature, index_salinity
      real (kind=RKIND), pointer :: particleTemperature
      real (kind=RKIND), pointer :: particleSalinity

      real (kind=RKIND), dimension(:,:,:), pointer :: ecosysTracers
      integer, pointer :: index_DIC, &
                          index_ALK, &
                          index_PO4, &
                          index_NO3, &
                          index_SiO3, &
                          index_NH4, &
                          index_Fe, &
                          index_O2
      real (kind=RKIND), pointer :: particleDIC
      real (kind=RKIND), pointer :: particleALK
      real (kind=RKIND), pointer :: particlePO4
      real (kind=RKIND), pointer :: particleNO3
      real (kind=RKIND), pointer :: particleSiO3
      real (kind=RKIND), pointer :: particleNH4
      real (kind=RKIND), pointer :: particleFe
      real (kind=RKIND), pointer :: particleO2

      err = 0

      dminfo = domain % dminfo

      block => domain % blocklist
      do while (associated(block)) !{{{
        ! allocate scratch memory / setup pointers / get block
        call mpas_pool_get_subpool(block % structs, 'state', statePool)
        call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
        call mpas_pool_get_subpool(block % structs, 'scratch', scratchPo
        call mpas_pool_get_subpool(block % structs, 'lagrPartTrackFields
        call mpas_pool_get_subpool(block % structs, 'lagrPartTrackScratc
        call mpas_pool_get_subpool(block % structs, 'lagrPartTrackCells'
        call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

        ! particlelist should be stored in the structs pool probably (ne
        particlelist => block % particlelist

        call mpas_pool_get_array(meshPool, 'xCell', xCell)
        call mpas_pool_get_array(meshPool, 'yCell', yCell)
        call mpas_pool_get_array(meshPool, 'zCell', zCell)
        call mpas_pool_get_array(meshPool, 'xVertex', xVertex)
        call mpas_pool_get_array(meshPool, 'yVertex', yVertex)
        call mpas_pool_get_array(meshPool, 'zVertex', zVertex)
        call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellI
        call mpas_pool_get_array(lagrPartTrackCellsPool, 'wachspressArea
        buoyancyTimeInterp => potentialDensity

        call mpas_pool_get_field(statePool, 'normalVelocity', normalVelo
        call mpas_dmpar_exch_halo_field(normalVelocity)
        call mpas_pool_get_field(statePool, 'layerThickness', layerThick

        call mpas_pool_get_array(tracersPool, 'activeTracers', activeTra
        call mpas_pool_get_dimension(tracersPool, 'index_temperature', i
        call mpas_pool_get_dimension(tracersPool, 'index_salinity', inde
        if (config_use_ecosysTracers) then
          call mpas_pool_get_array(tracersPool, 'ecosysTracers', ecosysT
          call mpas_pool_get_dimension(tracersPool, 'index_DIC', index_D
          call mpas_pool_get_dimension(tracersPool, 'index_ALK', index_A
          call mpas_pool_get_dimension(tracersPool, 'index_PO4', index_P
          call mpas_pool_get_dimension(tracersPool, 'index_NO3', index_N
          call mpas_pool_get_dimension(tracersPool, 'index_SiO3', index_
          call mpas_pool_get_dimension(tracersPool, 'index_NH4', index_N
          call mpas_pool_get_dimension(tracersPool, 'index_Fe', index_Fe
          call mpas_pool_get_dimension(tracersPool, 'index_O2', index_O2
        end if

        call mpas_pool_get_array(meshPool, 'verticesOnCell', verticesOnC
        call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
        call mpas_pool_get_array(meshPool, 'cellsOnVertex', cellsOnVerte
        call mpas_pool_get_array(meshPool, 'bottomDepth', bottomDepth)
        call mpas_pool_get_array(meshPool, 'boundaryVertex', boundaryVer
        call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)

        call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
        call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevel
        call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nCellVertices

        call mpas_pool_get_config(meshPool, 'on_a_sphere', onSphere)
        call mpas_pool_get_config(meshPool, 'sphere_radius', sphereRadiu

        !!!!!!!!!! LOOP OVER PARTICLES !!!!!!!!!!
        ! update the particle position (just from initialized value for 
        ! this is a loop over particle list and its datastructures
        do while(associated(particlelist)) !{{{
          ! get pointers / option values
          particle => particlelist % particle

          ! get values {{{
          call mpas_pool_get_array(particle % haloDataPool, 'xParticle',
          call mpas_pool_get_array(particle % haloDataPool, 'yParticle',
          call mpas_pool_get_array(particle % haloDataPool, 'zParticle',
          call mpas_pool_get_array(particle % haloDataPool, 'lonParticle
          call mpas_pool_get_array(particle % haloDataPool, 'latParticle
          call mpas_pool_get_array(particle % haloDataPool, 'currentCell
          call mpas_pool_get_array(particle % haloDataPool, 'currentCell
          iCell = -1

          particlePosition(1) = xParticle
          particlePosition(2) = yParticle
          particlePosition(3) = zParticle

          ! compute particle lat/lon position
          call convert_latlon_from_xyz(latParticle, lonParticle, xPartic

          call mpas_pool_get_array(particle % haloDataPool, 'zLevelParti

          call mpas_pool_get_array(particle % haloDataPool, 'verticalTre
          call mpas_pool_get_array(particle % haloDataPool, 'indexLevel'
          call mpas_pool_get_array(particle % haloDataPool, 'dtParticle'
          call mpas_pool_get_array(particle % haloDataPool, 'buoyancyPar
          call mpas_pool_get_array(particle % haloDataPool, 'indexToPart

          call mpas_pool_get_array(particle % haloDataPool, 'particleTem
          call mpas_pool_get_array(particle % haloDataPool, 'particleSal
          if (config_use_ecosysTracers) then
            call mpas_pool_get_array(particle % haloDataPool, 'particleD
            call mpas_pool_get_array(particle % haloDataPool, 'particleA
            call mpas_pool_get_array(particle % haloDataPool, 'particleP
            call mpas_pool_get_array(particle % haloDataPool, 'particleN
            call mpas_pool_get_array(particle % haloDataPool, 'particleS
            call mpas_pool_get_array(particle % haloDataPool, 'particleN
            call mpas_pool_get_array(particle % haloDataPool, 'particleF
            call mpas_pool_get_array(particle % haloDataPool, 'particleO
          end if


!          call mpas_pool_get_array(particle % haloDataPool, 'lonVel', l
!          call mpas_pool_get_array(particle % haloDataPool, 'latVel', l
!          call mpas_pool_get_array(particle % haloDataPool, 'sumU', sum
!          call mpas_pool_get_array(particle % haloDataPool, 'sumV', sum
!          call mpas_pool_get_array(particle % haloDataPool, 'sumUU', su
!          call mpas_pool_get_array(particle % haloDataPool, 'sumUV', su
!          call mpas_pool_get_array(particle % haloDataPool, 'sumVV', su

          !}}}

          !!!!!!!!!! PERFORM SAMPLING (VELOCITY, TEMP, SALINITY, ETC) !!
          ! this could be done just before the output anyway

          ! need iCell computed for final position
          ! need scalar values interpolated in time to yield single valu
          ! probably need to store zMid too, including flipping it
          ! get updated cell location
#ifdef MPAS_DEBUG
          call mpas_timer_start("get_validated_cell_idLPT")
#endif
          LIGHT_DEBUG_WRITE('sampling initialization')
          call get_validated_cell_id(nCells, xCell,yCell,zCell , xVertex
            particlePosition(1),particlePosition(2),particlePosition(3),
            nCellVerticesArray, verticesOnCell, iCell, nCellVertices, ce
#ifdef MPAS_DEBUG
          call mpas_timer_stop("get_validated_cell_idLPT")
#endif

          call get_vertical_level_info(iLevel, zLevelParticle, &
            verticalTreatment, maxLevelCell, iCell, buoyancyParticle, bu
            zMid, indexLevel)

          ! store global cell ID
          currentCellGlobalID = indexToCellID(iCell)

          ! compute necessary information for autocorrelation !{{{
          ! get the updated velocity
          ! ensure that buoyancy is fixed for each run
          buoyancyInterp = buoyancyParticle
          ! we just need the last part of the velocity field interpolati
          timeInterpOrder = 1
          timeCoeff(1) = 1.0_RKIND
          timeCoeff(2) = 0.0_RKIND
          ! return interpolated horizontal velocity "particleVelocity" a
          ! noting we use the final positions
          call velocity_time_interpolation(particleVelocity, particleVel
            lagrPartTrackFieldsPool, &
            timeInterpOrder, timeCoeff, iCell, iLevel, buoyancyInterp, m
            verticalTreatment, indexLevel, nCellVertices, verticesOnCell
            particlePosition, zLevelParticle, zMid, zTop, vertVelocityTo
            meshPool, areaBArray)
          ! convert horizontal velocity to lat/lon velocity

          LIGHT_DEBUG_WRITE(iLevel COMMA particleVelocity)

!          ! store velocity for use in computing normalized autocorrelat
!          call mpas_convert_xyz_velocity_to_latlon(lonVel, latVel, part
          !}}}
          if ( associated(activeTracers) ) then
            if (config_AM_lagrPartTrack_sample_temperature) then
             !call mpas_log_write(' testing output for temperature')
             if (config_AM_lagrPartTrack_sample_horizontal_interp) then
               call interp_scalars(particleTemperature, activeTracers(in
                   verticesOnCell(:,iCell), nCellVerticesArray(iCell), &
                   particlePosition(1),particlePosition(2),particlePosit
                   xVertex(verticesOnCell(1:nCellVerticesArray(iCell),iC
                   yVertex(verticesOnCell(1:nCellVerticesArray(iCell),iC
                   zVertex(verticesOnCell(1:nCellVerticesArray(iCell),iC
                   xCell, yCell, zCell, &
                   meshPool, &
                   cellsOnVertex, &
                   verticalTreatment, maxLevelCell, iCell, buoyancyParti
                   zLevelParticle, zMid, indexLevel)
             else
               call interp_cell_scalars(iLevel, maxLevelCell(iCell), -zL
                 activeTracers(index_temperature,:,iCell), particleTempe
             end if
             !call mpas_log_write('done testing output for temperature')
            end if

            if (config_AM_lagrPartTrack_sample_salinity) then
             !call mpas_log_write(' testing output for salinity')
             if (config_AM_lagrPartTrack_sample_horizontal_interp) then
               call interp_scalars(particleSalinity, activeTracers(index
                   verticesOnCell(:,iCell), nCellVerticesArray(iCell), &
                   particlePosition(1),particlePosition(2),particlePosit
                   xVertex(verticesOnCell(1:nCellVerticesArray(iCell),iC
                   yVertex(verticesOnCell(1:nCellVerticesArray(iCell),iC
                   zVertex(verticesOnCell(1:nCellVerticesArray(iCell),iC
                   xCell, yCell, zCell, &
                   meshPool, &
                   cellsOnVertex, &
                   verticalTreatment, maxLevelCell, iCell, buoyancyParti
                   zLevelParticle, zMid, indexLevel)
             else
               call interp_cell_scalars(iLevel, maxLevelCell(iCell), -zL
                 activeTracers(index_salinity,:,iCell), particleSalinity
             end if
             !call mpas_log_write('done testing output for salinity')
            end if
          end if

          if (config_use_ecosysTracers) then
            call mpas_pool_get_array(tracersPool, 'ecosysTracers', ecosy
            if ( associated(ecosysTracers) ) then
              if (config_AM_lagrPartTrack_sample_DIC) then
                !call mpas_log_write('testing output for DIC')
                if (config_AM_lagrPartTrack_sample_horizontal_interp) th
                  call interp_scalars(particleDIC, ecosysTracers(index_D
                    verticesOnCell(:,iCell), nCellVerticesArray(iCell), 
                    particlePosition(1),particlePosition(2),particlePosi
                    xVertex(verticesOnCell(1:nCellVerticesArray(iCell),i
                    yVertex(verticesOnCell(1:nCellVerticesArray(iCell),i
                    zVertex(verticesOnCell(1:nCellVerticesArray(iCell),i
                    xCell, yCell, zCell, &
                    meshPool, &
                    cellsOnVertex, &
                    verticalTreatment, maxLevelCell, iCell, buoyancyPart
                    zLevelParticle, zMid, indexLevel)
                else
                  call interp_cell_scalars(iLevel, maxLevelCell(iCell), 
                    ecosysTracers(index_DIC,:,iCell), particleDIC)
                end if
                !call mpas_log_write('done testing output for DIC')
              end if

              if (config_AM_lagrPartTrack_sample_ALK) then
                !call mpas_log_write('testing output for ALK')
                if (config_AM_lagrPartTrack_sample_horizontal_interp) th
                  call interp_scalars(particleALK, ecosysTracers(index_A
                    verticesOnCell(:,iCell), nCellVerticesArray(iCell), 
                    particlePosition(1),particlePosition(2),particlePosi
                    xVertex(verticesOnCell(1:nCellVerticesArray(iCell),i
                    yVertex(verticesOnCell(1:nCellVerticesArray(iCell),i
                    zVertex(verticesOnCell(1:nCellVerticesArray(iCell),i
                    xCell, yCell, zCell, &
                    meshPool, &
                    cellsOnVertex, &
                    verticalTreatment, maxLevelCell, iCell, buoyancyPart
                    zLevelParticle, zMid, indexLevel)
                else
                  call interp_cell_scalars(iLevel, maxLevelCell(iCell), 
                    ecosysTracers(index_ALK,:,iCell), particleALK)
                end if
                !call mpas_log_write('done testing output for ALK')
              end if

               if (config_AM_lagrPartTrack_sample_PO4) then
                 !call mpas_log_write('testing output for PO4')
                 if (config_AM_lagrPartTrack_sample_horizontal_interp) t
                   call interp_scalars(particlePO4, ecosysTracers(index_
                     verticesOnCell(:,iCell), nCellVerticesArray(iCell),
                     particlePosition(1),particlePosition(2),particlePos
                     xVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     yVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     zVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     xCell, yCell, zCell, &
                     meshPool, &
                     cellsOnVertex, &
                     verticalTreatment, maxLevelCell, iCell, buoyancyPar
                     zLevelParticle, zMid, indexLevel)
                 else
                   call interp_cell_scalars(iLevel, maxLevelCell(iCell),
                     ecosysTracers(index_PO4,:,iCell), particlePO4)
                 end if
                 !call mpas_log_write('done testing output for PO4')
               end if

               if (config_AM_lagrPartTrack_sample_NO3) then
                 !call mpas_log_write('testing output for NO3')
                 if (config_AM_lagrPartTrack_sample_horizontal_interp) t
                   call interp_scalars(particleNO3, ecosysTracers(index_
                     verticesOnCell(:,iCell), nCellVerticesArray(iCell),
                     particlePosition(1),particlePosition(2),particlePos
                     xVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     yVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     zVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     xCell, yCell, zCell, &
                     meshPool, &
                     cellsOnVertex, &
                     verticalTreatment, maxLevelCell, iCell, buoyancyPar
                     zLevelParticle, zMid, indexLevel)
                 else
                   call interp_cell_scalars(iLevel, maxLevelCell(iCell),
                     ecosysTracers(index_NO3,:,iCell), particleNO3)
                 end if
                 !call mpas_log_write('done testing output for NO3')
               end if

               if (config_AM_lagrPartTrack_sample_SiO3) then
                 !call mpas_log_write('testing output for SiO3')
                 if (config_AM_lagrPartTrack_sample_horizontal_interp) t
                   call interp_scalars(particleSiO3, ecosysTracers(index
                     verticesOnCell(:,iCell), nCellVerticesArray(iCell),
                     particlePosition(1),particlePosition(2),particlePos
                     xVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     yVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     zVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     xCell, yCell, zCell, &
                     meshPool, &
                     cellsOnVertex, &
                     verticalTreatment, maxLevelCell, iCell, buoyancyPar
                     zLevelParticle, zMid, indexLevel)
                 else
                   call interp_cell_scalars(iLevel, maxLevelCell(iCell),
                     ecosysTracers(index_SiO3,:,iCell), particleSiO3)
                 end if
                 !call mpas_log_write('done testing output for SiO3')
               end if

               if (config_AM_lagrPartTrack_sample_NH4) then
                 !call mpas_log_write('testing output for NH4')
                 if (config_AM_lagrPartTrack_sample_horizontal_interp) t
                   call interp_scalars(particleNH4, ecosysTracers(index_
                     verticesOnCell(:,iCell), nCellVerticesArray(iCell),
                     particlePosition(1),particlePosition(2),particlePos
                     xVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     yVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     zVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     xCell, yCell, zCell, &
                     meshPool, &
                     cellsOnVertex, &
                     verticalTreatment, maxLevelCell, iCell, buoyancyPar
                     zLevelParticle, zMid, indexLevel)
                 else
                   call interp_cell_scalars(iLevel, maxLevelCell(iCell),
                     ecosysTracers(index_NH4,:,iCell), particleNH4)
                 end if
                 !call mpas_log_write('done testing output for NH4')
               end if

               if (config_AM_lagrPartTrack_sample_Fe) then
                 !call mpas_log_write('testing output for Fe')
                 if (config_AM_lagrPartTrack_sample_horizontal_interp) t
                   call interp_scalars(particleFe, ecosysTracers(index_F
                     verticesOnCell(:,iCell), nCellVerticesArray(iCell),
                     particlePosition(1),particlePosition(2),particlePos
                     xVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     yVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     zVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     xCell, yCell, zCell, &
                     meshPool, &
                     cellsOnVertex, &
                     verticalTreatment, maxLevelCell, iCell, buoyancyPar
                     zLevelParticle, zMid, indexLevel)
                 else
                   call interp_cell_scalars(iLevel, maxLevelCell(iCell),
                     ecosysTracers(index_Fe,:,iCell), particleFe)
                 end if
                 !call mpas_log_write('done testing output for Fe')
               end if

               if (config_AM_lagrPartTrack_sample_O2) then
                 !call mpas_log_write('testing output for O2')
                 if (config_AM_lagrPartTrack_sample_horizontal_interp) t
                   call interp_scalars(particleO2, ecosysTracers(index_O
                     verticesOnCell(:,iCell), nCellVerticesArray(iCell),
                     particlePosition(1),particlePosition(2),particlePos
                     xVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     yVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     zVertex(verticesOnCell(1:nCellVerticesArray(iCell),
                     xCell, yCell, zCell, &
                     meshPool, &
                     cellsOnVertex, &
                     verticalTreatment, maxLevelCell, iCell, buoyancyPar
                     zLevelParticle, zMid, indexLevel)
                 else
                   call interp_cell_scalars(iLevel, maxLevelCell(iCell),
                     ecosysTracers(index_O2,:,iCell), particleO2)
                 end if
                 !call mpas_log_write('done testing output for O2')
               end if
            end if
          end if

          ! get next particle to process on the list
          particlelist => particlelist % next
        end do !}}}

        ! get next block
        block => block % next !}}}
      end do !}}}

   end subroutine initialize_particle_properties !}}}

!***********************************************************************
!
!  routine particle_vertical_treatment
!
!> \brief   Vertical treatment to obtain correct horizontal velocity fie
!> \author  Phillip Wolfram
!> \date    03/31/2014
!> \details
!>  This routine returns the vertex values which will be used in the
!>  Wachspress interoplant (uvCell) based on
!>  vertex velocities uVertexVelocity, vVertexVelocity, wVertexVelocity
!>  for a given cell which has nCellVertices which are determined from
!>  the list verticesOnCell.
!>  The routine collapses the vertical to a scalar.
!
!-----------------------------------------------------------------------
   subroutine particle_vertical_treatment(verticalTreatment, indexLevel,
       uVertexVelocity, vVertexVelocity, wVertexVelocity, &
       uvCell, boundaryVertex, iLevel, nVertLevels, &
       zLoc, zMid, zTop, phiInterp, phiMid, vertVelocityTop, vertVelocit

      implicit none

     !-----------------------------------------------------------------
     ! input variables
     !-----------------------------------------------------------------
     real (kind=RKIND), dimension(:,:), intent(in) :: &
       uVertexVelocity, vVertexVelocity, wVertexVelocity              !<
     integer, dimension(:), intent(in) :: verticesOnCell              !<
     integer, intent(in) :: nCellVertices                             !<
     integer, intent(in) :: iLevel                                    !<
     integer, intent(in) :: nVertLevels                               !<
     integer, intent(in) :: verticalTreatment                         !<
     integer, intent(in) :: indexLevel                                !<
     integer, dimension(:), intent(in) :: boundaryVertex              !<
     real (kind=RKIND), intent(in) :: zLoc                            !<
     real (kind=RKIND), dimension(:), intent(in) :: zTop              !<
     real (kind=RKIND), dimension(:), intent(in) :: zMid              !<
     real (kind=RKIND), intent(in) :: phiInterp                       !<
     real (kind=RKIND), dimension(:), intent(in) :: phiMid            !<
     real (kind=RKIND), dimension(:), intent(in) :: vertVelocityTop   !<

     !-----------------------------------------------------------------
     ! output variables
     !-----------------------------------------------------------------
     real (kind=RKIND), dimension(:,:), intent(out) :: uvCell  !< compon
     real (kind=RKIND), intent(out) :: vertVelocityInterp               

     !-----------------------------------------------------------------
     ! local variables
     !-----------------------------------------------------------------
     integer :: aVertex, theVertex, iLevelTmp

     vertVelocityInterp = 0.0_RKIND

     verticalTreatmentCase: select case (verticalTreatment)

       case (1) verticalTreatmentCase !('indexLevel') !{{{
         ! get vertically interpolanted values for vertexes in cell
         ! and form polygon vertex values
         do aVertex = 1, nCellVertices
           theVertex = verticesOnCell(aVertex)
           ! assume that we only care about the top level for a surface 
           ! assumes that velocity is constant in top half of the cell
           uvCell(1,aVertex) = uVertexVelocity(indexLevel,theVertex)
           uvCell(2,aVertex) = vVertexVelocity(indexLevel,theVertex)
           uvCell(3,aVertex) = wVertexVelocity(indexLevel,theVertex)
         end do

         !! ensure that the boundary condition is enforced
         !call zero_boundary_nodal_values(nCellVertices, verticesOnCell,
         !  boundaryVertex, uvCell)

         ! no vertical motion, just horizontal motion
         return
         !}}}

       case (2) verticalTreatmentCase !('fixedZLevel') !{{{

         ! interpolate the horizontal velocity based on z-levels
         call interp_nodal_vectors(ncellvertices, verticesoncell, &
           ilevel, nVertLevels, zLoc, zmid,  &
           uvertexvelocity, vvertexvelocity, wvertexvelocity, uvCell)

         !! ensure that there is zero nodal velocity on the boundary
         !call zero_boundary_nodal_values(nCellVertices, verticesOnCell,
         !  boundaryVertex, uvCell)

         ! no vertical motion, just horizontal motion
         return
         !}}}

       case (3) verticalTreatmentCase !('passiveFloat') !{{{

         ! interpolate the vertical velocity (can be different than zMid
         ! which is assumed input)
         iLevelTmp = mpas_get_vertical_id(nVertLevels, -zLoc, -zTop)
         vertVelocityInterp = interp_vert_velocity_to_zlevel( &
           iLevelTmp, -zLoc, -zTop, vertVelocityTop)

         ! interpolate the horizontal velocity based on z-levels
         call interp_nodal_vectors(ncellvertices, verticesoncell, &
           ilevel, nVertLevels, zLoc, zmid, &
           uVertexVelocity, vVertexVelocity, wVertexVelocity, uvCell)

         ! ensure that there is zero nodal velocity on the boundary
         !call zero_boundary_nodal_values(nCellVertices, verticesOnCell,
         !  boundaryVertex, uvCell)

         return
         !}}}

       case (4) verticalTreatmentCase !('buoyancySurface') !{{{
         ! no vertical velocity required because there is not vertical i

         ! interpolate the horizontal velocity
         call interp_nodal_vectors(ncellvertices, verticesoncell, &
           ilevel, nVertLevels, phiInterp, phiMid, &
           uVertexVelocity, vVertexVelocity, wVertexVelocity, uvCell)

         ! ensure that there is zero nodal velocity on the boundary
         !call zero_boundary_nodal_values(nCellVertices, verticesOnCell,
         !  boundaryVertex, uvCell)

         ! no vertical motion, just horizontal motion
         return
         !}}}

       case (5) verticalTreatmentCase !('argoFloat')  !{{{


         !}}}

       case default verticalTreatmentCase !{{{
         LIGHT_ERROR_WRITE('Vertical treatment for particle integration 
         return
         !}}}

     end select verticalTreatmentCase

   end subroutine particle_vertical_treatment!}}}

!***********************************************************************
!
!  routine velocity_time_interpolation
!
!> \brief   Compute velocity interpolations, including in time
!> \author  Phillip Wolfram
!> \date    09/12/2014
!> \details
!>  This routine interpolates velocity in time and space to a particular
!>  location xSubStep
!
!-----------------------------------------------------------------------
  subroutine velocity_time_interpolation(particleVelocity, particleVeloc
      lagrPartTrackFieldsPool, &
      timeInterpOrder, timeCoeff, iCell, iLevel, buoyancyInterp, maxLeve
      verticalTreatment, indexLevel, nCellVertices, verticesOnCell, boun
      xSubStep, zSubStep, zMid, zTop, vertVelocityTop, xVertex, yVertex,
    implicit none

    !-----------------------------------------------------------------
    ! input variables
    !-----------------------------------------------------------------
    type (mpas_pool_type), pointer, intent(in) :: lagrPartTrackFieldsPoo
    integer, intent(in) :: timeInterpOrder
    real (kind=RKIND), dimension(2), intent(in) :: timeCoeff
    integer, intent(in) :: iCell
    integer, dimension(:), intent(in) :: maxLevelCell
    integer, intent(in) :: verticalTreatment
    integer, pointer, intent(in) :: indexLevel
    integer, intent(in) :: nCellVertices
    integer, dimension(:,:), intent(in) :: verticesOnCell
    integer, dimension(:,:), intent(in) :: boundaryVertex
    real (kind=RKIND), intent(in) :: zSubStep
    real (kind=RKIND), dimension(:,:), intent(in) :: zMid
    real (kind=RKIND), dimension(:,:), intent(in) :: zTop
    real (kind=RKIND), dimension(:,:), intent(in) :: vertVelocityTop
    real (kind=RKIND), dimension(:,:), intent(in) :: areaBArray
    real (kind=RKIND), dimension(:), intent(in) :: xVertex, yVertex, zVe
    real (kind=RKIND), dimension(3), intent(in) :: xSubStep
    type (mpas_pool_type), pointer, intent(in) :: meshPool

    !-----------------------------------------------------------------
    ! input/output variables
    !-----------------------------------------------------------------
    real (kind=RKIND), intent(in) :: buoyancyInterp
    integer, intent(inout) :: iLevel

    !-----------------------------------------------------------------
    ! output variables
    !-----------------------------------------------------------------
    real (kind=RKIND), dimension(3), intent(out) :: particleVelocity
    real (kind=RKIND), intent(out) :: particleVelocityVert

    !-----------------------------------------------------------------
    ! local variables
    !-----------------------------------------------------------------
    integer :: aVertex, aTimeLevel
    real (kind=RKIND), dimension(:,:), pointer :: uVertexVelocityArray, 
    real (kind=RKIND) :: verticalVelocityInterp
    real(kind=RKIND), dimension(:), allocatable :: areaB
    real(kind=RKIND), dimension(:,:), allocatable :: vertCoords
    real(kind=RKIND), dimension(:,:), allocatable :: uvCell
    logical, pointer :: on_a_sphere, is_periodic
    real(kind=RKIND), pointer :: x_period, y_period
#ifdef MPAS_DEBUG
    call mpas_timer_start("velocity_time_interpolationLPT")
#endif

    call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)
    call mpas_pool_get_config(meshPool, 'is_periodic', is_periodic)
    call mpas_pool_get_config(meshPool, 'x_period', x_period)
    call mpas_pool_get_config(meshPool, 'y_period', y_period)

    ! allocations for particular cell
    allocate(vertCoords(3,nCellVertices), uvCell(3,nCellVertices), areaB

    ! get horizontal vertex locations (noting that there may be a
    ! bit of error because the particle could be at the top
    ! of the cell or at the bottom of the cell)
    do aVertex = 1, nCellVertices
      if (on_a_sphere .or. .not. is_periodic) then
        vertCoords(1,aVertex) = xVertex(verticesOnCell(aVertex,iCell))
        vertCoords(2,aVertex) = yVertex(verticesOnCell(aVertex,iCell))
        vertCoords(3,aVertex) = zVertex(verticesOnCell(aVertex,iCell))
      else
        vertCoords(1,aVertex) = mpas_fix_periodicity(xVertex(verticesOnC
        vertCoords(2,aVertex) = mpas_fix_periodicity(yVertex(verticesOnC
        vertCoords(3,aVertex) = zVertex(verticesOnCell(aVertex,iCell))
      end if
      areaB(aVertex) = areaBArray(iCell, aVertex)
    end do

    ! initialize velocities to 0
    particleVelocity = 0.0_RKIND
    particleVelocityVert = 0.0_RKIND

    ! general interpolation for the velocity field
    do aTimeLevel = 1, timeInterpOrder

      ! define arrays!{{{
      call mpas_pool_get_array(lagrPartTrackFieldsPool, 'uVertexVelocity
      call mpas_pool_get_array(lagrPartTrackFieldsPool, 'vVertexVelocity
      call mpas_pool_get_array(lagrPartTrackFieldsPool, 'wVertexVelocity
      buoyancy => potentialDensity
      !}}}

      ! get final, interpolated particle velocity at this point (collaps
      if (verticalTreatment == 4) then
        ! buoyancy case (not using zSubStep for interpolation / iLevel)
        ! use existing code noting we need to flip the order to get the 

        iLevel = mpas_get_vertical_id(maxLevelCell(iCell), buoyancyInter
        LIGHT_DEBUG_WRITE('iLevel=' COMMA iLevel)
        ! note, if buoyancyInterp out of range this will try to reorient
        ! will definitely be some error with this type of computation be
        ! the time interpolation, as a consequency, can mix velocities f
        ! the particle
        !call mpas_log_write( 'iLevel = $i',MPAS_LOG_OUT, intArgs=(/ iLe
      end if

      call particle_vertical_treatment(verticalTreatment, indexLevel, nC
        uVertexVelocityArray, vVertexVelocityArray, wVertexVelocityArray
        iLevel, maxLevelCell(iCell), zSubStep, zMid(:,iCell), zTop(:,iCe
        vertVelocityTop(:,iCell), verticalVelocityInterp)

      ! vertical
      particleVelocityVert = particleVelocityVert + &
        timeCoeff(aTimeLevel) * verticalVelocityInterp

      ! horizontal
      ! timer commented out because it is used in more than just compute
#ifdef MPAS_DEBUG
      call mpas_timer_start("part_horiz_interpLPT")
#endif
      LIGHT_DEBUG_WRITE('particleVelocityVert=' COMMA particleVelocityVe
      particleVelocity = particleVelocity + &
        timeCoeff(aTimeLevel) * particle_horizontal_interpolation(nCellV
        xSubStep, uvCell, meshPool, areaB)
#ifdef MPAS_DEBUG
      call mpas_timer_stop("part_horiz_interpLPT")
#endif
      LIGHT_DEBUG_WRITE('particleVelocity=' COMMA particleVelocity)


    end do

    ! deallocations of temp memory
    deallocate(vertCoords, uvCell, areaB)

#ifdef MPAS_DEBUG
    call mpas_timer_stop("velocity_time_interpolationLPT")
#endif

  end subroutine velocity_time_interpolation !}}}

!  subroutine zero_autocorrelation_sums(domain) !{{{
!    implicit none
!
!    ! input/output variables
!    type (domain_type), intent(inout) :: domain
!    ! local
!    type (block_type), pointer :: block
!    type (mpas_particle_list_type), pointer :: particlelist
!    type (mpas_particle_type), pointer :: particle
!    ! output variables (per particle)
!    real (kind=RKIND), pointer :: sumU, sumV, sumUU, sumUV, sumVV
!    integer, pointer :: currentCell
!
!    ! get the appropriate pools
!      block => domain % blocklist
!      do while (associated(block)) !{{{
!        particlelist => block % particlelist
!        do while(associated(particlelist)) !{{{
!          ! get pointers / option values
!          particle => particlelist % particle
!
!          ! get values (may want a flag for reinitialization in the fut
!          !call mpas_pool_get_array(particle % haloDataPool, 'sumU', su
!          !call mpas_pool_get_array(particle % haloDataPool, 'sumV', su
!          !call mpas_pool_get_array(particle % haloDataPool, 'sumUU', s
!          !call mpas_pool_get_array(particle % haloDataPool, 'sumUV', s
!          !call mpas_pool_get_array(particle % haloDataPool, 'sumVV', s
!          call mpas_pool_get_array(particle % haloDataPool, 'currentCel
!
!          ! initialize the values
!          !sumU = 0.0_RKIND
!          !sumV = 0.0_RKIND
!          !sumUU = 0.0_RKIND
!          !sumUV = 0.0_RKIND
!          !sumVV = 0.0_RKIND
!          currentCell = -1
!
!          ! get next particle to process on the list
!          particlelist => particlelist % next
!        end do !}}}
!
!        ! get next block
!        block => block % next
!      end do !}}}
!
!  end subroutine zero_autocorrelation_sums !}}}

!***********************************************************************
!
!  routine particle_horizontal_interpolation
!
!> \brief   Horizontal treatment to obtain correct velocity field at poi
!> \author  Phillip Wolfram
!> \date    03/31/2014
!> \details
!>  This routine returns the point values which will be used in the
!>  particle interpolation time integration based on
!>  vertex velocities uVertexVelocity, vVertexVelocity, wVertexVelocity
!
!-----------------------------------------------------------------------
  function particle_horizontal_interpolation(nCellVertices, vertCoords, 
       pointInterp, uVertex, meshPool, areaB)

     implicit none

     !-----------------------------------------------------------------
     ! input variables
     !-----------------------------------------------------------------
     integer, intent(in) :: nCellVertices
     real (kind=RKIND), dimension(3, nCellVertices), intent(in) :: vertC
     real (kind=RKIND), dimension(3), intent(in) :: pointInterp
     real (kind=RKIND), dimension(3, nCellVertices), intent(in) :: uVert
     real (kind=RKIND), dimension(nCellVertices), intent(in) :: areaB
     type (mpas_pool_type), pointer :: meshPool

     !-----------------------------------------------------------------
     ! local variables
     !-----------------------------------------------------------------
     real (kind=RKIND), dimension(nCellVertices) :: lambda

     !-----------------------------------------------------------------
     ! output variables
     !-----------------------------------------------------------------
     real (kind=RKIND), dimension(3) :: particle_horizontal_interpolatio


     ! get lambda coordinate for particle
     lambda = mpas_wachspress_coordinates(nCellVertices, vertCoords , &
       pointInterp, meshPool, areaB)
     LIGHT_DEBUG_ALL_WRITE('lambda=' COMMA lambda)
     LIGHT_DEBUG_ALL_WRITE('uVertex=' COMMA uVertex(1,:))
     LIGHT_DEBUG_ALL_WRITE('vVertex=' COMMA uVertex(2,:))
     LIGHT_DEBUG_ALL_WRITE('wVertex=' COMMA uVertex(3,:))

     ! update particle velocities via horizontal interpolation
     particle_horizontal_interpolation(1) = mpas_wachspress_interpolate(
     particle_horizontal_interpolation(2) = mpas_wachspress_interpolate(
     particle_horizontal_interpolation(3) = mpas_wachspress_interpolate(

   end function particle_horizontal_interpolation !}}}

!***********************************************************************
!
!  routine particle_horizontal_movement
!
!> \brief   Compute horizontal movement for particle so particle stays
!>          in spherical shell
!> \author  Phillip Wolfram
!> \date    05/20/2014
!> \details
!>  This routine returns the particle position pParticle corresponding
!>  to an initial particle position pParticle for a Cartesian movemnt
!>  dpParticle.  If the calculation is onSphere, then the distance
!>  |dpParticle| must be along the great circle route of pParticle
!>  and the projection of pParticle + dpParticle on the spherical
!>  shell corresponding to pParticle.
!
!-----------------------------------------------------------------------
  subroutine particle_horizontal_movement(meshPool, pParticle, dpParticl

     implicit none

     !-----------------------------------------------------------------
     ! input variables
     !-----------------------------------------------------------------
     real (kind=RKIND), dimension(:), intent(in) :: dpParticle
     type (mpas_pool_type), intent(in), pointer :: meshPool

     !-----------------------------------------------------------------
     ! input / output variables
     !-----------------------------------------------------------------
     real (kind=RKIND), dimension(:), intent(inout) :: pParticle

     !-----------------------------------------------------------------
     ! local variables
     !-----------------------------------------------------------------
     real (kind=RKIND) :: lenPath, arcLen
     real (kind=RKIND) :: radiusShell
     real (kind=RKIND), dimension(size(pParticle)) :: pParticleTemp
     real (kind=RKIND), dimension(size(pParticle)) :: pParticleInterp
     real (kind=RKIND) :: alpha
     real (kind=RKIND), parameter :: eps=1e-10_RKIND
     logical, pointer :: onSphere, is_periodic
     real(kind=RKIND), pointer :: x_period, y_period
     character (len=StrKIND) :: message
     ! choosen based on the parameters, note that we loose about 6 - 7 u
     ! therefore, eps = 1e-10 is conservative, if not too high!  this ju
     !dpParticle    =   -4.2428037617887103E-011   4.3076544298828060E-0
     !pParticle     =    4444887.2990309987       -891565.00525021972   
     !pParticleTemp =    4444887.2990309987       -891565.00525021972   
     !mpas_arc_length =    0.0000000000000000      lenPath =    7.894539

     call mpas_pool_get_config(meshPool, 'on_a_sphere', onSphere)
     call mpas_pool_get_config(meshPool, 'is_periodic', is_periodic)
     call mpas_pool_get_config(meshPool, 'x_period', x_period)
     call mpas_pool_get_config(meshPool, 'y_period', y_period)

     ! may need a condition to determine if we need to project back to t
     if(onSphere) then
       ! need to make sure new point is on the spherical shell

       ! get path length
       LIGHT_DEBUG_ALL_WRITE('dpParticle = ' COMMA dpParticle)
       lenPath = sqrt(sum(dpParticle*dpParticle))

       ! consider case of particle not moving (need to have this code he
       !if (lenPath < eps) then
       ! this is ok because this is only the case if the points are the 
       ! numerical instability it probably should be handled differently
       if (lenPath < eps) then
         return
       end if

       ! get radius of particle's horizontal shell
       radiusShell = sqrt(sum(pParticle*pParticle))

       ! project endpoint to spherical shell containing pParticle
       pParticleTemp = pParticle + dpParticle
       pParticleTemp = ( radiusShell / sqrt(sum(pParticleTemp*pParticleT

       ! compute alpha parameter for spherical interpolant / extrapolant
       LIGHT_DEBUG_ALL_WRITE('dpParticle    = ' COMMA dpParticle)
       LIGHT_DEBUG_ALL_WRITE('pParticle     = ' COMMA pParticle)
       LIGHT_DEBUG_ALL_WRITE('pParticleTemp = ' COMMA pParticleTemp)
       write(message, *) 'mpas_arc_length = ',  mpas_arc_length( pPartic
                         pParticleTemp(1), pParticleTemp(2), pParticleTe
       LIGHT_DEBUG_ALL_WRITE(message)
       arcLen = mpas_arc_length(pParticle(1),pParticle(2),pParticle(3) ,
       if (arcLen > eps) then
         alpha = lenPath / arcLen
       else
         return
       endif

       ! compute final position based on spherical interpolant
       call mpas_spherical_linear_interp(pParticleInterp, pParticle, pPa
       pParticle = pParticleInterp
     else
       ! we are just on a plane so there is no need for spherical interp
       ! the new particle location on a spherical shell
       pParticle = pParticle + dpParticle

       ! periodic fix to make sure particle advection stays in domain
       if (is_periodic) then
         pParticle(1) = mpas_fix_periodicity(pParticle(1), x_period/2.0_
         pParticle(2) = mpas_fix_periodicity(pParticle(2), y_period/2.0_
         !pParticle(3) = pParticle(3)
       end if
     endif

   end subroutine particle_horizontal_movement!}}}

!***********************************************************************
!
!  routine get_vertical_level_info
!
!> \brief   Returns iLevel and zLevelParticle information for vertical l
!> \author  Phillip Wolfram
!> \date    11/13/2018
!> \details
!>  This routine computes the iLevel and zLevelParticle associated with 
!>  verticalTreatment.
!
!-----------------------------------------------------------------------
   subroutine get_vertical_level_info(iLevel, zLevelParticle, &
       verticalTreatment, maxLevelCell, iCell, buoyancyParticle, buoyanc
       zMid, indexLevel, ssh, bottomDepth, indexToParticleID)  !{{{

     implicit none

     !-----------------------------------------------------------------
     ! input variables
     !-----------------------------------------------------------------
     integer, intent (in) :: verticalTreatment                        !<
     integer, dimension(:), pointer :: maxLevelCell                   !<
     integer, intent(in) :: iCell                                     !<
     real (kind=RKIND), intent(in) :: buoyancyParticle                !<
     real (kind=RKIND), dimension(:,:), pointer :: buoyancyTimeInterp !<
     real (kind=RKIND), dimension(:,:), pointer :: zMid               !<
     integer, intent(in) :: indexLevel                                !<
     real (kind=RKIND), dimension(:), pointer, optional :: bottomDepth, 
     integer, intent(in), pointer, optional :: indexToParticleID      !<


     !-----------------------------------------------------------------
     ! input/output variables
     !-----------------------------------------------------------------

     integer, intent(inout) :: iLevel                                 !<
     real (kind=RKIND), intent(inout) :: zLevelParticle                 

     !-----------------------------------------------------------------
     ! local variables
     !-----------------------------------------------------------------
     REAL (kind=RKIND), parameter :: eps=1e-12


     ! compute zLevelParticle and iLevel ! {{{
     if(verticalTreatment == 4) then  !('buoyancySurface')
       iLevel = mpas_get_vertical_id(maxLevelCell(iCell), buoyancyPartic

       ! get zLevelParticle by interpolating the scalars now (assumes th
       ! scalar value is constant within a particular cell)
       call interp_cell_scalars(iLevel, maxLevelCell(iCell), buoyancyPar
         zMid(:,iCell), zLevelParticle)
     else if (verticalTreatment == 1) then !('indexLevel')
       zLevelParticle = zMid(indexLevel, iCell)
       iLevel = indexLevel
     else if (verticalTreatment == 3 .or. verticalTreatment == 2) then !
       ! make sure final zLevelParticle is ok so that it can't extent pa
       ! note, zlevel can be modified near top / bottom of ocean to keep
       zLevelParticle = min(max(zMid(maxLevelCell(iCell),iCell), zLevelP
       iLevel = mpas_get_vertical_id(maxLevelCell(iCell), -zLevelParticl
       !call mpas_log_write('iLevel = $i', intArgs=(/iLevel/))
     else
       call mpas_log_write('Vertical treatment is not defined!', MPAS_LO
     end if
     ! }}}

     !verify particles are still in domain !{{{
     if ( present(ssh) .and. present(bottomDepth) .and. present(indexToP
#ifdef MPAS_DEBUG
       call mpas_timer_start("verifyParticleDepthInDomainLPT")
#endif

      ! debug !{{{
!#ifdef MPAS_DEBUG
!       ! check and verify that free floating particle hasn't gone out o
!       if (iLevel == -1) then
!         call mpas_log_write(' Warning: Particle $i location of $r is h
!           realArgs=(/ zLevelParticle, zMid(1, iCell) /), intArgs=(/iCe
!       end if
!       if (iLevel == 0) then
!         call mpas_log_write(' Warning: Particle $i location of $r is d
!           realArgs=(/ zLevelParticle, zMid(maxLevelCell(iCell),iCell) 
!       end if
!#endif
      !}}}

       ! verify that it is less than SSH and greater than bottomDepth
       if (zLevelParticle + bottomDepth(iCell) < eps) then
         call mpas_log_write(' Error: $i ($i) Particle of type $i height
           realArgs=(/ zLevelParticle, -bottomDepth(iCell) /), intArgs=(
           messageType=MPAS_LOG_ERR)
       end if
       if (zLevelParticle - ssh(iCell) > eps) then
         call mpas_log_write(' Error: Particle $i height $r is higher th
           realArgs=(/ zLevelParticle, ssh(iCell) /), intArgs=(/iCell/),
           messageType=MPAS_LOG_ERR)
       end if
#ifdef MPAS_DEBUG
       call mpas_timer_stop("verifyParticleDepthInDomainLPT")
#endif
     end if
     !}}}

   end subroutine get_vertical_level_info !}}}


!***********************************************************************
!
!  routine interp_scalars
!
!> \brief   Interpolate scalars horizontal with linear interpolation and
!>          based on a z level criteria (z-level, buoyancy, etc)
!> \author  Phillip Wolfram
!> \date    11/13/2018
!> \details
!>  This routine interpolates cell scalars linearly horizontally and ver
!>  depending upon a criteria such as z-level, buoyancy, etc.
!
!-----------------------------------------------------------------------
   subroutine interp_scalars(particleScalar, tracerarray, & !{{{
       verticesOnTheCell, nVertices, &
       xp,yp,zp, &
       xv,yv,zv, &
       xc,yc,zc, &
       meshPool, &
       cellsOnVertex, &
       verticalTreatment, maxLevelCell, iCell, buoyancyParticle, buoyanc
       zLevelParticleIn, zMid, indexLevel)

     implicit none

     !-----------------------------------------------------------------
     ! input variables
     !-----------------------------------------------------------------
     integer, intent (in) :: verticalTreatment                        !<
     integer, dimension(:), pointer :: maxLevelCell                   !<
     real (kind=RKIND), intent(in) :: buoyancyParticle                !<
     real (kind=RKIND), dimension(:,:), pointer :: buoyancyTimeInterp !<
     real (kind=RKIND), dimension(:,:), pointer :: zMid               !<
     integer, intent(in) :: indexLevel                                !<
     integer, dimension(:), intent(in) :: verticesOnTheCell           !<
     integer, dimension(:,:), pointer, intent(in) :: cellsOnVertex    !<
     integer, intent(in) :: nVertices                                 !<
     real (kind=RKIND), intent(in) :: xp,yp,zp                        !<
     real (kind=RKIND), dimension(:), intent(in) :: xv,yv,zv          !<
     real (kind=RKIND), dimension(:), intent(in) :: xc,yc,zc          !<
     type (mpas_pool_type), intent(in), pointer :: meshPool           !<
     real (kind=RKIND), dimension(:,:), intent(in) :: tracerarray     !<
     real (kind=RKIND), pointer :: zLevelParticleIn                   !<

     !-----------------------------------------------------------------
     ! output variables
     !-----------------------------------------------------------------
     real (kind=RKIND), pointer :: particleScalar                     !<

     !-----------------------------------------------------------------
     ! local variables
     !-----------------------------------------------------------------
     real (kind=RKIND) :: zLevelParticle                     !< vertical
     integer :: iLevel                                       !< vertical
     integer :: iCell                                        !< local ce
     integer :: triangleIndex                                !< index of
     real (kind=RKIND), dimension(3) :: scalarTriangle       !< interpol
     integer :: iVertex                                      !< vertex i
     real (kind=RKIND), dimension(3, nVertices) :: xVertex   !< coordina
     logical, dimension(nVertices) :: interiorVertex         !< determin
     real (kind=RKIND), dimension(3) :: xPoint               !< coordina
     real (kind=RKIND), dimension(3) :: lambda               !< barycent

     real (kind=RKIND) :: pointRadius   ! magnitude of a point radius
     logical, pointer :: on_a_sphere    ! flag designating if we are on 
     logical, pointer :: is_periodic    ! flag designating if periodicit
     real(kind=RKIND), pointer :: x_period, y_period
     integer, parameter :: vertexDegree = 3                  !< max numb
     real(kind=RKIND) :: dx, dy, dz, r2, r2Min
     real (kind=RKIND), dimension(3,3) :: vertexTriangle
     integer :: aVertex, vertexID, aCell, aPoint, localCell
     integer, pointer :: nCells
     real(kind=RKIND), parameter :: eps = 1.0e-12_RKIND
     integer :: ierr = 0
     logical :: boundaryInterp

     ! assume that we cannot do spatial interpolation
     vertexID = -1

     !-----------------------------------------------------------------
     ! find the vertexID of the polygon containing the point aPoint
     !-----------------------------------------------------------------

     ! {{{
     ! for each vertex assess whether it is an interior vertex
     ! interior vertex until proven otherwise
     interiorVertex(:) = .true.
     do aPoint = 1, nVertices
       do aVertex = 1, vertexDegree
         !call mpas_log_write('CellsOnVertex($i, $i) = $i', intArgs = (/
         if (cellsOnVertex(aVertex, verticesOnTheCell(aPoint)) == 0) the
           interiorVertex(aPoint) = .false.
         end if
       end do
     end do
     !! hard code as exterior vertex for error checking / debugging
     !interiorVertex(:) = .false.

     ! prepare vertex array xVertex needed to find closest vertex to poi
     call mpas_pool_get_config(meshPool, 'on_a_sphere', on_a_sphere)
     call mpas_pool_get_config(meshPool, 'is_periodic', is_periodic)
     call mpas_pool_get_config(meshPool, 'x_period', x_period)
     call mpas_pool_get_config(meshPool, 'y_period', y_period)
     call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

     ! check to see if point is in vertex polygon
     xPoint(1) = xp
     xPoint(2) = yp
     xPoint(3) = zp

     ! for each vertex assess whether it is valid to use
     do aVertex = 1, nVertices
       if (interiorVertex(aVertex)) then
         do aCell = 1, vertexDegree

           localCell = cellsOnVertex(aCell, verticesOnTheCell(aVertex))

           ! get coordinates of vertex for triangle for barycentric inte
           if ( (.not. on_a_sphere) .and. is_periodic) then
             vertexTriangle(aCell, 1) = mpas_fix_periodicity(xc(localCel
             vertexTriangle(aCell, 2) = mpas_fix_periodicity(yc(localCel
             vertexTriangle(aCell, 3) = zc(localCell)
           else
             vertexTriangle(aCell, 1) = xc(localCell)
             vertexTriangle(aCell, 2) = yc(localCell)
             vertexTriangle(aCell, 3) = zc(localCell)
           end if
         end do

         ! check to make sure the point xPoint is in the vertexTriangle
         if ( mpas_point_in_polygon(xPoint, vertexTriangle, on_a_sphere)
           vertexID = aVertex
         end if
         ! otherwise default to "boundary" or edge case
       end if
     end do

     !! normalize 3D points on sphere
     !if ( on_a_sphere .and. .not. is_periodic) then
     !  pointRadius = sqrt(xp*xp + yp*yp + zp*zp)
     !  xPoint = xPoint/pointRadius
     !  vertexTriangle = vertexTriangle/pointRadius
     !end if
     !}}}

     ! debugging output !{{{
!#ifdef MPAS_DEBUG
!     ! check to make sure nearest vertex found makes sense
!     call mpas_log_write('vertexID = $i, xPoint = $r $r $r', intArgs = 
!       realArgs = (/ xPoint(1), xPoint(2), xPoint(3) /))
!     do aVertex = 1, nVertices
!       call mpas_log_write('$i xVertex = $r $r $r$', intArgs = (/ aVert
!         realArgs = (/ &
!         xVertex(1, aVertex), &
!         xVertex(2, aVertex), &
!         xVertex(3, aVertex)  &
!         /))
!     end do
!#endif
     !}}}
     !}}}
     ! }}}

     !-----------------------------------------------------------------
     ! for each vertex, determine how to interpolate from neighbooring
     ! cell values if an edge-case; if a boundary just do vertical
     ! interpolation
     !-----------------------------------------------------------------

     ! {{{
     ! cellsOnVertex assumes an "empty" neighbor (edge case) is 0
     do aCell = 1, vertexDegree

       boundaryInterp = .false.

       ! only handles the case where the vertex is an exterior vertex, o
       ! (no horizontal interpolation)
       if (vertexID .eq. -1) then
         boundaryInterp = .true.
       else if (cellsOnVertex(aCell, verticesOnTheCell(vertexID)) == 0 .
                cellsOnVertex(aCell, verticesOnTheCell(vertexID)) == nCe
                (cellsOnVertex(1, verticesOnTheCell(vertexID)) == cellsO
                (cellsOnVertex(2, verticesOnTheCell(vertexID)) == cellsO
                (cellsOnVertex(3, verticesOnTheCell(vertexID)) == cellsO
         boundaryInterp = .true.
       end if

       if (boundaryInterp) then

         !call mpas_log_write('Using column interpolation for $i because

         ! note that zLevelParticle corresponding to adjacent cells will
         ! little different on boundary, hence the need to use this temp
         ! so interpolation near  boundaries interpolates on the surface
         ! of the boundary (e.g., to make sure interpolated values are w
         ! away from dz/2 of column boundary)
         zLevelParticle = zLevelParticleIn

         ! in the case of any edge, just use cell value and return it
         call get_vertical_level_info(iLevel, zLevelParticle, &
           verticalTreatment, maxLevelCell, iCell, buoyancyParticle, buo
           zMid, indexLevel)

         call interp_cell_scalars(iLevel, maxLevelCell(iCell), -zLevelPa
           tracerarray(:,iCell), particleScalar)

         return
       end if
     end do
     ! }}}

     !-----------------------------------------------------------------
     ! perform barycentric interpolation horizontal from
     ! vertical interpolants
     !-----------------------------------------------------------------

     ! {{{
     ! all cellsOnVertex(verticesOnTheCell(vertexID), 1:3) are real cell
     ! get cell values for the vertical interpolant for each point of tr
     vertexTriangle = 0.0_RKIND
     do aCell = 1, vertexDegree

       localCell = cellsOnVertex(aCell, verticesOnTheCell(vertexID))

       ! perform vertical interpolation for each cell
       ! return iLevel, zLevelParticle for vertical interpolation of the
       ! note that zLevelParticle corresponding to adjacent cells will b
       ! little different on boundary, hence the need to use this tempor
       ! so interpolation near  boundaries interpolates on the surface
       ! of the boundary (e.g., to make sure interpolated values are wit
       ! away from dz/2 of column boundary)
       zLevelParticle = zLevelParticleIn
       call get_vertical_level_info(iLevel, zLevelParticle, &
         verticalTreatment, maxLevelCell, localCell, &
         buoyancyParticle, buoyancyTimeInterp, &
         zMid, indexLevel)

       ! perform vertical interpolation for the scalar
       call interp_cell_scalars(iLevel, maxLevelCell(localCell), &
         -zLevelParticle, -zMid(:,localCell), &
         tracerarray(:,localCell), scalarTriangle(aCell))

       ! get coordinates of vertex for triangle for barycentric interpol
       if ( (.not. on_a_sphere) .and. is_periodic) then
         vertexTriangle(1, aCell) = mpas_fix_periodicity(xc(localCell), 
         vertexTriangle(2, aCell) = mpas_fix_periodicity(yc(localCell), 
         vertexTriangle(3, aCell) = zc(localCell)
       else
         vertexTriangle(1, aCell) = xc(localCell)
         vertexTriangle(2, aCell) = yc(localCell)
         vertexTriangle(3, aCell) = zc(localCell)
       end if
     end do

     ! perform barycentric interpolation in the horizontal
     xPoint(1) = xp
     xPoint(2) = yp
     xPoint(3) = zp

     !! normalize 3D points on sphere
     !if ( on_a_sphere .and. .not. is_periodic) then
     !  pointRadius = sqrt(xp*xp + yp*yp + zp*zp)
     !  xPoint = xPoint/pointRadius
     !  vertexTriangle = vertexTriangle/pointRadius
     !end if

     !!! this wachspress routine is designed for
     !!! polygons with more than 3 sides (making it have higher cost too
     lambda = mpas_wachspress_coordinates(vertexDegree, vertexTriangle, 

     ! more robust (and less expensive) barycentric interpolation approa
     ! assuming a PURE interpolation (which cannot be guaranteed here)
     !call mpas_calculate_barycentric_weights(xPoint, &
     !  vertexTriangle(:,1), vertexTriangle(:,2), vertexTriangle(:,3), &
     !  meshPool, &
     !  lambda(1), lambda(2), lambda(3), ierr)

! debugging output !{{{
#ifdef MPAS_DEBUG
     ! ensure interpolation is obtained
     if (minval(lambda) < -eps .or. maxval(lambda) > (1.0_RKIND + eps) .
         abs(1.0_RKIND - sum(lambda)) > eps ) then
       call mpas_log_write('Not a valid barycentric interpolation: ' // 
         'lambda = $r $r $r vertexID = $i cellsOnVertex(:, verticesOnThe
         realArgs=(/lambda(1), lambda(2), lambda(3)/), &
         intArgs=(/vertexID, &
         cellsOnVertex(1, verticesOnTheCell(vertexID)), &
         cellsOnVertex(2, verticesOnTheCell(vertexID)), &
         cellsOnVertex(3, verticesOnTheCell(vertexID))/))
     end if
#endif
!}}}

     particleScalar = scalarTriangle(1) * lambda(1) + &
                      scalarTriangle(2) * lambda(2) + &
                      scalarTriangle(3) * lambda(3)
     !}}}

     ! debugging output !{{{
!#ifdef MPAS_DEBUG
!     ! check to make sure nearest vertex found makes sense
!     call mpas_log_write('vertexID = $i, xPoint = $r $r $r', intArgs = 
!       realArgs = (/ xPoint(1), xPoint(2), xPoint(3) /))
!     do aVertex = 1, nVertices
!       call mpas_log_write('$i xVertex = $r $r $r$', intArgs = (/ aVert
!         realArgs = (/ &
!         xVertex(1, aVertex), &
!         xVertex(2, aVertex), &
!         xVertex(3, aVertex) /))
!     end do
!     do aCell = 1, vertexDegree
!       localCell = cellsOnVertex(aCell, verticesOnTheCell(vertexID))
!       call mpas_log_write(' cell id $i $r $r $r', intArgs=(/ localCell
!         realArgs = (/&
!         vertexTriangle(1, aCell), &
!         vertexTriangle(2, aCell), &
!         vertexTriangle(3, aCell)/))
!     end do
!     call mpas_log_write('scalar Triangle = $r $r $r', realArgs = &
!       (/scalarTriangle(1), &
!         scalarTriangle(2), &
!         scalarTriangle(3)/))
!     call mpas_log_write('lambda = $r $r $r', realArgs = &
!       (/lambda(1), &
!         lambda(2), &
!         lambda(3)/))
!     call mpas_log_write('ierr = $i', intArgs=(/ierr/))
!#endif
     !}}}

   end subroutine interp_scalars !}}}


!***********************************************************************
!
!  routine interp_cell_scalars
!
!> \brief   Interpolate cell scalar vector based on a criteria (z-level,
!> \author  Phillip Wolfram
!> \date    06/18/2014
!> \details
!>  This routine interpolates cell scalar vector to a particular scalar 
!>  depending upon a criteria such as z-level, buoyancy, etc.
!
!-----------------------------------------------------------------------
   subroutine interp_cell_scalars(iLevel, nVertLevels, zInterp, zVals, &
       phiVals, phiInterp)

     implicit none

     !-----------------------------------------------------------------
     ! input variables
     !-----------------------------------------------------------------
     real (kind=RKIND), dimension(:), intent(in) :: zVals             !<
     integer, intent(in) :: iLevel                                    !<
     integer, intent(in) :: nVertLevels                               !<
     real (kind=RKIND), intent(in) :: zInterp                         !<
     real (kind=RKIND), dimension(:), intent(in) :: phiVals           !<
                                                                      !<

     !-----------------------------------------------------------------
     ! output variables
     !-----------------------------------------------------------------
     real (kind=RKIND), intent(out) :: phiInterp        !< interpolated 

     !-----------------------------------------------------------------
     ! local variables
     !-----------------------------------------------------------------
     real (kind=RKIND) :: alpha
     integer :: aVertex, theVertex, iHigh, iLow
     real (kind=RKIND) :: eps=1e-14

     if(iLevel < 1) then
       ! top level
       if (iLevel == 0) then
         phiInterp = phiVals(nVertLevels)
         ! bottom level
       else if (iLevel == -1) then
         phiInterp = phiVals(1)
       end if
     else
       call get_bounding_indices(iLow, iHigh, zInterp, zVals, iLevel, nV

       ! interpolate to vertical level now
       if(abs(zVals(iHigh) - zVals(iLow)) < eps) then
         ! we really can't distinguish between each of these points nume
         ! average of both
         alpha = 0.5_RKIND
       else
         ! interpolate to vertical level now
         alpha = (zInterp - zVals(iLow))/(zVals(iHigh) - zVals(iLow))
       end if

       ! interpolate to the vertical level
       phiInterp = alpha * phiVals(iHigh) + (1.0_RKIND - alpha) * phiVal
     end if

   end subroutine interp_cell_scalars!}}}

!***********************************************************************
!
!  routine interp_nodal_scalars
!
!> \brief   Interpolate nodal scalar vector based on a criteria (z-level
!> \author  Phillip Wolfram
!> \date    05/27/2014
!> \details
!>  This routine interpolates nodal scalar vector to a particular scalar
!>  depending upon a criteria such as z-level, buoyancy, etc.
!
!-----------------------------------------------------------------------
   subroutine interp_nodal_scalars(nCellVertices, verticesOnCell, & !{{{
       iLevel, nVertLevels, phiInterp, phiVals, &
       scalarVec, vertexScalar)

     implicit none

     !-----------------------------------------------------------------
     ! input variables
     !-----------------------------------------------------------------
     real (kind=RKIND), dimension(:,:), intent(in) :: scalarVec       !<
     integer, dimension(:), intent(in) :: verticesOnCell              !<
     integer, intent(in) :: nCellVertices                             !<
     integer, intent(in) :: iLevel                                    !<
     integer, intent(in) :: nVertLevels                               !<
     real (kind=RKIND), intent(in) :: phiInterp                       !<
     real (kind=RKIND), dimension(:), intent(in) :: phiVals           !<
                                                                      !<

     !-----------------------------------------------------------------
     ! output variables
     !-----------------------------------------------------------------
     real (kind=RKIND), dimension(:), intent(out) :: vertexScalar      !

     !-----------------------------------------------------------------
     ! local variables
     !-----------------------------------------------------------------
     real (kind=RKIND) :: alpha
     integer :: aVertex, theVertex, iHigh, iLow

     call get_bounding_indices(iLow, iHigh, phiInterp, phiVals, iLevel, 

     ! interpolate to vertical level now
     alpha = (phiInterp - phiVals(iLow))/(phiVals(iHigh) - phiVals(iLow)

     ! interpolate to the vertical level
     do aVertex = 1, nCellVertices
       theVertex = verticesOnCell(aVertex)
       ! assume for now that we only care about the top level for a surf
       vertexScalar(aVertex) = alpha * scalarVec(iHigh, theVertex) + (1.
     end do

   end subroutine interp_nodal_scalars!}}}

!***********************************************************************
!
!  routine interp_nodal_vectors
!
!> \brief   Interpolate nodal vector to scalar based on a criteria (z-le
!> \author  Phillip Wolfram
!> \date    05/27/2014
!> \details
!>  This routine interpolates nodal vectors to a particular scalar value
!>  depending upon a criteria such as z-level, buoyancy, etc.
!
!-----------------------------------------------------------------------
   subroutine interp_nodal_vectors(nCellVertices, verticesOnCell, & !{{{
       iLevel, nVertLevels, phiInterp, phiVals, &
       uVertexVelocity, vVertexVelocity, wVertexVelocity, uvCell)

     implicit none

     !-----------------------------------------------------------------
     ! input variables
     !-----------------------------------------------------------------
     real (kind=RKIND), dimension(:,:), intent(in) :: &
       uVertexVelocity, vVertexVelocity, wVertexVelocity              !<
     integer, dimension(:), intent(in) :: verticesOnCell              !<
     integer, intent(in) :: nCellVertices                             !<
     integer, intent(in) :: iLevel                                    !<
     integer, intent(in) :: nVertLevels                               !<
     real (kind=RKIND), intent(in) :: phiInterp                       !<
     real (kind=RKIND), dimension(:), intent(in) :: phiVals           !<
                                                                      !<

     !-----------------------------------------------------------------
     ! output variables
     !-----------------------------------------------------------------
     real (kind=RKIND), dimension(:,:), intent(out) :: uvCell !< compone

     !-----------------------------------------------------------------
     ! local variables
     !-----------------------------------------------------------------
     real (kind=RKIND) :: alpha
     integer :: aVertex, theVertex, iHigh, iLow
     real (kind=RKIND) :: eps=1e-14_RKIND

     uvCell = 0.0_RKIND

     !call mpas_log_write( 'interp' )
     if(iLevel < 1) then
       if(iLevel == 0) then
         !print *, 'nCellVertices = ', nCellVertices, 'buoyancyInterp= '
         do aVertex = 1, nCellVertices
           theVertex = verticesOnCell(aVertex)
           !print *, maxloc(phiVals,1), phiVals(1:nVertLevels), uVertexV
           uvCell(1,aVertex) = uVertexVelocity(maxloc(phiVals(1:nVertLev
           uvCell(2,aVertex) = vVertexVelocity(maxloc(phiVals(1:nVertLev
           uvCell(3,aVertex) = wVertexVelocity(maxloc(phiVals(1:nVertLev
         end do
       else if(iLevel == -1) then
         do aVertex = 1, nCellVertices
           theVertex = verticesOnCell(aVertex)
           uvCell(1,aVertex) = uVertexVelocity(minloc(phiVals(1:nVertLev
           uvCell(2,aVertex) = vVertexVelocity(minloc(phiVals(1:nVertLev
           uvCell(3,aVertex) = wVertexVelocity(minloc(phiVals(1:nVertLev
         end do
       end if
     else
       call get_bounding_indices(iLow, iHigh, phiInterp, phiVals, iLevel

       ! interpolate to vertical level now
       if(abs(phiVals(iHigh) - phiVals(iLow)) < eps) then
         ! we really can't distinguish between each of these points nume
         ! average of both
         alpha = 0.5_RKIND
       else
         alpha = (phiInterp - phiVals(iLow))/(phiVals(iHigh) - phiVals(i
       end if

       ! interpolate to the vertical level
       do aVertex = 1, nCellVertices
         theVertex = verticesOnCell(aVertex)
         ! assume for now that we only care about the top level for a su
         uvCell(1,aVertex) = alpha * uVertexVelocity(iHigh, theVertex) +
           (1.0_RKIND - alpha) * uVertexVelocity(iLow, theVertex)
         uvCell(2,aVertex) = alpha * vVertexVelocity(iHigh, theVertex) +
           (1.0_RKIND - alpha) * vVertexVelocity(iLow, theVertex)
         uvCell(3,aVertex) = alpha * wVertexVelocity(iHigh, theVertex) +
           (1.0_RKIND - alpha) * wVertexVelocity(iLow, theVertex)
       end do
     end if

   end subroutine interp_nodal_vectors!}}}

!***********************************************************************
!
!  routine zero_boundary_nodal_values
!
!> \brief   Enfore boundary condition for nodal value, setting to 0
!> \author  Phillip Wolfram
!> \date    05/27/2014
!> \details
!>  This routine ensures zero Dirchilet boundary conditions
!>  (commonly for the nodal velocity)
!
!-----------------------------------------------------------------------
   subroutine zero_boundary_nodal_values(nCellVertices, verticesOnCell, 
       boundaryVertex, uvCell)

     implicit none

     !-----------------------------------------------------------------
     ! input variables
     !-----------------------------------------------------------------
     integer, dimension(:), intent(in) :: verticesOnCell              !<
     integer, intent(in) :: nCellVertices                             !<
     integer, dimension(:), intent(in) :: boundaryVertex              !<

     !-----------------------------------------------------------------
     ! output variables
     !-----------------------------------------------------------------
     real (kind=RKIND), dimension(:,:), intent(inout) :: uvCell  !< comp

     !-----------------------------------------------------------------
     ! local variables
     !-----------------------------------------------------------------
     integer :: aVertex, theVertex

     ! make sure to mask all boundary vertexes to be zero to enforce bou
     do aVertex = 1, nCellVertices
       theVertex = verticesOnCell(aVertex)
       !print *, boundaryVertex(theVertex)
       ! make all the boundary values be zero to prevent particle from h
       uvCell(1,aVertex) = uvCell(1,aVertex) * (1-boundaryVertex(theVert
       uvCell(2,aVertex) = uvCell(2,aVertex) * (1-boundaryVertex(theVert
       uvCell(3,aVertex) = uvCell(3,aVertex) * (1-boundaryVertex(theVert
     end do

   end subroutine zero_boundary_nodal_values!}}}

!***********************************************************************
!
!  routine get_bounding_indices
!
!> \brief   Get indices for high and low values for interpolation
!> \author  Phillip Wolfram
!> \date    05/28/2014
!> \details
!>  This routine returns the indices (iLow, iHigh) on either side of phi
!
!-----------------------------------------------------------------------
   subroutine get_bounding_indices(iLow, iHigh, phiInterp, phiVals, iLev

     implicit none

     !-----------------------------------------------------------------
     ! input variables
     !-----------------------------------------------------------------
     integer, intent(in) :: iLevel                                    !<
     integer, intent(in) :: nVertLevels                               !<
     real (kind=RKIND), intent(in) :: phiInterp                       !<
     real (kind=RKIND), dimension(:), intent(in) :: phiVals           !<
                                                                      !<

     !-----------------------------------------------------------------
     ! output variables
     !-----------------------------------------------------------------
     integer, intent(out) :: iLow, iHigh                              !<

     ! assumes increasing index is in decreasing phi space, and phiInter
     !print *, 'phiInterp = ', phiInterp, 'phiVals = ', phiVals, 'nVertL
     if(phiInterp > phiVals(iLevel)) then
       iHigh = iLevel + 1
       iLow  = iLevel
     else
       iHigh = iLevel
       iLow  = iLevel + 1
     end if

     ! check to make sure points are in range
     ! optimization point: smarter algorithm won't have to call this eve
     if(.not.((phiInterp <= phiVals(iHigh)) .and. (phiInterp >= phiVals(
       !call mpas_log_write( 'Warning: fast interpolation failed, trying
       !print *,  'iLow = ', iLow, ' iHigh = ', iHigh
       !print *,  'phiInterp = ', phiInterp , ' phiLow =',  phiVals(iLow
       call get_bounding_indices_brute_force(nVertLevels, phiInterp, phi
     end if

   end subroutine get_bounding_indices !}}}

!***********************************************************************
!
!  routine get_bounding_indices_brute_force
!
!> \brief   Get the interpolation bounds via brute force
!> \author  Phillip Wolfram
!> \date    05/27/2014
!> \details
!>  This routine finds the interpolation bounds directly (brute force).
!
!-----------------------------------------------------------------------
   subroutine get_bounding_indices_brute_force(nVertLevels, phiInterp, p

     implicit none

     !-----------------------------------------------------------------
     ! input variables
     !-----------------------------------------------------------------
     integer, intent(in) :: nVertLevels                               !<
     real (kind=RKIND), intent(in) :: phiInterp                       !<
     real (kind=RKIND), dimension(:), intent(in) :: phiVals           !<
                                                                      !<

     !-----------------------------------------------------------------
     ! output variables
     !-----------------------------------------------------------------
     integer, intent(out) :: iLow, iHigh                          !< ind

     !-----------------------------------------------------------------
     ! local variables
     !-----------------------------------------------------------------
     integer :: aLevel
     character (len=StrKIND) :: message

     ! make no assumptions
     do aLevel = 1, nVertLevels-1
       if(phiVals(aLevel) <= phiInterp .and. phiInterp <= phiVals(aLevel
         iLow  = aLevel
         iHigh = aLevel+1
         exit
       else if (phiVals(aLevel+1) <= phiInterp .and. phiInterp <= phiVal
         iLow  = aLevel+1
         iHigh = aLevel
         exit
       else
         call mpas_log_write('Value for interpolation was not found!', M
       end if
     end do

#ifdef MPAS_DEBUG
     if(phiVals(iLow) <= phiInterp .and. phiInterp <= phiVals(iHigh)) th
       ! we are ok
       LIGHT_DEBUG_ALL_WRITE('brute force interpolation successful')
       LIGHT_DEBUG_ALL_WRITE('iLow = ' COMMA iLow COMMA ' iHigh = ' COMM
       LIGHT_DEBUG_ALL_WRITE('phiInterp = ' COMMA phiInterp COMMA ' phiL
       LIGHT_DEBUG_ALL_WRITE(message)
     else
       LIGHT_DEBUG_ALL_WRITE('brute force interpolation failed with phiI
       LIGHT_DEBUG_ALL_WRITE(' phiVals = ' COMMA phiVals(1:nVertLevels))
     end if

     LIGHT_DEBUG_WRITE('Warning!: brute force interpolation used, bounda
#endif

   end subroutine get_bounding_indices_brute_force!}}}

!***********************************************************************
!
!  routine interp_vert_velocity_to_zlevel
!
!> \brief   Interpolate the vertical velcity to a z level
!> \author  Phillip Wolfram
!> \date    05/08/2014
!> \details
!>  This routine interpolates the vertical velocity to a particular
!>  z-level.
!
!-----------------------------------------------------------------------
   real (kind=RKIND) function interp_vert_velocity_to_zlevel( & !{{{
       iLevel, zSubStep, zTop, vertVelocityTop)

      implicit none
     !-----------------------------------------------------------------
     ! input variables
     !-----------------------------------------------------------------
     integer, intent(in) :: iLevel                                    !<
     real (kind=RKIND), intent(in) :: zSubStep                        !<
     real (kind=RKIND), dimension(:), intent(in) :: zTop              !<
     real (kind=RKIND), dimension(:), intent(in) :: vertVelocityTop   !<

     !-----------------------------------------------------------------
     ! output variables
     !-----------------------------------------------------------------
     !real (kind=RKIND), intent(out) :: interp_vert_velocity_to_zlevel

     !-----------------------------------------------------------------
     ! local variables
     !-----------------------------------------------------------------
     real (kind=RKIND) :: alpha

     if(iLevel < 1) then
       if(iLevel == 0) then
         interp_vert_velocity_to_zlevel = vertVelocityTop(maxloc(zTop,1)
       else if(iLevel == -1) then
         interp_vert_velocity_to_zlevel = vertVelocityTop(minloc(zTop,1)
       end if
     else
       ! interpolate the velocity [assumes zTop(iLevel+1) <= zSubStep <=
       if (zTop(iLevel+1) <= zSubStep .and. zSubStep <= zTop(iLevel)) th
         alpha = (zSubStep - zTop(iLevel+1))/(zTop(iLevel)- zTop(iLevel+
       else if (zTop(iLevel) <= zSubStep .and. zSubStep <= zTop(iLevel+1
         alpha = (zSubStep - zTop(iLevel))/(zTop(iLevel+1)- zTop(iLevel)
#ifdef MPAS_DEBUG
       else
         call mpas_log_write('Error with vertical velocity interpolation
           'iLevel = $i, zTop(iLevel) = $r, zTop(iLevel+1)=$r zTop(iLeve
           realArgs =(/zTop(iLevel), zTop(iLevel+1), zTop(iLevel+2), zSu
#endif
       end if
       interp_vert_velocity_to_zlevel = alpha * vertVelocityTop(iLevel)+
     end if

    end function interp_vert_velocity_to_zlevel!}}}

!***********************************************************************
!
!  routine time_interp_field
!
!> \brief   Interpolate a field in time
!> \author  Phillip Wolfram
!> \date    07/16/2014
!> \details
!>  This routine interpolates a field in time over multiple levels.
!
!-----------------------------------------------------------------------
   subroutine time_interp_field(basePool, timeInterpOrder, timeCoeff, fi
     implicit none

     type (mpas_pool_type), pointer, intent(in) :: basePool
     integer, intent(in) :: timeInterpOrder
     real (kind=RKIND), dimension(:), intent(in) :: timeCoeff
     real (kind=RKIND), dimension(:,:), pointer, intent(out) :: field
     character(len=*), intent(in) :: fieldname

     real (kind=RKIND), dimension(:,:), pointer :: tempfield
     integer :: aTimeLevel

     field = 0.0_RKIND
     do aTimeLevel = 1, timeInterpOrder
       call mpas_pool_get_array(basePool, trim(fieldname), tempfield, ti
       field = field + timeCoeff(aTimeLevel) * tempfield
     end do

   end subroutine time_interp_field !}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  convert_latlon_from_xyz
!
!> \brief
!> \author Adrian K. Turner and Phillip J. Wolfram, LANL
!> \date 2013-2014, 10/08/2018
!> \details
!>  Adapted from seaice_latlon_from_xyz, with
!>          1. assume xyz points define r
!>          2. shift to be in range of 0 to 2*pi as in mesh tools
!>
!> Note, should be moved into framework.
!
!-----------------------------------------------------------------------
  subroutine convert_latlon_from_xyz(lat, lon, x, y, z) !{{{
    implicit none

    ! given xyz coordinates determine the latitude and longitude
    real(kind=RKIND), intent(out) :: &
         lat, & !< Output: latitude of point
         lon    !< Output: longitude of point

    real(kind=RKIND), intent(in) :: &
         x,   & !< Input: x position of point
         y,   & !< Input: y position of point
         z      !< Input: z position of point

    real(kind=RKIND) :: r      !< Computed: radius of earth

    r = sqrt(x*x + y*y + z*z)
    lon = atan2(y, x)
    lat = asin(z/r)

    ! ensure range in 0, 2*pi
    if (lon < 0.0_RKIND) then
      lon = 2*pi + lon
    end if

  end subroutine convert_latlon_from_xyz !}}}

!}}}

end module ocn_lagrangian_particle_tracking

! vim: foldmethod=marker
