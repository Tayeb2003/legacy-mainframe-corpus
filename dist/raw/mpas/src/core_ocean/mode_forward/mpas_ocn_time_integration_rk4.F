! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_time_integration_rk4
!
!> \brief MPAS ocean RK4 Time integration scheme
!> \author Mark Petersen, Doug Jacobsen, Todd Ringler
!> \date   September 2011
!> \details
!>  This module contains the RK4 time integration routine.
!
!-----------------------------------------------------------------------

module ocn_time_integration_rk4

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants
   use mpas_dmpar
   use mpas_threading
   use mpas_vector_reconstruction
   use mpas_spline_interpolation
   use mpas_timer

   use ocn_constants
   use ocn_tendency
   use ocn_diagnostics
   use ocn_gm

   use ocn_equation_of_state
   use ocn_vmix
   use ocn_time_average_coupled

   use ocn_effective_density_in_land_ice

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

   public :: ocn_time_integrator_rk4

   contains

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_time_integrator_rk4
!
!> \brief MPAS ocean RK4 Time integration scheme
!> \author Mark Petersen, Doug Jacobsen, Todd Ringler
!> \date   September 2011
!> \details
!>  This routine integrates one timestep (dt) using an RK4 time integrat
!
!-----------------------------------------------------------------------

   subroutine ocn_time_integrator_rk4(domain, dt)!{{{
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Advance model state forward in time by the specified time step usin
   !   4th order Runge-Kutta
   !
   ! Input: domain - current model state in time level 1 (e.g., time_lev
   !                 plus mesh meta-data
   ! Output: domain - upon exit, time level 2 (e.g., time_levs(2)%state%
   !                  model state advanced forward in time by dt seconds
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      implicit none

      type (domain_type), intent(inout) :: domain !< Input/Output: domai
      real (kind=RKIND), intent(in) :: dt !< Input: timestep

      integer :: iCell, iEdge, k, i, err
      type (block_type), pointer :: block

      type (mpas_pool_type), pointer :: tendPool
      type (mpas_pool_type), pointer :: tracersTendPool
      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: tracersPool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: provisStatePool
      type (mpas_pool_type), pointer :: provisTracersPool
      type (mpas_pool_type), pointer :: diagnosticsPool
      type (mpas_pool_type), pointer :: verticalMeshPool
      type (mpas_pool_type), pointer :: forcingPool
      type (mpas_pool_type), pointer :: scratchPool
      type (mpas_pool_type), pointer :: swForcingPool

      integer :: rk_step

      type (mpas_pool_type), pointer :: nextProvisPool, prevProvisPool

      real (kind=RKIND), dimension(4) :: rk_weights, rk_substep_weights

      real (kind=RKIND) :: coef
      real (kind=RKIND), dimension(:,:), pointer :: &
        vertViscTopOfEdge, vertDiffTopOfCell
      real (kind=RKIND), dimension(:), allocatable:: A,C,uTemp
      real (kind=RKIND), dimension(:,:), allocatable:: tracersTemp

      ! Dimensions
      integer, pointer :: nCells, nEdges, nVertLevels, num_tracers

      ! Config options
      logical, pointer :: config_prescribe_velocity, config_prescribe_th
      logical, pointer :: config_filter_btr_mode, config_use_freq_filter
      logical, pointer :: config_use_standardGM
      logical, pointer :: config_use_cvmix_kpp
      logical, pointer :: config_use_tracerGroup
      logical, pointer :: config_disable_thick_all_tend
      logical, pointer :: config_disable_vel_all_tend
      logical, pointer :: config_disable_tr_all_tend
      real (kind=RKIND), pointer :: config_mom_del4
      character (len=StrKIND), pointer :: config_land_ice_flux_mode

      ! State indices
      integer, pointer :: indexTemperature
      integer, pointer :: indexSalinity

      ! Diagnostics Indices
      integer, pointer :: indexSurfaceVelocityZonal, indexSurfaceVelocit
      integer, pointer :: indexSSHGradientZonal, indexSSHGradientMeridio

      ! Mesh array pointers
      integer, dimension(:), pointer :: maxLevelCell, maxLevelEdgeTop

      ! Provis Array Pointers
      real (kind=RKIND), dimension(:,:), pointer :: normalVelocityProvis
      real (kind=RKIND), dimension(:,:), pointer :: highFreqThicknessPro
      real (kind=RKIND), dimension(:,:), pointer :: lowFreqDivergencePro
      real (kind=RKIND), dimension(:,:,:), pointer :: tracersGroupProvis

      ! Tend Array Pointers
      real (kind=RKIND), dimension(:,:), pointer :: highFreqThicknessTen
                                                    layerThicknessTend
      real (kind=RKIND), dimension(:,:,:), pointer :: tracersGroupTend

      ! Diagnostics Array Pointers
      real (kind=RKIND), dimension(:,:), pointer :: layerThicknessEdge
      real (kind=RKIND), dimension(:,:), pointer :: vertAleTransportTop
      real (kind=RKIND), dimension(:,:), pointer :: normalTransportVeloc
      real (kind=RKIND), dimension(:,:), pointer :: velocityX, velocityY
      real (kind=RKIND), dimension(:,:), pointer :: velocityZonal, veloc
      real (kind=RKIND), dimension(:), pointer :: gradSSH
      real (kind=RKIND), dimension(:), pointer :: gradSSHX, gradSSHY, gr
      real (kind=RKIND), dimension(:), pointer :: gradSSHZonal, gradSSHM
      real (kind=RKIND), dimension(:,:), pointer :: surfaceVelocity, ssh

      ! State Array Pointers
      real (kind=RKIND), dimension(:,:), pointer :: normalVelocityCur, n
      real (kind=RKIND), dimension(:,:), pointer :: layerThicknessCur, l
      real (kind=RKIND), dimension(:,:), pointer :: highFreqThicknessCur
      real (kind=RKIND), dimension(:,:), pointer :: lowFreqDivergenceCur
      real (kind=RKIND), dimension(:), pointer :: sshCur, sshNew

      real (kind=RKIND), dimension(:,:,:), pointer :: tracerGroup, trace

      ! Diagnostics Field Pointers
      type (field1DReal), pointer :: boundaryLayerDepthField, effectiveD
      type (field2DReal), pointer :: normalizedRelativeVorticityEdgeFiel

      ! State/Tend Field Pointers
      type (field2DReal), pointer :: normalVelocityField, layerThickness
      type (field3DReal), pointer :: tracersGroupField

      ! Tracer Group Iteartion
      type (mpas_pool_iterator_type) :: groupItr
      character (len=StrKIND) :: modifiedGroupName
      character (len=StrKIND) :: configName

      ! Get config options
      call mpas_pool_get_config(domain % configs, 'config_mom_del4', con
      call mpas_pool_get_config(domain % configs, 'config_filter_btr_mod
      call mpas_pool_get_config(domain % configs, 'config_prescribe_velo
      call mpas_pool_get_config(domain % configs, 'config_prescribe_thic
      call mpas_pool_get_config(domain % configs, 'config_use_freq_filte
      call mpas_pool_get_config(domain % configs, 'config_use_standardGM
      call mpas_pool_get_config(domain % configs, 'config_use_cvmix_kpp'
      call mpas_pool_get_config(domain % configs, 'config_land_ice_flux_
      call mpas_pool_get_config(domain % configs, 'config_disable_vel_al
      call mpas_pool_get_config(domain % configs, 'config_disable_thick_
      call mpas_pool_get_config(domain % configs, 'config_disable_tr_all

      !
      ! Initialize time_levs(2) with state at current time
      ! Initialize first RK state
      ! Couple tracers time_levs(2) with layerThickness in time-levels
      ! Initialize RK weights
      !
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'state', statePool)
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)

         call mpas_pool_create_pool(provisStatePool)

         call mpas_pool_clone_pool(statePool, provisStatePool, 1)
         call mpas_pool_add_subpool(block % structs, 'provis_state', pro
         call mpas_threading_barrier()

         call mpas_pool_get_dimension(block % dimensions, 'nCells', nCel
         call mpas_pool_get_dimension(block % dimensions, 'nEdges', nEdg

         call mpas_pool_get_array(statePool, 'normalVelocity', normalVel
         call mpas_pool_get_array(statePool, 'normalVelocity', normalVel
         call mpas_pool_get_array(statePool, 'layerThickness', layerThic
         call mpas_pool_get_array(statePool, 'layerThickness', layerThic

         call mpas_pool_get_array(statePool, 'highFreqThickness', highFr
         call mpas_pool_get_array(statePool, 'highFreqThickness', highFr
         call mpas_pool_get_array(statePool, 'lowFreqDivergence', lowFre
         call mpas_pool_get_array(statePool, 'lowFreqDivergence', lowFre

         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell
         call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelE

         !$omp do schedule(runtime) private(k)
         do iEdge = 1, nEdges
            do k = 1, maxLevelEdgeTop(iEdge)
               normalVelocityNew(k, iEdge) = normalVelocityCur(k, iEdge)
            end do
         end do
         !$omp end do

         !$omp do schedule(runtime) private(k)
         do iCell = 1, nCells
            do k = 1, maxLevelCell(iCell)
               layerThicknessNew(k, iCell) = layerThicknessCur(k, iCell)
            end do
         end do
         !$omp end do

         call mpas_pool_begin_iteration(tracersPool)
         do while ( mpas_pool_get_next_member(tracersPool, groupItr) )

            if ( groupItr % memberType == MPAS_POOL_FIELD ) then

               call mpas_pool_get_array(tracersPool, trim(groupItr % mem
               call mpas_pool_get_array(tracersPool, trim(groupItr % mem

               if ( associated(tracersCur) .and. associated(tracersNew) 
                  !$omp do schedule(runtime) private(k)
                  do iCell = 1, nCells  ! couple tracers to thickness
                     do k = 1, maxLevelCell(iCell)
                        tracersNew(:, k, iCell) = tracersCur(:, k, iCell
                     end do
                  end do
                  !$omp end do
               end if
            end if
         end do

         if (associated(highFreqThicknessCur)) then
              !$omp do schedule(runtime)
              do iCell = 1, nCells
                 highFreqThicknessNew(:, iCell) = highFreqThicknessCur(:
              end do
              !$omp end do
         end if

         if (associated(lowFreqDivergenceCur)) then
              !$omp do schedule(runtime)
              do iCell = 1, nCells
                 lowFreqDivergenceNew(:, iCell) = lowFreqDivergenceCur(:
              end do
              !$omp end do
         end if

         block => block % next
      end do

      block => domain % blocklist
      do while(associated(block))
         if (associated(block % prev)) then
            call mpas_pool_get_subpool(block % prev % structs, 'provis_s
         else
            nullify(prevProvisPool)
         end if

         if (associated(block % next)) then
            call mpas_pool_get_subpool(block % next % structs, 'provis_s
         else
            nullify(nextProvisPool)
         end if

         call mpas_pool_get_subpool(block % structs, 'provis_state', pro

         if (associated(prevProvisPool) .and. associated(nextProvisPool)
            call mpas_pool_link_pools(provisStatePool, prevProvisPool, n
         else if (associated(prevProvisPool)) then
            call mpas_pool_link_pools(provisStatePool, prevProvisPool)
         else if (associated(nextProvisPool)) then
            call mpas_pool_link_pools(provisStatePool, nextPool=nextProv
         else
            call mpas_pool_link_pools(provisStatePool)
         end if

         call mpas_pool_link_parinfo(block, provisStatePool)

         block => block % next
      end do

      call mpas_threading_barrier()

      ! Fourth-order Runge-Kutta, solving dy/dt = f(t,y) is typically wr
      ! where h = delta t is the large time step.  Here f(t,y) is the ri
      ! called the tendencies in the code below.
      ! k_1 = h f(t_n        , y_n)
      ! k_2 = h f(t_n + 1/2 h, y_n + 1/2 k_1)
      ! k_3 = h f(t_n + 1/2 h, y_n + 1/2 k_2)
      ! k_4 = h f(t_n +     h, y_n +     k_3)
      ! y_{n+1} = y_n + 1/6 k_1 + 1/3 k_2 + 1/3 k_3 + 1/6 k_4

      ! in index notation:
      ! k_{j+1} = h f(t_n + a_j h, y_n + a_j k_j)
      ! y_{n+1} = y_n + sum ( b_j k_j )

      ! The coefficients of k_j are b_j = (1/6, 1/3, 1/3, 1/6) and are
      ! initialized here as delta t * b_j:

      rk_weights(1) = dt/6.
      rk_weights(2) = dt/3.
      rk_weights(3) = dt/3.
      rk_weights(4) = dt/6.

      ! The a_j coefficients of h in the computation of k_j are typicall
      ! However, in the algorithm below we pre-compute the state for the
      ! That is, on j=1 (rk_step=1, below) we pre-compute y_n + 1/2 k_1 
      ! Then we compute 1/6 k_1 and add it to state % time_levs(2).
      ! That is why the coefficients of h are one index early in the fol
      ! a = (1/2, 1/2, 1)

      rk_substep_weights(1) = dt/2.
      rk_substep_weights(2) = dt/2.
      rk_substep_weights(3) = dt
      rk_substep_weights(4) = dt ! a_4 only used for ALE step, otherwise

      call mpas_timer_start("RK4-main loop")

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! BEGIN RK loop
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      do rk_step = 1, 4

        if (config_disable_thick_all_tend .and. config_disable_vel_all_t
          exit ! don't compute in loop meant to update velocity, thickne
        end if

        call mpas_pool_get_subpool(domain % blocklist % structs, 'diagno

        ! Update halos for diagnostic variables.
        if (config_use_cvmix_kpp) then
           call mpas_timer_start("RK4-boundary layer depth halo update")
           call mpas_dmpar_field_halo_exch(domain, 'boundaryLayerDepth')
           call mpas_timer_stop("RK4-boundary layer depth halo update")
        end if


        call mpas_timer_start("RK4-diagnostic halo update")


        call mpas_dmpar_field_halo_exch(domain, 'normalizedRelativeVorti
        if (config_mom_del4 > 0.0_RKIND) then
           call mpas_dmpar_field_halo_exch(domain, 'divergence')
           call mpas_dmpar_field_halo_exch(domain, 'relativeVorticity')
        end if
        call mpas_timer_stop("RK4-diagnostic halo update")
        call mpas_threading_barrier()


        ! Compute tendencies for high frequency thickness
        ! In RK4 notation, we are computing the right hand side f(t,y),
        ! which is the same as k_j / h.

        if (config_use_freq_filtered_thickness) then
           call mpas_timer_start("RK4-tendency computations")

           block => domain % blocklist
           do while (associated(block))
              call mpas_pool_get_subpool(block % structs, 'tend', tendPo
              call mpas_pool_get_subpool(block % structs, 'diagnostics',
              call mpas_pool_get_subpool(block % structs, 'mesh', meshPo
              call mpas_pool_get_subpool(block % structs, 'state', state
              call mpas_pool_get_subpool(statePool, 'tracers', tracersPo
              call mpas_pool_get_subpool(block % structs, 'provis_state'

              call ocn_tend_freq_filtered_thickness(tendPool, provisStat
              call mpas_threading_barrier()
              block => block % next
           end do

           call mpas_timer_stop("RK4-tendency computations")

           call mpas_timer_start("RK4-prognostic halo update")

           call mpas_dmpar_field_halo_exch(domain, 'tendHighFreqThicknes
           call mpas_dmpar_field_halo_exch(domain, 'tendLowFreqDivergenc

           call mpas_timer_stop("RK4-prognostic halo update")
           call mpas_threading_barrier()


           ! Compute next substep state for high frequency thickness.
           ! In RK4 notation, we are computing y_n + a_j k_j.
           block => domain % blocklist
           do while (associated(block))
              call mpas_pool_get_subpool(block % structs, 'state', state
              call mpas_pool_get_subpool(statePool, 'tracers', tracersPo
              call mpas_pool_get_subpool(block % structs, 'tend', tendPo
              call mpas_pool_get_subpool(block % structs, 'provis_state'

              call mpas_pool_get_array(statePool, 'highFreqThickness', h
              call mpas_pool_get_array(provisStatePool, 'highFreqThickne
              call mpas_pool_get_array(tendPool, 'highFreqThickness', hi

              call mpas_pool_get_dimension(block % dimensions, 'nCells',

              !$omp do schedule(runtime)
              do iCell = 1, nCells
                 highFreqThicknessProvis(:, iCell) = highFreqThicknessCu
                    * highFreqThicknessTend(:, iCell)
              end do
              !$omp end do
              call mpas_threading_barrier()
              block => block % next
           end do

        endif


        ! Compute tendencies for velocity, thickness, and tracers.
        ! In RK4 notation, we are computing the right hand side f(t,y),
        ! which is the same as k_j / h.
        call mpas_timer_start("RK4 vel/thick tendency computations")

        block => domain % blocklist
        do while (associated(block))
           call ocn_time_integrator_rk4_compute_vel_tends( block, dt, rk

           call ocn_time_integrator_rk4_compute_thick_tends( block, dt, 
           block => block % next
        end do

        call mpas_timer_stop("RK4 vel/thick tendency computations")

        ! Update halos for prognostic variables.

        call mpas_timer_start("RK4 vel/thick prognostic halo update")

        call mpas_dmpar_field_halo_exch(domain, 'tendNormalVelocity')
        call mpas_dmpar_field_halo_exch(domain, 'tendLayerThickness')

        call mpas_timer_stop("RK4 vel/thick prognostic halo update")

        call mpas_timer_start("RK4 tracer tendency computations")

        block => domain % blocklist
        do while (associated(block))
           call ocn_time_integrator_rk4_compute_tracer_tends( block, dt,
           block => block % next
        end do

        call mpas_timer_stop("RK4 tracer tendency computations")

        call mpas_timer_start("RK4 tracer prognostic halo update")

        call mpas_pool_get_subpool(domain % blocklist % structs, 'tend',
        call mpas_pool_get_subpool(tendPool, 'tracersTend', tracersTendP

        call mpas_pool_begin_iteration(tracersTendPool)
        do while ( mpas_pool_get_next_member(tracersTendPool, groupItr) 
           if ( groupItr % memberType == MPAS_POOL_FIELD ) then
              call mpas_dmpar_field_halo_exch(domain, trim(groupItr % me
           end if
        end do

        call mpas_timer_stop("RK4 tracer prognostic halo update")
        call mpas_threading_barrier()

        ! Compute next substep state for velocity, thickness, and tracer
        ! In RK4 notation, we are computing y_n + a_j k_j.

        call mpas_timer_start("RK4-update diagnostic variables")

        if (rk_step < 4) then
           block => domain % blocklist
           do while (associated(block))
              call ocn_time_integrator_rk4_diagnostic_update(block, dt, 
              block => block % next
           end do
        end if

        call mpas_timer_stop("RK4-update diagnostic variables")
        call mpas_threading_barrier()

        ! Accumulate update.
        ! In RK4 notation, we are computing b_j k_j and adding it to an 
        !    y_{n+1} = y_n + sum ( b_j k_j )
        ! after the fourth iteration.

        call mpas_timer_start("RK4-RK4 accumulate update")

        block => domain % blocklist
        do while (associated(block))
           call ocn_time_integrator_rk4_accumulate_update(block, rk_weig

           block => block % next
        end do

        call mpas_timer_stop("RK4-RK4 accumulate update")
        call mpas_threading_barrier()

      end do
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! END RK loop
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      call mpas_timer_stop("RK4-main loop")
      call mpas_threading_barrier()

      !
      !  A little clean up at the end: rescale tracer fields and compute
      !
      call mpas_timer_start("RK4-cleaup phase")

      ! Rescale tracers
      block => domain % blocklist
      do while(associated(block))
        call ocn_time_integrator_rk4_cleanup(block, dt, err)

        block => block % next
      end do

      call mpas_timer_start("RK4-implicit vert mix")
      ! Update halo on u and tracers, which were just updated for implic
      ! this leads to lack of volume conservation.  It is required becau
      ! conducted on tendencies, not on the velocity and tracer fields. 
      ! communicate the change due to implicit vertical mixing across th
      call mpas_timer_start("RK4-implicit vert mix halos")

      call mpas_pool_get_subpool(domain % blocklist % structs, 'state', 
      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

      call mpas_dmpar_field_halo_exch(domain, 'normalVelocity', timeLeve

      call mpas_pool_begin_iteration(tracersPool)
      do while ( mpas_pool_get_next_member(tracersPool, groupItr) )
         if ( groupItr % memberType == MPAS_POOL_FIELD ) then
            call mpas_dmpar_field_halo_exch(domain, groupItr % memberNam
         end if
      end do

      call mpas_timer_stop("RK4-implicit vert mix halos")

      call mpas_timer_stop("RK4-implicit vert mix")
      call mpas_threading_barrier()

      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'state', statePool)
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_subpool(block % structs, 'forcing', forcingP
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'diagnostics', diag
         call mpas_pool_get_subpool(block % structs, 'scratch', scratchP

         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
         call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)

         call mpas_pool_get_array(statePool, 'normalVelocity', normalVel
         call mpas_pool_get_array(statePool, 'normalVelocity', normalVel
         call mpas_pool_get_array(statePool, 'layerThickness', layerThic
         call mpas_pool_get_array(statePool, 'layerThickness', layerThic

         call mpas_pool_get_dimension(diagnosticsPool, 'index_surfaceVel
         call mpas_pool_get_dimension(diagnosticsPool, 'index_surfaceVel
         call mpas_pool_get_dimension(diagnosticsPool, 'index_SSHGradien
         call mpas_pool_get_dimension(diagnosticsPool, 'index_SSHGradien

         call mpas_pool_get_array(diagnosticsPool, 'normalTransportVeloc
         call mpas_pool_get_array(diagnosticsPool, 'normalGMBolusVelocit
         call mpas_pool_get_array(diagnosticsPool, 'velocityX', velocity
         call mpas_pool_get_array(diagnosticsPool, 'velocityY', velocity
         call mpas_pool_get_array(diagnosticsPool, 'velocityZ', velocity
         call mpas_pool_get_array(diagnosticsPool, 'velocityZonal', velo
         call mpas_pool_get_array(diagnosticsPool, 'velocityMeridional',
         call mpas_pool_get_array(diagnosticsPool, 'gradSSH', gradSSH)
         call mpas_pool_get_array(diagnosticsPool, 'gradSSHX', gradSSHX)
         call mpas_pool_get_array(diagnosticsPool, 'gradSSHY', gradSSHY)
         call mpas_pool_get_array(diagnosticsPool, 'gradSSHZ', gradSSHZ)
         call mpas_pool_get_array(diagnosticsPool, 'gradSSHZonal', gradS
         call mpas_pool_get_array(diagnosticsPool, 'gradSSHMeridional', 
         call mpas_pool_get_array(diagnosticsPool, 'surfaceVelocity', su
         call mpas_pool_get_array(diagnosticsPool, 'SSHGradient', SSHGra


         if (config_prescribe_velocity) then
            !$omp do schedule(runtime)
            do iEdge = 1, nEdges
               normalVelocityNew(:, iEdge) = normalVelocityCur(:, iEdge)
            end do
            !$omp end do
         end if

         if (config_prescribe_thickness) then
            !$omp do schedule(runtime)
            do iCell = 1, nCells
               layerThicknessNew(:, iCell) = layerThicknessCur(:, iCell)
            end do
            !$omp end do
         end if

         call ocn_diagnostic_solve(dt, statePool, forcingPool, meshPool,
         call mpas_threading_barrier()

         ! Update the effective desnity in land ice if we're coupling to
         call ocn_effective_density_in_land_ice_update(meshPool, forcing

         ! -------------------------------------------------------------
         ! Accumulating various parameterizations of the transport veloc
         ! -------------------------------------------------------------
         !$omp do schedule(runtime)
         do iEdge = 1, nEdges
            normalTransportVelocity(:, iEdge) = normalVelocityNew(:, iEd
         end do
         !$omp end do
         call mpas_threading_barrier()

         ! Compute normalGMBolusVelocity and the tracer transport veloci
         if (config_use_standardGM) then
             call ocn_gm_compute_Bolus_velocity(diagnosticsPool, meshPoo
         end if
         call mpas_threading_barrier()

         if (config_use_standardGM) then
            !$omp do schedule(runtime)
            do iEdge = 1, nEdges
               normalTransportVelocity(:, iEdge) = normalTransportVeloci
            end do
            !$omp end do
         end if
         ! -------------------------------------------------------------
         ! End: Accumulating various parameterizations of the transport 
         ! -------------------------------------------------------------

         call mpas_reconstruct(meshPool,  normalVelocityNew, &
                          velocityX, velocityY, velocityZ,   &
                          velocityZonal, velocityMeridional, &
                          includeHalos = .true.)

         call mpas_reconstruct(meshPool, gradSSH,          &
                          gradSSHX, gradSSHY, gradSSHZ,    &
                          gradSSHZonal, gradSSHMeridional, &
                          includeHalos = .true.)
         call mpas_threading_barrier()

         !$omp do schedule(runtime)
         do iCell = 1, nCells
            surfaceVelocity(indexSurfaceVelocityZonal, iCell) = velocity
            surfaceVelocity(indexSurfaceVelocityMeridional, iCell) = vel

            SSHGradient(indexSSHGradientZonal, iCell) = gradSSHZonal(iCe
            SSHGradient(indexSSHGradientMeridional, iCell) = gradSSHMeri
         end do
         !$omp end do

         call ocn_time_average_coupled_accumulate(diagnosticsPool, state

         if (config_use_standardGM) then
            call ocn_reconstruct_gm_vectors(diagnosticsPool, meshPool)
         end if
         call mpas_threading_barrier()

         block => block % next
      end do

      if (trim(config_land_ice_flux_mode) == 'coupled') then
         call mpas_timer_start("RK4-effective density halo")
         call mpas_pool_get_subpool(domain % blocklist % structs, 'state
         call mpas_pool_get_field(statePool, 'effectiveDensityInLandIce'
         call mpas_dmpar_exch_halo_field(effectiveDensityField)
         call mpas_timer_stop("RK4-effective density halo")
      end if

      call mpas_timer_stop("RK4-cleaup phase")

      call mpas_threading_barrier()

      block => domain % blocklist
      do while(associated(block))
         call mpas_pool_get_subpool(block % structs, 'provis_state', pro

         call mpas_pool_destroy_pool(provisStatePool)

         call mpas_pool_remove_subpool(block % structs, 'provis_state')
         block => block % next
      end do
      call mpas_threading_barrier()

   end subroutine ocn_time_integrator_rk4!}}}

   subroutine ocn_time_integrator_rk4_compute_vel_tends(block, dt, rkWei
      type (block_type), intent(in) :: block
      real (kind=RKIND), intent(in) :: dt
      real (kind=RKIND), intent(in) :: rkWeight
      integer, intent(out) :: err

      type (mpas_pool_type), pointer :: meshPool, verticalMeshPool
      type (mpas_pool_type), pointer :: statePool, diagnosticsPool, forc
      type (mpas_pool_type), pointer :: scratchPool, tendPool, provisSta
      type (mpas_pool_type), pointer :: tracersPool

      real (kind=RKIND), dimension(:), pointer :: sshCur
      real (kind=RKIND), dimension(:, :), pointer :: layerThicknessCur, 
      real (kind=RKIND), dimension(:, :), pointer :: layerThicknessEdge,
      real (kind=RKIND), dimension(:, :), pointer :: normalTransportVelo
      real (kind=RKIND), dimension(:, :), pointer ::  normalVelocityProv

      logical, pointer :: config_filter_btr_mode

      err = 0

      call mpas_pool_get_config(block % configs, 'config_filter_btr_mode

      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'verticalMesh', vertic
      call mpas_pool_get_subpool(block % structs, 'state', statePool)
      call mpas_pool_get_subpool(block % structs, 'diagnostics', diagnos
      call mpas_pool_get_subpool(block % structs, 'forcing', forcingPool
      call mpas_pool_get_subpool(block % structs, 'scratch', scratchPool
      call mpas_pool_get_subpool(block % structs, 'tend', tendPool)
      call mpas_pool_get_subpool(block % structs, 'provis_state', provis

      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      call mpas_pool_get_array(statePool, 'ssh', sshCur, 1)
      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci

      call mpas_pool_get_array(diagnosticsPool, 'layerThicknessEdge', la
      call mpas_pool_get_array(diagnosticsPool, 'vertAleTransportTop', v
      call mpas_pool_get_array(diagnosticsPool, 'normalTransportVelocity

      call mpas_pool_get_array(provisStatePool, 'normalVelocity', normal
      call mpas_pool_get_array(provisStatePool, 'highFreqThickness', hig

      ! advection of u uses u, while advection of layerThickness and tra
      if (associated(highFreqThicknessProvis)) then
         call ocn_vert_transport_velocity_top(meshPool, verticalMeshPool
            layerThicknessCur,layerThicknessEdge, normalVelocityProvis, 
            sshCur, rkWeight, &
            vertAleTransportTop, err, highFreqThicknessProvis)
      else
         call ocn_vert_transport_velocity_top(meshPool, verticalMeshPool
            layerThicknessCur,layerThicknessEdge, normalVelocityProvis, 
            sshCur, rkWeight, &
            vertAleTransportTop, err)
      endif
      call mpas_threading_barrier()

      call ocn_tend_vel(tendPool, provisStatePool, forcingPool, diagnost
      call mpas_threading_barrier()

   end subroutine ocn_time_integrator_rk4_compute_vel_tends!}}}

   subroutine ocn_time_integrator_rk4_compute_thick_tends(block, dt, rkW
      type (block_type), intent(in) :: block
      real (kind=RKIND), intent(in) :: dt
      real (kind=RKIND), intent(in) :: rkWeight
      integer, intent(out) :: err

      type (mpas_pool_type), pointer :: meshPool, verticalMeshPool
      type (mpas_pool_type), pointer :: statePool, diagnosticsPool, forc
      type (mpas_pool_type), pointer :: scratchPool, tendPool, provisSta
      type (mpas_pool_type), pointer :: tracersPool

      real (kind=RKIND), dimension(:), pointer :: sshCur
      real (kind=RKIND), dimension(:, :), pointer :: layerThicknessCur, 
      real (kind=RKIND), dimension(:, :), pointer :: layerThicknessEdge,
      real (kind=RKIND), dimension(:, :), pointer :: normalTransportVelo
      real (kind=RKIND), dimension(:, :), pointer ::  normalVelocityProv

      logical, pointer :: config_filter_btr_mode

      err = 0

      call mpas_pool_get_config(block % configs, 'config_filter_btr_mode

      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'verticalMesh', vertic
      call mpas_pool_get_subpool(block % structs, 'state', statePool)
      call mpas_pool_get_subpool(block % structs, 'diagnostics', diagnos
      call mpas_pool_get_subpool(block % structs, 'forcing', forcingPool
      call mpas_pool_get_subpool(block % structs, 'scratch', scratchPool
      call mpas_pool_get_subpool(block % structs, 'tend', tendPool)
      call mpas_pool_get_subpool(block % structs, 'provis_state', provis

      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      call mpas_pool_get_array(statePool, 'ssh', sshCur, 1)
      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci

      call mpas_pool_get_array(diagnosticsPool, 'layerThicknessEdge', la
      call mpas_pool_get_array(diagnosticsPool, 'vertAleTransportTop', v
      call mpas_pool_get_array(diagnosticsPool, 'normalTransportVelocity

      call mpas_pool_get_array(provisStatePool, 'normalVelocity', normal
      call mpas_pool_get_array(provisStatePool, 'highFreqThickness', hig

      ! advection of u uses u, while advection of layerThickness and tra
      if (associated(highFreqThicknessProvis)) then
         call ocn_vert_transport_velocity_top(meshPool, verticalMeshPool
            layerThicknessCur, layerThicknessEdge, normalTransportVeloci
            sshCur, rkWeight, &
            vertAleTransportTop, err, highFreqThicknessProvis)
      else
         call ocn_vert_transport_velocity_top(meshPool, verticalMeshPool
            layerThicknessCur, layerThicknessEdge, normalTransportVeloci
            sshCur, rkWeight, &
            vertAleTransportTop, err)
      endif
      call mpas_threading_barrier()

      call ocn_tend_thick(tendPool, forcingPool, diagnosticsPool, meshPo

      call mpas_threading_barrier()

   end subroutine ocn_time_integrator_rk4_compute_thick_tends!}}}

   subroutine ocn_time_integrator_rk4_compute_tracer_tends(block, dt, rk
      type (block_type), intent(in) :: block
      real (kind=RKIND), intent(in) :: dt
      real (kind=RKIND), intent(in) :: rkWeight
      integer, intent(out) :: err

      type (mpas_pool_type), pointer :: meshPool, verticalMeshPool
      type (mpas_pool_type), pointer :: statePool, diagnosticsPool, forc
      type (mpas_pool_type), pointer :: scratchPool, tendPool, provisSta
      type (mpas_pool_type), pointer :: swForcingPool, tracersPool

      real (kind=RKIND), dimension(:), pointer :: sshCur
      real (kind=RKIND), dimension(:, :), pointer :: layerThicknessCur, 
      real (kind=RKIND), dimension(:, :), pointer :: layerThicknessEdge,
      real (kind=RKIND), dimension(:, :), pointer :: normalTransportVelo
      real (kind=RKIND), dimension(:, :), pointer ::  normalVelocityProv

      logical, pointer :: config_filter_btr_mode

      err = 0

      call mpas_pool_get_config(block % configs, 'config_filter_btr_mode

      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'verticalMesh', vertic
      call mpas_pool_get_subpool(block % structs, 'state', statePool)
      call mpas_pool_get_subpool(block % structs, 'diagnostics', diagnos
      call mpas_pool_get_subpool(block % structs, 'forcing', forcingPool
      call mpas_pool_get_subpool(block % structs, 'scratch', scratchPool
      call mpas_pool_get_subpool(block % structs, 'tend', tendPool)
      call mpas_pool_get_subpool(block % structs, 'provis_state', provis
      call mpas_pool_get_subpool(block % structs, 'shortwave', swForcing

      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      call mpas_pool_get_array(statePool, 'ssh', sshCur, 1)
      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci

      call mpas_pool_get_array(diagnosticsPool, 'layerThicknessEdge', la
      call mpas_pool_get_array(diagnosticsPool, 'vertAleTransportTop', v
      call mpas_pool_get_array(diagnosticsPool, 'normalTransportVelocity

      call mpas_pool_get_array(provisStatePool, 'normalVelocity', normal
      call mpas_pool_get_array(provisStatePool, 'highFreqThickness', hig

      ! advection of u uses u, while advection of layerThickness and tra
      if (associated(highFreqThicknessProvis)) then
         call ocn_vert_transport_velocity_top(meshPool, verticalMeshPool
            layerThicknessCur, layerThicknessEdge, normalTransportVeloci
            sshCur, rkWeight, &
            vertAleTransportTop, err, highFreqThicknessProvis)
      else
         call ocn_vert_transport_velocity_top(meshPool, verticalMeshPool
            layerThicknessCur, layerThicknessEdge, normalTransportVeloci
            sshCur, rkWeight, &
            vertAleTransportTop, err)
      endif
      call mpas_threading_barrier()

      if (config_filter_btr_mode) then
          call ocn_filter_btr_mode_tend_vel(tendPool, provisStatePool, d
      endif
      call mpas_threading_barrier()

      call ocn_tend_tracer(tendPool, provisStatePool, forcingPool, diagn
                           scratchPool, dt, activeTracersOnlyIn=.false.,
      call mpas_threading_barrier()

   end subroutine ocn_time_integrator_rk4_compute_tracer_tends!}}}

   subroutine ocn_time_integrator_rk4_compute_tends(block, dt, rkWeight,
      type (block_type), intent(in) :: block
      real (kind=RKIND), intent(in) :: dt
      real (kind=RKIND), intent(in) :: rkWeight
      integer, intent(out) :: err

      type (mpas_pool_type), pointer :: meshPool, verticalMeshPool
      type (mpas_pool_type), pointer :: statePool, diagnosticsPool, forc
      type (mpas_pool_type), pointer :: scratchPool, tendPool, provisSta
      type (mpas_pool_type), pointer :: swForcingPool, tracersPool

      real (kind=RKIND), dimension(:), pointer :: sshCur
      real (kind=RKIND), dimension(:, :), pointer :: layerThicknessCur, 
      real (kind=RKIND), dimension(:, :), pointer :: layerThicknessEdge,
      real (kind=RKIND), dimension(:, :), pointer :: normalTransportVelo
      real (kind=RKIND), dimension(:, :), pointer ::  normalVelocityProv

      logical, pointer :: config_filter_btr_mode

      err = 0

      call mpas_pool_get_config(block % configs, 'config_filter_btr_mode

      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'verticalMesh', vertic
      call mpas_pool_get_subpool(block % structs, 'state', statePool)
      call mpas_pool_get_subpool(block % structs, 'diagnostics', diagnos
      call mpas_pool_get_subpool(block % structs, 'forcing', forcingPool
      call mpas_pool_get_subpool(block % structs, 'scratch', scratchPool
      call mpas_pool_get_subpool(block % structs, 'tend', tendPool)
      call mpas_pool_get_subpool(block % structs, 'provis_state', provis
      call mpas_pool_get_subpool(block % structs, 'shortwave', swForcing

      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      call mpas_pool_get_array(statePool, 'ssh', sshCur, 1)
      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci

      call mpas_pool_get_array(diagnosticsPool, 'layerThicknessEdge', la
      call mpas_pool_get_array(diagnosticsPool, 'vertAleTransportTop', v
      call mpas_pool_get_array(diagnosticsPool, 'normalTransportVelocity

      call mpas_pool_get_array(provisStatePool, 'normalVelocity', normal
      call mpas_pool_get_array(provisStatePool, 'highFreqThickness', hig

      ! advection of u uses u, while advection of layerThickness and tra
      if (associated(highFreqThicknessProvis)) then
         call ocn_vert_transport_velocity_top(meshPool, verticalMeshPool
            layerThicknessCur,layerThicknessEdge, normalVelocityProvis, 
            sshCur, rkWeight, &
            vertAleTransportTop, err, highFreqThicknessProvis)
      else
         call ocn_vert_transport_velocity_top(meshPool, verticalMeshPool
            layerThicknessCur,layerThicknessEdge, normalVelocityProvis, 
            sshCur, rkWeight, &
            vertAleTransportTop, err)
      endif
      call mpas_threading_barrier()

      call ocn_tend_vel(tendPool, provisStatePool, forcingPool, diagnost
      call mpas_threading_barrier()

      if (associated(highFreqThicknessProvis)) then
         call ocn_vert_transport_velocity_top(meshPool, verticalMeshPool
            layerThicknessCur, layerThicknessEdge, normalTransportVeloci
            sshCur, rkWeight, &
            vertAleTransportTop, err, highFreqThicknessProvis)
      else
         call ocn_vert_transport_velocity_top(meshPool, verticalMeshPool
            layerThicknessCur, layerThicknessEdge, normalTransportVeloci
            sshCur, rkWeight, &
            vertAleTransportTop, err)
      endif
      call mpas_threading_barrier()

      call ocn_tend_thick(tendPool, forcingPool, diagnosticsPool, meshPo

      if (config_filter_btr_mode) then
          call ocn_filter_btr_mode_tend_vel(tendPool, provisStatePool, d
      endif
      call mpas_threading_barrier()

      call ocn_tend_tracer(tendPool, provisStatePool, forcingPool, diagn
                           scratchPool, dt, activeTracersOnlyIn=.false.,
      call mpas_threading_barrier()

   end subroutine ocn_time_integrator_rk4_compute_tends!}}}

   subroutine ocn_time_integrator_rk4_diagnostic_update(block, dt, rkWei
      type (block_type), intent(in) :: block
      real (kind=RKIND), intent(in) :: dt
      real (kind=RKIND), intent(in) :: rkWeight
      integer, intent(out) :: err

      logical, pointer :: config_prescribe_velocity, config_prescribe_th

      integer, pointer :: nCells, nEdges
      integer :: iCell, iEdge, k

      type (mpas_pool_type), pointer :: statePool, tendPool, meshPool, s
      type (mpas_pool_type), pointer :: diagnosticsPool, provisStatePool
      type (mpas_pool_type), pointer :: tracersPool, tracersTendPool, pr

      real (kind=RKIND), dimension(:, :), pointer :: normalVelocityCur, 
      real (kind=RKIND), dimension(:, :), pointer :: layerThicknessCur, 
      real (kind=RKIND), dimension(:, :), pointer :: lowFreqDivergenceCu
      real (kind=RKIND), dimension(:, :), pointer :: normalTransportVelo

      real (kind=RKIND), dimension(:, :, :), pointer :: tracersGroupCur,

      integer, dimension(:), pointer :: maxLevelCell, maxLevelEdgeTop

      logical, pointer :: config_use_tracerGroup
      type (mpas_pool_iterator_type) :: groupItr
      character (len=StrKIND) :: modifiedGroupName
      character (len=StrKIND) :: configName

      err = 0

      call mpas_pool_get_config(block % configs, 'config_prescribe_veloc
      call mpas_pool_get_config(block % configs, 'config_prescribe_thick
      call mpas_pool_get_config(block % configs, 'config_use_standardGM'

      call mpas_pool_get_dimension(block % dimensions, 'nCells', nCells)
      call mpas_pool_get_dimension(block % dimensions, 'nEdges', nEdges)

      call mpas_pool_get_subpool(block % structs, 'state', statePool)
      call mpas_pool_get_subpool(block % structs, 'tend', tendPool)
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'scratch', scratchPool
      call mpas_pool_get_subpool(block % structs, 'diagnostics', diagnos
      call mpas_pool_get_subpool(block % structs, 'provis_state', provis
      call mpas_pool_get_subpool(block % structs, 'forcing', forcingPool

      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
      call mpas_pool_get_subpool(tendPool, 'tracersTend', tracersTendPoo

      call mpas_pool_get_subpool(provisStatePool, 'tracers', provisTrace

      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci
      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      call mpas_pool_get_array(statePool, 'lowFreqDivergence', lowFreqDi

      call mpas_pool_get_array(provisStatePool, 'normalVelocity', normal
      call mpas_pool_get_array(provisStatePool, 'layerThickness', layerT
      call mpas_pool_get_array(provisStatePool, 'lowFreqDivergence', low

      call mpas_pool_get_array(tendPool, 'normalVelocity', normalVelocit
      call mpas_pool_get_array(tendPool, 'layerThickness', layerThicknes
      call mpas_pool_get_array(tendPool, 'lowFreqDivergence', lowFreqDiv

      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLevelEdge

      call mpas_pool_get_array(diagnosticsPool, 'normalTransportVelocity
      call mpas_pool_get_array(diagnosticsPool, 'normalGMBolusVelocity',

      call mpas_threading_barrier()

      !$omp do schedule(runtime) private(k)
      do iEdge = 1, nEdges
         do k = 1, maxLevelEdgeTop(iEdge)
            normalVelocityProvis(k, iEdge) = normalVelocityCur(k, iEdge)
                                           * normalVelocityTend(k, iEdge
         end do
      end do
      !$omp end do


      !$omp do schedule(runtime) private(k)
      do iCell = 1, nCells
         do k = 1, maxLevelCell(iCell)
            layerThicknessProvis(k, iCell) = layerThicknessCur(k, iCell)
                                           * layerThicknessTend(k, iCell
         end do
      end do
      !$omp end do

      call mpas_pool_begin_iteration(tracersPool)
      do while ( mpas_pool_get_next_member(tracersPool, groupItr) )
         if ( groupItr % memberType == MPAS_POOL_FIELD ) then
            configName = 'config_use_' // trim(groupItr % memberName)
            call mpas_pool_get_config(block % configs, configName, confi

            if ( config_use_tracerGroup ) then
               call mpas_pool_get_array(tracersPool, groupItr % memberNa
               call mpas_pool_get_array(provisTracersPool, groupItr % me

               modifiedGroupName = trim(groupItr % memberName) // 'Tend'
               call mpas_pool_get_array(tracersTendPool, modifiedGroupNa
               if ( associated(tracersGroupProvis) .and. associated(trac
                  !$omp do schedule(runtime) private(k)
                  do iCell = 1, nCells
                     do k = 1, maxLevelCell(iCell)
                        tracersGroupProvis(:, k, iCell) = ( layerThickne
                                                 + rkWeight * tracersGro
                                                   ) / layerThicknessPro
                     end do

                  end do
                  !$omp end do
               end if
            end if
         end if
      end do

      if (associated(lowFreqDivergenceCur)) then
         !$omp do schedule(runtime)
         do iCell = 1, nCells
            lowFreqDivergenceProvis(:, iCell) = lowFreqDivergenceCur(:, 
                                              * lowFreqDivergenceTend(:,
         end do
         !$omp end do
      end if

      if (config_prescribe_velocity) then
         !$omp do schedule(runtime)
         do iEdge = 1, nEdges
            normalVelocityProvis(:, iEdge) = normalVelocityCur(:, iEdge)
         end do
         !$omp end do
      end if

      if (config_prescribe_thickness) then
         !$omp do schedule(runtime)
         do iCell = 1, nCells
            layerThicknessProvis(:, iCell) = layerThicknessCur(:, iCell)
         end do
         !$omp end do
      end if
      call mpas_threading_barrier()

      call ocn_diagnostic_solve(dt, provisStatePool, forcingPool, meshPo
      call mpas_threading_barrier()

      ! ----------------------------------------------------------------
      ! Accumulating various parametrizations of the transport velocity
      ! ----------------------------------------------------------------
      !$omp do schedule(runtime)
      do iEdge = 1, nEdges
         normalTransportVelocity(:, iEdge) = normalVelocityProvis(:, iEd
      end do
      !$omp end do
      call mpas_threading_barrier()

      ! Compute normalGMBolusVelocity, relativeSlope and RediDiffVertCoe
      if (config_use_standardGM) then
         call ocn_gm_compute_Bolus_velocity(diagnosticsPool, meshPool, s
      end if
      call mpas_threading_barrier()

      if (config_use_standardGM) then
         !$omp do schedule(runtime)
         do iEdge = 1, nEdges
            normalTransportVelocity(:, iEdge) = normalTransportVelocity(
         end do
         !$omp end do
      end if
      call mpas_threading_barrier()
      ! ----------------------------------------------------------------
      ! End: Accumulating various parametrizations of the transport velo
      ! ----------------------------------------------------------------

   end subroutine ocn_time_integrator_rk4_diagnostic_update!}}}

   subroutine ocn_time_integrator_rk4_accumulate_update(block, rkWeight,
      type (block_type), intent(in) :: block
      real (kind=RKIND), intent(in) :: rkWeight
      integer, intent(out) :: err

      integer, pointer :: nCells, nEdges
      integer :: iCell, iEdge, k

      type (mpas_pool_type), pointer :: statePool, tendPool, meshPool
      type (mpas_pool_type), pointer :: tracersPool, tracersTendPool

      real (kind=RKIND), dimension(:, :), pointer :: normalVelocityNew, 
      real (kind=RKIND), dimension(:, :), pointer :: layerThicknessNew, 
      real (kind=RKIND), dimension(:, :), pointer :: highFreqThicknessNe
      real (kind=RKIND), dimension(:, :), pointer :: lowFreqDivergenceNe

      real (kind=RKIND), dimension(:, :, :), pointer :: tracersGroupNew,

      integer, dimension(:), pointer :: maxLevelCell

      logical, pointer :: config_use_tracerGroup
      type (mpas_pool_iterator_type) :: groupItr
      character (len=StrKIND) :: modifiedGroupName
      character (len=StrKIND) :: configName

      err = 0

      call mpas_pool_get_dimension(block % dimensions, 'nCells', nCells)
      call mpas_pool_get_dimension(block % dimensions, 'nEdges', nEdges)

      call mpas_pool_get_subpool(block % structs, 'state', statePool)
      call mpas_pool_get_subpool(block % structs, 'tend', tendPool)
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)

      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
      call mpas_pool_get_subpool(tendPool, 'tracersTend', tracersTendPoo

      !call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloc
      !call mpas_pool_get_array(statePool, 'layerThickness', layerThickn
      !call mpas_pool_get_array(statePool, 'highFreqThickness', highFreq
      !call mpas_pool_get_array(statePool, 'lowFreqDivergence', lowFreqD

      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci
      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      call mpas_pool_get_array(statePool, 'highFreqThickness', highFreqT
      call mpas_pool_get_array(statePool, 'lowFreqDivergence', lowFreqDi

      call mpas_pool_get_array(tendPool, 'normalVelocity', normalVelocit
      call mpas_pool_get_array(tendPool, 'layerThickness', layerThicknes

      call mpas_pool_get_array(tendPool, 'highFreqThickness', highFreqTh
      call mpas_pool_get_array(tendPool, 'lowFreqDivergence', lowFreqDiv

      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)

      !$omp do schedule(runtime) private(k)
      do iCell = 1, nCells
         do k = 1, maxLevelCell(iCell)
            layerThicknessNew(k, iCell) = layerThicknessNew(k, iCell) + 
         end do
      end do
      !$omp end do

      !$omp do schedule(runtime)
      do iEdge = 1, nEdges
         normalVelocityNew(:, iEdge) = normalVelocityNew(:, iEdge) + rkW
      end do
      !$omp end do

      call mpas_pool_begin_iteration(tracersPool)
      do while ( mpas_pool_get_next_member(tracersPool, groupItr) )
         if ( groupItr % memberType == MPAS_POOL_FIELD ) then
            configName = 'config_use_' // trim(groupItr % memberName)
            call mpas_pool_get_config(block % configs, configName, confi

            if ( config_use_tracerGroup ) then
               call mpas_pool_get_array(tracersPool, groupItr % memberNa

               modifiedGroupName = trim(groupItr % memberName) // 'Tend'
               call mpas_pool_get_array(tracersTendPool, modifiedGroupNa
               if ( associated(tracersGroupNew) .and. associated(tracers
                  !$omp do schedule(runtime) private(k)
                  do iCell = 1, nCells
                     do k = 1, maxLevelCell(iCell)
                        tracersGroupNew(:, k, iCell) = tracersGroupNew(:
                                                * tracersGroupTend(:, k,
                     end do
                  end do
                  !$omp end do
               end if
            end if
         end if
      end do

      if (associated(highFreqThicknessNew)) then
         !$omp do schedule(runtime)
         do iCell = 1, nCells
            highFreqThicknessNew(:, iCell) = highFreqThicknessNew(:, iCe
         end do
         !$omp end do
      end if

      if (associated(lowFreqDivergenceNew)) then
         !$omp do schedule(runtime)
         do iCell = 1, nCells
            lowFreqDivergenceNew(:, iCell) = lowFreqDivergenceNew(:, iCe
         end do
         !$omp end do
      end if

   end subroutine ocn_time_integrator_rk4_accumulate_update!}}}

   subroutine ocn_time_integrator_rk4_cleanup(block, dt, err)!{{{
      type (block_type), intent(in) :: block
      real (kind=RKIND), intent(in) :: dt
      integer, intent(out) :: err

      integer, pointer :: nCells, nEdges, indexTemperature, indexSalinit
      integer :: iCell, iEdge, k

      type (mpas_pool_type), pointer :: statePool, meshPool, forcingPool
      type (mpas_pool_type), pointer :: diagnosticsPool, scratchPool
      type (mpas_pool_type), pointer :: tracersPool

      real (kind=RKIND), dimension(:, :), pointer :: layerThicknessNew, 
      real (kind=RKIND), dimension(:, :), pointer :: normalTransportVelo
      real (kind=RKIND), dimension(:, :, :), pointer :: tracersGroupNew

      integer, dimension(:), pointer :: maxLevelCell

      logical, pointer :: config_use_tracerGroup
      type (mpas_pool_iterator_type) :: groupItr
      character (len=StrKIND) :: modifiedGroupName
      character (len=StrKIND) :: configName

      logical, pointer :: config_use_standardGM

      err = 0

      call mpas_pool_get_config(block % configs, 'config_use_standardGM'

      call mpas_pool_get_dimension(block % dimensions, 'nCells', nCells)
      call mpas_pool_get_dimension(block % dimensions, 'nEdges', nEdges)

      call mpas_pool_get_subpool(block % structs, 'state', statePool)
      call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
      call mpas_pool_get_subpool(block % structs, 'forcing', forcingPool
      call mpas_pool_get_subpool(block % structs, 'diagnostics', diagnos
      call mpas_pool_get_subpool(block % structs, 'scratch', scratchPool

      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci

      call mpas_pool_get_array(diagnosticsPool, 'normalTransportVelocity
      call mpas_pool_get_array(diagnosticsPool, 'normalGMBolusVelocity',

      call mpas_pool_get_dimension(tracersPool, 'index_temperature', ind
      call mpas_pool_get_dimension(tracersPool, 'index_salinity', indexS

      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)

      call mpas_pool_begin_iteration(tracersPool)
      do while ( mpas_pool_get_next_member(tracersPool, groupItr) )
         if ( groupItr % memberType == MPAS_POOL_FIELD ) then
            call mpas_pool_get_array(tracersPool, groupItr % memberName,
            if ( associated(tracersGroupNew) ) then
               !$omp do schedule(runtime) private(k)
               do iCell = 1, nCells
                 do k = 1, maxLevelCell(iCell)
                   tracersGroupNew(:, k, iCell) = tracersGroupNew(:, k, 
                 end do
               end do
               !$omp end do
            end if
         end if
      end do

      call ocn_diagnostic_solve(dt, statePool, forcingPool, meshPool, di
      call mpas_threading_barrier()

      call ocn_vmix_implicit(dt, meshPool, diagnosticsPool, statePool, f
      call mpas_threading_barrier()

   end subroutine ocn_time_integrator_rk4_cleanup!}}}

end module ocn_time_integration_rk4

! vim: foldmethod=marker
