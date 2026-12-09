! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_time_integration_split
!
!> \brief MPAS ocean split explicit time integration scheme
!> \author Mark Petersen, Doug Jacobsen, Todd Ringler
!> \date   September 2011
!> \details
!>  This module contains the routine for the split explicit
!>  time integration scheme
!
!-----------------------------------------------------------------------


module ocn_time_integration_split

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants
   use mpas_dmpar
   use mpas_vector_reconstruction
   use mpas_spline_interpolation
   use mpas_timer
   use mpas_threading
   use mpas_timekeeping
   use mpas_log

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

   public :: ocn_time_integrator_split, ocn_time_integration_split_init

   character (len=*), parameter :: subcycleGroupName = 'subcycleFields'
   character (len=*), parameter :: finalBtrGroupName = 'finalBtrFields'
   integer :: nBtrSubcycles

   contains

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_time_integration_split
!
!> \brief MPAS ocean split explicit time integration scheme
!> \author Mark Petersen, Doug Jacobsen, Todd Ringler
!> \date   September 2011
!> \details
!>  This routine integrates a master time step (dt) using a
!>  split explicit time integrator.
!
!-----------------------------------------------------------------------

    subroutine ocn_time_integrator_split(domain, dt)!{{{
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Advance model state forward in time by the specified time step usi
    !   Split_Explicit timestepping scheme
    !
    ! Input: domain - current model state in time level 1 (e.g., time_le
    !                 plus mesh meta-data
    ! Output: domain - upon exit, time level 2 (e.g., time_levs(2)%state
    !                  model state advanced forward in time by dt second
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      implicit none

      type (domain_type), intent(inout) :: domain
      real (kind=RKIND), intent(in) :: dt

      type (mpas_pool_type), pointer :: statePool
      type (mpas_pool_type), pointer :: tracersPool
      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: verticalMeshPool
      type (mpas_pool_type), pointer :: diagnosticsPool
      type (mpas_pool_type), pointer :: tendPool
      type (mpas_pool_type), pointer :: tracersTendPool
      type (mpas_pool_type), pointer :: forcingPool
      type (mpas_pool_type), pointer :: scratchPool
      type (mpas_pool_type), pointer :: swForcingPool

      type (dm_info) :: dminfo
      integer :: iCell, i,k,j, iEdge, cell1, cell2, split_explicit_step,
                 eoe, oldBtrSubcycleTime, newBtrSubcycleTime, uPerpTime,
                 stage1_tend_time
      integer, dimension(:), allocatable :: n_bcl_iter
      type (block_type), pointer :: block
      real (kind=RKIND) :: normalThicknessFluxSum, thicknessSum, flux, s
                 CoriolisTerm, normalVelocityCorrection, temp, temp_h, c
      integer :: useVelocityCorrection, err
      real (kind=RKIND), dimension(:,:), pointer :: &
                 vertViscTopOfEdge, vertDiffTopOfCell
      real (kind=RKIND), dimension(:,:,:), pointer :: tracersGroup
      real (kind=RKIND), dimension(:), allocatable:: uTemp
      real (kind=RKIND), dimension(:), pointer :: btrvel_temp
      type (field1DReal), pointer :: btrvel_tempField
      real (kind=RKIND), dimension(:,:), allocatable:: tracersTemp
      logical :: activeTracersOnly ! if true only compute tendencies for
      integer :: tsIter
      integer :: edgeHaloComputeCounter, cellHaloComputeCounter
      integer :: neededHalos

      ! Config options
      character (len=StrKIND), pointer :: config_time_integrator
      integer, pointer :: config_n_bcl_iter_mid, config_n_bcl_iter_beg, 
      integer, pointer :: config_n_ts_iter, config_btr_subcycle_loop_fac
      integer, pointer :: config_n_btr_cor_iter, config_num_halos
      logical, pointer :: config_use_standardGM

      logical, pointer :: config_use_freq_filtered_thickness, config_btr
      logical, pointer :: config_vel_correction, config_prescribe_veloci
      logical, pointer :: config_disable_thick_all_tend
      logical, pointer :: config_disable_vel_all_tend
      logical, pointer :: config_disable_tr_all_tend
      logical, pointer :: config_use_cvmix_kpp
      logical, pointer :: config_use_tracerGroup
      logical, pointer :: config_compute_active_tracer_budgets

      character (len=StrKIND), pointer :: config_land_ice_flux_mode

      real (kind=RKIND), pointer :: config_mom_del4, config_btr_gam1_vel
      real (kind=RKIND), pointer :: config_btr_gam3_velWt2

      ! Dimensions
      integer :: nCells, nEdges
      integer, pointer :: nCellsPtr, nEdgesPtr, nVertLevels, num_tracers
      integer, pointer :: indexTemperature, indexSalinity
      integer, pointer :: indexSurfaceVelocityZonal, indexSurfaceVelocit
      integer, pointer :: indexSSHGradientZonal, indexSSHGradientMeridio
      integer, dimension(:), pointer :: nCellsArray, nEdgesArray

      ! Mesh array pointers
      integer, dimension(:), pointer :: maxLevelCell, maxLevelEdgeTop, n
      integer, dimension(:,:), pointer :: cellsOnEdge, edgeMask, edgesOn
      integer, dimension(:,:), pointer :: edgesOnCell, edgeSignOnCell

      real (kind=RKIND), dimension(:), pointer :: dcEdge, fEdge, bottomD
      real (kind=RKIND), dimension(:), pointer :: dvEdge, areaCell
      real (kind=RKIND), dimension(:,:), pointer :: weightsOnEdge

      ! State Array Pointers
      real (kind=RKIND), dimension(:), pointer :: sshSubcycleCur, sshSub
      real (kind=RKIND), dimension(:), pointer :: normalBarotropicVeloci
      real (kind=RKIND), dimension(:), pointer :: sshCur, sshNew
      real (kind=RKIND), dimension(:), pointer :: normalBarotropicVeloci
      real (kind=RKIND), dimension(:,:), pointer :: normalBaroclinicVelo
      real (kind=RKIND), dimension(:,:), pointer :: normalVelocityCur, n
      real (kind=RKIND), dimension(:,:), pointer :: layerThicknessCur, l
      real (kind=RKIND), dimension(:,:), pointer :: highFreqThicknessCur
      real (kind=RKIND), dimension(:,:), pointer :: lowFreqDivergenceCur
      real (kind=RKIND), dimension(:,:,:), pointer :: tracersGroupCur, t

      ! Tend Array Pointers
      real (kind=RKIND), dimension(:), pointer :: sshTend
      real (kind=RKIND), dimension(:,:), pointer :: highFreqThicknessTen
      real (kind=RKIND), dimension(:,:), pointer :: lowFreqDivergenceTen
      real (kind=RKIND), dimension(:,:), pointer :: normalVelocityTend, 
      real (kind=RKIND), dimension(:,:,:), pointer :: tracersGroupTend, 

      ! Diagnostics Array Pointers
      real (kind=RKIND), dimension(:), pointer :: barotropicForcing, bar
      real (kind=RKIND), dimension(:,:), pointer :: layerThicknessEdge, 
      real (kind=RKIND), dimension(:,:), pointer :: vertAleTransportTop
      real (kind=RKIND), dimension(:,:), pointer :: velocityX, velocityY
      real (kind=RKIND), dimension(:,:), pointer :: velocityZonal, veloc
      real (kind=RKIND), dimension(:), pointer :: gradSSH
      real (kind=RKIND), dimension(:), pointer :: gradSSHX, gradSSHY, gr
      real (kind=RKIND), dimension(:), pointer :: gradSSHZonal, gradSSHM
      real (kind=RKIND), dimension(:,:), pointer :: surfaceVelocity, SSH

      ! Diagnostics Field Pointers
      type (field2DReal), pointer :: normalizedRelativeVorticityEdgeFiel
      type (field1DReal), pointer :: barotropicThicknessFluxField, bound
      ! tracer tendencies brought in here to normalize by new layer thic
      real (kind=RKIND), dimension(:,:,:), pointer :: &
        activeTracerHorizontalAdvectionTendency,      &
        activeTracerVerticalAdvectionTendency,        &
        activeTracerSurfaceFluxTendency,              &
        activeTracerNonLocalTendency

      real (kind=RKIND), dimension(:,:), pointer :: &
        temperatureShortWaveTendency
      ! State/Tend Field Pointers
      type (field1DReal), pointer :: normalBarotropicVelocitySubcycleFie
      type (field2DReal), pointer :: highFreqThicknessField, lowFreqDive
      type (field2DReal), pointer :: normalBaroclinicVelocityField, laye
      type (field2DReal), pointer :: normalVelocityField
      type (field3DReal), pointer :: tracersGroupField

      ! tracer iterators
      type (mpas_pool_iterator_type) :: groupItr
      character (len=StrKIND) :: modifiedGroupName
      character (len=StrKIND) :: configName
      integer :: threadNum

      integer :: temp_mask

      call mpas_timer_start("se timestep")

      call mpas_pool_get_config(domain % configs, 'config_n_bcl_iter_beg
      call mpas_pool_get_config(domain % configs, 'config_n_bcl_iter_mid
      call mpas_pool_get_config(domain % configs, 'config_n_bcl_iter_end
      call mpas_pool_get_config(domain % configs, 'config_n_ts_iter', co
      call mpas_pool_get_config(domain % configs, 'config_btr_subcycle_l
      call mpas_pool_get_config(domain % configs, 'config_btr_gam1_velWt
      call mpas_pool_get_config(domain % configs, 'config_btr_gam3_velWt
      call mpas_pool_get_config(domain % configs, 'config_btr_solve_SSH2
      call mpas_pool_get_config(domain % configs, 'config_n_btr_cor_iter
      call mpas_pool_get_config(domain % configs, 'config_btr_gam2_SSHWt
      call mpas_pool_get_config(domain % configs, 'config_filter_btr_mod

      call mpas_pool_get_config(domain % configs, 'config_mom_del4', con
      call mpas_pool_get_config(domain % configs, 'config_use_freq_filte
      call mpas_pool_get_config(domain % configs, 'config_time_integrato
      call mpas_pool_get_config(domain % configs, 'config_vel_correction
      call mpas_pool_get_config(domain % configs, 'config_disable_vel_al
      call mpas_pool_get_config(domain % configs, 'config_disable_thick_
      call mpas_pool_get_config(domain % configs, 'config_disable_tr_all

      call mpas_pool_get_config(domain % configs, 'config_prescribe_velo
      call mpas_pool_get_config(domain % configs, 'config_prescribe_thic

      call mpas_pool_get_config(domain % configs, 'config_prescribe_velo
      call mpas_pool_get_config(domain % configs, 'config_prescribe_thic

      call mpas_pool_get_config(domain % configs, 'config_use_standardGM
      call mpas_pool_get_config(domain % configs, 'config_use_cvmix_kpp'
      call mpas_pool_get_config(domain % configs, 'config_land_ice_flux_

      call mpas_pool_get_config(domain % configs, 'config_num_halos', co

      call mpas_pool_get_config(domain % configs, 'config_compute_active
      allocate(n_bcl_iter(config_n_ts_iter))

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !
      !  Prep variables before first iteration
      !
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      call mpas_timer_start("se prep")
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_dimension(block % dimensions, 'nCells', nCel
         call mpas_pool_get_dimension(block % dimensions, 'nEdges', nEdg
         call mpas_pool_get_dimension(block % dimensions, 'nCellsArray',
         call mpas_pool_get_dimension(block % dimensions, 'nEdgesArray',
         call mpas_pool_get_dimension(block % dimensions, 'nVertLevels',

         call mpas_pool_get_subpool(block % structs, 'state', statePool)
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'diagnostics', diag

         call mpas_pool_get_array(statePool, 'normalBaroclinicVelocity',
         call mpas_pool_get_array(statePool, 'normalBarotropicVelocity',
         call mpas_pool_get_array(statePool, 'normalVelocity', normalVel

         call mpas_pool_get_array(statePool, 'normalBaroclinicVelocity',
         call mpas_pool_get_array(statePool, 'normalBarotropicVelocity',
         call mpas_pool_get_array(statePool, 'normalVelocity', normalVel

         call mpas_pool_get_array(statePool, 'ssh', sshCur, 1)
         call mpas_pool_get_array(statePool, 'ssh', sshNew, 2)

         call mpas_pool_get_array(statePool, 'layerThickness', layerThic
         call mpas_pool_get_array(statePool, 'layerThickness', layerThic

         call mpas_pool_get_array(statePool, 'highFreqThickness', highFr
         call mpas_pool_get_array(statePool, 'highFreqThickness', highFr

         call mpas_pool_get_array(statePool, 'lowFreqDivergence', lowFre
         call mpas_pool_get_array(statePool, 'lowFreqDivergence', lowFre

         call mpas_pool_get_array(diagnosticsPool, 'vertAleTransportTop'

         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell
         call mpas_pool_get_dimension(tracersPool, 'index_salinity', ind

         nCells = nCellsPtr
         nEdges = nEdgesPtr

         ! Initialize * variables that are used to compute baroclinic te

         !$omp do schedule(runtime) private(k)
         do iEdge = 1, nEdges
            do k = 1, nVertLevels !maxLevelEdgeTop % array(iEdge)

               ! The baroclinic velocity needs be recomputed at the begi
               ! timestep because the implicit vertical mixing is conduc
               ! total u.  We keep normalBarotropicVelocity from the pre
               ! Note that normalBaroclinicVelocity may now include a ba
               ! weights layerThickness have changed.  That is OK, becau
               ! subtracts out the barotropic component from the barocli
               normalBaroclinicVelocityCur(k,iEdge) = normalVelocityCur(

               normalVelocityNew(k,iEdge) = normalVelocityCur(k,iEdge)

               normalBaroclinicVelocityNew(k,iEdge) = normalBaroclinicVe
            end do
         end do
         !$omp end do

         !$omp do schedule(runtime) private(k)
         do iCell = 1, nCells
            sshNew(iCell) = sshCur(iCell)
            do k = 1, maxLevelCell(iCell)
               layerThicknessNew(k,iCell) = layerThicknessCur(k,iCell)
               ! set vertAleTransportTop to zero for stage 1 velocity te
               vertAleTransportTop(k,iCell) = 0.0_RKIND
            end do
         end do
         !$omp end do

         call mpas_pool_begin_iteration(tracersPool)
         do while ( mpas_pool_get_next_member(tracersPool, groupItr))
            if ( groupItr % memberType == MPAS_POOL_FIELD ) then
               call mpas_pool_get_array(tracersPool, groupItr % memberNa
               call mpas_pool_get_array(tracersPool, groupItr % memberNa

               if ( associated(tracersGroupCur) .and. associated(tracers
                  !$omp do schedule(runtime) private(k)
                  do iCell = 1, nCells
                     do k = 1, maxLevelCell(iCell)
                        tracersGroupNew(:,k,iCell) = tracersGroupCur(:,k
                     end do
                  end do
                  !$omp end do
               end if
            end if
         end do


         if (associated(highFreqThicknessNew)) then
            !$omp do schedule(runtime)
            do iCell = 1, nCells
               highFreqThicknessNew(:, iCell) = highFreqThicknessCur(:, 
            end do
            !$omp end do
         end if

         if (associated(lowFreqDivergenceNew)) then
            !$omp do schedule(runtime)
            do iCell = 1, nCells
               lowFreqDivergenceNew(:, iCell) = lowFreqDivergenceCur(:, 
            end do
            !$omp end do
         endif

         block => block % next
      end do

      call mpas_timer_stop("se prep")
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! BEGIN large iteration loop
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      n_bcl_iter = config_n_bcl_iter_mid
      n_bcl_iter(1) = config_n_bcl_iter_beg
      n_bcl_iter(config_n_ts_iter) = config_n_bcl_iter_end

      do split_explicit_step = 1, config_n_ts_iter

         if (config_disable_thick_all_tend .and. config_disable_vel_all_
           exit ! don't compute in loop meant to update velocity, thickn
         end if

         call mpas_timer_start('se loop')

         stage1_tend_time = min(split_explicit_step,2)

         call mpas_pool_get_subpool(domain % blocklist % structs, 'diagn

         call mpas_threading_barrier()
         ! ---  update halos for diagnostic ocean boundayr layer depth
         if (config_use_cvmix_kpp) then
            call mpas_timer_start("se halo diag obd")
            call mpas_dmpar_field_halo_exch(domain, 'boundaryLayerDepth'
            call mpas_timer_stop("se halo diag obd")
         end if

         ! ---  update halos for diagnostic variables
         call mpas_timer_start("se halo diag")

         call mpas_dmpar_field_halo_exch(domain, 'normalizedRelativeVort
         if (config_mom_del4 > 0.0_RKIND) then
           call mpas_dmpar_field_halo_exch(domain, 'divergence')
           call mpas_dmpar_field_halo_exch(domain, 'relativeVorticity')
         end if
         call mpas_timer_stop("se halo diag")

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         !
         !  Stage 1: Baroclinic velocity (3D) prediction, explicit with 
         !
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         if (config_use_freq_filtered_thickness) then
            call mpas_timer_start("se freq-filtered-thick computations")

            block => domain % blocklist
            do while (associated(block))
               call mpas_pool_get_subpool(block % structs, 'tend', tendP
               call mpas_pool_get_subpool(tendPool, 'tracersTend', trace
               call mpas_pool_get_subpool(block % structs, 'state', stat
               call mpas_pool_get_subpool(statePool, 'tracers', tracersP
               call mpas_pool_get_subpool(block % structs, 'diagnostics'
               call mpas_pool_get_subpool(block % structs, 'mesh', meshP

               call ocn_tend_freq_filtered_thickness(tendPool, statePool
               block => block % next
            end do
            call mpas_timer_stop("se freq-filtered-thick computations")

            call mpas_threading_barrier()

            call mpas_timer_start("se freq-filtered-thick halo update")

            call mpas_dmpar_field_halo_exch(domain, 'tendHighFreqThickne
            call mpas_dmpar_field_halo_exch(domain, 'tendLowFreqDivergen

            call mpas_timer_stop("se freq-filtered-thick halo update")
            call mpas_threading_barrier()

            block => domain % blocklist
            do while (associated(block))
               call mpas_pool_get_dimension(block % dimensions, 'nCells'
               call mpas_pool_get_dimension(block % dimensions, 'nCellsA

               call mpas_pool_get_subpool(block % structs, 'mesh', meshP
               call mpas_pool_get_subpool(block % structs, 'state', stat
               call mpas_pool_get_subpool(statePool, 'tracers', tracersP
               call mpas_pool_get_subpool(block % structs, 'tend', tendP
               call mpas_pool_get_subpool(tendPool, 'tracersTend', trace

               call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLev

               call mpas_pool_get_array(statePool, 'highFreqThickness', 
               call mpas_pool_get_array(statePool, 'highFreqThickness', 

               call mpas_pool_get_array(tendPool, 'highFreqThickness', h

               nCells = nCellsPtr

               !$omp do schedule(runtime) private(k)
               do iCell = 1, nCells
                  do k = 1, maxLevelCell(iCell)
                     ! this is h^{hf}_{n+1}
                     highFreqThicknessNew(k,iCell) = highFreqThicknessCu
                  end do
               end do
               !$omp end do

               block => block % next
            end do

         endif

         ! compute velocity tendencies, T(u*,w*,p*)
         call mpas_timer_start("se bcl vel")

         call mpas_timer_start('se bcl vel tend')
         block => domain % blocklist
         do while (associated(block))
           call mpas_pool_get_subpool(block % structs, 'tend', tendPool)
           call mpas_pool_get_subpool(tendPool, 'tracersTend', tracersTe
           call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
           call mpas_pool_get_subpool(block % structs, 'verticalMesh', v
           call mpas_pool_get_subpool(block % structs, 'state', statePoo
           call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
           call mpas_pool_get_subpool(block % structs, 'diagnostics', di
           call mpas_pool_get_subpool(block % structs, 'scratch', scratc
           call mpas_pool_get_subpool(block % structs, 'forcing', forcin

           call mpas_pool_get_array(statePool, 'layerThickness', layerTh
           call mpas_pool_get_array(statePool, 'normalVelocity', normalV
           call mpas_pool_get_array(statePool, 'ssh', sshCur, 1)

           call mpas_pool_get_array(statePool, 'highFreqThickness', high

           call mpas_pool_get_array(diagnosticsPool, 'layerThicknessEdge

           call ocn_tend_vel(tendPool, statePool, forcingPool, diagnosti

           block => block % next
         end do
         call mpas_timer_stop('se bcl vel tend')

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! BEGIN baroclinic iterations on linear Coriolis term
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         do j=1,n_bcl_iter(split_explicit_step)

            ! Use this G coefficient to avoid an if statement within the
            if (trim(config_time_integrator) == 'unsplit_explicit') then
               split = 0
            elseif (trim(config_time_integrator) == 'split_explicit') th
               split = 1
            endif

            call mpas_timer_start('bcl iters on linear Coriolis')
            block => domain % blocklist
            do while (associated(block))
               call mpas_pool_get_dimension(block % dimensions, 'nEdges'
               call mpas_pool_get_dimension(block % dimensions, 'nEdgesA
               call mpas_pool_get_dimension(block % dimensions, 'nVertLe

               call mpas_pool_get_subpool(block % structs, 'state', stat
               call mpas_pool_get_subpool(statePool, 'tracers', tracersP
               call mpas_pool_get_subpool(block % structs, 'mesh', meshP
               call mpas_pool_get_subpool(block % structs, 'tend', tendP
               call mpas_pool_get_subpool(tendPool, 'tracersTend', trace
               call mpas_pool_get_subpool(block % structs, 'diagnostics'

               call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOn
               call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', max
               call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)

               call mpas_pool_get_array(statePool, 'normalVelocity', nor
               call mpas_pool_get_array(statePool, 'normalBaroclinicVelo
               call mpas_pool_get_array(statePool, 'normalBaroclinicVelo
               call mpas_pool_get_array(statePool, 'ssh', sshNew, 2)

               call mpas_pool_get_array(tendPool, 'normalVelocity', norm

               call mpas_pool_get_array(diagnosticsPool, 'layerThickness
               call mpas_pool_get_array(diagnosticsPool, 'barotropicForc

               ! Only need to loop over the 1 halo, since there is a hal
               nEdges = nEdgesArray( 1 )

               ! Put f*normalBaroclinicVelocity^{perp} in normalVelocity
               call ocn_fuperp(statePool, meshPool, 2)

               allocate(uTemp(nVertLevels))

               !$omp do schedule(runtime) private(cell1, cell2, k, norma
               do iEdge = 1, nEdges
                  cell1 = cellsOnEdge(1,iEdge)
                  cell2 = cellsOnEdge(2,iEdge)

                  uTemp = 0.0_RKIND  ! could put this after with uTemp(m
                  do k = 1, maxLevelEdgeTop(iEdge)

                     ! normalBaroclinicVelocityNew = normalBaroclinicVel
                     !                             + T(u*,w*,p*) + g*gra
                     ! Here uNew is a work variable containing -fEdge(iE
                      uTemp(k) = normalBaroclinicVelocityCur(k,iEdge) &
                         + dt * (normalVelocityTend(k,iEdge) &
                         + normalVelocityNew(k,iEdge) &  ! this is f*nor
                         + split * gravity * (  sshNew(cell2) - sshNew(c
                          / dcEdge(iEdge) )
                  enddo

                  ! thicknessSum is initialized outside the loop because
                  ! maxLevelEdgeTop=0, but I want to initialize thicknes
                  ! nonzero value to avoid a NaN.
                  normalThicknessFluxSum = layerThicknessEdge(1,iEdge) *
                  thicknessSum  = layerThicknessEdge(1,iEdge)

                  do k = 2, maxLevelEdgeTop(iEdge)
                     normalThicknessFluxSum = normalThicknessFluxSum + l
                     thicknessSum  =  thicknessSum + layerThicknessEdge(
                  enddo
                  barotropicForcing(iEdge) = split * normalThicknessFlux


                  do k = 1, maxLevelEdgeTop(iEdge)
                     ! These two steps are together here:
                     !{\bf u}'_{k,n+1} = {\bf u}'_{k,n} - \Delta t {\ove
                     !{\bf u}'_{k,n+1/2} = \frac{1}{2}\left({\bf u}^{'}_
                     ! so that normalBaroclinicVelocityNew is at time n+
                     normalBaroclinicVelocityNew(k,iEdge) = 0.5_RKIND*( 
                       normalBaroclinicVelocityCur(k,iEdge) + uTemp(k) -

                  enddo

               enddo ! iEdge
               !$omp end do

               deallocate(uTemp)

               block => block % next
            end do

            call mpas_threading_barrier()

            call mpas_timer_start("se halo normalBaroclinicVelocity")
            call mpas_dmpar_field_halo_exch(domain, 'normalBaroclinicVel
            call mpas_timer_stop("se halo normalBaroclinicVelocity")

            call mpas_timer_stop('bcl iters on linear Coriolis')

         end do  ! do j=1,config_n_bcl_iter

         call mpas_timer_start('se halo barotropicForcing')
         call mpas_dmpar_field_halo_exch(domain, 'barotropicForcing')
         call mpas_timer_stop('se halo barotropicForcing')

         call mpas_timer_stop("se bcl vel")
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         ! END baroclinic iterations on linear Coriolis term
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         !
         !  Stage 2: Barotropic velocity (2D) prediction, explicitly sub
         !
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         call mpas_timer_start("se btr vel")

         oldBtrSubcycleTime = 1
         newBtrSubcycleTime = 2

         if (trim(config_time_integrator) == 'unsplit_explicit') then

            call mpas_timer_start('btr vel ue')
            block => domain % blocklist
            do while (associated(block))
               call mpas_pool_get_dimension(block % dimensions, 'nEdges'
               call mpas_pool_get_dimension(block % dimensions, 'nEdgesA
               call mpas_pool_get_dimension(block % dimensions, 'nVertLe

               call mpas_pool_get_subpool(block % structs, 'state', stat
               call mpas_pool_get_subpool(statePool, 'tracers', tracersP
               call mpas_pool_get_subpool(block % structs, 'diagnostics'
               call mpas_pool_get_subpool(block % structs, 'mesh', meshP

               call mpas_pool_get_array(statePool, 'normalBarotropicVelo
               call mpas_pool_get_array(statePool, 'normalVelocity', nor
               call mpas_pool_get_array(statePool, 'normalBaroclinicVelo

               call mpas_pool_get_array(diagnosticsPool, 'normalTranspor
               call mpas_pool_get_array(diagnosticsPool, 'normalGMBolusV

               call mpas_pool_get_array(meshPool, 'edgeMask', edgeMask)

               nEdges = nEdgesPtr

               ! For Split_Explicit unsplit, simply set normalBarotropic
               ! uNew=normalBaroclinicVelocityNew

               !$omp do schedule(runtime) private(k)
               do iEdge = 1, nEdges
                  normalBarotropicVelocityNew(iEdge) = 0.0_RKIND
                  do k = 1, nVertLevels
                     normalVelocityNew(k, iEdge)  = normalBaroclinicVelo

                     ! normalTransportVelocity = normalBaroclinicVelocit
                     ! This is u used in advective terms for layerThickn
                     ! in tendency calls in stage 3.
                     normalTransportVelocity(k,iEdge) = edgeMask(k,iEdge
                           *( normalBaroclinicVelocityNew(k,iEdge) + nor

                  enddo
               end do  ! iEdge
               !$omp end do

               block => block % next
            end do  ! block
            call mpas_timer_stop('btr vel ue')

         elseif (trim(config_time_integrator) == 'split_explicit') then

            ! Initialize variables for barotropic subcycling
            call mpas_timer_start('btr vel se init')
            block => domain % blocklist
            do while (associated(block))
               call mpas_pool_get_dimension(block % dimensions, 'nCells'
               call mpas_pool_get_dimension(block % dimensions, 'nEdges'
               call mpas_pool_get_dimension(block % dimensions, 'nCellsA
               call mpas_pool_get_dimension(block % dimensions, 'nEdgesA

               call mpas_pool_get_subpool(block % structs, 'diagnostics'
               call mpas_pool_get_subpool(block % structs, 'state', stat
               call mpas_pool_get_subpool(statePool, 'tracers', tracersP

               call mpas_pool_get_array(diagnosticsPool, 'barotropicForc
               call mpas_pool_get_array(diagnosticsPool, 'barotropicThic

               call mpas_pool_get_array(statePool, 'ssh', sshCur, 1)
               call mpas_pool_get_array(statePool, 'sshSubcycle', sshSub
               call mpas_pool_get_array(statePool, 'normalBarotropicVelo
                                      oldBtrSubcycleTime)
               call mpas_pool_get_array(statePool, 'normalBarotropicVelo
               call mpas_pool_get_array(statePool, 'normalBarotropicVelo

               nCells = nCellsPtr
               nEdges = nEdgesPtr

               if (config_filter_btr_mode) then
                  !$omp do schedule(runtime)
                  do iEdge = 1, nEdges
                     barotropicForcing(iEdge) = 0.0_RKIND
                  end do
                  !$omp end do
               endif

               !$omp do schedule(runtime)
               do iCell = 1, nCells
                  ! sshSubcycleOld = sshOld
                  sshSubcycleCur(iCell) = sshCur(iCell)
               end do
               !$omp end do

               !$omp do schedule(runtime)
               do iEdge = 1, nEdges

                  ! normalBarotropicVelocitySubcycleOld = normalBarotrop
                  normalBarotropicVelocitySubcycleCur(iEdge) = normalBar

                  ! normalBarotropicVelocityNew = BtrOld  This is the fi
                  normalBarotropicVelocityNew(iEdge) = normalBarotropicV

                  ! barotropicThicknessFlux = 0
                  barotropicThicknessFlux(iEdge) = 0.0_RKIND
               end do
               !$omp end do

               block => block % next
            end do  ! block
            call mpas_timer_stop('btr vel se init')

            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! BEGIN Barotropic subcycle loop
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            ! Allocate subcycled scratch fields before starting subcycle
            call mpas_pool_get_subpool(domain % blocklist % structs, 'sc
            call mpas_pool_get_field(scratchPool, 'btrvel_temp', btrvel_
            call mpas_allocate_scratch_field(btrvel_tempField, .false.)

            cellHaloComputeCounter = 0
            edgeHaloComputeCounter = 0
            neededHalos = 1 + config_n_btr_cor_iter

            call mpas_threading_barrier()

            call mpas_timer_start('btr se subcycle loop')
            do j = 1, nBtrSubcycles * config_btr_subcycle_loop_factor
               if(cellHaloComputeCounter < neededHalos) then

                 call mpas_threading_barrier()
                 call mpas_timer_start('se halo subcycle')
                 call mpas_dmpar_exch_group_reuse_halo_exch(domain, subc
                 call mpas_threading_barrier()
                 call mpas_timer_stop('se halo subcycle')

                 cellHaloComputeCounter = config_num_halos     - mod( co
                 edgeHaloComputeCounter = config_num_halos + 1 - mod( co
                 call mpas_threading_barrier()
               end if

               !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
               ! Barotropic subcycle: VELOCITY PREDICTOR STEP
               !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
               if (config_btr_gam1_velWt1 > 1.0e-12_RKIND) then  ! only 
                  uPerpTime = oldBtrSubcycleTime

                  block => domain % blocklist
                  do while (associated(block))
                     call mpas_pool_get_dimension(block % dimensions, 'n
                     call mpas_pool_get_dimension(block % dimensions, 'n

                     call mpas_pool_get_subpool(block % structs, 'mesh',
                     call mpas_pool_get_subpool(block % structs, 'state'
                     call mpas_pool_get_subpool(statePool, 'tracers', tr
                     call mpas_pool_get_subpool(block % structs, 'diagno

                     call mpas_pool_get_array(meshPool, 'cellsOnEdge', c
                     call mpas_pool_get_array(meshPool, 'nEdgesOnEdge', 
                     call mpas_pool_get_array(meshPool, 'edgesOnEdge', e
                     call mpas_pool_get_array(meshPool, 'weightsOnEdge',
                     call mpas_pool_get_array(meshPool, 'fEdge', fEdge)
                     call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge
                     call mpas_pool_get_array(meshPool, 'edgeMask', edge

                     call mpas_pool_get_array(statePool, 'normalBarotrop
                                              uPerpTime)
                     call mpas_pool_get_array(statePool, 'normalBarotrop
                                              newBtrSubcycleTime)
                     call mpas_pool_get_array(statePool, 'sshSubcycle', 

                     call mpas_pool_get_array(diagnosticsPool, 'barotrop

                     nEdges = nEdgesPtr
                     nEdges = nEdgesArray( edgeHaloComputeCounter )

                     !$omp do schedule(runtime) private(cell1, cell2, Co
                     do iEdge = 1, nEdges

                        temp_mask = edgeMask(1, iEdge)

                          cell1 = cellsOnEdge(1,iEdge)
                          cell2 = cellsOnEdge(2,iEdge)

                          ! Compute the barotropic Coriolis term, -f*uPe
                          CoriolisTerm = 0.0_RKIND
                          do i = 1, nEdgesOnEdge(iEdge)
                             eoe = edgesOnEdge(i,iEdge)
                             CoriolisTerm = CoriolisTerm + weightsOnEdge
                                          * normalBarotropicVelocitySubc
                          end do

                          normalBarotropicVelocitySubcycleNew(iEdge) &
                            = temp_mask &
                            * (normalBarotropicVelocitySubcycleCur(iEdge
                            + dt / nBtrSubcycles * (CoriolisTerm - gravi
                            * (sshSubcycleCur(cell2) - sshSubcycleCur(ce
                            / dcEdge(iEdge) + barotropicForcing(iEdge)))

                     end do
                     !$omp end do

                     block => block % next
                  end do  ! block
              endif ! config_btr_gam1_velWt1>1.0e-12

              ! 1 Halo from edges is corrupted here, so reduce the edge 
              edgeHaloComputeCounter = edgeHaloComputeCounter - 1

              !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
              ! Barotropic subcycle: SSH PREDICTOR STEP
              !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
              block => domain % blocklist
              do while (associated(block))
                call mpas_pool_get_dimension(block % dimensions, 'nCells
                call mpas_pool_get_dimension(block % dimensions, 'nEdges
                call mpas_pool_get_dimension(block % dimensions, 'nCells
                call mpas_pool_get_dimension(block % dimensions, 'nEdges

                call mpas_pool_get_subpool(block % structs, 'tend', tend
                call mpas_pool_get_subpool(tendPool, 'tracersTend', trac
                call mpas_pool_get_subpool(block % structs, 'mesh', mesh
                call mpas_pool_get_subpool(block % structs, 'state', sta
                call mpas_pool_get_subpool(statePool, 'tracers', tracers
                call mpas_pool_get_subpool(block % structs, 'diagnostics

                call mpas_pool_get_array(tendPool, 'ssh', sshTend)

                call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdge
                call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesO
                call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsO
                call mpas_pool_get_array(meshPool, 'bottomDepth', bottom
                call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', ma
                call mpas_pool_get_array(meshPool, 'refBottomDepthTopOfC
                call mpas_pool_get_array(meshPool, 'edgeSignOnCell', edg
                call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
                call mpas_pool_get_array(meshPool, 'areaCell', areaCell)

                call mpas_pool_get_array(statePool, 'sshSubcycle', sshSu
                call mpas_pool_get_array(statePool, 'sshSubcycle', sshSu
                call mpas_pool_get_array(statePool, 'normalBarotropicVel
                                            oldBtrSubcycleTime)
                call mpas_pool_get_array(statePool, 'normalBarotropicVel
                                            newBtrSubcycleTime)

                call mpas_pool_get_array(diagnosticsPool, 'barotropicThi

                nCells = nCellsPtr
                nEdges = nEdgesPtr

                nCells = nCellsArray( cellHaloComputeCounter )
                nEdges = nEdgesArray( edgeHaloComputeCounter )

                ! config_btr_gam1_velWt1 sets the forward weighting of v
                ! config_btr_gam1_velWt1=  1     flux = normalBarotropic
                ! config_btr_gam1_velWt1=0.5     flux = 1/2*(normalBarot
                ! config_btr_gam1_velWt1=  0     flux = normalBarotropic

                !$omp do schedule(runtime) private(i, iEdge, cell1, cell
                do iCell = 1, nCells
                  sshTend(iCell) = 0.0_RKIND
                  do i = 1, nEdgesOnCell(iCell)
                    iEdge = edgesOnCell(i, iCell)

                    cell1 = cellsOnEdge(1, iEdge)
                    cell2 = cellsOnEdge(2, iEdge)

                    sshEdge = 0.5_RKIND * (sshSubcycleCur(cell1) + sshSu

                   ! method 0: orig, works only without pbc:
                   !thicknessSum = sshEdge + refBottomDepthTopOfCell(max

                   ! method 1, matches method 0 without pbcs, works with
                   thicknessSum = sshEdge + min(bottomDepth(cell1), bott

                   ! method 2: may be better than method 1.
                   ! Take average  of full thickness at two neighboring 
                   !thicknessSum = sshEdge + 0.5 *( bottomDepth(cell1) +


                    flux = ((1.0-config_btr_gam1_velWt1) * normalBarotro
                           + config_btr_gam1_velWt1 * normalBarotropicVe
                           * thicknessSum

                    sshTend(iCell) = sshTend(iCell) + edgeSignOncell(i, 

                  end do

                  ! SSHnew = SSHold + dt/J*(-div(Flux))
                  sshSubcycleNew(iCell) = sshSubcycleCur(iCell) &
                                          + dt / nBtrSubcycles * sshTend
                end do
                !$omp end do

                !! asarje: changed to avoid redundant computations when 

                if (config_btr_solve_SSH2) then

                  ! If config_btr_solve_SSH2=.true.,
                  ! then do NOT accumulate barotropicThicknessFlux in th
                  ! section, because it will be accumulated in the SSH c
                  barotropicThicknessFlux_coeff = 0.0_RKIND

                  ! othing else to do

                else

                  ! otherwise, DO accumulate barotropicThicknessFlux in 
                  barotropicThicknessFlux_coeff = 1.0_RKIND

                  !$omp do schedule(runtime)
                  do iEdge = 1, nEdges
                     cell1 = cellsOnEdge(1,iEdge)
                     cell2 = cellsOnEdge(2,iEdge)

                     sshEdge = 0.5_RKIND * (sshSubcycleCur(cell1) + sshS

                     ! method 1, matches method 0 without pbcs, works wi
                     thicknessSum = sshEdge + min(bottomDepth(cell1), bo

                     flux = ((1.0-config_btr_gam1_velWt1) * normalBarotr
                            + config_btr_gam1_velWt1 * normalBarotropicV
                            * thicknessSum

                     barotropicThicknessFlux(iEdge) = barotropicThicknes
                  end do
                  !$omp end do

                endif

                block => block % next
              end do  ! block

              ! 1 cell halo layer is now corrupted, so remove one from c
              cellHaloComputeCounter = cellHaloComputeCounter - 1

              !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
              ! Barotropic subcycle: VELOCITY CORRECTOR STEP
              !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

              ! 1 edge halo is already corrupted from the predictor step
              do BtrCorIter = 1, config_n_btr_cor_iter
                uPerpTime = newBtrSubcycleTime

                block => domain % blocklist
                do while (associated(block))
                   call mpas_pool_get_dimension(block % dimensions, 'nEd
                   call mpas_pool_get_dimension(block % dimensions, 'nEd

                   call mpas_pool_get_subpool(block % structs, 'state', 
                   call mpas_pool_get_subpool(statePool, 'tracers', trac
                   call mpas_pool_get_subpool(block % structs, 'mesh', m
                   call mpas_pool_get_subpool(block % structs, 'diagnost
                   call mpas_pool_get_subpool(block % structs, 'scratch'

                   call mpas_pool_get_array(statePool, 'normalBarotropic
                                            oldBtrSubcycleTime)
                   call mpas_pool_get_array(statePool, 'normalBarotropic
                                            newBtrSubcycleTime)
                   call mpas_pool_get_array(statePool, 'sshSubcycle', ss
                   call mpas_pool_get_array(statePool, 'sshSubcycle', ss

                   call mpas_pool_get_array(meshPool, 'cellsOnEdge', cel
                   call mpas_pool_get_array(meshPool, 'nEdgesOnEdge', nE
                   call mpas_pool_get_array(meshPool, 'edgesOnEdge', edg
                   call mpas_pool_get_array(meshPool, 'weightsOnEdge', w
                   call mpas_pool_get_array(meshPool, 'fEdge', fEdge)
                   call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
                   call mpas_pool_get_array(meshPool, 'edgeMask', edgeMa

                   call mpas_pool_get_array(diagnosticsPool, 'barotropic

                   call mpas_pool_get_field(scratchPool, 'btrvel_temp', 
                   btrvel_temp => btrvel_tempField % array

                   ! Need to initialize btr_vel_temp over the one more h
                   nEdges = nEdgesPtr

                   nEdges = nEdgesArray( min(edgeHaloComputeCounter + 1,

                   !$omp do schedule(runtime)
                   do iEdge = 1, nEdges+1
                      btrvel_temp(iEdge) = normalBarotropicVelocitySubcy
                   end do
                   !$omp end do

                   nEdges = nEdgesArray( edgeHaloComputeCounter )

                   !$omp do schedule(runtime) private(cell1, cell2, eoe,
                   do iEdge = 1, nEdges

                     ! asarje: added to avoid redundant computations bas
                     temp_mask = edgeMask(1,iEdge)

                       cell1 = cellsOnEdge(1,iEdge)
                       cell2 = cellsOnEdge(2,iEdge)

                       ! Compute the barotropic Coriolis term, -f*uPerp
                       CoriolisTerm = 0.0_RKIND
                       do i = 1, nEdgesOnEdge(iEdge)
                         eoe = edgesOnEdge(i,iEdge)
                         CoriolisTerm = CoriolisTerm &
                                        + weightsOnEdge(i,iEdge) * btrve
                       end do

                       ! In this final solve for velocity, SSH is a line
                       ! combination of SSHold and SSHnew.
                       sshCell1 = (1 - config_btr_gam2_SSHWt1) * sshSubc
                                  + config_btr_gam2_SSHWt1 * sshSubcycle
                       sshCell2 = (1 - config_btr_gam2_SSHWt1) * sshSubc
                                  + config_btr_gam2_SSHWt1 * sshSubcycle

                       ! normalBarotropicVelocityNew = normalBarotropicV
                       !                             - g*grad(SSH) + G)
                       normalBarotropicVelocitySubcycleNew(iEdge) = temp
                            * (normalBarotropicVelocitySubcycleCur(iEdge
                            + dt / nBtrSubcycles &
                            * (CoriolisTerm - gravity * (sshCell2 - sshC
                            + barotropicForcing(iEdge)))

                   end do
                   !$omp end do

                   block => block % next
                end do  ! block

                edgeHaloComputeCounter = edgeHaloComputeCounter - 1
                if ( BtrCorIter >= 1 .or. config_btr_solve_SSH2 .eqv. .f
                  cellHaloComputeCounter = cellHaloComputeCounter - 1
                end if

              end do !do BtrCorIter=1,config_n_btr_cor_iter

              !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
              ! Barotropic subcycle: SSH CORRECTOR STEP
              !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
              if (config_btr_solve_SSH2) then

                block => domain % blocklist
                do while (associated(block))
                   call mpas_pool_get_dimension(block % dimensions, 'nCe
                   call mpas_pool_get_dimension(block % dimensions, 'nEd
                   call mpas_pool_get_dimension(block % dimensions, 'nCe
                   call mpas_pool_get_dimension(block % dimensions, 'nEd

                   call mpas_pool_get_subpool(block % structs, 'tend', t
                   call mpas_pool_get_subpool(tendPool, 'tracersTend', t
                   call mpas_pool_get_subpool(block % structs, 'mesh', m
                   call mpas_pool_get_subpool(block % structs, 'state', 
                   call mpas_pool_get_subpool(statePool, 'tracers', trac
                   call mpas_pool_get_subpool(block % structs, 'diagnost

                   call mpas_pool_get_array(tendPool, 'ssh', sshTend)

                   call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nE
                   call mpas_pool_get_array(meshPool, 'edgesOnCell', edg
                   call mpas_pool_get_array(meshPool, 'cellsOnEdge', cel
                   call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop',
                   call mpas_pool_get_array(meshPool, 'refBottomDepthTop
                   call mpas_pool_get_array(meshPool, 'bottomDepth', bot
                   call mpas_pool_get_array(meshPool, 'edgeSignOnCell', 
                   call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)

                   call mpas_pool_get_array(statePool, 'sshSubcycle', ss
                   call mpas_pool_get_array(statePool, 'sshSubcycle', ss
                   call mpas_pool_get_array(statePool, 'normalBarotropic
                                            oldBtrSubcycleTime)
                   call mpas_pool_get_array(statePool, 'normalBarotropic
                                            newBtrSubcycleTime)

                   call mpas_pool_get_array(diagnosticsPool, 'barotropic

                   nCells = nCellsPtr
                   nEdges = nEdgesPtr

                   nCells = nCellsArray( cellHaloComputeCounter )
                   nEdges = nEdgesArray( edgeHaloComputeCounter )

                   ! config_btr_gam3_velWt2 sets the forward weighting o
                   ! config_btr_gam3_velWt2=  1     flux = normalBarotro
                   ! config_btr_gam3_velWt2=0.5     flux = 1/2*(normalBa
                   ! config_btr_gam3_velWt2=  0     flux = normalBarotro

                   !$omp do schedule(runtime) private(i, iEdge, cell1, c
                   do iCell = 1, nCells
                     sshTend(iCell) = 0.0_RKIND
                     do i = 1, nEdgesOnCell(iCell)
                       iEdge = edgesOnCell(i, iCell)

                       cell1 = cellsOnEdge(1,iEdge)
                       cell2 = cellsOnEdge(2,iEdge)

                       ! SSH is a linear combination of SSHold and SSHne
                       sshCell1 = (1-config_btr_gam2_SSHWt1)* sshSubcycl
                                 +   config_btr_gam2_SSHWt1 * sshSubcycl
                       sshCell2 = (1-config_btr_gam2_SSHWt1)* sshSubcycl
                                 +   config_btr_gam2_SSHWt1 * sshSubcycl

                       sshEdge = 0.5_RKIND * (sshCell1 + sshCell2)

                      ! method 0: orig, works only without pbc:
                      !thicknessSum = sshEdge + refBottomDepthTopOfCell(

                      ! method 1, matches method 0 without pbcs, works w
                      thicknessSum = sshEdge + min(bottomDepth(cell1), b

                      ! method 2: may be better than method 1.
                      ! take average  of full thickness at two neighbori
                      !thicknessSum = sshEdge + 0.5 *( bottomDepth(cell1

                       flux = ((1.0-config_btr_gam3_velWt2) * normalBaro
                              + config_btr_gam3_velWt2 * normalBarotropi
                              * thicknessSum

                       sshTend(iCell) = sshTend(iCell) + edgeSignOnCell(
                              * dvEdge(iEdge)

                     end do

                     ! SSHnew = SSHold + dt/J*(-div(Flux))
                     sshSubcycleNew(iCell) = sshSubcycleCur(iCell) &
                          + dt / nBtrSubcycles * sshTend(iCell) / areaCe
                   end do
                   !$omp end do

                   !$omp do schedule(runtime) private(cell1, cell2, sshC
                   do iEdge = 1, nEdges
                      cell1 = cellsOnEdge(1,iEdge)
                      cell2 = cellsOnEdge(2,iEdge)

                      ! SSH is a linear combination of SSHold and SSHnew
                      sshCell1 = (1-config_btr_gam2_SSHWt1)* sshSubcycle
                      sshCell2 = (1-config_btr_gam2_SSHWt1)* sshSubcycle
                      sshEdge = 0.5_RKIND * (sshCell1 + sshCell2)

                      ! method 0: orig, works only without pbc:
                      !thicknessSum = sshEdge + refBottomDepthTopOfCell(

                      ! method 1, matches method 0 without pbcs, works w
                      thicknessSum = sshEdge + min(bottomDepth(cell1), b

                      ! method 2, better, I think.
                      ! take average  of full thickness at two neighbori
                      !thicknessSum = sshEdge + 0.5 *( bottomDepth(cell1

                      flux = ((1.0-config_btr_gam3_velWt2) * normalBarot
                             + config_btr_gam3_velWt2 * normalBarotropic
                             * thicknessSum

                      barotropicThicknessFlux(iEdge) = barotropicThickne
                   end do
                   !$omp end do

                   block => block % next
                end do  ! block
                edgeHaloComputeCounter = config_num_halos + 1
               endif ! config_btr_solve_SSH2

               !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
               ! Barotropic subcycle: Accumulate running sums, advance t
               !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

               block => domain % blocklist
               do while (associated(block))
                  call mpas_pool_get_dimension(block % dimensions, 'nEdg
                  call mpas_pool_get_dimension(block % dimensions, 'nEdg

                  call mpas_pool_get_subpool(block % structs, 'state', s
                  call mpas_pool_get_subpool(statePool, 'tracers', trace

                  call mpas_pool_get_array(statePool, 'normalBarotropicV
                  call mpas_pool_get_array(statePool, 'normalBarotropicV
                                           newBtrSubcycleTime)

                  ! normalBarotropicVelocityNew = normalBarotropicVeloci
                  ! This accumulates the sum.
                  ! If the Barotropic Coriolis iteration is limited to o
                  ! be merged with the above code.

                  nEdges = nEdgesPtr

                  !$omp do schedule(runtime)
                  do iEdge = 1, nEdges
                       normalBarotropicVelocityNew(iEdge) = normalBarotr
                                                          + normalBarotr
                  end do  ! iEdge
                  !$omp end do

                  block => block % next
               end do  ! block

               ! advance time pointers
               oldBtrSubcycleTime = mod(oldBtrSubcycleTime,2)+1
               newBtrSubcycleTime = mod(newBtrSubcycleTime,2)+1

            end do ! j=1,nBtrSubcycles
            call mpas_timer_stop('btr se subcycle loop')

            call mpas_threading_barrier()
            call mpas_pool_get_subpool(domain % blocklist % structs, 'sc
            call mpas_pool_get_field(scratchPool, 'btrvel_temp', btrvel_
            call mpas_deallocate_scratch_field(btrvel_tempField, .false.
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! END Barotropic subcycle loop
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            ! Normalize Barotropic subcycle sums: ssh, normalBarotropicV
            call mpas_timer_start('btr se norm')
            block => domain % blocklist
            do while (associated(block))
               call mpas_pool_get_dimension(block % dimensions, 'nEdges'
               call mpas_pool_get_dimension(block % dimensions, 'nEdgesA

               call mpas_pool_get_subpool(block % structs, 'state', stat
               call mpas_pool_get_subpool(statePool, 'tracers', tracersP
               call mpas_pool_get_subpool(block % structs, 'diagnostics'

               call mpas_pool_get_array(statePool, 'normalBarotropicVelo

               call mpas_pool_get_array(diagnosticsPool, 'barotropicThic

               nEdges = nEdgesPtr

               nEdges = nEdgesArray(1)

               !$omp do schedule(runtime)
               do iEdge = 1, nEdges
                  barotropicThicknessFlux(iEdge) = barotropicThicknessFl
                      / (nBtrSubcycles * config_btr_subcycle_loop_factor

                  normalBarotropicVelocityNew(iEdge) = normalBarotropicV
                     / (nBtrSubcycles * config_btr_subcycle_loop_factor 
               end do
               !$omp end do

               block => block % next
            end do  ! block
            call mpas_timer_stop('btr se norm')

            call mpas_threading_barrier()

            ! boundary update on F
            call mpas_timer_start("se halo F and btr vel")
            call mpas_dmpar_exch_group_create(domain, finalBtrGroupName)

            call mpas_dmpar_exch_group_add_field(domain, finalBtrGroupNa
            call mpas_dmpar_exch_group_add_field(domain, finalBtrGroupNa

            call mpas_threading_barrier()
            call mpas_dmpar_exch_group_full_halo_exch(domain, finalBtrGr

            call mpas_dmpar_exch_group_destroy(domain, finalBtrGroupName
            call mpas_timer_stop("se halo F and btr vel")

            call mpas_threading_barrier()

            ! Check that you can compute SSH using the total sum or the 
            ! over the barotropic subcycles.
            ! efficiency: This next block of code is really a check for 
            ! be removed later.
            call mpas_timer_start('btr se ssh verif')
            block => domain % blocklist
            do while (associated(block))
               call mpas_pool_get_dimension(block % dimensions, 'nEdges'
               call mpas_pool_get_dimension(block % dimensions, 'nEdgesA
               call mpas_pool_get_dimension(block % dimensions, 'nVertLe

               call mpas_pool_get_subpool(block % structs, 'state', stat
               call mpas_pool_get_subpool(statePool, 'tracers', tracersP
               call mpas_pool_get_subpool(block % structs, 'diagnostics'
               call mpas_pool_get_subpool(block % structs, 'mesh', meshP

               call mpas_pool_get_array(statePool, 'normalBarotropicVelo
               call mpas_pool_get_array(statePool, 'normalBaroclinicVelo

               call mpas_pool_get_array(diagnosticsPool, 'normalTranspor
               call mpas_pool_get_array(diagnosticsPool, 'normalGMBolusV
               call mpas_pool_get_array(diagnosticsPool, 'layerThickness
               call mpas_pool_get_array(diagnosticsPool, 'barotropicThic

               call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', max
               call mpas_pool_get_array(meshPool, 'edgeMask', edgeMask)

               nEdges = nEdgesPtr

               nEdges = nEdgesArray( config_num_halos )

               allocate(uTemp(nVertLevels))

               ! Correction velocity    normalVelocityCorrection = (Flux
               ! or, for the full latex version:
               !{\bf u}^{corr} = \left( {\overline {\bf F}}
               !  - \sum_{k=1}^{N^{edge}} h_{k,*}^{edge}  {\bf u}_k^{avg
               ! \left/ \sum_{k=1}^{N^{edge}} h_{k,*}^{edge}   \right.

               if (config_vel_correction) then
                  useVelocityCorrection = 1
               else
                  useVelocityCorrection = 0
               endif

               !$omp do schedule(runtime) private(k, normalThicknessFlux
               do iEdge = 1, nEdges

                  ! velocity for normalVelocityCorrectionection is norma
                  uTemp(:) = normalBarotropicVelocityNew(iEdge) + normal
                           + normalGMBolusVelocity(:,iEdge)

                  ! thicknessSum is initialized outside the loop because
                  ! maxLevelEdgeTop=0, but I want to initialize thicknes
                  ! nonzero value to avoid a NaN.
                  normalThicknessFluxSum = layerThicknessEdge(1,iEdge) *
                  thicknessSum  = layerThicknessEdge(1,iEdge)

                  do k = 2, maxLevelEdgeTop(iEdge)
                     normalThicknessFluxSum = normalThicknessFluxSum + l
                     thicknessSum  =  thicknessSum + layerThicknessEdge(
                  enddo

                  normalVelocityCorrection = useVelocityCorrection * (( 
                                           / thicknessSum)

                  do k = 1, nVertLevels

                     ! normalTransportVelocity = normalBarotropicVelocit
                     !                         + normalVelocityCorrectio
                     ! This is u used in advective terms for layerThickn
                     ! in tendency calls in stage 3.
!mrp note: in QC version, there is an if (config_use_standardGM) on addi
! I think it is not needed because normalGMBolusVelocity=0 when GM not o
                     normalTransportVelocity(k,iEdge) &
                           = edgeMask(k,iEdge) &
                           *( normalBarotropicVelocityNew(iEdge) + norma
                           + normalGMBolusVelocity(k,iEdge) + normalVelo
                  enddo

               end do ! iEdge
               !$omp end do

               deallocate(uTemp)

               block => block % next
            end do  ! block
            call mpas_timer_stop('btr se ssh verif')

         endif ! split_explicit

         call mpas_timer_stop("se btr vel")

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         !
         !  Stage 3: Tracer, density, pressure, vertical velocity predic
         !
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         ! only compute tendencies for active tracers on last large iter
         if (split_explicit_step < config_n_ts_iter) then
            activeTracersOnly = .true.
         else
            activeTracersOnly = .false.
         endif

         ! Thickness tendency computations and thickness halo updates ar
         ! tendency computations to allow monotonic advection.
         call mpas_timer_start('se thick tend')
         block => domain % blocklist
         do while (associated(block))
            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool
            call mpas_pool_get_subpool(block % structs, 'verticalMesh', 
            call mpas_pool_get_subpool(block % structs, 'state', statePo
            call mpas_pool_get_subpool(statePool, 'tracers', tracersPool
            call mpas_pool_get_subpool(block % structs, 'diagnostics', d
            call mpas_pool_get_subpool(block % structs, 'tend', tendPool
            call mpas_pool_get_subpool(block % structs, 'scratch', scrat
            call mpas_pool_get_subpool(tendPool, 'tracersTend', tracersT
            call mpas_pool_get_subpool(block % structs, 'forcing', forci

            call mpas_pool_get_array(statePool, 'layerThickness', layerT
            call mpas_pool_get_array(statePool, 'ssh', sshCur, 1)
            call mpas_pool_get_array(statePool, 'highFreqThickness', hig

            call mpas_pool_get_array(diagnosticsPool, 'layerThicknessEdg
            call mpas_pool_get_array(diagnosticsPool, 'normalTransportVe
            call mpas_pool_get_array(diagnosticsPool, 'vertAleTransportT

            ! compute vertAleTransportTop.  Use normalTransportVelocity 
            ! Use time level 1 values of layerThickness and layerThickne
            ! layerThickness has not yet been computed for time level 2.
            call mpas_timer_start('thick vert trans vel top')
            if (associated(highFreqThicknessNew)) then
               call ocn_vert_transport_velocity_top(meshPool, verticalMe
                 layerThicknessCur, layerThicknessEdge, normalTransportV
                 sshCur, dt, vertAleTransportTop, err, highFreqThickness
            else
               call ocn_vert_transport_velocity_top(meshPool, verticalMe
                 layerThicknessCur, layerThicknessEdge, normalTransportV
                 sshCur, dt, vertAleTransportTop, err)
            endif
            call mpas_timer_stop('thick vert trans vel top')

            call ocn_tend_thick(tendPool, forcingPool, diagnosticsPool, 

            block => block % next
         end do
         call mpas_timer_stop('se thick tend')

         call mpas_threading_barrier()

         ! update halo for thickness tendencies
         call mpas_timer_start("se halo thickness")

         call mpas_dmpar_field_halo_exch(domain, 'tendLayerThickness')

         call mpas_timer_stop("se halo thickness")

         call mpas_threading_barrier()

         call mpas_timer_start('se tracer tend', .false.)
         block => domain % blocklist
         do while (associated(block))
            call mpas_pool_get_subpool(block % structs, 'tend', tendPool
            call mpas_pool_get_subpool(tendPool, 'tracersTend', tracersT
            call mpas_pool_get_subpool(block % structs, 'state', statePo
            call mpas_pool_get_subpool(statePool, 'tracers', tracersPool
            call mpas_pool_get_subpool(block % structs, 'forcing', forci
            call mpas_pool_get_subpool(block % structs, 'diagnostics', d
            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool
            call mpas_pool_get_subpool(block % structs, 'scratch', scrat
            call mpas_pool_get_subpool(block % structs, 'shortwave', swF
            call ocn_tend_tracer(tendPool, statePool, forcingPool, diagn
                    dt, activeTracersOnly, 2)

            block => block % next
         end do
         call mpas_timer_stop('se tracer tend')

         call mpas_threading_barrier()

         ! update halo for tracer tendencies
         call mpas_timer_start("se halo tracers")
         call mpas_pool_get_subpool(domain % blocklist % structs, 'tend'
         call mpas_pool_get_subpool(tendPool, 'tracersTend', tracersTend

         call mpas_pool_begin_iteration(tracersTendPool)
         do while ( mpas_pool_get_next_member(tracersTendPool, groupItr)
            if ( groupItr % memberType == MPAS_POOL_FIELD ) then
               ! Only compute tendencies for active tracers if activeTra
               if ( .not.activeTracersOnly .or. trim(groupItr % memberNa
                  call mpas_dmpar_field_halo_exch(domain, groupItr % mem
               end if
            end if
         end do
         call mpas_timer_stop("se halo tracers")

         call mpas_threading_barrier()

         call mpas_timer_start('se loop fini')
         block => domain % blocklist
         do while (associated(block))
            call mpas_pool_get_dimension(block % dimensions, 'nCells', n
            call mpas_pool_get_dimension(block % dimensions, 'nEdges', n
            call mpas_pool_get_dimension(block % dimensions, 'nCellsArra
            call mpas_pool_get_dimension(block % dimensions, 'nEdgesArra
            call mpas_pool_get_dimension(block % dimensions, 'nVertLevel

            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool
            call mpas_pool_get_subpool(block % structs, 'state', statePo
            call mpas_pool_get_subpool(statePool, 'tracers', tracersPool
            call mpas_pool_get_subpool(block % structs, 'tend', tendPool
            call mpas_pool_get_subpool(tendPool, 'tracersTend', tracersT
            call mpas_pool_get_subpool(block % structs, 'forcing', forci
            call mpas_pool_get_subpool(block % structs, 'scratch', scrat
            call mpas_pool_get_subpool(block % structs, 'diagnostics', d

            call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelC
            call mpas_pool_get_array(meshPool, 'edgeMask', edgeMask)
            call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLev

            call mpas_pool_get_array(tracersPool, 'activeTracers', trace
            call mpas_pool_get_array(tracersPool, 'activeTracers', trace
            call mpas_pool_get_array(statePool, 'layerThickness', layerT
            call mpas_pool_get_array(statePool, 'layerThickness', layerT
            call mpas_pool_get_array(statePool, 'normalVelocity', normal
            call mpas_pool_get_array(statePool, 'normalVelocity', normal
            call mpas_pool_get_array(statePool, 'highFreqThickness', hig
            call mpas_pool_get_array(statePool, 'highFreqThickness', hig
            call mpas_pool_get_array(statePool, 'lowFreqDivergence', low
            call mpas_pool_get_array(statePool, 'lowFreqDivergence', low
            call mpas_pool_get_array(statePool, 'normalBarotropicVelocit
            call mpas_pool_get_array(statePool, 'normalBarotropicVelocit
            call mpas_pool_get_array(statePool, 'normalBaroclinicVelocit
            call mpas_pool_get_array(statePool, 'normalBaroclinicVelocit

            call mpas_pool_get_array(tendPool, 'layerThickness', layerTh
            call mpas_pool_get_array(tendPool, 'normalVelocity', normalV
            call mpas_pool_get_array(tendPool, 'highFreqThickness', high
            call mpas_pool_get_array(tendPool, 'lowFreqDivergence', lowF

            call mpas_pool_get_array(tracersTendPool, 'activeTracersTend

            nCells = nCellsPtr
            nEdges = nEdgesPtr

            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            !
            !  If iterating, reset variables for next iteration
            !
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            if (split_explicit_step < config_n_ts_iter) then

               ! Get indices for dynamic tracers (Includes T&S).
               call mpas_pool_get_dimension(tracersPool, 'activeGRP_star
               call mpas_pool_get_dimension(tracersPool, 'activeGRP_end'

               ! Only need T & S for earlier iterations,
               ! then all the tracers needed the last time through.

               !$omp do schedule(runtime) private(k, temp_h, temp, i)
               do iCell = 1, nCells
                  ! sshNew is a pointer, defined above.
                  do k = 1, maxLevelCell(iCell)

                     ! this is h_{n+1}
                     temp_h = layerThicknessCur(k,iCell) + dt * layerThi

                     ! this is h_{n+1/2}
                     layerThicknessNew(k,iCell) = 0.5*( layerThicknessCu

                     do i = startIndex, endIndex
                        ! This is Phi at n+1
                        temp = ( tracersGroupCur(i,k,iCell) * layerThick
                             / temp_h

                        ! This is Phi at n+1/2
                        tracersGroupNew(i,k,iCell) = 0.5_RKIND * ( trace
                     end do
                  end do
               end do ! iCell
               !$omp end do

               if (config_use_freq_filtered_thickness) then
                  !$omp do schedule(runtime) private(k, temp)
                  do iCell = 1, nCells
                     do k = 1, maxLevelCell(iCell)

                        ! h^{hf}_{n+1} was computed in Stage 1

                        ! this is h^{hf}_{n+1/2}
                        highFreqThicknessnew(k,iCell) = 0.5_RKIND * (hig

                        ! this is D^{lf}_{n+1}
                        temp = lowFreqDivergenceCur(k,iCell) &
                         + dt * lowFreqDivergenceTend(k,iCell)

                        ! this is D^{lf}_{n+1/2}
                        lowFreqDivergenceNew(k,iCell) = 0.5_RKIND * (low
                     end do
                  end do
                  !$omp end do
               end if

               !$omp do schedule(runtime) private(k)
               do iEdge = 1, nEdges

                  do k = 1, nVertLevels

                     ! u = normalBarotropicVelocity + normalBaroclinicVe
                     ! here normalBaroclinicVelocity is at time n+1/2
                     ! This is u used in next iteration or step
                     normalVelocityNew(k,iEdge) = edgeMask(k,iEdge) * ( 
                                                + normalBaroclinicVeloci

                  enddo

               end do ! iEdge
               !$omp end do

               ! Efficiency note: We really only need this to compute la
               ! in this diagnostics solve.
               call ocn_diagnostic_solve(dt, statePool, forcingPool, mes

            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            !
            !  If large iteration complete, compute all variables at tim
            !
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            elseif (split_explicit_step == config_n_ts_iter) then

               !$omp do schedule(runtime) private(k)
               do iCell = 1, nCells
                  do k = 1, maxLevelCell(iCell)
                     ! this is h_{n+1}
                     layerThicknessNew(k,iCell) = layerThicknessCur(k,iC
                  end do
               end do
               !$omp end do

               if (config_compute_active_tracer_budgets) then
                  call mpas_pool_get_array(diagnosticsPool,'activeTracer
                          activeTracerHorizontalAdvectionTendency)
                  call mpas_pool_get_array(diagnosticspool,'activeTracer
                          activeTracerVerticalAdvectionTendency)
                  call mpas_pool_get_array(diagnosticsPool,'activeTracer
                  call mpas_pool_get_array(diagnosticsPool,'temperatureS
                  call mpas_pool_get_array(diagnosticsPool,'activeTracer
               !$omp do schedule(runtime) private(k)
                  do iCell = 1, nCells
                     do k= 1, maxLevelCell(iCell)
                        activeTracerHorizontalAdvectionTendency(:,k,iCel
                           activeTracerHorizontalAdvectionTendency(:,k,i
                           layerThicknessNew(k,iCell)
        
                        activeTracerVerticalAdvectionTendency(:,k,iCell)
                           activeTracerVerticalAdvectionTendency(:,k,iCe
                           layerThicknessNew(k,iCell)

                        activeTracerSurfaceFluxTendency(:,k,iCell) = &
                           activeTracerSurfaceFluxTendency(:,k,iCell) / 
                           layerThicknessNew(k,iCell)

                        temperatureShortWaveTendency(k,iCell) = &
                           temperatureShortWaveTendency(k,iCell) / &
                           layerThicknessNew(k,iCell)

                        activeTracerNonLocalTendency(:,k,iCell) = &
                           activeTracerNonLocalTendency(:,k,iCell) / &
                           layerThicknessNew(k,iCell)
                     end do
                  end do 
                  !$omp end do
               endif

               call mpas_pool_begin_iteration(tracersPool)
               do while ( mpas_pool_get_next_member(tracersPool, groupIt
                  if ( groupItr % memberType == MPAS_POOL_FIELD ) then
                     configName = 'config_use_' // trim(groupItr % membe
                     call mpas_pool_get_config(domain % configs, configN

                     if ( config_use_tracerGroup ) then
                        call mpas_pool_get_array(tracersPool, groupItr %
                        call mpas_pool_get_array(tracersPool, groupItr %

                        modifiedGroupName = trim(groupItr % memberName) 
                        call mpas_pool_get_array(tracersTendPool, modifi

                        !$omp do schedule(runtime) private(k)
                        do iCell = 1, nCells
                           do k = 1, maxLevelCell(iCell)
                              tracersGroupNew(:,k,iCell) = (tracersGroup
                                                         * tracersGroupT
                           end do
                        end do
                        !$omp end do

                        ! limit salinity in separate loop
                        if ( trim(groupItr % memberName) == 'activeTrace
                           !$omp do schedule(runtime) private(k)
                           do iCell = 1, nCells
                              do k = 1, maxLevelCell(iCell)
                                 tracersGroupNew(indexSalinity,k,iCell) 
                              end do
                           end do
                           !$omp end do
                        end if

                     end if
                  end if
               end do

               if (config_use_freq_filtered_thickness) then
                  !$omp do schedule(runtime) private(k)
                  do iCell = 1, nCells
                     do k = 1, maxLevelCell(iCell)

                        ! h^{hf}_{n+1} was computed in Stage 1

                        ! this is D^{lf}_{n+1}
                        lowFreqDivergenceNew(k,iCell) = lowFreqDivergenc
                     end do
                  end do
                  !$omp end do
               end if

               ! Recompute final u to go on to next step.
               ! u_{n+1} = normalBarotropicVelocity_{n+1} + normalBarocl
               ! Right now normalBaroclinicVelocityNew is at time n+1/2,
               !   at time n+1 using normalBaroclinicVelocity_{n+1/2} = 
               ! so the following lines are
               ! u_{n+1} = normalBarotropicVelocity_{n+1} + 2*normalBaro
               ! note that normalBaroclinicVelocity is recomputed at the
               ! so normalBaroclinicVelocity does not have to be recompu

               !$omp do schedule(runtime) private(k)
               do iEdge = 1, nEdges
                  do k = 1, maxLevelEdgeTop(iEdge)
                     normalVelocityNew(k,iEdge) = normalBarotropicVeloci
                                                - normalBaroclinicVeloci
                  end do
               end do ! iEdges
               !$omp end do

            endif ! split_explicit_step

            block => block % next
         end do

         call mpas_timer_stop('se loop fini')
         call mpas_timer_stop('se loop')

      end do  ! split_explicit_step = 1, config_n_ts_iter
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! END large iteration loop
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      call mpas_timer_start("se implicit vert mix")

      block => domain % blocklist
      do while(associated(block))
        call mpas_pool_get_subpool(block % structs, 'state', statePool)
        call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
        call mpas_pool_get_subpool(block % structs, 'forcing', forcingPo
        call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
        call mpas_pool_get_subpool(block % structs, 'diagnostics', diagn
        call mpas_pool_get_subpool(block % structs, 'scratch', scratchPo

        ! Call ocean diagnostic solve in preparation for vertical mixing
        ! it is called again after vertical mixing, because u and tracer
        ! For Richardson vertical mixing, only density, layerThicknessEd
        ! be computed.  For kpp, more variables may be needed.  Either w
        ! could be made more efficient by only computing what is needed 
        ! implicit vmix routine that follows.
        call ocn_diagnostic_solve(dt, statePool, forcingPool, meshPool, 

        ! Compute normalGMBolusVelocity; it will be added to the barocli
        if (config_use_standardGM) then
           call ocn_gm_compute_Bolus_velocity(diagnosticsPool, meshPool,
        end if
        call ocn_vmix_implicit(dt, meshPool, diagnosticsPool, statePool,

        block => block % next
      end do

      call mpas_threading_barrier()

      ! Update halo on u and tracers, which were just updated for implic
      ! this leads to lack of volume conservation.  It is required becau
      ! conducted on tendencies, not on the velocity and tracer fields. 
      ! communicate the change due to implicit vertical mixing across th
      call mpas_timer_start('se vmix halos')
      call mpas_pool_get_subpool(domain % blocklist % structs, 'state', 
      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)


      call mpas_timer_start('se vmix halos normalVelFld')
      call mpas_dmpar_field_halo_exch(domain, 'normalVelocity', timeLeve
      call mpas_timer_stop('se vmix halos normalVelFld')

      call mpas_pool_begin_iteration(tracersPool)
      do while ( mpas_pool_get_next_member(tracersPool, groupItr) )
         if ( groupItr % memberType == MPAS_POOL_FIELD ) then
            call mpas_dmpar_field_halo_exch(domain, groupItr % memberNam
         end if
      end do
      call mpas_timer_stop('se vmix halos')

      call mpas_timer_stop("se implicit vert mix")

      call mpas_threading_barrier()

      call mpas_timer_start('se fini')
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'state', statePool)
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_subpool(block % structs, 'forcing', forcingP
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'diagnostics', diag
         call mpas_pool_get_subpool(block % structs, 'scratch', scratchP

         call mpas_pool_get_dimension(block % dimensions, 'nCells', nCel
         call mpas_pool_get_dimension(block % dimensions, 'nEdges', nEdg
         call mpas_pool_get_dimension(block % dimensions, 'nCellsArray',
         call mpas_pool_get_dimension(block % dimensions, 'nEdgesArray',

         call mpas_pool_get_array(statePool, 'normalVelocity', normalVel
         call mpas_pool_get_array(statePool, 'normalVelocity', normalVel
         call mpas_pool_get_array(statePool, 'layerThickness', layerThic
         call mpas_pool_get_array(statePool, 'layerThickness', layerThic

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

         call mpas_pool_get_dimension(diagnosticsPool, 'index_surfaceVel
         call mpas_pool_get_dimension(diagnosticsPool, 'index_surfaceVel
         call mpas_pool_get_dimension(diagnosticsPool, 'index_SSHGradien
         call mpas_pool_get_dimension(diagnosticsPool, 'index_SSHGradien

         nCells = nCellsPtr
         nEdges = nEdgesPtr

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

         ! Update the effective desnity in land ice if we're coupling to
         call ocn_effective_density_in_land_ice_update(meshPool, forcing

         ! Compute normalGMBolusVelocity; it will be added to normalVelo
         if (config_use_standardGM) then
            call ocn_gm_compute_Bolus_velocity(diagnosticsPool, meshPool
         end if

         call mpas_timer_start('se final mpas reconstruct', .false.)

         call mpas_reconstruct(meshPool, normalVelocityNew,  &
                          velocityX, velocityY, velocityZ,   &
                          velocityZonal, velocityMeridional, &
                          includeHalos = .true.)

         call mpas_reconstruct(meshPool, gradSSH,          &
                          gradSSHX, gradSSHY, gradSSHZ,    &
                          gradSSHZonal, gradSSHMeridional, &
                          includeHalos = .true.)

         call mpas_timer_stop('se final mpas reconstruct')

         !$omp do schedule(runtime)
         do iCell = 1, nCells
            surfaceVelocity(indexSurfaceVelocityZonal, iCell) = velocity
            surfaceVelocity(indexSurfaceVelocityMeridional, iCell) = vel

            SSHGradient(indexSSHGradientZonal, iCell) = gradSSHZonal(iCe
            SSHGradient(indexSSHGradientMeridional, iCell) = gradSSHMeri
         end do
         !$omp end do

         call ocn_time_average_coupled_accumulate(diagnosticsPool, state
         call mpas_threading_barrier()

         if (config_use_standardGM) then
            call ocn_reconstruct_gm_vectors(diagnosticsPool, meshPool)
         end if

         block => block % next
      end do

      if (trim(config_land_ice_flux_mode) == 'coupled') then
         call mpas_timer_start("se effective density halo")
         call mpas_pool_get_subpool(domain % blocklist % structs, 'state
         call mpas_pool_get_field(statePool, 'effectiveDensityInLandIce'
         call mpas_dmpar_exch_halo_field(effectiveDensityField)
         call mpas_timer_stop("se effective density halo")
      end if

      call mpas_timer_stop('se fini')
      call mpas_timer_stop("se timestep")

      deallocate(n_bcl_iter)

   end subroutine ocn_time_integrator_split!}}}

!***********************************************************************
!
!  routine ocn_time_integration_split_init
!
!> \brief   Initialize split-explicit time stepping within MPAS-Ocean co
!> \author  Mark Petersen
!> \date    September 2011
!> \details
!>  This routine initializes variables required for the split-explicit t
!>  stepper.
!
!-----------------------------------------------------------------------
   subroutine ocn_time_integration_split_init(domain)!{{{
   ! Initialize splitting variables

      type (domain_type), intent(inout) :: domain

      integer :: i, iCell, iEdge, iVertex, k
      type (block_type), pointer :: block

      type (mpas_pool_type), pointer :: statePool, meshPool, tracersPool

      integer :: iTracer, cell, cell1, cell2
      integer, dimension(:), pointer :: maxLevelEdgeTop
      integer, dimension(:,:), pointer :: cellsOnEdge
      real (kind=RKIND) :: normalThicknessFluxSum, layerThicknessSum, la
      real (kind=RKIND), dimension(:), pointer :: refBottomDepth, normal

      real (kind=RKIND), dimension(:,:), pointer :: layerThickness
      real (kind=RKIND), dimension(:,:), pointer :: normalBaroclinicVelo
      integer, pointer :: nVertLevels, nCells, nEdges
      character (len=StrKIND), pointer :: config_time_integrator, config
      logical, pointer :: config_filter_btr_mode, config_do_restart

      type (mpas_time_type) :: nowTime
      type (mpas_timeInterval_type) :: fullTimeStep, barotropicTimeStep,

      integer :: iErr
      integer (kind=I8KIND) :: nBtrSubcyclesI8

      call mpas_pool_get_config(domain % configs, 'config_do_restart', c

      ! Determine the number of barotropic subcycles based on the ratio 
      call mpas_pool_get_config(domain % configs, 'config_time_integrato
      call mpas_pool_get_config(domain % configs, 'config_btr_dt', confi
      call mpas_pool_get_config(domain % configs, 'config_dt', config_dt

      nowTime = mpas_get_clock_time(domain % clock, MPAS_NOW, ierr)
      call mpas_set_timeInterval( zeroInterval, S=0 )

      call mpas_set_timeInterval( fullTimeStep , timeString=config_dt )
      call mpas_set_timeInterval( barotropicTimeStep, timeString=config_

      ! transfer to I8 for division step
      nBtrSubcyclesI8 = nBtrSubcycles
      call mpas_interval_division( nowTime, fullTimeStep, barotropicTime
      nBtrSubcycles = nBtrSubcyclesI8

      if ( remainder > zeroInterval ) then
         nBtrSubcycles = nBtrSubcycles + 1
      end if

      if (trim(config_time_integrator) == 'split_explicit') then
         call mpas_log_write( '*****************************************
         call mpas_log_write( 'The split explicit time integration is co
            intArgs=(/ nBtrSubcycles /) )
         call mpas_log_write( '*****************************************
      end if

      if ( .not. config_do_restart ) then
         ! Initialize z-level mesh variables from h, read in from input 
         block => domain % blocklist
         do while (associated(block))
            call mpas_pool_get_config(block % configs, 'config_time_inte
            call mpas_pool_get_config(block % configs, 'config_filter_bt
            call mpas_pool_get_subpool(block % structs, 'state', statePo
            call mpas_pool_get_subpool(statePool, 'tracers', tracersPool
            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool

            call mpas_pool_get_dimension(block % dimensions, 'nVertLevel
            call mpas_pool_get_dimension(block % dimensions, 'nCells', n
            call mpas_pool_get_dimension(block % dimensions, 'nEdges', n

            call mpas_pool_get_array(statePool, 'layerThickness', layerT
            call mpas_pool_get_array(statePool, 'normalVelocity', normal
            call mpas_pool_get_array(statePool, 'normalBarotropicVelocit
            call mpas_pool_get_array(statePool, 'normalBaroclinicVelocit

            call mpas_pool_get_array(meshPool, 'refBottomDepth', refBott
            call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdg
            call mpas_pool_get_array(meshPool, 'maxLevelEdgeTop', maxLev

            ! Compute barotropic velocity at first timestep
            ! This is only done upon start-up.
            if (trim(config_time_integrator) == 'unsplit_explicit') then
               call mpas_pool_get_array(statePool, 'normalBarotropicVelo

               do iEdge = 1, nEdges
                  normalBarotropicVelocity(iEdge) = 0.0_RKIND
                  normalBaroclinicVelocity(:, iEdge) = normalVelocity(:,
               end do

            elseif (trim(config_time_integrator) == 'split_explicit') th

               call mpas_log_write( '***********************************
               call mpas_log_write( 'The split explicit time integration
                  intArgs=(/ nBtrSubcycles /) )
               call mpas_log_write( '***********************************

               if (config_filter_btr_mode) then
                  do iCell = 1, nCells
                     layerThickness(1,iCell) = refBottomDepth(1)
                  enddo
               endif

               do iEdge = 1, nEdges
                  cell1 = cellsOnEdge(1,iEdge)
                  cell2 = cellsOnEdge(2,iEdge)

                  ! normalBarotropicVelocity = sum(h*u)/sum(h) on each e
                  ! ocn_diagnostic_solve has not yet been called, so com
                  ! just for this edge.

                  ! thicknessSum is initialized outside the loop because
                  ! maxLevelEdgeTop=0, but I want to initialize thicknes
                  ! nonzero value to avoid a NaN.
                  layerThicknessEdge1 = 0.5_RKIND*( layerThickness(1,cel
                  normalThicknessFluxSum = layerThicknessEdge1 * normalV
                  layerThicknessSum = layerThicknessEdge1

                  do k=2, maxLevelEdgeTop(iEdge)
                     ! ocn_diagnostic_solve has not yet been called, so 
                     ! just for this edge.
                     layerThicknessEdge1 = 0.5_RKIND*( layerThickness(k,

                     normalThicknessFluxSum = normalThicknessFluxSum &
                        + layerThicknessEdge1 * normalVelocity(k,iEdge)
                     layerThicknessSum = layerThicknessSum + layerThickn

                  enddo
                  normalBarotropicVelocity(iEdge) = normalThicknessFluxS

                  ! normalBaroclinicVelocity(k,iEdge) = normalVelocity(k
                  do k = 1, maxLevelEdgeTop(iEdge)
                     normalBaroclinicVelocity(k,iEdge) = normalVelocity(
                  enddo

                  ! normalBaroclinicVelocity=0, normalVelocity=0 on land
                  do k = maxLevelEdgeTop(iEdge)+1, nVertLevels
                     normalBaroclinicVelocity(k,iEdge) = 0.0_RKIND
                     normalVelocity(k,iEdge) = 0.0_RKIND
                  enddo
               enddo

               if (config_filter_btr_mode) then
                  ! filter normalBarotropicVelocity out of initial condi

                   normalVelocity(:,:) = normalBaroclinicVelocity(:,:)
                   normalBarotropicVelocity(:) = 0.0_RKIND

               endif

            endif

         block => block % next
         end do
      end if

   end subroutine ocn_time_integration_split_init!}}}

end module ocn_time_integration_split

! vim: foldmethod=marker
