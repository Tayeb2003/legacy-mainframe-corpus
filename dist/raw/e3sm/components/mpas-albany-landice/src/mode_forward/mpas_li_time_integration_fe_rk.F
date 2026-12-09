! Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_time_integration_fe_rk
!
!> \brief MPAS land ice Forward Euler and Runge-Kutta time integration s
!> \author Matt Hoffman, Trevor Hillebrand
!> \date   17 April 2011, Runge-Kutta added Sept 2023
!> \details
!>  This module contains the Forward Euler and Runge-Kutta time integrat
!
!-----------------------------------------------------------------------

module li_time_integration_fe_rk

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timer
   use mpas_vector_reconstruction
   use mpas_log

   use li_advection
   use li_calving, only: li_calve_ice, li_restore_calving_front, &
                         li_remove_icebergs, li_calculate_damage, &
                         li_finalize_damage_after_advection
   use li_thermal, only: li_thermal_solver, li_enthalpy_to_temperature_k
   use li_iceshelf_melt
   use li_diagnostic_vars
   use li_setup
   use li_constants
   use li_mesh
   use li_mask
   use li_tracer_advection_fct_shared

   implicit none
   private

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

   public :: li_time_integrator_forwardeuler_rungekutta

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------


!***********************************************************************
   contains
!***********************************************************************


!***********************************************************************
!
!  routine li_time_integrator_forwardeuler_rungekutta
!
!> \brief   Forward Euler and Runge-Kutta time integration schemes
!> \author  Matthew Hoffman, Trevor Hillebrand
!> \date    10 January 2012, updated Sept 2023 for Runge-Kutta
!> \details
!>  This routine performs Forward Euler and Runge-Kutta time integration
!
!-----------------------------------------------------------------------
   subroutine li_time_integrator_forwardeuler_rungekutta(domain, err)

      use li_subglacial_hydro
      use li_velocity
      use li_bedtopo
      use li_mask
      use li_advection, only: li_grounded_to_floating
      use li_ocean_extrap

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: &
         domain          !< Input/Output: domain object
      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag
      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (block_type), pointer :: block
      integer :: err_tmp
      type (mpas_pool_type), pointer :: geometryPool, thermalPool, meshP
      
      logical, pointer :: config_restore_calving_front, &
                          config_restore_calving_front_prevent_retreat
      logical, pointer :: config_calculate_damage
      logical, pointer :: config_finalize_damage_after_advection
      logical, pointer :: config_update_velocity_before_calving
      character (len=StrKIND), pointer :: config_thickness_advection, &
                                          config_tracer_advection
      character (len=StrKIND), pointer :: config_thermal_solver
      character (len=StrKIND), pointer :: config_time_integration
      integer, pointer :: config_rk_order, config_rk3_stages
      integer :: rkStage, iCell, iTracer, k
      real (kind=RKIND), dimension(:,:), pointer :: layerThickness, &
                                                    temperature, &
                                                    waterFrac
      real (kind=RKIND), dimension(:), pointer :: thickness, damage, pas
      real (kind=RKIND), dimension(:), pointer :: sfcMassBalApplied, &
                                                  basalMassBalApplied, &
                                                  groundedSfcMassBalAppl
                                                  groundedBasalMassBalAp
                                                  floatingBasalMassBalAp
                                                  fluxAcrossGroundingLin
                                                  fluxAcrossGroundingLin
                                                  groundedToFloatingThic
                                                  calvingThickness, &
                                                  calvingThicknessGround
                                                  calvingVelocity, &
                                                  calvingThicknessFromTh
      real (kind=RKIND), dimension(:), allocatable :: sfcMassBalAccum, &
                                                      basalMassBalAccum,
                                                      groundedSfcMassBal
                                                      groundedBasalMassB
                                                      floatingBasalMassB
                                                      fluxAcrossGroundin
                                                      fluxAcrossGroundin
                                                      calvingThicknessAc
                                                      calvingThicknessGr
      real (kind=RKIND), dimension(:), pointer :: layerCenterSigma, laye
      integer, dimension(:), allocatable :: cellMaskPrev, edgeMaskPrev, 
      real (kind=RKIND), dimension(:,:), allocatable :: layerThicknessPr
                                                        layerThicknessTm
                                                        temperaturePrev,
                                                        waterFracPrev, &
                                                        passiveTracer3d,
                                                        passiveTracer3dP
                                                        damage3d, &
                                                        damage3dPrev
      integer, pointer :: nVertLevels
      integer, pointer :: nCells, nEdges, nVertices
      integer, pointer :: albanyVelocityError
      integer :: iCell1, iCell2, iEdge, theGroundedCell
      integer, dimension(:), pointer :: edgeMask, cellMask, vertexMask
      real (kind=RKIND), pointer :: deltat, config_ice_density
      real (kind=RKIND) :: deltatFull
      real (kind=RKIND), dimension(4) :: rkSubstepWeights
      real (kind=RKIND), dimension(4) :: rkSSPweights
      real (kind=RKIND), dimension(4) :: rkTendWeights ! Weights used fo
      integer :: nRKstages
      logical :: solveVeloAfterCalving

      err = 0
      err_tmp = 0
      solveVeloAfterCalving = .false.

      call mpas_pool_get_config(liConfigs, 'config_restore_calving_front
      call mpas_pool_get_config(liConfigs, 'config_restore_calving_front
      call mpas_pool_get_config(liConfigs, 'config_calculate_damage', co
      call mpas_pool_get_config(liConfigs, 'config_finalize_damage_after
      call mpas_pool_get_config(liConfigs, 'config_thickness_advection',
      call mpas_pool_get_config(liConfigs, 'config_tracer_advection', co
      call mpas_pool_get_config(liConfigs, 'config_thermal_solver', conf
      call mpas_pool_get_config(liConfigs, 'config_rk_order', config_rk_
      call mpas_pool_get_config(liConfigs, 'config_rk3_stages', config_r
      call mpas_pool_get_config(liConfigs, 'config_time_integration', co
      call mpas_pool_get_config(liConfigs, 'config_ice_density', config_
      call mpas_pool_get_config(liConfigs, 'config_update_velocity_befor

      call mpas_pool_get_subpool(domain % blocklist % structs, 'geometry
      call mpas_pool_get_subpool(domain % blocklist % structs, 'thermal'
      call mpas_pool_get_subpool(domain % blocklist % structs, 'mesh', m
      call mpas_pool_get_subpool(domain % blocklist % structs, 'velocity

      call mpas_pool_get_array(meshPool, 'layerThicknessFractions', laye
      call mpas_pool_get_array(meshPool, 'deltat', deltat)
      call mpas_pool_get_array(meshPool, 'layerCenterSigma', layerCenter
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'nVertices', nVertices)

      call mpas_pool_get_array(velocityPool, 'fluxAcrossGroundingLineOnC
      call mpas_pool_get_array(velocityPool, 'albanyVelocityError', alba
      call mpas_pool_get_array(geometryPool, 'groundedToFloatingThicknes
      call mpas_pool_get_array(geometryPool, 'calvingThickness', calving
      call mpas_pool_get_array(geometryPool, 'calvingThicknessGrounded',
      call mpas_pool_get_array(geometryPool, 'calvingThicknessFromThresh
      call mpas_pool_get_array(geometryPool, 'calvingVelocity', calvingV
      ! Zero calving values here instead of in calving routine
      ! because we accumulate some calving thickness in the RK
      ! loop due to restore-calving before we call the main calving rout
      calvingThickness(:) = 0.0_RKIND
      calvingThicknessGrounded(:) = 0.0_RKIND
      calvingThicknessFromThreshold(:) = 0.0_RKIND
      calvingVelocity(:) = 0.0_RKIND
      albanyVelocityError = 0

      allocate(temperaturePrev(nVertLevels, nCells+1))
      allocate(waterFracPrev(nVertLevels, nCells+1))
      allocate(layerThicknessPrev(nVertLevels, nCells+1))
      allocate(layerThicknessTmp(nVertLevels, nCells+1))
      allocate(damage3dPrev(nVertLevels, nCells+1))
      allocate(damage3d(nVertLevels, nCells+1))
      allocate(passiveTracer3dPrev(nVertLevels, nCells+1))
      allocate(passiveTracer3d(nVertLevels, nCells+1))
      allocate(cellMaskPrev(nCells+1))
      allocate(edgeMaskPrev(nEdges+1))
      allocate(vertexMaskPrev(nVertices+1))

      allocate(sfcMassBalAccum(nCells+1))
      allocate(basalMassBalAccum(nCells+1))
      allocate(groundedSfcMassBalAccum(nCells+1))
      allocate(groundedBasalMassBalAccum(nCells+1))
      allocate(floatingBasalMassBalAccum(nCells+1))
      allocate(fluxAcrossGroundingLineAccum(nEdges+1))
      allocate(fluxAcrossGroundingLineOnCellsAccum(nCells+1))
      allocate(calvingThicknessAccum(nCells+1))
      allocate(calvingThicknessGroundedAccum(nCells+1))

      temperaturePrev(:,:) = 0.0_RKIND
      waterFracPrev(:,:) = 0.0_RKIND
      layerThicknessPrev(:,:) = 0.0_RKIND
      layerThicknessTmp(:,:) = 0.0_RKIND
      damage3dPrev(:,:) = 0.0_RKIND
      damage3d(:,:) = 0.0_RKIND
      passiveTracer3dPrev(:,:) = 0.0_RKIND
      cellMaskPrev(:) = 0
      edgeMaskPrev(:) = 0
      vertexMaskPrev(:) = 0
      passiveTracer3d(:,:) = 0.0_RKIND

      sfcMassBalAccum(:) = 0.0_RKIND
      basalMassBalAccum(:) = 0.0_RKIND
      groundedSfcMassBalAccum(:) = 0.0_RKIND
      groundedBasalMassBalAccum(:) = 0.0_RKIND
      floatingBasalMassBalAccum(:) = 0.0_RKIND
      fluxAcrossGroundingLineAccum(:) = 0.0_RKIND
      fluxAcrossGroundingLineOnCellsAccum(:) = 0.0_RKIND
      calvingThicknessAccum(:) = 0.0_RKIND
      calvingThicknessGroundedAccum(:) = 0.0_RKIND

! === Prepare for advection (including CFL checks) ===========
! This has to come first currently, because it sets the time step!
      call li_apply_atm_lapse_rate(domain, err_tmp)
      err = ior(err, err_tmp)

      call mpas_timer_start("advection prep")
      call prepare_advection(domain, err_tmp)
      err = ior(err, err_tmp)
      call mpas_timer_stop("advection prep")

! === Advance the clock before all other physics happen ===========
      call mpas_timer_start("advancing clock")
      call advance_clock(domain, err_tmp)
      err = ior(err, err_tmp)
      call mpas_timer_stop("advancing clock")

!TODO: Determine whether grounded melting should in fact be called first
! === Ocean forcing extrapolation into ice-shelf cavities ===========
      call mpas_timer_start("ocean forcing extrapolation")
      call li_ocean_extrap_solve(domain, err_tmp)
      err = ior(err, err_tmp)
      call mpas_timer_stop("ocean forcing extrapolation")

! === Face melting for grounded ice ===========
      call mpas_timer_start("face melting for grounded ice")
      call li_face_melt_grounded_ice(domain, err_tmp)
      err = ior(err, err_tmp)
      call mpas_timer_stop("face melting for grounded ice")

! === Basal melting for floating ice ===========
      call mpas_timer_start("basal melting for floating ice")
      call li_basal_melt_floating_ice(domain, err_tmp)
      err = ior(err, err_tmp)
      call mpas_timer_stop("basal melting for floating ice")

! === Implicit column physics (vertical temperature diffusion) =========
      call mpas_timer_start("vertical therm")
      call li_thermal_solver(domain, err_tmp)
      err = ior(err, err_tmp)
      call mpas_timer_stop("vertical therm")

! *** TODO: Should basal melt rate calculation, column physics, and hydr
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'layerThickness', layerThic
      call mpas_pool_get_array(geometryPool, 'passiveTracer2d', passiveT
      call mpas_pool_get_array(geometryPool, 'damage', damage)
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
      call mpas_pool_get_array(geometryPool, 'vertexMask', vertexMask, t

      call mpas_pool_get_array(thermalPool, 'temperature', temperature)
      call mpas_pool_get_array(thermalPool, 'waterFrac', waterFrac)

      ! Calculate masks prior to RK loop, but do not update masks within
      ! to preserve the accuracy of time integration.
      call li_calculate_mask(meshPool, velocityPool, geometryPool, err_t
      err = ior(err, err_tmp)
      ! Save relevant fields before RK loop, to be used in update at the
      temperaturePrev(:,:) = temperature(:,:)
      waterFracPrev(:,:) = waterFrac(:,:)
      layerThicknessPrev(:,:) = layerThickness(:,:)
      cellMaskPrev(:) = cellMask(:)
      edgeMaskPrev(:) = edgeMask(:)
      vertexMaskPrev(:) = vertexMask(:)
      do k = 1, nVertLevels
         damage3dPrev(k,:) = damage(:)
         passiveTracer3dPrev(k,:) = passiveTracer2d(:)
      enddo
      deltatFull = deltat ! Save deltat in order to reset it at end of R

      if ( (trim(config_tracer_advection) == 'fct') .or. &
           (trim(config_thickness_advection) == 'fct') ) then
         call li_tracer_advection_fct_shared_init(geometryPool, err_tmp)
         if (err_tmp /= 0) then
            err = 1
            call mpas_log_write(                                 &
               'Error encountered during fct tracer advection shared ini
               MPAS_LOG_ERR)
         endif
      endif

      ! Set RK weights based on desired time integration method. Note
      ! that rkSubstepWeights are used to update at each sub-step, and
      ! are thus offset from the typical writing of the coefficients
      ! by one index. e.g., the coefficients for RK4 are usually written
      ! (0, 1/2, 1/2, 1), while we use (1/2, 1/2, 1). The last entry of 
      ! is simply for ease of implementation.
      rkSSPweights(:) = -9999.0_RKIND ! Initialized to this value to mak
                                      ! a weight is used that should not
                                      ! weights are updated for each cas
      rkTendWeights(:) = -9999.0_RKIND
      rkSubstepWeights(:) = -9999.0_RKIND
      if (trim(config_time_integration) == 'forward_euler') then
         nRKstages = 1
         rkSSPweights(1) = 1.0_RKIND
         rkTendWeights(1) = 1.0_RKIND
         rkSubstepWeights(1) = 1.0_RKIND
      elseif ( (trim(config_time_integration) == 'runge_kutta') .and. &
               (config_rk_order == 2) ) then
         ! use Strong Stability Preserving RK2. Could also
         ! add config option to use standard endpoint or midpoint method
         ! these are algorithmically more complex and less suitable for 
         nRKstages = 2
         rkSubstepWeights(1:2) = 1.0_RKIND

         rkSSPweights(1) = 1.0_RKIND
         rkSSPweights(2) = 0.5_RKIND

         rkTendWeights(1) = 0.5_RKIND
         rkTendWeights(2) = 0.5_RKIND
      elseif ( (trim(config_time_integration) == 'runge_kutta') .and. &
               (config_rk_order == 3) ) then
         if (config_rk3_stages == 3) then
            ! use three-stage Strong Stability Preserving RK3
            nRKstages = 3
            rkSubstepWeights(1:3) = 1.0_RKIND

            rkSSPweights(1) = 1.0_RKIND
            rkSSPweights(2) = 3.0_RKIND / 4.0_RKIND
            rkSSPweights(3) = 1.0_RKIND / 3.0_RKIND

            rkTendWeights(1) = 1.0_RKIND / 6.0_RKIND
            rkTendWeights(2) = 1.0_RKIND / 6.0_RKIND
            rkTendWeights(3) = 2.0_RKIND / 3.0_RKIND
        elseif (config_rk3_stages == 4) then
            ! use four-stage Strong Stability Preserving RK3
            nRKstages = 4
            rkSubstepWeights(:) = 0.5_RKIND

            rkSSPweights(1) = 1.0_RKIND
            rkSSPweights(2) = 0.0_RKIND
            rkSSPweights(3) = 2.0_RKIND / 3.0_RKIND
            rkSSPweights(4) = 0.0_RKIND

            rkTendWeights(1) = 1.0_RKIND / 6.0_RKIND
            rkTendWeights(2) = 1.0_RKIND / 6.0_RKIND
            rkTendWeights(3) = 1.0_RKIND / 6.0_RKIND
            rkTendWeights(4) = 1.0_RKIND / 2.0_RKIND
        else
            err = 1
            call mpas_log_write('config_rk3_stages must 3 or 4', &
                                messageType=MPAS_LOG_ERR)
            return
        endif
      else
         err = 1
         call mpas_log_write('config_time_integration = ' // trim(config
                             // ' is not supported with config_rk_order 
                             intArgs=(/config_rk_order/), messageType=MP
         return
      endif

! *** Start RK loop ***
      do rkStage = 1, nRKstages
         call mpas_log_write('beginning rk stage $i of $i', &
                             intArgs=(/rkStage, nRKstages/))
         deltat = deltatFull * rkSubstepWeights(rkStage)

         ! === calculate damage ===========
         if (config_calculate_damage) then
             call mpas_timer_start("damage")
             call li_calculate_damage(domain, err_tmp)
             err = ior(err, err_tmp)
             call mpas_timer_stop("damage")
         endif

         ! === Compute new state for prognostic variables ===
         call mpas_timer_start("advect thickness and tracers")
         call advection_solver(domain, err_tmp)
         err = ior(err, err_tmp)
         call mpas_timer_stop("advect thickness and tracers")

         ! If using SSP RK, then update thickness and tracers incrementa
         ! For first RK stage, thickness and tracer updates above are su
         ! Likewise, for the 4-stage SSP RK3 the last stage is just a fo
         if ( (rkStage > 1) .and. (rkStage < 4) )  then
            call mpas_pool_get_array(geometryPool, 'thickness', thicknes
            call mpas_pool_get_array(geometryPool, 'layerThickness', lay
            call mpas_pool_get_array(geometryPool, 'passiveTracer2d', pa
            call mpas_pool_get_array(geometryPool, 'damage', damage)

            call mpas_pool_get_array(thermalPool, 'temperature', tempera
            call mpas_pool_get_array(thermalPool, 'waterFrac', waterFrac

            layerThicknessTmp(:,:) = layerThickness(:,:)
            layerThickness(:,:) = rkSSPweights(rkStage) * layerThickness
                                     (1.0_RKIND - rkSSPweights(rkStage))
            thickness = sum(layerThickness, 1)
            ! Do not calculate masks after updating thickness! We need t
            ! constant for now to preserve accuracy of time integration

            if (trim(config_thermal_solver) .ne. 'none') then
               do iCell = 1, nCells
                  do k = 1, nVertLevels
                     if (layerThickness(k,iCell) > 0.0_RKIND) then
                        temperature(k,iCell) = ( rkSSPweights(rkStage) *
                                             (1.0_RKIND - rkSSPweights(r
                                             layerThicknessTmp(k,iCell) 
                        waterFrac(k,iCell) = ( rkSSPweights(rkStage) * w
                                             (1.0_RKIND - rkSSPweights(r
                                             layerThicknessTmp(k,iCell) 
                     endif
                  enddo
               enddo
            endif

            if (config_calculate_damage) then
               do iCell = 1, nCells
                  do k = 1, nVertLevels
                     if (layerThickness(k,iCell) > 0.0_RKIND) then
                        damage3d(k,iCell) = ( rkSSPweights(rkStage) * da
                                              (1.0_RKIND - rkSSPweights(
                                              layerThicknessTmp(k,iCell)
                     else
                        damage3d(k,iCell) = 0.0_RKIND
                     endif
                  enddo
                  damage(iCell) = sum(damage3d(:, iCell) * layerThicknes
               enddo
            endif

            do iCell = 1, nCells
               do k = 1, nVertLevels
                  if (layerThickness(k,iCell) > 0.0_RKIND) then
                     passiveTracer3d(k,iCell) = ( rkSSPweights(rkStage) 
                                                  (1.0_RKIND - rkSSPweig
                                                  layerThicknessTmp(k,iC
                  else
                     passiveTracer3d(k,iCell) = 0.0_RKIND
                  endif
               enddo
               passiveTracer2d(iCell) = sum(passiveTracer3d(:,iCell) * l
            enddo

         endif
       
         ! === Ensure damage is within bounds before velocity solve ===
         if ( config_finalize_damage_after_advection ) then
             call mpas_timer_start("finalize damage")
             call li_finalize_damage_after_advection(domain, err_tmp)
             err = ior(err, err_tmp)
             call mpas_timer_stop("finalize damage")
         endif

         call mpas_pool_get_array(geometryPool, 'sfcMassBalApplied', sfc
         call mpas_pool_get_array(geometryPool, 'groundedSfcMassBalAppli
         call mpas_pool_get_array(geometryPool, 'basalMassBalApplied', b
         call mpas_pool_get_array(geometryPool, 'floatingBasalMassBalApp
         call mpas_pool_get_array(geometryPool, 'groundedBasalMassBalApp
         call mpas_pooL_get_array(velocityPool, 'fluxAcrossGroundingLine
         call mpas_pooL_get_array(velocityPool, 'fluxAcrossGroundingLine
         call mpas_pool_get_array(geometryPool, 'thickness', thickness)

         ! update budgets
         sfcMassBalAccum = sfcMassBalAccum + rkTendWeights(rkStage) * sf
         groundedSfcMassBalAccum = groundedSfcMassBalAccum + rkTendWeigh
         basalMassBalAccum = basalMassBalAccum + rkTendWeights(rkStage) 
         groundedBasalMassBalAccum = groundedBasalMassBalAccum + rkTendW
         floatingBasalMassBalAccum = floatingBasalMassBalAccum + rkTendW
         fluxAcrossGroundingLineAccum = fluxAcrossGroundingLineAccum + r
         fluxAcrossGroundingLineOnCellsAccum = fluxAcrossGroundingLineOn

         ! Halo updates
         call mpas_timer_start("halo updates")

         call mpas_dmpar_field_halo_exch(domain, 'thickness')
         call mpas_dmpar_field_halo_exch(domain, 'temperature')
         call mpas_dmpar_field_halo_exch(domain, 'waterFrac')
         call mpas_dmpar_field_halo_exch(domain, 'damage')
         call mpas_dmpar_field_halo_exch(domain, 'passiveTracer2d')

         call mpas_timer_stop("halo updates")

         ! Update velocity for each RK step
         ! === Solve Velocity =====================
         if ( config_update_velocity_before_calving .or. ( (.not. config
              .and. (rkStage < nRKstages) ) ) then

            if (config_restore_calving_front) then
               ! restore the calving front to its initial position befor
               call li_restore_calving_front(domain, err_tmp)
               err = ior(err, err_tmp)
               call mpas_pool_get_array(geometryPool, 'calvingThickness'
               call mpas_pool_get_array(geometryPool, 'calvingThicknessG
               calvingThicknessAccum = calvingThicknessAccum + rkTendWei
               calvingThicknessGroundedAccum = calvingThicknessGroundedA
            endif
            ! We need to remove icebergs between RK stages because the
            ! main calving routine is not called until after the RK loop
            ! This frequently results in icebergs that causes intermedia
            ! RK stage velocity solves to fail.
            call li_remove_icebergs(domain)
            call mpas_log_write('Resetting masks')

            cellMask(:) = cellMaskPrev(:)
            edgeMask(:) = edgeMaskPrev(:)
            vertexMask(:) = vertexMaskPrev(:)
            call li_velocity_solve(domain, solveVelo=.true., updateMask=
            err = ior(err, err_tmp)
         endif
! *** end RK loop ***
      enddo

! Finalize budget updates
      ! Update masks after RK integration
      call li_calculate_mask(meshPool, velocityPool, geometryPool, err_t
      err = ior(err, err_tmp)

      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)

      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'cellMask')
      call mpas_dmpar_field_halo_exch(domain, 'edgeMask')
      call mpas_dmpar_field_halo_exch(domain, 'vertexMask')
      call mpas_timer_stop("halo updates")

      ! Calculate volume converted from grounded to floating
      ! This needs to be determined after SMB/BMB are applied because th
      call li_grounded_to_floating(cellMaskPrev, cellMask, sum(layerThic

      sfcMassBalApplied(:) = sfcMassBalAccum(:)
      groundedSfcMassBalApplied(:) = groundedSfcMassBalAccum(:)
      basalMassBalApplied(:) = basalMassBalAccum(:)
      groundedBasalMassBalApplied(:) = groundedBasalMassBalAccum(:)
      floatingBasalMassBalApplied(:) = floatingBasalMassBalAccum(:)
      fluxAcrossGroundingLine(:) = fluxAcrossGroundingLineAccum(:)
      fluxAcrossGroundingLineOnCells(:) = fluxAcrossGroundingLineOnCells
      calvingThickness(:) = calvingThicknessAccum(:)
      calvingThicknessGrounded(:) = calvingThicknessGroundedAccum(:)
      ! Deallocate arrays for fct
      if ( (trim(config_thickness_advection) .eq. 'fct') .or. &
           (trim(config_tracer_advection) .eq. 'fct') ) then
         deallocate( nAdvCellsForEdge, &
                     advCellsForEdge, &
                     advCoefs, &
                     advCoefs3rd, &
                     advMaskHighOrder, &
                     advMask2ndOrder)
      endif

! Reset time step to full length after RK loop
      deltat = deltatFull

! === Update subglacial hydrology  ===========
! It's not clear where the best place to call this should be.
! Seems sensible to put it after thermal evolution is complete to get up
! Also seems (might be?) better to put it after geometry evolution.
! We want it before the velocity solve since the hydro model can control
      call mpas_timer_start("subglacial hydro")
      call li_SGH_solve(domain, err_tmp)
      err = ior(err, err_tmp)
      call mpas_timer_stop("subglacial hydro")

! === Calve ice ========================
      call mpas_timer_start("calve_ice")

      ! ice calving
      if ( config_update_velocity_before_calving ) then
         call li_calve_ice(domain, err_tmp, solveVeloAfterCalving)
      else
         call li_calve_ice(domain, err_tmp)
         solveVeloAfterCalving = .true.
      endif

      err = ior(err, err_tmp)
      if (config_restore_calving_front) then
         ! restore the calving front to its initial position before velo
         call li_restore_calving_front(domain, err_tmp)
         err = ior(err, err_tmp)
      endif
      call mpas_timer_stop("calve_ice")

      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'cellMask')
      call mpas_dmpar_field_halo_exch(domain, 'edgeMask')
      call mpas_dmpar_field_halo_exch(domain, 'vertexMask')
      call mpas_timer_stop("halo updates")

! === Update bed topo =====================
! It's not clear when the best time to do this is.
! Seems cleaner to do it either before or after all of the time evolutio
! is complete.  Putting it after.
      call li_bedtopo_solve(domain, err=err_tmp)
      err = ior(err, err_tmp)

! === Solve velocity for final state =====================
      if (solveVeloAfterCalving) then
         call li_velocity_solve(domain, solveVelo=.true., updateMask=.tr
         err = ior(err, err_tmp)
      endif

! === Calculate diagnostic variables for new state =====================

      call li_calculate_diagnostic_vars(domain, err=err_tmp)
      err = ior(err, err_tmp)


! === Cleanup & Misc. =============================

      ! === error check
      if (err == 1) then
          call mpas_log_write("An error has occurred in li_time_integrat
      endif

      deallocate(temperaturePrev)
      deallocate(waterFracPrev)
      deallocate(layerThicknessPrev)
      deallocate(layerThicknessTmp)
      deallocate(damage3dPrev)
      deallocate(damage3d)
      deallocate(passiveTracer3dPrev)
      deallocate(passiveTracer3d)
      deallocate(cellMaskPrev)
      deallocate(edgeMaskPrev)
      deallocate(vertexMaskPrev)
      deallocate(sfcMassBalAccum)
      deallocate(basalMassBalAccum)
      deallocate(groundedSfcMassBalAccum)
      deallocate(groundedBasalMassBalAccum)
      deallocate(floatingBasalMassBalAccum)
      deallocate(fluxAcrossGroundingLineAccum)
      deallocate(fluxAcrossGroundingLineOnCellsAccum)
      deallocate(calvingThicknessAccum)
      deallocate(calvingThicknessGroundedAccum)
   !--------------------------------------------------------------------
   end subroutine li_time_integrator_forwardeuler_rungekutta


!***********************************************************************
!***********************************************************************
! Private subroutines:
!***********************************************************************
!***********************************************************************

!***********************************************************************
!
!  routine prepare_advection
!
!> \brief   Preparation for advection, including CFL diagnostics
!> \author  Matthew Hoffman and William Lipscomb
!> \date    January 2016
!> \details
!>  This routine does preparatory calculations for advection of thicknes
!>  and tracers:
!>  (1) Compute layer normal velocities.
!>  (2) Compute the advective CFL limit (and optionally, the diffusive C
!>  (3) If config_adaptive_timestep = .true., then set deltat based on C
!>   These calculations were previously done at the same time as advecti
!>   now are done at the start of the timestep to support an adaptive ti
!-----------------------------------------------------------------------

   subroutine prepare_advection(domain, err)

      use mpas_timekeeping

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain  !< Input/Output: doma

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (dm_info), pointer :: dminfo
      type (block_type), pointer :: block

      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: velocityPool
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: scratchPool

      real (kind=RKIND), dimension(:,:), pointer :: normalVelocity
      real (kind=RKIND), dimension(:,:), pointer :: layerNormalVelocity
      real (kind=RKIND), pointer :: calvingCFLdt, faceMeltingCFLdt
      integer, pointer :: processLimitingTimestep, config_rk_order, conf
      integer, dimension(:), pointer :: edgeMask

      logical, pointer :: config_print_thickness_advection_info
      logical, pointer :: config_adaptive_timestep
      logical, pointer :: config_adaptive_timestep_include_DCFL

      character (len=StrKIND), pointer :: &
           config_thickness_advection, &  ! method for advecting thickne
           config_time_integration

      integer :: &
           allowableAdvecDtProcNumberHere, &
           allowableAdvecDtProcNumber

      real (kind=RKIND) :: &
           allowableAdvecDt, &
           allowableAdvecDtOnProc, &
           allowableAdvecDtAllProcs

      type (MPAS_TimeInterval_type) :: &
           allowableAdvecDtOnProcInterval, &
           allowableAdvecDtAllProcsInterval

      character (len=StrKIND) :: &
           allowableAdvecDtOnProcString, &
           allowableAdvecDtAllProcsString

      integer :: &
           allowableDiffDtProcNumberHere, &
           allowableDiffDtProcNumber

      real (kind=RKIND) :: &
           allowableDiffDt, &
           allowableDiffDtOnProc, &
           allowableDiffDtAllProcs

      type (MPAS_TimeInterval_type) :: &
           allowableDiffDtOnProcInterval, &
           allowableDiffDtAllProcsInterval

      character (len=StrKIND) :: &
           allowableDiffDtOnProcString, &
           allowableDiffDtAllProcsString

      real (kind=RKIND), pointer :: &
           allowableDtACFL, &
           allowableDtDCFL

      real (kind=RKIND), pointer :: deltat ! variable in blocks

      real (kind=RKIND) :: dtSeconds ! local variable

      integer :: err_tmp

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_print_thickness_advec
      call mpas_pool_get_config(liConfigs, 'config_adaptive_timestep', c
      call mpas_pool_get_config(liConfigs, 'config_adaptive_timestep_inc
      call mpas_pool_get_config(liConfigs, 'config_thickness_advection',
      call mpas_pool_get_config(liConfigs, 'config_time_integration', co
      call mpas_pool_get_config(liConfigs, 'config_rk_order', config_rk_
      call mpas_pool_get_config(liConfigs, 'config_rk3_stages', config_r

      if (trim(config_thickness_advection) == 'none') then
         if (config_adaptive_timestep) then
            call mpas_log_write("Adaptive time stepper cannot be used wh
                    MPAS_LOG_ERR)
            err = ior(err,1)
         endif
         return ! skip this routine
      endif

      allowableAdvecDtAllProcs = 0.0_RKIND
      allowableDiffDtAllProcs = 0.0_RKIND

      dminfo => domain % dminfo

      ! Initialize

      allowableAdvecDtOnProc = 1.0e36_RKIND ! set to large number
      allowableDiffDtOnProc = 1.0e36_RKIND ! set to large number

      block => domain % blocklist
      do while (associated(block))

         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'scratch', scratchP

         call mpas_pool_get_array(velocityPool, 'normalVelocity', normal
         call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
         call mpas_pool_get_array(velocityPool, 'layerNormalVelocity', l

         ! compute normal velocities and advective CFL limit for this bl

         call li_layer_normal_velocity( &
              meshPool,               &
              normalVelocity,         &
              edgeMask,               &
              layerNormalVelocity,    &
              allowableAdvecDt,       &
              err_tmp)

         err = ior(err, err_tmp)

         allowableAdvecDtOnProc = min(allowableAdvecDtOnProc, allowableA
         ! Calculate diffusive CFL timestep, if needed
         ! This used to be only calculated if (config_adaptive_timestep_
         ! now it is always calculated.  That allows assessment of the D
         ! by the adaptive time stepper.  Timer is added here to monitor
         call mpas_timer_start("calculate apparent diffusivity")
         call li_calculate_apparent_diffusivity(meshPool, velocityPool, 
         allowableDiffDtOnProc = min(allowableDiffDtOnProc, allowableDif
         call mpas_timer_stop("calculate apparent diffusivity")

         ! Note: The ACFL and DCFL timesteps could be calculated in
         ! diagnostic_variables_solve_after_velocity.  In that case, we 
         ! variables to store their values, rather than just relying on 
         ! written to the log files.  However, the current logic only ca
         ! values if certain config options are set, so that would need 
         ! If the ACFL and DCFL timesteps are moved to diagnostic_variab
         ! Then the setting of the timestep value could happen at the be
         ! probably in li_timestep rather than here.  That might be clea
         ! persisted with doing it here, because since the calculation o
         ! in common with the advection calculation, and it seems kind o
         ! on the previous time step.  That said, the calculations are p

         block => block % next
      end do

      ! If using 4-stage SSPRK3, CFL number of 2 is theoretically allowe
      if ( (trim(config_time_integration) == 'runge_kutta') .and. &
         (config_rk_order == 3) .and. (config_rk3_stages == 4) ) then
          allowableAdvecDtOnProc = allowableAdvecDtOnProc * 2.0_RKIND
          allowableDiffDtOnProc = allowableDiffDtOnProc * 2.0_RKIND
      endif

      ! Local advective CFL info
      call mpas_set_timeInterval(allowableAdvecDtOnProcInterval, dt=allo
      err = ior(err,err_tmp)
      call mpas_get_timeInterval(allowableAdvecDtOnProcInterval, timeStr
      err = ior(err,err_tmp)

      if (config_print_thickness_advection_info) then
         call mpas_log_write('  Maximum allowable time step on THIS proc
            // trim(allowableAdvecDtOnProcString))
      endif


      ! Local diffusive CFL info
      ! This used to be only calculated if (config_adaptive_timestep_inc
      ! now it is always calculated.  That allows assessment of the DCFL
      ! by the adaptive time stepper.
      call mpas_set_timeInterval(allowableDiffDtOnProcInterval, dt=allow
      err = ior(err,err_tmp)
      call mpas_get_timeInterval(allowableDiffDtOnProcInterval, timeStri
      err = ior(err,err_tmp)

      if (config_print_thickness_advection_info) then
         call mpas_log_write('  Maximum allowable time step on THIS proc
            // trim(allowableDiffDtOnProcString))
      endif


      ! These calculation could be (and used to be) restricted to only i
      ! printing advection debug information or adaptive timestepping, b
      ! it requires 2 unnecessary MPI communications for each of the ACF
      ! However, those communications are probably small relative to oth
      ! the model, so now they always happen.  The timer has been added 
      ! assessment of that assumption.
      call mpas_timer_start("calculate global CFL limits")

      ! Determine ACFL limit on all procs
      call mpas_dmpar_min_real(dminfo, allowableAdvecDtOnProc, allowable

      ! Determine which processor has the limiting CFL
      if (allowableAdvecDtOnProc == allowableAdvecDtAllProcs) then
        allowableAdvecDtProcNumberHere = dminfo % my_proc_id
      else
        allowableAdvecDtProcNumberHere = -1
      endif

      call mpas_dmpar_max_int(dminfo, allowableAdvecDtProcNumberHere, al
      call mpas_set_timeInterval(allowableAdvecDtAllProcsInterval, dt=al
      err = ior(err,err_tmp)
      call mpas_get_timeInterval(allowableAdvecDtAllProcsInterval, timeS
      err = ior(err,err_tmp)

      ! Repeat for diffusive CFL
      ! This used to be only calculated if (config_adaptive_timestep_inc
      ! now it is always calculated.  That allows assessment of the DCFL
      ! by the adaptive time stepper.

      ! Determine DCFL limit on all procs
      call mpas_dmpar_min_real(dminfo, allowableDiffDtOnProc, allowableD

      ! Determine which processor has the limiting CFL
      if (allowableDiffDtOnProc == allowableDiffDtAllProcs) then
        allowableDiffDtProcNumberHere = dminfo % my_proc_id
      else
        allowableDiffDtProcNumberHere = -1
      endif

      call mpas_dmpar_max_int(dminfo, allowableDiffDtProcNumberHere, all
      call mpas_set_timeInterval(allowableDiffDtAllProcsInterval, dt=all
      err = ior(err,err_tmp)
      call mpas_get_timeInterval(allowableDiffDtAllProcsInterval, timeSt
      err = ior(err,err_tmp)

      call mpas_timer_stop("calculate global CFL limits")


      ! Write messages if they are turned on
      if (config_print_thickness_advection_info) then
          call mpas_log_write('  Maximum allowable time step for all pro
             // trim(allowableAdvecDtAllProcsString) // '  Time step is 
             intArgs=(/allowableAdvecDtProcNumber/))
          if (config_adaptive_timestep_include_DCFL) then
             call mpas_log_write('  Maximum allowable time step for all 
                // trim(allowableDiffDtAllProcsString) // '  Time step i
                intArgs=(/allowableDiffDtProcNumber/))
          endif
      endif


      ! Set adaptive timestep if needed
      if (config_adaptive_timestep) then
         call mpas_pool_get_array(geometryPool, 'calvingCFLdt', calvingC
         call mpas_pool_get_array(geometryPool, 'faceMeltingCFLdt', face
         call mpas_pool_get_array(meshPool, 'processLimitingTimestep', p
         call set_timestep(allowableAdvecDtAllProcs, allowableDiffDtAllP
         err = ior(err,err_tmp)
         ! Set new value on all blocks
         block => domain % blocklist
         do while (associated(block))
            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool
            call mpas_pool_get_array(meshPool, 'deltat', deltat)

            deltat = dtSeconds

            block => block % next
         end do
      else
         ! If not adaptive, Get dt from any block to check for CFL viola
         block => domain % blocklist
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(meshPool, 'deltat', deltat)
      end if


      ! Check for CFL error before finishing
      if (deltat > allowableAdvecDtOnProc) then
         call mpas_log_write('Advective CFL violation on this processor.
            'Maximum allowable time step for this processor is (Days_hhh
             MPAS_LOG_ERR)
         err = ior(err,1)
      endif

      ! Local diffusive CFL info
      if ( (config_adaptive_timestep_include_DCFL) .and. (deltat > allow
         call mpas_log_write('Diffusive CFL violation on this processor.
            'Maximum allowable time step for this processor is (Days_hhh
            MPAS_LOG_WARN)
      endif

      if (err > 0) then
           call mpas_log_write('Error in calculating thickness advection
      endif


      ! set CFL variables if they have been calculated - every block sho
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(meshPool, 'allowableDtACFL', allowable
         allowableDtACFL = allowableAdvecDtAllProcs
         call mpas_pool_get_array(meshPool, 'allowableDtDCFL', allowable
         allowableDtDCFL = allowableDiffDtAllProcs

         block => block % next
      end do


      ! Halo updates
      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'layerNormalVelocity')
      call mpas_timer_stop("halo updates")

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in prepare_advectio
      endif

   !--------------------------------------------------------------------
    end subroutine prepare_advection

!***********************************************************************
!
!  routine advection_solver
!
!> \brief   Advect thickness and tracers
!> \author  Matthew Hoffman and William Lipscomb
!> \date    September 2013; revised December 2015
!> \details
!>  This routine advects thickness and tracers as part of forward Euler
!>  time integration.
!>  Note: This routine replaces much of the old subroutines calculate_te
!>        and update_prognostics. The CFL diagnostics that were previous
!>        in calculate tendencies are now in prepare_advection.
!-----------------------------------------------------------------------

   subroutine advection_solver(domain, err)

      use mpas_timekeeping
      use li_mask

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain  !< Input/Output: doma
      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (dm_info), pointer :: dminfo
      type (block_type), pointer :: block

      type (mpas_pool_type), pointer :: meshPool
      type (mpas_pool_type), pointer :: velocityPool
      type (mpas_pool_type), pointer :: geometryPool
      type (mpas_pool_type), pointer :: thermalPool
      type (mpas_pool_type), pointer :: scratchPool

      real (kind=RKIND), pointer :: deltat ! variable in blocks
      real (kind=RKIND), dimension(:), pointer :: thicknessOld
      real (kind=RKIND), dimension(:), pointer :: thicknessNew
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:,:), pointer :: layerThickness
      real (kind=RKIND), dimension(:,:), pointer :: normalVelocity
      real (kind=RKIND), dimension(:,:), pointer :: layerNormalVelocity

      integer, dimension(:), pointer :: edgeMask
      real (kind=RKIND) :: allowableDtACFL

      real (kind=RKIND), dimension(:,:), pointer :: temperature
      real (kind=RKIND), dimension(:,:), pointer :: waterFrac
      real (kind=RKIND), dimension(:,:), pointer :: enthalpy

      integer, pointer :: nCells

      character (len=StrKIND), pointer :: config_thickness_advection
      logical, pointer :: config_restore_thickness_after_advection
      character (len=StrKIND), pointer :: config_tracer_advection
      character (len=StrKIND), pointer :: config_time_integration

      logical, pointer :: config_print_thickness_advection_info

      !TODO - Replace masktmp with a scratch field?
      integer, dimension(:), allocatable :: masktmp  ! Temporary mask fo

      integer :: err_tmp

      err = 0
      err_tmp = 0

      call mpas_pool_get_config(liConfigs, 'config_thickness_advection',
      call mpas_pool_get_config(liConfigs, 'config_tracer_advection', co
      call mpas_pool_get_config(liConfigs, 'config_time_integration', co
      call mpas_pool_get_config(liConfigs, 'config_print_thickness_advec
      call mpas_pool_get_config(liConfigs, 'config_restore_thickness_aft

      dminfo => domain % dminfo

      ! Halo updates
      ! Note: The layer thickness and tracers must be up to date in halo
      !   The thermal tracers (temperature, waterFrac, enthalpy) are upd
      !   But thickness (which is used by subroutine li_advection_thickn

      call mpas_timer_start("halo updates")
      call mpas_dmpar_field_halo_exch(domain, 'thickness')
      call mpas_timer_stop("halo updates")


      ! ===
      ! === Calculate layerThicknessEdge, which is needed for advection
      ! ===
      if (trim(config_thickness_advection) == 'fo' .or. trim(config_trac
          trim(config_thickness_advection) == 'fct' .or. trim(config_tra
         block => domain % blocklist
         do while (associated(block))

            call mpas_pool_get_subpool(block % structs, 'mesh', meshPool
            call mpas_pool_get_subpool(block % structs, 'velocity', velo
            call mpas_pool_get_subpool(block % structs, 'geometry', geom
            if (trim(config_time_integration) == "runge_kutta") then
               call mpas_pool_get_array(velocityPool, 'normalVelocity', 
               call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMa
               call mpas_pool_get_array(velocityPool, 'layerNormalVeloci

               call li_layer_normal_velocity( &
                    meshPool,               &
                    normalVelocity,         &
                    edgeMask,               &
                    layerNormalVelocity,    &
                    allowableDtACFL,        &
                    err_tmp)
               err = ior(err,err_tmp)
            endif
            call calculate_layerThicknessEdge(meshPool, geometryPool, ve
            err = ior(err,err_tmp)

            block => block % next
         end do

         ! Halo update layerThicknessEdge - outer halo may be wrong due 
         call mpas_timer_start("halo updates")
         call mpas_dmpar_field_halo_exch(domain, 'layerThicknessEdge')
         call mpas_timer_stop("halo updates")
      endif ! fo advection option



      ! ===
      ! === Advect thickness and tracers
      ! ===

      block => domain % blocklist
      do while (associated(block))

         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'thermal', thermalP
         call mpas_pool_get_subpool(block % structs, 'scratch', scratchP
         call mpas_pool_get_array(meshPool, 'deltat', deltat)

         if ( (trim(config_thickness_advection) == 'fo' .and. trim(confi
              (trim(config_thickness_advection) == 'fct') .or. &
              (trim(config_thickness_advection) == 'fo' .and. trim(confi

            ! Note: This subroutine requires that thickness and tracers 

            if (config_print_thickness_advection_info) then
               call mpas_log_write('Advect thickness and tracers, dt=$r'
            endif

            call li_advection_thickness_tracers(&
                 domain,                 &
                 deltat,                 &
                 meshPool,               &
                 velocityPool,           &
                 geometryPool,           &
                 thermalPool,            &
                 scratchPool,            &
                 err_tmp,                &
                 advectTracersIn = .true.)

            err = ior(err,err_tmp)

         elseif (trim(config_thickness_advection) == 'fo' .and. trim(con

            if (config_print_thickness_advection_info) then
               call mpas_log_write('Advect thickness (but not tracers), 
            endif

            call li_advection_thickness_tracers(&
                 domain,                 &
                 deltat,                 &
                 meshPool,               &
                 velocityPool,           &
                 geometryPool,           &
                 thermalPool,            &
                 scratchPool,            &
                 err_tmp,                &
                 advectTracersIn = .false.)

                 !call mpas_log_write("errtmp=$i",intArgs=(/err_tmp/))
            err = ior(err,err_tmp)

         endif

         block => block % next
      end do

      ! Reset negative thicknesses to zero if needed

      block => domain % blocklist
      do while (associated(block))

         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr

         call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
         call mpas_pool_get_array(geometryPool, 'thickness', thickness, 
         call mpas_pool_get_array(geometryPool, 'layerThickness', layerT

         allocate( masktmp(nCells + 1) )
         masktmp = 0

         where (thickness < 0.0_RKIND)
            masktmp = 1
            thickness = 0.0_RKIND
         end where
         call li_calculate_layerThickness(meshPool, thickness, layerThic

         if (config_print_thickness_advection_info) then

            if (sum(masktmp) > 0) then
               call mpas_log_write('  Cells with negative thickness (set
            endif

            ! Count how many cells have ice.
            masktmp = 0
            where (thickness > 0.0_RKIND)
               masktmp = 1
            end where
            call mpas_log_write('  Cells with nonzero thickness: $i', in

         endif

         deallocate(masktmp)

         block => block % next
      end do

      ! Halo updates
      call mpas_timer_start("halo updates")

      call mpas_dmpar_field_halo_exch(domain, 'thickness')
      call mpas_dmpar_field_halo_exch(domain, 'temperature')
      call mpas_dmpar_field_halo_exch(domain, 'waterFrac')
      call mpas_dmpar_field_halo_exch(domain, 'enthalpy')
      call mpas_dmpar_field_halo_exch(domain, 'damage')
      call mpas_dmpar_field_halo_exch(domain, 'passiveTracer2d')

      call mpas_timer_stop("halo updates")

      ! Update mask and geometry
      block => domain % blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block % structs, 'velocity', velocit
         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         
         ! restore thickness if using config_restore_thickness_after_adv
         if ( config_restore_thickness_after_advection ) then
            call mpas_pool_get_array(geometryPool, 'thickness', thicknes
            call mpas_pool_get_array(geometryPool, 'thicknessOld', thick
            call mpas_pool_get_array(geometryPool, 'layerThickness', lay
            thickness(:) = thicknessOld(:)

            call li_calculate_layerThickness(meshPool, thickness, layerT
         endif
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         call li_update_geometry(geometryPool)

         block => block % next
      end do


      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in advection_solver
      endif

   !--------------------------------------------------------------------
    end subroutine advection_solver

!***********************************************************************
!
!  routine set_timestep
!
!> \brief   Adjusts the time step based on the CFL condition.
!> \author  Matthew Hoffman
!> \date    23 Jan 2014
!> \details
!>  This routine sdjusts the time step based on the CFL condition.
!
!-----------------------------------------------------------------------
   subroutine set_timestep(allowableAdvecDt, allowableDiffDt, calvingCFL
      use mpas_timekeeping

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      real (kind=RKIND), intent(in) :: allowableAdvecDt
      real (kind=RKIND), intent(in) :: allowableDiffDt
      real (kind=RKIND), intent(in) :: calvingCFLdt, faceMeltingCFLdt
      type (MPAS_Clock_type), intent(in) :: clock

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      real (kind=RKIND), intent(out) :: dtSeconds  !< Output: time step 
      integer, intent(out) :: CFLprocess !< Output: flag for which proce
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      logical, pointer :: config_adaptive_timestep_include_DCFL
      logical, pointer :: config_adaptive_timestep_include_calving, &
                          config_adaptive_timestep_include_face_melting
      real (kind=RKIND), pointer :: config_adaptive_timestep_CFL_fractio
      real (kind=RKIND), pointer :: config_adaptive_timestep_calvingCFL_
                                    config_adaptive_timestep_faceMelting
      real (kind=RKIND), pointer :: config_max_adaptive_timestep
      real (kind=RKIND), pointer :: config_min_adaptive_timestep
      character (len=StrKIND), pointer :: config_calving, config_front_m
      character (len=StrKIND), pointer :: config_damage_calving_method
      type (MPAS_Time_type) :: nextForceTime, currTime
      type (MPAS_TimeInterval_type) :: intervalToNextForceTime
      real (kind=RKIND) :: secondsToNextForceTime
      real (kind=RKIND) :: allowableDt
      real (kind=RKIND) :: proposedDt
      integer :: err_tmp

      err = 0
      err_tmp = 0


      call mpas_pool_get_config(liConfigs, 'config_adaptive_timestep_CFL
      call mpas_pool_get_config(liConfigs, 'config_max_adaptive_timestep
      call mpas_pool_get_config(liConfigs, 'config_min_adaptive_timestep
      call mpas_pool_get_config(liConfigs, 'config_adaptive_timestep_inc
      call mpas_pool_get_config(liConfigs, 'config_adaptive_timestep_inc
      call mpas_pool_get_config(liConfigs, 'config_adaptive_timestep_inc
      call mpas_pool_get_config(liConfigs, 'config_adaptive_timestep_cal
      call mpas_pool_get_config(liConfigs, 'config_adaptive_timestep_fac
      call mpas_pool_get_config(liConfigs, 'config_calving', config_calv
      call mpas_pool_get_config(liConfigs, 'config_front_mass_bal_ground
      call mpas_pool_get_config(liConfigs, 'config_damage_calving_method


      allowableDt = allowableAdvecDt * config_adaptive_timestep_CFL_frac
      CFLprocess = 1
      if (config_adaptive_timestep_include_DCFL) then
         ! todo: We currently do not have a namelist option for the diff
         ! But that's ok - we rarely use it.  Could be added later if ne
         if (allowableDiffDt < allowableDt) then
            allowableDt = allowableDiffDt
            CFLprocess = 2
         endif
      endif

      ! Only include calving CFL if requested and we are using a calving
      if (config_adaptive_timestep_include_calving .and. ( &
             trim(config_calving) == 'specified_calving_velocity' .or. &
             trim(config_calving) == 'specified_retreat_velocity' .or. &
             trim(config_calving) == 'eigencalving' .or. &
             trim(config_calving) == 'von_Mises_stress' .or. &
             trim(config_calving) == 'ismip6_retreat' .or. &
             (trim(config_calving) == 'damagecalving' .and. &
              trim(config_damage_calving_method) == 'calving_rate'))) th
         if (config_adaptive_timestep_calvingCFL_fraction * calvingCFLDt
            allowableDt = config_adaptive_timestep_calvingCFL_fraction *
            CFLprocess = 3
         endif
      endif

      ! Only include face-melting CFL if requested and we are using a ca
      if (config_adaptive_timestep_include_face_melting .and. ( &
             trim(config_front_mass_bal_grounded) .ne. 'none' ) ) then
         if (config_adaptive_timestep_faceMeltingCFL_fraction * faceMelt
            allowableDt = config_adaptive_timestep_faceMeltingCFL_fracti
            CFLprocess = 4
         endif
      endif

      call mpas_log_write("CFL dt adjusted for fractions (days): advecti
         realArgs=(/allowableAdvecDt*config_adaptive_timestep_CFL_fracti
                    allowableDiffDt/86400.0_RKIND, &
                    calvingCFLdt*config_adaptive_timestep_calvingCFL_fra
                    faceMeltingCFLdt*config_adaptive_timestep_faceMeltin
      if (CFLprocess == 1) then
         call mpas_log_write("Timestep limited by advective CFL conditio
      elseif (CFLprocess == 2) then
         call mpas_log_write("Timestep limited by diffusive CFL conditio
      elseif (CFLprocess == 3) then
         call mpas_log_write("Timestep limited by calving CFL condition.
      elseif (CFLprocess == 4) then
         call mpas_log_write("Timestep limited by face-melting CFL condi
      endif

      ! Take minimum of the max adaptive timestep setting and the allowa
      proposedDt = min(allowableDt, config_max_adaptive_timestep)

      ! Round down the proposed dt to avoid complications with fractiona
      ! (some timekeeping-related functionality, like restarts, don't su
      ! (need to perform floor with an 8-bit integer to allow up 293 bil
      proposedDt = real(floor(proposedDt, KIND=8), RKIND)

      ! Check if the proposed timestep is smaller than specified limit.
      ! Do this prior to limiting the timestep for the force interval
      if (proposedDt < config_min_adaptive_timestep) then
         call mpas_log_write('New deltat is less than config_min_adaptiv
         err = ior(err, 1)
      endif

      ! Check if we need to force a timestep length to hit the target in
      currTime = mpas_get_clock_time(clock, MPAS_NOW, err_tmp)
      !print *, 'curr', currTime % t % YR, currTime % t % basetime % S, 
      err = ior(err,err_tmp)
      nextForceTime = mpas_alarm_get_next_ring_time(clock, 'adaptiveTime
      !print *, 'ring', nextForceTime % t % YR, nextForceTime % t % base
      !   nextForceTime % t % basetime % Sd
      intervalToNextForceTime = nextForceTime - currTime
      !print *, 'int', intervalToNextForceTime % ti % YR, intervalToNext
      !   intervalToNextForceTime % ti % basetime % S, intervalToNextFor
      !   intervalToNextForceTime % ti % basetime % Sd
      ! Due to roundoff errors, we might be just shy of the desired time
      ! To avoid this, add one to the numerator of the fractional second
      ! make sure we get pushed over the edge.  The way ESMF does fracti
      ! seconds, this means we get the desired interval to better than 1
      ! Note that even though this is a *very* tiny fudge factor, it doe
      ! affect conservation within MPAS-LI, but it could have a very, ve
      ! effect on a climate model that thinks we ran for, say, 10 years,
      ! actually ran for 10 years +/- 1e-8 seconds.
      !intervalToNextForceTime % ti % basetime % Sn = intervalToNextForc
      ! Note: commenting above line because it should no longer be relev
      !       but we still include a check for fractional seconds.
      call mpas_get_timeInterval(intervalToNextForceTime, dt=secondsToNe
      err = ior(err,err_tmp)
      if (secondsToNextForceTime - real(floor(secondsToNextForceTime, KI
         call mpas_log_write("set_timestep found secondsToNextForceTime 
            MPAS_LOG_ERR, realArgs=(/secondsToNextForceTime, secondsToNe
            real(floor(secondsToNextForceTime, KIND=8), RKIND)/))
         err = ior(err, 1)
      endif
      !print *, proposedDt, secondsToNextForceTime

      ! --- Actually set the dt here ---
      dtSeconds = min(proposedDt, secondsToNextForceTime)

      call mpas_log_write('  Setting time step (days) to: $r', realArgs=

   !--------------------------------------------------------------------
   end subroutine set_timestep


!***********************************************************************
!
!  routine calculate_layerThicknessEdge
!
!> \brief   Calculates layerThicknessEdge
!> \author  Matthew Hoffman
!> \date    23 May 2017
!> \details
!>  This routine calculates FO upwind thickness on 3d layer edges.
!
!-----------------------------------------------------------------------
   subroutine calculate_layerThicknessEdge(meshPool, geometryPool, veloc

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------
      type (mpas_pool_type), pointer, intent(inout) :: meshPool !< Input
      type (mpas_pool_type), pointer, intent(inout) :: geometryPool !< I
      type (mpas_pool_type), pointer, intent(inout) :: velocityPool !< I

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      real (kind=RKIND), dimension(:), pointer :: thickness
      real (kind=RKIND), dimension(:,:), pointer :: layerThickness, laye
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, pointer :: nEdges, nVertLevels
      integer :: iEdge, cell1, cell2, k
      real (kind=RKIND) :: VelSign

      err = 0

      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(geometryPool, 'thickness', thickness, tim
      call mpas_pool_get_array(geometryPool, 'layerThickness', layerThic
      call mpas_pool_get_array(geometryPool, 'layerThicknessEdge', layer
      call mpas_pool_get_array(velocityPool, 'layerNormalVelocity', laye

      ! Note: SIA velocity solver uses its own local calculation of h_ed
      ! Note: ocn_diagnostic_solve in mpas_ocn_tendency.F has 2, 3, & 4t

      ! given thickness, compute layerThickness
      call li_calculate_layerThickness(meshPool, thickness, layerThickne

      ! If using FO-Upwind then h_edge must be FO.
      do iEdge=1,nEdges
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)
         do k=1, nVertLevels
            ! Calculate h on edges using first order
            VelSign = sign(1.0_RKIND, layerNormalVelocity(k, iEdge))
            layerThicknessEdge(k,iEdge) = max(VelSign * layerThickness(k
               VelSign * (-1.0_RKIND) * layerThickness(k, cell2))
            ! + velocity goes from index 1 to 2 in the cellsOnEdge array
            !  Doug does the calculation as: h_edge = max(VelSign, 0.0) 
            !!! ! Calculate h on edges using second order
            !!! layerThicknessEdge(k,iEdge) = 0.5_RKIND * (layerThicknes
         end do
      end do

      ! Note: The outmost layerThicknessEdge may be wrong if its upwind 
      !       halo update should be done if this variable will be used.

      !WHL - debug - Commented out, but might be useful for future debug
!      if (config_print_thickness_advection_info) then
!         call mpas_log_write(' ')
!         call mpas_log_write('End of timestep: iCell (global), new thic
!         do iCell = 1, nCells
!            if (thickness(iCell) > 0.0_RKIND) then
!               call mpas_log_write('$i $r', intArgs=(/indexToCellID(iCe
!            endif
!         enddo
!      endif

   !--------------------------------------------------------------------
   end subroutine calculate_layerThicknessEdge

!***********************************************************************
!
!  routine advance_clock
!
!> \brief   Update the clock
!> \author  Holly Han
!> \date    July 2023
!> \details
!>  This routine advances the clock and is called right after the
!>  subroutine 'prepare_advection' such that the clock is updated
!>  earlier in the timestep before other physics are calculated
!-----------------------------------------------------------------------

   subroutine advance_clock(domain, err)

      use mpas_timekeeping

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      type (domain_type), intent(inout) :: domain  !< Input/Output: doma

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      integer, intent(out) :: err !< Output: error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      type (block_type), pointer :: block

      type (mpas_pool_type), pointer :: meshPool
      type (MPAS_Time_Type) :: currTime  !< current time as time type
      type (MPAS_TimeInterval_type) :: timeStepInterval !< the current t
      type (MPAS_Time_type) :: simulationStartTime_timeType

      logical, pointer :: config_adaptive_timestep

      character (len=StrKIND), pointer :: xtime
      character (len=StrKIND), pointer :: simulationStartTime
      character(len=StrKIND) :: timeStamp !< current time as a string

      real (kind=RKIND), pointer :: daysSinceStart
      real (kind=RKIND), pointer :: deltat ! variable in blocks

      integer :: err_tmp

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_adaptive_timestep', c

      ! ===
      ! === Adaptive timestep: update clock information
      ! ===
      ! Set time step in clock object since the time step could have cha
      ! Need to get value out of a block, but all blocks should have the
      if (config_adaptive_timestep) then
         block => domain % blocklist
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(meshPool, 'deltat', deltat)
         ! convert dt in seconds to timeInterval type
         call mpas_set_timeInterval(timeStepInterval, dt=deltat, ierr=er
         err = ior(err,err_tmp)
         ! update the clock with the timeInterval
         call mpas_set_clock_timestep(domain % clock, timeStepInterval, 
         err = ior(err,err_tmp)
      endif

      ! ===
      ! === Update clock information
      ! ===
      ! Advance clock - needed to wait until after time step is complete
      call mpas_advance_clock(domain % clock)
      currTime = mpas_get_clock_time(domain % clock, MPAS_NOW, err_tmp)
      call mpas_get_time(curr_time=currTime, dateTimeString=timeStamp, i
      err = ior(err, err_tmp)
      call mpas_log_write('Model time updated to: ' // trim(timeStamp), 

      block => domain % blocklist
      do while (associated(block))
         ! Assign the time stamp for this time step
         call mpas_pool_get_subpool(block % structs, 'mesh', meshPool)
         call mpas_pool_get_array(meshPool, 'xtime', xtime)
         xtime = timeStamp

         ! compute time since start of simulation, in days
         call mpas_pool_get_array(meshPool, 'simulationStartTime', simul
         call mpas_pool_get_array(meshPool, 'daysSinceStart',daysSinceSt
         call mpas_set_time(simulationStartTime_timeType, dateTimeString
         call mpas_get_timeInterval(currTime - simulationStartTime_timeT
         daysSinceStart = daysSinceStart / seconds_per_day

         block => block % next
      end do

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in advance_clock.",
      endif

   !--------------------------------------------------------------------
    end subroutine advance_clock


end module li_time_integration_fe_rk

