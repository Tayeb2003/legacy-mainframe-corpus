! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_tendency
!
!> \brief MPAS ocean tendency driver
!> \author Mark Petersen, Doug Jacobsen, Todd Ringler
!> \date   September 2011
!> \details
!>  This module contains the routines for computing
!>  tendency terms for the ocean primitive equations.
!
!-----------------------------------------------------------------------

module ocn_tendency

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_constants
   use mpas_timer
   use mpas_threading
   use ocn_diagnostics
   use ocn_constants

   use ocn_surface_bulk_forcing
   use ocn_surface_land_ice_fluxes
   use ocn_frazil_forcing

   use ocn_tracer_hmix
   use ocn_high_freq_thickness_hmix_del2
   use ocn_tracer_advection
   use ocn_tracer_short_wave_absorption
   use ocn_tracer_nonlocalflux
   use ocn_tracer_surface_restoring
   use ocn_tracer_interior_restoring
   use ocn_tracer_exponential_decay
   use ocn_tracer_ideal_age
   use ocn_tracer_TTD
   use ocn_tracer_surface_flux_to_tend
   use ocn_tracer_ecosys
   use ocn_tracer_DMS
   use ocn_tracer_MacroMolecules

   use ocn_thick_hadv
   use ocn_thick_vadv
   use ocn_thick_surface_flux

   use ocn_vel_coriolis
   use ocn_vel_pressure_grad
   use ocn_vel_vadv
   use ocn_vel_hmix
   use ocn_vel_forcing
   use ocn_vmix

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

   public :: ocn_tend_thick, &
             ocn_tend_vel, &
             ocn_tend_tracer, &
             ocn_tend_freq_filtered_thickness, &
             ocn_tendency_init

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   integer :: apply_Dhf_to_hhf, use_highFreqThick_restore

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_tend_thick
!
!> \brief   Computes thickness tendency
!> \author  Mark Petersen, Doug Jacobsen, Todd Ringler
!> \date    September 2011
!> \details
!>  This routine computes the thickness tendency for the ocean
!
!-----------------------------------------------------------------------

   subroutine ocn_tend_thick(tendPool, forcingPool, diagnosticsPool, mes
      implicit none

      type (mpas_pool_type), intent(inout) :: tendPool !< Input/Output: 
      type (mpas_pool_type), intent(inout) :: forcingPool !< Input: Forc
      type (mpas_pool_type), intent(in) :: diagnosticsPool !< Input: Dia
      type (mpas_pool_type), intent(in) :: meshPool !< Input: Mesh infor

      real (kind=RKIND), dimension(:), pointer :: surfaceThicknessFlux
      real (kind=RKIND), dimension(:), pointer :: surfaceThicknessFluxRu
      real (kind=RKIND), dimension(:,:), pointer :: layerThickness, laye
         vertAleTransportTop, tend_layerThickness, normalTransportVeloci

      integer, pointer :: nCells
      integer :: err, iCell

      logical, pointer :: config_disable_thick_all_tend

      call mpas_pool_get_config(ocnConfigs, 'config_disable_thick_all_te

      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

      call mpas_pool_get_array(diagnosticsPool, 'normalTransportVelocity
      call mpas_pool_get_array(diagnosticsPool, 'layerThicknessEdge', la
      call mpas_pool_get_array(diagnosticsPool, 'vertAleTransportTop', v

      call mpas_pool_get_array(tendPool, 'layerThickness', tend_layerThi

      call mpas_pool_get_array(forcingPool, 'surfaceThicknessFlux', surf
      call mpas_pool_get_array(forcingPool, 'surfaceThicknessFluxRunoff'
      call mpas_pool_get_array(forcingPool, 'fractionAbsorbed', fraction
      call mpas_pool_get_array(forcingPool, 'fractionAbsorbedRunoff', fr

      !
      ! height tendency: start accumulating tendency terms
      !
      !$omp do schedule(runtime)
      do iCell = 1, nCells
         tend_layerThickness(:, iCell) = 0.0_RKIND
         surfaceThicknessFlux(iCell) = 0.0_RKIND
         surfaceThicknessFluxRunoff(iCell) = 0.0_RKIND
      end do
      !$omp end do

      if(config_disable_thick_all_tend) return

      call mpas_timer_start("ocn_tend_thick")

      ! Build suface mass flux array from bulk
      call ocn_surface_bulk_forcing_thick(meshPool, forcingPool, surface

      ! Build suface thickness flux array from land ice
      call ocn_surface_land_ice_fluxes_thick(meshPool, forcingPool, surf

      !
      ! height tendency: horizontal advection term -\nabla\cdot ( hu)
      !
      ! See Ringler et al. (2010) jcp paper, eqn 19, 21, and fig. 3.
      ! for explanation of divergence operator.
      !
      ! QC Comment (3/15/12): need to make sure that uTranport is the ri
      ! transport velocity here.
      call ocn_thick_hadv_tend(meshPool, normalTransportVelocity, layerT

      !
      ! height tendency: vertical advection term -d/dz(hw)
      !
      call ocn_thick_vadv_tend(meshPool, vertAleTransportTop, tend_layer

      !
      ! surface flux tendency
      !

      call ocn_thick_surface_flux_tend(meshPool, fractionAbsorbed, fract
         surfaceThicknessFlux, surfaceThicknessFluxRunoff, tend_layerThi

      !
      ! surface flux tendency
      !
      call ocn_frazil_forcing_layer_thickness(meshPool, forcingPool, ten

      call mpas_timer_stop("ocn_tend_thick")

   end subroutine ocn_tend_thick!}}}

!***********************************************************************
!
!  routine ocn_tend_vel
!
!> \brief   Computes velocity tendency
!> \author  Mark Petersen, Doug Jacobsen, Todd Ringler
!> \date    September 2011
!> \details
!>  This routine computes the velocity tendency for the ocean
!
!-----------------------------------------------------------------------

   subroutine ocn_tend_vel(tendPool, statePool, forcingPool, diagnostics
      implicit none

      type (mpas_pool_type), intent(inout) :: tendPool !< Input/Output: 
      type (mpas_pool_type), intent(in) :: statePool !< Input: State inf
      type (mpas_pool_type), intent(in) :: forcingPool !< Input: Forcing
      type (mpas_pool_type), intent(in) :: diagnosticsPool !< Input: Dia
      type (mpas_pool_type), intent(in) :: meshPool !< Input: Mesh infor
      type (mpas_pool_type), intent(inout) :: scratchPool !< Input: Scra
      integer, intent(in), optional :: timeLevelIn !< Input: Time level 

      type (mpas_pool_type), pointer :: tracersPool

      real (kind=RKIND), dimension(:), pointer :: surfaceStress, surface
      real (kind=RKIND), dimension(:,:), pointer :: &
        layerThicknessEdge, normalVelocity, tangentialVelocity, density,
        tend_normalVelocity, circulation, relativeVorticity, viscosity, 
        normalizedRelativeVorticityEdge, normalizedPlanetaryVorticityEdg
        montgomeryPotential, vertAleTransportTop, divergence, vertViscTo
        inSituThermalExpansionCoeff, inSituSalineContractionCoeff
      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers

      integer :: timeLevel

      integer :: err, iEdge, iCell
      integer, pointer :: indexTemperature, indexSalinity, nEdges, nCell

      logical, pointer :: config_disable_vel_all_tend
      character (len=StrKIND), pointer :: config_pressure_gradient_type

      if (present(timeLevelIn)) then
         timeLevel = timeLevelIn
      else
         timeLevel = 1
      end if

      call mpas_pool_get_config(ocnConfigs, 'config_disable_vel_all_tend
      call mpas_pool_get_config(ocnConfigs, 'config_pressure_gradient_ty

      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci
      call mpas_pool_get_array(tracersPool, 'activeTracers', activeTrace
      call mpas_pool_get_dimension(tracersPool, 'index_temperature', ind
      call mpas_pool_get_dimension(tracersPool, 'index_salinity', indexS

      call mpas_pool_get_array(diagnosticsPool, 'kineticEnergyCell', kin
      call mpas_pool_get_array(diagnosticsPool, 'layerThicknessEdge', la
      call mpas_pool_get_array(diagnosticsPool, 'vertAleTransportTop', v
      call mpas_pool_get_array(diagnosticsPool, 'zMid', zMid)
      call mpas_pool_get_array(diagnosticsPool, 'relativeVorticity', rel
      call mpas_pool_get_array(diagnosticsPool, 'normalizedRelativeVorti
      call mpas_pool_get_array(diagnosticsPool, 'normalizedPlanetaryVort
      call mpas_pool_get_array(diagnosticsPool, 'divergence', divergence
      call mpas_pool_get_array(diagnosticsPool, 'viscosity', viscosity)
      call mpas_pool_get_array(diagnosticsPool, 'montgomeryPotential', m
      call mpas_pool_get_array(diagnosticsPool, 'pressure', pressure)
      call mpas_pool_get_array(diagnosticsPool, 'vertViscTopOfEdge', ver
      call mpas_pool_get_array(diagnosticsPool, 'density', density)
      call mpas_pool_get_array(diagnosticsPool, 'potentialDensity', pote
      call mpas_pool_get_array(diagnosticsPool, 'tangentialVelocity', ta
      call mpas_pool_get_array(diagnosticsPool, 'surfaceFluxAttenuationC

      call mpas_pool_get_array(tendPool, 'normalVelocity', tend_normalVe

      call mpas_pool_get_array(forcingPool, 'surfaceStress', surfaceStre
      call mpas_pool_get_array(forcingPool, 'surfaceStressMagnitude', su

      !
      ! velocity tendency: start accumulating tendency terms
      !
      !$omp do schedule(runtime)
      do iEdge = 1, nEdges
         tend_normalVelocity(:, iEdge) = 0.0_RKIND
         surfaceStress(iEdge) = 0.0_RKIND
      end do
      !$omp end do

      !$omp do schedule(runtime)
      do iCell = 1, nCells
         surfaceStressMagnitude(iCell) = 0.0_RKIND
      end do
      !$omp end do

      if(config_disable_vel_all_tend) return

      call mpas_timer_start("ocn_tend_vel")

      ! Build bulk forcing suface stress
      call ocn_surface_bulk_forcing_vel(meshPool, forcingPool, surfaceSt

      ! Add top drag to suface stress
      call ocn_surface_land_ice_fluxes_vel(meshPool, diagnosticsPool, su

      !
      ! velocity tendency: nonlinear Coriolis term and grad of kinetic e
      !
      call ocn_vel_coriolis_tend(meshPool, normalizedRelativeVorticityEd
         normalVelocity, kineticEnergyCell, tend_normalVelocity, err)

      !
      ! velocity tendency: vertical advection term -w du/dz
      !
      call ocn_vel_vadv_tend(meshPool, normalVelocity, layerThicknessEdg

      !
      ! velocity tendency: pressure gradient
      !
      if (config_pressure_gradient_type.eq.'Jacobian_from_TS') then
         ! only pass EOS derivatives if needed.
         call mpas_pool_get_array(diagnosticsPool, 'inSituThermalExpansi
         call mpas_pool_get_array(diagnosticsPool, 'inSituSalineContract
         call ocn_vel_pressure_grad_tend(meshPool, pressure, montgomeryP
              indexTemperature, indexSalinity, activeTracers, tend_norma
              inSituThermalExpansionCoeff,inSituSalineContractionCoeff)
      else
         call ocn_vel_pressure_grad_tend(meshPool, pressure, montgomeryP
              indexTemperature, indexSalinity, activeTracers, tend_norma
              inSituThermalExpansionCoeff,inSituSalineContractionCoeff)
      endif

      !
      ! velocity tendency: del2 dissipation, \nu_2 \nabla^2 u
      !   computed as \nu( \nabla divergence + k \times \nabla relativeV
      !   strictly only valid for config_mom_del2 == constant
      !
      call ocn_vel_hmix_tend(meshPool, scratchPool, divergence, relative
         tend_normalVelocity, err)

      !
      ! velocity tendency: forcing and bottom drag
      !
      call ocn_vel_forcing_tend(meshPool, normalVelocity, surfaceFluxAtt
              surfaceStress, kineticEnergyCell, layerThicknessEdge, &
                                tend_normalVelocity, err)


      !
      ! velocity tendency: vertical mixing d/dz( nu_v du/dz))
      !
      call mpas_timer_stop("ocn_tend_vel")
      call mpas_threading_barrier()

   end subroutine ocn_tend_vel!}}}

!***********************************************************************
!
!  routine ocn_tend_tracer
!
!> \brief   Computes tracer tendency
!> \author  Mark Petersen, Doug Jacobsen, Todd Ringler
!> \date    September 2011
!> \details
!>  This routine computes tracer tendencies for the ocean
!
!-----------------------------------------------------------------------
   subroutine ocn_tend_tracer(tendPool, statePool, forcingPool, diagnost
                              dt, activeTracersOnlyIn, timeLevelIn )
      implicit none

      !
      ! intent in/out
      !
      type (mpas_pool_type), intent(inout) :: tendPool        !< Input/O
      type (mpas_pool_type), intent(in)    :: statePool       !< Input: 
      type (mpas_pool_type), intent(inout) :: forcingPool     !< Input: 
      type (mpas_pool_type), intent(inout)    :: diagnosticsPool !< Inpu
      type (mpas_pool_type), intent(inout)    :: meshPool     !< Input: 
      type (mpas_pool_type), intent(in)    :: swForcingPool   !< Input: 
      type (mpas_pool_type), intent(in)    :: scratchPool     !< Input: 
      real (kind=RKIND), intent(in) :: dt                     !< Input: 
      logical, intent(in), optional :: activeTracersOnlyIn    !< Input: 
      integer, intent(in), optional :: timeLevelIn            !< Input/O

      !
      ! additional pools
      !
      type (mpas_pool_type), pointer :: tracersPool, tracersTendPool    
      type (mpas_pool_type), pointer :: tracersSurfaceFluxPool          
      type (mpas_pool_type), pointer :: tracersSurfaceRestoringFieldsPoo
      type (mpas_pool_type), pointer :: tracersInteriorRestoringFieldsPo
      type (mpas_pool_type), pointer :: tracersExponentialDecayFieldsPoo
      type (mpas_pool_type), pointer :: tracersIdealAgeFieldsPool       
      type (mpas_pool_type), pointer :: tracersTTDFieldsPool            

      ! scalar pointers
      integer :: nTracerGroup
      integer, pointer :: nVertLevels, nEdges, nCells, nCellsSolve, inde
      logical, pointer :: config_disable_tr_all_tend, config_use_cvmix_k
      logical, pointer :: config_use_tracerGroup, config_use_tracerGroup
                          config_use_tracerGroup_surface_restoring, conf
                          config_use_tracerGroup_exponential_decay, conf
                          config_use_tracerGroup_ttd_forcing, config_use

      logical, pointer :: config_compute_active_tracer_budgets, &
                          config_cvmix_kpp_nonlocal_with_implicit_mix
     real (kind=RKIND), pointer :: salinity_restoring_constant_piston_ve

      ! iterator for tracer categories
      type (mpas_pool_iterator_type) :: groupItr
      character (len=StrKIND) :: modifiedGroupName
      character (len=StrKIND) :: modifiedConfigName
      !
      ! one dimensional pointers
      !
      real (kind=RKIND), dimension(:), pointer :: penetrativeTemperature
      real (kind=RKIND), dimension(:), pointer :: tracerGroupExponential
      integer, dimension(:), pointer :: maxLevelCell

      !
      ! two dimensional pointers
      !
      real (kind=RKIND), dimension(:,:), pointer :: tracerGroupPistonVel
                                                    tracerGroupIdealAgeM

      real (kind=RKIND), dimension(:,:), pointer :: &
        normalTransportVelocity, layerThickness,vertAleTransportTop, lay
        normalThicknessFlux, tracerGroupSurfaceFlux, fractionAbsorbed, z
        relativeSlopeTapering, relativeSlopeTaperingCell, fractionAbsorb
        tracerGroupSurfaceFluxRemoved, nonLocalSurfaceTracerFlux

      !
      ! three dimensional pointers
      !
      real (kind=RKIND), dimension(:,:,:), pointer :: &
        tracerGroup, tracerGroupTend, vertNonLocalFlux

      real (kind=RKIND), dimension(:,:,:), pointer :: &
        activeTracers, &  !  need T, S for ecosys
        ecosysTracers     !  need ecosys for DMS and MacroMolecules

      real (kind=RKIND), dimension(:,:,:), pointer :: tracerGroupInterio

      real (kind=RKIND), dimension(:,:,:), pointer :: &
        activeTracerSurfaceFluxTendency,              &
        activeTracerNonLocalTendency

      real (kind=RKIND), dimension(:,:), pointer :: &
        temperatureShortWaveTendency

      !
      ! Field pointers
      !
      type (field2DReal), pointer :: normalThicknessFluxField

      !
      ! local integers/reals/logicals
      !
      integer :: err, iCell, iEdge, k, timeLevel, nTracersEcosys
      logical :: activeTracersOnly    ! if true, only compute for active

      !
      ! set time level of optional argument is present
      !
      if (present(timeLevelIn)) then
         timeLevel = timeLevelIn
      else
         timeLevel = 1
      end if

      if (present(activeTracersOnlyIn)) then
         activeTracersOnly = activeTracersOnlyIn
      else
         activeTracersOnly = .false.
      end if

      !
      ! get tracers pools
      !
      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
      call mpas_pool_get_subpool(tendPool, 'tracersTend', tracersTendPoo
      call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceFlux', trac

      !
      ! get dimensions
      !
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(tracersPool, 'index_temperature', ind
      call mpas_pool_get_dimension(tracersPool, 'index_salinity', indexS

      !
      ! get configure options
      !
      call mpas_pool_get_config(ocnConfigs, 'config_cvmix_kpp_nonlocal_w
                                config_cvmix_kpp_nonlocal_with_implicit_
      call mpas_pool_get_config(ocnConfigs, 'config_disable_tr_all_tend'
      call mpas_pool_get_config(ocnConfigs, 'config_use_cvmix_kpp', conf
      call mpas_pool_get_config(ocnConfigs, 'config_compute_active_trace
      !
      ! get arrays
      !
      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      call mpas_pool_get_array(diagnosticsPool, 'normalTransportVelocity
      call mpas_pool_get_array(diagnosticsPool, 'layerThicknessEdge', la
      call mpas_pool_get_array(diagnosticsPool, 'vertDiffTopOfCell', ver
      call mpas_pool_get_array(diagnosticsPool, 'vertAleTransportTop', v
      call mpas_pool_get_array(diagnosticsPool, 'zMid', zMid)
      call mpas_pool_get_array(diagnosticsPool, 'relativeSlopeTopOfEdge'
      call mpas_pool_get_array(diagnosticsPool, 'relativeSlopeTapering',
      call mpas_pool_get_array(diagnosticsPool, 'relativeSlopeTaperingCe
      call mpas_pool_get_array(diagnosticsPool, 'vertNonLocalFlux', vert
      call mpas_pool_get_array(forcingPool, 'penetrativeTemperatureFlux'
      call mpas_pool_get_array(diagnosticsPool, 'penetrativeTemperatureF
      call mpas_pool_get_array(forcingPool, 'fractionAbsorbed', fraction
      call mpas_pool_get_array(forcingPool, 'fractionAbsorbedRunoff', fr
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_array(meshPool, 'latCell', latCell)

      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)

      !
      ! get diagnostic arrays for temperature/salinity budget
      !
      if (config_compute_active_tracer_budgets) then
         call mpas_pool_get_array(diagnosticsPool,'activeTracerSurfaceFl
         call mpas_pool_get_array(diagnosticsPool,'temperatureShortWaveT
         call mpas_pool_get_array(diagnosticsPool,'activeTracerNonLocalT
      endif

      if(config_disable_tr_all_tend) return

      call mpas_timer_start("ocn_tend_tracer")

      !allocate(normalThicknessFlux(nVertLevels, nEdges+1))
      call mpas_pool_get_field(scratchPool, 'normalThicknessFlux', norma
      call mpas_allocate_scratch_field(normalThicknessFluxField, .true.)
      call mpas_threading_barrier()

      normalThicknessFlux => normalThicknessFluxField % array

      !
      ! transport velocity for the tracer.
      !
      !$omp do schedule(runtime) private(k)
      do iEdge = 1, nEdges
         do k = 1, nVertLevels
            normalThicknessFlux(k, iEdge) = normalTransportVelocity(k, i
         end do
      end do
      !$omp end do

      !
      ! begin iterate over tracer categories
      !
      call mpas_pool_begin_iteration(tracersPool)
      do while ( mpas_pool_get_next_member(tracersPool, groupItr) )
         if ( groupItr % memberType == MPAS_POOL_FIELD ) then
           ! Only compute tendencies for active tracers if activeTracers
           if ( .not.activeTracersOnly .or. trim(groupItr % memberName)=
            ! load configure setting for this category
            !
            modifiedConfigName = 'config_use_' // trim(groupItr % member
            call mpas_pool_get_config(ocnConfigs, modifiedConfigName, co

            if ( config_use_tracerGroup ) then
               modifiedConfigName = 'config_use_' // trim(groupItr % mem
               call mpas_pool_get_config(ocnConfigs, modifiedConfigName,
               modifiedConfigName = 'config_use_' // trim(groupItr % mem
               call mpas_pool_get_config(ocnConfigs, modifiedConfigName,
               modifiedConfigName = 'config_use_' // trim(groupItr % mem
               call mpas_pool_get_config(ocnConfigs, modifiedConfigName,
               modifiedConfigName = 'config_use_' // trim(groupItr % mem
               call mpas_pool_get_config(ocnConfigs, modifiedConfigName,
               modifiedConfigName = 'config_use_' // trim(groupItr % mem
               call mpas_pool_get_config(ocnConfigs, modifiedConfigName,
               modifiedConfigName = 'config_use_' // trim(groupItr % mem
               call mpas_pool_get_config(ocnConfigs, modifiedConfigName,


               ! Get tracer group, and other groups (tendencies, etc.)
               call mpas_pool_get_array(tracersPool, trim(groupItr % mem
               nTracerGroup = size(tracerGroup, dim=1)

               ! Get Tendency array
               modifiedGroupName = trim(groupItr % memberName) // "Tend"
               call mpas_pool_get_array(tracersTendPool, trim(modifiedGr

               ! Get surface flux array
               modifiedGroupName = trim(groupItr % memberName) // "Surfa
               call mpas_pool_get_array(tracersSurfaceFluxPool, trim(mod

               ! Get Array of total surface temp/salt flux (includes thi
               ! tendencies
               call mpas_pool_get_array(tracersSurfaceFluxPool, 'nonLoca

               ! Get surface flux due to river runoff array
!maltrud only active tracers have runoff flux for now, but we still need
               modifiedGroupName = trim(groupItr % memberName) // "Surfa
               call mpas_pool_get_array(tracersSurfaceFluxPool, trim(mod

               ! Get surface flux removed array to keep track of how muc
               modifiedGroupName = trim(groupItr % memberName) // "Surfa
               call mpas_pool_get_array(tracersSurfaceFluxPool, trim(mod

               !
               ! initialize tracer surface flux and tendency to zero.
               !
               !$omp do schedule(runtime)
               do iCell = 1, nCells
                 tracerGroupTend(:,:, iCell) = 0.0_RKIND
                 tracerGroupSurfaceFlux(:, iCell) = 0.0_RKIND
               end do
               !$omp end do

               !
               ! fill components of surface tracer flux
               !
               if (config_use_tracerGroup_surface_bulk_forcing) then
                  !$omp do schedule(runtime)
                  do iCell = 1, nCells
                    tracerGroupSurfaceFluxRunoff(:, iCell) = 0.0_RKIND
                    tracerGroupSurfaceFluxRemoved(:, iCell) = 0.0_RKIND
                  end do
                  !$omp end do

                  call ocn_surface_bulk_forcing_tracers(meshPool, groupI
                                                        tracerGroupSurfa
                                                        tracerGroupSurfa
               end if

               !
               ! compute ecosystem source-sink tendencies and net surfac
               ! NOTE: must be called before ocn_tracer_surface_flux_ten
               !
               if ( trim(groupItr % memberName) == 'ecosysTracers' ) the
                  call mpas_pool_get_array(tracersPool, 'activeTracers',
                  call ocn_tracer_ecosys_compute(activeTracers, tracerGr
                     nCellsSolve, latCell, maxLevelCell, nVertLevels, la
                     indexSalinity, tracerGroupTend, err)

                  call ocn_tracer_ecosys_surface_flux_compute(activeTrac
                     nTracerGroup, nCellsSolve, zMid, indexTemperature, 
               endif

               !
               ! compute DMS source-sink tendencies and net surface flux
               ! NOTE: must be called before ocn_tracer_surface_flux_ten
               !
               if ( trim(groupItr % memberName) == 'DMSTracers' ) then
                  call mpas_pool_get_array(tracersPool, 'ecosysTracers',
                  nTracersEcosys = size(ecosysTracers, dim=1)
                  call ocn_tracer_DMS_compute(activeTracers, tracerGroup
                     nTracersEcosys, forcingPool, nCellsSolve, maxLevelC
                     nVertLevels, layerThickness, indexTemperature, inde

                  call ocn_tracer_DMS_surface_flux_compute(activeTracers
                     nTracerGroup, nCellsSolve, zMid, indexTemperature, 
                     tracerGroupSurfaceFluxRemoved, err)
               endif

               !
               ! compute MacroMolecules source-sink tendencies and net s
               ! NOTE: must be called before ocn_tracer_surface_flux_ten
               !
               if ( trim(groupItr % memberName) == 'MacroMoleculesTracer
                  call mpas_pool_get_array(tracersPool, 'ecosysTracers',
                  nTracersEcosys = size(ecosysTracers, dim=1)
                  call ocn_tracer_MacroMolecules_compute(tracerGroup, nT
                     nCellsSolve, maxLevelCell, nVertLevels, layerThickn
                     tracerGroupTend, err)

                  call ocn_tracer_MacroMolecules_surface_flux_compute(ac
                     nTracerGroup, nCellsSolve, zMid, indexTemperature, 
               endif

               !
               ! ocean surface restoring
               !
                 if (config_use_tracerGroup_surface_restoring) then
                     call mpas_timer_start("surface_restoring_" // trim(
                     call mpas_pool_get_subpool(forcingPool, 'tracersSur
                     modifiedGroupName = trim(groupItr % memberName) // 
                     call mpas_pool_get_array(tracersSurfaceRestoringFie
                                              tracerGroupPistonVelocity)
                     modifiedGroupName = trim(groupItr % memberName) // 
                     call mpas_pool_get_array(tracersSurfaceRestoringFie
                                              tracerGroupSurfaceRestorin
                     ! Note: monthly surface salinity restoring is a spe
                     call mpas_pool_get_config(ocnConfigs, 'config_use_s
                                                            config_use_s
                     call MPAS_pool_get_config(ocnConfigs, 'config_salin
                                                                salinity
                     call ocn_tracer_surface_restoring_compute(groupItr 
                        tracerGroupPistonVelocity, tracerGroupSurfaceRes
                        config_use_surface_salinity_monthly_restoring, &
                        salinity_restoring_constant_piston_velocity, err
                     call mpas_timer_stop("surface_restoring_" // trim(g
                 endif

               ! tracer fluxes at the land-ice / ocean interface
               ! this is a flux at the top ocean surface -- so these flu
               call ocn_surface_land_ice_fluxes_tracers(meshPool, groupI

               !
               ! other additions to tracerGroupSurfaceFlux should be add
               !

               !
               ! now begin to accumulate the RHS tracer tendencies.
               !

               !
               ! interior restoring forcing tendency
               !
                if (config_use_tracerGroup_interior_restoring) then
                     call mpas_timer_start("interior_restoring_" // trim
                     call mpas_pool_get_subpool(forcingPool, 'tracersInt
                     modifiedGroupName = trim(groupItr % memberName) // 
                     call mpas_pool_get_array(tracersInteriorRestoringFi
                                              tracerGroupInteriorRestori
                     modifiedGroupName = trim(groupItr % memberName) // 
                     call mpas_pool_get_array(tracersInteriorRestoringFi
                                              tracerGroupInteriorRestori
                     call ocn_tracer_interior_restoring_compute(nTracerG
                        tracerGroup, tracerGroupInteriorRestoringRate, t
                     call mpas_timer_stop("interior_restoring_" // trim(
                endif

               !
               ! exponential decay tendency
               !
                if (config_use_tracerGroup_exponential_decay) then
                     call mpas_log_write( &
                        "WARNING: exponential decay not fully tested", &
                        MPAS_LOG_WARN)
                     call mpas_timer_start("exponential decay " // trim(
                     call mpas_pool_get_subpool(forcingPool, 'tracersExp
                     modifiedGroupName = trim(groupItr % memberName) // 
                     call mpas_pool_get_array(tracersExponentialDecayFie
                                              tracerGroupExponentialDeca
                     call ocn_tracer_exponential_decay_compute(nTracerGr
                        tracerGroup, tracerGroupExponentialDecayRate, tr

                     call mpas_timer_stop("exponential decay " // trim(g
                endif

               !
               ! ideal age forcing tendency
               !   note: ocn_tracer_ideal_age_compute resets tracers in 
               !
                if (config_use_tracerGroup_idealAge_forcing) then
                     call mpas_timer_start("ideal age " // trim(groupItr
                     call mpas_log_write( &
                        "WARNING: ideal age not fully tested", &
                        MPAS_LOG_WARN)
                     call mpas_pool_get_subpool(forcingPool, 'tracersIde
                     modifiedGroupName = trim(groupItr % memberName) // 
                     call mpas_pool_get_array(tracersIdealAgeFieldsPool,
                     call ocn_tracer_ideal_age_compute(nTracerGroup, nCe
                          tracerGroupIdealAgeMask, tracerGroup, tracerGr

                     call mpas_timer_stop("ideal age " // trim(groupItr 
                endif

               !
               ! transit-time distribution (TTD) forcing tendency
               !   note: no tendency is actually computed in ocn_tracer_
               !   note: rather, tracerGroup is reset to tracerGroupTTDM
               !
                if (config_use_tracerGroup_ttd_forcing) then
                     call mpas_timer_start("TTD " // trim(groupItr % mem
                     call mpas_log_write( &
                        "WARNING: TTD not fully tested", &
                        MPAS_LOG_WARN)
                     call mpas_pool_get_subpool(forcingPool, 'tracersTTD
                     modifiedGroupName = trim(groupItr % memberName) // 
                     call mpas_pool_get_array(tracersTTDFieldsPool, trim
                     call ocn_tracer_TTD_compute(nTracerGroup, nCells, m
                          tracerGroupTTDMask, tracerGroup, err)

                     call mpas_timer_stop("TTD " // trim(groupItr % memb
                endif

               !
               ! tracer tendency: horizontal advection term -div( layerT
               !

               ! Monotonoic Advection, or standard advection
               ! Tendency for tracer budget is stored within the tracer 
               ! routine

               call ocn_tracer_advection_tend(tracerGroup, normalThickne
                                              dt, meshPool, scratchPool,
                                              trim(groupItr % memberName

               !
               ! tracer tendency: del2 horizontal tracer diffusion, div(
               !
               call ocn_tracer_hmix_tend(meshPool, scratchPool, layerThi
                                         relativeSlopeTopOfEdge, relativ
                                         tracerGroupTend, err)

               !
               ! convert the surface tracer flux into a tracer tendency 
               ! of surface layers
               !
               if (config_compute_active_tracer_budgets) then
                  if ( trim(groupItr % memberName) == 'activeTracers' ) 
                     !$omp do schedule(runtime)
                     do iCell = 1, nCells
                        activeTracerSurfaceFluxTendency(:,:,iCell) = tra
                     end do
                     !$omp end do
                  endif
               endif

               call ocn_tracer_surface_flux_tend(meshPool, fractionAbsor
                                                 tracerGroupSurfaceFlux,
                                                 tracerGroupTend, err)

               !
               ! Performing shortwave absorption
               !
               if ( trim(groupItr % memberName) == 'activeTracers' ) the

                  if (config_compute_active_tracer_budgets) then
                     !$omp do schedule(runtime)
                     do iCell = 1, nCells
                        activeTracerSurfaceFluxTendency(:,:,iCell) = tra
                           - activeTracerSurfaceFluxTendency(:,:,iCell)
                        temperatureShortWaveTendency(:,iCell) = tracerGr
                     end do
                     !$omp end do
                  endif

                  call ocn_tracer_short_wave_absorption_tend(meshPool, s
                           layerThickness, penetrativeTemperatureFlux, p

                  if (config_compute_active_tracer_budgets) then
                     !$omp do schedule(runtime)
                     do iCell = 1, nCells
                        temperatureShortWaveTendency(:,iCell) = tracerGr
                                        temperatureShortWaveTendency(:,i
                     end do
                     !$omp end do
                  endif
               endif

               !
               ! Compute tracer tendency due to non-local flux computed 
               !
               if (config_use_cvmix_kpp) then
                  call mpas_timer_start("non-local flux from KPP")
                  call ocn_compute_KPP_input_fields(statePool, forcingPo
                  if (.not. config_cvmix_kpp_nonlocal_with_implicit_mix)
                     if( trim(groupItr % memberName) == 'activeTracers' 
                        if (config_compute_active_tracer_budgets) then
                           !$omp do schedule(runtime)
                           do iCell = 1, nCells
                              activeTracerNonLocalTendency(:,:,iCell) = 
                           end do
                           !$omp end do
                        endif
                        call ocn_tracer_nonlocalflux_tend(meshPool, vert
                        if (config_compute_active_tracer_budgets) then
                           !$omp do schedule(runtime)
                           do iCell = 1, nCells
                              activeTracerNonLocalTendency(:,:,iCell) = 
                           end do
                           !$omp end do
                        endif
                     else
                        call ocn_tracer_nonlocalflux_tend(meshPool, vert
                     endif
                  end if
                  call mpas_timer_stop("non-local flux from KPP")
               end if

               !
               ! Compute tracer tendency due to production/destruction o
               !
               call ocn_frazil_forcing_tracers(meshPool, tracersPool, gr
            end if
           end if ! active only
         end if
      end do

      call mpas_threading_barrier()
      call mpas_deallocate_scratch_field(normalThicknessFluxField, .true

      call mpas_timer_stop("ocn_tend_tracer")

   end subroutine ocn_tend_tracer!}}}

!***********************************************************************
!
!  routine ocn_tend_freq_filtered_thickness
!
!> \brief   Compute tendencies needed for frequency filtered thickness
!> \author  Mark Petersen
!> \date    July 2013
!> \details
!>  This routine compute high frequency thickness tendency and the
!>  low freqency divergence.  It is only called when
!>  config_freq_filtered_thickness is true (z-tilde)
!
!-----------------------------------------------------------------------
   subroutine ocn_tend_freq_filtered_thickness(tendPool, statePool, diag

      type (mpas_pool_type), intent(inout) :: tendPool !< Input/Output: 
      type (mpas_pool_type), intent(in) :: statePool !< Input: State inf
      type (mpas_pool_type), intent(in) :: diagnosticsPool !< Input: Dia
      type (mpas_pool_type), intent(in) :: meshPool !< Input: Mesh infor
      integer, intent(in), optional :: timeLevelIn !< Input: Time level 

      integer :: timeLevel
      integer :: err, iCell, i, k, iEdge
      integer, pointer :: nCells, nVertLevels
      integer, dimension(:), pointer :: maxLevelCell, maxLevelEdgeBot, n
      integer, dimension(:,:), pointer :: edgesOnCell, edgeSignOnCell

      real (kind=RKIND) :: flux, invAreaCell, div_hu_btr, thickness_filt
         totalThickness
      real (kind=RKIND), dimension(:), pointer :: dvEdge, areaCell
      real (kind=RKIND), dimension(:,:), pointer :: normalVelocity, laye
         layerThickness, &
         lowFreqDivergence, highFreqThickness, &
         tend_lowFreqDivergence, tend_highFreqThickness
      real (kind=RKIND), dimension(:), allocatable:: div_hu

      real (kind=RKIND), pointer :: config_thickness_filter_timescale, c

      call mpas_timer_start("ocn_tend_freq_filtered_thickness")

      err = 0

      if (present(timeLevelIn)) then
         timeLevel = timeLevelIn
      else
         timeLevel = 1
      end if

      call mpas_pool_get_config(ocnConfigs, 'config_thickness_filter_tim
      call mpas_pool_get_config(ocnConfigs, 'config_highFreqThick_restor

      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)

      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'edgeSignOnCell', edgeSignOnCel
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_array(meshPool, 'maxLevelEdgeBot', maxLevelEdge
      call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)

      call mpas_pool_get_array(statePool, 'normalVelocity', normalVeloci
      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      call mpas_pool_get_array(statePool, 'lowFreqDivergence', lowFreqDi
      call mpas_pool_get_array(statePool, 'highFreqThickness', highFreqT

      call mpas_pool_get_array(diagnosticsPool, 'layerThicknessEdge', la

      call mpas_pool_get_array(tendPool, 'lowFreqDivergence', tend_lowFr
      call mpas_pool_get_array(tendPool, 'highFreqThickness', tend_highF

      !
      ! Low Frequency Divergence and high frequency thickness Tendency
      !

      ! Convert restore time from days to seconds
      thickness_filter_timescale_sec = config_thickness_filter_timescale
      highFreqThick_restore_time_sec = config_highFreqThick_restore_time

      allocate(div_hu(nVertLevels))

      !$omp do schedule(runtime) private(div_hu_btr, invAreaCell, i, iEd
      do iCell = 1, nCells
        tend_lowFreqDivergence(:, iCell) = 0.0_RKIND
        tend_highFreqThickness(:, iCell) = 0.0_RKIND
        div_hu(:) = 0.0_RKIND
        div_hu_btr = 0.0_RKIND
        invAreaCell = 1.0_RKIND / areaCell(iCell)

        do i = 1, nEdgesOnCell(iCell)
          iEdge = edgesOnCell(i, iCell)

          do k = 1, maxLevelEdgeBot(iEdge)
            flux = layerThicknessEdge(k, iEdge) * normalVelocity(k, iEdg
            div_hu(k) = div_hu(k) - flux
            div_hu_btr = div_hu_btr - flux
          end do
        end do

        totalThickness = sum(layerThickness(1:maxLevelCell(iCell),iCell)
        do k = 1, maxLevelCell(iCell)

           tend_lowFreqDivergence(k,iCell) = &
              -2.0 * pii / thickness_filter_timescale_sec &
              *(lowFreqDivergence(k,iCell)  - div_hu(k) &
                + div_hu_btr * layerThickness(k,iCell) / totalThickness)

           tend_highFreqThickness(k,iCell) = &
              - div_hu(k) + div_hu_btr * layerThickness(k,iCell) / total
              + use_highFreqThick_restore*( -2.0 * pii / highFreqThick_r

        end do
      end do
      !$omp end do

      deallocate(div_hu)

      !
      !  high frequency thickness tendency: del2 horizontal hhf diffusio
      !
      call ocn_high_freq_thickness_hmix_del2_tend(meshPool, highFreqThic

      call mpas_timer_stop("ocn_tend_freq_filtered_thickness")

   end subroutine ocn_tend_freq_filtered_thickness!}}}

!***********************************************************************
!
!  routine ocn_tendency_init
!
!> \brief   Initializes flags used within tendency routines.
!> \author  Mark Petersen, Doug Jacobsen, Todd Ringler
!> \date    4 November 2011
!> \details
!>  This routine initializes flags related to quantities computed within
!>  other tendency routines.
!
!-----------------------------------------------------------------------
    subroutine ocn_tendency_init(err)!{{{
        integer, intent(out) :: err !< Output: Error flag

        logical, pointer :: config_use_highFreqThick_restore

        err = 0

        call mpas_pool_get_config(ocnConfigs, 'config_use_highFreqThick_

        if (config_use_highFreqThick_restore) then
           use_highFreqThick_restore = 1
        else
           use_highFreqThick_restore = 0
        endif

    end subroutine ocn_tendency_init!}}}

!***********************************************************************

end module ocn_tendency

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
