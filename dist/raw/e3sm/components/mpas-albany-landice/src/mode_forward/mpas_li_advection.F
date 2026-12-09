! Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_advection
!
!> \brief MPAS land ice advection solver
!> \author William Lipscomb, Trevor Hillebrand
!> \date   December 2015, updated Sept 2023 to include FCT
!> \details
!>  This module contains the routines for advecting ice thickness
!>  and tracers for land ice.
!-----------------------------------------------------------------------

module li_advection

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_log

   use li_setup
   use li_mask
   use li_constants
   use li_config
   use li_mesh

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
   public :: li_advection_thickness_tracers, &
             li_layer_normal_velocity, &
             li_update_geometry, &
             li_grounded_to_floating, &
             li_apply_atm_lapse_rate

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

 contains


!***********************************************************************
!
!  subroutine li_advection_thickness_tracers
!
!> \brief   Advection for ice thickness and tracers
!> \author  William Lipscomb, Trevor Hillebrand
!> \date    November 2015, updated Sept 2023 to include FCT
!> \details
!>  This routine (1) computes new values of ice thickness and tracers un
!>  horizontal advection, (2) applies surface and basal mass balance
!>  terms, and (3) remaps tracers back onto the standard vertical grid.
!>  Based on subroutine li_tendency_thickness by Matthew Hoffman
!>  Note: The thickness and tracer fields must have had halo updates
!>        before calling this subroutine.
!-----------------------------------------------------------------------

   subroutine li_advection_thickness_tracers(&
        domain,                 &
        dt,                     &
        meshPool,               &
        velocityPool,           &
        geometryPool,           &
        thermalPool,            &
        scratchPool,            &
        err,                    &
        advectTracersIn)

     use li_setup, only: li_calculate_layerThickness
     use li_tracer_advection_fct, only: li_tracer_advection_fct_tend
     use li_tracer_advection_fct_shared
      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), intent(in) :: &
           dt                     !< Input: time step (s)

      type (mpas_pool_type), intent(in) :: &
           meshPool               !< Input: mesh information

      logical, intent(in), optional :: &
           advectTracersIn        !< Input: if true, then advect tracers
                                  !TODO: Default is false; change to tru

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain  !< Input/Output: doma

      type (mpas_pool_type), intent(inout) :: &
           velocityPool           !< Input/output: velocity information
                                  !                (needs to be inout fo

      type (mpas_pool_type), intent(inout) :: &
           geometryPool           !< Input/output: geometry information 

      type (mpas_pool_type), intent(inout) :: &
           thermalPool            !< Input/output: temperature/enthalpy 

      type (mpas_pool_type), intent(inout) :: &
           scratchPool            !< Input/output: work arrays for trace

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: &
           err                    !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer, pointer :: nVertLevels

      real (kind=RKIND), dimension(:), pointer :: &
           thickness,             & ! ice thickness (updated in this sub
           bedTopography,         & ! bed topography
           sfcMassBal,            & ! surface mass balance (potential fo
           sfcMassBalGradientCorrection, & ! lapse rate correction to sf
           sfcMassBalApplied,     & ! surface mass balance (actually app
           bareIceAblationApplied, & ! ablation (melting) of bare ice (a
           groundedSfcMassBalApplied,     & ! surface mass balance on gr
           basalMassBal,          & ! basal mass balance
           groundedBasalMassBal,  & ! basal mass balance for grounded ic
           floatingBasalMassBal,  & ! basal mass balance for floating ic
           basalMassBalApplied,          & ! basal mass balance limited 
           groundedBasalMassBalApplied,  & ! basal mass balance for grou
           floatingBasalMassBalApplied,  & ! basal mass balance for floa
           dynamicThickening,     & ! dynamic thickening rate
           groundedToFloatingThickness, & ! thickness changing from grou
           fluxAcrossGroundingLine, &     ! magnitude of flux across GL
           fluxAcrossGroundingLineOnCells ! magnitude of flux across GL,

      real (kind=RKIND), dimension(:,:), pointer :: &
           temperature,           & ! interior ice temperature
           waterFrac,             & ! interior water fraction
           drainedInternalMeltRate,      & ! excess internal melt draine
           enthalpy                 ! interior ice enthalpy

      real (kind=RKIND), dimension(:,:), pointer :: &
           layerNormalVelocity,   & ! normal component of velocity on ce
           layerThickness,        & ! thickness of each layer
           layerThicknessOld,     & ! old layer thickness
           layerThicknessEdge,    & ! layer thickness on upstream edge o
           normalVelocity,        & ! horizontal velocity on interfaces
           layerThicknessEdgeFlux   ! higher order thickness flux on lay

      real (kind=RKIND), dimension(:,:,:), pointer :: &
           advectedTracers,       & ! values of advected tracers
           advectedTracersOld       ! old values of advected tracers

      real (kind=RKIND), dimension(:,:), pointer :: &
           surfaceTracers,        & ! tracer values for new ice at upper
           basalTracers             ! tracer values for new ice at lower

      type (field3DReal), pointer :: &
           advectedTracersField,  & ! scratch field containing values of
           advectedTracersOldField  ! scratch field containing old value

      type (field2DReal), pointer :: &
           layerThicknessOldField   ! scratch field containing old value

      type (field2DReal), pointer :: &
           surfaceTracersField,   & ! scratch field containing values of
           basalTracersField        ! scratch field containing values of

      type (field1DInteger), pointer :: &
           cellMaskTemporaryField, & ! scratch field containing old valu
           edgeMaskTemporaryField, &
           vertexMaskTemporaryField, &
           thermalCellMaskField

      ! Allocatable arrays need for flux-corrected transport advection
      real (kind=RKIND), dimension(:,:,:), allocatable :: tend

      integer, dimension(:), pointer :: &
           cellMask,              & ! integer bitmask for cells
           edgeMask,              & ! integer bitmask for edges
           vertexMask,            &
           thermalCellMask

      integer, dimension(:,:), pointer :: cellsOnEdge

      real (kind=RKIND), dimension(:), pointer :: dvEdge

      character (len=StrKIND), pointer :: &
           config_thickness_advection   ! method for advecting thickness

      logical, pointer :: &
           config_print_thickness_advection_info, &  !TODO - change to c
           config_print_thermal_info, &
           config_thermal_calculate_bmb

      real (kind=RKIND), pointer :: &
           config_ice_density,    & ! rhoi
           config_ocean_density,  & ! rhoo
           config_sea_level,      & ! sea level relative to z = 0
           config_thermal_thickness, &
           config_advection_coef_3rd_order

      integer, pointer :: config_num_halos

      logical :: advectTracers     ! if true, then advect tracers as wel

      integer :: iCell1, iCell2, theGroundedCell
      integer, parameter :: horizAdvOrder = 4
      integer, parameter :: vertAdvOrder = 1

      real(kind=RKIND) :: GLfluxSign, thicknessFluxEdge

      integer :: err_tmp
      integer :: nTracers
      integer, pointer :: maxEdges2

      !WHL - debug
      integer, dimension(:), pointer :: indexToCellID, indexToEdgeID
      integer, pointer :: nCells, nEdges
      integer, pointer :: config_stats_cell_ID
      integer :: iEdge, iEdgeOnCell
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: edgesOnCell

      !WHL - debug - for test-case diagnostics
      logical, parameter :: dome_test = .false.
      logical, parameter :: circular_shelf_test = .false.
      integer :: nCellsPerRow
      integer :: nRows
      integer :: i, k, iRow, iCell, iLayer

      if (circular_shelf_test) then
         nCellsPerRow = 40
         nRows = 46
      elseif (dome_test) then
         nCellsPerRow = 30
         nRows = 34
      endif

      err = 0
      err_tmp = 0

      ! Decide whether to advect tracers
      ! If not, then advect thickness only

      if (present(advectTracersIn)) then
         advectTracers = advectTracersIn
      else
         advectTracers = .false.
      endif

      ! get dimensions
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)

      ! get arrays from the geometry pool
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopogra
      call mpas_pool_get_array(geometryPool, 'sfcMassBal', sfcMassBal)
      call mpas_pool_get_array(geometryPool, 'sfcMassBalGradientCorrecti
      call mpas_pool_get_array(geometryPool, 'sfcMassBalApplied', sfcMas
      call mpas_pool_get_array(geometryPool, 'bareIceAblationApplied', b
      call mpas_pool_get_array(geometryPool, 'groundedSfcMassBalApplied'
      call mpas_pool_get_array(geometryPool, 'basalMassBal', basalMassBa
      call mpas_pool_get_array(geometryPool, 'groundedBasalMassBal', gro
      call mpas_pool_get_array(geometryPool, 'floatingBasalMassBal', flo
      call mpas_pool_get_array(geometryPool, 'basalMassBalApplied', basa
      call mpas_pool_get_array(geometryPool, 'groundedBasalMassBalApplie
      call mpas_pool_get_array(geometryPool, 'floatingBasalMassBalApplie
      call mpas_pool_get_array(geometryPool, 'layerThickness', layerThic
      call mpas_pool_get_array(geometryPool, 'layerThicknessEdge', layer
      call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
      call mpas_pool_get_array(geometryPool, 'edgeMask', edgeMask)
      call mpas_pool_get_array(geometryPool, 'vertexMask', vertexMask, t
      call mpas_pool_get_array(geometryPool, 'dynamicThickening', dynami
      call mpas_pool_get_array(geometryPool, 'groundedToFloatingThicknes

      ! get arrays from the velocity pool
      call mpas_pool_get_array(velocityPool, 'layerNormalVelocity', laye
      call mpas_pool_get_array(velocityPool, 'layerThicknessEdgeFlux', l
      call mpas_pool_get_array(velocityPool, 'normalVelocity', normalVel
      call mpas_pool_get_array(velocityPool, 'fluxAcrossGroundingLine', 
      call mpas_pool_get_array(velocityPool, 'fluxAcrossGroundingLineOnC

      ! get arrays from the thermal pool
      call mpas_pool_get_array(thermalPool, 'temperature', temperature)
      call mpas_pool_get_array(thermalPool, 'waterFrac', waterFrac)
      call mpas_pool_get_array(thermalPool, 'enthalpy', enthalpy)
      call mpas_pool_get_array(thermalPool, 'drainedInternalMeltRate', d

      ! get config variables
      call mpas_pool_get_config(liConfigs, 'config_thickness_advection',
      call mpas_pool_get_config(liConfigs, 'config_print_thickness_advec
      call mpas_pool_get_config(liConfigs, 'config_print_thermal_info', 
      call mpas_pool_get_config(liConfigs, 'config_thermal_calculate_bmb
      call mpas_pool_get_config(liConfigs, 'config_thermal_thickness', c
      call mpas_pool_get_config(liConfigs, 'config_ice_density', config_
      call mpas_pool_get_config(liConfigs, 'config_ocean_density', confi
      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_config(liConfigs, 'config_num_halos', config_nu

      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(meshPool, 'maxEdges2', maxEdges2)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellID)
      call mpas_pool_get_array(meshPool, 'indexToEdgeID', indexToEdgeID)
      call mpas_pool_get_config(liConfigs, 'config_stats_cell_ID', confi
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)

      ! get fields from the scratch pool
      ! Note: The advectedTracers field is a scratch field containing on
      !       For example, it contains temperature or enthalpy (dependin

      call mpas_pool_get_field(scratchPool, 'workTracerLevelCell', advec
      call mpas_allocate_scratch_field(advectedTracersField, .true.)
      advectedTracers => advectedTracersField % array

      call mpas_pool_get_field(scratchPool, 'workLevelCell', layerThickn
      call mpas_allocate_scratch_field(layerThicknessOldField, .true.)
      layerThicknessOld => layerThicknessOldField % array

      call mpas_pool_get_field(scratchPool, 'workTracerLevelCell2', adve
      call mpas_allocate_scratch_field(advectedTracersOldField, .true.)
      advectedTracersOld => advectedTracersOldField % array

      call mpas_pool_get_field(scratchPool, 'workTracerCell', surfaceTra
      call mpas_allocate_scratch_field(surfaceTracersField, .true.)
      surfaceTracers => surfaceTracersField % array

      call mpas_pool_get_field(scratchPool, 'workTracerCell2', basalTrac
      call mpas_allocate_scratch_field(basalTracersField, .true.)
      basalTracers => basalTracersField % array

      call mpas_pool_get_field(geometryPool, 'cellMaskTemporary', cellMa
      call mpas_allocate_scratch_field(cellMaskTemporaryField, .true.)

      call mpas_pool_get_field(geometryPool, 'edgeMaskTemporary', edgeMa
      call mpas_allocate_scratch_field(edgeMaskTemporaryField, .true.)

      call mpas_pool_get_field(geometryPool, 'vertexMaskTemporary', vert
      call mpas_allocate_scratch_field(vertexMaskTemporaryField, .true.)

      call mpas_pool_get_field(scratchPool, 'iceCellMask', thermalCellMa
      call mpas_allocate_scratch_field(thermalCellMaskField, .true.)
      thermalCellMask => thermalCellMaskField % array

      ! define max number of advection cells as max number of edges*2
      nAdvCellsMax = maxEdges2

      ! given the old thickness, compute the thickness in each layer
      call li_calculate_layerThickness(meshPool, thickness, layerThickne

      ! Save copies of masks because we need to preserve mask
      ! states prior to advection for accurate time integration.
      ! A mask update is necessary to calculate grounding line flux,
      ! after which we will reset the masks to their previous states.
      cellMaskTemporaryField % array(:) = cellMask(:)
      edgeMaskTemporaryField % array(:) = edgeMask(:)
      vertexMaskTemporaryField % array(:) = vertexMask(:)

      layerThicknessEdgeFlux(:,:) = 0.0_RKIND

      !-----------------------------------------------------------------
      ! Horizontal transport of thickness and tracers
      !-----------------------------------------------------------------

      if ( (trim(config_thickness_advection) .eq. 'fo') .or. &
          (trim(config_thickness_advection) .eq. 'fct') ) then

         if (config_print_thickness_advection_info) then
            call mpas_log_write('Using first-order upwind for thickness 
            call mpas_log_write('advectTracers = $l', logicArgs=(/advect
            if (dome_test) then
               call mpas_log_write(' ')
               call mpas_log_write('Dome test diagnostics:')
            endif
         endif


         if ( (advectTracers) .or. (trim(config_thickness_advection) .eq

            ! Copy the old tracer values into the advectedTracers array.
            ! This requires setting a tracer pointer to either temperatu
            !  depending on the value of config_thermal_solver.
            ! Currently (as of Nov. 2015), this is the only tracer trans
            !  may be added later.

            call tracer_setup(&
                 meshPool,          &
                 geometryPool,      &
                 thermalPool,       &
                 advectedTracers,   &
                 surfaceTracers,    &
                 basalTracers,      &
                 nTracers)

         else   ! no tracer advection; pass a tracer array full of zeroe

            advectedTracers(:,:,:) = 0.0_RKIND

         endif

         if ((trim(config_thickness_advection) .eq. 'fct') .or. &
             (trim(config_tracer_advection) .eq. 'fct' ) ) then
            allocate(tend(nTracers,nVertLevels,nCells+1))
            tend(:,:,:) = 0.0_RKIND
         endif

         ! Transport thickness and tracers
         ! Note:  For the enthalpy scheme, temperature and waterFrac are
         !        variables to be updated, but enthalpy is the advected 
         !        energy conservation).

         if (config_print_thickness_advection_info) then

            do iCell = 1, nCells
               if (indexToCellID(iCell) == config_stats_cell_ID) then
                  call mpas_log_write('Before thickness advection, iCell
                       intArgs=(/iCell, indexToCellID(iCell)/), realArgs
                  do iEdgeOnCell = 1, nEdgesOnCell(iCell)
                     iEdge = edgesOnCell(iEdgeOnCell,iCell)
                     call mpas_log_write('iEdge (local=$i, global=$i), &
                             layerNormalVelocity=$r:', &
                             intArgs=(/iEdge, indexToEdgeID(iEdge)/), &
                             realArgs=(/layerNormalVelocity(1,iEdge)/))
                  enddo
               endif
            enddo
         endif

         ! copy old (input) values of layer thickness and tracers to scr
         layerThicknessOld(:,:) = layerThickness(:,:)
         advectedTracersOld(:,:,:) = advectedTracers(:,:,:)

         ! compute new values of layer thickness and tracers
         if ((trim(config_thickness_advection) .eq. 'fo') .and. &
             ( (trim(config_tracer_advection) .eq. 'fo') .or. &
               (trim(config_tracer_advection) .eq. 'none') ) ) then
             call advect_thickness_tracers_upwind(&
                  dt,                      &
                  meshPool,                &
                  layerNormalVelocity,     &
                  layerThicknessEdge,      &
                  layerThicknessOld,       &
                  advectedTracersOld,      &
                  cellMask,                &
                  edgeMask,                &
                  layerThickness,          &
                  advectedTracers,         &
                  err)
         elseif ((trim(config_thickness_advection) .eq. 'fo') .and. &
                  trim(config_tracer_advection) .eq. 'fct') then
             call advect_thickness_tracers_upwind(&
                  dt,                      &
                  meshPool,                &
                  layerNormalVelocity,     &
                  layerThicknessEdge,      &
                  layerThicknessOld,       &
                  advectedTracersOld,      &
                  cellMask,                &
                  edgeMask,                &
                  layerThickness,          &
                  advectedTracers,         &
                  err)
             ! Reset tracers after fo advection for fct advection
             advectedTracers(:,:,:) = advectedTracersOld(:,:,:)

             ! Pass FO upwind normalThicknessFlux (layerThicknessEdge * 
             ! to fct tracer routine
             call li_tracer_advection_fct_tend(&
                  tend, advectedTracers, layerThicknessOld, &
                  layerThicknessEdge * layerNormalVelocity, 0 * normalVe
                  nTracers, layerThicknessEdgeFlux, computeBudgets=.fals
         elseif (trim(config_thickness_advection) .eq. 'fct') then
             ! Call fct routine for thickness first, and use layerThickn
             ! returned by that call as normalThicknessFlux for call to 
             call li_tracer_advection_fct_tend(&
                  tend(nTracers:,:,:), advectedTracers(nTracers:,:,:), l
                  layerNormalVelocity, 0.0_RKIND * normalVelocity, dt,  
                  1, layerThicknessEdgeFlux, computeBudgets=.false.)
             ! layerThickness is last tracer. However, for some reason
             ! this: layerThickness(:,:) = advectedTracers(nTracers,:,:)
             ! This does conserve mass:
             layerThickness(:,:) = layerThickness(:,:) + tend(nTracers,:

             call mpas_timer_start("halo updates")
             call mpas_dmpar_field_halo_exch(domain, 'layerThicknessEdge
             call mpas_timer_stop("halo updates")

             if (trim(config_tracer_advection) .eq. 'fct') then
                ! Call fct for tracers, using layerThicknessEdgeFlux
                ! from fct thickness advection as normalThicknessFlux
                call li_tracer_advection_fct_tend(&
                     tend(1:nTracers-1,:,:), advectedTracers(1:nTracers-
                     layerThicknessEdgeFlux, 0.0_RKIND * normalVelocity,
                     nTracers-1, computeBudgets=.false.)
             elseif (trim(config_tracer_advection) .eq. 'none') then
                ! do nothing
             else
                err_tmp = 1
                call mpas_log_write(trim(config_tracer_advection) // &
                                    ' tracer advection is not currently 
             endif
         else
            err_tmp = 1
            call mpas_log_write("config_thickness_advection = " // trim(
                                ", config_tracer_advection = " // trim(c
                                " is not a supported combination.", MPAS
         endif

         if (config_print_thickness_advection_info) then
            do iCell = 1, nCells
               if (indexToCellID(iCell) == config_stats_cell_ID) then
                  call mpas_log_write(' ')
                  call mpas_log_write('After thickness advection, iCell 
                  do k = 1, nVertLevels
                     call mpas_log_write("$i $i $r $r", intArgs=(/iCell,
                         realArgs=(/layerThickness(k,iCell), advectedTra
                  enddo
               endif
            enddo
         endif


         ! Calculate dynamicThickening (layerThickness is updated by adv
         dynamicThickening = (sum(layerThickness, 1) - thickness) / dt *


         ! Update the thickness before applying the mass balance, but
         ! do not update masks because mass balance acts on geometry
         ! before advection took place.
         thickness = sum(layerThickness, 1)



         !--------------------------------------------------------------
         ! Add the surface and basal mass balance to the layer thickness
         !--------------------------------------------------------------

         ! Combine various basal mass balance fields based on mask.
         ! Grounded and floating basal mass balance should come from the

         ! TODO: more complicated treatment at GL?

         do iCell = 1, nCells
            if (li_mask_is_grounded_ice(cellMask(iCell))) then
               basalMassBal(iCell) = groundedBasalMassBal(iCell)
            elseif (li_mask_is_floating_ice(cellMask(iCell))) then
               ! Currently, floating and grounded ice are mutually exclu
               ! This could change if the GL is parameterized, in which 
               basalMassBal(iCell) = floatingBasalMassBal(iCell)
            elseif ( .not. (li_mask_is_ice(cellMask(iCell)))) then
               ! We don't allow a positive basal mass balance where ice 
               basalMassBal(iCell) = 0.0_RKIND
            endif
         enddo

         ! It is possible that excess internal melting was computed and 
         ! to the drainedInternalMeltRate array in mpas_li_thermal.F.  I
         ! floatingBasalMassBal should never be altered because it is an
         ! Note: Subroutine basal_melt_floating_ice should be called ear
                  ! calculate a mask to identify ice that is thick enoug
         if (config_thermal_calculate_bmb) then
            do iCell = 1, nCells
               if (thickness(iCell) > config_thermal_thickness) then
                  thermalCellMask(iCell) = 1
                  do k = 1, nVertLevels
                     basalMassBal(iCell) = basalMassBal(iCell) - drained
                  enddo
               else
                  thermalCellMask(iCell) = 0
               endif
            enddo
         endif

         call apply_mass_balance(&
              dt,                  &
              config_ice_density,  &
              cellMask,            &
              bedTopography,       &
              sfcMassBal,          &
              sfcMassBalGradientCorrection, &
              sfcMassBalApplied,   &
              bareIceAblationApplied,      &
              groundedSfcMassBalApplied,   &
              basalMassBal,        &
              basalMassBalApplied, &
              groundedBasalMassBalApplied, &
              floatingBasalMassBalApplied, &
              surfaceTracers,      &
              basalTracers,        &
              layerThickness,      &
              advectedTracers)

         ! Update the thickness and cellMask before the vertical remap c
         ! Note: The thickness field (rather than layerThickness) is the
         !       It should be returned from each subroutine that alters 
         !       updated immediately afterward.

         thickness = sum(LayerThickness, 1)

         !WHL - debug - Get mass balance for test cell
         if (config_print_thickness_advection_info) then
            do iCell = 1, nCells
               if (indexToCellID(iCell) == config_stats_cell_ID) then
                  call mpas_log_write(' ')
                  call mpas_log_write('After apply_mass_balance, indexTo
                          realArgs=(/thickness(iCell)/) )
                  call mpas_log_write('cellMask=$i, is ice=$l, is ground
                       intArgs=(/cellMask(iCell)/), logicArgs=(/li_mask_
                       li_mask_is_grounded_ice(cellMask(iCell)), li_mask
                  call mpas_log_write('basalMassBalApplied=$r, grounded=
                          groundedBasalMassBalApplied(iCell)*31536000./9
               endif
            enddo
         endif

         ! We need an updated set of masks to calculate fluxAcrossGround
         ! but we will reset this to the previous state below for accura
         ! time integration scheme.
         call li_calculate_mask(meshPool, velocityPool, geometryPool, er
         err = ior(err, err_tmp)

         ! Calculate flux across grounding line
         ! Do this after new thickness & mask have been calculated, incl
         fluxAcrossGroundingLine(:) = 0.0_RKIND
         fluxAcrossGroundingLineOnCells(:) = 0.0_RKIND
         do iEdge = 1, nEdges
            if (li_mask_is_grounding_line(edgeMask(iEdge))) then
               iCell1 = cellsOnEdge(1,iEdge)
               iCell2 = cellsOnEdge(2,iEdge)
               if (li_mask_is_grounded_ice(cellMask(iCell1))) then
                  GLfluxSign = 1.0_RKIND ! edge sign convention is posit
                  theGroundedCell = iCell1
               else
                  GLfluxSign = -1.0_RKIND
                  theGroundedCell = iCell2
               endif
               if (trim(config_thickness_advection) == 'fct') then
                  do k = 1, nVertLevels
                     fluxAcrossGroundingLine(iEdge) = fluxAcrossGroundin
                  enddo
               else
                  do k = 1, nVertLevels
                     layerThicknessEdgeFlux(k,iEdge) = layerNormalVeloci
                     fluxAcrossGroundingLine(iEdge) = fluxAcrossGroundin
                  enddo
               endif
               ! assign to grounded cell in fluxAcrossGroundingLineOnCel
               if (thickness(theGroundedCell) <= 0.0_RKIND) then
                  ! This should never be the case, but checking to avoid
                  call mpas_log_write("thickness at a grounding line is 
                  err = ior(err, 1)
                  return
               endif
               fluxAcrossGroundingLineOnCells(theGroundedCell) = fluxAcr
                       fluxAcrossGroundingLine(iEdge) / thickness(theGro
            endif
         enddo ! edges

         ! Reset masks to state before advection and mass balance for
         ! accuracy of time integration scheme.
         cellMask(:) = cellMaskTemporaryField % array(:)
         edgeMask(:) = edgeMaskTemporaryField % array(:)
         vertexMask(:) = vertexMaskTemporaryField % array(:)

         ! Remap tracers to the standard vertical sigma coordinate
         ! Note: If tracers are not being advected, then this subroutine
         !       layer thickness to sigma coordinate values.

         call vertical_remap(thickness, meshPool, layerThickness, advect
         err = ior(err, err_tmp)

         if (config_print_thickness_advection_info) then
            do iCell = 1, nCells
               if (indexToCellID(iCell) == config_stats_cell_ID) then
                  call mpas_log_write(' ')
                  call mpas_log_write('After vertical remap, iCell, new 
                  do k = 1, nVertLevels
                     call mpas_log_write("$i $r $r", intArgs=(/iCell/), 
                             advectedTracers(1,k,iCell)/))
                  enddo
               endif
            enddo
         endif

         if (advectTracers) then

            ! Copy the advectedTracersNew values into the thermal tracer
            ! (temperature, waterFrac, enthalpy)

            call tracer_finish(&
                 meshPool,              &
                 geometryPool,          &
                 thermalPool,           &
                 advectedTracers)
         endif

      elseif (trim(config_thickness_advection) .eq. 'none') then

         ! Do nothing

      else

         call mpas_log_write(trim(config_thickness_advection) // ' is no
                 MPAS_LOG_ERR)
         err_tmp = 1

      end if ! config_thickness_advection

      err = ior(err,err_tmp)

      ! Deallocate arrays for fct
      if ( (trim(config_thickness_advection) .eq. 'fct') .or. &
           (trim(config_tracer_advection) .eq. 'fct') ) then
         deallocate(tend)
      endif

      ! clean up
      call mpas_deallocate_scratch_field(advectedTracersField, .true.)
      call mpas_deallocate_scratch_field(advectedTracersOldField, .true.
      call mpas_deallocate_scratch_field(layerThicknessOldField, .true.)
      call mpas_deallocate_scratch_field(basalTracersField, .true.)
      call mpas_deallocate_scratch_field(surfaceTracersField, .true.)
      call mpas_deallocate_scratch_field(cellMaskTemporaryField, .true.)
      call mpas_deallocate_scratch_field(edgeMaskTemporaryField, .true.)
      call mpas_deallocate_scratch_field(vertexMaskTemporaryField, .true
      call mpas_deallocate_scratch_field(thermalCellMaskField, .true.)

      ! === error check
      if (err > 0) then
         call mpas_log_write("An error has occurred in li_advection_thic
      endif

   !--------------------------------------------------------------------
    end subroutine li_advection_thickness_tracers


!***********************************************************************
!
!  subroutine li_update_geometry
!
!> \brief   Calculates the lower and upper surface
!> \author  Matt Hoffman
!> \date    23 May 2017
!> \details
!>   This routine calculates lowerSurface and upperSurface from thicknes
!>   cellMask, and bedTopography.  It is a standalone routine so it can 
!>   consistently from multiple places as needed.
!-----------------------------------------------------------------------

   subroutine li_update_geometry(geometryPool)

     !-----------------------------------------------------------------
     ! input variables
     !-----------------------------------------------------------------

     !-----------------------------------------------------------------
     ! input/output variables
     !-----------------------------------------------------------------
     type (mpas_pool_type), intent(inout) :: geometryPool !< Input/Outpu

     !-----------------------------------------------------------------
     ! output variables
     !-----------------------------------------------------------------


     !-----------------------------------------------------------------
     ! local variables
     !-----------------------------------------------------------------
     real (kind=RKIND), pointer :: config_sea_level, config_ice_density,
     real (kind=RKIND), dimension(:), pointer :: thickness, upperSurface
        lowerSurface, bedTopography
     integer, dimension(:), pointer :: cellMask
     integer, pointer :: nCells
     integer :: iCell

     call mpas_pool_get_config(liConfigs, 'config_sea_level', config_sea
     call mpas_pool_get_config(liConfigs, 'config_ice_density', config_i
     call mpas_pool_get_config(liConfigs, 'config_ocean_density', config

     call mpas_pool_get_dimension(geometryPool, 'nCells', nCells)

     call mpas_pool_get_array(geometryPool, 'cellMask', cellMask)
     call mpas_pool_get_array(geometryPool, 'thickness', thickness)
     call mpas_pool_get_array(geometryPool, 'upperSurface', upperSurface
     call mpas_pool_get_array(geometryPool, 'lowerSurface', lowerSurface
     call mpas_pool_get_array(geometryPool, 'bedTopography', bedTopograp


     ! Lower surface is based on floatation for floating ice.
     ! For grounded ice (and non-ice areas) it is the bed.
     where ( li_mask_is_floating_ice(cellMask) )
        lowerSurface = config_sea_level - thickness * (config_ice_densit
     elsewhere
        lowerSurface = bedTopography
     end where
     ! Make sure lowerSurface calculation is reasonable.  This check cou
     !do iCell = 1, nCells
     !   if (lowerSurface(iCell) < bedTopography(iCell)) then
     !      call mpas_log_write('lowerSurface less than bedTopography at
     !      err = 1
     !   endif
     !end do

     ! Upper surface is the lower surface plus the thickness
     upperSurface(:) = lowerSurface(:) + thickness(:)

   !--------------------------------------------------------------------
   end subroutine li_update_geometry



!***********************************************************************
! Private subroutines:
!***********************************************************************

!***********************************************************************
!
!  subroutine apply_mass_balance
!
!> \brief   Apply surface and basal mass balance
!> \author  William Lipscomb
!> \date    February 2016
!> \details
!>  This routine applies the surface and basal mass balance, with a
!>  conservative treatment of tracers such as temperature.
!
!-----------------------------------------------------------------------

    subroutine apply_mass_balance(&
              dt,                  &
              rhoi,                &
              cellMask,            &
              bedTopography,       &
              sfcMassBal,          &
              sfcMassBalGradientCorrection, &
              sfcMassBalApplied,   &
              bareIceAblationApplied,      &
              groundedSfcMassBalApplied,   &
              basalMassBal,        &
              basalMassBalApplied, &
              groundedBasalMassBalApplied, &
              floatingBasalMassBalApplied, &
              surfaceTracers,      &
              basalTracers,        &
              layerThickness,      &
              advectedTracers)

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      real (kind=RKIND), intent(in) ::  &
           dt,                 & !< Input: time step (s)
           rhoi                  !< Input: ice density (kg/m^3)

      integer, dimension(:), intent(in) :: cellMask !< Input: mask on ce

      real (kind=RKIND), dimension(:), intent(in) ::  &
           bedTopography,      & !< Input: bed elevation (m)
           sfcMassBal,         & !< Input: surface mass balance (kg/m^2/
           sfcMassBalGradientCorrection, & !< Input: lapse rate correcti
           basalMassBal          !< Input: basal mass balance (kg/m^2/s)

      real(kind=RKIND), dimension(:,:), intent(in) :: &
           surfaceTracers,     & !< Input: tracer values of new ice at u
           basalTracers          !< Input: tracer values of new ice at l

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      real(kind=RKIND), dimension(:,:), intent(inout) :: &
           layerThickness        !< Input/Output: ice thickness in each 

      real(kind=RKIND), dimension(:,:,:), intent(inout) :: &
           advectedTracers       !< Input/Output: tracer values in each 

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------

      real(kind=RKIND), dimension(:), intent(out) :: &
           sfcMassBalApplied !< Output: surface mass balance actually ap

      real(kind=RKIND), dimension(:), intent(out) :: &
           bareIceAblationApplied !< Output: applied bare ice ablation (
                                  ! Note that this is the value that act
                                  
      real(kind=RKIND), dimension(:), intent(out) :: &
           groundedSfcMassBalApplied !< Output: surface mass balance act

      real(kind=RKIND), dimension(:), intent(out) :: &
           basalMassBalApplied,         & !< Output: basal mass balance 
           groundedBasalMassBalApplied, & !< Output: basal mass balance 
           floatingBasalMassBalApplied    !< Output: basal mass balance 
      ! local variables

      real (kind=RKIND) ::  &
           sfcAccum, basalAccum,   & ! surface and basal accumulation (m
           sfcAblat, basalAblat      ! surface and basal ablation (m), p

      real (kind=RKIND), dimension(:), allocatable ::  &
           thckTracerProducts        ! thickness-tracer products

      integer :: nCells     ! number of cells
      integer :: nLayers    ! number of layers
      integer :: nTracers   ! number of tracers
      real (kind=RKIND), pointer :: config_sea_level ! sea level relativ
      logical, pointer :: config_zero_sfcMassBalApplied_over_bare_land

      integer :: iCell, iLayer, iTracer

      nLayers = size(layerThickness,1)
      nCells = size(layerThickness,2)
      nTracers = size(advectedTracers,1)

      allocate(thckTracerProducts(nTracers))

      call mpas_pool_get_config(liConfigs, 'config_sea_level', config_se
      call mpas_pool_get_config(liConfigs, 'config_zero_sfcMassBalApplie
                                config_zero_sfcMassBalApplied_over_bare_

      ! apply surface mass balance
      ! If positive, then add the SMB to the top layer, conserving mass*
      ! If negative, then melt from the top down until the melting term 

      ! Initialize applied SMB and BMB fields
      sfcMassBalApplied(:) = sfcMassBal(:) + sfcMassBalGradientCorrectio
      basalMassBalApplied(:) = basalMassBal(:)

      do iCell = 1, nCells

         ! initialize accumulation/ablation terms

         sfcAccum = 0.0_RKIND
         sfcAblat = 0.0_RKIND
         basalAccum = 0.0_RKIND
         basalAblat = 0.0_RKIND

         ! apply surface mass balance

         ! Zero out any positive surface mass balance for ice-free ocean
         if (sfcMassBalApplied(iCell) > 0.0_RKIND .and. &
            bedTopography(iCell) < config_sea_level .and. .not.(li_mask_
            sfcMassBalApplied(iCell) = 0.0_RKIND
         end if

         ! Zero out positive surface mass balance for bare land cells
         if (config_zero_sfcMassBalApplied_over_bare_land) then
            if (sfcMassBalApplied(iCell) > 0.0_RKIND .and. &
               bedTopography(iCell) >= config_sea_level .and. .not.(li_m
               sfcMassBalApplied(iCell) = 0.0_RKIND
            endif
         endif

         ! surface accumulation
         if (sfcMassBalApplied(iCell) > 0.0_RKIND) then

            ! modify tracers conservatively in top layer

            sfcAccum = sfcMassBalApplied(iCell) * dt / rhoi

            ! compute mass-tracer products in top layer
            thckTracerProducts(:) = layerThickness(1,iCell)*advectedTrac
                                  + sfcAccum * surfaceTracers(:,iCell)

            ! new thickness in top layer
            layerThickness(1,iCell) = layerThickness(1,iCell) + sfcAccum

            ! new tracers in top layer
            advectedTracers(:,1,iCell) = thckTracerProducts(:) / layerTh

         ! surface ablation
         elseif (sfcMassBalApplied(iCell) < 0.0_RKIND) then

            sfcAblat = -1.0_RKIND * sfcMassBalApplied(iCell) * dt /rhoi 

            do iLayer = 1, nLayers
               if (sfcAblat > layerThickness(iLayer,iCell)) then   ! mel
                  sfcAblat = sfcAblat - layerThickness(iLayer,iCell)
                  layerThickness(iLayer,iCell) = 0.0_RKIND
                  advectedTracers(:,iLayer,iCell) = 0.0_RKIND
               else   ! melt part of the layer
                  layerThickness(iLayer,iCell) = layerThickness(iLayer,i
                  sfcAblat = 0.0_RKIND
                  exit
               endif
            enddo

            ! Adjust applied SMB to only be the amount actually applied 
            if (sfcAblat > 0.0_RKIND) then
               sfcMassBalApplied(iCell) = sfcMassBalApplied(iCell) + sfc
               !TODO - If remaining sfcAblat > 0, then keep track of it 
            endif

         endif   ! sfcMassBal > 0

         ! calculate bare ice ablation applied field 
         bareIceAblationApplied(:) = 0.0_RKIND 
         where (sfcMassBalApplied < 0.0_RKIND)
            bareIceAblationApplied = -1.0_RKIND * sfcMassBalApplied
         end where

         ! apply basal mass balance
         if (basalMassBalApplied(iCell) > 0.0_RKIND) then

            ! basal freeze-on
            ! modify tracers conservatively in top layer

            basalAccum = basalMassBalApplied(iCell) * dt / rhoi

            ! compute mass-tracer products in bottom layer
            thckTracerProducts(:) = layerThickness(nLayers,iCell)*advect
                                  + basalAccum * basalTracers(:,iCell)

            ! new thickness in top layer
            layerThickness(nLayers,iCell) = layerThickness(nLayers,iCell

            ! new tracers in top layer
            advectedTracers(:,nLayers,iCell) = thckTracerProducts(:) / l

         elseif (basalMassBalApplied(iCell) < 0.0_RKIND) then

            ! surface ablation from the bottom up

            basalAblat = -basalMassBalApplied(iCell) * dt /rhoi    ! pos

            do iLayer = nLayers, 1, -1
               if (basalAblat > layerThickness(iLayer,iCell)) then   ! m
                  basalAblat = basalAblat - layerThickness(iLayer,iCell)
                  layerThickness(iLayer,iCell) = 0.0_RKIND
                  advectedTracers(:,iLayer,iCell) = 0.0_RKIND
               else   ! melt part of the layer
                  layerThickness(iLayer,iCell) = layerThickness(iLayer,i
                  basalAblat = 0.0_RKIND
                  exit
               endif
            enddo

            if (basalAblat > 0.0_RKIND) then
               basalMassBalApplied(iCell) = basalMassBalApplied(iCell) +
               !TODO - If remaining basalAblat > 0, then keep track of i
            endif

         endif   ! basalMassBalApplied > 0

      enddo   ! iCell

      ! Separate grounded and floating components, as necessary.
      where (li_mask_is_grounded_ice(cellMask) .or. bedTopography > conf
            groundedSfcMassBalApplied = sfcMassBalApplied
      elsewhere
            groundedSfcMassBalApplied = 0.0_RKIND
      end where

      do iCell = 1, nCells
         if (li_mask_is_grounded_ice(cellMask(iCell))) then
            groundedBasalMassBalApplied(iCell) = basalMassBalApplied(iCe
            floatingBasalMassBalApplied(iCell) = 0.0_RKIND
         elseif (li_mask_is_floating_ice(cellMask(iCell))) then
            floatingBasalMassBalApplied(iCell) = basalMassBalApplied(iCe
            groundedBasalMassBalApplied(iCell) = 0.0_RKIND
         else
            groundedBasalMassBalApplied(iCell) = 0.0_RKIND
            floatingBasalMassBalApplied(iCell) = 0.0_RKIND
         endif
      enddo

      deallocate(thckTracerProducts)

    end subroutine apply_mass_balance


!***********************************************************************
!
!  routine li_apply_atm_lapse_rate
!
!> \brief   Build effective SMB and applied SAT from ISMIP6-style fields
!> \details
!>  If config_apply_smb_sat_lapse_rate is enabled, compute
!>  elevation-change corrections only.
!>  Incoming sfcMassBal and surfaceAirTemperature are assumed to already
!>  include any anomaly correction from preprocessing.
!
!-----------------------------------------------------------------------
   subroutine li_apply_atm_lapse_rate(domain, err)

      type (domain_type), intent(inout) :: domain
      integer, intent(out) :: err

      type (block_type), pointer :: block
      type (mpas_pool_type), pointer :: geometryPool, thermalPool

      logical, pointer :: config_apply_smb_sat_lapse_rate

      real (kind=RKIND), dimension(:), pointer :: upperSurface
      real (kind=RKIND), dimension(:), pointer :: sfcMassBalGradientCorr
      real (kind=RKIND), dimension(:), pointer :: sfcMassBalLapseRate
      real (kind=RKIND), dimension(:), pointer :: surfaceElevationRef

      real (kind=RKIND), dimension(:), pointer :: surfaceAirTemperature
      real (kind=RKIND), dimension(:), pointer :: surfaceAirTemperatureA
      real (kind=RKIND), dimension(:), pointer :: surfaceAirTemperatureL

      err = 0

      call mpas_pool_get_config(liConfigs, 'config_apply_smb_sat_lapse_r
                    config_apply_smb_sat_lapse_rate)

      block => domain % blocklist
      do while (associated(block))

         call mpas_pool_get_subpool(block % structs, 'geometry', geometr
         call mpas_pool_get_subpool(block % structs, 'thermal', thermalP

         call mpas_pool_get_array(geometryPool, 'upperSurface', upperSur
         call mpas_pool_get_array(geometryPool, 'sfcMassBalGradientCorre
         call mpas_pool_get_array(geometryPool, 'sfcMassBalLapseRate', s
         call mpas_pool_get_array(geometryPool, 'surfaceElevationRef', s

         call mpas_pool_get_array(thermalPool, 'surfaceAirTemperature', 
         call mpas_pool_get_array(thermalPool, 'surfaceAirTemperatureApp
         call mpas_pool_get_array(thermalPool, 'surfaceAirTemperatureLap

         ! Always initialize applied fields from raw forcing fields.
         sfcMassBalGradientCorrection(:) = 0.0_RKIND
         surfaceAirTemperatureApplied(:) = surfaceAirTemperature(:)

         if (config_apply_smb_sat_lapse_rate) then
            if (minval(surfaceElevationRef(:)) < 0.0_RKIND) then
               call mpas_log_write('surfaceElevationRef contains negativ
                  'All values must be >= 0.', MPAS_LOG_CRIT)
               err = 1
               return
            endif
            sfcMassBalGradientCorrection(:) = sfcMassBalLapseRate(:) * (

            surfaceAirTemperatureApplied(:) = surfaceAirTemperatureAppli
                                              surfaceAirTemperatureLapse
         endif

         block => block % next
      end do

   end subroutine li_apply_atm_lapse_rate

!***********************************************************************
!
!  subroutine tracer_setup
!
!> \brief   Assemble a 3D array for tracer advection
!> \author  William Lipscomb, Trevor Hillebrand
!> \date    November 2015, updated Sept 2023 for FCT
!> \details
!>  This routine assembles a 3D array for tracer advection.
!>  Each tracer in the array is transported conservatively, along
!>  with the layer thickness field.
!
!-----------------------------------------------------------------------

    subroutine tracer_setup(&
         meshPool,         &
         geometryPool,     &
         thermalPool,      &
         advectedTracers,  &
         surfaceTracers,   &
         basalTracers,     &
         nTracers)

      use li_thermal, only: li_temperature_to_enthalpy_kelvin
      use li_tracer_advection_fct
      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
           meshPool             !< Input: mesh information

      type (mpas_pool_type), intent(in) :: &
           geometryPool         !< Input: geometry information

      type (mpas_pool_type), intent(inout) :: &
           thermalPool          !< Input: temperature/enthalpy informati

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:,:), intent(out) :: &
           advectedTracers   ! tracers to be advected
                             ! dimension 1 = maxTracers, 2 = nVertLevels

      real (kind=RKIND), dimension(:,:), intent(out) :: &
           surfaceTracers, & ! tracer values for new ice at upper surfac
           basalTracers      ! tracer values for new ice at lower surfac
                             ! dimension 1 = maxTracers, 2 = nCells

      integer, intent(out)  :: nTracers
      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      character (len=StrKIND), pointer :: &
           config_thermal_solver, &
           config_thickness_advection

      logical, pointer :: &
           config_calculate_damage

      integer, pointer :: &
           nCells                     ! number of cells

      integer, pointer :: &
           nVertLevels      ! number of vertical layers

      real (kind=RKIND), dimension(:,:), pointer :: &
           temperature,             & ! interior ice temperature
           waterFrac,               & ! interior water fraction
           enthalpy,                & ! interior ice enthalpy
           layerThickness

      real (kind=RKIND), dimension(:), pointer :: &
            surfaceAirTemperatureApplied,   & ! surface air temperature 
           basalTemperature           ! basal ice temperature

      real (kind=RKIND), dimension(:), pointer :: &
           layerCenterSigma           ! sigma coordinate at midpoint of 

      real (kind=RKIND), dimension(:), pointer :: &
           thickness                  ! ice thickness

      real (kind=RKIND), dimension(:), pointer :: &
           damage, & ! damage
           passiveTracer2d

      real (kind=RKIND), pointer ::  &
           config_ice_density         ! ice density

      integer :: iCell, iTracer, k, err

      err  = 0

      ! get dimensions
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)

      ! get arrays from mesh pool
      call mpas_pool_get_array(meshPool, 'layerCenterSigma', layerCenter

      ! get arrays from geometry pool
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'layerThickness', layerThic
      call mpas_pool_get_array(geometryPool, 'damage', damage)
      call mpas_pool_get_array(geometryPool, 'passiveTracer2d', passiveT

      ! get arrays from thermal pool
      call mpas_pool_get_array(thermalPool, 'temperature', temperature)
      call mpas_pool_get_array(thermalPool, 'waterFrac', waterFrac)
      call mpas_pool_get_array(thermalPool, 'enthalpy', enthalpy)
      call mpas_pool_get_array(thermalPool, 'surfaceAirTemperatureApplie
      call mpas_pool_get_array(thermalPool, 'basalTemperature', basalTem

      ! get config variables
      call mpas_pool_get_config(liConfigs, 'config_thermal_solver', conf
      call mpas_pool_get_config(liConfigs, 'config_calculate_damage', co
      call mpas_pool_get_config(liConfigs, 'config_ice_density', config_
      call mpas_pool_get_config(liConfigs, 'config_thickness_advection',

      ! initialize
      advectedTracers(:,:,:) = 0.0_RKIND

      ! Notes:
      ! (1) For the enthalpy solver, it is necessary to transport enthal
      !     temperature and waterFrac separately) in order to conserve e
      ! (2) Temperature and waterFrac must be up to date (including halo
      !     before calling this subroutine.
      ! (3) Surface and basal temperature (or enthalpy) are not transpor
      !     values are applied to new accumulation at either surface.
      ! (4) In most cases the surface temperature is equal to min(surfac
      !     so we could set surfaceTracers to surfaceTemperature.  But i
      !     is applied to a previously ice-free cell, then surfaceTemper
      !     initialized to the correct value, so we explicitly use min(s

      iTracer = 0    ! initialize the tracer index

      if (trim(config_thermal_solver) == 'enthalpy') then  ! advect enth

         ! Rather than assume that enthalpy is up to date, recompute it 

         do iCell = 1, nCells

            call li_temperature_to_enthalpy_kelvin(&
                 layerCenterSigma,      &
                 thickness(iCell),      &
                 temperature(:,iCell),  &
                 waterFrac(:,iCell),    &
                 enthalpy(:,iCell))

         enddo

         ! increment the tracer index
         iTracer = iTracer + 1

         ! copy enthalpy to the tracer array
         advectedTracers(iTracer,:,:) = enthalpy(:,:)

         ! set enthalpy of new ice at upper and lower surfaces
         ! convert temperature to enthalpy assuming waterFrac = 0 for ne
         surfaceTracers(iTracer,:) = min(surfaceAirTemperatureApplied(:)
         basalTracers(iTracer,:) = basalTemperature(:) * config_ice_dens

      elseif (trim(config_thermal_solver) == 'temperature') then  ! adve

         ! increment the tracer index
         iTracer = iTracer + 1

         ! copy temperature to the tracer array
         advectedTracers(iTracer,:,:) = temperature(:,:)

         ! set enthalpy of new ice at upper and lower surfaces
         surfaceTracers(iTracer,:) = min(surfaceAirTemperatureApplied(:)
         basalTracers(iTracer,:) = basalTemperature(:)

      endif

      if (config_calculate_damage) then

         ! increment the tracer index
         iTracer = iTracer + 1

         ! copy 2d damage to all vertical levels in the tracer array
         do k = 1, nVertLevels
            advectedTracers(iTracer,k,:) = damage(:)
         enddo

         ! set damage of new ice at upper and lower surfaces to 0
         ! TODO: Assess if this is the most appropriate option.  Other o
         ! or the Nye zero stress value.  BISICLES implementation of the
         ! surface and basal accumulation as we are doing now.
         surfaceTracers(iTracer,:) = 0.0_RKIND
         basalTracers(iTracer,:) = 0.0_RKIND

      endif

      ! always advect passiveTracer2d
      iTracer = iTracer + 1
      ! copy 2d passiveTracer2d to all vertical levels in the tracer arr
      do k = 1, nVertLevels
         advectedTracers(iTracer,k,:) = passiveTracer2d(:)
      enddo
      surfaceTracers(iTracer,:) = 0.0_RKIND
      basalTracers(iTracer,:) = 0.0_RKIND
 
      if (trim(config_thickness_advection) == 'fct') then
         ! increment the tracer index
         iTracer = iTracer + 1

         ! copy 2d thickness to all vertical levels in the tracer array
         advectedTracers(iTracer,:,:) = layerThickness(:,:)
         surfaceTracers(iTracer,:) = 0.0_RKIND
         basalTracers(iTracer,:) = 0.0_RKIND

      endif

      nTracers = iTracer
      ! Note: Other tracers (e.g., ice age) can be added here as needed.
      !       May need to increase maxTracers in the Registry.
      if ( (trim(config_tracer_advection) == 'fct') .or. &
           (trim(config_thickness_advection) == 'fct') ) then
         call li_tracer_advection_fct_init(err)

         if (err /= 0) then
            call mpas_log_write(                                 &
               'Error encountered during fct tracer advection init', &
               MPAS_LOG_ERR)
         endif
      endif

    end subroutine tracer_setup

!***********************************************************************
!
!  subroutine tracer_finish
!
!> \brief   Copy the new tracer values into prognostic arrays
!> \author  William Lipscomb
!> \date    November 2015
!> \details
!>  Given the new tracers after advection, this routine copies values
!>  into the appropriate prognostic arrays (e.g, temperature or enthalpy
!
!-----------------------------------------------------------------------

    subroutine tracer_finish(&
         meshPool,           &
         geometryPool,       &
         thermalPool,        &
         advectedTracers)

      use li_thermal, only: li_enthalpy_to_temperature_kelvin

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:,:), intent(in) :: &
           advectedTracers      !< Input: advected tracers
                                !         dimension 1 = maxTracers, 2 = 

      type (mpas_pool_type), intent(in) :: &
           meshPool             !< Input: mesh information

      type (mpas_pool_type), intent(in) :: &
           geometryPool         !< Input: geometry information

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(inout) :: &
           thermalPool          !< Input/output: temperature/enthalpy in

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      character (len=StrKIND), pointer :: &
           config_thermal_solver

      logical, pointer :: &
           config_calculate_damage

      integer, pointer :: &
           nCellsSolve                ! number of locally owned cells

      real (kind=RKIND), dimension(:), pointer :: &
           layerCenterSigma           ! sigma coordinate at midpoint of 

      real (kind=RKIND), dimension(:), pointer :: &
           thickness                  ! ice thickness

      real (kind=RKIND), dimension(:), pointer :: &
           damage, & ! damage
           passiveTracer2d

      real (kind=RKIND), dimension(:,:), pointer :: &
           temperature,             & ! interior ice temperature
           waterFrac,               & ! water fraction
           enthalpy                   ! interior ice enthalpy

      real (kind=RKIND), dimension(:), pointer :: layerThicknessFraction

      integer :: iCell, iTracer

      ! get dimensions
      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)

      ! get arrays from mesh pool
      call mpas_pool_get_array(meshPool, 'layerCenterSigma', layerCenter
      call mpas_pool_get_array(meshPool, 'layerThicknessFractions', laye

      ! get arrays from geometry pool
      call mpas_pool_get_array(geometryPool, 'thickness', thickness)
      call mpas_pool_get_array(geometryPool, 'damage', damage)
      call mpas_pool_get_array(geometryPool, 'passiveTracer2d', passiveT

      ! get arrays from thermal pool
      call mpas_pool_get_array(thermalPool, 'temperature', temperature)
      call mpas_pool_get_array(thermalPool, 'waterFrac', waterFrac)
      call mpas_pool_get_array(thermalPool, 'enthalpy', enthalpy)

      ! get config variables
      call mpas_pool_get_config(liConfigs, 'config_thermal_solver', conf
      call mpas_pool_get_config(liConfigs, 'config_calculate_damage', co

      iTracer = 0

      if (trim(config_thermal_solver) == 'enthalpy') then

         iTracer = iTracer + 1

         ! update the enthalpy
         enthalpy(:,:) = advectedTracers(iTracer,:,:)

         ! given the enthalpy, compute the temperature and water fractio

         do iCell = 1, nCellsSolve

            call li_enthalpy_to_temperature_kelvin(&
                 layerCenterSigma,                           &
                 thickness(iCell),                           &
                 enthalpy(:,iCell),     &
                 temperature(:,iCell),  &
                 waterFrac(:,iCell))

         enddo

      elseif (trim(config_thermal_solver) == 'temperature') then

         iTracer = iTracer + 1

         ! update the temperature
         temperature(:,:) = advectedTracers(iTracer,:,:)

      endif

      if (config_calculate_damage) then

         iTracer = iTracer + 1

         do iCell = 1, nCellsSolve
            damage(iCell) = sum(advectedTracers(iTracer,:,iCell) * layer
         enddo
      endif

      ! Always advect passiveTracer2d
      iTracer = iTracer + 1
      do iCell = 1, nCellsSolve
         passiveTracer2d(iCell) = sum(advectedTracers(iTracer,:,iCell) *
      enddo

      ! Note: Other tracers (e.g., ice age) can be added here as needed.
      !       May need to increase maxTracers in the Registry.

    end subroutine tracer_finish

!***********************************************************************

!  routine advect_thickness_tracers_upwind
!
!> \brief   Advect thickness and tracers using a first-order upwind sche
!> \author  William Lipscomb
!> \date    November 2015
!> \details
!>  This routine computes new values of the thickness and tracers in eac
!>  under horizontal advection using a first-order upwind scheme.
!>  Based on subroutine tend_layerThickness_fo_upwind by Matthew Hoffman
!
!-----------------------------------------------------------------------

    subroutine advect_thickness_tracers_upwind(&
         dt,                     &
         meshPool,               &
         layerNormalVelocity,    &
         layerThicknessEdge,     &
         layerThicknessOld,      &
         tracersOld,             &
         cellMask,               &
         edgeMask,               &
         layerThicknessNew,      &
         tracersNew,             &
         err,                    &
         advectTracersIn)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), intent(in) :: &
           dt                    !< Input: time step (s)

      type (mpas_pool_type), intent(in) :: &
           meshPool              !< Input: mesh information

      real (kind=RKIND), dimension(:,:), intent(in) :: &
           layerNormalVelocity,& !< Input: normal velocity averaged from
           layerThicknessEdge    !< Input: layer thickness on upstream e

      logical, intent(in), optional :: &
           advectTracersIn       !< Input: if true, then advect tracers 
                                 !  Default (if not passed in) is to adv

      real (kind=RKIND), dimension(:,:), intent(in) :: &
           layerThicknessOld     !< Input: layer thickness

      real (kind=RKIND), dimension(:,:,:), intent(in) :: &
           tracersOld            !< Input: tracer values

      integer, dimension(:), intent(in) :: &
           cellMask              !< Input: mask on cells

      integer, dimension(:), intent(in) :: &
           edgeMask              !< Input: mask on edges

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

      real (kind=RKIND), dimension(:,:), intent(out) :: &
           layerThicknessNew     !< Output: layer thickness

      real (kind=RKIND), dimension(:,:,:), intent(out) :: &
           tracersNew            !< Output: tracer values

      integer, intent(out) :: &
           err                   !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer, pointer :: &
           nCellsSolve,     & ! number of locally owned cells
           nVertLevels,     & ! number of vertical layers
           nEdges             ! number of edges

      integer, dimension(:), pointer :: &
           nEdgesOnCell       ! number of edges on each cell

      integer, dimension(:,:), pointer :: &
           cellsOnEdge,     & ! index for 2 cells on each edge
           edgesOnCell,     & ! index for edges on each cell
           edgeSignOnCell     ! sign of edges on each cell

      real (kind=RKIND), dimension(:), pointer :: &
           dvEdge,          & ! distance between vertices on each edge
           dcEdge,          & ! distance between cell centers on each ed
           areaCell           ! area of each cell

      logical, pointer :: &
           config_print_thickness_advection_info

      integer, dimension(:), pointer :: &
           indexToCellID,   & ! global index for local cells
           indexToEdgeID      ! global index for local edges

      integer, pointer :: &
           config_stats_cell_ID      ! global index of diagnostic cell

      real (kind=RKIND) :: &
           invAreaCell,            & ! 1.0/areaCell
           thicknessFluxEdge,      & ! thickness flux on an edge
           thicknessTendency,      & ! net thickness tendency for a cell
           newThickness              ! new layer thickness

      integer :: iEdge, iCell, iCell1, iCell2, iEdgeOnCell, k

      integer :: nTracers            ! number of tracers

      logical :: advectTracers       ! if true, then advect tracers as w

      real (kind=RKIND), dimension(:), allocatable :: &
           tracersEdge,             &! upstream tracer values on an edge
           thicknessTracerTendency, &! net thickness*tracer tendency for
           newThicknessTracers       ! new values of thickness*tracer

      real (kind=RKIND), parameter :: bigNumber = 1.0e11_RKIND
      ! This is ~5000 years in seconds, but it is small enough not to ov

      real(kind=RKIND) :: velSign     ! = 1.0_RKIND or -1.0_RKIND depend
      real(kind=RKIND) :: GLfluxSign

      integer :: err_tmp

      ! Variables for optional conservation check
      ! Note: This conservation check workw on one process only.
      !       For multiprocess runs, the conservation check would requir
      !        and would need to be outside a block loop.
      logical, parameter :: checkConservation = .false.
      real (kind=RKIND) :: initVolumeSum, finalVolumeSum, difference
      real (kind=RKIND) :: initEnergySum, finalEnergySum
      real (kind=RKIND), parameter :: eps11 = 1.e-11_RKIND

      err = 0

      if (present(advectTracersIn)) then
         advectTracers = advectTracersIn
      else
         advectTracers = .true.
      endif

      nTracers = size(tracersOld,1)

      ! allocate temporary arrays
      allocate(tracersEdge(nTracers))
      allocate(thicknessTracerTendency(nTracers))
      allocate(newThicknessTracers(nTracers))

      ! get dimensions
      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)

      ! get mesh arrays
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'edgeSignOnCell', edgeSignOnCel
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
      call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
      call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellID)
      call mpas_pool_get_array(meshPool, 'indexToEdgeID', indexToEdgeID)

      ! get config variables
      call mpas_pool_get_config(liConfigs, 'config_print_thickness_advec
      call mpas_pool_get_config(liConfigs, 'config_stats_cell_ID', confi

      if (checkConservation) then

         ! compute initial ice volume (= area*thickness) and energy (= a
         initVolumeSum = 0.0_RKIND
         initEnergySum = 0.0_RKIND
         do iCell = 1, nCellsSolve
            initVolumeSum = initVolumeSum + areaCell(iCell) * sum(layerT
            initEnergySum = initEnergySum + areaCell(iCell) * sum(layerT
         enddo

      endif


      ! Note: This loop structure (nCells loop outside nEdgesOnCell loop
      !       across each edge. But upwind advection is cheap, so the ex

      ! loop over locally owned cells
      do iCell = 1, nCellsSolve

         invAreaCell = 1.0_RKIND / areaCell(iCell)

         if (indexToCellID(iCell) == config_stats_cell_ID .and. config_p
            call mpas_log_write('In advect_thickness_tracer, iCell (loca
               intArgs=(/iCell, indexToCellID(iCell)/))
            call mpas_log_write('k, iEdgeOnCell, layerNormalVelocity, la
               'thicknessFluxEdge, thicknessTendency, thicknessTracerTen
         endif

         ! loop over layers
         do k = 1, nVertLevels

            ! initialize the tendencies for this layer
            thicknessTendency = 0.0_RKIND
            thicknessTracerTendency(:) = 0.0_RKIND

            ! compute fluxes for each edge of the cell
            do iEdgeOnCell = 1, nEdgesOnCell(iCell)

               iEdge = edgesOnCell(iEdgeOnCell, iCell)
               iCell1 = cellsOnEdge(1,iEdge)
               iCell2 = cellsOnEdge(2,iEdge)

               ! Increment the thickness and thickness*tracer tendencies

               thicknessFluxEdge = layerNormalVelocity(k,iEdge) * dvEdge
               thicknessTendency = thicknessTendency &
                                 + edgeSignOnCell(iEdgeOnCell,iCell) * t

               if (advectTracers) then

                  velSign = sign(1.0_RKIND, layerNormalVelocity(k,iEdge)

                  ! Assign the upwind tracer values to each edge
                  ! Note: layerThicknessEdge is passed in and does not n

                  tracersEdge(:) = max(velSign * tracersOld(:,k,iCell1),
                                       velSign * (-1.0_RKIND) * tracersO

                  thicknessTracerTendency(:) = thicknessTracerTendency(:
                                             + edgeSignOnCell(iEdgeOnCel

               endif   ! advectTracers

               !WHL - debug
               if (indexToCellID(iCell) == config_stats_cell_ID .and. k=
                  call mpas_log_write("$i $i $r $r $r $r $r", &
                        intArgs=(/k, iEdgeOnCell/), realArgs=(/layerNorm
                        layerThicknessEdge(k,iEdge), thicknessFluxEdge, 
               endif

            enddo      ! iEdgeOnCell

            ! Compute the new layer thickness and tracers

            if (advectTracers) then

               ! new thickness*tracer products
               newThicknessTracers(:) = layerThicknessOld(k,iCell)*trace

               ! new layer thickness
               layerThicknessNew(k,iCell) = layerThicknessOld(k,iCell) +

               ! new tracers
               if (layerThicknessNew(k,iCell) > 0.0_RKIND) then
                  tracersNew(:,k,iCell) = newThicknessTracers(:) / layer
               else
                  tracersNew(:,k,iCell) = 0.0_RKIND
               endif

            else   ! advecting thickness only

               layerThicknessNew(k,iCell) = layerThicknessOld(k,iCell) +

            endif  ! advectTracers

         enddo     ! k

      enddo   ! iCell


      if (checkConservation) then

         ! compute final ice volume (= area*thickness) and energy (= are
         finalVolumeSum = 0.0_RKIND
         finalEnergySum = 0.0_RKIND
         do iCell = 1, nCellsSolve
            finalVolumeSum = finalVolumeSum + areaCell(iCell) * sum(laye
            finalEnergySum = finalEnergySum + areaCell(iCell) * sum(laye
         enddo

         if (config_print_thickness_advection_info) then
            call mpas_log_write('init volume, final volume, difference: 
               realArgs=(/initVolumeSum, finalVolumeSum, finalVolumeSum 
            call mpas_log_write('init energy, final energy, difference: 
               realArgs=(/initEnergySum, finalEnergySum, finalEnergySum 
         endif

         !TODO - Make these fatal errors instead of warnings?
         difference = abs(finalVolumeSum - initVolumeSum)
         if (difference/initVolumeSum > eps11) then
            call mpas_log_write('upwind advection, mass conservation err
            call mpas_log_write('init volume, final volume, difference: 
               realArgs=(/initVolumeSum, finalVolumeSum, finalVolumeSum 
         endif

         difference = abs(finalEnergySum - initEnergySum)
         if (difference/initEnergySum > eps11) then
            call mpas_log_write('upwind advection, mass*tracer conservat
            call mpas_log_write('init energy, final energy, difference: 
               realArgs=(/initEnergySum, finalEnergySum, finalEnergySum 
         endif

      endif

      ! clean up
      deallocate(tracersEdge)
      deallocate(thicknessTracerTendency)
      deallocate(newThicknessTracers)

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in advect_thickness
      endif

   !--------------------------------------------------------------------

    end subroutine advect_thickness_tracers_upwind

!***********************************************************************

!  routine li_layer_normal_velocity
!
!> \brief   Compute layer normal velocity and diagnose the advective CFL
!> \author  William Lipscomb
!> \date    January 2016
!> \details
!>  This routine computed layer normal velocities on each edge in prepar
!>  for advection. Given these velocities, it diagnoses the advective CF
!>  for the edges on this block. The logic here was originally part of
!>  subroutine advect_thickness_tracers_upwind, but was moved to a separ
!>  subroutine so that an adaptive timestep could be diagnosed at the st
!>  of the time step.
!
!-----------------------------------------------------------------------

    subroutine li_layer_normal_velocity(&
         meshPool,               &
         normalVelocity,         &
         edgeMask,               &
         layerNormalVelocity,    &
         minOfMaxAllowableDt,    &
         err)

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
           meshPool              !< Input: mesh information

      real (kind=RKIND), dimension(:,:), intent(in) :: &
           normalVelocity        !< Input: normal velocity on cell edges

      integer, dimension(:), intent(in) :: &
           edgeMask  !< Input: normal velocity on cell edges

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(out) :: &
           layerNormalVelocity     !< Output: normal velocity on cell ed

      real (kind=RKIND), intent(out) :: &
           minOfMaxAllowableDt     !< Output: maximum allowable dt based

      integer, intent(out) :: &
           err                     !< Output: error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer, pointer :: &
           nEdges,     & ! number of edges
           nVertLevels        ! number of vertical layers

      real (kind=RKIND), dimension(:), pointer :: &
           dcEdge             ! distance between cell centers on each ed

      logical, pointer :: &
           config_print_thickness_advection_info

      integer, dimension(:), pointer :: &
           indexToEdgeID      ! global index for edges

      real (kind=RKIND) :: &
           maxAllowableDt     ! max allowable dt based on advective CFL 

      integer :: iEdge, k

      real (kind=RKIND), parameter :: bigNumber = 1.0e11_RKIND
      ! This is ~5000 years in seconds, but is small enough not to overf

      err = 0

      ! get dimensions
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)

      ! get mesh arrays
      call mpas_pool_get_array(meshPool, 'dcEdge', dcEdge)
      call mpas_pool_get_array(meshPool, 'indexToEdgeID', indexToEdgeID)

      ! get config variables
      call mpas_pool_get_config(liConfigs, 'config_print_thickness_advec

      ! initialize output variables
      minOfMaxAllowableDt = bigNumber

      ! loop over edges
      do iEdge = 1, nEdges

         if (li_mask_is_dynamic_ice(edgeMask(iEdge))) then

         ! loop over layers
         do k = 1, nVertLevels

            ! average normal velocities from layer interfaces to layer m
            layerNormalVelocity(k,iEdge) = 0.5_RKIND * (normalVelocity(k

            ! Check for potential CFL violation
            if (abs(layerNormalVelocity(k,iEdge)) > 0.0_RKIND) then
               maxAllowableDt = (0.5_RKIND * dcEdge(iEdge)) / abs(layerN
            else
               maxAllowableDt = bigNumber
            endif

            minOfMaxAllowableDt = min(minOfMaxAllowableDt, maxAllowableD

         enddo     ! k

         else
            layerNormalVelocity(:,iEdge) = 0.0_RKIND
         endif

      enddo   ! iEdge

      ! === error check
      if (err > 0) then
          call mpas_log_write("An error has occurred in li_layer_normal_
      endif

   !--------------------------------------------------------------------

    end subroutine li_layer_normal_velocity

!-----------------------------------------------------------------------
!
!  subroutine vertical_remap
!
!> \brief   Vertical remapping of thickness and tracers
!> \author  Matt Hoffman
!> \date    October 2013; revised November 2015
!> \details
!>  This routine performs vertical remapping of thickness and tracers fr
!>  coordinate system to another, as is required for our sigma coordinat
!>  The remapping is first-order accurate.
!>  This uses code from the CISM glissade_transport.F90 module written b
!>  I have altered the array structures to work with MPAS and refactored
!>  It now does all calculations column-wise, so it can be vectorized us
!>  OpenMP over either blocks or cells.
!
!-----------------------------------------------------------------------
   subroutine vertical_remap(thickness, meshPool, layerThickness, tracer

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         meshPool          !< Input: LI mesh information

      real(kind=RKIND), dimension(:), intent(in) :: &
         thickness         !< Input: ice thickness

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         layerThickness    !< Input/Output: thickness of layers (to be u

      real (kind=RKIND), dimension(:,:,:), intent(inout) :: &
         tracers           !< Input/Output: tracer values (to be updated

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

      ! pointers to mesh arrays
      real (kind=RKIND), dimension(:), pointer :: layerThicknessFraction
      integer, dimension(:), pointer :: indexToCellID

      ! local arrays
      real (kind=RKIND), dimension(:), allocatable :: layerInterfaceSigm
      real (kind=RKIND), dimension(:,:), allocatable :: hTsum

      ! counters, mesh variables, index variables
      integer, pointer :: nCells, nVertLevels
      integer :: nTracers, iCell, k, k1, k2, nt

      ! stuff for making calculations
      real(kind=RKIND) :: zhi, zlo, hOverlap

      ! variables for optional conservation check
      ! set to 'true' for now, since it is inexpensive and might catch p
      logical, parameter :: checkConservation = .true.
      real (kind=RKIND) :: initEnergySum, finalEnergySum, difference
      real (kind=RKIND), parameter :: eps11 = 1.e-11_RKIND

      err = 0

      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      nTracers = size(tracers, 1)

      call mpas_pool_get_array(meshPool, 'layerThicknessFractions', laye
      call mpas_pool_get_array(meshPool, 'layerInterfaceSigma', layerInt
      call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellID)

      allocate(layerInterfaceSigma_Input(nVertLevels+1))
      allocate(hTsum(nTracers, nVertLevels))

      ! loop over cells
      do iCell = 1, nCells

         if (checkConservation) then   ! compute sum of layerThickness*t
            initEnergySum = sum(layerThickness(:,iCell)*tracers(1,:,iCel
         endif

         if (thickness(iCell) > 0.0_RKIND) then

            ! *** Calculate vertical sigma coordinates of each layer int
            !     (we already have the desired new sigma-based state as 

            layerInterfaceSigma_Input(1) = 0.0_RKIND
            do k = 2, nVertLevels
               layerInterfaceSigma_Input(k) = layerInterfaceSigma_Input(
            end do
            layerInterfaceSigma_Input(nVertLevels+1) = 1.0_RKIND

            ! *** Compute new layer thicknesses (layerInterfaceSigma coo

            do k = 1, nVertLevels
               layerThickness(k,iCell) = layerThicknessFractions(k) * th
            end do

            !-----------------------------------------------------------
            ! Compute sum of h*T for each new layer (k2) by integrating
            ! over the regions of overlap with old layers (k1).
            ! Note: It might be worth trying a more efficient
            !       search algorithm if the number of layers is large.
            !       This algorithm scales as nlyr^2.
            !-----------------------------------------------------------

            do k2 = 1, nVertLevels
               hTsum(:,k2) = 0.0_RKIND
               do k1 = 1, nVertLevels
                  do nt = 1, nTracers
                     zhi = min (layerInterfaceSigma_Input(k1+1), layerIn
                     zlo = max (layerInterfaceSigma_Input(k1), layerInte
                     hOverlap = max (zhi-zlo, 0.0_RKIND) * thickness(iCe
                     hTsum(nt,k2) = htsum(nt,k2) + tracers(nt,k1,iCell) 
                  enddo         ! nt
               enddo            ! k1
            enddo               ! k2

            !-----------------------------------------------------------
            ! Compute tracer values in new layers
            !-----------------------------------------------------------

            do k = 1, nVertLevels
               do nt = 1, nTracers
                  if (layerThickness(k, iCell) > 0.0_RKIND) then
                     tracers(nt,k,iCell) = hTsum(nt,k) / (layerThickness
                  else
                     tracers(nt,k,iCell) = 0.0_RKIND
                  endif
               enddo         ! nt
            enddo            ! k

         endif    ! thickness > 0.0

         if (checkConservation) then   ! compute new sum of layerThickne
            finalEnergySum = sum(layerThickness(:,iCell)*tracers(1,:,iCe
            difference = abs(finalEnergySum - initEnergySum)
            if (initEnergySum > eps11) then
               if (difference/initEnergySum > eps11) then
                  call mpas_log_write('vertical_remap, mass*tracer conse
                     MPAS_LOG_WARN, intArgs=(/indexToCellID(iCell)/))
                  call mpas_log_write('init energy, final energy, differ
                     realArgs=(/initEnergySum, finalEnergySum, finalEner
               endif
            endif
         endif

      enddo ! nCellsSolve

      ! clean up
      deallocate(layerInterfaceSigma_Input)
      deallocate(hTsum)

    end subroutine vertical_remap

    subroutine li_grounded_to_floating(cellMaskOrig, cellMaskNew, thickn
      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------
      integer, dimension(:), intent(in) :: &
         cellMaskOrig          !< Input: mask for cells before advection

      integer, dimension(:), intent(in) :: &
         cellMaskNew          !< Input: mask for cells after advection

      real(kind=RKIND), dimension(:), intent(in) :: &
         thicknessOrig         !< Input: ice thickness before advection

      real(kind=RKIND), dimension(:), intent(in) :: &
         thicknessNew         !< Input: ice thickness after advection

      integer, pointer, intent(in) :: &
         nCells
      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------
      real(kind=RKIND), dimension(:), intent(out) :: &
         groundedToFloatingThickness         !< Input: ice thickness

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------
      integer :: iCell

      groundedToFloatingThickness(:) = 0.0_RKIND

      do iCell = 1, nCells
        ! find locations that had grounded ice before but now have *dyna
        if (li_mask_is_grounded_ice(cellMaskOrig(iCell)) .and. &
            li_mask_is_dynamic_ice(cellMaskNew(iCell)) .and. &
            li_mask_is_floating_ice(cellMaskNew(iCell)) ) then
           ! Use the old thickness when calculating volume lost from gro
           groundedToFloatingThickness(iCell) = thicknessOrig(iCell)

        ! find locations that had *dynamic* floating ice before but now 
        else if (li_mask_is_floating_ice(cellMaskOrig(iCell)) .and. &
                 li_mask_is_dynamic_ice(cellMaskOrig(iCell)) .and. &
                 li_mask_is_grounded_ice(cellMaskNew(iCell)) ) then
           ! Use the new thickness when calculating volume gained in gro
           groundedToFloatingThickness(iCell) = -1.0_RKIND * thicknessNe
        endif
      enddo

    end subroutine li_grounded_to_floating

!***********************************************************************

 end module li_advection

