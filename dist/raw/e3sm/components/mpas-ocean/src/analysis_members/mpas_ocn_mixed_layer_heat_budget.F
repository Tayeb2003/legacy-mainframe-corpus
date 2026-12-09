! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_mixed_layer_heat_budget
!
!> \brief MPAS ocean analysis mode member: mixed_layer_heat_budget
!> \author Luke Van Roekel
!> \date   5/20/2020
!> \details
!>  MPAS ocean analysis mode member: mixed_layer_heat_budget
!>      Computes the heat budget integrated over the mixed layer
!-----------------------------------------------------------------------

module ocn_mixed_layer_heat_budget

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timekeeping
   use mpas_stream_manager
   use mpas_log

   use ocn_constants
   use ocn_diagnostics_variables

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

   public :: ocn_init_mixed_layer_heat_budget, &
             ocn_compute_mixed_layer_heat_budget, &
             ocn_restart_mixed_layer_heat_budget, &
             ocn_finalize_mixed_layer_heat_budget

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_mixed_layer_heat_budget
!
!> \brief   Initialize MPAS-Ocean analysis member
!> \author Luke Van Roekel
!> \date    5/20/2020
!> \details
!>  This routine conducts all initializations required for the
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_init_mixed_layer_heat_budget(domain, err) !{{{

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

      type(domain_type), intent(inout) :: domain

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

   end subroutine ocn_init_mixed_layer_heat_budget !}}}

!***********************************************************************
!
!  routine ocn_compute_mixed_layer_heat_budget
!
!> \brief   Compute MPAS-Ocean analysis member
!> \author  Luke Van Roekel
!> \date    5/20/2020
!> \details
!>  This routine conducts all computation required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_compute_mixed_layer_heat_budget(domain, timeLevel, err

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

      type(domain_type), intent(inout) :: domain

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

      type(mpas_pool_type), pointer :: mixedLayerHeatBudgetAMPool
      type(mpas_pool_type), pointer :: mixedLayerDepthsAMPool
      type(dm_info) :: dminfo
      type(block_type), pointer :: block
      type(mpas_pool_type), pointer :: statePool
      type(mpas_pool_type), pointer :: meshPool
      type(mpas_pool_type), pointer :: tracersPool
      type(mpas_pool_type), pointer :: tracerTendPool
      type(mpas_pool_type), pointer :: tendPool

      ! Here are some example variables which may be needed for your ana
      integer, pointer :: nVertLevels, nCellsSolve
      integer :: iTracer, k, iCell, num_tracers
      integer, dimension(:), pointer :: maxLevelCell
      integer, pointer :: index_temperature

      real(kind=RKIND), dimension(:, :, :), pointer :: &
          tracers, tracerTend
      real(kind=RKIND), dimension(:, :), pointer :: activeTracerForcingM
          activeTracerNonLocalMLTend, activeTracerHorMixMLTend, activeTr
          activeTracerHorAdvectionMLTend, activeTracerVertAdvectionMLTen
          layerThickness, activeTracersTendML
      real(kind=RKIND), dimension(:), pointer :: bruntVaisalaFreqML
      real(kind=RKIND) :: depth, difference
      err = 0

      dminfo = domain%dminfo

      block => domain%blocklist
      do while (associated(block))
         call mpas_pool_get_subpool(block%structs, 'state', statePool)
         call mpas_pool_get_subpool(block%structs, 'mesh', meshPool)
         call mpas_pool_get_subpool(block%structs, 'mixedLayerHeatBudget
         call mpas_pool_get_subpool(block%structs, 'mixedLayerDepthsAM',
         call mpas_pool_get_subpool(block%structs, 'tend', tendPool)
         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_subpool(tendPool, 'tracersTend', tracerTendP

         call mpas_pool_get_dimension(block%dimensions, 'nVertLevels', n
         call mpas_pool_get_dimension(block%dimensions, 'nCellsSolve', n

         call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell

         call mpas_pool_get_array(statePool, 'layerThickness', layerThic

         call mpas_pool_get_array(mixedLayerHeatBudgetAMPool, 'activeTra
                                  activeTracerForcingMLTend)
         call mpas_pool_get_array(mixedLayerHeatBudgetAMPool, 'activeTra
                                  activeTracerNonLocalMLTend)
         call mpas_pool_get_array(mixedLayerHeatBudgetAMPool, 'activeTra
                                  activeTracerHorMixMLTend)
         call mpas_pool_get_array(mixedLayerHeatBudgetAMPool, 'activeTra
                                  activeTracerVertMixMLTend)
         call mpas_pool_get_array(mixedLayerHeatBudgetAMPool, 'activeTra
                                  activeTracerHorAdvectionMLTend)
         call mpas_pool_get_array(mixedLayerHeatBudgetAMPool, 'activeTra
                                  activeTracerVertAdvectionMLTend)
         call mpas_pool_get_array(mixedLayerHeatBudgetAMPool, 'activeTra
         call mpas_pool_get_array(mixedLayerHeatBudgetAMPool, 'activeTra
         call mpas_pool_get_array(mixedLayerHeatBudgetAMPool, 'bruntVais
         call mpas_pool_get_dimension(tracersPool, 'index_temperature', 
         call mpas_pool_get_array(tracersPool, 'activeTracers', tracers,
         call mpas_pool_get_array(tracerTendPool, 'activeTracersTend', t

         num_tracers = size(activeTracerVertMixTendency, dim=1)

         do iCell = 1, nCellsSolve
            activeTracerHorAdvectionMLTend(:, iCell) = 0.0_RKIND
            activeTracerVertAdvectionMLTend(:, iCell) = 0.0_RKIND
            activeTracerHorMixMLTend(:, iCell) = 0.0_RKIND
            activeTracerVertMixMLTend(:, iCell) = 0.0_RKIND
            activeTracerNonLocalMLTend(:, iCell) = 0.0_RKIND
            activeTracerForcingMLTend(:, iCell) = 0.0_RKIND
            activeTracersML(:, iCell) = 0.0_RKIND
            activeTracersTendML(:,iCell) = 0.0_RKIND
            k = 1
            depth = layerThickness(k, iCell)
            do while (depth <= dThreshMLD(iCell) .and. k < maxLevelCell(
               do iTracer = 1, num_tracers
                  activeTracerHorAdvectionMLTend(iTracer, iCell) = activ
                                                 activeTracerHorizontalA
                  activeTracerVertAdvectionMLTend(iTracer, iCell) = acti
                                                   activeTracerVerticalA

                  activeTracerHorMixMLTend(iTracer, iCell) = activeTrace
                                                             activeTrace
                  activeTracerVertMixMLTend(iTracer, iCell) = activeTrac
                                                             activeTrace
                  activeTracerNonLocalMLTend(iTracer, iCell) = activeTra
                                                            activeTracer

                  activeTracerForcingMLTend(iTracer, iCell) = activeTrac
                                                         activeTracerSur
                  if (iTracer == index_temperature) THEN
                     activeTracerForcingMLTend(iTracer, iCell) = activeT
                                                                 tempera
                  endif
                  activeTracersML(iTracer, iCell) = activeTracersML(iTra
                                                    tracers(iTracer, k, 
                  !Note we don't multiply this term by layerThickness be
                  !Tendency already
                  activeTracersTendML(iTracer, iCell) = activeTracersTen
                                                    tracerTend(iTracer, 
               end do
               bruntVaisalaFreqML(iCell) = bruntVaisalaFreqML(iCell) + B
               k = k + 1
               depth = depth + layerThickness(k, iCell)
            end do
            !add partial thickness of last layer to get to MLD
            depth = depth - layerThickness(k, iCell)
            difference = dThreshMLD(iCell) - depth
            do iTracer = 1, num_tracers
               activeTracerHorAdvectionMLTend(iTracer, iCell) = activeTr
                                                               activeTra
               activeTracerVertAdvectionMLTend(iTracer, iCell) = activeT
                                                                 activeT
               activeTracerHorMixMLTend(iTracer, iCell) = activeTracerHo
                                                          activeTracerHo
               activeTracerVertMixMLTend(iTracer, iCell) = activeTracerV
                                                           activeTracerV
               activeTracerNonLocalMLTend(iTracer, iCell) = activeTracer
                                                            activeTracer
               activeTracerForcingMLTend(iTracer, iCell) = activeTracerF
                                                           activeTracerS
               if (iTracer == index_temperature) THEN
                  activeTracerForcingMLTend(iTracer, iCell) = activeTrac
                                                              temperatur
               endif
               activeTracersML(iTracer, iCell) = activeTracersML(iTracer
                                                 difference 
               activeTracersTendML(iTracer, iCell) = activeTracersTendML
                                                     difference / layerT

               activeTracersML(iTracer, iCell) = activeTracersML(iTracer
               activeTracersTendML(iTracer, iCell) = activeTracersTendML
               activeTracerHorAdvectionMLTend(iTracer, iCell) = activeTr
               activeTracerVertAdvectionMLTend(iTracer, iCell) = activeT
                                                                 / dThre
               activeTracerHorMixMLTend(iTracer, iCell) = activeTracerHo
               activeTracerVertMixMLTend(iTracer, iCell) = activeTracerV
               activeTracerNonLocalMLTend(iTracer, iCell) = activeTracer
               activeTracerForcingMLTend(iTracer, iCell) = activeTracerF
            end do
            bruntVaisalaFreqML(iCell) = bruntVaisalaFreqML(iCell) + Brun
            bruntVaisalaFreqML(iCell) = bruntVaisalaFreqML(iCell)/dThres
         end do

         block => block%next
      end do

   end subroutine ocn_compute_mixed_layer_heat_budget !}}}

!***********************************************************************
!
!  routine ocn_restart_mixed_layer_heat_budget
!
!> \brief   Save restart for MPAS-Ocean analysis member
!> \author  Luke Van Roekel
!> \date    5/20/2020
!> \details
!>  This routine conducts computation required to save a restart state
!>  for the MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_restart_mixed_layer_heat_budget(domain, err) !{{{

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

      type(domain_type), intent(inout) :: domain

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

   end subroutine ocn_restart_mixed_layer_heat_budget !}}}

!***********************************************************************
!
!  routine ocn_finalize_mixed_layer_heat_budget
!
!> \brief   Finalize MPAS-Ocean analysis member
!> \author  Luke Van Roekel
!> \date    5/20/2020
!> \details
!>  This routine conducts all finalizations required for this
!>  MPAS-Ocean analysis member.
!
!-----------------------------------------------------------------------

   subroutine ocn_finalize_mixed_layer_heat_budget(domain, err) !{{{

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

      type(domain_type), intent(inout) :: domain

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

   end subroutine ocn_finalize_mixed_layer_heat_budget !}}}

end module ocn_mixed_layer_heat_budget

! vim: foldmethod=marker
