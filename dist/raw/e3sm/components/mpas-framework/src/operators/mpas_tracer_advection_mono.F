! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  mpas_tracer_advection_mono
!
!> \brief MPAS monotonic tracer advection with FCT
!> \author Doug Jacobsen
!> \date   03/09/12
!> \details
!>  This module contains routines for monotonic advection of tracers usi
!
!-----------------------------------------------------------------------
module mpas_tracer_advection_mono

   use mpas_kind_types
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_log

   use mpas_tracer_advection_helpers

   implicit none
   private
   save 

   real (kind=RKIND) :: coef_3rd_order
   integer :: horizOrder
   logical :: vert2ndOrder, vert3rdOrder, vert4thOrder
   logical :: positiveDzDk, monotonicityCheck

   public :: mpas_tracer_advection_mono_tend, &
             mpas_tracer_advection_mono_init

   contains

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_tracer_advection_mono_tend
!
!> \brief MPAS monotonic tracer advection tendency with FCT
!> \author Doug Jacobsen
!> \date   03/09/12
!> \details
!>  This routine computes the monotonic tracer advection tendencity usin
!>  Both horizontal and vertical.
!
!-----------------------------------------------------------------------
   subroutine mpas_tracer_advection_mono_tend(tracers, adv_coefs, adv_co
                                              w, layerThickness, vertica
                                              maxLevelEdgeTop_in, highOr

      real (kind=RKIND), dimension(:,:,:), intent(in) :: tracers !< Inpu
      real (kind=RKIND), dimension(:,:), intent(in) :: adv_coefs !< Inpu
      real (kind=RKIND), dimension(:,:), intent(in) :: adv_coefs_3rd !< 
      integer, dimension(:), intent(in) :: nAdvCellsForEdge !< Input: Nu
      integer, dimension(:,:), intent(in) :: advCellsForEdge !< Input: L
      real (kind=RKIND), dimension(:,:), intent(in) :: normalThicknessFl
      real (kind=RKIND), dimension(:,:), intent(in) :: w !< Input: Verti
      real (kind=RKIND), dimension(:,:), intent(in) :: layerThickness !<
      real (kind=RKIND), dimension(:,:), intent(in) :: verticalCellSize 
      real (kind=RKIND), dimension(:,:), intent(in) :: tend_layerThickne
      real (kind=RKIND), intent(in) :: dt !< Input: Timestep
      type (mpas_pool_type), intent(in) :: meshPool !< Input: Mesh infor
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: tend !< Inpu
      integer, dimension(:), pointer, optional :: maxLevelCell_in !< Inp
      integer, dimension(:), pointer, optional :: maxLevelEdgeTop_in !< 
      integer, dimension(:,:), pointer, optional :: highOrderAdvectionMa
      real (kind=RKIND), dimension(:), pointer, optional :: verticalDive
      integer, dimension(:, :), pointer, optional :: edgeSignOnCell_in !

      integer :: i, iCell, iEdge, k, iTracer, cell1, cell2, nVertLevels,
      integer, pointer :: nCells, nEdges, nCellsSolve, maxEdges
      integer, dimension(:), pointer :: maxLevelCell, maxLevelEdgeTop, n
      integer, dimension(:,:), pointer :: cellsOnEdge, cellsOnCell, high

      real (kind=RKIND) :: flux_upwind, tracer_min_new, tracer_max_new, 
      real (kind=RKIND) :: flux, tracer_weight, invAreaCell1, invAreaCel
      real (kind=RKIND) :: verticalWeightK, verticalWeightKm1
      real (kind=RKIND), dimension(:), pointer :: dvEdge, areaCell, vert
      real (kind=RKIND), dimension(:,:), pointer :: tracer_cur, tracer_n
      real (kind=RKIND), dimension(:,:), pointer :: flux_incoming, flux_

      real (kind=RKIND), parameter :: eps = 1.e-10_RKIND

      ! Get dimensions
      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(meshPool, 'nEdges', nEdges)
      call mpas_pool_get_dimension(meshPool, 'maxEdges', maxEdges)
      nVertLevels = size(tracers,dim=2)
      num_tracers = size(tracers,dim=1)

      ! Initialize pointers
      call mpas_pool_get_array(meshPool, 'dvEdge', dvEdge)
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)
      call mpas_pool_get_array(meshPool, 'edgesOnCell', edgesOnCell)
      call mpas_pool_get_array(meshPool, 'cellsOnCell', cellsOnCell)
      call mpas_pool_get_array(meshPool, 'areaCell', areaCell)
      call mpas_pool_get_array(meshPool, 'nEdgesOnCell', nEdgesOnCell)
      
      ! Setup arrays from optional arguments
      if(present(maxLevelCell_in)) then
        maxLevelCell => maxLevelCell_in
      else
        allocate(maxLevelCell(nCells+1))
        maxLevelCell(:) = nVertLevels
      end if

      if(present(maxLevelEdgeTop_in)) then
        maxLevelEdgeTop => maxLevelEdgeTop_in
      else
        allocate(maxLevelEdgeTop(nEdges+1))
        maxLevelEdgeTop(:) = nVertLevels
      end if

      if(present(highOrderAdvectionMask_in)) then
        highOrderAdvectionMask => highOrderAdvectionMask_in
      else
        allocate(highOrderAdvectionMask(nVertLevels, nEdges+1))
        if(horizOrder == 2) then
          highOrderAdvectionMask = 0
        else
          highOrderAdvectionMask = 1
        end if
      end if

      if(present(verticalDivergenceFactor_in)) then
        verticalDivergenceFactor => verticalDivergenceFactor_in
      else
        allocate(verticalDivergenceFactor(nVertLevels))
        verticalDivergenceFactor = 1.0_RKIND
      end if

      if(present(edgeSignOnCell_in)) then
        edgeSignOnCell => edgeSignOnCell_in
      else
        allocate(edgeSignOnCell(maxEdges, nCells+1))
        do iCell = 1, nCells
          do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            if(iCell == cellsOnEdge(1, iEdge)) then
              edgeSignOnCell(i, iCell) = -1
            else
              edgeSignOnCell(i, iCell) =  1
            end if
          end do
        end do
      end if

      ! Setup high order horizontal flux field
      allocate(high_order_horiz_flux(nVertLevels, nEdges+1))

      ! allocate nCells arrays
      allocate(tracer_new(nVertLevels, nCells+1))
      allocate(tracer_cur(nVertLevels, nCells+1))
      allocate(upwind_tendency(nVertLevels, nCells+1))
      allocate(inv_h_new(nVertLevels, nCells+1))
      allocate(tracer_max(nVertLevels, nCells+1))
      allocate(tracer_min(nVertLevels, nCells+1))
      allocate(flux_incoming(nVertLevels, nCells+1))
      allocate(flux_outgoing(nVertLevels, nCells+1))

      ! allocate nVertLevels+1 and nCells arrays
      allocate(high_order_vert_flux(nVertLevels+1, nCells))

      do iCell = 1, nCells
        do k=1, maxLevelCell(iCell)
          inv_h_new(k, iCell) = 1.0 / (layerThickness(k, iCell) + dt * t
        end do
      end do

      ! Loop over tracers. One tracer is advected at a time. It is copie
      do iTracer = 1, num_tracers
        ! Initialize variables for use in this iTracer iteration
        do iCell = 1, nCells
          do k=1, maxLevelCell(iCell)
            tracer_cur(k,iCell) = tracers(iTracer,k,iCell)
            upwind_tendency(k, iCell) = 0.0_RKIND

            !tracer_new is supposed to be the "new" tracer state. This a
            if (monotonicityCheck) then
              tracer_new(k,iCell) = 0.0_RKIND
            end if
          end do ! k loop
        end do ! iCell loop

        high_order_vert_flux = 0.0_RKIND
        high_order_horiz_flux = 0.0_RKIND

        !  Compute the high order vertical flux. Also determine bounds o
        do iCell = 1, nCells
          k = 1
          tracer_max(k,iCell) = max(tracer_cur(k,iCell),tracer_cur(k+1,i
          tracer_min(k,iCell) = min(tracer_cur(k,iCell),tracer_cur(k+1,i

          k = max(1, min(maxLevelCell(iCell), 2))
          verticalWeightK = verticalCellSize(k-1, iCell) / (verticalCell
          verticalWeightKm1 = verticalCellSize(k, iCell) / (verticalCell
          high_order_vert_flux(k,iCell) = w(k,iCell)*(verticalWeightK*tr
          tracer_max(k,iCell) = max(tracer_cur(k-1,iCell),tracer_cur(k,i
          tracer_min(k,iCell) = min(tracer_cur(k-1,iCell),tracer_cur(k,i
             
          do k=3,maxLevelCell(iCell)-1
             if(vert4thOrder) then
               high_order_vert_flux(k, iCell) = mpas_tracer_advection_vf
                                      tracer_cur(k  ,iCell),tracer_cur(k
             else if(vert3rdOrder) then
               high_order_vert_flux(k, iCell) = mpas_tracer_advection_vf
                                      tracer_cur(k  ,iCell),tracer_cur(k
             else if (vert2ndOrder) then
               verticalWeightK = verticalCellSize(k-1, iCell) / (vertica
               verticalWeightKm1 = verticalCellSize(k, iCell) / (vertica
               high_order_vert_flux(k,iCell) = w(k,iCell)*(verticalWeigh
             end if
             tracer_max(k,iCell) = max(tracer_cur(k-1,iCell),tracer_cur(
             tracer_min(k,iCell) = min(tracer_cur(k-1,iCell),tracer_cur(
          end do 
 
          k = max(1, maxLevelCell(iCell))
          verticalWeightK = verticalCellSize(k-1, iCell) / (verticalCell
          verticalWeightKm1 = verticalCellSize(k, iCell) / (verticalCell
          high_order_vert_flux(k,iCell) = w(k,iCell)*(verticalWeightK*tr
          tracer_max(k,iCell) = max(tracer_cur(k,iCell),tracer_cur(k-1,i
          tracer_min(k,iCell) = min(tracer_cur(k,iCell),tracer_cur(k-1,i

          ! pull tracer_min and tracer_max from the (horizontal) surroun
          do i = 1, nEdgesOnCell(iCell)
            do k=1, min(maxLevelCell(iCell), maxLevelCell(cellsOnCell(i,
              tracer_max(k,iCell) = max(tracer_max(k,iCell),tracer_cur(k
              tracer_min(k,iCell) = min(tracer_min(k,iCell),tracer_cur(k
            end do ! k loop
          end do ! i loop over nEdgesOnCell
        end do ! iCell Loop

        !  Compute the high order horizontal flux
        do iEdge = 1, nEdges
          cell1 = cellsOnEdge(1, iEdge)
          cell2 = cellsOnEdge(2, iEdge)

          ! Compute 2nd order fluxes where needed.
          do k = 1, maxLevelEdgeTop(iEdge)
            tracer_weight = iand(highOrderAdvectionMask(k, iEdge)+1, 1) 

            high_order_horiz_flux(k, iEdge) = high_order_horiz_flux(k, i
          end do ! k loop

          ! Compute 3rd or 4th fluxes where requested.
          do i = 1, nAdvCellsForEdge(iEdge)
            iCell = advCellsForEdge(i,iEdge)
            do k = 1, maxLevelCell(iCell)
              tracer_weight = highOrderAdvectionMask(k, iEdge) * (adv_co

              tracer_weight = normalThicknessFlux(k,iEdge)*tracer_weight
              high_order_horiz_flux(k,iEdge) = high_order_horiz_flux(k,i
            end do ! k loop
          end do ! i loop over nAdvCellsForEdge
        end do ! iEdge loop

        !  low order upwind vertical flux (monotonic and diffused)
        !  Remove low order flux from the high order flux.
        !  Store left over high order flux in high_order_vert_flux array
        !  Upwind fluxes are accumulated in upwind_tendency
        do iCell = 1, nCells
          do k = 2, maxLevelCell(iCell)
            ! dwj 02/03/12 and Atmosphere are different in vertical
            if(positiveDzDk) then
              flux_upwind = max(0.0_RKIND,w(k,iCell))*tracer_cur(k-1,iCe
            else
              flux_upwind = min(0.0_RKIND,w(k,iCell))*tracer_cur(k-1,iCe
            end if
            upwind_tendency(k-1,iCell) = upwind_tendency(k-1,iCell) + fl
            upwind_tendency(k  ,iCell) = upwind_tendency(k  ,iCell) - fl
            high_order_vert_flux(k,iCell) = high_order_vert_flux(k,iCell
          end do ! k loop

          ! flux_incoming contains the total remaining high order flux i
          !          it is positive.
          ! flux_outgoing contains the total remaining high order flux o
          !           it is negative
          do k = 1, maxLevelCell(iCell)
            ! dwj 02/03/12 and Atmosphere are different in vertical
            if(positiveDzDk) then
              flux_incoming (k,iCell) = -(min(0.0_RKIND,high_order_vert_
              flux_outgoing(k,iCell) = -(max(0.0_RKIND,high_order_vert_f
            else
              flux_incoming (k, iCell) = max(0.0_RKIND, high_order_vert_
              flux_outgoing(k, iCell) = min(0.0_RKIND, high_order_vert_f
            end if
          end do ! k Loop
        end do ! iCell Loop

        !  low order upwind horizontal flux (monotinc and diffused)
        !  Remove low order flux from the high order flux
        !  Store left over high order flux in high_order_horiz_flux arra
        !  Upwind fluxes are accumulated in upwind_tendency
        do iEdge = 1, nEdges
          cell1 = cellsOnEdge(1,iEdge)
          cell2 = cellsOnEdge(2,iEdge)

          invAreaCell1 = 1.0_RKIND / areaCell(cell1)
          invAreaCell2 = 1.0_RKIND / areaCell(cell2)

          do k = 1, maxLevelEdgeTop(iEdge)
            flux_upwind = dvEdge(iEdge) * (max(0.0_RKIND,normalThickness
            high_order_horiz_flux(k,iEdge) = high_order_horiz_flux(k,iEd
          end do ! k loop
        end do ! iEdge loop

        do iCell = 1, nCells
          invAreaCell1 = 1.0_RKIND / areaCell(iCell)
          do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
            do k = 1, maxLevelEdgeTop(iEdge)
              flux_upwind = dvEdge(iEdge) * (max(0.0_RKIND,normalThickne

              upwind_tendency(k,iCell) = upwind_tendency(k,iCell) + edge

              ! Accumulate remaining high order fluxes
              flux_outgoing(k,iCell) = flux_outgoing(k,iCell) + min(0.0_
              flux_incoming(k,iCell) = flux_incoming(k,iCell) + max(0.0_
            end do
          end do
        end do

        ! Build the factors for the FCT
        ! Computed using the bounds that were computed previously, and t
        ! Factors are placed in the flux_incoming and flux_outgoing arra
        do iCell = 1, nCells
          do k = 1, maxLevelCell(iCell)
            tracer_min_new = (tracer_cur(k,iCell)*layerThickness(k,iCell
            tracer_max_new = (tracer_cur(k,iCell)*layerThickness(k,iCell
            tracer_upwind_new = (tracer_cur(k,iCell)*layerThickness(k,iC
           
            scale_factor = (tracer_max(k,iCell)-tracer_upwind_new)/(trac
            flux_incoming(k,iCell) = min( 1.0_RKIND, max( 0.0_RKIND, sca

            scale_factor = (tracer_upwind_new-tracer_min(k,iCell))/(trac
            flux_outgoing(k,iCell) = min( 1.0_RKIND, max( 0.0_RKIND, sca
          end do ! k loop
        end do ! iCell loop

        !  rescale the high order horizontal fluxes
        do iEdge = 1, nEdges
          cell1 = cellsOnEdge(1,iEdge)
          cell2 = cellsOnEdge(2,iEdge)
          do k = 1, maxLevelEdgeTop(iEdge)
            flux = high_order_horiz_flux(k,iEdge)
            flux = max(0.0_RKIND,flux) * min(flux_outgoing(k,cell1), flu
                 + min(0.0_RKIND,flux) * min(flux_incoming(k,cell1), flu
            high_order_horiz_flux(k,iEdge) = flux
          end do ! k loop
        end do ! iEdge loop

        ! rescale the high order vertical flux
        do iCell = 1, nCellsSolve
          do k = 2, maxLevelCell(iCell)
            flux =  high_order_vert_flux(k,iCell)
            ! dwj 02/03/12 and Atmosphere are different in vertical.
            if(positiveDzDk) then
              flux = max(0.0_RKIND,flux) * min(flux_outgoing(k-1,iCell),
                   + min(0.0_RKIND,flux) * min(flux_outgoing(k  ,iCell),
            else
              flux = max(0.0_RKIND,flux) * min(flux_outgoing(k  ,iCell),
                   + min(0.0_RKIND,flux) * min(flux_outgoing(k-1,iCell),
            end if
            high_order_vert_flux(k,iCell) = flux
          end do ! k loop
        end do ! iCell loop

        ! Accumulate the scaled high order horizontal tendencies
        do iCell = 1, nCells
          invAreaCell1 = 1.0 / areaCell(iCell)
          do i = 1, nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i, iCell)
            do k = 1, maxLevelEdgeTop(iEdge)
              tend(iTracer, k, iCell) = tend(iTracer, k, iCell) + edgeSi

              if(monotonicityCheck) then
                tracer_new(k, iCell) = tracer_new(k, iCell) + edgeSignOn
              end if
            end do
          end do
        end do

        ! Accumulate the scaled high order vertical tendencies, and the 
        do iCell = 1, nCellsSolve
          do k = 1,maxLevelCell(iCell)
            tend(iTracer, k, iCell) = tend(iTracer, k, iCell) + vertical

            if (monotonicityCheck) then
              !tracer_new holds a tendency for now. Only for a check on 
              tracer_new(k, iCell) = tracer_new(k, iCell) + verticalDive

              !tracer_new is now the new state of the tracer. Only for a
              tracer_new(k, iCell) = (tracer_cur(k, iCell)*layerThicknes
            end if
          end do ! k loop
        end do ! iCell loop

        if (monotonicityCheck) then
          !build min and max bounds on old and new tracer for check on m
          do iCell = 1, nCellsSolve
            do k = 1, maxLevelCell(iCell)
              if(tracer_new(k,iCell) < tracer_min(k, iCell)-eps) then
                call mpas_log_write('Minimum out of bounds on tracer. iT
                         realArgs=(/tracer_min(k, iCell), tracer_new(k,i
              end if

              if(tracer_new(k,iCell) > tracer_max(k,iCell)+eps) then
                call mpas_log_write('Maximum out of bounds on tracer. Tr
                         realArgs=(/ tracer_max(k, iCell), tracer_new(k,
              end if
            end do
          end do
        end if
      end do ! iTracer loop

      deallocate(tracer_new)
      deallocate(tracer_cur)
      deallocate(upwind_tendency)
      deallocate(inv_h_new)
      deallocate(tracer_max)
      deallocate(tracer_min)
      deallocate(flux_incoming)
      deallocate(flux_outgoing)
      deallocate(high_order_horiz_flux)
      deallocate(high_order_vert_flux)

      if(.not.present(maxLevelCell_in)) then
        deallocate(maxLevelCell)
      end if

      if(.not.present(maxLevelEdgeTop_in)) then
        deallocate(maxLevelEdgeTop)
      end if

      if(.not.present(highOrderAdvectionMask_in)) then
        deallocate(highOrderAdvectionMask)
      end if

      if(.not.present(verticalDivergenceFactor_in)) then
        deallocate(verticalDivergenceFactor)
      end if
   end subroutine mpas_tracer_advection_mono_tend!}}}

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  routine mpas_tracer_advection_mono_init
!
!> \brief MPAS initialize monotonic tracer advection tendency with FCT
!> \author Doug Jacobsen
!> \date   03/09/12
!> \details
!>  This routine initializes the monotonic tracer advection tendencity u
!
!-----------------------------------------------------------------------
   subroutine mpas_tracer_advection_mono_init(nHalos, horiz_adv_order, v

      use mpas_dmpar
      integer, intent(in) :: nHalos !< Input: number of halos in current
      integer, intent(in) :: horiz_adv_order !< Input: Order for horizon
      integer, intent(in) :: vert_adv_order !< Input: Order for vertical
      real (kind=RKIND), intent(in) :: coef_3rd_order_in !< Input: coeff
      logical, intent(in) :: dzdk_positive !< Input: Logical flag determ
      logical, intent(in) :: check_monotonicity !< Input: Logical flag d
      integer, intent(inout) :: err !< Input/Output: Error Flag

      err = 0

      vert2ndOrder = .false.
      vert3rdOrder = .false.
      vert4thOrder = .false.

      if ( horiz_adv_order == 3) then
          coef_3rd_order = coef_3rd_order_in
      else if(horiz_adv_order == 2 .or. horiz_adv_order == 4) then
          coef_3rd_order = 0.0_RKIND
      end if

      horizOrder = horiz_adv_order

      if (vert_adv_order == 3) then
          vert3rdOrder = .true.
      else if (vert_adv_order == 4) then
          vert4thOrder = .true.
      else
          vert2ndOrder = .true.
          if(vert_adv_order /= 2) then
            call mpas_log_write('Invalid value for vert_adv_order, defau
          end if
      end if

      if (nHalos < 3) then
        call mpas_log_write('Monotonic advection cannot be used with les
      end if

      positiveDzDk = dzdk_positive
      monotonicityCheck = check_monotonicity

   end subroutine mpas_tracer_advection_mono_init!}}}

end module mpas_tracer_advection_mono

