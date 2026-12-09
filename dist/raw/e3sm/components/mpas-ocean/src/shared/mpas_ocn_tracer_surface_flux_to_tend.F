! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_tracer_surface_flux_to_tend
!
!> \brief MPAS ocean tracer surface flux
!> \author Doug Jacobsen
!> \date   12/17/12
!> \details
!>  This module contains the routine for computing
!>  surface flux tendencies.
!
!-----------------------------------------------------------------------

module ocn_tracer_surface_flux_to_tend

   use mpas_timer
   use mpas_derived_types
   use mpas_pool_routines

   use ocn_constants
   use ocn_config
   use ocn_forcing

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

   public :: ocn_tracer_surface_flux_tend, &
             ocn_tracer_surface_flux_init, &
             ocn_tracer_surface_flux_tend_subglacial_runoff

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   logical :: surfaceTracerFluxOn

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_tracer_surface_flux_tend
!
!> \brief   Computes tendency term for surface fluxes
!> \author  Doug Jacobsen
!> \date    12/17/12
!> \details
!>  This routine computes the tendency for tracers based on surface flux
!
!-----------------------------------------------------------------------

   subroutine ocn_tracer_surface_flux_tend(meshPool, fractionAbsorbed, f
      layerThickness, surfaceTracerFlux, surfaceTracerFluxRunoff, tend, 
      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         meshPool          !< Input: mesh information

      real (kind=RKIND), dimension(:,:), intent(in) :: &
        layerThickness !< Input: Layer thickness

      real (kind=RKIND), dimension(:,:), intent(in) :: &
        surfaceTracerFlux !< Input: surface tracer fluxes

      real (kind=RKIND), dimension(:,:), intent(in) :: &
        fractionAbsorbed !< Input: Coefficients for the application of s

      real (kind=RKIND), dimension(:,:), intent(in), pointer :: &
        surfaceTracerFluxRunoff !< Input: surface tracer fluxes from riv

      real (kind=RKIND), dimension(:,:), intent(in) :: &
        fractionAbsorbedRunoff !< Input: Coefficients for the applicatio

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:,:), intent(inout) :: &
         tend          !< Input/Output: velocity tendency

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

      integer :: iCell, k, iTracer, nTracers, nCells
      integer, pointer :: nVertLevels
      integer, dimension(:), pointer :: nCellsArray
      integer, dimension(:), pointer :: minLevelCell, maxLevelCell

      real (kind=RKIND) :: remainingFlux

      err = 0

      if (.not. surfaceTracerFluxOn) return

      call mpas_timer_start("surface_tracer_flux")

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      nTracers = size(tend, dim=1)

      call mpas_pool_get_array(meshPool, 'minLevelCell', minLevelCell)
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)

      nCells = nCellsArray( 1 )

      !$omp parallel
      !$omp do schedule(runtime) private(remainingFlux, k, iTracer)
      do iCell = 1, nCells
        remainingFlux = 1.0_RKIND
        do k = minLevelCell(iCell), maxLevelCell(iCell)
          remainingFlux = remainingFlux - fractionAbsorbed(k, iCell)

          do iTracer = 1, nTracers
            tend(iTracer, k, iCell) = tend(iTracer, k, iCell) + surfaceT
          end do
        end do

        if(maxLevelCell(iCell) > 0 .and. remainingFlux > 0.0_RKIND) then
          do iTracer = 1, nTracers
            tend(iTracer, maxLevelCell(iCell), iCell) = tend(iTracer, ma
                                                      + surfaceTracerFlu
          end do
        end if
      end do
      !$omp end do
      !$omp end parallel

      call mpas_timer_stop("surface_tracer_flux")

      ! now do runoff component

      if (associated(surfaceTracerFluxRunoff)) then
        call mpas_timer_start("surface_tracer_runoff_flux")

        !$omp parallel
        !$omp do schedule(runtime) private(remainingFlux, k, iTracer)
        do iCell = 1, nCells
          remainingFlux = 1.0_RKIND
          do k = minLevelCell(iCell), maxLevelCell(iCell)
            remainingFlux = remainingFlux - fractionAbsorbedRunoff(k, iC

            do iTracer = 1, nTracers
              tend(iTracer, k, iCell) = tend(iTracer, k, iCell) +  &
                 surfaceTracerFluxRunoff(iTracer, iCell) * fractionAbsor
            end do
          end do

          if(maxLevelCell(iCell) > 0 .and. remainingFlux > 0.0_RKIND) th
            do iTracer = 1, nTracers
              tend(iTracer, maxLevelCell(iCell), iCell) = tend(iTracer, 
                                                        + surfaceTracerF
            end do
          end if
        end do
        !$omp end do
        !$omp end parallel

        call mpas_timer_stop("surface_tracer_runoff_flux")
      end if

   !--------------------------------------------------------------------

   end subroutine ocn_tracer_surface_flux_tend!}}}


!***********************************************************************
!
!  routine ocn_tracer_surface_flux_tend_subglacial_runoff
!
!> \brief   Computes tendency term for surface fluxes
!> \author  Irena Vankova
!> \date    July 2024
!> \details
!>  This routine computes the tendency for tracers based on surface flux
!
!-----------------------------------------------------------------------

   subroutine ocn_tracer_surface_flux_tend_subglacial_runoff(meshPool, f
      layerThickness, surfaceTracerFluxSubglacialRunoff, tend, err)!{{{
      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         meshPool          !< Input: mesh information

      real (kind=RKIND), dimension(:,:), intent(in) :: &
        layerThickness !< Input: Layer thickness

      real (kind=RKIND), dimension(:,:), intent(in), pointer :: &
        surfaceTracerFluxSubglacialRunoff !< Input: surface tracer fluxe

      real (kind=RKIND), dimension(:,:), intent(in) :: &
        fractionAbsorbedSubglacialRunoff !< Input: Coefficients for the 


      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:,:), intent(inout) :: &
         tend          !< Input/Output: velocity tendency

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

      integer :: iCell, k, iTracer, nTracers, nCells
      integer, pointer :: nVertLevels
      integer, dimension(:), pointer :: nCellsArray
      integer, dimension(:), pointer :: minLevelCell, maxLevelCell

      real (kind=RKIND) :: remainingFlux

      err = 0

      if (.not. surfaceTracerFluxOn) return

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      nTracers = size(tend, dim=1)

      call mpas_pool_get_array(meshPool, 'minLevelCell', minLevelCell)
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)

      nCells = nCellsArray( 1 )

      ! now do subglacial runoff component

      call mpas_timer_start("surface_tracer_subglacial_runoff_flux")

      !$omp parallel
      !$omp do schedule(runtime) private(remainingFlux, k, iTracer)
      do iCell = 1, nCells
          remainingFlux = 1.0_RKIND
          do k = minLevelCell(iCell), maxLevelCell(iCell)
            remainingFlux = remainingFlux - fractionAbsorbedSubglacialRu

            do iTracer = 1, nTracers
              tend(iTracer, k, iCell) = tend(iTracer, k, iCell) +  &
                 surfaceTracerFluxSubglacialRunoff(iTracer, iCell) * fra
            end do
          end do

          if(maxLevelCell(iCell) > 0 .and. remainingFlux > 0.0_RKIND) th
            do iTracer = 1, nTracers
              tend(iTracer, maxLevelCell(iCell), iCell) = tend(iTracer, 
                                                        + surfaceTracerF
            end do
          end if
      end do
      !$omp end do
      !$omp end parallel

      call mpas_timer_stop("surface_tracer_subglacial_runoff_flux")

   !--------------------------------------------------------------------

   end subroutine ocn_tracer_surface_flux_tend_subglacial_runoff!}}}

!***********************************************************************
!
!  routine ocn_tracer_surface_flux_init
!
!> \brief   Initializes ocean tracer surface flux quantities
!> \author  Doug Jacobsen
!> \date    12/17/12
!> \details
!>  This routine initializes quantities related to surface fluxes in the
!
!-----------------------------------------------------------------------

   subroutine ocn_tracer_surface_flux_init(err)!{{{

   !--------------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      err = 0

      surfaceTracerFluxOn = .true.

      if (config_disable_tr_sflux) then
         surfaceTracerFluxOn = .false.
      end if

   end subroutine ocn_tracer_surface_flux_init!}}}

!***********************************************************************

end module ocn_tracer_surface_flux_to_tend

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
