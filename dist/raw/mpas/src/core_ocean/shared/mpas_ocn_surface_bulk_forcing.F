! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_surface_bulk_forcing
!
!> \brief MPAS ocean bulk forcing
!> \author Doug Jacobsen
!> \date   04/25/12
!> \details
!>  This module contains routines for building the forcing arrays,
!>  if bulk forcing is used.
!
!-----------------------------------------------------------------------

module ocn_surface_bulk_forcing

   use mpas_timer
   use mpas_kind_types
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_timekeeping
   use ocn_constants
   use ocn_equation_of_state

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

   public :: ocn_surface_bulk_forcing_tracers, &
             ocn_surface_bulk_forcing_vel, &
             ocn_surface_bulk_forcing_thick, &
             ocn_surface_bulk_forcing_init

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   logical :: bulkWindStressOn, bulkThicknessFluxOn

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_surface_bulk_forcing_tracers
!
!> \brief   Determines the tracers forcing array used for the bulk forci
!> \author  Doug Jacobsen
!> \date    04/25/12
!> \details
!>  This routine computes the tracers forcing arrays used later in MPAS.
!
!-----------------------------------------------------------------------

   subroutine ocn_surface_bulk_forcing_tracers(meshPool, groupName, forc
      tracersSurfaceFlux, tracersSurfaceFluxRunoff, tracersSurfaceFluxRe

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: meshPool !< Input: mesh infor
      character (len=*) :: groupName !< Input: Name of tracer group

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(inout) :: forcingPool !< Input: Forc
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: tracerGroup
      real (kind=RKIND), dimension(:,:), intent(inout) :: tracersSurface
      real (kind=RKIND), dimension(:,:), intent(inout) ::   &
         tracersSurfaceFluxRunoff !< Input/Output: Surface flux for trac
      real (kind=RKIND), dimension(:,:), intent(inout) ::   &
         tracersSurfaceFluxRemoved !< Input/Output: Accumulator for igno
      real (kind=RKIND), dimension(:,:), intent(in) :: layerThickness
      real (kind=RKIND), intent(in) :: dt

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: Error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      err = 0

      call mpas_timer_start("bulk_" // trim(groupName))
      if ( trim(groupName) == 'activeTracers' ) then
         call ocn_surface_bulk_forcing_active_tracers(meshPool, forcingP
            tracersSurfaceFlux, tracersSurfaceFluxRunoff, tracersSurface
      end if
      call mpas_timer_stop("bulk_" // trim(groupName))

   end subroutine ocn_surface_bulk_forcing_tracers!}}}

!***********************************************************************
!
!  routine ocn_surface_bulk_forcing_vel
!
!> \brief   Determines the velocity forcing array used for the bulk forc
!> \author  Doug Jacobsen
!> \date    04/25/12
!> \details
!>  This routine computes the velocity forcing arrays used later in MPAS
!
!-----------------------------------------------------------------------

   subroutine ocn_surface_bulk_forcing_vel(meshPool, forcingPool, surfac

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: meshPool !< Input: mesh infor
      type (mpas_pool_type), intent(in) :: forcingPool !< Input: Forcing

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      real (kind=RKIND), dimension(:), intent(inout) :: surfaceStress, &
                                                  surfaceStressMagnitude

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: Error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer :: iEdge, cell1, cell2, iCell, nCells, nEdges
      integer, dimension(:), pointer :: nCellsArray, nEdgesArray

      integer, dimension(:,:), pointer :: cellsOnEdge

      real (kind=RKIND) :: meridionalAverage, zonalAverage
      real (kind=RKIND), dimension(:), pointer :: angleEdge
      real (kind=RKIND), dimension(:), pointer :: windStressZonal, windS

      err = 0

      if ( .not. bulkWindStressOn ) return

      call mpas_timer_start("bulk_ws", .false.)

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_dimension(meshPool, 'nEdgesArray', nEdgesArray)

      call mpas_pool_get_array(meshPool, 'angleEdge', angleEdge)
      call mpas_pool_get_array(meshPool, 'cellsOnEdge', cellsOnEdge)

      call mpas_pool_get_array(forcingPool, 'windStressZonal', windStres
      call mpas_pool_get_array(forcingPool, 'windStressMeridional', wind

      nEdges = nEdgesArray( 4 )
      nCells = nCellsArray( 3 )

      ! Convert CESM wind stress to MPAS-O wind stress
      !$omp do schedule(runtime) private(cell1, cell2, zonalAverage, mer
      do iEdge = 1, nEdges
        cell1 = cellsOnEdge(1, iEdge)
        cell2 = cellsOnEdge(2, iEdge)

        zonalAverage = 0.5_RKIND * (windStressZonal(cell1) + windStressZ
        meridionalAverage = 0.5_RKIND * (windStressMeridional(cell1) + w

        surfaceStress(iEdge) = surfaceStress(iEdge) + cos(angleEdge(iEdg
                             * meridionalAverage
      end do
      !$omp end do

      ! Build surface fluxes at cell centers
      !$omp do schedule(runtime)
      do iCell = 1, nCells
        surfaceStressMagnitude(iCell) = surfaceStressMagnitude(iCell) + 
                                      + windStressMeridional(iCell)**2 )
      end do
      !$omp end do

      call mpas_timer_stop("bulk_ws")

   end subroutine ocn_surface_bulk_forcing_vel!}}}

!***********************************************************************
!
!  routine ocn_surface_bulk_forcing_thick
!
!> \brief   Determines the thickness forcing array used for the bulk for
!> \author  Doug Jacobsen
!> \date    04/25/12
!> \details
!>  This routine computes the thickness forcing arrays used later in MPA
!
!-----------------------------------------------------------------------

   subroutine ocn_surface_bulk_forcing_thick(meshPool, forcingPool, surf

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: meshPool !< Input: mesh infor

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(inout) :: forcingPool !< Input: Forc
      real (kind=RKIND), dimension(:), intent(inout) :: surfaceThickness
      real (kind=RKIND), dimension(:), intent(inout) ::  &
         surfaceThicknessFluxRunoff !< Input/Output: Array for surface t

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: Error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer :: iCell, nCells, nEdges
      integer, dimension(:), pointer :: nCellsArray

      integer, dimension(:,:), pointer :: cellsOnEdge

      real (kind=RKIND), dimension(:), pointer :: evaporationFlux, snowF
      real (kind=RKIND), dimension(:), pointer :: seaIceFreshWaterFlux, 
      real (kind=RKIND), dimension(:), pointer :: rainFlux

      err = 0

      if ( .not. bulkThicknessFluxOn ) return

      call mpas_timer_start("bulk_thick", .false.)

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)

      call mpas_pool_get_array(forcingPool, 'evaporationFlux', evaporati
      call mpas_pool_get_array(forcingPool, 'snowFlux', snowFlux)
      call mpas_pool_get_array(forcingPool, 'seaIceFreshWaterFlux', seaI
      call mpas_pool_get_array(forcingPool, 'riverRunoffFlux', riverRuno
      call mpas_pool_get_array(forcingPool, 'iceRunoffFlux', iceRunoffFl
      call mpas_pool_get_array(forcingPool, 'rainFlux', rainFlux)

      nCells = nCellsArray( 3 )

      ! Build surface fluxes at cell centers
      !$omp do schedule(runtime)
      do iCell = 1, nCells
        surfaceThicknessFlux(iCell) = surfaceThicknessFlux(iCell) + ( sn
                                    + seaIceFreshWaterFlux(iCell) + iceR
        surfaceThicknessFluxRunoff(iCell) = riverRunoffFlux(iCell) / rho
      end do
      !$omp end do

      call mpas_timer_stop("bulk_thick")

   end subroutine ocn_surface_bulk_forcing_thick!}}}

!***********************************************************************
!
!  routine ocn_surface_bulk_forcing_init
!
!> \brief   Initializes bulk forcing module
!> \author  Doug Jacobsen
!> \date    04/25/12
!> \details
!>  This routine initializes the bulk forcing module.
!
!-----------------------------------------------------------------------

   subroutine ocn_surface_bulk_forcing_init(err)!{{{

      integer, intent(out) :: err !< Output: error flag

      logical, pointer :: config_use_bulk_wind_stress, config_use_bulk_t

      err = 0

      call mpas_pool_get_config(ocnConfigs, 'config_use_bulk_wind_stress
      call mpas_pool_get_config(ocnConfigs, 'config_use_bulk_thickness_f

      bulkWindStressOn = config_use_bulk_wind_stress
      bulkThicknessFluxOn = config_use_bulk_thickness_flux

   end subroutine ocn_surface_bulk_forcing_init!}}}

!***********************************************************************
!
! Private module subroutines
!
!***********************************************************************


!***********************************************************************
!
!  routine ocn_surface_bulk_forcing_active_tracers
!
!> \brief   Determines the active tracers forcing array used for the bul
!> \author  Doug Jacobsen
!> \date    04/25/12
!> \details
!>  This routine computes the active tracers forcing arrays used later i
!
!-----------------------------------------------------------------------

   subroutine ocn_surface_bulk_forcing_active_tracers(meshPool, forcingP
      tracersSurfaceFlux, tracersSurfaceFluxRunoff, tracersSurfaceFluxRe

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: meshPool !< Input: mesh infor

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(inout) :: forcingPool !< Input: Forc
      real (kind=RKIND), dimension(:,:), intent(inout) :: tracersSurface
      real (kind=RKIND), dimension(:,:), intent(inout) :: tracersSurface
      real (kind=RKIND), dimension(:,:), intent(inout) :: tracersSurface
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: tracerGroup
      real (kind=RKIND), dimension(:,:), intent(in) :: layerThickness
      real (kind=RKIND), intent(in) :: dt

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: Error flag

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer :: iCell, nCells
      integer, pointer :: index_temperature_flux, index_salinity_flux
      integer, dimension(:), pointer :: nCellsArray

      type(mpas_pool_type),pointer :: tracersSurfaceFluxPool

      real (kind=RKIND), dimension(:), pointer :: latentHeatFlux, sensib
                                                  seaIceHeatFlux, evapor
      real (kind=RKIND), dimension(:), pointer :: seaIceFreshWaterFlux, 
      real (kind=RKIND), dimension(:), pointer :: shortWaveHeatFlux, pen
      real (kind=RKIND), dimension(:), pointer :: snowFlux, rainFlux
      real (kind=RKIND) :: requiredSalt, allowedSalt

      err = 0

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)

      call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceFlux',trace

      call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_temper
      call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_salini

      call mpas_pool_get_array(forcingPool, 'latentHeatFlux', latentHeat
      call mpas_pool_get_array(forcingPool, 'sensibleHeatFlux', sensible
      call mpas_pool_get_array(forcingPool, 'longWaveHeatFluxUp', longWa
      call mpas_pool_get_array(forcingPool, 'longWaveHeatFluxDown', long
      call mpas_pool_get_array(forcingPool, 'seaIceHeatFlux', seaIceHeat
      call mpas_pool_get_array(forcingPool, 'rainFlux', rainFlux)
      call mpas_pool_get_array(forcingPool, 'snowFlux', snowFlux)
      call mpas_pool_get_array(forcingPool, 'shortWaveHeatFlux', shortWa
      call mpas_pool_get_array(forcingPool, 'evaporationFlux', evaporati

      call mpas_pool_get_array(forcingPool, 'seaIceFreshWaterFlux', seaI
      call mpas_pool_get_array(forcingPool, 'seaIceSalinityFlux', seaIce
      call mpas_pool_get_array(forcingPool, 'iceRunoffFlux', iceRunoffFl
      call mpas_pool_get_array(forcingPool, 'riverRunoffFlux', riverRuno
      call mpas_pool_get_array(forcingPool, 'penetrativeTemperatureFlux'

      nCells = nCellsArray( 3 )

      ! Build surface fluxes at cell centers
      !$omp do schedule(runtime) private(allowedSalt, requiredSalt)
      do iCell = 1, nCells
        tracersSurfaceFlux(index_temperature_flux, iCell) = tracersSurfa
                                                           + (latentHeat
                                                           + longWaveHea
                                                           + seaIceHeatF
                                                           * latent_heat

        ! Negative seaIceSalinityFlux is an extraction of salt from the 
        ! So, we negate seaIceSalinityFlux when determining how much sal
        requiredSalt = - seaIceSalinityFlux(iCell) * sflux_factor * dt /
        allowedSalt = min( 4.0_RKIND, tracerGroup(index_salinity_flux, 1

        if ( allowedSalt < requiredSalt ) then
           tracersSurfaceFluxRemoved(index_salinity_flux, iCell) = trace
                                                                 + ( 1 -
                                                                 * sflux

           tracersSurfaceFlux(index_salinity_flux, iCell) = tracersSurfa
                                                          + ( allowedSal
                                                          * sflux_factor
        else
           tracersSurfaceFlux(index_salinity_flux, iCell) = tracersSurfa
                                                          + seaIceSalini
        end if
      end do
      !$omp end do
      ! assume that snow comes in at 0 C

      ! Surface fluxes of water have an associated heat content, but the
      ! Assume surface fluxes of water have a temperature dependent on t
      ! Assume surface fluxes of water have zero salinity. So the RHS fo
      ! Only include this heat forcing when bulk thickness is turned on
      ! indices on tracerGroup are (iTracer, iLevel, iCell)
      if (bulkThicknessFluxOn) then
         !$omp do schedule(runtime)
         do iCell = 1, nCells

           ! Accumulate fluxes that use the surface temperature
           tracersSurfaceFlux(index_temperature_flux, iCell) = tracersSu
                      + (rainFlux(iCell) + evaporationFlux(iCell)) * tra

           ! Runoff can only have a minimum temperature of 0.0C, since i
           tracersSurfaceFluxRunoff(index_temperature_flux,iCell) = rive
                      * max(tracerGroup(index_temperature_flux,1,iCell),

           ! Accumulate fluxes that use the freezing point
           tracersSurfaceFlux(index_temperature_flux, iCell) = tracersSu
               + seaIceFreshWaterFlux(iCell) * ocn_freezing_temperature(
                                                                        
                                                                        

           ! Fields with zero temperature are not accumulated. These inc
           !    snowFlux
           !    iceRunoffFlux

         end do
         !$omp end do
      endif ! bulkThicknessFluxOn

      ! convert short wave heat flux to a temperature flux
      !$omp do schedule(runtime)
      do iCell = 1, nCells
         penetrativeTemperatureFlux(iCell) = shortWaveHeatFlux(iCell) * 
      end do
      !$omp end do

   end subroutine ocn_surface_bulk_forcing_active_tracers!}}}

end module ocn_surface_bulk_forcing


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
