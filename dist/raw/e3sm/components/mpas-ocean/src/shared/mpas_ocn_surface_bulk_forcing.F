! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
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
   use mpas_vector_operations
   use ocn_constants
   use ocn_config
   use ocn_mesh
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
             ocn_surface_bulk_forcing_init, &
             ocn_surface_bulk_forcing_tracers_subglacial_runoff, &
             ocn_surface_bulk_forcing_thick_subglacial_runoff


   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   logical ::              &
      bulkWindStressOff,   &! on/off switch for bulk wind stress
      bulkThicknessFluxOff, &  ! on/off switch for bulk thickness flux
      rainFluxTracerOn, &
      snowFluxTracerOn, &
      riverRunoffFluxTracerOn, &
      iceRunoffFluxTracerOn, &
      subglacialRunoffFluxTracerOn, &
      seaIceFreshWaterFluxTracerOn, &
      icebergFreshWaterFluxTracerOn, &
      landIceFreshwaterFluxTracerOn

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
      elseif ( trim(groupName) == 'freshwaterTracers' .and. config_use_f
         call ocn_surface_bulk_forcing_freshwater_tracers(meshPool, forc
            tracersSurfaceFlux, tracersSurfaceFluxRunoff, tracersSurface
      end if
      call mpas_timer_stop("bulk_" // trim(groupName))

   end subroutine ocn_surface_bulk_forcing_tracers!}}}

!***********************************************************************
!
!  routine ocn_surface_bulk_forcing_tracers_subglacial_runoff
!
!> \brief   Determines the tracers forcing array used for the bulk forci
!> \author  Irena Vankova
!> \date    July 2024
!> \details
!>  This routine computes the tracers forcing arrays used later in MPAS.
!
!-----------------------------------------------------------------------

   subroutine ocn_surface_bulk_forcing_tracers_subglacial_runoff(meshPoo
      tracersSurfaceFluxSubglacialRunoff, err)!{{{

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
      real (kind=RKIND), dimension(:,:), intent(inout) ::   &
         tracersSurfaceFluxSubglacialRunoff !< Input/Output: Surface flu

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
         call ocn_surface_bulk_forcing_active_tracers_subglacial_runoff(
            tracersSurfaceFluxSubglacialRunoff, err)
      elseif ( trim(groupName) == 'freshwaterTracers' .and. config_use_f
         call ocn_surface_bulk_forcing_freshwater_tracers_subglacial_run
            tracersSurfaceFluxSubglacialRunoff, err)!{{{
      end if
      call mpas_timer_stop("bulk_" // trim(groupName))

   end subroutine ocn_surface_bulk_forcing_tracers_subglacial_runoff!}}}

!***********************************************************************
!
!  routine ocn_surface_bulk_forcing_vel
!
!> \brief   Determines the velocity forcing array used for the bulk forc
!> \author  Doug Jacobsen
!> \date    04/25/12
!> \details
!>  This routine computes the surface stress for velocity forcing
!>  based on bulk flux formulae.
!
!-----------------------------------------------------------------------

   subroutine ocn_surface_bulk_forcing_vel( &
                               forcingPool, sfcStress, &
                               sfcStressMag, velocityZonal, &
                               velocityMeridional, normalVelocity, err)!

      !-----------------------------------------------------------------
      ! input variables
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: &
         forcingPool         !< [in] Forcing structure w/ sfc stresses

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         velocityZonal, velocityMeridional, normalVelocity

      !-----------------------------------------------------------------
      ! input/output variables
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:), intent(inout) :: &
         sfcStress, & !< [inout] Array for surface stress
         sfcStressMag !< [inout] Array for magnitude of surface stress

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< [out] Error flag

      !-----------------------------------------------------------------
      ! local variables
      !-----------------------------------------------------------------

      integer ::         &
         iEdge, iCell,   &! loop indices for edge, cell loops
         nCells, nEdges, &! number of cells, edges participating
         cell1, cell2

      real (kind=RKIND), dimension(:), pointer :: &
         windStressZonal, &! zonal wind stress from forcing
         windStressMerid, &! meridional wind stress from forcing
         meridWSEdge,     &! meridional wind stress avg to edge
         zonalWSEdge,     &! zonal wind stress averaged to edge
         windSpeed10m,    &! 10m wind speed for eke correction scheme
         iceFraction       ! sea ice fraction to mask the eke correction

      real (kind=RKIND), dimension(:), pointer :: &
         ekeCorrection !variable to output for diagnostics of the correc

      real (kind=RKIND) :: leadingCoeff, u10m, eddyKillCorrZon, eddyKill

      ! End preamble
      !-----------------------------------------------------------------
      ! Begin code

      !*** Set error code and exit early if bulk wind stress not on
      !*** Otherwise start timer

      err = 0
      if (bulkWindStressOff) return

      call mpas_timer_start("bulk_ws", .false.)

      call mpas_pool_get_array(forcingPool, 'windStressZonal', windStres
      call mpas_pool_get_array(forcingPool, 'windStressMeridional', wind
      call mpas_pool_get_array(forcingPool, 'iceFraction', iceFraction)
      call mpas_pool_get_array(forcingPool, 'windSpeed10m', windSpeed10m
      call mpas_pool_get_array(forcingPool, 'ekeCorrection', ekeCorrecti

      !*** Transfer data to device
      !$acc enter data &
      !$acc    copyin(windStressZonal, windStressMerid, windSpeed10m, ic
      !$acc           velocityZonal, velocityMeridional, normalVelocity,

      !*** Forcing needed over halo regions

      nEdges = nEdgesHalo(3)
      nCells = nCellsHalo(2)

      !*** Convert coupled climate model wind stress to internal
      !*** ocean model wind stress by averaging cell-centered wind
      !*** stress to edges and then rotating vectors

      allocate(meridWSEdge(nEdges), &
               zonalWSEdge(nEdges))

#ifdef MPAS_OPENACC
      !$acc enter data create(meridWSEdge, zonalWSEdge)
#endif

      if (config_bulk_wind_stress_interp_isotropic) then

        call mpas_vector_cell_to_edge_isotropic(windStressZonal, windStr
          nEdges, vertexDegree, verticesOnEdge, cellsOnVertex, kiteAreas
          zonalWSEdge, meridWSEdge)

      else

        call mpas_vector_cell_to_edge_anisotropic(windStressZonal, windS
          nEdges, cellsOnEdge, zonalWSEdge, meridWSEdge)

      end if

#ifdef MPAS_OPENACC
      !$acc parallel loop &
      !$acc    present(angleEdge, sfcStress, &
      !$acc            zonalWSEdge, meridWSEdge)
#else
      !$omp parallel
      !$omp do schedule(runtime)
#endif
      do iEdge = 1, nEdges
        sfcStress(iEdge) = sfcStress(iEdge) + &
                           cos(angleEdge(iEdge))*zonalWSEdge(iEdge) + &
                           sin(angleEdge(iEdge))*meridWSEdge(iEdge)
      end do
#ifndef MPAS_OPENACC
      !$omp end do
      !$omp end parallel
#endif

      if (config_eke_correction_enable) then
#ifdef MPAS_OPENACC
      !$acc parallel loop &
      !$acc    present(sfcStress,ekeCorrection,windSpeed10m,normalVeloci
      !$acc            iceFraction,cellsOnEdge) &
      !$acc    private(cell1, cell2, leadingCoeff, u10m)
#else
      !$omp parallel
      !$omp do schedule(runtime) &
      !$omp private(cell1,cell2,leadingCoeff,u10m)
#endif
         do iEdge = 1, nEdges
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
            u10m = 0.5_RKIND*(windSpeed10m(cell1) + windSpeed10m(cell2))
            ekeCorrection(iEdge) = 0.0_RKIND
            if (iceFraction(cell1) < 0.05_RKIND .and. iceFraction(cell2)
               leadingCoeff = -(config_eke_alpha*u10m + config_eke_beta)
               ekeCorrection(iEdge) = leadingCoeff*normalVelocity(minLev
               sfcStress(iEdge) = sfcStress(iEdge) + ekeCorrection(iEdge
            end if
         end do
#ifndef MPAS_OPENACC
      !$omp end do
      !$omp end parallel
#endif
      end if

      ! Calculate surface flux magnitude at cell centers

      if (config_eke_correction_enable) then
#ifdef MPAS_OPENACC
      !$acc parallel loop &
      !$acc    present(sfcStressMag, windStressZonal, windStressMerid, &
      !$acc            velocityZonal, velocityMeridional, minLevelCell, 
      !$acc            iceFraction) &
      !$acc    private(leadingCoeff, eddyKillCorrZon, eddyKillCorrMer)
#else
      !$omp parallel
      !$omp do schedule(runtime) &
      !$omp private(leadingCoeff, eddyKillCorrZon, eddyKillCorrMer)
#endif
      do iCell = 1, nCells
        leadingCoeff = -(config_eke_alpha*windSpeed10m(iCell) + config_e
        eddyKillCorrZon = leadingCoeff*velocityZonal(minLevelCell(iCell)
        eddyKillCorrMer = leadingCoeff*velocityMeridional(minLevelCell(i

        if (iceFraction(iCell) > 0.05_RKIND) then
           eddyKillCorrZon = 0.0_RKIND
           eddyKillCorrMer = 0.0_RKIND
        end if

        sfcStressMag(iCell) = sfcStressMag(iCell) + &
                              sqrt( (windStressZonal(iCell) + eddyKillCo
                                  + (windStressMerid(iCell) + eddyKillCo
      end do
#ifndef MPAS_OPENACC
      !$omp end do
      !$omp end parallel
#endif
      else
#ifdef MPAS_OPENACC
      !$acc parallel loop &
      !$acc    present(sfcStressMag, windStressZonal, &
      !$acc                          windStressMerid)
#else
      !$omp parallel
      !$omp do schedule(runtime)
#endif
      do iCell = 1, nCells
        sfcStressMag(iCell) = sfcStressMag(iCell) + &
                              sqrt( windStressZonal(iCell)**2 &
                                  + windStressMerid(iCell)**2 )
      end do
#ifndef MPAS_OPENACC
      !$omp end do
      !$omp end parallel
#endif
      end if

#ifdef MPAS_OPENACC
      !$acc exit data delete(zonalWSEdge, meridWSEdge)
      !*** Transfer any needed data back to host and delete inputs
      !$acc exit data &
      !$acc    copyout(ekeCorrection) &
      !$acc    delete(windStressZonal, windStressMerid, windSpeed10m, ic
      !$acc           velocityZonal, velocityMeridional, normalVelocity,
#endif


      deallocate(zonalWSEdge, meridWSEdge)

      call mpas_timer_stop("bulk_ws")

      !-----------------------------------------------------------------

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

   subroutine ocn_surface_bulk_forcing_thick(forcingPool, surfaceThickne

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

      integer :: iCell, nCells

      real (kind=RKIND), dimension(:), pointer :: evaporationFlux, snowF
      real (kind=RKIND), dimension(:), pointer :: seaIceFreshWaterFlux, 
      real (kind=RKIND), dimension(:), pointer :: rainFlux

      err = 0

      if (bulkThicknessFluxOff) return

      call mpas_timer_start("bulk_thick", .false.)

      call mpas_pool_get_array(forcingPool, 'evaporationFlux', evaporati
      call mpas_pool_get_array(forcingPool, 'snowFlux', snowFlux)
      call mpas_pool_get_array(forcingPool, 'seaIceFreshWaterFlux', seaI
      call mpas_pool_get_array(forcingPool, 'icebergFreshWaterFlux', ice
      call mpas_pool_get_array(forcingPool, 'riverRunoffFlux', riverRuno
      call mpas_pool_get_array(forcingPool, 'iceRunoffFlux', iceRunoffFl
      call mpas_pool_get_array(forcingPool, 'rainFlux', rainFlux)

      nCells = nCellsHalo( 2 )

      ! Build surface fluxes at cell centers
#ifdef MPAS_OPENACC
      !$acc enter data copyin(evaporationFlux, snowFlux, seaIceFreshWate
      !$acc     riverRunoffFlux, iceRunoffFlux, rainFlux)

      !$acc parallel loop &
      !$acc     present(surfaceThicknessFlux, surfaceThicknessFluxRunoff
      !$acc     evaporationFlux, snowFlux, &
      !$acc     seaIceFreshWaterFlux, icebergFreshWaterFlux, riverRunoff
      !$acc     iceRunoffFlux, rainFlux)
#else
      !$omp parallel
      !$omp do schedule(runtime)
#endif
      do iCell = 1, nCells
        surfaceThicknessFlux(iCell) = surfaceThicknessFlux(iCell) + ( sn
                                    + seaIceFreshWaterFlux(iCell) + iceb
        surfaceThicknessFluxRunoff(iCell) = riverRunoffFlux(iCell) / rho
      end do
#ifndef MPAS_OPENACC
      !$omp end do
      !$omp end parallel
#endif

#ifdef MPAS_OPENACC
      !$acc exit data delete(evaporationFlux, snowFlux, seaIceFreshWater
      !$acc     riverRunoffFlux, iceRunoffFlux, rainFlux)
#endif

      call mpas_timer_stop("bulk_thick")

   end subroutine ocn_surface_bulk_forcing_thick!}}}

!***********************************************************************
!
!  routine ocn_surface_bulk_forcing_thick_subglacial_runoff
!
!> \brief   Determines the thickness forcing array used for the bulk for
!> \author  Irena Vankova
!> \date    July 2024
!> \details
!>  This routine computes the thickness forcing arrays used later in MPA
!
!-----------------------------------------------------------------------

   subroutine ocn_surface_bulk_forcing_thick_subglacial_runoff(forcingPo

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(inout) :: forcingPool !< Input: Forc
      real (kind=RKIND), dimension(:), intent(inout) ::  &
         surfaceThicknessFluxSubglacialRunoff !< Input/Output: Array for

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

      real (kind=RKIND), dimension(:), pointer :: subglacialRunoffFlux

      err = 0

      if (bulkThicknessFluxOff) return

      call mpas_timer_start("bulk_thick", .false.)

      call mpas_pool_get_array(forcingPool, 'subglacialRunoffFlux', subg

      nCells = nCellsHalo( 2 )

      ! Build surface fluxes at cell centers

#ifdef MPAS_OPENACC
      !$acc enter data copyin(subglacialRunoffFlux)

      !$acc parallel loop &
      !$acc     present(surfaceThicknessFluxSubglacialRunoff, subglacial
#else
      !$omp parallel
      !$omp do schedule(runtime)
#endif
          do iCell = 1, nCells
            surfaceThicknessFluxSubglacialRunoff(iCell) = subglacialRuno
          end do
#ifndef MPAS_OPENACC
      !$omp end do
      !$omp end parallel
#endif

#ifdef MPAS_OPENACC
      !$acc exit data delete(subglacialRunoffFlux)
#endif

      call mpas_timer_stop("bulk_thick")

   end subroutine ocn_surface_bulk_forcing_thick_subglacial_runoff!}}}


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

      !-----------------------------------------------------------------
      ! output variables
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< [out] error flag

      ! End preamble
      !-----------------------------------------------------------------
      ! Begin code

      !*** Initialize error flag and module defaults

      err = 0
      bulkWindStressOff    = .true.
      bulkThicknessFluxOff = .true.

      rainFluxTracerOn = .false.
      snowFluxTracerOn = .false.
      riverRunoffFluxTracerOn = .false.
      iceRunoffFluxTracerOn = .false.
      subglacialRunoffFluxTracerOn = .false.
      seaIceFreshWaterFluxTracerOn = .false.
      icebergFreshWaterFluxTracerOn = .false.
      landIceFreshwaterFluxTracerOn = .false.

      !*** Set on/off flags based in user input configuration

      if (config_use_bulk_wind_stress) &
         bulkWindStressOff    = .false.
      if (config_use_bulk_thickness_flux) &
         bulkThicknessFluxOff = .false.
      if (config_use_freshwaterTracers_rainFlux) &
         rainFluxTracerOn = .true.
      if (config_use_freshwaterTracers_snowFlux) &
         snowFluxTracerOn = .true.
      if (config_use_freshwaterTracers_riverRunoffFlux) &
         riverRunoffFluxTracerOn = .true.
      if (config_use_freshwaterTracers_iceRunoffFlux) &
         iceRunoffFluxTracerOn = .true.
      if (config_use_freshwaterTracers_subglacialRunoffFlux) &
         subglacialRunoffFluxTracerOn = .true.
      if (config_use_freshwaterTracers_seaIceFreshWaterFlux) &
         seaIceFreshWaterFluxTracerOn = .true.
      if (config_use_freshwaterTracers_icebergFreshWaterFlux) &
         icebergFreshWaterFluxTracerOn = .true.
      if (config_use_freshwaterTracers_landIceFreshwaterFlux) &
         landIceFreshwaterFluxTracerOn = .true.

      !-----------------------------------------------------------------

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
      integer, pointer :: index_temperature_fluxPtr, index_salinity_flux
      integer :: index_temperature_flux, index_salinity_flux
      integer, dimension(:), pointer :: nCellsArray

      type(mpas_pool_type),pointer :: tracersSurfaceFluxPool

      real (kind=RKIND), dimension(:), pointer :: latentHeatFlux, sensib
                                                  seaIceHeatFlux, iceber
      real (kind=RKIND), dimension(:), pointer :: seaIceFreshWaterFlux, 
      real (kind=RKIND), dimension(:), pointer :: shortWaveHeatFlux, pen
      real (kind=RKIND), dimension(:), pointer :: snowFlux, rainFlux
      real (kind=RKIND), dimension(:), pointer :: rainTemperatureFlux, e
                                                  seaIceTemperatureFlux,
                                                  totalFreshWaterTempera
      real (kind=RKIND), dimension(:), pointer :: landIcePressure
      real (kind=RKIND) :: requiredSalt, allowedSalt, surfaceTemperature

      err = 0

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)

      call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceFlux',trace

      call mpas_pool_get_dimension(tracersSurfaceFluxPool, &
                                  'index_temperatureSurfaceFlux', &
                                   index_temperature_fluxPtr)
      call mpas_pool_get_dimension(tracersSurfaceFluxPool, &
                                  'index_salinitySurfaceFlux', &
                                   index_salinity_fluxPtr)
      index_temperature_flux = index_temperature_fluxPtr
      index_salinity_flux    = index_salinity_fluxPtr

      call mpas_pool_get_array(forcingPool, 'latentHeatFlux', latentHeat
      call mpas_pool_get_array(forcingPool, 'sensibleHeatFlux', sensible
      call mpas_pool_get_array(forcingPool, 'longWaveHeatFluxUp', longWa
      call mpas_pool_get_array(forcingPool, 'longWaveHeatFluxDown', long
      call mpas_pool_get_array(forcingPool, 'seaIceHeatFlux', seaIceHeat
      call mpas_pool_get_array(forcingPool, 'icebergHeatFlux', icebergHe
      call mpas_pool_get_array(forcingPool, 'rainFlux', rainFlux)
      call mpas_pool_get_array(forcingPool, 'snowFlux', snowFlux)
      call mpas_pool_get_array(forcingPool, 'shortWaveHeatFlux', shortWa
      call mpas_pool_get_array(forcingPool, 'evaporationFlux', evaporati

      call mpas_pool_get_array(forcingPool, 'seaIceFreshWaterFlux', seaI
      call mpas_pool_get_array(forcingPool, 'icebergFreshWaterFlux', ice
      call mpas_pool_get_array(forcingPool, 'seaIceSalinityFlux', seaIce
      call mpas_pool_get_array(forcingPool, 'iceRunoffFlux', iceRunoffFl
      call mpas_pool_get_array(forcingPool, 'riverRunoffFlux', riverRuno
      call mpas_pool_get_array(forcingPool, 'penetrativeTemperatureFlux'

      call mpas_pool_get_array(forcingPool, 'landIcePressure', landIcePr

      call mpas_pool_get_array(forcingPool, 'rainTemperatureFlux', rainT
      call mpas_pool_get_array(forcingPool, 'evapTemperatureFlux', evapT
      call mpas_pool_get_array(forcingPool, 'seaIceTemperatureFlux', sea
      call mpas_pool_get_array(forcingPool, 'totalFreshWaterTemperatureF

      nCells = nCellsArray( 3 )

      ! Build surface fluxes at cell centers
      !$omp parallel
      !$omp do schedule(runtime) private(allowedSalt, requiredSalt)
      do iCell = 1, nCells
        tracersSurfaceFlux(index_temperature_flux, iCell) = tracersSurfa
                                                           + (latentHeat
                                                           + longWaveHea
                                                           + seaIceHeatF
                                                           - (snowFlux(i
                                                           * latent_heat

        ! Negative seaIceSalinityFlux is an extraction of salt from the 
        ! So, we negate seaIceSalinityFlux when determining how much sal
        requiredSalt = - seaIceSalinityFlux(iCell) * sflux_factor * dt /
        allowedSalt = min( 4.0_RKIND, tracerGroup(index_salinity_flux, m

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
      !$omp end parallel
      ! assume that snow comes in at 0 C
      ! assume that icebergs come in at 0 C

      ! Surface fluxes of water have an associated heat content, but the
      ! Assume surface fluxes of water have a temperature dependent on t
      ! Assume surface fluxes of water have zero salinity. So the RHS fo
      ! Only include this heat forcing when bulk thickness is turned on
      ! indices on tracerGroup are (iTracer, iLevel, iCell)
      if (.not. bulkThicknessFluxOff) then
         !$omp parallel
         !$omp do schedule(runtime) private(surfaceTemperatureFluxWithou
         do iCell = 1, nCells

           ! Accumulate fluxes that use the surface temperature
           rainTemperatureFlux(iCell) = rainFlux(iCell) * tracerGroup(in
           evapTemperatureFlux(iCell) = evaporationFlux(iCell) * tracerG

           ! Runoff can only have a minimum temperature of 0.0C, since i
           tracersSurfaceFluxRunoff(index_temperature_flux,iCell) = rive
                      * max(tracerGroup(index_temperature_flux,minLevelC

           ! Accumulate fluxes that use the freezing point
! mrp performance note: should call ocn_freezing_temperature just once h

           ! Already included in seaIceHeatFlux deriving from Icepack
           seaIceTemperatureFlux(iCell) = 0.0_RKIND

           surfaceTemperatureFluxWithoutRunoff = rainTemperatureFlux(iCe
                                                 seaIceTemperatureFlux(i

           tracersSurfaceFlux(index_temperature_flux, iCell) = tracersSu
              + surfaceTemperatureFluxWithoutRunoff

           ! add river runoff contribution for sending through coupler
           totalFreshWaterTemperatureFlux(iCell) = surfaceTemperatureFlu
              + tracersSurfaceFluxRunoff(index_temperature_flux,iCell)

           ! Fields with zero temperature are not accumulated. These inc
           !    snowFlux
           !    iceRunoffFlux
           !    icebergFlux

         end do
         !$omp end do
         !$omp end parallel
      endif ! bulkThicknessFluxOn

      ! convert short wave heat flux to a temperature flux
      !$omp parallel
      !$omp do schedule(runtime)
      do iCell = 1, nCells
         penetrativeTemperatureFlux(iCell) = shortWaveHeatFlux(iCell) * 
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_surface_bulk_forcing_active_tracers!}}}

!***********************************************************************
!
!  routine ocn_surface_bulk_forcing_active_tracers_subglacial_runoff
!
!> \brief   Determines the active tracers forcing array used for the bul
!> \author  Irena Vankova
!> \date    July 2024
!> \details
!>  This routine computes the active tracers forcing arrays used later i
!
!-----------------------------------------------------------------------

   subroutine ocn_surface_bulk_forcing_active_tracers_subglacial_runoff(
      tracersSurfaceFluxSubglacialRunoff, err)!{{{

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
      integer, pointer :: index_temperature_fluxPtr, index_salinity_flux
      integer :: index_temperature_flux, index_salinity_flux
      integer, dimension(:), pointer :: nCellsArray

      type(mpas_pool_type),pointer :: tracersSurfaceFluxPool

      real (kind=RKIND), dimension(:), pointer :: subglacialRunoffFlux
      real (kind=RKIND), dimension(:), pointer :: totalFreshWaterTempera
      real (kind=RKIND), dimension(:), pointer :: landIcePressure

      err = 0

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)

      call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceFlux',trace

      call mpas_pool_get_dimension(tracersSurfaceFluxPool, &
                                  'index_temperatureSurfaceFlux', &
                                   index_temperature_fluxPtr)
      call mpas_pool_get_dimension(tracersSurfaceFluxPool, &
                                  'index_salinitySurfaceFlux', &
                                   index_salinity_fluxPtr)
      index_temperature_flux = index_temperature_fluxPtr
      index_salinity_flux    = index_salinity_fluxPtr

      call mpas_pool_get_array(forcingPool, 'subglacialRunoffFlux', subg

      call mpas_pool_get_array(forcingPool, 'landIcePressure', landIcePr

      call mpas_pool_get_array(forcingPool, 'totalFreshWaterTemperatureF

      nCells = nCellsArray( 3 )

      ! Surface fluxes of water have an associated heat content, but the
      ! Assume surface fluxes of water have a temperature dependent on t
      ! Assume surface fluxes of water have zero salinity. So the RHS fo
      ! Only include this heat forcing when bulk thickness is turned on
      ! indices on tracerGroup are (iTracer, iLevel, iCell)
      if (.not. bulkThicknessFluxOff) then
         !$omp parallel
         !$omp do schedule(runtime)
         do iCell = 1, nCells

           if ( config_use_sgr_opt_temp_prescribed ) then
               !sgr with fixed prescribed temperature
               tracersSurfaceFluxSubglacialRunoff(index_temperature_flux
                   config_sgr_temperature_prescribed / rho_sw
           else
               !sgr with temperature equal to the local freezing point o
               tracersSurfaceFluxSubglacialRunoff(index_temperature_flux
                   ocn_freezing_temperature(salinity=0.0_RKIND, pressure
                                             inLandIceCavity=.true.) / r
           end if

           if ( config_use_sgr_opt_salt_prescribed ) then
               !sgr with fixed prescribed temperature
               tracersSurfaceFluxSubglacialRunoff(index_salinity_flux,iC
                   config_sgr_salinity_prescribed / rho_sw
           else
               !sgr with temperature equal to the local freezing point o
               tracersSurfaceFluxSubglacialRunoff(index_salinity_flux,iC
           end if

           ! add subglacial runoff contribution for sending through coup
           totalFreshWaterTemperatureFlux(iCell) = totalFreshWaterTemper
              + tracersSurfaceFluxSubglacialRunoff(index_temperature_flu

         end do
         !$omp end do
         !$omp end parallel
      endif ! bulkThicknessFluxOn

   end subroutine ocn_surface_bulk_forcing_active_tracers_subglacial_run

!***********************************************************************
!
!  routine ocn_surface_bulk_forcing_freshwater_tracers
!
!> \brief   computes a tracer tendency due to freshwater surface fluxes
!> \author  Carolyn Branecky Begeman
!> \date    June 2024
!> \details
!>  This routine computes a tracer tendency due to freshwater surface fl
!
!-----------------------------------------------------------------------

   subroutine ocn_surface_bulk_forcing_freshwater_tracers(meshPool, forc
      freshwaterSurfaceFlux, freshwaterSurfaceFluxRunoff, freshwaterSurf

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

      type (mpas_pool_type), intent(inout) :: forcingPool

      ! two dimensional arrays
      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         freshwaterSurfaceFlux, freshwaterSurfaceFluxRunoff, freshwaterS
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: tracerGroup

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
      integer, dimension(:), pointer :: nCellsArray

      type(mpas_pool_type),pointer :: tracersSurfaceFluxPool
      integer, pointer :: indexRain, indexSnow, indexRiverRunoff, indexI
         indexIcebergFreshWater, indexLandIceFreshwater
      real (kind=RKIND), dimension(:), pointer :: &
         rainFlux, snowFlux, riverRunoffFlux, iceRunoffFlux, seaIceFresh
         icebergFreshWaterFlux, landIceFreshwaterFlux

      err = 0

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)

      call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceFlux',trace
      call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_rainSu
      call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_snowSu
      call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_riverR
      call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_iceRun
      call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_seaIce
      call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_iceber
      call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_landIc

      call mpas_pool_get_array(forcingPool, 'rainFlux', rainFlux)
      call mpas_pool_get_array(forcingPool, 'snowFlux', snowFlux)
      call mpas_pool_get_array(forcingPool, 'riverRunoffFlux', riverRuno
      call mpas_pool_get_array(forcingPool, 'iceRunoffFlux', iceRunoffFl
      call mpas_pool_get_array(forcingPool, 'seaIceFreshWaterFlux', seaI
      call mpas_pool_get_array(forcingPool, 'icebergFreshWaterFlux', ice
      call mpas_pool_get_array(forcingPool, 'landIceFreshwaterFlux', lan

      nCells = nCellsArray( 3 )
      if (rainFluxTracerOn .and. associated(indexRain) .and. associated(
#ifndef MPAS_OPENACC
        !$omp parallel
        !$omp do schedule(runtime)
#endif
        do iCell=1,nCells
          freshwaterSurfaceFlux(indexRain, iCell) = rainFlux(iCell) / rh
        enddo  !  iCell
#ifndef MPAS_OPENACC
        !$omp end do
        !$omp end parallel
#endif
      endif
      if (snowFluxTracerOn .and. associated(indexSnow) .and. associated(
#ifndef MPAS_OPENACC
        !$omp parallel
        !$omp do schedule(runtime)
#endif
        do iCell=1,nCells
          freshwaterSurfaceFlux(indexSnow, iCell) = snowFlux(iCell) / rh
        enddo  !  iCell
#ifndef MPAS_OPENACC
        !$omp end do
        !$omp end parallel
#endif
      endif
      if (iceRunoffFluxTracerOn .and. associated(indexIceRunoff) .and. a
#ifndef MPAS_OPENACC
        !$omp parallel
        !$omp do schedule(runtime)
#endif
        do iCell=1,nCells
          freshwaterSurfaceFluxRunoff(indexIceRunoff, iCell) = iceRunoff
        enddo  !  iCell
#ifndef MPAS_OPENACC
        !$omp end do
        !$omp end parallel
#endif
      endif
      if (riverRunoffFluxTracerOn .and. associated(indexRiverRunoff) .an
#ifndef MPAS_OPENACC
        !$omp parallel
        !$omp do schedule(runtime)
#endif
        do iCell=1,nCells
          freshwaterSurfaceFluxRunoff(indexRiverRunoff, iCell) = riverRu
        enddo  !  iCell
#ifndef MPAS_OPENACC
        !$omp end do
        !$omp end parallel
#endif
      endif
      if (seaIceFreshWaterFluxTracerOn .and. associated(indexSeaIceFresh
#ifndef MPAS_OPENACC
        !$omp parallel
        !$omp do schedule(runtime)
#endif
        do iCell=1,nCells
          freshwaterSurfaceFlux(indexSeaIceFreshWater, iCell) = seaIceFr
        enddo  !  iCell
#ifndef MPAS_OPENACC
        !$omp end do
        !$omp end parallel
#endif
      endif
      if (icebergFreshWaterFluxTracerOn .and. associated(indexIcebergFre
#ifndef MPAS_OPENACC
        !$omp parallel
        !$omp do schedule(runtime)
#endif
        do iCell=1,nCells
          freshwaterSurfaceFlux(indexIcebergFreshWater, iCell) = iceberg
        enddo  !  iCell
#ifndef MPAS_OPENACC
        !$omp end do
        !$omp end parallel
#endif
      endif
      if (landIceFreshwaterFluxTracerOn .and. associated(indexLandIceFre
#ifndef MPAS_OPENACC
        !$omp parallel
        !$omp do schedule(runtime)
#endif
        do iCell=1,nCells
          freshwaterSurfaceFlux(indexLandIceFreshwater, iCell) = landIce
        enddo  !  iCell
#ifndef MPAS_OPENACC
        !$omp end do
        !$omp end parallel
#endif
      endif

   end subroutine ocn_surface_bulk_forcing_freshwater_tracers!}}}

!***********************************************************************
!
!  routine ocn_surface_bulk_forcing_freshwater_tracers_subglacial_runoff
!
!> \brief   computes a tracer tendency due to CFC surface fluxes
!> \author  Irena Vankova
!> \date    July 2024
!> \details
!>  This routine computes a tracer tendency due to CFC surface fluxes
!
!-----------------------------------------------------------------------

   subroutine ocn_surface_bulk_forcing_freshwater_tracers_subglacial_run
      tracersSurfaceFluxSubglacialRunoff, err)!{{{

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

      type (mpas_pool_type), intent(inout) :: forcingPool

      ! two dimensional arrays
      real (kind=RKIND), dimension(:,:), intent(inout) :: tracersSurface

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
      integer, dimension(:), pointer :: nCellsArray

      type(mpas_pool_type),pointer :: tracersSurfaceFluxPool
      integer, pointer :: indexSubglacialRunoff
      real (kind=RKIND), dimension(:), pointer :: subglacialRunoffFlux

      err = 0

      if (.not. subglacialRunoffFluxTracerOn) return

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)

      call mpas_pool_get_subpool(forcingPool, 'tracersSurfaceFlux',trace
      call mpas_pool_get_dimension(tracersSurfaceFluxPool, 'index_subgla

      call mpas_pool_get_array(forcingPool, 'subglacialRunoffFlux', subg

      nCells = nCellsArray( 3 )
      if (associated(indexSubglacialRunoff) .and. associated(subglacialR
#ifndef MPAS_OPENACC
        !$omp parallel
        !$omp do schedule(runtime)
#endif
        do iCell=1,nCells
          tracersSurfaceFluxSubglacialRunoff(indexSubglacialRunoff, iCel
        enddo  !  iCell
#ifndef MPAS_OPENACC
        !$omp end do
        !$omp end parallel
#endif
      endif

   end subroutine ocn_surface_bulk_forcing_freshwater_tracers_subglacial

end module ocn_surface_bulk_forcing


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
