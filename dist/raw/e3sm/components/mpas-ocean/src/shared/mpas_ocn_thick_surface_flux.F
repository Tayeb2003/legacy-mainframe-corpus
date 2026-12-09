! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_thick_surface_flux
!
!> \brief MPAS ocean surface fluxes for thickness
!> \author Doug Jacobsen
!> \date   12/17/12
!> \details
!>  This module contains the routine for computing
!>  tendencies for thickness from surface fluxes
!
!-----------------------------------------------------------------------

module ocn_thick_surface_flux

   use mpas_timer
   use mpas_derived_types
   use mpas_pool_routines
   use ocn_constants
   use ocn_config
   use ocn_mesh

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

   public :: ocn_thick_surface_flux_tend, &
             ocn_thick_surface_flux_init, &
             ocn_thick_surface_flux_tend_subglacial_runoff

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   logical :: surfaceThicknessFluxOn

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_thick_surface_flux_tend
!
!> \brief   Computes tendency term from horizontal advection of thicknes
!> \author  Doug Jacobsen
!> \date    15 September 2011
!> \details
!>  This routine computes the horizontal advection tendency for
!>  thickness based on current state and user choices of forcings.
!
!-----------------------------------------------------------------------

   subroutine ocn_thick_surface_flux_tend(transmissionCoefficients, tran
      surfaceThicknessFlux, surfaceThicknessFluxRunoff, tend, err)!{{{
      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         transmissionCoefficients,     &!< Input: Coefficients for the t
         transmissionCoefficientsRunoff !< Input: Coefficients for the t

      real (kind=RKIND), dimension(:), intent(in) :: &
         surfaceThicknessFlux,      &!< Input: surface flux of thickness
         surfaceThicknessFluxRunoff !< Input: surface flux of thickness 


      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         tend          !< Input/Output: thickness tendency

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

      integer :: iCell, k

      real (kind=RKIND) :: remainingFlux, remainingFluxRunoff

      err = 0

      if (.not. surfaceThicknessFluxOn) return

      call mpas_timer_start("thick surface flux")

#ifdef MPAS_OPENACC
      !$acc enter data copyin(transmissionCoefficients, transmissionCoef

      !$acc parallel loop &
      !$acc     present(tend, surfaceThicknessFlux, surfaceThicknessFlux
      !$acc     transmissionCoefficients, transmissionCoefficientsRunoff
      !$acc     private(k, remainingFlux, remainingFluxRunoff)
#else
      !$omp parallel
      !$omp do schedule(runtime) private(remainingFlux, remainingFluxRun
#endif
      do iCell = 1, nCellsOwned
        remainingFlux = 1.0_RKIND
        remainingFluxRunoff = 1.0_RKIND
        do k = minLevelCell(iCell), maxLevelCell(iCell)
          remainingFlux = remainingFlux - transmissionCoefficients(k, iC
          remainingFluxRunoff = remainingFluxRunoff - transmissionCoeffi
          tend(k, iCell) = tend(k, iCell) + surfaceThicknessFlux(iCell) 
                                          + surfaceThicknessFluxRunoff(i
        end do

        if(maxLevelCell(iCell) > 0 .and. remainingFlux > 0.0_RKIND) then
          tend(maxLevelCell(iCell), iCell) = tend(maxLevelCell(iCell), i
        end if

        if(maxLevelCell(iCell) > 0 .and. remainingFluxRunoff > 0.0_RKIND
          tend(maxLevelCell(iCell), iCell) = tend(maxLevelCell(iCell), i
             + remainingFluxRunoff * surfaceThicknessFluxRunoff(iCell)
        end if

      end do
#ifndef MPAS_OPENACC
      !$omp end do
      !$omp end parallel
#endif

#ifdef MPAS_OPENACC
      !$acc exit data delete(transmissionCoefficients, transmissionCoeff
#endif

      call mpas_timer_stop("thick surface flux")

   !--------------------------------------------------------------------

   end subroutine ocn_thick_surface_flux_tend!}}}

!***********************************************************************
!
!  routine ocn_thick_surface_flux_tend_subglacial_runoff
!
!> \brief   Computes tendency term from horizontal advection of thicknes
!> \author  Irena Vankova
!> \date    July 2024
!> \details
!>  This routine computes the horizontal advection tendency for
!>  thickness based on current state and user choices of forcings.
!
!-----------------------------------------------------------------------

   subroutine ocn_thick_surface_flux_tend_subglacial_runoff(transmission
      surfaceThicknessFluxSubglacialRunoff, tend, err)!{{{
      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(in) :: &
         transmissionCoefficientsSubglacialRunoff !< Input: Coefficients

      real (kind=RKIND), dimension(:), intent(in) :: &
         surfaceThicknessFluxSubglacialRunoff   !< Input: surface flux o


      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         tend          !< Input/Output: thickness tendency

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

      integer :: iCell, k

      real (kind=RKIND) :: remainingFlux, remainingFluxRunoff, remaining

      err = 0

      if (.not. surfaceThicknessFluxOn) return

      call mpas_timer_start("thick surface flux")

#ifdef MPAS_OPENACC
      !$acc enter data copyin(transmissionCoefficientsSubglacialRunoff)

      !$acc parallel loop &
      !$acc     present(tend, &
      !$acc     surfaceThicknessFluxSubglacialRunoff, transmissionCoeffi
      !$acc     minLevelCell, maxLevelCell) &
      !$acc     private(k, remainingFluxSubglacialRunoff)
#else
      !$omp parallel
      !$omp do schedule(runtime) private(remainingFluxSubglacialRunoff, 
#endif
      do iCell = 1, nCellsOwned
        remainingFluxSubglacialRunoff = 1.0_RKIND
        do k = minLevelCell(iCell), maxLevelCell(iCell)
          remainingFluxSubglacialRunoff = remainingFluxSubglacialRunoff 
          tend(k, iCell) = tend(k, iCell) + surfaceThicknessFluxSubglaci
        end do

        if(maxLevelCell(iCell) > 0 .and. remainingFluxSubglacialRunoff >
          tend(maxLevelCell(iCell), iCell) = tend(maxLevelCell(iCell), i
             + remainingFluxSubglacialRunoff * surfaceThicknessFluxSubgl
        end if

      end do
#ifndef MPAS_OPENACC
      !$omp end do
      !$omp end parallel
#endif

#ifdef MPAS_OPENACC
      !$acc exit data delete(transmissionCoefficientsSubglacialRunoff)
#endif

      call mpas_timer_stop("thick surface flux")

   !--------------------------------------------------------------------

   end subroutine ocn_thick_surface_flux_tend_subglacial_runoff!}}}

!***********************************************************************
!
!  routine ocn_thick_surface_flux_init
!
!> \brief   Initializes ocean horizontal thickness surface fluxes
!> \author  Doug Jacobsen
!> \date    12/17/12
!> \details
!>  This routine initializes quantities related to thickness
!>  surface fluxes in the ocean.
!
!-----------------------------------------------------------------------

   subroutine ocn_thick_surface_flux_init(err)!{{{

   !--------------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! call individual init routines for each parameterization
      !
      !-----------------------------------------------------------------

      integer, intent(out) :: err !< Output: error flag

      err = 0

      surfaceThicknessFluxOn = .true.

      if (config_disable_thick_sflux) then
         surfaceThicknessFluxOn = .false.
      end if

   !--------------------------------------------------------------------

   end subroutine ocn_thick_surface_flux_init!}}}

!***********************************************************************

end module ocn_thick_surface_flux

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||

! vim: foldmethod=marker
