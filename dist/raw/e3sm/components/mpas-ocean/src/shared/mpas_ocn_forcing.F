! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_forcing
!
!> \brief MPAS ocean forcing
!> \author Doug Jacobsen
!> \date   04/25/12
!> \details
!>  This module contains driver routines for building the forcing arrays
!
!-----------------------------------------------------------------------

module ocn_forcing

   use mpas_kind_types
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_timekeeping
   use mpas_log
   use mpas_dmpar
   use ocn_constants
   use ocn_diagnostics_variables
   use ocn_config

   implicit none
   private
   save

   ! TRACER-CLEAN-UP
   ! Need to figure out what to do with absorption coefficient computati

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

   public :: ocn_forcing_init, &
             ocn_forcing_build_fraction_absorbed_array, &
             ocn_forcing_transmission

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------
   logical :: surfaceThicknessFluxOn, surfaceTracerFluxOn

!***********************************************************************

contains

!***********************************************************************

!***********************************************************************
!
!  routine ocn_forcing_init
!
!> \brief   Initializes forcing module
!> \author  Doug Jacobsen
!> \date    12/13/12
!> \details
!>  This routine initializes the forcing modules.
!
!-----------------------------------------------------------------------

   subroutine ocn_forcing_init(err)!{{{

      integer, intent(out) :: err !< Output: error flag

      err = 0

      surfaceThicknessFluxOn = .true.
      surfaceTracerFluxOn = .true.

      if (config_disable_thick_sflux) then
         surfaceThicknessFluxOn = .false.
      end if
      if (config_disable_tr_sflux) then
         surfaceTracerFluxOn = .false.
      end if

   end subroutine ocn_forcing_init!}}}

!***********************************************************************
!
!  routine ocn_forcing_build_fraction_absorbed_array
!
!> \brief   fraction absorbed coefficient array for surface forcing.
!> \author  Doug Jacobsen
!> \date    10/03/2013
!> \details
!>  This subroutine builds the fractionAbsorbed coefficient array for us
!>  applying surface fluxes deeper than the surface layer.
!
!-----------------------------------------------------------------------

    subroutine ocn_forcing_build_fraction_absorbed_array(meshPool, state
        type (mpas_pool_type), intent(in) :: meshPool !< Input: Mesh inf
        type (mpas_pool_type), intent(in) :: statePool !< Input: State i
        type (mpas_pool_type), intent(inout) :: forcingPool !< Input/Out
        integer, intent(out) :: err !< Output: Error code
        integer, intent(in), optional :: timeLevelIn

        !************************************************
        !
        ! Local Variables
        !
        !************************************************

        real (kind=RKIND) :: zTop, zBot, transmissionCoeffTop, transmiss

        real (kind=RKIND), dimension(:,:), pointer :: layerThickness, fr

        integer :: iCell, k, timeLevel, nCells

        integer, dimension(:), pointer :: minLevelCell, maxLevelCell, nC

        err = 0

        if (.not. surfaceThicknessFluxOn .and. .not. surfaceTracerFluxOn

        if (present(timeLevelIn)) then
           timeLevel = timeLevelIn
        else
           timeLevel = 1
        end if

        call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArra

        call mpas_pool_get_array(meshPool, 'minLevelCell', minLevelCell)
        call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)

        call mpas_pool_get_array(statePool, 'layerThickness', layerThick

        call mpas_pool_get_array(forcingPool, 'fractionAbsorbed', fracti
        call mpas_pool_get_array(forcingPool, 'fractionAbsorbedRunoff', 
        call mpas_pool_get_array(forcingPool, 'fractionAbsorbedSubglacia

        nCells = nCellsArray( 2 )

        do iCell = 1, nCells
           zTop = 0.0_RKIND
           transmissionCoeffTop = ocn_forcing_transmission(zTop, sfcFlxA
           do k = minLevelCell(iCell), maxLevelCell(iCell)
              zBot = zTop - layerThickness(k,iCell)
              transmissionCoeffBot = ocn_forcing_transmission(zBot, sfcF

              fractionAbsorbed(k, iCell) = transmissionCoeffTop - transm

              zTop = zBot
              transmissionCoeffTop = transmissionCoeffBot
           end do
        end do

!  now do river runoff separately

        do iCell = 1, nCells
           zTop = 0.0_RKIND
           transmissionCoeffTop = ocn_forcing_transmission(zTop, surface
           do k = minLevelCell(iCell), maxLevelCell(iCell)
              zBot = zTop - layerThickness(k,iCell)
              transmissionCoeffBot = ocn_forcing_transmission(zBot, surf

              fractionAbsorbedRunoff(k, iCell) = transmissionCoeffTop - 

              zTop = zBot
              transmissionCoeffTop = transmissionCoeffBot
           end do
        end do

!  now do subglacial runoff separately
        if ( trim(config_subglacial_runoff_mode) == 'data' ) then
            if ( trim(config_sgr_flux_vertical_location) == 'top' ) then
                do iCell = 1, nCells
                   zTop = 0.0_RKIND
                   transmissionCoeffTop = ocn_forcing_transmission(zTop,
                   do k = minLevelCell(iCell), maxLevelCell(iCell)
                      zBot = zTop - layerThickness(k,iCell)
                      transmissionCoeffBot = ocn_forcing_transmission(zB
                      fractionAbsorbedSubglacialRunoff(k, iCell) = trans
                      zTop = zBot
                      transmissionCoeffTop = transmissionCoeffBot
                   end do
                end do
            else if ( trim(config_sgr_flux_vertical_location) == 'unifor
                do iCell = 1, nCells
                   ! calculate total thickness
                   zTop = 0.0_RKIND
                   do k = minLevelCell(iCell), maxLevelCell(iCell)
                      zTop = zTop + layerThickness(k,iCell)
                   end do
                   ! distribute flux evenly throughout water column
                   zBot = 0.0_RKIND
                   do k = minLevelCell(iCell), maxLevelCell(iCell)
                     fractionAbsorbedSubglacialRunoff(k, iCell) = layerT
                   end do
                end do
            else if ( trim(config_sgr_flux_vertical_location) == 'bottom
                do iCell = 1, nCells
                   zTop = 0.0_RKIND
                   transmissionCoeffTop = ocn_forcing_transmission(zTop,
                   do k = maxLevelCell(iCell), minLevelCell(iCell), -1
                      zBot = zTop - layerThickness(k,iCell)
                      transmissionCoeffBot = ocn_forcing_transmission(zB
                      fractionAbsorbedSubglacialRunoff(k, iCell) = trans
                      zTop = zBot
                      transmissionCoeffTop = transmissionCoeffBot
                   end do
                end do
            end if
        end if

    end subroutine ocn_forcing_build_fraction_absorbed_array!}}}

!***********************************************************************
!
!  real function ocn_forcing_transmission
!
!> \brief   Transmission coefficient for surface forcing.
!> \author  Doug Jacobsen
!> \date    05/03/2013
!> \details
!>  This function computes and returns the transmission coefficient for 
!>  forcing based on depth. It uses an exponential decay function to det
!>  coefficients.
!
!-----------------------------------------------------------------------

   real (kind=RKIND) function ocn_forcing_transmission(z, attenuationCoe
      real (kind=RKIND), intent(in) :: z, attenuationCoefficient

      ocn_forcing_transmission = exp( max(z / attenuationCoefficient, -1

   end function ocn_forcing_transmission!}}}

!***********************************************************************

end module ocn_forcing

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
