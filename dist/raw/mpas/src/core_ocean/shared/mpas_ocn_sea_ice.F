! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_sea_ice
!
!> \brief MPAS ocean sea ice formation module
!> \author Doug Jacobsen
!> \date   08/19/2013
!> \details
!>  This module contains routines for the formation of sea ice.
!
!-----------------------------------------------------------------------

module ocn_sea_ice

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

   public :: ocn_sea_ice_formation, &
             ocn_sea_ice_init

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   integer :: verticalLevelCap
   logical :: frazilFormationOn

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_sea_ice_formation
!
!> \brief   Performs the formation of Sea Ice within the ocean.
!> \author  Doug Jacobsen
!> \date    08/19/2013
!> \details
!>   ocn_sea_ice_formation performs the adjustment of tracer values
!>   and layerThickness based on the formation of frazil ice within the 
!
!-----------------------------------------------------------------------

   subroutine ocn_sea_ice_formation(meshPool, indexTemperature, indexSal

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), intent(in) :: meshPool !< Input: Mesh infor

      integer :: indexTemperature !< Input: Index in tracers array for t
      integer :: indexSalinity !< Input: Index in tracers array for sali

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------

      real (kind=RKIND), dimension(:), intent(inout) :: seaIceEnergy !< 
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: tracers !< I
      real (kind=RKIND), dimension(:,:), intent(inout) :: layerThickness
      integer, intent(inout) :: err !< Error flag

      !-----------------------------------------------------------------
      !
      ! output variables
      !
      !-----------------------------------------------------------------

      !-----------------------------------------------------------------
      !
      ! local variables
      !
      !-----------------------------------------------------------------

      integer :: maxLevel, nTracers
      integer :: iCell, k, iTracer
      integer, pointer :: nCells, nVertLevels, nCellsSolve

      integer, dimension(:), pointer :: maxLevelCell

      real (kind=RKIND) :: netEnergyChange, availableEnergyChange, energ
      real (kind=RKIND) :: temperatureChange, thicknessChange, iceThickn
      real (kind=RKIND) :: referenceSalinity, iceSalinity
      real (kind=RKIND) :: freezingTemp, density_ice
      real (kind=RKIND), dimension(:), allocatable :: iceTracer

      if(.not. frazilFormationOn) return

      call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
      call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      nTracers = size(tracers, dim=1)


      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)

      allocate(iceTracer(nTracers))
      iceTracer = 0.0_RKIND
      iceTracer(indexSalinity) = sea_ice_salinity * ppt_to_salt

      density_ice = rho_ice

      !$omp do schedule(runtime) private(maxLevel, netEnergyChange, k, f
      !$omp                              temperatureChange, thicknessCha
      do iCell = 1, nCellsSolve ! Check performance of these two loop de
!     do iCell = nCellsSolve, 1, -1
         maxLevel = min(maxLevelCell(iCell), verticalLevelCap)
         netEnergyChange = 0.0_RKIND

         ! Loop over vertical levels, starting from the bottom of a colu
         do k = maxLevel, 1, -1
            freezingTemp = ocn_freezing_temperature(tracers(indexSalinit
                                                    pressure=0.0_RKIND, 
                                                    inLandIceCavity=.fal
            ! availableEnergyChange is:
            !     positive when frazil ice is formed
            !     negative when frazil ice can be melted
            availableEnergyChange = rho_sw * cp_sw * layerThickness(k, i
                                      * (freezingTemp - tracers(indexTem

            ! energyChange is capped when negative.
            !      melting energy can't be greater than the amount of en
            !      available in formed ice.
            energyChange = max(availableEnergyChange, -netEnergyChange)

            ! Compute temperature change in ocean cell due to energy cha
            temperatureChange = energyChange / ( rho_sw * cp_sw * layerT
            ! Compute thickness change in ocean cell due to energy chang
            thicknessChange = energyChange / ( rho_sw * latent_heat_fusi
            ! Compute thickness change in sea ice due to energy change
            iceThicknessChange = energyChange / ( density_ice * latent_h

            ! Update all tracers based on the thickness change
            do iTracer = 1, nTracers
               if(iTracer /= indexTemperature) then
                  ! computed as:
                  !    \rho_{ocn} h_{ocn}^{pre} \theta_{ocn}^{pre} =
                  !               \rho_{ocn}^{new} h_{ocn}^{new} \theta_
                  tracers(iTracer, k, iCell) = ( rho_sw * layerThickness
                                               - density_ice * iceThickn
                                               (rho_sw * (layerThickness
               end if
            end do

            ! Adjust Temperature
            tracers(indexTemperature, k, iCell) = tracers(indexTemperatu
            ! Adjust Thickness
            layerThickness(k,iCell) = layerThickness(k,iCell) + thicknes

            ! Add energyChange to netEnergyChange.
            ! netEnergyChange should always be >= 0.0
            netEnergyChange = netEnergychange + energyChange
         end do

         ! Add netEnergyChange to the cell's energy.
         ! seaIceEnergy should always be >= 0.0
         seaIceEnergy(iCell) = seaIceEnergy(iCell) + netEnergyChange

         ! Adjust top layer one more time, based on energy availabe in s
         ! This really only allows melting of previously formed ice to o
         if(maxLevelCell(iCell) >= 1 .and. seaIceEnergy(iCell) > 0.0_RKI
            k = 1

            netEnergychange = 0.0_RKIND
            freezingTemp = ocn_freezing_temperature(tracers(indexSalinit
                                                    pressure=0.0_RKIND, 
                                                    inLandIceCavity=.fal
            ! availableEnergyChange is:
            !     positive when frazil ice is formed
            !     negative when frazil ice can be melted
            availableEnergyChange = rho_sw * cp_sw * layerThickness(k, i
                                      * (freezingTemp - tracers(indexTem

            ! energyChange is capped when negative.
            !      melting energy can't be greater than the amount of en
            !      available in formed ice.
            !      compared with seaIceEnergy in this case, rather than 
            energyChange = max(availableEnergyChange, -seaIceEnergy(iCel

            ! Compute temperature change in ocean cell due to energy cha
            temperatureChange = energyChange / ( rho_sw * cp_sw * layerT
            ! Compute thickness change in ocean cell due to energy chang
            thicknessChange = energyChange / ( rho_sw * latent_heat_fusi
            ! Compute thickness change in sea ice due to energy change
            iceThicknessChange = energyChange / ( density_ice * latent_h

            ! Update all tracers based on the thickness change
            do iTracer = 1, nTracers
               if(iTracer /= indexTemperature) then
                  ! computed as:
                  !    \rho_{ocn} h_{ocn}^{pre} \theta_{ocn}^{pre} =
                  !               \rho_{ocn}^{new} h_{ocn}^{new} \theta_
                  tracers(iTracer, k, iCell) = ( rho_sw * layerThickness
                                               - density_ice * iceThickn
                                               (rho_sw * (layerThickness
               end if
            end do

            ! Adjust Temperature
            tracers(indexTemperature, k, iCell) = tracers(indexTemperatu
            ! Adjust Thickness
            layerThickness(k,iCell) = layerThickness(k,iCell) + thicknes

            ! Add energyChange to netEnergyChange.
            ! netEnergyChange should always be >= 0.0
            seaIceEnergy(iCell) = seaIceEnergy(iCell) + energyChange
         end if
      end do
      !$omp end do

      deallocate(iceTracer)

   end subroutine ocn_sea_ice_formation!}}}

!***********************************************************************
!
!  routine ocn_sea_ice_init
!
!> \brief   Initializes ocean sea ice module.
!> \author  Doug Jacobsen
!> \date    08/19/2013
!> \details
!>  This routine initializes the ocean sea ice module and variables..
!
!-----------------------------------------------------------------------

   subroutine ocn_sea_ice_init(nVertLevels, err)!{{{

      integer, intent(in) :: nVertLevels !< Input: Number of vertical le
      integer, intent(out) :: err !< Output: error flag

      logical, pointer :: config_use_frazil_ice_formation, config_monoto

      err = 0

      call mpas_pool_get_config(ocnConfigs, 'config_use_frazil_ice_forma
      call mpas_pool_get_config(ocnConfigs, 'config_frazil_in_open_ocean
      call mpas_pool_get_config(ocnConfigs, 'config_monotonic', config_m

      frazilFormationOn = .false.

      if(config_use_frazil_ice_formation .and. config_frazil_in_open_oce
        frazilFormationOn = .true.
      end if

      if(.not. config_monotonic) then
        verticalLevelCap = 1
      else
        verticalLevelCap = nVertLevels
      end if

   end subroutine ocn_sea_ice_init!}}}

!***********************************************************************

end module ocn_sea_ice

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
