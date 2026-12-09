! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_time_average_coupled
!
!> \brief MPAS ocean coupled time averager
!> \author Doug Jacobsen
!> \date   06/08/2013
!> \details
!>  This module contains the routines for time averaging
!>  coupling fields for the ocean core.
!
!-----------------------------------------------------------------------

module ocn_time_average_coupled

    use mpas_kind_types
    use mpas_derived_types
    use mpas_pool_routines
    use ocn_constants
    use ocn_config
    use ocn_equation_of_state
    use ocn_mesh
    use ocn_tracer_ecosys
    use ocn_tracer_DMS
    use ocn_tracer_MacroMolecules
    use ocn_diagnostics_variables

    implicit none
    save
    public

    contains

!***********************************************************************
!
!  routine ocn_time_average_coupled_init
!
!> \brief   Coupled time averager initialization
!> \author  Doug Jacobsen
!> \date    06/08/2013
!> \details
!>  This routine initializes the coupled time averaging fields
!
!-----------------------------------------------------------------------
    subroutine ocn_time_average_coupled_init(forcingPool)!{{{
        type (mpas_pool_type), intent(inout) :: forcingPool

        real (kind=RKIND), dimension(:,:), pointer :: avgTracersSurfaceV
                                                      avgLandIceBoundary

        real (kind=RKIND), dimension(:), pointer :: avgTotalFreshWaterTe
                                                    avgLandIceFreshwater
                                                    avgRemovedRiverRunof
                                                    avgLandIceHeatFlux, 

        real (kind=RKIND), dimension(:,:), pointer :: avgThermalForcingA
        real (kind=RKIND), dimension(:,:), pointer :: avgThermalForcingA

        integer :: iCell
        integer, pointer :: nAccumulatedCoupled, nCells

        type (mpas_pool_type), pointer :: ecosysAuxiliary

        type (mpas_pool_type), pointer :: ecosysSeaIceCoupling, &
                                          DMSSeaIceCoupling,    &
                                          MacroMoleculesSeaIceCoupling

        real (kind=RKIND), dimension(:), pointer :: avgCO2_gas_flux

        real (kind=RKIND), dimension(:), pointer :: avgOceanSurfaceDIC, 
                                                    avgOceanSurfaceDON, 
                                                    avgOceanSurfaceNO3, 
                                                    avgOceanSurfaceSiO3,
                                                    avgOceanSurfaceNH4, 
                                                    avgOceanSurfaceDMS, 
                                                    avgOceanSurfaceDMSP,
                                                    avgOceanSurfaceDOCr,
                                                    avgOceanSurfaceDOCSe
                                                    avgOceanSurfaceFePar
                                                    avgOceanSurfaceFeDis

        real (kind=RKIND), dimension(:,:), pointer :: avgOceanSurfacePhy
                                                      avgOceanSurfaceDOC

        call mpas_pool_get_dimension(forcingPool, 'nCells', nCells)

        call mpas_pool_get_array(forcingPool, 'avgTracersSurfaceValue', 
        call mpas_pool_get_array(forcingPool, 'avgSurfaceVelocity', avgS
        call mpas_pool_get_array(forcingPool, 'avgSSHGradient', avgSSHGr
        call mpas_pool_get_array(forcingPool, 'nAccumulatedCoupled', nAc
        call mpas_pool_get_array(forcingPool, 'avgTotalFreshWaterTempera

        !$omp parallel
        !$omp do schedule(runtime)
        do iCell = 1, nCells
           avgSurfaceVelocity(:, iCell) = 0.0_RKIND
           avgTracersSurfaceValue(:, iCell) = 0.0_RKIND
           avgSSHGradient(:, iCell) = 0.0_RKIND
           avgTotalFreshWaterTemperatureFlux(iCell) = 0.0_RKIND
        end do
        !$omp end do
        !$omp end parallel

        !if(trim(config_land_ice_flux_mode) == 'active') then
        !   call mpas_pool_get_array(forcingPool, 'avgLandIceBoundaryLay
        !   call mpas_pool_get_array(forcingPool, 'avgLandIceTracerTrans

        !   !$omp parallel
        !   !$omp do schedule(runtime)
        !   do iCell = 1, nCells
        !      avgLandIceBoundaryLayerTracers(:, iCell) = 0.0_RKIND
        !      avgLandIceTracerTransferVelocities(:, iCell) = 0.0_RKIND
        !   end do
        !   !$omp end do
        !   !$omp end parallel
        !end if

        ! Set up polar fields if necessary
        if(trim(config_land_ice_flux_mode) == 'active' .or. trim(config_
           call mpas_pool_get_array(forcingPool, 'avgLandIceFreshwaterFl
           call mpas_pool_get_array(forcingPool, 'avgLandIceHeatFlux', a

           !$omp parallel
           !$omp do schedule(runtime)
           do iCell = 1, nCells
              avgLandIceFreshwaterFlux(iCell) = 0.0_RKIND
              avgLandIceHeatFlux(iCell) = 0.0_RKIND
           end do
           !$omp end do
           !$omp end parallel
        end if

        if(config_remove_ais_river_runoff) then
           call mpas_pool_get_array(forcingPool, 'avgRemovedRiverRunoffF

           !$omp parallel
           !$omp do schedule(runtime)
           do iCell = 1, nCells
              avgRemovedRiverRunoffFlux(iCell) = 0.0_RKIND
           end do
           !$omp end do
           !$omp end parallel
        end if

        if(config_remove_ais_ice_runoff) then
           call mpas_pool_get_array(forcingPool, 'avgRemovedIceRunoffFlu
           call mpas_pool_get_array(forcingPool, 'avgRemovedIceRunoffHea

           !$omp parallel
           !$omp do schedule(runtime)
           do iCell = 1, nCells
              avgRemovedIceRunoffFlux(iCell) = 0.0_RKIND
              avgRemovedIceRunoffHeatFlux(iCell) = 0.0_RKIND
           end do
           !$omp end do
           !$omp end parallel
        end if

        if (trim(config_glc_thermal_forcing_coupling_mode) == '3d') then
           call mpas_pool_get_array(forcingPool, 'avgThermalForcingAtZLe
           call mpas_pool_get_array(forcingPool, 'avgThermalForcingAtZLe

           !$omp parallel
           !$omp do schedule(runtime)
           do iCell = 1, nCells
              avgThermalForcingAtZLevels(:, iCell) = 0.0_RKIND
              avgThermalForcingAtZLevelsMask(:, iCell) = 0.0_RKIND
           end do
           !$omp end do
           !$omp end parallel
        endif

        !  set up BGC coupling fields if necessary
        if (config_use_ecosysTracers) then

           call mpas_pool_get_subpool(forcingPool, 'ecosysAuxiliary', ec
           call mpas_pool_get_array(ecosysAuxiliary, 'avgCO2_gas_flux', 

           call mpas_pool_get_subpool(forcingPool, 'ecosysSeaIceCoupling

           call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfa
           call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfa
           call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfa
           call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfa
           call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfa
           call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfa
           call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfa
           call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfa
           call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurfa

           !$omp parallel
           !$omp do schedule(runtime)
           do iCell = 1, nCells
              avgCO2_gas_flux(iCell) = 0.0_RKIND

              avgOceanSurfacePhytoC(:,iCell) = 0.0_RKIND

              avgOceanSurfaceDIC(iCell) = 0.0_RKIND
              avgOceanSurfaceDOCSemiLabile(iCell) = 0.0_RKIND
              avgOceanSurfaceNO3(iCell) = 0.0_RKIND
              avgOceanSurfaceSiO3(iCell) = 0.0_RKIND
              avgOceanSurfaceNH4(iCell) = 0.0_RKIND
              avgOceanSurfaceDOCr(iCell) = 0.0_RKIND
              avgOceanSurfaceFeParticulate(iCell) = 0.0_RKIND
              avgOceanSurfaceFeDissolved(iCell) = 0.0_RKIND
           end do
           !$omp end do
           !$omp end parallel
        end if

        if (config_use_DMSTracers) then
           call mpas_pool_get_subpool(forcingPool, 'DMSSeaIceCoupling', 

           call mpas_pool_get_array(DMSSeaIceCoupling, 'avgOceanSurfaceD
           call mpas_pool_get_array(DMSSeaIceCoupling, 'avgOceanSurfaceD

           !$omp parallel
           !$omp do schedule(runtime)
           do iCell = 1, nCells
              avgOceanSurfaceDMS(iCell) = 0.0_RKIND
              avgOceanSurfaceDMSP(iCell) = 0.0_RKIND
           end do
           !$omp end do
           !$omp end parallel
        endif
        if (config_use_MacroMoleculesTracers) then
           call mpas_pool_get_subpool(forcingPool, 'MacroMoleculesSeaIce

           call mpas_pool_get_array(MacroMoleculesSeaIceCoupling, 'avgOc
           call mpas_pool_get_array(MacroMoleculesSeaIceCoupling, 'avgOc

           !$omp parallel
           !$omp do schedule(runtime)
           do iCell = 1, nCells
              avgOceanSurfaceDOC(:,iCell) = 0.0_RKIND
              avgOceanSurfaceDON(iCell) = 0.0_RKIND
           end do
           !$omp end do
           !$omp end parallel
        endif

        nAccumulatedCoupled = 0

    end subroutine ocn_time_average_coupled_init!}}}

!***********************************************************************
!
!  routine ocn_time_average_coupled_accumulate
!
!> \brief   Coupled time averager accumulation
!> \author  Doug Jacobsen
!> \date    06/08/2013
!> \details
!>  This routine accumulated the coupled time averaging fields
!
!-----------------------------------------------------------------------
    subroutine ocn_time_average_coupled_accumulate(statePool, forcingPoo
        use ocn_constants, only: &
             latent_heat_fusion_mks

        type (mpas_pool_type), intent(in) :: statePool
        type (mpas_pool_type), intent(inout) :: forcingPool
        integer, intent(in) :: timeLevel

        real (kind=RKIND), dimension(:,:), pointer :: avgSurfaceVelocity
        real (kind=RKIND), dimension(:,:), pointer :: avgTracersSurfaceV
        real (kind=RKIND), dimension(:,:), pointer :: avgSSHGradient
        integer :: iCell
        integer, pointer :: index_temperaturePtr, index_SSHzonalPtr, &
                 index_SSHmeridionalPtr, nAccumulatedCoupled, nCells
        integer :: index_temperature, index_SSHzonal, index_SSHmeridiona
        real (kind=RKIND), dimension(:,:), pointer :: &
                                                      avgLandIceBoundary
        real (kind=RKIND), dimension(:), pointer :: totalFreshWaterTempe
                                                    landIceFreshwaterFlu
                                                    landIceHeatFlux, avg
                                                    removedRiverRunoffFl
                                                    removedIceRunoffFlux
                                                    avgRemovedIceRunoffH

        type (mpas_pool_type), pointer :: tracersPool

        real (kind=RKIND), dimension(:,:,:), pointer :: &
           ecosysTracers,  &
           DMSTracers,     &
           MacroMoleculesTracers

        type (mpas_pool_type), pointer :: ecosysSeaIceCoupling, &
                                          DMSSeaIceCoupling,    &
                                          MacroMoleculesSeaIceCoupling

        type (mpas_pool_type), pointer :: ecosysAuxiliary
        real (kind=RKIND), dimension(:), pointer :: CO2_gas_flux, avgCO2

        real (kind=RKIND), dimension(:), pointer :: avgOceanSurfaceDIC, 
                                                    avgOceanSurfaceDON, 
                                                    avgOceanSurfaceDOCSe
                                                    avgOceanSurfaceNO3, 
                                                    avgOceanSurfaceSiO3,
                                                    avgOceanSurfaceNH4, 
                                                    avgOceanSurfaceDMS, 
                                                    avgOceanSurfaceDMSP,
                                                    avgOceanSurfaceDOCr,
                                                    avgOceanSurfaceFePar
                                                    avgOceanSurfaceFeDis

        real (kind=RKIND), dimension(:,:), pointer :: avgOceanSurfacePhy
                                                      avgOceanSurfaceDOC

        call mpas_pool_get_array(forcingPool, 'avgTracersSurfaceValue', 
        call mpas_pool_get_array(forcingPool, 'avgSurfaceVelocity', avgS
        call mpas_pool_get_array(forcingPool, 'avgSSHGradient', avgSSHGr

        call mpas_pool_get_array(forcingPool, 'totalFreshWaterTemperatur
        call mpas_pool_get_array(forcingPool, 'avgTotalFreshWaterTempera

        call mpas_pool_get_dimension(forcingPool, 'nCells', nCells)
        call mpas_pool_get_dimension(forcingPool, &
                                     'index_avgTemperatureSurfaceValue',
                                      index_temperaturePtr)
        call mpas_pool_get_dimension(forcingPool, &
                                     'index_avgSSHGradientZonal', &
                                      index_SSHzonalPtr)
        call mpas_pool_get_dimension(forcingPool, &
                                     'index_avgSSHGradientMeridional', &
                                      index_SSHmeridionalPtr)
        index_temperature   = index_temperaturePtr
        index_SSHzonal      = index_SSHzonalPtr
        index_SSHmeridional = index_SSHmeridionalPtr

        call mpas_pool_get_array(forcingPool, 'nAccumulatedCoupled', nAc

        !$omp parallel
        !$omp do schedule(runtime)
        do iCell = 1, nCells
           avgTracersSurfaceValue(:, iCell) = avgTracersSurfaceValue(:, 
                                            + tracersSurfaceValue(:, iCe
           avgTracersSurfaceValue(index_temperature, iCell) = avgTracers
           avgTracersSurfaceValue(:, iCell) = avgTracersSurfaceValue(:, 

           avgSSHGradient(index_SSHzonal, iCell) = ( avgSSHGradient(inde
                                                 + gradSSHZonal(iCell) )
           avgSSHGradient(index_SSHmeridional, iCell) = ( avgSSHGradient
                                                 + gradSSHMeridional(iCe
           avgSurfaceVelocity(:, iCell) = ( avgSurfaceVelocity(:, iCell)
                                        / ( nAccumulatedCoupled + 1 )
           avgTotalFreshWaterTemperatureFlux(iCell) = ( avgTotalFreshWat
                                               + totalFreshWaterTemperat

        end do
        !$omp end do
        !$omp end parallel

        !if(trim(config_land_ice_flux_mode) == 'active') then
        !   call mpas_pool_get_array(forcingPool, 'avgLandIceBoundaryLay
        !   call mpas_pool_get_array(forcingPool, 'avgLandIceTracerTrans

        !   !$omp parallel
        !   !$omp do schedule(runtime)
        !   do iCell = 1, nCells
        !      avgLandIceBoundaryLayerTracers(:, iCell) = ( avgLandIceBo
        !         + landIceBoundaryLayerTracers(:, iCell) ) / ( nAccumul
        !      avgLandIceTracerTransferVelocities(:, iCell) = ( avgLandI
        !         + landIceTracerTransferVelocities(:, iCell) ) / ( nAcc
        !   end do
        !   !$omp end do
        !   !$omp end parallel
        !end if

        ! Accumulate polar fields if necessary
        if(trim(config_land_ice_flux_mode) == 'active' .or. trim(config_
           call mpas_pool_get_array(forcingPool, 'avgLandIceFreshwaterFl
           call mpas_pool_get_array(forcingPool, 'landIceFreshwaterFlux'
           call mpas_pool_get_array(forcingPool, 'avgLandIceHeatFlux', a
           call mpas_pool_get_array(forcingPool, 'landIceHeatFlux', land

           !$omp parallel
           !$omp do schedule(runtime)
           do iCell = 1, nCells
              avgLandIceFreshwaterFlux(iCell) = ( avgLandIceFreshwaterFl
                                              + landIceFreshwaterFlux(iC
              avgLandIceHeatFlux(iCell) = ( avgLandIceHeatFlux(iCell) * 
                                        + landIceHeatFlux(iCell) ) / ( n
           end do
           !$omp end do
           !$omp end parallel

        end if

        if (config_remove_ais_river_runoff) then
           call mpas_pool_get_array(forcingPool, 'avgRemovedRiverRunoffF
           call mpas_pool_get_array(forcingPool, 'removedRiverRunoffFlux

           !$omp parallel
           !$omp do schedule(runtime)
           do iCell = 1, nCells
              avgRemovedRiverRunoffFlux(iCell) = ( avgRemovedRiverRunoff
                                               + removedRiverRunoffFlux(
           end do
           !$omp end do
           !$omp end parallel

        end if

        if (config_remove_ais_ice_runoff) then
           call mpas_pool_get_array(forcingPool, 'avgRemovedIceRunoffFlu
           call mpas_pool_get_array(forcingPool, 'avgRemovedIceRunoffHea
           call mpas_pool_get_array(forcingPool, 'removedIceRunoffFlux',

           !$omp parallel
           !$omp do schedule(runtime)
           do iCell = 1, nCells
              avgRemovedIceRunoffFlux(iCell) = ( avgRemovedIceRunoffFlux
                                             + removedIceRunoffFlux(iCel
              avgRemovedIceRunoffHeatFlux(iCell) = ( avgRemovedIceRunoff
                                             + removedIceRunoffFlux(iCel
           end do
           !$omp end do
           !$omp end parallel

        end if

        if (trim(config_glc_thermal_forcing_coupling_mode) == '3d') then
           call accumulate_glc_3d_thermal_forcing(statePool, forcingPool
        endif

        !  accumulate BGC coupling fields if necessary
        if (config_use_ecosysTracers) then

         call mpas_pool_get_subpool(forcingPool, 'ecosysAuxiliary', ecos
         call mpas_pool_get_array(ecosysAuxiliary, 'CO2_gas_flux', CO2_g
         call mpas_pool_get_array(ecosysAuxiliary, 'avgCO2_gas_flux', av

         call mpas_pool_get_subpool(forcingPool, 'ecosysSeaIceCoupling',

         call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurface
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurface
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurface
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurface
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurface
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurface
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurface
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurface
         call mpas_pool_get_array(ecosysSeaIceCoupling, 'avgOceanSurface

         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_array(tracersPool, 'ecosysTracers', ecosysTr

           !$omp parallel
           !$omp do schedule(runtime)
           do iCell = 1, nCells

           avgCO2_gas_flux(iCell) = ( avgCO2_gas_flux(iCell) * nAccumula
              + CO2_gas_flux(iCell) ) / ( nAccumulatedCoupled + 1)

           avgOceanSurfacePhytoC(1,iCell) = ( avgOceanSurfacePhytoC(1,iC
              + ecosysTracers(diatC_ind_MPAS,1,iCell) ) / ( nAccumulated
           avgOceanSurfacePhytoC(2,iCell) = ( avgOceanSurfacePhytoC(2,iC
              + ecosysTracers(spC_ind_MPAS,1,iCell) ) / ( nAccumulatedCo
! Currently no Phaeo in MARBL
!          avgOceanSurfacePhytoC(3,iCell) = ( avgOceanSurfacePhytoC(3,iC
!             + ecosysTracers(phaeoC_ind_MPAS,1,iCell) ) / ( nAccumulate
           avgOceanSurfacePhytoC(3,iCell) = 0.0_RKIND

           avgOceanSurfaceDIC(iCell) = ( avgOceanSurfaceDIC(iCell) * nAc
              + ecosysTracers(dic_ind_MPAS,1,iCell) ) / ( nAccumulatedCo
           avgOceanSurfaceDOCSemiLabile(iCell) = ( avgOceanSurfaceDOCSem
              + ecosysTracers(doc_ind_MPAS,1,iCell) ) / ( nAccumulatedCo
           avgOceanSurfaceSiO3(iCell) = ( avgOceanSurfaceSiO3(iCell) * n
              + ecosysTracers(sio3_ind_MPAS,1,iCell) ) / ( nAccumulatedC
           avgOceanSurfaceNO3(iCell) = ( avgOceanSurfaceNO3(iCell) * nAc
              + ecosysTracers(no3_ind_MPAS,1,iCell) ) / ( nAccumulatedCo
           avgOceanSurfaceNH4(iCell) = ( avgOceanSurfaceNH4(iCell) * nAc
              + ecosysTracers(nh4_ind_MPAS,1,iCell) ) / ( nAccumulatedCo
           avgOceanSurfaceFeDissolved(iCell) = ( avgOceanSurfaceFeDissol
              + ecosysTracers(fe_ind_MPAS,1,iCell) ) / ( nAccumulatedCou
           avgOceanSurfaceDOCr(iCell) = ( avgOceanSurfaceDOCr(iCell) * n
              + ecosysTracers(docr_ind_MPAS,1,iCell) ) / ( nAccumulatedC

           avgOceanSurfaceFeParticulate(iCell) = 0.0_RKIND

           end do
           !$omp end do
           !$omp end parallel
        end if

        if (config_use_DMSTracers) then
           call mpas_pool_get_subpool(forcingPool, 'DMSSeaIceCoupling', 

           call mpas_pool_get_array(DMSSeaIceCoupling, 'avgOceanSurfaceD
           call mpas_pool_get_array(DMSSeaIceCoupling, 'avgOceanSurfaceD

           call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
           call mpas_pool_get_array(tracersPool, 'DMSTracers', DMSTracer

           !$omp parallel
           !$omp do schedule(runtime)
           do iCell = 1, nCells
           avgOceanSurfaceDMS(iCell) = ( avgOceanSurfaceDMS(iCell) * nAc
              + DMSTracers(dmsIndices%dms_ind,1,iCell) ) / ( nAccumulate
           avgOceanSurfaceDMSP(iCell) = ( avgOceanSurfaceDMSP(iCell) * n
              + DMSTracers(dmsIndices%dmsp_ind,1,iCell) ) / ( nAccumulat
           end do
           !$omp end do
           !$omp end parallel
        endif

        if (config_use_MacroMoleculesTracers) then
           call mpas_pool_get_subpool(forcingPool, 'MacroMoleculesSeaIce

           call mpas_pool_get_array(MacroMoleculesSeaIceCoupling, 'avgOc
           call mpas_pool_get_array(MacroMoleculesSeaIceCoupling, 'avgOc

           call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
           call mpas_pool_get_array(tracersPool, 'MacroMoleculesTracers'

           !$omp parallel
           !$omp do schedule(runtime)
           do iCell = 1, nCells
           avgOceanSurfaceDOC(1,iCell) = ( avgOceanSurfaceDOC(1,iCell) *
              + MacroMoleculesTracers(macrosIndices%poly_ind,1,iCell) ) 
           avgOceanSurfaceDOC(2,iCell) = ( avgOceanSurfaceDOC(2,iCell) *
              + MacroMoleculesTracers(macrosIndices%lip_ind,1,iCell) ) /
!maltrud need to renormalize
           avgOceanSurfaceDON(iCell) = ( avgOceanSurfaceDON(iCell) * nAc
              + MacroMoleculesTracers(macrosIndices%prot_ind,1,iCell) ) 
           end do
           !$omp end do
           !$omp end parallel
        endif

        nAccumulatedCoupled = nAccumulatedCoupled + 1

    end subroutine ocn_time_average_coupled_accumulate!}}}


!***********************************************************************
!
!  routine accumulate_glc_3d_thermal_forcing
!
!> \brief   Coupled time averager accumulation for 3D thermal forcing
!> \author  Xylar Asay-Davis
!> \date    03/05/2025
!> \details
!>  This routine accumulated the coupled time average of the 3D thermal
!>  forcing
!
!-----------------------------------------------------------------------
    subroutine accumulate_glc_3d_thermal_forcing(statePool, forcingPool,
        use ocn_constants, only: &
             latent_heat_fusion_mks

        type (mpas_pool_type), intent(in) :: statePool
        type (mpas_pool_type), intent(inout) :: forcingPool
        integer, intent(in) :: timeLevel

        integer :: iCell
        real (kind=RKIND), dimension(:,:), pointer :: avgThermalForcingA
        real (kind=RKIND), dimension(:,:), pointer :: avgThermalForcingA
        real (kind=RKIND), dimension(:), pointer :: glcZLevels
        real (kind=RKIND), dimension(:), pointer :: ssh

        type (mpas_pool_type), pointer :: tracersPool

        real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers
        integer, pointer :: indexTemperature, indexSalinity, nGlcZLevels
                            nCells, nAccumulatedCoupled
        integer :: iLevel, iLevelGlc, iLevelAbove, iLevelBelow

        real (kind=RKIND) :: freezingTemp, glcz, zMin, zMax, zAbove, zBe
                             alpha, salin, temp, press

        call mpas_pool_get_dimension(forcingPool, 'nCells', nCells)
        call mpas_pool_get_dimension(forcingPool, 'nGlcZLevels', nGlcZLe

        call mpas_pool_get_array(forcingPool, 'nAccumulatedCoupled', nAc

        call mpas_pool_get_array(forcingPool, 'glcZLevels', glcZLevels)
        call mpas_pool_get_array(statePool, 'ssh', ssh, timeLevel)

        call mpas_pool_get_array(forcingPool, 'avgThermalForcingAtZLevel
        call mpas_pool_get_array(forcingPool, 'avgThermalForcingAtZLevel
        call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
        call mpas_pool_get_array(tracersPool, 'activeTracers', activeTra
        call mpas_pool_get_dimension(tracersPool, 'index_temperature', i
        call mpas_pool_get_dimension(tracersPool, 'index_salinity', inde

        !$omp parallel
        !$omp do collapse(2) schedule(runtime) &
        !$omp    private(iLevelGlc, iCell, glcz, zMin, zMax, iLevelAbove
        !$omp            iLevelBelow, zAbove, zBelow, alpha, salin, &
        !$omp            temp, press, freezingTemp)
        do iLevelGlc = 1, nGlcZLevels
            do iCell = 1, nCells
                ! calculate thermal forcing at identified level for each
                glcz = glcZLevels(iLevelGlc)

                if (glcz > ssh(iCell) .or. glcz < -bottomDepth(iCell) .o
                    minLevelCell(iCell) > maxLevelCell(iCell)) then
                    ! mask out glc levels that are too shallow or too de
                    avgThermalForcingAtZLevels(iLevelGlc, iCell) = &
                        ( avgThermalForcingAtZLevels(iLevelGlc, iCell) *
                          + 0.0_RKIND) / (nAccumulatedCoupled + 1)
                    avgThermalForcingAtZLevelsMask(iLevelGlc, iCell) = &
                        ( avgThermalForcingAtZLevelsMask(iLevelGlc, iCel
                          + 0.0_RKIND) / ( nAccumulatedCoupled + 1)
                    cycle
                end if

                ! find which zMid values glcz lies between and the linea
                ! interpolation factor alpha between them

                zMin = zMid(minLevelCell(iCell), iCell)
                zMax = zMid(maxLevelCell(iCell), iCell)
                if (glcz > zMin .or. minLevelCell(iCell) == maxLevelCell
                    ! above the middle of the top level so no interpolat
                    iLevelAbove = minLevelCell(iCell)
                    iLevelBelow = minLevelCell(iCell)
                    alpha = 0.0_RKIND
                else if (glcz < zMax) then
                    ! below the middle of the bottom level so no interpo
                    iLevelAbove = maxLevelCell(iCell)
                    iLevelBelow = maxLevelCell(iCell)
                    alpha = 0.0_RKIND
                else
                    do iLevel = minLevelCell(iCell), maxLevelCell(iCell)
                        iLevelAbove = iLevel
                        iLevelBelow = iLevel + 1
                        zAbove = zMid(iLevelAbove, iCell)
                        zBelow = zMid(iLevelBelow, iCell)
                        if (glcz >= zBelow) then
                            exit
                        end if
                    end do
                    alpha = (glcz - zAbove) / (zBelow - zAbove)
                end if

                ! linearly interpolate salinity, temperature, and pressu
                salin = activeTracers(indexSalinity, iLevelAbove, iCell)
                      + activeTracers(indexSalinity, iLevelBelow, iCell)

                temp = activeTracers(indexTemperature, iLevelAbove, iCel
                     + activeTracers(indexTemperature, iLevelBelow, iCel

                press = pressure(iLevelAbove, iCell) * (1.0_RKIND - alph
                      + pressure(iLevelBelow, iCell) * alpha

                freezingTemp = ocn_freezing_temperature(salinity=salin, 
                                                        inLandIceCavity=

                avgThermalForcingAtZLevels(iLevelGlc, iCell) = &
                    ( avgThermalForcingAtZLevels(iLevelGlc, iCell) * nAc
                      + temp - freezingTemp ) / ( nAccumulatedCoupled + 
                avgThermalForcingAtZLevelsMask(iLevelGlc, iCell) = &
                    ( avgThermalForcingAtZLevelsMask(iLevelGlc, iCell) *
                     + 1.0_RKIND) / ( nAccumulatedCoupled + 1)
            end do
        end do
        !$omp end do
        !$omp end parallel

    end subroutine accumulate_glc_3d_thermal_forcing!}}}

end module ocn_time_average_coupled
