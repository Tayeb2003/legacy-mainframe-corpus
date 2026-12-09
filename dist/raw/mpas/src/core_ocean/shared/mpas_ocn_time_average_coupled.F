! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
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
    use ocn_tracer_ecosys
    use ocn_tracer_DMS
    use ocn_tracer_MacroMolecules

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

        real (kind=RKIND), dimension(:), pointer :: avgEffectiveDensityI
        character (len=StrKIND), pointer :: config_land_ice_flux_mode

        integer :: iCell
        integer, pointer :: nAccumulatedCoupled, nCells

        logical, pointer :: config_use_ecosysTracers, &
                            config_use_DMSTracers,    &
                            config_use_MacroMoleculesTracers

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
                                                    avgOceanSurfaceFePar
                                                    avgOceanSurfaceFeDis

        real (kind=RKIND), dimension(:,:), pointer :: avgOceanSurfacePhy
                                                      avgOceanSurfaceDOC

        call mpas_pool_get_dimension(forcingPool, 'nCells', nCells)

        call mpas_pool_get_array(forcingPool, 'avgTracersSurfaceValue', 
        call mpas_pool_get_array(forcingPool, 'avgSurfaceVelocity', avgS
        call mpas_pool_get_array(forcingPool, 'avgSSHGradient', avgSSHGr
        call mpas_pool_get_array(forcingPool, 'nAccumulatedCoupled', nAc

        !$omp do schedule(runtime)
        do iCell = 1, nCells
           avgSurfaceVelocity(:, iCell) = 0.0_RKIND
           avgTracersSurfaceValue(:, iCell) = 0.0_RKIND
           avgSSHGradient(:, iCell) = 0.0_RKIND
        end do
        !$omp end do

        call mpas_pool_get_config(ocnConfigs, 'config_land_ice_flux_mode
        if(trim(config_land_ice_flux_mode) == 'coupled') then
           call mpas_pool_get_array(forcingPool, 'avgLandIceBoundaryLaye
           call mpas_pool_get_array(forcingPool, 'avgLandIceTracerTransf
           call mpas_pool_get_array(forcingPool, 'avgEffectiveDensityInL

           !$omp do schedule(runtime)
           do iCell = 1, nCells
              avgLandIceBoundaryLayerTracers(:, iCell) = 0.0_RKIND
              avgLandIceTracerTransferVelocities(:, iCell) = 0.0_RKIND
              avgEffectiveDensityInLandIce(iCell) = 0.0_RKIND
           end do
           !$omp end do
        end if

        !  set up BGC coupling fields if necessary
        call mpas_pool_get_config(ocnConfigs, 'config_use_ecosysTracers'
        call mpas_pool_get_config(ocnConfigs, 'config_use_DMSTracers', c
        call mpas_pool_get_config(ocnConfigs, 'config_use_MacroMolecules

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

           !$omp do schedule(runtime)
           do iCell = 1, nCells
              avgCO2_gas_flux(iCell) = 0.0_RKIND

              avgOceanSurfacePhytoC(:,iCell) = 0.0_RKIND

              avgOceanSurfaceDIC(iCell) = 0.0_RKIND
              avgOceanSurfaceNO3(iCell) = 0.0_RKIND
              avgOceanSurfaceSiO3(iCell) = 0.0_RKIND
              avgOceanSurfaceNH4(iCell) = 0.0_RKIND
              avgOceanSurfaceDOCr(iCell) = 0.0_RKIND
              avgOceanSurfaceFeParticulate(iCell) = 0.0_RKIND
              avgOceanSurfaceFeDissolved(iCell) = 0.0_RKIND
           end do
           !$omp end do
        end if

        if (config_use_DMSTracers) then
           call mpas_pool_get_subpool(forcingPool, 'DMSSeaIceCoupling', 

           call mpas_pool_get_array(DMSSeaIceCoupling, 'avgOceanSurfaceD
           call mpas_pool_get_array(DMSSeaIceCoupling, 'avgOceanSurfaceD

           !$omp do schedule(runtime)
           do iCell = 1, nCells
              avgOceanSurfaceDMS(iCell) = 0.0_RKIND
              avgOceanSurfaceDMSP(iCell) = 0.0_RKIND
           end do
           !$omp end do
        endif
        if (config_use_MacroMoleculesTracers) then
           call mpas_pool_get_subpool(forcingPool, 'MacroMoleculesSeaIce

           call mpas_pool_get_array(MacroMoleculesSeaIceCoupling, 'avgOc
           call mpas_pool_get_array(MacroMoleculesSeaIceCoupling, 'avgOc

           !$omp do schedule(runtime)
           do iCell = 1, nCells
              avgOceanSurfaceDOC(:,iCell) = 0.0_RKIND
              avgOceanSurfaceDON(iCell) = 0.0_RKIND
           end do
           !$omp end do
        endif

        call mpas_threading_barrier()
        !$omp master

        nAccumulatedCoupled = 0

        !$omp end master
        call mpas_threading_barrier()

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
    subroutine ocn_time_average_coupled_accumulate(diagnosticsPool, stat
        type (mpas_pool_type), intent(in) :: diagnosticsPool
        type (mpas_pool_type), intent(in) :: statePool
        type (mpas_pool_type), intent(inout) :: forcingPool
        integer, intent(in) :: timeLevel

        real (kind=RKIND), dimension(:,:), pointer :: surfaceVelocity, a
        real (kind=RKIND), dimension(:,:), pointer :: tracersSurfaceValu
        real (kind=RKIND), dimension(:,:), pointer :: avgSSHGradient
        real (kind=RKIND), dimension(:), pointer :: gradSSHZonal, gradSS
        integer :: iCell
        integer, pointer :: index_temperature, index_SSHzonal, index_SSH
        real (kind=RKIND), dimension(:,:), pointer :: landIceBoundaryLay
                                                      avgLandIceBoundary
        real (kind=RKIND), dimension(:), pointer :: effectiveDensityInLa
        character (len=StrKIND), pointer :: config_land_ice_flux_mode

        logical, pointer :: config_use_ecosysTracers, &
                            config_use_DMSTracers,    &
                            config_use_MacroMoleculesTracers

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

        call mpas_pool_get_array(diagnosticsPool, 'tracersSurfaceValue',
        call mpas_pool_get_array(diagnosticsPool, 'surfaceVelocity', sur
        call mpas_pool_get_array(diagnosticsPool, 'gradSSHZonal', gradSS
        call mpas_pool_get_array(diagnosticsPool, 'gradSSHMeridional', g

        call mpas_pool_get_array(forcingPool, 'avgTracersSurfaceValue', 
        call mpas_pool_get_array(forcingPool, 'avgSurfaceVelocity', avgS
        call mpas_pool_get_array(forcingPool, 'avgSSHGradient', avgSSHGr

        call mpas_pool_get_dimension(forcingPool, 'nCells', nCells)
        call mpas_pool_get_dimension(forcingPool, 'index_avgTemperatureS
        call mpas_pool_get_dimension(forcingPool, 'index_avgSSHGradientZ
        call mpas_pool_get_dimension(forcingPool, 'index_avgSSHGradientM

        call mpas_pool_get_array(forcingPool, 'nAccumulatedCoupled', nAc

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
        end do
        !$omp end do

        call mpas_pool_get_config(ocnConfigs, 'config_land_ice_flux_mode
        if(trim(config_land_ice_flux_mode) == 'coupled') then
           call mpas_pool_get_array(diagnosticsPool, 'landIceBoundaryLay
           call mpas_pool_get_array(diagnosticsPool, 'landIceTracerTrans
           call mpas_pool_get_array(statePool, 'effectiveDensityInLandIc

           call mpas_pool_get_array(forcingPool, 'avgLandIceBoundaryLaye
           call mpas_pool_get_array(forcingPool, 'avgLandIceTracerTransf
           call mpas_pool_get_array(forcingPool, 'avgEffectiveDensityInL

           !$omp do schedule(runtime)
           do iCell = 1, nCells
              avgLandIceBoundaryLayerTracers(:, iCell) = ( avgLandIceBou
                 + landIceBoundaryLayerTracers(:, iCell) ) / ( nAccumula
              avgLandIceTracerTransferVelocities(:, iCell) = ( avgLandIc
                 + landIceTracerTransferVelocities(:, iCell) ) / ( nAccu
              avgEffectiveDensityInLandIce(iCell) = ( avgEffectiveDensit
                 + effectiveDensityInLandIce(iCell) ) / ( nAccumulatedCo
           end do
           !$omp end do
        end if

        !  accumulate BGC coupling fields if necessary
        call mpas_pool_get_config(ocnConfigs, 'config_use_ecosysTracers'
        call mpas_pool_get_config(ocnConfigs, 'config_use_DMSTracers', c
        call mpas_pool_get_config(ocnConfigs, 'config_use_MacroMolecules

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

         call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
         call mpas_pool_get_array(tracersPool, 'ecosysTracers', ecosysTr

           !$omp do schedule(runtime)
           do iCell = 1, nCells

           avgCO2_gas_flux(iCell) = ( avgCO2_gas_flux(iCell) * nAccumula
              + CO2_gas_flux(iCell) ) / ( nAccumulatedCoupled + 1)

           avgOceanSurfacePhytoC(1,iCell) = ( avgOceanSurfacePhytoC(1,iC
              + ecosysTracers(ecosysIndices%diatC_ind,1,iCell) ) / ( nAc
           avgOceanSurfacePhytoC(2,iCell) = ( avgOceanSurfacePhytoC(2,iC
              + ecosysTracers(ecosysIndices%spC_ind,1,iCell) ) / ( nAccu
           avgOceanSurfacePhytoC(3,iCell) = ( avgOceanSurfacePhytoC(3,iC
              + ecosysTracers(ecosysIndices%phaeoC_ind,1,iCell) ) / ( nA

           avgOceanSurfaceDIC(iCell) = ( avgOceanSurfaceDIC(iCell) * nAc
              + ecosysTracers(ecosysIndices%dic_ind,1,iCell) ) / ( nAccu
           avgOceanSurfaceSiO3(iCell) = ( avgOceanSurfaceSiO3(iCell) * n
              + ecosysTracers(ecosysIndices%sio3_ind,1,iCell) ) / ( nAcc
           avgOceanSurfaceNO3(iCell) = ( avgOceanSurfaceNO3(iCell) * nAc
              + ecosysTracers(ecosysIndices%no3_ind,1,iCell) ) / ( nAccu
           avgOceanSurfaceNH4(iCell) = ( avgOceanSurfaceNH4(iCell) * nAc
              + ecosysTracers(ecosysIndices%nh4_ind,1,iCell) ) / ( nAccu
           avgOceanSurfaceFeDissolved(iCell) = ( avgOceanSurfaceFeDissol
              + ecosysTracers(ecosysIndices%fe_ind,1,iCell) ) / ( nAccum
!maltrud need to renormalize
           avgOceanSurfaceDOCr(iCell) = ( avgOceanSurfaceDOCr(iCell) * n
              + ecosysTracers(ecosysIndices%donr_ind,1,iCell) ) / ( nAcc

           avgOceanSurfaceFeParticulate(iCell) = 0.0_RKIND

           end do
           !$omp end do
        end if

        if (config_use_DMSTracers) then
           call mpas_pool_get_subpool(forcingPool, 'DMSSeaIceCoupling', 

           call mpas_pool_get_array(DMSSeaIceCoupling, 'avgOceanSurfaceD
           call mpas_pool_get_array(DMSSeaIceCoupling, 'avgOceanSurfaceD

           call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
           call mpas_pool_get_array(tracersPool, 'DMSTracers', DMSTracer

           !$omp do schedule(runtime)
           do iCell = 1, nCells
           avgOceanSurfaceDMS(iCell) = ( avgOceanSurfaceDMS(iCell) * nAc
              + DMSTracers(dmsIndices%dms_ind,1,iCell) ) / ( nAccumulate
           avgOceanSurfaceDMSP(iCell) = ( avgOceanSurfaceDMSP(iCell) * n
              + DMSTracers(dmsIndices%dmsp_ind,1,iCell) ) / ( nAccumulat
           end do
           !$omp end do
        endif

        if (config_use_MacroMoleculesTracers) then
           call mpas_pool_get_subpool(forcingPool, 'MacroMoleculesSeaIce

           call mpas_pool_get_array(MacroMoleculesSeaIceCoupling, 'avgOc
           call mpas_pool_get_array(MacroMoleculesSeaIceCoupling, 'avgOc

           call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)
           call mpas_pool_get_array(tracersPool, 'MacroMoleculesTracers'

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
        endif

        call mpas_threading_barrier()
        !$omp master

        nAccumulatedCoupled = nAccumulatedCoupled + 1

        !$omp end master
        call mpas_threading_barrier()

    end subroutine ocn_time_average_coupled_accumulate!}}}

end module ocn_time_average_coupled
