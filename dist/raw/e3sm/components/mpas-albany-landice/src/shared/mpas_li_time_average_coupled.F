!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! \file mpas_li_time_average_coupled.F
!
! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  li_time_average_coupled
!
!> \brief MALI time averager for coupling 
!> \author Stephen Price and Matthew Hoffman, modified 
!>         after similarly named subroutine for MPAS Ocean 
!>         written by Doug Jacobsen.
!> \date   04 March 2025
!> \details
!> This module contains subroutines for time averaging of MALI fluxes 
!> for use in coupling to E3SM.
!
!-----------------------------------------------------------------------

module li_time_average_coupled

    use mpas_kind_types
    use mpas_derived_types
    use mpas_pool_routines

    implicit none
    save
    public

    contains

!***********************************************************************
!
!  routine li_time_average_coupled_init
!
!> \brief   Coupled time averager initialization
!> \author  Stephen Price 
!> \date    04 March 2025
!> \details
!>  This routine initializes the coupled time averaging fields
!
!-----------------------------------------------------------------------
    subroutine li_time_average_coupled_init(meshPool,timeAveragingPool)

        type (mpas_pool_type), intent(in) :: meshPool          
        type (mpas_pool_type), intent(inout) :: timeAveragingPool

        real (kind=RKIND), dimension(:), pointer :: avgBareIceAblationAp
                avgFaceMeltFlux, avgFloatingBMBFlux
        ! fields for ISMIP reporting not included in the above
        real (kind=RKIND), dimension(:), pointer :: avgSMBFlux, avgGroun

        integer, pointer :: nCells

        real (kind=RKIND), pointer :: timeAccumulatedCoupled 

        integer :: iCell

        call mpas_pool_get_dimension(meshPool, 'nCells', nCells)

        call mpas_pool_get_array(timeAveragingPool, 'timeAccumulatedCoup
        ! fields for E3SM coupling
        call mpas_pool_get_array(timeAveragingPool, 'avgBareIceAblationA
        call mpas_pool_get_array(timeAveragingPool, 'avgCalvingFlux', av
        call mpas_pool_get_array(timeAveragingPool, 'avgFaceMeltFlux', a
        call mpas_pool_get_array(timeAveragingPool, 'avgFloatingBMBFlux'
        ! fields for ISMIP reporting not included in the above
        call mpas_pool_get_array(timeAveragingPool, 'avgSMBFlux', avgSMB
        call mpas_pool_get_array(timeAveragingPool, 'avgGroundedBMBFlux'
        call mpas_pool_get_array(timeAveragingPool, 'avgGroundingLineFlu
        call mpas_pool_get_array(timeAveragingPool, 'avgDhdt', avgDhdt)

        do iCell = 1, nCells
           avgBareIceAblationApplied(iCell) = 0.0_RKIND
           avgCalvingFlux(iCell) = 0.0_RKIND
           avgFaceMeltFlux(iCell) = 0.0_RKIND
           avgFloatingBMBFlux(iCell) = 0.0_RKIND
           ! fields for ISMIP reporting not included in the above
           avgSMBFlux(iCell) = 0.0_RKIND
           avgGroundedBMBFlux(iCell) = 0.0_RKIND
           avgGroundingLineFlux(iCell) = 0.0_RKIND
           avgDhdt(iCell) = 0.0_RKIND
        end do

        timeAccumulatedCoupled = 0.0_RKIND

    end subroutine li_time_average_coupled_init

!***********************************************************************
!
!  routine li_time_average_coupled_accumulate
!
!> \brief   Coupled time averager accumulation
!> \author  Stephen Price
!> \date    04 March 2025
!> \details
!>  This routine accumulates the coupled time averaging fields
!
!-----------------------------------------------------------------------
    subroutine li_time_average_coupled_accumulate(timeAveragingPool, geo
            
        use li_setup 

        type (mpas_pool_type), intent(inout) :: timeAveragingPool
        type (mpas_pool_type), intent(in) :: geometryPool
        type (mpas_pool_type), intent(in) :: meshPool
        type (mpas_pool_type), intent(in) :: velocityPool

        real (kind=RKIND), dimension(:), pointer :: bareIceAblationAppli
                                                    calvingThickness, av
                                                    faceMeltingThickness
                                                    floatingBasalMassBal
        ! fields for ISMIP reporting not included in the above
        real (kind=RKIND), dimension(:), pointer :: avgSMBFlux, avgGroun
        real (kind=RKIND), dimension(:), pointer :: sfcMassBalApplied, g
                                                    fluxAcrossGroundingL
        integer, pointer :: nCells

        real (kind=RKIND), pointer :: timeAccumulatedCoupled, rhoi, delt

        integer :: iCell

        call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
        call mpas_pool_get_config(liConfigs, 'config_ice_density', rhoi)
        call mpas_pool_get_array(meshPool, 'deltat', deltat)
        call mpas_pool_get_array(timeAveragingPool, 'timeAccumulatedCoup
        call mpas_pool_get_array(geometryPool, 'bareIceAblationApplied',
        call mpas_pool_get_array(geometryPool, 'calvingThickness', calvi
        call mpas_pool_get_array(geometryPool, 'faceMeltingThickness', f
        call mpas_pool_get_array(geometryPool, 'floatingBasalMassBalAppl
        call mpas_pool_get_array(timeAveragingPool, 'avgBareIceAblationA
        call mpas_pool_get_array(timeAveragingPool, 'avgCalvingFlux', av
        call mpas_pool_get_array(timeAveragingPool, 'avgFaceMeltFlux', a
        call mpas_pool_get_array(timeAveragingPool, 'avgFloatingBMBFlux'
        ! fields for ISMIP reporting not included in the above
        call mpas_pool_get_array(timeAveragingPool, 'avgSMBFlux', avgSMB
        call mpas_pool_get_array(timeAveragingPool, 'avgGroundedBMBFlux'
        call mpas_pool_get_array(timeAveragingPool, 'avgGroundingLineFlu
        call mpas_pool_get_array(timeAveragingPool, 'avgDhdt', avgDhdt)
        call mpas_pool_get_array(geometryPool, 'sfcMassBalApplied', sfcM
        call mpas_pool_get_array(geometryPool, 'groundedBasalMassBalAppl
        call mpas_pool_get_array(velocityPool, 'fluxAcrossGroundingLineO
        call mpas_pool_get_array(geometryPool, 'dHdt', dHdt)

        do iCell = 1, nCells

           avgBareIceAblationApplied(iCell) = ( avgBareIceAblationApplie
                                               + bareIceAblationApplied(

           avgCalvingFlux(iCell) = ( avgCalvingFlux(iCell) * timeAccumul
                                                + calvingThickness(iCell

           avgFaceMeltFlux(iCell) = ( avgFaceMeltFlux(iCell) * timeAccum
                                                + faceMeltingThickness(i
                                        
           avgFloatingBMBFlux(iCell) = ( avgFloatingBMBFlux(iCell) * tim
                                                + floatingBasalMassBalAp

           ! fields for ISMIP reporting not included in the above
           avgSMBFlux(iCell) = ( avgSMBFlux(iCell) * timeAccumulatedCoup
                                                + sfcMassBalApplied(iCel

           avgGroundedBMBFlux(iCell) = ( avgGroundedBMBFlux(iCell) * tim
                                                + groundedBasalMassBalAp

           avgGroundingLineFlux(iCell) = ( avgGroundingLineFlux(iCell) *
                                                + fluxAcrossGroundingLin

           avgDhdt(iCell) = ( avgDhdt(iCell) * timeAccumulatedCoupled &
                                                + dHdt(iCell) * deltat) 

        end do

        timeAccumulatedCoupled = timeAccumulatedCoupled + deltat

    end subroutine li_time_average_coupled_accumulate

end module li_time_average_coupled
