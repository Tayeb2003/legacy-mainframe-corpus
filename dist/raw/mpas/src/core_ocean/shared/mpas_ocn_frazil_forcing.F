! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_frazil_forcing
!
!> \brief MPAS ocean frazil formation module
!> \author Todd Ringler
!> \date   10/19/2015
!> \details
!>  This module contains routines for the formation of frazil ice.
!
!-----------------------------------------------------------------------

module ocn_frazil_forcing

   use mpas_kind_types
   use mpas_constants
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_timekeeping
   use mpas_timer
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

   public :: ocn_frazil_forcing_build_arrays, &
             ocn_frazil_forcing_tracers, &
             ocn_frazil_forcing_layer_thickness, &
             ocn_frazil_forcing_init

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   logical :: frazilFormationOn

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_frazil_forcing_tracers
!
!> \brief   Determines the tracer tendency due to frazil
!> \author  Todd Ringler
!> \date    18 October 2015
!> \details
!>  This routine adds to the tracer tendency arrays
!>  used to compute tracer at n+1.
!
!-----------------------------------------------------------------------

   subroutine ocn_frazil_forcing_tracers(meshPool, tracersPool, groupNam

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      character (len=*) :: groupName !< Input: Name of tracer group

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(inout) :: meshPool !< Input/Output: 
      type (mpas_pool_type), intent(inout) :: tracersPool !< Input/Outpu
      type (mpas_pool_type), intent(inout) :: forcingPool  !< Input/Outp
      real (kind=RKIND), dimension(:,:,:), intent(inout) ::  tracersTend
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

      if ( .not. frazilFormationOn ) return

      call mpas_timer_start("tracer frazil")

      if ( trim(groupName) == 'activeTracers' ) then
         call ocn_frazil_forcing_active_tracers(meshPool, tracersPool, f
      end if

      call mpas_timer_stop("tracer frazil")

   end subroutine ocn_frazil_forcing_tracers!}}}

!***********************************************************************
!
!  routine ocn_frazil_forcing_layer_thickness
!
!> \brief   Add tendency due to frazil processes
!> \author  Todd Ringler
!> \date    18 October 2015
!> \details
!>  This routine adds a tendency to layer thickness due to frazil format
!
!-----------------------------------------------------------------------

   subroutine ocn_frazil_forcing_layer_thickness(meshPool, forcingPool, 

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
      real (kind=RKIND), intent(inout), dimension(:,:) :: layerThickness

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

      integer :: iCell, k, nCells
      integer, dimension(:), pointer :: nCellsArray
      integer, dimension(:), pointer :: maxLevelCell
      real (kind=RKIND), dimension(:,:), pointer :: frazilLayerThickness

      err = 0

      if ( .not. frazilFormationOn ) return

      call mpas_timer_start("frazil thickness tendency")

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_array(forcingPool, 'frazilLayerThicknessTendenc

      ! frazil fields are needed only over 0 and 1 halos
      nCells = nCellsArray( 2 )

      ! Build surface fluxes at cell centers
      !$omp do schedule(runtime) private(k)
      do iCell = 1, nCells
        do k = 1, maxLevelCell(iCell)
          layerThicknessTend(k,iCell) = layerThicknessTend(k,iCell) + fr
        end do
      end do
      !$omp end do

      call mpas_timer_stop("frazil thickness tendency")

   end subroutine ocn_frazil_forcing_layer_thickness!}}}


!***********************************************************************
!
!  routine ocn_frazil_forcing_active_tracers
!
!> \brief   Adds the active tracers forcing due to frazil
!> \author  Todd Ringler
!> \date    18 October 2015
!> \details
!>  This routine adds the active tracers forcing due to frazil
!>  from which tracer tendencies are computed later.
!
!-----------------------------------------------------------------------

   subroutine ocn_frazil_forcing_active_tracers(meshPool, tracersPool, f

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: meshPool !< Input: mesh infor
      type (mpas_pool_type), intent(inout) :: tracersPool !< Input: trac
      type (mpas_pool_type), intent(inout) :: forcingPool !< Input: Forc

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: activeTracer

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

      integer :: iCell, k, nCells
      integer, pointer :: indexTemperature
      integer, pointer :: indexSalinity
      integer, pointer, dimension(:) :: nCellsArray
      integer, pointer, dimension(:) :: maxLevelCell

      real (kind=RKIND), dimension(:,:), pointer :: frazilTemperatureTen
      real (kind=RKIND), dimension(:,:), pointer :: frazilSalinityTenden

      err = 0

      if ( .not. frazilFormationOn ) return

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_dimension(tracersPool, 'index_temperature', ind
      call mpas_pool_get_dimension(tracersPool, 'index_salinity', indexS

      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_array(forcingPool, 'frazilTemperatureTendency',
      call mpas_pool_get_array(forcingPool, 'frazilSalinityTendency', fr

      ! frazil fields are needed only over 0 and 1 halos
      nCells = nCellsArray( 2 )

      ! add to surface fluxes at cell centers
      !$omp do schedule(runtime) private(k)
      do iCell = 1, nCells
        do k = 1, maxLevelCell(iCell)
          activeTracersTend(indexTemperature,k,iCell) = activeTracersTen
                                                      + frazilTemperatur
          activeTracersTend(indexSalinity,k,iCell) = activeTracersTend(i
        end do
      end do
      !$omp end do

   end subroutine ocn_frazil_forcing_active_tracers!}}}

!***********************************************************************
!
!  routine ocn_frazil_forcing_build_arrays
!
!> \brief   Performs the formation of frazil within the ocean.
!> \author  Todd Ringler
!> \date    10/19/2015
!> \details
!>   ocn_frazil_forcing_build_arrays computes the tendencies to layer th
!>   due to the creation and possible melting of frazil ice
!>
!>   these tendencies can be retrieved at any point by calling into ocn_
!>
!>   the pressure exerted by the frazil on the ocean "surface" is added 
!>
!>   this routine should be call at the beginning of whatever time stepp
!>      and the tendencies should be retieved when building up the RHS o
!>      and salinity equations.
!>
!>   this routine is only applicable to the surface pressure, thickness 
!
!-----------------------------------------------------------------------

   subroutine ocn_frazil_forcing_build_arrays(domain, meshPool, forcingP

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), pointer, intent(in) :: meshPool !< Input: M
      type (mpas_pool_type), pointer, intent(in) :: diagnosticsPool !< I

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain
      type (mpas_pool_type), pointer, intent(inout) :: statePool !< Inpu
      type (mpas_pool_type), pointer, intent(inout) :: forcingPool !< In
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
      type (mpas_pool_type), pointer :: tracersPool

      real (kind=RKIND), dimension(:,:), pointer :: frazilLayerThickness
      real (kind=RKIND), dimension(:,:), pointer :: frazilTemperatureTen
      real (kind=RKIND), dimension(:,:), pointer :: frazilSalinityTenden
      real (kind=RKIND), dimension(:), pointer :: frazilSurfacePressure
      integer, dimension(:), pointer :: landIceMask

      integer :: iCell, k, nCells
      integer, dimension(:), pointer :: nCellsArray
      integer, pointer :: nVertLevels
      real (kind=RKIND) :: dt, columnTemperatureMin

      type (MPAS_timeInterval_type) :: timeStep
      real (kind=RKIND), pointer :: config_frazil_heat_of_fusion
      real (kind=RKIND), pointer :: config_frazil_ice_density
      real (kind=RKIND), pointer :: config_frazil_fractional_thickness_l
      real (kind=RKIND), pointer :: config_frazil_maximum_depth
      real (kind=RKIND), pointer :: config_specific_heat_sea_water
      real (kind=RKIND), pointer :: config_frazil_sea_ice_reference_sali
      real (kind=RKIND), pointer :: config_frazil_land_ice_reference_sal
      real (kind=RKIND), pointer :: config_frazil_maximum_freezing_tempe
      logical, pointer :: config_frazil_use_surface_pressure
      logical, pointer :: config_frazil_in_open_ocean
      logical, pointer :: config_frazil_under_land_ice

      real (kind=RKIND) :: newFrazilIceThickness, newThicknessWeightedSa
      real (kind=RKIND) :: sumNewFrazilIceThickness, sumNewThicknessWeig
      real (kind=RKIND) :: meltedFrazilIceThickness, meltedThicknessWeig
      real (kind=RKIND) :: oceanFreezingTemperature, frazilSalinity

      real (kind=RKIND), pointer, dimension(:)     :: accumulatedFrazilI
      real (kind=RKIND), pointer, dimension(:)     :: accumulatedFrazilI
      real (kind=RKIND), pointer, dimension(:)     :: accumulatedFrazilI
      real (kind=RKIND), pointer, dimension(:)     :: accumulatedFrazilI
      real (kind=RKIND), pointer, dimension(:)     :: accumulatedLandIce
      real (kind=RKIND), pointer, dimension(:)     :: accumulatedLandIce
      real (kind=RKIND), pointer, dimension(:)     :: ssh
      real (kind=RKIND), pointer, dimension(:,:)   :: zMid
      real (kind=RKIND), pointer, dimension(:,:)   :: layerThickness
      real (kind=RKIND), pointer, dimension(:,:)   :: density
      real (kind=RKIND), pointer, dimension(:,:)   :: pressure
      real (kind=RKIND), pointer, dimension(:,:,:) :: activeTracers

      integer, dimension(:), pointer :: maxLevelCell
      integer, pointer :: indexTemperature !< index in tracers array for
      integer, pointer :: indexSalinity !< index in tracers array for sa
      integer :: kBottomFrazil  ! k index where testing for frazil begin

      logical :: underLandIce ! indicates if we are under land ice

      real (kind=RKIND) :: potential  ! scalar holding freezing/melt pot
      real (kind=RKIND) :: freezingEnergy  ! energy available for freezi
      real (kind=RKIND) :: meltingEnergy ! energy available for melting,

      ! if frazil is not enabled, return
      if(.not. frazilFormationOn) return

      call mpas_timer_start("frazil")

      ! get pool pointers
      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

      ! get dimensions
      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(tracersPool, 'index_temperature', ind
      call mpas_pool_get_dimension(tracersPool, 'index_salinity', indexS

      ! get mesh information
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)

      ! get arrays
      ! note: state information is used to produce tendencies, so always
      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      call mpas_pool_get_array(statePool, 'accumulatedFrazilIceMass', ac
      call mpas_pool_get_array(statePool, 'accumulatedFrazilIceMass', ac
      call mpas_pool_get_array(statePool, 'accumulatedFrazilIceSalinity'
      call mpas_pool_get_array(statePool, 'accumulatedFrazilIceSalinity'
      call mpas_pool_get_array(statePool, 'accumulatedLandIceFrazilMass'
      call mpas_pool_get_array(statePool, 'accumulatedLandIceFrazilMass'
      call mpas_pool_get_array(statePool, 'ssh', ssh, 1)
      call mpas_pool_get_array(tracersPool, 'activeTracers', activeTrace
      call mpas_pool_get_array(diagnosticsPool, 'zMid', zMid)
      call mpas_pool_get_array(diagnosticsPool, 'density', density)
      call mpas_pool_get_array(diagnosticsPool, 'pressure', pressure)
      call mpas_pool_get_array(forcingPool, 'frazilTemperatureTendency',
      call mpas_pool_get_array(forcingPool, 'frazilSalinityTendency', fr
      call mpas_pool_get_array(forcingPool, 'frazilLayerThicknessTendenc
      call mpas_pool_get_array(forcingPool, 'frazilSurfacePressure', fra
      call mpas_pool_get_array(forcingPool, 'landIceMask', landIceMask)

      ! get configure parameters
      call mpas_pool_get_config(ocnConfigs, 'config_frazil_in_open_ocean
      call mpas_pool_get_config(ocnConfigs, 'config_frazil_under_land_ic
      call mpas_pool_get_config(ocnConfigs, 'config_frazil_maximum_depth
      call mpas_pool_get_config(ocnConfigs, 'config_frazil_fractional_th
      call mpas_pool_get_config(ocnConfigs, 'config_specific_heat_sea_wa
      call mpas_pool_get_config(ocnConfigs, 'config_frazil_heat_of_fusio
      call mpas_pool_get_config(ocnConfigs, 'config_frazil_ice_density',
      call mpas_pool_get_config(ocnConfigs, 'config_frazil_sea_ice_refer
      call mpas_pool_get_config(ocnConfigs, 'config_frazil_land_ice_refe
      call mpas_pool_get_config(ocnConfigs, 'config_frazil_use_surface_p
      call mpas_pool_get_config(ocnConfigs, 'config_frazil_maximum_freez
                                config_frazil_maximum_freezing_temperatu

      ! get time step in units of seconds
      timeStep = mpas_get_clock_timestep(domain % clock, ierr=err)
      call mpas_get_timeInterval(timeStep, dt=dt)

      ! initialize frazil tendency fields
      frazilTemperatureTendency = 0.0_RKIND
      frazilSalinityTendency = 0.0_RKIND
      frazilLayerThicknessTendency = 0.0_RKIND

      ! frazil fields are needed only over 0 and 1 halos
      nCells = nCellsArray( 2 )

      ! loop over all columns
      !$omp do schedule(runtime) private(kBottomFrazil, k, columnTempera
      !$omp                              oceanFreezingTemperature, poten
      !$omp                              newFrazilIceThickness, meltedFr
      do iCell=1,nCells

        underLandIce = .false.
        if ( associated(landIceMask) ) then
           underLandIce = (landIceMask(iCell) == 1)
        end if

        if (underLandIce .and. .not. config_frazil_under_land_ice) then
          ! skip this cell because we're not doing frazil under land ice
          cycle
        end if

        if (.not. underLandIce .and. .not. config_frazil_in_open_ocean) 
          ! skip this cell because we're not doing frazil in the open oc
          cycle
        end if

        ! find deepest level where frazil can be created
        kBottomFrazil=maxLevelCell(iCell)
        do k=maxLevelCell(iCell), 1, -1
          ! add the ssh so frazil can form below land ice, where the ssh
          if (-zMid(k,iCell) < -ssh(iCell) + config_frazil_maximum_depth
            kBottomFrazil=k
            exit
          endif
        enddo

        ! find minimum temperature between 1:kBottomFrazil
        columnTemperatureMin = 1.0e30_RKIND
        do k=1,kBottomFrazil
          if ( activeTracers(indexTemperature,k,iCell) < columnTemperatu
             columnTemperatureMin = activeTracers(indexTemperature,k,iCe
          end if
        enddo

        ! test min temperature agains max freezing temperature to see if
        if (columnTemperatureMin > config_frazil_maximum_freezing_temper

        ! initialize the sum of new frazil ice created
        sumNewFrazilIceThickness = 0.0_RKIND
        sumNewThicknessWeightedSaltContent = 0.0_RKIND

        ! loop from maximum depth of frazil creation to surface
        do k = kBottomFrazil, 1, -1

          ! get freezing temperature
          oceanFreezingTemperature = ocn_freezing_temperature(salinity=a
                                                              pressure=p
                                                              inLandIceC

          potential = layerThickness(k,iCell) * config_specific_heat_sea
                    * rho_sw * (activeTracers(indexTemperature,k,iCell) 

          freezingEnergy = max(0.0_RKIND, -potential)
          meltingEnergy = max(0.0_RKIND, potential)

          if (freezingEnergy > 0) then

            ! get frazil salinity
            if (underLandIce) then
              frazilSalinity = config_frazil_land_ice_reference_salinity
            else
              frazilSalinity = config_frazil_sea_ice_reference_salinity
            end if
            frazilSalinity = min( frazilSalinity, activeTracers(indexSal

            ! new frazil ice formation measured in meters
            newFrazilIceThickness = freezingEnergy / (config_frazil_heat

            ! limit the frazil formed appropriately
            newFrazilIceThickness = min(newFrazilIceThickness, layerThic


            ! Determine new salt in frazil
            newThicknessWeightedSaltContent = newFrazilIceThickness * fr

            ! compute tendency to thickness, temperature and salinity
            ! layerTendency is scaled so that mass of ice created == mas

            ! layer thickness decreased due to creation of frazil
            ! note: -- this has to be density (not rho_sw) to keep buoya
            frazilLayerThicknessTendency(k,iCell) = - newFrazilIceThickn

            ! salt is extracted with the frazil
            frazilSalinityTendency(k,iCell) = - newThicknessWeightedSalt

            ! ocean fluid temperature is warmed due to creation of frazi
            frazilTemperatureTendency(k,iCell) =  + ( newFrazilIceThickn
                                               * config_frazil_ice_densi

            ! keep track of sum of frazil ice
            sumNewFrazilIceThickness = sumNewFrazilIceThickness + newFra
            sumNewThicknessWeightedSaltContent = sumNewThicknessWeighted

          else

            ! ocean water is warm enough to melt frazil

            ! test to see if there is frazil to be melted
            if (sumNewFrazilIceThickness > 0.0_RKIND) then

              ! Frazil melting
              meltedFrazilIceThickness = meltingEnergy / (config_frazil_

              ! limit melting by what there is to melt
              meltedFrazilIceThickness = min(meltedFrazilIceThickness, s

              ! limit melting by fraction of layer thickness
              meltedFrazilIceThickness = min(meltedFrazilIceThickness, l
                                       * config_frazil_fractional_thickn

              ! assign some salt to the melted ice
              meltedThicknessWeightedSaltContent = meltedFrazilIceThickn
                                                 * ( sumNewThicknessWeig

              ! compute tendency to thickness, temperature and salinity

              ! layer thickness increases due to melting of frazil
              ! note -- scaling by local ocean density to mimimize surfa
              frazilLayerThicknessTendency(k,iCell) = + meltedFrazilIceT
                                                    / density(k,iCell) /

              ! salt is released into ocean with the melting frazil
              frazilSalinityTendency(k,iCell) = + meltedThicknessWeighte

              ! ocean fluid temperature is cooled due to melting of fraz
              frazilTemperatureTendency(k,iCell) = - ( meltedFrazilIceTh
                                                 * config_frazil_ice_den
                                                 / dt

              ! keep track of new frazil ice
              sumNewThicknessWeightedSaltContent = sumNewThicknessWeight
              sumNewFrazilIceThickness = sumNewFrazilIceThickness - melt

            endif  ! if (sumNewFrazilIceThickness > 0.0_RKIND)

          endif  ! if (freezingEnergy < 0)

        enddo   ! do k=kBottom,1-1

        ! accumulate frazil mass to column total
        ! note: the accumulatedFrazilIceMass (at both time levels) is re
        accumulatedFrazilIceMassNew(iCell) = accumulatedFrazilIceMassOld
                                           * config_frazil_ice_density
        accumulatedFrazilIceSalinityNew(iCell) = accumulatedFrazilIceSal

        if ( underLandIce ) then
           ! accumulate frazil formed under land ice in case we're not c
           ! for freshwater budgets
           accumulatedLandIceFrazilMassNew(iCell) = accumulatedLandIceFr
                                                  + sumNewFrazilIceThick
        end if

      enddo   ! do iCell = 1, nCells
      !$omp end do

      if ( config_frazil_use_surface_pressure ) then
        !$omp do schedule(runtime)
        do iCell = 1, nCells
           frazilSurfacePressure(iCell) = accumulatedFrazilIceMassNew(iC
        end do
        !$omp end do
      end if

      call mpas_timer_stop("frazil")

   end subroutine ocn_frazil_forcing_build_arrays!}}}

!***********************************************************************
!
!  routine ocn_frazil_forcing_init
!
!> \brief   Initializes ocean frazil ice module.
!> \author  Todd Ringler
!> \date    10/19/2015
!> \details
!>  This routine initializes the ocean frazil ice module and variables..
!
!-----------------------------------------------------------------------

   subroutine ocn_frazil_forcing_init(err)!{{{

      integer, intent(out) :: err !< Output: error flag
      logical, pointer :: config_use_frazil_ice_formation

      err = 0

      call mpas_pool_get_config(ocnConfigs, 'config_use_frazil_ice_forma

      frazilFormationOn = .false.

      if(config_use_frazil_ice_formation) then
        frazilFormationOn = .true.
      end if

   end subroutine ocn_frazil_forcing_init!}}}

!***********************************************************************

end module ocn_frazil_forcing

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
