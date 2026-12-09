! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.io/license.ht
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
   use mpas_log, only : mpas_log_write
   use mpas_pool_routines
   use mpas_timekeeping
   use mpas_timer
   use ocn_constants
   use ocn_config
   use ocn_mesh
   use ocn_diagnostics_variables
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
             ocn_frazil_forcing_build_ecosys_arrays, &
             ocn_frazil_forcing_tracers, &
             ocn_frazil_forcing_layer_thickness, &
             ocn_frazil_forcing_init

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   logical :: frazilFormationOn
   integer :: usePorosity   ! 1 when computing internal frazil salinity 
                            ! 0 when using ice_ref_salinity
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
                 ecosysFrazilForcingPool, err)!{{{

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
      type (mpas_pool_type), intent(in) :: meshPool !< Input/Output: mes
      type (mpas_pool_type), intent(inout) :: tracersPool !< Input/Outpu
      type (mpas_pool_type), intent(inout) :: forcingPool  !< Input/Outp
      type (mpas_pool_type), intent(inout) :: ecosysFrazilForcingPool !<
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
      elseif (trim(groupName) == 'ecosysTracers' .and. config_use_ecosys
         call ocn_frazil_forcing_ecosys_tracers(meshPool, tracersPool, f
                 ecosysFrazilForcingPool, err)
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

   subroutine ocn_frazil_forcing_layer_thickness(forcingPool, layerThick

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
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
      real (kind=RKIND), dimension(:,:), pointer :: frazilLayerThickness

      err = 0

      if ( .not. frazilFormationOn ) return

      call mpas_timer_start("frazil thickness tendency")

      call mpas_pool_get_array(forcingPool, 'frazilLayerThicknessTendenc

      ! frazil fields are needed only over 0 and 1 halos
      nCells = nCellsHalo( 1 )

      ! Build surface fluxes at cell centers
#ifdef MPAS_OPENACC
      !$acc enter data copyin(frazilLayerThicknessTendency)

      !$acc parallel loop &
      !$acc     present(layerThicknessTend, minLevelCell, maxLevelCell, 
      !$acc     private(k)
#else
      !$omp parallel
      !$omp do schedule(runtime) private(k)
#endif
      do iCell = 1, nCells
        do k = minLevelCell(iCell), maxLevelCell(iCell)
          layerThicknessTend(k,iCell) = layerThicknessTend(k,iCell) + fr
        end do
      end do
#ifndef MPAS_OPENACC
      !$omp end do
      !$omp end parallel
#endif

#ifdef MPAS_OPENACC
      !$acc exit data delete(frazilLayerThicknessTendency)
#endif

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
      integer, pointer :: indexTemperaturePtr
      integer, pointer :: indexSalinityPtr
      integer :: indexTemperature
      integer :: indexSalinity
      integer, pointer, dimension(:) :: nCellsArray
      integer, pointer, dimension(:) :: minLevelCell, maxLevelCell

      real (kind=RKIND), dimension(:,:), pointer :: frazilTemperatureTen
      real (kind=RKIND), dimension(:,:), pointer :: frazilSalinityTenden

      err = 0

      if ( .not. frazilFormationOn ) return

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_dimension(tracersPool, 'index_temperature', &
                                                 indexTemperaturePtr)
      call mpas_pool_get_dimension(tracersPool, 'index_salinity', &
                                                 indexSalinityPtr)
      indexTemperature = indexTemperaturePtr
      indexSalinity    = indexSalinityPtr

      call mpas_pool_get_array(meshPool, 'minLevelCell', minLevelCell)
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_array(forcingPool, 'frazilTemperatureTendency',
      call mpas_pool_get_array(forcingPool, 'frazilSalinityTendency', fr

      ! frazil fields are needed only over 0 and 1 halos
      nCells = nCellsArray( 2 )

      ! add to surface fluxes at cell centers
      !$omp parallel
      !$omp do schedule(runtime) private(k)
      do iCell = 1, nCells
        do k = minLevelCell(iCell), maxLevelCell(iCell)
          activeTracersTend(indexTemperature,k,iCell) = activeTracersTen
                                                      + frazilTemperatur
          activeTracersTend(indexSalinity,k,iCell) = activeTracersTend(i
        end do
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_frazil_forcing_active_tracers!}}}

!***********************************************************************
!
!  routine ocn_frazil_forcing_ecosys_tracers
!
!> \brief   Adds the ecosys tracers forcing due to frazil
!> \author  Nicole Jeffery
!> \date    28 November 2024
!> \details
!>  This routine adds the ecosys tracers forcing due to frazil
!>  from which tracer tendencies are computed later.
!
!-----------------------------------------------------------------------

   subroutine ocn_frazil_forcing_ecosys_tracers(meshPool, tracersPool, f
                 ecosysFrazilForcingPool, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------
      type (mpas_pool_type), intent(in) :: meshPool !< Input: mesh infor
      type (mpas_pool_type), intent(inout) :: tracersPool !< Input: trac
      type (mpas_pool_type), intent(inout) :: forcingPool !< Input: Forc
      type (mpas_pool_type), intent(inout) :: ecosysFrazilForcingPool !<

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: ecosysTracer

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

      integer :: iCell, k, nCells, nTracersEcosys, iTracer
      integer, pointer, dimension(:) :: nCellsArray
      integer, pointer, dimension(:) :: minLevelCell, maxLevelCell

      real (kind=RKIND), dimension(:,:,:), pointer :: frazilEcosysTracer

      err = 0

      if ( .not. frazilFormationOn ) return

      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_array(meshPool, 'minLevelCell', minLevelCell)
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)
      call mpas_pool_get_array(ecosysFrazilForcingPool, 'frazilEcosysTra

      ! frazil fields are needed only over 0 and 1 halos
      nCells = nCellsArray( 2 )
      nTracersEcosys = size(frazilEcosysTracersTendency, dim=1)

      ! add to surface fluxes at cell centers
      !$omp parallel
      !$omp do schedule(runtime) private(k,iTracer)
      do iCell = 1, nCells
         do k = minLevelCell(iCell), maxLevelCell(iCell)
            do iTracer = 1, nTracersEcosys
               ecosysTracersTend(iTracer,k,iCell) = ecosysTracersTend(iT
                  + frazilEcosysTracersTendency(iTracer,k,iCell)
            end do
        end do
      end do
      !$omp end do
      !$omp end parallel

   end subroutine ocn_frazil_forcing_ecosys_tracers!}}}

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
      real (kind=RKIND), dimension(:), pointer :: lowSalinityFrazilIce
      integer, dimension(:), pointer :: landIceMask, landIceFloatingMask

      integer :: iCell, k, nCells
      integer, dimension(:), pointer :: nCellsArray
      integer, pointer :: nVertLevels
      real (kind=RKIND) :: dt, columnTemperatureMin

      type (MPAS_timeInterval_type) :: timeStep

      real (kind=RKIND) :: newFrazilIceThickness, newThicknessWeightedSa
      real (kind=RKIND) :: sumNewFrazilIceThickness, sumNewThicknessWeig
      real (kind=RKIND) :: meltedFrazilIceThickness, meltedThicknessWeig
      real (kind=RKIND) :: sumNewFrazilEnergy, newFrazilEnergy, meltedFr
      real (kind=RKIND) :: oceanFreezingTemperature, frazilSalinity

      real (kind=RKIND), pointer, dimension(:)     :: accumulatedFrazilI
      real (kind=RKIND), pointer, dimension(:)     :: accumulatedFrazilI
      real (kind=RKIND), pointer, dimension(:)     :: accumulatedFrazilI
      real (kind=RKIND), pointer, dimension(:)     :: accumulatedFrazilI
      real (kind=RKIND), pointer, dimension(:)     :: accumulatedFrazilI
      real (kind=RKIND), pointer, dimension(:)     :: accumulatedFrazilI
      real (kind=RKIND), pointer, dimension(:)     :: accumulatedLandIce
      real (kind=RKIND), pointer, dimension(:)     :: accumulatedLandIce
      real (kind=RKIND), pointer, dimension(:)     :: accumulatedLandIce
      real (kind=RKIND), pointer, dimension(:)     :: accumulatedLandIce
      real (kind=RKIND), pointer, dimension(:)     :: frazilIceFreshwate
      real (kind=RKIND), pointer, dimension(:)     :: ssh
      real (kind=RKIND), pointer, dimension(:,:)   :: layerThickness
      real (kind=RKIND), pointer, dimension(:,:,:) :: activeTracers

      integer, dimension(:), pointer :: minLevelCell, maxLevelCell
      integer, pointer :: indexTemperaturePtr !< index in tracers array 
      integer, pointer :: indexSalinityPtr !< index in tracers array for
      integer :: indexTemperature !< index in tracers array for temperat
      integer :: indexSalinity !< index in tracers array for salinity
      integer :: kBottomFrazil ! k index where testing for frazil begins

      logical :: underFloatingLandIce, underLandIce ! indicates if we ar

      real (kind=RKIND) :: potential  ! scalar holding freezing/melt pot
      real (kind=RKIND) :: freezingEnergy  ! energy available for freezi
      real (kind=RKIND) :: meltingEnergy ! energy available for melting,
      real (kind=RKIND) :: meltedFraction ! fraction of frazil melted in

      ! if frazil is not enabled, return
      if(.not. frazilFormationOn) return

      call mpas_timer_start("frazil")

      ! get pool pointers
      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

      ! get dimensions
      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(tracersPool, 'index_temperature', &
                                                 indexTemperaturePtr)
      call mpas_pool_get_dimension(tracersPool, 'index_salinity', &
                                                 indexSalinityPtr)
      indexTemperature = indexTemperaturePtr
      indexSalinity    = indexSalinityPtr

      ! get mesh information
      call mpas_pool_get_array(meshPool, 'minLevelCell', minLevelCell)
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)

      ! get arrays
      ! note: state information is used to produce tendencies, so always
      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      call mpas_pool_get_array(statePool, 'accumulatedFrazilIceMass', ac
      call mpas_pool_get_array(statePool, 'accumulatedFrazilIceEnergy', 
      call mpas_pool_get_array(statePool, 'accumulatedFrazilIceEnergy', 
      call mpas_pool_get_array(statePool, 'accumulatedFrazilIceMass', ac
      call mpas_pool_get_array(statePool, 'accumulatedFrazilIceSalinity'
      call mpas_pool_get_array(statePool, 'accumulatedFrazilIceSalinity'
      call mpas_pool_get_array(statePool, 'accumulatedLandIceFrazilMass'
      call mpas_pool_get_array(statePool, 'accumulatedLandIceFrazilMass'
      call mpas_pool_get_array(statePool, 'accumulatedLandIceFrazilEnerg
      call mpas_pool_get_array(statePool, 'accumulatedLandIceFrazilEnerg
      call mpas_pool_get_array(statePool, 'ssh', ssh, 1)
      call mpas_pool_get_array(tracersPool, 'activeTracers', activeTrace
      call mpas_pool_get_array(forcingPool, 'frazilTemperatureTendency',
      call mpas_pool_get_array(forcingPool, 'frazilSalinityTendency', fr
      call mpas_pool_get_array(forcingPool, 'frazilLayerThicknessTendenc
      call mpas_pool_get_array(forcingPool, 'frazilSurfacePressure', fra
      call mpas_pool_get_array(forcingPool, 'lowSalinityFrazilIce', lowS
      call mpas_pool_get_array(forcingPool, 'landIceMask', landIceMask)
      call mpas_pool_get_array(forcingPool, 'landIceFloatingMask', landI
      call mpas_pool_get_array(forcingPool, 'frazilIceFreshwaterFlux', f

      ! get time step in units of seconds
      timeStep = mpas_get_clock_timestep(domain % clock, ierr=err)
      call mpas_get_timeInterval(timeStep, dt=dt)

      ! initialize frazil tendency fields
      frazilTemperatureTendency = 0.0_RKIND
      frazilSalinityTendency = 0.0_RKIND
      frazilLayerThicknessTendency = 0.0_RKIND

      ! initialize frazil salinity conservation field
      lowSalinityFrazilIce = 0.0_RKIND

      ! frazil fields are needed only over 0 and 1 halos
      nCells = nCellsArray( 2 )

      ! loop over all columns
      !$omp parallel
      !$omp do schedule(runtime) &
      !$omp private(underFloatingLandIce, underLandIce, kBottomFrazil, c
      !$omp         sumNewThicknessWeightedSaltContent, oceanFreezingTem
      !$omp         freezingEnergy, meltingEnergy, frazilSalinity, newFr
      !$omp         newThicknessWeightedSaltContent, meltedFrazilIceThic
      !$omp         meltedThicknessWeightedSaltContent, newFrazilEnergy,
      !$omp         sumNewFrazilEnergy, meltedFraction)

      do iCell=1,nCells

        underLandIce = .false.
        if ( associated(landIceMask) ) then
           underLandIce = (landIceMask(iCell) == 1)
        end if

        underFloatingLandIce = .false.
        if ( associated(landIceFloatingMask) ) then
           underFloatingLandIce = (landIceFloatingMask(iCell) == 1)
        end if

        if (underFloatingLandIce .and. .not. config_frazil_under_land_ic
          ! skip this cell because we're not doing frazil under floating
          cycle
        end if

        if (.not. underLandIce .and. .not. config_frazil_in_open_ocean) 
          ! skip this cell because we're not doing frazil in the open oc
          cycle
        end if

        if (underLandIce .and. .not. underFloatingLandIce) then
          ! skip this cell because we're not doing frazil under grounded
          cycle
        end if

        ! find deepest level where frazil can be created
        kBottomFrazil=maxLevelCell(iCell)
        do k=maxLevelCell(iCell), minLevelCell(iCell), -1
         ! add the ssh so frazil can form below land ice, where the ssh 
          if (-zMid(k,iCell) < -ssh(iCell) + config_frazil_maximum_depth
            kBottomFrazil=k
            exit
          endif
        enddo

        ! find minimum temperature between 1:kBottomFrazil
        columnTemperatureMin = 1.0e30_RKIND
        do k=minLevelCell(iCell),kBottomFrazil
          if ( activeTracers(indexTemperature,k,iCell) < columnTemperatu
             columnTemperatureMin = activeTracers(indexTemperature,k,iCe
          end if
        enddo

        ! test min temperature agains max freezing temperature to see if
        if (columnTemperatureMin > config_frazil_maximum_freezing_temper

        ! initialize the sum of new frazil ice created
        sumNewFrazilIceThickness = 0.0_RKIND
        sumNewThicknessWeightedSaltContent = 0.0_RKIND
        sumNewFrazilEnergy = 0.0_RKIND

        ! loop from maximum depth of frazil creation to surface
        do k = kBottomFrazil, minLevelCell(iCell), -1

          ! get freezing temperature
          oceanFreezingTemperature = ocn_freezing_temperature(salinity=a
                                                              pressure=p
                                                              inLandIceC

          potential = layerThickness(k,iCell) * cp_sw &
                    * rho_sw * (activeTracers(indexTemperature,k,iCell) 

          freezingEnergy = max(0.0_RKIND, -potential)
          meltingEnergy = max(0.0_RKIND, potential)

          if (freezingEnergy > 0) then

            ! get frazil salinity
            if (underLandIce) then
              frazilSalinity = usePorosity * config_frazil_ice_porosity 
            else
              frazilSalinity = usePorosity * config_frazil_ice_porosity 
                 + ice_ref_salinity * (1 - usePorosity)
            end if
            frazilSalinity = min( frazilSalinity, activeTracers(indexSal

            ! new frazil ice formation measured in meters
            newFrazilIceThickness = freezingEnergy / (latent_heat_fusion
            ! limit the frazil formed appropriately
            newFrazilIceThickness = min(newFrazilIceThickness, layerThic

            ! Determine new salt in frazil
            newThicknessWeightedSaltContent = newFrazilIceThickness * fr
               * rho_fw * ppt_to_salt

            ! Determine new energy in frazil = latent + sensible heat
            if (config_include_sensible_heat_frazil) then
               newFrazilEnergy = newFrazilIceThickness * rho_fw * &
                  latent_heat_fusion_mks - rho_sw * cp_sw * &
                  oceanFreezingTemperature * newFrazilIceThickness * rho
            else
               newFrazilEnergy = newFrazilIceThickness * rho_fw * latent
            end if

            ! compute tendency to thickness, temperature and salinity
            ! layerTendency is scaled so that mass of ice created == mas

            ! layer thickness decreased due to creation of frazil
            ! note: -- this has to be density (not rho_sw) to keep buoya
            frazilLayerThicknessTendency(k,iCell) = - newFrazilIceThickn
            ! salt is extracted with the frazil
            frazilSalinityTendency(k,iCell) = - newThicknessWeightedSalt

            ! ocean fluid temperature is warmed due to creation of frazi
            frazilTemperatureTendency(k,iCell) =  newFrazilEnergy / cp_s

            ! keep track of sum of frazil ice
            sumNewFrazilIceThickness = sumNewFrazilIceThickness + newFra
            sumNewThicknessWeightedSaltContent = sumNewThicknessWeighted
            sumNewFrazilEnergy = sumNewFrazilEnergy + newFrazilEnergy
          else
            ! ocean water is warm enough to melt frazil

            ! test to see if there is frazil to be melted
            if (sumNewFrazilIceThickness > 0.0_RKIND) then

              ! Frazil melting
              meltedFrazilIceThickness = meltingEnergy / (latent_heat_fu

              ! limit melting by what there is to melt
              meltedFrazilIceThickness = min(meltedFrazilIceThickness, s

              ! limit melting by fraction of layer thickness
              meltedFrazilIceThickness = min(meltedFrazilIceThickness, l
                                       * config_frazil_fractional_thickn

              ! track fraction of total frazil melted
              meltedFraction = max(0.0_RKIND,min(1.0_RKIND,meltedFrazilI

              ! assign some salt to the melted ice
              meltedThicknessWeightedSaltContent = meltedFraction * sumN

              ! assign energy to the melted ice
              meltedFrazilEnergy = meltedFraction * sumNewFrazilEnergy

              ! compute tendency to thickness, temperature and salinity

              ! layer thickness increases due to melting of frazil
              ! note -- scaling by local ocean density to mimimize surfa
              frazilLayerThicknessTendency(k,iCell) = + meltedFrazilIceT
                                                    / density(k,iCell) /

              ! salt is released into ocean with the melting frazil
              frazilSalinityTendency(k,iCell) = + meltedThicknessWeighte

              frazilTemperatureTendency(k,iCell) = - meltedFrazilEnergy 

              ! keep track of new frazil ice
              sumNewThicknessWeightedSaltContent = max(0.0_RKIND,sumNewT
              sumNewFrazilIceThickness = max(0.0_RKIND,sumNewFrazilIceTh

              sumNewFrazilEnergy = max(0.0_RKIND,sumNewFrazilEnergy - me
            endif  ! if (sumNewFrazilIceThickness > 0.0_RKIND)

          endif  ! if (freezingEnergy < 0)

        enddo   ! do k=kBottom,minLevelCell,-1

        ! accumulate frazil mass to column total
        ! note: the accumulatedFrazilIceMass (at both time levels) is re
        accumulatedFrazilIceMassNew(iCell) = accumulatedFrazilIceMassOld
           * rho_fw

        !frazilIceEnergy > 0
        accumulatedFrazilIceEnergyNew(iCell) = accumulatedFrazilIceEnerg

        accumulatedFrazilIceSalinityNew(iCell) = accumulatedFrazilIceSal

        !NJ: Assume frazil salinity is the coupling salinity
        if ( underLandIce ) then
           ! frazilIceFreshwaterFlux forms part of the landIceFreshwater
           frazilIceFreshwaterFlux(iCell) = - (sumNewFrazilIceThickness 
           ! accumulate frazil formed under land ice in case we're not c
           ! for freshwater budgets
           accumulatedLandIceFrazilMassNew(iCell) = accumulatedLandIceFr
                                                  + sumNewFrazilIceThick
           accumulatedLandIceFrazilEnergyNew(iCell) = accumulatedLandIce
                                                  + sumNewFrazilEnergy
           ! There is no accumulatedLandIceFrazilSalinity because it is 
           frazilSalinity = 0.0_RKIND
        else
           frazilSalinity = ice_ref_salinity
        end if

        !Determine salt expelled in the upper layer if using fixed frazi
        !or always under land ice, where frazil salinity is assumed to b
        if (sumNewFrazilIceThickness > 0.0_RKIND .and. usePorosity .ge. 
            (config_expel_excess_frazil_salt .or. underLandIce)) then
           newThicknessWeightedSaltContent = sumNewFrazilIceThickness * 
              * rho_fw * ppt_to_salt
           if (newThicknessWeightedSaltContent > sumNewThicknessWeighted
            !Warning: salt conservation error. Track with lowSalinityFra
            lowSalinityFrazilIce(iCell) = newThicknessWeightedSaltConten
            accumulatedFrazilIceSalinityNew(iCell) = accumulatedFrazilIc
           else
            !salt expelled at the surface
            frazilSalinityTendency(minLevelCell(iCell),iCell) = frazilSa
                max(0.0_RKIND,(sumNewThicknessWeightedSaltContent -  new
            accumulatedFrazilIceSalinityNew(iCell) = accumulatedFrazilIc
           endif
         endif ! if frazil ice is formed
      enddo   ! do iCell = 1, nCells
      !$omp end do
      !$omp end parallel

      if ( config_frazil_use_surface_pressure ) then
        !$omp parallel
        !$omp do schedule(runtime)
        do iCell = 1, nCells
           frazilSurfacePressure(iCell) = accumulatedFrazilIceMassNew(iC
        end do
        !$omp end do
        !$omp end parallel
      end if

      call mpas_timer_stop("frazil")

   end subroutine ocn_frazil_forcing_build_arrays!}}}

!***********************************************************************
!
!  routine ocn_frazil_forcing_build_ecosys_arrays
!
!> \brief   computes a tracer tendences from frazil within the ocean
!> \author  Nicole Jeffery
!> \date    04/24/2025
!> \details
!>  This routine computes tracer tendencies for ecosys tracers due to fr
!>  Tendencies are retrieved by calling ocn_frazil_forcing_ecosys      
!>  This implementation currently releases the total ecosys concentratio
!>  internal frazil into the surface ocean layer because the sea ice mod
!>  the ecosys frazil flux from the ocean surface ecosys concentration a
!>  frazil mass flux.      
!-----------------------------------------------------------------------

   subroutine ocn_frazil_forcing_build_ecosys_arrays(domain, meshPool, f
                 ecosysFrazilForcingPool, err)!{{{

      !-----------------------------------------------------------------
      !
      ! input variables
      !
      !-----------------------------------------------------------------

      type (mpas_pool_type), pointer, intent(in) :: meshPool !< Input: M

      !-----------------------------------------------------------------
      !
      ! input/output variables
      !
      !-----------------------------------------------------------------
      type (domain_type), intent(inout) :: domain
      type (mpas_pool_type), pointer, intent(inout) :: statePool !< Inpu
      type (mpas_pool_type), pointer, intent(inout) :: forcingPool !< In
      type (mpas_pool_type), pointer, intent(inout) :: ecosysFrazilForci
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
      
      real (kind=RKIND), dimension(:,:,:), pointer :: frazilEcosysTracer
      integer, dimension(:), pointer :: landIceMask, landIceFloatingMask

      integer :: iCell, k, nCells, nTracersEcosys, n
      integer, dimension(:), pointer :: nCellsArray
      integer, pointer :: nVertLevels
      real (kind=RKIND) :: dt, columnTemperatureMin

      type (MPAS_timeInterval_type) :: timeStep

      real (kind=RKIND) :: newFrazilIceThickness
      real (kind=RKIND) :: sumNewFrazilIceThickness, newThicknessWeighte
      real (kind=RKIND) :: meltedFrazilIceThickness, meltedThicknessWeig
      real (kind=RKIND) :: oceanFreezingTemperature
      real (kind=RKIND) :: frazilEcosys ! ecosys concentration of frazil

      real (kind=RKIND), pointer, dimension(:)     :: ssh
      real (kind=RKIND), pointer, dimension(:,:)   :: layerThickness
      real (kind=RKIND), pointer, dimension(:,:,:) :: activeTracers
      real (kind=RKIND), pointer, dimension(:,:,:) :: ecosysTracers

      real (kind=RKIND), pointer, dimension(:,:)     :: accumulatedFrazi
      real (kind=RKIND), pointer, dimension(:,:)     :: accumulatedFrazi
      
      integer, dimension(:), pointer :: minLevelCell, maxLevelCell
      integer, pointer :: indexTemperaturePtr !< index in tracers array 
      integer, pointer :: indexSalinityPtr !< index in tracers array for
      integer :: indexTemperature !< index in tracers array for temperat
      integer :: indexSalinity !< index in tracers array for salinity
      integer :: kBottomFrazil ! k index where testing for frazil begins

      logical :: underFloatingLandIce, underLandIce ! indicates if we ar

      real (kind=RKIND) :: potential  ! scalar holding freezing/melt pot
      real (kind=RKIND) :: freezingEnergy  ! energy available for freezi
      real (kind=RKIND) :: meltingEnergy ! energy available for melting,

      real (kind=RKIND), allocatable, dimension(:) :: sumNewThicknessWei
      err = 0

      ! if frazil is not enabled, return
      if(.not. frazilFormationOn) return

      call mpas_timer_start("ecosys frazil source-sink")

      ! get pool pointers
      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

      ! get dimensions
      call mpas_pool_get_dimension(meshPool, 'nCellsArray', nCellsArray)
      call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevels)
      call mpas_pool_get_dimension(tracersPool, 'index_temperature', &
                                                 indexTemperaturePtr)
      call mpas_pool_get_dimension(tracersPool, 'index_salinity', &
                                                 indexSalinityPtr)
      indexTemperature = indexTemperaturePtr
      indexSalinity    = indexSalinityPtr

      ! get mesh information
      call mpas_pool_get_array(meshPool, 'minLevelCell', minLevelCell)
      call mpas_pool_get_array(meshPool, 'maxLevelCell', maxLevelCell)

      ! get arrays
      ! note: state information is used to produce tendencies, so always
      call mpas_pool_get_array(statePool, 'layerThickness', layerThickne
      ! Don't need this because it's always zero.  Frazil ecosys tracers
      !call mpas_pool_get_array(statePool, 'accumulatedFrazilIceEcosys',
      !call mpas_pool_get_array(statePool, 'accumulatedFrazilIceEcosys',
      call mpas_pool_get_array(statePool, 'ssh', ssh, 1)
      call mpas_pool_get_array(tracersPool, 'activeTracers', activeTrace
      call mpas_pool_get_array(tracersPool, 'ecosysTracers', ecosysTrace
      call mpas_pool_get_array(ecosysFrazilForcingPool, 'frazilEcosysTra
      call mpas_pool_get_array(forcingPool, 'landIceMask', landIceMask)
      call mpas_pool_get_array(forcingPool, 'landIceFloatingMask', landI

      ! get time step in units of seconds
      timeStep = mpas_get_clock_timestep(domain % clock, ierr=err)
      call mpas_get_timeInterval(timeStep, dt=dt)

      nTracersEcosys = size(ecosysTracers, dim=1)
      allocate (sumNewThicknessWeightedEcosysContent(nTracersEcosys))

      ! initialize frazil tendency fields
      frazilEcosysTracersTendency(:,:,:) = 0.0_RKIND

      ! frazil fields are needed only over 0 and 1 halos
      nCells = nCellsArray( 2 )

      ! loop over all columns
      !$omp parallel
      !$omp do schedule(runtime) &
      !$omp private(underFloatingLandIce, underLandIce, kBottomFrazil, c
      !$omp         sumNewThicknessWeightedEcosysContent, oceanFreezingT
      !$omp         freezingEnergy, meltingEnergy, frazilEcosys, newFraz
      !$omp         newThicknessWeightedEcosysContent, meltedFrazilIceTh
      !$omp         meltedThicknessWeightedEcosysContent, n)
      do iCell=1,nCells

        underLandIce = .false.
        if ( associated(landIceMask) ) then
           underLandIce = (landIceMask(iCell) == 1)
        end if

        underFloatingLandIce = .false.
        if ( associated(landIceFloatingMask) ) then
           underFloatingLandIce = (landIceFloatingMask(iCell) == 1)
        end if

        if (underFloatingLandIce .and. .not. config_frazil_under_land_ic
          ! skip this cell because we're not doing frazil under floating
          cycle
        end if

        if (.not. underLandIce .and. .not. config_frazil_in_open_ocean) 
          ! skip this cell because we're not doing frazil in the open oc
          cycle
        end if

        if (underLandIce .and. .not. underFloatingLandIce) then
          ! skip this cell because we're not doing frazil under grounded
          cycle
        end if

        ! find deepest level where frazil can be created
        kBottomFrazil=maxLevelCell(iCell)
        do k=maxLevelCell(iCell), minLevelCell(iCell), -1
          ! add the ssh so frazil can form below land ice, where the ssh
          if (-zMid(k,iCell) < -ssh(iCell) + config_frazil_maximum_depth
            kBottomFrazil=k
            exit
          endif
        enddo

        ! find minimum temperature between 1:kBottomFrazil
        columnTemperatureMin = 1.0e30_RKIND
        do k=minLevelCell(iCell),kBottomFrazil
          if ( activeTracers(indexTemperature,k,iCell) < columnTemperatu
             columnTemperatureMin = activeTracers(indexTemperature,k,iCe
          end if
        enddo

        ! test min temperature agains max freezing temperature to see if
        if (columnTemperatureMin > config_frazil_maximum_freezing_temper


        ! initialize the sum of new frazil ice created
        sumNewFrazilIceThickness = 0.0_RKIND
        sumNewThicknessWeightedEcosysContent(:) = 0.0_RKIND

        ! loop from maximum depth of frazil creation to surface
        do k = kBottomFrazil, minLevelCell(iCell), -1

          ! get freezing temperature
          oceanFreezingTemperature = ocn_freezing_temperature(salinity=a
                                                              pressure=p
                                                              inLandIceC

          potential = layerThickness(k,iCell) * cp_sw &
                    * rho_sw * (activeTracers(indexTemperature,k,iCell) 

          freezingEnergy = max(0.0_RKIND, -potential)
          meltingEnergy = max(0.0_RKIND, potential)

          if (freezingEnergy > 0) then

             ! new frazil ice formation measured in meters
             newFrazilIceThickness = freezingEnergy / (latent_heat_fusio

             ! limit the frazil formed appropriately
             newFrazilIceThickness = min(newFrazilIceThickness, layerThi

             ! keep track of sum of frazil ice
             sumNewFrazilIceThickness = sumNewFrazilIceThickness + newFr

             do n = 1, nTracersEcosys
                frazilEcosys = (config_frazil_ice_porosity*usePorosity +
                ! needs to be an array
                newThicknessWeightedEcosysContent = newFrazilIceThicknes

                ! bgc is extracted with the frazil
                ! forcingPool
                frazilEcosysTracersTendency(n,k,iCell) =  -newThicknessW

                sumNewThicknessWeightedEcosysContent(n) = sumNewThicknes
                    newThicknessWeightedEcosysContent
             end do

          else
            ! ocean water is warm enough to melt frazil

            ! test to see if there is frazil to be melted
            if (sumNewFrazilIceThickness > 0.0_RKIND) then

               ! Frazil melting
               meltedFrazilIceThickness = meltingEnergy / (latent_heat_f

               ! limit melting by what there is to melt
               meltedFrazilIceThickness = min(meltedFrazilIceThickness, 

               ! limit melting by fraction of layer thickness
               meltedFrazilIceThickness = min(meltedFrazilIceThickness, 
                                       * config_frazil_fractional_thickn

               do n = 1, nTracersEcosys

                  ! assign some ecosys tracer to the melted ice
                  meltedThicknessWeightedEcosysContent = meltedFrazilIce
                                                 * ( sumNewThicknessWeig

                  ! ecosys tracer is released into ocean with the meltin
                  frazilEcosysTracersTendency(n,k,iCell) = + meltedThick

                  ! keep track of new frazil ice
                  sumNewThicknessWeightedEcosysContent(n) = max(0.0_RKIN
              end do
              sumNewFrazilIceThickness = max(0.0_RKIND,sumNewFrazilIceTh

            endif  ! if (sumNewFrazilIceThickness > 0.0_RKIND)

          endif  ! if (freezingEnergy < 0)

        enddo                    ! do k=kBottom,minLevelCell,-1
       
        if (sumNewFrazilIceThickness > 0.0_RKIND) then
            do n = 1, nTracersEcosys
               !NJ: Sea ice computes it's own frazil ecosys concentratio
               !For now, expel all ecosys at the surface
               newThicknessWeightedEcosysContent = 0.0_RKIND

               frazilEcosysTracersTendency(n,minLevelCell(iCell),iCell) 
                  frazilEcosysTracersTendency(n,minLevelCell(iCell),iCel
                  max(0.0_RKIND,(sumNewThicknessWeightedEcosysContent(n)
            end do
         endif ! if frazil ice is formed
      enddo   ! do iCell = 1, nCells
      !$omp end do
      !$omp end parallel

      deallocate (sumNewThicknessWeightedEcosysContent)
      call mpas_timer_stop("ecosys frazil source-sink")

   end subroutine ocn_frazil_forcing_build_ecosys_arrays!}}}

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

      err = 0

      if (config_use_frazil_ice_porosity .and. &
          trim(config_land_ice_flux_mode) /= 'off' .and. &
          trim(config_land_ice_flux_mode) /= 'pressure_only') then
         call mpas_log_write('config_use_frazil_ice_porosity cannot be e
                             'config_land_ice_flux_mode = ' // trim(conf
                             MPAS_LOG_CRIT)
      end if

      frazilFormationOn = .false.

      if(config_use_frazil_ice_formation) then
        frazilFormationOn = .true.
      end if

      usePorosity = 0
      if(config_use_frazil_ice_porosity) usePorosity = 1

   end subroutine ocn_frazil_forcing_init!}}}

!***********************************************************************

end module ocn_frazil_forcing

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! vim: foldmethod=marker
