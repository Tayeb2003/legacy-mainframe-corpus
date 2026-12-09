!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_prescribed
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 7th November 2018
!> \details
!>
!
!-----------------------------------------------------------------------

module seaice_prescribed

  use mpas_derived_types
  use mpas_pool_routines
  use mpas_forcing
  use seaice_forcing, only: seaiceForcingGroups

  implicit none

  private
  save

  public :: &
       seaice_init_prescribed_ice, &
       seaice_run_prescribed_ice

contains

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_init_prescribed_ice
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 7th November 2018
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_init_prescribed_ice(domain)

    type (domain_type), intent(inout) :: &
         domain !< Input/Output:

    logical, pointer :: &
         config_use_prescribed_ice, &
         config_use_prescribed_ice_forcing, &
         config_use_dynamics, &
         config_use_column_itd_thermodynamics, &
         config_do_restart

    character(len=strKIND) :: &
         forcingIntervalMonthly, &
         forcingReferenceTimeMonthly

    call mpas_pool_get_config(domain % configs, "config_use_prescribed_i
    if (config_use_prescribed_ice) then

       ! check for compatable options
       call mpas_pool_get_config(domain % configs, "config_use_dynamics"
       if (config_use_dynamics) then
          call mpas_log_write("Prescribed ice mode: Dynamics must be off
       endif

       call mpas_pool_get_config(domain % configs, "config_use_column_it
       if (config_use_column_itd_thermodynamics) then
          call mpas_log_write("Prescribed ice mode: ITD thermodynamics m
       endif

       call mpas_pool_get_config(domain % configs, "config_use_prescribe
       if (config_use_prescribed_ice_forcing) then

          call MPAS_pool_get_config(domain % configs, "config_do_restart

          ! create the monthly forcing group
          call MPAS_forcing_init_group(&
               seaiceForcingGroups, &
               "seaice_prescribed_ice_coverage", &
               domain, &
               '0000-01-01_00:00:00', &
               '0000-01-01_00:00:00', &
               '0001-00-00_00:00:00', &
               config_do_restart)

          forcingIntervalMonthly = "00-01-00_00:00:00"
          forcingReferenceTimeMonthly = "0001-01-15_00:00:00"

          call MPAS_forcing_init_field(&
               domain % streamManager, &
               seaiceForcingGroups, &
               "seaice_prescribed_ice_coverage", &
               "iceCoverage", &
               "prescribedIceForcing", &
               "prescribed_ice", &
               "iceCoverage", &
               "linear", &
               forcingReferenceTimeMonthly, &
               forcingIntervalMonthly)

          call MPAS_forcing_init_field_data(&
               seaiceForcingGroups, &
               "seaice_prescribed_ice_coverage", &
               domain % streamManager, &
               config_do_restart, &
               .false.)

       endif ! config_use_prescribed_ice_forcing

    endif ! config_use_prescribed_ice

  end subroutine seaice_init_prescribed_ice

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_run_prescribed_ice
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 7th November 2018
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_run_prescribed_ice(domain)

    use seaice_constants, only: &
         seaicePuny

    use icepack_intfc, only: &
         icepack_enthalpy_snow, &
         icepack_salinity_profile

    use seaice_icepack, only: &
         seaice_icepack_enthalpy_ice, &
         seaice_icepack_reinitialize_fluxes, &
         seaice_icepack_aggregate

    type (domain_type), intent(inout) :: &
         domain !< Input/Output:

    logical, pointer :: &
         config_use_prescribed_ice, &
         config_use_prescribed_ice_forcing

    character(len=strKIND), pointer :: &
         config_column_physics_type, &
         config_thermodynamics_type

    type(block_type), pointer :: &
         blockPtr

    type(mpas_pool_type), pointer :: &
         prescribedIcePool, &
         tracersPool, &
         initialPool, &
         oceanCouplingPool, &
         meshPool, &
         velocitySolverPool

    real(kind=RKIND), dimension(:), pointer :: &
         iceCoverage, &
         categoryThicknessLimits, &
         seaFreezingTemperature, &
         latCell, &
         freezingMeltingPotential, &
         uVelocity, &
         vVelocity, &
         oceanStressCellU, &
         oceanStressCellV

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         iceAreaCategory, &
         iceVolumeCategory, &
         snowVolumeCategory, &
         surfaceTemperature, &
         iceEnthalpy, &
         iceSalinity, &
         snowEnthalpy

    real(kind=RKIND) :: &
         iceThickness, &
         snowThickness, &
         depth, &
         iceTemperature, &
         temperatureGradient

    real(kind=RKIND), pointer :: &
         config_dt

    integer, pointer :: &
         nCells, &
         nCategories, &
         nIceLayers, &
         nSnowLayers

    integer :: &
         iCell, &
         iCategory, &
         iIceLayer, &
         iSnowLayer

    call MPAS_pool_get_config(domain % configs, "config_column_physics_t
    call mpas_pool_get_config(domain % configs, "config_use_prescribed_i
    call mpas_pool_get_config(domain % configs, "config_thermodynamics_t

    if (config_use_prescribed_ice) then

       ! get ice coverage
       call mpas_pool_get_config(domain % configs, "config_use_prescribe
       if (config_use_prescribed_ice_forcing) then

          call mpas_pool_get_config(domain % configs, 'config_dt', confi

          call MPAS_forcing_get_forcing(&
               seaiceForcingGroups, &
               "seaice_prescribed_ice_coverage", &
               domain % streamManager, &
               config_dt)

       endif ! config_use_prescribed_ice_forcing

       blockPtr => domain % blocklist
       do while (associated(blockPtr))

          call mpas_pool_get_subpool(blockPtr % structs, "prescribed_ice
          call mpas_pool_get_subpool(blockPtr % structs, "tracers", trac
          call mpas_pool_get_subpool(blockPtr % structs, "initial", init
          call mpas_pool_get_subpool(blockPtr % structs, "ocean_coupling
          call mpas_pool_get_subpool(blockPtr % structs, "mesh", meshPoo

          call mpas_pool_get_array(prescribedIcePool, "iceCoverage", ice

          call mpas_pool_get_array(tracersPool, "iceAreaCategory", iceAr
          call mpas_pool_get_array(tracersPool, "iceVolumeCategory", ice
          call mpas_pool_get_array(tracersPool, "snowVolumeCategory", sn
          call mpas_pool_get_array(tracersPool, "surfaceTemperature", su
          call mpas_pool_get_array(tracersPool, "iceEnthalpy", iceEnthal
          call mpas_pool_get_array(tracersPool, "iceSalinity", iceSalini
          call mpas_pool_get_array(tracersPool, "snowEnthalpy", snowEnth

          call mpas_pool_get_array(initialPool, "categoryThicknessLimits

          call mpas_pool_get_array(oceanCouplingPool, "seaFreezingTemper

          call mpas_pool_get_array(meshPool, "latCell", latCell)

          call mpas_pool_get_dimension(blockPtr % dimensions, "nCells", 
          call mpas_pool_get_dimension(blockPtr % dimensions, "nCategori
          call mpas_pool_get_dimension(blockPtr % dimensions, "nIceLayer
          call mpas_pool_get_dimension(blockPtr % dimensions, "nSnowLaye

          do iCell = 1, nCells

             ! limit ice coverage
             if (iceCoverage(iCell) < 1e-4_RKIND) iceCoverage(iCell) = 0
             if (iceCoverage(iCell) > 1.0_RKIND)  iceCoverage(iCell) = 1

             if (iceCoverage(iCell) >= 1e-4_RKIND) then

                ! set thickness based on hemisphere
                if (latCell(iCell) >= 0.0) then
                   iceThickness = 2.0_RKIND
                else if (latCell(iCell) < 0.0) then
                   iceThickness = 1.0_RKIND
                endif

                ! loop over categories
                do iCategory = 1, nCategories

                   ! find relevant thickness category
                   if (iceThickness >= categoryThicknessLimits(iCategory
                       iceThickness <  categoryThicknessLimits(iCategory

                      if (iceAreaCategory(1,iCategory,iCell) > 0.0_RKIND
                         snowThickness = snowVolumeCategory(1,iCategory,
                      else
                         snowThickness = 0.0_RKIND
                      endif ! prognostic ice present

                      ! reset ice state
                      iceAreaCategory(1,iCategory,iCell)    = iceCoverag
                      iceVolumeCategory(1,iCategory,iCell)  = iceThickne
                      snowVolumeCategory(1,iCategory,iCell) = snowThickn

                      ! set thermodynamic tracers
                      if (abs(iceEnthalpy(1,iCategory,iCell)) < seaicePu

                         if (iceAreaCategory(1,iCategory,iCell) < seaice
                            surfaceTemperature(1,iCategory,iCell) = seaF
                         endif

                         temperatureGradient = seaFreezingTemperature(iC

!                         if (trim(config_column_physics_type) == "icepa

                            ! ice quantities
                            do iIceLayer = 1, nIceLayers

                               depth = (real(iIceLayer,kind=RKIND) - 0.5
                               iceTemperature = surfaceTemperature(1,iCa
                               iceSalinity(iIceLayer,iCategory,iCell) = 
                               iceEnthalpy(iIceLayer,iCategory,iCell) = 

                            enddo ! iIceLayer

                            ! snow quantities
                            do iSnowLayer = 1, nSnowLayers
                               snowEnthalpy(iSnowLayer,iCategory,iCell) 
                            enddo ! iSnowLayer

!                         endif ! config_column_physics_type

                      endif

                   else

                      surfaceTemperature(1,iCategory,iCell) = seaFreezin
                      iceAreaCategory(1,iCategory,iCell)    = 0.0_RKIND
                      iceVolumeCategory(1,iCategory,iCell)  = 0.0_RKIND
                      snowVolumeCategory(1,iCategory,iCell) = 0.0_RKIND
                      iceSalinity(:,iCategory,iCell)        = 0.0_RKIND
                      iceEnthalpy(:,iCategory,iCell)        = 0.0_RKIND
                      snowEnthalpy(:,iCategory,iCell)       = 0.0_RKIND

                   endif ! in category

                enddo ! iCategory

             else

                ! low ice coverage
                surfaceTemperature(1,:,iCell) = seaFreezingTemperature(i
                iceAreaCategory(1,:,iCell)    = 0.0_RKIND
                iceVolumeCategory(1,:,iCell)  = 0.0_RKIND
                snowVolumeCategory(1,:,iCell) = 0.0_RKIND
                iceSalinity(:,:,iCell)        = 0.0_RKIND
                iceEnthalpy(:,:,iCell)        = 0.0_RKIND
                snowEnthalpy(:,:,iCell)       = 0.0_RKIND

             endif ! ice coverage

          enddo ! iCell

          blockPtr => blockPtr % next
       enddo

       ! aggregate tracers
!       if (trim(config_column_physics_type) == "icepack") then
          call seaice_icepack_aggregate(domain)
!       endif ! config_column_physics_type

       ! set non-computed fluxes, ice velocities, ice-ocn stresses to ze
       blockPtr => domain % blocklist
       do while (associated(blockPtr))

          call mpas_pool_get_subpool(blockPtr % structs, "velocity_solve
          call mpas_pool_get_subpool(blockPtr % structs, "ocean_coupling

          call mpas_pool_get_array(oceanCouplingPool, "freezingMeltingPo
          call mpas_pool_get_array(velocitySolverPool, "uVelocity", uVel
          call mpas_pool_get_array(velocitySolverPool, "vVelocity", vVel
          call mpas_pool_get_array(velocitySolverPool, "oceanStressCellU
          call mpas_pool_get_array(velocitySolverPool, "oceanStressCellV

          freezingMeltingPotential(:) = 0.0_RKIND
          uVelocity(:) = 0.0_RKIND
          vVelocity(:) = 0.0_RKIND
          oceanStressCellU(:) = 0.0_RKIND
          oceanStressCellV(:) = 0.0_RKIND

          blockPtr => blockPtr % next
       enddo

       ! reinitialize fluxes
!       if (trim(config_column_physics_type) == "icepack") then
          call seaice_icepack_reinitialize_fluxes(domain)
!       endif ! config_column_physics_type

    endif ! prescribed ice mode

  end subroutine seaice_run_prescribed_ice

  !---------------------------------------------------------------------

end module seaice_prescribed
