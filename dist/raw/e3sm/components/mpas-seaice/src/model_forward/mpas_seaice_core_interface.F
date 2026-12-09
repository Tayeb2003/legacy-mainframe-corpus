module seaice_core_interface

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_io_units
   use seaice_core
   use seaice_analysis_driver
   use mpas_log, only: mpas_log_write
   use seaice_core_interface_structs

   implicit none
   public

   contains

   !********************************************************************
   !
   !  routine seaice_setup_core
   !
   !> \brief   Seaice core setup routine
   !> \author  Doug Jacobsen
   !> \date    03/18/2015
   !> \details
   !>  This routine is intended to setup the necessary variables within 
   !>  for the ocean core.
   !
   !--------------------------------------------------------------------
   subroutine seaice_setup_core(core)!{{{
      type (core_type), pointer :: core

      core % core_init => seaice_core_init
      core % core_run => seaice_core_run
      core % core_finalize => seaice_core_finalize
      core % define_packages => seaice_define_packages
      core % setup_packages => seaice_setup_packages
      core % setup_decompositions => seaice_setup_decompositions
      core % setup_clock => seaice_setup_clock
      core % setup_log => seaice_setup_log
      core % get_mesh_stream => seaice_get_mesh_stream
      core % setup_immutable_streams => seaice_setup_immutable_streams
      core % setup_derived_dimensions => seaice_setup_derived_dimensions
      core % setup_decomposed_dimensions => seaice_setup_decomposed_dime
      core % setup_block => seaice_setup_block
      core % setup_namelist => seaice_setup_namelists

      core % Conventions = 'MPAS'
      core % source = 'MPAS'
#include "../inc/core_variables.inc"

   end subroutine seaice_setup_core!}}}

   !********************************************************************
   !
   !  routine seaice_setup_domain
   !
   !> \brief   Seaice domain setup routine
   !> \author  Doug Jacobsen
   !> \date    03/18/2015
   !> \details
   !>  This routine is intended to setup the necessary variables within 
   !>  for the ocean core.
   !
   !--------------------------------------------------------------------
   subroutine seaice_setup_domain(domain)!{{{
      type (domain_type), pointer :: domain

#include "../inc/domain_variables.inc"

   end subroutine seaice_setup_domain!}}}

   !********************************************************************
   !
   !  function seaice_setup_packages
   !
   !> \brief   Pacakge setup routine
   !> \author  Doug Jacobsen
   !> \date    03/12/2015
   !> \details
   !>  This function is intended to correctly configure the packages for
   !>   core. It can use any Fortran logic to properly configure package
   !>   can also make use of any namelist options. All variables in the 
   !>   *not* allocated until after this routine is called.
   !
   !--------------------------------------------------------------------
   function seaice_setup_packages(configPool, packagePool, iocontext) re

      use mpas_derived_types

      implicit none

      type (mpas_pool_type), intent(inout) :: configPool
      type (mpas_pool_type), intent(inout) :: packagePool
      type (mpas_io_context_type), intent(inout) :: iocontext

      type (mpas_pool_iterator_type) :: pkgItr
      logical, pointer :: packageActive

      integer :: ierr

      ierr = 0

      ! dynamics
      call setup_packages_dynamics(configPool, packagePool, ierr)

      ! column physics
      call setup_packages_column_physics(configPool, packagePool, ierr)

      ! set up analysis member packages
      call seaice_analysis_setup_packages(configPool, packagePool, iocon

      ! icebergs
      call setup_packages_bergs(configPool, packagePool, ierr)

      ! testing system test
      call setup_packages_other(configPool, packagePool, ierr)

      call mpas_log_write( '')
      call mpas_log_write( '  **** Summary of sea ice packages ****')
      call mpas_pool_begin_iteration(packagePool)
      do while ( mpas_pool_get_next_member(packagePool, pkgItr) )

         if ( pkgItr % memberType == MPAS_POOL_PACKAGE ) then
            call mpas_pool_get_package(packagePool, pkgItr % memberName,
            if ( packageActive ) then
               call mpas_log_write( '      ' // trim(pkgItr % memberName
            else
               call mpas_log_write( '      ' // trim(pkgItr % memberName
            end if
         end if
      end do
      call mpas_log_write( '  ***********************************')
      call mpas_log_write( '')

   end function seaice_setup_packages!}}}

   !********************************************************************
   !
   !  routine setup_packages_dynamics
   !
   !> \brief
   !> \author  Adrian K. Turner
   !> \date    9th Feburary 2015
   !> \details
   !>
   !
   !--------------------------------------------------------------------

   subroutine setup_packages_dynamics(configPool, packagePool, ierr)!{{{

     type (mpas_pool_type), intent(in) :: configPool
     type (mpas_pool_type), intent(in) :: packagePool
     integer, intent(out) :: ierr

     logical, pointer :: &
          config_use_velocity_solver

     character(len=strKIND), pointer :: &
          config_strain_scheme, &
          config_stress_divergence_scheme

     logical, pointer :: &
          pkgWeakActive, &
          pkgVariationalActive, &
          pkgWeakVariationalActive

     !pkgWeak
     !pkgVariational

     call MPAS_pool_get_config(configPool, "config_use_velocity_solver",
     call MPAS_pool_get_config(configPool, "config_strain_scheme", confi
     call MPAS_pool_get_config(configPool, "config_stress_divergence_sch

     call MPAS_pool_get_package(packagePool, "pkgWeakActive", pkgWeakAct
     call MPAS_pool_get_package(packagePool, "pkgVariationalActive", pkg
     call MPAS_pool_get_package(packagePool, "pkgWeakVariationalActive",

     ! is the velocity solver on
     if (config_use_velocity_solver) then

        ! stress divergence scheme
        if (trim(config_strain_scheme)            == "weak" .or. &
            trim(config_stress_divergence_scheme) == "weak") then

           ! weak stress divergence scheme
           pkgWeakActive = .true.

        endif

        if (trim(config_strain_scheme)            == "variational" .or. 
            trim(config_stress_divergence_scheme) == "variational") then

           ! variational stress divergence scheme
           pkgVariationalActive = .true.

        endif

        if (trim(config_strain_scheme)            == "weak" .and. &
            trim(config_stress_divergence_scheme) == "variational") then

           ! weak strain / variational stress divergence
           pkgWeakVariationalActive = .true.

        endif

     endif ! config_use_velocity_solver

   end subroutine setup_packages_dynamics!}}}

   !********************************************************************
   !
   !  routine setup_packages_dynamics
   !
   !> \brief
   !> \author  Adrian K. Turner
   !> \date    9th Feburary 2015
   !> \details
   !>
   !
   !--------------------------------------------------------------------

   subroutine setup_packages_column_physics(configPool, packagePool, ier

     type (mpas_pool_type), intent(in) :: configPool
     type (mpas_pool_type), intent(in) :: packagePool
     integer, intent(out) :: ierr

     ! column physics package packages
     logical, pointer :: &
          config_use_column_physics, &
          config_use_column_biogeochemistry

     logical, pointer :: &
          pkgColumnPackageActive, &
          pkgColumnBiogeochemistryActive

     ! column tracers
     logical, pointer :: &
          config_use_ice_age, &
          config_use_first_year_ice, &
          config_use_level_ice, &
          config_use_level_meltponds, &
          config_use_topo_meltponds, &
          config_use_sealevel_meltponds, &
          config_use_aerosols, &
          config_use_brine, &
          config_use_vertical_biochemistry, &
          config_use_vertical_tracers, &
          config_use_skeletal_biochemistry, &
          config_use_nitrate, &
          config_use_carbon, &
          config_use_chlorophyll, &
          config_use_ammonium, &
          config_use_silicate, &
          config_use_DMS, &
          config_use_nonreactive, &
          config_use_humics, &
          config_use_DON, &
          config_use_iron, &
          config_use_zaerosols, &
          config_use_snow_grain_radius, &
          config_use_effective_snow_density

     logical, pointer :: &
          pkgColumnTracerIceAgeActive, &
          pkgColumnTracerFirstYearIceActive, &
          pkgColumnTracerLevelIceActive, &
          pkgColumnTracerPondsActive, &
          pkgColumnTracerLidThicknessActive, &
          pkgColumnTracerAerosolsActive, &
          pkgTracerBrineActive, &
          pkgTracerMobileFractionActive, &
          pkgTracerSkeletalAlgaeActive, &
          pkgTracerSkeletalNitrateActive, &
          pkgTracerSkeletalCarbonActive, &
          pkgTracerSkeletalAmmoniumActive, &
          pkgTracerSkeletalSilicateActive, &
          pkgTracerSkeletalDMSActive, &
          pkgTracerSkeletalNonreactiveActive, &
          pkgTracerSkeletalHumicsActive, &
          pkgTracerSkeletalDONActive, &
          pkgTracerSkeletalIronActive, &
          pkgTracerVerticalAlgaeActive, &
          pkgTracerVerticalNitrateActive, &
          pkgTracerVerticalCarbonActive, &
          pkgTracerVerticalAmmoniumActive, &
          pkgTracerVerticalSilicateActive, &
          pkgTracerVerticalDMSActive, &
          pkgTracerVerticalNonreactiveActive, &
          pkgTracerVerticalHumicsActive, &
          pkgTracerVerticalDONActive, &
          pkgTracerVerticalIronActive, &
          pkgTracerZAerosolsActive, &
          pkgColumnTracerEffectiveSnowDensityActive, &
          pkgColumnTracerSnowGrainRadiusActive

     ! other packages
     logical, pointer :: &
          config_use_form_drag

     logical, pointer :: &
          pkgColumnFormDragActive

     logical :: &
          use_meltponds

     ierr = 0

     !------------------------------------------------------------------
     ! column main routines
     !------------------------------------------------------------------

     !pkgColumnPackage
     !pkgColumnBiogeochemistry

     call MPAS_pool_get_config(configPool, "config_use_column_physics", 
     call MPAS_pool_get_config(configPool, "config_use_column_biogeochem
     call MPAS_pool_get_config(configPool, "config_use_zaerosols", confi

     call MPAS_pool_get_package(packagePool, "pkgColumnPackageActive", p
     call MPAS_pool_get_package(packagePool, "pkgColumnBiogeochemistryAc

     pkgColumnPackageActive         = config_use_column_physics
     pkgColumnBiogeochemistryActive = ((config_use_column_biogeochemistr
                                    .and. config_use_column_physics)

     !pkgColumnPackageActive         = .true.
     !pkgColumnBiogeochemistryActive = .true.

     !------------------------------------------------------------------
     ! tracers
     !------------------------------------------------------------------

     !pkgColumnTracerIceAge
     !pkgColumnTracerFirstYearIce
     !pkgColumnTracerLevelIce
     !pkgColumnTracerPonds
     !pkgColumnTracerLidThickness
     !pkgColumnTracerAerosols
     !pkgTracerBrine
     !pkgTracerMobileFraction
     !pkgTracerSkeletalAlgae
     !pkgTracerSkeletalNitrate
     !pkgTracerSkeletalCarbon
     !pkgTracerSkeletalAmmonium
     !pkgTracerSkeletalSilicate
     !pkgTracerSkeletalDMS
     !pkgTracerSkeletalNonreactive
     !pkgTracerSkeletalHumics
     !pkgTracerSkeletalDON
     !pkgTracerSkeletalIron
     !pkgTracerVerticalAlgae
     !pkgTracerVerticalNitrate
     !pkgTracerVerticalCarbon
     !pkgTracerVerticalAmmonium
     !pkgTracerVerticalSilicate
     !pkgTracerVerticalDMS
     !pkgTracerVerticalNonreactive
     !pkgTracerVerticalHumics
     !pkgTracerVerticalDON
     !pkgTracerVerticalIron
     !pkgTracerZAerosols
     !pkgColumnTracerEffectiveSnowDensity
     !pkgColumnTracerSnowGrainRadius

     call MPAS_pool_get_config(configPool, "config_use_ice_age", config_
     call MPAS_pool_get_config(configPool, "config_use_first_year_ice", 
     call MPAS_pool_get_config(configPool, "config_use_level_ice", confi
     call MPAS_pool_get_config(configPool, "config_use_level_meltponds",
     call MPAS_pool_get_config(configPool, "config_use_topo_meltponds", 
     call MPAS_pool_get_config(configPool, "config_use_sealevel_meltpond
     call MPAS_pool_get_config(configPool, "config_use_aerosols", config
     call MPAS_pool_get_config(configPool, "config_use_brine", config_us
     call MPAS_pool_get_config(configPool, "config_use_vertical_tracers"
     call MPAS_pool_get_config(configPool, "config_use_skeletal_biochemi
     call MPAS_pool_get_config(configPool, "config_use_vertical_biochemi
     call MPAS_pool_get_config(configPool, "config_use_nitrate", config_
     call MPAS_pool_get_config(configPool, "config_use_carbon", config_u
     call MPAS_pool_get_config(configPool, "config_use_chlorophyll", con
     call MPAS_pool_get_config(configPool, "config_use_ammonium", config
     call MPAS_pool_get_config(configPool, "config_use_silicate", config
     call MPAS_pool_get_config(configPool, "config_use_DMS", config_use_
     call MPAS_pool_get_config(configPool, "config_use_nonreactive", con
     call MPAS_pool_get_config(configPool, "config_use_humics", config_u
     call MPAS_pool_get_config(configPool, "config_use_DON", config_use_
     call MPAS_pool_get_config(configPool, "config_use_iron", config_use
     call MPAS_pool_get_config(configPool, "config_use_effective_snow_de
     call MPAS_pool_get_config(configPool, "config_use_snow_grain_radius

     call MPAS_pool_get_package(packagePool, "pkgColumnTracerIceAgeActiv
     call MPAS_pool_get_package(packagePool, "pkgColumnTracerFirstYearIc
     call MPAS_pool_get_package(packagePool, "pkgColumnTracerLevelIceAct
     call MPAS_pool_get_package(packagePool, "pkgColumnTracerPondsActive
     call MPAS_pool_get_package(packagePool, "pkgColumnTracerLidThicknes
     call MPAS_pool_get_package(packagePool, "pkgColumnTracerAerosolsAct
     call MPAS_pool_get_package(packagePool, "pkgTracerBrineActive", pkg
     call MPAS_pool_get_package(packagePool, "pkgTracerMobileFractionAct
     call MPAS_pool_get_package(packagePool, "pkgTracerSkeletalAlgaeActi
     call MPAS_pool_get_package(packagePool, "pkgTracerSkeletalNitrateAc
     call MPAS_pool_get_package(packagePool, "pkgTracerSkeletalCarbonAct
     call MPAS_pool_get_package(packagePool, "pkgTracerSkeletalAmmoniumA
     call MPAS_pool_get_package(packagePool, "pkgTracerSkeletalSilicateA
     call MPAS_pool_get_package(packagePool, "pkgTracerSkeletalDMSActive
     call MPAS_pool_get_package(packagePool, "pkgTracerSkeletalNonreacti
     call MPAS_pool_get_package(packagePool, "pkgTracerSkeletalHumicsAct
     call MPAS_pool_get_package(packagePool, "pkgTracerSkeletalDONActive
     call MPAS_pool_get_package(packagePool, "pkgTracerSkeletalIronActiv
     call MPAS_pool_get_package(packagePool, "pkgTracerVerticalAlgaeActi
     call MPAS_pool_get_package(packagePool, "pkgTracerVerticalNitrateAc
     call MPAS_pool_get_package(packagePool, "pkgTracerVerticalCarbonAct
     call MPAS_pool_get_package(packagePool, "pkgTracerVerticalAmmoniumA
     call MPAS_pool_get_package(packagePool, "pkgTracerVerticalSilicateA
     call MPAS_pool_get_package(packagePool, "pkgTracerVerticalDMSActive
     call MPAS_pool_get_package(packagePool, "pkgTracerVerticalNonreacti
     call MPAS_pool_get_package(packagePool, "pkgTracerVerticalHumicsAct
     call MPAS_pool_get_package(packagePool, "pkgTracerVerticalDONActive
     call MPAS_pool_get_package(packagePool, "pkgTracerVerticalIronActiv
     call MPAS_pool_get_package(packagePool, "pkgTracerZAerosolsActive",
     call MPAS_pool_get_package(packagePool, "pkgColumnTracerEffectiveSn
     call MPAS_pool_get_package(packagePool, "pkgColumnTracerSnowGrainRa

     use_meltponds = (config_use_level_meltponds .or. &
                      config_use_topo_meltponds .or. &
                      config_use_sealevel_meltponds)

     pkgColumnTracerIceAgeActive       = config_use_ice_age
     pkgColumnTracerFirstYearIceActive = config_use_first_year_ice
     pkgColumnTracerLevelIceActive     = config_use_level_ice
     pkgColumnTracerPondsActive        = use_meltponds
     pkgColumnTracerLidThicknessActive = use_meltponds
     pkgColumnTracerAerosolsActive     = config_use_aerosols

     pkgTracerBrineActive                = config_use_brine
     pkgTracerMobileFractionActive       = config_use_vertical_tracers
     pkgTracerSkeletalAlgaeActive        = config_use_skeletal_biochemis
     pkgTracerSkeletalNitrateActive      = (config_use_skeletal_biochemi
     pkgTracerSkeletalCarbonActive       = (config_use_skeletal_biochemi
     pkgTracerSkeletalAmmoniumActive     = (config_use_skeletal_biochemi
     pkgTracerSkeletalSilicateActive     = (config_use_skeletal_biochemi
     pkgTracerSkeletalDMSActive          = (config_use_skeletal_biochemi
     pkgTracerSkeletalNonreactiveActive  = (config_use_skeletal_biochemi
     pkgTracerSkeletalHumicsActive       = (config_use_skeletal_biochemi
     pkgTracerSkeletalDONActive          = (config_use_skeletal_biochemi
     pkgTracerSkeletalIronActive         = (config_use_skeletal_biochemi
     pkgTracerVerticalAlgaeActive        = (config_use_vertical_tracers 
     pkgTracerVerticalNitrateActive      = (config_use_vertical_tracers 
     pkgTracerVerticalCarbonActive       = (config_use_vertical_tracers 
     pkgTracerVerticalAmmoniumActive     = (config_use_vertical_tracers 
     pkgTracerVerticalSilicateActive     = (config_use_vertical_tracers 
     pkgTracerVerticalDMSActive          = (config_use_vertical_tracers 
     pkgTracerVerticalNonreactiveActive  = (config_use_vertical_tracers 
     pkgTracerVerticalHumicsActive       = (config_use_vertical_tracers 
     pkgTracerVerticalDONActive          = (config_use_vertical_tracers 
     pkgTracerVerticalIronActive         = (config_use_vertical_tracers 
     pkgTracerZAerosolsActive            = config_use_zaerosols

     pkgColumnTracerEffectiveSnowDensityActive = config_use_effective_sn
     pkgColumnTracerSnowGrainRadiusActive = config_use_snow_grain_radius

     if (.not. config_use_column_physics) then
        pkgColumnTracerIceAgeActive       = .false.
        pkgColumnTracerFirstYearIceActive = .false.
        pkgColumnTracerLevelIceActive     = .false.
        pkgColumnTracerPondsActive        = .false.
        pkgColumnTracerLidThicknessActive = .false.
        pkgColumnTracerAerosolsActive     = .false.
        pkgTracerBrineActive                = .false.
        pkgTracerMobileFractionActive       = .false.
        pkgTracerSkeletalAlgaeActive        = .false.
        pkgTracerSkeletalNitrateActive      = .false.
        pkgTracerSkeletalCarbonActive       = .false.
        pkgTracerSkeletalAmmoniumActive     = .false.
        pkgTracerSkeletalSilicateActive     = .false.
        pkgTracerSkeletalDMSActive          = .false.
        pkgTracerSkeletalNonreactiveActive  = .false.
        pkgTracerSkeletalHumicsActive       = .false.
        pkgTracerSkeletalDONActive          = .false.
        pkgTracerSkeletalIronActive         = .false.
        pkgTracerVerticalAlgaeActive        = .false.
        pkgTracerVerticalNitrateActive      = .false.
        pkgTracerVerticalCarbonActive       = .false.
        pkgTracerVerticalAmmoniumActive     = .false.
        pkgTracerVerticalSilicateActive     = .false.
        pkgTracerVerticalDMSActive          = .false.
        pkgTracerVerticalNonreactiveActive  = .false.
        pkgTracerVerticalHumicsActive       = .false.
        pkgTracerVerticalDONActive          = .false.
        pkgTracerVerticalIronActive         = .false.
        pkgTracerZAerosolsActive            = .false.
        pkgColumnTracerEffectiveSnowDensityActive = .false.
        pkgColumnTracerSnowGrainRadiusActive      = .false.
     endif

     if (.not. config_use_column_biogeochemistry .and. config_use_column
        pkgTracerSkeletalAlgaeActive        = .false.
        pkgTracerSkeletalNitrateActive      = .false.
        pkgTracerSkeletalCarbonActive       = .false.
        pkgTracerSkeletalAmmoniumActive     = .false.
        pkgTracerSkeletalSilicateActive     = .false.
        pkgTracerSkeletalDMSActive          = .false.
        pkgTracerSkeletalNonreactiveActive  = .false.
        pkgTracerSkeletalHumicsActive       = .false.
        pkgTracerSkeletalDONActive          = .false.
        pkgTracerSkeletalIronActive         = .false.
        pkgTracerVerticalAlgaeActive        = .false.
        pkgTracerVerticalNitrateActive      = .false.
        pkgTracerVerticalCarbonActive       = .false.
        pkgTracerVerticalAmmoniumActive     = .false.
        pkgTracerVerticalSilicateActive     = .false.
        pkgTracerVerticalDMSActive          = .false.
        pkgTracerVerticalNonreactiveActive  = .false.
        pkgTracerVerticalHumicsActive       = .false.
        pkgTracerVerticalDONActive          = .false.
        pkgTracerVerticalIronActive         = .false.
     endif

     !pkgColumnTracerIceAgeActive       = .true.
     !pkgColumnTracerFirstYearIceActive = .true.
     !pkgColumnTracerLevelIceActive     = .true.
     !pkgColumnTracerPondsActive        = .true.
     !pkgColumnTracerLidThicknessActive = .true.
     !pkgColumnTracerAerosolsActive     = .true.
     !pkgColumnTracerArrayStandInActive = .true.

     !------------------------------------------------------------------
     ! other column packages
     !------------------------------------------------------------------

     !pkgColumnFormDrag

     ! form drag
     call MPAS_pool_get_config(configPool, "config_use_form_drag", confi
     call MPAS_pool_get_package(packagePool, "pkgColumnFormDragActive", 
     pkgColumnFormDragActive = (config_use_column_physics .and. config_u

     !pkgColumnFormDragActive = .true.

   end subroutine setup_packages_column_physics!}}}

   !********************************************************************
   !
   !  routine setup_packages_bergs
   !
   !> \brief   Setup icebergs package
   !> \author  Darin Comeau, Xylar Asay-Davis
   !> \date    August 2024
   !> \details This routine is intended to set the icebergs packages Pkg
   !> and pkgScaledDIB as active/deactive based on the namelist options.
   !
   !--------------------------------------------------------------------

   subroutine setup_packages_bergs(configPool, packagePool, ierr)!{{{

     type (mpas_pool_type), intent(in) :: configPool
     type (mpas_pool_type), intent(in) :: packagePool
     integer, intent(out) :: ierr

          ! icebergs package
     logical, pointer :: &
          config_use_data_icebergs, &
          config_scale_dib_by_removed_ice_runoff


     logical, pointer :: &
          pkgBergsActive, &
          pkgScaledDIBActive

     ierr = 0

     !------------------------------------------------------------------
     ! iceberg routines
     !------------------------------------------------------------------

     call MPAS_pool_get_config(configPool, "config_use_data_icebergs", c
     call MPAS_pool_get_package(packagePool, "pkgBergsActive", pkgBergsA
     pkgBergsActive = config_use_data_icebergs

     call MPAS_pool_get_config(configPool, "config_scale_dib_by_removed_
     call MPAS_pool_get_package(packagePool, "pkgScaledDIBActive", pkgSc
     pkgScaledDIBActive = config_scale_dib_by_removed_ice_runoff

   end subroutine setup_packages_bergs!}}}

   !********************************************************************
   !
   !  routine setup_packages_other
   !
   !> \brief
   !> \author  Adrian K. Turner
   !> \date    9th Feburary 2015
   !> \details
   !>
   !
   !--------------------------------------------------------------------

   subroutine setup_packages_other(configPool, packagePool, ierr)!{{{

     type (mpas_pool_type), intent(in) :: configPool
     type (mpas_pool_type), intent(in) :: packagePool
     integer, intent(out) :: ierr

     logical, pointer :: &
          config_use_forcing, &
          config_use_data_icebergs, &
          config_use_zaerosols, &
          config_use_iron_solubility_file, &
          config_use_atm_dust_file, &
          config_testing_system_test, &
          config_use_snicar_ad, &
          config_use_prescribed_ice, &
          config_use_special_boundaries_velocity, &
          config_use_special_boundaries_velocity_masks, &
          config_use_special_boundaries_tracers

     logical, pointer :: &
          pkgForcingActive, &
          pkgTestingSystemTestActive, &
          pkgSnicarActive, &
          pkgPrescribedActive, &
          pkgSpecialBoundariesActive

     logical :: &
          config_use_dust_file

     ierr = 0

     ! pkgForcing

     call MPAS_pool_get_config(configPool, "config_use_forcing", config_
     call MPAS_pool_get_config(configPool, "config_use_data_icebergs", c
     call MPAS_pool_get_config(configPool, "config_use_zaerosols", confi
     call MPAS_pool_get_config(configPool, "config_use_atm_dust_file", c
     call MPAS_pool_get_config(configPool, "config_use_iron_solubility_f

     call MPAS_pool_get_package(packagePool, "pkgForcingActive", pkgForc

     config_use_dust_file = .false.
     if (config_use_zaerosols .and. (config_use_iron_solubility_file .or
         config_use_atm_dust_file) ) config_use_dust_file = .true.

     ! see if we are using the forcing system
     if (config_use_forcing .or. config_use_data_icebergs .or. &
         config_use_dust_file) then

        pkgForcingActive = .true.

     endif

     !pkgTestingSystemTest

     call MPAS_pool_get_config(configPool, "config_testing_system_test",

     call MPAS_pool_get_package(packagePool, "pkgTestingSystemTestActive

     ! see if we are testing the testing system
     if (config_testing_system_test) then
        pkgTestingSystemTestActive = .true.
     endif

     ! pkgSnicar
     call MPAS_pool_get_config(configPool, "config_use_snicar_ad", confi
     call MPAS_pool_get_package(packagePool, "pkgSnicarActive", pkgSnica
     ! see if we are using the snicar_ad system
     pkgSnicarActive = .true.

     ! pkgPrescribed
     call MPAS_pool_get_config(configPool, "config_use_prescribed_ice", 
     call MPAS_pool_get_package(packagePool, "pkgPrescribedActive", pkgP
     if (config_use_prescribed_ice) then
        pkgPrescribedActive = .true.
     endif

     ! pkgSpecialBoundaries
     call MPAS_pool_get_config(configPool, "config_use_special_boundarie
     call MPAS_pool_get_config(configPool, "config_use_special_boundarie
     call MPAS_pool_get_config(configPool, "config_use_special_boundarie
     call MPAS_pool_get_package(packagePool, "pkgSpecialBoundariesActive
     if (config_use_special_boundaries_velocity .or. &
         config_use_special_boundaries_velocity_masks .or. &
         config_use_special_boundaries_tracers) then
        pkgSpecialBoundariesActive = .true.
     endif

   end subroutine setup_packages_other!}}}

   !********************************************************************
   !
   !  routine seaice_setup_decompositions
   !
   !> \brief   Decomposition setup routine
   !> \author  Doug Jacobsen
   !> \date    04/08/2015
   !> \details
   !>  This routine is intended to create the decomposition list within 
   !>  domain type, and register any decompositons the core wants within
   !
   !--------------------------------------------------------------------
   function seaice_setup_decompositions(decompList) result(ierr)!{{{

      use mpas_derived_types
      use mpas_decomp

      implicit none

      type (mpas_decomp_list), pointer :: decompList

      integer :: ierr
      procedure (mpas_decomp_function), pointer :: decompFunc

      ierr = 0

      nullify(decompList)

      call mpas_decomp_create_decomp_list(decompList)

      decompFunc => mpas_uniform_decomp

      if ( associated(decompList) ) then
         call mpas_log_write(' It is associated (decompList that is)')
      end if

      call mpas_decomp_register_method(decompList, 'uniform', decompFunc

      if ( iErr == MPAS_DECOMP_NOERR ) then
         iErr = 0
      end if

   end function seaice_setup_decompositions!}}}


   !********************************************************************
   !
   !  function seaice_setup_clock
   !
   !> \brief   Pacakge setup routine
   !> \author  Michael Duda
   !> \date    6 August 2014
   !> \details
   !>  The purpose of this function is to allow the core to set up a sim
   !>  clock that will be used by the I/O subsystem for timing reads and
   !>  of I/O streams.
   !>  This function is called from the superstructure after the framewo
   !>  has been initialized but before any fields have been allocated an
   !>  initial fields have been read from input files. However, all name
   !>  options are available.
   !
   !--------------------------------------------------------------------
   function seaice_setup_clock(core_clock, configs) result(ierr)!{{{

      use mpas_derived_types

      implicit none

      type (MPAS_Clock_type), intent(inout) :: core_clock
      type (mpas_pool_type), intent(inout) :: configs
      integer :: ierr

      call seaice_simulation_clock_init(core_clock, configs, ierr)

   end function seaice_setup_clock!}}}

   !********************************************************************
   !
   !  function seaice_setup_log
   !
   !> \brief   Log setup routine
   !> \author  Matt Hoffman, Adrian K. Turner
   !> \date    21 March 2017
   !> \details
   !>  The purpose of this routine is to set up the logging manager
   !>  and allow the core to specify details of the configuration.
   !
   !--------------------------------------------------------------------
   function seaice_setup_log(logInfo, domain, unitNumbers) result(iErr)!

      use mpas_derived_types
      use mpas_log

      implicit none

      type (mpas_log_type), intent(inout), pointer :: logInfo    !< logg
      type (domain_type), intent(in), pointer :: domain          !< doma
      integer, dimension(2), intent(in), optional :: unitNumbers !< Fort
      integer :: iErr

      ! Local variables
      integer :: local_err

      iErr = 0

      ! Initialize log manager
      call mpas_log_init(logInfo, domain, unitNumbers=unitNumbers, err=l
      iErr = ior(iErr, local_err)

      ! Set core specific options here
      ! (At present, there are not any.  There could eventually be choic
      !  or other settings controlling behavior.)

      ! After core has had a chance to modify log defaults, open the out
      call mpas_log_open(err=local_err)
      iErr = ior(iErr, local_err)

   end function seaice_setup_log!}}}

   !********************************************************************
   !
   !  function seaice_get_mesh_stream
   !
   !> \brief   Returns the name of the stream containing mesh informatio
   !> \author  Michael Duda
   !> \date    8 August 2014
   !> \details
   !>  This function returns the name of the I/O stream containing dimen
   !>  attributes, and mesh fields needed by the framework bootstrapping
   !>  routine. At the time this routine is called, only namelist option
   !>  are available.
   !
   !--------------------------------------------------------------------
   function seaice_get_mesh_stream(configs, stream) result(ierr)!{{{

      use mpas_derived_types
      use mpas_pool_routines

      implicit none

      type (mpas_pool_type), intent(inout) :: configs
      character(len=StrKIND), intent(out) :: stream
      integer :: ierr

      logical, pointer :: config_do_restart
      character(len=strKIND), pointer :: config_initial_condition_type

      ierr = 0

      call mpas_pool_get_config(configs, 'config_initial_condition_type'
      call mpas_pool_get_config(configs, 'config_do_restart', config_do_

      if (.not. associated(config_do_restart)) then
         write(stream,'(a)') ''
         ierr = 1
      else
         if (config_do_restart) then
            write(stream,'(a)') 'restart'
         else
            if (trim(config_initial_condition_type) == "restart") then
               write(stream,'(a)') 'restart_ic'
            else
               write(stream,'(a)') 'input'
            end if
         endif
      endif

   end function seaice_get_mesh_stream!}}}


   !********************************************************************
   !
   !  function seaice_setup_block
   !
   !> \brief   Ocean block setup function
   !> \author  Doug Jacobsen
   !> \date    03/18/2015
   !> \details
   !>  This function is a wrapper function to properly setup a block to 
   !>  ocean core block.
   !
   !--------------------------------------------------------------------
   function seaice_setup_block(block) result(iErr)!{{{
      use mpas_derived_types
      type (block_type), pointer :: block
      integer :: iErr

      iErr = 0
      call seaice_generate_structs(block, block % structs, block % dimen
   end function seaice_setup_block!}}}

#include "../inc/setup_immutable_streams.inc"

#include "../inc/block_dimension_routines.inc"

#include "../inc/define_packages.inc"

end module seaice_core_interface
