! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
module seaice_core_interface

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_io_units
   use seaice_core
   use seaice_analysis_driver
   use mpas_log, only: mpas_log_write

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
   function seaice_setup_packages(configPool, streamInfo, packagePool, i

      use mpas_derived_types

      implicit none

      type (mpas_pool_type), intent(inout) :: configPool
      type (MPAS_streamInfo_type), intent(inout) :: streamInfo
      type (mpas_pool_type), intent(inout) :: packagePool
      type (mpas_io_context_type), intent(inout) :: iocontext

      integer :: ierr

      ierr = 0

      ! dynamics
      call setup_packages_dynamics(configPool, packagePool, ierr)

      ! column physics
      call setup_packages_column_physics(configPool, packagePool, ierr)

      ! set up analysis member packages
      call seaice_analysis_setup_packages(configPool, packagePool, iocon

      ! testing system test
      call setup_packages_other(configPool, packagePool, ierr)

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
          config_stress_divergence_scheme, &
          config_variational_basis

     logical, pointer :: &
          pkgWeakActive, &
          pkgVariationalActive, &
          pkgWachspressActive, &
          pkgPieceWiseLinearActive

     !pkgWeak
     !pkgVariational
     !pkgWachspress
     !pkgPieceWiseLinear

     call MPAS_pool_get_config(configPool, "config_use_velocity_solver",
     call MPAS_pool_get_config(configPool, "config_stress_divergence_sch
     call MPAS_pool_get_config(configPool, "config_variational_basis", c

     call MPAS_pool_get_package(packagePool, "pkgWeakActive", pkgWeakAct
     call MPAS_pool_get_package(packagePool, "pkgVariationalActive", pkg
     call MPAS_pool_get_package(packagePool, "pkgWachspressActive", pkgW
     call MPAS_pool_get_package(packagePool, "pkgPieceWiseLinearActive",

     ! is the velocity solver on
     if (config_use_velocity_solver) then

        ! stress divergence scheme
        if (trim(config_stress_divergence_scheme) == "weak") then

           ! weak stress divergence scheme
           pkgWeakActive = .true.

        else if (trim(config_stress_divergence_scheme) == "variational")

           ! variational stress divergence scheme
           pkgVariationalActive = .true.

           ! variational basis function scheme
           if (trim(config_variational_basis) == "wachspress") then

              ! wachspress basis functions
              pkgWachspressActive = .true.

           else if (trim(config_variational_basis) == "pwl") then

              ! piecewise linear basis functions
              pkgPieceWiseLinearActive = .true.

           else

              ! unknown value of config_variational_basis
              call mpas_log_write("Unknown variational scheme: "//trim(c
              ierr = 1

           endif ! config_variational_basis

        else

           ! unknown value of config_stress_divergence_scheme
           call mpas_log_write("Unknown stress divergence scheme: "//tri
           ierr = 1

        endif ! config_stress_divergence_scheme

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
          config_use_column_package, &
          config_use_column_biogeochemistry

     logical, pointer :: &
          pkgColumnPackageActive, &
          pkgColumnBiogeochemistryActive

     ! column tracers
     logical, pointer :: &
          config_use_ice_age, &
          config_use_first_year_ice, &
          config_use_level_ice, &
          config_use_cesm_meltponds, &
          config_use_level_meltponds, &
          config_use_topo_meltponds, &
          config_use_aerosols, &
          config_use_brine, &
          config_use_vertical_zsalinity, &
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
          config_use_zaerosols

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
          pkgTracerZSalinityActive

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

     call MPAS_pool_get_config(configPool, "config_use_column_package", 
     call MPAS_pool_get_config(configPool, "config_use_column_biogeochem

     call MPAS_pool_get_package(packagePool, "pkgColumnPackageActive", p
     call MPAS_pool_get_package(packagePool, "pkgColumnBiogeochemistryAc

     pkgColumnPackageActive         = config_use_column_package
     pkgColumnBiogeochemistryActive = (config_use_column_biogeochemistry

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
     !pkgTracerZSalinity

     call MPAS_pool_get_config(configPool, "config_use_ice_age", config_
     call MPAS_pool_get_config(configPool, "config_use_first_year_ice", 
     call MPAS_pool_get_config(configPool, "config_use_level_ice", confi
     call MPAS_pool_get_config(configPool, "config_use_cesm_meltponds", 
     call MPAS_pool_get_config(configPool, "config_use_level_meltponds",
     call MPAS_pool_get_config(configPool, "config_use_topo_meltponds", 
     call MPAS_pool_get_config(configPool, "config_use_aerosols", config
     call MPAS_pool_get_config(configPool, "config_use_brine", config_us
     call MPAS_pool_get_config(configPool, "config_use_vertical_zsalinit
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
     call MPAS_pool_get_config(configPool, "config_use_zaerosols", confi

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
     call MPAS_pool_get_package(packagePool, "pkgTracerZSalinityActive",

     use_meltponds = (config_use_cesm_meltponds .or. config_use_level_me

     pkgColumnTracerIceAgeActive       = config_use_ice_age
     pkgColumnTracerFirstYearIceActive = config_use_first_year_ice
     pkgColumnTracerLevelIceActive     = config_use_level_ice
     pkgColumnTracerPondsActive        = use_meltponds
     pkgColumnTracerLidThicknessActive = (config_use_level_meltponds .or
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
     pkgTracerZSalinityActive            = config_use_vertical_zsalinity

     if (.not. config_use_column_package) then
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
        pkgTracerZSalinityActive            = .false.
     endif

     if (.not. config_use_column_biogeochemistry .and. config_use_column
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
        pkgTracerZSalinityActive            = .false.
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
     pkgColumnFormDragActive = (config_use_column_package .and. config_u

     !pkgColumnFormDragActive = .true.

   end subroutine setup_packages_column_physics!}}}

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
          config_testing_system_test

     logical, pointer :: &
          pkgForcingActive, &
          pkgTestingSystemTestActive

     ierr = 0

     ! pkgForcing

     call MPAS_pool_get_config(configPool, "config_use_forcing", config_

     call MPAS_pool_get_package(packagePool, "pkgForcingActive", pkgForc

     ! see if we are using the forcing system
     if (config_use_forcing) then

        pkgForcingActive = .true.

     endif

     !pkgTestingSystemTest

     call MPAS_pool_get_config(configPool, "config_testing_system_test",

     call MPAS_pool_get_package(packagePool, "pkgTestingSystemTestActive

     ! see if we are testing the testing system
     if (config_testing_system_test) then

        pkgTestingSystemTestActive = .true.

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
   function seaice_get_mesh_stream(configs, streamInfo, stream) result(i

      use mpas_derived_types
      use mpas_pool_routines

      implicit none

      type (mpas_pool_type), intent(inout) :: configs
      type (MPAS_streamInfo_type), intent(inout) :: streamInfo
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

#include "../inc/structs_and_variables.inc"

#include "../inc/namelist_call.inc"

#include "../inc/namelist_defines.inc"

end module seaice_core_interface
