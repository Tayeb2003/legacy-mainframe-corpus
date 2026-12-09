!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 12th January 2015
!> \details
!>
!
!-----------------------------------------------------------------------

module seaice_column

  use mpas_derived_types
  use mpas_pool_routines
  use mpas_timekeeping
  use mpas_timer
  use mpas_log, only: mpas_log_write

  use seaice_error

  use ice_kinds_mod, only: &
       char_len_long

  implicit none

  private
  save

  public :: &
       seaice_init_column_physics_package_parameters, &
       seaice_init_column_physics_package_variables, &
       seaice_column_predynamics_time_integration, &
       seaice_column_dynamics_time_integration, &
       seaice_column_postdynamics_time_integration, &
       seaice_init_column_shortwave, &
       seaice_column_aggregate, &
       seaice_column_initial_air_drag_coefficient, &
       seaice_column_reinitialize_fluxes, &
       seaice_column_reinitialize_diagnostics_thermodynamics, &
       seaice_column_reinitialize_diagnostics_dynamics, &
       seaice_column_reinitialize_diagnostics_bgc, &
       seaice_column_coupling_prep, &
       seaice_column_finalize

  ! tracer object
  type, private :: ciceTracerObjectType

     !------------------------------------------------------------------
     ! base tracer object
     !------------------------------------------------------------------

     ! length of tracer array
     integer :: nTracers   !ntrcr

     ! number of base tracers
     integer :: nBaseTracers = 3

     ! maximum number of ancestor tracers
     integer :: nMaxAncestorTracers = 2

     ! category tracer array
     real(kind=RKIND), dimension(:,:), allocatable :: tracerArrayCategor

     ! cell tracer array
     real(kind=RKIND), dimension(:), allocatable :: tracerArrayCell ! tr

     ! index of the parent tracer
     integer, dimension(:), allocatable :: parentIndex ! trcr_depend

     ! first ancestor type mask
     real(kind=RKIND), dimension(:,:), allocatable :: firstAncestorMask 

     ! indices of ancestor tracers excluding base tracer
     integer, dimension(:,:), allocatable :: ancestorIndices ! nt_strata

     ! number of ancestor tracers excluding base tracer
     integer, dimension(:), allocatable :: ancestorNumber ! n_trcr_strat

     !------------------------------------------------------------------
     ! physics
     !------------------------------------------------------------------

     ! indexes of physics tracers in tracer array
     integer :: &
          index_surfaceTemperature, &    ! nt_Tsfc
          index_iceEnthalpy, &           ! nt_qice
          index_snowEnthalpy, &          ! nt_qsno
          index_iceSalinity, &           ! nt_sice
          index_iceAge, &                ! nt_iage
          index_firstYearIceArea, &      ! nt_FY
          index_levelIceArea, &          ! nt_alvl
          index_levelIceVolume, &        ! nt_vlvl
          index_pondArea, &              ! nt_apnd
          index_pondDepth, &             ! nt_hpnd
          index_pondLidThickness, &      ! nt_ipnd
          index_aerosols                 ! nt_aero

     !------------------------------------------------------------------
     ! biogeochemistry
     !------------------------------------------------------------------

     ! length of tracer array not including biology and biology related 
     integer :: nTracersNotBio   !ntrcr - ntrcr(bio)

     ! length of bio tracer array (does not include biology related trac
     integer :: nBioTracers   !nbtrcr

     ! number of bio tracers used (does not include brine or mobilefract
     integer :: nBioTracersLayer   !nltrcr

     ! length of shortwave bio tracer array (for aerosols and chlorophyl
     integer :: nBioTracersShortwave   !nbtrcr_sw

     ! length of bio indices
     integer :: &
          nAlgaeIndex, &
          nAlgalCarbonIndex, &
          nAlgalChlorophyllIndex, &
          nDOCIndex, &
          nDONIndex, &
          nDICIndex, &
          nDissolvedIronIndex, &
          nParticulateIronIndex, &
          nzAerosolsIndex

     ! indexes of BGC tracers in tracer array
     integer :: &
          index_brineFraction, &         ! nt_fbri
          index_nitrateConc, &           ! nt_bgc_Nit
          index_ammoniumConc, &          ! nt_bgc_Am
          index_silicateConc, &          ! nt_bgc_Sil
          index_DMSPpConc, &             ! nt_bgc_DMSPp
          index_DMSPdConc, &             ! nt_bgc_DMSPd
          index_DMSConc, &               ! nt_bgc_DMS
          index_nonreactiveConc, &       ! nt_bgc_PON
          index_humicsConc, &            ! nt_bgc_hum
          index_mobileFraction, &        ! nt_zbgc_frac
          index_verticalSalinity, &      ! nt_bgc_S
          index_chlorophyllShortwave, &  ! nlt_chl_sw
          index_nitrateConcLayer, &      ! nlt_bgc_Nit
          index_ammoniumConcLayer, &     ! nlt_bgc_Am
          index_silicateConcLayer, &     ! nlt_bgc_Sil
          index_DMSPpConcLayer, &        ! nlt_bgc_DMSPp
          index_DMSPdConcLayer, &        ! nlt_bgc_DMSPd
          index_DMSConcLayer, &          ! nlt_bgc_DMS
          index_nonreactiveConcLayer, &  ! nlt_bgc_PON
          index_humicsConcLayer          ! nlt_bgc_hum

     ! indexes of bio tracers with types in tracer array
     integer, dimension(:), allocatable :: &
          index_algaeConc, &                       ! nt_bgc_N
          index_algalCarbon, &                     ! nt_bgc_C
          index_algalChlorophyll, &                ! nt_bgc_chl
          index_DOCConc, &                         ! nt_bgc_DOC
          index_DONConc, &                         ! nt_bgc_DON
          index_DICConc, &                         ! nt_bgc_DIC
          index_dissolvedIronConc, &               ! nt_bgc_Fed
          index_particulateIronConc, &             ! nt_bgc_Fep
          index_verticalAerosolsConc, &            ! nt_zaero
          index_algaeConcLayer, &                  ! nlt_bgc_N
          index_algalCarbonLayer, &                ! nlt_bgc_C
          index_algalChlorophyllLayer, &           ! nlt_bgc_chl
          index_DOCConcLayer, &                    ! nlt_bgc_DOC
          index_DONConcLayer, &                    ! nlt_bgc_DON
          index_DICConcLayer, &                    ! nlt_bgc_DIC
          index_dissolvedIronConcLayer, &          ! nlt_bgc_Fed
          index_particulateIronConcLayer, &        ! nlt_bgc_Fep
          index_verticalAerosolsConcLayer, &       ! nlt_zaero
          index_verticalAerosolsConcShortwave, &   ! nlt_zaero_sw
          index_LayerIndexToDataArray, &           ! relates nlt to data
          index_LayerIndexToBioIndex               ! relates nlt to nt

  end type ciceTracerObjectType

  type(ciceTracerObjectType), private :: ciceTracerObject

  ! warnings string kind
  integer, parameter :: strKINDWarnings = char_len_long

contains

!-----------------------------------------------------------------------
! Initialize Column Physics Package
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_init_column_physics_package_parameters
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 18th March 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_init_column_physics_package_parameters(domain)

    type(domain_type), intent(inout) :: domain

    logical, pointer :: &
         config_use_column_package

    call MPAS_pool_get_config(domain % configs, "config_use_column_packa
    if (config_use_column_package) then

       ! set non activated variable pointers to other memory
       call init_column_non_activated_pointers(domain)

       ! initialize the column package tracer object
       call init_column_tracer_object(domain, ciceTracerObject)

       ! initialize the column package parameters
       call init_column_package_parameters(domain, ciceTracerObject)

    endif

  end subroutine seaice_init_column_physics_package_parameters

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_init_column_physics_package_variables
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 18th March 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_init_column_physics_package_variables(domain, clock)

    type(domain_type), intent(inout) :: domain

    type (MPAS_Clock_type), intent(in) :: &
         clock !< Input:

    logical, pointer :: &
         config_use_column_package, &
         config_do_restart, &
         config_use_column_biogeochemistry, &
         config_use_column_shortwave

    call MPAS_pool_get_config(domain % configs, "config_use_column_packa
    call MPAS_pool_get_config(domain % configs, "config_use_column_bioge

    if (config_use_column_package) then

       ! initialize level ice tracers
       call init_column_level_ice_tracers(domain)

       ! initialize the itd thickness classes
       call init_column_itd(domain)

       ! initialize thermodynamic tracer profiles
       call init_column_thermodynamic_profiles(domain)

       ! initialize biogoechemistry profiles
       if (config_use_column_biogeochemistry) &
            call init_column_biogeochemistry_profiles(domain, ciceTracer

       ! history variables
       call init_column_history_variables(domain)

       ! shortwave
       call MPAS_pool_get_config(domain % configs, "config_do_restart", 
       call MPAS_pool_get_config(domain % configs, "config_use_column_sh
       if (config_do_restart .and. config_use_column_shortwave) &
            call seaice_init_column_shortwave(domain, clock)

    endif

  end subroutine seaice_init_column_physics_package_variables

!-----------------------------------------------------------------------
! column package initialization routine wrappers
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_itd
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 5th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_itd(domain)

    use ice_colpkg, only: colpkg_init_itd

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: &
         block

    type(MPAS_pool_type), pointer :: &
         initial

    real(kind=RKIND), dimension(:), pointer :: &
         categoryThicknessLimits

    integer, pointer :: &
         nCategories

    logical :: &
         abortFlag

    character(len=strKIND) :: &
         abortMessage

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nCate

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "initial", initial)

       call MPAS_pool_get_array(initial, "categoryThicknessLimits", cate

       abortFlag = .false.
       abortMessage = ""

       call colpkg_init_itd(&
            nCategories, &
            categoryThicknessLimits, &
            abortFlag, &
            abortMessage)

       ! code abort
       if (abortFlag) then
          call mpas_log_write("init_column_itd: "//trim(abortMessage), m
       endif

       block => block % next
    end do

  end subroutine init_column_itd

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_thermo
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 5th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_thermodynamic_profiles(domain)

    use ice_colpkg, only: &
         colpkg_init_thermo, &
         colpkg_liquidus_temperature

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: &
         block

    type(MPAS_pool_type), pointer :: &
         initial

    integer, pointer :: &
         nCellsSolve, &
         nIceLayers

    integer :: &
         iCell, &
         iIceLayer

    real(kind=RKIND), dimension(:), allocatable :: &
         initialSalinityProfileVertical

    real(kind=RKIND), dimension(:,:), pointer :: &
         initialSalinityProfile, &
         initialMeltingTemperatureProfile

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve", n
       call MPAS_pool_get_dimension(block % dimensions, "nIceLayers", nI

       allocate(initialSalinityProfileVertical(1:nIceLayers+1))

       call colpkg_init_thermo(&
            nIceLayers, &
            initialSalinityProfileVertical)

       call MPAS_pool_get_subpool(block % structs, "initial", initial)

       call MPAS_pool_get_array(initial, "initialSalinityProfile", initi
       call MPAS_pool_get_array(initial, "initialMeltingTemperatureProfi

       do iCell = 1, nCellsSolve
          do iIceLayer = 1, nIceLayers + 1

             ! these profiles are not used by mushy
             initialSalinityProfile(iIceLayer,iCell)           = initial
             initialMeltingTemperatureProfile(iIceLayer,iCell) = &
                  colpkg_liquidus_temperature(initialSalinityProfileVert

          enddo ! iIceLayer
       enddo ! iCell

       deallocate(initialSalinityProfileVertical)

       block => block % next
    end do

  end subroutine init_column_thermodynamic_profiles

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_shortwave
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 5th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_init_column_shortwave(domain, clock)

    use ice_colpkg, only: &
         colpkg_init_orbit, &
         colpkg_get_warnings, &
         colpkg_clear_warnings

    use seaice_constants, only: &
         seaicePuny

    type(domain_type), intent(inout) :: domain

    type(MPAS_clock_type), intent(in) :: clock

    logical :: &
         abortFlag

    character(len=strKIND) :: &
         abortMessage

    type(block_type), pointer :: &
         block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         tracers, &
         shortwave, &
         atmos_coupling

    real(kind=RKIND), dimension(:), pointer :: &
         solarZenithAngleCosine, &
         albedoVisibleDirectCell, &
         albedoVisibleDiffuseCell, &
         albedoIRDirectCell, &
         albedoIRDiffuseCell, &
         albedoVisibleDirectArea, &
         albedoVisibleDiffuseArea, &
         albedoIRDirectArea, &
         albedoIRDiffuseArea, &
         bareIceAlbedoCell, &
         snowAlbedoCell, &
         pondAlbedoCell, &
         effectivePondAreaCell, &
         shortwaveScalingFactor, &
         shortwaveVisibleDirectDown, &
         shortwaveVisibleDiffuseDown, &
         shortwaveIRDirectDown, &
         shortwaveIRDiffuseDown

    real(kind=RKIND), dimension(:,:), pointer :: &
         albedoVisibleDirectCategory, &
         albedoVisibleDiffuseCategory, &
         albedoIRDirectCategory, &
         albedoIRDiffuseCategory, &
         bareIceAlbedoCategory, &
         snowAlbedoCategory, &
         pondAlbedoCategory, &
         effectivePondAreaCategory

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         iceAreaCategory

    integer, pointer :: &
         nCellsSolve, &
         nCategories

    integer :: &
         iCell, &
         iCategory

    character(len=strKIND), pointer :: &
         config_shortwave_type

    logical, pointer :: &
         config_do_restart

    character(len=strKINDWarnings), dimension(:), allocatable :: &
         warnings

    call MPAS_pool_get_config(domain % configs, "config_shortwave_type",
    call MPAS_pool_get_config(domain % configs, "config_do_restart", con

    if (trim(config_shortwave_type) == "dEdd") then

       abortFlag = .false.
       abortMessage = ""

       call colpkg_clear_warnings()
       call colpkg_init_orbit(&
            abortFlag, &
            abortMessage)
       call colpkg_get_warnings(warnings)
       call column_write_warnings(warnings)

       if (abortFlag) then
          call mpas_log_write("colpkg_init_orbit: "//trim(abortMessage),
      endif

    endif

    call column_radiation(&
         domain, &
         clock, &
         .true.)

    ! other shortwave initialization
    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "shortwave", shortwav
       call MPAS_pool_get_subpool(block % structs, "atmos_coupling", atm

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)

       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg

       call MPAS_pool_get_array(shortwave, "solarZenithAngleCosine", sol

       call MPAS_pool_get_array(shortwave, "albedoVisibleDirectCell", al
       call MPAS_pool_get_array(shortwave, "albedoVisibleDiffuseCell", a
       call MPAS_pool_get_array(shortwave, "albedoIRDirectCell", albedoI
       call MPAS_pool_get_array(shortwave, "albedoIRDiffuseCell", albedo
       call MPAS_pool_get_array(shortwave, "albedoVisibleDirectCategory"
       call MPAS_pool_get_array(shortwave, "albedoVisibleDiffuseCategory
       call MPAS_pool_get_array(shortwave, "albedoIRDirectCategory", alb
       call MPAS_pool_get_array(shortwave, "albedoIRDiffuseCategory", al

       call MPAS_pool_get_array(shortwave, "albedoVisibleDirectArea", al
       call MPAS_pool_get_array(shortwave, "albedoVisibleDiffuseArea", a
       call MPAS_pool_get_array(shortwave, "albedoIRDirectArea", albedoI
       call MPAS_pool_get_array(shortwave, "albedoIRDiffuseArea", albedo

       call MPAS_pool_get_array(shortwave, "bareIceAlbedoCell", bareIceA
       call MPAS_pool_get_array(shortwave, "snowAlbedoCell", snowAlbedoC
       call MPAS_pool_get_array(shortwave, "pondAlbedoCell", pondAlbedoC

       call MPAS_pool_get_array(shortwave, "bareIceAlbedoCategory", bare
       call MPAS_pool_get_array(shortwave, "snowAlbedoCategory", snowAlb
       call MPAS_pool_get_array(shortwave, "pondAlbedoCategory", pondAlb

       call MPAS_pool_get_array(shortwave, "effectivePondAreaCell", effe
       call MPAS_pool_get_array(shortwave, "effectivePondAreaCategory", 

       call MPAS_pool_get_array(shortwave, "shortwaveScalingFactor", sho

       call MPAS_pool_get_array(atmos_coupling, "shortwaveVisibleDirectD
       call MPAS_pool_get_array(atmos_coupling, "shortwaveVisibleDiffuse
       call MPAS_pool_get_array(atmos_coupling, "shortwaveIRDirectDown",
       call MPAS_pool_get_array(atmos_coupling, "shortwaveIRDiffuseDown"

       do iCell = 1, nCellsSolve

          albedoVisibleDirectCell(iCell)  = 0.0_RKIND
          albedoVisibleDiffuseCell(iCell) = 0.0_RKIND
          albedoIRDirectCell(iCell)       = 0.0_RKIND
          albedoIRDiffuseCell(iCell)      = 0.0_RKIND

          do iCategory = 1, nCategories

             ! aggregate albedos
             if (iceAreaCategory(1,iCategory,iCell) > seaicePuny) then

                albedoVisibleDirectCell(iCell)  = albedoVisibleDirectCel
                     albedoVisibleDirectCategory(iCategory,iCell)  * ice
                albedoVisibleDiffuseCell(iCell) = albedoVisibleDiffuseCe
                     albedoVisibleDiffuseCategory(iCategory,iCell) * ice
                albedoIRDirectCell(iCell)       = albedoIRDirectCell(iCe
                     albedoIRDirectCategory(iCategory,iCell)       * ice
                albedoIRDiffuseCell(iCell)      = albedoIRDiffuseCell(iC
                     albedoIRDiffuseCategory(iCategory,iCell)      * ice

                if (solarZenithAngleCosine(iCell) > seaicePuny) then ! s

                   bareIceAlbedoCell(iCell) = bareIceAlbedoCell(iCell) +
                        bareIceAlbedoCategory(iCategory,iCell) * iceArea
                   snowAlbedoCell(iCell)    = snowAlbedoCell(iCell)    +
                        snowAlbedoCategory(iCategory,iCell)    * iceArea
                   pondAlbedoCell(iCell)    = pondAlbedoCell(iCell)    +
                        pondAlbedoCategory(iCategory,iCell)    * iceArea

                endif

                effectivePondAreaCell(iCell) = effectivePondAreaCell(iCe
                     effectivePondAreaCategory(iCategory,iCell) * iceAre

             endif

          enddo ! iCategory

          ! Store grid box mean albedos and fluxes before scaling by aic
          albedoVisibleDirectArea(iCell)  = albedoVisibleDirectCell(iCel
          albedoVisibleDiffuseArea(iCell) = albedoVisibleDiffuseCell(iCe
          albedoIRDirectArea(iCell)       = albedoIRDirectCell(iCell)
          albedoIRDiffuseArea(iCell)      = albedoIRDiffuseCell(iCell)

          ! Save net shortwave for scaling factor in scale_factor
          if (.not. config_do_restart) then
             shortwaveScalingFactor(iCell) = &
                  shortwaveVisibleDirectDown(iCell)  * (1.0_RKIND - albe
                  shortwaveVisibleDiffuseDown(iCell) * (1.0_RKIND - albe
                  shortwaveIRDirectDown(iCell)       * (1.0_RKIND - albe
                  shortwaveIRDiffuseDown(iCell)      * (1.0_RKIND - albe
          endif

       enddo ! iCell

       block => block % next
    end do

  end subroutine seaice_init_column_shortwave

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_thermodynamic_tracers
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 5th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_thermodynamic_tracers(domain)

    use ice_colpkg, only: colpkg_init_trcr

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         tracers, &
         atmos_coupling, &
         ocean_coupling, &
         initial

    real(kind=RKIND), dimension(:), pointer :: &
         airTemperature, &
         seaFreezingTemperature

    real(kind=RKIND), dimension(:,:), pointer :: &
         initialSalinityProfile, &
         initialMeltingTemperatureProfile

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         surfaceTemperature, &
         iceEnthalpy, &
         snowEnthalpy

    integer, pointer :: &
         nCellsSolve, &
         nIceLayers, &
         nSnowLayers, &
         nCategories

    integer :: &
         iCell, &
         iCategory

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "atmos_coupling", atm
       call MPAS_pool_get_subpool(block % structs, "ocean_coupling", oce
       call MPAS_pool_get_subpool(block % structs, "initial", initial)

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)
       call MPAS_pool_get_dimension(mesh, "nIceLayers", nIceLayers)
       call MPAS_pool_get_dimension(mesh, "nSnowLayers", nSnowLayers)

       call MPAS_pool_get_array(atmos_coupling, "airTemperature", airTem

       call MPAS_pool_get_array(ocean_coupling, "seaFreezingTemperature"

       call MPAS_pool_get_array(initial, "initialSalinityProfile", initi
       call MPAS_pool_get_array(initial, "initialMeltingTemperatureProfi

       call MPAS_pool_get_array(tracers, "surfaceTemperature", surfaceTe
       call MPAS_pool_get_array(tracers, "iceEnthalpy", iceEnthalpy, 1)
       call MPAS_pool_get_array(tracers, "snowEnthalpy", snowEnthalpy, 1

       do iCell = 1, nCellsSolve
          do iCategory = 1, nCategories

             call colpkg_init_trcr(&
                  airTemperature(iCell), &
                  seaFreezingTemperature(iCell), &
                  initialSalinityProfile(:,iCell), &
                  initialMeltingTemperatureProfile(:,iCell), &
                  surfaceTemperature(1,iCategory,iCell), &
                  nIceLayers, &
                  nSnowLayers, &
                  iceEnthalpy(:,iCategory,iCell), &
                  snowEnthalpy(:,iCategory,iCell))

          enddo ! iCategory
       enddo ! iCell

       block => block % next
    end do

  end subroutine init_column_thermodynamic_tracers

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_level_ice_tracers
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 6th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_level_ice_tracers(domain)

    type(domain_type), intent(inout) :: domain

    logical, pointer :: &
         config_use_level_ice, &
         config_do_restart

    type(block_type), pointer :: &
         block

    type(MPAS_pool_type), pointer :: &
         tracers

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         levelIceArea, &
         levelIceVolume

    call MPAS_pool_get_config(domain % configs, "config_use_level_ice", 
    call MPAS_pool_get_config(domain % configs, "config_do_restart", con

    if (config_use_level_ice .and. .not. config_do_restart) then

       block => domain % blocklist
       do while (associated(block))

          call MPAS_pool_get_subpool(block % structs, "tracers", tracers

          call MPAS_pool_get_array(tracers, "levelIceArea", levelIceArea
          call MPAS_pool_get_array(tracers, "levelIceVolume", levelIceVo

          levelIceArea = 1.0_RKIND
          levelIceVolume = 1.0_RKIND

          block => block % next
       end do

    endif

  end subroutine init_column_level_ice_tracers

!-----------------------------------------------------------------------
! finalize
!-----------------------------------------------------------------------
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_finalize
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 29th October 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_column_finalize(domain)

    type(domain_type), intent(inout) :: domain

    call finalize_column_non_activated_pointers(domain)

  end subroutine seaice_column_finalize

!-----------------------------------------------------------------------
! runtime
!-----------------------------------------------------------------------
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_predynamics_time_integration
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 6th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_column_predynamics_time_integration(domain, clock, i

    type(domain_type), intent(inout) :: domain

    type(MPAS_clock_type), intent(in) :: clock

    integer, intent(inout) :: ierr

    logical, pointer :: &
         config_use_column_package, &
         config_use_column_shortwave, &
         config_use_column_vertical_thermodynamics, &
         config_use_column_biogeochemistry, &
         config_use_column_itd_thermodynamics, &
         config_calc_surface_temperature, &
         config_use_vertical_tracers

    real(kind=RKIND), pointer :: &
         config_dt

    call MPAS_pool_get_config(domain % configs, "config_use_column_packa

    if (config_use_column_package) then

       call MPAS_pool_get_config(domain % configs, "config_use_column_sh
       call MPAS_pool_get_config(domain % configs, "config_use_column_ve
                                                    config_use_column_ve
       call MPAS_pool_get_config(domain % configs, "config_use_column_bi
       call MPAS_pool_get_config(domain % configs, "config_use_column_it
       call MPAS_pool_get_config(domain % configs, "config_calc_surface_
       call MPAS_pool_get_config(domain % configs, "config_use_vertical_

       call MPAS_pool_get_config(domain % configs, "config_dt", config_d

       !----------------------------------------------------------------
       ! Scale radiation fields
       !----------------------------------------------------------------

       call mpas_timer_start("Column shortwave prep")
       if (config_use_column_shortwave .and. config_calc_surface_tempera
            call column_prep_radiation(domain)
       call mpas_timer_stop("Column shortwave prep")

       !----------------------------------------------------------------
       ! Vertical thermodynamics
       !----------------------------------------------------------------

       call mpas_timer_start("Column vertical thermodynamics")
       if (config_use_column_vertical_thermodynamics) &
            call column_vertical_thermodynamics(domain, clock, ierr)
       call mpas_timer_stop("Column vertical thermodynamics")
       if (config_use_column_vertical_thermodynamics .and. ierr > 0) ret

       !----------------------------------------------------------------
       ! Biogeochemistry
       !----------------------------------------------------------------

       call mpas_timer_start("Column biogeochemistry")
       if (config_use_column_biogeochemistry) &
            call column_biogeochemistry(domain, ierr)
       call mpas_timer_stop("Column biogeochemistry")
       if (config_use_column_biogeochemistry .and. ierr > 0) return

       !----------------------------------------------------------------
       ! ITD thermodynamics
       !----------------------------------------------------------------

       call mpas_timer_start("Column ITD thermodynamics")
       if (config_use_column_itd_thermodynamics) &
            call column_itd_thermodynamics(domain, clock, ierr)
       call mpas_timer_stop("Column ITD thermodynamics")
       if (config_use_column_itd_thermodynamics .and. ierr > 0) return

       !----------------------------------------------------------------
       ! Update the aggregated state variables
       !----------------------------------------------------------------

       call mpas_timer_start("Column predyn update state")
       call seaice_column_update_state(domain, "thermodynamics", config_
       call mpas_timer_stop("Column predyn update state")

       !----------------------------------------------------------------
       ! Separate vertical snow and ice tracers for advection
       !----------------------------------------------------------------

       call mpas_timer_start("Column separate snow/ice tracers")
       if (config_use_vertical_tracers) &
            call column_separate_snow_ice_tracers(domain)
       call mpas_timer_stop("Column separate snow/ice tracers")

    endif

  end subroutine seaice_column_predynamics_time_integration

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_dynamics_time_integration
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 6th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_column_dynamics_time_integration(domain, clock, ierr

    type(domain_type), intent(inout) :: domain

    type(MPAS_clock_type), intent(in) :: clock

    integer, intent(inout) :: ierr

    logical, pointer :: &
         config_use_column_package, &
         config_use_column_ridging, &
         config_use_vertical_tracers

    type(MPAS_pool_type), pointer :: &
         velocitySolver

    real(kind=RKIND), pointer :: &
         dynamicsTimeStep

    call MPAS_pool_get_config(domain % configs, "config_use_column_packa

    if (config_use_column_package) then

       call MPAS_pool_get_config(domain % configs, "config_use_column_ri
       call MPAS_pool_get_config(domain % configs, "config_use_vertical_

       call MPAS_pool_get_subpool(domain % blocklist % structs, "velocit
       call MPAS_pool_get_array(velocitySolver, "dynamicsTimeStep", dyna

       !----------------------------------------------------------------
       ! Combine vertical snow and ice tracers
       !----------------------------------------------------------------

       call mpas_timer_start("Column combine snow/ice tracers")
       if (config_use_vertical_tracers) &
            call column_combine_snow_ice_tracers(domain)
       call mpas_timer_stop("Column combine snow/ice tracers")

       !----------------------------------------------------------------
       ! Ridging
       !----------------------------------------------------------------

       call mpas_timer_start("Column ridging")
       if (config_use_column_ridging) &
            call column_ridging(domain, ierr)
       call mpas_timer_stop("Column ridging")
       if (config_use_column_ridging .and. ierr > 0) return

       !----------------------------------------------------------------
       ! Update the aggregated state variables
       !----------------------------------------------------------------

       call mpas_timer_start("Column update state")
       call seaice_column_update_state(domain, "transport", dynamicsTime
       call mpas_timer_stop("Column update state")

    endif

  end subroutine seaice_column_dynamics_time_integration

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_postdynamics_time_integration
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 6th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_column_postdynamics_time_integration(domain, clock)

    type(domain_type), intent(inout) :: domain

    type(MPAS_clock_type), intent(in) :: clock

    logical, pointer :: &
         config_use_column_package, &
         config_use_column_shortwave

    call MPAS_pool_get_config(domain % configs, "config_use_column_packa

    if (config_use_column_package) then

       call MPAS_pool_get_config(domain % configs, "config_use_column_sh

       !----------------------------------------------------------------
       ! Shortwave radiation
       !----------------------------------------------------------------

       call mpas_timer_start("Column shortwave")
       if (config_use_column_shortwave) &
            call column_radiation(domain, clock, .false.)
       call mpas_timer_stop("Column shortwave")

       !----------------------------------------------------------------
       ! Coupling prep
       !----------------------------------------------------------------

       call mpas_timer_start("Column coupling prep")
       call seaice_column_coupling_prep(domain)
       call mpas_timer_stop("Column coupling prep")

    endif

  end subroutine seaice_column_postdynamics_time_integration

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  column_vertical_thermodynamics
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 20th January 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine column_vertical_thermodynamics(domain, clock, ierr)

    use ice_colpkg, only: &
         colpkg_step_therm1, &
         colpkg_clear_warnings, &
         colpkg_get_warnings

    use seaice_constants, only: &
         seaicePuny

    type(domain_type), intent(inout) :: domain

    type(MPAS_clock_type), intent(in) :: clock

    integer, intent(inout) :: ierr

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         icestate, &
         tracers, &
         tracers_aggregate, &
         velocity_solver, &
         atmos_coupling, &
         atmos_forcing, &
         alternative_atmos_forcing, &
         ocean_coupling, &
         drag, &
         melt_growth_rates, &
         atmos_fluxes, &
         ocean_fluxes, &
         shortwave, &
         ponds, &
         aerosols, &
         diagnostics

    ! configs
    real(kind=RKIND), pointer :: &
         config_dt

    logical, pointer :: &
         config_use_aerosols

    ! dimensions
    integer, pointer :: &
         nCellsSolve, &
         nCategories, &
         nIceLayers, &
         nSnowLayers, &
         nAerosols

    ! variables
    real(kind=RKIND), dimension(:), pointer :: &
         latCell, &
         iceAreaCellInitial, &
         iceAreaCell, &
         iceVolumeCell, &
         snowVolumeCell, &
         uVelocity, &
         vvelocity, &
         uAirVelocity, &
         vAirVelocity, &
         windSpeed, &
         airLevelHeight, &
         airSpecificHumidity, &
         airDensity, &
         airTemperature, &
         atmosReferenceTemperature2m, &
         atmosReferenceHumidity2m, &
         atmosReferenceSpeed10m, &
         airOceanDragCoefficientRatio, &
         oceanDragCoefficient, &
         oceanDragCoefficientSkin, &
         oceanDragCoefficientFloe, &
         oceanDragCoefficientKeel, &
         airDragCoefficient, &
         airDragCoefficientSkin, &
         airDragCoefficientFloe, &
         airDragCoefficientPond, &
         airDragCoefficientRidge, &
         dragFreeboard, &
         dragIceSnowDraft, &
         dragRidgeHeight, &
         dragRidgeSeparation, &
         dragKeelDepth, &
         dragKeelSeparation, &
         dragFloeLength, &
         dragFloeSeparation, &
         airStressForcingU, &
         airStressForcingV, &
         airStressCellU, &
         airStressCellV, &
         airPotentialTemperature, &
         seaSurfaceTemperature, &
         seaSurfaceSalinity, &
         seaFreezingTemperature, &
         oceanStressCellU, &
         oceanStressCellV, &
         freezingMeltingPotential, &
         lateralIceMeltFraction, &
         snowfallRate, &
         rainfallRate, &
         pondFreshWaterFlux, &
         surfaceHeatFlux, &
         surfaceConductiveFlux, &
         absorbedShortwaveFlux, &
         longwaveUp, &
         longwaveDown, &
         solarZenithAngleCosine, &
         sensibleHeatFlux, &
         latentHeatFlux, &
         evaporativeWaterFlux, &
         oceanFreshWaterFlux, &
         oceanSaltFlux, &
         oceanHeatFlux, &
         oceanShortwaveFlux, &
         surfaceIceMelt, &
         basalIceMelt, &
         lateralIceMelt, &
         snowMelt, &
         congelation, &
         snowiceFormation, &
         frazilFormation, &
         meltOnset, &
         freezeOnset, &
         oceanHeatFluxIceBottom

    real(kind=RKIND), dimension(:,:), pointer :: &
         iceAreaCategoryInitial, &
         iceVolumeCategoryInitial, &
         snowVolumeCategoryInitial, &
         surfaceShortwaveFlux, &
         interiorShortwaveFlux, &
         penetratingShortwaveFlux, &
         sensibleHeatFluxCategory, &
         latentHeatFluxCategory, &
         surfaceIceMeltCategory, &
         basalIceMeltCategory, &
         snowMeltCategory, &
         congelationCategory, &
         snowiceFormationCategory, &
         atmosAerosolFlux, &
         oceanAerosolFlux, &
         pondSnowDepthDifference, &
         pondLidMeltFluxFraction, &
         surfaceHeatFluxCategory, &
         surfaceConductiveFluxCategory, &
         latentHeatFluxCouple, &
         sensibleHeatFluxCouple, &
         surfaceHeatFluxCouple, &
         surfaceConductiveFluxCouple, &
         snowThicknessChangeCategory

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         iceAreaCategory, &
         iceVolumeCategory, &
         snowVolumeCategory, &
         surfaceTemperature, &
         levelIceArea, &
         levelIceVolume, &
         pondArea, &
         pondDepth, &
         pondLidThickness, &
         iceAge, &
         firstYearIceArea, &
         snowEnthalpy, &
         iceEnthalpy, &
         iceSalinity, &
         absorbedShortwaveIceLayer, &
         absorbedShortwaveSnowLayer, &
         snowScatteringAerosol, &
         snowBodyAerosol, &
         iceScatteringAerosol, &
         iceBodyAerosol

    integer, dimension(:), pointer :: &
         indexToCellID

    ! local
    integer :: &
         iCell, &
         iCategory, &
         iAerosol

    real(kind=RKIND), dimension(:,:,:), allocatable :: &
         specificSnowAerosol, &
         specificIceAerosol

    logical :: &
         northernHemisphereMask, &
         abortFlag

    character(len=strKIND) :: &
         abortMessage, &
         abortLocation

    real(kind=RKIND) :: &
         dayOfYear

    character(len=strKINDWarnings), dimension(:), allocatable :: &
         warnings

    ! day of year
    call get_day_of_year(clock, dayOfYear)

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "icestate", icestate)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", 
       call MPAS_pool_get_subpool(block % structs, "velocity_solver", ve
       call MPAS_pool_get_subpool(block % structs, "atmos_coupling", atm
       call MPAS_pool_get_subpool(block % structs, "atmos_forcing", atmo
       call MPAS_pool_get_subpool(block % structs, "alternative_atmos_fo
       call MPAS_pool_get_subpool(block % structs, "ocean_coupling", oce
       call MPAS_pool_get_subpool(block % structs, "drag", drag)
       call MPAS_pool_get_subpool(block % structs, "melt_growth_rates", 
       call MPAS_pool_get_subpool(block % structs, "atmos_fluxes", atmos
       call MPAS_pool_get_subpool(block % structs, "ocean_fluxes", ocean
       call MPAS_pool_get_subpool(block % structs, "shortwave", shortwav
       call MPAS_pool_get_subpool(block % structs, "ponds", ponds)
       call MPAS_pool_get_subpool(block % structs, "aerosols", aerosols)
       call MPAS_pool_get_subpool(block % structs, "diagnostics", diagno

       call MPAS_pool_get_config(block % configs, "config_dt", config_dt
       call MPAS_pool_get_config(block % configs, "config_use_aerosols",

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)
       call MPAS_pool_get_dimension(mesh, "nIceLayers", nIceLayers)
       call MPAS_pool_get_dimension(mesh, "nSnowLayers", nSnowLayers)
       call MPAS_pool_get_dimension(mesh, "nAerosols", nAerosols)

       call MPAS_pool_get_array(mesh, "latCell", latCell)
       call MPAS_pool_get_array(mesh, "indexToCellID", indexToCellID)

       call MPAS_pool_get_array(icestate, "iceAreaCellInitial", iceAreaC
       call MPAS_pool_get_array(icestate, "iceAreaCategoryInitial", iceA
       call MPAS_pool_get_array(icestate, "iceVolumeCategoryInitial", ic
       call MPAS_pool_get_array(icestate, "snowVolumeCategoryInitial", s

       call MPAS_pool_get_array(tracers_aggregate, "iceAreaCell", iceAre
       call MPAS_pool_get_array(tracers_aggregate, "iceVolumeCell", iceV
       call MPAS_pool_get_array(tracers_aggregate, "snowVolumeCell", sno

       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg
       call MPAS_pool_get_array(tracers, "iceVolumeCategory", iceVolumeC
       call MPAS_pool_get_array(tracers, "snowVolumeCategory", snowVolum
       call MPAS_pool_get_array(tracers, "surfaceTemperature", surfaceTe
       call MPAS_pool_get_array(tracers, "snowEnthalpy", snowEnthalpy, 1
       call MPAS_pool_get_array(tracers, "iceEnthalpy", iceEnthalpy, 1)
       call MPAS_pool_get_array(tracers, "iceSalinity", iceSalinity, 1)
       call MPAS_pool_get_array(tracers, "levelIceArea", levelIceArea, 1
       call MPAS_pool_get_array(tracers, "levelIceVolume", levelIceVolum
       call MPAS_pool_get_array(tracers, "pondArea", pondArea, 1)
       call MPAS_pool_get_array(tracers, "pondDepth", pondDepth, 1)
       call MPAS_pool_get_array(tracers, "pondLidThickness", pondLidThic
       call MPAS_pool_get_array(tracers, "iceAge", iceAge, 1)
       call MPAS_pool_get_array(tracers, "firstYearIceArea", firstYearIc
       call MPAS_pool_get_array(tracers, "snowScatteringAerosol", snowSc
       call MPAS_pool_get_array(tracers, "snowBodyAerosol", snowBodyAero
       call MPAS_pool_get_array(tracers, "iceScatteringAerosol", iceScat
       call MPAS_pool_get_array(tracers, "iceBodyAerosol", iceBodyAeroso

       call MPAS_pool_get_array(velocity_solver, "uVelocity", uVelocity)
       call MPAS_pool_get_array(velocity_solver, "vVelocity", vVelocity)
       call MPAS_pool_get_array(velocity_solver, "airStressCellU", airSt
       call MPAS_pool_get_array(velocity_solver, "airStressCellV", airSt
       call MPAS_pool_get_array(velocity_solver, "oceanStressCellU", oce
       call MPAS_pool_get_array(velocity_solver, "oceanStressCellV", oce

       call MPAS_pool_get_array(atmos_coupling, "uAirVelocity", uAirVelo
       call MPAS_pool_get_array(atmos_coupling, "vAirVelocity", vAirVelo
       call MPAS_pool_get_array(atmos_coupling, "airLevelHeight", airLev
       call MPAS_pool_get_array(atmos_coupling, "airSpecificHumidity", a
       call MPAS_pool_get_array(atmos_coupling, "airDensity", airDensity
       call MPAS_pool_get_array(atmos_coupling, "airTemperature", airTem
       call MPAS_pool_get_array(atmos_coupling, "airPotentialTemperature
       call MPAS_pool_get_array(atmos_coupling, "snowfallRate", snowfall
       call MPAS_pool_get_array(atmos_coupling, "rainfallRate", rainfall
       call MPAS_pool_get_array(atmos_coupling, "longwaveDown", longwave
       call MPAS_pool_get_array(atmos_coupling, "atmosReferenceTemperatu
       call MPAS_pool_get_array(atmos_coupling, "atmosReferenceHumidity2
       call MPAS_pool_get_array(atmos_coupling, "atmosReferenceSpeed10m"

       call MPAS_pool_get_array(atmos_forcing, "windSpeed", windSpeed)

       call MPAS_pool_get_array(alternative_atmos_forcing, "latentHeatFl
       call MPAS_pool_get_array(alternative_atmos_forcing, "sensibleHeat
       call MPAS_pool_get_array(alternative_atmos_forcing, "surfaceHeatF
       call MPAS_pool_get_array(alternative_atmos_forcing, "surfaceCondu
       call MPAS_pool_get_array(alternative_atmos_forcing, "airStressFor
       call MPAS_pool_get_array(alternative_atmos_forcing, "airStressFor

       call MPAS_pool_get_array(ocean_coupling, "seaSurfaceTemperature",
       call MPAS_pool_get_array(ocean_coupling, "seaSurfaceSalinity", se
       call MPAS_pool_get_array(ocean_coupling, "freezingMeltingPotentia
       call MPAS_pool_get_array(ocean_coupling, "seaFreezingTemperature"

       call MPAS_pool_get_array(drag, "airOceanDragCoefficientRatio", ai
       call MPAS_pool_get_array(drag, "oceanDragCoefficient", oceanDragC
       call MPAS_pool_get_array(drag, "oceanDragCoefficientSkin", oceanD
       call MPAS_pool_get_array(drag, "oceanDragCoefficientFloe", oceanD
       call MPAS_pool_get_array(drag, "oceanDragCoefficientKeel", oceanD
       call MPAS_pool_get_array(drag, "airDragCoefficient", airDragCoeff
       call MPAS_pool_get_array(drag, "airDragCoefficientSkin", airDragC
       call MPAS_pool_get_array(drag, "airDragCoefficientFloe", airDragC
       call MPAS_pool_get_array(drag, "airDragCoefficientPond", airDragC
       call MPAS_pool_get_array(drag, "airDragCoefficientRidge", airDrag
       call MPAS_pool_get_array(drag, "dragFreeboard", dragFreeboard)
       call MPAS_pool_get_array(drag, "dragIceSnowDraft", dragIceSnowDra
       call MPAS_pool_get_array(drag, "dragRidgeHeight", dragRidgeHeight
       call MPAS_pool_get_array(drag, "dragRidgeSeparation", dragRidgeSe
       call MPAS_pool_get_array(drag, "dragKeelDepth", dragKeelDepth)
       call MPAS_pool_get_array(drag, "dragKeelSeparation", dragKeelSepa
       call MPAS_pool_get_array(drag, "dragFloeLength", dragFloeLength)
       call MPAS_pool_get_array(drag, "dragFloeSeparation", dragFloeSepa

       call MPAS_pool_get_array(melt_growth_rates, "lateralIceMeltFracti
       call MPAS_pool_get_array(melt_growth_rates, "surfaceIceMelt", sur
       call MPAS_pool_get_array(melt_growth_rates, "surfaceIceMeltCatego
       call MPAS_pool_get_array(melt_growth_rates, "basalIceMelt", basal
       call MPAS_pool_get_array(melt_growth_rates, "basalIceMeltCategory
       call MPAS_pool_get_array(melt_growth_rates, "lateralIceMelt", lat
       call MPAS_pool_get_array(melt_growth_rates, "snowMelt", snowMelt)
       call MPAS_pool_get_array(melt_growth_rates, "snowMeltCategory", s
       call MPAS_pool_get_array(melt_growth_rates, "congelation", congel
       call MPAS_pool_get_array(melt_growth_rates, "congelationCategory"
       call MPAS_pool_get_array(melt_growth_rates, "snowiceFormation", s
       call MPAS_pool_get_array(melt_growth_rates, "snowiceFormationCate
       call MPAS_pool_get_array(melt_growth_rates, "snowThicknessChangeC
       call MPAS_pool_get_array(melt_growth_rates, "frazilFormation", fr

       call MPAS_pool_get_array(atmos_fluxes, "surfaceHeatFlux", surface
       call MPAS_pool_get_array(atmos_fluxes, "surfaceHeatFluxCategory",
       call MPAS_pool_get_array(atmos_fluxes, "surfaceConductiveFlux", s
       call MPAS_pool_get_array(atmos_fluxes, "surfaceConductiveFluxCate
       call MPAS_pool_get_array(atmos_fluxes, "longwaveUp", longwaveUp)
       call MPAS_pool_get_array(atmos_fluxes, "sensibleHeatFlux", sensib
       call MPAS_pool_get_array(atmos_fluxes, "sensibleHeatFluxCategory"
       call MPAS_pool_get_array(atmos_fluxes, "latentHeatFlux", latentHe
       call MPAS_pool_get_array(atmos_fluxes, "latentHeatFluxCategory", 
       call MPAS_pool_get_array(atmos_fluxes, "evaporativeWaterFlux", ev

       call MPAS_pool_get_array(ocean_fluxes, "oceanFreshWaterFlux", oce
       call MPAS_pool_get_array(ocean_fluxes, "oceanSaltFlux", oceanSalt
       call MPAS_pool_get_array(ocean_fluxes, "oceanHeatFlux", oceanHeat
       call MPAS_pool_get_array(ocean_fluxes, "oceanShortwaveFlux", ocea
       call MPAS_pool_get_array(ocean_fluxes, "oceanHeatFluxIceBottom", 

       call MPAS_pool_get_array(shortwave, "surfaceShortwaveFlux", surfa
       call MPAS_pool_get_array(shortwave, "interiorShortwaveFlux", inte
       call MPAS_pool_get_array(shortwave, "penetratingShortwaveFlux", p
       call MPAS_pool_get_array(shortwave, "absorbedShortwaveFlux", abso
       call MPAS_pool_get_array(shortwave, "absorbedShortwaveIceLayer", 
       call MPAS_pool_get_array(shortwave, "absorbedShortwaveSnowLayer",
       call MPAS_pool_get_array(shortwave, "solarZenithAngleCosine", sol

       call MPAS_pool_get_array(aerosols, "atmosAerosolFlux", atmosAeros
       call MPAS_pool_get_array(aerosols, "oceanAerosolFlux", oceanAeros

       call MPAS_pool_get_array(ponds, "pondFreshWaterFlux", pondFreshWa
       call MPAS_pool_get_array(ponds, "pondSnowDepthDifference", pondSn
       call MPAS_pool_get_array(ponds, "pondLidMeltFluxFraction", pondLi

       call MPAS_pool_get_array(diagnostics, "meltOnset", meltOnset)
       call MPAS_pool_get_array(diagnostics, "freezeOnset", freezeOnset)

       ! aerosols
       if (config_use_aerosols) then

          allocate(specificSnowAerosol(nAerosols, 2, nCategories))
          allocate(specificIceAerosol(nAerosols, 2, nCategories))

       else

          allocate(specificSnowAerosol(1, 1, 1))
          allocate(specificIceAerosol(1, 1, 1))
          specificSnowAerosol = 0.0_RKIND
          specificIceAerosol  = 0.0_RKIND

       endif

       ! loop over cells
       do iCell = 1, nCellsSolve

          ! initial state values
          iceAreaCellInitial(iCell) = iceAreaCell(iCell)

          do iCategory = 1, nCategories

             iceAreaCategoryInitial(iCategory,iCell) = iceAreaCategory(1
             iceVolumeCategoryInitial(iCategory,iCell) = iceVolumeCatego
             snowVolumeCategoryInitial(iCategory,iCell) = snowVolumeCate

          enddo ! iCategory

          ! aerosol
          if (config_use_aerosols) then

             do iCategory = 1, nCategories
                do iAerosol = 1, nAerosols

                   specificSnowAerosol(iAerosol, 1, iCategory) = &
                        snowScatteringAerosol(iAerosol,iCategory,iCell) 
                   specificSnowAerosol(iAerosol, 2, iCategory) = &
                        snowBodyAerosol(iAerosol,iCategory,iCell)       

                   specificIceAerosol(iAerosol, 1, iCategory) = &
                        iceScatteringAerosol(iAerosol,iCategory,iCell)  
                   specificIceAerosol(iAerosol, 2, iCategory) = &
                        iceBodyAerosol(iAerosol,iCategory,iCell)        

                enddo ! iAerosol
             enddo ! iCategory

          end if

          ! hemisphere mask
          if (latCell(iCell) > 0.0_RKIND) then
             northernHemisphereMask = .true.
          else
             northernHemisphereMask = .false.
          endif

          abortFlag = .false.
          abortMessage = ""

          call colpkg_clear_warnings()
          call colpkg_step_therm1(&
               config_dt, &
               nCategories, &
               nIceLayers, &
               nSnowLayers, &
               nAerosols, &
               iceAreaCategoryInitial(:,iCell), &
               iceVolumeCategoryInitial(:,iCell), &
               snowVolumeCategoryInitial(:,iCell), &
               iceAreaCell(iCell), &
               iceAreaCategory(1,:,iCell), &
               iceVolumeCell(iCell), &
               iceVolumeCategory(1,:,iCell), &
               snowVolumeCell(iCell), &
               snowVolumeCategory(1,:,iCell), &
               uVelocity(iCell), &
               vVelocity(iCell), &
               surfaceTemperature(1,:,iCell), &
               snowEnthalpy(:,:,iCell), &
               iceEnthalpy(:,:,iCell), &
               iceSalinity(:,:,iCell), &
               levelIceArea(1,:,iCell), &
               levelIceVolume(1,:,iCell), &
               pondArea(1,:,iCell), &
               pondDepth(1,:,iCell), &
               pondLidThickness(1,:,iCell), &
               iceAge(1,:,iCell), &
               firstYearIceArea(1,:,iCell), &
               specificSnowAerosol(:,:,:), &
               specificIceAerosol(:,:,:), &
               uAirVelocity(iCell), &
               vAirVelocity(iCell), &
               windSpeed(iCell), &
               airLevelHeight(iCell), &
               airSpecificHumidity(iCell), &
               airDensity(iCell), &
               airTemperature(iCell), &
               atmosReferenceTemperature2m(iCell), &
               atmosReferenceHumidity2m(iCell), &
               atmosReferenceSpeed10m(iCell), &
               airOceanDragCoefficientRatio(iCell), &
               oceanDragCoefficient(iCell), &
               oceanDragCoefficientSkin(iCell), &
               oceanDragCoefficientFloe(iCell), &
               oceanDragCoefficientKeel(iCell), &
               airDragCoefficient(iCell), &
               airDragCoefficientSkin(iCell), &
               airDragCoefficientFloe(iCell), &
               airDragCoefficientPond(iCell), &
               airDragCoefficientRidge(iCell), &
               dragFreeboard(iCell), &
               dragIceSnowDraft(iCell), &
               dragRidgeHeight(iCell), &
               dragRidgeSeparation(iCell), &
               dragKeelDepth(iCell), &
               dragKeelSeparation(iCell), &
               dragFloeLength(iCell), &
               dragFloeSeparation(iCell), &
               airStressForcingU(iCell), &
               airStressForcingV(iCell), &
               airStressCellU(iCell), &
               airStressCellV(iCell), &
               airPotentialTemperature(iCell), &
               seaSurfaceTemperature(iCell), &
               seaSurfaceSalinity(iCell), &
               seaFreezingTemperature(iCell), &
               oceanStressCellU(iCell), &
               oceanStressCellV(iCell), &
               oceanHeatFluxIceBottom(iCell), &
               freezingMeltingPotential(iCell), &
               lateralIceMeltFraction(iCell), &
               snowfallRate(iCell), &
               rainfallRate(iCell), &
               pondFreshWaterFlux(iCell), &
               surfaceHeatFlux(iCell), &
               surfaceHeatFluxCategory(:,iCell), &
               surfaceConductiveFlux(iCell), &
               surfaceConductiveFluxCategory(:,iCell), &
               surfaceShortwaveFlux(:,iCell), &
               interiorShortwaveFlux(:,iCell), &
               penetratingShortwaveFlux(:,iCell), &
               absorbedShortwaveFlux(iCell), &
               longwaveUp(iCell), &
               absorbedShortwaveSnowLayer(:,:,iCell), &
               absorbedShortwaveIceLayer(:,:,iCell), &
               longwaveDown(iCell), &
               solarZenithAngleCosine(iCell), &
               sensibleHeatFlux(iCell), &
               sensibleHeatFluxCategory(:,iCell), &
               latentHeatFlux(iCell), &
               latentHeatFluxCategory(:,iCell), &
               evaporativeWaterFlux(iCell), &
               oceanFreshWaterFlux(iCell), &
               oceanSaltFlux(iCell), &
               oceanHeatFlux(iCell), &
               oceanShortwaveFlux(iCell), &
               latentHeatFluxCouple(:,iCell), &
               sensibleHeatFluxCouple(:,iCell), &
               surfaceHeatFluxCouple(:,iCell), &
               surfaceConductiveFluxCouple(:,iCell), &
               atmosAerosolFlux(:,iCell), &
               oceanAerosolFlux(:,iCell), &
               pondSnowDepthDifference(:,iCell), &
               pondLidMeltFluxFraction(:,iCell), &
               surfaceIceMelt(iCell), &
               surfaceIceMeltCategory(:,iCell), &
               basalIceMelt(iCell), &
               basalIceMeltCategory(:,iCell), &
               lateralIceMelt(iCell), &
               snowMelt(iCell), &
               snowMeltCategory(:,iCell), &
               congelation(iCell), &
               congelationCategory(:,iCell), &
               snowiceFormation(iCell), &
               snowiceFormationCategory(:,iCell), &
               snowThicknessChangeCategory(:,iCell), &
               frazilFormation(iCell), &
               northernHemisphereMask, &
               .not. northernHemisphereMask, &
               meltOnset(iCell), &
               freezeOnset(iCell), &
               dayOfYear, &
               abortFlag, &
               abortMessage)
          call colpkg_get_warnings(warnings)
          call column_write_warnings(warnings)

          ! code abort
          if (abortFlag) then
             call mpas_log_write("column_vertical_thermodynamics: "//tri
             call mpas_log_write("iCell: $i", messageType=MPAS_LOG_ERR, 
             ierr = SEAICE_ERROR_COL_VERT_THERM
             call seaice_critical_error_write_block(domain, block)
             return
          endif

          ! aerosol
          if (config_use_aerosols) then

             do iCategory = 1, nCategories
                do iAerosol = 1, nAerosols

                   if (snowVolumeCategory(1,iCategory,iCell) > seaicePun
                        specificSnowAerosol(iAerosol, :, iCategory) = &
                        specificSnowAerosol(iAerosol, :, iCategory) / sn

                   if (iceVolumeCategory(1,iCategory,iCell) > seaicePuny
                        specificIceAerosol(iAerosol, :, iCategory)  = &
                        specificIceAerosol(iAerosol, :, iCategory)  / ic

                   snowScatteringAerosol(iAerosol,iCategory,iCell) = spe
                   snowBodyAerosol(iAerosol,iCategory,iCell)       = spe

                   iceScatteringAerosol(iAerosol,iCategory,iCell)  = spe
                   iceBodyAerosol(iAerosol,iCategory,iCell)        = spe

                enddo ! iAerosol
             enddo ! iCategory

          endif

       enddo ! iCell

       ! aerosols
       deallocate(specificSnowAerosol)
       deallocate(specificIceAerosol)

       block => block % next
    end do

  end subroutine column_vertical_thermodynamics

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  column_itd_thermodynamics
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 21th January 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine column_itd_thermodynamics(domain, clock, ierr)

    use ice_colpkg, only: &
         colpkg_step_therm2, &
         colpkg_get_warnings, &
         colpkg_clear_warnings

    type(domain_type), intent(inout) :: domain

    type(MPAS_clock_type), intent(in) :: clock

    integer, intent(inout) :: ierr

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         icestate, &
         tracers, &
         tracers_aggregate, &
         atmos_coupling, &
         ocean_coupling, &
         ocean_fluxes, &
         melt_growth_rates, &
         ponds, &
         biogeochemistry, &
         initial, &
         diagnostics, &
         aerosols

    ! configs
    real(kind=RKIND), pointer :: &
         config_dt

    logical, pointer :: &
         config_update_ocean_fluxes, &
         config_use_column_biogeochemistry

    ! dimensions
    integer, pointer :: &
         nCellsSolve, &
         nCategories, &
         nIceLayers, &
         nSnowLayers, &
         nAerosols, &
         nBioLayers

    ! variables
    real(kind=RKIND), dimension(:), pointer :: &
         openWaterArea, &
         iceAreaCell, &
         seaFreezingTemperature, &
         seaSurfaceSalinity, &
         lateralIceMeltFraction, &
         lateralIceMelt, &
         freezingMeltingPotential, &
         frazilFormation, &
         rainfallRate, &
         pondFreshWaterFlux, &
         oceanFreshWaterFlux, &
         oceanSaltFlux, &
         oceanHeatFlux, &
         freezeOnset, &
         categoryThicknessLimits, &
         biologyGrid, &
         verticalGrid, &
         interfaceBiologyGrid, &
         zSalinityFlux, &
         frazilGrowthDiagnostic

    real(kind=RKIND), dimension(:,:), pointer :: &
         iceAreaCategoryInitial, &
         iceVolumeCategoryInitial, &
         oceanAerosolFlux, &
         oceanBioFluxes, &
         oceanBioConcentrations, &
         initialSalinityProfile

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         iceAreaCategory, &
         iceVolumeCategory, &
         snowVolumeCategory

    integer, dimension(:,:), pointer :: &
         newlyFormedIce

    integer, dimension(:), pointer :: &
         indexToCellID

    ! local
    integer :: &
         iCell, &
         iCategory, &
         iBioTracers, &
         iBioData

    logical, dimension(:), allocatable :: &
         newlyFormedIceLogical

    real(kind=RKIND), dimension(:), allocatable :: &
         oceanBioConcentrationsUsed

    logical :: &
         abortFlag, &
         setGetPhysicsTracers, &
         setGetBGCTracers

    character(len=strKIND) :: &
         abortMessage, &
         abortLocation

    real(kind=RKIND) :: &
         dayOfYear

    character(len=strKINDWarnings), dimension(:), allocatable :: &
         warnings

    ! day of year
    call get_day_of_year(clock, dayOfYear)

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "icestate", icestate)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", 
       call MPAS_pool_get_subpool(block % structs, "atmos_coupling", atm
       call MPAS_pool_get_subpool(block % structs, "ocean_coupling", oce
       call MPAS_pool_get_subpool(block % structs, "ocean_fluxes", ocean
       call MPAS_pool_get_subpool(block % structs, "melt_growth_rates", 
       call MPAS_pool_get_subpool(block % structs, "ponds", ponds)
       call MPAS_pool_get_subpool(block % structs, "biogeochemistry", bi
       call MPAS_pool_get_subpool(block % structs, "initial", initial)
       call MPAS_pool_get_subpool(block % structs, "diagnostics", diagno
       call MPAS_pool_get_subpool(block % structs, "aerosols", aerosols)

       call MPAS_pool_get_config(block % configs, "config_dt", config_dt
       call MPAS_pool_get_config(block % configs, "config_update_ocean_f
       call MPAS_pool_get_config(block % configs, "config_use_column_bio

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)
       call MPAS_pool_get_dimension(mesh, "nIceLayers", nIceLayers)
       call MPAS_pool_get_dimension(mesh, "nSnowLayers", nSnowLayers)
       call MPAS_pool_get_dimension(mesh, "nAerosols", nAerosols)
       call MPAS_pool_get_dimension(block % dimensions, "nBioLayers", nB

       call MPAS_pool_get_array(mesh, "indexToCellID", indexToCellID)

       call MPAS_pool_get_array(icestate, "iceAreaCategoryInitial", iceA
       call MPAS_pool_get_array(icestate, "iceVolumeCategoryInitial", ic
       call MPAS_pool_get_array(icestate, "openWaterArea", openWaterArea

       call MPAS_pool_get_array(tracers_aggregate, "iceAreaCell", iceAre

       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg
       call MPAS_pool_get_array(tracers, "iceVolumeCategory", iceVolumeC
       call MPAS_pool_get_array(tracers, "snowVolumeCategory", snowVolum

       call MPAS_pool_get_array(atmos_coupling, "rainfallRate", rainfall

       call MPAS_pool_get_array(ocean_coupling, "freezingMeltingPotentia
       call MPAS_pool_get_array(ocean_coupling, "seaFreezingTemperature"
       call MPAS_pool_get_array(ocean_coupling, "seaSurfaceSalinity", se

       call MPAS_pool_get_array(ocean_fluxes, "oceanFreshWaterFlux", oce
       call MPAS_pool_get_array(ocean_fluxes, "oceanSaltFlux", oceanSalt
       call MPAS_pool_get_array(ocean_fluxes, "oceanHeatFlux", oceanHeat

       call MPAS_pool_get_array(melt_growth_rates, "lateralIceMeltFracti
       call MPAS_pool_get_array(melt_growth_rates, "lateralIceMelt", lat
       call MPAS_pool_get_array(melt_growth_rates, "frazilFormation", fr
       call MPAS_pool_get_array(melt_growth_rates, "frazilGrowthDiagnost

       call MPAS_pool_get_array(ponds, "pondFreshWaterFlux", pondFreshWa

       call MPAS_pool_get_array(aerosols, "oceanAerosolFlux", oceanAeros

       call MPAS_pool_get_array(biogeochemistry, "newlyFormedIce", newly
       call MPAS_pool_get_array(biogeochemistry, "oceanBioFluxes", ocean
       call MPAS_pool_get_array(biogeochemistry, "oceanBioConcentrations
       call MPAS_pool_get_array(biogeochemistry, "biologyGrid", biologyG
       call MPAS_pool_get_array(biogeochemistry, "verticalGrid", vertica
       call MPAS_pool_get_array(biogeochemistry, "interfaceBiologyGrid",
       call MPAS_pool_get_array(biogeochemistry, "zSalinityFlux", zSalin

       call MPAS_pool_get_array(initial, "initialSalinityProfile", initi
       call MPAS_pool_get_array(initial, "categoryThicknessLimits", cate

       call MPAS_pool_get_array(diagnostics, "freezeOnset", freezeOnset)

       ! newly formed ice
       allocate(newlyFormedIceLogical(nCategories))
       allocate(oceanBioConcentrationsUsed(ciceTracerObject % nBioTracer

       setGetPhysicsTracers = .true.
       setGetBGCTracers     = config_use_column_biogeochemistry

       do iCell = 1, nCellsSolve

          ! newly formed ice
          do iCategory = 1, nCategories
             newlyFormedIceLogical(iCategory) = (newlyFormedIce(iCategor
          enddo ! iCategory

          ! read the required ocean concentration fields into the alloca
          do iBioTracers = 1, ciceTracerObject % nBioTracers
             iBioData = ciceTracerObject % index_LayerIndexToDataArray(i
             oceanBioConcentrationsUsed(iBioTracers) = oceanBioConcentra
          enddo ! iBioTracers

          ! set the category tracer array
          call set_cice_tracer_array_category(block, ciceTracerObject, i

          abortFlag = .false.
          abortMessage = ""

          call colpkg_clear_warnings()
          call colpkg_step_therm2(&
               config_dt, &
               nCategories, &
               nAerosols, &
               ciceTracerObject % nBioTracersLayer, &
               nIcelayers, &
               nSnowLayers, &
               categoryThicknessLimits(:), &
               nBioLayers, &
               iceAreaCategory(1,:,iCell), &
               iceVolumeCategory(1,:,iCell), &
               snowVolumeCategory(1,:,iCell), &
               iceAreaCategoryInitial(:,iCell), &
               iceVolumeCategoryInitial(:,iCell), &
               ciceTracerObject % tracerArrayCategory, & !trcrn
               openWaterArea(iCell), &
               iceAreaCell(iCell), &
               ciceTracerObject % parentIndex, & !trcr_depend
               ciceTracerObject % firstAncestorMask, & !trcr_base
               ciceTracerObject % ancestorNumber, & !n_trcr_strata
               ciceTracerObject % ancestorIndices, & !nt_strata
               seaFreezingTemperature(iCell), &
               seaSurfaceSalinity(iCell), &
               initialSalinityProfile(:,iCell), &
               lateralIceMeltFraction(iCell), &
               lateralIceMelt(iCell), &
               freezingMeltingPotential(iCell), &
               frazilFormation(iCell), &
               rainfallRate(iCell), &
               pondFreshWaterFlux(iCell), &
               oceanFreshWaterFlux(iCell), &
               oceanSaltFlux(iCell), &
               oceanHeatFlux(iCell), &
               config_update_ocean_fluxes, &
               biologyGrid(:), &
               verticalGrid(:), &
               interfaceBiologyGrid(:), &
               oceanAerosolFlux(:,iCell), &
               newlyFormedIceLogical(:), &
               zSalinityFlux(iCell), &
               oceanBioFluxes(:,iCell), &
               oceanBioConcentrationsUsed(:), &
               abortFlag, &
               abortMessage, &
               frazilGrowthDiagnostic(iCell), &
               freezeOnset(iCell), &
               dayOfYear)
          call colpkg_get_warnings(warnings)
          call column_write_warnings(warnings)

          ! update
          do iCategory = 1, nCategories
             newlyFormedIce(iCategory,iCell) = 0
             if (newlyFormedIceLogical(iCategory)) newlyFormedIce(iCateg
          enddo ! iCategory

          ! get category tracer array
          call get_cice_tracer_array_category(block, ciceTracerObject, i

          ! code abort
          if (abortFlag) then
             call mpas_log_write("column_itd_thermodynamics: "//trim(abo
             call mpas_log_write("iCell: $i", messageType=MPAS_LOG_ERR, 
             ierr = SEAICE_ERROR_COL_ITD_THERM
             call seaice_critical_error_write_block(domain, block)
             return
          endif

       enddo ! iCell

       ! newly formed ice
       deallocate(newlyFormedIceLogical)
       deallocate(oceanBioConcentrationsUsed)

       block => block % next
    end do

  end subroutine column_itd_thermodynamics

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  column_prep_radiation
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 21th January 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine column_prep_radiation(domain)

    use ice_colpkg, only: colpkg_prep_radiation

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         tracers, &
         tracers_aggregate, &
         atmos_coupling, &
         shortwave

    ! dimensions
    integer, pointer :: &
         nCellsSolve, &
         nCategories, &
         nIceLayers, &
         nSnowLayers

    ! variables
    real(kind=RKIND), dimension(:), pointer :: &
         iceAreaCell, &
         shortwaveVisibleDirectDown, &
         shortwaveVisibleDiffuseDown, &
         shortwaveIRDirectDown, &
         shortwaveIRDiffuseDown, &
         shortwaveScalingFactor, &
         albedoVisibleDirectArea, &
         albedoVisibleDiffuseArea, &
         albedoIRDirectArea, &
         albedoIRDiffuseArea

    real(kind=RKIND), dimension(:,:), pointer :: &
         surfaceShortwaveFlux, &
         interiorShortwaveFlux, &
         penetratingShortwaveFlux

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         iceAreaCategory, &
         shortwaveLayerPenetration, &
         absorbedShortwaveSnowLayer, &
         absorbedShortwaveIceLayer

    ! local
    integer :: &
         iCell

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", 
       call MPAS_pool_get_subpool(block % structs, "atmos_coupling", atm
       call MPAS_pool_get_subpool(block % structs, "shortwave", shortwav

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)
       call MPAS_pool_get_dimension(mesh, "nIceLayers", nIceLayers)
       call MPAS_pool_get_dimension(mesh, "nSnowLayers", nSnowLayers)

       call MPAS_pool_get_array(tracers_aggregate, "iceAreaCell", iceAre

       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg

       call MPAS_pool_get_array(atmos_coupling, "shortwaveVisibleDirectD
       call MPAS_pool_get_array(atmos_coupling, "shortwaveVisibleDiffuse
       call MPAS_pool_get_array(atmos_coupling, "shortwaveIRDirectDown",
       call MPAS_pool_get_array(atmos_coupling, "shortwaveIRDiffuseDown"

       call MPAS_pool_get_array(shortwave, "albedoVisibleDirectArea", al
       call MPAS_pool_get_array(shortwave, "albedoVisibleDiffuseArea", a
       call MPAS_pool_get_array(shortwave, "albedoIRDirectArea", albedoI
       call MPAS_pool_get_array(shortwave, "albedoIRDiffuseArea", albedo
       call MPAS_pool_get_array(shortwave, "shortwaveScalingFactor", sho
       call MPAS_pool_get_array(shortwave, "surfaceShortwaveFlux", surfa
       call MPAS_pool_get_array(shortwave, "interiorShortwaveFlux", inte
       call MPAS_pool_get_array(shortwave, "penetratingShortwaveFlux", p
       call MPAS_pool_get_array(shortwave, "shortwaveLayerPenetration", 
       call MPAS_pool_get_array(shortwave, "absorbedShortwaveSnowLayer",
       call MPAS_pool_get_array(shortwave, "absorbedShortwaveIceLayer", 

       do iCell = 1, nCellsSolve

          call colpkg_prep_radiation(&
               nCategories, &
               nIceLayers, &
               nSnowLayers, &
               iceAreaCell(iCell), &
               iceAreaCategory(1,:,iCell), &
               shortwaveVisibleDirectDown(iCell), &
               shortwaveVisibleDiffuseDown(iCell), &
               shortwaveIRDirectDown(iCell), &
               shortwaveIRDiffuseDown(iCell), &
               albedoVisibleDirectArea(iCell), &
               albedoVisibleDiffuseArea(iCell), &
               albedoIRDirectArea(iCell), &
               albedoIRDiffuseArea(iCell), &
               shortwaveScalingFactor(iCell), &
               surfaceShortwaveFlux(:,iCell), &
               interiorShortwaveFlux(:,iCell), &
               penetratingShortwaveFlux(:,iCell), &
               shortwaveLayerPenetration(:,:,iCell), &
               absorbedShortwaveSnowLayer(:,:,iCell), &
               absorbedShortwaveIceLayer(:,:,iCell))

       enddo ! iCell

       block => block % next
    end do

  end subroutine column_prep_radiation

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  column_radiation
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 21th January 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine column_radiation(domain, clock, lInitialization)

    use ice_colpkg, only: &
         colpkg_step_radiation, &
         colpkg_get_warnings, &
         colpkg_clear_warnings

    use seaice_constants, only: &
         pii

    type(domain_type), intent(inout) :: domain

    type(MPAS_clock_type), intent(in) :: clock

    logical, intent(in) :: &
         lInitialization

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         tracers, &
         atmos_coupling, &
         shortwave, &
         ponds, &
         aerosols, &
         biogeochemistry

    ! configs
    real(kind=RKIND), pointer :: &
         config_dt

    logical, pointer :: &
         config_use_shortwave_bioabsorption, &
         config_use_brine, &
         config_use_modal_aerosols, &
         config_use_zaerosols, &
         config_use_column_biogeochemistry

    ! dimensions
    integer, pointer :: &
         nCellsSolve, &
         nCategories, &
         nIceLayers, &
         nSnowLayers, &
         nAerosols, &
         nAlgae, &
         nBioLayers, &
         nzAerosols, &
         maxAerosolType

    ! variables
    real(kind=RKIND), dimension(:), pointer :: &
         latCell, &
         lonCell, &
         shortwaveVisibleDirectDown, &
         shortwaveVisibleDiffuseDown, &
         shortwaveIRDirectDown, &
         shortwaveIRDiffuseDown, &
         solarZenithAngleCosine, &
         snowfallRate, &
         verticalShortwaveGrid, &
         verticalGrid

    real(kind=RKIND), dimension(:,:), pointer :: &
         surfaceShortwaveFlux, &
         interiorShortwaveFlux, &
         penetratingShortwaveFlux, &
         bareIceAlbedoCategory, &
         snowAlbedoCategory, &
         pondAlbedoCategory, &
         effectivePondAreaCategory, &
         pondSnowDepthDifference, &
         pondLidMeltFluxFraction, &
         aerosolMassExtinctionCrossSection, &
         aerosolSingleScatterAlbedo, &
         aerosolAsymmetryParameter, &
         modalMassExtinctionCrossSection, &
         modalSingleScatterAlbedo, &
         modalAsymmetryParameter, &
         albedoVisibleDirectCategory, &
         albedoVisibleDiffuseCategory, &
         albedoIRDirectCategory, &
         albedoIRDiffuseCategory, &
         snowFractionCategory

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         iceAreaCategory, &
         iceVolumeCategory, &
         snowVolumeCategory, &
         surfaceTemperature, &
         levelIceArea, &
         pondArea, &
         pondDepth, &
         pondLidThickness, &
         shortwaveLayerPenetration, &
         absorbedShortwaveSnowLayer, &
         absorbedShortwaveIceLayer, &
         snowScatteringAerosol, &
         snowBodyAerosol, &
         iceScatteringAerosol, &
         iceBodyAerosol, &
         brineFraction, &
         modalBCabsorptionParameter, &
         bioTracerShortwave

    real(kind=RKIND), pointer :: &
         dayOfNextShortwaveCalculation ! needed for CESM like coupled si

    character(len=strKIND), pointer :: &
         config_calendar_type

    character(len=strKIND) :: &
         calendarType ! needed for CESM like coupled simulations

    ! aerosols array
    real(kind=RKIND), dimension(:,:), allocatable :: &
         aerosolsArray

    ! local
    integer :: &
         iCell, &
         iCategory, &
         iAerosol, &
         iTracer

    integer, dimension(:), allocatable :: &
         index_shortwaveAerosol

    real(kind=RKIND) :: &
         dayOfYear, &
         lonCellColumn

    integer :: &
         secondsIntoDay, &
         daysInYear

    logical :: &
         setGetPhysicsTracers, &
         setGetBGCTracers

    character(len=strKINDWarnings), dimension(:), allocatable :: &
         warnings

    ! day of year
    call get_day_of_year(clock, dayOfYear)

    ! seconds into day
    call get_seconds_into_day(clock, secondsIntoDay)

    ! get days in year
    call get_days_in_year(domain, clock, daysInYear)

    call MPAS_pool_get_config(domain % configs, "config_use_brine", conf
    call MPAS_pool_get_config(domain % configs, "config_use_shortwave_bi
    call MPAS_pool_get_config(domain % configs, "config_use_modal_aeroso
    call MPAS_pool_get_config(domain % configs, "config_use_zaerosols",c
    call MPAS_pool_get_config(domain % configs, "config_use_column_bioge

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "atmos_coupling", atm
       call MPAS_pool_get_subpool(block % structs, "shortwave", shortwav
       call MPAS_pool_get_subpool(block % structs, "ponds", ponds)
       call MPAS_pool_get_subpool(block % structs, "aerosols", aerosols)
       call MPAS_pool_get_subpool(block % structs, "biogeochemistry", bi

       call MPAS_pool_get_config(block % configs, "config_dt", config_dt

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)
       call MPAS_pool_get_dimension(mesh, "nIceLayers", nIceLayers)
       call MPAS_pool_get_dimension(mesh, "nSnowLayers", nSnowLayers)
       call MPAS_pool_get_dimension(mesh, "nAerosols", nAerosols)
       call MPAS_pool_get_dimension(block % dimensions, "nAlgae", nAlgae
       call MPAS_pool_get_dimension(block % dimensions, "nBioLayers", nB
       call MPAS_pool_get_dimension(block % dimensions, "nzAerosols", nz
       call MPAS_pool_get_dimension(block % dimensions, "maxAerosolType"

       call MPAS_pool_get_array(mesh, "latCell", latCell)
       call MPAS_pool_get_array(mesh, "lonCell", lonCell)

       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg
       call MPAS_pool_get_array(tracers, "iceVolumeCategory", iceVolumeC
       call MPAS_pool_get_array(tracers, "snowVolumeCategory", snowVolum
       call MPAS_pool_get_array(tracers, "surfaceTemperature", surfaceTe
       call MPAS_pool_get_array(tracers, "levelIceArea", levelIceArea, 1
       call MPAS_pool_get_array(tracers, "pondArea", pondArea, 1)
       call MPAS_pool_get_array(tracers, "pondDepth", pondDepth, 1)
       call MPAS_pool_get_array(tracers, "pondLidThickness", pondLidThic
       call MPAS_pool_get_array(tracers, "snowScatteringAerosol", snowSc
       call MPAS_pool_get_array(tracers, "snowBodyAerosol", snowBodyAero
       call MPAS_pool_get_array(tracers, "iceScatteringAerosol", iceScat
       call MPAS_pool_get_array(tracers, "iceBodyAerosol", iceBodyAeroso
       call MPAS_pool_get_array(tracers, "brineFraction", brineFraction,

       call MPAS_pool_get_array(atmos_coupling, "shortwaveVisibleDirectD
       call MPAS_pool_get_array(atmos_coupling, "shortwaveVisibleDiffuse
       call MPAS_pool_get_array(atmos_coupling, "shortwaveIRDirectDown",
       call MPAS_pool_get_array(atmos_coupling, "shortwaveIRDiffuseDown"
       call MPAS_pool_get_array(atmos_coupling, "snowfallRate", snowfall

       call MPAS_pool_get_array(shortwave, "dayOfNextShortwaveCalculatio
       call MPAS_pool_get_array(shortwave, "solarZenithAngleCosine", sol
       call MPAS_pool_get_array(shortwave, "albedoVisibleDirectCategory"
       call MPAS_pool_get_array(shortwave, "albedoVisibleDiffuseCategory
       call MPAS_pool_get_array(shortwave, "albedoIRDirectCategory", alb
       call MPAS_pool_get_array(shortwave, "albedoIRDiffuseCategory", al
       call MPAS_pool_get_array(shortwave, "surfaceShortwaveFlux", surfa
       call MPAS_pool_get_array(shortwave, "interiorShortwaveFlux", inte
       call MPAS_pool_get_array(shortwave, "penetratingShortwaveFlux", p
       call MPAS_pool_get_array(shortwave, "shortwaveLayerPenetration", 
       call MPAS_pool_get_array(shortwave, "absorbedShortwaveSnowLayer",
       call MPAS_pool_get_array(shortwave, "absorbedShortwaveIceLayer", 
       call MPAS_pool_get_array(shortwave, "bareIceAlbedoCategory", bare
       call MPAS_pool_get_array(shortwave, "snowAlbedoCategory", snowAlb
       call MPAS_pool_get_array(shortwave, "pondAlbedoCategory", pondAlb
       call MPAS_pool_get_array(shortwave, "effectivePondAreaCategory", 
       call MPAS_pool_get_array(shortwave, "snowFractionCategory", snowF

       call MPAS_pool_get_array(ponds, "pondSnowDepthDifference", pondSn
       call MPAS_pool_get_array(ponds, "pondLidMeltFluxFraction", pondLi

       call MPAS_pool_get_array(aerosols, "aerosolMassExtinctionCrossSec
       call MPAS_pool_get_array(aerosols, "aerosolSingleScatterAlbedo", 
       call MPAS_pool_get_array(aerosols, "aerosolAsymmetryParameter", a
       call MPAS_pool_get_array(aerosols, "modalMassExtinctionCrossSecti
       call MPAS_pool_get_array(aerosols, "modalSingleScatterAlbedo", mo
       call MPAS_pool_get_array(aerosols, "modalAsymmetryParameter", mod
       call MPAS_pool_get_array(aerosols, "modalBCabsorptionParameter", 

       call MPAS_pool_get_array(biogeochemistry, "bioTracerShortwave", b
       call MPAS_pool_get_array(biogeochemistry, "verticalShortwaveGrid"
       call MPAS_pool_get_array(biogeochemistry, "verticalGrid", vertica

       ! calendar type
       call MPAS_pool_get_config(block % configs, "config_calendar_type"
       if (trim(config_calendar_type) == "gregorian") then
          calendarType = "GREGORIAN"
       else
          calendarType = "GREGORIAN_NOLEAP"
       endif

       ! aerosols array
       allocate(aerosolsArray(4*nAerosols,nCategories))
       allocate(index_shortwaveAerosol(maxAerosolType))
       if (.not. config_use_column_biogeochemistry) then
          index_shortwaveAerosol(1:maxAerosolType) = 1
       else
          do iAerosol = 1, maxAerosolType
               index_shortwaveAerosol(iAerosol) =  ciceTracerObject % in
          enddo
       endif

       setGetPhysicsTracers = .true.
       setGetBGCTracers     = config_use_column_biogeochemistry

       do iCell = 1, nCellsSolve

          ! set aerosols array
          do iCategory = 1, nCategories
             do iAerosol = 1, nAerosols

                aerosolsArray(1+4*(iAerosol-1), iCategory) = snowScatter
                aerosolsArray(2+4*(iAerosol-1), iCategory) = snowBodyAer
                aerosolsArray(3+4*(iAerosol-1), iCategory) = iceScatteri
                aerosolsArray(4+4*(iAerosol-1), iCategory) = iceBodyAero

             enddo ! iAerosol
          enddo ! iCategory

          lonCellColumn = lonCell(iCell)
          if (lonCellColumn > pii) lonCellColumn = lonCellColumn - 2.0_R

          ! set the category tracer array
          call set_cice_tracer_array_category(block, ciceTracerObject, i

          call colpkg_clear_warnings()
          call colpkg_step_radiation(&
               config_dt, &
               nCategories, &
               nAlgae, &
               config_use_zaerosols, &
               nBioLayers, &
               ciceTracerObject % nTracers, &
               ciceTracerObject % nBioTracers, &
               ciceTracerObject % nBioTracersShortwave, &
               nIceLayers, &
               nSnowLayers, &
               nAerosols, &
               nzAerosols, &
               config_use_shortwave_bioabsorption, &
               ciceTracerObject % index_chlorophyllShortwave, &
               index_shortwaveAerosol, &
               verticalShortwaveGrid(:), &
               verticalGrid(:), &
               brineFraction(1,:,iCell), &
               iceAreaCategory(1,:,iCell), &
               iceVolumeCategory(1,:,iCell), &
               snowVolumeCategory(1,:,iCell), &
               surfaceTemperature(1,:,iCell), &
               levelIceArea(1,:,iCell), &
               pondArea(1,:,iCell), &
               pondDepth(1,:,iCell), &
               pondLidThickness(1,:,iCell), &
               aerosolsArray, &
               bioTracerShortwave(:,:,iCell), &
               ciceTracerObject % tracerArrayCategory(:,:), &
               latCell(iCell), &
               lonCellColumn, &
               calendarType, &
               daysInYear, &
               dayOfNextShortwaveCalculation, &
               dayOfYear, &
               secondsIntoDay, &
               aerosolMassExtinctionCrossSection(:,:), &
               aerosolSingleScatterAlbedo(:,:), &
               aerosolAsymmetryParameter(:,:), &
               modalMassExtinctionCrossSection(:,:), &
               modalSingleScatterAlbedo(:,:), &
               modalAsymmetryParameter(:,:), &
               modalBCabsorptionParameter(:,:,:), &
               config_use_modal_aerosols, &
               shortwaveVisibleDirectDown(iCell), &
               shortwaveVisibleDiffuseDown(iCell), &
               shortwaveIRDirectDown(iCell), &
               shortwaveIRDiffuseDown(iCell), &
               solarZenithAngleCosine(iCell), &
               snowfallRate(iCell), &
               albedoVisibleDirectCategory(:,iCell), &
               albedoVisibleDiffuseCategory(:,iCell), &
               albedoIRDirectCategory(:,iCell), &
               albedoIRDiffuseCategory(:,iCell), &
               surfaceShortwaveFlux(:,iCell), &
               interiorShortwaveFlux(:,iCell), &
               penetratingShortwaveFlux(:,iCell), &
               shortwaveLayerPenetration(:,:,iCell), &
               absorbedShortwaveSnowLayer(:,:,iCell), &
               absorbedShortwaveIceLayer(:,:,iCell), &
               bareIceAlbedoCategory(:,iCell), &
               snowAlbedoCategory(:,iCell), &
               pondAlbedoCategory(:,iCell), &
               effectivePondAreaCategory(:,iCell), &
               snowFractionCategory(:,iCell), &
               pondSnowDepthDifference(:,iCell), &
               pondLidMeltFluxFraction(:,iCell), &
               .false., &
               lInitialization)
          call colpkg_get_warnings(warnings)
          call column_write_warnings(warnings)

          ! set the category tracer array
          call get_cice_tracer_array_category(block, ciceTracerObject, i

       enddo ! iCell

       ! aerosols array
       deallocate(aerosolsArray)
       deallocate(index_shortwaveAerosol)

       block => block % next
    end do

  end subroutine column_radiation

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  column_ridging
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 21th January 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine column_ridging(domain, ierr)

    use ice_colpkg, only: &
         colpkg_step_ridge, &
         colpkg_get_warnings, &
         colpkg_clear_warnings

    type(domain_type), intent(inout) :: domain

    integer, intent(inout) :: ierr

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         icestate, &
         tracers, &
         tracers_aggregate, &
         ponds, &
         ocean_fluxes, &
         ridging, &
         aerosols, &
         biogeochemistry, &
         initial, &
         velocity_solver

    ! configs
    logical, pointer :: &
         config_use_column_biogeochemistry

    real(kind=RKIND), pointer :: &
         config_dt

    integer, pointer :: &
         config_dynamics_subcycle_number

    ! dimensions
    integer, pointer :: &
         nCellsSolve, &
         nCategories, &
         nIceLayers, &
         nSnowLayers, &
         nAerosols, &
         nBioLayers

    ! variables
    real(kind=RKIND), dimension(:), pointer :: &
         pondFreshWaterFlux, &
         oceanFreshWaterFlux, &
         oceanSaltFlux, &
         oceanHeatFlux, &
         iceAreaCell, &
         ridgeConvergence, &
         ridgeShear, &
         openWaterArea, &
         areaLossRidge, &
         areaGainRidge, &
         iceVolumeRidged, &
         openingRateRidge, &
         categoryThicknessLimits, &
         zSalinityFlux

    real(kind=RKIND), dimension(:,:), pointer :: &
         oceanAerosolFlux, &
         ridgeParticipationFunction, &
         ratioRidgeThicknessToIce, &
         fractionNewRidgeArea, &
         fractionNewRidgeVolume, &
         areaLossRidgeCategory, &
         areaGainRidgeCategory, &
         iceVolumeRidgedCategory, &
         raftingIceArea, &
         raftingIceVolume, &
         oceanBioFluxes

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         iceAreaCategory, &
         iceVolumeCategory, &
         snowVolumeCategory

    integer, dimension(:,:), pointer :: &
         newlyFormedIce

    integer, dimension(:), pointer :: &
         indexToCellID

    real(kind=RKIND), pointer :: &
         dynamicsTimeStep

    ! local
    integer :: &
         iCell, &
         iCategory

    logical, dimension(:), allocatable :: &
         newlyFormedIceLogical

    logical :: &
         abortFlag, &
         setGetPhysicsTracers, &
         setGetBGCTracers

    character(len=strKIND) :: &
         abortMessage, &
         abortLocation

    character(len=strKINDWarnings), dimension(:), allocatable :: &
         warnings

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", 
       call MPAS_pool_get_subpool(block % structs, "icestate", icestate)
       call MPAS_pool_get_subpool(block % structs, "ponds", ponds)
       call MPAS_pool_get_subpool(block % structs, "ocean_fluxes", ocean
       call MPAS_pool_get_subpool(block % structs, "ridging", ridging)
       call MPAS_pool_get_subpool(block % structs, "aerosols", aerosols)
       call MPAS_pool_get_subpool(block % structs, "biogeochemistry", bi
       call MPAS_pool_get_subpool(block % structs, "initial", initial)
       call MPAS_pool_get_subpool(block % structs, "velocity_solver", ve

       call MPAS_pool_get_config(block % configs, "config_dynamics_subcy
       call MPAS_pool_get_config(block % configs, "config_use_column_bio

       call MPAS_pool_get_array(velocity_solver, "dynamicsTimeStep", dyn

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)
       call MPAS_pool_get_dimension(mesh, "nIceLayers", nIceLayers)
       call MPAS_pool_get_dimension(mesh, "nSnowLayers", nSnowLayers)
       call MPAS_pool_get_dimension(mesh, "nAerosols", nAerosols)
       call MPAS_pool_get_dimension(block % dimensions, "nBioLayers", nB

       call MPAS_pool_get_array(mesh, "indexToCellID", indexToCellID)

       call MPAS_pool_get_array(tracers_aggregate, "iceAreaCell", iceAre

       call MPAS_pool_get_array(icestate, "openWaterArea", openWaterArea

       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg
       call MPAS_pool_get_array(tracers, "iceVolumeCategory", iceVolumeC
       call MPAS_pool_get_array(tracers, "snowVolumeCategory", snowVolum

       call MPAS_pool_get_array(ocean_fluxes, "oceanFreshWaterFlux", oce
       call MPAS_pool_get_array(ocean_fluxes, "oceanSaltFlux", oceanSalt
       call MPAS_pool_get_array(ocean_fluxes, "oceanHeatFlux", oceanHeat

       call MPAS_pool_get_array(ridging, "ridgeConvergence", ridgeConver
       call MPAS_pool_get_array(ridging, "ridgeShear", ridgeShear)
       call MPAS_pool_get_array(ridging, "areaLossRidge", areaLossRidge)
       call MPAS_pool_get_array(ridging, "areaGainRidge", areaGainRidge)
       call MPAS_pool_get_array(ridging, "iceVolumeRidged", iceVolumeRid
       call MPAS_pool_get_array(ridging, "openingRateRidge", openingRate
       call MPAS_pool_get_array(ridging, "ridgeParticipationFunction", r
       call MPAS_pool_get_array(ridging, "ratioRidgeThicknessToIce", rat
       call MPAS_pool_get_array(ridging, "fractionNewRidgeArea", fractio
       call MPAS_pool_get_array(ridging, "fractionNewRidgeVolume", fract
       call MPAS_pool_get_array(ridging, "areaLossRidgeCategory", areaLo
       call MPAS_pool_get_array(ridging, "areaGainRidgeCategory", areaGa
       call MPAS_pool_get_array(ridging, "iceVolumeRidgedCategory", iceV
       call MPAS_pool_get_array(ridging, "raftingIceArea", raftingIceAre
       call MPAS_pool_get_array(ridging, "raftingIceVolume", raftingIceV

       call MPAS_pool_get_array(aerosols, "oceanAerosolFlux", oceanAeros

       call MPAS_pool_get_array(ponds, "pondFreshWaterFlux", pondFreshWa

       call MPAS_pool_get_array(biogeochemistry, "newlyFormedIce", newly
       call MPAS_pool_get_array(biogeochemistry, "oceanBioFluxes", ocean
       call MPAS_pool_get_array(biogeochemistry, "zSalinityFlux", zSalin

       call MPAS_pool_get_array(initial, "categoryThicknessLimits", cate

       ! newly formed ice
       allocate(newlyFormedIceLogical(nCategories))

       setGetPhysicsTracers = .true.
       setGetBGCTracers     = config_use_column_biogeochemistry

       do iCell = 1, nCellsSolve

          ! newly formed ice
          do iCategory = 1, nCategories
             newlyFormedIceLogical(iCategory) = (newlyFormedIce(iCategor
          enddo ! iCategory

          ! set the category tracer array
          call set_cice_tracer_array_category(block, ciceTracerObject, i

          abortFlag = .false.
          abortMessage = ""

          call colpkg_clear_warnings()
          call colpkg_step_ridge(&
               dynamicsTimeStep, &
               config_dynamics_subcycle_number, &
               nIceLayers, &
               nSnowLayers, &
               nBioLayers, &
               nCategories, &
               categoryThicknessLimits, &
               ridgeConvergence(iCell), &
               ridgeShear(iCell), &
               iceAreaCategory(1,:,iCell), &
               ciceTracerObject % tracerArrayCategory, & ! trcrn
               iceVolumeCategory(1,:,iCell), &
               snowVolumeCategory(1,:,iCell), &
               openWaterArea(iCell), &
               ciceTracerObject % parentIndex, & ! trcr_depend
               ciceTracerObject % firstAncestorMask, & ! trcr_base
               ciceTracerObject % ancestorNumber, & ! n_trcr_strata
               ciceTracerObject % ancestorIndices, & ! nt_strata
               areaLossRidge(iCell), &
               areaGainRidge(iCell), &
               iceVolumeRidged(iCell), &
               openingRateRidge(iCell), &
               pondFreshWaterFlux(iCell), &
               oceanFreshWaterFlux(iCell), &
               oceanHeatFlux(iCell), &
               nAerosols, &
               oceanAerosolFlux(:,iCell), &
               ridgeParticipationFunction(:,iCell), &
               ratioRidgeThicknessToIce(:,iCell), &
               fractionNewRidgeArea(:,iCell), &
               fractionNewRidgeVolume(:,iCell), &
               areaLossRidgeCategory(:,iCell), &
               areaGainRidgeCategory(:,iCell), &
               iceVolumeRidgedCategory(:,iCell), &
               raftingIceArea(:,iCell), &
               raftingIceVolume(:,iCell), &
               iceAreaCell(iCell), &
               oceanSaltFlux(iCell), &
               newlyFormedIceLogical(:), &
               zSalinityFlux(iCell), &
               oceanBioFluxes(:,iCell), &
               abortFlag, &
               abortMessage)
          call colpkg_get_warnings(warnings)
          call column_write_warnings(warnings)

          ! update
          do iCategory = 1, nCategories
             newlyFormedIce(iCategory,iCell) = 0
             if (newlyFormedIceLogical(iCategory)) newlyFormedIce(iCateg
          enddo ! iCategory

          ! get category tracer array
          call get_cice_tracer_array_category(block, ciceTracerObject, i

          ! code abort
          if (abortFlag) then
             call mpas_log_write("column_ridging: "//trim(abortMessage) 
             call mpas_log_write("iCell: $i", messageType=MPAS_LOG_ERR, 
             ierr = SEAICE_ERROR_COL_RIDGING
             call seaice_critical_error_write_block(domain, block)
             return
          endif

       enddo ! iCell

       ! newly formed ice
       deallocate(newlyFormedIceLogical)

       block => block % next
    end do

  end subroutine column_ridging

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  column_biogeochemistry
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 19th October 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine column_biogeochemistry(domain, ierr)

    use ice_colpkg, only: &
         colpkg_biogeochemistry, &
         colpkg_init_OceanConcArray, &
         colpkg_get_warnings, &
         colpkg_clear_warnings

    use seaice_constants, only: &
         seaicePuny

    type(domain_type), intent(inout) :: domain

    integer, intent(inout) :: ierr

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         biogeochemistry, &
         icestate, &
         tracers, &
         shortwave, &
         melt_growth_rates, &
         ocean_coupling, &
         atmos_coupling, &
         initial

    ! configs
    real(kind=RKIND), pointer :: &
         config_dt

    logical, pointer :: &
         config_use_brine, &
         config_use_skeletal_biochemistry, &
         config_use_column_biogeochemistry, &
         config_use_zaerosols, &
         config_use_vertical_tracers

    ! dimensions
    integer, pointer :: &
         nCellsSolve, &
         nCategories, &
         nIceLayers, &
         nSnowLayers, &
         nzAerosols, &
         nBioLayers, &
         nBioLayersP1, &
         nAlgae, &
         nDOC, &
         nDIC, &
         nDON, &
         nParticulateIron, &
         nDissolvedIron, &
         nZBGCTracers, &
         maxAlgaeType, &
         maxDOCType, &
         maxDICType, &
         maxDONType, &
         maxIronType, &
         maxBCType, &
         maxDustType, &
         maxAerosolType

    ! variables

    real(kind=RKIND), dimension(:), pointer :: &
         rayleighCriteriaReal, &
         netNitrateUptake, &
         netAmmoniumUptake, &
         totalVerticalSalinity, &
         netSpecificAlgalGrowthRate, &
         primaryProduction, &
         netBrineHeight, &
         biologyGrid, &
         interfaceBiologyGrid, &
         interfaceGrid, &
         verticalGrid, &
         seaSurfaceTemperature, &
         seaSurfaceSalinity, &
         snowfallRate, &
         zSalinityFlux, &
         zSalinityGDFlux, &
         oceanMixedLayerDepth, &
         totalSkeletalAlgae, &
         oceanNitrateConc, &
         oceanSilicateConc, &
         oceanAmmoniumConc, &
         oceanDMSConc, &
         oceanDMSPConc, &
         oceanHumicsConc, &
         openWaterArea, &
         totalChlorophyll

    real(kind=RKIND), dimension(:,:), pointer :: &
         iceAreaCategoryInitial, &
         iceVolumeCategoryInitial, &
         snowVolumeCategoryInitial, &
         iceThicknessCategoryInitial, &  !icestate
         brineBottomChange, &
         brineTopChange, &
         darcyVelocityBio, &
         snowIceBioFluxes, &
         atmosIceBioFluxes, &
         oceanBioConcentrations, &
         totalVerticalBiologyIce, &
         totalVerticalBiologySnow, &
         penetratingShortwaveFlux, &
         zSalinityIceDensity, &
         basalIceMeltCategory, &
         surfaceIceMeltCategory, &
         congelationCategory, &
         snowiceFormationCategory, &
         snowMeltCategory, &
         initialSalinityProfile, &
         atmosBioFluxes, &
         atmosBlackCarbonFlux, &
         atmosDustFlux, &
         oceanBioFluxes, &
         oceanAlgaeConc, &
         oceanDOCConc, &
         oceanDICConc, &
         oceanDONConc, &
         oceanParticulateIronConc, &
         oceanDissolvedIronConc, &
         oceanZAerosolConc, &
         bioShortwaveFluxCell

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         shortwaveLayerPenetration, &
         verticalNitrogenLosses, &
         bioPorosity, &
         bioTemperature, &
         bioDiffusivity, &
         bioPermeability, &
         bioShortwaveFlux, &
         iceAreaCategory, &    ! tracers  (1,ncat,ncell)
         iceVolumeCategory, &  ! tracers  (1,ncat,ncell)
         snowVolumeCategory, & ! tracers  (1,ncat,ncell)
         skeletalAlgaeConc

    integer, dimension(:,:), pointer :: &
         newlyFormedIce

    integer, dimension(:), pointer :: &
         indexToCellID

    ! local
    integer :: &
         iCell, &
         iTracers, &
         iBioTracers, &
         iCategory, &
         iAlgae, &
         iBioData, &
         iBioCount, &
         iSnowCount, &
         iIceCount, &
         indexj, &
         iBioLayers

    real(kind=RKIND), dimension(:), allocatable :: &
         oceanBioConcentrationsUsed

    logical, dimension(:), allocatable :: &
         newlyFormedIceLogical

    logical :: &
         abortFlag, &
         rayleighCriteria, &
         setGetPhysicsTracers, &
         setGetBGCTracers

    character(len=strKIND) :: &
         abortMessage, &
         abortLocation

    character(len=strKINDWarnings), dimension(:), allocatable :: &
         warnings

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "icestate", icestate)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "biogeochemistry", bi
       call MPAS_pool_get_subpool(block % structs, "shortwave", shortwav
       call MPAS_pool_get_subpool(block % structs, "atmos_coupling", atm
       call MPAS_pool_get_subpool(block % structs, "melt_growth_rates", 
       call MPAS_pool_get_subpool(block % structs, "ocean_coupling", oce
       call MPAS_pool_get_subpool(block % structs, "initial", initial)

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)
       call MPAS_pool_get_dimension(mesh, "nIceLayers", nIceLayers)
       call MPAS_pool_get_dimension(mesh, "nSnowLayers", nSnowLayers)
       call MPAS_pool_get_dimension(mesh, "nzAerosols", nzAerosols)
       call MPAS_pool_get_dimension(mesh, "nBioLayers", nBioLayers)
       call MPAS_pool_get_dimension(mesh, "nBioLayersP1", nBioLayersP1)
       call MPAS_pool_get_dimension(mesh, "nAlgae", nAlgae)
       call MPAS_pool_get_dimension(mesh, "nDOC", nDOC)
       call MPAS_pool_get_dimension(mesh, "nDIC", nDIC)
       call MPAS_pool_get_dimension(mesh, "nDON", nDON)
       call MPAS_pool_get_dimension(mesh, "nParticulateIron", nParticula
       call MPAS_pool_get_dimension(mesh, "nDissolvedIron", nDissolvedIr
       call MPAS_pool_get_dimension(mesh, "nZBGCTracers", nZBGCTracers)
       call MPAS_pool_get_dimension(mesh, "maxAlgaeType", maxAlgaeType)
       call MPAS_pool_get_dimension(mesh, "maxDOCType", maxDOCType)
       call MPAS_pool_get_dimension(mesh, "maxDICType", maxDICType)
       call MPAS_pool_get_dimension(mesh, "maxDONType", maxDONType)
       call MPAS_pool_get_dimension(mesh, "maxAerosolType", maxAerosolTy
       call MPAS_pool_get_dimension(mesh, "maxIronType", maxIronType)
       call MPAS_pool_get_dimension(mesh, "maxBCType", maxBCType)
       call MPAS_pool_get_dimension(mesh, "maxDustType", maxDustType)

       call MPAS_pool_get_array(mesh, "indexToCellID", indexToCellID)

       call MPAS_pool_get_config(block % configs, "config_dt", config_dt
       call MPAS_pool_get_config(block % configs, "config_use_brine", co
       call MPAS_pool_get_config(block % configs, "config_use_skeletal_b
       call MPAS_pool_get_config(block % configs, "config_use_column_bio
       call MPAS_pool_get_config(block % configs, "config_use_zaerosols"
       call MPAS_pool_get_config(block % configs, "config_use_vertical_t

       call MPAS_pool_get_array(biogeochemistry, "newlyFormedIce", newly
       call MPAS_pool_get_array(biogeochemistry, "netNitrateUptake", net
       call MPAS_pool_get_array(biogeochemistry, "netAmmoniumUptake", ne
       call MPAS_pool_get_array(biogeochemistry, "totalVerticalSalinity"
       call MPAS_pool_get_array(biogeochemistry, "totalChlorophyll", tot
       call MPAS_pool_get_array(biogeochemistry, "netSpecificAlgalGrowth
       call MPAS_pool_get_array(biogeochemistry, "primaryProduction", pr
       call MPAS_pool_get_array(biogeochemistry, "netBrineHeight", netBr
       call MPAS_pool_get_array(biogeochemistry, "brineBottomChange", br
       call MPAS_pool_get_array(biogeochemistry, "brineTopChange", brine
       call MPAS_pool_get_array(biogeochemistry, "bioPorosity", bioPoros
       call MPAS_pool_get_array(biogeochemistry, "rayleighCriteriaReal",
       call MPAS_pool_get_array(biogeochemistry, "biologyGrid", biologyG
       call MPAS_pool_get_array(biogeochemistry, "interfaceBiologyGrid",
       call MPAS_pool_get_array(biogeochemistry, "interfaceGrid", interf
       call MPAS_pool_get_array(biogeochemistry, "verticalGrid", vertica
       call MPAS_pool_get_array(biogeochemistry, "bioDiffusivity", bioDi
       call MPAS_pool_get_array(biogeochemistry, "bioPermeability", bioP
       call MPAS_pool_get_array(biogeochemistry, "bioShortwaveFlux", bio
       call MPAS_pool_get_array(biogeochemistry, "bioShortwaveFluxCell",
       call MPAS_pool_get_array(biogeochemistry, "darcyVelocityBio", dar
       call MPAS_pool_get_array(biogeochemistry, "snowIceBioFluxes", sno
       call MPAS_pool_get_array(biogeochemistry, "atmosIceBioFluxes", at
       call MPAS_pool_get_array(biogeochemistry, "oceanBioConcentrations
       call MPAS_pool_get_array(biogeochemistry, "totalVerticalBiologyIc
       call MPAS_pool_get_array(biogeochemistry, "totalVerticalBiologySn
       call MPAS_pool_get_array(biogeochemistry, "zSalinityIceDensity", 
       call MPAS_pool_get_array(biogeochemistry, "zSalinityFlux", zSalin
       call MPAS_pool_get_array(biogeochemistry, "zSalinityGDFlux", zSal
       call MPAS_pool_get_array(biogeochemistry, "atmosBioFluxes", atmos
       call MPAS_pool_get_array(biogeochemistry, "atmosBlackCarbonFlux",
       call MPAS_pool_get_array(biogeochemistry, "atmosDustFlux", atmosD
       call MPAS_pool_get_array(biogeochemistry, "oceanBioFluxes", ocean
       call MPAS_pool_get_array(biogeochemistry, "verticalNitrogenLosses
       call MPAS_pool_get_array(biogeochemistry, "bioTemperature", bioTe
       call MPAS_pool_get_array(biogeochemistry, "totalSkeletalAlgae", t
       call MPAS_pool_get_array(biogeochemistry, "oceanAlgaeConc",oceanA
       call MPAS_pool_get_array(biogeochemistry, "oceanDOCConc",oceanDOC
       call MPAS_pool_get_array(biogeochemistry, "oceanDICConc",oceanDIC
       call MPAS_pool_get_array(biogeochemistry, "oceanDONConc",oceanDON
       call MPAS_pool_get_array(biogeochemistry, "oceanParticulateIronCo
       call MPAS_pool_get_array(biogeochemistry, "oceanDissolvedIronConc
       call MPAS_pool_get_array(biogeochemistry, "oceanNitrateConc",ocea
       call MPAS_pool_get_array(biogeochemistry, "oceanSilicateConc",oce
       call MPAS_pool_get_array(biogeochemistry, "oceanAmmoniumConc",oce
       call MPAS_pool_get_array(biogeochemistry, "oceanDMSConc",oceanDMS
       call MPAS_pool_get_array(biogeochemistry, "oceanDMSPConc",oceanDM
       call MPAS_pool_get_array(biogeochemistry, "oceanHumicsConc",ocean
       call MPAS_pool_get_array(biogeochemistry, "oceanZAerosolConc",oce

       call MPAS_pool_get_array(ocean_coupling, "seaSurfaceTemperature",
       call MPAS_pool_get_array(ocean_coupling, "seaSurfaceSalinity", se
       call MPAS_pool_get_array(ocean_coupling, "oceanMixedLayerDepth", 

       call MPAS_pool_get_array(atmos_coupling, "snowfallRate", snowfall

       call MPAS_pool_get_array(icestate, "iceAreaCategoryInitial", iceA
       call MPAS_pool_get_array(icestate, "iceVolumeCategoryInitial", ic
       call MPAS_pool_get_array(icestate, "snowVolumeCategoryInitial", s
       call MPAS_pool_get_array(icestate, "iceThicknessCategoryInitial",
       call MPAS_pool_get_array(icestate, "openWaterArea", openWaterArea

       call MPAS_pool_get_array(shortwave, "penetratingShortwaveFlux", p
       call MPAS_pool_get_array(shortwave, "shortwaveLayerPenetration", 

       call MPAS_pool_get_array(melt_growth_rates, "basalIceMeltCategory
       call MPAS_pool_get_array(melt_growth_rates, "surfaceIceMeltCatego
       call MPAS_pool_get_array(melt_growth_rates, "congelationCategory"
       call MPAS_pool_get_array(melt_growth_rates, "snowiceFormationCate
       call MPAS_pool_get_array(melt_growth_rates, "snowMeltCategory", s

       call MPAS_pool_get_array(initial,"initialSalinityProfile",initial

       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg
       call MPAS_pool_get_array(tracers, "iceVolumeCategory", iceVolumeC
       call MPAS_pool_get_array(tracers, "snowVolumeCategory", snowVolum
       call MPAS_pool_get_array(tracers, "skeletalAlgaeConc", skeletalAl

       ! newly formed ice
       allocate(newlyFormedIceLogical(nCategories))
       allocate(oceanBioConcentrationsUsed(ciceTracerObject % nBioTracer

       setGetPhysicsTracers = .true.
       setGetBGCTracers     = config_use_column_biogeochemistry

       do iCell = 1, nCellsSolve

          ! newly formed ice
          do iCategory = 1, nCategories
             newlyFormedIceLogical(iCategory) = (newlyFormedIce(iCategor
          enddo ! iCategory
          rayleighCriteria = (rayleighCriteriaReal(iCell) > 0.5_RKIND)

          !update ocean concentrations fields and atmospheric fluxes int
#ifdef coupled
          call colpkg_init_OceanConcArray(&
               nZBGCTracers, &
               maxAlgaeType, &
               maxDONType, &
               maxDOCType, &
               maxDICType, &
               maxAerosolType, &
               maxIronType, &
               oceanNitrateConc(iCell), &
               oceanAmmoniumConc(iCell), &
               oceanSilicateConc(iCell),&
               oceanDMSPConc(iCell), &
               oceanDMSConc(iCell), &
               oceanAlgaeConc(:,iCell), &
               oceanDOCConc(:,iCell), &
               oceanDONConc(:,iCell), &
               oceanDICConc(:,iCell), &
               oceanDissolvedIronConc(:,iCell), &
               oceanParticulateIronConc(:,iCell), &
               oceanZAerosolConc(:,iCell), &
               oceanBioConcentrations(:,iCell), &
               oceanHumicsConc(iCell))
#else
          do iBioTracers = 1, maxBCType
             atmosBlackCarbonFlux(iBioTracers,iCell) =  1.e-12_RKIND
          enddo
          do iBioTracers = 1, maxDustType
             atmosDustFlux(iBioTracers,iCell) =  1.e-13_RKIND
          enddo
#endif
          atmosBioFluxes(:,:) = 0.0_RKIND
          if (config_use_zaerosols) then
             indexj = ciceTracerObject % index_verticalAerosolsConcLayer
             do iBioTracers = 1, maxBCType
                atmosBioFluxes(indexj -1 + iBioTracers,iCell) = atmosBla
             enddo
             do iBioTracers = maxBCType + 1, nzAerosols
                atmosBioFluxes(indexj -1 + iBioTracers, iCell) = atmosDu
             enddo
          endif

          do iBioTracers = 1, ciceTracerObject % nBioTracers
             iBioData = ciceTracerObject % index_LayerIndexToDataArray(i
             oceanBioConcentrationsUsed(iBioTracers) = oceanBioConcentra
          enddo ! iBioTracers

          abortFlag = .false.

          call set_cice_tracer_array_category(block, ciceTracerObject, i

          call colpkg_clear_warnings()
          call colpkg_biogeochemistry(&
               config_dt, &
               ciceTracerObject % nTracers, &
               ciceTracerObject % nBioTracers, &
               netNitrateUptake(iCell), &
               netAmmoniumUptake(iCell), &
               bioDiffusivity(:,:,iCell), &
               bioPermeability(:,:,iCell), &
               bioShortwaveFlux(:,:,iCell), &
               totalVerticalSalinity(iCell), &
               darcyVelocityBio(:,iCell), &
               netSpecificAlgalGrowthRate(iCell), &
               primaryProduction(iCell), &
               netBrineHeight(iCell), &
               brineBottomChange(:,iCell), &
               brineTopChange(:,iCell), &
               verticalNitrogenLosses(:,:,iCell), &
               snowIceBioFluxes(:,iCell), &
               atmosIceBioFluxes(:,iCell), &
               oceanBioConcentrationsUsed(:), &
               newlyFormedIceLogical(:), &
               shortwaveLayerPenetration(:,:,iCell), &
               bioPorosity(:,:,iCell), &
               bioTemperature(:,:,iCell), &
               totalVerticalBiologyIce(:,iCell), &
               totalVerticalBiologySnow(:,iCell), &
               totalChlorophyll(iCell), &
               penetratingShortwaveFlux(:,iCell), &
               rayleighCriteria, &
               zSalinityIceDensity(:,iCell), &
               zSalinityFlux(iCell), &
               zSalinityGDFlux(iCell), &
               biologyGrid, &
               interfaceBiologyGrid, &
               interfaceGrid, &
               verticalGrid, &
               nBioLayers, &
               nIceLayers, &
               nSnowLayers, &
               nAlgae, &
               nzAerosols, &
               nCategories, &
               nDOC, &
               nDIC, &
               nDON, &
               nDissolvedIron, &
               nParticulateIron, &
               basalIceMeltCategory(:,iCell), &
               surfaceIceMeltCategory(:,iCell), &
               congelationCategory(:,iCell), &
               snowiceFormationCategory(:,iCell), &
               seaSurfaceTemperature(iCell), &
               seaSurfaceSalinity(iCell), &
               snowfallRate(iCell), &
               snowMeltCategory(:,iCell), &
               oceanMixedLayerDepth(iCell), &
               initialSalinityProfile(:,iCell), &
               iceThicknessCategoryInitial(:,iCell), &
               oceanBioFluxes(:,iCell), &
               atmosBioFluxes(:,iCell), &
               iceAreaCategoryInitial(:,iCell), &
               iceVolumeCategoryInitial(:,iCell), &
               iceAreaCategory(1,:,iCell), &
               iceVolumeCategory(1,:,iCell), &
               snowVolumeCategory(1,:,iCell), &
               openWaterArea(iCell), &
               ciceTracerObject % tracerArrayCategory(:,:), &
               snowVolumeCategoryInitial(:,iCell), &
               config_use_skeletal_biochemistry, &
               maxAlgaeType, &
               nZBGCTracers, &
               abortFlag, &
               abortMessage)
          call colpkg_get_warnings(warnings)
          call column_write_warnings(warnings)

          ! code abort
          if (abortFlag) then
             call mpas_log_write("column_biogeochemistry: "//trim(abortM
             call mpas_log_write("iCell: $i", messageType=MPAS_LOG_CRIT,
             ierr = SEAICE_ERROR_COL_BGC
             call seaice_critical_error_write_block(domain, block)
             return
          endif

          call get_cice_tracer_array_category(block, ciceTracerObject, i

          ! update
          totalSkeletalAlgae(iCell) = 0.0_RKIND
          bioShortwaveFluxCell(:,iCell) = 0.0_RKIND

          do iCategory = 1, nCategories
             if (config_use_skeletal_biochemistry .and. iceAreaCategory(
                do iAlgae = 1, nAlgae
                   totalSkeletalAlgae(iCell) = totalSkeletalAlgae(iCell)
                        skeletalAlgaeConc(iAlgae,iCategory,iCell) * &
                        iceAreaCategory(1,iCategory,iCell)
                enddo
             endif
             if (config_use_vertical_tracers) then
                do iBioLayers = 1, nBioLayersP1
                   bioShortwaveFluxCell(iBioLayers,iCell) = bioShortwave
                        bioShortwaveFlux(iBioLayers,iCategory,iCell) * &
                        iceAreaCategory(1,iCategory,iCell)
                enddo
             endif
             newlyFormedIce(iCategory,iCell) = 0
             if (newlyFormedIceLogical(iCategory)) newlyFormedIce(iCateg
          enddo ! iCategory

          if (.not. rayleighCriteria) rayleighCriteriaReal(iCell) = 0.0_

       enddo ! iCell

       deallocate(newlyFormedIceLogical)
       deallocate(oceanBioConcentrationsUsed)

       block => block % next
    end do

  end subroutine column_biogeochemistry

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_day_of_year
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 20th January 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine get_day_of_year(clock, dayOfYear)

    type(MPAS_clock_type), intent(in) :: &
         clock

    real(kind=RKIND), intent(out) :: &
         dayOfYear

    type(MPAS_Time_type) :: &
         currentTime

    integer :: &
         dayOfYearInt, &
         ierr

    currentTime = MPAS_get_clock_time(clock, MPAS_NOW, ierr=ierr)

    call MPAS_get_time(currentTime, DoY=dayOfYearInt, ierr=ierr)

    dayOfYear = real(dayOfYearInt, RKIND)

  end subroutine get_day_of_year

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_seconds_into_day
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 4th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine get_seconds_into_day(clock, secondsIntoDay)

    type(MPAS_clock_type), intent(in) :: &
         clock

    integer, intent(out) :: &
         secondsIntoDay

    type(MPAS_Time_type) :: &
         currentTime

    integer :: &
         ierr, &
         hours, &
         minutes, &
         seconds

    currentTime = MPAS_get_clock_time(clock, MPAS_NOW, ierr=ierr)

    call MPAS_get_time(currentTime, H=hours, M=minutes, S=seconds, ierr=

    secondsIntoDay = hours * 3600 + minutes * 60 + seconds

  end subroutine get_seconds_into_day

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_days_in_year
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 4th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine get_days_in_year(domain, clock, daysInYear)

    type(domain_type), intent(in) :: domain

    type(MPAS_clock_type), intent(in) :: &
         clock

    integer, intent(out) :: &
         daysInYear

    type(MPAS_Time_type) :: &
         currentTime

    character(len=strKIND), pointer :: &
         config_calendar_type

    integer :: &
         ierr, &
         year

    currentTime = MPAS_get_clock_time(clock, MPAS_NOW, ierr=ierr)

    call MPAS_get_time(currentTime, YYYY=year, ierr=ierr)

    call MPAS_pool_get_config(domain % configs, "config_calendar_type", 

    select case (trim(config_calendar_type))
    case ("gregorian")
       if (isLeapYear(Year)) then
          daysInYear = sum(daysInMonthLeap)
       else
          daysInYear = sum(daysInMonth)
       endif
    case ("gregorian_noleap")
       daysInYear = sum(daysInMonth)
    end select

  end subroutine get_days_in_year

!-----------------------------------------------------------------------
! Other routines
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_update_state
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 31st March 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_column_update_state(domain, stateUpdateType, dt, ice

    type(domain_type), intent(inout) :: domain

    character(len=*), intent(in) :: &
         stateUpdateType

    real(kind=RKIND), intent(in) :: &
         dt, &
         iceAgeTimeOffset

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         tracers_aggregate, &
         diagnostics

    real(kind=RKIND), dimension(:), pointer :: &
         iceAreaCell, &
         iceVolumeCell, &
         iceAgeCell, &
         iceAreaTendency, &
         iceVolumeTendency, &
         iceAgeTendency

    integer, pointer :: &
         nCellsSolve

    integer :: &
         iCell

    logical, pointer :: &
         config_use_ice_age

    ! aggregate state variables
    call mpas_timer_start("Column aggregate")
    call seaice_column_aggregate(domain)
    call mpas_timer_stop("Column aggregate")

    ! get configs
    call MPAS_pool_get_config(domain % blocklist % configs, "config_use_

    ! compute thermodynamic area and volume tendencies
    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", 
       call MPAS_pool_get_subpool(block % structs, "diagnostics", diagno

       call MPAS_pool_get_dimension(tracers_aggregate, "nCellsSolve", nC

       call MPAS_pool_get_array(tracers_aggregate, "iceAreaCell", iceAre
       call MPAS_pool_get_array(tracers_aggregate, "iceVolumeCell", iceV
       call MPAS_pool_get_array(tracers_aggregate, "iceAgeCell", iceAgeC

       if (trim(stateUpdateType) == "transport") then

          call MPAS_pool_get_array(diagnostics, "iceAreaTendencyTranspor
          call MPAS_pool_get_array(diagnostics, "iceVolumeTendencyTransp
          call MPAS_pool_get_array(diagnostics, "iceAgeTendencyTransport

       else if (trim(stateUpdateType) == "thermodynamics") then

          call MPAS_pool_get_array(diagnostics, "iceAreaTendencyThermody
          call MPAS_pool_get_array(diagnostics, "iceVolumeTendencyThermo
          call MPAS_pool_get_array(diagnostics, "iceAgeTendencyThermodyn

       else

          call mpas_log_write("seaice_column_update_state: Unknown updat

       endif

       do iCell = 1, nCellsSolve

          iceAreaTendency(iCell)   = (iceAreaCell(iCell)   - iceAreaTend
          iceVolumeTendency(iCell) = (iceVolumeCell(iCell) - iceVolumeTe

          if (config_use_ice_age) then
             if (iceAgeTimeOffset > 0.0_RKIND) then

                if (iceAgeCell(iCell) > 0.0_RKIND) &
                     iceAgeTendency(iCell) = &
                          (iceAgeCell(iCell) - iceAgeTendency(iCell) - i

             else

                iceAgeTendency(iCell) = &
                     (iceAgeCell(iCell) - iceAgeTendency(iCell)) / dt

             endif
          endif

       enddo ! iCell

       block => block % next
    enddo

  end subroutine seaice_column_update_state

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_aggregate
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 6th March 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_column_aggregate(domain)

    use ice_colpkg, only: colpkg_aggregate

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         tracers, &
         tracers_aggregate, &
         icestate

    logical, pointer :: &
         config_use_column_biogeochemistry

    real(kind=RKIND), dimension(:), pointer :: &
         iceAreaCell, &
         iceVolumeCell, &
         snowVolumeCell, &
         openWaterArea

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         iceAreaCategory, &
         iceVolumeCategory, &
         snowVolumeCategory

    integer :: &
         iCell

    integer, pointer :: &
         nCellsSolve, &
         nCategories

    logical :: &
         setGetPhysicsTracers, &
         setGetBGCTracers

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "icestate", icestate)
       call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", 

       call MPAS_pool_get_config(block % configs, "config_use_column_bio

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)

       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg
       call MPAS_pool_get_array(tracers, "iceVolumeCategory", iceVolumeC
       call MPAS_pool_get_array(tracers, "snowVolumeCategory", snowVolum

       call MPAS_pool_get_array(tracers_aggregate, "iceAreaCell", iceAre
       call MPAS_pool_get_array(tracers_aggregate, "iceVolumeCell", iceV
       call MPAS_pool_get_array(tracers_aggregate, "snowVolumeCell", sno

       call MPAS_pool_get_array(icestate, "openWaterArea", openWaterArea

       setGetPhysicsTracers = .true.
       setGetBGCTracers     = config_use_column_biogeochemistry

       do iCell = 1, nCellsSolve

          ! set the category tracer array
          call set_cice_tracer_array_category(block, ciceTracerObject, i

          call colpkg_aggregate(&
               nCategories, &
               iceAreaCategory(1,:,iCell), &
               ciceTracerObject % tracerArrayCategory, & ! trcrn
               iceVolumeCategory(1,:,iCell), &
               snowVolumeCategory(1,:,iCell), &
               iceAreaCell(iCell), &
               ciceTracerObject % tracerArrayCell, & ! trcr
               iceVolumeCell(iCell), &
               snowVolumeCell(iCell), &
               openWaterArea(iCell), &
               ciceTracerObject % nTracers, &
               ciceTracerObject % parentIndex, & ! trcr_depend
               ciceTracerObject % firstAncestorMask, & ! trcr_base
               ciceTracerObject % ancestorNumber, & ! n_trcr_strata
               ciceTracerObject % ancestorIndices) ! nt_strata

          ! set the cell tracer array
          call get_cice_tracer_array_cell(block, ciceTracerObject, iCell

       enddo ! iCell

       block => block % next
    end do

  end subroutine seaice_column_aggregate

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_coupling_prep
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 6th April
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_column_coupling_prep(domain)

    use seaice_constants, only: &
         seaicePuny, &
         seaiceDensityFreshwater

    type(domain_type) :: domain

    type(block_type), pointer :: block

    logical, pointer :: &
         config_use_ocean_mixed_layer, &
         config_include_pond_freshwater_feedback, &
         config_use_column_biogeochemistry

    type(MPAS_pool_type), pointer :: &
         oceanCoupling, &
         diagnostics, &
         shortwave, &
         atmosCoupling, &
         tracers, &
         ponds, &
         oceanFluxes, &
         biogeochemistry, &
         mesh

    real(kind=RKIND), dimension(:), pointer :: &
         freezingMeltingPotential, &
         freezingMeltingPotentialInitial, &
         albedoVisibleDirectCell, &
         albedoVisibleDiffuseCell, &
         albedoIRDirectCell, &
         albedoIRDiffuseCell, &
         albedoVisibleDirectArea, &
         albedoVisibleDiffuseArea, &
         albedoIRDirectArea, &
         albedoIRDiffuseArea, &
         bareIceAlbedoCell, &
         snowAlbedoCell, &
         pondAlbedoCell, &
         solarZenithAngleCosine, &
         effectivePondAreaCell, &
         shortwaveScalingFactor, &
         shortwaveVisibleDirectDown, &
         shortwaveVisibleDiffuseDown, &
         shortwaveIRDirectDown, &
         shortwaveIRDiffuseDown, &
         pondFreshWaterFlux, &
         oceanFreshWaterFlux, &
         oceanSaltFlux, &
         oceanHeatFlux, &
         oceanShortwaveFlux, &
         oceanFreshWaterFluxArea, &
         oceanSaltFluxArea, &
         oceanHeatFluxArea, &
         oceanShortwaveFluxArea, &
         oceanNitrateFlux, &
         oceanSilicateFlux, &
         oceanAmmoniumFlux, &
         oceanDMSFlux, &
         oceanDMSPpFlux, &
         oceanDMSPdFlux, &
         oceanHumicsFlux, &
         oceanDustIronFlux

    real(kind=RKIND), dimension(:,:), pointer :: &
         albedoVisibleDirectCategory, &
         albedoVisibleDiffuseCategory, &
         albedoIRDirectCategory, &
         albedoIRDiffuseCategory, &
         bareIceAlbedoCategory, &
         snowAlbedoCategory, &
         pondAlbedoCategory, &
         effectivePondAreaCategory, &
         oceanBioFluxes, &
         oceanAlgaeFlux, &
         oceanDOCFlux, &
         oceanDICFlux, &
         oceanDONFlux, &
         oceanParticulateIronFlux, &
         oceanDissolvedIronFlux

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         iceAreaCategory

    real(kind=RKIND), pointer :: &
         config_dt

    integer, pointer :: &
         nCellsSolve, &
         nCategories, &
         nZBGCTracers, &
         maxAlgaeType, &
         maxDOCType, &
         maxDICType, &
         maxDONType, &
         maxIronType, &
         maxBCType, &
         maxDustType, &
         maxAerosolType

    integer :: &
         iCell, &
         iCategory, &
         iBioTracers, &
         iBioData

    real(kind=RKIND), dimension(:), allocatable :: &
         oceanBioFluxesAll

    call MPAS_pool_get_config(domain % configs, "config_use_ocean_mixed_
    call MPAS_pool_get_config(domain % configs, "config_dt", config_dt)
    call MPAS_pool_get_config(domain % configs, "config_include_pond_fre
    call MPAS_pool_get_config(domain % configs, "config_use_column_bioge

    if (config_use_ocean_mixed_layer) &
         call seaice_column_ocean_mixed_layer(domain)

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "ocean_coupling", oce
       call MPAS_pool_get_subpool(block % structs, "diagnostics", diagno
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "shortwave", shortwav
       call MPAS_pool_get_subpool(block % structs, "atmos_coupling", atm
       call MPAS_pool_get_subpool(block % structs, "ponds", ponds)
       call MPAS_pool_get_subpool(block % structs, "ocean_fluxes", ocean
       call MPAS_pool_get_subpool(block % structs, "biogeochemistry", bi
       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)

       call MPAS_pool_get_dimension(tracers, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(tracers, "nCategories", nCategories)

       call MPAS_pool_get_array(oceanCoupling, "freezingMeltingPotential
       call MPAS_pool_get_array(diagnostics, "freezingMeltingPotentialIn

       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg

       call MPAS_pool_get_array(shortwave, "albedoVisibleDirectCell", al
       call MPAS_pool_get_array(shortwave, "albedoVisibleDiffuseCell", a
       call MPAS_pool_get_array(shortwave, "albedoIRDirectCell", albedoI
       call MPAS_pool_get_array(shortwave, "albedoIRDiffuseCell", albedo
       call MPAS_pool_get_array(shortwave, "albedoVisibleDirectCategory"
       call MPAS_pool_get_array(shortwave, "albedoVisibleDiffuseCategory
       call MPAS_pool_get_array(shortwave, "albedoIRDirectCategory", alb
       call MPAS_pool_get_array(shortwave, "albedoIRDiffuseCategory", al
       call MPAS_pool_get_array(shortwave, "albedoVisibleDirectArea", al
       call MPAS_pool_get_array(shortwave, "albedoVisibleDiffuseArea", a
       call MPAS_pool_get_array(shortwave, "albedoIRDirectArea", albedoI
       call MPAS_pool_get_array(shortwave, "albedoIRDiffuseArea", albedo

       call MPAS_pool_get_array(shortwave, "solarZenithAngleCosine", sol
       call MPAS_pool_get_array(shortwave, "bareIceAlbedoCell", bareIceA
       call MPAS_pool_get_array(shortwave, "snowAlbedoCell", snowAlbedoC
       call MPAS_pool_get_array(shortwave, "pondAlbedoCell", pondAlbedoC
       call MPAS_pool_get_array(shortwave, "bareIceAlbedoCategory", bare
       call MPAS_pool_get_array(shortwave, "snowAlbedoCategory", snowAlb
       call MPAS_pool_get_array(shortwave, "pondAlbedoCategory", pondAlb

       call MPAS_pool_get_array(shortwave, "effectivePondAreaCell", effe
       call MPAS_pool_get_array(shortwave, "effectivePondAreaCategory", 

       call MPAS_pool_get_array(shortwave, "shortwaveScalingFactor", sho

       call MPAS_pool_get_array(atmosCoupling, "shortwaveVisibleDirectDo
       call MPAS_pool_get_array(atmosCoupling, "shortwaveVisibleDiffuseD
       call MPAS_pool_get_array(atmosCoupling, "shortwaveIRDirectDown", 
       call MPAS_pool_get_array(atmosCoupling, "shortwaveIRDiffuseDown",

       call MPAS_pool_get_array(ponds, "pondFreshWaterFlux", pondFreshWa

       call MPAS_pool_get_array(oceanFluxes, "oceanFreshWaterFlux", ocea
       call MPAS_pool_get_array(oceanFluxes, "oceanSaltFlux", oceanSaltF
       call MPAS_pool_get_array(oceanFluxes, "oceanHeatFlux", oceanHeatF
       call MPAS_pool_get_array(oceanFluxes, "oceanShortwaveFlux", ocean
       call MPAS_pool_get_array(oceanFluxes, "oceanFreshWaterFluxArea", 
       call MPAS_pool_get_array(oceanFluxes, "oceanSaltFluxArea", oceanS
       call MPAS_pool_get_array(oceanFluxes, "oceanHeatFluxArea", oceanH
       call MPAS_pool_get_array(oceanFluxes, "oceanShortwaveFluxArea", o

       call MPAS_pool_get_array(biogeochemistry, "oceanNitrateFlux", oce
       call MPAS_pool_get_array(biogeochemistry, "oceanSilicateFlux", oc
       call MPAS_pool_get_array(biogeochemistry, "oceanAmmoniumFlux", oc
       call MPAS_pool_get_array(biogeochemistry, "oceanDMSFlux", oceanDM
       call MPAS_pool_get_array(biogeochemistry, "oceanDMSPpFlux", ocean
       call MPAS_pool_get_array(biogeochemistry, "oceanDMSPdFlux", ocean
       call MPAS_pool_get_array(biogeochemistry, "oceanHumicsFlux", ocea
       call MPAS_pool_get_array(biogeochemistry, "oceanDustIronFlux", oc
       call MPAS_pool_get_array(biogeochemistry, "oceanBioFluxes", ocean
       call MPAS_pool_get_array(biogeochemistry, "oceanAlgaeFlux", ocean
       call MPAS_pool_get_array(biogeochemistry, "oceanDOCFlux", oceanDO
       call MPAS_pool_get_array(biogeochemistry, "oceanDICFlux", oceanDI
       call MPAS_pool_get_array(biogeochemistry, "oceanDONFlux", oceanDO
       call MPAS_pool_get_array(biogeochemistry, "oceanParticulateIronFl
       call MPAS_pool_get_array(biogeochemistry, "oceanDissolvedIronFlux

       call MPAS_pool_get_dimension(mesh, "nZBGCTracers", nZBGCTracers)
       call MPAS_pool_get_dimension(mesh, "maxAlgaeType", maxAlgaeType)
       call MPAS_pool_get_dimension(mesh, "maxDOCType", maxDOCType)
       call MPAS_pool_get_dimension(mesh, "maxDICType", maxDICType)
       call MPAS_pool_get_dimension(mesh, "maxDONType", maxDONType)
       call MPAS_pool_get_dimension(mesh, "maxAerosolType", maxAerosolTy
       call MPAS_pool_get_dimension(mesh, "maxIronType", maxIronType)
       call MPAS_pool_get_dimension(mesh, "maxBCType", maxBCType)
       call MPAS_pool_get_dimension(mesh, "maxDustType", maxDustType)

       allocate(oceanBioFluxesAll(nZBGCTracers))

       do iCell = 1, nCellsSolve

          !-------------------------------------------------------------
          ! store initial freezing melting potential
          !-------------------------------------------------------------

          freezingMeltingPotentialInitial(iCell) = freezingMeltingPotent

          !-------------------------------------------------------------
          ! aggregate albedos
          !-------------------------------------------------------------

          albedoVisibleDirectCell(iCell)  = 0.0_RKIND
          albedoVisibleDiffuseCell(iCell) = 0.0_RKIND
          albedoIRDirectCell(iCell)       = 0.0_RKIND
          albedoIRDiffuseCell(iCell)      = 0.0_RKIND

          bareIceAlbedoCell(iCell) = 0.0_RKIND
          snowAlbedoCell(iCell)    = 0.0_RKIND
          pondAlbedoCell(iCell)    = 0.0_RKIND

          effectivePondAreaCell(iCell) = 0.0_RKIND

          do iCategory = 1, nCategories

             albedoVisibleDirectCell(iCell) = albedoVisibleDirectCell(iC
                  albedoVisibleDirectCategory(iCategory,iCell) * iceArea
             albedoVisibleDiffuseCell(iCell) = albedoVisibleDiffuseCell(
                  albedoVisibleDiffuseCategory(iCategory,iCell) * iceAre
             albedoIRDirectCell(iCell) = albedoIRDirectCell(iCell) + &
                  albedoIRDirectCategory(iCategory,iCell) * iceAreaCateg
             albedoIRDiffuseCell(iCell) = albedoIRDiffuseCell(iCell) + &
                  albedoIRDiffuseCategory(iCategory,iCell) * iceAreaCate

             ! sun above horizon
             if (solarZenithAngleCosine(iCell) > seaicePuny) then

                bareIceAlbedoCell(iCell) = bareIceAlbedoCell(iCell) + &
                     bareIceAlbedoCategory(iCategory,iCell) * iceAreaCat
                snowAlbedoCell(iCell) = snowAlbedoCell(iCell) + &
                     snowAlbedoCategory(iCategory,iCell) * iceAreaCatego
                pondAlbedoCell(iCell) = pondAlbedoCell(iCell) + &
                     pondAlbedoCategory(iCategory,iCell) * iceAreaCatego

             endif

             effectivePondAreaCell(iCell) = effectivePondAreaCell(iCell)
                  effectivePondAreaCategory(iCategory,iCell) * iceAreaCa

          enddo ! iCategory

          !-------------------------------------------------------------
          ! reduce oceanFreshWaterFlux by pondFreshWaterFlux for couplin
          !-------------------------------------------------------------

          if (config_include_pond_freshwater_feedback) then
             pondFreshWaterFlux(iCell)  = pondFreshWaterFlux(iCell) * se
             oceanFreshWaterFlux(iCell) = oceanFreshWaterFlux(iCell) - p
          endif

          !-------------------------------------------------------------
          ! Store grid box mean albedos and fluxes before scaling by aic
          !-------------------------------------------------------------

          albedoVisibleDirectArea(iCell)  = albedoVisibleDirectCell(iCel
          albedoVisibleDiffuseArea(iCell) = albedoVisibleDiffuseCell(iCe
          albedoIRDirectArea(iCell)       = albedoIRDirectCell(iCell)
          albedoIRDiffuseArea(iCell)      = albedoIRDiffuseCell(iCell)
          oceanFreshWaterFluxArea(iCell)  = oceanFreshWaterFlux(iCell)
          oceanSaltFluxArea(iCell)        = oceanSaltFlux(iCell)
          oceanHeatFluxArea(iCell)        = oceanHeatFlux(iCell)
          oceanShortwaveFluxArea(iCell)   = oceanShortwaveFlux(iCell)

          !-------------------------------------------------------------
          ! Save net shortwave for scaling factor in shortwaveScalingFac
          !-------------------------------------------------------------

          shortwaveScalingFactor(iCell) = &
               shortwaveVisibleDirectDown(iCell)  * (1.0_RKIND - albedoV
               shortwaveVisibleDiffuseDown(iCell) * (1.0_RKIND - albedoV
               shortwaveIRDirectDown(iCell)       * (1.0_RKIND - albedoI
               shortwaveIRDiffuseDown(iCell)      * (1.0_RKIND - albedoI

          !-------------------------------------------------------------
          ! Define ocean biogeochemical flux variables
          !-------------------------------------------------------------
           if (config_use_column_biogeochemistry) then

              oceanBioFluxesAll(:)              = 0.0_RKIND
              oceanAlgaeFlux(:,iCell)           = 0.0_RKIND
              oceanDOCFlux(:,iCell)             = 0.0_RKIND
              oceanDICFlux(:,iCell)             = 0.0_RKIND
              oceanDONFlux(:,iCell)             = 0.0_RKIND
              oceanParticulateIronFlux(:,iCell) = 0.0_RKIND
              oceanDissolvedIronFlux(:,iCell)   = 0.0_RKIND
              oceanNitrateFlux(iCell)           = 0.0_RKIND
              oceanSilicateFlux(iCell)          = 0.0_RKIND
              oceanAmmoniumFlux(iCell)          = 0.0_RKIND
              oceanDMSPpFlux(iCell)             = 0.0_RKIND
              oceanDMSPdFlux(iCell)             = 0.0_RKIND
              oceanDMSFlux(iCell)               = 0.0_RKIND
              oceanDustIronFlux(iCell)          = 0.0_RKIND
              oceanHumicsFlux(iCell)            = 0.0_RKIND

              do iBioTracers = 1, ciceTracerObject % nBioTracers
                 iBioData = ciceTracerObject % index_LayerIndexToDataArr
                 oceanBioFluxesAll(iBioData) = oceanBioFluxes(iBioTracer
              enddo
              iBioData = 0

              ! Algae
              do iBioTracers = 1, maxAlgaeType
                  iBioData = iBioData+1
                  oceanAlgaeFlux(iBioTracers,iCell) = oceanBioFluxesAll(
              enddo

              ! Nitrate
              iBioData = iBioData+1
              oceanNitrateFlux(iCell) = oceanBioFluxesAll(iBioData)

              ! Polysaccharids and Lipids
              do iBioTracers = 1, maxDOCType
                  iBioData = iBioData+1
                  oceanDOCFlux(iBioTracers,iCell) = oceanBioFluxesAll(iB
              enddo

              ! DIC
              do iBioTracers = 1, maxDICType
                  iBioData = iBioData+1
                  oceanDICFlux(iBioTracers,iCell) = oceanBioFluxesAll(iB
              enddo

              ! Chlorophyll (not saved)
              iBioData = iBioData+maxAlgaeType

              ! Ammonium
              iBioData = iBioData+1
              oceanAmmoniumFlux(iCell) = oceanBioFluxesAll(iBioData)

              ! Silicate
              iBioData = iBioData+1
              oceanSilicateFlux(iCell) = oceanBioFluxesAll(iBioData)

              ! DMSPp
              iBioData = iBioData+1
              oceanDMSPpFlux(iCell) = oceanBioFluxesAll(iBioData)

              ! DMSPd
              iBioData = iBioData+1
              oceanDMSPdFlux(iCell) = oceanBioFluxesAll(iBioData)

              ! DMS
              iBioData = iBioData+1
              oceanDMSFlux(iCell) = oceanBioFluxesAll(iBioData)

              ! DON (Proteins)
              iBioData = iBioData+1
              do iBioTracers = 1, maxDONType
                  iBioData = iBioData+1
                  oceanDONFlux(iBioTracers,iCell) = oceanBioFluxesAll(iB
              enddo

              ! Dissolved Iron
              do iBioTracers = 1, maxIronType
                  iBioData = iBioData+1
                  oceanDissolvedIronFlux(iBioTracers,iCell) = oceanBioFl
              enddo

              ! Particulate Iron
              do iBioTracers = 1, maxIronType
                  iBioData = iBioData+1
                  oceanParticulateIronFlux(iBioTracers,iCell) = oceanBio
              enddo

              ! Black Carbon (not saved)
              iBioData = iBioData + maxBCType

              ! Dust (combined)
              do iBioTracers = 1, maxDustType
                  iBioData = iBioData+1
                  oceanDustIronFlux(iCell) = oceanDustIronFlux(iCell) + 
              enddo

              ! Humics
              iBioData = iBioData+1
              oceanHumicsFlux(iCell) = oceanBioFluxesAll(iBioData)

          endif ! config_use_column_biogeochemistry

       enddo ! iCell

       deallocate(oceanBioFluxesAll)

       block => block % next
    enddo

    call seaice_column_scale_fluxes(domain)

  end subroutine seaice_column_coupling_prep

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_scale_fluxes
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 6th April
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_column_scale_fluxes(domain)

    use seaice_constants, only: &
         seaiceStefanBoltzmann, &
         seaiceFreshWaterFreezingPoint

    type(domain_type) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         tracersAggregate, &
         velocitySolver, &
         atmosFluxes, &
         shortwave, &
         atmosCoupling, &
         oceanCoupling, &
         oceanFluxes, &
         biogeochemistry, &
         mesh

    logical, pointer :: &
         config_use_column_biogeochemistry

    real(kind=RKIND), dimension(:), pointer :: &
         iceAreaCell, &
         airStressCellU, &
         airStressCellV, &
         sensibleHeatFlux, &
         latentHeatFlux, &
         absorbedShortwaveFlux, &
         longwaveUp, &
         evaporativeWaterFlux, &
         atmosReferenceHumidity2m, &
         atmosReferenceTemperature2m, &
         oceanFreshWaterFlux, &
         oceanSaltFlux, &
         oceanHeatFlux, &
         oceanShortwaveFlux, &
         albedoVisibleDirectCell, &
         albedoIRDirectCell, &
         albedoVisibleDiffuseCell, &
         albedoIRDiffuseCell, &
         airTemperature, &
         airSpecificHumidity, &
         seaFreezingTemperature, &
         oceanNitrateFlux, &
         oceanSilicateFlux, &
         oceanAmmoniumFlux, &
         oceanDMSFlux, &
         oceanDMSPpFlux, &
         oceanDMSPdFlux, &
         oceanHumicsFlux, &
         oceanDustIronFlux

    real(kind=RKIND), dimension(:,:), pointer :: &
         oceanAlgaeFlux, &
         oceanDOCFlux, &
         oceanDICFlux, &
         oceanDONFlux, &
         oceanParticulateIronFlux, &
         oceanDissolvedIronFlux

    real(kind=RKIND) :: &
         iceAreaInverse

    integer, pointer :: &
         nCellsSolve, &
         maxAlgaeType, &
         maxDOCType, &
         maxDICType, &
         maxDONType, &
         maxIronType, &
         maxBCType, &
         maxDustType, &
         maxAerosolType

    integer :: &
         iCell, &
         iBioTracers

    call MPAS_pool_get_config(domain % configs, "config_use_column_bioge

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", 
       call MPAS_pool_get_subpool(block % structs, "velocity_solver", ve
       call MPAS_pool_get_subpool(block % structs, "atmos_fluxes", atmos
       call MPAS_pool_get_subpool(block % structs, "shortwave", shortwav
       call MPAS_pool_get_subpool(block % structs, "atmos_coupling", atm
       call MPAS_pool_get_subpool(block % structs, "ocean_coupling", oce
       call MPAS_pool_get_subpool(block % structs, "ocean_fluxes", ocean
       call MPAS_pool_get_subpool(block % structs, "biogeochemistry", bi
       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)

       call MPAS_pool_get_dimension(tracersAggregate, "nCellsSolve", nCe

       call MPAS_pool_get_array(tracersAggregate, "iceAreaCell", iceArea

       call MPAS_pool_get_array(velocitySolver, "airStressCellU", airStr
       call MPAS_pool_get_array(velocitySolver, "airStressCellV", airStr

       call MPAS_pool_get_array(atmosFluxes, "sensibleHeatFlux", sensibl
       call MPAS_pool_get_array(atmosFluxes, "latentHeatFlux", latentHea
       call MPAS_pool_get_array(atmosFluxes, "evaporativeWaterFlux", eva
       call MPAS_pool_get_array(atmosFluxes, "longwaveUp", longwaveUp)

       call MPAS_pool_get_array(shortwave, "absorbedShortwaveFlux", abso
       call MPAS_pool_get_array(shortwave, "albedoVisibleDirectCell", al
       call MPAS_pool_get_array(shortwave, "albedoIRDirectCell", albedoI
       call MPAS_pool_get_array(shortwave, "albedoVisibleDiffuseCell", a
       call MPAS_pool_get_array(shortwave, "albedoIRDiffuseCell", albedo

       call MPAS_pool_get_array(atmosCoupling, "atmosReferenceHumidity2m
       call MPAS_pool_get_array(atmosCoupling, "atmosReferenceTemperatur
       call MPAS_pool_get_array(atmosCoupling, "airTemperature", airTemp
       call MPAS_pool_get_array(atmosCoupling, "airSpecificHumidity", ai

       call MPAS_pool_get_array(oceanCoupling, "seaFreezingTemperature",

       call MPAS_pool_get_array(oceanFluxes, "oceanFreshWaterFlux", ocea
       call MPAS_pool_get_array(oceanFluxes, "oceanSaltFlux", oceanSaltF
       call MPAS_pool_get_array(oceanFluxes, "oceanHeatFlux", oceanHeatF
       call MPAS_pool_get_array(oceanFluxes, "oceanShortwaveFlux", ocean

       call MPAS_pool_get_array(biogeochemistry, "oceanNitrateFlux", oce
       call MPAS_pool_get_array(biogeochemistry, "oceanSilicateFlux", oc
       call MPAS_pool_get_array(biogeochemistry, "oceanAmmoniumFlux", oc
       call MPAS_pool_get_array(biogeochemistry, "oceanDMSFlux", oceanDM
       call MPAS_pool_get_array(biogeochemistry, "oceanDMSPpFlux", ocean
       call MPAS_pool_get_array(biogeochemistry, "oceanDMSPdFlux", ocean
       call MPAS_pool_get_array(biogeochemistry, "oceanHumicsFlux", ocea
       call MPAS_pool_get_array(biogeochemistry, "oceanDustIronFlux", oc
       call MPAS_pool_get_array(biogeochemistry, "oceanAlgaeFlux", ocean
       call MPAS_pool_get_array(biogeochemistry, "oceanDOCFlux", oceanDO
       call MPAS_pool_get_array(biogeochemistry, "oceanDICFlux", oceanDI
       call MPAS_pool_get_array(biogeochemistry, "oceanDONFlux", oceanDO
       call MPAS_pool_get_array(biogeochemistry, "oceanParticulateIronFl
       call MPAS_pool_get_array(biogeochemistry, "oceanDissolvedIronFlux

       call MPAS_pool_get_dimension(mesh, "maxAlgaeType", maxAlgaeType)
       call MPAS_pool_get_dimension(mesh, "maxDOCType", maxDOCType)
       call MPAS_pool_get_dimension(mesh, "maxDICType", maxDICType)
       call MPAS_pool_get_dimension(mesh, "maxDONType", maxDONType)
       call MPAS_pool_get_dimension(mesh, "maxAerosolType", maxAerosolTy
       call MPAS_pool_get_dimension(mesh, "maxIronType", maxIronType)
       call MPAS_pool_get_dimension(mesh, "maxBCType", maxBCType)
       call MPAS_pool_get_dimension(mesh, "maxDustType", maxDustType)

       do iCell = 1, nCellsSolve

          if (iceAreaCell(iCell) > 0.0_RKIND) then

             iceAreaInverse = 1.0_RKIND / iceAreaCell(iCell)

             airStressCellU(iCell)              = airStressCellU(iCell) 
             airStressCellV(iCell)              = airStressCellV(iCell) 
             sensibleHeatFlux(iCell)            = sensibleHeatFlux(iCell
             latentHeatFlux(iCell)              = latentHeatFlux(iCell) 
             absorbedShortwaveFlux(iCell)       = absorbedShortwaveFlux(
             longwaveUp(iCell)                  = longwaveUp(iCell)     
             evaporativeWaterFlux(iCell)        = evaporativeWaterFlux(i
             atmosReferenceTemperature2m(iCell) = atmosReferenceTemperat
             atmosReferenceHumidity2m(iCell)    = atmosReferenceHumidity
             oceanFreshWaterFlux(iCell)         = oceanFreshWaterFlux(iC
             oceanSaltFlux(iCell)               = oceanSaltFlux(iCell)  
             oceanHeatFlux(iCell)               = oceanHeatFlux(iCell)  
             oceanShortwaveFlux(iCell)          = oceanShortwaveFlux(iCe
             albedoVisibleDirectCell(iCell)     = albedoVisibleDirectCel
             albedoIRDirectCell(iCell)          = albedoIRDirectCell(iCe
             albedoVisibleDiffuseCell(iCell)    = albedoVisibleDiffuseCe
             albedoIRDiffuseCell(iCell)         = albedoIRDiffuseCell(iC

             if (config_use_column_biogeochemistry) then

                oceanNitrateFlux(iCell)        = oceanNitrateFlux(iCell)
                oceanSilicateFlux(iCell)       = oceanSilicateFlux(iCell
                oceanAmmoniumFlux(iCell)       = oceanAmmoniumFlux(iCell
                oceanDMSPpFlux(iCell)          = oceanDMSPpFlux(iCell)  
                oceanDMSPdFlux(iCell)          = oceanDMSPdFlux(iCell)  
                oceanDMSFlux(iCell)            = oceanDMSFlux(iCell)    
                oceanHumicsFlux(iCell)         = oceanHumicsFlux(iCell) 
                oceanDustIronFlux(iCell)       = oceanDustIronFlux(iCell

                do iBioTracers = 1, maxAlgaeType
                   oceanAlgaeFlux(iBioTracers,iCell) = oceanAlgaeFlux(iB
                enddo
                do iBioTracers = 1, maxDOCType
                   oceanDOCFlux(iBioTracers,iCell) = oceanDOCFlux(iBioTr
                enddo
                do iBioTracers = 1, maxDICType
                   oceanDICFlux(iBioTracers,iCell) = oceanDICFlux(iBioTr
                enddo
                do iBioTracers = 1, maxDONType
                   oceanDONFlux(iBioTracers,iCell) = oceanDONFlux(iBioTr
                enddo
                do iBioTracers = 1, maxIronType
                   oceanDissolvedIronFlux(iBioTracers,iCell) = oceanDiss
                enddo
                do iBioTracers = 1, maxIronType
                   oceanParticulateIronFlux(iBioTracers,iCell) = oceanPa
                enddo
             endif

          else

             airStressCellU(iCell)              = 0.0_RKIND
             airStressCellV(iCell)              = 0.0_RKIND
             sensibleHeatFlux(iCell)            = 0.0_RKIND
             latentHeatFlux(iCell)              = 0.0_RKIND
             absorbedShortwaveFlux(iCell)       = 0.0_RKIND
             longwaveUp(iCell)                  = &
                  -seaiceStefanBoltzmann * (seaFreezingTemperature(iCell
             evaporativeWaterFlux(iCell)        = 0.0_RKIND
             atmosReferenceTemperature2m(iCell) = airTemperature(iCell)
             atmosReferenceHumidity2m(iCell)    = airSpecificHumidity(iC
             oceanFreshWaterFlux(iCell)         = 0.0_RKIND
             oceanSaltFlux(iCell)               = 0.0_RKIND
             oceanHeatFlux(iCell)               = 0.0_RKIND
             oceanShortwaveFlux(iCell)          = 0.0_RKIND
             albedoVisibleDirectCell(iCell)     = 0.0_RKIND
             albedoIRDirectCell(iCell)          = 0.0_RKIND
             albedoVisibleDiffuseCell(iCell)    = 0.0_RKIND
             albedoIRDiffuseCell(iCell)         = 0.0_RKIND

             if (config_use_column_biogeochemistry) then

                oceanNitrateFlux(iCell)           = 0.0_RKIND
                oceanSilicateFlux(iCell)          = 0.0_RKIND
                oceanAmmoniumFlux(iCell)          = 0.0_RKIND
                oceanDMSPpFlux(iCell)             = 0.0_RKIND
                oceanDMSPdFlux(iCell)             = 0.0_RKIND
                oceanDMSFlux(iCell)               = 0.0_RKIND
                oceanHumicsFlux(iCell)            = 0.0_RKIND
                oceanDustIronFlux(iCell)          = 0.0_RKIND
                oceanAlgaeFlux(:,iCell)           = 0.0_RKIND
                oceanDOCFlux(:,iCell)             = 0.0_RKIND
                oceanDICFlux(:,iCell)             = 0.0_RKIND
                oceanDONFlux(:,iCell)             = 0.0_RKIND
                oceanParticulateIronFlux(:,iCell) = 0.0_RKIND
                oceanDissolvedIronFlux(:,iCell)   = 0.0_RKIND

             endif
          endif

       enddo ! iCell

       block => block % next
    enddo

  end subroutine seaice_column_scale_fluxes

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_ocean_mixed_layer
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 6th April
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_column_ocean_mixed_layer(domain)

    use ice_colpkg, only: &
         colpkg_atm_boundary, &
         colpkg_ocn_mixed_layer

    use seaice_constants, only: &
         seaiceOceanAlbedo

    type(domain_type) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         oceanCoupling, &
         atmosCoupling, &
         atmosForcing, &
         tracersAggregate, &
         drag, &
         oceanFluxes, &
         oceanAtmosphere

    real(kind=RKIND), dimension(:), pointer :: &
         seaSurfaceTemperature, &
         seaFreezingTemperature, &
         oceanMixedLayerDepth, &
         oceanHeatFluxConvergence, &
         airPotentialTemperature, &
         airSpecificHumidity, &
         uAirVelocity, &
         vAirVelocity, &
         windSpeed, &
         airLevelHeight, &
         airDensity, &
         longwaveDown, &
         iceAreaCell, &
         freezingMeltingPotential, &
         shortwaveVisibleDirectDown, &
         shortwaveVisibleDiffuseDown, &
         shortwaveIRDirectDown, &
         shortwaveIRDiffuseDown, &
         airDragCoefficient, &
         airOceanDragCoefficientRatio, &
         oceanHeatFlux, &
         oceanShortwaveFlux, &
         airStressOceanU, &
         airStressOceanV, &
         atmosReferenceTemperature2mOcean, &
         atmosReferenceHumidity2mOcean, &
         longwaveUpOcean, &
         sensibleHeatFluxOcean, &
         latentHeatFluxOcean, &
         evaporativeWaterFluxOcean, &
         albedoVisibleDirectOcean, &
         albedoIRDirectOcean, &
         albedoVisibleDiffuseOcean, &
         albedoIRDiffuseOcean

    real(kind=RKIND) :: &
         sensibleTransferCoefficient, &
         latentTransferCoefficient, &
         potentialTemperatureDifference, &
         specificHumidityDifference

    real(kind=RKIND), pointer :: &
         config_dt

    integer :: &
         iCell

    integer, pointer :: &
         nCellsSolve

    integer, dimension(:), pointer :: &
           landIceMask

    logical, pointer :: &
         config_use_test_ice_shelf

    call MPAS_pool_get_config(domain % configs, "config_dt", config_dt)

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "ocean_coupling", oce
       call MPAS_pool_get_subpool(block % structs, "atmos_coupling", atm
       call MPAS_pool_get_subpool(block % structs, "atmos_forcing", atmo
       call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", 
       call MPAS_pool_get_subpool(block % structs, "drag", drag)
       call MPAS_pool_get_subpool(block % structs, "ocean_fluxes", ocean
       call MPAS_pool_get_subpool(block % structs, "ocean_atmosphere", o

       call MPAS_pool_get_dimension(oceanCoupling, "nCellsSolve", nCells

       call MPAS_pool_get_array(oceanCoupling, "seaSurfaceTemperature", 
       call MPAS_pool_get_array(oceanCoupling, "seaFreezingTemperature",
       call MPAS_pool_get_array(oceanCoupling, "freezingMeltingPotential
       call MPAS_pool_get_array(oceanCoupling, "oceanMixedLayerDepth", o
       call MPAS_pool_get_array(oceanCoupling, "oceanHeatFluxConvergence

       call MPAS_pool_get_array(atmosCoupling, "airPotentialTemperature"
       call MPAS_pool_get_array(atmosCoupling, "uAirVelocity", uAirVeloc
       call MPAS_pool_get_array(atmosCoupling, "vAirVelocity", vAirVeloc
       call MPAS_pool_get_array(atmosCoupling, "airLevelHeight", airLeve
       call MPAS_pool_get_array(atmosCoupling, "airSpecificHumidity", ai
       call MPAS_pool_get_array(atmosCoupling, "airDensity", airDensity)
       call MPAS_pool_get_array(atmosCoupling, "longwaveDown", longwaveD
       call MPAS_pool_get_array(atmosCoupling, "shortwaveVisibleDirectDo
       call MPAS_pool_get_array(atmosCoupling, "shortwaveVisibleDiffuseD
       call MPAS_pool_get_array(atmosCoupling, "shortwaveIRDirectDown", 
       call MPAS_pool_get_array(atmosCoupling, "shortwaveIRDiffuseDown",

       call MPAS_pool_get_array(atmosForcing, "windSpeed", windSpeed)

       call MPAS_pool_get_array(tracersAggregate, "iceAreaCell", iceArea

       call MPAS_pool_get_array(drag, "airDragCoefficient", airDragCoeff
       call MPAS_pool_get_array(drag, "airOceanDragCoefficientRatio", ai

       call MPAS_pool_get_array(oceanFluxes, "oceanHeatFlux", oceanHeatF
       call MPAS_pool_get_array(oceanFluxes, "oceanShortwaveFlux", ocean

       call MPAS_pool_get_array(oceanAtmosphere, "airStressOceanU", airS
       call MPAS_pool_get_array(oceanAtmosphere, "airStressOceanV", airS
       call MPAS_pool_get_array(oceanAtmosphere, "atmosReferenceTemperat
       call MPAS_pool_get_array(oceanAtmosphere, "atmosReferenceHumidity
       call MPAS_pool_get_array(oceanAtmosphere, "albedoVisibleDirectOce
       call MPAS_pool_get_array(oceanAtmosphere, "albedoVisibleDiffuseOc
       call MPAS_pool_get_array(oceanAtmosphere, "albedoIRDirectOcean", 
       call MPAS_pool_get_array(oceanAtmosphere, "albedoIRDiffuseOcean",
       call MPAS_pool_get_array(oceanAtmosphere, "longwaveUpOcean", long
       call MPAS_pool_get_array(oceanAtmosphere, "sensibleHeatFluxOcean"
       call MPAS_pool_get_array(oceanAtmosphere, "latentHeatFluxOcean", 
       call MPAS_pool_get_array(oceanAtmosphere, "evaporativeWaterFluxOc

       do iCell = 1, nCellsSolve
          call colpkg_atm_boundary(&
               'ocn', &
               seaSurfaceTemperature(iCell), &
               airPotentialTemperature(iCell), &
               uAirVelocity(iCell), &
               vAirVelocity(iCell), &
               windSpeed(iCell), &
               airLevelHeight(iCell), &
               airSpecificHumidity(iCell), &
               airDensity(iCell), &
               airStressOceanU(iCell), &
               airStressOceanV(iCell), &
               atmosReferenceTemperature2mOcean(iCell), &
               atmosReferenceHumidity2mOcean(iCell), &
               potentialTemperatureDifference, &
               specificHumidityDifference, &
               latentTransferCoefficient, &
               sensibleTransferCoefficient, &
               airDragCoefficient(iCell), &
               airOceanDragCoefficientRatio(iCell))

          albedoVisibleDirectOcean(iCell)  = seaiceOceanAlbedo
          albedoIRDirectOcean(iCell)       = seaiceOceanAlbedo
          albedoVisibleDiffuseOcean(iCell) = seaiceOceanAlbedo
          albedoIRDiffuseOcean(iCell)      = seaiceOceanAlbedo

          call colpkg_ocn_mixed_layer(&
               albedoVisibleDirectOcean(iCell), &
               shortwaveVisibleDirectDown(iCell), &
               albedoIRDirectOcean(iCell), &
               shortwaveIRDirectDown(iCell), &
               albedoVisibleDiffuseOcean(iCell), &
               shortwaveVisibleDiffuseDown(iCell), &
               albedoIRDiffuseOcean(iCell), &
               shortwaveIRDiffuseDown(iCell), &
               seaSurfaceTemperature(iCell), &
               longwaveUpOcean(iCell), &
               sensibleHeatFluxOcean(iCell), &
               sensibleTransferCoefficient, &
               latentHeatFluxOcean(iCell), &
               latentTransferCoefficient, &
               evaporativeWaterFluxOcean(iCell), &
               longwaveDown(iCell), &
               potentialTemperatureDifference, &
               specificHumidityDifference, &
               iceAreaCell(iCell), &
               oceanHeatFlux(iCell), &
               oceanShortwaveFlux(iCell), &
               oceanMixedLayerDepth(iCell), &
               seaFreezingTemperature(iCell), &
               oceanHeatFluxConvergence(iCell), &
               freezingMeltingPotential(iCell), &
               config_dt)

       enddo ! iCell

       block => block % next
    enddo

    ! remove frazil from below ice shelves if were testing that
    call MPAS_pool_get_config(domain % configs, "config_use_test_ice_she

    if (config_use_test_ice_shelf) then

       block => domain % blocklist
       do while (associated(block))

          call MPAS_pool_get_subpool(block % structs, "ocean_coupling", 

          call MPAS_pool_get_array(oceanCoupling, "freezingMeltingPotent
          call MPAS_pool_get_array(oceanCoupling, "landIceMask", landIce

          call MPAS_pool_get_dimension(oceanCoupling, "nCellsSolve", nCe

          do iCell = 1, nCellsSolve

             if (landIceMask(iCell) == 1) then
                freezingMeltingPotential(iCell) = 0.0_RKIND
             endif

          enddo ! iCell

          block => block % next
       enddo

    endif !

  end subroutine seaice_column_ocean_mixed_layer

!-----------------------------------------------------------------------
! CICE tracer object
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_tracer_object
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 22nd January 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_tracer_object(domain, tracerObject)

    type(domain_type), intent(in) :: &
         domain

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    integer, pointer :: &
         nCategories, &
         nZBGCTracers

    logical, pointer :: &
         config_use_column_biogeochemistry

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nCate
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nZBGC

    call MPAS_pool_get_config(domain % configs, "config_use_column_bioge

    ! get the number of CICE tracers in trcrn
    call init_column_tracer_object_tracer_number(domain, tracerObject)

    ! allocate the category tracer array
    allocate(tracerObject % tracerArrayCategory(tracerObject % nTracers,

    ! allocate the cell tracer array
    allocate(tracerObject % tracerArrayCell(tracerObject % nTracers))

    ! allocate other arrays
    allocate(tracerObject % parentIndex(tracerObject % nTracers))
    allocate(tracerObject % firstAncestorMask(tracerObject % nTracers, t
    allocate(tracerObject % ancestorIndices(tracerObject % nTracers, tra
    allocate(tracerObject % ancestorNumber(tracerObject % nTracers))

    ! set the child indices
    call init_column_tracer_object_child_indices(domain, tracerObject)

    ! set the parent indices
    call init_column_tracer_object_parent_indices(domain, tracerObject)

    ! set the first ancestor mask
    call init_column_tracer_object_first_ancestor_mask(domain, tracerObj

    ! set the ancestor indices
    call init_column_tracer_object_ancestor_indices(domain, tracerObject

    ! biogeochemistry
    if (config_use_column_biogeochemistry) then

       allocate(tracerObject % index_LayerIndexToDataArray(nZBGCTracers)
       allocate(tracerObject % index_LayerIndexToBioIndex(nZBGCTracers))

       ! set all indices for biogeochemistry including parent, ancestor 
       call init_column_tracer_object_for_biogeochemistry(domain, tracer

    endif

  end subroutine init_column_tracer_object

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_tracer_object_tracer_number
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 22nd January 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_tracer_object_tracer_number(domain, tracerObjec

    type(domain_type), intent(in) :: &
         domain

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    logical, pointer :: &
         config_use_ice_age, &
         config_use_first_year_ice, &
         config_use_level_ice, &
         config_use_cesm_meltponds, &
         config_use_level_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols, &
         config_use_brine, &
         config_use_column_biogeochemistry, &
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

    integer, pointer :: &
         nIceLayers, &
         nSnowLayers, &
         nAerosols, &
         nBioLayers, &
         nBioLayersP3, &
         nAlgae, &
         nDOC, &
         nDIC, &
         nDON, &
         nParticulateIron, &
         nDissolvedIron, &
         nzAerosols

    integer :: &
         iLayers, &
         iBioTracers, &
         nMobileTracers

    call MPAS_pool_get_config(domain % configs, "config_use_ice_age", co
    call MPAS_pool_get_config(domain % configs, "config_use_first_year_i
    call MPAS_pool_get_config(domain % configs, "config_use_level_ice", 
    call MPAS_pool_get_config(domain % configs, "config_use_cesm_meltpon
    call MPAS_pool_get_config(domain % configs, "config_use_level_meltpo
    call MPAS_pool_get_config(domain % configs, "config_use_topo_meltpon
    call MPAS_pool_get_config(domain % configs, "config_use_aerosols", c

    call MPAS_pool_get_config(domain % configs, "config_use_column_bioge
    call MPAS_pool_get_config(domain % configs, "config_use_brine", conf
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_zsa
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_tra
    call MPAS_pool_get_config(domain % configs, "config_use_skeletal_bio
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_bio
    call MPAS_pool_get_config(domain % configs, "config_use_nitrate", co
    call MPAS_pool_get_config(domain % configs, "config_use_carbon", con
    call MPAS_pool_get_config(domain % configs, "config_use_chlorophyll"
    call MPAS_pool_get_config(domain % configs, "config_use_ammonium", c
    call MPAS_pool_get_config(domain % configs, "config_use_silicate", c
    call MPAS_pool_get_config(domain % configs, "config_use_DMS", config
    call MPAS_pool_get_config(domain % configs, "config_use_nonreactive"
    call MPAS_pool_get_config(domain % configs, "config_use_humics", con
    call MPAS_pool_get_config(domain % configs, "config_use_DON", config
    call MPAS_pool_get_config(domain % configs, "config_use_iron", confi
    call MPAS_pool_get_config(domain % configs, "config_use_zaerosols", 

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nIceL
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nSnow
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nAero
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nBioL
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nBioL
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nAlga
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nDOC"
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nDIC"
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nDON"
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nPart
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nDiss
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nzAer

    !-------------------------------------------------------------------
    ! physics
    !-------------------------------------------------------------------

    ! surfaceTemperature
    tracerObject % nTracers = 1

    ! iceEnthalpy
    tracerObject % nTracers = tracerObject % nTracers + nIceLayers

    ! snowEnthalpy
    tracerObject % nTracers = tracerObject % nTracers + nSnowLayers

    ! ice Salinity
    tracerObject % nTracers = tracerObject % nTracers + nIceLayers

    ! iceAge
    if (config_use_ice_age) &
         tracerObject % nTracers = tracerObject % nTracers + 1

    ! firstYearIceArea
    if (config_use_first_year_ice) &
         tracerObject % nTracers = tracerObject % nTracers + 1

    ! level ice tracers
    if (config_use_level_ice) &
         tracerObject % nTracers = tracerObject % nTracers + 2

    ! pond tracers
    if (config_use_cesm_meltponds .or. &
        config_use_level_meltponds .or. &
        config_use_topo_meltponds) &
         tracerObject % nTracers = tracerObject % nTracers + 2

    ! level or topo ponds
    if (config_use_level_meltponds .or. &
        config_use_topo_meltponds) &
         tracerObject % nTracers = tracerObject % nTracers + 1

    ! aerosols
    if (config_use_aerosols) &
         tracerObject % nTracers = tracerObject % nTracers + nAerosols*4

    !-------------------------------------------------------------------
    ! biogeochemistry
    !-------------------------------------------------------------------

    if (config_use_column_biogeochemistry) then

       ! save tracer number without bio tracers counted
       tracerObject % nTracersNotBio = tracerObject % nTracers

       ! biogeochemical tracers
       tracerObject % nBioTracersLayer = 0

       ! brine height tracer
       if (config_use_brine) &
            tracerObject % nTracers = tracerObject % nTracers + 1

       ! vertical zSalinity
       if (config_use_vertical_zsalinity) then
          tracerObject % nTracers = tracerObject % nTracers + nBioLayers
          tracerObject % nBioTracersLayer = tracerObject % nBioTracersLa
       endif
       nMobileTracers = 0

       ! Skeletal Biogeochemistry
       if (config_use_skeletal_biochemistry) then
          iLayers = 1
          iBioTracers = 0

          ! Vertical Biogeochemistry
       elseif (config_use_vertical_tracers) then
          iLayers = nBioLayersP3
          iBioTracers = 1

       endif

       ! Algal nitrogen
       if (config_use_vertical_biochemistry .or. config_use_skeletal_bio
          tracerObject % nTracers = tracerObject % nTracers + iLayers*nA
          tracerObject % nBioTracersLayer = tracerObject % nBioTracersLa
          nMobileTracers = nMobileTracers + nAlgae
       endif

       ! nitrate
       if (config_use_nitrate) then
          tracerObject % nTracers = tracerObject % nTracers + iLayers
          tracerObject % nBioTracersLayer = tracerObject % nBioTracersLa
          nMobileTracers = nMobileTracers + 1
       endif

       ! carbon
       if (config_use_carbon) then
          tracerObject % nTracers = tracerObject % nTracers + iLayers * 
                                  + iLayers * nDIC
          tracerObject % nBioTracersLayer = tracerObject % nBioTracersLa
          nMobileTracers = nMobileTracers + nDIC + nDOC
       endif

       ! Algal chorophyll
       if (config_use_chlorophyll) then
          tracerObject % nTracers = tracerObject % nTracers + iLayers*nA
          tracerObject % nBioTracersLayer = tracerObject % nBioTracersLa
          nMobileTracers = nMobileTracers + nAlgae
       endif

       ! ammonium
       if (config_use_ammonium) then
          tracerObject % nTracers = tracerObject % nTracers + iLayers
          tracerObject % nBioTracersLayer = tracerObject % nBioTracersLa
          nMobileTracers = nMobileTracers + 1
       endif

       ! silicate
       if (config_use_silicate) then
          tracerObject % nTracers = tracerObject % nTracers + iLayers
          tracerObject % nBioTracersLayer = tracerObject % nBioTracersLa
          nMobileTracers = nMobileTracers + 1
       endif

       ! DMS
       if (config_use_DMS) then
          tracerObject % nTracers = tracerObject % nTracers + iLayers * 
          tracerObject % nBioTracersLayer = tracerObject % nBioTracersLa
          nMobileTracers = nMobileTracers + 3
       endif

       ! nonreactive mobile tracer
       if (config_use_nonreactive) then
          tracerObject % nTracers = tracerObject % nTracers + iLayers
          tracerObject % nBioTracersLayer = tracerObject % nBioTracersLa
          nMobileTracers = nMobileTracers + 1
       endif

       ! DON
       if (config_use_DON) then
          tracerObject % nTracers = tracerObject % nTracers + iLayers * 
          tracerObject % nBioTracersLayer = tracerObject % nBioTracersLa
          nMobileTracers = nMobileTracers + nDON
       endif

       ! iron
       if (config_use_iron) then
          tracerObject % nTracers = tracerObject % nTracers + iLayers * 
                                  + iLayers * nDissolvedIron
          tracerObject % nBioTracersLayer = tracerObject % nBioTracersLa
                                            (nParticulateIron + nDissolv
          nMobileTracers = nMobileTracers + nParticulateIron + nDissolve
       endif

       ! humic material
       if (config_use_humics) then
          tracerObject % nTracers = tracerObject % nTracers + iLayers
          tracerObject % nBioTracersLayer = tracerObject % nBioTracersLa
          nMobileTracers = nMobileTracers + 1
       endif

       ! zAerosols
       if (config_use_zaerosols) then
          tracerObject % nTracers = tracerObject % nTracers + iLayers * 
          tracerObject % nBioTracersLayer = tracerObject % nBioTracersLa
          nMobileTracers = nMobileTracers + nzAerosols
       endif

       ! mobile fraction of vertical tracers
       if (config_use_vertical_tracers) &
            tracerObject % nTracers = tracerObject % nTracers + nMobileT

    endif ! config_use_column_biogeochemistry

  end subroutine init_column_tracer_object_tracer_number

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_tracer_object_child_indices
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 22nd January 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_tracer_object_child_indices(domain, tracerObjec

    type(domain_type), intent(in) :: &
         domain

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    logical, pointer :: &
         config_use_ice_age, &
         config_use_first_year_ice, &
         config_use_level_ice, &
         config_use_cesm_meltponds, &
         config_use_level_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols
    integer :: &
         nTracers

    integer, pointer :: &
         nIceLayers, &
         nSnowLayers

    integer, parameter :: indexMissingValue = 0

    call MPAS_pool_get_config(domain % configs, "config_use_ice_age", co
    call MPAS_pool_get_config(domain % configs, "config_use_first_year_i
    call MPAS_pool_get_config(domain % configs, "config_use_level_ice", 
    call MPAS_pool_get_config(domain % configs, "config_use_cesm_meltpon
    call MPAS_pool_get_config(domain % configs, "config_use_level_meltpo
    call MPAS_pool_get_config(domain % configs, "config_use_topo_meltpon
    call MPAS_pool_get_config(domain % configs, "config_use_aerosols", c

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nIceL
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nSnow

    ! ice/snow surface temperature
    tracerObject % index_surfaceTemperature = 1
    nTracers = 1

    ! ice enthalpy
    tracerObject % index_iceEnthalpy = nTracers + 1
    nTracers = nTracers + nIceLayers

    ! snow enthalpy
    tracerObject % index_snowEnthalpy = nTracers + 1
    nTracers = nTracers + nSnowLayers

    ! ice salinity
    tracerObject % index_iceSalinity = nTracers + 1
    nTracers = nTracers + nIceLayers

    ! ice age
    tracerObject % index_iceAge = indexMissingValue
    if (config_use_ice_age) then
       nTracers = nTracers + 1
       tracerObject % index_iceAge = nTracers
    endif

    ! first year ice
    tracerObject % index_firstYearIceArea = indexMissingValue
    if (config_use_first_year_ice) then
       nTracers = nTracers + 1
       tracerObject % index_firstYearIceArea = nTracers
    endif

    ! level ice
    tracerObject % index_levelIceArea   = indexMissingValue
    tracerObject % index_levelIceVolume = indexMissingValue
    if (config_use_level_ice) then
       nTracers = nTracers + 1
       tracerObject % index_levelIceArea = nTracers
       nTracers = nTracers + 1
       tracerObject % index_levelIceVolume = nTracers
    endif

    ! ponds
    tracerObject % index_pondArea         = indexMissingValue
    tracerObject % index_pondDepth        = indexMissingValue
    tracerObject % index_pondLidThickness = indexMissingValue

    if (config_use_cesm_meltponds .or. &
        config_use_level_meltponds .or. &
        config_use_topo_meltponds) then
       nTracers = nTracers + 1
       tracerObject % index_pondArea = nTracers
       nTracers = nTracers + 1
       tracerObject % index_pondDepth = nTracers
    endif
    if (config_use_level_meltponds) then
       nTracers = nTracers + 1
       tracerObject % index_pondLidThickness = nTracers
    endif
    if (config_use_topo_meltponds) then
       nTracers = nTracers + 1
       tracerObject % index_pondLidThickness = nTracers
    endif

    ! aerosols
    tracerObject % index_aerosols = indexMissingValue
    if (config_use_aerosols) then
       tracerObject % index_aerosols = nTracers + 1
    endif

    !-------------------------------------------------------------------
    ! BGC indices are calculated in the column package
    !-------------------------------------------------------------------

  end subroutine init_column_tracer_object_child_indices

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_tracer_object_parent_indices
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 22nd January 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_tracer_object_parent_indices(domain, tracerObje

    type(domain_type), intent(in) :: &
         domain

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    logical, pointer :: &
         config_use_ice_age, &
         config_use_first_year_ice, &
         config_use_level_ice, &
         config_use_cesm_meltponds, &
         config_use_level_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols

    integer :: &
         iIceLayer, &
         iSnowLayer, &
         iAerosol

    integer, pointer :: &
         nIceLayers, &
         nSnowLayers, &
         nAerosols

    call MPAS_pool_get_config(domain % configs, "config_use_ice_age", co
    call MPAS_pool_get_config(domain % configs, "config_use_first_year_i
    call MPAS_pool_get_config(domain % configs, "config_use_level_ice", 
    call MPAS_pool_get_config(domain % configs, "config_use_cesm_meltpon
    call MPAS_pool_get_config(domain % configs, "config_use_level_meltpo
    call MPAS_pool_get_config(domain % configs, "config_use_topo_meltpon
    call MPAS_pool_get_config(domain % configs, "config_use_aerosols", c

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nIceL
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nSnow
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nAero

    ! ice/snow surface temperature
    tracerObject % parentIndex(tracerObject % index_surfaceTemperature) 

    ! ice enthalpy and salinity
    do iIceLayer = 1, nIceLayers
       tracerObject % parentIndex(tracerObject % index_iceEnthalpy + iIc
       tracerObject % parentIndex(tracerObject % index_iceSalinity + iIc
    enddo ! iIceLayer

    ! snow enthalpy
    do iSnowLayer = 1, nSnowLayers
       tracerObject % parentIndex(tracerObject % index_snowEnthalpy) = 2
    enddo ! iSnowLayer

    ! ice age
    if (config_use_ice_age) &
         tracerObject % parentIndex(tracerObject % index_iceAge) = 1

    ! first year ice
    if (config_use_first_year_ice) &
         tracerObject % parentIndex(tracerObject % index_firstYearIceAre

    ! level ice area
    if (config_use_level_ice) then
       tracerObject % parentIndex(tracerObject % index_levelIceArea)   =
       tracerObject % parentIndex(tracerObject % index_levelIceVolume) =
    endif

    ! cesm melt ponds
    if (config_use_cesm_meltponds) then
       tracerObject % parentIndex(tracerObject % index_pondArea)  = 0
       tracerObject % parentIndex(tracerObject % index_pondDepth) = 2 + 
    endif

    ! level ice ponds
    if (config_use_level_meltponds) then
       tracerObject % parentIndex(tracerObject % index_pondArea)        
       tracerObject % parentIndex(tracerObject % index_pondDepth)       
       tracerObject % parentIndex(tracerObject % index_pondLidThickness)
    endif

    ! topo melt ponds
    if (config_use_topo_meltponds) then
       tracerObject % parentIndex(tracerObject % index_pondArea)        
       tracerObject % parentIndex(tracerObject % index_pondDepth)       
       tracerObject % parentIndex(tracerObject % index_pondLidThickness)
    endif

    ! aerosols
    if (config_use_aerosols) then
       do iAerosol = 1, nAerosols
          tracerObject % parentIndex(tracerObject % index_aerosols + (iA
          tracerObject % parentIndex(tracerObject % index_aerosols + (iA
          tracerObject % parentIndex(tracerObject % index_aerosols + (iA
          tracerObject % parentIndex(tracerObject % index_aerosols + (iA
       enddo ! iAerosol
    endif

    !-------------------------------------------------------------------
    ! BGC parentIndices are calculated in the column package
    !-------------------------------------------------------------------

  end subroutine init_column_tracer_object_parent_indices

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_tracer_object_first_ancestor_mask
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 3rd Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_tracer_object_first_ancestor_mask(domain, trace

    type(domain_type), intent(in) :: &
         domain

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    integer :: &
         iTracer

    ! mask for base quantity on which tracers are carried

    tracerObject % firstAncestorMask = 0.0_RKIND

    do iTracer = 1, tracerObject % nTracers

       if (tracerObject % parentIndex(iTracer) == 0) then

          ! ice area
          tracerObject % firstAncestorMask(iTracer,1) = 1.0_RKIND

       elseif (tracerObject % parentIndex(iTracer) == 1) then  ! ice vol

          ! ice volume
          tracerObject % firstAncestorMask(iTracer,2) = 1.0_RKIND

       elseif (tracerObject % parentIndex(iTracer) == 2) then  ! snow vo

          ! snow volume
          tracerObject % firstAncestorMask(iTracer,3) = 1.0_RKIND

       else

          ! default: ice area
          tracerObject % firstAncestorMask(iTracer,1) = 1.0_RKIND

       endif

    enddo ! iTracer

    !-------------------------------------------------------------------
    ! BGC firstAncestorMasks are calculated in the column package
    !-------------------------------------------------------------------

  end subroutine init_column_tracer_object_first_ancestor_mask

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_tracer_object_ancestor_indices
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 3rd Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_tracer_object_ancestor_indices(domain, tracerOb

    type(domain_type), intent(in) :: &
         domain

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    logical, pointer :: &
         config_use_cesm_meltponds, &
         config_use_level_meltponds, &
         config_use_topo_meltponds

    call MPAS_pool_get_config(domain % configs, "config_use_cesm_meltpon
    call MPAS_pool_get_config(domain % configs, "config_use_level_meltpo
    call MPAS_pool_get_config(domain % configs, "config_use_topo_meltpon

    ! initialize
    tracerObject % ancestorNumber = 0
    tracerObject % ancestorIndices = 0

    ! cesm meltponds
    if (config_use_cesm_meltponds) then

       ! melt pond depth
       tracerObject % ancestorNumber (tracerObject % index_pondDepth)   
       tracerObject % ancestorIndices(tracerObject % index_pondDepth,1) 

    endif

    ! level melt ponds
    if (config_use_level_meltponds) then

       ! melt pond area
       tracerObject % ancestorNumber (tracerObject % index_pondArea)   =
       tracerObject % ancestorIndices(tracerObject % index_pondArea,1) =

       ! melt pond depth
       tracerObject % ancestorNumber (tracerObject % index_pondDepth)   
       tracerObject % ancestorIndices(tracerObject % index_pondDepth,2) 
       tracerObject % ancestorIndices(tracerObject % index_pondDepth,1) 

       ! refrozen pond lid
       tracerObject % ancestorNumber (tracerObject % index_pondLidThickn
       tracerObject % ancestorIndices(tracerObject % index_pondLidThickn
       tracerObject % ancestorIndices(tracerObject % index_pondLidThickn
            tracerObject % index_levelIceArea  ! on level ice area

    endif

    ! topographic melt ponds
    if (config_use_topo_meltponds) then

       ! melt pond depth
       tracerObject % ancestorNumber (tracerObject % index_pondDepth)   
       tracerObject % ancestorIndices(tracerObject % index_pondDepth,1) 

       ! refrozen pond lid
       tracerObject % ancestorNumber (tracerObject % index_pondLidThickn
       tracerObject % ancestorIndices(tracerObject % index_pondLidThickn

    endif

    !-------------------------------------------------------------------
    ! BGC ancestorNumbers and ancestorIndices are calculated in the colu
    !-------------------------------------------------------------------

  end subroutine init_column_tracer_object_ancestor_indices

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  set_cice_tracer_array_category
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 4th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine set_cice_tracer_array_category(block, tracerObject, iCell, 

    type(block_type), intent(inout) :: &
         block

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    integer, intent(in) :: &
         iCell

    logical, intent(in) :: &
         setPhysicsTracers, &
         setBGCTracers

    ! get physics tracers
    if (setPhysicsTracers) &
         call set_cice_physics_tracer_array_category(block, tracerObject

    ! get BGC tracers
    if (setBGCTracers) &
         call set_cice_biogeochemistry_tracer_array_category(block, trac

  end subroutine set_cice_tracer_array_category

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_cice_tracer_array_category
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 4th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine get_cice_tracer_array_category(block, tracerObject, iCell, 

    type(block_type), intent(inout) :: &
         block

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    integer, intent(in) :: &
         iCell

    logical, intent(in) :: &
         getPhysicsTracers, &
         getBGCTracers

    ! get physics tracers
    if (getPhysicsTracers) &
         call get_cice_physics_tracer_array_category(block, tracerObject

    ! get BGC tracers
    if (getBGCTracers) &
         call get_cice_biogeochemistry_tracer_array_category(block, trac

  end subroutine get_cice_tracer_array_category

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  set_cice_tracer_array_cell
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 4th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine set_cice_tracer_array_cell(block, tracerObject, iCell, setP

    type(block_type), intent(inout) :: &
         block

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    integer, intent(in) :: &
         iCell

    logical, intent(in) :: &
         setPhysicsTracers, &
         setBGCTracers

    ! get physics tracers
    if (setPhysicsTracers) &
         call set_cice_physics_tracer_array_cell(block, tracerObject, iC

    ! get BGC tracers
    if (setBGCTracers) &
         call set_cice_biogeochemistry_tracer_array_cell(block, tracerOb

  end subroutine set_cice_tracer_array_cell

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_cice_tracer_array_cell
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 4th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine get_cice_tracer_array_cell(block, tracerObject, iCell, getP

    type(block_type), intent(inout) :: &
         block

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    integer, intent(in) :: &
         iCell

    logical, intent(in) :: &
         getPhysicsTracers, &
         getBGCTracers

    ! get physics tracers
    if (getPhysicsTracers) &
         call get_cice_physics_tracer_array_cell(block, tracerObject, iC

    ! get BGC tracers
    if (getBGCTracers) &
         call get_cice_biogeochemistry_tracer_array_cell(block, tracerOb

  end subroutine get_cice_tracer_array_cell

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  set_cice_physics_tracer_array_category
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 4th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine set_cice_physics_tracer_array_category(block, tracerObject,

    type(block_type), intent(in) :: &
         block

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_ice_age, &
         config_use_first_year_ice, &
         config_use_level_ice, &
         config_use_cesm_meltponds, &
         config_use_level_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols

    integer, pointer :: &
         nIceLayers, &
         nSnowLayers, &
         nAerosols

    type(MPAS_pool_type), pointer :: &
         tracers

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         surfaceTemperature, &
         iceAge, &
         firstYearIceArea, &
         levelIceArea, &
         levelIceVolume, &
         pondArea, &
         pondDepth, &
         pondLidThickness, &
         iceEnthalpy, &
         snowEnthalpy, &
         iceSalinity, &
         snowScatteringAerosol, &
         snowBodyAerosol, &
         iceScatteringAerosol, &
         iceBodyAerosol

    integer :: &
         nTracers, &
         iAerosol

    call MPAS_pool_get_config(block % configs, "config_use_ice_age", con
    call MPAS_pool_get_config(block % configs, "config_use_first_year_ic
    call MPAS_pool_get_config(block % configs, "config_use_level_ice", c
    call MPAS_pool_get_config(block % configs, "config_use_cesm_meltpond
    call MPAS_pool_get_config(block % configs, "config_use_level_meltpon
    call MPAS_pool_get_config(block % configs, "config_use_topo_meltpond
    call MPAS_pool_get_config(block % configs, "config_use_aerosols", co

    call MPAS_pool_get_dimension(block % dimensions, "nIceLayers", nIceL
    call MPAS_pool_get_dimension(block % dimensions, "nSnowLayers", nSno
    call MPAS_pool_get_dimension(block % dimensions, "nAerosols", nAeros

    call MPAS_pool_get_subpool(block % structs, "tracers", tracers)

    call MPAS_pool_get_array(tracers, "surfaceTemperature", surfaceTempe
    call MPAS_pool_get_array(tracers, "iceEnthalpy", iceEnthalpy, 1)
    call MPAS_pool_get_array(tracers, "snowEnthalpy", snowEnthalpy, 1)
    call MPAS_pool_get_array(tracers, "iceSalinity", iceSalinity, 1)
    call MPAS_pool_get_array(tracers, "iceAge", iceAge, 1)
    call MPAS_pool_get_array(tracers, "firstYearIceArea", firstYearIceAr
    call MPAS_pool_get_array(tracers, "levelIceArea", levelIceArea, 1)
    call MPAS_pool_get_array(tracers, "levelIceVolume", levelIceVolume, 
    call MPAS_pool_get_array(tracers, "pondArea", pondArea, 1)
    call MPAS_pool_get_array(tracers, "pondDepth", pondDepth, 1)
    call MPAS_pool_get_array(tracers, "pondLidThickness", pondLidThickne
    call MPAS_pool_get_array(tracers, "snowScatteringAerosol", snowScatt
    call MPAS_pool_get_array(tracers, "snowBodyAerosol", snowBodyAerosol
    call MPAS_pool_get_array(tracers, "iceScatteringAerosol", iceScatter
    call MPAS_pool_get_array(tracers, "iceBodyAerosol", iceBodyAerosol, 

    nTracers = 1

    ! surfaceTemperature
    tracerObject % tracerArrayCategory(nTracers,:) = surfaceTemperature(
    nTracers = nTracers + 1

    ! iceEnthalpy
    tracerObject % tracerArrayCategory(nTracers:nTracers+nIceLayers-1,:)
    nTracers = nTracers + nIceLayers

    ! snowEnthalpy
    tracerObject % tracerArrayCategory(nTracers:nTracers+nSnowLayers-1,:
    nTracers = nTracers + nSnowLayers

    ! ice Salinity
    tracerObject % tracerArrayCategory(nTracers:nTracers+nIceLayers-1,:)
    nTracers = nTracers + nIceLayers

    ! iceAge
    if (config_use_ice_age) then
       tracerObject % tracerArrayCategory(nTracers,:) = iceAge(1,:,iCell
       nTracers = nTracers + 1
    endif

    ! firstYearIceArea
    if (config_use_first_year_ice) then
       tracerObject % tracerArrayCategory(nTracers,:) = firstYearIceArea
       nTracers = nTracers + 1
    endif

    ! level ice tracers
    if (config_use_level_ice) then
       tracerObject % tracerArrayCategory(nTracers,:) = levelIceArea(1,:
       nTracers = nTracers + 1
       tracerObject % tracerArrayCategory(nTracers,:) = levelIceVolume(1
       nTracers = nTracers + 1
    endif

    ! pond tracers
    if (config_use_cesm_meltponds .or. &
        config_use_level_meltponds .or. &
        config_use_topo_meltponds) then
       tracerObject % tracerArrayCategory(nTracers,:) = pondArea(1,:,iCe
       nTracers = nTracers + 1
       tracerObject % tracerArrayCategory(nTracers,:) = pondDepth(1,:,iC
       nTracers = nTracers + 1
    endif

    ! level or topo ponds
    if (config_use_level_meltponds .or. &
        config_use_topo_meltponds) then
       tracerObject % tracerArrayCategory(nTracers,:) = pondLidThickness
       nTracers = nTracers + 1
    end if

    ! aerosols
    if (config_use_aerosols) then
       do iAerosol = 1, nAerosols

          tracerObject % tracerArrayCategory(nTracers+4*(iAerosol-1)  ,:
          tracerObject % tracerArrayCategory(nTracers+4*(iAerosol-1)+1,:
          tracerObject % tracerArrayCategory(nTracers+4*(iAerosol-1)+2,:
          tracerObject % tracerArrayCategory(nTracers+4*(iAerosol-1)+3,:

       enddo ! iAerosol
    endif

  end subroutine set_cice_physics_tracer_array_category

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_cice_physics_tracer_array_category
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 4th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine get_cice_physics_tracer_array_category(block, tracerObject,

    type(block_type), intent(inout) :: &
         block

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_ice_age, &
         config_use_first_year_ice, &
         config_use_level_ice, &
         config_use_cesm_meltponds, &
         config_use_level_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols

    integer, pointer :: &
         nIceLayers, &
         nSnowLayers, &
         nAerosols

    type(MPAS_pool_type), pointer :: &
         tracers

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         surfaceTemperature, &
         iceAge, &
         firstYearIceArea, &
         levelIceArea, &
         levelIceVolume, &
         pondArea, &
         pondDepth, &
         pondLidThickness, &
         iceEnthalpy, &
         snowEnthalpy, &
         iceSalinity, &
         snowScatteringAerosol, &
         snowBodyAerosol, &
         iceScatteringAerosol, &
         iceBodyAerosol

    integer :: &
         nTracers, &
         iAerosol

    call MPAS_pool_get_config(block % configs, "config_use_ice_age", con
    call MPAS_pool_get_config(block % configs, "config_use_first_year_ic
    call MPAS_pool_get_config(block % configs, "config_use_level_ice", c
    call MPAS_pool_get_config(block % configs, "config_use_cesm_meltpond
    call MPAS_pool_get_config(block % configs, "config_use_level_meltpon
    call MPAS_pool_get_config(block % configs, "config_use_topo_meltpond
    call MPAS_pool_get_config(block % configs, "config_use_aerosols", co

    call MPAS_pool_get_dimension(block % dimensions, "nIceLayers", nIceL
    call MPAS_pool_get_dimension(block % dimensions, "nSnowLayers", nSno
    call MPAS_pool_get_dimension(block % dimensions, "nAerosols", nAeros

    call MPAS_pool_get_subpool(block % structs, "tracers", tracers)

    call MPAS_pool_get_array(tracers, "surfaceTemperature", surfaceTempe
    call MPAS_pool_get_array(tracers, "iceEnthalpy", iceEnthalpy, 1)
    call MPAS_pool_get_array(tracers, "snowEnthalpy", snowEnthalpy, 1)
    call MPAS_pool_get_array(tracers, "iceSalinity", iceSalinity, 1)
    call MPAS_pool_get_array(tracers, "iceAge", iceAge, 1)
    call MPAS_pool_get_array(tracers, "firstYearIceArea", firstYearIceAr
    call MPAS_pool_get_array(tracers, "levelIceArea", levelIceArea, 1)
    call MPAS_pool_get_array(tracers, "levelIceVolume", levelIceVolume, 
    call MPAS_pool_get_array(tracers, "pondArea", pondArea, 1)
    call MPAS_pool_get_array(tracers, "pondDepth", pondDepth, 1)
    call MPAS_pool_get_array(tracers, "pondLidThickness", pondLidThickne
    call MPAS_pool_get_array(tracers, "snowScatteringAerosol", snowScatt
    call MPAS_pool_get_array(tracers, "snowBodyAerosol", snowBodyAerosol
    call MPAS_pool_get_array(tracers, "iceScatteringAerosol", iceScatter
    call MPAS_pool_get_array(tracers, "iceBodyAerosol", iceBodyAerosol, 

    nTracers = 1

    ! surfaceTemperature
    surfaceTemperature(1,:,iCell) = tracerObject % tracerArrayCategory(n
    nTracers = nTracers + 1

    ! iceEnthalpy
    iceEnthalpy(:,:,iCell) = tracerObject % tracerArrayCategory(nTracers
    nTracers = nTracers + nIceLayers

    ! snowEnthalpy
    snowEnthalpy(:,:,iCell) = tracerObject % tracerArrayCategory(nTracer
    nTracers = nTracers + nSnowLayers

    ! ice Salinity
    iceSalinity(:,:,iCell) = tracerObject % tracerArrayCategory(nTracers
    nTracers = nTracers + nIceLayers

    ! iceAge
    if (config_use_ice_age) then
       iceAge(1,:,iCell) = tracerObject % tracerArrayCategory(nTracers,:
       nTracers = nTracers + 1
    endif

    ! firstYearIceArea
    if (config_use_first_year_ice) then
       firstYearIceArea(1,:,iCell) = tracerObject % tracerArrayCategory(
       nTracers = nTracers + 1
    endif

    ! level ice tracers
    if (config_use_level_ice) then
       levelIceArea(1,:,iCell) = tracerObject % tracerArrayCategory(nTra
       nTracers = nTracers + 1
       levelIceVolume(1,:,iCell) = tracerObject % tracerArrayCategory(nT
       nTracers = nTracers + 1
    endif

    ! pond tracers
    if (config_use_cesm_meltponds .or. &
        config_use_level_meltponds .or. &
        config_use_topo_meltponds) then
       pondArea(1,:,iCell) = tracerObject % tracerArrayCategory(nTracers
       nTracers = nTracers + 1
       pondDepth(1,:,iCell) = tracerObject % tracerArrayCategory(nTracer
       nTracers = nTracers + 1
    endif

    ! level or topo ponds
    if (config_use_level_meltponds .or. &
        config_use_topo_meltponds) then
       pondLidThickness(1,:,iCell) = tracerObject % tracerArrayCategory(
       nTracers = nTracers + 1
    end if

    ! aerosols
    if (config_use_aerosols) then
       do iAerosol = 1, nAerosols

          snowScatteringAerosol(iAerosol,:,iCell) = tracerObject % trace
          snowBodyAerosol(iAerosol,:,iCell)       = tracerObject % trace
          iceScatteringAerosol(iAerosol,:,iCell)  = tracerObject % trace
          iceBodyAerosol(iAerosol,:,iCell)        = tracerObject % trace

       enddo ! iAerosol
    endif

  end subroutine get_cice_physics_tracer_array_category

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  set_cice_physics_tracer_array_cell
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 4th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine set_cice_physics_tracer_array_cell(block, tracerObject, iCe

    type(block_type), intent(in) :: &
         block

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_ice_age, &
         config_use_first_year_ice, &
         config_use_level_ice, &
         config_use_cesm_meltponds, &
         config_use_level_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols

    integer, pointer :: &
         nIceLayers, &
         nSnowLayers, &
         nAerosols

    type(MPAS_pool_type), pointer :: &
         tracers_aggregate

    real(kind=RKIND), dimension(:), pointer :: &
         surfaceTemperatureCell, &
         iceAgeCell, &
         firstYearIceAreaCell, &
         levelIceAreaCell, &
         levelIceVolumeCell, &
         pondAreaCell, &
         pondDepthCell, &
         pondLidThicknessCell

    real(kind=RKIND), dimension(:,:), pointer :: &
         iceEnthalpyCell, &
         snowEnthalpyCell, &
         iceSalinityCell, &
         snowScatteringAerosolCell, &
         snowBodyAerosolCell, &
         iceScatteringAerosolCell, &
         iceBodyAerosolCell

    integer :: &
         nTracers, &
         iAerosol

    call MPAS_pool_get_config(block % configs, "config_use_ice_age", con
    call MPAS_pool_get_config(block % configs, "config_use_first_year_ic
    call MPAS_pool_get_config(block % configs, "config_use_level_ice", c
    call MPAS_pool_get_config(block % configs, "config_use_cesm_meltpond
    call MPAS_pool_get_config(block % configs, "config_use_level_meltpon
    call MPAS_pool_get_config(block % configs, "config_use_topo_meltpond
    call MPAS_pool_get_config(block % configs, "config_use_aerosols", co

    call MPAS_pool_get_dimension(block % dimensions, "nIceLayers", nIceL
    call MPAS_pool_get_dimension(block % dimensions, "nSnowLayers", nSno
    call MPAS_pool_get_dimension(block % dimensions, "nAerosols", nAeros

    call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", tra

    call MPAS_pool_get_array(tracers_aggregate, "surfaceTemperatureCell"
    call MPAS_pool_get_array(tracers_aggregate, "iceEnthalpyCell", iceEn
    call MPAS_pool_get_array(tracers_aggregate, "snowEnthalpyCell", snow
    call MPAS_pool_get_array(tracers_aggregate, "iceSalinityCell", iceSa
    call MPAS_pool_get_array(tracers_aggregate, "iceAgeCell", iceAgeCell
    call MPAS_pool_get_array(tracers_aggregate, "firstYearIceAreaCell", 
    call MPAS_pool_get_array(tracers_aggregate, "levelIceAreaCell", leve
    call MPAS_pool_get_array(tracers_aggregate, "levelIceVolumeCell", le
    call MPAS_pool_get_array(tracers_aggregate, "pondAreaCell", pondArea
    call MPAS_pool_get_array(tracers_aggregate, "pondDepthCell", pondDep
    call MPAS_pool_get_array(tracers_aggregate, "pondLidThicknessCell", 
    call MPAS_pool_get_array(tracers_aggregate, "snowScatteringAerosolCe
    call MPAS_pool_get_array(tracers_aggregate, "snowBodyAerosolCell", s
    call MPAS_pool_get_array(tracers_aggregate, "iceScatteringAerosolCel
    call MPAS_pool_get_array(tracers_aggregate, "iceBodyAerosolCell", ic

    nTracers = 1

    ! surfaceTemperature
    tracerObject % tracerArrayCell(nTracers) = surfaceTemperatureCell(iC
    nTracers = nTracers + 1

    ! iceEnthalpy
    tracerObject % tracerArrayCell(nTracers:nTracers+nIceLayers-1) = ice
    nTracers = nTracers + nIceLayers

    ! snowEnthalpy
    tracerObject % tracerArrayCell(nTracers:nTracers+nSnowLayers-1) = sn
    nTracers = nTracers + nSnowLayers

    ! ice Salinity
    tracerObject % tracerArrayCell(nTracers:nTracers+nIceLayers-1) = ice
    nTracers = nTracers + nIceLayers

    ! iceAge
    if (config_use_ice_age) then
       tracerObject % tracerArrayCell(nTracers) = iceAgeCell(iCell)
       nTracers = nTracers + 1
    endif

    ! firstYearIceArea
    if (config_use_first_year_ice) then
       tracerObject % tracerArrayCell(nTracers) = firstYearIceAreaCell(i
       nTracers = nTracers + 1
    endif

    ! level ice tracers
    if (config_use_level_ice) then
       tracerObject % tracerArrayCell(nTracers) = levelIceAreaCell(iCell
       nTracers = nTracers + 1
       tracerObject % tracerArrayCell(nTracers) = levelIceVolumeCell(iCe
       nTracers = nTracers + 1
    endif

    ! pond tracers
    if (config_use_cesm_meltponds .or. &
        config_use_level_meltponds .or. &
        config_use_topo_meltponds) then
       tracerObject % tracerArrayCell(nTracers) = pondAreaCell(iCell)
       nTracers = nTracers + 1
       tracerObject % tracerArrayCell(nTracers) = pondDepthCell(iCell)
       nTracers = nTracers + 1
    endif

    ! level or topo ponds
    if (config_use_level_meltponds .or. &
        config_use_topo_meltponds) then
       tracerObject % tracerArrayCell(nTracers) = pondLidThicknessCell(i
       nTracers = nTracers + 1
    end if

    ! aerosols
    if (config_use_aerosols) then
       do iAerosol = 1, nAerosols

          tracerObject % tracerArrayCell(nTracers+4*(iAerosol-1)  ) = sn
          tracerObject % tracerArrayCell(nTracers+4*(iAerosol-1)+1) = sn
          tracerObject % tracerArrayCell(nTracers+4*(iAerosol-1)+2) = ic
          tracerObject % tracerArrayCell(nTracers+4*(iAerosol-1)+3) = ic

       enddo ! iAerosol
    endif

  end subroutine set_cice_physics_tracer_array_cell

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_cice_physics_tracer_array_cell
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 4th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine get_cice_physics_tracer_array_cell(block, tracerObject, iCe

    type(block_type), intent(inout) :: &
         block

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_ice_age, &
         config_use_first_year_ice, &
         config_use_level_ice, &
         config_use_cesm_meltponds, &
         config_use_level_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols

    integer, pointer :: &
         nIceLayers, &
         nSnowLayers, &
         nAerosols

    type(MPAS_pool_type), pointer :: &
         tracers_aggregate

    real(kind=RKIND), dimension(:), pointer :: &
         surfaceTemperatureCell, &
         iceAgeCell, &
         firstYearIceAreaCell, &
         levelIceAreaCell, &
         levelIceVolumeCell, &
         pondAreaCell, &
         pondDepthCell, &
         pondLidThicknessCell

    real(kind=RKIND), dimension(:,:), pointer :: &
         iceEnthalpyCell, &
         snowEnthalpyCell, &
         iceSalinityCell, &
         snowScatteringAerosolCell, &
         snowBodyAerosolCell, &
         iceScatteringAerosolCell, &
         iceBodyAerosolCell

    integer :: &
         nTracers, &
         iAerosol

    call MPAS_pool_get_config(block % configs, "config_use_ice_age", con
    call MPAS_pool_get_config(block % configs, "config_use_first_year_ic
    call MPAS_pool_get_config(block % configs, "config_use_level_ice", c
    call MPAS_pool_get_config(block % configs, "config_use_cesm_meltpond
    call MPAS_pool_get_config(block % configs, "config_use_level_meltpon
    call MPAS_pool_get_config(block % configs, "config_use_topo_meltpond
    call MPAS_pool_get_config(block % configs, "config_use_aerosols", co

    call MPAS_pool_get_dimension(block % dimensions, "nIceLayers", nIceL
    call MPAS_pool_get_dimension(block % dimensions, "nSnowLayers", nSno
    call MPAS_pool_get_dimension(block % dimensions, "nAerosols", nAeros

    call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", tra

    call MPAS_pool_get_array(tracers_aggregate, "surfaceTemperatureCell"
    call MPAS_pool_get_array(tracers_aggregate, "iceEnthalpyCell", iceEn
    call MPAS_pool_get_array(tracers_aggregate, "snowEnthalpyCell", snow
    call MPAS_pool_get_array(tracers_aggregate, "iceSalinityCell", iceSa
    call MPAS_pool_get_array(tracers_aggregate, "iceAgeCell", iceAgeCell
    call MPAS_pool_get_array(tracers_aggregate, "firstYearIceAreaCell", 
    call MPAS_pool_get_array(tracers_aggregate, "levelIceAreaCell", leve
    call MPAS_pool_get_array(tracers_aggregate, "levelIceVolumeCell", le
    call MPAS_pool_get_array(tracers_aggregate, "pondAreaCell", pondArea
    call MPAS_pool_get_array(tracers_aggregate, "pondDepthCell", pondDep
    call MPAS_pool_get_array(tracers_aggregate, "pondLidThicknessCell", 
    call MPAS_pool_get_array(tracers_aggregate, "snowScatteringAerosolCe
    call MPAS_pool_get_array(tracers_aggregate, "snowBodyAerosolCell", s
    call MPAS_pool_get_array(tracers_aggregate, "iceScatteringAerosolCel
    call MPAS_pool_get_array(tracers_aggregate, "iceBodyAerosolCell", ic

    nTracers = 1

    ! surfaceTemperature
    surfaceTemperatureCell(iCell) = tracerObject % tracerArrayCell(nTrac
    nTracers = nTracers + 1

    ! iceEnthalpy
    iceEnthalpyCell(:,iCell) = tracerObject % tracerArrayCell(nTracers:n
    nTracers = nTracers + nIceLayers

    ! snowEnthalpy
    snowEnthalpyCell(:,iCell) = tracerObject % tracerArrayCell(nTracers:
    nTracers = nTracers + nSnowLayers

    ! ice Salinity
    iceSalinityCell(:,iCell) = tracerObject % tracerArrayCell(nTracers:n
    nTracers = nTracers + nIceLayers

    ! iceAge
    if (config_use_ice_age) then
       iceAgeCell(iCell) = tracerObject % tracerArrayCell(nTracers)
       nTracers = nTracers + 1
    endif

    ! firstYearIceArea
    if (config_use_first_year_ice) then
       firstYearIceAreaCell(iCell) = tracerObject % tracerArrayCell(nTra
       nTracers = nTracers + 1
    endif

    ! level ice tracers
    if (config_use_level_ice) then
       levelIceAreaCell(iCell) = tracerObject % tracerArrayCell(nTracers
       nTracers = nTracers + 1
       levelIceVolumeCell(iCell) = tracerObject % tracerArrayCell(nTrace
       nTracers = nTracers + 1
    endif

    ! pond tracers
    if (config_use_cesm_meltponds .or. &
        config_use_level_meltponds .or. &
        config_use_topo_meltponds) then
       pondAreaCell(iCell) = tracerObject % tracerArrayCell(nTracers)
       nTracers = nTracers + 1
       pondDepthCell(iCell) = tracerObject % tracerArrayCell(nTracers)
       nTracers = nTracers + 1
    endif

    ! level or topo ponds
    if (config_use_level_meltponds .or. &
        config_use_topo_meltponds) then
       pondLidThicknessCell(iCell) = tracerObject % tracerArrayCell(nTra
       nTracers = nTracers + 1
    end if

    ! aerosols
    if (config_use_aerosols) then
       do iAerosol = 1, nAerosols

          snowScatteringAerosolCell(iAerosol,iCell) = tracerObject % tra
          snowBodyAerosolCell(iAerosol,iCell)       = tracerObject % tra
          iceScatteringAerosolCell(iAerosol,iCell)  = tracerObject % tra
          iceBodyAerosolCell(iAerosol,iCell)        = tracerObject % tra

       enddo ! iAerosol
    endif

  end subroutine get_cice_physics_tracer_array_cell

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  set_cice_biogeochemistry_array_category
!
!> \brief
!> \author Nicole Jeffery
!> \date 12th September 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine set_cice_biogeochemistry_tracer_array_category(block, trace

    type(block_type), intent(in) :: &
         block

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_skeletal_biochemistry, &
         config_use_vertical_biochemistry, &
         config_use_vertical_zsalinity, &
         config_use_vertical_tracers, &
         config_use_brine, &
         config_use_nitrate, &
         config_use_carbon, &
         config_use_ammonium, &
         config_use_silicate, &
         config_use_DMS, &
         config_use_nonreactive, &
         config_use_humics, &
         config_use_DON, &
         config_use_iron, &
         config_use_zaerosols

    integer, pointer :: &
         nBioLayersP3, &
         nBioLayers, &
         nAlgae, &
         nDOC, &
         nDIC, &
         nDON, &
         nParticulateIron, &
         nDissolvedIron, &
         nzAerosols

    type(MPAS_pool_type), pointer :: &
         tracers

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         skeletalAlgaeConc, &
         skeletalDOCConc, &
         skeletalDICConc, &
         skeletalDONConc, &
         skeletalDissolvedIronConc, &
         skeletalParticulateIronConc, &
         skeletalNitrateConc, &
         skeletalSilicateConc, &
         skeletalAmmoniumConc, &
         skeletalDMSConc, &
         skeletalDMSPpConc, &
         skeletalDMSPdConc, &
         skeletalNonreactiveConc, &
         skeletalHumicsConc, &
         verticalAlgaeConc, &
         verticalDOCConc, &
         verticalDICConc, &
         verticalDONConc, &
         verticalNitrateConc, &
         verticalSilicateConc, &
         verticalAmmoniumConc, &
         verticalDMSConc, &
         verticalDMSPpConc, &
         verticalDMSPdConc, &
         verticalNonreactiveConc, &
         verticalHumicsConc, &
         verticalParticulateIronConc, &
         verticalDissolvedIronConc, &
         verticalAerosolsConc, &
         verticalSalinity, &
         brineFraction, &
         mobileFraction

    integer :: &
         iBioTracers, &
         iBioCount, &
         iLayers

    call MPAS_pool_get_config(block % configs, "config_use_skeletal_bioc
    call MPAS_pool_get_config(block % configs, "config_use_vertical_zsal
    call MPAS_pool_get_config(block % configs, "config_use_vertical_bioc
    call MPAS_pool_get_config(block % configs, "config_use_vertical_trac
    call MPAS_pool_get_config(block % configs, "config_use_brine", confi
    call MPAS_pool_get_config(block % configs, "config_use_nitrate", con
    call MPAS_pool_get_config(block % configs, "config_use_carbon", conf
    call MPAS_pool_get_config(block % configs, "config_use_ammonium",con
    call MPAS_pool_get_config(block % configs, "config_use_silicate",con
    call MPAS_pool_get_config(block % configs, "config_use_DMS",config_u
    call MPAS_pool_get_config(block % configs, "config_use_nonreactive",
    call MPAS_pool_get_config(block % configs, "config_use_humics",confi
    call MPAS_pool_get_config(block % configs, "config_use_DON",config_u
    call MPAS_pool_get_config(block % configs, "config_use_iron",config_
    call MPAS_pool_get_config(block % configs, "config_use_zaerosols",co

    call MPAS_pool_get_dimension(block % dimensions, "nBioLayers", nBioL
    call MPAS_pool_get_dimension(block % dimensions, "nBioLayersP3", nBi
    call MPAS_pool_get_dimension(block % dimensions, "nzAerosols", nzAer
    call MPAS_pool_get_dimension(block % dimensions, "nAlgae", nAlgae)
    call MPAS_pool_get_dimension(block % dimensions, "nDOC", nDOC)
    call MPAS_pool_get_dimension(block % dimensions, "nDIC", nDIC)
    call MPAS_pool_get_dimension(block % dimensions, "nDON", nDON)
    call MPAS_pool_get_dimension(block % dimensions, "nParticulateIron",
    call MPAS_pool_get_dimension(block % dimensions, "nDissolvedIron", n

    call MPAS_pool_get_subpool(block % structs, "tracers", tracers)

    call MPAS_pool_get_array(tracers, "skeletalAlgaeConc", skeletalAlgae
    call MPAS_pool_get_array(tracers, "skeletalDOCConc", skeletalDOCConc
    call MPAS_pool_get_array(tracers, "skeletalDICConc", skeletalDICConc
    call MPAS_pool_get_array(tracers, "skeletalDONConc", skeletalDONConc
    call MPAS_pool_get_array(tracers, "skeletalNitrateConc", skeletalNit
    call MPAS_pool_get_array(tracers, "skeletalSilicateConc", skeletalSi
    call MPAS_pool_get_array(tracers, "skeletalAmmoniumConc", skeletalAm
    call MPAS_pool_get_array(tracers, "skeletalDMSConc", skeletalDMSConc
    call MPAS_pool_get_array(tracers, "skeletalDMSPpConc", skeletalDMSPp
    call MPAS_pool_get_array(tracers, "skeletalDMSPdConc", skeletalDMSPd
    call MPAS_pool_get_array(tracers, "skeletalNonreactiveConc", skeleta
    call MPAS_pool_get_array(tracers, "skeletalHumicsConc", skeletalHumi
    call MPAS_pool_get_array(tracers, "skeletalParticulateIronConc", ske
    call MPAS_pool_get_array(tracers, "skeletalDissolvedIronConc", skele
    call MPAS_pool_get_array(tracers, "verticalAlgaeConc", verticalAlgae
    call MPAS_pool_get_array(tracers, "verticalDOCConc", verticalDOCConc
    call MPAS_pool_get_array(tracers, "verticalDICConc", verticalDICConc
    call MPAS_pool_get_array(tracers, "verticalDONConc", verticalDONConc
    call MPAS_pool_get_array(tracers, "verticalNitrateConc", verticalNit
    call MPAS_pool_get_array(tracers, "verticalSilicateConc", verticalSi
    call MPAS_pool_get_array(tracers, "verticalAmmoniumConc", verticalAm
    call MPAS_pool_get_array(tracers, "verticalDMSConc", verticalDMSConc
    call MPAS_pool_get_array(tracers, "verticalDMSPpConc", verticalDMSPp
    call MPAS_pool_get_array(tracers, "verticalDMSPdConc", verticalDMSPd
    call MPAS_pool_get_array(tracers, "verticalNonreactiveConc", vertica
    call MPAS_pool_get_array(tracers, "verticalHumicsConc", verticalHumi
    call MPAS_pool_get_array(tracers, "verticalParticulateIronConc", ver
    call MPAS_pool_get_array(tracers, "verticalDissolvedIronConc", verti
    call MPAS_pool_get_array(tracers, "verticalAerosolsConc", verticalAe
    call MPAS_pool_get_array(tracers, "verticalSalinity", verticalSalini
    call MPAS_pool_get_array(tracers, "brineFraction", brineFraction, 1)
    call MPAS_pool_get_array(tracers, "mobileFraction", mobileFraction, 

    ! biogeochemistry

    ! brine height fraction
    if (config_use_brine) &
         tracerObject % tracerArrayCategory(tracerObject % index_brineFr

    if (config_use_skeletal_biochemistry) then

       ! algal nitrogen
       do iBioTracers = 1, nAlgae
          tracerObject % tracerArrayCategory(tracerObject % index_algaeC
               skeletalAlgaeConc(iBioTracers,:,iCell)
       enddo

       ! nitrate
       if (config_use_nitrate) &
            tracerObject % tracerArrayCategory(tracerObject % index_nitr

       ! DOC
       if (config_use_carbon) then
          do iBioTracers = 1, nDOC
             tracerObject % tracerArrayCategory(tracerObject % index_DOC
          enddo

          ! DIC
          do iBioTracers = 1, nDIC
             tracerObject % tracerArrayCategory(tracerObject % index_DIC
          enddo
       endif

       ! DON
       if (config_use_DON) then
          do iBioTracers = 1, nDON
             tracerObject % tracerArrayCategory(tracerObject % index_DON
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) &
            tracerObject % tracerArrayCategory(tracerObject % index_ammo

       ! silicate
       if (config_use_silicate) &
            tracerObject % tracerArrayCategory(tracerObject % index_sili

       ! DMS, DMSPp, DMSPd
       if (config_use_DMS) then
          tracerObject % tracerArrayCategory(tracerObject % index_DMSCon
          tracerObject % tracerArrayCategory(tracerObject % index_DMSPpC
          tracerObject % tracerArrayCategory(tracerObject % index_DMSPdC
       endif

       ! nonreactive mobile tracer
       if (config_use_nonreactive) &
            tracerObject % tracerArrayCategory(tracerObject % index_nonr
       ! humic material
       if (config_use_humics) &
            tracerObject % tracerArrayCategory(tracerObject % index_humi

       ! Particulate and dissovled Iron
       if (config_use_iron) then
          do iBioTracers = 1, nParticulateIron
             tracerObject % tracerArrayCategory(tracerObject % index_par
                  skeletalParticulateIronConc(iBioTracers,:,iCell)
          enddo
          do iBioTracers = 1, nDissolvedIron
             tracerObject % tracerArrayCategory(tracerObject % index_dis
                  skeletalDissolvedIronConc(iBioTracers,:,iCell)
          enddo
       endif

    elseif (config_use_vertical_tracers) then

       ! Fraction of biogeochemical tracer in the mobile phase
       do iLayers = 1, tracerObject % nBioTracers
          tracerObject % tracerArrayCategory(tracerObject % index_mobile
       enddo

       ! algal nitrogen
       if (config_use_vertical_biochemistry) then
          iBioCount = 0
          do iBioTracers = 1, nAlgae
             do iLayers = 1,nBioLayersP3
                iBiocount = iBiocount + 1
                tracerObject % tracerArrayCategory(tracerObject % index_
                     verticalAlgaeConc(iBioCount,:,iCell)
             enddo
          enddo
       endif

       ! nitrate
       if (config_use_nitrate) then
          do iLayers = 1, nBioLayersP3
             tracerObject % tracerArrayCategory(tracerObject % index_nit
                  verticalNitrateConc(iLayers,:,iCell)
          enddo
       endif

       ! DOC
       if (config_use_carbon) then
          iBioCount = 0
          do iBioTracers = 1, nDOC
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCategory(tracerObject % index_
                     verticalDOCConc(iBioCount,:,iCell)
             enddo
          enddo
          iBioCount = 0

          ! DIC
          do iBioTracers = 1, nDIC
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCategory(tracerObject % index_
                     verticalDICConc(iBioCount,:,iCell)
             enddo
          enddo
       endif

       ! DON
       if (config_use_DON) then
          iBioCount = 0
          do iBioTracers = 1, nDON
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCategory(tracerObject % index_
                     verticalDONConc(iBioCount,:,iCell)
             enddo
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) then
          do iLayers = 1, nBioLayersP3
             tracerObject % tracerArrayCategory(tracerObject % index_amm
                  verticalAmmoniumConc(iLayers,:,iCell)
          enddo
       endif

       ! silicate
       if (config_use_silicate) then
          do iLayers = 1, nBioLayersP3
             tracerObject % tracerArrayCategory(tracerObject % index_sil
                  verticalSilicateConc(iLayers,:,iCell)
          enddo
       endif

       ! DMS, DMSPp, DMSPd
       if (config_use_DMS) then
          do iLayers = 1, nBioLayersP3
             tracerObject % tracerArrayCategory(tracerObject % index_DMS
             tracerObject % tracerArrayCategory(tracerObject % index_DMS
             tracerObject % tracerArrayCategory(tracerObject % index_DMS
          enddo
       endif

       ! nonreactive purely mobile tracers
       if (config_use_nonreactive) then
          do iLayers = 1, nBioLayersP3
             tracerObject % tracerArrayCategory(tracerObject % index_non
                  verticalNonreactiveConc(iLayers,:,iCell)
          enddo
       endif

       ! humic material
       if (config_use_humics) then
          do iLayers = 1, nBioLayersP3
             tracerObject % tracerArrayCategory(tracerObject % index_hum
          enddo
       endif

       ! particulate and dissolved Iron
       if (config_use_iron) then
          iBioCount = 0
          do iBioTracers = 1, nParticulateIron
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCategory(tracerObject % index_
                     verticalParticulateIronConc(iBioCount,:,iCell)
             enddo
          enddo
          iBioCount = 0
          do iBioTracers = 1, nDissolvedIron
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCategory(tracerObject % index_
                     verticalDissolvedIronConc(iBioCount,:,iCell)
             enddo
          enddo
       endif

       ! black carbon and dust aerosols
       if (config_use_zaerosols) then
          iBioCount = 0
          do iBioTracers = 1, nzAerosols
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCategory(tracerObject % index_
                     verticalAerosolsConc(iBioCount,:,iCell)
             enddo
          enddo
       endif

       ! salinity used with BL99 thermodynamics
       if (config_use_vertical_zsalinity) then
          do iLayers = 1, nBioLayers
             tracerObject % tracerArrayCategory(tracerObject % index_ver
                  verticalSalinity(iLayers,:,iCell)
          enddo
       endif
    endif

  end subroutine set_cice_biogeochemistry_tracer_array_category

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_cice_biogeochemistry_array_category
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 23rd September 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine get_cice_biogeochemistry_tracer_array_category(block, trace

    type(block_type), intent(inout) :: &
         block

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_skeletal_biochemistry, &
         config_use_vertical_biochemistry, &
         config_use_vertical_zsalinity, &
         config_use_vertical_tracers, &
         config_use_brine, &
         config_use_nitrate, &
         config_use_carbon, &
         config_use_ammonium, &
         config_use_silicate, &
         config_use_DMS, &
         config_use_nonreactive, &
         config_use_humics, &
         config_use_DON, &
         config_use_iron, &
         config_use_zaerosols

    integer, pointer :: &
         nBioLayersP3, &
         nBioLayers, &
         nAlgae, &
         nDOC, &
         nDIC, &
         nDON, &
         nParticulateIron, &
         nDissolvedIron, &
         nzAerosols

    type(MPAS_pool_type), pointer :: &
         tracers

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         skeletalAlgaeConc, &
         skeletalDOCConc, &
         skeletalDICConc, &
         skeletalDONConc, &
         skeletalDissolvedIronConc, &
         skeletalParticulateIronConc, &
         skeletalNitrateConc, &
         skeletalSilicateConc, &
         skeletalAmmoniumConc, &
         skeletalDMSConc, &
         skeletalDMSPpConc, &
         skeletalDMSPdConc, &
         skeletalNonreactiveConc, &
         skeletalHumicsConc, &
         verticalAlgaeConc, &
         verticalDOCConc, &
         verticalDICConc, &
         verticalDONConc, &
         verticalNitrateConc, &
         verticalSilicateConc, &
         verticalAmmoniumConc, &
         verticalDMSConc, &
         verticalDMSPpConc, &
         verticalDMSPdConc, &
         verticalNonreactiveConc, &
         verticalHumicsConc, &
         verticalParticulateIronConc, &
         verticalDissolvedIronConc, &
         verticalAerosolsConc, &
         verticalSalinity, &
         brineFraction, &
         mobileFraction

    integer :: &
         iBioTracers, &
         iBioCount, &
         iLayers

    call MPAS_pool_get_config(block % configs, "config_use_skeletal_bioc
    call MPAS_pool_get_config(block % configs, "config_use_vertical_bioc
    call MPAS_pool_get_config(block % configs, "config_use_vertical_zsal
    call MPAS_pool_get_config(block % configs, "config_use_vertical_trac
    call MPAS_pool_get_config(block % configs, "config_use_brine", confi
    call MPAS_pool_get_config(block % configs, "config_use_nitrate", con
    call MPAS_pool_get_config(block % configs, "config_use_carbon", conf
    call MPAS_pool_get_config(block % configs, "config_use_ammonium",con
    call MPAS_pool_get_config(block % configs, "config_use_silicate",con
    call MPAS_pool_get_config(block % configs, "config_use_DMS",config_u
    call MPAS_pool_get_config(block % configs, "config_use_nonreactive",
    call MPAS_pool_get_config(block % configs, "config_use_humics",confi
    call MPAS_pool_get_config(block % configs, "config_use_DON",config_u
    call MPAS_pool_get_config(block % configs, "config_use_iron",config_
    call MPAS_pool_get_config(block % configs, "config_use_zaerosols",co

    call MPAS_pool_get_dimension(block % dimensions, "nBioLayers", nBioL
    call MPAS_pool_get_dimension(block % dimensions, "nBioLayersP3", nBi
    call MPAS_pool_get_dimension(block % dimensions, "nzAerosols", nzAer
    call MPAS_pool_get_dimension(block % dimensions, "nAlgae", nAlgae)
    call MPAS_pool_get_dimension(block % dimensions, "nDOC", nDOC)
    call MPAS_pool_get_dimension(block % dimensions, "nDIC", nDIC)
    call MPAS_pool_get_dimension(block % dimensions, "nDON", nDON)
    call MPAS_pool_get_dimension(block % dimensions, "nParticulateIron",
    call MPAS_pool_get_dimension(block % dimensions, "nDissolvedIron", n

    call MPAS_pool_get_subpool(block % structs, "tracers", tracers)

    call MPAS_pool_get_array(tracers, "skeletalAlgaeConc", skeletalAlgae
    call MPAS_pool_get_array(tracers, "skeletalDOCConc", skeletalDOCConc
    call MPAS_pool_get_array(tracers, "skeletalDICConc", skeletalDICConc
    call MPAS_pool_get_array(tracers, "skeletalDONConc", skeletalDONConc
    call MPAS_pool_get_array(tracers, "skeletalNitrateConc", skeletalNit
    call MPAS_pool_get_array(tracers, "skeletalSilicateConc", skeletalSi
    call MPAS_pool_get_array(tracers, "skeletalAmmoniumConc", skeletalAm
    call MPAS_pool_get_array(tracers, "skeletalDMSConc", skeletalDMSConc
    call MPAS_pool_get_array(tracers, "skeletalDMSPpConc", skeletalDMSPp
    call MPAS_pool_get_array(tracers, "skeletalDMSPdConc", skeletalDMSPd
    call MPAS_pool_get_array(tracers, "skeletalNonreactiveConc", skeleta
    call MPAS_pool_get_array(tracers, "skeletalHumicsConc", skeletalHumi
    call MPAS_pool_get_array(tracers, "skeletalParticulateIronConc", ske
    call MPAS_pool_get_array(tracers, "skeletalDissolvedIronConc", skele
    call MPAS_pool_get_array(tracers, "verticalAlgaeConc", verticalAlgae
    call MPAS_pool_get_array(tracers, "verticalDOCConc", verticalDOCConc
    call MPAS_pool_get_array(tracers, "verticalDICConc", verticalDICConc
    call MPAS_pool_get_array(tracers, "verticalDONConc", verticalDONConc
    call MPAS_pool_get_array(tracers, "verticalNitrateConc", verticalNit
    call MPAS_pool_get_array(tracers, "verticalSilicateConc", verticalSi
    call MPAS_pool_get_array(tracers, "verticalAmmoniumConc", verticalAm
    call MPAS_pool_get_array(tracers, "verticalDMSConc", verticalDMSConc
    call MPAS_pool_get_array(tracers, "verticalDMSPpConc", verticalDMSPp
    call MPAS_pool_get_array(tracers, "verticalDMSPdConc", verticalDMSPd
    call MPAS_pool_get_array(tracers, "verticalNonreactiveConc", vertica
    call MPAS_pool_get_array(tracers, "verticalHumicsConc", verticalHumi
    call MPAS_pool_get_array(tracers, "verticalParticulateIronConc", ver
    call MPAS_pool_get_array(tracers, "verticalDissolvedIronConc", verti
    call MPAS_pool_get_array(tracers, "verticalAerosolsConc", verticalAe
    call MPAS_pool_get_array(tracers, "verticalSalinity", verticalSalini
    call MPAS_pool_get_array(tracers, "brineFraction", brineFraction, 1)
    call MPAS_pool_get_array(tracers, "mobileFraction", mobileFraction, 

    ! biogeochemistry
    ! brine height fraction
    if (config_use_brine) &
         brineFraction(1,:,iCell) = tracerObject % tracerArrayCategory(t

    if (config_use_skeletal_biochemistry) then

       ! algal nitrogen
       do iBioTracers = 1, nAlgae
          skeletalAlgaeConc(iBioTracers,:,iCell) = &
               tracerObject % tracerArrayCategory(tracerObject % index_a
       enddo

       ! nitrate
       if (config_use_nitrate) &
            skeletalNitrateConc(1,:,iCell) = tracerObject % tracerArrayC

       if (config_use_carbon) then

          ! DOC
          do iBioTracers = 1, nDOC
             skeletalDOCConc(iBioTracers,:,iCell) = &
                  tracerObject % tracerArrayCategory(tracerObject % inde
          enddo

          ! DIC
          do iBioTracers = 1, nDIC
             skeletalDICConc(iBioTracers,:,iCell) = &
                  tracerObject % tracerArrayCategory(tracerObject % inde
          enddo
       endif

       ! DON
       if (config_use_DON) then
          do iBioTracers = 1, nDON
             skeletalDONConc(iBioTracers,:,iCell) = tracerObject % trace
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) &
            skeletalAmmoniumConc(1,:,iCell) = tracerObject % tracerArray
       ! silicate
       if (config_use_silicate) &
            skeletalSilicateConc(1,:,iCell) = tracerObject % tracerArray
       ! DNS, DMSPp, DMSPd
       if (config_use_DMS) then
          skeletalDMSConc(1,:,iCell) = tracerObject % tracerArrayCategor
          skeletalDMSPpConc(1,:,iCell) = tracerObject % tracerArrayCateg
          skeletalDMSPdConc(1,:,iCell) = tracerObject % tracerArrayCateg
       endif

       ! nonreactive tracer
       if (config_use_nonreactive) &
            skeletalNonreactiveConc(1,:,iCell) = tracerObject % tracerAr
       ! humic material
       if (config_use_humics) &
            skeletalHumicsConc(1,:,iCell) = tracerObject % tracerArrayCa

       if (config_use_iron) then

          ! Particulate Iron
          do iBioTracers = 1, nParticulateIron
             skeletalParticulateIronConc(iBioTracers,:,iCell) = &
                  tracerObject % tracerArrayCategory(tracerObject % inde
          enddo

          ! Dissolved Iron
          do iBioTracers = 1, nDissolvedIron
             skeletalDissolvedIronConc(iBioTracers,:,iCell) = &
                  tracerObject % tracerArrayCategory(tracerObject % inde
          enddo
       endif

    elseif (config_use_vertical_tracers) then

       ! fraction of biogeochemical tracer in the mobile phase
       do iLayers = 1, tracerObject % nBioTracers
          mobileFraction(iLayers,:,iCell) = tracerObject % tracerArrayCa
       enddo

       if (config_use_vertical_biochemistry) then
          iBioCount = 0

          ! algal nitrogen
          do iBioTracers = 1, nAlgae
             do iLayers = 1,nBioLayersP3
                iBiocount = iBiocount + 1
                verticalAlgaeConc(iBioCount,:,iCell) = &
                     tracerObject % tracerArrayCategory(tracerObject % i
             enddo
          enddo
       endif

       ! nitrate
       if (config_use_nitrate) then
          do iLayers = 1, nBioLayersP3
             verticalNitrateConc(iLayers,:,iCell) = &
                  tracerObject % tracerArrayCategory(tracerObject % inde
          enddo
       endif

       if (config_use_carbon) then
          iBioCount = 0

          ! DOC
          do iBioTracers = 1, nDOC
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalDOCConc(iBioCount,:,iCell) = &
                     tracerObject % tracerArrayCategory(tracerObject % i
             enddo
          enddo
          iBioCount = 0

          ! DIC
          do iBioTracers = 1, nDIC
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalDICConc(iBioCount,:,iCell) = &
                     tracerObject % tracerArrayCategory(tracerObject % i
             enddo
          enddo
       endif

       ! DON
       if (config_use_DON) then
          iBioCount = 0
          do iBioTracers = 1, nDON
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalDONConc(iBioCount,:,iCell) = &
                     tracerObject % tracerArrayCategory(tracerObject % i
             enddo
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) then
          do iLayers = 1, nBioLayersP3
             verticalAmmoniumConc(iLayers,:,iCell) = &
                  tracerObject % tracerArrayCategory(tracerObject % inde
          enddo
       endif

       ! silicate
       if (config_use_silicate) then
          do iLayers = 1, nBioLayersP3
             verticalSilicateConc(iLayers,:,iCell) = &
                  tracerObject % tracerArrayCategory(tracerObject % inde
          enddo
       endif

       ! DMS, DMSPp, DMSPd
       if (config_use_DMS) then
          do iLayers = 1, nBioLayersP3
             verticalDMSConc(iLayers,:,iCell) = tracerObject % tracerArr
             verticalDMSPpConc(iLayers,:,iCell) = tracerObject % tracerA
             verticalDMSPdConc(iLayers,:,iCell) = tracerObject % tracerA
          enddo
       endif

       ! nonreactive tracer
       if (config_use_nonreactive) then
          do iLayers = 1, nBioLayersP3
             verticalNonreactiveConc(iLayers,:,iCell) = &
                  tracerObject % tracerArrayCategory(tracerObject % inde
          enddo
       endif

       ! humic material
       if (config_use_humics) then
          do iLayers = 1, nBioLayersP3
             verticalHumicsConc(iLayers,:,iCell) = tracerObject % tracer
          enddo
       endif

       if (config_use_iron) then
          iBioCount = 0

          ! particulate iron
          do iBioTracers = 1, nParticulateIron
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalParticulateIronConc(iBioCount,:,iCell) = &
                     tracerObject % tracerArrayCategory(tracerObject % i
             enddo
          enddo
          iBioCount = 0

          ! dissolved iron
          do iBioTracers = 1, nDissolvedIron
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalDissolvedIronConc(iBioCount,:,iCell) = &
                     tracerObject % tracerArrayCategory(tracerObject % i
             enddo
          enddo
       endif

       ! black carbon and dust aerosols
       if (config_use_zaerosols) then
          iBioCount = 0
          do iBioTracers = 1, nzAerosols
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalAerosolsConc(iBioCount,:,iCell) = &
                     tracerObject % tracerArrayCategory(tracerObject % i
             enddo
          enddo
       endif

       ! salinity used with BL99 thermodynamics
       if (config_use_vertical_zsalinity) then
          do iLayers = 1, nBioLayers
             verticalSalinity(iLayers,:,iCell) = &
                  tracerObject % tracerArrayCategory(tracerObject % inde
          enddo
       endif
    endif

  end subroutine get_cice_biogeochemistry_tracer_array_category

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  set_cice_biogeochemistry_array_cell
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 23rd September 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine set_cice_biogeochemistry_tracer_array_cell(block, tracerObj

    type(block_type), intent(in) :: &
         block

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_skeletal_biochemistry, &
         config_use_vertical_biochemistry, &
         config_use_vertical_zsalinity, &
         config_use_vertical_tracers, &
         config_use_brine, &
         config_use_nitrate, &
         config_use_carbon, &
         config_use_ammonium, &
         config_use_silicate, &
         config_use_DMS, &
         config_use_nonreactive, &
         config_use_humics, &
         config_use_DON, &
         config_use_iron, &
         config_use_zaerosols

    integer, pointer :: &
         nBioLayersP3, &
         nBioLayersP1, &
         nBioLayers, &
         nAlgae, &
         nDOC, &
         nDIC, &
         nDON, &
         nParticulateIron, &
         nDissolvedIron, &
         nzAerosols

    type(MPAS_pool_type), pointer :: &
         tracers_aggregate

    real(kind=RKIND), dimension(:), pointer :: &
         brineFractionCell

    real(kind=RKIND), dimension(:,:), pointer :: &
         skeletalAlgaeConcCell, &
         skeletalDOCConcCell, &
         skeletalDICConcCell, &
         skeletalDONConcCell, &
         skeletalDissolvedIronConcCell, &
         skeletalParticulateIronConcCell, &
         skeletalNitrateConcCell, &
         skeletalSilicateConcCell, &
         skeletalAmmoniumConcCell, &
         skeletalDMSConcCell, &
         skeletalDMSPpConcCell, &
         skeletalDMSPdConcCell, &
         skeletalNonreactiveConcCell, &
         skeletalHumicsConcCell, &
         verticalAlgaeConcCell, &
         verticalDOCConcCell, &
         verticalDICConcCell, &
         verticalDONConcCell, &
         verticalNitrateConcCell, &
         verticalSilicateConcCell, &
         verticalAmmoniumConcCell, &
         verticalDMSConcCell, &
         verticalDMSPpConcCell, &
         verticalDMSPdConcCell, &
         verticalNonreactiveConcCell, &
         verticalHumicsConcCell, &
         verticalParticulateIronConcCell, &
         verticalDissolvedIronConcCell, &
         verticalAerosolsConcCell, &
         verticalSalinityCell, &
         verticalAlgaeIceCell, &
         verticalDOCIceCell, &
         verticalDICIceCell, &
         verticalDONIceCell, &
         verticalNitrateIceCell, &
         verticalSilicateIceCell, &
         verticalAmmoniumIceCell, &
         verticalDMSIceCell, &
         verticalDMSPpIceCell, &
         verticalDMSPdIceCell, &
         verticalNonreactiveIceCell, &
         verticalHumicsIceCell, &
         verticalParticulateIronIceCell, &
         verticalDissolvedIronIceCell, &
         verticalAerosolsIceCell

    integer :: &
         iBioTracers, &
         iBioCount, &
         iLayers, &
         iSnowCount, &
         iIceCount, &
         iBioData

    call MPAS_pool_get_config(block % configs, "config_use_skeletal_bioc
    call MPAS_pool_get_config(block % configs, "config_use_vertical_bioc
    call MPAS_pool_get_config(block % configs, "config_use_vertical_zsal
    call MPAS_pool_get_config(block % configs, "config_use_vertical_trac
    call MPAS_pool_get_config(block % configs, "config_use_brine", confi
    call MPAS_pool_get_config(block % configs, "config_use_nitrate", con
    call MPAS_pool_get_config(block % configs, "config_use_carbon", conf
    call MPAS_pool_get_config(block % configs, "config_use_ammonium",con
    call MPAS_pool_get_config(block % configs, "config_use_silicate",con
    call MPAS_pool_get_config(block % configs, "config_use_DMS",config_u
    call MPAS_pool_get_config(block % configs, "config_use_nonreactive",
    call MPAS_pool_get_config(block % configs, "config_use_humics",confi
    call MPAS_pool_get_config(block % configs, "config_use_DON",config_u
    call MPAS_pool_get_config(block % configs, "config_use_iron",config_
    call MPAS_pool_get_config(block % configs, "config_use_zaerosols",co

    call MPAS_pool_get_dimension(block % dimensions, "nBioLayers", nBioL
    call MPAS_pool_get_dimension(block % dimensions, "nBioLayersP3", nBi
    call MPAS_pool_get_dimension(block % dimensions, "nBioLayersP1", nBi
    call MPAS_pool_get_dimension(block % dimensions, "nzAerosols", nzAer
    call MPAS_pool_get_dimension(block % dimensions, "nAlgae", nAlgae)
    call MPAS_pool_get_dimension(block % dimensions, "nDOC", nDOC)
    call MPAS_pool_get_dimension(block % dimensions, "nDIC", nDIC)
    call MPAS_pool_get_dimension(block % dimensions, "nDON", nDON)
    call MPAS_pool_get_dimension(block % dimensions, "nParticulateIron",
    call MPAS_pool_get_dimension(block % dimensions, "nDissolvedIron", n

    call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", tra

    call MPAS_pool_get_array(tracers_aggregate, "skeletalAlgaeConcCell",
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDOCConcCell", s
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDICConcCell", s
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDONConcCell", s
    call MPAS_pool_get_array(tracers_aggregate, "skeletalNitrateConcCell
    call MPAS_pool_get_array(tracers_aggregate, "skeletalSilicateConcCel
    call MPAS_pool_get_array(tracers_aggregate, "skeletalAmmoniumConcCel
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDMSConcCell", s
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDMSPpConcCell",
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDMSPdConcCell",
    call MPAS_pool_get_array(tracers_aggregate, "skeletalNonreactiveConc
    call MPAS_pool_get_array(tracers_aggregate, "skeletalHumicsConcCell"
    call MPAS_pool_get_array(tracers_aggregate, "skeletalParticulateIron
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDissolvedIronCo
    call MPAS_pool_get_array(tracers_aggregate, "verticalAlgaeConcCell",
    call MPAS_pool_get_array(tracers_aggregate, "verticalDOCConcCell", v
    call MPAS_pool_get_array(tracers_aggregate, "verticalDICConcCell", v
    call MPAS_pool_get_array(tracers_aggregate, "verticalDONConcCell", v
    call MPAS_pool_get_array(tracers_aggregate, "verticalNitrateConcCell
    call MPAS_pool_get_array(tracers_aggregate, "verticalSilicateConcCel
    call MPAS_pool_get_array(tracers_aggregate, "verticalAmmoniumConcCel
    call MPAS_pool_get_array(tracers_aggregate, "verticalDMSConcCell", v
    call MPAS_pool_get_array(tracers_aggregate, "verticalDMSPpConcCell",
    call MPAS_pool_get_array(tracers_aggregate, "verticalDMSPdConcCell",
    call MPAS_pool_get_array(tracers_aggregate, "verticalNonreactiveConc
    call MPAS_pool_get_array(tracers_aggregate, "verticalHumicsConcCell"
    call MPAS_pool_get_array(tracers_aggregate, "verticalParticulateIron
    call MPAS_pool_get_array(tracers_aggregate, "verticalDissolvedIronCo
    call MPAS_pool_get_array(tracers_aggregate, "verticalAerosolsConcCel
    call MPAS_pool_get_array(tracers_aggregate, "verticalAlgaeIceCell", 
    call MPAS_pool_get_array(tracers_aggregate, "verticalDOCIceCell", ve
    call MPAS_pool_get_array(tracers_aggregate, "verticalDICIceCell", ve
    call MPAS_pool_get_array(tracers_aggregate, "verticalDONIceCell", ve
    call MPAS_pool_get_array(tracers_aggregate, "verticalNitrateIceCell"
    call MPAS_pool_get_array(tracers_aggregate, "verticalSilicateIceCell
    call MPAS_pool_get_array(tracers_aggregate, "verticalAmmoniumIceCell
    call MPAS_pool_get_array(tracers_aggregate, "verticalDMSIceCell", ve
    call MPAS_pool_get_array(tracers_aggregate, "verticalDMSPpIceCell", 
    call MPAS_pool_get_array(tracers_aggregate, "verticalDMSPdIceCell", 
    call MPAS_pool_get_array(tracers_aggregate, "verticalNonreactiveIceC
    call MPAS_pool_get_array(tracers_aggregate, "verticalHumicsIceCell",
    call MPAS_pool_get_array(tracers_aggregate, "verticalParticulateIron
    call MPAS_pool_get_array(tracers_aggregate, "verticalDissolvedIronIc
    call MPAS_pool_get_array(tracers_aggregate, "verticalAerosolsIceCell
    call MPAS_pool_get_array(tracers_aggregate, "verticalSalinityCell", 
    call MPAS_pool_get_array(tracers_aggregate, "brineFractionCell", bri

    ! biogeochemistry
    ! brine height fraction
    if (config_use_brine) &
         tracerObject % tracerArrayCell(tracerObject % index_brineFracti

    if (config_use_skeletal_biochemistry) then

       ! algal nitrogen
       do iBioTracers = 1, nAlgae
          tracerObject % tracerArrayCell(tracerObject % index_algaeConc(
       enddo

       ! nitrate
       if (config_use_nitrate) &
            tracerObject % tracerArrayCell(tracerObject % index_nitrateC

       if (config_use_carbon) then

          ! DOC
          do iBioTracers = 1, nDOC
             tracerObject % tracerArrayCell(tracerObject % index_DOCConc
          enddo

          ! DIC
          do iBioTracers = 1, nDIC
             tracerObject % tracerArrayCell(tracerObject % index_DICConc
          enddo
       endif

       ! DON
       if (config_use_DON) then
          do iBioTracers = 1, nDON
             tracerObject % tracerArrayCell(tracerObject % index_DONConc
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) &
            tracerObject % tracerArrayCell(tracerObject % index_ammonium

       ! silicate
       if (config_use_silicate) &
            tracerObject % tracerArrayCell(tracerObject % index_silicate

       ! DMS, DMSPp, DMSPd
       if (config_use_DMS) then
          tracerObject % tracerArrayCell(tracerObject % index_DMSConc)  
          tracerObject % tracerArrayCell(tracerObject % index_DMSPpConc)
          tracerObject % tracerArrayCell(tracerObject % index_DMSPdConc)
       endif

       ! nonreactive tracer
       if (config_use_nonreactive) &
            tracerObject % tracerArrayCell(tracerObject % index_nonreact
       ! humic material
       if (config_use_humics) &
            tracerObject % tracerArrayCell(tracerObject % index_humicsCo

       if (config_use_iron) then

          ! particulate iron
          do iBioTracers = 1, nParticulateIron
             tracerObject % tracerArrayCell(tracerObject % index_particu
                  skeletalParticulateIronConcCell(iBioTracers,iCell)
          enddo

          ! dissolved iron
          do iBioTracers = 1, nDissolvedIron
             tracerObject % tracerArrayCell(tracerObject % index_dissolv
                  skeletalDissolvedIronConcCell(iBioTracers,iCell)
          enddo
       endif

    elseif (config_use_vertical_tracers) then

       if (config_use_vertical_biochemistry) then
          iBioCount = 0

          ! algal nitrogen
          do iBioTracers = 1, nAlgae
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBiocount = iBiocount + 1
                tracerObject % tracerArrayCell(tracerObject % index_alga
                     verticalAlgaeConcCell(iBioCount,iCell)
                verticalAlgaeIceCell(iLayers+iIceCount,iCell) = vertical
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBiocount = iBiocount + 1
                tracerObject % tracerArrayCell(tracerObject % index_alga
                     verticalAlgaeConcCell(iBioCount,iCell)
             enddo
          enddo
       endif

       ! nitrate
       if (config_use_nitrate) then
          do iLayers = 1, nBioLayersP1
             tracerObject % tracerArrayCell(tracerObject % index_nitrate
             verticalNitrateIceCell(iLayers,iCell) = verticalNitrateConc
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             tracerObject % tracerArrayCell(tracerObject % index_nitrate
          enddo
       endif

       if (config_use_carbon) then
          iBioCount = 0

          ! DOC
          do iBioTracers = 1, nDOC
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCell(tracerObject % index_DOCC
                     verticalDOCConcCell(iBioCount,iCell)
                verticalDOCIceCell(iLayers+iIceCount,iCell) = verticalDO
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCell(tracerObject % index_DOCC
                     verticalDOCConcCell(iBioCount,iCell)
             enddo
          enddo
          iBioCount = 0

          ! DIC
          do iBioTracers = 1, nDIC
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCell(tracerObject % index_DICC
                     verticalDICConcCell(iBioCount,iCell)
                verticalDICIceCell(iLayers+iIceCount,iCell) = verticalDI
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCell(tracerObject % index_DICC
                     verticalDICConcCell(iBioCount,iCell)
             enddo
          enddo
       endif

       ! DON
       if (config_use_DON) then
          iBioCount = 0
          do iBioTracers = 1, nDON
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCell(tracerObject % index_DONC
                     verticalDONConcCell(iBioCount,iCell)
                verticalDONIceCell(iLayers+iIceCount,iCell) = verticalDO
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCell(tracerObject % index_DONC
                     verticalDONConcCell(iBioCount,iCell)
             enddo
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) then
          do iLayers = 1, nBioLayersP1
             tracerObject % tracerArrayCell(tracerObject % index_ammoniu
                  verticalAmmoniumConcCell(iLayers,iCell)
             verticalAmmoniumIceCell(iLayers,iCell) = verticalAmmoniumCo
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             tracerObject % tracerArrayCell(tracerObject % index_ammoniu
                  verticalAmmoniumConcCell(iLayers,iCell)
          enddo
       endif

       ! silicate
       if (config_use_silicate) then
          do iLayers = 1, nBioLayersP1
             tracerObject % tracerArrayCell(tracerObject % index_silicat
             verticalSilicateIceCell(iLayers,iCell) = verticalSilicateCo
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             tracerObject % tracerArrayCell(tracerObject % index_silicat
          enddo
       endif

       ! DMS, DMSPp, DMSPd
       if (config_use_DMS) then
          do iLayers = 1, nBioLayersP1
             tracerObject % tracerArrayCell(tracerObject % index_DMSConc
             tracerObject % tracerArrayCell(tracerObject % index_DMSPpCo
             tracerObject % tracerArrayCell(tracerObject % index_DMSPdCo
             verticalDMSIceCell(iLayers,iCell)  = verticalDMSConcCell(iL
             verticalDMSPpIceCell(iLayers,iCell)  = verticalDMSPpConcCel
             verticalDMSPdIceCell(iLayers,iCell)  = verticalDMSPdConcCel
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             tracerObject % tracerArrayCell(tracerObject % index_DMSConc
             tracerObject % tracerArrayCell(tracerObject % index_DMSPpCo
             tracerObject % tracerArrayCell(tracerObject % index_DMSPdCo
          enddo
       endif

       ! nonreactive
       if (config_use_nonreactive) then
          do iLayers = 1, nBioLayersP1
             tracerObject % tracerArrayCell(tracerObject % index_nonreac
                  verticalNonreactiveConcCell(iLayers,iCell)
             verticalNonreactiveIceCell(iLayers,iCell) = verticalNonreac
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             tracerObject % tracerArrayCell(tracerObject % index_nonreac
                  verticalNonreactiveConcCell(iLayers,iCell)
          enddo
       endif

       ! humic material
       if (config_use_humics) then
          do iLayers = 1, nBioLayersP1
             tracerObject % tracerArrayCell(tracerObject % index_humicsC
             verticalHumicsIceCell(iLayers,iCell) = verticalHumicsConcCe
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             tracerObject % tracerArrayCell(tracerObject % index_humicsC
          enddo
       endif

       if (config_use_iron) then
          iBioCount = 0

          ! particulate iron
          do iBioTracers = 1, nParticulateIron
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCell(tracerObject % index_part
                     verticalParticulateIronConcCell(iBioCount,iCell)
                verticalParticulateIronIceCell(iLayers+iIceCount,iCell) 
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCell(tracerObject % index_part
                     verticalParticulateIronConcCell(iBioCount,iCell)
             enddo
          enddo
          iBioCount = 0

          ! dissolved iron
          do iBioTracers = 1, nDissolvedIron
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCell(tracerObject % index_diss
                     verticalDissolvedIronConcCell(iBioCount,iCell)
                verticalDissolvedIronIceCell(iLayers+iIceCount,iCell) = 
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCell(tracerObject % index_diss
                     verticalDissolvedIronConcCell(iBioCount,iCell)
             enddo
          enddo
       endif

       ! black carbon and dust aerosols
       if (config_use_zaerosols) then
          iBioCount = 0
          do iBioTracers = 1, nzAerosols
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCell(tracerObject % index_vert
                     verticalAerosolsConcCell(iBioCount,iCell)
                verticalAerosolsIceCell(iLayers+iIceCount,iCell) = verti
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerObject % tracerArrayCell(tracerObject % index_vert
                     verticalAerosolsConcCell(iBioCount,iCell)
             enddo
          enddo
       endif

       ! salinity for use with BL99 thermodynamics
       if (config_use_vertical_zsalinity) then
          do iLayers = 1, nBioLayers
             tracerObject % tracerArrayCell(tracerObject % index_vertica
          enddo
       endif
    endif

  end subroutine set_cice_biogeochemistry_tracer_array_cell

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  get_cice_biogeochemistry_tracer_array_cell
!
!> \brief
!> \author Nicole Jeffery
!> \date 23rd September 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine get_cice_biogeochemistry_tracer_array_cell(block, tracerObj

    type(block_type), intent(inout) :: &
         block

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_skeletal_biochemistry, &
         config_use_vertical_biochemistry, &
         config_use_vertical_zsalinity, &
         config_use_vertical_tracers, &
         config_use_brine, &
         config_use_nitrate, &
         config_use_carbon, &
         config_use_ammonium, &
         config_use_silicate, &
         config_use_DMS, &
         config_use_nonreactive, &
         config_use_humics, &
         config_use_DON, &
         config_use_iron, &
         config_use_zaerosols

    integer, pointer :: &
         nBioLayersP3, &
         nBioLayersP1, &
         nBioLayers, &
         nAlgae, &
         nDOC, &
         nDIC, &
         nDON, &
         nParticulateIron, &
         nDissolvedIron, &
         nzAerosols

    type(MPAS_pool_type), pointer :: &
         tracers_aggregate

    real(kind=RKIND), dimension(:), pointer :: &
         brineFractionCell

    real(kind=RKIND), dimension(:,:), pointer :: &
         skeletalAlgaeConcCell, &
         skeletalDOCConcCell, &
         skeletalDICConcCell, &
         skeletalDONConcCell, &
         skeletalDissolvedIronConcCell, &
         skeletalParticulateIronConcCell, &
         skeletalNitrateConcCell, &
         skeletalSilicateConcCell, &
         skeletalAmmoniumConcCell, &
         skeletalDMSConcCell, &
         skeletalDMSPpConcCell, &
         skeletalDMSPdConcCell, &
         skeletalNonreactiveConcCell, &
         skeletalHumicsConcCell, &
         verticalAlgaeConcCell, &
         verticalDOCConcCell, &
         verticalDICConcCell, &
         verticalDONConcCell, &
         verticalNitrateConcCell, &
         verticalSilicateConcCell, &
         verticalAmmoniumConcCell, &
         verticalDMSConcCell, &
         verticalDMSPpConcCell, &
         verticalDMSPdConcCell, &
         verticalNonreactiveConcCell, &
         verticalHumicsConcCell, &
         verticalParticulateIronConcCell, &
         verticalDissolvedIronConcCell, &
         verticalAerosolsConcCell, &
         verticalSalinityCell, &
         verticalAlgaeIceCell, &
         verticalDOCIceCell, &
         verticalDICIceCell, &
         verticalDONIceCell, &
         verticalNitrateIceCell, &
         verticalSilicateIceCell, &
         verticalAmmoniumIceCell, &
         verticalDMSIceCell, &
         verticalDMSPpIceCell, &
         verticalDMSPdIceCell, &
         verticalNonreactiveIceCell, &
         verticalHumicsIceCell, &
         verticalParticulateIronIceCell, &
         verticalDissolvedIronIceCell, &
         verticalAerosolsIceCell

    integer :: &
         iBioTracers, &
         iBioCount, &
         iLayers, &
         iIceCount

    call MPAS_pool_get_config(block % configs, "config_use_skeletal_bioc
    call MPAS_pool_get_config(block % configs, "config_use_vertical_bioc
    call MPAS_pool_get_config(block % configs, "config_use_vertical_zsal
    call MPAS_pool_get_config(block % configs, "config_use_vertical_trac
    call MPAS_pool_get_config(block % configs, "config_use_brine", confi
    call MPAS_pool_get_config(block % configs, "config_use_nitrate", con
    call MPAS_pool_get_config(block % configs, "config_use_carbon", conf
    call MPAS_pool_get_config(block % configs, "config_use_ammonium",con
    call MPAS_pool_get_config(block % configs, "config_use_silicate",con
    call MPAS_pool_get_config(block % configs, "config_use_DMS",config_u
    call MPAS_pool_get_config(block % configs, "config_use_nonreactive",
    call MPAS_pool_get_config(block % configs, "config_use_humics",confi
    call MPAS_pool_get_config(block % configs, "config_use_DON",config_u
    call MPAS_pool_get_config(block % configs, "config_use_iron",config_
    call MPAS_pool_get_config(block % configs, "config_use_zaerosols",co

    call MPAS_pool_get_dimension(block % dimensions, "nBioLayers", nBioL
    call MPAS_pool_get_dimension(block % dimensions, "nBioLayersP3", nBi
    call MPAS_pool_get_dimension(block % dimensions, "nBioLayersP1", nBi
    call MPAS_pool_get_dimension(block % dimensions, "nzAerosols", nzAer
    call MPAS_pool_get_dimension(block % dimensions, "nAlgae", nAlgae)
    call MPAS_pool_get_dimension(block % dimensions, "nDOC", nDOC)
    call MPAS_pool_get_dimension(block % dimensions, "nDIC", nDIC)
    call MPAS_pool_get_dimension(block % dimensions, "nDON", nDON)
    call MPAS_pool_get_dimension(block % dimensions, "nParticulateIron",
    call MPAS_pool_get_dimension(block % dimensions, "nDissolvedIron", n

    call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", tra

    call MPAS_pool_get_array(tracers_aggregate, "skeletalAlgaeConcCell",
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDOCConcCell", s
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDICConcCell", s
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDONConcCell", s
    call MPAS_pool_get_array(tracers_aggregate, "skeletalNitrateConcCell
    call MPAS_pool_get_array(tracers_aggregate, "skeletalSilicateConcCel
    call MPAS_pool_get_array(tracers_aggregate, "skeletalAmmoniumConcCel
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDMSConcCell", s
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDMSPpConcCell",
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDMSPdConcCell",
    call MPAS_pool_get_array(tracers_aggregate, "skeletalNonreactiveConc
    call MPAS_pool_get_array(tracers_aggregate, "skeletalHumicsConcCell"
    call MPAS_pool_get_array(tracers_aggregate, "skeletalParticulateIron
    call MPAS_pool_get_array(tracers_aggregate, "skeletalDissolvedIronCo
    call MPAS_pool_get_array(tracers_aggregate, "verticalAlgaeConcCell",
    call MPAS_pool_get_array(tracers_aggregate, "verticalDOCConcCell", v
    call MPAS_pool_get_array(tracers_aggregate, "verticalDICConcCell", v
    call MPAS_pool_get_array(tracers_aggregate, "verticalDONConcCell", v
    call MPAS_pool_get_array(tracers_aggregate, "verticalNitrateConcCell
    call MPAS_pool_get_array(tracers_aggregate, "verticalSilicateConcCel
    call MPAS_pool_get_array(tracers_aggregate, "verticalAmmoniumConcCel
    call MPAS_pool_get_array(tracers_aggregate, "verticalDMSConcCell", v
    call MPAS_pool_get_array(tracers_aggregate, "verticalDMSPpConcCell",
    call MPAS_pool_get_array(tracers_aggregate, "verticalDMSPdConcCell",
    call MPAS_pool_get_array(tracers_aggregate, "verticalNonreactiveConc
    call MPAS_pool_get_array(tracers_aggregate, "verticalHumicsConcCell"
    call MPAS_pool_get_array(tracers_aggregate, "verticalParticulateIron
    call MPAS_pool_get_array(tracers_aggregate, "verticalDissolvedIronCo
    call MPAS_pool_get_array(tracers_aggregate, "verticalAerosolsConcCel
    call MPAS_pool_get_array(tracers_aggregate, "verticalAlgaeIceCell", 
    call MPAS_pool_get_array(tracers_aggregate, "verticalDOCIceCell", ve
    call MPAS_pool_get_array(tracers_aggregate, "verticalDICIceCell", ve
    call MPAS_pool_get_array(tracers_aggregate, "verticalDONIceCell", ve
    call MPAS_pool_get_array(tracers_aggregate, "verticalNitrateIceCell"
    call MPAS_pool_get_array(tracers_aggregate, "verticalSilicateIceCell
    call MPAS_pool_get_array(tracers_aggregate, "verticalAmmoniumIceCell
    call MPAS_pool_get_array(tracers_aggregate, "verticalDMSIceCell", ve
    call MPAS_pool_get_array(tracers_aggregate, "verticalDMSPpIceCell", 
    call MPAS_pool_get_array(tracers_aggregate, "verticalDMSPdIceCell", 
    call MPAS_pool_get_array(tracers_aggregate, "verticalNonreactiveIceC
    call MPAS_pool_get_array(tracers_aggregate, "verticalHumicsIceCell",
    call MPAS_pool_get_array(tracers_aggregate, "verticalParticulateIron
    call MPAS_pool_get_array(tracers_aggregate, "verticalDissolvedIronIc
    call MPAS_pool_get_array(tracers_aggregate, "verticalAerosolsIceCell
    call MPAS_pool_get_array(tracers_aggregate, "verticalSalinityCell", 
    call MPAS_pool_get_array(tracers_aggregate, "brineFractionCell", bri

    ! biogeochemistry
    ! brine height fraction
    if (config_use_brine) &
         brineFractionCell(iCell) = tracerObject % tracerArrayCell(trace

    if (config_use_skeletal_biochemistry) then

       ! algal nitrogen
       do iBioTracers = 1, nAlgae
          skeletalAlgaeConcCell(iBioTracers,iCell) = tracerObject % trac
       enddo

       ! nitrate
       if (config_use_nitrate) &
            skeletalNitrateConcCell(1,iCell) = tracerObject % tracerArra

       if (config_use_carbon) then

          ! DOC
          do iBioTracers = 1, nDOC
             skeletalDOCConcCell(iBioTracers,iCell) =  tracerObject % tr
          enddo

          ! DIC
          do iBioTracers = 1, nDIC
             skeletalDICConcCell(iBioTracers,iCell) = tracerObject % tra
          enddo
       endif

       ! DON
       if (config_use_DON) then
          do iBioTracers = 1, nDON
             skeletalDONConcCell(iBioTracers,iCell) = tracerObject % tra
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) &
            skeletalAmmoniumConcCell(1,iCell) = tracerObject % tracerArr

       ! silicate
       if (config_use_silicate) &
            skeletalSilicateConcCell(1,iCell) = tracerObject % tracerArr

       ! DMS
       if (config_use_DMS) then
          skeletalDMSConcCell(1,iCell) = tracerObject % tracerArrayCell(
          skeletalDMSPpConcCell(1,iCell) = tracerObject % tracerArrayCel
          skeletalDMSPdConcCell(1,iCell) = tracerObject % tracerArrayCel
       endif

       ! nonreactive tracer
       if (config_use_nonreactive) &
            skeletalNonreactiveConcCell(1,iCell) = tracerObject % tracer
       ! humic material
       if (config_use_humics) &
            skeletalHumicsConcCell(1,iCell) = tracerObject % tracerArray

       if (config_use_iron) then

          ! particulate iron
          do iBioTracers = 1, nParticulateIron
             skeletalParticulateIronConcCell(iBioTracers,iCell) = &
                  tracerObject % tracerArrayCell(tracerObject % index_pa
          enddo

          ! dissolved iron
          do iBioTracers = 1, nDissolvedIron
             skeletalDissolvedIronConcCell(iBioTracers,iCell) = &
                  tracerObject % tracerArrayCell(tracerObject % index_di
          enddo
       endif

    elseif (config_use_vertical_tracers) then

       if (config_use_vertical_biochemistry) then
          iBioCount = 0

          ! algal nitrogen
          do iBioTracers = 1, nAlgae
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBiocount = iBiocount + 1
                verticalAlgaeConcCell(iBioCount,iCell) = &
                     tracerObject % tracerArrayCell(tracerObject % index
                verticalAlgaeIceCell(iLayers+iIceCount,iCell) = vertical
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBiocount = iBiocount + 1
                verticalAlgaeConcCell(iBioCount,iCell) = &
                     tracerObject % tracerArrayCell(tracerObject % index
             enddo
          enddo
       endif

       ! nitrate
       if (config_use_nitrate) then
          do iLayers = 1, nBioLayersP1
             verticalNitrateConcCell(iLayers,iCell) = tracerObject % tra
             verticalNitrateIceCell(iLayers,iCell) = verticalNitrateConc
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             verticalNitrateConcCell(iLayers,iCell) = tracerObject % tra
          enddo
       endif

       if (config_use_carbon) then
          iBioCount = 0

          ! DOC
          do iBioTracers = 1, nDOC
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                verticalDOCConcCell(iBioCount,iCell) = &
                     tracerObject % tracerArrayCell(tracerObject % index
                verticalDOCIceCell(iLayers+iIceCount,iCell) = verticalDO
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalDOCConcCell(iBioCount,iCell) = &
                     tracerObject % tracerArrayCell(tracerObject % index
             enddo
          enddo
          iBioCount = 0

          ! DIC
          do iBioTracers = 1, nDIC
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                verticalDICConcCell(iBioCount,iCell) = &
                     tracerObject % tracerArrayCell(tracerObject % index
                verticalDICIceCell(iLayers+iIceCount,iCell) = verticalDI
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalDICConcCell(iBioCount,iCell) = &
                     tracerObject % tracerArrayCell(tracerObject % index
             enddo
          enddo
       endif

       ! DON
       if (config_use_DON) then
          iBioCount = 0
          do iBioTracers = 1, nDON
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                verticalDONConcCell(iBioCount,iCell) = &
                     tracerObject % tracerArrayCell(tracerObject % index
                verticalDONIceCell(iLayers+iIceCount,iCell) = verticalDO
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalDONConcCell(iBioCount,iCell) = &
                     tracerObject % tracerArrayCell(tracerObject % index
             enddo
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) then
          do iLayers = 1, nBioLayersP1
             verticalAmmoniumConcCell(iLayers,iCell) = &
                  tracerObject % tracerArrayCell(tracerObject % index_am
             verticalAmmoniumIceCell(iLayers,iCell) = verticalAmmoniumCo
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             verticalAmmoniumConcCell(iLayers,iCell) = &
                  tracerObject % tracerArrayCell(tracerObject % index_am
          enddo
       endif

       ! silicate
       if (config_use_silicate) then
          do iLayers = 1, nBioLayersP1
             verticalSilicateConcCell(iLayers,iCell) = tracerObject % tr
             verticalSilicateIceCell(iLayers,iCell) = verticalSilicateCo
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             verticalSilicateConcCell(iLayers,iCell) = tracerObject % tr
          enddo
       endif

       ! DMS, DMSPp, DMSPd
       if (config_use_DMS) then
          do iLayers = 1, nBioLayersP1
             verticalDMSConcCell(iLayers,iCell) = tracerObject % tracerA
             verticalDMSPpConcCell(iLayers,iCell) = tracerObject % trace
             verticalDMSPdConcCell(iLayers,iCell) = tracerObject % trace
             verticalDMSIceCell(iLayers,iCell)  = verticalDMSConcCell(iL
             verticalDMSPpIceCell(iLayers,iCell)  = verticalDMSPpConcCel
             verticalDMSPdIceCell(iLayers,iCell)  = verticalDMSPdConcCel
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             verticalDMSConcCell(iLayers,iCell) = tracerObject % tracerA
             verticalDMSPpConcCell(iLayers,iCell) = tracerObject % trace
             verticalDMSPdConcCell(iLayers,iCell) = tracerObject % trace
          enddo
       endif

       ! nonreactive tracer
       if (config_use_nonreactive) then
          do iLayers = 1, nBioLayersP1
             verticalNonreactiveConcCell(iLayers,iCell) = &
                  tracerObject % tracerArrayCell(tracerObject % index_no
             verticalNonreactiveIceCell(iLayers,iCell) = verticalNonreac
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             verticalNonreactiveConcCell(iLayers,iCell) = &
                  tracerObject % tracerArrayCell(tracerObject % index_no
          enddo
       endif

       ! humic material
       if (config_use_humics) then
          do iLayers = 1, nBioLayersP1
             verticalHumicsConcCell(iLayers,iCell) = tracerObject % trac
             verticalHumicsIceCell(iLayers,iCell) = verticalHumicsConcCe
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             verticalHumicsConcCell(iLayers,iCell) = tracerObject % trac
          enddo
       endif

       if (config_use_iron) then
          iBioCount = 0

          ! particulate iron
          do iBioTracers = 1, nParticulateIron
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                verticalParticulateIronConcCell(iBioCount,iCell) = &
                     tracerObject % tracerArrayCell(tracerObject % index
                verticalDissolvedIronIceCell(iLayers+iIceCount,iCell) = 
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalParticulateIronConcCell(iBioCount,iCell) = &
                     tracerObject % tracerArrayCell(tracerObject % index
             enddo
          enddo
          iBioCount = 0

          ! dissolved iron
          do iBioTracers = 1, nDissolvedIron
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                verticalDissolvedIronConcCell(iBioCount,iCell) = &
                     tracerObject % tracerArrayCell(tracerObject % index
                verticalDissolvedIronIceCell(iLayers+iIceCount,iCell) = 
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalDissolvedIronConcCell(iBioCount,iCell) = &
                     tracerObject % tracerArrayCell(tracerObject % index
             enddo
          enddo
       endif

       ! black carbon and dust aerosols
       if (config_use_zaerosols) then
          iBioCount = 0
          do iBioTracers = 1, nzAerosols
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                verticalAerosolsConcCell(iBioCount,iCell) = &
                     tracerObject % tracerArrayCell(tracerObject % index
                verticalAerosolsIceCell(iLayers+iIceCount,iCell) = verti
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalAerosolsConcCell(iBioCount,iCell) = &
                     tracerObject % tracerArrayCell(tracerObject % index
             enddo
          enddo
       endif

       ! salinity for use with BL99 thermodynamics
       if (config_use_vertical_zsalinity) then
          do iLayers = 1, nBioLayers
             verticalSalinityCell(iLayers,iCell) = tracerObject % tracer
          enddo
       endif
    endif

  end subroutine get_cice_biogeochemistry_tracer_array_cell

!-----------------------------------------------------------------------
! Init CICE parameters
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_package_parameters
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2nd Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_package_parameters(domain, tracerObject)

    type(domain_type), intent(inout) :: domain

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    ! check column configs
    call check_column_package_configs(domain)

    ! set the tracer flags
    call init_column_package_tracer_flags(domain)

    ! set the tracer numbers
    call init_column_package_tracer_numbers(tracerObject)

    ! set the tracers indices
    call init_column_package_tracer_indices(tracerObject)

    ! set the column parameters
    call init_column_package_configs(domain)

  end subroutine init_column_package_parameters

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  check_column_package_configs
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 5th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine check_column_package_configs(domain)

    use seaice_constants, only: &
         seaicePuny

    type(domain_type), intent(inout) :: &
         domain

    integer, pointer :: &
         nCategories

    character(len=strKIND), pointer :: &
         config_thermodynamics_type, &
         config_heat_conductivity_type, &
         config_shortwave_type, &
         config_albedo_type, &
         config_ice_strength_formulation, &
         config_ridging_participation_function, &
         config_ridging_redistribution_function, &
         config_atmos_boundary_method, &
         config_itd_conversion_type, &
         config_category_bounds_type, &
         config_pond_refreezing_type, &
         config_ocean_heat_transfer_type, &
         config_sea_freezing_temperature_type

    logical, pointer :: &
         config_calc_surface_stresses, &
         config_calc_surface_temperature, &
         config_use_form_drag, &
         config_use_level_ice, &
         config_use_cesm_meltponds, &
         config_use_level_meltponds, &
         config_use_topo_meltponds, &
         config_use_vertical_zsalinity, &
         config_use_brine, &
         config_use_vertical_tracers, &
         config_use_vertical_biochemistry, &
         config_use_skeletal_biochemistry, &
         config_use_zaerosols, &
         config_use_shortwave_bioabsorption, &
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
         config_use_modal_aerosols, &
         config_use_column_biogeochemistry

    logical :: &
         use_meltponds

    integer :: &
         nPondSchemesActive

    real(kind=RKIND), pointer :: &
         config_max_meltwater_retained_fraction, &
         config_min_meltwater_retained_fraction, &
         config_snow_to_ice_transition_depth

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nCate

    call MPAS_pool_get_config(domain % configs, "config_thermodynamics_t
    call MPAS_pool_get_config(domain % configs, "config_heat_conductivit
    call MPAS_pool_get_config(domain % configs, "config_shortwave_type",
    call MPAS_pool_get_config(domain % configs, "config_albedo_type", co
    call MPAS_pool_get_config(domain % configs, "config_ice_strength_for
    call MPAS_pool_get_config(domain % configs, "config_ridging_particip
    call MPAS_pool_get_config(domain % configs, "config_ridging_redistri
    call MPAS_pool_get_config(domain % configs, "config_atmos_boundary_m
    call MPAS_pool_get_config(domain % configs, "config_itd_conversion_t
    call MPAS_pool_get_config(domain % configs, "config_category_bounds_
    call MPAS_pool_get_config(domain % configs, "config_pond_refreezing_
    call MPAS_pool_get_config(domain % configs, "config_calc_surface_str
    call MPAS_pool_get_config(domain % configs, "config_calc_surface_tem
    call MPAS_pool_get_config(domain % configs, "config_max_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_min_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_snow_to_ice_tran
    call MPAS_pool_get_config(domain % configs, "config_use_form_drag", 
    call MPAS_pool_get_config(domain % configs, "config_use_level_ice", 
    call MPAS_pool_get_config(domain % configs, "config_use_cesm_meltpon
    call MPAS_pool_get_config(domain % configs, "config_use_level_meltpo
    call MPAS_pool_get_config(domain % configs, "config_use_topo_meltpon
    call MPAS_pool_get_config(domain % configs, "config_ocean_heat_trans
    call MPAS_pool_get_config(domain % configs, "config_sea_freezing_tem
    call MPAS_pool_get_config(domain % configs, "config_use_brine", conf
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_zsa
    call MPAS_pool_get_config(domain % configs, "config_use_shortwave_bi
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_tra
    call MPAS_pool_get_config(domain % configs, "config_use_skeletal_bio
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_bio
    call MPAS_pool_get_config(domain % configs, "config_use_nitrate", co
    call MPAS_pool_get_config(domain % configs, "config_use_carbon", con
    call MPAS_pool_get_config(domain % configs, "config_use_chlorophyll"
    call MPAS_pool_get_config(domain % configs, "config_use_ammonium", c
    call MPAS_pool_get_config(domain % configs, "config_use_silicate", c
    call MPAS_pool_get_config(domain % configs, "config_use_DMS", config
    call MPAS_pool_get_config(domain % configs, "config_use_nonreactive"
    call MPAS_pool_get_config(domain % configs, "config_use_humics", con
    call MPAS_pool_get_config(domain % configs, "config_use_DON", config
    call MPAS_pool_get_config(domain % configs, "config_use_iron", confi
    call MPAS_pool_get_config(domain % configs, "config_use_modal_aeroso
    call MPAS_pool_get_config(domain % configs, "config_use_zaerosols", 
    call MPAS_pool_get_config(domain % configs, "config_use_column_bioge

    !-------------------------------------------------------------------
    ! Check values
    !-------------------------------------------------------------------

    ! check config_thermodynamics_type value
    if (.not. (trim(config_thermodynamics_type) == "zero layer" .or. &
               trim(config_thermodynamics_type) == "BL99" .or. &
               trim(config_thermodynamics_type) == "mushy")) then
       call config_error("config_thermodynamics_type", config_thermodyna
    endif

    ! check config_heat_conductivity_type value
    if (.not. (trim(config_heat_conductivity_type) == "MU71" .or. &
               trim(config_heat_conductivity_type) == "bubbly")) then
       call config_error("config_heat_conductivity_type", config_heat_co
    endif

    ! check config_shortwave_type value
    if (.not. (trim(config_shortwave_type) == "ccsm3" .or. &
               trim(config_shortwave_type) == "dEdd")) then
       call config_error("config_shortwave_type", config_shortwave_type,
    endif

    ! check config_albedo_type value
    if (.not. (trim(config_albedo_type) == "ccsm3" .or. &
               trim(config_albedo_type) == "constant")) then
       call config_error("config_albedo_type", config_albedo_type, "'ccs
    endif

    ! check config_ice_strength_formulation value
    if (.not. (trim(config_ice_strength_formulation) == "Hibler79" .or. 
               trim(config_ice_strength_formulation) == "Rothrock75")) t
       call config_error("config_ice_strength_formulation", config_ice_s
    endif

    ! check config_ridging_participation_function value
    if (.not. (trim(config_ridging_participation_function) == "Thorndike
               trim(config_ridging_participation_function) == "exponenti
       call config_error("config_ridging_participation_function", &
            config_ridging_participation_function, "'Thorndike75' or 'ex
    endif

    ! check config_ridging_redistribution_function value
    if (.not. (trim(config_ridging_redistribution_function) == "Hibler80
               trim(config_ridging_redistribution_function) == "exponent
       call config_error("config_ridging_redistribution_function", &
            config_ridging_redistribution_function, "'Hibler80' or 'expo
    endif

    ! check config_atmos_boundary_method value
    if (.not. (trim(config_atmos_boundary_method) == "ccsm3" .or. &
               trim(config_atmos_boundary_method) == "constant")) then
       call config_error("config_atmos_boundary_method", config_atmos_bo
    endif

    ! check config_itd_conversion_type value
    if (.not. (trim(config_itd_conversion_type) == "delta function" .or.
               trim(config_itd_conversion_type) == "linear remap")) then
       call config_error("config_itd_conversion_type", config_itd_conver
    endif

    ! check config_category_bounds_type value
    if (.not. (trim(config_category_bounds_type) == "single category" .o
               trim(config_category_bounds_type) == "original" .or. &
               trim(config_category_bounds_type) == "new" .or. &
               trim(config_category_bounds_type) == "WMO" .or. &
               trim(config_category_bounds_type) == "asymptotic")) then
       call config_error("config_category_bounds_type", &
            config_category_bounds_type, "'single category', 'original',
    endif

    ! check config_pond_refreezing_type value
    if (.not. (trim(config_pond_refreezing_type) == "cesm" .or. &
               trim(config_pond_refreezing_type) == "hlid")) then
       call config_error("config_pond_refreezing_type", config_pond_refr
    endif

    !-------------------------------------------------------------------
    ! Check combinations
    !-------------------------------------------------------------------

    ! check only single meltpond option on
    nPondSchemesActive = 0
    if (config_use_cesm_meltponds)  nPondSchemesActive = nPondSchemesAct
    if (config_use_level_meltponds) nPondSchemesActive = nPondSchemesAct
    if (config_use_topo_meltponds)  nPondSchemesActive = nPondSchemesAct
    if (nPondSchemesActive > 1) then
       call mpas_log_write(&
            'check_column_package_configs: More than one melt pond schem
            messageType=MPAS_LOG_CRIT)
    endif

    ! check for itd remapping with only one category
    if (nCategories == 1 .and. trim(config_itd_conversion_type) == "line
       call mpas_log_write(&
            'check_column_package_configs: Remapping the ITD is not allo
            messageType=MPAS_LOG_ERR)
       call mpas_log_write(&
            "Use config_itd_conversion_type = 'delta function' with conf
            messageType=MPAS_LOG_ERR)
       call mpas_log_write(&
            "or for column configurations use config_category_bounds_typ
            messageType=MPAS_LOG_CRIT)
    endif

    ! check itd and category bounds discrepancy
    if (nCategories /= 1 .and. trim(config_category_bounds_type) == 'sin
       call mpas_log_write(&
            "check_column_package_configs: nCategories /= 1 .and. config
            messageType=MPAS_LOG_CRIT)
    endif

    ! check config_snow_to_ice_transition_depth and level ponds
    if (config_use_level_meltponds .and. abs(config_snow_to_ice_transiti
       call mpas_log_write(&
            "check_column_package_configs: config_use_level_meltponds = 
            messageType=MPAS_LOG_CRIT)
    endif

    ! check cesm ponds and freezing lids inconsistency
    if (config_use_cesm_meltponds .and. trim(config_pond_refreezing_type
       call mpas_log_write(&
            "check_column_package_configs: config_use_cesm_meltponds = .
            messageType=MPAS_LOG_CRIT)
    endif

    ! check dEdd shortwave if using ponds
    use_meltponds = (config_use_cesm_meltponds .or. config_use_level_mel
    if (trim(config_shortwave_type) /= 'dEdd' .and. use_meltponds .and. 
       call mpas_log_write(&
            "check_column_package_configs: config_shortwave_type) /= 'dE
            messageType=MPAS_LOG_ERR)
       call mpas_log_write(&
            ".and. config_calc_surface_temperature ==.true.", &
            messageType=MPAS_LOG_CRIT)
    endif

    ! check range of config_min_meltwater_retained_fraction and config_m
    if (config_min_meltwater_retained_fraction < 0.0_RKIND .or. &
        config_min_meltwater_retained_fraction > 1.0_RKIND) then
       call mpas_log_write(&
            'check_column_package_configs: config_min_meltwater_retained
            messageType=MPAS_LOG_CRIT)
    endif
    if (config_max_meltwater_retained_fraction < 0.0_RKIND .or. &
        config_max_meltwater_retained_fraction > 1.0_RKIND) then
       call mpas_log_write(&
            'check_column_package_configs: config_max_meltwater_retained
            messageType=MPAS_LOG_CRIT)
    endif

    ! check not mushy physics and dont calculate surface temperature
    if (trim(config_thermodynamics_type) == "mushy" .and. .not. config_c
       call mpas_log_write(&
            "check_column_package_configs: config_thermodynamics_type = 
            messageType=MPAS_LOG_CRIT)
    endif

    ! check not form drag with constant atmosphere boundary method
    if (config_use_form_drag .and. trim(config_atmos_boundary_method) ==
       call mpas_log_write(&
            "check_column_package_configs: config_use_form_drag = .true.
            messageType=MPAS_LOG_CRIT)
    endif

    ! check not form drag with not calculating surface stresses
    if (config_use_form_drag .and. .not. config_calc_surface_stresses) t
       call mpas_log_write(&
            "check_column_package_configs: config_use_form_drag = .true.
            messageType=MPAS_LOG_CRIT)
    endif

    ! check am not using form drag with cesm ponds
    if (config_use_form_drag .and. config_use_cesm_meltponds) then
       call mpas_log_write(&
            "check_column_package_configs: config_use_form_drag = .true.
            messageType=MPAS_LOG_CRIT)
    endif

    ! check using form drag but not level ice
    if (config_use_form_drag .and. .not. config_use_level_ice) then
       call mpas_log_write(&
            "check_column_package_configs: config_use_form_drag = .true.
            messageType=MPAS_LOG_CRIT)
    endif

    ! check form drag and ocean heat flux type
    if (.not. config_use_form_drag .and. trim(config_ocean_heat_transfer
       call mpas_log_write(&
            "check_column_package_configs: config_use_form_drag = .false
            messageType=MPAS_LOG_CRIT)
    endif

    ! check thermodynamic type and sea freezing temperature type
    if (trim(config_thermodynamics_type) == "BL99" .and. trim(config_sea
       call mpas_log_write(&
            "check_column_package_configs: config_thermodynamics_type ==
            "and config_sea_freezing_temperature_type /= 'linear_salt'",
            messageType=MPAS_LOG_CRIT)
    endif
    if (trim(config_thermodynamics_type) == "mushy" .and. trim(config_se
       call mpas_log_write(&
            "check_column_package_configs: config_thermodynamics_type ==
            "config_sea_freezing_temperature_type /= 'mushy'", &
            messageType=MPAS_LOG_CRIT)
    endif

    ! check biogeochemistry flags:
    if (.not. config_use_column_biogeochemistry .and. (config_use_brine 
        config_use_vertical_biochemistry .or. config_use_shortwave_bioab
        config_use_skeletal_biochemistry .or. config_use_nitrate .or. co
        config_use_ammonium .or. config_use_silicate .or. config_use_DMS
        config_use_DON .or. config_use_iron .or. config_use_modal_aeroso
       call mpas_log_write(&
            "check_column_package_configs: config_use_column_biogeochemi
            "All biogeochemistry namelist flags must also be false", &
            messageType=MPAS_LOG_CRIT)
    endif

    ! check vertical zSalinity requirements
    if (config_use_vertical_zsalinity .and. ((.not. config_use_brine) .o
         (.not. (trim(config_thermodynamics_type) == "BL99")))) then
       call mpas_log_write(&
            "check_column_package_configs: vertical zSalinity requires c
            messageType=MPAS_LOG_CRIT)
    endif

    ! check that vertical bio tracers use brine height
    if ((config_use_vertical_biochemistry .or. config_use_zaerosols) .an
         (.not. config_use_brine .or. .not. config_use_vertical_tracers 
       call mpas_log_write(&
            "check_column_package_configs: vertical biochemistry and zae
            "config_use_brine and config_use_vertical_tracer = true", &
            messageType=MPAS_LOG_CRIT)
    endif

    ! check that vertical bio tracers and not used with skeletal bio tra
    if (config_use_vertical_tracers  .and.  config_use_skeletal_biochemi
       call mpas_log_write(&
            "check_column_package_configs: vertical bio tracers and skel
            messageType=MPAS_LOG_CRIT)
    endif

    ! check that the shortwave scheme and bioabsorption is consistent
    if (config_use_shortwave_bioabsorption .and. .not. (trim(config_shor
       call mpas_log_write(&
            "check_column_package_configs: shortwave bioabsorption requi
            messageType=MPAS_LOG_CRIT)
    endif

    ! check that nitrate is true for biogeochemistry
    if ((config_use_vertical_biochemistry .or. config_use_skeletal_bioch
       call mpas_log_write(&
            "check_column_package_configs: biochemistry needs at the ver
            messageType=MPAS_LOG_CRIT)
    endif

  end subroutine check_column_package_configs

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_package_tracer_flags
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2nd Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_package_tracer_flags(domain)

    !use ice_colpkg_tracers, only: &
    !     tr_iage      , & ! if .true., use age tracer
    !     tr_FY        , & ! if .true., use first-year area tracer
    !     tr_lvl       , & ! if .true., use level ice tracer
    !     tr_pond      , & ! if .true., use melt pond tracer
    !     tr_pond_cesm , & ! if .true., use cesm pond tracer
    !     tr_pond_lvl  , & ! if .true., use level-ice pond tracer
    !     tr_pond_topo , & ! if .true., use explicit topography-based po
    !     tr_aero      , & ! if .true., use aerosol tracers
    !     tr_brine         ! if .true., brine height differs from ice th

    use ice_colpkg, only: &
         colpkg_init_tracer_flags

    type(domain_type), intent(inout) :: domain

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
         config_use_zaerosols, &
         config_use_nitrate, &
         config_use_DON, &
         config_use_carbon, &
         config_use_chlorophyll, &
         config_use_ammonium, &
         config_use_silicate, &
         config_use_DMS, &
         config_use_iron, &
         config_use_humics, &
         config_use_nonreactive, &
         config_use_vertical_biochemistry, &
         config_use_skeletal_biochemistry

    logical :: &
         use_meltponds, &
         use_nitrogen

    call MPAS_pool_get_config(domain % configs, "config_use_ice_age", co
    call MPAS_pool_get_config(domain % configs, "config_use_first_year_i
    call MPAS_pool_get_config(domain % configs, "config_use_level_ice", 
    call MPAS_pool_get_config(domain % configs, "config_use_cesm_meltpon
    call MPAS_pool_get_config(domain % configs, "config_use_level_meltpo
    call MPAS_pool_get_config(domain % configs, "config_use_topo_meltpon
    call MPAS_pool_get_config(domain % configs, "config_use_aerosols", c
    call MPAS_pool_get_config(domain % configs, "config_use_brine", conf
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_zsa
    call MPAS_pool_get_config(domain % configs, "config_use_zaerosols", 
    call MPAS_pool_get_config(domain % configs, "config_use_nitrate", co
    call MPAS_pool_get_config(domain % configs, "config_use_DON", config
    call MPAS_pool_get_config(domain % configs, "config_use_carbon", con
    call MPAS_pool_get_config(domain % configs, "config_use_chlorophyll"
    call MPAS_pool_get_config(domain % configs, "config_use_ammonium", c
    call MPAS_pool_get_config(domain % configs, "config_use_silicate", c
    call MPAS_pool_get_config(domain % configs, "config_use_DMS", config
    call MPAS_pool_get_config(domain % configs, "config_use_iron", confi
    call MPAS_pool_get_config(domain % configs, "config_use_humics", con
    call MPAS_pool_get_config(domain % configs, "config_use_nonreactive"
    call MPAS_pool_get_config(domain % configs, "config_use_skeletal_bio
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_bio

    use_nitrogen = .false.
    if (config_use_skeletal_biochemistry .or. config_use_vertical_bioche
         use_nitrogen = .true.

    use_meltponds = (config_use_cesm_meltponds .or. config_use_level_mel

    call colpkg_init_tracer_flags(&
         config_use_ice_age, &
         config_use_first_year_ice, &
         config_use_level_ice, &
         use_meltponds, &
         config_use_cesm_meltponds, &
         config_use_level_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols, &
         config_use_brine, &
         config_use_vertical_zsalinity, &
         config_use_zaerosols, &
         config_use_nitrate, &
         use_nitrogen, &
         config_use_DON, &
         config_use_carbon, &
         config_use_chlorophyll, &
         config_use_ammonium, &
         config_use_silicate, &
         config_use_DMS, &
         config_use_iron, &
         config_use_humics, &
         config_use_nonreactive)

    !tr_iage      = config_use_ice_age
    !tr_FY        = config_use_first_year_ice
    !tr_lvl       = config_use_level_ice
    !tr_pond      = use_meltponds
    !tr_pond_cesm = config_use_cesm_meltponds
    !tr_pond_lvl  = config_use_level_meltponds
    !tr_pond_topo = config_use_topo_meltponds
    !tr_aero      = config_use_aerosols
    !tr_brine     = config_use_brine
    !tr_bgc_S     = config_use_vertical_zsalinity
    !tr_zaero     = config_use_zaerosols
    !tr_bgc_Nit   = config_use_nitrate
    !tr_bgc_N     = use_nitrogen
    !tr_bgc_DON   = config_use_DON
    !tr_bgc_C     = config_use_carbon
    !tr_bgc_chl   = config_use_chlorophyll
    !tr_bgc_Am    = config_use_ammonium
    !tr_bgc_Sil   = config_use_silicate
    !tr_bgc_DMS   = config_use_DMS
    !tr_bgc_Fe    = config_use_iron
    !tr_bgc_hum   = config_use_humics
    !tr_bgc_PON   = config_use_nonreactive

  end subroutine init_column_package_tracer_flags

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_package_tracer_numbers
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 9th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_package_tracer_numbers(tracerObject)

    !use ice_colpkg_tracers, only: &
    !     ntrcr, &
    !     nbtrcr, &
    !     nbtrcr_sw

    use ice_colpkg, only: &
         colpkg_init_tracer_numbers

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    call colpkg_init_tracer_numbers(&
         tracerObject % nTracers, &
         tracerObject % nBioTracers, &
         tracerObject % nBioTracersShortwave)

    !ntrcr     = tracerObject % nTracers
    !nbtrcr    = tracerObject % nBioTracers
    !nbtrcr_sw = tracerObject % nBioTracersShortwave

  end subroutine init_column_package_tracer_numbers

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_package_tracer_indices
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 5th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_package_tracer_indices(tracerObject)

    !use ice_colpkg_tracers, only: &
    !     nt_Tsfc, &       ! ice/snow temperature
    !     nt_qice, &       ! volume-weighted ice enthalpy (in layers)
    !     nt_qsno, &       ! volume-weighted snow enthalpy (in layers)
    !     nt_sice, &       ! volume-weighted ice bulk salinity (CICE gri
    !     nt_fbri, &       ! volume fraction of ice with dynamic salt (h
    !     nt_iage, &       ! volume-weighted ice age
    !     nt_FY, &         ! area-weighted first-year ice area
    !     nt_alvl, &       ! level ice area fraction
    !     nt_vlvl, &       ! level ice volume fraction
    !     nt_apnd, &       ! melt pond area fraction
    !     nt_hpnd, &       ! melt pond depth
    !     nt_ipnd, &       ! melt pond refrozen lid thickness
    !     nt_aero, &       ! starting index for aerosols in ice
    !     nt_fbri, &       ! volume fraction of ice with dynamic salt (h
    !     nt_bgc_Nit, &    ! nutrients
    !     nt_bgc_Am, &     !
    !     nt_bgc_Sil, &    !
    !     nt_bgc_DMSPp, &  ! trace gases (skeletal layer)
    !     nt_bgc_DMSPd, &  !
    !     nt_bgc_DMS, &    !
    !     nt_bgc_PON, &    ! zooplankton and detritus
    !     nt_bgc_hum, &    ! humic material
    !                      ! bio layer indicess
    !     nlt_bgc_Nit, &   ! nutrients
    !     nlt_bgc_Am, &    !
    !     nlt_bgc_Sil, &   !
    !     nlt_bgc_DMSPp, & ! trace gases (skeletal layer)
    !     nlt_bgc_DMSPd, & !
    !     nlt_bgc_DMS, &   !
    !     nlt_bgc_PON, &   ! zooplankton and detritus
    !     nlt_bgc_hum, &   ! humic material
    !     nlt_chl_sw, &    ! points to total chla in trcrn_sw
    !     nt_zbgc_frac, &  ! fraction of tracer in the mobile phase
    !     nt_bgc_S, &      ! Bulk salinity in fraction ice with dynamic 
    !     nt_bgc_N, &      ! diatoms, phaeocystis, pico/small
    !     nt_bgc_C, &      ! diatoms, phaeocystis, pico/small
    !     nt_bgc_chl, &    ! diatoms, phaeocystis, pico/small
    !     nlt_bgc_N, &     ! diatoms, phaeocystis, pico/small
    !     nlt_bgc_C, &     ! diatoms, phaeocystis, pico/small
    !     nlt_bgc_chl, &   ! diatoms, phaeocystis, pico/small
    !     nt_bgc_DOC, &    ! dissolved organic carbon
    !     nlt_bgc_DOC, &   ! dissolved organic carbon
    !     nt_bgc_DON, &    ! dissolved organic nitrogen
    !     nlt_bgc_DON, &   ! dissolved organic nitrogen
    !     nt_bgc_DIC, &    ! dissolved inorganic carbon
    !     nlt_bgc_DIC, &   ! dissolved inorganic carbon
    !     nt_bgc_Fed, &    ! dissolved iron
    !     nt_bgc_Fep, &    ! particulate iron
    !     nlt_bgc_Fed, &   ! dissolved iron
    !     nlt_bgc_Fep, &   ! particulate iron
    !     nt_zaero, &      ! black carbon and other aerosols
    !     nlt_zaero, &     ! black carbon and other aerosols
    !     nlt_zaero_sw     ! black carbon and other aerosols

    use ice_colpkg, only: &
         colpkg_init_tracer_indices

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    call colpkg_init_tracer_indices(&
         tracerObject % index_surfaceTemperature, &
         tracerObject % index_iceEnthalpy, &
         tracerObject % index_snowEnthalpy, &
         tracerObject % index_iceSalinity, &
         tracerObject % index_brineFraction, &
         tracerObject % index_iceAge, &
         tracerObject % index_firstYearIceArea, &
         tracerObject % index_levelIceArea, &
         tracerObject % index_levelIceVolume, &
         tracerObject % index_pondArea, &
         tracerObject % index_pondDepth, &
         tracerObject % index_pondLidThickness, &
         tracerObject % index_aerosols, &
         tracerObject % index_verticalAerosolsConc, &
         tracerObject % index_algaeConc, &
         tracerObject % index_algalCarbon, &
         tracerObject % index_algalChlorophyll, &
         tracerObject % index_DOCConc, &
         tracerObject % index_DONConc, &
         tracerObject % index_DICConc, &
         tracerObject % index_dissolvedIronConc, &
         tracerObject % index_particulateIronConc, &
         tracerObject % index_nitrateConc, &
         tracerObject % index_ammoniumConc, &
         tracerObject % index_silicateConc, &
         tracerObject % index_DMSPpConc, &
         tracerObject % index_DMSPdConc, &
         tracerObject % index_DMSConc, &
         tracerObject % index_humicsConc, &
         tracerObject % index_nonreactiveConc, &
         tracerObject % index_verticalAerosolsConcLayer, &
         tracerObject % index_algaeConcLayer, &
         tracerObject % index_algalCarbonLayer, &
         tracerObject % index_algalChlorophyllLayer, &
         tracerObject % index_DOCConcLayer, &
         tracerObject % index_DONConcLayer, &
         tracerObject % index_DICConcLayer, &
         tracerObject % index_dissolvedIronConcLayer, &
         tracerObject % index_particulateIronConcLayer, &
         tracerObject % index_nitrateConcLayer, &
         tracerObject % index_ammoniumConcLayer, &
         tracerObject % index_silicateConcLayer, &
         tracerObject % index_DMSPpConcLayer, &
         tracerObject % index_DMSPdConcLayer, &
         tracerObject % index_DMSConcLayer, &
         tracerObject % index_humicsConcLayer, &
         tracerObject % index_nonreactiveConcLayer, &
         tracerObject % index_mobileFraction, &
         tracerObject % index_verticalSalinity, &
         tracerObject % index_chlorophyllShortwave, &
         tracerObject % index_verticalAerosolsConcShortwave, &
         tracerObject % nAlgaeIndex, &
         tracerObject % nAlgalCarbonIndex, &
         tracerObject % nAlgalChlorophyllIndex, &
         tracerObject % nDOCIndex, &
         tracerObject % nDONIndex, &
         tracerObject % nDICIndex, &
         tracerObject % nDissolvedIronIndex, &
         tracerObject % nParticulateIronIndex, &
         tracerObject % nzAerosolsIndex, &
         tracerObject % index_LayerIndexToDataArray, &
         tracerObject % index_LayerIndexToBioIndex, &
         tracerObject % nBioTracers)

    !nt_Tsfc       = tracerObject % index_surfaceTemperature
    !nt_qice       = tracerObject % index_iceEnthalpy
    !nt_qsno       = tracerObject % index_snowEnthalpy
    !nt_sice       = tracerObject % index_iceSalinity
    !nt_iage       = tracerObject % index_iceAge
    !nt_FY         = tracerObject % index_firstYearIceArea
    !nt_alvl       = tracerObject % index_levelIceArea
    !nt_vlvl       = tracerObject % index_levelIceVolume
    !nt_apnd       = tracerObject % index_pondArea
    !nt_hpnd       = tracerObject % index_pondDepth
    !nt_ipnd       = tracerObject % index_pondLidThickness
    !nt_aero       = tracerObject % index_aerosols
    !nt_fbri       = tracerObject % index_brineFraction
    !nt_zaeros     = tracerObject % index_verticalAerosolsConc
    !nt_bgc_N      = tracerObject % index_algaeConc
    !nt_bgc_C      = tracerObject % index_algalCarbon
    !nt_bgc_chl    = tracerObject % index_algalChlorophyll
    !nt_bgc_DOC    = tracerObject % index_DOCConc
    !nt_bgc_DON    = tracerObject % index_DONConc
    !nt_bgc_DIC    = tracerObject % index_DICConc
    !nt_bgc_Fed    = tracerObject % index_dissolvedIronConc
    !nt_bgc_Fep    = tracerObject % index_particulateIronConc
    !nt_bgc_Nit    = tracerObject % index_nitrateConc
    !nt_bgc_Am     = tracerObject % index_ammoniumConc
    !nt_bgc_Sil    = tracerObject % index_silicateConc
    !nt_bgc_DMSPp  = tracerObject % index_DMSPpConc
    !nt_bgc_DMSPd  = tracerObject % index_DMSPdConc
    !nt_bgc_DMS    = tracerObject % index_DMSConc
    !nt_bgc_hum    = tracerObject % index_humicsConc
    !nt_bgc_PON    = tracerObject % index_nonreactiveConc
    !nlt_zaero     = tracerObject % index_verticalAerosolsConcLayer
    !nlt_bgc_N     = tracerObject % index_algaeConcLayer
    !nlt_bgc_C     = tracerObject % index_algalCarbonLayer
    !nlt_bgc_chl   = tracerObject % index_algalChlorophyllLayer
    !nlt_bgc_DOC   = tracerObject % index_DOCConcLayer
    !nlt_bgc_DON   = tracerObject % index_DONConcLayer
    !nlt_bgc_DIC   = tracerObject % index_DICConcLayer
    !nlt_bgc_Fed   = tracerObject % index_dissolvedIronConcLayer
    !nlt_bgc_Fep   = tracerObject % index_particulateIronConcLayer
    !nlt_bgc_Nit   = tracerObject % index_nitrateConcLayer
    !nlt_bgc_Am    = tracerObject % index_ammoniumConcLayer
    !nlt_bgc_Sil   = tracerObject % index_silicateConcLayer
    !nlt_bgc_DMSPp = tracerObject % index_DMSPpConcLayer
    !nlt_bgc_DMSPd = tracerObject % index_DMSPdConcLayer
    !nlt_bgc_DMS   = tracerObject % index_DMSConcLayer
    !nlt_bgc_hum   = tracerObject % index_humicsConcLayer
    !nlt_bgc_PON   = tracerObject % index_nonreactiveConcLayer
    !nt_zbgc_frac  = tracerObject % index_mobileFraction
    !nt_zbgc_S     = tracerObject % index_verticalSalinity
    !nlt_chl_sw    = tracerObject % index_chlorophyllShortwave
    !nlt_zaero_sw  = tracerObject % index_verticalAerosolsConcShortwave
    !max_algae     = tracerObject % nAlgaeIndex
    !max_algae     = tracerObject % nAlgalCarbonIndex
    !max_algae     = tracerObject % nAlgalChlorophyllIndex
    !max_doc       = tracerObject % nDOCIndex
    !max_don       = tracerObject % nDONIndex
    !max_dic       = tracerObject % nDICIndex
    !max_fe        = tracerObject % nDissolvedIronIndex
    !max_fe        = tracerObject % nParticulateIronIndex
    !max_aero      = tracerObject % nzAerosolsIndex
    !bio_index_o   = tracerObject % index_LayerIndexToDataArray
    !bio_index     = tracerObject % index_LayerIndexToBioIndex
    !nbtrcr        = tracerObject % nBioTracers

  end subroutine init_column_package_tracer_indices

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_package_configs
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2nd Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_package_configs(domain)

    !use ice_colpkg_shared, only: &
    !     ktherm, &
    !     conduct, &
    !     fbot_xfer_type, &
    !     heat_capacity, &
    !     calc_Tsfc, &
    !     ustar_min, &
    !     a_rapid_mode, &
    !     Rac_rapid_mode, &
    !     aspect_rapid_mode, &
    !     dSdt_slow_mode, &
    !     phi_c_slow_mode, &
    !     phi_i_mushy, &
    !     shortwave, &
    !     albedo_type, &
    !     albicev, &
    !     albicei, &
    !     albsnowv, &
    !     albsnowi, &
    !     ahmax, &
    !     R_ice, &
    !     R_pnd, &
    !     R_snw, &
    !     dT_mlt, &
    !     rsnw_mlt, &
    !     kalg, &
    !     kstrength, &
    !     krdg_partic, &
    !     krdg_redist, &
    !     mu_rdg, &
    !     Cf, &
    !     atmbndy, &
    !     calc_strair, &
    !     formdrag, &
    !     highfreq, &
    !     natmiter, &
    !     oceanmixed_ice, &
    !     tfrz_option, &
    !     kitd, &
    !     kcatbound, &
    !     hs0, &
    !     frzpnd, &
    !     dpscale, &
    !     rfracmin, &
    !     rfracmax, &
    !     pndaspect, &
    !     hs1, &
    !     hp1
    !     bgc_flux_type, &
    !     z_tracers, &
    !     scale_bgc, &
    !     solve_zbgc, &
    !     dEdd_algae, &
    !     modal_aero, &
    !     skl_bgc, &
    !     solve_zsal, &
    !     grid_o, &
    !     l_sk, &
    !     grid_o_t, &
    !     initbio_frac, &
    !     frazil_scav, &
    !     grid_oS, &
    !     l_skS, &
    !     phi_snow, &
    !     ratio_Si2N_diatoms, &
    !     ratio_Si2N_sp     , &
    !     ratio_Si2N_phaeo  , &
    !     ratio_S2N_diatoms , &
    !     ratio_S2N_sp      , &
    !     ratio_S2N_phaeo   , &
    !     ratio_Fe2C_diatoms, &
    !     ratio_Fe2C_sp     , &
    !     ratio_Fe2C_phaeo  , &
    !     ratio_Fe2N_diatoms, &
    !     ratio_Fe2N_sp     , &
    !     ratio_Fe2N_phaeo  , &
    !     ratio_Fe2DON      , &
    !     ratio_Fe2DOC_s    , &
    !     ratio_Fe2DOC_l    , &
    !     fr_resp           , &
    !     tau_min           , &
    !     tau_max           , &
    !     algal_vel         , &
    !     R_dFe2dust        , &
    !     dustFe_sol        , &
    !     chlabs_diatoms    , &
    !     chlabs_sp         , &
    !     chlabs_phaeo      , &
    !     alpha2max_low_diatoms , &
    !     alpha2max_low_sp      , &
    !     alpha2max_low_phaeo   , &
    !     beta2max_diatoms , &
    !     beta2max_sp      , &
    !     beta2max_phaeo   , &
    !     mu_max_diatoms   , &
    !     mu_max_sp        , &
    !     mu_max_phaeo     , &
    !     grow_Tdep_diatoms, &
    !     grow_Tdep_sp     , &
    !     grow_Tdep_phaeo  , &
    !     fr_graze_diatoms , &
    !     fr_graze_sp      , &
    !     fr_graze_phaeo   , &
    !     mort_pre_diatoms , &
    !     mort_pre_sp      , &
    !     mort_pre_phaeo   , &
    !     mort_Tdep_diatoms, &
    !     mort_Tdep_sp     , &
    !     mort_Tdep_phaeo  , &
    !     k_exude_diatoms  , &
    !     k_exude_sp       , &
    !     k_exude_phaeo    , &
    !     K_Nit_diatoms    , &
    !     K_Nit_sp         , &
    !     K_Nit_phaeo      , &
    !     K_Am_diatoms     , &
    !     K_Am_sp          , &
    !     K_Am_phaeo       , &
    !     K_Sil_diatoms    , &
    !     K_Sil_sp         , &
    !     K_Sil_phaeo      , &
    !     K_Fe_diatoms     , &
    !     K_Fe_sp          , &
    !     K_Fe_phaeo       , &
    !     f_don_protein    , &
    !     kn_bac_protein   , &
    !     f_don_Am_protein , &
    !     f_doc_s            , &
    !     f_doc_l            , &
    !     f_exude_s          , &
    !     f_exude_l          , &
    !     k_bac_s            , &
    !     k_bac_l            , &
    !     T_max              , &
    !     fsal               , &
    !     op_dep_min         , &
    !     fr_graze_s         , &
    !     fr_graze_e         , &
    !     fr_mort2min        , &
    !     fr_dFe             , &
    !     k_nitrif           , &
    !     t_iron_conv        , &
    !     max_loss           , &
    !     max_dfe_doc1       , &
    !     fr_resp_s          , &
    !     y_sk_DMS           , &
    !     t_sk_conv          , &
    !     t_sk_ox            , &
    !     algaltype_diatoms  , &
    !     algaltype_sp       , &
    !     algaltype_phaeo    , &
    !     nitratetype        , &
    !     ammoniumtype       , &
    !     silicatetype       , &
    !     dmspptype          , &
    !     dmspdtype          , &
    !     humtype            , &
    !     doctype_s          , &
    !     doctype_l          , &
    !     dontype_protein    , &
    !     fedtype_1          , &
    !     feptype_1          , &
    !     zaerotype_bc1      , &
    !     zaerotype_bc2      , &
    !     zaerotype_dust1    , &
    !     zaerotype_dust2    , &
    !     zaerotype_dust3    , &
    !     zaerotype_dust4    , &
    !     ratio_C2N_diatoms  , &
    !     ratio_C2N_sp       , &
    !     ratio_C2N_phaeo    , &
    !     ratio_chl2N_diatoms, &
    !     ratio_chl2N_sp     , &
    !     ratio_chl2N_phaeo  , &
    !     F_abs_chl_diatoms  , &
    !     F_abs_chl_sp       , &
    !     F_abs_chl_phaeo    , &
    !     ratio_C2N_proteins

    use ice_colpkg, only: &
         colpkg_init_parameters

    type(domain_type), intent(inout) :: &
         domain

    character(len=strKIND), pointer :: &
         config_thermodynamics_type, &
         config_heat_conductivity_type, &
         config_shortwave_type, &
         config_albedo_type, &
         config_ice_strength_formulation, &
         config_ridging_participation_function, &
         config_ridging_redistribution_function, &
         config_atmos_boundary_method, &
         config_itd_conversion_type, &
         config_category_bounds_type, &
         config_pond_refreezing_type, &
         config_ocean_heat_transfer_type, &
         config_sea_freezing_temperature_type, &
         config_skeletal_bgc_flux_type

    logical, pointer :: &
         config_calc_surface_temperature, &
         config_use_form_drag, &
         config_use_high_frequency_coupling, &
         config_use_ocean_mixed_layer, &
         config_calc_surface_stresses, &
         config_use_vertical_tracers, &
         config_scale_initial_vertical_bgc, &
         config_use_vertical_biochemistry, &
         config_use_shortwave_bioabsorption, &
         config_use_skeletal_biochemistry, &
         config_use_vertical_zsalinity, &
         config_use_modal_aerosols

    real(kind=RKIND), pointer :: &
         config_min_friction_velocity, &
         config_rapid_mode_channel_radius, &
         config_rapid_model_critical_Ra, &
         config_rapid_mode_aspect_ratio, &
         config_slow_mode_drainage_strength, &
         config_slow_mode_critical_porosity, &
         config_congelation_ice_porosity, &
         config_visible_ice_albedo, &
         config_infrared_ice_albedo, &
         config_visible_snow_albedo, &
         config_infrared_snow_albedo, &
         config_variable_albedo_thickness_limit, &
         config_ice_shortwave_tuning_parameter, &
         config_pond_shortwave_tuning_parameter, &
         config_snow_shortwave_tuning_parameter, &
         config_temp_change_snow_grain_radius_change, &
         config_max_melting_snow_grain_radius, &
         config_algae_absorption_coefficient, &
         config_ridiging_efolding_scale, &
         config_ratio_ridging_work_to_PE, &
         config_snow_to_ice_transition_depth, &
         config_pond_flushing_timescale, &
         config_min_meltwater_retained_fraction, &
         config_max_meltwater_retained_fraction, &
         config_pond_depth_to_fraction_ratio, &
         config_snow_on_pond_ice_tapering_parameter, &
         config_critical_pond_ice_thickness, &
         config_biogrid_bottom_molecular_sublayer, &
         config_bio_gravity_drainage_length_scale, &
         config_biogrid_top_molecular_sublayer, &
         config_new_ice_fraction_biotracer, &
         config_fraction_biotracer_in_frazil, &
         config_zsalinity_molecular_sublayer, &
         config_zsalinity_gravity_drainage_scale, &
         config_snow_porosity_at_ice_surface, &
         config_ratio_Si_to_N_diatoms, &
         config_ratio_Si_to_N_small_plankton, &
         config_ratio_Si_to_N_phaeocystis, &
         config_ratio_S_to_N_diatoms, &
         config_ratio_S_to_N_small_plankton, &
         config_ratio_S_to_N_phaeocystis, &
         config_ratio_Fe_to_C_diatoms, &
         config_ratio_Fe_to_C_small_plankton, &
         config_ratio_Fe_to_C_phaeocystis, &
         config_ratio_Fe_to_N_diatoms, &
         config_ratio_Fe_to_N_small_plankton, &
         config_ratio_Fe_to_N_phaeocystis, &
         config_ratio_Fe_to_DON, &
         config_ratio_Fe_to_DOC_saccharids, &
         config_ratio_Fe_to_DOC_lipids, &
         config_respiration_fraction_of_growth, &
         config_rapid_mobile_to_stationary_time, &
         config_long_mobile_to_stationary_time, &
         config_algal_maximum_velocity, &
         config_ratio_Fe_to_dust, &
         config_solubility_of_Fe_in_dust, &
         config_chla_absorptivity_of_diatoms, &
         config_chla_absorptivity_of_small_plankton, &
         config_chla_absorptivity_of_phaeocystis, &
         config_light_attenuation_diatoms, &
         config_light_attenuation_small_plankton, &
         config_light_attenuation_phaeocystis, &
         config_light_inhibition_diatoms, &
         config_light_inhibition_small_plankton, &
         config_light_inhibition_phaeocystis, &
         config_maximum_growth_rate_diatoms, &
         config_maximum_growth_rate_small_plankton, &
         config_maximum_growth_rate_phaeocystis, &
         config_temperature_growth_diatoms, &
         config_temperature_growth_small_plankton, &
         config_temperature_growth_phaeocystis, &
         config_grazed_fraction_diatoms, &
         config_grazed_fraction_small_plankton, &
         config_grazed_fraction_phaeocystis, &
         config_mortality_diatoms, &
         config_mortality_small_plankton, &
         config_mortality_phaeocystis, &
         config_temperature_mortality_diatoms, &
         config_temperature_mortality_small_plankton, &
         config_temperature_mortality_phaeocystis, &
         config_exudation_diatoms, &
         config_exudation_small_plankton, &
         config_exudation_phaeocystis, &
         config_nitrate_saturation_diatoms, &
         config_nitrate_saturation_small_plankton, &
         config_nitrate_saturation_phaeocystis, &
         config_ammonium_saturation_diatoms, &
         config_ammonium_saturation_small_plankton, &
         config_ammonium_saturation_phaeocystis, &
         config_silicate_saturation_diatoms, &
         config_silicate_saturation_small_plankton, &
         config_silicate_saturation_phaeocystis, &
         config_iron_saturation_diatoms, &
         config_iron_saturation_small_plankton, &
         config_iron_saturation_phaeocystis, &
         config_fraction_spilled_to_DON, &
         config_degredation_of_DON, &
         config_fraction_DON_ammonium, &
         config_fraction_loss_to_saccharids, &
         config_fraction_loss_to_lipids, &
         config_fraction_exudation_to_saccharids, &
         config_fraction_exudation_to_lipids, &
         config_remineralization_saccharids, &
         config_remineralization_lipids, &
         config_maximum_brine_temperature, &
         config_salinity_dependence_of_growth, &
         config_minimum_optical_depth, &
         config_slopped_grazing_fraction, &
         config_excreted_fraction, &
         config_fraction_mortality_to_ammonium, &
         config_fraction_iron_remineralized, &
         config_nitrification_rate, &
         config_desorption_loss_particulate_iron, &
         config_maximum_loss_fraction, &
         config_maximum_ratio_iron_to_saccharids, &
         config_respiration_loss_to_DMSPd, &
         config_DMSP_to_DMS_conversion_fraction, &
         config_DMSP_to_DMS_conversion_time, &
         config_DMS_oxidation_time, &
         config_mobility_type_diatoms, &
         config_mobility_type_small_plankton, &
         config_mobility_type_phaeocystis, &
         config_mobility_type_nitrate, &
         config_mobility_type_ammonium, &
         config_mobility_type_silicate, &
         config_mobility_type_DMSPp, &
         config_mobility_type_DMSPd, &
         config_mobility_type_humics, &
         config_mobility_type_saccharids, &
         config_mobility_type_lipids, &
         config_mobility_type_proteins, &
         config_mobility_type_dissolved_iron, &
         config_mobility_type_particulate_iron, &
         config_mobility_type_black_carbon1, &
         config_mobility_type_black_carbon2, &
         config_mobility_type_dust1, &
         config_mobility_type_dust2, &
         config_mobility_type_dust3, &
         config_mobility_type_dust4, &
         config_ratio_C_to_N_diatoms, &
         config_ratio_C_to_N_small_plankton, &
         config_ratio_C_to_N_phaeocystis, &
         config_ratio_chla_to_N_diatoms, &
         config_ratio_chla_to_N_small_plankton, &
         config_ratio_chla_to_N_phaeocystis, &
         config_scales_absorption_diatoms, &
         config_scales_absorption_small_plankton, &
         config_scales_absorption_phaeocystis, &
         config_ratio_C_to_N_proteins

    integer, pointer :: &
         config_boundary_layer_iteration_number

    call MPAS_pool_get_config(domain % configs, "config_thermodynamics_t
    call MPAS_pool_get_config(domain % configs, "config_heat_conductivit
    call MPAS_pool_get_config(domain % configs, "config_ocean_heat_trans
    call MPAS_pool_get_config(domain % configs, "config_calc_surface_tem
    call MPAS_pool_get_config(domain % configs, "config_min_friction_vel
    call MPAS_pool_get_config(domain % configs, "config_rapid_mode_chann
    call MPAS_pool_get_config(domain % configs, "config_rapid_model_crit
    call MPAS_pool_get_config(domain % configs, "config_rapid_mode_aspec
    call MPAS_pool_get_config(domain % configs, "config_slow_mode_draina
    call MPAS_pool_get_config(domain % configs, "config_slow_mode_critic
    call MPAS_pool_get_config(domain % configs, "config_congelation_ice_
    call MPAS_pool_get_config(domain % configs, "config_shortwave_type",
    call MPAS_pool_get_config(domain % configs, "config_albedo_type", co
    call MPAS_pool_get_config(domain % configs, "config_visible_ice_albe
    call MPAS_pool_get_config(domain % configs, "config_infrared_ice_alb
    call MPAS_pool_get_config(domain % configs, "config_visible_snow_alb
    call MPAS_pool_get_config(domain % configs, "config_infrared_snow_al
    call MPAS_pool_get_config(domain % configs, "config_variable_albedo_
    call MPAS_pool_get_config(domain % configs, "config_ice_shortwave_tu
    call MPAS_pool_get_config(domain % configs, "config_pond_shortwave_t
    call MPAS_pool_get_config(domain % configs, "config_snow_shortwave_t
    call MPAS_pool_get_config(domain % configs, "config_temp_change_snow
                                                 config_temp_change_snow
    call MPAS_pool_get_config(domain % configs, "config_max_melting_snow
    call MPAS_pool_get_config(domain % configs, "config_algae_absorption
    call MPAS_pool_get_config(domain % configs, "config_ice_strength_for
    call MPAS_pool_get_config(domain % configs, "config_ridging_particip
    call MPAS_pool_get_config(domain % configs, "config_ridging_redistri
    call MPAS_pool_get_config(domain % configs, "config_ridiging_efoldin
    call MPAS_pool_get_config(domain % configs, "config_ratio_ridging_wo
    call MPAS_pool_get_config(domain % configs, "config_atmos_boundary_m
    call MPAS_pool_get_config(domain % configs, "config_calc_surface_str
    call MPAS_pool_get_config(domain % configs, "config_use_form_drag", 
    call MPAS_pool_get_config(domain % configs, "config_use_high_frequen
    call MPAS_pool_get_config(domain % configs, "config_boundary_layer_i
    call MPAS_pool_get_config(domain % configs, "config_use_ocean_mixed_
    call MPAS_pool_get_config(domain % configs, "config_sea_freezing_tem
    call MPAS_pool_get_config(domain % configs, "config_itd_conversion_t
    call MPAS_pool_get_config(domain % configs, "config_category_bounds_
    call MPAS_pool_get_config(domain % configs, "config_snow_to_ice_tran
    call MPAS_pool_get_config(domain % configs, "config_pond_refreezing_
    call MPAS_pool_get_config(domain % configs, "config_pond_flushing_ti
    call MPAS_pool_get_config(domain % configs, "config_min_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_max_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_pond_depth_to_fr
    call MPAS_pool_get_config(domain % configs, "config_snow_on_pond_ice
                                                 config_snow_on_pond_ice
    call MPAS_pool_get_config(domain % configs, "config_critical_pond_ic
    call MPAS_pool_get_config(domain % configs, "config_skeletal_bgc_flu
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_tra
    call MPAS_pool_get_config(domain % configs, "config_scale_initial_ve
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_bio
    call MPAS_pool_get_config(domain % configs, "config_use_shortwave_bi
    call MPAS_pool_get_config(domain % configs, "config_use_modal_aeroso
    call MPAS_pool_get_config(domain % configs, "config_use_skeletal_bio
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_zsa
    call MPAS_pool_get_config(domain % configs, "config_biogrid_bottom_m
                                                 config_biogrid_bottom_m
    call MPAS_pool_get_config(domain % configs, "config_bio_gravity_drai
                                                 config_bio_gravity_drai
    call MPAS_pool_get_config(domain % configs, "config_biogrid_top_mole
    call MPAS_pool_get_config(domain % configs, "config_zsalinity_gravit
    call MPAS_pool_get_config(domain % configs, "config_new_ice_fraction
    call MPAS_pool_get_config(domain % configs, "config_fraction_biotrac
    call MPAS_pool_get_config(domain % configs, "config_zsalinity_molecu
    call MPAS_pool_get_config(domain % configs, "config_snow_porosity_at
    call MPAS_pool_get_config(domain % configs, "config_ratio_Si_to_N_di
    call MPAS_pool_get_config(domain % configs, "config_ratio_Si_to_N_sm
    call MPAS_pool_get_config(domain % configs, "config_ratio_Si_to_N_ph
    call MPAS_pool_get_config(domain % configs, "config_ratio_S_to_N_dia
    call MPAS_pool_get_config(domain % configs, "config_ratio_S_to_N_sma
    call MPAS_pool_get_config(domain % configs, "config_ratio_S_to_N_pha
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_C_di
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_C_sm
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_C_ph
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_N_di
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_N_sm
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_N_ph
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_DON"
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_DOC_
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_DOC_
    call MPAS_pool_get_config(domain % configs, "config_respiration_frac
    call MPAS_pool_get_config(domain % configs, "config_rapid_mobile_to_
    call MPAS_pool_get_config(domain % configs, "config_long_mobile_to_s
    call MPAS_pool_get_config(domain % configs, "config_algal_maximum_ve
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_dust
    call MPAS_pool_get_config(domain % configs, "config_solubility_of_Fe
    call MPAS_pool_get_config(domain % configs, "config_chla_absorptivit
    call MPAS_pool_get_config(domain % configs, "config_chla_absorptivit
                                                 config_chla_absorptivit
    call MPAS_pool_get_config(domain % configs, "config_chla_absorptivit
    call MPAS_pool_get_config(domain % configs, "config_light_attenuatio
    call MPAS_pool_get_config(domain % configs, "config_light_attenuatio
    call MPAS_pool_get_config(domain % configs, "config_light_attenuatio
    call MPAS_pool_get_config(domain % configs, "config_light_inhibition
    call MPAS_pool_get_config(domain % configs, "config_light_inhibition
    call MPAS_pool_get_config(domain % configs, "config_light_inhibition
    call MPAS_pool_get_config(domain % configs, "config_maximum_growth_r
    call MPAS_pool_get_config(domain % configs, "config_maximum_growth_r
                                                 config_maximum_growth_r
    call MPAS_pool_get_config(domain % configs, "config_maximum_growth_r
    call MPAS_pool_get_config(domain % configs, "config_temperature_grow
    call MPAS_pool_get_config(domain % configs, "config_temperature_grow
                                                 config_temperature_grow
    call MPAS_pool_get_config(domain % configs, "config_temperature_grow
    call MPAS_pool_get_config(domain % configs, "config_grazed_fraction_
    call MPAS_pool_get_config(domain % configs, "config_grazed_fraction_
    call MPAS_pool_get_config(domain % configs, "config_grazed_fraction_
    call MPAS_pool_get_config(domain % configs, "config_mortality_diatom
    call MPAS_pool_get_config(domain % configs, "config_mortality_small_
    call MPAS_pool_get_config(domain % configs, "config_mortality_phaeoc
    call MPAS_pool_get_config(domain % configs, "config_temperature_mort
    call MPAS_pool_get_config(domain % configs, "config_temperature_mort
                                                 config_temperature_mort
    call MPAS_pool_get_config(domain % configs, "config_temperature_mort
                                                 config_temperature_mort
    call MPAS_pool_get_config(domain % configs, "config_exudation_diatom
    call MPAS_pool_get_config(domain % configs, "config_exudation_small_
    call MPAS_pool_get_config(domain % configs, "config_exudation_phaeoc
    call MPAS_pool_get_config(domain % configs, "config_nitrate_saturati
    call MPAS_pool_get_config(domain % configs, "config_nitrate_saturati
                                                 config_nitrate_saturati
    call MPAS_pool_get_config(domain % configs, "config_nitrate_saturati
    call MPAS_pool_get_config(domain % configs, "config_ammonium_saturat
    call MPAS_pool_get_config(domain % configs, "config_ammonium_saturat
                                                 config_ammonium_saturat
    call MPAS_pool_get_config(domain % configs, "config_ammonium_saturat
                                                 config_ammonium_saturat
    call MPAS_pool_get_config(domain % configs, "config_silicate_saturat
    call MPAS_pool_get_config(domain % configs, "config_silicate_saturat
                                                 config_silicate_saturat
    call MPAS_pool_get_config(domain % configs, "config_silicate_saturat
    call MPAS_pool_get_config(domain % configs, "config_iron_saturation_
    call MPAS_pool_get_config(domain % configs, "config_iron_saturation_
    call MPAS_pool_get_config(domain % configs, "config_iron_saturation_
    call MPAS_pool_get_config(domain % configs, "config_fraction_spilled
    call MPAS_pool_get_config(domain % configs, "config_degredation_of_D
    call MPAS_pool_get_config(domain % configs, "config_fraction_DON_amm
    call MPAS_pool_get_config(domain % configs, "config_fraction_loss_to
    call MPAS_pool_get_config(domain % configs, "config_fraction_loss_to
    call MPAS_pool_get_config(domain % configs, "config_fraction_exudati
    call MPAS_pool_get_config(domain % configs, "config_fraction_exudati
    call MPAS_pool_get_config(domain % configs, "config_remineralization
    call MPAS_pool_get_config(domain % configs, "config_remineralization
    call MPAS_pool_get_config(domain % configs, "config_maximum_brine_te
    call MPAS_pool_get_config(domain % configs, "config_salinity_depende
    call MPAS_pool_get_config(domain % configs, "config_minimum_optical_
    call MPAS_pool_get_config(domain % configs, "config_slopped_grazing_
    call MPAS_pool_get_config(domain % configs, "config_excreted_fractio
    call MPAS_pool_get_config(domain % configs, "config_fraction_mortali
    call MPAS_pool_get_config(domain % configs, "config_fraction_iron_re
    call MPAS_pool_get_config(domain % configs, "config_nitrification_ra
    call MPAS_pool_get_config(domain % configs, "config_desorption_loss_
    call MPAS_pool_get_config(domain % configs, "config_maximum_loss_fra
    call MPAS_pool_get_config(domain % configs, "config_maximum_ratio_ir
    call MPAS_pool_get_config(domain % configs, "config_respiration_loss
    call MPAS_pool_get_config(domain % configs, "config_DMSP_to_DMS_conv
    call MPAS_pool_get_config(domain % configs, "config_DMSP_to_DMS_conv
    call MPAS_pool_get_config(domain % configs, "config_DMS_oxidation_ti
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_di
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_sm
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_ph
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_ni
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_am
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_si
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_DM
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_DM
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_hu
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_sa
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_li
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_pr
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_di
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_pa
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_bl
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_bl
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_du
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_du
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_du
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_du
    call MPAS_pool_get_config(domain % configs, "config_ratio_C_to_N_dia
    call MPAS_pool_get_config(domain % configs, "config_ratio_C_to_N_sma
    call MPAS_pool_get_config(domain % configs, "config_ratio_C_to_N_pha
    call MPAS_pool_get_config(domain % configs, "config_ratio_chla_to_N_
    call MPAS_pool_get_config(domain % configs, "config_ratio_chla_to_N_
    call MPAS_pool_get_config(domain % configs, "config_ratio_chla_to_N_
    call MPAS_pool_get_config(domain % configs, "config_scales_absorptio
    call MPAS_pool_get_config(domain % configs, "config_scales_absorptio
    call MPAS_pool_get_config(domain % configs, "config_scales_absorptio
    call MPAS_pool_get_config(domain % configs, "config_ratio_C_to_N_pro

    call colpkg_init_parameters(&
         config_cice_int("config_thermodynamics_type", config_thermodyna
         config_heat_conductivity_type, &
         config_ocean_heat_transfer_type, &
         config_calc_surface_temperature, &
         config_min_friction_velocity, &
         config_rapid_mode_channel_radius, &
         config_rapid_model_critical_Ra, &
         config_rapid_mode_aspect_ratio, &
         config_slow_mode_drainage_strength, &
         config_slow_mode_critical_porosity, &
         config_congelation_ice_porosity, &
         config_shortwave_type, &
         config_albedo_type, &
         config_visible_ice_albedo, &
         config_infrared_ice_albedo, &
         config_visible_snow_albedo, &
         config_infrared_snow_albedo, &
         config_variable_albedo_thickness_limit, &
         config_ice_shortwave_tuning_parameter, &
         config_pond_shortwave_tuning_parameter, &
         config_snow_shortwave_tuning_parameter, &
         config_temp_change_snow_grain_radius_change, &
         config_max_melting_snow_grain_radius, &
         config_algae_absorption_coefficient, &
         config_cice_int("config_ice_strength_formulation", config_ice_s
         config_cice_int("config_ridging_participation_function", config
         config_cice_int("config_ridging_redistribution_function", confi
         config_ridiging_efolding_scale, &
         config_ratio_ridging_work_to_PE, &
         config_atmos_boundary_method, &
         config_calc_surface_stresses, &
         config_use_form_drag, &
         config_use_high_frequency_coupling, &
         config_boundary_layer_iteration_number, &
         config_use_ocean_mixed_layer, &
         config_sea_freezing_temperature_type, &
         config_cice_int("config_itd_conversion_type", config_itd_conver
         config_cice_int("config_category_bounds_type", config_category_
         config_snow_to_ice_transition_depth, &
         config_pond_refreezing_type, &
         config_pond_flushing_timescale, &
         config_min_meltwater_retained_fraction, &
         config_max_meltwater_retained_fraction, &
         config_pond_depth_to_fraction_ratio, &
         config_snow_on_pond_ice_tapering_parameter, &
         config_critical_pond_ice_thickness, &
         config_skeletal_bgc_flux_type, &
         config_use_vertical_tracers, &
         config_scale_initial_vertical_bgc, &
         config_use_vertical_biochemistry, &
         config_use_shortwave_bioabsorption, &
         config_use_modal_aerosols, &
         config_use_skeletal_biochemistry, &
         config_use_vertical_zsalinity, &
         config_biogrid_bottom_molecular_sublayer, &
         config_bio_gravity_drainage_length_scale, &
         config_biogrid_top_molecular_sublayer, &
         config_new_ice_fraction_biotracer, &
         config_fraction_biotracer_in_frazil, &
         config_zsalinity_molecular_sublayer, &
         config_zsalinity_gravity_drainage_scale, &
         config_snow_porosity_at_ice_surface, &
         config_ratio_Si_to_N_diatoms, &
         config_ratio_Si_to_N_small_plankton, &
         config_ratio_Si_to_N_phaeocystis, &
         config_ratio_S_to_N_diatoms, &
         config_ratio_S_to_N_small_plankton, &
         config_ratio_S_to_N_phaeocystis, &
         config_ratio_Fe_to_C_diatoms, &
         config_ratio_Fe_to_C_small_plankton, &
         config_ratio_Fe_to_C_phaeocystis, &
         config_ratio_Fe_to_N_diatoms, &
         config_ratio_Fe_to_N_small_plankton, &
         config_ratio_Fe_to_N_phaeocystis, &
         config_ratio_Fe_to_DON, &
         config_ratio_Fe_to_DOC_saccharids, &
         config_ratio_Fe_to_DOC_lipids, &
         config_respiration_fraction_of_growth, &
         config_rapid_mobile_to_stationary_time, &
         config_long_mobile_to_stationary_time, &
         config_algal_maximum_velocity, &
         config_ratio_Fe_to_dust, &
         config_solubility_of_Fe_in_dust, &
         config_chla_absorptivity_of_diatoms, &
         config_chla_absorptivity_of_small_plankton, &
         config_chla_absorptivity_of_phaeocystis, &
         config_light_attenuation_diatoms, &
         config_light_attenuation_small_plankton, &
         config_light_attenuation_phaeocystis, &
         config_light_inhibition_diatoms, &
         config_light_inhibition_small_plankton, &
         config_light_inhibition_phaeocystis, &
         config_maximum_growth_rate_diatoms, &
         config_maximum_growth_rate_small_plankton, &
         config_maximum_growth_rate_phaeocystis, &
         config_temperature_growth_diatoms, &
         config_temperature_growth_small_plankton, &
         config_temperature_growth_phaeocystis, &
         config_grazed_fraction_diatoms, &
         config_grazed_fraction_small_plankton, &
         config_grazed_fraction_phaeocystis, &
         config_mortality_diatoms, &
         config_mortality_small_plankton, &
         config_mortality_phaeocystis, &
         config_temperature_mortality_diatoms, &
         config_temperature_mortality_small_plankton, &
         config_temperature_mortality_phaeocystis, &
         config_exudation_diatoms, &
         config_exudation_small_plankton, &
         config_exudation_phaeocystis, &
         config_nitrate_saturation_diatoms, &
         config_nitrate_saturation_small_plankton, &
         config_nitrate_saturation_phaeocystis, &
         config_ammonium_saturation_diatoms, &
         config_ammonium_saturation_small_plankton, &
         config_ammonium_saturation_phaeocystis, &
         config_silicate_saturation_diatoms, &
         config_silicate_saturation_small_plankton, &
         config_silicate_saturation_phaeocystis, &
         config_iron_saturation_diatoms, &
         config_iron_saturation_small_plankton, &
         config_iron_saturation_phaeocystis, &
         config_fraction_spilled_to_DON, &
         config_degredation_of_DON, &
         config_fraction_DON_ammonium, &
         config_fraction_loss_to_saccharids, &
         config_fraction_loss_to_lipids, &
         config_fraction_exudation_to_saccharids, &
         config_fraction_exudation_to_lipids, &
         config_remineralization_saccharids, &
         config_remineralization_lipids, &
         config_maximum_brine_temperature, &
         config_salinity_dependence_of_growth, &
         config_minimum_optical_depth, &
         config_slopped_grazing_fraction, &
         config_excreted_fraction, &
         config_fraction_mortality_to_ammonium, &
         config_fraction_iron_remineralized, &
         config_nitrification_rate, &
         config_desorption_loss_particulate_iron, &
         config_maximum_loss_fraction, &
         config_maximum_ratio_iron_to_saccharids, &
         config_respiration_loss_to_DMSPd, &
         config_DMSP_to_DMS_conversion_fraction, &
         config_DMSP_to_DMS_conversion_time, &
         config_DMS_oxidation_time, &
         config_mobility_type_diatoms, &
         config_mobility_type_small_plankton, &
         config_mobility_type_phaeocystis, &
         config_mobility_type_nitrate, &
         config_mobility_type_ammonium, &
         config_mobility_type_silicate, &
         config_mobility_type_DMSPp, &
         config_mobility_type_DMSPd, &
         config_mobility_type_humics, &
         config_mobility_type_saccharids, &
         config_mobility_type_lipids, &
         config_mobility_type_proteins, &
         config_mobility_type_dissolved_iron, &
         config_mobility_type_particulate_iron, &
         config_mobility_type_black_carbon1, &
         config_mobility_type_black_carbon2, &
         config_mobility_type_dust1, &
         config_mobility_type_dust2, &
         config_mobility_type_dust3, &
         config_mobility_type_dust4, &
         config_ratio_C_to_N_diatoms, &
         config_ratio_C_to_N_small_plankton, &
         config_ratio_C_to_N_phaeocystis, &
         config_ratio_chla_to_N_diatoms, &
         config_ratio_chla_to_N_small_plankton, &
         config_ratio_chla_to_N_phaeocystis, &
         config_scales_absorption_diatoms, &
         config_scales_absorption_small_plankton, &
         config_scales_absorption_phaeocystis, &
         config_ratio_C_to_N_proteins)

    !-------------------------------------------------------------------
    ! Parameters for thermodynamics
    !-------------------------------------------------------------------

    ! ktherm:
    ! type of thermodynamics
    ! 0 = 0-layer approximation
    ! 1 = Bitz and Lipscomb 1999
    ! 2 = mushy layer theory
    !ktherm = config_cice_int("config_thermodynamics_type", config_therm

    ! conduct:
    ! 'MU71' or 'bubbly'
    !conduct = config_heat_conductivity_type

    ! calc_Tsfc:
    ! if true, calculate surface temperature
    ! if false, Tsfc is computed elsewhere and
    ! atmos-ice fluxes are provided to CICE
    !calc_Tsfc = config_calc_surface_temperature

    ! ustar_min:
    ! minimum friction velocity for ice-ocean heat flux
    !ustar_min = config_min_friction_velocity

    ! mushy thermodynamics:

    ! a_rapid_mode:
    ! channel radius for rapid drainage mode (m)
    !a_rapid_mode = config_rapid_mode_channel_radius

    ! Rac_rapid_mode:
    ! critical rayleigh number for rapid drainage mode
    !Rac_rapid_mode = config_rapid_model_critical_Ra

    ! aspect_rapid_mode:
    ! aspect ratio for rapid drainage mode (larger=wider)
    !aspect_rapid_mode = config_rapid_mode_aspect_ratio

    ! dSdt_slow_mode:
    ! slow mode drainage strength (m s-1 K-1)
    !dSdt_slow_mode = config_slow_mode_drainage_strength

    ! phi_c_slow_mode:
    ! liquid fraction porosity cutoff for slow mode
    !phi_c_slow_mode = config_slow_mode_critical_porosity

    ! phi_i_mushy:
    ! liquid fraction of congelation ice
    !phi_i_mushy = config_congelation_ice_porosity

    !-------------------------------------------------------------------
    ! Parameters for radiation
    !-------------------------------------------------------------------

    ! shortwave:
    ! shortwave method, 'default' ('ccsm3') or 'dEdd'
    !shortwave = config_shortwave_type

    ! albedo_type:
    ! albedo parameterization, 'default' ('ccsm3') or 'constant'
    ! shortwave='dEdd' overrides this parameter
    !albedo_type = config_albedo_type

    ! baseline albedos for ccsm3 shortwave, set in namelist

    ! albicev:
    ! visible ice albedo for h > ahmax
    !albicev = config_visible_ice_albedo

    ! albicei:
    ! near-ir ice albedo for h > ahmax
    !albicei = config_infrared_ice_albedo

    ! albsnowv:
    ! cold snow albedo, visible
    !albsnowv = config_visible_snow_albedo

    ! albsnowi:
    ! cold snow albedo, near IR
    !albsnowi = config_infrared_snow_albedo

    ! ahmax:
    ! thickness above which ice albedo is constant (m)
    !ahmax = config_variable_albedo_thickness_limit

    ! dEdd tuning parameters, set in namelist

    ! R_ice:
    ! sea ice tuning parameter; +1 > 1sig increase in albedo
    !R_ice = config_ice_shortwave_tuning_parameter

    ! R_pnd:
    ! ponded ice tuning parameter; +1 > 1sig increase in albedo
    !R_pnd = config_pond_shortwave_tuning_parameter

    ! R_snw:
    ! snow tuning parameter; +1 > ~.01 change in broadband albedo
    !R_snw = config_snow_shortwave_tuning_parameter

    ! dT_mlt:
    ! change in temp for non-melt to melt snow grain radius change (C)
    !dT_mlt = config_temp_change_snow_grain_radius_change

    ! rsnw_mlt:
    ! maximum melting snow grain radius (10^-6 m)
    !rsnw_mlt = config_max_melting_snow_grain_radius

    ! kalg:
    ! algae absorption coefficient for 0.5 m thick layer
    !kalg = config_algae_absorption_coefficient

    !-------------------------------------------------------------------
    ! Parameters for ridging and strength
    !-------------------------------------------------------------------

    ! kstrength:
    ! 0 for simple Hibler (1979) formulation
    ! 1 for Rothrock (1975) pressure formulation
    !kstrength = config_cice_int("config_ice_strength_formulation", conf

    ! krdg_partic:
    ! 0 for Thorndike et al. (1975) formulation
    ! 1 for exponential participation function
    !krdg_partic = config_cice_int("config_ridging_participation_functio

    ! krdg_redist:
    ! 0 for Hibler (1980) formulation
    ! 1 for exponential redistribution function
    !krdg_redist = config_cice_int("config_ridging_redistribution_functi

    ! mu_rdg:
    ! gives e-folding scale of ridged ice (m^.5)
    ! (krdg_redist = 1)
    !mu_rdg = config_ridiging_efolding_scale

    ! Cf
    ! ratio of ridging work to PE change in ridging (kstrength = 1)
    !Cf = config_ratio_ridging_work_to_PE

    !-------------------------------------------------------------------
    ! Parameters for atmosphere
    !-------------------------------------------------------------------

    ! atmbndy:
    ! atmo boundary method, 'default' ('ccsm3') or 'constant'
    !atmbndy = config_atmos_boundary_method

    ! calc_strair:
    ! if true, calculate wind stress components
    !calc_strair = config_calc_surface_stresses

    ! formdrag:
    ! if true, calculate form drag
    !formdrag = config_use_form_drag

    ! highfreq:
    ! if true, use high frequency coupling
    !highfreq = config_use_high_frequency_coupling

    ! natmiter:
    ! number of iterations for boundary layer calculations
    !natmiter = config_boundary_layer_iteration_number

    !-------------------------------------------------------------------
    ! Parameters for ocean
    !-------------------------------------------------------------------

    ! oceanmixed_ice:
    ! if true, use ocean mixed layer
    !oceanmixed_ice = config_use_ocean_mixed_layer

    ! fbot_xfer_type:
    ! transfer coefficient type for ice-ocean heat flux
    !fbot_xfer_type = config_ocean_heat_transfer_type

    ! tfrz_option:
    ! form of ocean freezing temperature
    ! 'minus1p8' = -1.8 C
    ! 'linear_salt' = -depressT * sss
    ! 'mushy' conforms with ktherm=2
    !tfrz_option = config_sea_freezing_temperature_type

    !-------------------------------------------------------------------
    ! Parameters for the ice thickness distribution
    !-------------------------------------------------------------------

    ! kitd:
    ! type of itd conversions
    !   0 = delta function
    !   1 = linear remap
    !kitd = config_cice_int("config_itd_conversion_type", config_itd_con

    ! kcatbound:
    !   0 = old category boundary formula
    !   1 = new formula giving round numbers
    !   2 = WMO standard
    !   3 = asymptotic formula
    !kcatbound = config_cice_int("config_category_bounds_type", config_c

    !-------------------------------------------------------------------
    ! Parameters for melt ponds
    !-------------------------------------------------------------------

    ! hs0:
    ! snow depth for transition to bare sea ice (m)
    !hs0 = config_snow_to_ice_transition_depth

    ! level-ice ponds

    ! frzpnd:
    ! pond refreezing parameterization
    !frzpnd = config_pond_refreezing_type

    ! dpscale:
    ! alter e-folding time scale for flushing
    !dpscale = config_pond_flushing_timescale

    ! rfracmin:
    ! minimum retained fraction of meltwater
    !rfracmin = config_min_meltwater_retained_fraction

    ! rfracmax:
    ! maximum retained fraction of meltwater
    !rfracmax = config_max_meltwater_retained_fraction

    ! pndaspect:
    ! ratio of pond depth to pond fraction
    !pndaspect = config_pond_depth_to_fraction_ratio

    ! hs1:
    ! tapering parameter for snow on pond ice
    !hs1 = config_snow_on_pond_ice_tapering_parameter

    ! topo ponds

    ! hp1
    ! critical parameter for pond ice thickness
    !hp1 = config_critical_pond_ice_thickness

    !-------------------------------------------------------------------
    ! Parameters for biogeochemistry
    !-------------------------------------------------------------------

    ! bgc_flux_type:
    ! bgc_flux_type = config_skeletal_bgc_flux_type

    ! z_tracers:
    ! if .true., bgc or aerosol tracers are vertically resolved
    !z_tracers = config_use_vertical_tracers

    ! scale_bgc:
    ! if .true., initialize bgc tracers proportionally with salinity
    !scale_bgc = config_scale_initial_vertical_bgc

    ! solve_zbgc:
    ! if .true., solve vertical biochemistry portion of code
    !solve_zbgc = config_use_vertical_biochemistry

    ! dEdd_algae:
    ! if .true., algal absorption of Shortwave is computed in the
    !dEdd_algae = config_use_shortwave_bioabsorption

    ! skl_bgc:
    ! if true, solve skeletal biochemistry
    !skl_bgc = config_use_skeletal_biochemistry

    ! solve_zsal:
    ! if true, update salinity profile from solve_S_dt
    !solve_zsal = config_use_vertical_zsalinity

    ! modal_aero:
    ! if true, use modal aerosal optical properties
    ! only for use with tr_aero or tr_zaero
    !modal_aero = config_use_shortwave_bioabsorption

    ! grid_o:
    ! for bottom flux
    !grid_o = config_biogrid_bottom_molecular_sublayer

    ! l_sk:
    ! characteristic diffusive scale (zsalinity) (m)
    !l_sk =config_bio_gravity_drainage_length_scale

    ! grid_o_t:
    ! top grid point length scale
    !grid_o_t = config_biogrid_top_molecular_sublayer

    ! phi_snow:
    ! porosity of snow
    !phi_snow = config_snow_porosity_at_ice_surface

    ! initbio_frac:
    ! fraction of ocean tracer concentration used to initialize tracer
    !initbio_frac = config_new_ice_fraction_biotracer

    ! frazil_scav:
    ! multiple of ocean tracer concentration due to frazil scavenging
    !frazil_scav = config_fraction_biotracer_in_frazil

    ! ratio_Si2N_diatoms:
    ! ratio of algal Silicate to Nitrate (mol/mol)
    ! ratio_Si2N_diatoms = config_ratio_Si_to_N_diatoms

    ! ratio_Si2N_sp:
    ! ratio of algal Silicate to Nitrogen (mol/mol)
    ! ratio_Si2N_sp = config_ratio_Si_to_N_small_plankton

    ! ratio_Si2N_phaeo:
    ! ratio of algal Silicate to Nitrogen (mol/mol)
    ! ratio_Si2N_phaeo = config_ratio_Si_to_N_phaeocystis

    ! ratio_S2N_diatoms:
    ! ratio of algal Sulphur to Nitrogen (mol/mol)
    ! ratio_S2N_diatoms = config_ratio_S_to_N_diatoms

    ! ratio_S2N_sp:
    ! ratio of algal Sulphur to Nitrogen (mol/mol)
    ! ratio_S2N_sp = config_ratio_S_to_N_small_plankton

    ! ratio_S2N_phaeo:
    ! ratio of algal Sulphur to Nitrogen (mol/mol)
    ! ratio_S2N_phaeo = config_ratio_S_to_N_phaeocystis

    ! ratio_Fe2C_diatoms:
    ! ratio of algal iron to carbon (umol/mol)
    ! ratio_Fe2C_diatoms = config_ratio_Fe_to_C_diatoms

    ! ratio_Fe2C_sp:
    ! ratio of algal iron to carbon (umol/mol)
    ! ratio_Fe2C_sp = config_ratio_Fe_to_C_small_plankton

    ! ratio_Fe2C_phaeo:
    ! ratio of algal iron to carbon (umol/mol)
    ! ratio_Fe2C_phaeo = config_ratio_Fe_to_C_phaeocystis

    ! ratio_Fe2N_diatoms:
    ! ratio of algal iron to nitrogen (umol/mol)
    ! ratio_Fe2N_diatoms = config_ratio_Fe_to_N_diatoms

    ! ratio_Fe2N_sp:
    ! ratio of algal iron to nitrogen (umol/mol)
    ! ratio_Fe2N_sp = config_ratio_Fe_to_N_small_plankton

    ! ratio_Fe2N_phaeo:
    ! ratio of algal iron to nitrogen (umol/mol)
    ! ratio_Fe2N_phaeo = config_ratio_Fe_to_N_phaeocystis

    ! ratio_Fe2DON:
    ! ratio of iron to nitrogen of DON (nmol/umol)
    ! ratio_Fe2DON = config_ratio_Fe_to_DON

    ! ratio_Fe2DOC_s:
    ! ratio of iron to carbon of DOC (nmol/umol) saccharids
    ! ratio_Fe2DOC_s = config_ratio_Fe_to_DOC_saccharids

    ! ratio_Fe2DOC_l:
    ! ratio of iron to carbon of DOC (nmol/umol) lipids
    ! ratio_Fe2DOC_l = config_ratio_Fe_to_DOC_lipids

    ! fr_resp:
    ! fraction of algal growth lost due to respiration
    ! fr_resp = config_respiration_fraction_of_growth

    ! tau_min:
    ! rapid mobile to stationary exchanges (s) = 1.5 hours
    ! tau_min = config_rapid_mobile_to_stationary_time

    ! tau_max:
    ! long time mobile to stationary exchanges (s) = 2 days
    ! tau_max = config_long_mobile_to_stationary_time

    ! algal_vel:
    ! 0.5 cm/d(m/s) Lavoie 2005  1.5 cm/day
    ! algal_vel = config_algal_maximum_velocity

    ! R_dFe2dust:
    !  g/g (3.5% content) Tagliabue 2009
    ! R_dFe2dust = config_ratio_Fe_to_dust

    ! dustFe_sol;
    ! solubility fraction
    ! dustFe_sol = config_solubility_of_Fe_in_dust

    ! chlabs_diatoms:
    ! chl absorption (1/m/(mg/m^3))
    ! chlabs_diatoms = config_chla_absorptivity_of_diatoms

    ! chlabs_sp:
    ! chl absorption (1/m/(mg/m^3))
    ! chlabs_sp = config_chla_absorptivity_of_small_plankton

    ! chlabs_phaeo:
    ! chl absorption (1/m/(mg/m^3))
    ! chlabs_phaeo = config_chla_absorptivity_of_phaeocystis

    ! alpha2max_low_diatoms:
    ! light limitation diatoms (1/(W/m^2))
    ! alpha2max_low_diatoms = config_light_attenuation_diatoms

    ! alpha2max_low_sp:
    ! light limitation small plankton (1/(W/m^2))
    ! alpha2max_low_sp = config_light_attenuation_small_plankton

    ! alpha2max_low_phaeo:
    ! light limitation phaeocystis (1/(W/m^2))
    ! alpha2max_low_phaeo = config_light_attenuation_phaeocystis

    ! beta2max_diatoms:
    ! light inhibition diatoms(1/(W/m^2))
    ! beta2max_diatoms = config_light_inhibition_diatoms

    ! beta2max_sp:
    ! light inhibition small plankton(1/(W/m^2))
    ! beta2max_sp = config_light_inhibition_small_plankton

    ! beta2max_phaeo:
    ! light inhibition phaeocystis (1/(W/m^2))
    ! beta2max_phaeo = config_light_inhibition_phaeocystis

    ! mu_max_diatoms:
    ! maximum growth rate diatoms (1/day)
    ! mu_max_diatoms = config_maximum_growth_rate_diatoms

    ! mu_max_sp:
    ! maximum growth rate small plankton (1/day)
    ! mu_max_sp = config_maximum_growth_rate_small plankton

    ! mu_max_phaeo:
    ! maximum growth rate phaeocystis (1/day)
    ! mu_max_phaeo = config_maximum_growth_rate_phaeocystis

    ! grow_Tdep_sp:
    ! Temperature dependence of growth small plankton (1/C)
    ! grow_Tdep_sp = config_temperature_growth_small_plankton

    ! grow_Tdep_phaeo:
    ! Temperature dependence of growth phaeocystis (1/C)
    ! grow_Tdep_phaeo = config_temperature_growth_phaeocystis

    ! fr_graze_diatoms:
    ! Fraction grazed diatoms
    ! fr_graze_diatoms = config_grazed_fraction_diatoms

    ! fr_graze_sp:
    ! Fraction grazed small_plankton
    ! fr_graze_sp = config_grazed_fraction_small_plankton

    ! fr_graze_phaeo:
    ! Fraction grazed phaeocystis
    ! fr_graze_phaeo = config_grazed_fraction_phaeocystis

    ! mort_pre_diatoms:
    ! Mortality diatoms (1/day)
    ! mort_pre_diatoms = config_mortality_diatoms

    ! mort_pre_sp:
    ! Mortality small_plankton (1/day)
    ! mort_pre_sp = config_mortality_small_plankton

    ! mort_pre_phaeo:
    ! Mortality phaeocystis (1/day)
    ! mort_pre_phaeo = config_mortality_phaeocystis

    ! mort_Tdep_diatoms:
    ! T dependence of mortality diatoms (1/C)
    ! mort_Tdep_diatoms = config_temperature_mortality_diatoms

    ! mort_Tdep_sp:
    ! T dependence of mortality small plankton (1/C)
    ! mort_Tdep_sp = config_temperature_mortality_small_plankton

    ! mort_Tdep_phaeo:
    ! T dependence of mortality phaeocystis (1/C)
    ! mort_Tdep_phaeo = config_temperature_mortality_phaeocystis

    ! k_exude_diatoms:
    ! algal exudation diatoms (1/d)
    ! k_exude_diatoms = config_exudation_diatoms

    ! k_exude_sp:
    ! algal exudation small_plankton (1/d)
    ! k_exude_sp = config_exudation_small_plankton

    ! k_exude_phaeo:
    ! algal exudation phaeocystis (1/d)
    ! k_exude_phaeo = config_exudation_phaeocystis

    ! K_Nit_diatoms:
    ! nitrate half saturation diatoms (mmol/m^3)
    ! K_Nit_diatoms = config_nitrate_saturation_diatoms

    ! K_Nit_sp:
    ! nitrate half saturation small_plankton (mmol/m^3)
    ! K_Nit_sp = config_nitrate_saturation_small_plankton

    ! K_Nit_phaeo:
    ! nitrate half saturation phaeocystis (mmol/m^3)
    ! K_Nit_phaeocystis = config_nitrate_saturation_phaeocystis

    ! K_Am_diatoms:
    ! ammonium half saturation diatoms (mmol/m^3)
    ! K_Am_diatoms = config_ammonium_saturation_diatoms

    ! K_Am_sp:
    ! ammonium half saturation small_plankton (mmol/m^3)
    ! K_Am_sp = config_ammonium_saturation_small_plankton

    ! K_Am_phaeo:
    ! ammonium half saturation phaeocystis (mmol/m^3)
    ! K_Am_phaeocystis = config_ammonium_saturation_phaeocystis

    ! K_Sil_diatoms:
    ! silicate half saturation diatoms (mmol/m^3)
    ! K_Sil_diatoms = config_silicate_saturation_diatoms

    ! K_Sil_sp:
    ! silicate half saturation small_plankton (mmol/m^3)
    ! K_Sil_sp = config_silicate_saturation_small_plankton

    ! K_Sil_phaeo:
    ! silicate half saturation phaeocystis (mmol/m^3)
    ! K_Sil_phaeocystis = config_silicate_saturation_phaeocystis

    ! K_Fe_diatoms:
    ! iron half saturation diatoms (nM)
    ! K_Fe_diatoms = config_iron_saturation_diatoms

    ! K_Fe_sp:
    ! iron half saturation small_plankton (nM)
    ! K_Fe_sp = config_iron_saturation_small_plankton

    ! K_Fe_phaeo:
    ! iron half saturation phaeocystis (nM)
    ! K_Fe_phaeocystis = config_iron_saturation_phaeocystis

    ! f_don_protein:
    ! fraction of spilled grazing to proteins    !
    ! f_don_protein = config_fraction_spilled_to_DON

    ! kn_bac_protein:
    ! Bacterial degredation of DON (1/d)    !     !
    ! kn_bac_protein = config_degredation_of_DON

    ! f_don_Am_protein:
    ! fraction of remineralized DON to ammonium    !
    ! f_don_Am_protein = config_fraction_DON_ammonium

    ! f_doc_s:
    ! fraction of mortality to DOC saccharids
    ! f_doc_s = config_fraction_loss_to_saccharids

    ! f_doc_l:
    ! fraction of mortality to DOC lipids
    ! f_doc_l = config_fraction_loss_to_lipids

    ! f_exude_s:
    ! fraction of exudation to DOC saccharids
    ! f_exude_s = config_fraction_exudation_to_saccharids

    ! f_exude_l:
    ! fraction of exudation to DOC lipids
    ! f_exude_l = config_fraction_exudation_to_lipids

    ! k_bac_s:
    ! Bacterial degredation of DOC (1/d) saccharids
    ! k_bac_s = config_remineralization_saccharids

    ! k_bac_l:
    ! Bacterial degredation of DOC (1/d) lipids
    ! k_bac_l = config_remineralization_lipids

    ! T_max:
    ! maximum temperature (C)
    ! T_max = config_maximum_brine_temperature

    ! fsal:
    ! Salinity limitation (ppt)
    ! fsal = config_salinity_dependence_of_growth

    ! op_dep_min:
    ! Light attenuates for optical depths exceeding min
    ! op_dep_min = config_minimum_optical_depth

    ! fr_graze_s:
    ! fraction of grazing spilled or slopped
    ! fr_graze_s = config_slopped_grazing_fraction

    ! fr_graze_e:
    ! fraction of assimilation excreted
    ! fr_graze_e = config_excreted_fraction

    ! fr_mort2min:
    ! fractionation of mortality to Am
    ! fr_mort2min = config_fraction_mortality_to_ammonium

    ! fr_dFe:
    ! remineralized nitrogen (in units of algal iron)
    ! fr_dFe = config_fraction_iron_remineralized

    ! k_nitrif:
    ! nitrification rate (1/day)
    ! k_nitrif = config_nitrification_rate

    ! t_iron_conv:
    ! desorption loss pFe to dFe (day)
    ! t_iron_conv = config_desorption_loss_particulate_iron

    ! max_loss:
    ! restrict uptake to % of remaining value
    ! max_loss = config_maximum_loss_fraction

    ! max_dfe_doc1:
    ! max ratio of dFe to saccharides in the ice  (nM Fe/muM C)
    ! max_dfe_doc1 = config_maximum_ratio_iron_to_saccharids

    ! fr_resp_s:
    ! DMSPd fraction of respiration loss as DMSPd
    ! fr_resp_s = config_respiration_loss_to_DMSPd

    ! y_sk_DMS:
    ! fraction conversion given high yield
    ! y_sk_DMS = config_DMSP_to_DMS_conversion_fraction

    ! t_sk_conv:
    ! Stefels conversion time (d)
    ! t_sk_conv = config_DMSP_to_DMS_conversion_time

    ! t_sk_ox:
    ! DMS oxidation time (d)
    ! t_sk_ox = config_DMS_oxidation_time

    ! algaltype_diatoms:
    ! mobility type diatoms
    ! algaltype_diatoms = config_mobility_type_diatoms

    ! algaltype_sp:
    ! mobility type small_plankton
    ! algaltype_sp = config_mobility_type_small_plankton

    ! algaltype_phaeo:
    ! mobility type phaeocystis
    ! algaltype_phaeo = config_mobility_type_phaeocystis

    ! nitratetype:
    ! mobility type nitrate
    ! nitratetype = config_mobility_type_nitrate

    ! ammoniumtype:
    ! mobility type ammonium
    ! ammoniumtype = config_mobility_type_ammonium

    ! silicatetype:
    ! mobility type silicate
    ! silicatetype = config_mobility_type_silicate

    ! dmspptype:
    ! mobility type DMSPp
    ! dmspptype = config_mobility_type_DMSPp

    ! dmspdtype:
    ! mobility type DMSPd
    ! dmspdtype = config_mobility_type_DMSPd

    ! humicstype:
    ! mobility type humics
    ! humicstype = config_mobility_type_humics

    ! doctype_s:
    ! mobility type sachharids
    ! doctype_s = config_mobility_type_saccharids

    ! doctype_l:
    ! mobility type lipids
    ! doctype_l = config_mobility_type_lipids

    ! dontype_protein:
    ! mobility type proteins
    ! dontype_protein = config_mobility_type_proteins

    ! fedtype_1:
    ! mobility type dissolved iron
    ! fedtype_1 =  config_mobility_type_dissolved_iron

    ! feptype_1:
    ! mobility type particulate iron
    ! feptype_1 =  config_mobility_type_particulate_iron

    ! zaerotype_bc1:
    ! mobility type for black carbon 1
    ! zaerotype_bc1 = config_mobility_type_black_carbon1

    ! zaerotype_bc2:
    ! mobility type for black carbon 2
    ! zaerotype_bc2 = config_mobility_type_black_carbon2

    ! zaerotype_dust1:
    ! mobility type for dust 1
    ! zaerotype_dust1 = config_mobility_type_dust1

    ! zaerotype_dust2:
    ! mobility type for dust 2
    ! zaerotype_dust2 = config_mobility_type_dust2

    ! zaerotype_dust3:
    ! mobility type for dust 3
    ! zaerotype_dust3 = config_mobility_type_dust3

    ! zaerotype_dust4:
    ! mobility type for dust 4
    ! zaerotype_dust4 = config_mobility_type_dust4

    ! ratio_C2N_diatoms:
    ! algal C to N ratio (mol/mol) diatoms
    ! ratio_C2N_diatoms = config_ratio_C_to_N_diatoms

    ! ratio_C2N_sp:
    ! algal C to N ratio (mol/mol) small_plankton
    ! ratio_C2N_sp = config_ratio_C_to_N_small_plankton

    ! ratio_C2N_phaeo:
    ! algal C to N ratio (mol/mol) phaeocystis
    ! ratio_C2N_phaeo = config_ratio_C_to_N_phaeocystis

    ! ratio_chl2N_diatoms:
    ! algal chla to N ratio (mol/mol) diatoms
    ! ratio_chl2N_diatoms = config_ratio_chla_to_N_diatoms

    ! ratio_chl2N_sp:
    ! algal chla to N ratio (mol/mol) small_plankton
    ! ratio_chl2N_sp = config_ratio_chla_to_N_small_plankton

    ! ratio_chl2N_phaeo:
    ! algal chla to N ratio (mol/mol) phaeocystis
    ! ratio_chl2N_phaeo = config_ratio_chla_to_N_phaeocystis

    ! F_abs_chl_diatoms:
    ! scales absorbed radiation for dEdd diatoms
    ! F_abs_chl_diatoms = config_scales_absorption_diatoms

    ! F_abs_chl_sp:
    ! scales absorbed radiation for dEdd small_plankton
    ! F_abs_chl_sp = config_scales_absorption_small_plankton

    ! F_abs_chl_phaeo:
    ! scales absorbed radiation for dEdd phaeocystis
    ! F_abs_chl_phaeo = config_scales_absorption_phaeocystis

    ! ratio_C2N_proteins:
    ! ratio of C to N in proteins (mol/mol)
    ! ratio_C2N_proteins = config_ratio_C_to_N_proteins

    ! grid_oS:
    ! for bottom flux (zsalinity)
    !grid_oS = config_zsalinity_molecular_sublayer

    ! l_skS:
    ! 0.02 characteristic skeletal layer thickness (m) (zsalinity)
    !l_skS = config_zsalinity_gravity_drainage_scale

  end subroutine init_column_package_configs

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  config_error
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 5th Feburary 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine config_error(config_name, config_value, valid_options)

    character(len=*), intent(in) :: &
         config_name, &
         config_value, &
         valid_options

    call mpas_log_write("config_error: "//trim(config_name)//' has inval
    call mpas_log_write(trim(config_name)//': '//trim(config_value), mes
    call mpas_log_write('valid options: '//trim(valid_options), messageT

  end subroutine config_error

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  config_cice_int
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 20th January 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  function config_cice_int(configName, configValue) result(configValueCi

    character(len=*), intent(in) :: &
         configName, &
         configValue

    integer :: configValueCice

    select case (trim(configName))

    ! ktherm
    case ("config_thermodynamics_type")

       select case (trim(configValue))
       case ("zero layer")
          configValueCice = 0
       case ("BL99")
          configValueCice = 1
       case ("mushy")
          configValueCice = 2
       end select

    ! kitd
    case ("config_itd_conversion_type")

       select case (trim(configValue))
       case ("delta function")
          configValueCice = 0
       case ("linear remap")
          configValueCice = 1
       end select

    ! kcatbound
    case ("config_category_bounds_type")

       select case (trim(configValue))
       case ("single category")
          configValueCice = -1
       case ("original")
          configValueCice = 0
       case ("new")
          configValueCice = 1
       case ("WMO")
          configValueCice = 2
       case ("asymptotic")
          configValueCice = 3
       end select

    ! kstrength
    case ("config_ice_strength_formulation")

       select case (trim(configValue))
       case ("Hibler79")
          configValueCice = 0
       case ("Rothrock75")
          configValueCice = 1
       end select

    ! krdg_partic
    case ("config_ridging_participation_function")

       select case (trim(configValue))
       case ("Thorndike75")
          configValueCice = 0
       case ("exponential")
          configValueCice = 1
       end select

    ! krdg_redist
    case ("config_ridging_redistribution_function")

       select case (trim(configValue))
       case ("Hibler80")
          configValueCice = 0
       case ("exponential")
          configValueCice = 1
       end select

    end select

  end function config_cice_int

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_non_activated_pointers
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 5th March 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_non_activated_pointers(domain)

    type(domain_type) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         drag, &
         tracers

    ! packages
    logical, pointer :: &
         pkgColumnTracerIceAgeActive, &
         pkgColumnTracerFirstYearIceActive, &
         pkgColumnTracerLevelIceActive, &
         pkgColumnTracerPondsActive, &
         pkgColumnTracerLidThicknessActive, &
         pkgColumnTracerAerosolsActive, &
         pkgColumnFormDragActive, &
         pkgColumnBiogeochemistryActive, &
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


    ! mesh stand-ins
    type(field1DReal), pointer :: &
         latCell, lonCell ! nCells array

    type(field3DReal), pointer :: &
         iceAreaCategory

    ! drag variables
    type(field1DReal), pointer :: &
         oceanDragCoefficientSkin, &
         oceanDragCoefficientFloe, &
         oceanDragCoefficientKeel, &
         airDragCoefficientSkin, &
         airDragCoefficientFloe, &
         airDragCoefficientPond, &
         airDragCoefficientRidge, &
         dragFreeboard, &
         dragIceSnowDraft, &
         dragRidgeHeight, &
         dragRidgeSeparation, &
         dragKeelDepth, &
         dragKeelSeparation, &
         dragFloeLength, &
         dragFloeSeparation

    block => domain % blocklist
    do while (associated(block))

       !----------------------------------------------------------------
       ! tracers
       !----------------------------------------------------------------

       call MPAS_pool_get_package(block % packages, "pkgColumnTracerIceA
       call MPAS_pool_get_package(block % packages, "pkgColumnTracerFirs
       call MPAS_pool_get_package(block % packages, "pkgColumnTracerLeve
       call MPAS_pool_get_package(block % packages, "pkgColumnTracerPond
       call MPAS_pool_get_package(block % packages, "pkgColumnTracerLidT
       call MPAS_pool_get_package(block % packages, "pkgColumnTracerAero
       call MPAS_pool_get_package(block % packages, "pkgColumnBiogeochem
       call MPAS_pool_get_package(block % packages, "pkgTracerBrineActiv
       call MPAS_pool_get_package(block % packages, "pkgTracerMobileFrac
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalAl
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalNi
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalCa
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalAm
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalSi
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalDM
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalNo
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalHu
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalDO
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalIr
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalAl
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalNi
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalCa
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalAm
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalSi
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalDM
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalNo
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalHu
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalDO
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalIr
       call MPAS_pool_get_package(block % packages, "pkgTracerZAerosolsA
       call MPAS_pool_get_package(block % packages, "pkgTracerZSalinityA


       ! ice age
       if (.not. pkgColumnTracerIceAgeActive) then
          call set_stand_in_tracer_array(block, "iceAge")
       endif

       ! first year ice
       if (.not. pkgColumnTracerFirstYearIceActive) then
          call set_stand_in_tracer_array(block, "firstYearIceArea")
       endif

       ! level ice
       if (.not. pkgColumnTracerLevelIceActive) then
          call set_stand_in_tracer_array(block, "levelIceArea")
          call set_stand_in_tracer_array(block, "levelIceVolume")
       endif

       ! ponds
       if (.not. pkgColumnTracerPondsActive) then
          call set_stand_in_tracer_array(block, "pondArea")
          call set_stand_in_tracer_array(block, "pondDepth")
       endif

       ! pond lids
       if (.not. pkgColumnTracerLidThicknessActive) then
          call set_stand_in_tracer_array(block, "pondLidThickness")
       endif

       ! aerosols
       if (.not. pkgColumnTracerAerosolsActive) then
          call set_stand_in_tracer_array(block, "snowScatteringAerosol")
          call set_stand_in_tracer_array(block, "snowBodyAerosol")
          call set_stand_in_tracer_array(block, "iceScatteringAerosol")
          call set_stand_in_tracer_array(block, "iceBodyAerosol")
       endif

       ! biogeochemistry
       if (.not. pkgTracerBrineActive) then
          call set_stand_in_tracer_array(block, "brineFraction")
       endif
       if (.not. pkgTracerMobileFractionActive) then
          call set_stand_in_tracer_array(block, "mobileFraction")
       endif
       if (.not. pkgTracerSkeletalAlgaeActive) then
          call set_stand_in_tracer_array(block, "skeletalAlgaeConc")
       endif
       if (.not. pkgTracerSkeletalNitrateActive) then
          call set_stand_in_tracer_array(block, "skeletalNitrateConc")
       endif
       if (.not. pkgTracerSkeletalSilicateActive) then
          call set_stand_in_tracer_array(block, "skeletalSilicateConc")
       endif
       if (.not. pkgTracerSkeletalAmmoniumActive) then
             call set_stand_in_tracer_array(block, "skeletalAmmoniumConc
       endif
       if (.not. pkgTracerSkeletalDMSActive) then
          call set_stand_in_tracer_array(block, "skeletalDMSPpConc")
          call set_stand_in_tracer_array(block, "skeletalDMSPpConc")
          call set_stand_in_tracer_array(block, "skeletalDMSConc")
       endif
       if (.not. pkgTracerSkeletalCarbonActive) then
          call set_stand_in_tracer_array(block, "skeletalDOCConc")
          call set_stand_in_tracer_array(block, "skeletalDICConc")
       endif
       if (.not. pkgTracerSkeletalDONActive) then
          call set_stand_in_tracer_array(block, "skeletalDONConc")
       endif
       if (.not. pkgTracerSkeletalNonreactiveActive) then
          call set_stand_in_tracer_array(block, "skeletalNonreactiveConc
       endif
       if (.not. pkgTracerSkeletalHumicsActive) then
          call set_stand_in_tracer_array(block, "skeletalHumicsConc")
       endif
       if (.not. pkgTracerSkeletalIronActive) then
          call set_stand_in_tracer_array(block, "skeletalParticulateIron
          call set_stand_in_tracer_array(block, "skeletalDissolvedIronCo
       endif
       if (.not. pkgTracerVerticalAlgaeActive) then
          call set_stand_in_tracer_array(block, "verticalAlgaeConc")
          call set_stand_in_tracer_array(block, "verticalAlgaeSnow")
          call set_stand_in_tracer_array(block, "verticalAlgaeIce")
       endif
       if (.not. pkgTracerVerticalNitrateActive) then
          call set_stand_in_tracer_array(block, "verticalNitrateConc")
          call set_stand_in_tracer_array(block, "verticalNitrateSnow")
          call set_stand_in_tracer_array(block, "verticalNitrateIce")
       endif
       if (.not. pkgTracerVerticalSilicateActive) then
          call set_stand_in_tracer_array(block, "verticalSilicateConc")
          call set_stand_in_tracer_array(block, "verticalSilicateSnow")
          call set_stand_in_tracer_array(block, "verticalSilicateIce")
       endif
       if (.not. pkgTracerVerticalAmmoniumActive) then
          call set_stand_in_tracer_array(block, "verticalAmmoniumConc")
          call set_stand_in_tracer_array(block, "verticalAmmoniumSnow")
          call set_stand_in_tracer_array(block, "verticalAmmoniumIce")
       endif
       if (.not. pkgTracerVerticalDMSActive) then
          call set_stand_in_tracer_array(block, "verticalDMSPpConc")
          call set_stand_in_tracer_array(block, "verticalDMSPdConc")
          call set_stand_in_tracer_array(block, "verticalDMSConc")
          call set_stand_in_tracer_array(block, "verticalDMSPpSnow")
          call set_stand_in_tracer_array(block, "verticalDMSPdSnow")
          call set_stand_in_tracer_array(block, "verticalDMSSnow")
          call set_stand_in_tracer_array(block, "verticalDMSPpIce")
          call set_stand_in_tracer_array(block, "verticalDMSPdIce")
          call set_stand_in_tracer_array(block, "verticalDMSIce")
       endif
       if (.not. pkgTracerVerticalCarbonActive) then
          call set_stand_in_tracer_array(block, "verticalDOCConc")
          call set_stand_in_tracer_array(block, "verticalDICConc")
          call set_stand_in_tracer_array(block, "verticalDOCSnow")
          call set_stand_in_tracer_array(block, "verticalDICSnow")
          call set_stand_in_tracer_array(block, "verticalDOCIce")
          call set_stand_in_tracer_array(block, "verticalDICIce")
       endif
       if (.not. pkgTracerVerticalDONActive) then
          call set_stand_in_tracer_array(block, "verticalDONConc")
          call set_stand_in_tracer_array(block, "verticalDONSnow")
          call set_stand_in_tracer_array(block, "verticalDONIce")
       endif
       if (.not. pkgTracerVerticalNonreactiveActive) then
          call set_stand_in_tracer_array(block, "verticalNonreactiveConc
          call set_stand_in_tracer_array(block, "verticalNonreactiveSnow
          call set_stand_in_tracer_array(block, "verticalNonreactiveIce"
       endif
       if (.not. pkgTracerVerticalHumicsActive) then
          call set_stand_in_tracer_array(block, "verticalHumicsConc")
          call set_stand_in_tracer_array(block, "verticalHumicsSnow")
          call set_stand_in_tracer_array(block, "verticalHumicsIce")
       endif
       if (.not. pkgTracerVerticalIronActive) then
          call set_stand_in_tracer_array(block, "verticalParticulateIron
          call set_stand_in_tracer_array(block, "verticalDissolvedIronCo
          call set_stand_in_tracer_array(block, "verticalParticulateIron
          call set_stand_in_tracer_array(block, "verticalDissolvedIronSn
          call set_stand_in_tracer_array(block, "verticalParticulateIron
          call set_stand_in_tracer_array(block, "verticalDissolvedIronIc
       endif
       if (.not. pkgTracerZAerosolsActive) then
          call set_stand_in_tracer_array(block, "verticalAerosolsConc")
          call set_stand_in_tracer_array(block, "verticalAerosolsSnow")
          call set_stand_in_tracer_array(block, "verticalAerosolsIce")
       endif
       if (.not. pkgTracerZSalinityActive) then
          call set_stand_in_tracer_array(block, "verticalSalinity")
       endif

       !----------------------------------------------------------------
       ! other column packages
       !----------------------------------------------------------------

       ! form drag
       call MPAS_pool_get_package(block % packages, "pkgColumnFormDragAc

       if (.not. pkgColumnFormDragActive) then

          ! get mesh stand-ins if have ones of right dimensions
          call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
          call MPAS_pool_get_field(mesh, "latCell", latCell) ! nCells re

          call MPAS_pool_get_subpool(block % structs, "drag", drag)

          call MPAS_pool_get_field(drag, "oceanDragCoefficientSkin", oce
          call MPAS_pool_get_field(drag, "oceanDragCoefficientFloe", oce
          call MPAS_pool_get_field(drag, "oceanDragCoefficientKeel", oce
          call MPAS_pool_get_field(drag, "airDragCoefficientSkin", airDr
          call MPAS_pool_get_field(drag, "airDragCoefficientFloe", airDr
          call MPAS_pool_get_field(drag, "airDragCoefficientPond", airDr
          call MPAS_pool_get_field(drag, "airDragCoefficientRidge", airD
          call MPAS_pool_get_field(drag, "dragFreeboard", dragFreeboard)
          call MPAS_pool_get_field(drag, "dragIceSnowDraft", dragIceSnow
          call MPAS_pool_get_field(drag, "dragRidgeHeight", dragRidgeHei
          call MPAS_pool_get_field(drag, "dragRidgeSeparation", dragRidg
          call MPAS_pool_get_field(drag, "dragKeelDepth", dragKeelDepth)
          call MPAS_pool_get_field(drag, "dragKeelSeparation", dragKeelS
          call MPAS_pool_get_field(drag, "dragFloeLength", dragFloeLengt
          call MPAS_pool_get_field(drag, "dragFloeSeparation", dragFloeS

          oceanDragCoefficientSkin % array     => latCell % array
          oceanDragCoefficientFloe % array     => latCell % array
          oceanDragCoefficientKeel % array     => latCell % array
          airDragCoefficientSkin % array       => latCell % array
          airDragCoefficientFloe % array       => latCell % array
          airDragCoefficientPond % array       => latCell % array
          airDragCoefficientRidge % array      => latCell % array
          dragFreeboard % array                => latCell % array
          dragIceSnowDraft % array             => latCell % array
          dragRidgeHeight % array              => latCell % array
          dragRidgeSeparation % array          => latCell % array
          dragKeelDepth % array                => latCell % array
          dragKeelSeparation % array           => latCell % array
          dragFloeLength % array               => latCell % array
          dragFloeSeparation % array           => latCell % array

       endif

       block => block % next
    end do

  end subroutine init_column_non_activated_pointers

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  finalize_column_non_activated_pointers
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 29th October 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine finalize_column_non_activated_pointers(domain)

    type(domain_type) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         drag, &
         tracers

    ! packages
    logical, pointer :: &
         pkgColumnTracerIceAgeActive, &
         pkgColumnTracerFirstYearIceActive, &
         pkgColumnTracerLevelIceActive, &
         pkgColumnTracerPondsActive, &
         pkgColumnTracerLidThicknessActive, &
         pkgColumnTracerAerosolsActive, &
         pkgColumnFormDragActive, &
         pkgColumnBiogeochemistryActive, &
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

    ! drag variables
    type(field1DReal), pointer :: &
         oceanDragCoefficientSkin, &
         oceanDragCoefficientFloe, &
         oceanDragCoefficientKeel, &
         airDragCoefficientSkin, &
         airDragCoefficientFloe, &
         airDragCoefficientPond, &
         airDragCoefficientRidge, &
         dragFreeboard, &
         dragIceSnowDraft, &
         dragRidgeHeight, &
         dragRidgeSeparation, &
         dragKeelDepth, &
         dragKeelSeparation, &
         dragFloeLength, &
         dragFloeSeparation

    block => domain % blocklist
    do while (associated(block))

       !----------------------------------------------------------------
       ! tracers
       !----------------------------------------------------------------

       call MPAS_pool_get_package(block % packages, "pkgColumnTracerIceA
       call MPAS_pool_get_package(block % packages, "pkgColumnTracerFirs
       call MPAS_pool_get_package(block % packages, "pkgColumnTracerLeve
       call MPAS_pool_get_package(block % packages, "pkgColumnTracerPond
       call MPAS_pool_get_package(block % packages, "pkgColumnTracerLidT
       call MPAS_pool_get_package(block % packages, "pkgColumnTracerAero
       call MPAS_pool_get_package(block % packages, "pkgColumnBiogeochem
       call MPAS_pool_get_package(block % packages, "pkgTracerBrineActiv
       call MPAS_pool_get_package(block % packages, "pkgTracerMobileFrac
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalAl
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalNi
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalCa
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalAm
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalSi
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalDM
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalNo
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalHu
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalDO
       call MPAS_pool_get_package(block % packages, "pkgTracerSkeletalIr
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalAl
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalNi
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalCa
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalAm
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalSi
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalDM
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalNo
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalHu
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalDO
       call MPAS_pool_get_package(block % packages, "pkgTracerVerticalIr
       call MPAS_pool_get_package(block % packages, "pkgTracerZAerosolsA
       call MPAS_pool_get_package(block % packages, "pkgTracerZSalinityA

       ! ice age
       if (.not. pkgColumnTracerIceAgeActive) then
          call finalize_stand_in_tracer_array(block, "iceAge")
       endif

       ! first year ice
       if (.not. pkgColumnTracerFirstYearIceActive) then
          call finalize_stand_in_tracer_array(block, "firstYearIceArea")
       endif

       ! level ice
       if (.not. pkgColumnTracerLevelIceActive) then
          call finalize_stand_in_tracer_array(block, "levelIceArea")
          call finalize_stand_in_tracer_array(block, "levelIceVolume")
       endif

       ! ponds
       if (.not. pkgColumnTracerPondsActive) then
          call finalize_stand_in_tracer_array(block, "pondArea")
          call finalize_stand_in_tracer_array(block, "pondDepth")
       endif

       ! pond lids
       if (.not. pkgColumnTracerLidThicknessActive) then
          call finalize_stand_in_tracer_array(block, "pondLidThickness")
       endif

       ! aerosols
       if (.not. pkgColumnTracerAerosolsActive) then
          call finalize_stand_in_tracer_array(block, "snowScatteringAero
          call finalize_stand_in_tracer_array(block, "snowBodyAerosol")
          call finalize_stand_in_tracer_array(block, "iceScatteringAeros
          call finalize_stand_in_tracer_array(block, "iceBodyAerosol")
       endif

       ! biogeochemistry
       if (.not. pkgTracerBrineActive) then
          call finalize_stand_in_tracer_array(block, "brineFraction")
       endif
       if (.not. pkgTracerMobileFractionActive) then
          call finalize_stand_in_tracer_array(block, "mobileFraction")
       endif
       if (.not. pkgTracerSkeletalAlgaeActive) then
          call finalize_stand_in_tracer_array(block, "skeletalAlgaeConc"
       endif
       if (.not. pkgTracerSkeletalNitrateActive) then
          call finalize_stand_in_tracer_array(block, "skeletalNitrateCon
       endif
       if (.not. pkgTracerSkeletalSilicateActive) then
          call finalize_stand_in_tracer_array(block, "skeletalSilicateCo
       endif
       if (.not. pkgTracerSkeletalAmmoniumActive) then
             call finalize_stand_in_tracer_array(block, "skeletalAmmoniu
       endif
       if (.not. pkgTracerSkeletalDMSActive) then
          call finalize_stand_in_tracer_array(block, "skeletalDMSPpConc"
          call finalize_stand_in_tracer_array(block, "skeletalDMSPpConc"
          call finalize_stand_in_tracer_array(block, "skeletalDMSConc")
       endif
       if (.not. pkgTracerSkeletalCarbonActive) then
          call finalize_stand_in_tracer_array(block, "skeletalDOCConc")
          call finalize_stand_in_tracer_array(block, "skeletalDICConc")
       endif
       if (.not. pkgTracerSkeletalDONActive) then
          call finalize_stand_in_tracer_array(block, "skeletalDONConc")
       endif
       if (.not. pkgTracerSkeletalNonreactiveActive) then
          call finalize_stand_in_tracer_array(block, "skeletalNonreactiv
       endif
       if (.not. pkgTracerSkeletalHumicsActive) then
          call finalize_stand_in_tracer_array(block, "skeletalHumicsConc
       endif
       if (.not. pkgTracerSkeletalIronActive) then
          call finalize_stand_in_tracer_array(block, "skeletalParticulat
          call finalize_stand_in_tracer_array(block, "skeletalDissolvedI
       endif
       if (.not. pkgTracerVerticalAlgaeActive) then
          call finalize_stand_in_tracer_array(block, "verticalAlgaeConc"
          call finalize_stand_in_tracer_array(block, "verticalAlgaeSnow"
          call finalize_stand_in_tracer_array(block, "verticalAlgaeIce")
       endif
       if (.not. pkgTracerVerticalNitrateActive) then
          call finalize_stand_in_tracer_array(block, "verticalNitrateCon
          call finalize_stand_in_tracer_array(block, "verticalNitrateSno
          call finalize_stand_in_tracer_array(block, "verticalNitrateIce
       endif
       if (.not. pkgTracerVerticalSilicateActive) then
          call finalize_stand_in_tracer_array(block, "verticalSilicateCo
          call finalize_stand_in_tracer_array(block, "verticalSilicateSn
          call finalize_stand_in_tracer_array(block, "verticalSilicateIc
       endif
       if (.not. pkgTracerVerticalAmmoniumActive) then
          call finalize_stand_in_tracer_array(block, "verticalAmmoniumCo
          call finalize_stand_in_tracer_array(block, "verticalAmmoniumSn
          call finalize_stand_in_tracer_array(block, "verticalAmmoniumIc
       endif
       if (.not. pkgTracerVerticalDMSActive) then
          call finalize_stand_in_tracer_array(block, "verticalDMSPpConc"
          call finalize_stand_in_tracer_array(block, "verticalDMSPdConc"
          call finalize_stand_in_tracer_array(block, "verticalDMSConc")
          call finalize_stand_in_tracer_array(block, "verticalDMSPpSnow"
          call finalize_stand_in_tracer_array(block, "verticalDMSPdSnow"
          call finalize_stand_in_tracer_array(block, "verticalDMSSnow")
          call finalize_stand_in_tracer_array(block, "verticalDMSPpIce")
          call finalize_stand_in_tracer_array(block, "verticalDMSPdIce")
          call finalize_stand_in_tracer_array(block, "verticalDMSIce")
       endif
       if (.not. pkgTracerVerticalCarbonActive) then
          call finalize_stand_in_tracer_array(block, "verticalDOCConc")
          call finalize_stand_in_tracer_array(block, "verticalDICConc")
          call finalize_stand_in_tracer_array(block, "verticalDOCSnow")
          call finalize_stand_in_tracer_array(block, "verticalDICSnow")
          call finalize_stand_in_tracer_array(block, "verticalDOCIce")
          call finalize_stand_in_tracer_array(block, "verticalDICIce")
       endif
       if (.not. pkgTracerVerticalDONActive) then
          call finalize_stand_in_tracer_array(block, "verticalDONConc")
          call finalize_stand_in_tracer_array(block, "verticalDONSnow")
          call finalize_stand_in_tracer_array(block, "verticalDONIce")
       endif
       if (.not. pkgTracerVerticalNonreactiveActive) then
          call finalize_stand_in_tracer_array(block, "verticalNonreactiv
          call finalize_stand_in_tracer_array(block, "verticalNonreactiv
          call finalize_stand_in_tracer_array(block, "verticalNonreactiv
       endif
       if (.not. pkgTracerVerticalHumicsActive) then
          call finalize_stand_in_tracer_array(block, "verticalHumicsConc
          call finalize_stand_in_tracer_array(block, "verticalHumicsSnow
          call finalize_stand_in_tracer_array(block, "verticalHumicsIce"
       endif
       if (.not. pkgTracerVerticalIronActive) then
          call finalize_stand_in_tracer_array(block, "verticalParticulat
          call finalize_stand_in_tracer_array(block, "verticalDissolvedI
          call finalize_stand_in_tracer_array(block, "verticalParticulat
          call finalize_stand_in_tracer_array(block, "verticalDissolvedI
          call finalize_stand_in_tracer_array(block, "verticalParticulat
          call finalize_stand_in_tracer_array(block, "verticalDissolvedI
       endif
       if (.not. pkgTracerZAerosolsActive) then
          call finalize_stand_in_tracer_array(block, "verticalAerosolsCo
          call finalize_stand_in_tracer_array(block, "verticalAerosolsSn
          call finalize_stand_in_tracer_array(block, "verticalAerosolsIc
       endif
       if (.not. pkgTracerZSalinityActive) then
          call finalize_stand_in_tracer_array(block, "verticalSalinity")
       endif

       !----------------------------------------------------------------
       ! other column packages
       !----------------------------------------------------------------

       ! form drag
       call MPAS_pool_get_package(block % packages, "pkgColumnFormDragAc

       if (.not. pkgColumnFormDragActive) then

          call MPAS_pool_get_subpool(block % structs, "drag", drag)

          call MPAS_pool_get_field(drag, "oceanDragCoefficientSkin", oce
          call MPAS_pool_get_field(drag, "oceanDragCoefficientFloe", oce
          call MPAS_pool_get_field(drag, "oceanDragCoefficientKeel", oce
          call MPAS_pool_get_field(drag, "airDragCoefficientSkin", airDr
          call MPAS_pool_get_field(drag, "airDragCoefficientFloe", airDr
          call MPAS_pool_get_field(drag, "airDragCoefficientPond", airDr
          call MPAS_pool_get_field(drag, "airDragCoefficientRidge", airD
          call MPAS_pool_get_field(drag, "dragFreeboard", dragFreeboard)
          call MPAS_pool_get_field(drag, "dragIceSnowDraft", dragIceSnow
          call MPAS_pool_get_field(drag, "dragRidgeHeight", dragRidgeHei
          call MPAS_pool_get_field(drag, "dragRidgeSeparation", dragRidg
          call MPAS_pool_get_field(drag, "dragKeelDepth", dragKeelDepth)
          call MPAS_pool_get_field(drag, "dragKeelSeparation", dragKeelS
          call MPAS_pool_get_field(drag, "dragFloeLength", dragFloeLengt
          call MPAS_pool_get_field(drag, "dragFloeSeparation", dragFloeS

          oceanDragCoefficientSkin % array     => null()
          oceanDragCoefficientFloe % array     => null()
          oceanDragCoefficientKeel % array     => null()
          airDragCoefficientSkin % array       => null()
          airDragCoefficientFloe % array       => null()
          airDragCoefficientPond % array       => null()
          airDragCoefficientRidge % array      => null()
          dragFreeboard % array                => null()
          dragIceSnowDraft % array             => null()
          dragRidgeHeight % array              => null()
          dragRidgeSeparation % array          => null()
          dragKeelDepth % array                => null()
          dragKeelSeparation % array           => null()
          dragFloeLength % array               => null()
          dragFloeSeparation % array           => null()

       endif

       block => block % next
    end do

  end subroutine finalize_column_non_activated_pointers

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  set_stand_in_tracer_array
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 5th March 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine set_stand_in_tracer_array(block, tracerName)

    type(block_type) :: block

    character(len=*), intent(in) :: &
         tracerName

    type(MPAS_pool_type), pointer :: &
         tracers

    type(field3DReal), pointer :: &
         tracerArray, &
         iceAreaCategory

    call MPAS_pool_get_subpool(block % structs, "tracers", tracers)

    call MPAS_pool_get_field(tracers, trim(tracerName), tracerArray, 1)
    call MPAS_pool_get_field(tracers, "iceAreaCategory", iceAreaCategory

    tracerArray % array => iceAreaCategory % array

  end subroutine set_stand_in_tracer_array

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  finalize_stand_in_tracer_array
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 29th October 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine finalize_stand_in_tracer_array(block, tracerName)

    type(block_type) :: block

    character(len=*), intent(in) :: &
         tracerName

    type(MPAS_pool_type), pointer :: &
         tracers

    type(field3DReal), pointer :: &
         tracerArray, &
         iceAreaCategory

    call MPAS_pool_get_subpool(block % structs, "tracers", tracers)

    call MPAS_pool_get_field(tracers, trim(tracerName), tracerArray, 1)

    tracerArray % array => null()

  end subroutine finalize_stand_in_tracer_array

!-----------------------------------------------------------------------
! other initialization
!-----------------------------------------------------------------------
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_history_variables
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 3rd April 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_history_variables(domain)

    type(domain_type) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         ridging

    real(kind=RKIND), dimension(:,:), pointer :: &
         ratioRidgeThicknessToIce

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "ridging", ridging)
       call MPAS_pool_get_array(ridging, "ratioRidgeThicknessToIce", rat

       ratioRidgeThicknessToIce = 1.0_RKIND

       block => block % next
    end do

  end subroutine init_column_history_variables

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_initial_air_drag_coefficient
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date
!> \details
!>
!
!-----------------------------------------------------------------------

  function seaice_column_initial_air_drag_coefficient() result(airDragCo

    use seaice_constants, only: &
         seaiceVonKarmanConstant, &
         seaiceIceSurfaceRoughness, &
         seaiceStabilityReferenceHeight

    real(kind=RKIND) :: airDragCoefficient

    ! atmo drag for RASM
    airDragCoefficient = (seaiceVonKarmanConstant/log(seaiceStabilityRef
                       * (seaiceVonKarmanConstant/log(seaiceStabilityRef

  end function seaice_column_initial_air_drag_coefficient

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_reinitialize_fluxes
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 31st August 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_column_reinitialize_fluxes(domain)

    type(domain_type) :: domain

    ! atmospheric fluxes
    call seaice_column_reinitialize_atmospheric_fluxes(domain)

    ! oceanic fluxes
    call seaice_column_reinitialize_oceanic_fluxes(domain)

  end subroutine seaice_column_reinitialize_fluxes

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_reinitialize_atmospheric_fluxes
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 31st August 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_column_reinitialize_atmospheric_fluxes(domain)

    type(domain_type) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         velocitySolverPool, &
         atmosFluxesPool, &
         shortwavePool, &
         atmosCouplingPool

    real(kind=RKIND), dimension(:), pointer :: &
         airStressCellU, &
         airStressCellV, &
         sensibleHeatFlux, &
         latentHeatFlux, &
         evaporativeWaterFlux, &
         longwaveUp, &
         absorbedShortwaveFlux, &
         atmosReferenceTemperature2m, &
         atmosReferenceHumidity2m, &
         atmosReferenceSpeed10m

    logical, pointer :: &
         config_use_column_package

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "velocity_solver", ve
       call MPAS_pool_get_subpool(block % structs, "atmos_coupling", atm

       call MPAS_pool_get_array(velocitySolverPool, "airStressCellU", ai
       call MPAS_pool_get_array(velocitySolverPool, "airStressCellV", ai

       call MPAS_pool_get_array(atmosCouplingPool, "atmosReferenceTemper
       call MPAS_pool_get_array(atmosCouplingPool, "atmosReferenceHumidi
       call MPAS_pool_get_array(atmosCouplingPool, "atmosReferenceSpeed1

       airStressCellU(:)              = 0.0_RKIND
       airStressCellV(:)              = 0.0_RKIND

       atmosReferenceTemperature2m(:) = 0.0_RKIND
       atmosReferenceHumidity2m(:)    = 0.0_RKIND
       atmosReferenceSpeed10m(:)      = 0.0_RKIND

       call MPAS_pool_get_config(block % configs, "config_use_column_pac

       if (config_use_column_package) then

          call MPAS_pool_get_subpool(block % structs, "atmos_fluxes", at
          call MPAS_pool_get_subpool(block % structs, "shortwave", short

          call MPAS_pool_get_array(atmosFluxesPool, "sensibleHeatFlux", 
          call MPAS_pool_get_array(atmosFluxesPool, "latentHeatFlux", la
          call MPAS_pool_get_array(atmosFluxesPool, "evaporativeWaterFlu
          call MPAS_pool_get_array(atmosFluxesPool, "longwaveUp", longwa

          call MPAS_pool_get_array(shortwavePool, "absorbedShortwaveFlux

          absorbedShortwaveFlux(:) = 0.0_RKIND

          sensibleHeatFlux(:)      = 0.0_RKIND
          latentHeatFlux(:)        = 0.0_RKIND
          evaporativeWaterFlux(:)  = 0.0_RKIND
          longwaveUp(:)            = 0.0_RKIND

       endif ! config_use_column_package

       block => block % next
    end do

  end subroutine seaice_column_reinitialize_atmospheric_fluxes

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_reinitialize_oceanic_fluxes
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 31st August 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_column_reinitialize_oceanic_fluxes(domain)

    type(domain_type) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         oceanFluxesPool

    real(kind=RKIND), dimension(:), pointer :: &
         oceanFreshWaterFlux, &
         oceanSaltFlux, &
         oceanHeatFlux, &
         oceanShortwaveFlux

    logical, pointer :: &
         config_use_column_package

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_config(block % configs, "config_use_column_pac

       if (config_use_column_package) then

          call MPAS_pool_get_subpool(block % structs, "ocean_fluxes", oc

          call MPAS_pool_get_array(oceanFluxesPool, "oceanFreshWaterFlux
          call MPAS_pool_get_array(oceanFluxesPool, "oceanSaltFlux", oce
          call MPAS_pool_get_array(oceanFluxesPool, "oceanHeatFlux", oce
          call MPAS_pool_get_array(oceanFluxesPool, "oceanShortwaveFlux"

          oceanFreshWaterFlux(:) = 0.0_RKIND
          oceanSaltFlux(:)       = 0.0_RKIND
          oceanHeatFlux(:)       = 0.0_RKIND
          oceanShortwaveFlux(:)  = 0.0_RKIND

       endif ! config_use_column_package

       block => block % next
    end do

  end subroutine seaice_column_reinitialize_oceanic_fluxes

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_tracer_object_bio_tracer_number
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 14 September 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_tracer_object_for_biogeochemistry(domain, trace

    use ice_colpkg, only: colpkg_init_zbgc

    type(domain_type), intent(in) :: &
         domain

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    logical, pointer :: &
         config_use_brine, &
         config_use_vertical_zsalinity, &
         config_use_vertical_biochemistry, &
         config_use_vertical_tracers, &
         config_use_skeletal_biochemistry, &
         config_use_shortwave_bioabsorption, &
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

    real(kind=RKIND), pointer :: &
         config_new_ice_fraction_biotracer, &
         config_fraction_biotracer_in_frazil, &
         config_ratio_Si_to_N_diatoms, &
         config_ratio_Si_to_N_small_plankton, &
         config_ratio_Si_to_N_phaeocystis, &
         config_ratio_S_to_N_diatoms, &
         config_ratio_S_to_N_small_plankton, &
         config_ratio_S_to_N_phaeocystis, &
         config_ratio_Fe_to_C_diatoms, &
         config_ratio_Fe_to_C_small_plankton, &
         config_ratio_Fe_to_C_phaeocystis, &
         config_ratio_Fe_to_N_diatoms, &
         config_ratio_Fe_to_N_small_plankton, &
         config_ratio_Fe_to_N_phaeocystis, &
         config_ratio_Fe_to_DON, &
         config_ratio_Fe_to_DOC_saccharids, &
         config_ratio_Fe_to_DOC_lipids, &
         config_chla_absorptivity_of_diatoms, &
         config_chla_absorptivity_of_small_plankton, &
         config_chla_absorptivity_of_phaeocystis, &
         config_light_attenuation_diatoms, &
         config_light_attenuation_small_plankton, &
         config_light_attenuation_phaeocystis, &
         config_light_inhibition_diatoms, &
         config_light_inhibition_small_plankton, &
         config_light_inhibition_phaeocystis, &
         config_maximum_growth_rate_diatoms, &
         config_maximum_growth_rate_small_plankton, &
         config_maximum_growth_rate_phaeocystis, &
         config_temperature_growth_diatoms, &
         config_temperature_growth_small_plankton, &
         config_temperature_growth_phaeocystis, &
         config_grazed_fraction_diatoms, &
         config_grazed_fraction_small_plankton, &
         config_grazed_fraction_phaeocystis, &
         config_mortality_diatoms, &
         config_mortality_small_plankton, &
         config_mortality_phaeocystis, &
         config_temperature_mortality_diatoms, &
         config_temperature_mortality_small_plankton, &
         config_temperature_mortality_phaeocystis, &
         config_exudation_diatoms, &
         config_exudation_small_plankton, &
         config_exudation_phaeocystis, &
         config_nitrate_saturation_diatoms, &
         config_nitrate_saturation_small_plankton, &
         config_nitrate_saturation_phaeocystis, &
         config_ammonium_saturation_diatoms, &
         config_ammonium_saturation_small_plankton, &
         config_ammonium_saturation_phaeocystis, &
         config_silicate_saturation_diatoms, &
         config_silicate_saturation_small_plankton, &
         config_silicate_saturation_phaeocystis, &
         config_iron_saturation_diatoms, &
         config_iron_saturation_small_plankton, &
         config_iron_saturation_phaeocystis, &
         config_fraction_spilled_to_DON, &
         config_degredation_of_DON, &
         config_fraction_DON_ammonium, &
         config_fraction_loss_to_saccharids, &
         config_fraction_loss_to_lipids, &
         config_fraction_exudation_to_saccharids, &
         config_fraction_exudation_to_lipids, &
         config_remineralization_saccharids, &
         config_remineralization_lipids, &
         config_mobility_type_diatoms, &
         config_mobility_type_small_plankton, &
         config_mobility_type_phaeocystis, &
         config_mobility_type_saccharids, &
         config_mobility_type_lipids, &
         config_mobility_type_proteins, &
         config_mobility_type_dissolved_iron, &
         config_mobility_type_particulate_iron, &
         config_mobility_type_black_carbon1, &
         config_mobility_type_black_carbon2, &
         config_mobility_type_dust1, &
         config_mobility_type_dust2, &
         config_mobility_type_dust3, &
         config_mobility_type_dust4, &
         config_ratio_C_to_N_diatoms, &
         config_ratio_C_to_N_small_plankton, &
         config_ratio_C_to_N_phaeocystis, &
         config_ratio_chla_to_N_diatoms, &
         config_ratio_chla_to_N_small_plankton, &
         config_ratio_chla_to_N_phaeocystis, &
         config_scales_absorption_diatoms, &
         config_scales_absorption_small_plankton, &
         config_scales_absorption_phaeocystis, &
         config_ratio_C_to_N_proteins, &
         config_mobility_type_nitrate, &
         config_mobility_type_ammonium, &
         config_mobility_type_DMSPp, &
         config_mobility_type_DMSPd, &
         config_mobility_type_silicate, &
         config_mobility_type_humics, &
         config_rapid_mobile_to_stationary_time, &
         config_long_mobile_to_stationary_time

    integer, pointer :: &
         ONE, &
         nIceLayers, &
         nSnowLayers, &
         nBioLayers, &
         nAlgae, &
         nDOC, &
         nDIC, &
         nDON, &
         nParticulateIron, &
         nDissolvedIron, &
         nzAerosols, &
         maxAerosolType, &
         maxAlgaeType, &
         maxDOCType, &
         maxDICType, &
         maxDONType, &
         maxIronType

    logical :: &
         use_nitrogen

    integer :: &
         nTracers_temp, &
         iAerosols

    ! save tracer array size
    nTracers_temp = tracerObject % nTracers
    tracerObject % nTracers = tracerObject % nTracersNotBio

    call MPAS_pool_get_config(domain % configs, "config_use_brine", conf
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_zsa
    call MPAS_pool_get_config(domain % configs, "config_use_shortwave_bi
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_tra
    call MPAS_pool_get_config(domain % configs, "config_use_skeletal_bio
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_bio
    call MPAS_pool_get_config(domain % configs, "config_use_nitrate", co
    call MPAS_pool_get_config(domain % configs, "config_use_carbon", con
    call MPAS_pool_get_config(domain % configs, "config_use_chlorophyll"
    call MPAS_pool_get_config(domain % configs, "config_use_ammonium", c
    call MPAS_pool_get_config(domain % configs, "config_use_silicate", c
    call MPAS_pool_get_config(domain % configs, "config_use_DMS", config
    call MPAS_pool_get_config(domain % configs, "config_use_nonreactive"
    call MPAS_pool_get_config(domain % configs, "config_use_humics", con
    call MPAS_pool_get_config(domain % configs, "config_use_DON", config
    call MPAS_pool_get_config(domain % configs, "config_use_iron", confi
    call MPAS_pool_get_config(domain % configs, "config_use_zaerosols", 
    call MPAS_pool_get_config(domain % configs, "config_new_ice_fraction
    call MPAS_pool_get_config(domain % configs, "config_fraction_biotrac
    call MPAS_pool_get_config(domain % configs, "config_ratio_Si_to_N_di
    call MPAS_pool_get_config(domain % configs, "config_ratio_Si_to_N_sm
    call MPAS_pool_get_config(domain % configs, "config_ratio_Si_to_N_ph
    call MPAS_pool_get_config(domain % configs, "config_ratio_S_to_N_dia
    call MPAS_pool_get_config(domain % configs, "config_ratio_S_to_N_sma
    call MPAS_pool_get_config(domain % configs, "config_ratio_S_to_N_pha
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_C_di
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_C_sm
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_C_ph
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_N_di
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_N_sm
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_N_ph
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_DON"
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_DOC_
    call MPAS_pool_get_config(domain % configs, "config_ratio_Fe_to_DOC_
    call MPAS_pool_get_config(domain % configs, "config_rapid_mobile_to_
    call MPAS_pool_get_config(domain % configs, "config_long_mobile_to_s
    call MPAS_pool_get_config(domain % configs, "config_chla_absorptivit
    call MPAS_pool_get_config(domain % configs, "config_chla_absorptivit
                                                 config_chla_absorptivit
    call MPAS_pool_get_config(domain % configs, "config_chla_absorptivit
    call MPAS_pool_get_config(domain % configs, "config_light_attenuatio
    call MPAS_pool_get_config(domain % configs, "config_light_attenuatio
    call MPAS_pool_get_config(domain % configs, "config_light_attenuatio
    call MPAS_pool_get_config(domain % configs, "config_light_inhibition
    call MPAS_pool_get_config(domain % configs, "config_light_inhibition
    call MPAS_pool_get_config(domain % configs, "config_light_inhibition
    call MPAS_pool_get_config(domain % configs, "config_maximum_growth_r
    call MPAS_pool_get_config(domain % configs, "config_maximum_growth_r
                                                 config_maximum_growth_r
    call MPAS_pool_get_config(domain % configs, "config_maximum_growth_r
    call MPAS_pool_get_config(domain % configs, "config_temperature_grow
    call MPAS_pool_get_config(domain % configs, "config_temperature_grow
                                                 config_temperature_grow
    call MPAS_pool_get_config(domain % configs, "config_temperature_grow
    call MPAS_pool_get_config(domain % configs, "config_grazed_fraction_
    call MPAS_pool_get_config(domain % configs, "config_grazed_fraction_
    call MPAS_pool_get_config(domain % configs, "config_grazed_fraction_
    call MPAS_pool_get_config(domain % configs, "config_mortality_diatom
    call MPAS_pool_get_config(domain % configs, "config_mortality_small_
    call MPAS_pool_get_config(domain % configs, "config_mortality_phaeoc
    call MPAS_pool_get_config(domain % configs, "config_temperature_mort
    call MPAS_pool_get_config(domain % configs, "config_temperature_mort
                                                 config_temperature_mort
    call MPAS_pool_get_config(domain % configs, "config_temperature_mort
                                                 config_temperature_mort
    call MPAS_pool_get_config(domain % configs, "config_exudation_diatom
    call MPAS_pool_get_config(domain % configs, "config_exudation_small_
    call MPAS_pool_get_config(domain % configs, "config_exudation_phaeoc
    call MPAS_pool_get_config(domain % configs, "config_nitrate_saturati
    call MPAS_pool_get_config(domain % configs, "config_nitrate_saturati
                                                 config_nitrate_saturati
    call MPAS_pool_get_config(domain % configs, "config_nitrate_saturati
    call MPAS_pool_get_config(domain % configs, "config_ammonium_saturat
    call MPAS_pool_get_config(domain % configs, "config_ammonium_saturat
                                                 config_ammonium_saturat
    call MPAS_pool_get_config(domain % configs, "config_ammonium_saturat
    call MPAS_pool_get_config(domain % configs, "config_silicate_saturat
    call MPAS_pool_get_config(domain % configs, "config_silicate_saturat
                                                 config_silicate_saturat
    call MPAS_pool_get_config(domain % configs, "config_silicate_saturat
    call MPAS_pool_get_config(domain % configs, "config_iron_saturation_
    call MPAS_pool_get_config(domain % configs, "config_iron_saturation_
    call MPAS_pool_get_config(domain % configs, "config_iron_saturation_
    call MPAS_pool_get_config(domain % configs, "config_fraction_spilled
    call MPAS_pool_get_config(domain % configs, "config_degredation_of_D
    call MPAS_pool_get_config(domain % configs, "config_fraction_DON_amm
    call MPAS_pool_get_config(domain % configs, "config_fraction_loss_to
    call MPAS_pool_get_config(domain % configs, "config_fraction_loss_to
    call MPAS_pool_get_config(domain % configs, "config_fraction_exudati
    call MPAS_pool_get_config(domain % configs, "config_fraction_exudati
    call MPAS_pool_get_config(domain % configs, "config_remineralization
    call MPAS_pool_get_config(domain % configs, "config_remineralization
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_di
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_sm
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_ph
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_ni
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_am
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_si
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_DM
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_DM
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_hu
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_sa
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_li
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_pr
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_di
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_pa
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_bl
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_bl
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_du
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_du
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_du
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_du
    call MPAS_pool_get_config(domain % configs, "config_ratio_C_to_N_dia
    call MPAS_pool_get_config(domain % configs, "config_ratio_C_to_N_sma
    call MPAS_pool_get_config(domain % configs, "config_ratio_C_to_N_pha
    call MPAS_pool_get_config(domain % configs, "config_ratio_chla_to_N_
    call MPAS_pool_get_config(domain % configs, "config_ratio_chla_to_N_
    call MPAS_pool_get_config(domain % configs, "config_ratio_chla_to_N_
    call MPAS_pool_get_config(domain % configs, "config_scales_absorptio
    call MPAS_pool_get_config(domain % configs, "config_scales_absorptio
    call MPAS_pool_get_config(domain % configs, "config_scales_absorptio
    call MPAS_pool_get_config(domain % configs, "config_ratio_C_to_N_pro

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "ONE",
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nIceL
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nSnow
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nBioL
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nAlga
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nDOC"
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nDIC"
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nDON"
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nPart
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nDiss
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nzAer
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxAe
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxAl
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxDO
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxDI
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxDO
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxIr

    use_nitrogen = .false.
    if (config_use_skeletal_biochemistry .or. config_use_vertical_bioche
        use_nitrogen = .true.

    allocate(tracerObject % index_verticalAerosolsConc(maxAerosolType))
    allocate(tracerObject % index_verticalAerosolsConcLayer(maxAerosolTy
    allocate(tracerObject % index_verticalAerosolsConcShortwave(maxAeros
    tracerObject % nzAerosolsIndex = nzAerosols

    allocate(tracerObject % index_algaeConc(maxAlgaeType))
    allocate(tracerObject % index_algaeConcLayer(maxAlgaeType))
    tracerObject % nAlgaeIndex = nAlgae

    allocate(tracerObject % index_algalCarbon(maxAlgaeType))
    allocate(tracerObject % index_algalCarbonLayer(maxAlgaeType))
    tracerObject % nAlgalCarbonIndex = nAlgae

    allocate(tracerObject % index_DOCConc(maxDOCType))
    allocate(tracerObject % index_DOCConcLayer(maxDOCType))
    tracerObject % nDOCIndex = nDOC

    allocate(tracerObject % index_DICConc(maxDICType))
    allocate(tracerObject % index_DICConcLayer(maxDICType))
    tracerObject % nDICIndex = nDIC

    allocate(tracerObject % index_algalChlorophyll(maxAlgaeType))
    allocate(tracerObject % index_algalChlorophyllLayer(maxAlgaeType))
    tracerObject % nAlgalChlorophyllIndex = nAlgae

    allocate(tracerObject % index_DONConc(maxDONType))
    allocate(tracerObject % index_DONConcLayer(maxDONType))
    tracerObject % nDONIndex = nDON

    allocate(tracerObject % index_particulateIronConc(maxIronType))
    allocate(tracerObject % index_particulateIronConcLayer(maxIronType))
    tracerObject % nParticulateIronIndex = nParticulateIron

    allocate(tracerObject % index_dissolvedIronConc(maxIronType))
    allocate(tracerObject % index_dissolvedIronConcLayer(maxIronType))
    tracerObject % nDissolvedIronIndex = nDissolvedIron

    call colpkg_init_zbgc(&
         nBioLayers, &
         nIceLayers, &
         nSnowLayers, &
         nAlgae, &
         nzAerosols, &
         nDOC, &
         nDIC, &
         nDON, &
         nDissolvedIron, &
         nParticulateIron, &
         tracerObject % firstAncestorMask, &
         tracerObject % parentIndex, &
         tracerObject % ancestorNumber, &
         tracerObject % ancestorIndices, &
         tracerObject % nBioTracersShortwave, &
         config_use_brine, &
         tracerObject % index_brineFraction,&
         tracerObject % nTracers, &
         tracerObject % nBioTracers, &
         tracerObject % index_nitrateConc, &
         tracerObject % index_ammoniumConc, &
         tracerObject % index_silicateConc, &
         tracerObject % index_DMSConc, &
         tracerObject % index_nonreactiveConc, &
         tracerObject % index_verticalSalinity, &
         tracerObject % index_algaeConc, &
         tracerObject % index_algalCarbon, &
         tracerObject % index_algalChlorophyll, &
         tracerObject % index_DOCConc, &
         tracerObject % index_DONConc, &
         tracerObject % index_DICConc, &
         tracerObject % index_verticalAerosolsConc, &
         tracerObject % index_DMSPpConc, &
         tracerObject % index_DMSPdConc, &
         tracerObject % index_dissolvedIronConc, &
         tracerObject % index_particulateIronConc, &
         tracerObject % index_mobileFraction, &
         config_use_nitrate, &
         config_use_ammonium, &
         config_use_silicate, &
         config_use_DMS, &
         config_use_nonreactive, &
         config_use_vertical_zsalinity, &
         use_nitrogen, &
         config_use_carbon, &
         config_use_chlorophyll, &
         config_use_DON, &
         config_use_iron,&
         config_use_zaerosols, &
         tracerObject % index_verticalAerosolsConcShortwave, &
         tracerObject % index_chlorophyllShortwave, &
         tracerObject % index_algaeConcLayer, &
         tracerObject % index_nitrateConcLayer, &
         tracerObject % index_ammoniumConcLayer, &
         tracerObject % index_silicateConcLayer, &
         tracerObject % index_DMSConcLayer, &
         tracerObject % index_DMSPpConcLayer, &
         tracerObject % index_DMSPdConcLayer, &
         tracerObject % index_algalCarbonLayer, &
         tracerObject % index_algalChlorophyllLayer, &
         tracerObject % index_DICConcLayer, &
         tracerObject % index_DOCConcLayer, &
         tracerObject % index_nonreactiveConcLayer, &
         tracerObject % index_DONConcLayer, &
         tracerObject % index_dissolvedIronConcLayer, &
         tracerObject % index_particulateIronConcLayer, &
         tracerObject % index_verticalAerosolsConcLayer, &
         tracerObject % index_humicsConc, &
         tracerObject % index_humicsConcLayer, &
         config_use_humics, &
         config_use_vertical_zsalinity, &
         config_use_skeletal_biochemistry, &
         config_use_vertical_tracers, &
         config_use_shortwave_bioabsorption, &
         config_use_vertical_biochemistry, &
         config_fraction_biotracer_in_frazil, &
         config_new_ice_fraction_biotracer, &
         tracerObject % index_LayerIndexToDataArray, &
         tracerObject % index_LayerIndexToBioIndex, &
         tracerObject % nTracersNotBio, &
         maxAlgaeType, &
         maxDOCType, &
         maxDICType, &
         maxDONType, &
         maxIronType, &
         config_ratio_Si_to_N_diatoms, &
         config_ratio_Si_to_N_small_plankton, &
         config_ratio_Si_to_N_phaeocystis, &
         config_ratio_S_to_N_diatoms, &
         config_ratio_S_to_N_small_plankton, &
         config_ratio_S_to_N_phaeocystis, &
         config_ratio_Fe_to_C_diatoms, &
         config_ratio_Fe_to_C_small_plankton, &
         config_ratio_Fe_to_C_phaeocystis, &
         config_ratio_Fe_to_N_diatoms, &
         config_ratio_Fe_to_N_small_plankton, &
         config_ratio_Fe_to_N_phaeocystis, &
         config_ratio_Fe_to_DON, &
         config_ratio_Fe_to_DOC_saccharids, &
         config_ratio_Fe_to_DOC_lipids, &
         config_chla_absorptivity_of_diatoms, &
         config_chla_absorptivity_of_small_plankton, &
         config_chla_absorptivity_of_phaeocystis, &
         config_light_attenuation_diatoms, &
         config_light_attenuation_small_plankton, &
         config_light_attenuation_phaeocystis, &
         config_light_inhibition_diatoms, &
         config_light_inhibition_small_plankton, &
         config_light_inhibition_phaeocystis, &
         config_maximum_growth_rate_diatoms, &
         config_maximum_growth_rate_small_plankton, &
         config_maximum_growth_rate_phaeocystis, &
         config_temperature_growth_diatoms, &
         config_temperature_growth_small_plankton, &
         config_temperature_growth_phaeocystis, &
         config_grazed_fraction_diatoms, &
         config_grazed_fraction_small_plankton, &
         config_grazed_fraction_phaeocystis, &
         config_mortality_diatoms, &
         config_mortality_small_plankton, &
         config_mortality_phaeocystis, &
         config_temperature_mortality_diatoms, &
         config_temperature_mortality_small_plankton, &
         config_temperature_mortality_phaeocystis, &
         config_exudation_diatoms, &
         config_exudation_small_plankton, &
         config_exudation_phaeocystis, &
         config_nitrate_saturation_diatoms, &
         config_nitrate_saturation_small_plankton, &
         config_nitrate_saturation_phaeocystis, &
         config_ammonium_saturation_diatoms, &
         config_ammonium_saturation_small_plankton, &
         config_ammonium_saturation_phaeocystis, &
         config_silicate_saturation_diatoms, &
         config_silicate_saturation_small_plankton, &
         config_silicate_saturation_phaeocystis, &
         config_iron_saturation_diatoms, &
         config_iron_saturation_small_plankton, &
         config_iron_saturation_phaeocystis, &
         config_fraction_spilled_to_DON, &
         config_degredation_of_DON, &
         config_fraction_DON_ammonium, &
         config_fraction_loss_to_saccharids, &
         config_fraction_loss_to_lipids, &
         config_fraction_exudation_to_saccharids, &
         config_fraction_exudation_to_lipids, &
         config_remineralization_saccharids, &
         config_remineralization_lipids, &
         config_mobility_type_diatoms, &
         config_mobility_type_small_plankton, &
         config_mobility_type_phaeocystis, &
         config_mobility_type_saccharids, &
         config_mobility_type_lipids, &
         config_mobility_type_proteins, &
         config_mobility_type_dissolved_iron, &
         config_mobility_type_particulate_iron, &
         config_mobility_type_black_carbon1, &
         config_mobility_type_black_carbon2, &
         config_mobility_type_dust1, &
         config_mobility_type_dust2, &
         config_mobility_type_dust3, &
         config_mobility_type_dust4, &
         config_ratio_C_to_N_diatoms, &
         config_ratio_C_to_N_small_plankton, &
         config_ratio_C_to_N_phaeocystis, &
         config_ratio_chla_to_N_diatoms, &
         config_ratio_chla_to_N_small_plankton, &
         config_ratio_chla_to_N_phaeocystis, &
         config_scales_absorption_diatoms, &
         config_scales_absorption_small_plankton, &
         config_scales_absorption_phaeocystis, &
         config_ratio_C_to_N_proteins, &
         config_mobility_type_nitrate, &
         config_mobility_type_ammonium, &
         config_mobility_type_DMSPp, &
         config_mobility_type_DMSPd, &
         config_mobility_type_silicate, &
         config_mobility_type_humics, &
         config_rapid_mobile_to_stationary_time, &
         config_long_mobile_to_stationary_time)

    ! check calculated tracer array size
    if (nTracers_temp /= tracerObject % nTracers) then
       call mpas_log_write(&
            "init_column_tracer_object_for_biogeochemistry: nTracers_tem
            messageType=MPAS_LOG_CRIT, intArgs=(/nTracers_temp, tracerOb
    endif

  end subroutine init_column_tracer_object_for_biogeochemistry

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_biogeochemistry
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 17th September 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_biogeochemistry_profiles(domain, tracerObject)

    use ice_colpkg, only: &
         colpkg_init_bgc, &
         colpkg_init_hbrine, &
         colpkg_init_zsalinity

    type(domain_type), intent(inout) :: domain

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    type(block_type), pointer :: &
         block

    type(MPAS_pool_type), pointer :: &
         biogeochemistry, &
         ocean_coupling, &
         tracers

    logical, pointer :: &
         config_use_brine, &
         config_use_vertical_zsalinity, &
         config_use_vertical_tracers, &
         config_use_skeletal_biochemistry, &
         config_do_restart_zsalinity, &
         config_do_restart_bgc, &
         config_do_restart_hbrine

    real(kind=RKIND), pointer :: &
         config_dt, &
         config_snow_porosity_at_ice_surface

    real(kind=RKIND), dimension(:), pointer :: &
         oceanNitrateConc, &
         oceanSilicateConc, &
         oceanAmmoniumConc, &
         oceanDMSConc, &
         oceanDMSPConc, &
         oceanHumicsConc, &
         seaSurfaceSalinity , &
         verticalGrid, &          ! cgrid
         interfaceBiologyGrid, &  ! igrid
         biologyGrid, &           ! bgrid
         verticalShortwaveGrid, & ! swgrid
         interfaceGrid, &         ! icgrid
         rayleighCriteriaReal

    real(kind=RKIND), dimension(:,:), pointer :: &
         oceanAlgaeConc, &
         oceanDOCConc, &
         oceanDICConc, &
         oceanDONConc, &
         oceanParticulateIronConc, &
         oceanDissolvedIronConc, &
         oceanZAerosolConc, &
         oceanBioConcentrations, &
         totalVerticalBiologyIce, &
         totalVerticalBiologySnow

    integer, dimension(:,:), pointer :: &
         newlyFormedIce

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         bioPorosity, &
         bioDiffusivity, &
         bioTemperature, &
         bioPermeability, &
         bioShortwaveFlux, &
         bioTracerShortwave, &
         iceSalinity, &
         brineFraction

    integer, pointer :: &
         nCellsSolve, &
         nIceLayers, &
         nBioLayers, &
         nBioLayersP1, &
         nBioLayersP2, &
         nCategories, &
         nShortwaveBio, &
         nZBGCTracers, &
         maxAerosolType, &
         maxAlgaeType, &
         maxDOCType, &
         maxDICType, &
         maxDONType, &
         maxIronType

    integer :: &
         iCell

    logical :: &
         abortFlag, &
         rayleighCriteria, &
         setGetPhysicsTracers, &
         setGetBGCTracers

    character(len=strKIND) :: &
         abortMessage

    call MPAS_pool_get_config(domain % configs, "config_use_brine", conf
    call MPAS_pool_get_config(domain % configs, "config_do_restart_zsali
    call MPAS_pool_get_config(domain % configs, "config_do_restart_bgc",
    call MPAS_pool_get_config(domain % configs, "config_do_restart_hbrin
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_zsa
    call MPAS_pool_get_config(domain % configs, "config_use_skeletal_bio
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_tra
    call MPAS_pool_get_config(domain % configs, "config_dt", config_dt)
    call MPAS_pool_get_config(domain % configs, "config_snow_porosity_at

    abortFlag = .false.

    setGetPhysicsTracers = .false.
    setGetBGCTracers     = .true.

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "biogeochemistry", bi

       call MPAS_pool_get_array(biogeochemistry, "bioPorosity", bioPoros
       call MPAS_pool_get_array(biogeochemistry, "bioDiffusivity", bioDi
       call MPAS_pool_get_array(biogeochemistry, "bioTemperature", bioTe
       call MPAS_pool_get_array(biogeochemistry, "bioPermeability", bioP
       call MPAS_pool_get_array(biogeochemistry, "bioShortwaveFlux", bio
       call MPAS_pool_get_array(biogeochemistry, "oceanBioConcentrations
       call MPAS_pool_get_array(biogeochemistry, "totalVerticalBiologyIc
       call MPAS_pool_get_array(biogeochemistry, "totalVerticalBiologySn
       call MPAS_pool_get_array(biogeochemistry, "bioTracerShortwave", b
       call MPAS_pool_get_array(biogeochemistry, "interfaceBiologyGrid",
       call MPAS_pool_get_array(biogeochemistry, "interfaceGrid", interf
       call MPAS_pool_get_array(biogeochemistry, "rayleighCriteriaReal",
       call MPAS_pool_get_array(biogeochemistry, "verticalGrid", vertica
       call MPAS_pool_get_array(biogeochemistry, "biologyGrid", biologyG
       call MPAS_pool_get_array(biogeochemistry, "verticalShortwaveGrid"
       call MPAS_pool_get_array(biogeochemistry, "oceanAlgaeConc", ocean
       call MPAS_pool_get_array(biogeochemistry, "oceanDOCConc", oceanDO
       call MPAS_pool_get_array(biogeochemistry, "oceanDICConc", oceanDI
       call MPAS_pool_get_array(biogeochemistry, "oceanDONConc", oceanDO
       call MPAS_pool_get_array(biogeochemistry, "oceanParticulateIronCo
       call MPAS_pool_get_array(biogeochemistry, "oceanDissolvedIronConc
       call MPAS_pool_get_array(biogeochemistry, "oceanNitrateConc", oce
       call MPAS_pool_get_array(biogeochemistry, "oceanSilicateConc", oc
       call MPAS_pool_get_array(biogeochemistry, "oceanAmmoniumConc", oc
       call MPAS_pool_get_array(biogeochemistry, "oceanDMSConc", oceanDM
       call MPAS_pool_get_array(biogeochemistry, "oceanDMSPConc", oceanD
       call MPAS_pool_get_array(biogeochemistry, "oceanHumicsConc", ocea
       call MPAS_pool_get_array(biogeochemistry, "oceanZAerosolConc", oc
       call MPAS_pool_get_array(biogeochemistry, "newlyFormedIce", newly

       call MPAS_pool_get_subpool(block % structs, "ocean_coupling", oce
       call MPAS_pool_get_array(ocean_coupling, "seaSurfaceSalinity", se

       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_array(tracers, "iceSalinity", iceSalinity, 1)
       call MPAS_pool_get_array(tracers, "brineFraction", brineFraction,

       call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve", n
       call MPAS_pool_get_dimension(block % dimensions, "nCategories", n
       call MPAS_pool_get_dimension(block % dimensions, "nIceLayers", nI
       call MPAS_pool_get_dimension(block % dimensions, "nBioLayers", nB
       call MPAS_pool_get_dimension(block % dimensions, "nBioLayersP1", 
       call MPAS_pool_get_dimension(block % dimensions, "nBioLayersP2", 
       call MPAS_pool_get_dimension(block % dimensions, "nShortwaveBio",
       call MPAS_pool_get_dimension(block % dimensions, "nZBGCTracers", 
       call MPAS_pool_get_dimension(block % dimensions, "maxAerosolType"
       call MPAS_pool_get_dimension(block % dimensions, "maxAlgaeType", 
       call MPAS_pool_get_dimension(block % dimensions, "maxDOCType", ma
       call MPAS_pool_get_dimension(block % dimensions, "maxDICType", ma
       call MPAS_pool_get_dimension(block % dimensions, "maxDONType", ma
       call MPAS_pool_get_dimension(block % dimensions, "maxIronType", m

       call colpkg_init_hbrine(&
            biologyGrid, &
            interfaceBiologyGrid, &
            verticalGrid, &
            interfaceGrid, &
            verticalShortwaveGrid, &
            nBioLayers, &
            nIceLayers, &
            config_snow_porosity_at_ice_surface)

       do iCell = 1, nCellsSolve

          if (.not. config_do_restart_hbrine) then
             ! initialize newly formed ice
             newlyFormedIce(:,iCell) = 1

             ! initialize brine fraction
             brineFraction(:,:,iCell) = 1.0_RKIND
          endif

          ! set the category tracer array
          call set_cice_tracer_array_category(block, tracerObject, iCell

          if (config_use_vertical_zsalinity) then
             call colpkg_init_zsalinity(&
                  nBioLayers, &
                  tracerObject % nTracersNotBio, &
                  config_do_restart_zsalinity, &
                  rayleighCriteria, &
                  rayleighCriteriaReal(iCell), &
                  tracerObject % tracerArrayCategory(tracerObject % nTra
                  tracerObject % index_verticalSalinity, &
                  nCategories, &
                  seaSurfaceSalinity(iCell))
          endif

          if (config_use_vertical_tracers .or. config_use_skeletal_bioch
             call colpkg_init_bgc(&
                  config_dt, &
                  nCategories, &
                  nBioLayers, &
                  nIceLayers, &
                  tracerObject % nTracersNotBio, &
                  verticalGrid, &
                  interfaceBiologyGrid, &
                  config_do_restart_bgc, &
                  tracerObject % nTracers, &
                  tracerObject % nBiotracers, &
                  iceSalinity(:,:,iCell), &
                  tracerObject % tracerArrayCategory(tracerObject % nTra
                  seaSurfaceSalinity(iCell), &
                  oceanNitrateConc(iCell), &
                  oceanAmmoniumConc(iCell), &
                  oceanSilicateConc(iCell), &
                  oceanDMSPConc(iCell), &
                  oceanDMSConc(iCell), &
                  oceanAlgaeConc(:,iCell), &
                  oceanDOCConc(:,iCell), &
                  oceanDONConc(:,iCell), &
                  oceanDICConc(:,iCell), &
                  oceanDissolvedIronConc(:,iCell), &
                  oceanParticulateIronConc(:,iCell), &
                  oceanZAerosolConc(:,iCell), &
                  oceanHumicsConc(iCell), &
                  oceanBioConcentrations(:,iCell), &
                  maxAlgaeType, &
                  maxDOCType, &
                  maxDICType, &
                  maxDONType, &
                  maxIronType, &
                  nZBGCTracers, &
                  maxAerosolType, &
                  abortFlag, &
                  abortMessage)

             if (abortFlag) then
                call mpas_log_write(&
                     "init_column_biogeochemistry_profiles: colpkg_init_
                     messageType=MPAS_LOG_CRIT)
             endif
          endif ! biogeochemistry

          ! get the category tracer array
          call get_cice_tracer_array_category(block, tracerObject, iCell

       enddo ! iCell

       block => block % next
    end do

  end subroutine init_column_biogeochemistry_profiles

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_reinitialize_diagnostics_thermodynamics
!
!> \brief Reinitialize thermodynamics diagnostics
!> \author Adrian K. Turner, LANL
!> \date 27th September 2015
!> \details
!>  Reinitialize thermodynamics diagnostics
!
!-----------------------------------------------------------------------

  subroutine seaice_column_reinitialize_diagnostics_thermodynamics(domai

    use seaice_constants, only: &
         seaiceIceOceanDragCoefficient

    type(domain_type) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         atmosFluxesPool, &
         meltGrowthRatesPool, &
         diagnosticsPool, &
         tracersAggregatePool, &
         pondsPool, &
         shortwavePool, &
         dragPool

    ! atmospheric fluxes
    real(kind=RKIND), dimension(:), pointer :: &
         surfaceHeatFlux, &
         surfaceConductiveFlux

    real(kind=RKIND), dimension(:,:), pointer :: &
         surfaceHeatFluxCategory, &
         surfaceConductiveFluxCategory, &
         latentHeatFluxCategory, &
         sensibleHeatFluxCategory

    ! melt growth rates
    real(kind=RKIND), dimension(:), pointer :: &
         congelation, &
         frazilFormation, &
         snowiceFormation, &
         snowThicknessChange, &
         surfaceIceMelt, &
         snowMelt, &
         basalIceMelt, &
         lateralIceMelt

    ! diagnostic tendencies
    real(kind=RKIND), dimension(:), pointer :: &
         iceAreaTendencyThermodynamics, &
         iceVolumeTendencyThermodynamics, &
         iceAgeTendencyThermodynamics, &
         iceAreaCell, &
         iceVolumeCell, &
         iceAgeCell

    ! pond fluxes
    real(kind=RKIND), dimension(:), pointer :: &
         pondFreshWaterFlux

    ! shortwave
    real(kind=RKIND), dimension(:), pointer :: &
         bareIceAlbedoCell, &
         snowAlbedoCell, &
         pondAlbedoCell

    ! drag variables
    real(kind=RKIND), dimension(:), pointer :: &
         airOceanDragCoefficientRatio, &
         oceanDragCoefficient, &
         oceanDragCoefficientSkin, &
         oceanDragCoefficientFloe, &
         oceanDragCoefficientKeel, &
         airDragCoefficient, &
         airDragCoefficientSkin, &
         airDragCoefficientFloe, &
         airDragCoefficientPond, &
         airDragCoefficientRidge, &
         dragFreeboard, &
         dragIceSnowDraft, &
         dragRidgeHeight, &
         dragRidgeSeparation, &
         dragKeelDepth, &
         dragKeelSeparation, &
         dragFloeLength, &
         dragFloeSeparation

    logical, pointer :: &
         config_use_ice_age, &
         config_use_form_drag, &
         config_use_column_package

    call MPAS_pool_get_config(domain % blocklist % configs, "config_use_

    if (config_use_column_package) then

       block => domain % blocklist
       do while (associated(block))

          ! atmospheric fluxes
          call MPAS_pool_get_subpool(block % structs, "atmos_fluxes", at

          call MPAS_pool_get_array(atmosFluxesPool, "surfaceHeatFlux", s
          call MPAS_pool_get_array(atmosFluxesPool, "surfaceConductiveFl
          call MPAS_pool_get_array(atmosFluxesPool, "surfaceHeatFluxCate
          call MPAS_pool_get_array(atmosFluxesPool, "surfaceConductiveFl
          call MPAS_pool_get_array(atmosFluxesPool, "latentHeatFluxCateg
          call MPAS_pool_get_array(atmosFluxesPool, "sensibleHeatFluxCat

          surfaceHeatFlux               = 0.0_RKIND
          surfaceConductiveFlux         = 0.0_RKIND
          surfaceHeatFluxCategory       = 0.0_RKIND
          surfaceConductiveFluxCategory = 0.0_RKIND
          latentHeatFluxCategory        = 0.0_RKIND
          sensibleHeatFluxCategory      = 0.0_RKIND

          ! melt growth rates
          call MPAS_pool_get_subpool(block % structs, "melt_growth_rates

          call MPAS_pool_get_array(meltGrowthRatesPool, "congelation", c
          call MPAS_pool_get_array(meltGrowthRatesPool, "frazilFormation
          call MPAS_pool_get_array(meltGrowthRatesPool, "snowiceFormatio
          call MPAS_pool_get_array(meltGrowthRatesPool, "snowThicknessCh
          call MPAS_pool_get_array(meltGrowthRatesPool, "surfaceIceMelt"
          call MPAS_pool_get_array(meltGrowthRatesPool, "snowMelt", snow
          call MPAS_pool_get_array(meltGrowthRatesPool, "basalIceMelt", 
          call MPAS_pool_get_array(meltGrowthRatesPool, "lateralIceMelt"

          congelation         = 0.0_RKIND
          frazilFormation     = 0.0_RKIND
          snowiceFormation    = 0.0_RKIND
          snowThicknessChange = 0.0_RKIND
          surfaceIceMelt      = 0.0_RKIND
          snowMelt            = 0.0_RKIND
          basalIceMelt        = 0.0_RKIND
          lateralIceMelt      = 0.0_RKIND

          ! tendancies
          call MPAS_pool_get_config(block % configs, "config_use_ice_age

          call MPAS_pool_get_subpool(block % structs, "diagnostics", dia
          call MPAS_pool_get_subpool(block % structs, "tracers_aggregate

          call MPAS_pool_get_array(diagnosticsPool, "iceAreaTendencyTher
          call MPAS_pool_get_array(diagnosticsPool, "iceVolumeTendencyTh
          call MPAS_pool_get_array(diagnosticsPool, "iceAgeTendencyTherm

          call MPAS_pool_get_array(tracersAggregatePool, "iceAreaCell", 
          call MPAS_pool_get_array(tracersAggregatePool, "iceVolumeCell"
          call MPAS_pool_get_array(tracersAggregatePool, "iceAgeCell", i

          ! thermodynamic tendencies
          iceAreaTendencyThermodynamics   = iceAreaCell
          iceVolumeTendencyThermodynamics = iceVolumeCell
          if (config_use_ice_age) then
             iceAgeTendencyThermodynamics = iceAgeCell
          else
             iceAgeTendencyThermodynamics = 0.0_RKIND
          endif

          ! ponds
          call MPAS_pool_get_subpool(block % structs, "ponds", pondsPool

          call MPAS_pool_get_array(pondsPool, "pondFreshWaterFlux", pond

          pondFreshWaterFlux(:) = 0.0_RKIND

          !fresh_ai  (:,:,:) = c0
          !fsalt_ai  (:,:,:) = c0
          !fhocn_ai  (:,:,:) = c0
          !fswthru_ai(:,:,:) = c0

          ! shortwave
          call MPAS_pool_get_subpool(block % structs, "shortwave", short

          call MPAS_pool_get_array(shortwavePool, "bareIceAlbedoCell", b
          call MPAS_pool_get_array(shortwavePool, "snowAlbedoCell", snow
          call MPAS_pool_get_array(shortwavePool, "pondAlbedoCell", pond

          bareIceAlbedoCell = 0.0_RKIND
          snowAlbedoCell    = 0.0_RKIND
          pondAlbedoCell    = 0.0_RKIND

          ! form drag
          call MPAS_pool_get_subpool(block % structs, "drag", dragPool)

          call MPAS_pool_get_array(dragPool, "oceanDragCoefficient", oce
          call MPAS_pool_get_array(dragPool, "airDragCoefficient", airDr

          oceanDragCoefficient = seaiceIceOceanDragCoefficient
          airDragCoefficient   = seaice_column_initial_air_drag_coeffici

          call MPAS_pool_get_config(block % configs, "config_use_form_dr

          if (config_use_form_drag) then

             call MPAS_pool_get_array(dragPool, "airOceanDragCoefficient
             call MPAS_pool_get_array(dragPool, "oceanDragCoefficientSki
             call MPAS_pool_get_array(dragPool, "oceanDragCoefficientFlo
             call MPAS_pool_get_array(dragPool, "oceanDragCoefficientKee
             call MPAS_pool_get_array(dragPool, "airDragCoefficientSkin"
             call MPAS_pool_get_array(dragPool, "airDragCoefficientFloe"
             call MPAS_pool_get_array(dragPool, "airDragCoefficientPond"
             call MPAS_pool_get_array(dragPool, "airDragCoefficientRidge
             call MPAS_pool_get_array(dragPool, "dragFreeboard", dragFre
             call MPAS_pool_get_array(dragPool, "dragIceSnowDraft", drag
             call MPAS_pool_get_array(dragPool, "dragRidgeHeight", dragR
             call MPAS_pool_get_array(dragPool, "dragRidgeSeparation", d
             call MPAS_pool_get_array(dragPool, "dragKeelDepth", dragKee
             call MPAS_pool_get_array(dragPool, "dragKeelSeparation", dr
             call MPAS_pool_get_array(dragPool, "dragFloeLength", dragFl
             call MPAS_pool_get_array(dragPool, "dragFloeSeparation", dr

             airOceanDragCoefficientRatio = 0.0_RKIND
             oceanDragCoefficientSkin     = 0.0_RKIND
             oceanDragCoefficientFloe     = 0.0_RKIND
             oceanDragCoefficientKeel     = 0.0_RKIND
             airDragCoefficientSkin       = 0.0_RKIND
             airDragCoefficientFloe       = 0.0_RKIND
             airDragCoefficientPond       = 0.0_RKIND
             airDragCoefficientRidge      = 0.0_RKIND
             dragFreeboard                = 0.0_RKIND
             dragIceSnowDraft             = 0.0_RKIND
             dragRidgeHeight              = 0.0_RKIND
             dragRidgeSeparation          = 0.0_RKIND
             dragKeelDepth                = 0.0_RKIND
             dragKeelSeparation           = 0.0_RKIND
             dragFloeLength               = 0.0_RKIND
             dragFloeSeparation           = 0.0_RKIND

          endif ! config_use_form_drag

          block => block % next
       end do

    endif ! config_use_column_package

  end subroutine seaice_column_reinitialize_diagnostics_thermodynamics

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_reinitialize_diagnostics_dynamics
!
!> \brief Reinitialize dynamics diagnostics
!> \author Adrian K. Turner, LANL
!> \date 27th September 2015
!> \details
!>  Reinitialize dynamics diagnostics
!
!-----------------------------------------------------------------------

  subroutine seaice_column_reinitialize_diagnostics_dynamics(domain)

    type(domain_type) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         velocitySolverPool, &
         velocityWeakPool, &
         velocityVariationalPool, &
         ridgingPool, &
         diagnosticsPool, &
         tracersAggregatePool

    ! dynamics
    real(kind=RKIND), dimension(:), pointer :: &
         oceanStressU, &
         oceanStressV, &
         airStressVertexU, &
         airStressVertexV, &
         stressDivergenceU, &
         stressDivergenceV, &
         surfaceTiltForceU, &
         surfaceTiltForceV

    real(kind=RKIND), dimension(:,:), pointer :: &
         principalStress1Var, &
         principalStress2Var, &
         replacementPressureVar

    real(kind=RKIND), dimension(:), pointer :: &
         principalStress1Weak, &
         principalStress2Weak, &
         replacementPressureWeak

    ! ridging
    real(kind=RKIND), dimension(:), pointer :: &
         areaLossRidge, &
         areaGainRidge, &
         iceVolumeRidged, &
         openingRateRidge

    ! diagnostic tendencies
    real(kind=RKIND), dimension(:), pointer :: &
         iceAreaTendencyTransport, &
         iceVolumeTendencyTransport, &
         iceAgeTendencyTransport, &
         iceAreaCell, &
         iceVolumeCell, &
         iceAgeCell

    logical, pointer :: &
         config_use_ice_age, &
         config_use_column_package, &
         config_use_velocity_solver

    character(len=strKIND), pointer :: &
         config_stress_divergence_scheme

    call MPAS_pool_get_config(domain % blocklist % configs, "config_use_
    call MPAS_pool_get_config(domain % blocklist % configs, "config_use_
    call MPAS_pool_get_config(domain % blocklist % configs, "config_stre

    if (config_use_column_package) then

       block => domain % blocklist
       do while (associated(block))

          call MPAS_pool_get_subpool(block % structs, "velocity_solver",

          call MPAS_pool_get_array(velocitySolverPool, "oceanStressU", o
          call MPAS_pool_get_array(velocitySolverPool, "oceanStressV", o
          call MPAS_pool_get_array(velocitySolverPool, "airStressVertexU
          call MPAS_pool_get_array(velocitySolverPool, "airStressVertexV
          call MPAS_pool_get_array(velocitySolverPool, "stressDivergence
          call MPAS_pool_get_array(velocitySolverPool, "stressDivergence
          call MPAS_pool_get_array(velocitySolverPool, "surfaceTiltForce
          call MPAS_pool_get_array(velocitySolverPool, "surfaceTiltForce

          oceanStressU        = 0.0_RKIND
          oceanStressV        = 0.0_RKIND
          airStressVertexU    = 0.0_RKIND
          airStressVertexV    = 0.0_RKIND
          stressDivergenceU   = 0.0_RKIND
          stressDivergenceV   = 0.0_RKIND
          surfaceTiltForceU   = 0.0_RKIND
          surfaceTiltForceV   = 0.0_RKIND

          if (config_use_velocity_solver .and. trim(config_stress_diverg

             call MPAS_pool_get_subpool(block % structs, "velocity_weak"

             call MPAS_pool_get_array(velocityWeakPool, "principalStress
             call MPAS_pool_get_array(velocityWeakPool, "principalStress
             call MPAS_pool_get_array(velocityWeakPool, "replacementPres

             principalStress1Weak    = 0.0_RKIND
             principalStress2Weak    = 0.0_RKIND
             replacementPressureWeak = 0.0_RKIND

          else if (config_use_velocity_solver .and. trim(config_stress_d

             call MPAS_pool_get_subpool(block % structs, "velocity_varia

             call MPAS_pool_get_array(velocityVariationalPool, "principa
             call MPAS_pool_get_array(velocityVariationalPool, "principa
             call MPAS_pool_get_array(velocityVariationalPool, "replacem

             principalStress1Var    = 0.0_RKIND
             principalStress2Var    = 0.0_RKIND
             replacementPressureVar = 0.0_RKIND

          endif

          call MPAS_pool_get_subpool(block % structs, "ridging", ridging

          call MPAS_pool_get_array(ridgingPool, "areaLossRidge", areaLos
          call MPAS_pool_get_array(ridgingPool, "areaGainRidge", areaGai
          call MPAS_pool_get_array(ridgingPool, "iceVolumeRidged", iceVo
          call MPAS_pool_get_array(ridgingPool, "openingRateRidge", open

          areaLossRidge    = 0.0_RKIND
          areaGainRidge    = 0.0_RKIND
          iceVolumeRidged  = 0.0_RKIND
          openingRateRidge = 0.0_RKIND

          ! tendancies
          call MPAS_pool_get_config(block % configs, "config_use_ice_age

          call MPAS_pool_get_subpool(block % structs, "diagnostics", dia
          call MPAS_pool_get_subpool(block % structs, "tracers_aggregate

          call MPAS_pool_get_array(diagnosticsPool, "iceAreaTendencyTran
          call MPAS_pool_get_array(diagnosticsPool, "iceVolumeTendencyTr
          call MPAS_pool_get_array(diagnosticsPool, "iceAgeTendencyTrans

          call MPAS_pool_get_array(tracersAggregatePool, "iceAreaCell", 
          call MPAS_pool_get_array(tracersAggregatePool, "iceVolumeCell"
          call MPAS_pool_get_array(tracersAggregatePool, "iceAgeCell", i

          ! transport tendencies
          iceAreaTendencyTransport   = iceAreaCell
          iceVolumeTendencyTransport = iceVolumeCell
          if (config_use_ice_age) then
             iceAgeTendencyTransport = iceAgeCell
          else
             iceAgeTendencyTransport = 0.0_RKIND
          endif

          block => block % next
       end do

    endif ! config_use_column_package

  end subroutine seaice_column_reinitialize_diagnostics_dynamics

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_reinitialize_diagnostics_bgc
!
!> \brief Reinitialize BGC diagnostics
!> \author Adrian K. Turner, LANL
!> \date 27th September 2015
!> \details
!>  Reinitialize BGC diagnostics
!
!-----------------------------------------------------------------------

  subroutine seaice_column_reinitialize_diagnostics_bgc(domain)

    type(domain_type) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         biogeochemistryPool

    ! biogeochemistry
    real(kind=RKIND), dimension(:), pointer :: &
         primaryProduction, &
         netSpecificAlgalGrowthRate, &
         netBrineHeight, &
         zSalinityFlux, &
         zSalinityGDFlux, &
         totalChlorophyll

    real(kind=RKIND), dimension(:,:), pointer :: &
         oceanBioFluxes, &
         atmosIceBioFluxes, &
         snowIceBioFluxes, &
         totalVerticalBiologyIce, &
         totalVerticalBiologySnow

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         bioTracerShortwave

    logical, pointer :: &
         config_use_column_biogeochemistry, &
         config_use_column_shortwave, &
         config_use_column_package

    call MPAS_pool_get_config(domain % blocklist % configs, "config_use_

    if (config_use_column_package) then

       block => domain % blocklist
       do while (associated(block))

          ! biogeochemistry
          call MPAS_pool_get_config(block % configs, "config_use_column_

          if (config_use_column_biogeochemistry) then

             call MPAS_pool_get_subpool(block % structs, "biogeochemistr

             call MPAS_pool_get_array(biogeochemistryPool, "primaryProdu
             call MPAS_pool_get_array(biogeochemistryPool, "totalChlorop
             call MPAS_pool_get_array(biogeochemistryPool, "netSpecificA
             call MPAS_pool_get_array(biogeochemistryPool, "netBrineHeig
             call MPAS_pool_get_array(biogeochemistryPool, "zSalinityFlu
             call MPAS_pool_get_array(biogeochemistryPool, "zSalinityGDF
             call MPAS_pool_get_array(biogeochemistryPool, "oceanBioFlux
             call MPAS_pool_get_array(biogeochemistryPool, "atmosIceBioF
             call MPAS_pool_get_array(biogeochemistryPool, "snowIceBioFl
             call MPAS_pool_get_array(biogeochemistryPool, "totalVertica
             call MPAS_pool_get_array(biogeochemistryPool, "totalVertica

             primaryProduction          = 0.0_RKIND
             totalChlorophyll           = 0.0_RKIND
             netSpecificAlgalGrowthRate = 0.0_RKIND
             netBrineHeight             = 0.0_RKIND
             zSalinityFlux              = 0.0_RKIND
             zSalinityGDFlux            = 0.0_RKIND
             oceanBioFluxes             = 0.0_RKIND
             atmosIceBioFluxes          = 0.0_RKIND
             snowIceBioFluxes           = 0.0_RKIND
             totalVerticalBiologyIce    = 0.0_RKIND
             totalVerticalBiologySnow   = 0.0_RKIND

          endif

          call MPAS_pool_get_config(block % configs, "config_use_column_

          if (config_use_column_biogeochemistry .or. config_use_column_s

             call MPAS_pool_get_subpool(block % structs, "biogeochemistr
             call MPAS_pool_get_array(biogeochemistryPool, "bioTracerSho
             bioTracerShortwave         = 0.0_RKIND

          endif

          block => block % next
       end do

    endif ! config_use_column_package

  end subroutine seaice_column_reinitialize_diagnostics_bgc

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  column_separate_snow_ice_tracers
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 13 March 2017
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine  column_separate_snow_ice_tracers(domain)

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: &
         block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         tracers

    logical, pointer :: &
         config_use_vertical_biochemistry, &
         config_use_nitrate, &
         config_use_carbon, &
         config_use_ammonium, &
         config_use_silicate, &
         config_use_DMS, &
         config_use_nonreactive, &
         config_use_humics, &
         config_use_DON, &
         config_use_iron, &
         config_use_zaerosols

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         verticalAerosolsConc, &
         verticalAerosolsSnow, &
         verticalAerosolsIce, &
         verticalDissolvedIronConc, &
         verticalParticulateIronConc, &
         verticalHumicsConc, &
         verticalNonreactiveConc, &
         verticalDMSPdConc, &
         verticalDMSPpConc, &
         verticalDMSConc, &
         verticalAmmoniumConc, &
         verticalSilicateConc, &
         verticalNitrateConc, &
         verticalDONConc, &
         verticalDICConc, &
         verticalDOCConc, &
         verticalAlgaeConc, &
         verticalDissolvedIronSnow, &
         verticalParticulateIronSnow, &
         verticalHumicsSnow, &
         verticalNonreactiveSnow, &
         verticalDMSPdSnow, &
         verticalDMSPpSnow, &
         verticalDMSSnow, &
         verticalAmmoniumSnow, &
         verticalSilicateSnow, &
         verticalNitrateSnow, &
         verticalDONSnow, &
         verticalDICSnow, &
         verticalDOCSnow, &
         verticalAlgaeSnow, &
         verticalDissolvedIronIce, &
         verticalParticulateIronIce, &
         verticalHumicsIce, &
         verticalNonreactiveIce, &
         verticalDMSPdIce, &
         verticalDMSPpIce, &
         verticalDMSIce, &
         verticalAmmoniumIce, &
         verticalSilicateIce, &
         verticalNitrateIce, &
         verticalDONIce, &
         verticalDICIce, &
         verticalDOCIce, &
         verticalAlgaeIce

    integer, pointer :: &
         nCellsSolve, &
         nBioLayersP1, &
         nBioLayersP3, &
         nCategories, &
         nzAerosols, &
         TWO, &
         nAlgae, &
         nDOC, &
         nDIC, &
         nDON, &
         nParticulateIron, &
         nDissolvedIron

    integer :: &
         iCell, &
         iBioTracers, &
         iCategory, &
         iBioData, &
         iBioCount, &
         iSnowCount, &
         iIceCount

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nCate

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_config(block % configs, "config_use_vertical_b
       call MPAS_pool_get_config(block % configs, "config_use_nitrate", 
       call MPAS_pool_get_config(block % configs, "config_use_carbon", c
       call MPAS_pool_get_config(block % configs, "config_use_ammonium",
       call MPAS_pool_get_config(block % configs, "config_use_silicate",
       call MPAS_pool_get_config(block % configs, "config_use_DMS",confi
       call MPAS_pool_get_config(block % configs, "config_use_nonreactiv
       call MPAS_pool_get_config(block % configs, "config_use_humics",co
       call MPAS_pool_get_config(block % configs, "config_use_DON",confi
       call MPAS_pool_get_config(block % configs, "config_use_iron",conf
       call MPAS_pool_get_config(block % configs, "config_use_zaerosols"

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)
       call MPAS_pool_get_dimension(mesh, "nzAerosols", nzAerosols)
       call MPAS_pool_get_dimension(mesh, "nBioLayersP1", nBioLayersP1)
       call MPAS_pool_get_dimension(mesh, "nBioLayersP3", nBioLayersP3)
       call MPAS_pool_get_dimension(mesh, "TWO", TWO)
       call MPAS_pool_get_dimension(mesh, "nAlgae", nAlgae)
       call MPAS_pool_get_dimension(mesh, "nDOC", nDOC)
       call MPAS_pool_get_dimension(mesh, "nDIC", nDIC)
       call MPAS_pool_get_dimension(mesh, "nDON", nDON)
       call MPAS_pool_get_dimension(mesh, "nParticulateIron", nParticula
       call MPAS_pool_get_dimension(mesh, "nDissolvedIron", nDissolvedIr

       call MPAS_pool_get_array(tracers, "verticalAerosolsConc",vertical
       call MPAS_pool_get_array(tracers, "verticalAerosolsSnow",vertical
       call MPAS_pool_get_array(tracers, "verticalAerosolsIce",verticalA
       call MPAS_pool_get_array(tracers, "verticalAlgaeConc",verticalAlg
       call MPAS_pool_get_array(tracers, "verticalDOCConc",verticalDOCCo
       call MPAS_pool_get_array(tracers, "verticalDICConc",verticalDICCo
       call MPAS_pool_get_array(tracers, "verticalDONConc",verticalDONCo
       call MPAS_pool_get_array(tracers, "verticalNitrateConc",verticalN
       call MPAS_pool_get_array(tracers, "verticalSilicateConc",vertical
       call MPAS_pool_get_array(tracers, "verticalAmmoniumConc",vertical
       call MPAS_pool_get_array(tracers, "verticalDMSConc",verticalDMSCo
       call MPAS_pool_get_array(tracers, "verticalDMSPpConc",verticalDMS
       call MPAS_pool_get_array(tracers, "verticalDMSPdConc",verticalDMS
       call MPAS_pool_get_array(tracers, "verticalNonreactiveConc",verti
       call MPAS_pool_get_array(tracers, "verticalHumicsConc",verticalHu
       call MPAS_pool_get_array(tracers, "verticalParticulateIronConc",v
       call MPAS_pool_get_array(tracers, "verticalDissolvedIronConc",ver
       call MPAS_pool_get_array(tracers, "verticalAlgaeSnow",verticalAlg
       call MPAS_pool_get_array(tracers, "verticalDOCSnow",verticalDOCSn
       call MPAS_pool_get_array(tracers, "verticalDICSnow",verticalDICSn
       call MPAS_pool_get_array(tracers, "verticalDONSnow",verticalDONSn
       call MPAS_pool_get_array(tracers, "verticalNitrateSnow",verticalN
       call MPAS_pool_get_array(tracers, "verticalSilicateSnow",vertical
       call MPAS_pool_get_array(tracers, "verticalAmmoniumSnow",vertical
       call MPAS_pool_get_array(tracers, "verticalDMSSnow",verticalDMSSn
       call MPAS_pool_get_array(tracers, "verticalDMSPpSnow",verticalDMS
       call MPAS_pool_get_array(tracers, "verticalDMSPdSnow",verticalDMS
       call MPAS_pool_get_array(tracers, "verticalNonreactiveSnow",verti
       call MPAS_pool_get_array(tracers, "verticalHumicsSnow",verticalHu
       call MPAS_pool_get_array(tracers, "verticalParticulateIronSnow",v
       call MPAS_pool_get_array(tracers, "verticalDissolvedIronSnow",ver
       call MPAS_pool_get_array(tracers, "verticalAlgaeIce",verticalAlga
       call MPAS_pool_get_array(tracers, "verticalDOCIce",verticalDOCIce
       call MPAS_pool_get_array(tracers, "verticalDICIce",verticalDICIce
       call MPAS_pool_get_array(tracers, "verticalDONIce",verticalDONIce
       call MPAS_pool_get_array(tracers, "verticalNitrateIce",verticalNi
       call MPAS_pool_get_array(tracers, "verticalSilicateIce",verticalS
       call MPAS_pool_get_array(tracers, "verticalAmmoniumIce",verticalA
       call MPAS_pool_get_array(tracers, "verticalDMSIce",verticalDMSIce
       call MPAS_pool_get_array(tracers, "verticalDMSPpIce",verticalDMSP
       call MPAS_pool_get_array(tracers, "verticalDMSPdIce",verticalDMSP
       call MPAS_pool_get_array(tracers, "verticalNonreactiveIce",vertic
       call MPAS_pool_get_array(tracers, "verticalHumicsIce",verticalHum
       call MPAS_pool_get_array(tracers, "verticalParticulateIronIce",ve
       call MPAS_pool_get_array(tracers, "verticalDissolvedIronIce",vert

       do iCell = 1, nCellsSolve
          do iCategory = 1, nCategories

             ! aerosols
             if (config_use_zaerosols) then
                do iBioTracers = 1, nzAerosols
                   iSnowCount = (iBioTracers-1)*2
                   iIceCount = (iBioTracers-1)*nBioLayersP1
                   iBioData =  (iBioTracers-1)*nBioLayersP3

                   do iBioCount = 1,TWO
                      verticalAerosolsSnow(iBioCount+iSnowCount,iCategor
                         verticalAerosolsConc(iBioData+nBioLayersP1+iBio

                   enddo
                   do iBioCount = 1, nBioLayersP1
                      verticalAerosolsIce(iBioCount+iIceCount,iCategory,
                         verticalAerosolsConc(iBioData+iBioCount,iCatego
                   enddo
                enddo
             endif

             ! algal nitrogen
             if (config_use_vertical_biochemistry) then
                do iBioTracers = 1, nAlgae
                   iSnowCount = (iBioTracers-1)*2
                   iIceCount = (iBioTracers-1)*nBioLayersP1
                   iBioData =  (iBioTracers-1)*nBioLayersP3

                   do iBioCount = 1,TWO
                      verticalAlgaeSnow(iBioCount+iSnowCount,iCategory,i
                         verticalAlgaeConc(iBioData+nBioLayersP1+iBioCou
                   enddo
                   do iBioCount = 1, nBioLayersP1
                      verticalAlgaeIce(iBioCount+iIceCount,iCategory,iCe
                         verticalAlgaeConc(iBioData+iBioCount,iCategory,
                   enddo
                enddo
             endif

             ! dissolved organic and inorganic carbon
             if (config_use_carbon) then
                do iBioTracers = 1, nDOC
                   iSnowCount = (iBioTracers-1)*2
                   iIceCount = (iBioTracers-1)*nBioLayersP1
                   iBioData =  (iBioTracers-1)*nBioLayersP3

                   do iBioCount = 1,TWO
                      verticalDOCSnow(iBioCount+iSnowCount,iCategory,iCe
                         verticalDOCConc(iBioData+nBioLayersP1+iBioCount
                   enddo
                   do iBioCount = 1, nBioLayersP1
                      verticalDOCIce(iBioCount+iIceCount,iCategory,iCell
                         verticalDOCConc(iBioData+iBioCount,iCategory,iC
                   enddo
                enddo
                do iBioTracers = 1, nDIC
                   iSnowCount = (iBioTracers-1)*2
                   iIceCount = (iBioTracers-1)*nBioLayersP1
                   iBioData =  (iBioTracers-1)*nBioLayersP3

                   do iBioCount = 1,TWO
                      verticalDICSnow(iBioCount+iSnowCount,iCategory,iCe
                         verticalDICConc(iBioData+nBioLayersP1+iBioCount
                   enddo
                   do iBioCount = 1, nBioLayersP1
                      verticalDICIce(iBioCount+iIceCount,iCategory,iCell
                         verticalDICConc(iBioData+iBioCount,iCategory,iC
                   enddo
                enddo
             endif

             ! nitrate
             if (config_use_nitrate) then
                do iBioCount = 1,TWO
                   verticalNitrateSnow(iBioCount,iCategory,iCell) = &
                      verticalNitrateConc(nBioLayersP1+iBioCount,iCatego
                enddo
                do iBioCount = 1, nBioLayersP1
                   verticalNitrateIce(iBioCount,iCategory,iCell) = &
                      verticalNitrateConc(iBioCount,iCategory,iCell)
                enddo
             endif

             ! ammonium
             if (config_use_ammonium) then
                do iBioCount = 1,TWO
                   verticalAmmoniumSnow(iBioCount,iCategory,iCell) = &
                      verticalAmmoniumConc(nBioLayersP1+iBioCount,iCateg
                enddo
                do iBioCount = 1, nBioLayersP1
                   verticalAmmoniumIce(iBioCount,iCategory,iCell) = &
                      verticalAmmoniumConc(iBioCount,iCategory,iCell)
                enddo
             endif

             ! silicate
             if (config_use_silicate) then
                do iBioCount = 1,TWO
                   verticalSilicateSnow(iBioCount,iCategory,iCell) = &
                      verticalSilicateConc(nBioLayersP1+iBioCount,iCateg
                enddo
                do iBioCount = 1, nBioLayersP1
                   verticalSilicateIce(iBioCount,iCategory,iCell) = &
                      verticalSilicateConc(iBioCount,iCategory,iCell)
                enddo
             endif

             ! DMS, DMSPp, DMPSd
             if (config_use_DMS) then
                do iBioCount = 1,TWO
                   verticalDMSSnow(iBioCount,iCategory,iCell) = &
                      verticalDMSConc(nBioLayersP1+iBioCount,iCategory,i
                   verticalDMSPpSnow(iBioCount,iCategory,iCell) = &
                      verticalDMSPpConc(nBioLayersP1+iBioCount,iCategory
                   verticalDMSPdSnow(iBioCount,iCategory,iCell) = &
                      verticalDMSPdConc(nBioLayersP1+iBioCount,iCategory
                enddo
                do iBioCount = 1, nBioLayersP1
                   verticalDMSIce(iBioCount,iCategory,iCell) = &
                      verticalDMSConc(iBioCount,iCategory,iCell)
                   verticalDMSPpIce(iBioCount,iCategory,iCell) = &
                      verticalDMSPpConc(iBioCount,iCategory,iCell)
                   verticalDMSPdIce(iBioCount,iCategory,iCell) = &
                      verticalDMSPdConc(iBioCount,iCategory,iCell)
                enddo
             endif

             ! nonreactive tracer
             if (config_use_nonreactive) then
                do iBioCount = 1,TWO
                   verticalNonreactiveSnow(iBioCount,iCategory,iCell) = 
                      verticalNonreactiveConc(nBioLayersP1+iBioCount,iCa
                enddo
                do iBioCount = 1, nBioLayersP1
                   verticalNonreactiveIce(iBioCount,iCategory,iCell) = &
                      verticalNonreactiveConc(iBioCount,iCategory,iCell)
                enddo
             endif

             ! humics
             if (config_use_humics) then
                do iBioCount = 1,TWO
                   verticalHumicsSnow(iBioCount,iCategory,iCell) = &
                      verticalHumicsConc(nBioLayersP1+iBioCount,iCategor
                enddo
                do iBioCount = 1, nBioLayersP1
                   verticalHumicsIce(iBioCount,iCategory,iCell) = &
                      verticalHumicsConc(iBioCount,iCategory,iCell)
                enddo
             endif

             ! proteins and amino acids
             if (config_use_DON) then
                do iBioTracers = 1, nDON
                   iSnowCount = (iBioTracers-1)*2
                   iIceCount = (iBioTracers-1)*nBioLayersP1
                   iBioData =  (iBioTracers-1)*nBioLayersP3

                   do iBioCount = 1,TWO
                      verticalDONSnow(iBioCount+iSnowCount,iCategory,iCe
                         verticalDONConc(iBioData+nBioLayersP1+iBioCount
                   enddo
                   do iBioCount = 1, nBioLayersP1
                      verticalDONIce(iBioCount+iIceCount,iCategory,iCell
                         verticalDONConc(iBioData+iBioCount,iCategory,iC
                   enddo
                enddo
             endif

             ! particulate and dissolved iron
             if (config_use_iron) then
                do iBioTracers = 1, nParticulateIron
                   iSnowCount = (iBioTracers-1)*2
                   iIceCount = (iBioTracers-1)*nBioLayersP1
                   iBioData =  (iBioTracers-1)*nBioLayersP3

                   do iBioCount = 1,TWO
                      verticalParticulateIronSnow(iBioCount+iSnowCount,i
                         verticalParticulateIronConc(iBioData+nBioLayers
                   enddo
                   do iBioCount = 1, nBioLayersP1
                      verticalParticulateIronIce(iBioCount+iIceCount,iCa
                         verticalParticulateIronConc(iBioData+iBioCount,
                   enddo
                enddo
                do iBioTracers = 1, nDissolvedIron
                   iSnowCount = (iBioTracers-1)*2
                   iIceCount = (iBioTracers-1)*nBioLayersP1
                   iBioData =  (iBioTracers-1)*nBioLayersP3

                   do iBioCount = 1,TWO
                      verticalDissolvedIronSnow(iBioCount+iSnowCount,iCa
                         verticalDissolvedIronConc(iBioData+nBioLayersP1
                   enddo
                   do iBioCount = 1, nBioLayersP1
                      verticalDissolvedIronIce(iBioCount+iIceCount,iCate
                         verticalDissolvedIronConc(iBioData+iBioCount,iC
                   enddo
                enddo
             endif

          enddo
       enddo

       block => block % next
    end do

  end subroutine column_separate_snow_ice_tracers

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  column_combine_snow_ice_tracers
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 13 Mar 2017
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine  column_combine_snow_ice_tracers(domain)

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: &
         block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         tracers

    logical, pointer :: &
         config_use_vertical_biochemistry, &
         config_use_nitrate, &
         config_use_carbon, &
         config_use_ammonium, &
         config_use_silicate, &
         config_use_DMS, &
         config_use_nonreactive, &
         config_use_humics, &
         config_use_DON, &
         config_use_iron, &
         config_use_zaerosols

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         verticalAerosolsConc, &
         verticalAerosolsSnow, &
         verticalAerosolsIce, &
         verticalDissolvedIronConc, &
         verticalParticulateIronConc, &
         verticalHumicsConc, &
         verticalNonreactiveConc, &
         verticalDMSPdConc, &
         verticalDMSPpConc, &
         verticalDMSConc, &
         verticalAmmoniumConc, &
         verticalSilicateConc, &
         verticalNitrateConc, &
         verticalDONConc, &
         verticalDICConc, &
         verticalDOCConc, &
         verticalAlgaeConc, &
         verticalDissolvedIronSnow, &
         verticalParticulateIronSnow, &
         verticalHumicsSnow, &
         verticalNonreactiveSnow, &
         verticalDMSPdSnow, &
         verticalDMSPpSnow, &
         verticalDMSSnow, &
         verticalAmmoniumSnow, &
         verticalSilicateSnow, &
         verticalNitrateSnow, &
         verticalDONSnow, &
         verticalDICSnow, &
         verticalDOCSnow, &
         verticalAlgaeSnow, &
         verticalDissolvedIronIce, &
         verticalParticulateIronIce, &
         verticalHumicsIce, &
         verticalNonreactiveIce, &
         verticalDMSPdIce, &
         verticalDMSPpIce, &
         verticalDMSIce, &
         verticalAmmoniumIce, &
         verticalSilicateIce, &
         verticalNitrateIce, &
         verticalDONIce, &
         verticalDICIce, &
         verticalDOCIce, &
         verticalAlgaeIce

    integer, pointer :: &
         nCellsSolve, &
         nBioLayersP1, &
         nBioLayersP3, &
         nCategories, &
         nzAerosols, &
         TWO, &
         nAlgae, &
         nDOC, &
         nDIC, &
         nDON, &
         nParticulateIron, &
         nDissolvedIron

    integer :: &
         iCell, &
         iBioTracers, &
         iCategory, &
         iBioData, &
         iBioCount, &
         iSnowCount, &
         iIceCount

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nCate

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_config(block % configs, "config_use_vertical_b
       call MPAS_pool_get_config(block % configs, "config_use_nitrate", 
       call MPAS_pool_get_config(block % configs, "config_use_carbon", c
       call MPAS_pool_get_config(block % configs, "config_use_ammonium",
       call MPAS_pool_get_config(block % configs, "config_use_silicate",
       call MPAS_pool_get_config(block % configs, "config_use_DMS",confi
       call MPAS_pool_get_config(block % configs, "config_use_nonreactiv
       call MPAS_pool_get_config(block % configs, "config_use_humics",co
       call MPAS_pool_get_config(block % configs, "config_use_DON",confi
       call MPAS_pool_get_config(block % configs, "config_use_iron",conf
       call MPAS_pool_get_config(block % configs, "config_use_zaerosols"

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)
       call MPAS_pool_get_dimension(mesh, "nzAerosols", nzAerosols)
       call MPAS_pool_get_dimension(mesh, "nBioLayersP1", nBioLayersP1)
       call MPAS_pool_get_dimension(mesh, "nBioLayersP3", nBioLayersP3)
       call MPAS_pool_get_dimension(mesh, "TWO", TWO)
       call MPAS_pool_get_dimension(mesh, "nAlgae", nAlgae)
       call MPAS_pool_get_dimension(mesh, "nDOC", nDOC)
       call MPAS_pool_get_dimension(mesh, "nDIC", nDIC)
       call MPAS_pool_get_dimension(mesh, "nDON", nDON)
       call MPAS_pool_get_dimension(mesh, "nParticulateIron", nParticula
       call MPAS_pool_get_dimension(mesh, "nDissolvedIron", nDissolvedIr

       call MPAS_pool_get_array(tracers, "verticalAerosolsConc",vertical
       call MPAS_pool_get_array(tracers, "verticalAerosolsSnow",vertical
       call MPAS_pool_get_array(tracers, "verticalAerosolsIce",verticalA
       call MPAS_pool_get_array(tracers, "verticalAlgaeConc",verticalAlg
       call MPAS_pool_get_array(tracers, "verticalDOCConc",verticalDOCCo
       call MPAS_pool_get_array(tracers, "verticalDICConc",verticalDICCo
       call MPAS_pool_get_array(tracers, "verticalDONConc",verticalDONCo
       call MPAS_pool_get_array(tracers, "verticalNitrateConc",verticalN
       call MPAS_pool_get_array(tracers, "verticalSilicateConc",vertical
       call MPAS_pool_get_array(tracers, "verticalAmmoniumConc",vertical
       call MPAS_pool_get_array(tracers, "verticalDMSConc",verticalDMSCo
       call MPAS_pool_get_array(tracers, "verticalDMSPpConc",verticalDMS
       call MPAS_pool_get_array(tracers, "verticalDMSPdConc",verticalDMS
       call MPAS_pool_get_array(tracers, "verticalNonreactiveConc",verti
       call MPAS_pool_get_array(tracers, "verticalHumicsConc",verticalHu
       call MPAS_pool_get_array(tracers, "verticalParticulateIronConc",v
       call MPAS_pool_get_array(tracers, "verticalDissolvedIronConc",ver
       call MPAS_pool_get_array(tracers, "verticalAlgaeSnow",verticalAlg
       call MPAS_pool_get_array(tracers, "verticalDOCSnow",verticalDOCSn
       call MPAS_pool_get_array(tracers, "verticalDICSnow",verticalDICSn
       call MPAS_pool_get_array(tracers, "verticalDONSnow",verticalDONSn
       call MPAS_pool_get_array(tracers, "verticalNitrateSnow",verticalN
       call MPAS_pool_get_array(tracers, "verticalSilicateSnow",vertical
       call MPAS_pool_get_array(tracers, "verticalAmmoniumSnow",vertical
       call MPAS_pool_get_array(tracers, "verticalDMSSnow",verticalDMSSn
       call MPAS_pool_get_array(tracers, "verticalDMSPpSnow",verticalDMS
       call MPAS_pool_get_array(tracers, "verticalDMSPdSnow",verticalDMS
       call MPAS_pool_get_array(tracers, "verticalNonreactiveSnow",verti
       call MPAS_pool_get_array(tracers, "verticalHumicsSnow",verticalHu
       call MPAS_pool_get_array(tracers, "verticalParticulateIronSnow",v
       call MPAS_pool_get_array(tracers, "verticalDissolvedIronSnow",ver
       call MPAS_pool_get_array(tracers, "verticalAlgaeIce",verticalAlga
       call MPAS_pool_get_array(tracers, "verticalDOCIce",verticalDOCIce
       call MPAS_pool_get_array(tracers, "verticalDICIce",verticalDICIce
       call MPAS_pool_get_array(tracers, "verticalDONIce",verticalDONIce
       call MPAS_pool_get_array(tracers, "verticalNitrateIce",verticalNi
       call MPAS_pool_get_array(tracers, "verticalSilicateIce",verticalS
       call MPAS_pool_get_array(tracers, "verticalAmmoniumIce",verticalA
       call MPAS_pool_get_array(tracers, "verticalDMSIce",verticalDMSIce
       call MPAS_pool_get_array(tracers, "verticalDMSPpIce",verticalDMSP
       call MPAS_pool_get_array(tracers, "verticalDMSPdIce",verticalDMSP
       call MPAS_pool_get_array(tracers, "verticalNonreactiveIce",vertic
       call MPAS_pool_get_array(tracers, "verticalHumicsIce",verticalHum
       call MPAS_pool_get_array(tracers, "verticalParticulateIronIce",ve
       call MPAS_pool_get_array(tracers, "verticalDissolvedIronIce",vert

       do iCell = 1, nCellsSolve
          do iCategory = 1, nCategories

             ! aerosols
             if (config_use_zaerosols) then
                do iBioTracers = 1, nzAerosols
                   iSnowCount = (iBioTracers-1)*2
                   iIceCount = (iBioTracers-1)*nBioLayersP1
                   iBioData =  (iBioTracers-1)*nBioLayersP3

                   do iBioCount = 1,TWO
                      verticalAerosolsConc(iBioData+nBioLayersP1+iBioCou
                         verticalAerosolsSnow(iBioCount+iSnowCount,iCate
                   enddo
                   do iBioCount = 1, nBioLayersP1
                      verticalAerosolsConc(iBioData+iBioCount,iCategory,
                         verticalAerosolsIce(iBioCount+iIceCount,iCatego
                   enddo
                enddo
             endif

             ! algal nitrogen
             if (config_use_vertical_biochemistry) then
                do iBioTracers = 1, nAlgae
                   iSnowCount = (iBioTracers-1)*2
                   iIceCount = (iBioTracers-1)*nBioLayersP1
                   iBioData =  (iBioTracers-1)*nBioLayersP3

                   do iBioCount = 1,TWO
                      verticalAlgaeConc(iBioData+nBioLayersP1+iBioCount,
                         verticalAlgaeSnow(iBioCount+iSnowCount,iCategor
                   enddo
                   do iBioCount = 1, nBioLayersP1
                      verticalAlgaeConc(iBioData+iBioCount,iCategory,iCe
                         verticalAlgaeIce(iBioCount+iIceCount,iCategory,
                   enddo
                enddo
             endif

             ! dissolved organic and inorganic carbon
             if (config_use_carbon) then
                do iBioTracers = 1, nDOC
                   iSnowCount = (iBioTracers-1)*2
                   iIceCount = (iBioTracers-1)*nBioLayersP1
                   iBioData =  (iBioTracers-1)*nBioLayersP3

                   do iBioCount = 1,TWO
                      verticalDOCConc(iBioData+nBioLayersP1+iBioCount,iC
                         verticalDOCSnow(iBioCount+iSnowCount,iCategory,
                   enddo
                   do iBioCount = 1, nBioLayersP1
                      verticalDOCConc(iBioData+iBioCount,iCategory,iCell
                         verticalDOCIce(iBioCount+iIceCount,iCategory,iC
                   enddo
                enddo
                do iBioTracers = 1, nDIC
                   iSnowCount = (iBioTracers-1)*2
                   iIceCount = (iBioTracers-1)*nBioLayersP1
                   iBioData =  (iBioTracers-1)*nBioLayersP3

                   do iBioCount = 1,TWO
                      verticalDICConc(iBioData+nBioLayersP1+iBioCount,iC
                         verticalDICSnow(iBioCount+iSnowCount,iCategory,
                   enddo
                   do iBioCount = 1, nBioLayersP1
                      verticalDICConc(iBioData+iBioCount,iCategory,iCell
                         verticalDICIce(iBioCount+iIceCount,iCategory,iC
                   enddo
                enddo
             endif

             ! nitrate
             if (config_use_nitrate) then
                do iBioCount = 1,TWO
                   verticalNitrateConc(nBioLayersP1+iBioCount,iCategory,
                      verticalNitrateSnow(iBioCount,iCategory,iCell)
                enddo
                do iBioCount = 1, nBioLayersP1
                   verticalNitrateConc(iBioCount,iCategory,iCell) = &
                      verticalNitrateIce(iBioCount,iCategory,iCell)
                enddo
             endif

             ! ammonium
             if (config_use_ammonium) then
                do iBioCount = 1,TWO
                   verticalAmmoniumConc(nBioLayersP1+iBioCount,iCategory
                      verticalAmmoniumSnow(iBioCount,iCategory,iCell)
                enddo
                do iBioCount = 1, nBioLayersP1
                   verticalAmmoniumConc(iBioCount,iCategory,iCell) = &
                      verticalAmmoniumIce(iBioCount,iCategory,iCell)
                enddo
             endif

             ! silicate
             if (config_use_silicate) then
                do iBioCount = 1,TWO
                   verticalSilicateConc(nBioLayersP1+iBioCount,iCategory
                      verticalSilicateSnow(iBioCount,iCategory,iCell)
                enddo
                do iBioCount = 1, nBioLayersP1
                   verticalSilicateConc(iBioCount,iCategory,iCell) = &
                      verticalSilicateIce(iBioCount,iCategory,iCell)
                enddo
             endif

             ! DMS, DMSPp, DMPSd
             if (config_use_DMS) then
                do iBioCount = 1,TWO
                   verticalDMSConc(nBioLayersP1+iBioCount,iCategory,iCel
                      verticalDMSSnow(iBioCount,iCategory,iCell)
                   verticalDMSPpConc(nBioLayersP1+iBioCount,iCategory,iC
                      verticalDMSPpSnow(iBioCount,iCategory,iCell)
                   verticalDMSPdConc(nBioLayersP1+iBioCount,iCategory,iC
                      verticalDMSPdSnow(iBioCount,iCategory,iCell)
                enddo
                do iBioCount = 1, nBioLayersP1
                   verticalDMSConc(iBioCount,iCategory,iCell) = &
                      verticalDMSIce(iBioCount,iCategory,iCell)
                   verticalDMSPpConc(iBioCount,iCategory,iCell) = &
                      verticalDMSPpIce(iBioCount,iCategory,iCell)
                   verticalDMSPdConc(iBioCount,iCategory,iCell) = &
                      verticalDMSPdIce(iBioCount,iCategory,iCell)
                enddo
             endif

             ! nonreactive tracer
             if (config_use_nonreactive) then
                do iBioCount = 1,TWO
                   verticalNonreactiveConc(nBioLayersP1+iBioCount,iCateg
                      verticalNonreactiveSnow(iBioCount,iCategory,iCell)
                enddo
                do iBioCount = 1, nBioLayersP1
                   verticalNonreactiveConc(iBioCount,iCategory,iCell) = 
                      verticalNonreactiveIce(iBioCount,iCategory,iCell)
                enddo
             endif

             ! humics
             if (config_use_humics) then
                do iBioCount = 1,TWO
                   verticalHumicsConc(nBioLayersP1+iBioCount,iCategory,i
                      verticalHumicsSnow(iBioCount,iCategory,iCell)
                enddo
                do iBioCount = 1, nBioLayersP1
                   verticalHumicsConc(iBioCount,iCategory,iCell) = &
                      verticalHumicsIce(iBioCount,iCategory,iCell)
                enddo
             endif

             ! proteins and amino acids
             if (config_use_DON) then
                do iBioTracers = 1, nDON
                   iSnowCount = (iBioTracers-1)*2
                   iIceCount = (iBioTracers-1)*nBioLayersP1
                   iBioData =  (iBioTracers-1)*nBioLayersP3

                   do iBioCount = 1,TWO
                      verticalDONConc(iBioData+nBioLayersP1+iBioCount,iC
                         verticalDONSnow(iBioCount+iSnowCount,iCategory,
                   enddo
                   do iBioCount = 1, nBioLayersP1
                      verticalDONConc(iBioData+iBioCount,iCategory,iCell
                         verticalDONIce(iBioCount+iIceCount,iCategory,iC
                   enddo
                enddo
             endif

             ! particulate and dissolved iron
             if (config_use_iron) then
                do iBioTracers = 1, nParticulateIron
                   iSnowCount = (iBioTracers-1)*2
                   iIceCount = (iBioTracers-1)*nBioLayersP1
                   iBioData =  (iBioTracers-1)*nBioLayersP3

                   do iBioCount = 1,TWO
                      verticalDissolvedIronConc(iBioData+nBioLayersP1+iB
                         verticalDissolvedIronSnow(iBioCount+iSnowCount,
                   enddo
                   do iBioCount = 1, nBioLayersP1
                      verticalDissolvedIronConc(iBioData+iBioCount,iCate
                         verticalDissolvedIronIce(iBioCount+iIceCount,iC
                   enddo
                enddo
             endif

          enddo
       enddo

       block => block % next
    end do

  end subroutine column_combine_snow_ice_tracers

!-----------------------------------------------------------------------
! Warning messages
!-----------------------------------------------------------------------

  subroutine column_write_warnings(warnings)

    character(len=strKINDWarnings), dimension(:), intent(in) :: &
         warnings

    integer :: &
         iWarning

    do iWarning = 1, size(warnings)

       call mpas_log_write(trim(warnings(iWarning)), messageType=MPAS_LO

    enddo ! iWarning

  end subroutine column_write_warnings

!-----------------------------------------------------------------------

end module seaice_column
