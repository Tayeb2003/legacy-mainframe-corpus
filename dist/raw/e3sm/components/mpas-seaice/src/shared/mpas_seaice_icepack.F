!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_icepack
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!> This module was derived from the original column physics driver by Ad
!>
!
!-----------------------------------------------------------------------

module seaice_icepack

  use icepack_intfc, only: &
      icepack_warnings_aborted

  use mpas_derived_types
  use mpas_pool_routines
  use mpas_timekeeping
  use mpas_timer
  use mpas_log, only: mpas_log_write, mpas_log_info

  use seaice_error

  implicit none

  private
  save

  public :: &
       seaice_init_icepack_physics_package_parameters, &
       seaice_init_icepack_physics_package_variables, &
       seaice_icepack_predynamics_time_integration, &
       seaice_icepack_dynamics_time_integration, &
       seaice_icepack_postdynamics_time_integration, &
       seaice_init_icepack_shortwave, &
       seaice_icepack_aggregate, &
       seaice_icepack_aggregate_simple, &
       seaice_icepack_initial_air_drag_coefficient, &
       seaice_icepack_reinitialize_fluxes, &
       seaice_icepack_reinitialize_diagnostics_thermodynamics, &
       seaice_icepack_reinitialize_diagnostics_dynamics, &
       seaice_icepack_reinitialize_diagnostics_bgc, &
       seaice_icepack_coupling_prep, &
       seaice_icepack_finalize, &
       seaice_icepack_init_trcr, &
       seaice_icepack_init_ocean_conc, &
       seaice_icepack_enthalpy_ice, &
       seaice_init_icepack_constants, &
       seaice_icepack_write_warnings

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
          index_aerosols, &              ! nt_aero
          index_snowIceMass, &           ! nt_smice
          index_snowLiquidMass, &        ! nt_smliq
          index_snowGrainRadius, &       ! nt_rsnw
          index_snowDensity, &           ! nt_rhos
          index_floeSizeDist             ! nt_fsd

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
          index_chlorophyllShortwave, &  ! nlt_chl_sw
          index_nitrateConcLayer, &      ! nlt_bgc_Nit
          index_ammoniumConcLayer, &     ! nlt_bgc_Am
          index_silicateConcLayer, &     ! nlt_bgc_Sil
          index_DMSPpConcLayer, &        ! nlt_bgc_DMSPp
          index_DMSPdConcLayer, &        ! nlt_bgc_DMSPd
          index_DMSConcLayer, &          ! nlt_bgc_DMS
          index_nonreactiveConcLayer, &  ! nlt_bgc_PON
          index_humicsConcLayer          ! nlt_bgc_hum

     ! indices of bio tracers with types in tracer array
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

  real(kind=RKIND), dimension(:,:), allocatable :: &
       tracerArrayCategory
!$omp threadprivate(tracerArrayCategory)

  real(kind=RKIND), dimension(:), allocatable :: &
       tracerArrayCell

  integer, parameter :: strKINDWarnings = strKIND

contains

!-----------------------------------------------------------------------
! Initialize Column Physics Package
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_init_icepack_physics_package_parameters
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_init_icepack_physics_package_parameters(domain)

    type(domain_type), intent(inout) :: domain

    logical, pointer :: &
         config_use_column_physics

    call MPAS_pool_get_config(domain % configs, "config_use_column_physi
    if (config_use_column_physics) then

       ! set non activated variable pointers to other memory
       call init_icepack_non_activated_pointers(domain)

       ! initialize the column package tracer object
       call init_column_tracer_object(domain, ciceTracerObject)

       ! initialize the column package parameters
       call init_icepack_package_parameters(domain, ciceTracerObject)

    endif

  end subroutine seaice_init_icepack_physics_package_parameters

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_init_icepack_physics_package_variables
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_init_icepack_physics_package_variables(domain, clock

    type(domain_type), intent(inout) :: domain

    type (MPAS_Clock_type), intent(in) :: &
         clock !< Input:

    logical, pointer :: &
         config_use_column_physics, &
         config_do_restart, &
         config_use_column_biogeochemistry, &
         config_use_column_shortwave, &
         config_use_column_snow_tracers, &
         config_use_zaerosols, &
         config_use_floe_size_distribution, &
         config_use_column_waves

    call MPAS_pool_get_config(domain % configs, "config_use_column_physi
    call MPAS_pool_get_config(domain % configs, "config_use_column_bioge
    call MPAS_pool_get_config(domain % configs, "config_use_zaerosols", 

    if (config_use_column_physics) then

       ! initialize level ice tracers
       call init_column_level_ice_tracers(domain)

       ! initialize the itd thickness classes
       call init_column_itd(domain)

       ! initalize floe size distribution and waves for col wave breakin
       call MPAS_pool_get_config(domain % configs, "config_use_floe_size
       call MPAS_pool_get_config(domain % configs, "config_use_column_wa
       if (config_use_floe_size_distribution .and. config_use_column_wav
          call init_column_fsd(domain)
          call init_column_waves(domain)
       endif

       ! initialize thermodynamic tracer profiles
       call init_column_thermodynamic_profiles(domain)

       ! initialize biogoechemistry profiles
       if (config_use_column_biogeochemistry .or. config_use_zaerosols) 
            call init_column_biogeochemistry_profiles(domain, ciceTracer

       ! history variables
       call init_column_history_variables(domain)

       ! snow
       call MPAS_pool_get_config(domain % configs, "config_use_column_sn
       if (config_use_column_snow_tracers) &
            call init_icepack_snow_tracers(domain)

       ! shortwave
       call MPAS_pool_get_config(domain % configs, "config_do_restart", 
       call MPAS_pool_get_config(domain % configs, "config_use_column_sh
       if (config_do_restart .and. config_use_column_shortwave) &
            call seaice_init_icepack_shortwave(domain, clock)

    endif

  end subroutine seaice_init_icepack_physics_package_variables

!-----------------------------------------------------------------------
! column package initialization routine wrappers
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_itd
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_itd(domain)

    use icepack_intfc, only: &
         icepack_init_itd

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: &
         block

    type(MPAS_pool_type), pointer :: &
         initial

    real(kind=RKIND), dimension(:), pointer :: &
         categoryThicknessLimits

    integer, pointer :: &
         nCategories

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nCate

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "initial", initial)

       call MPAS_pool_get_array(initial, "categoryThicknessLimits", cate

       call icepack_init_itd(&
            categoryThicknessLimits)

       call seaice_icepack_write_warnings(icepack_warnings_aborted())

       block => block % next
    end do

  end subroutine init_column_itd

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_fsd
!
!> \brief
!> \author Erin E. Thomas, LANL
!> \date Feb 2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_fsd(domain)
!    
    use icepack_intfc, only: &
            icepack_init_fsd_bounds, &
            icepack_init_fsd, &
            icepack_cleanup_fsd, &
            icepack_char_len_long, &
            c0, &
            c1
    use seaice_constants, only: &
         seaicePuny

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         tracers, &
         tracers_aggregate, &
         floe_size_distribution

    character(len=StrKIND), pointer :: config_initial_condition_type
    logical, pointer :: config_do_restart

    !dimensions
    integer, pointer ::   &
         nCellsSolve,     &
         nCategories, &
         nFrequencies, &
         nFloeCategories

    !variables
    real(kind=RKIND), dimension(:), pointer :: &
         iceAreaCell,      &
         floeSizeBinLower,   & !ndim = nFloeCat
         floeSizeBinCenter,  &
         floeSizeBinWidth, &
         floeDistribution

    real(kind=RKIND), dimension(:,:), pointer :: &
         dFloeSizeNewIce, &
         dFloeSizeLateralGrowth, &
         dFloeSizeLateralMelt, &
         dFloeSizeWaves, &
         dFloeSizeWeld, &
         floeDistCat

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         iceAreaCategory, &
         floeSizeDist !ndim = nFloeCat,nCat,NCells

    !local variables
    integer :: i,iCell, iCategory, iFloeCategory
    character(len=icepack_char_len_long) :: tmp_config_initial_condition

    call MPAS_pool_get_config(domain % configs, "config_initial_conditio
    call MPAS_pool_get_config(domain % configs, "config_do_restart",conf

    tmp_config_initial_condition_type = trim(config_initial_condition_ty

    block => domain % blocklist
    do while (associated(block))
       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)       
       call MPAS_pool_get_subpool(block % structs, "floe_size_distributi
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", 

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(block % dimensions, "nFloeCategories
       call MPAS_pool_get_dimension(block % dimensions, "nFrequencies", 
       call MPAS_pool_get_dimension(block % dimensions, "nCategories", n

       call MPAS_pool_get_array(floe_size_distribution, "floeSizeBinLowe
       call MPAS_pool_get_array(floe_size_distribution, "floeSizeBinCent
       call MPAS_pool_get_array(floe_size_distribution, "floeSizeBinWidt
       call MPAS_pool_get_array(floe_size_distribution, "floeDistributio
       call MPAS_pool_get_array(floe_size_distribution, "floeDistCat", f
       call MPAS_pool_get_array(floe_size_distribution, "dFloeSizeNewIce
       call MPAS_pool_get_array(floe_size_distribution, "dFloeSizeLatera
       call MPAS_pool_get_array(floe_size_distribution, "dFloeSizeLatera
       call MPAS_pool_get_array(floe_size_distribution, "dFloeSizeWaves"
       call MPAS_pool_get_array(floe_size_distribution, "dFloeSizeWeld",

       call MPAS_pool_get_array(tracers_aggregate, "iceAreaCell", iceAre
       call MPAS_pool_get_array(tracers, "floeSizeDist", floeSizeDist, 1
       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg

       call icepack_init_fsd_bounds(          &
          floe_rad_l_out=floeSizeBinLower(:),     &  ! fsd size lower bo
          floe_rad_c_out=floeSizeBinCenter(:),    &  ! fsd size bin cent
          floe_binwidth_out=floeSizeBinWidth(:))   ! fsd size bin width 

       ! initalize variables for change in floe size distribution
       dFloeSizeNewIce(:,:)        = c0   ! change in floe size distribu
       dFloeSizeLateralGrowth(:,:) = c0   ! change in floe size distribu
       dFloeSizeLateralMelt(:,:)   = c0   ! change in floe size distribu
       dFloeSizeWeld(:,:)          = c0   ! change in floe size distribu
       dFloeSizeWaves(:,:)         = c0   ! change in floe size distribu

       if (.not. config_do_restart) then
          ! default: floes occupy the smallest floe size category in all
          floeDistCat(:,:) = c0
          floeDistCat(1,:) = c1
          floeSizeDist(:,:,:) = c0
          floeSizeDist(1,:,:) = c1

          call icepack_init_fsd(                   &  
             ice_ic=tmp_config_initial_condition_type, & ! method of ice
             afsd=floeDistribution)                  ! floe size distrib

          do iCell = 1, nCellsSolve 
             do iCategory = 1, nCategories
                do iFloeCategory = 1, nFloeCategories
                   if (iceAreaCell(iCell) > seaicePuny .and. iceAreaCate
                      floeDistCat(iFloeCategory,iCategory) = floeDistrib
                   endif
                enddo
             enddo

             call icepack_cleanup_fsd(floeDistCat) ! renormalize ?? 

             do iCategory = 1, nCategories
                do iFloeCategory = 1, nFloeCategories
                   if (iceAreaCell(iCell) > seaicePuny .and. iceAreaCate
                      floeSizeDist(iFloeCategory,iCategory,iCell) = floe
                   endif
                enddo
             enddo
          enddo !iCell
       endif        

       block => block % next

    end do !block

  end subroutine init_column_fsd



!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_waves
!
!> \brief
!> \author Erin E. Thomas, LANL
!> \date Feb 2023
!> \details
!>
!
!-----------------------------------------------------------------------

subroutine init_column_waves(domain)

    use shr_wave_mod, only: shr_calc_wave_freq

    use icepack_intfc, only: &
            c0, &
            icepack_init_wave

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         wave_coupling

    logical, pointer :: config_do_restart

    ! dimensions
    integer, pointer ::   &
         nCellsSolve,     &
         nFrequencies

    real(kind=RKIND), pointer ::   &
         config_freq1, &
         config_xfreq

    !variables
    real(kind=RKIND), dimension(:), pointer :: &
         waveFrequency,      &
         waveFreqBinWidth,   &
         significantWaveHeight

    real(kind=RKIND), dimension(:,:), pointer :: &
         waveSpectra

    !local variables
    integer :: iCell
    integer :: i
    real(kind=RKIND), dimension(:),allocatable :: &
         waveFrequency_TEMP,      &
         waveFreqBinWidth_TEMP

   call MPAS_pool_get_config(domain % configs, "config_xfreq", config_xf
   call MPAS_pool_get_config(domain % configs, "config_freq1", config_fr
   call MPAS_pool_get_config(domain % configs, "config_do_restart",confi

   block => domain % blocklist
   do while (associated(block))

      call MPAS_pool_get_subpool(block % structs, "mesh", mesh)       
      call MPAS_pool_get_subpool(block % structs, "wave_coupling", wave_

      call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
      call MPAS_pool_get_dimension(block % dimensions, "nFrequencies", n

      call MPAS_pool_get_array(wave_coupling, "significantWaveHeight", s
      call MPAS_pool_get_array(wave_coupling, "waveSpectra", waveSpectra
      call MPAS_pool_get_array(wave_coupling, "waveFrequency", waveFrequ
      call MPAS_pool_get_array(wave_coupling, "waveFreqBinWidth", waveFr

      allocate(waveFrequency_TEMP(nFrequencies+2))
      allocate(waveFreqBinWidth_TEMP(nFrequencies+2))

      !initalize Wave Frequencies (same calculation as used in WW3)
      call shr_calc_wave_freq(nFrequencies, config_freq1, config_xfreq, 
                              waveFrequency_TEMP, &
                              waveFreqBinWidth_TEMP)

      ! remove frequency 'tails' (which are only needed in WW3, not MPAS
      waveFrequency = waveFrequency_TEMP(2:nFrequencies-1) 
      waveFreqBinWidth = waveFreqBinWidth_TEMP(2:nFrequencies-1) 

      ! initialize HS and Spectra
      if (.not. config_do_restart) then
         significantWaveHeight(:) = c0   
         waveSpectra(:,:)        = c0
      endif

      deallocate(waveFrequency_TEMP)
      deallocate(waveFreqBinWidth_TEMP)

      block => block % next
    end do !block

  end subroutine init_column_waves

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_thermodynamic_profiles
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_thermodynamic_profiles(domain)

    use icepack_intfc, only: &
         icepack_init_salinity, &
         icepack_liquidus_temperature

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

       call icepack_init_salinity(&
            initialSalinityProfileVertical)
       call seaice_icepack_write_warnings(icepack_warnings_aborted())

       call MPAS_pool_get_subpool(block % structs, "initial", initial)

       call MPAS_pool_get_array(initial, "initialSalinityProfile", initi
       call MPAS_pool_get_array(initial, "initialMeltingTemperatureProfi

       do iCell = 1, nCellsSolve
          do iIceLayer = 1, nIceLayers + 1

             ! these profiles are not used by mushy
             initialSalinityProfile(iIceLayer,iCell)           = initial
             initialMeltingTemperatureProfile(iIceLayer,iCell) = &
                  icepack_liquidus_temperature(initialSalinityProfileVer

          enddo ! iIceLayer
       enddo ! iCell

       deallocate(initialSalinityProfileVertical)

       block => block % next
    end do

  end subroutine init_column_thermodynamic_profiles

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_icepack_snow_tracers
!
!> \brief Initializes snow physics tracers
!>
!> \author Nicole Jeffery, LANL
!> \date 1 April 2017; modified for icepack July 2023
!> \details
!>
!> The following snow tracers are initialized:
!> 1) Snow liquid content (used to compute wet metamorphism of snow grai
!> liquid content of ponds, used in calculation of effective snow densit
!> 2) Snow ice content (Used in calculation of effective snow density du
!> 3) Effective snow density (both content and compaction are included. 
!> 4) Snow grain radius (used in radiative transfer calculations)
!
!-----------------------------------------------------------------------

  subroutine init_icepack_snow_tracers(domain)

    use seaice_constants, only: &
         seaicePuny, &
         seaiceDensitySnow

    use icepack_intfc, only: &
         icepack_init_snow

    type(domain_type), intent(in) :: &
         domain

    type(block_type), pointer :: &
         block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         tracers, &
         tracers_aggregate, &
         snow

    logical, pointer :: &
         config_use_effective_snow_density, &
         config_use_snow_grain_radius, &
         config_do_restart_snow_density, &
         config_do_restart_snow_grain_radius

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         snowIceMass, &
         snowLiquidMass, &
         snowDensity, &
         snowVolumeCategory, &
         snowGrainRadius

    real(kind=RKIND), dimension(:,:), pointer :: &
         snowMeltMassCategory

    real(kind=RKIND), dimension(:), pointer :: &
         snowDensityViaContent, &
         snowDensityViaCompaction, &
         snowMeltMassCell, &
         snowVolumeCell

    real(kind=RKIND), pointer :: &
         config_fallen_snow_radius, &
         config_new_snow_density

    integer, pointer :: &
         nCellsSolve, &
         nSnowLayers, &
         nCategories

    integer :: &
         iCell, &
         iSnowLayer, &
         iCategory

    call icepack_init_snow()

    call MPAS_pool_get_config(domain % configs, "config_use_effective_sn
    call MPAS_pool_get_config(domain % configs, "config_use_snow_grain_r
    call MPAS_pool_get_config(domain % configs, "config_fallen_snow_radi
    call MPAS_pool_get_config(domain % configs, "config_new_snow_density
    call MPAS_pool_get_config(domain % configs, "config_do_restart_snow_
    call MPAS_pool_get_config(domain % configs, "config_do_restart_snow_

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", 
       call MPAS_pool_get_subpool(block % structs, "snow", snow)

       call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve", n
       call MPAS_pool_get_dimension(block % dimensions, "nCategories", n
       call MPAS_pool_get_dimension(block % dimensions, "nSnowLayers", n

       call MPAS_pool_get_array(tracers, "snowVolumeCategory", snowVolum
       call MPAS_pool_get_array(tracers_aggregate, "snowVolumeCell", sno
       call MPAS_pool_get_array(snow, "snowMeltMassCategory", snowMeltMa
       call MPAS_pool_get_array(snow, "snowMeltMassCell", snowMeltMassCe
       call MPAS_pool_get_array(snow, "snowDensityViaContent", snowDensi

       snowMeltMassCategory(:,:)   = 0.0_RKIND
       snowMeltMassCell(:)         = 0.0_RKIND
       snowDensityViaContent(:)    = seaiceDensitySnow

       if (config_use_effective_snow_density) then

          call MPAS_pool_get_array(snow, "snowDensityViaCompaction", sno
          call MPAS_pool_get_array(tracers, "snowDensity", snowDensity, 

          if (.not. config_do_restart_snow_density) then
             snowDensity(:,:,:)          = config_new_snow_density
             do iCell = 1, nCellsSolve
                if (snowVolumeCell(iCell) .gt. seaicePuny) then
                   snowDensityViaCompaction(iCell) = config_new_snow_den
                else
                   snowDensityViaCompaction(iCell) = 0.0_RKIND
                endif
             enddo
          else
             snowDensityViaCompaction(:) = 0.0_RKIND

             do iCell = 1, nCellsSolve

                do iCategory = 1, nCategories
                   if (snowVolumeCategory(1,iCategory,iCell) .gt. 0.0_RK
                      do iSnowLayer = 1, nSnowLayers
                         snowDensityViaCompaction(iCell) = snowDensityVi
                            + snowVolumeCategory(1,iCategory,iCell) * &
                            snowDensity(iSnowLayer,iCategory,iCell)
                      enddo !iSnowLayer
                   endif !snowVolumeCategory
                enddo !iCategory
                if (snowVolumeCell(iCell) .gt.  seaicePuny) then
                   snowDensityViaCompaction(iCell) = snowDensityViaCompa
                      (snowVolumeCell(iCell) * real(nSnowLayers,kind=RKI
                else
                   snowDensityViaCompaction(iCell) = 0.0_RKIND
                endif !snowVolumeCell

             enddo ! iCell
          endif ! config_do_restart_snow_density
       endif !config_use_effective_snow_density

       if (config_use_snow_grain_radius) then

          call MPAS_pool_get_array(tracers, "snowIceMass", snowIceMass, 
          call MPAS_pool_get_array(tracers, "snowLiquidMass", snowLiquid
          call MPAS_pool_get_array(tracers, "snowGrainRadius", snowGrain

          if (.not. config_do_restart_snow_grain_radius) then

             snowGrainRadius(:,:,:)      = config_fallen_snow_radius
             snowIceMass(:,:,:)          = seaiceDensitySnow
             snowLiquidMass(:,:,:)       = 0.0_RKIND
             snowDensityViaContent(:)    = seaiceDensitySnow

          else
             do iCell = 1, nCellsSolve
                snowDensityViaContent(iCell) = 0.0_RKIND
                do iCategory = 1, nCategories
                   if (snowVolumeCategory(1,iCategory,iCell) .gt. 0.0_RK
                      do iSnowLayer = 1, nSnowLayers
                         snowDensityViaContent(iCell) = snowDensityViaCo
                             + snowVolumeCategory(1,iCategory,iCell) * &
                             (snowIceMass(iSnowLayer,iCategory,iCell) + 
                             snowLiquidMass(iSnowLayer,iCategory,iCell))
                       enddo !iSnowLayer
                   endif !snowVolumeCategory
                enddo !iCategory
                if (snowVolumeCell(iCell) .gt.  seaicePuny) then
                   snowDensityViaContent(iCell) = snowDensityViaContent(
                       (snowVolumeCell(iCell) * real(nSnowLayers,kind=RK
                else
                   snowDensityViaContent(iCell)    = seaiceDensitySnow
                endif !snowVolumeCell
             enddo ! iCell
          endif ! config_do_restart_snow_grain_radius
        endif ! config_use_snow_grain_radius
        block => block % next
     end do

  end subroutine init_icepack_snow_tracers

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_icepack_shortwave
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_init_icepack_shortwave(domain, clock)

    use icepack_intfc, only: &
         icepack_init_orbit, &
         icepack_init_radiation

    use seaice_constants, only: &
         seaicePuny

    type(domain_type), intent(inout) :: domain

    type(MPAS_clock_type), intent(in) :: clock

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

    call icepack_init_radiation()
    call seaice_icepack_write_warnings(icepack_warnings_aborted())

    call MPAS_pool_get_config(domain % configs, "config_shortwave_type",
    call MPAS_pool_get_config(domain % configs, "config_do_restart", con

    if (trim(config_shortwave_type(1:4)) == "dEdd") then

       call icepack_init_orbit()
       call seaice_icepack_write_warnings(icepack_warnings_aborted())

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

  end subroutine seaice_init_icepack_shortwave

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_thermodynamic_tracers
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_thermodynamic_tracers(domain)

    use icepack_intfc, only: &
         icepack_init_enthalpy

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

       call MPAS_pool_get_array(atmos_coupling, "airTemperature", airTem

       call MPAS_pool_get_array(ocean_coupling, "seaFreezingTemperature"

       call MPAS_pool_get_array(initial, "initialSalinityProfile", initi
       call MPAS_pool_get_array(initial, "initialMeltingTemperatureProfi

       call MPAS_pool_get_array(tracers, "surfaceTemperature", surfaceTe
       call MPAS_pool_get_array(tracers, "iceEnthalpy", iceEnthalpy, 1)
       call MPAS_pool_get_array(tracers, "snowEnthalpy", snowEnthalpy, 1

       do iCell = 1, nCellsSolve
          do iCategory = 1, nCategories

             call icepack_init_enthalpy(&
                  airTemperature(iCell), &
                  seaFreezingTemperature(iCell), &
                  initialSalinityProfile(:,iCell), &
                  initialMeltingTemperatureProfile(:,iCell), &
                  surfaceTemperature(1,iCategory,iCell), &
                  iceEnthalpy(:,iCategory,iCell), &
                  snowEnthalpy(:,iCategory,iCell))

          enddo ! iCategory
       enddo ! iCell

       block => block % next
    end do

    call seaice_icepack_write_warnings(icepack_warnings_aborted())

  end subroutine init_column_thermodynamic_tracers

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_level_ice_tracers
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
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
!  seaice_icepack_finalize
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_icepack_finalize(domain)

    type(domain_type), intent(inout) :: domain

    call finalize_icepack_non_activated_pointers(domain)

  end subroutine seaice_icepack_finalize

!-----------------------------------------------------------------------
! runtime
!-----------------------------------------------------------------------
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_icepack_predynamics_time_integration
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_icepack_predynamics_time_integration(domain, clock)

    type(domain_type), intent(inout) :: domain

    type(MPAS_clock_type), intent(in) :: clock

    logical, pointer :: &
         config_use_column_physics, &
         config_use_column_shortwave, &
         config_use_column_vertical_thermodynamics, &
         config_use_column_biogeochemistry, &
         config_use_column_itd_thermodynamics, &
         config_calc_surface_temperature, &
         config_use_vertical_tracers, &
         config_use_zaerosols

    real(kind=RKIND), pointer :: &
         config_dt

    call MPAS_pool_get_config(domain % configs, "config_use_column_physi

    if (config_use_column_physics) then

       call MPAS_pool_get_config(domain % configs, "config_use_column_sh
       call MPAS_pool_get_config(domain % configs, "config_use_column_ve
                                                    config_use_column_ve
       call MPAS_pool_get_config(domain % configs, "config_use_column_bi
       call MPAS_pool_get_config(domain % configs, "config_use_zaerosols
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
            call column_vertical_thermodynamics(domain, clock)
       call mpas_timer_stop("Column vertical thermodynamics")

       !----------------------------------------------------------------
       ! Biogeochemistry
       !----------------------------------------------------------------

       call mpas_timer_start("Column biogeochemistry")
       if (config_use_column_biogeochemistry .or. config_use_zaerosols) 
            call column_biogeochemistry(domain)
       call mpas_timer_stop("Column biogeochemistry")

       !----------------------------------------------------------------
       ! ITD thermodynamics
       !----------------------------------------------------------------

       call mpas_timer_start("Column ITD thermodynamics")
       if (config_use_column_itd_thermodynamics) &
            call column_itd_thermodynamics(domain, clock)
       call mpas_timer_stop("Column ITD thermodynamics")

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

  end subroutine seaice_icepack_predynamics_time_integration

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_icepack_dynamics_time_integration
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_icepack_dynamics_time_integration(domain, clock)

    type(domain_type), intent(inout) :: domain

    type(MPAS_clock_type), intent(in) :: clock

    logical, pointer :: &
         config_use_column_physics, &
         config_use_column_ridging, &
         config_use_vertical_tracers, &
         config_use_column_waves, &
         config_use_floe_size_distribution

    type(MPAS_pool_type), pointer :: &
         velocitySolver

    real(kind=RKIND), pointer :: &
         dynamicsTimeStep

    call MPAS_pool_get_config(domain % configs, "config_use_column_physi

    if (config_use_column_physics) then

       call MPAS_pool_get_config(domain % configs, "config_use_column_ri
       call MPAS_pool_get_config(domain % configs, "config_use_vertical_
       call MPAS_pool_get_config(domain % configs, "config_use_column_wa
       call MPAS_pool_get_config(domain % configs, "config_use_floe_size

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
       ! Wave fracturing
       !----------------------------------------------------------------
       call mpas_timer_start("Column wavefracture")
       if (config_use_column_waves .and. config_use_floe_size_distributi
             call column_wavefracture(domain)
       endif
       call mpas_timer_stop("Column wavefracture")

       !----------------------------------------------------------------
       ! Ridging
       !----------------------------------------------------------------

       call mpas_timer_start("Column ridging")
       if (config_use_column_ridging) &
            call column_ridging(domain)
       call mpas_timer_stop("Column ridging")

       !----------------------------------------------------------------
       ! Update the aggregated state variables
       !----------------------------------------------------------------

       call mpas_timer_start("Column update state")
       call seaice_column_update_state(domain, "transport", dynamicsTime
       call mpas_timer_stop("Column update state")

    else

       call mpas_timer_start("Column aggregate")
       call seaice_icepack_aggregate_simple(domain)
       call mpas_timer_stop("Column aggregate")

    endif

  end subroutine seaice_icepack_dynamics_time_integration

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_icepack_postdynamics_time_integration
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_icepack_postdynamics_time_integration(domain, clock)

    type(domain_type), intent(inout) :: domain

    type(MPAS_clock_type), intent(in) :: clock

    logical, pointer :: &
         config_use_column_physics, &
         config_use_column_shortwave, &
         config_use_column_snow_tracers

    type(block_type), pointer :: &
         block

    call MPAS_pool_get_config(domain % configs, "config_use_column_physi

    if (config_use_column_physics) then

       call MPAS_pool_get_config(domain % configs, "config_use_column_sh
       call MPAS_pool_get_config(domain % configs, "config_use_column_sn

       !----------------------------------------------------------------
       ! snow
       !----------------------------------------------------------------

       call mpas_timer_start("Column snow")
       if (config_use_column_snow_tracers) &
            call column_snow(domain)
       call mpas_timer_stop("Column snow")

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
       call seaice_icepack_coupling_prep(domain)
       call mpas_timer_stop("Column coupling prep")

    endif

  end subroutine seaice_icepack_postdynamics_time_integration

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  column_vertical_thermodynamics
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine column_vertical_thermodynamics(domain, clock)

    use icepack_intfc, only: &
         icepack_step_therm1, &
         icepack_warnings_clear

    use seaice_constants, only: &
         seaicePuny

    use seaice_mesh, only: &
         seaice_interpolate_vertex_to_cell

    type(domain_type), intent(inout) :: domain

    type(MPAS_clock_type), intent(in) :: clock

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
         diagnostics, &
         snow, &
         boundary

    ! configs
    real(kind=RKIND), pointer :: &
         config_dt

    logical, pointer :: &
         config_use_aerosols, &
         config_use_prescribed_ice, &
         config_use_snow_liquid_ponds, &
         config_use_high_frequency_coupling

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
         uVelocityCell, &
         vvelocityCell, &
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
         bottomTemperature, &
         oceanStressCellU, &
         oceanStressCellV, &
         freezingMeltingPotential, &
         lateralIceMeltRate, &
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
         evaporativeWaterFluxSnow, &
         evaporativeWaterFluxIce, &
         oceanFreshWaterFlux, &
         oceanSaltFlux, &
         oceanHeatFlux, &
         oceanShortwaveFlux, &
         bottomConductiveFlux, &
         surfaceIceMelt, &
         basalIceMelt, &
         lateralIceMelt, &
         snowMelt, &
         congelation, &
         snowiceFormation, &
         snowThicknessChangeCell, &
         frazilFormation, &
         meltOnset, &
         freezeOnset, &
         snowIceInterfaceTemperature, &
         oceanHeatFluxIceBottom, &
         openWaterArea, &
         snowLossToLeads, &
         snowMeltMassCell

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
         lateralIceMeltFractionCategory, &
         snowMeltCategory, &
         congelationCategory, &
         snowiceFormationCategory, &
         atmosAerosolFlux, &
         oceanAerosolFlux, &
         pondSnowDepthDifference, &
         pondLidMeltFluxFraction, &
         surfaceHeatFluxCategory, &
         surfaceConductiveFluxCategory, &
         bottomConductiveFluxCategory, &
         latentHeatFluxCouple, &
         sensibleHeatFluxCouple, &
         surfaceHeatFluxCouple, &
         surfaceConductiveFluxCouple, &
         snowThicknessChangeCategory, &
         snowMeltMassCategory, &
         snowRadiusInStandardRadiationSchemeCategory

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
         iceBodyAerosol, &
         snowIceMass, &
         snowLiquidMass, &
         snowGrainRadius, &
         floeSizeDist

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
       call MPAS_pool_get_subpool(block % structs, "snow", snow)
       call MPAS_pool_get_subpool(block % structs, "boundary", boundary)

       call MPAS_pool_get_config(block % configs, "config_dt", config_dt
       call MPAS_pool_get_config(block % configs, "config_use_aerosols",
       call MPAS_pool_get_config(block % configs, "config_use_prescribed
       call MPAS_pool_get_config(block % configs, "config_use_snow_liqui
       call MPAS_pool_get_config(block % configs, "config_use_high_frequ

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
       call MPAS_pool_get_array(icestate, "openWaterArea", openWaterArea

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
       call MPAS_pool_get_array(tracers, "snowIceMass", snowIceMass, 1)
       call MPAS_pool_get_array(tracers, "snowLiquidMass", snowLiquidMas
       call MPAS_pool_get_array(tracers, "snowGrainRadius", snowGrainRad
       call MPAS_pool_get_array(tracers, "floeSizeDist", floeSizeDist,1)

       call MPAS_pool_get_array(velocity_solver, "uVelocity", uVelocity)
       call MPAS_pool_get_array(velocity_solver, "vVelocity", vVelocity)
       call MPAS_pool_get_array(velocity_solver, "uVelocityCell", uVeloc
       call MPAS_pool_get_array(velocity_solver, "vVelocityCell", vVeloc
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
       call MPAS_pool_get_array(ocean_coupling, "bottomTemperature", bot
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
       call MPAS_pool_get_array(melt_growth_rates, "lateralIceMeltRate",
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
       call MPAS_pool_get_array(atmos_fluxes, "evaporativeWaterFluxSnow"
       call MPAS_pool_get_array(atmos_fluxes, "evaporativeWaterFluxIce",

       call MPAS_pool_get_array(ocean_fluxes, "oceanFreshWaterFlux", oce
       call MPAS_pool_get_array(ocean_fluxes, "oceanSaltFlux", oceanSalt
       call MPAS_pool_get_array(ocean_fluxes, "oceanHeatFlux", oceanHeat
       call MPAS_pool_get_array(ocean_fluxes, "oceanShortwaveFlux", ocea
       call MPAS_pool_get_array(ocean_fluxes, "oceanHeatFluxIceBottom", 
       call MPAS_pool_get_array(ocean_fluxes, "bottomConductiveFlux", bo
       call MPAS_pool_get_array(ocean_fluxes, "bottomConductiveFluxCateg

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
       call MPAS_pool_get_array(diagnostics, "snowIceInterfaceTemperatur

       call MPAS_pool_get_array(snow, "snowLossToLeads", snowLossToLeads
       call MPAS_pool_get_array(snow, "snowMeltMassCell", snowMeltMassCe
       call MPAS_pool_get_array(snow, "snowMeltMassCategory", snowMeltMa

       ! high frequency coupling needs to cell center velocity
       if (config_use_high_frequency_coupling) then
          call seaice_interpolate_vertex_to_cell(mesh, boundary, uVeloci
          call seaice_interpolate_vertex_to_cell(mesh, boundary, vVeloci
       endif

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

       ! code abort
       !abortFlag = .false.
       !abortMessage = ""

       !$offomp parallel do default(shared) private(iCategory,iAerosol,n
       !$offomp&  abortMessage) firstprivate(specificSnowAerosol,specifi
       !$offomp&  reduction(.or.:abortFlag)
       do iCell = 1, nCellsSolve

          ! code abort
          abortFlag = .false.
          abortMessage = ""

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

          call icepack_warnings_clear()
          call icepack_step_therm1(&
               dt=config_dt, &
               aicen_init=iceAreaCategoryInitial(:,iCell), &
               vicen_init=iceVolumeCategoryInitial(:,iCell), &
               vsnon_init=snowVolumeCategoryInitial(:,iCell), &
               aice=iceAreaCell(iCell), &
               aicen=iceAreaCategory(1,:,iCell), &
               vice=iceVolumeCell(iCell), &
               vicen=iceVolumeCategory(1,:,iCell), &
               vsno=snowVolumeCell(iCell), &
               vsnon=snowVolumeCategory(1,:,iCell), &
               uvel=uVelocityCell(iCell), &
               vvel=vVelocityCell(iCell), &
               Tsfc=surfaceTemperature(1,:,iCell), &
               zqsn=snowEnthalpy(:,:,iCell), &
               zqin=iceEnthalpy(:,:,iCell), &
               zSin=iceSalinity(:,:,iCell), &
               alvl=levelIceArea(1,:,iCell), &
               vlvl=levelIceVolume(1,:,iCell), &
               apnd=pondArea(1,:,iCell), &
               hpnd=pondDepth(1,:,iCell), &
               ipnd=pondLidThickness(1,:,iCell), &
               iage=iceAge(1,:,iCell), &
               FY=firstYearIceArea(1,:,iCell), &
               aerosno=specificSnowAerosol(:,:,:), &
               aeroice=specificIceAerosol(:,:,:), &
               uatm=uAirVelocity(iCell), &
               vatm=vAirVelocity(iCell), &
               wind=windSpeed(iCell), &
               zlvl=airLevelHeight(iCell), &
               Qa=airSpecificHumidity(iCell), &
               rhoa=airDensity(iCell), &
               Tair=airTemperature(iCell), &
               Tref=atmosReferenceTemperature2m(iCell), &
               Qref=atmosReferenceHumidity2m(iCell), &
               Uref=atmosReferenceSpeed10m(iCell), &
               Cdn_atm_ratio=airOceanDragCoefficientRatio(iCell), &
               Cdn_ocn=oceanDragCoefficient(iCell), &
               Cdn_ocn_skin=oceanDragCoefficientSkin(iCell), &
               Cdn_ocn_floe=oceanDragCoefficientFloe(iCell), &
               Cdn_ocn_keel=oceanDragCoefficientKeel(iCell), &
               Cdn_atm=airDragCoefficient(iCell), &
               Cdn_atm_skin=airDragCoefficientSkin(iCell), &
               Cdn_atm_floe=airDragCoefficientFloe(iCell), &
               Cdn_atm_pond=airDragCoefficientPond(iCell), &
               Cdn_atm_rdg=airDragCoefficientRidge(iCell), &
               hfreebd=dragFreeboard(iCell), &
               hdraft=dragIceSnowDraft(iCell), &
               hridge=dragRidgeHeight(iCell), &
               distrdg=dragRidgeSeparation(iCell), &
               hkeel=dragKeelDepth(iCell), &
               dkeel=dragKeelSeparation(iCell), &
               lfloe=dragFloeLength(iCell), &
               dfloe=dragFloeSeparation(iCell), &
               strax=airStressForcingU(iCell), &
               stray=airStressForcingV(iCell), &
               strairxT=airStressCellU(iCell), &
               strairyT=airStressCellV(iCell), &
               potT=airPotentialTemperature(iCell), &
               sst=seaSurfaceTemperature(iCell), &
               sss=seaSurfaceSalinity(iCell), &
               Tf=seaFreezingTemperature(iCell), &
               strocnxT=oceanStressCellU(iCell), &
               strocnyT=oceanStressCellV(iCell), &
               fbot=oceanHeatFluxIceBottom(iCell), &
               Tbot=bottomTemperature(iCell), &
               Tsnice=snowIceInterfaceTemperature(iCell), &
               frzmlt=freezingMeltingPotential(iCell), &
               rsiden=lateralIceMeltFractionCategory(:,iCell), &
               wlat=lateralIceMeltRate(iCell), &
               fsnow=snowfallRate(iCell), &
               frain=rainfallRate(iCell), &
               fpond=pondFreshWaterFlux(iCell), &
               fsloss=snowLossToLeads(iCell), &
               fsurf=surfaceHeatFlux(iCell), &
               fsurfn=surfaceHeatFluxCategory(:,iCell), &
               fcondtop=surfaceConductiveFlux(iCell), &
               fcondtopn=surfaceConductiveFluxCategory(:,iCell), &
               fcondbot=bottomConductiveFlux(iCell), &
               fcondbotn=bottomConductiveFluxCategory(:,iCell), &
               fswsfcn=surfaceShortwaveFlux(:,iCell), &
               fswintn=interiorShortwaveFlux(:,iCell), &
               fswthrun=penetratingShortwaveFlux(:,iCell), &
               fswabs=absorbedShortwaveFlux(iCell), &
               flwout=longwaveUp(iCell), &
               Sswabsn=absorbedShortwaveSnowLayer(:,:,iCell), &
               Iswabsn=absorbedShortwaveIceLayer(:,:,iCell), &
               flw=longwaveDown(iCell), &
               fsens=sensibleHeatFlux(iCell), &
               fsensn=sensibleHeatFluxCategory(:,iCell), &
               flat=latentHeatFlux(iCell), &
               flatn=latentHeatFluxCategory(:,iCell), &
               evap=evaporativeWaterFlux(iCell), &
               evaps=evaporativeWaterFluxSnow(iCell), &
               evapi=evaporativeWaterFluxIce(iCell), &
               fresh=oceanFreshWaterFlux(iCell), &
               fsalt=oceanSaltFlux(iCell), &
               fhocn=oceanHeatFlux(iCell), &
               fswthru=oceanShortwaveFlux(iCell), & !??
               flatn_f=latentHeatFluxCouple(:,iCell), &
               fsensn_f=sensibleHeatFluxCouple(:,iCell), &
               fsurfn_f=surfaceHeatFluxCouple(:,iCell), &
               fcondtopn_f=surfaceConductiveFluxCouple(:,iCell) , &
               faero_atm=atmosAerosolFlux(:,iCell), &
               faero_ocn=oceanAerosolFlux(:,iCell), &
               dhsn=pondSnowDepthDifference(:,iCell), &
               ffracn=pondLidMeltFluxFraction(:,iCell), &
               meltt=surfaceIceMelt(iCell), &
               melttn=surfaceIceMeltCategory(:,iCell), &
               meltb=basalIceMelt(iCell), &
               meltbn=basalIceMeltCategory(:,iCell), &
               melts=snowMelt(iCell), &
               meltsn=snowMeltCategory(:,iCell), &
               congel=congelation(iCell), &
               congeln=congelationCategory(:,iCell), &
               snoice=snowiceFormation(iCell), &
               snoicen=snowiceFormationCategory(:,iCell), &
               dsnow=snowThicknessChangeCell(iCell), &
               dsnown=snowThicknessChangeCategory(:,iCell), &
               meltsliq=snowMeltMassCell(iCell), &
               meltsliqn=snowMeltMassCategory(:,iCell), &
               rsnwn=snowGrainRadius(:,:,iCell), &
               smicen=snowIceMass(:,:,iCell), &
               smliqn=snowLiquidMass(:,:,iCell), &
               lmask_n=northernHemisphereMask, &
               lmask_s=(.not. northernHemisphereMask), &
               mlt_onset=meltOnset(iCell), &
               frz_onset=freezeOnset(iCell), &
               yday=dayOfYear, &
               prescribed_ice=config_use_prescribed_ice, &
               afsdn=floeSizeDist(:,:,iCell))

          abortFlag = icepack_warnings_aborted()
          call seaice_icepack_write_warnings(abortFlag)

          ! cell-specific abort message
          if (abortFlag) then
             call mpas_log_write("column_vertical_thermodynamics: "//tri
             call mpas_log_write("iCell: $i", messageType=MPAS_LOG_ERR, 

             call mpas_log_write("config_dt: $r", messageType=MPAS_LOG_E
             call mpas_log_write("nCategories: $i", messageType=MPAS_LOG
             call mpas_log_write("nIceLayers: $i", messageType=MPAS_LOG_
             call mpas_log_write("nSnowLayers: $i", messageType=MPAS_LOG
             call mpas_log_write("nAerosols: $i", messageType=MPAS_LOG_E
             call mpas_log_write("openWaterArea: $r", messageType=MPAS_L
             call mpas_log_write("iceAreaCategoryInitial: "//repeat("$r 
             call mpas_log_write("iceVolumeCategoryInitial: "//repeat("$
             call mpas_log_write("snowVolumeCategoryInitial: "//repeat("
             call mpas_log_write("iceAreaCell: $r", messageType=MPAS_LOG
             call mpas_log_write("iceAreaCategory: "//repeat("$r ", nCat
             call mpas_log_write("iceVolumeCell: $r", messageType=MPAS_L
             call mpas_log_write("iceVolumeCategory: "//repeat("$r ", nC
             call mpas_log_write("snowVolumeCell: $r", messageType=MPAS_
             call mpas_log_write("snowVolumeCategory: "//repeat("$r ", n
             call mpas_log_write("uVelocityCell: $r", messageType=MPAS_L
             call mpas_log_write("vVelocityCell: $r", messageType=MPAS_L
             call mpas_log_write("surfaceTemperature: "//repeat("$r ", n
             do iCategory = 1, nCategories
                call mpas_log_write("snowEnthalpy: $i "//repeat("$r ", n
             enddo ! iCategory
             do iCategory = 1, nCategories
                call mpas_log_write("iceEnthalpy: $i "//repeat("$r ", nI
             enddo ! iCategory
             do iCategory = 1, nCategories
                call mpas_log_write("iceSalinity: $i "//repeat("$r ", nI
             enddo ! iCategory
             do iCategory = 1, nCategories
                call mpas_log_write("snowIceMass: $i "//repeat("$r ", nS
             enddo ! iCategory
             do iCategory = 1, nCategories
                call mpas_log_write("snowLiquidMass: $i "//repeat("$r ",
             enddo ! iCategory
             call mpas_log_write("levelIceArea: "//repeat("$r ", nCatego
             call mpas_log_write("levelIceVolume: "//repeat("$r ", nCate
             call mpas_log_write("pondArea: "//repeat("$r ", nCategories
             call mpas_log_write("pondDepth: "//repeat("$r ", nCategorie
             call mpas_log_write("pondLidThickness: "//repeat("$r ", nCa
             call mpas_log_write("iceAge: "//repeat("$r ", nCategories),
             call mpas_log_write("firstYearIceArea: "//repeat("$r ", nCa
             do iCategory = 1, nCategories
                call mpas_log_write("snowGrainRadius: $i "//repeat("$r "
             enddo ! iCategory
             call mpas_log_write("config_use_snow_liquid_ponds: $l", mes
             if (config_use_aerosols) then
                do iCategory = 1, nCategories
                   call mpas_log_write("specificSnowAerosol $i 1: "//rep
                   call mpas_log_write("specificSnowAerosol $i 2: "//rep
                enddo ! iCategory
                do iCategory = 1, nCategories
                   call mpas_log_write("specificIceAerosol $i 1: "//repe
                   call mpas_log_write("specificIceAerosol $i 2: "//repe
                enddo ! iCategory
             endif
             call mpas_log_write("uAirVelocity: $r", messageType=MPAS_LO
             call mpas_log_write("vAirVelocity: $r", messageType=MPAS_LO
             call mpas_log_write("windSpeed: $r", messageType=MPAS_LOG_E
             call mpas_log_write("airLevelHeight: $r", messageType=MPAS_
             call mpas_log_write("airSpecificHumidity: $r", messageType=
             call mpas_log_write("airDensity: $r", messageType=MPAS_LOG_
             call mpas_log_write("airTemperature: $r", messageType=MPAS_
             call mpas_log_write("atmosReferenceTemperature2m: $r", mess
             call mpas_log_write("atmosReferenceHumidity2m: $r", message
             call mpas_log_write("atmosReferenceSpeed10m: $r", messageTy
             call mpas_log_write("airOceanDragCoefficientRatio: $r", mes
             call mpas_log_write("oceanDragCoefficient: $r", messageType
             call mpas_log_write("oceanDragCoefficientSkin: $r", message
             call mpas_log_write("oceanDragCoefficientFloe: $r", message
             call mpas_log_write("oceanDragCoefficientKeel: $r", message
             call mpas_log_write("airDragCoefficient: $r", messageType=M
             call mpas_log_write("airDragCoefficientSkin: $r", messageTy
             call mpas_log_write("airDragCoefficientFloe: $r", messageTy
             call mpas_log_write("airDragCoefficientPond: $r", messageTy
             call mpas_log_write("airDragCoefficientRidge: $r", messageT
             call mpas_log_write("dragFreeboard: $r", messageType=MPAS_L
             call mpas_log_write("dragIceSnowDraft: $r", messageType=MPA
             call mpas_log_write("dragRidgeHeight: $r", messageType=MPAS
             call mpas_log_write("dragRidgeSeparation: $r", messageType=
             call mpas_log_write("dragKeelDepth: $r", messageType=MPAS_L
             call mpas_log_write("dragKeelSeparation: $r", messageType=M
             call mpas_log_write("dragFloeLength: $r", messageType=MPAS_
             call mpas_log_write("dragFloeSeparation: $r", messageType=M
             call mpas_log_write("airStressForcingU: $r", messageType=MP
             call mpas_log_write("airStressForcingV: $r", messageType=MP
             call mpas_log_write("airStressCellU: $r", messageType=MPAS_
             call mpas_log_write("airStressCellV: $r", messageType=MPAS_
             call mpas_log_write("airPotentialTemperature: $r", messageT
             call mpas_log_write("seaSurfaceTemperature: $r", messageTyp
             call mpas_log_write("seaSurfaceSalinity: $r", messageType=M
             call mpas_log_write("seaFreezingTemperature: $r", messageTy
             call mpas_log_write("oceanStressCellU: $r", messageType=MPA
             call mpas_log_write("oceanStressCellV: $r", messageType=MPA
             call mpas_log_write("oceanHeatFluxIceBottom: $r", messageTy
             call mpas_log_write("freezingMeltingPotential: $r", message
             call mpas_log_write("lateralIceMeltFractionCategory: "//rep
             call mpas_log_write("lateralIceMeltRate: $r", messageType=M
             call mpas_log_write("snowfallRate: $r", messageType=MPAS_LO
             call mpas_log_write("rainfallRate: $r", messageType=MPAS_LO
             call mpas_log_write("pondFreshWaterFlux: $r", messageType=M
             call mpas_log_write("snowLossToLeads: $r", messageType=MPAS
             call mpas_log_write("surfaceHeatFlux: $r", messageType=MPAS
             call mpas_log_write("surfaceHeatFluxCategory: "//repeat("$r
             call mpas_log_write("surfaceConductiveFlux: $r", messageTyp
             call mpas_log_write("surfaceConductiveFluxCategory: "//repe
             call mpas_log_write("surfaceShortwaveFlux: "//repeat("$r ",
             call mpas_log_write("interiorShortwaveFlux: "//repeat("$r "
             call mpas_log_write("penetratingShortwaveFlux: "//repeat("$
             call mpas_log_write("absorbedShortwaveFlux: $r", messageTyp
             call mpas_log_write("longwaveUp: $r", messageType=MPAS_LOG_
             do iCategory = 1, nCategories
                call mpas_log_write("absorbedShortwaveSnowLayer: $i "//r
             enddo ! iCategory
             do iCategory = 1, nCategories
                call mpas_log_write("absorbedShortwaveIceLayer: $i "//re
             enddo ! iCategory
             call mpas_log_write("longwaveDown: $r", messageType=MPAS_LO
             call mpas_log_write("solarZenithAngleCosine: $r", messageTy
             call mpas_log_write("sensibleHeatFlux: $r", messageType=MPA
             call mpas_log_write("sensibleHeatFluxCategory: "//repeat("$
             call mpas_log_write("latentHeatFlux: $r", messageType=MPAS_
             call mpas_log_write("latentHeatFluxCategory: "//repeat("$r 
             call mpas_log_write("evaporativeWaterFlux: $r", messageType
             call mpas_log_write("oceanFreshWaterFlux: $r", messageType=
             call mpas_log_write("oceanSaltFlux: $r", messageType=MPAS_L
             call mpas_log_write("oceanHeatFlux: $r", messageType=MPAS_L
             call mpas_log_write("oceanShortwaveFlux: $r", messageType=M
             call mpas_log_write("latentHeatFluxCouple: "//repeat("$r ",
             call mpas_log_write("sensibleHeatFluxCouple: "//repeat("$r 
             call mpas_log_write("surfaceHeatFluxCouple: "//repeat("$r "
             call mpas_log_write("surfaceConductiveFluxCouple: "//repeat
             call mpas_log_write("atmosAerosolFlux: "//repeat("$r ", nAe
             call mpas_log_write("oceanAerosolFlux: "//repeat("$r ", nAe
             call mpas_log_write("pondSnowDepthDifference: "//repeat("$r
             call mpas_log_write("pondLidMeltFluxFraction: "//repeat("$r
             call mpas_log_write("surfaceIceMelt: $r", messageType=MPAS_
             call mpas_log_write("surfaceIceMeltCategory: "//repeat("$r 
             call mpas_log_write("basalIceMelt: $r", messageType=MPAS_LO
             call mpas_log_write("basalIceMeltCategory: "//repeat("$r ",
             call mpas_log_write("lateralIceMelt: $r", messageType=MPAS_
             call mpas_log_write("snowMelt: $r", messageType=MPAS_LOG_ER
             call mpas_log_write("snowMeltCategory: "//repeat("$r ", nCa
             call mpas_log_write("snowMeltMassCell: $r", messageType=MPA
             call mpas_log_write("snowMeltMassCategory: "//repeat("$r ",
             call mpas_log_write("congelation: $r", messageType=MPAS_LOG
             call mpas_log_write("congelationCategory: "//repeat("$r ", 
             call mpas_log_write("snowiceFormation: $r", messageType=MPA
             call mpas_log_write("snowiceFormationCategory: "//repeat("$
             call mpas_log_write("snowThicknessChangeCategory: "//repeat
             call mpas_log_write("frazilFormation: $r", messageType=MPAS
             call mpas_log_write("northernHemisphereMask: $l", messageTy
             call mpas_log_write("meltOnset: $r", messageType=MPAS_LOG_E
             call mpas_log_write("freezeOnset: $r", messageType=MPAS_LOG
             call mpas_log_write("dayOfYear: $r", messageType=MPAS_LOG_E
             call mpas_log_write("config_use_prescribed_ice: $l", messag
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

       ! error-checking
       call seaice_critical_error_write_block(domain, block, abortFlag)
       call seaice_check_critical_error(domain, abortFlag)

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
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine column_itd_thermodynamics(domain, clock)

    use icepack_intfc, only: &
         icepack_step_therm2

    use seaice_constants, only: &
         seaicePuny

    type(domain_type), intent(inout) :: domain

    type(MPAS_clock_type), intent(in) :: clock

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         icestate, &
         tracers, &
         tracers_aggregate, &
         atmos_coupling, &
         ocean_coupling, &
         wave_coupling, &
         floe_size_distribution, &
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
         config_use_column_biogeochemistry, &
         config_use_zaerosols, &
         config_use_floe_size_distribution

    ! dimensions
    integer, pointer :: &
         nCellsSolve, &
         nCategories, &
         nFloeCategories, &
         nIceLayers, &
         nSnowLayers, &
         nAerosols, &
         nBioLayers, &
         nBioLayersP1

    ! variables
    real(kind=RKIND), dimension(:), pointer :: &
         openWaterArea, &
         iceAreaCell, &
         seaFreezingTemperature, &
         seaSurfaceSalinity, &
         oceanFrazilSalinityReduction, &
         lateralIceMeltRate, &
         lateralIceMelt, &
         freezingMeltingPotential, &
         frazilMassFlux, &
         frazilSaltFlux, &
         frazilHeatFlux, &
         frazilFormation, &
         rainfallRate, &
         pondFreshWaterFlux, &
         oceanFreshWaterFlux, &
         oceanSaltFlux, &
         oceanHeatFlux, &
         freezeOnset, &
         categoryThicknessLimits, &
         frazilGrowthDiagnostic, &
         waveFrequency,      &
         significantWaveHeight,&
         floeSizeBinCenter,  &
         floeSizeBinWidth

    real(kind=RKIND), dimension(:,:), pointer :: &
         iceAreaCategoryInitial, &
         iceVolumeCategoryInitial, &
         lateralIceMeltFractionCategory, &
         oceanAerosolFlux, &
         oceanBioFluxes, &
         oceanBioConcentrations, &
         oceanBioConcentrationsInUse, &
         initialSalinityProfile, &
         waveSpectra, &
         dFloeSizeNewIce, &
         dFloeSizeLateralGrowth, &
         dFloeSizeLateralMelt, &
         dFloeSizeWaves, &
         dFloeSizeWeld

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         iceAreaCategory, &
         iceVolumeCategory, &
         snowVolumeCategory, &
         brineFraction

    integer, dimension(:,:), pointer :: &
         newlyFormedIce

    integer, dimension(:), pointer :: &
         indexToCellID

    ! local
    integer :: &
         iCell, &
         iCategory, &
         iBioTracers, &
         iBioData, &
         iBioLayers

    real(kind=RKIND), dimension(:,:), allocatable :: &
         oceanBioFluxesTemp

    logical, dimension(:), allocatable :: &
         newlyFormedIceLogical

    logical :: &
         abortFlag, &
         setGetPhysicsTracers, &
         setGetBGCTracers

    character(len=strKIND) :: &
         abortMessage, &
         abortLocation

    real(kind=RKIND) :: &
         dayOfYear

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
       call MPAS_pool_get_subpool(block % structs, "wave_coupling", wave
       call MPAS_pool_get_subpool(block % structs, "floe_size_distributi

       call MPAS_pool_get_config(block % configs, "config_dt", config_dt
       call MPAS_pool_get_config(block % configs, "config_update_ocean_f
       call MPAS_pool_get_config(block % configs, "config_use_column_bio
       call MPAS_pool_get_config(block % configs, "config_use_zaerosols"
       call MPAS_pool_get_config(block % configs, "config_use_floe_size_

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)
       call MPAS_pool_get_dimension(mesh, "nFloeCategories", nFloeCatego
       call MPAS_pool_get_dimension(mesh, "nIceLayers", nIceLayers)
       call MPAS_pool_get_dimension(mesh, "nSnowLayers", nSnowLayers)
       call MPAS_pool_get_dimension(mesh, "nAerosols", nAerosols)
       call MPAS_pool_get_dimension(block % dimensions, "nBioLayers", nB

       call MPAS_pool_get_dimension(block % dimensions, "nBioLayersP1", 
       call MPAS_pool_get_array(mesh, "indexToCellID", indexToCellID)

       call MPAS_pool_get_array(icestate, "iceAreaCategoryInitial", iceA
       call MPAS_pool_get_array(icestate, "iceVolumeCategoryInitial", ic
       call MPAS_pool_get_array(icestate, "openWaterArea", openWaterArea

       call MPAS_pool_get_array(tracers_aggregate, "iceAreaCell", iceAre

       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg
       call MPAS_pool_get_array(tracers, "iceVolumeCategory", iceVolumeC
       call MPAS_pool_get_array(tracers, "snowVolumeCategory", snowVolum
       call MPAS_pool_get_array(tracers, "brineFraction", brineFraction,

       call MPAS_pool_get_array(atmos_coupling, "rainfallRate", rainfall

       call MPAS_pool_get_array(ocean_coupling, "freezingMeltingPotentia
       call MPAS_pool_get_array(ocean_coupling, "frazilMassFlux", frazil
       call MPAS_pool_get_array(ocean_coupling, "frazilSaltFlux", frazil
       call MPAS_pool_get_array(ocean_coupling, "frazilHeatFlux", frazil
       call MPAS_pool_get_array(ocean_coupling, "seaFreezingTemperature"
       call MPAS_pool_get_array(ocean_coupling, "seaSurfaceSalinity", se
       call MPAS_pool_get_array(ocean_coupling, "oceanFrazilSalinityRedu

       call MPAS_pool_get_array(wave_coupling, "significantWaveHeight", 
       call MPAS_pool_get_array(wave_coupling, "waveSpectra", waveSpectr
       call MPAS_pool_get_array(wave_coupling, "waveFrequency", waveFreq

       call MPAS_pool_get_array(floe_size_distribution, "floeSizeBinCent
       call MPAS_pool_get_array(floe_size_distribution, "floeSizeBinWidt
       call MPAS_pool_get_array(floe_size_distribution, "dFloeSizeNewIce
       call MPAS_pool_get_array(floe_size_distribution, "dFloeSizeLatera
       call MPAS_pool_get_array(floe_size_distribution, "dFloeSizeLatera
       call MPAS_pool_get_array(floe_size_distribution, "dFloeSizeWeld",
       call MPAS_pool_get_array(floe_size_distribution, "dFloeSizeWaves"

       call MPAS_pool_get_array(ocean_fluxes, "oceanFreshWaterFlux", oce
       call MPAS_pool_get_array(ocean_fluxes, "oceanSaltFlux", oceanSalt
       call MPAS_pool_get_array(ocean_fluxes, "oceanHeatFlux", oceanHeat

       call MPAS_pool_get_array(melt_growth_rates, "lateralIceMeltFracti
       call MPAS_pool_get_array(melt_growth_rates, "lateralIceMeltRate",
       call MPAS_pool_get_array(melt_growth_rates, "lateralIceMelt", lat
       call MPAS_pool_get_array(melt_growth_rates, "frazilFormation", fr
       call MPAS_pool_get_array(melt_growth_rates, "frazilGrowthDiagnost

       call MPAS_pool_get_array(ponds, "pondFreshWaterFlux", pondFreshWa

       call MPAS_pool_get_array(aerosols, "oceanAerosolFlux", oceanAeros

       call MPAS_pool_get_array(biogeochemistry, "newlyFormedIce", newly
       call MPAS_pool_get_array(biogeochemistry, "oceanBioFluxes", ocean
       call MPAS_pool_get_array(biogeochemistry, "oceanBioConcentrations
       call MPAS_pool_get_array(biogeochemistry, "oceanBioConcentrations

       call MPAS_pool_get_array(initial, "initialSalinityProfile", initi
       call MPAS_pool_get_array(initial, "categoryThicknessLimits", cate

       call MPAS_pool_get_array(diagnostics, "freezeOnset", freezeOnset)

       ! newly formed ice
       allocate(newlyFormedIceLogical(nCategories))
       allocate(oceanBioFluxesTemp(ciceTracerObject % nBioTracers,nCells
       setGetPhysicsTracers = .true.
       setGetBGCTracers     = (config_use_column_biogeochemistry .or. co

       oceanBioConcentrationsInUse(:,:) = 0.0_RKIND
       ! code abort
       abortFlag = .false.
       abortMessage = ""

       !$offomp parallel do default(shared) private(iCategory,iBioTracer
       !$offomp&   totalCarbonInitial,abortMessage,oceanBioFluxesTemp,to
       !$offomp&   totalCarbonCatInitial, totalCarbonCatFinal, &
       !$offomp&   oceanCarbonFlux, carbonError) &
       !$offomp&   firstprivate(newlyFormedIceLogical) &
       !$offomp&   reduction(.or.:abortFlag)
       do iCell = 1, nCellsSolve

          ! newly formed ice
          do iCategory = 1, nCategories
             newlyFormedIceLogical(iCategory) = (newlyFormedIce(iCategor
          enddo ! iCategory

          ! read the required ocean concentration fields into the alloca
          do iBioTracers = 1, ciceTracerObject % nBioTracers
             iBioData = ciceTracerObject % index_LayerIndexToDataArray(i
             oceanBioConcentrationsInUse(iBioTracers, iCell) = oceanBioC
          enddo ! iBioTracers

          ! set the category tracer array
          call set_cice_tracer_array_category(block, ciceTracerObject,&
                 tracerArrayCategory, iCell, setGetPhysicsTracers, setGe

          oceanBioFluxesTemp(:,iCell) = 0.0_RKIND

          call icepack_step_therm2(&
               dt=config_dt, &
               hin_max=categoryThicknessLimits(:), &
               aicen=iceAreaCategory(1,:,iCell), &
               vicen=iceVolumeCategory(1,:,iCell), &
               vsnon=snowVolumeCategory(1,:,iCell), &
               aicen_init=iceAreaCategoryInitial(:,iCell), &  
               vicen_init=iceVolumeCategoryInitial(:,iCell), &
               trcrn=tracerArrayCategory, &
               aice0=openWaterArea(iCell), &
               aice=iceAreaCell(iCell), &
               trcr_depend=ciceTracerObject % parentIndex,   &
               trcr_base=ciceTracerObject % firstAncestorMask, & 
               n_trcr_strata=ciceTracerObject % ancestorNumber, &
               nt_strata=ciceTracerObject % ancestorIndices, &
               Tf=seaFreezingTemperature(iCell), &
               sss=seaSurfaceSalinity(iCell), &
               salinz=initialSalinityProfile(:,iCell), &
               rsiden=lateralIceMeltFractionCategory(:,iCell),   &
               meltl=lateralIceMelt(iCell), &
               wlat=lateralIceMeltRate(iCell), &
               frzmlt=freezingMeltingPotential(iCell), &
               frazil=frazilFormation(iCell), &
               frain=rainfallRate(iCell), &
               fpond=pondFreshWaterFlux(iCell), &
               fresh=oceanFreshWaterFlux(iCell), &
               fsalt=oceanSaltFlux(iCell), &
               fhocn=oceanHeatFlux(iCell), &
               dSin0_frazil_cell=max(oceanFrazilSalinityReduction(iCell)
               faero_ocn=oceanAerosolFlux(:,iCell), &
               first_ice=newlyFormedIceLogical(:), & 
               flux_bio=oceanBioFluxesTemp(:,iCell), &
               ocean_bio=oceanBioConcentrationsInUse(:,iCell), &
               frazil_diag=frazilGrowthDiagnostic(iCell), &
               frz_onset=freezeOnset(iCell), & ! optional
               yday=dayOfYear, & ! optional
!               fiso_ocn=, & !optional - isotope flux to ocean  (kg/m^2/
!               HDO_ocn=, & ! optional - ocean concentration of HDO (kg/
!               H2_16O_ocn=, & ! optional - ocean concentration of H2_16
!               H2_18O_ocn=, & ! optional - ocean concentration of H2_18
               wave_sig_ht=significantWaveHeight(iCell), &
               wave_spectrum=waveSpectra(:,iCell),    &
               wavefreq=waveFrequency(:),       &
               d_afsd_latg=dFloeSizeLateralGrowth(:,iCell),    &
               d_afsd_newi=dFloeSizeNewIce(:,iCell),   &
               d_afsd_latm=dFloeSizeLateralMelt(:,iCell),   &
               d_afsd_weld=dFloeSizeWeld(:,iCell), &
               frazilm=frazilMassFlux(iCell), &
               frazils=frazilSaltFlux(iCell), &
               frazilh=frazilHeatFlux(iCell))

          do iBioTracers = 1, ciceTracerObject % nBioTracers
             oceanBioFluxes(iBioTracers,iCell) = oceanBioFluxes(iBioTrac
          enddo

          ! update
          do iCategory = 1, nCategories
             newlyFormedIce(iCategory,iCell) = 0
             if (newlyFormedIceLogical(iCategory)) newlyFormedIce(iCateg
          enddo ! iCategory

          ! get category tracer array
          call get_cice_tracer_array_category(block, ciceTracerObject, &
                 tracerArrayCategory, iCell, setGetPhysicsTracers, setGe

          abortFlag = icepack_warnings_aborted()
          ! cell-specific abort message
          if (abortFlag) then
             call mpas_log_write("column_itd_thermodynamics: "//trim(abo
             call mpas_log_write("iCell: $i", messageType=MPAS_LOG_ERR, 
          endif
          call seaice_icepack_write_warnings(abortFlag)

       enddo ! iCell

       ! error checking
       call seaice_critical_error_write_block(domain, block, abortFlag)
       call seaice_check_critical_error(domain, abortFlag)

       ! newly formed ice
       deallocate(newlyFormedIceLogical)
       deallocate(oceanBioFluxesTemp)

       block => block % next
    end do

  end subroutine column_itd_thermodynamics

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  column_prep_radiation
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine column_prep_radiation(domain)

    use icepack_intfc, only: &
         icepack_prep_radiation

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
         penetratingShortwaveFlux, &
         penetratingShortwaveFluxVisibleDirect, &
         penetratingShortwaveFluxVisibleDiffuse, &
         penetratingShortwaveFluxIRDirect, &
         penetratingShortwaveFluxIRDiffuse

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
       call MPAS_pool_get_array(shortwave, "penetratingShortwaveFluxVisi
       call MPAS_pool_get_array(shortwave, "penetratingShortwaveFluxVisi
       call MPAS_pool_get_array(shortwave, "penetratingShortwaveFluxIRDi
       call MPAS_pool_get_array(shortwave, "penetratingShortwaveFluxIRDi
       call MPAS_pool_get_array(shortwave, "shortwaveLayerPenetration", 
       call MPAS_pool_get_array(shortwave, "absorbedShortwaveSnowLayer",
       call MPAS_pool_get_array(shortwave, "absorbedShortwaveIceLayer", 

       do iCell = 1, nCellsSolve

          call icepack_prep_radiation(&
               aice=iceAreaCell(iCell), &
               aicen=iceAreaCategory(1,:,iCell), &
               swvdr=shortwaveVisibleDirectDown(iCell), &
               swvdf=shortwaveVisibleDiffuseDown(iCell), &
               swidr=shortwaveIRDirectDown(iCell), &
               swidf=shortwaveIRDiffuseDown(iCell), &
               alvdr_ai=albedoVisibleDirectArea(iCell), &
               alvdf_ai=albedoVisibleDiffuseArea(iCell), &
               alidr_ai=albedoIRDirectArea(iCell), &
               alidf_ai=albedoIRDiffuseArea(iCell), &
               scale_factor=shortwaveScalingFactor(iCell), &
               fswsfcn=surfaceShortwaveFlux(:,iCell), &
               fswintn=interiorShortwaveFlux(:,iCell), &
               fswthrun=penetratingShortwaveFlux(:,iCell), &
               fswthrun_vdr=penetratingShortwaveFluxVisibleDirect(:,iCel
               fswthrun_vdf=penetratingShortwaveFluxVisibleDiffuse(:,iCe
               fswthrun_idr=penetratingShortwaveFluxIRDirect(:,iCell), &
               fswthrun_idf=penetratingShortwaveFluxIRDiffuse(:,iCell), 
               fswpenln=shortwaveLayerPenetration(:,:,iCell), &
               Sswabsn=absorbedShortwaveSnowLayer(:,:,iCell), &
               Iswabsn=absorbedShortwaveIceLayer(:,:,iCell))

       enddo ! iCell

       block => block % next
    end do

    call seaice_icepack_write_warnings(icepack_warnings_aborted())

  end subroutine column_prep_radiation

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  column_snow
!
!> \brief Enable snow grain aging, effective snow density, wind compacti
!>
!> \author Nicole Jeffery, LANL
!> \date 3rd April 2017. Modified for icepack July 2023
!> \details
!>
!> Snow physics improvements include:
!> 1) Snow redistribution by wind (multiple options available).
!> Includes parametrizations for snow compaction, redistribution among c
!> and loss to leads.
!> 2) Tracking of snow liquid and ice content.  Liquid is stored in snow
!> Effective snow density is also tracked.
!> 3) Snow grain radius aging based on wet (liquid content) and dry (tem
!> 4) Effective snow density (based on snow liquid/ice content and compa
!
!-----------------------------------------------------------------------

  subroutine column_snow(domain)

    use icepack_intfc, only: &
         icepack_step_snow, &
         icepack_warnings_clear, &
         icepack_warnings_aborted

    use seaice_constants, only: &
         seaicePuny, &
         seaiceDensitySnow

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         tracers, &
         tracers_aggregate, &
         atmos_forcing, &
         snow, &
         ocean_fluxes, &
         atmos_coupling

    logical, pointer :: &
         config_use_effective_snow_density, &
         config_use_snow_grain_radius, &
         config_use_column_biogeochemistry

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         snowIceMass, &
         snowLiquidMass, &
         snowDensity, &
         snowVolumeCategory, &
         iceAreaCategory, &
         iceVolumeCategory, &
         levelIceArea, &
         levelIceVolume, &
         iceEnthalpy, &
         snowEnthalpy, &
         iceSalinity, &
         surfaceTemperature, &
         snowGrainRadius, &
         snowEmpiricalGrowthParameterTau, &
         snowEmpiricalGrowthParameterKappa, &
         snowPropertyRate

    real(kind=RKIND), dimension(:,:), pointer :: &
         snowMeltMassCategory

    real(kind=RKIND), dimension(:), pointer :: &
         windSpeed, &
         oceanFreshWaterFlux, &
         oceanHeatFlux, &
         snowLossToLeads, &
         snowfallRate, &
         iceAreaCell, &
         iceVolumeCell, &
         snowVolumeCell, &
         snowDensityViaContent, &
         snowDensityViaCompaction, &
         snowMeltMassCell

    real(kind=RKIND), pointer :: &
         config_dt

    integer, pointer :: &
         nCellsSolve, &
         nSnowLayers, &
         nIceLayers, &
         nCategories

    integer :: &
         iCell, &
         iSnowLayer, &
         iIceLayer, &
         iCategory

    logical :: &
         abortFlag, &
         setGetPhysicsTracers, &
         setGetBGCTracers

    character(len=strKIND) :: &
         abortMessage, &
         abortLocation

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", 
       call MPAS_pool_get_subpool(block % structs, "snow", snow)
       call MPAS_pool_get_subpool(block % structs, "atmos_forcing", atmo
       call MPAS_pool_get_subpool(block % structs, "ocean_fluxes", ocean
       call MPAS_pool_get_subpool(block % structs, "atmos_coupling", atm

       call MPAS_pool_get_config(block % configs, "config_use_effective_
       call MPAS_pool_get_config(block % configs, "config_use_snow_grain
       call MPAS_pool_get_config(block % configs, "config_dt", config_dt
       call MPAS_pool_get_config(block % configs, "config_use_column_bio

       call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve", n
       call MPAS_pool_get_dimension(block % dimensions, "nCategories", n
       call MPAS_pool_get_dimension(block % dimensions, "nSnowLayers", n
       call MPAS_pool_get_dimension(block % dimensions, "nIceLayers", nI

       call MPAS_pool_get_array(snow, "snowDensityViaContent", snowDensi
       call MPAS_pool_get_array(snow, "snowDensityViaCompaction", snowDe
       call MPAS_pool_get_array(snow, "snowMeltMassCategory", snowMeltMa
       call MPAS_pool_get_array(snow, "snowMeltMassCell", snowMeltMassCe
       call MPAS_pool_get_array(snow, "snowLossToLeads", snowLossToLeads

       call MPAS_pool_get_array(tracers, "snowVolumeCategory", snowVolum
       call MPAS_pool_get_array(tracers, "iceVolumeCategory", iceVolumeC
       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg
       call MPAS_pool_get_array(tracers, "snowIceMass", snowIceMass, 1)
       call MPAS_pool_get_array(tracers, "snowLiquidMass", snowLiquidMas
       call MPAS_pool_get_array(tracers, "snowDensity", snowDensity, 1)
       call MPAS_pool_get_array(tracers, "snowGrainRadius", snowGrainRad
       call MPAS_pool_get_array(tracers, "levelIceArea", levelIceArea, 1
       call MPAS_pool_get_array(tracers, "levelIceVolume", levelIceVolum
       call MPAS_pool_get_array(tracers, "iceEnthalpy", iceEnthalpy, 1)
       call MPAS_pool_get_array(tracers, "snowEnthalpy", snowEnthalpy, 1
       call MPAS_pool_get_array(tracers, "iceSalinity", iceSalinity, 1)
       call MPAS_pool_get_array(tracers, "surfaceTemperature", surfaceTe

       call MPAS_pool_get_array(tracers_aggregate, "iceAreaCell", iceAre
       call MPAS_pool_get_array(tracers_aggregate, "snowVolumeCell", sno

       call MPAS_pool_get_array(atmos_coupling, "snowfallRate", snowfall

       call MPAS_pool_get_array(atmos_forcing, "windSpeed", windSpeed)

       call MPAS_pool_get_array(ocean_fluxes, "oceanFreshWaterFlux", oce
       call MPAS_pool_get_array(ocean_fluxes, "oceanHeatFlux", oceanHeat

       setGetPhysicsTracers = .true.
       setGetBGCTracers     = config_use_column_biogeochemistry

       do iCell = 1, nCellsSolve

          abortFlag = .false.
          abortMessage = ""

          call icepack_warnings_clear()
          call icepack_step_snow (&
               dt=config_dt, &
               wind=windSpeed(iCell), &
               aice=iceAreaCell(iCell), &
               aicen=iceAreaCategory(1,:,iCell), &
               vicen=iceVolumeCategory(1,:,iCell), &
               vsnon=snowVolumeCategory(1,:,iCell), &
               alvl=levelIceArea(1,:,iCell), &
               vlvl=levelIceVolume(1,:,iCell), &
               smice=snowIceMass(:,:,iCell), &
               smliq=snowLiquidMass(:,:,iCell), &
               rhos_cmpn=snowDensity(:,:,iCell), &
               rsnw=snowGrainRadius(:,:,iCell), &
               zqin1=iceEnthalpy(1,:,iCell), &
               zSin1=iceSalinity(1,:,iCell), &
               Tsfc=surfaceTemperature(1,:,iCell), &
               zqsn=snowEnthalpy(:,:,iCell), &
               fresh=oceanFreshWaterFlux(iCell), &
               fhocn=oceanHeatFlux(iCell), &
               fsloss=snowLossToLeads(iCell), &
               fsnow=snowfallRate(iCell) &
               )

          abortFlag = icepack_warnings_aborted()
          call seaice_icepack_write_warnings(abortFlag)

          if (config_use_snow_grain_radius) then
             snowDensityViaContent(iCell) = 0.0_RKIND
             do iCategory = 1, nCategories
                if (snowVolumeCategory(1,iCategory,iCell) .gt. 0.0_RKIND
                   do iSnowLayer = 1, nSnowLayers
                      snowDensityViaContent(iCell) = snowDensityViaConte
                         + snowVolumeCategory(1,iCategory,iCell) * &
                         (snowIceMass(iSnowLayer,iCategory,iCell) + &
                         snowLiquidMass(iSnowLayer,iCategory,iCell))
                   enddo !iSnowLayer
                endif !snowVolumeCategory
             enddo !iCategory
             if (snowVolumeCell(iCell) .gt.  seaicePuny) then
                snowDensityViaContent(iCell) = snowDensityViaContent(iCe
                   (snowVolumeCell(iCell) * real(nSnowLayers,kind=RKIND)
             else
                snowDensityViaContent(iCell)    = seaiceDensitySnow
             endif !snowVolumeCell
          endif

       enddo !iCell

       block => block % next
    end do

  end subroutine column_snow

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  column_radiation
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine column_radiation(domain, clock, lInitialization)

    use icepack_intfc, only: &
         icepack_step_radiation

    use seaice_constants, only: &
         seaicePi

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
         biogeochemistry

    ! configs
    real(kind=RKIND), pointer :: &
         config_dt

    logical, pointer :: &
         config_use_snow_grain_radius, &
         config_use_shortwave_bioabsorption, &
         config_use_brine, &
         config_use_modal_aerosols, &
         config_use_column_biogeochemistry, &
         config_use_zaerosols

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
         snowfallRate

    real(kind=RKIND), dimension(:,:), pointer :: &
         surfaceShortwaveFlux, &
         interiorShortwaveFlux, &
         penetratingShortwaveFlux, &
         penetratingShortwaveFluxVisibleDirect, &
         penetratingShortwaveFluxVisibleDiffuse, &
         penetratingShortwaveFluxIRDirect, &
         penetratingShortwaveFluxIRDiffuse, &
         bareIceAlbedoCategory, &
         snowAlbedoCategory, &
         pondAlbedoCategory, &
         effectivePondAreaCategory, &
         pondSnowDepthDifference, &
         pondLidMeltFluxFraction, &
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
         bioTracerShortwave, &
         snowGrainRadius, &
         verticalAerosolsConc, &
         verticalAlgaeConc

    real(kind=RKIND), pointer :: &
         dayOfNextShortwaveCalculation ! needed for CESM like coupled si

    character(len=strKIND), pointer :: &
         config_calendar_type

    character(len=strKIND) :: &
         calendarType ! needed for CESM like coupled simulations

    ! aerosols and snow grain radius arrays
    real(kind=RKIND), dimension(:,:), allocatable :: &
         aerosolsArray, &
         snow_grain_radius

    ! local
    integer :: &
         iCell, &
         iSnowLayer, &
         iCategory, &
         iAerosol, &
         iBioTracers

    real(kind=RKIND) :: &
         dayOfYear, &
         lonCellColumn

    integer :: &
         secondsIntoDay, &
         daysInYear

    logical :: &
         setGetPhysicsTracers, &
         setGetBGCTracers

    ! day of year
    call get_day_of_year(clock, dayOfYear)

    ! seconds into day
    call get_seconds_into_day(clock, secondsIntoDay)

    ! get days in year
    call get_days_in_year(domain, clock, daysInYear)

    call MPAS_pool_get_config(domain % configs, "config_use_snow_grain_r
    call MPAS_pool_get_config(domain % configs, "config_use_brine", conf
    call MPAS_pool_get_config(domain % configs, "config_use_shortwave_bi
    call MPAS_pool_get_config(domain % configs, "config_use_modal_aeroso
    call MPAS_pool_get_config(domain % configs, "config_use_column_bioge
    call MPAS_pool_get_config(domain % configs, "config_use_zaerosols",c

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "atmos_coupling", atm
       call MPAS_pool_get_subpool(block % structs, "shortwave", shortwav
       call MPAS_pool_get_subpool(block % structs, "ponds", ponds)
       call MPAS_pool_get_subpool(block % structs, "biogeochemistry", bi

       call MPAS_pool_get_config(block % configs, "config_dt", config_dt

       call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve", n
       call MPAS_pool_get_dimension(block % dimensions, "nCategories", n
       call MPAS_pool_get_dimension(block % dimensions, "nIceLayers", nI
       call MPAS_pool_get_dimension(block % dimensions, "nSnowLayers", n
       call MPAS_pool_get_dimension(block % dimensions, "nAerosols", nAe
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
       call MPAS_pool_get_array(tracers, "snowGrainRadius", snowGrainRad
       call MPAS_pool_get_array(tracers, "verticalAlgaeConc", verticalAl
       call MPAS_pool_get_array(tracers, "verticalAerosolsConc", vertica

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
       call MPAS_pool_get_array(shortwave, "penetratingShortwaveFluxVisi
       call MPAS_pool_get_array(shortwave, "penetratingShortwaveFluxVisi
       call MPAS_pool_get_array(shortwave, "penetratingShortwaveFluxIRDi
       call MPAS_pool_get_array(shortwave, "penetratingShortwaveFluxIRDi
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

       call MPAS_pool_get_array(biogeochemistry, "bioTracerShortwave", b

       ! calendar type
       call MPAS_pool_get_config(block % configs, "config_calendar_type"
       if (trim(config_calendar_type) == "gregorian") then
          calendarType = "GREGORIAN"
       else
          calendarType = "NOLEAP"
       endif

       ! aerosols array
       allocate(aerosolsArray(4*nAerosols,nCategories))

       setGetPhysicsTracers = .true.
       setGetBGCTracers     = (config_use_column_biogeochemistry .or. co

       ! snow grain radius array
       allocate(snow_grain_radius(nSnowLayers,nCategories))

       !$omp parallel do default(shared) &
       !$omp&   firstprivate(aerosolsArray,snow_grain_radius) &
       !$omp&   private(iCategory,iAerosol,lonCellColumn,iSnowLayer)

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

          snow_grain_radius(:,:) = 0.0_RKIND
          if (config_use_snow_grain_radius) then
             do iCategory = 1, nCategories
                do iSnowLayer = 1, nSnowLayers
                   snow_grain_radius(iSnowLayer, iCategory) = snowGrainR
                enddo ! iSnowLayer
             enddo ! iCategory
          endif

          lonCellColumn = lonCell(iCell)
          if (lonCellColumn > seaicePi) lonCellColumn = lonCellColumn - 

          call icepack_step_radiation(&
               dt=config_dt, &
               fbri=brineFraction(1,:,iCell), &
               aicen=iceAreaCategory(1,:,iCell), &
               vicen=iceVolumeCategory(1,:,iCell), &
               vsnon=snowVolumeCategory(1,:,iCell), &
               Tsfcn=surfaceTemperature(1,:,iCell), &
               alvln=levelIceArea(1,:,iCell), &
               apndn=pondArea(1,:,iCell), &
               hpndn=pondDepth(1,:,iCell), &
               ipndn=pondLidThickness(1,:,iCell), &
               aeron=aerosolsArray, &
               bgcNn=verticalAlgaeConc(:,:,iCell), &
               zaeron=verticalAerosolsConc(:,:,iCell), &
               trcrn_bgcsw=bioTracerShortwave(:,:,iCell), &
               TLAT=latCell(iCell), &
               TLON=lonCellColumn, &
               calendar_type=calendarType, &
               days_per_year=daysInYear, &
               nextsw_cday=dayOfNextShortwaveCalculation, &
               yday=dayOfYear, &
               sec=secondsIntoDay, &
               swvdr=shortwaveVisibleDirectDown(iCell), &
               swvdf=shortwaveVisibleDiffuseDown(iCell), &
               swidr=shortwaveIRDirectDown(iCell), &
               swidf=shortwaveIRDiffuseDown(iCell), &
               coszen=solarZenithAngleCosine(iCell), &
               fsnow=snowfallRate(iCell), &
               alvdrn=albedoVisibleDirectCategory(:,iCell), &
               alvdfn=albedoVisibleDiffuseCategory(:,iCell), &
               alidrn=albedoIRDirectCategory(:,iCell), &
               alidfn=albedoIRDiffuseCategory(:,iCell), &
               fswsfcn=surfaceShortwaveFlux(:,iCell), &
               fswintn=interiorShortwaveFlux(:,iCell), &
               fswthrun=penetratingShortwaveFlux(:,iCell), &
               fswthrun_vdr=penetratingShortwaveFluxVisibleDirect(:,iCel
               fswthrun_vdf=penetratingShortwaveFluxVisibleDiffuse(:,iCe
               fswthrun_idr=penetratingShortwaveFluxIRDirect(:,iCell), &
               fswthrun_idf=penetratingShortwaveFluxIRDiffuse(:,iCell), 
               fswpenln=shortwaveLayerPenetration(:,:,iCell), &
               Sswabsn=absorbedShortwaveSnowLayer(:,:,iCell), &
               Iswabsn=absorbedShortwaveIceLayer(:,:,iCell), &
               albicen=bareIceAlbedoCategory(:,iCell), &
               albsnon=snowAlbedoCategory(:,iCell), &
               albpndn=pondAlbedoCategory(:,iCell), &
               apeffn=effectivePondAreaCategory(:,iCell), &
               snowfracn=snowFractionCategory(:,iCell), &
               dhsn=pondSnowDepthDifference(:,iCell), &
               ffracn=pondLidMeltFluxFraction(:,iCell), &
               rsnow=snow_grain_radius(:,:), &
               l_print_point=.false., &
               initonly=lInitialization)

       enddo ! iCell

       deallocate(snow_grain_radius)

       ! aerosols array
       deallocate(aerosolsArray)

       block => block % next
    end do

    call seaice_icepack_write_warnings(icepack_warnings_aborted())

  end subroutine column_radiation
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  column_wavefracture
!
!> \brief
!> \author Erin E. Thomas, LANL
!> \date January 2023
!> \details
!>
!
!-----------------------------------------------------------------------
  subroutine column_wavefracture(domain)

    use icepack_intfc, only: &
            icepack_step_wavefracture, &
            c0, &
            c2, &
            icepack_char_len

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: block

    logical, pointer :: &
       config_use_column_biogeochemistry

    type(MPAS_pool_type), pointer :: &
       mesh, &
       velocity_solver, &
       tracers, &
       tracers_aggregate, &
       icestate, &
       floe_size_distribution, &
       wave_coupling
     
    character(len=strKIND), pointer :: &
       config_wave_spec_type

    ! dimensions
    integer, pointer :: &
         nCellsSolve, &   
         nCategories, & !number of ice thicknes categories
         nFloeCategories, & ! number of floe size categories
         nFrequencies   ! number of wave frequency bins

    ! variables
    real(kind=RKIND), pointer :: &
         dynamicsTimeStep

    real(kind=RKIND), dimension(:), pointer :: &
         iceAreaCell, & ! ice area fraction
         iceVolumeCell, & ! ice volume per unit area
         floeSizeBinLower, & ! fsd size bin lower bound in m (radius)
         floeSizeBinCenter, & ! fsd size bin center in m (radius)
         floeSizeDiameter, & ! representative floe diameter
         waveFrequency, & ! wave frequencies
         waveFreqBinWidth, &   ! wave frequency bin widths
         significantWaveHeight ! significant wave height

    real(kind=RKIND), dimension(:,:), pointer :: &
         iceAreaCategoryInitial, &
         waveSpectra, & ! ocean surface wave spectrum as a function of f
         dFloeSizeWaves ! change in fsd due to waves

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         iceAreaCategory , & ! ice area fraction per category
         floeSizeDist

    ! local
    logical :: &
         setGetPhysicsTracers, &
         setGetBGCTracers

    integer :: &
         iCell, &
         iCategory, &
         iFloeCategory

    real(kind=RKIND) :: worka, workb


    block => domain % blocklist
    do while (associated(block))

       !MPAS_pool_get* calls
       call MPAS_pool_get_config(block % configs, "config_use_column_bio
       call MPAS_pool_get_config(block % configs, "config_wave_spec_type

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", 
       call MPAS_pool_get_subpool(block % structs, "floe_size_distributi
       call MPAS_pool_get_subpool(block % structs, "wave_coupling", wave
       call MPAS_pool_get_subpool(block % structs, "velocity_solver", ve
       call MPAS_pool_get_subpool(block % structs, "icestate", icestate)

       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)
       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(block % dimensions, "nFloeCategories
       call MPAS_pool_get_dimension(block % dimensions, "nFrequencies", 

       call MPAS_pool_get_array(velocity_solver, "dynamicsTimeStep", dyn

       call MPAS_pool_get_array(tracers_aggregate, "iceAreaCell", iceAre
       call MPAS_pool_get_array(tracers_aggregate, "iceVolumeCell", iceV

       call MPAS_pool_get_array(icestate, "iceAreaCategoryInitial", iceA

       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg
       call MPAS_pool_get_array(tracers, "floeSizeDist", floeSizeDist, 1

       call MPAS_pool_get_array(floe_size_distribution, "floeSizeBinLowe
       call MPAS_pool_get_array(floe_size_distribution, "floeSizeBinCent
       call MPAS_pool_get_array(floe_size_distribution, "dFloeSizeWaves"
       call MPAS_pool_get_array(floe_size_distribution, "floeSizeDiamete
       call MPAS_pool_get_array(wave_coupling, "waveSpectra", waveSpectr
       call MPAS_pool_get_array(wave_coupling, "waveFrequency", waveFreq
       call MPAS_pool_get_array(wave_coupling, "waveFreqBinWidth", waveF
       call MPAS_pool_get_array(wave_coupling, "significantWaveHeight", 

       setGetPhysicsTracers = .true.
       setGetBGCTracers     = config_use_column_biogeochemistry

       do iCell = 1, nCellsSolve
          dFloeSizeWaves(:,iCell) = c0
          floeSizeDiameter(iCell) = c0 

          call set_cice_tracer_array_category(block, ciceTracerObject, &
                 tracerArrayCategory, iCell, setGetPhysicsTracers, setGe

          call icepack_step_wavefracture(&
                  dt = dynamicsTimeStep, &
                  nfreq = nFrequencies, &
                  aice = iceAreaCell(iCell), &
                  vice = iceVolumeCell(iCell), &
                  aicen = iceAreaCategory(1,:,iCell), &
                  wave_spectrum = waveSpectra(:,iCell), &
                  wavefreq = waveFrequency(:), &
                  dwavefreq = waveFreqBinWidth(:), &
                  trcrn = tracerArrayCategory, &
                  d_afsd_wave = dFloeSizeWaves(:,iCell), &
                  wave_height = significantWaveHeight(iCell) )

          call get_cice_tracer_array_category(block, ciceTracerObject, &
                 tracerArrayCategory, iCell, setGetPhysicsTracers, setGe

          if (iceAreaCell(iCell) > 1.0e-11_RKIND) then 
             worka = c0
             workb = c0
             do iCategory=1,nCategories 
                do iFloeCategory=1,nFloeCategories
                   !worka = worka + (floeSizeDist(iFloeCategory, iCatego
                   !              * floeSizeBinCenter(iFloeCategory) &
                   !              * iceAreaCategory(1,iCategory,iCell) )
                   worka = worka + (floeSizeDist(iFloeCategory, iCategor
                                 * floeSizeBinCenter(iFloeCategory) &
                                 * iceAreaCategoryInitial(iCategory,iCel
                   workb = workb + ( floeSizeDist(iFloeCategory, iCatego
                                 * iceAreaCategoryInitial(iCategory,iCel
                enddo
             enddo
             !floeSizeDiameter(iCell) = c2*worka / iceAreaCell(iCell)
             if (workb > 1.0e-11_RKIND) floeSizeDiameter(iCell) = c2*wor
          endif

       enddo !iCell

!      call icepack_warnings_flush(nu_diag)
!      if (icepack_warnings_aborted()) call icedrv_system_abort(string=s
!          file=__FILE__, line=__LINE__)


       block => block % next
    enddo !do while
  end subroutine column_wavefracture        
  
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  column_ridging
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine column_ridging(domain)

    use icepack_intfc, only: &
         icepack_step_ridge

    use seaice_constants, only: &
         seaicePuny

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         icestate, &
         tracers, &
         tracers_aggregate, &
         ponds, &
         ocean_fluxes, &
         ocean_coupling, &
         ridging, &
         aerosols, &
         biogeochemistry, &
         initial, &
         velocity_solver

    ! configs
    logical, pointer :: &
         config_use_column_biogeochemistry, &
         config_use_zaerosols

    real(kind=RKIND), pointer :: &
         config_dt

    integer, pointer :: &
         config_dynamics_subcycle_number

    ! dimensions
    integer, pointer :: &
         nCellsSolve, &
         nCategories

    ! variables
    real(kind=RKIND), dimension(:), pointer :: &
         pondFreshWaterFlux, &
         oceanFreshWaterFlux, &
         oceanSaltFlux, &
         oceanHeatFlux, &
         seaFreezingTemperature, &
         iceAreaCell, &
         ridgeConvergence, &
         ridgeShear, &
         openWaterArea, &
         areaLossRidge, &
         areaGainRidge, &
         iceVolumeRidged, &
         openingRateRidge, &
         categoryThicknessLimits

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
         iCategory, &
         iBioTracers, &
         iBioData, &
         iBioLayers

    real(kind=RKIND), dimension(:,:), allocatable :: &
         oceanBioFluxesTemp

    logical, dimension(:), allocatable :: &
         newlyFormedIceLogical

    logical :: &
         setGetPhysicsTracers, &
         setGetBGCTracers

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
       call MPAS_pool_get_subpool(block % structs, "ocean_coupling", oce

       call MPAS_pool_get_config(block % configs, "config_dynamics_subcy
       call MPAS_pool_get_config(block % configs, "config_use_column_bio
       call MPAS_pool_get_config(block % configs, "config_use_zaerosols"
       call MPAS_pool_get_config(block % configs, "config_dt", config_dt

       call MPAS_pool_get_array(velocity_solver, "dynamicsTimeStep", dyn

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)

       call MPAS_pool_get_array(mesh, "indexToCellID", indexToCellID)

       call MPAS_pool_get_array(tracers_aggregate, "iceAreaCell", iceAre

       call MPAS_pool_get_array(icestate, "openWaterArea", openWaterArea

       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg
       call MPAS_pool_get_array(tracers, "iceVolumeCategory", iceVolumeC
       call MPAS_pool_get_array(tracers, "snowVolumeCategory", snowVolum

       call MPAS_pool_get_array(ocean_coupling, "seaFreezingTemperature"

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

       call MPAS_pool_get_array(initial, "categoryThicknessLimits", cate

       ! newly formed ice
       allocate(newlyFormedIceLogical(nCategories))

       setGetPhysicsTracers = .true.
       setGetBGCTracers     = (config_use_column_biogeochemistry .or. co

       allocate(oceanBioFluxesTemp(ciceTracerObject % nBioTracers,nCells

       do iCell = 1, nCellsSolve

          ! newly formed ice
          do iCategory = 1, nCategories
             newlyFormedIceLogical(iCategory) = (newlyFormedIce(iCategor
          enddo ! iCategory

          ! set the category tracer array
          call set_cice_tracer_array_category(block, ciceTracerObject, &
                 tracerArrayCategory, iCell, setGetPhysicsTracers, setGe

          oceanBioFluxesTemp(:,iCell) = 0.0_RKIND

          call icepack_step_ridge(&
               dt=dynamicsTimeStep, &
               ndtd=config_dynamics_subcycle_number, &
               hin_max=categoryThicknessLimits, & ! hin_max, dimension(0
               rdg_conv=ridgeConvergence(iCell), &
               rdg_shear=ridgeShear(iCell), &
               aicen=iceAreaCategory(1,:,iCell), &
               trcrn=tracerArrayCategory, &              ! trcrn, dimens
               vicen=iceVolumeCategory(1,:,iCell), &
               vsnon=snowVolumeCategory(1,:,iCell), &
               aice0=openWaterArea(iCell), &
               trcr_depend=ciceTracerObject % parentIndex, & ! trcr_depe
               trcr_base=ciceTracerObject % firstAncestorMask, & ! trcr_
               n_trcr_strata=ciceTracerObject % ancestorNumber, & ! n_tr
               nt_strata=ciceTracerObject % ancestorIndices, & ! nt_stra
               dardg1dt=areaLossRidge(iCell), &
               dardg2dt=areaGainRidge(iCell), &
               dvirdgdt=iceVolumeRidged(iCell), &
               opening=openingRateRidge(iCell), &
               fpond=pondFreshWaterFlux(iCell), &
               fresh=oceanFreshWaterFlux(iCell), &
               fhocn=oceanHeatFlux(iCell), &
               faero_ocn=oceanAerosolFlux(:,iCell), & ! DC no fiso_ocn a
               aparticn=ridgeParticipationFunction(:,iCell), &
               krdgn=ratioRidgeThicknessToIce(:,iCell), &
               aredistn=fractionNewRidgeArea(:,iCell), &
               vredistn=fractionNewRidgeVolume(:,iCell), &
               dardg1ndt=areaLossRidgeCategory(:,iCell), &
               dardg2ndt=areaGainRidgeCategory(:,iCell), &
               dvirdgndt=iceVolumeRidgedCategory(:,iCell), &
               araftn=raftingIceArea(:,iCell), &
               vraftn=raftingIceVolume(:,iCell), &
               aice=iceAreaCell(iCell), &
               fsalt=oceanSaltFlux(iCell), &
               first_ice=newlyFormedIceLogical(:), &
               flux_bio=oceanBioFluxesTemp(:,iCell), &
               Tf=seaFreezingTemperature(iCell))

          ! update
          do iCategory = 1, nCategories
             newlyFormedIce(iCategory,iCell) = 0
             if (newlyFormedIceLogical(iCategory)) newlyFormedIce(iCateg
          enddo ! iCategory

          do iBioTracers = 1, ciceTracerObject % nBioTracers
             oceanBioFluxes(iBioTracers,iCell) = oceanBioFluxes(iBioTrac
          enddo

          ! get category tracer array
          call get_cice_tracer_array_category(block, ciceTracerObject, &
                 tracerArrayCategory, iCell, setGetPhysicsTracers, setGe

          call seaice_icepack_write_warnings(icepack_warnings_aborted())
       enddo ! iCell

       ! newly formed ice
       deallocate(newlyFormedIceLogical)
       deallocate(oceanBioFluxesTemp)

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

  subroutine column_biogeochemistry(domain)

    use icepack_intfc, only: &
         icepack_biogeochemistry, &
         icepack_load_ocean_bio_array, &
         icepack_warnings_clear

    use seaice_constants, only: &
         seaicePuny, &
         microgramsPerKilograms, &
         gramsIronPerMolIron

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         biogeochemistry, &
         diagnostics_biogeochemistry, &
         icestate, &
         tracers, &
         shortwave, &
         melt_growth_rates, &
         ocean_coupling, &
         atmos_coupling, &
         atmos_forcing, &
         initial

    ! configs
    real(kind=RKIND), pointer :: &
         config_dt

    logical, pointer :: &
         config_use_brine, &
         config_use_skeletal_biochemistry, &
         config_use_column_biogeochemistry, &
         config_use_zaerosols, &
         config_use_vertical_tracers, &
         config_use_atm_dust_file, &
         config_use_iron_solubility_file

    ! dimensions
    integer, pointer :: &
         nCellsSolve, &
         nCategories, &
         nzAerosols, &
         nBioLayersP1, &
         nAlgae, &
         maxBCType, &
         maxDustType, &
         maxAerosolType

    ! variables

    real(kind=RKIND), dimension(:), pointer :: &
         netNitrateUptake, &
         netAmmoniumUptake, &
         netSpecificAlgalGrowthRate, &
         primaryProduction, &
         netBrineHeight, &
         seaSurfaceTemperature, &
         seaSurfaceSalinity, &
         seaFreezingTemperature, &
         snowfallRate, &
         totalSkeletalAlgae, &
         oceanNitrateConc, &
         oceanSilicateConc, &
         oceanAmmoniumConc, &
         oceanDMSConc, &
         oceanDMSPConc, &
         oceanHumicsConc, &
         openWaterArea, &
         totalChlorophyll, &
         IRON_Zolubility_wet, &
         IRON_Zolubility_dry, &
         IRON_in_duzt_fraction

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
         oceanBioConcentrationsInUse, &
         oceanBioToIceInUse, &
         totalVerticalBiologyIce, &
         totalVerticalBiologySnow, &
         penetratingShortwaveFlux, &
         basalIceMeltCategory, &
         surfaceIceMeltCategory, &
         congelationCategory, &
         snowiceFormationCategory, &
         snowMeltCategory, &
         initialSalinityProfile, &
         atmosBioFluxes, &
         atmosBlackCarbonFlux, &
         atmosDustFlux, &
         atmosWetDustFlux, &
         atmosDryDustFlux, &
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
         skeletalAlgaeConc, &
         oceanBioFluxesCategory, &
         brineFraction

    real(kind=RKIND), dimension(:,:), pointer :: &
         bgridTemperatureIceCell, &
         bgridSalinityIceCell, &
         bgridPorosityIceCell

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
         iBioLayers, &
         iWarning, &
         nWarnings

    ! test carbon conservation
    real(kind=RKIND), dimension(:,:), allocatable :: &
         totalCarbonCatFinal, &
         totalCarbonCatInitial, &
         totalCarbonCatFlux, &
         brineHeightCatInitial, &
         brineHeightCatFinal

    real(kind=RKIND), dimension(:), allocatable :: &
         totalCarbonFinal, &
         totalCarbonInitial, &
         totalCarbonFlux

    real(kind=RKIND) :: &
         errorCheck

    logical, dimension(:), allocatable :: &
         newlyFormedIceLogical

    logical :: &
         abortFlag, &
         setGetPhysicsTracers, &
         setGetBGCTracers, &
         checkCarbon

    character(len=strKIND) :: &
         abortMessage, &
         abortLocation

    real(kind=RKIND), dimension(:), allocatable :: &
         carbonError

    real(kind=RKIND), parameter :: &
         accuracy = 1.0e-13_RKIND

    ! test carbon conservation
    checkCarbon = .false.

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "icestate", icestate)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "biogeochemistry", bi
       call MPAS_pool_get_subpool(block % structs, "diagnostics_biogeoch
       call MPAS_pool_get_subpool(block % structs, "shortwave", shortwav
       call MPAS_pool_get_subpool(block % structs, "atmos_coupling", atm
       call MPAS_pool_get_subpool(block % structs, "atmos_forcing", atmo
       call MPAS_pool_get_subpool(block % structs, "melt_growth_rates", 
       call MPAS_pool_get_subpool(block % structs, "ocean_coupling", oce
       call MPAS_pool_get_subpool(block % structs, "initial", initial)

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)
       call MPAS_pool_get_dimension(mesh, "nzAerosols", nzAerosols)
       call MPAS_pool_get_dimension(mesh, "nBioLayersP1", nBioLayersP1)
       call MPAS_pool_get_dimension(mesh, "nAlgae", nAlgae)
       call MPAS_pool_get_dimension(mesh, "maxBCType", maxBCType)
       call MPAS_pool_get_dimension(mesh, "maxDustType", maxDustType)

       call MPAS_pool_get_array(mesh, "indexToCellID", indexToCellID)

       call MPAS_pool_get_config(block % configs, "config_dt", config_dt
       call MPAS_pool_get_config(block % configs, "config_use_brine", co
       call MPAS_pool_get_config(block % configs, "config_use_skeletal_b
       call MPAS_pool_get_config(block % configs, "config_use_column_bio
       call MPAS_pool_get_config(block % configs, "config_use_zaerosols"
       call MPAS_pool_get_config(block % configs, "config_use_vertical_t
       call MPAS_pool_get_config(block % configs, "config_use_atm_dust_f
       call MPAS_pool_get_config(block % configs, "config_use_iron_solub

       call MPAS_pool_get_array(biogeochemistry, "newlyFormedIce", newly
       call MPAS_pool_get_array(biogeochemistry, "netNitrateUptake", net
       call MPAS_pool_get_array(biogeochemistry, "netAmmoniumUptake", ne
       call MPAS_pool_get_array(biogeochemistry, "totalChlorophyll", tot
       call MPAS_pool_get_array(biogeochemistry, "netSpecificAlgalGrowth
       call MPAS_pool_get_array(biogeochemistry, "primaryProduction", pr
       call MPAS_pool_get_array(biogeochemistry, "netBrineHeight", netBr
       call MPAS_pool_get_array(biogeochemistry, "brineBottomChange", br
       call MPAS_pool_get_array(biogeochemistry, "brineTopChange", brine
       call MPAS_pool_get_array(biogeochemistry, "bioPorosity", bioPoros
       call MPAS_pool_get_array(biogeochemistry, "bioDiffusivity", bioDi
       call MPAS_pool_get_array(biogeochemistry, "bioPermeability", bioP
       call MPAS_pool_get_array(biogeochemistry, "bioShortwaveFlux", bio
       call MPAS_pool_get_array(biogeochemistry, "bioShortwaveFluxCell",
       call MPAS_pool_get_array(biogeochemistry, "darcyVelocityBio", dar
       call MPAS_pool_get_array(biogeochemistry, "snowIceBioFluxes", sno
       call MPAS_pool_get_array(biogeochemistry, "atmosIceBioFluxes", at
       call MPAS_pool_get_array(biogeochemistry, "oceanBioConcentrations
       call MPAS_pool_get_array(biogeochemistry, "oceanBioConcentrations
       call MPAS_pool_get_array(biogeochemistry, "oceanBioToIceInUse", o
       call MPAS_pool_get_array(biogeochemistry, "totalVerticalBiologyIc
       call MPAS_pool_get_array(biogeochemistry, "totalVerticalBiologySn
       call MPAS_pool_get_array(biogeochemistry, "atmosBioFluxes", atmos
       call MPAS_pool_get_array(biogeochemistry, "atmosBlackCarbonFlux",
       call MPAS_pool_get_array(biogeochemistry, "atmosDustFlux", atmosD
       call MPAS_pool_get_array(biogeochemistry, "atmosWetDustFlux", atm
       call MPAS_pool_get_array(biogeochemistry, "atmosDryDustFlux", atm
       call MPAS_pool_get_array(biogeochemistry, "oceanBioFluxes", ocean
       call MPAS_pool_get_array(biogeochemistry, "oceanBioFluxesCategory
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

       call MPAS_pool_get_array(diagnostics_biogeochemistry, "bgridPoros
       call MPAS_pool_get_array(diagnostics_biogeochemistry, "bgridSalin
       call MPAS_pool_get_array(diagnostics_biogeochemistry, "bgridTempe

       call MPAS_pool_get_array(ocean_coupling, "seaSurfaceTemperature",
       call MPAS_pool_get_array(ocean_coupling, "seaSurfaceSalinity", se
       call MPAS_pool_get_array(ocean_coupling, "seaFreezingTemperature"

       call MPAS_pool_get_array(atmos_coupling, "snowfallRate", snowfall

       call MPAS_pool_get_array(atmos_forcing, "IRON_Zolubility_wet", IR
       call MPAS_pool_get_array(atmos_forcing, "IRON_Zolubility_dry", IR
       call MPAS_pool_get_array(atmos_forcing, "IRON_in_duzt_fraction", 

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
       call MPAS_pool_get_array(tracers, "brineFraction", brineFraction,

       ! newly formed ice
       allocate(newlyFormedIceLogical(nCategories))
       allocate(brineHeightCatInitial(nCategories,nCellsSolve))

       if (checkCarbon) then
          allocate(carbonError(nCellsSolve))
          allocate(totalCarbonCatFinal(nCategories,nCellsSolve))
          allocate(totalCarbonCatInitial(nCategories,nCellsSolve))
          allocate(totalCarbonCatFlux(nCategories,nCellsSolve))
          allocate(brineHeightCatFinal(nCategories,nCellsSolve))
          allocate(totalCarbonFinal(nCellsSolve))
          allocate(totalCarbonInitial(nCellsSolve))
          allocate(totalCarbonFlux(nCellsSolve))
       else
          allocate(carbonError(1))
          allocate(totalCarbonCatFinal(1,1))
          allocate(totalCarbonCatInitial(1,1))
          allocate(totalCarbonCatFlux(1,1))
          allocate(brineHeightCatFinal(1,1))
          allocate(totalCarbonFinal(1))
          allocate(totalCarbonInitial(1))
          allocate(totalCarbonFlux(1))
        endif

       brineHeightCatInitial(:,:) = 0.0_RKIND
       carbonError(:) = 0.0_RKIND
       totalCarbonCatFinal(:,:) = 0.0_RKIND
       totalCarbonCatInitial(:,:) = 0.0_RKIND
       totalCarbonCatFlux(:,:) = 0.0_RKIND
       brineHeightCatFinal(:,:) = 0.0_RKIND
       totalCarbonFinal(:) = 0.0_RKIND
       totalCarbonInitial(:) = 0.0_RKIND
       totalCarbonFlux(:) = 0.0_RKIND

       setGetPhysicsTracers = .true.
       setGetBGCTracers     = (config_use_column_biogeochemistry .or. co

       atmosBioFluxes(:,:) = 0.0_RKIND
       oceanBioConcentrationsInUse(:,:) = 0.0_RKIND
       oceanBioToIceInUse(:,:) = 0.0_RKIND

       !$offomp parallel do default(shared) private(iCategory,iBioTracer
       !$offomp& firstprivate(atmosBioFluxes,atmosBlackCarbonFlux, &
       !$offomp& totalCarbonCatInitial, totalCarbonCatFinal, &
       !$offomp& totalCarbonInitial, totalCarbonFinal, totalCarbonFlux, 
       !$offomp& atmosDustFlux, bioShortwaveFluxCell, newlyFormedIce)
       !
       do iCell = 1, nCellsSolve
          ! newly formed ice
          do iCategory = 1, nCategories
             newlyFormedIceLogical(iCategory) = (newlyFormedIce(iCategor
             brineHeightCatInitial(iCategory,iCell) = brineFraction(1,iC
                iceVolumeCategoryInitial(iCategory,iCell)/(iceAreaCatego
          enddo ! iCategory

          !update ocean concentrations fields and atmospheric fluxes int

#ifdef coupled
          call icepack_load_ocean_bio_array(&
                  nit=oceanNitrateConc(iCell), &
                  amm=oceanAmmoniumConc(iCell), &
                  sil=oceanSilicateConc(iCell), &
                  dmsp=oceanDMSPConc(iCell), &
                  dms=oceanDMSConc(iCell), &
                  algalN=oceanAlgaeConc(:,iCell), &
                  doc=oceanDOCConc(:,iCell), &
                  don=oceanDONConc(:,iCell), &
                  dic=oceanDICConc(:,iCell), &
                  fed=oceanDissolvedIronConc(:,iCell), &
                  fep=oceanParticulateIronConc(:,iCell), &
                  zaeros=oceanZAerosolConc(:,iCell), &
                  ocean_bio_all=oceanBioConcentrations(:,iCell), &
                  hum=oceanHumicsConc(iCell))
#else
          do iBioTracers = 1, maxBCType
             atmosBlackCarbonFlux(iBioTracers,iCell) =  1.e-12_RKIND
          enddo
          if (.not. config_use_atm_dust_file) then
             do iBioTracers = 1, maxDustType
                atmosDustFlux(iBioTracers,iCell) =  1.e-13_RKIND
                atmosWetDustFlux(iBioTracers,iCell) =  1.e-13_RKIND * 0.
                atmosDryDustFlux(iBioTracers,iCell) =  1.e-13_RKIND * 0.
             enddo
          endif
#endif
          if (config_use_zaerosols) then
             indexj = ciceTracerObject % index_verticalAerosolsConcLayer
             do iBioTracers = 1, maxBCType
                atmosBioFluxes(indexj -1 + iBioTracers,iCell) = atmosBla
             enddo
             do iBioTracers = maxBCType + 1, nzAerosols
                atmosBioFluxes(indexj -1 + iBioTracers, iCell) = atmosDu
             enddo
             indexj = ciceTracerObject % index_dissolvedIronConcLayer(1)
             if (config_use_iron_solubility_file) then
                atmosBioFluxes(indexj,iCell) = 0.0_RKIND
                do iBioTracers = maxBCType + 1, nzAerosols
                   atmosBioFluxes(indexj,iCell) = atmosBioFluxes(indexj,
                      (atmosWetDustFlux(iBioTracers-maxBCType,iCell) * I
                      atmosDryDustFlux(iBioTracers-maxBCType,iCell) * IR
                      IRON_in_duzt_fraction(iCell) * microgramsPerKilogr
                end do
             end if
          endif

          do iBioTracers = 1, ciceTracerObject % nBioTracers
             iBioData = ciceTracerObject % index_LayerIndexToDataArray(i
             oceanBioConcentrationsInUse(iBioTracers,iCell) =  oceanBioC
          enddo ! iBioTracers

          call set_cice_tracer_array_category(block, ciceTracerObject, &
               tracerArrayCategory, iCell, setGetPhysicsTracers, setGetB

          if (checkCarbon) then
             call seaice_total_carbon_content_category(block,&
             totalCarbonCatInitial(:,iCell),iceAreaCategoryInitial(:,:),
             totalCarbonInitial(iCell) = 0.0_RKIND
             do iCategory = 1, nCategories
                totalCarbonInitial(iCell) = totalCarbonInitial(iCell) + 
             enddo
            endif

          ! code abort
          abortFlag = .false.
          abortMessage = ""

          call icepack_warnings_clear()
          call icepack_biogeochemistry(&
               dt=config_dt, &
               upNO=netNitrateUptake(iCell), &
               upNH=netAmmoniumUptake(iCell), &
               iDi=bioDiffusivity(:,:,iCell), &
               iki=bioPermeability(:,:,iCell), &
               zfswin=bioShortwaveFlux(:,:,iCell), &
               darcy_V=darcyVelocityBio(:,iCell), &
               grow_net=netSpecificAlgalGrowthRate(iCell), &
               PP_net=primaryProduction(iCell), &
               hbri=netBrineHeight(iCell), &
               dhbr_bot=brineBottomChange(:,iCell), &
               dhbr_top=brineTopChange(:,iCell), &
               Zoo=verticalNitrogenLosses(:,:,iCell), &
               fbio_snoice=snowIceBioFluxes(:,iCell), &
               fbio_atmice=atmosIceBioFluxes(:,iCell), &
               ocean_bio_dh=oceanBioToIceInUse(:,iCell), &
               ocean_bio=oceanBioConcentrationsInUse(:,iCell), &
               first_ice=newlyFormedIceLogical(:), &
               fswpenln=shortwaveLayerPenetration(:,:,iCell), &
               bphi=bioPorosity(:,:,iCell), &
               bTiz=bioTemperature(:,:,iCell), &
               ice_bio_net=totalVerticalBiologyIce(:,iCell), &
               snow_bio_net=totalVerticalBiologySnow(:,iCell), &
               totalChla=totalChlorophyll(iCell), &
               fswthrun=penetratingShortwaveFlux(:,iCell), &
               meltbn=basalIceMeltCategory(:,iCell), &
               melttn=surfaceIceMeltCategory(:,iCell), &
               congeln=congelationCategory(:,iCell), &
               snoicen=snowiceFormationCategory(:,iCell), &
               sst=seaSurfaceTemperature(iCell), &
               sss=seaSurfaceSalinity(iCell), &
               Tf=seaFreezingTemperature(iCell), &
               fsnow=snowfallRate(iCell), &
               meltsn=snowMeltCategory(:,iCell), &
               hin_old=iceThicknessCategoryInitial(:,iCell), &
               flux_bio=oceanBioFluxes(:,iCell), &
               flux_bio_atm=atmosBioFluxes(:,iCell), &
               aicen_init=iceAreaCategoryInitial(:,iCell), &
               vicen_init=iceVolumeCategoryInitial(:,iCell), &
               aicen=iceAreaCategory(1,:,iCell), &
               vicen=iceVolumeCategory(1,:,iCell), &
               vsnon=snowVolumeCategory(1,:,iCell), &
               aice0=openWaterArea(iCell), &
               trcrn=tracerArrayCategory, &
               vsnon_init=snowVolumeCategoryInitial(:,iCell), &
               flux_bion=oceanBioFluxesCategory(:,:,iCell), &
               bioPorosityIceCell=bgridPorosityIceCell(:,iCell), &
               bioSalinityIceCell=bgridSalinityIceCell(:,iCell), &
               bioTemperatureIceCell=bgridTemperatureIceCell(:,iCell))

          abortFlag = icepack_warnings_aborted()

          call get_cice_tracer_array_category(block, ciceTracerObject, &
             tracerArrayCategory, iCell, setGetPhysicsTracers, setGetBGC

          if (config_use_vertical_tracers) &
             call define_total_biogeochemistry_array_cell(block, ciceTra
             totalVerticalBiologySnow(:,iCell), iCell)

          if (checkCarbon) then
            call seaice_total_carbon_content_category(block,totalCarbonC
            call seaice_ocean_carbon_flux(block,totalCarbonCatFlux(:,iCe
            totalCarbonFinal(iCell) = 0.0_RKIND
            totalCarbonFlux(iCell) = 0.0_RKIND
            do iCategory = 1, nCategories
               totalCarbonFinal(iCell) = totalCarbonFinal(iCell) + total
               totalCarbonFlux(iCell) = totalCarbonFlux(iCell) + totalCa
            enddo
            carbonError(iCell) = (totalCarbonFinal(iCell) - totalCarbonI
            errorCheck = max(accuracy,accuracy*abs(totalCarbonFlux(iCell

            if (abs(carbonError(iCell)) >  errorCheck) then
                  do iCategory = 1,nCategories
                     if (iceAreaCategory(1,iCategory,iCell) > seaicePuny
                     brineHeightCatFinal(iCategory,iCell) = brineFractio
                     iceVolumeCategory(1,iCategory,iCell)/(iceAreaCatego
                     call mpas_log_write("column_biogeochemistry, carbon
                     call mpas_log_write("iCell: $i", messageType=MPAS_L
                     call mpas_log_write("iCategory: $i", messageType=MP
                     call mpas_log_write("carbonError: $r", messageType=
                     call mpas_log_write("carbonError*iceAreaCategory: $
                     call mpas_log_write("iceAreaCategory: $r", messageT
                     call mpas_log_write("iceAreaCategoryInitial: $r", m
                     call mpas_log_write("totalCarbonCatInitial(iCategor
                     call mpas_log_write("totalCarbonCatFinal(iCategory,
                     call mpas_log_write("totalCarbonCatFlux(iCategory,i
                     call mpas_log_write("brineHeightCatInitial(iCategor
                     call mpas_log_write("brineHeightCatFinal(iCategory,
                     call mpas_log_write("iceAreaCategory(1,iCategory,iC
                  end if
               enddo            !categories
            endif               ! carbonError
         endif                  ! checkCarbon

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

          ! code abort
          if (abortFlag) then
             call mpas_log_write("column_biogeochemistry: "//trim(abortM
             call mpas_log_write("iCell: $i", messageType=MPAS_LOG_ERR, 
          endif

          call seaice_icepack_write_warnings(abortFlag)

       enddo ! iCell

       call seaice_critical_error_write_block(domain, block, abortFlag)
       call seaice_check_critical_error(domain, abortFlag)

       deallocate(totalCarbonCatFinal)
       deallocate(totalCarbonCatInitial)
       deallocate(totalCarbonCatFlux)
       deallocate(brineHeightCatFinal)
       deallocate(totalCarbonFinal)
       deallocate(totalCarbonInitial)
       deallocate(totalCarbonFlux)
       deallocate(carbonError)

       deallocate(brineHeightCatInitial)
       deallocate(newlyFormedIceLogical)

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
    case ("noleap")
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
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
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
    call seaice_icepack_aggregate(domain)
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
!  seaice_icepack_aggregate
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_icepack_aggregate(domain)

    use icepack_intfc, only: icepack_aggregate

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         tracers, &
         tracers_aggregate, &
         icestate, &
         ocean_coupling

    logical, pointer :: &
         config_use_column_biogeochemistry, &
         config_use_zaerosols

    real(kind=RKIND), dimension(:), pointer :: &
         iceAreaCell, &
         iceVolumeCell, &
         snowVolumeCell, &
         openWaterArea, &
         seaFreezingTemperature

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         iceAreaCategory, &
         iceVolumeCategory, &
         snowVolumeCategory

    integer :: &
         iCell

    integer, pointer :: &
         nCellsSolve

    integer, dimension(:), pointer :: &
         indexToCellID

    logical :: &
         setGetPhysicsTracers, &
         setGetBGCTracers

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "icestate", icestate)
       call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", 
       call MPAS_pool_get_subpool(block % structs, "ocean_coupling", oce

       call MPAS_pool_get_config(block % configs, "config_use_column_bio
       call MPAS_pool_get_config(block % configs, "config_use_zaerosols"

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_array(mesh, "indexToCellID", indexToCellID)

       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg
       call MPAS_pool_get_array(tracers, "iceVolumeCategory", iceVolumeC
       call MPAS_pool_get_array(tracers, "snowVolumeCategory", snowVolum

       call MPAS_pool_get_array(tracers_aggregate, "iceAreaCell", iceAre
       call MPAS_pool_get_array(tracers_aggregate, "iceVolumeCell", iceV
       call MPAS_pool_get_array(tracers_aggregate, "snowVolumeCell", sno

       call MPAS_pool_get_array(icestate, "openWaterArea", openWaterArea

       call MPAS_pool_get_array(ocean_coupling, "seaFreezingTemperature"

       setGetPhysicsTracers = .true.
       setGetBGCTracers     = (config_use_column_biogeochemistry .or. co

       do iCell = 1, nCellsSolve

          ! set the category tracer array
          call set_cice_tracer_array_category(block, ciceTracerObject, &
               tracerArrayCategory, iCell, setGetPhysicsTracers, setGetB

          call icepack_aggregate(                    &
               iceAreaCategory(1,:,iCell),           &
               tracerArrayCategory,                  & ! trcrn
               iceVolumeCategory(1,:,iCell),         &
               snowVolumeCategory(1,:,iCell),        &
               iceAreaCell(iCell),                   &
               tracerArrayCell,                      & ! trcr
               iceVolumeCell(iCell),                 &
               snowVolumeCell(iCell),                &
               openWaterArea(iCell),                 &
               ciceTracerObject % parentIndex,       & ! trcr_depend
               ciceTracerObject % firstAncestorMask, & ! trcr_base
               ciceTracerObject % ancestorNumber,    & ! n_trcr_strata
               ciceTracerObject % ancestorIndices,   & ! nt_strata
               seaFreezingTemperature(iCell))          ! Tf

          ! set the cell tracer array
          call get_cice_tracer_array_cell(block, ciceTracerObject, &
               tracerArrayCell, iCell, setGetPhysicsTracers, setGetBGCTr

       enddo ! iCell

       block => block % next
    end do

    call seaice_icepack_write_warnings(icepack_warnings_aborted())

  end subroutine seaice_icepack_aggregate

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_icepack_aggregate_simple
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_icepack_aggregate_simple(domain)

    type(domain_type), intent(inout) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         mesh, &
         tracers, &
         tracers_aggregate, &
         icestate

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
         iCell, &
         iCategory

    integer, pointer :: &
         nCellsSolve, &
         nCategories

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_subpool(block % structs, "icestate", icestate)
       call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", 

       call MPAS_pool_get_dimension(mesh, "nCellsSolve", nCellsSolve)
       call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)

       call MPAS_pool_get_array(tracers, "iceAreaCategory", iceAreaCateg
       call MPAS_pool_get_array(tracers, "iceVolumeCategory", iceVolumeC
       call MPAS_pool_get_array(tracers, "snowVolumeCategory", snowVolum

       call MPAS_pool_get_array(tracers_aggregate, "iceAreaCell", iceAre
       call MPAS_pool_get_array(tracers_aggregate, "iceVolumeCell", iceV
       call MPAS_pool_get_array(tracers_aggregate, "snowVolumeCell", sno

       call MPAS_pool_get_array(icestate, "openWaterArea", openWaterArea

       do iCell = 1, nCellsSolve

          iceAreaCell(iCell)   = 0.0_RKIND
          iceVolumeCell(iCell) = 0.0_RKIND

          do iCategory = 1, nCategories

             iceAreaCell(iCell)   = iceAreaCell(iCell)   + iceAreaCatego
             iceVolumeCell(iCell) = iceVolumeCell(iCell) + iceVolumeCate

          enddo ! iCategory

          openWaterArea(iCell) = 1.0_RKIND - iceAreaCell(iCell)

       enddo ! iCell

       block => block % next
    end do

  end subroutine seaice_icepack_aggregate_simple

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_icepack_coupling_prep
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_icepack_coupling_prep(domain)

    use seaice_constants, only: &
         seaicePuny, &
         seaiceDensityFreshwater

    type(domain_type) :: domain

    type(block_type), pointer :: block

    logical, pointer :: &
         config_use_ocean_mixed_layer, &
         config_include_pond_freshwater_feedback, &
         config_use_column_biogeochemistry, &
         config_use_zaerosols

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
         oceanDustIronFlux, &
         oceanBlackCarbonFlux, &
         totalOceanCarbonFlux, &
         oceanNitrateFluxArea, &
         oceanSilicateFluxArea, &
         oceanAmmoniumFluxArea, &
         oceanDMSFluxArea, &
         oceanDMSPpFluxArea, &
         oceanDMSPdFluxArea, &
         oceanHumicsFluxArea, &
         oceanDustIronFluxArea, &
         oceanBlackCarbonFluxArea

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
         oceanDissolvedIronFlux, &
         oceanAlgaeFluxArea, &
         oceanDOCFluxArea, &
         oceanDICFluxArea, &
         oceanDONFluxArea, &
         oceanParticulateIronFluxArea, &
         oceanDissolvedIronFluxArea

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         iceAreaCategory

    real(kind=RKIND), pointer :: &
         config_dt

    real(kind=RKIND), pointer :: &
         config_ratio_C_to_N_diatoms, &
         config_ratio_C_to_N_small_plankton, &
         config_ratio_C_to_N_phaeocystis, &
         config_ratio_C_to_N_proteins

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
         ratio_C_to_N

    real(kind=RKIND), dimension(:), allocatable :: &
         oceanBioFluxesAll

    call MPAS_pool_get_config(domain % configs, "config_use_ocean_mixed_
    call MPAS_pool_get_config(domain % configs, "config_dt", config_dt)
    call MPAS_pool_get_config(domain % configs, "config_include_pond_fre
    call MPAS_pool_get_config(domain % configs, "config_use_column_bioge
    call MPAS_pool_get_config(domain % configs, "config_use_zaerosols", 
    call MPAS_pool_get_config(domain % configs, "config_ratio_C_to_N_dia
    call MPAS_pool_get_config(domain % configs, "config_ratio_C_to_N_sma
    call MPAS_pool_get_config(domain % configs, "config_ratio_C_to_N_pha
    call MPAS_pool_get_config(domain % configs, "config_ratio_C_to_N_pro

    if (config_use_ocean_mixed_layer) &
         call seaice_icepack_ocean_mixed_layer(domain)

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
       call MPAS_pool_get_array(biogeochemistry, "oceanBlackCarbonFlux",
       call MPAS_pool_get_array(biogeochemistry, "oceanBioFluxes", ocean
       call MPAS_pool_get_array(biogeochemistry, "oceanAlgaeFlux", ocean
       call MPAS_pool_get_array(biogeochemistry, "oceanDOCFlux", oceanDO
       call MPAS_pool_get_array(biogeochemistry, "oceanDICFlux", oceanDI
       call MPAS_pool_get_array(biogeochemistry, "oceanDONFlux", oceanDO
       call MPAS_pool_get_array(biogeochemistry, "oceanParticulateIronFl
       call MPAS_pool_get_array(biogeochemistry, "oceanDissolvedIronFlux
       call MPAS_pool_get_array(biogeochemistry, "totalOceanCarbonFlux",

       call MPAS_pool_get_array(biogeochemistry, "oceanNitrateFluxArea",
       call MPAS_pool_get_array(biogeochemistry, "oceanSilicateFluxArea"
       call MPAS_pool_get_array(biogeochemistry, "oceanAmmoniumFluxArea"
       call MPAS_pool_get_array(biogeochemistry, "oceanDMSFluxArea", oce
       call MPAS_pool_get_array(biogeochemistry, "oceanDMSPpFluxArea", o
       call MPAS_pool_get_array(biogeochemistry, "oceanDMSPdFluxArea", o
       call MPAS_pool_get_array(biogeochemistry, "oceanHumicsFluxArea", 
       call MPAS_pool_get_array(biogeochemistry, "oceanDustIronFluxArea"
       call MPAS_pool_get_array(biogeochemistry, "oceanBlackCarbonFluxAr
       call MPAS_pool_get_array(biogeochemistry, "oceanAlgaeFluxArea", o
       call MPAS_pool_get_array(biogeochemistry, "oceanDOCFluxArea", oce
       call MPAS_pool_get_array(biogeochemistry, "oceanDICFluxArea", oce
       call MPAS_pool_get_array(biogeochemistry, "oceanDONFluxArea", oce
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

       allocate(ratio_C_to_N(3))

       ratio_C_to_N(1) = config_ratio_C_to_N_diatoms
       ratio_C_to_N(2) = config_ratio_C_to_N_small_plankton
       ratio_C_to_N(3) = config_ratio_C_to_N_phaeocystis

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

           oceanBioFluxesAll(:)              = 0.0_RKIND

           if (config_use_column_biogeochemistry .or. config_use_zaeroso

              totalOceanCarbonFlux(iCell)       = 0.0_RKIND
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
              oceanBlackCarbonFlux(iCell)       = 0.0_RKIND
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
                  oceanAlgaeFluxArea(iBioTracers,iCell) = oceanBioFluxes
                  totalOceanCarbonFlux(iCell) = totalOceanCarbonFlux(iCe
                      oceanAlgaeFlux(iBioTracers,iCell) * ratio_C_to_N(i
              enddo

              ! Nitrate
              iBioData = iBioData+1
              oceanNitrateFlux(iCell) = oceanBioFluxesAll(iBioData)
              oceanNitrateFluxArea(iCell) = oceanBioFluxesAll(iBioData)

              ! Polysaccharids and Lipids
              do iBioTracers = 1, maxDOCType
                  iBioData = iBioData+1
                  oceanDOCFlux(iBioTracers,iCell) = oceanBioFluxesAll(iB
                  oceanDOCFluxArea(iBioTracers,iCell) = oceanBioFluxesAl
                  totalOceanCarbonFlux(iCell) = totalOceanCarbonFlux(iCe
                      oceanDOCFlux(iBioTracers,iCell)
              enddo

              ! DIC
              do iBioTracers = 1, maxDICType
                  iBioData = iBioData+1
                  oceanDICFlux(iBioTracers,iCell) = oceanBioFluxesAll(iB
                  oceanDICFluxArea(iBioTracers,iCell) = oceanBioFluxesAl
                  totalOceanCarbonFlux(iCell) = totalOceanCarbonFlux(iCe
                      oceanDICFlux(iBioTracers,iCell)
              enddo

              ! Chlorophyll (not saved)
              iBioData = iBioData+maxAlgaeType

              ! Ammonium
              iBioData = iBioData+1
              oceanAmmoniumFlux(iCell) = oceanBioFluxesAll(iBioData)
              oceanAmmoniumFluxArea(iCell) = oceanBioFluxesAll(iBioData)

              ! Silicate
              iBioData = iBioData+1
              oceanSilicateFlux(iCell) = oceanBioFluxesAll(iBioData)
              oceanSilicateFluxArea(iCell) = oceanBioFluxesAll(iBioData)

              ! DMSPp
              iBioData = iBioData+1
              oceanDMSPpFlux(iCell) = oceanBioFluxesAll(iBioData)
              oceanDMSPpFluxArea(iCell) = oceanBioFluxesAll(iBioData)

              ! DMSPd
              iBioData = iBioData+1
              oceanDMSPdFlux(iCell) = oceanBioFluxesAll(iBioData)
              oceanDMSPdFluxArea(iCell) = oceanBioFluxesAll(iBioData)

              ! DMS
              iBioData = iBioData+1
              oceanDMSFlux(iCell) = oceanBioFluxesAll(iBioData)
              oceanDMSFluxArea(iCell) = oceanBioFluxesAll(iBioData)

              ! PON
              iBioData = iBioData+1

              ! DON (Proteins)
              do iBioTracers = 1, maxDONType
                  iBioData = iBioData+1
                  oceanDONFlux(iBioTracers,iCell) = oceanBioFluxesAll(iB
                  oceanDONFluxArea(iBioTracers,iCell) = oceanBioFluxesAl
                  totalOceanCarbonFlux(iCell) = totalOceanCarbonFlux(iCe
                      oceanDONFlux(iBioTracers,iCell) * config_ratio_C_t
              enddo

              ! Dissolved Iron
              do iBioTracers = 1, maxIronType
                  iBioData = iBioData+1
                  oceanDissolvedIronFlux(iBioTracers,iCell) = oceanBioFl
                  oceanDissolvedIronFluxArea(iBioTracers,iCell) = oceanB
              enddo

              ! Particulate Iron
              do iBioTracers = 1, maxIronType
                  iBioData = iBioData+1
                  oceanParticulateIronFlux(iBioTracers,iCell) = oceanBio
                  oceanParticulateIronFluxArea(iBioTracers,iCell) = ocea
              enddo

              ! Black Carbon (combined; saved for conservation)
              do iBioTracers = 1, maxBCType
                  iBioData = iBioData + 1
                  oceanBlackCarbonFlux(iCell) = oceanBlackCarbonFlux(iCe
               enddo
               oceanBlackCarbonFluxArea(iCell) = oceanBlackCarbonFlux(iC

              ! Dust (combined)
              do iBioTracers = 1, maxDustType
                  iBioData = iBioData+1
                  oceanDustIronFlux(iCell) = oceanDustIronFlux(iCell) + 
               enddo
               oceanDustIronFluxArea(iCell) = oceanDustIronFlux(iCell)

              ! Humics
              iBioData = iBioData+1
              oceanHumicsFlux(iCell) = oceanBioFluxesAll(iBioData)
              oceanHumicsFluxArea(iCell) = oceanBioFluxesAll(iBioData)
              totalOceanCarbonFlux(iCell) = totalOceanCarbonFlux(iCell) 
                 oceanHumicsFlux(iCell)

          endif ! config_use_column_biogeochemistry .or. config_use_zaer

       enddo ! iCell

       deallocate(oceanBioFluxesAll)
       deallocate(ratio_C_to_N)

       block => block % next
    enddo

    call seaice_column_scale_fluxes(domain)

  end subroutine seaice_icepack_coupling_prep

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_column_scale_fluxes
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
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
         config_use_column_biogeochemistry, &
         config_use_zaerosols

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
         oceanBlackCarbonFlux, &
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
    call MPAS_pool_get_config(domain % configs, "config_use_zaerosols", 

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
       call MPAS_pool_get_array(biogeochemistry, "oceanBlackCarbonFlux",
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

             if (config_use_zaerosols) then
                oceanDustIronFlux(iCell)       = oceanDustIronFlux(iCell
                oceanBlackCarbonFlux(iCell)    = oceanBlackCarbonFlux(iC
             end if

             if (config_use_column_biogeochemistry) then

                oceanNitrateFlux(iCell)        = oceanNitrateFlux(iCell)
                oceanSilicateFlux(iCell)       = oceanSilicateFlux(iCell
                oceanAmmoniumFlux(iCell)       = oceanAmmoniumFlux(iCell
                oceanDMSPpFlux(iCell)          = oceanDMSPpFlux(iCell)  
                oceanDMSPdFlux(iCell)          = oceanDMSPdFlux(iCell)  
                oceanDMSFlux(iCell)            = oceanDMSFlux(iCell)    
                oceanHumicsFlux(iCell)         = oceanHumicsFlux(iCell) 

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

             if (config_use_zaerosols) then
                oceanDustIronFlux(iCell)        = 0.0_RKIND
                oceanBlackCarbonFlux(iCell)     = 0.0_RKIND
             end if

             if (config_use_column_biogeochemistry) then

                oceanNitrateFlux(iCell)           = 0.0_RKIND
                oceanSilicateFlux(iCell)          = 0.0_RKIND
                oceanAmmoniumFlux(iCell)          = 0.0_RKIND
                oceanDMSPpFlux(iCell)             = 0.0_RKIND
                oceanDMSPdFlux(iCell)             = 0.0_RKIND
                oceanDMSFlux(iCell)               = 0.0_RKIND
                oceanHumicsFlux(iCell)            = 0.0_RKIND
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
!  seaice_icepack_ocean_mixed_layer
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_icepack_ocean_mixed_layer(domain)

    use icepack_intfc, only: &
         icepack_atm_boundary, &
         icepack_ocn_mixed_layer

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
          call icepack_atm_boundary(&
               sfctype='ocn', &
               Tsf=seaSurfaceTemperature(iCell), &
               potT=airPotentialTemperature(iCell), &
               uatm=uAirVelocity(iCell), &
               vatm=vAirVelocity(iCell), &
               wind=windSpeed(iCell), &
               zlvl=airLevelHeight(iCell), &
               Qa=airSpecificHumidity(iCell), &
               rhoa=airDensity(iCell), &
               strx=airStressOceanU(iCell), &
               stry=airStressOceanV(iCell), &
               Tref=atmosReferenceTemperature2mOcean(iCell), &
               Qref=atmosReferenceHumidity2mOcean(iCell), &
               delt=potentialTemperatureDifference, &
               delq=specificHumidityDifference, &
               lhcoef=latentTransferCoefficient, &
               shcoef=sensibleTransferCoefficient, &
               Cdn_atm=airDragCoefficient(iCell), &
               Cdn_atm_ratio_n=airOceanDragCoefficientRatio(iCell))

          albedoVisibleDirectOcean(iCell)  = seaiceOceanAlbedo
          albedoIRDirectOcean(iCell)       = seaiceOceanAlbedo
          albedoVisibleDiffuseOcean(iCell) = seaiceOceanAlbedo
          albedoIRDiffuseOcean(iCell)      = seaiceOceanAlbedo

          call icepack_ocn_mixed_layer(&
               alvdr_ocn=albedoVisibleDirectOcean(iCell), &
               swvdr=shortwaveVisibleDirectDown(iCell), &
               alidr_ocn=albedoIRDirectOcean(iCell), &
               swidr=shortwaveIRDirectDown(iCell), &
               alvdf_ocn=albedoVisibleDiffuseOcean(iCell), &
               swvdf=shortwaveVisibleDiffuseDown(iCell), &
               alidf_ocn=albedoIRDiffuseOcean(iCell), &
               swidf=shortwaveIRDiffuseDown(iCell), &
               sst=seaSurfaceTemperature(iCell), &
               flwout_ocn=longwaveUpOcean(iCell), &
               fsens_ocn=sensibleHeatFluxOcean(iCell), &
               shcoef=sensibleTransferCoefficient, &
               flat_ocn=latentHeatFluxOcean(iCell), &
               lhcoef=latentTransferCoefficient, &
               evap_ocn=evaporativeWaterFluxOcean(iCell), &
               flw=longwaveDown(iCell), &
               delt=potentialTemperatureDifference, &
               delq=specificHumidityDifference, &
               aice=iceAreaCell(iCell), &
               fhocn=oceanHeatFlux(iCell), &
               fswthru=oceanShortwaveFlux(iCell), &
               hmix=oceanMixedLayerDepth(iCell), &
               Tf=seaFreezingTemperature(iCell), &
               qdp=oceanHeatFluxConvergence(iCell), &
               frzmlt=freezingMeltingPotential(iCell), &
               dt=config_dt)

       enddo ! iCell

       block => block % next
    enddo

    call seaice_icepack_write_warnings(icepack_warnings_aborted())

    ! remove frazil from below ice shelves if we are testing that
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

  end subroutine seaice_icepack_ocean_mixed_layer

!-----------------------------------------------------------------------
! Other passthrough functions to column package
!-----------------------------------------------------------------------

  subroutine seaice_icepack_init_trcr(&
       airTemperature, &
       seaFreezingTemperature, &
       initialSalinityProfile, &
       initialMeltingTemperatureProfile, &
       surfaceTemperature, &
       iceEnthalpy, &
       snowEnthalpy)

    use icepack_intfc, only: &
         icepack_init_enthalpy

    real(kind=RKIND), intent(in) :: &
         airTemperature, &      ! air temperature (C)
         seaFreezingTemperature ! freezing temperature (C)

    real(kind=RKIND), dimension(:), intent(in) :: &
         initialSalinityProfile, &        ! vertical salinity profile (p
         initialMeltingTemperatureProfile ! vertical temperature profile

    real(kind=RKIND), intent(out) :: &
         surfaceTemperature ! surface temperature (C)

    real(kind=RKIND), dimension(:), intent(out) :: &
         iceEnthalpy, & ! ice enthalpy profile (J/m3)
         snowEnthalpy   ! snow enthalpy profile (J/m3)

    call icepack_init_enthalpy(airTemperature, &
         seaFreezingTemperature, &
         initialSalinityProfile, &
         initialMeltingTemperatureProfile, &
         surfaceTemperature, &
         iceEnthalpy, &
         snowEnthalpy)

    call seaice_icepack_write_warnings(icepack_warnings_aborted())

  end subroutine seaice_icepack_init_trcr

  !---------------------------------------------------------------------

  subroutine seaice_icepack_init_ocean_conc(&
       oceanAmmoniumConc, &
       oceanDMSPConc, &
       oceanDMSConc, &
       oceanAlgaeConc, &
       oceanDOCConc, &
       oceanDICConc, &
       oceanDONConc, &
       oceanDissolvedIronConc, &
       oceanParticulateIronConc, &
       oceanHumicsConc, &
       oceanNitrateConc, &
       oceanSilicateConc,&
       oceanZAerosolConc, &
       carbonToNitrogenRatioAlgae, &
       carbonToNitrogenRatioDON)

    use icepack_intfc, only: &
         icepack_init_ocean_bio

    real(kind=RKIND), intent(out):: &
         oceanAmmoniumConc, & ! ammonium
         oceanDMSPConc, &     ! DMSPp
         oceanDMSConc, &      ! DMS
         oceanHumicsConc, &   ! humic material
         oceanNitrateConc, &  ! nitrate
         oceanSilicateConc    ! silicate

    real(kind=RKIND), dimension(:), intent(out):: &
         oceanAlgaeConc, &           ! algae
         oceanDOCConc, &             ! DOC
         oceanDICConc, &             ! DIC
         oceanDONConc, &             ! DON
         oceanDissolvedIronConc, &   ! Dissolved Iron
         oceanParticulateIronConc, & ! Particulate Iron
         oceanZAerosolConc           ! BC and dust

    real(kind=RKIND), dimension(:), intent(out), optional :: &
         carbonToNitrogenRatioAlgae, & ! carbon to nitrogen ratio for al
         carbonToNitrogenRatioDON      ! nitrogen to carbon ratio for pr

    call icepack_init_ocean_bio(&
         amm=oceanAmmoniumConc, &
         dmsp=oceanDMSPConc, &
         dms=oceanDMSConc, &
         algalN=oceanAlgaeConc(:), &
         doc=oceanDOCConc(:), &
         dic=oceanDICConc(:), &
         don=oceanDONConc(:), &
         fed=oceanDissolvedIronConc(:), &
         fep=oceanParticulateIronConc(:), &
         hum=oceanHumicsConc, &
         nit=oceanNitrateConc, &
         sil=oceanSilicateConc,&
         zaeros=oceanZAerosolConc(:), &
         CToN=carbonToNitrogenRatioAlgae(:), &
         CToN_DON=carbonToNitrogenRatioDON(:))

  end subroutine seaice_icepack_init_ocean_conc

  !---------------------------------------------------------------------

  function seaice_icepack_enthalpy_ice(iceTemperature, iceSalinity, &
                                       config_thermodynamics_type) resul

    use icepack_intfc, only: icepack_enthalpy_mush

    use seaice_constants, only: &
        seaiceMeltingTemperatureDepression, & ! melting temperature depr
        seaiceDensityIce, &                   ! density of ice (kg/m^3)
        seaiceFreshIceSpecificHeat, &         ! specific heat of fresh i
        seaiceLatentHeatMelting, &            ! latent heat of melting o
        seaiceSeaWaterSpecificHeat            ! specific heat of ocn (J/

    real(kind=RKIND), intent(in) :: iceTemperature
    real(kind=RKIND), intent(in) :: iceSalinity
    real(kind=RKIND) :: iceEnthalpy

    real(kind=RKIND) :: Tmlt

    character(len=strKIND), pointer :: config_thermodynamics_type

    if (trim(config_thermodynamics_type) == "mushy") then

       iceEnthalpy = icepack_enthalpy_mush(iceTemperature, iceSalinity)

    else

       Tmlt = -iceSalinity*seaiceMeltingTemperatureDepression
       iceEnthalpy = -(seaiceDensityIce * (seaiceFreshIceSpecificHeat*(T
                     + seaiceLatentHeatMelting*(1.0_RKIND-Tmlt/iceTemper
                     - seaiceSeaWaterSpecificHeat*Tmlt))

    endif

  end function seaice_icepack_enthalpy_ice

!-----------------------------------------------------------------------
! initialize constants
!-----------------------------------------------------------------------

  subroutine seaice_init_icepack_constants()

    use icepack_intfc, only: &
         icepack_configure

    use seaice_constants, only: &
         seaicePuny, &
         iceAreaMinimum, &
         iceThicknessMinimum, &
         snowThicknessMinimum

    call icepack_configure()
    call seaice_icepack_write_warnings(icepack_warnings_aborted())

    iceAreaMinimum       = seaicePuny
    iceThicknessMinimum  = seaicePuny
    snowThicknessMinimum = seaicePuny

  end subroutine seaice_init_icepack_constants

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
         config_use_column_biogeochemistry, &
         config_use_zaerosols

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nCate
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nZBGC

    call MPAS_pool_get_config(domain % configs, "config_use_column_bioge
    call MPAS_pool_get_config(domain % configs, "config_use_zaerosols", 

    ! get the number of CICE tracers in trcrn
    call init_column_tracer_object_tracer_number(domain, tracerObject)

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
    if (config_use_column_biogeochemistry .or. config_use_zaerosols) the

       allocate(tracerObject % index_LayerIndexToDataArray(nZBGCTracers)
       allocate(tracerObject % index_LayerIndexToBioIndex(nZBGCTracers))

       ! set all indices for biogeochemistry including parent, ancestor 
       call init_column_tracer_object_for_biogeochemistry(domain, tracer

    else
       allocate(tracerObject % index_algaeConc(1))
       allocate(tracerObject % index_algalCarbon(1))
       allocate(tracerObject % index_algalChlorophyll(1))
       allocate(tracerObject % index_DOCConc(1))
       allocate(tracerObject % index_DONConc(1))
       allocate(tracerObject % index_DICConc(1))
       allocate(tracerObject % index_dissolvedIronConc(1))
       allocate(tracerObject % index_particulateIronConc(1))
       allocate(tracerObject % index_verticalAerosolsConc(1))

       allocate(tracerObject % index_algaeConcLayer(1))
       allocate(tracerObject % index_algalCarbonLayer(1))
       allocate(tracerObject % index_algalChlorophyllLayer(1))
       allocate(tracerObject % index_DOCConcLayer(1))
       allocate(tracerObject % index_DONConcLayer(1))
       allocate(tracerObject % index_DICConcLayer(1))
       allocate(tracerObject % index_dissolvedIronConcLayer(1))
       allocate(tracerObject % index_particulateIronConcLayer(1))
       allocate(tracerObject % index_verticalAerosolsConcLayer(1))
       allocate(tracerObject % index_verticalAerosolsConcShortwave(1))

       allocate(tracerObject % index_LayerIndexToDataArray(1))
       allocate(tracerObject % index_LayerIndexToBioIndex(1))
    endif

    ! allocate tracer arrays
    !$omp parallel
    allocate(tracerArrayCategory(tracerObject % nTracers, nCategories))
    !$omp end parallel

    allocate(tracerArrayCell(tracerObject % nTracers))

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
         config_use_level_meltponds, &
         config_use_sealevel_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols, &
         config_use_brine, &
         config_use_column_biogeochemistry, &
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
         config_use_effective_snow_density, &
         config_use_snow_grain_radius, &
         config_use_floe_size_distribution

    integer, pointer :: &
         nIceLayers, &
         nSnowLayers, &
         nFloeCategories, &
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
    call MPAS_pool_get_config(domain % configs, "config_use_level_meltpo
    call MPAS_pool_get_config(domain % configs, "config_use_sealevel_mel
    call MPAS_pool_get_config(domain % configs, "config_use_topo_meltpon
    call MPAS_pool_get_config(domain % configs, "config_use_aerosols", c
    call MPAS_pool_get_config(domain % configs, "config_use_effective_sn
    call MPAS_pool_get_config(domain % configs, "config_use_snow_grain_r
    call MPAS_pool_get_config(domain % configs, "config_use_floe_size_di

    call MPAS_pool_get_config(domain % configs, "config_use_column_bioge
    call MPAS_pool_get_config(domain % configs, "config_use_brine", conf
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
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nFloe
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
    if (config_use_level_meltponds .or. &
        config_use_sealevel_meltponds .or. &
        config_use_topo_meltponds) &
         tracerObject % nTracers = tracerObject % nTracers + 3

    ! snow density (density tracer is density from compaction)
    if (config_use_effective_snow_density) then
       tracerObject % nTracers = tracerObject % nTracers + nSnowLayers
    endif

    ! snow grain radius (ice mass, liquid mass, and snow grain radius)
    if (config_use_snow_grain_radius) then
       tracerObject % nTracers = tracerObject % nTracers + nSnowLayers*3
    endif

    ! aerosols
    if (config_use_aerosols) &
         tracerObject % nTracers = tracerObject % nTracers + nAerosols*4
    
    !floe size distribution
    if (config_use_floe_size_distribution) then
       tracerObject % nTracers = tracerObject % nTracers + nFloeCategori
    endif

    !-------------------------------------------------------------------
    ! biogeochemistry
    !-------------------------------------------------------------------

    if (config_use_column_biogeochemistry .or. config_use_zaerosols) the

       ! save tracer number without bio tracers counted
       tracerObject % nTracersNotBio = tracerObject % nTracers

       ! biogeochemical tracers
       tracerObject % nBioTracersLayer = 0

       ! brine height tracer
       if (config_use_brine) &
            tracerObject % nTracers = tracerObject % nTracers + 1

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
         config_use_level_meltponds, &
         config_use_sealevel_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols, &
         config_use_effective_snow_density, &
         config_use_snow_grain_radius, &
         config_use_floe_size_distribution

    integer :: &
         nTracers

    integer, pointer :: &
         nIceLayers, &
         nSnowLayers, &
         nFloeCategories

    integer, parameter :: indexMissingValue = 0

    call MPAS_pool_get_config(domain % configs, "config_use_ice_age", co
    call MPAS_pool_get_config(domain % configs, "config_use_first_year_i
    call MPAS_pool_get_config(domain % configs, "config_use_level_ice", 
    call MPAS_pool_get_config(domain % configs, "config_use_level_meltpo
    call MPAS_pool_get_config(domain % configs, "config_use_sealevel_mel
    call MPAS_pool_get_config(domain % configs, "config_use_topo_meltpon
    call MPAS_pool_get_config(domain % configs, "config_use_aerosols", c
    call MPAS_pool_get_config(domain % configs, "config_use_effective_sn
    call MPAS_pool_get_config(domain % configs, "config_use_snow_grain_r
    call MPAS_pool_get_config(domain % configs, "config_use_floe_size_di

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nIceL
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nSnow
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nFloe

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

    if (config_use_level_meltponds .or. &
        config_use_sealevel_meltponds .or. &
        config_use_topo_meltponds) then
       nTracers = nTracers + 1
       tracerObject % index_pondArea = nTracers
       nTracers = nTracers + 1
       tracerObject % index_pondDepth = nTracers
       nTracers = nTracers + 1
       tracerObject % index_pondLidThickness = nTracers
    endif

    ! snow density
    tracerObject % index_snowDensity = indexMissingValue
    if (config_use_effective_snow_density) then
       tracerObject % index_snowDensity = nTracers + 1
       nTracers = nTracers + nSnowLayers
    endif

    ! snow grain radius
    tracerObject % index_snowIceMass = indexMissingValue
    tracerObject % index_snowLiquidMass = indexMissingValue
    tracerObject % index_snowGrainRadius = indexMissingValue
    if (config_use_snow_grain_radius) then
       tracerObject % index_snowIceMass = nTracers + 1
       nTracers = nTracers + nSnowLayers
       tracerObject % index_snowLiquidMass = nTracers + 1
       nTracers = nTracers + nSnowLayers
       tracerObject % index_snowGrainRadius = nTracers + 1
       nTracers = nTracers + nSnowLayers
    endif

    ! aerosols
    tracerObject % index_aerosols = indexMissingValue
    if (config_use_aerosols) then
       tracerObject % index_aerosols = nTracers + 1
    endif

    ! floe size distrbution
    tracerObject % index_floeSizeDist = indexMissingValue
    if (config_use_floe_size_distribution) then
       tracerObject % index_floeSizeDist = nTracers + 1
       nTracers = nTracers + nFloeCategories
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
         config_use_level_meltponds, &
         config_use_sealevel_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols, &
         config_use_effective_snow_density, &
         config_use_snow_grain_radius, &
         config_use_floe_size_distribution

    integer :: &
         iIceLayer, &
         iSnowLayer, &
         iAerosol, &
         iFloeSize

    integer, pointer :: &
         nIceLayers, &
         nSnowLayers, &
         nAerosols, &
         nFloeCategories

    call MPAS_pool_get_config(domain % configs, "config_use_ice_age", co
    call MPAS_pool_get_config(domain % configs, "config_use_first_year_i
    call MPAS_pool_get_config(domain % configs, "config_use_level_ice", 
    call MPAS_pool_get_config(domain % configs, "config_use_level_meltpo
    call MPAS_pool_get_config(domain % configs, "config_use_sealevel_mel
    call MPAS_pool_get_config(domain % configs, "config_use_topo_meltpon
    call MPAS_pool_get_config(domain % configs, "config_use_aerosols", c
    call MPAS_pool_get_config(domain % configs, "config_use_effective_sn
    call MPAS_pool_get_config(domain % configs, "config_use_snow_grain_r
    call MPAS_pool_get_config(domain % configs, "config_use_floe_size_di

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nIceL
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nSnow
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nAero
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nFloe

    ! ice/snow surface temperature
    tracerObject % parentIndex(tracerObject % index_surfaceTemperature) 

    ! ice enthalpy and salinity
    do iIceLayer = 1, nIceLayers
       tracerObject % parentIndex(tracerObject % index_iceEnthalpy + iIc
       tracerObject % parentIndex(tracerObject % index_iceSalinity + iIc
    enddo ! iIceLayer

    ! snow enthalpy
    do iSnowLayer = 1, nSnowLayers
       tracerObject % parentIndex(tracerObject % index_snowEnthalpy + iS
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

    ! level ice ponds
    if (config_use_level_meltponds) then
       tracerObject % parentIndex(tracerObject % index_pondArea)        
       tracerObject % parentIndex(tracerObject % index_pondDepth)       
       tracerObject % parentIndex(tracerObject % index_pondLidThickness)
    endif

    ! sea-level or topo melt ponds
    if (config_use_sealevel_meltponds .or. config_use_topo_meltponds) th
       tracerObject % parentIndex(tracerObject % index_pondArea)        
       tracerObject % parentIndex(tracerObject % index_pondDepth)       
       tracerObject % parentIndex(tracerObject % index_pondLidThickness)
    endif

    ! snow density
    if (config_use_effective_snow_density) then
       do iSnowLayer = 1, nSnowLayers
          tracerObject % parentIndex(tracerObject % index_snowDensity + 
       enddo ! iSnowLayer
    endif

    ! snow grain radius
    if (config_use_snow_grain_radius) then
       do iSnowLayer = 1, nSnowLayers
          tracerObject % parentIndex(tracerObject % index_snowIceMass + 
          tracerObject % parentIndex(tracerObject % index_snowLiquidMass
          tracerObject % parentIndex(tracerObject % index_snowGrainRadiu
       enddo ! iSnowLayer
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
    
    ! Floe size distribution
    if (config_use_floe_size_distribution) then
       do iFloeSize = 1, nFloeCategories
          tracerObject % parentIndex(tracerObject % index_floeSizeDist +
       enddo ! iFloeSize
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
         config_use_level_meltponds, &
         config_use_sealevel_meltponds, &
         config_use_topo_meltponds

    call MPAS_pool_get_config(domain % configs, "config_use_level_meltpo
    call MPAS_pool_get_config(domain % configs, "config_use_sealevel_mel
    call MPAS_pool_get_config(domain % configs, "config_use_topo_meltpon

    ! initialize
    tracerObject % ancestorNumber = 0
    tracerObject % ancestorIndices = 0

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

    ! sea-level or topographic melt ponds
    if (config_use_sealevel_meltponds .or. config_use_topo_meltponds) th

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

  subroutine set_cice_tracer_array_category(block, tracerObject, tracerA

    type(block_type), intent(inout) :: &
         block

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    real(kind=RKIND), dimension(:,:), intent(inout) :: &
         tracerArrayCategory

    integer, intent(in) :: &
         iCell

    logical, intent(in) :: &
         setPhysicsTracers, &
         setBGCTracers

    ! get physics tracers
    if (setPhysicsTracers) &
         call set_cice_physics_tracer_array_category(block, tracerArrayC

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

  subroutine get_cice_tracer_array_category(block, tracerObject, tracerA

    type(block_type), intent(inout) :: &
         block

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    real(kind=RKIND), dimension(:,:), intent(in) :: &
         tracerArrayCategory

    integer, intent(in) :: &
         iCell

    logical, intent(in) :: &
         getPhysicsTracers, &
         getBGCTracers

    ! get physics tracers
    if (getPhysicsTracers) &
         call get_cice_physics_tracer_array_category(block, tracerArrayC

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

  subroutine set_cice_tracer_array_cell(block, tracerObject, tracerArray

    type(block_type), intent(inout) :: &
         block

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    real(kind=RKIND), dimension(:), intent(inout) :: &
         tracerArrayCell

    integer, intent(in) :: &
         iCell

    logical, intent(in) :: &
         setPhysicsTracers, &
         setBGCTracers

    ! get physics tracers
    if (setPhysicsTracers) &
         call set_cice_physics_tracer_array_cell(block, tracerArrayCell,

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

  subroutine get_cice_tracer_array_cell(block, tracerObject, tracerArray

    type(block_type), intent(inout) :: &
         block

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    real(kind=RKIND), dimension(:), intent(in) :: &
         tracerArrayCell

    integer, intent(in) :: &
         iCell

    logical, intent(in) :: &
         getPhysicsTracers, &
         getBGCTracers

    ! get physics tracers
    if (getPhysicsTracers) &
         call get_cice_physics_tracer_array_cell(block, tracerArrayCell,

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

  subroutine set_cice_physics_tracer_array_category(block, tracerArrayCa

    type(block_type), intent(in) :: &
         block

    real(kind=RKIND), dimension(:,:), intent(inout) :: &
         tracerArrayCategory

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_ice_age, &
         config_use_first_year_ice, &
         config_use_level_ice, &
         config_use_level_meltponds, &
         config_use_sealevel_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols, &
         config_use_effective_snow_density, &
         config_use_snow_grain_radius, &
         config_use_floe_size_distribution

    integer, pointer :: &
         nIceLayers, &
         nSnowLayers, &
         nAerosols, &
         nFloeCategories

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
         iceBodyAerosol, &
         snowIceMass, &
         snowLiquidMass, &
         snowGrainRadius, &
         snowDensity, &
         floeSizeDist

    integer :: &
         nTracers, &
         iAerosol

    call MPAS_pool_get_config(block % configs, "config_use_ice_age", con
    call MPAS_pool_get_config(block % configs, "config_use_first_year_ic
    call MPAS_pool_get_config(block % configs, "config_use_level_ice", c
    call MPAS_pool_get_config(block % configs, "config_use_level_meltpon
    call MPAS_pool_get_config(block % configs, "config_use_sealevel_melt
    call MPAS_pool_get_config(block % configs, "config_use_topo_meltpond
    call MPAS_pool_get_config(block % configs, "config_use_aerosols", co
    call MPAS_pool_get_config(block % configs, "config_use_effective_sno
    call MPAS_pool_get_config(block % configs, "config_use_snow_grain_ra
    call MPAS_pool_get_config(block % configs, "config_use_floe_size_dis

    call MPAS_pool_get_dimension(block % dimensions, "nIceLayers", nIceL
    call MPAS_pool_get_dimension(block % dimensions, "nSnowLayers", nSno
    call MPAS_pool_get_dimension(block % dimensions, "nAerosols", nAeros
    call MPAS_pool_get_dimension(block % dimensions, "nFloeCategories", 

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
    call MPAS_pool_get_array(tracers, "snowIceMass", snowIceMass, 1)
    call MPAS_pool_get_array(tracers, "snowLiquidMass", snowLiquidMass, 
    call MPAS_pool_get_array(tracers, "snowDensity", snowDensity, 1)
    call MPAS_pool_get_array(tracers, "snowGrainRadius", snowGrainRadius
    call MPAS_pool_get_array(tracers, "floeSizeDist", floeSizeDist, 1)

    nTracers = 1

    ! surfaceTemperature
    tracerArrayCategory(nTracers,:) = surfaceTemperature(1,:,iCell)
    nTracers = nTracers + 1

    ! iceEnthalpy
    tracerArrayCategory(nTracers:nTracers+nIceLayers-1,:) = iceEnthalpy(
    nTracers = nTracers + nIceLayers

    ! snowEnthalpy
    tracerArrayCategory(nTracers:nTracers+nSnowLayers-1,:) = snowEnthalp
    nTracers = nTracers + nSnowLayers

    ! ice Salinity
    tracerArrayCategory(nTracers:nTracers+nIceLayers-1,:) = iceSalinity(
    nTracers = nTracers + nIceLayers

    ! iceAge
    if (config_use_ice_age) then
       tracerArrayCategory(nTracers,:) = iceAge(1,:,iCell)
       nTracers = nTracers + 1
    endif

    ! firstYearIceArea
    if (config_use_first_year_ice) then
       tracerArrayCategory(nTracers,:) = firstYearIceArea(1,:,iCell)
       nTracers = nTracers + 1
    endif

    ! level ice tracers
    if (config_use_level_ice) then
       tracerArrayCategory(nTracers,:) = levelIceArea(1,:,iCell)
       nTracers = nTracers + 1
       tracerArrayCategory(nTracers,:) = levelIceVolume(1,:,iCell)
       nTracers = nTracers + 1
    endif

    ! pond tracers
    if (config_use_level_meltponds .or. &
        config_use_sealevel_meltponds .or. &
        config_use_topo_meltponds) then
       tracerArrayCategory(nTracers,:) = pondArea(1,:,iCell)
       nTracers = nTracers + 1
       tracerArrayCategory(nTracers,:) = pondDepth(1,:,iCell)
       nTracers = nTracers + 1
       tracerArrayCategory(nTracers,:) = pondLidThickness(1,:,iCell)
       nTracers = nTracers + 1
    endif

    ! snow density (density from compaction)
    if (config_use_effective_snow_density) then
       tracerArrayCategory(nTracers:nTracers+nSnowLayers-1,:) = snowDens
       nTracers = nTracers + nSnowLayers
    endif

    ! snow grain radius
    if (config_use_snow_grain_radius) then
       tracerArrayCategory(nTracers:nTracers+nSnowLayers-1,:) = snowIceM
       nTracers = nTracers + nSnowLayers
       tracerArrayCategory(nTracers:nTracers+nSnowLayers-1,:) = snowLiqu
       nTracers = nTracers + nSnowLayers
       tracerArrayCategory(nTracers:nTracers+nSnowLayers-1,:) = snowGrai
       nTracers = nTracers + nSnowLayers
    endif

    ! aerosols
    if (config_use_aerosols) then
       do iAerosol = 1, nAerosols

          tracerArrayCategory(nTracers+4*(iAerosol-1)  ,:) = snowScatter
          tracerArrayCategory(nTracers+4*(iAerosol-1)+1,:) = snowBodyAer
          tracerArrayCategory(nTracers+4*(iAerosol-1)+2,:) = iceScatteri
          tracerArrayCategory(nTracers+4*(iAerosol-1)+3,:) = iceBodyAero

       enddo ! iAerosol
    endif
    
    ! floe size distribution
    if (config_use_floe_size_distribution) then
       tracerArrayCategory(nTracers:nTracers+nFloeCategories-1,:) = floe
       nTracers = nTracers + nFloeCategories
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

  subroutine get_cice_physics_tracer_array_category(block, tracerArrayCa

    type(block_type), intent(inout) :: &
         block

    real(kind=RKIND), dimension(:,:), intent(in) :: &
         tracerArrayCategory

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_ice_age, &
         config_use_first_year_ice, &
         config_use_level_ice, &
         config_use_level_meltponds, &
         config_use_sealevel_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols, &
         config_use_effective_snow_density, &
         config_use_snow_grain_radius, &
         config_use_floe_size_distribution


    integer, pointer :: &
         nIceLayers, &
         nSnowLayers, &
         nAerosols, &
         nFloeCategories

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
         iceBodyAerosol, &
         snowIceMass, &
         snowLiquidMass, &
         snowGrainRadius, &
         snowDensity, &
         floeSizeDist

    integer :: &
         nTracers, &
         iAerosol

    call MPAS_pool_get_config(block % configs, "config_use_ice_age", con
    call MPAS_pool_get_config(block % configs, "config_use_first_year_ic
    call MPAS_pool_get_config(block % configs, "config_use_level_ice", c
    call MPAS_pool_get_config(block % configs, "config_use_level_meltpon
    call MPAS_pool_get_config(block % configs, "config_use_sealevel_melt
    call MPAS_pool_get_config(block % configs, "config_use_topo_meltpond
    call MPAS_pool_get_config(block % configs, "config_use_aerosols", co
    call MPAS_pool_get_config(block % configs, "config_use_effective_sno
    call MPAS_pool_get_config(block % configs, "config_use_snow_grain_ra
    call MPAS_pool_get_config(block % configs, "config_use_floe_size_dis

    call MPAS_pool_get_dimension(block % dimensions, "nIceLayers", nIceL
    call MPAS_pool_get_dimension(block % dimensions, "nSnowLayers", nSno
    call MPAS_pool_get_dimension(block % dimensions, "nAerosols", nAeros
    call MPAS_pool_get_dimension(block % dimensions, "nFloeCategories", 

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
    call MPAS_pool_get_array(tracers, "snowIceMass", snowIceMass, 1)
    call MPAS_pool_get_array(tracers, "snowLiquidMass", snowLiquidMass, 
    call MPAS_pool_get_array(tracers, "snowDensity", snowDensity, 1)
    call MPAS_pool_get_array(tracers, "snowGrainRadius", snowGrainRadius
    call MPAS_pool_get_array(tracers, "floeSizeDist", floeSizeDist, 1)

    nTracers = 1

    ! surfaceTemperature
    surfaceTemperature(1,:,iCell) = tracerArrayCategory(nTracers,:)
    nTracers = nTracers + 1

    ! iceEnthalpy
    iceEnthalpy(:,:,iCell) = tracerArrayCategory(nTracers:nTracers+nIceL
    nTracers = nTracers + nIceLayers

    ! snowEnthalpy
    snowEnthalpy(:,:,iCell) = tracerArrayCategory(nTracers:nTracers+nSno
    nTracers = nTracers + nSnowLayers

    ! ice Salinity
    iceSalinity(:,:,iCell) = tracerArrayCategory(nTracers:nTracers+nIceL
    nTracers = nTracers + nIceLayers

    ! iceAge
    if (config_use_ice_age) then
       iceAge(1,:,iCell) = tracerArrayCategory(nTracers,:)
       nTracers = nTracers + 1
    endif

    ! firstYearIceArea
    if (config_use_first_year_ice) then
       firstYearIceArea(1,:,iCell) = tracerArrayCategory(nTracers,:)
       nTracers = nTracers + 1
    endif

    ! level ice tracers
    if (config_use_level_ice) then
       levelIceArea(1,:,iCell) = tracerArrayCategory(nTracers,:)
       nTracers = nTracers + 1
       levelIceVolume(1,:,iCell) = tracerArrayCategory(nTracers,:)
       nTracers = nTracers + 1
    endif

    ! pond tracers
    if (config_use_level_meltponds .or. &
        config_use_sealevel_meltponds .or. &
        config_use_topo_meltponds) then
       pondArea(1,:,iCell) = tracerArrayCategory(nTracers,:)
       nTracers = nTracers + 1
       pondDepth(1,:,iCell) = tracerArrayCategory(nTracers,:)
       nTracers = nTracers + 1
       pondLidThickness(1,:,iCell) = tracerArrayCategory(nTracers,:)
       nTracers = nTracers + 1
    endif

    ! snow density (density from compaction)
    if (config_use_effective_snow_density) then
       snowDensity(:,:,iCell) = tracerArrayCategory(nTracers:nTracers+nS
       nTracers = nTracers + nSnowLayers
    endif

    ! snow grain radius
    if (config_use_snow_grain_radius) then
       snowIceMass(:,:,iCell) = tracerArrayCategory(nTracers:nTracers+nS
       nTracers = nTracers + nSnowLayers
       snowLiquidMass(:,:,iCell) = tracerArrayCategory(nTracers:nTracers
       nTracers = nTracers + nSnowLayers
       snowGrainRadius(:,:,iCell) = tracerArrayCategory(nTracers:nTracer
       nTracers = nTracers + nSnowLayers
    endif

    ! aerosols
    if (config_use_aerosols) then
       do iAerosol = 1, nAerosols

          snowScatteringAerosol(iAerosol,:,iCell) = tracerArrayCategory(
          snowBodyAerosol(iAerosol,:,iCell)       = tracerArrayCategory(
          iceScatteringAerosol(iAerosol,:,iCell)  = tracerArrayCategory(
          iceBodyAerosol(iAerosol,:,iCell)        = tracerArrayCategory(

       enddo ! iAerosol
    endif

    ! floe size dist
    if (config_use_floe_size_distribution) then
       floeSizeDist(:,:,iCell) = tracerArrayCategory(nTracers:nTracers+n
       nTracers = nTracers + nFloeCategories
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

  subroutine set_cice_physics_tracer_array_cell(block, tracerArrayCell, 

    type(block_type), intent(in) :: &
         block

    real(kind=RKIND), dimension(:), intent(inout) :: &
         tracerArrayCell

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_ice_age, &
         config_use_first_year_ice, &
         config_use_level_ice, &
         config_use_level_meltponds, &
         config_use_sealevel_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols, &
         config_use_effective_snow_density, &
         config_use_snow_grain_radius, &
         config_use_floe_size_distribution

    integer, pointer :: &
         nIceLayers, &
         nSnowLayers, &
         nAerosols, &
         nFloeCategories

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
         iceBodyAerosolCell, &
         snowIceMassCell, &
         snowLiquidMassCell, &
         snowGrainRadiusCell, &
         snowDensityCell, &
         floeSizeDistCell

    integer :: &
         nTracers, &
         iAerosol

    call MPAS_pool_get_config(block % configs, "config_use_ice_age", con
    call MPAS_pool_get_config(block % configs, "config_use_first_year_ic
    call MPAS_pool_get_config(block % configs, "config_use_level_ice", c
    call MPAS_pool_get_config(block % configs, "config_use_level_meltpon
    call MPAS_pool_get_config(block % configs, "config_use_sealevel_melt
    call MPAS_pool_get_config(block % configs, "config_use_topo_meltpond
    call MPAS_pool_get_config(block % configs, "config_use_aerosols", co
    call MPAS_pool_get_config(block % configs, "config_use_effective_sno
    call MPAS_pool_get_config(block % configs, "config_use_snow_grain_ra
    call MPAS_pool_get_config(block % configs, "config_use_floe_size_dis

    call MPAS_pool_get_dimension(block % dimensions, "nIceLayers", nIceL
    call MPAS_pool_get_dimension(block % dimensions, "nSnowLayers", nSno
    call MPAS_pool_get_dimension(block % dimensions, "nAerosols", nAeros
    call MPAS_pool_get_dimension(block % dimensions, "nFloeCategories", 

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
    call MPAS_pool_get_array(tracers_aggregate, "snowIceMassCell", snowI
    call MPAS_pool_get_array(tracers_aggregate, "snowLiquidMassCell", sn
    call MPAS_pool_get_array(tracers_aggregate, "snowDensityCell", snowD
    call MPAS_pool_get_array(tracers_aggregate, "snowGrainRadiusCell", s
    call MPAS_pool_get_array(tracers_aggregate, "floeSizeDistCell", floe

    nTracers = 1

    ! surfaceTemperature
    tracerArrayCell(nTracers) = surfaceTemperatureCell(iCell)
    nTracers = nTracers + 1

    ! iceEnthalpy
    tracerArrayCell(nTracers:nTracers+nIceLayers-1) = iceEnthalpyCell(:,
    nTracers = nTracers + nIceLayers

    ! snowEnthalpy
    tracerArrayCell(nTracers:nTracers+nSnowLayers-1) = snowEnthalpyCell(
    nTracers = nTracers + nSnowLayers

    ! ice Salinity
    tracerArrayCell(nTracers:nTracers+nIceLayers-1) = iceSalinityCell(:,
    nTracers = nTracers + nIceLayers

    ! iceAge
    if (config_use_ice_age) then
       tracerArrayCell(nTracers) = iceAgeCell(iCell)
       nTracers = nTracers + 1
    endif

    ! firstYearIceArea
    if (config_use_first_year_ice) then
       tracerArrayCell(nTracers) = firstYearIceAreaCell(iCell)
       nTracers = nTracers + 1
    endif

    ! level ice tracers
    if (config_use_level_ice) then
       tracerArrayCell(nTracers) = levelIceAreaCell(iCell)
       nTracers = nTracers + 1
       tracerArrayCell(nTracers) = levelIceVolumeCell(iCell)
       nTracers = nTracers + 1
    endif

    ! pond tracers
    if (config_use_level_meltponds .or. &
        config_use_sealevel_meltponds .or. &
        config_use_topo_meltponds) then
       tracerArrayCell(nTracers) = pondAreaCell(iCell)
       nTracers = nTracers + 1
       tracerArrayCell(nTracers) = pondDepthCell(iCell)
       nTracers = nTracers + 1
       tracerArrayCell(nTracers) = pondLidThicknessCell(iCell)
       nTracers = nTracers + 1
    endif

    ! snow density (density from compaction)
    if (config_use_effective_snow_density) then
       tracerArrayCell(nTracers:nTracers+nSnowLayers-1) = snowDensityCel
       nTracers = nTracers + nSnowLayers
    endif

    ! snow grain radius
    if (config_use_snow_grain_radius) then
       tracerArrayCell(nTracers:nTracers+nSnowLayers-1) = snowIceMassCel
       nTracers = nTracers + nSnowLayers
       tracerArrayCell(nTracers:nTracers+nSnowLayers-1) = snowLiquidMass
       nTracers = nTracers + nSnowLayers
       tracerArrayCell(nTracers:nTracers+nSnowLayers-1) = snowGrainRadiu
       nTracers = nTracers + nSnowLayers
    endif

    ! aerosols
    if (config_use_aerosols) then
       do iAerosol = 1, nAerosols

          tracerArrayCell(nTracers+4*(iAerosol-1)  ) = snowScatteringAer
          tracerArrayCell(nTracers+4*(iAerosol-1)+1) = snowBodyAerosolCe
          tracerArrayCell(nTracers+4*(iAerosol-1)+2) = iceScatteringAero
          tracerArrayCell(nTracers+4*(iAerosol-1)+3) = iceBodyAerosolCel

       enddo ! iAerosol
    endif
   
    !floe size distribution
    if (config_use_floe_size_distribution) then
       tracerArrayCell(nTracers:nTracers+nFloeCategories-1) = floeSizeDi
       nTracers = nTracers + nFloeCategories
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

  subroutine get_cice_physics_tracer_array_cell(block, tracerArrayCell, 

    type(block_type), intent(inout) :: &
         block

    real(kind=RKIND), dimension(:), intent(in) :: &
         tracerArrayCell

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_ice_age, &
         config_use_first_year_ice, &
         config_use_level_ice, &
         config_use_level_meltponds, &
         config_use_sealevel_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols, &
         config_use_effective_snow_density, &
         config_use_snow_grain_radius, &
         config_use_floe_size_distribution

    integer, pointer :: &
         nIceLayers, &
         nSnowLayers, &
         nFloeCategories, &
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
         iceBodyAerosolCell, &
         snowIceMassCell, &
         snowLiquidMassCell, &
         snowGrainRadiusCell, &
         snowDensityCell, &
         floeSizeDistCell

    integer :: &
         nTracers, &
         iAerosol

    call MPAS_pool_get_config(block % configs, "config_use_ice_age", con
    call MPAS_pool_get_config(block % configs, "config_use_first_year_ic
    call MPAS_pool_get_config(block % configs, "config_use_level_ice", c
    call MPAS_pool_get_config(block % configs, "config_use_level_meltpon
    call MPAS_pool_get_config(block % configs, "config_use_sealevel_melt
    call MPAS_pool_get_config(block % configs, "config_use_topo_meltpond
    call MPAS_pool_get_config(block % configs, "config_use_aerosols", co
    call MPAS_pool_get_config(block % configs, "config_use_effective_sno
    call MPAS_pool_get_config(block % configs, "config_use_snow_grain_ra
    call MPAS_pool_get_config(block % configs, "config_use_floe_size_dis

    call MPAS_pool_get_dimension(block % dimensions, "nIceLayers", nIceL
    call MPAS_pool_get_dimension(block % dimensions, "nSnowLayers", nSno
    call MPAS_pool_get_dimension(block % dimensions, "nAerosols", nAeros
    call MPAS_pool_get_dimension(block % dimensions, "nFloeCategories", 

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
    call MPAS_pool_get_array(tracers_aggregate, "snowIceMassCell", snowI
    call MPAS_pool_get_array(tracers_aggregate, "snowLiquidMassCell", sn
    call MPAS_pool_get_array(tracers_aggregate, "snowDensityCell", snowD
    call MPAS_pool_get_array(tracers_aggregate, "snowGrainRadiusCell", s
    call MPAS_pool_get_array(tracers_aggregate, "floeSizeDistCell", floe

    nTracers = 1

    ! surfaceTemperature
    surfaceTemperatureCell(iCell) = tracerArrayCell(nTracers)
    nTracers = nTracers + 1

    ! iceEnthalpy
    iceEnthalpyCell(:,iCell) = tracerArrayCell(nTracers:nTracers+nIceLay
    nTracers = nTracers + nIceLayers

    ! snowEnthalpy
    snowEnthalpyCell(:,iCell) = tracerArrayCell(nTracers:nTracers+nSnowL
    nTracers = nTracers + nSnowLayers

    ! ice Salinity
    iceSalinityCell(:,iCell) = tracerArrayCell(nTracers:nTracers+nIceLay
    nTracers = nTracers + nIceLayers

    ! iceAge
    if (config_use_ice_age) then
       iceAgeCell(iCell) = tracerArrayCell(nTracers)
       nTracers = nTracers + 1
    endif

    ! firstYearIceArea
    if (config_use_first_year_ice) then
       firstYearIceAreaCell(iCell) = tracerArrayCell(nTracers)
       nTracers = nTracers + 1
    endif

    ! level ice tracers
    if (config_use_level_ice) then
       levelIceAreaCell(iCell) = tracerArrayCell(nTracers)
       nTracers = nTracers + 1
       levelIceVolumeCell(iCell) = tracerArrayCell(nTracers)
       nTracers = nTracers + 1
    endif

    ! pond tracers
    if (config_use_level_meltponds .or. &
        config_use_sealevel_meltponds .or. &
        config_use_topo_meltponds) then
       pondAreaCell(iCell) = tracerArrayCell(nTracers)
       nTracers = nTracers + 1
       pondDepthCell(iCell) = tracerArrayCell(nTracers)
       nTracers = nTracers + 1
       pondLidThicknessCell(iCell) = tracerArrayCell(nTracers)
       nTracers = nTracers + 1
    endif

    ! snow density (density from compaction)
    if (config_use_effective_snow_density) then
       snowDensityCell(:,iCell) = tracerArrayCell(nTracers:nTracers+nSno
       nTracers = nTracers + nSnowLayers
    endif

    ! snow grain radius
    if (config_use_snow_grain_radius) then
       snowIceMassCell(:,iCell) = tracerArrayCell(nTracers:nTracers+nSno
       nTracers = nTracers + nSnowLayers
       snowLiquidMassCell(:,iCell) = tracerArrayCell(nTracers:nTracers+n
       nTracers = nTracers + nSnowLayers
       snowGrainRadiusCell(:,iCell) = tracerArrayCell(nTracers:nTracers+
       nTracers = nTracers + nSnowLayers
    endif

    !floe size distribution
    if (config_use_floe_size_distribution) then
       floeSizeDistCell(:,iCell) = tracerArrayCell(nTracers:nTracers+nFl
       nTracers = nTracers + nFloeCategories
    endif

    ! aerosols
    if (config_use_aerosols) then
       do iAerosol = 1, nAerosols

          snowScatteringAerosolCell(iAerosol,iCell) = tracerArrayCell(nT
          snowBodyAerosolCell(iAerosol,iCell)       = tracerArrayCell(nT
          iceScatteringAerosolCell(iAerosol,iCell)  = tracerArrayCell(nT
          iceBodyAerosolCell(iAerosol,iCell)        = tracerArrayCell(nT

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

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    real(kind=RKIND), dimension(:,:), intent(inout) :: &
         tracerArrayCategory

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_skeletal_biochemistry, &
         config_use_vertical_biochemistry, &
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
         brineFraction, &
         mobileFraction

    integer :: &
         iBioTracers, &
         iBioCount, &
         iLayers

    call MPAS_pool_get_config(block % configs, "config_use_skeletal_bioc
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
    call MPAS_pool_get_array(tracers, "brineFraction", brineFraction, 1)
    call MPAS_pool_get_array(tracers, "mobileFraction", mobileFraction, 

    ! biogeochemistry

    ! brine height fraction
    if (config_use_brine) &
         tracerArrayCategory(tracerObject % index_brineFraction,:) = bri

    if (config_use_skeletal_biochemistry) then

       ! algal nitrogen
       do iBioTracers = 1, nAlgae
          tracerArrayCategory(tracerObject % index_algaeConc(iBioTracers
               skeletalAlgaeConc(iBioTracers,:,iCell)
       enddo

       ! nitrate
       if (config_use_nitrate) &
            tracerArrayCategory(tracerObject % index_nitrateConc,:) = sk

       ! DOC
       if (config_use_carbon) then
          do iBioTracers = 1, nDOC
             tracerArrayCategory(tracerObject % index_DOCConc(iBioTracer
          enddo

          ! DIC
          do iBioTracers = 1, nDIC
             tracerArrayCategory(tracerObject % index_DICConc(iBioTracer
          enddo
       endif

       ! DON
       if (config_use_DON) then
          do iBioTracers = 1, nDON
             tracerArrayCategory(tracerObject % index_DONConc(iBioTracer
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) &
            tracerArrayCategory(tracerObject % index_ammoniumConc,:) = s

       ! silicate
       if (config_use_silicate) &
            tracerArrayCategory(tracerObject % index_silicateConc,:) = s

       ! DMS, DMSPp, DMSPd
       if (config_use_DMS) then
          tracerArrayCategory(tracerObject % index_DMSConc,:) = skeletal
          tracerArrayCategory(tracerObject % index_DMSPpConc,:) = skelet
          tracerArrayCategory(tracerObject % index_DMSPdConc,:) = skelet
       endif

       ! nonreactive mobile tracer
       if (config_use_nonreactive) &
            tracerArrayCategory(tracerObject % index_nonreactiveConc,:) 
       ! humic material
       if (config_use_humics) &
            tracerArrayCategory(tracerObject % index_humicsConc,:) = ske

       ! Particulate and dissovled Iron
       if (config_use_iron) then
          do iBioTracers = 1, nParticulateIron
             tracerArrayCategory(tracerObject % index_particulateIronCon
                  skeletalParticulateIronConc(iBioTracers,:,iCell)
          enddo
          do iBioTracers = 1, nDissolvedIron
             tracerArrayCategory(tracerObject % index_dissolvedIronConc(
                  skeletalDissolvedIronConc(iBioTracers,:,iCell)
          enddo
       endif

    elseif (config_use_vertical_tracers) then

       ! Fraction of biogeochemical tracer in the mobile phase
       do iLayers = 1, tracerObject % nBioTracers
          tracerArrayCategory(tracerObject % index_mobileFraction+iLayer
       enddo

       ! algal nitrogen
       if (config_use_vertical_biochemistry) then
          iBioCount = 0
          do iBioTracers = 1, nAlgae
             do iLayers = 1,nBioLayersP3
                iBiocount = iBiocount + 1
                tracerArrayCategory(tracerObject % index_algaeConc(iBioT
                     verticalAlgaeConc(iBioCount,:,iCell)
             enddo
          enddo
       endif

       ! nitrate
       if (config_use_nitrate) then
          do iLayers = 1, nBioLayersP3
             tracerArrayCategory(tracerObject % index_nitrateConc + iLay
                  verticalNitrateConc(iLayers,:,iCell)
          enddo
       endif

       ! DOC
       if (config_use_carbon) then
          iBioCount = 0
          do iBioTracers = 1, nDOC
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerArrayCategory(tracerObject % index_DOCConc(iBioTra
                     verticalDOCConc(iBioCount,:,iCell)
             enddo
          enddo
          iBioCount = 0

          ! DIC
          do iBioTracers = 1, nDIC
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerArrayCategory(tracerObject % index_DICConc(iBioTra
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
                tracerArrayCategory(tracerObject % index_DONConc(iBioTra
                     verticalDONConc(iBioCount,:,iCell)
             enddo
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) then
          do iLayers = 1, nBioLayersP3
             tracerArrayCategory(tracerObject % index_ammoniumConc + iLa
                  verticalAmmoniumConc(iLayers,:,iCell)
          enddo
       endif

       ! silicate
       if (config_use_silicate) then
          do iLayers = 1, nBioLayersP3
             tracerArrayCategory(tracerObject % index_silicateConc+iLaye
                  verticalSilicateConc(iLayers,:,iCell)
          enddo
       endif

       ! DMS, DMSPp, DMSPd
       if (config_use_DMS) then
          do iLayers = 1, nBioLayersP3
             tracerArrayCategory(tracerObject % index_DMSConc+iLayers-1,
             tracerArrayCategory(tracerObject % index_DMSPpConc+iLayers-
             tracerArrayCategory(tracerObject % index_DMSPdConc+iLayers-
          enddo
       endif

       ! nonreactive purely mobile tracers
       if (config_use_nonreactive) then
          do iLayers = 1, nBioLayersP3
             tracerArrayCategory(tracerObject % index_nonreactiveConc+iL
                  verticalNonreactiveConc(iLayers,:,iCell)
          enddo
       endif

       ! humic material
       if (config_use_humics) then
          do iLayers = 1, nBioLayersP3
             tracerArrayCategory(tracerObject % index_humicsConc+iLayers
          enddo
       endif

       ! particulate and dissolved Iron
       if (config_use_iron) then
          iBioCount = 0
          do iBioTracers = 1, nParticulateIron
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerArrayCategory(tracerObject % index_particulateIron
                     verticalParticulateIronConc(iBioCount,:,iCell)
             enddo
          enddo
          iBioCount = 0
          do iBioTracers = 1, nDissolvedIron
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerArrayCategory(tracerObject % index_dissolvedIronCo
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
                tracerArrayCategory(tracerObject % index_verticalAerosol
                     verticalAerosolsConc(iBioCount,:,iCell)
             enddo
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

    real(kind=RKIND), dimension(:,:), intent(in) :: &
         tracerArrayCategory

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_skeletal_biochemistry, &
         config_use_vertical_biochemistry, &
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
         brineFraction, &
         mobileFraction

    integer :: &
         iBioTracers, &
         iBioCount, &
         iLayers

    call MPAS_pool_get_config(block % configs, "config_use_skeletal_bioc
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
    call MPAS_pool_get_array(tracers, "brineFraction", brineFraction, 1)
    call MPAS_pool_get_array(tracers, "mobileFraction", mobileFraction, 

    ! biogeochemistry
    ! brine height fraction
    if (config_use_brine) &
         brineFraction(1,:,iCell) = tracerArrayCategory(tracerObject % i

    if (config_use_skeletal_biochemistry) then

       ! algal nitrogen
       do iBioTracers = 1, nAlgae
          skeletalAlgaeConc(iBioTracers,:,iCell) = &
               tracerArrayCategory(tracerObject % index_algaeConc(iBioTr
       enddo

       ! nitrate
       if (config_use_nitrate) &
            skeletalNitrateConc(1,:,iCell) = tracerArrayCategory(tracerO

       if (config_use_carbon) then

          ! DOC
          do iBioTracers = 1, nDOC
             skeletalDOCConc(iBioTracers,:,iCell) = &
                  tracerArrayCategory(tracerObject % index_DOCConc(iBioT
          enddo

          ! DIC
          do iBioTracers = 1, nDIC
             skeletalDICConc(iBioTracers,:,iCell) = &
                  tracerArrayCategory(tracerObject % index_DICConc(iBioT
          enddo
       endif

       ! DON
       if (config_use_DON) then
          do iBioTracers = 1, nDON
             skeletalDONConc(iBioTracers,:,iCell) = tracerArrayCategory(
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) &
            skeletalAmmoniumConc(1,:,iCell) = tracerArrayCategory(tracer
       ! silicate
       if (config_use_silicate) &
            skeletalSilicateConc(1,:,iCell) = tracerArrayCategory(tracer
       ! DNS, DMSPp, DMSPd
       if (config_use_DMS) then
          skeletalDMSConc(1,:,iCell) = tracerArrayCategory(tracerObject 
          skeletalDMSPpConc(1,:,iCell) = tracerArrayCategory(tracerObjec
          skeletalDMSPdConc(1,:,iCell) = tracerArrayCategory(tracerObjec
       endif

       ! nonreactive tracer
       if (config_use_nonreactive) &
            skeletalNonreactiveConc(1,:,iCell) = tracerArrayCategory(tra
       ! humic material
       if (config_use_humics) &
            skeletalHumicsConc(1,:,iCell) = tracerArrayCategory(tracerOb

       if (config_use_iron) then

          ! Particulate Iron
          do iBioTracers = 1, nParticulateIron
             skeletalParticulateIronConc(iBioTracers,:,iCell) = &
                  tracerArrayCategory(tracerObject % index_particulateIr
          enddo

          ! Dissolved Iron
          do iBioTracers = 1, nDissolvedIron
             skeletalDissolvedIronConc(iBioTracers,:,iCell) = &
                  tracerArrayCategory(tracerObject % index_dissolvedIron
          enddo
       endif

    elseif (config_use_vertical_tracers) then

       ! fraction of biogeochemical tracer in the mobile phase
       do iLayers = 1, tracerObject % nBioTracers
          mobileFraction(iLayers,:,iCell) = tracerArrayCategory(tracerOb
       enddo

       if (config_use_vertical_biochemistry) then
          iBioCount = 0

          ! algal nitrogen
          do iBioTracers = 1, nAlgae
             do iLayers = 1,nBioLayersP3
                iBiocount = iBiocount + 1
                verticalAlgaeConc(iBioCount,:,iCell) = &
                     tracerArrayCategory(tracerObject % index_algaeConc(
             enddo
          enddo
       endif

       ! nitrate
       if (config_use_nitrate) then
          do iLayers = 1, nBioLayersP3
             verticalNitrateConc(iLayers,:,iCell) = &
                  tracerArrayCategory(tracerObject % index_nitrateConc +
          enddo
       endif

       if (config_use_carbon) then
          iBioCount = 0

          ! DOC
          do iBioTracers = 1, nDOC
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalDOCConc(iBioCount,:,iCell) = &
                     tracerArrayCategory(tracerObject % index_DOCConc(iB
             enddo
          enddo
          iBioCount = 0

          ! DIC
          do iBioTracers = 1, nDIC
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalDICConc(iBioCount,:,iCell) = &
                     tracerArrayCategory(tracerObject % index_DICConc(iB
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
                     tracerArrayCategory(tracerObject % index_DONConc(iB
             enddo
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) then
          do iLayers = 1, nBioLayersP3
             verticalAmmoniumConc(iLayers,:,iCell) = &
                  tracerArrayCategory(tracerObject % index_ammoniumConc 
          enddo
       endif

       ! silicate
       if (config_use_silicate) then
          do iLayers = 1, nBioLayersP3
             verticalSilicateConc(iLayers,:,iCell) = &
                  tracerArrayCategory(tracerObject % index_silicateConc+
          enddo
       endif

       ! DMS, DMSPp, DMSPd
       if (config_use_DMS) then
          do iLayers = 1, nBioLayersP3
             verticalDMSConc(iLayers,:,iCell) = tracerArrayCategory(trac
             verticalDMSPpConc(iLayers,:,iCell) = tracerArrayCategory(tr
             verticalDMSPdConc(iLayers,:,iCell) = tracerArrayCategory(tr
          enddo
       endif

       ! nonreactive tracer
       if (config_use_nonreactive) then
          do iLayers = 1, nBioLayersP3
             verticalNonreactiveConc(iLayers,:,iCell) = &
                  tracerArrayCategory(tracerObject % index_nonreactiveCo
          enddo
       endif

       ! humic material
       if (config_use_humics) then
          do iLayers = 1, nBioLayersP3
             verticalHumicsConc(iLayers,:,iCell) = tracerArrayCategory(t
          enddo
       endif

       if (config_use_iron) then
          iBioCount = 0

          ! particulate iron
          do iBioTracers = 1, nParticulateIron
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalParticulateIronConc(iBioCount,:,iCell) = &
                     tracerArrayCategory(tracerObject % index_particulat
             enddo
          enddo
          iBioCount = 0

          ! dissolved iron
          do iBioTracers = 1, nDissolvedIron
             do iLayers = 1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalDissolvedIronConc(iBioCount,:,iCell) = &
                     tracerArrayCategory(tracerObject % index_dissolvedI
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
                     tracerArrayCategory(tracerObject % index_verticalAe
             enddo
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

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    real(kind=RKIND), dimension(:), intent(inout) :: &
         tracerArrayCell

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_skeletal_biochemistry, &
         config_use_vertical_biochemistry, &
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
    call MPAS_pool_get_array(tracers_aggregate, "brineFractionCell", bri

    ! biogeochemistry
    ! brine height fraction
    if (config_use_brine) &
         tracerArrayCell(tracerObject % index_brineFraction)  = brineFra

    if (config_use_skeletal_biochemistry) then

       ! algal nitrogen
       do iBioTracers = 1, nAlgae
          tracerArrayCell(tracerObject % index_algaeConc(iBioTracers)) =
       enddo

       ! nitrate
       if (config_use_nitrate) &
            tracerArrayCell(tracerObject % index_nitrateConc)  = skeleta

       if (config_use_carbon) then

          ! DOC
          do iBioTracers = 1, nDOC
             tracerArrayCell(tracerObject % index_DOCConc(iBioTracers)) 
          enddo

          ! DIC
          do iBioTracers = 1, nDIC
             tracerArrayCell(tracerObject % index_DICConc(iBioTracers)) 
          enddo
       endif

       ! DON
       if (config_use_DON) then
          do iBioTracers = 1, nDON
             tracerArrayCell(tracerObject % index_DONConc(iBioTracers)) 
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) &
            tracerArrayCell(tracerObject % index_ammoniumConc)  = skelet

       ! silicate
       if (config_use_silicate) &
            tracerArrayCell(tracerObject % index_silicateConc)  = skelet

       ! DMS, DMSPp, DMSPd
       if (config_use_DMS) then
          tracerArrayCell(tracerObject % index_DMSConc)  = skeletalDMSCo
          tracerArrayCell(tracerObject % index_DMSPpConc) = skeletalDMSP
          tracerArrayCell(tracerObject % index_DMSPdConc) = skeletalDMSP
       endif

       ! nonreactive tracer
       if (config_use_nonreactive) &
            tracerArrayCell(tracerObject % index_nonreactiveConc) = skel
       ! humic material
       if (config_use_humics) &
            tracerArrayCell(tracerObject % index_humicsConc)  = skeletal

       if (config_use_iron) then

          ! particulate iron
          do iBioTracers = 1, nParticulateIron
             tracerArrayCell(tracerObject % index_particulateIronConc(iB
                  skeletalParticulateIronConcCell(iBioTracers,iCell)
          enddo

          ! dissolved iron
          do iBioTracers = 1, nDissolvedIron
             tracerArrayCell(tracerObject % index_dissolvedIronConc(iBio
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
                tracerArrayCell(tracerObject % index_algaeConc(iBioTrace
                     verticalAlgaeConcCell(iBioCount,iCell)
                verticalAlgaeIceCell(iLayers+iIceCount,iCell) = vertical
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBiocount = iBiocount + 1
                tracerArrayCell(tracerObject % index_algaeConc(iBioTrace
                     verticalAlgaeConcCell(iBioCount,iCell)
             enddo
          enddo
       endif

       ! nitrate
       if (config_use_nitrate) then
          do iLayers = 1, nBioLayersP1
             tracerArrayCell(tracerObject % index_nitrateConc + iLayers-
             verticalNitrateIceCell(iLayers,iCell) = verticalNitrateConc
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             tracerArrayCell(tracerObject % index_nitrateConc + iLayers-
          enddo
       endif

       if (config_use_carbon) then
          iBioCount = 0

          ! DOC
          do iBioTracers = 1, nDOC
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                tracerArrayCell(tracerObject % index_DOCConc(iBioTracers
                     verticalDOCConcCell(iBioCount,iCell)
                verticalDOCIceCell(iLayers+iIceCount,iCell) = verticalDO
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerArrayCell(tracerObject % index_DOCConc(iBioTracers
                     verticalDOCConcCell(iBioCount,iCell)
             enddo
          enddo
          iBioCount = 0

          ! DIC
          do iBioTracers = 1, nDIC
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                tracerArrayCell(tracerObject % index_DICConc(iBioTracers
                     verticalDICConcCell(iBioCount,iCell)
                verticalDICIceCell(iLayers+iIceCount,iCell) = verticalDI
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerArrayCell(tracerObject % index_DICConc(iBioTracers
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
                tracerArrayCell(tracerObject % index_DONConc(iBioTracers
                     verticalDONConcCell(iBioCount,iCell)
                verticalDONIceCell(iLayers+iIceCount,iCell) = verticalDO
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerArrayCell(tracerObject % index_DONConc(iBioTracers
                     verticalDONConcCell(iBioCount,iCell)
             enddo
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) then
          do iLayers = 1, nBioLayersP1
             tracerArrayCell(tracerObject % index_ammoniumConc + iLayers
                  verticalAmmoniumConcCell(iLayers,iCell)
             verticalAmmoniumIceCell(iLayers,iCell) = verticalAmmoniumCo
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             tracerArrayCell(tracerObject % index_ammoniumConc + iLayers
                  verticalAmmoniumConcCell(iLayers,iCell)
          enddo
       endif

       ! silicate
       if (config_use_silicate) then
          do iLayers = 1, nBioLayersP1
             tracerArrayCell(tracerObject % index_silicateConc+iLayers-1
             verticalSilicateIceCell(iLayers,iCell) = verticalSilicateCo
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             tracerArrayCell(tracerObject % index_silicateConc+iLayers-1
          enddo
       endif

       ! DMS, DMSPp, DMSPd
       if (config_use_DMS) then
          do iLayers = 1, nBioLayersP1
             tracerArrayCell(tracerObject % index_DMSConc+iLayers-1)  = 
             tracerArrayCell(tracerObject % index_DMSPpConc+iLayers-1)  
             tracerArrayCell(tracerObject % index_DMSPdConc+iLayers-1)  
             verticalDMSIceCell(iLayers,iCell)  = verticalDMSConcCell(iL
             verticalDMSPpIceCell(iLayers,iCell)  = verticalDMSPpConcCel
             verticalDMSPdIceCell(iLayers,iCell)  = verticalDMSPdConcCel
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             tracerArrayCell(tracerObject % index_DMSConc+iLayers-1)  = 
             tracerArrayCell(tracerObject % index_DMSPpConc+iLayers-1)  
             tracerArrayCell(tracerObject % index_DMSPdConc+iLayers-1)  
          enddo
       endif

       ! nonreactive
       if (config_use_nonreactive) then
          do iLayers = 1, nBioLayersP1
             tracerArrayCell(tracerObject % index_nonreactiveConc+iLayer
                  verticalNonreactiveConcCell(iLayers,iCell)
             verticalNonreactiveIceCell(iLayers,iCell) = verticalNonreac
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             tracerArrayCell(tracerObject % index_nonreactiveConc+iLayer
                  verticalNonreactiveConcCell(iLayers,iCell)
          enddo
       endif

       ! humic material
       if (config_use_humics) then
          do iLayers = 1, nBioLayersP1
             tracerArrayCell(tracerObject % index_humicsConc+iLayers-1) 
             verticalHumicsIceCell(iLayers,iCell) = verticalHumicsConcCe
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             tracerArrayCell(tracerObject % index_humicsConc+iLayers-1) 
          enddo
       endif

       if (config_use_iron) then
          iBioCount = 0

          ! particulate iron
          do iBioTracers = 1, nParticulateIron
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                tracerArrayCell(tracerObject % index_particulateIronConc
                     verticalParticulateIronConcCell(iBioCount,iCell)
                verticalParticulateIronIceCell(iLayers+iIceCount,iCell) 
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerArrayCell(tracerObject % index_particulateIronConc
                     verticalParticulateIronConcCell(iBioCount,iCell)
             enddo
          enddo
          iBioCount = 0

          ! dissolved iron
          do iBioTracers = 1, nDissolvedIron
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                tracerArrayCell(tracerObject % index_dissolvedIronConc(i
                     verticalDissolvedIronConcCell(iBioCount,iCell)
                verticalDissolvedIronIceCell(iLayers+iIceCount,iCell) = 
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerArrayCell(tracerObject % index_dissolvedIronConc(i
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
                tracerArrayCell(tracerObject % index_verticalAerosolsCon
                     verticalAerosolsConcCell(iBioCount,iCell)
                verticalAerosolsIceCell(iLayers+iIceCount,iCell) = verti
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                tracerArrayCell(tracerObject % index_verticalAerosolsCon
                     verticalAerosolsConcCell(iBioCount,iCell)
             enddo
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

    real(kind=RKIND), dimension(:), intent(in) :: &
         tracerArrayCell

    integer, intent(in) :: &
         iCell

    logical, pointer :: &
         config_use_skeletal_biochemistry, &
         config_use_vertical_biochemistry, &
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
         tracers_aggregate, &
         biogeochemistry

    real(kind=RKIND), dimension(:), pointer :: &
         brineFractionCell, &
         carbonToNitrogenRatioAlgae, &
         carbonToNitrogenRatioDON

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
         verticalAerosolsIceCell, &
         verticalAerosolsSnowCell, &
         verticalDOCLabileIceCell, &
         verticalAlgaeTotalCarbonIceCell, &
         verticalBCTotalIceCell, &
         verticalDustTotalIceCell, &
         verticalBCTotalSnowCell, &
         verticalDustTotalSnowCell

    integer :: &
         iBioTracers, &
         iBioCount, &
         iLayers, &
         iIceCount, &
         iSnowCount, &
         nAeroType

    call MPAS_pool_get_config(block % configs, "config_use_skeletal_bioc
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
    call MPAS_pool_get_dimension(block % dimensions, "nBioLayersP1", nBi
    call MPAS_pool_get_dimension(block % dimensions, "nzAerosols", nzAer
    call MPAS_pool_get_dimension(block % dimensions, "nAlgae", nAlgae)
    call MPAS_pool_get_dimension(block % dimensions, "nDOC", nDOC)
    call MPAS_pool_get_dimension(block % dimensions, "nDIC", nDIC)
    call MPAS_pool_get_dimension(block % dimensions, "nDON", nDON)
    call MPAS_pool_get_dimension(block % dimensions, "nParticulateIron",
    call MPAS_pool_get_dimension(block % dimensions, "nDissolvedIron", n

    call MPAS_pool_get_subpool(block % structs, "tracers_aggregate", tra
    call MPAS_pool_get_subpool(block % structs, "biogeochemistry", bioge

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
    call MPAS_pool_get_array(tracers_aggregate, "verticalAerosolsSnowCel
    call MPAS_pool_get_array(tracers_aggregate, "brineFractionCell", bri
    call MPAS_pool_get_array(tracers_aggregate, "verticalAlgaeTotalCarbo
    call MPAS_pool_get_array(tracers_aggregate, "verticalDOCLabileIceCel
    call MPAS_pool_get_array(tracers_aggregate, "verticalBCTotalIceCell"
    call MPAS_pool_get_array(tracers_aggregate, "verticalDustTotalIceCel
    call MPAS_pool_get_array(tracers_aggregate, "verticalDustTotalSnowCe
    call MPAS_pool_get_array(tracers_aggregate, "verticalBCTotalSnowCell
    call MPAS_pool_get_array(biogeochemistry, "carbonToNitrogenRatioAlga
    call MPAS_pool_get_array(biogeochemistry, "carbonToNitrogenRatioDON"

    ! biogeochemistry
    ! brine height fraction
    if (config_use_brine) &
         brineFractionCell(iCell) = tracerArrayCell(tracerObject % index

    if (config_use_skeletal_biochemistry) then

       ! algal nitrogen
       do iBioTracers = 1, nAlgae
          skeletalAlgaeConcCell(iBioTracers,iCell) = tracerArrayCell(tra
       enddo

       ! nitrate
       if (config_use_nitrate) &
            skeletalNitrateConcCell(1,iCell) = tracerArrayCell(tracerObj

       if (config_use_carbon) then

          ! DOC
          do iBioTracers = 1, nDOC
             skeletalDOCConcCell(iBioTracers,iCell) =  tracerArrayCell(t
          enddo

          ! DIC
          do iBioTracers = 1, nDIC
             skeletalDICConcCell(iBioTracers,iCell) = tracerArrayCell(tr
          enddo
       endif

       ! DON
       if (config_use_DON) then
          do iBioTracers = 1, nDON
             skeletalDONConcCell(iBioTracers,iCell) = tracerArrayCell(tr
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) &
            skeletalAmmoniumConcCell(1,iCell) = tracerArrayCell(tracerOb

       ! silicate
       if (config_use_silicate) &
            skeletalSilicateConcCell(1,iCell) = tracerArrayCell(tracerOb

       ! DMS
       if (config_use_DMS) then
          skeletalDMSConcCell(1,iCell) = tracerArrayCell(tracerObject % 
          skeletalDMSPpConcCell(1,iCell) = tracerArrayCell(tracerObject 
          skeletalDMSPdConcCell(1,iCell) = tracerArrayCell(tracerObject 
       endif

       ! nonreactive tracer
       if (config_use_nonreactive) &
            skeletalNonreactiveConcCell(1,iCell) = tracerArrayCell(trace
       ! humic material
       if (config_use_humics) &
            skeletalHumicsConcCell(1,iCell) = tracerArrayCell(tracerObje

       if (config_use_iron) then

          ! particulate iron
          do iBioTracers = 1, nParticulateIron
             skeletalParticulateIronConcCell(iBioTracers,iCell) = &
                  tracerArrayCell(tracerObject % index_particulateIronCo
          enddo

          ! dissolved iron
          do iBioTracers = 1, nDissolvedIron
             skeletalDissolvedIronConcCell(iBioTracers,iCell) = &
                  tracerArrayCell(tracerObject % index_dissolvedIronConc
          enddo
       endif

    elseif (config_use_vertical_tracers) then

       if (config_use_vertical_biochemistry) then
          iBioCount = 0

          ! algal nitrogen
          do iBioTracers = 1, nAlgae
             iIceCount = (iBioTracers-1)*nBioLayersP1
             verticalAlgaeTotalCarbonIceCell(:,iCell) = 0.0_RKIND

             do iLayers = 1,nBioLayersP1
                iBiocount = iBiocount + 1
                verticalAlgaeConcCell(iBioCount,iCell) = &
                     tracerArrayCell(tracerObject % index_algaeConc(iBio
                verticalAlgaeIceCell(iLayers+iIceCount,iCell) = vertical
                verticalAlgaeTotalCarbonIceCell(iLayers,iCell) = vertica
                   carbonToNitrogenRatioAlgae(iBioTracers) * verticalAlg
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBiocount = iBiocount + 1
                verticalAlgaeConcCell(iBioCount,iCell) = &
                     tracerArrayCell(tracerObject % index_algaeConc(iBio
             enddo
          enddo
       endif

       ! nitrate
       if (config_use_nitrate) then
          do iLayers = 1, nBioLayersP1
             verticalNitrateConcCell(iLayers,iCell) = tracerArrayCell(tr
             verticalNitrateIceCell(iLayers,iCell) = verticalNitrateConc
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             verticalNitrateConcCell(iLayers,iCell) = tracerArrayCell(tr
          enddo
       endif

       if (config_use_carbon) then
          iBioCount = 0
          verticalDOCLabileIceCell(:,iCell) = 0.0_RKIND

          ! DOC
          do iBioTracers = 1, nDOC
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                verticalDOCConcCell(iBioCount,iCell) = &
                     tracerArrayCell(tracerObject % index_DOCConc(iBioTr
                verticalDOCIceCell(iLayers+iIceCount,iCell) = verticalDO
                verticalDOCLabileIceCell(iLayers, iCell) = verticalDOCLa
                   verticalDOCConcCell(iBioCount,iCell)
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalDOCConcCell(iBioCount,iCell) = &
                     tracerArrayCell(tracerObject % index_DOCConc(iBioTr
             enddo
          enddo
          iBioCount = 0

          ! DIC
          do iBioTracers = 1, nDIC
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                verticalDICConcCell(iBioCount,iCell) = &
                     tracerArrayCell(tracerObject % index_DICConc(iBioTr
                verticalDICIceCell(iLayers+iIceCount,iCell) = verticalDI
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalDICConcCell(iBioCount,iCell) = &
                     tracerArrayCell(tracerObject % index_DICConc(iBioTr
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
                     tracerArrayCell(tracerObject % index_DONConc(iBioTr
                verticalDONIceCell(iLayers+iIceCount,iCell) = verticalDO
                verticalDOCLabileIceCell(iLayers, iCell) = verticalDOCLa
                   verticalDONConcCell(iBioCount,iCell) * carbonToNitrog
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalDONConcCell(iBioCount,iCell) = &
                     tracerArrayCell(tracerObject % index_DONConc(iBioTr
             enddo
          enddo
       endif

       ! ammonium
       if (config_use_ammonium) then
          do iLayers = 1, nBioLayersP1
             verticalAmmoniumConcCell(iLayers,iCell) = &
                  tracerArrayCell(tracerObject % index_ammoniumConc + iL
             verticalAmmoniumIceCell(iLayers,iCell) = verticalAmmoniumCo
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             verticalAmmoniumConcCell(iLayers,iCell) = &
                  tracerArrayCell(tracerObject % index_ammoniumConc + iL
          enddo
       endif

       ! silicate
       if (config_use_silicate) then
          do iLayers = 1, nBioLayersP1
             verticalSilicateConcCell(iLayers,iCell) = tracerArrayCell(t
             verticalSilicateIceCell(iLayers,iCell) = verticalSilicateCo
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             verticalSilicateConcCell(iLayers,iCell) = tracerArrayCell(t
          enddo
       endif

       ! DMS, DMSPp, DMSPd
       if (config_use_DMS) then
          do iLayers = 1, nBioLayersP1
             verticalDMSConcCell(iLayers,iCell) = tracerArrayCell(tracer
             verticalDMSPpConcCell(iLayers,iCell) = tracerArrayCell(trac
             verticalDMSPdConcCell(iLayers,iCell) = tracerArrayCell(trac
             verticalDMSIceCell(iLayers,iCell)  = verticalDMSConcCell(iL
             verticalDMSPpIceCell(iLayers,iCell)  = verticalDMSPpConcCel
             verticalDMSPdIceCell(iLayers,iCell)  = verticalDMSPdConcCel
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             verticalDMSConcCell(iLayers,iCell) = tracerArrayCell(tracer
             verticalDMSPpConcCell(iLayers,iCell) = tracerArrayCell(trac
             verticalDMSPdConcCell(iLayers,iCell) = tracerArrayCell(trac
          enddo
       endif

       ! nonreactive tracer
       if (config_use_nonreactive) then
          do iLayers = 1, nBioLayersP1
             verticalNonreactiveConcCell(iLayers,iCell) = &
                  tracerArrayCell(tracerObject % index_nonreactiveConc+i
             verticalNonreactiveIceCell(iLayers,iCell) = verticalNonreac
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             verticalNonreactiveConcCell(iLayers,iCell) = &
                  tracerArrayCell(tracerObject % index_nonreactiveConc+i
          enddo
       endif

       ! humic material
       if (config_use_humics) then
          do iLayers = 1, nBioLayersP1
             verticalHumicsConcCell(iLayers,iCell) = tracerArrayCell(tra
             verticalHumicsIceCell(iLayers,iCell) = verticalHumicsConcCe
          enddo
          do iLayers = nBioLayersP1+1, nBioLayersP3
             verticalHumicsConcCell(iLayers,iCell) = tracerArrayCell(tra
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
                     tracerArrayCell(tracerObject % index_particulateIro
                verticalDissolvedIronIceCell(iLayers+iIceCount,iCell) = 
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalParticulateIronConcCell(iBioCount,iCell) = &
                     tracerArrayCell(tracerObject % index_particulateIro
             enddo
          enddo
          iBioCount = 0

          ! dissolved iron
          do iBioTracers = 1, nDissolvedIron
             iIceCount = (iBioTracers-1)*nBioLayersP1

             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                verticalDissolvedIronConcCell(iBioCount,iCell) = &
                     tracerArrayCell(tracerObject % index_dissolvedIronC
                verticalDissolvedIronIceCell(iLayers+iIceCount,iCell) = 
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalDissolvedIronConcCell(iBioCount,iCell) = &
                     tracerArrayCell(tracerObject % index_dissolvedIronC
             enddo
          enddo
       endif

       ! black carbon and dust aerosols
       if (config_use_zaerosols) then
          iBioCount = 0
          verticalDustTotalIceCell(:,iCell) = 0.0_RKIND
          verticalBCTotalIceCell(:,iCell) = 0.0_RKIND
          verticalDustTotalSnowCell(:,iCell) = 0.0_RKIND
          verticalBCTotalSnowCell(:,iCell) = 0.0_RKIND

          do iBioTracers = 1, nzAerosols
             iIceCount = (iBioTracers-1)*nBioLayersP1
             iSnowCount = (iBioTracers-1)*2
             nAeroType = 1
             if (iBioTracers .gt. 2) nAeroType = 0
             do iLayers = 1,nBioLayersP1
                iBioCount = iBioCount + 1
                verticalAerosolsConcCell(iBioCount,iCell) = &
                     tracerArrayCell(tracerObject % index_verticalAeroso
                verticalAerosolsIceCell(iLayers+iIceCount,iCell) = verti
                verticalBCTotalIceCell(iLayers, iCell) = verticalBCTotal
                      verticalAerosolsConcCell(iBioCount,iCell)
                verticalDustTotalIceCell(iLayers, iCell) = verticalDustT
                      verticalAerosolsConcCell(iBioCount,iCell)
             enddo
             do iLayers = nBioLayersP1+1,nBioLayersP3
                iBioCount = iBioCount + 1
                verticalAerosolsConcCell(iBioCount,iCell) = &
                     tracerArrayCell(tracerObject % index_verticalAeroso
                verticalAerosolsSnowCell(iLayers-nBioLayersP1+iSnowCount
                     verticalAerosolsConcCell(iBioCount,iCell)
                verticalBCTotalSnowCell(iLayers-nBioLayersP1, iCell) = v
                      nAeroType * verticalAerosolsConcCell(iBioCount,iCe
                verticalDustTotalSnowCell(iLayers-nBioLayersP1,iCell) = 
                      (1-nAeroType) * verticalAerosolsConcCell(iBioCount
             enddo
          enddo
       endif
    endif

  end subroutine get_cice_biogeochemistry_tracer_array_cell

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  define_total_biogeochemistry_array_cell
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 16rd September 2024
!> \details
!>
!   Defines total ice and snow arrays for biogeochemistry and aerosols d
!
!-----------------------------------------------------------------------

  subroutine define_total_biogeochemistry_array_cell(block, tracerObject
         totalVerticalBioSnowCell, iCell)

    type(block_type), intent(in) :: &
         block

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    real(kind=RKIND), dimension(:), intent(in):: &
         totalVerticalBioIceCell, &
         totalVerticalBioSnowCell

    integer, intent(in) :: &
         iCell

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

    integer, pointer :: &
         nAlgae, &
         nDOC, &
         nDIC, &
         nDON, &
         nParticulateIron, &
         nDissolvedIron, &
         nzAerosols

    type(MPAS_pool_type), pointer :: &
         biogeochemistry

    real(kind=RKIND), dimension(:), pointer :: &
         totalVerticalDiatomIce, &
         totalVerticalSmallPlanktonIce, &
         totalVerticalPhaeocystisIce, &
         totalVerticalNitrateIce, &
         totalVerticalPolysaccharidsIce, &
         totalVerticalLipidsIce, &
         totalVerticalDICIce, &
         totalVerticalAmmoniumIce, &
         totalVerticalSilicateIce, &
         totalVerticalDMSPpIce, &
         totalVerticalDMSPdIce, &
         totalVerticalDMSIce, &
         totalVerticalNonreactiveIce, &
         totalVerticalHumicsIce, &
         totalVerticalProteinsIce, &
         totalVerticalDissolvedIronIce, &
         totalVerticalParticulateIronIce, &
         totalVerticalDustIce, &
         totalVerticalDustSnow, &
         totalVerticalBC1Ice, &
         totalVerticalBC1Snow, &
         totalVerticalBC2Ice, &
         totalVerticalBC2Snow, &
         totalVerticalBCIce, &
         totalVerticalBCSnow, &
         totalVerticalDissolvedIronSnow, &
         totalVerticalAlgaeCarbonIce, &
         totalVerticalDOCLabileIce, &
         carbonToNitrogenRatioAlgae, &
         carbonToNitrogenRatioDON

    call MPAS_pool_get_config(block % configs, "config_use_vertical_bioc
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

    call MPAS_pool_get_dimension(block % dimensions, "nzAerosols", nzAer
    call MPAS_pool_get_dimension(block % dimensions, "nAlgae", nAlgae)
    call MPAS_pool_get_dimension(block % dimensions, "nDOC", nDOC)
    call MPAS_pool_get_dimension(block % dimensions, "nDIC", nDIC)
    call MPAS_pool_get_dimension(block % dimensions, "nDON", nDON)
    call MPAS_pool_get_dimension(block % dimensions, "nParticulateIron",
    call MPAS_pool_get_dimension(block % dimensions, "nDissolvedIron", n

    call MPAS_pool_get_subpool(block % structs, "biogeochemistry", bioge

    call MPAS_pool_get_array(biogeochemistry, "totalVerticalDiatomIce", 
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalSmallPlankto
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalPhaeocystisI
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalPolysacchari
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalLipidsIce", 
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalDICIce", tot
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalProteinsIce"
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalNitrateIce",
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalSilicateIce"
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalAmmoniumIce"
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalDMSIce", tot
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalDMSPpIce", t
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalDMSPdIce", t
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalNonreactiveI
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalHumicsIce", 
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalParticulateI
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalDissolvedIro
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalDissolvedIro
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalDustIce", to
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalDustSnow", t
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalBC1Ice", tot
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalBC1Snow", to
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalBC2Ice", tot
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalBC2Snow", to
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalBCIce", tota
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalBCSnow", tot
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalAlgaeCarbonI
    call MPAS_pool_get_array(biogeochemistry, "totalVerticalDOCLabileIce
    call MPAS_pool_get_array(biogeochemistry, "carbonToNitrogenRatioAlga
    call MPAS_pool_get_array(biogeochemistry, "carbonToNitrogenRatioDON"

    ! biogeochemistry

    if (config_use_vertical_biochemistry) then

       ! algal nitrogen
       totalVerticalDiatomIce(iCell) = totalVerticalBioIceCell(tracerObj
       totalVerticalAlgaeCarbonIce(iCell) = totalVerticalDiatomIce(iCell

       SELECT CASE (nAlgae)
       CASE (2)
          totalVerticalSmallPlanktonIce(iCell) = totalVerticalBioIceCell
          totalVerticalAlgaeCarbonIce(iCell) = totalVerticalAlgaeCarbonI
             totalVerticalSmallPlanktonIce(iCell) * carbonToNitrogenRati
       CASE (3)
          totalVerticalSmallPlanktonIce(iCell) = totalVerticalBioIceCell
          totalVerticalPhaeocystisIce(iCell) = totalVerticalBioIceCell(t
          totalVerticalAlgaeCarbonIce(iCell) = totalVerticalAlgaeCarbonI
             totalVerticalSmallPlanktonIce(iCell) * carbonToNitrogenRati
             totalVerticalPhaeocystisIce(iCell) * carbonToNitrogenRatioA
       END SELECT
    end if

    ! nitrate
    if (config_use_nitrate) &
      totalVerticalNitrateIce(iCell) = totalVerticalBioIceCell(tracerObj

    if (config_use_carbon) then

       ! DOC
       totalVerticalDOCLabileIce(iCell) = 0.0_RKIND
       SELECT CASE (nDOC)
       CASE (1)
          totalVerticalPolysaccharidsIce(iCell) = totalVerticalBioIceCel
          totalVerticalDOCLabileIce(iCell) = totalVerticalPolysaccharids
       CASE (2)
          totalVerticalPolysaccharidsIce(iCell) = totalVerticalBioIceCel
          totalVerticalLipidsIce(iCell) = totalVerticalBioIceCell(tracer
          totalVerticalDOCLabileIce(iCell) = totalVerticalPolysaccharids
       END SELECT

       ! DIC
       SELECT CASE (nDIC)
       CASE (1)
          totalVerticalDICIce(iCell) = totalVerticalBioIceCell(tracerObj
       END SELECT
    end if

    if (config_use_DON) then

       ! DON
       SELECT CASE (nDON)
       CASE (1)
          totalVerticalProteinsIce(iCell) = totalVerticalBioIceCell(trac
          totalVerticalDOCLabileIce(iCell) = totalVerticalDOCLabileIce(i
             totalVerticalProteinsIce(iCell)* carbonToNitrogenRatioDON(1
       END SELECT
    end if

    ! ammonium
    if (config_use_ammonium) &
      totalVerticalAmmoniumIce(iCell) = totalVerticalBioIceCell(tracerOb

    ! silicate
    if (config_use_silicate) &
      totalVerticalSilicateIce(iCell) = totalVerticalBioIceCell(tracerOb

    ! DMS, DMSPp, DMSPd
    if (config_use_DMS) then
       totalVerticalDMSIce(iCell) = totalVerticalBioIceCell(tracerObject
       totalVerticalDMSPpIce(iCell) = totalVerticalBioIceCell(tracerObje
       totalVerticalDMSPdIce(iCell) = totalVerticalBioIceCell(tracerObje
    end if

    ! nonreactive
    if (config_use_nonreactive) &
      totalVerticalNonreactiveIce(iCell) = totalVerticalBioIceCell(trace

    ! humic material (refractory DOC)
    if (config_use_humics) then
      totalVerticalHumicsIce(iCell) = totalVerticalBioIceCell(tracerObje
    end if

    if (config_use_iron) then

      ! ParticulateIron
      SELECT CASE (nParticulateIron)
      CASE (1)
         totalVerticalParticulateIronIce(iCell) = totalVerticalBioIceCel
      END SELECT

      ! DissolvedIron
      SELECT CASE (nDissolvedIron)
      CASE (1)
         totalVerticalDissolvedIronIce(iCell) = totalVerticalBioIceCell(
         totalVerticalDissolvedIronSnow(iCell) = totalVerticalBioSnowCel
      END SELECT

    end if

    ! black carbon and dust aerosols
    if (config_use_zaerosols) then

      SELECT CASE (nzAerosols)
      CASE (1)
         totalVerticalBC1Ice(iCell) = totalVerticalBioIceCell(tracerObje
         totalVerticalBC1Snow(iCell) = totalVerticalBioSnowCell(tracerOb
         totalVerticalBCIce(iCell) = totalVerticalBC1Ice(iCell)
         totalVerticalBCSnow(iCell) = totalVerticalBC1Snow(iCell)
      CASE (2)
         totalVerticalBC1Ice(iCell) = totalVerticalBioIceCell(tracerObje
         totalVerticalBC1Snow(iCell) = totalVerticalBioSnowCell(tracerOb
         totalVerticalBC2Ice(iCell) = totalVerticalBioIceCell(tracerObje
         totalVerticalBC2Snow(iCell) = totalVerticalBioSnowCell(tracerOb
         totalVerticalBCIce(iCell) = totalVerticalBC1Ice(iCell) + totalV
         totalVerticalBCSnow(iCell) = totalVerticalBC1Snow(iCell) + tota
      CASE (3)
         totalVerticalBC1Ice(iCell) = totalVerticalBioIceCell(tracerObje
         totalVerticalBC1Snow(iCell) = totalVerticalBioSnowCell(tracerOb
         totalVerticalBC2Ice(iCell) = totalVerticalBioIceCell(tracerObje
         totalVerticalBC2Snow(iCell) = totalVerticalBioSnowCell(tracerOb
         totalVerticalDustIce(iCell) = totalVerticalBioIceCell(tracerObj
         totalVerticalDustSnow(iCell) = totalVerticalBioSnowCell(tracerO
         totalVerticalBCIce(iCell) = totalVerticalBC1Ice(iCell) + totalV
         totalVerticalBCSnow(iCell) = totalVerticalBC1Snow(iCell) + tota
      END SELECT
   end if

  end subroutine define_total_biogeochemistry_array_cell

!-----------------------------------------------------------------------
! Init CICE parameters
!-----------------------------------------------------------------------

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_icepack_package_parameters
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_icepack_package_parameters(domain, tracerObject)

    type(domain_type), intent(inout) :: domain

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    ! check column configs
    call check_column_package_configs(domain)

    ! set the tracer flags
    call init_icepack_package_tracer_flags(domain)

    ! set the tracer numbers
    call init_icepack_package_tracer_sizes(domain, tracerObject)

    ! set the tracers indices
    call init_icepack_package_tracer_indices(tracerObject)

    ! set the column parameters
    call init_icepack_package_configs(domain)

  end subroutine init_icepack_package_parameters

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  check_column_package_configs
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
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
         nCategories, &
         nSnowLayers, &
         nIceLayers, &
         config_nSnowLayers, &
         config_nIceLayers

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
         config_salt_flux_coupling_type, &
         config_frazil_coupling_type, &
         config_ocean_heat_transfer_type, &
         config_sea_freezing_temperature_type, &
         config_snow_redistribution_scheme

    logical, pointer :: &
         config_calc_surface_stresses, &
         config_calc_surface_temperature, &
         config_use_form_drag, &
         config_use_level_ice, &
         config_use_level_meltponds, &
         config_use_sealevel_meltponds, &
         config_use_topo_meltponds, &
         config_include_pond_freshwater_feedback, &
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
         config_use_column_biogeochemistry, &
         config_use_column_snow_tracers, &
         config_use_effective_snow_density, &
         config_use_snow_liquid_ponds, &
         config_use_snow_grain_radius

    logical :: &
         use_meltponds

    integer :: &
         nPondSchemesActive

    real(kind=RKIND) :: &
         min_meltwater_retained_fraction, &
         max_meltwater_retained_fraction

    real(kind=RKIND), pointer :: &
         config_max_meltwater_retained_fraction_lvlponds, &
         config_min_meltwater_retained_fraction_lvlponds, &
         config_max_meltwater_retained_fraction_sealvlponds, &
         config_min_meltwater_retained_fraction_sealvlponds, &
         config_max_meltwater_retained_fraction_topoponds, &
         config_min_meltwater_retained_fraction_topoponds, &
         config_snow_to_ice_transition_depth

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nCate
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nSnow
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nIceL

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
    call MPAS_pool_get_config(domain % configs, "config_frazil_coupling_
    call MPAS_pool_get_config(domain % configs, "config_salt_flux_coupli
    call MPAS_pool_get_config(domain % configs, "config_calc_surface_str
    call MPAS_pool_get_config(domain % configs, "config_calc_surface_tem
    call MPAS_pool_get_config(domain % configs, "config_min_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_max_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_min_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_max_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_min_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_max_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_snow_to_ice_tran
    call MPAS_pool_get_config(domain % configs, "config_use_form_drag", 
    call MPAS_pool_get_config(domain % configs, "config_use_level_ice", 
    call MPAS_pool_get_config(domain % configs, "config_use_level_meltpo
    call MPAS_pool_get_config(domain % configs, "config_use_sealevel_mel
    call MPAS_pool_get_config(domain % configs, "config_use_topo_meltpon
    call MPAS_pool_get_config(domain % configs, "config_include_pond_fre
    call MPAS_pool_get_config(domain % configs, "config_ocean_heat_trans
    call MPAS_pool_get_config(domain % configs, "config_sea_freezing_tem
    call MPAS_pool_get_config(domain % configs, "config_use_brine", conf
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
    call MPAS_pool_get_config(domain % configs, "config_nSnowLayers", co
    call MPAS_pool_get_config(domain % configs, "config_nIceLayers", con
    call MPAS_pool_get_config(domain % configs, "config_use_column_snow_
    call MPAS_pool_get_config(domain % configs, "config_use_effective_sn
    call MPAS_pool_get_config(domain % configs, "config_snow_redistribut
    call MPAS_pool_get_config(domain % configs, "config_use_snow_liquid_
    call MPAS_pool_get_config(domain % configs, "config_use_snow_grain_r

    !-------------------------------------------------------------------
    ! Check values
    !-------------------------------------------------------------------

    ! check config_thermodynamics_type value
    if (.not. (trim(config_thermodynamics_type) == "BL99" .or. &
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
               trim(config_shortwave_type(1:4)) == "dEdd")) then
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
    if (.not. (trim(config_atmos_boundary_method) == "similarity" .or. &
               trim(config_atmos_boundary_method) == "constant" .or. &
               trim(config_atmos_boundary_method) == "mixed")) then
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

      ! check config_salt_flux_coupling_type value
      if (.not. (trim(config_salt_flux_coupling_type) == "constant" .or.
                         trim(config_salt_flux_coupling_type) == "progno
           call config_error("config_salt_flux_coupling_type", config_sa
      endif

      ! check for consistency in  salt coupling and frazil coupling
      if (trim(config_salt_flux_coupling_type) == "prognostic" .and. &
                          .not. (trim(config_frazil_coupling_type) == "o
         call mpas_log_write(&
              'check_column_package_configs: config_salt_flux_coupling_t
              'requires config_frazil_coupling_type=''omega-fluxes''', &
              messageType=MPAS_LOG_CRIT)
      endif

    ! check for consistency in snow vertical dimension
    if (config_nSnowLayers /= nSnowlayers) &
       call mpas_log_write(&
            'Check for inconsistencies in restart file: config_nSnowLaye
            messageType=MPAS_LOG_CRIT)

    ! check for consistency in ice vertical dimension
    if (config_nIceLayers /= nIcelayers) &
       call mpas_log_write(&
            'Check for inconsistencies in restart file: config_nIceLayer
            messageType=MPAS_LOG_CRIT)

    !-------------------------------------------------------------------
    ! Check combinations
    !-------------------------------------------------------------------

    ! check only single meltpond option on
    nPondSchemesActive = 0
    if (config_use_level_meltponds) nPondSchemesActive = nPondSchemesAct
    if (config_use_sealevel_meltponds) nPondSchemesActive = nPondSchemes
    if (config_use_topo_meltponds)  nPondSchemesActive = nPondSchemesAct
    if (nPondSchemesActive > 1) then
       call mpas_log_write(&
            'check_column_package_configs: More than one melt pond schem
            messageType=MPAS_LOG_CRIT)
    endif

         ! prognostic salt coupling is only supported with mushy thermod
         if (trim(config_salt_flux_coupling_type) == "prognostic" .and. 
          trim(config_thermodynamics_type) /= "mushy") then
            call mpas_log_write(&
              'check_column_package_configs: config_salt_flux_coupling_t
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

    ! check level ponds and level ice
    if (config_use_level_meltponds .and. .not. config_use_level_ice) the
       call mpas_log_write(&
            "check_column_package_configs: config_use_level_meltponds = 
            messageType=MPAS_LOG_CRIT)
    endif

    ! check config_snow_to_ice_transition_depth and level-ice ponds
    if (config_use_level_meltponds .and. abs(config_snow_to_ice_transiti
       call mpas_log_write(&
            "check_column_package_configs: config_use_level_meltponds = 
            messageType=MPAS_LOG_CRIT)
    endif

    ! check config_snow_to_ice_transition_depth and sea-level ponds
    if (config_use_sealevel_meltponds .and. abs(config_snow_to_ice_trans
       call mpas_log_write(&
            "check_column_package_configs: config_use_sealevel_meltponds
            messageType=MPAS_LOG_CRIT)
    endif

    if ((config_use_level_meltponds .or. config_use_sealevel_meltponds) 
       call mpas_log_write(&
            "check_column_package_configs: config_include_pond_freshwate
            messageType=MPAS_LOG_CRIT)
    endif

    ! check config_snow_redistribution_scheme
    if (trim(config_snow_redistribution_scheme) == "ITDrdg".and. .not. c
       call mpas_log_write(&
            "check_column_package_configs: config_snow_redistribution = 
            messageType=MPAS_LOG_CRIT)
    endif
    if (trim(config_snow_redistribution_scheme) == "ITDrdg".and. .not. c
       call mpas_log_write(&
            "check_column_package_configs: config_snow_redistribution = 
            messageType=MPAS_LOG_CRIT)
    endif

    ! check config_use_snow_liquid_ponds and config_use_snow_grain_radiu
    if (config_use_snow_liquid_ponds .and. .not. config_use_snow_grain_r
       call mpas_log_write(&
            "check_column_package_configs: config_use_snow_liquid_ponds 
            messageType=MPAS_LOG_CRIT)
    endif

    ! check snow grain radius and dEdd shortwave
    if (config_use_snow_grain_radius .and. .not. (trim(config_shortwave_
       call mpas_log_write(&
            "check_column_package_configs: snow grain radius requires co
            messageType=MPAS_LOG_CRIT)
    endif

    ! check dEdd shortwave if using ponds
    use_meltponds = (config_use_level_meltponds .or. config_use_sealevel
    if (trim(config_shortwave_type(1:4)) /= 'dEdd' .and. use_meltponds .
       call mpas_log_write(&
            "check_column_package_configs: config_shortwave_type(1:4)) /
            messageType=MPAS_LOG_ERR)
       call mpas_log_write(&
            ".and. config_calc_surface_temperature ==.true.", &
            messageType=MPAS_LOG_CRIT)
    endif

    ! check range of config_min_meltwater_retained_fraction and config_m
    if (config_use_level_meltponds) then
       min_meltwater_retained_fraction = config_min_meltwater_retained_f
       max_meltwater_retained_fraction = config_max_meltwater_retained_f
    elseif (config_use_sealevel_meltponds) then
       min_meltwater_retained_fraction = config_min_meltwater_retained_f
       max_meltwater_retained_fraction = config_max_meltwater_retained_f
    else ! topo meltponds
       min_meltwater_retained_fraction = config_min_meltwater_retained_f
       max_meltwater_retained_fraction = config_max_meltwater_retained_f
    endif
    if (min_meltwater_retained_fraction < 0.0_RKIND .or. &
        min_meltwater_retained_fraction > 1.0_RKIND) then
       call mpas_log_write(&
            'check_column_package_configs: config_min_meltwater_retained
            messageType=MPAS_LOG_CRIT)
    endif
    if (max_meltwater_retained_fraction < 0.0_RKIND .or. &
        max_meltwater_retained_fraction > 1.0_RKIND) then
       call mpas_log_write(&
            'check_column_package_configs: config_max_meltwater_retained
            messageType=MPAS_LOG_CRIT)
    endif

    ! check mushy physics and surface temperature calculation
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

    if (.not. config_use_column_biogeochemistry .and. (config_use_vertic
        config_use_skeletal_biochemistry .or. config_use_nitrate .or. co
        config_use_chlorophyll .or. config_use_ammonium .or. config_use_
        config_use_DMS .or. config_use_nonreactive .or. config_use_humic
        config_use_DON .or. config_use_iron)) then

       call mpas_log_write(&
            "check_column_package_configs: config_use_column_biogeochemi
            "All biogeochemistry namelist flags must also be false", &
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

    ! check that brine height is used with either aerosols or bgc
    if (config_use_brine  .and. &
         (.not. config_use_column_biogeochemistry .and. .not. config_use
       call mpas_log_write(&
            "check_column_package_configs: brine tracer must be used wit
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
!  init_icepack_package_tracer_flags
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_icepack_package_tracer_flags(domain)

    use icepack_intfc, only: &
         icepack_init_tracer_flags

    type(domain_type), intent(inout) :: domain

    logical, pointer :: &
         config_use_ice_age, &
         config_use_first_year_ice, &
         config_use_level_ice, &
         config_use_level_meltponds, &
         config_use_sealevel_meltponds, &
         config_use_topo_meltponds, &
         config_use_aerosols, &
         config_use_brine, &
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
         config_use_skeletal_biochemistry, &
         config_use_effective_snow_density, &
         config_use_snow_grain_radius, &
         config_use_floe_size_distribution

    logical :: &
         use_meltponds, &
         use_nitrogen

    call MPAS_pool_get_config(domain % configs, "config_use_ice_age", co
    call MPAS_pool_get_config(domain % configs, "config_use_first_year_i
    call MPAS_pool_get_config(domain % configs, "config_use_level_ice", 
    call MPAS_pool_get_config(domain % configs, "config_use_level_meltpo
    call MPAS_pool_get_config(domain % configs, "config_use_sealevel_mel
    call MPAS_pool_get_config(domain % configs, "config_use_topo_meltpon
    call MPAS_pool_get_config(domain % configs, "config_use_aerosols", c
    call MPAS_pool_get_config(domain % configs, "config_use_brine", conf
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
    call MPAS_pool_get_config(domain % configs, "config_use_effective_sn
    call MPAS_pool_get_config(domain % configs, "config_use_snow_grain_r
    call MPAS_pool_get_config(domain % configs, "config_use_floe_size_di

    use_nitrogen = .false.
    if (config_use_skeletal_biochemistry .or. config_use_vertical_bioche
         use_nitrogen = .true.

    use_meltponds = (config_use_level_meltponds .or. config_use_sealevel

    call icepack_init_tracer_flags(&
         tr_iage_in      = config_use_ice_age, &
         tr_FY_in        = config_use_first_year_ice, &
         tr_lvl_in       = config_use_level_ice, &
         tr_pond_in      = use_meltponds, &
         tr_pond_lvl_in  = config_use_level_meltponds, &
         tr_pond_sealvl_in = config_use_sealevel_meltponds, &
         tr_pond_topo_in = config_use_topo_meltponds, &
         tr_fsd_in       = config_use_floe_size_distribution, &
         tr_aero_in      = config_use_aerosols, &
         !tr_iso_in       = , &
         tr_brine_in     = config_use_brine, &
         tr_zaero_in     = config_use_zaerosols, &
         tr_bgc_Nit_in   = config_use_nitrate, &
         tr_bgc_N_in     = use_nitrogen, &
         tr_bgc_DON_in   = config_use_DON, &
         tr_bgc_C_in     = config_use_carbon, &
         tr_bgc_chl_in   = config_use_chlorophyll, &
         tr_bgc_Am_in    = config_use_ammonium, &
         tr_bgc_Sil_in   = config_use_silicate, &
         tr_bgc_DMS_in   = config_use_DMS, &
         tr_bgc_Fe_in    = config_use_iron, &
         tr_bgc_hum_in   = config_use_humics, &
         tr_bgc_PON_in   = config_use_nonreactive)

    call seaice_icepack_write_warnings(icepack_warnings_aborted())

  end subroutine init_icepack_package_tracer_flags

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_icepack_package_tracer_sizes
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_icepack_package_tracer_sizes(domain, tracerObject)

    use icepack_intfc, only: &
         icepack_init_tracer_sizes

    type(domain_type), intent(in) :: &
         domain

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    integer, pointer :: &
         nCategories, &
         nIceLayers, &
         nSnowLayers, &
         nFloeCategories, &
         nAerosols, &
         nBioLayers, &
         nAlgae, &
         nDOC, &
         nDIC, &
         nDON, &
         nParticulateIron, &
         nDissolvedIron, &
         nzAerosols

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nCate
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nIceL
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nSnow
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nFloe
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nBioL
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nAero
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nzAer
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nAlga
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nDOC"
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nDIC"
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nDON"
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nPart
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nDiss

    call icepack_init_tracer_sizes(&
         ncat_in      = nCategories, &
         nilyr_in     = nIceLayers, &
         nslyr_in     = nSnowLayers, &
         nblyr_in     = nBioLayers, &
         nfsd_in      = nFloeCategories, &
         !n_iso_in     = , &
         !n_aero_in    = nAerosols, &
         n_algae_in   = nAlgae, &
         n_DOC_in     = nDOC, &
         n_DON_in     = nDON, &
         n_DIC_in     = nDIC, &
         n_fed_in     = nDissolvedIron, &
         n_fep_in     = nParticulateIron, &
         n_zaero_in   = nzAerosols, &
         ntrcr_in     = tracerObject % nTracers, &
         ntrcr_o_in   = tracerObject % nTracersNotBio, &
         nbtrcr_in    = tracerObject % nBioTracers, &
         nbtrcr_sw_in = tracerObject % nBioTracersShortwave)

    call seaice_icepack_write_warnings(icepack_warnings_aborted())

  end subroutine init_icepack_package_tracer_sizes

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_icepack_package_tracer_indices
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_icepack_package_tracer_indices(tracerObject)

    use icepack_intfc, only: &
         icepack_init_tracer_indices

    type(ciceTracerObjectType), intent(in) :: &
         tracerObject

    call icepack_init_tracer_indices(&
         nt_Tsfc_in       = tracerObject % index_surfaceTemperature, &
         nt_qice_in       = tracerObject % index_iceEnthalpy, &
         nt_qsno_in       = tracerObject % index_snowEnthalpy, &
         nt_sice_in       = tracerObject % index_iceSalinity, &
         nt_fbri_in       = tracerObject % index_brineFraction, &
         nt_iage_in       = tracerObject % index_iceAge, &
         nt_FY_in         = tracerObject % index_firstYearIceArea, &
         nt_alvl_in       = tracerObject % index_levelIceArea, &
         nt_vlvl_in       = tracerObject % index_levelIceVolume, &
         nt_apnd_in       = tracerObject % index_pondArea, &
         nt_hpnd_in       = tracerObject % index_pondDepth, &
         nt_ipnd_in       = tracerObject % index_pondLidThickness, &
         nt_smice_in      = tracerObject % index_snowIceMass, &
         nt_smliq_in      = tracerObject % index_snowLiquidMass, &
         nt_rhos_in       = tracerObject % index_snowDensity, &
         nt_rsnw_in       = tracerObject % index_snowGrainRadius, &
         nt_fsd_in        = tracerObject % index_floeSizeDist, &
         !nt_isosno_in
         !nt_isoice_in
         nt_aero_in       = tracerObject % index_aerosols, &
         nt_zaero_in      = tracerObject % index_verticalAerosolsConc, &
         !nt_bgc_C_in      = tracerObject % index_algalCarbon, & ! not s
         nt_bgc_N_in      = tracerObject % index_algaeConc, &
         nt_bgc_chl_in    = tracerObject % index_algalChlorophyll, &
         nt_bgc_DOC_in    = tracerObject % index_DOCConc, &
         nt_bgc_DON_in    = tracerObject % index_DONConc, &
         nt_bgc_DIC_in    = tracerObject % index_DICConc, &
         nt_bgc_Fed_in    = tracerObject % index_dissolvedIronConc, &
         nt_bgc_Fep_in    = tracerObject % index_particulateIronConc, &
         nt_bgc_Nit_in    = tracerObject % index_nitrateConc, &
         nt_bgc_Am_in     = tracerObject % index_ammoniumConc, &
         nt_bgc_Sil_in    = tracerObject % index_silicateConc, &
         nt_bgc_DMSPp_in  = tracerObject % index_DMSPpConc, &
         nt_bgc_DMSPd_in  = tracerObject % index_DMSPdConc, &
         nt_bgc_DMS_in    = tracerObject % index_DMSConc, &
         nt_bgc_hum_in    = tracerObject % index_humicsConc, &
         nt_bgc_PON_in    = tracerObject % index_nonreactiveConc, &
         nlt_zaero_in     = tracerObject % index_verticalAerosolsConcLay
!         nlt_bgc_C_in     = tracerObject % index_algalCarbonLayer, &   
         nlt_bgc_N_in     = tracerObject % index_algaeConcLayer, &
         nlt_bgc_chl_in   = tracerObject % index_algalChlorophyllLayer, 
         nlt_bgc_DOC_in   = tracerObject % index_DOCConcLayer, &
         nlt_bgc_DON_in   = tracerObject % index_DONConcLayer, &
         nlt_bgc_DIC_in   = tracerObject % index_DICConcLayer, &
         nlt_bgc_Fed_in   = tracerObject % index_dissolvedIronConcLayer,
         nlt_bgc_Fep_in   = tracerObject % index_particulateIronConcLaye
         nlt_bgc_Nit_in   = tracerObject % index_nitrateConcLayer, &
         nlt_bgc_Am_in    = tracerObject % index_ammoniumConcLayer, &
         nlt_bgc_Sil_in   = tracerObject % index_silicateConcLayer, &
         nlt_bgc_DMSPp_in = tracerObject % index_DMSPpConcLayer, &
         nlt_bgc_DMSPd_in = tracerObject % index_DMSPdConcLayer, &
         nlt_bgc_DMS_in   = tracerObject % index_DMSConcLayer, &
         nlt_bgc_hum_in   = tracerObject % index_humicsConcLayer, &
         nlt_bgc_PON_in   = tracerObject % index_nonreactiveConcLayer, &
         nt_zbgc_frac_in  = tracerObject % index_mobileFraction, &
         nlt_chl_sw_in    = tracerObject % index_chlorophyllShortwave, &
         nlt_zaero_sw_in  = tracerObject % index_verticalAerosolsConcSho
         bio_index_o_in   = tracerObject % index_LayerIndexToDataArray, 
         bio_index_in     = tracerObject % index_LayerIndexToBioIndex)

    call seaice_icepack_write_warnings(icepack_warnings_aborted())

  end subroutine init_icepack_package_tracer_indices

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_icepack_package_configs
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_icepack_package_configs(domain)

    use icepack_intfc, only: &
         icepack_init_parameters, &
         icepack_write_parameters, &
         icepack_configure, &
         icepack_query_parameters ! debugging

    use seaice_constants, only: &
         seaicePuny, &                       ! a small number
         seaiceBigNumber, &                     ! a large number
         seaiceSecondsPerDay, &              ! number of seconds in 1 da
         seaiceDensityIce, &                 ! density of ice (kg/m^3)
         seaiceDensitySnow, &                ! density of snow (kg/m^3)
         seaiceDensitySeaWater, &            ! density of seawater (kg/m
         seaiceDensityFreshwater, &          ! density of freshwater (kg
         seaiceFreshIceSpecificHeat, &       ! specific heat of fresh ic
         seaiceWaterVaporSpecificHeat, &     ! specific heat of water va
         seaiceAirSpecificHeat, &            ! specific heat of air (J/k
         seaiceSeaWaterSpecificHeat, &       ! specific heat of ocn (J/k
         seaiceLatentHeatVaporization, &     ! latent heat, vaporization
         seaiceZvir, &                       ! rh2o/rair - 1.0
         seaiceLatentHeatSublimation, &      ! latent heat, sublimation 
         seaiceLatentHeatMelting, &          ! latent heat of melting of
         seaiceIceSurfaceMeltingTemperature, &  ! melting temp. ice top 
         seaiceSnowSurfaceMeltingTemperature, & ! melting temp. snow top
         seaiceStefanBoltzmann, &            ! J m-2 K-4 s-1
         seaiceIceSnowEmissivity, &          ! emissivity of snow and ic
         seaiceSnowSurfaceScatteringLayer, & ! snow surface scattering l
         seaiceStabilityReferenceHeight, &   ! stability reference heigh
         seaiceFreshWaterFreezingPoint, &    ! freezing temp of fresh ic
         seaiceIceSurfaceRoughness, &        ! ice surface roughness (m)
         seaiceVonKarmanConstant, &          ! Von Karman constant
         seaiceOceanAlbedo, &                ! Ocean albedo
         seaiceReferenceSalinity, &          ! ice reference salinity (p
         seaiceMaximumSalinity, &            ! ice maximum salinity (ppt
         seaiceMeltingTemperatureDepression, &  ! melting temperature de
         seaiceFrazilSalinityReduction, &    ! bulk salinity reduction o
         seaiceFrazilIcePorosity, &          ! initial liquid fraction o
         seaicePi, &                         ! pi
         seaiceGravity, &                    ! gravitational acceleratio
         seaiceSnowPatchiness, &             ! snow patchiness parameter
         seaiceIceStrengthConstantHiblerP, & ! P* constant in Hibler str
         seaiceIceStrengthConstantHiblerC, & ! C* constant in Hibler str
         skeletalLayerThickness, &           ! skeletal layer thickness
         gramsCarbonPerMolCarbon, &          ! grams carbon per mol carb
         seaiceSnowMinimumDensity, &         ! minimum snow density (kg/
         seaiceBrineDynamicViscosity, &      ! dynamic viscosity of brin
         seaiceFreezingTemperatureConstant, &! constant freezing temp of
         seaiceExtinctionCoef, &             ! vis extnctn coef in ice, 
         seaiceFreshIceConductivity, &       ! thermal conductivity of f
         seaiceSnowMinimumThickness, &       ! min snow thickness for co
         seaiceFrazilMinimumThickness, &     ! min thickness of new fraz
         seaiceAlbedoWtVisibleDirect, &      ! visible, direct
         seaiceAlbedoWtNearIRDirect, &       ! near IR, direct
         seaiceAlbedoWtVisibleDiffuse, &     ! visible, diffuse
         seaiceAlbedoWtNearIRDiffuse, &      ! near IR, diffuse
         seaiceQsatQiceConstant, &           ! constant for saturation h
         seaiceQsatTiceConstant, &           ! constant for saturation h
         seaiceQsatQocnConstant, &           ! constant for saturation h
         seaiceQsatTocnConstant              ! constant for saturation h

    type(domain_type), intent(inout) :: &
         domain
 
    type(MPAS_pool_type), pointer :: &
         wave_coupling, &
         floe_size_distribution 

    type(MPAS_pool_type), pointer :: &
         snow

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
         config_salt_flux_coupling_type, &
         config_ocean_heat_transfer_type, &
         config_frazil_coupling_type, &
         config_congelation_freezing_method, &
         config_sea_freezing_temperature_type, &
         config_skeletal_bgc_flux_type, &
         config_snow_redistribution_scheme, &
         config_wave_spec_type

    logical, pointer :: &
         config_use_level_meltponds, &
         config_use_sealevel_meltponds, &
         config_use_topo_meltponds, &
         config_use_snicar_ad, &
         config_calc_surface_temperature, &
         config_update_ocean_fluxes, &
         config_use_form_drag, &
         config_use_high_frequency_coupling, &
         config_use_ocean_mixed_layer, &
         config_calc_surface_stresses, &
         config_use_vertical_tracers, &
         config_scale_initial_vertical_bgc, &
         config_use_vertical_biochemistry, &
         config_use_shortwave_bioabsorption, &
         config_use_skeletal_biochemistry, &
         config_use_modal_aerosols, &
         config_use_macromolecules, &
         config_do_restart_bgc, &
         config_use_snow_liquid_ponds, &
         config_use_snow_grain_radius, &
         config_use_shortwave_redistribution, &
         config_use_iron_solubility_file, &
         config_use_column_waves

    real(kind=RKIND), pointer :: &
         config_min_friction_velocity, &
         config_ice_ocean_drag_coefficient, &
         config_snow_thermal_conductivity, &
         config_rapid_mode_channel_radius, &
         config_rapid_model_critical_Ra, &
         config_rapid_mode_aspect_ratio, &
         config_slow_mode_drainage_strength, &
         config_slow_mode_critical_porosity, &
         config_macro_drainage_timescale_lvlponds, &
         config_macro_drainage_timescale_sealvlponds, &
         config_macro_drainage_timescale_topoponds, &
         config_congelation_ice_porosity, &
!         config_frazil_ice_porosity, &
!         config_frazil_salinity_reduction, &
         config_visible_ice_albedo, &
         config_infrared_ice_albedo, &
         config_visible_snow_albedo, &
         config_infrared_snow_albedo, &
         config_variable_albedo_thickness_limit, &
!         config_snow_surface_scattering_layer_depth, &
         config_ice_shortwave_tuning_parameter, &
         config_pond_shortwave_tuning_parameter, &
         config_snow_shortwave_tuning_parameter, &
         config_shortwave_redistribution_fraction, &
         config_shortwave_redistribution_threshold, &
         config_temp_change_snow_grain_radius_change, &
         config_max_melting_snow_grain_radius, &
         config_algae_absorption_coefficient, &
         config_ridging_efolding_scale, &
         config_ratio_ridging_work_to_PE, &
         config_snow_to_ice_transition_depth, &
         config_pond_flushing_factor, &
         config_min_meltwater_retained_fraction_lvlponds, &
         config_max_meltwater_retained_fraction_lvlponds, &
         config_min_meltwater_retained_fraction_sealvlponds, &
         config_max_meltwater_retained_fraction_sealvlponds, &
         config_min_meltwater_retained_fraction_topoponds, &
         config_max_meltwater_retained_fraction_topoponds, &
         config_pond_depth_to_fraction_ratio, &
         config_snow_on_pond_ice_tapering_parameter, &
         config_critical_pond_ice_thickness, &
         config_sealevel_pond_equilibrium_fraction, &
         config_biogrid_bottom_molecular_sublayer, &
         config_bio_gravity_drainage_length_scale, &
         config_biogrid_top_molecular_sublayer, &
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
         config_fallen_snow_radius, &
         config_snow_growth_wet_factor, &
         config_minimum_snow_growth_factor, &
         config_snow_liq_saturation, &
         config_new_snow_density, &
         config_max_snow_density, &
         config_minimum_wind_compaction, &
         config_wind_compaction_factor, &
         config_snow_redistribution_factor, &
         config_max_dry_snow_radius, &
         config_floediam, &
         config_floeshape, &
         config_dynamics_area_minimum, &
         config_dynamics_mass_minimum

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         snowEmpiricalGrowthParameterTau, &
         snowEmpiricalGrowthParameterKappa, &
         snowPropertyRate

    real(kind=RKIND) :: &
         min_meltwater_retained_fraction, &
         max_meltwater_retained_fraction, &
         macro_drainage_timescale

    integer, pointer :: &
         config_boundary_layer_iteration_number, &
         nGrainAgingTemperature, &
         nGrainAgingTempGradient, &
         nGrainAgingSnowDensity, &
         config_nFrequencies

    real(kind=RKIND), dimension(:), pointer :: &
         floeSizeDiameter

    real(kind=RKIND), dimension(:,:), pointer :: &
         waveSpectra

    integer :: &
         config_thermodynamics_type_int, &
         config_ice_strength_formulation_int, &
         config_ridging_participation_function_int, &
         config_ridging_redistribution_function_int, &
         config_itd_conversion_type_int, &
         config_category_bounds_type_int

    character(len=strKIND) :: tmp_config_shortwave_type
    character(len=strKIND) :: tmp_config_snw_ssp_table
    character(len=strKIND) :: snw_aging_table = 'snicar'

    ! debugging
    integer :: itmp1, itmp2
    real(kind=RKIND) :: rtmp1, rtmp2
    character(len=strKIND) :: ctmp1, ctmp2

    call MPAS_pool_get_config(domain % configs, "config_thermodynamics_t
    call MPAS_pool_get_config(domain % configs, "config_heat_conductivit
    call MPAS_pool_get_config(domain % configs, "config_ocean_heat_trans
    call MPAS_pool_get_config(domain % configs, "config_calc_surface_tem
    call MPAS_pool_get_config(domain % configs, "config_update_ocean_flu
    call MPAS_pool_get_config(domain % configs, "config_frazil_coupling_
    call MPAS_pool_get_config(domain % configs, "config_congelation_free
    call MPAS_pool_get_config(domain % configs, "config_min_friction_vel
    call MPAS_pool_get_config(domain % configs, "config_ice_ocean_drag_c
    call MPAS_pool_get_config(domain % configs, "config_snow_thermal_con
    call MPAS_pool_get_config(domain % configs, "config_rapid_mode_chann
    call MPAS_pool_get_config(domain % configs, "config_rapid_model_crit
    call MPAS_pool_get_config(domain % configs, "config_rapid_mode_aspec
    call MPAS_pool_get_config(domain % configs, "config_slow_mode_draina
    call MPAS_pool_get_config(domain % configs, "config_slow_mode_critic
    call MPAS_pool_get_config(domain % configs, "config_macro_drainage_t
    call MPAS_pool_get_config(domain % configs, "config_macro_drainage_t
    call MPAS_pool_get_config(domain % configs, "config_macro_drainage_t
    call MPAS_pool_get_config(domain % configs, "config_congelation_ice_
!    call MPAS_pool_get_config(domain % configs, "config_frazil_ice_poro
!    call MPAS_pool_get_config(domain % configs, "config_frazil_salinity
    call MPAS_pool_get_config(domain % configs, "config_use_level_meltpo
    call MPAS_pool_get_config(domain % configs, "config_use_sealevel_mel
    call MPAS_pool_get_config(domain % configs, "config_use_topo_meltpon
    call MPAS_pool_get_config(domain % configs, "config_shortwave_type",
    call MPAS_pool_get_config(domain % configs, "config_use_snicar_ad", 
    call MPAS_pool_get_config(domain % configs, "config_albedo_type", co
    call MPAS_pool_get_config(domain % configs, "config_visible_ice_albe
    call MPAS_pool_get_config(domain % configs, "config_infrared_ice_alb
    call MPAS_pool_get_config(domain % configs, "config_visible_snow_alb
    call MPAS_pool_get_config(domain % configs, "config_infrared_snow_al
    call MPAS_pool_get_config(domain % configs, "config_variable_albedo_
!    call MPAS_pool_get_config(domain % configs, "config_snow_surface_sc
    call MPAS_pool_get_config(domain % configs, "config_ice_shortwave_tu
    call MPAS_pool_get_config(domain % configs, "config_pond_shortwave_t
    call MPAS_pool_get_config(domain % configs, "config_snow_shortwave_t
    call MPAS_pool_get_config(domain % configs, "config_use_shortwave_re
    call MPAS_pool_get_config(domain % configs, "config_shortwave_redist
    call MPAS_pool_get_config(domain % configs, "config_shortwave_redist
    call MPAS_pool_get_config(domain % configs, "config_temp_change_snow
                                                 config_temp_change_snow
    call MPAS_pool_get_config(domain % configs, "config_max_melting_snow
    call MPAS_pool_get_config(domain % configs, "config_algae_absorption
    call MPAS_pool_get_config(domain % configs, "config_ice_strength_for
    call MPAS_pool_get_config(domain % configs, "config_ridging_particip
    call MPAS_pool_get_config(domain % configs, "config_ridging_redistri
    call MPAS_pool_get_config(domain % configs, "config_ridging_efolding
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
    call MPAS_pool_get_config(domain % configs, "config_salt_flux_coupli
    call MPAS_pool_get_config(domain % configs, "config_pond_flushing_fa
    call MPAS_pool_get_config(domain % configs, "config_min_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_max_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_min_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_max_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_min_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_max_meltwater_re
    call MPAS_pool_get_config(domain % configs, "config_pond_depth_to_fr
    call MPAS_pool_get_config(domain % configs, "config_snow_on_pond_ice
                                                 config_snow_on_pond_ice
    call MPAS_pool_get_config(domain % configs, "config_critical_pond_ic
    call MPAS_pool_get_config(domain % configs, "config_sealevel_pond_eq
                                                 config_sealevel_pond_eq
    call MPAS_pool_get_config(domain % configs, "config_skeletal_bgc_flu
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_tra
    call MPAS_pool_get_config(domain % configs, "config_scale_initial_ve
    call MPAS_pool_get_config(domain % configs, "config_use_vertical_bio
    call MPAS_pool_get_config(domain % configs, "config_use_shortwave_bi
    call MPAS_pool_get_config(domain % configs, "config_use_modal_aeroso
    call MPAS_pool_get_config(domain % configs, "config_use_macromolecul
    call MPAS_pool_get_config(domain % configs, "config_use_iron_solubil
    call MPAS_pool_get_config(domain % configs, "config_do_restart_bgc",
    call MPAS_pool_get_config(domain % configs, "config_use_skeletal_bio
    call MPAS_pool_get_config(domain % configs, "config_biogrid_bottom_m
                                                 config_biogrid_bottom_m
    call MPAS_pool_get_config(domain % configs, "config_bio_gravity_drai
                                                 config_bio_gravity_drai
    call MPAS_pool_get_config(domain % configs, "config_biogrid_top_mole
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
    call MPAS_pool_get_config(domain % configs, "config_snow_redistribut
    call MPAS_pool_get_config(domain % configs, "config_fallen_snow_radi
    call MPAS_pool_get_config(domain % configs, "config_snow_growth_wet_
    call MPAS_pool_get_config(domain % configs, "config_minimum_snow_gro
    call MPAS_pool_get_config(domain % configs, "config_snow_liq_saturat
    call MPAS_pool_get_config(domain % configs, "config_use_snow_liquid_
    call MPAS_pool_get_config(domain % configs, "config_new_snow_density
    call MPAS_pool_get_config(domain % configs, "config_max_snow_density
    call MPAS_pool_get_config(domain % configs, "config_minimum_wind_com
    call MPAS_pool_get_config(domain % configs, "config_wind_compaction_
    call MPAS_pool_get_config(domain % configs, "config_snow_redistribut
    call MPAS_pool_get_config(domain % configs, "config_max_dry_snow_rad
    call MPAS_pool_get_config(domain % configs, "config_use_snow_grain_r
    call MPAS_pool_get_config(domain % configs, "config_floediam", confi
    call MPAS_pool_get_config(domain % configs, "config_floeshape", conf
    call MPAS_pool_get_config(domain % configs, "config_use_column_waves
    call MPAS_pool_get_config(domain % configs, "config_wave_spec_type",
    call MPAS_pool_get_config(domain % configs, "config_nFrequencies", c
    call MPAS_pool_get_subpool(domain % blocklist % structs, "wave_coupl
    call MPAS_pool_get_subpool(domain % blocklist % structs, "floe_size_
    call MPAS_pool_get_array(wave_coupling, "waveSpectra", waveSpectra) 
    call MPAS_pool_get_array(floe_size_distribution, "floeSizeDiameter",
    call MPAS_pool_get_config(domain % configs, "config_dynamics_area_mi
    call MPAS_pool_get_config(domain % configs, "config_dynamics_mass_mi

    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nGrai
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nGrai
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nGrai

    call MPAS_pool_get_subpool(domain % blocklist % structs, "snow", sno
    call MPAS_pool_get_array(snow, "snowEmpiricalGrowthParameterTau", sn
    call MPAS_pool_get_array(snow, "snowEmpiricalGrowthParameterKappa", 
    call MPAS_pool_get_array(snow, "snowPropertyRate", snowPropertyRate)

    config_thermodynamics_type_int = config_cice_int("config_thermodynam
    config_ice_strength_formulation_int = config_cice_int("config_ice_st
    config_ridging_participation_function_int = config_cice_int("config_
    config_ridging_redistribution_function_int = config_cice_int("config
    config_itd_conversion_type_int = config_cice_int("config_itd_convers
    config_category_bounds_type_int = config_cice_int("config_category_b

    if (config_use_snicar_ad .and. (trim(config_shortwave_type(1:4)) == 
       tmp_config_shortwave_type = 'dEdd_snicar_ad'
       tmp_config_snw_ssp_table  = 'snicar'
    else
       tmp_config_shortwave_type = config_shortwave_type
       tmp_config_snw_ssp_table  = 'test'
    endif

    if (config_use_level_meltponds) then
       macro_drainage_timescale = config_macro_drainage_timescale_lvlpon
       min_meltwater_retained_fraction = config_min_meltwater_retained_f
       max_meltwater_retained_fraction = config_max_meltwater_retained_f
    elseif (config_use_sealevel_meltponds) then
       macro_drainage_timescale = config_macro_drainage_timescale_sealvl
       min_meltwater_retained_fraction = config_min_meltwater_retained_f
       max_meltwater_retained_fraction = config_max_meltwater_retained_f
    else ! topo meltponds
       macro_drainage_timescale = config_macro_drainage_timescale_topopo
       min_meltwater_retained_fraction = config_min_meltwater_retained_f
       max_meltwater_retained_fraction = config_max_meltwater_retained_f
    endif

!echmod debugging
    call mpas_log_write(' ')
    call mpas_log_write(" ----- debugging parameters -----")
    call mpas_log_write(" ----- compare values prior to icepack init ---

    rtmp1 = seaicePuny
    call icepack_query_parameters(puny_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('puny differs $r $r',realArg

    rtmp1 = seaicePi  ! defined above using pi from ice_constants_colpkg
    call icepack_query_parameters(pi_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('pi differs $r $r',realArgs=

    rtmp1 = seaiceSecondsPerDay
    call icepack_query_parameters(secday_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('secday differs $r $r',realA

    rtmp1 = seaiceDensitySnow
    call icepack_query_parameters(rhos_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('rhos differs $r $r',realArg

    rtmp1 = seaiceDensityIce
    call icepack_query_parameters(rhoi_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('rhoi differs $r $r',realArg

    rtmp1 = seaiceDensitySeaWater
    call icepack_query_parameters(rhow_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('rhow differs $r $r',realArg

    rtmp1 = seaiceAirSpecificHeat
    call icepack_query_parameters(cp_air_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('cp_air differs $r $r',realA

    rtmp1 = seaiceIceSnowEmissivity
    call icepack_query_parameters(emissivity_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('emissivity differs $r $r',r

    rtmp1 = seaiceFreshIceSpecificHeat
    call icepack_query_parameters(cp_ice_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('cp_ice differs $r $r',realA

    rtmp1 = seaiceSeaWaterSpecificHeat
    call icepack_query_parameters(cp_ocn_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('cp_ocn differs $r $r',realA

    rtmp1 = seaiceIceSurfaceRoughness
    call icepack_query_parameters(iceruf_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('iceruf differs $r $r',realA

    rtmp1 = seaiceOceanAlbedo
    call icepack_query_parameters(albocn_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('albocn differs $r $r',realA

    rtmp1 = seaiceGravity
    call icepack_query_parameters(gravit_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('gravit differs $r $r',realA

    rtmp1 = seaiceDensityFreshwater
    call icepack_query_parameters(rhofresh_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('rhofresh differs $r $r',rea

    rtmp1 = seaiceZvir
    call icepack_query_parameters(zvir_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('zvir differs $r $r',realArg

    rtmp1 = seaiceVonKarmanConstant
    call icepack_query_parameters(vonkar_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('vonkar differs $r $r',realA

    rtmp1 = seaiceWaterVaporSpecificHeat
    call icepack_query_parameters(cp_wv_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('cp_wv differs $r $r',realAr

    rtmp1 = seaiceStefanBoltzmann
    call icepack_query_parameters(stefan_boltzmann_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('stefan_boltzmann differs $r

    rtmp1 = seaiceReferenceSalinity
    call icepack_query_parameters(ice_ref_salinity_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('ice_ref_salinity differs $r

    rtmp1 = seaiceMaximumSalinity
    call icepack_query_parameters(saltmax_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('saltmax differs $r $r',real

    rtmp1 = seaiceMeltingTemperatureDepression
    call icepack_query_parameters(depressT_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('depressT differs $r $r',rea

    rtmp1 = seaiceFreshWaterFreezingPoint
    call icepack_query_parameters(Tffresh_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('Tffresh differs $r $r',real

    rtmp1 = seaiceLatentHeatSublimation
    call icepack_query_parameters(Lsub_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('Lsub differs $r $r',realArg

    rtmp1 = seaiceLatentHeatVaporization
    call icepack_query_parameters(Lvap_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('Lvap differs $r $r',realArg

    rtmp1 = seaiceIceSurfaceMeltingTemperature
    call icepack_query_parameters(Timelt_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('Timelt differs $r $r',realA

    rtmp1 = seaiceSnowSurfaceMeltingTemperature
    call icepack_query_parameters(Tsmelt_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('Tsmelt differs $r $r',realA

    rtmp1 = seaiceiceStrengthConstantHiblerP
    call icepack_query_parameters(Pstar_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('Pstar differs $r $r',realAr

    rtmp1 = seaiceiceStrengthConstantHiblerC
    call icepack_query_parameters(Cstar_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('Cstar differs $r $r',realAr

    rtmp1 = seaiceStabilityReferenceHeight
    call icepack_query_parameters(zref_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('zref differs $r $r',realArg

    rtmp1 = seaiceSnowPatchiness
    call icepack_query_parameters(snowpatch_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('snowpatch differs $r $r',re

    ctmp1 = config_frazil_coupling_type
    call icepack_query_parameters(cpl_frazil_out=ctmp2)
    if (trim(ctmp1) /= trim(ctmp2)) call mpas_log_write('cpl_frazil diff

    ctmp1 = config_congelation_freezing_method
    call icepack_query_parameters(congel_freeze_out=ctmp2)
    if (trim(ctmp1) /= trim(ctmp2)) call mpas_log_write('congel_freeze d

!    rtmp1 = skeletalLayerThickness
!    call icepack_query_parameters(sk_l_out=rtmp2)
!    if (rtmp1 /= rtmp2) call mpas_log_write('sk_l differs $r $r',realAr

    ! commented-out arguments take the default values from icepack_param
    call icepack_init_parameters(&
         !argcheck_in             = , &               ! may not be neede
         puny_in                 = seaicePuny, &
         bignum_in               = seaiceBigNumber, &
         pi_in                   = seaicePi, &
         secday_in               = seaiceSecondsPerDay, &
         rhos_in                 = seaiceDensitySnow, &
         rhoi_in                 = seaiceDensityIce, &
         rhow_in                 = seaiceDensitySeaWater, &
         cp_air_in               = seaiceAirSpecificHeat, & !
         emissivity_in           = seaiceIceSnowEmissivity, & !
         cp_ice_in               = seaiceFreshIceSpecificHeat, & !
         cp_ocn_in               = seaiceSeaWaterSpecificHeat, &
         hfrazilmin_in           = seaiceFrazilMinimumThickness, &
         itd_area_min_in         = config_dynamics_area_minimum, &
         itd_mass_min_in         = config_dynamics_mass_minimum, &
         floediam_in             = config_floediam, &
         depressT_in             = seaiceMeltingTemperatureDepression, &
         dragio_in               = config_ice_ocean_drag_coefficient, & 
         !thickness_ocn_layer1_in = , &        ! not yet implemented in 
         !iceruf_ocn_in           = , &        ! under-ice roughness, no
         albocn_in               = seaiceOceanAlbedo, &
         gravit_in               = seaiceGravity, &
         viscosity_dyn_in        = seaiceBrineDynamicViscosity, &
         Tocnfrz_in              = seaiceFreezingTemperatureConstant, &
         rhofresh_in             = seaiceDensityFreshwater, &
         zvir_in                 = seaiceZvir, &
         vonkar_in               = seaiceVonKarmanConstant, &
         cp_wv_in                = seaiceWaterVaporSpecificHeat, & !
         stefan_boltzmann_in     = seaiceStefanBoltzmann, &
         ice_ref_salinity_in     = seaiceReferenceSalinity, & !
         Tffresh_in              = seaiceFreshWaterFreezingPoint, &
         Lsub_in                 = seaiceLatentHeatSublimation, & !
         Lvap_in                 = seaiceLatentHeatVaporization, & !
         Timelt_in               = seaiceIceSurfaceMeltingTemperature, &
         Tsmelt_in               = seaiceSnowSurfaceMeltingTemperature, 
         iceruf_in               = seaiceIceSurfaceRoughness, & !
         Cf_in                   = config_ratio_ridging_work_to_PE, &
         Pstar_in                = seaiceIceStrengthConstantHiblerP, &
         Cstar_in                = seaiceIceStrengthConstantHiblerC, &
         kappav_in               = seaiceExtinctionCoef, &
         kice_in                 = seaiceFreshIceConductivity, &
         ksno_in                 = config_snow_thermal_conductivity, &
         zref_in                 = seaiceStabilityReferenceHeight, &
         hs_min_in               = seaiceSnowMinimumThickness, &
         snowpatch_in            = seaiceSnowPatchiness, & ! ccsm3 radia
         !rhosi_in                = , &        ! brine, zbgc
         sk_l_in                 = skeletalLayerThickness, & !
         R_gC2molC_in            = gramsCarbonPerMolCarbon, &
         saltmax_in              = seaiceMaximumSalinity, &
         phi_init_in             = seaiceFrazilIcePorosity, &
         !min_salin_in            = , &        ! ktherm=1, brine
         !min_bgc_in              = , &        ! shortwave
         dSin0_frazil_in         = seaiceFrazilSalinityReduction, &
         hs_ssl_in               = seaiceSnowSurfaceScatteringLayer, &
         awtvdr_in               = seaiceAlbedoWtVisibleDirect, &
         awtidr_in               = seaiceAlbedoWtNearIRDirect, &
         awtvdf_in               = seaiceAlbedoWtVisibleDiffuse, &
         awtidf_in               = seaiceAlbedoWtNearIRDiffuse, &
         qqqice_in               = seaiceQsatQiceConstant, &
         TTTice_in               = seaiceQsatTiceConstant, &
         qqqocn_in               = seaiceQsatQocnConstant, &
         TTTocn_in               = seaiceQsatTocnConstant, &
         ktherm_in               = config_thermodynamics_type_int, &
         conduct_in              = config_heat_conductivity_type, &
         fbot_xfer_type_in       = config_ocean_heat_transfer_type, &
         calc_Tsfc_in            = config_calc_surface_temperature, &
         cpl_frazil_in           = config_frazil_coupling_type, &
         congel_freeze_in        = config_congelation_freezing_method, &
         update_ocn_f_in         = config_update_ocean_fluxes, &
         ustar_min_in            = config_min_friction_velocity, &
         a_rapid_mode_in         = config_rapid_mode_channel_radius, &
         Rac_rapid_mode_in       = config_rapid_model_critical_Ra, &
         aspect_rapid_mode_in    = config_rapid_mode_aspect_ratio, &
         dSdt_slow_mode_in       = config_slow_mode_drainage_strength, &
         phi_c_slow_mode_in      = config_slow_mode_critical_porosity, &
         phi_i_mushy_in          = config_congelation_ice_porosity, &
         tscale_pnd_drain_in     = macro_drainage_timescale, &
!         shortwave_in            = config_shortwave_type, &
         shortwave_in            = tmp_config_shortwave_type, &
         albedo_type_in          = config_albedo_type, &
         albsnowi_in             = config_infrared_snow_albedo, &
         albicev_in              = config_visible_ice_albedo, &
         albicei_in              = config_infrared_ice_albedo, &
         albsnowv_in             = config_visible_snow_albedo, &
         ahmax_in                = config_variable_albedo_thickness_limi
         R_ice_in                = config_ice_shortwave_tuning_parameter
         R_pnd_in                = config_pond_shortwave_tuning_paramete
         R_snw_in                = config_snow_shortwave_tuning_paramete
         dT_mlt_in               = config_temp_change_snow_grain_radius_
         rsnw_mlt_in             = config_max_melting_snow_grain_radius,
         kalg_in                 = config_algae_absorption_coefficient, 
         kstrength_in            = config_ice_strength_formulation_int, 
         krdg_partic_in          = config_ridging_participation_function
         krdg_redist_in          = config_ridging_redistribution_functio
         mu_rdg_in               = config_ridging_efolding_scale, &
         atmbndy_in              = config_atmos_boundary_method, &
         calc_strair_in          = config_calc_surface_stresses, &
         formdrag_in             = config_use_form_drag, &
         highfreq_in             = config_use_high_frequency_coupling, &
         natmiter_in             = config_boundary_layer_iteration_numbe
         !atmiter_conv_in         = , &        ! not yet implemented in 
         !calc_dragio_in          = , &        ! not yet implemented in 
         tfrz_option_in          = config_sea_freezing_temperature_type,
         kitd_in                 = config_itd_conversion_type_int, &
         kcatbound_in            = config_category_bounds_type_int, &
         hs0_in                  = config_snow_to_ice_transition_depth, 
         frzpnd_in               = config_pond_refreezing_type, &
         saltflux_option_in      = config_salt_flux_coupling_type, &
         floeshape_in            = config_floeshape, &
         wave_spec_in            = config_use_column_waves, & 
         wave_spec_type_in       = config_wave_spec_type, &
         nfreq_in                = config_nFrequencies, & 
         dpscale_in              = config_pond_flushing_factor, &
         rfracmin_in             = min_meltwater_retained_fraction, &
         rfracmax_in             = max_meltwater_retained_fraction, &
         pndaspect_in            = config_pond_depth_to_fraction_ratio, 
         hs1_in                  = config_snow_on_pond_ice_tapering_para
         hp1_in                  = config_critical_pond_ice_thickness, &
         apnd_sl_in              = config_sealevel_pond_equilibrium_frac
         bgc_flux_type_in        = config_skeletal_bgc_flux_type, &
         z_tracers_in            = config_use_vertical_tracers, &
         scale_bgc_in            = config_scale_initial_vertical_bgc, &
         solve_zbgc_in           = config_use_vertical_biochemistry, &
         dEdd_algae_in           = config_use_shortwave_bioabsorption, &
         modal_aero_in           = config_use_modal_aerosols, &
         use_macromolecules_in   = config_use_macromolecules, &
         restartbgc_in           = config_do_restart_bgc, &
         skl_bgc_in              = config_use_skeletal_biochemistry, &
         grid_o_in               = config_biogrid_bottom_molecular_subla
         l_sk_in                 = config_bio_gravity_drainage_length_sc
         grid_o_t_in             = config_biogrid_top_molecular_sublayer
         phi_snow_in             = config_snow_porosity_at_ice_surface, 
         fr_resp_in              = config_respiration_fraction_of_growth
         algal_vel_in            = config_algal_maximum_velocity, &
         R_dFe2dust_in           = config_ratio_Fe_to_dust, &
         dustFe_sol_in           = config_solubility_of_Fe_in_dust, &
         use_atm_dust_iron_in    = .not.config_use_iron_solubility_file,
         T_max_in                = config_maximum_brine_temperature, &
         fsal_in                 = config_salinity_dependence_of_growth,
         op_dep_min_in           = config_minimum_optical_depth, &
         fr_graze_s_in           = config_slopped_grazing_fraction, &
         fr_graze_e_in           = config_excreted_fraction, &
         fr_mort2min_in          = config_fraction_mortality_to_ammonium
         fr_dFe_in               = config_fraction_iron_remineralized, &
         k_nitrif_in             = config_nitrification_rate, &
         t_iron_conv_in          = config_desorption_loss_particulate_ir
         max_loss_in             = config_maximum_loss_fraction, &
         max_dfe_doc1_in         = config_maximum_ratio_iron_to_sacchari
         fr_resp_s_in            = config_respiration_loss_to_DMSPd, &
         y_sk_DMS_in             = config_DMSP_to_DMS_conversion_fractio
         t_sk_conv_in            = config_DMSP_to_DMS_conversion_time, &
         t_sk_ox_in              = config_DMS_oxidation_time, &
         !conserv_check_in        = , &
         snwgrain_in             = config_use_snow_grain_radius, &
         snwredist_in            = config_snow_redistribution_scheme, &
         use_smliq_pnd_in        = config_use_snow_liquid_ponds, &
         rsnw_fall_in            = config_fallen_snow_radius, &
         snw_growth_wet_in       = config_snow_growth_wet_factor, &
         drsnw_min_in            = config_minimum_snow_growth_factor, &
         snwliq_max_in           = config_snow_liq_saturation, &
         rsnw_tmax_in            = config_max_dry_snow_radius, &
         rhosnew_in              = config_new_snow_density, &
         rhosmax_in              = config_max_snow_density, &
         windmin_in              = config_minimum_wind_compaction, &
         drhosdwind_in           = config_wind_compaction_factor, &
         snwlvlfac_in            = config_snow_redistribution_factor, &
         isnw_T_in               = nGrainAgingTemperature, &
         isnw_Tgrd_in            = nGrainAgingTempGradient, &
         isnw_rhos_in            = nGrainAgingSnowDensity, &
         snowage_tau_in          = snowEmpiricalGrowthParameterTau(:,:,:
         snowage_kappa_in        = snowEmpiricalGrowthParameterKappa(:,:
         snowage_drdt0_in        = snowPropertyRate(:,:,:), &
         snw_aging_table_in      = snw_aging_table, &
         snw_ssp_table_in        = tmp_config_snw_ssp_table &
         )

    call seaice_icepack_write_warnings(icepack_warnings_aborted())

    call mpas_log_write(" ----- compare values after icepack init -----"

    ! Lfresh is derived in Icepack, not sent in from driver
    rtmp1 = seaiceLatentHeatMelting
    call icepack_query_parameters(Lfresh_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('Lfresh differs $r $r',realA

    ! recheck values
    rtmp1 = seaiceAirSpecificHeat
    call icepack_query_parameters(cp_air_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('cp_air differs $r $r',realA

    rtmp1 = seaiceIceSnowEmissivity
    call icepack_query_parameters(emissivity_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('emissivity differs $r $r',r

    rtmp1 = seaiceFreshIceSpecificHeat
    call icepack_query_parameters(cp_ice_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('cp_ice differs $r $r',realA

    rtmp1 = seaiceSeaWaterSpecificHeat
    call icepack_query_parameters(cp_ocn_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('cp_ocn differs $r $r',realA

    rtmp1 = seaiceZvir
    call icepack_query_parameters(zvir_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('zvir differs $r $r',realArg

    rtmp1 = seaiceLatentHeatSublimation
    call icepack_query_parameters(Lsub_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('Lsub differs $r $r',realArg

    rtmp1 = seaiceSnowPatchiness
    call icepack_query_parameters(snowpatch_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('snowpatch differs $r $r',re

    ctmp1 = config_frazil_coupling_type
    call icepack_query_parameters(cpl_frazil_out=ctmp2)
    if (trim(ctmp1) /= trim(ctmp2)) call mpas_log_write('cpl_frazil diff

    ctmp1 = config_congelation_freezing_method
    call icepack_query_parameters(congel_freeze_out=ctmp2)
    if (trim(ctmp1) /= trim(ctmp2)) call mpas_log_write('congel_freeze d

    call mpas_log_write(" ----- end debugging parameters -----")
    call mpas_log_write(' ')
!echmod debugging end

! parameters that have not yet been fully implemented in the list above
    !call icepack_init_parameters(& 
    !     shortwave             = config_shortwave_type, &         ! not
    !     oceanmixed_ice        = config_use_ocean_mixed_layer, &  ! not

    !-------------------------------------------------------------------
    ! Parameters for thermodynamics
    !-------------------------------------------------------------------

    ! ktherm:
    ! type of thermodynamics
    ! 1 = Bitz and Lipscomb 1999
    ! 2 = mushy layer theory
    !ktherm = config_cice_int("config_thermodynamics_type", config_therm

    ! conduct:
    ! 'MU71' or 'bubbly'
    !conduct = config_heat_conductivity_type

    ! fbot_xfer_type:
    ! transfer coefficient type for ice-ocean heat flux
    !fbot_xfer_type = config_ocean_heat_transfer_type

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

    ! tscale_pnd_drain:
    ! Timescale for macroscopic drainage
    !tscale_pnd_drain = config_macro_drainage_timescale

    ! phi_i_mushy:
    ! liquid fraction of congelation ice
    !phi_i_mushy = config_congelation_ice_porosity

    ! phi_init:
    ! initial liquid fraction of frazil ice
    !phi_init = seaiceFrazilIcePorosity

    ! dSin0_frazil:
    ! initial frazil salinity reduction
    !dSin0_frazil = seaiceFrazilSalinityReduction

    ! congel_freeze:
    ! method used for congelation freezing
    !congel_freeze = config_congelation_freezing_method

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

    ! hs_ssl:
    ! snow surface scattering layer depth
    !hs_ssl = seaiceSnowSurfaceScatteringLayer

    ! R_ice:
    ! sea ice tuning parameter; +1 > 1sig increase in albedo
    !R_ice = config_ice_shortwave_tuning_parameter

    ! R_pnd:
    ! ponded ice tuning parameter; +1 > 1sig increase in albedo
    !R_pnd = config_pond_shortwave_tuning_parameter

    ! R_snw:
    ! snow tuning parameter; +1 > ~.01 change in broadband albedo
    !R_snw = config_snow_shortwave_tuning_parameter

    ! sw_redist
    ! Redistribute shortwave from layers near the melting temperature to
    !sw_redist = config_use_shortwave_redistribution

    ! sw_frac
    ! Fraction of shortwave moved from layers near the melting temperatu
    !sw_frac = config_shortwave_redistribution_fraction

    ! sw_dtemp
    ! Temperature threshold for moving shortwave to the surface
    !sw_dtemp = config_shortwave_redistribution_threshold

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
    !mu_rdg = config_ridging_efolding_scale

    ! Cf
    ! ratio of ridging work to PE change in ridging (kstrength = 1)
    !Cf = config_ratio_ridging_work_to_PE

    !-------------------------------------------------------------------
    ! Parameters for atmosphere
    !-------------------------------------------------------------------

    ! atmbndy:
    ! atmo boundary method, 'similarity' or 'constant' or 'mixed'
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
    ! oceanmixed_ice = config_use_ocean_mixed_layer

    ! fbot_xfer_type:
    ! transfer coefficient type for ice-ocean heat flux
    ! fbot_xfer_type = config_ocean_heat_transfer_type

    ! tfrz_option:
    ! form of ocean freezing temperature
    ! 'minus1p8' = -1.8 C
    ! 'linear_salt' = -depressT * sss
    ! 'mushy' conforms with ktherm=2
    ! tfrz_option = config_sea_freezing_temperature_type

    ! dragio:
    ! Neutral ice-ocean drag coefficient
    ! dragio = config_ice_ocean_drag_coefficient

    !-------------------------------------------------------------------
    ! Parameters for the ice thickness distribution
    !-------------------------------------------------------------------

    ! kitd:
    ! type of itd conversions
    !   0 = delta function
    !   1 = linear remap
    !kitd = config_cice_int("config_itd_conversion_type", config_itd_con

    ! kcatbound:
    !  -1 = single category
    !   0 = old category boundary formula
    !   1 = new formula giving round numbers
    !   2 = WMO standard
    !   3 = asymptotic formula
    !kcatbound = config_cice_int("config_category_bounds_type", config_c

    ! itd_area_min, itd_mass_min:
    ! minimum area and mass parameters for itd, generally set to the val
    ! itd_area_min = dyn_area_min
    ! itd_mass_min = dyn_mass_min
    !itd_area_min = config_dynamics_area_minimum
    !itd_mass_min = config_dynamics_mass_minimum

    !-------------------------------------------------------------------
    ! Parameters for floe sizes
    !-------------------------------------------------------------------

    ! floediam:
    ! effective floe diameter for lateral melt (m)
    ! default value is 300m from Steele (1992; doi:10.1029/92JC01755)
    !floediam = config_floediam


    ! floeshape:
    ! bulk floe shape constant for lateral melt (unitless coefficient)
    ! default value is 0.66 from Rothrock and Thorndike (1984; doi:10.10
    !floeshape = config_floeshape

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
    ! alters e-folding time scale for flushing with BL99 thermodynamics
    !dpscale = config_pond_flushing_factor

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

    ! hp1:
    ! critical parameter for pond ice thickness
    !hp1 = config_critical_pond_ice_thickness

    ! sea-level ponds

    ! apnd_sl:
    ! equilibrium pond fraction for sea level parameterization
    !apnd_sl = config_sealevel_pond_equilibrium_fraction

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

    ! modal_aero:
    ! if true, use modal aerosal optical properties
    ! only for use with tr_aero or tr_zaero
    !modal_aero = config_use_shortwave_bioabsorption

    ! grid_o:
    ! for bottom flux
    !grid_o = config_biogrid_bottom_molecular_sublayer

    ! l_sk:
    ! characteristic diffusive scale (brine) (m)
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

    ! use_atm_dust_sol;
    ! compute dust iron contribution in icepack
    ! use_atm_dust_sol = .not.config_use_iron_solubility_file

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

    ! dictype_1:
    ! mobility type dissolved inorganic carbon
    ! dictype_1 = config_mobility_type_inorganic_carbon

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

    !-------------------------------------------------------------------
    ! Parameters for snow
    !-------------------------------------------------------------------

    ! snwredist:
    ! snow redistribution type
    ! snwredist = config_snow_redistribution_scheme

    ! use_smliq_pnd:
    ! convert excess snow liquid to ponds
    ! use_smliq_pnd = config_use_snow_liquid_ponds

    ! rsnw_fall:
    ! fallen snow grain radius (um)
    ! rsnw_fall = config_fallen_snow_radius

    ! snw_growth_wet:
    ! wet metamorphism parameter (um3 s-1)
    ! snw_growth_wet = config_snow_growth_wet_factor

    ! drsnw_min:
    ! minimum snow grain growth factor (1)
    ! drsnw_min = config_minimum_snow_growth_factor

    ! snwliq_max:
    ! irreducible saturation fraction (1)
    ! snwliq_max = config_snow_liq_saturation

    ! rsnw_tmax:
    ! maximum dry metamorphism snow grain radius (um)
    ! rsnw_tmax = config_max_dry_snow_radius

    ! rhosnew:
    ! new snow density (kg/m^3)
    ! rhosnew = config_new_snow_density

    ! rhosmax:
    ! maximum snow density (kg/m^3)
    ! rhosmax = config_max_snow_density

    ! windmin:
    ! minimum wind speed to compact snow (m/s)
    ! windmin = config_minimum_wind_compaction 

    ! drhosdwind:
    ! wind compaction factor (kg s/m^4)
    ! drhosdwind = config_wind_compaction_factor

    ! ksno:
    ! Thermal conductivity of snow (W/m/deg)
    ! ksno = config_snow_thermal_conductivity

  end subroutine init_icepack_package_configs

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
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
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
!  init_icepack_non_activated_pointers
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_icepack_non_activated_pointers(domain)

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
         pkgColumnTracerEffectiveSnowDensityActive, &
         pkgColumnTracerSnowGrainRadiusActive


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
       call MPAS_pool_get_package(block % packages, "pkgColumnTracerEffe
       call MPAS_pool_get_package(block % packages, "pkgColumnTracerSnow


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

       ! snow density tracer
       if (.not. pkgColumnTracerEffectiveSnowDensityActive) then
          call set_stand_in_tracer_array(block, "snowDensity")
       endif

       ! snow grain radius
       if (.not. pkgColumnTracerSnowGrainRadiusActive) then
          call set_stand_in_tracer_array(block, "snowLiquidMass")
          call set_stand_in_tracer_array(block, "snowIceMass")
          call set_stand_in_tracer_array(block, "snowGrainRadius")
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

  end subroutine init_icepack_non_activated_pointers

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  finalize_icepack_non_activated_pointers
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine finalize_icepack_non_activated_pointers(domain)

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
         pkgColumnTracerEffectiveSnowDensityActive, &
         pkgColumnTracerSnowGrainRadiusActive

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
       call MPAS_pool_get_package(block % packages, "pkgColumnTracerEffe
       call MPAS_pool_get_package(block % packages, "pkgColumnTracerSnow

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

       ! snow density tracer
       if (.not. pkgColumnTracerEffectiveSnowDensityActive) then
          call finalize_stand_in_tracer_array(block, "snowDensity")
       endif

       ! snow grain radius
       if (.not. pkgColumnTracerSnowGrainRadiusActive) then
          call finalize_stand_in_tracer_array(block, "snowGrainRadius")
          call finalize_stand_in_tracer_array(block, "snowLiquidMass")
          call finalize_stand_in_tracer_array(block, "snowIceMass")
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

  end subroutine finalize_icepack_non_activated_pointers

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
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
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
!  seaice_icepack_initial_air_drag_coefficient
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  function seaice_icepack_initial_air_drag_coefficient() result(airDragC

    use seaice_constants, only: &
         seaiceVonKarmanConstant, &
         seaiceIceSurfaceRoughness, &
         seaiceStabilityReferenceHeight

    real(kind=RKIND) :: airDragCoefficient

    ! atmo drag for RASM
    airDragCoefficient = (seaiceVonKarmanConstant/log(seaiceStabilityRef
                       * (seaiceVonKarmanConstant/log(seaiceStabilityRef

  end function seaice_icepack_initial_air_drag_coefficient

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_icepack_reinitialize_fluxes
!
!> \brief
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine seaice_icepack_reinitialize_fluxes(domain)

    type(domain_type) :: domain

    ! atmospheric fluxes
    call seaice_column_reinitialize_atmospheric_fluxes(domain)

    ! oceanic fluxes
    call seaice_column_reinitialize_oceanic_fluxes(domain)

  end subroutine seaice_icepack_reinitialize_fluxes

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
         config_use_column_physics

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

       call MPAS_pool_get_config(block % configs, "config_use_column_phy

       if (config_use_column_physics) then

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

       endif ! config_use_column_physics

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
         oceanFluxesPool, &
         snowPool

    real(kind=RKIND), dimension(:), pointer :: &
         oceanFreshWaterFlux, &
         oceanSaltFlux, &
         oceanHeatFlux, &
         oceanShortwaveFlux, &
         snowLossToLeads, &
         snowMeltMassCell

    logical, pointer :: &
         config_use_column_physics, &
         config_use_column_snow_tracers

    block => domain % blocklist
    do while (associated(block))

       call MPAS_pool_get_config(block % configs, "config_use_column_phy
       call MPAS_pool_get_config(block % configs, "config_use_column_sno

       if (config_use_column_physics) then

          call MPAS_pool_get_subpool(block % structs, "ocean_fluxes", oc

          call MPAS_pool_get_array(oceanFluxesPool, "oceanFreshWaterFlux
          call MPAS_pool_get_array(oceanFluxesPool, "oceanSaltFlux", oce
          call MPAS_pool_get_array(oceanFluxesPool, "oceanHeatFlux", oce
          call MPAS_pool_get_array(oceanFluxesPool, "oceanShortwaveFlux"

          oceanFreshWaterFlux(:) = 0.0_RKIND
          oceanSaltFlux(:)       = 0.0_RKIND
          oceanHeatFlux(:)       = 0.0_RKIND
          oceanShortwaveFlux(:)  = 0.0_RKIND

          if (config_use_column_snow_tracers) then
             call MPAS_pool_get_subpool(block % structs, "snow", snowPoo

             call MPAS_pool_get_array(snowPool, "snowLossToLeads", snowL
             call MPAS_pool_get_array(snowPool, "snowMeltMassCell", snow

             snowLossToLeads(:) = 0.0_RKIND
             snowMeltMassCell(:) = 0.0_RKIND

          endif ! config_use_column_snow_tracers

       endif ! config_use_column_physics

       block => block % next
    end do

  end subroutine seaice_column_reinitialize_oceanic_fluxes

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_column_tracer_object_for_biogeochemistry
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 14 September 2015
!> \details
!>
!
!-----------------------------------------------------------------------

  subroutine init_column_tracer_object_for_biogeochemistry(domain, trace

    use icepack_intfc, only: icepack_init_zbgc
    use icepack_intfc, only: icepack_init_parameters
    use icepack_intfc, only: icepack_query_parameters

    type(domain_type), intent(in) :: &
         domain

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    logical, pointer :: &
         config_use_brine, &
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
         config_mobility_type_inorganic_carbon, &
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
         nZBGCTracers, &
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

    real(kind=RKIND) :: &
         rtmp1, &
         rtmp2
    real (kind=RKIND), dimension (:), allocatable :: &
        BGCTracerType, &
        initialMobileFraction, &
        retentionTime, &
        releaseTime, &
        newIceBGCFraction

    ! save tracer array size
    nTracers_temp = tracerObject % nTracers
    tracerObject % nTracers = tracerObject % nTracersNotBio

    call MPAS_pool_get_config(domain % configs, "config_use_brine", conf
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
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_in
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
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nZBGC
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxAe
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxAl
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxDO
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxDI
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxDO
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxIr

    allocate(BGCTracerType(nZBGCTracers))
    allocate(initialMobileFraction(nZBGCTracers))
    allocate(retentionTime(nZBGCTracers))
    allocate(releaseTime(nZBGCTracers))
    allocate(newIceBGCFraction(nZBGCTracers))

    retentionTime(:) = 0.0_RKIND
    releaseTime(:) = 0.0_RKIND
    initialMobileFraction(:) = 0.0_RKIND
    BGCTracerType(:) = 0.0_RKIND
    newIceBGCFraction(:) = 0.0_RKIND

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

    call icepack_init_parameters(&
         ratio_Si2N_diatoms_in=config_ratio_Si_to_N_diatoms, &
         ratio_Si2N_sp_in=config_ratio_Si_to_N_small_plankton, &
         ratio_Si2N_phaeo_in=config_ratio_Si_to_N_phaeocystis, &
         ratio_S2N_diatoms_in=config_ratio_S_to_N_diatoms, &
         ratio_S2N_sp_in=config_ratio_S_to_N_small_plankton, &
         ratio_S2N_phaeo_in=config_ratio_S_to_N_phaeocystis, &
         ratio_Fe2C_diatoms_in=config_ratio_Fe_to_C_diatoms, &
         ratio_Fe2C_sp_in=config_ratio_Fe_to_C_small_plankton, &
         ratio_Fe2C_phaeo_in=config_ratio_Fe_to_C_phaeocystis, &
         ratio_Fe2N_diatoms_in=config_ratio_Fe_to_N_diatoms, &
         ratio_Fe2N_sp_in=config_ratio_Fe_to_N_small_plankton, &
         ratio_Fe2N_phaeo_in=config_ratio_Fe_to_N_phaeocystis, &
         ratio_Fe2DON_in=config_ratio_Fe_to_DON, &
         ratio_Fe2DOC_s_in=config_ratio_Fe_to_DOC_saccharids, &
         ratio_Fe2DOC_l_in=config_ratio_Fe_to_DOC_lipids, &
         chlabs_diatoms_in=config_chla_absorptivity_of_diatoms, &
         chlabs_sp_in=config_chla_absorptivity_of_small_plankton, &
         chlabs_phaeo_in=config_chla_absorptivity_of_phaeocystis, &
         alpha2max_low_diatoms_in=config_light_attenuation_diatoms, &
         alpha2max_low_sp_in=config_light_attenuation_small_plankton, &
         alpha2max_low_phaeo_in=config_light_attenuation_phaeocystis, &
         beta2max_diatoms_in=config_light_inhibition_diatoms, &
         beta2max_sp_in=config_light_inhibition_small_plankton, &
         beta2max_phaeo_in=config_light_inhibition_phaeocystis, &
         mu_max_diatoms_in=config_maximum_growth_rate_diatoms, &
         mu_max_sp_in=config_maximum_growth_rate_small_plankton, &
         mu_max_phaeo_in=config_maximum_growth_rate_phaeocystis, &
         grow_Tdep_diatoms_in=config_temperature_growth_diatoms, &
         grow_Tdep_sp_in=config_temperature_growth_small_plankton, &
         grow_Tdep_phaeo_in=config_temperature_growth_phaeocystis, &
         fr_graze_diatoms_in=config_grazed_fraction_diatoms, &
         fr_graze_sp_in=config_grazed_fraction_small_plankton, &
         fr_graze_phaeo_in=config_grazed_fraction_phaeocystis, &
         mort_pre_diatoms_in=config_mortality_diatoms, &
         mort_pre_sp_in=config_mortality_small_plankton, &
         mort_pre_phaeo_in=config_mortality_phaeocystis, &
         mort_Tdep_diatoms_in=config_temperature_mortality_diatoms, &
         mort_Tdep_sp_in=config_temperature_mortality_small_plankton, &
         mort_Tdep_phaeo_in=config_temperature_mortality_phaeocystis, &
         k_exude_diatoms_in=config_exudation_diatoms, &
         k_exude_sp_in=config_exudation_small_plankton, &
         k_exude_phaeo_in=config_exudation_phaeocystis, &
         K_Nit_diatoms_in=config_nitrate_saturation_diatoms, &
         K_Nit_sp_in=config_nitrate_saturation_small_plankton, &
         K_Nit_phaeo_in=config_nitrate_saturation_phaeocystis, &
         K_Am_diatoms_in=config_ammonium_saturation_diatoms, &
         K_Am_sp_in=config_ammonium_saturation_small_plankton, &
         K_Am_phaeo_in=config_ammonium_saturation_phaeocystis, &
         K_Sil_diatoms_in=config_silicate_saturation_diatoms, &
         K_Sil_sp_in=config_silicate_saturation_small_plankton, &
         K_Sil_phaeo_in=config_silicate_saturation_phaeocystis, &
         K_Fe_diatoms_in=config_iron_saturation_diatoms, &
         K_Fe_sp_in=config_iron_saturation_small_plankton, &
         K_Fe_phaeo_in=config_iron_saturation_phaeocystis, &
         f_don_protein_in=config_fraction_spilled_to_DON, &
         kn_bac_protein_in=config_degredation_of_DON, &
         f_don_Am_protein_in=config_fraction_DON_ammonium, &
         f_doc_s_in=config_fraction_loss_to_saccharids, &
         f_doc_l_in=config_fraction_loss_to_lipids, &
         f_exude_s_in=config_fraction_exudation_to_saccharids, &
         f_exude_l_in=config_fraction_exudation_to_lipids, &
         k_bac_s_in=config_remineralization_saccharids, &
         k_bac_l_in=config_remineralization_lipids, &
         algaltype_diatoms_in=config_mobility_type_diatoms, &
         algaltype_sp_in=config_mobility_type_small_plankton, &
         algaltype_phaeo_in=config_mobility_type_phaeocystis, &
         doctype_s_in=config_mobility_type_saccharids, &
         doctype_l_in=config_mobility_type_lipids, &
         dictype_1_in=config_mobility_type_inorganic_carbon, &
         dontype_protein_in=config_mobility_type_proteins, &
         fedtype_1_in=config_mobility_type_dissolved_iron, &
         feptype_1_in=config_mobility_type_particulate_iron, &
         zaerotype_bc1_in=config_mobility_type_black_carbon1, &
         zaerotype_bc2_in=config_mobility_type_black_carbon2, &
         zaerotype_dust1_in=config_mobility_type_dust1, &
         zaerotype_dust2_in=config_mobility_type_dust2, &
         zaerotype_dust3_in=config_mobility_type_dust3, &
         zaerotype_dust4_in=config_mobility_type_dust4, &
         ratio_C2N_diatoms_in=config_ratio_C_to_N_diatoms, &
         ratio_C2N_sp_in=config_ratio_C_to_N_small_plankton, &
         ratio_C2N_phaeo_in=config_ratio_C_to_N_phaeocystis, &
         ratio_chl2N_diatoms_in=config_ratio_chla_to_N_diatoms, &
         ratio_chl2N_sp_in=config_ratio_chla_to_N_small_plankton, &
         ratio_chl2N_phaeo_in=config_ratio_chla_to_N_phaeocystis, &
         F_abs_chl_diatoms_in=config_scales_absorption_diatoms, &
         F_abs_chl_sp_in=config_scales_absorption_small_plankton, &
         F_abs_chl_phaeo_in=config_scales_absorption_phaeocystis, &
         ratio_C2N_proteins_in=config_ratio_C_to_N_proteins, &
         nitratetype_in=config_mobility_type_nitrate, &
         ammoniumtype_in=config_mobility_type_ammonium, &
         dmspptype_in=config_mobility_type_DMSPp, &
         dmspdtype_in=config_mobility_type_DMSPd, &
         silicatetype_in=config_mobility_type_silicate, &
         humtype_in=config_mobility_type_humics, &
         frazil_scav_in=config_fraction_biotracer_in_frazil, &
         initbio_frac_in=config_new_ice_fraction_biotracer, &
         tau_min_in=config_rapid_mobile_to_stationary_time, &
         tau_max_in=config_long_mobile_to_stationary_time)

    call init_zbgc_tracer_indices(domain, tracerObject, use_nitrogen, nT
                                 BGCTracerType, initialMobileFraction, r
                                 releaseTime, newIceBGCFraction)

    call icepack_init_zbgc(bgc_tracer_type_in=BGCTracerType,        &
                           zbgc_frac_init_in=initialMobileFraction, &
                           tau_ret_in=retentionTime,                &
                           tau_rel_in=releaseTime,                  &
                           zbgc_init_frac_in=newIceBGCFraction)

    ! check calculated tracer array size
    if (nTracers_temp /= tracerObject % nTracers) then
       call mpas_log_write(&
            "init_column_tracer_object_for_biogeochemistry: nTracers_tem
            messageType=MPAS_LOG_CRIT, intArgs=(/nTracers_temp, tracerOb
    endif

    call mpas_log_write(" ----- compare values after init_zbgc -----")

    rtmp1 = config_new_ice_fraction_biotracer
    call icepack_query_parameters(initbio_frac_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('initbio_frac differs $r $r'

    rtmp1 = config_rapid_mobile_to_stationary_time
    call icepack_query_parameters(tau_min_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('tau_min differs $r $r',real

    rtmp1 = config_long_mobile_to_stationary_time
    call icepack_query_parameters(tau_max_out=rtmp2)
    if (rtmp1 /= rtmp2) call mpas_log_write('tau_max differs $r $r',real

    deallocate(BGCTracerType)
    deallocate(initialMobileFraction)
    deallocate(retentionTime)
    deallocate(releaseTime)
    deallocate(newIceBGCFraction)

  end subroutine init_column_tracer_object_for_biogeochemistry

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_zbgc_tracer_indices
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 24 May 2024
!> \details
!> Moves icepack_init_zbgc_tracer_indices to the interface
!
!-----------------------------------------------------------------------

  subroutine init_zbgc_tracer_indices(domain, tracerObject, use_nitrogen
                                      BGCTracerType, initialMobileFracti
                                      releaseTime, newIceBGCFraction)

    type(domain_type), intent(in) :: &
         domain

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    real(kind=RKIND), dimension(:), intent(inout) :: &
        BGCTracerType, &
        initialMobileFraction, &
        retentionTime, &
        releaseTime, &
        newIceBGCFraction

    integer, intent(in) :: &
         nTracersTemp

    logical, intent(in) :: &
         use_nitrogen

    logical, pointer :: &
         config_use_brine, &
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
         config_mobility_type_inorganic_carbon, &
         config_mobility_type_proteins, &
         config_mobility_type_dissolved_iron, &
         config_mobility_type_particulate_iron, &
         config_mobility_type_black_carbon1, &
         config_mobility_type_black_carbon2, &
         config_mobility_type_dust1, &
         config_mobility_type_dust2, &
         config_mobility_type_dust3, &
         config_mobility_type_dust4, &
         config_rapid_mobile_to_stationary_time, &
         config_long_mobile_to_stationary_time, &
         config_fraction_biotracer_in_frazil, &
         config_new_ice_fraction_biotracer

    integer, pointer :: &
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
         nZBGCTracers, &
         maxAerosolType, &
         maxAlgaeType, &
         maxDOCType, &
         maxDICType, &
         maxDONType, &
         maxIronType

    integer :: &
         iAerosols, &
         nTracerDependOption, &
         nCount, &
         nTracerDepend, &
         iBioLayer, &
         iBioTracer

    real(kind=RKIND) :: &
         rtmp1, &
         rtmp2

    real (kind=RKIND), dimension (:), allocatable :: &
        algalType, &
        docType, &
        dicType, &
        donType, &
        fedType, &
        fepType, &
        zAeroType

    call MPAS_pool_get_config(domain % configs, "config_use_brine", conf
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
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_in
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_pr
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_di
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_pa
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_bl
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_bl
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_du
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_du
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_du
    call MPAS_pool_get_config(domain % configs, "config_mobility_type_du
    call MPAS_pool_get_config(domain % configs, "config_rapid_mobile_to_
                                                 config_rapid_mobile_to_
    call MPAS_pool_get_config(domain % configs, "config_long_mobile_to_s
                                                 config_long_mobile_to_s
    call MPAS_pool_get_config(domain % configs, "config_fraction_biotrac
                                                 config_fraction_biotrac
    call MPAS_pool_get_config(domain % configs, "config_new_ice_fraction
                                                 config_new_ice_fraction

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
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "nZBGC
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxAe
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxAl
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxDO
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxDI
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxDO
    call MPAS_pool_get_dimension(domain % blocklist % dimensions, "maxIr

      tracerObject % nTracersNotBio = tracerObject % nTracers
      tracerObject % index_brineFraction = 0
      if (config_use_brine) then
          tracerObject % index_brineFraction = tracerObject % nTracers +
          tracerObject % nTracers = tracerObject % nTracers + 1
          tracerObject % parentIndex(tracerObject % index_brineFraction)
          tracerObject % firstAncestorMask  (tracerObject % index_brineF
          tracerObject % firstAncestorMask  (tracerObject % index_brineF
          tracerObject % firstAncestorMask  (tracerObject % index_brineF
          tracerObject % ancestorNumber(tracerObject % index_brineFracti
          tracerObject % ancestorIndices  (tracerObject % index_brineFra
          tracerObject % ancestorIndices  (tracerObject % index_brineFra
      endif

      nTracerDependOption = 0                    ! if tracerObject % ind
      if (tracerObject % index_brineFraction == 0) nTracerDependOption =

      !-----------------------------------------------------------------
      ! biogeochemistry
      !-----------------------------------------------------------------

      tracerObject % nBioTracers = 0
      tracerObject % nBioTracersShortwave = 0

      ! vectors of size maxAlgaeType
      tracerObject % index_algaeConcLayer(:) = 0
      tracerObject % index_algalCarbonLayer(:) = 0
      tracerObject % index_algalChlorophyllLayer(:) = 0
      tracerObject % index_algaeConc(:) = 0
      tracerObject % index_algalCarbon(:) = 0
      tracerObject % index_algalChlorophyll(:) = 0

      ! vectors of size maxDICType
      tracerObject % index_DICConcLayer(:) = 0
      tracerObject % index_DICConc(:) = 0

      ! vectors of size maxDOCType
      tracerObject % index_DOCConcLayer(:) = 0
      tracerObject % index_DOCConc(:) = 0

      ! vectors of size maxDONType
      tracerObject % index_DONConcLayer(:) = 0
      tracerObject % index_DONConc(:) = 0

      ! vectors of size maxIronType
      tracerObject % index_dissolvedIronConcLayer(:) = 0
      tracerObject % index_particulateIronConcLayer(:) = 0
      tracerObject % index_dissolvedIronConc(:) = 0
      tracerObject % index_particulateIronConc(:) = 0

      ! vectors of size maxAerosolType
      tracerObject % index_verticalAerosolsConcLayer(:) = 0
      tracerObject % index_verticalAerosolsConcShortwave(:) = 0
      tracerObject % index_verticalAerosolsConc(:) = 0

      tracerObject % index_nitrateConcLayer    = 0
      tracerObject % index_ammoniumConcLayer   = 0
      tracerObject % index_silicateConcLayer    = 0
      tracerObject % index_DMSPpConcLayer  = 0
      tracerObject % index_DMSPdConcLayer  = 0
      tracerObject % index_DMSConcLayer    = 0
      tracerObject % index_nonreactiveConcLayer = 0
      tracerObject % index_humicsConcLayer = 0
      tracerObject % index_chlorophyllShortwave     = 0
      tracerObject % index_LayerIndexToBioIndex(:)  = 0
      tracerObject % index_LayerIndexToDataArray(:) = 0

      tracerObject % index_nitrateConc    = 0
      tracerObject % index_ammoniumConc   = 0
      tracerObject % index_silicateConc   = 0
      tracerObject % index_DMSPpConc  = 0
      tracerObject % index_DMSPdConc  = 0
      tracerObject % index_DMSConc    = 0
      tracerObject % index_nonreactiveConc    = 0
      tracerObject % index_humicsConc    = 0

      allocate(algalType(maxAlgaeType))
      allocate(docType(maxDOCType))
      allocate(dicType(maxDICType))
      allocate(donType(maxDONType))
      allocate(fedType(maxIronType))
      allocate(fepType(maxIronType))
      allocate(zAeroType(maxAerosolType))

      algalType(1) = config_mobility_type_diatoms
      algalType(2) = config_mobility_type_small_plankton
      algalType(3) = config_mobility_type_phaeocystis

      docType(1) = config_mobility_type_saccharids
      docType(2) = config_mobility_type_lipids

      dicType(1) = config_mobility_type_inorganic_carbon

      donType(1) = config_mobility_type_proteins

      fedType(1) = config_mobility_type_dissolved_iron
      fepType(1) = config_mobility_type_particulate_iron

      zAeroType(1) = config_mobility_type_black_carbon1
      zAeroType(2) = config_mobility_type_black_carbon2
      zAeroType(3) = config_mobility_type_dust1
      zAeroType(4) = config_mobility_type_dust2
      zAeroType(5) = config_mobility_type_dust3
      zAeroType(6) = config_mobility_type_dust4

      if (config_use_skeletal_biochemistry) then

         nCount = 1
         nTracerDepend = 0

         if (config_use_shortwave_bioabsorption) then
           tracerObject % index_chlorophyllShortwave = 1
           tracerObject % nBioTracersShortwave = nIceLayers+nSnowLayers+
                                                                        
          endif
      elseif (config_use_vertical_tracers) then ! defined on nBioLayers+
                                                ! and 2 snow layers (sno
         nCount = nBioLayers + 1
         nTracerDepend = 2 + tracerObject % index_brineFraction + nTrace

         if (use_nitrogen) then
            if (config_use_shortwave_bioabsorption) then
               tracerObject % index_chlorophyllShortwave = 1
               tracerObject % nBioTracersShortwave = nIceLayers+nSnowLay
            endif
         endif ! use_nitrogen

      endif ! config_use_skeletal_biochemistry or config_use_vertical_tr

      if (config_use_skeletal_biochemistry .or. config_use_vertical_trac

      !-----------------------------------------------------------------
      ! assign tracer indices and dependencies
      ! BGCTracerType: < 0  purely mobile , >= 0 stationary
      !-----------------------------------------------------------------

      if (use_nitrogen) then
         do iBioTracer = 1, nAlgae
            call init_bgc_tracer_indices(nCount, tracerObject % index_br
                                      tracerObject % index_algaeConc(iBi
                                      tracerObject % index_algaeConcLaye
                                      algalType(iBioTracer),  nTracerDep
                                      tracerObject % nTracers,          
                                      tracerObject % nBioTracers,       
                                      BGCTracerType,                    
                                      tracerObject % parentIndex,       
                                      tracerObject % firstAncestorMask, 
                                      tracerObject % ancestorNumber,    
                                      tracerObject % ancestorIndices,   
                                      tracerObject % index_LayerIndexToB
            tracerObject % index_LayerIndexToDataArray(tracerObject % in
                           = iBioTracer
         enddo   ! iBioTracer
      endif ! use_nitrogen

      if (config_use_nitrate) then
         call init_bgc_tracer_indices(&
                                      nCount, tracerObject % index_brine
                                      tracerObject % index_nitrateConc, 
                                      tracerObject % index_nitrateConcLa
                                      config_mobility_type_nitrate, nTra
                                      tracerObject % nTracers,          
                                      tracerObject % nBioTracers,       
                                      BGCTracerType,                    
                                      tracerObject % parentIndex,       
                                      tracerObject % firstAncestorMask, 
                                      tracerObject % ancestorNumber,    
                                      tracerObject % ancestorIndices,   
                                      tracerObject % index_LayerIndexToB
            tracerObject % index_LayerIndexToDataArray(tracerObject % in
                           = maxAlgaeType + 1
      endif ! config_use_nitrate

      if (config_use_carbon) then
       !
       ! Algal C is not yet distinct from algal N
       ! * Reqires exudation and/or changing C:N ratios
       ! for implementation
       !
       !  do iBioTracer = 1,nAlgae
       !     call init_bgc_tracer_indices(nCount,tracerObject % index_br
       !                               tracerObject % index_algalCarbon(
       !                               tracerObject % index_algalCarbonL
       !                               algalType(iBioTracer),   nTracerD
       !                               tracerObject % nTracers,         
       !                               tracerObject % nBioTracers,      
       !                               BGCTracerType,                   
       !                               tracerObject % parentIndex,      
       !                               tracerObject % firstAncestorMask,
       !                               tracerObject % ancestorNumber,   
       !                               tracerObject % ancestorIndices,  
       !                               tracerObject % index_LayerIndexTo
       !     tracerObject % index_LayerIndexToDataArray(tracerObject % i
       !                    = maxAlgaeType + 1 + iBioTracer
       !  enddo   ! iBioTracer

         do iBioTracer = 1, nDOC
            call init_bgc_tracer_indices(&
                                      nCount, tracerObject % index_brine
                                      tracerObject % index_DOCConc(iBioT
                                      tracerObject % index_DOCConcLayer(
                                      docType(iBioTracer), nTracerDepend
                                      tracerObject % nTracers,          
                                      tracerObject % nBioTracers,       
                                      BGCTracerType,                    
                                      tracerObject % parentIndex,       
                                      tracerObject % firstAncestorMask, 
                                      tracerObject % ancestorNumber,    
                                      tracerObject % ancestorIndices,   
                                      tracerObject % index_LayerIndexToB
            tracerObject % index_LayerIndexToDataArray(tracerObject % in
                           = maxAlgaeType + 1 + iBioTracer
         enddo   ! iBioTracer
         do iBioTracer = 1, nDIC
            call init_bgc_tracer_indices(nCount, tracerObject % index_br
                                      tracerObject % index_DICConc(iBioT
                                      tracerObject % index_DICConcLayer(
                                      dicType(iBioTracer), nTracerDepend
                                      tracerObject % nTracers,          
                                      tracerObject % nBioTracers,       
                                      BGCTracerType,                    
                                      tracerObject % parentIndex,       
                                      tracerObject % firstAncestorMask, 
                                      tracerObject % ancestorNumber,    
                                      tracerObject % ancestorIndices,   
                                      tracerObject % index_LayerIndexToB
            tracerObject % index_LayerIndexToDataArray(tracerObject % in
                           = maxAlgaeType + maxDOCType + 1 + iBioTracer
         enddo   ! iBioTracer
      endif      ! config_use_carbon

      if (config_use_chlorophyll) then
         do iBioTracer = 1, nAlgae
            call init_bgc_tracer_indices(nCount, tracerObject % index_br
                                      tracerObject % index_algalChloroph
                                      tracerObject % index_algalChloroph
                                      algalType(iBioTracer), nTracerDepe
                                      tracerObject % nTracers,          
                                      tracerObject % nBioTracers,       
                                      BGCTracerType,                    
                                      tracerObject % parentIndex,       
                                      tracerObject % firstAncestorMask, 
                                      tracerObject % ancestorNumber,    
                                      tracerObject % ancestorIndices,   
                                      tracerObject % index_LayerIndexToB
            tracerObject % index_LayerIndexToDataArray(tracerObject % in
                           = maxAlgaeType + 1 + maxDOCType + maxDICType 
         enddo   ! iBioTracer
      endif      ! config_use_chlorophyll

      if (config_use_ammonium) then
         call init_bgc_tracer_indices(nCount, tracerObject % index_brine
                                      tracerObject % index_ammoniumConc,
                                      tracerObject % index_ammoniumConcL
                                      config_mobility_type_ammonium,    
                                      nTracerDepend,                    
                                      tracerObject % nTracers,          
                                      tracerObject % nBioTracers,       
                                      BGCTracerType,                    
                                      tracerObject % parentIndex,       
                                      tracerObject % firstAncestorMask, 
                                      tracerObject % ancestorNumber,    
                                      tracerObject % ancestorIndices,   
                                      tracerObject % index_LayerIndexToB
            tracerObject % index_LayerIndexToDataArray(tracerObject % in
                           = 2*maxAlgaeType + maxDOCType + maxDICType + 
      endif
      if (config_use_silicate) then
         call init_bgc_tracer_indices(nCount, tracerObject % index_brine
                                      tracerObject % index_silicateConc,
                                      tracerObject % index_silicateConcL
                                      config_mobility_type_silicate,    
                                      nTracerDepend,                    
                                      tracerObject % nTracers,          
                                      tracerObject % nBioTracers,       
                                      BGCTracerType,                    
                                      tracerObject % parentIndex,       
                                      tracerObject % firstAncestorMask, 
                                      tracerObject % ancestorNumber,    
                                      tracerObject % ancestorIndices,   
                                      tracerObject % index_LayerIndexToB
            tracerObject % index_LayerIndexToDataArray(tracerObject % in
                           = 2*maxAlgaeType + maxDOCType + maxDICType + 
      endif
      if (config_use_DMS) then   ! all together
         call init_bgc_tracer_indices(nCount, tracerObject % index_brine
                                      tracerObject % index_DMSPpConc,   
                                      tracerObject % index_DMSPpConcLaye
                                      config_mobility_type_DMSPp, nTrace
                                      tracerObject % nTracers,          
                                      tracerObject % nBioTracers,       
                                      BGCTracerType,                    
                                      tracerObject % parentIndex,       
                                      tracerObject % firstAncestorMask, 
                                      tracerObject % ancestorNumber,    
                                      tracerObject % ancestorIndices,   
                                      tracerObject % index_LayerIndexToB
            tracerObject % index_LayerIndexToDataArray(tracerObject % in
                           = 2*maxAlgaeType + maxDOCType + maxDICType + 

            call init_bgc_tracer_indices(nCount, tracerObject % index_br
                                      tracerObject % index_DMSPdConc,   
                                      tracerObject % index_DMSPdConcLaye
                                      config_mobility_type_DMSPd, nTrace
                                      tracerObject % nTracers,          
                                      tracerObject % nBioTracers,       
                                      BGCTracerType,                    
                                      tracerObject % parentIndex,       
                                      tracerObject % firstAncestorMask, 
                                      tracerObject % ancestorNumber,    
                                      tracerObject % ancestorIndices,   
                                      tracerObject % index_LayerIndexToB
            tracerObject % index_LayerIndexToDataArray(tracerObject % in
                           = 2*maxAlgaeType + maxDOCType + maxDICType + 

            call init_bgc_tracer_indices(nCount, tracerObject % index_br
                                      tracerObject % index_DMSConc,     
                                      tracerObject % index_DMSConcLayer,
                                      config_mobility_type_DMSPd, nTrace
                                      tracerObject % nTracers,          
                                      tracerObject % nBioTracers,       
                                      BGCTracerType,                    
                                      tracerObject % parentIndex,       
                                      tracerObject % firstAncestorMask, 
                                      tracerObject % ancestorNumber,    
                                      tracerObject % ancestorIndices,   
                                      tracerObject % index_LayerIndexToB
            tracerObject % index_LayerIndexToDataArray(tracerObject % in
                           = 2*maxAlgaeType + maxDOCType + maxDICType + 
      endif
      if (config_use_nonreactive) then
         call init_bgc_tracer_indices(nCount, tracerObject % index_brine
                                      tracerObject % index_nonreactiveCo
                                      tracerObject % index_nonreactiveCo
                                      config_mobility_type_nitrate, nTra
                                      tracerObject % nTracers,          
                                      tracerObject % nBioTracers,       
                                      BGCTracerType,                    
                                      tracerObject % parentIndex,       
                                      tracerObject % firstAncestorMask, 
                                      tracerObject % ancestorNumber,    
                                      tracerObject % ancestorIndices,   
                                      tracerObject % index_LayerIndexToB
            tracerObject % index_LayerIndexToDataArray(tracerObject % in
                           = 2*maxAlgaeType + maxDOCType + maxDICType + 
      endif
      if (config_use_DON) then
         do iBioTracer = 1, nDON
            call init_bgc_tracer_indices(nCount, tracerObject % index_br
                                      tracerObject % index_DONConc(iBioT
                                      tracerObject % index_DONConcLayer(
                                      donType(iBioTracer), nTracerDepend
                                      tracerObject % nTracers,          
                                      tracerObject % nBioTracers,       
                                      BGCTracerType,                    
                                      tracerObject % parentIndex,       
                                      tracerObject % firstAncestorMask, 
                                      tracerObject % ancestorNumber,    
                                      tracerObject % ancestorIndices,   
                                      tracerObject % index_LayerIndexToB
            tracerObject % index_LayerIndexToDataArray(tracerObject % in
                           = 2*maxAlgaeType + maxDOCType + maxDICType + 
         enddo   ! iBioTracer
      endif      ! config_use_DON
      if (config_use_iron) then
         do iBioTracer = 1, nDissolvedIron
            call init_bgc_tracer_indices(nCount, tracerObject % index_br
                                      tracerObject % index_dissolvedIron
                                      tracerObject % index_dissolvedIron
                                      fedType(iBioTracer), nTracerDepend
                                      tracerObject % nTracers,          
                                      tracerObject % nBioTracers,       
                                      BGCTracerType,   tracerObject % pa
                                      tracerObject % firstAncestorMask, 
                                      tracerObject % ancestorNumber,    
                                      tracerObject % ancestorIndices,   
                                      tracerObject % index_LayerIndexToB
            tracerObject % index_LayerIndexToDataArray(tracerObject % in
                           = 2*maxAlgaeType + maxDOCType + maxDICType + 
         enddo   ! iBioTracer
         do iBioTracer = 1, nParticulateIron
            call init_bgc_tracer_indices(nCount, tracerObject % index_br
                                      tracerObject % index_particulateIr
                                      tracerObject % index_particulateIr
                                      fepType(iBioTracer), nTracerDepend
                                      tracerObject % nTracers,          
                                      tracerObject % nBioTracers,       
                                      BGCTracerType,   tracerObject % pa
                                      tracerObject % firstAncestorMask, 
                                      tracerObject % ancestorNumber,    
                                      tracerObject % ancestorIndices,   
                                      tracerObject % index_LayerIndexToB
            tracerObject % index_LayerIndexToDataArray(tracerObject % in
                           = 2*maxAlgaeType + maxDOCType + maxDICType + 
         enddo   ! iBioTracer
      endif      ! config_use_iron

      if (config_use_humics) then
         call init_bgc_tracer_indices(nCount, tracerObject % index_brine
                                      tracerObject % index_humicsConc,  
                                      tracerObject % index_humicsConcLay
                                      config_mobility_type_humics, nTrac
                                      tracerObject % nTracers,          
                                      tracerObject % nBioTracers,       
                                      BGCTracerType,                    
                                      tracerObject % parentIndex,       
                                      tracerObject % firstAncestorMask, 
                                      tracerObject % ancestorNumber,    
                                      tracerObject % ancestorIndices,   
                                      tracerObject % index_LayerIndexToB
            tracerObject % index_LayerIndexToDataArray(tracerObject % in
                           = 2*maxAlgaeType + maxDOCType + 8 + maxDICTyp
      endif
      endif  ! config_use_skeletal_biochemistry or config_use_vertical_t

      if (config_use_vertical_tracers) then ! defined on nBioLayers+1 in
                                            ! and 2 snow layers (snow su
         nCount = nBioLayers + 1
         nTracerDepend = 2 + tracerObject % index_brineFraction + nTrace

         ! z layer aerosols
         if (config_use_zaerosols) then
            do iBioTracer = 1, nzAerosols
               if (config_use_shortwave_bioabsorption) then
                  tracerObject % index_verticalAerosolsConcShortwave(iBi
                                 tracerObject % nBioTracersShortwave + 1
                  tracerObject % nBioTracersShortwave = &
                                 tracerObject % nBioTracersShortwave + n
               endif
               call init_bgc_tracer_indices(nCount, tracerObject % index
                                         tracerObject % index_verticalAe
                                         tracerObject % index_verticalAe
                                         zAeroType(iBioTracer), nTracerD
                                         tracerObject % nTracers,       
                                         tracerObject % nBioTracers,    
                                         BGCTracerType, tracerObject % p
                                         tracerObject % firstAncestorMas
                                         tracerObject % ancestorNumber, 
                                         tracerObject % ancestorIndices,
                                         tracerObject % index_LayerIndex
               tracerObject % index_LayerIndexToDataArray(tracerObject %
                              = 2*maxAlgaeType + maxDOCType + maxDICType
            enddo   ! iBioTracer
         endif      ! config_use_zaerosols

         tracerObject % index_mobileFraction = 0
         if (tracerObject % nBioTracers > 0) then
            tracerObject % index_mobileFraction = tracerObject % nTracer
            tracerObject % nTracers = tracerObject % nTracers + tracerOb
            do iBioLayer = 1,tracerObject % nBioTracers
               initialMobileFraction(iBioLayer) = 1.0_RKIND
               tracerObject % parentIndex(tracerObject % index_mobileFra
                              = 2+tracerObject % index_brineFraction
               tracerObject % firstAncestorMask(tracerObject % index_mob
               tracerObject % firstAncestorMask(tracerObject % index_mob
               tracerObject % firstAncestorMask(tracerObject % index_mob
               tracerObject % ancestorNumber(tracerObject % index_mobile
               tracerObject % ancestorIndices(tracerObject % index_mobil
                              = tracerObject % index_brineFraction
               tracerObject % ancestorIndices(tracerObject % index_mobil
               retentionTime(iBioLayer) = 1.0_RKIND
               releaseTime(iBioLayer) = config_rapid_mobile_to_stationar

               if (BGCTracerType(iBioLayer) >=  0.0_RKIND .and. BGCTrace
                  retentionTime(iBioLayer) = config_rapid_mobile_to_stat
                  releaseTime(iBioLayer) = config_long_mobile_to_station
                  initialMobileFraction(iBioLayer) = 1.0_RKIND
               elseif (BGCTracerType(iBioLayer) >= 0.5_RKIND .and. BGCTr
                  retentionTime(iBioLayer) = config_rapid_mobile_to_stat
                  releaseTime(iBioLayer) = config_rapid_mobile_to_statio
                  initialMobileFraction(iBioLayer) = 1.0_RKIND
               elseif (BGCTracerType(iBioLayer) >= 1.0_RKIND .and. BGCTr
                  retentionTime(iBioLayer) = config_long_mobile_to_stati
                  releaseTime(iBioLayer) = config_rapid_mobile_to_statio
                  initialMobileFraction(iBioLayer) = 1.0_RKIND
               elseif (BGCTracerType(iBioLayer) >= 2.0_RKIND ) then
                  retentionTime(iBioLayer) = config_long_mobile_to_stati
                  releaseTime(iBioLayer) = config_long_mobile_to_station
                  initialMobileFraction(iBioLayer) = 1.0_RKIND
               endif
            enddo
         endif

      endif ! config_use_vertical_tracers

      do iBioLayer = 1, tracerObject % nBioTracers
         newIceBGCFraction(iBioLayer) = config_fraction_biotracer_in_fra
         if (BGCTracerType(iBioLayer) < 0.0_RKIND) &
               newIceBGCFraction(iBioLayer) = config_new_ice_fraction_bi
      enddo

      if (.NOT.config_use_shortwave_bioabsorption) tracerObject % nBioTr

      !-----------------------------------------------------------------
      ! final consistency checks
      !-----------------------------------------------------------------

      if (tracerObject % nBioTracers > nZBGCTracers) then
         call mpas_log_write(&
            "init_zbgc_tracer_indices: nBioTracers $i, greater than max 
            messageType=MPAS_LOG_CRIT, intArgs=(/tracerObject % nBioTrac
      endif

      deallocate(algalType)
      deallocate(docType)
      deallocate(dicType)
      deallocate(donType)
      deallocate(fedType)
      deallocate(fepType)
      deallocate(zAeroType)

  end subroutine init_zbgc_tracer_indices

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  init_bgc_tracer_indices
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 24 May 2024
!> \details
!>
!> Moves icepack_init_bgc_trcr to the interface
!
!-----------------------------------------------------------------------

  subroutine init_bgc_tracer_indices( nCount,          iBrineFraction, &
                                      iBGCConc,        iBGCConcLayer,  &
                                      BGCType,         nTracerDepend,  &
                                      nTracers,        nBioTracers,    &
                                      BGCTracerType,   parentIndexBGC, &
                                      firstAncestorMaskBGC,            &
                                      ancestorNumberBGC,               &
                                      ancestorIndicesBGC,              &
                                      layerIndexToBioIndex)

      integer, intent(in) :: &
         nCount           , & ! counter
         nTracerDepend    , & ! tracer dependency index
         iBrineFraction

      integer, intent(inout) :: &
         nTracers         , & ! number of tracers
         nBioTracers      , & ! number of bio tracers
         iBGCConc         , & ! tracer index
         iBGCConcLayer        ! bio tracer index

      integer, dimension(:), intent(inout) :: &
         parentIndexBGC   , & ! tracer dependencies
         ancestorNumberBGC, & ! number of underlying tracer layers
         layerIndexToBioIndex

      integer, dimension(:,:), intent(inout) :: &
         ancestorIndicesBGC    ! indices of underlying tracer layers

      real (kind=RKIND), dimension(:,:), intent(inout) :: &
         firstAncestorMaskBGC  ! = 0 or 1 depending on tracer dependency
                               ! argument 2:  (1) aice, (2) vice, (3) vs

      real (kind=RKIND), intent(in) :: &
         BGCType               ! bio tracer transport type (mobile vs st

      real (kind=RKIND), dimension(:), intent(inout) :: &
         BGCTracerType         ! bio tracer transport type array

      ! local variables

      integer :: &
         iCount , & ! loop index
         nTemp  , & ! temporary values
         ancestorIndicesBGC1, & ! temporary values
         ancestorIndicesBGC2

      real (kind=RKIND) :: &
         firstAncestorMaskBGC1, & ! temporary values
         firstAncestorMaskBGC2, &
         firstAncestorMaskBGC3

         iBGCConc = nTracers + 1
         nBioTracers = nBioTracers + 1
         iBGCConcLayer = nBioTracers
         BGCTracerType(nBioTracers) = BGCType

         if (nCount > 1) then
            ! include vertical bgc in snow
            do iCount = nCount, nCount+1
               nTracers = nTracers + 1
               parentIndexBGC  (iBGCConc + iCount  ) = 2 ! snow volume
               firstAncestorMaskBGC    (iBGCConc + iCount,1) = 0.0_RKIND
               firstAncestorMaskBGC    (iBGCConc + iCount,2) = 0.0_RKIND
               firstAncestorMaskBGC    (iBGCConc + iCount,3) = 1.0_RKIND
               ancestorNumberBGC(iBGCConc + iCount  ) = 0
               ancestorIndicesBGC    (iBGCConc + iCount,1) = 0
               ancestorIndicesBGC    (iBGCConc + iCount,2) = 0
            enddo

            firstAncestorMaskBGC1 = 0.0_RKIND
            firstAncestorMaskBGC2 = 1.0_RKIND
            firstAncestorMaskBGC3 = 0.0_RKIND
            nTemp = 1
            ancestorIndicesBGC1 = iBrineFraction
            ancestorIndicesBGC2 = 0
         else  ! nCount = 1
            firstAncestorMaskBGC1 = 1.0_RKIND
            firstAncestorMaskBGC2 = 0.0_RKIND
            firstAncestorMaskBGC3 = 0.0_RKIND
            nTemp = 0
            ancestorIndicesBGC1 = 0
            ancestorIndicesBGC2 = 0
         endif ! nCount

         do iCount = 1, nCount     !in ice
            nTracers = nTracers + 1
            parentIndexBGC  (iBGCConc + iCount - 1  ) = nTracerDepend
            firstAncestorMaskBGC    (iBGCConc + iCount - 1,1) = firstAnc
            firstAncestorMaskBGC    (iBGCConc + iCount - 1,2) = firstAnc
            firstAncestorMaskBGC    (iBGCConc + iCount - 1,3) = firstAnc
            ancestorNumberBGC(iBGCConc + iCount - 1  ) = nTemp
            ancestorIndicesBGC    (iBGCConc + iCount - 1,1) = ancestorIn
            ancestorIndicesBGC    (iBGCConc + iCount - 1,2) = ancestorIn
         enddo

         layerIndexToBioIndex (iBGCConcLayer) = iBGCConc

  end subroutine init_bgc_tracer_indices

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

    use icepack_intfc, only: &
         icepack_init_bgc, &
         icepack_init_hbrine, &
         icepack_load_ocean_bio_array

    type(domain_type), intent(inout) :: domain

    type(ciceTracerObjectType), intent(inout) :: &
         tracerObject

    type(block_type), pointer :: &
         block

    type(MPAS_pool_type), pointer :: &
         biogeochemistry, &
         diagnostics_biogeochemistry, &
         ocean_coupling, &
         tracers

    logical, pointer :: &
         config_use_brine, &
         config_use_vertical_tracers, &
         config_use_skeletal_biochemistry, &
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
         DOCPoolFractions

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
         nCellsSolve

    integer :: &
         iCell

    logical :: &
         abortFlag, &
         setGetPhysicsTracers, &
         setGetBGCTracers

    character(len=strKIND) :: &
         abortMessage

    call MPAS_pool_get_config(domain % configs, "config_use_brine", conf
    call MPAS_pool_get_config(domain % configs, "config_do_restart_hbrin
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
       call MPAS_pool_get_subpool(block % structs, "diagnostics_biogeoch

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
       call MPAS_pool_get_array(biogeochemistry, "DOCPoolFractions", DOC

       call MPAS_pool_get_subpool(block % structs, "ocean_coupling", oce
       call MPAS_pool_get_array(ocean_coupling, "seaSurfaceSalinity", se

       call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
       call MPAS_pool_get_array(tracers, "iceSalinity", iceSalinity, 1)
       call MPAS_pool_get_array(tracers, "brineFraction", brineFraction,

       call MPAS_pool_get_dimension(block % dimensions, "nCellsSolve", n

       call icepack_init_hbrine(&
            bgrid_out=biologyGrid, &
            igrid_out=interfaceBiologyGrid, &
            cgrid_out=verticalGrid, &
            icgrid_out=interfaceGrid, &
            swgrid_out=verticalShortwaveGrid, &
            phi_snow=config_snow_porosity_at_ice_surface)

       do iCell = 1, nCellsSolve
          if (.not. config_do_restart_hbrine) then
             ! initialize newly formed ice
             newlyFormedIce(:,iCell) = 1

             ! initialize brine fraction
             brineFraction(:,:,iCell) = 1.0_RKIND
          endif

          ! set the category tracer array
          call set_cice_tracer_array_category(block, tracerObject, &
               tracerArrayCategory, iCell, setGetPhysicsTracers, setGetB

          if (config_use_vertical_tracers .or. config_use_skeletal_bioch

             call icepack_load_ocean_bio_array(&
                  nit=oceanNitrateConc(iCell), &
                  amm=oceanAmmoniumConc(iCell), &
                  sil=oceanSilicateConc(iCell), &
                  dmsp=oceanDMSPConc(iCell), &
                  dms=oceanDMSConc(iCell), &
                  algalN=oceanAlgaeConc(:,iCell), &
                  doc=oceanDOCConc(:,iCell), &
                  don=oceanDONConc(:,iCell), &
                  dic=oceanDICConc(:,iCell), &
                  fed=oceanDissolvedIronConc(:,iCell), &
                  fep=oceanParticulateIronConc(:,iCell), &
                  zaeros=oceanZAerosolConc(:,iCell), &
                  ocean_bio_all=oceanBioConcentrations(:,iCell), &
                  hum=oceanHumicsConc(iCell))

             call icepack_init_bgc(&
                  sicen=iceSalinity(:,:,iCell), &
                  trcrn=tracerArrayCategory(tracerObject % nTracersNotBi
                  sss=seaSurfaceSalinity(iCell), &
                  ocean_bio_all=oceanBioConcentrations(:,iCell), &
                  DOCPoolFractions=DOCPoolFractions)

             call seaice_icepack_write_warnings(icepack_warnings_aborted

          endif ! biogeochemistry

          ! get the category tracer array
          call get_cice_tracer_array_category(block, tracerObject, &
               tracerArrayCategory, iCell, setGetPhysicsTracers, setGetB

       enddo ! iCell

       block => block % next
    end do

  end subroutine init_column_biogeochemistry_profiles

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_icepack_reinitialize_diagnostics_thermodynamics
!
!> \brief Reinitialize thermodynamics diagnostics
!> \author Adrian K. Turner, Elizabeth Hunke, Darin Comeau, Nicole Jeffe
!> \date 2022-2023
!> \details
!>  Reinitialize thermodynamics diagnostics
!
!-----------------------------------------------------------------------

  subroutine seaice_icepack_reinitialize_diagnostics_thermodynamics(doma

    type(domain_type) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         atmosFluxesPool, &
         meltGrowthRatesPool, &
         diagnosticsPool, &
         tracersAggregatePool, &
         pondsPool, &
         shortwavePool, &
         dragPool, &
         snowPool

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

    ! snow model
    real(kind=RKIND), dimension(:), pointer :: &
         snowLossToLeads, &
         snowMeltMassCell, &
         snowDensityViaContent, &
         snowDensityViaCompaction, &
         snowRadiusInStandardRadiationScheme

    real(kind=RKIND), dimension(:,:), pointer :: &
         snowMeltMassCategory, &
         snowRadiusInStandardRadiationSchemeCategory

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
    real(kind=RKIND), pointer :: &
         config_ice_ocean_drag_coefficient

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
         config_use_column_physics, &
         config_use_column_snow_tracers

    call MPAS_pool_get_config(domain % blocklist % configs, "config_use_

    if (config_use_column_physics) then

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

          !fresh_ai  (:,:,:) = 0.0_RKIND
          !fsalt_ai  (:,:,:) = 0.0_RKIND
          !fhocn_ai  (:,:,:) = 0.0_RKIND
          !fswthru_ai(:,:,:) = 0.0_RKIND

          ! shortwave
          call MPAS_pool_get_subpool(block % structs, "shortwave", short

          call MPAS_pool_get_array(shortwavePool, "bareIceAlbedoCell", b
          call MPAS_pool_get_array(shortwavePool, "snowAlbedoCell", snow
          call MPAS_pool_get_array(shortwavePool, "pondAlbedoCell", pond

          bareIceAlbedoCell = 0.0_RKIND
          snowAlbedoCell    = 0.0_RKIND
          pondAlbedoCell    = 0.0_RKIND

          ! form drag
          call MPAS_pool_get_config(block % configs, "config_ice_ocean_d
                                    config_ice_ocean_drag_coefficient)

          call MPAS_pool_get_subpool(block % structs, "drag", dragPool)

          call MPAS_pool_get_array(dragPool, "oceanDragCoefficient", oce
          call MPAS_pool_get_array(dragPool, "airDragCoefficient", airDr

          oceanDragCoefficient = config_ice_ocean_drag_coefficient
          airDragCoefficient   = seaice_icepack_initial_air_drag_coeffic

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

          ! snow
          call MPAS_pool_get_config(block % configs, "config_use_column_
          if (config_use_column_snow_tracers) then

             call MPAS_pool_get_subpool(block % structs, "snow", snowPoo
             call MPAS_pool_get_array(snowPool, "snowLossToLeads", snowL
             call MPAS_pool_get_array(snowPool, "snowMeltMassCell", snow
             call MPAS_pool_get_array(snowPool, "snowMeltMassCategory", 
             call MPAS_pool_get_array(snowPool, "snowDensityViaContent",
             call MPAS_pool_get_array(snowPool, "snowDensityViaCompactio
             call MPAS_pool_get_array(snowPool, "snowRadiusInStandardRad
             call MPAS_pool_get_array(snowPool, "snowRadiusInStandardRad

             snowLossToLeads             = 0.0_RKIND
             snowMeltMassCell            = 0.0_RKIND
             snowMeltMassCategory        = 0.0_RKIND
             snowDensityViaContent       = 0.0_RKIND
             snowDensityViaCompaction    = 0.0_RKIND
             snowRadiusInStandardRadiationScheme         = 0.0_RKIND
             snowRadiusInStandardRadiationSchemeCategory = 0.0_RKIND

          end if ! config_use_column_snow_tracers

          block => block % next
       end do

    endif ! config_use_column_physics

  end subroutine seaice_icepack_reinitialize_diagnostics_thermodynamics

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_icepack_reinitialize_diagnostics_dynamics
!
!> \brief Reinitialize dynamics diagnostics
!> \author Adrian K. Turner, LANL
!> \date 27th September 2015
!> \details
!>  Reinitialize dynamics diagnostics
!
!-----------------------------------------------------------------------

  subroutine seaice_icepack_reinitialize_diagnostics_dynamics(domain)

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
         config_use_column_physics, &
         config_use_velocity_solver

    character(len=strKIND), pointer :: &
         config_stress_divergence_scheme

    call MPAS_pool_get_config(domain % blocklist % configs, "config_use_
    call MPAS_pool_get_config(domain % blocklist % configs, "config_use_
    call MPAS_pool_get_config(domain % blocklist % configs, "config_stre

    if (config_use_column_physics) then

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

    endif ! config_use_column_physics

  end subroutine seaice_icepack_reinitialize_diagnostics_dynamics

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_icepack_reinitialize_diagnostics_bgc
!
!> \brief Reinitialize BGC diagnostics
!> \author Adrian K. Turner, Nicole Jeffery, LANL
!> \date 2022-2023
!> \details
!>  Reinitialize BGC diagnostics
!
!-----------------------------------------------------------------------

  subroutine seaice_icepack_reinitialize_diagnostics_bgc(domain)

    type(domain_type) :: domain

    type(block_type), pointer :: block

    type(MPAS_pool_type), pointer :: &
         biogeochemistryPool, &
         diagnostics_biogeochemistryPool, &
         tracers_aggregatePool

    ! biogeochemistry
    real(kind=RKIND), dimension(:), pointer :: &
         primaryProduction, &
         netSpecificAlgalGrowthRate, &
         netBrineHeight, &
         totalChlorophyll, &
         totalCarbonContentCell, &
         totalVerticalDiatomIce, &
         totalVerticalSmallPlanktonIce, &
         totalVerticalPhaeocystisIce, &
         totalVerticalNitrateIce, &
         totalVerticalPolysaccharidsIce, &
         totalVerticalLipidsIce, &
         totalVerticalDICIce, &
         totalVerticalAmmoniumIce, &
         totalVerticalSilicateIce, &
         totalVerticalDMSPpIce, &
         totalVerticalDMSPdIce, &
         totalVerticalDMSIce, &
         totalVerticalNonreactiveIce, &
         totalVerticalHumicsIce, &
         totalVerticalProteinsIce, &
         totalVerticalDissolvedIronIce, &
         totalVerticalParticulateIronIce, &
         totalVerticalDustIce, &
         totalVerticalDustSnow, &
         totalVerticalBC1Ice, &
         totalVerticalBC1Snow, &
         totalVerticalBC2Ice, &
         totalVerticalBC2Snow, &
         totalVerticalBCIce, &
         totalVerticalBCSnow, &
         totalVerticalAlgaeCarbonIce, &
         totalVerticalDOCLabileIce, &
         totalVerticalDissolvedIronSnow

    real(kind=RKIND), dimension(:,:), pointer :: &
         oceanBioFluxes, &
         atmosIceBioFluxes, &
         snowIceBioFluxes, &
         totalVerticalBiologyIce, &
         totalVerticalBiologySnow, &
         bgridPorosityIceCell, &
         bgridSalinityIceCell, &
         bgridTemperatureIceCell, &
         verticalBCTotalIceCell, &
         verticalDustTotalIceCell, &
         verticalBCTotalSnowCell, &
         verticalDustTotalSnowCell


    real(kind=RKIND), dimension(:,:,:), pointer :: &
         bioTracerShortwave

    logical, pointer :: &
         config_use_column_biogeochemistry, &
         config_use_column_shortwave, &
         config_use_column_physics, &
         config_use_vertical_tracers, &
         config_use_zaerosols

    call MPAS_pool_get_config(domain % blocklist % configs, "config_use_

     if (config_use_column_physics) then

       block => domain % blocklist
       do while (associated(block))

          ! biogeochemistry
          call MPAS_pool_get_config(block % configs, "config_use_column_
          call MPAS_pool_get_config(block % configs, "config_use_zaeroso
          call MPAS_pool_get_config(block % configs, "config_use_vertica

          if (config_use_column_biogeochemistry .or. config_use_zaerosol

             call MPAS_pool_get_subpool(block % structs, "biogeochemistr
             call MPAS_pool_get_subpool(block % structs, "diagnostics_bi
             call MPAS_pool_get_subpool(block % structs, "tracers_aggreg

             if (config_use_vertical_tracers) then
                call MPAS_pool_get_array(diagnostics_biogeochemistryPool
                call MPAS_pool_get_array(diagnostics_biogeochemistryPool
                call MPAS_pool_get_array(diagnostics_biogeochemistryPool
                call MPAS_pool_get_array(biogeochemistryPool, "netBrineH
                call MPAS_pool_get_array(biogeochemistryPool, "oceanBioF
                call MPAS_pool_get_array(biogeochemistryPool, "atmosIceB
                call MPAS_pool_get_array(biogeochemistryPool, "snowIceBi
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalCarb

                bgridSalinityIceCell          = 0.0_RKIND
                bgridPorosityIceCell          = 0.0_RKIND
                bgridTemperatureIceCell       = 0.0_RKIND
                netBrineHeight                = 0.0_RKIND
                oceanBioFluxes                = 0.0_RKIND
                atmosIceBioFluxes             = 0.0_RKIND
                snowIceBioFluxes              = 0.0_RKIND
                totalVerticalBiologyIce        = 0.0_RKIND
                totalVerticalBiologySnow       = 0.0_RKIND
                totalCarbonContentCell         = 0.0_RKIND
             end if

             if (config_use_column_biogeochemistry) then
                call MPAS_pool_get_array(biogeochemistryPool, "primaryPr
                call MPAS_pool_get_array(biogeochemistryPool, "totalChlo
                call MPAS_pool_get_array(biogeochemistryPool, "netSpecif
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert

                primaryProduction              = 0.0_RKIND
                totalChlorophyll               = 0.0_RKIND
                netSpecificAlgalGrowthRate     = 0.0_RKIND
                totalVerticalDiatomIce         = 0.0_RKIND
                totalVerticalSmallPlanktonIce  = 0.0_RKIND
                totalVerticalPhaeocystisIce    = 0.0_RKIND
                totalVerticalPolysaccharidsIce = 0.0_RKIND
                totalVerticalLipidsIce         = 0.0_RKIND
                totalVerticalDICIce            = 0.0_RKIND
                totalVerticalProteinsIce       = 0.0_RKIND
                totalVerticalNitrateIce        = 0.0_RKIND
                totalVerticalSilicateIce       = 0.0_RKIND
                totalVerticalAmmoniumIce       = 0.0_RKIND
                totalVerticalDMSIce            = 0.0_RKIND
                totalVerticalDMSPpIce          = 0.0_RKIND
                totalVerticalDMSPdIce          = 0.0_RKIND
                totalVerticalNonreactiveIce    = 0.0_RKIND
                totalVerticalHumicsIce         = 0.0_RKIND
                totalVerticalParticulateIronIce= 0.0_RKIND
                totalVerticalDissolvedIronIce  = 0.0_RKIND
                totalVerticalDissolvedIronSnow = 0.0_RKIND
                totalVerticalAlgaeCarbonIce    = 0.0_RKIND
                totalVerticalDOCLabileIce      = 0.0_RKIND
             end if

             if (config_use_zaerosols) then
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(biogeochemistryPool, "totalVert
                call MPAS_pool_get_array(tracers_aggregatePool, "vertica
                call MPAS_pool_get_array(tracers_aggregatePool, "vertica
                call MPAS_pool_get_array(tracers_aggregatePool, "vertica
                call MPAS_pool_get_array(tracers_aggregatePool, "vertica

                totalVerticalBC1Ice           = 0.0_RKIND
                totalVerticalBC2Ice           = 0.0_RKIND
                totalVerticalDustIce          = 0.0_RKIND
                totalVerticalBC1Snow          = 0.0_RKIND
                totalVerticalBC2Snow          = 0.0_RKIND
                totalVerticalBCSnow           = 0.0_RKIND
                totalVerticalBCIce            = 0.0_RKIND
                totalVerticalDustSnow         = 0.0_RKIND
                verticalBCTotalIceCell        = 0.0_RKIND
                verticalDustTotalIceCell      = 0.0_RKIND
                verticalBCTotalSnowCell       = 0.0_RKIND
                verticalDustTotalSnowCell     = 0.0_RKIND
             endif

          endif

          call MPAS_pool_get_config(block % configs, "config_use_column_

          if (config_use_column_biogeochemistry .or. config_use_column_s

             call MPAS_pool_get_subpool(block % structs, "biogeochemistr
             call MPAS_pool_get_array(biogeochemistryPool, "bioTracerSho
             bioTracerShortwave         = 0.0_RKIND

          endif

          block => block % next
       end do

    endif ! config_use_column_physics

  end subroutine seaice_icepack_reinitialize_diagnostics_bgc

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

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_ocean_carbon_flux
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 26 May 2020
!> \details Calculate the ocean carbon flux
!> by summing the appropriate biogeochemical tracer fluxes in units of m
!>
!>      ocean carbon flux = algal nitrogen group fluxes * (C to N ratios
!>                   + dissolved carbon group fluxes
!>                   + dissolved organic nitrogen * (C to N ratio)
!>                   + dissolved inorganic carbon fluxes + humic fluxes
!
!-----------------------------------------------------------------------

  subroutine seaice_ocean_carbon_flux(block,oceanCarbonFlux,oceanBioFlux

    real(kind=RKIND), dimension(:), intent(out) :: &
         oceanCarbonFlux

    real(kind=RKIND), dimension(:,:,:), intent(in) :: &
         oceanBioFluxes

    integer, intent(in) :: &
         iCell

    type(block_type), intent(in) :: &
         block

    logical, pointer :: &
         config_use_column_biogeochemistry, &
         config_use_vertical_biochemistry, &
         config_use_carbon, &
         config_use_DON, &
         config_use_humics

    integer, pointer :: &
         nAlgae, &
         nDOC, &
         nDON, &
         nDIC

    type(MPAS_pool_type), pointer :: &
         mesh, &
         biogeochemistry

    real(kind=RKIND), pointer :: &
         config_ratio_C_to_N_diatoms, &
         config_ratio_C_to_N_small_plankton, &
         config_ratio_C_to_N_phaeocystis, &
         config_ratio_C_to_N_proteins

    integer, pointer :: &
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

    real(kind=RKIND), dimension(:), allocatable :: &
         ratio_C_to_N

    real(kind=RKIND), dimension(:,:), allocatable :: &
         oceanBioFluxesAll

    integer :: &
         iBioTracers, &
         iBioData, &
         iCategory

    call MPAS_pool_get_config(block % configs, "config_use_column_biogeo
    call MPAS_pool_get_config(block % configs, "config_use_vertical_bioc
    call MPAS_pool_get_config(block % configs, "config_use_carbon", conf
    call MPAS_pool_get_config(block % configs, "config_use_DON", config_
    call MPAS_pool_get_config(block % configs, "config_use_humics",confi
    call MPAS_pool_get_config(block % configs, "config_ratio_C_to_N_diat
    call MPAS_pool_get_config(block % configs, "config_ratio_C_to_N_smal
    call MPAS_pool_get_config(block % configs, "config_ratio_C_to_N_phae
    call MPAS_pool_get_config(block % configs, "config_ratio_C_to_N_prot

    call MPAS_pool_get_dimension(block % dimensions, "nAlgae", nAlgae)
    call MPAS_pool_get_dimension(block % dimensions, "nDOC", nDOC)
    call MPAS_pool_get_dimension(block % dimensions, "nDIC", nDIC)
    call MPAS_pool_get_dimension(block % dimensions, "nDON", nDON)

    call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
    call MPAS_pool_get_subpool(block % structs, "biogeochemistry", bioge

    call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)
    call MPAS_pool_get_dimension(mesh, "nZBGCTracers", nZBGCTracers)
    call MPAS_pool_get_dimension(mesh, "maxAlgaeType", maxAlgaeType)
    call MPAS_pool_get_dimension(mesh, "maxDOCType", maxDOCType)
    call MPAS_pool_get_dimension(mesh, "maxDICType", maxDICType)
    call MPAS_pool_get_dimension(mesh, "maxDONType", maxDONType)
    call MPAS_pool_get_dimension(mesh, "maxAerosolType", maxAerosolType)
    call MPAS_pool_get_dimension(mesh, "maxIronType", maxIronType)
    call MPAS_pool_get_dimension(mesh, "maxBCType", maxBCType)
    call MPAS_pool_get_dimension(mesh, "maxDustType", maxDustType)


    allocate(oceanBioFluxesAll(nZBGCTracers,nCategories))
    allocate(ratio_C_to_N(3))

    ratio_C_to_N(1) = config_ratio_C_to_N_diatoms
    ratio_C_to_N(2) = config_ratio_C_to_N_small_plankton
    ratio_C_to_N(3) = config_ratio_C_to_N_phaeocystis

    if (config_use_column_biogeochemistry) then

       do iCategory = 1, nCategories

       oceanCarbonFlux(iCategory)   = 0.0_RKIND
       oceanBioFluxesAll(:,iCategory) = 0.0_RKIND

       do iBioTracers = 1, ciceTracerObject % nBioTracers
          iBioData = ciceTracerObject % index_LayerIndexToDataArray(iBio
          oceanBioFluxesAll(iBioData,iCategory) = oceanBioFluxes(iBioTra
       enddo
       iBioData = 0

       ! Algae
       do iBioTracers = 1, maxAlgaeType
          iBioData = iBioData+1
          oceanCarbonFlux(iCategory) = oceanCarbonFlux(iCategory) + &
             oceanBioFluxesAll(iBioData,iCategory) * ratio_C_to_N(iBioTr
       enddo

       ! Nitrate
       iBioData = iBioData+1

       ! Polysaccharids and Lipids
       do iBioTracers = 1, maxDOCType
          iBioData = iBioData+1
          oceanCarbonFlux(iCategory) = oceanCarbonFlux(iCategory) + &
             oceanBioFluxesAll(iBioData,iCategory)
       enddo

       ! DIC
       do iBioTracers = 1, maxDICType
          iBioData = iBioData+1
          oceanCarbonFlux(iCategory) = oceanCarbonFlux(iCategory) + &
             oceanBioFluxesAll(iBioData,iCategory)
       enddo

       ! + Chlorophyll (maxAlgaeType) + Ammonium (1) + Silicate (1) + DM
       ! + DMS (1) + PON (1)

       iBioData = iBioData+maxAlgaeType + 6

       ! DON
       do iBioTracers = 1, maxDONType
          iBioData = iBioData+1
          oceanCarbonFlux(iCategory) = oceanCarbonFlux(iCategory) + &
             oceanBioFluxesAll(iBioData,iCategory) * config_ratio_C_to_N
       enddo

       ! + dFe (maxIronType) + pFe (maxIronType)
       ! + Black Carbon (maxBCType) + Dust (maxDustType)

       iBioData = iBioData + 2*maxIronType + maxBCType + maxDustType

       ! Humics
       iBioData = iBioData+1
       oceanCarbonFlux(iCategory) = oceanCarbonFlux(iCategory) + &
          oceanBioFluxesAll(iBioData,iCategory)

       enddo ! nCategories
    endif

    deallocate(oceanBioFluxesAll)
    deallocate(ratio_C_to_N)

  end subroutine seaice_ocean_carbon_flux


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_ocean_carbon_flux_cell
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 26 May 2020
!> \details Calculate the ocean carbon flux
!> by summing the appropriate biogeochemical tracer fluxes in units of m
!>
!>      ocean carbon flux = algal nitrogen group fluxes * (C to N ratios
!>                   + dissolved carbon group fluxes
!>                   + dissolved organic nitrogen * (C to N ratio)
!>                   + dissolved inorganic carbon fluxes + humic fluxes
!
!-----------------------------------------------------------------------

  subroutine seaice_ocean_carbon_flux_cell(block,oceanCarbonFlux,oceanBi

    real(kind=RKIND), intent(out) :: &
         oceanCarbonFlux

    real(kind=RKIND), dimension(:), intent(in) :: &
         oceanBioFluxes

    type(block_type), intent(in) :: &
         block

    logical, pointer :: &
         config_use_column_biogeochemistry, &
         config_use_vertical_biochemistry, &
         config_use_carbon, &
         config_use_DON, &
         config_use_humics

    integer, pointer :: &
         nAlgae, &
         nDOC, &
         nDON, &
         nDIC

    type(MPAS_pool_type), pointer :: &
         mesh, &
         biogeochemistry

    real(kind=RKIND), pointer :: &
         config_ratio_C_to_N_diatoms, &
         config_ratio_C_to_N_small_plankton, &
         config_ratio_C_to_N_phaeocystis, &
         config_ratio_C_to_N_proteins

    integer, pointer :: &
         nZBGCTracers, &
         maxAlgaeType, &
         maxDOCType, &
         maxDICType, &
         maxDONType, &
         maxIronType, &
         maxBCType, &
         maxDustType, &
         maxAerosolType

    real(kind=RKIND), dimension(:), allocatable :: &
         ratio_C_to_N

    real(kind=RKIND), dimension(:), allocatable :: &
         oceanBioFluxesAll

    integer :: &
         iBioTracers, &
         iBioData

    call MPAS_pool_get_config(block % configs, "config_use_column_biogeo
    call MPAS_pool_get_config(block % configs, "config_use_vertical_bioc
    call MPAS_pool_get_config(block % configs, "config_use_carbon", conf
    call MPAS_pool_get_config(block % configs, "config_use_DON", config_
    call MPAS_pool_get_config(block % configs, "config_use_humics",confi
    call MPAS_pool_get_config(block % configs, "config_ratio_C_to_N_diat
    call MPAS_pool_get_config(block % configs, "config_ratio_C_to_N_smal
    call MPAS_pool_get_config(block % configs, "config_ratio_C_to_N_phae
    call MPAS_pool_get_config(block % configs, "config_ratio_C_to_N_prot

    call MPAS_pool_get_dimension(block % dimensions, "nAlgae", nAlgae)
    call MPAS_pool_get_dimension(block % dimensions, "nDOC", nDOC)
    call MPAS_pool_get_dimension(block % dimensions, "nDIC", nDIC)
    call MPAS_pool_get_dimension(block % dimensions, "nDON", nDON)

    call MPAS_pool_get_subpool(block % structs, "mesh", mesh)
    call MPAS_pool_get_subpool(block % structs, "biogeochemistry", bioge

    call MPAS_pool_get_dimension(mesh, "nZBGCTracers", nZBGCTracers)
    call MPAS_pool_get_dimension(mesh, "maxAlgaeType", maxAlgaeType)
    call MPAS_pool_get_dimension(mesh, "maxDOCType", maxDOCType)
    call MPAS_pool_get_dimension(mesh, "maxDICType", maxDICType)
    call MPAS_pool_get_dimension(mesh, "maxDONType", maxDONType)
    call MPAS_pool_get_dimension(mesh, "maxAerosolType", maxAerosolType)
    call MPAS_pool_get_dimension(mesh, "maxIronType", maxIronType)
    call MPAS_pool_get_dimension(mesh, "maxBCType", maxBCType)
    call MPAS_pool_get_dimension(mesh, "maxDustType", maxDustType)

    allocate(oceanBioFluxesAll(nZBGCTracers))
    allocate(ratio_C_to_N(3))

    ratio_C_to_N(1) = config_ratio_C_to_N_diatoms
    ratio_C_to_N(2) = config_ratio_C_to_N_small_plankton
    ratio_C_to_N(3) = config_ratio_C_to_N_phaeocystis

    if (config_use_column_biogeochemistry) then

       oceanCarbonFlux   = 0.0_RKIND
       oceanBioFluxesAll(:) = 0.0_RKIND

       do iBioTracers = 1, ciceTracerObject % nBioTracers
          iBioData = ciceTracerObject % index_LayerIndexToDataArray(iBio
          oceanBioFluxesAll(iBioData) = oceanBioFluxes(iBioTracers)
       enddo
       iBioData = 0

       ! Algae
       do iBioTracers = 1, maxAlgaeType
          iBioData = iBioData+1
          oceanCarbonFlux = oceanCarbonFlux + &
             oceanBioFluxesAll(iBioData) * ratio_C_to_N(iBioTracers)
       enddo

       ! Nitrate
       iBioData = iBioData+1

       ! Polysaccharids and Lipids
       do iBioTracers = 1, maxDOCType
          iBioData = iBioData+1
          oceanCarbonFlux = oceanCarbonFlux + &
             oceanBioFluxesAll(iBioData)
       enddo

       ! DIC
       do iBioTracers = 1, maxDICType
          iBioData = iBioData+1
          oceanCarbonFlux = oceanCarbonFlux + &
             oceanBioFluxesAll(iBioData)
       enddo

       ! + Chlorophyll (maxAlgaeType) + Ammonium (1) + Silicate (1) + DM
       ! + DMS (1) + PON (1)

       iBioData = iBioData+maxAlgaeType + 6

       ! DON
       do iBioTracers = 1, maxDONType
          iBioData = iBioData+1
          oceanCarbonFlux = oceanCarbonFlux + &
             oceanBioFluxesAll(iBioData) * config_ratio_C_to_N_proteins
       enddo

       ! + dFe (maxIronType) + pFe (maxIronType)
       ! + Black Carbon (maxBCType) + Dust (maxDustType)

       iBioData = iBioData + 2*maxIronType + maxBCType + maxDustType

       ! Humics
       iBioData = iBioData+1
       oceanCarbonFlux = oceanCarbonFlux + &
          oceanBioFluxesAll(iBioData)

    endif

    deallocate(oceanBioFluxesAll)
    deallocate(ratio_C_to_N)

  end subroutine seaice_ocean_carbon_flux_cell


!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_total_carbon_content_category
!
!> \brief
!> \author Nicole Jeffery, LANL
!> \date 26 May 2020
!> \details Calculate the total carbon concentration in the sea ice cate
!> by summing the appropriate biogeochemical tracers in units of mmol C
!>
!>      Total carbon = algal nitrogen groups * (C to N ratios) + dissolv
!>                   + dissolved inorganic carbon + humic material
!>                   + dissolved organic nitrogen * (C to N ratio)
!
!-----------------------------------------------------------------------

  subroutine seaice_total_carbon_content_category(block,totalCarbonConte

    use seaice_constants, only: &
         skeletalLayerThickness, &
         seaicePuny

    real(kind=RKIND), dimension(:), intent(out) :: &
         totalCarbonContentCategory

    real(kind=RKIND), dimension(:,:), intent(in) :: &
         iceAreaCategory, &
         iceVolumeCategory

    integer, intent(in) :: &
         iCell

    type(block_type), intent(in) :: &
         block

    logical, pointer :: &
         config_use_skeletal_biochemistry, &
         config_use_vertical_biochemistry, &
         config_use_vertical_tracers, &
         config_use_carbon, &
         config_use_DON, &
         config_use_humics

    integer, pointer :: &
         nCategories, &
         nBioLayersP1, &
         nBioLayers, &
         nAlgae, &
         nDOC, &
         nDIC, &
         nDON

    type(MPAS_pool_type), pointer :: &
         mesh, &
         biogeochemistry, &
         tracers

    real(kind=RKIND), dimension(:,:,:), pointer :: &
         skeletalAlgaeConc, &
         skeletalDOCConc, &
         skeletalDICConc, &
         skeletalDONConc, &
         skeletalHumicsConc, &
         verticalAlgaeConc, &
         verticalDOCConc, &
         verticalDICConc, &
         verticalDONConc, &
         verticalHumicsConc, &
         brineFraction

    real(kind=RKIND), pointer :: &
         config_ratio_C_to_N_diatoms, &
         config_ratio_C_to_N_small_plankton, &
         config_ratio_C_to_N_phaeocystis, &
         config_ratio_C_to_N_proteins

    real(kind=RKIND), dimension(:), allocatable :: &
         ratio_C_to_N, &
         verticalGridSpace

    real(kind=RKIND) :: &
         brineHeight

    integer :: &
         iBioTracers, &
         iBioCount, &
         iLayers, &
         iCategory

    call MPAS_pool_get_config(block % configs, "config_use_skeletal_bioc
    call MPAS_pool_get_config(block % configs, "config_use_vertical_bioc
    call MPAS_pool_get_config(block % configs, "config_use_vertical_trac
    call MPAS_pool_get_config(block % configs, "config_use_carbon", conf
    call MPAS_pool_get_config(block % configs, "config_use_DON", config_
    call MPAS_pool_get_config(block % configs, "config_use_humics",confi
    call MPAS_pool_get_config(block % configs, "config_ratio_C_to_N_diat
    call MPAS_pool_get_config(block % configs, "config_ratio_C_to_N_smal
    call MPAS_pool_get_config(block % configs, "config_ratio_C_to_N_phae
    call MPAS_pool_get_config(block % configs, "config_ratio_C_to_N_prot

    call MPAS_pool_get_dimension(block % dimensions, "nBioLayers", nBioL
    call MPAS_pool_get_dimension(block % dimensions, "nBioLayersP1", nBi
    call MPAS_pool_get_dimension(block % dimensions, "nAlgae", nAlgae)
    call MPAS_pool_get_dimension(block % dimensions, "nDOC", nDOC)
    call MPAS_pool_get_dimension(block % dimensions, "nDIC", nDIC)
    call MPAS_pool_get_dimension(block % dimensions, "nDON", nDON)

    call MPAS_pool_get_subpool(block % structs, "tracers", tracers)
    call MPAS_pool_get_subpool(block % structs, "biogeochemistry", bioge
    call MPAS_pool_get_subpool(block % structs, "mesh", mesh)

    call MPAS_pool_get_dimension(mesh, "nCategories", nCategories)

    call MPAS_pool_get_array(tracers, "skeletalAlgaeConc", skeletalAlgae
    call MPAS_pool_get_array(tracers, "skeletalDOCConc", skeletalDOCConc
    call MPAS_pool_get_array(tracers, "skeletalDICConc", skeletalDICConc
    call MPAS_pool_get_array(tracers, "skeletalDONConc", skeletalDONConc
    call MPAS_pool_get_array(tracers, "skeletalHumicsConc", skeletalHumi
    call MPAS_pool_get_array(tracers, "verticalAlgaeConc", verticalAlgae
    call MPAS_pool_get_array(tracers, "verticalDOCConc", verticalDOCConc
    call MPAS_pool_get_array(tracers, "verticalDICConc", verticalDICConc
    call MPAS_pool_get_array(tracers, "verticalDONConc", verticalDONConc
    call MPAS_pool_get_array(tracers, "verticalHumicsConc", verticalHumi
    call MPAS_pool_get_array(tracers, "brineFraction", brineFraction, 1)

    allocate(ratio_C_to_N(3))
    allocate(verticalGridSpace(nBioLayersP1))

    ratio_C_to_N(1) = config_ratio_C_to_N_diatoms
    ratio_C_to_N(2) = config_ratio_C_to_N_small_plankton
    ratio_C_to_N(3) = config_ratio_C_to_N_phaeocystis


    verticalGridSpace(:) = 1.0_RKIND/real(nBioLayers,kind=RKIND)
    verticalGridSpace(1) = verticalGridSpace(1)/2.0_RKIND
    verticalGridSpace(nBioLayersP1) = verticalGridSpace(1)
    totalCarbonContentCategory(:) = 0.0_RKIND


    if (config_use_skeletal_biochemistry) then

       do iCategory = 1, nCategories
       ! algal nitrogen
       do iBioTracers = 1, nAlgae
          totalCarbonContentCategory(iCategory) = totalCarbonContentCate
             skeletalLayerThickness * ratio_C_to_N(iBioTracers)
       enddo

       if (config_use_carbon) then
          ! DOC
          do iBioTracers = 1, nDOC
             totalCarbonContentCategory(iCategory) = totalCarbonContentC
                skeletalLayerThickness
          enddo

          ! DIC
          do iBioTracers = 1, nDIC
             totalCarbonContentCategory(iCategory) = totalCarbonContentC
                skeletalLayerThickness
          enddo
       endif

       if (config_use_DON) then
          ! DON
          do iBioTracers = 1, nDON
             totalCarbonContentCategory(iCategory) = totalCarbonContentC
                config_ratio_C_to_N_proteins * skeletalLayerThickness
          enddo
       endif

       ! humic material
       if (config_use_humics) &
          totalCarbonContentCategory(iCategory) = totalCarbonContentCate
             skeletalLayerThickness
        enddo
    elseif (config_use_vertical_tracers) then

       do iCategory = 1, nCategories
          brineHeight = 0.0_RKIND
          if (iceAreaCategory(iCategory,iCell) > seaicePuny) then
             brineHeight = iceVolumeCategory(iCategory,iCell)/iceAreaCat
          endif

          if (config_use_vertical_biochemistry) then
             iBioCount = 0
             ! algal nitrogen
             do iBioTracers = 1, nAlgae
                do iLayers = 1,nBioLayersP1
                   iBiocount = iBiocount + 1
                   totalCarbonContentCategory(iCategory) = totalCarbonCo
                      verticalAlgaeConc(iBioCount,iCategory,iCell) * rat
                      verticalGridSpace(iLayers) * brineHeight
                 enddo
                 iBioCount = iBioCount+2   ! snow layers
              enddo
           endif

           if (config_use_carbon) then
              iBioCount = 0
              ! DOC
              do iBioTracers = 1, nDOC
                 do iLayers = 1,nBioLayersP1
                    iBioCount = iBioCount + 1
                    totalCarbonContentCategory(iCategory) = totalCarbonC
                       verticalDOCConc(iBioCount,iCategory,iCell) * vert
                 enddo
                 iBioCount = iBioCount+2  ! snow layers
              enddo
              iBioCount = 0
              ! DIC
              do iBioTracers = 1, nDIC

                 do iLayers = 1,nBioLayersP1
                    iBioCount = iBioCount + 1
                    totalCarbonContentCategory(iCategory) = totalCarbonC
                       verticalDICConc(iBioCount,iCategory,iCell)  * ver
                 enddo
                 iBioCount = iBioCount + 2 ! snow layers
              enddo
           endif

          if (config_use_DON) then
             iBioCount = 0
             ! dissolved organic nitrogen
             do iBioTracers = 1, nDON
                do iLayers = 1,nBioLayersP1
                   iBiocount = iBiocount + 1
                   totalCarbonContentCategory(iCategory) = totalCarbonCo
                      verticalDONConc(iBioCount,iCategory,iCell) * confi
                      verticalGridSpace(iLayers) * brineHeight
                 enddo
                 iBioCount = iBioCount+2   ! snow layers
              enddo
           endif

           ! humic material
           if (config_use_humics) then
              do iLayers = 1, nBioLayersP1
                 totalCarbonContentCategory(iCategory) = totalCarbonCont
                    verticalHumicsConc(iLayers,iCategory,iCell)  * verti
              enddo
           endif
       enddo
    endif

    deallocate(ratio_C_to_N)
    deallocate(verticalGridSpace)

  end subroutine seaice_total_carbon_content_category

!-----------------------------------------------------------------------

  subroutine seaice_icepack_write_warnings(logAsErrors)

    use icepack_intfc, only: &
         icepack_warnings_clear, &
         icepack_warnings_getall

    character(len=256), dimension(:), allocatable :: & ! icepack char_le
         warnings

    logical, intent(in) :: &
         logAsErrors

    integer :: &
         iWarning

    call icepack_warnings_getall(warnings)

    if (logAsErrors) then
       do iWarning = 1, size(warnings)
          call mpas_log_write(trim(warnings(iWarning)), messageType=MPAS
       enddo                    ! iWarning
       call mpas_log_write("icepack aborted", MPAS_LOG_CRIT)
    else
       do iWarning = 1, size(warnings)
          call mpas_log_write(trim(warnings(iWarning)), messageType=MPAS
       enddo                    ! iWarning
    endif

    call icepack_warnings_clear()

  end subroutine seaice_icepack_write_warnings

  !---------------------------------------------------------------------

end module seaice_icepack
