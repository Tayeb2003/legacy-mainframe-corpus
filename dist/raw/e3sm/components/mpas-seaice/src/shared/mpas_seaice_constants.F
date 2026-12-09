!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_constants
!
!> \brief
!> \author Adrian K. Turner and Elizabeth Hunke, LANL
!> \date 2013-2014, 2023
!> \details
!
!-----------------------------------------------------------------------

module seaice_constants

  use mpas_derived_types
#ifdef CCSMCOUPLED
  use shr_const_mod
#endif

  private
  save

#ifdef CCSMCOUPLED
      real (kind=RKIND), parameter, public :: &
  ! fundamental constants
       pi                              = SHR_CONST_PI     ,&! pi
       seaiceSecondsPerDay             = SHR_CONST_CDAY     ! seconds in

      real (kind=RKIND), public :: &
       seaiceGravity                   = SHR_CONST_G      ,&! gravitatio

  ! physical constants
       seaiceDensityIce                = SHR_CONST_RHOICE ,&! density of
       seaiceDensitySeaWater           = SHR_CONST_RHOSW  ,&! density of
       seaiceDensityFreshwater         = SHR_CONST_RHOFW  ,&! density of

  ! thermodynamic constants
       seaiceStefanBoltzmann           = SHR_CONST_STEBOL ,&!  W/m^2/K^4
       seaiceIceSnowEmissivity         = 1.0_RKIND        ,&! emissivity
       seaiceFreshWaterFreezingPoint   = SHR_CONST_TKFRZ  ,&! freezing t
       seaiceFreshIceSpecificHeat      = SHR_CONST_CPICE  ,&! specific h
       seaiceAirSpecificHeat           = SHR_CONST_CPDAIR ,&! specific h
       seaiceWaterVaporSpecificHeat    = SHR_CONST_CPWV   ,&! specific h
       seaiceZvir                      = SHR_CONST_ZVIR   ,&! rh2o/rair 
       seaiceLatentHeatSublimation     = SHR_CONST_LATSUB ,&! latent hea
       seaiceIceSurfaceMeltingTemperature= SHR_CONST_TKFRZ-SHR_CONST_TKF
       seaiceSnowSurfaceMeltingTemperature= SHR_CONST_TKFRZ-SHR_CONST_TK
       seaiceVonKarmanConstant         = SHR_CONST_KARMAN ,&! von Karman
       seaiceSeaWaterSpecificHeat      = SHR_CONST_CPSW   ,&! specific h
                                                            ! freshwater
       seaiceLatentHeatVaporization    = SHR_CONST_LATVAP ,&! latent hea
       seaiceLatentHeatMelting         = SHR_CONST_LATICE ,&! latent hea
       seaiceReferenceSalinity         = SHR_CONST_ICE_REF_SAL,&! ice re
       seaiceSnowPatchiness            = 0.005_RKIND      ,&! parameter 

       gramsIronPerMolIron             = SHR_CONST_MWFE     ! molecular 
!         R_gC2molC = SHR_CONST_MWC    ,&! molar mass of carbon

#else
      real (kind=RKIND), parameter, public :: &
  ! fundamental constants
       pi                              = 3.14159265358979323846_RKIND, &
       seaiceSecondsPerDay             = 24.0_RKIND * 3600.0_RKIND
 
      real (kind=RKIND), public :: &
       seaiceGravity                   = 9.80616_RKIND ,&! gravitational

  ! physical constants
       seaiceDensityIce                = 917.0_RKIND   ,&! density of ic
       seaiceDensitySeaWater           = 1026.0_RKIND  ,&! density of se
       seaiceDensityFreshwater         = 1000.0_RKIND  ,&! density of fr

  ! thermodynamic constants
       seaiceStefanBoltzmann           = 5.670374419e-8_RKIND,&! W/m^2/K
       seaiceIceSnowEmissivity         = 0.95_RKIND    ,&! emissivity of
       seaiceFreshWaterFreezingPoint   = 273.15_RKIND  ,&! freezing temp
       seaiceFreshIceSpecificHeat      = 2106._RKIND   ,&! specific heat
       seaiceAirSpecificHeat           = 1005.0_RKIND  ,&! specific heat
       seaiceWaterVaporSpecificHeat    = 1.81e3_RKIND  ,&! specific heat
       seaiceZvir                      = 0.606_RKIND   ,&! rh2o/rair - 1
       seaiceLatentHeatSublimation     = 2.835e6_RKIND ,&! latent heat, 
       seaiceIceSurfaceMeltingTemperature  = 0.0_RKIND ,&! melting tempe
       seaiceSnowSurfaceMeltingTemperature = 0.0_RKIND ,&! melting tempe
       seaiceVonKarmanConstant         = 0.4_RKIND     ,&! von Karman co
       seaiceSeaWaterSpecificHeat      = 4218._RKIND   ,&! specific heat
                                                         ! freshwater va
       seaiceLatentHeatVaporization    = 2.501e6_RKIND ,&! latent heat, 
!       seaiceLatentHeatMelting         = seaiceLatentHeatSublimation & 
!                                       - seaiceLatentHeatVaporization, 
       seaiceLatentHeatMelting         = 3.34e5_RKIND  ,&! latent heat o
       seaiceReferenceSalinity         = 4._RKIND      ,&! ice reference
       seaiceSnowPatchiness            = 0.02_RKIND    ,&! parameter for

       gramsIronPerMolIron             = 55.845_RKIND    ! molecular wei
!         R_gC2molC = 12.0107_RKIND, & ! molar mass of carbon
#endif

  ! fundamental constants
  real (kind=RKIND), parameter, public :: &
       pii                                = pi, &    ! replace pii with 
       seaiceDegreesToRadians             = pi / 180.0_RKIND, &
       seaiceRadiansToDegrees             = 180.0_RKIND / pi, &
       seaiceSecondsPerYear               = 24.0_RKIND * 3600.0_RKIND * 
       seaiceDaysPerSecond                = 1.0_RKIND/seaiceSecondsPerDa

  real (kind=RKIND), public :: &
       seaicePi                           = pi ! pi

  character (len=*), public, parameter :: &
       coupleAlarmID                      = 'coupling'

  real(kind=RKIND), public :: &
       seaicePuny                         = 1.0e-11_RKIND   ! a small va

  ! physical constants
  real (kind=RKIND), parameter, public :: &
       omega                              = 7.29212e-5_RKIND ! angular r

  real(kind=RKIND), public :: &
       seaiceDensitySnow                  = 330.0_RKIND     ! density of

  ! thermodynamic constants
  real(kind=RKIND), public :: &
       seaiceStabilityReferenceHeight     = 10._RKIND   , & ! reference 
       seaiceSnowSurfaceScatteringLayer   = 0.040_RKIND , & ! snow surfa
       seaiceMeltingTemperatureDepression = 0.054_RKIND , & ! melting te
       seaiceOceanAlbedo                  = 0.06_RKIND  , & ! ocean albe
       seaiceIceSurfaceRoughness          = 0.0005_RKIND, & ! ice surfac
       seaiceMaximumSalinity              = 3.2_RKIND   , & ! max salini
                                                            ! for mushy 
       seaiceFrazilSalinityReduction      = 3.0_RKIND   , & ! bulk salin
       seaiceFrazilIcePorosity            = 0.75_RKIND  , & ! initial li
       seaiceFrazilMinimumThickness       = 0.05_RKIND      ! min thickn

  ! dynamics constants
  real(kind=RKIND), public :: &
       seaiceIceStrengthConstantHiblerP   = 2.75e4_RKIND , &! P* constan
       seaiceIceStrengthConstantHiblerC   = 20._RKIND       ! C* constan

  ! minimum sea ice area
  real(kind=RKIND), public :: &
       iceAreaMinimum, &
       iceThicknessMinimum, &
       snowThicknessMinimum

  real(kind=RKIND), public :: &
       seaiceBigNumber                   = 1.0e+30_RKIND, & ! a large nu
       seaiceSnowMinimumDensity          = 100.0_RKIND  , & ! minimum sn
       seaiceBrineDynamicViscosity       = 1.79e-3_RKIND, & ! dynamic vi
       seaiceFreezingTemperatureConstant = -1.8_RKIND   , & ! freezing t
                                                            ! as Tsfcn f
                                                            ! tfrz_optio
       seaiceExtinctionCoef              = 1.4_RKIND    , & ! vis extnct
       seaiceFreshIceConductivity        = 2.03_RKIND   , & ! thermal co
                                                            ! (kice) is 
       seaiceSnowMinimumThickness        = 1.e-4_RKIND  , & ! min snow t
       ! weights for albedos for history and diagnostics
       ! 4 Jan 2007 BPB  Following are appropriate for complete cloud
       ! in a summer polar atmosphere with 1.5m bare sea ice surface:
       ! .636/.364 vis/nir with only 0.5% direct for each band.
       seaiceAlbedoWtVisibleDirect       = 0.00318_RKIND, & ! visible, d
       seaiceAlbedoWtNearIRDirect        = 0.00182_RKIND, & ! near IR, d
       seaiceAlbedoWtVisibleDiffuse      = 0.63282_RKIND, & ! visible, d
       seaiceAlbedoWtNearIRDiffuse       = 0.36218_RKIND, & ! near IR, d
       ! constants for saturation humidity over ice and ocean
       seaiceQsatQiceConstant            = 11637800._RKIND   ,&
       seaiceQsatTiceConstant            = 5897.8_RKIND      ,&
       seaiceQsatQocnConstant            = 627572.4_RKIND    ,&
       seaiceQsatTocnConstant            = 5107.4_RKIND

! Are these needed for standalone runs?
!      ! orbital parameters
!      integer, public :: iyear_AD  ! Year to calculate orbit for
!      real(kind=RKIND),public :: eccen  ! Earth's orbital eccentricity
!      real(kind=RKIND),public :: obliqr ! Earth's obliquity in radians
!      real(kind=RKIND),public :: lambm0 ! Mean longitude of perihelion 
!                                           ! vernal equinox (radians)
!      real(kind=RKIND),public :: mvelpp ! Earth's moving vernal equinox
!                                           ! of perihelion + pi (radian
!      real(kind=RKIND),public :: obliq  ! obliquity in degrees
!      real(kind=RKIND),public :: mvelp  ! moving vernal equinox long
!      real(kind=RKIND),public :: decln  ! solar declination angle in ra
!      real(kind=RKIND),public :: eccf   ! earth orbit eccentricity fact
!      logical,public :: log_print ! Flags print of status/error

  ! biogeochemistry constants
  real(kind=RKIND), public :: &
       skeletalLayerThickness             = 0.03_RKIND    , & ! (m) skel
       gramsCarbonPerMolCarbon            = 12.0107_RKIND , & ! g carbon
       microgramsPerKilograms             = 1.0e9_RKIND       ! kg to ug

  ! ocean biogeochemistry ISPOL values
  real(kind=RKIND), parameter, public :: &
       oceanAmmoniumISPOL        = 1.0_RKIND   , & ! mmol N m-3
       oceanDMSISPOL             = 0.1_RKIND   , & ! mmol S m-3
       oceanDMSPISPOL            = 0.1_RKIND   , & ! mmol S m-3
       oceanDiatomsISPOL         = 1.0_RKIND   , & ! mmol N m-3
       oceanSmallAlgaeISPOL      = 0.0057_RKIND, & ! mmol N m-3
       oceanPhaeocystisISPOL     = 0.0027_RKIND, & ! mmol N m-3
       oceanPolysaccharidsISPOL  = 16.2_RKIND  , & ! mmol C m-3
       oceanLipidsISPOL          = 9.0_RKIND   , & ! mmol C m-3
       oceanProteinsCarbonISPOL  = 9.0_RKIND   , & ! mmol C m-3
       oceanDICISPOL             = 1.0_RKIND   , & ! mmol C m-3
       oceanProteinsISPOL        = 12.9_RKIND  , & ! mmol N m-3
       oceanDissolvedIronISPOL   = 0.4_RKIND   , & ! mmol Fe m-3
       oceanParticulateIronISPOL = 2.0_RKIND   , & ! mmol Fe m-3
       oceanHumicsISPOL          = 1.0_RKIND       ! mmol C m-3

end module seaice_constants
