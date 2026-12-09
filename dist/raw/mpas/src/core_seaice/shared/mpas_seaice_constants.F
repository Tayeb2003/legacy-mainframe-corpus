!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  seaice_constants
!
!> \brief
!> \author Adrian K. Turner, LANL
!> \date 2013-2014
!> \details
!>
!
!-----------------------------------------------------------------------

module seaice_constants

  use mpas_derived_types

  use ice_constants_colpkg, only: &
       gravit, &
       rhoi, &
       rhos, &
       rhow, &
       puny, &
       stefan_boltzmann, &
       emissivity, &
       Tffresh, &
       cp_air, &
       Lsub, &
       Lfresh, &
       Pstar, &
       Cstar, &
       dragio, &
       albocn, &
       rhofresh, &
       vonkar, &
       iceruf, &
       zref

  private
  save

  ! fundamental constants
  real (kind=RKIND), parameter, public :: &
       pii = 3.141592653589793_RKIND, &
       seaiceDegreesToRadians = pii / 180.0_RKIND, &
       seaiceRadiansToDegrees = 180.0_RKIND / pii, &
       seaiceSecondsPerYear = 24.0_RKIND * 3600.0_RKIND * 365.0_RKIND, &
       seaiceSecondsPerDay  = 24.0_RKIND * 3600.0_RKIND, &
       seaiceDaysPerSecond = 1.0_RKIND/seaiceSecondsPerDay

  ! Earth constants
  real (kind=RKIND), parameter, public :: &
       seaiceGravity = gravit, &    ! gravitational acceleration (m/s^2)
       earthRadius = 6371229.0_RKIND, & ! radius of Earth in [m]
       omega       = 7.29212e-5_RKIND   ! angular rotation rate of the E

  character (len=*), public, parameter :: &
       coupleAlarmID = 'coupling'

  real(kind=RKIND), parameter, public :: &
       seaicePuny = puny

  ! physical constants
  real(kind=RKIND), parameter, public :: &
       seaiceDensityIce        = rhoi, & ! density of ice (kg/m^3)
       seaiceDensitySnow       = rhos, & ! density of snow (kg/m^3)
       seaiceDensitySeaWater   = rhow, & ! density of seawater (kg/m^3)
       seaiceDensityFreshwater = rhofresh ! density of freshwater (kg/m^

  ! thermodynamic constants
  real(kind=RKIND), parameter, public :: &
       seaiceStefanBoltzmann          = stefan_boltzmann, & ! J m-2 K-4 
       seaiceIceSnowEmissivity        = emissivity, &       ! emissivity
       seaiceFreshWaterFreezingPoint  = Tffresh, &          ! freezing t
       seaiceAirSpecificHeat          = cp_air, &           ! specific h
       seaiceLatentHeatSublimation    = Lsub, &             ! latent hea
       seaiceLatentHeatMelting        = Lfresh, &           ! latent hea
       seaiceOceanAlbedo              = albocn, &           ! Ocean albe
       seaiceVonKarmanConstant        = vonkar, &           ! Von Karman
       seaiceIceSurfaceRoughness      = iceruf, &           ! ice surfac
       seaiceStabilityReferenceHeight = zref ! stability reference heigh

  ! dynamics constants
  real(kind=RKIND), parameter, public :: &
       seaiceIceStrengthConstantHiblerP = Pstar, & ! P* constant in Hibl
       seaiceIceStrengthConstantHiblerC = Cstar, & ! C* constant in Hibl
       seaiceIceOceanDragCoefficient    = dragio   ! ice ocean drag coef

  ! minimum sea ice area
  real(kind=RKIND), parameter, public :: &
       iceAreaMinimum       = seaicePuny, &
       iceThicknessMinimum  = seaicePuny, &
       snowThicknessMinimum = seaicePuny


end module seaice_constants
