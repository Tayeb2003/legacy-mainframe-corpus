MODULE module_sf_urban
#if defined(mpas)
use mpas_atmphys_utilities, only: physics_message,physics_error_fatal
#define FATAL_ERROR(M) call physics_error_fatal( M )
#define WRITE_MESSAGE(M) call physics_message( M )
#else
use module_wrf_error
#define FATAL_ERROR(M) call wrf_error_fatal( M )
#define WRITE_MESSAGE(M) call wrf_message( M )
#endif
use module_model_constants, only :  piconst
!=======================================================================
!     Single-Layer Urban Canopy Model for WRF Noah-LSM
!     Original Version: 2002/11/06 by Hiroyuki Kusaka
!     Last Update:      2006/08/24 by Fei Chen and Mukul Tewari (NCAR/RA
!=======================================================================

   CHARACTER(LEN=4)                :: LU_DATA_TYPE

   INTEGER                         :: ICATE

   REAL, ALLOCATABLE, DIMENSION(:) :: ZR_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: Z0C_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: Z0HC_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: ZDC_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: SVF_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: R_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: RW_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: HGT_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: AH_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: ALH_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: BETR_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: BETB_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: BETG_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: FRC_URB_TBL

   REAL, ALLOCATABLE, DIMENSION(:) :: COP_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: BLDAC_FRC_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: COOLED_FRC_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: PWIN_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: BETA_TBL
   INTEGER, ALLOCATABLE, DIMENSION(:) :: SW_COND_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: TIME_ON_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: TIME_OFF_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: TARGTEMP_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: GAPTEMP_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: TARGHUM_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: GAPHUM_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: PERFLO_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: PV_FRAC_ROOF_TBL !GRZ
   REAL, ALLOCATABLE, DIMENSION(:) :: GR_FRAC_ROOF_TBL !GRZ
   INTEGER :: GR_FLAG_TBL !GRZ
   INTEGER :: GR_TYPE_TBL !GRZ
   REAL, DIMENSION(1:24)           :: IRHO_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: HSESF_TBL

   REAL, ALLOCATABLE, DIMENSION(:) :: CAPR_TBL, CAPB_TBL, CAPG_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: AKSR_TBL, AKSB_TBL, AKSG_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: ALBR_TBL, ALBB_TBL, ALBG_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: EPSR_TBL, EPSB_TBL, EPSG_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: Z0R_TBL,  Z0B_TBL,  Z0G_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: SIGMA_ZED_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: Z0HB_TBL, Z0HG_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: TRLEND_TBL, TBLEND_TBL, TGLEND_TBL
   REAL, ALLOCATABLE, DIMENSION(:) :: AKANDA_URBAN_TBL
                  
!for BEP

   ! MAXDIRS :: The maximum number of street directions we're allowed to
   INTEGER, PARAMETER :: MAXDIRS = 3
   ! MAXHGTS :: The maximum number of building height bins we're allowed
   INTEGER, PARAMETER :: MAXHGTS = 50

   INTEGER, ALLOCATABLE, DIMENSION(:)   :: NUMDIR_TBL
   REAL,    ALLOCATABLE, DIMENSION(:,:) :: STREET_DIRECTION_TBL
   REAL,    ALLOCATABLE, DIMENSION(:,:) :: STREET_WIDTH_TBL
   REAL,    ALLOCATABLE, DIMENSION(:,:) :: BUILDING_WIDTH_TBL
   INTEGER, ALLOCATABLE, DIMENSION(:)   :: NUMHGT_TBL
   REAL,    ALLOCATABLE, DIMENSION(:,:) :: HEIGHT_BIN_TBL
   REAL,    ALLOCATABLE, DIMENSION(:,:) :: HPERCENT_BIN_TBL
!end BEP
   INTEGER                         :: BOUNDR_DATA,BOUNDB_DATA,BOUNDG_DAT
   INTEGER                         :: CH_SCHEME_DATA, TS_SCHEME_DATA
   INTEGER                         :: ahoption        ! Miao, 2007/01/17
   REAL, DIMENSION(1:24)           :: ahdiuprf        ! ah diurnal profi
   REAL, DIMENSION(1:24)           :: hsequip_tbl

!===Yang, 2014/10/08, urban hydrological processes for single layer UCM=
   INTEGER                         :: IMP_SCHEME, IRI_SCHEME
   INTEGER                         :: alhoption       ! anthropogenic la
   INTEGER                         :: groption        ! anthropogenic la
   LOGICAL                         :: distributed_aerodynamics_option
   REAL                            :: fgr             ! green roof fract
   REAL                            :: oasis           ! urban oasis para
   REAL, DIMENSION(1:4)            :: DZGR            ! Layer depth of g
   REAL, DIMENSION(1:4)            :: alhseason       ! seasonal variati
   REAL, DIMENSION(1:48)           :: alhdiuprf       ! alh diurnal prof
   REAL, DIMENSION(1:3)            :: porimp          ! porosity of pave
   REAL, DIMENSION(1:3)            :: dengimp         ! maximum water-ho

!===end hydrological processes===

!

!===Huang and Wang, 2025/12/28, urban nature-based solutions for single 
   INTEGER                         :: TREEOPTION      ! Urban Tree&Veget
   INTEGER                         :: TTscheme        ! Tree temperature
   REAL, ALLOCATABLE, DIMENSION(:) :: FVG_TBL         ! vegetated ground
   REAL, ALLOCATABLE, DIMENSION(:) :: RTREE_TBL       ! Tree crown radiu
   REAL, ALLOCATABLE, DIMENSION(:) :: RTREE_M_TBL     ! Tree crown radiu
   REAL, ALLOCATABLE, DIMENSION(:) :: RW_M_TBL        ! Road width in me
   REAL, ALLOCATABLE, DIMENSION(:) :: HTREE_TBL       ! Tree crown cente
   REAL, ALLOCATABLE, DIMENSION(:) :: DTREE_TBL       ! Tree crown cente
   REAL, ALLOCATABLE, DIMENSION(:) :: LAI_TREE_TBL    ! Tree leaf area i
   REAL, ALLOCATABLE, DIMENSION(:) :: LAI_VEG_TBL     ! Vegetated ground
   REAL, ALLOCATABLE, DIMENSION(:) :: Z0VG_TBL        ! Roughness length
   REAL, ALLOCATABLE, DIMENSION(:) :: Z0HVG_TBL       ! Roughness length
   REAL, ALLOCATABLE, DIMENSION(:) :: CAPVG_TBL       ! Heat capacity of
   REAL, ALLOCATABLE, DIMENSION(:) :: EPSVG_TBL       ! Emissivity of ve
   REAL, ALLOCATABLE, DIMENSION(:) :: EPST_TBL        ! Emissivity of tr
   REAL, ALLOCATABLE, DIMENSION(:) :: ALBVG_TBL       ! Emissivity of ve
   REAL, ALLOCATABLE, DIMENSION(:) :: ALBT_TBL        ! Emissivity of tr
!===end urban nature-based solutions processes===

   CHARACTER (LEN=256) , PRIVATE   :: mesg

   CONTAINS

!=======================================================================
!
! Author:
!      Hiroyuki KUSAKA, PhD
!      University of Tsukuba, JAPAN
!      (CRIEPI, NCAR/MMM visiting scientist, 2002-2004)
!      kusaka@ccs.tsukuba.ac.jp
!
! Co-Researchers:
!     Fei CHEN, PhD
!      NCAR/RAP feichen@ucar.edu
!     Mukul TEWARI, PhD
!      NCAR/RAP mukul@ucar.edu
!
! Purpose:
!     Calculate surface temperature, fluxes, canopy air temperature, and
!
! Subroutines:
!     module_sf_urban
!       |- urban
!            |- read_param
!            |- mos or jurges
!            |- multi_layer or force_restore
!       |- urban_param_init <-- URBPARM.TBL
!       |- urban_var_init
!
! Input Data from WRF [MKS unit]:
!
!     UTYPE  [-]     : Urban type. 1=low-intensity residential; 2=High-i
!                    : 3= Commercial/Industrial
!     TA     [K]     : Potential temperature at 1st wrf level (absolute 
!     QA     [kg/kg] : Mixing ratio at 1st atmospheric level
!     UA     [m/s]   : Wind speed at 1st atmospheric level
!     SSG    [W/m/m] : Short wave downward radiation at a flat surface
!                      Note this is the total of direct and diffusive so
!                      downward radiation. If without two components, th
!                      single solar downward can be used instead.
!                      SSG = SSGD + SSGQ
!     LSOLAR [-]     : Indicating the input type of solar downward radia
!                      True: both direct and diffusive solar radiation 
!                      are available
!                      False: only total downward ridiation is available
!     SSGD   [W/m/m] : Direct solar radiation at a flat surface
!                      if SSGD is not available, one can assume a ratio 
!                      (e.g., 0.7), so that SSGD = SRATIO*SSG 
!     SSGQ   [W/m/m] : Diffuse solar radiation at a flat surface
!                      If SSGQ is not available, SSGQ = SSG - SSGD
!     LLG    [W/m/m] : Long wave downward radiation at a flat surface 
!     RAIN   [mm/h]  : Precipitation
!     RHOO   [kg/m/m/m] : Air density
!     ZA     [m]     : First atmospheric level
!                      as a lowest boundary condition
!     DECLIN [rad]   : solar declination
!     COSZ           : = sin(fai)*sin(del)+cos(fai)*cos(del)*cos(omg)
!     OMG    [rad]   : solar hour angle
!     XLAT   [deg]   : latitude
!     DELT   [sec]   : Time step
!     ZNT    [m]     : Roughness length
!
! Output Data to WRF [MKS unit]:
!
!     TS  [K]            : Surface potential temperature (absolute temp)
!     QS  [-]            : Surface humidity
!
!     SH  [W/m/m/]       : Sensible heat flux, = FLXTH*RHOO*CPP
!     LH  [W/m/m]        : Latent heat flux, = FLXHUM*RHOO*ELL
!     LH_INEMATIC [kg/m/m/sec]: Moisture Kinematic flux, = FLXHUM*RHOO
!     SW  [W/m/m]        : Upward shortwave radiation flux, 
!                          = SSG-SNET*697.7*60. (697.7*60.=100.*100.*4.1
!     ALB [-]            : Time-varying albedo
!     LW  [W/m/m]        : Upward longwave radiation flux, 
!                          = LNET*697.7*60.-LLG
!     G   [W/m/m]        : Heat Flux into the Ground
!     RN  [W/m/m]        : Net radiation
!
!     PSIM  [-]          : Diagnostic similarity stability function for 
!     PSIH  [-]          : Diagnostic similarity stability function for 
!
!     TC  [K]            : Diagnostic canopy air temperature
!     QC  [-]            : Diagnostic canopy humidity
!
!     TH2 [K]            : Diagnostic potential temperature at 2 m
!     Q2  [-]            : Diagnostic humidity at 2 m
!     U10 [m/s]          : Diagnostic u wind component at 10 m
!     V10 [m/s]          : Diagnostic v wind component at 10 m
!
!     CHS, CHS2 [m/s]    : CH*U at ZA, CH*U at 2 m (not used)
!
! Important parameters:
!
! Morphology of the urban canyon:
! These parameters assigned in the URBPARM.TBL
!
!    ZR  [m]             : roof level (building height)
!    SIGMA_ZED [m]       : Standard Deviation of roof height
!    ROOF_WIDTH [m]      : roof (i.e., building) width
!    ROAD_WIDTH [m]      : road width
!
! Parameters derived from the morphological terms above.
! These parameters are computed in the code.
!
!    HGT [-]             : normalized building height
!    SVF [-]             : sky view factor
!    R   [-]             : Normalized roof width (a.k.a. "building cover
!    RW  [-]             : = 1 - R
!    Z0C [m]             : Roughness length above canyon for momentum (1
!    Z0HC [m]            : Roughness length above canyon for heat (1/10 
!    ZDC [m]             : Zero plane displacement height (1/5 of ZR)
!
! Following parameter are assigned in run/URBPARM.TBL
!
!  AH  [ W m{-2} ]        : anthropogenic heat  ( W m{-2} in the table, 
!  ALH [ W m{-2} ]        : anthropogenic latent heat  ( W m{-2} in the 
!  CAPR[ J m{-3} K{-1} ]  : heat capacity of roof ( units converted in c
!  CAPB[ J m{-3} K{-1} ]  : heat capacity of building wall ( units conve
!  CAPG[ J m{-3} K{-1} ]  : heat capacity of road ( units converted in c
!  AKSR [ J m{-1} s{-1} K{-1} ] : thermal conductivity of roof ( units c
!  AKSB [ J m{-1} s{-1} K{-1} ] : thermal conductivity of building wall 
!  AKSG [ J m{-1} s{-1} K{-1} ] : thermal conductivity of road ( units c
!  ALBR [-]               : surface albedo of roof
!  ALBB [-]               : surface albedo of building wall
!  ALBG [-]               : surface albedo of road
!  EPSR [-]               : surface emissivity of roof
!  EPSB [-]               : surface emissivity of building wall
!  EPSG [-]               : surface emissivity of road
!  Z0B [m]                : roughness length for momentum of building wa
!  Z0G [m]                : roughness length for momentum of road (only 
!  Z0HB [m]               : roughness length for heat of building wall (
!  Z0HG [m]               : roughness length for heat of road
!  num_roof_layers        : number of layers within roof
!  num_wall_layers        : number of layers within building walls
!  num_road_layers        : number of layers within below road surface
!   NOTE: for now, these layers are defined as same as the number of soi
!  DZR [cm]               : thickness of each roof layer
!  DZB [cm]               : thickness of each building wall layer
!  DZG [cm]               : thickness of each ground layer
!  BOUNDR [integer 1 or 2] : Boundary Condition for Roof Layer Temp [1: 
!  BOUNDB [integer 1 or 2] : Boundary Condition for Building Wall Layer 
!  BOUNDG [integer 1 or 2] : Boundary Condition for Road Layer Temp [1: 
!  TRLEND [K]             : lower boundary condition of roof temperature
!  TBLEND [K]             : lower boundary condition of building tempera
!  TGLEND [K]             : lower boundary condition of ground temperatu
!  CH_SCHEME [integer 1 or 2] : Sfc exchange scheme used for building wa
!                         [1: M-O Similarity Theory,  2: Empirical Form 
!  TS_SCHEME [integer 1 or 2] : Scheme for computing surface temperature
!                         [1: 4-layer model,  2: Force-Restore method]
!  IMP_SCHEME[integer 1 or 2] : Evaporation scheme for impervious surfac
!                         [1: Hypothesized evaporation during large rain
!                         [2: Water-holding scheme over impervious surfa
!  IRI_SCHEME[integer 0 or 1] : Scheme for urban irrigation
!                         [0: No irrigation,  1: Summertime (May-Sep) ir
!for BEP
!  numdir [ - ]             : Number of street directions defined for a 
!  street_direction [ deg ] : Direction of streets for a particular urba
!  street_width [ m ]       : Width of street for a particular urban cat
!  building_width [ m ]     : Width of buildings for a particular urban 
!  numhgt [ - ]             : Number of building height levels defined f
!  height_bin [ m ]         : Building height bins defined for a particu
!  hpercent_bin [ % ]       : Percentage of a particular urban category 
!end BEP
! Moved from URBPARM.TBL
!
!  BETR [-]            : minimum moisture availability of roof
!  BETB [-]            : minimum moisture availability of building wall
!  BETG [-]            : minimum moisture availability of road
!  Z0R [m]                : roughness length for momentum of roof
!  Z0HB [m]               : roughness length for heat of building wall (
!  Z0HG [m]               : roughness length for heat of road
!  num_roof_layers        : number of layers within roof
!  num_wall_layers        : number of layers within building walls
!  num_road_layers        : number of layers within below road surface
!   NOTE: for now, these layers are defined as same as the number of soi
!
! References:
!     Kusaka and Kimura (2004) J.Appl.Meteor., vol.43, p1899-1910
!     Kusaka and Kimura (2004) J.Meteor.Soc.Japan, vol.82, p45-65
!     Kusaka et al. (2001) Bound.-Layer Meteor., vol.101, p329-358
!
! History:
!     2025/11,         modified by Yuqi Huang, Chenghao Wang (Univ. Okla
!     2024/08,         modified by Yuqi Huang, Chenghao Wang (Univ. Okla
!     2014/10,         modified by Jiachuan Yang (ASU)
!     2006/06          modified by H. Kusaka (Univ. Tsukuba), M. Tewari 
!     2005/10/26,      modified by Fei Chen, Mukul Tewari
!     2003/07/21 WRF , modified  by H. Kusaka of CRIEPI (NCAR/MMM)
!     2001/08/26 PhD , modified  by H. Kusaka of CRIEPI (Univ.Tsukuba)
!     1999/08/25 LCM , developed by H. Kusaka of CRIEPI (Univ.Tsukuba)
!
!=======================================================================
!
!  subroutine urban:
!
!=======================================================================

   SUBROUTINE urban(LSOLAR,                                           & 
                    num_roof_layers,num_wall_layers,num_road_layers,  & 
                    DZR,DZB,DZG,                                      & 
                    UTYPE,TA,QA,UA,U1,V1,SSG,SSGD,SSGQ,LLG,RAIN,RHOO, & 
                    ZA,DECLIN,COSZ,OMG,XLAT,DELT,ZNT,                 & 
                    CHS, CHS2,                                        & 
                    TR, TB, TG, TC, QC, UC,                           & 
                    TRL,TBL,TGL,                                      & 
                    XXXR, XXXB, XXXG, XXXC,                           & 
                    TS,QS,SH,LH,LH_KINEMATIC,                         & 
                    SW,ALB,LW,G,RN,PSIM,PSIH,                         & 
                    GZ1OZ0,                                           & 
                    CMR_URB,CHR_URB,CMC_URB,CHC_URB,                  & 
                    U10,V10,TH2,Q2,UST,mh_urb,stdh_urb,lf_urb,        & 
                    lp_urb,hgt_urb,frc_urb,lb_urb,zo_check,           & 
                    CMCR,TGR,TGRL,SMR,CMGR_URB,CHGR_URB,jmonth,       & 
                    DRELR,DRELB,DRELG,FLXHUMR,FLXHUMB,FLXHUMG,        &
	                 TVG,TT,XXXVG,TVGL,SMG,CMCG,FLXHUMVG,FLXHUMT,      & ! 
                    lf_urb_s, z0_urb, vegfrac_in                      & 
                    )
   IMPLICIT NONE

   REAL, PARAMETER    :: CP=0.24          ! heat capacity of dry air  [c
   REAL, PARAMETER    :: EL=583.          ! latent heat of vaporization 
   REAL, PARAMETER    :: SIG=8.17E-11     ! stefun bolzman constant   [c
   REAL, PARAMETER    :: SIG_SI=5.67E-8   !                           [M
   REAL, PARAMETER    :: AK=0.4           ! kalman const.               
   REAL, PARAMETER    :: PI=3.14159       ! pi                          
   REAL, PARAMETER    :: TETENA=7.5       ! const. of Tetens Equation   
   REAL, PARAMETER    :: TETENB=237.3     ! const. of Tetens Equation   
   REAL, PARAMETER    :: SRATIO=0.75      ! ratio between direct/total s

   REAL, PARAMETER    :: ELL=2.442E+06    ! latent heat of vaporization 
   REAL, PARAMETER    :: XKA=2.4E-5

! -----------------------------------  Newly Define Urban Vegetation (Nb
   !--------------------------------------------------------------------
   ! H: Historical (state) variables of Urban : LSM <--> Urban
   !--------------------------------------------------------------------
   ! added by Chenghao Wang
   REAL, INTENT(INOUT):: TVG           ! Vegetated Ground Temperature (A
   REAL, INTENT(INOUT):: TT            ! Tree Temperature (At Previous T
   REAL, INTENT(INOUT):: XXXVG         ! Monin-Obkhov length for Vegetat
   REAL, DIMENSION(1:num_road_layers), INTENT(INOUT):: TVGL          ! V
   REAL, DIMENSION(1:num_road_layers), INTENT(INOUT) :: SMG          ! S
   REAL, INTENT(INOUT):: CMCG          ! Canopy Intercepted Water on Veg
   REAL, INTENT(INOUT):: FLXHUMVG, FLXHUMT  ! Evaporation Over Vegetated
   !--------------------------------------------------------------------
   ! L: Local variables
   !--------------------------------------------------------------------
   REAL :: TVGP, TTP ! Temperature at Pervious Time Step
   REAL :: ALBGE     ! Effective Surface Albedo of Ground 
   REAL :: XI        ! Tree Shadow Related Variable
   REAL :: ANGLE, TAN1, TAN2               ! Reference Angles Between Tr
   REAL :: SDT       ! Direct Short Wave Radiation incident on Tree
   REAL :: SDG       ! Direct Short Wave Radiation incident on Ground
   REAL :: SDB       ! Direct Short Wave Radiation incident on Wall
   REAL :: TAU       ! Transmittance of Tree Crown
   REAL :: SVG, SVG1, SVG2, ST, ST1, ST2   ! Short Wave Radiation Absorb
   REAL :: SLEAF     ! Short Wave Radiation Absorbed by Tree Averaged by
   REAL :: CHI_SHADED, CHI_SHADED_TREE     ! Shadow Length on the Ground
   REAL :: ETA_SHADED, ETA_SHADED_TREE     ! Shadow Length on the Wall C
   REAL :: VFWS_TREE,VFWW_TREE,VFTS_TREE,VFWT_TREE,VFGS_TREE,VFWG_TREE,V
   REAL :: BHVG, RIBVG        
   REAL :: ALPHAVG    
   REAL :: CHVG      ! Local Bulk Transfer Coef for Heat For Vegetated G
   REAL :: CDVG      ! Local Bulk Transfer Coef for Momentum For Vegetat
   REAL :: SRUN1     ! Surface Runoff for Vegetated Ground (Infiltration
   REAL :: SRUN2     ! Subsurface runoff for 2nd soil layer
   REAL :: SRUN3     ! Runoff Within Soil Layers
   REAL, DIMENSION(1:num_road_layers) :: ZSOILG    ! Total Depth of Vege
   REAL, DIMENSION(1:num_road_layers) :: SMGP      ! Soil Moisture at Ea
   REAL, DIMENSION(1:num_road_layers) :: ETG       ! Vegetated Canopy Ev
   REAL, DIMENSION(1:num_road_layers) :: DZVG      ! Depth of Each Singl
   REAL :: QS0VG, DQS0VGDTVG, QS0T, DQS0TDTT       ! Saturation QS and d
   REAL :: EPVG      ! Potential Evaporation For Vegetated Ground [kg/m2
   REAL :: EDIRG     ! Direct Evaporation From Vegetated Ground
   REAL :: ETTG      ! Vegetated Canopy Evapotranspiration
   REAL :: ECG       ! Evaporation from Canopy Interception
   REAL :: ETAG      ! Actual(Total) ET For Vegetated Ground
   REAL :: DRIPG     ! Canopy Drippage Into the Ground
   REAL :: BETVG     ! Reduction Factor for Calculating Latent Heat Flux
   REAL :: VFAC     ! Vegetation Fraction
   REAL :: EMITW,EMITG,EMITT               ! Emitted Longwave Radiation 
   REAL :: EPSGE     ! Effective Surface Emissivity of Ground
   REAL :: RVG1,RVG2,RVG,RT1,RT2,RT   ! Longwave Radiation Received by V
   REAL :: RLEAF     ! Longwave Radiation Received by Tree averaged by L
   REAL(Kind = 8) :: DRBDTVG1,DRBDTVG2,DRBDTT1,DRBDTT2,DRGDTVG1,DRGDTVG2
   REAL(Kind = 8) :: DRVGDTG1,DRVGDTG2,DRVGDTT1,DRVGDTT2,DRTDTB1,DRTDTB2
   REAL(Kind = 8) :: DRBDTVG,DRBDTT,DRGDTVG,DRGDTT,DRVGDTB,DRVGDTG,DRVGD
   REAL(Kind = 8) :: DHBDTVG,DHBDTT,DHGDTVG,DHGDTT,DHVGDTB,DHVGDTG,DHVGD
   REAL :: HVG       ! Sensible Heat Flux by Vegetated Ground
   REAL :: HT        ! Sensible Heat Flux by Tree
   REAL :: RA_LEAF   ! Leaf Boundary Layer Resistent (Empirical Calculat
   REAL :: ALPHAT    ! sensible heat transfer coefficient for urban tree
   REAL :: W2        ! Deep Soil Moisture
   REAL :: RS_LEAF   ! Leaf Stomatal Resistance
   REAL :: ELET      ! Latent Heat of Tree Leaf    ! w/m/m 
   REAL :: AVAILABLE_WATER_SUM, POTENTIAL_ELET    
   REAL :: QS0C      ! Saturation specific humidity at canyon air temper
   CHARACTER(LEN=256)   :: WARN_MSG ! A character string for the warning
   REAL, DIMENSION(1:num_road_layers) :: SROOT, SROOTP     ! Root Water 
   REAL :: DES,MIX,DMIX,QSAT,DQSAT,ESAT,DESAT,DELEBDTVG,DELEBDTT,DELEGDT
   REAL(Kind = 8) :: DRS_LEAF, M,D,DD,FE,DFE,S,DM,KK,L,N
   REAL(Kind = 8) :: DELEVGDTVG,DELEVGDTT,DELETDTB,DELETDTG,DELETDTVG,DE
   REAL :: DQCDTVG,DQCDTT,ELEVG,KVG,G0VG,DG0BDTVG,DG0BDTT,DG0GDTVG,DG0GD
   REAL(Kind = 8) :: WF,A,B,C,E,FF,GG,H,VGF,I,J,O,P,CHARA,det,det_tol,de
   REAL(Kind = 8) :: A_use,FF_use,KK_use,lambda,relax,W2_num,W2_den,den_
   REAL :: max_step
   REAL :: SSOILG  ! Soil Heat Flux output from SHFLX W/m2  
   REAL :: TGE, TGEP, QS0GE, ALPHAGE, FLXTHVG, FLXTHT ! effective ground
   REAL :: CMCGP     ! Canopy Intercepted Water on Vegetated Ground
   !----------- fixed universe parameters for urban vegetation  --------
   INTEGER, PARAMETER :: NVG   = 4         ! Total Layer of Vegetated Gr
   REAL, PARAMETER    :: CPP=1004.5        ! heat capacity of dry air   
   REAL, PARAMETER    :: DLEAF = 0.1       ! Unit = m
   REAL, PARAMETER    :: TREF  = 298.0     ! Unit = K
   REAL, PARAMETER    :: EREF  = 3167.0    ! Unit = K
   
   !----------- local variables from read_para (urban-nbs)  ------------
   REAL                    :: FVG           ! Vegetated Fraction for Gro
   REAL                    :: Z0VG          ! Roughness Length for Momen
   REAL                    :: Z0HVG         ! Roughness Length for Heat 
   REAL                    :: CAPVG         ! Heat Capacity of Vegetated
   REAL                    :: EPSVG         ! Vegetated Ground Emissivit
   REAL                    :: EPST          ! Tree Emissivity
   REAL                    :: RTREE         ! Radius of Tree Crown Cente
   REAL                    :: RTREE_M       ! Radius of Tree Crown Cente
   REAL                    :: RW_M          ! road width in meters						
   REAL                    :: DTREE         ! Distance of Tree Crown Cen
   REAL                    :: HTREE         ! Height of Tree Crown Cente
   REAL                    :: ALBT          ! Leaf Surface Albedo
   REAL                    :: ALBVG         ! Vegetated ground albedo			
   REAL                    :: LAI_TREE      ! Leaf Area Index of Trees 
   REAL                    :: LAI_VEG       ! Vegetated Ground Leaf Area
! -------------------------------------End Urban Vegetation Variable Def


!-----------------------------------------------------------------------
! C: configuration variables
!-----------------------------------------------------------------------

   LOGICAL, INTENT(IN) :: LSOLAR  ! logical    [true=both, false=SSG onl

!  The following variables are also model configuration variables, but a
!  defined in the URBAN.TBL and in the contains statement in the top of 
!  the module_urban_init, so we should not declare them here.

  INTEGER, INTENT(IN) :: num_roof_layers
  INTEGER, INTENT(IN) :: num_wall_layers
  INTEGER, INTENT(IN) :: num_road_layers


  REAL, INTENT(IN), DIMENSION(1:num_roof_layers) :: DZR ! grid interval 
  REAL, INTENT(IN), DIMENSION(1:num_wall_layers) :: DZB ! grid interval 
  REAL, INTENT(IN), DIMENSION(1:num_road_layers) :: DZG ! grid interval 

!-----------------------------------------------------------------------
! I: input variables from LSM to Urban
!-----------------------------------------------------------------------

   INTEGER, INTENT(IN) :: UTYPE ! urban type [1=low-intensity residentia
                                ! 3=Commercial/Industrial]
   INTEGER, INTENT(IN) :: jmonth! current month 
   REAL, INTENT(IN)    :: TA   ! potential temp at 1st atmospheric level
   REAL, INTENT(IN)    :: QA   ! mixing ratio at 1st atmospheric level  
   REAL, INTENT(IN)    :: UA   ! wind speed at 1st atmospheric level    
   REAL, INTENT(IN)    :: U1   ! u at 1st atmospheric level             
   REAL, INTENT(IN)    :: V1   ! v at 1st atmospheric level             
   REAL, INTENT(IN)    :: SSG  ! downward total short wave radiation    
   REAL, INTENT(IN)    :: LLG  ! downward long wave radiation           
   REAL, INTENT(IN)    :: RAIN ! precipitation                          
   REAL, INTENT(IN)    :: RHOO ! air density                            
   REAL, INTENT(IN)    :: ZA   ! first atmospheric level                
   REAL, INTENT(IN)    :: DECLIN ! solar declination                    
   REAL, INTENT(IN)    :: COSZ ! sin(fai)*sin(del)+cos(fai)*cos(del)*cos
   REAL, INTENT(IN)    :: OMG  ! solar hour angle                       

   REAL, INTENT(IN)    :: XLAT ! latitude                               
   REAL, INTENT(IN)    :: DELT ! time step                              
   REAL, INTENT(INOUT) :: CHS,CHS2 ! CH*U at za and 2 m             [m/s

   REAL, INTENT(INOUT) :: SSGD ! downward direct short wave radiation   
   REAL, INTENT(INOUT) :: SSGQ ! downward diffuse short wave radiation  
   REAL, INTENT(INOUT) :: CMR_URB
   REAL, INTENT(INOUT) :: CHR_URB
   REAL, INTENT(INOUT) :: CMC_URB
   REAL, INTENT(INOUT) :: CHC_URB
   REAL, INTENT(INOUT) :: ZNT  ! roughness length                       
!-----------------------------------------------------------------------
! I: NUDAPT Input Parameters
!-----------------------------------------------------------------------
   REAL, INTENT(INOUT) :: mh_urb   ! mean building height [m]
   REAL, INTENT(INOUT) :: stdh_urb ! standard deviation of building heig
   REAL, INTENT(INOUT) :: hgt_urb  ! area weighted mean building height 
   REAL, INTENT(INOUT) :: lp_urb   ! plan area fraction [-]
   REAL, INTENT(INOUT) :: frc_urb  ! urban fraction [-]
   REAL, INTENT(INOUT) :: lb_urb   ! building surface to plan area ratio
   REAL, INTENT(INOUT), DIMENSION(4) :: lf_urb   ! frontal area index [-
   REAL, INTENT(INOUT) :: zo_check  ! check for printing ZOC

!-----------------------------------------------------------------------
! I: Distributed aerodynamics parameters
!-----------------------------------------------------------------------
   REAL, INTENT(IN) :: lf_urb_s ! frontal area index [-]
   REAL, INTENT(IN) :: z0_urb   ! roughness length [m]
   REAL, INTENT(IN) :: vegfrac_in  ! vegetation fraction (0 to 1) [-]

!-----------------------------------------------------------------------
! O: output variables from Urban to LSM 
!-----------------------------------------------------------------------

   REAL, INTENT(OUT) :: TS     ! surface potential temperature    [K]
   REAL, INTENT(OUT) :: QS     ! surface humidity                 [K]
   REAL, INTENT(OUT) :: SH     ! sensible heat flux               [W/m/m
   REAL, INTENT(OUT) :: LH     ! latent heat flux                 [W/m/m
   REAL, INTENT(OUT) :: LH_KINEMATIC ! latent heat, kinetic     [kg/m/m/
   REAL, INTENT(OUT) :: SW     ! upward short wave radiation flux [W/m/m
   REAL, INTENT(OUT) :: ALB    ! time-varying albedo            [fractio
   REAL, INTENT(OUT) :: LW     ! upward long wave radiation flux  [W/m/m
   REAL, INTENT(OUT) :: G      ! heat flux into the ground        [W/m/m
   REAL, INTENT(OUT) :: RN     ! net radition                     [W/m/m
   REAL, INTENT(OUT) :: PSIM   ! similality stability shear function for
   REAL, INTENT(OUT) :: PSIH   ! similality stability shear function for
   REAL, INTENT(OUT) :: GZ1OZ0   
   REAL, INTENT(OUT) :: U10    ! u at 10m                         [m/s]
   REAL, INTENT(OUT) :: V10    ! u at 10m                         [m/s]
   REAL, INTENT(OUT) :: TH2    ! potential temperature at 2 m     [K]
   REAL, INTENT(OUT) :: Q2     ! humidity at 2 m                  [-]
!m   REAL, INTENT(OUT) :: CHS,CHS2 ! CH*U at za and 2 m             [m/s
   REAL, INTENT(OUT) :: UST    ! friction velocity                [m/s]


!-----------------------------------------------------------------------
! H: Historical (state) variables of Urban : LSM <--> Urban
!-----------------------------------------------------------------------

! TR: roof temperature              [K];      TRP: at previous time step
! TB: building wall temperature     [K];      TBP: at previous time step
! TG: road temperature              [K];      TGP: at previous time step
! TC: urban-canopy air temperature  [K];      TCP: at previous time step
!                                                  (absolute temperature
! QC: urban-canopy air mixing ratio [kg/kg];  QCP: at previous time step
!
! XXXR: Monin-Obkhov length for roof          [dimensionless]
! XXXB: Monin-Obkhov length for building wall [dimensionless]
! XXXG: Monin-Obkhov length for road          [dimensionless]
! XXXC: Monin-Obkhov length for urban-canopy  [dimensionless]
!
! TRL, TBL, TGL: layer temperature [K] (absolute temperature)

   REAL, INTENT(INOUT):: TR, TB, TG, TC, QC, UC
   REAL, INTENT(INOUT):: XXXR, XXXB, XXXG, XXXC

   REAL, DIMENSION(1:num_roof_layers), INTENT(INOUT) :: TRL
   REAL, DIMENSION(1:num_wall_layers), INTENT(INOUT) :: TBL
   REAL, DIMENSION(1:num_road_layers), INTENT(INOUT) :: TGL

!===Yang,2014/10/08, urban hydrological variables for single layer UCM==
! FLXHUMR: evaporation over roof  [m/s];     FLXHUMRP: at previous time 
! FLXHUMB: evaporation over wall  [m/s];     FLXHUMBP: at previous time 
! FLXHUMG: evaporation over road  [m/s];     FLXHUMGP: at previous time 

! DRELR: water retention depth on roof [m];  DRELRP: at previous time st
! DRELB: water retention depth on wall [m];  DRELBP: at previous time st
! DRELG: water retention depth on road [m];  DRELGP: at previous time st
  
! TGR: green roof surface temperature  [K];      TGRP: at previous time 
! CMCR: Canopy intercepted water on green roof;  CMCRP: at previous time
! SMR: soil moisture at each layer on roof [-];  SMRP: at previous time 
! TGRL:layer temperature on green roof [K]
  
   REAL, INTENT(INOUT):: FLXHUMR,FLXHUMB,FLXHUMG,DRELR,DRELB,DRELG
   REAL, INTENT(INOUT):: TGR,CMCR,CHGR_URB,CMGR_URB
   REAL, DIMENSION(1:num_roof_layers), INTENT(INOUT) :: SMR        
   REAL, DIMENSION(1:num_roof_layers), INTENT(INOUT) :: TGRL

!-----------------------------------------------------------------------
! L:  Local variables from read_param
!-----------------------------------------------------------------------

   REAL :: ZR, Z0C, Z0HC, ZDC, SVF, R, RW, HGT, AH, ALH
   REAL :: SIGMA_ZED
   REAL :: CAPR, CAPB, CAPG, AKSR, AKSB, AKSG, ALBR, ALBB, ALBG 
   REAL :: EPSR, EPSB, EPSG, Z0R,  Z0B,  Z0G,  Z0HB, Z0HG
   REAL :: TRLEND,TBLEND,TGLEND
   REAL :: T1VR, T1VC,TH2V
   REAL :: RLMO_URB
   REAL :: AKANDA_URBAN
   
   REAL :: TH2X  !m
   
   INTEGER :: BOUNDR, BOUNDB, BOUNDG
   INTEGER :: CH_SCHEME, TS_SCHEME

   LOGICAL :: SHADOW  ! [true=consider svf and shadow effects, false=con

!for BEP
   INTEGER                        :: NUMDIR
   REAL,    DIMENSION ( MAXDIRS ) :: STREET_DIRECTION
   REAL,    DIMENSION ( MAXDIRS ) :: STREET_WIDTH
   REAL,    DIMENSION ( MAXDIRS ) :: BUILDING_WIDTH
   INTEGER                        :: NUMHGT
   REAL,    DIMENSION ( MAXHGTS ) :: HEIGHT_BIN
   REAL,    DIMENSION ( MAXHGTS ) :: HPERCENT_BIN
!end BEP
!-----------------------------------------------------------------------
! L: Local variables
!-----------------------------------------------------------------------

   REAL :: BETR, BETB, BETG
   REAL :: SX, SD, SQ, RX
   REAL :: UR, ZC, XLB, BB
   REAL :: Z, RIBB, RIBG, RIBC, BHR, BHB, BHG, BHC
   REAL :: TSC, LNET, SNET, FLXUV, THG, FLXTH, FLXHUM, FLXG
   REAL :: W, VFGS, VFGW, VFWG, VFWS, VFWW
   REAL :: HOUI1, HOUI2, HOUI3, HOUI4, HOUI5, HOUI6, HOUI7, HOUI8
   REAL :: SLX, SLX1, SLX2, SLX3, SLX4, SLX5, SLX6, SLX7, SLX8
   REAL :: FLXTHR, FLXTHB, FLXTHG
   REAL :: SR, SB, SG, RR, RB, RG
   REAL :: SR1, SR2, SB1, SB2, SG1, SG2, RR1, RR2, RB1, RB2, RG1, RG2
   REAL :: HR, HB, HG, ELER, ELEB, ELEG, G0R, G0B, G0G
   REAL :: ALPHAC, ALPHAR, ALPHAB, ALPHAG
   REAL :: CHC, CHR, CHB, CHG, CDC, CDR, CDB, CDG, CDGR
   REAL :: C1R, C1B, C1G, TE, TC1, TC2, QC1, QC2, QS0R, QS0B, QS0G,RHO,E

   REAL :: DESDT
   REAL :: F
   REAL :: DQS0RDTR
   REAL :: DRRDTR, DHRDTR, DELERDTR, DG0RDTR
   REAL :: DTR, DFDT
   REAL :: FX, FY, GF, GX, GY
   REAL :: DTCDTB, DTCDTG
   REAL :: DQCDTB, DQCDTG
   REAL :: DRBDTB1,  DRBDTG1,  DRBDTB2,  DRBDTG2
   REAL :: DRGDTB1,  DRGDTG1,  DRGDTB2,  DRGDTG2
   REAL :: DRBDTB,   DRBDTG,   DRGDTB,   DRGDTG
   REAL :: DHBDTB,   DHBDTG,   DHGDTB,   DHGDTG
   REAL :: DELEBDTB, DELEBDTG, DELEGDTG, DELEGDTB
   REAL :: DG0BDTB,  DG0BDTG,  DG0GDTG,  DG0GDTB
   REAL :: DQS0BDTB, DQS0GDTG
   REAL :: DTB, DTG, DTC, DTVG, DTT

   REAL :: THEATAZ    ! Solar Zenith Angle [rad]
   REAL :: THEATAS    ! = PI/2. - THETAZ
   REAL :: FAI        ! Latitude [rad]
   REAL :: CNT,SNT
   REAL :: PS         ! Surface Pressure [hPa]
   REAL :: TAV        ! Vertial Temperature [K] 

   REAL :: XXX, X, Z0, Z0H, CD, CH
   REAL :: XXX2, PSIM2, PSIH2, XXX10, PSIM10, PSIH10
   REAL :: PSIX, PSIT, PSIX2, PSIT2, PSIX10, PSIT10

   REAL :: TRP, TBP, TGP, TCP, QCP, TST, QST      
   REAL :: TSP, CHS_LOCAL, CHS2_LOCAL

   REAL :: WDR,HGT2,BW,DHGT
   REAL, parameter :: VonK = 0.4
   REAL :: lambda_f,alpha_macd,beta_macd,lambda_fr
   REAL :: lambda_p, vegfrac

   INTEGER :: iteration, K, NUDAPT 
   INTEGER :: tloc, tloc2, Kalh

!===Yang,2014/10/08, urban hydrological variables for single layer UCM==
   REAL :: FLXHUMRP, FLXHUMBP, FLXHUMGP
   REAL :: DRELRP, DRELBP, DRELGP
   REAL :: TGRP, CMCRP
   REAL, DIMENSION(1:num_roof_layers) :: ZSOILR, ETR, SMRP
!===Define parameters for green roof===
   INTEGER :: KZ
   REAL :: RUNOFF1, RUNOFF2, RUNOFF3
   REAL :: SGR, SGR1, T1VGR, CHGR, ALPHAGR 
   REAL :: FLXTHGR, FLXHUMGR, HGR, ELEGR, G0GR
   REAL :: QS0GR, EPGR, EDIR, ETTR, FV, DTGR, DRIP
!   REAL :: DQS0GRDTGR, ETR, ECR,RAIN1, RAINDR, DEW, ETAR, BETGR
   REAL :: DQS0GRDTGR, ECR,RAIN1, RAINDR, DEW, ETAR, BETGR
!   REAL :: DF1, RGR, RGRR, RCH, RR1, RR2, YY, ZZ1, SSOILR
   REAL :: DF1, RGR, RGRR, RCH, YY, ZZ1, SSOILR, RVGT !(RVGT add by Yuqi
   REAL :: DRRDTGR, DHRDTGR, DELERDTGR, DG0RDTGR, DFDVT  
   real,parameter  :: SHDFAC   = 0.80   ! Vegetated area fraction of gre
   real,parameter  :: ALBV     = 0.20   ! green roof albedo
   real,parameter  :: EPSV     = 0.93   ! green roof emissivity
   real,parameter  :: LAI      = 1.50   ! leaf area index on green roof
   real,parameter  :: CMCMAX   = 0.5E-3 ! Maximum canopy interception ca
   real,parameter  :: SMCREF   = 0.329  ! Reference soil moisture  ! bel
   real,parameter  :: SMCDRY   = 0.066  ! Residual  soil moisture
   real,parameter  :: SMCWLT   = 0.084  ! Wilting point        
   real,parameter  :: SMCMAX   = 0.439  ! Saturated soil moisture
   real,parameter  :: RSMAX    = 5000   ! Maximum stomatal resistance
   real,parameter  :: RSMIN    = 100    ! Minimum stomatal resistance
   real,parameter  :: RGL      = 100    ! Radiation limit where photosyn
   real,parameter  :: CFACTR   = 0.5    ! Parameter used in the canopy i
   real,parameter  :: DWSAT    = 0.143E-4 ! Saturated soil conductivity 
   real,parameter  :: DKSAT    = 3.38E-6  ! Saturated soil diffusivity
   real,parameter  :: BEXP     = 5.25   ! B parameter in soil hydraulic 
   real,parameter  :: FXEXP    = 2.0    ! Parameter for computing direct
   real,parameter  :: ZBOT     = -2.0   
   real,parameter  :: QUARTZ   = 0.40
   real,parameter  :: CSOIL    = 2.0E+6
   real,parameter  :: HS       = 36
   integer,parameter ::  NROOT = 2      ! Root depth layer of green roof
   integer,parameter ::  NGR   = 4      ! Layer of green roof
   integer,parameter ::  IMPR  = 1     
   integer,parameter ::  IMPB  = 2      
   integer,parameter ::  IMPG  = 3    

   IF (distributed_aerodynamics_option .and. groption == 1) THEN
     FATAL_ERROR("slucm_distributed_drag is not compatible with groption
   END IF															
!-----------------------------------------------------------------------
! Set parameters
!-----------------------------------------------------------------------

! Miao, 2007/01/17, cal. ah
   if(ahoption==1) then
     tloc=mod(int(OMG/PI*180./15.+12.+0.5 ),24)
     if(tloc.lt.0) tloc=tloc+24
     if(tloc==0) tloc=24
   endif
! Yang, 2014/10/08, cal. alh
   if(alhoption==1) then
     tloc2=mod(int((OMG/PI*180./15.+12.)*2.+0.5 ),48)
     if(tloc2.lt.0) tloc2=tloc2+48
     if(tloc2==0) tloc2=48
   endif

  CALL read_param(UTYPE,ZR,SIGMA_ZED,Z0C,Z0HC,ZDC,SVF,R,RW,HGT,  &
                  AH,CAPR,CAPB,CAPG,AKSR,AKSB,AKSG,ALBR,ALBB,    &
                  ALBG,EPSR,EPSB,EPSG,Z0R,Z0B,Z0G,Z0HB,Z0HG,     &
                  BETR,BETB,BETG,TRLEND,TBLEND,TGLEND,ALBVG,ALBT,FVG, &
                  RTREE,RTREE_M,RW_M,HTREE,DTREE,LAI_TREE,LAI_VEG,    & 
                   Z0VG,Z0HVG,CAPVG,EPSVG,EPST,                  &    ! 
!for BEP
                   NUMDIR, STREET_DIRECTION, STREET_WIDTH,        & 
                   BUILDING_WIDTH, NUMHGT, HEIGHT_BIN,            & 
                  HPERCENT_BIN,                                  & 
!end BEP
                  BOUNDR,BOUNDB,BOUNDG,CH_SCHEME,TS_SCHEME,      &
                  AKANDA_URBAN,ALH)


! Glotfelty, 2012/07/05, NUDAPT Modification

 if(mh_urb.gt.0.0 .and. .not. distributed_aerodynamics_option)THEN 
  !write(mesg,*) 'Mean Height NUDAPT',mh_urb
  !WRITE_MESSAGE(mesg)
  !write(mesg,*) 'Mean Height Table',ZR
  !WRITE_MESSAGE(mesg)
  if(zo_check.eq.1)THEN
   write(mesg,*) 'Mean Height NUDAPT',mh_urb
   WRITE_MESSAGE(mesg)
   write(mesg,*) 'Mean Height Table',ZR
   WRITE_MESSAGE(mesg)
   write(mesg,*) 'Roughness Length Table',Z0C
   WRITE_MESSAGE(mesg)
   write(mesg,*) 'Roof Roughness Length Table',Z0R
   WRITE_MESSAGE(mesg)
   write(mesg,*) 'Sky View Factor Table',SVF
   WRITE_MESSAGE(mesg)
   write(mesg,*) 'Normalized Height Table',HGT
   WRITE_MESSAGE(mesg)
   write(mesg,*) 'Plan Area Fraction', lp_urb
   WRITE_MESSAGE(mesg)
   write(mesg,*) 'Plan Area Fraction table', R
   WRITE_MESSAGE(mesg)
  end if
  !write(mesg,*) 'Area Weighted Mean Height',hgt_urb
  !WRITE_MESSAGE(mesg)
  !write(mesg,*) 'Plan Area Fraction', lp_urb
  !WRITE_MESSAGE(mesg)
  !write(mesg,*) 'STD Height', stdh_urb
  !WRITE_MESSAGE(mesg)
  !write(mesg,*) 'Frontal Area Index',lf_urb
  !WRITE_MESSAGE(mesg)
  !write(mesg,*) 'Urban Fraction',frc_urb
  !WRITE_MESSAGE(mesg)
  !write(mesg,*) 'Building Surf Ratio',lb_urb
  !WRITE_MESSAGE(mesg)
 
 !Calculate Building Width and Street Width Based on BEP formulation
 if(lb_urb.gt.lp_urb)THEN             ! building surface to plan area ra
  BW=2.*hgt_urb*lp_urb/(lb_urb-lp_urb)
  SW=2.*hgt_urb*lp_urb*((frc_urb/lp_urb)-1.)/(lb_urb-lp_urb)
  !write(mesg,*) 'Building Width',BW
  !WRITE_MESSAGE(mesg)
  !write(mesg,*) 'Street Width',SW
  !WRITE_MESSAGE(mesg)
 elseif (SW.lt.0.0.or.BW.lt.0.0)then
  BW=BUILDING_WIDTH(1)
  SW=STREET_WIDTH(1)
 else
  BW=BUILDING_WIDTH(1)
  SW=STREET_WIDTH(1)
 end if
 
 !Assign NUDAPT Parameters
   ZR = mh_urb
    R = lp_urb
    RW = 1.0-R
   HGT = mh_urb/(BW+SW)
   SIGMA_ZED = stdh_urb

 !Calculate Wind Direction and Assign Appropriae lf_urb
   WDR = (180.0/PI)*ATAN2(U10,V10)
   
   IF(WDR.ge.0.0.and.WDR.lt.22.5)THEN
     lambda_f = lf_urb(1)
   ELSEIF(WDR.ge.-22.5.and.WDR.lt.0.0)THEN
     lambda_f = lf_urb(1)
   ELSEIF(WDR.gt.157.5.and.WDR.le.180.0)THEN
     lambda_f = lf_urb(1)
   ELSEIF(WDR.lt.-157.5)THEN
     lambda_f = lf_urb(1)
   ELSEIF(WDR.gt.22.5.and.WDR.le.67.5)THEN
     lambda_f = lf_urb(2)
   ELSEIF(WDR.ge.-157.5.and.WDR.lt.-112.5)THEN
     lambda_f = lf_urb(2)
   ELSEIF(WDR.gt.67.5.and.WDR.le.112.5)THEN
     lambda_f = lf_urb(3)
   ELSEIF(WDR.ge.-112.5.and.WDR.lt.-67.5)THEN
     lambda_f = lf_urb(3)
   ELSEIF(WDR.gt.112.5.and.WDR.le.157.5)THEN
     lambda_f = lf_urb(4)
   ELSEIF(WDR.ge.-67.5.and.WDR.lt.-22.5)THEN
     lambda_f = lf_urb(4)
   ELSE
     lambda_f = lf_urb(1)
   ENDIF

  !Calculate the following urban canyon geometry parameters following Ma
      Cd         = 1.2
      alpha_macd = 4.43
      beta_macd  = 1.0


      ZDC = ZR * ( 1.0 + ( alpha_macd ** ( -R ) )  * ( R - 1.0 ) )      

      Z0C = ZR * ( 1.0 - ZDC/ZR ) * &
           exp (-(0.5 * beta_macd * Cd / (VonK**2) * ( 1.0-ZDC/ZR) * lam
     
      if(zo_check.eq.1)THEN
        write(mesg,*) 'Roughness Length NUDAPT',Z0C
        WRITE_MESSAGE(mesg)
      end if

      lambda_fr  = stdh_urb/(SW + BW)

       Z0R = ZR * ( 1.0 - ZDC/ZR) &
             * exp ( -(0.5 * beta_macd * Cd / (VonK**2) &
              * ( 1.0-ZDC/ZR) * lambda_fr )**(-0.5))

    

       Z0HC = 0.1 * Z0C

  ! Calculate Sky View Factor

     DHGT=HGT/100.
     HGT2=0.
     VFWS=0.
     HGT2=HGT-DHGT/2.
      do NUDAPT=1,99
         HGT2=HGT2-DHGT
         VFWS=VFWS+0.25*(1.-HGT2/SQRT(HGT2**2.+RW**2.))
      end do

     VFWS=VFWS/99.
     VFWS=VFWS*2.

     VFGS=1.-2.*VFWS*HGT/RW
     SVF=VFGS

    if(zo_check.eq.1)THEN
      write(mesg,*) 'Roof Roughness Length NUDAPT',Z0R
      WRITE_MESSAGE(mesg)
      write(mesg,*) 'Sky View Factor NUDAPT',SVF
      WRITE_MESSAGE(mesg)
      write(mesg,*) 'normalized Height NUDAPT', HGT
      WRITE_MESSAGE(mesg)
    end if


 endif

 !End NUDAPT Modification

! Miao, 2007/01/17, cal. ah
   if(ahoption==1) AH=AH*ahdiuprf(tloc)

! Yang, 2014/10/08, cal. alh
   Kalh=0
   if(alhoption==1) THEN
     if(jmonth==3 .or. jmonth==4 .or. jmonth==5) Kalh=1
     if(jmonth==6 .or. jmonth==7 .or. jmonth==8) Kalh=2
     if(jmonth==9 .or. jmonth==10.or. jmonth==11)Kalh=3
     if(jmonth==12.or. jmonth==1 .or. jmonth==2) Kalh=4
   endif
   if(alhoption==1) ALH = ALH*alhdiuprf(tloc2)*alhseason(Kalh)

   IF (distributed_aerodynamics_option) THEN
     ZDC = 0.
     IF (Z0_URB > MH_URB) THEN
       FATAL_ERROR("Z0_URB is larger than MH_URB")
     END IF
     ZR = MAX(MH_URB, 3.5)
     Z0C = MAX(Z0_URB, 0.1)
     lambda_p = MAX(0.05, MIN(1.0, LP_URB))
     lambda_f = MAX(0.05, MIN(1.0, LF_URB_S))

     R = lambda_p
     RW = 1 - R
     SVF = kanda_kawai_svf(lambda_p, lambda_f)

     vegfrac = MIN(0.9, MAX(0.1, vegfrac_in))

     HGT = lambda_f
   END IF

   IF( ZDC+Z0C+2. >= ZA) THEN
    FATAL_ERROR("ZDC + Z0C + 2m is larger than the 1st WRF level - Stop 
   END IF

   IF(.NOT.LSOLAR) THEN
     SSGD = SRATIO*SSG
     SSGQ = SSG - SSGD
   ENDIF
   SSGD = SRATIO*SSG   ! No radiation scheme has SSGD and SSGQ.
   SSGQ = SSG - SSGD

   W=2.*1.*HGT
   VFGS=SVF
   VFGW=1.-SVF
   VFWG=(1.-SVF)*(1.-R)/W
   VFWS=VFWG
   VFWW=1.-2.*VFWG

!-----------------------------------------------------------------------
! Convert unit from MKS to cgs
! Renew surface and layer temperatures
!-----------------------------------------------------------------------

   SX=(SSGD+SSGQ)/697.7/60.  ! downward short wave radition [ly/s] or [c
   SD=SSGD/697.7/60.         ! downward direct short wave radiation
   SQ=SSGQ/697.7/60.         ! downward diffuse short wave radiation
   RX=LLG/697.7/60.          ! downward long wave radiation
   RHO=RHOO*0.001            ! air density at first atmospheric level [g

   TRP=TR
   TBP=TB
   TGP=TG
   TCP=TC
   QCP=QC

   TSP = (TR * R + TB * W + TG * RW) / (R + RW + W)		   ! for force-rest

   
!===Yang,2014/10/08, urban hydrological variables for single layer UCM==
   FLXHUMRP = FLXHUMR
   FLXHUMBP = FLXHUMB
   FLXHUMGP = FLXHUMG
   DRELRP = DRELR
   DRELBP = DRELB
   DRELGP = DRELG
   TGRP   = TGR
   CMCRP  = CMCR
   SMRP   = SMR 

!===Yang,2014/10/08, urban irrigation, May-Sep, 9-10pm
   IF(IRI_SCHEME==1) THEN
       IF (tloc==21 .or. tloc==22) THEN
         IF(jmonth==5 .or. jmonth==6 .or. jmonth ==7 .or. &
          jmonth==8 .or. jmonth==9 ) THEN
            DO KZ = 1,2
               SMRP(KZ)= SMCREF
             END DO
       ENDIF
     ENDIF
   ENDIF

   TAV=TA*(1.+0.61*QA)
   PS=RHOO*287.*TAV/100. ![hPa]

   ! ===Yuqi Huang, 2024/07, urban tree & vegetation variables for UCM b
   TVGP   = TVG
   TGEP   = TGE
   CMCGP  = CMCG
   SMGP   = SMG 
   TTP    = TT
   SROOTP = SROOT																		
!-----------------------------------------------------------------------
! Canopy wind
!-----------------------------------------------------------------------

   IF ( ZR + 2. < ZA ) THEN
     UR=UA*LOG((ZR-ZDC)/Z0C)/LOG((ZA-ZDC)/Z0C)
     ZC=0.7*ZR
     XLB=0.4*(ZR-ZDC)
     ! BB formulation from Inoue (1963)
! #ifdef DOUBLE_PRECISION                                               
!     BB = 0.4 * ZR / ( XLB * dlog( ( ZR - ZDC ) / Z0C ) )
! #else
     BB = 0.4 * ZR / ( XLB * alog( ( ZR - ZDC ) / Z0C ) )
! #endif
     UC=UR*EXP(-BB*(1.-ZC/ZR))
   ELSE
     ! PRINT *, 'Warning ZR + 2m  is larger than the 1st WRF level' 
     ZC=ZA/2.
     UC=UA/2.
   END IF

!-----------------------------------------------------------------------
! Net Short Wave Radiation at roof, wall, and road
!-----------------------------------------------------------------------

   SHADOW = .true.
!   SHADOW = .false.
! SHADOW has not been activated in previous versions of SLUCM (chenghao)

   TAU = EXP(-0.61 * LAI_TREE)
   IF (TREEOPTION .eq. 1 ) THEN
      CALL VF_TREE_ANALYTICAL(RW, HGT, HTREE, RTREE, TAU, VFGS_TREE, VFG
   END IF
   
   IF (SSG > 0.0) THEN

     IF(SHADOW) THEN              ! shadow effects, calculate SLX
       FAI=XLAT*PI/180.
       THEATAS=ABS(ASIN(COSZ))
       THEATAZ=ABS(ACOS(COSZ))

       SNT=COS(DECLIN)*SIN(OMG)/COS(THEATAS)
       CNT=(COSZ*SIN(FAI)-SIN(DECLIN))/COS(THEATAS)/COS(FAI)

       HOUI1=(SNT*COS(PI/8.)    -CNT*SIN(PI/8.))
       HOUI2=(SNT*COS(2.*PI/8.) -CNT*SIN(2.*PI/8.))
       HOUI3=(SNT*COS(3.*PI/8.) -CNT*SIN(3.*PI/8.))
       HOUI4=(SNT*COS(4.*PI/8.) -CNT*SIN(4.*PI/8.))
       HOUI5=(SNT*COS(5.*PI/8.) -CNT*SIN(5.*PI/8.))
       HOUI6=(SNT*COS(6.*PI/8.) -CNT*SIN(6.*PI/8.))
       HOUI7=(SNT*COS(7.*PI/8.) -CNT*SIN(7.*PI/8.))
       HOUI8=(SNT*COS(8.*PI/8.) -CNT*SIN(8.*PI/8.))

       SLX1=HGT*ABS(TAN(THEATAZ))*ABS(HOUI1)
       SLX2=HGT*ABS(TAN(THEATAZ))*ABS(HOUI2)
       SLX3=HGT*ABS(TAN(THEATAZ))*ABS(HOUI3)
       SLX4=HGT*ABS(TAN(THEATAZ))*ABS(HOUI4)
       SLX5=HGT*ABS(TAN(THEATAZ))*ABS(HOUI5)
       SLX6=HGT*ABS(TAN(THEATAZ))*ABS(HOUI6)
       SLX7=HGT*ABS(TAN(THEATAZ))*ABS(HOUI7)
       SLX8=HGT*ABS(TAN(THEATAZ))*ABS(HOUI8)

       IF(SLX1 > RW) SLX1=RW
       IF(SLX2 > RW) SLX2=RW
       IF(SLX3 > RW) SLX3=RW
       IF(SLX4 > RW) SLX4=RW
       IF(SLX5 > RW) SLX5=RW
       IF(SLX6 > RW) SLX6=RW
       IF(SLX7 > RW) SLX7=RW
       IF(SLX8 > RW) SLX8=RW

       SLX=(SLX1+SLX2+SLX3+SLX4+SLX5+SLX6+SLX7+SLX8)/8.
     END IF

     IF(.NOT.SHADOW) THEN                   ! no shadow effects model

       SR1=SX*(1.-ALBR)
       SGR1=SX*(1.-ALBV)
       SG1=SX*VFGS*(1.-ALBG)
       SB1=SX*VFWS*(1.-ALBB)
       SG2=SB1*ALBB/(1.-ALBB)*VFGW*(1.-ALBG)
       SB2=SG1*ALBG/(1.-ALBG)*VFWG*(1.-ALBB) + SB1*ALBB*VFWW    ! add on

     ELSEIF (TREEOPTION .ne. 1) THEN         ! shadow effects model with

       SR1=SD*(1.-ALBR)+SQ*(1.-ALBR)
       SGR1=SD*(1.-ALBV)+SQ*(1.-ALBV)
       SG1=SD*(RW-SLX)/RW*(1.-ALBG)+SQ*VFGS*(1.-ALBG)
       SB1=SD*SLX/W*(1.-ALBB)+SQ*VFWS*(1.-ALBB)
       SG2=SB1*ALBB/(1.-ALBB)*VFGW*(1.-ALBG)
       SB2=SG1*ALBG/(1.-ALBG)*VFWG*(1.-ALBB) + SB1*ALBB*VFWW         ! n
     ELSE                                    ! shadow effects model with
       ! ---------------------------------------------------------------
       ! tree module only activated under shadow case
       ! ---------------------------------------------------------------
       IF ( HTREE+RTREE .gt. ZR) THEN   ! add in urban-nbs
           FATAL_ERROR("tree crown protrude roof height, adjust tree siz
       END IF
        
       ALBGE = (1. - FVG) * ALBG + FVG * ALBVG
       XI = SLX/HGT             !  check if XI matches with offline UCM 

       ANGLE = DTREE**2. + (HGT - HTREE)**2. - RTREE**2.
       TAN1 = (RTREE * (HGT-HTREE) + DTREE * SQRT(ANGLE))/((HGT - HTREE)
       TAN2 = (-RTREE * (HGT-HTREE) + DTREE * SQRT(ANGLE))/((HGT - HTREE

       IF (THEATAZ > PI/2.) THEN  ! no SW radiation during night
         SDT = 0
         SDG = 0
         SDB = 0
       ELSEIF (XI .ge. TAN1) THEN                     ! direct SW incide
         SDT = 0
       ELSEIF (XI .ge. TAN2 .and. XI .lt. TAN1) THEN  ! tree partillay i
         SDT = SD * (RTREE * SQRT(1 + XI**2.) + DTREE - (HGT - HTREE) * 
       ELSE                                           ! XI <= tan2 in th
         SDT = SD * (2. * RTREE * SQRT(1. + XI**2.))/(2. * PI * RTREE)
       END IF
       print*, 'THEATAZ is:', THEATAZ      ! urban-nbs for testing purpo
       

       CALL SHADOW_TREE(XI, HGT, RW, HTREE, RTREE, DTREE, CHI_SHADED, ET
       ! print*, 'road weidth, building height, tree height, tree radius

       SDG = SD * (RW - CHI_SHADED + CHI_SHADED_TREE * TAU)/RW 
       SDB = SD * XI * (HGT - ETA_SHADED +ETA_SHADED_TREE * TAU)/W

       SR1 = SD * (1. - ALBR) + SQ * (1. - ALBR)       ! SAME AS NO TREE
       SGR1= SD * (1. - ALBV) + SQ * (1. - ALBV)
       SB1 = (SDB + SQ * VFWS_TREE) * (1. - ALBB)
       SB2 = (SDB + SQ * VFWS_TREE) * ALBB * VFWW_TREE * (1 - ALBB) + &
             (SDT + SQ * VFTS_TREE) * ALBT * VFWT_TREE * (1 - ALBB) + &
             (SDG + SQ * VFGS_TREE) * ALBGE* VFWG_TREE * (1 - ALBB)
       SG1 = (SDG + SQ * VFGS_TREE) * (1 - ALBG) 
       SG2 = 2. * (SDB + SQ * VFWS_TREE) * ALBB * VFGW_TREE * (1 - ALBG)
             (SDT + SQ * VFTS_TREE) * ALBT * VFGT_TREE * (1 - ALBG)
       SVG1= (SDG + SQ * VFGS_TREE) * (1 - ALBVG)
       SVG2 = 2. * (SDB + SQ * VFWS_TREE) * ALBB * VFGW_TREE * (1 - ALBV
             (SDT + SQ * VFTS_TREE) * ALBT * VFGT_TREE * (1 - ALBVG)
       ST1 = (SDT + SQ * VFTS_TREE) * (1- ALBT)
       ST2 = 2. * (SDB + SQ * VFWS_TREE) * ALBB * VFTW_TREE *(1 - ALBT) 
             (SDG + SQ * VFGS_TREE) * ALBG * VFTG_TREE * (1 - ALBT)    
     END IF

     SR=SR1    ! units: [cal/cm2/s]
     SGR=SGR1
     SG=SG1+SG2
     SVG=SVG1+SVG2	   ! urban-nbs
     SB=SB1+SB2

     IF (TREEOPTION == 1) THEN
     ST = (ST1 + ST2) * 2. * PI * RTREE * (1 - TAU)      ! unit: [cal/cm
     SLEAF = (ST / (2. * RTREE * LAI_TREE)) *697.7*60.   ! unit: [w/m/m]
     ELSE 
     ST = 0
     END IF


     IF (GROPTION ==1 .and. TREEOPTION .ne. 1) THEN
     SNET=R*FGR*SGR+R*(1.-FGR)*SR+W*SB+RW*SG+ST
     ELSEIF (TREEOPTION == 1 .and. GROPTION .ne. 1) THEN
     SNET=R*SR+W*SB+(1.-FVG)*RW*SG+FVG*RW*SVG+ST
     ELSEIF (TREEOPTION == 1 .and. GROPTION ==1) THEN
     SNET=R*FGR*SGR+R*(1.-FGR)*SR+W*SB+(1.-FVG)*RW*SG+FVG*RW*SVG+ST
     ELSE
     SNET=R*SR+W*SB+RW*SG+ST
     ENDIF


   ELSE

     SR=0.
     SG=0.
     SGR=0.
     SVG=0.
     SB=0.
     ST=0.
     SNET=0.

   END IF

!-----------------------------------------------------------------------
! Roof
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
! CHR, CDR, BETR
!-----------------------------------------------------------------------

   ! Z=ZA-ZDC
   ! BHR=LOG(Z0R/Z0HR)/0.4
   ! RIBR=(9.8*2./(TA+TRP))*(TA-TRP)*(Z+Z0R)/(UA*UA)
   ! CALL mos(XXXR,ALPHAR,CDR,BHR,RIBR,Z,Z0R,UA,TA,TRP,RHO)

   ! Alternative option for MOST using SFCDIF routine from Noah
   ! Virtual temperatures needed by SFCDIF
   T1VR = TRP* (1.0+ 0.61 * QA) 
   TH2V = (TA + ( 0.0098 * ZA)) * (1.0+ 0.61 * QA)
  
   ! note that CHR_URB contains UA (=CHR_MOS*UA)
   RLMO_URB=0.0
   IF (distributed_aerodynamics_option) THEN
     T1VC = TSP* (1.0+ 0.61 * QA)
     CALL SFCDIF_URB (ZA,Z0C,T1VC,TH2V,UA,AKANDA_URBAN,CMC_URB,CHC_URB,R
     CHC = CHC_URB / UA ! canopy bulk transfer coef.
     ALPHAC = RHO * CP * CHC_URB
     CHR = CHC * R / (R + W + RW) ! local bulk transfer coef for roof
     CHB = CHC * W / (R + W + RW) ! local bulk transfer coef for buildin
     CHG = CHC * RW / (R + W + RW) ! local bulk transfer coef for floor
     ALPHAR = RHO * CP * CHR * UA
     ALPHAB = RHO * CP * CHB * UA
     ALPHAG = RHO * CP * CHG * UA
   ELSE
   CALL SFCDIF_URB (ZA,Z0R,T1VR,TH2V,UA,AKANDA_URBAN,CMR_URB,CHR_URB,RLM
   ALPHAR =  RHO*CP*CHR_URB
   CHR=ALPHAR/RHO/CP/UA
   END IF

! Yang, 03/12/2014 -- LH for impervious roof surface  
   RAIN1 = RAIN * 0.001 /3600          ! CONVERT FROM mm/hr to m/s
   IF (IMP_SCHEME==1) then
   IF (RAIN > 1.) BETR=0.7
   ENDIF   

   IF (IMP_SCHEME==2) then
   IF (FLXHUMRP <= 0.) FLXHUMRP = 0. 
!  Compute water retention depth from previous time step 
   ! Convert kinematic water flux to evaporation in m/s: multiply flux b
   DrelR = DrelRP+(RAIN1-FLXHUMRP*RHOO/1000.)*DELT/porimp(IMPR)
!   IF (RAIN > 0. .AND. DrelR < DrelRP) DrelR = DrelRP  ! remove this li
  
   IF (DrelR <= 0.) then
   DrelR  = 0.0
   BETR	  = 0.0
   ELSEIf (DrelR <= dengimp(IMPR)) then
   BETR = DrelR/dengimp(IMPR)*porimp(IMPR)
   ELSE
   DrelR = dengimp(IMPR)
   BETR  = porimp(IMPR)   
   ENDIF

   IF ( BETR < 1.E-5 ) BETR = 0.0
   ENDIF

   IF (TS_SCHEME == 1) THEN 

!-----------------------------------------------------------------------
! TR  Solving Non-Linear Equation by Newton-Rapson
! TRL Solving Heat Equation by Tri Diagonal Matrix Algorithm  
!-----------------------------------------------------------------------
!      TSC=TRP-273.15                          
!      ES=EXP(19.482-4303.4/(TSC+243.5))        ! WMO
!      ES=6.11*10.**(TETENA*TSC/(TETENB+TSC))   ! Tetens
!      DESDT=( 6.1078*(2500.-2.4*TSC)/ &        ! Tetens
!            (0.46151*(TSC+273.15)**2.) )*10.**(7.5*TSC/(237.3+TSC)) 
!      ES=6.11*EXP((2.5*10.**6./461.51)*(TRP-273.15)/(273.15*TRP) ) ! Cl
!      DESDT=(2.5*10.**6./461.51)*ES/(TRP**2.)                      ! Cl
!      QS0R=0.622*ES/(PS-0.378*ES) 
!      DQS0RDTR = DESDT*0.622*PS/((PS-0.378*ES)**2.) 
!      DQS0RDTR = 17.269*(273.15-35.86)/((TRP-35.86)**2.)*QS0R

!    TRP=350.

     DO ITERATION=1,20

       ES=6.11*EXP( (2.5*10.**6./461.51)*(TRP-273.15)/(273.15*TRP) )
       DESDT=(2.5*10.**6./461.51)*ES/(TRP**2.)
       QS0R=0.622*ES/(PS-0.378*ES) 
       DQS0RDTR = DESDT*0.622*PS/((PS-0.378*ES)**2.) 

       RR=EPSR*(RX-SIG*(TRP**4.)/60.)
       HR=RHO*CP*CHR*UA*(TRP-TA)*100.
       ELER=RHO*EL*CHR*UA*BETR*(QS0R-QA)*100.
       G0R=AKSR*(TRP-TRL(1))/(DZR(1)/2.)

       F = SR + RR - HR - ELER - G0R

       DRRDTR = (-4.*EPSR*SIG*TRP**3.)/60.
       DHRDTR = RHO*CP*CHR*UA*100.
       DELERDTR = RHO*EL*CHR*UA*BETR*DQS0RDTR*100.
       DG0RDTR =  2.*AKSR/DZR(1)

       DFDT = DRRDTR - DHRDTR - DELERDTR - DG0RDTR 
       DTR = F/DFDT

       TR = TRP - DTR
       TRP = TR

       IF( ABS(F) < 0.000001 .AND. ABS(DTR) < 0.000001 ) EXIT

     END DO

! multi-layer heat equation model

     CALL multi_layer(num_roof_layers,BOUNDR,G0R,CAPR,AKSR,TRL,DZR,DELT,

   ELSE

     ES=6.11*EXP( (2.5*10.**6./461.51)*(TRP-273.15)/(273.15*TRP) )
     QS0R=0.622*ES/(PS-0.378*ES)        

     RR=EPSR*(RX-SIG*(TRP**4.)/60.)
     HR=RHO*CP*CHR*UA*(TRP-TA)*100.
     ELER=RHO*EL*CHR*UA*BETR*(QS0R-QA)*100.
     G0R=SR+RR-HR-ELER

     CALL force_restore(CAPR,AKSR,DELT,SR,RR,HR,ELER,TRLEND,TRP,TR)

     TRP=TR

   END IF

   FLXTHR=HR/RHO/CP/100.
   FLXHUMR=ELER/RHO/EL/100.

!-----------------------------------------------------------------------
! Green Roof
! Must use multiple layers scheme (TS_SCHEME=1)
!-----------------------------------------------------------------------
   IF (GROPTION == 1) THEN
   T1VGR = TGRP* (1.0+ 0.61 * QA) 
   RLMO_URB=0.0
   CALL SFCDIF_URB (ZA,Z0R,T1VGR,TH2V,UA,AKANDA_URBAN,CMGR_URB,CHGR_URB,
   ALPHAGR =  RHO*CP*CHGR_URB
   CHGR=ALPHAGR/RHO/CP/UA
   RUNOFF1 = 0.0
   RUNOFF2 = 0.0
   RUNOFF3 = 0.0
   SROOT   = 0.0			

   KZ = 1
   ZSOILR (KZ) = - DZGR (KZ) 
   DO KZ = 2,NGR
      ZSOILR (KZ) = - DZGR(KZ) + ZSOILR (KZ -1)
   END DO

   DO ITERATION=1,100
       KZ=1     
       ES=6.11*EXP( (2.5*10.**6./461.51)*(TGRP-273.15)/(273.15*TGRP) )
       DESDT=(2.5*10.**6./461.51)*ES/(TGRP**2.)
       QS0GR=0.622*ES/(PS-0.378*ES) 
       DQS0GRDTGR = DESDT*0.622*PS/((PS-0.378*ES)**2.) 
       EPGR=RHOO*CHGR*UA*(QS0GR-QA)   ! Potential evaporation [kg/m2/s]
       
       IF (EPGR > 0.0) THEN
       ! Direct evaporation from soil on green roof 
       CALL DIREVAP (EDIR,EPGR,SMRP(KZ),SHDFAC,SMCMAX,SMCDRY,FXEXP)     
       ! Evapotranspiration and canopy intercepted evaporation
       CALL TRANSP  (ETTR,ETR,ECR,SHDFAC,EPGR,CMCRP,CFACTR,CMCMAX,LAI,RS
                     TGRP,TA,QA,SMRP,SMCWLT,SMCREF,CPP,PS,CHGR,EPSV,DELT
                     ZSOILR,HS)
       ! Update moisture in soil layers
       CALL SMFLX   (SMRP,SMR,NGR,CMCRP,CMCR,DELT,RAIN,ZSOILR,SMCMAX,BEX
                     DWSAT,SHDFAC,CMCMAX,RUNOFF1,RUNOFF2,RUNOFF3,EDIR,EC
       else 
       DEW  = - EPGR
       RAINDR = RAIN  + DEW * 3600.
       EDIR=0.0
       ECR =0.0
       ETTR=0.0
       CALL SMFLX (SMRP,SMR,NGR,CMCRP,CMCR,DELT,RAINDR,ZSOILR,SMCMAX,BEX
                   DWSAT,SHDFAC,CMCMAX,RUNOFF1,RUNOFF2,RUNOFF3,EDIR,ECR,
       END IF
! ----------------------------------------------------------------------
! CONVERT MODELED EVAPOTRANSPIRATION FROM  M S-1  TO  KG M-2 S-1.
! ----------------------------------------------------------------------
       EDIR = EDIR  * 1000.0
       ETTR = ETTR  * 1000.0
       ECR  = ECR   * 1000.0
       ETAR = EDIR + ETTR + ECR ! [kg/m2/s]
       IF (ETAR < 1.E-20) ETAR = 0.0

       IF ( EPGR <= 0.0 ) THEN
         BETGR = 0.0
       ELSE
         BETGR = ETAR / EPGR 
       END IF   
       ELEGR= ETAR* RHO * EL /RHOO * 100 ! [cal/cm2/s] [EL is cal/g]
          
       CALL TDFCND (DF1,SMR(KZ), QUARTZ, SMCMAX )
       DF1 = DF1 * EXP(-2.0 * SHDFAC)
       RGR = EPSV*(RX-SIG*(TGRP**4.)/60.)        ! change TGRP to TA in 
       RGRR= (SGR+RGR) * 697.7 * 60. ! [cal/cm2/s]
       RCH = RHOO*CPP*CHGR
       RR1 = EPSV*(TA**4) * 6.48E-8 / (PS* CHGR) + 1.0
       IF (RAIN >  0.0) then
       RR2 = RR1 + RAIN / 3600 * 4.218E+3 / RCH
       else
       RR2 = RR1
       end if 
       YY  = TA + (RGRR / RCH - BETGR * EPGR * ELL/ RCH) / RR2  
       ZZ1 = DF1 / (-0.5 * ZSOILR (KZ) * RCH * RR2 ) + 1.0


       HGR=RHO*CP*CHGR*UA*(TGRP-TA)*100.     
       RUNOFF3 = RUNOFF3/ DELT
       RUNOFF2 = RUNOFF2+ RUNOFF3      
       G0GR    = DF1*(TGRP-TGRL(1))/(DZGR(1)/2.)/697.7/60

       FV = SGR + RGR - HGR - ELEGR - G0GR ! cgs unit
       DRRDTGR   = (-4.*EPSV*SIG*TGRP**3.)/60.
       DHRDTGR   = RHO*CP*CHGR*UA*100.
       DELERDTGR = RHO*EL*CHGR*UA*BETGR*DQS0GRDTGR*100.
       DG0RDTGR  = 2.*DF1/ DZGR(KZ) * ( 1.0 / 4.1868 ) * 1.E-4
       DFDVT = DRRDTGR - DHRDTGR - DELERDTGR - DG0RDTGR        
       DTGR = FV/DFDVT/ 6
       TGR  = TGRP - DTGR
       TGRP = TGR

       IF( ABS(FV) < 0.0001 .AND. ABS(DTGR) < 0.001 ) then
       EXIT
       ENDIF
     END DO
       ! Update temperature in soil layer
       CALL SHFLX (SSOILR,TGRL,SMR,SMCMAX,NGR,TGRP,DELT,YY,ZZ1,ZSOILR,  
                  TRLEND,ZBOT,SMCWLT,DF1,QUARTZ,CSOIL,CAPR)
   FLXTHGR=HGR/RHO/CP/100.
   FLXHUMGR=ELEGR/RHO/EL/100.
ELSE
   FLXTHGR=0.
   FLXHUMGR=0.
ENDIF

!-----------------------------------------------------------------------
!  Wall and Road 
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
!  CHC, CHB, CDB, BETB, CHG, CDG, BETG
!-----------------------------------------------------------------------

   ! Z=ZA-ZDC
   ! BHC=LOG(Z0C/Z0HC)/0.4
   ! RIBC=(9.8*2./(TA+TCP))*(TA-TCP)*(Z+Z0C)/(UA*UA)
   !
   ! CALL mos(XXXC,ALPHAC,CDC,BHC,RIBC,Z,Z0C,UA,TA,TCP,RHO)
   ! Virtual temperatures needed by SFCDIF routine from Noah

   IF (.not. distributed_aerodynamics_option) THEN

   T1VC = TCP* (1.0+ 0.61 * QA) 
   RLMO_URB=0.0
   CALL SFCDIF_URB(ZA,Z0C,T1VC,TH2V,UA,AKANDA_URBAN,CMC_URB,CHC_URB,RLMO
   ALPHAC =  RHO*CP*CHC_URB

   IF (CH_SCHEME == 1) THEN 

     Z=ZDC
     BHB=LOG(Z0B/Z0HB)/0.4
     BHG=LOG(Z0G/Z0HG)/0.4
     RIBB=(9.8*2./(TCP+TBP))*(TCP-TBP)*(Z+Z0B)/(UC*UC)
     RIBG=(9.8*2./(TCP+TGP))*(TCP-TGP)*(Z+Z0G)/(UC*UC)

     CALL mos(XXXB,ALPHAB,CDB,BHB,RIBB,Z,Z0B,UC,TCP,TBP,RHO)
     CALL mos(XXXG,ALPHAG,CDG,BHG,RIBG,Z,Z0G,UC,TCP,TGP,RHO)

   ELSE

     ALPHAB=RHO*CP*(6.15+4.18*UC)/1200.
     IF(UC > 5.) ALPHAB=RHO*CP*(7.51*UC**0.78)/1200.
     ALPHAG=RHO*CP*(6.15+4.18*UC)/1200.
     IF(UC > 5.) ALPHAG=RHO*CP*(7.51*UC**0.78)/1200.

   END IF

   CHC=ALPHAC/RHO/CP/UA
   CHB=ALPHAB/RHO/CP/UC
   CHG=ALPHAG/RHO/CP/UC
   END IF

!Yang 10/10/2013 -- LH from impervious wall and ground
 IF (IMP_SCHEME==1) then
   BETB=0.0
   IF(RAIN > 1.) BETG=0.7
 ENDIF

 IF (IMP_SCHEME==2) then
   IF (FLXHUMBP <= 0.) FLXHUMBP = 0. 
   IF (FLXHUMGP <= 0.) FLXHUMGP = 0. 
! Compute water retention from previous time step for wall and ground
  DrelB = DrelBP+(RAIN1-FLXHUMBP*RHOO/1000.)*DELT/porimp(IMPB)
 !   IF (RAIN > 0. .AND. DrelB < DrelBP) DrelB = DrelBP ! remove this li
  DrelG = DrelGP+(RAIN1-FLXHUMGP*RHOO/1000.)*DELT/porimp(IMPG)
 !   IF (RAIN > 0. .AND. DrelG < DrelGP) DrelG = DrelGP ! remove this li
  
  IF (DrelB <= 0.) then
  DrelB   = 0.0
  BETB    = 0.0
  ELSEIf (DrelB <= dengimp(IMPB)) then
  BETB  = DrelB/dengimp(IMPB)*porimp(IMPB) 
  ELSE
  DrelB = dengimp(IMPB)
  BETB = porimp(IMPB) 
  ENDIF

  IF (DrelG <= 0.) then
  DrelG   = 0.0
  BETG    = 0.0
  ELSEIf (DrelG <= dengimp(IMPG)) then
  BETG  = DrelG/dengimp(IMPG)*porimp(IMPG) 
  ELSE
  DrelG = dengimp(IMPG)
  BETG  = porimp(IMPG) 
  ENDIF

  if ( BETG < 1.E-5 ) BETG = 0.0
  if ( BETB < 1.E-5 ) BETB = 0.0
 
ENDIF

!-----------------------------------------------------------------------
! ENERGY BUDGET WITHOUT URBAN TREE 
																   
!-----------------------------------------------------------------------
   IF (TREEOPTION .ne. 1) THEN
 
     IF (TS_SCHEME == 1) THEN
     !------------------------------------------------------------------
     !  TB, TG  Solving Non-Linear Simultaneous Equation by Newton-Rapso
     !  TBL,TGL Solving Heat Equation by Tri Diagonal Matrix Algorithm  
     !------------------------------------------------------------------
     DO ITERATION=1,20

       ES=6.11*EXP( (2.5*10.**6./461.51)*(TBP-273.15)/(273.15*TBP) ) 
       DESDT=(2.5*10.**6./461.51)*ES/(TBP**2.)
       QS0B=0.622*ES/(PS-0.378*ES) 
       DQS0BDTB=DESDT*0.622*PS/((PS-0.378*ES)**2.)

       ES=6.11*EXP( (2.5*10.**6./461.51)*(TGP-273.15)/(273.15*TGP) ) 
       DESDT=(2.5*10.**6./461.51)*ES/(TGP**2.)
       QS0G=0.622*ES/(PS-0.378*ES)        
       DQS0GDTG=DESDT*0.622*PS/((PS-0.378*ES)**2.) 

       RG1=EPSG*( RX*VFGS          &
       +EPSB*VFGW*SIG*TBP**4./60.  &
       -SIG*TGP**4./60. )

       RB1=EPSB*( RX*VFWS         &
       +EPSG*VFWG*SIG*TGP**4./60. &
       +EPSB*VFWW*SIG*TBP**4./60. &
       -SIG*TBP**4./60. )

       RG2=EPSG*( (1.-EPSB)*(1.-SVF)*VFWS*RX                  &
       +(1.-EPSB)*(1.-SVF)*VFWG*EPSG*SIG*TGP**4./60.          &
       +EPSB*(1.-EPSB)*(1.-SVF)*(1.-2.*VFWS)*SIG*TBP**4./60. )

       RB2=EPSB*( (1.-EPSG)*VFWG*VFGS*RX                          &
       +(1.-EPSG)*EPSB*VFGW*VFWG*SIG*(TBP**4.)/60.                &
       +(1.-EPSB)*VFWS*(1.-2.*VFWS)*RX                            &
       +(1.-EPSB)*VFWG*(1.-2.*VFWS)*SIG*EPSG*TGP**4./60.     &
       +EPSB*(1.-EPSB)*(1.-2.*VFWS)*(1.-2.*VFWS)*SIG*TBP**4./60. )

       RG=RG1+RG2
       RB=RB1+RB2

       DRBDTB1=EPSB*(4.*EPSB*SIG*TB**3.*VFWW-4.*SIG*TB**3.)/60.
       DRBDTG1=EPSB*(4.*EPSG*SIG*TG**3.*VFWG)/60.
       DRBDTB2=EPSB*(4.*(1.-EPSG)*EPSB*SIG*TB**3.*VFGW*VFWG &
               +4.*EPSB*(1.-EPSB)*SIG*TB**3.*VFWW*VFWW)/60.
       DRBDTG2=EPSB*(4.*(1.-EPSB)*EPSG*SIG*TG**3.*VFWG*VFWW)/60.

       DRGDTB1=EPSG*(4.*EPSB*SIG*TB**3.*VFGW)/60.
       DRGDTG1=EPSG*(-4.*SIG*TG**3.)/60.
       DRGDTB2=EPSG*(4.*EPSB*(1.-EPSB)*SIG*TB**3.*VFWW*VFGW)/60.
       DRGDTG2=EPSG*(4.*(1.-EPSB)*EPSG*SIG*TG**3.*VFWG*VFGW)/60.

       DRBDTB=DRBDTB1+DRBDTB2
       DRBDTG=DRBDTG1+DRBDTG2
       DRGDTB=DRGDTB1+DRGDTB2
       DRGDTG=DRGDTG1+DRGDTG2

       IF (distributed_aerodynamics_option) THEN
         HB=RHO*CP*CHB*UA*(TBP-TA)*100.
         HG=RHO*CP*CHG*UA*(TGP-TA)*100.

         DHBDTB=RHO*CP*CHB*UA*100.
         DHBDTG=0.
         DHGDTG=RHO*CP*CHG*UA*100.
         DHGDTB=0.

         ELEB=RHO*EL*CHB*UA*BETB*(QS0B-QA)*100.
         ELEG=RHO*EL*CHG*UA*BETG*(QS0G-QA)*100.

         DELEBDTB=RHO*EL*CHB*UA*BETB*DQS0BDTB*100.
         DELEBDTG=0.
         DELEGDTG=RHO*EL*CHG*UA*BETG*DQS0GDTG*100.
         DELEGDTB=0.
       ELSE
       HB=RHO*CP*CHB*UC*(TBP-TCP)*100.
       HG=RHO*CP*CHG*UC*(TGP-TCP)*100.

       DTCDTB=W*ALPHAB/(RW*ALPHAC+RW*ALPHAG+W*ALPHAB)       
       DTCDTG=RW*ALPHAG/(RW*ALPHAC+RW*ALPHAG+W*ALPHAB)

       DHBDTB=RHO*CP*CHB*UC*(1.-DTCDTB)*100.
       DHBDTG=RHO*CP*CHB*UC*(0.-DTCDTG)*100.
       DHGDTG=RHO*CP*CHG*UC*(1.-DTCDTG)*100.
       DHGDTB=RHO*CP*CHG*UC*(0.-DTCDTB)*100.

       ELEB=RHO*EL*CHB*UC*BETB*(QS0B-QCP)*100.
       ELEG=RHO*EL*CHG*UC*BETG*(QS0G-QCP)*100.

       DQCDTB=W*ALPHAB*BETB*DQS0BDTB/(RW*ALPHAC+RW*ALPHAG*BETG+W*ALPHAB*
       DQCDTG=RW*ALPHAG*BETG*DQS0GDTG/(RW*ALPHAC+RW*ALPHAG*BETG+W*ALPHAB

       DELEBDTB=RHO*EL*CHB*UC*BETB*(DQS0BDTB-DQCDTB)*100.
       DELEBDTG=RHO*EL*CHB*UC*BETB*(0.-DQCDTG)*100.
       DELEGDTG=RHO*EL*CHG*UC*BETG*(DQS0GDTG-DQCDTG)*100.
       DELEGDTB=RHO*EL*CHG*UC*BETG*(0.-DQCDTB)*100.
       ENDIF

       G0B=AKSB*(TBP-TBL(1))/(DZB(1)/2.)
       G0G=AKSG*(TGP-TGL(1))/(DZG(1)/2.)

       DG0BDTB=2.*AKSB/DZB(1)
       DG0BDTG=0.
       DG0GDTG=2.*AKSG/DZG(1)
       DG0GDTB=0.

       F = SB + RB - HB - ELEB - G0B
       FX = DRBDTB - DHBDTB - DELEBDTB - DG0BDTB 
       FY = DRBDTG - DHBDTG - DELEBDTG - DG0BDTG

       GF = SG + RG - HG - ELEG - G0G
       GX = DRGDTB - DHGDTB - DELEGDTB - DG0GDTB
       GY = DRGDTG - DHGDTG - DELEGDTG - DG0GDTG 

       DTB =  (GF*FY-F*GY)/(FX*GY-GX*FY)
       DTG = -(GF+GX*DTB)/GY
       
       TB = TBP + DTB
       TG = TGP + DTG

       TBP = TB
       TGP = TG

       IF (distributed_aerodynamics_option) THEN
         DTC = 0.0
       ELSE 
       TC1=RW*ALPHAC+RW*ALPHAG+W*ALPHAB
       TC2=RW*ALPHAC*TA+RW*ALPHAG*TGP+W*ALPHAB*TBP
       TC=TC2/TC1

       QC1=RW*ALPHAC+RW*ALPHAG*BETG+W*ALPHAB*BETB
       QC2=RW*ALPHAC*QA+RW*ALPHAG*BETG*QS0G+W*ALPHAB*BETB*QS0B
       QC=QC2/QC1

       DTC=TCP - TC
       TCP=TC
       QCP=QC
       END IF

       IF( ABS(F) < 0.000001 .AND. ABS(DTB) < 0.000001 &
        .AND. ABS(GF) < 0.000001 .AND. ABS(DTG) < 0.000001 &
        .AND. ABS(DTC) < 0.000001) EXIT

     END DO

	 CALL multi_layer(num_wall_layers,BOUNDB,G0B,CAPB,AKSB,TBL,DZB,DELT,TBL

     CALL multi_layer(num_road_layers,BOUNDG,G0G,CAPG,AKSG,TGL,DZG,DELT,
   ELSE

!-----------------------------------------------------------------------
!  TB, TG  by Force-Restore Method 
!-----------------------------------------------------------------------

       ES=6.11*EXP((2.5*10.**6./461.51)*(TBP-273.15)/(273.15*TBP) )
       QS0B=0.622*ES/(PS-0.378*ES)       

       ES=6.11*EXP((2.5*10.**6./461.51)*(TGP-273.15)/(273.15*TGP) )
       QS0G=0.622*ES/(PS-0.378*ES)        

       RG1=EPSG*( RX*VFGS             &
       +EPSB*VFGW*SIG*TBP**4./60.     &
       -SIG*TGP**4./60. )

       RB1=EPSB*( RX*VFWS &
       +EPSG*VFWG*SIG*TGP**4./60. &
       +EPSB*VFWW*SIG*TBP**4./60. &
       -SIG*TBP**4./60. )

       RG2=EPSG*( (1.-EPSB)*(1.-SVF)*VFWS*RX                   &
       +(1.-EPSB)*(1.-SVF)*VFWG*EPSG*SIG*TGP**4./60.           &
       +EPSB*(1.-EPSB)*(1.-SVF)*(1.-2.*VFWS)*SIG*TBP**4./60. )

       RB2=EPSB*( (1.-EPSG)*VFWG*VFGS*RX                          &
       +(1.-EPSG)*EPSB*VFGW*VFWG*SIG*(TBP**4.)/60.                &
       +(1.-EPSB)*VFWS*(1.-2.*VFWS)*RX                            &
       +(1.-EPSB)*VFWG*(1.-2.*VFWS)*SIG*EPSG*TGP**4./60.     &
       +EPSB*(1.-EPSB)*(1.-2.*VFWS)*(1.-2.*VFWS)*SIG*TBP**4./60. )

       RG=RG1+RG2
       RB=RB1+RB2

       HB=RHO*CP*CHB*UC*(TBP-TCP)*100.
       ELEB=RHO*EL*CHB*UC*BETB*(QS0B-QCP)*100.
       G0B=SB+RB-HB-ELEB

       HG=RHO*CP*CHG*UC*(TGP-TCP)*100.
       ELEG=RHO*EL*CHG*UC*BETG*(QS0G-QCP)*100.
       G0G=SG+RG-HG-ELEG

       CALL force_restore(CAPB,AKSB,DELT,SB,RB,HB,ELEB,TBLEND,TBP,TB)
       CALL force_restore(CAPG,AKSG,DELT,SG,RG,HG,ELEG,TGLEND,TGP,TG)

       TBP=TB
       TGP=TG

       TC1=RW*ALPHAC+RW*ALPHAG+W*ALPHAB
       TC2=RW*ALPHAC*TA+RW*ALPHAG*TGP+W*ALPHAB*TBP
       TC=TC2/TC1

       QC1=RW*ALPHAC+RW*ALPHAG*BETG+W*ALPHAB*BETB
       QC2=RW*ALPHAC*QA+RW*ALPHAG*BETG*QS0G+W*ALPHAB*BETB*QS0B
       QC=QC2/QC1

       TCP=TC
       QCP=QC

     END IF

   ELSE
   !--------------------------------------------------------------------
   ! ENERGY BUDGET WITH URBAN TREE (urban-nbs)																					   
   ! NEW VARIABLES: 
   ! BHVG,Z0VG,Z0HVG,RIBVG,TVGP,XXXVG,ALPHAVG,CDVG,CHVG,SRUN1,SRUN2,SRUN
   ! QS0VG,DQS0VGDTVG,QS0T,DQS0TDTT,EPVG,EDIRG,ETTG,ETG,ECG,LAI_VEG,NVG,
   ! EPSGE,EMITW,EMITG,EMITT,RVG1,RVG2,RVG,RT1,RT2,RT,RLEAF,
   ! DRBDTVG1,DRBDTVG2,DRBDTT1,DRBDTT2,DRGDTVG1,DRGDTVG2,DRGDTT1,DRGDTT2
   ! DRVGDTG1,DRVGDTG2,DRVGDTT1,DRVGDTT2,DRTDTB1,DRTDTB2,DRTDTG1,DRTDTG2
   ! DRBDTVG,DRBDTT,DRGDTVG,DRGDTT,DRVGDTB,DRVGDTG,DRVGDTVG,DRVGDTT,DRTD
   ! HVG,HT,RA_LEAF,ALPHAT,DLEAF,
   ! W2,RS_LEAF,ELET,SROOT,
   ! MIX,DMIX,QSAT,DQSAT,ESAT,D,DD,FE,DFE,DRS_LEAF,S,M,KK,L,N,DELEBDTVG,
   ! DELEVGDTVG,DELEVGDTT,DELETDTB,DELETDTG,DELETDTVG,DELETDTT,DTCDTVG,D
   ! DHTDTB,DHTDTG,DHTDTVG,DHTDTT,DQCDTVG,DQCDTT,ELEVG,KVG,G0VG,DG0BDTVG
   ! WF,A,B,C,D,E,F,GG,H,VGF,I,J,KK,L,M,N,O,P,CHARA,RVGT,CAPVG,TVGL,SSOI
   ! TGEP,QS0GE,ALPHAGE,FLXTHVG,FLXHUMVG,FLXTHT,FLXHUMT
   !--------------------------------------------------------------------

    IF (TS_SCHEME == 1) THEN

      ! ------------ FIRST CALCULATE CHVG, CDVG, BETVG----------
      IF (CH_SCHEME == 1) THEN                    ! calculate heat excha
         Z=ZDC
         BHVG=LOG(Z0VG/Z0HVG)/0.4
         RIBVG=(9.8*2/(TCP+TVGP))*(TCP-TVGP)*(Z+Z0VG)/(UC*UC)
         CALL mos(XXXVG,ALPHAVG,CDVG,BHVG,RIBVG,Z,Z0VG,UC,TCP,TVGP,RHO)
      ELSE
         ALPHAVG=RHO*CP*(6.15+4.18*UC)/1200
         IF(UC > 5) ALPHAVG=RHO*CP*(7.51*UC**0.78)/1200
      END IF
      CHVG=ALPHAVG/RHO/CP/UC

      SRUN1 = 0.0                                 ! mainly following gre
      SRUN2 = 0.0
      SRUN3 = 0.0

      DZVG = DZGR                                 ! set identical green 
      KZ = 1
      ZSOILG (KZ) = - DZVG (KZ)                   ! dz: (positive) depth
      DO KZ = 2,NVG                               ! nvg: total layer of 
         ZSOILG (KZ) = - DZVG(KZ) + ZSOILG (KZ -1)
      END DO

      IF (TTscheme .eq. 0 ) THEN   ! Option1: residual approach / diagno
         TTP = TCP 
      ELSEIF (TTscheme .eq. 1 ) THEN  ! Option2:  resistance approach / 
         TTP = TT        
      ENDIF		

      ES=6.11*EXP( (2.5*10**6/461.51)*(TTP-273.15)/(273.15*TTP) )       
      QS0T=0.622*ES/(PS-0.378*ES)   
      RA_LEAF = 58 * (LAI_TREE**0.56) * SQRT(DLEAF/UC) 

      ! Option1: mid-layer approach
      !W2 = 0.5 * (SMG(NVG/2-1) + SMG(NVG/2))   
      
      ! Option2:  weighted averaged approach
      W2_num = 0.0
      W2_den = 0.0
      DO K = 1, 3
         W2_num = W2_num + SMG(K) * DZVG(K)
         W2_den = W2_den + DZVG(K)
      END DO
      W2 = W2_num / W2_den

      CALL STOMATAL(RS_LEAF, RSMIN, SLEAF, LAI_TREE, W2, SMCWLT, SMCMAX,

      DO ITERATION=1,100

         TBP = MAX(223.15, MIN(353.15, TBP))
         TGP = MAX(223.15, MIN(353.15, TGP))
         TVGP = MAX(223.15, MIN(353.15, TVGP))
		 
         KZ=1     
         ES=6.11*EXP( (2.5*10**6/461.51)*(TVGP-273.15)/(273.15*TVGP) )
         DESDT=(2.5*10**6/461.51)*ES/(TVGP**2)
         QS0VG=0.622*ES/(PS-0.378*ES) 
         DQS0VGDTVG = DESDT*0.622*PS/((PS-0.378*ES)**2) 
         EPVG=RHOO*CHVG*UC*(QS0VG-QCP)
		 
         SMGP = MAX(SMGP, SMCWLT) !urban-nbs
         SMGP = MIN(SMGP, SMCMAX)

         VFAC = 1.0 - EXP(-0.52 * LAI_VEG)           ! following Phenolo
         IF (EPVG > 0.0) THEN 
            CALL DIREVAP (EDIRG,EPVG,SMGP(KZ),VFAC,SMCMAX,SMCDRY,FXEXP) 
            CALL TRANSP  (ETTG,ETG,ECG,VFAC,EPVG,CMCGP,CFACTR,CMCMAX,LAI
                         TVGP,TCP,QCP,SMGP,SMCWLT,SMCREF,CPP,PS,CHVG,EPS
                           ZSOILG,HS) 
            CALL SMFLX   (SMGP,SMG,NVG,CMCGP,CMCG,DELT,RAIN,ZSOILG,SMCMA
                           DWSAT,VFAC,CMCMAX,SRUN1,SRUN2,SRUN3,EDIRG,ECG
         ELSE
            DEW  = - EPVG
            RAINDR = RAIN  + DEW * 3600
            EDIRG=0.0     
            ECG =0.0
            ETTG=0.0
            CALL SMFLX (SMGP,SMG,NVG,CMCGP,CMCG,DELT,RAINDR,ZSOILG,SMCMA
                        DWSAT,VFAC,CMCMAX,SRUN1,SRUN2,SRUN3,EDIRG,ECG,ET
         END IF

         SMG = MAX(SMG, SMCWLT)   
         SMG = MIN(SMG, SMCMAX)
		 
         EDIRG = EDIRG  * 1000
         ETTG  = ETTG   * 1000
         ECG   = ECG    * 1000
         ETAG  = EDIRG  + ETTG + ECG  ! unit: converted from m/s to kg/m
         IF (ETAG < 1.E-20) ETAG = 0
         IF ( EPVG <= 0 ) THEN
            BETVG = 0
         ELSE
            BETVG = ETAG / EPVG
         END IF 


         ES=6.11*EXP( (2.5*10**6/461.51)*(TBP-273.15)/(273.15*TBP) ) 
         DESDT=(2.5*10**6/461.51)*ES/(TBP**2)
         QS0B=0.622*ES/(PS-0.378*ES) 
         DQS0BDTB=DESDT*0.622*PS/((PS-0.378*ES)**2)

         ES=6.11*EXP( (2.5*10**6/461.51)*(TGP-273.15)/(273.15*TGP) ) 
         DESDT=(2.5*10**6/461.51)*ES/(TGP**2)
         QS0G=0.622*ES/(PS-0.378*ES)        
         DQS0GDTG=DESDT*0.622*PS/((PS-0.378*ES)**2)    

         ES=6.11*EXP( (2.5*10**6/461.51)*(TTP-273.15)/(273.15*TTP) )    
         QS0T=0.622*ES/(PS-0.378*ES)   
         EPSGE   = (1 - FVG) * EPSG + FVG * EPSVG
         
	      
         EMITW = EPSB * SIG * TBP**4./60
         EMITG = EPSGE* SIG * TGEP**4./60
         EMITT = EPST * SIG * TTP**4./60

         RG1 = EPSG * (RX * VFGS_TREE + 2 * EMITW * VFGW_TREE + &
               EMITT * VFGT_TREE -  &
               SIG * TGP**4./60)

         RVG1= EPSVG * (RX * VFGS_TREE + 2 * EMITW * VFGW_TREE + &
               EMITT * VFGT_TREE -  &
               SIG * TVGP**4./60)

         RB1 = EPSB * (RX * VFWS_TREE + EMITW * VFWW_TREE + &
               EMITG * VFWG_TREE + EMITT * VFWT_TREE - &
               SIG * TBP**4./60)

         RG2 = EPSG * ((2 * (RX * VFWS_TREE + EMITW * VFWW_TREE + &
               EMITG * VFWG_TREE + EMITT * VFWT_TREE) * (1 - EPSB) * VFG
               ((RX * VFTS_TREE + 2 * EMITW * VFTW_TREE + &
               EMITG * VFTG_TREE) * (1 - EPST) * VFGT_TREE))

         RVG2= EPSVG * ((2 * (RX * VFWS_TREE + EMITW * VFWW_TREE + &
               EMITG * VFWG_TREE + EMITT * VFWT_TREE) * (1 - EPSB) * VFG
               ((RX * VFTS_TREE + 2 * EMITW * VFTW_TREE + &
               EMITG * VFTG_TREE) * (1 - EPST) * VFGT_TREE))

         RB2 = EPSB * (((RX * VFGS_TREE + 2 * EMITW * VFGW_TREE + &
               EMITT * VFGT_TREE) * (1 - EPSGE) * VFWG_TREE) + &
               ((RX * VFWS_TREE + EMITW * VFWW_TREE + EMITG * VFWG_TREE 
               EMITT * VFWT_TREE) * (1 - EPSB) * VFWW_TREE) + &
               ((RX * VFTS_TREE + 2 * EMITW * VFTW_TREE + &
               EMITG * VFTG_TREE) * (1 - EPST) * VFWT_TREE))

         RT1 = EPST * (RX * VFTS_TREE + 2 * EMITW * VFTW_TREE + &
               EMITG * VFTG_TREE) - EMITT

         RT2 = EPST * ((2 * (RX * VFWS_TREE + EMITW * VFWW_TREE + &
               EMITG * VFWG_TREE + EMITT * VFWT_TREE) * (1 - EPSB) * VFT
               ((RX * VFGS_TREE + 2 * EMITW * VFGW_TREE + &
               EMITT * VFGT_TREE) * (1 - EPSGE) * VFTG_TREE))

         RG = RG1 + RG2   ! Note: unit as cal/cm2/s
         RB = RB1 + RB2   ! Note: unit as cal/cm2/s
         RVG= RVG1+RVG2   ! Note: unit as cal/cm2/s
         RT = RT1 + RT2   ! Note: unit as cal/cm2/s
         RLEAF =  RT * (2 * PI * RTREE * (1-TAU))/(2 * RTREE * LAI_TREE)


         DRBDTB1 = EPSB * (4 * EPSB * SIG * TB**3 * VFWW_TREE - 4 * SIG 
         DRBDTG1 = EPSB * (4 * EPSGE* SIG * TGE**3* VFWG_TREE * (1 - FVG
         DRBDTVG1= EPSB * (4 * EPSGE* SIG * TGE**3* VFWG_TREE * FVG)/60
         DRBDTB2 = EPSB * (8 * EPSB * SIG * TB**3 * VFGW_TREE * (1 - EPS
                           4 * EPSB * SIG * TB**3 * VFWW_TREE * (1 - EPS
                           8 * EPSB * SIG * TB**3 * VFTW_TREE * (1 - EPS
         DRBDTG2 = EPSB * (4 * EPSGE* SIG * TGE**3* VFWG_TREE * (1 - FVG
                           4 * EPSGE* SIG * TGE**3* VFTG_TREE * (1 - FVG
         DRBDTVG2= EPSB * (4 * EPSGE* SIG * TGE**3* VFWG_TREE * FVG * (1
                           4 * EPSGE* SIG * TGE**3* VFTG_TREE * FVG * (1


         DRGDTB1 = EPSG * (8 * EPSB * SIG * TB**3 * VFGW_TREE)/60
         DRGDTG1 = EPSG * (-4 * SIG * TG**3)/60
         DRGDTVG1= 0
         DRGDTB2 = EPSG * (8 * EPSB * SIG * TB**3 * VFWW_TREE * (1- EPSB
                           8 * EPSB * SIG * TB**3 * VFTW_TREE * (1- EPST
         DRGDTG2 = EPSG * (8 * EPSGE* SIG * TGE**3* (1 - FVG)* VFWG_TREE
                           4 * EPSGE* SIG * TGE**3* (1 - FVG)* VFTG_TREE
         DRGDTVG2= EPSG * (8 * EPSGE* SIG * TGE**3* FVG * VFWG_TREE  * (
                           4 * EPSGE* SIG * TGE**3* FVG * VFTG_TREE  * (


         DRVGDTB1 = EPSVG * (8 * EPSB * SIG * TB**3 * VFGW_TREE)/60
         DRVGDTG1 = 0
         DRVGDTVG1= EPSVG * (-4* SIG  * TVG**3)/60
         DRVGDTB2 = EPSVG * (8 * EPSB * SIG * TB**3 * VFWW_TREE * (1- EP
                             8 * EPSB * SIG * TB**3 * VFTW_TREE * (1- EP
         DRVGDTG2 = EPSVG * (8 * EPSGE* SIG * TGE**3* (1 - FVG)* VFWG_TR
                             4 * EPSGE* SIG * TGE**3* (1 - FVG)* VFTG_TR
         DRVGDTVG2= EPSVG * (8 * EPSGE* SIG * TGE**3* FVG * VFWG_TREE  *
                             4 * EPSGE* SIG * TGE**3* FVG * VFTG_TREE  *


         DRBDTB   =  DRBDTB1  + DRBDTB2
         DRBDTG   =  DRBDTG1  + DRBDTG2
         DRBDTVG  =  DRBDTVG1 + DRBDTVG2
         DRGDTB   =  DRGDTB1  + DRGDTB2
         DRGDTG   =  DRGDTG1  + DRGDTG2
         DRGDTVG  =  DRGDTVG1 + DRGDTVG2
         DRVGDTB  =  DRVGDTB1 + DRVGDTB2
         DRVGDTG  =  DRVGDTG1 + DRVGDTG2
         DRVGDTVG =  DRVGDTVG1+ DRVGDTVG2

         HB=RHO*CP*CHB*UC*(TBP-TCP)*100          ! Note: unit [cal/cm2/s
         HG=RHO*CP*CHG*UC*(TGP-TCP)*100          ! Note: unit [cal/cm2/s
         HVG=RHO*CP*CHVG*UC*(TVGP-TCP)*100       ! Note: unit [cal/cm2/s


         ELEB=RHO*EL*CHB*UC*BETB*(QS0B-QCP)*100   ! Note: unit [cal/cm2/
         ELEG=RHO*EL*CHG*UC*BETG*(QS0G-QCP)*100   ! Note: unit [cal/cm2/

         
         CALL LELEAF(ELET, SLEAF, RLEAF, RA_LEAF, RS_LEAF, RHOO, TCP, QC

         AVAILABLE_WATER_SUM = 0.0
         DO K = 1, 3
            AVAILABLE_WATER_SUM = AVAILABLE_WATER_SUM + ((SMG(K)-SMCWLT)
         END DO

         IF ((RTREE > 0.) .AND. (LAI_TREE > 0.)) THEN
            POTENTIAL_ELET = (ELL * 1000 * AVAILABLE_WATER_SUM * FVG * R
                              (2.0 * RTREE * LAI_TREE)                  
         ELSE
            POTENTIAL_ELET = 0.0
         END IF
         ELET = MIN(POTENTIAL_ELET, ELET)    ! unit: W/m2

         CALL ROOT_UPTAKE(SROOT, NVG, SMG, SMCMAX, SMCDRY, RTREE_M, LAI_
         SROOTP = SROOT ! update root water uptake (urban-nbs)
     

         IF (TTscheme .eq. 0 ) THEN       ! Option1: residual approach /
            HT = (SLEAF + RLEAF - ELET - (TT - TTP)/DELT*640) * (1/697.7
         ELSEIF (TTscheme .eq. 1 ) THEN   ! Option2:  resistance approac
            ALPHAT = (RHO * CP * 100) / (1.274 * RA_LEAF)        ! unit 
            HT = ALPHAT * (TTP - TCP)	       
         ENDIF	


         DTCDTB = (W  * ALPHAB)/(RW * ALPHAC + RW * FVG * ALPHAVG + RW *
         DTCDTG = (RW * ALPHAG * (1 - FVG))/(RW * ALPHAC + RW * FVG * AL
         DTCDTVG= (RW * ALPHAVG * FVG)/(RW * ALPHAC + RW * FVG * ALPHAVG
         ! ALPHAs in the unit of cal/cm2/s/K 
		 
		 
         DHBDTB=RHO*CP*CHB*UC*(1-DTCDTB)*100
         DHBDTG=RHO*CP*CHB*UC*(0-DTCDTG)*100
         DHBDTVG=RHO*CP*CHB*UC*(0-DTCDTVG)*100
         DHGDTB=RHO*CP*CHG*UC*(0-DTCDTB)*100
         DHGDTG=RHO*CP*CHG*UC*(1-DTCDTG)*100
         DHGDTVG=RHO*CP*CHG*UC*(0-DTCDTVG)*100
         DHVGDTB=RHO*CP*CHVG*UC*(0-DTCDTB)*100
         DHVGDTG=RHO*CP*CHVG*UC*(0-DTCDTG)*100
         DHVGDTVG=RHO*CP*CHVG*UC*(1-DTCDTVG)*100

         den_qc = W * ALPHAB * BETB + RW * (1 - FVG) * ALPHAG * BETG + R
         DQCDTB=W*ALPHAB*BETB*DQS0BDTB/den_qc 
         DQCDTG=RW * (1 - FVG) * ALPHAG * BETG * DQS0GDTG/den_qc 							
         ! DQCDTVG=0 ! no QS0VG in QC2
		   DQCDTVG=RW * FVG * ALPHAVG * BETVG * DQS0VGDTVG/den_qc

         DELEBDTB=RHO*EL*CHB*UC*BETB*(DQS0BDTB-DQCDTB)*100
         DELEBDTG=RHO*EL*CHB*UC*BETB*(0-DQCDTG)*100
         DELEBDTVG=RHO*EL*CHB*UC*BETB*(0-DQCDTVG)*100
         DELEGDTB=RHO*EL*CHG*UC*BETG*(0-DQCDTB)*100
         DELEGDTG=RHO*EL*CHG*UC*BETG*(DQS0GDTG-DQCDTG)*100
         DELEGDTVG=RHO*EL*CHG*UC*BETG*(0-DQCDTVG)*100
         DELEVGDTB=RHO*EL*CHVG*UC*BETVG*(0-DQCDTB)*100
         DELEVGDTG=RHO*EL*CHVG*UC*BETVG*(0-DQCDTG)*100
         DELEVGDTVG=RHO*EL*CHVG*UC*BETVG*(DQS0VGDTVG-DQCDTVG)*100

		 
         ELEVG = ETAG * EL * 0.1        ! unit: cal/cm2/s

         G0B=AKSB*(TBP-TBL(1))/(DZB(1)/2)  ! unit: cal/cm2/s
         G0G=AKSG*(TGP-TGL(1))/(DZG(1)/2)

         CALL TDFCND (KVG,SMG(KZ), QUARTZ, SMCMAX )
         !KVG = KVG * EXP(-2.0 * VFAC)                      ! comment th
         G0VG= KVG * (TVGP-TVGL(1))/(DZVG(1)/2.)/697.7/60   ! unit: cal/


         DG0BDTB = 2 * AKSB/DZB(1)
         DG0BDTG = 0
         DG0BDTVG = 0
         DG0GDTB = 0
         DG0GDTG = 2 * AKSG/DZG(1)
         DG0GDTVG = 0
         DG0VGDTB = 0
         DG0VGDTG = 0
         DG0VGDTVG = 2 * KVG/DZVG(1)/697.7/60

         WF  = SB + RB - HB - ELEB - G0B
         A = DRBDTB - DHBDTB - DELEBDTB - DG0BDTB 
         B = DRBDTG - DHBDTG - DELEBDTG - DG0BDTG
         C = DRBDTVG - DHBDTVG - DELEBDTVG - DG0BDTVG

         GF = SG + RG - HG - ELEG - G0G
         E = DRGDTB - DHGDTB - DELEGDTB - DG0GDTB
         FF= DRGDTG - DHGDTG - DELEGDTG - DG0GDTG 
         GG = DRGDTVG - DHGDTVG - DELEGDTVG - DG0GDTVG 

         VGF = SVG + RVG - HVG - ELEVG - G0VG
         I = DRVGDTB - DHVGDTB - DELEVGDTB - DG0VGDTB
         J = DRVGDTG - DHVGDTG - DELEVGDTG - DG0VGDTG 
         KK = DRVGDTVG - DHVGDTVG - DELEVGDTVG - DG0VGDTVG 


         det_scale = MAX(1.0D0, ABS(A), ABS(B), ABS(C), ABS(E), ABS(FF),
                         ABS(I), ABS(J), ABS(KK))
         det_tol = 1.0D-12 * det_scale**3
         det = A*(FF*KK-GG*J)-B*(E*KK-GG*I)+C*(E*J-FF*I)
         A_use = A
         FF_use = FF
         KK_use = KK
         relax = 1.0D0
         max_step = 5.0
         
         ! Near-singular check: regularize diagonals and relax the updat
         IF (ABS(det) < det_tol) THEN
            lambda = 1.0D-6 * det_scale
            A_use = A + lambda
            FF_use = FF + lambda
            KK_use = KK + lambda
            det = A_use*(FF_use*KK_use-GG*J)-B*(E*KK_use-GG*I)+C*(E*J-FF
            relax = 0.5D0
            IF (ABS(det) < det_tol) THEN
               det = SIGN(det_tol, det)
            END IF
            WRITE_MESSAGE("WARNING: Near-singular matrix in Urban Tree E
         END IF
         
         CHARA = 1.0D0 / det
  
         DTB =  -CHARA* (WF*(FF_use*KK_use-GG*J)+GF*(C*J-B*KK_use)+VGF*(
         DTG =  -CHARA* (WF*(GG*I-E*KK_use)+GF*(A_use*KK_use-C*I)+VGF*(C
         DTVG=  -CHARA* (WF*(E*J-FF_use*I)+GF*(B*I-A_use*J)+VGF*(A_use*F
         DTB = DTB * relax
         DTG = DTG * relax
         DTVG = DTVG * relax
         DTB = SIGN(MIN(ABS(DTB), max_step), DTB)
         DTG = SIGN(MIN(ABS(DTG), max_step), DTG)
         DTVG = SIGN(MIN(ABS(DTVG), max_step), DTVG)
         

         TB = TBP + DTB
         TG = TGP + DTG
         TVG= TVGP+DTVG
         TGE = (1 - FVG) * TG  + FVG * TVG 

         TBP = TB
         TGP = TG
         TVGP= TVG
         TGEP=TGE
		 
         ! After updating the temperatures (e.g., TBP = TB) (urban-nbs)
         TBP = MAX(223.15, MIN(353.15, TBP)) !-50C to +80C
         TGP = MAX(223.15, MIN(353.15, TGP))
         TVGP = MAX(223.15, MIN(353.15, TVGP))

         !IF (distributed_aerodynamics_option) THEN
            !DTC = 0.0
         !ELSE

         
         TC1 = RW * ALPHAC + RW * FVG * ALPHAVG + RW * (1 - FVG) * ALPHA
         TC2 = RW * ALPHAC * TA + RW * FVG * ALPHAVG * TVGP + RW * (1 - 
         TC = TC2 / TC1
         TC = MAX(223.15, MIN(353.15, TC))
         TCP = TC                          ! update TCP  (urban-nbs)
		 
		   ! Chenghao: HT unit is cgs, keep it as is [RHO - g/cm3, CP - cal/g/
  
         QC1 = W * ALPHAB * BETB + RW * (1 - FVG) * ALPHAG * BETG + RW *
         QC2 = W * ALPHAB * BETB * QS0B + RW * (1 - FVG) * ALPHAG * BETG
         QC=QC2/QC1
		   ! Chenghao: ELET - [W/m2], convert it to cgs to be consistent with 


         ES=6.11*EXP( (2.5*10**6/461.51)*(TC-273.15)/(273.15*TC) ) 
         DESDT=(2.5*10**6/461.51)*ES/(TC**2)
         QS0C=0.622*ES/(PS-0.378*ES)    

         QC = MIN(QC, QS0C)
         QC = MAX(QC, 0.0)
         IF (QC <= 1.E-9 .AND. QCP > 1.E-9) THEN
            QC = QCP
         ELSE IF (QC <= 1.E-9 .AND. QCP <= 1.E-9) THEN
            WARN_MSG = 'WARNING: Canyon air has become completely dry.'
            WRITE_MESSAGE(WARN_MSG)
         END IF


         IF (TTscheme .eq. 0 ) THEN       ! Option1: residual approach /
            TT = TC ! update TT (urban-nbs)
         ELSEIF (TTscheme .eq. 1 ) THEN   ! Option2:  resistance approac
            TT = TTP + 0.1 * (TC - TTP)
         ENDIF	

         DTC = TCP - TC
         QCP = QC


         RVGT= (SVG+RVG) * 697.7 * 60.
         RCH = RHOO*CPP*CHVG
         RR1 = EPSVG*(TVGP**4) * 6.48E-8 / (PS* CHVG) + 1.0   ! FOLLOWIN
         IF (RAIN >  0.0) THEN                                ! May caus
               RR2 = RR1 + RAIN / 3600 * 4.218E+3 / RCH
         ELSE
               RR2 = RR1
         END IF
         YY  = TVG + (RVGT / RCH - BETVG * EPVG * ELL/ RCH) / RR2  
         ZZ1 = KVG / (-0.5 * ZSOILG (KZ) * RCH * RR2 ) + 1.0
         SRUN3 = SRUN3/ DELT
         SRUN2 = SRUN2 + SRUN3 


         IF( ABS(WF) < 0.000001 .AND. ABS(DTB) < 0.000001 &
         .AND. ABS(GF) < 0.000001 .AND. ABS(DTG) < 0.000001 &
         .AND. ABS(VGF) < 0.000001 .AND. ABS(DTVG) < 0.000001 &
         ! .AND. ABS(DTT) < 0.000001 &
         .AND. ABS(DTC) < 0.000001) EXIT

      END DO
       

      CALL multi_layer(num_wall_layers,BOUNDB,G0B,CAPB,AKSB,TBL,DZB,DELT
      CALL multi_layer(num_road_layers,BOUNDG,G0G,CAPG,AKSG,TGL,DZG,DELT
      ! CALL multi_layer(num_road_layers,BOUNDG,G0VG,CAPVG,KVG/697.7/60,
	  CALL SHFLX (SSOILG,TVGL,SMG,SMCMAX,NVG,TVGP,DELT,YY,ZZ1,ZSOILG,TGLEND

    
    ELSE
       !----------------------------------------------------------------
       !  TB, TG  by Force-Restore Method 
       !  Note, Conflict With Vegetated Ground Scheme (urban-nbs)
       !----------------------------------------------------------------
  
       ES=6.11*EXP( (2.5*10**6/461.51)*(TBP-273.15)/(273.15*TBP) ) 
       QS0B=0.622*ES/(PS-0.378*ES) 

       ES=6.11*EXP( (2.5*10**6/461.51)*(TGP-273.15)/(273.15*TGP) ) 
       QS0G=0.622*ES/(PS-0.378*ES)        

       ES=6.11*EXP( (2.5*10**6/461.51)*(TTP-273.15)/(273.15*TTP) )      
       QS0T=0.622*ES/(PS-0.378*ES)        

       ES=6.11*EXP( (2.5*10**6/461.51)*(TVGP-273.15)/(273.15*TVGP) )   !
       QS0VG=0.622*ES/(PS-0.378*ES) 

       EPSGE   = (1 - FVG) * EPSG + FVG * EPSVG           ! DEFINE NEW E
       TGEP    = (1 - FVG) * TGP  + FVG * TVGP 
       QS0GE   = (1 - FVG) * QS0G + FVG * QS0VG
       ALPHAGE = (1 - FVG) * ALPHAG + FVG * ALPHAVG

       EMITW = EPSB * SIG * TBP**4/60
       EMITG = EPSGE * SIG * TGEP**4/60
       EMITT = EPST * SIG * TTP**4/60

       RG1 = EPSG * (RX * VFGS_TREE + 2 * EMITW * VFGW_TREE + &
             EMITT * VFGT_TREE -  &
             SIG * TGP**4/60)

       RVG1= EPSVG * (RX * VFGS_TREE + 2 * EMITW * VFGW_TREE + &
             EMITT * VFGT_TREE - &
             SIG * TVGP**4/60)

       RB1 = EPSB * (RX * VFWS_TREE + EMITW * VFWW_TREE + &
             EMITG * VFWG_TREE + EMITT * VFWT_TREE - &
             SIG * TBP**4/60)

       RG2 = EPSG * ((2 * (RX * VFWS_TREE + EMITW * VFWW_TREE + &
             EMITG * VFWG_TREE + EMITT * VFWT_TREE) * (1 - EPSB) * VFGW_
             ((RX * VFTS_TREE + 2 * EMITW * VFTW_TREE + &
             EMITG * VFTG_TREE) * (1 - EPST) * VFGT_TREE))

       RVG2= EPSVG * ((2 * (RX * VFWS_TREE + EMITW * VFWW_TREE + &
             EMITG * VFWG_TREE + EMITT * VFWT_TREE) * (1 - EPSB) * VFGW_
             ((RX * VFTS_TREE + 2 * EMITW * VFTW_TREE + &
             EMITG * VFTG_TREE) * (1 - EPST) * VFGT_TREE))

       RB2 = EPSB * (((RX * VFGS_TREE + 2 * EMITW * VFGW_TREE + &
             EMITT * VFGT_TREE) * (1 - EPSGE) * VFWG_TREE) + &
             ((RX * VFWS_TREE + EMITW * VFWW_TREE + EMITG * VFWG_TREE + 
             EMITT * VFWT_TREE) * (1 - EPSB) * VFWW_TREE) + &
             ((RX * VFTS_TREE + 2 * EMITW * VFTW_TREE + &
             EMITG * VFTG_TREE) * (1 - EPST) * VFWT_TREE))

       RT1 = EPST * (RX * VFTS_TREE + 2 * EMITW * VFTW_TREE + &
             EMITG * VFTG_TREE) - EMITT

       RT2 = EPST * ((2 * (RX * VFWS_TREE + EMITW * VFWW_TREE + &
             EMITG * VFWG_TREE + EMITT * VFWT_TREE) * (1 - EPSB) * VFTW_
             ((RX * VFGS_TREE + 2 * EMITW * VFGW_TREE + &
             EMITT * VFGT_TREE) * (1 - EPSGE) * VFTG_TREE))

       RG = RG1 + RG2
       RB = RB1 + RB2
       RVG= RVG1+RVG2
       RT = RT1 + RT2

       HB=RHO*CP*CHB*UC*(TBP-TCP)*100
       ELEB=RHO*EL*CHB*UC*BETB*(QS0B-QCP)*100
       G0B=SB+RB-HB-ELEB    ! unit: cal/cm2/s

       HG=RHO*CP*CHG*UC*(TGP-TCP)*100
       ELEG=RHO*EL*CHG*UC*BETG*(QS0G-QCP)*100
       G0G=SG+RG-HG-ELEG    ! unit: cal/cm2/s

       RA_LEAF = 58 * (LAI_TREE**0.56) * SQRT(DLEAF/UC)             
       HT = (SLEAF + RLEAF - ELET - (TT - TTP)/DELT*640)/697.7/60. ! HT 
       W2 = 0.5 * (SMGP(NVG/2-1) + SMGP(NVG/2))    ! POTENTIAL ERROR (Yu
       CALL STOMATAL(RS_LEAF, RSMIN, SLEAF, LAI_TREE, W2, SMCREF, SMCMAX
       CALL LELEAF(ELET, SLEAF, RLEAF, RA_LEAF, RS_LEAF, RHOO, TC, QC, Q


       CALL force_restore(CAPB,AKSB,DELT,SB,RB,HB,ELEB,TBLEND,TBP,TB)
       CALL force_restore(CAPG,AKSG,DELT,SG,RG,HG,ELEG,TGLEND,TGP,TG)
       CALL force_restore_tree(DELT,ST,RT,HT,ELET/(697.7*60),LAI_TREE,TT

       TBP=TB
       TGP=TG
       TTP=TT
       TC1 = RW * ALPHAC + RW * FVG * ALPHAVG + RW * (1 - FVG) * ALPHAG 
       TC2 = RW * ALPHAC * TA + RW * FVG * ALPHAVG * TVGP + RW * (1 - FV
       TC = TC2 / TC1
	    ! Chenghao: HT unit is cgs, keep it as is [RHO - g/cm3, CP - cal/g/

       QC1 = W * ALPHAB * BETB + RW * (1 - FVG) * ALPHAG * BETG + RW * A
       QC2 = W * ALPHAB * BETB * QS0B + RW * (1 - FVG) * ALPHAG * BETG *
       QC=QC2/QC1
	    ! Chenghao: ELET - [W/m2], convert it to cgs to be consistent with 
		 
       TCP=TC
       QCP=QC

    END IF

   END IF


   FLXTHB=HB/RHO/CP/100.
   FLXHUMB=ELEB/RHO/EL/100. ! ELEB is cgs unit, final unit m/s
   FLXTHG=HG/RHO/CP/100.
   FLXHUMG=ELEG/RHO/EL/100. ! ELEG is cgs unit, final unit m/s
   FLXTHVG=HVG/RHO/CP/100.    ! ADD IN urban-nbs
   FLXHUMVG=ELEVG/RHO/EL/100. ! ELEVG is cgs unit, final unit m/s
   FLXTHT=HT/RHO/CP/100.      
   FLXHUMT=ELET*(1/697.7/60.)/RHO/EL/100.  ! ELET is W/m2, final unit m/
!-----------------------------------------------------------------------
! Total Fluxes from Urban Canopy
!-----------------------------------------------------------------------
!===Yang, 2014/10/08, cal. ah. alh. green roof===
 IF (groption==1 .and. TREEOPTION .ne. 1) THEN
   if(ahoption==1) then
     FLXTH  = ((1.-FGR)*R*FLXTHR + FGR*R*FLXTHGR + W*FLXTHB + RW*FLXTHG)
   else
     FLXTH  = ((1.-FGR)*R*FLXTHR + FGR*R*FLXTHGR + W*FLXTHB + RW*FLXTHG)
   endif
   if(alhoption==1) then
     FLXHUM  = ((1.-FGR)*R*FLXHUMR + FGR*R*FLXHUMGR + W*FLXHUMB + RW*FLX
   else
     FLXHUM  = ((1.-FGR)*R*FLXHUMR + FGR*R*FLXHUMGR + W*FLXHUMB + RW*FLX
   endif
   FLXUV  = ((1.-FGR)*R*CDR + FGR*R*CDGR + RW*CDC )*UA*UA
   FLXG =   ((1.-FGR)*R*G0R + FGR*R*G0GR+ W*G0B + RW*G0G)
   LNET =   (1.-FGR) * R * RR + FGR *R* RGR + W * RB +  RW * RG 
 
 ELSEIF (groption .ne. 1 .and. TREEOPTION == 1) THEN
   if (ahoption==1) then
      FLXTH  = ( R*FLXTHR  + W*FLXTHB  + (1 - FVG) *  RW*FLXTHG + FVG * 
   else
      FLXTH  = ( R*FLXTHR  + W*FLXTHB  + (1 - FVG) *  RW*FLXTHG + FVG * 
   endif
   if(alhoption==1) then
      FLXHUM = ( R*FLXHUMR + W*FLXHUMB + (1 - FVG) *  RW*FLXHUMG + FVG *
   else   
      FLXHUM = ( R*FLXHUMR + W*FLXHUMB + (1 - FVG) *  RW*FLXHUMG + FVG *
   endif
   IF (distributed_aerodynamics_option) THEN
     FLXUV = CDC * UA * UA
   ELSE
     FLXUV  = ( R*CDR + RW*CDC )*UA*UA
   ENDIF
   FLXG =   R*G0R + W*G0B + (1 - FVG)*RW*G0G + FVG*RW*G0VG 
   LNET =   R*RR + W*RB + (1 - FVG)*RW*RG + FVG*RW*RVG + RT * 2*PI*RTREE

 ELSEIF (groption == 1 .and. TREEOPTION == 1) THEN
   if (ahoption==1) then
      FLXTH  = ( (1-FGR)*R*FLXTHR + FGR*R*FLXTHGR  + W*FLXTHB  + (1 - FV
   else
      FLXTH  = ( (1-FGR)*R*FLXTHR + FGR*R*FLXTHGR  + W*FLXTHB  + (1 - FV
   endif 
   if(alhoption==1) then
      FLXHUM = ( (1-FGR)*R*FLXHUMR + FGR*R*FLXHUMGR + W*FLXHUMB + (1 - F
   else
      FLXHUM = ( (1-FGR)*R*FLXHUMR + FGR*R*FLXHUMGR + W*FLXHUMB + (1 - F
   endif
   FLXUV  = ((1-FGR)*R*CDR + FGR*R*CDGR + RW*CDC )*UA*UA
   FLXG =   (1-FGR)*R*G0R + FGR*R*G0GR+ W*G0B + (1 - FVG)*RW*G0G + FVG*R
   LNET =   (1-FGR) * R * RR + FGR *R* RGR + W * RB + (1 - FVG)*RW*RG + 

 ELSE
   IF (ahoption==1) THEN
     FLXTH  = ( R*FLXTHR  + W*FLXTHB  + RW*FLXTHG ) + AH/RHOO/CPP					
     FLXHUM = ( R*FLXHUMR + W*FLXHUMB + RW*FLXHUMG )+ ALH/RHOO/ELL
   ELSE
     FLXTH  = ( R*FLXTHR  + W*FLXTHB  + RW*FLXTHG )
     FLXHUM = ( R*FLXHUMR + W*FLXHUMB + RW*FLXHUMG )
   ENDIF
   IF (distributed_aerodynamics_option) THEN
     FLXUV = CDC * UA * UA
   ELSE
   FLXUV  = ( R*CDR + RW*CDC )*UA*UA
   ENDIF
   FLXG =   ( R*G0R + W*G0B + RW*G0G )
   LNET =     R*RR + W*RB + RW*RG
 ENDIF

!-----------------------------------------------------------------------
! Convert Unit: FLUXES and u* T* q*  --> WRF
!-----------------------------------------------------------------------

   SH    = FLXTH  * RHOO * CPP    ! Sensible heat flux          [W/m/m]
   LH    = FLXHUM * RHOO * ELL    ! Latent heat flux            [W/m/m]
   LH_KINEMATIC = FLXHUM * RHOO   ! Latent heat, Kinematic      [kg/m/m/
   LW    = LLG - (LNET*697.7*60.) ! Upward longwave radiation   [W/m/m]
   SW    = SSG - (SNET*697.7*60.) ! Upward shortwave radiation  [W/m/m]
   ALB   = 0.
   IF( ABS(SSG) > 0.0001) ALB = SW/SSG ! Effective albedo [-] 
   G = -FLXG*697.7*60.            ! [W/m/m]
   RN = (SNET+LNET)*697.7*60.     ! Net radiation [W/m/m]

   UST = SQRT(FLXUV)              ! u* [m/s]
   TST = -FLXTH/UST               ! T* [K]
   QST = -FLXHUM/UST              ! q* [-]

!------------------------------------------------------
!  diagnostic GRID AVERAGED  PSIM  PSIH  TS QS --> WRF
!------------------------------------------------------

   Z0 = Z0C 
   Z0H = Z0HC
   Z = ZA - ZDC
   ZNT = Z0   ! add by Dan Li

   XXX = 0.4*9.81*Z*TST/TA/UST/UST

   IF ( XXX >= 1. ) XXX = 1.
   IF ( XXX <= -5. ) XXX = -5.

   IF ( XXX > 0 ) THEN
     PSIM = -5. * XXX
     PSIH = -5. * XXX
   ELSE
     X = (1.-16.*XXX)**0.25
! #ifdef DOUBLE_PRECISION                  ! newly added in this version
! Code follows HRLDAS here (2025 summer) (Yuqi)
!     PSIM = 2.*DLOG((1.+X)/2.) + DLOG((1.+X*X)/2.) - 2.*ATAN(X) + PI/2.
!     PSIH = 2.*DLOG((1.+X*X)/2.)
!#else
     PSIM = 2.*ALOG((1.+X)/2.) + ALOG((1.+X*X)/2.) - 2.*ATAN(X) + PI/2.
     PSIH = 2.*ALOG((1.+X*X)/2.)
!#endif
   END IF
!#ifdef DOUBLE_PRECISION                 !newly added in this version (n

!   GZ1OZ0 = DLOG(Z/Z0)
!   CD = 0.4**2./(DLOG(Z/Z0)-PSIM)**2.
!
!m   CH = 0.4**2./(ALOG(Z/Z0)-PSIM)/(ALOG(Z/Z0H)-PSIH)
!   CHS = 0.4*UST/(DLOG(Z/Z0H)-PSIH) ! cenlin 03/09/2023: uncomment to a
!#else

   GZ1OZ0 = ALOG(Z/Z0)
   CD = 0.4**2./(ALOG(Z/Z0)-PSIM)**2.
   CHS_LOCAL = 0.4 * UST / (ALOG(Z / Z0H) - PSIH)												 
!
!m   CH = 0.4**2./(ALOG(Z/Z0)-PSIM)/(ALOG(Z/Z0H)-PSIH)
!   CHS = 0.4*UST/(ALOG(Z/Z0H)-PSIH) ! cenlin 03/09/2023: uncomment to a


!#endif
!m   TS = TA + FLXTH/CH/UA    ! surface potential temp (flux temp)
!m   QS = QA + FLXHUM/CH/UA   ! surface humidity
!
   !IF (distributed_aerodynamics_option) THEN      ! comment this in the
   !  TS = TA + FLXTH / (ALPHAC / (RHO * CP))  ! surface potential temp 
   !  QS = QA + FLXHUM / (ALPHAC / (RHO * CP)) ! surface humidity
   !ELSE																				  
   TS = TA + FLXTH/CHS    ! surface potential temp (flux temp)
   QS = QA + FLXHUM/CHS   ! surface humidity
  ! END IF

!-------------------------------------------------------
!  diagnostic  GRID AVERAGED  U10  V10  TH2  Q2 --> WRF
!-------------------------------------------------------

   XXX2 = (2./Z)*XXX
   IF ( XXX2 >= 1. ) XXX2 = 1.
   IF ( XXX2 <= -5. ) XXX2 = -5.

   IF ( XXX2 > 0 ) THEN
      PSIM2 = -5. * XXX2
      PSIH2 = -5. * XXX2
   ELSE
      X = (1.-16.*XXX2)**0.25
!#ifdef DOUBLE_PRECISION          

!      PSIM2 = 2.*DLOG((1.+X)/2.) + DLOG((1.+X*X)/2.) - 2.*ATAN(X) + 2.*
!      PSIH2 = 2.*DLOG((1.+X*X)/2.)
!#else
      PSIM2 = 2.*ALOG((1.+X)/2.) + ALOG((1.+X*X)/2.) - 2.*ATAN(X) + 2.*A
      PSIH2 = 2.*ALOG((1.+X*X)/2.)

!#endif
   END IF
!
!#ifdef DOUBLE_PRECISION

!   CHS2 = 0.4*UST/(DLOG(2./Z0H)-PSIH2) ! cenlin 03/09/2023: uncomment t
!
!#else
!   CHS2 = 0.4*UST/(ALOG(2./Z0H)-PSIH2) ! cenlin 03/09/2023: uncomment t

!#endif

   XXX10 = (10./Z)*XXX
   IF ( XXX10 >= 1. ) XXX10 = 1.
   IF ( XXX10 <= -5. ) XXX10 = -5.

   IF ( XXX10 > 0 ) THEN
      PSIM10 = -5. * XXX10
      PSIH10 = -5. * XXX10
   ELSE
      X = (1.-16.*XXX10)**0.25
!#ifdef DOUBLE_PRECISION
!      PSIM10 = 2.*DLOG((1.+X)/2.) + DLOG((1.+X*X)/2.) - 2.*ATAN(X) + 2.
!      PSIH10 = 2.*DLOG((1.+X*X)/2.)                                    
!#else
      PSIM10 = 2.*ALOG((1.+X)/2.) + ALOG((1.+X*X)/2.) - 2.*ATAN(X) + 2.*
      PSIH10 = 2.*ALOG((1.+X*X)/2.)
!#endif

   END IF
!#ifdef DOUBLE_PRECISION                 ! newly added below in this ver

!   PSIX = DLOG(Z/Z0) - PSIM
!   PSIT = DLOG(Z/Z0H) - PSIH

!   PSIX2 = DLOG(2./Z0) - PSIM2
!   PSIT2 = DLOG(2./Z0H) - PSIH2

!   PSIX10 = DLOG(10./Z0) - PSIM10
!   PSIT10 = DLOG(10./Z0H) - PSIH10
!#else
   PSIX = ALOG(Z/Z0) - PSIM
   PSIT = ALOG(Z/Z0H) - PSIH

   PSIX2 = ALOG(2./Z0) - PSIM2
   PSIT2 = ALOG(2./Z0H) - PSIH2

   PSIX10 = ALOG(10./Z0) - PSIM10
   PSIT10 = ALOG(10./Z0H) - PSIH10

!#endif
   U10 = U1 * (PSIX10/PSIX)       ! u at 10 m [m/s]
   V10 = V1 * (PSIX10/PSIX)       ! v at 10 m [m/s]

!   TH2 = TS + (TA-TS)*(PSIT2/PSIT)   ! potential temp at 2 m [K]
!  TH2 = TS + (TA-TS)*(PSIT2/PSIT)   ! Fei: this seems to be temp (not p
!Fei: consistant with M-O theory
   IF (distributed_aerodynamics_option) THEN       ! comment this in the
     CHS2_LOCAL = 0.4 * UST / (ALOG(2. / Z0H) - PSIH2)
     TH2 = TS + (TA - TS) * (CHS_LOCAL / CHS2_LOCAL)
     Q2 = QS + (QA - QS) * (CHS_LOCAL / CHS2_LOCAL)
   ELSE
   TH2 = TS + (TA-TS) *(CHS/CHS2) 
   Q2 = QS + (QA-QS)*(PSIT2/PSIT)    ! humidity at 2 m       [-]
   END IF

!   TS = (LW/SIG_SI/0.88)**0.25       ! Radiative temperature [K]

   END SUBROUTINE urban
!=======================================================================
!
!  mos
!
!=======================================================================
   SUBROUTINE mos(XXX,ALPHA,CD,B1,RIB,Z,Z0,UA,TA,TSF,RHO)

!  XXX:   z/L (requires iteration by Newton-Rapson method)
!  B1:    Stanton number
!  PSIM:  = PSIX of LSM
!  PSIH:  = PSIT of LSM

   IMPLICIT NONE

   REAL, PARAMETER     :: CP=0.24
   REAL, INTENT(IN)    :: B1, Z, Z0, UA, TA, TSF, RHO
   REAL, INTENT(OUT)   :: ALPHA, CD
   REAL, INTENT(INOUT) :: XXX, RIB
   REAL                :: XXX0, X, X0, FAIH, DPSIM, DPSIH
   REAL                :: F, DF, XXXP, US, TS, AL, XKB, DD, PSIM, PSIH
   INTEGER             :: NEWT
   INTEGER, PARAMETER  :: NEWT_END=10

   IF(RIB <= -15.) RIB=-15. 

   IF(RIB < 0.) THEN

      DO NEWT=1,NEWT_END

        IF(XXX >= 0.) XXX=-1.E-3

        XXX0=XXX*Z0/(Z+Z0)

        X=(1.-16.*XXX)**0.25
        X0=(1.-16.*XXX0)**0.25
!#ifdef DOUBLE_PRECISION                                   ! newly added

!        PSIM=DLOG((Z+Z0)/Z0) &
!            -DLOG((X+1.)**2.*(X**2.+1.)) &
!            +2.*ATAN(X) &
!            +DLOG((X+1.)**2.*(X0**2.+1.)) &
!            -2.*ATAN(X0)
!        FAIH=1./SQRT(1.-16.*XXX)
!        PSIH=DLOG((Z+Z0)/Z0)+0.4*B1 &
!            -2.*DLOG(SQRT(1.-16.*XXX)+1.) &
!            +2.*DLOG(SQRT(1.-16.*XXX0)+1.)
!#else
        PSIM=ALOG((Z+Z0)/Z0) &
            -ALOG((X+1.)**2.*(X**2.+1.)) &
            +2.*ATAN(X) &
            +ALOG((X0+1.)**2.*(X0**2.+1.)) &          ! replace first X 
            -2.*ATAN(X0)
        FAIH=1./SQRT(1.-16.*XXX)
        PSIH=ALOG((Z+Z0)/Z0)+0.4*B1 &
            -2.*ALOG(SQRT(1.-16.*XXX)+1.) &
            +2.*ALOG(SQRT(1.-16.*XXX0)+1.)

!#endif
        DPSIM=(1.-16.*XXX)**(-0.25)/XXX &
             -(1.-16.*XXX0)**(-0.25)/XXX
        DPSIH=1./SQRT(1.-16.*XXX)/XXX &
             -1./SQRT(1.-16.*XXX0)/XXX

        F=RIB*PSIM**2./PSIH-XXX

        DF=RIB*(2.*DPSIM*PSIM*PSIH-DPSIH*PSIM**2.) &
          /PSIH**2.-1.

        XXXP=XXX
        XXX=XXXP-F/DF
        IF(XXX <= -10.) XXX=-10.

      END DO

   ELSE IF(RIB >= 0.142857) THEN

      XXX=0.714
!#ifdef DOUBLE_PRECISION
!      PSIM=DLOG((Z+Z0)/Z0)+7.*XXX          ! newly added in the new ver
!#else
      PSIM=ALOG((Z+Z0)/Z0)+7.*XXX
!#endif
      PSIH=PSIM+0.4*B1

   ELSE
!#ifdef DOUBLE_PRECISION
!      AL=DLOG((Z+Z0)/Z0)                    ! newly added in the new ve
!#else
      AL=ALOG((Z+Z0)/Z0)
!#endif
      XKB=0.4*B1
      DD=-4.*RIB*7.*XKB*AL+(AL+XKB)**2.
      IF(DD <= 0.) DD=0.
      XXX=(AL+XKB-2.*RIB*7.*AL-SQRT(DD))/(2.*(RIB*7.**2-7.))
!#ifdef DOUBLE_PRECISION

!      PSIM=DLOG((Z+Z0)/Z0)+7.*MIN(XXX,0.714)             ! newly added 
!#else
      PSIM=ALOG((Z+Z0)/Z0)+7.*MIN(XXX,0.714)

!#endif
      PSIH=PSIM+0.4*B1

   END IF

   US=0.4*UA/PSIM             ! u*
   IF(US <= 0.01) US=0.01
   TS=0.4*(TA-TSF)/PSIH       ! T*

   CD=US*US/UA**2.            ! CD
   ALPHA=RHO*CP*0.4*US/PSIH   ! RHO*CP*CH*U

   RETURN 
   END SUBROUTINE mos
!=======================================================================
!
!  louis79
!
!=======================================================================
   SUBROUTINE louis79(ALPHA,CD,RIB,Z,Z0,UA,RHO)

   IMPLICIT NONE

   REAL, PARAMETER     :: CP=0.24
   REAL, INTENT(IN)    :: Z, Z0, UA, RHO
   REAL, INTENT(OUT)   :: ALPHA, CD
   REAL, INTENT(INOUT) :: RIB
   REAL                :: A2, XX, CH, CMB, CHB

!#ifdef DOUBLE_PRECISION

!   A2=(0.4/DLOG(Z/Z0))**2.                   ! newly added in the new v
!#else
   A2=(0.4/ALOG(Z/Z0))**2.

!#endif
   IF(RIB <= -15.) RIB=-15.

   IF(RIB >= 0.0) THEN
      IF(RIB >= 0.142857) THEN 
         XX=0.714
      ELSE 
         XX=RIB*LOG(Z/Z0)/(1.-7.*RIB)
      END IF 
      CH=0.16/0.74/(LOG(Z/Z0)+7.*MIN(XX,0.714))**2.
      CD=0.16/(LOG(Z/Z0)+7.*MIN(XX,0.714))**2.
   ELSE 
      CMB=7.4*A2*9.4*SQRT(Z/Z0)
      CHB=5.3*A2*9.4*SQRT(Z/Z0)
      CH=A2/0.74*(1.-9.4*RIB/(1.+CHB*SQRT(-RIB)))
      CD=A2*(1.-9.4*RIB/(1.+CHB*SQRT(-RIB)))
   END IF

   ALPHA=RHO*CP*CH*UA

   RETURN 
   END SUBROUTINE louis79
!=======================================================================
!
!  louis82
!
!=======================================================================
   SUBROUTINE louis82(ALPHA,CD,RIB,Z,Z0,UA,RHO)

   IMPLICIT NONE

   REAL, PARAMETER     :: CP=0.24
   REAL, INTENT(IN)    :: Z, Z0, UA, RHO
   REAL, INTENT(OUT)   :: ALPHA, CD
   REAL, INTENT(INOUT) :: RIB 
   REAL                :: A2, FM, FH, CH, CHH 

!#ifdef DOUBLE_PRECISION
!   A2=(0.4/DLOG(Z/Z0))**2.                  ! newly added in the new ve
!#else
   A2=(0.4/ALOG(Z/Z0))**2.
!#endif
   IF(RIB <= -15.) RIB=-15.

   IF(RIB >= 0.0) THEN 
      FM=1./((1.+(2.*5.*RIB)/SQRT(1.+5.*RIB)))
      FH=1./(1.+(3.*5.*RIB)*SQRT(1.+5.*RIB))
      CH=A2*FH
      CD=A2*FM
   ELSE 
      CHH=5.*3.*5.*A2*SQRT(Z/Z0)
      FM=1.-(2.*5.*RIB)/(1.+3.*5.*5.*A2*SQRT(Z/Z0+1.)*(-RIB))
      FH=1.-(3.*5.*RIB)/(1.+CHH*SQRT(-RIB))
      CH=A2*FH
      CD=A2*FM
   END IF

   ALPHA=RHO*CP*CH*UA

   RETURN
   END SUBROUTINE louis82
!=======================================================================
!
!  multi_layer
!
!=======================================================================
   SUBROUTINE multi_layer(KM,BOUND,G0,CAP,AKS,TSL,DZ,DELT,TSLEND)

   IMPLICIT NONE

   REAL, INTENT(IN)                   :: G0

   REAL, INTENT(IN)                   :: CAP

   REAL, INTENT(IN)                   :: AKS

   REAL, INTENT(IN)                   :: DELT      ! Time step [ s ]

   REAL, INTENT(IN)                   :: TSLEND

   INTEGER, INTENT(IN)                :: KM

   INTEGER, INTENT(IN)                :: BOUND

   REAL, DIMENSION(KM), INTENT(IN)    :: DZ

   REAL, DIMENSION(KM), INTENT(INOUT) :: TSL

   REAL, DIMENSION(KM)                :: A, B, C, D, X, P, Q

   REAL                               :: DZEND

   INTEGER                            :: K

   DZEND=DZ(KM)

   A(1) = 0.0

   B(1) = CAP*DZ(1)/DELT &
          +2.*AKS/(DZ(1)+DZ(2))
   C(1) = -2.*AKS/(DZ(1)+DZ(2))
   D(1) = CAP*DZ(1)/DELT*TSL(1) + G0

   DO K=2,KM-1
      A(K) = -2.*AKS/(DZ(K-1)+DZ(K))
      B(K) = CAP*DZ(K)/DELT + 2.*AKS/(DZ(K-1)+DZ(K)) + 2.*AKS/(DZ(K)+DZ(
      C(K) = -2.*AKS/(DZ(K)+DZ(K+1))
      D(K) = CAP*DZ(K)/DELT*TSL(K)
   END DO 

   IF(BOUND == 1) THEN                  ! Flux=0
      A(KM) = -2.*AKS/(DZ(KM-1)+DZ(KM))
      B(KM) = CAP*DZ(KM)/DELT + 2.*AKS/(DZ(KM-1)+DZ(KM))  
      C(KM) = 0.0
      D(KM) = CAP*DZ(KM)/DELT*TSL(KM)
   ELSE                                 ! T=constant
      A(KM) = -2.*AKS/(DZ(KM-1)+DZ(KM))
      B(KM) = CAP*DZ(KM)/DELT + 2.*AKS/(DZ(KM-1)+DZ(KM)) + 2.*AKS/(DZ(KM
      C(KM) = 0.0
      D(KM) = CAP*DZ(KM)/DELT*TSL(KM) + 2.*AKS*TSLEND/(DZ(KM)+DZEND)
   END IF 

   P(1) = -C(1)/B(1)
   Q(1) =  D(1)/B(1)

   DO K=2,KM
      P(K) = -C(K)/(A(K)*P(K-1)+B(K))
      Q(K) = (-A(K)*Q(K-1)+D(K))/(A(K)*P(K-1)+B(K))
   END DO 

   X(KM) = Q(KM)

   DO K=KM-1,1,-1
      X(K) = P(K)*X(K+1)+Q(K)
   END DO 

   DO K=1,KM
      TSL(K) = X(K)
   END DO 

   RETURN 
   END SUBROUTINE multi_layer
!=======================================================================
!
!  subroutine read_param
!
!=======================================================================
   SUBROUTINE read_param(UTYPE,                                        &
                         ZR,SIGMA_ZED,Z0C,Z0HC,ZDC,SVF,R,RW,HGT,AH,    &
                         CAPR,CAPB,CAPG,AKSR,AKSB,AKSG,ALBR,ALBB,ALBG, &
                         EPSR,EPSB,EPSG,Z0R,Z0B,Z0G,Z0HB,Z0HG,         &
                         BETR,BETB,BETG,TRLEND,TBLEND,TGLEND,ALBVG,ALBT,
                         RTREE,RTREE_M,RW_M,HTREE,DTREE,LAI_TREE,LAI_VEG
                         Z0VG,Z0HVG,CAPVG,EPSVG,EPST,                  &
!for BEP
                         NUMDIR, STREET_DIRECTION, STREET_WIDTH,       &
                         BUILDING_WIDTH, NUMHGT, HEIGHT_BIN,           &
                         HPERCENT_BIN,                                 &
!end BEP
                         BOUNDR,BOUNDB,BOUNDG,CH_SCHEME,TS_SCHEME,     &
                         AKANDA_URBAN,ALH)         ! out

   INTEGER, INTENT(IN)  :: UTYPE 

   REAL, INTENT(OUT)    :: ZR,Z0C,Z0HC,ZDC,SVF,R,RW,HGT,AH,ALH,         
                           CAPR,CAPB,CAPG,AKSR,AKSB,AKSG,ALBR,ALBB,ALBG,
                           SIGMA_ZED,                                   
                           EPSR,EPSB,EPSG,Z0R,Z0B,Z0G,Z0HB,Z0HG,        
                           BETR,BETB,BETG,TRLEND,TBLEND,TGLEND,RTREE,RTR
                           DTREE,LAI_TREE,LAI_VEG,Z0VG,Z0HVG,CAPVG,EPSVG
   REAL, INTENT(OUT)    :: AKANDA_URBAN
!for BEP
   INTEGER,                     INTENT(OUT) :: NUMDIR
   REAL,    DIMENSION(MAXDIRS), INTENT(OUT) :: STREET_DIRECTION
   REAL,    DIMENSION(MAXDIRS), INTENT(OUT) :: STREET_WIDTH
   REAL,    DIMENSION(MAXDIRS), INTENT(OUT) :: BUILDING_WIDTH
   INTEGER,                     INTENT(OUT) :: NUMHGT
   REAL,    DIMENSION(MAXHGTS), INTENT(OUT) :: HEIGHT_BIN
   REAL,    DIMENSION(MAXHGTS), INTENT(OUT) :: HPERCENT_BIN
   
!end BEP

   INTEGER, INTENT(OUT) :: BOUNDR,BOUNDB,BOUNDG,CH_SCHEME,TS_SCHEME

   ZR =     ZR_TBL(UTYPE)
   SIGMA_ZED = SIGMA_ZED_TBL(UTYPE)
   Z0C=     Z0C_TBL(UTYPE)
   Z0HC=    Z0HC_TBL(UTYPE)
   ZDC=     ZDC_TBL(UTYPE)
   SVF=     SVF_TBL(UTYPE)
   R=       R_TBL(UTYPE)
   RW=      RW_TBL(UTYPE)
   HGT=     HGT_TBL(UTYPE)
   AH=      AH_TBL(UTYPE)
   ALH=     ALH_TBL(UTYPE)
   BETR=    BETR_TBL(UTYPE)
   BETB=    BETB_TBL(UTYPE)
   BETG=    BETG_TBL(UTYPE)

!m   FRC_URB= FRC_URB_TBL(UTYPE)

   CAPR=    CAPR_TBL(UTYPE)
   CAPB=    CAPB_TBL(UTYPE)
   CAPG=    CAPG_TBL(UTYPE)
   AKSR=    AKSR_TBL(UTYPE)
   AKSB=    AKSB_TBL(UTYPE)
   AKSG=    AKSG_TBL(UTYPE)
   ALBR=    ALBR_TBL(UTYPE)
   ALBB=    ALBB_TBL(UTYPE)
   ALBG=    ALBG_TBL(UTYPE)
   EPSR=    EPSR_TBL(UTYPE)
   EPSB=    EPSB_TBL(UTYPE)
   EPSG=    EPSG_TBL(UTYPE)
   Z0R=     Z0R_TBL(UTYPE)
   Z0B=     Z0B_TBL(UTYPE)
   Z0G=     Z0G_TBL(UTYPE)
   Z0HB=    Z0HB_TBL(UTYPE)
   Z0HG=    Z0HG_TBL(UTYPE)
   TRLEND=  TRLEND_TBL(UTYPE)
   TBLEND=  TBLEND_TBL(UTYPE)
   TGLEND=  TGLEND_TBL(UTYPE)
   RTREE=   RTREE_TBL(UTYPE)   ! urban-nbs
   RTREE_M = RTREE_M_TBL(UTYPE)
   RW_M   = RW_M_TBL(UTYPE)
   HTREE=   HTREE_TBL(UTYPE)
   DTREE=   DTREE_TBL(UTYPE)
   LAI_TREE=LAI_TREE_TBL(UTYPE)
   LAI_VEG= LAI_VEG_TBL(UTYPE)
   Z0VG = Z0VG_TBL(UTYPE)
   Z0HVG= Z0HVG_TBL(UTYPE)
   CAPVG= CAPVG_TBL(UTYPE)
   EPSVG= EPSVG_TBL(UTYPE)
   EPST = EPST_TBL(UTYPE)
   ALBVG=   ALBVG_TBL(UTYPE)
   ALBT =   ALBT_TBL(UTYPE)
   BOUNDR=  BOUNDR_DATA
   BOUNDB=  BOUNDB_DATA
   BOUNDG=  BOUNDG_DATA
   CH_SCHEME = CH_SCHEME_DATA
   TS_SCHEME = TS_SCHEME_DATA
   AKANDA_URBAN = AKANDA_URBAN_TBL(UTYPE)
   FVG = FVG_TBL(UTYPE)						 

!for BEP

   STREET_DIRECTION = -1.E36
   STREET_WIDTH     = -1.E36
   BUILDING_WIDTH   = -1.E36
   HEIGHT_BIN       = -1.E36
   HPERCENT_BIN     = -1.E36

   NUMDIR                     = NUMDIR_TBL ( UTYPE )
   STREET_DIRECTION(1:NUMDIR) = STREET_DIRECTION_TBL( 1:NUMDIR, UTYPE )
   STREET_WIDTH    (1:NUMDIR) = STREET_WIDTH_TBL    ( 1:NUMDIR, UTYPE )
   BUILDING_WIDTH  (1:NUMDIR) = BUILDING_WIDTH_TBL  ( 1:NUMDIR, UTYPE )
   NUMHGT                     = NUMHGT_TBL ( UTYPE )
   HEIGHT_BIN      (1:NUMHGT) = HEIGHT_BIN_TBL   ( 1:NUMHGT , UTYPE )
   HPERCENT_BIN    (1:NUMHGT) = HPERCENT_BIN_TBL ( 1:NUMHGT , UTYPE )

!end BEP
   END SUBROUTINE read_param
!=======================================================================
!
! subroutine urban_param_init: Read parameters from URBPARM.TBL
!
!=======================================================================
   SUBROUTINE urban_param_init(DZR,DZB,DZG,num_soil_layers, &
                               sf_urban_physics,use_wudapt_lcz,slucm_dis
!                              num_roof_layers,num_wall_layers,num_road_

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: num_soil_layers

!   REAL, DIMENSION(1:num_roof_layers), INTENT(INOUT) :: DZR
!   REAL, DIMENSION(1:num_wall_layers), INTENT(INOUT) :: DZB
!   REAL, DIMENSION(1:num_road_layers), INTENT(INOUT) :: DZG
   REAL, DIMENSION(1:num_soil_layers), INTENT(INOUT) :: DZR
   REAL, DIMENSION(1:num_soil_layers), INTENT(INOUT) :: DZB
   REAL, DIMENSION(1:num_soil_layers), INTENT(INOUT) :: DZG
   INTEGER,                            INTENT(IN)    :: SF_URBAN_PHYSICS
   INTEGER,                            INTENT(IN)    :: USE_WUDAPT_LCZ !
   LOGICAL,                            INTENT(IN)    :: slucm_distribute

   INTEGER :: LC, K
   INTEGER :: IOSTATUS, ALLOCATE_STATUS
   INTEGER :: num_roof_layers
   INTEGER :: num_wall_layers
   INTEGER :: num_road_layers
   INTEGER :: dummy 
   REAL    :: DHGT, HGT, VFWS, VFGS
   REAL    :: fvg  ! urban-nbs

   REAL, allocatable, dimension(:) :: ROOF_WIDTH
   REAL, allocatable, dimension(:) :: ROAD_WIDTH

   character(len=512) :: string
   character(len=128) :: name
   integer :: indx

   real, parameter :: VonK = 0.4
   real :: lambda_p
   real :: lambda_f
   real :: Cd
   real :: alpha_macd
   real :: beta_macd
   real :: lambda_fr


!for BEP
   real :: dummy_hgt
   real :: dummy_pct
   real :: pctsum
!end BEP
   num_roof_layers = num_soil_layers
   num_wall_layers = num_soil_layers
   num_road_layers = num_soil_layers


   ICATE=0  

   distributed_aerodynamics_option = slucm_distributed_drag
   
  if(USE_WUDAPT_LCZ.eq.0)then   !AndreaLCZ
   OPEN (UNIT=11,                &
         FILE='URBPARM.TBL', &
         ACCESS='SEQUENTIAL',    &
         STATUS='OLD',           &
         ACTION='READ',          &
         POSITION='REWIND',      &
         IOSTAT=IOSTATUS)

         IF (IOSTATUS > 0) THEN
         FATAL_ERROR('Error opening URBPARM.TBL. Make sure URBPARM.TBL (
         ENDIF

 else
   OPEN (UNIT=11,                &
         FILE='URBPARM_LCZ.TBL', &
         ACCESS='SEQUENTIAL',    &
         STATUS='OLD',           &
         ACTION='READ',          &
         POSITION='REWIND',      &
         IOSTAT=IOSTATUS)

         IF (IOSTATUS > 0) THEN
         FATAL_ERROR('Error opening URBPARM_LCZ.TBL. Make sure URBPARM_L
         ENDIF
 endif
 

   READLOOP : do 
      read(11,'(A512)', iostat=iostatus) string
      if (iostatus /= 0) exit READLOOP
      if (string(1:1) == "#") cycle READLOOP
      if (trim(string) == "") cycle READLOOP
      indx = index(string,":")
      if (indx <= 0) cycle READLOOP
      name = trim(adjustl(string(1:indx-1)))
      
      ! Here are the variables we expect to be defined in the URBPARM.TB
      if (name == "Number of urban categories") then
         read(string(indx+1:),*) icate
         IF (.not. ALLOCATED(ZR_TBL)) then
            ALLOCATE( ZR_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating ZR_TB
            ALLOCATE( SIGMA_ZED_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating SIGMA
            ALLOCATE( Z0C_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating Z0C_T
            ALLOCATE( Z0HC_TBL(ICATE), stat=allocate_status ) 
            if(allocate_status /= 0) FATAL_ERROR('Error allocating Z0HC_
            ALLOCATE( ZDC_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating ZDC_T
            ALLOCATE( SVF_TBL(ICATE), stat=allocate_status ) 
            if(allocate_status /= 0) FATAL_ERROR('Error allocating SVF_T
            ALLOCATE( R_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating R_TBL
            ALLOCATE( RW_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating RW_TB
            ALLOCATE( HGT_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating HGT_T
            ALLOCATE( AH_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating AH_TB
            ALLOCATE( ALH_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating ALH_T
            ALLOCATE( BETR_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating BETR_
            ALLOCATE( BETB_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating BETB_
            ALLOCATE( BETG_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating BETG_
            ALLOCATE( CAPR_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating CAPR_
            ALLOCATE( CAPB_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating CAPB_
            ALLOCATE( CAPG_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating CAPG_
            ALLOCATE( AKSR_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating AKSR_
            ALLOCATE( AKSB_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating AKSB_
            ALLOCATE( AKSG_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating AKSG_
            ALLOCATE( ALBR_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating ALBR_
            ALLOCATE( ALBB_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating ALBB_
            ALLOCATE( ALBG_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating ALBG_
            ALLOCATE( EPSR_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating EPSR_
            ALLOCATE( EPSB_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating EPSB_
            ALLOCATE( EPSG_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating EPSG_
            ALLOCATE( Z0R_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating Z0R_T
            ALLOCATE( Z0B_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating Z0B_T
            ALLOCATE( Z0G_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating Z0G_T
            ALLOCATE( AKANDA_URBAN_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating AKAND
            ALLOCATE( Z0HB_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating Z0HB_
            ALLOCATE( Z0HG_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating Z0HG_
            ALLOCATE( TRLEND_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating TRLEN
            ALLOCATE( TBLEND_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating TBLEN
            ALLOCATE( TGLEND_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating TGLEN
            ALLOCATE( FRC_URB_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating FRC_U
            ALLOCATE( FVG_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating FVG_T
            ALLOCATE( RTREE_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating RTREE
			   ALLOCATE( RTREE_M_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating RTREE
            ALLOCATE( RW_M_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating RW_M_
            ALLOCATE( HTREE_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating HTREE
            ALLOCATE( DTREE_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating DTREE
            ALLOCATE( LAI_TREE_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating LAI_T
            ALLOCATE( LAI_VEG_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating LAI_V
            ALLOCATE( Z0VG_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating Z0VG_
            ALLOCATE( Z0HVG_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating Z0HVG
            ALLOCATE( CAPVG_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating CAPVG
            ALLOCATE( EPSVG_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating EPSVG
            ALLOCATE( EPST_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating EPST_
            ALLOCATE( ALBVG_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating ALBVG
            ALLOCATE( ALBT_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating ALBT_
            ! ALLOCATE( ROOF_WIDTH(ICATE), stat=allocate_status )
            ! if(allocate_status /= 0) FATAL_ERROR('Error allocating ROO
            ! ALLOCATE( ROAD_WIDTH(ICATE), stat=allocate_status )
            ! if(allocate_status /= 0) FATAL_ERROR('Error allocating ROA
            !for BEP
            ALLOCATE( NUMDIR_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating NUMDI
            ALLOCATE( STREET_DIRECTION_TBL(MAXDIRS , ICATE), stat=alloca
            if(allocate_status /= 0) FATAL_ERROR('Error allocating STREE
            ALLOCATE( STREET_WIDTH_TBL(MAXDIRS , ICATE), stat=allocate_s
            if(allocate_status /= 0) FATAL_ERROR('Error allocating STREE
            ALLOCATE( BUILDING_WIDTH_TBL(MAXDIRS , ICATE), stat=allocate
            if(allocate_status /= 0) FATAL_ERROR('Error allocating BUILD
            ALLOCATE( NUMHGT_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating NUMHG
            ALLOCATE( HEIGHT_BIN_TBL(MAXHGTS , ICATE), stat=allocate_sta
            if(allocate_status /= 0) FATAL_ERROR('Error allocating HEIGH
            ALLOCATE( HPERCENT_BIN_TBL(MAXHGTS , ICATE), stat=allocate_s
            if(allocate_status /= 0) FATAL_ERROR('Error allocating HPERC
            ALLOCATE( COP_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating COP_T
            ALLOCATE( BLDAC_FRC_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating BLDAC
            ALLOCATE( COOLED_FRC_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating COOLE
            ALLOCATE( PWIN_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating PWIN_
            ALLOCATE( BETA_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating BETA_
            ALLOCATE( SW_COND_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating SW_CO
            ALLOCATE( TIME_ON_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating TIME_
            ALLOCATE( TIME_OFF_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating TIME_
            ALLOCATE( TARGTEMP_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating TARGT
            ALLOCATE( GAPTEMP_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating GAPTE
            ALLOCATE( TARGHUM_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating TARGH
            ALLOCATE( GAPHUM_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating GAPHU
            ALLOCATE( PERFLO_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating PERFL
            ALLOCATE( HSESF_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating HSESF
            ALLOCATE( PV_FRAC_ROOF_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating PV_FR
            ALLOCATE( GR_FRAC_ROOF_TBL(ICATE), stat=allocate_status )
            if(allocate_status /= 0) FATAL_ERROR('Error allocating GR_FR

         endif
         numdir_tbl = 0
         street_direction_tbl = -1.E36
         street_width_tbl = 0
         building_width_tbl = 0
         numhgt_tbl = 0
         height_bin_tbl = -1.E36
         hpercent_bin_tbl = -1.E36
!end BEP

      else if (name == "ZR") then
         read(string(indx+1:),*) zr_tbl(1:icate)
      else if (name == "SIGMA_ZED") then
         read(string(indx+1:),*) sigma_zed_tbl(1:icate)
      else if (name == "ROOF_WIDTH") then
         ALLOCATE( ROOF_WIDTH(ICATE), stat=allocate_status )
         if(allocate_status /= 0) FATAL_ERROR('Error allocating ROOF_WID

         read(string(indx+1:),*) roof_width(1:icate)
      else if (name == "ROAD_WIDTH") then
         ALLOCATE( ROAD_WIDTH(ICATE), stat=allocate_status )
         if(allocate_status /= 0) FATAL_ERROR('Error allocating ROAD_WID
         read(string(indx+1:),*) road_width(1:icate)
      else if (name == "AH") then
         read(string(indx+1:),*) ah_tbl(1:icate)
      else if (name == "ALH") then
         read(string(indx+1:),*) alh_tbl(1:icate)
      else if (name == "FRC_URB") then
         read(string(indx+1:),*) frc_urb_tbl(1:icate)
      else if (name == "CAPR") then
         read(string(indx+1:),*) capr_tbl(1:icate)
         ! Convert CAPR_TBL from J m{-3} K{-1} to cal cm{-3} deg{-1}
         capr_tbl = capr_tbl * ( 1.0 / 4.1868 ) * 1.E-6
      else if (name == "CAPB") then
         read(string(indx+1:),*) capb_tbl(1:icate)
         ! Convert CABR_TBL from J m{-3} K{-1} to cal cm{-3} deg{-1}
         capb_tbl = capb_tbl * ( 1.0 / 4.1868 ) * 1.E-6
      else if (name == "CAPG") then
         read(string(indx+1:),*) capg_tbl(1:icate)
         ! Convert CABG_TBL from J m{-3} K{-1} to cal cm{-3} deg{-1}
         capg_tbl = capg_tbl * ( 1.0 / 4.1868 ) * 1.E-6
      else if (name == "AKSR") then
         read(string(indx+1:),*) aksr_tbl(1:icate)
         ! Convert AKSR_TBL from J m{-1} s{-1} K{-1} to cal cm{-1} s{-1}
         AKSR_TBL = AKSR_TBL * ( 1.0 / 4.1868 ) * 1.E-2
      else if (name == "AKSB") then
         read(string(indx+1:),*) aksb_tbl(1:icate)
         ! Convert AKSB_TBL from J m{-1} s{-1} K{-1} to cal cm{-1} s{-1}
         AKSB_TBL = AKSB_TBL * ( 1.0 / 4.1868 ) * 1.E-2
      else if (name == "AKSG") then
         read(string(indx+1:),*) aksg_tbl(1:icate)
         ! Convert AKSG_TBL from J m{-1} s{-1} K{-1} to cal cm{-1} s{-1}
         AKSG_TBL = AKSG_TBL * ( 1.0 / 4.1868 ) * 1.E-2
      else if (name == "ALBR") then
         read(string(indx+1:),*) albr_tbl(1:icate)
      else if (name == "ALBB") then
         read(string(indx+1:),*) albb_tbl(1:icate)
      else if (name == "ALBG") then
         read(string(indx+1:),*) albg_tbl(1:icate)
      else if (name == "EPSR") then
         read(string(indx+1:),*) epsr_tbl(1:icate)
      else if (name == "EPSB") then
         read(string(indx+1:),*) epsb_tbl(1:icate)
      else if (name == "EPSG") then
         read(string(indx+1:),*) epsg_tbl(1:icate)
      else if (name == "AKANDA_URBAN") then
         read(string(indx+1:),*) akanda_urban_tbl(1:icate)
      else if (name == "Z0B") then
         read(string(indx+1:),*) z0b_tbl(1:icate)
      else if (name == "Z0G") then
         read(string(indx+1:),*) z0g_tbl(1:icate)
      else if (name == "DDZR") then
         read(string(indx+1:),*) dzr(1:num_roof_layers)
         ! Convert thicknesses from m to cm
         dzr = dzr * 100.0
      else if (name == "DDZB") then
         read(string(indx+1:),*) dzb(1:num_wall_layers)
         ! Convert thicknesses from m to cm
         dzb = dzb * 100.0
      else if (name == "DDZG") then
         read(string(indx+1:),*) dzg(1:num_road_layers)
         ! Convert thicknesses from m to cm
         dzg = dzg * 100.0
      else if (name == "BOUNDR") then
         read(string(indx+1:),*) boundr_data
      else if (name == "BOUNDB") then
         read(string(indx+1:),*) boundb_data
      else if (name == "BOUNDG") then
         read(string(indx+1:),*) boundg_data
      else if (name == "TRLEND") then
         read(string(indx+1:),*) trlend_tbl(1:icate)
      else if (name == "TBLEND") then
         read(string(indx+1:),*) tblend_tbl(1:icate)
      else if (name == "TGLEND") then
         read(string(indx+1:),*) tglend_tbl(1:icate)
      else if (name == "CH_SCHEME") then
         read(string(indx+1:),*) ch_scheme_data
      else if (name == "TS_SCHEME") then
         read(string(indx+1:),*) ts_scheme_data
      else if (name == "AHOPTION") then
         read(string(indx+1:),*) ahoption
      else if (name == "AHDIUPRF") then
         read(string(indx+1:),*) ahdiuprf(1:24)
      else if (name == "ALHOPTION") then
         read(string(indx+1:),*) alhoption
      else if (name == "ALHSEASON") then
         read(string(indx+1:),*) alhseason(1:4)
      else if (name == "ALHDIUPRF") then
         read(string(indx+1:),*) alhdiuprf(1:48)
      else if (name == "PORIMP") then
         read(string(indx+1:),*) porimp(1:3)
      else if (name == "DENGIMP") then
         read(string(indx+1:),*) dengimp(1:3)
      else if (name == "IMP_SCHEME") then
         read(string(indx+1:),*) imp_scheme
      else if (name == "IRI_SCHEME") then
         read(string(indx+1:),*) iri_scheme
      else if (name == "OASIS") then
         read(string(indx+1:),*) oasis
      else if (name == "GROPTION") then
         read(string(indx+1:),*) groption
      else if (name == "FGR") then
         read(string(indx+1:),*) fgr  
      else if (name == "DZGR") then
         read(string(indx+1:),*) dzgr(1:4)
      else if (name == "FVG") then
         read(string(indx+1:),*) fvg_tbl(1:icate)
      else if (name == "RTREE") then
         read(string(indx+1:),*) rtree_tbl(1:icate)
      else if (name == "HTREE") then
         read(string(indx+1:),*) htree_tbl(1:icate)
      else if (name == "DTREE") then
         read(string(indx+1:),*) dtree_tbl(1:icate)
      else if (name == "LAI_TREE") then
         read(string(indx+1:),*) lai_tree_tbl(1:icate) 
      else if (name == "LAI_VEG") then
         read(string(indx+1:),*) lai_veg_tbl(1:icate) 
      else if (name == "Z0VG") then
         read(string(indx+1:),*) z0vg_tbl(1:icate) 
      else if (name == "Z0HVG") then
         read(string(indx+1:),*) z0hvg_tbl(1:icate)
      else if (name == "CAPVG") then
         read(string(indx+1:),*) capvg_tbl(1:icate)
      ! Convert CAPVG_TBL from J m{-3} K{-1} to cal cm{-3} deg{-1}
         capvg_tbl = capvg_tbl * ( 1.0 / 4.1868 ) * 1.E-6
      else if (name == "EPSVG") then
         read(string(indx+1:),*) epsvg_tbl(1:icate)
      ! added by Chenghao Wang
      else if (name == "EPST") then
         read(string(indx+1:),*) epst_tbl(1:icate)
      else if (name == "TREEOPTION") then
         read(string(indx+1:),*) treeoption
      else if (name == "TTscheme") then
         read(string(indx+1:),*) ttscheme
	   else if (name == "ALBVG") then
         read(string(indx+1:),*) albvg_tbl(1:icate)
      else if (name == "ALBT") then
         read(string(indx+1:),*) albt_tbl(1:icate)							   
!for BEP
      else if (name == "STREET PARAMETERS") then

         STREETLOOP : do
            read(11,'(A512)', iostat=iostatus) string
            if (string(1:1) == "#") cycle STREETLOOP
            if (trim(string) == "") cycle STREETLOOP
            if (string == "END STREET PARAMETERS") exit STREETLOOP
            read(string, *) k ! , dirst, ws, bs
            numdir_tbl(k) = numdir_tbl(k) + 1
            read(string, *) k, street_direction_tbl(numdir_tbl(k),k), &
                               street_width_tbl(numdir_tbl(k),k), &
                               building_width_tbl(numdir_tbl(k),k)
         enddo STREETLOOP

      else if (name == "BUILDING HEIGHTS") then

         read(string(indx+1:),*) k
         HEIGHTLOOP : do
            read(11,'(A512)', iostat=iostatus) string
            if (string(1:1) == "#") cycle HEIGHTLOOP
            if (trim(string) == "") cycle HEIGHTLOOP
            if (string == "END BUILDING HEIGHTS") exit HEIGHTLOOP
            read(string,*) dummy_hgt, dummy_pct
            numhgt_tbl(k) = numhgt_tbl(k) + 1
            height_bin_tbl(numhgt_tbl(k), k) = dummy_hgt
            hpercent_bin_tbl(numhgt_tbl(k),k) = dummy_pct
            
         enddo HEIGHTLOOP
         pctsum = sum ( hpercent_bin_tbl(:,k) , mask=(hpercent_bin_tbl(:
         if ( pctsum /= 100.) then
            write (*,'(//,"Building height percentages for category ", I
            write (*,'("Currently, they sum to ", F6.2,/)') pctsum
            FATAL_ERROR('pctsum is not equal to 100.') 
         endif
      else if ( name == "Z0R") then
         read(string(indx+1:),*) Z0R_tbl(1:icate)
      else if ( name == "COP") then
         read(string(indx+1:),*) cop_tbl(1:icate)
      else if ( name == "BLDAC_FRC") then
         read(string(indx+1:),*) bldac_frc_tbl(1:icate)
      else if ( name == "COOLED_FRC") then
         read(string(indx+1:),*) cooled_frc_tbl(1:icate)
      else if ( name == "PWIN") then
         read(string(indx+1:),*) pwin_tbl(1:icate)
      else if ( name == "BETA") then
         read(string(indx+1:),*) beta_tbl(1:icate)
      else if ( name == "SW_COND") then
         read(string(indx+1:),*) sw_cond_tbl(1:icate)
      else if ( name == "TIME_ON") then
         read(string(indx+1:),*) time_on_tbl(1:icate)
      else if ( name == "TIME_OFF") then
         read(string(indx+1:),*) time_off_tbl(1:icate)
      else if ( name == "TARGTEMP") then
         read(string(indx+1:),*) targtemp_tbl(1:icate)
      else if ( name == "GAPTEMP") then
         read(string(indx+1:),*) gaptemp_tbl(1:icate)
      else if ( name == "TARGHUM") then
         read(string(indx+1:),*) targhum_tbl(1:icate)
      else if ( name == "GAPHUM") then
         read(string(indx+1:),*) gaphum_tbl(1:icate)
      else if ( name == "PERFLO") then
         read(string(indx+1:),*) perflo_tbl(1:icate)
      else if (name == "HSEQUIP") then
         read(string(indx+1:),*) hsequip_tbl(1:24)
      else if (name == "HSEQUIP_SCALE_FACTOR") then
         read(string(indx+1:),*) hsesf_tbl(1:icate)
      else if (name == "IRHO") then
         read(string(indx+1:),*) IRHO_TBL(1:24)
       else if ( name == "PV_FRAC_ROOF") then
         read(string(indx+1:),*) pv_frac_roof_tbl(1:icate)
     else if ( name == "GR_FRAC_ROOF") then
         read(string(indx+1:),*) gr_frac_roof_tbl(1:icate)
      else if (name == "GR_FLAG") then
         read(string(indx+1:),*) gr_flag_tbl
      else if (name == "GR_TYPE") then
         read(string(indx+1:),*) gr_type_tbl

!end BEP         
      else
         FATAL_ERROR('URBPARM.TBL: Unrecognized NAME = "'//trim(name)//'
      endif
   enddo READLOOP

   CLOSE(11)

   ! Assign a few table values that do not need to come from URBPARM.TBL

   Z0HB_TBL = 0.1 * Z0B_TBL
   Z0HG_TBL = 0.1 * Z0G_TBL

   DO LC = 1, ICATE

      ! HGT:  Normalized height
      HGT_TBL(LC) = ZR_TBL(LC) / ( ROAD_WIDTH(LC) + ROOF_WIDTH(LC) )

      ! R:  Normalized Roof Width (a.k.a. "building coverage ratio")
      R_TBL(LC)  = ROOF_WIDTH(LC) / ( ROAD_WIDTH(LC) + ROOF_WIDTH(LC) )

	  ! normalized rtree_tbl, dtree_tbl and htree_tbl                  ! ur
      RTREE_M_TBL(LC) = RTREE_TBL(LC)
      RTREE_TBL(LC) = RTREE_TBL(LC) / (ROAD_WIDTH(LC) + ROOF_WIDTH(LC))
      DTREE_TBL(LC) = DTREE_TBL(LC) / (ROAD_WIDTH(LC) + ROOF_WIDTH(LC))
      HTREE_TBL(LC) = HTREE_TBL(LC) / (ROAD_WIDTH(LC) + ROOF_WIDTH(LC))

      RW_M_TBL(LC) = ROAD_WIDTH(LC)								   
      RW_TBL(LC) = 1.0 - R_TBL(LC)
      BETR_TBL(LC) = 0.0
      BETB_TBL(LC) = 0.0
      BETG_TBL(LC) = 0.0

      ! The following urban canyon geometry parameters are following Mac
      
      ! Lambda_P :: Plan areal fraction, which corresponds to R for a 2-
      ! Lambda_F :: Frontal area index, which corresponds to HGT for a 2
      ! Cd       :: Drag coefficient ( 1.2 from Grimmond and Oke, 1998 )
      ! Alpha_macd :: Emperical coefficient ( 4.43 from Macdonald et al.
      ! Beta_macd  :: Correction factor for the drag coefficient ( 1.0 f

      Lambda_P = R_TBL(LC)
      Lambda_F = HGT_TBL(LC)
      Cd         = 1.2
      alpha_macd = 4.43 
      beta_macd  = 1.0


      ZDC_TBL(LC) = ZR_TBL(LC) * ( 1.0 + ( alpha_macd ** ( -Lambda_P ) )

      Z0C_TBL(LC) = ZR_TBL(LC) * ( 1.0 - ZDC_TBL(LC)/ZR_TBL(LC) ) * &
           exp (-(0.5 * beta_macd * Cd / (VonK**2) * ( 1.0-ZDC_TBL(LC)/Z

      IF (SF_URBAN_PHYSICS == 1) THEN
         ! Include roof height variability in Macdonald
         ! to parameterize Z0R as a function of ZR_SD (Standard Deviatio
         Lambda_FR  = SIGMA_ZED_TBL(LC) / ( ROAD_WIDTH(LC) + ROOF_WIDTH(
         Z0R_TBL(LC) = ZR_TBL(LC) * ( 1.0 - ZDC_TBL(LC)/ZR_TBL(LC) ) &
              * exp ( -(0.5 * beta_macd * Cd / (VonK**2) &
              * ( 1.0-ZDC_TBL(LC)/ZR_TBL(LC) ) * Lambda_FR )**(-0.5))
      ENDIF

      !
      ! Z0HC still one-tenth of Z0C, as before ?
      !

      Z0HC_TBL(LC) = 0.1 * Z0C_TBL(LC)

      !
      ! Calculate Sky View Factor:
      !
      DHGT=HGT_TBL(LC)/100.
      HGT=0.
      VFWS=0.
      HGT=HGT_TBL(LC)-DHGT/2.
      do k=1,99
         HGT=HGT-DHGT
         VFWS=VFWS+0.25*(1.-HGT/SQRT(HGT**2.+RW_TBL(LC)**2.))
      end do

     VFWS=VFWS/99.
     VFWS=VFWS*2.

     VFGS=1.-2.*VFWS*HGT_TBL(LC)/RW_TBL(LC)
     SVF_TBL(LC)=VFGS
   END DO

   deallocate(roof_width)
   deallocate(road_width)

   END SUBROUTINE urban_param_init
!=======================================================================
!
! subroutine urban_var_init: initialization of urban state variables
!
!=======================================================================
   SUBROUTINE urban_var_init(ISURBAN, TSURFACE0_URB,TLAYER0_URB,TDEEP0_U
                             ims,ime,jms,jme,kms,kme,num_soil_layers,   
                             LCZ_1,LCZ_2,LCZ_3,LCZ_4,LCZ_5,             
                             LCZ_6,LCZ_7,LCZ_8,LCZ_9,LCZ_10,LCZ_11,     
                             restart,sf_urban_physics,                  
                             XXXR_URB2D,XXXB_URB2D,XXXG_URB2D,XXXC_URB2D
                             TR_URB2D,TB_URB2D,TG_URB2D,TC_URB2D,QC_URB2
                             TRL_URB3D,TBL_URB3D,TGL_URB3D,             
                             SH_URB2D,LH_URB2D,G_URB2D,RN_URB2D,        
                             TS_URB2D,                                  
                             num_urban_ndm,                             
                             urban_map_zrd,                             
                             urban_map_zwd,                             
                             urban_map_gd,                              
                             urban_map_zd,                              
                             urban_map_zdf,                             
                             urban_map_bd,                              
                             urban_map_wd,                              
                             urban_map_gbd,                             
                             urban_map_fbd,                             
                             urban_map_zgrd,                            
                             num_urban_hi,                              
                             TRB_URB4D,TW1_URB4D,TW2_URB4D,TGB_URB4D,   
                             TLEV_URB3D,QLEV_URB3D,                     
                             TW1LEV_URB3D,TW2LEV_URB3D,                 
                             TGLEV_URB3D,TFLEV_URB3D,                   
                             SF_AC_URB3D,LF_AC_URB3D,CM_AC_URB3D,       
                             SFVENT_URB3D,LFVENT_URB3D,                 
                             SFWIN1_URB3D,SFWIN2_URB3D,                 
                             SFW1_URB3D,SFW2_URB3D,SFR_URB3D,SFG_URB3D, 
                             EP_PV_URB3D,T_PV_URB3D,                    
                             TRV_URB4D,QR_URB4D,QGR_URB3D,TGR_URB3D,    
                             DRAIN_URB4D,DRAINGR_URB3D,SFRV_URB3D,      
                             LFRV_URB3D,DGR_URB3D,DG_URB3D,LFR_URB3D,LFG
                             SMOIS_URB,                                 
                             LP_URB2D,HI_URB2D,LB_URB2D,                
                             HGT_URB2D,MH_URB2D,STDH_URB2D,             
                             LF_URB2D,                                  
                             CMCR_URB2D,TGR_URB2D,TGRL_URB3D,SMR_URB3D, 
                             DRELR_URB2D,DRELB_URB2D,DRELG_URB2D,       
                             FLXHUMR_URB2D, FLXHUMB_URB2D, FLXHUMG_URB2D
                             TVG_URB2D,XXXVG_URB2D,TVGL_URB3D,SMG_URB3D,
                             A_U_BEP,A_V_BEP,A_T_BEP,A_Q_BEP,           
                             A_E_BEP,B_U_BEP,B_V_BEP,                   
                             B_T_BEP,B_Q_BEP,B_E_BEP,DLG_BEP,           
                             DL_U_BEP,SF_BEP,VL_BEP,                    
                             FRC_URB2D, UTYPE_URB2D,USE_WUDAPT_LCZ)     
   IMPLICIT NONE

   INTEGER, INTENT(IN) :: ISURBAN, sf_urban_physics,use_wudapt_lcz
   INTEGER, INTENT(IN) :: LCZ_1,LCZ_2,LCZ_3,LCZ_4,LCZ_5,LCZ_6,LCZ_7,LCZ_
   INTEGER, INTENT(IN) :: ims,ime,jms,jme,kms,kme,num_soil_layers
   INTEGER, INTENT(IN) :: num_urban_ndm
   INTEGER, INTENT(IN) :: urban_map_zrd
   INTEGER, INTENT(IN) :: urban_map_zwd
   INTEGER, INTENT(IN) :: urban_map_gd
   INTEGER, INTENT(IN) :: urban_map_zd
   INTEGER, INTENT(IN) :: urban_map_zdf
   INTEGER, INTENT(IN) :: urban_map_bd
   INTEGER, INTENT(IN) :: urban_map_wd
   INTEGER, INTENT(IN) :: urban_map_gbd
   INTEGER, INTENT(IN) :: urban_map_fbd
   INTEGER, INTENT(IN) :: urban_map_zgrd
   INTEGER, INTENT(IN) :: num_urban_hi                                !m
!   INTEGER, INTENT(IN) :: num_roof_layers, num_wall_layers, num_road_la

   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(IN)                    ::
   REAL, DIMENSION( ims:ime, 1:num_soil_layers, jms:jme ), INTENT(IN) ::
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(IN)                    ::
   INTEGER, DIMENSION( ims:ime, jms:jme ), INTENT(IN)                 ::
   LOGICAL , INTENT(IN) :: restart
 
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: TR_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: TB_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: TG_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: TC_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: QC_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: XXXR_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: XXXB_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: XXXG_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: XXXC_URB2D

   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: DRELR_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: DRELB_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: DRELG_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: FLXHUMR_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: FLXHUMB_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: FLXHUMG_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: CMCR_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: TGR_URB2D

!   REAL, DIMENSION(ims:ime, 1:num_roof_layers, jms:jme), INTENT(INOUT) 
!   REAL, DIMENSION(ims:ime, 1:num_wall_layers, jms:jme), INTENT(INOUT) 
!   REAL, DIMENSION(ims:ime, 1:num_road_layers, jms:jme), INTENT(INOUT) 
   REAL, DIMENSION(ims:ime, 1:num_soil_layers, jms:jme), INTENT(INOUT) :
   REAL, DIMENSION(ims:ime, 1:num_soil_layers, jms:jme), INTENT(INOUT) :
   REAL, DIMENSION(ims:ime, 1:num_soil_layers, jms:jme), INTENT(INOUT) :
   REAL, DIMENSION(ims:ime, 1:num_soil_layers, jms:jme), INTENT(INOUT) :
   REAL, DIMENSION(ims:ime, 1:num_soil_layers, jms:jme), INTENT(INOUT) :

   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: SH_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: LH_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: G_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: RN_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: TS_URB2D

!-----------add for urban-nbs ----------------
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: TVG_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: TT_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: XXXVG_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: CMCG_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: FLXHUMVG_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: FLXHUMT_URB2D
   REAL, DIMENSION(ims:ime, 1:num_soil_layers, jms:jme), INTENT(INOUT) :
   REAL, DIMENSION(ims:ime, 1:num_soil_layers, jms:jme), INTENT(INOUT) :
!---------------- end ------------------										 
! multi-layer UCM variables
   REAL, DIMENSION(ims:ime, 1:urban_map_zrd, jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION(ims:ime, 1:urban_map_zwd, jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION(ims:ime, 1:urban_map_zwd, jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION(ims:ime, 1:urban_map_gd , jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION(ims:ime, 1:urban_map_bd , jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION(ims:ime, 1:urban_map_bd , jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION(ims:ime, 1:urban_map_wd , jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION(ims:ime, 1:urban_map_wd , jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION(ims:ime, 1:urban_map_gbd, jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION(ims:ime, 1:urban_map_fbd, jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: LF_AC_URB3D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: SF_AC_URB3D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: CM_AC_URB3D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: SFVENT_URB3D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: LFVENT_URB3D
   REAL, DIMENSION( ims:ime, 1:urban_map_wd, jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION( ims:ime, 1:urban_map_wd, jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION(ims:ime, 1:urban_map_zd , jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION(ims:ime, 1:urban_map_zd , jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION(ims:ime, 1:urban_map_zdf, jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION(ims:ime, 1:num_urban_ndm, jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: EP_PV_URB3D!GRZ
   REAL, DIMENSION( ims:ime, 1:urban_map_zdf,jms:jme ), INTENT(INOUT) ::
   REAL, DIMENSION( ims:ime, 1:urban_map_zgrd, jms:jme),INTENT(INOUT) ::
   REAL, DIMENSION( ims:ime, 1:urban_map_zgrd, jms:jme),INTENT(INOUT) ::
   REAL, DIMENSION( ims:ime,jms:jme), INTENT(INOUT) :: QGR_URB3D ! GRZ
   REAL, DIMENSION( ims:ime,jms:jme), INTENT(INOUT) :: TGR_URB3D ! GRZ
   REAL, DIMENSION( ims:ime, 1:urban_map_zdf, jms:jme),INTENT(INOUT) :: 
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: DRAINGR_URB3D  
   REAL, DIMENSION( ims:ime, 1:urban_map_zdf, jms:jme),INTENT(INOUT) :: 
   REAL, DIMENSION( ims:ime, 1:urban_map_zdf, jms:jme),INTENT(INOUT) :: 
   REAL, DIMENSION( ims:ime, 1:urban_map_zdf, jms:jme ),INTENT(INOUT) ::
   REAL, DIMENSION( ims:ime, 1:num_urban_ndm, jms:jme ),INTENT(INOUT) ::
   REAL, DIMENSION( ims:ime, 1:urban_map_zdf, jms:jme ),INTENT(INOUT) ::
   REAL, DIMENSION( ims:ime, 1:num_urban_ndm, jms:jme ), INTENT(INOUT) :
   REAL, DIMENSION( ims:ime, 1:num_soil_layers, jms:jme ), INTENT(IN) ::
   REAL, DIMENSION( ims:ime,1:num_urban_hi , jms:jme), INTENT(INOUT) :: 
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: LP_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: LB_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: HGT_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: MH_URB2D
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: STDH_URB2D
   REAL, DIMENSION( ims:ime, 4,jms:jme ), INTENT(INOUT) :: LF_URB2D
   REAL, DIMENSION(ims:ime, kms:kme, jms:jme), INTENT(INOUT) :: A_U_BEP
   REAL, DIMENSION(ims:ime, kms:kme, jms:jme), INTENT(INOUT) :: A_V_BEP
   REAL, DIMENSION(ims:ime, kms:kme, jms:jme), INTENT(INOUT) :: A_T_BEP
   REAL, DIMENSION(ims:ime, kms:kme, jms:jme), INTENT(INOUT) :: A_Q_BEP
   REAL, DIMENSION(ims:ime, kms:kme, jms:jme), INTENT(INOUT) :: A_E_BEP
   REAL, DIMENSION(ims:ime, kms:kme, jms:jme), INTENT(INOUT) :: B_U_BEP
   REAL, DIMENSION(ims:ime, kms:kme, jms:jme), INTENT(INOUT) :: B_V_BEP
   REAL, DIMENSION(ims:ime, kms:kme, jms:jme), INTENT(INOUT) :: B_T_BEP
   REAL, DIMENSION(ims:ime, kms:kme, jms:jme), INTENT(INOUT) :: B_Q_BEP
   REAL, DIMENSION(ims:ime, kms:kme, jms:jme), INTENT(INOUT) :: B_E_BEP
   REAL, DIMENSION(ims:ime, kms:kme, jms:jme), INTENT(INOUT) :: VL_BEP
   REAL, DIMENSION(ims:ime, kms:kme, jms:jme), INTENT(INOUT) :: DLG_BEP
   REAL, DIMENSION(ims:ime, kms:kme,jms:jme),INTENT(INOUT) :: SF_BEP
   REAL, DIMENSION(ims:ime, kms:kme, jms:jme), INTENT(INOUT) :: DL_U_BEP
!
   REAL, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: FRC_URB2D
   INTEGER, DIMENSION( ims:ime, jms:jme ), INTENT(INOUT) :: UTYPE_URB2D
   INTEGER                                            :: UTYPE_URB
!FS
   INTEGER :: SWITCH_URB

   INTEGER :: I,J,K,CHECK

   CHECK = 0

   DO I=ims,ime
    DO J=jms,jme

!      XXXR_URB2D(I,J)=0.
!      XXXB_URB2D(I,J)=0.
!      XXXG_URB2D(I,J)=0.
!      XXXC_URB2D(I,J)=0.

      SH_URB2D(I,J)=0.
      LH_URB2D(I,J)=0.
      G_URB2D(I,J)=0.
      RN_URB2D(I,J)=0.
      
!m
!FS   FRC_URB2D(I,J)=0.
      UTYPE_URB2D(I,J)=0
      distributed_aerodynamics_check: IF (distributed_aerodynamics_optio
        IF (IVGTYP(I, J) == ISURBAN) THEN
          UTYPE_URB2D(I, J) = 2
        ELSE
          UTYPE_URB2D(I, J) = 0
        END IF
      ELSE																			   
      SWITCH_URB=1

            IF( IVGTYP(I,J) == ISURBAN)  THEN
               IF(use_wudapt_lcz==0) THEN
                  UTYPE_URB2D(I,J) = 2  ! for default. high-intensity
               ELSE
                  UTYPE_URB2D(I,J) = 5  ! for default. open mid-rise
               ENDIF
            ELSE IF( IVGTYP(I,J) == LCZ_1) THEN
               UTYPE_URB2D(I,J) = 1
            ELSE IF( IVGTYP(I,J) == LCZ_2) THEN
               UTYPE_URB2D(I,J) = 2
            ELSE IF( IVGTYP(I,J) == LCZ_3) THEN
               UTYPE_URB2D(I,J) = 3
            ELSE IF( IVGTYP(I,J) == LCZ_4) THEN
               UTYPE_URB2D(I,J) = 4
            ELSE IF( IVGTYP(I,J) == LCZ_5) THEN
               UTYPE_URB2D(I,J) = 5
            ELSE IF( IVGTYP(I,J) == LCZ_6) THEN
               UTYPE_URB2D(I,J) = 6
            ELSE IF( IVGTYP(I,J) == LCZ_7) THEN
               UTYPE_URB2D(I,J) = 7
            ELSE IF( IVGTYP(I,J) == LCZ_8) THEN
               UTYPE_URB2D(I,J) = 8
            ELSE IF( IVGTYP(I,J) == LCZ_9) THEN
               UTYPE_URB2D(I,J) = 9
            ELSE IF( IVGTYP(I,J) == LCZ_10) THEN
               UTYPE_URB2D(I,J) = 10
            ELSE IF( IVGTYP(I,J) == LCZ_11) THEN
               UTYPE_URB2D(I,J) = 11
            ELSE
               SWITCH_URB=0
            ENDIF

            IF (SWITCH_URB == 1) THEN
               UTYPE_URB = UTYPE_URB2D(I,J)  ! for default. high-intensi
               IF (HGT_URB2D(I,J)>0.) THEN
                  CONTINUE
               ELSE
                  WRITE(mesg,*) 'USING DEFAULT URBAN MORPHOLOGY'
                  WRITE_MESSAGE(mesg)
                  LP_URB2D(I,J)=0.
                  LB_URB2D(I,J)=0.
                  HGT_URB2D(I,J)=0.
                  IF ( sf_urban_physics == 1 ) THEN
                     MH_URB2D(I,J)=0.
                     STDH_URB2D(I,J)=0.
                     DO K=1,4
                       LF_URB2D(I,K,J)=0.
                     ENDDO
                  ELSE IF ( ( sf_urban_physics == 2 ) .or. ( sf_urban_ph
                     DO K=1,num_urban_hi
                        HI_URB2D(I,K,J)=0.
                     ENDDO
                  ENDIF
               ENDIF
                IF (FRC_URB2D(I,J)>0.and.FRC_URB2D(I,J)<=1.) THEN
                  CONTINUE
                ELSE
                  WRITE(mesg,*) 'WARNING, FRC_URB2D = 0 BUT IVGTYP IS UR
                  WRITE_MESSAGE(mesg)
                  WRITE(mesg,*) 'WARNING, THE URBAN FRACTION WILL BE REA
                  WRITE_MESSAGE(mesg)
                  FRC_URB2D(I,J) = FRC_URB_TBL(UTYPE_URB)
                ENDIF
            ELSE
                FRC_URB2D(I,J)=0.
                LP_URB2D(I,J)=0.
                LB_URB2D(I,J)=0.
                HGT_URB2D(I,J)=0.
                IF ( sf_urban_physics == 1 ) THEN
                   MH_URB2D(I,J)=0.
                   STDH_URB2D(I,J)=0.
                   DO K=1,4
                      LF_URB2D(I,K,J)=0.
                   ENDDO
                ELSE IF ( ( sf_urban_physics == 2 ) .or. ( sf_urban_phys
                   DO K=1,num_urban_hi
                      HI_URB2D(I,K,J)=0.
                   ENDDO
                ENDIF
            ENDIF
      END IF distributed_aerodynamics_check										   


      QC_URB2D(I,J)=0.01

       IF (.not.restart) THEN

      XXXR_URB2D(I,J)=0.
      XXXB_URB2D(I,J)=0.
      XXXG_URB2D(I,J)=0.
      XXXC_URB2D(I,J)=0.										

      IF ( sf_urban_physics == 1 ) THEN
      DRELR_URB2D(I,J) = 0.
      DRELB_URB2D(I,J) = 0.
      DRELG_URB2D(I,J) = 0.
      FLXHUMR_URB2D(I,J) = 0.
      FLXHUMB_URB2D(I,J) = 0.
      FLXHUMG_URB2D(I,J) = 0.
      FLXHUMVG_URB2D(I,J) = 0. ! add in urban-nbs
      FLXHUMT_URB2D(I,J) = 0. ! add in urban-nbs											 									
      CMCR_URB2D(I,J)  = 0.
      CMCG_URB2D(I,J)  = 0. ! add in urban-nbs										  
      TGR_URB2D(I,J)=TSURFACE0_URB(I,J)+0.
      TVG_URB2D(I,J)=TSURFACE0_URB(I,J)+0.  ! add in urban-nbs
      TT_URB2D(I,J) =TSURFACE0_URB(I,J)+0.  ! add in urban-nbs	
      XXXVG_URB2D(I,J)=0. ! add in urban-nbs	  
      ENDIF

      TC_URB2D(I,J)=TSURFACE0_URB(I,J)+0.
      TR_URB2D(I,J)=TSURFACE0_URB(I,J)+0.
      TB_URB2D(I,J)=TSURFACE0_URB(I,J)+0.
      TG_URB2D(I,J)=TSURFACE0_URB(I,J)+0.
!
      TS_URB2D(I,J)=TSURFACE0_URB(I,J)+0.

!     DO K=1,num_roof_layers
!     DO K=1,num_soil_layers
!         TRL_URB3D(I,1,J)=TLAYER0_URB(I,1,J)+0.
!         TRL_URB3D(I,2,J)=TLAYER0_URB(I,2,J)+0.
!         TRL_URB3D(I,3,J)=TLAYER0_URB(I,3,J)+0.
!         TRL_URB3D(I,4,J)=TLAYER0_URB(I,4,J)+0.

          TRL_URB3D(I,1,J)=TLAYER0_URB(I,1,J)+0.
          TRL_URB3D(I,2,J)=0.5*(TLAYER0_URB(I,1,J)+TLAYER0_URB(I,2,J))
          TRL_URB3D(I,3,J)=TLAYER0_URB(I,2,J)+0.
          TRL_URB3D(I,4,J)=TLAYER0_URB(I,2,J)+(TLAYER0_URB(I,3,J)-TLAYER

      IF ( sf_urban_physics == 1 ) THEN
          TGRL_URB3D(I,1,J)=TLAYER0_URB(I,1,J)+0.
          TGRL_URB3D(I,2,J)=0.5*(TLAYER0_URB(I,1,J)+TLAYER0_URB(I,2,J))
          TGRL_URB3D(I,3,J)=TLAYER0_URB(I,2,J)+0.
          TGRL_URB3D(I,4,J)=TLAYER0_URB(I,2,J)+(TLAYER0_URB(I,3,J)-TLAYE

          TVGL_URB3D(I,1,J)=TLAYER0_URB(I,1,J)+0.                       
          TVGL_URB3D(I,2,J)=0.5*(TLAYER0_URB(I,1,J)+TLAYER0_URB(I,2,J))
          TVGL_URB3D(I,3,J)=TLAYER0_URB(I,2,J)+0.
          TVGL_URB3D(I,4,J)=TLAYER0_URB(I,2,J)+(TLAYER0_URB(I,3,J)-TLAYE
          SMR_URB3D(I,1,J)=0.2
          SMR_URB3D(I,2,J)=0.2
          SMR_URB3D(I,3,J)=0.2
          SMR_URB3D(I,4,J)=0.
          SMG_URB3D(I,1,J)=0.2  ! add in urban-nbs
          SMG_URB3D(I,2,J)=0.2
          SMG_URB3D(I,3,J)=0.2
          SMG_URB3D(I,4,J)=0.0											  
      ENDIF
!     END DO

!      DO K=1,num_wall_layers
!      DO K=1,num_soil_layers
!m        TBL_URB3D(I,1,J)=TLAYER0_URB(I,1,J)+0.
!m        TBL_URB3D(I,2,J)=TLAYER0_URB(I,2,J)+0.
!m        TBL_URB3D(I,3,J)=TLAYER0_URB(I,3,J)+0.
!m        TBL_URB3D(I,4,J)=TLAYER0_URB(I,4,J)+0.

        TBL_URB3D(I,1,J)=TLAYER0_URB(I,1,J)+0.
        TBL_URB3D(I,2,J)=0.5*(TLAYER0_URB(I,1,J)+TLAYER0_URB(I,2,J))
        TBL_URB3D(I,3,J)=TLAYER0_URB(I,2,J)+0.
        TBL_URB3D(I,4,J)=TLAYER0_URB(I,2,J)+(TLAYER0_URB(I,3,J)-TLAYER0_

!      END DO

!      DO K=1,num_road_layers
      DO K=1,num_soil_layers
        TGL_URB3D(I,K,J)=TLAYER0_URB(I,K,J)+0.
      END DO
      
! multi-layer urban
       IF((SF_URBAN_PHYSICS.eq.2).OR.(SF_URBAN_PHYSICS.eq.3)) THEN
        IF (UTYPE_URB2D(I,J) > 0) THEN
           TRB_URB4D(I,:,J)=TBLEND_TBL(UTYPE_URB2D(I,J))
           TW1_URB4D(I,:,J)=TBLEND_TBL(UTYPE_URB2D(I,J))
           TW2_URB4D(I,:,J)=TBLEND_TBL(UTYPE_URB2D(I,J))
        ELSE
           TRB_URB4D(I,:,J)=tlayer0_urb(I,1,J)
           TW1_URB4D(I,:,J)=tlayer0_urb(I,1,J)
           TW2_URB4D(I,:,J)=tlayer0_urb(I,1,J)
        ENDIF
        TGB_URB4D(I,:,J)=tlayer0_urb(I,1,J)
        SFW1_URB3D(I,:,J)=0.
        SFW2_URB3D(I,:,J)=0.
        SFR_URB3D(I,:,J)=0.
        SFG_URB3D(I,:,J)=0.
       
       ENDIF 
              
      if (SF_URBAN_PHYSICS.EQ.3) then
         LF_AC_URB3D(I,J)=0.
         SF_AC_URB3D(I,J)=0.
         CM_AC_URB3D(I,J)=0.
         SFVENT_URB3D(I,J)=0.
         LFVENT_URB3D(I,J)=0.
         EP_PV_URB3D(I,J)=0.
         T_PV_URB3D(I,:,J)=tlayer0_urb(I,1,J)
         TGR_URB3D(I,J)=tlayer0_urb(I,1,J)
         QR_URB4D(I,:,J)=SMOIS_URB(I,1,J)
         DRAIN_URB4D(I,:,J)=0. !GRZ
         SFRV_URB3D(I,:,J)=0.                !GRZ
         LFRV_URB3D(I,:,J)=0.                !GRZ
         DGR_URB3D(I,:,J)=0.  !GRZ
         DG_URB3D(I,:,J)=0.
         LFR_URB3D(I,:,J)=0.
         LFG_URB3D(I,:,J)=0.
         QGR_URB3D(I,J)=SMOIS_URB(I,1,J)  !GRZ
         TGR_URB3D(I,J)=0.
         DRAINGR_URB3D(I,J)=0. !GRZ

       IF (UTYPE_URB2D(I,J) > 0) THEN
        TRV_URB4D(I,:,J)=TBLEND_TBL(UTYPE_URB2D(I,J))
       ELSE
       TRV_URB4D(I,:,J)=tlayer0_urb(I,1,J) !GRZ
      ENDIF

            TLEV_URB3D(I,:,J)=tlayer0_urb(I,1,J)
            TW1LEV_URB3D(I,:,J)=tlayer0_urb(I,1,J)
            TW2LEV_URB3D(I,:,J)=tlayer0_urb(I,1,J)
            TGLEV_URB3D(I,:,J)=tlayer0_urb(I,1,J)
            TFLEV_URB3D(I,:,J)=tlayer0_urb(I,1,J)
            QLEV_URB3D(I,:,J)=0.01
            SFWIN1_URB3D(I,:,J)=0.
            SFWIN2_URB3D(I,:,J)=0.
!rm         LF_AC_URB3D(I,J)=0.
!rm         SF_AC_URB3D(I,J)=0.
!rm         CM_AC_URB3D(I,J)=0.
!rm         SFVENT_URB3D(I,J)=0.
!rm         LFVENT_URB3D(I,J)=0.

      endif

!      IF( sf_urban_physics .EQ. 2 )THEN
      IF((SF_URBAN_PHYSICS.eq.2).OR.(SF_URBAN_PHYSICS.eq.3)) THEN
      DO K= KMS,KME
          SF_BEP(I,K,J)=1.
          VL_BEP(I,K,J)=1.
          A_U_BEP(I,K,J)=0.
          A_V_BEP(I,K,J)=0.
          A_T_BEP(I,K,J)=0.
          A_E_BEP(I,K,J)=0.
          A_Q_BEP(I,K,J)=0.
          B_U_BEP(I,K,J)=0.
          B_V_BEP(I,K,J)=0.
          B_T_BEP(I,K,J)=0.
          B_E_BEP(I,K,J)=0.
          B_Q_BEP(I,K,J)=0.
          DLG_BEP(I,K,J)=0.
          DL_U_BEP(I,K,J)=0.
      END DO
      ENDIF       !sf_urban_physics=2
     ENDIF        !restart


      IF (CHECK.EQ.0)THEN
      IF(IVGTYP(I,J).EQ.1)THEN
        write(mesg,*) 'Sample of Urban settings'
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'TSURFACE0_URB',TSURFACE0_URB(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'TDEEP0_URB', TDEEP0_URB(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'IVGTYP',IVGTYP(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'TR_URB2D',TR_URB2D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'TB_URB2D',TB_URB2D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'TG_URB2D',TG_URB2D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'TC_URB2D',TC_URB2D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'QC_URB2D',QC_URB2D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'XXXR_URB2D',XXXR_URB2D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'SH_URB2D',SH_URB2D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'LH_URB2D',LH_URB2D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'G_URB2D',G_URB2D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'RN_URB2D',RN_URB2D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'TS_URB2D',TS_URB2D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'LF_AC_URB3D', LF_AC_URB3D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'SF_AC_URB3D', SF_AC_URB3D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'CM_AC_URB3D', CM_AC_URB3D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'SFVENT_URB3D', SFVENT_URB3D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'LFVENT_URB3D', LFVENT_URB3D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'FRC_URB2D', FRC_URB2D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'UTYPE_URB2D', UTYPE_URB2D(I,J)
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'I',I,'J',J
        WRITE_MESSAGE(mesg)
        write(mesg,*) 'num_urban_hi', num_urban_hi
        WRITE_MESSAGE(mesg)
        CHECK = 1
       END IF
       END IF

    END DO
   END DO
   RETURN
   END SUBROUTINE urban_var_init
!=======================================================================
!
!  force_restore
!
!=======================================================================
   SUBROUTINE force_restore(CAP,AKS,DELT,S,R,H,LE,TSLEND,TSP,TS)

     REAL, INTENT(IN)  :: CAP,AKS,DELT,S,R,H,LE,TSLEND,TSP
     REAL, INTENT(OUT) :: TS
     REAL              :: C1,C2

     C2=24.*3600./2./3.14159
     C1=SQRT(0.5*C2*CAP*AKS)

     TS = TSP + DELT*( (S+R-H-LE)/C1 -(TSP-TSLEND)/C2 )

   END SUBROUTINE force_restore
!=======================================================================
!
!  bisection (not used)
!
!=======================================================================
   SUBROUTINE bisection(TSP,PS,S,EPS,RX,SIG,RHO,CP,CH,UA,QA,TA,EL,BET,AK

     REAL, INTENT(IN) :: TSP,PS,S,EPS,RX,SIG,RHO,CP,CH,UA,QA,TA,EL,BET,A
     REAL, INTENT(OUT) :: TS
     REAL :: ES,QS0,R,H,ELE,G0,F1,F

     TS1 = TSP - 5.
     TS2 = TSP + 5.

     DO ITERATION = 1,22

       ES=6.11*EXP( (2.5*10.**6./461.51)*(TS1-273.15)/(273.15*TS1) )
       QS0=0.622*ES/(PS-0.378*ES)
       R=EPS*(RX-SIG*(TS1**4.)/60.)
       H=RHO*CP*CH*UA*(TS1-TA)*100.
       ELE=RHO*EL*CH*UA*BET*(QS0-QA)*100.
       G0=AKS*(TS1-TSL)/(DZ/2.)
       F1= S + R - H - ELE - G0

       TS=0.5*(TS1+TS2)

       ES=6.11*EXP( (2.5*10.**6./461.51)*(TS-273.15)/(273.15*TS) )
       QS0=0.622*ES/(PS-0.378*ES) 
       R=EPS*(RX-SIG*(TS**4.)/60.)
       H=RHO*CP*CH*UA*(TS-TA)*100.
       ELE=RHO*EL*CH*UA*BET*(QS0-QA)*100.
       G0=AKS*(TS-TSL)/(DZ/2.)
       F = S + R - H - ELE - G0

       IF (F1*F > 0.0) THEN
         TS1=TS
        ELSE
         TS2=TS
       END IF

     END DO

     RETURN
END SUBROUTINE bisection
!=======================================================================

SUBROUTINE SFCDIF_URB (ZLM,Z0,THZ0,THLM,SFCSPD,AKANDA,AKMS,AKHS,RLMO,CD,

! ----------------------------------------------------------------------
! SUBROUTINE SFCDIF_URB (Urban version of SFCDIF_off)
! ----------------------------------------------------------------------
! CALCULATE SURFACE LAYER EXCHANGE COEFFICIENTS VIA ITERATIVE PROCESS.
! SEE CHEN ET AL (1997, BLM)
! ----------------------------------------------------------------------

      IMPLICIT NONE
      REAL     WWST, WWST2, G, VKRM, EXCM, BETA, BTG, ELFC, WOLD, WNEW
      REAL     PIHF, EPSU2, EPSUST, EPSIT, EPSA, ZTMIN, ZTMAX, HPBL,    
     & SQVISC
      REAL     RIC, RRIC, FHNEU, RFC,RLMO_THR, RFAC, ZZ, PSLMU, PSLMS, P
     & PSLHS
      REAL     XX, PSPMU, YY, PSPMS, PSPHU, PSPHS, ZLM, Z0, THZ0, THLM
      REAL     SFCSPD, AKANDA, AKMS, AKHS, ZU, ZT, RDZ, CXCH
      REAL     DTHV, DU2, BTGH, WSTAR2, USTAR, ZSLU, ZSLT, RLOGU, RLOGT
      REAL     RLMO, ZETALT, ZETALU, ZETAU, ZETAT, XLU4, XLT4, XU4, XT4
      REAL, INTENT(OUT), OPTIONAL :: ZT_OUT
      REAL, INTENT(IN), OPTIONAL :: VEGFRAC
!CC   ......REAL ZTFC

      REAL     XLU, XLT, XU, XT, PSMZ, SIMM, PSHZ, SIMH, USTARK, RLMN,  
     &         RLMA

      INTEGER  ITRMX, ILECH, ITR
      REAL,    INTENT(OUT) :: CD
      PARAMETER                                                         
     &        (WWST = 1.2,WWST2 = WWST * WWST,G = 9.8,VKRM = 0.40,      
     &         EXCM = 0.001                                             
     &        ,BETA = 1./270.,BTG = BETA * G,ELFC = VKRM * BTG          
     &                  ,WOLD =.15,WNEW = 1. - WOLD,ITRMX = 05,         
     &                   PIHF = 3.14159265/2.)
      PARAMETER                                                         
     &         (EPSU2 = 1.E-4,EPSUST = 0.07,EPSIT = 1.E-4,EPSA = 1.E-8  
     &         ,ZTMIN = -5.,ZTMAX = 1.,HPBL = 1000.0                    
     &          ,SQVISC = 258.2)
      PARAMETER                                                         
     &       (RIC = 0.183,RRIC = 1.0/ RIC,FHNEU = 0.8,RFC = 0.191       
     &        ,RLMO_THR = 0.001,RFAC = RIC / (FHNEU * RFC * RFC))

! ----------------------------------------------------------------------
! NOTE: THE TWO CODE BLOCKS BELOW DEFINE FUNCTIONS
! THIS ROUTINE SFCDIF CAN HANDLE BOTH OVER OPEN WATER (SEA, OCEAN) AND
! OVER SOLID SURFACE (LAND, SEA-ICE).
! ----------------------------------------------------------------------
! ----------------------------------------------------------------------
! LECH'S SURFACE FUNCTIONS               ! E.q A7&A8
! ----------------------------------------------------------------------
      PSLMU (ZZ)= -0.96* log (1.0-4.5* ZZ)
      PSLMS (ZZ)= (ZZ/RFC) -2.076* (1. -1./ (ZZ +1.))
      PSLHU (ZZ)= -0.96* log (1.0-4.5* ZZ)
      PSLHS (ZZ)= ZZ * RFAC -2.076* (1. - exp(-1.2 * ZZ))        ! bug f
! ----------------------------------------------------------------------
! PAULSON'S SURFACE FUNCTIONS             ! E.q A5&A6
! ----------------------------------------------------------------------
      PSPMU (XX)= -2.* log ( (XX +1.)*0.5) - log ( (XX * XX +1.)*0.5) +2
      PSPMS (YY)= 5.* YY
      PSPHU (XX)= -2.* log ( (XX * XX +1.)*0.5)
      PSPHS (YY)= 5.* YY

! ----------------------------------------------------------------------
!     ZTFC: RATIO OF ZOH/ZOM  LESS OR EQUAL THAN 1
!     C......ZTFC=0.1
!     CZIL: CONSTANT C IN Zilitinkevich, S. S.1995,:NOTE ABOUT ZT
! ----------------------------------------------------------------------
      ILECH = 0

! ----------------------------------------------------------------------
!      ZILFC = - CZIL * VKRM * SQVISC
!     C.......ZT=Z0*ZTFC
      ZU = Z0               ! momentum roughness length, here set ZU = Z
      RDZ = 1./ ZLM         ! ZLM is initial mixing length
      CXCH = EXCM * RDZ     ! used to limit the AKHS (kinematic heat tra
      DTHV = THLM - THZ0    ! Theta_V term in Obukhov Length, which is t

! ----------------------------------------------------------------------
! BELJARS CORRECTION OF USTAR   ! used to correct friction velocity
! ----------------------------------------------------------------------
      DU2 = MAX (SFCSPD * SFCSPD,EPSU2)
!cc   If statements to avoid TANGENT LINEAR problems near zero
      BTGH = BTG * HPBL
      IF (BTGH * AKHS * DTHV .ne. 0.0) THEN
         WSTAR2 = WWST2* ABS (BTGH * AKHS * DTHV)** (2./3.)
      ELSE
         WSTAR2 = 0.0
      END IF

! ----------------------------------------------------------------------
! ZILITINKEVITCH APPROACH FOR ZT
! ----------------------------------------------------------------------
      USTAR = MAX (SQRT (AKMS * SQRT (DU2+ WSTAR2)),EPSUST)    ! give an

! ----------------------------------------------------------------------
! KCL/TL Try Kanda approach instead (Kanda et al. 2007, JAMC)
!      ZT = EXP (ZILFC * SQRT (USTAR * Z0))* Z0
      IF (PRESENT(VEGFRAC)) THEN       ! commented out in HRLDAS
        ! Kawai et al. (2009) JAMC
        ZT = EXP (2.0-(AKANDA-0.9*VEGFRAC**0.29)*(SQVISC**2 * USTAR * Z0
      ELSE
        ZT = EXP (2.0-AKANDA*(SQVISC**2 * USTAR * Z0)**0.25)* Z0   ! the
      END IF
      
      ZSLU = ZLM + ZU      ! effective momentum surface layer depth

      ZSLT = ZLM + ZT      ! effective thermal surface layer depth
      RLOGU = log (ZSLU / ZU)

      RLOGT = log (ZSLT / ZT)

      RLMO = ELFC * AKHS * DTHV / USTAR **3      ! RLMO: 1/Obukhov lengt
! ----------------------------------------------------------------------
! 1./MONIN-OBUKKHOV LENGTH-SCALE
! ----------------------------------------------------------------------
      DO ITR = 1,ITRMX
         ZETALT = MAX (ZSLT * RLMO,ZTMIN)   ! before each iternation, fi
         RLMO = ZETALT / ZSLT
         ZETALU = ZSLU * RLMO
         ZETAU = ZU * RLMO   ! dimensionless stability parameter for mom
         ZETAT = ZT * RLMO   ! dimensionless stability parameter for hea


         IF (ILECH .eq. 0) THEN
            IF (RLMO .lt. 0.0)THEN       ! unstable condition where ζ<0
               XLU4 = 1. -16.* ZETALU
               XLT4 = 1. -16.* ZETALT
               XU4 = 1. -16.* ZETAU

               XT4 = 1. -16.* ZETAT
               XLU = SQRT (SQRT (XLU4))
               XLT = SQRT (SQRT (XLT4))
               XU = SQRT (SQRT (XU4))

               XT = SQRT (SQRT (XT4))

               PSMZ = PSPMU (XU)
               SIMM = PSPMU (XLU) - PSMZ + RLOGU
               PSHZ = PSPHU (XT)
               SIMH = PSPHU (XLT) - PSHZ + RLOGT
            ELSE                         ! stable condition where ζ>0
               ZETALU = MIN (ZETALU,ZTMAX)
               ZETALT = MIN (ZETALT,ZTMAX)
               PSMZ = PSPMS (ZETAU)
               SIMM = PSPMS (ZETALU) - PSMZ + RLOGU
               PSHZ = PSPHS (ZETAT)
               SIMH = PSPHS (ZETALT) - PSHZ + RLOGT
            END IF
! ----------------------------------------------------------------------
! LECH'S FUNCTIONS
! ----------------------------------------------------------------------
         ELSE
            IF (RLMO .lt. 0.)THEN
               PSMZ = PSLMU (ZETAU)
               SIMM = PSLMU (ZETALU) - PSMZ + RLOGU
               PSHZ = PSLHU (ZETAT)
               SIMH = PSLHU (ZETALT) - PSHZ + RLOGT
            ELSE
               ZETALU = MIN (ZETALU,ZTMAX)
               ZETALT = MIN (ZETALT,ZTMAX)
               PSMZ = PSLMS (ZETAU)
               SIMM = PSLMS (ZETALU) - PSMZ + RLOGU
               PSHZ = PSLHS (ZETAT)
               SIMH = PSLHS (ZETALT) - PSHZ + RLOGT
            END IF
         END IF
! ----------------------------------------------------------------------
! BELJAARS CORRECTION FOR USTAR                  ! BELJAARS conflict wit
! ----------------------------------------------------------------------

            USTAR = MAX (SQRT (AKMS * SQRT (DU2+ WSTAR2)),EPSUST)     ! 
            !KCL/TL
            !ZT = EXP (ZILFC * SQRT (USTAR * Z0))* Z0
            IF (PRESENT(VEGFRAC)) THEN      ! they comment this in the n
              ! Kawai et al. (2009) JAMC
              ZT = EXP (2.0-(AKANDA-0.9*VEGFRAC**0.29)*(SQVISC**2 * USTA
            ELSE									  
            ZT = EXP (2.0-AKANDA*(SQVISC**2 * USTAR * Z0)**0.25)* Z0    
            END IF				  
            ZSLT = ZLM + ZT
            RLOGT = log (ZSLT / ZT)
            USTARK = USTAR * VKRM
            AKMS = MAX (USTARK / SIMM,CXCH)    ! update AKMS and AKHS
            AKHS = MAX (USTARK / SIMH,CXCH)
!
         IF (BTGH * AKHS * DTHV .ne. 0.0) THEN
            WSTAR2 = WWST2* ABS (BTGH * AKHS * DTHV)** (2./3.)    ! upda
         ELSE
            WSTAR2 = 0.0
         END IF
!-----------------------------------------------------------------------
         RLMN = ELFC * AKHS * DTHV / USTAR **3     ! updata the 1/L
!-----------------------------------------------------------------------
!     IF(ABS((RLMN-RLMO)/RLMA).LT.EPSIT)    GO TO 110
!-----------------------------------------------------------------------
         RLMA = RLMO * WOLD+ RLMN * WNEW      !  performe a weighted ave
!-----------------------------------------------------------------------
         RLMO = RLMA     ! assgin to the RLMO and finally get inversed M

      END DO

      CD = USTAR*USTAR/SFCSPD**2    ! calculate the drag coefficient
	  IF (PRESENT(ZT_OUT)) ZT_OUT = ZT	 ! they comment this in the new vers
! ----------------------------------------------------------------------
  END SUBROUTINE SFCDIF_URB
! ----------------------------------------------------------------------
!=======================================================================
!  DIREVAP 
!  CALCULATE DIRECT SOIL EVAPORATION
!=======================================================================
   SUBROUTINE DIREVAP (EDIR,ETP,SMC,SHDFAC,SMCMAX,SMCDRY,FXEXP)

     REAL, INTENT(IN)  :: ETP,SMC,SHDFAC,SMCMAX,SMCDRY,FXEXP
     REAL, INTENT(OUT) :: EDIR
     REAL              :: FX, SRATIO

! ----------------------------------------------------------------------
! FX > 1 REPRESENTS DEMAND CONTROL
! FX < 1 REPRESENTS FLUX CONTROL
! ----------------------------------------------------------------------
      SRATIO = (SMC - SMCDRY) / (SMCMAX - SMCDRY)
      IF (SRATIO > 0.) THEN
        FX = SRATIO**FXEXP
        FX = MAX ( MIN ( FX, 1. ) ,0. )
      ELSE
        FX = 0.
      ENDIF
      EDIR = FX * ( 1.0- SHDFAC ) * ETP * 0.001
 END SUBROUTINE DIREVAP
!=======================================================================
!  TRANSP
!  CALCULATE EVAPOTRANSPIRATION FOR VEGETATIO SURFACE
!=======================================================================
      
     SUBROUTINE TRANSP (ETT,ET,EC,SHDFAC,ETP1,CMC,CFACTR,CMCMAX,LAI,RSMI
                        TS,TA,QA,SMC,SMCWLT,SMCREF,CPP,PS,CH,EPSV,DELT, 
                        DZVR, ZSOIL, HS)
     INTEGER, INTENT(IN)   :: NROOT, NSOIL
     REAL, INTENT(IN)  :: SHDFAC,ETP1,CMC,CFACTR,CMCMAX,LAI,RSMIN,RSMAX,
     REAL, INTENT(IN)  :: TS,QA, SMCWLT, SMCREF, CPP, PS,CH, EPSV, DELT,
     REAL, DIMENSION(1:NSOIL), INTENT(IN)   :: ZSOIL, DZVR, SMC
     REAL, DIMENSION(1:NSOIL), INTENT(INOUT):: ET
     REAL, INTENT(OUT) :: EC, ETT
     REAL              :: RC, RCS, RCT, RCQ, RCSOIL, FF, WS, SLV, DESDT
     REAL              :: SIGMA, PC, CMC2MS, SGX, DENOM, RTX, ETT1
     INTEGER           :: K
     REAL, DIMENSION(1:NROOT) ::  PART, GX
     
     SLV    = 2.501E+6
     SIGMA  = 5.67E-8
     ETT    = 0.0
     DO K = 1, NSOIL
       ET(K) = 0.
     END DO
     
! ----------------------------------------------------------------------
! INITIALIZE CANOPY RESISTANCE MULTIPLIER TERMS.
! ----------------------------------------------------------------------
      RCS = 0.0
      RCT = 0.0
      RCQ = 0.0
      RCSOIL = 0.0
      
! ----------------------------------------------------------------------
! CONTRIBUTION DUE TO INCOMING SOLAR RADIATION
! ----------------------------------------------------------------------
      FF  = 0.55*2.0* SX*697.7 * 60./ (RGL * LAI)
      RCS = (FF + RSMIN / RSMAX) / (1.0+ FF)
      RCS = MAX (RCS,0.0001)
! ----------------------------------------------------------------------
! CONTRIBUTION DUE TO AIR TEMPERATURE AT FIRST MODEL LEVEL ABOVE GROUND
! RCT EXPRESSION FROM NOILHAN AND PLANTON (1989, MWR).
! ----------------------------------------------------------------------
      RCT = 1.0- 0.0016* ( (298 - TA)**2.0)
      RCT = MAX (RCT,0.0001)
! ----------------------------------------------------------------------
! CONTRIBUTION DUE TO VAPOR PRESSURE DEFICIT AT FIRST MODEL LEVEL.
! RCQ EXPRESSION FROM SSIB  (Niyogi and Raman, 1997)
! ----------------------------------------------------------------------
      EA = 6.11*EXP((2.5*10.**6./461.51)*(TA-273.15)/(273.15*TA) )
      WS = 0.622*EA/1013   
      RCQ = 1.0/ (1.0+ HS * (WS - QA))
      RCQ = MAX (RCQ,0.01)
! ----------------------------------------------------------------------
! CONTRIBUTION DUE TO SOIL MOISTURE AVAILABILITY.
! DETERMINE CONTRIBUTION FROM EACH SOIL LAYER, THEN ADD THEM UP.
! ----------------------------------------------------------------------
      DO K = 1, NROOT  
       GX(K) = (SMC(K) - SMCWLT) / (SMCREF - SMCWLT)
         IF (GX(K) >  1.) GX(K) = 1.
         IF (GX(K) <  0.) GX(K) = 0.
         PART (K) = ( -DZVR (K)/ ZSOIL (3)) * GX(K)
      END DO
      
      SGX =0.0
      DO K = 1, NROOT 
        SGX    = SGX    + GX (K)
        RCSOIL = RCSOIL + PART (K)
      END DO
      SGX =SGX / NROOT
      
      RCSOIL = MAX (RCSOIL,0.0001)

      RC = RSMIN / (LAI * RCS * RCT * RCQ * RCSOIL)   ! canopy resistanc
      DESDT = 0.622*SLV*EA/461.51/TA/TA/1013
      DELTA = (SLV / CPP)* DESDT
      RR = (4.* EPSV *SIGMA * 287.04 / CPP)* (TA **4.)/ (TS * CH) + 1.0
      PC = (RR + DELTA)/ (RR * (1. + RC * CH) + DELTA)  
      
      IF (CMC .ne. 0.0) THEN
         ETT1 = SHDFAC * PC * ETP1 * (1.0- (CMC / CMCMAX) ** CFACTR) * 0
      ELSE
         ETT1 = SHDFAC * PC * ETP1 * 0.001
      ENDIF

      DENOM = 0.
      DO K = 1, NROOT 
         RTX= (-DZVR (K)/ ZSOIL (3)) + GX(K) - SGX
         GX (K) = GX (K) * MAX ( RTX, 0. )
         DENOM  = DENOM + GX (K)
      END DO 
      IF (DENOM .le. 0.0) DENOM =1.
      
      DO K = 1, NROOT 
         ET(K) = ETT1 * GX (K) / DENOM
         ETT   = ETT + ET (K)            ! Evapotranspiration from all t
      END DO
      
      
      IF (CMC > 0.0) THEN
      EC = SHDFAC * ( ( CMC / CMCMAX ) ** CFACTR ) * ETP1 * 0.001     ! 
      ELSE
      EC = 0.0
      END IF
      CMC2MS = CMC / DELT
      EC   = MIN ( CMC2MS, EC )
      
  END SUBROUTINE TRANSP
! ----------------------------------------------------------------------
! SUBROUTINE SMFLX
! ----------------------------------------------------------------------
  
       SUBROUTINE SMFLX (SMCP,SMC,NSOIL,CMCP,CMC,DT,PRCP1,ZSOIL,       &
     &                   SMCMAX,BEXP,SMCWLT,SROOT,DKSAT,DWSAT,          
     &                   SHDFAC,CMCMAX,RUNOFF1,RUNOFF2,RUNOFF3,        &
                         EDIR,EC,ET,DRIP)              

! CALCULATE SOIL MOISTURE FLUX.  THE SOIL MOISTURE CONTENT IS UPDATED WI
! PROGNOSTIC EQNS. THE CANOPY MOISTURE CONTENT (CMC) IS ALSO UPDATED.
! ----------------------------------------------------------------------
      IMPLICIT NONE

      INTEGER, INTENT(IN)   :: NSOIL
      INTEGER               :: I,K
      REAL, INTENT(IN)      :: BEXP, CMCMAX, DKSAT,DWSAT, DT, EC, EDIR, 
                               PRCP1, SHDFAC, SMCMAX, SMCWLT
      REAL, INTENT(OUT)     :: DRIP, RUNOFF1, RUNOFF2, RUNOFF3
      REAL, INTENT(IN)      :: CMCP
      REAL, INTENT(OUT)     :: CMC
      REAL, DIMENSION(1:NSOIL), INTENT(IN)   :: ZSOIL, ET, SROOT
      REAL, DIMENSION(1:NSOIL), INTENT(IN)   :: SMCP
      REAL, DIMENSION(1:NSOIL), INTENT(OUT)  :: SMC
      REAL, DIMENSION(1:NSOIL)               :: AI, BI, CI, STCF,RHSTS, 
      REAL                  :: EXCESS,PCPDRP,RHSCT,TRHSCT


! ----------------------------------------------------------------------
! ADD PRECIPITATION TO EXISTING CMC.IF RESULTING AMT EXCEEDS MAX CAPACIT
! IT BECOMES DRIP AND WILL FALL TO THE GRND.
! ----------------------------------------------------------------------
      RHSCT = SHDFAC * PRCP1 * 0.001 /3600. - EC      ! how many water c
      DRIP = 0.
      TRHSCT = DT * RHSCT
      EXCESS = CMCP + TRHSCT                          ! update the curre

! ----------------------------------------------------------------------
! PCPDRP IS THE COMBINED PRCP1 AND DRIP (FROM CMCP) THAT GOES INTO THE
! SOIL
! ----------------------------------------------------------------------
      IF (EXCESS > CMCMAX) DRIP = EXCESS - CMCMAX
      PCPDRP = (1. - SHDFAC) * PRCP1 * 0.001 /3600. + DRIP / DT     ! to

! ----------------------------------------------------------------------
! CALL SUBROUTINES SRT AND SSTEP TO SOLVE THE SOIL MOISTURE
! TENDENCY EQUATIONS.
! ----------------------------------------------------------------------
      CALL SRT (RHSTT,EDIR,ET,SMCP,NSOIL,PCPDRP,ZSOIL,DWSAT,DKSAT,    &
                   SMCMAX,BEXP,RUNOFF1,RUNOFF2,DT,SMCWLT,SROOT,AI,BI,CI)
                   
      CALL SSTEP (SMCP,SMC,CMCP,CMC,RHSTT,RHSCT,DT,NSOIL,SMCMAX,     &
                        CMCMAX,RUNOFF3,ZSOIL,AI,BI,CI)
! ----------------------------------------------------------------------
  END SUBROUTINE SMFLX
! ----------------------------------------------------------------------

      SUBROUTINE SRT (RHSTT,EDIR,ET,SMCP,NSOIL,PCPDRP,ZSOIL,DWSAT,    &
                      DKSAT,SMCMAX,BEXP,RUNOFF1,            &
                      RUNOFF2,DT,SMCWLT,SROOT,AI,BI,CI)

! ----------------------------------------------------------------------
! CALCULATE THE RIGHT HAND SIDE OF THE TIME TENDENCY TERM OF THE SOIL
! WATER DIFFUSION EQUATION.  ALSO TO COMPUTE ( PREPARE ) THE MATRIX
! COEFFICIENTS FOR THE TRI-DIAGONAL MATRIX OF THE IMPLICIT TIME SCHEME.
! ----------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER, INTENT(IN)       :: NSOIL
      INTEGER                   :: K, KS

      REAL, INTENT(IN)          :: BEXP, DKSAT, DT, DWSAT, EDIR,  &
                                   PCPDRP, SMCMAX, SMCWLT
      REAL, INTENT(OUT)         :: RUNOFF1, RUNOFF2
      REAL, DIMENSION(1:NSOIL), INTENT(IN)   :: SMCP, ZSOIL, ET, SROOT
      REAL, DIMENSION(1:NSOIL), INTENT(OUT)  :: RHSTT
      REAL, DIMENSION(1:NSOIL), INTENT(OUT)  :: AI, BI, CI
      REAL, DIMENSION(1:NSOIL)  :: DDMAX
      REAL                      :: DD, DDT, DDZ, DDZ2, DENOM,       &
                                   DENOM2, DSMDZ, DSMDZ2, DT1,      &
                                   INFMAX,MXSMC,MXSMC2,NUMER,PDDUM, &
                                   PX,SMCAV, SSTT, PAR,         &
                                   VAL, WCND, WCND2, WDF, WDF2,KDT

! ----------------------------------------------------------------------
! DETERMINE RAINFALL INFILTRATION RATE AND RUNOFF.  INCLUDE THE
! INFILTRATION FORMULE FROM SCHAAKE AND KOREN MODEL.
! MODIFIED BY Q DUAN
! ----------------------------------------------------------------------
         
         PDDUM = PCPDRP
         RUNOFF1 = 0.0
         PAR = 2.0E-6
         
         IF (PCPDRP /=  0.0) THEN         
         SMCAV = SMCMAX - SMCWLT
         DDMAX (1) = - ZSOIL (1)* SMCAV
         DDMAX (1) = DDMAX (1)* (1.0- (SMCP (1) - SMCWLT)/ SMCAV)       
         DDMAX (2) = (ZSOIL (1) - ZSOIL (2))* SMCAV
         DDMAX (2) = DDMAX (2)* (1.0- (SMCP (2) - SMCWLT)/ SMCAV)
         DDMAX (3) = (ZSOIL (2) - ZSOIL (3))* SMCAV
         DDMAX (3) = DDMAX (3)* (1.0- (SMCP (3) - SMCWLT)/ SMCAV)
         
         DD = DDMAX(1)+DDMAX(2)+DDMAX(3)    ! accumulated maximum holdab
         DT1 = DT/86400
         KDT = 3.0 * DKSAT / PAR
         VAL = (1. - EXP ( - KDT * DT1))
         DDT = DD * VAL
         PX = PCPDRP * DT
         IF (PX <  0.0) PX = 0.0

         INFMAX = (PX * (DDT / (PX + DDT)))/ DT     ! identical to 'Infi
         MXSMC = SMCP (1)
         CALL WDFCND (WDF,WCND,MXSMC,SMCMAX,BEXP,DKSAT,DWSAT)
         INFMAX = MAX (INFMAX,WCND)
         INFMAX = MIN (INFMAX,PX/DT)
         

         IF (PCPDRP >  INFMAX) THEN
          RUNOFF1  = PCPDRP - INFMAX     ! runoff1 is excess infiltratio
          PDDUM = INFMAX
         END IF
        END IF
! ----------------------------------------------------------------------
! TOP LAYER
! ----------------------------------------------------------------------
      CALL WDFCND (WDF,WCND,SMCP(1),SMCMAX,BEXP,DKSAT,DWSAT)
      DDZ = 1. / ( - .5 * ZSOIL (2) )
      AI (1) = 0.0
      BI (1) = WDF * DDZ / ( - ZSOIL (1) )
      CI (1) = - BI (1)   
      DSMDZ = (SMCP (1) - SMCP (2) )/( - 0.5 * ZSOIL(2))      ! Eq.3.7.2
      RHSTT (1) = (WDF * DSMDZ + WCND- PDDUM + EDIR + ET(1)+ SROOT(1))/ 
      SSTT = WDF * DSMDZ + WCND+ EDIR + ET(1)           ! DON'T KNOW WHA

! ----------------------------------------------------------------------
! LOOP THRU THE REMAINING SOIL LAYERS, REPEATING THE ABV PROCESS
! ----------------------------------------------------------------------
      DDZ2 = 0.0
      DO K = 2,NSOIL-1
         DENOM2 = (ZSOIL (K -1) - ZSOIL (K))
         IF (K /= NSOIL-1) THEN
            MXSMC2 = SMCP (K)
            CALL WDFCND (WDF2,WCND2,MXSMC2,SMCMAX,BEXP,DKSAT,DWSAT)
            DENOM = (ZSOIL (K -1) - ZSOIL (K +1))
            DSMDZ2 = (SMCP (K) - SMCP (K +1)) / (DENOM * 0.5)
            DDZ2 = 2.0 / DENOM
            CI (K) = - WDF2 * DDZ2 / DENOM2
         ELSE
          CALL WDFCND (WDF2,WCND2,SMCP(NSOIL-1),SMCMAX,BEXP,DKSAT,DWSAT)
            DSMDZ2 = 0.0
            CI (K) = 0.0
         END IF  
         NUMER = (WDF2 * DSMDZ2) - (WDF * DSMDZ)         &
                 - WCND+ ET(K) +SROOT(K)                   
         RHSTT (K) = NUMER / ( - DENOM2)
         AI (K) = - WDF * DDZ / DENOM2
         BI (K) = - ( AI (K) + CI (K) )
         IF (K .eq. NSOIL-1) THEN
            RUNOFF2 = 0.0                         ! subsurface runoff fo
         END IF
         IF (K .ne. NSOIL-1) THEN
            WDF = WDF2
            WCND = WCND2
            DSMDZ = DSMDZ2
            DDZ = DDZ2
         END IF
      END DO
! ----------------------------------------------------------------------
  END SUBROUTINE SRT
! ----------------------------------------------------------------------

      SUBROUTINE SSTEP (SMCP,SMC,CMCP,CMC,RHSTT,RHSCT,DT,     &
                        NSOIL,SMCMAX,CMCMAX,RUNOFF3,ZSOIL,        &
                        AI,BI,CI)

! ----------------------------------------------------------------------
! SUBROUTINE SSTEP
! ----------------------------------------------------------------------
! CALCULATE/UPDATE SOIL MOISTURE CONTENT VALUES AND CANOPY MOISTURE
! CONTENT VALUES.
! ----------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER, INTENT(IN)       :: NSOIL
      INTEGER                   :: I, K, KK11

      REAL, INTENT(IN)          :: CMCMAX, DT, SMCMAX
      REAL, INTENT(OUT)         :: RUNOFF3
      REAL, INTENT(IN)          :: CMCP
      REAL, INTENT(OUT)         :: CMC
      REAL, DIMENSION(1:NSOIL), INTENT(IN)     :: SMCP, ZSOIL
      REAL, DIMENSION(1:NSOIL), INTENT(OUT)    :: SMC
      REAL, DIMENSION(1:NSOIL), INTENT(INOUT)  :: RHSTT
      REAL, DIMENSION(1:NSOIL), INTENT(INOUT)  :: AI, BI, CI 
      REAL, DIMENSION(1:NSOIL)  :: RHSTTin, SMCOUT,SMCIN
      REAL, DIMENSION(1:NSOIL)  :: CIin
      REAL                      :: DDZ, RHSCT, WPLUS, STOT

! ----------------------------------------------------------------------
! CREATE 'AMOUNT' VALUES OF VARIABLES TO BE INPUT TO THE
! TRI-DIAGONAL MATRIX ROUTINE.
! ----------------------------------------------------------------------
      DO K = 1,NSOIL-1                                ! E.q. 3.7.265 in 
         RHSTT (K) = RHSTT (K) * DT                   ! update matric co
         AI (K) = AI (K) * DT
         BI (K) = 1. + BI (K) * DT
         CI (K) = CI (K) * DT
      END DO
! ----------------------------------------------------------------------
! COPY VALUES FOR INPUT VARIABLES BEFORE CALL TO ROSR12
! ----------------------------------------------------------------------
      DO K = 1,NSOIL-1
         RHSTTin (K) = RHSTT (K)
      END DO
      DO K = 1,NSOIL-1
         CIin (K) = CI (K)
      END DO
! ----------------------------------------------------------------------
! CALL ROSR12 TO SOLVE THE TRI-DIAGONAL MATRIX
! ----------------------------------------------------------------------
      CALL ROSR12 (CI,AI,BI,CIin,RHSTTin,RHSTT,NSOIL-1)
! ----------------------------------------------------------------------
! SUM THE PREVIOUS SMC VALUE AND THE MATRIX SOLUTION TO GET A
! NEW VALUE.  MIN ALLOWABLE VALUE OF SMC WILL BE 0.02.
! RUNOFF3: RUNOFF WITHIN SOIL LAYERS
! ----------------------------------------------------------------------
      WPLUS = 0.0
      RUNOFF3 = 0.

      DDZ = - ZSOIL (1)
      DO K = 1,NSOIL-1
         IF (K /= 1) DDZ = ZSOIL (K - 1) - ZSOIL (K)
         SMCOUT (K) = SMCP (K) + CI (K) + WPLUS / DDZ         ! previous
         STOT = SMCOUT (K)
         IF (STOT > SMCMAX) THEN
            IF (K .eq. 1) THEN
               DDZ = - ZSOIL (1)
            ELSE
               KK11 = K - 1
               DDZ = - ZSOIL (K) + ZSOIL (KK11)
            END IF
            WPLUS = (STOT - SMCMAX) * DDZ
         ELSE
            WPLUS = 0.
         END IF
         SMC (K) = MAX ( MIN (STOT,SMCMAX),0.07 )          ! change 0.06
      END DO

! ----------------------------------------------------------------------
! UPDATE CANOPY WATER CONTENT/INTERCEPTION (CMC).  CONVERT RHSCT TO
! AN 'AMOUNT' VALUE AND ADD TO PREVIOUS CMC VALUE TO GET NEW CMC.
! ----------------------------------------------------------------------
      RUNOFF3 = WPLUS                            ! subsurface runoff for
      CMC = CMCP + DT * RHSCT
      IF (CMC < 1.E-20) CMC = 0.0
      CMC = MIN (CMC,CMCMAX)

! ----------------------------------------------------------------------
  END SUBROUTINE SSTEP
! ----------------------------------------------------------------------

      SUBROUTINE WDFCND (WDF,WCND,SMC,SMCMAX,BEXP,DKSAT,DWSAT)

! ----------------------------------------------------------------------
! SUBROUTINE WDFCND
! ----------------------------------------------------------------------
! CALCULATE SOIL WATER DIFFUSIVITY AND SOIL HYDRAULIC CONDUCTIVITY.
! ----------------------------------------------------------------------
      IMPLICIT NONE
      REAL     BEXP
      REAL     DKSAT
      REAL     DWSAT
      REAL     EXPON
      REAL     FACTR1
      REAL     FACTR2
      REAL     SMC
      REAL     SMCMAX
      REAL     WCND

! ----------------------------------------------------------------------
!     CALC THE RATIO OF THE ACTUAL TO THE MAX PSBL SOIL H2O CONTENT
! ----------------------------------------------------------------------
      REAL     WDF
      FACTR1 = 0.05 / SMCMAX

! ----------------------------------------------------------------------
! PREP AN EXPNTL COEF AND CALC THE SOIL WATER DIFFUSIVITY AND CONDUCTIVI
! ----------------------------------------------------------------------
      FACTR2 = SMC / SMCMAX
      FACTR1 = MIN(FACTR1,FACTR2)
      EXPON  = BEXP + 2.0
      WDF    = DWSAT * FACTR2 ** EXPON
      EXPON  = (2.0 * BEXP) + 3.0
      WCND   = DKSAT * FACTR2 ** EXPON

! ----------------------------------------------------------------------
  END SUBROUTINE WDFCND
! ----------------------------------------------------------------------
! SUBROUTINE ROSR12
! ----------------------------------------------------------------------
! INVERT (SOLVE) THE TRI-DIAGONAL MATRIX PROBLEM SHOWN BELOW:
! ###                                            ### ###  ###   ###  ###
! #B(1), C(1),  0  ,  0  ,  0  ,   . . .  ,    0   # #      #   #      #
! #A(2), B(2), C(2),  0  ,  0  ,   . . .  ,    0   # #      #   #      #
! # 0  , A(3), B(3), C(3),  0  ,   . . .  ,    0   # #      #   # D(3) #
! # 0  ,  0  , A(4), B(4), C(4),   . . .  ,    0   # # P(4) #   # D(4) #
! # 0  ,  0  ,  0  , A(5), B(5),   . . .  ,    0   # # P(5) #   # D(5) #
! # .                                          .   # #  .   # = #   .  #
! # .                                          .   # #  .   #   #   .  #
! # .                                          .   # #  .   #   #   .  #
! # 0  , . . . , 0 , A(M-2), B(M-2), C(M-2),   0   # #P(M-2)#   #D(M-2)#
! # 0  , . . . , 0 ,   0   , A(M-1), B(M-1), C(M-1)# #P(M-1)#   #D(M-1)#
! # 0  , . . . , 0 ,   0   ,   0   ,  A(M) ,  B(M) # # P(M) #   # D(M) #
! ###                                            ### ###  ###   ###  ###
! ----------------------------------------------------------------------
  
  SUBROUTINE ROSR12 (P,A,B,C,D,DELTA,NSOIL)
      IMPLICIT NONE

      INTEGER, INTENT(IN)   :: NSOIL
      INTEGER               :: K, KK

      REAL, DIMENSION(1:NSOIL), INTENT(IN):: A, B, D
      REAL, DIMENSION(1:NSOIL),INTENT(INOUT):: C,P,DELTA

! ----------------------------------------------------------------------
! INITIALIZE EQN COEF C FOR THE LOWEST SOIL LAYER
! ----------------------------------------------------------------------
      C (NSOIL) = 0.0                                      ! follow E.q 
      P (1) = - C (1) / B (1)
      DELTA (1) = D (1) / B (1)
      DO K = 2,NSOIL
         P (K) = - C (K) * ( 1.0 / (B (K) + A (K) * P (K -1)) )
         DELTA (K) = (D (K) - A (K)* DELTA (K -1))* (1.0/ (B (K) + A (K)
                    * P (K -1)))
      END DO
! ----------------------------------------------------------------------
! SET P TO DELTA FOR LOWEST SOIL LAYER
! ----------------------------------------------------------------------
      P (NSOIL) = DELTA (NSOIL)

! ----------------------------------------------------------------------
! ADJUST P FOR SOIL LAYERS 2 THRU NSOIL
! ----------------------------------------------------------------------
      DO K = 2,NSOIL
         KK = NSOIL - K + 1
         P (KK) = P (KK) * P (KK +1) + DELTA (KK)        ! E.q 3.7.301 i
      END DO
! ----------------------------------------------------------------------
  END SUBROUTINE ROSR12
!----------------------------------------------------------------------

      SUBROUTINE SHFLX (SSOIL,STC,SMC,SMCMAX,NSOIL,T1,DT,YY,ZZ1,ZSOIL, &
                         TBOT,ZBOT,SMCWLT,DF1,QUARTZ,CSOIL,CAPR)

! ----------------------------------------------------------------------
! SUBROUTINE SHFLX
! ----------------------------------------------------------------------
! UPDATE THE TEMPERATURE STATE OF THE SOIL COLUMN BASED ON THE THERMAL
! DIFFUSION EQUATION AND UPDATE THE FROZEN SOIL MOISTURE CONTENT BASED
! ON THE TEMPERATURE.
! ----------------------------------------------------------------------
      IMPLICIT NONE

      INTEGER, INTENT(IN)   :: NSOIL
      INTEGER               :: I

      REAL, INTENT(IN)      :: DF1,DT,SMCMAX, SMCWLT, TBOT,YY, ZBOT,ZZ1,
      REAL, INTENT(IN)      :: CSOIL, CAPR
      REAL, INTENT(INOUT)   :: T1
      REAL, INTENT(OUT)     :: SSOIL               ! output : soil heat 
      REAL, DIMENSION(1:NSOIL), INTENT(IN)    :: SMC,ZSOIL
      REAL, DIMENSION(1:NSOIL), INTENT(INOUT) :: STC
      REAL, DIMENSION(1:NSOIL)             :: AI, BI, CI, STCF,RHSTS

! ----------------------------------------------------------------------
! HRT ROUTINE CALCS THE RIGHT HAND SIDE OF THE SOIL TEMP DIF EQN
! ----------------------------------------------------------------------

      ! Land case

      CALL HRT (RHSTS,STC,SMC,SMCMAX,NSOIL,ZSOIL,YY,ZZ1,TBOT,        &
                ZBOT,DT,DF1,AI,BI,CI,QUARTZ,CSOIL,CAPR)

      CALL HSTEP (STCF,STC,RHSTS,DT,NSOIL,AI,BI,CI)

      DO I = 1,NSOIL
         STC (I) = STCF (I)
      ENDDO

! ----------------------------------------------------------------------
! CALCULATE SURFACE SOIL HEAT FLUX
! ----------------------------------------------------------------------
      T1 = (YY + (ZZ1- 1.0) * STC (1)) / ZZ1
      SSOIL = DF1 * (STC (1) - T1) / (0.5 * ZSOIL (1))

! ----------------------------------------------------------------------
  END SUBROUTINE SHFLX
! ----------------------------------------------------------------------
! SUBROUTINE HRT
! ----------------------------------------------------------------------
! CALCULATE THE RIGHT HAND SIDE OF THE TIME TENDENCY TERM OF THE SOIL
! THERMAL DIFFUSION EQUATION.  ALSO TO COMPUTE ( PREPARE ) THE MATRIX
! COEFFICIENTS FOR THE TRI-DIAGONAL MATRIX OF THE IMPLICIT TIME SCHEME.
! ----------------------------------------------------------------------

      SUBROUTINE HRT (RHSTS,STC,SMC,SMCMAX,NSOIL,ZSOIL,YY,ZZ1,          
                       TBOT,ZBOT,DT,DF1,AI,BI,CI,QUARTZ,CSOIL,CAPR)
                       
      IMPLICIT NONE
      LOGICAL              :: ITAVG
      INTEGER, INTENT(IN)  :: NSOIL
      INTEGER              :: I, K

      REAL, INTENT(IN)     :: DF1, DT,SMCMAX ,TBOT,YY,ZZ1, ZBOT, QUARTZ,
      REAL, DIMENSION(1:NSOIL), INTENT(IN)   :: SMC,STC,ZSOIL
      REAL, DIMENSION(1:NSOIL), INTENT(OUT)  :: RHSTS
      REAL, DIMENSION(1:NSOIL), INTENT(OUT)  :: AI, BI,CI
      REAL                 :: DDZ, DDZ2, DENOM, DF1K, DTSDZ,DF1N,      &
                              DTSDZ2,HCPCT,QTOT,SSOIL,SICE,TAVG,TBK,    
                              TBK1,TSNSR,TSURF
      REAL, PARAMETER      :: CAIR = 1004.0, CH2O = 4.2E6


! ----------------------------------------------------------------------
! INITIALIZE LOGICAL FOR SOIL LAYER TEMPERATURE AVERAGING.
! ----------------------------------------------------------------------
       ITAVG = .TRUE.
       
! ----------------------------------------------------------------------
! TOP SOIL LAYER
! ----------------------------------------------------------------------
      HCPCT = SMC (1)* CH2O + (1.0- SMCMAX)* CSOIL + (SMCMAX - SMC (1))&
       * CAIR                                                          
      DDZ = 1.0 / ( -0.5 * ZSOIL (2) )
      AI (1) = 0.0
      CI (1) = (DF1 * DDZ) / (ZSOIL (1) * HCPCT)

! ----------------------------------------------------------------------
! CALCULATE THE VERTICAL SOIL TEMP GRADIENT BTWN THE 1ST AND 2ND SOIL
! LAYERS.  THEN CALCULATE THE SUBSURFACE HEAT FLUX. 
! ----------------------------------------------------------------------
      BI (1) = - CI (1) + DF1 / (0.5 * ZSOIL (1) * ZSOIL (1)* HCPCT *   
       ZZ1)
      DTSDZ = (STC (1) - STC (2)) / (-0.5 * ZSOIL (2))
      SSOIL = DF1 * (STC (1) - YY) / (0.5 * ZSOIL (1) * ZZ1)
      DENOM = (ZSOIL (1) * HCPCT)

! ----------------------------------------------------------------------
! NEXT CAPTURE THE VERTICAL DIFFERENCE OF THE HEAT FLUX AT TOP AND
! BOTTOM OF FIRST SOIL LAYER FOR USE IN HEAT FLUX CONSTRAINT
! ----------------------------------------------------------------------
      RHSTS (1) = (DF1 * DTSDZ - SSOIL) / DENOM
      QTOT = -1.0* RHSTS (1)* DENOM
      IF (ITAVG) THEN
         TSURF = (YY + (ZZ1-1) * STC (1)) / ZZ1
         CALL TBND (STC (1),STC (2),ZSOIL,ZBOT,1,NSOIL,TBK)
     ENDIF
      DDZ2 = 0.0
      DF1N = DF1

! ----------------------------------------------------------------------
! LOOP THRU THE REMAINING SOIL LAYERS, REPEATING THE ABOVE PROCESS
! (EXCEPT SUBSFC OR "GROUND" HEAT FLUX NOT REPEATED IN LOWER LAYERS)
! ----------------------------------------------------------------------
      DO K = 2,NSOIL
! ----------------------------------------------------------------------
! THIS SECTION FOR LAYER 2 OR GREATER, BUT NOT LAST LAYER.
! ----------------------------------------------------------------------
         IF (K < NSOIL-1 ) THEN
         HCPCT = SMC (K)* CH2O + (1.0- SMCMAX)* CSOIL + (SMCMAX - SMC ( 
                K))* CAIR 
            CALL TDFCND  (DF1K, SMC(K), QUARTZ, SMCMAX)
            DENOM = 0.5 * ( ZSOIL (K -1) - ZSOIL (K +1) )
            DTSDZ2 = (STC (K) - STC (K +1) ) / DENOM
            DDZ2 = 2. / (ZSOIL (K -1) - ZSOIL (K +1))

! ----------------------------------------------------------------------
! IF TEMPERATURE AVERAGING INVOKED (ITAVG=TRUE; ELSE SKIP):  CALCULATE
! TEMP AT BOTTOM OF LAYER.
! ----------------------------------------------------------------------
            CI (K) = - DF1K * DDZ2 / ( (ZSOIL (K -1) - ZSOIL (K)) *     
       HCPCT)
            IF (ITAVG) THEN
               CALL TBND (STC (K),STC (K +1),ZSOIL,ZBOT,K,NSOIL,TBK1)
            END IF

         ELSEIF (K == NSOIL-1) THEN
         
         HCPCT = SMC (K)* CH2O + (1.0- SMCMAX)* CSOIL + (SMCMAX- SMC (  
                K))* CAIR 
            CALL TDFCND  (DF1K, SMC(K), QUARTZ, SMCMAX)
            DENOM = 0.5 * ( ZSOIL (K -1) - ZSOIL (K +1) )
            DTSDZ2 = (STC (K) - STC (K +1) ) / DENOM
            DDZ2 = 2. / (ZSOIL (K -1) - ZSOIL (K +1))
!-----------------------------------------------------------------------
! IF TEMPERATURE AVERAGING INVOKED (ITAVG=TRUE; ELSE SKIP):  CALCULATE
! TEMP AT BOTTOM OF LAST LAYER.
! ----------------------------------------------------------------------
            CI (K) = - DF1K * DDZ2 / ( (ZSOIL (K -1) - ZSOIL (K)) *     
       HCPCT)
            IF (ITAVG) THEN
               CALL TBND (STC (K),TBOT,ZSOIL,ZBOT,K,NSOIL,TBK1)
            END IF        
         ELSE                     !(k=nsoil, for last layer)
! ----------------------------------------------------------------------
! SPECIAL CASE OF BOTTOM LAYER (CONCRETE ROOF)
! ----------------------------------------------------------------------
            HCPCT = CAPR * 4.1868 * 1.E6
            DF1K  = 3.24                ! default in NOAH_MP technical n
! ----------------------------------------------------------------------
! CALC THE VERTICAL TEMP GRADIENT THRU BOTTOM LAYER.
! ----------------------------------------------------------------------
            DENOM = .5 * (ZSOIL (K -1) + ZSOIL (K)) - ZBOT
            DTSDZ2 = (STC (K) - TBOT) / DENOM
! ----------------------------------------------------------------------
! IF TEMPERATURE AVERAGING INVOKED (ITAVG=TRUE; ELSE SKIP):  CALCULATE
! TEMP AT BOTTOM OF LAST LAYER.
! ----------------------------------------------------------------------
            CI (K) = 0.
            IF (ITAVG) THEN
               CALL TBND (STC (K),TBOT,ZSOIL,ZBOT,K,NSOIL,TBK1)
            END IF
! ----------------------------------------------------------------------
! THIS ENDS SPECIAL LOOP FOR BOTTOM LAYER.
         END IF
! ----------------------------------------------------------------------
! CALCULATE RHSTS FOR THIS LAYER AFTER CALC'NG A PARTIAL PRODUCT.
! ----------------------------------------------------------------------
         DENOM = ( ZSOIL (K) - ZSOIL (K -1) ) * HCPCT
         RHSTS (K) = ( DF1K * DTSDZ2- DF1N * DTSDZ ) / DENOM
         QTOT = -1.0* DENOM * RHSTS (K)

! ----------------------------------------------------------------------
! CALC MATRIX COEFS, AI, AND BI FOR THIS LAYER.
! ----------------------------------------------------------------------
         AI (K) = - DF1N * DDZ / ( (ZSOIL (K -1) - ZSOIL (K)) * HCPCT)

! ----------------------------------------------------------------------
! RESET VALUES OF DF1, DTSDZ, DDZ, AND TBK FOR LOOP TO NEXT SOIL LAYER.
! ----------------------------------------------------------------------
         BI (K) = - (AI (K) + CI (K))
         TBK = TBK1
         DF1N = DF1K
         DTSDZ = DTSDZ2
         DDZ = DDZ2
      END DO
! ----------------------------------------------------------------------
  END SUBROUTINE HRT
! ----------------------------------------------------------------------

      SUBROUTINE HSTEP (STCOUT,STCIN,RHSTS,DT,NSOIL,AI,BI,CI)
!      CALCULATE/UPDATE THE SOIL TEMPERATURE FIELD.
! ----------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER, INTENT(IN)  :: NSOIL
      INTEGER              :: K

      REAL, DIMENSION(1:NSOIL), INTENT(IN):: STCIN
      REAL, DIMENSION(1:NSOIL), INTENT(OUT):: STCOUT
      REAL, DIMENSION(1:NSOIL), INTENT(INOUT):: RHSTS
      REAL, DIMENSION(1:NSOIL), INTENT(INOUT):: AI,BI,CI
      REAL, DIMENSION(1:NSOIL) :: RHSTSin
      REAL, DIMENSION(1:NSOIL) :: CIin
      REAL                 :: DT

! ----------------------------------------------------------------------
! CREATE FINITE DIFFERENCE VALUES FOR USE IN ROSR12 ROUTINE
! ----------------------------------------------------------------------
      DO K = 1,NSOIL
         RHSTS (K) = RHSTS (K) * DT
         AI (K) = AI (K) * DT
         BI (K) = 1. + BI (K) * DT
         CI (K) = CI (K) * DT
      END DO
! ----------------------------------------------------------------------
! COPY VALUES FOR INPUT VARIABLES BEFORE CALL TO ROSR12
! ----------------------------------------------------------------------
      DO K = 1,NSOIL
         RHSTSin (K) = RHSTS (K)
      END DO
      DO K = 1,NSOIL
         CIin (K) = CI (K)
      END DO
! ----------------------------------------------------------------------
! SOLVE THE TRI-DIAGONAL MATRIX EQUATION
! ----------------------------------------------------------------------
      CALL ROSR12 (CI,AI,BI,CIin,RHSTSin,RHSTS,NSOIL)
! ----------------------------------------------------------------------
! CALC/UPDATE THE SOIL TEMPS USING MATRIX SOLUTION
! ----------------------------------------------------------------------
      DO K = 1,NSOIL
         STCOUT (K) = STCIN (K) + CI (K)
      END DO
! ----------------------------------------------------------------------
  END SUBROUTINE HSTEP
! ----------------------------------------------------------------------
! ----------------------------------------------------------------------

      SUBROUTINE TBND (TU,TB,ZSOIL,ZBOT,K,NSOIL,TBND1)

! ----------------------------------------------------------------------
! SUBROUTINE TBND
! ----------------------------------------------------------------------
! CALCULATE TEMPERATURE ON THE BOUNDARY OF THE LAYER BY INTERPOLATION OF
! THE MIDDLE LAYER TEMPERATURES
! ----------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER, INTENT(IN)       :: NSOIL
      INTEGER                   :: K
      REAL, INTENT(IN)          :: TB, TU, ZBOT
      REAL, INTENT(OUT)         :: TBND1
      REAL, DIMENSION(1:NSOIL), INTENT(IN)   :: ZSOIL
      REAL                      :: ZB, ZUP

! ----------------------------------------------------------------------
! USE SURFACE TEMPERATURE ON THE TOP OF THE FIRST LAYER
! ----------------------------------------------------------------------
     IF (K == 1) THEN
         ZUP = 0.
      ELSE
         ZUP = ZSOIL (K -1)
      END IF
! ----------------------------------------------------------------------
! USE DEPTH OF THE CONSTANT BOTTOM TEMPERATURE WHEN INTERPOLATE
! TEMPERATURE INTO THE LAST LAYER BOUNDARY
! ----------------------------------------------------------------------
      IF (K ==  NSOIL) THEN
         ZB = 2.* ZBOT - ZSOIL (K)
      ELSE
         ZB = ZSOIL (K +1)
      END IF
! ----------------------------------------------------------------------
! LINEAR INTERPOLATION BETWEEN THE AVERAGE LAYER TEMPERATURES
! ----------------------------------------------------------------------

      TBND1 = TU + (TB - TU)* (ZUP - ZSOIL (K))/ (ZUP - ZB)
! ----------------------------------------------------------------------
  END SUBROUTINE TBND
! ----------------------------------------------------------------------
      SUBROUTINE TDFCND (DF, SMC, QZ, SMCMAX)
! ----------------------------------------------------------------------
! CALCULATE THERMAL CONDUCTIVITY OF THE SOIL
! ----------------------------------------------------------------------
! PETERS-LIDARD APPROACH (PETERS-LIDARD et al., 1998)
! ----------------------------------------------------------------------
      IMPLICIT NONE
      REAL, INTENT(IN)          :: QZ,  SMC, SMCMAX
      REAL, INTENT(OUT)         :: DF
      REAL                      :: AKE, GAMMD, THKDRY, THKO,         &
                                   THKQTZ,THKSAT,THKS,THKW,SATRATIO

! ----------------------------------------------------------------------
! IF THE SOIL HAS ANY MOISTURE CONTENT COMPUTE A PARTIAL SUM/PRODUCT
! OTHERWISE USE A CONSTANT VALUE WHICH WORKS WELL WITH MOST SOILS
! ----------------------------------------------------------------------
!  THKW ......WATER THERMAL CONDUCTIVITY
!  THKQTZ ....THERMAL CONDUCTIVITY FOR QUARTZ
!  THKO ......THERMAL CONDUCTIVITY FOR OTHER SOIL COMPONENTS
!  THKS ......THERMAL CONDUCTIVITY FOR THE SOLIDS COMBINED(QUARTZ+OTHER)
!  SMCMAX ....POROSITY (= SMCMAX)
!  QZ .........QUARTZ CONTENT (SOIL TYPE DEPENDENT)
! ----------------------------------------------------------------------
! USE AS IN PETERS-LIDARD, 1998 (MODIF. FROM JOHANSEN, 1975).

!                                  PABLO GRUNMANN, 08/17/98
! REFS.:
!      FAROUKI, O.T.,1986: THERMAL PROPERTIES OF SOILS. SERIES ON ROCK
!              AND SOIL MECHANICS, VOL. 11, TRANS TECH, 136 PP.
!      JOHANSEN, O., 1975: THERMAL CONDUCTIVITY OF SOILS. PH.D. THESIS,
!              UNIVERSITY OF TRONDHEIM,
!      PETERS-LIDARD, C. D., ET AL., 1998: THE EFFECT OF SOIL THERMAL
!              CONDUCTIVITY PARAMETERIZATION ON SURFACE ENERGY FLUXES
!              AND TEMPERATURES. JOURNAL OF THE ATMOSPHERIC SCIENCES,
!              VOL. 55, PP. 1209-1224.
! ----------------------------------------------------------------------
! NEEDS PARAMETERS
! POROSITY(SOIL TYPE):
!      POROS = SMCMAX
! SATURATION RATIO:
! PARAMETERS  W/(M.K)
      SATRATIO = SMC / SMCMAX
! WATER CONDUCTIVITY:
      THKW = 0.57
! THERMAL CONDUCTIVITY OF "OTHER" SOIL COMPONENTS
!      IF (QZ .LE. 0.2) THKO = 3.0
      THKO = 2.0
! QUARTZ' CONDUCTIVITY
      THKQTZ = 7.7
! SOLIDS' CONDUCTIVITY
      THKS = (THKQTZ ** QZ)* (THKO ** (1. - QZ))

! SATURATED THERMAL CONDUCTIVITY
      THKSAT = THKS ** (1. - SMCMAX)* THKW ** (SMCMAX)

! DRY DENSITY IN KG/M3
      GAMMD = (1. - SMCMAX)*2700.

! DRY THERMAL CONDUCTIVITY IN W.M-1.K-1
      THKDRY = (0.135* GAMMD+ 64.7)/ (2700. - 0.947* GAMMD)

! KERSTEN NUMBER (USING "FINE" FORMULA, VALID FOR SOILS CONTAINING AT
! LEAST 5% OF PARTICLES WITH DIAMETER LESS THAN 2.E-6 METERS.)
! (FOR "COARSE" FORMULA, SEE PETERS-LIDARD ET AL., 1998).

         IF ( SATRATIO >  0.1 ) THEN

            AKE = LOG10 (SATRATIO) + 1.0

! USE K = KDRY
         ELSE

            AKE = 0.0
         END IF
!  THERMAL CONDUCTIVITY

      DF = AKE * (THKSAT - THKDRY) + THKDRY
! ----------------------------------------------------------------------
  END SUBROUTINE TDFCND
! ----------------------------------------------------------------------
FUNCTION kanda_kawai_svf(lp, lf) RESULT (svf)
    IMPLICIT NONE
    real, intent(in) :: lp, lf
    real :: hovl, vloc, vmod, svf

    hovl = lf * lp ** (-0.5) / (1. - lp ** 0.5)
    vloc = cos(atan(2. * hovl)) * (2. - 4. / piconst * atan(cos(atan(2. 
    vmod = 0.1120 * lp * vloc - 0.4817 * lp + 0.0246 * vloc + 0.9570
    svf = vloc * vmod
  END FUNCTION kanda_kawai_svf

!=======================================================================

   
! ----------------------------------------------------------------------
! SHADOW_TREE : CALCULATE SHADOW CAST BY TREES AND WALLS  (urban-nbs)
! ----------------------------------------------------------------------
   SUBROUTINE SHADOW_TREE (XI, H, W, HTREE, RTREE, DTREE, CHI_SHADED, ET
                              CHI_SHADED_TREE, ETA_SHADED_TREE)

      IMPLICIT NONE

      REAL, INTENT(IN)    :: XI , H, W, HTREE, RTREE, DTREE
      REAL, INTENT(OUT)   :: CHI_SHADED, ETA_SHADED, CHI_SHADED_TREE, ET
      REAL                :: XI_A, XI_B, X0, Y0, X1, X2, Y1, Y2, CHI_TRE
      ! CHI: SHADOW ON THE GROUND;        ETA: SHADOW ON THE WALL

      XI_A = SQRT(1 + XI**2)
      XI_B = SQRT(1 + XI**(-2))

      X0 = MAX(0.0, W - H * XI) 
      Y0 = MAX(0.0, H - W / XI) 

      X1 = MAX(0.0, DTREE - HTREE * XI - RTREE * XI_A)
      X2 = MAX(0.0, DTREE - HTREE * XI + RTREE * XI_A)

      Y1 = MAX(0.0, HTREE - DTREE / XI - RTREE * XI_B)
      Y2 = MAX(0.0, HTREE - DTREE / XI + RTREE * XI_B)

      CHI_TREE = X2 - X1 
      ETA_TREE = Y2 - Y1 

      !-----------------------------------------------------------------
      ! SHADOW LENGTH ON THE GROUND BY WALL2 AND TREE
      !-----------------------------------------------------------------
      IF (X2 .le. X0) THEN
         CHI_SHADED = W - X0 + CHI_TREE 
         CHI_SHADED_TREE = CHI_TREE 
      ELSEIF (X1 .le. X0 .and. X0 .lt. X2) THEN 
         CHI_SHADED = W - X0 + CHI_TREE - (X2 - X0) 
         CHI_SHADED_TREE = CHI_TREE - (X2 - X0)
      ELSE
         CHI_SHADED = W - X0    
         CHI_SHADED_TREE = 0 
      END IF

      !-----------------------------------------------------------------
      ! SHADOW LENGTH ON THE WALL BY WALL2 AND TREE
      !-----------------------------------------------------------------
      IF (Y2 .le. Y0) THEN 
         ETA_SHADED = Y0         
         ETA_SHADED_TREE = 0
      ELSEIF (Y1 .le. Y0 .and. Y0 .lt. Y2) THEN 
         ETA_SHADED = Y2               
         ETA_SHADED_TREE = Y2 - Y0 
      ELSE
         ETA_SHADED = Y0 + ETA_TREE     
         ETA_SHADED_TREE = ETA_TREE 
      END IF

! ----------------------------------------------------------------------
   END SUBROUTINE SHADOW_TREE
! ----------------------------------------------------------------------

! ----------------------------------------------------------------------
! STOMATAL : CALCULATE LEAF STOMATAL RESISTANCE (urban-nbs)
! ----------------------------------------------------------------------
      SUBROUTINE STOMATAL(RS, RSMIN, SD_FACET, LAI, W2, WR, WS, TA, TS, 

      IMPLICIT NONE

      REAL, INTENT(IN)    :: RSMIN, SD_FACET, LAI, W2, WR, WS, TA, TS, Q
      REAL, INTENT(OUT)   :: RS
      REAL                :: F, FSR, F_THETA, TSC, FE, FT, LAI_EFF
      REAL, PARAMETER     :: SD_LIM     = 30  
      REAL, PARAMETER     :: RSMAX      = 5000 
      REAL, PARAMETER     :: HS         = 54.53    

      LAI_EFF = LAI
      IF (LAI_EFF < 0.01) THEN
         LAI_EFF = 0.01
      END IF

      F = 0.55 * (SD_FACET/SD_LIM) * 2/LAI_EFF
      FSR = (F + RSMIN/RSMAX)/(1 + F)
      FSR = MAX(FSR, 0.0001)

      IF (W2 .gt. 0.75 * WS) THEN
         F_THETA = 1
      ELSEIF (W2 .ge. WR .and. W2 .le. 0.75 * WS) THEN
         F_THETA = (W2 - WR)/(0.75 * WS - WR)
      ELSEIF (W2 .lt. WR) THEN
         F_THETA = 0
      ENDIF

      F_THETA= MAX(F_THETA, 0.0001)

      TSC = TS - 273.15

      FE = 1/(1 + HS * (QSAT - QA))
      FE = MAX(FE, 0.01)

      FT = 1 - 0.0016 * (298 - Ta)**2
      FT = MAX(FT, 0.0001)

      RS = RSMIN/LAI/FSR/F_THETA/FE/FT

! ----------------------------------------------------------------------
  END SUBROUTINE STOMATAL
! ----------------------------------------------------------------------


! ----------------------------------------------------------------------
! LELEAF : CALCULATE LATENT HEAT OF TREE LEAF (urban-nbs)
! ----------------------------------------------------------------------

   SUBROUTINE LELEAF (LE, SW, LW, RA_LEAF, RS_LEAF, RA, TA, QA, QSAT)
  
      IMPLICIT NONE

      REAL, INTENT(IN)    :: SW, LW, RA_LEAF, RS_LEAF, RA, TA, QA, QSAT
      REAL, INTENT(OUT)   :: LE
      REAL                :: RN, TC, S, ESAT, RH, EA, D
      REAL, PARAMETER     :: GAMMA     = 66.1
      REAL, PARAMETER     :: CP        = 1005
      
      RN = SW + LW
      TC = TA - 273.15

      S = 2508.3 * 1000 /(TC + 237.3)/(TC + 237.3) * EXP((17.3 * TC)/(TC
      ESAT = 611 * EXP((17.3 * TC)/(TC + 237.3))
      RH = QA/QSAT
      EA = ESAT * RH
      D = ESAT - EA

      LE = (S * RN + 0.93 * RA * CP * D/RA_LEAF)/(S + 0.93 * GAMMA * (2 

! ----------------------------------------------------------------------
   END SUBROUTINE LELEAF
! ----------------------------------------------------------------------


! ----------------------------------------------------------------------
! force_restore_tree (urban-nbs) 
! Refer to Sang and Soon, BLM, 2007
! ----------------------------------------------------------------------

   SUBROUTINE force_restore_tree(DELT,S,R,H,LE,LAI,TSP,TS)
      IMPLICIT NONE

      REAL, INTENT(IN)  :: DELT,S,R,H,LE,LAI,TSP
      REAL, INTENT(OUT) :: TS
      REAL              :: C
     
      ! C = 4186 * LAI
      C = 640 !(heat capacity per unit leaf area: 640 J/m2/K)

      TS = TSP + DELT* (S+R-H-LE)/C 

! ----------------------------------------------------------------------
    END SUBROUTINE force_restore_tree
! ----------------------------------------------------------------------


! ----------------------------------------------------------------------
! ROOT WATER UPTAKE (urban-nbs) 
! FOLLOWING NOAH_MP, C. He, P. Valayamkunnath, & refactor team (He et al
! ----------------------------------------------------------------------

   SUBROUTINE ROOT_UPTAKE(SROOT, NLAYER, SMC, SMCMAX, SMCDRY, RTREE, LAI

      INTEGER, INTENT(IN) :: NLAYER
      REAL, DIMENSION(1:NLAYER), INTENT(IN)  :: SMC, DZG, ZSOIL
      REAL, INTENT(IN)    :: SMCMAX, SMCDRY, RTREE, LAI_TREE, FVG, RW, E
      REAL, DIMENSION(1:NLAYER), INTENT(OUT) :: SROOT  !(UNIT: M/S)
      REAL, DIMENSION(1:NLAYER)  :: NORMQ, ALPHAI, ROOT, PART2
      REAL                :: ALPHABAR , PART1
      REAL, PARAMETER     :: QC1    = 0.6
      REAL, PARAMETER     :: QC2    = 1.0
      REAL, PARAMETER     :: Lv     = 2.26E6
      REAL, PARAMETER     :: rWD    = 1.E3  ! density of water [kg/m3]

      IF (FVG <= 0.0 .OR. RW <= 0.0 .OR. RTREE <= 0.0 .OR. LAI_TREE <= 0
         SROOT(:) = 0.0
         RETURN
      END IF
	  
      DO K = 1, NLAYER
         NORMQ(K) = (SMC(K) - SMCDRY)/(SMCMAX - SMCDRY)
         IF (NORMQ(K) .gt. QC2) THEN
            ALPHAI(K) = 1.
         ELSEIF (NORMQ(K) .ge. QC1 .and. NORMQ(K) .le. QC2) THEN
            ALPHAI(K) = 1.
         ELSEIF (NORMQ(K) .lt. QC1 .and. NORMQ(K) .ge. 0) THEN
            ALPHAI(K) = NORMQ(K)/QC1
         ELSE
            ALPHAI(K) = 0.0
         END IF
      END DO

      DO K = 1, NLAYER
         ROOT(K) = DZG(K) / (-ZSOIL(NLAYER))
      END DO
      
      ALPHABAR = 0
      DO K = 1, NLAYER
         ALPHABAR = ALPHABAR + ROOT(K)*ALPHAI(K)
      END DO

      IF (ALPHABAR <= 1.0E-12) THEN
         SROOT(:) = 0.0
         RETURN
      END IF

      DO K = 1, NLAYER
         PART1 = 2 * RTREE * LAI_TREE * (ELE/Lv)/rWD
         PART2(K) = ROOT(K) * ALPHAI(K)/ALPHABAR
         SROOT(K) = PART1*PART2(K)/(FVG*RW)
      END DO

! ----------------------------------------------------------------------
   END SUBROUTINE ROOT_UPTAKE
! ----------------------------------------------------------------------

! ----------------------------------------------------------------------
   SUBROUTINE VF_TREE_ANALYTICAL(W, H, ht, rt, trans, &
                                FGS, FGW, FGT, FWS, FWG, FWW, FWT, FTS, 
! ----------------------------------------------------------------------
   ! This subroutine calculates the view factors in a street canyon with
   !
   IMPLICIT NONE

   ! Input arguments
   REAL, INTENT(IN) :: W, H, ht, rt, trans

   ! Output arguments
   REAL, INTENT(OUT) :: FGS, FGW, FGT, FWS, FWG, FWW, FWT, FTS, FTG, FTW

   ! Local variables
   REAL :: dx, dy, tau
   REAL :: FWW_emp, FWG_emp, FWS_emp, FSG_emp, FSW_emp, FGS_emp, FGW_emp
   REAL :: FSW, FSG, FST
   REAL :: FWW_cf1, FWS_cf1, FWG_cf1, FWW_cf2, FWS_cf2, FWG_cf2
   REAL :: FGS_cf1, FGW_cf1, FGS_cf2, FGW_cf2
   REAL :: FSW_cf1, FSG_cf1, FSW_cf2, FSG_cf2
   REAL :: y, d1, theta_blocked_ww, theta_range_ww, theta_blocked_ws, th
   REAL :: x, d2, theta_blocked_gs, theta_range_gs, theta_blocked_gw, th
   REAL :: theta_blocked_sw, theta_range_sw, theta_blocked_sg, theta_ran
   REAL :: A_S, A_G, A_W, A_T
   REAL :: sum_T, resid_T, A_sum_T
   REAL :: sum_W, resid_W, A_sum_W
   REAL :: sum_G, resid_G, A_sum_G
   REAL :: sum_S, resid_S, A_sum_S
   REAL, PARAMETER :: PI = 3.141592653589793
   INTEGER :: i
  
   ! Check constraints
   IF ((2.*rt > W) .OR. (ht + rt > H)) THEN
         CALL wrf_error_fatal('Invalid tree geometry in VF_TREE_ANALYTIC
   END IF

   ! Spatial integration step
   dx = W / 20.0
   dy = H / 20.0

   tau = trans

   ! Empty canyon view factors (each wall)
   FWW_emp = SQRT(1.+(W/H)**2) - W/H  ! Wall->Wall
   FWG_emp = (1.-FWW_emp)/2.          ! Wall->Ground
   FWS_emp = FWG_emp                ! Wall->Sky
   FSG_emp = SQRT(1.+(H/W)**2) - H/W  ! Sky->Ground
   FSW_emp = (1.-FSG_emp)/2.          ! Sky->Wall
   FGS_emp = FSG_emp                ! Ground->Sky
   FGW_emp = (1.-FGS_emp)/2.          ! Ground->Wall

   ! analytical solutions
   ! Tree-to-surface view factors
   FTW = (1./PI) * ATAN(H / W)
   FTS = (1./PI) * ATAN(W / (2. * (H - ht)))
   FTG = (1./PI) * ATAN(W / (2. * ht))

   ! Reciprocal
   FWT = (2. * rt / H) * ATAN(H / W)
   FGT = (2. * rt / W) * ATAN(W / (2. * ht))
   FST = (2. * rt / W) * ATAN(W / (2. * (H - ht)))

   ! transmissivity
   FWT = FWT * (1. - tau)
   FST = FST * (1. - tau)
   FGT = FGT * (1. - tau)

   ! wall-to-surface view factors
   ! correction factor
   FWW_cf1 = 0.0; FWS_cf1 = 0.0; FWG_cf1 = 0.0
   FWW_cf2 = 0.0; FWS_cf2 = 0.0; FWG_cf2 = 0.0

   DO i = 1, NINT(H/dy)
         y = dy * i - dy/2.
         d1 = SQRT((W/2.)**2 + (y - ht)**2)
         theta_blocked_ww = MAX(0.0, &
            cdf2D_VF(MIN(PI/2. + ATAN((ht - y)/(W/2.)) + ASIN(rt / d1), 
            cdf2D_VF(MAX(PI/2. + ATAN((ht - y)/(W/2.)) - ASIN(rt / d1), 
            )
         theta_range_ww = cdf2D_VF(PI/2. + ATAN((H - y)/W)) - cdf2D_VF(A
         theta_blocked_ww = theta_blocked_ww*(1.-tau)
         FWW_cf1 = FWW_cf1 + dy * (theta_range_ww-theta_blocked_ww)
         FWW_cf2 = FWW_cf2 + dy * theta_range_ww

         theta_blocked_ws = MAX(0.0, &
            cdf2D_VF(MIN(PI/2. + ATAN((ht - y)/(W/2.)) + ASIN(rt / d1), 
            cdf2D_VF(MAX(PI/2. + ATAN((ht - y)/(W/2.)) - ASIN(rt / d1), 
            )
         theta_range_ws = cdf2D_VF(PI) - cdf2D_VF(PI/2. + ATAN((H - y)/W
         theta_blocked_ws = theta_blocked_ws*(1.-tau)
         FWS_cf1 = FWS_cf1 + dy * (theta_range_ws-theta_blocked_ws)
         FWS_cf2 = FWS_cf2 + dy * theta_range_ws

         theta_blocked_wg = MAX(0.0, &
            cdf2D_VF(MIN(PI/2. + ATAN((ht - y)/(W/2.)) + ASIN(rt / d1), 
            cdf2D_VF(MAX(PI/2. + ATAN((ht - y)/(W/2.)) - ASIN(rt / d1), 
            )
         theta_range_wg = cdf2D_VF(ATAN(W/y))-cdf2D_VF(0.0)
         theta_blocked_wg = theta_blocked_wg*(1.-tau)
         FWG_cf1 = FWG_cf1 + dy * (theta_range_wg-theta_blocked_wg)
         FWG_cf2 = FWG_cf2 + dy * theta_range_wg
   END DO

   ! average across all intervals
   IF (FWW_cf2 > 0.0) FWW = FWW_emp * FWW_cf1 / FWW_cf2
   IF (FWS_cf2 > 0.0) FWS = FWS_emp * FWS_cf1 / FWS_cf2
   IF (FWG_cf2 > 0.0) FWG = FWG_emp * FWG_cf1 / FWG_cf2

   ! ground-to-surface view factors
   FGS_cf1 = 0.0; FGW_cf1 = 0.0
   FGS_cf2 = 0.0; FGW_cf2 = 0.0

   DO i = 1, NINT(W/dx)
         x = dx * i - dx/2.
         d2 = SQRT((W/2. - x)**2 + ht**2)
         theta_blocked_gs = MAX(0.0, &
            cdf2D_VF(MIN(PI/2. + ATAN((x - W/2.)/ht) + ASIN(rt / d2), PI
            cdf2D_VF(MAX(PI/2. + ATAN((x - W/2.)/ht) - ASIN(rt / d2), AT
            )
         theta_range_gs = cdf2D_VF(PI/2. + ATAN(x/H)) - cdf2D_VF(ATAN(H/
         theta_blocked_gs = theta_blocked_gs*(1.-tau)
         FGS_cf1 = FGS_cf1 + dx * (theta_range_gs-theta_blocked_gs)
         FGS_cf2 = FGS_cf2 + dx * theta_range_gs

         theta_blocked_gw = MAX(0.0, &
            cdf2D_VF(MIN(PI/2. + ATAN((x - W/2.)/ht) + ASIN(rt / d2), AT
            cdf2D_VF(MAX(PI/2. + ATAN((x - W/2.)/ht) - ASIN(rt / d2), 0.
            )
         theta_range_gw = cdf2D_VF(ATAN(H/(W - x)))-cdf2D_VF(0.0)
         theta_blocked_gw = theta_blocked_gw*(1.-tau)
         FGW_cf1 = FGW_cf1 + dx * (theta_range_gw-theta_blocked_gw)
         FGW_cf2 = FGW_cf2 + dx * theta_range_gw
   END DO

   ! average across all intervals
   IF (FGW_cf2 > 0.0) FGW = FGW_emp*FGW_cf1/FGW_cf2
   IF (FGS_cf2 > 0.0) FGS = FGS_emp*FGS_cf1/FGS_cf2

   ! sky-to-surface view factor
   FSW_cf1 = 0.0; FSG_cf1 = 0.0
   FSW_cf2 = 0.0; FSG_cf2 = 0.0

   DO i=1, NINT(W/dx)
         x = dx*i-dx/2.
         d2 = SQRT((W/2. - x)**2 + (H-ht)**2)
         theta_blocked_sw = MAX(0.0, &
            cdf2D_VF(MIN(PI/2. + ATAN((x - W/2.) / (H-ht)) + ASIN(rt / d
            cdf2D_VF(MAX(PI/2. + ATAN((x - W/2.) / (H-ht)) - ASIN(rt / d
            )
         theta_range_sw = cdf2D_VF(ATAN(H/(W-x)))-cdf2D_VF(0.0)
         theta_blocked_sw = theta_blocked_sw*(1.-tau)
         FSW_cf1 = FSW_cf1 + dx * (theta_range_sw-theta_blocked_sw)
         FSW_cf2 = FSW_cf2 + dx * theta_range_sw

         theta_blocked_sg = MAX(0.0, &
            cdf2D_VF(MIN(PI/2. + ATAN((x - W/2.) / (H-ht)) + ASIN(rt / d
            cdf2D_VF(MAX(PI/2. + ATAN((x - W/2.) / (H-ht)) - ASIN(rt / d
            )

         theta_range_sg = cdf2D_VF(PI/2. + ATAN(x/H)) - cdf2D_VF(ATAN(H/
         theta_blocked_sg = theta_blocked_sg*(1.-tau)
         FSG_cf1 = FSG_cf1 + dx * (theta_range_sg-theta_blocked_sg)
         FSG_cf2 = FSG_cf2 + dx * theta_range_sg

   END DO

   IF (FSW_cf2 > 0.0) FSW = FSW_emp*FSW_cf1/FSW_cf2
   IF (FSG_cf2 > 0.0) FSG = FSG_emp*FSG_cf1/FSG_cf2

   ! post-correction for residuals
   ! Areas
   A_S = W       ! Sky
   A_G = W       ! Ground
   A_W = H       ! Each wall
   A_T = 2.*PI*rt  ! Tree surface area

   ! TREE surface
   sum_T = FTS + FTG + 2.*FTW
   resid_T = 1. - sum_T
   A_sum_T = A_S + A_G + 2.*A_W
   FTS = FTS + resid_T * (A_S / A_sum_T)
   FTG = FTG + resid_T * (A_G / A_sum_T)
   FTW = FTW + resid_T * (A_W / A_sum_T)  ! per wall

   ! WALL surface
   sum_W = FWS + FWG + FWW + FWT
   resid_W = 1. - sum_W
   A_sum_W = A_S + A_G + A_W + A_T
   FWS = FWS + resid_W * (A_S / A_sum_W)
   FWG = FWG + resid_W * (A_G / A_sum_W)
   FWW = FWW + resid_W * (A_W / A_sum_W)
   FWT = FWT + resid_W * (A_T / A_sum_W)

   ! GROUND surface
   sum_G = FGS + 2.*FGW + FGT
   resid_G = 1. - sum_G
   A_sum_G = A_S + 2.*A_W + A_T
   FGS = FGS + resid_G * (A_S / A_sum_G)
   FGW = FGW + resid_G * (A_W / A_sum_G)  ! per wall
   FGT = FGT + resid_G * (A_T / A_sum_G)

   ! SKY surface
   sum_S = 2.*FSW + FSG + FST
   resid_S = 1. - sum_S
   A_sum_S = 2.*A_W + A_G + A_T
   FSW = FSW + resid_S * (A_W / A_sum_S)  ! per wall
   FSG = FSG + resid_S * (A_G / A_sum_S)
   FST = FST + resid_S * (A_T / A_sum_S)

   CONTAINS
      ELEMENTAL PURE FUNCTION cdf2D_VF(theta) RESULT(angleCDF)
         REAL               :: angleCDF
         REAL, INTENT(IN)   :: theta
         angleCDF = 0.5 * (1. - COS(theta))
      END FUNCTION cdf2D_VF 

   ! -------------------------------------------------------------------
   END SUBROUTINE VF_TREE_ANALYTICAL
   ! -------------------------------------------------------------------

END MODULE module_sf_urban
