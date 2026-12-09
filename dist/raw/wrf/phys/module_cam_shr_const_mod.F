#define WRF_PORT
#define MODAL_AERO
! Updated to CESM1.0.3 (CAM5.1.01) by Balwinder.Singh@pnnl.gov

!=======================================================================
! SVN $Id: shr_const_mod.F90 6749 2007-10-04 20:58:20Z jwolfe $
! SVN $URL: https://svn-ccsm-models.cgd.ucar.edu/csm_share/branch_tags/c
!=======================================================================

MODULE shr_const_mod

   use shr_kind_mod

   integer(SHR_KIND_IN),parameter,private :: R8 = SHR_KIND_R8 ! rename f

   !--------------------------------------------------------------------
   ! physical constants (all data public)
   !--------------------------------------------------------------------
   public

   real(R8),parameter :: SHR_CONST_PI      = 3.14159265358979323846_R8  
   real(R8),parameter :: SHR_CONST_CDAY    = 86400.0_R8      ! sec in ca
   real(R8),parameter :: SHR_CONST_SDAY    = 86164.0_R8      ! sec in si
   real(R8),parameter :: SHR_CONST_OMEGA   = 2.0_R8*SHR_CONST_PI/SHR_CON
   real(R8),parameter :: SHR_CONST_REARTH  = 6.37122e6_R8    ! radius of
   real(R8),parameter :: SHR_CONST_G       = 9.80616_R8      ! accelerat

   real(R8),parameter :: SHR_CONST_STEBOL  = 5.67e-8_R8      ! Stefan-Bo
   real(R8),parameter :: SHR_CONST_BOLTZ   = 1.38065e-23_R8  ! Boltzmann
   real(R8),parameter :: SHR_CONST_AVOGAD  = 6.02214e26_R8   ! Avogadro'
   real(R8),parameter :: SHR_CONST_RGAS    = SHR_CONST_AVOGAD*SHR_CONST_
   real(R8),parameter :: SHR_CONST_MWDAIR  = 28.966_R8       ! molecular
   real(R8),parameter :: SHR_CONST_MWWV    = 18.016_R8       ! molecular
   real(R8),parameter :: SHR_CONST_RDAIR   = SHR_CONST_RGAS/SHR_CONST_MW
   real(R8),parameter :: SHR_CONST_RWV     = SHR_CONST_RGAS/SHR_CONST_MW
   real(R8),parameter :: SHR_CONST_ZVIR    = (SHR_CONST_RWV/SHR_CONST_RD
   real(R8),parameter :: SHR_CONST_KARMAN  = 0.4_R8          ! Von Karma
   real(R8),parameter :: SHR_CONST_PSTD    = 101325.0_R8     ! standard 
   real(R8),parameter :: SHR_CONST_PDB     = 0.0112372_R8    ! ratio of 
 
   real(R8),parameter :: SHR_CONST_TKTRIP  = 273.16_R8       ! triple po
   real(R8),parameter :: SHR_CONST_TKFRZ   = 273.15_R8       ! freezing 
   real(R8),parameter :: SHR_CONST_TKFRZSW = SHR_CONST_TKFRZ - 1.8_R8 ! 

   real(R8),parameter :: SHR_CONST_RHODAIR = &               ! density o
                         SHR_CONST_PSTD/(SHR_CONST_RDAIR*SHR_CONST_TKFRZ
   real(R8),parameter :: SHR_CONST_RHOFW   = 1.000e3_R8      ! density o
   real(R8),parameter :: SHR_CONST_RHOSW   = 1.026e3_R8      ! density o
   real(R8),parameter :: SHR_CONST_RHOICE  = 0.917e3_R8      ! density o
   real(R8),parameter :: SHR_CONST_CPDAIR  = 1.00464e3_R8    ! specific 
   real(R8),parameter :: SHR_CONST_CPWV    = 1.810e3_R8      ! specific 
   real(R8),parameter :: SHR_CONST_CPVIR   = (SHR_CONST_CPWV/SHR_CONST_C
   real(R8),parameter :: SHR_CONST_CPFW    = 4.188e3_R8      ! specific 
   real(R8),parameter :: SHR_CONST_CPSW    = 3.996e3_R8      ! specific 
   real(R8),parameter :: SHR_CONST_CPICE   = 2.11727e3_R8    ! specific 
   real(R8),parameter :: SHR_CONST_LATICE  = 3.337e5_R8      ! latent he
   real(R8),parameter :: SHR_CONST_LATVAP  = 2.501e6_R8      ! latent he
   real(R8),parameter :: SHR_CONST_LATSUB  = &               ! latent he
                         SHR_CONST_LATICE + SHR_CONST_LATVAP
   real(R8),parameter :: SHR_CONST_OCN_REF_SAL = 34.7_R8     ! ocn ref s
   real(R8),parameter :: SHR_CONST_ICE_REF_SAL =  4.0_R8     ! ice ref s

   real(R8),parameter :: SHR_CONST_SPVAL   = 1.0e30_R8       ! special m

END MODULE shr_const_mod
