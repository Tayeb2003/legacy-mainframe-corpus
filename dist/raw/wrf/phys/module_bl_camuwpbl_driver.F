#define MODAL_AERO
MODULE module_bl_camuwpbl_driver
  !Note: Comments starting with "!!" are directly taken from CAM's inter
  !This modules is based on vertical_diffusion.F90 of CAM5

  !List of possible modifications in the future:
  !_____________________________________________
  !1. Constituents(per Kg of DRY air or "dry" constituents) are not diff
  !   makes DRY constituents diffusion decision flag 'true' is commented
  !   Therefore the flag is ALWAYS false for DRY constituent diffusion.
  !
  !   REASON: DRY constituents are Aerosols and other species (excepts f
  !   ------  In WRF, DRY constituents appear only when WRF_CHEM simulat
  !           in dry_dep_driver of WRF_CHEM. Therefore, DRY constituents
  !
  !2. The liquid number concentrations is NOT diffused(or mixed) in PBL 
  !   concentrations in dropmixnuc. 
  !3. Surface fluxes for ALL the constituents are ZERO except for the wa
  !4. Molecular diffusion is turned off for now
  !5. Mountain stresses are not computed for now (all calls to Mountain 
  !6. *Formulas used for computing surface stresses is based on the form
  !   This formula may not work well for ocean surfaces (possible future
  !_____________________________________________


  !!--------------------------------------------------------------------
  !! Module to compute vertical diffusion of momentum,  moisture, trace 
  !! and static energy. Separate modules compute                        
  !!   1. stresses associated with turbulent flow over orography        
  !!      ( turbulent mountain stress )                                 
  !!   2. eddy diffusivities, including nonlocal tranport terms         
  !!   3. molecular diffusivities                                       
  !!   4. coming soon... gravity wave drag                              
  !! Lastly, a implicit diffusion solver is called, and tendencies retri
  !! differencing the diffused and initial states.                      
  !!                                                                    
  !! Calling sequence:                                                  
  !!                                                                    
  !!  vertical_diffusion_init      Initializes vertical diffustion const
  !!        init_molec_diff        Initializes molecular diffusivity mod
  !!        init_eddy_diff         Initializes eddy diffusivity module (
  !!        init_tms               Initializes turbulent mountain stress
  !!        init_vdiff             Initializes diffusion solver module  
  !!  vertical_diffusion_ts_init   Time step initialization (only used f
  !!  vertical_diffusion_tend      Computes vertical diffusion tendencie
  !!        compute_tms            Computes turbulent mountain stresses 
  !!        compute_eddy_diff      Computes eddy diffusivities and count
  !!        compute_vdiff          Solves vertical diffusion equations, 
  !!                                                                    
  !!---------------------------Code history-----------------------------
  !! J. Rosinski : Jun. 1992                                            
  !! J. McCaa    : Sep. 2004                                            
  !! S. Park     : Aug. 2006, Dec. 2008. Jan. 2010                      
  !  B. Singh    : Nov. 2010 (ported to WRF by balwinder.singh@pnl.gov)
  !!--------------------------------------------------------------------

  use shr_kind_mod,       only : r8 => shr_kind_r8
  use module_cam_support, only : pcols, pver, pverp, endrun, iulog,field
  use constituents,       only : qmin
  use diffusion_solver,   only : vdiff_selector
  use physconst,          only :          &
       cpair  , &     ! Specific heat of dry air
       gravit , &     ! Acceleration due to gravity
       rair   , &     ! Gas constant for dry air
       zvir   , &     ! rh2o/rair - 1
       latvap , &     ! Latent heat of vaporization
       latice , &     ! Latent heat of fusion
       karman , &     ! von Karman constant 
       mwdry  , &     ! Molecular weight of dry air
       avogad , &     ! Avogadro's number
       boltz          ! Boltzman's constant
  
  implicit none
  private      
  save
  
  !! ----------------- !
  !! Public interfaces !
  !! ----------------- !
  
  public camuwpblinit   ! Initialization
  public camuwpbl       ! Driver for the PBL scheme
  public vd_register    ! Init routine for constituents
  
  !! ------------ !
  !! Private data !
  !! ------------ !
  
  character(len=16)    :: eddy_scheme                  !! Default set in
  !!     'HB'       = Holtslag and Boville (default)
  !!     'HBR'      = Holtslag and Boville and Rash 
  !!     'diag_TKE' = Bretherton and Park ( UW Moist Turbulence Scheme )
  integer, parameter   :: nturb = 5                    !! Number of iter
  logical, parameter   :: wstarent = .true.            !! Use wstar (.tr
  logical              :: do_pseudocon_diff = .false.  !! If .true., do 

  
  character(len=16)    :: shallow_scheme               !! For checking c
  !!     'Hack'     = Hack Shallow Convection Scheme
  !!     'UW'       = Park and Bretherton ( UW Shallow Convection Scheme
  character(len=16)    :: microp_scheme                !! Microphysics s
  
  logical              :: do_molec_diff = .false.      !! Switch for mol
  logical              :: do_tms                       !! Switch for tur
  real(r8)             :: tms_orocnst                  !! Converts from 
  real(r8)             :: tms_z0fac                    ! Converts from s
  
  type(vdiff_selector) :: fieldlist_wet                !! Logical switch
  type(vdiff_selector) :: fieldlist_dry                !! Logical switch
  integer              :: ntop                         !! Top interface 
  integer              :: nbot                         !! Bottom interfa
  integer              :: tke_idx, kvh_idx, kvm_idx    !! TKE and eddy d
  integer              :: turbtype_idx, smaw_idx       !! Turbulence typ
  integer              :: tauresx_idx, tauresy_idx     !! Redisual stres
 
  integer              :: ixcldice, ixcldliq           !! Constituent in
  integer              :: ixnumice, ixnumliq
#ifdef MODAL_AERO
  integer              :: ixndrop
#endif
  integer              :: wgustd_index   
CONTAINS
  
  subroutine camuwpbl(dt,u_phy,v_phy,th_phy,rho,qv_curr,hfx,qfx,ustar,p8
       ,p_phy,z,t_phy,qc_curr,qi_curr,z_at_w,cldfra_old_mp,cldfra,ht    
       ,rthratenlw,exner,is_CAMMGMP_used                                
       ,itimestep,qnc_curr,qni_curr,wsedl3d                             
       ,ids,ide, jds,jde, kds,kde                                       
       ,ims,ime, jms,jme, kms,kme                                       
       ,its,ite, jts,jte, kts,kte                                       
!Intent-inout 
       ,tauresx2d,tauresy2d                                             
       ,rublten,rvblten,rthblten,rqiblten,rqniblten,rqvblten,rqcblten   
       ,kvm3d,kvh3d                                                     
!Intent-out
       ,tpert2d,qpert2d,wpert2d,smaw3d,turbtype3d                       
       ,tke_pbl,pblh2d,kpbl2d                                           

    !!---------------------------------------------------- !
    !! This is an interface routine for vertical diffusion !
    !  This subroutine is called by module_pbl_driver and  !
    !  it calls: wrf_error_fatal,compute_tms,              !
    !  compute_eddy_diff,aqsat,compute_vdiff and           !
    !  positive_moisture.
    !!---------------------------------------------------- !
    use module_cam_support,    only : pcols
    use trb_mtn_stress,        only : compute_tms
    use eddy_diff,             only : compute_eddy_diff
    use wv_saturation,         only : fqsatd, aqsat
    use molec_diff,            only : compute_molec_diff, vd_lu_qdecomp
    use constituents,          only : qmincg, qmin
    use diffusion_solver !!, only : compute_vdiff, any, operator(.not.)
#ifdef MODAL_AERO
    use modal_aero_data
#endif
    
    implicit none   
    
    !-------------------------------------------------------------------
    !                             Input                                 
    !-------------------------------------------------------------------
    logical, intent(in) :: is_CAMMGMP_used
    integer, intent(in) :: ids,ide, jds,jde, kds,kde
    integer, intent(in) :: ims,ime, jms,jme, kms,kme
    integer, intent(in) :: its,ite, jts,jte, kts,kte
    integer, intent(in) :: itimestep

    real, intent(in) :: dt                                              
    
    real, dimension( ims:ime,jms:jme ), intent(in) :: hfx               
    real, dimension( ims:ime,jms:jme ), intent(in) :: qfx               
    real, dimension( ims:ime,jms:jme ), intent(in) :: ustar             
    real, dimension( ims:ime,jms:jme ), intent(in) :: ht                

    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: v_phy   
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: u_phy   
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: th_phy  
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: rho     
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: qv_curr 
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: qc_curr 
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: qi_curr 
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: qnc_curr
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: qni_curr
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: p_phy   
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: p8w     
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: z       
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: t_phy   
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: z_at_w  
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: cldfra_o
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: cldfra  
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: exner   
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: rthraten
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(in) :: wsedl3d 

    
    
    !-------------------------------------------------------------------
    !                          Output                                   
    !-------------------------------------------------------------------
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(inout) :: rublt
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(inout) :: rvblt
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(inout) :: rthbl
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(inout) :: rqvbl
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(inout) :: rqcbl
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(inout) :: rqibl
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(inout) :: rqnib

    integer, dimension( ims:ime,jms:jme ), intent(out) :: kpbl2d !Layer 
    real,    dimension( ims:ime,jms:jme ), intent(out) :: pblh2d !Planet

    real, dimension( ims:ime, kms:kme, jms:jme ), intent(out) :: tke_pbl
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(out) :: turbtyp
    real, dimension( ims:ime, kms:kme, jms:jme ), intent(out) :: smaw3d 
        

    
    !-------------------------------------------------------------------
    !     Local, carried on from one timestep to the other (defined in r
    !-------------------------------------------------------------------
    
    real, dimension( ims:ime, jms:jme )         , intent(inout ):: taure
    real, dimension( ims:ime, jms:jme )         , intent(out)   :: tpert
    real, dimension( ims:ime, jms:jme )         , intent(out)   :: qpert
    real, dimension( ims:ime, jms:jme )         , intent(out)   :: wpert

    real, dimension( ims:ime, kms:kme, jms:jme ), intent(inout) :: kvm3d


    !-------------------------------------------------------------------
    !                               Local                               
    !-------------------------------------------------------------------

    character(128) :: errstring                              ! Error sta
    logical        :: kvinit                                 ! Tell comp
    logical        :: is_first_step                          ! Flag to k
    integer        :: i,j,k,itsp1,itile_len,ktep1,kflip,ncol,ips,icnst,m
    integer        :: lchnk                                  ! Chunk ide
    real(r8)       :: tauFac, uMean, dp, multFrc
    real(r8)       :: ztodt                                  ! 2*delta-t
    real(r8)       :: rztodt                                 ! 1./ztodt 
	real(r8),parameter :: invalidVal = -999888777.0_r8

    real(r8) :: topflx(  pcols)                              ! Molecular
    real(r8) :: wpert(   pcols)                              ! Turbulent
    real(r8) :: tauresx( pcols)                              ! [Residual
    real(r8) :: tauresy( pcols)                              ! for turb 
    real(r8) :: ipbl(    pcols)                              ! If 1, PBL
    real(r8) :: kpblh(   pcols)                              ! Layer ind
    real(r8) :: wstarPBL(pcols)                              ! Convectiv
    real(r8) :: sgh(     pcols)                              ! Standard 
    real(r8) :: landfrac(pcols)                              ! Land frac
    real(r8) :: taux(    pcols)                              ! x surface
    real(r8) :: tauy(    pcols)                              ! y surface
    real(r8) :: tautotx( pcols)                              ! U compone
    real(r8) :: tautoty( pcols)                              ! V compone
    real(r8) :: ksrftms( pcols)                              ! Turbulent
    real(r8) :: tautmsx( pcols)                              ! U compone
    real(r8) :: tautmsy( pcols)                              ! V compone
    real(r8) :: ustar8(  pcols)                              ! Surface f
    real(r8) :: pblh(    pcols)                              ! Planetary
    real(r8) :: tpert(   pcols)                              ! Convectiv
    real(r8) :: qpert(   pcols)                              ! Convectiv
    real(r8) :: shflx(   pcols)                              ! Surface s
    real(r8) :: phis(    pcols)                              ! Geopotent

    real(r8) :: cldn8(      pcols,kte)                       ! New strat
    real(r8) :: qrl8(       pcols,kte)                       ! LW radiat
    real(r8) :: wsedl8(     pcols,kte)                       ! Sedimenta
    real(r8) :: dtk(        pcols,kte)                       ! T tendenc
    real(r8) :: qt(         pcols,kte)                       !
    real(r8) :: sl_prePBL(  pcols,kte)                       !
    real(r8) :: qt_prePBL(  pcols,kte)                       !
    real(r8) :: slten(      pcols,kte)                       !
    real(r8) :: qtten(      pcols,kte)                       !
    real(r8) :: sl(         pcols,kte)                       !          
    real(r8) :: ftem(       pcols,kte)                       ! Saturatio
    real(r8) :: ftem_prePBL(pcols,kte)                       ! Saturatio
    real(r8) :: ftem_aftPBL(pcols,kte)                       ! Saturatio
    real(r8) :: tem2(       pcols,kte)                       ! Saturatio
    real(r8) :: t_aftPBL(   pcols,kte)                       ! Temperatu
    real(r8) :: tten(       pcols,kte)                       ! Temperatu
    real(r8) :: rhten(      pcols,kte)                       ! RH tenden
    real(r8) :: qv_aft_PBL( pcols,kte)                       ! qv after 
    real(r8) :: ql_aft_PBL( pcols,kte)                       ! ql after 
    real(r8) :: qi_aft_PBL( pcols,kte)                       ! qi after 
    real(r8) :: s_aft_PBL(  pcols,kte)                       ! s after P
    real(r8) :: u_aft_PBL(  pcols,kte)                       ! u after P
    real(r8) :: v_aft_PBL(  pcols,kte)                       ! v after P
    real(r8) :: qv_pro(     pcols,kte)                       !
    real(r8) :: ql_pro(     pcols,kte)                       !
    real(r8) :: qi_pro(     pcols,kte)                       !
    real(r8) :: s_pro(      pcols,kte)                       !
    real(r8) :: t_pro(      pcols,kte)                       !
    real(r8) :: u8(         pcols,kte)                       ! x compone
    real(r8) :: v8(         pcols,kte)                       ! y compone
    real(r8) :: t8(         pcols,kte)                       ! 
    real(r8) :: pmid8(      pcols,kte)                       ! Pressure 
    real(r8) :: pmiddry8(   pcols,kte)                       ! Dry Press
    real(r8) :: zm8(        pcols,kte)                       ! Height at
    real(r8) :: exner8(     pcols,kte)                       ! exner fun
    real(r8) :: s8(         pcols,kte)                       ! Dry stati
    real(r8) :: rpdel8(     pcols,kte)                       ! Inverse o
    real(r8) :: pdel8(      pcols,kte)                       ! Pressure 
    real(r8) :: rpdeldry8(  pcols,kte)                       ! Inverse o
    real(r8) :: pdeldry8(   pcols,kte)                       ! dry press
    REAL(r8) :: stnd(       pcols,kte)                       ! Heating r
    
    real(r8) :: tke8(     pcols,kte+1)                       ! Turbulent
    real(r8) :: turbtype( pcols,kte+1)                       ! Turbulent
    real(r8) :: smaw(     pcols,kte+1)                       ! Normalize
                                                             ! This is 1
    real(r8) :: cgs(      pcols,kte+1)                       ! Counter-g
    real(r8) :: cgh(      pcols,kte+1)                       ! Counter-g
    real(r8) :: kvh(      pcols,kte+1)                       ! Eddy diff
    real(r8) :: kvm(      pcols,kte+1)                       ! Eddy diff
    real(r8) :: kvq(      pcols,kte+1)                       ! Eddy diff
    real(r8) :: kvh_in(   pcols,kte+1)                       ! kvh from 
    real(r8) :: kvm_in(   pcols,kte+1)                       ! kvm from 
    real(r8) :: bprod(    pcols,kte+1)                       ! Buoyancy 
    real(r8) :: sprod(    pcols,kte+1)                       ! Shear pro
    real(r8) :: sfi(      pcols,kte+1)                       ! Saturatio
    real(r8) :: pint8(    pcols,kte+1)                       ! Pressure 
    real(r8) :: pintdry8( pcols,kte+1)                       ! Dry press
    real(r8) :: zi8(      pcols,kte+1)                       ! Height at

    real(r8) :: cloud(     pcols,kte,pcnst)                      ! Holde
    real(r8) :: cloudtnd(  pcols,kte,pcnst)                      ! Holde
    real(r8) :: wind_tends(pcols,kte,2)                      ! Wind comp

    real(r8) :: cflx(pcols,pcnst)                            ! Surface c
    
#ifdef MODAL_AERO
    real(r8) :: tmp1(pcols)                                         ! Te
    integer  :: l, lspec
#endif
    !! ----------------------- !
    !! Main Computation Begins !
    !! ----------------------- !

    do icnst = 1 , pcnst
       !Setting curface fluxes for all constituents to be zero. Later, c
       cflx(:pcols,icnst)  = 0.0_r8
    enddo

    is_first_step  = .false.
    if(itimestep == 1) then
       is_first_step = .true.
    endif
    ncol   = pcols
    ztodt  = DT
    rztodt = 1.0_r8 / ztodt

    !Few definitions in this subroutine require that ncol==1
    if(ncol .NE. 1) then
       call wrf_error_fatal('Number of CAM Columns (NCOL) in CAMUWPBL sc
    endif

    !Initialize errstring
    errstring = ''

    
    !-------------------------------------------------------------------
    !Map CAM variables to the corresponding WRF variables               
    !Loop over the points in the tile and treat them each as a CAM Chunk
    !-------------------------------------------------------------------
    itsp1     = its - 1 
    itile_len = ite - itsp1
    do j    = jts , jte
       do i = its , ite

          lchnk   = (j - jts) * itile_len + (i - itsp1)          !1-D in
          phis(1) = ht(i,j) * gravit                             !Used f

          !Flip vertically quantities computed at the mid points
          ktep1 = kte + 1
          do k  = kts,kte
             kflip               = ktep1 - k
             
             !Loop is used as vector assignment may take more computatio
             do icnst = 1 , pcnst
                !Setting cloud and cloudtnd to values (obtained from mod
                !1st,2nd,3rd and 5th constituents are used (see the assi
                cloud(1,kflip,icnst)    = invalidVal
                cloudtnd(1,kflip,icnst) = invalidVal
             enddo

             u8(      1,kflip)   = u_phy(i,k,j)  ! X-component of veloci
             v8(      1,kflip)   = v_phy(i,k,j)  ! Y-component of veloci

             pmid8(   1,kflip)   = p_phy(i,k,j)  ! Pressure     at the m
             
             dp                  = p8w(i,k,j) - p8w(i,k+1,j) !Change in 
             pdel8(  1,kflip)    = dp
             rpdel8(  1,kflip)   = 1.0_r8/dp     ! Reciprocal of pressur
             zm8(     1,kflip)   = z(i,k,j)-ht(i,j)      ! Height above 
             t8(      1,kflip)   = t_phy(i,k,j)  ! Temprature at the mid
             
             s8(      1,kflip)   = cpair *t8(1,kflip) + gravit*zm8(1,kfl
             qrl8(    1,kflip)   = rthratenlw(i,k,j) * exner(i,k,j) * cp

             wsedl8(  1,kflip)   = wsedl3d(i,k,j)               ! Sedime
             
             !Following three formulas are obtained from ported CAM's ZM
             !Values of 0 cause a crash in entropy
             multFrc                  =  1._r8/(1._r8 + qv_curr(i,k,j))
             cloud( 1,kflip,1)        = max( qv_curr(i,k,j) * multFrc, 1
             cloud( 1,kflip,ixcldliq) = qc_curr(i,k,j)  * multFrc       
             cloud( 1,kflip,ixcldice) = qi_curr(i,k,j)  * multFrc       
             cloud( 1,kflip,ixnumliq) = qnc_curr(i,k,j) * multFrc 
             cloud( 1,kflip,ixnumice) = qni_curr(i,k,j) * multFrc 

             exner8(1,kflip)   = exner(i,k,j)   !Exner function (no unit
             if(is_CAMMGMP_used) then
                cldn8( 1,kflip)   = cldfra_old_mp(i,k,j)  !Cloud fractio
             else
                cldn8( 1,kflip)   = cldfra(i,k,j)  !Cloud fraction (no u
             endif

             !Following formula is obtained from physics_types.F90 of CA
             pdeldry8(1,kflip)    =  pdel8(1,kflip)*(1._r8-cloud(1,kflip
             rpdeldry8(1,kflip)   =  1._r8/pdeldry8(1,kflip)

          enddo
          
          do k = kts,kte+1
             kflip = kte - k + 2

             pint8(   1,kflip) = p8w(   i,k,j) ! Pressure at interfaces 

             zi8(     1,kflip) = z_at_w(i,k,j) -ht(i,j) ! Height at inte

             !Initialize Variables to zero, these are outputs from the "
             kvq(1,kflip)   = 0.0_r8        ! Eddy diffusivity for const
             cgh(1,kflip)   = 0.0_r8        ! Counter-gradient term for 
             cgs(1,kflip)   = 0.0_r8        ! Counter-gradient star     
             if( is_first_step ) then
                kvm3d(i,k,j) = 0.0_r8     ! Eddy diffusivity for heat   
                kvh3d(i,k,j) = 0.0_r8     ! Eddy diffusivity for momentu
             endif
             kvh(1,kflip)   = kvh3d(i,k,j)  
             kvm(1,kflip)   = kvm3d(i,k,j)  
          end do

          !Compute pintdry8 and pmiddry8
          !Following formula is obtained from physics_types.F90 of CAM (
          pintdry8(1,1) = pint8(1,1)          
          do k = 1, pver
             pintdry8(1,k+1) =  pintdry8(1,k)  + pdeldry8(1,k)
             pmiddry8(1,k)   = (pintdry8(1,k+1)+ pintdry8(1,k))*0.5_r8
          end do

          shflx(   ncol) = hfx(i,j)  ! Surface sensible heat flux (w/m2)

          !SGH and LANDFRAC are inputs for the compute_tms subroutine. P
          sgh(     ncol) = 0.0_r8    ! Standard deviation of orography (
          landfrac(ncol) = 0.0_r8    ! Fraction (unitless)              

          uMean      = sqrt( u_phy(i,kts,j) * u_phy(i,kts,j) +  v_phy(i,
          tauFac     = rho(i,kts,j) * ustar(i,j) *ustar(i,j)/uMean

          taux(ncol) = -tauFac * u_phy(i,kts,j)  ! x surface stress (N/m
          tauy(ncol) = -tauFac * v_phy(i,kts,j)  ! y surface stress (N/m

          !! Retrieve 'tauresx, tauresy' from from the last timestep
          if( is_first_step ) then
             tauresx2d(i,j) = 0._r8
             tauresy2d(i,j) = 0._r8
          endif
          tauresx(:ncol) = tauresx2d(i,j)
          tauresy(:ncol) = tauresy2d(i,j)
          
          !! All variables are modified by vertical diffusion
          
          !!------------------------------------------!
          !! Computation of turbulent mountain stress !
          !!------------------------------------------!
          
          !! Consistent with the computation of 'normal' drag coefficien
          !! the raw input (u,v) to compute 'ksrftms', not the provision
          !! within the iteration loop of the PBL scheme. 

          if( do_tms ) then
             call compute_tms( pcols   , pver    , ncol  , &
                  u8      , v8      , t8       , pmid8   , & 
                  exner8  , zm8     , sgh      , ksrftms , & 
                  tautmsx , tautmsy , landfrac )
             !! Here, both 'taux, tautmsx' are explicit surface stresses
             !! Note that this 'tautotx, tautoty' are different from the
             !! that has been actually added into the atmosphere. This i
             !! taux and tautmsx are fully implicitly treated within com
             !! However, 'tautotx, tautoty' are not used in the actual n
             !! computation in this module.   
             tautotx(:ncol) = taux(:ncol) + tautmsx(:ncol)
             tautoty(:ncol) = tauy(:ncol) + tautmsy(:ncol)
          else
             ksrftms(:ncol) = 0.0_r8
             tautotx(:ncol) = taux(:ncol)
             tautoty(:ncol) = tauy(:ncol)
          endif
          
          !-------------------------------------------------------------
          !We are currenly using just water vapour flux at the surface, 
          !-------------------------------------------------------------
          cflx(:pcols,1)   = qfx(i,j) ! Surface constituent flux (kg/m2/
          
          !Following variables are initialized to zero, they are the out
          ustar8(  :pcols) = 0.0_r8   ! Surface friction velocity       
          pblh(    :pcols) = 0.0_r8   ! Planetary boundary layer height 
          ipbl(    :pcols) = 0.0_r8   ! If 1, PBL is CL, while if 0, PBL
          kpblh(   :pcols) = 0.0_r8   ! Layer index containing PBL top w
          wstarPBL(:pcols) = 0.0_r8   ! Convective velocity within PBL  


          !!------------------------------------------------------------
          !!   Computation of eddy diffusivities - Select appropriate PB
          !!------------------------------------------------------------
          
          select case (eddy_scheme)
          case ( 'diag_TKE' ) 
             
             !! --------------------------------------------------------
             !! At first time step, have eddy_diff.F90:caleddy() use kvh
             !! This has to be done in compute_eddy_diff after kvf is ca
             !! --------------------------------------------------------
             
             kvinit = .false.
             if(is_first_step) then
                kvinit = .true.
             endif
             !! ---------------------------------------------- !
             !! Get LW radiative heating out of physics buffer !
             !! ---------------------------------------------- !
             
             !! Retrieve eddy diffusivities for heat and momentum from p
             !! from last timestep ( if first timestep, has been initial
             
             kvm_in(:ncol,:) = kvm(:ncol,:) 
             kvh_in(:ncol,:) = kvh(:ncol,:) 
             call compute_eddy_diff( lchnk  , pcols  , pver   , ncol   ,
                  cloud(:,:,2), cloud(:,:,3), s8     , rpdel8 , cldn8  ,
                  pmid8       , pint8       , u8     , v8     , taux   ,
                  nturb       , ustar8      , pblh   , kvm_in , kvh_in ,
                  cgs         , tpert       , qpert  , wpert  , tke8   ,
                  kvinit      , tauresx     , tauresy, ksrftms, ipbl(:),

             !! ----------------------------------------------- !       
             !! Store TKE in pbuf for use by shallow convection !
             !! ----------------------------------------------- !   
             
             !! Store updated kvh, kvm in pbuf to use here on the next t
             do k = kts,kte+1
                kflip          = kte - k + 2
                
                kvh3d(i,k,j)   = kvh(1,kflip)
                kvm3d(i,k,j)   = kvm(1,kflip)  
             end do
             
             
          end select
          
          !!------------------------------------ ! 
          !!    Application of diffusivities     !
          !!------------------------------------ !
          cloudtnd(  :ncol,:,:) = cloud(:ncol,:,:)
          stnd(      :ncol,:  ) = s8(   :ncol,:  )
          wind_tends(:ncol,:,1) = u8(   :ncol,:  )
          wind_tends(:ncol,:,2) = v8(   :ncol,:  )

          !!------------------------------------------------------ !
          !! Write profile output before applying diffusion scheme !
          !!------------------------------------------------------ !
          
          sl_prePBL(:ncol,:pver)  = stnd(:ncol,:pver) - latvap * cloudtn
               - ( latvap + latice) * cloudtnd(:ncol,:pver,ixcldice)
          qt_prePBL(:ncol,:pver)  = cloudtnd(:ncol,:pver,1) + cloudtnd(:
               + cloudtnd(:ncol,:pver,ixcldice)

          call aqsat( t8, pmid8, tem2, ftem, pcols, ncol, pver, 1, pver 
          ftem_prePBL(:ncol,:) = cloud(:ncol,:,1)/ftem(:ncol,:)*100._r8

          !! -----------------------------------------------------------
          !! Call the diffusivity solver and solve diffusion equation   
          !! The final two arguments are optional function references to
          !! constituent-independent and constituent-dependent moleculua
          !! -----------------------------------------------------------
          
          !! Modification : We may need to output 'tautotx_im,tautoty_im
          !!                separately print out as diagnostic output, b
          !!                the explicit 'tautotx, tautoty' computed abo
          !! Note that the output 'tauresx,tauresy' from below subroutin

          if( any(fieldlist_wet) ) then
             call compute_vdiff( lchnk, pcols, pver, pcnst, ncol, pmid8,
                  taux, tauy, shflx, cflx, ntop, nbot, kvh, kvm, kvq, cg
                  fieldlist_wet, wind_tends(:,:,1), wind_tends(:,:,2), c
                  tautmsy, dtk, topflx, errstring, tauresx, tauresy, 1, 
                  compute_molec_diff, vd_lu_qdecomp)
          end if

          if( errstring .ne. '' ) then
             call wrf_error_fatal(errstring)
          endif
          
          if( any( fieldlist_dry ) ) then
             if( do_molec_diff ) then
                errstring = "Design flaw: dry vdiff not currently suppor
                call wrf_error_fatal(errstring)
             end if
             
             call compute_vdiff( lchnk, pcols, pver, pcnst, ncol, pmiddr
                  ztodt, taux, tauy, shflx, cflx, ntop, nbot, kvh, kvm, 
                  qmincg, fieldlist_dry, wind_tends(:,:,1), wind_tends(:
                  tautmsy, dtk, topflx, errstring, tauresx, tauresy, 1, 
                  compute_molec_diff, vd_lu_qdecomp)

             if( errstring .ne. '' ) call wrf_error_fatal(errstring)

          end if
          
          !! Store updated tauresx, tauresy to use here on the next time
          tauresx2d(i,j) = tauresx(ncol)
          tauresy2d(i,j) = tauresy(ncol)

#ifdef MODAL_AERO
          
          !! Add the explicit surface fluxes to the lowest layer
          !! Modification : I should check whether this explicit adding 
          !!                the treatment of other tracers.

          !The following code is commented out as the diffusion for the 
          !tmp1(:ncol) = ztodt * gravit * rpdel8(:ncol,pver)
          !do m = 1, ntot_amode
          !   l = numptr_amode(m)
          !   cloudtnd(:ncol,pver,l) = cloudtnd(:ncol,pver,l) + tmp1(:nc
          !   do lspec = 1, nspec_amode(m)
          !      l = lmassptr_amode(lspec,m)
          !      cloudtnd(:ncol,pver,l) = cloudtnd(:ncol,pver,l) + tmp1(
          !   enddo
          !enddo
          
#endif          
          !! -------------------------------------------------------- !
          !! Diagnostics and output writing after applying PBL scheme !
          !! -------------------------------------------------------- !
          sl(:ncol,:pver)  = stnd(:ncol,:pver) -   latvap           * cl
               - ( latvap + latice) * cloudtnd(:ncol,:pver,ixcldice)
          qt(:ncol,:pver)  = cloudtnd(:ncol,:pver,1) + cloudtnd(:ncol,:p
               + cloudtnd(:ncol,:pver,ixcldice)
          
          
          
          !! -----------------------------------------------------------
          !! Convert the new profiles into vertical diffusion tendencies
          !! Convert KE dissipative heat change into "temperature" tende
          !! -----------------------------------------------------------

          slten(:ncol,:)          = ( sl(:ncol,:)             - sl_prePB
          qtten(:ncol,:)          = ( qt(:ncol,:)             - qt_prePB
          stnd(:ncol,:)           = ( stnd(:ncol,:)           - s8(:ncol
          wind_tends(:ncol,:,1)   = ( wind_tends(:ncol,:,1)   - u8(:ncol
          wind_tends(:ncol,:,2)   = ( wind_tends(:ncol,:,2)   - v8(:ncol
          cloudtnd(:ncol,:pver,:) = ( cloudtnd(:ncol,:pver,:) - cloud(:n

          !! -----------------------------------------------------------
          !! In order to perform 'pseudo-conservative varible diffusion'
          !! perform the following two stages:                          
          !!                                                            
          !! I.  Re-set (1) 'qvten' by 'qtten', and 'qlten = qiten = 0' 
          !!            (2) 'sten'  by 'slten', and                     
          !!            (3) 'qlten = qiten = 0'                         
          !!                                                            
          !! II. Apply 'positive_moisture'                              
          !!                                                            
          !! -----------------------------------------------------------
          if( eddy_scheme .eq. 'diag_TKE' .and. do_pseudocon_diff ) then
             cloudtnd(:ncol,:pver,1) = qtten(:ncol,:pver)
             stnd(:ncol,:pver)       = slten(:ncol,:pver)
             cloudtnd(:ncol,:pver,ixcldliq) = 0._r8         
             cloudtnd(:ncol,:pver,ixcldice) = 0._r8         
             cloudtnd(:ncol,:pver,ixnumliq) = 0._r8         
             cloudtnd(:ncol,:pver,ixnumice) = 0._r8         
             
             do ips = 1, ncol
                do k = 1, pver
                   qv_pro(ips,k) = cloud(ips,k,1)        + cloudtnd(ips,
                   ql_pro(ips,k) = cloud(ips,k,ixcldliq) + cloudtnd(ips,
                   qi_pro(ips,k) = cloud(ips,k,ixcldice) + cloudtnd(ips,
                   s_pro(ips,k)  = s8(ips,k)             + stnd(ips,k)  
                   t_pro(ips,k)  = t8(ips,k)             + (1._r8/cpair)

                end do
             end do
             call positive_moisture( cpair, latvap, latvap+latice, ncol,
                  pdel8(:ncol,pver:1:-1), qv_pro(:ncol,pver:1:-1), ql_pr
                  qi_pro(:ncol,pver:1:-1), t_pro(:ncol,pver:1:-1), s_pro
                  cloudtnd(:ncol,pver:1:-1,1), cloudtnd(:ncol,pver:1:-1,
                  cloudtnd(:ncol,pver:1:-1,ixcldice), stnd(:ncol,pver:1:
             
          end if
          
          !! -----------------------------------------------------------
          !! Re-calculate diagnostic output variables after vertical dif
          !! -----------------------------------------------------------
          qv_aft_PBL(:ncol,:pver)  =   cloud(:ncol,:pver,1)         + cl
          ql_aft_PBL(:ncol,:pver)  =   cloud(:ncol,:pver,ixcldliq)  + cl
          qi_aft_PBL(:ncol,:pver)  =   cloud(:ncol,:pver,ixcldice)  + cl

          s_aft_PBL(:ncol,:pver)   =   s8(:ncol,:pver)           + stnd(
          t_aftPBL(:ncol,:pver)    = ( s_aft_PBL(:ncol,:pver) - gravit*z
          
          u_aft_PBL(:ncol,:pver)   =  u8(:ncol,:pver)          + wind_te
          v_aft_PBL(:ncol,:pver)   =  v8(:ncol,:pver)          + wind_te
          
          call aqsat( t_aftPBL, pmid8, tem2, ftem, pcols, ncol, pver, 1,
          ftem_aftPBL(:ncol,:pver) = qv_aft_PBL(:ncol,:pver) / ftem(:nco
          
          tten(:ncol,:pver)        = ( t_aftPBL(:ncol,:pver)    - t8(:nc
          rhten(:ncol,:pver)       = ( ftem_aftPBL(:ncol,:pver) - ftem_p


          !Post processing of the output from CAM's parameterization
          do k=kts,kte
          
             kflip = kte-k+1
             
             rublten(i,k,j)    = wind_tends(1,kflip,1)
             rvblten(i,k,j)    = wind_tends(1,kflip,2)
             rthblten(i,k,j)   = stnd(1,kflip)/cpair/exner8(1,kflip)
             
             multFrc           =  1._r8 + qv_curr(i,k,j)

             rqvblten(i,k,j)   = cloudtnd(1,kflip,1       ) * multFrc * 
             rqcblten(i,k,j)   = cloudtnd(1,kflip,ixcldliq) * multFrc
             rqiblten(i,k,j)   = cloudtnd(1,kflip,ixcldice) * multFrc
             !*Important* : ixnumliq is mixed in the dropmixnuc, therefo
             rqniblten(i,k,j)  = cloudtnd(1,kflip,ixnumice) * multFrc

             !Diffusivity coefficients at the midpoints
             kp1 = k + 1
          end do

          do k = kts,kte+1
             kflip             = kte - k + 2
             
             tke_pbl(i,k,j)    = tke8(1,kflip)    !TKE at the interfaces
             turbtype3d(i,k,j) = turbtype(1,kflip)
             smaw3d(i,k,j)     = smaw(1,kflip)
          end do

          

          kpbl2d(i,j)  = kte - int(kpblh(1)) + 1  !int(kpblh(1)) 
          pblh2d(i,j)  = pblh( 1)
          tpert2d(i,j) = tpert(1)
          qpert2d(i,j) = qpert(1)
          wpert2d(i,j) = wpert(1)
          
          !End Post processing of the output from CAM
       enddo !loop of i
    enddo !loop of j
    return
  end subroutine camuwpbl




!-----------------------------------------------------------------------
  subroutine positive_moisture( cp, xlv, xls, ncol, mkx, dt, qvmin, qlmi
       dp, qv, ql, qi, t, s, qvten, qlten, qiten, sten )
    !! -----------------------------------------------------------------
    !! If any 'ql < qlmin, qi < qimin, qv < qvmin' are developed in any 
    !! force them to be larger than minimum value by (1) condensating wa
    !! into liquid or ice, and (2) by transporting water vapor from the 
    !! layer. '2._r8' is multiplied to the minimum values for safety.   
    !! Update final state variables and tendencies associated with this 
    !! If any condensation happens, update (s,t) too.                   
    !! Note that (qv,ql,qi,t,s) are final state variables after applying
    !! input tendencies.                                                
    !! Be careful the order of k : '1': near-surface layer, 'mkx' : top 
    !! -----------------------------------------------------------------
!-----------------------------------------------------------------------
    implicit none
    integer,  intent(in)     :: ncol, mkx
    real(r8), intent(in)     :: cp, xlv, xls
    real(r8), intent(in)     :: dt, qvmin, qlmin, qimin
    real(r8), intent(in)     :: dp(ncol,mkx)
    real(r8), intent(inout)  :: qv(ncol,mkx), ql(ncol,mkx), qi(ncol,mkx)
    real(r8), intent(inout)  :: qvten(ncol,mkx), qlten(ncol,mkx), qiten(
    integer   i, k
    real(r8)  dql, dqi, dqv, sum, aa, dum 
    
    !! Modification : I should check whether this is exactly same as the
    !!                shallow convection and cloud macrophysics.
    
    do i = 1, ncol
       do k = mkx, 1, -1    ! From the top to the 1st (lowest) layer fro
          dql        = max(0._r8,1._r8*qlmin-ql(i,k))
          dqi        = max(0._r8,1._r8*qimin-qi(i,k))
          qlten(i,k) = qlten(i,k) +  dql/dt
          qiten(i,k) = qiten(i,k) +  dqi/dt
          qvten(i,k) = qvten(i,k) - (dql+dqi)/dt
          sten(i,k)  = sten(i,k)  + xlv * (dql/dt) + xls * (dqi/dt)
          ql(i,k)    = ql(i,k) +  dql
          qi(i,k)    = qi(i,k) +  dqi
          qv(i,k)    = qv(i,k) -  dql - dqi
          s(i,k)     = s(i,k)  +  xlv * dql + xls * dqi
          t(i,k)     = t(i,k)  + (xlv * dql + xls * dqi)/cp
          dqv        = max(0._r8,1._r8*qvmin-qv(i,k))
          qvten(i,k) = qvten(i,k) + dqv/dt
          qv(i,k)    = qv(i,k)    + dqv
          if( k .ne. 1 ) then 
             qv(i,k-1)    = qv(i,k-1)    - dqv*dp(i,k)/dp(i,k-1)
             qvten(i,k-1) = qvten(i,k-1) - dqv*dp(i,k)/dp(i,k-1)/dt
          endif
          qv(i,k) = max(qv(i,k),qvmin)
          ql(i,k) = max(ql(i,k),qlmin)
          qi(i,k) = max(qi(i,k),qimin)
       end do
       !! Extra moisture used to satisfy 'qv(i,1)=qvmin' is proportional
       !! extracted from all the layers that has 'qv > 2*qvmin'. This fu
       !! preserves column moisture. 
       if( dqv .gt. 1.e-20_r8 ) then
          sum = 0._r8
          do k = 1, mkx
             if( qv(i,k) .gt. 2._r8*qvmin ) sum = sum + qv(i,k)*dp(i,k)
          enddo
          aa = dqv*dp(i,1)/max(1.e-20_r8,sum)
          if( aa .lt. 0.5_r8 ) then
             do k = 1, mkx
                if( qv(i,k) .gt. 2._r8*qvmin ) then
                   dum        = aa*qv(i,k)
                   qv(i,k)    = qv(i,k) - dum
                   qvten(i,k) = qvten(i,k) - dum/dt
                endif
             enddo
          else 
             write(iulog,*) 'Full positive_moisture is impossible in ver
             call wrf_message(iulog)
          endif
       endif
    end do
    return
    
  end subroutine positive_moisture
  
  
 
 !----------------------------------------------------------------------
  subroutine camuwpblinit(rublten,rvblten,rthblten,rqvblten, &
       restart,tke_pbl,is_CAMMGMP_used,                      &
       ids,ide,jds,jde,kds,kde,                              &
       ims,ime,jms,jme,kms,kme,                              &
       its,ite,jts,jte,kts,kte)
    !!------------------------------------------------------------------
    !! Initialization of time independent fields for vertical diffusion 
    !! Calls initialization routines for subsidiary modules             
    !!----------------------------------------------------------------- 

    !This subroutine is based on vertical_diffusion_init of CAM. This su
    !initializes variables for vertical diffusion subroutine calls. The 
    !is kept similar to the original CAM subroutine to facillitate futur
    !Called by : physics_init.F
    !Calls: vd_register, cnst_get_ind, wrf_error_fatal,init_eddy_diff,in
!-----------------------------------------------------------------------

    use eddy_diff,              only : init_eddy_diff
    use molec_diff,             only : init_molec_diff
    use trb_mtn_stress,         only : init_tms
    use diffusion_solver,       only : init_vdiff, vdiff_select
    use constituents,           only : cnst_get_ind, cnst_get_type_byind
    use module_cam_support,     only : masterproc
    use module_model_constants, only : epsq2
#ifdef MODAL_AERO
    use modal_aero_data
#endif
    
    implicit none

    !-------------------------------------------------------------------
    !Input and output variables                                         
    !-------------------------------------------------------------------
    logical,intent(in) :: restart,is_CAMMGMP_used 
    integer,intent(in) :: ids,ide,jds,jde,kds,kde
    integer,intent(in) :: ims,ime,jms,jme,kms,kme
    integer,intent(in) :: its,ite,jts,jte,kts,kte
    
    real,dimension(ims:ime,kms:kme,jms:jme),intent(inout) :: &
         rublten, rvblten, rthblten, rqvblten
    real,dimension(ims:ime,kms:kme,jms:jme),intent(out) :: TKE_PBL

    !-------------------------------------------------------------------
    !Local Variables                                                    
    !-------------------------------------------------------------------
    integer        :: i,j,k,itf,jtf,ktf 
    integer        :: ntop_eddy         !! Top    interface level to whi
    integer        :: nbot_eddy         !! Bottom interface level to whi
    integer        :: ntop_molec        !! Top    interface level to whi
    integer        :: nbot_molec        !! Bottom interface level to whi
    character(128) :: errstring         !! Error status for init_vdiff
    real(r8)       :: hypm(kte)         !! reference state midpoint pres
#ifdef MODAL_AERO
    integer        :: m, l
#endif

    
    jtf   = min(jte,jde-1)
    ktf   = min(kte,kde-1)
    itf   = min(ite,ide-1)
    
    !Map CAM veritcal level variables
    pver  = ktf - kts + 1
    pverp = pver + 1
    
    !Initialize flags and add constituents
    call vd_register()  
    
    !! -----------------------------------------------------------------
    !! Get indices of cloud liquid and ice within the constituents array
    !! -----------------------------------------------------------------
    
    call cnst_get_ind( 'CLDLIQ', ixcldliq )
    call cnst_get_ind( 'CLDICE', ixcldice )
    if( microp_scheme .eq. 'MG' ) then
       call cnst_get_ind( 'NUMLIQ', ixnumliq )
       call cnst_get_ind( 'NUMICE', ixnumice )
    endif
    
    if (masterproc) then
       write(iulog,*)'Initializing vertical diffusion (vertical_diffusio
       call wrf_debug(1,iulog)
    end if
    
    !! -----------------------------------------------------------------
    !! Initialize molecular diffusivity module                          
    !! Molecular diffusion turned on above ~60 km (50 Pa) if model top i
    !! Note that computing molecular diffusivities is a trivial expense,
    !! diffusivities depend on their molecular weights. Decomposing the 
    !! for each constituent is a needless expense unless the diffusivity
    !! -----------------------------------------------------------------
    
    ntop_molec = 1       !! Should always be 1
    nbot_molec = 0       !! Should be set below about 70 km
    
    !! ---------------------------------- !    
    !! Initialize eddy diffusivity module !
    !! ---------------------------------- !
    
    ntop_eddy  = 1       !! No reason not to make this 1, if > 1, must b
    nbot_eddy  = pver    !! Should always be pver
    
    if( masterproc ) write(iulog,fmt='(a,i3,5x,a,i3)') 'NTOP_EDDY  =', n
    call wrf_debug(1,iulog)
    
    select case ( eddy_scheme )
    case ( 'diag_TKE' ) 
       if( masterproc ) write(iulog,*) 'vertical_diffusion_init: eddy_di
       call wrf_debug(1,iulog)
       if( masterproc ) write(iulog,*) 'UW Moist Turbulence Scheme by Br
       call wrf_debug(1,iulog)
       !! Check compatibility of eddy and shallow scheme
       if( shallow_scheme .ne. 'UW' ) then
          write(iulog,*) 'ERROR: shallow convection scheme ', shallow_sc
          call wrf_message(iulog)
          call wrf_error_fatal( 'convect_shallow_init: shallow_scheme an
       endif
       
       call init_eddy_diff( r8, pver, gravit, cpair, rair, zvir, latvap,
            ntop_eddy, nbot_eddy, hypm, karman )
       
       if( masterproc ) write(iulog,*) 'vertical_diffusion: nturb, ntop_
       call wrf_debug(1,iulog)
    end select
    
    !!------------------------------------------------------------------
    !! The vertical diffusion solver must operate                       
    !! over the full range of molecular and eddy diffusion              
    !!------------------------------------------------------------------
    
    ntop = min(ntop_molec,ntop_eddy)
    nbot = max(nbot_molec,nbot_eddy)
    
    !! ------------------------------------------- !
    !! Initialize turbulent mountain stress module !
    !! ------------------------------------------- !
    
    if( do_tms ) then
       call init_tms( r8, tms_orocnst, tms_z0fac, karman, gravit, rair )
       if (masterproc) then
          write(iulog,*)'Using turbulent mountain stress module'
          call wrf_message(iulog)
          write(iulog,*)'  tms_orocnst = ',tms_orocnst
          call wrf_message(iulog)
       end if
    endif
    
    !! ---------------------------------- !
    !! Initialize diffusion solver module !
    !! ---------------------------------- !
    
    call init_vdiff( r8, pcnst, rair, gravit, fieldlist_wet, fieldlist_d
    if( errstring .ne. '' ) call wrf_error_fatal( errstring )
    
    !!------------------------------------------------------------------
    !! Use fieldlist_wet to select the fields which will be diffused usi
    !! Use fieldlist_dry to select the fields which will be diffused usi
    !!------------------------------------------------------------------
    
    if( vdiff_select( fieldlist_wet, 'u' ) .ne. '' ) call wrf_error_fata
    if( vdiff_select( fieldlist_wet, 'v' ) .ne. '' ) call wrf_error_fata
    if( vdiff_select( fieldlist_wet, 's' ) .ne. '' ) call wrf_error_fata

#ifdef MODAL_AERO
    !Get index for the liquid number concentration (#/kg)
    call cnst_get_ind( 'NUMLIQ', ixndrop )
#endif    

    do k = 1, pcnst
       
#ifdef MODAL_AERO
       !! Do not diffuse droplet number - treated in dropmixnuc

       !BSINGH:01/31/2013: The following if condition is modified from i
       !to allow the PBL scheme to mix liquid number when CAMMGMP scheme

       if(is_CAMMGMP_used) then!BSINGH:01/31/2013: Modified this if cond
          if( k == ixndrop ) cycle 
       endif
       !BSINGH-08/31/2012: In WRF, Physics init is called before chem in
       !aerosol species are not yet added. Following condition, skip all
       !(which will be added in chem init) except first five (vapor, cld
       if( k > 5 ) cycle


       !The Following do-loop is commented out as Aerosols and other spe

       !! Don't diffuse aerosol - treated in dropmixnuc
       !do m = 1, ntot_amode
       !   if( k == numptr_amode(m)   ) cycle
          !!         if( k == numptrcw_amode(m) ) go to 20
       !   do l = 1, nspec_amode(m)
       !      if( k == lmassptr_amode(l,m)   )cycle
             !!            if( k == lmassptrcw_amode(l,m) ) go to 20
       !   enddo
          !!         if( k == lwaterptr_amode(m) ) go to 20
       !enddo
#endif
       !endif
       if( cnst_get_type_byind(k) .eq. 'wet' ) then
          if( vdiff_select( fieldlist_wet, 'q', k ) .ne. '' ) call wrf_e
       else
          !The DRY constituents are not diffused currently in PBL, they 
          !if( vdiff_select( fieldlist_dry, 'q', k ) .ne. '' ) call wrf_
       endif
    enddo
    
    !Initialize the tendencies
    jtf=min0(jte,jde-1)
    ktf=min0(kte,kde-1)
    itf=min0(ite,ide-1)
    
    if(.not.restart)then
       do j = jts , jtf
          do k = kts , ktf
             do i = its , itf
                tke_pbl(i,k,j)  = epsq2
                rublten(i,k,j)  = 0.
                rvblten(i,k,j)  = 0.
                rthblten(i,k,j) = 0.
                rqvblten(i,k,j) = 0.
             enddo
          enddo
       enddo
    endif
  end subroutine camuwpblinit



!-----------------------------------------------------------------------
  subroutine vd_register()
!
!This subroutine is based on the vd_register subroutine of CAM.
!-----------------------------------------------------------------------
    
    !Set flags for the PBL scheme (these flags are obtained using phys_g
    microp_scheme  = 'MG'       !Used for adding constituents
    eddy_scheme    = 'diag_TKE' !Used for calling eddy scheme 

    !The following flag is deliberately set to UW for now. 
    shallow_scheme = 'UW'       !Eddy scheme is ONLY compaticle with 'UW

    do_tms         = .false.    !To include stresses due to orography
    tms_orocnst    = 1._r8      !Orography constant
    
  end subroutine vd_register
  
end module module_bl_camuwpbl_driver

